"""Build and query the portable Starlink AR4JA candidate database."""

from __future__ import annotations

import argparse
from contextlib import closing
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import sqlite3
import struct
import tempfile


DEFAULT_DB = Path(__file__).with_name("catalog.sqlite3")
LENGTHS = (512, 576, 1280, 1536, 2048, 5120, 6144, 8192, 16384, 20480, 24576, 32768)
M_VALUES = (128, 256, 512, 1024, 2048, 4096, 8192)
BLOCK_COUNTS = (2, 4, 8)
STEP = 8
_APPLICATION_ID = 0x4152344A  # AR4J
_VERSION = 2
_EXPECTED_COUNTS = {
    512: 426, 576: 474, 1280: 908, 1536: 1051, 2048: 1308, 5120: 2366,
    6144: 2685, 8192: 3198, 16384: 4351, 20480: 4352, 24576: 4607, 32768: 4608,
}
_EXPECTED_ALIASES = 72915
PATENT_URL = "https://patentimages.storage.googleapis.com/2e/62/5b/a6a6a593992f87/US11792832.pdf#page=5"
STANDARD_URL = "https://ccsds.org/wp-content/uploads/gravity_forms/5-448e85c647331d9cbaf66c096458bdd5/2026/06/131x0b6ec1.pdf#page=61"

# US11792832B1, Figure 4. The BCC control mode is kept for reference only.
# MCS, N, K, modulation, coded bits per symbol, coded symbols
_PATENT_ROWS = (
    (0, 114, 32, "BCC-BPSK", 1, 114),
    (1, 512, 128, "BPSK", 1, 512),
    (2, 16384, 8192, "BPSK", 1, 16384),
    (10, 16384, 8192, "QPSK", 2, 8192),
    (11, 512, 256, "BPSK", 1, 512),
    (12, 8192, 4096, "QPSK", 2, 4096),
    (27, 8192, 4096, "8PSK", 3, 2731),
    (28, 16384, 8960, "8PSK", 3, 5462),
    (29, 2048, 1408, "QPSK", 2, 1024),
    (30, 512, 256, "QPSK", 2, 256),
    (39, 16384, 8192, "16QAM", 4, 4096),
    (40, 576, 360, "QPSK", 2, 288),
    (41, 8192, 4096, "16QAM", 4, 2048),
    (56, 16384, 10752, "16QAM", 4, 4096),
    (57, 8192, 5376, "16QAM", 4, 2048),
    (71, 16384, 10752, "32QAM", 5, 3277),
    (72, 8192, 6400, "16QAM", 4, 2048),
    (125, 2048, 1696, "64QAM", 6, 342),
    (126, 16384, 14336, "64QAM", 6, 2731),
)
_STANDARD_PAIRS = {
    (2, 512), (2, 2048), (2, 8192),
    (4, 256), (4, 1024), (4, 4096),
    (8, 128), (8, 512), (8, 2048),
}

_SCHEMA = """
CREATE TABLE metadata (key TEXT PRIMARY KEY, value TEXT NOT NULL) WITHOUT ROWID;
CREATE TABLE archived_h (
    sha256 TEXT PRIMARY KEY, n INTEGER NOT NULL, k INTEGER NOT NULL,
    indptr BLOB NOT NULL, indices BLOB NOT NULL
) WITHOUT ROWID;
CREATE TABLE candidate (
    n INTEGER NOT NULL, k INTEGER NOT NULL, m INTEGER NOT NULL,
    alias_mask INTEGER NOT NULL, observed_sha256 TEXT REFERENCES archived_h(sha256),
    layout TEXT NOT NULL CHECK (layout IN ('prefix','ccsds')),
    CHECK (layout = 'prefix' OR observed_sha256 IS NULL),
    PRIMARY KEY (n, k, m, layout)
) WITHOUT ROWID;
CREATE TABLE standard_h (
    n INTEGER NOT NULL, k INTEGER NOT NULL, m INTEGER NOT NULL,
    layout TEXT NOT NULL DEFAULT 'ccsds' CHECK (layout = 'ccsds'),
    sha256 TEXT NOT NULL UNIQUE, indptr BLOB NOT NULL, indices BLOB NOT NULL,
    PRIMARY KEY (n, k, m),
    FOREIGN KEY (n, k, m, layout) REFERENCES candidate(n, k, m, layout)
) WITHOUT ROWID;
CREATE TABLE observed_mcs (
    mcs INTEGER PRIMARY KEY, n INTEGER NOT NULL, k INTEGER NOT NULL, m INTEGER NOT NULL,
    record TEXT NOT NULL, layout TEXT NOT NULL DEFAULT 'prefix' CHECK (layout = 'prefix'),
    FOREIGN KEY (n, k, m, layout) REFERENCES candidate(n, k, m, layout)
);
CREATE INDEX observed_mcs_dimensions ON observed_mcs(n, k, m);
CREATE TABLE patent_mcs (
    mcs INTEGER PRIMARY KEY, n INTEGER NOT NULL, k INTEGER NOT NULL,
    modulation TEXT NOT NULL, bits_per_symbol INTEGER NOT NULL, coded_symbols INTEGER NOT NULL,
    bcc INTEGER NOT NULL CHECK (bcc IN (0, 1))
);
CREATE INDEX patent_mcs_dimensions ON patent_mcs(n, k);
"""


@dataclass(frozen=True)
class Candidate:
    n: int
    k: int
    m: int
    alias_mask: int
    observed_sha256: str | None
    layout: str = "prefix"

    @property
    def id(self) -> str:
        dimensions = f"{self.n}-{self.k}-{self.m}"
        return f"ccsds-{dimensions}" if self.layout == "ccsds" else dimensions

    @property
    def p(self) -> int:
        return self.n - self.k

    @property
    def priority_class(self) -> str:
        if self.observed_sha256 is not None:
            return "observed"
        return "standard" if self.layout == "ccsds" else "derived"

    @property
    def aliases(self) -> tuple[int, ...]:
        return tuple(k_b for i, k_b in enumerate(BLOCK_COUNTS) if self.alias_mask & (1 << i))


@dataclass(frozen=True)
class ArchivedMatrix:
    sha256: str
    n: int
    k: int
    indptr: bytes
    indices: bytes


def connect(path: Path = DEFAULT_DB) -> sqlite3.Connection:
    """Open a versioned catalog in read-only mode. Close it when finished."""
    db = sqlite3.connect(f"{Path(path).resolve().as_uri()}?mode=ro", uri=True)
    try:
        app = db.execute("PRAGMA application_id").fetchone()[0]
        version = db.execute("PRAGMA user_version").fetchone()[0]
        if app != _APPLICATION_ID or version not in (1, _VERSION):
            raise ValueError(f"Unsupported catalog format: {path}")
        db.row_factory = sqlite3.Row
        return db
    except Exception:
        db.close()
        raise


def find_candidates(db: sqlite3.Connection, *, n: int | None = None, k: int | None = None,
                    m: int | None = None, observed_mcs: int | None = None,
                    patent_mcs: int | None = None, layout: str | None = None) -> list[Candidate]:
    """Select by dimensions and evidence, ranking observed codes before standard and derived."""
    table = "candidate"
    if db.execute("PRAGMA user_version").fetchone()[0] == 1:
        table = "(SELECT *, 'prefix' AS layout FROM candidate)"
    sql = f"SELECT c.n, c.k, c.m, c.alias_mask, c.observed_sha256, c.layout FROM {table} c"
    conditions = []
    values = []
    for field, value in (("n", n), ("k", k), ("m", m), ("layout", layout)):
        if value is not None:
            conditions.append(f"c.{field} = ?")
            values.append(value)
    if observed_mcs is not None:
        conditions.append("c.layout = 'prefix' AND EXISTS (SELECT 1 FROM observed_mcs o WHERE o.mcs = ? AND"
                          " (o.n, o.k, o.m) = (c.n, c.k, c.m))")
        values.append(observed_mcs)
    if patent_mcs is not None:
        conditions.append("EXISTS (SELECT 1 FROM patent_mcs p WHERE p.mcs = ? AND p.bcc = 0"
                          " AND (p.n, p.k) = (c.n, c.k))")
        values.append(patent_mcs)
    if conditions:
        sql += " WHERE " + " AND ".join(conditions)
    sql += (" ORDER BY CASE WHEN c.observed_sha256 IS NOT NULL THEN 0"
            " WHEN c.layout = 'ccsds' THEN 1 ELSE 2 END, c.n, c.k, c.m")
    return [Candidate(*row) for row in db.execute(sql, values)]


def get_candidate(db: sqlite3.Connection, candidate_id: str) -> Candidate:
    """Resolve an existing prefix identifier or an explicit ccsds-N-K-M."""
    layout = "ccsds" if candidate_id.startswith("ccsds-") else "prefix"
    parts = candidate_id.removeprefix("ccsds-").split("-")
    if len(parts) != 3 or any(not part.isascii() or not part.isdecimal() for part in parts):
        raise ValueError(f"Invalid candidate ID {candidate_id!r}; expected N-K-M or ccsds-N-K-M")
    n, k, m = (int(part) for part in parts)
    result = find_candidates(db, n=n, k=k, m=m, layout=layout)
    if not result:
        raise ValueError(f"Candidate not found: {candidate_id}")
    return result[0]


def candidate_details(db: sqlite3.Connection, candidate: Candidate) -> dict:
    """Return dimensions, aliases, and source evidence with independent labels."""
    n, k, m = candidate.n, candidate.k, candidate.m
    standard = candidate.layout == "ccsds"
    observed = [] if standard else [json.loads(row[0]) for row in db.execute(
        "SELECT record FROM observed_mcs WHERE (n,k,m) = (?,?,?) ORDER BY mcs", (n, k, m)
    )]
    patent = [dict(row) for row in db.execute(
        "SELECT mcs, modulation, bits_per_symbol, coded_symbols FROM patent_mcs"
        " WHERE (n,k) = (?,?) AND bcc = 0 ORDER BY mcs", (n, k)
    )]
    observed_blocks = {row["K_B"] for row in observed}
    details = {
        "id": candidate.id, "layout": candidate.layout, "priority_class": candidate.priority_class,
        "N": n, "K": k, "P": candidate.p, "M": m,
        "puncture_location": "parity_suffix" if standard else "parity_prefix",
        "aliases": [
            {"K_B": b, "M": m, "S": b * m - k, "D": 3 * m - candidate.p,
             "ccsds_standard_pair": (b, m) in _STANDARD_PAIRS,
             "used_in_observed_entry": b in observed_blocks}
            for b in candidate.aliases
        ],
        "evidence": ("ccsds_standard" if standard else "observed" if observed
                     else "patent_dimensions" if patent else "derived"),
        "observed_sha256": candidate.observed_sha256,
        "observed_mcs": observed,
        "patent_mcs": patent,
    }
    if patent:
        details["patent_match_basis"] = "dimensions N,K only"
    if standard:
        row = db.execute("SELECT sha256 FROM standard_h WHERE (n,k,m)=(?,?,?)", (n, k, m)).fetchone()
        if row is None:
            raise ValueError(f"Missing standard matrix for {candidate.id}")
        details["standard_sha256"] = row[0]
        details["standard_reference"] = {"document": "CCSDS 131.0-B-6", "section": "8.4",
                                         "url": STANDARD_URL}
    return details


def get_observed_matrix(db: sqlite3.Connection, candidate: Candidate) -> ArchivedMatrix | None:
    """Return the archived matrix in little-endian CSR (uint32 pointers, uint16 columns)."""
    if candidate.observed_sha256 is None:
        return None
    row = db.execute("SELECT * FROM archived_h WHERE sha256 = ?", (candidate.observed_sha256,)).fetchone()
    if row is None:
        raise ValueError(f"Missing archived matrix for {candidate.id}")
    return ArchivedMatrix(*row)


def get_standard_matrix(db: sqlite3.Connection, candidate: Candidate) -> ArchivedMatrix | None:
    """Return the stored standard transmission-domain H in the same CSR format as observed H."""
    if candidate.layout != "ccsds" or db.execute("PRAGMA user_version").fetchone()[0] == 1:
        return None
    row = db.execute("SELECT sha256,n,k,indptr,indices FROM standard_h WHERE (n,k,m)=(?,?,?)",
                     (candidate.n, candidate.k, candidate.m)).fetchone()
    if row is None:
        raise ValueError(f"Missing standard matrix for {candidate.id}")
    return ArchivedMatrix(*row)


def summary(db: sqlite3.Connection) -> dict:
    """Count both layouts; aliases count parameters of the fixed-prefix model."""
    by_n = {}
    for candidate in find_candidates(db):
        counts = by_n.setdefault(candidate.n, {"effective_codes": 0, "prefix_codes": 0,
                                                "standard_codes": 0, "observed_codes": 0, "aliases": 0})
        counts["effective_codes"] += 1
        if candidate.layout == "ccsds":
            counts["standard_codes"] += 1
        else:
            counts["prefix_codes"] += 1
            counts["aliases"] += len(candidate.aliases)
            counts["observed_codes"] += int(candidate.observed_sha256 is not None)
    observed_mcs, archived_h, patent_mcs = db.execute(
        "SELECT (SELECT count(*) FROM observed_mcs), (SELECT count(*) FROM archived_h),"
        " (SELECT count(*) FROM patent_mcs)"
    ).fetchone()
    totals = {key: sum(counts[key] for counts in by_n.values()) for key in
              ("effective_codes", "prefix_codes", "standard_codes", "observed_codes", "aliases")}
    standard_h = 0
    if db.execute("PRAGMA user_version").fetchone()[0] >= 2:
        standard_h = db.execute("SELECT count(*) FROM standard_h").fetchone()[0]
    return {
        "metadata": dict(db.execute("SELECT key, value FROM metadata")),
        **totals, "priority_codes": totals["observed_codes"] + totals["standard_codes"],
        "standard_matrices": standard_h,
        "observed_mcs": observed_mcs, "archived_matrices": archived_h, "patent_rows": patent_mcs,
        "by_N": dict(sorted(by_n.items())),
    }


def _derived_candidates(observed_by_code: dict[tuple[int, int, int], str]) -> list[Candidate]:
    result = []
    for n in LENGTHS:
        for k in range(STEP, n, STEP):
            for m in M_VALUES:
                if n - k > 3 * m:
                    continue
                mask = sum(1 << i for i, b in enumerate(BLOCK_COUNTS) if k <= b * m)
                if mask:
                    result.append(Candidate(n, k, m, mask, observed_by_code.get((n, k, m))))
    counts = {n: sum(c.n == n for c in result) for n in LENGTHS}
    if counts != _EXPECTED_COUNTS or sum(c.alias_mask.bit_count() for c in result) != _EXPECTED_ALIASES:
        raise ValueError("Candidate enumeration is inconsistent with the model version")
    return result


def _standard_candidates() -> list[Candidate]:
    return [Candidate((b + 2) * m, b * m, m, 1 << BLOCK_COUNTS.index(b), None, "ccsds")
            for b, m in sorted(_STANDARD_PAIRS)]


def _encode_archive(digest: str | None, record: dict) -> ArchivedMatrix:
    n, k, rows = record["N"], record["K"], record["H_support_0based"]
    offsets, columns = [0], []
    if not 0 < k < n <= 65536 or len(rows) != n - k:
        raise ValueError(f"Invalid dimensions for archived matrix {digest}")
    for row in rows:
        if not row or row[0] < 0 or row[-1] >= n or any(a >= b for a, b in zip(row, row[1:])):
            raise ValueError(f"Invalid sparse row for archived matrix {digest}")
        columns.extend(row)
        offsets.append(len(columns))
    actual = hashlib.sha256(json.dumps(rows, separators=(",", ":")).encode("ascii")).hexdigest()
    if digest is not None and actual != digest:
        raise ValueError(f"Archived matrix checksum mismatch: {digest}")
    return ArchivedMatrix(actual, n, k, struct.pack(f"<{len(offsets)}I", *offsets),
                          struct.pack(f"<{len(columns)}H", *columns))


def _read_archive(inventory: Path, matrices: Path) -> tuple[list[dict], dict[str, ArchivedMatrix]]:
    with inventory.open(encoding="utf-8") as source:
        formats = json.load(source)["formats"]
    with matrices.open(encoding="utf-8") as source:
        rows = json.load(source)
    return formats, {key: _encode_archive(key, value) for key, value in rows.items()}


def _read_source_db(path: Path) -> tuple[list[dict], dict[str, ArchivedMatrix]]:
    with closing(connect(path)) as db:
        if db.execute("PRAGMA quick_check").fetchone()[0] != "ok":
            raise ValueError(f"Failed SQLite integrity check: {path}")
        formats = [json.loads(row[0]) for row in db.execute("SELECT record FROM observed_mcs ORDER BY mcs")]
        matrices = {}
        for row in db.execute("SELECT * FROM archived_h ORDER BY sha256"):
            src = ArchivedMatrix(*row)
            offsets = [value for (value,) in struct.iter_unpack("<I", src.indptr)]
            columns = [value for (value,) in struct.iter_unpack("<H", src.indices)]
            if not offsets or offsets[0] != 0 or offsets[-1] != len(columns):
                raise ValueError(f"Invalid CSR for archived matrix {src.sha256}")
            record = {"N": src.n, "K": src.k,
                      "H_support_0based": [columns[a:b] for a, b in zip(offsets, offsets[1:])]}
            matrices[src.sha256] = _encode_archive(src.sha256, record)
    return formats, matrices


def _observed_codes(formats: list[dict], archives: dict[str, ArchivedMatrix]) -> dict[tuple[int, int, int], str]:
    if len(formats) != 25 or len({r["mcs"] for r in formats}) != 25 or len(archives) != 20:
        raise ValueError("Expected 25 observed MCS entries and 20 verified matrices")
    result = {}
    for row in formats:
        n, k, m, b = (row[key] for key in ("N", "K", "M", "K_B"))
        s, d = b * m - k, 3 * m - (n - k)
        digest = row["H_sha256"]
        h = archives.get(digest)
        if (n not in LENGTHS or m not in M_VALUES or b not in BLOCK_COUNTS or
                min(k, n-k) < STEP or min(s, d) < 0 or s % STEP or d % STEP or
                (s, d) != (row["S"], row["D"]) or h is None or (h.n, h.k) != (n, k)):
            raise ValueError(f"Observed MCS {row['mcs']} is outside the catalog model")
        if result.setdefault((n, k, m), digest) != digest:
            raise ValueError(f"Conflicting archived matrices for {n}-{k}-{m}")
    if set(result.values()) != set(archives):
        raise ValueError("Archived matrices do not match the observed MCS inventory")
    return result


def _write_catalog(path: Path, formats: list[dict], archives: dict[str, ArchivedMatrix],
                   candidates: list[Candidate]) -> None:
    from ar4ja_mother import standard_tx_rows

    with closing(sqlite3.connect(path)) as db:
        db.execute(f"PRAGMA application_id = {_APPLICATION_ID}")
        db.execute(f"PRAGMA user_version = {_VERSION}")
        db.execute("PRAGMA foreign_keys = ON")
        db.executescript(_SCHEMA)
        db.executemany("INSERT INTO metadata VALUES (?,?)", (
            ("format", "starlink-ar4ja-candidate-catalog"),
            ("rule", "fixed-prefix-8-and-ccsds-standard-v2"),
            ("scope", ",".join(str(n) for n in sorted({c.n for c in candidates}))),
            ("prefix_scope", ",".join(str(n) for n in LENGTHS)),
            ("ccsds_standard", STANDARD_URL),
            ("position_base", "0"),
            ("patent", PATENT_URL),
            ("archive", "ar4ja_observed_mcs.json and ar4ja_effective_rows.json"),
        ))
        db.executemany("INSERT INTO archived_h VALUES (?,?,?,?,?)", (
            (h.sha256, h.n, h.k, h.indptr, h.indices) for _, h in sorted(archives.items())
        ))
        db.executemany("INSERT INTO candidate VALUES (?,?,?,?,?,?)", (
            (c.n, c.k, c.m, c.alias_mask, c.observed_sha256, c.layout) for c in candidates
        ))
        for c in candidates:
            if c.layout != "ccsds":
                continue
            rows = standard_tx_rows(c.k // c.m, c.m)
            h = _encode_archive(None, {"N": c.n, "K": c.k, "H_support_0based": rows})
            db.execute("INSERT INTO standard_h(n,k,m,sha256,indptr,indices) VALUES (?,?,?,?,?,?)",
                       (c.n, c.k, c.m, h.sha256, h.indptr, h.indices))
        db.executemany("INSERT INTO observed_mcs(mcs,n,k,m,record) VALUES (?,?,?,?,?)", (
            (r["mcs"], r["N"], r["K"], r["M"], json.dumps(r, ensure_ascii=False, sort_keys=True,
                                                             separators=(",", ":")))
            for r in sorted(formats, key=lambda r: r["mcs"])
        ))
        db.executemany("INSERT INTO patent_mcs VALUES (?,?,?,?,?,?,?)", (
            (*row, int(row[0] == 0)) for row in _PATENT_ROWS
        ))
        db.commit()
        db.execute("VACUUM")
        if (db.execute("PRAGMA integrity_check").fetchone()[0] != "ok" or
                db.execute("PRAGMA foreign_key_check").fetchone() is not None):
            raise ValueError("Generated catalog failed integrity checks")


def build_catalog(destination: Path, *, inventory: Path | None = None,
                  matrices: Path | None = None, source_db: Path | None = None) -> Path:
    """Build atomically from the archived JSON pair or an existing versioned catalog."""
    destination = Path(destination)
    if source_db is None and inventory is not None and matrices is not None:
        formats, archives = _read_archive(Path(inventory), Path(matrices))
    elif source_db is not None and inventory is None and matrices is None:
        formats, archives = _read_source_db(source_db)
    else:
        raise ValueError("Provide the observed inventory and matrix JSON pair, or --source-db")
    if destination.exists():
        with closing(connect(destination)):
            pass  # Only overwrite a database in this catalog format.
    observed = _observed_codes(formats, archives)
    candidates = _derived_candidates(observed) + _standard_candidates()
    with tempfile.NamedTemporaryFile(dir=destination.parent, suffix=".sqlite3", delete=False) as handle:
        temporary = Path(handle.name)
    try:
        _write_catalog(temporary, formats, archives, candidates)
        temporary.replace(destination)
    finally:
        temporary.unlink(missing_ok=True)
    return destination


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--inventory", type=Path, help="observed MCS JSON")
    parser.add_argument("--matrices", type=Path, help="observed matrix JSON")
    parser.add_argument("--source-db", type=Path, help="reuse verified observations from an existing catalog")
    args = parser.parse_args()
    try:
        output = build_catalog(args.output, inventory=args.inventory, matrices=args.matrices, source_db=args.source_db)
    except (OSError, ValueError, sqlite3.Error) as exc:
        parser.error(str(exc))
    print(output)


if __name__ == "__main__":
    main()
