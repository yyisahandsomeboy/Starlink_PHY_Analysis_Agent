"""Read-only adapter for the exact upstream AR4JA release bundled for offline use."""
from contextlib import closing
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import sqlite3
import subprocess
import sys
import tempfile

from scipy.io import loadmat
from common import Bundle, profile

DIR = Path(__file__).resolve().parents[1] / "vendor/ar4ja"
PIN = "56ee29227d52ffddc674faf51b1eab4a65f4b093"
SOURCE = "https://github.com/yyisahandsomeboy/Starlink_PHY_Analysis_Agent/tree/" + PIN
PREFIX = "ar4ja-"


@lru_cache()
def verify_lock():
    lock = json.loads((DIR / "LOCK.json").read_text())
    if lock["commit"] != PIN:
        raise ValueError("AR4JA revision mismatch")
    for name, digest in lock["sha256"].items():
        if hashlib.sha256((DIR / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Pinned AR4JA file mismatch: {name}")
    return PIN


def connect():
    verify_lock()
    db = sqlite3.connect((DIR / "catalog.sqlite3").as_uri() + "?mode=ro", uri=True)
    db.row_factory = sqlite3.Row
    return db


def _record(db, c):
    n, k, m = c["n"], c["k"], c["m"]
    std = c["layout"] == "ccsds"
    observed = bool(c["observed_sha256"])
    id = PREFIX + ("ccsds-" if std else "") + f"{n}-{k}-{m}"
    obs = (
        [
            json.loads(r[0])
            for r in db.execute(
                "select record from observed_mcs where n=? and k=? and m=? order by mcs", (n, k, m)
            )
        ]
        if observed
        else []
    )
    captured = [{"mcs": r["mcs"], "evidence": r["evidence"]} for r in obs]
    clause = "8.4" if std else "recorded transfer relation" if observed else "fixed-prefix-8"
    url = (
        db.execute("select value from metadata where key='ccsds_standard'").fetchone()[0]
        if std
        else SOURCE
    )
    return profile(
        id,
        "ar4ja",
        n,
        k,
        standard="CCSDS 131.0-B-6" if std else None,
        clause=clause,
        url=url,
        parameters={
            "m": m,
            "upstream_id": id[len(PREFIX) :],
            "revision": PIN,
            "k_b_aliases": [b for i, b in enumerate((2, 4, 8)) if c["alias_mask"] & (1 << i)],
        },
        origin="standard" if std else "observed" if observed else "batch",
        independent="Pinned catalog reference encoder comparison; see upstream README"
        if std
        else None,
        capture=captured or None,
        layout=c["layout"],
        self_check="Stored CSR in the checksum-verified upstream database"
        if std or observed
        else "Generated on demand. Export checks dimensions and position map.",
    )


def query(n, k=None, expand=False):
    conditions, args = ["n=?"], [n]
    if k is not None:
        conditions.append("k=?")
        args.append(k)
    where = " AND ".join(conditions)
    generic = "layout='prefix' AND observed_sha256 IS NULL"
    with closing(connect()) as db:
        count = db.execute(
            f"SELECT count(*) FROM candidate WHERE {where} AND {generic}", args
        ).fetchone()[0]
        select = where if expand else f"{where} AND NOT ({generic})"
        rows = [
            _record(db, c)
            for c in db.execute(f"SELECT * FROM candidate WHERE {select} ORDER BY k,m", args)
        ]
    return rows, count


def lookup(id):
    if not id.startswith(PREFIX):
        raise ValueError("Expected ar4ja- ID")
    suffix = id[len(PREFIX) :]
    std = suffix.startswith("ccsds-")
    parts = suffix.removeprefix("ccsds-").split("-")
    if len(parts) != 3 or not all(p.isascii() and p.isdecimal() for p in parts):
        raise ValueError("Invalid AR4JA ID")
    with closing(connect()) as db:
        c = db.execute(
            "select * from candidate where n=? and k=? and m=? and layout=?",
            (*map(int, parts), "ccsds" if std else "prefix"),
        ).fetchone()
        if c is None:
            raise ValueError(f"Unknown ID: {id}")
        return _record(db, c)


def summary():
    with closing(connect()) as db:
        return {
            key: db.execute(sql).fetchone()[0]
            for key, sql in {
                "standard": "select count(*) from standard_h",
                "observed": "select count(*) from archived_h",
                "batch": "select count(*) from candidate where layout='prefix' and observed_sha256 is null",
            }.items()
        }


def build(row, options):
    if set(options) - {"k_b"}:
        raise ValueError("AR4JA supports only k_b (an existing mother alias)")
    verify_lock()
    with tempfile.TemporaryDirectory() as folder:
        out = Path(folder) / "ar4ja.mat"
        args = [
            sys.executable,
            "-B",
            str(DIR / "catalog.py"),
            "export",
            row["parameters"]["upstream_id"],
            str(out),
        ]
        if "k_b" in options:
            args += ["--k-b", str(options["k_b"])]
        result = subprocess.run(args, capture_output=True, text=True, errors="replace")
        if result.returncode:
            raise ValueError(result.stderr.strip() or "AR4JA export failed")
        bundle = loadmat(out)
    return Bundle(
        bundle["H_mother"],
        bundle["tx_positions"].ravel() - 1,
        bundle["shortened_positions"].ravel() - 1,
        bundle["H_tx"],
        {
            "upstream": json.loads(bundle["metadata_json"].item()),
            "revision": PIN,
            "effective_k": row["k"],
            "input": "one LDPC codeword in upstream transmitted bit order",
        },
    )
