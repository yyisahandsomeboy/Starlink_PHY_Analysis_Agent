"""Query the AR4JA effective-code catalog and export a MATLAB matrix bundle."""

import argparse
from contextlib import closing
import json
from pathlib import Path
import sqlite3

import catalog_index as index


def _stored_h(matrix, candidate, np, sparse):
    columns = np.frombuffer(matrix.indices, dtype="<u2").astype(np.int32)
    row_ptr = np.frombuffer(matrix.indptr, dtype="<u4").astype(np.int32)
    return sparse.csr_matrix(
        (np.ones(columns.size, dtype=np.bool_), columns, row_ptr),
        shape=(candidate.p, candidate.n),
    )


def _systematic_h(response, candidate, np, sparse):
    """Assemble [A | I] from packed row-wise coefficients of p = A u."""
    popcounts = np.array([value.bit_count() for value in range(256)], dtype=np.uint8)
    row_sizes = popcounts[response].sum(axis=1) + 1
    row_ptr = np.empty(candidate.p + 1, dtype=np.int32)
    row_ptr[0] = 0
    np.cumsum(row_sizes, out=row_ptr[1:])
    columns = np.empty(int(row_ptr[-1]), dtype=np.int32)
    for row, packed in enumerate(response):
        start, end = row_ptr[row:row + 2]
        columns[start:end - 1] = np.flatnonzero(np.unpackbits(packed, bitorder="little"))
        columns[end - 1] = candidate.k + row
    return sparse.csr_matrix(
        (np.ones(columns.size, dtype=np.bool_), columns, row_ptr),
        shape=(candidate.p, candidate.n),
    )


def _mother_h(rows, ncols, np, sparse):
    row_ptr = np.empty(len(rows) + 1, dtype=np.int32)
    row_ptr[0] = 0
    np.cumsum([len(row) for row in rows], out=row_ptr[1:])
    columns = np.fromiter((column for row in rows for column in row), dtype=np.int32,
                          count=int(row_ptr[-1]))
    return sparse.csr_matrix(
        (np.ones(columns.size, dtype=np.bool_), columns, row_ptr),
        shape=(len(rows), ncols),
    )


def export_bundle(conn, candidate_id, output, *, k_b=None):
    """Write both check matrices and their 1-based MATLAB placement vectors."""
    import numpy as np
    from scipy import sparse
    from scipy.io import savemat

    from ar4ja_mother import full_rows, parity_response

    candidate = index.get_candidate(conn, candidate_id)
    details = index.candidate_details(conn, candidate)
    if k_b is None:
        observed = details["observed_mcs"]
        k_b = observed[0]["K_B"] if observed else candidate.aliases[0]
    if k_b not in candidate.aliases:
        raise ValueError(f"K_B={k_b} does not generate {candidate_id}; choose {candidate.aliases}")

    mother_k = k_b * candidate.m
    mother_n = mother_k + 3 * candidate.m
    shortened = mother_k - candidate.k
    punctured = 3 * candidate.m - candidate.p
    output = Path(output)
    if output.suffix.lower() != ".mat":
        raise ValueError("export output must have a .mat suffix")
    if output.exists():
        raise FileExistsError(f"export already exists: {output}")

    if candidate.layout == "ccsds":
        standard_matrix = index.get_standard_matrix(conn, candidate)
        if standard_matrix is None:
            raise ValueError(f"Missing CCSDS matrix for {candidate_id}")
        h_tx = _stored_h(standard_matrix, candidate, np, sparse)
        representation = "CCSDS sparse checks with the final M mother columns eliminated"
        tx_positions = np.arange(1, candidate.n + 1, dtype=np.int32)
        punctured_positions = np.arange(candidate.n + 1, mother_n + 1, dtype=np.int32)
    else:
        archive = index.get_observed_matrix(conn, candidate)
        if archive is None:
            response = parity_response(candidate.m, candidate.k, candidate.p)
            h_tx = _systematic_h(response, candidate, np, sparse)
            representation = "systematic [A | I]"
        else:
            h_tx = _stored_h(archive, candidate, np, sparse)
            representation = "archived support"
        tx_positions = np.concatenate((np.arange(shortened + 1, mother_k + 1, dtype=np.int32),
                                       np.arange(mother_k + punctured + 1, mother_n + 1, dtype=np.int32)))
        punctured_positions = np.arange(mother_k + 1, mother_k + punctured + 1, dtype=np.int32)
    h_mother = _mother_h(full_rows(k_b, candidate.m), mother_n, np, sparse)
    details["export_K_B"] = k_b
    details["H_tx_representation"] = representation
    fields = {
        "H_tx": h_tx,
        "H_mother": h_mother,
        "tx_positions": tx_positions,
        "shortened_positions": np.arange(1, shortened + 1, dtype=np.int32),
        "punctured_positions": punctured_positions,
        "N": candidate.n,
        "K": candidate.k,
        "P": candidate.p,
        "M": candidate.m,
        "K_B": k_b,
        "S": shortened,
        "D": punctured,
        "layout": candidate.layout,
        "candidate_id": candidate.id,
        "metadata_json": json.dumps(details, ensure_ascii=False),
    }
    with output.open("xb") as stream:
        try:
            savemat(stream, fields, appendmat=False, do_compression=True, oned_as="column")
        except BaseException:
            stream.close()
            output.unlink(missing_ok=True)
            raise
    return details


def _dump(value):
    print(json.dumps(value, ensure_ascii=True, indent=2))


def _parser():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db", type=Path, default=index.DEFAULT_DB, help="catalog database path")
    subcommands = parser.add_subparsers(dest="command", required=True)
    subcommands.add_parser("summary", help="display catalog dimensions and counts")
    query = subcommands.add_parser("query", help="list candidates with the given filters")
    query.add_argument("--n", type=int, help="transmitted code bits")
    query.add_argument("--k", type=int, help="information bits")
    query.add_argument("--m", type=int, help="mother submatrix size")
    mcs = query.add_mutually_exclusive_group()
    mcs.add_argument("--mcs", type=int, help="look up an observed MCS")
    mcs.add_argument("--patent-mcs", type=int, help="query an example's dimensions (Figure 4)")
    query.add_argument("--json", action="store_true", help="include evidence and aliases as JSON")
    show = subcommands.add_parser("show", help="show evidence and aliases for one candidate")
    show.add_argument("candidate_id")
    export = subcommands.add_parser("export", help="write one .mat matrix bundle")
    export.add_argument("candidate_id")
    export.add_argument("output", type=Path)
    export.add_argument("--k-b", type=int, choices=(2, 4, 8), help="select a compatible mother alias")
    return parser


def main():
    parser = _parser()
    args = parser.parse_args()
    try:
        with closing(index.connect(args.db)) as db:
            if args.command == "summary":
                _dump(index.summary(db))
            elif args.command == "query":
                candidates = index.find_candidates(db, n=args.n, k=args.k, m=args.m,
                                                   observed_mcs=args.mcs, patent_mcs=args.patent_mcs)
                if args.json:
                    _dump([index.candidate_details(db, item) for item in candidates])
                else:
                    print("candidate_id\tN\tK\tP\tM\tK_B aliases\tobserved H\tcode origin")
                    for item in candidates:
                        aliases = ",".join(str(blocks) for blocks in item.aliases)
                        observed = "yes" if item.observed_sha256 else "-"
                        print(f"{item.id}\t{item.n}\t{item.k}\t{item.p}\t{item.m}"
                              f"\t{aliases}\t{observed}\t{item.priority_class}")
                    print(f"{len(candidates)} candidate(s)")
            elif args.command == "show":
                candidate = index.get_candidate(db, args.candidate_id)
                _dump(index.candidate_details(db, candidate))
            else:
                export_bundle(db, args.candidate_id, args.output, k_b=args.k_b)
                print(f"Exported {args.candidate_id} to {args.output}")
    except (OSError, ValueError, sqlite3.Error, ImportError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
