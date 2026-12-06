"""Sparse binary matrices and single-codeword wire-position maps (zero based)."""
from dataclasses import dataclass, field
import numpy as np
from scipy import sparse


def profile(
    id,
    family,
    n,
    k,
    *,
    standard,
    clause,
    url,
    parameters=None,
    independent=None,
    capture=None,
    layout="standard",
    origin="standard",
    reason=None,
    self_check=None,
):
    if origin == "hypothesis" and not reason:
        raise ValueError("A hypothesis needs a specific reason for testing this configuration")
    return dict(
        id=id,
        family=family,
        n=int(n),
        k=int(k),
        standard=standard,
        clause=clause,
        url=url,
        parameters=parameters or {},
        independent=independent,
        capture=capture,
        layout=layout,
        origin=origin,
        reason=reason,
        self_check=self_check or "Baseline configuration covered by family regression tests",
    )


@dataclass
class Bundle:
    mother: object
    tx: object
    shortened: object
    h_tx: object = None
    details: dict = field(default_factory=dict)


def accumulator_matrix(addresses, n, group_size):
    """Lift the first information column of each group and add parity accumulator checks."""
    k = len(addresses) * group_size
    parity_count = n - k
    if parity_count <= 0 or parity_count % group_size:
        raise ValueError("Parity section must contain a positive integral number of groups")
    offsets = np.arange(group_size, dtype=np.int32)
    shifts = offsets * (parity_count // group_size)
    rows, cols = [], []
    for group, seeds in enumerate(addresses):
        anchors = np.asarray(seeds, dtype=np.int32)
        if np.any(anchors < 0) or np.any(anchors >= parity_count):
            raise ValueError("Accumulator address outside the parity section")
        rows.append(((anchors[:, None] + shifts) % parity_count).ravel())
        cols.append(np.tile(group * group_size + offsets, len(anchors)))
    parity = np.arange(parity_count, dtype=np.int32)
    rows.extend((parity, parity[1:]))
    cols.extend((k + parity, k + parity[:-1]))
    row, col = np.concatenate(rows), np.concatenate(cols)
    h = sparse.csr_matrix((np.ones(row.size, np.uint8), (row, col)), shape=(parity_count, n))
    return binary_csr(h)


def qc_matrix(base, z):
    """Expand right shifts: check i in a block uses variable (i + shift) mod z."""
    a = np.asarray(base, dtype=np.int64)
    r, c = np.nonzero(a >= 0)
    i = np.arange(z)
    rows = (r[:, None] * z + i).ravel()
    cols = (c[:, None] * z + (i + a[r, c, None]) % z).ravel()
    return sparse.csr_matrix(
        (np.ones(rows.size, dtype=np.uint8), (rows, cols)), shape=(a.shape[0] * z, a.shape[1] * z)
    )


def binary_csr(matrix):
    """Canonical row supports over GF(2), including cancellations of duplicate entries."""
    out = sparse.csr_matrix(matrix, dtype=np.uint8, copy=True)
    out.sum_duplicates()
    out.data &= 1
    out.eliminate_zeros()
    out.sort_indices()
    return out


def _indices(array, size, name):
    v = np.asarray(array)
    if v.ndim != 1 or (v.size and v.dtype.kind not in "iu"):
        raise ValueError(f"{name} must be a one-dimensional list of integer columns")
    if v.size and (v.min() < 0 or v.max() >= size):
        raise ValueError(f"{name} is outside the mother matrix")
    return v.astype(np.int64)


def transmitted_checks(mother, tx, shortened):
    """Project ker(H) with shortened columns fixed to zero. Preserve repetitions and order."""
    width = mother.shape[1]
    unique, first, inv = np.unique(tx, return_index=True, return_inverse=True)
    inv = inv.reshape(-1)
    hidden = np.ones(width, dtype=bool)
    hidden[unique] = False
    hidden[shortened] = False
    kept = mother[:, unique].tocsr()
    if not hidden.any():
        rows, cols = kept.nonzero()
        checks = sparse.csr_matrix(
            (np.ones(rows.size, np.uint8), (rows, first[cols])), shape=(kept.shape[0], len(tx))
        )
        checks = checks[np.diff(checks.indptr) > 0]
    else:
        # Row-reduce only the unobserved variables. Rows with no hidden coefficient
        # form the entire set of constraints that can be tested on the observations.
        lost = mother[:, hidden].tocsr()
        pivots = {}
        col_list, row_ptr = [], [0]
        for r in range(mother.shape[0]):
            h = sum(1 << int(j) for j in lost.indices[lost.indptr[r] : lost.indptr[r + 1]])
            v = sum(1 << int(j) for j in kept.indices[kept.indptr[r] : kept.indptr[r + 1]])
            while h:
                p = h.bit_length() - 1
                if p not in pivots:
                    pivots[p] = (h, v)
                    break
                pivot_h, pivot_v = pivots[p]
                h ^= pivot_h
                v ^= pivot_v
            if not h and v:
                # Dense projected rows are unpacked in compiled NumPy code.
                buf = v.to_bytes((v.bit_length() + 7) // 8, "little")
                idx = np.flatnonzero(np.unpackbits(np.frombuffer(buf, np.uint8), bitorder="little"))
                col_list.extend(first[idx].tolist())
                row_ptr.append(len(col_list))
        checks = sparse.csr_matrix(
            (np.ones(len(col_list), np.uint8), col_list, row_ptr), shape=(len(row_ptr) - 1, len(tx))
        )
    dup = np.flatnonzero(np.arange(len(tx)) != first[inv])
    if dup.size:
        pair_cols = np.column_stack((first[inv[dup]], dup)).ravel()
        eq = sparse.csr_matrix(
            (np.ones(pair_cols.size, np.uint8), pair_cols, np.arange(0, pair_cols.size + 1, 2)),
            shape=(dup.size, len(tx)),
        )
        checks = sparse.vstack((checks, eq), format="csr")
    checks.sort_indices()
    return checks


def finish(bundle):
    mother = binary_csr(bundle.mother)
    width = mother.shape[1]
    tx = _indices(bundle.tx, width, "tx")
    shortened = _indices(bundle.shortened, width, "shortened")
    if (
        tx.size == 0
        or np.intersect1d(tx, shortened).size
        or len(np.unique(shortened)) != len(shortened)
    ):
        raise ValueError("Invalid overlap, empty transmission, or duplicated shortened position")
    checks = (
        transmitted_checks(mother, tx, shortened)
        if bundle.h_tx is None
        else binary_csr(bundle.h_tx)
    )
    if checks.shape[1] != len(tx):
        raise ValueError("Wrong transmitted check matrix width")
    return Bundle(mother, tx, shortened, checks, bundle.details or {})
