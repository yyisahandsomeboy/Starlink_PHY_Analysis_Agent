"""CMMB single-codeword LDPC coding, GY/T 220.1-2006 §5.2 and Annexes C/D."""
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy import sparse

from common import Bundle, profile


N = 9216
SOURCE = "https://www.nrta.gov.cn/art/2020/6/2/art_3715_51445.html"
TABLES = Path(__file__).resolve().parents[1] / "data/cmmb_tables.npz"
RATES = {4608: ("1/2", "half"), 6912: ("3/4", "three_quarters")}


def profiles():
    for k, (rate, _) in RATES.items():
        yield profile(
            f"cmmb-{N}-{k}", "cmmb", N, k, standard="GY/T 220.1-2006",
            clause="5.2 Table 3, equations (10)-(11), normative Annexes C and D",
            url=SOURCE, parameters={"rate": rate},
            independent="Matrix seeds match both codebooks in US20120284584A1; "
                        "secondary published transcription, no external encoder vector.",
            self_check="All Annex D rows and Annex C map checked. Full parity rank, nonzero "
                       "self-generated reference word and one-bit negative control for each rate.",
        )


@lru_cache(maxsize=2)
def _coefficients(k):
    _, label = RATES[k]
    with np.load(TABLES, allow_pickle=False) as archive:
        seeds = archive[f"seed_{label}"].astype(np.int32)
        order = archive[f"order_{label}"].astype(np.int32)
    return seeds, order


def build(row, options):
    if options:
        raise ValueError("CMMB uses the fixed codeword layouts in GY/T 220.1-2006.")
    k = row["k"]
    r = N - k
    seeds, order = _coefficients(k)
    # Each following block of check rows shifts all column addresses by 36.
    offsets = 36 * np.arange(256, dtype=np.int32)[:, None, None]
    supports = np.sort((seeds + offsets) % N, axis=2).reshape(r, -1)
    width = supports.shape[1]
    wire_checks = sparse.csr_matrix(
        (np.ones(supports.size, dtype=np.uint8), supports.ravel(),
         np.arange(0, supports.size + 1, width, dtype=np.int32)), shape=(r, N)
    )

    # Annex C maps [parity, information] coordinates into wire coordinates.
    # The exported mother uses [information, parity], and Annex D uses wire order.
    mother_to_wire = np.concatenate((order[r:], order[:r]))
    tx = np.argsort(mother_to_wire)
    mother = wire_checks[:, mother_to_wire]
    return Bundle(
        mother, tx, [], wire_checks,
        {"effective_k": k, "mother_order": "[information, parity]",
         "stage": "One ordered LDPC encoder-output codeword, after reversing the clause 5.3 "
                  "multi-codeword PHY bit interleaver at the receiver.",
         "independent_scope": "All numerical seed addresses of both H matrices cross-checked "
                              "against US20120284584A1. Wire mapping follows Annex C."},
    )


def conditional(n, k=None):
    return []
