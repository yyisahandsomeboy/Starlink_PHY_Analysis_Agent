"""CCSDS TM high-rate C2 code from 131.0-B-6, 8.3 (wire rate 223/255)."""
import numpy as np
from scipy import sparse

from common import Bundle, profile, qc_matrix

Z = 511
SOURCE = ("https://ccsds.org/wp-content/uploads/gravity_forms/"
          "5-448e85c647331d9cbaf66c096458bdd5/2026/06/131x0b6ec1.pdf#page=55")

# Each pair gives the nonzero positions of one circulant's first row (Table 8-1).
FIRST_ROW_PAIRS = (
    ((0, 176), (12, 239), (0, 352), (24, 431), (0, 392), (151, 409),
     (0, 351), (9, 359), (0, 307), (53, 329), (0, 207), (18, 281),
     (0, 399), (202, 457), (0, 247), (36, 261)),
    ((99, 471), (130, 473), (198, 435), (260, 478), (215, 420), (282, 481),
     (48, 396), (193, 445), (273, 430), (302, 451), (96, 379), (191, 386),
     (244, 467), (364, 470), (51, 382), (192, 414)),
)

# For each of the two parity blocks, these information groups have odd-weight
# generator circulants in Annex C, Table C-1. Their parities determine the
# parity of that entire 511-bit block, fixing the two coset choices.
ODD_INFO_BLOCKS = ((5, 6, 8, 9, 10, 13), (4, 5, 7, 9, 10, 11, 12, 13))


def profiles():
    yield profile(
        "ccsds-8160-7136", "ccsds", 8160, 7136,
        standard="CCSDS 131.0-B-6 (2026), TM high-rate C2",
        clause="8.3.2-8.3.5, Table 8-1, Annex C Table C-1",
        url=SOURCE,
        parameters={"z": Z, "basic_n": 8176, "basic_k": 7156, "subcode_k": 7154,
                    "virtual_fill": 18, "transmitted_zero_fill": 2},
        independent="All 28 generator circulants compared with MathWorks Satellite Communications Toolbox; "
                    "independent R2024b nonzero codeword, data/ccsds_sources.md",
    )


def build(row, options):
    if options:
        raise ValueError("CCSDS C2 uses a fixed single-codeword layout")
    pairs = np.array(FIRST_ROW_PAIRS)
    basic = qc_matrix(pairs[:, :, 0], Z) + qc_matrix(pairs[:, :, 1], Z)
    group_rows = np.zeros((2, 16), dtype=np.uint8)
    for j, blocks in enumerate(ODD_INFO_BLOCKS):
        group_rows[j, list(blocks) + [14 + j]] = 1
    subcode = sparse.vstack((basic, sparse.csr_matrix(group_rows.repeat(Z, axis=1))), format="csr")
    mother = sparse.block_diag((subcode, sparse.eye(2, dtype=np.uint8)), format="csr")

    # Keep the regular original graph for mother-domain decoding. The last
    # row of each basic 511-row group is redundant, since their sum is zero.
    independent_rows = np.ones(mother.shape[0], dtype=bool)
    independent_rows[[Z - 1, 2 * Z - 1]] = False
    tx = np.arange(18, 8178)
    checks = mother[independent_rows, 18:].tocsr()
    return Bundle(mother, tx, np.arange(18), checks, {
        "input": "One 8160-bit encoder-output codeword, after de-randomization if applicable, without the attached sync marker",
        "information": "7136 systematic bits, 1022 parity bits, then two transmitted zeros",
        "effective_k": 7136,
        "basic_check_rank": 1020,
        "mother_note": "First 8176 columns describe the systematic subcode before shortening. "
                       "Two additional constrained columns represent the transmitted zero fill.",
        "wire_independent": "data/ccsds_sources.md (native MathWorks R2024b fixture, entire fixed layout)",
    })


def conditional(n, k=None):
    return []
