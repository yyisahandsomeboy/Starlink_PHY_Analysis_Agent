"""ABS-S receiver evidence and explicitly attributed satellite-broadcast patent candidates."""
from fractions import Fraction
from pathlib import Path

import numpy as np

from common import Bundle, profile, qc_matrix


N = 15360
PATENT = "https://patents.google.com/patent/CN101150730B/zh"
TABLES = Path(__file__).resolve().parents[1] / "data/abs_s_patent_tables.npz"
APPENDICES = dict(zip("ABCDEFGHIJ", ("1/4", "2/5", "1/2", "3/5", "2/3", "3/4",
                                    "4/5", "5/6", "13/15", "9/10")))
# GY/T 400-2024, table 3. Keep the modulation restrictions when filtering by K.
MODCOD = {
    "QPSK": ("1/2", "3/5", "2/3", "3/4", "4/5", "5/6", "13/15", "9/10"),
    "8PSK": ("3/5", "2/3", "3/4", "5/6", "13/15", "9/10"),
}


def profiles():
    for appendix, rate in APPENDICES.items():
        if rate in MODCOD["QPSK"]:
            relevance = "This rate is listed in the separate GY/T 400-2024 receiver Table 3."
        else:
            relevance = "This patent rate extends beyond the QPSK/8PSK receiver Table 3."
        if appendix == "F":
            relevance += (" At block row 54 this candidate follows CN101150730A and "
                          "WO2008034285A1, (54,348,18). The CN101150730B scan prints "
                          "(54,34,18) in paragraph [1675].")
        yield profile(
            f"abs-s-patent-{rate.replace('/', '_')}-{N}", "abs-s", N, int(N * Fraction(rate)),
            standard=None, clause=f"CN101150730 A/B, appendix {appendix}, QC expansion and Fig. 9",
            url=PATENT, origin="hypothesis", layout="patent-encoder-output",
            parameters={"rate": rate, "z": 32, "appendix": appendix},
            reason=f"Appendix {appendix} defines this specific 15360-bit, rate-{rate} code "
                   "for satellite video broadcasting. The inventors include authors of the "
                   f"ABS-S system description. {relevance} Formal matrix identity with "
                   "the ABS-S air-interface specification is unverified.",
            self_check="Checked numerical tables, column-degree histogram, full parity "
                       "rank, nonzero systematic word and single-bit negative control.",
        )


def build(row, options):
    if options:
        raise ValueError("The patent specifies each QC code and bit layout explicitly.")
    k = row["k"]
    with np.load(TABLES, allow_pickle=False) as archive:
        block_rows, block_cols, shifts = archive[row["parameters"]["appendix"]].T
    base = np.full(((N - k)//32, N//32), -1, dtype=np.int16)
    base[block_rows, block_cols] = shifts
    h = qc_matrix(base, 32)
    return Bundle(
        h, np.arange(N), [], h,
        {"effective_k": k, "stage": "One patent encoder-output word, before the modulation "
         "mapper, pilot/header insertion and symbol scrambling in Fig. 9.",
         "information": "K systematic positions followed by N-K parity positions.",
         "wire_independent": None,
         "normative_abs_s_matrix_verified": False},
    )


def conditional(n, k=None):
    if n != N:
        return
    modes = [
        {"modulation": modulation, "nominal_rate": rate, "nominal_k": int(N * Fraction(rate))}
        for modulation, rates in MODCOD.items()
        for rate in rates
        if k is None or k == N * Fraction(rate)
    ]
    if modes:
        yield {
            "family": "abs-s",
            "n": N,
            "modes": modes,
            "reason": "Reported 15360-bit ABS-S LDPC codeword and broadcast receiver rates. "
                      "K, when supplied, is compared to N times the nominal rate.",
            "missing": ["parity-check supports confirmed against the normative ABS-S specification",
                        "normative transmitted-bit to column mapping for this receiver mode"],
            "sources": [
                "https://gdj.jl.gov.cn/zwgk/tzgg/202406/P020240613561973759969.pdf#page=14",
                "https://m.c114.com.cn/w167-365903.html",
            ],
            "capture": None,
        }
