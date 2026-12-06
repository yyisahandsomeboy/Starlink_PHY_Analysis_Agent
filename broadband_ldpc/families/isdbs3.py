"""ARIB STD-B44 ISDB-S3 main and shortened TMCC inner codes."""

import json
from functools import lru_cache
from pathlib import Path

import numpy as np

from common import Bundle, accumulator_matrix, profile

STANDARD = "ARIB STD-B44 Version 2.1-E1"
URL = "https://www.arib.or.jp/english/html/overview/doc/6-STD-B44v2_1-E1.pdf"
REFERENCE = (
    "isdb-rs 26c0e5a26d718c0847c35d31f96bbb44c796bf11; all address rows "
    "and complete sparse check supports. See data/isdbs3_sources.md."
)
MOTHER_N = 44880
GROUP_SIZE = 374
TMCC_HEAD_ZEROS = 1870
TMCC_K = 9614
TMCC_MOTHER_RATE = 61
RATES = ((41, "1/3"), (49, "2/5"), (61, "1/2"), (73, "3/5"), (81, "2/3"),
         (89, "3/4"), (93, "7/9"), (97, "4/5"), (101, "5/6"), (105, "7/8"), (109, "9/10"))


@lru_cache(maxsize=1)
def _tables():
    path = Path(__file__).resolve().parents[1] / "data/isdbs3_tables.json"
    return json.loads(path.read_text(encoding="ascii"))


def _profile(rate, nominal, tmcc=False):
    mother_k = GROUP_SIZE * rate
    information = TMCC_K if tmcc else mother_k
    return profile(
        "isdbs3-tmcc" if tmcc else f"isdbs3-main-{rate}-120", "isdbs3",
        information + MOTHER_N - mother_k, information, standard=STANDARD,
        clause="3.5 and Fig. 3.2-5; 3.4 (2) Appendix 1" if tmcc
               else "3.4 (2), Appendix 1 and Table 3.2-1",
        url=URL, independent=REFERENCE, layout="tmcc-shortened" if tmcc else "main",
        parameters={"mother_n": MOTHER_N, "mother_k": mother_k, "rate_numerator": rate,
                    "mother_rate": f"{rate}/120", "nominal_mother_rate": nominal,
                    "group_size": GROUP_SIZE},
    )


def profiles():
    for rate, nominal in RATES:
        yield _profile(rate, nominal)
    yield _profile(TMCC_MOTHER_RATE, "1/2", tmcc=True)


def build(row, options):
    if options:
        raise ValueError("ISDB-S3 profiles specify fixed encoder output layouts")
    params = row["parameters"]
    rate = params["rate_numerator"]
    mother = accumulator_matrix(_tables()[str(rate)], MOTHER_N, GROUP_SIZE)
    if row["layout"] == "tmcc-shortened":
        k = params["mother_k"]
        stop = TMCC_HEAD_ZEROS + TMCC_K
        tx = np.r_[np.arange(TMCC_HEAD_ZEROS, stop), np.arange(k, MOTHER_N)]
        shortened = np.r_[np.arange(TMCC_HEAD_ZEROS), np.arange(stop, k)]
        h_tx = mother[:, tx]
        stage = ("One 31680-bit TMCC signal collected in slot order from a complete frame, "
                 "including dispersed TMCC data and outer BCH bits followed by inner parity.")
    else:
        tx = np.arange(MOTHER_N)
        shortened = np.empty(0, dtype=int)
        h_tx = mother
        stage = ("One complete main-signal LDPC word in encoder order after undoing applicable "
                 "bit interleaving. Its information area includes the dispersed slot header, "
                 "data, outer BCH and stuffing bits.")
    return Bundle(mother, tx, shortened, h_tx, {
        "effective_k": row["k"], "input_stage": stage,
        "wire_independent": f"data/isdbs3_reference.json#{row['id']}",
    })


def conditional(n, k=None):
    return []
