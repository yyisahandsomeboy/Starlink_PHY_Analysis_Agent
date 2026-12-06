"""3GPP TS 38.212 single LDPC code block, from mother columns to d or f order."""
import csv
from functools import lru_cache
from pathlib import Path

import numpy as np

from common import Bundle, profile, qc_matrix


STANDARD = "3GPP TS 38.212 V19.3.0 (Release 19)"
URL = "https://www.etsi.org/deliver/etsi_ts/138200_138299/138212/19.03.00_60/ts_138212v190300p.pdf#page=21"
CLAUSE = "5.2.2, 5.3.2 (tables 5.3.2-1 to -3), 5.4.2.1 to 5.4.2.2"
DATA = Path(__file__).resolve().parents[1] / "data"
# Table 5.3.2-1: the set index selects one of eight shift coefficients per edge.
LIFTS = (
    (2, 4, 8, 16, 32, 64, 128, 256), (3, 6, 12, 24, 48, 96, 192, 384),
    (5, 10, 20, 40, 80, 160, 320), (7, 14, 28, 56, 112, 224),
    (9, 18, 36, 72, 144, 288), (11, 22, 44, 88, 176, 352),
    (13, 26, 52, 104, 208), (15, 30, 60, 120, 240),
)
LIFT_INDEX = {z: i for i, group in enumerate(LIFTS) for z in group}
SHAPES = {1: (46, 68), 2: (42, 52)}
RV_OFFSETS = {1: (0, 17, 33, 56), 2: (0, 13, 25, 43)}
MODULATION_ORDERS = (1, 2, 4, 6, 8, 10)
# (BG, Z, E, rv, Qm, filler, Ncb) for independent wire vectors in nr_reference.npz.
RATE_REFERENCE_CASES = {
    (1, 24, 1456, 0, 2, 11, 1571), (1, 24, 1692, 1, 4, 12, 1558),
    (1, 24, 2292, 2, 6, 13, 1545), (1, 24, 3256, 3, 8, 14, 1532),
    (2, 16, 672, 0, 2, 11, 787), (2, 16, 908, 1, 4, 12, 774),
    (2, 16, 1506, 2, 6, 13, 761), (2, 16, 2472, 3, 8, 14, 748),
}


@lru_cache(maxsize=2)
def _shift_tables(bg):
    rows, cols = SHAPES[bg]
    tables = np.full((8, rows, cols), -1, dtype=np.int16)
    with (DATA / f"nr_bg{bg}.csv").open(encoding="ascii", newline="") as stream:
        records = csv.reader(stream, delimiter=";")
        next(records)
        next(records)
        for fields in records:
            if fields[0]:
                row = int(fields[0])
            tables[:, row, int(fields[1])] = [int(x) for x in fields[2:]]
    return tables


def profiles():
    for bg, (rows, cols) in SHAPES.items():
        for z in sorted(LIFT_INDEX):
            yield profile(f"nr-bg{bg}-z{z}", "nr", (cols - 2) * z, (cols - rows) * z,
                          standard=STANDARD, clause=CLAUSE, url=URL,
                          parameters={"bg": bg, "z": z, "i_ls": LIFT_INDEX[z]},
                          independent="MATLAB 5G Toolbox nrLDPCEncode, one nonzero word per lift; data/nr_reference.npz")


def _integer(options, key, default=None):
    value = options.get(key, default)
    if type(value) is not int:
        raise ValueError(f"NR option {key} must be an integer")
    return value


def build(record, options):
    unknown = options.keys() - {"e", "rv", "qm", "filler", "ncb"}
    if unknown:
        raise ValueError(f"Unknown NR options: {sorted(unknown)}")
    bg, z = (record["parameters"][key] for key in ("bg", "z"))
    n, k = record["n"], record["k"]
    mother = qc_matrix(_shift_tables(bg)[LIFT_INDEX[z]], z)
    columns = np.arange(2 * z, n + 2 * z, dtype=np.int64)
    if not options:
        return Bundle(mother, columns, [],
                      details={"stage": "d: clause 5.3.2 encoder output, no filler, before rate matching",
                               "wire_independent": f"nr_reference.npz:d_{bg}_{z}",
                               "effective_k": k, "first_punctured_bits": 2 * z})

    if not {"rv", "e", "qm"} <= options.keys():
        raise ValueError("A rate-matched NR block needs e (single-block length), rv and qm")
    e, rv, qm = (_integer(options, key) for key in ("e", "rv", "qm"))
    filler = _integer(options, "filler", 0)
    ncb = _integer(options, "ncb", n)
    if e < 1 or qm not in MODULATION_ORDERS or e % qm:
        raise ValueError("NR e must be positive and divisible by the physical channel's qm (1,2,4,6,8,10)")
    if rv not in range(4) or not 0 <= filler < k or not 1 <= ncb <= n:
        raise ValueError(f"NR needs rv=0..3, 0 <= filler < {k}, and 1 <= ncb <= {n}")
    shortened = np.arange(k - filler, k, dtype=np.int64)
    k0 = (RV_OFFSETS[bg][rv] * ncb // n) * z
    circular = (np.arange(ncb, dtype=np.int64) + k0) % ncb + 2 * z
    available = circular[(circular < k - filler) | (circular >= k)]
    if not available.size:
        raise ValueError("NR circular buffer contains only NULL filler bits")
    selected = np.resize(available, e)
    tx = selected.reshape(qm, e // qm).T.ravel()
    checked = (bg, z, e, rv, qm, filler, ncb) in RATE_REFERENCE_CASES
    return Bundle(mother, tx, shortened,
                  details={"stage": "f: one isolated rate-matched block, channel-descrambled modulation-bit order",
                           "wire_independent": f"nr_reference.npz:r_{bg}_{rv}_f" if checked else None,
                           "e": e, "rv": rv, "qm": qm, "ncb": ncb, "k0": k0,
                           "filler": filler, "effective_k": k - filler,
                           "first_punctured_bits": 2 * z})


def conditional(n, k=None):
    if n < 1 or (k is not None and not 1 <= k <= 22 * 384):
        return
    missing = ["BG and Zc (or the transport/segmentation parameters that select them)",
               "rv and modulation order qm", "Ncb: full or limited circular-buffer length"]
    if k is None:
        missing.append("non-filler information length K' or trailing filler count")
    yield {"family": "nr", "reason": "NR circular-buffer selection can puncture or repeat a code block to E bits; "
           "E alone does not identify its mother. Physical-channel scheduling determines the allowed E and Qm.",
           "missing": missing, "options": {"e": int(n)}}
