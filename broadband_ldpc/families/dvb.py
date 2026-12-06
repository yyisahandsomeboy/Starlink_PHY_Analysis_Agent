"""DVB-S2/S2X LDPC FECFRAME in encoder order after inverse PHY processing."""
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy import sparse

from common import Bundle, binary_csr, profile

DATA = Path(__file__).resolve().parents[1] / "data"
STANDARDS = {
    "s2": ("ETSI EN 302 307-1 V1.4.1", "https://www.etsi.org/deliver/etsi_en/302300_302399/30230701/01.04.01_60/en_30230701v010401p.pdf"),
    "s2x": ("ETSI EN 302 307-2 V1.4.1", "https://www.etsi.org/deliver/etsi_en/302300_302399/30230702/01.04.01_60/en_30230702v010401p.pdf"),
}
REFERENCE = "https://ssd.mathworks.com/supportfiles/spc/satcom/DVB/s2xLDPCParityMatrices.zip"
FRAME_NAMES = {64800: "normal", 32400: "medium", 16200: "short"}
# Table 19a: base matrix, mode suffix, shortened systematic bits Xs, parity period P, punctures Xp.
VL_SNR = (
    ("dvb-s2x-normal-2-9", "normal-2-9", 0, 15, 3240),
    ("dvb-s2x-medium-1-5", "medium-1-5", 640, 25, 980),
    ("dvb-s2x-medium-11-45", "medium-11-45", 0, 15, 1620),
    ("dvb-s2x-medium-1-3", "medium-1-3", 0, 13, 1620),
    ("dvb-s2-short-1-4", "short-1-5-sf2", 560, 30, 250),
    ("dvb-s2x-short-11-45", "short-11-45-sf2", 0, 15, 810),
    ("dvb-s2-short-1-4", "short-1-5", 0, 10, 1224),
    ("dvb-s2x-short-4-15", "short-4-15", 0, 8, 1224),
    ("dvb-s2-short-1-3", "short-1-3", 0, 8, 1224),
)


@lru_cache(maxsize=1)
def _tables():
    rows = json.loads((DATA / "dvb_tables.json").read_text(encoding="ascii"))
    return {
        f"dvb-{r['system']}-{FRAME_NAMES[r['frame']]}-{r['code'].replace('/', '-')}": r
        for r in rows
    }


def _profile(mother_id, suffix=None, shortened=0, period=0, punctures=0):
    table = _tables()[mother_id]
    n = table["frame"]
    k = len(table["addresses"]) * 360
    system = "s2x" if suffix else table["system"]
    name, url = STANDARDS[system]
    mother_name = STANDARDS[table["system"]][0]
    clause = f"5.3.2; {mother_name} table {table['table']}"
    if suffix:
        clause += "; EN 302 307-2 5.5.2.6 tables 19a-19d"
    return profile(
        f"dvb-s2x-vlsnr-{suffix}" if suffix else mother_id, "dvb",
        n - shortened - punctures, k - shortened, standard=name, clause=clause, url=url,
        parameters={"mother_id": mother_id, "mother_n": n, "mother_k": k,
                    "code_identifier": table["code"], "frame_type": FRAME_NAMES[n],
                    "shortened": shortened, "puncture_period": period, "puncture_count": punctures},
        independent=REFERENCE, layout="vl-snr" if suffix else "standard",
    )


def profiles():
    for mother_id in _tables():
        yield _profile(mother_id)
    for row in VL_SNR:
        yield _profile(*row)


def _matrix(table):
    n = table["frame"]
    k = 360 * len(table["addresses"])
    parity_count = n - k
    offsets = np.arange(360, dtype=np.int32)
    shift = offsets * (parity_count // 360)
    rows, cols = [], []
    for group, seeds in enumerate(table["addresses"]):
        rows.append(((np.asarray(seeds, dtype=np.int32)[:, None] + shift) % parity_count).ravel())
        cols.append(np.tile(360 * group + offsets, len(seeds)))
    parity = np.arange(parity_count, dtype=np.int32)
    rows.extend((parity, parity[1:]))
    cols.extend((k + parity, k + parity[:-1]))
    row = np.concatenate(rows)
    col = np.concatenate(cols)
    return sparse.csr_matrix((np.ones(len(row), np.uint8), (row, col)), shape=(parity_count, n))


def build(row, options):
    if options:
        raise ValueError("DVB profiles use fixed LDPC bit layouts; no options accepted")
    params = row["parameters"]
    mother = _matrix(_tables()[params["mother_id"]])
    k = params["mother_k"]
    s = params["shortened"]
    parity_count = mother.shape[0]
    keep = np.ones(parity_count, dtype=bool)
    keep[params["puncture_period"] * np.arange(params["puncture_count"])] = False
    retained = np.flatnonzero(keep)
    tx = np.r_[np.arange(s, k), k + retained]

    if params["puncture_count"]:
        # XOR the mother accumulator rows from the preceding retained parity bit
        # up to the next one. Interior (punctured) parity variables cancel.
        source = np.arange(retained[-1] + 1)
        destination = np.searchsorted(retained, source)
        groups = sparse.csr_matrix((np.ones(len(source), np.uint8), (destination, source)),
                                   shape=(len(retained), parity_count))
        h_tx = binary_csr(groups @ mother[:, tx])
    else:
        h_tx = mother
    return Bundle(mother, tx, np.arange(s), h_tx, {
        "input": "One LDPC FECFRAME in encoder output order after shortening/puncturing. "
                 "Undo bit interleaving, padding, spreading and PHY framing as applicable.",
        "information": "Systematic prefix including outer BCH parity; shortened prefix is known zero.",
        "effective_k": row["k"], "mother_id": params["mother_id"],
        "independent_scope": "Full mother H against external coordinate pairs; "
                             "VL-SNR position map against EN 302 307-2 table 19a.",
    })


def conditional(n, k=None):
    return []
