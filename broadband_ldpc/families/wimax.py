"""IEEE 802.16 WirelessMAN-OFDMA: the six fixed families in §8.4.9.2.5."""
from functools import lru_cache
import json
from pathlib import Path

import numpy as np
from common import Bundle, profile, qc_matrix

SOURCE = "https://ptolemy.berkeley.edu/projects/ofdm/ergen/docs/80216e.pdf#page=670"
IMPL = "https://github.com/myersw12/wimax_ldpc_lib/blob/d49477444d62da518ff2c5629bca6abe57e8d06a/python_ldpc/ldpc_utils.py"
SECOND = "https://github.com/talenik/YALDPC/blob/7ac1cd6261e485b3cd91b2a1da5728c17d2bb50f/lib/IEEE80216_LDPC.m"


@lru_cache()
def tables():
    return json.loads((Path(__file__).resolve().parents[1] / "data/wimax.json").read_text())


def profiles():
    for rate, shifts in tables().items():
        for z in range(24, 97, 4):
            n = 24 * z
            yield profile(
                f"wimax-{rate.lower()}-z{z}",
                "wimax",
                n,
                n - len(shifts) * z,
                standard="IEEE Std 802.16e-2005, WirelessMAN-OFDMA",
                clause="8.4.9.2.5.1 and Table 333a (optional LDPC)",
                url=SOURCE,
                parameters={"base": rate, "z": z},
                independent="Myers full alist matrix, pinned in data/wimax_sources.md",
            )
    # Document the conflicting published transcription as one traceable test case.
    yield profile(
        "wimax-56-z24-alt68",
        "wimax",
        576,
        480,
        standard=None,
        clause="5/6 transcription comparison",
        url=IMPL,
        origin="hypothesis",
        layout="research",
        parameters={"base": "56", "z": 24, "alt68": True},
        reason="The published 2005 matrix uses 50 in base row 4, column 1. Two public "
        "implementations also provide 68. At N=576 this changes the shift from 12 to 17.",
        independent=SECOND,
    )


def build(row, options):
    if options:
        raise ValueError("Fixed OFDMA LDPC codeword; no rate-matching parameters accepted")
    prm = row["parameters"]
    z = prm["z"]
    a = np.array(tables()[prm["base"]], dtype=int)
    if prm.get("alt68"):
        a[3, 0] = 68
    shifts = np.where(a < 0, -1, a % z if prm["base"] == "23A" else a * z // 96)
    h = qc_matrix(shifts, z)
    return Bundle(
        h,
        np.arange(24 * z),
        [],
        h,
        {
            "input": "one FEC codeword in encoder-output order, after PHY deinterleaving and repetition combining",
            "information": "systematic prefix",
            "effective_k": row["k"],
        },
    )


def conditional(n, k=None):
    return []
