"""Candidate Hughes OQPSK IPoS return-link LDPC matrices, in encoder-output order."""
from fractions import Fraction
from functools import lru_cache
import json
from pathlib import Path

import numpy as np

from common import Bundle, accumulator_matrix, profile

DATA = Path(__file__).resolve().parents[1] / "data"
TIA = ("https://www.etsi.org/deliver/etsi_ts/102300_102399/102354/"
       "01.03.01_60/ts_102354v010301p0.zip")
PATENTS = {
    "8402341": "https://patents.google.com/patent/US8402341B2/en",
    "8782489": "https://patents.google.com/patent/US8782489B2/en",
}


@lru_cache(maxsize=2)
def _data(name):
    return json.loads((DATA / name).read_text(encoding="ascii"))


def profiles():
    mothers = _data("ipos_seeds.json")
    for ident, row in mothers.items():
        n, rate = row["n"], row["rate"]
        reason = (
            f"US{row['patent']}B2 Table {row['table']} specifies every seed row for "
            f"OQPSK N={n} R={rate}. Expansion uses M={row['m']} and matches the TIA bit-node degree counts."
        )
        if rate == "9/10":
            reason += " TIA lists 9/10 in its detailed tables but omits it from the opening three-rate list."
        if rate == "4/5":
            reason += " Expanded check degree is 20 (one row 19); the TIA prose says 10."
        if n == 720 and rate == "2/3":
            reason += " The two example columns in TIA 3.4.3.2.4 agree bit for bit."
        yield profile(
            ident, "ipos", n, row["k"], origin="hypothesis", standard=None,
            clause=f"US{row['patent']}B2 Table {row['table']}; TIA-1008-B 3.4.3.2.3-4",
            url=PATENTS[row["patent"]], layout="Hughes patent, OQPSK mother code",
            parameters={"rate": rate, "m": row["m"], "patent": "US"+row["patent"]+"B2",
                        "table": row["table"], "dimension_source": TIA, "link": "return"},
            independent=None, reason=reason,
            self_check="Whole-matrix checksum, reconstructed nonzero systematic word, single-bit errors and degree counts",
        )


    for layout in _data("ipos_layouts.json"):
        rate, n = layout["rate"], layout["n"]
        mother_id = f"ipos-oqpsk-{layout['mother_n']}-{rate.replace('/', '_')}"
        mother = mothers[mother_id]
        ident = f"ipos-oqpsk-{n}-{rate.replace('/', '_')}"
        reason = (f"The TIA table and patent Table 1a both specify R={rate} N={n}, "
                  f"{layout['xs']} shortened at {layout['xs_start']} and XP={layout['xp']}. ")
        if layout["xp_period"] is None:
            ident += "-patent-sys17"
            reason += (f"Patent Figure 2C punctures mother systematic positions Kmother-17*j+"
                       f"{layout['offset']} (j=1..XP). The TIA parity-period entry is N/A.")
            label = "Hughes patent-only systematic puncture layout"
        else:
            reason += (f"Both specify puncturing parity at offsets starting at {layout['offset']} "
                       f"with stride {layout['xp_period']}.")
            label = "TIA-listed layout with a candidate patent mother matrix"
        yield profile(
            ident, "ipos", n, mother["k"] - layout["xs"],
            origin="hypothesis", standard=None, url=PATENTS[mother["patent"]],
            clause=f"TIA-1008-B Table 3.4.3.2.3.1-2; US8782489B2 Table 1a; "
                   f"US{mother['patent']}B2 Table {mother['table']}",
            layout=label,
            parameters={**layout, "mother_id": mother_id, "table": mother["table"],
                        "m": mother["m"], "dimension_source": TIA, "link": "return"},
            reason=reason + f" Mother identification uses patent Table {mother['table']}.",
            self_check="Mapped nonzero word, every transmitted position, observed rank N-K and single-bit errors",
        )


def build(row, options):
    if options:
        raise ValueError("IPoS profiles identify one fixed OQPSK codeword layout")
    params = row["parameters"]
    table = _data("ipos_seeds.json")[params.get("mother_id", row["id"])]
    h = accumulator_matrix(table["addresses"], table["n"], table["m"])
    tx, shortened, h_tx = np.arange(table["n"]), [], h
    if "mother_id" in params:
        start = params["xs_start"]
        shortened = np.arange(start, start + params["xs"])
        if params["xp_period"] is None:
            omitted = table["k"] - 17*np.arange(1, params["xp"]+1) + params["offset"]
        else:
            omitted = table["k"] + params["offset"] + np.arange(params["xp"]) * params["xp_period"]
        tx = np.setdiff1d(tx, np.r_[shortened, omitted])
        # The central projection eliminates the unobserved parity or information variables.
        h_tx = None
    return Bundle(h, tx, shortened, h_tx, {
        "effective_k": row["k"],
        "information": "Retained systematic prefix followed by retained prefix-XOR parity bits",
        "input": "One IPoS OQPSK return-link LDPC codeword in encoder-output order, after burst extraction and demapping",
        "table_source": PATENTS[table["patent"]],
        "scope": "Published patent embodiment. Complete matrix not independently confirmed against an IPoS terminal.",
    })


def conditional(n, k=None):
    for row in _data("ipos_layouts.json"):
        if n != row["n"] or row["xp_period"] is not None:
            continue
        expected_k = int(n * Fraction(row["rate"]))
        if k is not None and k != expected_k:
            continue
        rate = row["rate"]
        suffix = rate.replace("/", "_")
        missing = ["verified IPoS mother matrix",
                   "TIA parity puncture positions for 9/10 (table period is N/A) or verified receiver bit order"]
        yield {
            "family": "ipos", "n": n, "k": expected_k, "rate": rate,
            "reason": f"TIA-1008-B lists an OQPSK R={rate} N={n} shortened/punctured layout "
                      f"from N={row['mother_n']}, with XS={row['xs']} and XP={row['xp']}. "
                      "A separately listed patent layout punctures systematic positions.",
            "missing": missing, "layout_parameters": dict(row),
            "candidate_mother": f"ipos-oqpsk-{row['mother_n']}-{suffix}",
            "candidate_patent_layout": f"ipos-oqpsk-{n}-{suffix}-patent-sys17",
            "sources": [TIA, PATENTS["8782489"]],
            "capture": None,
        }
