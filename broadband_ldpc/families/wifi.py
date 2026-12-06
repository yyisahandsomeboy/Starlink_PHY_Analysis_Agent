"""IEEE 802.11 QC-LDPC single-codeword profiles at the encoder output."""
from functools import lru_cache
import json
from pathlib import Path

import numpy as np

from common import Bundle, binary_csr, profile, qc_matrix


_DATA = Path(__file__).resolve().parents[1] / "data"
_IEEE = "IEEE 802.11-2020"
_AY = "IEEE 802.11ay-2021"
_BASE_URL = "https://doi.org/10.1109/IEEESTD.2021.9363693"
_AY_URL = "https://doi.org/10.1109/IEEESTD.2021.9502046"
_HT = ((1, 2), (2, 3), (3, 4), (5, 6))
_DMG = ((1, 2), (5, 8), (3, 4), (13, 16))
_CHECKED = "Complete QC coefficient comparison against WLAN Toolbox ldpcMatrix; independent dense right-shift digest in wifi_reference_sha256.json."
# HT, 40 MHz, 108 data tones, at most 6 bits/tone and four streams. The
# initial symbol rounding and the extra-symbol rule each cost at most two
# symbols (STBC). A deliberately loose ceiling for a *single HT codeword*.
_MAX_HT_TX = 1944 + 2 * 2 * 108 * 6 * 4


@lru_cache(maxsize=3)
def _tables(name):
    return json.loads((_DATA / f"wifi_{name}_qc.json").read_text(encoding="utf-8"))


def _entry(phy, n, rate, clause, *, mother_n=None, mother_rate=None,
           short=0, punct=0, checked=None, amendment=False):
    a, b = rate
    m = mother_n or n
    ma, mb = mother_rate or rate
    ident = f"wifi-{phy}-{n}-{a}_{b}"
    return profile(ident, "wifi", n, n*a//b, standard=_AY if amendment else _IEEE,
                   clause=clause, url=_AY_URL if amendment else _BASE_URL,
                   parameters=dict(phy=phy, mother_n=m, mother_rate=f"{ma}/{mb}",
                                   shorten=short, puncture=punct),
                   independent=checked)


def profiles():
    for i, n in enumerate((648, 1296, 1944), 1):
        for rate in _HT:
            yield _entry("ht", n, rate, f"19.3.11.7.4–5; Annex F, Table F-{i}", checked=_CHECKED)
    for i, rate in enumerate(_DMG, 2):
        yield _entry("dmg", 672, rate, f"20.3.8.{i}", checked=_CHECKED)
    for n in (672, 2016):
        for rate in _DMG:
            yield _entry("cmmg", n, rate, "25.3.8.1–2, Table 25-6; CMMG inner LDPC")
    yield _entry("edmg", 672, (7, 8), "28.3.6.2", amendment=True)
    for i, rate in enumerate((*_DMG, (7, 8)), 3):
        yield _entry("edmg", 1344, rate, f"28.3.6.{i}", amendment=True)
    # EDMG-SC Table-defined wire lengths after shortening and/or puncturing.
    for scale in (1, 2):
        for wire, rate, mother_rate, short, punct in (
                (624, (7, 8), (13, 16), 0, 48),
                (504, (2, 3), (3, 4), 168, 0),
                (504, (5, 6), (7, 8), 168, 0),
                (468, (5, 6), (13, 16), 156, 48)):
            yield _entry("edmg", wire*scale, rate, "28.5.9.4.3, EDMG-SC LDPC encoding",
                         mother_n=672*scale, mother_rate=mother_rate, short=short*scale,
                         punct=punct*scale, amendment=True)


def _matrix(phy, n, rate):
    code = rate.replace("/", "")
    if phy == "ht":
        return qc_matrix(_tables("ht")[f"{n}-{code}"], n//24)
    if phy == "cmmg":
        return qc_matrix(_tables("cmmg")[code], n//16)
    tables = _tables("dmg")
    if n == 1344 and code == "78":
        return qc_matrix(tables["1344-78"], 42)
    if code == "78":
        # Add 1st and 3rd, and 2nd and 4th groups of 42 binary check rows.
        # Adding shifts numerically would yield a different code.
        h = qc_matrix(tables["672-34"], 42)
        return binary_csr(h[:84] + h[84:])
    base = np.asarray(tables[f"672-{code}"])
    if n == 672:
        return qc_matrix(base, 42)
    mask = np.asarray(tables[f"double-{code}"])
    r, c = np.nonzero(base >= 0)
    doubled = np.full((base.shape[0]*2, base.shape[1]*2), -1, dtype=int)
    swap = mask[r, c]
    doubled[2*r, 2*c + swap] = base[r, c]
    doubled[2*r + 1, 2*c + 1-swap] = base[r, c]
    return qc_matrix(doubled, 42)


def build(record, options):
    p = record["parameters"]
    phy, n, rate = p["phy"], p["mother_n"], p["mother_rate"]
    a, b = map(int, rate.split("/"))
    k = n*a//b
    allowed = {"shorten", "puncture", "repeat"} if phy == "ht" else set()
    if set(options) - allowed:
        raise ValueError(f"Unknown option(s) for {record['id']}: {sorted(set(options)-allowed)}")
    counts = [options.get("shorten", p["shorten"]), options.get("puncture", p["puncture"]),
              options.get("repeat", 0)]
    if any(type(v) is not int or v < 0 for v in counts):
        raise ValueError("shorten, puncture, repeat must be nonnegative integers")
    short, punct, repeat = counts
    if short >= k or punct > n-k or (punct and repeat):
        raise ValueError("Invalid shortening, puncturing or simultaneous puncturing and repetition")
    if phy == "ht" and n-short-punct+repeat > _MAX_HT_TX:
        raise ValueError("Length exceeds the single-codeword HT (Clause 19) envelope")
    effective_k = k-short
    shortened = np.arange(effective_k, k)
    # HT removes the parity suffix, whereas EDMG fixed projections remove the prefix.
    parity = np.arange(k, n-punct) if phy == "ht" else np.arange(k+punct, n)
    tx = np.concatenate([np.arange(effective_k), parity])
    if repeat:
        tx = np.concatenate([tx, np.resize(tx, repeat)])
    details = dict(effective_k=effective_k, mother_k=k, mother_n=n,
                   input_stage="One ordered LDPC codeword before stream parsing, interleaving, constellation mapping and spreading.",
                   shorten=short, puncture=punct, repeat=repeat)
    if phy == "ht":
        details["layout_note"] = ("Counts apply to THIS codeword after allocating PPDU-level shortening, "
                                  "puncturing and repetition. Counts alone do not establish a legal PPDU.")
    if phy == "cmmg":
        details["layout_note"] = "Inner LDPC codeword. Optional LDPC-based packet encoding spans codewords."
    return Bundle(_matrix(phy, n, rate), tx, shortened, details=details)


def conditional(n, k=None):
    if n <= 0 or (k is not None and not 0 < k <= n):
        return
    if 16 <= n <= _MAX_HT_TX and (k is None or 16 <= k <= 1620):
        yield dict(family="wifi", reason="Clause 19 HT PPDU rate matching can change a single codeword's transmitted length. This is a loose physical bound; feasibility requires the symbol allocation.",
                   missing=["PPDU format, OFDM symbol/data allocation or per-codeword shorten/puncture/repeat counts",
                            "mother length (648, 1296 or 1944), coding rate and codeword index"])
    if n in (672, 1344) and (k is None or k == n//4):
        yield dict(family="wifi", reason="DMG/EDMG-SC MCS with repetition can transmit a PN-masked copy of the information bits.",
                   missing=["PHY mode, MCS, repetition arrangement and removal of the prescribed PN mask"])
    if n == 3888 and (k is None or k in (1944, 2592, 2916, 3240)):
        yield dict(family="wifi", reason="IEEE P802.11bn UHR draft describes a 2×1944-bit LDPC codeword. This is a research lead as of 2026-12-06.",
                   missing=["draft revision, 2xLDPC indication, rate and independently sourced matrix/bit order"],
                   source_url="https://www.ieee802.org/11/Reports/tgbn_update.htm")
