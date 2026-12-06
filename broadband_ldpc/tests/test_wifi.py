import hashlib
import json
from pathlib import Path
import unittest

import numpy as np

from common import finish
from families import wifi


class WifiCatalogTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.records = {p["id"]: p for p in wifi.profiles()}

    def test_all_sources_and_sizes(self):
        counts = {}
        for p in self.records.values():
            with self.subTest(id=p["id"]):
                b = finish(wifi.build(p, {}))
                counts[p["parameters"]["phy"]] = counts.get(p["parameters"]["phy"], 0)+1
                self.assertEqual(b.h_tx.shape, (p["n"]-p["k"], p["n"]))
                self.assertEqual(b.details["effective_k"], p["k"])
                self.assertTrue(np.diff(b.h_tx.indptr).min() > 0)
                self.assertTrue(b.mother.nnz > 0 and p["capture"] is None)
        self.assertEqual(counts, {"ht": 12, "dmg": 4, "edmg": 14, "cmmg": 8})

    def test_independent_reference(self):
        path = Path(__file__).resolve().parents[1] / "data" / "wifi_reference_sha256.json"
        digests = json.loads(path.read_text())
        checked = [p for p in self.records.values() if p["independent"]]
        self.assertEqual(len(checked), len(digests))
        for p in checked:
            with self.subTest(id=p["id"]):
                key = str(p["n"]) + "-" + p["parameters"]["mother_rate"].replace("/", "")
                h = wifi.build(p, {}).mother
                packed = np.packbits(h.toarray(), bitorder="big").tobytes()
                self.assertEqual(hashlib.sha256(packed).hexdigest(), digests[key])

    def test_systematic_parity_is_solvable_and_wire_syndrome_detects_a_flip(self):
        # Solve a GF(2) system independently with packed Python integers.
        # Complete pivot coverage is also an exact rank check for the parity partition.
        for p in self.records.values():
            with self.subTest(id=p["id"]):
                b = finish(wifi.build(p, {}))
                width = b.details["mother_n"]
                k = b.details["mother_k"]
                rng = np.random.default_rng(92644)
                word = np.zeros(width, np.uint8)
                word[:p["k"]] = rng.integers(2, size=p["k"])
                rhs = (b.mother @ word) & 1
                pivots = {}
                for row, rhs_bit in enumerate(rhs):
                    cols = b.mother.indices[b.mother.indptr[row]:b.mother.indptr[row+1]]
                    residual = sum(1 << int(c-k) for c in cols if c >= k)
                    value = int(rhs_bit)
                    while residual:
                        pivot = residual.bit_length()-1
                        if pivot not in pivots:
                            pivots[pivot] = (residual, value)
                            break
                        residual ^= pivots[pivot][0]
                        value ^= pivots[pivot][1]
                self.assertEqual(len(pivots), width-k)
                bits = 0
                for j in range(width-k):
                    mask, value = pivots[j]
                    if (value + (mask & bits).bit_count()) & 1:
                        bits |= 1 << j
                        word[k+j] = 1
                self.assertFalse(((b.mother @ word) & 1).any())
                tx_word = word[b.tx].copy()
                self.assertTrue(tx_word.any())
                self.assertFalse(((b.h_tx @ tx_word) & 1).any())
                tx_word[b.h_tx.indices[0]] ^= 1
                self.assertTrue(((b.h_tx @ tx_word) & 1).any())

    def test_same_rate_and_length_distinct_phy(self):
        dmg = wifi.build(self.records["wifi-dmg-672-1_2"], {}).mother
        cmmg = wifi.build(self.records["wifi-cmmg-672-1_2"], {}).mother
        self.assertEqual(dmg[0].indices.tolist(), [40, 122, 181, 257, 354])
        self.assertEqual(cmmg[0].indices.tolist(), [42, 126, 210, 294, 336])

    def test_puncturing_and_repetition_coordinates(self):
        self.assertEqual(wifi.build(self.records["wifi-edmg-624-7_8"], {}).tx[545:548].tolist(),
                         [545, 594, 595])
        p = self.records["wifi-ht-648-1_2"]
        b = finish(wifi.build(p, {"shorten": 11, "puncture": 7}))
        self.assertEqual(b.tx[312:315].tolist(), [312, 324, 325])
        self.assertEqual(b.tx[-1], 640)
        self.assertEqual(len(b.shortened), 11)
        self.assertEqual(b.details["effective_k"], 313)
        b = finish(wifi.build(p, {"shorten": 2, "repeat": 3}))
        self.assertEqual(b.tx[-3:].tolist(), [0, 1, 2])
        self.assertEqual(b.h_tx.shape, (327, 649))
        for options in ({"puncture": 1, "repeat": 1}, {"shorten": 324}, {"repeat": True},
                        {"shorten": -1}, {"rv": 1}):
            with self.assertRaises(ValueError):
                wifi.build(p, options)
