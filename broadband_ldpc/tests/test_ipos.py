import hashlib
import json
import unittest
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np

from families import ipos
from common import finish


def reference_vectors():
    data = Path(__file__).resolve().parents[1] / "data/ipos_reference.json"
    return json.loads(data.read_text(encoding="ascii"))


def gf2_rank(h):
    pivots = {}
    for row in range(h.shape[0]):
        value = sum(1 << int(c) for c in h.indices[h.indptr[row]:h.indptr[row+1]])
        while value:
            bit = value.bit_length()-1
            if bit not in pivots:
                pivots[bit] = value
                break
            value ^= pivots[bit]
    return len(pivots)


class IposTest(unittest.TestCase):
    def test_all_patent_tables_and_wire_words(self):
        references = reference_vectors()
        profiles = [p for p in ipos.profiles() if "mother_id" not in p["parameters"]]
        self.assertEqual(len(profiles), 32)
        self.assertEqual(set(references), {row["id"] for row in ipos.profiles()})
        for row in profiles:
            with self.subTest(row=row["id"]):
                self.assertEqual(row["origin"], "hypothesis")
                self.assertFalse(row["capture"])
                self.assertFalse(row["standard"])
                self.assertFalse(row["independent"])
                b = ipos.build(row, {})
                h = b.h_tx
                n, k = row["n"], row["k"]
                np.testing.assert_array_equal(b.tx, np.arange(n))
                ref = references[row["id"]]
                digest = hashlib.sha256()
                for field in (h.shape, h.indptr, h.indices):
                    digest.update(np.asarray(field, dtype="<u4").tobytes())
                self.assertEqual(digest.hexdigest(), ref["matrix_sha256"])
                i = np.arange(k, dtype=np.int64)
                info = ((i*i + 17*i + 13) % 257 % 2).astype(np.uint8)
                parity = np.unpackbits(np.frombuffer(bytes.fromhex(ref["parity_hex"]), np.uint8))[:n-k]
                word = np.r_[info, parity]
                self.assertTrue(info.any() and parity.any())
                self.assertFalse(np.any((h @ word) & 1))
                for pos in (0, k-1, k, n-1):
                    flipped = word.copy()
                    flipped[pos] ^= 1
                    self.assertTrue(np.any((h @ flipped) & 1))
                expected = {"1/2": 7, "2/3": 11, "4/5": 20, "9/10": 34}[row["parameters"]["rate"]]
                self.assertEqual(Counter(np.diff(h.indptr)), {expected: n-k-1, expected-1: 1})
                # Lower unit-bidiagonal parity gives rank n-k for every size.
                a, j = h[:, k:].nonzero()
                self.assertEqual(len(a), 2*(n-k)-1)
                self.assertTrue(np.all((a == j) | (a == j+1)))

    def test_tia_example_and_9_10_example(self):
        profiles = {p["id"]: p for p in ipos.profiles()}
        checks = ipos.build(profiles["ipos-oqpsk-720-2_3"], {}).h_tx
        # TIA-1008-B 3.4.3.2.4 explicitly prints these two column supports.
        np.testing.assert_array_equal(checks[:, 0].nonzero()[0],
                                      sorted([83,117,156,169,231,126,112,106]))
        np.testing.assert_array_equal(checks[:, 1].nonzero()[0],
                                      sorted([91,125,164,177,239,134,120,114]))
        checks = ipos.build(profiles["ipos-oqpsk-720-9_10"], {}).h_tx
        np.testing.assert_array_equal(checks[:, 0].nonzero()[0], [10,15,53,62])
        np.testing.assert_array_equal(checks[:, 1].nonzero()[0], [12,17,55,64])

    def test_56_individually_listed_wire_layouts(self):
        refs = reference_vectors()
        profiles = [p for p in ipos.profiles() if "mother_id" in p["parameters"]]
        self.assertEqual(len(profiles), 56)
        for row in profiles:
            with self.subTest(id=row["id"]):
                b = finish(ipos.build(row, {}))
                p = row["parameters"]
                n, k = row["n"], row["k"]
                xs = p["xs"]
                mother_k = k + xs
                self.assertEqual(row["origin"], "hypothesis")
                self.assertEqual(len(b.tx), n)
                self.assertEqual(len(b.shortened), xs)
                # The reference maps were independently read from the TIA/patent tables.
                ref = refs[row["id"]]
                packed_map = b.tx.astype("<u4").tobytes()
                self.assertEqual(hashlib.sha256(packed_map).hexdigest(), ref["tx_positions_sha256"])
                i = np.arange(k, dtype=np.int64)
                u = ((i*i + 17*i + 13) % 257 % 2).astype(np.uint8)
                parity = np.unpackbits(np.frombuffer(bytes.fromhex(ref["parity_hex"]), np.uint8))
                if p["xp_period"] is None:
                    parity = parity[:p["mother_n"]-mother_k]
                    full_word = np.r_[np.zeros(xs, dtype=np.uint8), u, parity]
                    self.assertFalse(np.any((b.mother @ full_word) & 1))
                    word = full_word[b.tx]
                    self.assertEqual(hashlib.sha256(np.packbits(word).tobytes()).hexdigest(), ref["wire_sha256"])
                    hidden = np.setdiff1d(np.arange(p["mother_n"]), np.r_[b.tx,b.shortened])
                    self.assertTrue(np.all(hidden < mother_k))
                    self.assertEqual(gf2_rank(b.mother[:,hidden].tocsr()), p["xp"])
                else:
                    word = np.r_[u, parity[:n-k]]
                self.assertEqual(len(word), n)
                self.assertFalse(np.any((b.h_tx @ word) & 1))
                self.assertEqual(gf2_rank(b.h_tx), n-k)
                for j in (0, n-1):
                    bad = word.copy()
                    bad[j] ^= 1
                    self.assertTrue(np.any((b.h_tx @ bad) & 1))

    def test_9_10_tia_clues(self):
        profiles = {p["id"]: p for p in ipos.profiles()}
        rows = [r for n in range(720, 5761, 240) for r in ipos.conditional(n)]
        self.assertEqual(len(rows), 14)
        self.assertEqual(len({(r["n"],r["k"]) for r in rows}), 14)
        for r in rows:
            mother = profiles[r["candidate_mother"]]
            prm = r["layout_parameters"]
            self.assertEqual(r["n"], mother["n"] - prm["xs"] - prm["xp"])
            self.assertEqual(r["k"], mother["k"] - prm["xs"])
            self.assertEqual(r["k"], Fraction(r["rate"])*r["n"])
            self.assertEqual(len(list(ipos.conditional(r["n"],r["k"]))), 1)
            self.assertTrue(r["missing"])
            self.assertIn(r["candidate_patent_layout"], profiles)
        self.assertFalse(list(ipos.conditional(1200, 601)))
        self.assertFalse(list(ipos.conditional(576)))
        self.assertFalse(list(ipos.conditional(720)))
        case, = ipos.conditional(1200,1080)
        self.assertIsNone(case["layout_parameters"]["xp_period"])
        self.assertEqual(case["candidate_mother"], "ipos-oqpsk-1440-9_10")
