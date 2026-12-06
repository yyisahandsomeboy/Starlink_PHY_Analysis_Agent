import hashlib
import json
import unittest
from collections import Counter

import numpy as np
from scipy import sparse

from families import dvb


class DVBProfilesTest(unittest.TestCase):
    def test_full_matrix_and_nonzero_word_per_profile(self):
        fixtures = json.loads((dvb.DATA / "dvb_reference.json").read_text(encoding="ascii"))
        rows = list(dvb.profiles())
        self.assertEqual({row["id"] for row in rows}, set(fixtures))
        self.assertEqual(Counter(row["n"] for row in rows),
                         {64800: 35, 16200: 17, 32400: 3, 61560: 1, 30780: 3, 15390: 2, 14976: 3})
        for row in rows:
            with self.subTest(profile=row["id"]):
                expected = fixtures[row["id"]]
                result = dvb.build(row, {})
                h = result.mother
                digest = hashlib.sha256()
                for field in (h.shape, h.indptr, h.indices):
                    digest.update(np.asarray(field, dtype="<u4").tobytes())
                self.assertEqual(digest.hexdigest(), expected["mother_sha256"])
                k = row["parameters"]["mother_k"]
                shake = hashlib.shake_256(row["id"].encode("ascii"))
                u = np.unpackbits(np.frombuffer(shake.digest((k + 7) // 8), dtype=np.uint8))[:k]
                u[result.shortened] = 0
                p = np.bitwise_xor.accumulate((h[:, :k] @ u) & 1)
                mother_word = np.r_[u, p]
                self.assertFalse(np.any((h @ mother_word) & 1))
                wire = mother_word[result.tx]
                self.assertTrue(wire.any())
                self.assertEqual(len(wire), row["n"])
                self.assertEqual(hashlib.sha256(np.packbits(wire).tobytes()).hexdigest(),
                                 expected["test_word_sha256"])
                ht = result.h_tx
                self.assertFalse(np.any((ht @ wire) & 1))
                # Every received parity is a new pivot, so all projected checks are independent.
                pc = row["n"] - row["k"]
                pivots = sparse.eye(pc, dtype=np.uint8, format="csr")
                pivots += sparse.eye(pc, k=-1, dtype=np.uint8, format="csr")
                self.assertEqual((ht[:, row["k"]:] != pivots).nnz, 0)
                wire[-1] ^= 1
                self.assertTrue(np.any((ht @ wire) & 1))

    def test_medium_shortening_and_short_code_identifier(self):
        by_id = {r["id"]: r for r in dvb.profiles()}
        mode = by_id["dvb-s2x-vlsnr-medium-1-5"]
        self.assertEqual((mode["n"], mode["k"]), (30780, 5840))
        result = dvb.build(mode, {})
        np.testing.assert_array_equal(result.shortened, np.arange(640))
        np.testing.assert_array_equal(result.tx[:5840], np.arange(640, 6480))
        self.assertEqual(result.tx[5840], 6481)
        missing = np.setdiff1d(np.arange(6480, 32400), result.tx)
        np.testing.assert_array_equal(missing, 6480 + 25 * np.arange(980))
        short = by_id["dvb-s2x-vlsnr-short-1-5-sf2"]
        self.assertEqual(short["parameters"]["mother_id"], "dvb-s2-short-1-4")
        self.assertEqual((short["n"], short["k"]), (15390, 2680))
        with self.assertRaises(ValueError):
            dvb.build(short, {"rv": 1})


if __name__ == "__main__":
    unittest.main()
