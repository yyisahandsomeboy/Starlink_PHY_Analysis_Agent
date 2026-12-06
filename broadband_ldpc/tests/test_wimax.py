"""External sparse matrices and nonzero systematic words, codeword bit order."""
import hashlib
import json
import unittest
from pathlib import Path

import numpy as np

from families import wimax


DATA = Path(__file__).resolve().parents[1] / "data"


class WiMAXTest(unittest.TestCase):
    def test_full_external_matrices_and_codewords(self):
        expected = json.loads((DATA / "wimax_reference.json").read_text(encoding="ascii"))
        rows = list(wimax.profiles())
        self.assertEqual(set(expected), {row["id"] for row in rows})
        self.assertEqual({r["n"] for r in rows}, set(range(576, 2305, 96)))
        for row in rows:
            with self.subTest(profile=row["id"]):
                ref = expected[row["id"]]
                bundle = wimax.build(row, {})
                h = bundle.mother
                digest = hashlib.sha256()
                for field in (h.shape, h.indptr, h.indices):
                    digest.update(np.asarray(field, dtype="<u4").tobytes())
                self.assertEqual(digest.hexdigest(), ref["matrix_sha256"])
                np.testing.assert_array_equal(bundle.tx, np.arange(row["n"]))
                self.assertEqual(len(bundle.shortened), 0)
                k = row["k"]
                raw = hashlib.shake_256(row["id"].encode("ascii")).digest((k + 7) // 8)
                info = np.unpackbits(np.frombuffer(raw, np.uint8))[:k]
                parity = np.unpackbits(np.frombuffer(bytes.fromhex(ref["parity_hex"]), np.uint8))
                word = np.r_[info, parity[:row["n"] - k]]
                self.assertTrue(np.any(info))
                self.assertFalse(np.any((h @ word) & 1))
                self.assertFalse(np.any((bundle.h_tx @ word[bundle.tx]) & 1))
                word[0] ^= 1
                self.assertTrue(np.any((bundle.h_tx @ word[bundle.tx]) & 1))

    def test_576_5_6_published_alist_and_conflicting_shift(self):
        rows = {row["id"]: row for row in wimax.profiles()}
        h = wimax.build(rows["wimax-56-z24"], {}).mother
        lines = (DATA / "wimax_reference" / "wimax_576_0_83.alist").read_text().splitlines()
        n, m = map(int, lines[0].split())
        self.assertEqual((m, n), h.shape)
        for r in range(m):
            indices = [int(c) - 1 for c in lines[4+n+r].split() if int(c)]
            np.testing.assert_array_equal(h.indices[h.indptr[r]:h.indptr[r+1]], indices)
        alt = wimax.build(rows["wimax-56-z24-alt68"], {}).mother
        rr, cc = (h != alt).nonzero()
        self.assertEqual(len(rr), 48)
        self.assertTrue(np.all((rr >= 72) & (rr < 96) & (cc < 24)))
        self.assertEqual((h[72, 12], h[72, 17]), (1, 0))
        self.assertEqual((alt[72, 12], alt[72, 17]), (0, 1))


if __name__ == "__main__":
    unittest.main()
