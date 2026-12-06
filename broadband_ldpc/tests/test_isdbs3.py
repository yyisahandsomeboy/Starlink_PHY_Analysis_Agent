"""ARIB numeric examples, independent sparse supports and nonzero inner words."""
import hashlib
import json
from pathlib import Path
import unittest

import numpy as np

from families import isdbs3


def csr_digest(matrix):
    h = matrix.tocsr(copy=True)
    h.sort_indices()
    checksum = hashlib.sha256()
    for values in (h.shape, h.indptr, h.indices):
        checksum.update(np.asarray(values, dtype="<u4").tobytes())
    return checksum.hexdigest()


class ISDBS3Tests(unittest.TestCase):
    def test_all_sparse_checks_nonzero_words_and_flips(self):
        path = Path(__file__).resolve().parents[1] / "data/isdbs3_reference.json"
        refs = json.loads(path.read_text(encoding="ascii"))
        profiles = list(isdbs3.profiles())
        self.assertEqual(len(profiles), 12)
        self.assertEqual(set(refs), {row["id"] for row in profiles})
        for row in profiles:
            with self.subTest(profile=row["id"]):
                ref = refs[row["id"]]
                bundle = isdbs3.build(row, {})
                self.assertEqual(csr_digest(bundle.mother), ref["mother_sha256"])
                self.assertEqual(csr_digest(bundle.h_tx), ref["tx_sha256"])
                k, n = row["k"], row["n"]
                self.assertEqual(bundle.h_tx.shape, (n-k, n))
                info = np.unpackbits(np.frombuffer(
                    hashlib.shake_256(row["id"].encode("ascii")).digest((k+7)//8), np.uint8
                ))[:k]
                parity = np.unpackbits(np.frombuffer(bytes.fromhex(ref["wire_parity_hex"]),
                                                       np.uint8))[:n-k]
                wire = np.r_[info, parity]
                self.assertTrue(np.any(info) and np.any(parity))
                full = np.zeros(bundle.mother.shape[1], dtype=np.uint8)
                full[bundle.tx] = wire
                self.assertFalse(np.any((bundle.mother @ full) % 2))
                self.assertFalse(np.any((bundle.h_tx @ wire) % 2))
                for col in (0, k-1, k, n-1):
                    wire[col] ^= 1
                    self.assertTrue(np.any((bundle.h_tx @ wire) % 2))
                    wire[col] ^= 1

    def test_worked_81_120_columns_from_standard(self):
        row = next(r for r in isdbs3.profiles() if r["id"] == "isdbs3-main-81-120")
        h = isdbs3.build(row, {}).mother.tocsc()
        seeds = [4958, 6639, 6721, 8238, 9540, 9550, 10491, 11742, 11641, 12092, 13056, 13460]
        for column, expected in ((0, seeds), (1, [s+39 for s in seeds])):
            actual = h.indices[h.indptr[column]:h.indptr[column+1]]
            np.testing.assert_array_equal(actual, sorted(expected))

    def test_tmcc_layout_and_negative_contiguous_shortening(self):
        row = next(r for r in isdbs3.profiles() if r["id"] == "isdbs3-tmcc")
        b = isdbs3.build(row, {})
        self.assertEqual((row["n"], row["k"]), (31680, 9614))
        np.testing.assert_array_equal(b.tx, np.r_[1870:11484, 22814:44880])
        np.testing.assert_array_equal(b.shortened, np.r_[0:1870, 11484:22814])
        incorrect = b.mother[:, np.r_[13200:22814, 22814:44880]]
        self.assertGreater((incorrect != b.h_tx).nnz, 0)
        with self.assertRaises(ValueError):
            isdbs3.build(row, {"shorten": 13200})
