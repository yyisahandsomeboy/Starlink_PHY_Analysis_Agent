"""Check every CMMB row, bit-position map, nonzero reference word and negative control."""
import hashlib
from pathlib import Path
import unittest

import numpy as np

from common import finish
from families import cmmb


DATA = Path(__file__).resolve().parents[1] / "data"
# SHA-256 of literal, complete Annex D rows and the Annex C vectors, little-endian u16.
EXPECTED = {
    4608: ("3aece270510cbb08d365cc6bad12baabe95b26c9f6f90ec4802e12e7fcae926e",
           "865a317a2fad9018f60ee653edcbf161ed04a6c35abf9babbdf7d99f9a52e7d6", 1312),
    6912: ("5564c0ff0b6510064d461b1132292f60350e57dea3c886ffcd6757f26063833f",
           "2ff88de3102d92e65e09214b9d0a86e38233c038b3809f9ab74c5c0ed64f600f", 1568),
}


def digest(values):
    return hashlib.sha256(np.asarray(values, dtype="<u2").tobytes()).hexdigest()


def binary_row_rank(matrix):
    pivots = {}
    for start, end in zip(matrix.indptr[:-1], matrix.indptr[1:]):
        word = sum(1 << int(column) for column in matrix.indices[start:end])
        while word:
            pivot = word.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = word
                break
            word ^= pivots[pivot]
    return len(pivots)


class CMMBTests(unittest.TestCase):
    def test_reference_rows_maps_words(self):
        rows = list(cmmb.profiles())
        self.assertEqual({(r["n"], r["k"]) for r in rows}, {(9216, k) for k in EXPECTED})
        with np.load(DATA / "cmmb_reference.npz", allow_pickle=False) as vectors:
            for row in rows:
                k, n = row["k"], row["n"]
                with self.subTest(k=k):
                    b = finish(cmmb.build(row, {}))
                    h = b.h_tx
                    self.assertEqual(h.shape, (n-k, n))
                    self.assertFalse(b.shortened.size)
                    self.assertTrue(np.all(np.diff(h.indptr) == (6 if k == 4608 else 12)))
                    self.assertTrue(np.all(np.diff(h.tocsc().indptr) == 3))
                    h_hash, order_hash, first_information = EXPECTED[k]
                    self.assertEqual(digest(h.indices), h_hash)
                    self.assertEqual((b.mother[:, b.tx] != h).nnz, 0)
                    self.assertEqual(binary_row_rank(b.mother[:, k:]), n-k)

                    wire_for_mother = np.argsort(b.tx)
                    order = np.r_[wire_for_mother[k:], wire_for_mother[:k]]
                    self.assertEqual(digest(order), order_hash)
                    self.assertEqual(wire_for_mother[0], first_information)
                    self.assertEqual(b.tx[0], k)
                    wire = np.unpackbits(vectors[f"wire_{k}"])
                    mother = wire[wire_for_mother]
                    info = hashlib.shake_256(row["id"].encode("ascii")).digest(k//8)
                    self.assertEqual(np.packbits(mother[:k]).tobytes(), info)
                    self.assertFalse(np.any((b.mother @ mother) % 2))
                    self.assertFalse(np.any((h @ wire) % 2))
                    # Applying the column map a second time tests the wrong convention.
                    self.assertTrue(np.any((h @ mother) % 2))
                    wire[first_information] ^= 1
                    self.assertEqual(np.count_nonzero((h @ wire) % 2), 3)
