import hashlib
import unittest

import numpy as np
from scipy import sparse

from families import ccsds


# Annex C generator and the independent MathWorks 14 x 1022 generator give the
# same digest when each row is packed MSB first and padded on the right.
GENERATOR_DIGEST = "07c37a1228859caded64761f520eafabe7c26b78019abe6e015d8d869f9d5268"
# Native MathWorks R2024b output: last 1024 bits, MSB first.
NATIVE_TAIL = (
    "C5ECA8CE01064E49BE7840A728CD58DDAFB8C22BF54E1E4D0EBCA7D8D071B7F6"
    "6A42C914B724CF10B7CB1DED67BB1D439DE4B2A1BF41315BDB754199752579C"
    "67406428A51E46854C81F66653BC87BD3BDAD407B956385A570885A067515468"
    "27D5285328A065E9B12FE3B37A8CA09D1C296C34CA794E03C3DD3C73568A8EBA0"
)


def packed_rows(matrix):
    return [int.from_bytes(row.tobytes(), "little")
            for row in np.packbits(matrix.toarray(), axis=1, bitorder="little")]


def binary_rank(matrix):
    pivots = {}
    for row in packed_rows(matrix):
        while row:
            bit = row.bit_length() - 1
            if bit not in pivots:
                pivots[bit] = row
                break
            row ^= pivots[bit]
    return len(pivots)


class CcsdsC2Test(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.bundle = ccsds.build(next(ccsds.profiles()), {})

    def test_reference_encoder_and_wire_map(self):
        bundle = self.bundle
        np.testing.assert_array_equal(bundle.tx, np.arange(18, 8178))
        np.testing.assert_array_equal(bundle.shortened, np.arange(18))
        i = np.arange(7136)
        info = ((i*i + 17*i + 13) % 257 % 2).astype(np.uint8)
        suffix = np.unpackbits(np.frombuffer(bytes.fromhex(NATIVE_TAIL), np.uint8))
        word = np.r_[info, suffix]
        self.assertTrue(info.any() and suffix.any())
        self.assertTrue(not suffix[-2:].any())
        self.assertFalse(np.any((bundle.h_tx @ word) & 1))
        self.assertFalse(np.any((bundle.mother @ np.r_[np.zeros(18, np.uint8), word]) & 1))
        for column in (0, 7135, 7136, 8157, 8158, 8159):
            flipped = word.copy()
            flipped[column] ^= 1
            self.assertTrue(np.any((bundle.h_tx @ flipped) & 1), column)

    def test_exact_dimension_and_excluded_cosets(self):
        bundle = self.bundle
        self.assertEqual(bundle.mother.shape, (1026, 8178))
        self.assertEqual(bundle.h_tx.shape, (1024, 8160))
        self.assertEqual(binary_rank(bundle.mother[:1022, :8176]), 1020)
        # Full parity-column rank proves unique parity and exact systematic K.
        self.assertEqual(binary_rank(bundle.h_tx[:, 7136:]), 1024)
        for p in (7136, 7647):
            word = np.zeros(8160, np.uint8)
            word[p:p+511] = 1
            s = (bundle.h_tx @ word) & 1
            self.assertFalse(s[:1020].any())
            self.assertEqual(int(s.sum()), 1)

    def test_all_28_reference_generator_circulants(self):
        # Standard 8.3.4.3 step 5: solve the basic parity equations for each
        # first-row impulse, with its 511th and 1022nd parity bits fixed at 0.
        basic = self.bundle.mother[:1022, :8176]
        parity = basic[:, 7154:]
        fix = sparse.csr_matrix(([1, 1], ([0, 1], [510, 1021])), shape=(2, 1022))
        lhs = sparse.vstack((parity, fix))
        rhs = sparse.vstack((basic[:, np.arange(14)*511], sparse.csr_matrix((2, 14), dtype=np.uint8)))
        rows = packed_rows(sparse.hstack((lhs, rhs)))
        # Gauss-Jordan on all fourteen right-hand sides in parallel.
        for p in range(1022):
            mask = 1 << p
            pivot = next(i for i in range(p, len(rows)) if rows[i] & mask)
            rows[p], rows[pivot] = rows[pivot], rows[p]
            for i, row in enumerate(rows):
                if i != p and row & mask:
                    rows[i] ^= rows[p]
        self.assertEqual(rows[1022:], [0, 0])
        generators = np.array([[(r >> (1022+i)) & 1 for r in rows[:1022]]
                               for i in range(14)], dtype=np.uint8)
        self.assertEqual(hashlib.sha256(np.packbits(generators, axis=1).tobytes()).hexdigest(),
                         GENERATOR_DIGEST)
        for i, g in enumerate(generators):
            word = np.zeros(8178, np.uint8)
            word[i*511] = 1
            word[7154:8176] = g
            self.assertFalse(np.any((self.bundle.mother @ word) & 1))
