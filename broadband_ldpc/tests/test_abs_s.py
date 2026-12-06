"""Patent-table matrices, reference words and the separate ABS-S receiver evidence."""
from pathlib import Path
from hashlib import sha256, shake_256
import unittest

import numpy as np

from common import finish
from families import abs_s


DATA = Path(__file__).resolve().parents[1] / "data"
# CN101150730 A/B Table 1, variable-node degree: count.
DEGREES = (
    {2: 11264, 3: 256, 6: 3840}, {2: 8960, 3: 256, 4: 4608, 12: 1536},
    {2: 7424, 3: 2304, 4: 3840, 12: 1792}, {2: 5888, 3: 3328, 4: 4352, 12: 1792},
    {2: 4864, 3: 4096, 4: 4864, 12: 1536}, {2: 3584, 3: 4608, 4: 5888, 12: 1280},
    {2: 2816, 3: 5888, 4: 5376, 12: 1280}, {2: 2304, 3: 4608, 4: 6912, 10: 1536},
    {2: 1792, 3: 5632, 4: 6912, 7: 1024}, {2: 1280, 3: 3584, 4: 10496},
)
# Each hash uses the full expanded row pointers (<u4) then sorted column indices (<u2).
# Direct expansion and reference encoding are described in abs_s_sources.md.
DIGESTS = (
    "798a3b10c32dcbf4ae236ceb63a555a06d559c2641033c64f5ae2237de294667",
    "f7a851d209732019e6acf58357bb68a360fa0598ac71eaa4b2e59a6c2c9696e7",
    "4419e377ab35a78c2410f71b64cab94503255f48e7456bc06abe1edb5059a179",
    "a8b3f87e014ffa42a55f9217f99c58cc18a9636a66a9be3f5c8cbdfaa7e99c33",
    "bc12899e0ed6e88209a813e31fa6af869ff59a1cd87b074ef34904f0a6ac2d8e",
    "dfd83e376cc5fae7309af1dd018bf1a1106613ffeeb9291f3d8b7dcf28e45fb9",
    "767b6cfffbb4f3abfa01ffc7690d17293e08905e93906f49f8425e2d945fdaa6",
    "61efafaa09e244b7b019c1c29d764329091f5db843960e753114e58df4d5dd51",
    "a2f9320bba20586ecd781bcfc97f9158522102db93ee9f2325dda62111cda652",
    "f6ab4492ce30d19b381204c9dd46196ec237cd4b3f25d960dd7ac1ed6afe67eb",
)


class ABSPatentTests(unittest.TestCase):
    def test_valid_words_ranks_and_coordinates(self):
        rows = list(abs_s.profiles())
        self.assertEqual(len(rows), 10)
        with np.load(DATA / "abs_s_patent_words.npz", allow_pickle=False) as vectors:
            for row, digest, degrees in zip(rows, DIGESTS, DEGREES):
                with self.subTest(id=row["id"]):
                    self.assertEqual(row["origin"], "hypothesis")
                    self.assertIsNone(row["standard"])
                    self.assertIsNone(row["capture"])
                    b = finish(abs_s.build(row, {}))
                    h = b.h_tx
                    k = row["k"]
                    n = 15360
                    self.assertEqual(h.shape, (n-k, n))
                    self.assertEqual(b.shortened.size, 0)
                    self.assertTrue(np.array_equal(b.tx, np.arange(n)))
                    self.assertEqual((b.mother != h).nnz, 0)
                    self.assertEqual(dict(zip(*np.unique(np.diff(h.tocsc().indptr),
                                                        return_counts=True))), degrees)
                    actual = sha256(h.indptr.astype("<u4").tobytes() +
                                    h.indices.astype("<u2").tobytes()).hexdigest()
                    self.assertEqual(actual, digest)
                    word = np.unpackbits(vectors[row["parameters"]["appendix"]])
                    self.assertEqual(np.packbits(word[:k]).tobytes(),
                                     shake_256(row["id"].encode("ascii")).digest(k//8))
                    self.assertFalse(np.any((h @ word) % 2))
                    word[-1] ^= 1
                    self.assertGreater(np.count_nonzero((h @ word) % 2), 0)

                    # All parity degrees of freedom are determined by the systematic input.
                    parity = h[:, k:].tocsr()
                    pivots = {}
                    for i, j in zip(parity.indptr[:-1], parity.indptr[1:]):
                        coeff = sum(1 << int(c) for c in parity.indices[i:j])
                        while coeff:
                            p = coeff.bit_length() - 1
                            if p not in pivots:
                                pivots[p] = coeff
                                break
                            coeff ^= pivots[p]
                    self.assertEqual(len(pivots), n-k)

    def test_receiver_profile_stays_separate(self):
        self.assertFalse(list(abs_s.conditional(15360, 3840)))
        modes = list(abs_s.conditional(15360, 7680))[0]["modes"]
        self.assertEqual([v["modulation"] for v in modes], ["QPSK"])
        self.assertFalse(list(abs_s.conditional(15359)))
