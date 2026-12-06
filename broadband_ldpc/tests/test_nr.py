"""Independent NR encoder and single-block rate-matcher known answers."""
import unittest

import numpy as np

from common import finish
from families import nr


def input_bits(k, bg):
    i = np.arange(k)
    return ((37 * (i % 127) + i // 7 + bg) % 11 < 5).astype(np.uint8)


def checked_zero(test, matrix, word):
    test.assertTrue(np.any(word))
    test.assertFalse(np.any((matrix @ word) % 2))


class NRTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.catalog = {r["id"]: r for r in nr.profiles()}
        cls.refs = np.load(nr.DATA / "nr_reference.npz", allow_pickle=False)
        cls.addClassCleanup(cls.refs.close)

    def test_all_mother_codes(self):
        self.assertEqual(len(self.catalog), 102)
        for rec in self.catalog.values():
            with self.subTest(profile=rec["id"]):
                bg, z = (rec["parameters"][key] for key in ("bg", "z"))
                d = np.unpackbits(self.refs[f"d_{bg}_{z}"], count=rec["n"])
                u = input_bits(rec["k"], bg)
                np.testing.assert_array_equal(d[:len(u) - 2*z], u[2*z:])
                bundle = finish(nr.build(rec, {}))
                full = np.r_[u[:2 * z], d]
                checked_zero(self, bundle.mother, full)
                np.testing.assert_array_equal(full[bundle.tx], d)
                checked_zero(self, bundle.h_tx, d)
                altered = d.copy()
                altered[-1] ^= 1
                self.assertTrue(np.any((bundle.h_tx @ altered) % 2))

    def test_rate_matching(self):
        for bg, z in [(1, 24), (2, 16)]:
            r = self.catalog[f"nr-bg{bg}-z{z}"]
            n, k = r["n"], r["k"]
            for rv, qm in enumerate([2, 4, 6, 8]):
                with self.subTest(bg=bg, rv=rv):
                    e = (n // qm + 91 * rv - 64) * qm
                    filler = 11 + rv
                    opts = dict(e=e, qm=qm, rv=rv, ncb=n-(rv+1)*13, filler=filler)
                    bundle = finish(nr.build(r, opts))
                    d = np.unpackbits(self.refs[f"r_{bg}_{rv}_d"], count=n)
                    f = np.unpackbits(self.refs[f"r_{bg}_{rv}_f"], count=e)
                    full = np.r_[input_bits(k, bg)[:2*z], d]
                    checked_zero(self, bundle.mother, full)
                    np.testing.assert_array_equal(bundle.shortened, np.arange(k-filler, k))
                    np.testing.assert_array_equal(full[bundle.tx], f)
                    checked_zero(self, bundle.h_tx, f)

    def test_repetition_and_no_observable_check(self):
        r = self.catalog["nr-bg2-z8"]
        punctured = finish(nr.build(r, dict(e=1, qm=1, rv=0)))
        self.assertEqual(punctured.h_tx.shape, (0, 1))
        repeated = finish(nr.build(r, dict(e=32, qm=2, rv=3, ncb=1)))
        self.assertEqual(np.unique(repeated.tx).size, 1)
        self.assertEqual(repeated.h_tx.shape, (31, 32))
        checked_zero(self, repeated.h_tx, np.ones(32, dtype=np.uint8))
        invalid = np.ones(32, dtype=np.uint8)
        invalid[-1] = 0
        self.assertTrue(np.any((repeated.h_tx @ invalid) % 2))
        with self.assertRaises(ValueError):
            nr.build(r, dict(e=32, rv=0))
        with self.assertRaises(ValueError):
            nr.build(r, dict(e=31, rv=0, qm=2))
        with self.assertRaises(ValueError):
            nr.build(r, dict(e=8, rv=0, qm=2, filler=76, ncb=1))


if __name__ == "__main__":
    unittest.main()
