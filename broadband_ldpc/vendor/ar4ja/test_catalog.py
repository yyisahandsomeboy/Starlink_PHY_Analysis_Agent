"""Offline checks of the published catalog, CCSDS wire order and MATLAB exports."""

from contextlib import closing
import hashlib
from pathlib import Path
import tempfile
import unittest

import numpy as np
from scipy.io import loadmat

from ar4ja_mother import _solve_packed
from catalog import export_bundle
import catalog_index as index


# SHA-256 of all transmitted-parity circulant seed rows of the independent
# CCSDS TM encoder in MathWorks Satellite Communications Toolbox
# (tmLDPCGeneratorMatrices.mat). Each row is packed MSB-first in wire order.
# See CCSDS 131.0-B-6, §8.4.3, and RCC 106-24, App. 2-D, §D.4 for the layout.
# The first six profiles also have published generator tables in RCC 106-24.
REFERENCE = {
    (2048, 1024, 512): "8449f14a32a85010d626ef88e584de707475d6f0726230522ca15690a013659a",
    (1536, 1024, 256): "d90077e2278688b05e006d7742984876b74fb73a5321a3e8fab3de7abc2b8c51",
    (1280, 1024, 128): "ad43fd47bfed0b64505c19e83e96f95b310ea2d27f75af1866bf3707e0e28619",
    (8192, 4096, 2048): "66bece3412f3eed9594023de8da6353a986801c35ba97d30f5c922daae5e8a6a",
    (6144, 4096, 1024): "e29878d9ff3ebb132af8a3511fd43fc6b3adc3940614ac43e4f293218b52b0b4",
    (5120, 4096, 512): "ed6f26f4fdfd102a83c65557e401f2ec36e24845ba9251a87e373f79c5c56e0e",
    (32768, 16384, 8192): "f59ebee84f6a58618ef8d33361f0fd1c10bb6fe4149d7796851209c84f5e707a",
    (24576, 16384, 4096): "c592ec04167a3446c581c68090217682a39b6daae0508a8401aa8d3a7028b374",
    (20480, 16384, 2048): "4ec68a42bf9f4d88b597f998a7f902e9edbd01e4b8886dbfce1c49d40c2fa2b3",
}


def export_and_read(db, candidate_id):
    with tempfile.TemporaryDirectory() as folder:
        output = Path(folder) / "code.mat"
        export_bundle(db, candidate_id, output)
        return loadmat(output)


def compact_parity_generator(h_tx, k, m):
    """Recover the first generator row of each M/4 circulant by solving H_tx."""
    p = h_tx.shape[0]
    circulant = m // 4
    equations = []
    rows = h_tx.tocsr()
    for row in range(p):
        cols = rows.indices[rows.indptr[row]:rows.indptr[row + 1]].tolist()
        parity = sum(1 << (j - k) for j in cols if j >= k)
        inputs = sum(1 << (j // circulant) for j in cols if j < k and j % circulant == 0)
        equations.append(parity | (inputs << p))

    # Each RHS bit probes a different seed. This also checks that the parity
    # submatrix is nonsingular, so every input has exactly one parity output.
    parity_vectors = _solve_packed(equations, p)
    return np.array([[(value >> i) & 1 for value in parity_vectors]
                     for i in range(k // circulant)], dtype=np.uint8)


class CatalogTests(unittest.TestCase):
    def test_scope_and_priority(self):
        lengths = {512, 576, 2048, 8192, 16384} | {n for n, _, _ in REFERENCE}
        with closing(index.connect()) as db:
            counts = index.summary(db)
            self.assertEqual((counts["effective_codes"], counts["prefix_codes"], counts["aliases"]),
                             (30343, 30334, 72915))
            self.assertEqual((counts["observed_mcs"], counts["archived_matrices"],
                              counts["standard_matrices"]), (25, 20, 9))
            self.assertEqual(set(counts["by_N"]), lengths)
            for n in lengths:
                with self.subTest(n=n):
                    found = index.find_candidates(db, n=n)
                    # For each mother, keeping at least eight bits on both sides
                    # bounds K from below by N-3M and from above by K_B*M.
                    expected = {
                        (k, m, b) for m in (128, 256, 512, 1024, 2048, 4096, 8192)
                        for b in (2, 4, 8)
                        for k in range(max(8, n - 3 * m), min(b * m, n - 8) + 1, 8)
                    }
                    actual = {(x.k, x.m, b) for x in found if x.layout == "prefix" for b in x.aliases}
                    self.assertSetEqual(actual, expected)
                    standard = {(x.n, x.k, x.m) for x in found if x.layout == "ccsds"}
                    self.assertSetEqual(standard, {key for key in REFERENCE if key[0] == n})
                    self.assertEqual(len(found), len({(k, m) for k, m, _ in expected}) + len(standard))
                    order = {"observed": 0, "standard": 1, "derived": 2}
                    ranks = [order[x.priority_class] for x in found]
                    self.assertEqual(ranks, sorted(ranks))

    def test_new_6144_prefix_projection(self):
        n, k, m = 6144, 4096, 1024
        with closing(index.connect()) as db:
            shared = index.find_candidates(db, n=n, k=k, m=m)
            self.assertEqual([x.id for x in shared], ["ccsds-6144-4096-1024", "6144-4096-1024"])
            standard = export_and_read(db, shared[0].id)
            prefix = export_and_read(db, "6144-4088-1024")

        # Shorten eight zero information bits and retain eight more parity bits
        # to reach the same N. Excite the second circulant in the standard G.
        self.assertEqual((prefix["S"].item(), prefix["D"].item()), (8, 1016))
        positions = prefix["tx_positions"].ravel() - 1
        np.testing.assert_array_equal(positions, np.r_[8:k, k + 1016:k + 3 * m])
        info = np.zeros(k, dtype=np.uint8)
        info[m // 4] = 1
        parity = compact_parity_generator(standard["H_tx"], k, m)[1]
        std_word = np.concatenate((info, parity))
        mother = standard["H_mother"].astype(np.uint8)
        hidden = (mother[2 * m:, :n] @ std_word) % 2
        full_word = np.concatenate((std_word, hidden))
        self.assertFalse(np.any((mother @ full_word) % 2))
        tx = prefix["H_tx"].astype(np.uint8)
        word = full_word[positions]
        self.assertFalse(np.any((tx @ word) % 2))
        word[-1] ^= 1
        self.assertTrue(np.any((tx @ word) % 2))

    def test_standard_exports(self):
        with closing(index.connect()) as db:
            for (n, k, m), reference in REFERENCE.items():
                with self.subTest(n=n):
                    bundle = export_and_read(db, f"ccsds-{n}-{k}-{m}")
                    tx = bundle["H_tx"]
                    mother = bundle["H_mother"].astype(np.uint8)
                    self.assertEqual(tx.shape, (n - k, n))
                    self.assertEqual(mother.shape, (3 * m, n + m))
                    self.assertEqual(bundle["shortened_positions"].size, 0)
                    np.testing.assert_array_equal(bundle["tx_positions"].ravel(), np.arange(1, n + 1))
                    np.testing.assert_array_equal(bundle["punctured_positions"].ravel(),
                                                  np.arange(n + 1, n + m + 1))
                    generator = compact_parity_generator(tx, k, m)
                    self.assertEqual(hashlib.sha256(np.packbits(generator, axis=1).tobytes()).hexdigest(),
                                     reference)
                    info = np.zeros(k, dtype=np.uint8)
                    info[0] = 1
                    word = np.concatenate((info, generator[0]))
                    self.assertFalse(np.any((tx.astype(np.uint8) @ word) % 2))
                    hidden = (mother[2 * m:, :n] @ word) % 2
                    self.assertFalse(np.any((mother @ np.concatenate((word, hidden))) % 2))

    def test_shared_dimensions_have_distinct_wire_codes(self):
        # First eight standard parity bytes for information bit zero alone:
        # RCC 106-24, App. 2-D, generator tables D-4 and D-5.
        with closing(index.connect()) as db:
            for n, k, m, mcs, parity_start in [
                (2048, 1024, 512, 5, "cfa794f49fa5a0d8"),
                (8192, 4096, 2048, 3, "616db583006db999"),
            ]:
                with self.subTest(n=n):
                    suffix = f"{n}-{k}-{m}"
                    ids = [x.id for x in index.find_candidates(db, n=n, k=k, m=m)]
                    self.assertEqual(ids, [suffix, "ccsds-" + suffix])
                    self.assertEqual([x.id for x in index.find_candidates(db, observed_mcs=mcs)], [suffix])
                    observed = export_and_read(db, suffix)
                    standard = export_and_read(db, "ccsds-" + suffix)
                    np.testing.assert_array_equal(observed["punctured_positions"].ravel(),
                                                  np.arange(k + 1, k + m + 1))
                    self.assertFalse(np.array_equal(observed["tx_positions"], standard["tx_positions"]))
                    observed_h = observed["H_tx"].astype(np.uint8)
                    parity = compact_parity_generator(standard["H_tx"], k, m)[0]
                    self.assertEqual(np.packbits(parity[:64]).tobytes().hex(), parity_start)
                    info = np.zeros(k, dtype=np.uint8)
                    info[0] = 1
                    standard_word = np.concatenate((info, parity))
                    self.assertTrue(np.any((observed_h @ standard_word) % 2))


if __name__ == "__main__":
    unittest.main()
