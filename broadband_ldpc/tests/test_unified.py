"""End-to-end regressions for the unified search, export and GF(2) projection."""
import itertools
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
from scipy import sparse
from scipy.io import loadmat

from common import Bundle, finish
from families import ar4ja
from ldpc_catalog import _parse, build, export, lookup, query


def binary_words(n):
    return np.array(list(itertools.product((0, 1), repeat=n)), dtype=np.uint8)


def valid_words(matrix):
    words = binary_words(matrix.shape[1])
    return words[np.all((matrix @ words.T) % 2 == 0, axis=0)]


class ProjectionTests(unittest.TestCase):
    def test_projected_code_is_exactly_the_observable_code(self):
        rng = np.random.default_rng(1802)
        # Test the definition independently by enumerating entire small binary codes.
        for _ in range(60):
            h = sparse.csr_matrix(rng.integers(0, 2, (4, 6), dtype=np.uint8))
            short = rng.choice(6, size=rng.integers(3), replace=False)
            available = np.setdiff1d(np.arange(6), short)
            tx = rng.choice(available, size=rng.integers(1, 8), replace=True)
            b = finish(Bundle(h, tx, short))
            mother_words = valid_words(h)
            legal = mother_words[np.all(mother_words[:, short] == 0, axis=1)]
            expected = {tuple(v) for v in legal[:, tx]}
            self.assertEqual(expected, {tuple(v) for v in valid_words(b.h_tx)})

    def test_zero_observable_checks_and_overlap(self):
        h = sparse.csr_matrix([[1, 1, 1]])
        self.assertEqual(finish(Bundle(h, [1, 0], [])).h_tx.shape, (0, 2))
        with self.assertRaises(ValueError):
            finish(Bundle(h, [0, 1], [1]))


class UnifiedTests(unittest.TestCase):
    def test_discovery_and_evidence(self):
        rows = query(2048, 1024)["direct"]
        self.assertEqual(rows[0]["id"], "ar4ja-2048-1024-512")
        standard = lookup("ar4ja-ccsds-2048-1024-512")
        self.assertTrue(rows[0]["capture"])
        self.assertIsNone(standard["capture"])
        self.assertTrue(standard["independent"])
        result = query(6144, family="ar4ja")
        self.assertEqual(len(result["direct"]), 1)
        self.assertEqual(result["groups"][0]["count"], 2685)
        self.assertEqual(len(query(6144, family="ar4ja", expand=True)["direct"]), 2686)
        self.assertEqual(ar4ja.summary(), {"standard": 9, "observed": 20, "batch": 30314})

    def test_patent_size_by_n_and_by_nk(self):
        w = query(576, family="wimax")["direct"]
        self.assertEqual(sum(r["origin"] == "standard" for r in w), 6)
        self.assertEqual(w[-1]["origin"], "hypothesis")
        self.assertTrue(w[-1]["reason"])
        self.assertFalse(w[-1]["capture"])
        self.assertFalse(query(576, 360, family="wimax")["direct"])
        result = query(576, 360)
        self.assertEqual(len([r for r in result["direct"] if r["family"] == "ar4ja"]), 7)
        self.assertFalse(result["groups"])
        self.assertTrue(all(item["missing"] for item in result["conditional"]))

    def test_dynamic_export_roundtrip_and_unique_parameter_keys(self):
        ident, opts = _parse("nr-bg1-z24@rv=1,e=1692", ["filler=12", "qm=4", "ncb=1558"])
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "nr.mat"
            meta = export(ident, opts, path)
            mat = loadmat(path)
            self.assertEqual(mat["H_tx"].shape[1], 1692)
            self.assertEqual(meta["n"], 1692)
            self.assertEqual(meta["k"], 516)
            self.assertEqual(meta["id"], "nr-bg1-z24@e=1692,filler=12,ncb=1558,qm=4,rv=1")
            self.assertTrue(meta["wire_independent"])
            self.assertEqual(mat["tx_positions"].size, 1692)
            self.assertTrue(np.min(mat["tx_positions"]) >= 1)
            self.assertEqual(json.loads(mat["metadata_json"].item()), meta)
            with self.assertRaises(FileExistsError):
                export(ident, opts, path)
        with self.assertRaises(ValueError):
            _parse("nr-bg1-z24@rv=1", ["rv=0"])

    def test_ar4ja_observed_and_standard_exports_differ(self):
        obs, _ = build("ar4ja-2048-1024-512", {})
        std, _ = build("ar4ja-ccsds-2048-1024-512", {})
        self.assertEqual(obs.h_tx.shape, std.h_tx.shape)
        self.assertGreater((obs.h_tx != std.h_tx).nnz, 0)
        self.assertFalse(np.array_equal(obs.tx, std.tx))
