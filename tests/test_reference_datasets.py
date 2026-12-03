import hashlib
import io
import json
import unittest
from importlib.util import find_spec

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from indy import contact, datasets, maps, popin, slip
from indy.workflow_io import curve_from_table, load_stabix_pair, read_numeric_table


class ReferenceDatasetTests(unittest.TestCase):
    def test_manifest_integrity_and_reproducibility(self):
        from examples.generate_reference_datasets import generate

        manifest = json.loads(datasets.get_path("manifest.json").read_text())
        for name, metadata in manifest["files"].items():
            contents = datasets.get_path(name).read_bytes()
            self.assertEqual(hashlib.sha256(contents).hexdigest(), metadata["sha256"])
        regenerated = generate()
        for name, contents in regenerated.items():
            if name == "manifest.json":
                continue
            delimiter = "," if name.endswith(".csv") else None
            assert_allclose(np.loadtxt(io.BytesIO(contents), delimiter=delimiter),
                            np.loadtxt(datasets.get_path(name), delimiter=delimiter),
                            rtol=1e-12, atol=1e-14)
        regenerated_manifest = json.loads(regenerated["manifest.json"])
        self.assertEqual({key: value for key, value in manifest.items() if key != "files"},
                         {key: value for key, value in regenerated_manifest.items() if key != "files"})
        with self.assertRaises(ValueError):
            datasets.get_path("..\\contact.py")

    def test_nims_reference_has_known_hardness_and_recovers_top_modulus(self):
        data = read_numeric_table(datasets.files("nims")[0].read_bytes(), delimiter=None)
        curve = curve_from_table(data, depth_column=0, load_column=2, stiffness_column=4)
        properties = contact.oliver_pharr(curve.depth, curve.load, curve.stiffness)
        assert_allclose(properties.hardness, 3e9, rtol=1e-12)
        sample = contact.sample_reduced_modulus(properties.indentation_modulus, 1140e9, 0.07)
        fitted = contact.fit_multilayer_top_modulus(
            np.sqrt(properties.area / np.pi), sample, [500e-9] * 3, [120e9, 70e9], 180e9,
        )
        assert_allclose(fitted.top_reduced_modulus, 80e9, rtol=1e-6)

    def test_popin_reference_events_are_known_for_both_detectors(self):
        for i, path in enumerate(datasets.files("popin")):
            data = read_numeric_table(path.read_bytes())
            curve = curve_from_table(data, depth_column=0, load_column=1)
            for events in (popin.detect_jumps(curve, 5e-9), popin.detect_peaks(curve, 5e-9)):
                self.assertEqual([event.end_index for event in events], [3, 7])
                assert_allclose([event.load for event in events],
                                np.array([3, 7]) * [0.05, 0.08, 0.11][i] * 1e-3)

    @unittest.skipUnless(find_spec("sklearn"), "install the analysis extra")
    def test_map_reference_recovers_synthetic_populations(self):
        data = read_numeric_table(datasets.files("tridimap")[0].read_bytes())
        fitted = maps.gaussian_mixture_phases(
            data[:, 0].reshape(6, 6) * 1e9, data[:, 1].reshape(6, 6) * 1e9, 2, feature_set="h", seed=42,
        )
        assert_array_equal(fitted.labels.ravel(), data[:, 2])
        assert_allclose(fitted.fractions, np.array([17, 18]) / 35)

    def test_stabix_reference_links_and_known_hexagonal_symmetry(self):
        gf2, rb = datasets.files("stabix")
        grains, boundaries = load_stabix_pair(gf2.read_bytes(), rb.read_bytes())
        self.assertEqual(grains.shape, (3, 12))
        self.assertEqual(boundaries.shape, (3, 14))
        assert_allclose(slip.misorientation_angle(grains[0, 1:4], grains[1, 1:4], symmetry="hexagonal"),
                        0, atol=1e-12)


if __name__ == "__main__":
    unittest.main()
