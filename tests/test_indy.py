import tempfile
import unittest
from importlib.util import find_spec
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from indy import IndentationCurve, contact, maps, popin, slip


class ContactTests(unittest.TestCase):
    def test_multilayer_limits_and_top_film_recovery(self):
        radius = np.geomspace(1e-10, 1e-2, 30)
        assert_allclose(contact.multilayer_modulus(radius, [2e-7, 3e-7], [100e9, 100e9], 100e9), 100e9)
        expected = contact.multilayer_modulus(radius, [2e-7, 3e-7], [80e9, 120e9], 180e9)
        assert_allclose(expected[[0, -1]] / 1e9, [80, 180], rtol=0.002)
        fitted = contact.fit_multilayer_top_modulus(radius, expected, [2e-7, 3e-7], [120e9], 180e9)
        assert_allclose(fitted.top_reduced_modulus, 80e9, rtol=1e-6)
        assert_allclose(fitted.predicted, expected, rtol=1e-7)
        with self.assertRaises(ValueError):
            contact.multilayer_modulus(radius, [0], [100e9], 180e9)
        with self.assertRaises(ValueError):
            contact.fit_multilayer_top_modulus(radius, expected, [2e-7], [120e9], 180e9)
        with self.assertRaises(ValueError):
            contact.sample_reduced_modulus(2e12, 1e12, 0.07)

    def test_reduced_modulus_round_trip(self):
        er = contact.reduced_modulus(100e9, 0.3, 1140e9, 0.07)
        assert_allclose(contact.sample_modulus(er, 0.3, 1140e9, 0.07), 100e9)
        with self.assertRaises(ValueError):
            contact.sample_modulus(0, 0.3, 1140e9, 0.07)

    def test_oliver_pharr_and_invalid_contact(self):
        p = contact.oliver_pharr(100e-9, 1e-3, 50_000)
        assert_allclose(p.contact_depth, 85e-9)
        assert_allclose(p.area, 24.5 * (85e-9)**2)
        assert_allclose(p.hardness, 1e-3 / p.area)
        assert_allclose(p.indentation_modulus, 50_000 * np.sqrt(np.pi) / (2 * np.sqrt(p.area)))
        with self.assertRaises(ValueError):
            contact.oliver_pharr(1e-9, 1e-3, 100)

    def test_hertz_and_bilayer_limits(self):
        assert_allclose(contact.hertz_load([0, 1e-6], 1e-3, 100e9),
                        [0, (4 / 3) * 100e9 * np.sqrt(1e-3) * 1e-9])
        values = contact.doerner_nix([1e-12, 1e6], 1e-6, 100e9, 200e9, alpha=1)
        assert_allclose(values, [100e9, 200e9], rtol=1e-10)
        depth = np.linspace(0, 100e-9, 20)
        assert_allclose(contact.fit_hertz_modulus(depth, contact.hertz_load(depth, 1e-6, 100e9), 1e-6), 100e9)

    def test_saha_and_bilayer_hardness(self):
        assert_allclose(contact.doerner_nix_saha([0, 1], [1, 1], 1, 100, 200, alpha=1),
                        [1 / ((1 - np.exp(-1)) / 100 + np.exp(-1) / 200), 200])
        assert_allclose(contact.bhattacharya_nix([0, 100], 1, 2, 8, alpha=1, exponent=2), [2, 8])
        with self.assertRaises(ValueError):
            contact.doerner_nix_saha(1.1, 1, 1, 100, 200, alpha=1)

    def test_calibrated_area_and_loubet(self):
        area = contact.area_function([1e-7, 2e-7], [24.5, 1e-8, -1e-13])
        assert_allclose(area, [24.5 * (1e-7)**2 + 1e-15 - 1e-13 * np.sqrt(1e-7),
                               24.5 * (2e-7)**2 + 2e-15 - 1e-13 * np.sqrt(2e-7)])
        p = contact.calibrated_contact(100e-9, 1e-3, 50_000, [24.5], method="loubet")
        assert_allclose(p.contact_depth, 96e-9)
        p2 = contact.calibrated_contact(100e-9, 1e-3, 50_000, [24.5])
        assert_allclose(p2.area, contact.oliver_pharr(100e-9, 1e-3, 50_000).area)
        with self.assertRaises(ValueError):
            contact.area_function(1e-7, [-24.5])

    def test_mencik_and_doerner_fit(self):
        assert_allclose(contact.mencik([0, 1], 1, 100, 200, model="linear"), [100, 200])
        assert_allclose(contact.mencik([0, 100], 1, 100, 200, model="exponential"), [100, 200])
        assert_allclose(contact.mencik([0, 100], 1, 100, 200, model="reciprocal_exponential"), [100, 200])
        depth = np.linspace(80e-9, 500e-9, 30)
        expected = contact.doerner_nix(depth, 150e-9, 80e9, 200e9, alpha=0.8)
        result = contact.fit_doerner_nix(depth, expected, 150e-9, 200e9,
                                         initial_film_modulus=100e9)
        assert_allclose([result.film_reduced_modulus / 1e9, result.alpha], [80, 0.8], rtol=1e-5)
        assert_allclose(result.predicted, expected, rtol=1e-7)
        with self.assertRaises(ValueError):
            contact.fit_doerner_nix(depth, np.full_like(depth, 200e9), 150e-9, 200e9,
                                    initial_film_modulus=100e9)


class CurveTests(unittest.TestCase):
    def test_peak_criteria_and_sample_stencils(self):
        curve = IndentationCurve(np.array([0, 1, 2, 12, 13, 14, 24, 25, 26]) * 1e-9,
                                 np.arange(9) * 1e-3)
        for criterion, prominence, starts in (
            ("depth_increment", 5e-9, [2, 5]), ("depth_curvature", 5e-9, [1, 4]),
            ("compliance", 5e-6, [2, 5]),
        ):
            events = popin.detect_peaks(curve, prominence, criterion=criterion)
            self.assertEqual([event.end_index for event in events], [3, 6])
            self.assertEqual([event.start_index for event in events], starts)
            assert_allclose([event.load for event in events], [3e-3, 6e-3])
        self.assertEqual(popin.detect_peaks(curve, 100e-9), [])
        with self.assertRaisesRegex(ValueError, "strictly increasing"):
            popin.detect_peaks(IndentationCurve(curve.depth, np.ones(9)), 1, criterion="compliance")

    def test_csv_units_and_immutable_data(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "curve.csv"
            path.write_text("depth,load,stiffness\n0,0,1\n10,2,3\n", encoding="utf-8")
            curve = IndentationCurve.from_csv(path, skiprows=1, depth_scale=1e-9,
                                              load_scale=1e-3, stiffness_column=2)
        assert_allclose(curve.depth, [0, 10e-9])
        assert_allclose(curve.stiffness, [1, 3])
        assert_allclose(curve.loading_work(), 1e-11)
        with self.assertRaises(ValueError):
            curve.depth[0] = 4
        with self.assertRaises(ValueError):
            IndentationCurve([1, 0], [1, 1]).loading_work()

    def test_event_runs(self):
        curve = IndentationCurve([0, 1, 4, 8, 9, 12], [0, 1, 2, 3, 4, 5])
        events = popin.detect_jumps(curve, 3)
        self.assertEqual([(e.start_index, e.end_index) for e in events], [(1, 3), (4, 5)])
        self.assertEqual([e.displacement_jump for e in events], [7, 3])
        self.assertEqual(popin.detect_jumps(curve, 10), [])

    def test_empirical_cdf_ties_and_weibull(self):
        x, y = popin.empirical_cdf([2, 1, 2, 3])
        assert_array_equal(x, [1, 2, 3])
        assert_allclose(y, [0.25, 0.75, 1])
        fit = popin.fit_weibull([1, 2, 3, 4, 5])
        assert_allclose(fit.cdf([1, 2]) + fit.survival([1, 2]), [1, 1])
        with self.assertRaises(ValueError):
            popin.fit_weibull([1, 1])

    def test_modified_weibull_and_energy(self):
        assert_allclose(popin.modified_weibull_cdf([0, 10], 2, 10), [0, 0.5])
        shape, median = popin.fit_modified_weibull_cdf([1, 2, 3, 4, 5])
        self.assertGreater(shape, 0)
        self.assertGreater(median, 0)
        curve = IndentationCurve([0, 1e-9, 3e-9], [0, 1e-3, 1e-3])
        result = popin.event_energy(curve, 1, 2, elastic_change=1e-12,
                                    fracture_area=1e-12, fracture_fraction=0.5,
                                    young_modulus=100e9, poisson=0.3, stress_state="plane strain")
        assert_allclose([result.work, result.dissipation, result.fracture_energy], [2e-12, 1e-12, 0.5e-12])
        assert_allclose(result.energy_release_rate, 0.5)
        assert_allclose(result.toughness_estimate, np.sqrt(100e9 / 0.91 * 0.5))
        with self.assertRaises(ValueError):
            popin.event_energy(curve, 1, 2, fracture_area=1e-12)
        with self.assertRaises(ValueError):
            popin.event_energy(curve, 1, 2, elastic_change=3e-12)


class SlipTests(unittest.TestCase):
    def test_hcp_families_symmetry_and_lattice_ratio(self):
        for family, count in (("basal", 3), ("prismatic", 3), ("pyramidal_ca", 12)):
            systems = slip.hexagonal_slip_systems(family, c_over_a=1.587)
            self.assertEqual(systems.normals.shape, (count, 3))
            assert_allclose(np.sum(systems.normals * systems.directions, axis=1), 0, atol=1e-10)
            other = systems.rotated(slip.bunge_rotation([60, 0, 0]))
            assert_allclose(slip.mprime(systems, other).max(axis=1), 1, atol=1e-10)
        first = slip.hexagonal_slip_systems("pyramidal_ca", c_over_a=1.5)
        second = slip.hexagonal_slip_systems("pyramidal_ca", c_over_a=1.8)
        self.assertFalse(np.allclose(first.directions, second.directions))
        assert_allclose(slip.misorientation_angle([0, 0, 0], [60, 0, 0], symmetry="hexagonal"), 0, atol=1e-12)
        assert_allclose(slip.misorientation_angle([0, 0, 0], [90, 0, 0], symmetry="cubic"), 0, atol=1e-12)
        assert_allclose(slip.misorientation_angle([0, 0, 0], [90, 0, 0]), 90)

    def test_boundary_plane_intersection_factor_requires_defined_trace(self):
        systems = slip.SlipSystems([[0, 0, 1]], [[1, 0, 0]])
        rotated = systems.rotated(slip.bunge_rotation([60, 0, 0]))
        assert_allclose(slip.boundary_trace_factor(systems, rotated, [1, 1, 0]), [[0.5]])
        with self.assertRaisesRegex(ValueError, "undefined"):
            slip.boundary_trace_factor(systems, systems, [0, 0, 1])

    def test_mprime_rotation_and_schmid(self):
        systems = slip.SlipSystems([[0, 0, 1]], [[1, 0, 0]])
        rot = [[0, -1, 0], [1, 0, 0], [0, 0, 1]]
        assert_allclose(slip.mprime(systems, systems), [[1]])
        assert_allclose(slip.mprime(systems, systems.rotated(rot)), [[0]], atol=1e-15)
        assert_allclose(slip.schmid_factors(systems, [1, 0, 1]), [0.5])
        with self.assertRaises(ValueError):
            systems.rotated(np.diag([1, 1, -1]))
        with self.assertRaises(ValueError):
            slip.SlipSystems([[0, 0, 1]], [[0, 0, 1]])

    def test_n_factor_and_burgers(self):
        a = slip.SlipSystems([[0, 0, 1]], [[1, 0, 0]])
        b = slip.SlipSystems([[1, 0, 0]], [[0, 0, 1]])
        assert_allclose(slip.n_factor(a, b), [[1]])
        assert_allclose(slip.mprime(a, b), [[0]])
        assert_allclose(slip.residual_burgers(a, b, 2, 2), [[np.sqrt(8)]])
        reverse = slip.SlipSystems([[0, 0, 1]], [[-1, 0, 0]])
        assert_allclose(slip.residual_burgers(a, reverse, 2, 3), [[1]])

    def test_cubic_slip_and_bunge_orientation(self):
        for structure in ("fcc", "bcc"):
            systems = slip.cubic_slip_systems(structure)
            self.assertEqual(systems.normals.shape, (12, 3))
            assert_allclose(np.diag(slip.mprime(systems, systems)), np.ones(12))
            rotated = systems.rotated(slip.bunge_rotation([20, 45, 70]))
            assert_allclose(slip.mprime(rotated, rotated), slip.mprime(systems, systems), atol=1e-14)
        assert_allclose(slip.bunge_rotation([0, 0, 0]), np.eye(3))


class MapTests(unittest.TestCase):
    @unittest.skipUnless(find_spec("sklearn"), "install the analysis extra")
    def test_gaussian_posteriors_missing_uncertain_and_physical_units(self):
        h = np.array([[1.9, 2, 2.1, np.nan], [5.9, 6, 6.1, -1]]) * 1e9
        e = np.where(h < 3e9, 100e9, 200e9)
        fitted = maps.gaussian_mixture_phases(h, e, 2, feature_set="h", seed=42)
        assert_array_equal(fitted.labels, [[1, 1, 1, 0], [2, 2, 2, 0]])
        assert_allclose(fitted.centers[:, 0], [2e9, 6e9])
        assert_allclose(fitted.weights, [0.5, 0.5])
        assert_allclose(fitted.posterior[:, :3].sum(axis=-1), 1)
        self.assertTrue(np.isnan(fitted.posterior[:, 3]).all())
        self.assertTrue(np.isfinite([fitted.aic, fitted.bic]).all())
        overlap = np.linspace(1, 10, 100).reshape(10, 10)
        uncertain = maps.gaussian_mixture_phases(overlap, overlap * 2, 2, feature_set="h",
                                                 minimum_posterior=0.99, seed=42)
        self.assertTrue(np.any(uncertain.labels == 0))
        self.assertLess(uncertain.fractions.sum(), 1)
        self.assertTrue(np.isfinite(uncertain.posterior).all())

    def test_processing_preserves_raw_samples_and_missing_footprints(self):
        original = np.array([[1, 2, 3], [4, np.nan, 6], [7, 8, 9.0]])
        before = original.copy()
        processed = maps.process_map(original, refinement=2, sigma=0.5)
        assert_allclose(original, before)
        self.assertEqual(processed.smoothed.shape, (5, 5))
        assert_allclose(processed.interpolated[::2, ::2], original)
        assert_allclose(processed.x[::2], [0, 1, 2])
        self.assertTrue(np.isnan(processed.smoothed[2, 2]))
        filled = maps.process_map(original, refinement=2, sigma=0.5, fill_missing=True)
        self.assertTrue(np.isfinite(filled.smoothed[2, 2]))
        with self.assertRaises(ValueError):
            maps.process_map(original, refinement=1000)

    def test_serpentine_raster(self):
        assert_array_equal(maps.rasterize_scan(range(6), 2, 3, serpentine=True),
                           [[0, 1, 2], [5, 4, 3]])
        with self.assertRaises(ValueError):
            maps.rasterize_scan(range(5), 2, 3)

    def test_clustering_preserves_missing_and_orders_labels(self):
        h = [[2, 2.1, np.nan], [6, 6.1, -1]]
        e = [[100, 101, 100], [200, 201, 100]]
        result = maps.cluster_phases(h, e, 2, seed=2)
        assert_array_equal(result.labels, [[1, 1, 0], [2, 2, 0]])
        assert_allclose(result.centers, [[2.05, 100.5], [6.05, 200.5]])
        assert_allclose(result.fractions, [0.5, 0.5])
        with self.assertRaises(ValueError):
            maps.cluster_phases([[1, 1]], [[2, 2]], 2)

    def test_plotting(self):
        import matplotlib
        matplotlib.use("Agg", force=True)
        import matplotlib.pyplot as plt
        ax, image = maps.plot_map([[1, 2]], units="Pa")
        self.assertEqual(image.get_array().shape, (1, 2))
        ax2 = maps.plot_curve(IndentationCurve([0, 1], [0, 2]))
        self.assertEqual(len(ax2.lines), 1)
        plt.close("all")

    def test_kamm_shells_missing_and_regularization(self):
        h = np.array([[1, 2, 4], [3, np.nan, 5]], dtype=float) * 1e9
        e = h * 2
        one = maps.kamm_descriptors(h, e)
        two = maps.kamm_descriptors(h, e, order=2)
        assert_allclose(one.kamm[0, 0], (6e18 + 16e18) / 3)
        assert_allclose(one.kaem[0, 0], 6e9 / 3)
        assert_allclose(one.kapm[0, 0], 3e9 / 3)
        assert_allclose(two.kamm[0, 0], 30e18 / 2)
        self.assertTrue(np.isnan(one.kamm[1, 1]))
        isolated = maps.kamm_descriptors([[1e9, np.nan]], [[2e9, np.nan]])
        assert_allclose(isolated.kamm[0, 0], 0)
        singular = maps.kamm_descriptors([[1e9, 1e9 + 1000]], [[1e9, 2e9]])
        self.assertTrue(np.isinf(singular.ratio[0, 0]))

    def test_kamm_clustering_and_phase_stats(self):
        h = np.array([[2, 2.1], [6, 6.1]]) * 1e9
        e = np.array([[100, 101], [200, 201]]) * 1e9
        result = maps.cluster_phases(h, e, 2, seed=2, kamm_order=1)
        self.assertEqual(result.centers.shape, (2, 3))
        self.assertEqual(result.labels.shape, h.shape)
        stats = maps.phase_statistics(h, result.labels)
        self.assertEqual(sum(stat.count for stat in stats), 4)
        assert_allclose(sum(stat.fraction for stat in stats), 1)
        with self.assertRaises(ValueError):
            maps.kamm_descriptors(h, e, order=3)


if __name__ == "__main__":
    unittest.main()
