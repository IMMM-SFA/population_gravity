"""Unit and integration tests for ``population_gravity.sa``."""

from __future__ import annotations

from pathlib import Path
import tempfile
import unittest

import numpy as np

import population_gravity.downscale_utilities as utils
from population_gravity.sa.engine import (
    _slice_kernel,
    build_synthetic_state_context,
    compute_suitability_v2_fast,
    simulate_9_decades,
)
from population_gravity.sa.metrics import (
    METRIC_NAMES,
    active_footprint_fraction,
    aggregate_to_tiles,
    build_metric_baseline,
    build_tile_mapping,
    centroid_shift_and_dispersion,
    compute_all_metrics,
    duncan_redistribution_index,
    global_morans_i_queen,
    normalized_entropy,
    spatial_gini,
    urban_rural_correlation,
    vectorized_jansen_sobol,
)
from population_gravity.sa.problem import (
    DECADES,
    FACTOR_NAMES,
    build_sa_problem,
    generate_morris_samples,
    generate_sobol_samples,
)
from population_gravity.sa.runner import (
    is_state_complete,
    load_state_results,
    run_state_gsa,
)


class TestFastV2Engine(unittest.TestCase):
    def test_fast_v2_matches_reference_growth_and_decline(self):
        ctx = build_synthetic_state_context(h=32, w=32, seed=42)
        tot = ctx.urban_2010_2d + ctx.rural_2010_2d

        for alpha, beta, k_km in [
            (1.9, 1.5, 10.0),
            (-1.9, 1.5, 10.0),
            (1.2, -0.4, 8.0),
            (-1.2, 0.3, 6.0),
            (0.0, 0.8, 10.0),
        ]:
            dk, vm, ry, rx = utils.build_regular_grid_kernel(ctx.raster_res, k_km * 1000.0)
            s_ref = utils.compute_suitability_2d(
                tot,
                alpha,
                beta,
                dk,
                vm,
                ry,
                rx,
                legacy_compat=False,
                pop_min_threshold=1e-2,
                focal_rows=ctx.rows_w,
                focal_cols=ctx.cols_w,
            )[ctx.rows_w, ctx.cols_w]

            dk2, vm2, ry2, rx2 = _slice_kernel(
                ctx.dist_km_100, ctx.ry_100, ctx.rx_100, ctx.raster_res, k_km * 1000.0
            )
            s_fast_g = compute_suitability_v2_fast(
                tot, alpha, beta, dk2, vm2, ry2, rx2, ctx.rows_w, ctx.cols_w,
                pop_min_threshold=1e-2, require_exact_tail=False,
            )
            s_fast_d = compute_suitability_v2_fast(
                tot, alpha, beta, dk2, vm2, ry2, rx2, ctx.rows_w, ctx.cols_w,
                pop_min_threshold=1e-2, exact_focal_mask=(ctx.urban_2010_w > 0.0),
                require_exact_tail=True,
            )

            pg_ref, _ = utils.allocate_population(
                ctx.urban_2010_w, s_ref, ctx.mask_base, ctx.urban_2010_sum * 1.2,
                legacy_compat=False, pop_min_threshold=1e-2,
            )
            pg_fast, _ = utils.allocate_population(
                ctx.urban_2010_w, s_fast_g, ctx.mask_base, ctx.urban_2010_sum * 1.2,
                legacy_compat=False, pop_min_threshold=1e-2,
            )
            g_rel = float(np.abs(pg_fast - pg_ref).sum() / (ctx.urban_2010_sum * 1.2))
            self.assertLess(g_rel, 1e-9, f"Growth mismatch at ({alpha}, {beta}, {k_km})")

            pd_ref, _ = utils.allocate_population(
                ctx.urban_2010_w, s_ref, ctx.mask_base, ctx.urban_2010_sum * 0.8,
                legacy_compat=False, pop_min_threshold=1e-2,
            )
            pd_fast, _ = utils.allocate_population(
                ctx.urban_2010_w, s_fast_d, ctx.mask_base, ctx.urban_2010_sum * 0.8,
                legacy_compat=False, pop_min_threshold=1e-2,
            )
            d_rel = float(np.abs(pd_fast - pd_ref).sum() / (ctx.urban_2010_sum * 0.8))
            self.assertLess(d_rel, 1e-9, f"Decline mismatch at ({alpha}, {beta}, {k_km})")

    def test_simulate_9_decades_mass_conservation_and_hard_zero_mask(self):
        ctx = build_synthetic_state_context(h=32, w=32, seed=99)
        # Test both growth and severe decline, plus gamma_m = 0 (hard mask zeros must stay 0)
        for params in [
            (1.5, 0.8, -1.2, 0.5, 10.0, 0.12, -0.15, 0.0, 1.3),
            (-1.8, 1.8, 0.5, -0.3, 6.0, -0.06, 0.05, 1.8, 0.6),
        ]:
            res = simulate_9_decades(ctx, params, return_1km_snapshots=True)
            self.assertEqual(res["metrics"].shape, (len(DECADES), len(METRIC_NAMES)))
            self.assertTrue(np.all(np.isfinite(res["metrics"])))
            self.assertLess(res["max_rel_mass_err"], 1e-10)
            # Hard-excluded mask == 0 cells that started unpopulated must stay 0 under growth
            if params[5] > 0:
                zero_mask_empty = (ctx.mask_base == 0.0) & (ctx.urban_2010_w == 0.0)
                if np.any(zero_mask_empty):
                    self.assertTrue(np.all(res["km1_urban"][2100][zero_mask_empty] == 0.0))


class TestSpatialMetricsAndSobol(unittest.TestCase):
    def test_analytic_spatial_metrics(self):
        # Uniform vs single-spike Gini & Entropy
        unif = np.full(100, 10.0)
        self.assertAlmostEqual(spatial_gini(unif), 0.0, places=12)
        self.assertAlmostEqual(normalized_entropy(unif), 1.0, places=12)
        self.assertAlmostEqual(active_footprint_fraction(unif, 1.0), 1.0, places=12)

        spike = np.zeros(100)
        spike[0] = 500.0
        self.assertAlmostEqual(spatial_gini(spike), 0.99, places=12)
        self.assertAlmostEqual(normalized_entropy(spike), 0.0, places=12)
        self.assertAlmostEqual(active_footprint_fraction(spike, 1.0), 0.01, places=12)

        # 6x6 grid for Moran's I, Centroid Shift, Duncan Redistribution, Correlation
        rows, cols = np.divmod(np.arange(36), 6)
        u0 = np.zeros(36)
        u0[0] = 100.0  # at (0, 0)
        r0 = np.full(36, 10.0)
        base = build_metric_baseline(rows, cols, (1000.0, 1000.0), u0, r0)

        # Identical -> 0 shift, 0 redistribution
        shift0, _ = centroid_shift_and_dispersion(u0, base, base.base_centroid_urban)
        self.assertAlmostEqual(shift0, 0.0, places=12)
        self.assertAlmostEqual(duncan_redistribution_index(u0, base.base_shares_urban), 0.0, places=12)

        # Move single spike from (0,0) to (3,4) -> exact 5.0 km shift, D = 1.0
        u1 = np.zeros(36)
        u1[3 * 6 + 4] = 100.0
        shift5, disp0 = centroid_shift_and_dispersion(u1, base, base.base_centroid_urban)
        self.assertAlmostEqual(shift5, 5.0, places=12)
        self.assertAlmostEqual(disp0, 0.0, places=12)
        self.assertAlmostEqual(duncan_redistribution_index(u1, base.base_shares_urban), 1.0, places=12)

        # Clustered left-half vs right-half -> strong positive Queen Moran's I
        clustered = np.where(cols < 3, 100.0, 0.0)
        mi_pos = global_morans_i_queen(clustered, base)
        self.assertGreater(mi_pos, 0.5)

        # Verify exact Moran's I against brute-force Queen adjacency sum
        W = np.zeros((36, 36), dtype=np.float64)
        for i in range(36):
            for j in range(36):
                if i != j and abs(rows[i] - rows[j]) <= 1 and abs(cols[i] - cols[j]) <= 1:
                    W[i, j] = 1.0
        z = clustered - clustered.mean()
        mi_exact = (36.0 / W.sum()) * float(z @ W @ z) / float(z @ z)
        self.assertAlmostEqual(mi_pos, mi_exact, places=12)

        # Perfect positive / negative urban-rural correlation
        x = np.arange(36, dtype=np.float64)
        self.assertAlmostEqual(urban_rural_correlation(x, 2.0 * x + 5.0), 1.0, places=12)
        self.assertAlmostEqual(urban_rural_correlation(x, -3.0 * x + 10.0), -1.0, places=12)

        # Tile aggregation preserves total mass exactly
        tmap = build_tile_mapping(rows, cols, tile_km=2)
        tiled = aggregate_to_tiles(x, tmap)
        self.assertAlmostEqual(float(tiled.sum()), float(x.sum()), places=5)
        self.assertEqual(compute_all_metrics(u0, r0, base).shape, (len(METRIC_NAMES),))

    def test_vectorized_jansen_sobol_matches_salib_on_ishigami(self):
        from SALib.analyze import sobol as sobol_analyze
        from SALib.sample import sobol as sobol_sample

        prob = {
            "num_vars": 3,
            "names": ["x1", "x2", "x3"],
            "bounds": [[-np.pi, np.pi], [-np.pi, np.pi], [-np.pi, np.pi]],
        }
        X = sobol_sample.sample(prob, 256, calc_second_order=True, seed=123)
        y0 = np.sin(X[:, 0]) + 7.0 * (np.sin(X[:, 1]) ** 2) + 0.1 * (X[:, 2] ** 4) * np.sin(X[:, 0])
        # Stack 4 shifted/scaled columns + 1 constant column
        Y_mat = np.column_stack([y0, 3.0 * y0 + 50.0, -2.0 * y0, y0 * 0.01, np.full_like(y0, 7.0)])

        s1_vec, st_vec = vectorized_jansen_sobol(Y_mat, D=3, calc_second_order=True)
        ref = sobol_analyze.analyze(prob, y0, calc_second_order=True, seed=123)

        for col in range(4):
            np.testing.assert_allclose(s1_vec[:, col], ref["S1"], atol=1e-10, rtol=1e-10)
            np.testing.assert_allclose(st_vec[:, col], ref["ST"], atol=1e-10, rtol=1e-10)
        # Constant column yields exact zeros
        np.testing.assert_array_equal(s1_vec[:, 4], np.zeros(3))
        np.testing.assert_array_equal(st_vec[:, 4], np.zeros(3))


class TestEndToEndSyntheticGSA(unittest.TestCase):
    def test_problem_samplers_and_end_to_end_runner_with_checkpoint_resume(self):
        prob = build_sa_problem()
        self.assertEqual(prob["num_vars"], 9)
        self.assertEqual(tuple(prob["names"]), FACTOR_NAMES)
        sx = generate_sobol_samples(N=8, seed=11, calc_second_order=True)
        mx = generate_morris_samples(r=4, seed=11)
        self.assertEqual(sx.shape, (8 * (2 * 9 + 2), 9))
        self.assertEqual(mx.shape, (4 * (9 + 1), 9))

        ctx = build_synthetic_state_context(h=24, w=24, tile_km=4, seed=5)
        with tempfile.TemporaryDirectory() as td:
            out_root = Path(td) / "sa_out"
            manifest = run_state_gsa(
                "synthetic",
                out_root,
                N=8,
                morris_r=4,
                n_workers=1,
                seed=11,
                num_resamples=20,
                show_progress=False,
                ctx_override=ctx,
            )
            self.assertEqual(manifest["status"], "complete")
            self.assertEqual(manifest["nonfinite_count"], 0)
            self.assertLess(manifest["max_rel_mass_err"], 1e-10)
            self.assertTrue(is_state_complete(out_root / "synthetic", 8, 4, 11))

            # Resume should immediately return cached manifest
            manifest2 = run_state_gsa(
                "synthetic",
                out_root,
                N=8,
                morris_r=4,
                n_workers=1,
                seed=11,
                num_resamples=20,
                resume=True,
                show_progress=False,
                ctx_override=ctx,
            )
            self.assertEqual(manifest2["completed_at"], manifest["completed_at"])

            # Reload and verify all tables & spatial payloads
            loaded = load_state_results("synthetic", out_root)
            self.assertEqual(loaded["sobol_samples"].shape, (160, 9))
            self.assertEqual(len(loaded["sobol_metrics"]), 160 * len(DECADES))
            self.assertEqual(len(loaded["sobol_indices"]), len(DECADES) * len(METRIC_NAMES) * 9)
            self.assertEqual(len(loaded["sobol_s2"]), len(DECADES) * len(METRIC_NAMES) * 36)
            self.assertIn("total_2100_pi90", loaded["spatial_1km"])
            self.assertIn("total_2100_dominant", loaded["spatial_tiles"])
            self.assertIn("total_2100_eof_gen_ST", loaded["spatial_tiles"])

            # Sanity check: urban_share depends strictly on urban_decadal_rate & rural_decadal_rate
            us = loaded["sobol_indices"]
            us_2100 = us[(us["decade"] == 2100) & (us["metric"] == "urban_share")].set_index("factor")
            other_factors = [
                f for f in FACTOR_NAMES if f not in ("urban_decadal_rate", "rural_decadal_rate")
            ]
            for fac in other_factors:
                self.assertLess(abs(float(us_2100.loc[fac, "ST"])), 1e-10)
            self.assertGreater(
                us_2100.loc["urban_decadal_rate", "ST"] + us_2100.loc["rural_decadal_rate", "ST"],
                0.80,
            )

    def test_delta_analyze_salib_compat_nonzero_base(self):
        """Ensure Borgonovo delta branch (Y_base >= 32) works cleanly across SALib 1.5 & 1.6+."""
        ctx = build_synthetic_state_context(h=20, w=20, tile_km=4, seed=13)
        with tempfile.TemporaryDirectory() as td:
            out_root = Path(td) / "sa_delta"
            manifest = run_state_gsa(
                "synthetic",
                out_root,
                N=16,  # 2N = 32 independent base samples -> triggers SALib delta.analyze!
                morris_r=4,
                n_workers=1,
                seed=19,
                num_resamples=15,
                show_progress=False,
                ctx_override=ctx,
            )
            self.assertEqual(manifest["status"], "complete")
            loaded = load_state_results("synthetic", out_root)
            dlt = loaded["delta_indices"]
            us_d = dlt[(dlt["decade"] == 2100) & (dlt["metric"] == "urban_share")]
            self.assertTrue(np.all(np.isfinite(us_d["delta"].values)))
            self.assertGreater(float(us_d["delta"].max()), 0.1)


if __name__ == "__main__":
    unittest.main()
