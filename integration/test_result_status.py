"""Regression tests for status and availability at the subprocess boundary."""

import unittest

from integration.hydrobear_engine import HydroBearEngine, OperatingConditions, Status, _parse_finite_float


class ResultStatusTest(unittest.TestCase):
    def test_nonfinite_numeric_literals_are_rejected(self):
        self.assertEqual(_parse_finite_float("4.2e-10"), 4.2e-10)
        for literal in ("1e999", "-1e999", "NaN", "Infinity"):
            with self.subTest(literal=literal), self.assertRaises(ValueError):
                _parse_finite_float(literal)

    def test_failure_status_overrides_inconsistent_matrix_availability(self):
        matrix = [[1.0, 2.0], [-3.0, 4.0]]
        eq = dict(converged=True, eccentricity_ratio=.3, attitude_angle_deg=20.0,
                  h_min_m=2e-5, p_max_abs_pa=2e6, force_residual_rel=1e-6)
        film = dict(t_eff_visc_c=52.0, viscosity_eff_pa_s=.02, sommerfeld_din=2.0,
                    power_loss_w=30.0, flow_lateral_m3_s=1e-6)
        kc = dict(valid=True, k_n_per_m=matrix, c_ns_per_m=matrix,
                  k_load_frame_n_per_m=matrix, c_load_frame_ns_per_m=matrix)
        cond = OperatingConditions(3000, 4000)
        for raw in (Status.EQUILIBRIUM_NOT_CONVERGED, Status.THERMAL_NOT_CONVERGED,
                    Status.PRESSURE_NOT_CONVERGED, Status.OUT_OF_DOMAIN, Status.KC_UNAVAILABLE,
                    Status.KC_INVALID, Status.KC_NOT_EVALUATED, "UNKNOWN"):
            with self.subTest(status=raw):
                result = HydroBearEngine._to_result(cond, dict(status=raw, equilibrium=eq, film=film, kc=kc))
                self.assertFalse(result.kc_valid)
                self.assertIsNone(result.k_n_per_m)
                self.assertIsNone(result.c_ns_per_m)
                self.assertEqual(result.equilibrium_converged, raw in (
                    Status.KC_UNAVAILABLE, Status.KC_INVALID, Status.KC_NOT_EVALUATED,
                ))
        ok = HydroBearEngine._to_result(cond, dict(status="OK", equilibrium=eq, film=film, kc=kc))
        self.assertTrue(ok.kc_valid)
        self.assertEqual(ok.k_n_per_m, ((1.0, 2.0), (-3.0, 4.0)))
