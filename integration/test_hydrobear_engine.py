"""Testes da camada de integracao HydroBear (executar: python -m unittest -v integration.test_hydrobear_engine).

Variavel de ambiente HYDROBEAR_EXE aponta para o binario (padrao: build/release-safe).
"""
from __future__ import annotations

import json
import math
import os
import sys
import tempfile
import time
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "integration"))

from hydrobear_engine import (BearingGeometry, EngineError, FixedConfiguration, HydroBearEngine, Lubricant,  # noqa: E402
                              ModelOptions, OperatingConditions, OperatingResult, Status, ThdVerificationStatus,
                              ThdVerificationTolerances, rotordin2_table_text, sha256_file, to_rotordin2_axes, validate_table)

EXE = Path(os.environ.get("HYDROBEAR_EXE", ROOT / "build" / "release-safe" / "bin" /
                          ("hydrobear.exe" if os.name == "nt" else "hydrobear.x")))


def config(**opt) -> FixedConfiguration:
    o = dict(cavitation_model="reynolds", thermal_model="isothermal", isothermal_temperature_c=50.0,
             piezoviscous=False, ntheta=48, nz=12, tol_reynolds=1e-9)
    o.update(opt)
    return FixedConfiguration(geometry=BearingGeometry(0.100, 0.050, 180e-6, 1, 360.0),
                              lubricant=Lubricant(prescribed_viscosity_pa_s=0.020), options=ModelOptions(**o))



def _native_case(thd: dict | None, eq_conv: bool = True, kc_valid: bool = True, status: str = "OK") -> dict:
    m = [[1.0e8, 2.0e7], [-3.0e7, 9.0e7]]
    film = {"t_eff_visc_c": 80.0, "viscosity_eff_pa_s": 0.01, "sommerfeld_din": 1.2, "power_loss_w": 200.0, "flow_lateral_m3_s": 1e-5}
    if thd is not None:
        film["thd_convergence"] = thd
    return {"status": status,
            "equilibrium": {"converged": eq_conv, "eccentricity_ratio": 0.69, "attitude_angle_deg": 34.7, "position_m": [2.8e-5, -4.0e-5],
                            "h_min_m": 2.2e-5, "p_max_abs_pa": 2.5e6, "force_residual_rel": 1e-7},
            "film": film,
            "kc": {"valid": kc_valid, "k_n_per_m": m, "c_ns_per_m": m, "k_load_frame_n_per_m": m, "c_load_frame_ns_per_m": m,
                   "diagnostics": {}, "message": "OK"}}


class ThermalStatusTests(unittest.TestCase):
    """Rodada 4 / P2.1: mapeamento de film.thd_convergence (sem executavel)."""

    P = OperatingConditions(3000.0, 4000.0)

    def test_thd_not_converged_blocks_equilibrium_and_kc(self):
        thd = {"evaluated": True, "converged": False, "d_force_rel": 1e-5, "energy_residual_rel": 3e-6, "mass_cell_residual": 1e-9}
        r = HydroBearEngine._to_result(self.P, _native_case(thd))
        self.assertIs(r.status, Status.THERMAL_NOT_CONVERGED)
        self.assertFalse(r.kc_valid)
        self.assertFalse(r.equilibrium_converged)
        for v in (r.k_n_per_m, r.c_ns_per_m, r.k_load_frame_n_per_m, r.c_load_frame_ns_per_m, r.eccentricity_ratio, r.position_m):
            self.assertIsNone(v)                      # ausente, nunca zero
        self.assertEqual(r.diagnostics["thd_convergence"]["energy_residual_rel"], 3e-6)
        json.dumps(r.to_json_dict(), allow_nan=False)  # sem NaN/Infinity

    def test_thd_not_converged_refines_native_equilibrium_status(self):
        thd = {"evaluated": True, "converged": False}
        r = HydroBearEngine._to_result(self.P, _native_case(thd, eq_conv=False, status="EQUILIBRIUM_NOT_CONVERGED"))
        self.assertIs(r.status, Status.THERMAL_NOT_CONVERGED)

    def test_thd_converged_and_isothermal_pass_through(self):
        r = HydroBearEngine._to_result(self.P, _native_case({"evaluated": True, "converged": True}))
        self.assertIs(r.status, Status.OK)
        self.assertTrue(r.kc_valid)
        r = HydroBearEngine._to_result(self.P, _native_case({"evaluated": False, "converged": False}))   # isotermico
        self.assertIs(r.status, Status.OK)
        r = HydroBearEngine._to_result(self.P, _native_case(None))                                      # nativo anterior
        self.assertIs(r.status, Status.OK)

    def test_wall_time_budget_maps_to_timeout_without_kc(self):
        # Rodada 7 / P0.11: o solver encerra o caso pelo orcamento de tempo e devolve JSON com o motivo.
        thd = {"evaluated": True, "converged": False, "stop_reason": "WALL_TIME_BUDGET"}
        c = _native_case(thd, eq_conv=False, status="EQUILIBRIUM_NOT_CONVERGED")
        c["equilibrium"]["wall_time_budget_exhausted"] = True
        r = HydroBearEngine._to_result(self.P, c)
        self.assertIs(r.status, Status.TIMEOUT)
        self.assertFalse(r.kc_valid)
        self.assertIsNone(r.k_n_per_m)
        self.assertTrue(r.message.startswith("WALL_TIME_BUDGET"))
        # orcamento nao esgotado: mapeamento anterior preservado
        c["equilibrium"]["wall_time_budget_exhausted"] = False
        self.assertIs(HydroBearEngine._to_result(self.P, c).status, Status.THERMAL_NOT_CONVERGED)

    def test_budget_line_is_per_case(self):
        e = HydroBearEngine.__new__(HydroBearEngine)
        e._timeout = 300.0
        self.assertEqual(e._budget(3), "  max_wall_time_s = 90.0\n")

    def test_input_invalid_is_not_masked(self):
        r = HydroBearEngine._to_result(self.P, _native_case({"evaluated": True, "converged": False}, status="OUT_OF_DOMAIN"))
        self.assertIs(r.status, Status.OUT_OF_DOMAIN)
        self.assertFalse(r.kc_valid)


class FeedStarvationTests(unittest.TestCase):
    """Rodada 5 / P1.3: film.thermal_network.feed_starved (sem executavel)."""

    P = OperatingConditions(3000.0, 4000.0)

    def _case(self, starved):
        c = _native_case({"evaluated": True, "converged": True})
        c["film"]["thermal_network"] = {"model": "consistent", "feed_starved": starved,
                                                     "feed_fresh_demand_m3_s": 1.5e-5, "feed_available_m3_s": 0.8e-5}
        return c

    def test_starved_feed_is_out_of_domain_without_kc(self):
        r = HydroBearEngine._to_result(self.P, self._case(True))
        self.assertIs(r.status, Status.OUT_OF_DOMAIN)
        self.assertFalse(r.kc_valid)
        for v in (r.k_n_per_m, r.c_ns_per_m, r.eccentricity_ratio, r.position_m):
            self.assertIsNone(v)
        self.assertTrue(r.message.startswith("FEED_STARVED"))
        self.assertTrue(r.diagnostics["thermal_network"]["feed_starved"])
        json.dumps(r.to_json_dict(), allow_nan=False)

    def test_sufficient_feed_passes(self):
        r = HydroBearEngine._to_result(self.P, self._case(False))
        self.assertIs(r.status, Status.OK)
        self.assertTrue(r.kc_valid)


def _synthetic_dump(nt, nz, h, mu, a_pz, p_source, length):
    """Dump thd_fields_final.csv sintetico: h, mu uniformes, p = p0 + a_pz z (gradiente axial constante)."""
    lines = ["# iter=1", "# t_base_K=330.0", "# n_pads= 1 t_in_pad_K= 330.0",
             f"# eb p_source,h_out_ax,h_out_gr,h_in_gr,q_wall,residual_rel= {p_source!r} 0 0 0 0 0",
             "i,j,theta_rad,z_m,active,h_m,p_pa,theta_jfo,t_k,mu_pas,rho,wet,flux_e_m3s,flux_w_m3s,flux_n_m3s,flux_s_m3s,q_wall_wm2"]
    dz = length / nz
    for j in range(nz):
        for i in range(nt):
            z = (j + 0.5) * dz
            lines.append(",".join(str(x) for x in (i + 1, j + 1, 0.0, z, 1, h, 1e5 + a_pz * z, 1.0, 330.0, mu, 860.0, 1.0, 0, 0, 0, 0, 0)))
    return "\n".join(lines) + "\n"


class ThdVerificationOfflineTests(unittest.TestCase):
    """Rodada 6 / P0.9: verificacao de dissipacao a partir dos campos (sem executavel)."""

    CFG = FixedConfiguration(BearingGeometry(0.080, 0.0614, 0.1425e-3, 1, 360.0), Lubricant(iso_vg=32),
                             ModelOptions(thermal_model="thd", ntheta=16, nz=8))

    def _exact(self, h, mu, a, rpm=3000.0):
        r, length = 0.040, 0.0614
        u = rpm * 2 * math.pi / 60 * r
        return (mu * u * u / h + h ** 3 * a * a / (12 * mu)) * 2 * math.pi * r * length

    def test_dissipation_recomputed_from_fields_matches_analytic(self):
        from hydrobear_engine import _dissipation_check
        h, mu, a = 60e-6, 0.012, 2.0e7
        p = self._exact(h, mu, a)
        d = _dissipation_check(_synthetic_dump(16, 8, h, mu, a, p, 0.0614), self.CFG, 3000.0)
        self.assertTrue(d["evaluated"])
        self.assertLess(abs(d["rel_diff"]), 1e-12)

    def test_inconsistently_scaled_source_is_flagged(self):
        # a classe do defeito corrigido em a5cb497: fonte multiplicada por 313,15/T_inlet
        from hydrobear_engine import _dissipation_check
        h, mu, a = 60e-6, 0.012, 0.0
        p = self._exact(h, mu, a) * 313.15 / 325.15
        d = _dissipation_check(_synthetic_dump(16, 8, h, mu, a, p, 0.0614), self.CFG, 3000.0)
        self.assertAlmostEqual(d["rel_diff"], 313.15 / 325.15 - 1.0, places=12)
        self.assertGreater(abs(d["rel_diff"]), ThdVerificationTolerances().dissipation_rel)

    def test_missing_or_truncated_dump_is_not_evaluated(self):
        from hydrobear_engine import _dissipation_check
        self.assertFalse(_dissipation_check(None, self.CFG, 3000.0)["evaluated"])
        text = _synthetic_dump(16, 8, 60e-6, 0.012, 0.0, 1.0, 0.0614)
        self.assertFalse(_dissipation_check(text[: len(text) // 2], self.CFG, 3000.0)["evaluated"])


class ThdVerificationLiveTests(unittest.TestCase):
    """Rodada 6 / P0.9: verify_thd com o executavel (tres execucoes, malha 72x18 alinhada)."""

    @classmethod
    def setUpClass(cls):
        cls.engine = HydroBearEngine(EXE, sha256_file(EXE), timeout_s=600, threads=2)

    def test_thd_point_is_verified_and_isothermal_not_applicable(self):
        cfg = FixedConfiguration(BearingGeometry(0.080, 0.0614, 0.1425e-3, 2, 130.0), Lubricant(iso_vg=32),
                                 ModelOptions(cavitation_model="jfo", thermal_model="thd", lubrication_model=2, ntheta=72, nz=18),
                                 inlet_temperature_c=52.0, ambient_temperature_c=52.0)
        v = self.engine.verify_thd(cfg, OperatingConditions(3000.0, 4000.0))
        self.assertIs(v.status, ThdVerificationStatus.THD_CONVERGED_VERIFIED, v.message)
        self.assertEqual(len(v.starts), 2)
        self.assertLess(abs(v.dissipation_check["rel_diff"]), 1e-6)
        self.assertLess(v.spread["d_eps"], 1e-5)
        json.dumps(v.to_json_dict(), allow_nan=False)
        v = self.engine.verify_thd(config(), OperatingConditions(1527.887, 1500.0))
        self.assertIs(v.status, ThdVerificationStatus.NOT_APPLICABLE)


class EngineTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.engine = HydroBearEngine(EXE, sha256_file(EXE), timeout_s=120)

    def test_attestation_mismatch_is_refused(self):
        with self.assertRaises(EngineError) as cm:
            HydroBearEngine(EXE, "0" * 64)
        self.assertEqual(cm.exception.status, Status.ENGINE_ERROR)

    def test_select_is_unavailable(self):
        with self.assertRaises(EngineError) as cm:
            self.engine.select()
        self.assertEqual(cm.exception.status, Status.UNAVAILABLE)

    def test_capabilities_block_operational_export(self):
        cap = self.engine.capabilities()
        self.assertFalse(cap.selection)
        self.assertFalse(cap.operational_export)
        self.assertTrue(cap.kc)

    def test_invalid_inputs_are_rejected_before_execution(self):
        bad = [
            (FixedConfiguration(BearingGeometry(0.1, 0.05, 0.0, 1, 360.0), Lubricant(prescribed_viscosity_pa_s=0.02), config().options), OperatingConditions(1500, 1500)),
            (FixedConfiguration(BearingGeometry(0.1, float("nan"), 1.8e-4, 1, 360.0), Lubricant(prescribed_viscosity_pa_s=0.02), config().options), OperatingConditions(1500, 1500)),
            (FixedConfiguration(BearingGeometry(0.1, 0.05, 1.8e-4, 2, 200.0), Lubricant(prescribed_viscosity_pa_s=0.02), config().options), OperatingConditions(1500, 1500)),
            (config(), OperatingConditions(float("inf"), 1500)),
            (config(), OperatingConditions(1500, -5.0)),
            (config(ntheta=100000), OperatingConditions(1500, 1500)),
            (FixedConfiguration(BearingGeometry(0.1, 0.05, 1.8e-4, 1, 360.0), Lubricant(), config().options), OperatingConditions(1500, 1500)),
        ]
        for cfg, cond in bad:
            with self.assertRaises(EngineError) as cm:
                self.engine.calculate(cfg, cond)
            self.assertEqual(cm.exception.status, Status.INPUT_INVALID)

    def test_zero_speed_is_out_of_domain(self):
        with self.assertRaises(EngineError) as cm:
            self.engine.calculate(config(), OperatingConditions(0.0, 1500))
        self.assertEqual(cm.exception.status, Status.OUT_OF_DOMAIN)

    def test_point_result_is_finite_si_and_physically_consistent(self):
        r = self.engine.calculate(config(), OperatingConditions(1527.887, 1500.0))
        self.assertEqual(r.status, Status.OK)
        self.assertTrue(r.kc_valid)
        text = json.dumps(r.to_json_dict(), allow_nan=False)      # nenhum NaN/Infinity
        self.assertNotIn("NaN", text)
        k, c = r.k_n_per_m, r.c_ns_per_m
        # carga externa em -y, giro x->y: munhao desce e desloca-se para +x
        self.assertGreater(r.position_m[0], 0.0)
        self.assertLess(r.position_m[1], 0.0)
        self.assertTrue(0.0 < r.attitude_angle_deg < 90.0)
        self.assertGreater(k[0][0], 0.0)
        self.assertGreater(k[1][1], 0.0)
        # amortecimento: parte simetrica positiva definida (dissipacao)
        self.assertGreater(c[0][0], 0.0)
        self.assertGreater(c[0][0] * c[1][1] - 0.25 * (c[0][1] + c[1][0]) ** 2, 0.0)
        # h_min = c (1 - eps)
        self.assertAlmostEqual(r.h_min_m, 90e-6 * (1 - r.eccentricity_ratio), delta=2e-6)
        self.assertLess(r.force_residual_rel, 1e-5)

    def test_load_frame_is_a_passive_transform(self):
        r = self.engine.calculate(config(), OperatingConditions(1527.887, 1500.0))
        k, kl = r.k_n_per_m, r.k_load_frame_n_per_m
        tr = lambda m: m[0][0] + m[1][1]
        det = lambda m: m[0][0] * m[1][1] - m[0][1] * m[1][0]
        self.assertAlmostEqual(tr(k), tr(kl), delta=1e-9 * abs(tr(k)))
        self.assertAlmostEqual(det(k), det(kl), delta=1e-9 * abs(det(k)))
        self.assertAlmostEqual(kl[0][1], -k[0][1], delta=1e-9 * abs(k[0][1]))
        self.assertAlmostEqual(kl[1][0], -k[1][0], delta=1e-9 * abs(k[1][0]))
        kr, _ = to_rotordin2_axes(k, r.c_ns_per_m)
        self.assertAlmostEqual(tr(k), tr(kr), delta=1e-9 * abs(tr(k)))
        self.assertAlmostEqual(det(k), det(kr), delta=1e-9 * abs(det(k)))

    def test_load_direction_covariance(self):
        """Girar a carga externa de 90 graus gira posicao e matrizes (malha 360 graus)."""
        a = self.engine.calculate(config(), OperatingConditions(1527.887, 1500.0, load_angle_deg=270.0))
        b = self.engine.calculate(config(), OperatingConditions(1527.887, 1500.0, load_angle_deg=0.0))
        # R(+90): (x, y) -> (-y, x)
        self.assertAlmostEqual(b.position_m[0], -a.position_m[1], delta=2e-8)
        self.assertAlmostEqual(b.position_m[1], a.position_m[0], delta=2e-8)
        self.assertAlmostEqual(b.k_n_per_m[0][0], a.k_n_per_m[1][1], delta=2e-3 * abs(a.k_n_per_m[1][1]))
        self.assertAlmostEqual(b.k_load_frame_n_per_m[1][1], a.k_load_frame_n_per_m[1][1], delta=2e-3 * abs(a.k_load_frame_n_per_m[1][1]))

    def test_sweep_keeps_configuration_and_exports_table(self):
        conds = [OperatingConditions(n, 1500.0) for n in (1000.0, 2000.0, 3000.0)]
        sw = self.engine.sweep(config(), conds)
        self.assertEqual(len(sw.points), 3)
        self.assertEqual(sw.qualification, "DIAGNOSTIC_ONLY")
        tv = validate_table(sw.points, analysis_range_rpm=(1000.0, 3000.0))
        self.assertTrue(tv["ok"], tv)
        self.assertFalse(validate_table(sw.points, analysis_range_rpm=(500.0, 3000.0))["ok"])   # extrapolacao
        text = rotordin2_table_text("HB TEST", sw)
        lines = text.strip().splitlines()
        self.assertEqual(lines[0], "TABLE:HB TEST")
        self.assertEqual(int(lines[1]), 3)
        row = [float(x) for x in lines[2].split()]
        k, c = to_rotordin2_axes(sw.points[0].k_n_per_m, sw.points[0].c_ns_per_m)
        self.assertAlmostEqual(row[1], k[0][0], delta=1e-8 * abs(k[0][0]))       # round-trip 1e-9 relativo
        self.assertAlmostEqual(row[2], k[0][1], delta=1e-8 * abs(k[0][1]) + 1e-3)
        try:  # leitor nativo da biblioteca RotorDin2/SBCalc, se disponivel
            sys.path.insert(0, r"C:\Users\leonardoab\Documents\rotordin_frontend\artifacts\sbcalc-020\library\src")
            from sbcalc.adapters.rotordin2.formats import validate_table_text
            imported = validate_table_text(text)
            self.assertEqual(len(imported.rows), 3)
            self.assertAlmostEqual(imported.rows[0].stiffness_n_m[1][1], k[1][1], delta=1e-8 * abs(k[1][1]))
        except ImportError:
            pass

    def test_table_refuses_gaps(self):
        ok = self.engine.calculate(config(), OperatingConditions(1500.0, 1500.0))
        gap = OperatingResult(status=Status.KC_INVALID, speed_rpm=2000.0, radial_load_n=1500.0)
        from hydrobear_engine import SweepResult
        sw = SweepResult("x", {}, (ok, gap))
        with self.assertRaises(EngineError) as cm:
            rotordin2_table_text("HB", sw)
        self.assertEqual(cm.exception.status, Status.KC_INVALID)
        self.assertFalse(validate_table(sw.points)["ok"])

    def test_timeout_kills_process_and_cleans_up(self):
        before = set(Path(tempfile.gettempdir()).glob("hydrobear_*"))
        eng = HydroBearEngine(EXE, sha256_file(EXE), timeout_s=0.2)
        t0 = time.perf_counter()
        with self.assertRaises(EngineError) as cm:
            eng.sweep(config(ntheta=384, nz=96, tol_reynolds=1e-13), [OperatingConditions(n, 25000.0) for n in (800.0, 900.0, 1000.0, 1100.0)])
        self.assertEqual(cm.exception.status, Status.TIMEOUT)
        self.assertLess(time.perf_counter() - t0, 15.0)
        self.assertEqual(set(Path(tempfile.gettempdir()).glob("hydrobear_*")) - before, set())

    def test_cancellation(self):
        calls = {"n": 0}

        def cancel():
            calls["n"] += 1
            return calls["n"] > 2
        with self.assertRaises(EngineError) as cm:
            self.engine.sweep(config(ntheta=384, nz=96, tol_reynolds=1e-13), [OperatingConditions(900.0, 25000.0)], check_cancelled=cancel)
        self.assertEqual(cm.exception.status, Status.CANCELLED)


if __name__ == "__main__":
    unittest.main(verbosity=2)
