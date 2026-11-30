"""P2.1 / P2.2 - HydroBear registrado no `ReferenceService` existente (modo diagnostico local).

Fluxo testado: carga util da API -> ReferenceService.select/calculate/sweep -> DiagnosticCatalogEngine ->
HydroBearDomainEngine -> executavel Fortran -> JSON de resposta.  Catalogo SINTETICO (sem BUCHA/Oracle).
"""
from __future__ import annotations

import json
import os
import sys
import unittest
from pathlib import Path
from types import SimpleNamespace as NS

ROOT = Path(__file__).resolve().parents[1]
LIB = Path(os.environ.get("SBCALC_LIBRARY_SRC", r"C:\Users\leonardoab\Documents\rotordin_frontend\artifacts\sbcalc-020\library\src"))
sys.path.insert(0, str(ROOT / "integration"))
sys.path.insert(0, str(LIB))

import hydrobear_engine as hbe  # noqa: E402
from sbcalc import capabilities  # noqa: E402
from sbcalc.domain.inputs import ObservationEnd, Origin  # noqa: E402
from sbcalc.exceptions import ProvenanceBlockedError  # noqa: E402

import hydrobear_domain_bridge as bridge  # noqa: E402

EXE = Path(os.environ.get("HYDROBEAR_EXE", ROOT / "build" / "release-safe" / "bin" / ("hydrobear.exe" if os.name == "nt" else "hydrobear.x")))
OPTS = hbe.ModelOptions(cavitation_model="jfo", thermal_model="isothermal", isothermal_temperature_c=60.0, ntheta=72, nz=18, tol_reynolds=1e-10)


def env(**over):
    e = {"SBCALC_ENABLED": "true", "SBCALC_DIAGNOSTIC_ENABLED": "true", "HYDROBEAR_DIAGNOSTIC_ENABLED": "true",
         "HYDROBEAR_EXE": str(EXE), "HYDROBEAR_SHA256": hbe.sha256_file(EXE)}
    e.update(over)
    return {k: v for k, v in e.items() if v is not None}


def make(e):
    return bridge.create_diagnostic_reference_service(e, active_geometry=lambda b: bridge.ActiveGeometry(2, 160.0),
                                                      observation_end=ObservationEnd.DRIVE_END, options=OPTS)


class DiagnosticServiceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.service = make(env())
        key = capabilities().synthetic_keys[0]
        cls.design = NS(bearing=NS(ltyp=key.ltyp, lgr=key.lgr, nominal_diameter_mm=key.nominal_diameter_mm), design_speed_rpm=1500.0,
                        radial_load_n=5000.0, ambient_temperature_c=40.0)
        sel = cls.service.select(NS(design=cls.design), lambda: None)
        cls.config_id = sel["alternatives"][0]["configuration_id"]

    def test_disabled_by_default_and_per_flag(self):
        self.assertIsNone(make({}))
        for name in ("SBCALC_ENABLED", "SBCALC_DIAGNOSTIC_ENABLED", "HYDROBEAR_DIAGNOSTIC_ENABLED"):
            self.assertIsNone(make(env(**{name: "false"})))
            self.assertIsNone(make(env(**{name: None})))

    def test_operational_flag_and_wrong_binary_are_refused(self):
        with self.assertRaises(ProvenanceBlockedError):
            make(env(SBCALC_OPERATIONAL_ENABLED="true"))
        with self.assertRaises(hbe.EngineError):
            make(env(HYDROBEAR_SHA256="0" * 64))
        self.assertFalse(self.service.describe()["operational_enabled"])

    def test_point_through_the_service(self):
        out = self.service.calculate(NS(design=self.design, configuration_id=self.config_id,
                                        conditions=NS(speed_rpm=1500.0, radial_load_n=5000.0, ambient_temperature_c=40.0)), lambda: None)
        p = out["point"]
        self.assertEqual(p["status"], "CONVERGED")
        self.assertEqual(p["origin"], getattr(Origin, "INDEPENDENT_ENGINE", Origin.PORT_CALCULATED).value)
        self.assertNotIn(p["origin"], ("SYNTHETIC", "ORIGINAL_PRINTED"))
        self.assertFalse(p["availability"]["qualified_available"])
        self.assertTrue(any("diagnostic only" in w for w in p["warnings"]))
        self.assertGreater(p["quantities"]["k_local_n_per_m"][1][1], 0.0)
        json.dumps(out, allow_nan=False)                      # nenhum NaN/Infinity na resposta

    def test_sweep_through_the_service_and_zero_speed_is_not_published_as_zero(self):
        cond = [NS(speed_rpm=n, radial_load_n=5000.0, ambient_temperature_c=40.0) for n in (0.0, 900.0, 1500.0, 2400.0)]
        out = self.service.sweep(NS(design=self.design, configuration_id=self.config_id, conditions=cond), lambda: None)
        pts = out["points"]
        self.assertEqual(pts[0]["status"], "OUT_OF_DOMAIN")
        self.assertIsNone(pts[0]["quantities"]["k_local_n_per_m"])
        self.assertEqual([p["status"] for p in pts[1:]], ["CONVERGED"] * 3)
        json.dumps(out, allow_nan=False)

    def test_changed_configuration_is_rejected(self):
        from sbcalc.adapters.http.service import ReferenceError
        with self.assertRaises(ReferenceError):
            self.service.calculate(NS(design=self.design, configuration_id="0" * 64,
                                      conditions=NS(speed_rpm=1500.0, radial_load_n=5000.0, ambient_temperature_c=40.0)), lambda: None)

    def test_provenance_is_complete_and_not_consumer_settable(self):
        prov = self.service.engine.provenance()
        for k in ("schema_version", "engine_id", "engine_version", "origin", "binary_sha256", "model_id", "cavitation_model", "thermal_model",
                  "geometry_provenance", "frame", "qualification_state", "catalog_provider"):
            self.assertIn(k, prov)
        self.assertEqual(prov["qualification_state"], "DIAGNOSTIC_ONLY")
        self.assertFalse(prov["operational_transfer_allowed"])
        self.assertEqual(prov["binary_sha256"], hbe.sha256_file(EXE))
        self.assertEqual(prov["catalog_provider"], "SyntheticEngine")


if __name__ == "__main__":
    unittest.main(verbosity=2)
