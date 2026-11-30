"""Testes da ponte HydroBear -> `sbcalc.domain` / `BearingCalculationEngine`.

Usa as fixtures SINTETICAS de catalogo da biblioteca existente (sem BUCHA/Oracle).
Executar: python -m unittest -v integration.test_domain_bridge
"""
from __future__ import annotations

import inspect
import json
import os
import sys
import unittest
from dataclasses import asdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LIB = Path(os.environ.get("SBCALC_LIBRARY_SRC", r"C:\Users\leonardoab\Documents\rotordin_frontend\artifacts\sbcalc-020\library\src"))
sys.path.insert(0, str(ROOT / "integration"))
sys.path.insert(0, str(LIB))

try:
    from sbcalc.domain import OperatingConditions, SelectionRequest, SweepRequest
    from sbcalc.domain.inputs import ComputationStatus, ObservationEnd, Origin
    from sbcalc.exceptions import ProvenanceBlockedError
    from sbcalc.qualification.availability import KCAvailability
    from sbcalc.services.bearings import capabilities, create_synthetic_service
    from sbcalc.services.engines import BearingCalculationEngine, EngineType
    HAVE_LIB = True
except ImportError:  # pragma: no cover
    HAVE_LIB = False

import hydrobear_engine as hbe  # noqa: E402

EXE = Path(os.environ.get("HYDROBEAR_EXE", ROOT / "build" / "release-safe" / "bin" /
                          ("hydrobear.exe" if os.name == "nt" else "hydrobear.x")))


@unittest.skipUnless(HAVE_LIB, "biblioteca sbcalc indisponivel")
class BridgeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from hydrobear_domain_bridge import ActiveGeometry, HydroBearDomainEngine
        cls.bridge_mod = sys.modules["hydrobear_domain_bridge"]
        raw = hbe.HydroBearEngine(EXE, hbe.sha256_file(EXE), timeout_s=300)
        cls.engine = HydroBearDomainEngine(
            raw, active_geometry=lambda bearing: ActiveGeometry(2, 150.0), observation_end=ObservationEnd.DRIVE_END,
            options=hbe.ModelOptions(cavitation_model="jfo", thermal_model="isothermal", isothermal_temperature_c=60.0,
                                     ntheta=72, nz=18, tol_reynolds=1e-9))
        service = create_synthetic_service()
        key = capabilities().synthetic_keys[0]
        cls.config = service.select_bearing(SelectionRequest(key, 1500.0, 5000.0, 40.0)).alternatives[0]

    def test_protocol_surface(self):
        proto = {n for n, _ in inspect.getmembers(BearingCalculationEngine) if not n.startswith("_")}
        for name in ("identity", "catalog_version", "capabilities", "select", "calculate", "sweep"):
            self.assertIn(name, proto)
            self.assertTrue(hasattr(self.engine, name))
        for name in ("select", "calculate", "sweep"):
            want = list(inspect.signature(getattr(BearingCalculationEngine, name)).parameters)[1:]
            got = list(inspect.signature(getattr(self.engine, name)).parameters)
            self.assertEqual(want, got)
        ident = self.engine.identity
        self.assertEqual(ident.engine_type, EngineType.PHYSICAL)
        self.assertEqual(ident.provenance_status, "DIAGNOSTIC_ONLY")
        cap = self.engine.capabilities()
        self.assertFalse(cap.selection)
        self.assertFalse(cap.operational_export)
        self.assertIsNone(self.engine.catalog_version)

    def test_select_is_blocked(self):
        with self.assertRaises(ProvenanceBlockedError):
            self.engine.select(self.config.selection)

    def test_point_uses_existing_types_and_stays_diagnostic(self):
        r = self.engine.calculate(self.config, OperatingConditions(1500.0, 5000.0, 40.0))
        self.assertIs(r.configuration, self.config)
        self.assertEqual(r.status, ComputationStatus.CONVERGED)
        self.assertEqual(r.origin, getattr(Origin, "INDEPENDENT_ENGINE", Origin.PORT_CALCULATED))   # rodada 3: origem propria
        q = r.quantities
        self.assertIsNotNone(q.k_local_n_per_m)
        self.assertGreater(q.k_local_n_per_m[1][1], 0.0)
        self.assertTrue(0.0 < q.eccentricity_ratio < 1.0)
        self.assertGreater(q.sy_mm, 0.0)
        self.assertEqual(r.frame.axes, ("x", "y"))
        # disponibilidade: numericamente disponivel, mas NAO qualificada (sem evidencia)
        self.assertTrue(r.availability.raw_available)
        self.assertFalse(r.availability.qualified_available)
        self.assertEqual(r.availability.status, KCAvailability.KC_AVAILABILITY_UNCERTAIN)
        self.assertTrue(any("NOT" in w.upper() or "UNVERIFIED" in w.upper() for w in r.warnings))
        json.dumps(asdict(q), allow_nan=False)

    def test_zero_speed_is_out_of_domain_without_values(self):
        r = self.engine.calculate(self.config, OperatingConditions(0.0, 5000.0, 40.0))
        self.assertEqual(r.status, ComputationStatus.OUT_OF_DOMAIN)
        self.assertEqual(r.origin, Origin.UNAVAILABLE)
        self.assertIsNone(r.quantities.k_local_n_per_m)
        self.assertFalse(r.availability.raw_available)

    def test_sweep_keeps_fixed_configuration(self):
        req = SweepRequest(tuple(OperatingConditions(n, 5000.0, 40.0) for n in (900.0, 1500.0, 2400.0)))
        sw = self.engine.sweep(self.config, req)
        self.assertEqual(len(sw.points), 3)
        self.assertTrue(all(p.configuration is self.config for p in sw.points))
        eps = [p.quantities.eccentricity_ratio for p in sw.points]
        self.assertTrue(eps[0] > eps[1] > eps[2])          # mesma carga, rotacao crescente
        self.assertTrue(all(not p.availability.qualified_available for p in sw.points))

    def test_bearing_card_f10_roundtrip(self):
        """Cartao BEARING (dez campos F10.0) escrito pelo adaptador e lido pelo leitor existente."""
        from sbcalc.adapters.rotordin2.formats import validate_bearing_row
        k = ((6930303.04, -42675636.3), (43707323.5, 3529884.88))
        c = ((91091.594, 7361.7447), (7344.80654, 92340.603))
        card = hbe.rotordin2_bearing_card(0.6, k, c)
        self.assertEqual(len(card), 100)
        imp = validate_bearing_row(card)
        for got, want in ((imp.stiffness_n_m, k), (imp.damping_ns_m, c)):
            for i in range(2):
                for j in range(2):
                    self.assertLessEqual(abs(got[i][j] - want[i][j]), 5e-5 * abs(want[i][j]))
        self.assertEqual(imp.position_m, 0.6)
        for bad in (float("nan"), float("inf")):
            with self.assertRaises(hbe.EngineError):
                hbe.f10_field(bad)
        for x in (1e300, -1e300, 1e-300, 0.0, -0.5, 123456789.0, -123456789.0, 1e-9):
            t = hbe.f10_field(x)
            self.assertEqual(len(t), 10)
            # formatador central (D-31): contrato F10.0 (zero casas implicitas); a leitura Fortran real e testada na biblioteca
            self.assertLessEqual(abs(float(t) - x), 5e-5 * abs(x))

    def test_cancellation_propagates_host_exception(self):
        class Cancelled(Exception):
            pass

        calls = {"n": 0}

        def cancel():
            calls["n"] += 1
            if calls["n"] > 1:
                raise Cancelled()
        from hydrobear_domain_bridge import ActiveGeometry, HydroBearDomainEngine
        slow = HydroBearDomainEngine(hbe.HydroBearEngine(EXE, hbe.sha256_file(EXE), timeout_s=300),
                                     active_geometry=lambda b: ActiveGeometry(2, 150.0), observation_end=ObservationEnd.DRIVE_END,
                                     options=hbe.ModelOptions(cavitation_model="jfo", thermal_model="isothermal",
                                                              isothermal_temperature_c=60.0, ntheta=384, nz=96, tol_reynolds=1e-13))
        with self.assertRaises(Cancelled):
            slow.calculate(self.config, OperatingConditions(1500.0, 5000.0, 40.0), check_cancelled=cancel)


if __name__ == "__main__":
    unittest.main(verbosity=2)
