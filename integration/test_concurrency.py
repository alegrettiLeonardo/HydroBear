"""P2.4 - Concorrencia e isolamento do HydroBear como subprocesso.

Executa N calculos simultaneos (threads do hospedeiro, um subprocesso por chamada,
diretorio temporario proprio) e compara cada resultado, bit a bit, com a execucao
serial do mesmo ponto.  Verifica tambem que nao restam diretorios temporarios nem
arquivos no diretorio de trabalho do chamador (estado compartilhado, warm start).

Executar: python -m unittest -v integration.test_concurrency
"""
from __future__ import annotations

import os
import sys
import tempfile
import time
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "integration"))
import hydrobear_engine as hbe  # noqa: E402

EXE = Path(os.environ.get("HYDROBEAR_EXE", ROOT / "build" / "release-safe" / "bin" /
                          ("hydrobear.exe" if os.name == "nt" else "hydrobear.x")))
N_WORKERS = 8


def config(cav: str) -> hbe.FixedConfiguration:
    return hbe.FixedConfiguration(
        geometry=hbe.BearingGeometry(0.100, 0.080, 160e-6, 2, 160.0, identity="GENERIC_D100_B80_CD160_2x160"),
        lubricant=hbe.Lubricant(prescribed_viscosity_pa_s=0.015),
        options=hbe.ModelOptions(cavitation_model=cav, thermal_model="isothermal", isothermal_temperature_c=50.0,
                                 piezoviscous=False, ntheta=72, nz=18, tol_reynolds=1e-10))


def key(r: hbe.OperatingResult):
    return (r.status, r.eccentricity_ratio, r.attitude_angle_deg, r.h_min_m, r.k_n_per_m, r.c_ns_per_m, r.kc_valid)


class ConcurrencyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.engine = hbe.HydroBearEngine(EXE, hbe.sha256_file(EXE), timeout_s=600)
        cls.jobs = [(cav, rpm, load) for cav in ("jfo", "reynolds") for rpm, load in
                    ((1200.0, 3000.0), (1800.0, 8000.0), (3000.0, 8000.0), (3000.0, 20000.0), (3600.0, 12000.0), (4500.0, 5000.0))]

    def run_job(self, job):
        cav, rpm, load = job
        return self.engine.calculate(config(cav), hbe.OperatingConditions(rpm, load))

    def test_concurrent_results_equal_serial_bitwise(self):
        tmp_root = Path(tempfile.gettempdir())
        before = {p.name for p in tmp_root.glob("hydrobear_*")}
        cwd_before = set(os.listdir("."))
        t0 = time.perf_counter()
        serial = [self.run_job(j) for j in self.jobs]
        t_serial = time.perf_counter() - t0
        t0 = time.perf_counter()
        with ThreadPoolExecutor(max_workers=N_WORKERS) as ex:
            conc = list(ex.map(self.run_job, self.jobs))
        t_conc = time.perf_counter() - t0
        # duas rodadas concorrentes adicionais (ordem de conclusao diferente)
        with ThreadPoolExecutor(max_workers=N_WORKERS) as ex:
            conc2 = list(ex.map(self.run_job, list(reversed(self.jobs))))[::-1]
        for j, a, b, c in zip(self.jobs, serial, conc, conc2):
            self.assertTrue(a.kc_valid, j)
            self.assertEqual(key(a), key(b), j)
            self.assertEqual(key(a), key(c), j)
        self.assertEqual({p.name for p in tmp_root.glob("hydrobear_*")}, before)   # diretorios temporarios removidos
        self.assertEqual(set(os.listdir(".")), cwd_before)                          # nada gravado no cwd do chamador
        print(f"\n[concurrency] jobs={len(self.jobs)} workers={N_WORKERS} serial={t_serial:.2f}s concurrent={t_conc:.2f}s "
              f"speedup={t_serial / t_conc:.2f}")

    def test_failure_of_one_job_does_not_affect_others(self):
        bad = hbe.FixedConfiguration(
            geometry=hbe.BearingGeometry(0.100, 0.080, 160e-6, 2, 160.0, identity="X"),
            lubricant=hbe.Lubricant(prescribed_viscosity_pa_s=0.015),
            options=hbe.ModelOptions(cavitation_model="jfo", thermal_model="isothermal", isothermal_temperature_c=50.0,
                                     piezoviscous=False, ntheta=384, nz=96, tol_reynolds=1e-13))
        slow = hbe.HydroBearEngine(EXE, hbe.sha256_file(EXE), timeout_s=1.0)

        def timed_out():
            try:
                slow.calculate(bad, hbe.OperatingConditions(3000.0, 8000.0))
            except hbe.EngineError as exc:
                return exc.status
            return None
        ref = self.run_job(self.jobs[1])
        with ThreadPoolExecutor(max_workers=4) as ex:
            f_bad = ex.submit(timed_out)
            f_ok = [ex.submit(self.run_job, self.jobs[1]) for _ in range(3)]
            self.assertEqual(f_bad.result(), hbe.Status.TIMEOUT)
            for f in f_ok:
                self.assertEqual(key(f.result()), key(ref))


if __name__ == "__main__":
    unittest.main(verbosity=2)
