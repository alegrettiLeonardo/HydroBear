#!/usr/bin/env python3
"""P0.4 - Testes negativos de entrada (folga, geometria, operacao, nao finitos).

Para cada caso invalido, o executavel deve terminar com erro CONTROLADO
(codigo de saida 2 e mensagem 'INPUT_INVALID'), sem SIGFPE/SIGSEGV/timeout e
sem publicar resultados.  Uso:

  python tools/qualification/negative_inputs.py --build debug --out qualification/runs/negative/debug.json
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hb  # noqa: E402

BASE = """&BEARING
  catalog_code = 'NONE'
  diameter_mm = 80.0
  length_mm = 61.4
  clearance_diam_mm = 0.142
  pad_arc_deg = 130.0
  n_pads = 2
  ex_um = 10.0
  ey_um = -30.0
  misalign_x = 0.0
  misalign_y = 0.0
/
&MESH_INPUT
  ntheta = 48
  nz = 12
/
&OPERATING
  n_cases = 1
  speed_rpm_vec = 1000.0
  load_x_vec = 0.0
  load_y_vec = 2000.0
  p_inlet = 101325.0
  p_outlet = 101325.0
  t_inlet_c = 40.0
  t_amb_c = 40.0
  supply_flow = 0.0
/
&OIL_INPUT
  oil_name = 'ISO_VG32'
  mu_ref = 0.01692
  rho_ref = 872.0
  cp_ref = 2000.0
  k_ref = 0.13
  t_ref_c = 40.0
  beta_mu = 0.025
  beta_rho = 7.0e-4
  mu_min = 1.0e-4
  rho_min = 600.0
/
&SOLID_THERMAL
  shell_thickness_mm = 20.0
  shell_conductivity = 46.0
  h_ext = 25.0
  wall_relax = 0.5
  use_external_convection = .true.
/
&SOLVER
  max_iter_reynolds = 2000
  max_iter_energy = 200
  max_outer_thd = 30
  tol_reynolds = 1.0e-7
  tol_energy = 1.0e-5
  tol_outer_thd = 1.0e-4
  omega_sor = 1.4
  verbose = .false.
  sor_log_screen = .false.
  lubrication_model = 1
  cavitation_model = 'jfo'
  enforce_cavitation = .true.
  thermal_model = 'isothermal'
  isothermal_temp_c = 52.0
  include_thermal_expansion = .false.
/
&OUTPUT
  report_file = 'out/report.out'
  report_format = 'standard_bearing'
/
"""


class Raw(str):
    """Valor de namelist escrito literalmente (ex.: NaN, Infinity)."""


CASES = [
    ("clearance_zero", {"BEARING.clearance_diam_mm": 0.0}),
    ("clearance_negative", {"BEARING.clearance_diam_mm": -0.1}),
    ("clearance_nan", {"BEARING.clearance_diam_mm": Raw("NaN")}),
    ("clearance_inf", {"BEARING.clearance_diam_mm": Raw("Infinity")}),
    ("clearance_ge_diameter", {"BEARING.clearance_diam_mm": 90.0}),
    ("diameter_zero", {"BEARING.diameter_mm": 0.0}),
    ("diameter_negative", {"BEARING.diameter_mm": -80.0}),
    ("diameter_nan", {"BEARING.diameter_mm": Raw("NaN")}),
    ("length_zero", {"BEARING.length_mm": 0.0}),
    ("length_negative", {"BEARING.length_mm": -10.0}),
    ("length_inf", {"BEARING.length_mm": Raw("Infinity")}),
    ("seed_ecc_outside_clearance", {"BEARING.ex_um": 500.0, "BEARING.ey_um": 0.0}),
    ("seed_ecc_nan", {"BEARING.ex_um": Raw("NaN")}),
    ("pad_arc_zero", {"BEARING.pad_arc_deg": 0.0}),
    ("pad_arc_exceeds", {"BEARING.pad_arc_deg": 200.0}),
    ("n_pads_zero", {"BEARING.n_pads": Raw("0")}),
    ("speed_zero", {"OPERATING.speed_rpm_vec": Raw("0.0")}),
    ("speed_nan", {"OPERATING.speed_rpm_vec": Raw("NaN")}),
    ("speed_inf", {"OPERATING.speed_rpm_vec": Raw("Infinity")}),
    ("load_zero", {"OPERATING.load_y_vec": Raw("0.0")}),
    ("load_nan", {"OPERATING.load_y_vec": Raw("NaN")}),
    ("load_inf", {"OPERATING.load_y_vec": Raw("Infinity")}),
    ("viscosity_zero", {"OIL_INPUT.mu_ref": 0.0}),
    ("viscosity_negative", {"OIL_INPUT.mu_ref": -0.01}),
    ("viscosity_nan", {"OIL_INPUT.mu_ref": Raw("NaN")}),
    ("density_zero", {"OIL_INPUT.rho_ref": 0.0}),
    ("temperature_below_absolute_zero", {"SOLVER.isothermal_temp_c": -300.0}),
    ("temperature_nan", {"OPERATING.t_inlet_c": Raw("NaN")}),
    ("pressure_negative_absolute", {"OPERATING.p_outlet": -1.0e5}),
    ("mesh_too_small", {"MESH_INPUT.ntheta": Raw("2")}),
    ("tolerance_zero", {"SOLVER.tol_reynolds": 0.0}),
    ("tolerance_nan", {"SOLVER.tol_reynolds": Raw("NaN")}),
    ("n_cases_zero", {"OPERATING.n_cases": Raw("0")}),
]


def apply(text: str, overrides: dict) -> str:
    conv = {}
    for k, v in overrides.items():
        conv[k] = v
    out = text
    for dotted, value in conv.items():
        if isinstance(value, Raw):
            # escreve literal sem aspas
            import re
            group, key = dotted.split(".", 1)
            pat = re.compile(rf"^(\s*){re.escape(key)}\s*=.*?$", re.M)
            m = re.search(rf"&{group}\b.*?^\s*/\s*$", out, re.S | re.M)
            body = m.group(0)
            if pat.search(body):
                body2 = pat.sub(lambda mm: f"{mm.group(1)}{key} = {value}", body, count=1)
            else:
                body2 = body[: body.rfind("/")] + f"  {key} = {value}\n/"
            out = out[: m.start()] + body2 + out[m.end():]
        else:
            out = hb.set_nml_values(out, {dotted: value})
    return out


def classify(res: dict) -> str:
    rc = res["returncode"]
    log = res["log_tail"]
    if res["timed_out"]:
        return "TIMEOUT"
    if rc == 2 and "INPUT_INVALID" in log:
        return "CONTROLLED_ERROR"
    if "SIGFPE" in log or "Floating-point exception" in log or "erroneous arithmetic" in log:
        return "SIGFPE"
    if "SIGSEGV" in log or rc in (-11, 139, 3221225477 - (1 << 32), -1073741819):
        return "SIGSEGV"
    if rc == 0:
        published = any(s for s in res["sweep"])
        return "ACCEPTED_AND_PUBLISHED" if published else "ACCEPTED_NO_RESULT"
    if "ERROR STOP" in log or "error stop" in log.lower():
        return "UNCONTROLLED_ERROR_STOP"
    return f"OTHER_RC_{rc}"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", default=None)
    ap.add_argument("--exe", default=None)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    exe = Path(args.exe).resolve() if args.exe else hb.exe_path(args.build)
    rows = []
    ok_base = hb.run_case(exe, BASE, timeout=120)
    rows.append({"case": "valid_reference", "class": "VALID_OK" if ok_base["returncode"] == 0 and ok_base["sweep"] else "VALID_FAILED",
                 "returncode": ok_base["returncode"], "tail": ok_base["log_tail"][-300:]})
    for name, ov in CASES:
        res = hb.run_case(exe, apply(BASE, ov), timeout=120)
        cls = classify(res)
        tail = [ln for ln in res["log_tail"].splitlines() if ln.strip()][-6:]
        rows.append({"case": name, "class": cls, "returncode": res["returncode"], "wall_s": round(res["wall_s"], 2), "tail": tail})
        print(f"{name:34s} {cls:26s} rc={res['returncode']}")
    counts = {}
    for r in rows:
        counts[r["class"]] = counts.get(r["class"], 0) + 1
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({"build": args.build or str(args.exe), "counts": counts, "rows": rows}, indent=1, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(counts))
    bad = sum(v for k, v in counts.items() if k not in ("CONTROLLED_ERROR", "VALID_OK"))
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
