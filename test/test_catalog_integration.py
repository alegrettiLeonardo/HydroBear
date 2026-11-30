#!/usr/bin/env python3
"""Integration/regression checks for catalog-code handling in the solver."""

from __future__ import annotations

import argparse
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parents[1]
BASE_INPUT = ROOT / "input" / "EMNLB_9S-90.nml"


def run_solver(solver: Path, input_text: str, case_name: str) -> tuple[subprocess.CompletedProcess[str], Path]:
    work = Path(tempfile.mkdtemp(prefix=f"hydrobear_{case_name}_"))
    (work / "out").mkdir()
    input_path = work / "1.nml"
    input_path.write_text(input_text, encoding="utf-8")
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    completed = subprocess.run(
        [str(solver), str(input_path)],
        cwd=work,
        env=env,
        text=True,
        encoding="utf-8",
        errors="replace",
        capture_output=True,
        timeout=600,
        check=False,
    )
    return completed, work


def regression_input(code: str) -> str:
    text = BASE_INPUT.read_text(encoding="utf-8")
    replacements = {
        "catalog_code      = 'RENK_EMNLB_9S-90'": f"catalog_code      = '{code}'",
        "din_ref_speed_rpm = 600": "din_ref_speed_rpm = 3600",
        "design_speed_rpm = 600": "design_speed_rpm = 3600",
        "speed_rpm_vec    = 600.0": "speed_rpm_vec    = 3600.0",
        "load_y_vec       = 2450.0": "load_y_vec       = 7500.0",
    }
    for before, after in replacements.items():
        if before not in text:
            raise AssertionError(f"regression fixture no longer contains: {before}")
        text = text.replace(before, after)
    return text


def assert_unknown_code_fails(solver: Path) -> None:
    completed, _ = run_solver(solver, regression_input("RENK_MODELO_INEXISTENTE"), "unknown")
    output = completed.stdout + completed.stderr
    assert completed.returncode != 0, "unknown catalog code was accepted"
    assert "FATAL [CATALOG]" in output, output
    assert 'Original value   : "RENK_MODELO_INEXISTENTE"' in output, output
    assert 'Normalized value : "RENK_MODELO_INEXISTENTE"' in output, output
    assert "no catalog entry matched" in output, output
    assert "lubrication_model=1 (forced) requires supply_flow" not in output, output
    print("PASS: unknown code stops at catalog lookup without forced-lubrication fallback")


def numeric_tokens(text: str) -> list[float]:
    return [float(token.replace("D", "E").replace("d", "e")) for token in re.findall(
        r"(?<![A-Za-z_])[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+)?", text
    )]


def assert_numeric_equivalence(left: str, right: str, label: str) -> None:
    left_values = numeric_tokens(left)
    right_values = numeric_tokens(right)
    assert len(left_values) == len(right_values), f"{label}: numeric field count differs"
    for index, (a, b) in enumerate(zip(left_values, right_values)):
        if not math.isclose(a, b, rel_tol=1.0e-11, abs_tol=1.0e-12):
            raise AssertionError(f"{label}: numeric value {index} differs: {a} != {b}")


def assert_real_regression(solver: Path) -> None:
    upper, upper_dir = run_solver(solver, regression_input("RENK_EMNLB_9S-90"), "upper")
    mixed, mixed_dir = run_solver(solver, regression_input("  RENK_EMNLB_9s-90   "), "mixed")

    for label, completed in (("uppercase", upper), ("mixed-case", mixed)):
        output = completed.stdout + completed.stderr
        assert completed.returncode == 0, f"{label} regression failed:\n{output[-5000:]}"
        assert "matched=\"RENK_EMNLB_9S-90\"" in output, output
        assert "lubrication_model=2" in output, output
        assert "FATAL: lubrication_model=1" not in output, output
        assert "Thermal model = thd" in output, output

    upper_report = (upper_dir / "out" / "report_EMNLB_9S-90.out").read_text(encoding="utf-8", errors="replace")
    mixed_report = (mixed_dir / "out" / "report_EMNLB_9S-90.out").read_text(encoding="utf-8", errors="replace")
    assert_numeric_equivalence(upper_report, mixed_report, "main report")
    assert "EMNLB" in upper_report and "9S-90" in upper_report

    comparable_artifacts = (
        "thermal_diagnostics.csv",
        "traceability_audit.csv",
        "journal_center_locus.csv",
        "report_EMNLB_9S-90.out.dynamic_matrices.out",
        "hydroWEG_case_001.vtk",
    )
    for artifact in comparable_artifacts:
        upper_text = (upper_dir / "out" / artifact).read_text(encoding="utf-8", errors="replace")
        mixed_text = (mixed_dir / "out" / artifact).read_text(encoding="utf-8", errors="replace")
        assert_numeric_equivalence(upper_text, mixed_text, artifact)

    assert "CONVERGED" in upper.stdout.upper(), "uppercase THD case did not report convergence"
    assert "CONVERGED" in mixed.stdout.upper(), "mixed-case THD case did not report convergence"
    print("PASS: 1.nml regression at 3600 rpm / 7500 N reached THD and is numerically equivalent")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--solver", type=Path, required=True)
    parser.add_argument("--regression", action="store_true")
    args = parser.parse_args()
    solver = args.solver.resolve()
    assert solver.exists(), solver
    assert_unknown_code_fails(solver)
    if args.regression:
        assert_real_regression(solver)


if __name__ == "__main__":
    main()
