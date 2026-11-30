#!/usr/bin/env python3
"""Utilitarios da qualificacao HydroBear: execucao isolada e leitura de resultados.

Cada execucao ocorre em um diretorio temporario proprio (com subpasta out/),
porque o executavel grava arquivos relativos ao cwd e reutiliza
out/warm_start_eq.dat entre execucoes (estado oculto que quebraria a
reprodutibilidade das comparacoes).
"""
from __future__ import annotations

import csv
import json
import os
import re
import shutil
import subprocess
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
EXE_EXT = ".exe" if os.name == "nt" else ".x"

_NUM = r"[-+]?\d+\.?\d*(?:[EeDd][-+]?\d+)?"


def exe_path(build: str, name: str = "hydrobear") -> Path:
    return ROOT / "build" / build / "bin" / f"{name}{EXE_EXT}"


def set_nml_values(text: str, overrides: dict) -> str:
    """Substitui (ou acrescenta ao grupo indicado) chaves de namelist.

    overrides: {"GROUP.key": value}.  value str ja formatada, numero ou bool.
    """
    for dotted, value in overrides.items():
        group, key = dotted.split(".", 1)
        if isinstance(value, bool):
            sval = ".true." if value else ".false."
        elif isinstance(value, (list, tuple)):
            sval = ", ".join(repr(float(v)) for v in value)
        elif isinstance(value, str):
            sval = value if value.startswith("'") else f"'{value}'"
        else:
            sval = repr(value)
        gpat = re.compile(rf"(&{group}\b)(.*?)(^\s*/\s*$)", re.S | re.M | re.I)
        m = gpat.search(text)
        if not m:
            raise KeyError(f"grupo &{group} ausente")
        body = m.group(2)
        kpat = re.compile(rf"^(\s*){re.escape(key)}\s*=.*?$", re.M | re.I)
        if kpat.search(body):
            body = kpat.sub(lambda mm: f"{mm.group(1)}{key} = {sval}", body, count=1)
        else:
            body = body.rstrip("\n") + f"\n  {key} = {sval}\n"
        text = text[: m.start(2)] + body + text[m.end(2):]
    return text


def parse_sweep_table(report_text: str) -> list[dict]:
    """Le a tabela MULTI-CASE SWEEP SUMMARY (4 algarismos significativos)."""
    rows = []
    cols = ["rpm", "wx", "wy", "ex_mm", "ey_mm", "hmin_mm", "pmax_mpa", "tmean_c", "tmax_c",
            "kxx", "kxy", "kyx", "kyy", "cxx", "cxy", "cyx", "cyy"]
    for line in report_text.splitlines():
        if not line.startswith("|"):
            continue
        parts = [p.strip() for p in line.strip().strip("|").split("|")]
        if len(parts) < len(cols):
            continue
        try:
            vals = [float(p) for p in parts[: len(cols)]]
        except ValueError:
            continue
        rows.append(dict(zip(cols, vals)))
    return rows


def read_csv_rows(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with open(path, newline="", encoding="utf-8", errors="replace") as fh:
        return [dict((k.strip(), (v or "").strip()) for k, v in row.items() if k) for row in csv.DictReader(fh)]


def run_case(exe: Path, nml_text: str, *, keep: Path | None = None, threads: int = 1,
             timeout: float = 600.0) -> dict:
    """Executa um caso em diretorio isolado e devolve resultados lidos dos arquivos."""
    tmp = Path(tempfile.mkdtemp(prefix="hb_run_"))
    try:
        (tmp / "out").mkdir()
        nml_text = re.sub(r"report_file\s*=\s*'[^']*'", "report_file = 'out/report.out'", nml_text)
        (tmp / "case.nml").write_text(nml_text, encoding="utf-8")
        env = dict(os.environ)
        env["OMP_NUM_THREADS"] = str(threads)
        env["GFORTRAN_UNBUFFERED_ALL"] = "1"
        t0 = time.perf_counter()
        timed_out = False
        with open(tmp / "stdout.log", "w", encoding="utf-8", errors="replace") as fh_out:
            proc = subprocess.Popen([str(exe), "case.nml"], cwd=tmp, stdout=fh_out, stderr=subprocess.STDOUT, env=env)
            try:
                rc = proc.wait(timeout=timeout)
            except subprocess.TimeoutExpired:
                proc.kill()
                proc.wait()
                rc, timed_out = -9, True
        log = (tmp / "stdout.log").read_text(encoding="utf-8", errors="replace")
        wall = time.perf_counter() - t0
        res = {"returncode": rc, "timed_out": timed_out, "wall_s": wall, "log_tail": log[-4000:]}
        rep = tmp / "out" / "report.out"
        res["sweep"] = parse_sweep_table(rep.read_text(encoding="utf-8", errors="replace")) if rep.exists() else []
        res["trace"] = read_csv_rows(tmp / "out" / "traceability_audit.csv")
        res["thermal"] = read_csv_rows(tmp / "out" / "thermal_diagnostics.csv")
        js = tmp / "out" / "report.out.result.json"
        res["json"] = None
        if js.exists() and not timed_out and rc == 0:
            try:
                res["json"] = json.loads(js.read_text(encoding="utf-8"))
            except json.JSONDecodeError:
                res["json"] = None
        res["converged_flags"] = re.findall(r"Converged=([TF])", log)
        if keep is not None:
            keep.mkdir(parents=True, exist_ok=True)
            for f in (tmp / "out").iterdir():
                if f.suffix != ".vtk":
                    shutil.copy2(f, keep / f.name)
            (keep / "case.nml").write_text(nml_text, encoding="utf-8")
            (keep / "stdout.log").write_text(log, encoding="utf-8", errors="replace")
        return res
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def load_nml(rel: str) -> str:
    return (ROOT / rel).read_text(encoding="utf-8", errors="replace")
