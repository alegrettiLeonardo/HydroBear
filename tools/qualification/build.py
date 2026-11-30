#!/usr/bin/env python3
"""Driver de build reprodutivel do HydroBear (Windows/Linux), usado na qualificacao.

Compila as fontes na ordem de dependencia para um diretorio isolado e grava
um manifesto (compilador, flags, commit, SHA-256 do executavel).

Perfis:
  debug          -O0 -g -fcheck=all, traps IEEE (invalid, zero, overflow)
  release-safe   -O2, aritmetica IEEE estrita (sem -ffast-math), sem LTO
  release-legacy flags do Makefile original (-O3 -ffast-math -ffinite-math-only ...)

Uso:
  python tools/qualification/build.py --profile debug [--src src] [--out build/debug]
        [--extra test/foo.f90 --exe-name foo] [--no-main]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

CORE = [
    "mod_kinds", "mod_constants", "mod_stdlib_utils", "mod_types",
    "mod_clearance_din", "mod_catalog", "mod_solid_thermal", "mod_geometry",
    "mod_mesh", "mod_oil_props", "mod_scaling", "mod_turbulence",
    "mod_reynolds", "mod_energy", "mod_integrals", "mod_vtk_out",
    "mod_journal_center_io", "mod_solver", "mod_equilibrium", "mod_dynamics",
    "mod_report", "mod_namelist_io", "mod_traceability", "mod_result_json",
]
# modulos opcionais novos da qualificacao (compilados se existirem)
OPTIONAL_AFTER = {
    "mod_types": ["mod_validation"],
    "mod_dynamics": ["mod_kc_canonical"],
}

WARN = ["-Wall", "-Wextra", "-Wimplicit-interface", "-Wunderflow",
        "-Wcharacter-truncation", "-Wno-unused-dummy-argument", "-Wno-unused-parameter"]

PROFILES = {
    "debug": ["-g", "-O0", "-fcheck=all", "-fbacktrace",
              "-ffpe-trap=invalid,zero,overflow", "-finit-real=snan", "-finit-integer=-99999"],
    "release-safe": ["-O2", "-g1", "-fbacktrace", "-fno-fast-math", "-ffp-contract=off",
                     "-fno-unsafe-math-optimizations", "-frounding-math", "-fsignaling-nans"],
    "release-legacy": ["-O3", "-march=native", "-mtune=native", "-funroll-loops", "-fbacktrace",
                       "-ffast-math", "-fno-trapping-math", "-fno-signed-zeros",
                       "-ffinite-math-only", "-fno-math-errno", "-fprefetch-loop-arrays", "-flto"],
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run(cmd, cwd):
    proc = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, errors="replace")
    return proc.returncode, proc.stdout + proc.stderr


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--profile", required=True, choices=sorted(PROFILES))
    ap.add_argument("--src", default="src")
    ap.add_argument("--out", default=None)
    ap.add_argument("--fc", default=os.environ.get("FC", "gfortran"))
    ap.add_argument("--std", default="f2018")
    ap.add_argument("--openmp", type=int, default=1)
    ap.add_argument("--extra", action="append", default=[],
                    help="fonte adicional (programa de teste); implica --no-main")
    ap.add_argument("--exe-name", default=None)
    ap.add_argument("--no-main", action="store_true")
    ap.add_argument("--static", action="store_true")
    ap.add_argument("--log-warnings", action="store_true")
    ap.add_argument("--define", action="append", default=[], help="macro cpp (habilita -cpp)")
    args = ap.parse_args()

    root = Path(__file__).resolve().parents[2]
    src = (root / args.src).resolve()
    out = (root / (args.out or f"build/{args.profile}")).resolve()
    obj = out / "obj"
    binp = out / "bin"
    obj.mkdir(parents=True, exist_ok=True)
    binp.mkdir(parents=True, exist_ok=True)

    order = []
    for name in CORE:
        if (src / f"{name}.f90").exists():
            order.append(src / f"{name}.f90")
        for opt in OPTIONAL_AFTER.get(name, []):
            if (src / f"{opt}.f90").exists():
                order.append(src / f"{opt}.f90")
    extras = [Path(e) if Path(e).is_absolute() else root / e for e in args.extra]
    no_main = args.no_main or bool(extras)
    if not no_main:
        order.append(src / "main.f90")
    order.extend(extras)

    base = [f"-std={args.std}", "-fimplicit-none", "-ffree-line-length-none",
            f"-J{obj}", f"-I{obj}"]
    omp = ["-fopenmp"] if args.openmp else []
    cpp = ["-cpp"] + [f"-D{d}" for d in args.define]
    flags = base + cpp + PROFILES[args.profile] + WARN + omp

    t0 = time.time()
    objects = []
    warnings_log = []
    for f in order:
        o = obj / (f.stem + ".o")
        rc, txt = run([args.fc, *flags, "-c", str(f), "-o", str(o)], root)
        if txt.strip():
            warnings_log.append(f"### {f.name}\n{txt}")
        if rc != 0:
            sys.stderr.write(txt)
            sys.stderr.write(f"\n[build] FALHA ao compilar {f}\n")
            return 1
        objects.append(str(o))

    exe_ext = ".exe" if os.name == "nt" else ".x"
    exe_name = args.exe_name or ("hydrobear" if not no_main else extras[-1].stem)
    exe = binp / (exe_name + exe_ext)
    link = [args.fc, *objects, "-o", str(exe), *PROFILES[args.profile], *omp]
    if args.static:
        link.append("-static")
    rc, txt = run(link, root)
    if rc != 0:
        sys.stderr.write(txt)
        return 1

    _, fcver = run([args.fc, "--version"], root)
    git = lambda *args: subprocess.run(["git", *args], cwd=root, capture_output=True, text=True, check=False)
    top = git("rev-parse", "--show-toplevel")
    commit = None
    dirty = None
    if top.returncode == 0 and Path(top.stdout.strip()).resolve() == root:
        head = git("rev-parse", "--verify", "HEAD")
        status = git("status", "--porcelain", "--", str(src), "Makefile", *(str(f) for f in extras))
        if head.returncode == 0:
            commit = head.stdout.strip()
        if status.returncode == 0:
            dirty = bool(status.stdout.strip())
    manifest = {
        "profile": args.profile,
        "compiler": fcver.splitlines()[0] if fcver else args.fc,
        "std": args.std,
        "flags": flags[0:3] + flags[5:],
        "link_static": args.static,
        "openmp": bool(args.openmp),
        "platform": platform.platform(),
        "machine": platform.machine(),
        "commit": commit,
        "src_dirty": dirty,
        "src_dir": str(src.relative_to(root)) if src.is_relative_to(root) else str(src),
        "executable": exe.name,
        "sha256": sha256(exe),
        "build_seconds": round(time.time() - t0, 2),
        "n_warning_units": len(warnings_log),
    }
    (out / f"manifest-{exe_name}.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    if args.log_warnings or True:
        (out / f"warnings-{exe_name}.log").write_text("\n".join(warnings_log), encoding="utf-8", errors="replace")
    print(f"[build] OK {exe}  sha256={manifest['sha256'][:16]}  {manifest['build_seconds']} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
