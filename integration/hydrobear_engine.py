"""HydroBear - camada de integracao Python (contrato tipado, versionado, em SI).

O motor cientifico permanece em Fortran e e executado como SUBPROCESSO
controlado, exclusivamente no servidor:

  * binario atestado por SHA-256 (recusa se divergir);
  * entrada validada antes de qualquer execucao;
  * diretorio temporario isolado por chamada (sem estado entre chamadas);
  * limites de malha, de pontos de varredura, de tempo e de tamanho de saida;
  * cancelamento cooperativo e encerramento do processo;
  * codigos de saida tratados (0 = executado; 2 = INPUT_INVALID; demais = erro);
  * limpeza dos arquivos temporarios.

Operacoes (mesmos nomes da interface BearingCalculationEngine do RotorDin2):
  capabilities, select, calculate, sweep, validate_table.

`select` permanece INDISPONIVEL: nao ha catalogo nem regras de selecao
qualificados.  Grandezas indisponiveis sao None (null em JSON) - nunca zero,
NaN ou Infinity.  A transferencia operacional de K/C permanece BLOQUEADA:
as tabelas geradas aqui sao rotuladas DIAGNOSTIC.

Convencoes: ver src/mod_kc_canonical.f90 e
doc/qualification/CONVENCAO_COEFICIENTES_KC.md.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import shutil
import subprocess
import tempfile
import time
from collections.abc import Callable, Sequence
from dataclasses import asdict, dataclass, field
from enum import Enum
from pathlib import Path

CONTRACT_VERSION = "hydrobear.contract/1"
ENGINE_ID = "hydrobear"

# limites de recurso do servico
MAX_NTHETA = 512
MAX_NZ = 128
MAX_SWEEP_POINTS = 99          # limite nativo da TABLE do RotorDin2
MAX_OUTPUT_BYTES = 8 * 1024 * 1024
MAX_DIAGNOSTIC_FILE_BYTES = 32 * 1024 * 1024   # dump de campos da verificacao THD (P0.9)
DEFAULT_TIMEOUT_S = 300.0


class Status(str, Enum):
    OK = "OK"
    INPUT_INVALID = "INPUT_INVALID"
    OUT_OF_DOMAIN = "OUT_OF_DOMAIN"
    EQUILIBRIUM_NOT_CONVERGED = "EQUILIBRIUM_NOT_CONVERGED"
    THERMAL_NOT_CONVERGED = "THERMAL_NOT_CONVERGED"   # rodada 4: laco THD sem convergencia simultanea
    PRESSURE_NOT_CONVERGED = "PRESSURE_NOT_CONVERGED"
    KC_UNAVAILABLE = "KC_UNAVAILABLE"
    KC_INVALID = "KC_INVALID"
    KC_NOT_EVALUATED = "KC_NOT_EVALUATED"
    TIMEOUT = "TIMEOUT"
    CANCELLED = "CANCELLED"
    ENGINE_ERROR = "ENGINE_ERROR"
    UNAVAILABLE = "UNAVAILABLE"


class ThdVerificationStatus(str, Enum):
    """Rodada 6 / P0.9: diagnostico da verificacao THD de um ponto (opcional; tres execucoes).

    THD_MULTIPLE_SOLUTIONS nunca e atribuido automaticamente: exige a verificacao independente de
    residuos de cada estado distinto (tools/qualification/r6_residual_eval.py).  Estados que dependem
    da partida sem essa demonstracao sao THD_INITIALIZATION_DEPENDENT."""

    THD_CONVERGED_VERIFIED = "THD_CONVERGED_VERIFIED"
    THD_INITIALIZATION_DEPENDENT = "THD_INITIALIZATION_DEPENDENT"
    THD_MULTIPLE_SOLUTIONS = "THD_MULTIPLE_SOLUTIONS"
    THD_BRANCH_NOT_VERIFIED = "THD_BRANCH_NOT_VERIFIED"
    THD_FALSE_CONVERGENCE = "THD_FALSE_CONVERGENCE"
    THERMAL_NOT_CONVERGED = "THERMAL_NOT_CONVERGED"
    PRESSURE_NOT_CONVERGED = "PRESSURE_NOT_CONVERGED"
    EQUILIBRIUM_NOT_CONVERGED = "EQUILIBRIUM_NOT_CONVERGED"
    KC_UNAVAILABLE = "KC_UNAVAILABLE"
    NOT_APPLICABLE = "NOT_APPLICABLE"           # modelo isotermico: nao ha laco THD


@dataclass(frozen=True, slots=True)
class ThdVerificationTolerances:
    """Pre-registradas na rodada 6: cerca de 100 x o espalhamento medido apos a5cb497 (|d eps| 7e-8,
    |d beta| 1e-5 grau, |d T_eff| 1,3e-5 K) e acima das tolerancias do laco (tol_outer_thd 1e-6, forca 1e-6)."""

    d_eps: float = 1.0e-5
    d_beta_deg: float = 1.0e-3
    d_t_eff_k: float = 1.0e-3
    d_power_rel: float = 1.0e-5
    d_kc_rel: float = 1.0e-4                     # max |dK|/||K|| e |dC|/||C||
    dissipation_rel: float = 1.0e-6              # fonte do solver x dissipacao recalculada dos campos


@dataclass(frozen=True, slots=True)
class ThdVerification:
    status: ThdVerificationStatus
    base: OperatingResult
    starts: tuple[tuple[float, OperatingResult], ...] = ()
    spread: dict = field(default_factory=dict)
    dissipation_check: dict = field(default_factory=dict)
    message: str = ""

    def to_json_dict(self) -> dict:
        return {"status": self.status.value, "base": self.base.to_json_dict(),
                "starts": [{"t_init_c": t, "result": r.to_json_dict()} for t, r in self.starts],
                "spread": self.spread, "dissipation_check": self.dissipation_check, "message": self.message}


def _parse_finite_float(token: str) -> float:
    value = float(token)
    if not math.isfinite(value):
        raise ValueError("non-finite JSON number")
    return value


class EngineError(RuntimeError):
    def __init__(self, status: Status, message: str):
        super().__init__(f"{status.value}: {message}")
        self.status = status


def _finite(name: str, x) -> float:
    if isinstance(x, bool) or not isinstance(x, (int, float)):
        raise EngineError(Status.INPUT_INVALID, f"{name} must be a real number")
    x = float(x)
    if not math.isfinite(x):
        raise EngineError(Status.INPUT_INVALID, f"{name} must be finite")
    return x


def _positive(name: str, x) -> float:
    x = _finite(name, x)
    if x <= 0.0:
        raise EngineError(Status.INPUT_INVALID, f"{name} must be > 0")
    return x


@dataclass(frozen=True, slots=True)
class BearingGeometry:
    """Geometria fisica explicita (SI). Nenhum campo e preenchido por catalogo."""

    diameter_m: float
    length_m: float
    clearance_diametral_m: float
    n_pads: int
    pad_arc_deg: float
    identity: str = "GENERIC"          # identificador fisico rastreavel (nao e descricao textual livre)
    provenance: str = "EXPLICIT_INPUT"

    def validate(self) -> None:
        d = _positive("diameter_m", self.diameter_m)
        _positive("length_m", self.length_m)
        cd = _positive("clearance_diametral_m", self.clearance_diametral_m)
        if cd >= d:
            raise EngineError(Status.INPUT_INVALID, "clearance must be smaller than the diameter")
        if not isinstance(self.n_pads, int) or self.n_pads < 1:
            raise EngineError(Status.INPUT_INVALID, "n_pads must be an integer >= 1")
        arc = _positive("pad_arc_deg", self.pad_arc_deg)
        if self.n_pads * arc > 360.0 + 1e-9:
            raise EngineError(Status.INPUT_INVALID, "n_pads * pad_arc_deg exceeds 360 degrees")


@dataclass(frozen=True, slots=True)
class Lubricant:
    """ISO VG (lei de Walther interna) OU viscosidade prescrita constante."""

    iso_vg: int | None = None
    prescribed_viscosity_pa_s: float | None = None
    density_kg_m3: float = 870.0
    cp_j_kg_k: float = 2000.0
    conductivity_w_m_k: float = 0.13

    def validate(self) -> None:
        if (self.iso_vg is None) == (self.prescribed_viscosity_pa_s is None):
            raise EngineError(Status.INPUT_INVALID, "give exactly one of iso_vg / prescribed_viscosity_pa_s")
        if self.iso_vg is not None and self.iso_vg not in (32, 46, 68, 100, 150, 220, 320, 460):
            raise EngineError(Status.INPUT_INVALID, "unsupported ISO VG grade")
        if self.prescribed_viscosity_pa_s is not None:
            _positive("prescribed_viscosity_pa_s", self.prescribed_viscosity_pa_s)
        _positive("density_kg_m3", self.density_kg_m3)
        _positive("cp_j_kg_k", self.cp_j_kg_k)
        _positive("conductivity_w_m_k", self.conductivity_w_m_k)


@dataclass(frozen=True, slots=True)
class ModelOptions:
    cavitation_model: str = "jfo"            # 'jfo' (Elrod-Adams nodal) | 'reynolds' (obstaculo)
    thermal_model: str = "isothermal"        # 'isothermal' | 'thd'
    isothermal_temperature_c: float | None = None
    lubrication_model: int = 1               # 1 = alimentacao forcada; 2 = banho/anel
    piezoviscous: bool = True
    ntheta: int = 96
    nz: int = 24
    tol_reynolds: float = 1.0e-9

    def validate(self) -> None:
        if self.cavitation_model not in ("jfo", "reynolds"):
            raise EngineError(Status.INPUT_INVALID, "cavitation_model must be 'jfo' or 'reynolds'")
        if self.thermal_model not in ("isothermal", "thd"):
            raise EngineError(Status.INPUT_INVALID, "thermal_model must be 'isothermal' or 'thd'")
        if self.thermal_model == "isothermal" and self.isothermal_temperature_c is None:
            raise EngineError(Status.INPUT_INVALID, "isothermal_temperature_c is required for the isothermal model")
        if not (8 <= self.ntheta <= MAX_NTHETA and 4 <= self.nz <= MAX_NZ):
            raise EngineError(Status.INPUT_INVALID, f"mesh outside the service limits (ntheta<={MAX_NTHETA}, nz<={MAX_NZ})")
        t = _finite("tol_reynolds", self.tol_reynolds)
        if not 1e-14 <= t <= 1e-3:
            raise EngineError(Status.INPUT_INVALID, "tol_reynolds outside [1e-14, 1e-3]")


@dataclass(frozen=True, slots=True)
class FixedConfiguration:
    """Configuracao fixa de uma varredura: geometria, lubrificante, modelo e N0."""

    geometry: BearingGeometry
    lubricant: Lubricant
    options: ModelOptions = field(default_factory=ModelOptions)
    design_speed_rpm: float | None = None    # N0 (distinto da rotacao operacional N)
    inlet_temperature_c: float = 40.0
    ambient_temperature_c: float = 40.0
    ambient_pressure_pa: float = 101325.0
    supply_flow_m3_s: float = 0.0

    def validate(self) -> None:
        self.geometry.validate()
        self.lubricant.validate()
        self.options.validate()
        if self.design_speed_rpm is not None:
            _positive("design_speed_rpm", self.design_speed_rpm)
        for n in ("inlet_temperature_c", "ambient_temperature_c"):
            if _finite(n, getattr(self, n)) <= -273.15:
                raise EngineError(Status.INPUT_INVALID, f"{n} below absolute zero")
        _positive("ambient_pressure_pa", self.ambient_pressure_pa)
        if _finite("supply_flow_m3_s", self.supply_flow_m3_s) < 0:
            raise EngineError(Status.INPUT_INVALID, "supply_flow_m3_s must be >= 0")


@dataclass(frozen=True, slots=True)
class OperatingConditions:
    speed_rpm: float
    radial_load_n: float                     # modulo da carga EXTERNA
    load_angle_deg: float = 270.0            # direcao da carga externa nos eixos do solver (270 = -y, gravidade)

    def validate(self) -> None:
        n = _finite("speed_rpm", self.speed_rpm)
        if n == 0.0:
            raise EngineError(Status.OUT_OF_DOMAIN, "zero speed: no hydrodynamic film (K/C not defined)")
        _positive("radial_load_n", self.radial_load_n)
        _finite("load_angle_deg", self.load_angle_deg)


Matrix = tuple[tuple[float, float], tuple[float, float]]


@dataclass(frozen=True, slots=True)
class OperatingResult:
    status: Status
    speed_rpm: float
    radial_load_n: float
    eccentricity_ratio: float | None = None
    attitude_angle_deg: float | None = None
    position_m: tuple[float, float] | None = None
    h_min_m: float | None = None
    p_max_abs_pa: float | None = None
    t_eff_c: float | None = None
    viscosity_eff_pa_s: float | None = None
    sommerfeld_din: float | None = None
    power_loss_w: float | None = None
    flow_lateral_m3_s: float | None = None
    k_n_per_m: Matrix | None = None            # eixos do solver (x, y)
    c_ns_per_m: Matrix | None = None
    k_load_frame_n_per_m: Matrix | None = None  # 1 = normal a carga, 2 = carga
    c_load_frame_ns_per_m: Matrix | None = None
    equilibrium_converged: bool = False
    force_residual_rel: float | None = None
    kc_valid: bool = False
    diagnostics: dict = field(default_factory=dict)
    message: str = ""

    def to_json_dict(self) -> dict:
        d = asdict(self)
        d["status"] = self.status.value
        return d


@dataclass(frozen=True, slots=True)
class SweepResult:
    configuration_sha256: str
    engine: dict
    points: tuple[OperatingResult, ...]
    qualification: str = "DIAGNOSTIC_ONLY"      # transferencia operacional bloqueada
    wall_s: float = 0.0


@dataclass(frozen=True, slots=True)
class Capabilities:
    contract_version: str
    engine_id: str
    engine_version: str | None
    binary_sha256: str
    selection: bool
    point: bool
    sweep: bool
    thermal: bool
    kc: bool
    table_validation: bool
    operational_export: bool
    cavitation_models: tuple[str, ...]
    iso_vg: tuple[int, ...]
    max_sweep_points: int
    max_mesh: tuple[int, int]
    qualified_domain: str


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _mat(m) -> Matrix | None:
    if m is None:
        return None
    vals = [float(m[i][j]) for i in range(2) for j in range(2)]
    if not all(math.isfinite(v) for v in vals):
        return None
    return ((vals[0], vals[1]), (vals[2], vals[3]))


def _dissipation_check(text: str | None, cfg: FixedConfiguration, speed_rpm: float) -> dict:
    """Dissipacao viscosa recalculada so dos campos gravados (thd_fields_final.csv), com o estencil do modelo:
    P = sum_ativas [wet mu U^2/h + h^3 |grad p|^2/(12 mu)] dA (central em theta, periodico; central em z,
    unilateral nas bordas), contra a fonte do solver no cabecalho do dump.  Mesmo calculo de R1 em
    tools/qualification/r6_residual_eval.py."""
    if not text:
        return {"evaluated": False, "reason": "field dump unavailable"}
    hdr, rows = {}, []
    for line in text.splitlines():
        if line.startswith("#"):
            k, _, v = line[2:].partition("=")
            hdr[k.strip()] = v.strip()
        elif line and line[0].isdigit():
            rows.append(line.split(","))
    try:
        p_src = float(hdr["eb p_source,h_out_ax,h_out_gr,h_in_gr,q_wall,residual_rel"].split()[0])
        nt = max(int(r[0]) for r in rows)
        nz = max(int(r[1]) for r in rows)
        cell = {(int(r[0]) - 1, int(r[1]) - 1): (float(r[4]) > 0.5, float(r[5]), float(r[6]), float(r[9]), float(r[11]))
                for r in rows}
    except (KeyError, ValueError, IndexError):
        return {"evaluated": False, "reason": "field dump unreadable"}
    if len(cell) != nt * nz or nt < 3 or nz < 2:
        return {"evaluated": False, "reason": "field dump incomplete"}
    radius = 0.5 * cfg.geometry.diameter_m
    dth, dz = 2.0 * math.pi / nt, cfg.geometry.length_m / nz
    u = speed_rpm * 2.0 * math.pi / 60.0 * radius
    total = 0.0
    for (i, j), (act, h, p, mu, wet) in cell.items():
        if not act:
            continue
        dpx = (cell[((i + 1) % nt, j)][2] - cell[((i - 1) % nt, j)][2]) / (2.0 * radius * dth)
        if j == 0:
            dpz = (cell[(i, 1)][2] - p) / dz
        elif j == nz - 1:
            dpz = (p - cell[(i, nz - 2)][2]) / dz
        else:
            dpz = (cell[(i, j + 1)][2] - cell[(i, j - 1)][2]) / (2.0 * dz)
        total += (wet * mu * u * u / h + h ** 3 * (dpx * dpx + dpz * dpz) / (12.0 * mu)) * radius * dth * dz
    if not (math.isfinite(total) and total > 0.0 and math.isfinite(p_src)):
        return {"evaluated": False, "reason": "non-finite dissipation"}
    return {"evaluated": True, "p_source_solver_w": p_src, "p_fields_w": total, "rel_diff": p_src / total - 1.0}


def _thd_spread(base: OperatingResult, others: Sequence[OperatingResult]) -> dict:
    def mrel(a: Matrix | None, b: Matrix | None) -> float:
        if a is None or b is None:
            return math.inf
        norm = math.sqrt(sum(a[i][j] ** 2 for i in range(2) for j in range(2)))
        return max(abs(b[i][j] - a[i][j]) for i in range(2) for j in range(2)) / max(norm, 1e-300)

    def dabs(f):
        vals = [f(o) for o in others]
        return max(vals) if vals else 0.0
    return {"d_eps": dabs(lambda o: abs(o.eccentricity_ratio - base.eccentricity_ratio)),
            "d_beta_deg": dabs(lambda o: abs(o.attitude_angle_deg - base.attitude_angle_deg)),
            "d_t_eff_k": dabs(lambda o: abs(o.t_eff_c - base.t_eff_c)),
            "d_power_rel": dabs(lambda o: abs(o.power_loss_w / base.power_loss_w - 1.0)),
            "d_k_rel": dabs(lambda o: mrel(base.k_n_per_m, o.k_n_per_m)),
            "d_c_rel": dabs(lambda o: mrel(base.c_ns_per_m, o.c_ns_per_m)),
            "n_starts": len(others)}


class HydroBearEngine:
    """Executa o binario HydroBear atestado como subprocesso isolado."""

    def __init__(self, executable: str | os.PathLike, expected_sha256: str, *, timeout_s: float = DEFAULT_TIMEOUT_S,
                 threads: int = 1):
        self._exe = Path(executable).resolve()
        if not self._exe.is_file():
            raise EngineError(Status.ENGINE_ERROR, "scientific executable not found")
        actual = sha256_file(self._exe)
        if actual.lower() != str(expected_sha256).lower():
            raise EngineError(Status.ENGINE_ERROR, "binary attestation failed: SHA-256 mismatch")
        self._sha = actual
        self._timeout = float(timeout_s)
        self._threads = int(threads)

    def _budget(self, n_points: int) -> str:
        """Rodada 7 / P0.11: orcamento de tempo de parede POR CASO repassado ao solver (90 % do timeout do processo dividido
        pelos pontos).  O solver encerra o caso como nao convergido e devolve o JSON com o motivo, em vez de ser morto sem saida."""
        return f"  max_wall_time_s = {0.9 * self._timeout / max(1, int(n_points))!r}\n"

    # ------------------------------------------------------------------ API
    def capabilities(self) -> Capabilities:
        return Capabilities(
            contract_version=CONTRACT_VERSION, engine_id=ENGINE_ID, engine_version=None, binary_sha256=self._sha,
            selection=False, point=True, sweep=True, thermal=True, kc=True, table_validation=True,
            operational_export=False, cavitation_models=("jfo", "reynolds"),
            iso_vg=(32, 46, 68, 100, 150, 220, 320, 460), max_sweep_points=MAX_SWEEP_POINTS,
            max_mesh=(MAX_NTHETA, MAX_NZ),
            qualified_domain="see doc/qualification/PRODUCTION_READINESS_HYDROBEAR.md (diagnostic use only)")

    def select(self, *_args, **_kwargs):
        raise EngineError(Status.UNAVAILABLE, "automatic selection is unavailable: no qualified catalog or selection rules")

    def calculate(self, configuration: FixedConfiguration, conditions: OperatingConditions, *,
                  check_cancelled: Callable[[], bool] | None = None) -> OperatingResult:
        return self.sweep(configuration, (conditions,), check_cancelled=check_cancelled).points[0]

    def verify_thd(self, configuration: FixedConfiguration, conditions: OperatingConditions, *,
                   start_temperatures_c: Sequence[float] = (20.0, 100.0),
                   tolerances: ThdVerificationTolerances = ThdVerificationTolerances(),
                   check_cancelled: Callable[[], bool] | None = None) -> ThdVerification:
        """Rodada 6 / P0.9: verificacao THD de um ponto (diagnostico; nao altera o resultado base).

        1. execucao base com dump final dos campos; a dissipacao viscosa e recalculada dos campos
           gravados (mesmo estencil do modelo) e comparada com a fonte do solver -> falsa convergencia
           por escala inconsistente (classe do defeito corrigido em a5cb497);
        2. uma execucao por temperatura de partida (QUALIFICATION.diag_t_init_c: so o campo inicial
           de T e a semente de entrada das sapatas mudam; as condicoes de contorno nao);
        3. espalhamento de eps, beta, T_eff, P, K, C contra tolerancias pre-registradas."""
        configuration.validate()
        conditions.validate()
        if configuration.options.thermal_model != "thd":
            r = self.calculate(configuration, conditions, check_cancelled=check_cancelled)
            return ThdVerification(ThdVerificationStatus.NOT_APPLICABLE, r, message="isothermal model: no THD loop")
        temps = tuple(_finite("start_temperature_c", t) for t in start_temperatures_c)
        if not 1 <= len(temps) <= 4 or any(t <= -273.0 for t in temps):
            raise EngineError(Status.INPUT_INVALID, "1..4 start temperatures above absolute zero are required")
        dump = "out/thd_fields_final.csv"
        raw = self._run(self._render(configuration, (conditions,), qualification_extra="  field_dump_every = 1000000\n" + self._budget(1)),
                        check_cancelled, extra_files=(dump,))
        base = self._to_result(conditions, raw["cases"][0])
        native = {Status.THERMAL_NOT_CONVERGED: ThdVerificationStatus.THERMAL_NOT_CONVERGED,
                  Status.PRESSURE_NOT_CONVERGED: ThdVerificationStatus.PRESSURE_NOT_CONVERGED,
                  Status.EQUILIBRIUM_NOT_CONVERGED: ThdVerificationStatus.EQUILIBRIUM_NOT_CONVERGED,
                  Status.KC_INVALID: ThdVerificationStatus.KC_UNAVAILABLE, Status.KC_NOT_EVALUATED: ThdVerificationStatus.KC_UNAVAILABLE,
                  Status.KC_UNAVAILABLE: ThdVerificationStatus.KC_UNAVAILABLE}
        if base.status in native:
            return ThdVerification(native[base.status], base, message=base.message)
        if base.status is not Status.OK:
            raise EngineError(base.status, base.message or "point not admissible for THD verification")
        diss = _dissipation_check(raw.get("_files", {}).get(dump), configuration, conditions.speed_rpm)
        if diss.get("evaluated") and abs(diss["rel_diff"]) > tolerances.dissipation_rel:
            return ThdVerification(ThdVerificationStatus.THD_FALSE_CONVERGENCE, base, dissipation_check=diss,
                                   message="solver dissipation source disagrees with the dissipation recomputed from the fields")
        starts = []
        for t in temps:
            nml = self._render(configuration, (conditions,), qualification_extra=f"  diag_t_init_c = {t!r}\n" + self._budget(1))
            starts.append((t, self._to_result(conditions, self._run(nml, check_cancelled)["cases"][0])))
        failed = [t for t, r in starts if r.status is not Status.OK or not r.kc_valid]
        spread = _thd_spread(base, [r for t, r in starts if t not in failed])
        if failed:
            return ThdVerification(ThdVerificationStatus.THD_BRANCH_NOT_VERIFIED, base, tuple(starts), spread, diss,
                                   message=f"starts {failed} did not reach an admissible state")
        tol = tolerances
        within = (spread["d_eps"] <= tol.d_eps and spread["d_beta_deg"] <= tol.d_beta_deg and spread["d_t_eff_k"] <= tol.d_t_eff_k
                  and spread["d_power_rel"] <= tol.d_power_rel and spread["d_k_rel"] <= tol.d_kc_rel and spread["d_c_rel"] <= tol.d_kc_rel)
        if not within:
            return ThdVerification(ThdVerificationStatus.THD_INITIALIZATION_DEPENDENT, base, tuple(starts), spread, diss,
                                   message="converged states depend on the start temperature (multiplicity not demonstrated)")
        if not diss.get("evaluated"):
            return ThdVerification(ThdVerificationStatus.THD_BRANCH_NOT_VERIFIED, base, tuple(starts), spread, diss,
                                   message="start-independent, but the field dissipation check could not be evaluated")
        return ThdVerification(ThdVerificationStatus.THD_CONVERGED_VERIFIED, base, tuple(starts), spread, diss)

    def sweep(self, configuration: FixedConfiguration, conditions: Sequence[OperatingConditions], *,
              check_cancelled: Callable[[], bool] | None = None) -> SweepResult:
        configuration.validate()
        pts = tuple(conditions)
        if not 1 <= len(pts) <= MAX_SWEEP_POINTS:
            raise EngineError(Status.INPUT_INVALID, f"sweep requires 1..{MAX_SWEEP_POINTS} points")
        for p in pts:
            p.validate()
        nml = self._render(configuration, pts, qualification_extra=self._budget(len(pts)))
        t0 = time.perf_counter()
        raw = self._run(nml, check_cancelled)
        cases = raw.get("cases", [])
        if len(cases) != len(pts):
            raise EngineError(Status.ENGINE_ERROR, "engine returned an unexpected number of cases")
        results = tuple(self._to_result(p, c) for p, c in zip(pts, cases))
        cfg_hash = hashlib.sha256(json.dumps(asdict(configuration), sort_keys=True).encode()).hexdigest()
        return SweepResult(cfg_hash, raw.get("engine", {}) | {"binary_sha256": self._sha, "contract": CONTRACT_VERSION},
                           results, wall_s=time.perf_counter() - t0)

    # ------------------------------------------------------- implementacao
    @staticmethod
    def _render(cfg: FixedConfiguration, pts: Sequence[OperatingConditions], qualification_extra: str = "") -> str:
        g, lub, o = cfg.geometry, cfg.lubricant, cfg.options
        speeds = ", ".join(repr(float(p.speed_rpm)) for p in pts)
        # carga do FILME = - carga externa
        lx = ", ".join(repr(-p.radial_load_n * math.cos(math.radians(p.load_angle_deg))) for p in pts)
        ly = ", ".join(repr(-p.radial_load_n * math.sin(math.radians(p.load_angle_deg))) for p in pts)
        if lub.iso_vg is not None:
            oil = (f"  oil_name = 'ISO_VG{lub.iso_vg}'\n  iso_vg = {lub.iso_vg}\n  mu_ref = 0.02\n  beta_mu = 0.025\n"
                   f"  beta_rho = 7.0e-4\n")
        else:
            oil = (f"  oil_name = 'PRESCRIBED_ISOVISCOUS'\n  mu_ref = {lub.prescribed_viscosity_pa_s!r}\n  beta_mu = 0.0\n"
                   f"  beta_rho = 0.0\n")
        t_iso = o.isothermal_temperature_c if o.isothermal_temperature_c is not None else -999.0
        seed = 0.3 * 0.5 * g.clearance_diametral_m * 1e6
        b = ".true." if o.piezoviscous else ".false."
        n0 = f"  design_speed_rpm = {float(cfg.design_speed_rpm)!r}\n" if cfg.design_speed_rpm else ""
        return f"""&BEARING
  catalog_code = 'NONE'
  diameter_mm = {g.diameter_m * 1e3!r}
  length_mm = {g.length_m * 1e3!r}
  clearance_diam_mm = {g.clearance_diametral_m * 1e3!r}
  use_din_clearance = .false.
  pad_arc_deg = {float(g.pad_arc_deg)!r}
  n_pads = {g.n_pads}
  ex_um = {seed!r}
  ey_um = {-seed!r}
/
&MESH_INPUT
  ntheta = {o.ntheta}
  nz = {o.nz}
/
&OPERATING
  n_cases = {len(pts)}
{n0}  speed_rpm_vec = {speeds}
  load_x_vec = {lx}
  load_y_vec = {ly}
  p_inlet = {cfg.ambient_pressure_pa!r}
  p_outlet = {cfg.ambient_pressure_pa!r}
  t_inlet_c = {cfg.inlet_temperature_c!r}
  t_amb_c = {cfg.ambient_temperature_c!r}
  supply_flow = {cfg.supply_flow_m3_s!r}
/
&OIL_INPUT
{oil}  rho_ref = {lub.density_kg_m3!r}
  cp_ref = {lub.cp_j_kg_k!r}
  k_ref = {lub.conductivity_w_m_k!r}
  t_ref_c = 40.0
  mu_min = 1.0e-7
  rho_min = 500.0
/
&SOLID_THERMAL
  shell_thickness_mm = 20.0
  shell_conductivity = 46.0
  h_ext = 12.0
  wall_relax = 0.5
  use_external_convection = .true.
/
&SOLVER
  max_iter_reynolds = 60000
  max_iter_energy = 2000
  max_outer_thd = 200
  tol_reynolds = {o.tol_reynolds!r}
  tol_energy = 1.0e-6
  tol_outer_thd = 1.0e-6
  omega_sor = 1.5
  verbose = .false.
  sor_log_screen = .false.
  lubrication_model = {o.lubrication_model}
  cavitation_model = '{o.cavitation_model}'
  enforce_cavitation = .true.
  p_cav = {cfg.ambient_pressure_pa!r}
  thermal_model = '{o.thermal_model}'
  isothermal_temp_c = {t_iso!r}
  include_thermal_expansion = .false.
  force_rel_tol = 1.0e-6
  force_abs_tol_N = {1.0e-6 * min(p.radial_load_n for p in pts)!r}
/
&OUTPUT
  report_file = 'out/report.out'
  report_format = 'standard_bearing'
/
&QUALIFICATION
  include_piezoviscosity = {b}
  use_persistent_warm_start = .false.
  write_result_json = .true.
{qualification_extra}/
"""

    def _run(self, nml: str, check_cancelled: Callable[[], bool] | None, extra_files: Sequence[str] = ()) -> dict:
        try:
            matches = sha256_file(self._exe) == self._sha
        except OSError:
            matches = False
        if not matches:
            raise EngineError(Status.ENGINE_ERROR, "scientific executable attestation failed")
        tmp = Path(tempfile.mkdtemp(prefix="hydrobear_"))
        proc = None
        try:
            (tmp / "out").mkdir()
            (tmp / "case.nml").write_text(nml, encoding="utf-8")
            env = {k: v for k, v in os.environ.items() if k.upper() in ("PATH", "SYSTEMROOT", "TEMP", "TMP", "LD_LIBRARY_PATH")}
            env["OMP_NUM_THREADS"] = str(self._threads)
            with open(tmp / "stdout.log", "wb") as log:
                proc = subprocess.Popen([str(self._exe), "case.nml"], cwd=tmp, stdout=log, stderr=subprocess.STDOUT,
                                        stdin=subprocess.DEVNULL, env=env)
                deadline = time.monotonic() + self._timeout
                while True:
                    try:
                        rc = proc.wait(timeout=0.05)
                        break
                    except subprocess.TimeoutExpired:
                        if check_cancelled is not None and check_cancelled():
                            self._terminate(proc)
                            raise EngineError(Status.CANCELLED, "calculation cancelled by the caller") from None
                        if time.monotonic() > deadline:
                            self._terminate(proc)
                            raise EngineError(Status.TIMEOUT, f"engine exceeded {self._timeout:.0f} s") from None
                        if (tmp / "stdout.log").stat().st_size > MAX_OUTPUT_BYTES:
                            self._terminate(proc)
                            raise EngineError(Status.ENGINE_ERROR, "engine output exceeded the size limit") from None
            log_path = tmp / "stdout.log"
            size = log_path.stat().st_size
            if size > MAX_OUTPUT_BYTES:
                raise EngineError(Status.ENGINE_ERROR, "engine output exceeded the size limit")
            with log_path.open("rb") as log:
                log.seek(max(0, size - 4000))
                log_text = log.read().decode("utf-8", "replace")
            if rc == 2:
                msgs = [ln for ln in log_text.splitlines() if ln.startswith("INPUT_INVALID|")]
                raise EngineError(Status.INPUT_INVALID, "; ".join(msgs[:4]) or "rejected by the engine")
            if rc != 0:
                raise EngineError(Status.ENGINE_ERROR, f"engine exit code {rc}")
            js = tmp / "out" / "report.out.result.json"
            if not js.is_file() or js.stat().st_size > MAX_OUTPUT_BYTES:
                raise EngineError(Status.ENGINE_ERROR, "missing or oversized result file")

            def _reject(token):
                raise ValueError(f"non-finite JSON constant {token}")
            try:
                raw = json.loads(js.read_text(encoding="utf-8"), parse_constant=_reject,
                                 parse_float=_parse_finite_float)
            except ValueError as exc:
                raise EngineError(Status.ENGINE_ERROR, f"invalid result JSON: {exc}") from None
            files = {}
            for name in extra_files:                # arquivos de diagnostico; ausentes ou grandes demais: omitidos
                f = tmp / name
                if f.is_file() and f.stat().st_size <= MAX_DIAGNOSTIC_FILE_BYTES:
                    files[name] = f.read_text(encoding="utf-8", errors="replace")
            if extra_files:
                raw["_files"] = files
            return raw
        finally:
            if proc is not None and proc.poll() is None:
                self._terminate(proc)
            shutil.rmtree(tmp, ignore_errors=True)

    @staticmethod
    def _terminate(proc: subprocess.Popen) -> None:
        """Encerra o processo e aguarda sua saida (o slot so e liberado depois)."""
        try:
            proc.kill()
        finally:
            proc.wait()

    @staticmethod
    def _to_result(p: OperatingConditions, c: dict) -> OperatingResult:
        eq, film, kc = c["equilibrium"], c["film"], c["kc"]
        try:
            status = Status(c["status"])
        except ValueError:
            status = Status.ENGINE_ERROR
        # Rodada 4 / P2.1: convergencia simultanea do laco THD (film.thd_convergence, nativo >= 96baaa1).
        # Sem ela nao ha estado termico aceito: o ponto nao publica equilibrio nem K/C (ausentes, nunca zero).
        thd = film.get("thd_convergence") or {}
        thermal_failed = thd.get("evaluated") is True and thd.get("converged") is not True
        # Rodada 7 / P0.11: orcamento de tempo do caso esgotado no solver -> TIMEOUT com diagnostico (K/C ausentes).
        budget_hit = eq.get("wall_time_budget_exhausted") is True
        if thermal_failed and status in (Status.OK, Status.EQUILIBRIUM_NOT_CONVERGED, Status.KC_INVALID,
                                         Status.KC_NOT_EVALUATED, Status.KC_UNAVAILABLE):
            status = Status.THERMAL_NOT_CONVERGED
        # Rodada 5 / P1.3: alimentacao (anel/externa) abaixo da demanda do filme inundado -> fora do dominio.
        net = film.get("thermal_network") or {}
        feed_starved = net.get("feed_starved") is True
        if feed_starved and status in (Status.OK, Status.KC_INVALID, Status.KC_NOT_EVALUATED, Status.KC_UNAVAILABLE,
                                       Status.EQUILIBRIUM_NOT_CONVERGED, Status.THERMAL_NOT_CONVERGED):
            status = Status.OUT_OF_DOMAIN
        # Rodada 5 / P0.1 (portado de 95d619a): convergencia exige booleano verdadeiro e status admissivel.
        if budget_hit and status is not Status.OK:
            status = Status.TIMEOUT
        conv = eq["converged"] is True and not thermal_failed and status in (
            Status.OK, Status.KC_INVALID, Status.KC_NOT_EVALUATED, Status.KC_UNAVAILABLE,
        )
        valid = conv and status is Status.OK and kc["valid"] is True
        pos = eq.get("position_m")
        return OperatingResult(
            status=status, speed_rpm=p.speed_rpm, radial_load_n=p.radial_load_n,
            eccentricity_ratio=eq["eccentricity_ratio"] if conv else None,
            attitude_angle_deg=eq["attitude_angle_deg"] if conv else None,
            position_m=(pos[0], pos[1]) if conv and pos and None not in pos else None,
            h_min_m=eq["h_min_m"] if conv else None, p_max_abs_pa=eq["p_max_abs_pa"] if conv else None,
            t_eff_c=film["t_eff_visc_c"], viscosity_eff_pa_s=film["viscosity_eff_pa_s"],
            sommerfeld_din=film["sommerfeld_din"], power_loss_w=film["power_loss_w"],
            flow_lateral_m3_s=film["flow_lateral_m3_s"],
            k_n_per_m=_mat(kc["k_n_per_m"]) if valid else None, c_ns_per_m=_mat(kc["c_ns_per_m"]) if valid else None,
            k_load_frame_n_per_m=_mat(kc["k_load_frame_n_per_m"]) if valid else None,
            c_load_frame_ns_per_m=_mat(kc["c_load_frame_ns_per_m"]) if valid else None,
            equilibrium_converged=conv, force_residual_rel=eq["force_residual_rel"], kc_valid=valid,
            diagnostics={**kc.get("diagnostics", {}), **({"thd_convergence": thd} if thd else {}),
                         **({"thermal_network": net} if net.get("model") == "consistent" else {})},
            message=(f"WALL_TIME_BUDGET: case wall-time budget exhausted before convergence (thd stop_reason={thd.get('stop_reason')});"
                     " K/C unavailable" if budget_hit and status is Status.TIMEOUT
                     else "FEED_STARVED: delivered oil flow below the flooded-film demand; K/C unavailable" if feed_starved
                     else "THD outer loop without simultaneous convergence; K/C unavailable" if thermal_failed
                     else kc.get("message", "")))


# ---------------------------------------------------------------------------
# Adaptador RotorDin2 (DIAGNOSTICO): eixos e formatos
# ---------------------------------------------------------------------------
def to_rotordin2_axes(k: Matrix, c: Matrix) -> tuple[Matrix, Matrix]:
    """Eixos do solver HydroBear (x horizontal, y vertical, giro x->y) para os
    eixos laterais do RotorDin2 (x horizontal, z vertical; y axial).

    q_RD = T q_HB com T = diag(-1, +1)  (x_RD = -x_HB, z_RD = +y_HB) - o mesmo
    mapeamento verificado para o ROSS (x horizontal, y vertical) no acoplamento
    ROSS/RotorDin2.  Transformacao passiva:  K_RD = T K T^T.
        Kxx = kxx ; Kxz = -kxy ; Kzx = -kyx ; Kzz = kyy   (idem C)
    """
    t = ((-1.0, 0.0), (0.0, 1.0))

    def tr(m: Matrix) -> Matrix:
        return tuple(tuple(sum(t[i][a] * m[a][b] * t[j][b] for a in range(2) for b in range(2)) for j in range(2))
                     for i in range(2))  # type: ignore[return-value]
    return tr(k), tr(c)


def rotordin2_table_text(title: str, sweep: SweepResult) -> str:
    """Texto TABLE (rpm kxx kxz kzx kzz cxx cxz czx czz, SI).  Recusa lacunas:
    todos os pontos devem ter K/C validos; rotacoes estritamente crescentes."""
    rows = []
    last = -math.inf
    for p in sweep.points:
        if not p.kc_valid or p.k_n_per_m is None or p.c_ns_per_m is None:
            raise EngineError(Status.KC_INVALID, f"no valid K/C at {p.speed_rpm} rpm: tables are not interpolated across gaps")
        if not p.speed_rpm > last:
            raise EngineError(Status.INPUT_INVALID, "table speeds must be strictly increasing")
        last = p.speed_rpm
        k, c = to_rotordin2_axes(p.k_n_per_m, p.c_ns_per_m)
        vals = [p.speed_rpm, k[0][0], k[0][1], k[1][0], k[1][1], c[0][0], c[0][1], c[1][0], c[1][1]]
        rows.append(" ".join(f"{v:.9E}" for v in vals))
    if not 2 <= len(rows) <= MAX_SWEEP_POINTS:
        raise EngineError(Status.INPUT_INVALID, "a TABLE requires 2..99 rows")
    if not title or not title.isprintable():
        raise EngineError(Status.INPUT_INVALID, "TABLE requires a printable title")
    return f"TABLE:{title}\n{len(rows)}\n" + "\n".join(rows) + "\n"


def _central_formats():
    """Formatador F10.0 UNICO: `sbcalc.adapters.rotordin2.formats` (biblioteca central).
    O adaptador HydroBear nao mantem copia propria (D-31, rodada 3)."""
    try:
        from sbcalc.adapters.rotordin2 import formats
    except ImportError as exc:  # pragma: no cover
        raise EngineError(Status.INPUT_INVALID, "the central sbcalc library (formats.format_f10_field) is required for BEARING rows") from exc
    if not hasattr(formats, "format_f10_field"):
        raise EngineError(Status.INPUT_INVALID, "the installed sbcalc library has no shared F10.0 formatter (format_f10_field)")
    return formats


def f10_field(value: float) -> str:
    """Campo F10.0 escrito pelo formatador central (erro de ida e volta <= 5e-5 ou erro explicito)."""
    formats = _central_formats()
    try:
        return formats.format_f10_field(value)
    except formats.TableValidationError as exc:
        raise EngineError(Status.INPUT_INVALID, str(exc)) from exc


def rotordin2_bearing_card(position_m: float, k: Matrix, c: Matrix, mass_kg: float = 0.0) -> str:
    """Linha BEARING nativa (dez campos F10.0): POS KXX KXZ KZZ KZX CXX CXZ CZZ CZX WEIGHT.
    `k`, `c` ja nos eixos laterais do RotorDin2 (x, z), SI; a ordem difere da TABLE."""
    formats = _central_formats()
    try:
        return formats.format_bearing_row(position_m, k, c, mass_kg)
    except formats.TableValidationError as exc:
        raise EngineError(Status.INPUT_INVALID, str(exc)) from exc


def validate_table(points: Sequence[OperatingResult], *, analysis_range_rpm: tuple[float, float] | None = None) -> dict:
    """Verificacoes de uma tabela K/C(rotacao): validade, ordenacao, cobertura
    (sem extrapolacao), sinais e variacao entre pontos adjacentes."""
    issues = []
    speeds = [p.speed_rpm for p in points]
    if any(b <= a for a, b in zip(speeds, speeds[1:])):
        issues.append("SPEED_NOT_STRICTLY_INCREASING")
    bad = [p.speed_rpm for p in points if not p.kc_valid]
    if bad:
        issues.append(f"INVALID_POINTS:{bad}")
    if analysis_range_rpm is not None and speeds:
        lo, hi = analysis_range_rpm
        if lo < speeds[0] or hi > speeds[-1]:
            issues.append("ANALYSIS_RANGE_REQUIRES_EXTRAPOLATION")
    sign_changes, max_jump = [], 0.0
    valid = [p for p in points if p.kc_valid and p.k_n_per_m and p.c_ns_per_m]
    for a, b in zip(valid, valid[1:]):
        for name, ma, mb in (("K", a.k_n_per_m, b.k_n_per_m), ("C", a.c_ns_per_m, b.c_ns_per_m)):
            na = math.sqrt(sum(v * v for r in ma for v in r))
            for i in range(2):
                for j in range(2):
                    if ma[i][j] * mb[i][j] < 0 and abs(ma[i][j]) > 0.02 * na:
                        sign_changes.append(f"{name}{i + 1}{j + 1}@{a.speed_rpm:g}-{b.speed_rpm:g}")
                    max_jump = max(max_jump, abs(mb[i][j] - ma[i][j]) / na)
    dissipative = all((p.c_ns_per_m[0][0] > 0 and p.c_ns_per_m[1][1] > 0 and
                       p.c_ns_per_m[0][0] * p.c_ns_per_m[1][1] - 0.25 * (p.c_ns_per_m[0][1] + p.c_ns_per_m[1][0]) ** 2 > 0)
                      for p in valid)
    if not dissipative:
        issues.append("DAMPING_SYMMETRIC_PART_NOT_POSITIVE_DEFINITE")
    return {"ok": not issues, "issues": issues, "sign_changes": sign_changes, "max_adjacent_relative_jump": max_jump,
            "n_points": len(points), "n_valid": len(valid), "qualification": "DIAGNOSTIC_ONLY"}
