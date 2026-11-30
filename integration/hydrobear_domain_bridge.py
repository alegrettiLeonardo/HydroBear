"""Ponte HydroBear -> contratos existentes do RotorDin2 (`sbcalc.domain`, `BearingCalculationEngine`).

Implementa o Protocol `sbcalc.services.engines.BearingCalculationEngine` usando os
tipos existentes (FixedConfiguration, OperatingConditions, SweepRequest,
OperatingResult, SweepResult, EngineIdentity, EngineCapabilities), sem criar
infraestrutura paralela.  Modo DIAGNOSTICO:

  * `select` indisponivel (nao ha catalogo nem regras qualificados);
  * `operational_export = False`; a disponibilidade K/C e avaliada pela politica
    existente (`assess_availability`) sem evidencia de Sommerfeld, portanto
    `qualified_available = False` em todos os pontos;
  * a geometria ATIVA (numero de sapatas e arco) nao existe no catalogo: e
    fornecida explicitamente pelo hospedeiro (`active_geometry`) e identificada
    nos avisos de cada resultado como NAO VERIFICADA;
  * a extremidade de observacao do referencial e fornecida pelo hospedeiro;
  * grandezas indisponiveis sao None; nenhum fallback silencioso.

Os resultados físicos usam o valor `Origin.INDEPENDENT_ENGINE` da biblioteca experimental.
"""
from __future__ import annotations

import hashlib
import json
import math
from collections.abc import Callable
from dataclasses import asdict, dataclass

from sbcalc.domain import (
    FixedConfiguration,
    OperatingConditions,
    OperatingResult,
    SelectionRequest,
    SelectionResult,
    SweepRequest,
    SweepResult,
)
from sbcalc.domain.catalog import CatalogBearing
from sbcalc.domain.inputs import ComputationStatus, Frame, ObservationEnd, Origin, RotationSense
from sbcalc.domain.results import Convergence, ResultQuantities
from sbcalc.exceptions import InvalidInputError, ProvenanceBlockedError
from sbcalc.qualification.availability import assess_availability
from sbcalc.services.engines import EngineCapabilities, EngineIdentity, EngineType

import hydrobear_engine as hbe

SUPPORTED_ISO_VG = (32, 46, 68, 100, 150, 220, 320, 460)
ENGINE_ORIGIN = Origin.INDEPENDENT_ENGINE
ORIGIN_WARNING = "origin: independent HydroBear engine"
SCHEMA_VERSION = "hydrobear.domain-bridge/2"
QUALIFICATION_STATE = "DIAGNOSTIC_ONLY"            # fixado no codigo: o consumidor da API nao pode alterar


@dataclass(frozen=True, slots=True)
class ActiveGeometry:
    """Geometria ativa explicita: nao consta do catalogo."""

    n_pads: int
    pad_arc_deg: float
    provenance: str = "HOST_SUPPLIED_UNVERIFIED"


class HydroBearDomainEngine:
    """`BearingCalculationEngine` apoiado no executavel HydroBear atestado."""

    def __init__(self, engine: hbe.HydroBearEngine, *, active_geometry: Callable[[CatalogBearing], ActiveGeometry],
                 observation_end: ObservationEnd, options: hbe.ModelOptions | None = None,
                 engine_version: str = "0.4.0-qual3"):
        if not isinstance(observation_end, ObservationEnd):
            raise InvalidInputError("A extremidade de observacao deve ser informada explicitamente.")
        self._engine = engine
        self._active = active_geometry
        self._options = options or hbe.ModelOptions(cavitation_model="jfo", thermal_model="thd")
        stamp = {
            "binary": engine.capabilities().binary_sha256,
            "model": asdict(self._options),
            "observation_end": observation_end.value,
        }
        fingerprint = hashlib.sha256(json.dumps(stamp, sort_keys=True).encode()).hexdigest()
        self._version = f"{engine_version}+{fingerprint}"
        # eixos do solver: x horizontal, y vertical; giro de x para y (anti-horario
        # visto da extremidade declarada); carga externa a 270 graus do eixo x.
        self._frame = Frame("hydrobear.solver_xy", ("x", "y"), 270.0, RotationSense.CCW, observation_end)

    # ------------------------------------------------------------------ Protocol
    @property
    def identity(self) -> EngineIdentity:
        return EngineIdentity("hydrobear", self._version, EngineType.PHYSICAL, "DIAGNOSTIC_ONLY")

    @property
    def catalog_version(self) -> None:
        return None

    def capabilities(self) -> EngineCapabilities:
        return EngineCapabilities(
            selection=False, point=True, sweep=True, thermal=True, static=True, kc=True, table_validation=True,
            diagnostic_export=True, operational_export=False, bearing_keys=(), iso_vg=SUPPORTED_ISO_VG,
            lubrication_modes=(), clearance_modes=(), operating_rpm=None, radial_load_n=None,
            ambient_temperature_c=None, max_sweep_points=hbe.MAX_SWEEP_POINTS)

    def select(self, request: SelectionRequest) -> SelectionResult:
        raise ProvenanceBlockedError("Selecao indisponivel no HydroBear: nao ha catalogo nem regras qualificados.")

    def provenance(self) -> dict:
        """Identidade rastreavel do motor (P2.2).  Nenhum campo e fornecido pelo consumidor."""
        exe = self._engine._exe
        manifest = exe.parent.parent / "manifest-hydrobear.json"
        commit = dirty = None
        if manifest.is_file():
            m = json.loads(manifest.read_text(encoding="utf-8"))
            if m.get("sha256") == self._engine._sha:
                commit, dirty = m.get("commit"), m.get("src_dirty")
        o = self._options
        return {"schema_version": SCHEMA_VERSION, "engine_id": "hydrobear", "engine_version": self._version, "origin": ENGINE_ORIGIN.value,
                "commit": commit, "source_dirty": dirty, "binary_sha256": self._engine._sha, "model_id": f"reynolds-fv/{o.cavitation_model}/{o.thermal_model}",
                "cavitation_model": o.cavitation_model, "thermal_model": o.thermal_model, "mesh": [o.ntheta, o.nz],
                "geometry_provenance": "catalog D, B and CD; active geometry (pads, arc) supplied by the host and NOT verified",
                "frame": {"frame_id": self._frame.frame_id, "axes": list(self._frame.axes), "load_angle_deg": self._frame.load_angle_deg,
                          "rotation_sense": self._frame.rotation_sense.value, "observation_end": self._frame.observation_end.value,
                          "matrices": "K, C in solver axes (x horizontal, y vertical), f = -K q - C qdot, SI; RotorDin2 axes via to_rotordin2_axes"},
                "qualification_state": QUALIFICATION_STATE, "operational_transfer_allowed": False}

    def calculate(self, configuration: FixedConfiguration, conditions: OperatingConditions, *,
                  check_cancelled: Callable[[], None] | None = None) -> OperatingResult:
        return self._points(configuration, (conditions,), check_cancelled)[0]

    def sweep(self, configuration: FixedConfiguration, request: SweepRequest, *,
              check_cancelled: Callable[[], None] | None = None) -> SweepResult:
        if not isinstance(request, SweepRequest):
            raise InvalidInputError("A varredura requer SweepRequest.")
        if len(request.conditions) > hbe.MAX_SWEEP_POINTS:
            raise InvalidInputError(f"A varredura HydroBear aceita ate {hbe.MAX_SWEEP_POINTS} pontos.")
        return SweepResult(configuration, self._points(configuration, request.conditions, check_cancelled), ENGINE_ORIGIN)

    # ------------------------------------------------------------ implementacao
    def _points(self, configuration, conditions, check_cancelled) -> tuple[OperatingResult, ...]:
        if not isinstance(configuration, FixedConfiguration):
            raise InvalidInputError("Configuracao fixa invalida.")
        active = self._active(configuration.bearing)
        warnings = (ORIGIN_WARNING,
                    f"active geometry {active.n_pads} x {active.pad_arc_deg:g} deg: {active.provenance}",
                    "diagnostic only: operational K/C transfer is blocked")
        out: list[OperatingResult | None] = [None] * len(conditions)

        def unavailable(cond, status, extra=()):
            return OperatingResult(configuration, cond, Origin.UNAVAILABLE, status, ResultQuantities(), None, Convergence(),
                                   assess_availability(raw_available=False, sommerfeld=None), warnings + tuple(extra))

        if configuration.iso_vg not in SUPPORTED_ISO_VG:
            return tuple(unavailable(c, ComputationStatus.NOT_IMPLEMENTED, (f"ISO VG {configuration.iso_vg} has no viscosity law in the engine",))
                         for c in conditions)

        cancel = None
        if check_cancelled is not None:
            def cancel() -> bool:
                check_cancelled()          # levanta a excecao de cancelamento do hospedeiro
                return False

        # agrupa pontos com a mesma temperatura ambiente (um subprocesso por grupo)
        groups: dict[float, list[int]] = {}
        for i, c in enumerate(conditions):
            if c.speed_rpm == 0.0:
                out[i] = unavailable(c, ComputationStatus.OUT_OF_DOMAIN, ("zero speed: no hydrodynamic film",))
            else:
                groups.setdefault(c.ambient_temperature_c, []).append(i)

        key = configuration.bearing.key
        for t_amb, idx in groups.items():
            cfg = hbe.FixedConfiguration(
                geometry=hbe.BearingGeometry(key.nominal_diameter_mm * 1e-3, configuration.bearing.axial_length_mm * 1e-3,
                                             configuration.diametral_clearance_mm * 1e-3, active.n_pads, active.pad_arc_deg,
                                             identity=f"{key.ltyp}/{key.lgr}/{key.nominal_diameter_mm:g}:{configuration.identity_sha256[:16]}",
                                             provenance=f"catalog {configuration.bearing.catalog.catalog_id}@{configuration.bearing.catalog.version}; "
                                                        f"active geometry {active.provenance}"),
                lubricant=hbe.Lubricant(iso_vg=configuration.iso_vg),
                options=self._options, design_speed_rpm=configuration.selection.design_speed_rpm,
                inlet_temperature_c=t_amb, ambient_temperature_c=t_amb)
            pts = [hbe.OperatingConditions(conditions[i].speed_rpm, conditions[i].radial_load_n) for i in idx]
            try:
                sw = self._engine.sweep(cfg, pts, check_cancelled=cancel)
            except hbe.EngineError as exc:
                status = {hbe.Status.INPUT_INVALID: ComputationStatus.INVALID_INPUT,
                          hbe.Status.OUT_OF_DOMAIN: ComputationStatus.OUT_OF_DOMAIN}.get(exc.status, ComputationStatus.NUMERICAL_ERROR)
                for i in idx:
                    out[i] = unavailable(conditions[i], status, (str(exc),))
                continue
            for i, r in zip(idx, sw.points):
                out[i] = self._convert(configuration, conditions[i], r, warnings)
        return tuple(out)  # type: ignore[arg-type]

    def _convert(self, configuration, cond, r: hbe.OperatingResult, warnings) -> OperatingResult:
        conv = r.equilibrium_converged
        c_r = 0.5 * configuration.diametral_clearance_mm * 1e-3
        so = r.sommerfeld_din if conv else None
        omega = cond.speed_rpm * math.pi / 30.0
        kd = cd = None
        if r.kc_valid and so and r.k_n_per_m and r.c_ns_per_m:
            sk = so * c_r / cond.radial_load_n
            kd = tuple(tuple(v * sk for v in row) for row in r.k_n_per_m)
            cd = tuple(tuple(v * sk * omega for v in row) for row in r.c_ns_per_m)
        sx = sy = None
        if conv and r.eccentricity_ratio is not None and r.attitude_angle_deg is not None:
            e_mm = r.eccentricity_ratio * c_r * 1e3
            sx = e_mm * math.sin(math.radians(r.attitude_angle_deg))
            sy = e_mm * math.cos(math.radians(r.attitude_angle_deg))
        q = ResultQuantities(
            effective_temperature_c=r.t_eff_c if conv else None, viscosity_pa_s=r.viscosity_eff_pa_s if conv else None,
            sommerfeld=so, eccentricity_ratio=r.eccentricity_ratio, beta_deg=r.attitude_angle_deg, sx_mm=sx, sy_mm=sy,
            minimum_film_mm=r.h_min_m * 1e3 if r.h_min_m is not None else None, losses_w=r.power_loss_w if conv else None,
            flow_m3_per_s=r.flow_lateral_m3_s if conv else None, transition_speed_rpm=None,
            k_local_n_per_m=r.k_n_per_m, c_local_ns_per_m=r.c_ns_per_m, k_dimensionless=kd, c_dimensionless=cd,
            maximum_pressure_abs_pa=r.p_max_abs_pa if conv else None)
        status = ComputationStatus.CONVERGED if conv else ComputationStatus.NOT_CONVERGED
        if r.status is hbe.Status.OUT_OF_DOMAIN:
            status = ComputationStatus.OUT_OF_DOMAIN
        elif r.status is hbe.Status.INPUT_INVALID:
            status = ComputationStatus.INVALID_INPUT
        elif r.status is hbe.Status.ENGINE_ERROR:
            status = ComputationStatus.NUMERICAL_ERROR
        extra = ()
        if not conv:
            extra = (r.status.value,)
        elif not r.kc_valid:
            extra = (f"K/C not available ({r.status.value}): {r.message}",)
        return OperatingResult(configuration, cond, ENGINE_ORIGIN if conv else Origin.UNAVAILABLE, status, q,
                               self._frame if conv else None,
                               Convergence(iterations=int(r.diagnostics.get("perturbed_solves", 0) or 0), residual_w=None),
                               assess_availability(raw_available=bool(r.kc_valid), sommerfeld=so if so and so > 0 else None),
                               warnings + extra)


class DiagnosticCatalogEngine:
    """Motor composto para o fluxo diagnostico local (P2.1).

    `select` e atendido por um provedor de catalogo explicito (por padrao o catalogo SINTETICO da
    biblioteca - nunca o catalogo comercial BUCHA); `calculate` e `sweep` sao atendidos pelo
    HydroBear.  A exportacao operacional permanece desabilitada e a origem de cada ponto e a do
    motor de calculo."""

    def __init__(self, selector, calculator: HydroBearDomainEngine):
        self._selector, self._calculator = selector, calculator

    @property
    def identity(self) -> EngineIdentity:
        return self._calculator.identity

    @property
    def catalog_version(self):
        return self._selector.catalog_version

    def capabilities(self) -> EngineCapabilities:
        c, s_ = self._calculator.capabilities(), self._selector.capabilities()
        return EngineCapabilities(
            selection=s_.selection, point=c.point, sweep=c.sweep, thermal=c.thermal, static=c.static, kc=c.kc, table_validation=c.table_validation,
            diagnostic_export=True, operational_export=False, bearing_keys=s_.bearing_keys, iso_vg=c.iso_vg, lubrication_modes=s_.lubrication_modes,
            clearance_modes=s_.clearance_modes, operating_rpm=None, radial_load_n=None, ambient_temperature_c=None, max_sweep_points=c.max_sweep_points)

    def select(self, request: SelectionRequest) -> SelectionResult:
        return self._selector.select(request)

    def calculate(self, configuration, conditions, *, check_cancelled=None) -> OperatingResult:
        return self._calculator.calculate(configuration, conditions, check_cancelled=check_cancelled)

    def sweep(self, configuration, request, *, check_cancelled=None) -> SweepResult:
        return self._calculator.sweep(configuration, request, check_cancelled=check_cancelled)

    def provenance(self) -> dict:
        return dict(self._calculator.provenance(), catalog_provider=type(self._selector).__name__, catalog_version=self.catalog_version)


def create_diagnostic_engine(env, *, active_geometry, observation_end, options=None, timeout_seconds: float = 30.0):
    """Registra o HydroBear no servico de referencia existente (`ReferenceService`) SOMENTE em modo
    diagnostico e somente quando habilitado explicitamente:

        SBCALC_ENABLED=true  SBCALC_DIAGNOSTIC_ENABLED=true  HYDROBEAR_DIAGNOSTIC_ENABLED=true
        HYDROBEAR_EXE=<executavel no servidor>  HYDROBEAR_SHA256=<sha256 atestado>

    Qualquer valor ausente ou diferente de "true" mantem o motor desabilitado (retorna None).
    SBCALC_OPERATIONAL_ENABLED deve estar ausente ou "false"; caso contrario o registro e recusado."""
    from pathlib import Path as _Path

    from sbcalc.adapters.http.service import FeatureFlags
    from sbcalc.services.engines import SyntheticEngine

    flags = FeatureFlags.from_env(env)
    if env.get("HYDROBEAR_DIAGNOSTIC_ENABLED", "false") not in ("true", "false"):
        raise ValueError("Invalid HydroBear feature flag")
    if flags.operational_enabled:
        raise ProvenanceBlockedError("HydroBear nao pode ser registrado com SBCALC_OPERATIONAL_ENABLED=true.")
    if not (flags.enabled and flags.diagnostic_enabled and env.get("HYDROBEAR_DIAGNOSTIC_ENABLED", "false") == "true"):
        return None
    exe, sha = env.get("HYDROBEAR_EXE"), env.get("HYDROBEAR_SHA256")
    if not exe or not sha:
        raise InvalidInputError("HYDROBEAR_EXE e HYDROBEAR_SHA256 sao obrigatorios para o modo diagnostico.")
    raw = hbe.HydroBearEngine(_Path(exe), sha, timeout_s=timeout_seconds)       # recusa binario com hash divergente
    return DiagnosticCatalogEngine(SyntheticEngine(), HydroBearDomainEngine(
        raw, active_geometry=active_geometry, observation_end=observation_end, options=options))


def create_diagnostic_reference_service(env, *, active_geometry, observation_end, options=None, timeout_seconds: float = 30.0):
    """Build the local reference service with the same engine used by the authenticated router."""
    from sbcalc.adapters.http.service import FeatureFlags, ReferenceLimits, ReferenceService

    engine = create_diagnostic_engine(env, active_geometry=active_geometry, observation_end=observation_end,
                                      options=options, timeout_seconds=timeout_seconds)
    if engine is None:
        return None
    return ReferenceService(FeatureFlags.from_env(env), ReferenceLimits(timeout_seconds=timeout_seconds), engine)
