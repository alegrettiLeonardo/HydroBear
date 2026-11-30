"""Contrato de geometria de casquilho com procedencia (rodada 8, P1.1-P1.3).

Separa SUPORTE DE REGISTRO (o campo existe e foi lido) de SUPORTE CIENTIFICO (o valor tem procedencia documentada).
Nenhum campo e completado por default: valor ausente fica None com GEOMETRY_NOT_DOCUMENTED.  A topologia do dominio
hidrodinamico (sapatas, 360 periodico, 360 com linha de alimentacao) e o mapeamento para o deck do HydroBear sao
explicitos; o uso comercial so e liberado quando todos os campos hidrodinamicos tem procedencia documentada.

Referencial HydroBear (verificado na R8): rotacao no sentido de theta crescente; com a carga externa em -y (decks com
load_y > 0, reacao de apoio) a juncao horizontal A MONTANTE da carga fica em theta = 180 graus e a juncao a jusante em
theta = 0.  pad_offset_deg gira rigidamente o padrao de sulcos (sulcos centrados em offset + k*360/n).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from enum import Enum


class GeometryStatus(str, Enum):
    DOCUMENTED_MANUFACTURER_GEOMETRY = "DOCUMENTED_MANUFACTURER_GEOMETRY"
    DOCUMENTED_WEG_GEOMETRY = "DOCUMENTED_WEG_GEOMETRY"
    DERIVED_FROM_DOCUMENTED = "DERIVED_FROM_DOCUMENTED"
    ASSUMED_GEOMETRY = "ASSUMED_GEOMETRY"
    CALIBRATED_EFFECTIVE_GEOMETRY_EXPERIMENTAL = "CALIBRATED_EFFECTIVE_GEOMETRY_EXPERIMENTAL"
    GEOMETRY_NOT_DOCUMENTED = "GEOMETRY_NOT_DOCUMENTED"
    GEOMETRY_NOT_VERIFIED = "GEOMETRY_NOT_VERIFIED"


DOCUMENTED = {GeometryStatus.DOCUMENTED_MANUFACTURER_GEOMETRY, GeometryStatus.DOCUMENTED_WEG_GEOMETRY,
              GeometryStatus.DERIVED_FROM_DOCUMENTED}
# campos que determinam o filme: sem procedencia documentada, a associacao comercial fica bloqueada
HYDRODYNAMIC_FIELDS = ("journal_diameter_m", "radial_clearance_m", "active_length_m", "topology", "grooves", "feeding")


class Topology(str, Enum):
    PADS = "pads"                                   # n sapatas de arco < 360/n com sulcos entre elas
    FULL_360_PERIODIC = "full_360_periodic"         # filme continuo sem sulco
    FULL_360_FEED_LINE = "full_360_feed_line"       # filme de 360 com UMA linha de alimentacao (sulco estreito)


class FeedPosition(str, Enum):
    UPSTREAM_SPLIT = "upstream_split"               # juncao horizontal a montante da carga (theta_HB = 180)
    DOWNSTREAM_SPLIT = "downstream_split"           # juncao horizontal a jusante (theta_HB = 0)


@dataclass(frozen=True)
class Provenance:
    status: GeometryStatus
    source_document: str | None = None
    source_revision: str | None = None
    source_page: str | None = None
    note: str | None = None


@dataclass(frozen=True)
class Groove:
    center_deg_hb: float                 # centro no referencial HydroBear
    width_deg: float
    axial_fraction: float = 1.0          # 1 = sulco axial passante (unico implementado no Fortran)
    depth_m: float | None = None         # nao representado no modelo de filme (pressao prescrita)


@dataclass(frozen=True)
class ShellGeometry:
    manufacturer: str | None
    bearing_series: str | None
    bearing_size: str | None
    bearing_model: str | None
    shell_type: str | None               # codigo de furo/lubrificacao (ex.: L = cilindrico com anel solto)
    bore_profile: str | None             # cylindrical | two_lobe | three_lobe | four_lobe | tilting_pad
    lubrication_type: str | None         # loose_ring | fixed_ring | circulating | ...
    cooling_type: str | None
    journal_diameter_m: float | None
    radial_clearance_m: float | None
    nominal_length_m: float | None       # largura da casca (ex.: B1 do catalogo)
    active_length_m: float | None        # comprimento hidrodinamico ativo
    topology: Topology | None
    n_pads: int | None
    geometric_arc_deg: float | None
    grooves: tuple[Groove, ...] = ()
    feeding: FeedPosition | None = None
    split_plane: str | None = "horizontal"
    ring_geometry: dict | None = None
    provenance: dict[str, Provenance] = field(default_factory=dict)

    def status_of(self, name: str) -> GeometryStatus:
        p = self.provenance.get(name)
        return p.status if p else GeometryStatus.GEOMETRY_NOT_DOCUMENTED

    def commercial_blockers(self) -> list[str]:
        """Campos hidrodinamicos sem procedencia documentada (lista vazia = associacao comercial permitida)."""
        return [f for f in HYDRODYNAMIC_FIELDS if self.status_of(f) not in DOCUMENTED]

    def commercial_ready(self) -> bool:
        return not self.commercial_blockers()


class ShellGeometryError(ValueError):
    pass


def _pos(name: str, x) -> float:
    try:
        v = float(x)
    except (TypeError, ValueError) as exc:
        raise ShellGeometryError(f"{name}: not a number") from exc
    if not (math.isfinite(v) and v > 0):
        raise ShellGeometryError(f"{name}: must be finite and > 0")
    return v


def from_bucha_item(item: dict) -> ShellGeometry:
    """Mapeia um item do contrato rotordin.hydrodynamic-bearing-catalog.v1 (BUCHA).

    BUCHA_PROVIDER_QUALIFIED = BLOCKED (sem acesso Oracle; colunas, unidades e semantica NOT_VERIFIED): todos os campos
    entram como GEOMETRY_NOT_VERIFIED.  O contrato descreve SAPATAS (NR_PADS, VL_ANG_INI, VL_ANG_PAD); nao ha campo de
    tipo de casquilho, perfil, sulco, alimentacao nem anel - esses ficam GEOMETRY_NOT_DOCUMENTED.  VL_FOLGA e tratada
    como DIAMETRAL conforme o contrato v1 (radialClearanceM ja convertida pelo provedor), sem confirmacao com dados reais.
    """
    d = _pos("journalDiameterM", item.get("journalDiameterM"))
    b = _pos("axialLengthM", item.get("axialLengthM"))
    c = _pos("radialClearanceM", item.get("radialClearanceM"))
    if not (2 * c < d):
        raise ShellGeometryError("diametral clearance must be smaller than the diameter")
    n = item.get("numberOfPads")
    if not isinstance(n, int) or isinstance(n, bool) or n < 1:
        raise ShellGeometryError("numberOfPads must be an integer >= 1")
    arc = _pos("padArcDeg", item.get("padArcDeg"))
    if n * arc > 360.0 + 1e-9:
        raise ShellGeometryError("numberOfPads * padArcDeg exceeds 360 degrees")
    nv = Provenance(GeometryStatus.GEOMETRY_NOT_VERIFIED, "Oracle BUCHA (contrato v1)", None, None,
                    "BUCHA_PROVIDER_QUALIFIED=BLOCKED")
    nd = Provenance(GeometryStatus.GEOMETRY_NOT_DOCUMENTED, None, None, None, "campo inexistente no contrato BUCHA v1")
    prov = {k: nv for k in ("journal_diameter_m", "radial_clearance_m", "active_length_m", "topology", "geometric_arc_deg",
                            "n_pads")}
    prov.update({k: nd for k in ("grooves", "feeding", "shell_type", "bore_profile", "lubrication_type", "ring_geometry",
                                 "nominal_length_m")})
    return ShellGeometry(manufacturer=None, bearing_series=None, bearing_size=None, bearing_model=item.get("description"),
                         shell_type=None, bore_profile=None, lubrication_type=None, cooling_type=None,
                         journal_diameter_m=d, radial_clearance_m=c, nominal_length_m=None, active_length_m=b,
                         topology=Topology.PADS, n_pads=n, geometric_arc_deg=arc, grooves=(), feeding=None,
                         provenance=prov)


def renk_em_9_80_l_assumed(radial_clearance_m: float, *, feed_width_deg: float = 2.5) -> ShellGeometry:
    """EMNLB 9-80 (tipo L) com a topologia R8 de trabalho: 360 graus com UMA linha de alimentacao na juncao a montante.

    D 80 mm e B1 61,4 mm: catalogo RENK EM (RH1046, edicao 2025-11-19, p. 5).  Comprimento ativo = B1: ASSUMED (o
    comprimento hidrodinamico efetivo nao e documentado).  Topologia, sulco e alimentacao: ASSUMED_GEOMETRY (sem
    desenho do casquilho).  A folga e um dado do caso (DIN 31698 / SBCalc), registrada como DERIVED_FROM_DOCUMENTED.
    """
    em = dict(source_document="RENK Slide Bearings Type EM (RH1046)", source_revision="Edition 2025-11-19", source_page="5")
    a = Provenance(GeometryStatus.ASSUMED_GEOMETRY, note="sem desenho RENK do casquilho; topologia R8 de trabalho")
    prov = dict(journal_diameter_m=Provenance(GeometryStatus.DOCUMENTED_MANUFACTURER_GEOMETRY, **em),
                nominal_length_m=Provenance(GeometryStatus.DOCUMENTED_MANUFACTURER_GEOMETRY, **em, note="B1 = largura da casca"),
                active_length_m=Provenance(GeometryStatus.ASSUMED_GEOMETRY, note="= B1; comprimento hidrodinamico nao documentado"),
                radial_clearance_m=Provenance(GeometryStatus.DERIVED_FROM_DOCUMENTED, "DIN 31698 / SBCalc impresso"),
                shell_type=Provenance(GeometryStatus.DOCUMENTED_MANUFACTURER_GEOMETRY, **em, note="L: furo cilindrico, anel solto"),
                topology=a, grooves=a, feeding=a)
    return ShellGeometry(manufacturer="RENK", bearing_series="EM", bearing_size="9", bearing_model="EMNLB 9-80", shell_type="L",
                         bore_profile="cylindrical", lubrication_type="loose_ring", cooling_type="N",
                         journal_diameter_m=0.080, radial_clearance_m=_pos("radial_clearance_m", radial_clearance_m),
                         nominal_length_m=0.0614, active_length_m=0.0614, topology=Topology.FULL_360_FEED_LINE, n_pads=1,
                         geometric_arc_deg=360.0 - feed_width_deg,
                         grooves=(Groove(center_deg_hb=180.0, width_deg=feed_width_deg),), feeding=FeedPosition.UPSTREAM_SPLIT,
                         provenance=prov)


def to_hydrobear_bearing(g: ShellGeometry, *, ntheta: int) -> dict:
    """Valores do grupo BEARING (n_pads, pad_arc_deg, pad_offset_deg) e verificacao de alinhamento da malha.

    O sulco deve ocupar um numero PAR de celulas, e o arco um numero inteiro de celulas, para que as bordas caiam nas faces das
    celulas (mod_mesh usa a regra do centro da celula; bordas sobre centros sao ambiguas em ponto flutuante).
    """
    if g.topology is None or g.journal_diameter_m is None or g.radial_clearance_m is None or g.active_length_m is None:
        raise ShellGeometryError("incomplete geometry: diameter, clearance, active length and topology are required")
    dth = 360.0 / int(ntheta)

    def cells(x):
        return abs(x / dth - round(x / dth)) < 1e-9

    if g.topology is Topology.FULL_360_PERIODIC:
        n, arc, off = 1, 360.0, 0.0
    elif g.topology is Topology.FULL_360_FEED_LINE:
        if len(g.grooves) != 1 or g.feeding is None:
            raise ShellGeometryError("full_360_feed_line requires exactly one groove and a feed position")
        w = g.grooves[0].width_deg
        if g.grooves[0].axial_fraction != 1.0:
            raise ShellGeometryError("only axially through grooves are implemented (axial_fraction = 1)")
        n, arc = 1, 360.0 - w
        off = 180.0 if g.feeding is FeedPosition.UPSTREAM_SPLIT else 0.0
        if not (cells(w) and round(w / dth) % 2 == 0):
            raise ShellGeometryError(f"groove width {w} deg must span an even number of cells (dtheta {dth})")
    else:
        if not g.n_pads or not g.geometric_arc_deg:
            raise ShellGeometryError("pads topology requires n_pads and geometric_arc_deg")
        n, arc, off = g.n_pads, g.geometric_arc_deg, 0.0
        gap = 360.0 / n - arc
        if not (cells(arc) and cells(0.5 * gap)):
            raise ShellGeometryError(f"pad arc {arc} / groove {gap} not aligned with dtheta {dth}")
    return dict(diameter_mm=g.journal_diameter_m * 1e3, length_mm=g.active_length_m * 1e3,
                clearance_diam_mm=2e3 * g.radial_clearance_m, n_pads=n, pad_arc_deg=arc, pad_offset_deg=off,
                commercial_ready=g.commercial_ready(), commercial_blockers=g.commercial_blockers())
