"""Testes do contrato de geometria de casquilho (R8). Fixtures BUCHA SINTETICAS (sem Oracle)."""
import pytest

from integration.shell_geometry import (FeedPosition, GeometryStatus, ShellGeometryError, Topology, from_bucha_item,
                                        renk_em_9_80_l_assumed, to_hydrobear_bearing)

SYNTH = {"recordId": None, "description": "Exemplo sintetico", "journalDiameterMm": 100.0, "axialLengthMm": 80.0,
         "numberOfPads": 5, "initialAngleDeg": 0.0, "padArcDeg": 60.0, "radialClearanceMm": 0.0605, "offset": 0.5,
         "preloadRaw": 0.2, "journalDiameterM": 0.1, "axialLengthM": 0.08, "radialClearanceM": 0.0000605}


def test_bucha_synthetic_maps_as_not_verified_and_blocks_commercial():
    g = from_bucha_item(SYNTH)
    assert g.journal_diameter_m == 0.1 and g.active_length_m == 0.08 and g.radial_clearance_m == 0.0000605
    assert g.topology is Topology.PADS and g.n_pads == 5 and g.geometric_arc_deg == 60.0
    assert g.status_of("journal_diameter_m") is GeometryStatus.GEOMETRY_NOT_VERIFIED
    assert g.status_of("grooves") is GeometryStatus.GEOMETRY_NOT_DOCUMENTED
    assert g.status_of("feeding") is GeometryStatus.GEOMETRY_NOT_DOCUMENTED
    assert not g.commercial_ready()
    assert set(g.commercial_blockers()) == {"journal_diameter_m", "radial_clearance_m", "active_length_m", "topology", "grooves", "feeding"}


@pytest.mark.parametrize("bad", [dict(radialClearanceM=0.06), dict(numberOfPads=0), dict(numberOfPads=True),
                                 dict(padArcDeg=90.0), dict(journalDiameterM=float("nan")), dict(axialLengthM=-1.0)])
def test_bucha_rejects_inconsistent_rows(bad):
    with pytest.raises(ShellGeometryError):
        from_bucha_item({**SYNTH, **bad})


def test_renk_em_l_assumed_topology_is_not_commercial():
    g = renk_em_9_80_l_assumed(0.07125e-3)
    assert g.status_of("journal_diameter_m") is GeometryStatus.DOCUMENTED_MANUFACTURER_GEOMETRY
    assert g.status_of("nominal_length_m") is GeometryStatus.DOCUMENTED_MANUFACTURER_GEOMETRY
    assert g.status_of("active_length_m") is GeometryStatus.ASSUMED_GEOMETRY
    assert g.status_of("topology") is GeometryStatus.ASSUMED_GEOMETRY
    assert g.feeding is FeedPosition.UPSTREAM_SPLIT
    assert not g.commercial_ready() and "topology" in g.commercial_blockers()


def test_feed_line_maps_to_upstream_offset_and_checks_alignment():
    g = renk_em_9_80_l_assumed(0.07125e-3, feed_width_deg=2.5)
    d = to_hydrobear_bearing(g, ntheta=288)
    assert (d["n_pads"], d["pad_arc_deg"], d["pad_offset_deg"]) == (1, 357.5, 180.0)
    assert d["clearance_diam_mm"] == pytest.approx(0.1425)
    with pytest.raises(ShellGeometryError):
        to_hydrobear_bearing(g, ntheta=144)        # 2,5 graus = 1 celula: borda sobre centro de celula


def test_pads_alignment_rule_matches_r7_mesh_for():
    g = from_bucha_item({**SYNTH, "numberOfPads": 2, "padArcDeg": 177.5})
    assert to_hydrobear_bearing(g, ntheta=288)["pad_arc_deg"] == 177.5
    with pytest.raises(ShellGeometryError):
        to_hydrobear_bearing(g, ntheta=144)
