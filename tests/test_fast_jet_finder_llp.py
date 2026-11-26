"""Tests for the LLP additions to FastJetFinder: ChargedPTPV and RemoveDispTracks."""

import pytest
from .conftest import build_config, make_candidate

# transverse position (mm) of the calorimeter face, as set by ParticlePropagator in Position
CALO_RADIUS_MM = 1290.0


def make_module_config(**extra):
    return build_config(
        "FastJetFinder",
        {
            "InputArray": "Delphes/inputParticles",
            "OutputArray": "jets",
            "JetAlgorithm": 6,
            "ParameterR": 0.5,
            "JetPTMin": 5.0,
        },
        **extra,
    )


def run_jet_test(run_generic, config, particles):
    """particles: (pt, eta, phi, charge, vertex_r_mm)"""

    def setup(module, factory):
        input_array = module.ExportArray("inputParticles")
        for pt, eta, phi, charge, vertex_r in particles:
            c = make_candidate(factory, pt, eta, phi, pid=211, charge=charge)
            # mimic a propagated track: production vertex in InitialPosition,
            # calorimeter entry point in Position
            c.InitialPosition.SetXYZT(vertex_r, 0.0, 0.0, 0.0)
            c.Position.SetXYZT(CALO_RADIUS_MM, 0.0, 0.0, 0.0)
            input_array.Add(c)

    return run_generic(config, setup=setup, outputs=("TestModule/jets",))


# two prompt charged, one displaced charged (10 mm), one neutral
PARTICLES = [
    (20.0, 0.0, 0.0, 1, 0.0),
    (15.0, 0.1, 0.0, -1, 1.0),
    (25.0, 0.2, 0.0, 1, 10.0),
    (10.0, 0.05, 0.05, 0, 0.0),
]


def test_charged_pt_pv_uses_production_vertex(run_generic):
    jets = run_jet_test(run_generic, make_module_config(), PARTICLES)
    assert jets.GetEntries() == 1
    # only the two prompt charged constituents (r < 4 mm) are counted
    assert jets.At(0).ChargedPTPV == pytest.approx(35.0, rel=1e-6)


def test_charged_pt_pv_max_pv_dist(run_generic):
    jets = run_jet_test(run_generic, make_module_config(MaxPVDist=20.0), PARTICLES)
    assert jets.At(0).ChargedPTPV == pytest.approx(60.0, rel=1e-6)


def test_remove_disp_tracks_off_by_default(run_generic):
    jets = run_jet_test(run_generic, make_module_config(), PARTICLES)
    assert jets.At(0).GetCandidates().GetEntries() == 4


def test_remove_disp_tracks(run_generic):
    jets = run_jet_test(run_generic, make_module_config(RemoveDispTracks=True), PARTICLES)
    assert jets.GetEntries() == 1
    jet = jets.At(0)
    constituents = jet.GetCandidates()
    # displaced charged track removed; prompt charged and neutral kept
    assert constituents.GetEntries() == 3
    assert jet.Momentum.Pt() == pytest.approx(45.0, rel=1e-2)
    # user indices still point to the right input candidates after skipping one
    pts = sorted(round(constituents.At(i).Momentum.Pt(), 3) for i in range(constituents.GetEntries()))
    assert pts == [10.0, 15.0, 20.0]


def test_remove_disp_tracks_threshold(run_generic):
    jets = run_jet_test(run_generic, make_module_config(RemoveDispTracks=True, MaxTrackRDV=0.5), PARTICLES)
    # the 1 mm track is now also removed
    assert jets.At(0).GetCandidates().GetEntries() == 2
