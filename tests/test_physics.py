"""Physics sanity tests: every assertion is a textbook fact the model must
reproduce, not a regression snapshot."""

import math

import pytest
from fastapi.testclient import TestClient

from xraycounts.app import app
from xraycounts.physics import simulate, SimInput, distance_scale, ScaleInput
from xraycounts.physics.geometry import disc_solid_angle, self_absorption_mass


def sim(**kw):
    return simulate(SimInput(**kw))


def single_scatter(res):
    return sum(c["rate"] for c in res["channels"]
               if c["kind"] in ("elastic", "compton"))


def multi_scatter(res):
    return sum(c["rate"] for c in res["channels"]
               if c["kind"] == "multiscatter")


def test_polarization_null_horizontal_vs_vertical():
    # fully polarized beam: SINGLE scatter at theta=90 in the horizontal
    # plane is suppressed by orders of magnitude vs the vertical plane
    h = single_scatter(sim(plane="horizontal", pol_percent=100))
    v = single_scatter(sim(plane="vertical", pol_percent=100))
    assert v > 50 * h
    # fluorescence is isotropic: unchanged (same omega) to within a percent
    fh = sim(plane="horizontal")["totals"]["fluorescence"]
    fv = sim(plane="vertical")["totals"]["fluorescence"]
    assert fh == pytest.approx(fv, rel=0.01)


def test_imperfect_polarization_floods_the_null():
    # at the default 98%, the 2% vertical component dominates the SINGLE
    # scatter at the null: roughly 2% of the vertical-plane (no-null) rate
    ideal = single_scatter(sim(pol_percent=100))
    real = single_scatter(sim())                # default 98%
    vert = single_scatter(sim(plane="vertical", pol_percent=100))
    assert real > 3 * ideal
    assert real == pytest.approx(ideal + 0.02 * (vert - ideal), rel=0.1)


def test_double_scatter_fills_the_null():
    # 2nd-order scatter is NOT polarization-suppressed: it must be a large
    # fraction of the 90-degree background for a thick sample and vanish
    # for a thin one (it scales ~ areal^2)
    thick = sim()
    assert multi_scatter(thick) > 0.2 * single_scatter(thick)
    thin, thick_ms = multi_scatter(sim(thickness_um=20)), multi_scatter(thick)
    assert thin < 0.15 * thick_ms
    # quasi-isotropic: roughly plane-independent (unlike single scatter)
    mv = multi_scatter(sim(plane="vertical"))
    assert multi_scatter(thick) == pytest.approx(mv, rel=0.5)


def test_backscatter_takeoff_angle_folds():
    # past normal exit the takeoff angle is 180 - (theta - alpha), not 90
    g = sim(theta_deg=150, incident_angle_deg=30)["geometry"]
    assert g["beta_deg"] == pytest.approx(60.0)
    g = sim(theta_deg=170, incident_angle_deg=45)["geometry"]
    assert g["beta_deg"] == pytest.approx(55.0)


def test_scatter_minimized_at_90_horizontal():
    rates = {t: sim(theta_deg=t)["totals"]["scatter"] for t in (60, 90, 120)}
    assert rates[90] < rates[60] and rates[90] < rates[120]


def test_compton_below_elastic_energy():
    r = sim()
    compton = next(c for c in r["channels"] if c["kind"] == "compton")
    assert compton["energy"] < 10.0
    # Compton shift at 90 deg, 10 keV: E' = E/(1+E/511) = 9.808 keV
    assert compton["energy"] == pytest.approx(10.0 / (1 + 10.0 / 511.0), rel=1e-3)


def test_fluorescence_inverse_square():
    # vacuum path, far field: fluorescence follows the solid angle ~ 1/r^2
    f1 = sim(distance_mm=100, medium="vacuum")["totals"]["fluorescence"]
    f2 = sim(distance_mm=200, medium="vacuum")["totals"]["fluorescence"]
    assert f1 / f2 == pytest.approx(4.0, rel=0.01)


def test_only_excited_lines_appear():
    # at 10 keV Fe K (7.11 keV) is excited; at 6 keV it must not be
    labels = [c["label"] for c in sim(energy=6.0)["channels"]]
    assert not any(l.startswith("Fe K") for l in labels)
    labels10 = [c["label"] for c in sim(energy=10.0)["channels"]]
    assert any(l.startswith("Fe K") for l in labels10)


def test_thick_limit_saturates():
    thin = sim(thickness_um=10)["totals"]["fluorescence"]
    thick = sim(thickness_um=5000)["totals"]["fluorescence"]
    thicker = sim(thickness_um=50000)["totals"]["fluorescence"]
    assert thin < thick
    assert thick == pytest.approx(thicker, rel=1e-3)   # infinitely thick


def test_self_absorption_thin_limit():
    # negligible attenuation: effective areal density = rho*t/sin(alpha)
    got = self_absorption_mass(mu_in=1.0, mu_out=1.0, alpha_deg=30,
                               beta_deg=60, rho=1e-6, thickness_cm=1e-4)
    assert got == pytest.approx(1e-10 / math.sin(math.radians(30)), rel=1e-4)


def test_disc_solid_angle_far_field():
    # far field: Omega -> A/r^2
    r, a = 100.0, 0.4
    assert disc_solid_angle(r, a) == pytest.approx(math.pi * a**2 / r**2,
                                                   rel=1e-3)


def test_distance_scaling_fluor_matches_naive_in_vacuum():
    s = distance_scale(ScaleInput(medium="vacuum"))
    assert s["fluor_factor"] == pytest.approx(s["naive_inverse_square"],
                                              rel=0.01)


def test_distance_scaling_scatter_falls_faster_at_null():
    # fully polarized single scatter: backing off narrows the acceptance
    # onto the null, so it drops much faster than 1/r^2
    s = distance_scale(ScaleInput(medium="vacuum", pol_percent=100,
                                  scatter_kind="compton"))
    assert s["scatter_factor"] < 0.7 * s["naive_inverse_square"]
    assert s["ratio_change"] > 1.5
    # realistic 98% polarization: the flat 2% floor scales like 1/r^2, so
    # the effect is diluted but still directionally there
    s98 = distance_scale(ScaleInput(medium="vacuum", scatter_kind="compton"))
    assert s["scatter_factor"] < s98["scatter_factor"] \
        <= s98["naive_inverse_square"] * 1.001
    # in the vertical plane there is no null: scatter ~ 1/r^2 like fluor
    sv = distance_scale(ScaleInput(medium="vacuum", plane="vertical",
                                   scatter_kind="compton"))
    assert sv["scatter_factor"] == pytest.approx(sv["fluor_factor"], rel=0.05)
    # multiple-scatter-dominated peak (the default): quasi-isotropic, so it
    # scales like the solid angle, i.e. like fluorescence (in vacuum)
    sm = distance_scale(ScaleInput(medium="vacuum"))
    assert sm["scatter_factor"] == pytest.approx(sm["fluor_factor"],
                                                 rel=1e-3)


def test_air_shifts_ratio_vs_vacuum():
    # fluorescence (6.4 keV) is absorbed more by air than 10 keV scatter,
    # so in air the ratio improves LESS with distance than in vacuum
    air = distance_scale(ScaleInput(medium="air"))
    vac = distance_scale(ScaleInput(medium="vacuum"))
    assert air["ratio_change"] < vac["ratio_change"]


def test_spectrometer_bragg_and_solid_angle():
    from xraycounts.physics.spectrometer import (
        compute, SpecInput, bragg_angle_deg, cuts_in_range)
    # paper worked example (Sokaras 2013): Si(440) near Mn Kb -> ~84.2 deg
    assert bragg_angle_deg("Si", (4, 4, 0), 6.4905) == pytest.approx(84.2, abs=0.3)
    # canonical Fe Ka1 analyzer: Ge(440) at ~75.4 deg
    r = compute(SimInput(), SpecInput())
    assert r["in_range"] and r["bragg_deg"] == pytest.approx(75.4, abs=0.1)
    # paper: all seven 100 mm crystals collect ~0.45% of 4pi
    assert r["omega_frac_4pi"] == pytest.approx(0.0045, rel=0.05)
    # L = R sin(thetaB)
    assert r["distance_mm"] == pytest.approx(
        1000 * math.sin(math.radians(r["bragg_deg"])), rel=1e-6)
    assert r["rate_detector"] == pytest.approx(
        0.1 * r["rate_on_crystals"], rel=1e-9)
    # detector rate is a small fraction of the 4pi emission
    assert 0 < r["rate_detector"] < 1e-3 * r["rate_4pi"]


def test_spectrometer_errors_and_suggestions():
    from xraycounts.physics.spectrometer import compute, SpecInput
    # out-of-range cut suggests valid ones (Ge(440) for Fe Ka1)
    r = compute(SimInput(), SpecInput(cut="Si(111)"))
    assert not r["in_range"]
    assert any(s["cut"] == "Ge(440)" for s in r["suggestions"])
    # element not in sample / line not excited
    assert "not in the sample" in compute(SimInput(), SpecInput(element="Cu"))["error"]
    assert "not excited" in compute(SimInput(energy=6.0), SpecInput())["error"]


def test_api_simulate_and_validation():
    client = TestClient(app)
    ok = client.post("/api/simulate", json={
        "components": [{"formula": "Fe2O3", "wt": 5},
                       {"formula": "SiO2", "wt": 95}]})
    assert ok.status_code == 200
    body = ok.json()
    assert body["totals"]["fluorescence"] > 0
    assert len(body["spectrum"]["energy_kev"]) > 100
    # calculation ingredients exposed per channel (multiscatter is a depth x
    # angle integral, so it carries no single cross section)
    for c in body["channels"]:
        assert 0 < c["det_eff"] <= 1
        if c["kind"] != "multiscatter":
            assert c["xs"] > 0 and c["areal_g_cm2"] > 0

    # molarity (solution) mode: 10 mM FeCl3 in water
    molar = client.post("/api/simulate", json={
        "comp_mode": "molar", "solvent": "H2O", "density": 1.0,
        "thickness_um": 3000,
        "components": [{"formula": "FeCl3", "wt": 0.01}]})
    assert molar.status_code == 200
    els = molar.json()["sample"]["elements"]
    # 10 mmol/L x 162.2 g/mol / 1000 g/L -> FeCl3 is 0.162 wt%
    assert els["Fe"] == pytest.approx(0.01 * 55.845 / 1000, rel=0.01)
    assert els["H"] > 0.1  # solvent dominates
    # solute heavier than the solution -> 422
    bad_molar = client.post("/api/simulate", json={
        "comp_mode": "molar", "density": 1.0,
        "components": [{"formula": "FeCl3", "wt": 10}]})
    assert bad_molar.status_code == 422

    bad = client.post("/api/simulate", json={
        "components": [{"formula": "notanelement", "wt": 1}]})
    assert bad.status_code == 422

    spec = client.post("/api/simulate", json={
        "components": [{"formula": "Fe2O3", "wt": 5},
                       {"formula": "SiO2", "wt": 95}],
        "spectrometer": {"cut": "Ge(440)", "element": "Fe", "line": "Ka1",
                         "efficiency": 0.1, "medium": "helium"}})
    assert spec.status_code == 200
    assert spec.json()["spectrometer"]["rate_detector"] > 0

    scale = client.post("/api/scale", json={
        "scatter_rate_r1": 1e5, "fluor_rate_r1": 1e6})
    assert scale.status_code == 200
    assert scale.json()["ratio_change"] > 0
    # fully polarized single-scatter peak: backing off must improve the ratio
    ideal = client.post("/api/scale", json={
        "scatter_rate_r1": 1e5, "fluor_rate_r1": 1e6, "pol_percent": 100,
        "scatter_kind": "compton"})
    assert ideal.json()["ratio_change"] > 1
