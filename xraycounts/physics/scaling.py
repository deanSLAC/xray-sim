"""Grounded distance extrapolation: measured counts at r1 -> predicted at r2.

Given a MEASURED scatter rate and fluorescence rate at distance r1 (e.g.
50 mm, 90 deg), predict both at r2 (e.g. 150 mm) without knowing the sample:

  fluorescence — isotropic, so it scales as the geometric solid angle of the
      detector disc (exact, not small-angle 1/r^2) times the change in
      air-path transmission at the line energy.

  scatter — NOT isotropic near the 90-degree polarization null: what the
      detector sees is the acceptance integral of the polarization factor
      P(theta, phi), which grows faster than Omega as the detector gets
      closer (the acceptance wings climb out of the null). We integrate
      P over the same footprint x disc acceptance used by the forward model.
      P is composition-independent (form-factor variation across the
      acceptance is negligible), so no sample knowledge is needed.

Both channels also pick up exp(-mu_medium * (r2 - r1)) at their own energy —
fluorescence sits lower in energy than scatter, so in air the ratio shifts
with distance; in He/vacuum it barely moves.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import xraylib as xl

from .geometry import acceptance, disc_solid_angle
from .materials import medium_mu_lin


@dataclass
class ScaleInput:
    scatter_rate_r1: float = 1e5       # measured, ph/s (or any unit)
    fluor_rate_r1: float = 1e5
    r1_mm: float = 50.0
    r2_mm: float = 150.0
    energy: float = 10.0               # incident beam energy, keV
    fluor_energy: float = 6.4          # analyte line energy, keV
    scatter_kind: str = "multiple"     # what dominates the scatter peak:
                                       # multiple | compton | elastic
    theta_deg: float = 90.0
    plane: str = "horizontal"
    det_diameter_mm: float = 8.0
    footprint_mm: float = 1.0          # beam footprint along the beam
    medium: str = "air"
    pol_percent: float = 98.0          # % of intensity polarized horizontally


def _polarization_weight(kind: str, energy: float, acc,
                         pol_frac: float) -> float:
    """Acceptance integral of the scatter kernel (arb. norm), for a beam
    with pol_frac of its intensity polarized along x and the rest along y.
    kind "multiple": doubly-scattered photons are emitted quasi-
    isotropically, so the kernel is flat — the factor reduces to the
    geometric solid angle (same scaling as fluorescence)."""
    if kind == "multiple":
        return acc.omega_total
    fn = (lambda t, p: xl.DCSP_Thoms(t, p)) if kind == "elastic" \
        else (lambda t, p: xl.DCSP_KN(energy, t, p))
    half_pi = math.pi / 2
    vals = np.array([pol_frac * fn(float(t), float(p)) +
                     (1.0 - pol_frac) * fn(float(t), float(p) + half_pi)
                     for t, p in zip(acc.theta, acc.phi)])
    return float((vals * acc.domega).sum())


def distance_scale(inp: ScaleInput) -> dict:
    phi = 0.0 if inp.plane == "horizontal" else 90.0
    det_r = inp.det_diameter_mm / 20.0
    fp = inp.footprint_mm / 10.0

    out = {}
    factors = {}
    for tag, r_mm in (("r1", inp.r1_mm), ("r2", inp.r2_mm)):
        r_cm = r_mm / 10.0
        acc = acceptance(inp.theta_deg, phi, r_cm, det_r, fp)
        omega = disc_solid_angle(r_cm, det_r)
        pol = _polarization_weight(inp.scatter_kind, inp.energy, acc,
                                   inp.pol_percent / 100.0)
        t_sc = math.exp(-medium_mu_lin(inp.medium, inp.energy) * r_cm)
        t_fl = math.exp(-medium_mu_lin(inp.medium, inp.fluor_energy) * r_cm)
        factors[tag] = {"omega": omega, "pol": pol, "t_sc": t_sc, "t_fl": t_fl}
        out[f"omega_{tag}_sr"] = omega

    f1, f2 = factors["r1"], factors["r2"]
    scatter_factor = (f2["pol"] / f1["pol"]) * (f2["t_sc"] / f1["t_sc"])
    fluor_factor = (f2["omega"] / f1["omega"]) * (f2["t_fl"] / f1["t_fl"])
    naive = (inp.r1_mm / inp.r2_mm) ** 2

    s2 = inp.scatter_rate_r1 * scatter_factor
    fl2 = inp.fluor_rate_r1 * fluor_factor
    ratio1 = (inp.fluor_rate_r1 / inp.scatter_rate_r1
              if inp.scatter_rate_r1 > 0 else None)
    ratio2 = fl2 / s2 if s2 > 0 else None

    out.update({
        "scatter_rate_r2": s2,
        "fluor_rate_r2": fl2,
        "scatter_factor": scatter_factor,
        "fluor_factor": fluor_factor,
        "naive_inverse_square": naive,
        "ratio_r1": ratio1,
        "ratio_r2": ratio2,
        "ratio_change": (ratio2 / ratio1 if ratio1 else None),
        "air_transmission": {
            "scatter_r1": f1["t_sc"], "scatter_r2": f2["t_sc"],
            "fluor_r1": f1["t_fl"], "fluor_r2": f2["t_fl"],
        },
        "notes": [
            "Scatter factor uses the acceptance-integrated polarization "
            "kernel: near the 90-degree null it deviates from 1/r^2 "
            "(closer = disproportionately more scatter).",
            "Fluorescence factor is the exact disc solid-angle ratio "
            "(times medium transmission at the line energy).",
        ],
    })
    return out
