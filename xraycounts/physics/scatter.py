"""Elastic (Rayleigh) and inelastic (Compton) scatter channels.

Uses xraylib's polarized mass differential cross sections DCSP_Rayl and
DCSP_Compt (cm2/g/sr; Hubbell 1975 form factors / incoherent scattering
functions on top of the polarized Thomson / Klein-Nishina kernels), averaged
over the sampled angular acceptance. This is what makes the 90-degree
horizontal geometry come out right: the on-axis polarization null is real,
and the measured scatter is set by the acceptance wings.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import xraylib as xl

from .geometry import Acceptance, self_absorption_mass
from .materials import Sample, medium_mu_lin


@dataclass
class ScatterResult:
    elastic_rate: float          # ph/s into the detector, at E0
    compton_rate: float          # ph/s, at compton_energy (acceptance mean)
    compton_energy: float        # keV at the nominal detector center angle
    elastic_xs_mean: float       # acceptance-averaged dsigma/dOmega (cm2/g/sr)
    compton_xs_mean: float
    elastic_areal: float         # Sherman effective areal density (g/cm2)
    compton_areal: float
    elastic_t: float             # flight-path medium transmission
    compton_t: float


HALF_PI = math.pi / 2


def _mean_dcs(sample: Sample, energy: float, acc: Acceptance, kind: str,
              pol_frac: float) -> float:
    """Acceptance integral of the mass DCS (cm2/g): sum(DCS * dOmega).

    Partial polarization is an incoherent mix: pol_frac of the intensity has
    E along x (horizontal), the rest along y — the same kernel evaluated at
    phi and phi+90deg. The unpolarized fraction is what floods the 90-degree
    horizontal null in real beamlines.
    """
    fn = xl.DCSP_Rayl if kind == "rayl" else xl.DCSP_Compt
    total = 0.0
    for z, w in sample.weight_fractions.items():
        vals = np.fromiter(
            (pol_frac * fn(z, energy, float(t), float(p)) +
             (1.0 - pol_frac) * fn(z, energy, float(t), float(p) + HALF_PI)
             for t, p in zip(acc.theta, acc.phi)),
            dtype=float, count=len(acc.theta))
        total += w * float((vals * acc.domega).sum())
    return total


def scatter_rates(flux: float, energy: float, sample: Sample,
                  acc: Acceptance, alpha_deg: float, beta_deg: float,
                  theta_deg: float, medium: str,
                  pol_frac: float = 0.98) -> ScatterResult:
    """Count rates for the two scatter channels into the sampled acceptance."""
    e_compton = xl.ComptonEnergy(energy, math.radians(theta_deg))

    # integral of DCS over acceptance (cm2/g); mean DCS = integral / Omega
    int_rayl = _mean_dcs(sample, energy, acc, "rayl", pol_frac)
    int_compt = _mean_dcs(sample, energy, acc, "compt", pol_frac)

    # self-absorption: outgoing at E0 (elastic) / E' (Compton)
    mu_in = sample.mu(energy)
    sa_el = self_absorption_mass(mu_in, sample.mu(energy), alpha_deg,
                                 beta_deg, sample.density, sample.thickness_cm)
    sa_co = self_absorption_mass(mu_in, sample.mu(e_compton), alpha_deg,
                                 beta_deg, sample.density, sample.thickness_cm)

    # medium attenuation over the mean flight path of the acceptance
    path = float(np.average(acc.path_cm, weights=acc.domega))
    t_el = math.exp(-medium_mu_lin(medium, energy) * path)
    t_co = math.exp(-medium_mu_lin(medium, e_compton) * path)

    # rate = flux [ph/s] x integral(DCS dOmega) [cm2/g] x areal density [g/cm2]
    elastic = flux * int_rayl * sa_el * t_el
    compton = flux * int_compt * sa_co * t_co
    return ScatterResult(
        elastic_rate=elastic, compton_rate=compton, compton_energy=e_compton,
        elastic_xs_mean=int_rayl / acc.omega_total if acc.omega_total else 0.0,
        compton_xs_mean=int_compt / acc.omega_total if acc.omega_total else 0.0,
        elastic_areal=sa_el, compton_areal=sa_co,
        elastic_t=t_el, compton_t=t_co)
