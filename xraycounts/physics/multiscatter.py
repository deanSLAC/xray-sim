"""Second-order (double) scattering inside the sample.

WHY: at theta = 90 deg in the polarization plane, SINGLE scatter is
suppressed by the polarization factor — but a photon that first scatters
anywhere in the sample (any angle: no suppression on the integral) emerges
direction- and polarization-randomized, and its SECOND scatter toward the
detector is not suppressed at all. For mm-thick low-Z samples the
first-collision probability is tens of percent, so this second-order term
rivals or exceeds single scatter in the measured 90-degree background.

References (see REFERENCES.md for the full list):
  - Vincze, Janssens, Adams, Rivers & Jones, Spectrochim. Acta B 50, 127
    (1995) — polarized MC; single scattering alone does not reproduce the
    measured scatter, multiple scattering must be tracked.
  - Fernandez, X-Ray Spectrom. 18, 271 (1989); Fernandez, Hubbell, Hanson
    & Spencer, Radiat. Phys. Chem. 41, 579 (1993); Fernandez & Scot,
    Appl. Radiat. Isot. 70, 550 (2012) — the deterministic order-by-order
    (Neumann series) transport treatment implemented here, incl. the
    depolarization-after-first-scatter approximation.
  - Schoonjans et al., Spectrochim. Acta B 70, 10 (2012) — XMI-MSIM,
    the full multiple-interaction MC benchmark (agreement of 2nd-order
    deterministic estimates with full MC is typically 10-20%).

WHAT: a deterministic estimate of the 2nd term of the Neumann (multiple-
collision) series of the transport equation:

  R2 = flux * sum over first-scatter depth z1 (beam-attenuated) and
       direction Omega1 (POLARIZED Rayleigh+Compton DCS) of
         [areal density to next collision along the escape chord]
       x [UNPOLARIZED Rayleigh+Compton DCS from Omega1 into the detector]
       x Omega_det x exit attenuation x flight-path transmission

Approximations (each is noted in the API output):
  - series truncated at 2nd order: 3rd+ orders add roughly another factor
    of the per-leg collision probability (~10-30% for mm low-Z slabs);
  - polarization correlation is dropped after the first scatter
    (unpolarized kernels for the second event) — the standard first-order
    depolarization treatment (Fernandez et al. 1993); Rayleigh-Rayleigh
    chains retain some correlation, so this is a mild overestimate of
    those chains at exactly 90 deg;
  - the second interaction is placed at the first-scatter depth for the
    exit-attenuation factor (positions along the chord are integrated for
    the collision probability itself);
  - the slab is treated as laterally infinite with a 1 cm chord cap.

Energies are bookkept per chain (RR at E0; RC/CR/CC at the appropriately
shifted Compton energies), so the result splits into an "elastic band"
(E ~ E0) and a "Compton band" contribution for the spectrum display.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import xraylib as xl

from .materials import Sample, medium_mu_lin

CHORD_CAP_CM = 1.0        # lateral escape cap for near-parallel chords
N_DEPTH = 8
N_THETA1, N_PHI1 = 10, 12


@dataclass
class MultiScatterResult:
    elastic_band: float       # ph/s at ~E0 (Rayleigh-Rayleigh chain)
    compton_band: float       # ph/s in the Compton band (chains with >= 1 C)
    compton_energy: float     # flux-weighted mean energy of the C band, keV
    p_first: float            # first-collision (scatter) probability
    approximations: list


def _mu_factory(sample: Sample):
    memo = {}
    def mu(kind: str, e: float) -> float:
        key = (kind, round(e, 4))
        if key not in memo:
            fn = {"rayl": xl.CS_Rayl, "compt": xl.CS_Compt,
                  "tot": xl.CS_Total}[kind]
            memo[key] = sum(w * fn(z, e)
                            for z, w in sample.weight_fractions.items())
        return memo[key]
    return mu


def double_scatter(flux: float, energy: float, sample: Sample,
                   alpha_deg: float, theta_deg: float, phi_deg: float,
                   omega_det: float, distance_cm: float, medium: str,
                   pol_frac: float) -> MultiScatterResult:
    rho, t = sample.density, sample.thickness_cm
    a = math.radians(alpha_deg)
    th, ph = math.radians(theta_deg), math.radians(phi_deg)
    # beam along +z, polarization along +x; outward slab normal tilted so
    # the beam meets the surface at grazing angle alpha, with the normal in
    # the DETECTION plane (same re-tilt convention as the single-scatter
    # model), facing the detector side
    omega_d = np.array([math.sin(th) * math.cos(ph),
                        math.sin(th) * math.sin(ph), math.cos(th)])
    t_hat = np.array([math.cos(ph), math.sin(ph), 0.0])
    n_hat = math.cos(a) * t_hat + np.array([0.0, 0.0, -math.sin(a)])
    sin_beta = max(float(omega_d @ n_hat), 0.09)   # exit angle to detector

    mu = _mu_factory(sample)
    mu0 = mu("tot", energy)
    mu_s0 = mu("rayl", energy) + mu("compt", energy)

    # depth grid along the beam (midpoint rule on the attenuated path)
    path_tot = t / math.sin(a)
    ls = (np.arange(N_DEPTH) + 0.5) * path_tot / N_DEPTH
    seg_areal = np.exp(-mu0 * rho * ls) * rho * (path_tot / N_DEPTH)  # g/cm2
    depths = ls * math.sin(a)
    p_first = float(1.0 - math.exp(-mu_s0 * rho * path_tot))

    # first-scatter direction grid (midpoint in cos(theta1), uniform phi1)
    cts = -1.0 + (np.arange(N_THETA1) + 0.5) * 2.0 / N_THETA1
    phis = (np.arange(N_PHI1) + 0.5) * 2.0 * math.pi / N_PHI1
    d_omega1 = (2.0 / N_THETA1) * (2.0 * math.pi / N_PHI1)

    elems = list(sample.weight_fractions.items())
    e_c90 = xl.ComptonEnergy(energy, th)   # display anchor for the C band

    elastic_band = 0.0
    compton_sum, compton_e_sum = 0.0, 0.0
    for ct in cts:
        th1 = math.acos(ct)
        st = math.sin(th1)
        for p1 in phis:
            omega1 = np.array([st * math.cos(p1), st * math.sin(p1), ct])
            # polarized first-scatter kernels (incoherent H/V mix)
            dcs_r1 = sum(w * (pol_frac * xl.DCSP_Rayl(z, energy, th1, p1) +
                              (1 - pol_frac) * xl.DCSP_Rayl(z, energy, th1,
                                                            p1 + math.pi / 2))
                         for z, w in elems)
            dcs_c1 = sum(w * (pol_frac * xl.DCSP_Compt(z, energy, th1, p1) +
                              (1 - pol_frac) * xl.DCSP_Compt(z, energy, th1,
                                                             p1 + math.pi / 2))
                         for z, w in elems)
            e_after_c = xl.ComptonEnergy(energy, th1)

            # angle between first-scatter direction and the detector
            cpsi = float(np.clip(omega1 @ omega_d, -1.0, 1.0))
            psi = math.acos(cpsi)

            # per-branch second-scatter kernels (depth-independent)
            branches = []      # (dcs1, e1, [(dcs2, e2, mu_at_e2, t_path)])
            for dcs1, e1 in ((dcs_r1, energy), (dcs_c1, e_after_c)):
                if dcs1 <= 0.0:
                    continue
                seconds = []
                for kind2 in ("rayl", "compt"):
                    dcs2 = sum(w * (xl.DCS_Rayl(z, e1, psi)
                                    if kind2 == "rayl"
                                    else xl.DCS_Compt(z, e1, psi))
                               for z, w in elems)
                    e2 = e1 if kind2 == "rayl" else xl.ComptonEnergy(e1, psi)
                    t_path = math.exp(-medium_mu_lin(medium, e2) *
                                      distance_cm)
                    elastic_chain = (e1 == energy and kind2 == "rayl")
                    seconds.append((dcs2, e2, mu("tot", e2), t_path,
                                    elastic_chain))
                branches.append((dcs1, mu("tot", e1), seconds))

            # depth-resolved: chord to escape along omega1, collision areal
            comp = float(omega1 @ n_hat)      # >0 exits front face
            for areal1, z1 in zip(seg_areal, depths):
                if comp > 1e-6:
                    chord = z1 / comp
                elif comp < -1e-6:
                    chord = (t - z1) / (-comp)
                else:
                    chord = CHORD_CAP_CM
                chord = min(chord, CHORD_CAP_CM)

                for dcs1, mu1, seconds in branches:
                    areal2 = (1.0 - math.exp(-mu1 * rho * chord)) / mu1
                    if areal2 <= 0.0:
                        continue
                    base = flux * areal1 * dcs1 * d_omega1 * areal2 * omega_det
                    for dcs2, e2, mu2, t_path, elastic_chain in seconds:
                        r = base * dcs2 * t_path * \
                            math.exp(-mu2 * rho * z1 / sin_beta)
                        if elastic_chain:
                            elastic_band += r
                        else:
                            compton_sum += r
                            compton_e_sum += r * e2

    return MultiScatterResult(
        elastic_band=elastic_band,
        compton_band=compton_sum,
        compton_energy=(compton_e_sum / compton_sum
                        if compton_sum > 0 else e_c90),
        p_first=p_first,
        approximations=[
            "2nd order only (3rd+ adds ~ the per-leg collision probability)",
            "polarization correlation dropped after the first scatter",
            "exit attenuation evaluated at the first-scatter depth",
            f"escape chords capped at {CHORD_CAP_CM:g} cm laterally",
        ])
