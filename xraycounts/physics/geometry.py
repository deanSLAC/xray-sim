"""Detector/sample geometry: solid angle, acceptance sampling, self-absorption.

The scatter channels need real angular integration: at the standard
theta=90, horizontal-plane geometry the single-point polarization factor is
exactly zero, and what a detector actually measures is set by the angular
acceptance — the finite detector disc AND the extended beam footprint on the
sample. We therefore integrate over (footprint point) x (detector-disc point)
pairs; each pair contributes its own theta, phi, r and effective solid angle.

Coordinates (see physics/__init__): beam +z, polarization x (horizontal),
detector center in the plane selected by phi at polar angle theta, distance r
from the interaction point.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np


def disc_solid_angle(distance_cm: float, radius_cm: float) -> float:
    """Exact on-axis solid angle (sr) of a disc facing the source."""
    return 2.0 * math.pi * (1.0 - distance_cm /
                            math.hypot(distance_cm, radius_cm))


@dataclass
class Acceptance:
    """Sampled angular acceptance: arrays over footprint x detector grid."""
    theta: np.ndarray      # polar angle from beam (rad), per sample point
    phi: np.ndarray        # azimuth from polarization direction (rad)
    domega: np.ndarray     # effective solid angle weight (sr), per point
    path_cm: np.ndarray    # sample-point -> detector-point distance (cm)
    omega_total: float     # sum of domega (sr) — geometric solid angle


def detector_grid(radius_cm: float, n_rings: int = 8, n_az: int = 16):
    """Area-weighted polar grid on the detector disc (local 2D coords)."""
    pts, wts = [(0.0, 0.0)], [1.0]  # center point weights ring area below
    # equal-area rings: ring i covers radii [ri, ri+1], sample at area centroid
    edges = radius_cm * np.sqrt(np.linspace(0.0, 1.0, n_rings + 1))
    area = math.pi * radius_cm ** 2
    wts = [math.pi * edges[1] ** 2 / area]
    for i in range(1, n_rings):
        r_mid = math.sqrt(0.5 * (edges[i] ** 2 + edges[i + 1] ** 2))
        ring_w = math.pi * (edges[i + 1] ** 2 - edges[i] ** 2) / area / n_az
        for k in range(n_az):
            a = 2 * math.pi * (k + 0.5 * (i % 2)) / n_az
            pts.append((r_mid * math.cos(a), r_mid * math.sin(a)))
            wts.append(ring_w)
    return np.array(pts), np.array(wts)


def acceptance(theta_deg: float, phi_deg: float, distance_cm: float,
               det_radius_cm: float, footprint_cm: float,
               n_footprint: int = 21) -> Acceptance:
    """Sample the angular acceptance of a disc detector.

    footprint_cm: illuminated length of the sample along the beam (z). Points
    are spread uniformly over it (a slit-defined footprint is near-uniform).
    """
    th, ph = math.radians(theta_deg), math.radians(phi_deg)
    # detector center and its orthonormal in-plane basis (disc faces the IP)
    n_hat = np.array([math.sin(th) * math.cos(ph),
                      math.sin(th) * math.sin(ph),
                      math.cos(th)])
    center = distance_cm * n_hat
    # basis vectors spanning the disc plane
    helper = np.array([0.0, 0.0, 1.0])
    if abs(n_hat[2]) > 0.9:
        helper = np.array([1.0, 0.0, 0.0])
    u = np.cross(n_hat, helper); u /= np.linalg.norm(u)
    v = np.cross(n_hat, u)

    dpts, dwts = detector_grid(det_radius_cm)
    det_xyz = center[None, :] + dpts[:, 0:1] * u[None, :] + dpts[:, 1:2] * v[None, :]
    det_area = math.pi * det_radius_cm ** 2

    if footprint_cm > 0 and n_footprint > 1:
        zs = np.linspace(-footprint_cm / 2, footprint_cm / 2, n_footprint)
    else:
        zs = np.array([0.0])
    src = np.zeros((len(zs), 3)); src[:, 2] = zs
    fw = np.full(len(zs), 1.0 / len(zs))

    # pairwise vectors source-point -> detector-point
    vec = det_xyz[None, :, :] - src[:, None, :]        # (nf, nd, 3)
    dist = np.linalg.norm(vec, axis=2)
    vhat = vec / dist[..., None]
    cos_incl = np.clip(vhat @ n_hat, 0.0, 1.0)          # disc inclination
    theta_eff = np.arccos(np.clip(vhat[..., 2], -1.0, 1.0))
    phi_eff = np.arctan2(vhat[..., 1], vhat[..., 0])
    # per-pair solid angle: (patch area * cos incl / dist^2), patch = wt*A
    domega = (dwts[None, :] * det_area) * cos_incl / dist ** 2
    domega = domega * fw[:, None]                       # footprint average

    return Acceptance(theta=theta_eff.ravel(), phi=phi_eff.ravel(),
                      domega=domega.ravel(), path_cm=dist.ravel(),
                      omega_total=float(domega.sum()))


def self_absorption_mass(mu_in: float, mu_out: float, alpha_deg: float,
                         beta_deg: float, rho: float,
                         thickness_cm: float) -> float:
    """Effective areal density (g/cm2) seen by an emission channel.

    Slab sample, beam in at grazing angle alpha to the surface, emission out
    at beta (reflection geometry). Interactions happen along the beam path
    (dl = dz/sin alpha), attenuated in and out (Sherman 1955):
        integral = (1/sin alpha) * (1 - exp(-chi*rho*t)) / chi,
        chi = mu_in/sin(alpha) + mu_out/sin(beta)   [cm2/g]
    Thin limit -> rho*t/sin(alpha) (just the beam path through the slab);
    thick limit -> 1/(mu_in + mu_out*sin(alpha)/sin(beta)).
    """
    sa = math.sin(math.radians(alpha_deg))
    sb = math.sin(math.radians(beta_deg))
    if sa <= 0 or sb <= 0:
        raise ValueError("incident and takeoff angles must be in (0, 90]")
    chi = mu_in / sa + mu_out / sb
    x = chi * rho * thickness_cm
    if x > 50:
        return 1.0 / (sa * chi)
    return (1.0 - math.exp(-x)) / (sa * chi)
