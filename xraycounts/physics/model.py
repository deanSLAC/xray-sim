"""Top-level simulation: inputs -> per-channel rates + synthetic spectrum."""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
import xraylib as xl

from .fluorescence import fluorescence_lines, excited_edges
from .geometry import acceptance, disc_solid_angle
from .materials import parse_components, medium_transmission, element_symbol
from .multiscatter import double_scatter
from .scatter import scatter_rates

RHO_BE, RHO_SI = 1.848, 2.329  # g/cm3


@dataclass
class SimInput:
    flux: float = 1e12                 # ph/s on the sample
    energy: float = 10.0               # keV, monochromatic
    components: list = field(default_factory=lambda: [("Fe2O3", 0.05),
                                                      ("SiO2", 0.95)])
    density: float = 2.6               # g/cm3
    thickness_um: float = 1000.0
    incident_angle_deg: float = 45.0   # beam to sample surface
    theta_deg: float = 90.0            # detector polar angle from beam
    plane: str = "horizontal"          # horizontal (phi=0) | vertical (phi=90)
    distance_mm: float = 50.0          # sample -> detector
    det_diameter_mm: float = 8.0       # active disc (~50 mm2 SDD)
    medium: str = "air"                # air | helium | vacuum
    beam_v_mm: float = 0.5             # vertical beam size (sets footprint
                                       # along beam via incident angle)
    pol_percent: float = 98.0          # % of intensity polarized horizontally
    be_window_um: float = 12.5
    si_thickness_um: float = 500.0
    fwhm_mn_ka_ev: float = 140.0       # detector resolution at 5.9 keV


def detector_efficiency(energy: float, be_um: float, si_um: float) -> float:
    """Be window transmission x Si photoabsorption fraction."""
    t_be = math.exp(-xl.CS_Total(4, energy) * RHO_BE * be_um * 1e-4)
    a_si = 1.0 - math.exp(-xl.CS_Photo(14, energy) * RHO_SI * si_um * 1e-4)
    return t_be * a_si


def _fwhm_kev(energy: float, fwhm_mn_ka_ev: float) -> float:
    """SDD resolution model: electronic noise (+) Fano broadening."""
    fano, eps = 0.115, 3.85e-3  # Si, eps in keV/pair
    sig_ref2 = (fwhm_mn_ka_ev / 1000.0 / 2.3548) ** 2
    noise2 = max(sig_ref2 - fano * eps * 5.895, 0.0)
    return 2.3548 * math.sqrt(noise2 + fano * eps * energy)


def simulate(inp: SimInput) -> dict:
    sample = parse_components(inp.components, inp.density, inp.thickness_um)
    phi_deg = 0.0 if inp.plane == "horizontal" else 90.0
    alpha = inp.incident_angle_deg
    # reflection geometry, sample tilted so its normal lies in the detection
    # plane (horizontal or vertical): takeoff angle from the surface is
    # theta - alpha (45/45 at the defaults); past normal exit (backscatter,
    # theta - alpha > 90) the angle folds back as 180 - (theta - alpha)
    beta = inp.theta_deg - alpha
    if beta > 90.0:
        beta = 180.0 - beta
    if beta <= 0.0:
        beta = 5.0                         # clamp degenerate grazing exit

    dist_cm = inp.distance_mm / 10.0
    det_r_cm = inp.det_diameter_mm / 20.0
    footprint_cm = (inp.beam_v_mm / 10.0) / math.sin(math.radians(alpha))

    acc = acceptance(inp.theta_deg, phi_deg, dist_cm, det_r_cm, footprint_cm)
    omega = disc_solid_angle(dist_cm, det_r_cm)

    sc = scatter_rates(inp.flux, inp.energy, sample, acc, alpha, beta,
                       inp.theta_deg, inp.medium,
                       pol_frac=inp.pol_percent / 100.0)
    ms = double_scatter(inp.flux, inp.energy, sample, alpha, inp.theta_deg,
                        phi_deg, omega, dist_cm, inp.medium,
                        inp.pol_percent / 100.0)
    lines = fluorescence_lines(inp.flux, inp.energy, sample, omega,
                               alpha, beta, dist_cm, inp.medium)

    eff = lambda e: detector_efficiency(e, inp.be_window_um,
                                        inp.si_thickness_um)
    # each channel carries its calculation ingredients so the UI can show
    # rate = flux x sigma x areal density x (Omega term) x T_path x eff
    channels = [{
        "kind": "elastic", "label": "elastic (Rayleigh)",
        "energy": inp.energy, "rate": sc.elastic_rate * eff(inp.energy),
        "xs": sc.elastic_xs_mean, "xs_units": "cm2/g/sr",
        "areal_g_cm2": sc.elastic_areal, "path_t": sc.elastic_t,
        "det_eff": eff(inp.energy),
    }, {
        "kind": "compton", "label": "Compton",
        "energy": sc.compton_energy,
        "rate": sc.compton_rate * eff(sc.compton_energy),
        "xs": sc.compton_xs_mean, "xs_units": "cm2/g/sr",
        "areal_g_cm2": sc.compton_areal, "path_t": sc.compton_t,
        "det_eff": eff(sc.compton_energy),
    }, {
        # 2nd-order (double) scattering: the term that fills the 90-degree
        # polarization null (Vincze 1993; Fernandez 1993; XMI-MSIM) —
        # cross-section column not applicable (it is a depth x angle integral)
        "kind": "multiscatter", "label": "2nd-order scatter (elastic band)",
        "energy": inp.energy, "rate": ms.elastic_band * eff(inp.energy),
        "xs": 0.0, "xs_units": "", "areal_g_cm2": 0.0, "path_t": 0.0,
        "det_eff": eff(inp.energy),
    }, {
        "kind": "multiscatter", "label": "2nd-order scatter (Compton band)",
        "energy": ms.compton_energy,
        "rate": ms.compton_band * eff(ms.compton_energy),
        "xs": 0.0, "xs_units": "", "areal_g_cm2": 0.0, "path_t": 0.0,
        "det_eff": eff(ms.compton_energy),
    }] + [{
        "kind": "fluor", "label": f"{l.symbol} {l.label}",
        "symbol": l.symbol, "line": l.label,
        "energy": l.energy, "rate": l.rate * eff(l.energy),
        "xs": l.xs_eff, "xs_units": "cm2/g",
        "areal_g_cm2": l.areal, "path_t": l.t_med,
        "det_eff": eff(l.energy),
    } for l in lines]

    fluor_total = sum(c["rate"] for c in channels if c["kind"] == "fluor")
    scatter_total = sum(c["rate"] for c in channels
                        if c["kind"] in ("elastic", "compton", "multiscatter"))

    spectrum = _spectrum(channels, inp)
    excited = {element_symbol(z): excited_edges(z, inp.energy)
               for z in sample.elements}

    return {
        "channels": channels,
        "totals": {
            "fluorescence": fluor_total,
            "scatter": scatter_total,
            "all": fluor_total + scatter_total,
            "fluor_to_scatter": (fluor_total / scatter_total
                                 if scatter_total > 0 else None),
        },
        "geometry": {
            "omega_sr": omega,
            "omega_frac_4pi": omega / (4 * math.pi),
            "mean_path_mm": float(np.average(acc.path_cm,
                                             weights=acc.domega)) * 10,
            "footprint_mm": footprint_cm * 10,
            "alpha_deg": alpha, "beta_deg": beta, "phi_deg": phi_deg,
            "medium_transmission_e0": medium_transmission(
                inp.medium, inp.energy, dist_cm),
            "sample_transmission": math.exp(
                -sample.mu(inp.energy) * sample.density *
                sample.thickness_cm / math.sin(math.radians(alpha))),
        },
        "sample": {
            "elements": {element_symbol(z): round(w, 6)
                         for z, w in sample.weight_fractions.items()},
            "mu_e0_cm2g": sample.mu(inp.energy),
            "excited_edges": excited,
        },
        "spectrum": spectrum,
        "multiscatter": {
            "p_first_collision": ms.p_first,
            "approximations": ms.approximations,
        },
        "notes": _notes(channels, fluor_total + scatter_total, inp,
                        ms.p_first),
    }


def _spectrum(channels: list[dict], inp: SimInput) -> dict:
    """Gaussian-broadened detector spectrum (counts/s per bin)."""
    e_max = inp.energy * 1.08 + 0.5
    e = np.arange(0.5, e_max, 0.01)
    y = np.zeros_like(e)
    for c in channels:
        if c["rate"] <= 0:
            continue
        fwhm = _fwhm_kev(c["energy"], inp.fwhm_mn_ka_ev)
        if c["kind"] == "compton":
            # crude Doppler broadening of the Compton band (Compton profile
            # of the sample electrons); dominates over detector resolution
            fwhm = math.hypot(fwhm, 0.035 * inp.energy)
        elif c["kind"] == "multiscatter" and c["energy"] < inp.energy - 0.05:
            # double-scatter Compton band spans a wide range of shifts
            fwhm = math.hypot(fwhm, 0.06 * inp.energy)
        sig = fwhm / 2.3548
        y += c["rate"] * 0.01 * np.exp(-0.5 * ((e - c["energy"]) / sig) ** 2) \
            / (sig * math.sqrt(2 * math.pi))
    return {"energy_kev": np.round(e, 4).tolist(),
            "counts_per_s_per_10ev": np.maximum(y, 0).tolist()}


def _notes(channels, total_rate, inp, p_first_scatter=0.0) -> list[str]:
    notes = []
    if p_first_scatter > 0.02:
        notes.append(
            f"Multiple scattering: 2nd-order (double) scatter is computed "
            f"deterministically (first-collision probability "
            f"{100*p_first_scatter:.0f}%; Vincze et al. 1995, Fernández et "
            "al. 1993, XMI-MSIM) — it is not polarization-suppressed and "
            "rivals single scatter at the 90° null. 3rd+ orders (roughly "
            "another factor of the collision probability) are not included; "
            "expect ~10–20% agreement with full multiple-scatter MC.")
    if total_rate > 5e5:
        notes.append(
            f"Total input rate {total_rate:.3g} cps: a single SDD will "
            "saturate (dead time / pile-up); back off, attenuate, or use a "
            "multi-element array.")
    elif total_rate > 1e5:
        notes.append(
            f"Total input rate {total_rate:.3g} cps: approaching SDD "
            "throughput limits — expect measurable dead time.")
    notes.append("Primary excitation only — secondary (inter-element) "
                 "enhancement not modeled (typ. <10%, up to ~30% for "
                 "concentrated mid-Z pairs).")
    notes.append("Elastic channel assumes an amorphous/polycrystalline "
                 "sample; single-crystal Bragg spikes are not modeled.")
    return notes
