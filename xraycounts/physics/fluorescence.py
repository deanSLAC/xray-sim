"""Sample fluorescence channel.

Per-line rates from xraylib fluorescence production cross sections
(CS_FluorLine_Kissel_Cascade: photoionization x fluorescence yield x
radiative rate, including cascade feeding — Krause 1979 yields, Scofield
rates, Elam-family line energies), Sherman slab self-absorption, and the
isotropic Omega/4pi detected fraction.

Primary excitation only: inter-element secondary enhancement (one element's
fluorescence exciting another) is NOT included; it can add ~1-30% for
concentrated mid-Z pairs in a heavy matrix (see de Boer 1990 / fisx).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import xraylib as xl

from .geometry import self_absorption_mass
from .materials import Sample, medium_mu_lin, element_symbol

# (xraylib line macro, Siegbahn label). K then L series; M omitted (soft).
LINES = [
    (xl.KL3_LINE, "Ka1"), (xl.KL2_LINE, "Ka2"),
    (xl.KM3_LINE, "Kb1"), (xl.KM2_LINE, "Kb3"), (xl.KN3_LINE, "Kb2"),
    (xl.L3M5_LINE, "La1"), (xl.L3M4_LINE, "La2"),
    (xl.L2M4_LINE, "Lb1"), (xl.L1M3_LINE, "Lb3"), (xl.L1M2_LINE, "Lb4"),
    (xl.L3N5_LINE, "Lb2"), (xl.L2N4_LINE, "Lg1"), (xl.L3M1_LINE, "Ll"),
]

E_MIN_KEV = 1.0   # ignore lines below ~1 keV (absorbed by any window/air)


@dataclass
class FluorLine:
    z: int
    symbol: str
    label: str          # Siegbahn (Ka1, Lb1, ...)
    energy: float       # keV
    rate: float         # ph/s into the detector
    xs_eff: float       # w x fluorescence-production cross section (cm2/g)
    areal: float        # Sherman effective areal density (g/cm2)
    t_med: float        # flight-path medium transmission


def fluorescence_lines(flux: float, energy: float, sample: Sample,
                       omega_sr: float, alpha_deg: float, beta_deg: float,
                       path_cm: float, medium: str) -> list[FluorLine]:
    """Detected rate for every excited line of every sample element.

    Fluorescence is emitted isotropically (non-resonant, randomly oriented
    sample), so the detected fraction is omega_sr/4pi regardless of the
    detector angle — this is why moving off the scatter null costs nothing
    in fluorescence.
    """
    out: list[FluorLine] = []
    mu_in = sample.mu(energy)
    frac = omega_sr / (4.0 * math.pi)
    for z, w in sample.weight_fractions.items():
        for line, label in LINES:
            try:
                e_line = xl.LineEnergy(z, line)
                xs = xl.CS_FluorLine_Kissel_Cascade(z, line, energy)  # cm2/g
            except ValueError:
                continue        # line doesn't exist / edge above E0
            if e_line < E_MIN_KEV or xs <= 0.0:
                continue
            sa = self_absorption_mass(mu_in, sample.mu(e_line), alpha_deg,
                                      beta_deg, sample.density,
                                      sample.thickness_cm)
            t_med = math.exp(-medium_mu_lin(medium, e_line) * path_cm)
            rate = flux * w * xs * sa * frac * t_med
            if rate > 0:
                out.append(FluorLine(z=z, symbol=element_symbol(z),
                                     label=label, energy=e_line, rate=rate,
                                     xs_eff=w * xs, areal=sa, t_med=t_med))
    out.sort(key=lambda l: -l.rate)
    return out


def excited_edges(z: int, energy: float) -> list[str]:
    """Names of edges of element z excited at the given energy."""
    shells = [(xl.K_SHELL, "K"), (xl.L1_SHELL, "L1"),
              (xl.L2_SHELL, "L2"), (xl.L3_SHELL, "L3")]
    out = []
    for shell, name in shells:
        try:
            if xl.EdgeEnergy(z, shell) < energy:
                out.append(name)
        except ValueError:
            pass
    return out
