"""7-crystal Johann spectrometer (SSRL type; Sokaras et al., RSI 84, 053102
(2013)): spherically bent analyzers, bending radius R = 1 m (= Rowland
circle diameter), 100 mm diameter, 6.8-degree azimuthal spacing with crystal
3 of 7 on the 90-degree scattering axis (fan spans 76.4-117.2 deg in the
horizontal plane, reflecting down to a detector below the sample).

Geometry conventions mirror ../beamline_dashboard/static/johann3d/johann.js
(pyjohann): sample-analyzer distance = R*sin(theta_B); usable Bragg range
74-88 deg.

The figure of merit computed here: the emission line's isotropic 4pi rate,
times the geometric solid angle of the 7 crystals (with the flight-path
medium transmission), gives the FLUORESCENT COUNTS ON THE CRYSTALS; a
user-configurable efficiency fraction (crystal reflectivity x bandwidth
overlap x windows) then gives the rate at the spectrometer detector.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import xraylib as xl

from .fluorescence import LINES
from .geometry import self_absorption_mass
from .materials import medium_transmission, parse_components

HC_KEV_A = 12.398419843320026          # CODATA 2018, keV * Angstrom
LATTICE_A = {"Si": 5.431020511, "Ge": 5.657906}   # Angstrom, room temp
R_MM = 1000.0                          # bending radius = Rowland diameter
N_CRYSTALS = 7
CRYSTAL_DIAM_MM = 100.0
SPACING_DEG = 6.8                      # center-to-center azimuth
REFERENCE_CRYSTAL = 3                  # 1-based; sits at 90 deg scattering
BRAGG_MIN, BRAGG_MAX = 74.0, 88.0

LABEL_TO_MACRO = {label: macro for macro, label in LINES}


@dataclass
class SpecInput:
    cut: str = "auto"                  # "auto" = best in-range thetaB, or
                                       # an explicit cut like "Si(444)"
    element: str = "Fe"
    line: str = "Ka1"                  # Siegbahn label from LINES
    efficiency: float = 0.1            # fraction of on-crystal counts detected
    medium: str = "helium"             # sample->crystal flight path


def parse_cut(cut: str) -> tuple[str, tuple[int, int, int]]:
    cut = cut.strip()
    for mat in LATTICE_A:
        if cut.startswith(mat) and cut[len(mat):].startswith("(") \
                and cut.endswith(")"):
            digits = cut[len(mat) + 1:-1].replace(",", "").replace(" ", "")
            if len(digits) == 3 and digits.isdigit():
                return mat, tuple(int(c) for c in digits)
    raise ValueError(f"cannot parse crystal cut {cut!r} (e.g. 'Ge(440)')")


def allowed_reflection(hkl: tuple[int, int, int]) -> bool:
    """Diamond-structure selection rule: all odd, or all even with h+k+l=4n."""
    h, k, l = hkl
    if h == k == l == 0:
        return False
    par = {h % 2, k % 2, l % 2}
    if par == {1}:
        return True
    if par == {0}:
        return (h + k + l) % 4 == 0
    return False


def d_spacing(material: str, hkl: tuple[int, int, int]) -> float:
    return LATTICE_A[material] / math.sqrt(sum(v * v for v in hkl))


def bragg_angle_deg(material: str, hkl: tuple[int, int, int],
                    energy_kev: float) -> float | None:
    s = HC_KEV_A / energy_kev / (2.0 * d_spacing(material, hkl))
    if not 0.0 < s <= 1.0:
        return None
    return math.degrees(math.asin(s))


def cuts_in_range(energy_kev: float, max_index: int = 10) -> list[dict]:
    """All allowed cuts whose Bragg angle for this energy is in 74-88 deg,
    best (closest to backscattering) first."""
    out, seen_d = [], set()
    for mat in LATTICE_A:
        for h in range(max_index + 1):
            for k in range(h + 1):
                for l in range(k + 1):
                    hkl = (h, k, l)
                    if not allowed_reflection(hkl):
                        continue
                    dkey = (mat, round(d_spacing(mat, hkl), 6))
                    if dkey in seen_d:
                        continue        # same d as a lower-order family member
                    tb = bragg_angle_deg(mat, hkl, energy_kev)
                    if tb is not None and BRAGG_MIN <= tb <= BRAGG_MAX:
                        seen_d.add(dkey)
                        out.append({"cut": f"{mat}({h}{k}{l})",
                                    "bragg_deg": round(tb, 2)})
    out.sort(key=lambda c: -c["bragg_deg"])
    return out


def scattering_angles_deg() -> list[float]:
    return [90.0 + (i + 1 - REFERENCE_CRYSTAL) * SPACING_DEG
            for i in range(N_CRYSTALS)]


def compute(sim, spec: SpecInput) -> dict:
    """Spectrometer stats for one emission line. `sim` is a SimInput."""
    sample = parse_components(sim.components, sim.density, sim.thickness_um)

    z = xl.SymbolToAtomicNumber(spec.element)
    if z == 0:
        return {"error": f"unknown element {spec.element!r}"}
    if z not in sample.weight_fractions:
        return {"error": f"{spec.element} is not in the sample"}
    macro = LABEL_TO_MACRO.get(spec.line)
    if macro is None:
        return {"error": f"unknown line label {spec.line!r}"}
    try:
        e_line = xl.LineEnergy(z, macro)
        xs = xl.CS_FluorLine_Kissel_Cascade(z, macro, sim.energy)
    except ValueError:
        xs = 0.0
    if xs <= 0.0:
        return {"error": f"{spec.element} {spec.line} is not excited "
                         f"at {sim.energy:g} keV"}

    # isotropic 4pi emission rate of this line (Sherman slab, exit toward
    # the spectrometer's 90-degree horizontal axis)
    alpha = sim.incident_angle_deg
    beta = max(min(90.0 - alpha, 90.0), 5.0)
    sa = self_absorption_mass(sample.mu(sim.energy), sample.mu(e_line),
                              alpha, beta, sample.density,
                              sample.thickness_cm)
    w = sample.weight_fractions[z]
    rate_4pi = sim.flux * w * xs * sa

    # crystal choice: "auto" tracks the emission line (highest in-range
    # Bragg angle = closest to backscattering = best energy resolution)
    auto = spec.cut.strip().lower() == "auto"
    cut = spec.cut
    if auto:
        in_range = cuts_in_range(e_line)
        if not in_range:
            return {"error": f"no Si/Ge cut reaches {spec.element} "
                             f"{spec.line} ({e_line:.3f} keV) within "
                             f"{BRAGG_MIN:g}-{BRAGG_MAX:g} deg",
                    "auto": True, "element": spec.element, "line": spec.line,
                    "line_energy_kev": e_line}
        cut = in_range[0]["cut"]

    mat, hkl = parse_cut(cut)
    result = {
        "cut": cut, "auto": auto,
        "element": spec.element, "line": spec.line,
        "line_energy_kev": e_line, "rate_4pi": rate_4pi,
        "allowed": allowed_reflection(hkl),
        "scattering_angles_deg": scattering_angles_deg(),
        "bragg_range_deg": [BRAGG_MIN, BRAGG_MAX],
    }
    tb = bragg_angle_deg(mat, hkl, e_line) if result["allowed"] else None
    in_range = tb is not None and BRAGG_MIN <= tb <= BRAGG_MAX
    result["bragg_deg"] = tb
    result["in_range"] = in_range
    if not in_range:
        result["suggestions"] = cuts_in_range(e_line)[:8]
        return result

    # Johann geometry: crystals at L = R*sin(theta_B); the ray meets the
    # surface at theta_B from the surface, so the projected solid angle of
    # each 100 mm disc is A*sin(theta_B)/L^2
    l_cm = (R_MM / 10.0) * math.sin(math.radians(tb))
    area_cm2 = math.pi * (CRYSTAL_DIAM_MM / 20.0) ** 2
    omega_1 = area_cm2 * math.sin(math.radians(tb)) / l_cm ** 2
    omega = N_CRYSTALS * omega_1
    t_med = medium_transmission(spec.medium, e_line, l_cm)

    on_crystals = rate_4pi * omega / (4.0 * math.pi) * t_med
    result.update({
        "distance_mm": l_cm * 10.0,
        "omega_sr": omega,
        "omega_per_crystal_sr": omega_1,
        "omega_frac_4pi": omega / (4.0 * math.pi),
        "medium_transmission": t_med,
        "rate_on_crystals": on_crystals,
        "rate_per_crystal": on_crystals / N_CRYSTALS,
        "efficiency": spec.efficiency,
        "rate_detector": on_crystals * spec.efficiency,
    })
    return result
