"""Sample & medium composition: parsing, mass attenuation, element inventory.

A sample is a list of (formula, weight-fraction) components plus a bulk
density and thickness. Weight fractions are normalized; each formula is
expanded to elements with xraylib.CompoundParser, so "Fe2O3" 5 wt% in
"SiO2" 95 wt% is expressed as two components.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import lru_cache

import xraylib as xl

# Beam-path media between sample and detector (density g/cm3)
MEDIA = {
    "air": ("Air, Dry (near sea level)", 0.001205),
    "helium": ("He", 0.0001663),
    "vacuum": (None, 0.0),
}


@dataclass
class Sample:
    """Element-resolved sample description (weight fractions sum to 1)."""
    weight_fractions: dict[int, float]      # Z -> weight fraction
    density: float                          # g/cm3
    thickness_cm: float

    @property
    def elements(self) -> list[int]:
        return sorted(self.weight_fractions)

    def mu(self, energy_kev: float) -> float:
        """Total mass attenuation coefficient (cm2/g) at energy_kev."""
        return sum(w * xl.CS_Total(z, energy_kev)
                   for z, w in self.weight_fractions.items())


def parse_components(components: list[tuple[str, float]],
                     density: float, thickness_um: float) -> Sample:
    """Build a Sample from [(formula, wt_frac), ...]; fractions normalized."""
    total = sum(f for _, f in components)
    if total <= 0:
        raise ValueError("component weight fractions must sum to > 0")
    wf: dict[int, float] = {}
    for formula, frac in components:
        formula = formula.strip()
        if not formula or frac <= 0:
            continue
        try:
            cd = xl.CompoundParser(formula)
        except Exception:
            # single element symbol ("Fe") also parses via CompoundParser,
            # so a failure here really is a bad formula
            raise ValueError(f"cannot parse formula {formula!r}") from None
        for z, mf in zip(cd["Elements"], cd["massFractions"]):
            wf[z] = wf.get(z, 0.0) + (frac / total) * mf
    if not wf:
        raise ValueError("empty sample composition")
    if density <= 0:
        raise ValueError("density must be > 0")
    if thickness_um <= 0:
        raise ValueError("thickness must be > 0")
    return Sample(weight_fractions=wf, density=density,
                  thickness_cm=thickness_um * 1e-4)


def solution_components(solutes: list[tuple[str, float]], solvent: str,
                        density: float) -> list[tuple[str, float]]:
    """[(formula, mol/L)] + solvent -> [(formula, weight fraction)].

    For solution samples: each solute contributes molarity x molar mass
    grams per liter; the solvent makes up the rest of density x 1000 g.
    """
    total = density * 1000.0            # g per liter of solution
    comps, used = [], 0.0
    for formula, molar in solutes:
        if not formula.strip() or molar <= 0:
            continue
        try:
            mm = xl.CompoundParser(formula.strip())["molarMass"]
        except Exception:
            raise ValueError(f"cannot parse formula {formula!r}") from None
        mass = molar * mm
        comps.append((formula.strip(), mass))
        used += mass
    if not comps:
        raise ValueError("no solutes given")
    if used >= total:
        raise ValueError(
            f"solutes weigh {used:.0f} g/L but the whole solution is only "
            f"{total:.0f} g/L — check molarity and density")
    try:
        xl.CompoundParser(solvent.strip())
    except Exception:
        raise ValueError(f"cannot parse solvent {solvent!r}") from None
    comps.append((solvent.strip(), total - used))
    return [(f, m / total) for f, m in comps]


@lru_cache(maxsize=4096)
def medium_mu_lin(medium: str, energy_kev: float) -> float:
    """Linear attenuation coefficient (1/cm) of a beam-path medium."""
    name, rho = MEDIA[medium]
    if name is None:
        return 0.0
    if medium == "helium":
        return xl.CS_Total(2, energy_kev) * rho
    return xl.CS_Total_CP(name, energy_kev) * rho


def medium_transmission(medium: str, energy_kev: float, path_cm: float) -> float:
    """Transmission of the sample->detector path."""
    import math
    return math.exp(-medium_mu_lin(medium, energy_kev) * path_cm)


def element_symbol(z: int) -> str:
    return xl.AtomicNumberToSymbol(z)
