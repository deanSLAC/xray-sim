"""Physics engine: xraylib-backed scatter + fluorescence count-rate model.

Conventions used throughout (match xraylib's DCSP_* functions):
  - beam travels along +z
  - linear polarization (E-field) along x = the HORIZONTAL plane
  - theta: polar scattering angle from the beam axis
  - phi:   azimuth about the beam, measured FROM the polarization direction,
           so phi=0 is the horizontal plane (elastic null at theta=90) and
           phi=90 deg is the vertical plane
  - energies in keV, lengths in cm internally (mm/um at the API boundary),
    cross sections in cm2/g (/sr), rates in photons/s
"""

from .model import simulate, SimInput          # noqa: F401
from .scaling import distance_scale, ScaleInput  # noqa: F401
