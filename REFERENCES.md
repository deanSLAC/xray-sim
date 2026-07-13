# References & prior art

Research summary for xray-counts (July 2026). Two questions: does this tool
already exist, and what are the authoritative sources for each piece of
physics?

## Does it already exist?

No single tool computes absolute count rates at an arbitrary detector
angle/distance combining *polarization-resolved* scatter **and** XRF for a
spectroscopy geometry. The nearest neighbors, all worth knowing:

| tool | what it does | why not directly |
|---|---|---|
| **fisx** (Solé; PyMca's engine, MIT, `pip install fisx`) | absolute XRF rates incl. secondary/tertiary excitation for a full geometry | no Rayleigh/Compton scatter peaks — good cross-check for our fluorescence channel |
| **PyMca** (Solé et al. 2007, *Spectrochim. Acta B* 62, 63) | EDXRF fitting + fundamental-parameters quantification | scatter fit empirically, not predicted from geometry/polarization |
| **XMI-MSIM** (Schoonjans et al. 2012/13, *Spectrochim. Acta B*; GPLv3) | full Monte Carlo EDXRF spectra incl. polarized Rayleigh+Compton, multiple scattering | heavyweight MC + GPLv3; excellent as a validation oracle |
| **xraydb** (Newville; Elam tables) | μ, edges, lines, yields, ion-chamber flux | only *total* coherent/incoherent cross sections — no angular/polarization resolution |
| **xrt / Shadow3 / OASYS / McXtrace / SRW** | source & optics ray tracing | beam transport, not sample-channel count rates |
| **NIST XCOM / CXRO (Henke)** | reference cross-section/transmission data & web calculators | data, not a simulator |

Decisive fact: **xraylib** (Schoonjans et al. 2011, *Spectrochim. Acta B* 66,
776, github.com/tschoonj/xraylib) is the only library exposing **polarized
differential scatter cross sections** — `DCSP_Rayl(Z,E,θ,φ)` /
`DCSP_Compt(Z,E,θ,φ)` (cm²/g/sr, φ measured from the polarization
direction) — plus everything else we need (`CS_FluorLine_Kissel_Cascade`,
`LineEnergy`, `EdgeEnergy`, `ComptonEnergy`, `CS_Total(_CP)`,
`CompoundParser`, NIST compound catalog). It is therefore the physics
backend. No JS/WASM build exists → calculations stay in Python behind the
local FastAPI app.

## Physics sources

**Scatter**
- Hubbell, Veigele, Briggs, Brown, Cromer & Howerton, *J. Phys. Chem. Ref.
  Data* **4**, 471 (1975) — atomic form factors F(q,Z), incoherent scattering
  functions S(q,Z), photon scattering cross sections (xraylib's basis).
  Erratum *JPCRD* **6**, 615 (1977); relativistic FF: Hubbell & Øverbø,
  *JPCRD* **8**, 69 (1979).
- Klein & Nishina, *Z. Phys.* **52**, 853 (1929) — polarized form:
  dσ/dΩ = (r₀²/2)(E′/E)²(E/E′ + E′/E − 2 sin²θ cos²φ).
- Thomson polarized kernel dσ/dΩ = r₀²(1 − sin²θ cos²φ) — X-ray Data
  Booklet §3.1 (xdb.lbl.gov). Zero at θ=90°, φ=0: why fluorescence
  detectors sit at 90° in the storage-ring (horizontal) plane.
- Compton shift E′ = E / (1 + (E/m_ec²)(1 − cos θ)).

**Fluorescence**
- Sherman, *Spectrochim. Acta* **7**, 283 (1955) — XRF intensity from slabs
  (self-absorption χ = μ_in/sin α + μ_out/sin β); enhancement correction:
  Shiraiwa & Fujino (1966); multilayer/secondary formalism: de Boer,
  *X-Ray Spectrom.* **19**, 145 (1990).
- Krause, *J. Phys. Chem. Ref. Data* **8**, 307 (1979) — K/L fluorescence
  yields, Coster–Kronig.
- Scofield, *At. Data Nucl. Data Tables* **14**, 121 (1974) — emission rates.
- Elam, Ravel & Sieber, *Radiat. Phys. Chem.* **63**, 121 (2002) — the
  database behind xraydb/Larch (cross-check source).
- Self-absorption in fluorescence XAS: Booth & Bridges, *Phys. Scr.* **T115**,
  202 (2005); Tröger et al., *PRB* **46**, 3283 (1992).

**Multiple (double) scattering — the 90° background term**
- Vincze, Janssens, Adams, Rivers & Jones, "A general Monte Carlo
  simulation of energy-dispersive X-ray fluorescence spectrometers —
  II. Polarized monochromatic radiation, homogeneous samples,"
  *Spectrochim. Acta B* **50**, 127–147 (1995), DOI
  10.1016/0584-8547(94)00124-E — polarized MC validated at a synchrotron:
  single scattering alone does not reproduce the measured scatter; the
  residual 90° in-plane background is dominated by multiple scatter.
- Fernández, "XRF intensity in the frame of the transport theory,"
  *X-Ray Spectrom.* **18**, 271–279 (1989) — the order-by-order (Neumann
  series) deterministic transport expansion our 2nd-order term truncates.
- Fernández, Hubbell, Hanson & Spencer, "Polarization effects on multiple
  scattering gamma transport," *Radiat. Phys. Chem.* **41**, 579–630
  (1993), DOI 10.1016/0969-806X(93)90317-N — Stokes-parameter transport;
  basis for dropping polarization correlation after the first scatter
  (Compton depolarizes strongly; Rayleigh–Rayleigh chains retain some
  correlation → our estimate mildly over-counts that small channel).
- Fernández & Scot, "Deterministic and Monte Carlo codes for multiple
  scattering photon transport," *Appl. Radiat. Isot.* **70**, 550–555
  (2012), DOI 10.1016/j.apradiso.2011.11.046 — deterministic 2nd-order
  estimates as an established, MC-validated technique (~10–20% agreement).
- Dzubay, Jarrett & Jaklevic, *Nucl. Instrum. Methods* **115**, 297 (1974)
  — the original 90°/polarization-plane background-suppression principle.
- Schoonjans et al. (2012), XMI-MSIM Part 5 (above) — the full
  multiple-interaction, polarization-tracking benchmark to spot-check
  against.

**Johann spectrometer**
- Sokaras, Weng, Nordlund, Alonso-Mori, Velikov, Wenger, Garachtchenko,
  George, Borzenets, Johnson, Rabedeau & Bergmann, *Rev. Sci. Instrum.*
  **84**, 053102 (2013) — the SSRL seven-crystal Johann spectrometer:
  R = 1 m spherically bent analyzers (Rowland diameter), 100 mm diameter,
  Bragg 74–88°, ~0.45% of 4π with all seven crystals, He bag flight path,
  E/ΔE ≈ 10⁴, sample–analyzer distance R·sinθ_B. Open access:
  PMC4108715. Geometry conventions in this repo mirror the pyjohann port
  in ../beamline_dashboard/static/johann3d/johann.js (6.8° crystal spacing,
  reference crystal 3 of 7 on the 90° axis).

**Attenuation / media / flux**
- Henke, Gullikson & Davis, *At. Data Nucl. Data Tables* **54**, 181 (1993) —
  CXRO tables (henke.lbl.gov).
- NIST XCOM (SRD 8, physics.nist.gov/xcom) — total/partial cross sections.
- xraydb `ionchamber_fluxes` — converting I0 ion-chamber current to ph/s if
  you need the flux input from a measurement.

**Facts the model leans on**
- Non-resonant fluorescence from randomly oriented samples is isotropic
  (detected fraction Ω/4π); scatter is strongly polarization-anisotropic.
- Undulator on-axis radiation is ≳99% linearly polarized in the ring plane;
  we assume 100%.
- Counts ∝ 1/r² only for a point source, far field, no absorber: the exact
  disc solid angle Ω = 2π(1 − r/√(r²+a²)), the extended beam footprint, and
  the air path all break it — and near the 90° null the *acceptance-averaged
  polarization factor* breaks it dramatically for scatter (implemented in
  `physics/scaling.py`).
