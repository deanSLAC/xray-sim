# xray-counts — beamline scatter & fluorescence counts simulator

Predicts the count rate an energy-dispersive detector sees at a given **angle
and distance** from the sample on a hard X-ray undulator beamline
(horizontally polarized, monochromatic), splitting the signal into **elastic
(Rayleigh) scatter**, **Compton scatter**, and **sample fluorescence lines**.
Built for planning fluorescence-mode spectroscopy measurements.

Stack mirrors `../chemcatal`: Python/FastAPI backend (all physics in
`xraycounts/physics/`, powered by [xraylib](https://github.com/tschoonj/xraylib)),
Jinja2 + vanilla-JS frontend with a live draggable SVG schematic and a plotly
spectrum. No build step. Local only.

## Quickstart

```sh
./run_local.sh        # venv + deps + uvicorn on http://127.0.0.1:8082
pytest                # physics sanity tests
```

Drag the detector in the schematic to change θ and r; everything recomputes
live. The **Distance scaling** section answers the grounded question: *"I
measured this scatter and fluorescence at 50 mm / 90°; what happens at
150 mm?"* — from the measurement alone, no sample knowledge needed.

## Why sample composition dominates (and the required inputs)

The count rates can swing by orders of magnitude with composition. The
primary factors, which are therefore required inputs:

1. **Analyte concentration & Z** — fluorescence rate is ~linear in the
   analyte weight fraction; the fluorescence-production cross section rises
   steeply with Z (yield ω_K goes ~Z⁴/(Z⁴+const)) and drops as the incident
   energy moves above the edge (~1/E³).
2. **Which edges are excited** — only elements with an edge below the beam
   energy fluoresce (the app lists excited edges; K to ~30 keV, then L).
3. **Matrix mean-Z and density** — set μ(E), which controls
   **self-absorption**: χ = μ(E_in)/sin α + μ(E_out)/sin β caps the
   information depth. A dilute analyte in a light matrix (quartz, cellulose,
   water) yields far more signal per atom than in a heavy matrix.
   The matrix also does the scattering: low-Z matrices scatter
   *relatively* more into Compton, high-Z more into Rayleigh.
4. **Thickness vs attenuation length** — thin samples are linear in t,
   thick samples saturate at 1/χ (the app handles the full slab expression).
5. **Geometry angles** — incident/takeoff angles enter self-absorption;
   detector θ and plane set the polarization suppression of scatter.

Sample input = list of (formula, wt fraction) + density + thickness.

## Physics summary

- **Scatter**: xraylib *polarized* differential cross sections
  (`DCSP_Rayl`, `DCSP_Compt`; Hubbell form factors / incoherent scattering
  functions on polarized Thomson / Klein–Nishina kernels), numerically
  integrated over the **detector disc × beam footprint** angular acceptance.
  This matters: at θ=90° in the horizontal plane the on-axis polarization
  factor is exactly zero for the polarized fraction — what you measure is
  the imperfect polarization (configurable as the horizontal *intensity
  fraction* I_h/(I_h+I_v), default 98%; a quoted *degree of polarization* P
  converts as (1+P)/2; the vertical remainder usually dominates) plus the
  finite-acceptance wings,
  which is why scatter deviates from 1/r² when you move the detector.
- **Fluorescence**: xraylib Kissel fluorescence-production cross sections
  with cascade (Krause yields, Scofield rates), emitted isotropically
  (Ω/4π), Sherman slab self-absorption. Primary excitation only
  (secondary enhancement typ. <10%, up to ~30% in worst cases).
- **Path & detector**: air/He/vacuum flight-path transmission at each
  channel's energy; Be-window × Si-photoabsorption efficiency; Gaussian
  response with noise ⊕ Fano resolution for the displayed spectrum.

Known simplifications: no escape/sum peaks, no dead time (warning shown at
SDD-saturating rates), no Bragg spikes (amorphous assumption), point-ish
footprint for fluorescence solid angle.

- **7-crystal Johann spectrometer** (toggle in the UI): SSRL-type
  (Sokaras et al., RSI 84, 053102 (2013)) — seven R = 1 m spherically bent
  analyzers, 100 mm diameter, 6.8° apart with crystal 3 on the 90° axis,
  Bragg 74–88°, sample–crystal L = R·sinθ_B. Pick an emission line and a
  crystal cut (Bragg angle validated; in-range cuts suggested otherwise);
  the tool reports the line's total counts geometrically hitting the seven
  crystals (isotropic 4π rate × ΣΩ/4π ≈ 0.45% × He-bag transmission) and,
  through a configurable efficiency fraction (default 0.1, which
  reproduces the paper's throughput benchmark), the rate at the
  spectrometer detector. Geometry mirrors the pyjohann port in
  ../beamline_dashboard.

Citations and the survey of existing tools (PyMca/fisx, XMI-MSIM, xraydb,
XCOM/CXRO) that anchored this: **[REFERENCES.md](REFERENCES.md)**.
Cross-check candidates: `fisx` (absolute XRF rates, MIT) and XMI-MSIM
(full Monte Carlo incl. polarized scatter) — see references.

## Layout

- `xraycounts/physics/` — engine: `materials` (composition/μ), `geometry`
  (solid angle, acceptance sampling, Sherman self-absorption), `scatter`,
  `fluorescence`, `model` (simulate → channels+spectrum), `scaling`
  (r₁→r₂ extrapolation)
- `xraycounts/app.py` — FastAPI: `/`, `POST /api/simulate`, `POST /api/scale`
- `xraycounts/templates/index.html`, `static/` — UI (schematic.js, sim.js)
- `tests/test_physics.py` — textbook-fact assertions, no snapshots

Never use port 5000 (macOS AirPlay); this app uses **8082**.
