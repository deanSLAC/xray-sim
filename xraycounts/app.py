"""FastAPI app: one page + two JSON calc endpoints. Local use only.

Run:  ./run_local.sh   (uvicorn on 127.0.0.1:8082 — never port 5000)
"""

from __future__ import annotations

from pathlib import Path

from fastapi import FastAPI, HTTPException, Request
from fastapi.responses import HTMLResponse
from fastapi.staticfiles import StaticFiles
from fastapi.templating import Jinja2Templates
from pydantic import BaseModel, Field

from .physics import simulate, SimInput, distance_scale, ScaleInput
from .physics.materials import solution_components
from .physics.spectrometer import compute as spec_compute, SpecInput

HERE = Path(__file__).parent
app = FastAPI(title="xray-counts")
app.mount("/static", StaticFiles(directory=HERE / "static"), name="static")
templates = Jinja2Templates(directory=HERE / "templates")


class Component(BaseModel):
    formula: str
    wt: float = Field(gt=0)     # weight fraction (wt mode) or mol/L (molar)


class SpectrometerRequest(BaseModel):
    cut: str = "auto"
    element: str = "Fe"
    line: str = "Ka1"
    efficiency: float = Field(0.1, gt=0, le=1)
    medium: str = Field("helium", pattern="^(air|helium|vacuum)$")


class SimRequest(BaseModel):
    flux: float = Field(1e12, gt=0)
    energy: float = Field(10.0, gt=1.0, le=100.0)
    components: list[Component] = [Component(formula="Fe2O3", wt=5),
                                   Component(formula="SiO2", wt=95)]
    comp_mode: str = Field("wt", pattern="^(wt|molar)$")
    solvent: str = "H2O"        # molar mode only
    density: float = Field(2.6, gt=0)
    thickness_um: float = Field(1000.0, gt=0)
    incident_angle_deg: float = Field(45.0, gt=0, le=90)
    theta_deg: float = Field(90.0, ge=10, le=170)
    plane: str = Field("horizontal", pattern="^(horizontal|vertical)$")
    distance_mm: float = Field(50.0, ge=5, le=1000)
    det_diameter_mm: float = Field(8.0, gt=0, le=100)
    medium: str = Field("air", pattern="^(air|helium|vacuum)$")
    beam_v_mm: float = Field(0.5, gt=0, le=20)
    pol_percent: float = Field(98.0, ge=50, le=100)
    be_window_um: float = Field(12.5, ge=0)
    si_thickness_um: float = Field(500.0, gt=0)
    fwhm_mn_ka_ev: float = Field(140.0, ge=80, le=1000)
    spectrometer: SpectrometerRequest | None = None


class ScaleRequest(BaseModel):
    scatter_rate_r1: float = Field(gt=0)
    fluor_rate_r1: float = Field(gt=0)
    r1_mm: float = Field(50.0, ge=5, le=1000)
    r2_mm: float = Field(150.0, ge=5, le=1000)
    energy: float = Field(10.0, gt=1.0, le=100.0)
    fluor_energy: float = Field(6.4, gt=0.5, le=100.0)
    scatter_kind: str = Field("multiple",
                              pattern="^(elastic|compton|multiple)$")
    theta_deg: float = Field(90.0, ge=10, le=170)
    plane: str = Field("horizontal", pattern="^(horizontal|vertical)$")
    det_diameter_mm: float = Field(8.0, gt=0, le=100)
    footprint_mm: float = Field(1.0, ge=0, le=50)
    medium: str = Field("air", pattern="^(air|helium|vacuum)$")
    pol_percent: float = Field(98.0, ge=50, le=100)


@app.get("/", response_class=HTMLResponse)
async def index(request: Request):
    return templates.TemplateResponse(request, "index.html", {})


@app.get("/health")
async def health():
    return {"ok": True}


@app.post("/api/simulate")
async def api_simulate(req: SimRequest):
    try:
        comps = [(c.formula, c.wt) for c in req.components]
        if req.comp_mode == "molar":
            comps = solution_components(comps, req.solvent, req.density)
        inp = SimInput(
            flux=req.flux, energy=req.energy,
            components=comps,
            density=req.density, thickness_um=req.thickness_um,
            incident_angle_deg=req.incident_angle_deg,
            theta_deg=req.theta_deg, plane=req.plane,
            distance_mm=req.distance_mm,
            det_diameter_mm=req.det_diameter_mm, medium=req.medium,
            beam_v_mm=req.beam_v_mm, pol_percent=req.pol_percent,
            be_window_um=req.be_window_um,
            si_thickness_um=req.si_thickness_um,
            fwhm_mn_ka_ev=req.fwhm_mn_ka_ev)
        result = simulate(inp)
        if req.spectrometer is not None:
            try:
                result["spectrometer"] = spec_compute(
                    inp, SpecInput(**req.spectrometer.model_dump()))
            except ValueError as e:
                result["spectrometer"] = {"error": str(e)}
        return result
    except ValueError as e:
        raise HTTPException(status_code=422, detail=str(e))


@app.post("/api/scale")
async def api_scale(req: ScaleRequest):
    try:
        return distance_scale(ScaleInput(**req.model_dump()))
    except ValueError as e:
        raise HTTPException(status_code=422, detail=str(e))
