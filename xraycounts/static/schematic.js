/* Live 2D beamline schematic (SVG, no framework).
   Top view of the horizontal plane by default (beam left->right, detector
   swings in the drawing plane). Drag the detector to set theta / distance;
   fires Schematic.onChange({theta_deg, distance_mm}). */
(function () {
  const NS = "http://www.w3.org/2000/svg";
  const svg = document.getElementById("schematic");
  const S = { x: 470, y: 195 };            // sample (interaction point), px
  const THETA_MIN = 10, THETA_MAX = 170, R_MIN = 5, R_MAX = 1000;
  let changeCb = null, dragScale = null;
  let detSide = 1;                         // +1 detector below beam, -1 above
  let curState = null, sddVisible = true, dragging = false;

  function el(tag, attrs, text) {
    const n = document.createElementNS(NS, tag);
    for (const k in attrs) n.setAttribute(k, attrs[k]);
    if (text !== undefined) n.textContent = text;
    return n;
  }
  function fmtRate(r) {
    if (r >= 1e6) return (r / 1e6).toPrecision(3) + " Mcps";
    if (r >= 1e3) return (r / 1e3).toPrecision(3) + " kcps";
    return r.toPrecision(3) + " cps";
  }
  function pxScale(rMm) { return 185 / Math.max(90, rMm + 20); }
  function detXY(thetaDeg, rPx) {
    const t = thetaDeg * Math.PI / 180;
    return [S.x + rPx * Math.cos(t), S.y + detSide * rPx * Math.sin(t)];
  }

  function render(state, res) {
    svg.textContent = "";
    const horiz = state.plane === "horizontal";
    document.getElementById("view-label").textContent = horiz
      ? "— top view (horizontal plane, E-field in view)"
      : "— side view (vertical plane, E-field out of view)";

    const beamY = S.y, scale = dragScale || pxScale(state.distance_mm);

    // upstream optics — white beam enters low, the DCM's two parallel
    // crystals Z-jog it up to the (fixed-exit) monochromatic beam height
    const whiteY = beamY + 14;
    svg.appendChild(el("rect", { x: 14, y: whiteY - 13, width: 46, height: 26,
      rx: 3, fill: "#e8e2d5", stroke: "#c9c2b2" }));
    svg.appendChild(el("text", { x: 37, y: whiteY + 24, "text-anchor": "middle",
      class: "lbl-small" }, "undulator"));
    // white beam to the first crystal
    svg.appendChild(el("line", { x1: 60, y1: whiteY, x2: 100, y2: whiteY,
      stroke: "var(--beam)", "stroke-width": 2.5 }));
    // jog between the crystals
    svg.appendChild(el("line", { x1: 100, y1: whiteY, x2: 124, y2: beamY,
      stroke: "var(--beam)", "stroke-width": 2.5 }));
    // DCM: two parallel crystals (surface ~15 deg to the beam), first bounces
    // the beam up-forward, the second makes it horizontal again
    const cxl = 13 * Math.cos(-15 * Math.PI / 180),
          cyl = 13 * Math.sin(-15 * Math.PI / 180);
    for (const [ccx, ccy] of [[100, whiteY + 3], [124, beamY - 3]])
      svg.appendChild(el("line", { x1: ccx - cxl, y1: ccy - cyl,
        x2: ccx + cxl, y2: ccy + cyl,
        stroke: "#8d8574", "stroke-width": 5, "stroke-linecap": "butt" }));
    svg.appendChild(el("text", { x: 112, y: whiteY + 42, "text-anchor": "middle",
      class: "lbl-small" }, "DCM " + state.energy.toFixed(2) + " keV"));
    // slits
    for (const dy of [-16, 9]) svg.appendChild(el("rect", { x: 168, y: beamY + dy,
      width: 5, height: 7, fill: "#8d8574" }));
    svg.appendChild(el("text", { x: 170, y: beamY + 34, "text-anchor": "middle",
      class: "lbl-small" }, "slits"));
    // I0 ion chamber
    svg.appendChild(el("rect", { x: 205, y: beamY - 11, width: 62, height: 22,
      rx: 3, fill: "none", stroke: "#8d8574", "stroke-width": 1.5 }));
    svg.appendChild(el("text", { x: 236, y: beamY + 52, "text-anchor": "middle",
      class: "lbl-small" }, "I0 = " + state.flux.toExponential(1) + " ph/s"));

    // monochromatic beam in
    svg.appendChild(el("line", { x1: 124, y1: beamY, x2: S.x, y2: beamY,
      stroke: "var(--beam)", "stroke-width": 2.5 }));
    // transmitted beam
    const tSample = res ? res.geometry.sample_transmission : 1;
    svg.appendChild(el("line", { x1: S.x, y1: beamY, x2: 880, y2: beamY,
      stroke: "var(--beam)", "stroke-width": 2.5,
      opacity: Math.max(0.12, tSample) }));
    svg.appendChild(el("text", { x: 780, y: beamY - 10, "text-anchor": "middle",
      class: "lbl-small" }, "to It  (T = " + (tSample * 100).toPrecision(3) + "%)"));

    // polarization (E-field) direction of the beam: horizontal = in this
    // top view, perpendicular to the beam — the reason 90-degree in-plane
    // detection suppresses scatter
    if (horiz) {
      svg.appendChild(el("line", { x1: 330, y1: beamY - 16, x2: 330, y2: beamY + 16,
        stroke: "var(--accent)", "stroke-width": 2,
        "marker-start": "url(#arr)", "marker-end": "url(#arr)" }));
      svg.appendChild(el("text", { x: 330, y: beamY + 34, "text-anchor": "middle",
        class: "lbl-small", fill: "var(--accent)" }, "polarization E (horiz.)"));
    } else {
      svg.appendChild(el("circle", { cx: 330, cy: beamY, r: 7, fill: "none",
        stroke: "var(--accent)", "stroke-width": 2 }));
      svg.appendChild(el("circle", { cx: 330, cy: beamY, r: 1.8, fill: "var(--accent)" }));
      svg.appendChild(el("text", { x: 330, y: beamY + 34, "text-anchor": "middle",
        class: "lbl-small", fill: "var(--accent)" }, "polarization E (out of view)"));
    }
    const defs = el("defs", {});
    const mk = el("marker", { id: "arr", viewBox: "0 0 8 8", refX: 4, refY: 4,
      markerWidth: 6, markerHeight: 6, orient: "auto-start-reverse" });
    mk.appendChild(el("path", { d: "M0,0 L8,4 L0,8 z", fill: "var(--accent)" }));
    defs.appendChild(mk);
    svg.appendChild(defs);

    // sample: surface line at alpha to the beam (top view: rotate -alpha), face toward detSide
    const aRad = (horiz ? state.incident_angle_deg : 90) * Math.PI / 180;
    const sx = 26 * Math.cos(aRad), sy = 26 * Math.sin(aRad);
    svg.appendChild(el("line", { x1: S.x - sx, y1: S.y - detSide*sy, x2: S.x + sx,
      y2: S.y + detSide*sy, stroke: "#4a4a4a", "stroke-width": 5,
      "stroke-linecap": "round" }));
    svg.appendChild(el("circle", { cx: S.x, cy: S.y, r: 3.5, fill: "var(--beam)" }));
    const sampleLbl = res
      ? Object.entries(res.sample.elements).map(([s, w]) =>
          s + " " + (w * 100).toPrecision(2) + "%").slice(0, 4).join("  ")
      : "";
    // opposite side of the detector; shifted upstream when it swings forward
    const sNear = state.theta_deg < 40;
    svg.appendChild(el("text", { x: sNear ? S.x - 10 : S.x,
      y: detSide === 1 ? S.y - 48 : S.y + 56,
      "text-anchor": sNear ? "end" : "middle",
      class: "lbl-small" }, "sample  " + sampleLbl));

    // interaction state for the svg-level pointer handlers
    curState = state;
    sddVisible = !(res && res.spectrometer);   // spectrometer replaces the SDD
    svg.classList.toggle("placeable", sddVisible);

    if (sddVisible) drawSDD(state, res, scale, beamY);
    if (res && res.spectrometer && !res.spectrometer.error)
      drawSpectrometer(res.spectrometer);

    // scale bar (50 mm)
    const sb = 50 * scale;
    svg.appendChild(el("line", { x1: 20, y1: 412, x2: 20 + sb, y2: 412,
      stroke: "#4a4a4a", "stroke-width": 2 }));
    svg.appendChild(el("text", { x: 20 + sb / 2, y: 404, "text-anchor": "middle",
      class: "lbl-small" }, "50 mm"));
  }

  function drawSDD(state, res, scale, beamY) {
    // detector swing arc
    const rPx = state.distance_mm * scale;
    const [ax0, ay0] = detXY(THETA_MAX, rPx), [ax1, ay1] = detXY(THETA_MIN, rPx);
    const sweep = detSide === 1 ? 0 : 1;
    svg.appendChild(el("path", { d: `M ${ax0} ${ay0} A ${rPx} ${rPx} 0 0 ${sweep} ${ax1} ${ay1}`,
      fill: "none", stroke: "#d8d2c4", "stroke-dasharray": "4 5" }));

    // detector
    const [dx, dy] = detXY(state.theta_deg, rPx);
    const g = el("g", { class: "det-group" });
    g.appendChild(el("line", { x1: S.x, y1: S.y, x2: dx, y2: dy,
      stroke: "#b9b2a2", "stroke-width": 1, "stroke-dasharray": "2 3" }));
    const faceW = Math.max(10, state.det_diameter_mm * scale);
    const t = state.theta_deg * Math.PI / 180;
    const ux = Math.cos(t), uy = detSide * Math.sin(t); // radial unit (px)
    const px = -uy, py = ux;                             // tangential unit
    const face = [[dx - px * faceW / 2, dy - py * faceW / 2],
                  [dx + px * faceW / 2, dy + py * faceW / 2],
                  [dx + px * faceW / 2 + ux * 16, dy + py * faceW / 2 + uy * 16],
                  [dx - px * faceW / 2 + ux * 16, dy - py * faceW / 2 + uy * 16]];
    g.appendChild(el("polygon", { points: face.map(p => p.join(",")).join(" "),
      fill: "#e8e2d5", stroke: "var(--accent)", "stroke-width": 1.5 }));
    // invisible fat hit target for easy dragging
    g.appendChild(el("circle", { cx: dx + ux * 8, cy: dy + uy * 8, r: 26,
      fill: "transparent" }));

    // label block next to the detector: stacked away from the sample so it
    // never overlaps the detector glyph, clamped inside the canvas
    const lines = [];
    lines.push(["θ = " + state.theta_deg.toFixed(0) + "°   r = " +
                state.distance_mm.toFixed(0) + " mm", "lbl-small", null]);
    if (res) {
      lines.push(["fluor " + fmtRate(res.totals.fluorescence), "lbl-counts", "var(--fluor)"]);
      lines.push(["scatter " + fmtRate(res.totals.scatter), "lbl-counts", "var(--scatter)"]);
      lines.push(["Ω = " + res.geometry.omega_sr.toPrecision(3) + " sr", "lbl-small", null]);
    }
    const blockH = 14 * lines.length;
    const blockW = Math.max(...lines.map(([txt, cls]) =>
      txt.length * (cls === "lbl-counts" ? 6.8 : 5.4)));
    const bboxAt = (x, y0, anc) => {
      const x0 = anc === "start" ? x : (anc === "end" ? x - blockW : x - blockW / 2);
      return { x0, x1: x0 + blockW, y0: y0 - 11, y1: y0 + 14 * (lines.length - 1) + 3 };
    };
    const hits = (a, b) => a.x0 < b.x1 && a.x1 > b.x0 && a.y0 < b.y1 && a.y1 > b.y0;
    const detBB = { x0: Math.min(...face.map((p) => p[0])) - 4,
                    x1: Math.max(...face.map((p) => p[0])) + 4,
                    y0: Math.min(...face.map((p) => p[1])) - 4,
                    y1: Math.max(...face.map((p) => p[1])) + 4 };
    const toItBB = { x0: 715, x1: 845, y0: beamY - 21, y1: beamY - 5 };
    let lx, ly0, anchor;
    if (rPx < 70) {
      // detector hugs the sample: park the block beyond the whole swing arc
      anchor = "middle";
      lx = Math.min(Math.max(dx, 20 + blockW / 2), 880 - blockW / 2);
      ly0 = detSide === 1
        ? Math.min(S.y + rPx + 30, 414 - blockH)
        : Math.max(S.y - rPx - 26 - 14 * (lines.length - 1), 14);
    } else {
      // radially beyond the snout, stacked away from the sample
      anchor = dx > S.x + 30 ? "start" : (dx < S.x - 30 ? "end" : "middle");
      lx = Math.min(Math.max(dx + ux * 30, 80), 820);
      ly0 = dy + uy * 34;
      if (uy < -0.3) ly0 -= blockH - 12;          // detector above: stack upward
      else if (uy <= 0.3) ly0 -= blockH / 2 - 7;  // near the beam axis: center
      ly0 = Math.min(Math.max(ly0, 14), 414 - blockH);
      // near-axis blocks: keep the whole block off the beam / optics band
      if (detSide === 1 && uy <= 0.3)
        ly0 = Math.max(ly0, beamY + 26);
      else if (detSide === -1)
        ly0 = Math.min(ly0, beamY - 22 - 14 * (lines.length - 1));
      // keep clear of the "to It" transmission label near the beam axis
      if (hits(bboxAt(lx, ly0, anchor), toItBB))
        ly0 = toItBB.y0 - 5 - 14 * (lines.length - 1);
      // clamping can push the block back onto the detector glyph: hop over it
      if (hits(bboxAt(lx, ly0, anchor), detBB)) {
        const above = detBB.y0 - 8 - 14 * (lines.length - 1);
        ly0 = above >= 14 ? above : detBB.y1 + 16;
      }
    }
    // translucent backing so anything the block crosses stays readable
    const bb = bboxAt(lx, ly0, anchor);
    g.appendChild(el("rect", { x: bb.x0 - 4, y: bb.y0 - 2, rx: 3,
      width: blockW + 8, height: bb.y1 - bb.y0 + 4,
      fill: "#fdfcf8", opacity: 0.85 }));
    lines.forEach(([txt, cls, fill], i) => {
      const a = { x: lx, y: ly0 + 14 * i, "text-anchor": anchor, class: cls };
      if (fill) a.fill = fill;
      g.appendChild(el("text", a, txt));
    });
    svg.appendChild(g);
  }

  // 7-crystal Johann analyzer fan (top view). The real array sits ~1 m out
  // (L = R sin thetaB), far beyond the SDD's scale — drawn at a fixed canvas
  // radius with a scale break on the arm, on the side opposite the SDD.
  function drawSpectrometer(sp) {
    // the real instrument lives below the beam (to the right looking
    // downstream) = the +y side of this top view, always
    const fanSide = 1;
    const fr = 205;
    const uAt = (psiDeg) => {
      const p = psiDeg * Math.PI / 180;
      return [Math.cos(p), fanSide * Math.sin(p)];
    };
    // dashed arm to the central crystal, with a scale break at mid-radius
    const [cux, cuy] = uAt(90);
    const brk = 0.48 * fr;
    for (const [r0, r1] of [[10, brk - 7], [brk + 7, fr - 12]])
      svg.appendChild(el("line", { x1: S.x + cux * r0, y1: S.y + cuy * r0,
        x2: S.x + cux * r1, y2: S.y + cuy * r1,
        stroke: "#b9b2a2", "stroke-width": 1, "stroke-dasharray": "2 3" }));
    for (const off of [-3, 3])
      svg.appendChild(el("line", {
        x1: S.x + cux * (brk + off) - 6, y1: S.y + cuy * (brk + off) + 3,
        x2: S.x + cux * (brk + off) + 6, y2: S.y + cuy * (brk + off) - 3,
        stroke: "#6b6b6b", "stroke-width": 1.2 }));
    svg.appendChild(el("text", { x: S.x + cux * brk + 10,
      y: S.y + cuy * brk + 4, "text-anchor": "start", class: "lbl-small" },
      sp.in_range ? "L = " + sp.distance_mm.toFixed(0) + " mm (not to scale)"
                  : "L = R·sinθB (not to scale)"));

    // the seven 100 mm crystals, tangential ticks 6.8 deg apart
    const half = fr * (6.8 * Math.PI / 180) * 0.42;
    sp.scattering_angles_deg.forEach((psi) => {
      const [ux, uy] = uAt(psi);
      const cx = S.x + fr * ux, cy = S.y + fr * uy;
      const central = Math.abs(psi - 90) < 0.1;
      svg.appendChild(el("line", { x1: cx + uy * half, y1: cy - ux * half,
        x2: cx - uy * half, y2: cy + ux * half,
        stroke: central ? "var(--accent)" : "#8d8574",
        "stroke-width": 7, "stroke-linecap": "butt" }));
    });

    // stats block at the downstream (low-psi) end of the fan
    const lines = [];
    if (sp.in_range) {
      lines.push([sp.cut + " · " + sp.element + " " + sp.line, "lbl-small", null]);
      lines.push(["θB = " + sp.bragg_deg.toFixed(1) + "°", "lbl-small", null]);
      lines.push(["on crystals " + fmtRate(sp.rate_on_crystals), "lbl-counts", "var(--fluor)"]);
      lines.push(["det (ε=" + sp.efficiency + ") " + fmtRate(sp.rate_detector),
                  "lbl-counts", "var(--accent)"]);
    } else {
      lines.push([sp.cut + " · " + sp.element + " " + sp.line, "lbl-small", null]);
      lines.push(["θB " + (sp.bragg_deg ? sp.bragg_deg.toFixed(1) + "°" : "—") +
                  " out of 74–88° range", "lbl-small", "var(--bad)"]);
    }
    const [eux, euy] = uAt(sp.scattering_angles_deg[0]);
    const lx = S.x + (fr + 30) * eux;
    let ly0 = S.y + (fr + 30) * euy;
    ly0 = Math.min(Math.max(ly0, 14), 414 - 14 * (lines.length - 1));
    const bw = Math.max(...lines.map(([t, c]) =>
      t.length * (c === "lbl-counts" ? 6.8 : 5.4)));
    svg.appendChild(el("rect", { x: lx - 4, y: ly0 - 13, rx: 3,
      width: bw + 8, height: 14 * lines.length + 4,
      fill: "#fdfcf8", opacity: 0.85 }));
    lines.forEach(([txt, cls, fill], i) => {
      const a = { x: lx, y: ly0 + 14 * i, "text-anchor": "start", class: cls };
      if (fill) a.fill = fill;
      svg.appendChild(el("text", a, txt));
    });
  }

  // Detector placement: pointer handlers live on the svg itself (installed
  // once), so re-rendering mid-drag can't orphan them — click ANYWHERE to
  // put the detector there, or press and drag it around.
  function applyPointer(pt) {
    const vx = pt.x - S.x, vy = pt.y - S.y;   // SVG y down
    // both halves are physically the same plane: crossing the beam just
    // flips which side the detector is drawn on (small deadband)
    if (Math.abs(vy) > 8) detSide = vy > 0 ? 1 : -1;
    let theta = Math.atan2(Math.abs(vy), vx) * 180 / Math.PI;
    theta = Math.min(THETA_MAX, Math.max(THETA_MIN, theta));
    let r = Math.hypot(vx, vy) / dragScale;
    r = Math.min(R_MAX, Math.max(R_MIN, r));
    if (changeCb) changeCb({ theta_deg: Math.round(theta),
                             distance_mm: Math.round(r) });
  }

  svg.addEventListener("pointerdown", (ev) => {
    if (!sddVisible || !curState || ev.button !== 0) return;
    ev.preventDefault();
    svg.setPointerCapture(ev.pointerId);
    dragging = true;
    dragScale = pxScale(curState.distance_mm);  // freeze px/mm during drag
    applyPointer(svgPoint(ev));
  });
  svg.addEventListener("pointermove", (ev) => {
    if (dragging) applyPointer(svgPoint(ev));
  });
  for (const evName of ["pointerup", "pointercancel"])
    svg.addEventListener(evName, () => {
      if (!dragging) return;
      dragging = false;
      dragScale = null;
      if (changeCb) changeCb({ done: true });
    });

  function svgPoint(ev) {
    const p = svg.createSVGPoint();
    p.x = ev.clientX; p.y = ev.clientY;
    return p.matrixTransform(svg.getScreenCTM().inverse());
  }

  window.Schematic = { render, onChange(cb) { changeCb = cb; } };
})();
