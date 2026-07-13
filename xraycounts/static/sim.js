/* Form wiring, /api/simulate + /api/scale calls, spectrum plot, tables. */
(function () {
  const $ = (id) => document.getElementById(id);
  let lastResult = null, lastInputs = null, timer = null;

  function num(id) {
    const v = parseFloat($(id).value);
    if (!isFinite(v)) throw new Error("bad number in " + id);
    return v;
  }

  function readInputs() {
    const components = [];
    document.querySelectorAll("#components .comp-row").forEach((row) => {
      const f = row.querySelector(".c-formula").value.trim();
      const w = parseFloat(row.querySelector(".c-wt").value);
      if (f && isFinite(w) && w > 0) components.push({ formula: f, wt: w });
    });
    return {
      flux: num("flux"), energy: num("energy"), components,
      comp_mode: $("comp_mode").value, solvent: $("solvent").value,
      density: num("density"), thickness_um: num("thickness"),
      incident_angle_deg: num("alpha"), theta_deg: num("theta"),
      plane: $("plane").value, distance_mm: num("distance"),
      det_diameter_mm: num("det_d"), medium: $("medium").value,
      beam_v_mm: num("beam_v"), pol_percent: num("pol"),
      be_um: num("be_um"), si_um: num("si_um"), fwhm: num("fwhm"),
    };
  }

  async function simulate() {
    let inp;
    try { inp = readInputs(); } catch (e) { return showError(e.message); }
    if (!inp.components.length) return showError("add at least one sample component");
    const body = { ...inp, be_window_um: inp.be_um, si_thickness_um: inp.si_um,
                   fwhm_mn_ka_ev: inp.fwhm, spectrometer: specBody() };
    delete body.be_um; delete body.si_um; delete body.fwhm;
    let resp;
    try {
      resp = await fetch("/api/simulate", { method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(body) });
    } catch (e) { return showError("backend unreachable: " + e.message); }
    if (!resp.ok) {
      const d = await resp.json().catch(() => ({}));
      return showError(typeof d.detail === "string" ? d.detail
                       : JSON.stringify(d.detail || resp.status));
    }
    const res = await resp.json();
    showError(null);
    lastResult = res; lastInputs = inp;
    populateLineSelect(res);
    Schematic.render(inp, res);
    renderSpectrum(res);
    renderChannels(res);
    renderSpectrometer(res);
  }

  function specBody() {
    if (!$("spec_on").checked) return null;
    const [element, line] = ($("spec_line").value || "Fe|Ka1").split("|");
    return { element, line, cut: $("spec_cut").value,
             efficiency: parseFloat($("spec_eff").value) || 0.1,
             medium: $("spec_medium").value };
  }

  // keep the emission-line dropdown synced to the lines the sample emits
  function populateLineSelect(res) {
    const sel = $("spec_line");
    const prev = sel.value;
    sel.innerHTML = res.channels.filter((c) => c.kind === "fluor")
      .map((c) => `<option value="${c.symbol}|${c.line}">` +
                  `${c.symbol} ${c.line} (${c.energy.toFixed(3)} keV)</option>`)
      .join("");
    if (prev && [...sel.options].some((o) => o.value === prev)) sel.value = prev;
  }

  function renderSpectrometer(res) {
    const panel = $("spec-panel");
    const sp = res.spectrometer;
    panel.hidden = !sp;
    if (!sp) return;
    const warn = $("spec-warn");
    if (sp.error) {
      warn.hidden = false; warn.textContent = sp.error;
      $("spec-totals").innerHTML = ""; $("spec-detail").textContent = "";
      return;
    }
    if (!sp.in_range) {
      warn.hidden = false;
      warn.textContent = `${sp.cut} puts ${sp.element} ${sp.line} ` +
        (sp.bragg_deg ? `at θB = ${sp.bragg_deg.toFixed(1)}°` : "beyond backscattering") +
        ` — outside the 74–88° range.` +
        (sp.suggestions && sp.suggestions.length
          ? " In-range cuts: " + sp.suggestions.map((s) =>
              `${s.cut} (${s.bragg_deg}°)`).join(", ")
          : " No Si/Ge cut reaches this line in range.");
      $("spec-totals").innerHTML = ""; $("spec-detail").textContent = "";
      return;
    }
    warn.hidden = true;
    $("spec-totals").innerHTML =
      stat(sp.bragg_deg.toFixed(2) + "°",
           "Bragg angle " + sp.cut + (sp.auto ? " (auto)" : "")) +
      stat(fmt(sp.rate_on_crystals) + "cps", "on the 7 crystals", "var(--fluor)") +
      stat(fmt(sp.rate_detector) + "cps",
           "at detector (ε = " + sp.efficiency + ")", "var(--accent)") +
      stat((100 * sp.omega_frac_4pi).toFixed(2) + "%", "of 4π collected");
    $("spec-detail").textContent =
      `${sp.element} ${sp.line} at ${sp.line_energy_kev.toFixed(4)} keV · ` +
      `4π emission ${fmt(sp.rate_4pi)}cps · sample–crystal ` +
      `${sp.distance_mm.toFixed(0)} mm (R·sinθB) · ` +
      `${fmt(sp.rate_per_crystal)}cps per crystal · flight-path transmission ` +
      `${(100 * sp.medium_transmission).toPrecision(3)}%`;
  }

  function showError(msg) {
    const e = $("sim-error");
    e.hidden = !msg;
    if (msg) e.textContent = msg;
  }

  const debounced = () => { clearTimeout(timer); timer = setTimeout(simulate, 350); };

  function fmt(r) {
    if (r >= 1e6) return (r / 1e6).toPrecision(3) + " M";
    if (r >= 1e3) return (r / 1e3).toPrecision(3) + " k";
    if (r >= 1) return r.toPrecision(3);
    return r.toExponential(2);
  }

  function renderChannels(res) {
    const tot = res.totals;
    $("totals").innerHTML =
      stat(fmt(tot.fluorescence) + "cps", "fluorescence total", "var(--fluor)") +
      stat(fmt(tot.scatter) + "cps", "scatter total", "var(--scatter)") +
      stat(tot.fluor_to_scatter ? tot.fluor_to_scatter.toPrecision(3) : "—",
           "fluor : scatter") +
      stat(fmt(tot.all) + "cps", "total input rate");
    const xs = $("showxs").checked;
    $("channels-head").innerHTML = "<tr><th>channel</th><th class=\"num\">energy (keV)</th>" +
      "<th class=\"num\">rate (cps)</th>" +
      (xs ? "<th class=\"num\">σ</th><th class=\"num\">ρt_eff (g/cm²)</th>" +
            "<th class=\"num\">T_path</th><th class=\"num\">ε_det</th>" : "") +
      "<th></th></tr>";
    $("xs-caption").hidden = !xs;
    if (xs) $("mu-e0").textContent = res.sample.mu_e0_cm2g.toPrecision(4);
    const tb = $("channels").querySelector("tbody");
    const max = Math.max(...res.channels.map((c) => c.rate), 1e-30);
    tb.innerHTML = res.channels.slice(0, 14).map((c) =>
      `<tr class="kind-${c.kind}"><td>${c.label}</td>` +
      `<td class="num">${c.energy.toFixed(3)}</td>` +
      `<td class="num">${fmt(c.rate)}</td>` +
      (xs ? `<td class="num" title="${c.xs_units}">${c.xs.toPrecision(3)}</td>` +
            `<td class="num">${c.areal_g_cm2.toPrecision(3)}</td>` +
            `<td class="num">${c.path_t.toPrecision(3)}</td>` +
            `<td class="num">${c.det_eff.toPrecision(3)}</td>` : "") +
      `<td style="width:${xs ? 12 : 30}%"><div class="bar" style="width:${
          Math.max(100 * c.rate / max, 0.5)}%"></div></td></tr>`).join("");
    $("notes").innerHTML = res.notes.map((n) => `<li>${n}</li>`).join("");
  }
  const stat = (v, l, col) =>
    `<div class="stat"><b${col ? ` style="color:${col}"` : ""}>${v}</b><span>${l}</span></div>`;

  function renderSpectrum(res) {
    const s = res.spectrum;
    const ymax = Math.max(...s.counts_per_s_per_10ev, 1e-30);
    const log = $("logy").checked;
    // annotate only significant peaks; merge labels closer than 0.15 keV
    const maxRate = Math.max(...res.channels.map((c) => c.rate), 1e-30);
    const marks = [];
    res.channels.filter((c) => c.rate > maxRate / 1e4)
      .sort((a, b) => a.energy - b.energy)
      .forEach((c) => {
        const prev = marks[marks.length - 1];
        if (prev && c.energy - prev.energy < 0.15) {
          if (c.rate > prev.rate) { prev.label = c.label; prev.rate = c.rate; }
        } else marks.push({ energy: c.energy, label: c.label, rate: c.rate });
      });
    Plotly.react("spectrum", [{
      x: s.energy_kev, y: s.counts_per_s_per_10ev, mode: "lines",
      line: { color: "#9b1b30", width: 1.5 }, name: "spectrum",
      hovertemplate: "%{x:.3f} keV — %{y:.3g} cps/10eV<extra></extra>",
    }], {
      margin: { l: 60, r: 10, t: 26, b: 40 },
      xaxis: { title: { text: "energy (keV)" } },
      yaxis: { title: { text: "counts/s per 10 eV" },
               type: log ? "log" : "linear",
               range: log ? [Math.log10(ymax) - 7, Math.log10(ymax) + 0.5]
                          : undefined },
      annotations: placeAnnotations(marks, s, log, ymax),
      paper_bgcolor: "rgba(0,0,0,0)", plot_bgcolor: "rgba(0,0,0,0)",
    }, { displayModeBar: false, responsive: true });
  }

  // greedy label de-overlap: walk peaks left to right, keep each label on the
  // highest of four paper-y tiers that (a) has horizontal room and (b) clears
  // the curve below it; drop the label if no tier works
  function placeAnnotations(marks, s, log, ymax) {
    const n = s.energy_kev.length;
    if (!n) return [];
    const kevPerPx = (s.energy_kev[n - 1] - s.energy_kev[0]) / 1000 || 1e-3;
    const rlo = log ? Math.log10(ymax) - 7 : 0;
    const rhi = log ? Math.log10(ymax) + 0.5 : ymax * 1.05;
    const curveTop = (x0, x1) => {          // curve height (paper y) in [x0, x1]
      let m = 0;
      for (let j = 0; j < n; j++) {
        const e = s.energy_kev[j];
        if (e >= x0 && e <= x1) m = Math.max(m, s.counts_per_s_per_10ev[j]);
      }
      const v = log ? Math.log10(Math.max(m, 1e-30)) : m;
      return (v - rlo) / (rhi - rlo);
    };
    const tiers = [1.0, 0.955, 0.91, 0.865];
    const taken = tiers.map(() => []);      // occupied x-intervals per tier
    const out = [];
    [...marks].sort((a, b) => b.rate - a.rate).forEach((c) => {
      const halfW = (c.label.length * 3.5 + 4) * kevPerPx;  // ~7 px/char + pad
      const clear = curveTop(c.energy - halfW, c.energy + halfW) + 0.045;
      for (let t = 0; t < tiers.length; t++) {
        if (tiers[t] < clear) break;                   // lower tiers hit the curve
        if (taken[t].every(([a, b]) => c.energy + halfW < a || c.energy - halfW > b)) {
          taken[t].push([c.energy - halfW, c.energy + halfW]);
          out.push({ x: c.energy, yref: "paper", y: tiers[t], text: c.label,
                     showarrow: false, font: { size: 10, color: "#6b6b6b" } });
          break;
        }
      }
    });
    return out;
  }

  // ---- distance-scaling section ----
  async function runScale() {
    const body = {
      scatter_rate_r1: parseFloat($("sc_s1").value),
      fluor_rate_r1: parseFloat($("sc_f1").value),
      r1_mm: parseFloat($("sc_r1").value), r2_mm: parseFloat($("sc_r2").value),
      energy: parseFloat($("sc_e0").value), fluor_energy: parseFloat($("sc_ef").value),
      scatter_kind: $("sc_kind").value, theta_deg: parseFloat($("sc_theta").value),
      plane: $("sc_plane").value, det_diameter_mm: parseFloat($("sc_detd").value),
      footprint_mm: parseFloat($("sc_fp").value), medium: $("sc_medium").value,
      pol_percent: parseFloat($("sc_pol").value),
    };
    const resp = await fetch("/api/scale", { method: "POST",
      headers: { "Content-Type": "application/json" }, body: JSON.stringify(body) });
    const out = $("sc_out");
    out.hidden = false;
    if (!resp.ok) {
      const d = await resp.json().catch(() => ({}));
      out.innerHTML = `<div class="error">${JSON.stringify(d.detail || resp.status)}</div>`;
      return;
    }
    const r = await resp.json();
    const row = (l, r1, r2, f) =>
      `<tr><td>${l}</td><td class="num">${r1}</td><td class="num">${r2}</td>` +
      `<td class="num factor">${f}</td></tr>`;
    out.innerHTML = `<table class="listing">
      <thead><tr><th></th><th class="num">@ r₁ = ${body.r1_mm} mm</th>
      <th class="num">@ r₂ = ${body.r2_mm} mm</th><th class="num">factor</th></tr></thead><tbody>` +
      row("scatter (cps)", fmt(body.scatter_rate_r1), fmt(r.scatter_rate_r2),
          r.scatter_factor.toPrecision(4)) +
      row("fluorescence (cps)", fmt(body.fluor_rate_r1), fmt(r.fluor_rate_r2),
          r.fluor_factor.toPrecision(4)) +
      row("fluor : scatter", r.ratio_r1 ? r.ratio_r1.toPrecision(4) : "—",
          r.ratio_r2 ? r.ratio_r2.toPrecision(4) : "—",
          r.ratio_change ? "×" + r.ratio_change.toPrecision(4) : "—") +
      row("solid angle Ω (sr)", r.omega_r1_sr.toPrecision(3),
          r.omega_r2_sr.toPrecision(3),
          (r.omega_r2_sr / r.omega_r1_sr).toPrecision(4)) +
      `</tbody></table>
      <p class="muted">naïve 1/r² factor would be ${r.naive_inverse_square.toPrecision(4)} —
      scatter deviates because the acceptance ${body.r2_mm > body.r1_mm ? "narrows onto" : "widens around"}
      the 90° polarization null; fluorescence deviates only by the exact-solid-angle and
      ${body.medium} transmission terms.</p>` +
      `<ul class="notes">${r.notes.map((n) => `<li>${n}</li>`).join("")}</ul>`;
  }

  function fillScaleFromSim() {
    if (!lastResult || !lastInputs) return;
    const topFluor = lastResult.channels.find((c) => c.kind === "fluor");
    const compton = lastResult.channels.find((c) => c.kind === "compton");
    const elastic = lastResult.channels.find((c) => c.kind === "elastic");
    const multi = lastResult.channels.filter((c) => c.kind === "multiscatter")
      .reduce((s, c) => s + c.rate, 0);
    $("sc_s1").value = lastResult.totals.scatter.toPrecision(4);
    $("sc_f1").value = lastResult.totals.fluorescence.toPrecision(4);
    $("sc_r1").value = lastInputs.distance_mm;
    $("sc_e0").value = lastInputs.energy;
    if (topFluor) $("sc_ef").value = topFluor.energy.toFixed(2);
    const single = (compton ? compton.rate : 0) + (elastic ? elastic.rate : 0);
    $("sc_kind").value = multi > single ? "multiple"
      : (compton && elastic && elastic.rate > compton.rate)
        ? "elastic" : "compton";
    $("sc_theta").value = lastInputs.theta_deg;
    $("sc_plane").value = lastInputs.plane;
    $("sc_detd").value = lastInputs.det_diameter_mm;
    $("sc_fp").value = lastResult.geometry.footprint_mm.toPrecision(2);
    $("sc_medium").value = lastInputs.medium;
    $("sc_pol").value = lastInputs.pol_percent;
  }

  // ---- wiring ----
  document.querySelectorAll(".inputs input, .inputs select").forEach((n) =>
    n.addEventListener("input", debounced));
  $("spec_on").addEventListener("change", () => {
    $("spec-inputs").hidden = !$("spec_on").checked;
    debounced();
  });
  $("comp_mode").addEventListener("change", () => {
    $("solvent-row").hidden = $("comp_mode").value !== "molar";
    document.querySelectorAll("#components .c-wt").forEach((n) =>
      n.title = $("comp_mode").value === "molar" ? "mol/L" : "wt %");
  });
  $("showxs").addEventListener("change", () => lastResult && renderChannels(lastResult));
  $("logy").addEventListener("change", () => lastResult && renderSpectrum(lastResult));
  $("add-comp").addEventListener("click", () => {
    const div = document.createElement("div");
    div.className = "comp-row";
    div.innerHTML = `<input class="c-formula" placeholder="formula">` +
      `<input class="c-wt" type="number" value="1" min="0" step="any" title="wt %">` +
      `<button class="linklike c-del" title="remove">×</button>`;
    $("components").appendChild(div);
    div.querySelectorAll("input").forEach((n) => n.addEventListener("input", debounced));
  });
  $("components").addEventListener("click", (e) => {
    if (e.target.classList.contains("c-del")) {
      e.target.closest(".comp-row").remove();
      debounced();
    }
  });
  Schematic.onChange((c) => {
    if (c.done) { simulate(); return; }
    $("theta").value = c.theta_deg;
    $("distance").value = c.distance_mm;
    try { Schematic.render(readInputs(), lastResult); } catch (e) {}
    debounced();
  });
  $("sc_go").addEventListener("click", runScale);
  $("sc_fill").addEventListener("click", fillScaleFromSim);

  // dev hook: URL params pre-fill inputs before the initial run,
  // e.g. /?theta=20&distance=15&plane=vertical (keys are input/select ids)
  new URLSearchParams(location.search).forEach((v, k) => {
    const n = $(k);
    if (!n || (n.tagName !== "INPUT" && n.tagName !== "SELECT")) return;
    if (n.type === "checkbox") {
      n.checked = v === "1" || v === "true";
      n.dispatchEvent(new Event("change"));
    } else n.value = v;
  });

  simulate();
  // dev hook: /#autorun-scale runs the scaling calc on load (headless checks)
  if (location.hash === "#autorun-scale") setTimeout(runScale, 700);
})();
