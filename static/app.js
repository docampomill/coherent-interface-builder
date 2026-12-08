// Page logic. No science here: every change goes to /api/build and the reply is drawn.

const OPTIONS = JSON.parse(document.getElementById("options").textContent);
const $ = (id) => document.getElementById(id);
const GREEK = { A: "α", B: "β", C: "γ" };
const siteLabel = (e, s) => (["C", "N"].includes(e) ? GREEK[s] : s);
const color = (e) => "#" + ($3Dmol.elementColors.Jmol[e] ?? 0x999999).toString(16).padStart(6, "0");
const fmt = (v, d = 3) => (v === null || v === undefined ? "–" : Number(v).toFixed(d));
const pct = (v) => `${v >= 0 ? "+" : "−"}${Math.abs(100 * v).toFixed(2)} %`;

const state = { last: null, planes: null, plane: 0, result: null, relaxed: null, show: "built", auto: null };   // auto: last stacking = auto result   // result: last MACE job; relaxed: same, if it relaxed
const RELAX_IDS = ["model", "head", "dispersion", "fmax", "max_steps", "fixed_layers", "relax_cell", "ionic_relaxation", "single_point", "work_of_adhesion"];
// Relaxation modes, exactly one checked: a single point (the default), atoms only, or atoms + in-plane cell. The
// backend has single_point and relax_cell; ionic relaxation is neither of them.
const MODES = ["single_point", "ionic_relaxation", "relax_cell"];

/* ---------- helpers ---------- */

function debounce(fn, ms) {
  let timer;
  return (...args) => { clearTimeout(timer); timer = setTimeout(() => fn(...args), ms); };
}

async function api(path, body) {
  const res = await fetch(path, { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(body) });
  const data = await res.json().catch(() => ({}));
  if (!res.ok) throw new Error(data.error || `${res.status} ${res.statusText}`);
  return data;
}

function h(tag, attrs = {}, ...children) {
  const node = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (k.startsWith("on")) node.addEventListener(k.slice(2), v);
    else if (v !== null && v !== undefined && v !== false) node.setAttribute(k, v === true ? "" : v);
  }
  node.append(...children.flat().filter((c) => c !== null && c !== undefined));
  return node;
}

function showError(message) {
  $("error").textContent = message || "";
  $("error").hidden = !message;
}

function saveFile(name, text, type = "application/octet-stream") {
  const a = h("a", { href: URL.createObjectURL(new Blob([text], { type })), download: name });
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}

const subscripts = (text) => text.replace(/(\d+)/g, "<sub>$1</sub>");
const radio = (name) => document.querySelector(`input[name=${name}]:checked`).value;

/* ---------- inputs <-> form ---------- */

function collectInputs() {
  const d = OPTIONS.defaults;
  const num = (id, fallback) => ($(id).value.trim() === "" ? fallback : Number($(id).value));
  const sheet = (id) => (Number($(id).value) === Number($(id).placeholder) ? 0 : num(id, 0));   // the sheet's a goes as 0
  return {
    mxene: $("mxene").value,
    termination: radio("termination"),
    o_site: $("o_site").value,
    stacking: radio("stacking"),
    sites: $("sites").value.trim().toUpperCase(),
    mxene_a: sheet("mxene_a"),                // 0: the spreadsheet's
    vacuum: num("vacuum", d.vacuum),
    metal: $("metal").value,
    metal_a: sheet("metal_a"),
    metal_layers: num("metal_layers", d.metal_layers),
    metal_site: $("metal_site").value,
    metal_stacking: $("metal_stacking").value,
    gap: num("gap", d.gap),
    shift: [num("shift_x", 0), num("shift_y", 0)],
    tol: num("tol", d.tol),
    max_replicas: num("max_replicas", d.max_replicas),
    model: $("model").value.trim() || d.model,
    head: $("head").value,
    dispersion: $("dispersion").checked,
    fmax: num("fmax", d.fmax),
    max_steps: num("max_steps", d.max_steps),
    fixed_layers: num("fixed_layers", d.fixed_layers),
    relax_cell: $("relax_cell").checked,
    single_point: $("single_point").checked,
    work_of_adhesion: $("work_of_adhesion").checked,
  };
}

function applyInputs(given) {
  const p = { ...OPTIONS.defaults, ...given };
  if (given.relax_cell !== undefined && given.single_point === undefined) p.single_point = false;   // a file from before single points
  const old = /^(.+[CN]\d*)O2$/.exec(p.mxene);   // a file from before terminations: Mo2TiC2O2 = Mo2TiC2 + O
  if (old && given.termination === undefined) [p.mxene, p.termination] = [old[1], "O"];
  if (p.sites && given.stacking === undefined) p.stacking = "custom";
  $("mxene").value = p.mxene;
  document.querySelector(`input[name=termination][value=${p.termination}]`).checked = true;
  $("o_site").value = p.o_site;
  document.querySelector(`input[name=stacking][value=${p.stacking}]`).checked = true;
  $("sites").value = p.sites || "";
  $("mxene_a").value = p.mxene_a || "";
  $("metal_a").value = p.metal_a || "";
  oSiteState();
  $("metal").value = p.metal;
  $("metal_site").value = p.metal_site;
  $("metal_stacking").value = p.metal_stacking;
  for (const k of ["vacuum", "metal_layers", "gap", "tol", "max_replicas", "model", "head", "fmax", "max_steps", "fixed_layers"]) $(k).value = p[k];
  for (const k of ["dispersion", "work_of_adhesion"]) $(k).checked = p[k];
  $("single_point").checked = Boolean(p.single_point);
  $("relax_cell").checked = Boolean(p.relax_cell) && !p.single_point;
  $("ionic_relaxation").checked = !p.relax_cell && !p.single_point;
  relaxLabel();
  [$("shift_x").value, $("shift_y").value] = p.shift;
}

/* ---------- build ---------- */

const rebuild = debounce(async () => {
  const auto = radio("stacking") === "auto";
  $("stackingAuto").hidden = !auto;
  if (auto) $("stackingAuto").textContent = "Relaxing AβC and AβA of the free MXene with MACE…";
  try {
    state.last = await api("/api/build", { inputs: collectInputs() });
    showError("");
  } catch (err) {
    showError(err.message);
    if (auto) $("stackingAuto").textContent = "";
    return;
  }
  await showBuilt();
}, 200);

// Draws a build (state.last): the readout, tables and viewer.
async function showBuilt() {
  const o = state.last.outputs;
  if (o.mxene.stacking_auto) {                    // select the stacking it found; no rebuild, the structure has it
    state.auto = { ...o.mxene.stacking_auto, mxene: o.mxene.formula };
    document.querySelector(`input[name=stacking][value=${o.mxene.stacking}]`).checked = true;
  }
  if (radio("stacking") !== "custom") $("sites").value = o.mxene.sites_string;   // a preset writes its string
  // The a fields show the value in use, so their arrows step from it; the sheet's value goes back as 0.
  $("mxene_a").placeholder = o.mxene.a_sheet;
  $("metal_a").placeholder = o.metal.a_sheet;
  if ($("mxene_a").value === "") $("mxene_a").value = o.mxene.a;
  if ($("metal_a").value === "") $("metal_a").value = o.metal.a;
  renderStackingAuto(o);
  const oSites = Object.entries(o.mxene.o_sites).map(([side, s]) => `${side} O ${s}`).join(", ");
  $("mxeneSource").textContent = `${o.mxene.formula}: a = ${o.mxene.a} Å` + (o.mxene.a === o.mxene.a_sheet ? "" : ` (spreadsheet ${o.mxene.a_sheet} Å)`)
    + ` from the ${o.mxene.a_row} row (${o.mxene.family}; ${o.mxene.source})` + (oSites ? `; ${oSites}.` : ".");
  $("metalSource").textContent = `${o.metal.name}, ${o.metal.structure} ${o.metal.space_group}, a = ${o.metal.a} Å`
    + (o.metal.a === o.metal.a_sheet ? "" : ` (spreadsheet ${o.metal.a_sheet} Å)`)
    + `, a₁₁₁ = ${fmt(o.metal.a111, 4)} Å, d₁₁₁ = ${fmt(o.metal.d111, 4)} Å (${o.metal.source}).`;
  renderReadout(o);
  renderSupercell(o);
  renderLayers(o);
  renderFiles(o);
  if (state.planes) await loadPlanes(); else draw();
}

// stacking = auto: both stackings of the free MXene, relaxed with MACE (relax.stacking_energies). Shown while
// the MXene and the stacking it chose stay selected.
function renderStackingAuto(o) {
  const a = state.auto;
  const shown = a && a.mxene === o.mxene.formula && a.chosen === o.mxene.stacking;
  $("stackingAuto").hidden = !shown;
  if (!shown) return;
  const name = (s) => (s === "ABC" ? "AβC" : "AβA");
  const e = a.per_formula_unit;
  $("stackingAuto").textContent = `${name(a.chosen)} chosen. Free MXene, ionically relaxed: AβC ${fmt(e.ABC, 4)}, AβA ${fmt(e.ABA, 4)} eV per formula unit `
    + `(AβA − AβC = ${fmt(a.delta_per_formula_unit, 4)} eV; ${a.model}, ${a.head}${a.dispersion ? " + D3(BJ)" : ""}).`;
}

// The viewer shows the built structure (with planes, if any), the relaxed one, the relaxed one over the
// faded built one, or both side by side.
function draw() {
  const r = state.relaxed;
  $("arrowWrap").hidden = !(r && state.show === "overlay");
  if (!r || state.show === "built") Viewer.draw(state.last.structure, { planes: state.planes, selected: state.plane });
  else if (state.show === "relaxed") Viewer.draw(r.structure);
  else if (state.show === "overlay") Viewer.draw(r.structure, { ghost: r.initial, arrows: Number($("arrowScale").value) });
  else Viewer.draw(r.initial, { right: r.structure });
}

function setShow(name) {
  state.show = name;
  press("show", name);
  draw();
}

function renderReadout(o) {
  $("formula").innerHTML = `${subscripts(o.metal.symbol)}(111) / ${subscripts(o.mxene.formula)}(0001)`;
  $("sequence").innerHTML = o.mxene.layers.map((e, i) => `${e}(${siteLabel(e, o.mxene.sites[i])})`).join(" ")
    + `<span class="bar">|</span>` + o.metal.sites.map((s) => `${o.metal.symbol}(${s})`).join(" ");
  const [bx, by, bz] = o.interface.box;
  const chips = [o.interface.formula, `${o.interface.n_atoms} atoms`, `${fmt(bx, 2)} × ${fmt(by, 2)} × ${fmt(bz, 2)} Å`,
    `εx ${pct(o.supercell.x.strain)}`, `εy ${pct(o.supercell.y.strain)}`];
  $("chips").replaceChildren(...chips.map((c) => h("span", { class: "chip" }, c)));
}

function renderSupercell(o) {
  $("supercellBody").replaceChildren(...[["x", o.mxene.cell[0], o.metal.cell[0]], ["y", o.mxene.cell[1], o.metal.cell[1]]].map(([axis, Lmx, Lm]) => {
    const m = o.supercell[axis];
    return h("tr", {}, h("td", {}, axis),
      h("td", { class: "num" }, `${m.mxene} × ${fmt(Lmx, 4)}`), h("td", { class: "num" }, `${m.metal} × ${fmt(Lm, 4)}`),
      h("td", { class: "num" }, fmt(m.length, 4)), h("td", { class: "num" }, pct(m.strain)));
  }));
}

function layerCell(layer) {
  const elements = Object.keys(layer.species);
  const name = layer.site ? `${elements[0]} (${siteLabel(elements[0], layer.site)})` : elements.join(" + ");
  return h("td", { class: "layer" }, elements.map((e) => h("span", { class: "dot", style: `background:${color(e)}` })), name);
}

function renderLayers(o) {
  const L = o.interface.layers;
  $("layerBody").replaceChildren(...[...L].reverse().map((layer) => {
    const below = L[layer.index - 1];
    return h("tr", { class: layer.part === "metal" ? "metal" : null },
      h("td", {}, String(layer.index)),
      layerCell(layer),
      h("td", { class: "num" }, Object.entries(layer.species).map(([e, n]) => `${e}${n}`).join(" ")),
      h("td", { class: "num" }, fmt(layer.z)), h("td", { class: "num" }, below ? fmt(layer.z - below.z) : "–"));
  }));
}

function renderFiles(o) {
  $("files").replaceChildren(
    ...Object.entries(o.files).map(([name, text]) => h("button", { type: "button", class: "secondary", onclick: () => saveFile(name, text) }, name)),
    h("button", { type: "button", class: "secondary", onclick: () =>
      saveFile("outputs.json", JSON.stringify(o, null, 2) + "\n", "application/json") }, "outputs.json"));
}

/* ---------- atomic planes ---------- */

function hkl() {
  return ["ph", "pk", "pl"].map((id) => Number($(id).value) || 0);
}

function millerText(indices) {
  return "(" + indices.map((v) => (v < 0 ? `<span class="bar-over">${-v}</span>` : v)).join("") + ")";
}

async function loadPlanes() {
  try {
    state.planes = await api("/api/planes", { inputs: collectInputs(), part: radio("plane_part"), hkl: hkl(),
                                              repeat: [Viewer.repeat, Viewer.repeat] });
    showError("");
  } catch (err) {
    showError(err.message);
    return;
  }
  state.plane = Math.min(state.plane, state.planes.planes.length - 1);
  renderPlanes();
  setShow("built");
}

function renderPlanes() {
  const p = state.planes;
  const n = p.planes.length;
  $("planeInfo").hidden = false;
  $("planeSummary").innerHTML = `${p.part === "mxene" ? "MXene" : "Metal"} ${millerText(p.hkl)}: d = ${fmt(p.d, 4)} Å, `
    + `${n} distinct atomic plane${n > 1 ? "s" : ""} per period. Normal (${p.normal.map((v) => fmt(v, 3)).join(", ")}).`;
  $("planeRows").replaceChildren(...p.planes.map((pl, k) => h("tr", { class: k === state.plane ? "selected" : null },
    h("td", {}, h("input", { type: "radio", name: "plane", checked: k === state.plane, "aria-label": `Highlight plane ${k + 1}`,
      onchange: () => { state.plane = k; renderPlanes(); setShow("built"); } })),
    h("td", {}, String(k + 1)), h("td", { class: "num" }, fmt(pl.position, 3)),
    h("td", {}, Object.entries(pl.species).map(([e, c]) => `${e}${c > 1 ? c : ""}`).join(" ")),
    h("td", {}, pl.layers.join(", ")))));
}

function hidePlanes() {
  state.planes = null;
  $("planeInfo").hidden = true;
  draw();
}

/* ---------- relaxation ---------- */

// The button says what the checked mode will do.
function relaxLabel() {
  $("relaxBtn").textContent = $("single_point").checked ? "Compute energy" : "Relax";
}

function clearRelaxed() {
  if (!state.result) return;
  state.result = state.relaxed = null;
  $("relaxPanel").hidden = true;
  $("comparePanel").hidden = true;
  $("metalScan").hidden = true;
  $("relaxStatus").textContent = "";
  document.querySelectorAll("[data-show]:not([data-show=built])").forEach((b) => { b.disabled = true; });
  if (state.last) renderFiles(state.last.outputs);
  if (state.show !== "built") setShow("built");
}

// optimize: the metal placement scan of relax.optimize_metal, a job like a relaxation.
async function startRelax(optimize = false) {
  clearRelaxed();
  try {
    await api("/api/relax", { inputs: { ...collectInputs(), optimize_metal: optimize } });
    showError("");
  } catch (err) {
    showError(err.message);
    return;
  }
  $("relaxBtn").disabled = $("optimizeMetalBtn").disabled = true;
  $("stopBtn").hidden = false;
  $("relaxStatus").textContent = `Loading MACE ${collectInputs().model}…`;
  let seen = 0;
  while (true) {
    await new Promise((r) => setTimeout(r, 1000));
    const job = await (await fetch(`/api/relax?since=${seen}`)).json();
    seen = job.n_events;
    const last = job.events.at(-1);
    if (last) $("relaxStatus").textContent = (last.candidate ? `Placement ${last.candidate}/${last.of}: ${last.metal_site}, ${last.metal_stacking} · ` : "")
      + (last.part ? `Separated ${last.part === "mxene" ? "MXene" : "metal"} · ` : "")
      + `Step ${last.step} · E = ${fmt(last.energy, 4)} eV · fmax = ${fmt(last.fmax, 4)} eV/Å`;
    if (job.state === "running") continue;
    $("relaxBtn").disabled = $("optimizeMetalBtn").disabled = false;
    $("stopBtn").hidden = true;
    if (job.state === "error") { showError(job.error); $("relaxStatus").textContent = ""; return; }
    state.result = job.result;
    if (job.result.outputs.metal_scan) {            // select the placement it kept and show its built structure
      const chosen = job.result.outputs.metal_scan.chosen;
      $("metal_site").value = chosen.metal_site;
      $("metal_stacking").value = chosen.metal_stacking;
      state.last = { outputs: job.result.outputs, structure: job.result.initial };
      await showBuilt();
      renderMetalScan(job.result.outputs.metal_scan);
    }
    renderRelaxation(job.result.outputs);
    renderFiles(job.result.outputs);
    if (job.result.outputs.comparison) {            // a single point has no relaxed structure to show
      state.relaxed = job.result;
      renderComparison(job.result.outputs);
      document.querySelectorAll("[data-show]").forEach((b) => { b.disabled = false; });
      setShow("relaxed");
    }
    return;
  }
}

function renderMetalScan(scan) {
  const arrow = (s) => (s === "ABC" ? "A → B → C" : "A → C → B");
  $("metalScanRows").replaceChildren(...scan.candidates.map((c) => h("tr",
    { class: c.metal_site === scan.chosen.metal_site && c.metal_stacking === scan.chosen.metal_stacking ? "selected" : null },
    h("td", {}, c.metal_site), h("td", {}, arrow(c.metal_stacking)), h("td", {}, c.sites.join(" ")),
    h("td", { class: "num" }, fmt(c.energy, 4)), h("td", { class: "num" }, fmt(c.delta, 4)), h("td", { class: "num" }, fmt(c.delta_per_area, 3)))));
  $("metalScanNote").textContent = `${scan.mode}${scan.stopped ? `; stopped after ${scan.candidates.length} of 6, lowest of those finished selected` : ""}. `
    + "ΔE is from the lowest; per interface area " + `${fmt(scan.area, 2)} Å².`;
  $("metalScan").hidden = false;
}

function renderRelaxation(o) {
  const r = o.relaxation;
  const model = `${o.inputs.model} (${o.inputs.head})${o.inputs.dispersion ? " + D3(BJ)" : ""}`;
  if (r.single_point) {
    const rows = [
      ["Status", "single point", "built structure, no ionic relaxation"],
      ["Energy", fmt(r.energy_final, 4), "eV"],
      ["fmax", fmt(r.fmax_final, 4), "eV/Å"],
      ["MXene–metal gap", fmt(r.gap, 3), "Å"],
      ["Fixed atoms", String(r.fixed_atoms), ""],
    ];
    if (r.work_of_adhesion !== undefined) rows.push(["Work of separation, rigid", fmt(r.work_of_adhesion, 3), "J/m²"]);
    $("relaxBody").replaceChildren(...rows.map(([k, v, u]) => h("tr", {}, h("td", {}, k), h("td", { class: "num" }, v), h("td", {}, u))));
    $("relaxStatus").textContent = `${model}: single point, E = ${fmt(r.energy_final, 4)} eV.`;
    $("relaxPanel").hidden = false;
    return;
  }
  const rows = [
    ["Status", r.stopped ? "stopped" : r.converged ? "converged" : "not converged", `${r.n_steps} steps`],
    ["Energy", `${fmt(r.energy_initial, 4)} → ${fmt(r.energy_final, 4)}`, "eV"],
    ["fmax", fmt(r.fmax_final, 4), "eV/Å"],
    ["Cell a, b, γ", `${fmt(r.cell.a, 4)}, ${fmt(r.cell.b, 4)}, ${fmt(r.cell.gamma, 2)}`, "Å, Å, °"],
    ["MXene–metal gap", fmt(r.gap, 3), "Å"],
    ["Fixed atoms", String(r.fixed_atoms), ""],
  ];
  if (r.work_of_adhesion !== undefined) rows.push(["Work of separation, rigid", fmt(r.work_of_adhesion, 3), "J/m²"]);
  if (r.work_of_adhesion_relaxed !== undefined) {
    const s = r.separated;
    const parts = ["metal", "mxene"].map((k) => `${k === "mxene" ? "MXene" : "metal"} ${s[k].converged ? "converged" : "not converged"} in ${s[k].n_steps}`);
    rows.push(["Work of adhesion", fmt(r.work_of_adhesion_relaxed, 3), `J/m² (${parts.join(", ")} steps)`]);
  }
  $("relaxBody").replaceChildren(...rows.map(([k, v, u]) => h("tr", {}, h("td", {}, k), h("td", { class: "num" }, v), h("td", {}, u))));
  $("relaxStatus").textContent = `${model}: ${rows[0][1]} after ${r.n_steps} steps.`;
  $("relaxPanel").hidden = false;
}

// Built vs relaxed, from outputs.comparison (computed in relax.py).
function renderComparison(o) {
  const c = o.comparison;
  const signed = (v) => `${v < 0 ? "−" : "+"}${fmt(Math.abs(v))}`;
  const big = (v) => (v !== null && Math.abs(v) >= 0.1 ? "num big" : "num");
  const change = (pair, unit, d = 3) => `${fmt(pair.initial, d)} → ${fmt(pair.relaxed, d)} ${unit} (${signed(pair.relaxed - pair.initial)})`;
  const top = c.max_displacement;
  const where = (a) => `${a.part === "mxene" ? "MXene" : "metal"}, layer ${a.layer}`;
  const [c0, c1] = [c.cell.initial, c.cell.relaxed];
  const rows = [
    ["Max |Δr|", `${fmt(top.norm)} Å`, `${top.species} #${top.atom}, ${where(top)}`],
    ["RMS |Δr|", `${fmt(c.rms_displacement)} Å`, ""],
    ["Max |Δr|, MXene", `${fmt(c.max_displacement_part.mxene)} Å`, ""],
    [`Max |Δr|, ${o.metal.symbol} slab`, `${fmt(c.max_displacement_part.metal)} Å`, ""],
    ["MXene–metal gap", change(c.gap, "Å"), ""],
    ["MXene thickness", change(c.mxene_thickness, "Å"), "bottom to top layer"],
    ["Cell a, b, γ", `${fmt(c0.a, 4)}, ${fmt(c0.b, 4)}, ${fmt(c0.gamma, 2)} → ${fmt(c1.a, 4)}, ${fmt(c1.b, 4)}, ${fmt(c1.gamma, 2)}`, "Å, Å, °"],
  ];
  $("compareChip").textContent = `max |Δr| ${fmt(top.norm)} Å · RMS ${fmt(c.rms_displacement)} Å`;
  $("compareBody").replaceChildren(...rows.map(([k, v, note]) =>
    h("tr", {}, h("td", {}, k), h("td", { class: "num" }, v), h("td", { class: "hint" }, note))));

  const built = o.interface.layers;
  $("compareLayers").replaceChildren(...[...c.layers].reverse().map((L) => {
    const dSpacing = L.spacing_initial === null ? null : L.spacing_relaxed - L.spacing_initial;
    return h("tr", { class: L.part === "metal" ? "metal" : null },
      h("td", {}, String(L.index)), layerCell(built[L.index]),
      h("td", { class: "num" }, fmt(L.z_initial)), h("td", { class: "num" }, fmt(L.z_relaxed)), h("td", { class: big(L.dz) }, signed(L.dz)),
      h("td", { class: "num" }, fmt(L.spacing_initial)), h("td", { class: "num" }, fmt(L.spacing_relaxed)),
      h("td", { class: big(dSpacing) }, dSpacing === null ? "–" : signed(dSpacing)),
      h("td", { class: "num" }, fmt(L.rumpling)), h("td", { class: "num" }, fmt(L.slide)), h("td", { class: "num" }, fmt(L.mean_displacement)));
  }));
  $("compareAtoms").replaceChildren(...c.largest.map((a) => h("tr", {},
    h("td", { class: "num" }, String(a.atom)),
    h("td", {}, h("span", { class: "dot", style: `background:${color(a.species)}` }), a.species),
    h("td", {}, where(a)),
    ...a.displacement.map((v) => h("td", { class: "num" }, signed(v))),
    h("td", { class: big(a.norm) }, fmt(a.norm)))));
  $("comparePanel").hidden = false;
}

/* ---------- viewer ---------- */

const Viewer = (() => {
  const OPTIONS3D = { backgroundColor: "white", orthographic: true, antialias: true };
  const viewer = $3Dmol.createViewer($("viewer"), OPTIONS3D);
  const ROTATION = { "side-x": [-Math.SQRT1_2, 0, 0, Math.SQRT1_2], "side-y": [-0.5, -0.5, -0.5, 0.5], top: [0, 0, 0, 1] };
  const BALL = { sphere: { scale: 0.3, colorscheme: "Jmol" }, stick: { radius: 0.1, colorscheme: "Jmol" } };
  let rotation = ROTATION["side-x"], last = null, model = null;
  let second = null, split = false;          // right pane of the side-by-side view, made on first use

  function images(s) {
    const [a1, a2] = s.cell, atoms = [];
    for (let i = 0; i < self.repeat; i++) for (let j = 0; j < self.repeat; j++) {
      s.positions.forEach(([x, y, z], k) => atoms.push({ elem: s.symbols[k], layer: s.layers[k], part: s.parts[k],
        x: x + i * a1[0] + j * a2[0], y: y + i * a1[1] + j * a2[1], z }));
    }
    return atoms;
  }

  function cellEdges(c) {
    const corner = (f) => ({ x: f[0] * c[0][0] + f[1] * c[1][0], y: f[0] * c[0][1] + f[1] * c[1][1], z: f[2] * c[2][2] });
    const fr = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0], [0, 0, 1], [1, 0, 1], [0, 1, 1], [1, 1, 1]];
    const edges = [];
    fr.forEach((p, i) => fr.forEach((q, j) => {
      if (i < j && p.filter((v, d) => v !== q[d]).length === 1) edges.push([corner(p), corner(q)]);
    }));
    return edges;
  }

  const xyz = (atoms) => `${atoms.length}\n\n${atoms.map((a) => `${a.elem} ${a.x} ${a.y} ${a.z}`).join("\n")}`;

  function drawPlanes(viewer, planes, selected) {
    const [nx, ny, nz] = planes.normal;
    for (const shape of planes.polygons) {
      const v = shape.vertices.map(([x, y, z]) => ({ x, y, z }));
      const on = shape.plane === selected;
      const fan = (flip) => v.slice(1, -1).flatMap((_, k) => (flip ? [0, k + 2, k + 1] : [0, k + 1, k + 2]));
      for (const sign of [1, -1]) {     // one face per side, so both sides are lit
        viewer.addCustom({ vertexArr: v, normalArr: v.map(() => ({ x: sign * nx, y: sign * ny, z: sign * nz })),
          faceArr: fan(sign < 0), color: on ? "#c9a25e" : "#d9c9a6", alpha: on ? 0.5 : 0.18 });
      }
      v.forEach((p, k) => viewer.addCylinder({ start: p, end: v[(k + 1) % v.length], radius: on ? 0.05 : 0.025,
        color: on ? "#6b532c" : "#b39a6c", fromCap: 1, toCap: 1 }));
    }
  }

  function onPlane(atom, planes, selected) {
    if (atom.part !== planes.part) return false;
    const t = ((atom.x * planes.normal[0] + atom.y * planes.normal[1] + atom.z * planes.normal[2]) - planes.planes[selected].position) / planes.d;
    return Math.abs(t - Math.round(t)) * planes.d < 0.05;
  }

  function fit() {
    viewer.zoomTo({ model });
    const view = viewer.getView();
    view.splice(4, 4, ...rotation);
    viewer.setView(view);
    viewer.zoomTo({ model });
    viewer.render();
    if (split) { second.setView(viewer.getView()); second.render(); }
  }

  // One structure into one 3Dmol viewer. ghost: the built structure drawn faded under s, with displacement
  // arrows scaled by `arrows` (0 = none). Returns the model of s.
  function scene(v, s, { planes = null, selected = 0, ghost = null, arrows = 0 } = {}) {
    const atoms = images(s);
    v.clear();
    const m = v.addModel(xyz(atoms), "xyz");
    v.setStyle({ model: m }, BALL);
    if (planes) {
      const marked = atoms.map((a, k) => (onPlane(a, planes, selected) ? k : -1)).filter((k) => k >= 0);
      v.setStyle({ model: m, index: marked }, { sphere: { scale: 0.45, colorscheme: "Jmol" }, stick: { radius: 0.1, colorscheme: "Jmol" } });
      drawPlanes(v, planes, selected);
    }
    const before = ghost ? images(ghost) : null;      // same atom order as atoms
    if (before) {
      const g = v.addModel(xyz(before), "xyz");
      v.setStyle({ model: g }, { sphere: { scale: 0.3, colorscheme: "Jmol", opacity: 0.3 } });
      if (arrows) before.forEach((a, k) => {
        const b = atoms[k], d = [b.x - a.x, b.y - a.y, b.z - a.z];
        if (Math.hypot(...d) < 0.005) return;
        v.addArrow({ start: { x: a.x, y: a.y, z: a.z }, end: { x: a.x + arrows * d[0], y: a.y + arrows * d[1], z: a.z + arrows * d[2] },
          radius: 0.05, radiusRatio: 2.2, mid: 0.7, color: "#b3261e" });
      });
    }
    if ($("showCell").checked) {
      cellEdges(s.cell).forEach(([start, end]) => v.addCylinder({ start, end, radius: 0.04, color: "#9aa1ad", fromCap: 1, toCap: 1 }));
    }
    v.setHoverable({ model: m }, true, (atom, view) => {
      const a = atoms[atom.index], b = before?.[atom.index];
      const moved = b ? `, |Δr| ${fmt(Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z))} Å` : "";
      if (!atom.label) atom.label = view.addLabel(`${a.elem}, ${a.part === "mxene" ? "MXene" : "metal"}, layer ${a.layer}${moved}`,
        { position: atom, inFront: true, fontSize: 12, fontColor: "white", backgroundColor: "#1c2230", backgroundOpacity: 0.85 });
    }, (atom, view) => { if (atom.label) { view.removeLabel(atom.label); delete atom.label; } });
    return m;
  }

  // opts: planes and selected (built structure), ghost and arrows (overlay), right (second pane, same camera).
  function draw(s, opts = {}) {
    if (!s) return;
    if (last) rotation = viewer.getView().slice(4, 8);
    last = { s, opts };
    split = Boolean(opts.right);
    $("stage").classList.toggle("split", split);
    $("viewer2").hidden = !split;
    if (split && !second) {
      second = $3Dmol.createViewer($("viewer2"), OPTIONS3D);
      viewer.linkViewer(second);
      second.linkViewer(viewer);
    }
    viewer.resize();
    model = scene(viewer, s, opts);
    if (split) { second.resize(); scene(second, opts.right); }
    else if (second) { second.clear(); }
    fit();
    $("legend").replaceChildren(...[...new Set(s.symbols)].map((e) =>
      h("span", {}, h("span", { class: "dot", style: `background:${color(e)}` }), e)),
      ...(opts.ghost ? [h("span", { class: "hint" }, `Faded: built positions${opts.arrows ? `; arrows: displacement ×${opts.arrows}` : ""}`)] : []));
  }

  const self = {
    repeat: 1,
    draw,
    orient(name) { rotation = ROTATION[name]; fit(); },
    redraw() { if (last) draw(last.s, last.opts); },
    resize() { viewer.resize(); viewer.render(); if (split) { second.resize(); second.render(); } },
  };
  return self;
})();

function press(attr, value) {
  document.querySelectorAll(`[data-${attr}]`).forEach((b) => b.setAttribute("aria-pressed", String(b.dataset[attr] === String(value))));
}

/* ---------- wiring ---------- */

function oSiteState() { $("o_site").disabled = radio("termination") !== "O"; }

$("form").addEventListener("input", (ev) => {
  const t = ev.target;
  if (["ph", "pk", "pl", "load"].includes(t.id) || t.name === "plane") return;
  if (t.id === "sites") {                          // built on change (Enter or leaving the field), not per keystroke
    document.querySelector("input[name=stacking][value=custom]").checked = true;
    return;
  }
  if (t.id === "mxene" || t.name === "termination") {   // another layer count: back to a preset, the sheet's a
    if (radio("stacking") === "custom") document.querySelector("input[name=stacking][value=ABC]").checked = true;
    $("mxene_a").value = "";
    oSiteState();
  }
  if (t.id === "metal") $("metal_a").value = "";
  if (t.name === "plane_part") { if (state.planes) { state.plane = 0; loadPlanes(); } return; }
  clearRelaxed();
  // The MACE settings change the build only through stacking = auto (the model name once it is committed, below);
  // fixed_layers sets the Selective dynamics flags of the built POSCAR.
  if (!RELAX_IDS.includes(t.id) || t.id === "fixed_layers" ||
      (["head", "dispersion"].includes(t.id) && radio("stacking") === "auto")) rebuild();
});
$("model").addEventListener("change", () => { if (radio("stacking") === "auto") rebuild(); });
$("sites").addEventListener("change", () => { clearRelaxed(); rebuild(); });

document.querySelectorAll("[data-view]").forEach((b) =>
  b.addEventListener("click", () => { press("view", b.dataset.view); Viewer.orient(b.dataset.view); }));
document.querySelectorAll("[data-repeat]").forEach((b) => b.addEventListener("click", () => {
  press("repeat", b.dataset.repeat);
  Viewer.repeat = Number(b.dataset.repeat);
  if (state.planes) loadPlanes(); else Viewer.redraw();
}));
document.querySelectorAll("[data-hkl]").forEach((b) => b.addEventListener("click", () => {
  [$("ph").value, $("pk").value, $("pl").value] = b.dataset.hkl.split(",");
  state.plane = 0;
  loadPlanes();
}));
$("showPlanes").addEventListener("click", () => { state.plane = 0; loadPlanes(); });
$("hidePlanes").addEventListener("click", hidePlanes);
$("showCell").addEventListener("change", () => Viewer.redraw());
document.querySelectorAll("[data-show]").forEach((b) => b.addEventListener("click", () => setShow(b.dataset.show)));
$("arrowScale").addEventListener("change", draw);
$("relaxBtn").addEventListener("click", () => startRelax());
$("optimizeMetalBtn").addEventListener("click", () => startRelax(true));
for (const id of MODES) $(id).addEventListener("change", () => {     // like radio buttons: the clicked one stays checked
  for (const other of MODES) $(other).checked = other === id;
  relaxLabel();
});
$("stopBtn").addEventListener("click", () => fetch("/api/relax/stop", { method: "POST" }));
$("saveInputs").addEventListener("click", () =>
  saveFile("inputs.json", JSON.stringify(collectInputs(), null, 2) + "\n", "application/json"));
$("load").addEventListener("change", async (ev) => {
  try {
    const data = JSON.parse(await ev.target.files[0].text());
    applyInputs(data.inputs ?? data);          // outputs.json carries its inputs
    clearRelaxed();
    rebuild();
  } catch (err) {
    showError(`Could not read that file: ${err.message}`);
  }
  ev.target.value = "";
});
window.addEventListener("resize", debounce(() => Viewer.resize(), 150));

applyInputs(OPTIONS.defaults);
rebuild();
