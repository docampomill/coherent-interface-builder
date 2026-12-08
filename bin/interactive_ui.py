"""The form of interactive.ipynb: the web app's inputs and results as ipywidgets. Every build runs the
coherentmxmetal Sim2L with simtool.Run.

    from interactive_ui import app; app()
"""
from IPython.display import HTML, display

loading = display(HTML("⏳ Loading the interface builder…"), display_id=True)   # while the imports below run

import base64
import contextlib
import html
import json
import re
import shutil
import sys
import threading
import time
import traceback
import uuid
import warnings
from pathlib import Path

import ipywidgets as w
import matplotlib.pyplot as plt
from ase.data import atomic_numbers
from ase.data.colors import jmol_colors
from ase.io import read
from ase.visualize.plot import plot_atoms
from io import BytesIO, StringIO
from simtool import searchForSimTool, getSimToolInputs, Run
from simtool.experiment import get_experiment
from simtool.run import submitAvailable
from submit_env import use_env_libraries

use_env_libraries()                              # submit --local must find the environment's libstdc++ (see submit_env.py)

loc = searchForSimTool("coherentmxmetal")
schema = getSimToolInputs(loc)
VENUE = "local" if submitAvailable else None     # nanoHUB: submit --local in the run folder (see README)
GREEK = {"A": "α", "B": "β", "C": "γ"}
SPIN_CSS = "@keyframes cib-spin { to { transform: rotate(360deg) } } .cib-spin { display: inline-block; width: 1em; height: 1em; border: 2px solid #ccc; border-top-color: #1f4e79; border-radius: 50%; animation: cib-spin 0.8s linear infinite; vertical-align: -0.15em; margin-right: 0.4em }"
SPIN = "<span class='cib-spin'></span>"                  # loading icon, styled by SPIN_CSS
WIDE, HALF = w.Layout(width="100%"), w.Layout(width="48%")
STYLE = {"description_width": "initial"}
LOG = Path("last_run.log").resolve()                   # absolute: papermill changes directory


def value(name):
    return getattr(schema, name).value


def choice(name, label, options=None, layout=WIDE):
    return w.Dropdown(options=options or getattr(schema, name).options, value=value(name), description=label,
                      style=STYLE, layout=layout)


def toggle(name, label, options):
    return w.ToggleButtons(options=options, value=value(name), description=label, style=STYLE)


def number(name, label, step=0.1, layout=HALF):
    kind = w.IntText if isinstance(value(name), int) else w.FloatText
    return kind(value=value(name), description=label, step=step, style=STYLE, layout=layout)


def check(name, label):
    return w.Checkbox(value=value(name), description=label, indent=False)


# ---------- inputs, in the sections of the web app ----------
f = dict(
    mxene=choice("mxene", "MXene", layout=HALF),
    termination=toggle("termination", "Termination", [("None", "none"), ("O · both sides", "O")]),
    o_site=choice("o_site", "O site (presets)", [("fcc hollow · free of the two layers below", "fcc"),
                  ("hcp hollow · over the C/N", "hcp"), ("atop · over the outer M", "atop")], HALF),
    stacking=toggle("stacking", "Stacking", [("Auto · lowest MACE energy", "auto"), ("AβC · octahedral", "ABC"),
                                             ("AβA · trigonal prismatic", "ABA"), ("Custom · sites", "custom")]),
    sites=w.Text(value=value("sites"), description="Sites, bottom → top", style=STYLE, layout=HALF,
                 continuous_update=False),        # built on Enter or leaving the field, not per keystroke
    mxene_a=number("mxene_a", "MXene a (Å, 0 = sheet)", 0.001),
    metal=choice("metal", "Metal", layout=HALF),
    metal_a=number("metal_a", "Metal a (Å, 0 = sheet)", 0.001),
    metal_layers=number("metal_layers", "Layers, (111) planes", 1),
    metal_site=choice("metal_site", "First layer site", [("auto · free of the top two MXene layers", "auto"),
                      ("A · over the bottom MXene layer", "A"), ("B", "B"), ("C", "C")], HALF),
    metal_stacking=choice("metal_stacking", "Stacking", [("A → B → C", "ABC"), ("A → C → B", "ACB")], HALF),
    gap=number("gap", "Gap (Å)"),
    shift_x=number("shift_x", "Shift x (Å)"),
    shift_y=number("shift_y", "Shift y (Å)"),
    tol=number("tol", "Strain tolerance", 0.005),
    max_replicas=number("max_replicas", "Max metal replicas", 1),
    vacuum=number("vacuum", "Vacuum below (Å)", 0.5),
    model=w.Text(value=value("model"), description="MACE model", style=STYLE, layout=HALF),
    head=choice("head", "Head", [("omat_pbe · PBE(+U)", "omat_pbe"), ("oc20_usemppbe · PBE slabs", "oc20_usemppbe"),
                ("matpes_r2scan · r²SCAN", "matpes_r2scan")], HALF),
    dispersion=check("dispersion", "Add D3(BJ) dispersion (needs torch-dftd)"),
    fmax=number("fmax", "fmax (eV/Å)", 0.01),
    max_steps=number("max_steps", "Max steps", 10),
    fixed_layers=number("fixed_layers", "Fix outermost metal layers", 1),
    relax_cell=check("relax_cell", "Relax in-plane cell (c stays fixed)"),
    single_point=check("single_point", "Single point energy"),
    work_of_adhesion=check("work_of_adhesion", "Report work of adhesion"),
)
# Ionic relaxation (atoms only, fixed cell) is neither relax_cell nor single_point, so it is not a Sim2L input
# and stays out of f, which collect() copies into the inputs.
ionic = w.Checkbox(value=False, description="Ionic relaxation", indent=False)
f["single_point"].value, f["relax_cell"].value = True, False     # the form opens on a single point
auto = w.Checkbox(value=True, description="Rebuild on every change", indent=False)
build_button = w.Button(description="Build", button_style="primary", icon="cubes")
relax_button = w.Button(description="Compute energy", button_style="warning", icon="play")
optimize_button = w.Button(description="Optimize metal position", button_style="primary", icon="search",
                           layout=w.Layout(width="auto"))
scan_view = w.HTML()                                   # the placements of the last optimize_metal run
status = w.HTML()
relax_status = w.HTML()
progress = w.IntProgress(min=0, max=1, layout=w.Layout(width="100%", visibility="hidden"))


def section(step, title, *children, hint=None):
    head = w.HTML(f"<h3 style='margin:0.6em 0 0.2em'><span style='display:inline-block;width:1.5em;height:1.5em;"
                  f"border-radius:50%;background:#1f4e79;color:white;text-align:center;margin-right:0.4em'>{step}</span>"
                  f"{title}</h3>")
    rows = [head, *children] + ([w.HTML(f"<small style='color:#666'>{hint}</small>")] if hint else [])
    return w.VBox(rows)


row = lambda *c: w.HBox(c, layout=w.Layout(justify_content="space-between", flex_flow="row wrap"))
form = w.VBox([
    section(1, "MXene", row(f["mxene"], f["mxene_a"]), f["termination"], f["o_site"], f["stacking"], f["sites"],
            hint="Sites: one letter A, B or C per layer, O layers included, starting with A (the reference). A preset "
                 "writes it; typing one selects Custom. a = 0 takes the spreadsheet's."),
    section(2, "Metal", row(f["metal"], f["metal_layers"]), row(f["metal_a"]), row(f["metal_site"], f["metal_stacking"]), optimize_button,
            scan_view, hint="Optimize tries the first layer on A, B and C with each stacking, in the mode and with the MACE "
                            "settings of the Relaxation section, then selects the lowest energy."),
    section(3, "Location", row(f["gap"], f["vacuum"]), row(f["shift_x"], f["shift_y"]), row(f["tol"], f["max_replicas"]),
            hint="Metal (111) on MXene (0001), metal [1-10] along x. The gap is from the top MXene layer to the first "
                 "metal (111) plane; the shift slides the MXene over the metal. The metal is the substrate and keeps its lattice; the MXene takes the in-plane strain."),
    w.HBox([build_button, auto]),
    section(4, "Relaxation", row(f["model"], f["head"]), f["dispersion"], row(f["fmax"], f["max_steps"]),
            row(f["fixed_layers"]), f["single_point"], ionic, f["relax_cell"], f["work_of_adhesion"], relax_button, relax_status, progress,
            hint="MACE runs inside the Sim2L; a relaxation can take minutes. Runs with the same inputs come from the cache."),
], layout=w.Layout(flex="0 1 440px", min_width="360px", padding="0 1em 0 0"))

# ---------- results ----------
readout = w.HTML()
view = w.ToggleButtons(options=[("Front (x–z)", "-90x"), ("Side (y–z)", "-90y,-90z"), ("Top (x–y)", ""), ("All three", "all")],
                       value="all", style={"button_width": "auto"})
repeat = w.ToggleButtons(options=[("1×1", 1), ("2×2", 2), ("3×3", 3)], value=1, style={"button_width": "auto"})
show = w.ToggleButtons(options=[("Built", "built"), ("Relaxed", "relaxed"), ("Side by side", "split")], value="built",
                       style={"button_width": "auto"})
show_cell = w.Checkbox(value=True, description="Cell", indent=False, layout=w.Layout(width="auto"))
viewer = w.Image(format="png", layout=w.Layout(width="100%", height="auto"))    # scales to the width available
tables, files = w.HTML(), w.HTML()
results = w.VBox([readout, w.HBox([view, repeat]), w.HBox([show, show_cell]), viewer, tables, files],
                 layout=w.Layout(flex="1 1 560px", min_width="0"))
state = dict(outputs=None, built=None, relaxed=None, auto=None)     # auto: last stacking = auto result, with its MXene
quiet = dict(stacking=False, sites=False, mxene_a=False, metal_a=False)   # set by the code, not the user: no rebuild


def set_quietly(name, value):
    quiet[name] = True
    try:
        f[name].value = value
    finally:
        quiet[name] = False


def collect(relax, optimize=False):
    inputs = getSimToolInputs(loc)
    for name, widget in f.items():
        getattr(inputs, name).value = widget.value
    sheet = state["outputs"]                                            # the sheet's a goes as 0, as in the Sim2L default
    for name, part in (("mxene_a", "mxene"), ("metal_a", "metal")):
        if sheet and f[name].value == sheet[part]["a_sheet"]:
            getattr(inputs, name).value = 0.0
    inputs.run_relaxation.value = relax
    inputs.optimize_metal.value = optimize
    return inputs


def sub(formula):
    return "".join(f"<sub>{c}</sub>" if c.isdigit() else c for c in formula)


def dot(element):
    rgb = "".join(f"{int(255 * c):02x}" for c in jmol_colors[atomic_numbers[element]])
    return f"<span style='display:inline-block;width:0.8em;height:0.8em;border-radius:50%;background:#{rgb};" \
           f"border:1px solid #888;margin-right:0.3em'></span>"


def table(title, head, rows, hint=""):
    th = "".join(f"<th style='text-align:{'left' if i == 0 else 'right'}'>{h}</th>" for i, h in enumerate(head))
    body = "".join("<tr>" + "".join(f"<td style='text-align:{'left' if i == 0 else 'right'}'>{c}</td>"
                                    for i, c in enumerate(r)) + "</tr>" for r in rows)
    hint = f"<small style='color:#666'>{hint}</small>" if hint else ""
    return f"<h4 style='margin:1em 0 0.3em'>{title}</h4>{hint}<table><thead><tr>{th}</tr></thead><tbody>{body}</tbody></table>"


fmt = lambda v, d=3: "–" if v is None else f"{v:.{d}f}"
pct = lambda v: f"{100 * v:+.2f} %".replace("-", "−")
chip = lambda text: f"<span style='background:#e8eef5;border-radius:1em;padding:0.1em 0.7em;margin-right:0.3em'>{text}</span>"


def scan_table(scan):
    """The placements of an optimize_metal run, the kept one marked."""
    arrow = {"ABC": "A → B → C", "ACB": "A → C → B"}
    rows = [[c["metal_site"] + (" · kept" if c["metal_site"] == scan["chosen"]["metal_site"] and
                                c["metal_stacking"] == scan["chosen"]["metal_stacking"] else ""),
             arrow[c["metal_stacking"]], " ".join(c["sites"]), f"{c['energy']:.4f}", f"{c['delta']:.4f}",
             f"{c['delta_per_area']:.3f}"] for c in scan["candidates"]]
    note = f"{scan['mode']}" + (f"; stopped after {len(rows)} of 6, lowest of those finished kept" if scan["stopped"] else "") + \
           f". ΔE is from the lowest; per interface area {scan['area']:.2f} Å²."
    return table("Metal placements", ["Site", "Stacking", "Layers", "E (eV)", "ΔE (eV)", "ΔE (J/m²)"], rows, note)


def render():
    o = state["outputs"]
    mx, mt, it, m = o["mxene"], o["metal"], o["interface"], o["supercell"]
    label = lambda e, s: GREEK[s] if e in ("C", "N") else s
    seq = " ".join(f"{e}({label(e, s)})" for e, s in zip(mx["layers"], mx["sites"])) + " &nbsp;|&nbsp; " + \
          " ".join(f"{mt['symbol']}({s})" for s in mt["sites"])
    bx, by, bz = it["box"]
    readout.value = (f"<h2 style='margin:0'>{sub(mt['symbol'])}(111) / {sub(mx['formula'])}(0001)</h2>"
                     f"<p style='font-family:monospace;margin:0.3em 0'>{seq}</p><p>"
                     + "".join(chip(c) for c in [it["formula"], f"{it['n_atoms']} atoms", f"{bx:.2f} × {by:.2f} × {bz:.2f} Å",
                                                 f"εx {pct(m['x']['strain'])}", f"εy {pct(m['y']['strain'])}"])
                     + f"</p><small style='color:#666'>{sub(mx['formula'])} a = {mx['a']} Å"
                       + ("" if mx["a"] == mx["a_sheet"] else f" (spreadsheet {mx['a_sheet']} Å)")
                       + f", {mx['a_row']} row ({html.escape(str(mx['source']))})"
                       + "".join(f"; {side} O {s}" for side, s in mx["o_sites"].items())
                       + f"; {mt['name']} a = {mt['a']} Å"
                       + ("" if mt["a"] == mt["a_sheet"] else f" (spreadsheet {mt['a_sheet']} Å)")
                       + f" ({html.escape(str(mt['source']))})</small>")

    parts = [table("Box", ["", "MXene replicas", "Metal replicas", "Box (Å)", "MXene strain"],
                   [[axis, f"{m[axis]['mxene']} × {mx['cell'][i]:.4f}", f"{m[axis]['metal']} × {mt['cell'][i]:.4f}",
                     f"{m[axis]['length']:.4f}", pct(m[axis]["strain"])] for i, axis in enumerate("xy")])]
    L = it["layers"]
    parts.append(table("Layers", ["#", "Layer", "Atoms", "z (Å)", "Spacing (Å)"], [
        [layer["index"], "".join(dot(e) for e in layer["species"]) + f"{list(layer['species'])[0]} "
         f"({label(list(layer['species'])[0], layer['site'])})",
         " ".join(f"{e}{n}" for e, n in layer["species"].items()), fmt(layer["z"]),
         fmt(layer["z"] - L[layer["index"] - 1]["z"]) if layer["index"] else "–"] for layer in reversed(L)]))
    a = state["auto"]                                  # shown while the MXene and the stacking auto chose stay selected
    if a and a["mxene"] == mx["formula"] and a["chosen"] == mx["stacking"]:                                              # stacking = auto: the free MXene in both stackings
        name = {"ABC": "AβC", "ABA": "AβA"}
        parts.append(table("Stacking, auto", ["", "Energy (eV/f.u.)", "Converged", "FIRE steps"], [
            [name[s] + (" · chosen" if s == a["chosen"] else ""), f"{a['per_formula_unit'][s]:.4f}", a["converged"][s],
             a["n_steps"][s]] for s in ("ABC", "ABA")],
            f"Free-standing MXene (no metal), ionically relaxed at a = {a['a']} Å with {html.escape(a['model'])} "
            f"({a['head']}{' + D3(BJ)' if a['dispersion'] else ''}); AβA − AβC = {a['delta_per_formula_unit']:.4f} eV/f.u."))
    r, c = o.get("relaxation"), o.get("comparison")
    if r and r.get("single_point"):                    # no relaxed structure, so no comparison
        parts.append(table("Single point", ["", ""], [
            ["Energy (eV)", f"{r['energy_final']:.4f}"],
            ["fmax (eV/Å)", f"{r['fmax_final']:.4f}"],
            ["Gap (Å)", fmt(r["gap"])],
            ["Work of separation, rigid (J/m²)", fmt(r.get("work_of_adhesion"))],
        ], "MACE energy of the built structure, no ionic relaxation."))
    elif r:
        parts.append(table("Relaxation", ["", ""], [
            ["Converged", f"{r['converged']} after {r['n_steps']} FIRE steps, fmax {r['fmax_final']:.4f} eV/Å"],
            ["Energy (eV)", f"{r['energy_initial']:.4f} → {r['energy_final']:.4f}"],
            ["Cell a, b (Å), γ (°)", f"{r['cell']['a']}, {r['cell']['b']}, {r['cell']['gamma']}"],
            ["Gap (Å)", f"{c['gap']['initial']} → {c['gap']['relaxed']}"],
            ["MXene thickness (Å)", f"{c['mxene_thickness']['initial']} → {c['mxene_thickness']['relaxed']}"],
            ["Max |Δr| (Å)", f"{c['max_displacement']['norm']} ({c['max_displacement']['species']} "
                             f"#{c['max_displacement']['atom']}), RMS {c['rms_displacement']}"],
            ["Work of separation, rigid (J/m²)", fmt(r.get("work_of_adhesion"))],
            ["Work of adhesion (J/m²)", fmt(r.get("work_of_adhesion_relaxed"))
             + ("" if "separated" not in r else " (" + ", ".join(
                 f"{'MXene' if k == 'mxene' else 'metal'} {'converged' if v['converged'] else 'not converged'} in {v['n_steps']}"
                 for k, v in r["separated"].items()) + " steps)")],
        ]))
        parts.append(table("Built vs relaxed, layer by layer",
                           ["#", "Part", "Δz", "Spacing built", "Spacing relaxed", "Rumpling", "Slide", "⟨|Δr|⟩"],
                           [[x["index"], x["part"], fmt(x["dz"]), fmt(x["spacing_initial"]), fmt(x["spacing_relaxed"]),
                             fmt(x["rumpling"]), fmt(x["slide"]), fmt(x["mean_displacement"])] for x in reversed(c["layers"])],
                           "Lengths in Å. Rumpling is the z range of the relaxed layer, slide its mean in-plane displacement."))
    tables.value = "".join(parts)

    links = []
    for name, text in state["files"].items():
        data = base64.b64encode(text.encode()).decode()
        links.append(f"<a download='{name}' href='data:text/plain;base64,{data}' style='margin-right:1em'>{name}</a>")
    files.value = "<h4 style='margin:1em 0 0.3em'>Files</h4>" + "".join(links) + \
                  "<br><small style='color:#666'>Also written next to this notebook.</small>"


def draw(*_):
    if state["built"] is None:
        return
    both = show.value == "split" and state["relaxed"] is not None
    shown = [("built", state["built"]), ("relaxed", state["relaxed"])] if both else \
            [(show.value, state[show.value] if state[show.value] is not None else state["built"])]
    views = [("front (x–z)", "-90x"), ("side (y–z)", "-90y,-90z"), ("top (x–y)", "")] if view.value == "all" else \
            [(dict((v, k) for k, v in view.options)[view.value].lower(), view.value)]
    fig, axes = plt.subplots(len(shown), len(views), figsize=(3.4 * len(views) + 1, 4.5 * len(shown)), squeeze=False)
    for i, (which, atoms) in enumerate(shown):
        for j, (title, rotation) in enumerate(views):
            plot_atoms(atoms.repeat((repeat.value, repeat.value, 1)), axes[i, j], rotation=rotation, radii=0.5,
                       show_unit_cell=2 if show_cell.value else 0)
            axes[i, j].set_title(f"{which}, {title}" if len(shown) > 1 else title)
            axes[i, j].set_axis_off()
    fig.tight_layout()
    png = BytesIO()
    fig.savefig(png, format="png", dpi=110, bbox_inches="tight")
    plt.close(fig)
    viewer.value = png.getvalue()


def watch(path, done, start):
    """Shows the last FIRE step the Sim2L wrote to progress.jsonl, like the web app, until done is set."""
    while not done.wait(0.5):
        lines = path.read_text().splitlines() if path.exists() else []
        try:
            s = json.loads(lines[-1])
        except (IndexError, ValueError):                       # nothing yet, or a line half written
            continue
        per = progress.max // s.get("of", 1)           # optimize_metal: the bar runs over every placement
        progress.value = progress.max if "part" in s else \
            min((s.get("candidate", 1) - 1) * per + min(s["step"], per), progress.max)    # separated parts: full bar
        relax_status.value = ((f"Placement {s['candidate']}/{s['of']}: {s['metal_site']}, {s['metal_stacking']} · " if "candidate" in s else "")
                              + (f"Separated {'MXene' if s['part'] == 'mxene' else 'metal'} · " if "part" in s else "")
                              + f"Step {s['step']} · E = {s['energy']:.4f} eV · fmax = {s['fmax']:.4f} eV/Å"
                              f" · {time.time() - start:.0f} s")


class Capture(StringIO):
    """Collects the run's output like StringIO, but has a fileno: hubzero's submit calls sys.stdout.fileno(),
    and a plain StringIO raises io.UnsupportedOperation there, so the Sim2L never starts."""

    def fileno(self):
        return sys.__stdout__.fileno()


class InputError(Exception):
    """The Sim2L rejected the inputs (a ValueError in builder.py), e.g. no match within the tolerance."""


def run(relax, optimize=False):
    build_button.disabled = relax_button.disabled = optimize_button.disabled = True
    scan_view.value = ""
    status.value = "" if relax else f"{SPIN}<i>Building{' (relaxing AβC and AβA of the free MXene with MACE)' if f['stacking'].value == 'auto' else ''}…</i>"
    LOG.unlink(missing_ok=True)                            # written again if this run fails
    name, done = uuid.uuid4().hex, threading.Event()       # the run folder is RUNS/<name>, so it can be watched;
                                                           # absolute, as papermill changes directory into it
    watcher = threading.Thread(target=watch, args=(Path(get_experiment(), name, "progress.jsonl").resolve(), done, time.time()),
                               daemon=True)
    if relax:
        relax_status.value = f"{SPIN}<i>Loading MACE {html.escape(f['model'].value)}…</i>"
        per = 1 if f["single_point"].value else f["max_steps"].value
        progress.max, progress.value, progress.layout.visibility = per * (6 if optimize else 1), 0, "visible"
        watcher.start()
    try:
        log, failure, r = Capture(), None, None
        with contextlib.redirect_stdout(log), contextlib.redirect_stderr(log), warnings.catch_warnings(), \
                w.Output():                                    # never shown: papermill's progress bar
            warnings.simplefilter("ignore")                    # simtool's and papermill's run log
            try:
                r = Run(loc, collect(relax, optimize), runName=name, venue=VENUE)
                summary = r.read("summary")                # in here: simtool prints when it is missing
            except Exception as error:                         # caught here: w.Output() would swallow it
                failure = error
        done.set()
        if watcher.is_alive():
            watcher.join()                                     # its last step line must not overwrite the summary
        rejected = [line[len("ValueError: "):] for line in log.getvalue().splitlines() if line.startswith("ValueError: ")]
        if failure is None and summary is None and rejected:  # the inputs, not the run: say what to change
            failure = InputError(rejected[-1])
        elif failure is None and summary is None:             # on nanoHUB a failed run returns no outputs
            failure = RuntimeError(" · ".join(line for line in log.getvalue().splitlines()
                                             if any(k in line for k in ("Error", "failed", "missing"))) or
                                   "The Sim2L run returned no outputs")
        launch = log.getvalue().split("SimTool execution failed")[0].splitlines()
        if isinstance(failure, FileNotFoundError) and len(launch) < len(log.getvalue().splitlines()):
            errors = [line for line in launch if re.match(r"^[A-Za-z_.]*(Error|Exception): ", line)]
            failure = RuntimeError(f"The Sim2L did not start: {errors[-1] if errors else 'see the log'}")
        if failure is not None:
            rdir = getattr(getattr(r, "dstore", None), "rdir", None)
            if rdir and Path(rdir).is_dir():               # simtool caches failed runs too: the same inputs
                shutil.rmtree(rdir, ignore_errors=True)    # would return this failure again instead of running
            LOG.write_text(log.getvalue())
            raise failure
        poscar_relaxed = r.read("POSCAR_relaxed")
        state["outputs"] = summary
        if summary["mxene"].get("stacking_auto"):           # select the stacking it found; no rebuild, the structure has it
            state["auto"] = dict(summary["mxene"]["stacking_auto"], mxene=summary["mxene"]["formula"])
            set_quietly("stacking", summary["mxene"]["stacking"])
        for name, part in (("mxene_a", "mxene"), ("metal_a", "metal")):   # show the a in use: the arrows step from it
            if not f[name].value:
                set_quietly(name, summary[part]["a"])
        if f["stacking"].value != "custom":               # a preset writes its site string
            set_quietly("sites", summary["mxene"]["sites_string"])
        scan = summary.get("metal_scan")
        if scan:                                           # select the placement it kept; no rebuild, the structure has it
            for name in ("metal_site", "metal_stacking"):
                quiet[name] = True
                try:
                    f[name].value = scan["chosen"][name]
                finally:
                    quiet[name] = False
            scan_view.value = scan_table(scan)
        mx, mt = state["outputs"]["mxene"]["formula"], state["outputs"]["metal"]["symbol"]
        state["files"] = {name: text for name, text in [("POSCAR", r.read("POSCAR")), (f"POSCAR_{mx}", r.read("POSCAR_mxene")),
                          (f"POSCAR_{mt}", r.read("POSCAR_metal")), ("POSCAR_relaxed", poscar_relaxed),
                          ("outputs.json", json.dumps(state["outputs"], indent=2) + "\n")] if text}
        for name, text in state["files"].items():
            Path(name).write_text(text)
        state["built"] = read(StringIO(r.read("POSCAR")), format="vasp")
        state["relaxed"] = read(StringIO(poscar_relaxed), format="vasp") if poscar_relaxed else None
        if relax and state["relaxed"] is not None:
            show.value = "relaxed"
        elif state["relaxed"] is None:
            show.value = "built"
        status.value = ""
        if relax:
            rx, i = state["outputs"]["relaxation"], state["outputs"]["inputs"]
            verdict = ("single point" if rx.get("single_point") else "stopped" if rx["stopped"] else
                       "converged" if rx["converged"] else "not converged") + \
                      ("" if rx.get("single_point") else f" after {rx['n_steps']} steps")
            relax_status.value = (f"{i['model']} ({i['head']}){' + D3(BJ)' if i['dispersion'] else ''}: {verdict}, "
                                  f"E = {rx['energy_final']:.4f} eV, fmax = {rx['fmax_final']:.4f} eV/Å"
                                  + (" (from the cache)" if r.cached else ""))
        render()
        draw()
    except Exception as error:
        lines = [line for line in str(error).splitlines() if line.strip()] or [""]
        last = lines[-1]                                       # last line of the Sim2L traceback, with its type
        if not (last.split(":")[0].isidentifier() or isinstance(error, (RuntimeError, InputError))):
            last = f"{type(error).__name__}: {last}"
        with LOG.open("a") as file:                        # the Sim2L log, if any, then where it failed
            file.write(traceback.format_exc())
        hint = "" if isinstance(error, InputError) else " (full log in last_run.log)"
        status.value = f"<span style='color:#b00020'>{html.escape(last)}{hint}</span>"
        if relax:
            relax_status.value = ""
    finally:
        done.set()
        progress.layout.visibility = "hidden"
        build_button.disabled = relax_button.disabled = optimize_button.disabled = False


build_button.on_click(lambda _: run(False))


MODES = [f["single_point"], ionic, f["relax_cell"]]     # exactly one checked, like radio buttons


def exclusive(change):
    """Checking a mode unchecks the other two; unchecking the only checked one turns it back on."""
    box = change["owner"]
    if change["new"]:
        for other in MODES:
            if other is not box:
                other.value = False
    elif not any(m.value for m in MODES):
        box.value = True
    relax_button.description = "Compute energy" if f["single_point"].value else "Relax"


for box in MODES:
    box.observe(exclusive, names="value")
relax_button.on_click(lambda _: run(True))
optimize_button.on_click(lambda _: run(True, optimize=True))
def mxene_changed(_):                                  # another layer count: back to a preset, the sheet's a
    f["o_site"].disabled = f["termination"].value != "O"
    if f["stacking"].value == "custom":
        set_quietly("stacking", "ABC")
    set_quietly("mxene_a", 0.0)


def sites_typed(_):
    if not quiet["sites"]:
        set_quietly("stacking", "custom")


for name in ("mxene", "termination"):
    f[name].observe(mxene_changed, names="value")     # registered first: runs before the rebuild below
f["sites"].observe(sites_typed, names="value")
f["metal"].observe(lambda _: set_quietly("metal_a", 0.0), names="value")
f["o_site"].disabled = f["termination"].value != "O"
for name in ("mxene", "termination", "o_site", "stacking", "sites", "mxene_a", "metal", "metal_a", "metal_layers",
             "metal_site", "metal_stacking", "gap", "shift_x", "shift_y", "tol", "max_replicas", "vacuum", "fixed_layers"):
    f[name].observe(lambda _, name=name: auto.value and not quiet.get(name) and run(False), names="value")
for name in ("head", "dispersion"):                    # these change the build only through stacking = auto
    f[name].observe(lambda _: auto.value and f["stacking"].value == "auto" and run(False), names="value")
for widget in (view, repeat, show, show_cell):
    widget.observe(draw, names="value")

def app():
    """Builds the interface with the current inputs, then shows the form in place of the loading message."""
    global loading
    display(HTML("<style>.container { width: 98% !important; }"                  # classic Notebook
                 " :root, body { --jp-notebook-max-width: 100% !important; }"     # Notebook 7
                 f" {SPIN_CSS}</style>"))
    message = HTML(f"<p>{SPIN}Building the first interface…</p>")
    if loading:
        loading.update(message)
    else:
        loading = display(message, display_id=True)
    run(False)
    loading.update(HTML(""))
    loading = None                                         # a second app() shows its own message
    display(w.VBox([status, w.HBox([form, results], layout=w.Layout(flex_flow="row wrap"))]))
