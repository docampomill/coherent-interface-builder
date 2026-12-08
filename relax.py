"""MACE relaxation of the interface built by builder.py.

    python relax.py [inputs.json]      writes POSCAR, POSCAR_relaxed, POSCAR_<mxene>, POSCAR_<metal> and outputs.json
"""
import functools
import json
import sys
import threading
from importlib import metadata
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.calculators.mixing import SumCalculator
from ase.constraints import FixAtoms
from ase.filters import FrechetCellFilter
from ase.optimize import FIRE
from pymatgen.core import Structure

import builder

DEFAULTS = dict(
    model="mh-1",              # MACE foundation model
    head="omat_pbe",           # output head of the MH models
    dispersion=False,          # add D3(BJ)
    fmax=0.01,                 # eV/Å
    max_steps=500,             # FIRE steps
    fixed_layers=builder.DEFAULTS["fixed_layers"],   # outermost metal layers held fixed
    relax_cell=True,           # relax a, b and γ; c stays fixed
    single_point=False,        # MACE energy and forces of the built structure, no ionic relaxation (relax_cell ignored)
    work_of_adhesion=False,    # rigid work of separation, and work of adhesion (relaxed parts) unless single_point
    optimize_metal=False,     # run every metal_site (A, B, C) × metal_stacking (ABC, ACB) and keep the lowest energy
)
HEADS = {"omat_pbe": "PBE(+U)", "oc20_usemppbe": "PBE slabs", "matpes_r2scan": "r²SCAN"}
MH_URLS = {name: f"https://github.com/ACEsuit/mace-foundations/releases/download/mace_mh_1/mace-{name}.model"
           for name in ("mh-0", "mh-1")}                # for mace-torch versions that do not know the MH names
IN_PLANE = [True, True, False, False, False, True]     # FrechetCellFilter mask: a, b, γ relax; c fixed
EV_PER_A2_TO_J_PER_M2 = 16.021766
METAL_CANDIDATES = [(site, stacking) for stacking in ("ABC", "ACB") for site in "ABC"]   # optimize_metal
AUTO_VACUUM, AUTO_FMAX, AUTO_STEPS = 20.0, 0.01, 500   # free MXene of stacking_energies
auto_lock = threading.Lock()                           # one calculator, shared by the web app's threads


@functools.lru_cache(maxsize=2)
def calculator(model, head, dispersion):
    """MACE in float64. D3(BJ) is added here, not through mace_mp, which would pass `head` to D3 too."""
    from mace.calculators import mace_mp
    from mace.calculators.foundations_models import mace_mp_names
    source = MH_URLS[model] if model in MH_URLS and model not in mace_mp_names else model   # mace-torch < 0.3.16
    calc = mace_mp(model=source, device="cpu", default_dtype="float64", **({"head": head} if model.startswith("mh") else {}))
    if not dispersion:
        return calc
    import torch
    from ase.units import Bohr
    from torch_dftd.torch_dftd3_calculator import TorchDFTD3Calculator
    d3 = TorchDFTD3Calculator(device="cpu", damping="bj", xc="r2scan" if head == "matpes_r2scan" else "pbe",
                              dtype=torch.float64, cutoff=40.0 * Bohr)
    return SumCalculator([calc, d3])


@functools.lru_cache(maxsize=64)
def stacking_energies(mxene, termination, o_site, a, model, head, dispersion):
    """MACE energies of the free-standing MXene core `mxene` (no metal; O on both sides with termination O, on
    o_site) in the AβC and AβA presets: each ionically relaxed (FIRE, fixed cell at a, 20 Å vacuum) in its a × √3a
    cell. Both cells hold the same atoms, so the energies compare directly; the lower one is "chosen", and "sites"
    gives each preset's site string. Used by builder.build for stacking = auto."""
    layers = builder.mxene_layers(mxene + ("O2" if termination == "O" else ""))
    sites = {s: builder.preset_sites(layers, s, o_site) for s in ("ABC", "ABA")}
    with auto_lock:
        calc = calculator(model, head, dispersion)
        energies, converged, n_steps = {}, {}, {}
        for stacking in ("ABC", "ABA"):
            structure = builder.mxene_cell(layers, sites[stacking], a, vacuum=AUTO_VACUUM)[0]
            atoms = Atoms([s.species_string for s in structure], positions=structure.cart_coords,
                          cell=structure.lattice.matrix, pbc=True)
            atoms.calc = calc
            opt = FIRE(atoms, logfile=None)
            converged[stacking] = bool(opt.run(fmax=AUTO_FMAX, steps=AUTO_STEPS))
            n_steps[stacking] = opt.nsteps
            energies[stacking] = float(atoms.get_potential_energy())
    n_fu = 2                                           # the rectangular cell holds two formula units
    per_fu = {s: round(e / n_fu, 6) for s, e in energies.items()}
    return dict(chosen=min(energies, key=energies.get), energies={s: round(e, 6) for s, e in energies.items()},
                per_formula_unit=per_fu, delta_per_formula_unit=round(per_fu["ABA"] - per_fu["ABC"], 6),
                sites=sites, termination=termination, o_site=o_site, a=a,
                converged=converged, n_steps=n_steps, n_atoms=len(atoms), model=model, head=head, dispersion=dispersion,
                method=f"free-standing MXene, ionic relaxation (FIRE, fmax {AUTO_FMAX} eV/Å) at a = {a} Å")


def version(package):
    try:
        return metadata.version(package)
    except metadata.PackageNotFoundError:
        return None


def interface_atoms(structure, n_mx, n_metal, p):
    """ASE Atoms of an interface Structure (with its "layer" site property), the outermost metal layers fixed,
    with the MACE calculator of p."""
    layers = np.array(structure.site_properties["layer"])
    atoms = Atoms([s.species_string for s in structure], positions=structure.cart_coords,
                  cell=structure.lattice.matrix, pbc=True)
    atoms.set_array("layer", layers)
    atoms.set_constraint(FixAtoms(indices=builder.fixed_atoms(layers, n_mx, n_metal, int(p["fixed_layers"]))))
    atoms.calc = calculator(p["model"], p["head"], p["dispersion"])
    return atoms


def work_of_adhesion(atoms, n_mx, energy, p, progress=None, should_stop=None):
    """Rigid work of separation and work of adhesion of the interface `atoms` of interface_atoms (energy `energy`;
    the "layer" array, below n_mx the MXene) from the separated MXene and metal, each in the same cell with 20 Å more
    vacuum. Rigid work of separation (key work_of_adhesion): the parts keep the interface positions. Unless
    p["single_point"] (the interface itself unrelaxed): each part is also relaxed (FIRE, atoms only, the metal keeps
    its fixed layers), which gives the work of adhesion (key work_of_adhesion_relaxed); a stop leaves it out."""
    metal = atoms.arrays["layer"] >= n_mx
    area = float(np.linalg.norm(np.cross(atoms.cell[0], atoms.cell[1])))
    per_area = lambda e_metal, e_mxene: round((e_metal + e_mxene - energy) / area * EV_PER_A2_TO_J_PER_M2, 5)
    parts = {}
    for name, mask in (("metal", metal), ("mxene", ~metal)):
        part = atoms[mask]                             # FixAtoms comes along, remapped: only the metal has fixed atoms
        part.cell[2, 2] += 20.0                        # extra vacuum keeps each part isolated
        part.calc = atoms.calc
        parts[name] = part
    rigid = {name: float(part.get_potential_energy()) for name, part in parts.items()}
    out = dict(energy_metal=rigid["metal"], energy_mxene=rigid["mxene"], area=round(area, 4),
               work_of_adhesion=per_area(rigid["metal"], rigid["mxene"]))
    if p["single_point"]:
        return out

    relaxed, separated = {}, {}
    for name, part in parts.items():
        opt = FIRE(part, logfile=None)
        converged, stopped = False, False
        for converged in opt.irun(fmax=p["fmax"], steps=p["max_steps"]):
            forces = part.get_forces()
            if progress:
                progress(dict(part=name, step=opt.nsteps, energy=float(part.get_potential_energy()),
                              fmax=float(np.sqrt((forces**2).sum(axis=1).max()))))
            if should_stop and should_stop():
                stopped = True
                break
        if stopped:
            return out
        relaxed[name] = float(part.get_potential_energy())
        separated[name] = dict(converged=bool(converged), n_steps=opt.nsteps)
    out.update(energy_metal_relaxed=relaxed["metal"], energy_mxene_relaxed=relaxed["mxene"], separated=separated,
               work_of_adhesion_relaxed=per_area(relaxed["metal"], relaxed["mxene"]))
    return out


def relax(inputs, progress=None, should_stop=None):
    """Build, then relax. Returns (relaxed Structure, outputs of builder.build plus "relaxation" and POSCAR_relaxed).
    With single_point: one energy of the built structure, no POSCAR_relaxed and no comparison.
    With optimize_metal: the run of lowest energy over the metal placements (optimize_metal), with outputs["metal_scan"]."""
    p = {**DEFAULTS, **inputs}
    if p["optimize_metal"]:
        return optimize_metal(inputs, progress, should_stop)
    if p["single_point"]:
        p["relax_cell"] = False                        # the two are exclusive: single point wins
    structure, outputs = builder.build(inputs)
    outputs["inputs"].update({k: p[k] for k in DEFAULTS})

    layers = np.array(structure.site_properties["layer"])
    n_mx = len(outputs["mxene"]["layers"])
    atoms = interface_atoms(structure, n_mx, outputs["metal"]["layers"], p)
    fixed = atoms.constraints[0].index

    trace, converged, stopped = [], False, False
    if p["single_point"]:
        forces = atoms.get_forces()                    # zero on the fixed atoms: fmax is over the free ones
        trace.append(dict(step=0, energy=float(atoms.get_potential_energy()),
                          fmax=float(np.sqrt((forces**2).sum(axis=1).max()))))
        if progress:
            progress(trace[-1])
        optimizer, n_steps, converged = None, 0, None
    else:
        target = FrechetCellFilter(atoms, mask=IN_PLANE) if p["relax_cell"] else atoms
        opt = FIRE(target, logfile=None)
        for converged in opt.irun(fmax=p["fmax"], steps=p["max_steps"]):
            forces = target.get_forces()
            trace.append(dict(step=opt.nsteps, energy=float(atoms.get_potential_energy()),
                              fmax=float(np.sqrt((forces**2).sum(axis=1).max()))))
            if progress:
                progress(trace[-1])
            if should_stop and should_stop():
                stopped = True
                break
        optimizer, n_steps, converged = "FIRE", opt.nsteps, bool(converged) and not stopped

    z = atoms.positions[:, 2]
    a, b, _, _, _, gamma = atoms.cell.cellpar()
    result = dict(single_point=bool(p["single_point"]), optimizer=optimizer, fixed_atoms=len(fixed),
                  converged=converged, stopped=stopped, n_steps=n_steps, energy_initial=trace[0]["energy"], energy_final=float(atoms.get_potential_energy()),
                  fmax_final=trace[-1]["fmax"], cell=dict(a=round(float(a), 4), b=round(float(b), 4), gamma=round(float(gamma), 3)),
                  gap=round(float(z[layers == n_mx].mean() - z[layers == n_mx - 1].mean()), 4),
                  versions={pkg: version(pkg) for pkg in ("mace-torch", "torch", "torch-dftd", "ase")}, trace=trace)

    if p["work_of_adhesion"] and not stopped:
        result.update(work_of_adhesion(atoms, n_mx, result["energy_final"], p, progress, should_stop))

    relaxed = Structure(atoms.cell[:], atoms.get_chemical_symbols(), atoms.positions, coords_are_cartesian=True,
                        to_unit_cell=False, site_properties=structure.site_properties)
    outputs["relaxation"] = result
    if not p["single_point"]:                          # a single point would only repeat the built structure
        outputs["comparison"] = compare(structure, relaxed)
        outputs["files"]["POSCAR_relaxed"] = builder.interface_poscar(
            relaxed, fixed, f"{outputs['mxene']['formula']} / {outputs['metal']['symbol']}(111), relaxed")
    return relaxed, outputs


def optimize_metal(inputs, progress=None, should_stop=None):
    """Every first metal layer site (A, B, C) with every metal stacking (ABC, ACB), each run in the relaxation mode of
    inputs (single point, ionic or with the cell). All six hold the same atoms in the same box, so their energies
    compare directly. Returns relax() of the lowest one; its inputs carry the chosen metal_site and metal_stacking
    (optimize_metal off), and outputs["metal_scan"] lists every candidate. A stop keeps the candidates already done."""
    runs = []
    for i, (site, stacking) in enumerate(METAL_CANDIDATES):
        tag = dict(candidate=i + 1, of=len(METAL_CANDIDATES), metal_site=site, metal_stacking=stacking)
        run = relax({**inputs, "optimize_metal": False, "metal_site": site, "metal_stacking": stacking,
                     "work_of_adhesion": False},     # only for the one kept, below
                    progress=progress and (lambda s: progress({**s, **tag})), should_stop=should_stop)
        runs.append(run)
        if run[1]["relaxation"]["stopped"]:
            break
    done = [run for run in runs if not run[1]["relaxation"]["stopped"]] or runs
    relaxed, outputs = min(done, key=lambda run: run[1]["relaxation"]["energy_final"])
    e_min = outputs["relaxation"]["energy_final"]
    area = outputs["interface"]["box"][0] * outputs["interface"]["box"][1]
    outputs["metal_scan"] = dict(
        mode="single point" if outputs["relaxation"]["single_point"] else
             "ionic + in-plane cell" if outputs["inputs"]["relax_cell"] else "ionic",
        chosen=dict(metal_site=outputs["inputs"]["metal_site"], metal_stacking=outputs["inputs"]["metal_stacking"]),
        stopped=len(done) < len(METAL_CANDIDATES), area=round(area, 4),
        candidates=[dict(metal_site=o["inputs"]["metal_site"], metal_stacking=o["inputs"]["metal_stacking"],
                         sites=o["metal"]["sites"], energy=o["relaxation"]["energy_final"],
                         delta=round(o["relaxation"]["energy_final"] - e_min, 6),
                         delta_per_area=round((o["relaxation"]["energy_final"] - e_min) / area * EV_PER_A2_TO_J_PER_M2, 5),
                         converged=o["relaxation"]["converged"], stopped=o["relaxation"]["stopped"],
                         gap=o["relaxation"]["gap"]) for _, o in runs])

    p = {**DEFAULTS, **inputs}
    stopped = should_stop and should_stop()
    outputs["inputs"].update(work_of_adhesion=p["work_of_adhesion"])
    if p["work_of_adhesion"] and not outputs["relaxation"]["stopped"] and not stopped:
        n_mx = len(outputs["mxene"]["layers"])
        atoms = interface_atoms(relaxed, n_mx, outputs["metal"]["layers"], p)
        outputs["relaxation"].update(work_of_adhesion(atoms, n_mx, outputs["relaxation"]["energy_final"], p,
                                                      progress, should_stop))
    return relaxed, outputs


def compare(initial, relaxed, top=15):
    """Built vs relaxed structure (same atom order): displacements, layer heights and spacings, gap and cell."""
    layers = np.array(initial.site_properties["layer"])
    parts = np.array(initial.site_properties["part"])
    frac = relaxed.lattice.get_fractional_coords(relaxed.cart_coords - initial.cart_coords)
    frac[:, :2] -= np.round(frac[:, :2])               # minimum image in-plane
    d = relaxed.lattice.get_cartesian_coords(frac)
    dr = np.linalg.norm(d, axis=1)
    z0, z1 = initial.cart_coords[:, 2], relaxed.cart_coords[:, 2]
    r = lambda v, n=4: round(float(v), n)

    rows, zm = [], []                                  # zm: mean z per layer, built and relaxed
    for i in range(layers.max() + 1):
        on = layers == i
        zm.append((z0[on].mean(), z1[on].mean()))
        rows.append(dict(index=i, part=str(parts[on][0]), z_initial=r(zm[i][0]), z_relaxed=r(zm[i][1]),
                         dz=r(zm[i][1] - zm[i][0]),
                         spacing_initial=r(zm[i][0] - zm[i - 1][0]) if i else None,
                         spacing_relaxed=r(zm[i][1] - zm[i - 1][1]) if i else None,
                         rumpling=r(np.ptp(z1[on])),                          # z range within the relaxed layer
                         slide=r(np.linalg.norm(d[on, :2].mean(axis=0))),     # mean in-plane displacement
                         mean_displacement=r(dr[on].mean())))

    poscar = np.empty(len(relaxed), dtype=int)                                # atom number in POSCAR_relaxed, from 1
    poscar[builder.poscar_order(relaxed)] = np.arange(1, len(relaxed) + 1)
    largest = [dict(atom=int(poscar[k]), species=relaxed[k].species_string, layer=int(layers[k]), part=str(parts[k]),
                    displacement=[r(v) for v in d[k]], norm=r(dr[k])) for k in np.argsort(-dr, kind="stable")[:top]]

    n_mx = int(layers[parts == "mxene"].max()) + 1    # first metal layer
    cell = lambda s: dict(a=r(s.lattice.a), b=r(s.lattice.b), gamma=r(s.lattice.gamma, 3))
    return dict(
        max_displacement=largest[0],
        rms_displacement=r(np.sqrt((dr**2).mean())),
        max_displacement_part={p: r(dr[parts == p].max()) for p in ("mxene", "metal")},
        gap=dict(initial=r(zm[n_mx][0] - zm[n_mx - 1][0]), relaxed=r(zm[n_mx][1] - zm[n_mx - 1][1])),
        mxene_thickness=dict(initial=r(zm[n_mx - 1][0] - zm[0][0]), relaxed=r(zm[n_mx - 1][1] - zm[0][1])),
        cell=dict(initial=cell(initial), relaxed=cell(relaxed)),
        layers=rows,
        largest=largest,
    )


if __name__ == "__main__":
    inputs = json.loads(Path(sys.argv[1]).read_text()) if len(sys.argv) > 1 else {}
    _, outputs = relax(inputs, progress=lambda s: print(f"{s['step']:5d}  {s['energy']:.6f} eV  {s['fmax']:.4f} eV/Å"))
    for name, text in outputs["files"].items():
        Path(name).write_text(text)
    Path("outputs.json").write_text(json.dumps(outputs, indent=2) + "\n")
    if "metal_scan" in outputs:
        for k in outputs["metal_scan"]["candidates"]:
            print(f"metal {k['metal_site']} {k['metal_stacking']}: E = {k['energy']:.6f} eV, ΔE = {k['delta']:.4f} eV")
        print("lowest:", outputs["metal_scan"]["chosen"])
    r = outputs["relaxation"]
    if "work_of_adhesion" in r:
        print(f"work of separation, rigid: {r['work_of_adhesion']} J/m²"
              + (f", work of adhesion: {r['work_of_adhesion_relaxed']} J/m²" if "work_of_adhesion_relaxed" in r else ""))
    if "comparison" not in outputs:
        print(f"single point: E = {r['energy_final']:.6f} eV, fmax = {r['fmax_final']:.4f} eV/Å")
        sys.exit()
    c = outputs["comparison"]
    print(f"max |Δr| {c['max_displacement']['norm']:.3f} Å ({c['max_displacement']['species']} #{c['max_displacement']['atom']}), "
          f"RMS {c['rms_displacement']:.3f} Å, gap {c['gap']['initial']:.3f} → {c['gap']['relaxed']:.3f} Å")
