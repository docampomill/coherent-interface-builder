"""mxene_au_box.py with its variables as inputs. MXenes and metals are the rows of the spreadsheet.

    python builder.py [inputs.json]      writes POSCAR, POSCAR_<mxene>, POSCAR_<metal> and outputs.json
"""
import hashlib
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import openpyxl
from pymatgen.core import Element, Lattice, Structure
from pymatgen.io.vasp import Poscar
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

SPREADSHEET = Path(__file__).resolve().parent / "data" / "MXene_FCC_L12_strain_matrix.xlsx"

DEFAULTS = dict(
    mxene="V2C",         # bare MXene core (MXenes sheet, Formula without O2); an old name such as Mo2TiC2O2 also works
    termination="none",  # none, or O on both surfaces
    stacking="ABC",      # preset ABC = AβC (octahedral), ABA = AβA (trigonal prismatic); auto (lower MACE energy); custom (sites)
    o_site="fcc",        # O of the presets: fcc hollow (free of the two layers below it), hcp (over the C/N), atop (over the M)
    sites="",            # stacking = custom: one letter A, B or C per layer, bottom to top, O layers included; starts with A
    mxene_a=0.0,         # Å, MXene a; 0 = the sheet's (the row with this termination, else the other one)
    mxene_rotation=0,    # degrees about z: 0, or 180 (B ↔ C, AβC → AγB). Hidden from the forms for now
    vacuum=20.0,         # Å, below the MXene only
    metal="Au",          # Metals sheet, Symbol
    metal_a=0.0,         # Å, cubic lattice constant of the metal; 0 = the sheet's
    metal_layers=4,      # metal (111) atomic planes
    metal_site="auto",   # A, B or C site of the first metal (111) layer; auto = the one free of the top two MXene layers
    metal_stacking="ABC",  # A → B → C upward (continues an MXene at 0°); ACB = A → C → B (continues one at 180°)
    gap=2.3,             # Å, top MXene layer to first metal layer
    shift=[0.0, 0.0],    # Å, in-plane shift of the MXene along x and y; the metal substrate stays
    tol=0.02,            # largest |strain| allowed on the MXene along x and along y
    max_replicas=10,     # largest number of metal replicas tried per direction
    fixed_layers=2,      # outermost metal layers held fixed (0 to metal_layers): F F F in the interface POSCARs
)

SITES = {"A": (0, 0), "B": (0, 1 / 3), "C": (1 / 2, 1 / 6)}    # hexagonal A, B, C sites in the a × √3a cell
D_MX = 0.385                                                  # M–X layer spacing / a
BOND_MO = 2.0                                                 # Å, M–O bond that sets the O layer height
SPACE_GROUP = {"FCC": ("Fm-3m", 225), "L12": ("Pm-3m", 221)}
ORIENT = [[1, -1, 0], [1, 1, -2], [1, 1, 1]]                  # cubic → x ∥ [1-10], y ∥ [11-2], z ∥ [111]
NEXT = {"ABC": {"A": "B", "B": "C", "C": "A"}, "ACB": {"A": "C", "C": "B", "B": "A"}}


def site_of(fx, fy):
    """A, B or C for a point of a hexagonal net, in fractions of its a × √3a cell."""
    for name, (x, y) in SITES.items():
        for dx, dy in [(0, 0), (0.5, 0.5)]:
            ex, ey = (fx - x - dx) % 1, (fy - y - dy) % 1
            if min(ex, 1 - ex) < 1e-3 and min(ey, 1 - ey) < 1e-3:
                return name
    raise ValueError(f"({fx:.4f}, {fy:.4f}) is not on an A, B or C site")


def mxene_layers(formula):
    """Bottom → top elements of an ordered MXene (Ti3C2, Mo2TiC2, Ti2VCNO2); None for solid solutions and Tx."""
    if not re.fullmatch(r"([A-Z][a-z]?\d*)+", formula):
        return None
    tokens = [(e, int(n or 1)) for e, n in re.findall(r"([A-Z][a-z]?)(\d*)", formula)]
    if not all(Element.is_valid_symbol(e) for e, _ in tokens):
        return None
    metals = [(e, n) for e, n in tokens if e not in ("C", "N", "O")]
    xs = [e for e, n in tokens if e in ("C", "N") for _ in range(n)]
    outer = next((e for e, n in metals if n == 2 and len(metals) > 1), metals[0][0])    # outer metal: the one with count 2
    inner = [e for e, n in metals for _ in range(n) if e != outer] if len(metals) > 1 else [outer] * (len(xs) - 1)
    ms = [outer] + inner + [outer]
    core = [ms[0]] + [e for pair in zip(xs, ms[1:]) for e in pair]
    o = ["O"] if dict(tokens).get("O") else []
    return o + core + o


def split_termination(formula):
    """(core, termination) of an MXene formula: Mo2TiC2O2 → (Mo2TiC2, O), Ti3C2 → (Ti3C2, none)."""
    m = re.fullmatch(r"(.+[CN]\d*)O2", formula)
    return (m[1], "O") if m else (formula, "none")


def read_spreadsheet(path=SPREADSHEET):
    """MXenes keyed by bare core, with a and source per termination ("none", "O") as the sheet has them; metals."""
    book = openpyxl.load_workbook(path, read_only=True, data_only=True)
    mxenes, metals = {}, {}
    for f, family, _, a, source, *_ in book["MXenes"].iter_rows(min_row=3, values_only=True):
        if f and isinstance(a, (int, float)) and mxene_layers(str(f)):
            core, termination = split_termination(str(f))
            row = mxenes.setdefault(core, dict(formula=core, family=family, a={}, source={}))
            row["a"][termination], row["source"][termination] = float(a), source
    for symbol, name, structure, a, a111, source, *_ in book["Metals"].iter_rows(min_row=3, values_only=True):
        if symbol and isinstance(a, (int, float)) and re.fullmatch(r"[A-Z][a-z]?(3[A-Z][a-z]?)?", symbol):
            if not isinstance(a111, (int, float)) or abs(a111 - a / math.sqrt(2)) > 1e-3:
                raise ValueError(f"{symbol}: a_111 = {a111} is not a_cubic/√2 = {a / math.sqrt(2):.4f}")
            metals[symbol] = dict(symbol=symbol, name=name, structure=structure, a=float(a), a111=float(a111),
                                  source=source)
    book.close()
    return mxenes, metals


MXENES, METALS = read_spreadsheet()
SHA256 = hashlib.sha256(SPREADSHEET.read_bytes()).hexdigest()


def mxene_sheet(p):
    """(core, termination, layers, sheet a, sheet row) of inputs p; an old name such as Mo2TiC2O2 sets termination O."""
    core, termination = p["mxene"], p["termination"]
    if core not in MXENES:
        core, named = split_termination(core)
        termination = "O" if named == "O" else termination
    if core not in MXENES:
        raise ValueError(f"{p['mxene']} is not an MXene of {SPREADSHEET.name}")
    if termination not in ("none", "O"):
        raise ValueError("termination is none or O")
    a = MXENES[core]["a"]
    used = termination if termination in a else next(iter(a))            # the other termination's a, if need be
    return core, termination, mxene_layers(core + ("O2" if termination == "O" else "")), a[used], used


def preset_sites(layers, stacking, o_site="fcc"):
    """Site string of a preset. AβC (ABC): sites cycle A → B → C; AβA (ABA): metals on one site, C/N on the next.
    O on the fcc hollow (the site free of the M below it and the C/N below that), the hcp hollow (over the C/N) or
    atop (over the M). Then shifted (a rigid in-plane translation) so the bottom layer is on A."""
    if stacking not in ("ABC", "ABA"):
        raise ValueError("stacking is ABC, ABA, auto or custom")
    if o_site not in ("fcc", "hcp", "atop"):
        raise ValueError("o_site is fcc, hcp or atop")
    core = [i for i, e in enumerate(layers) if e != "O"]
    centre = (core[0] + core[-1]) // 2
    sites = [None if e == "O" else "ABC"[(i - centre) % 3] if stacking == "ABC" else "B" if e in ("C", "N") else "A"
             for i, e in enumerate(layers)]
    on = lambda m, x: {"fcc": ({"A", "B", "C"} - {m, x}).pop(), "hcp": x, "atop": m}[o_site]
    if layers[0] == "O":
        sites[0] = on(sites[1], sites[2])
    if layers[-1] == "O":
        sites[-1] = on(sites[-2], sites[-3])
    k = "ABC".index(sites[0])
    return "".join("ABC"[("ABC".index(s) - k) % 3] for s in sites)


def check_sites(layers, sites):
    """ValueError unless sites is one letter A, B or C per layer, starts with A (the reference) and puts no M or C/N
    layer straight over the one below it (O may sit atop its M)."""
    name = "".join(e if e in ("C", "N", "O") else "M" for e in layers)
    if len(sites) != len(layers) or set(sites) - set("ABC"):
        raise ValueError(f"sites needs {len(layers)} letters A, B or C, one per layer ({name}, bottom to top)")
    if sites[0] != "A":
        raise ValueError("sites starts with A: the bottom layer is the reference")
    for i in range(1, len(sites)):
        if sites[i] == sites[i - 1] and "O" not in (layers[i], layers[i - 1]):
            raise ValueError(f"sites: layers {i} and {i + 1} ({layers[i - 1]}, {layers[i]}) are both on {sites[i]}, "
                             "one straight over the other")


def o_sites_of(layers, sites):
    """{"bottom": …, "top": …}: fcc, hcp or atop for each O layer of a site string (empty without O)."""
    name = lambda o, m, x: "atop" if sites[o] == sites[m] else "hcp" if sites[o] == sites[x] else "fcc"
    return {**({"bottom": name(0, 1, 2)} if layers[0] == "O" else {}),
            **({"top": name(-1, -2, -3)} if layers[-1] == "O" else {})}


def mxene_cell(layers, sites, a, rotation=0, vacuum=DEFAULTS["vacuum"]):
    """Conventional (orthogonal) a × √3a × c cell of an MXene (layers bottom → top, a site string from preset_sites
    or the user), vacuum only below, top layer at z = c.
    Returns (Structure with a "layer" site property, sites, heights above the bottom layer, c)."""
    check_sites(layers, sites)
    sites = list(sites)
    # Turning the MXene 180° about z keeps A and swaps B ↔ C: (0, 1/3) → (0, -1/3) ≡ (1/2, 1/6).
    if rotation == 180:
        sites = [{"A": "A", "B": "C", "C": "B"}[s] for s in sites]

    hollow = BOND_MO**2 - a**2 / 3
    heights = [0.0]                                    # above the bottom layer, Å
    for lower, upper, s0, s1 in zip(layers, layers[1:], sites, sites[1:]):
        if "O" not in (lower, upper):
            step = D_MX * a
        elif s0 == s1:                                 # O atop its M: the bond is vertical
            step = BOND_MO
        elif hollow > 0:                               # O on a hollow: in-plane distance a/√3 to its three M
            step = math.sqrt(hollow)
        else:
            raise ValueError(f"a = {a} Å leaves no room for a {BOND_MO} Å M–O bond on a hollow site")
        heights.append(heights[-1] + step)

    c = heights[-1] + vacuum                           # top layer sits exactly at z = c
    lattice = Lattice.orthorhombic(a, np.sqrt(3) * a, c)
    species, coords, layer = [], [], []
    for i, (s, site, h) in enumerate(zip(layers, sites, heights)):
        x, y = SITES[site]
        for dx, dy in [(0, 0), (0.5, 0.5)]:            # the rectangular cell holds two copies of each layer
            species.append(s)
            coords.append([(x + dx) % 1, (y + dy) % 1, (vacuum + h) / c])
            layer.append(i)
    structure = Structure(lattice, species, coords, to_unit_cell=False, site_properties={"layer": layer})
    return structure, sites, heights, c


def fixed_atoms(layers, n_mx, n_metal, fixed_layers):
    """Indices of the atoms in the outermost fixed_layers metal layers (layer index: MXene below n_mx, then metal)."""
    return np.flatnonzero(np.asarray(layers) >= n_mx + n_metal - fixed_layers) if fixed_layers else np.array([], int)


def poscar_order(structure):
    """Atom indices in interface-POSCAR order: the MXene first, then the metal, each sorted by element as
    get_sorted_structure does (stable, so the order within an element is kept)."""
    parts = structure.site_properties["part"]
    return sorted(range(len(structure)), key=lambda k: (parts[k] != "mxene", structure[k].specie.X))


def interface_poscar(structure, fixed=(), title=""):
    """POSCAR text of an interface Structure (with its "part" site property): MXene atoms first, then the metal,
    so an element of both parts appears twice in the species line; the comment line gives the atom ranges.
    Selective dynamics: F F F on the atoms `fixed` (indices in structure order), T T T on the others."""
    order = poscar_order(structure)
    n_mx = structure.site_properties["part"].count("mxene")
    flags = np.ones((len(structure), 3), bool)
    flags[np.asarray(fixed, int)] = False
    comment = f"{title} | MXene: atoms 1-{n_mx} | metal: atoms {n_mx + 1}-{len(structure)}"
    s = Structure.from_sites([structure[k] for k in order])
    poscar = Poscar(s, comment=comment.strip(" |"))
    poscar.selective_dynamics = flags[order].tolist()  # set after: the constructor drops an all-T T T block
    return poscar.get_str()


def build(inputs):
    """inputs: dict, missing keys take DEFAULTS. Returns (interface Structure, outputs dict).
    stacking = auto takes the MXene preset (AβC or AβA) of lower MACE energy (relax.stacking_energies); custom takes
    the site string `sites` (given sites without a stacking also mean custom)."""
    p = {**DEFAULTS, **inputs}
    p["sites"] = (p["sites"] or "").strip().upper()
    if p["sites"] and "stacking" not in inputs:
        p["stacking"] = "custom"
    if p["metal"] not in METALS:
        raise ValueError(f"{p['metal']} is not a metal of {SPREADSHEET.name}")
    if p["metal_site"] not in ("auto", *SITES) or p["metal_stacking"] not in NEXT:
        raise ValueError("metal_site is auto, A, B or C; metal_stacking is ABC or ACB")
    if p["mxene_rotation"] not in (0, 180):
        raise ValueError("mxene_rotation is 0 or 180")
    if p["stacking"] not in ("ABC", "ABA", "auto", "custom"):
        raise ValueError("stacking is ABC, ABA, auto or custom")
    if p["stacking"] == "custom" and not p["sites"]:
        raise ValueError("stacking = custom needs sites, one letter A, B or C per layer")
    if p["mxene_a"] < 0 or p["metal_a"] < 0:
        raise ValueError("mxene_a and metal_a are positive (Å), or 0 for the spreadsheet's")
    if not 0 <= p["fixed_layers"] <= p["metal_layers"] or p["fixed_layers"] != int(p["fixed_layers"]):
        raise ValueError(f"fixed_layers is a whole number from 0 to metal_layers ({p['metal_layers']})")

    # ---------------- MXene: conventional (orthogonal) cell, vacuum only below ----------------
    core, termination, layers, a_sheet, a_row = mxene_sheet(p)
    p.update(mxene=core, termination=termination)
    formula = core + ("O2" if termination == "O" else "")
    row = MXENES[core]
    a = p["mxene_a"] or a_sheet
    auto = None
    if p["stacking"] == "auto":                        # MACE on the free MXene; imported here so plain builds need no MACE
        import relax
        auto = json.loads(json.dumps(relax.stacking_energies(   # a copy: the cached result must not change
            core, termination, p["o_site"], a, *(p.get(k, relax.DEFAULTS[k]) for k in ("model", "head", "dispersion")))))
        site_string = auto["sites"][auto["chosen"]]
    elif p["stacking"] == "custom":
        site_string = p["sites"]
    else:
        site_string = preset_sites(layers, p["stacking"], p["o_site"])
    check_sites(layers, site_string)
    presets = {s: preset_sites(layers, s, p["o_site"]) for s in ("ABC", "ABA")}
    stacking = next((s for s, v in presets.items() if v == site_string), "custom")    # a typed preset is that preset
    mxene, sites, heights, c = mxene_cell(layers, site_string, a, p["mxene_rotation"], p["vacuum"])

    # ---------------- Metal: conventional cubic cell from its space group ----------------
    metal_row = METALS[p["metal"]]
    a_m = p["metal_a"] or metal_row["a"]
    symbol, number = SPACE_GROUP[metal_row["structure"]]
    if metal_row["structure"] == "FCC":                # metal at 4a, 4 atoms
        metal = Structure.from_spacegroup(symbol, Lattice.cubic(a_m), [metal_row["symbol"]], [[0, 0, 0]])
    else:                                              # L12 A3B: B at 1a, A at 3c
        A, B = re.fullmatch(r"([A-Z][a-z]?)3([A-Z][a-z]?)", metal_row["symbol"]).groups()
        metal = Structure.from_spacegroup(symbol, Lattice.cubic(a_m), [B, A], [[0, 0, 0], [0, 0.5, 0.5]])
    assert SpacegroupAnalyzer(metal, symprec=1e-3).get_space_group_number() == number

    # ---------------- Metal (111) as stacked hexagonal layers, in the same a × √3a form as the MXene ----------------
    # The [1-10], [11-2], [111] supercell is orthogonal and right-handed, so an orthorhombic lattice with the same
    # fractional coordinates is the cubic crystal rotated to x ∥ [1-10], y ∥ [11-2], z ∥ [111]: 3 layers, 8 atoms each.
    a111, d111 = a_m / math.sqrt(2), a_m / math.sqrt(3)
    rotated = metal.copy()
    rotated.make_supercell(ORIENT)
    frac = np.round(rotated.frac_coords, 8) % 1           # rounded: -1e-17 must wrap to 0, not to 1
    if metal_row["structure"] == "FCC":                # one atom of the hexagonal net per 1/2 × 1/2: the a111 × √3a111 cell
        keep = (frac[:, 0] < 0.5 - 1e-6) & (frac[:, 1] < 0.5 - 1e-6)
        net = 1                                        # cell = net × (a111 × √3a111)
        species, frac = [rotated[k].species_string for k in np.flatnonzero(keep)], frac[keep] * [2, 2, 1]
    else:                                              # L12 keeps 2a111 × 2√3a111: B forms a 2 × 2 superlattice
        net = 2
        species = [s.species_string for s in rotated]
    assert np.allclose(rotated.lattice.abc, [2 * a111, 2 * np.sqrt(3) * a111, 3 * d111], atol=1e-3)
    oriented = Structure(Lattice.orthorhombic(net * a111, net * np.sqrt(3) * a111, 3 * d111), species, frac)
    assert len(oriented) == 6 * net**2

    # Bottom layer onto site A, then mirror y (B ↔ C) if the layers climb in the other sense.
    nxt = NEXT[p["metal_stacking"]]
    origin = next(f for f in oriented.frac_coords if f[2] < 1e-6)
    frac = np.round(oriented.frac_coords - [origin[0], origin[1], 0], 8) % 1
    second = next(f for f in frac if abs(f[2] - 1 / 3) < 1e-6)
    mirror = site_of(second[0] * net, second[1] * net) != nxt["A"]
    if mirror:
        frac[:, 1] = -frac[:, 1] % 1
    oriented = Structure(oriented.lattice, oriented.species, frac)
    for f in oriented.frac_coords:                     # layers 0, 1, 2 on A, then the stacking
        assert site_of(f[0] * net, f[1] * net) == ["A", nxt["A"], nxt[nxt["A"]]][round(f[2] * 3) % 3]

    # ---------------- In-plane replicas giving (approximately) the same box ----------------
    # The metal is the substrate: the box is a whole number of metal cells and the MXene takes the strain.
    replicas = []                                      # per direction: (MXene replicas, metal replicas, strain on MXene)
    for L_mx, L_m in zip(mxene.lattice.abc[:2], oriented.lattice.abc[:2]):
        for n in range(1, p["max_replicas"] + 1):
            m = max(1, round(n * L_m / L_mx))
            strain = n * L_m / (m * L_mx) - 1
            if abs(strain) <= p["tol"]:
                replicas.append((m, n, strain))
                break
        else:
            raise ValueError(f"No match within {p['tol']:.1%} up to {p['max_replicas']} replicas; raise the tolerance or max replicas")
    (mx_x, m_x, eps_x), (mx_y, m_y, eps_y) = replicas

    # ---------------- Location: metal (111) on MXene (0001), metal [1-10] along x ----------------
    gap, shift, n_layers = p["gap"], p["shift"], p["metal_layers"]
    first = sorted({"A", "B", "C"} - {sites[-1], sites[-2]})[0] if p["metal_site"] == "auto" else p["metal_site"]
    metal_sites = [first]
    while len(metal_sites) < n_layers:
        metal_sites.append(nxt[metal_sites[-1]])
    metal_super = oriented.copy()
    metal_super.make_supercell([m_x, m_y, math.ceil(n_layers / 3)])       # three (111) planes per oriented cell
    metal_super.remove_sites([k for k, s in enumerate(metal_super) if s.coords[2] > (n_layers - 1) * d111 + 1e-3])

    box_x, box_y = m_x * oriented.lattice.a, m_y * oriented.lattice.b
    a_s, b_s = box_x / mx_x, box_y / mx_y              # strained MXene cell; its layer heights stay unstrained
    z_top = c + gap + metal_super.cart_coords[:, 2].max()                  # vacuum only below the MXene
    interface_lattice = Lattice.orthorhombic(box_x, box_y, z_top)

    species, coords, layer, part = [], [], [], []
    for i in range(mx_x):                              # MXene replicas, copied by hand: make_supercell
        for j in range(mx_y):                          # would wrap the top layer from z = c to z = 0
            for s in mxene:                            # same fractional x, y in the strained cell = strained MXene
                species.append(s.species_string)
                coords.append([((i + s.frac_coords[0]) * a_s + shift[0]) % box_x,   # the shift slides the MXene
                               ((j + s.frac_coords[1]) * b_s + shift[1]) % box_y, s.coords[2]])
                layer.append(s.properties["layer"])
                part.append("mxene")

    # Bottom metal layer is on A at the origin; move it to the first site of the (unshifted) MXene grid. The metal is
    # the substrate: it stays there, and the shift moves the MXene instead.
    offset = np.array(SITES[first]) * [a_s, b_s]
    for s in metal_super:                              # the box is whole metal cells: the metal keeps its lattice
        species.append(s.species_string)
        x = (s.frac_coords[0] + offset[0] / box_x) % 1 * box_x
        y = (s.frac_coords[1] + offset[1] / box_y) % 1 * box_y
        coords.append([x, y, c + gap + s.coords[2]])
        layer.append(len(layers) + round(s.coords[2] / d111))
        part.append("metal")

    interface = Structure(interface_lattice, species, coords, coords_are_cartesian=True, to_unit_cell=False,
                          site_properties={"layer": layer, "part": part})

    # ---------------- Outputs ----------------
    fixed = fixed_atoms(layer, len(layers), n_layers, int(p["fixed_layers"]))
    z = interface.cart_coords[:, 2]
    stack = []
    for i in range(len(layers) + n_layers):
        on = [k for k, L in enumerate(layer) if L == i]
        names = [species[k] for k in on]
        stack.append(dict(index=i, part=part[on[0]], site=sites[i] if i < len(layers) else metal_sites[i - len(layers)],
                          species={e: names.count(e) for e in dict.fromkeys(names)}, z=round(float(z[on].mean()), 4)))

    r = lambda v, n=4: round(float(v), n)
    turn = -1 if p["mxene_rotation"] == 180 else 1                         # the MXene's a and b turn with it
    # Cubic cell vectors in the interface frame (rows), for the (hkl) of the viewer.
    rotation = np.array(ORIENT, dtype=float) / np.linalg.norm(ORIENT, axis=1)[:, None]
    if mirror:
        rotation[1] *= -1
    outputs = dict(
        inputs=p,
        mxene=dict(formula=formula, core=core, family=row["family"],
                   termination=termination, a=r(a), a_sheet=a_sheet, a_row=core + ("O2" if a_row == "O" else ""),
                   source=row["source"][a_row], stacking=stacking, o_site=p["o_site"], o_sites=o_sites_of(layers, site_string),
                   sites_string="".join(sites),
                   presets=presets, rotation=p["mxene_rotation"], layers=layers, sites=sites,
                   cell=[r(a), r(np.sqrt(3) * a), r(c)], strained_cell=[r(a_s), r(b_s), r(c)],
                   matrix=(np.diag([turn * a_s, turn * b_s, c]).round(4) + 0.0).tolist(),  # strained cell vectors, interface frame
                   thickness=r(heights[-1]), **({"stacking_auto": auto} if auto else {})),
        metal=dict(**{**metal_row, "a": r(a_m), "a111": r(a111)}, a_sheet=metal_row["a"], space_group=f"{symbol} ({number})", layers=n_layers, d111=r(d111),
                   orientation="(111) ∥ MXene (0001), [1-10] ∥ x, [11-2] ∥ y", stacking=p["metal_stacking"],
                   sites=metal_sites, cell=[r(v) for v in oriented.lattice.abc],
                   matrix=np.round(a_m * rotation.T + 0.0, 6).tolist()),         # cubic cell vectors, interface frame
        supercell=dict(x=dict(mxene=mx_x, metal=m_x, length=r(box_x), strain=r(eps_x, 6)),
                   y=dict(mxene=mx_y, metal=m_y, length=r(box_y), strain=r(eps_y, 6))),
        interface=dict(formula=interface.composition.formula, n_atoms=len(interface), n_atoms_mxene=part.count("mxene"),
                       fixed_atoms=len(fixed), box=[r(box_x), r(box_y), r(z_top)], layers=stack),
        spreadsheet=dict(file=SPREADSHEET.name, sha256=SHA256),
        files={"POSCAR": interface_poscar(interface, fixed, f"{formula} / {p['metal']}(111)"),
               f"POSCAR_{formula}": mxene.to(fmt="poscar"),
               f"POSCAR_{p['metal']}": metal.to(fmt="poscar")},
    )
    return interface, outputs


if __name__ == "__main__":
    inputs = json.loads(Path(sys.argv[1]).read_text()) if len(sys.argv) > 1 else {}
    _, outputs = build(inputs)
    for name, text in outputs["files"].items():
        Path(name).write_text(text)
    Path("outputs.json").write_text(json.dumps(outputs, indent=2) + "\n")
    print(outputs["interface"]["formula"], outputs["supercell"])
