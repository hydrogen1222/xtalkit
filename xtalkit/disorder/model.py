"""Read a disordered CIF into a primitive parent cell.

A *position* is one point of the crystal with a species -> occupancy map
(vacancy included). Positions related by symmetry form an *orbit*; atom counts
are conserved orbit by orbit, so e.g. Li on 16h and on 8f never exchange.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction

import gemmi
import numpy as np

from xtalkit.enumeration.cif_io import read_cif
from xtalkit.enumeration.formula import element_symbol, real_element_symbol
from xtalkit.enumeration.occupancy import parse_fraction
from xtalkit.enumeration.symmetry_audit import _lattice_matrix

VACANCY = "Va"
# Rows/images closer than this (Å) are the same crystallographic position.
MERGE_TOLERANCE = 0.1


@dataclass
class Parent:
    lattice: np.ndarray          # primitive cell, rows are vectors (Å)
    frac: np.ndarray             # (n, 3) positions in the primitive cell
    orbit: np.ndarray            # (n,) orbit index of each position
    orbits: list[dict]           # per orbit: {species: Fraction}, label, size
    rotations: np.ndarray        # (g, 3, 3) integer, fractional basis
    translations: np.ndarray     # (g, 3)
    input_matrix: np.ndarray     # input lattice = input_matrix @ lattice
    spacegroup: int
    symprec: float

    @property
    def n_positions(self) -> int:
        return len(self.frac)

    @property
    def disordered_orbits(self) -> list[int]:
        return [i for i, o in enumerate(self.orbits) if len(o["species"]) > 1]


def _close(delta: np.ndarray, lattice: np.ndarray) -> np.ndarray:
    delta = delta - np.rint(delta)
    return np.linalg.norm(delta @ lattice, axis=-1) < MERGE_TOLERANCE


def _expand(data, lattice: np.ndarray):
    """Apply the symmetry operations and merge coincident positions.

    Returns ``(points, rows)``: fractional coordinates and, per point, the
    indices of the CIF rows that occupy it. Merging by distance (not by equal
    strings) copes with rounded coordinates such as 0.3333.
    """
    ops = [gemmi.Op(op) for op in data.symops] or [gemmi.Op("x,y,z")]
    points = np.zeros((0, 3))
    rows: list[set[int]] = []
    for index, atom in enumerate(data.atoms):
        xyz = [float(atom.x), float(atom.y), float(atom.z)]
        for op in ops:
            new = np.array(op.apply_to_xyz(xyz), float) % 1.0
            hit = np.flatnonzero(_close(points - new, lattice))
            if len(hit):
                rows[hit[0]].add(index)
            else:
                points = np.vstack([points, new])
                rows.append({index})
    return points, rows


def _species_of(atoms, lattice) -> dict[str, Fraction]:
    """Composition of one position from the CIF rows that fall on it."""
    out: dict[str, Fraction] = {}
    listed: dict[str, list] = {}
    for atom in atoms:
        if element_symbol(atom.type_symbol) in ("X", VACANCY):
            continue
        name = real_element_symbol(atom.type_symbol)
        occ = parse_fraction(atom.occupancy)
        if occ < 0 or occ > 1:
            raise ValueError(f"occupancy of {atom.label} is {occ}, outside [0, 1]")
        here = np.array([float(atom.x), float(atom.y), float(atom.z)])
        earlier = listed.setdefault(name, [])
        if any(not _close(here - xyz, lattice) for xyz, _ in earlier):
            # The same atom written twice at symmetry-equivalent coordinates.
            if any(value != occ for _, value in earlier):
                raise ValueError(
                    f"{name} is listed twice on symmetry-equivalent positions "
                    f"with different occupancies (row {atom.label})")
            continue
        earlier.append((here, occ))
        if occ:
            out[name] = out.get(name, Fraction(0)) + occ
    total = sum(out.values(), Fraction(0))
    if total > 1 + Fraction(1, 1000):
        labels = ", ".join(a.label for a in atoms)
        raise ValueError(f"occupancies on site ({labels}) sum to {float(total):.5f} > 1")
    if total < 1 - Fraction(1, 1000):
        out[VACANCY] = 1 - total
    return out


def load_parent(cif_path: str, symprec: float = 0.01) -> Parent:
    """Load ``cif_path`` and reduce it to its primitive cell."""
    import spglib

    data = read_cif(cif_path)
    lattice = np.array(_lattice_matrix(data.cell), float)
    points, rows = _expand(data, lattice)

    # One "type" per distinct site composition; spglib then only maps a
    # position onto another one with the same disorder content.
    signatures: list[dict] = []
    types = []
    keep = []
    names = []
    for number, members in enumerate(rows):
        atoms = [data.atoms[i] for i in sorted(members)]
        species = _species_of(atoms, lattice)
        if not species or species == {VACANCY: 1}:
            continue  # an explicitly empty site
        if species not in signatures:
            signatures.append(species)
        types.append(signatures.index(species))
        keep.append(number)
        names.append("/".join(a.label for a in atoms
                              if element_symbol(a.type_symbol) not in ("X", VACANCY)))
    if not keep:
        raise ValueError("the CIF contains no atoms")
    frac = points[keep]

    found = spglib.standardize_cell(
        (lattice, frac, types), to_primitive=True, no_idealize=True,
        symprec=symprec)
    if found is None:
        raise ValueError("spglib could not determine the symmetry of this CIF")
    prim_lattice, prim_frac, prim_types = found
    prim_lattice = np.array(prim_lattice, float)
    prim_frac = np.array(prim_frac, float) % 1.0
    input_matrix = lattice @ np.linalg.inv(prim_lattice)
    if not np.allclose(input_matrix, np.rint(input_matrix), atol=1e-3):
        raise ValueError("input cell is not an integer supercell of the primitive cell")
    input_matrix = np.rint(input_matrix).astype(int)

    cell = (prim_lattice, prim_frac, list(prim_types))
    dataset = spglib.get_symmetry_dataset(cell, symprec=symprec)
    equivalent = dataset.equivalent_atoms
    reps = sorted({int(v) for v in equivalent})
    orbit = np.array([reps.index(int(v)) for v in equivalent])
    cart = prim_frac @ prim_lattice
    orbits = []
    for index, rep in enumerate(reps):
        source = int(np.argmin([
            np.linalg.norm((d - np.rint(d)) @ lattice)
            for d in cart[rep] @ np.linalg.inv(lattice) - frac
        ]))
        orbits.append({
            "species": signatures[int(prim_types[rep])],
            "label": names[source],
            "size": int((orbit == index).sum()),
        })
    return Parent(
        lattice=prim_lattice, frac=prim_frac, orbit=orbit, orbits=orbits,
        rotations=np.array(dataset.rotations, int),
        translations=np.array(dataset.translations, float),
        input_matrix=input_matrix, spacegroup=int(dataset.number),
        symprec=symprec,
    )
