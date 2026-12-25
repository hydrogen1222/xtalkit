"""Use enumlib or SHRY on the same :class:`Problem` as the built-in engine.

Whatever produced a structure, it is mapped back to the labels of the problem,
so symmetry reduction, degeneracy, rules and output are identical for all three
and their results can be compared one to one.
"""

from __future__ import annotations

import glob
import math
import os
import shutil
import subprocess

import numpy as np

from xtalkit.disorder.generate import canonical_key
from xtalkit.disorder.model import VACANCY
from xtalkit.disorder.problem import Problem

ENGINES = ("native", "enumlib", "shry")
_MATCH = 0.3  # Å, a structure atom this close to a position occupies it
_VACANCIES = {VACANCY, "X", "X0+", "Va0+"}


# ---------------------------------------------------------------- structures

def read_structure(path: str):
    """``(lattice, species, frac)`` of a POSCAR/vasp.N or CIF file."""
    from pymatgen.core import Structure

    name = os.path.basename(path).lower()
    fmt = "cif" if name.endswith(".cif") else "poscar"
    with open(path, encoding="utf-8") as handle:
        text = handle.read()
    structure = Structure.from_str(text, fmt=fmt)
    species, frac = [], []
    for site in structure:
        for element, amount in site.species.items():
            if abs(float(amount) - 1) > 1e-6:
                raise ValueError(f"{path}: not an ordered structure")
            species.append(getattr(element, "symbol", str(element))
                           if element.__class__.__name__ != "Species"
                           else element.element.symbol)
            frac.append(site.frac_coords)
    return np.array(structure.lattice.matrix), species, np.array(frac)


def _to_cell_frac(cell_lattice, lattice, frac):
    """Fractional coordinates of a structure in the basis of the supercell."""
    transform = lattice @ np.linalg.inv(cell_lattice)
    if (np.allclose(transform, np.rint(transform), atol=1e-3)
            and abs(abs(np.linalg.det(transform)) - 1) < 1e-3):
        return frac @ np.rint(transform)  # another basis of the same lattice
    if np.allclose(lattice @ lattice.T, cell_lattice @ cell_lattice.T,
                   rtol=1e-4, atol=1e-2):
        return frac  # same cell, rotated in space (CIF keeps no orientation)
    raise ValueError("the lattice does not match the --supercell that was given")


def _nearest(points, targets, lattice):
    delta = points[:, None, :] - targets[None, :, :]
    delta -= np.rint(delta)
    distance = np.linalg.norm(delta @ lattice, axis=2)
    best = distance.argmin(axis=1)
    return best, distance[np.arange(len(points)), best]


def structure_labels(problem: Problem, lattice, species, frac) -> np.ndarray:
    """Labels of one ordered structure; raises if it does not fit the problem."""
    cell, parent = problem.cell, problem.cell.parent
    frac = _to_cell_frac(cell.lattice, lattice, np.asarray(frac, float))
    real = [i for i, s in enumerate(species) if s not in _VACANCIES]
    species = [species[i] for i in real]
    frac = frac[real]

    allowed = [parent.orbits[k]["species"] for k in cell.orbit]
    shifts = [np.zeros(3)]
    ordered = [i for i, s in enumerate(allowed) if len(s) == 1]
    if ordered:  # another origin: put one ordered atom on each possible site
        names = [next(iter(allowed[i])) for i in ordered]
        first = min(set(names), key=names.count)
        if first in species:
            atom = frac[species.index(first)]
            shifts += [cell.frac[i] - atom
                       for i, n in zip(ordered, names) if n == first]
    for shift in shifts:
        where, distance = _nearest(frac + shift, cell.frac, cell.lattice)
        if (np.all(distance < _MATCH) and len(set(where)) == len(where)
                and all(s in allowed[i] for s, i in zip(species, where))):
            break
    else:
        raise ValueError("atoms do not sit on the sites of the disordered CIF "
                         "(relaxed structures cannot be imported)")

    occupant = dict(zip((int(i) for i in where), species))
    for i in ordered:
        if i not in occupant:
            raise ValueError("an ordered atom is missing")
    labels = np.empty(problem.n, np.int8)
    for k, position in enumerate(problem.active):
        name = occupant.get(int(position), VACANCY)
        if name not in problem.species or name not in allowed[position]:
            raise ValueError(f"a site has no atom or an unexpected one ({name})")
        labels[k] = problem.species.index(name)
    for slots, counts in zip(problem.orbit_slots, problem.counts):
        found = np.bincount(labels[slots], minlength=len(counts))
        if not np.array_equal(found, counts):
            raise ValueError(
                "composition differs from the disordered CIF: "
                f"{dict(zip(problem.species, found.tolist()))} instead of "
                f"{dict(zip(problem.species, counts.tolist()))}")
    return labels


def distinct(problem: Problem, labelings) -> list[np.ndarray]:
    """One representative (the canonical one) of every symmetry class."""
    keys = sorted({canonical_key(problem, labels) for labels in labelings})
    return [np.frombuffer(k, np.uint8).astype(np.int8) for k in keys]


# ------------------------------------------------------------------- enumlib

def write_enumlib_input(problem: Problem, directory: str) -> str:
    """``struct_enum.in`` with the chosen supercell as the parent cell.

    Using the supercell as enumlib's parent (cell size 1) enumerates exactly
    this cell shape and composition. Every orbit gets its own species numbers,
    so atoms cannot move between crystallographic sites.
    """
    cell, parent = problem.cell, problem.cell.parent
    numbers: dict[tuple, int] = {}
    amounts: list[int] = []
    variable = {int(p): k for k, slots in enumerate(problem.orbit_slots)
                for p in problem.active[slots]}
    lines = []
    for position in range(cell.n_positions):
        orbit = int(cell.orbit[position])
        if position in variable:
            counts = problem.counts[variable[position]]
            names = [(problem.species[s], int(c))
                     for s, c in enumerate(counts) if c]
        else:
            names = [(next(iter(parent.orbits[orbit]["species"])), None)]
        options = []
        for name, count in names:
            key = (orbit, name)
            if key not in numbers:
                numbers[key] = len(amounts)
                amounts.append(count if count is not None
                               else int((cell.orbit == orbit).sum()))
            options.append(numbers[key])
        xyz = cell.frac[position] @ cell.lattice
        lines.append(" ".join(f"{v:.8f}" for v in xyz) + " "
                     + "/".join(map(str, options)))
    total = cell.n_positions
    text = ["xtalkit order: supercell as parent", "bulk"]
    text += [" ".join(f"{v:.8f}" for v in row) for row in cell.lattice]
    text += [str(len(amounts)), str(total)] + lines
    text += ["1 1", "0.001", "full"]
    text += [f"{c} {c} {total}" for c in amounts]
    path = os.path.join(directory, "struct_enum.in")
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("\n".join(text) + "\n")
    # Which enumlib species number is which atom (needed to read makestr output).
    with open(os.path.join(directory, "species.txt"), "w", encoding="utf-8") as h:
        for (orbit, name), number in numbers.items():
            h.write(f"{number} {name} {parent.orbits[orbit]['label']}\n")
    return path


def _enumlib_binaries() -> tuple[str, str]:
    from xtalkit._env import setup_for_enumlib

    setup_for_enumlib()
    enum, make = shutil.which("enum.x"), shutil.which("makestr.x")
    if not enum or not make:
        raise RuntimeError("enum.x / makestr.x not found; build them with "
                           "bash scripts/build_enumlib.sh")
    return enum, make


def _run(command, directory, timeout):
    try:
        done = subprocess.run(command, cwd=directory, capture_output=True,
                              text=True, errors="replace", timeout=timeout,
                              check=False)
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError(f"{os.path.basename(command[0])} exceeded "
                           f"{timeout:.0f} s") from exc
    if done.returncode:
        raise RuntimeError(f"{os.path.basename(command[0])} failed:\n"
                           f"{(done.stdout + done.stderr)[-2000:]}")
    return done


def read_enumlib_output(problem: Problem, directory: str) -> list[np.ndarray]:
    """Labels of every ``vasp.N`` written by makestr.x in ``directory``."""
    names: dict[int, str] = {}
    with open(os.path.join(directory, "species.txt"), encoding="utf-8") as h:
        for line in h:
            number, name = line.split()[:2]
            names[int(number)] = name
    out = []
    for path in sorted(glob.glob(os.path.join(directory, "vasp.*")),
                       key=lambda p: int(p.rsplit(".", 1)[1])):
        with open(path, encoding="utf-8") as handle:
            rows = handle.read().split("\n")
        scale = float(rows[1].split()[0])
        lattice = np.array([rows[i].split()[:3] for i in (2, 3, 4)], float) * scale
        # makestr lists one count per enumlib species number, in order.
        counts = [int(v) for v in rows[5].split()]
        if len(counts) != len(names):
            raise RuntimeError(f"{path}: unexpected species line")
        species = [names[i] for i, c in enumerate(counts) for _ in range(c)]
        first = 7
        coordinates = np.array(
            [rows[first + i].split()[:3] for i in range(len(species))], float)
        if rows[6].strip()[:1].lower() in ("c", "k"):
            coordinates = coordinates * scale @ np.linalg.inv(lattice)
        out.append(structure_labels(problem, lattice, species, coordinates))
    return out


def run_enumlib(problem: Problem, directory: str, expected: int,
                timeout: float | None = None) -> list[np.ndarray]:
    enum, make = _enumlib_binaries()
    write_enumlib_input(problem, directory)
    try:
        _run([enum, "struct_enum.in"], directory, timeout)
    except RuntimeError as exc:
        # enum.x cost grows steeply with the number of (site, species) pairs,
        # even when the number of distinct structures is small.
        raise RuntimeError(f"{exc}\nenum.x struggles with several disordered "
                           "sites at once; use --engine native or shry") from exc
    with open(os.path.join(directory, "struct_enum.out"), encoding="utf-8",
              errors="replace") as handle:
        rows = handle.read().split("\nstart")
    total = len([r for r in rows[-1].split("\n")[1:] if r.strip()])
    if not total:
        raise RuntimeError("enum.x returned no structure")
    if total > 4 * expected + 100:
        raise RuntimeError(f"enum.x returned {total} structures, far more than "
                           f"the {expected} expected")
    _run([make, "struct_enum.out", "1", str(total)], directory, timeout)
    return read_enumlib_output(problem, directory)


# ---------------------------------------------------------------------- SHRY

def write_shry_input(input_cif: str, directory: str, scaling) -> str:
    from xtalkit.enumeration.shry_prepare import prepare_shry_input

    path = os.path.join(directory, "shry_ready.cif")
    prepare_shry_input(input_cif, path, strict=False, scaling_matrix=scaling)
    return path


def shry_arguments(scaling) -> list[str]:
    from xtalkit.enumeration.shry_backend import matrix_args

    return ["shry_ready.cif", "--scaling-matrix", *matrix_args(scaling),
            "--disable-progressbar"]


def read_shry_output(problem: Problem, directory: str) -> list[np.ndarray]:
    # Ordered structures are in slice*/; SHRY also writes a copy of its input.
    paths = sorted(glob.glob(os.path.join(directory, "**", "slice*", "*.cif"),
                             recursive=True))
    out = []
    for path in paths:
        out.append(structure_labels(problem, *read_structure(path)))
    return out


def run_shry(problem: Problem, directory: str, input_cif: str, scaling,
             timeout: float | None = None) -> list[np.ndarray]:
    from xtalkit.enumeration.shry_backend import ShryBackend

    command = ShryBackend().resolve()
    write_shry_input(input_cif, directory, scaling)
    _run([command, *shry_arguments(scaling)], directory, timeout)
    found = read_shry_output(problem, directory)
    if not found:
        raise RuntimeError("SHRY wrote no structure")
    return found


def pick_by_weight(degeneracies, number: int, seed: int) -> list[int]:
    """Choose ``number`` distinct classes, each in proportion to its size."""
    weights = np.array(degeneracies, float)
    rng = np.random.default_rng(seed)
    chosen = rng.choice(len(weights), size=min(number, len(weights)),
                        replace=False, p=weights / weights.sum())
    return sorted(int(i) for i in chosen)


def total_labelled(problem: Problem, degeneracies) -> bool:
    """Do the classes add up to every labelled configuration?"""
    return math.fsum(degeneracies) == problem.raw_count()
