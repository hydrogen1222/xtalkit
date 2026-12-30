"""Write ordered structures (POSCAR or P1 CIF)."""

from __future__ import annotations

import math
import os

import numpy as np

from xtalkit.disorder.model import VACANCY
from xtalkit.disorder.problem import Problem


def occupants(problem: Problem, labels: np.ndarray) -> list[tuple[str, np.ndarray]]:
    """``(element, fractional coordinate)`` of every atom; vacancies dropped."""
    cell, parent = problem.cell, problem.cell.parent
    chosen = {int(i): problem.species[v] for i, v in zip(problem.active, labels)}
    atoms = []
    for i in range(cell.n_positions):
        name = chosen.get(i) or next(iter(parent.orbits[cell.orbit[i]]["species"]))
        if name != VACANCY:
            atoms.append((name, cell.frac[i]))
    # Same element order in every file, so one POTCAR fits them all.
    order = list(dict.fromkeys(x for o in parent.orbits for x in o["species"]))
    atoms.sort(key=lambda a: order.index(a[0]))
    return atoms


def formula(atoms) -> str:
    counts: dict[str, int] = {}
    for name, _ in atoms:
        counts[name] = counts.get(name, 0) + 1
    return "".join(f"{k}{v if v > 1 else ''}" for k, v in counts.items())


def compact_basis(lattice: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """A shorter basis of the same lattice, without rotating the crystal.

    Returns ``(new_lattice, m)`` with ``new = m @ old`` and integer ``m`` of
    determinant +1 (Minkowski-style greedy size reduction).
    """
    basis = np.array(lattice, float)
    m = np.eye(3, dtype=int)
    changed = True
    while changed:
        changed = False
        for i in range(3):
            for j in range(3):
                if i == j:
                    continue
                k = int(np.rint(basis[i] @ basis[j] / (basis[j] @ basis[j])))
                if not k:
                    continue
                new = basis[i] - k * basis[j]
                if np.linalg.norm(new) < np.linalg.norm(basis[i]) - 1e-8:
                    basis[i] = new
                    m[i] -= k * m[j]
                    changed = True
    return basis, m


def write_structure(path: str, lattice, atoms, fmt: str, title: str,
                    reduce_basis: bool = False) -> None:
    lattice = np.array(lattice, float)
    frac = np.array([x for _, x in atoms], float)
    if reduce_basis:
        lattice, m = compact_basis(lattice)
        frac = frac @ np.linalg.inv(m)
    frac = frac % 1.0
    frac[np.abs(frac - 1.0) < 1e-8] = 0.0
    names = [n for n, _ in atoms]
    if fmt == "vasp":
        order = list(dict.fromkeys(names))
        lines = [title, "1.0"]
        lines += [" ".join(f"{v:18.12f}" for v in row) for row in lattice]
        lines.append(" ".join(order))
        lines.append(" ".join(str(names.count(e)) for e in order))
        lines.append("Direct")
        lines += [" ".join(f"{v:.10f}" for v in x) for x in frac]
    elif fmt == "cif":
        a, b, c = (np.linalg.norm(v) for v in lattice)

        def angle(u, v):
            cos = u @ v / np.linalg.norm(u) / np.linalg.norm(v)
            return math.degrees(math.acos(max(-1.0, min(1.0, cos))))

        va, vb, vc = lattice
        lines = [
            "data_" + "".join(ch if ch.isalnum() else "_" for ch in title),
            f"_cell_length_a {a:.8f}", f"_cell_length_b {b:.8f}",
            f"_cell_length_c {c:.8f}",
            f"_cell_angle_alpha {angle(vb, vc):.6f}",
            f"_cell_angle_beta {angle(va, vc):.6f}",
            f"_cell_angle_gamma {angle(va, vb):.6f}",
            "_symmetry_space_group_name_H-M 'P 1'",
            "_symmetry_Int_Tables_number 1", "loop_",
            "_atom_site_label", "_atom_site_type_symbol",
            "_atom_site_fract_x", "_atom_site_fract_y", "_atom_site_fract_z",
            "_atom_site_occupancy",
        ]
        seen: dict[str, int] = {}
        for name, x in zip(names, frac):
            seen[name] = seen.get(name, 0) + 1
            lines.append(f"{name}{seen[name]} {name} "
                         + " ".join(f"{v:.10f}" for v in x) + " 1")
    else:
        raise ValueError("format must be 'vasp' or 'cif'")
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("\n".join(lines) + "\n")


def new_directory(path: str) -> str:
    """Create ``path``; refuse to mix results with an earlier run."""
    if os.path.exists(path):
        if not os.path.isdir(path):
            raise NotADirectoryError(path)
        if os.listdir(path):
            raise FileExistsError(f"output directory is not empty: {path}")
    else:
        os.makedirs(path)
    return path
