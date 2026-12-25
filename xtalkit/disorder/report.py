"""Plain-language summary of what a disordered CIF implies."""

from __future__ import annotations

import numpy as np

from xtalkit.disorder.model import VACANCY, Parent
from xtalkit.disorder.problem import (
    commensurate_volumes,
    integer_counts,
    neighbour_numbers,
)

CLOSE = 2.0  # Å; pairs of partial positions closer than this are reported


def composition(parent: Parent) -> dict[str, float]:
    """Average atoms per primitive cell."""
    out: dict[str, float] = {}
    for orbit in parent.orbits:
        for name, occ in orbit["species"].items():
            if name != VACANCY:
                out[name] = out.get(name, 0.0) + float(occ) * orbit["size"]
    return out


def close_pairs(parent: Parent) -> list[tuple[str, str, float]]:
    """Shortest distance between partially occupied positions, per orbit pair."""
    partial = [i for i, o in enumerate(parent.orbit)
               if VACANCY in parent.orbits[o]["species"]]
    out: dict[tuple[str, str], float] = {}
    if not partial:
        return []
    points = parent.frac[partial]
    near = neighbour_numbers(parent.lattice, points, points, CLOSE)
    for a, b in zip(*np.nonzero(near)):
        delta = points[b] - points[a]
        shifts = np.array(np.meshgrid(*[[-1, 0, 1]] * 3)).reshape(3, -1).T
        lengths = np.linalg.norm((delta - np.rint(delta) + shifts)
                                 @ parent.lattice, axis=1)
        distance = float(lengths[lengths > 1e-4].min())
        key = tuple(sorted((parent.orbits[parent.orbit[partial[a]]]["label"],
                            parent.orbits[parent.orbit[partial[b]]]["label"])))
        out[key] = min(distance, out.get(key, distance))
    return [(a, b, d) for (a, b), d in sorted(out.items())]


def rounded_cells(parent: Parent, charges: dict | None = None,
                  limit: int = 32, show: int = 5) -> list[str]:
    """Cells whose rounded composition is closest to the CIF, smallest first."""
    found = []
    best = np.inf
    for volume in range(1, limit + 1):
        counts, _ = integer_counts(parent, volume, allow_rounding=True)
        atoms: dict[str, int] = {}
        error = 0.0
        pending = iter(counts)
        for orbit in parent.orbits:
            total = orbit["size"] * volume
            by_species = (next(pending) if len(orbit["species"]) > 1
                          else {next(iter(orbit["species"])): total})
            for name, number in by_species.items():
                if name != VACANCY:
                    atoms[name] = atoms.get(name, 0) + number
                exact = float(orbit["species"][name]) * total
                error = max(error, abs(number - exact) / total)
        if error >= best - 1e-9:
            continue
        best = error
        line = (f"  size {volume:>2}: " + " ".join(
            f"{k}{v}" for k, v in atoms.items())
            + f"   largest occupancy change {error:.4f}")
        if charges and not set(atoms) - set(charges):
            total_charge = sum(charges[k] * v for k, v in atoms.items())
            line += f", charge {total_charge:+g}"
        found.append(line)
    return found[-show:]


def describe(parent: Parent, charges: dict | None = None) -> str:
    cell_ratio = round(np.linalg.det(parent.input_matrix))
    header = (f"space group {parent.spacegroup}; your cell = "
              f"{cell_ratio} primitive cell(s)")
    lines = [header, "",
             "sites (per primitive cell):"]
    for orbit in parent.orbits:
        content = ", ".join(f"{k} {float(v):.4g}"
                            for k, v in orbit["species"].items())
        kind = "disordered" if len(orbit["species"]) > 1 else "ordered"
        lines.append(f"  {orbit['label']:<16} {orbit['size']:>3} positions  "
                     f"{kind:<10} {content}")
    atoms = composition(parent)
    lines += ["", "composition of your cell: " + " ".join(
        f"{k}{v * cell_ratio:.4g}" for k, v in atoms.items())]
    if charges:
        missing = sorted(set(atoms) - set(charges))
        if missing:
            lines.append(f"charge: not checked, no charge for {', '.join(missing)}")
        else:
            total = sum(charges[k] * v for k, v in atoms.items()) * cell_ratio
            lines.append(f"charge of your cell: {total:+.4f} e"
                         + ("" if abs(total) < 0.02 else "  <-- NOT NEUTRAL"))
    volumes = commensurate_volumes(parent)
    lines.append("")
    if not parent.disordered_orbits:
        lines.append("nothing is disordered: no ordering to do")
    elif volumes:
        shown = ", ".join(str(v) for v in volumes[:8])
        lines.append("cell sizes (number of primitive cells) with whole atoms: "
                     + shown + (" ..." if len(volumes) > 8 else ""))
        if cell_ratio not in volumes:
            lines.append("your cell is NOT one of them")
    else:
        lines.append("no cell up to 64 primitive cells gives whole atoms. "
                     "With --allow-rounding the closest choices are:")
        lines += rounded_cells(parent, charges)
    pairs = close_pairs(parent)
    if pairs:
        warning = ("partially occupied positions that are very close "
                   "(usually not both occupied; see --min-distance):")
        lines += ["", warning]
        lines += [f"  {a} - {b}: {d:.2f} Å" for a, b, d in pairs]
    return "\n".join(lines)
