"""A combinatorial problem: which species goes on which disordered position."""

from __future__ import annotations

from dataclasses import dataclass, field
from math import factorial

import numpy as np

from xtalkit.disorder.model import VACANCY, Parent
from xtalkit.disorder.supercell import Supercell

# An atom count this close to an integer is refinement round-off
# (e.g. 0.38889 * 144 = 56.0002), not a change of composition.
COUNT_TOLERANCE = 0.01


def integer_counts(parent: Parent, volume: int, allow_rounding: bool = False):
    """Atoms of each species on each disordered orbit of a supercell.

    Returns ``(counts, changes)``; ``changes`` lists every value that had to be
    rounded by more than :data:`COUNT_TOLERANCE`.
    """
    counts: list[dict[str, int]] = []
    changes: list[str] = []
    for index in parent.disordered_orbits:
        orbit = parent.orbits[index]
        total = orbit["size"] * volume
        exact = {s: float(occ) * total for s, occ in orbit["species"].items()}
        rounded = {s: int(v) for s, v in exact.items()}
        # Largest remainder keeps the total equal to the number of positions.
        order = sorted(exact, key=lambda s: exact[s] - rounded[s], reverse=True)
        for species in order[:total - sum(rounded.values())]:
            rounded[species] += 1
        if sum(rounded.values()) != total:
            raise ValueError(
                f"{orbit['label']}: occupancies cannot be turned into {total} "
                "whole positions; check that they sum to at most 1")
        for species, value in exact.items():
            if abs(value - rounded[species]) > COUNT_TOLERANCE:
                changes.append(
                    f"{orbit['label']}: {species} {value:.3f} -> {rounded[species]}")
        counts.append(rounded)
    if changes and not allow_rounding:
        raise ValueError(
            f"occupancies do not give whole atoms in a {volume}-fold cell ("
            + "; ".join(changes) + "). Use a commensurate cell (see "
            "`xtalkit order check`) or pass --allow-rounding.")
    return counts, changes


def commensurate_volumes(parent: Parent, limit: int = 64) -> list[int]:
    out = []
    for volume in range(1, limit + 1):
        try:
            integer_counts(parent, volume)
        except ValueError:
            continue
        out.append(volume)
    return out


def neighbour_numbers(lattice: np.ndarray, first: np.ndarray,
                      second: np.ndarray, radius: float) -> np.ndarray:
    """``out[i, j]``: periodic images of ``second[j]`` within ``radius`` of
    ``first[i]``.

    Every image is counted, so the result does not depend on the supercell
    being large or orthogonal. A position is not its own neighbour.
    """
    # |n_k| <= radius * |b_k| + 1 covers all images after wrapping.
    reciprocal = np.linalg.inv(lattice).T
    reach = [int(np.ceil(radius * np.linalg.norm(b))) + 1 for b in reciprocal]
    shifts = np.array(np.meshgrid(*[np.arange(-r, r + 1) for r in reach],
                                  indexing="ij")).reshape(3, -1).T
    offsets = shifts @ lattice
    out = np.zeros((len(first), len(second)), int)
    for i, point in enumerate(first):
        delta = second - point
        delta -= np.rint(delta)
        cart = delta @ lattice
        length = np.linalg.norm(cart[:, None, :] + offsets[None, :, :], axis=2)
        out[i] = ((length < radius) & (length > 1e-4)).sum(axis=1)
    return out


def _element_pair(text: str, token: str) -> tuple[str, str]:
    parts = text.split("-")
    if len(parts) != 2 or not all(parts):
        raise ValueError(f"bad rule {token!r}: expected two species such as Li-Li")
    return parts[0], parts[1]


def parse_min_distances(tokens) -> list[tuple[str, str, float]]:
    """Parse ``Li-Li:1.8``: these two species are never closer than 1.8 Å."""
    rules = []
    for token in tokens or []:
        try:
            pair, value = token.split(":")
            distance = float(value)
        except ValueError as exc:
            raise ValueError(
                f"bad --min-distance {token!r}; expected e.g. Li-Li:1.8") from exc
        if not (distance > 0 and np.isfinite(distance)):
            raise ValueError(f"bad distance in {token!r}")
        rules.append((*_element_pair(pair, token), distance))
    return rules


def parse_coordination(tokens) -> list[tuple[str, str, float, int, int]]:
    """Parse ``B-O:2.4:3``, ``B-O:2.4:1-3`` or ``P-S+O:2.4:3-4``.

    Every B must have that many O neighbours within 2.4 Å; ``S+O`` counts
    both species together.
    """
    rules = []
    for token in tokens or []:
        try:
            pair, radius, number = token.split(":")
            radius = float(radius)
            low, _, high = number.partition("-")
            low = int(low)
            high = int(high) if high else low
        except ValueError as exc:
            raise ValueError(
                f"bad --coordination {token!r}; expected e.g. B-O:2.4:3 or "
                "P-S+O:2.4:3-4") from exc
        if not (radius > 0 and np.isfinite(radius)) or not 0 <= low <= high:
            raise ValueError(f"bad numbers in {token!r}")
        center, neighbour = _element_pair(pair, token)
        if not all(neighbour.split("+")):
            raise ValueError(f"bad species list in {token!r}")
        rules.append((center, neighbour, radius, low, high))
    return rules


@dataclass
class Coordination:
    center: int             # label index of the central species, -1 if fixed
    centers: np.ndarray     # variable or fixed positions that can be a centre
    neighbours: np.ndarray  # (len(centers), n_active) image counts
    neighbour: np.ndarray   # label indices counted as neighbours, may be empty
    fixed: np.ndarray       # neighbours contributed by ordered atoms
    low: int
    high: int


@dataclass
class Problem:
    """Labels are indices into ``species``; only disordered positions vary."""

    cell: Supercell
    species: list[str]
    active: np.ndarray                 # supercell indices of variable positions
    orbit_slots: list[np.ndarray]      # per disordered orbit: indices into active
    counts: list[np.ndarray]           # per disordered orbit: count per species
    permutations: np.ndarray           # (G, n_active), indices into active
    translations: np.ndarray
    banned: np.ndarray = None          # (n, s) bool: label not allowed there
    conflict: np.ndarray | None = None  # (n, s, n, s) bool: forbidden pairs
    coordination: list[Coordination] = field(default_factory=list)
    changes: list[str] = field(default_factory=list)
    base: np.ndarray | None = None     # labels kept on orbits not listed above

    @property
    def n(self) -> int:
        return len(self.active)

    @property
    def constrained(self) -> bool:
        return self.conflict is not None or bool(self.coordination)

    def raw_count(self) -> int:
        """Labelled configurations, ignoring symmetry and all rules."""
        total = 1
        for counts in self.counts:
            total *= factorial(int(counts.sum()))
            for c in counts:
                total //= factorial(int(c))
        return total

    def pair_violations(self, labels: np.ndarray) -> int:
        if self.conflict is None:
            return 0
        index = np.arange(self.n)
        pairs = self.conflict[index[:, None], labels[:, None],
                              index[None, :], labels]
        return int(pairs.sum()) // 2 + int(self.banned[index, labels].sum())

    def coordination_violations(self, labels: np.ndarray) -> int:
        total = 0
        for rule in self.coordination:
            number = rule.fixed + rule.neighbours @ np.isin(labels, rule.neighbour)
            if rule.center >= 0:
                number = number[labels[rule.centers] == rule.center]
            total += int(np.maximum(rule.low - number, 0).sum()
                         + np.maximum(number - rule.high, 0).sum())
        return total

    def n_violations(self, labels: np.ndarray) -> int:
        return self.pair_violations(labels) + self.coordination_violations(labels)

    def is_allowed(self, labels: np.ndarray) -> bool:
        return not self.constrained or self.n_violations(labels) == 0


def build_problem(cell: Supercell, min_distance=None, coordination=None,
                  allow_rounding: bool = False) -> Problem:
    parent = cell.parent
    counts_by_orbit, changes = integer_counts(parent, cell.volume, allow_rounding)
    species: list[str] = []
    for orbit in parent.disordered_orbits:
        for name in parent.orbits[orbit]["species"]:
            if name not in species:
                species.append(name)
    species.sort(key=lambda s: (s == VACANCY, s))

    active = np.flatnonzero(np.isin(cell.orbit, parent.disordered_orbits))
    position = -np.ones(cell.n_positions, int)
    position[active] = np.arange(len(active))
    orbit_slots, counts = [], []
    for orbit, by_species in zip(parent.disordered_orbits, counts_by_orbit):
        orbit_slots.append(position[np.flatnonzero(cell.orbit == orbit)])
        counts.append(np.array([by_species.get(s, 0) for s in species]))

    perms = np.unique(position[cell.permutations[:, active]], axis=0)
    trans = np.unique(position[cell.translation_permutations[:, active]], axis=0)
    problem = Problem(cell, species, active, orbit_slots, counts, perms, trans,
                      banned=np.zeros((len(active), len(species)), bool),
                      changes=changes)
    if min_distance:
        _add_distance_rules(problem, min_distance)
    if coordination:
        _add_coordination_rules(problem, coordination)
    return problem


def _fixed_elements(problem: Problem) -> dict[str, np.ndarray]:
    """Positions of each fully ordered element."""
    cell, parent = problem.cell, problem.cell.parent
    out: dict[str, list[int]] = {}
    for i in range(cell.n_positions):
        species = parent.orbits[cell.orbit[i]]["species"]
        if len(species) == 1:
            out.setdefault(next(iter(species)), []).append(i)
    return {k: np.array(v) for k, v in out.items()}


def _check_known(problem: Problem, fixed: dict, *names: str) -> None:
    for name in names:
        if name not in fixed and name not in problem.species:
            known = sorted(set(fixed) | set(problem.species) - {VACANCY})
            raise ValueError(f"rule mentions {name!r}, which is not in the "
                             f"structure (species: {', '.join(known)})")
    if VACANCY in names:
        raise ValueError("rules cannot refer to vacancies")


def _add_distance_rules(problem: Problem, rules) -> None:
    n, s = problem.n, len(problem.species)
    cell = problem.cell
    fixed = _fixed_elements(problem)
    conflict = np.zeros((n, s, n, s), bool)
    points = cell.frac[problem.active]
    for a, b, limit in rules:
        _check_known(problem, fixed, a, b)
        if a not in problem.species and b not in problem.species:
            raise ValueError(f"rule {a}-{b} involves only ordered atoms")
        if a in problem.species and b in problem.species:
            ia, ib = problem.species.index(a), problem.species.index(b)
            close = neighbour_numbers(cell.lattice, points, points, limit) > 0
            if a == b:
                # A position too close to its own periodic image.
                problem.banned[np.diag(close), ia] = True
            np.fill_diagonal(close, False)
            conflict[:, ia, :, ib] |= close
            conflict[:, ib, :, ia] |= close.T
        for x, y in ((a, b), (b, a)):
            if x in problem.species and y in fixed:
                near = neighbour_numbers(
                    cell.lattice, points, cell.frac[fixed[y]], limit)
                problem.banned[near.any(axis=1), problem.species.index(x)] = True
    problem.conflict = conflict


def _add_coordination_rules(problem: Problem, rules) -> None:
    cell = problem.cell
    fixed = _fixed_elements(problem)
    points = cell.frac[problem.active]
    for a, b, radius, low, high in rules:
        names = b.split("+")
        _check_known(problem, fixed, a, *names)
        if not {a, *names} & set(problem.species):
            raise ValueError(f"rule {a}-{b} involves only ordered atoms")
        labels = np.array([problem.species.index(x) for x in names
                           if x in problem.species], int)
        # An element can sit on ordered and on disordered positions at once.
        centers = []
        if a in problem.species:
            centers.append((problem.species.index(a), np.arange(problem.n), points))
        if a in fixed:
            centers.append((-1, fixed[a], cell.frac[fixed[a]]))
        for center, index, positions in centers:
            near = neighbour_numbers(cell.lattice, positions, points, radius)
            count = np.zeros(len(positions), int)
            for x in names:
                if x in fixed:
                    count += neighbour_numbers(cell.lattice, positions,
                                               cell.frac[fixed[x]], radius).sum(axis=1)
            problem.coordination.append(Coordination(
                center, index, near, labels, count, low, high))


def shortest_translation(lattice: np.ndarray) -> float:
    """Distance from an atom to its nearest periodic image.

    ``lattice`` should be a reduced basis (see ``output.compact_basis``).
    """
    shifts = np.array([[i, j, k] for i in range(-2, 3) for j in range(-2, 3)
                       for k in range(-2, 3) if (i, j, k) != (0, 0, 0)])
    return float(np.linalg.norm(shifts @ lattice, axis=1).min())
