"""Point-charge (Ewald) energies and a Monte Carlo search for low ones.

This is an electrostatic model with fixed formal charges on fixed sites. It is
a screening tool to choose candidates for DFT or an interatomic potential, not
a substitute for them.
"""

from __future__ import annotations

import heapq

import numpy as np

from xtalkit.disorder.generate import canonical_key, degeneracy_of
from xtalkit.disorder.model import VACANCY
from xtalkit.disorder.problem import Problem
from xtalkit.disorder.sampling import find_allowed, movable_orbits, random_labels


def parse_charges(tokens) -> dict[str, float]:
    charges: dict[str, float] = {}
    for token in tokens or []:
        try:
            name, value = token.split(":")
            charges[name] = float(value)
        except ValueError as exc:
            raise ValueError(f"bad charge {token!r}; expected e.g. S:-2") from exc
    return charges


COULOMB = 14.3996454784  # e^2 / (4 pi eps0), in eV * Å


def ewald_matrix(cell) -> np.ndarray:
    """``M`` with ``E = q.M.q`` (eV) for point charges on every position.

    Only one row per translation class is summed; the others follow from the
    translational symmetry of the supercell.
    """
    from scipy.special import erfc

    lattice, frac = cell.lattice, cell.frac
    n = len(frac)
    volume = abs(np.linalg.det(lattice))
    reciprocal = np.linalg.inv(lattice).T  # without 2 pi
    # Splitting parameter balancing the two sums; 1e-12 truncation error.
    eta = np.sqrt(np.pi) * (n / volume**2) ** (1 / 6)
    cutoff = 5.3
    r_max, g_max = cutoff / eta, 2 * eta * cutoff

    def lattice_points(basis, dual, radius):
        reach = [int(np.ceil(radius * np.linalg.norm(v))) + 1 for v in dual]
        index = np.array(np.meshgrid(*[np.arange(-r, r + 1) for r in reach],
                                     indexing="ij")).reshape(3, -1).T
        return index, index @ basis

    _, images = lattice_points(lattice, reciprocal, r_max)
    g_index, g_vectors = lattice_points(2 * np.pi * reciprocal,
                                        lattice / (2 * np.pi), g_max)
    length = np.linalg.norm(g_vectors, axis=1)
    keep = (length > 1e-8) & (length < g_max)
    g_index, length = g_index[keep], length[keep]
    g_weight = 4 * np.pi / volume * np.exp(-(length / (2 * eta)) ** 2) / length**2

    matrix = np.full((n, n), np.nan)
    for i in range(n):
        if not np.isnan(matrix[i, 0]):
            continue
        delta = frac - frac[i]
        delta -= np.rint(delta)
        row = np.zeros(n)
        cart = delta @ lattice
        for start in range(0, n, 64):
            d = np.linalg.norm(cart[start:start + 64, None, :]
                               + images[None, :, :], axis=2)
            near = (d > 1e-8) & (d < r_max)
            values = np.zeros_like(d)
            values[near] = erfc(eta * d[near]) / d[near]
            row[start:start + 64] = values.sum(axis=1)
            phase = 2 * np.pi * delta[start:start + 64] @ g_index.T
            row[start:start + 64] += np.cos(phase) @ g_weight
        row[i] -= 2 * eta / np.sqrt(np.pi)
        row -= np.pi / (volume * eta**2)  # cancels for a neutral cell
        for perm in cell.translation_permutations:
            matrix[perm[i], perm] = row
    return COULOMB / 2 * matrix


class EwaldModel:
    """E = q.M.q, with M computed once for all positions of the supercell."""

    def __init__(self, problem: Problem, charges: dict[str, float]):
        cell, parent = problem.cell, problem.cell.parent
        fixed = np.zeros(cell.n_positions)
        needed = set(problem.species) - {VACANCY}
        for i in range(cell.n_positions):
            species = parent.orbits[cell.orbit[i]]["species"]
            if len(species) == 1:
                needed.add(next(iter(species)))
        missing = sorted(needed - set(charges))
        if missing:
            raise ValueError("give a charge for every element with --charges "
                             f"(missing: {', '.join(missing)})")
        self.values = np.array([charges.get(s, 0.0) for s in problem.species])
        for i in range(cell.n_positions):
            species = parent.orbits[cell.orbit[i]]["species"]
            if len(species) == 1:
                fixed[i] = charges[next(iter(species))]

        total = float(fixed.sum())
        for counts in problem.counts:
            total += float(counts @ self.values)
        if abs(total) > 1e-6:
            raise ValueError(
                f"cell is not charge neutral (total {total:+.4f} e); check the "
                "charges and occupancies")

        matrix = ewald_matrix(cell)
        active = problem.active
        rest = np.setdiff1d(np.arange(cell.n_positions), active)
        self.aa = matrix[np.ix_(active, active)]
        self.field = 2 * matrix[np.ix_(active, rest)] @ fixed[rest]
        self.constant = float(fixed[rest] @ matrix[np.ix_(rest, rest)] @ fixed[rest])

    def potential(self, labels: np.ndarray) -> np.ndarray:
        """Vector ``p`` used by :meth:`swap_delta`."""
        return 2 * self.aa @ self.values[labels] + self.field

    def swap_delta(self, labels, potential, i: int, j: int) -> float:
        """Energy change of exchanging the species on ``i`` and ``j``; O(1)."""
        d = self.values[labels[j]] - self.values[labels[i]]
        return float(d * (potential[i] - potential[j])
                     + d * d * (self.aa[i, i] + self.aa[j, j] - 2 * self.aa[i, j]))

    def energy(self, labels: np.ndarray) -> float:
        """Energy of the whole supercell in eV."""
        q = self.values[labels]
        return float(q @ self.aa @ q + self.field @ q + self.constant)


def _propose(problem: Problem, orbits, weights, labels, rng):
    """One swap per chain: ``(i, j)`` in the same orbit, different species."""
    chains = len(labels)
    i = np.empty(chains, int)
    j = np.empty(chains, int)
    chosen = rng.choice(len(orbits), size=chains, p=weights)
    for k, slots in enumerate(orbits):
        rows = np.flatnonzero(chosen == k)
        if not len(rows):
            continue
        first = slots[rng.integers(len(slots), size=len(rows))]
        different = labels[rows][:, slots] != labels[rows, first][:, None]
        score = np.where(different, rng.random(different.shape), -1.0)
        i[rows] = first
        j[rows] = slots[score.argmax(axis=1)]
    return i, j


def _still_allowed(problem: Problem, new, i, j) -> np.ndarray:
    """Which chains obey all rules after swapping (they did before)."""
    ok = np.ones(len(new), bool)
    if problem.conflict is not None:
        everywhere = np.arange(problem.n)[None, :]
        for site in (i, j):
            label = new[np.arange(len(new)), site]
            clash = problem.conflict[site[:, None], label[:, None],
                                     everywhere, new]
            ok &= ~clash.any(axis=1) & ~problem.banned[site, label]
    if problem.coordination:
        for row in np.flatnonzero(ok):
            ok[row] = not problem.coordination_violations(new[row])
    return ok


def anneal(problem: Problem, model: EwaldModel, keep: int = 10,
           steps: int | None = None, restarts: int = 32, seed: int = 0,
           t_start: float = 2.0, t_end: float = 0.02,
           restart_minima: list | None = None,
           progress=None):
    """Simulated annealing over swaps; returns the lowest distinct minima found.

    ``restarts`` independent chains run side by side for ``steps`` swaps each
    (default: 1000 per disordered position, at least 20000). Returns a list of
    ``(energy, labels, degeneracy, restart)`` sorted by energy, where
    ``restart`` is the chain that met the structure first; pass a list as
    ``restart_minima`` to collect the best energy of every chain. Temperatures
    are in eV and only steer the search. Nothing proves global optimality.
    """
    if steps is None:
        steps = max(20_000, 1000 * problem.n)
    if keep < 1 or steps < 1 or restarts < 1:
        raise ValueError("keep, steps and restarts must be at least 1")
    rng = np.random.default_rng(seed)
    heap: list = []          # max-heap on energy via negation
    kept: set[bytes] = set()
    counter = 0

    def offer(energy, labels, restart):
        nonlocal counter
        if len(heap) >= keep and energy >= -heap[0][0] - 1e-9:
            return
        key = canonical_key(problem, labels)
        if key in kept:
            return
        kept.add(key)
        counter += 1
        entry = (-energy, counter, key, labels.copy(), restart)
        if len(heap) < keep:
            heapq.heappush(heap, entry)
        else:
            kept.discard(heapq.heappushpop(heap, entry)[2])

    labels = np.array([
        find_allowed(problem, rng) if problem.constrained
        else random_labels(problem, rng) for _ in range(restarts)])
    energy = np.array([model.energy(x) for x in labels])
    potential = np.array([model.potential(x) for x in labels])
    lowest = energy.copy()
    for chain in range(restarts):
        offer(energy[chain], labels[chain], chain)

    orbits = movable_orbits(problem)
    if orbits:
        weights = np.array([len(o) for o in orbits], float)
        weights /= weights.sum()
    rows = np.arange(restarts)
    cooling = (t_end / t_start) ** (1 / max(steps - 1, 1))
    temperature = t_start
    values, aa = model.values, model.aa
    diagonal = np.diag(aa)
    for step in range(steps if orbits else 0):
        if progress and step % 500 == 0:
            progress(step)
        temperature *= cooling
        i, j = _propose(problem, orbits, weights, labels, rng)
        new = labels.copy()
        new[rows, i], new[rows, j] = labels[rows, j], labels[rows, i]
        change = values[labels[rows, j]] - values[labels[rows, i]]
        delta = (change * (potential[rows, i] - potential[rows, j])
                 + change**2 * (diagonal[i] + diagonal[j] - 2 * aa[i, j]))
        accept = rng.random(restarts) < np.exp(np.minimum(-delta / temperature, 0))
        if problem.constrained and accept.any():
            chosen = np.flatnonzero(accept)
            accept[chosen] = _still_allowed(problem, new[chosen], i[chosen],
                                            j[chosen])
        moved = np.flatnonzero(accept)
        if not len(moved):
            continue
        labels[moved] = new[moved]
        energy[moved] += delta[moved]
        potential[moved] += 2 * change[moved, None] * (aa[i[moved]] - aa[j[moved]])
        if step % 1000 == 999:  # stop round-off from accumulating
            energy = np.array([model.energy(x) for x in labels])
            potential = np.array([model.potential(x) for x in labels])
        lowest = np.minimum(lowest, energy)
        worst = -heap[0][0] if len(heap) >= keep else np.inf
        for chain in moved[energy[moved] < worst - 1e-9]:
            offer(energy[chain], labels[chain], int(chain))
    if progress:
        progress(steps)
    if restart_minima is not None:
        restart_minima.extend(float(v) for v in lowest)
    found = [(model.energy(x), x, degeneracy_of(problem, x), restart)
             for _, _, _, x, restart in heap]
    return sorted(found, key=lambda item: item[0])
