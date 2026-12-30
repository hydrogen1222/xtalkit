"""Point-charge (Ewald) energies and a Monte Carlo search for low ones.

This is an electrostatic model with fixed formal charges on fixed sites. It is
a screening tool to choose candidates for DFT or an interatomic potential, not
a substitute for them.
"""

from __future__ import annotations

import numpy as np

from xtalkit.disorder.generate import canonical_key, degeneracy_of
from xtalkit.disorder.model import VACANCY
from xtalkit.disorder.problem import Problem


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


def default_steps(problem: Problem) -> int:
    """Swaps per restart when ``--steps`` is not given."""
    return max(20_000, 1000 * problem.n)


def anneal(problem: Problem, model: EwaldModel, keep: int = 10,
           steps: int | None = None, restarts: int = 32, seed: int = 0,
           t_start: float = 2.0, t_end: float = 0.02,
           restart_minima: list | None = None, progress=None,
           workers: int = 1, keep_per_chain: int | None = None):
    """Simulated annealing over swaps; returns the lowest distinct minima found.

    ``restarts`` independent chains run for ``steps`` swaps each (default:
    1000 per disordered position, at least 20000). Returns a list of
    ``(energy, labels, degeneracy, restart)`` sorted by energy, where
    ``restart`` is the chain that met the structure first; pass a list as
    ``restart_minima`` to collect the best energy of every chain. Every chain
    returns its ``keep_per_chain`` (default: ``keep``) lowest. Temperatures
    are in eV and only steer the search. Nothing proves global optimality.
    """
    from xtalkit.disorder.parallel import Prepared, anneal_chains, child_seed

    if steps is None:
        steps = default_steps(problem)
    if keep < 1 or steps < 1 or restarts < 1:
        raise ValueError("keep, steps and restarts must be at least 1")
    seeds = [child_seed(seed, k) for k in range(restarts)]
    best: dict[bytes, tuple] = {}
    chains = anneal_chains(Prepared(problem, model), keep_per_chain or keep,
                           steps, seeds,
                           t_start, t_end, workers)
    for chain, (energies, states) in enumerate(chains):
        for value, labels in zip(energies, states):
            key = canonical_key(problem, labels)
            if key not in best:
                best[key] = (model.energy(labels), labels,
                             degeneracy_of(problem, labels), chain)
        if restart_minima is not None:
            restart_minima.append(float(energies.min()))
        if progress:
            progress(chain + 1)
    return sorted(best.values(), key=lambda item: item[0])[:keep]
