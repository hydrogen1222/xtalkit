"""Sampling and annealing in fixed-size pieces, on one or several processes.

Each block of samples and each annealing chain has its own seed derived from
``--seed``, so results do not depend on the number of processes.
"""

from __future__ import annotations

import numpy as np

from xtalkit.disorder import kernels
from xtalkit.disorder.generate import canonical_key
from xtalkit.progress import process_pool

BLOCK = 2000  # samples drawn by one independent chain
REJECTIONS = 2000  # consecutive failures before switching to the random walk

_STATE: dict = {}


def child_seed(seed: int, index: int) -> int:
    return int(np.random.SeedSequence([seed, index]).generate_state(1)[0])


class Prepared:
    """What every block or chain needs, computed once."""

    def __init__(self, problem, model=None):
        self.problem, self.model = problem, model
        self.rules = kernels.compile_rules(problem)
        self.base = (np.zeros(problem.n, np.int64) if problem.base is None
                     else problem.base.astype(np.int64))
        for slots, counts in zip(problem.orbit_slots, problem.counts):
            self.base[slots] = np.repeat(np.arange(len(counts)), counts)

    def start(self) -> np.ndarray:
        """An allowed configuration, using the current generator state."""
        found, labels = kernels.find_allowed(self.base, self.rules, 200_000)
        if not found:
            raise ValueError(
                "no configuration satisfying the rules was found; the rules may "
                "be contradictory for this composition and cell")
        return labels

    def draw(self, number: int, seed: int) -> tuple[np.ndarray, str]:
        """Uniform draws (rejecting rule breakers), else a swap random walk."""
        constrained = self.problem.constrained
        kernels.seed_generator(seed)
        out = np.empty((number, self.problem.n), np.int64)
        filled = kernels.uniform_draws(self.base, self.rules, out, constrained,
                                       REJECTIONS)
        if filled == number:
            return out, "rejection" if constrained else "uniform random"
        kernels.walk(self.start(), self.rules, out[filled:], 5)
        return out, "swap random walk"


def _init(prepared):
    _STATE["prepared"] = prepared


def _sample_block(number: int, seed: int, prepared=None):
    prepared = prepared or _STATE["prepared"]
    labels, method = prepared.draw(number, seed)
    energies = None
    model = prepared.model
    if model is not None:
        q = model.values[labels]
        energies = (np.einsum("ij,ij->i", q @ model.aa, q)
                    + q @ model.field + model.constant)
    keys = [canonical_key(prepared.problem, row) for row in labels]
    return labels, energies, keys, method


def sample_blocks(prepared, number: int, seed: int, workers: int):
    """Yield ``(labels, energy, method)`` for distinct configurations.

    Extra blocks replace symmetry duplicates; it gives up once a whole round
    adds nothing.
    """
    if number < 1:
        raise ValueError("number of samples must be at least 1")
    seen: set[bytes] = set()
    found = index = 0
    pool = (process_pool(workers, _init, (prepared,))
            if workers > 1 and number > BLOCK else None)
    try:
        while found < number:
            missing = number - found
            sizes = [min(BLOCK, missing - at) for at in range(0, missing, BLOCK)]
            seeds = [child_seed(seed, index + k) for k in range(len(sizes))]
            index += len(sizes)
            if pool:
                blocks = pool.map(_sample_block, sizes, seeds)
            else:
                blocks = map(_sample_block, sizes, seeds, [prepared] * len(sizes))
            added = 0
            for labels, energies, keys, method in blocks:
                for row, key in enumerate(keys):
                    if found < number and key not in seen:
                        seen.add(key)
                        found += 1
                        added += 1
                        yield (labels[row],
                               None if energies is None else float(energies[row]),
                               method)
            if not added:
                return
    finally:
        if pool:
            pool.shutdown(cancel_futures=True)


def _anneal_one(keep, steps, seed, t_start, t_end, prepared=None):
    prepared = prepared or _STATE["prepared"]
    model = prepared.model
    kernels.seed_generator(seed)
    start = prepared.start()
    return kernels.anneal_chain(
        start, prepared.rules, np.ascontiguousarray(model.aa), model.values,
        model.field, model.constant,
        np.ascontiguousarray(prepared.problem.permutations.astype(np.int64)),
        keep, steps, t_start, t_end)


def anneal_chains(prepared, keep, steps, seeds, t_start, t_end, workers):
    """Yield the result of every chain, in order."""
    args = [[value] * len(seeds) for value in (keep, steps)]
    temps = [[value] * len(seeds) for value in (t_start, t_end)]
    if workers > 1 and len(seeds) > 1:
        with process_pool(min(workers, len(seeds)), _init, (prepared,)) as pool:
            yield from pool.map(_anneal_one, *args, seeds, *temps)
    else:
        yield from map(_anneal_one, *args, seeds, *temps,
                       [prepared] * len(seeds))
