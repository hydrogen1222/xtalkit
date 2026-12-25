"""Sampling and annealing spread over several processes."""

from __future__ import annotations

import concurrent.futures as cf
import multiprocessing as mp

import numpy as np

from xtalkit.disorder.generate import canonical_key
from xtalkit.disorder.sampling import sample_configurations
from xtalkit.progress import process_pool

BATCH = 20  # small for steady progress; fixed, so results do not depend on workers

_STATE: dict = {}


def _init(problem, model=None, counter=None):
    _STATE.update(problem=problem, model=model, counter=counter)


def _child_seed(seed: int, index: int) -> int:
    return int(np.random.SeedSequence([seed, index]).generate_state(1)[0])


def _sample_batch(number: int, seed: int):
    problem = _STATE["problem"]
    result = sample_configurations(problem, number, seed)
    return ([(labels, degeneracy, canonical_key(problem, labels))
             for labels, degeneracy in result.configurations], result.method)


def sample_parallel(problem, number: int, seed: int, workers: int):
    """Yield ``(labels, degeneracy, method)``, distinct up to symmetry.

    Draws are made in batches of ``BATCH``, each with its own seed derived
    from ``seed``, and merged in batch order. Extra batches replace duplicates
    between batches; it gives up once a whole round adds nothing.
    """
    if number < 1:
        raise ValueError("number of samples must be at least 1")
    seen: set[bytes] = set()
    found = index = 0
    with process_pool(workers, _init, (problem,)) as pool:
        while found < number:
            missing = number - found
            sizes = [min(BATCH, missing - start)
                     for start in range(0, missing, BATCH)]
            futures = [pool.submit(_sample_batch, size,
                                   _child_seed(seed, index + k))
                       for k, size in enumerate(sizes)]
            index += len(sizes)
            added = 0
            for future in futures:
                batch, method = future.result()
                for labels, degeneracy, key in batch:
                    if found < number and key not in seen:
                        seen.add(key)
                        found += 1
                        added += 1
                        yield labels, degeneracy, method
            if not added:
                return


def _anneal_group(keep, steps, restarts, seed):
    from xtalkit.disorder.energy import anneal

    counter = _STATE["counter"]
    last = [0]

    def report(step):
        with counter.get_lock():
            counter.value += step - last[0]
        last[0] = step

    minima: list[float] = []
    found = anneal(_STATE["problem"], _STATE["model"], keep=keep, steps=steps,
                   restarts=restarts, seed=seed, restart_minima=minima,
                   progress=report)
    return found, minima


def anneal_parallel(problem, model, keep, steps, restarts, seed, workers,
                    progress=None, restart_minima: list | None = None):
    """Share ``restarts`` annealing chains among ``workers`` processes.

    Each group of chains has its own derived seed, so results repeat for the
    same seed *and* the same number of processes.
    """
    groups = [len(g) for g in np.array_split(np.arange(restarts), workers)
              if len(g)]
    counter = mp.get_context("spawn").Value("q", 0)
    with process_pool(len(groups), _init, (problem, model, counter)) as pool:
        futures = [pool.submit(_anneal_group, keep, steps, size,
                               _child_seed(seed, k))
                   for k, size in enumerate(groups)]
        pending = set(futures)
        while pending:
            done, pending = cf.wait(pending, timeout=0.5,
                                    return_when=cf.FIRST_EXCEPTION)
            for future in done:
                future.result()
            if progress:
                progress(counter.value // len(groups))
    best: dict[bytes, tuple] = {}
    offset = 0
    for size, future in zip(groups, futures):
        found, minima = future.result()
        for energy, labels, degeneracy, restart in found:
            key = canonical_key(problem, labels)
            if key not in best or energy < best[key][0]:
                best[key] = (energy, labels, degeneracy, restart + offset)
        if restart_minima is not None:
            restart_minima.extend(minima)
        offset += size
    return sorted(best.values(), key=lambda item: item[0])[:keep]
