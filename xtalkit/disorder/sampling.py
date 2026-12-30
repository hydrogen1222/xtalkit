"""Random configurations and Monte Carlo search, for spaces too big to list."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from xtalkit.disorder.generate import canonical_key, degeneracy_of
from xtalkit.disorder.problem import Problem


def random_labels(problem: Problem, rng) -> np.ndarray:
    """Uniform random labelled configuration with the right composition."""
    labels = (np.zeros(problem.n, np.int8) if problem.base is None
              else problem.base.copy())
    for slots, counts in zip(problem.orbit_slots, problem.counts):
        pool = np.repeat(np.arange(len(counts)), counts)
        labels[slots] = rng.permutation(pool)
    return labels


def movable_orbits(problem: Problem) -> list[np.ndarray]:
    return [s for s, c in zip(problem.orbit_slots, problem.counts)
            if np.count_nonzero(c) > 1]


def random_swap(problem: Problem, labels: np.ndarray, rng) -> tuple[int, int]:
    """Two positions of one orbit holding different species."""
    movable = movable_orbits(problem)
    if not movable:
        raise ValueError("only one arrangement exists")
    weights = np.array([len(s) for s in movable], float)
    slots = movable[rng.choice(len(movable), p=weights / weights.sum())]
    i = int(rng.choice(slots))
    j = int(rng.choice(slots[labels[slots] != labels[i]]))
    return i, j


def _swapped(labels, i, j):
    new = labels.copy()
    new[i], new[j] = labels[j], labels[i]
    return new


def find_allowed(problem: Problem, rng, max_steps: int = 200_000) -> np.ndarray:
    """A configuration obeying all rules, by swapping away violations."""
    steps = 0
    while steps < max_steps:
        labels = random_labels(problem, rng)
        score = problem.n_violations(labels)
        stale = 0
        while score and movable_orbits(problem) and stale < 50 * problem.n and steps < max_steps:
            i, j = random_swap(problem, labels, rng)
            new = _swapped(labels, i, j)
            new_score = problem.n_violations(new)
            steps += 1
            stale = 0 if new_score < score else stale + 1
            if new_score <= score:
                labels, score = new, new_score
        if not score:
            return labels
    raise ValueError(
        "no configuration satisfying the rules was found; the rules may be "
        "contradictory for this composition and cell")


@dataclass
class SampleResult:
    configurations: list[tuple[np.ndarray, int]]  # (labels, degeneracy)
    draws: int
    method: str


def sample_configurations(problem: Problem, number: int, seed: int = 0,
                          max_rejections: int = 2000,
                          progress=None) -> SampleResult:
    """Draw up to ``number`` symmetry-inequivalent configurations.

    Without rules every labelled configuration is equally likely, so a class
    appears in proportion to its degeneracy (the infinite-temperature weight).
    With rules, plain rejection is used while it succeeds; if valid draws are
    too rare a swap random walk over valid configurations takes over, which is
    uniform only over the region the walk can reach.
    """
    if number < 1:
        raise ValueError("number of samples must be at least 1")
    rng = np.random.default_rng(seed)
    seen: set[bytes] = set()
    out: list[tuple[np.ndarray, int]] = []
    method = "uniform random" if not problem.constrained else "rejection"
    walker = None
    draws = rejected = repeats = 0
    while len(out) < number and repeats < 20 * number + 200:
        if walker is None:
            labels = random_labels(problem, rng)
            draws += 1
            if not problem.is_allowed(labels):
                rejected += 1
                if rejected >= max_rejections:
                    walker = find_allowed(problem, rng)
                    method = "swap random walk"
                continue
            rejected = 0
        elif movable_orbits(problem):
            accepted = 0
            for _ in range(200 * problem.n):
                i, j = random_swap(problem, walker, rng)
                new = _swapped(walker, i, j)
                draws += 1
                if problem.is_allowed(new):
                    walker = new
                    accepted += 1
                    if accepted >= problem.n:
                        break
            labels = walker
        else:
            labels = walker
        key = canonical_key(problem, labels)
        if key in seen:
            repeats += 1
            continue
        repeats = 0
        seen.add(key)
        out.append((labels.copy(), degeneracy_of(problem, labels)))
        if progress:
            progress(len(out))
    return SampleResult(out, draws, method)
