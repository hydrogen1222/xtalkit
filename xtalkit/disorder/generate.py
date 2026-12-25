"""Orderly generation of one representative per symmetry class.

A representative is the lexicographically smallest member of its class. A
partial assignment is abandoned as soon as some permutation already produces a
smaller prefix, because no completion of it can then be the smallest.
"""

from __future__ import annotations

from collections.abc import Iterator

import numpy as np

from xtalkit.disorder.problem import Problem

_CHUNK = 4096


class LimitExceeded(RuntimeError):
    pass


def enumerate_configurations(
    problem: Problem, limit: int | None = None, node_limit: int = 50_000_000,
) -> Iterator[tuple[np.ndarray, int]]:
    """Yield ``(labels, degeneracy)`` for every inequivalent configuration."""
    n, perms = problem.n, problem.permutations
    s = len(problem.species)
    orbit_of = np.empty(n, int)
    target = np.zeros((len(problem.counts), s), int)
    for k, (slots, counts) in enumerate(zip(problem.orbit_slots, problem.counts)):
        orbit_of[slots] = k
        target[k] = counts
    banned = problem.banned

    # Permutations whose image can be compared once positions 0..d-1 are set:
    # column j is comparable while positions j and perm[j] are both < d.
    ready = np.maximum.accumulate(
        np.maximum(perms, np.arange(n)[None, :]), axis=1)

    stack = [np.zeros((1, 0), np.int8)]
    produced = visited = 0
    while stack:
        prefixes = stack.pop()
        depth = prefixes.shape[1]
        if depth == n:
            for labels in prefixes:
                if problem.coordination and problem.coordination_violations(labels):
                    continue
                produced += 1
                if limit is not None and produced > limit:
                    raise LimitExceeded(f"more than {limit} configurations")
                yield labels.copy(), degeneracy_of(problem, labels)
            continue
        orbit = orbit_of[depth]
        same = orbit_of[:depth] == orbit
        children = []
        for label in range(s):
            if banned[depth, label] or not target[orbit, label]:
                continue
            used = (prefixes[:, same] == label).sum(axis=1)
            keep = used < target[orbit, label]
            if problem.conflict is not None and keep.any():
                clash = problem.conflict[depth, label, np.arange(depth), prefixes]
                keep &= ~clash.any(axis=1)
            if keep.any():
                base = prefixes[keep]
                column = np.full((len(base), 1), label, np.int8)
                children.append(np.hstack([base, column]))
        if not children:
            continue
        block = np.vstack(children)
        block = block[_is_minimal(block, perms, ready)]
        visited += len(block)
        if visited > node_limit:
            raise LimitExceeded(
                f"search visited more than {node_limit} partial configurations")
        # Depth-first over chunks bounds memory and keeps lexicographic order.
        for start in range((len(block) - 1) // _CHUNK * _CHUNK, -1, -_CHUNK):
            stack.append(block[start:start + _CHUNK])


def _is_minimal(block, perms, ready) -> np.ndarray:
    depth = block.shape[1]
    keep = np.ones(len(block), bool)
    for perm, when in zip(perms, ready):
        length = int(np.searchsorted(when, depth))  # comparable leading columns
        if not length:
            continue
        image = block[:, perm[:length]]
        original = block[:, :length]
        differs = image != original
        first = differs.argmax(axis=1)
        rows = np.arange(len(block))
        keep &= ~(differs[rows, first] & (image[rows, first] < original[rows, first]))
    return keep


def canonical_key(problem: Problem, labels: np.ndarray) -> bytes:
    """Identical for two configurations exactly when symmetry relates them."""
    images = labels[problem.permutations].astype(np.uint8)
    return min(row.tobytes() for row in images)


def degeneracy_of(problem: Problem, labels: np.ndarray) -> int:
    images = labels[problem.permutations]
    stabilizer = int((images == labels).all(axis=1).sum())
    return len(problem.permutations) // stabilizer


def has_smaller_period(problem: Problem, labels: np.ndarray) -> bool:
    """True if the configuration also fits a smaller supercell."""
    identity = np.arange(problem.n)
    for perm in problem.translations:
        if not np.array_equal(perm, identity) and np.array_equal(labels[perm], labels):
            return True
    return False
