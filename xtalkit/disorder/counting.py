"""Exact number of symmetry-inequivalent configurations (Burnside / Polya).

The number of orbits equals the average, over the group, of the number of
configurations each permutation leaves unchanged. A configuration is unchanged
when every permutation cycle carries one species.
"""

from __future__ import annotations

from collections import Counter

from xtalkit.disorder.problem import Problem


def _fixed_labelings(lengths: tuple, counts: tuple) -> int:
    """Ways to give each cycle one species so that species totals are ``counts``."""
    states = {counts: 1}
    for length in lengths:
        following: dict[tuple, int] = {}
        for remaining, ways in states.items():
            for i, left in enumerate(remaining):
                if left >= length:
                    new = remaining[:i] + (left - length,) + remaining[i + 1:]
                    following[new] = following.get(new, 0) + ways
        states = following
        if not states:
            return 0
    return states.get((0,) * len(counts), 0)


def _cycle_lengths(perm: list, slots) -> tuple:
    seen = set()
    lengths = []
    for start in slots:
        if start in seen:
            continue
        current, length = start, 0
        while current not in seen:
            seen.add(current)
            current = perm[current]
            length += 1
        lengths.append(length)
    return tuple(sorted(lengths, reverse=True))


def count_inequivalent(problem: Problem) -> int:
    """Exact orbit count. Distance and coordination rules are not representable here."""
    if problem.constrained:
        raise ValueError("Burnside counting cannot include distance or coordination rules; "
                         "enumerate with a --limit instead")
    types: Counter = Counter()
    slots = [s.tolist() for s in problem.orbit_slots]
    for perm in problem.permutations.tolist():
        types[tuple(_cycle_lengths(perm, s) for s in slots)] += 1
    counts = [tuple(int(v) for v in c if v) for c in problem.counts]
    cache: dict = {}
    total = 0
    for cycle_type, multiplicity in types.items():
        fixed = 1
        for lengths, orbit_counts in zip(cycle_type, counts):
            key = (lengths, orbit_counts)
            if key not in cache:
                cache[key] = _fixed_labelings(lengths, orbit_counts)
            fixed *= cache[key]
            if not fixed:
                break
        total += fixed * multiplicity
    quotient, remainder = divmod(total, len(problem.permutations))
    if remainder:
        raise RuntimeError("Burnside sum is not divisible by the group order; "
                           "the permutations do not form a group")
    return quotient
