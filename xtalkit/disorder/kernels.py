"""Compiled inner loops: rule checks, the swap random walk and annealing.

The moves and acceptance tests are the textbook ones; only the bookkeeping is
incremental. A swap changes two positions, so only rules touching those two
are re-checked instead of the whole cell.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

try:
    from numba import njit
except ImportError as exc:  # pragma: no cover
    raise RuntimeError("numba is required: uv sync --extra enumerate") from exc


class Rules(NamedTuple):
    """All rules and movable positions of a problem as flat arrays."""

    species: int
    banned: np.ndarray      # (n, s) bool
    pair_start: np.ndarray  # CSR over i * s + a
    pair_other: np.ndarray  # entries k * s + b that clash with it
    lig: np.ndarray         # (rules, s) bool: species counted by a rule
    c_rule: np.ndarray      # per centre: rule
    c_low: np.ndarray
    c_high: np.ndarray
    c_fixed: np.ndarray     # neighbours contributed by ordered atoms
    c_label: np.ndarray     # central species, -1 if the centre is ordered
    c_pos: np.ndarray       # its variable position, -1 if ordered
    adj_start: np.ndarray   # CSR over positions: centres that see it
    adj_centre: np.ndarray
    adj_weight: np.ndarray
    self_start: np.ndarray  # CSR over positions: centres sitting on it
    self_centre: np.ndarray
    slot_start: np.ndarray  # CSR over movable orbits
    slots: np.ndarray
    orbit_of: np.ndarray    # orbit drawn for each of len(slots) equal tickets


def _csr(lists):
    start = np.zeros(len(lists) + 1, np.int64)
    start[1:] = np.cumsum([len(x) for x in lists])
    flat = np.array([v for x in lists for v in x], np.int64)
    return start, flat


def compile_rules(problem) -> Rules:
    n, s = problem.n, len(problem.species)
    pairs: list[list[int]] = [[] for _ in range(n * s)]
    if problem.conflict is not None:
        for i, a, k, b in zip(*np.nonzero(problem.conflict)):
            pairs[i * s + a].append(k * s + b)
    lig = np.zeros((len(problem.coordination), s), np.bool_)
    centre: list[tuple] = []
    adj: list[list[tuple[int, int]]] = [[] for _ in range(n)]
    on: list[list[int]] = [[] for _ in range(n)]
    # species each variable position can ever hold
    can = np.zeros((n, s), bool)
    for slots, counts in zip(problem.orbit_slots, problem.counts):
        can[slots] = counts > 0
    if problem.base is not None:
        fixed_here = np.ones(n, bool)
        for slots in problem.orbit_slots:
            fixed_here[slots] = False
        can[fixed_here, problem.base[fixed_here]] = True
    for r, rule in enumerate(problem.coordination):
        lig[r, rule.neighbour] = True
        ligand_site = can[:, rule.neighbour].any(axis=1)
        for row in range(len(rule.neighbours)):
            if rule.center >= 0 and not can[rule.centers[row], rule.center]:
                continue  # this position never holds the central species
            number = len(centre)
            position = int(rule.centers[row]) if rule.center >= 0 else -1
            centre.append((r, rule.low, rule.high, int(rule.fixed[row]),
                           rule.center, position))
            if position >= 0:
                on[position].append(number)
            for i in np.flatnonzero((rule.neighbours[row] > 0) & ligand_site):
                adj[i].append((number, int(rule.neighbours[row, i])))
    table = np.array(centre, np.int64).reshape(-1, 6)
    movable = [slots for slots, counts in zip(problem.orbit_slots, problem.counts)
               if np.count_nonzero(counts) > 1]
    slot_start, slots = _csr([list(x) for x in movable])
    pair_start, pair_other = _csr(pairs)
    adj_start, adj_centre = _csr([[c for c, _ in x] for x in adj])
    _, adj_weight = _csr([[w for _, w in x] for x in adj])
    self_start, self_centre = _csr(on)
    return Rules(
        s, np.ascontiguousarray(problem.banned), pair_start, pair_other, lig,
        *(table[:, k].copy() for k in range(6)),
        adj_start, adj_centre, adj_weight, self_start, self_centre,
        slot_start, slots,
        np.repeat(np.arange(len(movable)), [len(x) for x in movable]))


@njit(cache=True)
def seed_generator(seed):
    np.random.seed(seed)


@njit(cache=True)
def centre_counts(labels, rules):
    count = rules.c_fixed.copy()
    for i in range(len(labels)):
        a = labels[i]
        for t in range(rules.adj_start[i], rules.adj_start[i + 1]):
            c = rules.adj_centre[t]
            if rules.lig[rules.c_rule[c], a]:
                count[c] += rules.adj_weight[t]
    return count


@njit(cache=True)
def violations(labels, rules):
    s = rules.species
    clashes = 0
    banned = 0
    for i in range(len(labels)):
        a = labels[i]
        if rules.banned[i, a]:
            banned += 1
        key = i * s + a
        for t in range(rules.pair_start[key], rules.pair_start[key + 1]):
            k, b = divmod(rules.pair_other[t], s)
            if labels[k] == b:
                clashes += 1
    total = banned + clashes // 2
    count = centre_counts(labels, rules)
    for c in range(len(count)):
        if rules.c_label[c] >= 0 and labels[rules.c_pos[c]] != rules.c_label[c]:
            continue
        total += max(rules.c_low[c] - count[c], 0)
        total += max(count[c] - rules.c_high[c], 0)
    return total


@njit(cache=True, inline="always")
def _shift(rules, count, i, old, new):
    if old == new:
        return
    for t in range(rules.adj_start[i], rules.adj_start[i + 1]):
        c = rules.adj_centre[t]
        r = rules.c_rule[c]
        count[c] += rules.adj_weight[t] * (int(rules.lig[r, new]) - int(rules.lig[r, old]))


@njit(cache=True, inline="always")
def _centre_ok(labels, rules, count, c):
    if rules.c_label[c] >= 0 and labels[rules.c_pos[c]] != rules.c_label[c]:
        return True
    return rules.c_low[c] <= count[c] <= rules.c_high[c]


@njit(cache=True, inline="always")
def try_swap(labels, rules, count, i, j):
    """Exchange ``i`` and ``j`` if the result obeys all rules.

    The configuration must obey them beforehand.
    """
    s = rules.species
    a, b = labels[i], labels[j]
    if rules.banned[i, b] or rules.banned[j, a]:
        return False
    labels[i], labels[j] = b, a
    for key in (i * s + b, j * s + a):
        for t in range(rules.pair_start[key], rules.pair_start[key + 1]):
            k, other = divmod(rules.pair_other[t], s)
            if labels[k] == other:
                labels[i], labels[j] = a, b
                return False
    if len(count) == 0:
        return True
    _shift(rules, count, i, a, b)
    _shift(rules, count, j, b, a)
    ok = True
    for site in (i, j):
        for t in range(rules.adj_start[site], rules.adj_start[site + 1]):
            ok = ok and _centre_ok(labels, rules, count, rules.adj_centre[t])
        for t in range(rules.self_start[site], rules.self_start[site + 1]):
            ok = ok and _centre_ok(labels, rules, count, rules.self_centre[t])
    if not ok:
        _shift(rules, count, i, b, a)
        _shift(rules, count, j, a, b)
        labels[i], labels[j] = a, b
    return ok


@njit(cache=True, inline="always")
def propose(labels, rules):
    """Two positions of one orbit holding different species."""
    orbit = rules.orbit_of[np.random.randint(len(rules.orbit_of))]
    first, last = rules.slot_start[orbit], rules.slot_start[orbit + 1]
    i = rules.slots[np.random.randint(first, last)]
    while True:
        j = rules.slots[np.random.randint(first, last)]
        if labels[j] != labels[i]:
            return i, j


@njit(cache=True)
def shuffle_orbits(base, rules):
    """A uniform random arrangement of the right composition."""
    labels = base.copy()
    for orbit in range(len(rules.slot_start) - 1):
        first, last = rules.slot_start[orbit], rules.slot_start[orbit + 1]
        for t in range(last - 1, first, -1):
            u = np.random.randint(first, t + 1)
            i, j = rules.slots[t], rules.slots[u]
            labels[i], labels[j] = labels[j], labels[i]
    return labels


@njit(cache=True)
def find_allowed(base, rules, max_steps):
    """Swap away violations; returns ``(found, labels)``."""
    steps = 0
    n = len(base)
    while steps < max_steps:
        labels = shuffle_orbits(base, rules)
        score = violations(labels, rules)
        stale = 0
        while score and len(rules.slots) and stale < 50 * n and steps < max_steps:
            i, j = propose(labels, rules)
            labels[i], labels[j] = labels[j], labels[i]
            new = violations(labels, rules)
            steps += 1
            stale = 0 if new < score else stale + 1
            if new <= score:
                score = new
            else:
                labels[i], labels[j] = labels[j], labels[i]
        if not score:
            return True, labels
    return False, base.copy()


@njit(cache=True)
def walk(labels, rules, out, burn_in):
    """Fill ``out`` with states of a swap random walk over allowed states.

    Consecutive rows are separated by as many accepted swaps as there are
    disordered positions.
    """
    n = len(labels)
    count = centre_counts(labels, rules)
    for row in range(-burn_in, len(out)):
        accepted = 0
        if len(rules.slots):
            for _ in range(200 * n):
                i, j = propose(labels, rules)
                if try_swap(labels, rules, count, i, j):
                    accepted += 1
                    if accepted >= n:
                        break
        if row >= 0:
            out[row] = labels


@njit(cache=True)
def uniform_draws(base, rules, out, constrained, max_rejections):
    """Rejection sampling; returns how many rows were filled before giving up."""
    filled = 0
    rejected = 0
    while filled < len(out):
        labels = shuffle_orbits(base, rules)
        if constrained and violations(labels, rules):
            rejected += 1
            if rejected >= max_rejections:
                break
            continue
        rejected = 0
        out[filled] = labels
        filled += 1
    return filled


@njit(cache=True)
def _related(x, y, permutations):
    """True if some symmetry operation maps ``y`` onto ``x``."""
    for g in range(len(permutations)):
        for i in range(len(x)):
            if x[i] != y[permutations[g, i]]:
                break
        else:
            return True
    return False


@njit(cache=True)
def anneal_chain(labels, rules, aa, values, field, constant, permutations,
                 keep, steps, t_start, t_end):
    """One simulated-annealing chain over swaps, started from an allowed state.

    Returns the energies and states of the ``keep`` lowest configurations met
    that are not related by symmetry, and how many were found.
    """
    n = len(labels)
    best_e = np.full(keep, np.inf)
    best = np.zeros((keep, n), labels.dtype)
    found = 0
    worst = 0
    count = centre_counts(labels, rules)
    q = values[labels]
    potential = 2 * (aa @ q) + field
    energy = q @ (aa @ q) + field @ q + constant
    cooling = (t_end / t_start) ** (1 / max(steps - 1, 1))
    temperature = t_start
    moved = True
    for step in range(steps + 1):
        if moved and (found < keep or energy < best_e[worst] - 1e-9):
            known = False
            for k in range(found):
                if abs(best_e[k] - energy) < 1e-6 and _related(labels, best[k], permutations):
                    known = True
                    break
            if not known:
                slot = found if found < keep else worst
                found = min(found + 1, keep)
                best_e[slot] = energy
                best[slot] = labels
                worst = np.argmax(best_e[:found])
        moved = False
        if step == steps or len(rules.slots) == 0:
            break
        temperature *= cooling
        i, j = propose(labels, rules)
        change = values[labels[j]] - values[labels[i]]
        delta = (change * (potential[i] - potential[j])
                 + change * change * (aa[i, i] + aa[j, j] - 2 * aa[i, j]))
        if delta > 0 and np.random.random() >= np.exp(-delta / temperature):
            continue
        if not try_swap(labels, rules, count, i, j):
            continue
        moved = True
        energy += delta
        if change != 0:
            for k in range(n):
                potential[k] += 2 * change * (aa[i, k] - aa[j, k])
        if step % 100_000 == 99_999:  # stop round-off from accumulating
            q = values[labels]
            potential = 2 * (aa @ q) + field
            energy = q @ (aa @ q) + field @ q + constant
    return best_e[:found], best[:found]
