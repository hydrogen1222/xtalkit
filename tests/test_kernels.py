"""The compiled kernels against the plain NumPy rule checks."""

import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("numba")
pytest.importorskip("spglib")
pytest.importorskip("pymatgen")

from xtalkit.disorder import kernels
from xtalkit.disorder.model import load_parent
from xtalkit.disorder.parallel import Prepared
from xtalkit.disorder.problem import (build_problem, parse_coordination,
                                      parse_min_distances)
from xtalkit.disorder.supercell import build_supercell, matrix_from_input

from tests.test_disorder import write_cif

RULES = [
    ([], []),
    (["Li-Li:2.5"], []),
    ([], ["P-S+O:2.1:1-3"]),
    (["Li-Li:2.5", "O-O:3.0"], ["P-S+O:2.1:2-3", "B-O:2.1:0-2"]),
]


@pytest.fixture
def cell(tmp_path):
    cif = write_cif(tmp_path / "m.cif", (4,) * 3 + (90,) * 3, 221, [
        ("P1", "P", 0, 0, 0, 0.5), ("B1", "B", 0, 0, 0, 0.5),
        ("S1", "S", 0.5, 0, 0, 0.5), ("O1", "O", 0.5, 0, 0, 0.25),
        ("Li1", "Li", 0.25, 0.25, 0.25, 0.5)])
    parent = load_parent(cif)
    return build_supercell(parent, matrix_from_input(parent, np.diag((2, 2, 2))))


@pytest.mark.parametrize("distances,coordination", RULES)
def test_rules_match_the_reference(cell, distances, coordination):
    problem = build_problem(cell, parse_min_distances(distances),
                            parse_coordination(coordination), True)
    prepared = Prepared(problem)
    kernels.seed_generator(1)
    for _ in range(100):
        labels = kernels.shuffle_orbits(prepared.base, prepared.rules)
        assert (kernels.violations(labels, prepared.rules) == 0) == (
            problem.n_violations(labels) == 0)


@pytest.mark.parametrize("distances,coordination", RULES)
def test_incremental_swap_matches_a_full_check(cell, distances, coordination):
    problem = build_problem(cell, parse_min_distances(distances),
                            parse_coordination(coordination), True)
    prepared = Prepared(problem)
    kernels.seed_generator(2)
    labels = prepared.start()
    count = kernels.centre_counts(labels, prepared.rules)
    accepted = 0
    for _ in range(2000):
        i, j = kernels.propose(labels, prepared.rules)
        trial = labels.copy()
        trial[i], trial[j] = labels[j], labels[i]
        expected = problem.is_allowed(trial)
        before = labels.copy()
        assert kernels.try_swap(labels, prepared.rules, count, i, j) == expected
        assert np.array_equal(labels, trial if expected else before)
        assert np.array_equal(count, kernels.centre_counts(labels, prepared.rules))
        accepted += expected
    assert accepted


def test_walk_visits_allowed_states_uniformly(cell):
    """By symmetry every position of an orbit hosts each species equally often."""
    problem = build_problem(cell, None,
                            parse_coordination(["P-S+O:2.1:3-6"]), True)
    prepared = Prepared(problem)
    kernels.seed_generator(3)
    out = np.empty((4000, problem.n), np.int64)
    kernels.walk(prepared.start(), prepared.rules, out, 5)
    assert all(problem.is_allowed(row) for row in out[::40])
    # every position of an orbit should host each species equally often
    for slots, counts in zip(problem.orbit_slots, problem.counts):
        for label, number in enumerate(counts):
            share = (out[:, slots] == label).mean(axis=0)
            assert np.abs(share - number / len(slots)).max() < 0.05
