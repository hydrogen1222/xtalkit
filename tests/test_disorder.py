"""`xtalkit order`: every algorithm is checked against an independent method."""

import csv
import itertools
import json

import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("spglib")
pytest.importorskip("pymatgen")

from xtalkit.cli import main
from xtalkit.disorder.counting import count_inequivalent
from xtalkit.disorder.energy import EwaldModel, anneal, ewald_matrix
from xtalkit.disorder.generate import (
    LimitExceeded,
    canonical_key,
    enumerate_configurations,
    has_smaller_period,
)
from xtalkit.disorder.model import load_parent
from xtalkit.disorder.problem import (
    build_problem,
    integer_counts,
    parse_coordination,
    parse_min_distances,
)
from xtalkit.disorder.sampling import (
    random_labels,
    random_swap,
    sample_configurations,
)
from xtalkit.disorder.supercell import (
    build_supercell,
    inequivalent_shapes,
    matrix_from_input,
)


def write_cif(path, cell, spacegroup, rows):
    keys = ("length_a", "length_b", "length_c",
            "angle_alpha", "angle_beta", "angle_gamma")
    text = "data_t\n" + "".join(f"_cell_{k} {v}\n" for k, v in zip(keys, cell))
    text += f"_symmetry_Int_Tables_number {spacegroup}\nloop_\n"
    text += "".join(f"_atom_site_{k}\n" for k in
                    ("label", "type_symbol", "fract_x", "fract_y", "fract_z",
                     "occupancy"))
    text += "".join(" ".join(map(str, row)) + "\n" for row in rows)
    path.write_text(text)
    return str(path)


@pytest.fixture
def bi2o3(tmp_path):
    """Fluorite-type Bi2O3 with 3/4 oxygen occupancy."""
    return write_cif(tmp_path / "bi2o3.cif", (5.66,) * 3 + (90,) * 3, 225, [
        ("Bi1", "Bi", 0, 0, 0, 1), ("O1", "O", 0.25, 0.25, 0.25, 0.75)])


@pytest.fixture
def toy(tmp_path):
    return write_cif(tmp_path / "toy.cif", (3,) * 3 + (90,) * 3, 221, [
        ("P1", "P", 0, 0, 0, 0.75), ("B1", "B", 0, 0, 0, 0.25),
        ("S1", "S", 0.5, 0.5, 0.5, 0.75), ("O1", "O", 0.5, 0.5, 0.5, 0.25)])


@pytest.fixture
def argyrodite(tmp_path):
    """Li6PS5Cl with 50 % Cl/S disorder, F-43m conventional cell."""
    return write_cif(tmp_path / "lpsc.cif", (9.859,) * 3 + (90,) * 3, 216, [
        ("Li1", "Li", 0.3192, 0.0044, 0.6808, 0.5),
        ("P1", "P", 0.5, 0.5, 0.5, 1), ("S1", "S", 0.377, 0.377, 0.377, 1),
        ("Cl1", "Cl", 0, 0, 0, 0.5), ("S2", "S", 0, 0, 0, 0.5),
        ("Cl2", "Cl", 0.75, 0.75, 0.75, 0.5), ("S3", "S", 0.75, 0.75, 0.75, 0.5)])


def every_labeling(problem):
    """All labelled configurations by brute force."""
    per_orbit = [
        set(itertools.permutations(
            np.repeat(np.arange(len(c)), c).tolist()))
        for c in problem.counts
    ]
    for combination in itertools.product(*per_orbit):
        labels = np.zeros(problem.n, np.int8)
        for slots, values in zip(problem.orbit_slots, combination):
            labels[slots] = values
        yield labels


def neighbour_count(problem, labels, center, radius, other):
    """Independent neighbour count over an explicit block of periodic images."""
    cell = problem.cell
    chosen = dict(zip(problem.active.tolist(), labels.tolist()))
    names = [problem.species[chosen[i]] if i in chosen
             else next(iter(cell.parent.orbits[cell.orbit[i]]["species"]))
             for i in range(cell.n_positions)]
    wanted = other.split("+")
    shifts = np.array(list(itertools.product(range(-3, 4), repeat=3)))
    out = []
    for i in range(cell.n_positions):
        if names[i] != center:
            continue
        number = 0
        for j in range(cell.n_positions):
            if names[j] in wanted:
                d = np.linalg.norm(
                    (cell.frac[j] + shifts - cell.frac[i]) @ cell.lattice, axis=1)
                number += int(((d < radius) & (d > 1e-4)).sum())
        out.append(number)
    return out


def test_shape_counts_of_fcc_lattice(bi2o3):
    parent = load_parent(bi2o3)
    # OEIS A045790: symmetry-inequivalent sublattices of the fcc lattice.
    assert [len(inequivalent_shapes(parent, n)) for n in range(1, 9)] == [
        1, 2, 3, 7, 5, 10, 7, 20]


def test_primitive_structures_match_enumlib_and_shry(bi2o3):
    """enum.x gives 2 and 26 structures of size 2 and 4 for this input."""
    parent = load_parent(bi2o3)
    found = {}
    for volume in (2, 4):
        found[volume] = 0
        for h in inequivalent_shapes(parent, volume):
            problem = build_problem(build_supercell(parent, h))
            found[volume] += sum(
                not has_smaller_period(problem, labels)
                for labels, _ in enumerate_configurations(problem))
    assert found == {2: 2, 4: 26}
    # SHRY gives 3 for the conventional cell.
    conventional = build_problem(build_supercell(
        parent, matrix_from_input(parent, np.eye(3))))
    assert count_inequivalent(conventional) == 3


@pytest.mark.parametrize("distances,coordination", [
    ([], []),
    (["B-B:3.5"], []),
    ([], ["B-O:2.7:1-3"]),
    (["B-B:3.5"], ["O-B:2.7:1"]),
    (["O-O:4.3"], []),
])
def test_generation_matches_brute_force(toy, distances, coordination):
    parent = load_parent(toy)
    md = parse_min_distances(distances)
    co = parse_coordination(coordination)
    for h in inequivalent_shapes(parent, 4):
        problem = build_problem(build_supercell(parent, h), md, co)

        def obeys(labels, problem=problem):
            return (
                all(not any(neighbour_count(problem, labels, a, r, b))
                    for a, b, r in md)
                and all(lo <= n <= hi for a, b, r, lo, hi in co
                        for n in neighbour_count(problem, labels, a, r, b)))

        allowed = [x for x in every_labeling(problem) if obeys(x)]
        got = list(enumerate_configurations(problem))
        assert {canonical_key(problem, x) for x, _ in got} == {
            canonical_key(problem, x) for x in allowed}
        assert len(got) == len({canonical_key(problem, x) for x, _ in got})
        assert sum(d for _, d in got) == len(allowed)
        if not problem.constrained:
            assert count_inequivalent(problem) == len(got)


@pytest.mark.parametrize("rule", [
    "P-S+O:2.7:11-13", "P-S:2.7:10-11", "S-P:2.7:1-6", "B-O+S:2.7:12"])
def test_coordination_counts_ordered_and_disordered_neighbours(tmp_path, rule):
    """S sits on an ordered site and on a site shared with O and vacancies."""
    parent = load_parent(write_cif(
        tmp_path / "mixed.cif", (3,) * 3 + (90,) * 3, 221, [
            ("P1", "P", 0, 0, 0, 0.75), ("B1", "B", 0, 0, 0, 0.25),
            ("S1", "S", 0.5, 0.5, 0.5, 0.5), ("O1", "O", 0.5, 0.5, 0.5, 0.25),
            ("S2", "S", 0.5, 0, 0, 1)]))
    (a, b, r, lo, hi), = rules = parse_coordination([rule])
    kept = total = 0
    for h in inequivalent_shapes(parent, 4):
        problem = build_problem(build_supercell(parent, h), None, rules)
        for labels in every_labeling(problem):
            expected = all(lo <= n <= hi
                           for n in neighbour_count(problem, labels, a, r, b))
            assert problem.is_allowed(labels) == expected
            kept, total = kept + expected, total + 1
    assert 0 < kept < total


def test_argyrodite_count_equals_shry(argyrodite):
    parent = load_parent(argyrodite)
    assert [o["size"] for o in parent.orbits] == [12, 1, 4, 1, 1]
    problem = build_problem(build_supercell(
        parent, matrix_from_input(parent, np.eye(3))))
    assert count_inequivalent(problem) == 12_092_857_186_280  # SHRY 1.1.8
    with pytest.raises(LimitExceeded):
        list(enumerate_configurations(problem, limit=5))


def test_nacl_madelung_constant(tmp_path):
    cif = write_cif(tmp_path / "nacl.cif", (5.64,) * 3 + (90,) * 3, 225, [
        ("Na1", "Na", 0, 0, 0, 0.5), ("K1", "K", 0, 0, 0, 0.5),
        ("Cl1", "Cl", 0.5, 0.5, 0.5, 1)])
    parent = load_parent(cif)
    problem = build_problem(build_supercell(
        parent, matrix_from_input(parent, np.eye(3))))
    model = EwaldModel(problem, {"Na": 1, "K": 1, "Cl": -1})
    energy = model.energy(next(enumerate_configurations(problem))[0])
    pairs = 4
    madelung = -energy / pairs * (5.64 / 2) / 14.399645
    assert madelung == pytest.approx(1.747565, abs=1e-4)


def test_annealing_reaches_the_exhaustive_minimum(bi2o3):
    parent = load_parent(bi2o3)
    problem = build_problem(build_supercell(
        parent, matrix_from_input(parent, np.diag([2, 1, 1]))))
    model = EwaldModel(problem, {"Bi": 3, "O": -2})
    exhaustive = min(model.energy(x)
                     for x, _ in enumerate_configurations(problem))
    minima = []
    found = anneal(problem, model, keep=3, steps=3000, restarts=4,
                   restart_minima=minima)
    assert found[0][0] == pytest.approx(exhaustive)
    assert len(minima) == 4 and min(minima) == pytest.approx(exhaustive)


def test_annealing_keeps_rules_and_exact_energies(argyrodite):
    parent = load_parent(argyrodite)
    problem = build_problem(
        build_supercell(parent, matrix_from_input(parent, np.eye(3))),
        parse_min_distances(["Li-Li:2.2"]),
        parse_coordination(["S-Li:3.0:0-24"]))
    model = EwaldModel(problem, {"Li": 1, "P": 5, "S": -2, "Cl": -1})
    found = anneal(problem, model, keep=4, steps=1500, restarts=4)
    assert len({canonical_key(problem, x) for _, x, _, _ in found}) == 4
    for energy, labels, _, _ in found:
        assert problem.is_allowed(labels)
        assert energy == pytest.approx(model.energy(labels), abs=1e-8)


def test_sampling_obeys_rules_and_is_reproducible(argyrodite):
    parent = load_parent(argyrodite)
    problem = build_problem(
        build_supercell(parent, matrix_from_input(parent, np.eye(3))),
        parse_min_distances(["Li-Li:2.2"]))
    first = sample_configurations(problem, 4, seed=3)
    again = sample_configurations(problem, 4, seed=3)
    assert len(first.configurations) == 4
    assert all(problem.is_allowed(x) for x, _ in first.configurations)
    assert all(np.array_equal(a[0], b[0]) for a, b in
               zip(first.configurations, again.configurations))


def test_non_neutral_cell_is_refused(bi2o3):
    parent = load_parent(bi2o3)
    problem = build_problem(build_supercell(
        parent, matrix_from_input(parent, np.eye(3))))
    with pytest.raises(ValueError, match="charge neutral"):
        EwaldModel(problem, {"Bi": 4, "O": -2})


def test_incommensurate_cell_needs_explicit_rounding(bi2o3):
    parent = load_parent(bi2o3)
    with pytest.raises(ValueError, match="whole atoms"):
        integer_counts(parent, 1)
    counts, changes = integer_counts(parent, 1, allow_rounding=True)
    assert sum(counts[0].values()) == 2 and changes


@pytest.mark.parametrize("cell,spacegroup,rows,primitive_positions", [
    # rounded special position, rhombohedral in hexagonal axes, C-centred
    ((4, 4, 6, 90, 90, 120), 194,
     [("Zn1", "Zn", 0, 0, 0, 1), ("Li1", "Li", 0.3333, 0.6667, 0.25, 0.5)], 4),
    ((3, 3, 14, 90, 90, 120), 166,
     [("Li1", "Li", 0, 0, 0.5, 0.5), ("O1", "O", 0, 0, 0.25, 1)], 3),
    ((5, 8.7, 5, 90, 109, 90), 12,
     [("Li1", "Li", 0, 0.5, 0.5, 0.5), ("Li2", "Li", 0, 0.166, 0.5, 1),
      ("O1", "O", 0.22, 0, 0.22, 1)], 5),
])
def test_cell_settings(tmp_path, cell, spacegroup, rows, primitive_positions):
    parent = load_parent(write_cif(tmp_path / "s.cif", cell, spacegroup, rows))
    assert parent.spacegroup == spacegroup
    assert parent.n_positions == primitive_positions


@pytest.mark.parametrize("extra", [
    ["list", "--volume", "1-2"],
    ["sample", "-n", "2", "--supercell", "2", "1", "1", "--format", "cif"],
    ["sample", "-n", "2", "--volume", "4"],
    ["lowest", "--charges", "Bi:3", "O:-2", "--keep", "2", "--steps", "200"],
])
def test_command_writes_structures(tmp_path, bi2o3, extra):
    from pymatgen.core import Structure

    out = tmp_path / "out"
    command, *rest = extra
    assert main_with(["order", command, bi2o3, *rest, "-o", str(out)]) == 0
    with open(out / "summary.csv", newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert rows and (out / "manifest.json").exists()
    for row in rows:
        composition = Structure.from_file(str(out / row["file"])).composition
        assert composition["O"] == 1.5 * composition["Bi"]
    # A second run never mixes with the first.
    assert main_with(["order", command, bi2o3, *rest, "-o", str(out)]) == 1


def test_element_order_is_the_same_in_every_file(tmp_path, toy):
    out = tmp_path / "sampled"
    assert main_with(["order", "sample", toy, "--supercell", "2", "2", "1",
                      "-n", "6", "-o", str(out)]) == 0
    orders = {p.read_text().splitlines()[5] for p in out.glob("*.vasp")}
    assert orders == {"P B S O"}


def test_check_and_count_commands(argyrodite, capsys):
    assert main_with(["order", "check", argyrodite, "--charges",
                      "Li:1", "P:5", "S:-2", "Cl:-1"]) == 0
    text = capsys.readouterr().out
    assert "Li24 P4 S20 Cl4" in text and "1.93" in text
    assert main_with(["order", "count", argyrodite]) == 0
    assert "12,092,857,186,280" in capsys.readouterr().out


def main_with(arguments):
    import sys

    previous = sys.argv
    sys.argv = ["xtalkit", *arguments]
    try:
        return main()
    finally:
        sys.argv = previous


def test_ewald_matrix_matches_pymatgen(argyrodite):
    from pymatgen.analysis.ewald import EwaldSummation
    from pymatgen.core import Lattice, Structure

    parent = load_parent(argyrodite)
    cell = build_supercell(parent, matrix_from_input(parent, np.eye(3)))
    unit = Structure(Lattice(cell.lattice), ["H+"] * cell.n_positions, cell.frac)
    reference = np.array(EwaldSummation(unit, acc_factor=12).total_energy_matrix)
    charges = np.random.default_rng(0).normal(size=cell.n_positions)
    charges -= charges.mean()  # pymatgen treats the background separately
    assert charges @ ewald_matrix(cell) @ charges == pytest.approx(
        charges @ reference @ charges, abs=1e-5)


def test_swap_delta_equals_recomputed_energy(argyrodite):
    parent = load_parent(argyrodite)
    problem = build_problem(build_supercell(
        parent, matrix_from_input(parent, np.eye(3))))
    model = EwaldModel(problem, {"Li": 1, "P": 5, "S": -2, "Cl": -1})
    rng = np.random.default_rng(1)
    for _ in range(20):
        labels = random_labels(problem, rng)
        i, j = random_swap(problem, labels, rng)
        new = labels.copy()
        new[i], new[j] = labels[j], labels[i]
        assert model.swap_delta(labels, model.potential(labels), i, j) == (
            pytest.approx(model.energy(new) - model.energy(labels), abs=1e-8))


def test_overlapping_partial_positions_are_reported(tmp_path, capsys):
    cif = write_cif(tmp_path / "split.cif", (5,) * 3 + (90,) * 3, 1, [
        ("Li1", "Li+", 0.0, 0, 0, 0.5), ("Li2", "Li+", 0.1, 0, 0, "0.50(1)")])
    out = tmp_path / "out"
    assert main_with(["order", "list", cif, "-o", str(out)]) == 0
    assert "add --min-distance" in capsys.readouterr().out


def test_top_replays_the_lowest_distinct_minima(tmp_path, bi2o3):
    source, out = tmp_path / "lowest", tmp_path / "top"
    assert main_with(["order", "lowest", bi2o3, "--supercell", "2", "2", "1",
                      "--charges", "Bi:3", "O:-2", "--restarts", "6",
                      "--steps", "20", "-o", str(source)]) == 0
    assert main_with(["order", "top", bi2o3, "--from", str(source), "-n", "3",
                      "-o", str(out)]) == 0
    manifest = json.loads((source / "manifest.json").read_text())
    expected = sorted({round(v, 4) for v in manifest["restart_minima_eV"]})[:3]
    with open(out / "summary.csv", newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert [round(float(r["ewald_eV"]), 4) for r in rows] == expected
    assert all((out / r["file"]).exists() for r in rows)
