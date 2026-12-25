"""Engines and workflow commands, checked against the built-in enumeration."""

import csv
import shutil

import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("spglib")
pytest.importorskip("pymatgen")

from xtalkit._env import setup_for_enumlib
from xtalkit.disorder import engines
from xtalkit.disorder.generate import canonical_key, enumerate_configurations
from xtalkit.disorder.model import load_parent
from xtalkit.disorder.output import occupants, write_structure
from xtalkit.disorder.problem import build_problem
from xtalkit.disorder.supercell import build_supercell, matrix_from_input

from tests.test_disorder import main_with as main
from tests.test_disorder import write_cif

setup_for_enumlib()  # before shutil.which looks for the binaries
AVAILABLE = [name for name, program in
             (("enumlib", "enum.x"), ("shry", "shry")) if shutil.which(program)]


@pytest.fixture
def mixed(tmp_path):
    """Framework disorder (P/B, S/O) plus a half-filled Li site."""
    return write_cif(tmp_path / "mixed.cif", (4,) * 3 + (90,) * 3, 221, [
        ("P1", "P", 0, 0, 0, 0.5), ("B1", "B", 0, 0, 0, 0.5),
        ("S1", "S", 0.5, 0.5, 0.5, 0.5), ("O1", "O", 0.5, 0.5, 0.5, 0.5),
        ("Li1", "Li", 0.5, 0, 0, 0.5)])


def problem_of(cif, scaling):
    parent = load_parent(cif)
    matrix = matrix_from_input(parent, np.diag(scaling))
    return build_problem(build_supercell(parent, matrix))


def keys_of_files(problem, directory):
    with open(directory / "summary.csv", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    keys = {canonical_key(problem, engines.structure_labels(
        problem, *engines.read_structure(str(directory / r["file"]))))
        for r in rows}
    return rows, keys


# enum.x does not finish the 2x2x1 cell of this three-site crystal in minutes,
# although it has only 1282 inequivalent structures.
@pytest.mark.parametrize("engine,scaling", [
    (e, s) for e in AVAILABLE for s in [(2, 1, 1), (2, 2, 1)]
    if not (e == "enumlib" and s == (2, 2, 1))])
def test_engine_gives_the_native_set(tmp_path, mixed, engine, scaling):
    problem = problem_of(mixed, scaling)
    native = {canonical_key(problem, x)
              for x, _ in enumerate_configurations(problem)}
    out = tmp_path / engine
    assert main(["order", "list", mixed, "--engine", engine, "--supercell",
                 *map(str, scaling), "-o", str(out)]) == 0
    rows, keys = keys_of_files(problem, out)
    assert keys == native and len(rows) == len(native)
    assert sum(int(r["degeneracy"]) for r in rows) == problem.raw_count()


@pytest.mark.parametrize("engine", ["native", *AVAILABLE])
def test_hybrid_reaches_every_configuration(tmp_path, mixed, engine):
    """All frameworks x all fillings must be the complete enumeration."""
    problem = problem_of(mixed, (2, 1, 1))
    native = {canonical_key(problem, x)
              for x, _ in enumerate_configurations(problem)}
    out = tmp_path / "hybrid"
    assert main(["order", "hybrid", mixed, "--supercell", "2", "1", "1",
                 "--engine", engine, "--random", "Li", "-n", "1000",
                 "-o", str(out)]) == 0
    rows, keys = keys_of_files(problem, out)
    assert keys == native and len(rows) == len(native)
    assert sum(int(r["framework_degeneracy"]) * int(r["degeneracy"])
               for r in rows) == problem.raw_count()
    assert sum(float(r["weight"]) for r in rows) == pytest.approx(1)


def test_hybrid_refuses_to_split_a_mixed_site(tmp_path, mixed, capsys):
    assert main(["order", "hybrid", mixed, "--random", "S", "--supercell",
                 "2", "1", "1", "-o", str(tmp_path / "x")]) == 1
    assert "--random must list all" in capsys.readouterr().err


@pytest.mark.parametrize("fmt", ["vasp", "cif"])
def test_structure_is_read_back_after_origin_shift(tmp_path, fmt):
    """Another origin is recovered from the ordered atoms."""
    cif = write_cif(tmp_path / "anchor.cif", (4,) * 3 + (90,) * 3, 221, [
        ("P1", "P", 0, 0, 0, 0.5), ("B1", "B", 0, 0, 0, 0.5),
        ("Cl1", "Cl", 0.5, 0.5, 0.5, 1)])
    problem = problem_of(cif, (2, 2, 1))
    labels, _ = next(iter(enumerate_configurations(problem)))
    atoms = occupants(problem, labels)
    shifted = [(n, (x + [0.11, 0.07, 0.3]) % 1) for n, x in atoms][::-1]
    path = str(tmp_path / f"s.{fmt}")
    write_structure(path, problem.cell.lattice, shifted, fmt, "s")
    read = engines.structure_labels(problem, *engines.read_structure(path))
    assert canonical_key(problem, read) == canonical_key(problem, labels)


def test_screen_rejects_foreign_structures(tmp_path, mixed):
    problem = problem_of(mixed, (2, 1, 1))
    labels, _ = next(iter(enumerate_configurations(problem)))
    atoms = occupants(problem, labels)
    moved = [(atoms[0][0], atoms[0][1] + 0.13), *atoms[1:]]
    for name, bad in (("moved", moved), ("short", atoms[:-1])):
        path = str(tmp_path / f"{name}.vasp")
        write_structure(path, problem.cell.lattice, bad, "vasp", name)
        assert main(["order", "screen", mixed, path, "--supercell", "2", "1",
                     "1", "-o", str(tmp_path / f"out_{name}")]) == 1


def test_export_refuses_a_cell_that_cannot_be_listed(tmp_path, mixed, capsys):
    assert main(["order", "export", mixed, "--supercell", "2", "1", "1",
                 "--limit", "5", "-o", str(tmp_path / "x")]) == 1
    assert "cannot list them" in capsys.readouterr().err
    assert not (tmp_path / "x").exists()


@pytest.mark.parametrize("engine", AVAILABLE)
def test_export_run_by_hand_then_screen(tmp_path, mixed, engine):
    import subprocess

    export = tmp_path / "export"
    assert main(["order", "export", mixed, "--engine", engine, "--supercell",
                 "2", "1", "1", "-o", str(export)]) == 0
    subprocess.run(["sh", str(export / "run.sh")], check=True,
                   capture_output=True)
    problem = problem_of(mixed, (2, 1, 1))
    out = tmp_path / "screened"
    assert main(["order", "screen", mixed, str(export), "--supercell", "2",
                 "1", "1", "-o", str(out)]) == 0
    _, keys = keys_of_files(problem, out)
    assert len(keys) == len(list(enumerate_configurations(problem)))
