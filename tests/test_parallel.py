import io

import pytest

from xtalkit.cli import build_parser
from xtalkit.ewald import _is_structure_file
from xtalkit.progress import Progress, worker_count


def test_progress_reports_count_and_remaining():
    stream = io.StringIO()
    bar = Progress("job", 4, every=0.0, stream=stream)
    bar.update(2)
    bar.update(4)
    text = stream.getvalue()
    assert "job: 2/4 (50%)" in text and "预计还需" in text
    assert "job: 4/4 (100%)" in text


def test_worker_count():
    assert worker_count(3) == 3
    assert worker_count(0) >= 1
    with pytest.raises(ValueError):
        worker_count(-1)


def test_ewald_reads_vasp_files():
    assert _is_structure_file("x_00001.vasp")


def test_jobs_option_on_search_commands():
    parser = build_parser()
    args = parser.parse_args(["order", "sample", "a.cif", "--supercell", "1",
                              "1", "1", "--jobs", "4", "-o", "out"])
    assert args.jobs == 4


np = pytest.importorskip("numpy")


@pytest.fixture
def mixed(tmp_path):
    pytest.importorskip("spglib")
    pytest.importorskip("pymatgen")
    from tests.test_disorder import write_cif

    return write_cif(tmp_path / "mixed.cif", (4,) * 3 + (90,) * 3, 221, [
        ("P1", "P", 0, 0, 0, 0.5), ("B1", "B", 0, 0, 0, 0.5),
        ("S1", "S", 0.5, 0.5, 0.5, 0.5), ("O1", "O", 0.5, 0.5, 0.5, 0.5),
        ("Li1", "Li", 0.5, 0, 0, 0.5)])


def _problem(cif):
    from xtalkit.disorder.model import load_parent
    from xtalkit.disorder.problem import build_problem
    from xtalkit.disorder.supercell import build_supercell, matrix_from_input

    parent = load_parent(cif)
    return build_problem(build_supercell(
        parent, matrix_from_input(parent, np.diag((2, 2, 1)))))


def test_parallel_sampling_is_distinct_and_independent_of_workers(mixed, monkeypatch):
    from xtalkit.disorder import parallel
    from xtalkit.disorder.generate import canonical_key

    monkeypatch.setattr(parallel, "BATCH", 20)
    problem = _problem(mixed)
    runs = []
    for workers in (2, 3):
        rows = list(parallel.sample_parallel(problem, 70, 5, workers))
        keys = [canonical_key(problem, labels) for labels, _, _ in rows]
        assert len(keys) == 70 == len(set(keys))
        runs.append(keys)
    assert runs[0] == runs[1]


def test_parallel_anneal_finds_the_serial_minimum(mixed):
    from xtalkit.disorder.energy import EwaldModel, anneal
    from xtalkit.disorder.parallel import anneal_parallel

    problem = _problem(mixed)
    model = EwaldModel(problem, {"Li": 1, "P": 0.75, "B": 0.25, "S": -2, "O": -2})
    serial = anneal(problem, model, keep=3, steps=3000, restarts=8)
    steps: list[int] = []
    minima: list[float] = []
    spread = anneal_parallel(problem, model, 3, 3000, 8, 0, 2,
                             progress=steps.append, restart_minima=minima)
    assert len(minima) == 8 and steps[-1] == 3000
    assert spread[0][0] == pytest.approx(serial[0][0], abs=1e-6)
