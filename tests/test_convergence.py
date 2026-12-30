"""`order converge` and `order compare`: judging the low-energy search."""

import csv
import json

import pytest

pytest.importorskip("pymatgen")
pytest.importorskip("spglib")

from xtalkit.disorder.convergence import Run, assess, step_schedule  # noqa: E402

from tests.test_disorder import bi2o3, main_with  # noqa: E402,F401

CHARGES = ["--charges", "Bi:3", "O:-2"]


def rows_of(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def group(steps, *lowest):
    return [Run(steps, seed, [energy, energy + 1])
            for seed, energy in enumerate(lowest)]


def test_verdict_needs_both_seeds_and_steps():
    # 100 atoms: 0.1 eV is 1 meV/atom.
    before = group(10, -9.95, -9.0) + group(30, -9.97, -9.0)
    good = assess(before + group(90, -10.0, -9.96), 100, 1.0)
    assert good.converged
    assert good.seed_spread == pytest.approx(0.4)
    assert good.step_change == pytest.approx(0.5)
    assert not assess(before + group(90, -10.0, -9.5), 100, 1.0).seeds_ok


def test_one_quiet_increase_is_not_enough():
    # 10 -> 30 changes nothing, 30 -> 90 lowers the energy again.
    runs = group(10, -9.0, -9.0) + group(30, -9.0, -9.0)
    assert not assess(runs, 100, 1.0).converged
    runs += group(90, -10.0, -10.0)
    assert not assess(runs, 100, 1.0).steps_ok
    runs += group(270, -10.0, -10.0)
    assert not assess(runs, 100, 1.0).steps_ok
    assert assess(runs + group(810, -10.0, -10.0), 100, 1.0).converged
    # More steps giving a clearly higher energy is not convergence either.
    assert not assess(runs + group(810, -9.5, -9.5), 100, 1.0).steps_ok


def test_missing_data_is_never_called_converged():
    one_seed = assess(group(10, -1) + group(30, -1) + group(90, -1), 10, 1.0)
    one_step = assess(group(10, -1, -1), 10, 1.0)
    same_seed = assess(group(10, -1) + group(30, -1) + group(90, -1) * 2, 10, 1.0)
    assert not any(v.converged for v in (one_seed, one_step, same_seed))


def test_step_schedule_has_no_short_last_increase():
    assert step_schedule(10, 3, 100) == [10, 30, 90]


def test_converge_stops_once_settled(tmp_path, bi2o3, capsys):  # noqa: F811
    out = tmp_path / "out"
    assert main_with(["order", "converge", bi2o3, *CHARGES, "--steps", "2000",
                      "--restarts", "4", "--keep", "2", "-o", str(out)]) == 0
    manifest = json.loads((out / "manifest.json").read_text())
    table = rows_of(out / "convergence.csv")
    assert manifest["converged"] is True
    assert [row["steps"] for row in table] == [
        str(steps) for steps in (2000, 6000, 18000) for _ in range(3)]
    assert {row["seed"] for row in table} == {"0", "1", "2"}
    written = rows_of(out / "summary.csv")
    lowest = min(float(row["lowest_eV"]) for row in table)
    assert float(written[0]["ewald_eV"]) == pytest.approx(lowest, abs=1e-5)
    assert all((out / row["file"]).exists() for row in written)
    assert "已收敛" in capsys.readouterr().out


def test_converge_says_so_when_it_did_not_settle(tmp_path, bi2o3, capsys):  # noqa: F811
    out = tmp_path / "out"
    assert main_with(["order", "converge", bi2o3, *CHARGES, "--supercell", "2",
                      "2", "1", "--steps", "1", "--max-steps", "9",
                      "--restarts", "1", "--tolerance", "1e-6",
                      "-o", str(out)]) == 0
    assert json.loads((out / "manifest.json").read_text())["converged"] is False
    assert "未收敛" in capsys.readouterr().out


def test_converge_repeats_order_lowest_exactly(tmp_path, bi2o3):  # noqa: F811
    common = [bi2o3, *CHARGES, "--supercell", "2", "1", "1", "--restarts", "3"]
    out, single = tmp_path / "converge", tmp_path / "lowest"
    assert main_with(["order", "converge", *common, "--steps", "50",
                      "--max-steps", "450", "--seed", "4", "-o", str(out)]) == 0
    assert main_with(["order", "lowest", *common, "--steps", "50", "--seed", "5",
                      "-o", str(single)]) == 0
    minima = json.loads((single / "manifest.json").read_text())["restart_minima_eV"]
    row, = [r for r in rows_of(out / "convergence.csv")
            if (r["steps"], r["seed"]) == ("50", "5")]
    assert float(row["lowest_eV"]) == pytest.approx(min(minima), abs=1e-5)


@pytest.mark.parametrize("extra", [["--seeds", "1"], ["--factor", "1"],
                                   ["--tolerance", "0"],
                                   ["--steps", "10", "--max-steps", "89"]])
def test_converge_rejects_settings_that_test_nothing(tmp_path, bi2o3, extra):  # noqa: F811
    assert main_with(["order", "converge", bi2o3, *CHARGES, *extra,
                      "-o", str(tmp_path / "out")]) == 1


def search(tmp_path, cif, name, *extra):
    out = tmp_path / name
    assert main_with(["order", "lowest", cif, *CHARGES, "--restarts", "4",
                      "-o", str(out), *extra]) == 0
    return str(out)


def test_compare_judges_finished_runs(tmp_path, bi2o3, capsys):  # noqa: F811
    runs = [search(tmp_path, bi2o3, f"{steps}_{seed}", "--steps", steps,
                   "--seed", seed)
            for steps, seed in (("2000", "1"), ("6000", "1"), ("18000", "1"),
                                ("18000", "2"))]
    capsys.readouterr()
    assert main_with(["order", "compare", *runs]) == 0
    assert "已收敛" in capsys.readouterr().out
    assert main_with(["order", "compare", *runs[2:]]) == 0
    assert "数据不够" in capsys.readouterr().out


def test_compare_reads_runs_written_before_atoms_were_recorded(
        tmp_path, bi2o3, capsys):  # noqa: F811
    old = search(tmp_path, bi2o3, "old", "--steps", "2000")
    path = tmp_path / "old" / "manifest.json"
    manifest = json.loads(path.read_text())
    atoms = manifest.pop("atoms")
    manifest.pop("steps")
    path.write_text(json.dumps(manifest))
    capsys.readouterr()
    assert main_with(["order", "compare", old]) == 0
    assert f"{atoms} 个原子" in capsys.readouterr().out


def test_compare_refuses_different_problems(tmp_path, bi2o3, capsys):  # noqa: F811
    one = search(tmp_path, bi2o3, "one", "--steps", "50")
    two = search(tmp_path, bi2o3, "two", "--steps", "50", "--supercell",
                 "2", "1", "1")
    assert main_with(["order", "compare", one, two]) == 1
    assert "different cell" in capsys.readouterr().err
