"""``order goac`` against a stand-in GOAC, so the test needs no GOAC checkout."""

import csv

import pytest

pytest.importorskip("numpy")
pytest.importorskip("spglib")
pytest.importorskip("pymatgen")

from tests.test_disorder import main_with as main
from tests.test_disorder import write_cif

# Behaves like GOAC where it matters: imports gurobipy, needs the CIF's site
# labels to survive make_supercell, writes structures and a summary table.
FAKE_MAIN = '''
import argparse, random
import gurobipy
from pymatgen.analysis.ewald import EwaldSummation
from pymatgen.core import Structure

p = argparse.ArgumentParser()
for flag in ("-f", "-e", "-s", "-n", "-w", "-o", "-y"):
    p.add_argument(flag)
p.add_argument("-p", action="append")
a = p.parse_args()
charges = {x.split("*")[0]: float(x.split("=")[1]) for x in a.p}
structure = Structure.from_file(a.f)
names = {site.label for site in structure}
structure.make_supercell([int(v) for v in a.e.split("x")])
assert {site.label for site in structure} <= names, "labels were renamed"
groups = {}
for site in structure:
    groups.setdefault(site.label, []).append(site)
rng = random.Random(0)
lines = []
for k in range(int(a.n)):
    species, coords = [], []
    for sites in groups.values():
        pool = []
        for element, amount in sites[0].species.items():
            pool += [element.symbol] * round(amount * len(sites))
        pool += [None] * (len(sites) - len(pool))
        rng.shuffle(pool)
        for name, site in zip(pool, sites):
            if name:
                species.append(name)
                coords.append(site.frac_coords)
    out = Structure(structure.lattice, species, coords)
    out.to(filename=f"{a.o}-{k}.cif")
    out.add_oxidation_state_by_element(charges)
    lines.append(f"{a.o}-{k}.cif {EwaldSummation(out).total_energy + OFFSET}")
with open(f"{a.o}-summary.txt", "w") as handle:
    handle.write("\\n".join(lines) + "\\n")
'''

CHARGES = ["--charges", "Li:1", "P:2", "B:1", "S:-3", "O:-3"]


def fake_goac(directory, offset=0.0, compiled=True):
    code = directory / "GOAC"
    code.mkdir(parents=True)
    (code / "__main__.py").write_text(f"OFFSET = {offset}\n" + FAKE_MAIN,
                                      encoding="utf-8")
    if compiled:
        for name in ("GOAC.so", "ABCEwald.so"):
            (code / name).touch()
    return directory


@pytest.fixture
def cif(tmp_path):
    return write_cif(tmp_path / "mixed.cif", (4,) * 3 + (90,) * 3, 221, [
        ("P1", "P", 0, 0, 0, 0.5), ("B1", "B", 0, 0, 0, 0.5),
        ("S1", "S", 0.5, 0.5, 0.5, 0.5), ("O1", "O", 0.5, 0.5, 0.5, 0.5),
        ("Li1", "Li", 0.5, 0, 0, 0.5)])


def run(cif, goac, out, *extra):
    return main(["order", "goac", str(cif), "--goac-dir", str(goac),
                 "--supercell", "2", "2", "1", *CHARGES, "-n", "3",
                 "-o", str(out), *extra])


def test_results_are_rescored_and_checked(tmp_path, cif, capsys):
    out = tmp_path / "out"
    assert run(cif, fake_goac(tmp_path / "goac"), out) == 0
    with open(out / "summary.csv", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    energies = [float(r["ewald_eV"]) for r in rows]
    assert rows and energies == sorted(energies)
    assert all((out / r["file"]).is_file() for r in rows)
    assert "10.1038/s41524-025-01690-7" in capsys.readouterr().out


def test_rule_breaking_structures_are_marked(tmp_path, cif, capsys):
    out = tmp_path / "out"
    assert run(cif, fake_goac(tmp_path / "goac"), out,
               "--min-distance", "Li-Li:10") == 0
    with open(out / "summary.csv", encoding="utf-8") as handle:
        assert {r["obeys_rules"] for r in csv.DictReader(handle)} == {"no"}
    assert "none of the" in capsys.readouterr().out


def test_disagreeing_energies_are_an_error(tmp_path, cif, capsys):
    goac = fake_goac(tmp_path / "goac", offset=1.0)
    assert run(cif, goac, tmp_path / "out") == 1
    assert "differ from xtalkit" in capsys.readouterr().err


def test_uncompiled_checkout_is_an_error(tmp_path, cif, capsys):
    goac = fake_goac(tmp_path / "goac", compiled=False)
    assert run(cif, goac, tmp_path / "out") == 1
    assert "not compiled" in capsys.readouterr().err
    assert not (tmp_path / "out").exists()
