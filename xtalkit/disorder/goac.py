"""``order goac``: optimise with an external GOAC and check what comes back.

GOAC (Köster, Binninger, Kaghazchi, MIT licence) is run as a separate program
from the user's own checkout. Its structures are read back, scored again with
xtalkit's Ewald matrix, reduced by symmetry and checked against the distance
and coordination rules, which GOAC itself does not know about.
"""

from __future__ import annotations

import os
import subprocess
import sys

import numpy as np

from xtalkit.disorder import engines
from xtalkit.disorder.model import VACANCY

CITATION = ("K. Köster, T. Binninger, P. Kaghazchi, npj Comput. Mater. 11, 202 "
            "(2025), doi:10.1038/s41524-025-01690-7")
SOURCE = "https://iffgit.fz-juelich.de/k.koester/goac"
_LAUNCHER = os.path.join(os.path.dirname(__file__), "goac_launcher.py")


def code_directory(path: str) -> str:
    """The folder holding GOAC's ``__main__.py`` and compiled modules."""
    for candidate in (path, os.path.join(path, "GOAC")):
        if os.path.isfile(os.path.join(candidate, "__main__.py")):
            break
    else:
        raise ValueError(f"no GOAC in {path}; clone {SOURCE}")
    names = os.listdir(candidate)
    for module in ("GOAC", "ABCEwald"):
        if not any(n.startswith(module + ".") and n.endswith((".so", ".pyd"))
                   for n in names):
            raise ValueError(
                f"GOAC is not compiled ({module} missing in {candidate}); see "
                "the GOAC section of docs/manual.zh-CN.md")
    return os.path.abspath(candidate)


def _diagonal(scaling) -> str:
    matrix = np.array(scaling)
    if np.any(matrix != np.diag(np.diag(matrix))) or np.any(np.diag(matrix) < 1):
        raise ValueError("GOAC takes only --supercell with 3 positive integers")
    return "x".join(str(v) for v in np.diag(matrix))


def _read_summary(path: str) -> dict[str, float]:
    energies = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            parts = line.split()
            if len(parts) == 2 and parts[0].endswith(".cif"):
                energies[parts[0]] = float(parts[1])
    return energies


def _last_lines(path: str, count: int = 15) -> str:
    with open(path, encoding="utf-8", errors="replace") as handle:
        return "".join(handle.readlines()[-count:])


def run_goac(args, parent) -> None:
    from xtalkit.disorder.cli import _cells, _problem, _scaling, _Writer
    from xtalkit.disorder.energy import EwaldModel, parse_charges
    from xtalkit.disorder.generate import canonical_key, degeneracy_of

    if args.number < 1:
        raise ValueError("-n must be at least 1")
    if args.volume is not None:
        raise ValueError("GOAC takes only --supercell with 3 positive integers")
    size = _diagonal(_scaling(args.supercell))
    code = code_directory(args.goac_dir)
    (name, cell, reduce_basis), = _cells(args, parent)
    problem = _problem(args, cell)
    charges = parse_charges(args.charges)
    model = EwaldModel(problem, charges)  # also checks charges and neutrality

    writer = _Writer(args, ["cell", "ewald_eV", "obeys_rules", "degeneracy",
                            "goac_file"])
    work = os.path.join(os.path.abspath(writer.directory), "goac")
    os.makedirs(work)
    command = [args.goac_python or sys.executable, _LAUNCHER, code,
               "-f", os.path.abspath(args.cif), "-e", size,
               "-s", args.solver, "-n", str(args.number),
               "-w", str(args.number), "-o", "goac"]
    for element, value in charges.items():
        if element != VACANCY:
            command += ["-p", f"{element}*:c={value}"]
    if args.goac_options:
        command += ["-y", os.path.abspath(args.goac_options)]
    env = dict(os.environ, PYTHONUNBUFFERED="1")
    if args.jobs:
        env["OMP_NUM_THREADS"] = str(args.jobs)
    log = os.path.join(work, "goac.log")
    print(f"running GOAC ({args.solver}, n={args.number}); progress in {log}",
          flush=True)
    with open(log, "w", encoding="utf-8") as handle:
        status = subprocess.run(command, cwd=work, env=env, stdout=handle,
                                stderr=subprocess.STDOUT, check=False).returncode
    summary = os.path.join(work, "goac-summary.txt")
    if status or not os.path.isfile(summary):
        raise RuntimeError(f"GOAC failed (exit {status}):\n{_last_lines(log)}")

    reported = _read_summary(summary)
    found: dict[bytes, tuple] = {}
    worst = 0.0
    for filename, value in sorted(reported.items(), key=lambda item: item[1]):
        labels = engines.structure_labels(
            problem, *engines.read_structure(os.path.join(work, filename)))
        energy = model.energy(labels)
        worst = max(worst, abs(energy - value))
        found.setdefault(canonical_key(problem, labels),
                         (energy, labels, filename))
    if not found:
        raise RuntimeError(f"GOAC wrote no structure:\n{_last_lines(log)}")
    if worst > 1e-2:
        raise RuntimeError(
            f"GOAC's energies differ from xtalkit's by up to {worst:.4f} eV; "
            f"its sites or charges do not match this problem (see {log})")

    ordered = sorted(found.values(), key=lambda item: item[0])
    allowed = [item for item in ordered if problem.is_allowed(item[1])]
    for energy, labels, filename in ordered:
        writer.add(problem, labels, reduce_basis, cell=name,
                   ewald_eV=f"{energy:.6f}",
                   obeys_rules="yes" if problem.is_allowed(labels) else "no",
                   degeneracy=degeneracy_of(problem, labels),
                   goac_file=filename)
    print(f"energies agree with xtalkit within {worst:.1e} eV")
    print(f"lowest: {ordered[0][0]:.3f} eV")
    if args.min_distance or args.coordination:
        if allowed:
            print(f"lowest obeying the rules: {allowed[0][0]:.3f} eV "
                  f"({len(allowed)} of {len(ordered)} obey)")
        else:
            print(f"[WARN] none of the {len(ordered)} structures obeys the "
                  "rules; GOAC cannot apply them, use `order lowest`")
    else:
        print("[NOTE] no --min-distance/--coordination given, so geometry was "
              "not checked")
    print(f"cite GOAC: {CITATION}")
    writer.close(parent, solver=args.solver, goac_dir=code,
                 goac_citation=CITATION)
