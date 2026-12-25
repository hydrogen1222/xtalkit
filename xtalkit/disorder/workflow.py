"""Commands that combine the engines: list, export, screen, crosscheck, hybrid."""

from __future__ import annotations

import argparse
import os
import shlex
import shutil
import tempfile
from dataclasses import replace
from fractions import Fraction

import numpy as np

from xtalkit.disorder import engines
from xtalkit.disorder.counting import count_inequivalent
from xtalkit.disorder.generate import (
    degeneracy_of,
    enumerate_configurations,
    has_smaller_period,
)
from xtalkit.disorder.model import VACANCY
from xtalkit.disorder.problem import (
    build_problem,
    parse_coordination,
    parse_min_distances,
)
from xtalkit.disorder.sampling import sample_configurations
from xtalkit.disorder.supercell import build_supercell


def plain(problem):
    """The same cell and composition without distance/coordination rules."""
    return replace(problem, conflict=None, coordination=[])


def complete_set(problem, engine, args, scaling, directory, expected):
    """Every inequivalent configuration (rules applied) from one engine.

    ``expected`` is the Burnside count without rules; an external engine that
    does not reproduce it exactly is an error, not a warning.
    """
    if engine == "native":
        return [labels for labels, _ in enumerate_configurations(problem)]
    os.makedirs(directory, exist_ok=True)
    if engine == "enumlib":
        raw = engines.run_enumlib(problem, directory, expected, args.timeout)
    else:
        raw = engines.run_shry(problem, directory, args.cif, scaling,
                               args.timeout)
    found = engines.distinct(problem, raw)
    total = sum(degeneracy_of(problem, x) for x in found)
    if len(found) != expected or total != problem.raw_count():
        raise RuntimeError(
            f"{engine} gave {len(found)} distinct structures, expected "
            f"{expected}; its files are in {directory}")
    print(f"[OK] {engine}: {len(raw)} structure(s), {len(found)} distinct, "
          "matches the Burnside count")
    return [x for x in found if problem.is_allowed(x)]


def energies(args, problem, labelings):
    """``{"ewald_eV": ...}`` per structure when --charges was given."""
    if not args.charges:
        return [{} for _ in labelings]
    from xtalkit.disorder.energy import EwaldModel, parse_charges

    model = EwaldModel(problem, parse_charges(args.charges))
    return [{"ewald_eV": f"{model.energy(x):.6f}"} for x in labelings]


def _scaling_of(args):
    from xtalkit.disorder.cli import _scaling

    return _scaling(args.supercell)


# ---------------------------------------------------------------------- list

def run_list(args, parent) -> None:
    from xtalkit.disorder.cli import _cells, _problem, _Writer

    if args.limit < 1:
        raise ValueError("--limit must be at least 1")
    if args.engine == "shry" and args.volume is not None:
        raise ValueError("SHRY takes a --supercell, not --volume")
    if args.pick is not None and args.pick < 1:
        raise ValueError("--pick must be at least 1")
    jobs = []
    expected_total = 0
    for name, cell, shapes in _cells(args, parent):
        problem = _problem(args, cell)
        expected = None
        if args.engine != "native" or not problem.constrained:
            expected = count_inequivalent(plain(problem))
            expected_total += expected
            if expected_total > args.limit:
                raise ValueError(
                    f"at least {expected_total:,} configurations, more than "
                    f"--limit {args.limit:,}. Use `order sample` or `order "
                    "hybrid`, or raise --limit")
        jobs.append((name, problem, shapes, expected))

    columns = ["cell", "degeneracy"] + (["ewald_eV"] if args.charges else [])
    writer = _Writer(args, columns)
    rows = []
    for number, (name, problem, shapes, expected) in enumerate(jobs, 1):
        directory = os.path.join(writer.directory, "engine", f"cell{number}")
        scaling = None if args.volume is not None else _scaling_of(args)
        found = complete_set(problem, args.engine, args, scaling, directory,
                             expected)
        for labels in found:
            # With --volume, a structure repeating a smaller cell belongs
            # to that smaller size.
            if shapes and has_smaller_period(problem, labels):
                continue
            rows.append((name, problem, shapes, labels,
                         degeneracy_of(problem, labels)))
        if len(rows) > args.limit:
            raise ValueError(f"more than --limit {args.limit:,} configurations")
    if args.pick is not None and rows:
        chosen = engines.pick_by_weight([r[4] for r in rows], args.pick,
                                        args.seed)
        print(f"picked {len(chosen)} of {len(rows)} at random, probability "
              "proportional to degeneracy (average them with equal weights)")
        rows = [rows[i] for i in chosen]
    for name, problem, shapes, labels, degeneracy in rows:
        extra, = energies(args, problem, [labels])
        writer.add(problem, labels, reduce_basis=shapes, cell=name,
                   degeneracy=degeneracy, **extra)
    if not rows:
        print("[WARN] no configuration satisfies the rules in this cell")
    writer.close(parent, engine=args.engine, complete=args.pick is None)


# -------------------------------------------------------------------- export

def run_export(args, parent) -> None:
    """Write the input files of an external engine, to be run by hand."""
    from xtalkit.disorder.cli import _cells, _problem
    from xtalkit.disorder.output import new_directory

    if args.engine == "native":
        raise ValueError("export needs --engine enumlib or shry")
    (_, cell, _), = _cells(args, parent)
    problem = _problem(args, cell)
    expected = count_inequivalent(plain(problem))
    if expected > args.limit:
        raise ValueError(
            f"{expected:,} configurations, more than --limit {args.limit:,}: "
            "enum.x and SHRY cannot list them. Use `order hybrid` or `order "
            "sample`")
    directory = new_directory(args.output)
    screen = ["xtalkit", "order", "screen", os.path.abspath(args.cif), "."]
    if args.volume is None:
        flat = [str(v) for row in _scaling_of(args) for v in row]
        screen += ["--supercell", *flat]
    else:
        screen += ["--volume", str(args.volume)]
    screen += ["-o", "../screened"]
    if args.engine == "enumlib":
        engines.write_enumlib_input(problem, directory)
        commands = ["enum.x struct_enum.in",
                    "# makestr.x takes the first and last structure number",
                    f"makestr.x struct_enum.out 1 {expected}"]
    else:
        if args.volume is not None:
            raise ValueError("SHRY takes a --supercell, not --volume")
        engines.write_shry_input(args.cif, directory, _scaling_of(args))
        base = shlex.join(["shry", *engines.shry_arguments(_scaling_of(args))])
        commands = [base + " --count-only", base]
    lines = ["#!/bin/sh", "set -e", 'cd "$(dirname "$0")"',
             (f"# expected: {expected} inequivalent structures "
              f"({problem.raw_count()} before symmetry)"),
             *commands,
             "# check the result, remove duplicates, apply rules:",
             "# " + shlex.join(screen)]
    with open(os.path.join(directory, "run.sh"), "w", encoding="utf-8") as h:
        h.write("\n".join(lines) + "\n")
    print(f"expected: {expected:,} inequivalent structures")
    print(f"[OK] wrote {directory}/ ; read and run {directory}/run.sh")


# -------------------------------------------------------------------- screen

def _collect(problem, paths):
    out = []
    for path in paths:
        if os.path.isfile(path):
            out.append(engines.structure_labels(
                problem, *engines.read_structure(path)))
        elif os.path.isfile(os.path.join(path, "species.txt")):
            out += engines.read_enumlib_output(problem, path)
        elif os.path.isdir(path):
            found = engines.read_shry_output(problem, path)
            if not found:
                names = sorted(n for n in os.listdir(path)
                               if n.lower().endswith((".cif", ".vasp"))
                               or n.startswith(("POSCAR", "vasp.")))
                names = [n for n in names if n != "shry_ready.cif"]
                found = [engines.structure_labels(
                    problem, *engines.read_structure(os.path.join(path, n)))
                    for n in names]
            out += found
        else:
            raise FileNotFoundError(path)
    if not out:
        raise ValueError("no structure found in the given paths")
    return out


def run_screen(args, parent) -> None:
    """Check structures made elsewhere against the disordered CIF."""
    from xtalkit.disorder.cli import _cells, _problem, _Writer

    (name, cell, reduce_basis), = _cells(args, parent)
    problem = _problem(args, cell)
    raw = _collect(problem, args.paths)
    found = engines.distinct(problem, raw)
    allowed = [x for x in found if problem.is_allowed(x)]
    total = count_inequivalent(plain(problem))
    print(f"read {len(raw)}, distinct {len(found)}, obeying the rules "
          f"{len(allowed)}; this cell has {total:,} inequivalent in all")
    extra = energies(args, problem, allowed)
    order = sorted(range(len(allowed)),
                   key=lambda i: float(extra[i].get("ewald_eV", i)))
    columns = ["cell", "degeneracy"] + (["ewald_eV"] if args.charges else [])
    writer = _Writer(args, columns)
    for i in order:
        writer.add(problem, allowed[i], reduce_basis, cell=name,
                   degeneracy=degeneracy_of(problem, allowed[i]), **extra[i])
    writer.close(parent, read=len(raw), distinct=len(found))


# ---------------------------------------------------------------- crosscheck

def run_crosscheck(args, parent) -> None:
    from xtalkit.disorder.cli import _cells, _problem

    (_, cell, _), = _cells(args, parent)
    problem = plain(_problem(args, cell))
    expected = count_inequivalent(problem)
    if expected > args.limit:
        raise ValueError(f"{expected:,} configurations, more than --limit "
                         f"{args.limit:,}; cross-check a smaller cell")
    print(f"Burnside count: {expected:,}")
    results, failed = {}, False
    for engine in engines.ENGINES:
        if engine == "shry" and args.volume is not None:
            continue
        directory = tempfile.mkdtemp(prefix=f"xtalkit_{engine}_")
        try:
            scaling = None if args.volume is not None else _scaling_of(args)
            found = complete_set(problem, engine, args, scaling, directory,
                                 expected)
        except (RuntimeError, OSError, ValueError) as exc:
            print(f"[FAIL] {engine}: {exc}")
            failed = True
            continue
        shutil.rmtree(directory)
        results[engine] = {x.tobytes() for x in engines.distinct(problem, found)}
        print(f"{engine}: {len(results[engine]):,}")
    if failed or len(results) < 2:
        raise RuntimeError("cross-check incomplete")
    if any(s != results["native"] for s in results.values()):
        raise RuntimeError("the engines disagree")
    print(f"[OK] identical sets from {', '.join(results)}")


# -------------------------------------------------------------------- hybrid

def framework_parent(parent, random_species):
    """The crystal with the orbits of ``random_species`` treated as ordered."""
    orbits, deferred = [], []
    for index, orbit in enumerate(parent.orbits):
        names = set(orbit["species"]) - {VACANCY}
        if len(orbit["species"]) > 1 and names & random_species:
            if names - random_species:
                raise ValueError(
                    f"site {orbit['label']} holds {', '.join(sorted(names))}; "
                    "--random must list all of them or none")
            stand_in = next(s for s in orbit["species"] if s != VACANCY)
            orbit = {**orbit, "species": {stand_in: Fraction(1)}}
            deferred.append(index)
        orbits.append(orbit)
    if not deferred:
        raise ValueError("no disordered site holds the --random species")
    return replace(parent, orbits=orbits), deferred


def _random_cif(args, random_species, directory):
    """Input CIF for SHRY in which the random species fill their sites."""
    from xtalkit.enumeration.cif_io import read_cif, write_cif
    from xtalkit.enumeration.formula import element_symbol, real_element_symbol

    data = read_cif(args.cif)
    deferred = {(a.x, a.y, a.z) for a in data.atoms
                if element_symbol(a.type_symbol) not in ("X", VACANCY)
                and real_element_symbol(a.type_symbol) in random_species
                and a.occupancy.strip() != "1"}
    atoms = []
    for atom in data.atoms:
        if (atom.x, atom.y, atom.z) not in deferred:
            atoms.append(atom)
        elif (element_symbol(atom.type_symbol) not in ("X", VACANCY)
              and real_element_symbol(atom.type_symbol) in random_species):
            atoms.append(atom.with_occupancy(Fraction(1)))
    path = os.path.join(directory, "framework_input.cif")
    write_cif(replace(data, atoms=atoms), path)
    return path


def run_hybrid(args, parent) -> None:
    """Enumerate the framework disorder; sample the rest inside each framework."""
    from xtalkit.disorder.cli import _cells, _problem, _Writer

    random_species = {s for s in args.random.split(",") if s}
    if args.number < 1:
        raise ValueError("-n must be at least 1")
    if args.frameworks is not None and args.frameworks < 1:
        raise ValueError("--frameworks must be at least 1")
    (name, cell, reduce_basis), = _cells(args, parent)
    problem = _problem(args, cell)
    frame_parent, deferred = framework_parent(parent, random_species)
    frame_cell = build_supercell(frame_parent, cell.matrix)

    def about_framework(rule):
        return not {rule[0], *rule[1].split("+")} & random_species

    frame = build_problem(
        frame_cell,
        [r for r in parse_min_distances(args.min_distance) if about_framework(r)],
        [r for r in parse_coordination(args.coordination) if about_framework(r)],
        args.allow_rounding)

    writer = _Writer(args, ["cell", "framework", "framework_degeneracy",
                            "degeneracy", "weight"]
                     + (["ewald_eV"] if args.charges else []))
    exhaustive = subset_of_all = False
    if not frame.n:
        frameworks = [(np.zeros(0, np.int8), 1)]
        exhaustive = True
    else:
        expected = count_inequivalent(plain(frame))
        print(f"framework (all but {', '.join(sorted(random_species))}): "
              f"{expected:,} inequivalent")
        if expected <= args.limit:
            directory = os.path.join(writer.directory, "engine")
            cif = args.cif
            if args.engine == "shry":
                os.makedirs(directory, exist_ok=True)
                cif = _random_cif(args, random_species, directory)
            found = complete_set(
                frame, args.engine, _with_cif(args, cif),
                None if args.volume is not None else _scaling_of(args),
                directory, expected)
            frameworks = [(x, degeneracy_of(frame, x)) for x in found]
            exhaustive = True
            if args.frameworks is not None and args.frameworks < len(frameworks):
                # Uniform choice; the weight column keeps their sizes.
                chosen = np.random.default_rng(args.seed).choice(
                    len(frameworks), args.frameworks, replace=False)
                frameworks = [frameworks[i] for i in sorted(chosen)]
                subset_of_all = True
        else:
            if args.frameworks is None:
                raise ValueError(
                    f"{expected:,} frameworks, more than --limit "
                    f"{args.limit:,}; say how many to draw with --frameworks")
            drawn = sample_configurations(frame, args.frameworks, args.seed)
            frameworks = drawn.configurations
            print(f"frameworks drawn by: {drawn.method}")
    if not frameworks:
        raise ValueError("no framework satisfies the rules")

    slot_of = {int(p): k for k, p in enumerate(problem.active)}
    fixed_slots = np.array([slot_of[int(p)] for p in frame.active], int)
    random_orbits = [i for i, o in enumerate(parent.disordered_orbits)
                     if o in deferred]
    total_weight = sum(g for _, g in frameworks)
    for number, (labels, frame_degeneracy) in enumerate(frameworks, 1):
        base = np.zeros(problem.n, np.int8)
        base[fixed_slots] = [problem.species.index(frame.species[v])
                             for v in labels]
        keeps = (base[problem.permutations][:, fixed_slots]
                 == base[fixed_slots]).all(axis=1)
        inside = replace(
            problem, base=base,
            orbit_slots=[problem.orbit_slots[i] for i in random_orbits],
            counts=[problem.counts[i] for i in random_orbits],
            permutations=problem.permutations[keeps])
        result = sample_configurations(inside, args.number, args.seed + number)
        # Listed frameworks are weighted by size. Frameworks from the random
        # sampler were already drawn in proportion to size.
        share = (frame_degeneracy / total_weight
                 if exhaustive or subset_of_all else 1 / len(frameworks))
        found = [x for x, _ in result.configurations]
        for (x, degeneracy), extra in zip(result.configurations,
                                          energies(args, problem, found)):
            writer.add(problem, x, reduce_basis, cell=name, framework=number,
                       framework_degeneracy=frame_degeneracy,
                       degeneracy=degeneracy,
                       weight=f"{share / len(found):.8g}", **extra)
    print(f"{len(frameworks)} framework(s) "
          f"({'all' if exhaustive and not subset_of_all else 'random subset'}), "
          f"up to {args.number} fillings each")
    if problem.constrained:
        print("[NOTE] weights ignore that the rules may allow more fillings in "
              "one framework than in another")
    writer.close(parent, engine=args.engine, frameworks=len(frameworks),
                 all_frameworks=exhaustive and not subset_of_all)


def _with_cif(args, cif):
    """``args`` with another input CIF."""
    return argparse.Namespace(**{**vars(args), "cif": cif})
