"""``xtalkit order``: turn a disordered CIF into ordered structures."""

from __future__ import annotations

import argparse
import csv
import heapq
import json
import os
import sys

import numpy as np

from xtalkit import __version__
from xtalkit.enumeration.manifest import sha256_file, write_json
from xtalkit.enumeration.shry_backend import validate_scaling_matrix
from xtalkit.progress import Progress, worker_count

_MAX_PAIR_TABLE = 6000  # positions x species, bounds the distance-rule table
_OVERLAP = 1.0  # Å; closer than this two atoms cannot both be there


def add_parser(sub, path_type) -> None:
    order = sub.add_parser(
        "order",
        help="Order a disordered CIF: check, count, list, sample, lowest, "
             "converge",
        description="Turn partial occupancies into ordered structures. Start "
                    "with: xtalkit order check your.cif",
    )
    commands = order.add_subparsers(dest="order_command", required=True)

    def command(name, help_text):
        p = commands.add_parser(name, help=help_text, description=help_text)
        p.add_argument("cif", type=path_type, help="disordered CIF")
        p.add_argument("--symprec", type=float, default=0.01,
                       help="symmetry tolerance in Å (default: 0.01)")
        p.set_defaults(func=run)
        return p

    check = command("check", "Explain the disorder and suggest cell sizes")
    check.add_argument("--charges", nargs="+", help="e.g. Li:1 P:5 S:-2 Cl:-1")
    count = command("count", "Exact number of inequivalent configurations")
    listing = command("list", "Write every inequivalent configuration")
    sample = command("sample", "Write random inequivalent configurations")
    lowest = command("lowest", "Search for low point-charge (Ewald) energy")
    converge = command("converge", "Repeat the `order lowest` search with more "
                                   "seeds and steps until its energy converges")
    compare_help = ("Compare finished `order lowest` runs and judge whether "
                    "they converged")
    compare = commands.add_parser("compare", help=compare_help,
                                  description=compare_help)
    compare.add_argument("directories", nargs="+", type=path_type,
                         help="output directories of `order lowest`")
    compare.set_defaults(func=_compare)
    for p in (converge, compare):
        p.add_argument("--tolerance", type=float, default=1.0,
                       help="largest energy difference accepted as converged, "
                            "in meV/atom (default: 1)")
    top = command("top", "Rebuild the lowest distinct-energy structures of an "
                         "`order lowest` run")
    top.add_argument("--from", dest="source", type=path_type, required=True,
                     help="output directory of that `order lowest` run")
    top.add_argument("-n", "--number", type=int, default=10,
                     help="different energies to write (default: 10)")
    top.add_argument("-o", "--output", type=path_type, required=True,
                     help="new or empty output directory")
    top.add_argument("--format", choices=["vasp", "cif"], default="vasp")
    top.add_argument("--jobs", type=int, default=1,
                     help="processes to use (0 = every core; default 1)")
    top.add_argument("--verify", type=int, default=3,
                     help="recheck this many energies with pymatgen "
                          "(default 3; 0 to skip)")
    hybrid = command("hybrid", "Enumerate the framework disorder and sample "
                               "the rest (e.g. Li) inside each framework")
    export = command("export", "Write enumlib or SHRY input to run by hand")
    screen = command("screen", "Check structures made by enumlib, SHRY or "
                               "by hand; remove duplicates, apply rules")
    crosscheck = command("crosscheck", "Compare native, enumlib and SHRY")
    goac = command("goac", "Optimise with an external GOAC checkout and check "
                           "its structures")
    screen.add_argument("paths", nargs="+",
                        help="structure files or engine output directories")

    for p in (count, listing, sample, lowest, converge, hybrid, export, screen,
              crosscheck, goac):
        size = p.add_mutually_exclusive_group()
        size.add_argument("--supercell", nargs="+", metavar="N",
                          help="3 or 9 integers, multiples of YOUR cell "
                               "(default: 1 1 1)")
        if p in (count, listing):
            size.add_argument("--volume", metavar="N or A-B",
                              help="all cell shapes made of N primitive cells")
        else:
            size.add_argument("--volume", metavar="N", type=int,
                              help="the most compact cell of N primitive cells")
        p.add_argument("--allow-rounding", action="store_true",
                       help="round atom counts that are not whole "
                            "(changes the composition)")
    for p in (listing, sample, lowest, converge, hybrid, screen, goac):
        p.add_argument("--min-distance", action="append", metavar="A-B:D",
                       help="never place A and B closer than D Å (repeatable)")
        p.add_argument("--coordination", action="append", metavar="A-B:R:N",
                       help="every A has N (or LO-HI) B neighbours within R Å; "
                            "B can be a sum such as S+O (repeatable)")
        p.add_argument("-o", "--output", type=path_type, required=True,
                       help="new or empty output directory")
        p.add_argument("--format", choices=["vasp", "cif"], default="vasp")
    listing.add_argument("--limit", type=int, default=10_000,
                         help="refuse to write more than this (default: 10000)")
    for p in (listing, hybrid, export):
        p.add_argument("--engine", choices=["native", "enumlib", "shry"],
                       default="enumlib" if p is export else "native",
                       help="which program enumerates (default: %(default)s)")
    for p in (listing, hybrid, screen):
        p.add_argument("--charges", nargs="+",
                       help="add Ewald energies, e.g. Li:1 P:5 S:-2 Cl:-1")
    for p in (listing, hybrid, crosscheck):
        p.add_argument("--timeout", type=float, default=600,
                       help="seconds allowed for enum.x / SHRY (default: 600)")
    crosscheck.add_argument("--limit", type=int, default=10_000)
    export.add_argument("--limit", type=int, default=100_000,
                        help="refuse cells with more structures than this "
                             "(default: 100000)")
    export.add_argument("-o", "--output", type=path_type, required=True,
                        help="new or empty directory for the input files")
    hybrid.add_argument("--limit", type=int, default=2000,
                        help="enumerate all frameworks up to this many "
                             "(default: 2000)")
    hybrid.add_argument("--random", default="Li",
                        help="species placed at random, comma separated "
                             "(default: Li); the others are enumerated")
    hybrid.add_argument("--frameworks", type=int,
                        help="use only this many frameworks, drawn at random")
    hybrid.add_argument("-n", "--number", type=int, default=5,
                        help="random fillings per framework (default: 5)")
    hybrid.add_argument("--seed", type=int, default=0)
    listing.add_argument("--pick", type=int,
                         help="write only N structures drawn from the complete list")
    listing.add_argument("--seed", type=int, default=0)
    sample.add_argument("-n", "--number", type=int, default=20)
    sample.add_argument("--seed", type=int, default=0)
    for p in (sample, lowest, converge):
        p.add_argument("--jobs", type=int, default=1,
                       help="processes to use (0 = every core; default 1); "
                            "does not change the result")
    sample.add_argument("--charges", nargs="+",
                        help="score every sample with these formal charges and "
                             "write only the lowest, e.g. Li:1 P:5 S:-2 Cl:-1")
    sample.add_argument("--keep", type=int, default=100,
                        help="with --charges: structures to write (default 100)")
    for p in (sample, lowest, converge):
        p.add_argument("--verify", type=int, default=3,
                       help="recheck this many kept energies with pymatgen "
                            "(default 3; 0 to skip)")
    for p in (lowest, converge):
        p.add_argument("--charges", nargs="+", required=True,
                       help="e.g. Li:1 P:5 S:-2 Cl:-1")
        p.add_argument("--keep", type=int, default=10,
                       help="number of low-energy structures (default: 10)")
        p.add_argument("--restarts", type=int, default=32,
                       help="independent chains per seed (default: 32)")
        p.add_argument("--seed", type=int, default=0,
                       help="random seed; converge starts from this one "
                            "(default: 0)")
    converge.add_argument("--steps", type=int, default=None,
                          help="swaps per chain to start with (default: 1000 "
                               "per disordered position, at least 20000)")
    converge.add_argument("--factor", type=float, default=3.0,
                          help="multiply the steps by this each time "
                               "(default: 3)")
    converge.add_argument("--max-steps", type=int, default=None,
                          help="stop here even if not converged (default: 100 "
                               "times the first)")
    converge.add_argument("--seeds", type=int, default=3,
                          help="seeds compared at every number of steps "
                               "(default: 3)")
    lowest.add_argument("--steps", type=int, default=None,
                        help="swaps per restart (default: 1000 per disordered "
                             "position, at least 20000)")
    goac.add_argument("--goac-dir", type=path_type, required=True,
                      help="your compiled clone of GOAC")
    goac.add_argument("--charges", nargs="+", required=True,
                      help="e.g. Li:1 P:5 S:-2 Cl:-1")
    goac.add_argument("--solver", default="random-sa",
                      help="GOAC solver (default: %(default)s)")
    goac.add_argument("-n", "--number", type=int, default=8,
                      help="independent GOAC runs / solutions (default: 8)")
    goac.add_argument("--goac-options", type=path_type,
                      help="solver option file passed to GOAC -y")
    goac.add_argument("--goac-python",
                      help="Python that GOAC was compiled for "
                           "(default: the one running xtalkit)")
    goac.add_argument("--jobs", type=int, default=0,
                      help="OpenMP threads for GOAC (0 = leave to GOAC)")


def _volumes(text: str) -> list[int]:
    low, _, high = text.partition("-")
    try:
        first, last = int(low), int(high or low)
    except ValueError as exc:
        raise ValueError(f"bad --volume {text!r}; expected 4 or 1-4") from exc
    if not 1 <= first <= last:
        raise ValueError("--volume must be a positive number or range")
    return list(range(first, last + 1))


def _scaling(tokens) -> list[list[int]]:
    if not tokens:
        return [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    try:
        values = [int(v) for v in tokens]
    except ValueError as exc:
        raise ValueError("--supercell takes integers") from exc
    if len(values) == 3:
        return validate_scaling_matrix(np.diag(values).tolist())
    if len(values) == 9:
        return validate_scaling_matrix([values[0:3], values[3:6], values[6:9]])
    raise ValueError("--supercell takes 3 or 9 integers")


def _cells(args, parent):
    """Yield ``(description, supercell, shape_mode)`` for the requested size."""
    from xtalkit.disorder.output import compact_basis
    from xtalkit.disorder.problem import integer_counts
    from xtalkit.disorder.supercell import (
        build_supercell,
        inequivalent_shapes,
        matrix_from_input,
    )

    if getattr(args, "volume", None) is None:
        scaling = _scaling(args.supercell)
        yield (f"supercell {scaling}",
               build_supercell(parent, matrix_from_input(parent, scaling)), False)
        return
    if args.order_command not in ("count", "list"):
        from xtalkit.disorder.problem import shortest_translation

        if args.volume < 1:
            raise ValueError("--volume must be at least 1")
        h = max(inequivalent_shapes(parent, args.volume),
                key=lambda m: shortest_translation(
                    compact_basis(m.T @ parent.lattice)[0]))
        cell = build_supercell(parent, h)
        lengths = np.linalg.norm(compact_basis(cell.lattice)[0], axis=1)
        print("cell vectors: " + " x ".join(f"{v:.2f}" for v in lengths) + " Å")
        yield f"size {args.volume}", cell, True
        return
    usable = []
    for volume in _volumes(args.volume):
        try:
            integer_counts(parent, volume, args.allow_rounding)
        except ValueError as exc:
            print(f"[skip] size {volume}: {exc}")
            continue
        usable.append(volume)
    if not usable:
        raise ValueError("no requested size gives whole atoms; see `order check`")
    for volume in usable:
        for number, h in enumerate(inequivalent_shapes(parent, volume), 1):
            yield (f"size {volume} shape {number}",
                   build_supercell(parent, h), True)


def _problem(args, cell):
    from xtalkit.disorder.problem import (
        build_problem,
        parse_coordination,
        parse_min_distances,
    )

    distances = parse_min_distances(getattr(args, "min_distance", None))
    coordination = parse_coordination(getattr(args, "coordination", None))
    if distances:
        species = {s for o in cell.parent.orbits for s in o["species"]}
        active = sum(int(o["size"]) for o in cell.parent.orbits
                     if len(o["species"]) > 1) * cell.volume
        if active * len(species) > _MAX_PAIR_TABLE:
            raise ValueError("cell too large for --min-distance")
    problem = build_problem(cell, distances, coordination, args.allow_rounding)
    if not problem.n:
        raise ValueError("this CIF has no disordered site; nothing to order")
    if args.order_command != "count":
        from xtalkit.disorder.report import close_pairs

        if not distances:
            for a, b, d in close_pairs(cell.parent):
                if d < _OVERLAP:
                    print(f"[WARN] {a} and {b} have positions {d:.2f} Å apart and "
                          "nothing stops both being filled; add --min-distance")
    if problem.changes:
        for change in problem.changes:
            print(f"[WARN] composition changed by rounding: {change}")
        print("[WARN] check that the rounded cell is charge neutral "
              "(`xtalkit order check --charges ...` lists rounded cells)")
    return problem


class _Writer:
    def __init__(self, args, columns):
        from xtalkit.disorder.output import new_directory

        self.args = args
        self.directory = new_directory(args.output)
        self.stem = os.path.splitext(os.path.basename(args.cif))[0]
        self.columns = ["file", *columns]
        self.rows: list[dict] = []

    def add(self, problem, labels, reduce_basis=False, **values) -> None:
        from xtalkit.disorder.output import formula, occupants, write_structure

        atoms = occupants(problem, labels)
        ext = self.args.format
        name = f"{self.stem}_{formula(atoms)}_{len(self.rows) + 1:05d}.{ext}"
        write_structure(os.path.join(self.directory, name), problem.cell.lattice,
                        atoms, ext, name, reduce_basis)
        self.rows.append({"file": name, **values})

    def close(self, parent, **details) -> None:
        with open(os.path.join(self.directory, "summary.csv"), "w",
                  newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=self.columns)
            writer.writeheader()
            writer.writerows(self.rows)
        settings = {k: v for k, v in vars(self.args).items()
                    if k not in ("func", "command")}
        write_json(os.path.join(self.directory, "manifest.json"), {
            "xtalkit_version": __version__,
            "input_sha256": sha256_file(self.args.cif),
            "parent_spacegroup": parent.spacegroup,
            "arguments": settings,
            "written": len(self.rows),
            **details,
        })
        print(f"[OK] {len(self.rows)} structure(s) in {self.directory}/ "
              "(table: summary.csv)")


def _count(args, parent) -> None:
    from xtalkit.disorder.counting import count_inequivalent

    total = 0
    for name, cell, _ in _cells(args, parent):
        problem = _problem(args, cell)
        number = count_inequivalent(problem)
        total += number
        print(f"{name}: {number:,} inequivalent "
              f"({problem.raw_count():,} before symmetry)")
    if args.volume is not None:
        print(f"sum over shapes: {total:,} (structures that repeat a smaller "
              "cell are included here; `order list` leaves them out)")


def _convergence_points(total: int) -> list[int]:
    points = [m * 10**e for e in range(2, 10) for m in (1, 3)]
    return [p for p in points if p < total] + [total]


def _verify(args, problem, writer, kept) -> None:
    """Check the kept structures with code independent of the fast kernels."""
    from pymatgen.core import Structure

    from xtalkit.disorder.energy import parse_charges
    from xtalkit.ewald import compute_ewald_energy

    broken = sum(not problem.is_allowed(labels) for _, labels in kept)
    if broken:
        raise RuntimeError(f"internal error: {broken} kept structure(s) break "
                           "the rules; please report this")
    number = min(args.verify, len(kept))
    if not number:
        return
    worst = 0.0
    for (energy, _), row in zip(kept[:number], writer.rows):
        structure = Structure.from_file(os.path.join(writer.directory, row["file"]))
        other = compute_ewald_energy(structure, charges=parse_charges(args.charges))
        worst = max(worst, abs(other - energy))
    if worst > 1e-3:
        raise RuntimeError(f"internal error: energies differ from pymatgen by "
                           f"{worst:.4f} eV; please report this")
    print(f"[核对] 前 {number} 个结构用 pymatgen 重算，最大偏差 {worst:.1e} eV；"
          f"保留的 {len(kept)} 个结构都满足规则")


def _sample(args, parent) -> None:
    from xtalkit.disorder.energy import EwaldModel, parse_charges
    from xtalkit.disorder.generate import degeneracy_of
    from xtalkit.disorder.parallel import Prepared, sample_blocks

    (name, cell, reduce_basis), = _cells(args, parent)
    problem = _problem(args, cell)
    model = (EwaldModel(problem, parse_charges(args.charges))
             if args.charges else None)
    if args.keep < 1 or args.verify < 0:
        raise ValueError("--keep must be at least 1 and --verify at least 0")
    workers = worker_count(args.jobs)
    writer = _Writer(args, ["cell", "degeneracy"] if model is None else
                     ["cell", "ewald_eV", "relative_eV", "degeneracy", "sample"])
    bar = Progress("抽样" if model is None else "抽样并计算静电能", args.number)
    used: list[str] = []
    energies: list[float] = []
    heap: list = []  # the lowest --keep, as (-energy, -sample, labels)
    for count, (labels, energy, method) in enumerate(sample_blocks(
            Prepared(problem, model), args.number, args.seed, workers), 1):
        if method not in used:
            used.append(method)
        if model is None:
            writer.add(problem, labels, reduce_basis, cell=name,
                       degeneracy=degeneracy_of(problem, labels))
        else:
            energies.append(energy)
            entry = (-energy, -count, labels.copy())
            if len(heap) < args.keep:
                heapq.heappush(heap, entry)
            elif entry[0] > heap[0][0]:
                heapq.heapreplace(heap, entry)
        bar.update(count)
    total = len(writer.rows) if model is None else len(energies)
    if total < args.number:
        print(f"[WARN] only {total} distinct configuration(s) found")
    method = " / ".join(used)
    print(f"method: {method}")
    details = {"method": method, "sampled": total}
    if model is not None:
        ranked = sorted(heap, reverse=True)
        kept = [(-e, labels) for e, _, labels in ranked]
        for (energy, labels), (_, count, _) in zip(kept, ranked):
            writer.add(problem, labels, reduce_basis, cell=name,
                       ewald_eV=f"{energy:.6f}",
                       relative_eV=f"{energy - kept[0][0]:.6f}",
                       degeneracy=degeneracy_of(problem, labels), sample=-count)
        _verify(args, problem, writer, kept)
        lowest = np.minimum.accumulate(energies)
        table = [(n, float(lowest[n - 1])) for n in _convergence_points(total)]
        print("\n收敛情况（前 N 个样本中的最低静电能）:")
        print(f"  {'N':>10}  最低静电能 (eV)")
        for n, value in table:
            print(f"  {n:>10}  {value:.3f}")
        last = int(np.argmin(energies)) + 1
        print(f"最低值在第 {last} 个样本出现（共 {total} 个）。曲线走平只说明继续"
              "随机抽难有收获，不代表达到全局最低；找更低的用 `order lowest`。\n")
        for filename, header, rows in (
                ("energies.csv", "sample,ewald_eV",
                 ((i, f"{v:.6f}") for i, v in enumerate(energies, 1))),
                ("convergence.csv", "samples,lowest_eV",
                 ((n, f"{v:.6f}") for n, v in table))):
            with open(os.path.join(writer.directory, filename), "w",
                      newline="", encoding="utf-8") as handle:
                handle.write(header + "\n")
                csv.writer(handle).writerows(rows)
    writer.close(parent, **details)


def _lowest(args, parent) -> None:
    from xtalkit.disorder.energy import (
        EwaldModel,
        anneal,
        default_steps,
        parse_charges,
    )
    from xtalkit.disorder.output import occupants

    (name, cell, reduce_basis), = _cells(args, parent)
    problem = _problem(args, cell)
    model = EwaldModel(problem, parse_charges(args.charges))
    minima: list[float] = []
    workers = worker_count(args.jobs)
    bar = Progress("模拟退火（搜索链）", args.restarts)
    found = anneal(problem, model, keep=args.keep, steps=args.steps,
                   restarts=args.restarts, seed=args.seed,
                   restart_minima=minima, progress=bar.update, workers=workers)
    hits = sum(value - found[0][0] < 1e-4 for value in minima)
    print(f"lowest energy reached by {hits} of {len(minima)} restarts")
    if hits < 2:
        print("[WARN] only one search reached this energy; a lower one may "
              "exist. `xtalkit order converge` repeats the search with more "
              "steps and seeds until the energy settles")
    writer = _Writer(args, ["cell", "ewald_eV", "relative_eV", "degeneracy",
                            "restart"])
    for energy, labels, degeneracy, restart in found:
        writer.add(problem, labels, reduce_basis, cell=name, ewald_eV=f"{energy:.6f}",
                   relative_eV=f"{energy - found[0][0]:.6f}",
                   degeneracy=degeneracy, restart=restart + 1)
    _verify(args, problem, writer, [(e, labels) for e, labels, _, _ in found])
    print(f"最低静电能: {found[0][0]:.3f} eV")
    print("Ewald point-charge energies are for screening only; relax the "
          "candidates with DFT or a potential.")
    writer.close(parent, search="simulated annealing, not proven optimal",
                 steps=args.steps or default_steps(problem),
                 atoms=len(occupants(problem, found[0][1])),
                 restart_minima_eV=[round(v, 6) for v in minima])


def _top(args, parent) -> None:
    """One structure for each of the lowest distinct minima of an earlier search.

    Every restart has its own seed, so only the wanted ones are run again.
    """
    from xtalkit.disorder.energy import EwaldModel, default_steps, parse_charges
    from xtalkit.disorder.generate import degeneracy_of
    from xtalkit.disorder.parallel import Prepared, anneal_chains, child_seed

    path = os.path.join(args.source, "manifest.json")
    with open(path, encoding="utf-8") as handle:
        manifest = json.load(handle)
    minima = manifest.get("restart_minima_eV")
    if not minima:
        raise ValueError(f"{path} was not written by `order lowest`")
    if manifest["input_sha256"] != sha256_file(args.cif):
        raise ValueError("this is not the CIF that the search used")
    if args.number < 1 or args.verify < 0:
        raise ValueError("--number must be at least 1 and --verify at least 0")
    old = argparse.Namespace(**{
        **manifest["arguments"], "cif": args.cif, "output": args.output,
        "format": args.format, "verify": args.verify})

    chosen: list[int] = []
    for k in sorted(range(len(minima)), key=minima.__getitem__):
        if not chosen or minima[k] - minima[chosen[-1]] > 1e-4:
            chosen.append(k)
        if len(chosen) == args.number:
            break

    (name, cell, reduce_basis), = _cells(old, parent)
    problem = _problem(old, cell)
    model = EwaldModel(problem, parse_charges(old.charges))
    writer = _Writer(old, ["cell", "ewald_eV", "relative_eV", "degeneracy",
                           "restart"])
    bar = Progress("重放搜索链", len(chosen))
    chains = anneal_chains(
        Prepared(problem, model), 1, old.steps or default_steps(problem),
        [child_seed(old.seed, k) for k in chosen], 2.0, 0.02,
        worker_count(args.jobs))
    kept = []
    for done, (k, (energies, states)) in enumerate(zip(chosen, chains), 1):
        if abs(float(energies[0]) - minima[k]) > 1e-4:
            raise RuntimeError(
                f"restart {k + 1} gave {float(energies[0]):.6f} eV, the search "
                f"recorded {minima[k]:.6f} eV; run `order top` with the same "
                "xtalkit version and machine as the search")
        kept.append((model.energy(states[0]), states[0]))
        bar.update(done)
    for k, (energy, labels) in zip(chosen, kept):
        writer.add(problem, labels, reduce_basis, cell=name,
                   ewald_eV=f"{energy:.6f}",
                   relative_eV=f"{energy - kept[0][0]:.6f}",
                   degeneracy=degeneracy_of(problem, labels), restart=k + 1)
    _verify(old, problem, writer, kept)
    if len(kept) < args.number:
        print(f"[WARN] the search only has {len(kept)} different energies")
    writer.close(parent, search="replayed simulated annealing, not proven optimal",
                 source=os.path.abspath(args.source))


def _compare(args) -> int:
    from xtalkit.disorder.convergence import run_compare

    try:
        run_compare(args)
        return 0
    except (ValueError, RuntimeError, OSError) as exc:
        print(f"[ERR] {exc}", file=sys.stderr)
        return 1


def run(args) -> int:
    try:
        from xtalkit.disorder.model import load_parent

        try:
            import pymatgen  # noqa: F401
            import spglib  # noqa: F401
        except ImportError as exc:
            raise RuntimeError("install the optional dependencies: "
                               "uv sync --extra enumerate") from exc
        output = getattr(args, "output", None)
        if output and os.path.isdir(output) and os.listdir(output):
            raise FileExistsError(f"output directory is not empty: {output}")
        parent = load_parent(args.cif, args.symprec)
        if args.order_command == "check":
            from xtalkit.disorder.energy import parse_charges
            from xtalkit.disorder.report import describe

            print(describe(parent, parse_charges(args.charges)))
        else:
            from xtalkit.disorder import workflow
            from xtalkit.disorder.convergence import run_converge
            from xtalkit.disorder.goac import run_goac

            {"count": _count, "sample": _sample, "lowest": _lowest,
             "top": _top, "converge": run_converge,
             "goac": run_goac,
             "list": workflow.run_list, "export": workflow.run_export,
             "screen": workflow.run_screen, "hybrid": workflow.run_hybrid,
             "crosscheck": workflow.run_crosscheck,
             }[args.order_command](args, parent)
        return 0
    except (ValueError, RuntimeError, OSError) as exc:
        print(f"[ERR] {exc}", file=sys.stderr)
        return 1
