"""``xtalkit order``: turn a disordered CIF into ordered structures."""

from __future__ import annotations

import csv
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
        help="Order a disordered CIF: check, count, list, sample, lowest",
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
    hybrid = command("hybrid", "Enumerate the framework disorder and sample "
                               "the rest (e.g. Li) inside each framework")
    export = command("export", "Write enumlib or SHRY input to run by hand")
    screen = command("screen", "Check structures made by enumlib, SHRY or "
                               "by hand; remove duplicates, apply rules")
    crosscheck = command("crosscheck", "Compare native, enumlib and SHRY")
    screen.add_argument("paths", nargs="+",
                        help="structure files or engine output directories")

    for p in (count, listing, sample, lowest, hybrid, export, screen,
              crosscheck):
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
    for p in (listing, sample, lowest, hybrid, screen):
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
    for p in (sample, lowest):
        p.add_argument("--jobs", type=int, default=1,
                       help="processes to use (0 = every core; default 1)")
    lowest.add_argument("--charges", nargs="+", required=True,
                        help="e.g. Li:1 P:5 S:-2 Cl:-1")
    lowest.add_argument("--keep", type=int, default=10,
                        help="number of low-energy structures (default: 10)")
    lowest.add_argument("--steps", type=int, default=None,
                        help="swaps per restart (default: 1000 per disordered "
                             "position, at least 20000)")
    lowest.add_argument("--restarts", type=int, default=32,
                        help="independent searches run together (default: 32)")
    lowest.add_argument("--seed", type=int, default=0)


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


def _sample(args, parent) -> None:
    from xtalkit.disorder.parallel import sample_parallel
    from xtalkit.disorder.sampling import sample_configurations

    (name, cell, reduce_basis), = _cells(args, parent)
    problem = _problem(args, cell)
    workers = worker_count(args.jobs)
    writer = _Writer(args, ["cell", "degeneracy"])
    bar = Progress("抽样", args.number)
    if workers == 1:
        result = sample_configurations(problem, args.number, args.seed,
                                       progress=bar.update)
        method = result.method
        bar = Progress("写结构文件", len(result.configurations))
        for labels, degeneracy in result.configurations:
            writer.add(problem, labels, reduce_basis, cell=name,
                       degeneracy=degeneracy)
            bar.update(len(writer.rows))
    else:
        # Written as they arrive, so an interrupted run keeps what it made.
        used = []
        for labels, degeneracy, method in sample_parallel(
                problem, args.number, args.seed, workers):
            writer.add(problem, labels, reduce_basis, cell=name,
                       degeneracy=degeneracy)
            if method not in used:
                used.append(method)
            bar.update(len(writer.rows))
        method = " / ".join(used)
    if len(writer.rows) < args.number:
        print(f"[WARN] only {len(writer.rows)} distinct configuration(s) found")
    print(f"method: {method}")
    writer.close(parent, method=method)


def _lowest(args, parent) -> None:
    from xtalkit.disorder.energy import EwaldModel, anneal, parse_charges
    from xtalkit.disorder.parallel import anneal_parallel

    (name, cell, reduce_basis), = _cells(args, parent)
    problem = _problem(args, cell)
    model = EwaldModel(problem, parse_charges(args.charges))
    minima: list[float] = []
    workers = worker_count(args.jobs)
    steps = args.steps
    if steps is None:
        steps = max(20_000, 1000 * problem.n)
    if args.keep < 1 or steps < 1 or args.restarts < 1:
        raise ValueError("keep, steps and restarts must be at least 1")
    bar = Progress("模拟退火（步数）", steps)
    if workers == 1:
        found = anneal(problem, model, keep=args.keep, steps=steps,
                       restarts=args.restarts, seed=args.seed,
                       restart_minima=minima, progress=bar.update)
    else:
        found = anneal_parallel(problem, model, args.keep, steps,
                                args.restarts, args.seed, workers,
                                progress=bar.update, restart_minima=minima)
        bar.update(steps)
    hits = sum(value - found[0][0] < 1e-4 for value in minima)
    print(f"lowest energy reached by {hits} of {len(minima)} restarts")
    if hits < 2:
        print("[WARN] only one search reached this energy; a lower one may "
              "exist. Rerun with another --seed or a larger --steps and compare")
    writer = _Writer(args, ["cell", "ewald_eV", "relative_eV", "degeneracy",
                            "restart"])
    for energy, labels, degeneracy, restart in found:
        writer.add(problem, labels, reduce_basis, cell=name, ewald_eV=f"{energy:.6f}",
                   relative_eV=f"{energy - found[0][0]:.6f}",
                   degeneracy=degeneracy, restart=restart + 1)
    print("Ewald point-charge energies are for screening only; relax the "
          "candidates with DFT or a potential.")
    writer.close(parent, search="simulated annealing, not proven optimal",
                 restart_minima_eV=[round(v, 6) for v in minima])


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

            {"count": _count, "sample": _sample, "lowest": _lowest,
             "list": workflow.run_list, "export": workflow.run_export,
             "screen": workflow.run_screen, "hybrid": workflow.run_hybrid,
             "crosscheck": workflow.run_crosscheck,
             }[args.order_command](args, parent)
        return 0
    except (ValueError, RuntimeError, OSError) as exc:
        print(f"[ERR] {exc}", file=sys.stderr)
        return 1
