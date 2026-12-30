"""Has the low-energy search converged?

``order converge`` repeats the annealing of ``order lowest`` with several seeds
and more and more steps; ``order compare`` applies the same test to finished
``order lowest`` runs. Both ask two questions, in energy per atom:

* seeds: do independent groups of chains agree at the largest number of steps?
* steps: did the energy stay put over the last two increases of the steps? One
  increase is not enough: the search is random and can stall once by chance.

Passing both means the search is reproducible, not that the global minimum was
found.
"""

from __future__ import annotations

import csv
import json
import os
from dataclasses import dataclass

SAME_ENERGY = 1e-4  # eV; chains this close are taken to have met the same energy
LEVELS = 3  # numbers of steps over which the energy must stay put


@dataclass
class Run:
    """One group of annealing chains: the same steps, one seed."""

    steps: int
    seed: int
    minima: list[float]  # lowest energy of every chain, eV
    name: str = ""

    @property
    def lowest(self) -> float:
        return min(self.minima)


@dataclass
class Verdict:
    seed_spread: float | None  # meV/atom at the largest steps; None: not tested
    step_change: float | None  # meV/atom, range over the three largest steps
    tolerance: float

    @property
    def seeds_ok(self) -> bool:
        return self.seed_spread is not None and self.seed_spread <= self.tolerance

    @property
    def steps_ok(self) -> bool:
        return self.step_change is not None and self.step_change <= self.tolerance

    @property
    def converged(self) -> bool:
        return self.seeds_ok and self.steps_ok


def levels(runs: list[Run]) -> dict[int, list[Run]]:
    """Runs grouped by steps, fewest steps first."""
    grouped: dict[int, list[Run]] = {}
    for run in sorted(runs, key=lambda r: (r.steps, r.seed)):
        grouped.setdefault(run.steps, []).append(run)
    return grouped


def assess(runs: list[Run], atoms: int, tolerance: float) -> Verdict:
    grouped = list(levels(runs).values())
    last = [run.lowest for run in grouped[-1]]
    spread = change = None
    if len({run.seed for run in grouped[-1]}) > 1:
        spread = (max(last) - min(last)) / atoms * 1000
    if len(grouped) >= LEVELS:
        # The full range: a clearly worse result with more steps also counts.
        best = [min(run.lowest for run in group) for group in grouped[-LEVELS:]]
        change = (max(best) - min(best)) / atoms * 1000
    return Verdict(spread, change, tolerance)


def print_table(runs: list[Run], atoms: int) -> None:
    best = min(run.lowest for run in runs)
    named = any(run.name for run in runs)
    print(f"\n收敛表（{atoms} 个原子；“高出”是相对本表最低能量，按每个原子算）:")
    print(f"  {'步数':>10}  {'种子':>4}  {'最低静电能 (eV)':>12}  "
          f"{'高出 (meV/atom)':>12}  到达该最低值的链"
          + ("  文件夹" if named else ""))
    for group in levels(runs).values():
        for run in group:
            hits = sum(value - run.lowest < SAME_ENERGY for value in run.minima)
            print(f"  {run.steps:>12}  {run.seed:>6}  {run.lowest:>15.3f}  "
                  f"{(run.lowest - best) / atoms * 1000:>15.2f}  "
                  f"{hits}/{len(run.minima)}"
                  + (f"  {run.name}" if named else ""))


def print_verdict(verdict: Verdict) -> None:
    def line(label, value, ok, missing):
        if value is None:
            print(f"  [未检验] {label}: {missing}")
        else:
            print(f"  [{'通过' if ok else '未通过'}] {label}: {value:.2f} meV/atom")

    print(f"\n收敛判断（阈值 {verdict.tolerance:g} meV/atom）:")
    line("最大步数下，不同种子的最低能量之差", verdict.seed_spread,
         verdict.seeds_ok, "最大步数下至少要有两个不同的种子")
    line("最后两次加大步数，最低能量的变化", verdict.step_change,
         verdict.steps_ok, "至少要有三种步数")
    if verdict.converged:
        print("[OK] 已收敛：结果可重复。这不证明它是全局最低。")
    elif (verdict.seeds_ok or verdict.seed_spread is None) and (
            verdict.steps_ok or verdict.step_change is None):
        print("[WARN] 数据不够，还不能判断是否收敛")
    else:
        print("[WARN] 未收敛：继续加大步数")


def write_table(path: str, runs: list[Run], atoms: int) -> None:
    best = min(run.lowest for run in runs)
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["steps", "seed", "chains", "lowest_eV",
                         "above_best_meV_per_atom", "chains_at_lowest"])
        for group in levels(runs).values():
            for run in group:
                writer.writerow([
                    run.steps, run.seed, len(run.minima), f"{run.lowest:.6f}",
                    f"{(run.lowest - best) / atoms * 1000:.4f}",
                    sum(v - run.lowest < SAME_ENERGY for v in run.minima)])


def write_plot(path: str, runs: list[Run], atoms: int, tolerance: float) -> bool:
    """Lowest energy against steps; False if matplotlib is not installed."""
    try:
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.figure import Figure
    except ImportError:
        return False
    best = min(run.lowest for run in runs)

    def above(energy):
        return (energy - best) / atoms * 1000

    figure = Figure(figsize=(5.2, 3.8), dpi=200, layout="constrained")
    FigureCanvasAgg(figure)
    axes = figure.add_subplot()
    axes.axhspan(0, tolerance, color="#dbe9f8", lw=0,
                 label=f"within {tolerance:g} meV/atom of the lowest")
    axes.scatter([r.steps for r in runs], [above(r.lowest) for r in runs],
                 s=30, facecolor="white", edgecolor="#2f6db5", linewidth=1.3,
                 zorder=3, label="one seed (lowest of its chains)")
    grouped = levels(runs)
    axes.plot(list(grouped), [above(min(r.lowest for r in g))
                              for g in grouped.values()],
              color="#173f73", lw=1.6, zorder=2, label="lowest of all seeds")
    axes.set_xscale("log")
    axes.set_xlabel("Annealing steps per chain")
    axes.set_ylabel("Ewald energy above lowest (meV/atom)")
    axes.spines[["top", "right"]].set_visible(False)
    axes.legend(frameon=False, fontsize=8)
    figure.savefig(path)
    return True


# ---------------------------------------------------------- order converge

def step_schedule(first: int, factor: float, largest: int) -> list[int]:
    """``first``, times ``factor`` each time, never above ``largest``.

    The last one is not cut to ``largest``: a small final increase would hardly
    change the energy and look like convergence.
    """
    steps = [first]
    while round(first * factor ** len(steps)) <= largest:
        steps.append(int(round(first * factor ** len(steps))))
    return steps


def run_converge(args, parent) -> None:
    from xtalkit.disorder.cli import _cells, _problem, _verify, _Writer
    from xtalkit.disorder.energy import (
        EwaldModel,
        anneal,
        default_steps,
        parse_charges,
    )
    from xtalkit.disorder.output import occupants
    from xtalkit.progress import Progress, worker_count

    if args.seeds < 2:
        raise ValueError("--seeds must be at least 2")
    if args.tolerance <= 0 or args.factor <= 1:
        raise ValueError("--tolerance must be positive and --factor above 1")
    if args.keep < 1 or args.restarts < 1 or args.verify < 0:
        raise ValueError("--keep and --restarts must be at least 1, "
                         "--verify at least 0")
    (name, cell, reduce_basis), = _cells(args, parent)
    problem = _problem(args, cell)
    model = EwaldModel(problem, parse_charges(args.charges))
    first = args.steps if args.steps is not None else default_steps(problem)
    largest = args.max_steps if args.max_steps is not None else 100 * first
    schedule = step_schedule(first, args.factor, largest) if first > 0 else []
    if len(set(schedule)) < LEVELS:
        raise ValueError(
            f"the test needs {LEVELS} numbers of steps: --max-steps must be at "
            f"least --steps ({first}) times --factor twice")
    workers = worker_count(args.jobs)
    writer = _Writer(args, ["cell", "ewald_eV", "relative_eV", "degeneracy",
                            "steps", "seed", "restart"])
    table = os.path.join(writer.directory, "convergence.csv")

    runs: list[Run] = []
    found: list[tuple] = []  # (energy, labels, degeneracy, steps, seed, restart)
    atoms = 0
    verdict = None
    print(f"每个步数用 {args.seeds} 个种子，每个种子 {args.restarts} 条链；"
          f"步数从 {first} 起每次乘 {args.factor:g}，最多到 {schedule[-1]}")
    for steps in schedule:
        for seed in range(args.seed, args.seed + args.seeds):
            minima: list[float] = []
            bar = Progress(f"步数 {steps}，种子 {seed}", args.restarts)
            # Every chain gives its own lowest structure, so that the
            # candidates come from independent searches.
            for energy, labels, degeneracy, restart in anneal(
                    problem, model, keep=args.restarts, steps=steps,
                    restarts=args.restarts, seed=seed, restart_minima=minima,
                    progress=bar.update, workers=workers, keep_per_chain=1):
                found.append((energy, labels, degeneracy, steps, seed, restart))
            runs.append(Run(steps, seed, minima))
            atoms = atoms or len(occupants(problem, found[0][1]))
            write_table(table, runs, atoms)  # an interrupted run keeps its table
        verdict = assess(runs, atoms, args.tolerance)
        if verdict.converged:
            break

    kept: list[tuple] = []
    for item in sorted(found, key=lambda entry: entry[0]):
        if not kept or item[0] - kept[-1][0] > SAME_ENERGY:
            kept.append(item)
        if len(kept) == args.keep:
            break
    for energy, labels, degeneracy, steps, seed, restart in kept:
        writer.add(problem, labels, reduce_basis, cell=name,
                   ewald_eV=f"{energy:.6f}",
                   relative_eV=f"{energy - kept[0][0]:.6f}",
                   degeneracy=degeneracy, steps=steps, seed=seed,
                   restart=restart + 1)
    _verify(args, problem, writer, [(item[0], item[1]) for item in kept])
    print_table(runs, atoms)
    print_verdict(verdict)
    if not verdict.converged:
        print(f"       已到步数上限 {schedule[-1]}；可用更大的 --steps 和 --max-steps 重跑")
    if write_plot(os.path.join(writer.directory, "convergence.png"), runs, atoms,
                  args.tolerance):
        print("收敛表: convergence.csv，收敛图: convergence.png")
    else:
        print("收敛表: convergence.csv（没有安装 matplotlib，未画图）")
    print("Ewald point-charge energies are for screening only; relax the "
          "candidates with DFT or a potential.")
    writer.close(parent, search="simulated annealing, not proven optimal",
                 converged=verdict.converged, atoms=atoms,
                 seed_spread_meV_per_atom=round(verdict.seed_spread, 4),
                 step_change_meV_per_atom=round(verdict.step_change, 4))


# ----------------------------------------------------------- order compare

def _setting(manifest: dict) -> dict:
    """Everything that must agree before two energies can be compared."""
    from xtalkit.disorder.energy import parse_charges

    old = manifest["arguments"]
    if old.get("volume") is not None:
        cell = f"--volume {old['volume']}"
    else:
        cell = "--supercell " + " ".join(old.get("supercell") or ["1", "1", "1"])
    return {
        "CIF": manifest["input_sha256"],
        "cell": cell,
        "--charges": parse_charges(old["charges"]),
        "--min-distance": sorted(old.get("min_distance") or []),
        "--coordination": sorted(old.get("coordination") or []),
        "--allow-rounding": bool(old.get("allow_rounding")),
        "--symprec": old.get("symprec"),
    }


def _atoms(directory: str, manifest: dict) -> int:
    if manifest.get("atoms"):
        return int(manifest["atoms"])
    from xtalkit.disorder.engines import read_structure

    with open(os.path.join(directory, "summary.csv"), newline="",
              encoding="utf-8") as handle:
        row = next(csv.DictReader(handle), None)
    if row is None:
        raise ValueError(f"{directory} holds no structure")
    return len(read_structure(os.path.join(directory, row["file"]))[1])


def run_compare(args) -> None:
    if args.tolerance <= 0:
        raise ValueError("--tolerance must be positive")
    runs: list[Run] = []
    reference = atoms = None
    seen: dict[tuple, str] = {}
    for directory in args.directories:
        path = os.path.join(directory, "manifest.json")
        with open(path, encoding="utf-8") as handle:
            manifest = json.load(handle)
        minima = manifest.get("restart_minima_eV")
        if not minima:
            raise ValueError(f"{directory} was not written by `order lowest`")
        setting = _setting(manifest)
        if reference is None:
            reference, atoms = setting, _atoms(directory, manifest)
        different = [k for k in setting if setting[k] != reference[k]]
        if different:
            raise ValueError(
                f"{directory} cannot be compared with {args.directories[0]}: "
                f"different {', '.join(different)}")
        old = manifest["arguments"]
        steps = manifest.get("steps") or old.get("steps")
        if not steps:
            raise ValueError(
                f"{directory} used the default --steps and an older xtalkit did "
                "not record the number; rerun it or leave it out")
        key = (steps, old["seed"])
        if key in seen:
            print(f"[WARN] {directory} 和 {seen[key]} 的步数、种子都相同，"
                  "不是独立的重复")
        seen[key] = directory
        runs.append(Run(int(steps), int(old["seed"]), minima, directory))
    if len({len(run.minima) for run in runs}) > 1:
        print("[WARN] 各文件夹的链数（--restarts）不同，链多的更容易找到低能量")
    print_table(runs, atoms)
    print_verdict(assess(runs, atoms, args.tolerance))
