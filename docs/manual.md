# The xtalkit manual

[中文](manual.zh-CN.md) · [Back to the front page](../README.md)

This manual is written for first-time users. You need to be comfortable with a command line and know what a
unit cell and a space group are. Chapters 1–5 take you from a refinement table in a paper to a set of ordered
structures you can submit to a calculation. Read the later chapters when you need them.

1. [What xtalkit is for](#1-what-xtalkit-is-for)
2. [Installation](#2-installation)
3. [Building a CIF from a refinement table](#3-building-a-cif-from-a-refinement-table)
4. [Understanding the disorder first](#4-understanding-the-disorder-first)
5. [Generating ordered structures](#5-generating-ordered-structures)
6. [Finding low electrostatic energy structures](#6-finding-low-electrostatic-energy-structures)
7. [Using enumlib and SHRY](#7-using-enumlib-and-shry)
8. [Ranking structures you already have](#8-ranking-structures-you-already-have-ewald)
9. [Wyckoff tools and the menu interface](#9-wyckoff-tools-and-the-menu-interface)
10. [Troubleshooting](#10-troubleshooting)

---

## 1. What xtalkit is for

Many refined crystal structures contain **partial occupancies**. In Li₆PS₅Cl, for example, one Li position has
occupancy 0.5: averaged over the whole crystal, half of those positions hold Li. Other positions are shared by
S and Cl, which is called **mixed occupancy**. DFT and molecular dynamics cannot use such an average structure,
because every position must either hold one definite atom or be empty.

xtalkit does two things: it turns a refinement table into a CIF, and it turns a CIF with partial occupancies
into one or many **ordered structures**.

```text
refinement table ──build──▶ disordered CIF ──order──▶ ordered structures ──▶ DFT / potential relaxation
```

It does not refine or relax structures. Oxidation states, supercell size and which atoms may not sit close to
each other are physical judgements that you supply.

| Term | Meaning |
|---|---|
| Supercell | The cell repeated along one or more directions. A large enough cell is often needed for whole atom counts |
| Configuration | One concrete choice of which atom goes where in the supercell |
| Inequivalent configurations | Configurations related by a symmetry operation or translation count once |
| Degeneracy | How many equivalent configurations one representative stands for; the weight in statistical averages |
| Electrostatic (Ewald) energy | Periodic Coulomb energy of point charges with formal charges; a coarse screen only |

## 2. Installation

You need Git, [uv](https://docs.astral.sh/uv/) and Python 3.10 or newer (uv can install Python for you).

```bash
git clone https://github.com/hydrogen1222/xtalkit.git
cd xtalkit
uv sync --extra enumerate
uv run xtalkit --version
```

`--extra enumerate` installs pymatgen, spglib and numba, needed in chapters 4–8. For `build` and the Wyckoff
tools alone, `uv sync` is enough.

Run commands from the repository as `uv run xtalkit ...`. Below they are written `xtalkit ...`; run
`source .venv/bin/activate` first to type them that way. Every command accepts `--help`.

`enumlib` and `SHRY` are optional external enumerators, installed in chapter 7. Chapters 1–6 do not need them.

To update: `git pull`, then `uv sync --extra enumerate`. If `git pull` complains that `uv.lock` has local
changes, run `git restore uv.lock` first.

## 3. Building a CIF from a refinement table

The example is cubic Li₆PS₅Cl (space group 216, F-43m). If you already have a CIF, skip to chapter 4.

### 3.1 Write the table as JSON

Copy the template [examples/argyrodite_template.json](../examples/argyrodite_template.json) and edit it:

```json
{
  "sg": 216,
  "cell": {"a": 9.86, "b": 9.86, "c": 9.86, "alpha": 90, "beta": 90, "gamma": 90},
  "atoms": [
    {"element": "Li", "xyz": [0.182, 0.182, 0.022], "occ": 0.5},
    {"element": "P",  "xyz": [0.5,   0.5,   0.5]},
    {"element": "S",  "xyz": [0.62,  0.62,  0.62]},
    {"element": "Cl", "xyz": [0,     0,     0],    "occ": 0.5},
    {"element": "S",  "xyz": [0,     0,     0],    "occ": 0.5},
    {"element": "S",  "xyz": [0.75,  0.75,  0.75], "occ": 0.5},
    {"element": "Cl", "xyz": [0.75,  0.75,  0.75], "occ": 0.5}
  ]
}
```

The numbers are for illustration; use those of the paper you cite.

| In the table | JSON field | Notes |
|---|---|---|
| Space group | `sg` | The number only. The paper's setting (origin, axes) must match the standard one |
| a, b, c, α, β, γ | `cell` | Give all six, even for cubic cells |
| Element | `element` | The bare symbol, such as `Li`; not `Li1` or `Li+` |
| x, y, z | `xyz` | Copy the fractional coordinates; the Wyckoff position is detected for you |
| Occ or SOF | `occ` | 0 to 1; 1 if omitted |

Mixed occupancy is written as two entries with the same coordinates, like Cl and S at the origin above. The
occupancies on one position may not add up to more than 1. Displacement parameters are not needed.

If a paper gives only Wyckoff letters and free parameters, write
`{"element": "S", "wyckoff": "16e", "free": [0.62]}`. Both styles can be mixed in one file.

### 3.2 Run it and check the result

```bash
xtalkit build --spec examples/argyrodite_template.json -o LPSC
```

```text
[info] SG #216 (F-43m), cubic — detected Wyckoff sites:
        Li  at (0.1820,0.1820,0.0220) occ=0.5   -> 48h (mult 48)
        P   at (0.5000,0.5000,0.5000) occ=1.0   -> 4b (mult 4)
        S   at (0.6200,0.6200,0.6200) occ=1.0   -> 16e (mult 16)
        Cl  at (0.0000,0.0000,0.0000) occ=0.5   -> 4a (mult 4)
        ...
[OK] SG #216 (F-43m), crystal system: cubic, formula: Li6PS5Cl
     Saved to: LPSC.cif
```

Spend two minutes checking:

- **Do the Wyckoff letters match the paper?** A mismatch or `?` usually means a typo or a non-standard setting.
- **Is the formula right?** It comes from multiplicity × occupancy. `build` does not check charge neutrality.
- Open `LPSC.cif` in VESTA and look at it.

### 3.3 Without a JSON file

For quick trials give atoms on the command line, as `"element x y z [occ]"` with `--atom-frac` or
`"element wyckoff [free...] [occ]"` with `--atom`:

```bash
xtalkit build --sg 225 --cell "5.64 5.64 5.64 90 90 90" \
  --atom "Na 4a" --atom "Cl 4b" -o NaCl
```

`--format cif,xyz` also writes XYZ. `--spec` cannot be combined with these options. Without `-o` the file is
named like `SG225_built.cif`.

## 4. Understanding the disorder first

Start every disordered CIF with `order check`:

```bash
xtalkit order check LPSC.cif --charges Li:1 P:5 S:-2 Cl:-1
```

```text
space group 216; your cell = 4 primitive cell(s)

sites (per primitive cell):
  Li1               12 positions  disordered Li 0.5, Va 0.5
  P1                 1 positions  ordered    P 1
  S1                 4 positions  ordered    S 1
  Cl1/S2             1 positions  disordered Cl 0.5, S 0.5
  S3/Cl2             1 positions  disordered Cl 0.5, S 0.5

composition of your cell: Li24 P4 S20 Cl4
charge of your cell: +0.0000 e

cell sizes (number of primitive cells) with whole atoms: 2, 4, 6, 8, 10, 12, 14, 16 ...

partially occupied positions that are very close (usually not both occupied; see --min-distance):
  Li1 - Li1: 1.90 Å
```

- Only `disordered` sites need a choice; `Va` is a vacancy.
- `your cell = 4 primitive cell(s)`: this CIF is a face-centred conventional cell.
- `cell sizes` lists the supercell sizes that give whole numbers of every species.
- The last block warns about partial positions that are very close. Two positions 1.90 Å apart usually do not
  both hold Li, but the program only knows that if you give it a distance rule.

### 4.1 Choosing the supercell

All `order` subcommands take the cell in one of two ways:

- `--supercell 2 1 1`: multiples of **your CIF cell** (or nine integers for a matrix). Default `1 1 1`.
- `--volume 4`: a number of **primitive cells**. `count` and `list` visit every cell shape of that size (ranges
  such as `--volume 1-4` work too); other commands use the most compact one.

Cells that cannot hold whole atoms are refused. `--allow-rounding` rounds the counts, which changes the
composition, so check neutrality yourself.

### 4.2 Filling rules

Two repeatable rules apply to any `order` command that produces structures:

- `--min-distance Li-Li:2.2`: no two Li closer than 2.2 Å.
- `--coordination B-O:2.4:3`: every B has exactly 3 O within 2.4 Å. Ranges such as `1-3` are allowed, and
  `P-S+O:2.4:3-4` counts S and O together.

Rules only select among the existing crystallographic positions. They do not move atoms to sensible bond
lengths; relaxation is still needed.

### 4.3 How many configurations are there

```bash
xtalkit order count LPSC.cif
```

```text
supercell [[1, 0, 0], [0, 1, 0], [0, 0, 1]]: 12,092,857,186,280 inequivalent (1,160,913,732,591,600 before symmetry)
```

The number is computed by group theory without generating anything. One conventional cell already has about
$1.2\times10^{13}$ inequivalent configurations, far too many to visit. This number decides what to do next.

## 5. Generating ordered structures

| Situation | Use |
|---|---|
| Up to a few thousand inequivalent configurations | `order list`: write them all |
| Huge total, mostly because of Li | `order hybrid`: enumerate the framework, place Li at random |
| An unbiased random set is needed | `order sample` |
| Only a few low-energy structures are needed | `order lowest` (chapter 6) |

The second example is fcc Bi₂O₃ with O occupancy 0.75. It has few configurations, so every step is visible.

```bash
xtalkit build --spec examples/bi2o3_template.json -o Bi2O3
```

### 5.1 Everything: `list`

```bash
xtalkit order count Bi2O3.cif --volume 4
xtalkit order list  Bi2O3.cif --volume 4 -o Bi2O3_all
```

```text
[OK] 26 structure(s) in Bi2O3_all/ (table: summary.csv)
```

`count` counts per cell shape, 36 in total; `list` writes 26 because it leaves out structures that are really
repeats of a smaller cell. `--pick 5` draws 5 from the complete list. More than 10000 structures are refused
unless you raise `--limit`.

### 5.2 Random sampling: `sample`

```bash
xtalkit order sample LPSC.cif --supercell 1 2 3 -n 20 --seed 1 \
  --min-distance Li-Li:2.2 -o LPSC_random
```

This draws 20 inequivalent random configurations of a 312-atom cell that obey the distance rule. The same
`--seed` gives the same result.

### 5.3 Enumerate the framework, randomise Li: `hybrid`

In many fast-ion conductors the framework has few arrangements and the mobile ion has enormously many.
`hybrid` lists all of the former and places the latter at random in each:

```bash
xtalkit order hybrid LPSC.cif --random Li -n 5 --min-distance Li-Li:2.2 -o LPSC_hybrid
```

This cell has 2 inequivalent S/Cl frameworks, each filled 5 ways: 10 structures. The `weight` column of
`summary.csv` is the weight to use in averages. If even the frameworks are too many, `--frameworks 20` draws 20
of them. With distance or coordination rules the weights are approximate, because they ignore that the number
of allowed Li fillings can differ between frameworks.

### 5.4 What is in an output directory

Every command that writes structures needs a new or empty directory (`-o`). It receives:

- the structures, as POSCAR (`.vasp`) by default or CIF with `--format cif`;
- `summary.csv`: cell, degeneracy and, when charges are given, electrostatic energy;
- `manifest.json`: inputs and parameters, for reproducing the run.

## 6. Finding low electrostatic energy structures

With formal charges the program computes the Ewald energy of each configuration,

$$
E=\frac{1}{2}\,\sum_{\mathbf{n}}{}^{\prime}\sum_{i,j}\frac{q_i\,q_j}{4\pi\varepsilon_0\,\lvert\mathbf{r}_{ij}+\mathbf{n}\rvert}
$$

where $\mathbf{n}$ runs over all lattice translations and the prime omits $i=j$ at $\mathbf{n}=0$. It is fast
and useful for picking candidates, but it is **not a DFT energy**: there is no polarisation, covalency or
relaxation. Species with the same charge, such as O and S at −2, are indistinguishable. Relax and compare the
candidates with DFT or a reliable potential.

`list` and `hybrid` with `--charges` add energies to `summary.csv`. `sample` with `--charges` scores every
sample, keeps the `--keep` lowest (default 100) and writes all energies to `energies.csv`.

### 6.1 Simulated annealing: `lowest`

When configurations are astronomically many, random sampling rarely hits low energies. `lowest` searches by
simulated annealing:

```bash
xtalkit order lowest LPSC.cif --charges Li:1 P:5 S:-2 Cl:-1 \
  --min-distance Li-Li:2.2 --jobs 0 -o LPSC_low
```

```text
lowest energy reached by 23 of 32 restarts
最低静电能: -897.897 eV
[OK] 10 structure(s) in LPSC_low/ (table: summary.csv)
```

(Some progress messages are printed in Chinese; the middle line is the lowest energy.)

A **chain** starts from a random configuration with the right composition and repeatedly swaps the contents of
two positions. A swap that lowers the energy is accepted; one that raises it is accepted with probability

$$
p=\exp(-\Delta E/T)
$$

where the "temperature" $T$ falls from 2.0 eV to 0.02 eV. Early on the chain escapes local minima easily, later
it settles. By default 32 independent chains run (`--restarts`), each with
$\max(20000,\ 1000\times N_\text{disordered positions})$ steps (`--steps`). `--jobs 0` uses every core and does
not change the result.

"23 of 32 restarts" is a confidence indicator. If only one chain reaches the lowest value, the search is far
from sufficient.

The kept structures may all have the same energy (inequivalent by symmetry but degenerate electrostatically).
For the best **distinct** energies, replay the relevant chains with `top`:

```bash
xtalkit order top LPSC.cif --from LPSC_low -n 5 --jobs 0 -o LPSC_top
```

Use the same CIF as the `lowest` run, preferably with the same version on the same machine.

### 6.2 Convergence test: `converge`

Annealing cannot prove that the global minimum was found. What can be checked is whether the result still
changes with new seeds and longer searches. `converge` automates that:

```bash
xtalkit order converge LPSC.cif --charges Li:1 P:5 S:-2 Cl:-1 \
  --min-distance Li-Li:2.2 --jobs 0 -o LPSC_converged
```

It prints a table of steps, seed, lowest energy and number of chains that reached it, followed by a verdict
(these messages are in Chinese). Both criteria must hold:

1. at the largest number of steps, the lowest energies from different seeds differ by no more than the tolerance;
2. across the three largest step levels, the lowest energy changes by no more than the tolerance. Two levels are
   not enough, because a search can stall once by chance.

The tolerance is set by `--tolerance` in meV/atom (default 1). Steps are multiplied by 3 per level (`--factor`),
3 seeds are used (`--seeds`), and the ceiling is 100 times the starting value (`--max-steps`). The output holds
the low-energy structures, `convergence.csv` and the plot `convergence.png`.

The single conventional cell above converges easily. Larger cells are harder: with `--supercell 1 2 3` the same
system can still be unconverged at 3 million steps. The program then says so, writes the structures anyway, and
you can raise `--max-steps`.

### 6.3 Comparing finished runs: `compare`

```bash
xtalkit order compare LPSC_low_seed0 LPSC_low_seed1 LPSC_low_long
```

It accepts only output directories of `lowest` with identical CIF, supercell, charges and rules.

### 6.4 Optional cross-check with GOAC

[GOAC](https://iffgit.fz-juelich.de/k.koester/goac) is an independently developed point-charge optimiser (MIT
licence). xtalkit does not contain its code; it calls your own compiled clone. If you use its results, cite
K. Köster, T. Binninger, P. Kaghazchi, *npj Comput. Mater.* **11**, 202 (2025),
[doi:10.1038/s41524-025-01690-7](https://doi.org/10.1038/s41524-025-01690-7).

Compile once (needs gfortran; set `XTALKIT` to your xtalkit directory):

```bash
XTALKIT=$HOME/xtalkit
git clone https://iffgit.fz-juelich.de/k.koester/goac.git ~/goac
cd ~/goac/GOAC
for m in GOAC ABCEwald; do
  FC=gfortran uv run --project $XTALKIT --extra enumerate --with meson --with ninja \
    python -m numpy.f2py -c $m.f90 -m $m --backend meson --dep openmp
done
```

Then, back in the xtalkit directory:

```bash
xtalkit order goac LPSC.cif --goac-dir ~/goac --charges Li:1 P:5 S:-2 Cl:-1 \
  --min-distance Li-Li:2.2 -n 8 -o LPSC_goac
```

GOAC knows nothing about distance or coordination rules; xtalkit checks them afterwards (`obeys_rules` column).
With complex rules all of its low-energy structures may fail. Only diagonal `--supercell` is supported. The
default solver runs 10 million steps per chain, which is slow for large cells; pass a GOAC option file with
`--goac-options`.

## 7. Using enumlib and SHRY

The built-in enumerator (`native`) is enough for most work. [enumlib](https://github.com/msg-byu/enumlib) and
[SHRY](https://github.com/shry-project/SHRY) are widely used independent programs, useful for cross-validation
before publishing or to follow an existing group workflow.

### 7.1 Installation

enumlib is compiled from source:

```bash
sudo apt install gfortran make git
bash scripts/build_enumlib.sh        # installs into ~/.local/share/xtalkit/bin/
```

xtalkit finds it there automatically; `XTALKIT_ENUMLIB_BIN` points elsewhere. `ENUMLIB_REF` and
`XTALKIT_BUILD_JOBS` change the source revision and build parallelism.

SHRY depends on an old pymatgen and **must live in its own environment**, not in this project:

```bash
uv tool install --python 3.11 'shry==1.1.8'
shry --help
```

If xtalkit cannot find it, set `export XTALKIT_SHRY_CMD="$(command -v shry)"`.

### 7.2 As an engine for `order`

The simplest use: same input, rules and output, with a different `--engine`.

```bash
xtalkit order list Bi2O3.cif --supercell 1 1 1 --engine enumlib -o Bi_enumlib
xtalkit order list Bi2O3.cif --supercell 1 1 1 --engine shry    -o Bi_shry
```

`crosscheck` runs all three on the same problem and compares the structure sets:

```bash
xtalkit order crosscheck Bi2O3.cif --supercell 1 1 1
```

```text
Burnside count: 3
[OK] enumlib: 3 structure(s), 3 distinct, matches the Burnside count
[OK] shry: 3 structure(s), 3 distinct, matches the Burnside count
[OK] identical sets from native, enumlib, shry
```

Distance and coordination rules are filters applied by xtalkit to the results. With many disordered positions
enumlib may run very long (`--timeout` defaults to 600 seconds); use `native` or `shry` instead.

### 7.3 Running the external programs by hand

To inspect or edit the input files:

```bash
xtalkit order export Bi2O3.cif --engine enumlib --supercell 1 1 1 -o job
export PATH="$HOME/.local/share/xtalkit/bin:$PATH"   # so the script finds enum.x
cat job/run.sh
(cd job && sh run.sh)
xtalkit order screen Bi2O3.cif job --supercell 1 1 1 --charges Bi:3 O:-2 -o screened
```

`screen` reads the results back, checks composition, removes duplicates, applies rules and sorts by energy. It
also accepts individual POSCAR or CIF files, but only structures whose atoms are still on the ideal positions.

### 7.4 `enumerate`: calling enumlib directly

`enumerate` is an older standalone command that covers a range of primitive-cell multiples at once:

```bash
xtalkit enumerate Bi2O3.cif --max-cell-size 4 --output-dir Bi_enum
```

This gives 28 structures (2 at size 2, 26 at size 4).

- `--min-cell-size` and `--max-cell-size` are multiples of the **primitive** volume (default 1 to 2).
- `--max-structures` limits what is written, not the search. `--timeout` is in **minutes**.
- Occupancies that cannot give whole atoms are refused before running. Do not bypass this with
  `--skip-preflight`; such input can make enumlib exhaust memory.

### 7.5 `shry`: a staged, auditable SHRY workflow

When an enumeration goes into a publication and needs a full record, use `xtalkit shry`. It has four stages you
can stop and inspect between: `prepare`, `count`, `enum`, `verify`, plus an optional `postprocess`.

It works on exactly the cell in the CIF (enlarged with `--scaling-matrix`) and does not convert it to the
primitive cell. With Bi₂O₃:

```bash
xtalkit shry prepare Bi2O3.cif --out ready.cif \
  --parent-spacegroup 225 --target-formula Bi4O6

xtalkit shry count ready.cif --out count.json
```

```text
[OK] SHRY count-only: 3
```

`--target-formula` is the **full formula** of the enumerated cell without vacancies and is not reduced: this
cell holds 4 Bi and 6 O, hence `Bi4O6`. `--parent-spacegroup` is the expected parent group; a different detected
group stops the run. To idealise refined decimals, state it explicitly with
`--set-occupancy "Li1:11/16 M1:Ge1/2P1/2"` (before the colon is the atom label in the CIF).

When the number is acceptable, pass it to `--expect-count`:

```bash
xtalkit shry enum ready.cif --expect-count 3 --target-formula Bi4O6 \
  --write-cif --write-poscar --out SHRY_run

xtalkit shry verify SHRY_run --target-formula Bi4O6
```

| In `SHRY_run/` | Content |
|---|---|
| `clean_cif/`, `poscar/` | Ordered structures with vacancies removed |
| `raw_shry/` | SHRY's own output |
| `input/` | Input copy, command and SHRY environment |
| `checks/` | Count and verification reports |
| `manifest.json` | Record of the run |

If the number generated differs from `--expect-count` the run fails and is kept for inspection; retry in a new
directory. `verify --symprec-list 1e-4 1e-3 1e-2` tests sensitivity to the symmetry tolerance.
`--write-degeneracy` works only when the scaling matrix has determinant 1 and the declared space group matches
the detected one.

Optional post-processing:

```bash
xtalkit shry postprocess SHRY_run --shortest-distance --pair O O
xtalkit shry postprocess SHRY_run --ewald --ewald-charges Bi:3 O:-2
xtalkit shry postprocess SHRY_run --write-tblite --write-slurm
```

tblite is installed separately (for example `tblite=0.7.0` from conda-forge). Check `--charge` and `--uhf` in the
generated scripts before submitting; the defaults mean a neutral singlet.

Do not use `shry --sample` as random sampling: it takes the first structures of the search tree, which are very
similar to each other. Use `order sample`.

## 8. Ranking structures you already have: `ewald`

```bash
xtalkit enumerate Bi2O3.cif --min-cell-size 4 --max-cell-size 4 --output-dir Bi_size4
xtalkit ewald Bi_size4 --charges Bi:3 O:-2 --top-n 3 --group --group-dir ewald_results
```

```text
Ranked 26 structure(s) by Ewald energy (lowest first):
  Rank  File                             Formula        N     Ewald E (eV)
  ----- -------------------------------- -------------- ----- ----------------
  1     Bi2O3_024.cif                    Bi2O3          10    -289.039850
  2     Bi2O3_008.cif                    Bi2O3          10    -288.222076
  3     Bi2O3_018.cif                    Bi2O3          10    -287.111174

Wrote ranking CSV: ewald_results/ranking.csv
Grouped into: ewald_results/selected and ewald_results/rest
```

- Total energies compare only structures with the same number of atoms; use `--per-atom` for different sizes of
  the same composition.
- Give oxidation states with `--charges`; `--guess` lets pymatgen guess, which you should review. Structures
  must be neutral.
- `--group` **copies** the best `--top-n` to `selected/` and the others to `rest/`; only `--move` moves files.
- For one level of subdirectories holding structures, add `--layout nested`.

## 9. Wyckoff tools and the menu interface

```bash
xtalkit info --sg 216                                        # list Wyckoff positions
xtalkit mark LPSC.cif --sg 216 --wyckoff 4a,48h -o marked    # mark positions with dummy atoms
xtalkit skeleton --sg 216 --wyckoff all --cell "9.86 9.86 9.86 90 90 90" -o skeleton
xtalkit fetch                                                # verify the bundled 230 space groups
```

Files from `mark` and `skeleton` carry a `visualization_only` tag and are **for viewing only**. `mark` overlays
dummy atoms by default; `--mode replace` swaps real atoms, and `--map "4a:Xe,16e:Kr"` chooses the elements.

Running `xtalkit` with no subcommand opens a menu for space-group queries, marking, building, skeletons,
`enumerate` and `ewald`. `order` and `shry` are command line only.

## 10. Troubleshooting

| Symptom | What to do |
|---|---|
| `VIRTUAL_ENV=... does not match` | Another virtual environment is active; run `deactivate` |
| `enum.x` not found | Run `bash scripts/build_enumlib.sh`; for a hand-run `run.sh` also add its directory to `PATH` |
| `shry` not found | Install as in 7.1 or set `XTALKIT_SHRY_CMD` |
| `total occupancy ... exceeds 1.0` | Occupancies on one position exceed 1, often from rounding (0.385 + 0.616); renormalise |
| `unit cell is inconsistent` | Cell parameters do not fit the crystal system |
| `Invalid Wyckoff label` | Write the full label, such as `16e` |
| `Unknown element` | Use the bare element symbol |
| Wyckoff shown as `?` | Coordinates match no position; check typos, space group number and setting |
| `occupancies do not give whole atoms` | Choose another cell size; `order check` lists the valid ones |
| `more than --limit` | Too many configurations; use `sample`, `hybrid` or `lowest` |
| Two Li very close in a structure | Add a rule such as `--min-distance Li-Li:2.2` |
| Ewald reports a charged cell | Check oxidation states and formula; no background charge is added |

**Using the results.** Low electrostatic energy structures are only candidates. In a paper, state the supercell,
composition, filling rules, how configurations were obtained and how convergence was checked; keep
`manifest.json`, and compare energies only after relaxing with DFT or a potential.

---

Algorithms and validation are described in the [disorder engine notes](dev/disorder-engine.md). To run the tests:

```bash
uv sync --extra enumerate
uv run pytest
```
