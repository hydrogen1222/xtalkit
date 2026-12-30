# xtalkit

[中文说明](README.zh-CN.md) · **[Manual](docs/manual.md)**

Turn a refinement table into a CIF, and a CIF with partial occupancies into ordered structures you can calculate.

```text
refinement table ──build──▶ disordered CIF ──order──▶ ordered structures ──▶ DFT / potential relaxation
```

## Installation

Requires Git, [uv](https://docs.astral.sh/uv/) and Python 3.10 or newer.

```bash
git clone https://github.com/hydrogen1222/xtalkit.git
cd xtalkit
uv sync --extra enumerate
uv run xtalkit --version
```

## Quick start

```bash
# Build a CIF from refinement data
uv run xtalkit build --spec examples/argyrodite_template.json -o LPSC
# See what is disordered and which supercells work
uv run xtalkit order check LPSC.cif --charges Li:1 P:5 S:-2 Cl:-1
# Count the configurations
uv run xtalkit order count LPSC.cif
# Search for ordered structures with low electrostatic energy
uv run xtalkit order lowest LPSC.cif --charges Li:1 P:5 S:-2 Cl:-1 \
  --min-distance Li-Li:2.2 --jobs 0 -o LPSC_low
```

The [manual](docs/manual.md) explains each step, how to read the output and everything else.

## Commands

| Command | Purpose | Manual chapter |
|---|---|---|
| `build` | Build a CIF from refinement data | 3 |
| `order` | Order a disordered structure: check, count, list, sample, search, convergence | 4–6 |
| `enumerate` | Call enumlib directly | 7 |
| `shry` | Staged, auditable SHRY enumeration | 7 |
| `ewald` | Rank ordered structures by electrostatic energy | 8 |
| `info` | List the Wyckoff positions of a space group | 9 |
| `mark` | Mark Wyckoff positions in a CIF (viewing only) | 9 |
| `skeleton` | Draw a space group's position skeleton (viewing only) | 9 |
| `fetch` | Verify the bundled space-group data | 9 |

Add `--help` to any command; `uv run xtalkit` without a subcommand opens a menu.

## Development

```bash
uv sync --extra enumerate
uv run pytest
uvx ruff check xtalkit tests
```

Algorithms and validation: [disorder engine notes](docs/dev/disorder-engine.md).
