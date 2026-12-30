"""Start an external GOAC checkout; run as a script, not imported.

Usage: python goac_launcher.py GOAC_CODE_DIR <GOAC arguments>

No GOAC code is included or changed. Two things are arranged before GOAC's own
``__main__.py`` runs:

* GOAC groups symmetry-equivalent positions by pymatgen's site label. Newer
  pymatgen numbers the copies in a supercell (``Li1_1``, ``Li1_2``, ...), so
  GOAC treats every position as its own site and partial occupancies round to
  nothing, without an error. The original labels are restored.
* GOAC imports ``gurobipy`` even when Gurobi is not used. If it is not
  installed, a placeholder that fails on first use stands in.
"""

from __future__ import annotations

import importlib.util
import re
import runpy
import sys
import types


def _keep_labels() -> None:
    from pymatgen.core import Structure

    original = Structure.make_supercell

    def make_supercell(self, *args, **kwargs):
        names = {site.label for site in self}
        structure = original(self, *args, **kwargs)
        for site in structure:
            stem = re.sub(r"_\d+$", "", site.label)
            if site.label not in names and stem in names:
                site.label = stem
        return structure

    Structure.make_supercell = make_supercell


class _NoGurobi:
    def __getattr__(self, name):
        raise RuntimeError("this GOAC solver needs gurobipy, which is not "
                           "installed; use one of the random-* solvers")


def main() -> None:
    code_dir = sys.argv.pop(1)
    # Replace this script's folder, so that xtalkit's own modules cannot
    # shadow anything GOAC imports.
    sys.path[0] = code_dir
    _keep_labels()
    if importlib.util.find_spec("gurobipy") is None:
        stub = types.ModuleType("gurobipy")
        stub.GRB = _NoGurobi()
        sys.modules["gurobipy"] = stub
    runpy.run_path(f"{code_dir}/__main__.py", run_name="__main__")


if __name__ == "__main__":
    main()
