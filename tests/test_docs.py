"""Documentation contracts for the human-facing manuals."""

from pathlib import Path
import re

import pytest


ROOT = Path(__file__).resolve().parents[1]
MANUALS = [
    ROOT / "README.md",
    ROOT / "README.zh-CN.md",
    ROOT / "docs/manual.md",
    ROOT / "docs/manual.zh-CN.md",
]


@pytest.mark.parametrize("manual", MANUALS)
def test_manual_local_links_exist(manual):
    text = manual.read_text(encoding="utf-8")
    for raw_target in re.findall(r"\[[^]]*\]\(([^)]+)\)", text):
        target = raw_target.strip().strip("<>").split("#", 1)[0]
        if not target or "://" in target or target.startswith("mailto:"):
            continue
        resolved = (manual.parent / target).resolve()
        assert resolved.exists(), f"broken link in {manual}: {raw_target}"


@pytest.mark.parametrize("manual", MANUALS)
def test_manual_has_no_internal_drafting_language(manual):
    text = manual.read_text(encoding="utf-8").lower()
    forbidden = ("plan §", "per plan", "phase 1", "case_00", "面向 llm")
    assert not [phrase for phrase in forbidden if phrase in text]


@pytest.mark.parametrize("manual", MANUALS)
def test_manual_covers_every_command(manual):
    text = manual.read_text(encoding="utf-8")
    for command in (
        "mark", "skeleton", "info", "fetch", "enumerate", "shry",
        "order", "ewald", "build",
    ):
        assert re.search(rf"(`|xtalkit ){command}\b", text), command


@pytest.mark.parametrize("manual", MANUALS[2:])
def test_manual_covers_order_and_shry_stages(manual):
    text = manual.read_text(encoding="utf-8")
    for command in (
        "check", "count", "list", "sample", "lowest", "converge", "compare",
        "top", "hybrid", "export", "screen", "crosscheck", "goac",
    ):
        assert f"xtalkit order {command}" in text, command
    for stage in ("prepare", "count", "enum", "verify", "postprocess"):
        assert f"xtalkit shry {stage}" in text, stage
