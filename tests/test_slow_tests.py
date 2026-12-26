"""The tests in tests/slow_tests.txt exist, so a renamed one cannot slip into the fast lane."""

from __future__ import annotations

import ast
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_every_listed_slow_test_exists() -> None:
    lines = (ROOT / "tests" / "slow_tests.txt").read_text(encoding="utf-8").splitlines()
    listed = [line.strip() for line in lines if line.strip() and not line.startswith("#")]
    assert len(listed) == len(set(listed))
    names: dict[str, set[str]] = {}
    for node in listed:
        path, *_, name = node.split("::")
        if path not in names:
            assert (ROOT / path).is_file(), f"{node}: no such file"
            tree = ast.parse((ROOT / path).read_text(encoding="utf-8"))
            names[path] = {n.name for n in ast.walk(tree) if isinstance(n, ast.FunctionDef)}
        assert name in names[path], f"{node}: no such test"
