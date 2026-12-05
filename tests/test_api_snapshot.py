"""The public API stays put unless a pull request deprecates a name first.

Regenerate with ``python scripts/snapshots.py --update`` and say why in CHANGELOG.md.
"""

import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("snapshots", ROOT / "scripts" / "snapshots.py")
snapshots = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(snapshots)


def test_public_api_unchanged():
    breaks = snapshots.api_breaks(json.loads(snapshots.API_FILE.read_text(encoding="utf-8")), snapshots.compute_api())
    assert not breaks, (
        "public API changed; deprecate first, then update the snapshot:\n" + "\n".join(breaks[:20])
    )


def test_snapshot_lists_every_public_name():
    """A new public name is added to the snapshot in the pull request that adds it."""
    missing = sorted(snapshots.compute_api().keys() - json.loads(snapshots.API_FILE.read_text(encoding="utf-8")).keys())
    assert not missing, "run `python scripts/snapshots.py --update`; not in the snapshot:\n" + "\n".join(missing[:20])


def test_signature_extends_allows_only_optional_additions():
    ext = snapshots.signature_extends
    assert ext("(a, b=1)", "(a, b=1, c=2)")
    assert ext("(a, *, b=1)", "(a, *, b=1, c=None)")
    assert ext("(x) -> int", "(x, y: 'Sequence[int, str]' = (1, 2)) -> int")
    assert not ext("(a, b=1)", "(a, c, b=1)")
    assert not ext("(a, b=1)", "(a, b=2)")
    assert not ext("(a, b=1)", "(a)")
    assert not ext("(a) -> int", "(a, b=1) -> str")
