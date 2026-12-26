"""Find files in a private data checkout.

Blade definitions (layups, aerofoils, materials) are not stored in this public
repository. Code that needs one reads it from a local checkout of the private
blade data, kept outside version control: a git-ignored ``private_data/`` folder
at the root of this repository, or anywhere with ``PRIVATE_DATA_DIR`` pointing
at it. Without it, the code that needs it is skipped.
"""

from __future__ import annotations

import os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]


class PrivateDataUnavailable(FileNotFoundError):
    """The private blade data checkout is not on this machine."""


def private_data_file(relpath: str, repo_root: Path = REPO_ROOT) -> Path:
    """``relpath`` (e.g. ``iea15/derived/sections/precomp/precomp_sections.json``) in the checkout."""
    env = os.environ.get("PRIVATE_DATA_DIR")
    root = Path(env) if env else repo_root / "private_data"
    path = root / relpath
    if not path.is_file():  # the checkout keeps the wind turbine blades under wind/
        path = root / "wind" / relpath
    if not path.is_file():
        raise PrivateDataUnavailable(
            f"{relpath} needs the private blade data: clone it to "
            f"{repo_root / 'private_data'} or set PRIVATE_DATA_DIR")
    return path
