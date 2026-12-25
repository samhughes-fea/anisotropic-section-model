import sys
from pathlib import Path

import pytest

SRC = Path(__file__).resolve().parents[1] / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from laminate_constitutive_model import create_default_library  # noqa: E402


SLOW = frozenset(
    line.strip() for line in Path(__file__).with_name("slow_tests.txt").read_text(encoding="utf-8").splitlines()
    if line.strip() and not line.startswith("#")
)
"""Node ids, without parameters, of the tests marked ``slow`` (tests/slow_tests.txt)."""


def pytest_collection_modifyitems(items):
    for item in items:
        if item.nodeid.split("[")[0] in SLOW:
            item.add_marker(pytest.mark.slow)


@pytest.fixture(scope="session")
def library():
    return create_default_library()


@pytest.fixture(scope="session")
def aluminium(library):
    return library.get("Al-6061-T6")
