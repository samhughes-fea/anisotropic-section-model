"""Every public name has its place in the API reference (``docs/api``, U5).

Reads the Sphinx directives of the pages, so it needs no Sphinx: a name counts when a directive names it, or
names the module that defines it (``automodule``)."""

import importlib
import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
DIRECTIVE = re.compile(r"^\.\. (currentmodule|automodule|auto\w+):: +(\S+)(.*(?:\n[ \t]+\S.*)*)", re.M)


def find(path):
    """The object at a dotted path. A name a package gives to a function wins over its module of that name."""
    holder, _, name = path.rpartition(".")
    if not holder:
        return importlib.import_module(path)
    try:
        owner = importlib.import_module(holder)
    except ModuleNotFoundError:
        owner = find(holder)
    return getattr(owner, name) if hasattr(owner, name) else importlib.import_module(path)


def key(path):
    """What makes two paths one name: the same object, or for a constant the same last word and value."""
    thing = find(path)
    return (path.rpartition(".")[2], thing) if isinstance(thing, (str, int, float)) else id(thing)


def documented():
    """What the pages document: ``(keys, dotted paths)``."""
    keys, paths = set(), set()

    def add(path):
        paths.add(path)
        keys.add(key(path))

    for page in sorted((ROOT / "docs" / "api").glob("*.md")):
        module = ""
        for kind, name, options in DIRECTIVE.findall(page.read_text(encoding="utf-8")):
            if kind == "currentmodule":
                module = name
            elif kind == "automodule":
                paths.add(name)
                chosen = re.search(r":members:(.*)", options)
                names = [n.strip() for n in chosen.group(1).split(",") if n.strip()] if chosen else []
                source = importlib.import_module(name)
                for n in names or getattr(source, "__all__", [n for n in vars(source) if not n.startswith("_")]):
                    if names or getattr(getattr(source, n), "__module__", name) == name:
                        add(f"{name}.{n}")
            else:
                add(name if name.startswith("anisotropic_section_model.") else f"{module}.{name}")
    return keys, paths


@pytest.mark.filterwarnings("ignore::DeprecationWarning")   # the old names are public until they go
def test_every_public_name_is_in_the_api_reference():
    keys, paths = documented()
    public = json.loads((ROOT / "tests" / "golden" / "public-api.json").read_text(encoding="utf-8"))["public"]
    missing = [name for name in public if name not in paths and key(name) not in keys]
    assert not missing, f"add these to a page of docs/api: {missing}"
