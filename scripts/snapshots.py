"""The public-API snapshot.

    python scripts/snapshots.py            # check: exit 1 and list what broke
    python scripts/snapshots.py --update   # rewrite tests/golden/api.json

The snapshot lists every public name (the ``__all__`` of the package root, of ``solid`` and of ``thin_walled``, and the public classes and functions of ``external``) with its call
signature, and the signatures of a class's public methods. Adding a name, or an
optional parameter after the existing ones, is fine; removing or changing one
needs a deprecation first
(https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/api-stability.md).
A pull request that updates the snapshot on purpose says why in CHANGELOG.md.
"""

from __future__ import annotations

import argparse
import enum
import importlib
import inspect
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
API_FILE = ROOT / "tests" / "golden" / "api.json"
PACKAGE = "anisotropic_section_model"

API_MODULES = (
    PACKAGE,
    "anisotropic_section_model.external",
    "anisotropic_section_model.solid",
    "anisotropic_section_model.thin_walled",
)
"""The modules the API reference (docs/api/) documents: their ``__all__``, or else the
public classes and functions they define."""


def _signature(obj) -> str:
    if inspect.isclass(obj) and issubclass(obj, (enum.Enum, BaseException)):
        return ""  # their call signatures differ between Python versions
    try:
        text = str(inspect.signature(obj))
    except (TypeError, ValueError):
        return ""
    # A default that is an object prints its address, which changes per run.
    return re.sub(r" at 0x[0-9a-fA-F]+>", ">", text)


def _member_signature(value) -> str | None:
    """The signature of a public class member, or None if it is not a method or property."""
    if isinstance(value, property):
        return ""
    if isinstance(value, (classmethod, staticmethod)):
        return _signature(value.__func__)
    if callable(value) and not inspect.isclass(value):
        return _signature(value)
    return None


def _public_names(module) -> list[str]:
    """``__all__``, or else the public classes and functions the module defines."""
    names = getattr(module, "__all__", None)
    if names is not None:
        return sorted(names)
    return sorted(
        n for n, v in vars(module).items()
        if not n.startswith("_")
        and (inspect.isclass(v) or inspect.isfunction(v))
        and getattr(v, "__module__", "") == module.__name__
    )


def compute_api() -> dict:
    out = {}
    for name in API_MODULES:
        module = importlib.import_module(name)
        for attr in _public_names(module):
            obj = getattr(module, attr)
            entry = {"kind": type(obj).__name__, "signature": _signature(obj) if callable(obj) else ""}
            if inspect.isclass(obj):
                entry["kind"] = "class"
                members = {}
                for m, v in sorted(vars(obj).items()):
                    sig = None if m.startswith("_") else _member_signature(v)
                    if sig is not None:
                        members[m] = sig
                entry["members"] = members
            out[f"{module.__name__}.{attr}"] = entry
    return out


def _split_top(text: str) -> list[str]:
    """Split ``text`` at commas that are not inside brackets or quotes."""
    parts, depth, quote, start = [], 0, "", 0
    for i, ch in enumerate(text):
        if quote:
            if ch == quote and text[i - 1] != "\\":
                quote = ""
        elif ch in "'\"":
            quote = ch
        elif ch in "([{":
            depth += 1
        elif ch in ")]}":
            depth -= 1
        elif ch == "," and depth == 0:
            parts.append(text[start:i].strip())
            start = i + 1
    tail = text[start:].strip()
    if tail:
        parts.append(tail)
    return parts


def _params(signature: str) -> list[str] | None:
    """The parameter texts of a signature string ``(a, b=1) -> T``, or None if unparseable."""
    if not signature.startswith("("):
        return None
    depth = 0
    for i, ch in enumerate(signature):
        depth += ch == "("
        depth -= ch == ")"
        if depth == 0:
            return _split_top(signature[1:i])
    return None


def signature_extends(old: str, new: str) -> bool:
    """True when ``new`` only adds optional parameters to ``old``.

    Every old parameter is kept with the same text and order (its kind and
    default unchanged), and each added one has a default or is ``*``,
    ``*args`` or ``**kwargs``. The return annotation may not change.
    """
    a, b = _params(old), _params(new)
    if a is None or b is None or old[old.rindex(")"):] != new[new.rindex(")"):]:
        return False
    it = iter(b)
    for param in a:
        for candidate in it:
            if candidate == param:
                break
            if not ("=" in candidate or candidate.startswith("*") or candidate == "/"):
                return False
        else:
            return False
    return all("=" in c or c.startswith("*") for c in it)


def api_breaks(expected: dict, actual: dict) -> list[str]:
    """Removed or changed public names; added names and optional parameters are not breaks."""
    out = []
    for name, old in sorted(expected.items()):
        new = actual.get(name)
        if new is None:
            out.append(f"{name}: removed")
            continue
        if old.get("kind") != new.get("kind"):
            out.append(f"{name}: kind {old.get('kind')} -> {new.get('kind')}")
        pairs = [("", old.get("signature", ""), new.get("signature", ""))]
        new_members = new.get("members", {})
        for m, sig in old.get("members", {}).items():
            if m not in new_members:
                out.append(f"{name}.{m}: removed")
            else:
                pairs.append((f".{m}", sig, new_members[m]))
        for suffix, a, b in pairs:
            if a != b and not signature_extends(a, b):
                out.append(f"{name}{suffix}: {a} -> {b}")
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--update", action="store_true", help="rewrite tests/golden/api.json")
    args = parser.parse_args()
    actual = compute_api()
    if args.update:
        API_FILE.parent.mkdir(parents=True, exist_ok=True)
        API_FILE.write_text(json.dumps(actual, indent=1, sort_keys=True) + "\n", encoding="utf-8")
        print(f"wrote {API_FILE.relative_to(ROOT)} ({len(actual)} names)")
        return 0
    breaks = api_breaks(json.loads(API_FILE.read_text(encoding="utf-8")), actual)
    print(f"{API_FILE.relative_to(ROOT)}: {'unchanged' if not breaks else f'{len(breaks)} breaks'}")
    for line in breaks[:40]:
        print("  " + line)
    return 1 if breaks else 0


if __name__ == "__main__":
    sys.exit(main())
