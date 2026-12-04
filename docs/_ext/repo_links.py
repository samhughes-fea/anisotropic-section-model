"""Turn Markdown links to repository files outside ``docs/`` into GitHub links.

The manual is written to read on GitHub too, so pages link to ``../../README.md`` or
``../../examples``. Sphinx cannot resolve those as documents. This extension points
them at the file on GitHub instead, before MyST reports them as missing. A link to a
file that does not exist in the repository is left alone, so the build still warns
about it (and ``-W`` fails): these links are checked here, at build time, rather
than by the link check.
"""

from __future__ import annotations

import posixpath
from pathlib import Path

from docutils import nodes
from sphinx import addnodes
from sphinx.transforms.post_transforms import SphinxPostTransform

REPO = "https://github.com/samhughes-fea/anisotropic-section-model"
BRANCH = "main"


def _repo_path(app, docname: str, target: str) -> str | None:
    """The target's path from the repository root, if it is a file or folder outside docs/."""
    root = Path(app.confdir).parent
    if posixpath.isabs(target):
        try:
            rel = Path(target).relative_to(root).as_posix()
        except ValueError:
            return None
    else:
        rel = posixpath.normpath(posixpath.join("docs", posixpath.dirname(docname), target))
    if rel.startswith("..") or rel == "docs" or rel.startswith("docs/"):
        return None
    for candidate in (rel, rel + ".md"):
        if (root / candidate).exists():
            return candidate
    return None


class RepoLinks(SphinxPostTransform):
    # MyST's resolver runs at priority 9 and warns about anything it cannot find.
    default_priority = 8

    def run(self, **kwargs) -> None:
        root = Path(self.app.confdir).parent
        for node in list(self.document.findall(addnodes.pending_xref)):
            if node.get("reftype") != "myst":
                continue
            target = str(node.get("reftarget", ""))
            if not target or "://" in target or target.startswith("#"):
                continue
            rel = _repo_path(self.app, node["refdoc"], target)
            if rel is None:
                continue
            anchor = node.get("reftargetid") or ""
            kind = "tree" if (root / rel).is_dir() else "blob"
            url = f"{REPO}/{kind}/{BRANCH}/{rel}" + (f"#{anchor}" if anchor else "")
            ref = nodes.reference("", "", internal=False, refuri=url)
            ref += node.children
            node.replace_self(ref)


def setup(app):
    app.add_post_transform(RepoLinks)
    return {"parallel_read_safe": True, "parallel_write_safe": True}
