"""Attribute docstrings are prose.

Napoleon reads the words before the first colon of an attribute's or a property's docstring as its type, so
"Section compliance, 6 x 6: strains per force" would lose its opening to a list of types that do not exist.
The package gives types as annotations, so the whole docstring is its description.
"""

from __future__ import annotations

from sphinx.ext.napoleon.docstring import GoogleDocstring


def setup(app):
    GoogleDocstring._consume_inline_attribute = lambda self: ("", self._dedent(self._consume_to_end()))
    return {"parallel_read_safe": True}
