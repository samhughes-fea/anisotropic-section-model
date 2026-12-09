"""Bind the walls of a geometry-kernel cut to laminates by kind.

The section code takes laminates by exact wall label, or a callable ``laminates(wall)``;
binding layers to laminates is a layup tool's job (plybook's). These examples key their
laminates by kind (``"skin"``, ``"cap"``, ``"web"``), so they pass a ``by_kind`` map: a
dict, so it can still be indexed, that is also callable on a wall.
"""


class by_kind(dict):
    """Laminates keyed by full wall label, region or kind, callable on a ``SectionWall``."""

    def __call__(self, wall):
        for key in (wall.label, wall.label.split(":")[0], wall.kind):
            if key in self:
                return self[key]
        raise KeyError(f"no laminate for wall '{wall.label}'")
