"""Bind the walls of a geometry-kernel cut to laminates by kind, for the tests.

``laminate_lookup`` takes exact wall labels or a callable ``laminates(wall)``; binding a
wall to its laminate by region or kind is a layup tool's job (plybook's). The tests key
their laminates by kind, so they pass a ``by_kind`` map: still a dict, and callable.
"""


class by_kind(dict):
    """A dict of laminates keyed by full label, region or kind, callable on a wall."""

    def __call__(self, wall):
        for key in (wall.label, wall.label.split(":")[0], wall.kind):
            if key in self:
                return self[key]
        raise KeyError(f"no laminate for wall '{wall.label}'")
