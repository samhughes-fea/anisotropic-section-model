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


def by_label(mesh, laminates):
    """``laminates`` (keyed by kind) spelled out as ``{wall label: laminate}`` for a kernel shell mesh.

    shell-fem's ``BladeBuilder.build`` looks laminates up by wall label
    (``"skin_pressure_surface:bay_0"``) or region (``"shear_web_0"``). The mesh names the
    label of every layer; the tip closure goes by its surface's name and is made of the
    skin's laminate.
    """
    out = {}
    for surface, layers in zip(mesh.surface, mesh.layers):
        for label in layers:
            if surface == "tip_closure":
                out[surface] = laminates["skin"]
                continue
            kind = "cap" if label.startswith("spar_cap") else surface
            if kind in laminates:   # the trailing-edge bond has none of its own: shell-fem presses the skins into it
                out[label] = laminates[kind]
    return out
