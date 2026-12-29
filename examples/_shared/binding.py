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
