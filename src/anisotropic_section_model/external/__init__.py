"""Adapters to external section codes, for ASM's local verification on the same mesh.

Optional: nothing in the section solvers imports this package. Each adapter writes the
program's input from ASM's own types, runs the program (found through an environment
variable or ``PATH``, never bundled) and reads its output back, returning the program's
version with the numbers (the shared standard's external-codes rule).

- :mod:`~anisotropic_section_model.external.becas`: BECAS (licensed; a local copy through
  ``BECAS_HOME``, run in MATLAB or Octave by our driver ``run_becas.m``).
- :mod:`~anisotropic_section_model.external.precomp`: PreComp, through WISDEM (an optional
  ``pip install wisdem``; Apache-2.0).
- :mod:`~anisotropic_section_model.external.anba4`: ANBA4 (GPL-3.0; DOLFIN 2019, Linux or
  macOS), run by our driver ``run_anba4.py`` in the interpreter named by ``ANBA4_PYTHON``.
- :mod:`~anisotropic_section_model.external.opensg`: OpenSG (``pip install opensg`` in its own
  environment, named by ``OPENSG_PYTHON``; Apache-2.0), run by our driver ``run_opensg.py``.
- :mod:`~anisotropic_section_model.external.vabs`: VABS (licensed; a local copy through
  ``VABS_PATH``).
- :mod:`~anisotropic_section_model.external.solid_beam`: whole beams in 3D solid elements in
  CalculiX (``ccx`` on ``PATH`` or ``CCX_PATH``; GPL-2.0) and Abaqus (licensed;
  ``ABAQUS_COMMAND``), from one input deck.
"""

from typing import TYPE_CHECKING

if TYPE_CHECKING:  # each is loaded only when it is imported by name
    from anisotropic_section_model.external import anba4, becas, opensg, precomp, solid_beam, vabs

__all__ = ["anba4", "becas", "opensg", "precomp", "solid_beam", "vabs"]
