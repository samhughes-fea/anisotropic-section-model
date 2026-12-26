"""``SolidSection``: a 2D finite-element section in the package's public frame B.

``solid.SolidSectionAnalysis`` (the Giavotto / BECAS method on a 2D mesh) works in the
engine frame (beam axis x, section axes (y, z), ``axes.ENGINE_STRAINS``).
``SolidSection`` gives the same results in the public frame B (``axes``): beam axis Z,
X flapwise towards the suction side, Y towards the trailing edge, BeamDyn's order
``[F_X, F_Y, N, M_X, M_Y, M_Z]`` against ``[gamma_X, gamma_Y, eps, kappa_X, kappa_Y,
kappa_Z]``, as ``ThinWalledSection`` does for wall mid-lines. The mesh (``mesh``) stays
in the engine's section coordinates ``(y, z)``, which are the kernel's Cartesian
``(x, y)`` of a cut and B's ``(Y, X)``; the engine analysis is kept in ``analysis``.

Public API
----------
SolidSection.
"""

from __future__ import annotations

import warnings
from typing import Mapping, Tuple

import numpy as np

from .axes import from_engine, mass_matrix, point_to_swapped, stiffness_about, to_engine


class SolidSection:
    """A meshed beam section with its results in the public frame B (``axes``).

    ``mesh`` is a ``solid.SectionMesh``. Build one from a kernel cut with ``from_cut``,
    from the kernel's own solid mesh with ``from_kernel_mesh``,
    from a thin-walled geometry with ``SectionMesh.from_thin_walled``, or from Gmsh with
    ``SectionMesh.from_gmsh``.
    """

    def __init__(self, mesh, initial_curvature=None, taper_rates=None, *, node_rates=None,
                 node_accelerations=None, taper_order: int = 1) -> None:
        """``initial_curvature`` ``(k_X, k_Y, k_Z)`` [1/m], frame B: solve the section on a beam
        whose frame turns at those rates (prebend, sweep, pretwist about ``+Z``).
        ``node_rates`` ``(n_nodes, 2)``: ``(dX/dZ, dY/dZ)`` of each mesh node, frame B, to
        solve the section on a tapered beam (rates enter in B, as the curvatures do). See
        ``solid.SolidSectionAnalysis``. ``taper_rates``, the same rates in the mesh's own
        axes ``(y, z)`` = B's ``(Y, X)``, is deprecated (removal 0.22.0).
        ``taper_order=2`` solves the tapered section to second order in the taper (R9
        section 3.6), with ``node_accelerations`` ``(n_nodes, 2)``, ``(d2X/dZ2, d2Y/dZ2)`` of
        each node in B, if the taper itself changes at the station."""
        from .solid.section_analysis import SolidSectionAnalysis

        if taper_rates is not None:
            if node_rates is not None:
                raise ValueError("give node_rates (frame B) or the deprecated taper_rates, not both")
            warnings.warn("SolidSection(taper_rates=) in the mesh's axes is deprecated and will be removed in "
                          "0.22.0: give node_rates=(dX/dZ, dY/dZ) per node, in B", DeprecationWarning, stacklevel=2)
        elif node_rates is not None:
            taper_rates = point_to_swapped(np.asarray(node_rates, dtype=float))
        self.mesh = mesh
        acc = None if node_accelerations is None else point_to_swapped(np.asarray(node_accelerations, dtype=float))
        self.analysis = SolidSectionAnalysis(mesh, initial_curvature=initial_curvature, taper_rates=taper_rates,
                                             taper_accelerations=acc, taper_order=taper_order)

    @classmethod
    def from_cut(cls, cut, laminates: Mapping[str, object], initial_curvature=None, **options) -> "SolidSection":
        """The layered mesh of an implicit-geometry-kernel ``SectionCut``, built by ASM's own
        section mesher (``solid.from_geometry.section_mesh_from_cut``; other keywords go to it).

        .. deprecated:: 0.22.0
           Use ``from_kernel_mesh`` with the geometry kernel's own solid section mesh; this
           goes in 1.0 with ``section_mesh_from_cut``."""
        from .solid.from_geometry import _section_mesh_from_cut

        warnings.warn("SolidSection.from_cut is deprecated and will be removed in 1.0: mesh the cut with "
                      "implicit_geometry_kernel.mesh.section_solid_mesh and use SolidSection.from_kernel_mesh",
                      DeprecationWarning, stacklevel=2)
        return cls(_section_mesh_from_cut(cut, laminates, **options), initial_curvature=initial_curvature)

    @classmethod
    def from_kernel_mesh(cls, mesh, laminates=None, initial_curvature=None, **options) -> "SolidSection":
        """The geometry kernel's own solid section mesh
        (``implicit_geometry_kernel.mesh.section_solid_mesh``), bound to laminates by
        ``solid.SectionMesh.from_kernel`` (other keywords go to it, ``laminate_for=`` for
        walls whose layers end part-way among them)."""
        from .solid.mesh import SectionMesh

        return cls(SectionMesh.from_kernel(mesh, laminates, **options), initial_curvature=initial_curvature)

    # ------------------------------------------------------------ stiffness
    def timoshenko_stiffness(self, reference=(0.0, 0.0)) -> np.ndarray:
        """6 x 6 Timoshenko stiffness about ``reference`` (X, Y), fully coupled, in B and
        BeamDyn's order (``axes.STRAINS``), as ``ThinWalledSection.timoshenko_stiffness``."""
        return stiffness_about(self.analysis.stiffness, reference)

    def mass_matrix(self, reference=(0.0, 0.0)) -> np.ndarray:
        """6 x 6 sectional mass matrix about ``reference`` (X, Y), in B, as
        ``ThinWalledSection.mass_matrix`` (BeamDyn's order and form)."""
        return mass_matrix(self.analysis.mass_properties, reference)

    def strain_response(self, forces) -> np.ndarray:
        """Strains (B, ``axes.STRAINS``) for ``forces`` ``[F_X, F_Y, N, M_X, M_Y, M_Z]`` (B)
        about the origin."""
        return from_engine(self.analysis.strain_response(to_engine(np.asarray(forces, dtype=float))))

    # ------------------------------------------------------------ centres and torsion
    @property
    def shear_centre(self) -> Tuple[float, float]:
        """Point (X, Y) in B where a transverse force causes no twist."""
        y, z = self.analysis.shear_centre  # engine (y, z) are B's (Y, X)
        return (float(z), float(y))

    @property
    def tension_centre(self) -> Tuple[float, float]:
        """Point (X, Y) in B where an axial force causes no bending curvature."""
        y, z = self.analysis.tension_centre
        return (float(z), float(y))

    @property
    def GJ_free(self) -> float:
        """Torsional stiffness with the other forces free, 1 / F[kappa_z, kappa_z], as
        ``ThinWalledSection.GJ_free``."""
        return float(1.0 / np.linalg.inv(self.timoshenko_stiffness())[5, 5])

    @property
    def EGamma(self) -> float:
        """Warping constant EΓ (``SolidSectionAnalysis.warping_constant``)."""
        return float(self.analysis.warping_constant)

    def point_stresses(self, forces) -> list:
        """3D states at the quadrature points for ``forces`` ``[F_X, F_Y, N, M_X, M_Y, M_Z]`` (B).

        Each is a ``solid.section_analysis.PointStress``, whose section-axes Voigt
        stresses are in the engine's 3D axes (``xx`` along the beam); its material and
        wall axes are the same in both frames.
        """
        return self.analysis.point_stresses(to_engine(np.asarray(forces, dtype=float)))

    def hygrothermal(self, load, reference=(0.0, 0.0)):
        """Free beam strains and thermal section forces under a temperature and moisture change.

        Parameters
        ----------
        load : laminate_constitutive_model.HygrothermalState, laminate_constitutive_model.PlyProfile, laminate_constitutive_model.ThroughThicknessProfile, mapping, anisotropic_section_model.thin_walled.hygrothermal.LinearSectionField or callable
            The change from the stress-free state (so a cure residual is
            ``T_service - T_stress_free``): laminate-constitutive-model's
            ``HygrothermalState`` everywhere, or its ``PlyProfile`` (which adds an
            eigenstrain in the material's axes); a mapping from the mesh's material id to
            either; a ``ThroughThicknessProfile`` per laminate id (or one for all), read ply
            by ply on a mesh with ply tags; a
            ``thin_walled.hygrothermal.LinearSectionField`` with gradients ``(d/dX, d/dY)``
            in B; or ``load(element, (X, Y))``. A state gives the change at a point, so its
            through-thickness gradients must be zero. The expansion coefficients are the
            materials' ``SolidMaterial.hygrothermal`` (from the ply cards), shear terms
            included (``solid.hygrothermal``).
        reference : (X, Y), optional
            Reference point of the strains and forces. Default the origin.

        Returns
        -------
        thin_walled.hygrothermal.HygrothermalBeamLoad
            ``free_strains`` (B, ``axes.STRAINS``) and ``forces = timoshenko_stiffness(reference)
            @ free_strains``, so ``F = K (psi - free_strains)``; its ``response``
            (``solid.hygrothermal.SolidHygrothermalResponse``, engine frame) gives the residual
            3D stresses through ``analysis.point_stresses(hygrothermal=response)``.
        """
        from .thin_walled.hygrothermal import beam_load, load_to_engine

        return beam_load(self.analysis.hygrothermal(load_to_engine(load)), reference)


__all__ = ["SolidSection"]
