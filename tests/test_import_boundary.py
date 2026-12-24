"""The package boundary of the split:

    laminate_constitutive_model  <-  anisotropic_section_model

Walls are laminates, so the laminate theory is ``laminate_constitutive_model``'s: plies and
material cards (``Ply``, ``MaterialCard``), ``Laminate``, ``integrate_abd`` and ``FSDTModel``
for the wall law, ``ElasticProperties3D`` and ``rotate_stiffness_3d`` for the solid
engine's 3D ply stiffness, ``HygrothermalEngine`` and ``HygrothermalState`` for the free
strains of a thermal and moisture load, ``ThroughThicknessProfile`` and ``PlyProfile`` for
free strains given ply by ply with eigenstrains, ``free_resultant_derivatives`` and
``transverse_shear_derivatives`` for the thin-walled engine's layup derivatives, and for ply failure the strengths and the array exposures. LCM laminates and materials otherwise plug in by duck typing
(``WallLaminate.from_laminate``, ``SolidMaterial.from_material_card``). It does not import
the geometry kernel (``ThinWalledSection.from_geometry`` reads a cut by duck typing) or
the shell FE (``shell_fem``), which it meets only in tests and examples. The tools in
higher layers of the suite (``onedfem``, ``rotor_dynamics``; ``layer`` in the guidelines'
repos.yml) build on it, so it never imports them either.
"""

import ast
from pathlib import Path

PACKAGE = Path(__file__).resolve().parents[1] / "src" / "anisotropic_section_model"
ALLOWED = {
    "laminate_constitutive_model.laminate_mechanics": {"Laminate", "Ply", "shear_transformation",
                                                       "strain_transformation"},
    "laminate_constitutive_model.laminate_kinematics": {"FSDTModel", "integrate_abd"},
    "laminate_constitutive_model.laminate_damping": {"DampingProperties"},
    "laminate_constitutive_model.laminate_derivatives": {"free_resultant_derivatives",
                                                        "transverse_shear_derivatives"},
    "laminate_constitutive_model.laminate_hygrothermal": {"HygrothermalEngine", "HygrothermalProperties",
                                                          "HygrothermalState"},
    "laminate_constitutive_model.laminate_hygrothermal_profile": {"PlyProfile", "ThroughThicknessProfile"},
    "laminate_constitutive_model.laminate_materials": {"MaterialCard"},
    "laminate_constitutive_model.laminate_materials_3d": {"AnisotropicProperties3D", "ElasticProperties3D",
                                                          "StrengthProperties3D",
                                                          "bond_matrix_3d", "ply_axes_3d",
                                                          "rotate_stiffness_to_axes"},
    "laminate_constitutive_model.laminate_ply_exposure": {
        "MaterialStrength", "PuckParameters", "hashin_exposure", "max_stress_exposure", "ply_exposures", "ply_exposure_gradients", "puck_exposure",
        "tsai_wu_exposure",
    },
}
FORBIDDEN = {"implicit_geometry_kernel", "shell_fem", "composite_laminate_model", "laminate_modelling_package",
             "onedfem", "rotor_dynamics"}


def _imports():
    for path in sorted(PACKAGE.rglob("*.py")):
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
                yield path.name, node.module, {a.name for a in node.names}
            elif isinstance(node, ast.Import):
                for a in node.names:
                    yield path.name, a.name, set()


def test_only_the_allowed_names_come_from_the_constitutive_model():
    for name, module, names in _imports():
        if module.split(".")[0] == "laminate_constitutive_model":
            assert module in ALLOWED, (name, module)
            assert names <= ALLOWED[module], (name, module, names - ALLOWED[module])


def test_no_geometry_kernel_shell_fe_or_old_package_imports():
    for name, module, _ in _imports():
        assert module.split(".")[0] not in FORBIDDEN, (name, module)
