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
#: laminate-constitutive-model's names in the package, all from its top-level package
ALLOWED = {
    "AnisotropicProperties3D", "DampingProperties", "ElasticProperties3D", "FSDTModel", "HygrothermalEngine",
    "HygrothermalProperties", "HygrothermalState", "Laminate", "MaterialCard", "MaterialStrength", "NULL_STATE", "Ply",
    "PlyProfile", "PuckParameters", "StrengthProperties3D", "ThroughThicknessProfile", "bond_matrix_3d",
    "free_resultant_derivatives", "hashin_exposure", "integrate_abd", "max_stress_exposure", "ply_axes_3d",
    "ply_exposure_gradients", "ply_exposures", "puck_exposure", "rotate_stiffness_to_axes", "shear_transformation",
    "strain_transformation", "transverse_shear_derivatives", "tsai_wu_exposure",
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
            assert module == "laminate_constitutive_model", (name, module)
            assert names <= ALLOWED, (name, names - ALLOWED)


def test_the_constitutive_model_is_imported_through_its_front_door():
    """In tests, examples, benchmarks and scripts too, and not through the shell FE's copies."""
    import laminate_constitutive_model as lcm

    root = PACKAGE.parents[1]
    past = []
    for folder in ("benchmarks", "examples", "scripts", "src", "tests"):
        for path in sorted((root / folder).rglob("*.py")):
            for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
                if not isinstance(node, ast.ImportFrom) or node.level or not node.module:
                    continue
                tool = node.module.split(".")[0]
                names = {a.name for a in node.names}
                if (tool == lcm.__name__ and (node.module != tool or not names <= set(lcm.__all__))) or (
                        tool == "shell_fem" and names & set(lcm.__all__)):
                    past.append((path.relative_to(root).as_posix(), node.lineno, node.module))
    assert not past


def test_no_geometry_kernel_shell_fe_or_old_package_imports():
    for name, module, _ in _imports():
        assert module.split(".")[0] not in FORBIDDEN, (name, module)
