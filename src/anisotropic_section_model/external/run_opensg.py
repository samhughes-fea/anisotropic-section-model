"""Driver run in OpenSG's own Python: ``python -I run_opensg.py case.yaml out.json``.

``anisotropic_section_model.external.opensg.run_opensg`` calls it; nothing in ASM imports
it. It homogenizes one SG with OpenSG's public ``msg_homo`` and writes the law (and, for a
beam, the mass matrix) as JSON at full precision, with OpenSG's version. A yaml with thermal
expansion also gives its thermal resultants; one with a ``dehom`` block its local stresses
(``msg_dehom``) and, with a ``failure`` block, its failure indices (``msg_failure``).
"""

import json
import sys


def main(argv):
    """Homogenize ``argv[1]`` and write the JSON to ``argv[2]``."""
    import numpy as np
    import opensg

    yaml_path, out = argv[1], argv[2]
    result = opensg.msg_homo(yaml_path)
    mass = result.get("mass") if hasattr(result, "get") else None
    data = {
        "program": "OpenSG",
        "version": opensg.__version__,
        "const_law": np.asarray(result["const_law"], dtype=float).tolist(),
        "mass": None if not mass or "mass" not in mass else np.asarray(mass["mass"], dtype=float).tolist(),
    }
    thermal = result.get("thermal") if hasattr(result, "get") else None
    if thermal:
        data["thermal"] = {k: np.asarray(thermal[k], dtype=float).tolist() for k in ("resultants", "strains")}
    with open(yaml_path) as f:
        blocks = {line.split(":")[0] for line in f if line[:1].isalpha()}
    if "dehom" in blocks:
        fields = ("points", "element", "weight", "strain", "stress")
        # a shell SG: the wall strains and resultants along the contour
        walls = ("points", "element", "weight", "frame", "strain", "resultant")
        data["cases"] = [{k: np.asarray(case["wall"][k]).tolist() for k in walls} if "wall" in case
                         else {k: np.asarray(case[k]).tolist() for k in fields}
                         for case in opensg.msg_dehom(yaml_path, result)]
        if "failure" in blocks:
            for case, fail in zip(data["cases"], opensg.msg_failure(yaml_path, result)["cases"]):
                case.update({k: np.asarray(fail["point"][k], dtype=float).tolist() for k in ("fi", "sr")})
    with open(out, "w") as f:
        json.dump(data, f)


if __name__ == "__main__":
    main(sys.argv)
