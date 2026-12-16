"""Driver run in OpenSG's own Python: ``python -I run_opensg.py case.yaml out.json``.

``anisotropic_section_model.external.opensg.run_opensg`` calls it; nothing in ASM imports
it. It homogenizes one SG with OpenSG's public ``msg_homo`` and writes the law (and, for a
beam, the mass matrix) as JSON at full precision, with OpenSG's version.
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
    with open(out, "w") as f:
        json.dump(data, f)


if __name__ == "__main__":
    main(sys.argv)
