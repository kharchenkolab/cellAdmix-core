"""Write data/generative_identity_python.tsv: the digests of the scenario of
test_generative_identity on one thread, with the package installed in the
Python that runs this script (for the fixture of the repository: the build
that read the whole molecule table into memory and fitted from a sparse
matrix held in Python).

usage: python make_generative_identity.py [output file] [description of the package]"""

import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from test_generative_identity import (GENERATIVE_IDENTITY, digest_platform,  # noqa: E402
                                      generative_identity_audits, generative_identity_outputs)


def main():
    target = Path(sys.argv[1]) if len(sys.argv) > 1 else GENERATIVE_IDENTITY
    package = sys.argv[2] if len(sys.argv) > 2 else "the installed package"
    with tempfile.TemporaryDirectory() as tmp:
        digests = generative_identity_outputs(generative_identity_audits(Path(tmp)), 1)
    lines = ["# Digests of the outputs of test_generative_identity.generative_identity_outputs on one thread",
             f"# written by make_generative_identity.py with {package}",
             f"platform\t{digest_platform()}"]
    lines += [f"{name}\t{value}" for name, value in sorted(digests.items())]
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text("\n".join(lines) + "\n")
    print(f"{len(digests)} digests written to {target}")


if __name__ == "__main__":
    main()
