"""Write data/base_identity_python.tsv: the digests of the files of the
scenario of test_thread_independence.base_identity_outputs on one thread,
with the package installed in the Python that runs this script (for the
fixture of the repository: the build before the threads).

usage: python make_base_identity.py [output file] [description of the package]"""

import re
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from test_thread_independence import BASE_IDENTITY, base_identity_outputs, parquet_bundle  # noqa: E402


def main():
    target = Path(sys.argv[1]) if len(sys.argv) > 1 else BASE_IDENTITY
    package = sys.argv[2] if len(sys.argv) > 2 else "the installed package"
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        annotation = parquet_bundle(root / "bundle")
        digests = base_identity_outputs(root / "bundle", annotation, root / "out", 1)
        footer = (root / "out" / "input_store" / "molecules.parquet").read_bytes()[-4096:]
        created_by = re.search(rb"parquet-cpp-arrow version [0-9.]+", footer).group(0).decode()
    lines = ["# Digests of the outputs of test_thread_independence.base_identity_outputs on one thread",
             f"# written by make_base_identity.py with {package}",
             f"created_by\t{created_by}"]
    lines += [f"{name}\t{digest}" for name, digest in sorted(digests.items())]
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text("\n".join(lines) + "\n")
    print(f"{len(digests)} digests written to {target}")


if __name__ == "__main__":
    main()
