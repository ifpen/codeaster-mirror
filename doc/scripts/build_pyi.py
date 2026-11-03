"""
Generate fake libaster.
"""

import sys
from pathlib import Path
from subprocess import run


def build_pyi(outputfile: Path) -> None:
    """Build the python stubs"""
    outputfile.parent.mkdir(parents=True, exist_ok=True)
    run([
        "python3",
        "-m",
        "pybind11_stubgen",
        "--output-dir",
        str(outputfile.parent),
        "--ignore-all-errors",
        "libaster",
    ])


if __name__ == "__main__":
    assert len(sys.argv[1:]) == 1, "exactly one argument is expected!"
    build_pyi(Path(sys.argv[1]))
