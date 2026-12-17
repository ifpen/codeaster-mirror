"""
Generate the Python stubs of the compiled module of code_aster.
"""

import shutil
import sys
from pathlib import Path
from subprocess import run

MODULE = "code_aster._core._libaster"


def build_pyi(outputdir: Path) -> None:
    """Build the python stubs into `outputdir/code_aster/_core/_libaster`"""
    outputdir.mkdir(parents=True, exist_ok=True)
    shutil.rmtree(outputdir / MODULE.split(".")[0], ignore_errors=True)
    run([
        "python3",
        "-m",
        "pybind11_stubgen",
        "--output-dir",
        str(outputdir),
        "--ignore-all-errors",
        MODULE,
    ])


if __name__ == "__main__":
    assert len(sys.argv[1:]) == 1, "exactly one argument is expected!"
    build_pyi(Path(sys.argv[1]))
