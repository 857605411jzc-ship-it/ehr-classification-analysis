import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from time import strftime

MODULES = {
    "study": ("experiment.py", "verify_laws.py", "diagnostic.py"),
    "identification": ("verify.py",),
    "general": ("run.py", "boundary.py", "fairness.py"),
    "support": ("run.py", "verify.py"),
    "synthetic": ("study.py", "boundaries.py"),
}


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    parser = argparse.ArgumentParser(description="Run the synthetic models and numerical checks.")
    parser.add_argument("--out", type=Path, default=Path(strftime("results_%Y%m%d_%H%M%S")))
    dest = parser.parse_args().out.resolve()
    dest.mkdir(exist_ok=False, parents=True)
    root = Path(__file__).resolve().parent
    env = dict(
        os.environ,
        PYTHONDONTWRITEBYTECODE="1",
        PYTHONUTF8="1",
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
    )
    with tempfile.TemporaryDirectory(dir=dest) as tmp:
        for name, scripts in MODULES.items():
            current = Path(tmp) / name
            current.mkdir()
            for src in (root / name).glob("*.py"):
                shutil.copyfile(src, current / src.name)
            for filename in scripts:
                subprocess.run(
                    [sys.executable, "-B", "-X", "utf8", filename],
                    cwd=current,
                    env=env,
                    check=True,
                )
            (current / "results").rename(dest / name)


if __name__ == "__main__":
    main()
