"""Re-run HF-R01 without writing into the archive. Python 3.8+."""
import csv
import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

source = Path(__file__).resolve().parent / "HF-R01"


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.reader(stream))


def equal(a, b):
    if a == b:
        return True
    try:
        return math.isclose(float(a), float(b), rel_tol=1e-10, abs_tol=1e-10)
    except ValueError:
        return False


def compare(expected, actual):
    left, right = rows(expected), rows(actual)
    if not left or len(left) != len(right) or left[0] != right[0]:
        raise ValueError(f"{expected.name}: header or row count changed")
    for i, (a, b) in enumerate(zip(left, right), 1):
        if len(a) != len(b) or not all(map(equal, a, b)):
            raise ValueError(f"{expected.name} row {i}: expected {a}, got {b}")
    print(f"PASS {expected.name} ({len(left)-1} rows)")


def main():
    with tempfile.TemporaryDirectory() as tmp:
        script = Path(tmp) / "hf_l0.py"
        shutil.copyfile(source / script.name, script)
        subprocess.run([sys.executable, str(script)], cwd=tmp, check=True,
                       stdout=subprocess.DEVNULL)
        for name in ("loads.csv", "sensitivity.csv", "tec.csv", "recovery.csv"):
            compare(source / name, Path(tmp) / name)


if __name__ == "__main__":
    main()
