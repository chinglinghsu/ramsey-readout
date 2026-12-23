"""Compare the generated data to the archived finite-block calculations."""
import csv
import math
from pathlib import Path
import sys

ref = Path(__file__).resolve().parent / "reference"
out = Path(sys.argv[1])


def same(a, b, tol):
    if a == b:
        return True
    try:
        return math.isclose(float(a), float(b), abs_tol=tol, rel_tol=0)
    except ValueError:
        return False


for path in sorted(ref.glob("*.csv")):
    with path.open() as f, (out / path.name).open() as g:
        for i, (expected, actual) in enumerate(zip(csv.reader(f), csv.reader(g), strict=True), 1):
            for j, (a, b) in enumerate(zip(expected, actual, strict=True), 1):
                tol = 1e-7 if (path.name, j) == ("visibility.csv", 3) else 1e-9
                if (a != b if path.name == "joint.csv" and j in (3, 4) else not same(a, b, tol)):
                    raise ValueError(f"{path.name} row {i} column {j}: expected {a}, got {b}")
        print(path.name, i, "lines verified")


def thresholds(path, label):
    return [float(s.split()[-1]) for s in path.read_text().splitlines() if s.startswith(label)]


for name, label, count in [("curves.txt", "break-even V", 2), ("window.txt", "crossing", 1)]:
    expected, actual = (thresholds(root / name, label) for root in (ref, out))
    if len(expected) != count or len(actual) != count or max(abs(a-b) for a,b in zip(expected,actual)) > 1e-9:
        raise ValueError(f"{name}: {expected} vs {actual}")
    print(label, actual)

for name in ("joint", "memory", "circuits", "window"):
    if not (out / (name + ".pdf")).read_bytes().startswith(b"%PDF-"):
        raise ValueError(name)
print("All checks passed.")
