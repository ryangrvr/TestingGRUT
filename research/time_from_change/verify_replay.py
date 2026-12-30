"""Compare replay files with this archive. This is a post-score check."""
import csv
import json
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
FILES = ("checks.json availability.csv rates.csv score.json "
         "onset.json port_checks.csv port_delivery.csv port_score.json "
         "ruler.csv ruler_checks.json ruler_score.json "
         "early.csv batches.csv early_score.json").split()


def compare(a, b, where, differences):
    if type(a) is not type(b):
        raise ValueError(f"{where} changed type")
    if isinstance(a, dict):
        if a.keys() != b.keys():
            raise ValueError(f"{where} changed keys")
        for k in a:
            compare(a[k], b[k], f"{where}.{k}", differences)
    elif isinstance(a, list):
        for i, (x, y) in enumerate(zip(a, b, strict=True)):
            compare(x, y, f"{where}[{i}]", differences)
    elif a != b:
        if isinstance(a, float):
            u, v = a, b
        elif isinstance(a, str) and any(s in a.lower() for s in (".", "e")):
            # Floating CSV fields can vary in their final digits.
            try:
                u, v = float(a), float(b)
            except ValueError:
                raise ValueError(f"{where} changed from {a!r} to {b!r}") from None
        else:
            raise ValueError(f"{where} changed from {a!r} to {b!r}")
        if not (math.isfinite(u) and math.isfinite(v)
                and math.isclose(u, v, rel_tol=1e-10, abs_tol=1e-12)):
            raise ValueError(f"{where} changed from {a!r} to {b!r}")
        differences.append((abs(u-v), where))


def read(path):
    if path.suffix == ".csv":
        with path.open(newline="") as f:
            return list(csv.reader(f))
    return json.loads(path.read_text())


def main(other):
    if other.resolve() == HERE:
        raise SystemExit("Give the directory of a separate replay.")
    identical = 0
    differences = []
    for name in FILES:
        a, b = HERE/name, other/name
        if a.read_bytes() == b.read_bytes():
            identical += 1
        else:
            compare(read(a), read(b), name, differences)
    print(f"{len(FILES)} checked, {identical} byte-identical, "
          f"{len(differences)} tolerated numeric differences")
    if differences:
        print("Largest absolute difference and location", max(differences))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python3 verify_replay.py REPLAY_DIRECTORY")
    main(Path(sys.argv[1]))
