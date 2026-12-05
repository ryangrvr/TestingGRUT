"""Rerun the frozen experiments in fresh paths and check every result field."""

import argparse
import json
import math
import os
from pathlib import Path
import subprocess
import sys


REPLAYS = {
    "assembly.py": "ASSEMBLY_RESULTS.json",
    "renewal.py": "RENEWAL_RESULTS.json",
    "combined.py": "COMBINED_RESULTS.json",
    "release_signal.py": "RELEASE_RESULTS.json",
    "branching.py": "BRANCHING_RESULTS.json",
    "coordination.py": "COORDINATION_RESULTS.json",
    "physical_oracle.py": "ORACLE_RESULTS.json",
    "rank_free.py": "RANK_FREE_RESULTS.json",
    "rate_sensitivity.py": "RATE_RESULTS.json",
}


def compare(saved, fresh, location=""):
    if isinstance(saved, dict) and isinstance(fresh, dict) and saved.keys() == fresh.keys():
        return sum(compare(saved[key], fresh[key], f"{location}.{key}")
                   for key in saved)
    if isinstance(saved, list) and isinstance(fresh, list) and len(saved) == len(fresh):
        return sum(compare(a, b, f"{location}[{i}]")
                   for i, (a, b) in enumerate(zip(saved, fresh)))
    if isinstance(saved, float) and isinstance(fresh, float):
        if math.isclose(saved, fresh, abs_tol=1e-10, rel_tol=1e-9):
            return 1
    elif type(saved) is type(fresh) and saved == fresh:
        return 1
    raise ValueError(f"{location}: archived {saved!r}, replayed {fresh!r}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    output_dir = args.out.resolve()
    source_dir = Path(__file__).resolve().parent
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    checks = {}
    for script, name in REPLAYS.items():
        output = output_dir / name
        with (output_dir / f"{Path(script).stem}.log").open("w") as logger:
            subprocess.run([sys.executable, "-B", str(source_dir/script), "--output", str(output)],
                           check=True, stdout=logger, stderr=subprocess.STDOUT, env=env)
        original = (source_dir/name).read_bytes()
        fresh = output.read_bytes()
        checks[name] = {"same_bytes": original == fresh,
                        "scalar_fields_checked": compare(json.loads(original),
                                                         json.loads(fresh), name)}
        print(name, checks[name], flush=True)
    (output_dir/"REPLAY_CHECKS.json").write_text(json.dumps(checks, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
