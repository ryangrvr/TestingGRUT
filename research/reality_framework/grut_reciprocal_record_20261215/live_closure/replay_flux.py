"""Reproduce both registered finite-group mixing attempts and summarize their samples."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys
import tempfile


def tasks():
    for length, time, open_replicas in ((4, 8, 30), (6, 12, 44), (6, 18, 50), (8, 16, 54)):
        for start in (0, 1):
            if time != 18:
                yield length, time, .42, 1, 600, 500, start, False
            yield length, time, 1.6, 17, 2000, 800, start, False
            yield length, time, 1.6, open_replicas, 5000, 1200, start, True


def run(args):
    location = Path(__file__).resolve().parent
    args.raw.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as temporary:
        binary = Path(temporary) / "flux_exchange"
        subprocess.run([args.cxx, "-std=c++17", "-O3", "-ffp-contract=off",
                        str(location / "flux_exchange.cpp"), "-o", str(binary)], check=True)

        def sample(task):
            length, time, beta, replicas, burn, count, start, open_replica = task
            prefix = "open_" if open_replica else ""
            file = args.raw / f"{prefix}l{length}_t{time}_b{round(100*beta)}_h{start}.dat"
            inputs = (length, time, beta, replicas, burn, count, 4, start, file, int(open_replica))
            subprocess.run([str(binary), *map(str, inputs)], check=True, stdout=subprocess.DEVNULL)
            print(file.name, flush=True)

        with ThreadPoolExecutor(args.jobs) as workers:
            # Schedule the largest runs first.
            for _ in workers.map(sample, sorted(tasks(), key=lambda x: x[0]**3*x[1]*x[3], reverse=True)):
                pass
    subprocess.run([sys.executable, "-B", str(location / "flux_exchange_summary.py"),
                    "--input-directory", str(args.raw), "--output", str(args.output)], check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--raw", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--cxx", default="g++")
    run(parser.parse_args())


if __name__ == "__main__":
    main()
