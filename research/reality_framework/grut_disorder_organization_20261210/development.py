"""Local coordinated growth from unordered unused records, with a full resource ledger."""

import argparse
from collections import Counter, deque
import hashlib
import json
from math import ceil, factorial, log, log2
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parent
SIZES = (64, 512, 4096, 32768)
TRIALS = 8


class GrowingRecords:
    def __init__(self, n, seed):
        self.n = n
        self.seed = seed
        self.active = [False] * n
        self.active[seed] = True
        self.incoming = [[-1] * 3 for _ in range(n)]
        self.outgoing = [[-1] * 3 for _ in range(n)]
        self.boundary = [[True] * 3 for _ in range(n)]
        self.count = 1
        self.frontier = []
        self.frontier_index = [-1] * (3 * n)
        for i in range(3):
            self.change_frontier(seed, i, True)

    def parents(self, site, direction):
        if not self.active[site] or self.outgoing[site][direction] >= 0:
            return None
        parents = [(site, direction)]
        for other in range(3):
            if other == direction or self.boundary[site][other]:
                continue
            previous = self.incoming[site][other]
            if previous < 0:
                raise ValueError("Boundary and incoming record disagree")
            forward = self.outgoing[previous][direction]
            if forward < 0 or self.outgoing[forward][other] >= 0:
                return None
            parents.append((forward, other))
        return parents

    def change_frontier(self, site, direction, legal):
        handle = 3 * site + direction
        index = self.frontier_index[handle]
        if legal and index < 0:
            self.frontier_index[handle] = len(self.frontier)
            self.frontier.append(handle)
        elif not legal and index >= 0:
            replace = self.frontier.pop()
            if index < len(self.frontier):
                self.frontier[index] = replace
                self.frontier_index[replace] = index
            self.frontier_index[handle] = -1

    def nearby(self, changed):
        affected = set(changed)
        level = set(changed)
        for _ in range(2):
            next_level = set()
            for site in level:
                for other in self.incoming[site] + self.outgoing[site]:
                    if other >= 0 and other not in affected:
                        next_level.add(other)
            affected.update(next_level)
            level = next_level
        return affected

    def refresh(self, affected):
        for site in sorted(affected):
            for direction in range(3):
                self.change_frontier(site, direction, self.parents(site, direction) is not None)

    def collision(self, site, direction, child, occupied=False):
        if not occupied:
            parents = self.parents(site, direction)
            if self.active[child] or parents is None:
                return False
            self.active[child] = True
            self.boundary[child] = self.boundary[site].copy()
            self.boundary[child][direction] = False
            for parent, color in parents:
                self.outgoing[parent][color] = child
                self.incoming[child][color] = parent
            self.count += 1
            self.refresh(self.nearby([child] + [parent for parent, _ in parents]))
            return True

        # Only the matching maximal child can return the deposited quantum.
        if (not self.active[site] or not self.active[child] or child == self.seed
                or self.outgoing[site][direction] != child
                or any(other >= 0 for other in self.outgoing[child])):
            return True
        parents = [parent for parent in self.incoming[child] if parent >= 0]
        affected = self.nearby([child, *parents])
        for color, parent in enumerate(self.incoming[child]):
            if parent >= 0:
                self.outgoing[parent][color] = -1
        self.incoming[child] = [-1] * 3
        self.boundary[child] = [True] * 3
        self.active[child] = False
        self.count -= 1
        self.refresh(affected)
        return False

    def verify_frontier(self):
        directly_checked = {
            3 * site + direction
            for site in range(self.n)
            for direction in range(3)
            if self.parents(site, direction) is not None
        }
        if directly_checked != set(self.frontier) or len(self.frontier) != len(directly_checked):
            raise ValueError("Incremental local frontier differs from direct check")

    def coordinates(self):
        # Coordinate assignment happens only here, after development.
        coordinates = {self.seed: (0, 0, 0)}
        queue = [self.seed]
        for site in queue:
            for color, child in enumerate(self.outgoing[site]):
                if child >= 0:
                    coordinate = list(coordinates[site])
                    coordinate[color] += 1
                    coordinate = tuple(coordinate)
                    if child not in coordinates:
                        coordinates[child] = coordinate
                        queue.append(child)
                    elif coordinates[child] != coordinate:
                        raise ValueError("Two acquired paths disagree")
        if len(coordinates) != self.count or len(set(coordinates.values())) != self.count:
            raise ValueError("Connectivity or distinctness failed")
        sites = {coordinate: site for site, coordinate in coordinates.items()}
        for site, coordinate in coordinates.items():
            for color in range(3):
                forward = list(coordinate)
                forward[color] += 1
                if self.outgoing[site][color] != sites.get(tuple(forward), -1):
                    raise ValueError("Missing link between neighboring active records")
                back = list(coordinate)
                back[color] -= 1
                if self.boundary[site][color] != (coordinate[color] == 0):
                    raise ValueError("Acquired boundary flag failed")
                if coordinate[color] > 0 and tuple(back) not in sites:
                    raise ValueError("Development created a hole in its prefix")
                if self.incoming[site][color] != sites.get(tuple(back), -1):
                    raise ValueError("Incoming link failed")
        return coordinates

    def bulk_distances(self):
        # An exact graph-only distance to the first missing lattice neighbor.
        boundary = [
            site for site in range(self.n)
            if self.active[site] and -1 in (self.incoming[site] + self.outgoing[site])
        ]
        distances = {site: 0 for site in boundary}
        queue = deque(boundary)
        while queue:
            site = queue.popleft()
            for neighbor in self.incoming[site] + self.outgoing[site]:
                if neighbor >= 0 and neighbor not in distances:
                    distances[neighbor] = distances[site] + 1
                    queue.append(neighbor)
        return distances

    def walk_moments(self, site, radius):
        # A nearest-neighbor quantum hopping Hamiltonian has these powers as
        # the Taylor coefficients of its return amplitude, with unit hopping.
        paths = {site: 1}
        moments = [1]
        for _ in range(2 * radius):
            updated = Counter()
            for vertex, count in paths.items():
                for neighbor in self.incoming[vertex] + self.outgoing[vertex]:
                    if neighbor >= 0:
                        updated[neighbor] += count
            paths = updated
            moments.append(paths.get(site, 0))
        return moments


def cubic_return_moment(order):
    if order % 2:
        return 0
    m = order // 2
    return sum(
        factorial(order) // (factorial(a)**2 * factorial(b)**2 * factorial(m - a - b)**2)
        for a in range(m + 1) for b in range(m - a + 1)
    )


def one_growth(n, trial):
    random = np.random.default_rng(0x1be0c83 + 100 * n + trial)
    unused = random.permutation(n).tolist()
    system = GrowingRecords(n, unused.pop())
    tape_limit = ceil(300 * n * n * (1 + log(n)))
    ticks = 0
    deposited = 0
    while unused:
        eligible = len(system.frontier)
        if not eligible:
            raise ValueError("No available developmental frontier")
        success_probability = eligible * len(unused) / (3 * n * n)
        delay = int(random.geometric(success_probability))
        if ticks + delay > tape_limit:
            ticks = tape_limit
            break
        ticks += delay
        site, direction = divmod(system.frontier[int(random.integers(eligible))], 3)
        if not system.collision(site, direction, unused.pop()):
            raise ValueError("Selected frontier failed to attach a fresh record")
        deposited += 1
        if n <= 64:
            system.verify_frontier()
    system.verify_frontier()
    if deposited + len(unused) != n - 1:
        raise ValueError("Energy ledger failed")
    coords = system.coordinates()
    shells = Counter(sum(coordinate) for coordinate in coords.values())
    simplex = 0
    while shells.get(simplex + 1, 0) == (simplex + 2) * (simplex + 3) // 2:
        simplex += 1
    distances = system.bulk_distances()
    radius = max(distances.values())
    center = min(site for site, value in distances.items() if value == radius)
    moments = system.walk_moments(center, radius)
    if moments != [cubic_return_moment(order) for order in range(2 * radius + 1)]:
        raise ValueError("Independent transport moment failed")
    return {
        "n": n,
        "trial": trial,
        "active_records": system.count,
        "complete": not unused,
        "initial_free_energy_quanta": n - 1,
        "deposited_energy_quanta": deposited,
        "remaining_energy_quanta": len(unused),
        "instruction_ticks_used": ticks,
        "finite_tape_capacity": tape_limit,
        "complete_octant_simplex_depth": simplex,
        "maximum_complete_cubic_radius": radius,
        "interior_fraction_radius_one": sum(value >= 1 for value in distances.values()) / system.count,
        "interior_fraction_radius_two": sum(value >= 2 for value in distances.values()) / system.count,
        "checked_return_moments": moments,
    }


def run():
    trials = [one_growth(n, trial) for n in SIZES for trial in range(TRIALS)]
    summaries = []
    for n in SIZES:
        sample = [row for row in trials if row["n"] == n]
        radii = [row["maximum_complete_cubic_radius"] for row in sample]
        tape_limit = sample[0]["finite_tape_capacity"]
        summaries.append({
            "n": n,
            "completed": sum(row["complete"] for row in sample),
            "radii": radii,
            "median_radius": float(np.median(radii)),
            "mean_fraction_radius_one": float(np.mean([row["interior_fraction_radius_one"] for row in sample])),
            "mean_fraction_radius_two": float(np.mean([row["interior_fraction_radius_two"] for row in sample])),
            "median_raw_instruction_ticks": float(np.median([row["instruction_ticks_used"] for row in sample])),
            "tape_capacity": tape_limit,
            "declared_tape_information_capacity_bits": tape_limit * (1 + log2(3 * n * n)),
        })
    return {
        "protocol_sha256": hashlib.sha256((ROOT / "DEVELOPMENT_PROTOCOL.md").read_bytes()).hexdigest(),
        "summaries": summaries,
        "all_completed_gate": all(row["complete"] for row in trials),
        "nondecreasing_radius_gate": all(
            first["median_radius"] <= second["median_radius"]
            for first, second in zip(summaries[:-1], summaries[1:], strict=True)
        ),
        "largest_radius_gate": sum(radius >= 2 for radius in summaries[-1]["radii"]) >= 7,
        "trials": trials,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(result, encoding="utf-8")
    else:
        print(result, end="")
