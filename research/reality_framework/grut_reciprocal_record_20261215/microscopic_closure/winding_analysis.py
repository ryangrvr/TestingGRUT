"""Replay and score the target series, global updates and winding sentinels."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import itertools
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "live_closure"))
from flux_exchange_summary import (arm, conditional_readout, coulomb_readout, effective_photon,
                                   estimate, input_data, stiffness, winding_bound)
from projected_sheets import write_templates


BETA = 1.6
STARTS = ("cold", "random", "spatial winding", "spatial-temporal winding")


def schedule():
    for length, replicas in ((4, 30), (6, 42), (8, 54)):
        for start in range(4):
            yield "w", length, replicas, start, 4200, 1200, 0, 0
    for length, replicas in ((6, 54), (8, 68)):
        for start in (0, 1):
            yield "b", length, replicas, start, 6500, 1600, 1, 0
    for start in (0, 1):
        yield "d", 8, 54, start, 4200, 1200, 0, 1


def harmonic_schedule(projected=False, confirm=False):
    if confirm:
        for start in (0, 1):
            yield 4, 0., start
        for twist in (0., .5):
            for start in ((0, 1, 2, 3) if twist == 0. else (0, 1, 3)):
                yield 8, twist, start
        return
    for length in ((6, 8) if projected else (4, 6, 8)):
        for twist in (0., .5):
            for start in ((0, 1, 2) if twist == 0. and not projected else (0, 1)):
                yield length, twist, start


def replay(args):
    args.raw.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as temporary:
        executable = Path(temporary) / "winding_exchange"
        source = "harmonic_heatbath.cpp" if args.harmonic else "winding_exchange.cpp"
        subprocess.run([args.cxx, "-std=c++17", "-O3", "-ffp-contract=off",
                        str(HERE / source), "-o", str(executable)], check=True)
        if args.projected:
            for length in ((4, 8) if args.confirm else (6, 8)):
                write_templates(length, Path(temporary)/f"sheets{length}.dat")

        def simulate(task):
            if args.harmonic:
                length, twist, start = task
                label = "s" if args.confirm else ("q" if args.ribbons else ("g" if args.projected else "h"))
                file = args.raw / f"{label}_l{length}_t{round(twist*10)}_s{start}.dat"
                burn = 3600 if args.ribbons else (1600 if args.projected else 1200)
                if args.confirm and length == 8:
                    burn = 12000
                params = [length, BETA, burn, 1200, 3, 1 if start == 3 else start, twist, file]
                if args.projected:
                    params.append(Path(temporary)/f"sheets{length}.dat")
                if args.ribbons:
                    params.append(1)
                if args.confirm:
                    params.append(3179 if start == 3 else 0)
            else:
                name, length, replicas, start, burn, samples, bias, audit = task
                file = args.raw / f"{name}_l{length}_s{start}.dat"
                params = [length, 2*length, BETA, replicas, burn, samples, 4, start, file, bias, audit]
            arguments = [str(executable), *map(str, params)]
            subprocess.run(arguments, check=True, stdout=subprocess.DEVNULL)
            print(file.name, flush=True)

        tasks = (sorted(harmonic_schedule(args.projected, args.confirm), reverse=True) if args.harmonic else
                 sorted(schedule(), key=lambda s:s[1]**4*s[2]*s[4], reverse=True))
        with ThreadPoolExecutor(args.jobs) as workers:
            for _ in workers.map(simulate, tasks):
                pass


def read_metadata(path):
    diagnostics = []
    result = {}
    for line in path.read_text().splitlines():
        marker, *values = line.split()
        if marker == "H":
            counts = np.array([int(x) for x in values]).reshape(-1, 2)
            result["helical_acceptances_by_replica"] = (counts[:, 0]/counts[:, 1]).tolist()
        elif marker == "I":
            result["prepared_initial_windings"] = [float(x) for x in values]
        elif marker == "T":
            found, exits, entries, nonzero = map(int, values)
            result.update(first_seen_neutral_sweep=None if found < 0 else found,
                          sampled_postburn_departures=exits, sampled_postburn_returns=entries,
                          nonneutral_target_samples=nonzero)
        elif marker == "D":
            diagnostics.append((int(values[0]), float(values[1])))
    return result, np.array(diagnostics)


def report(raw):
    result = []
    for trial, lengths, starts in (("w", (4, 6, 8), range(4)), ("b", (6, 8), (0, 1))):
        for length in lengths:
            found = []
            samples = []
            for start in starts:
                path = raw / f"{trial}_l{length}_s{start}.dat"
                stats, series = arm(path, length, 2*length)
                extra, _ = read_metadata(path)
                stats.update(extra, initial_preparation=STARTS[start],
                             selected_near_zero_winding=conditional_readout(series, length, 2*length))
                assert "helical_acceptances_by_replica" in extra
                assert stats["helical_acceptances_by_replica"][0] == 1
                found.append(stats)
                samples.append(series)
            failures = []
            for a, b in itertools.combinations(found, 2):
                blocked = np.hypot(a["stiffness_block_error"], b["stiffness_block_error"])
                difference = abs(a["stiffness"] - b["stiffness"])
                winding = abs(a["fraction_all_windings_within_tenth"] - b["fraction_all_windings_within_tenth"])
                if difference > .03 + 4*blocked or winding > .05:
                    failures.append([a["initial_preparation"], b["initial_preparation"]])
            row = {"spatial_length": length, "temporal_length": 2*length, "beta": BETA,
                   "ladder": "single cut" if trial == "w" else "single cut with auxiliary line source",
                   "free_lattice_photon_frequency": float(2*np.arcsinh(np.sin(np.pi/length))),
                   "monopole_free_winding_probability_bound": winding_bound(length, 2*length, BETA),
                   "unfiltered_start_disagreements": failures, "target_runs": found}
            if not failures:
                volume = 2*length**4
                value, uncertainty = estimate(samples, lambda a: stiffness(a, volume).mean())
                waves, waves_error = estimate(samples, lambda a: a[:, 24:28].mean(axis=0))
                combined = {"stiffness": value, "stiffness_block_error": uncertainty,
                            "magnetic_correlator_block_errors": waves_error,
                            "effective_lattice_photon_gap": effective_photon(waves, 2*length)}
                combined.update(coulomb_readout(samples, length, 2*length))
                row["unfiltered_compatible_start_combination"] = combined
            result.append(row)

    audited = []
    for start in (0, 1):
        audited_path = raw / f"d_l8_s{start}.dat"
        ref, _, _, _ = input_data(raw / f"w_l8_s{start}.dat")
        series, _, _, digest = input_data(audited_path)
        difference = float(np.max(abs(ref-series)))
        assert difference < 1e-12
        _, diagnostics = read_metadata(audited_path)
        assert len(diagnostics) == len(series)
        free = diagnostics[:, 0] == 0
        neutral = np.max(abs(series[:, 18:24]), axis=1) < .1
        weights = diagnostics[:, 1]
        audited.append({"start": STARTS[start], "raw_audit_sha256": digest,
                        "unchanged_periodic_series_absolute_defect": difference,
                        "principal_lift_monopole_free_fraction": float(np.mean(free)),
                        "conditional_villain_lift_monopole_free_weight_lower_estimate": float(np.mean(free*weights)),
                        "conditional_villain_lift_neutral_and_monopole_free_lower_estimate": float(np.mean((free & neutral)*weights)),
                        "conditional_villain_lift_wound_and_monopole_free_lower_estimate": float(np.mean((free & ~neutral)*weights))})
    return {"periodic_targets": result, "principal_lift_audit_of_single_cut_L8": audited}


def harmonic_report(raw, projected=False, ribbons=False, confirm=False):
    rows = []
    arms = {}
    for length, twist, start in harmonic_schedule(projected, confirm):
        arms.setdefault((length, twist), []).append(start)
    for length, twist in arms:
        stats, raw_series = [], []
        for start in arms[(length, twist)]:
            label = "s" if confirm else ("q" if ribbons else ("g" if projected else "h"))
            path = raw / f"{label}_l{length}_t{round(twist*10)}_s{start}.dat"
            series, _, _, digest = input_data(path)
            lines = [line.split() for line in path.read_text().splitlines()]
            metadata = {line[0]: line[1:] for line in lines if line[0] not in ("M", "D")}
            monopoles = [float(line[1]) for line in lines if line[0] == "D"]
            neutral, minus_one, transitions = map(int, metadata["S"])
            other = len(series) - neutral - minus_one
            energies = series[:, 24:28].mean(axis=0)
            value, uncertainty = estimate([series], lambda a: stiffness(a, 2*length**4).mean())
            results = {"initial_preparation": ("cold", "random", "two flux units", "independent random")[start],
                       "initial_windings": [float(x) for x in metadata["I"]], "raw_sha256": digest,
                       "helicity_by_orientation": stiffness(series, 2*length**4).tolist(),
                       "mean_helicity": value, "mean_helicity_block_error": uncertainty,
                       "temporal_winding_sector_populations_0_minus1_other": [neutral, minus_one, other],
                       "recorded_temporal_sector_transitions": transitions,
                       "accepted_harmonic_changes_by_orientation": [int(x) for x in metadata["J"]],
                       "mean_monopole_density": float(np.mean(monopoles)),
                       "monopole_free_sample_fraction": float(np.mean(np.array(monopoles)==0)),
                       "effective_transverse_photon_gap": effective_photon(energies, 2*length)}
            if projected:
                results["accepted_compensated_sheets"], results["attempted_compensated_sheets"] = map(int, metadata["P"])
            if ribbons:
                results["accepted_wrapped_ribbons"], results["attempted_wrapped_ribbons"] = map(int, metadata["Q"])
            if twist == 0.:
                results.update(coulomb_readout([series], length, 2*length))
            stats.append(results)
            raw_series.append(series)
        row = {"spatial_length": length, "temporal_length": 2*length, "beta": BETA, "gauge_group_order": 1152,
               "algorithm": ("harmonic, compensated elementary and ribbon monopole moves" if ribbons else
                             ("harmonic and compensated elementary monopole moves" if projected else "harmonic moves")),
               "external_flux_quanta": twist,
               "free_lattice_photon_frequency": float(2*np.arcsinh(np.sin(np.pi/length))),
               "unfiltered_periodic_results": stats}
        conflicts = []
        for a, b in itertools.combinations(stats, 2):
            error = np.hypot(a["mean_helicity_block_error"], b["mean_helicity_block_error"])
            if (abs(a["mean_helicity"] - b["mean_helicity"]) > .03 + 4*error
                    or abs(a["monopole_free_sample_fraction"]-b["monopole_free_sample_fraction"]) > .05):
                conflicts.append([a["initial_preparation"], b["initial_preparation"]])
        row["unfiltered_start_disagreements"] = conflicts
        if twist == 0. and not conflicts:
            value, uncertainty = estimate(raw_series, lambda a: stiffness(a, 2*length**4).mean())
            gap, gap_error = estimate(raw_series, lambda a: effective_photon(a[:, 24:28].mean(axis=0), 2*length))
            pooled = {"mean_helicity": value, "helicity_block_error": uncertainty,
                      "effective_transverse_photon_gap": gap, "transverse_gap_block_error": gap_error}
            pooled.update(coulomb_readout(raw_series, length, 2*length))
            row["unfiltered_combination"] = pooled
        rows.append(row)
    return {"harmonic_heatbath_targets": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--replay", action="store_true")
    parser.add_argument("--harmonic", action="store_true")
    parser.add_argument("--projected", action="store_true")
    parser.add_argument("--ribbons", action="store_true")
    parser.add_argument("--confirm", action="store_true")
    parser.add_argument("--cxx", default="g++")
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    assert not args.projected or args.harmonic
    assert not args.ribbons or args.projected
    assert not args.confirm or args.ribbons
    if args.replay:
        replay(args)
    values = harmonic_report(args.raw, args.projected, args.ribbons, args.confirm) if args.harmonic else report(args.raw)
    args.output.write_text(json.dumps(values, indent=2) + "\n")


if __name__ == "__main__":
    main()
