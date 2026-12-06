#!/usr/bin/env python3
"""Form a clasp contact and evaluate its reflection-controlled record."""

import argparse
from dataclasses import replace
import hashlib
import json
import os
from pathlib import Path
import platform
import sys

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
import scipy
from scipy import sparse
from scipy.sparse.linalg import expm_multiply

from routes import PairSector, accumulated, covariance, derive_frame, edge_image, graph_stabilizers, max_entry, formed_gates
from square_audit import square_audit


HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "grut_selective_contact_20261205"
sys.path.insert(0, str(BASE))
from model import ARM_PAIRS, CLASPS, HELD_STAGES, PROFILES, Apparatus, Frame, Law, WRITTEN


FORM = Law(native_rate=.01, native_clasp_conduction=0.)
TIMES = np.arange(41) / 2.
EARLY = (28, 30, 32)
WINDOW = (32, 34, 36)
ROOT = (0, 3)
PARKED = (6, 7)
UNIT_FORK = 1. / np.sqrt(2.)


def sparse_max(x):
    return max_entry(x.data)


def geometry_audit(app):
    arms = frozenset(e for block in ARM_PAIRS for e in block)
    native = arms | frozenset(CLASPS)
    formed = app.graph(Frame(3, (0, 0)), written=True)
    r = derive_frame(formed, *ROOT)
    g = graph_stabilizers(arms, native, formed)
    assert {name: len(segment) for name, segment in g.items()} == {
        "joined_unmarked": 12, "preserving_both_stages": 4, "marked_apices": 2}
    assert r["reflection"][:6] in g["marked_apices"]
    try:
        derive_frame(native, *ROOT)
    except ValueError:
        pass
    else:
        raise AssertionError("Accepted a route using disconnected native clasps")
    other = arms | {(1, 4), (2, 5)}
    other_r = derive_frame(other, *ROOT)
    assert set(other_r["routes"][1]) != set(r["routes"][1])
    assert other_r["reflection"] == r["reflection"]
    p = r["reflection"]
    permute = np.array([j * (HELD_STAGES + app.n_particle) + x
                        for j in range(len(app.frames))
                        for x in (*range(HELD_STAGES), *(HELD_STAGES + p[k] if k < 6 else HELD_STAGES + k
                                                        for k in range(app.n_particle)))])
    errors = {}
    for probe in PROFILES:
        h = app.hamiltonian(FORM, probe)
        errors[probe] = sparse_max(h[permute, :][:, permute] - h)
        assert errors[probe] < 1.e-13
    return {"armed_star_edges": sorted(arms), "pre_exchange_edges": sorted(native), "formed_edges": sorted(formed),
            "stabilizers": g, "formed_routes": r, "other_matching_routes": other_r,
            "formed_port_commutation_errors": errors}


def prepare_matter(app, case, *, incoming=None, edges=None):
    fock = PairSector(8)
    support = app.graph(Frame(3, (0, 0)), written=True) if edges is None else edges
    frame = derive_frame(support, *ROOT, incoming)
    gates = formed_gates(fock, support, *ROOT, frame["incoming"], spectator=case != "bare",
                         breaker=case == "broken", transport=case != "identity")
    x = PARKED if case == "parked" else ROOT
    vec = fock.state(x)
    maps = [accumulated(gates, path) for path in frame["routes"]]
    last = [segment[-1] @ vec for segment in maps]
    middle = maps[0][2] @ vec
    phase = np.vdot(last[0], last[1])
    expected = -1. if case in ("active", "bare", "contact_cut") else 1.
    assert max(abs(phase - expected), max_entry(last[0] - vec), max_entry(last[1] - phase * vec)) < 1.e-13
    refl = fock.lift(frame["reflection"])
    err = covariance(fock, gates, [frame["reflection"]])
    positive = np.vdot(middle, refl @ middle).real
    expected_mid = -1. if case not in ("parked", "identity") else 1.
    assert abs(positive - expected_mid) < 1.e-13
    assert (err > 1.) if case == "broken" else (err < 1.e-13)
    halves = [accumulated(gates, segment)[-1] for segment in (frame["half"], frame["mirrored_half"])]
    mid_pos = fock.index[frame["midpoint"]]
    details = {"matter": list(x), "relative_phase_factor": expected, "covariance_error": err,
               "middle_reflection_eigenvalue": float(positive),
               "midpoint_occupied_as_required": float(abs(middle[mid_pos]) ** 2),
               "forward_midpoint_amplitude": [float(middle[mid_pos].real), float(middle[mid_pos].imag)],
               "mirror_gate_product_error": max_entry(halves[1] - refl @ halves[0] @ refl.T.conj())}
    return fock, gates, frame, maps, vec, expected, details


def work_slots(app):
    entry = app.index[Frame(6, (0, 0))]
    arms = (tuple(range(entry + 1, entry + 7)), tuple(range(entry + 7, entry + 13)))
    detector = entry + 13
    return entry, arms, detector


def output_banks(app, complementary):
    _, _, detector = work_slots(app)
    n = len(app.frames)
    if not complementary:
        return (tuple(range(detector, n)),)
    length = (n - detector) // 2
    assert length == 13
    return tuple(tuple(range(detector + j * length, detector + (j + 1) * length)) for j in range(2))


def clock_links(app, chi, complementary):
    entry, arms, _ = work_slots(app)
    n = len(app.frames)
    x = np.zeros((n, n))
    for addresses in arms:
        prior = entry
        for k, address in enumerate(addresses):
            x[address, prior] = x[prior, address] = UNIT_FORK if not k else 1.
            prior = address
    for q, bank in enumerate(output_banks(app, complementary)):
        detector = bank[0]
        for side, addresses in enumerate(arms):
            scale = chi * (-1.) ** q if side else 1.
            x[detector, addresses[-1]] = x[addresses[-1], detector] = UNIT_FORK * scale
        for j, k in zip(bank[:-1], bank[1:], strict=True):
            x[j, k] = x[k, j] = 1.
    return sparse.csr_matrix(x)


def prefix(app, law, probe, *, vacuum):
    h = app.hamiltonian(law, probe, vacuum=vacuum)
    entry, _, _ = work_slots(app)
    n = len(app.frames)
    width = h.shape[0] // n
    x = np.zeros((n, n))
    for j in range(entry, n - 1):
        x[j, j + 1] = x[j + 1, j] = 1.
        assert sparse_max(h[j * width:(j + 1) * width, (j + 1) * width:(j + 2) * width]
                          - sparse.eye(width, format="csr")) == 0.
    return h - sparse.kron(sparse.csr_matrix(x), sparse.eye(width), format="csr"), width


def active_matrix(app, law, probe, factor, *, vacuum=False, complementary=False):
    h, width = prefix(app, law, probe, vacuum=vacuum)
    return h + sparse.kron(clock_links(app, factor, complementary), sparse.eye(width), format="csr")


def full_inclusion(app, case, *, complementary=False):
    """Rebuild all labelled matter states for the work-device vacuum arm."""
    fock, gates, routes, maps, start, factor, _ = prepare_matter(app, case)
    original, width = prefix(app, FORM, "edge", vacuum=True)
    entry, arms, _ = work_slots(app)
    n = len(app.frames)
    full = sparse.kron(original, sparse.eye(fock.size), format="csr")
    xr, xc, xv = [], [], []
    matter_vectors = [start for _ in app.frames]

    def exchange(a, b, matrix, strength):
        row, col = np.nonzero(matrix)
        for device in range(width):
            f, t = (a * width + device) * fock.size, (b * width + device) * fock.size
            xr.extend(t + row)
            xc.extend(f + col)
            xv.extend(strength * matrix[row, col])
            xr.extend(f + col)
            xc.extend(t + row)
            xv.extend(strength * matrix[row, col].conj())

    for side, addresses in enumerate(arms):
        previous = entry
        for step, address in enumerate(addresses):
            exchange(previous, address, gates[tuple(sorted(routes["routes"][side][step]))],
                     UNIT_FORK if step == 0 else 1.)
            matter_vectors[address] = maps[side][step] @ start
            previous = address
        for collector, bank in enumerate(output_banks(app, complementary)):
            exchange(previous, bank[0], fock.eye, UNIT_FORK * ((-1.) ** collector if side else 1.))
    for bank in output_banks(app, complementary):
        for j, k in zip(bank[:-1], bank[1:], strict=True):
            exchange(j, k, fock.eye, 1.)
    full += sparse.coo_matrix((xv, (xr, xc)), shape=full.shape).tocsr()
    rows, cols, values = [], [], []
    for j, v in enumerate(matter_vectors):
        k, = np.flatnonzero(v)
        for device in range(width):
            c = j * width + device
            rows.append(c * fock.size + k)
            cols.append(c)
            values.append(v[k])
    include = sparse.coo_matrix((values, (rows, cols)), shape=(full.shape[0], n * width)).tocsr()
    compact = active_matrix(app, FORM, "edge", factor, vacuum=True, complementary=complementary)
    intertwine = sparse_max(full @ include - include @ compact)
    isometry = sparse_max(include.T.conj() @ include - sparse.eye(n * width))
    assert max(intertwine, isometry, sparse_max(full - full.T.conj())) < 1.e-13
    v = app.initial("stars", vacuum=True)
    c = expm_multiply(-16j * compact, v, traceA=-16j * compact.diagonal().sum())
    f = expm_multiply(-16j * full, include @ v, traceA=-16j * full.diagonal().sum())
    error = float(np.linalg.norm(include @ c - f))
    assert error < 5.e-10
    return {"labelled_dimension": full.shape[0], "reduced_dimension": compact.shape[0],
            "intertwining_error": intertwine, "isometry_error": isometry, "absolute_time_vector_error": error}


def solve(app, case, probe, chi):
    law = replace(FORM, contact=False) if case == "contact_cut" else FORM
    matrix = active_matrix(app, law, probe, chi)
    initial = app.initial("stars")
    generator = -1j * matrix
    trace = generator.diagonal().sum()
    waves = expm_multiply(generator, initial, start=0., stop=TIMES[-1], num=len(TIMES), traceA=trace)
    exact = expm_multiply(17. * generator, initial, traceA=17. * trace)
    norm_error = max_entry(np.sum(abs(waves) ** 2, axis=1) - 1.)
    vector_error = float(np.linalg.norm(exact - waves[34]))
    assert max(norm_error, vector_error) < 5.e-9
    p = abs(waves.reshape(len(TIMES), len(app.frames), -1)) ** 2
    _, arms, detector = work_slots(app)
    total = p.sum(axis=2)
    ordinary = p[:, :, HELD_STAGES:]
    inner = ordinary[:, :, app.reader].sum(axis=2)
    exterior = ordinary[:, :, app.remote_particle].sum(axis=(1, 2))
    readout = total[:, detector:].sum(axis=1)
    score = {
        "detector_only": total[:, detector],
        "readout_and_continuation": readout,
        "joined": total[:, app.joined].sum(axis=1),
        "archived": total[:, app.archived].sum(axis=1),
        "readout_and_audited_inner_reader": inner[:, detector:].sum(axis=1),
        "audited_inner_reader": inner.sum(axis=1),
        "ordinary_exterior_arrival": exterior,
        "midpoint_address_population": total[:, [arm[2] for arm in arms]].sum(axis=1),
    }
    if case in ("active", "contact_cut"):
        assert max(readout) < 1.e-13
    print(case, probe, float(min(readout[i] for i in WINDOW)), flush=True)
    return {"dimension": matrix.shape[0], "all_time_samples_norm_error": norm_error,
            "absolute_time_vector_error_t17": vector_error,
            "scores": {key: value.tolist() for key, value in score.items()}}


def decisions(raw):
    out = {}
    for case, results in raw.items():
        paths = [x["scores"] for x in results.values()]
        def combine(key, func, samples=WINDOW):
            return func(x[key][i] for x in paths for i in samples)
        out[case] = {
            "registered_minimum_collected": combine("readout_and_continuation", min),
            "registered_maximum_collected": combine("readout_and_continuation", max),
            "registered_minimum_joined": combine("joined", min),
            "registered_minimum_archive": combine("archived", min),
            "registered_minimum_joint_audited_inner_delivery": combine("readout_and_audited_inner_reader", min),
            "registered_maximum_ordinary_exterior_arrival": combine("ordinary_exterior_arrival", max),
            "largest_midpoint_address_population": combine("midpoint_address_population", max, range(len(TIMES))),
            "original_window_minimum_collected": combine("readout_and_continuation", min, EARLY),
        }
    p, a = out["parked"], out["active"]
    success = (
        p["registered_minimum_collected"] >= .8
        and p["registered_minimum_joint_audited_inner_delivery"] >= .15
        and a["registered_maximum_collected"] <= 1.e-10
    )
    return {"passed": success, "by_preparation": out}


def reciprocal_matrix(app, probe, chi, *, complementary, cut):
    """Allow either contact product with one conserved work excitation."""
    law = replace(FORM, bare_lane=0., contact=not cut)
    single = active_matrix(app, law, probe, chi, complementary=complementary)
    n, width = len(app.frames), HELD_STAGES + app.n_particle
    first_joined = int(np.flatnonzero(app.joined)[0])
    q = first_joined * width
    entrance, product_h, entrance_to_product = single[:q, :q], single[q:, q:], single[:q, q:] * UNIT_FORK
    # Interchange the destination ports in the ordinary sector. The mapping of
    # the fermionic route is verified independently in its orbital basis.
    partner_flip = np.arange(width)
    u, v = (HELD_STAGES + j for j in (4, 5))
    partner_flip[u], partner_flip[v] = v, u
    start = (np.arange(first_joined)[:, None] * width + partner_flip).ravel()
    end = (np.arange(n - first_joined)[:, None] * width + partner_flip).ravel()
    other = product_h[end, :][:, end]
    assert sparse_max(entrance_to_product[start, :][:, end] - entrance_to_product) == 0.
    h = sparse.bmat(((entrance, entrance_to_product, entrance_to_product),
                     (entrance_to_product.T, product_h, None),
                     (entrance_to_product.T, None, other)), format="csr")
    l = len(end)
    swap = np.concatenate((start, q + l + end, q + end))
    error = sparse_max(h[swap, :][:, swap] - h)
    assert error < 1.e-13
    return h, first_joined, error


def reciprocal_routes(app):
    """Check the identical gate family after a relabeling of the peer's ports."""
    before = prepare_matter(app, "active")
    p = (0, 1, 2, 3, 5, 4, 6, 7)
    joined = app.graph(Frame(3, (0, 0)), written=True)
    after = prepare_matter(app, "active", edges=edge_image(joined, p))
    fock, g1, r1, *_ = before
    _, g2, r2, *_ = after
    assert tuple(tuple((p[i], p[j]) for i, j in arm) for arm in r1["routes"]) == r2["routes"]
    lift = fock.lift(p)
    errors = [max_entry(lift @ g @ lift.T.conj() - g2[tuple(sorted((p[i], p[j])))]) for (i, j), g in g1.items()]
    assert max(errors) < 1.e-13
    return {"route_mapped_exactly": True, "mirrored_physical_gate_error": max(errors)}


def reciprocal_run(app, probe, matter, complementary, cut=False):
    chi = 1. if matter == "parked" else -1.
    h, first_joined, symmetry = reciprocal_matrix(app, probe, chi, complementary=complementary, cut=cut)
    n, width = len(app.frames), HELD_STAGES + app.n_particle
    segment = n - first_joined
    start = np.zeros(h.shape[0])
    start[:n * width] = app.initial("stars")
    generator = -1j * h
    trace = generator.diagonal().sum()
    waves = expm_multiply(generator, start, start=0., stop=TIMES[-1], num=len(TIMES), traceA=trace)
    assert max_entry(np.sum(abs(waves) ** 2, axis=1) - 1.) < 5.e-9
    p = abs(waves.reshape(len(TIMES), -1, width)) ** 2
    total = p.sum(axis=2)
    m1 = total[:, first_joined:n].sum(axis=1)
    m2 = total[:, n:].sum(axis=1)
    difference = max_entry(m1 - m2)
    assert difference < 5.e-9
    all_banks = output_banks(app, complementary)
    banks = [tuple(bank) + tuple(k + segment for k in bank) for bank in all_banks]
    inner = p[:, :, HELD_STAGES:][:, :, app.reader].sum(axis=2)
    eligible = np.flatnonzero(app.archived)
    eligible = np.r_[eligible, eligible + segment]
    collection = [total[:, bank].sum(axis=1) for bank in banks]
    useful = [inner[:, bank].sum(axis=1) for bank in banks]
    if not complementary:
        collection.append(np.zeros_like(TIMES))
        useful.append(np.zeros_like(TIMES))
    good = 0 if matter == "parked" else 1
    record = {"matching_1": m1, "matching_2": m2, "joined": m1 + m2, "archive": total[:, eligible].sum(axis=1),
              "even_output_and_tail": collection[0], "odd_output_and_tail": collection[1],
              "appropriate_output": collection[good], "wrong_output": collection[1 - good],
              "appropriate_output_and_service": useful[good],
              "ordinary_exterior_arrival": p[:, :, HELD_STAGES:][:, :, app.remote_particle].sum(axis=(1, 2))}
    if cut:
        assert max(record["joined"]) == 0.
        assert max(record["appropriate_output"]) == 0.
    print("two matches", complementary, matter, "cut", cut, probe, float(min(collection[good][i] for i in WINDOW)), flush=True)
    return {"active_dimension": h.shape[0], "matching_symmetry_residual": symmetry, "matching_weight_mismatch": difference,
            "scores": {name: series.tolist() for name, series in record.items()}}


def reciprocal_comparison(app):
    traces = {}
    for label, matter, both, cut in (("single_parked", "parked", False, False), ("single_active", "active", False, False),
                                     ("dual_parked", "parked", True, False), ("dual_active", "active", True, False),
                                     ("dual_contact_cut", "parked", True, True)):
        traces[label] = {probe: reciprocal_run(app, probe, matter, both, cut) for probe in PROFILES}
    table = {}
    for case, paths in traces.items():
        table[case] = {key: bound(v["scores"][key][t] for v in paths.values() for t in WINDOW)
                       for key, bound in (("joined", min), ("archive", min), ("appropriate_output", min),
                                          ("wrong_output", max), ("appropriate_output_and_service", min),
                                          ("ordinary_exterior_arrival", max))}
    retained = (table["dual_parked"], table["dual_active"])
    success = all(q["joined"] >= .90 and q["appropriate_output"] >= .80 and q["wrong_output"] <= 1.e-10
                  and q["appropriate_output_and_service"] >= .15 for q in retained)
    errors = []
    for probe in PROFILES:
        a, p = (traces[name][probe]["scores"] for name in ("dual_active", "dual_parked"))
        errors.append(max(max_entry(np.array(a[k]) - p[k]) for k in ("joined", "archive", "appropriate_output",
                                                                    "appropriate_output_and_service")))
    assert max(errors) < 5.e-9
    return {"passed": success, "decisions": table, "reciprocal_match_route_audit": reciprocal_routes(app),
            "largest_dual_outcome_probability_mismatch": max(errors),
            "labelled_dual_inclusion": {case: full_inclusion(app, case, complementary=True)
                                        for case in ("parked", "active")},
            "trajectories": traces}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE / "data")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    app = Apparatus(assisted=True)
    geometry = geometry_audit(app)
    check = square_audit()
    modes = {}
    traces = {}
    for name in ("parked", "active", "bare", "broken", "identity", "contact_cut"):
        *_, chi, detail = prepare_matter(app, name)
        modes[name] = detail
        traces[name] = {probe: solve(app, name, probe, chi) for probe in PROFILES}
    covariants = {}
    for name, kw in (("other_entering_port", {"incoming": 2}),
                     ("other_matching", {"edges": frozenset(tuple(e) for e in geometry["armed_star_edges"]) | {(1, 4), (2, 5)}})):
        *_, chi, result = prepare_matter(app, "active", **kw)
        assert chi == -1.
        covariants[name] = result
    audit = {case: full_inclusion(app, case) for case in ("parked", "active", "broken")}
    decision = decisions(traces)
    print(json.dumps(decision, indent=2, sort_keys=True))
    reciprocal = reciprocal_comparison(app)
    common = {"spec_sha256": hashlib.sha256((HERE / "TEST_SPEC.md").read_bytes()).hexdigest(),
              "time_samples": TIMES.tolist(), "window_indices": WINDOW, "former_window_indices": EARLY,
              "python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__}
    result = common | {"geometry": geometry, "original_square_audit": check, "local_matter": modes,
                       "mode_checks": covariants, "labelled_inclusion": audit, "decisions": decision}
    for name, data in (("results", result), ("trajectories", common | {"trajectories": traces})):
        (args.output / (name + ".json")).write_text(json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + "\n")
    followup = {"followup_sha256": hashlib.sha256((HERE / "RECIPROCAL_SPEC.md").read_bytes()).hexdigest()}
    (args.output / "reciprocal.json").write_text(json.dumps(common | followup | reciprocal, sort_keys=True,
                                                           indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
