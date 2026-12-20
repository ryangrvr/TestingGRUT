"""Fixed physical receiver algebras and local identity decoding."""

from dataclasses import dataclass

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components

from model import HELD_STAGES


VIEWS = ("exterior", "all_pairs", "all_pairs_and_work")


@dataclass(frozen=True)
class Input:
    data: tuple[int, int] = (0, 0)
    consent: tuple[bool, bool] = (False, False)

    @property
    def permit(self):
        return all(self.consent)

    def work(self, s, origin):
        if not self.permit or s < 4:
            return 0
        at_port = self.data[origin]
        return at_port if s < 6 else at_port ^ self.data[1 - origin]


def labels(apparatus, *, vacuum, inputs, view):
    src = apparatus.origin
    out = 1 - src
    keep_pairs = view != "exterior"
    keep_work = view == "all_pairs_and_work"
    width = HELD_STAGES + (0 if vacuum else apparatus.n_particle)
    # Every returned coordinate names an original physical factor. Capacity
    # units are retained at their endpoint even for a crossing bond.
    for f in apparatus.frames:
        s = f.s
        bit = inputs.work(s, src)
        permit = inputs.permit and f.joined
        work = (s, bit, permit)
        remote = s >= 5 or -3 <= s <= -1
        interior_work = None if remote or keep_work else work
        exterior_work = work if remote or keep_work else None
        stocks = apparatus.stock[f]
        a, b = src * 3, out * 3
        local_pairs = (f.clasps[src], stocks[a:a + 3])
        remote_pairs = (f.clasps[out], stocks[b:b + 3])
        extra_pairs = (local_pairs, f.pair_mode)
        kept_pairs = (remote_pairs, extra_pairs) if keep_pairs else remote_pairs
        hidden_pairs = None if keep_pairs else extra_pairs
        for k in range(width):
            p = k - HELD_STAGES
            exposed = p >= 0 and apparatus.module(p) == out
            inner_particle = p if p >= 0 and not exposed else None
            outer_particle = p if exposed else None
            battery_and_latch = (k if p < 0 else 3, p >= 0)
            retained = (kept_pairs, exterior_work, s >= 6, outer_particle)
            hidden = (hidden_pairs, interior_work, s >= 4, battery_and_latch, inner_particle)
            yield retained, hidden


class Receiver:
    def __init__(self, apparatus, left, right, *, left_vacuum=False, right_vacuum=False):
        self.maps = {}
        for view in VIEWS:
            visible = {}
            factors = []
            for prepared, vacuum in ((left, left_vacuum), (right, right_vacuum)):
                environment = {}
                rows, cols = [], []
                for v, e in labels(apparatus, vacuum=vacuum, inputs=prepared, view=view):
                    rows.append(visible.setdefault(v, len(visible)))
                    cols.append(environment.setdefault(e, len(environment)))
                factors.append((np.array(rows), np.array(cols), len(environment)))
            self.maps[view] = (len(visible), factors)

    def same_coordinates(self, other):
        for name, (rows, factors) in self.maps.items():
            other_rows, other_factors = other.maps[name]
            if rows != other_rows:
                return False
            for (r, c, n), (rr, cc, nn) in zip(factors, other_factors, strict=True):
                if n != nn or not np.array_equal(r, rr) or not np.array_equal(c, cc):
                    return False
        return True

    def preparations_coincide(self):
        for _, (left, right) in self.maps.values():
            r, c, n = left
            rr, cc, nn = right
            if n != nn or not np.array_equal(r, rr) or not np.array_equal(c, cc):
                return False
        return True

    def distances(self, left, right):
        results = {}
        for name, (rows, coords) in self.maps.items():
            densities = []
            for (r, c, n_cols), state in zip(coords, (left, right), strict=True):
                amp = sparse.coo_matrix((state, (r, c)), shape=(rows, n_cols)).tocsr()
                rho = amp @ amp.conj().T
                assert abs(rho.diagonal().sum() - 1) < 5.e-10
                densities.append(rho)
            delta = densities[0] - densities[1]
            delta.eliminate_zeros()
            pattern = delta.copy()
            pattern.data = np.ones(len(delta.data), dtype=np.int8)
            count, groups = connected_components(pattern, directed=False)
            # Orthogonal observable sectors can be diagonalized separately.
            order = np.argsort(groups)
            cuts = np.cumsum(np.bincount(groups, minlength=count))[:-1]
            diagonal = np.abs(delta.diagonal())
            distance = diagonal.sum()
            for idx in np.split(order, cuts):
                if len(idx) > 1:
                    block = delta[idx, :][:, idx].toarray()
                    distance += np.abs(np.linalg.eigvalsh(block)).sum() - diagonal[idx].sum()
            results[name] = float(distance / 2.)
        a, b, c = (results[k] for k in VIEWS)
        assert -5.e-10 <= a <= b + 5.e-10 and b <= c + 5.e-10 and c <= 1. + 5.e-10
        return results


def identity_scores(scores, *, phase_fault=False):
    """Entanglement fidelities against untouched reference systems."""
    first, second = scores["archive_first"], scores["archive_both_parity_ready"]
    before = 1. - first
    # The lifted archive map is a rail-preserving transfer in both modules.
    # The adverse arm includes Z on the transported first logical rail pair.
    f1 = before if phase_fault else np.ones_like(first)
    conditional = 0. if phase_fault else 1.
    return {"first_decoded_entanglement_fidelity": f1.tolist(),
            "second_decoded_entanglement_fidelity": np.ones_like(second).tolist(),
            "first_home_only_success": np.maximum(0., before).tolist(),
            "second_home_only_success": np.maximum(0., 1. - second).tolist(),
            "conditional_first_fidelity_when_both_archived": conditional if any(second > 0.) else None,
            "conditional_second_fidelity_when_both_archived": 1. if any(second > 0.) else None}
