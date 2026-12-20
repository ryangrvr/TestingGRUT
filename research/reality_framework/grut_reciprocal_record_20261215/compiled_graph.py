"""Reproduce the full graph trajectory with an independent fused incidence calculation."""

import argparse
import ctypes
import json
import math
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from nonlinear_graph import Cubes, NonlinearGraph, replay, rk4, seam


class FusedGraph(NonlinearGraph):
    def __init__(self, cells, library):
        super().__init__(cells)
        self.kernel = library.graph_rhs
        self.kernel.restype = None
        self.kernel.argtypes = [ctypes.c_int] * 4 + [ctypes.c_double] + [ctypes.c_void_p] * 19
        incidence = (self.d1_scaled, self.d1_transpose)
        geometry = [self.vertices, self.ce, self.cb, self.mesh.i, self.mesh.j]
        geometry = [np.ascontiguousarray(field, dtype=np.int32) for field in geometry]
        for matrix in incidence:
            matrix.sort_indices()
            geometry.extend([
                np.ascontiguousarray(matrix.indptr, dtype=np.int32),
                np.ascontiguousarray(matrix.indices, dtype=np.int32),
                np.ascontiguousarray(matrix.data, dtype=np.float64),
            ])
        geometry.extend([self.wv, self.we, self.wf, self.orphan_e, self.orphan_f])
        self.geometry = geometry
        self.pointers = [field.ctypes.data for field in geometry]
        self.workspace = np.empty(3*self.nv + self.ne + 2*self.nf)

    def rhs(self, state):
        state = np.ascontiguousarray(state, dtype=np.float64)
        value = np.empty_like(state)
        self.kernel(self.nv, self.ne, self.nf, len(self.vertices), 1/self.mesh.h,
                    *self.pointers, state.ctypes.data, value.ctypes.data, self.workspace.ctypes.data)
        return value


def validate_generators(graph):
    """Compare nonzero record and gauge data through both exact incidence implementations."""
    start = graph.initial()
    rng = np.random.default_rng(20261215)
    perturbed = start + 2e-4 * rng.normal(size=len(start))
    steps = ((start, 0), (perturbed, 0), (start, 16))
    residuals = []
    for state, count in steps:
        reference = actual = state
        direct = graph.rhs(state)
        array = NonlinearGraph.rhs(graph, state)
        for _ in range(count):
            reference = rk4(ArrayRoute(graph), reference, .12*graph.mesh.h)
            actual = rk4(graph, actual, .12*graph.mesh.h)
        residuals.append({
            "steps": count,
            "max_rhs_difference": float(np.max(np.abs(direct-array))),
            "relative_trajectory_difference": float(np.linalg.norm(reference-actual)/np.linalg.norm(reference)),
        })
    assert max(item["max_rhs_difference"] for item in residuals) < 2e-11
    assert max(item["relative_trajectory_difference"] for item in residuals) < 5e-13
    return residuals


class ArrayRoute:
    def __init__(self, graph):
        self.graph = graph

    def rhs(self, state):
        return NonlinearGraph.rhs(self.graph, state)


def run(smoke, cxx, check_only):
    with tempfile.TemporaryDirectory() as compiled:
        binary = Path(compiled) / "graph_kernel.so"
        source = Path(__file__).with_name("graph_kernel.cpp")
        subprocess.run([cxx, "-std=c++17", "-O3", "-ffp-contract=off", "-shared", "-fPIC",
                        str(source), "-o", str(binary)], check=True)
        library = ctypes.CDLL(str(binary))
        mesh = seam.grow(4096 if smoke else 262144)
        graph = FusedGraph(Cubes.formed(mesh), library)
        residuals = validate_generators(graph)
        if check_only:
            return {"growth": mesh.growth, "rhs_comparison": residuals}
        duration = .24 if smoke else 4.8
        count = max(16, math.ceil(duration/(.12*mesh.h)))
        q, primary = replay(graph, duration, count, "Compiled coarse")
        q2, refined = replay(graph, duration, 2*count, "Compiled refined")
        error = np.linalg.norm(q2-q)/np.linalg.norm(q2)
        assert error < 1e-3 and refined["max_relative_energy_error"] < 2e-4
        return {"growth": mesh.growth, "rhs_comparison": residuals, "coarse": primary,
                "refined": refined, "relative_final_state_difference": float(error)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cxx", default="g++")
    parser.add_argument("--smoke", action="store_true")
    parser.add_argument("--check-only", action="store_true", help="Compare generators and the first 16 steps.")
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.smoke, args.cxx, args.check_only), indent=2) + "\n")


if __name__ == "__main__":
    main()
