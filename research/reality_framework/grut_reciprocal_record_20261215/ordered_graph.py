"""Replay the same nonlinear Hamiltonian with spatially ordered incidence rows."""

import argparse
import ctypes
import json
import math
from pathlib import Path
import subprocess
import tempfile
from time import perf_counter

import numpy as np

from compiled_graph import ArrayRoute, FusedGraph
from nonlinear_graph import Cubes, NonlinearGraph, replay, rk4, seam


class OrderedGraph:
    def __init__(self, cells, library):
        graph = FusedGraph(cells, library)
        self.mesh = graph.mesh
        self.wv = graph.wv
        self.original = graph
        vertex_order = np.lexsort(graph.mesh.x.T[::-1])
        vertex_position = np.argsort(vertex_order)
        edge_order = np.lexsort((cells.edge_axis,vertex_position[graph.mesh.i]))
        face_order = np.lexsort((cells.face_axis,vertex_position[cells.face_origin]))
        edge_position = np.argsort(edge_order)
        face_position = np.argsort(face_order)
        corners = np.argsort(vertex_position[graph.vertices],kind='stable')
        incidence = graph.d1_scaled[face_order][:,edge_order].tocsr()
        geometry = [vertex_position[graph.vertices[corners]],
                    edge_position[np.concatenate([e[corners] for e in graph.edge])],
                    face_position[np.concatenate([f[corners] for f in graph.face])],
                    vertex_position[graph.mesh.i[edge_order]],vertex_position[graph.mesh.j[edge_order]]]
        geometry = [np.ascontiguousarray(v,dtype=np.int32) for v in geometry]
        for matrix in (incidence,incidence.T.tocsr()):
            matrix.sort_indices()
            geometry.extend([matrix.indptr,matrix.indices,matrix.data])
        geometry.extend([graph.wv[vertex_order],graph.we[edge_order],graph.wf[face_order],
                         graph.orphan_e[edge_order],graph.orphan_f[face_order]])
        graph.geometry = geometry
        graph.pointers = [v.ctypes.data for v in geometry]
        self.order = np.concatenate([edge_order, graph.ne+edge_order,
                                    *(2*graph.ne+i*graph.nv+vertex_order for i in range(4))])
        self.inverse = np.argsort(self.order)

    def initial(self):
        return self.original.initial()[self.order]

    def rhs(self,state):
        return self.original.rhs(state)

    def split(self,state):
        return self.original.split(state[self.inverse])

    def energies(self,state):
        return self.original.energies(state[self.inverse])

    def gauss(self,state):
        return self.original.gauss(state[self.inverse])

    def validate(self):
        initial = self.original.initial()
        rng = np.random.default_rng(20261215)
        check_states = [initial,initial+2e-4*rng.normal(size=len(initial))]
        differences = [float(np.max(np.abs(NonlinearGraph.rhs(self.original,s)
                                            -self.rhs(s[self.order])[self.inverse]))) for s in check_states]
        native = initial
        ordered = initial[self.order]
        reference = ArrayRoute(self.original)
        for _ in range(16):
            native = rk4(reference,native,.12*self.mesh.h)
            ordered = rk4(self,ordered,.12*self.mesh.h)
        difference = float(np.linalg.norm(native-ordered[self.inverse])/np.linalg.norm(native))
        assert max(differences) < 2e-11 and difference < 5e-13
        return {'max_rhs_difference':max(differences),'relative_first_16_steps_difference':difference}


def write_json(path,data):
    temporary = path.with_name(path.name+'.tmp')
    temporary.write_text(json.dumps(data,indent=2)+'\n')
    temporary.replace(path)


def run(args):
    with tempfile.TemporaryDirectory() as compiled:
        binary = Path(compiled)/'graph_kernel.so'
        source = Path(__file__).with_name('graph_kernel.cpp')
        subprocess.run([args.cxx,'-std=c++17','-O3','-ffp-contract=off','-shared','-fPIC',
                        str(source),'-o',str(binary)],check=True)
        library = ctypes.CDLL(str(binary))
        mesh = seam.grow(4096 if args.smoke else 262144)
        task = OrderedGraph(Cubes.formed(mesh),library)
        check = task.validate()
        print(f'Checked both incidence implementations on {mesh.n:,} records',flush=True)
        if args.check_only:
            state = task.initial()
            start = perf_counter()
            for _ in range(24):
                state = rk4(task,state,.12*mesh.h)
            print(f'Ordered RK4 seconds per step on this host: {(perf_counter()-start)/24:.4f}',flush=True)
            return {'growth':mesh.growth,'spatial_order_check':check}
        duration = .24 if args.smoke else 4.8
        slots = max(16,math.ceil(duration/(.12*mesh.h)))
        checkpoints = [None,None,None]
        if args.checkpoint_dir is not None:
            args.checkpoint_dir.mkdir(parents=True,exist_ok=True)
            count = 4096 if args.smoke else 262144
            checkpoints = [args.checkpoint_dir/f'ordered-{count}-{arm}.npz'
                           for arm in ('coarse','refined','confirmation')]
        q,coarse = replay(task,duration,slots,'Ordered coarse',checkpoints[0])
        q2,refined = replay(task,duration,2*slots,'Ordered refined',checkpoints[1])
        error = float(np.linalg.norm(q2-q)/np.linalg.norm(q2))
        result = {'growth':mesh.growth,'spatial_order_check':check,'coarse':coarse,'refined':refined,
                  'relative_final_state_difference':error,
                  'registered_endpoint_gate':bool(error < 1e-3 and refined['max_relative_energy_error'] < 2e-4)}
        write_json(args.output,result)
        if args.confirm_refinement:
            q3,confirmation = replay(task,duration,4*slots,'Ordered confirmation',checkpoints[2])
            error_fine = float(np.linalg.norm(q3-q2)/np.linalg.norm(q3))
            result.update(confirmation=confirmation,relative_fine_pair_final_state_difference=error_fine,
                          fine_pair_gate=bool(error_fine < 1e-3 and error_fine < error/4
                                              and confirmation['max_relative_energy_error'] < 2e-4))
        return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--cxx',default='g++')
    parser.add_argument('--smoke',action='store_true')
    parser.add_argument('--check-only',action='store_true')
    parser.add_argument('--checkpoint-dir',type=Path)
    parser.add_argument('--confirm-refinement',action='store_true',help='Add a step at half the refined time step.')
    args = parser.parse_args()
    write_json(args.output,run(args))


if __name__ == '__main__':
    main()
