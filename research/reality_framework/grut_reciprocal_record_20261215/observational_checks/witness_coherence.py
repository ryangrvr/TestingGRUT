"""An operational distinction between reversible witnessing and parity dephasing."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np


sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"live_closure"))
from relational_unit import controlled_flip, distance


def partial_trace(density, axis):
    return np.trace(density.reshape(2,2,2,2),axis1=axis,axis2=axis+2)


def outer(ket):
    return np.outer(ket,ket.conj())


def witness_echo():
    unit = controlled_flip(0,2) @ controlled_flip(1,2)
    even = np.array([1.,0.,0.,1.])/np.sqrt(2.)
    odd = np.array([0.,1.,1.,0.])/np.sqrt(2.)
    plus = (even+odd)/np.sqrt(2.)
    minus = (even-odd)/np.sqrt(2.)
    both = [partial_trace(outer(even),a)-partial_trace(outer(odd),a) for a in (0,1)]
    label_distances = [float(np.linalg.norm(x)) for x in both]
    phase_distances = [distance(partial_trace(outer(plus),a),
                                partial_trace(outer(minus),a)) for a in (0,1)]
    prepared = np.kron(plus,[1.,0.])
    written = outer(unit @ prepared)
    parity_read = np.arange(8)%2
    coherent_factor = parity_read[:,None] == parity_read[None,:]
    rows = []
    for record_coherence in (1.,.9,.5,0.):
        density = written*np.where(coherent_factor,1.,record_coherence)
        erased = unit.T @ density @ unit
        observable = float(prepared @ erased @ prepared)
        witness_zero = float(np.sum(erased.diagonal()[::2]))
        assert abs(observable-(1+record_coherence)/2)<1e-14
        assert abs(witness_zero-1)<1e-14
        rows.append({"coherence_preserved":record_coherence,"restored_plus_probability":observable,
                     "witness_ready_probability":witness_zero,
                     "distance_from_full_reversal":distance(erased,outer(prepared))})
    # Explicit unobserved environment with the same overlap as a dephasing model.
    overlap = .5
    bath = np.asarray([[1.,0.],[overlap,np.sqrt(1-overlap**2)]])
    copied = (unit @ prepared)[:,None]*bath[parity_read]
    reduced = copied @ copied.T
    error = np.max(abs(reduced-written*np.where(coherent_factor,1.,overlap)))
    assert error<1e-14
    return {"basis_parity_single_part_defects":label_distances,
            "logical_plus_minus_single_part_trace_distances":phase_distances,
            "witness_echo":rows,"unobserved_environment_channel_defect":float(error)}


def spinor_readout():
    z = np.array([1.,1.j])/np.sqrt(2)
    rotated = np.diag(np.exp(1j*np.pi*np.array([1.,-1.]))) @ z
    record_distance = np.linalg.norm(outer(rotated)-outer(z))
    return {"two_pi_spinor_amplitude_distance":float(np.linalg.norm(rotated-z)),
            "two_pi_response_matrix_difference":float(record_distance),
            "two_pi_bright_path_probability_with_interference_reference":
                float(np.vdot(z+rotated,z+rotated).real/4)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    result = {"bounded_parity_readout":witness_echo(),"spinor_double_cover":spinor_readout()}
    args.output.write_text(json.dumps(result,indent=2)+"\n")


if __name__ == "__main__":
    main()
