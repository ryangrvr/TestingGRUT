"""Check what finite witness banks provide for a canonical coframe."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigh_tridiagonal


PARENT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(PARENT / "viability"), str(PARENT / "coframe_frontier")]
from finite_carriers import WitnessPair
from continuous_coframe import (CROSS, EYE, INERTIA, PLUS, SYMMETRIC, LoadedMode,
                                fixed_flux_shape_control, free_sector, independent_calibration,
                                magnetic_poles, spectral_upper)


KAPPA = 16.
LOCK = KAPPA*KAPPA/INERTIA


def tridiagonal(bank, charge, calibration):
    r = np.arange(bank.cap-charge+1,dtype=float)
    k = bank.kappa
    diagonal = bank.lock*((1+r/k)*(1+(r+charge)/k)-1)
    if calibration:
        diagonal -= bank.lock*(2*r+charge)/(k*bank.pump)
    off = -bank.lock*bank.raising[:bank.cap-charge]*bank.raising[charge:]/(2*k*k)
    return diagonal, off


def finite_lock(bank, calibration):
    vacua = []
    for q in range(bank.cap+1):
        diagonal, off = tridiagonal(bank,q,calibration)
        level = float(diagonal[0]) if len(diagonal)==1 else float(eigh_tridiagonal(
            diagonal,off,eigvals_only=True,select="i",select_range=(0,0))[0])
        vacua.append(level)
    ground_charge = int(np.argmin(vacua))
    # Evaluate the prepared neutral sector; the charged spectra are scored separately.
    d0,e0 = tridiagonal(bank,0,calibration)
    levels, vectors = eigh_tridiagonal(d0,e0,select="i",select_range=(0,0))
    lower = float(levels[0])
    ground = vectors[:,0]
    d1,e1 = tridiagonal(bank,1,calibration)
    levels, vectors = eigh_tridiagonal(d1,e1)
    source = bank.raising*(ground[:-1]+ground[1:])/(4*bank.kappa)
    gaps = levels-lower
    weight = 2*gaps*(vectors.T@source)**2
    assert np.all(gaps>0) and ground_charge==0
    return {"absolute_ground_charge":ground_charge,"local_lowest_angular_gap":float(gaps[0]),
            "midpoint_energy_weighted_sum":float(np.sum(weight)),
            "midpoint_lowest_line_fraction":float(weight[0]/np.sum(weight))}


def number_for_shape(shape, bank):
    r = bank.raising[0]
    magnitude = bank.kappa*shape/r
    alpha = 2*magnitude/(1+np.sqrt(1-4*magnitude*magnitude))
    return alpha*alpha/(1+alpha*alpha)


def energy(bank, coordinate, momentum, calibrated):
    z = 1-1/bank.pump
    if calibrated:
        coordinate, momentum = np.sqrt(z)*np.array([coordinate,momentum])
    first = coordinate+momentum/(2*bank.kappa)
    second = coordinate-momentum/(2*bank.kappa)
    n1,n2 = number_for_shape(first,bank),number_for_shape(second,bank)
    value = (n1+n2)/bank.kappa+n1*n2/bank.kappa**2-first*second
    if calibrated:
        value -= (n1+n2)/(bank.kappa*bank.pump)
        return bank.lock*value/z
    return bank.lock*value


def single_pair(pump):
    bank = WitnessPair(KAPPA,pump,0.,False,lock=LOCK)
    z = 1-1/pump
    r2 = np.r_[bank.raising**2,0.]
    commutator = (r2-np.r_[0.,r2[:-1]])/(2*KAPPA)
    assert abs(np.sum(commutator))<1e-11 and abs(commutator[0]-z)<1e-14
    arms = {}
    for corrected in (False,True):
        epsilon = 1e-6
        stiffness = (energy(bank,epsilon,0,corrected)+energy(bank,-epsilon,0,corrected))/epsilon**2
        inverse_inertia = (energy(bank,0,epsilon,corrected)+energy(bank,0,-epsilon,corrected))/epsilon**2
        expected_stiffness = 0. if corrected else 2*LOCK/(pump-1)
        expected_inverse = 1/INERTIA if corrected else (1+1/z)/(2*INERTIA)
        assert abs(stiffness-expected_stiffness)<4e-7 and abs(inverse_inertia-expected_inverse)<2e-9
        symplectic = 1. if corrected else z
        arms["counterterm" if corrected else "inherited_lock"] = {
            "measured_uniform_hessian":stiffness,"analytic_uniform_hessian":expected_stiffness,
            "measured_inverse_inertia":inverse_inertia,"analytic_inverse_inertia":expected_inverse,
            "tangent_symplectic_coefficient":symplectic,
            "tangent_uniform_frequency":float(symplectic*np.sqrt(expected_stiffness*expected_inverse)),
            "tangent_energy_weighted_sum":symplectic**2*expected_inverse/2,
            "exact_finite_pair":finite_lock(bank,corrected)
        }
    return {"pump_per_witness":pump,"excess_per_witness":int(bank.seed),
            "finite_hilbert_dimension_per_witness":bank.cap+1,
            "trace_of_scaled_bank_commutator":float(commutator.sum()),
            "lowest_rung_scaled_commutator":float(commutator[0]),
            "highest_rung_scaled_commutator":float(commutator[-1]),
            "controls":arms}


def bare_curl_control():
    # A fixed-frame positive plaquette term on the symmetric Gram perturbation.
    direction = np.array([0.,0.,1.])
    curls = (direction[:,None,None]*SYMMETRIC[:,None,:,:]
             -direction[None,:,None]*SYMMETRIC[:,:,None,:])
    symbol = .5*np.einsum("aijk,bijk->ab",curls,curls)
    shift = np.outer(direction,EYE[0])+np.outer(EYE[0],direction)
    coefficients = np.einsum("aij,ij->a",SYMMETRIC,shift)
    spectrum = np.linalg.eigvalsh(symbol)
    assert np.max(abs(spectrum-np.array([0.,.5,.5,1.,1.,1.])))<1e-14
    assert abs(coefficients@symbol@coefficients-1.)<1e-14
    return {"squared_frequencies_over_c_squared_khat_squared":spectrum.tolist(),
            "proposed_pure_shift_curl_norm_squared_over_two":float(coefficients@symbol@coefficients)}


def cubic_control(pair):
    raw = pair["controls"]["inherited_lock"]
    fixed = pair["controls"]["counterterm"]
    rows = []
    for side in (4,8,16):
        mode = free_sector(side)
        k = 2*np.pi/side
        z = raw["tangent_symplectic_coefficient"]
        dispersion = z*np.sqrt(raw["analytic_inverse_inertia"]*(
            raw["analytic_uniform_hessian"]+INERTIA*(2*np.sin(k/2))**2))
        calibration = independent_calibration(side)
        # Physical bank displacement for a given calibrated Gram shear.
        step = 2e-5
        mark = np.sqrt(z)*step
        physical = mark/np.sqrt(z)
        qh,ql = EYE+physical*CROSS,EYE-physical*CROSS
        wave = k*np.ones(3)
        bank_stress = (spectral_upper(qh,wave)-spectral_upper(ql,wave))/(2*step)
        bank_gauge = (magnetic_poles(qh,wave)-magnetic_poles(ql,wave))/(2*step)
        cross = next(a for a in calibration["source_calibration"] if a["stress_component"]=="cross")
        defect = max(abs(bank_stress-cross["independent_matter_stress_from_flat_band"]),
                     np.max(abs(bank_gauge-cross["ruler_predicted_squared_pole_shear"])),
                     max(probe["largest_absolute_derivative_defect"]
                         for probe in calibration["source_calibration"]))
        assert defect<2e-9
        rows.append({"side":side,
                     "photons_and_matter_use_supplied_Gram_metric":True,
                     "inherited_uniform_frequency":raw["tangent_uniform_frequency"],
                     "inherited_lowest_TT_frequency":float(dispersion),
                     "inherited_energy_weighted_TT_sum":raw["tangent_energy_weighted_sum"],
                     "calibrated_uniform_frequency":fixed["tangent_uniform_frequency"],
                     "calibrated_lowest_TT_frequencies":mode["lowest_nonzero_frequencies"],
                     "calibrated_energy_weighted_TT_sum":fixed["tangent_energy_weighted_sum"],
                     "supplied_constraint_bracket_defect":mode["quadratic_first_class_defect"],
                     "constraint_defect_if_trace_correction_is_omitted":mode["omitting_dewitt_trace_term_closure_defect"],
                     "purely_axial_matter_cross_shear":cross["axial_only_matter_shear_control"],
                     "largest_bank_readout_stress_discrepancy":float(defect)})
    return rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    pairs=[single_pair(n) for n in (32,64,128,256,512)]
    result={"bank_area":KAPPA,"witness_separation_lock":LOCK,"target_local_inertia":INERTIA,
            "finite_pair_controls":pairs,"held_chart_small_amplitude_reduction":cubic_control(pairs[2]),
            "positive_curl_without_added_clock_constraints":bare_curl_control(),
            "fixed_flux_after_counterterm":fixed_flux_shape_control(),
            "calibrated_control_loaded_tt_modes":[LoadedMode(8,mark).replay() for mark in (PLUS,CROSS)]}
    args.output.write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
