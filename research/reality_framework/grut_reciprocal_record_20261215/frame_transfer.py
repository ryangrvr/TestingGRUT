"""Verify the reciprocal dispersion and neutral rulers off the magnetic rest chart."""

import argparse
import json
from pathlib import Path

import numpy as np
from numpy.polynomial import Polynomial

from replay import FluxCell, transverse_minimum


class MovingCell(FluxCell):
    def __init__(self,k,displacement,magnetic):
        super().__init__(k,np.pi/2,17)
        self.displacement = np.asarray(displacement)
        self.induction = np.asarray(magnetic)
        self.record,_,_ = transverse_minimum(self.displacement,self.induction)
        self.u0 = 1/self.record[0,0]
        self.chi0 = -self.record[0,1]*self.u0
        self.base[2:4] = self.displacement[1:,None]
        self.base[4] = np.log(self.u0)
        self.base[5] = self.chi0

    def fields(self,state):
        ay,az,dy,dz,r,chi,_,_ = state
        u = np.exp(r)
        d = np.column_stack([np.full_like(dy,self.displacement[0]),dy,dz])
        magnetic = self.induction+np.column_stack([np.zeros_like(ay),-self.d@az,self.d@ay])
        electric = (d-chi[:,None]*magnetic)/u[:,None]
        intensity = u[:,None]*magnetic-chi[:,None]*electric
        return u,d,magnetic,electric,intensity

    def spectrum(self):
        stationary = np.max(np.abs(self.rhs(0,self.base.ravel()).reshape(self.base.shape)[2:]))
        assert stationary < 1e-11
        modes = np.exp(1j*self.chart_phase)
        block = np.empty((8,8),dtype=complex)
        for j in range(8):
            derivative = []
            for shape in (modes.real,modes.imag):
                perturbation = np.zeros_like(self.base,dtype=complex)
                perturbation[j] = 1e-24j*shape
                column = self.rhs(0,(self.base+perturbation).ravel()).imag/1e-24
                derivative.append(column.reshape(self.base.shape))
            block[:,j] = np.mean((derivative[0]+1j*derivative[1])*modes.conj(),axis=1)
        root = np.linalg.eigvals(block)
        assert np.max(np.abs(root.real))<1e-10
        return np.sort(-root.imag),float(stationary)

    def neutral_modes(self):
        _,_,_,field,_ = self.fields(self.base)
        e = field[0]
        x,y,z = self.induction
        field_strength = np.zeros((4,4))
        field_strength[0,1:] = -e
        field_strength[1:,0] = e
        field_strength[1:,1:] = np.array([[0,z,-y],[-z,0,x],[y,-x,0]])
        eta = np.diag([-1.,1.,1.,1.])
        upper = eta@field_strength@eta
        invariant = np.sum(upper*field_strength)
        potential = (np.trace(self.record)-2)/2
        stress = self.u0*(upper@eta@upper.T-invariant*eta/4)-potential*eta
        response = stress-eta
        polynomial = [response[0,0],-2*response[0,1]*self.k,response[1,1]*self.k**2]
        return np.sort(np.roots(polynomial)),float(stress[0,1])


def transfer(k,speed,angle,rotation):
    frame = 1/np.sqrt(1-speed**2)
    rest = np.array([np.cos(angle),0.,np.sin(angle)])
    magnetic = np.array([rest[0],0.,frame*rest[2]])
    electric = np.array([0.,speed*magnetic[2],0.])
    u0 = 1/np.sqrt(2)
    pair = np.stack([u0*electric,magnetic])
    pair_rotation = np.array([[np.cos(rotation),-np.sin(rotation)],[np.sin(rotation),np.cos(rotation)]])
    moved = pair_rotation @ pair
    cell = MovingCell(k,*moved)
    found,stationary = cell.spectrum()
    symplectic = cell.record-pair_rotation @ np.diag([1/u0,u0]) @ pair_rotation.T
    eta_square = Polynomial([k*k,0.,-1.])
    transverse_square = (frame*np.sin(angle)*Polynomial([k,-speed]))**2
    factor = eta_square*(eta_square+1/u0)-u0*transverse_square
    predicted = np.repeat(np.sort(factor.roots()),2)
    modes, energy_flux = cell.neutral_modes()
    c = np.sqrt(np.cos(angle)**2+u0**2*np.sin(angle)**2)
    neutral = np.array([k*(speed-c)/(1-speed*c),k*(speed+c)/(1+speed*c)])
    error = float(np.max(np.abs(found-predicted)))
    neutral_error = float(np.max(np.abs(modes-neutral)))
    assert error<1e-10 and neutral_error<1e-11 and np.max(np.abs(symplectic))<1e-12
    return {
        "k":k,"relative_velocity_x":speed,"rest_angle_to_flux":angle,"dual_rotation":rotation,
        "canonical_displacement_and_flux":moved.tolist(),"record":cell.record.tolist(),
        "linear_carrier_poles":found.tolist(),"boosted_predicted_poles":predicted.tolist(),
        "neutral_ruler_poles":modes.tolist(),"boosted_neutral_prediction":neutral.tolist(),
        "energy_flux_x":energy_flux,"max_carrier_defect":error,"max_neutral_ruler_defect":neutral_error,
        "max_stationarity_defect":stationary,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    rows = [transfer(k,speed,angle,rot)
            for k in (.12,1.) for speed in (-.35,0.,.55)
            for angle in (np.pi/4,np.pi/2) for rot in (0.,.37,1.2)]
    args.output.write_text(json.dumps({"frame_transfers":rows},indent=2)+"\n")


if __name__ == "__main__":
    main()
