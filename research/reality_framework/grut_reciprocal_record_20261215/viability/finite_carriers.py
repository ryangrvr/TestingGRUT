"""Use a conserved pump and seed population as two finite coherent witnesses."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigh, eigh_tridiagonal
from scipy.optimize import brentq


FRAMEWORK = Path(__file__).resolve().parents[2]
SEAM = FRAMEWORK/'grut_first_realization_20261213'/'seam_transport'


class WitnessPair:
    """Fixed number modes with opposite orientations for the two quadratures."""

    def __init__(self, kappa, pump, flux, normalized, lock=None):
        self.kappa = float(kappa)
        self.pump = pump
        self.seed = 2*kappa-1
        self.gamma = np.hypot(1.,flux)
        self.normalized = normalized
        self.lock = self.kappa*(1. if normalized else .75) if lock is None else lock
        self.source = self.kappa*self.gamma
        self.cap = pump//2
        rungs = np.arange(self.cap,dtype=float)
        self.raising = (np.sqrt((rungs+1)*(rungs+2*self.kappa))
                        *np.sqrt((pump-2*rungs)*(pump-2*rungs-1))/pump)

    def operators(self, q):
        kappa = self.kappa
        n = np.arange(self.cap-q+1,dtype=float)
        diagonal = (1+n/kappa)*(1+(n+q)/kappa)
        off = -self.raising[:self.cap-q]*self.raising[q:]/(2*kappa*kappa)
        temporal_average = 1+(n+q/2)/kappa
        if self.normalized:
            separation, basis = eigh_tridiagonal(diagonal,off)
            assert separation[0]>=1-1/kappa-1e-9
            regulator = 1+(separation-1+1/kappa)/2
            norm_factor = (basis*regulator**-.25)@basis.T
            energy = (basis*(self.lock*(separation-1)))@basis.T
            energy += self.source*((norm_factor*temporal_average)@norm_factor-np.eye(len(n)))
            return energy, norm_factor
        energy = np.diag(self.lock*(diagonal-1)+self.source*(temporal_average-1))
        energy += np.diag(self.lock*off,1)+np.diag(self.lock*off,-1)
        return energy,np.eye(len(n))

    def bound_other_charges(self,q):
        if not self.normalized:
            return -self.lock/self.kappa+self.source*q/(2*self.kappa)
        average_bound = 1+q/(2*self.kappa)
        turning = max(1.,(self.source*average_bound/(4*self.lock))**(1/3))
        return (self.lock*(2*turning**2-2-1/self.kappa)
                +self.source*(average_bound/turning-1))

    def gap(self):
        levels = [eigh(self.operators(q)[0],eigvals_only=True,subset_by_index=(0,0))[0] for q in (0,1)]
        return float(levels[1]-levels[0])

    def spectrum(self):
        h0,n0 = self.operators(0)
        h1,n1 = self.operators(1)
        energy,ground = eigh(h0,subset_by_index=(0,0))
        e0,g = float(energy[0]),ground[:,0]
        levels,states = eigh(h1)
        g_raw = n0@g
        # Both components of the raw common shape enter the angular charge +1 block.
        written = n1@(self.raising*(g_raw[:-1]+g_raw[1:])/(4*self.kappa))
        gaps = levels-e0
        assert gaps[0]>0
        strengths = 4*gaps*(states.T@written)**2
        weights = strengths/strengths.sum()
        # Higher angular charge sectors have no lower unscored vacuum.
        q = 2
        while q<=self.cap and self.bound_other_charges(q)<=e0:
            hq,_ = self.operators(q)
            assert eigh(hq,eigvals_only=True,subset_by_index=(0,0))[0]>e0
            q += 1
        n = np.arange(self.cap+1,dtype=float)
        depletion = 2*float(n@(g*g))/self.pump
        expected = np.sqrt(self.gamma if self.normalized else self.gamma*(self.lock/self.kappa+self.gamma/4))
        return {'kappa_over_hbar':int(self.kappa),'pump_quanta_per_witness':self.pump,
                'seed_quanta_per_witness':self.seed,'normalized_readout':self.normalized,
                'magnetic_background_factor':float(self.gamma),'ground_energy':e0,
                'excess_angular_sectors_checked_through':q-1,'ground_pump_depletion_fraction':depletion,
                'gap':float(gaps[0]),'continuum_gap':float(expected),'primary_pole_residue_fraction':float(weights[0]),
                'separation_energy_per_area':float(self.lock/self.kappa)}


def phase_control():
    model = WitnessPair(16,128,0.,True)
    # The two alternatives are conjugates in a real Hamiltonian and receipt basis.
    state = np.array([1.,1j])/np.sqrt(2)
    reversed_phase = state.conj()
    port = np.array([[0.,-1j],[1j,0.]])*model.raising[0]/(2*model.kappa)
    return {'count_probability_max_difference':float(np.max(abs(abs(state)**2-abs(reversed_phase)**2))),
            'opposite_phase_port_values':[float(np.vdot(s,port@s).real) for s in (state,reversed_phase)],
            'same_energy_distribution_for_real_hamiltonian':True}


def interface_delivery():
    sys.path.insert(0,str(SEAM))
    from distributed_supply import available_stock, basin_delivery
    from seam_transport import edge_cut, grow

    cases = json.loads((SEAM/'results.json').read_text())['grown_supports']
    model = WitnessPair(16,128,1.,True)
    extra_ticks = model.seed+model.pump
    rows = []
    for count in (4096,32768,262144):
        reference = next(c for c in cases if c['growth']['n']==count)
        mobilization = reference['mobilization']
        mesh = grow(count)
        assert mesh.growth == reference['growth']
        cut = edge_cut(mesh)
        domain,crossing,face,left,right = cut
        prior = mobilization['crossing_ticks_per_receipt_at_each_endpoint']
        request = prior+extra_ticks
        for bank in (32,96):
            stock = available_stock(mesh,crossing,face,bank,mobilization['same_side_ticks_per_receipt_at_each_endpoint'])
            totals = [int(stock[side].sum()) for side in (domain,~domain)]
            threshold = min(len(left),min(totals)//request)
            route = None
            if threshold == len(left):
                demand = dict(mobilization,crossing_ticks_per_receipt_at_each_endpoint=request)
                route = basin_delivery(mesh,cut,bank,demand)
                assert route['waves'][-1]['crossing_links_ready']==len(left)
            rows.append({'records':count,'bank':bank,'crossings':len(left),'prior_receipt_ticks_per_endpoint':prior,
                         'witness_ticks_per_endpoint':extra_ticks,'required_ticks_per_endpoint':request,
                         'stock_total_on_each_side':totals,'stock_ceiling_crossings':threshold,
                         'crossings_funded_for_preparation':len(left) if route else None,'delivery':route})
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    runs = []
    for kappa,pump in ((4,32),(8,64),(16,128),(32,256),(64,256)):
        vacuum = WitnessPair(kappa,pump,0.,True).gap()
        raw_lock = brentq(lambda value:WitnessPair(kappa,pump,0.,False,value).gap()-vacuum,
                         .25*kappa,1.5*kappa,xtol=1e-11)
        assert abs(WitnessPair(kappa,pump,0.,False,raw_lock).gap()-vacuum)<1e-10
        runs.extend(WitnessPair(kappa,pump,flux,normalized,None if normalized else raw_lock).spectrum()
                    for flux in (0.,1.) for normalized in (True,False))
    assert max(abs(r['gap']/r['continuum_gap']-1) for r in runs if r['kappa_over_hbar']==64)<.03
    rows = interface_delivery()
    assert all(r['crossings_funded_for_preparation']==3928 for r in rows if r['records']==262144)
    data = {'coherent_witness_spectra':runs,'equal_count_phase_control':phase_control(),
            'formed_interface_budget':rows}
    args.output.write_text(json.dumps(data,indent=2)+'\n')


if __name__=='__main__':
    main()
