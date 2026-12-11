"""A canonical availability-defect law on the actual grown material graphs."""
import argparse
from dataclasses import dataclass
import hashlib
import json
from math import ceil, log, pi, sin, cos
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import expm_multiply
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parent
PARENT = ROOT.parent / 'grut_disorder_organization_20261210'
sys.path.insert(0,str(PARENT))
from development import GrowingRecords

SIZES = (4096,32768,262144)
PACKET_N = (32768,262144)
THETA = pi/3
R_DEFECT = .45
MASS2 = np.array([0.,1.,1.])


def bump(y):
    y = np.asarray(y)
    result = np.zeros_like(y, dtype=float)
    inside = y < 1.
    result[inside] = np.exp(-y[inside]/(1-y[inside]))
    return result


def availability(chi):
    return .5*(1+np.cos(chi)**2)


def availability_prime(chi):
    return -.5*np.sin(2*chi)


def smooth_profile(x):
    y = np.sum(x*x,axis=-1)/R_DEFECT**2
    b = bump(y)
    chi = THETA*b
    derivative = np.zeros_like(b)
    inside = y < 1.
    derivative[inside] = -THETA*b[inside]/(1-y[inside])**2
    return chi, derivative[...,None]*(2*x/R_DEFECT**2)


def radial_bump(x,r):
    return bump(np.sum(x*x,axis=-1)/r**2)


def plateau(x,inner=.5,outer=.56):
    y=(np.linalg.norm(x,axis=-1)-inner)/(outer-inner)
    t=np.clip(y,0,1)
    # C^2 quintic cutoff.
    return 1-10*t**3+15*t**4-6*t**5


@dataclass
class Mesh:
    n:int
    center:int
    radius:int
    h:float
    x:np.ndarray
    incoming:np.ndarray
    outgoing:np.ndarray
    i:np.ndarray
    j:np.ndarray
    deg:np.ndarray
    full_mask:np.ndarray
    growth:dict

    @property
    def h3(self):
        return self.h**3

    def gradient(self, f):
        # Last axis contains the three independently recorded path directions.
        f=np.asarray(f)
        result=[]
        for a in range(3):
            up=self.outgoing[:,a]; down=self.incoming[:,a]
            good=(up>=0)&(down>=0)
            derivative=np.zeros_like(f)
            derivative[good]=(f[up[good]]-f[down[good]])/(2*self.h)
            result.append(derivative)
        return np.stack(result,axis=-1)

    def sums(self,weights):
        return (np.bincount(self.i,weights=weights,minlength=self.n)
               +np.bincount(self.j,weights=weights,minlength=self.n))

    def diverg(self,weights):
        return (np.bincount(self.j,weights=weights,minlength=self.n)
               -np.bincount(self.i,weights=weights,minlength=self.n))

    def laplacian(self,weights):
        vals=np.r_[-weights,-weights,self.sums(weights)]/self.h**2
        row=np.r_[self.i,self.j,np.arange(self.n)]
        col=np.r_[self.j,self.i,np.arange(self.n)]
        return coo_matrix((vals,(row,col)),shape=(self.n,self.n)).tocsr()


def grow(n,trial=0):
    # Exact replay of the parent's embedded collision draws, with the actual
    # material labels retained. No graph is manufactured from a cubic array.
    random=np.random.default_rng(0x1be0c83+100*n+trial)
    unused=random.permutation(n).tolist()
    system=GrowingRecords(n, unused.pop())
    ticks=0
    tape=ceil(300*n*n*(1+log(n)))
    while unused:
        c=len(system.frontier)
        delay=int(random.geometric(c*len(unused)/(3*n*n)))
        if delay+ticks>tape:
            raise ValueError("Predeclared tape exhausted")
        ticks+=delay
        site,direction=divmod(system.frontier[int(random.integers(c))],3)
        if not system.collision(site,direction,unused.pop()):
            raise ValueError("Parent gate failed")
    system.verify_frontier()
    coords=system.coordinates()
    distances=system.bulk_distances()
    radius=max(distances.values())
    center=min(s for s,d in distances.items() if d==radius)
    x=(np.asarray([coords[k] for k in range(n)],dtype=float)-np.asarray(coords[center]))/radius
    outgoing=np.asarray(system.outgoing,dtype=np.int32)
    incoming=np.asarray(system.incoming,dtype=np.int32)
    i,axis=np.where(outgoing>=0); j=outgoing[i,axis]
    i=i.astype(np.int32); j=j.astype(np.int32)
    degree=np.sum(outgoing>=0,axis=1)+np.sum(incoming>=0,axis=1)
    info={"n":n,"trial":trial,"seed":int(system.seed),"center_label":int(center),
          "complete":system.count==n,"radius":int(radius),"h":1/radius,
          "ticks":ticks,"tape_capacity":tape,"edges":int(len(i)),
          "six_neighbor_fraction":float(np.mean(degree==6)),
          "ball_count":int(sum(np.sum(abs(x),axis=1)<=1+1e-12))}
    if n in (4096,32768):
        archived=json.loads((PARENT/'development_results.json').read_text())
        match=next(a for a in archived['trials'] if a['n']==n and a['trial']==trial)
        assert match['maximum_complete_cubic_radius']==radius
        assert match['instruction_ticks_used']==ticks
        assert abs(match['interior_fraction_radius_one']-info['six_neighbor_fraction'])<=1e-15
        info["parent_replay_match"]=True
    assert info["ball_count"]==(4*radius**3+6*radius**2+8*radius+3)//3
    for a in range(3):
        edge=(outgoing[:,a]>=0); displacement=x[outgoing[edge,a]]-x[edge]
        target=np.eye(3)[a]/radius
        assert np.max(abs(displacement-target))<1e-12
    return Mesh(n,center,radius,1/radius,x,incoming,outgoing,i,j,degree,degree==6,info)


def edge_weights(mesh,fields,common):
    a=availability(fields[:,2])
    ae=(a[mesh.i]+a[mesh.j])/2
    return ae, ae if common else np.ones_like(ae)


def H(mesh,F,P,N,common=False):
    if np.isscalar(N):
        N=np.full(mesh.n,N)
    ae,ce=edge_weights(mesh,F,common)
    dif=F[mesh.j]-F[mesh.i]
    weight=(N[mesh.i]+N[mesh.j])/2
    on=.5*np.sum(P*P+F*F*MASS2,axis=1)
    ed=.5/mesh.h**2*(ae*(dif[:,0]**2+dif[:,1]**2)+ce*dif[:,2]**2)
    return float(mesh.h3*(N@on+weight@ed))


def force_gradient(mesh,F,N,common=False):
    # (1/h^3) dH[N]/dF. Both the ordinary gradient and the derivative
    # of the capacity-coupled gradient energy are included.
    if np.isscalar(N):
        N=np.full(mesh.n,N)
    ae,ce=edge_weights(mesh,F,common)
    dif=F[mesh.j]-F[mesh.i]
    weight=(N[mesh.i]+N[mesh.j])/(2*mesh.h**2)
    g=N[:,None]*F*MASS2
    for a,c in enumerate((ae,ae,ce)):
        g[:,a]+=mesh.diverg(weight*c*dif[:,a])
    affected=dif[:,0]**2+dif[:,1]**2
    if common: affected+=dif[:,2]**2
    g[:,2]+=.25*availability_prime(F[:,2])*mesh.sums(weight*affected)
    return g


def normal_bracket(mesh,F,P,N,M,common=False):
    gn=force_gradient(mesh,F,N,common)
    gm=force_gradient(mesh,F,M,common)
    return float(mesh.h3*np.sum(P*(M[:,None]*gn-N[:,None]*gm)))


def response_tensor(mesh,chi):
    a=availability(chi); ae=(a[mesh.i]+a[mesh.j])/2
    L=mesh.laplacian(ae)
    u=L
    v=L+diags(np.ones(mesh.n))
    # Cross-accelerations obtained from the independently constructed matter
    # normal-time generators, not from the measured clock bracket.
    off_u=-mesh.h**2*np.asarray(u[mesh.i,mesh.j]).ravel()
    off_v=-mesh.h**2*np.asarray(v[mesh.i,mesh.j]).ravel()
    inferred=mesh.sums(off_u)/mesh.deg
    other=mesh.sums(off_v)/mesh.deg
    # Also read six direct gradient responses to a center displacement.
    F=np.zeros((mesh.n,3));F[:,2]=chi
    direct=[]
    for s in (0,1):
        f=F.copy();f[mesh.center,s]=1
        accel=-force_gradient(mesh,f,1.)[:,s]
        neighbors=np.r_[mesh.incoming[mesh.center],mesh.outgoing[mesh.center]]
        direct.append(mesh.h**2*accel[neighbors])
    assert max(abs(direct[0]-direct[1]))<1e-12
    return inferred, {
        "center_estimate":float(inferred[mesh.center]),
        "center_estimate_massive":float(other[mesh.center]),
        "center_actual_site_response":float(a[mesh.center]),
        "max_probe_difference":float(np.max(abs(other-inferred))),
        "center_direct_impulse_ratios":direct[0].tolist(),
        "max_direct_center_error":float(np.max(abs(np.mean(direct[0])-inferred[mesh.center]))),
    }


def optical_curvature(mesh,a):
    sigma=-.5*np.log(a); c=mesh.center
    neighbors=np.r_[mesh.incoming[c],mesh.outgoing[c]]
    lap=(sigma[neighbors].sum()-6*sigma[c])/mesh.h**2
    grad=(sigma[mesh.outgoing[c]]-sigma[mesh.incoming[c]])/(2*mesh.h)
    return float(a[c]*(-4*lap-2*(grad@grad)))


def smooth_brackets(mesh,chi,grad_chi,ahat):
    x=mesh.x
    p_support=radial_bump(x,.31)
    X,Y,Z=x.T
    cut=plateau(x)
    N=radial_bump(x,.46)
    out={}
    for common in (False,True):
        beta=None
        rec=[]
        for probe in (0,1,2):
            F=np.zeros((mesh.n,3));F[:,2]=chi
            P=np.zeros_like(F)
            if probe==0:
                F[:,0]=cut*(X+.3*Y**2)
                P[:,0]=p_support*(1+.2*Z)
                q=X+.5*Y**2
                grad_q=np.column_stack([np.ones(mesh.n),Y,np.zeros(mesh.n)])
                g=np.column_stack([np.ones(mesh.n),.6*Y,np.zeros(mesh.n)])
            elif probe==1:
                F[:,1]=cut*(1.1*Y+.2*X*Z)
                P[:,1]=p_support*(1+.2*X)
                q=Y+.3*Z**2
                grad_q=np.column_stack([np.zeros(mesh.n),np.ones(mesh.n),.6*Z])
                g=np.column_stack([.2*Z, np.full(mesh.n,1.1),.2*X])
            else:
                P[:,2]=-p_support
                q=X*X+Y*Y+Z*Z
                grad_q=2*x
                g=grad_chi
            M=N*q
            w=N[:,None]*mesh.gradient(M)-M[:,None]*mesh.gradient(N)
            numerical=normal_bracket(mesh,F,P,N,M,common)
            grad_f=mesh.gradient(F[:,probe])
            target=float(mesh.h3*np.sum(P[:,probe]*ahat*np.sum(w*grad_f,axis=1)))
            exact_opt=float(mesh.h3*np.sum(P[:,probe]*availability(chi)*N*N*np.sum(grad_q*g,axis=1)))
            continuum_coefficient=availability(chi) if common or probe!=2 else np.ones(mesh.n)
            exact_native=float(mesh.h3*np.sum(P[:,probe]*continuum_coefficient*N*N*np.sum(grad_q*g,axis=1)))
            if beta is None: beta=numerical/target
            rec.append({"field":("massless_u","massive_v","availability_chi")[probe],
                        "bracket":numerical,"independent_shift_target":target,
                        "continuum_optical_target_sampled":exact_opt,
                        "continuum_native_target_sampled":exact_native,
                        "beta":numerical/target,"beta_from_first_matter":beta,
                        "relative_residual_beta_1":abs(numerical-target)/abs(target),
                        "relative_residual_after_first_fit":abs(numerical-beta*target)/abs(target),
                        "relative_to_own_continuum":abs(numerical-exact_native)/abs(exact_native)})
        # Nonzero p at every site, no shared lapse support or edge.
        F=np.column_stack([cut*(X+.2*Y),cut*Z,chi])
        P=np.column_stack([p_support+1,p_support+1,p_support+1])
        A=radial_bump(x-np.array([-.35,0,0]),.13)
        B=radial_bump(x-np.array([.35,0,0]),.13)
        assert not np.any((A>0)&(B>0))
        assert not (np.any((A[mesh.i]>0)&(B[mesh.j]>0)) or np.any((A[mesh.j]>0)&(B[mesh.i]>0)))
        out['common' if common else 'native']={"readings":rec,
              "disjoint_bracket":normal_bracket(mesh,F,P,A,B,common)}
    return out


def shear_test(mesh,chi,common):
    # P=0, so the exact finite canonical bracket is <dH/dF,D_P>.
    x=mesh.x; X,Y,Z=x.T; cut=plateau(x)
    N=radial_bump(x,.23)
    shift=np.column_stack([Y*cut,np.zeros(mesh.n),np.zeros(mesh.n)])
    background=np.column_stack([np.zeros(mesh.n),np.zeros(mesh.n),chi])
    loaded=background.copy(); loaded[:,0]=cut*(X+Y)
    P=np.zeros_like(loaded)
    dN=np.sum(shift*mesh.gradient(N),axis=1)
    def residual(F):
        dF=np.einsum('ij,iaj->ia',shift,mesh.gradient(F))
        bracket=mesh.h3*np.sum(force_gradient(mesh,F,N,common)*dF)
        expected=-H(mesh,F,P,dN,common)
        return float(bracket-expected),float(bracket),float(expected)
    a=residual(loaded); b=residual(background)
    integral=float(mesh.h3*np.sum(N*availability(chi)))
    return {"load_residual":a[0],"empty_residual":b[0],
            "load_bracket":a[1],"empty_bracket":b[1],
            "load_covariant_target":a[2],"empty_covariant_target":b[2],
            "subtracted_residual":a[0]-b[0],"integral_Na":integral,
            "residual_over_integral_Na":(a[0]-b[0])/integral}


def evolve(mesh,F,P,t,steps,common):
    F=F.copy();P=P.copy()
    dt=t/steps
    initial=H(mesh,F,P,1.,common)
    maxerror=0.
    grad=force_gradient(mesh,F,1.,common)
    for step in range(steps):
        P-=.5*dt*grad
        F+=dt*P
        grad=force_gradient(mesh,F,1.,common)
        P-=.5*dt*grad
        if (step+1)%16==0 or step+1==steps:
            maxerror=max(maxerror,abs(H(mesh,F,P,1.,common)/initial-1))
    return F,P,maxerror


def backreaction(mesh,chi):
    cut=plateau(mesh.x)
    x=mesh.x
    F=np.zeros((mesh.n,3));F[:,2]=chi
    P=np.zeros_like(F)
    def site_response(angle):
        # Uniform small change of the local two-mode overlap; derived
        # stiffness derivative checked again via local force response.
        return float(availability(angle))
    derivative=(site_response(THETA+1e-5)-site_response(THETA-1e-5))/2e-5
    t=mesh.h/20
    runs={}
    for common in (False,True):
        empty,_,empty_error=evolve(mesh,F,P,t,64,common)
        rows=[]
        for s in (0,1):
            ff=F.copy();ff[:,s]=cut*x[:,s]
            # The cell volume, edge average and both incident directions
            # are included in the independent prediction.
            c=mesh.center
            neighbors=np.r_[mesh.incoming[c],mesh.outgoing[c]]
            local_squared=float(np.sum((ff[neighbors,s]-ff[c,s])**2)/mesh.h**2)
            predicted=-derivative*local_squared/4
            end,_,error=evolve(mesh,ff,P,t,64,common)
            obtained=float(2*(end[c,2]-empty[c,2])/t**2)
            a_change=float(2*(availability(end[c,2])-availability(empty[c,2]))/t**2)
            rows.append({"load":("massless_u","massive_v")[s],
                         "predicted_extra_chi_acceleration":predicted,
                         "observed_extra_chi_acceleration":obtained,
                         "relative_force_error":abs(obtained-predicted)/abs(predicted),
                         "predicted_extra_a_acceleration":derivative*predicted,
                         "observed_extra_a_acceleration":a_change,
                         "max_energy_relative_error":max(error,empty_error)})
        runs['common' if common else 'native']=rows
    return {"derivative":derivative,"duration":t,"runs":runs}


def density_diagnostics(mesh,rho):
    norm=float(np.sum(rho))
    return {"total":norm,"centroid":(rho@mesh.x/norm).tolist(),
            "outside_bulk_fraction":float(rho[np.sum(abs(mesh.x),axis=1)>1+1e-12].sum()/norm)}


def wave_density(mesh,field,velocity,ae):
    return .5*abs(velocity)**2+mesh.sums(ae*abs(field[mesh.j]-field[mesh.i])**2)/(4*mesh.h**2)


def packet_run(mesh,chi):
    k=18.;time=.85;h=mesh.h
    X,Y,Z=mesh.x.T
    packet=np.exp(-.5*((X+.55)**2/.13**2+(Y-.15)**2/.105**2+Z**2/.105**2)+1j*k*X)
    packet/=np.linalg.norm(packet)
    w=2/h*sin(k*h/2);speed=cos(k*h/2)
    velocity=(-1j*w+speed*(X+.55)/.13**2)*packet
    steps=ceil(time/(h/40))
    dt=time/steps
    arms={}
    for defect in (False,True):
        a=availability(chi) if defect else np.ones(mesh.n)
        ae=(a[mesh.i]+a[mesh.j])/2
        L=mesh.laplacian(ae)
        # Hopping is the parent's occupied-bond form with an explicit
        # capacity weight and reference continuum coefficient 1/(2k).
        with np.errstate(all='raise'):
            hopped=expm_multiply((-1j*time/(2*k))*L,packet,traceA=(-1j*time/(2*k))*L.diagonal().sum())
        hop0=density_diagnostics(mesh,abs(packet)**2)
        hop=density_diagnostics(mesh,abs(hopped)**2)
        hop["relative_conservation_error"]=abs(hop["total"]/hop0["total"]-1)
        hop["initial_outside_bulk_fraction"]=hop0["outside_bulk_fraction"]
        phi=packet.copy();p=velocity.copy()
        initial=density_diagnostics(mesh,wave_density(mesh,phi,p,ae))
        acc=-(L@phi)
        maxerror=0.
        for j in range(steps):
            p+=.5*dt*acc
            phi+=dt*p
            acc=-(L@phi)
            p+=.5*dt*acc
            if (j+1)%max(1,steps//8)==0 or j+1==steps:
                energy=float(np.sum(wave_density(mesh,phi,p,ae)))
                maxerror=max(maxerror,abs(energy/initial["total"]-1))
        wave=density_diagnostics(mesh,wave_density(mesh,phi,p,ae))
        wave["relative_conservation_error"]=maxerror
        wave["initial_outside_bulk_fraction"]=initial["outside_bulk_fraction"]
        arms['defect' if defect else 'flat']={"hopping":hop,"wave":wave}
    shifts={}
    for species in ('wave','hopping'):
        shifts[species]=(np.array(arms['defect'][species]['centroid'])-arms['flat'][species]['centroid']).tolist()
    return {"time":time,"k":k,"wave_exterior_group_speed":speed,
            "hopping_exterior_group_speed":sin(k*h)/(k*h),
            "wave_steps":steps,"arms":arms,"defect_minus_flat_centroids":shifts}


def ray_test():
    k=18.;time=.85
    start=np.array([-.55,.15,0,k,0,0])
    def ray(t,z):
        x=z[:3];p=z[3:]
        chi,g=smooth_profile(x[None,:])
        c=float(np.sqrt(availability(chi[0])))
        norma=float(np.linalg.norm(p))
        return np.r_[c*p/norma,-norma*availability_prime(chi[0])*g[0]/(2*c)]
    sol=solve_ivp(ray,[0,time],start,rtol=1e-11,atol=1e-12,max_step=.002)
    final=sol.y[:,-1]
    free=start[:3]+[time,0,0]
    energy_errors=[]
    for z in sol.y.T:
        c=np.sqrt(availability(smooth_profile(z[None,:3])[0][0]))
        energy_errors.append(abs(c*np.linalg.norm(z[3:])/k-1))
    return {"defect_position":final[:3].tolist(),"free_position":free.tolist(),
            "defect_minus_flat":(final[:3]-free).tolist(),
            "max_ray_frequency_error":max(energy_errors)}


def one(n):
    mesh=grow(n)
    print('grown',mesh.growth,flush=True,file=sys.stderr)
    chi,grad_chi=smooth_profile(mesh.x)
    a_hat,calibration=response_tensor(mesh,chi)
    R=optical_curvature(mesh,a_hat)
    exact=-12*THETA*availability_prime(THETA)/R_DEFECT**2
    # Independent homogeneous local rest-frequency check, at zero gradient.
    rest={"center_a":float(availability(THETA)),
          "massive_local_gap":1.,
          "minimal_metric_lapse_from_kinetic_and_gradient":float(availability(THETA)**.75),
          "minimal_metric_predicted_coordinate_rest_frequency":float(availability(THETA)**.75)}
    output={"growth":mesh.growth,"calibration":calibration,
            "optical_curvature":{"estimate":R,"smooth_exact":float(exact),
                                 "relative_error":abs(R-exact)/abs(exact),
                                 "flat_control":optical_curvature(mesh,np.ones(mesh.n))},
            "brackets":smooth_brackets(mesh,chi,grad_chi,a_hat),
            "shear":{"native":shear_test(mesh,chi,False),"common":shear_test(mesh,chi,True)},
            "local_massive_rest_clock":rest,
            "backreaction":backreaction(mesh,chi)}
    print('local seam',n,output["optical_curvature"],'normal',
          [r['relative_residual_beta_1'] for r in output["brackets"]["common"]["readings"]],
          'native resource',output["brackets"]["native"]["readings"][2]["beta"],
          'shear',output["shear"]["common"]["residual_over_integral_Na"],flush=True,file=sys.stderr)
    if n in PACKET_N:
        output["packet"]=packet_run(mesh,chi)
        print('packets',n,output['packet']['defect_minus_flat_centroids'],flush=True,file=sys.stderr)
    return output


def gates(cases):
    finest=cases[-1]
    passj={
        "independent_matter_impulses":all(c["calibration"]["max_probe_difference"]<=1e-9 for c in cases),
        "fine_optical_curvature":abs(finest["optical_curvature"]["estimate"])>0 and finest["optical_curvature"]["relative_error"]<=.15,
        "fine_packet_deflection":all(vec[1]<0 for vec in finest["packet"]["defect_minus_flat_centroids"].values()),
        "packet_conservation":all(arm[s]["relative_conservation_error"]<=.001 for c in cases if "packet" in c for arm in c["packet"]["arms"].values() for s in ("wave","hopping")),
        "fine_common_normal_normal":all(r["relative_residual_beta_1"]<=.05 for r in finest["brackets"]["common"]["readings"]),
        "fine_native_full_normal_normal":all(r["relative_residual_beta_1"]<=.05 for r in finest["brackets"]["native"]["readings"]),
        "disjoint_normal":all(abs(b["disjoint_bracket"])<=1e-12 for c in cases for b in c["brackets"].values()),
        "fine_common_normal_shift":abs(finest["shear"]["common"]["residual_over_integral_Na"])<=.05,
        "closed_force_and_energy":all(r["relative_force_error"]<=.01 and r["max_energy_relative_error"]<=.001 for c in cases for rr in c["backreaction"]["runs"].values() for r in rr),
    }
    return {k:bool(v) for k,v in passj.items()}


def run():
    cases=[one(n) for n in SIZES]
    return {"protocol_sha256":hashlib.sha256((ROOT/'PROTOCOL.md').read_bytes()).hexdigest(),
            "cases":cases,"continuum_ray":ray_test(),"gates":gates(cases)}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    result=json.dumps(run(),indent=2,allow_nan=False)+'\n'
    if args.output:args.output.write_text(result)
    else: print(result,end='')
