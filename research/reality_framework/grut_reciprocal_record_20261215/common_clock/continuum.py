"""Mobile stock versus a fixed material cell. Dimensionless calibration m=i=epsilon=lambda=1.
Checks the principal polynomial from the unreduced action, spectra from canonical
generators, and homogeneous cosmology from the variational equations.
"""
import argparse,json,math
import numpy as np
from pathlib import Path
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.linalg import eigvals

def principal():
    # Two response components in a target orthonormal frame. Each row is a spacetime gradient.
    rng=np.random.default_rng(400218)
    def form(j,V,i,g):
        ds=j[:,0]**2-(j[:,1:]**2).sum(axis=1)
        y=np.sqrt(ds[0]);X=ds[1:].sum()
        return .5*(y-np.sqrt(V*V-V*i*X))**2/g
    err=0;rel=0;lower=1.;margin=1.;count=0
    for _ in range(48):
        V,i,g,n=rng.uniform(.7,1.5,4)
        q=rng.normal(size=(2,4))*.060
        q[:,0]=rng.uniform(-.27,.27,2)
        X=float(q[:,0]@q[:,0]-np.sum(q[:,1:]**2))
        D=math.sqrt(V**2-V*i*X);A=V*i/D
        y=D+g*n;cs=g*n/y
        grad=np.linalg.norm(q[:,1:],ord=2)
        margin=min(margin,cs-A/D*grad**2)
        j=np.vstack(([y,0,0,0],q))
        k=rng.normal(size=3);k/=np.linalg.norm(k)
        def predicted(om,w):
            Z=q[:,0]*om-q[:,1:]@w
            delta=om*om-w@w
            mat=np.zeros((3,3))
            mat[0,0]=om*om/g-n/y*(w@w)
            mat[1:,0]=mat[0,1:]=A/g*om*Z
            mat[1:,1:]=n*A*delta*np.eye(2)+A*A*(1/g+n/D)*np.outer(Z,Z)
            return mat,delta**2*(om*om-cs*(w@w)+A/D*(Z@Z))*(n*A)**2/g
        lower=min(lower,np.min(np.linalg.eigvalsh(predicted(1.,np.zeros(3))[0])))
        for om in [0.,.31,1.,1.7,-1.2]:
            w=np.r_[om,k]; h=1.5e-4
            directions=np.array([np.outer(e,w) for e in np.eye(3)])
            def second(z):
                return (form(j+h*z,V,i,g)+form(j-h*z,V,i,g)-2*form(j,V,i,g))/h**2
            mat=np.array([[(second(a+b)-second(a-b))/4 for b in directions] for a in directions])
            exact,det=predicted(om,k)
            err=max(err,np.max(abs(mat-exact))/(1+np.max(abs(exact))))
            rel=max(rel,abs(np.linalg.det(exact)-det)/(1+abs(det)))
            count+=1
    assert err<5e-6 and rel<1e-11 and margin>0 and lower>0
    # Homogeneous comparison with the unsaturated D=V-iX/2 at V=i=n=g=1 and X=.36
    X=.36
    d=1-X/2;cs=1/(1+d)
    naive=np.roots([1.,-(1+cs+X/(1+d)),cs])
    return dict(jets=48,evaluations=count,matrix_max_scaled_error=err,det_max_scaled_error=rel,
        minimum_time_eigenvalue=lower,minimum_spatial_margin=margin,
        naive_squared_speeds=sorted(naive.tolist()),saturated_squared_speeds=[(1-X)/(1+math.sqrt(1-X)),1.0])

def spectrum(m):
    n=m/9
    u=1/math.sqrt(1+1/n);r=math.log(u)
    V=math.cosh(r);cs=n/(V+n)
    mu2=1/u;mix=math.sqrt(u/n);alpha=math.sinh(r)/math.sqrt(n)
    # Perpendicular block in x, R, T, px, pR, pT order. T is the normalized velocity potential.
    J=np.zeros((6,6));J[:3,3:]=np.eye(3);J[3:,:3]=-np.eye(3)
    def frequency(k):
        K=np.diag([k*k,k*k+mu2,cs*k*k,1.,1.,1.])
        K[0,1]=K[1,0]=mix*k
        K[1,5]=K[5,1]=alpha
        G=J@K
        poles=np.sort(np.real_if_close(-eigvals(G)**2).real)
        assert max(abs((eigvals(G)**2).imag))<1e-9
        assert max(abs(poles[::2]-poles[1::2]))<1e-8
        w=poles[::2]
        for z in w:
            F=(k*k-z)*((k*k+mu2-z)*(cs*k*k-z)-alpha**2*cs*k*k)-mix**2*k*k*(cs*k*k-z)
            assert abs(F)<1e-9
        weights=[]
        for z in w:
            pi=np.eye(6)
            for v in w:
                if v!=z:pi=pi@((-G@G-v*np.eye(6))/(z-v))
            weights.append(float((G@pi)[0,3]))
        assert abs(sum(weights)-1)<1e-8
        return w,weights
    k=.0001
    s=np.sort(np.roots([mu2,-(mu2*(cs+1)-alpha**2*cs-mix**2),cs*(mu2-alpha**2-mix**2)]))
    assert max(abs(frequency(k)[0][:2]/k**2-s))<1e-6
    z,weights=frequency(1.)
    return dict(n=n,B=1.,sound_squared=cs,threshold_margin=u-alpha**2,
          small_k_speeds_squared=s.tolist(),other_polarization_squared=u*u,
          unit_k_omega_squared=z.tolist(),unit_k_impulse_weights=weights,
          unit_k_frequencies=[math.sqrt(t) if t>0 else None for t in z])

def cosmology():
    # Spatially flat FRW, no other component or cosmological term. nu(0)=a(0)=M_Pl=1.
    # p = V dot r / D. Hamiltonian per carrier is sqrt(V^2+V p^2).
    def rhs(t,y):
        a,r,p=y
        V=math.cosh(r);n=a**-3
        e=math.sqrt(V*V+V*p*p)
        H=math.sqrt((n*e+n*n/2)/3)
        return [a*H,V*p/e,-math.sinh(r)*(2*V+p*p)/(2*e)]
    def doubled(t,y):return y[0]-2
    def ten(t,y):return y[0]-10
    ten.terminal=True
    def run(step):
        result=solve_ivp(rhs,(0,100),[1.,.9,0],method="DOP853",rtol=5e-12,atol=5e-14,
                  max_step=step,events=[doubled,ten])
        assert result.status==1
        a,r,p=result.y
        v=np.cosh(r);e=np.sqrt(v*v+v*p*p)
        n=a**-3;rho=n*e+.5*n*n
        a0=math.cosh(.9)
        # Analytic Friedmann solution for y=a^3, y'=sqrt(3(e*y+1/2)).
        check=1+math.sqrt(3*(a0+.5))*result.t+.75*a0*result.t**2
        assert max(abs(a**3/check-1))<1e-9
        return dict(time_a2=result.t_events[0][0],time_a10=result.t[-1],r_a10=r[-1],
            max_per_particle_drift=max(abs(e/a0-1)),max_relative_a3_error=max(abs(a**3/check-1)),
            rho_a1=rho[0],rho_a10=rho[-1],w_a1=.5/rho[0],w_a10=.5*1e-6/rho[-1])
    a=run(.08);b=run(.04)
    assert abs(a["r_a10"]-b["r_a10"])<1e-9
    return dict(primary=a,refined=b)

def dilution():
    # Quasistatic comparison across ideal samples. No assumption of isotropic
    # expansion with a dynamically important uniform vector field.
    def score(a):
        n=a**-3;b=a**-2
        u=1/math.sqrt(1+b*b/n)
        coeff=math.sinh(math.log(u))**2/n
        assert abs(coeff/u-a/(4*math.sqrt(1+1/a)))<1e-10
        return u-coeff
    critical=brentq(score,1.,8.)
    assert abs(critical**3-16*critical-16)<1e-10
    return dict(critical=critical,margins={a:score(a) for a in [1.,2.,4.,5.,8.]})

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--output",type=Path,required=True)
    out=p.parse_args().output
    d=dict(principal=principal(),magnetic={m:spectrum(m) for m in [3,6,9,10,11,12,13,14]},
           cosmology=cosmology(),dilution=dilution())
    out.write_text(json.dumps(d,indent=2,allow_nan=False)+"\n")
