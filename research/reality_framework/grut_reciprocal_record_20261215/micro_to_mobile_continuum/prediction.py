"""Independent continuum calculation. No finite graph evolution imports the target frequencies."""
from pathlib import Path
import numpy as np
from scipy.optimize import brentq,minimize_scalar
import json,math,sys

def poles(k,om,u,c2=None,alpha=0.,other=False):
    """Quarter-turn of the velocity potential exchanges its momentum with a normalized coordinate."""
    h=om*math.sqrt(1/u-u)
    mat=[[k*k,k*h],[k*h,k*k+om**2/u]]
    if c2 is not None:
        g=math.sqrt(c2)*k
        mat[0].append(0.);mat[1].append(alpha*g)
        mat.append([0.,alpha*g,g*g])
    val,v=np.linalg.eigh(mat)
    w=v[0]**2
    if other:w=w*val/(k*k)
    assert abs(sum(w)-1)<1.e-11
    return val,w

def targets(nu,om,b,compress,speed):
    # Local material normalization. U_ref=1 corresponds to the relaxed record at zero field.
    u=1/math.sqrt(2)
    eps=b*b/nu;I=b*b/om**2
    vshift=eps*(.5*(u+1/u)-1)
    c2=compress*nu/(compress*nu/speed**2+vshift)
    alpha=eps*(u-1/u)/(2*math.sqrt(compress*I))
    output=dict(alpha=alpha,c0=speed,cB=math.sqrt(c2),inferred_m=compress*nu*(1/speed**2-1),
                epsilon=eps,I=I,compress=compress)
    for key,mobile,z in [('radial',False,False),('mixed',True,False),('orthogonal',False,True)]:
        v,w=poles(om,om,u,c2 if mobile else None,alpha,z)
        assert min(v)>0.
        output[key]=dict(frequencies=np.sqrt(v).tolist(),weights=w.tolist())
    return output

def continuum(out):
    target=targets(1.,1.,1.,1.,1/math.sqrt(2))
    c2=sum(t*t for t in target["mixed"]["frequencies"])-sum(t*t for t in target["radial"]["frequencies"])
    assert abs(c2-target['cB']**2)<1e-13
    critical=brentq(lambda a:a**3-16*a-16,4,5)
    runs=[]
    for a in [1.,2.,4.,critical,4.5,5.,6.,8.,10.,32.]:
        n=a**-3;B=a**-2;u=(1+B*B/n)**(-.5)
        c2=n/(n+.5*(u+1/u))
        alpha=.5*(u-1/u)/math.sqrt(n)
        kJ=math.sqrt(max(0.,alpha*alpha-u))
        if abs(critical-a)<1e-10:kJ=0.
        def low(k):return float(poles(k,1.,u,c2,alpha)[0][0])
        def growth(k):return math.sqrt(max(0.,-low(k)))
        peak_k=0.
        if kJ:
            peak_k=minimize_scalar(low,bounds=(kJ*1e-6,kJ),method="bounded",options={"xatol":1e-12}).x
            assert abs(low(kJ))<1e-10
        samples=[]
        for k in [.03,.10,.25,.5,1.,math.pi/2,math.pi,10.,100.]:
            v,w=poles(k,1.,u,c2,alpha)
            det=c2*k**4*(k*k+u-alpha**2)
            assert abs(np.prod(v)-det)<1e-11*(1+abs(det))
            assert int(np.sum(v<0))==int(k<kJ)
            samples.append(dict(k=k,minimum_squared=v[0],gamma=growth(k),
                axis_unit_mesh_symbol=2*math.sin(k/2) if k<=math.pi else None,
                unit_mesh_gamma=growth(2*math.sin(k/2)) if k<=math.pi else None))
        runs.append(dict(a=a,nu=n,u=u,c2=c2,alpha=alpha,kJ=kJ,peak_k=peak_k,
                         peak_growth=growth(peak_k) if kJ else 0.,samples=samples))
    unit=[]
    for dx in [1,.5,.25,.125,.0625]:
        k=2*math.sin(dx/2)/dx
        row=dict(dx=dx,k_eff=k)
        for key in ('radial','mixed','orthogonal'):
            v,w=poles(k,1.,1/math.sqrt(2),target["cB"]**2 if key=="mixed" else None,
                      target["alpha"],key=="orthogonal")
            row[key]=dict(frequencies=np.sqrt(v).tolist(),weights=w.tolist(),
                         max_frequency_error=max(abs(np.sqrt(v)-target[key]["frequencies"])),
                         L1_weight_error=sum(abs(w-target[key]["weights"])))
        unit.append(row)
    out.write_text(json.dumps(dict(unit=target,critical=critical,samples=runs,ordered=unit),indent=2)+"\n")
if __name__=="__main__":continuum(Path(sys.argv[1]))
