"""Ordered periodic hard-core comparator from the bond Hessian, without a fluid action."""
from pathlib import Path
import sys,json,math
import numpy as np
from scipy.optimize import brentq,minimize_scalar
from scipy.sparse.linalg import eigsh
from network import Graph

def ordered(a,nu0,B0):
    n=nu0/a**3;B=B0/a**2
    u=(1+B*B/n)**(-.5);f=n/2;s2=f*(1-f)
    g=B*math.sqrt(u/n)
    beta=.5*(u-1/u)/math.sqrt(n)
    coeff=(1-2*f)**2/(8*s2)
    def spin(k):
        h=2*math.sin(k/2);T=2*s2*h*h/27**2
        K=3.+coeff*h*h
        H=np.array([[h*h,h*g,0],[h*g,h*h+1/u,math.sqrt(T)*beta],[0,math.sqrt(T)*beta,T*K]])
        v,w=np.linalg.eigh(H)
        return v,w[0]**2
    def threshold(k):
        h=2*math.sin(k/2)
        return (u+h*h)*(3.+coeff*h*h)-beta**2
    kc=0. if threshold(0)>=0 else brentq(threshold,0.,math.pi)
    peak=0. if not kc else minimize_scalar(lambda k:spin(k)[0][0],method="bounded",bounds=(0,kc)).x
    def rate(k):return math.sqrt(max(0.,-spin(k)[0][0]))
    frequencies,weights=spin(1.)
    return dict(a=a,mean_carriers=27*n,pressure_gradient=coeff,
                kcrit=kc,minimum_periodic_length=2*math.pi/kc if kc else None,
                fastest_k=peak,fastest_growth=rate(peak),
                periodic_first={l:rate(2*math.pi/l) for l in [16,32,64,128,256]},
                unit_k_frequencies=np.sqrt(frequencies).tolist(),unit_k_weights=weights.tolist())

if __name__=="__main__":
    w=Path(sys.argv[1]);d=json.loads((w/"calibration.json").read_text())['32768']
    g=Graph(w,d['seed'])
    # Neutral long-wave scale of the actual graph, with edge length one.
    val,v=eigsh(g.L,k=3,which="SM",tol=1.e-9,v0=np.sin(.198*np.arange(g.n)))
    err=max(np.linalg.norm(g.L@v-v*val,axis=0))
    assert abs(val[0])<1.e-10 and err<1.e-8
    out=dict(first_positive_laplacian=val[1],effective_k=math.sqrt(val[1]),residual=err)
    for key,B in [("cell_field",d["static"]["local_b"]),("graph_field",d["static"]["b"])]:
        b=B*B/d["stock"]
        ac=brentq(lambda a:a*b*b/(12*d['stock']*math.sqrt(1+b/a))-1,1,25)
        out[key]=dict(infinite_threshold=ac,rows=[ordered(a,d['stock'],B) for a in [1,5,8,12,16,32,64]])
    (w/"ordered.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
