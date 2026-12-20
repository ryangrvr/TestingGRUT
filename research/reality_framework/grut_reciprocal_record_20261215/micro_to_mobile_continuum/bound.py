"""Fast stability test by relaxing every magnetic flux independently, then comparison."""
import numpy as np
from network import Graph,solve,D

def lower(t):
    # Minimize the magnetic curvature in each formal independent circulation.
    g=t.g;u=np.exp(t.r);nu=t.nu
    h=1/u;w=1/(g.U@h)
    v=t.B*g.flux
    P=D(w)@g.U@D(h)
    load=P.T@(.5*w*v**2)
    return (nu*(D(np.cosh(t.r))+g.G.T@D(np.cosh(g.G@t.r))@g.G)-D(load)).tocsr()

def compare(t,num=12):
    R=lower(t)
    J=abs(t.J);Q=t.Q
    z=np.ones(t.g.n);log=[]
    for _ in range(num):
        x=solve(R,J@z)
        d=solve(Q,J.T@x)
        log.append(float(max(d/z)))
        z=d/max(d)+.00001
        if log[-1]<.98:break
    return log

if __name__=="__main__":
    from pathlib import Path
    import sys,json
    w=Path(sys.argv[1]);c=json.loads((w/'calibration.json').read_text())['32768']
    g=Graph(w,c['seed'])
    for a in (1.,2.,4.,5.,8.):
        t=g.tangent(c['stock']/a**3,c['static']['b']/a**2)
        print(a,t.audit,compare(t),flush=True)
