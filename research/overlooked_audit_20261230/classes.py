"""Least action of every flux class with n^n = +-1: c = action x alpha. Smooth bound: c >= pi."""
from lib import *
import time
PL=list(it.combinations(range(4),2))
for kind,box,seed in(('rows',(2,)*4,1),('rows',(3,)*4,1),('chance',(8**.25,)*4,1),('chance',(16**.25,)*4,5),('chance',(32**.25,)*4,7),('chance',(81**.25,)*4,8)):
    o=world(kind,box,seed);H=[]
    for p in PL:# harmonic field strength of each unit flux, taken at a tenth to stay clear of the branch: linear problem
        L=o.box;a,b=p;x=o.mid[o.i];big=flux(o,a,b,1);f=arg(o.F@big);y,i=cg(o.M,-(o.F.T@f),rtol=1e-10,maxiter=20000);assert i==0 and abs(f).max()<3;H.append(f+o.F@y)
    H=np.array(H);G=H@H.T/(8*np.pi*EVEN[kind]);best={}
    for n in it.product((-1,0,1),repeat=6):
        q=n[0]*n[5]-n[1]*n[4]+n[2]*n[3]
        if abs(q)==1:
            c=np.array(n)@G@np.array(n)
            if c<best.get(q,(9e9,))[0]:best[q]=(c,n)
    iso=np.trace(G)/6*2
    print(kind,round(float(np.prod(box))),'places: mean over planes of c for one unit in two planes %.3f'%iso,'| least c, index +1: %.3f %s'%best[1],'| index -1: %.3f %s'%best[-1],flush=True)
