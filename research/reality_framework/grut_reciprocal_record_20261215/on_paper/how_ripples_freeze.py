"""How do gravity's own ripples freeze the net? After the score of section 9 of THE_MOVING_WORLD.md, and no test.   python how_ripples_freeze.py"""
import sys,os
sys.argv=['x','n'];sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import own_ripples_freeze as o;np=o.np;m,a=o.m,o.a
from multiprocessing import Pool
from seven_places import one_cell
def full(U,soft):# the push of gravity's own ripples, and what it is made of. soft: ripples that cost less than this count as if they cost it
    try:w=m.sl.Net(U*o.L,o.BOX,m.flat(U*o.L,o.BOX)['cells'])
    except AssertionError:return np.inf,0,0,0,0
    H=[one_cell(q,np.ones(4))[0] for q in w.Q];cm=np.array([[(q[i]+q[j])/2 for i,j in m.sl.PAIRS] for q in w.Q]);n=len(w.s0);t=0;lo=9e9;neg=0
    for q in o.Q:
        A=np.zeros((n,n),complex);p=np.exp(1j*(cm@q))
        for c in range(len(w.Q)):np.add.at(A,(w.I[c][:,None],w.I[c][None]),H[c]*p[c].conj()[:,None]*p[c][None])
        e=np.linalg.eigvalsh(A);b=abs(e);k=b>1e-7*b.max();t+=.5*np.log(np.maximum(b[k],soft)).sum()/2;lo=min(lo,b[k].min());neg+=(e[k]<0).sum()/2
    return t,lo,neg,len(w.V),float(w.vol.min()) if hasattr(w,'vol') else 0
def f(j):
    soft,s=j;g=np.random.default_rng(s);U=g.random((o.N,4));e=full(U,soft)
    while not np.isfinite(e[0]):U=g.random((o.N,4));e=full(U,soft)
    d=.1;out=[];X=U.copy();X0=X;acc=tot=0
    for k in range(36):
        for _ in range(o.N):
            i=g.integers(o.N);y=d*g.normal(size=4);V=U.copy();V[i]=(V[i]+y)%1;h=full(V,soft);tot+=1
            if g.random()<np.exp(min(0,e[0]-h[0])):U,e=V,h;X[i]+=y;acc+=1
        if k%4==3:d=min(.5,d*(1.4 if acc>.4*tot else .7 if acc<.2*tot else 1));acc=tot=0
        if k==17:X0=X.copy()
        if k%7==0 or k==35:out.append((round(e[0],1),float('%.1e'%e[1]),e[3]))
    D=X-X0;D-=D.mean(0);return j,round(float(np.cos(2*np.pi*D).mean()),2),round(d,3),out
if __name__=='__main__':
    with Pool(4) as p:
        for x in p.imap_unordered(f,[(0.,1),(0.,2),(.1,1),(1.,1)]):print('ripples cheaper than',x[0][0],'count as that | run',x[0][1],'kept',x[1],'step',x[2],'| push, cheapest ripple, cells along the way:',x[3],flush=True)
