"""Every flat world that closes on itself (there are ten kinds). How small can the farthest place be,
if no copy of us is nearer than d?   python shapes.py <kind> <starts>
Written as the ratio  (farthest place from the best place) / (nearest copy of us)."""
import sys,json,itertools
import numpy as np
from scipy.spatial import Voronoi,cKDTree
from scipy.optimize import minimize
I=np.eye(3)
def op(s,t):return np.array(s,float),np.array(t,float)
d=np.diag;h=.5
def mono(p):a,b,c,x=np.exp(p[0]),np.exp(p[1]),np.exp(p[2]),p[3];return np.array([[a,0,0],[0,b,0],[x*c,0,c]])      # b is the axis at right angles
def ortho(p):return d(np.exp(p[:3]))
def six(p):a,c=np.exp(p[0]),np.exp(p[1]);return np.array([[a,0,0],[-a/2,a*3**.5/2,0],[0,0,c]])
def four(p):a,c=np.exp(p[0]),np.exp(p[1]);return d([a,a,c])
def free(p):return np.array([[np.exp(p[0]),0,0],[p[1],np.exp(p[2]),0],[p[3],p[4],np.exp(p[5])]])
R4=[[0,-1,0],[1,0,0],[0,0,1]];R3=[[0,-1,0],[1,-1,0],[0,0,1]];R6=[[1,-1,0],[1,0,0],[0,0,1]]       # act on fractional columns
def screw(R,n):
    out=[];M=np.eye(3)
    for k in range(n):out.append(op(M,[0,0,k/n]));M=np.array(R)@M
    return out
KIND={ # name: (cell, number of cell numbers, moves besides the lattice)
'E1 torus':(free,6,[op(I,[0,0,0])]),
'E2 half turn':(mono,4,[op(I,[0,0,0]),op(d([-1,1,-1]),[0,h,0])]),
'E3 quarter turn':(four,2,screw(R4,4)),
'E4 third turn':(six,2,screw(R3,3)),
'E5 sixth turn':(six,2,screw(R6,6)),
'E6 three half turns':(ortho,3,[op(I,[0,0,0]),op(d([-1,-1,1]),[h,0,h]),op(d([-1,1,-1]),[0,h,h]),op(d([1,-1,-1]),[h,h,0])]),
'E7 mirror':(mono,4,[op(I,[0,0,0]),op(d([1,-1,1]),[0,0,h])]),
'E8 mirror, shifted':(mono,4,[op(I,[0,0,0]),op(d([1,-1,1]),[0,0,h]),op(I,[h,h,0]),op(d([1,-1,1]),[h,h,h])]),
'E9 mirror and half turn':(ortho,3,[op(I,[0,0,0]),op(d([-1,-1,1]),[0,0,h]),op(d([1,-1,1]),[h,0,0]),op(d([-1,1,1]),[h,0,h])]),
'E10 mirror and half turn, shifted':(ortho,3,[op(I,[0,0,0]),op(d([-1,-1,1]),[0,0,h]),op(d([1,-1,1]),[h,h,0]),op(d([-1,1,1]),[h,h,h])])}
G=np.array(list(itertools.product(range(-2,3),repeat=3)),float)      # after shrink() two steps each way are enough; checked with three
def shrink(cell):                                        # short, nearly square lattice vectors, so that two steps each way are enough
    B=cell.copy()
    for _ in range(60):
        done=True;B=B[np.argsort(np.linalg.norm(B,axis=1))]
        for i in(1,2):
            for c in itertools.product((-1,0,1),repeat=i):
                v=B[i]+sum(k*B[j] for j,k in enumerate(c))
                if v@v<B[i]@B[i]-1e-12:B[i]=v;done=False
        if done:break
    return B
def points(cell,moves,x):
    B=shrink(cell);k=[(np.array(M)@x+t)@cell for M,t in moves];b=np.linalg.inv(B)
    return np.concatenate([((p@b)-np.floor(p@b)+G)@B for p in k]),B
def farthest(cell,moves,x):                              # radius of the largest empty ball among all copies of x
    P,B=points(cell,moves,x);V=Voronoi(P).vertices;f=V@np.linalg.inv(B);V=V[np.all((f>-.01)&(f<1.01),axis=1)]
    return cKDTree(P).query(V)[0].max()
def nearest(cell,moves,x):
    P,B=points(cell,moves,x);me=(x@cell);b=np.linalg.inv(B);me=((me@b)-np.floor(me@b))@B;D=np.sort(np.linalg.norm(P-me,axis=1));return D[1]
def ratio(p,kind):
    cell,n,moves=KIND[kind];c=cell(p[:n])
    try:return farthest(c,moves,p[n:n+3])/nearest(c,moves,p[n+3:n+6])
    except Exception:return 9.
def best(kind,starts,seed=0):
    cell,n,moves=KIND[kind];rng=np.random.default_rng(seed);r=[]
    for s in range(starts):
        p=np.concatenate([rng.normal(0,.35,n),rng.random(6)])
        for _ in range(3):q=minimize(ratio,p,args=(kind,),method='Nelder-Mead',options=dict(maxfev=350,xatol=1e-6,fatol=1e-7));p=q.x
        r.append((float(q.fun),[float(v) for v in p]))
    r.sort(key=lambda t:t[0]);return r
if __name__=='__main__':
    kind=[k for k in KIND if k.split()[0]==sys.argv[1]][0]
    if sys.argv[1]=='E1':                                # three known answers
        for nm,c in(('cube',I),('bcc',np.array([[-1,1,1],[1,-1,1],[1,1,-1]])/2.),('fcc',np.array([[0,1,1],[1,0,1],[1,1,0]])/2.)):print(nm,farthest(c,KIND[kind][2],np.zeros(3))/nearest(c,KIND[kind][2],np.zeros(3)))
        print('known: 0.866025 0.645497 0.707107')
    r=best(kind,int(sys.argv[2]));low=[a for a,_ in r]
    G=np.array(list(itertools.product(range(-3,4),repeat=3)),float);wide=ratio(np.array(r[0][1]),kind);assert abs(wide-r[0][0])<1e-9,(wide,r[0][0])
    print(kind,[round(a,5) for a,_ in r[:8]]);json.dump(dict(kind=kind,best=r[:5],all=[a for a,_ in r]),open(f'shapes_{sys.argv[1]}.json','w'),indent=1)
