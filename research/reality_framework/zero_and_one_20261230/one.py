"""One assumption: it realizes itself. Take away one piece at a time and see what is left of the forces.   python one.py"""
import io,contextlib,json
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):import halves as h
c,x=h.c,h.x;out={}
def rk(S,tol=1e-9):return int((np.linalg.svd(np.array([m.ravel() for m in S]),compute_uv=False)>tol).sum())
def grow(S):                                                 # closure, with an orthonormal basis kept small
    B=h.span(S)
    while True:
        r=np.random.default_rng(0);n=len(B);R=[sum(a*b for a,b in zip(r.normal(size=n),B)) for _ in range(6)];T=h.span(B+[p@q-q@p for p in R for q in B])
        if len(T)==n:return B
        B=T
n=h.e(24);left=lambda G:len(G)-np.linalg.matrix_rank(np.array([m@n for m in G]),tol=1e-9)
def link(G):return len(h.null(np.array([np.r_[(m@h.I-h.I@m).ravel(),m@n] for m in G]).T))
full=h.G;print('all pieces: %d carriers, %d without mass'%(left(full),link(full)));out['all']=[int(left(full)),int(link(full))]
al=h.null(c.P);al=[[c.skew(v[k*28:(k+1)*28]) for k in range(3)] for v in al];Z8=np.zeros((8,8));D=lambda t:np.block([[t[1],Z8],[Z8,t[2]]])
W=grow([h.both(D(t),D(t)) for t in al]+[h.both(X,h.Z) for X in x.X]);print('it does not tell itself from its opposite: %d carriers, %d without mass'%(left(W),link(W)));out['no sign']=[int(left(W)),int(link(W))]
print('it does not know itself again (nothing stays): %d carriers'%len(full));out['no unchanged']=len(full)
K=h.K;print('its changes do not act: %d carriers, and no weak force; %d leave the unchanged state alone'%(len(K),left(K)));out['no action']=[len(K),int(left(K))]
print('the two halves are not the same thing: %d carriers, all of them without mass'%left(full))
json.dump(out,open('one.json','w'),indent=1)
