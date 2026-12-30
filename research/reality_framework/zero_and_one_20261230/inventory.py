"""Take the unchanged state away again. Does everything that is left keep the sign by itself?   python inventory.py"""
import io,contextlib,json
import numpy as np
from scipy.linalg import expm
with contextlib.redirect_stdout(io.StringIO()):import halves as h
c,x=h.c,h.x;L=c.L;out={}
def ten(s):v=np.linalg.lstsq(c.W.T,s,rcond=None)[0]@c.ce;return [sum(p*t[k] for p,t in zip(v,c.g)) for k in range(3)]      # change, before, after
b=[m/2 for m in ten(c.b)];w=lambda th:[expm(th*m) for m in b]
# 1. the unchanged state is a line and not one direction in it
n=h.e(24);sp=lambda S:np.linalg.svd(np.array([m.ravel() for m in S]),full_matrices=False)
def proj(S):u,s,v=sp(S);v=v[s>1e-9*s[0]];return v.T@v
P=proj(h.N);d=0
for t in np.linspace(0,np.pi,7):m=np.cos(t)*n+np.sin(t)*h.JJ@n;d=max(d,abs(proj(h.keep(h.G,m))-P).max())
print('the same twelve for every direction in the line of the unchanged state: %.0e'%d)
# 2. what is there, and does it keep the thirteenth quantity b = (quarks - electrons)/2 ?
B=h.both(h.Z,h.Z);bb=np.block([[b[1],c.O if hasattr(c,'O') else np.zeros((8,8))],[np.zeros((8,8)),b[2]]]);B=h.both(bb,bb);r=0;rng=np.random.default_rng(0)
for t in(.3,1.,2.7):
    S,T,T1=w(t);q=lambda a,y:np.einsum('i,j,ijk',a,y,c.M)
    for _ in range(20):a,y=rng.normal(size=(2,8));r=max(r,abs(T1@q(a,y)-q(S@a,T@y)).max())
C=lambda m:abs(m@B-B@m).max()
inv={'the rule after = change x before':r,'the twelve carriers':max(C(m) for m in h.N),'the sign':C(h.JJ),'comparing (sizes)':abs(B+B.T).max(),'"both halves are the same"':C(h.I),'... carried around by all':max(C(m) for m in h.V)}
for k,v in inv.items():print('   %-34s %s'%(k,'keeps it' if v<1e-9 else 'BREAKS IT (%.2f)'%v));out[k]=bool(v<1e-9)
An=np.outer(n,n)-np.outer(h.JJ@n,h.JJ@n);print('   %-34s %s'%('one chosen direction in the line','keeps it' if C(An)<1e-9 else 'breaks it'));out['chosen direction']=bool(C(An)<1e-9)
# 3. is the sign one of the ten ways of carrying around?
S,T,T1=w(3*np.pi);print('three half turns of b are the sign itself: before',np.allclose(T,L[1])or np.allclose(T,-L[1]),', after',np.allclose(T1,L[1])or np.allclose(T1,-L[1]),'; on the changes: single',np.round(np.diag(S)[:2],6),'triple',np.round(np.diag(S)[2:],6))
# 4. can quantum effects break it?  (left minus right)
v=[(-.5*2*.5*2,1)];u=[(-.5,1,1),(1/6,3,1),(-.5,1,1),(1/6,3,1),(-.5,1,-1),(1/6,3,-1),(-.5,1,-1),(1/6,3,-1)];y=[-.5,1/6,-.5,1/6,-1,-1/3,0,2/3]
print('sums that would have to vanish: b %.0e, b^3 %.0e, b y^2 %.0e, b^2 y %.0e, b weak^2 %.0e, b colour^2 %.0e'%(sum(k*m*s for k,m,s in u),sum(k**3*m*s for k,m,s in u),sum(k*m*s*z*z for (k,m,s),z in zip(u,y)),sum(k*k*m*s*z for (k,m,s),z in zip(u,y)),sum(k*m for k,m,s in u[:2]),sum(k*s for k,m,s in u if m==3)))
for nm,k in(('two neutrons to two protons and two electrons',2),('four neutrons to four protons and four electrons',4)):print(nm,': electrons change by',k,', b by',-k/2,'-> forbidden')
json.dump(out,open('inventory.json','w'),indent=1)
