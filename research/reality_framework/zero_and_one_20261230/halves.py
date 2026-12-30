"""One copy of matter that moves and one that stays.   python halves.py
Both are (before, after). The ten ways of carrying around (charges.py) act on both alike. The change that keeps the sign acts as a carrier on the first copy only.
Demand 3 taken at its word: one state comes back unchanged from EVERY carrier. Nothing about charges is put in, and no anomaly condition."""
import json,io,contextlib
from fractions import Fraction as F
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import charges as c
    import extra_change as x
Z=np.zeros((16,16));both=lambda a,b:np.block([[a,Z],[Z,b]]);out={}
def span(S):u,s,v=np.linalg.svd(np.array([m.ravel() for m in S]),full_matrices=False);return [w.reshape(S[0].shape) for w in v[s>1e-9*s[0]]]
def close(S):
    S=span(S)
    while True:
        T=span(S+[a@b-b@a for i,a in enumerate(S) for b in S[:i]])
        if len(T)==len(S):return T
        S=T
def null(R):u,s,v=np.linalg.svd(R,full_matrices=True);return v[(s>1e-9).sum():]
keep=lambda G,e:[sum(p*m for p,m in zip(v,G)) for v in null(np.array([m@e for m in G]).T)]
K=[both(k,k) for k in x.K];W=[both(x.X[a],Z) for a in(0,1)];G=close(K+W);print('carriers in all:',len(G))
common=null(np.concatenate(G));print('one copy that moves, alone: states that all twelve leave alone:',len(null(np.concatenate(x.G))))
st={'moving before, single':0,'moving before, triple':2,'moving after, single':8,'moving after, triple':10,'fixed before, single':16,'fixed before, triple':18,'fixed after, single':24,'fixed after, triple':26};e=lambda i:np.eye(32)[i]
for k,i in st.items():print('   if the unchanged state is',k,'there are',len(keep(G,e(i))))
N=keep(G,e(24));out['carriers']=len(N);com=span([a@b-b@a for a in N for b in N]);cen=[sum(p*m for p,m in zip(v,N)) for v in null(np.array([[ (a@b-b@a).ravel()] for a in N for b in N]).reshape(len(N),len(N),-1).transpose(1,2,0).reshape(-1,len(N)))]
print('of the twelve: %d make forces among themselves, %d is a single charge'%(len(com),len(cen)));JJ=both(x.J,x.J);q=lambda m,i:-(JJ@m@e(i))@e(i)
y=cen[0];y=y/(q(y,16)/-1.);print('that charge :',{k:str(F(float(q(y,i))).limit_denominator(30)) for k,i in st.items()});out['y']={k:str(F(float(q(y,i))).limit_denominator(30)) for k,i in st.items()}
T=both(x.T3,Z);Qe=T+y;print('with the third weak one added:',{k:str(F(float(q(Qe,i))).limit_denominator(30)) for k,i in st.items()});out['Q']={k:str(F(float(q(Qe,i))).limit_denominator(30)) for k,i in st.items()}
v=[(q(y,i),1 if 'single' in k else 3,1 if 'moving' in k else -1) for k,i in st.items()];print('quantum consistency, not asked for: sum y %.0e, sum y^3 %.0e, colour %.0e, weak %.0e'%(sum(h*n*a for a,n,h in v),sum(h*n*a**3 for a,n,h in v),sum(h*a for a,n,h in v if n==3),sum(n*a for a,n,h in v if h==1)))
# ---- the relation between the copies --------------------------------------------------------------------------------
I=np.block([[Z,np.eye(16)],[Z,Z]]);V=span([I])
while True:
    U=span(V+[g@m-m@g for g in G for m in V])
    if len(U)==len(V):break
    V=U
print('the relation "both copies are the same thing", carried around by all: %d numbers'%len(V));s=[sum(p*m for p,m in zip(w,G)) for w in null(np.array([(g@I-I@g).ravel() for g in G]).T)];print('leave it alone:',len(s),'; and the unchanged state as well:',len([1 for _ in null(np.array([np.r_[(g@I-I@g).ravel(),g@e(24)] for g in G]).T)]))
ad=lambda m:np.array([[np.sum(b*(m@w-w@m)) for w in V] for b in V]);print('its electric charges:',sorted({round(abs(z),6) for z in np.linalg.eigvals(ad(Qe)).imag}),'; its y:',sorted({round(abs(z),6) for z in np.linalg.eigvals(ad(y)).imag}))
free=null(np.concatenate([np.kron(np.eye(16),k)-np.kron(k.T,np.eye(16)) for k in x.K]));print('relations that the ten leave alone: %d real numbers, so one size (and turn) for each of the four kinds of matter'%len(free));out['higgs']=len(V)
# ---- one strength for all? --------------------------------------------------------------------------------------------
a=1/127.95;b1,b2,b3=41/10,-19/6,-7;as_=.118;w=np.linspace(.15,.4,250001);a1=(1-w)*3/5/a;a2=w/a;t12=2*np.pi*(a1-a2)/(b1-b2);t23=2*np.pi*(a2-1/as_)/(b2-b3);i=np.argmin(abs(t12-t23));print('one strength for all at one height: the mixing would be %.3f here, measured 0.231'%w[i]);out['mixing']=float(w[i]);json.dump(out,open('halves.json','w'),indent=1)
