"""Can a world that is zero, prefers nothing and has only our parts end up with matter left over?   python matter.py"""
import io,contextlib,itertools,json
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):import halves as h
from signed_tables import A8 as M
out={}
# 1. the reviewer's estimate: every right-turning neutrino that the one Higgs can make in the hot beginning
MP,g,T,c,z3=1.22e19,106.75,131.7,.012,1.2020569
Yeq=135*z3/(4*np.pi**4*g);Y=lambda m2:Yeq*c*MP/(1.66*g**.5*T)*m2*1e-18/174**2;need=8.7e-11/(28/79)
for nm,m2 in(('measured masses, the lightest zero',.002575),('three of 0.05 eV',.0075)):print('%s: made %.2e, needed %.2e, short by %.0f'%(nm,Y(m2),need,need/Y(m2)));out[nm]=need/Y(m2)
# 2. a mirror: does the structure treat matter and opposite matter alike?
S=[s for s in itertools.product((1,-1),repeat=7) if s[0]==-1 and all(abs(M[i,j,k])<1e-12 or ((1,)+s)[i]*((1,)+s)[j]==((1,)+s)[k] for i in range(8) for j in range(8) for k in range(8))]
s=np.diag((1.,)+S[0]);C=np.kron(np.eye(4),s);P=lambda Z:(lambda u,d,v:(v[d>1e-9*d[0]].T@v[d>1e-9*d[0]]))(*np.linalg.svd(np.array([m.ravel() for m in Z]),full_matrices=False))
print('there is a mirror that keeps the rule and turns the sign over:',len(S)>0 and np.allclose(C@h.JJ@C,-h.JJ));t={'the thirteen':np.allclose(P([C@m@C for m in h.G]),P(h.G)),'the twelve':np.allclose(P([C@m@C for m in h.N]),P(h.N)),'"both halves are the same"':np.allclose(C@h.I@C,h.I),'the line of the unchanged state':np.allclose(C@h.An@C if hasattr(h,'An') else 0,h.An if hasattr(h,'An') else 0)};n=h.e(24);L=np.outer(n,n)+np.outer(h.JJ@n,h.JJ@n);t['the line of the unchanged state']=np.allclose(C@L@C,L)
for k,v in t.items():print('   the mirror leaves %-34s %s'%(k,'as it is' if v else 'CHANGED'))
out['mirror']=all(bool(v) for v in t.values());print('ways in which masses can break the mirror, for 1, 2, 3, 4 families (quarks; and the same for neutrinos):',[(f-1)*(f-2)//2 for f in(1,2,3,4)])
# 3. what the three families of nature can do at most in the hot beginning (Jarlskog's measure)
mu,mc,mt,md,ms,mb=.0012,.62,162.,.0027,.053,2.8;J=3.1e-5;D=J*abs((mt**2-mc**2)*(mt**2-mu**2)*(mc**2-mu**2)*(mb**2-ms**2)*(mb**2-md**2)*(ms**2-md**2))/T**12;print('three families, quarks: about 10^%.0f of what one would like, needed about 10^-10'%np.log10(D));out['quarks']=float(np.log10(D))
# 4. a beginning with a twist: how much, and how far must it be the same?
H=1.66*g**.5*T*T/MP;sig=70*T;k=np.sqrt(sig*H);s_=2*np.pi**2/45*g*T**3;hneed=8.7e-11/(3*.0104/(4*np.pi))*s_;rho=np.pi**2/30*g*T**4;print('least twist energy at the hour when the weak force changes, if all of it counted: %.0e of everything'%(k*hneed/2/rho));out['twist']=float(k*hneed/2/rho)
a=T/2.35e-13*(g/3.91)**(1/3);hor=1/H*a*1.973e-16;N=(4.4e26*2/hor)**3;print('patches that could know of each other then: %.0e in all that we see; if each had its own sign, what is left of matter is about 10^%.0f of it'%(N,np.log10(N**-.5)));out['patches']=float(np.log10(N))
u=np.linspace(0,3,300001);f=np.exp(-u)-np.exp(-4*u);print('two twists, one twice as long: most %.4f of one'%f.max());json.dump(out,open('matter.json','w'),indent=1)
