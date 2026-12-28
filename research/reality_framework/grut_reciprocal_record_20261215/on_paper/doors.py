"""Quick checks for DOORS.md: masses, neutrinos, pure music, one hand. Nothing is fitted. Looked at, not frozen.    python doors.py     half a minute; writes doors.json"""
import sys,os,json,math,itertools
import numpy as np
from scipy.optimize import brentq
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);sys.argv=['x','n'];R={};own=lambda a:float(np.sum(a)**2/len(a)/np.sum(np.square(a)))# own share of a rule A with pitches a: (mean)^2 over mean of squares. No basis enters
tau,dt=1776.93,.09;r=lambda t:np.sqrt([.51099895069,105.6583755,t]);turn=lambda a:min(abs(np.angle((np.array(p)*np.exp(-2j*np.pi*np.arange(3)/3)).mean())) for p in itertools.permutations(a));n4=np.array([[0,0,1,0],[0,0,0,1],[1,0,0,0],[0,1,0,0]])
R['own share']={'an end that points along a contact, (1 - pointing)/2':own(np.linalg.eigvalsh((np.eye(4)-n4)/2)),'electron, muon, tau':[own(r(tau)),abs(own(r(tau+dt))-own(r(tau)))],'the same at the Z mass':own(np.sqrt([.48307e-3,.101766,1.72856])),'up quarks at the Z mass':own(np.sqrt([1.23e-3,.620,168.3])),'down quarks at the Z mass':own(np.sqrt([2.67e-3,.0533,2.84]))}
R['tau if own = shared, MeV']=brentq(lambda t:own(r(t))-.5,1500,2000);R['turn of the three']=[turn(r(tau)),abs(turn(r(tau+dt))-turn(r(tau))),2/9];rng=np.random.default_rng(1);q=np.sqrt(np.exp(rng.uniform(0,math.log(4000),(4000000,3))));R['three masses at random come as near']=float((abs(q.sum(1)**2/3/(q*q).sum(1)-.5)<5.5e-6).mean())
d21,d3=7.388e-5,2.509e-3# JUNO, 2609.37895
def nu(x,o):m=(x,math.sqrt(x*x+d21),math.sqrt(x*x+d3)) if o=='normal' else (math.sqrt(x*x+2.482e-3),math.sqrt(x*x+2.482e-3+d21),x);s=[-1,1,1] if o=='normal' else [1,1,-1];return np.array(m),own(np.array(s)*np.sqrt(m))
R['neutrinos if own = shared, meV']={}
for o in('normal','inverted'):x=brentq(lambda y:nu(y,o)[1]-.5,1e-9,.02);m=nu(x,o)[0]*1e3;R['neutrinos if own = shared, meV'][o]=dict(masses=m.round(2).tolist(),sum=float(m.sum()))
R['pure music']={str(d):dict(highest_over_mean=1+2/d,may_be_at_most=2) for d in(1,1.5,2,3,4)}
s=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)];K=[k for k in itertools.product(range(-7,8),repeat=3) if sum(x*x for x in k)<=49];C=2*np.pi*np.array(list(itertools.product(range(16),repeat=3)))/16;z=lambda f,P:int(sum((abs(np.linalg.eigvalsh(sum(f(k[i])*s[i] for i in range(3))))<1e-9).sum() for k in P));R['one hand alone: states that weigh nothing']=dict(finitely_many_tones=z(float,K),even_cells=z(np.sin,C))
R['directions and turns']={str(d):[d,d*(d-1)//2] for d in(1,2,3,4,5)}
import grow_up as g
def floor(d,n=48,seed=1):p=2/d;l=np.append(0,(np.arange(1,n)/(n-1))**p)*((1+2*p)/p**2)*(1+p);rng=np.random.default_rng(seed);O=np.linalg.qr(np.vstack([np.full(n,n**-.5),rng.normal(size=(n-1,n))]).T)[0].T;O=O*np.sign(O[0,0]);return [O:=g.settle(l,O,w,it,1e-9) if not isinstance(O,tuple) else g.settle(l,O[0],w,it,1e-9) for w,it in((10,300),(3,300),(1,400),(.3,600),(1,3000))][-1][1]/n
R['discord that is left with pure music, 48 places']={str(d):float(np.median([floor(d,seed=q) for q in(1,2,3)])) for d in(1.5,2.,2.5,3.,4.)}
json.dump(R,open(f'{HERE}/doors.json','w'),indent=1);print(json.dumps(R,indent=1))
