"""The engine against exact counts of small worlds.   python check.py path_to_world steps"""
import sys,os,subprocess,itertools,numpy as np
from collections import defaultdict,Counter
from fractions import Fraction as Q
from concurrent.futures import ThreadPoolExecutor as Pool
HERE=os.path.dirname(os.path.abspath(__file__));sys.path[:0]=[HERE,f'{HERE}/../holding'];import exact,count
def visits(exe,seeds,steps,**a):
    def one(s):
        o=subprocess.run([exe,f'exact={steps}','eps=1e-12','target=1',f'seed={s}']+[f'{k}={v}' for k,v in a.items()],capture_output=True,text=True);assert not o.returncode,o.stderr
        return {tuple(map(int,l.split()[:-1])):int(l.split()[-1]) for l in o.stdout.splitlines()}
    with Pool(4) as p:return list(p.map(one,seeds))
def table(w,H,base=None):# w: exact weights. Kinds outside w are left out on both sides. How many agree within five errors or 2%?
    z=sum(w.values());out=[];T=[sum(h.get(k,0) for k in w) for h in H]
    for k in w:
        r=np.array([h.get(k,0)/t for h,t in zip(H,T)]);q=w[k]/z
        if q>1e-3:e=r.std(ddof=1)/len(r)**.5+1e-12;out.append((abs(r.mean()-q)<=max(5*e,.02*q),abs(r.mean()/q-1),(r.mean()-q)/e))
    return dict(kinds=len(w),compared=len(out),agree=int(sum(x[0] for x in out)),largest_difference_percent=round(float(100*max(x[1] for x in out)),1),mean_square_in_errors=round(float(np.mean([x[2]**2 for x in out])),2))
def free(exe,steps,seeds,ka,kc,most=12):# whole worlds under the repaired rule
    W=exact.worlds(most);return table({k:float(v)*np.exp(ka*k[0]-kc*k[1]) for k,v in W.items()},visits(exe,seeds,steps,ka=ka,kc=kc))
def old(exe,steps,seeds,ka,kc,most=7):# the old wording, against the brute-force count of ../price_range/brute.py. It knows only worlds that are proper complexes, so the world of two cells is left out
    import exact as _;import importlib.util as u;s=u.spec_from_file_location('b',f'{HERE}/../price_range/brute.py');b=u.module_from_spec(s);s.loader.exec_module(b);w=defaultdict(float)
    for T in b.worlds(4,most):w[len(set().union(*T)),len(T)]+=b.timed(T,4)/b.symmetries(T)*np.exp(ka*len(set().union(*T))-kc*len(T))
    full=lambda k:k[1]<=max(x[1] for x in w);return table(dict(w),visits(exe,seeds,steps,ka=ka,kc=kc,ever=1))
def held(exe,steps,seeds,ka,kc,n=9,m=6,c=4,half=5):# space at time 0, with so many cells before it and after it: the sum over pasts, squared
    first=count.tidy([set(x) for x in itertools.combinations(range(5),4)])[0];psi=[Counter({first:1.})]# psi[i]: pasts of i+1 cells, a price of sites paid when a site is written
    for i in range(half-1):
        q=Counter()
        for a,v in psi[-1].items():
            sa=len({x for y in a for x in y})
            for b in count.moves([set(x) for x in a],99):k,_=count.tidy(b);q[k]+=v/len(a)*np.exp(ka*(len({x for y in k for x in y})>sa)-kc)
        psi.append(q)
    w=defaultdict(float)
    for i,P in enumerate(psi):
        for j,F in enumerate(psi):
            for a in P.keys()&F.keys():
                s=len({x for y in a for x in y});sym=count.tidy([set(x) for x in a])[1];w[len(a),s,i+1,i+j+2]+=P[a]*F[a]*np.exp(-ka*(s-5))*sym/len(a)**2*np.exp(-.1*(len(a)-n)**2-.5*(s-m)**2-.3*(i+1-c)**2)
    return table(dict(w),visits(exe,seeds,steps,ka=ka,kc=kc,cells=n,sites=m,past=c))
if __name__=='__main__':
    exe,steps=sys.argv[1],int(sys.argv[2])
    for f,k in((free,dict(ka=.5,kc=.5)),(free,dict(ka=-1,kc=.3)),(old,dict(ka=1.5,kc=.55)),(held,dict(ka=0,kc=.6)),(held,dict(ka=-1,kc=.4))):print(f.__name__,k,f(exe,steps,range(1,17),**k),flush=True)
