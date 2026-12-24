"""Every history of the smallest worlds, counted without any of the engine's code, for each switch the engine has. Uses the counts of ../price_range/brute.py where a lottery is on, and adds the one it was
too slow for: worlds in which every finished history counts once.   python exact.py path_to_write4"""
import os,sys,itertools,math,json
from concurrent.futures import ProcessPoolExecutor as PP
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,f'{HERE}/../price_range')
import brute as b
def plain(T,D,once=True):# a history is who writes and who reads each wall. Built one cell at a time, the same history comes up in many orders. Cells that could all have been last, no two of them neighbours, are added together with alternating signs, so each history counts once
    C=[frozenset(c) for c in T];n=len(C);full=(1<<n)-1;pieces=[{frozenset(y) for r in range(1,D+1) for y in itertools.combinations(sorted(c),r)} for c in C];near=[sum(1<<j for j in range(n) if j!=i and len(C[i]&C[j])==D) for i in range(n)]
    done=[None]*(full+1);done[0]=frozenset()
    for S in range(1,full+1):i=S.bit_length()-1;done[S]=done[S&~(1<<i)]|pieces[i]
    def fits(S,i):# may cell i be written straight after the cells in S?
        read=[p for p in pieces[i] if len(p)==D and p in done[S]]
        if not once:return True
        return not(S and not read or len(read)==D+1 and S|1<<i!=full or any(p in done[S] and not any(p<=w for w in read) for p in pieces[i]))
    f=[0]*(full+1);f[0]=1
    for S in range(1,full+1):
        t=0;stack=[(0,0,S,1)]# chosen so far, next cell to try, cells still without them, sign
        def go(A,k,sign):
            nonlocal t
            for i in range(k,n):
                if S>>i&1 and not near[i]&A:
                    B=A|1<<i;R=S&~B
                    if not f[R]:
                        go(B,i+1,-sign);continue
                    Z=R;ok=True
                    for j in range(n):
                        if B>>j&1:
                            if not fits(Z,j):ok=False;break
                            Z|=1<<j
                    if ok:t+=sign*f[R]
                    go(B,i+1,-sign)
        go(0,0,1);f[S]=t
    return f[full]
def shape(a):T,D,clock,once=a;return len(set().union(*T)),len(T),b.timed(T,D,once) if clock else plain(T,D,once),b.symmetries(T)
def visits(a):
    exe,ka,kc,clock,once,steps,seed=a;import subprocess;o=subprocess.run([exe,f'ka={ka}',f'kc={kc}','eps=1e-12','target=1',f'exact={steps}',f'seed={seed}',f'clock={clock}',f'once={once}'],capture_output=True,text=True);assert not o.returncode,o.stderr
    return {tuple(map(int,l.split()[:2])):int(l.split()[2]) for l in o.stdout.splitlines()}
def compare(exe,ka,kc,clock,once,seeds,most=7,steps=15000000,D=4):
    with PP(4) as p:L=list(p.map(shape,[(T,D,clock,once) for T in b.worlds(D,most)]));H=list(p.map(visits,[(exe,ka,kc,clock,once,steps,s) for s in seeds]))
    w={}
    for x,y,h,s in L:w[x,y]=w.get((x,y),0)+h/s
    base=(D+2,D+2);out=[]
    for k in sorted(w):
        if k!=base:r=np.array([h.get(k,0)/h[base] for h in H]);out.append(dict(sites=k[0],cells=k[1],measured=float(r.mean()),error=float(r.std(ddof=1)/len(r)**.5),exact=w[k]/w[base]*math.exp(ka*(k[0]-base[0])-kc*(k[1]-base[1]))))
    return out
SWITCHES={'the rule':(.5,.7,1,1),'no lottery':(.5,2.4,0,1),'no price':(0,.7,1,1),'no lottery, no price':(0,2.4,0,1),'rewriting allowed':(.5,1.6,1,0)}# price of sites, price of cells, lottery, writing once
def all_switches(exe,first=27125200):return {k:compare(exe,*v,[first+20*i+j for j in range(16)],steps=8000000) for i,(k,v) in enumerate(SWITCHES.items())}
if __name__=='__main__':
    for D,T in [(3,T) for T in b.worlds(3,6)]+[(4,T) for T in b.worlds(4,6)]:print(D,len(T),'walls',len(T)*(D+1)//2,'slow count',b.histories(T,D),'this count',plain(T,D))
    if len(sys.argv)>1:
        for k,v in all_switches(sys.argv[1]).items():
            for x in v:print(k,{a:float(f'{y:.5g}') for a,y in x.items()},'off by %.1f errors'%((x['measured']-x['exact'])/x['error']))
