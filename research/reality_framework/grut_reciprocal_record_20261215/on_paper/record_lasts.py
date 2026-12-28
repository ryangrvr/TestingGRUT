"""What makes the first record last? For RECORD_IN_ZERO.md. Two contacts are the writer (settled in their size, touched only as a whole), two the receiver, and the rest a row of contacts that touches the writer. All together always add up to zero.
python record_lasts.py run      the frozen test, about two minutes; writes record_lasts_runs.json
python record_lasts.py score    once; writes record_lasts.json"""
import sys,os,json,time,itertools
import numpy as np
from scipy.sparse.linalg import eigsh,LinearOperator
from scipy.special import jv
from multiprocessing import Pool
HERE=os.path.dirname(os.path.abspath(__file__));ARG=list(sys.argv)
def half(n):# as many up as down: enough, since all adds up to zero
    x=np.arange(1<<n);c=np.zeros(1<<n,int)
    for i in range(n):c+=(x>>i)&1
    x=x[c==n//2];at=np.full(1<<n,-1);at[x]=np.arange(len(x));return x,at
HALF={}
def swap(n,i,j,full=False):
    if full:x=np.arange(1<<n);d=((x>>i)^(x>>j))&1;return x^(d<<i)^(d<<j)
    x,at=HALF.setdefault(n,half(n));d=((x>>i)^(x>>j))&1;return at[x^(d<<i)^(d<<j)]# S_i.S_j is half the exchange less a quarter
class Law:
    def __init__(s,n,J,full=True):s.n=n;s.J=[(swap(n,i,j,full),c/2) for (i,j),c in J.items() if c];s.off=-sum(J.values())/4;s.top=sum(abs(c) for c in J.values())*.75+1e-9
    def __call__(s,v):
        y=s.off*v
        for p,c in s.J:y=y+c*v[p]
        return y
def run(j):
    rest,quiet,seed,p=j;t0=time.time();g,h,kap,T=p;n=4+rest;row=Law(rest,{(i,i+1):1. for i in range(rest-1)});R=1<<rest;rng=np.random.default_rng(seed)
    if quiet:e,u=eigsh(LinearOperator((R,R),matvec=row,dtype=float),k=1,which='SA',v0=np.random.default_rng(0).normal(size=R));c=u[:,0]
    else:# at random among all ways in which the rest adds up to zero: a random start, freed step by step of every other size
        tot=Law(rest,{(i,k):2. for i,k in itertools.combinations(range(rest),2)});c=rng.normal(size=R)+0.
        up=np.array([bin(x).count('1') for x in range(R)]);c[up!=rest//2]=0
        for J in range(1,rest//2+1):c=c-(tot(c)+.75*rest*c)/(J*(J+1));c/=np.linalg.norm(c)
        for J in range(1,rest//2+1):c=c-(tot(c)+.75*rest*c)/(J*(J+1));c/=np.linalg.norm(c)
    s=np.zeros(16);S2=Law(4,{(i,k):2. for i,k in itertools.combinations(range(4),2)});pa=Law(4,{(0,1):1.});pb=Law(4,{(2,3):1.});M=np.stack([S2(x)+3*x-9*(pa(x)+.75*x)-9*(pb(x)+.75*x) for x in np.eye(16)]);w,v=np.linalg.eigh(M);a=v[:,0]# writer and receiver both of size one, together zero
    HALF.setdefault(n,half(n));psi=np.kron(c,a).astype(complex)[HALF[n][0]];psi/=np.linalg.norm(psi);H=Law(n,{(2,3):kap,(0,2):g,(1,2):g,(0,3):-g,(1,3):-g,(0,4):h,(1,4):h,**{(4+i,5+i):1. for i in range(rest-1)}},False);sb,sa=swap(n,2,3),swap(n,0,1);dt=1.;top=H.top;K=int(top*dt+12+6*(top*dt)**.4);co=[jv(k,top*dt)*(-1j)**k*(2 if k else 1) for k in range(K)];held=[];kept=[]
    for step in range(int(T/dt)+1):
        held.append(float(.5-.5*np.vdot(psi,psi[sb]).real));kept.append(float(.5+.5*np.vdot(psi,psi[sa]).real));x0=psi;x1=H(psi)/top;y=co[0]*x0+co[1]*x1
        for k in range(2,K):x0,x1=x1,2*H(x1)/top-x0;y=y+co[k]*x1
        psi=y
    return dict(rest=rest,quiet=quiet,seed=seed,held=held,writer_kept_least=min(kept),length=float(np.linalg.norm(psi)),seconds=time.time()-t0)
SETS=[(.5,.7,.7,250),(.5,.7,.4,250),(.5,1.2,.7,250)]
JOBS=[(14,True,0,p) for p in SETS]+[(14,False,s,p) for s in(21,22) for p in SETS]+[(r,True,0,p) for r in(10,6) for p in SETS]+[(r,False,s,p) for r in(10,6) for s in(21,22) for p in SETS]
def settled(p,rest=12):# what is left in the long run if the surroundings are endless and quiet: the lowest state of all
    g,h,k,_=p;n=4+rest;H=Law(n,{(2,3):k,(0,2):g,(1,2):g,(0,3):-g,(1,3):-g,(0,4):h,(1,4):h,**{(4+i,5+i):1. for i in range(rest-1)}},False);w=20.;sa=swap(n,0,1);m=len(sa);f=lambda v:H(v)+w*(.5*v-.5*v[sa]);e,u=eigsh(LinearOperator((m,m),matvec=f,dtype=float),k=1,which='SA',v0=np.ones(m)+np.random.default_rng(1).normal(size=m));u=u[:,0];return float(.5-.5*u@u[swap(n,2,3)])
late=lambda x:float(np.mean(x['held'][120:]))
if __name__=='__main__' and ARG[1]=='run':
    with Pool(4) as p:A=p.map(run,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/record_lasts_runs.json','w'));print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':
    A=json.load(open(f'{HERE}/record_lasts_runs.json'));q={r:[late(x) for x in A if x['quiet'] and x['rest']==r] for r in(6,10,14)};s={r:[late(x) for x in A if not x['quiet'] and x['rest']==r] for r in(6,10,14)};m=lambda x:float(np.mean(x));ok=all(x['writer_kept_least']>.9999 and abs(x['length']-1)<1e-6 for x in A);d=m(q[14])-m(s[14])
    V='nothing is said' if not ok else 'quiet room makes it last' if m(q[14])>m(q[6])+.1 and m(q[14])>=.45 and d>=.15 and m(s[14])<.35 else 'it does not' if d<.05 else 'not decided'
    json.dump(dict(verdict=V,quiet={str(r):[m(v),min(v),max(v)] for r,v in q.items()},restless={str(r):[m(v),min(v),max(v)] for r,v in s.items()},checks=ok,in_the_long_run_if_endless_and_quiet=[settled(p) for p in SETS]),open(f'{HERE}/record_lasts.json','w'),indent=1);print(open(f'{HERE}/record_lasts.json').read())
if __name__=='__main__' and ARG[1]=='time':x=run((12,True,0,(.5,.7,.7,40)));print(x['seconds'],x['held'][:3],x['length']);print([settled(p,8) for p in SETS])
