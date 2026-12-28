"""Does a written record make its parts let go, and does that keep it? For LETTING_GO.md. The world of moving links is the reviewer's (issue 36): six smallest contacts that add up to zero, links that carry an arrow, one arrow more in or out at each place, links move around triangles.
python letting_go.py run      the frozen test; writes letting_go_runs.json
python letting_go.py score    once; writes letting_go.json"""
import sys,os,json,time
import numpy as np
from itertools import combinations,product
from collections import Counter
from scipy.sparse import csr_matrix
from scipy.linalg import null_space,eigh
from scipy.special import jv
from multiprocessing import Pool
HERE=os.path.dirname(os.path.abspath(__file__));ARG=list(sys.argv);N=6;P=range(N);ONE=np.eye(5)
def patterns(rem,edges=()):# all ways to lay arrows so that the first three places give one more than they get, and the others the reverse
    if len(rem)==1:
        if rem[0]==0:yield tuple(sorted(edges))
        return
    i=N-len(rem)
    for a in product((-1,0,1),repeat=len(rem)-1):
        if sum(a)==rem[0]:
            new=tuple(u+v for u,v in zip(rem[1:],a))
            if all(abs(x)<len(new) for x in new):yield from patterns(new,edges+tuple((i,j) if x==1 else (j,i) for j,x in enumerate(a,i+1) if x))
ALL=list(patterns((1,1,1,-1,-1,-1)));AT={e:i for i,e in enumerate(ALL)}
X3,Y4=list(combinations(P,3)),list(combinations(P,4));V=null_space(np.array([[set(t)<set(y) for t in X3] for y in Y4],float))# the five ways to be zero
def swap(i,j):g=[j if k==i else i if k==j else k for k in P];return V.T@np.eye(20)[:,[X3.index(tuple(sorted(g[k] for k in t))) for t in X3]]@V
SS={(i,j):.5*swap(i,j)-.25*ONE for i in P for j in P if i!=j};CYC=[((i,j),(j,k),(k,i)) for i,j,k in combinations(P,3)];CYC+=[tuple((j,i) for i,j in c) for c in CYC]
def moves(e):
    F=set(e)
    for c in CYC:
        if F.isdisjoint(c):
            new=tuple(sorted((F-{(j,i) for i,j in c})|{(i,j) for i,j in c if (j,i) not in F}))
            if new in AT:yield AT[new]
MOVE=csr_matrix(tuple([(lambda l:(np.ones(len(l)),tuple(zip(*l))))([(i,f) for i,e in enumerate(ALL) for f in moves(e)])][0]),shape=(len(ALL),)*2)
STAR=((0,4),(0,5),(1,0),(2,5),(5,3));PAIRS=[(1,4),(0,5),(2,3)]# a double star. Outer pairs: the source. Middle pair: the receiver
_,LAB=eigh(sum(w*(.75*ONE+SS[p]) for w,p in zip([4,2,1],PAIRS)))# states 000,011,101,110,111
settled=lambda p:.25*ONE-SS[p]
APART=np.array([len(e)==3 and {frozenset(p) for p in e}=={frozenset(p) for p in PAIRS} for e in ALL])
def shape(e):d=Counter(z for p in e for z in p);return len(e)==5 and sorted(d.values())==[1,1,1,1,3,3]
DOUBLE=np.array([shape(e) for e in ALL])
def run(j):
    mu,h,start,T,rule=j;t0=time.time();D=np.zeros((len(ALL),5,5))
    for i,e in enumerate(ALL):
        d=Counter(z for p in e for z in p);D[i]=len(e)*mu*ONE+sum((SS[p] for p in e if rule=='every link' or d[p[0]]+d[p[1]]>2),np.zeros((5,5)))
    H=lambda y:np.einsum('iab,ib->ia',D,y)-h*(MOVE@y);w=np.linalg.eigvalsh(D);lo,hi=w.min()-h*22,w.max()+h*22;c,r=(hi+lo)/2,(hi-lo)/2;dt=4.;K=int(r*dt+14+6*(r*dt)**.4);co=[jv(k,r*dt)*(-1j)**k*(2 if k else 1) for k in range(K)]
    y=np.zeros((len(ALL),5),complex);y[AT[STAR]]=LAB[:,{'source on':4,'source off':1}[start]];B=settled(PAIRS[1]);O=[]
    for s in range(int(T/dt)+1):
        p=np.einsum('ia,ab,ib->i',y.conj(),B,y).real;n=(abs(y)**2).sum(1);O.append([float(x) for x in(p.sum(),p[APART].sum(),n[APART].sum(),n[DOUBLE].sum(),n[AT[STAR]],n.sum())]);f=lambda z:(H(z)-c*z)/r;a,b=y,f(y);z=co[0]*a+co[1]*b
        for k in range(2,K):a,b=b,2*f(b)-a;z=z+co[k]*b
        y=z*np.exp(-1j*c*dt)
    return dict(mu=mu,h=h,start=start,rule=rule,track=O,seconds=time.time()-t0)
if __name__=='__main__' and ARG[1]=='pilot':
    J=[(mu,h,s,400.,'every link') for h in(.1,.2) for mu in(.9,1.0,1.1,1.25) for s in('source on','source off')]
    with Pool(4) as p:
        for x in p.map(run,J,chunksize=1):t=np.array(x['track'])[25:];m=t.mean(0);print(x['h'],x['mu'],x['start'],'receiver settled %.3f'%m[0],'| apart %.3f, and settled there %.3f of it'%(m[2],m[1]/max(m[2],1e-9)),'| double star %.3f, the same one %.3f'%(m[3],m[4]),'norm %.5f'%t[-1,5],'%.0fs'%x['seconds'],flush=True)
JOBS=[(mu,h,s,800.,rule) for rule,ms in(('every link',(.95,1.05,1.15,1.35)),('only with a third',(.75,))) for mu in ms for h in(.05,.15) for s in('source on','source off')]
if __name__=='__main__' and ARG[1]=='exact':# what holds the double star
    HG=sum(SS[p] for p in STAR);w,v=np.linalg.eigh(HG);u=v[:,0];print(json.dumps(dict(double_star=w.round(6).tolist(),plain_star=np.linalg.eigvalsh(sum(SS[0,k] for k in range(1,6))).round(6).tolist(),lowest_state_receiver_settled=float(u@settled(PAIRS[1])@u),patterns=len(ALL),moves=int(MOVE.nnz))))
if __name__=='__main__' and ARG[1]=='run':
    with Pool(4) as p:A=p.map(run,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/letting_go_runs.json','w'));print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':
    A=json.load(open(f'{HERE}/letting_go_runs.json'));T={}
    for x in A:t=np.array(x['track']);m=t[len(t)//2:].mean(0);T.setdefault(f"{x['rule']}, price {x['mu']}, links move at {x['h']}",{})[x['start']]=dict(receiver_settled=float(m[0]),apart=float(m[2]),settled_when_apart=float(m[1]/max(m[2],1e-12)),double_star=float(m[3]),the_same_one=float(m[4]),length=float(t[-1,5]))
    gap=[abs(v['source on']['receiver_settled']-v['source off']['receiver_settled']) for v in T.values()];ap=[v['source on']['apart'] for v in T.values()];ok=all(abs(q['length']-1)<1e-6 for v in T.values() for q in v.values());V='nothing is said' if not ok else 'it lets go and remembers' if any(v['source on']['apart']>.3 and v['source on']['settled_when_apart']>.8 for v in T.values()) else 'it forgets' if max(gap)<.05 and max(ap)<.05 else 'not decided'
    json.dump(dict(verdict=V,largest_trace_of_the_source=max(gap),most_apart=max(ap),chance=.4,table=T),open(f'{HERE}/letting_go.json','w'),indent=1);print(V,max(gap),max(ap));[print(k,{a:{c:round(d,3) for c,d in b.items()} for a,b in v.items()}) for k,v in T.items()]
