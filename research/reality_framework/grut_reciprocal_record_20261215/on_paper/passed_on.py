"""The fifth proposition in the smallest closed world. Matter runs in closed rounds, and the only thing that counts are the changes of the walls that end there. Six cells, fifteen pieces, twenty walls, two sizes of wall. Every history is summed, none is left out. For WHAT_IS_PASSED_ON.md.
python passed_on.py check    against an integral that knows nothing of cells
python passed_on.py run      the frozen sums; writes passed_on_runs.json
python passed_on.py rest     the larger walls, by a faster way to the same sums
python passed_on.py score    once; writes passed_on.json"""
import sys,os,json,math,time,itertools as it;from functools import lru_cache
ARG12=list(sys.argv);sys.argv=['x','n'];HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import numpy as np
from one_model import spin
FACES=list(it.combinations(range(6),3));FI={f:i for i,f in enumerate(FACES)};LINKS=list(it.combinations(range(6),2))
tri=lambda *a:FI[tuple(sorted(a))]
ROUNDS=dict(none=[],A=[(0,1,2)],B=[(3,4,5)],both=[(0,1,2),(3,4,5)],long=[(0,1,2,3,4,5)])# closed rounds of matter, told by the cells they go through
def through(rounds):# for each cell the two neighbours between which matter passes, and for each piece whether it is crossed
    T={};P=set()
    for r in rounds:
        for i,c in enumerate(r):T[c]=tuple(sorted((r[i-1],r[(i+1)%len(r)])));P.add(tuple(sorted((c,r[(i+1)%len(r)]))))
    return T,P
@lru_cache(None)
def piece(J,end):# all ways in which walls of J halves, and an end of `end` halves if there is one, are together zero: a real basis. And what is seen of the shape: the products of the arrows of the walls
    J=tuple(J);K=[j for j in J]+([end] if end else []);n=[k+1 for k in K]
    if sum(K)%2:return None
    S=[[np.kron(np.kron(np.eye(int(np.prod(n[:i]))),s),np.eye(int(np.prod(n[i+1:])))) for s in spin(k)] for i,k in enumerate(K)];T=[sum(s[a] for s in S) for a in range(3)];w,v=np.linalg.eigh(sum(t@t for t in T).real);v=v[:,w<1e-8]
    if v.shape[1]==0:return None
    X={(a,b):v.T@sum(S[a][k]@S[b][k] for k in range(3)).real@v for a,b in it.combinations(range(4),2)};return v.T.reshape([v.shape[1]]+n),X
def shares(J,X,d):# how the squared edges of each wall share out, from the arrows of this piece alone. The same if an end sticks out
    C=[j/2*(j/2+1) for j in J];I=np.eye(d);Q={}
    for (a,b),x in X.items():Q[a,b]=Q[b,a]=C[a]*C[b]*I-x@x-x
    R={}
    for b in range(4):
        w,v=np.linalg.eigh(sum(Q[b,c] for c in range(4) if c!=b));h=(v*w**-.5)@v.T
        for c in range(4):
            if c!=b:R[b,c]=h@Q[b,c]@h
    return R
EPS=lru_cache(None)(lambda n:np.array([[(-1.)**a if b==n-1-a else 0. for b in range(n)] for a in range(n)]))# turns a wall over to its other side
@lru_cache(None)
def cell(c,size,pas,end,rule):# what one cell does, in the ways of its five pieces. size: its ten walls. pas: the neighbours between which matter passes. rule: 'glue', or 'least': only the least disagreement that the glued state can see
    O=[e for e in range(6) if e!=c];W=dict(zip([tri(c,a,b) for a,b in it.combinations(O,2)],size));T=[];sub=[];lab=iter('abcdefghijklmnopqrstuvwxyz');name={tri(c,a,b):next(lab) for a,b in it.combinations(O,2)};es=next(lab);Rs=[];ds=[]
    for k,e in enumerate(O):
        F=[f for f in range(6) if f not in(c,e)];J=tuple(W[tri(c,e,f)] for f in F);p=piece(J,end if pas and e in pas else 0)
        if p is None:return None
        t,Xs=p;l=[name[tri(c,e,f)] for f in F]+([es] if pas and e in pas else [])
        for i,f in enumerate(F+([None] if pas and e in pas else [])):# two pieces on one wall. Turned over if both begin here or both end here
            g=f if f is not None else [q for q in pas if q!=e][0]
            if e<g and ((c<e and c<g) or (c>e and c>g)):
                M=EPS(t.shape[i+1]);M=M.T if c<e else M# begin: the inverse, end: itself. First index: the lower neighbour
                t=np.moveaxis(np.tensordot(M,t,(0,i+1)),0,i+1)
        T.append(t);sub.append('VWXYZ'[k]+''.join(l));ds.append(t.shape[0]);Rs.append((F,shares(J,Xs,t.shape[0]) if rule!='glue' else None))
    y=np.einsum(','.join(sub)+'->VWXYZ',*T,optimize=('greedy',1e9))
    if rule=='glue':return y
    if not abs(y).max()>1e-13:return (y,y) if rule=='two' else y
    H=np.zeros((int(np.prod(ds)),)*2);one_={};on=lambda M,k:np.kron(np.kron(np.eye(int(np.prod(ds[:k]))),M),np.eye(int(np.prod(ds[k+1:]))))
    for (i,a),(j,b) in it.combinations(enumerate(O),2):
        for f in O:
            if f in(a,b):continue
            p,q=Rs[i][1][Rs[i][0].index(b),Rs[i][0].index(f)],Rs[j][1][Rs[j][0].index(a),Rs[j][0].index(f)];one_[i]=one_.get(i,0)+p@p/30;one_[j]=one_.get(j,0)+q@q/30;H-=np.kron(np.kron(np.kron(np.kron(np.eye(int(np.prod(ds[:i]))),p),np.eye(int(np.prod(ds[i+1:j])))),q),np.eye(int(np.prod(ds[j+1:]))))/15
    for i,p in one_.items():H+=on(p,i)
    w,v=np.linalg.eigh(H);z=v.T@y.ravel();n=np.linalg.norm(z);k=0
    while k<len(w):# level by level, a level with all its states
        m=k
        while m<len(w) and w[m]-w[k]<1e-9:m+=1
        if np.linalg.norm(z[k:m])>1e-9*n:
            u=(v[:,k:m]@z[k:m]).reshape(ds);return (y,u) if rule=='two' else u

        k=m
SHEETS={}
def look(c,size,pas,end,rule):k=(c,size,pas,end if pas else 0);return (None if TABLE[k] is None else TABLE[k][rule=='least']) if k in TABLE else cell(c,size,pas,end,rule)
def sheets(rounds,end):# all ways to have odd and even walls that fit the matter
    J=np.zeros(15,int)
    if end%2:
        for p in through(rounds)[1]:J[LINKS.index(p)]=1
    key=tuple(J)
    if key not in SHEETS:
        M=np.array([[int(set(l)<=set(f)) for f in FACES] for l in LINKS]);Z=((np.arange(1<<20)[:,None]>>np.arange(20))&1).astype(np.int8) if '_' not in SHEETS else SHEETS['_'];SHEETS['_']=Z;SHEETS[key]=Z[((Z@M.T.astype(np.int8))%2==J).all(1)]
    return SHEETS[key]
TABLE={}# cells worked out before
def total(rounds,even,odd,weight=None,end=1,rule='glue',each=False):# the whole sum. weight: what a wall of so many halves counts
    weight=weight or (lambda n:n+1.);T,_=through(rounds);O=[[e for e in range(6) if e!=c] for c in range(6)];S=0;L=[]
    for z in sheets(rounds,end):
        n=np.where(z,odd,even);C=[look(c,tuple(int(n[tri(c,a,b)]) for a,b in it.combinations(O[c],2)),T.get(c),end,rule) for c in range(6)]
        if any(x is None for x in C):v=0.
        else:nm=dict(zip(LINKS,'abcdefghijklmno'));v=float(np.einsum(','.join(''.join(nm[tuple(sorted((c,e)))] for e in O[c]) for c in range(6))+'->',*C,optimize=('greedy',1e9)))*float(np.prod([weight(int(k)) for k in n]))
        S+=v;L.append((int(z.sum()),v))
    return (S,L) if each else S
if __name__=='__main__' and ARG12[1:]==['check']:
    t=time.time();w=.35;wt=lambda n:w if n==1 else 1.;ex={k:total(r,0,1,wt) for k,r in ROUNDS.items()};print('walls of none or one half, by cells',{k:round(v,6) for k,v in ex.items()},'%.0fs'%(time.time()-t))
    g=np.random.default_rng(1);A={k:[] for k in ROUNDS};mul=lambda a,b:np.stack([a[:,0]*b[:,0]-(a[:,1:]*b[:,1:]).sum(1),*(a[:,0]*b[:,i]+b[:,0]*a[:,i]+a[:,1+i%3]*b[:,1+(i+1)%3]-a[:,1+(i+1)%3]*b[:,1+i%3] for i in(1,2,3))],1);inv=lambda a:a*np.array([1,-1,-1,-1])
    for _ in range(12):
        N=200000;U={}
        for l in LINKS:q=g.normal(size=(N,4));U[l]=q/np.linalg.norm(q,axis=1)[:,None]
        P=np.ones(N)
        for a,b,c in FACES:P*=1+w*2*mul(mul(U[a,b],U[b,c]),inv(U[a,c]))[:,0]
        def chi(r):
            u=U[r[0],r[1]]
            for a,b in zip(r[1:-1],r[2:]):u=mul(u,U[a,b])
            return 2*mul(u,inv(U[r[0],r[-1]]))[:,0]
        for k,r in ROUNDS.items():A[k].append((P*np.prod([chi(x) for x in r],0) if r else P).mean())
    print('the same by chance over all turns   ',{k:'%.5f +- %.5f'%(np.mean(v),np.std(v)/len(v)**.5) for k,v in A.items()})
PASS=[(c,None) for c in range(6)]+[(c,p) for r in('both','long') for c,p in through(ROUNDS[r])[0].items()]
def one_cell_job(a):c,size,pas,end=a;return (c,size,pas,end if pas else 0),cell(c,size,pas,end,'two')
def sizes_for(c,pas,end,even,odd):# all ways in which the ten walls of a cell can be odd or even, so that each piece can be zero
    O=[e for e in range(6) if e!=c];P=list(it.combinations(O,2));out=[]
    for z in it.product((0,1),repeat=10):
        if all(sum(x for x,p in zip(z,P) if e in p)%2==(end%2 if pas and e in pas else 0) for e in O):out.append(tuple(odd if x else even for x in z))
    return out
def whole(a):
    rule,k,even,odd,end=a;s,L=total(ROUNDS[k],even,odd,end=end,rule=rule,each=True);D={}
    for n,v in L:D.setdefault(n,[0,0.,0.])[0]+=1;D[n][1]+=v;D[n][2]+=abs(v)
    return f'{rule}, {k}',dict(sum=s,by_odd_walls={str(n):D[n] for n in sorted(D)})
def faster(even,odd,end,cores):# the same sums, shared out
    from multiprocessing import Pool
    with Pool(cores) as p:T=dict(p.imap_unordered(one_cell_job,[(c,s_,q,end) for c,q in PASS for s_ in sizes_for(c,q,end,even,odd)],chunksize=2))
    TABLE.clear();TABLE.update(T);sheets([],1)
    with Pool(cores) as p:return dict(p.imap_unordered(whole,[(r,k,even,odd,end) for k in('both','long','A','B','none') for r in('glue','least')],chunksize=1))
def sums(even,odd,end,pool):
    TABLE.clear();TABLE.update(dict(pool.imap_unordered(one_cell_job,[(c,s_,p,end) for c,p in PASS for s_ in sizes_for(c,p,end,even,odd)],chunksize=4)));R={}
    for rule in('glue','least'):
        for k,r in ROUNDS.items():
            s,L=total(r,even,odd,end=end,rule=rule,each=True);D={}
            for n,v in L:D.setdefault(n,[0,0.,0.])[0]+=1;D[n][1]+=v;D[n][2]+=abs(v)
            R[f'{rule}, {k}']=dict(sum=s,by_odd_walls={str(n):D[n] for n in sorted(D)})
    return R
def together(q,rule):Z={k:q[f'{rule}, {k}']['sum'] for k in ROUNDS};return Z['both']*Z['none']/Z['A']/Z['B']-1,Z['long']/Z['both']
def counted(x):# sizes and shapes forgotten, only the count of odd walls is left, each with a weight x
    P={k:float((x**sheets(r,1).sum(1).astype(float)).sum()) for k,r in ROUNDS.items()};return P['both']*P['none']/P['A']/P['B']-1,P['long']/P['both']
if __name__=='__main__' and ARG12[1:]==['run']:
    from multiprocessing import Pool
    A={}
    with Pool(4) as p:
        for even,odd in((2,1),(2,3)):
            for end in(1,2):t=time.time();A[f'{even},{odd},{end}']=sums(even,odd,end,p);print(even,odd,end,'done %.0fs'%(time.time()-t),flush=True);json.dump(A,open(f'{HERE}/passed_on_runs.json','w'),indent=1)
    print('all done')
if __name__=='__main__' and ARG12[1:]==['rest']:# the first version was too slow for the larger walls. The same numbers must come out for the smaller ones
    A=json.load(open(f'{HERE}/passed_on_runs.json'));t=time.time();N=faster(2,1,1,4);print('smaller walls once more: largest difference %.1e'%max(abs(N[k]['sum']/A['2,1,1'][k]['sum']-1) for k in N),'%.0fs'%(time.time()-t),flush=True)
    for end in(1,2):t=time.time();A[f'2,3,{end}']=faster(2,3,end,4);print(2,3,end,'done %.0fs'%(time.time()-t),flush=True);json.dump(A,open(f'{HERE}/passed_on_runs.json','w'),indent=1)
    print('all done')
if __name__=='__main__' and ARG12[1:]==['score']:
    A=json.load(open(f'{HERE}/passed_on_runs.json'));K={}
    for rule in('least','glue'):
        for s in('2,1','2,3'):e,o=map(int,s.split(','));K[f'{rule}, {s}']=dict(half=together(A[s+',1'],rule),whole=together(A[s+',2'],rule),counted=counted((o+1)/(e+1)),none=A[s+',1'][f'{rule}, none']['sum'],alike=max(abs(A[s+f',{q}'][f'{rule}, A']['sum']/A[s+f',{q}'][f'{rule}, B']['sum']-1) for q in(1,2)))
    a=K['least, 2,1'];b=K['least, 2,3'];h,w,c=a['half'][0],a['whole'][0],a['counted'][0];sound=max(v['alike'] for v in K.values())<1e-6
    V=dict(more_than_counting='yes' if abs(h)>=10*abs(c) else 'no' if .5<=h/c<=2 else 'not decided',more_than_shared_geometry='yes' if abs(h)>=3*abs(w) else 'no' if abs(h)<=1.5*abs(w) else 'not decided',fades_with_larger_walls='yes' if abs(b['half'][0])<=abs(h)/3 else 'no' if abs(b['half'][0])>=abs(h) else 'not decided') if sound else dict(verdict='nothing is said')
    json.dump(dict(verdicts=V,together_beyond_apart={k:dict(half=v['half'][0],whole=v['whole'][0],counted=v['counted'][0]) for k,v in K.items()},one_long_round_over_two_short={k:dict(half=v['half'][1],whole=v['whole'][1],counted=v['counted'][1]) for k,v in K.items()},alike=max(v['alike'] for v in K.values())),open(f'{HERE}/passed_on.json','w'),indent=1);print(open(f'{HERE}/passed_on.json').read())
