"""Does matter on the parts of space have weight? For REAL_TIME.md. One number on each place, contact, wall and cell of a space without order. Slow the clock and stretch the rulers a little, in a wave, and see how its lowest notes answer.
python parts_weigh.py run     the frozen test; writes parts_weigh_runs.json
python parts_weigh.py score   once; writes parts_weigh.json"""
import sys,os,json,time
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);ARG=list(sys.argv);sys.argv=['x','n'];import numpy as np,scipy.sparse as sp,steps as s
from scipy.sparse.linalg import eigsh,LinearOperator
from scipy.linalg import lu_factor,lu_solve
from multiprocessing import Pool
pi=np.pi;E_=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)];F_=[(0,1,2),(0,1,3),(0,2,3),(1,2,3)]
def space(n,seed):# places thrown at random, none closer than .75, and the parts between them
    rng=np.random.default_rng(seed);L=n**(1/3);P=np.zeros((0,3))
    while len(P)<n:
        p=rng.random(3)*L
        if not len(P) or (np.linalg.norm((P-p+L/2)%L-L/2,axis=1)>.75).all():P=np.vstack([P,p])
    V,Z=s.closed_box(P,np.full(3,L),3.2);Q=P[V]+Z*L;T=len(V);S=[{},{}];out=[]
    def key(c,idx):
        a=[(int(V[c,i]),*map(int,Z[c,i])) for i in idx];o=sorted(range(len(a)),key=lambda q:a[q]);sg=1
        for x in range(len(o)):
            for y in range(x):sg*=-1 if o[y]>o[x] else 1
        b=a[o[0]][1:];return tuple((a[q][0],a[q][1]-b[0],a[q][2]-b[1],a[q][3]-b[2]) for q in o),sg
    ei,es,fi,fs=np.zeros((T,6),int),np.zeros((T,6)),np.zeros((T,4),int),np.zeros((T,4))
    for c in range(T):
        for a,f in enumerate(E_):k,g=key(c,f);ei[c,a]=S[0].setdefault(k,len(S[0]));es[c,a]=g
        for a,f in enumerate(F_):k,g=key(c,f);fi[c,a]=S[1].setdefault(k,len(S[1]));fs[c,a]=g
    nE,nF=len(S[0]),len(S[1]);r=np.arange(T);D0=sp.csr_matrix((np.r_[-np.ones(nE),np.ones(nE)],(np.r_[np.arange(nE),np.arange(nE)],[k[0][0] for k in S[0]]+[k[1][0] for k in S[0]])),shape=(nE,n));A=np.zeros((T,4,6))
    for a,(i,j,q) in enumerate(F_):
        for f,g in(((j,q),1),((i,q),-1),((i,j),1)):A[:,a,E_.index(f)]=g*es[:,E_.index(f)]*fs[:,a]
    first=np.unique(fi.ravel(),return_index=True)[1];c,a=np.divmod(first,4);D1=sp.csr_matrix((A[c,a].ravel(),(np.repeat(np.arange(nF),6),ei[c].ravel())),shape=(nF,nE));D1.eliminate_zeros();D2=sp.csr_matrix(((fs*np.array([-1,1,-1,1])).ravel(),(np.repeat(r,4),fi.ravel())),shape=(T,nF));assert abs(D1@D0).max()==0 and abs(D2@D1).max()==0
    return dict(n=n,L=L,Q=Q,V=V,ei=ei,es=es,fi=fi,fs=fs,D=[D0,D1,D2],sizes=[n,nE,nF,T])
def weights(o,g,w):# how much a number on each part counts, for rulers g (one 3 by 3 table for each cell) and a weight w for each cell
    Q=o['Q'];T=len(Q);e=Q[:,1:]-Q[:,:1];B=np.einsum('cia,cab,cjb->cij',e,g,e);vol=w*np.sqrt(np.linalg.det(B))/6;H=np.linalg.inv(B);G=np.zeros((T,4,4));G[:,1:,1:]=H;G[:,0,1:]=G[:,1:,0]=-H.sum(1);G[:,0,0]=H.sum((1,2));I=(1+np.eye(4))/20
    put=lambda m,i,N:sp.csc_matrix((m.ravel(),(np.repeat(i,i.shape[1],1).ravel(),np.tile(i,(1,i.shape[1])).ravel())),shape=(N,N));m1=np.zeros((T,6,6));m2=np.zeros((T,4,4));cyc=lambda f:[(f[0],f[1],f[2]),(f[1],f[2],f[0]),(f[2],f[0],f[1])]
    for a,(i,j) in enumerate(E_):
        for b,(k,q) in enumerate(E_):m1[:,a,b]=vol*o['es'][:,a]*o['es'][:,b]*(I[i,k]*G[:,j,q]-I[i,q]*G[:,j,k]-I[j,k]*G[:,i,q]+I[j,q]*G[:,i,k])
    for a,f in enumerate(F_):
        for b,h in enumerate(F_):m2[:,a,b]=4*vol*o['fs'][:,a]*o['fs'][:,b]*sum(I[i,k]*(G[:,j,m]*G[:,q,p]-G[:,j,p]*G[:,q,m]) for i,j,q in cyc(f) for k,m,p in cyc(h))
    N=o['sizes'];return [put(vol[:,None,None]*I,o['V'],N[0]),put(m1,o['ei'],N[1]),put(m2,o['fi'],N[2]),sp.diags(w*w/vol).tocsc()]
NAMES=('places','contacts','walls');MANY=(6,12,6)
def notes(o,p):# the lowest notes that go from the p-parts to the next, in flat space
    one=np.ones(len(o['Q']));M=o.setdefault('M',weights(o,np.tile(np.eye(3),(len(one),1,1)),one));K=(o['D'][p].T@M[p+1]@o['D'][p]).tocsc();k2=(2*pi/o['L'])**2;f=lu_factor((K-1.05*k2*M[p]).toarray(),overwrite_a=True);m=K.shape[0];w,U=eigsh(K,MANY[p]+6,M[p],sigma=1.05*k2,which='LM',OPinv=LinearOperator((m,m),matvec=lambda b:lu_solve(f,b)));i=[q for q in np.argsort(w) if w[q]>.3*k2][:MANY[p]];return w[i]/k2,U[:,i]
def answer(o,p,U,w,kind,d=1e-4):# how the lowest notes answer to a wave in the clock, in the rulers, or in both as Einstein's law has it for a mass. The wave runs along the diagonal and turns notes by a right angle
    c=o['Q'].mean(1);x=(c[:,0]+c[:,1])*2*pi/o['L'];y=np.cos(x);k2=(2*pi/o['L'])**2;R=[]
    for q in(d,-d):
        N=1+q*y if kind in('clock','both') else np.ones(len(y))
        if kind=='marks':# only the places are moved: nothing is changed in truth
            u=np.array([1.,1.,0])/2**.5;g=np.eye(3)[None]*1.+2*q*y[:,None,None]*np.outer(u,u)
        else:g=np.eye(3)[None]*(1-2*q*y*(kind in('rulers','both')))[:,None,None]
        A=weights(o,g,N);B=weights(o,g,1/N);K=o['D'][p].T@A[p+1]@o['D'][p];R.append(U.T@(K@U)-np.mean(w)*k2*(U.T@(B[p]@U)))
    m=(R[0]-R[1])/(2*d)/k2;return np.linalg.eigvalsh((m+m.T)/2)/2# change of each note over the note, for a wave of height one
def smooth(p,kind):# the same in a space without cells, exact
    ks=[np.array(v,float) for v in((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1))];B=[]
    for k in ks:
        e=[np.array([1.])] if p==0 else [k] if p==2 else [v for v in np.eye(3) if abs(v@k)<.5];B+=[(k,v) for v in e]
    m=np.zeros((len(B),)*2);u=np.array([1.,1.,0])/2**.5
    for a,(k,v) in enumerate(B):
        for b,(r,w) in enumerate(B):
            q=k-r
            if min(np.abs(q-[1,1,0]).max(),np.abs(q+[1,1,0]).max())>1e-9:continue# only turns by a right angle fit this wave
            curl=(k@r) if p==0 else np.cross(k,v)@np.cross(r,w) if p==1 else (k@v)*(r@w);dot=v@w# rulers longer by (1+h): a number on p-parts counts (1+(3/2-p)h), and here h is minus twice the clock
            clock=curl+dot;rulers=(2*p-1)*curl-(2*p-3)*dot;m[a,b]={'clock':clock,'rulers':rulers,'both':clock+rulers,'marks':0.}[kind]/2
    return np.linalg.eigvalsh(m)/2
KINDS=('clock','rulers','both','marks')
def world(j):
    n,seed=j;t=time.time();o=space(n,seed);out=dict(places=n,seed=seed,parts=o['sizes'],notes={},answers={},exact={})
    for p in range(3):
        w,U=notes(o,p);out['notes'][NAMES[p]]=[float(x)**.5 for x in w]
        for k in KINDS:out['answers'][f'{NAMES[p]}, {k}']=[float(x) for x in answer(o,p,U,w,k)];out['exact'][f'{NAMES[p]}, {k}']=[float(x) for x in smooth(p,k)]
    out['seconds']=time.time()-t;return out
off=lambda q,p,k:float(np.abs(np.array(q['answers'][f'{p}, {k}'])-np.array(q['exact'][f'{p}, {k}'])).max()/max(q['exact'][f'{p}, both']))# worst miss, over the full answer to a mass
if __name__=='__main__' and ARG[1]=='pilot':
    with Pool(4) as p:
        for q in p.imap(world,[(400,1),(125,2),(250,3),(250,4),(125,5)]):print(q['places'],q['parts'],f"{q['seconds']:.0f}s",{n:[round(min(v),3),round(max(v),3)] for n,v in q['notes'].items()},*[f"\n    {p}: "+', '.join(f"{k} {off(q,p,k):.3f}" for k in KINDS) for p in NAMES],flush=True)
JOBS=[(500,s) for s in range(621,625)]+[(250,s) for s in range(611,615)]+[(125,s) for s in range(601,605)]
if __name__=='__main__' and ARG[1]=='run':
    with Pool(4) as p:A=p.map(world,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/parts_weigh_runs.json','w'),indent=1);print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':
    A=json.load(open(f'{HERE}/parts_weigh_runs.json'));T={f'{p}, {k}':{str(n):dict(mean=float(np.mean([off(q,p,k) for q in A if q['places']==n])),worst=max(off(q,p,k) for q in A if q['places']==n)) for n in(125,250,500)} for p in NAMES for k in KINDS};real=[v for a,v in T.items() if 'marks' not in a];marks=[v for a,v in T.items() if 'marks' in a]
    good=all(v['500']['worst']<.15 and v['500']['mean']<v['125']['mean']/1.8 for v in real) and all(v['500']['worst']<.10 for v in marks);bad=any(v['500']['mean']>.30 for v in real);json.dump(dict(verdict='it weighs as light does' if good else 'it does not weigh as light does' if bad else 'not decided',miss=T,answer_to_a_mass={p:[float(np.mean([np.mean(np.sort(np.abs(q['answers'][f'{p}, both']))[-m:]) for q in A if q['places']==500])),max(A[0]['exact'][f'{p}, both'])] for p,m in(('places',4),('contacts',8),('walls',4))}),open(f'{HERE}/parts_weigh.json','w'),indent=1);print(open(f'{HERE}/parts_weigh.json').read())
