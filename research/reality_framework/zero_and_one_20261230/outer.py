"""16 parts: which dealings between order and what is outside leave the charges alone?   python outer.py"""
import itertools,json
import numpy as np
from signed_tables import A8,double
n=8;I=[(i,j) for i in range(n) for j in range(i)];K=28;Bs=np.zeros((K,n,n))
for z,(i,j) in enumerate(I):Bs[z,i,j]=1;Bs[z,j,i]=-1
D=double(A8);J=A8[1].T;blk={'i':slice(0,8),'o':slice(8,16)};X={'i':0,'o':1};names=[a+b for a in('change ','before ','after ') for b in('i','o')]
def eq(a,b,c):                                                  # after(c) of change(a) x before(b)
    M=D[blk[a],blk[b],blk[c]];R=np.zeros((n**3,6*K));R[:,X[a]*K:(X[a]+1)*K]-=np.einsum('zca,cjk->zajk',Bs,M).reshape(K,-1).T;q=2+X[b];R[:,q*K:(q+1)*K]-=np.einsum('zcj,ack->zajk',Bs,M).reshape(K,-1).T;q=4+X[c];R[:,q*K:(q+1)*K]+=np.einsum('zkc,ajc->zajk',Bs,M).reshape(K,-1).T;return R
def sign():
    r=np.array([(b@J-J@b).ravel() for b in Bs]).T;Z=[]
    for s in(0,2,4):z=np.zeros((64,6*K));z[:,s*K:(s+1)*K]=r;Z.append(z)
    return np.vstack(Z)
def null(R):w,v=np.linalg.eigh(R.T@R);return v[:,w<1e-9]
inner=np.r_[0:K,2*K:3*K,4*K:5*K];V={'in x in = in':('i','i','i'),'out x out = in':('o','o','i'),'in x out = out':('i','o','o'),'out x in = out':('o','i','o')}
E={k:eq(*v) for k,v in V.items()};N=sign();out={}
print('what takes part besides "in x in = in" | small transports of the inside: without the sign | with it (10 = color and two charges)')
ex=list(V)[1:]
for r in range(4):
    for c in itertools.combinations(ex,r):
        R=np.vstack([E['in x in = in']]+[E[x] for x in c]);a=[int(np.linalg.matrix_rank(null(Q)[inner],tol=1e-7)) for Q in(R,np.vstack([R,N]))];out[' + '.join(c) or 'nothing']=a;print('   %-52s %3d %3d'%(' + '.join(c) or 'nothing',*a))
jj=A8[1].T;slots=('change','before','after')
def left(c):                                                    # charges that survive: (single, triple) for change, before, after of the inside
    G=null(np.vstack([E['in x in = in']]+[E[x] for x in c]+[N])).T[:,inner];u,s,v=np.linalg.svd(G);G=v[:int((s>1e-7).sum())]
    m=np.array([[sum(x*b for x,b in zip(g[k*K:(k+1)*K],Bs)) for k in range(3)] for g in G]);W=[]
    ad=np.array([[np.concatenate([(p[k]@q[k]-q[k]@p[k]).ravel() for k in range(3)]) for q in m] for p in m]);w,y=np.linalg.eigh(np.einsum('abz,cbz->ac',ad,ad))
    for z in y[:,w<1e-9].T:t_=[sum(a*b[k] for a,b in zip(z,m)) for k in range(3)];W.append([f(-jj@h) for h in t_ for f in(lambda q:q[0,0],lambda q:q[2,2])])
    return np.array(W)
import warnings
Wf=left(());Q=None
print('charges of the inside, as (single, triple) of change | before | after')
for r in range(3):
    for c in itertools.combinations(ex,r):
        W=left(c);
        if len(W)==1:
            w=W[0]/max(abs(W[0]));print('   %-46s one is left: %s'%(' + '.join(c),np.round(w,3)));out['left '+' + '.join(c)]=[float(x) for x in w]
            b=w[2:4],w[4:6];print('        known charges: before %s, after %s;  before = after (that is B-L): %s;  the single of before has none: %s;  the single of after has none: %s'%(np.round(b[0],3),np.round(b[1],3),bool(np.allclose(*b)),bool(abs(w[2])<1e-9),bool(abs(w[4])<1e-9)))
full=np.vstack(list(E.values()));print('all of it, all slots: %d without the sign, %d with it'%(null(full).shape[1],null(np.vstack([full,N])).shape[1]))
print('in x in never leaves: %.0e;  if the 1 of the sixteen is split, share of pairs from outside: %.3f'%(abs(D[:8,:8,8:]).max(),(D[8:,8:,0]**2).sum()/(D[:,:,0]**2).sum()));json.dump(out,open('outer.json','w'),indent=1)
