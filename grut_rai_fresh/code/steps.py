"""The law of the steps, for LAW_OF_STEPS.md. Spacetime is cut without order into four-cells. Each four-cell is one step, and each step has ten contacts.
The strength of a step is the size of each contact times the angle by which it turns, added over its contacts. Push on spacetime and compare its answer with Einstein's law.
python steps.py run      the frozen test, about ten minutes on four cores; writes steps_runs.json
python steps.py score    once; writes steps.json
python steps.py one      the exact check on single steps, seconds"""
import numpy as np,itertools,time,sys,os,json
from scipy.spatial import Delaunay
from scipy import sparse as sp
from scipy.sparse.linalg import splu
from itertools import combinations
from math import factorial
def closed_box(X,box,r=None):# cells between places in a box whose sides are joined, any number of dimensions
    n,d=X.shape;box=np.asarray(box,float);dens=n/box.prod();r=r or (3.2 if d==3 else 2.3)*dens**(-1/d);w=[int(np.ceil(r/b)) for b in box];P=[];I=[];Z=[]
    for s in itertools.product(*[range(-k,k+1) for k in w]):
        s=np.array(s);Y=X+s*box;k=np.all((Y>-r)&(Y<box+r),1);P.append(Y[k]);I.append(np.nonzero(k)[0]);Z.append(np.repeat(s[None],k.sum(),0))
    P=np.vstack(P);I=np.concatenate(I);Z=np.vstack(Z);T=Delaunay(P).simplices;T=T[np.any(np.all((P[T]>=0)&(P[T]<box),2),1)];key=I[T]*11**d+((Z[T]+5)*11**np.arange(d)).sum(2);T=np.take_along_axis(T,np.argsort(key,1),1);z=Z[T]-Z[T[:,:1]];C=np.unique(np.concatenate([I[T][:,:,None],z],2).reshape(len(T),-1),axis=0).reshape(-1,d+1,d+1);return C[:,:,0],C[:,:,1:]
def law(X,V,Z,box):
    n,d=X.shape;N=len(V);box=np.asarray(box,float);Q=X[V]+Z*box;pairs=list(combinations(range(d+1),2));J=[];
    for a,b in pairs:
        i,j=V[:,a],V[:,b];w=Z[:,b]-Z[:,a];f=(i>j)|((i==j)&((w*11.**np.arange(d)).sum(1)<0));J.append(np.where(f[:,None],np.column_stack([j,i,-w]),np.column_stack([i,j,w])))
    E,I=np.unique(np.concatenate(J),axis=0,return_inverse=True);I=I.reshape(len(pairs),N).T;m=len(E);v=X[E[:,1]]+E[:,2:]*box-X[E[:,0]];L=np.linalg.norm(v,axis=1)
    e=np.stack([Q[:,b]-Q[:,a] for a,b in pairs],1);sym=[(a,b) for a in range(d) for b in range(a,d)];A=np.stack([e[:,:,a]*e[:,:,b]*(1 if a==b else 2) for a,b in sym],2);B=np.linalg.inv(A);h=np.zeros((N,d,d,len(sym)))
    for k,(a,b) in enumerate(sym):h[:,a,b]=h[:,b,a]=B[:,k]
    vol=abs(np.linalg.det(Q[:,1:]-Q[:,:1]))/factorial(d);M=vol[:,None,None]/4*np.einsum('cabk,cabl->ckl',h,h);g=np.transpose(np.linalg.inv(np.concatenate([Q,np.ones((N,d+1,1))],2))[:,:d],(0,2,1));dG=-np.einsum('cia,cabk,cjb->cijk',g,h,g,optimize=True);G=np.einsum('cia,cja->cij',g,g);H=np.zeros((N,len(pairs),len(pairs)));turn={}
    for i,j in pairs:# the turn between the two sides that miss corner i and corner j, at the contact made of the other corners
        s=np.sqrt(G[:,i,i]*G[:,j,j]);c=G[:,i,j]/s;dc=dG[:,i,j]/s[:,None]-.5*c[:,None]*(dG[:,i,i]/G[:,i,i,None]+dG[:,j,j]/G[:,j,j,None]);dt=dc/np.sqrt(1-c*c)[:,None];o=[x for x in range(d+1) if x not in(i,j)]
        if d==3:l=e[:,pairs.index(tuple(o))];size=np.linalg.norm(l,axis=1);ds=np.einsum('ca,cabk,cb->ck',l,h,l)/(2*size)[:,None]
        else:
            u=np.stack([Q[:,o[1]]-Q[:,o[0]],Q[:,o[2]]-Q[:,o[0]]],1);q=np.einsum('cia,cja->cij',u,u);qi=np.linalg.inv(q);size=np.sqrt(np.linalg.det(q))/2;ds=size[:,None]/2*np.einsum('cij,cia,cabk,cjb->ck',qi,u,h,u,optimize=True)
        H+=ds[:,:,None]*dt[:,None,:]
        turn[i,j]=(size,np.arccos(-c),o)
    Hc=(H+np.transpose(H,(0,2,1)))/2;put=lambda K:sp.csc_matrix((K.ravel(),(np.repeat(I,len(pairs),1).ravel(),np.tile(I,(1,len(pairs))).ravel())),shape=(m,m));H=put(H);M=put(M);r=np.arange(m);D=sp.csc_matrix((np.concatenate([2*v.T.ravel(),-2*v.T.ravel()]),(np.tile(r,2*d),np.concatenate([d*E[:,1]+a for a in range(d)]+[d*E[:,0]+a for a in range(d)]))),shape=(m,d*n));P=sp.csc_matrix((np.tile(L**2/2,2),(np.tile(r,2),np.concatenate([E[:,0],E[:,1]]))),shape=(m,n));return dict(E=E,v=v,L=L,H=(H+H.T)/2,lop=abs(H-H.T).max()/abs(H).max(),M=M,D=D,P=P,vol=vol.sum(),turn=turn,Q=Q,V=vol,h=h,I=I,Hc=Hc,X=X,VZ=(V,Z))

def push(o,axis,k):# what a push T cos(kx), T sin(kx) does on each link, exactly: one column for each of the six transverse parts of T and each phase
    Q,V,h,I=o['Q'],o['V'],o['h'],o['I'];d=Q.shape[2];x=k*Q[:,:,axis];c=x.mean(1);y=x-c[:,None];p=[(y**m).sum(1) for m in range(15)];hm=[np.ones(len(c))]
    for m in range(1,15):hm.append(sum(p[i]*hm[m-i] for i in range(1,m+1))/m)
    o['f']=f=sum((1j)**m*factorial(d)/factorial(m+d)*hm[m] for m in range(15))*np.exp(1j*c);tr=[a for a in range(d) if a!=axis];parts=[(a,b) for i,a in enumerate(tr) for b in tr[i:]];J=[]
    for a,b in parts:
        for g in(f.real,f.imag):j=np.zeros(len(o['L']));np.add.at(j,I,(V*g)[:,None]*h[:,a,b]);J.append(j)
    return np.array(J).T,parts
def solve(H,D,J):# how spacetime answers a push: one factoring for all pushes
    m=H.shape[0];n=D.shape[1];s=1/np.sqrt(np.asarray(abs(H).max(0).todense()).ravel());S=sp.diags(s);B=S@D;B=B@sp.diags(1/np.sqrt(np.asarray(B.multiply(B).sum(0)).ravel()));A=sp.bmat([[S@H@S,B],[B.T,-1e-9*sp.eye(n)]],format='csc');f=splu(A);x=f.solve(np.vstack([s[:,None]*J,np.zeros((n,J.shape[1]))]))[:m]*s[:,None];return x,abs(H@x-J).max()/abs(J).max()
def einstein(parts):
    E=np.zeros((len(parts),)*2)
    for i,(a,b) in enumerate(parts):
        for j,(c,e) in enumerate(parts):E[i,j]=.5*((a==c)*(b==e)+(a==e)*(b==c))-.5*(a==b)*(c==e)
    return E
def by_size(o):# the same steps when two sides of a contact agree only on its size: one unknown for each contact, none for the links
    Q,h=o['Q'],o['h'];VV,Z=o['VZ'];N=len(Q);tri=list(combinations(range(5),3));K=np.stack([np.concatenate([VV[:,t],(Z[:,t]-Z[:,t[:1]]).reshape(N,-1)],1) for t in map(list,tri)],1).reshape(10*N,-1).astype(int);v=K[:,:3];z=K[:,3:].reshape(-1,3,4);best=None
    for p in map(list,itertools.permutations(range(3))):# corners in one order, so that both sides name the contact alike
        c=np.concatenate([v[:,p],(z[:,p]-z[:,p[:1]]).reshape(len(v),-1)],1)
        if best is None:best=c;continue
        d=c-best;f=(d!=0).argmax(1);best=np.where((d[np.arange(len(d)),f]<0)[:,None],c,best)
    T,I=np.unique(best,axis=0,return_inverse=True);I=I.reshape(N,10);G=np.zeros((N,10,10));m=len(T)
    for r,t in enumerate(map(list,tri)):u=Q[:,t[1:]]-Q[:,t[:1]];q=np.einsum('cia,cja->cij',u,u);G[:,r]=(np.sqrt(np.linalg.det(q))/4)[:,None]*np.einsum('cij,cia,cabk,cjb->ck',np.linalg.inv(q),u,h,u,optimize=True)
    inv=np.linalg.inv(G);H=np.einsum('cba,cbd,cde->cae',inv,o['Hc'],inv,optimize=True);H=sp.csc_matrix((H.ravel(),(np.repeat(I,10,1).ravel(),np.tile(I,(1,10)).ravel())),shape=(m,m));De=o['D'].tocsr();W=sp.csr_matrix((G.ravel(),(np.repeat(np.arange(10*N),10),np.repeat(o['I'],10,0).ravel())),shape=(10*N,De.shape[0]))@De;first=np.unique(I.ravel(),return_index=True)[1];D=W[first];two=abs(W-D[I.ravel()]).max();return dict(H=(H+H.T)/2,D=D.tocsc(),I=I,inv=inv,agree=two,contacts=m)
def push_size(o,b,axis,k):
    J=[];p=push(o,axis,k)[1];f=o['f']
    for a,c in p:
        for g in(f.real,f.imag):j=np.zeros(b['contacts']);np.add.at(j,b['I'],np.einsum('cba,cb->ca',b['inv'],(o['V']*g)[:,None]*o['h'][:,a,c]));J.append(j)
    return np.array(J).T
WAVES=[np.array(u,float) for u in([2**-.5,0,0,-2**-.5,0,0],[6**-.5,0,0,6**-.5,0,-2*6**-.5],[0,2**.5,0,0,0,0],[0,0,2**.5,0,0,0],[0,0,0,0,2**.5,0])];REST=[np.eye(6)[i] for i in(0,3,5)]
def world(j):# one spacetime without order, and its answer to pushes of three lengths
    arm,a,l,seed=j;t=time.time();rng=np.random.default_rng(seed);box=np.array([a,a,a,l],float);vol=box.prod();X=rng.random((int(round(vol)),4))*box;V,Z=closed_box(X,box);o=law(X,V,Z,box);ks=[2*np.pi*m/l for m in(1,2,3)];parts=push(o,3,1.)[1];E=einstein(parts);full=abs(o['vol']/vol-1);still=abs(o['H']@o['D']).max()/abs(o['H']).max()
    if arm=='size only':b=by_size(o);H,D,J=b['H'],b['D'],[push_size(o,b,3,k) for k in ks];still=abs(H@D).max()/abs(H).max()
    else:H,D,J=o['H'],o['D'],[push(o,3,k)[0] for k in ks]
    if arm=='uneven steps':# the control: the same steps, but some count for more than others
        w=rng.uniform(.5,1.5,len(V));h=o['Hc']*w[:,None,None];I=o['I'];n=len(o['L']);H=sp.csc_matrix((h.ravel(),(np.repeat(I,10,1).ravel(),np.tile(I,(1,10)).ravel())),shape=(n,n));D=D[:,:1]*0+1e-12*sp.eye(n,1,format='csc')
    x,miss=solve(H,D,np.hstack(J));R=[]
    for i,k in enumerate(ks):r=J[i].T@x[:,12*i:12*i+12]*k*k/(2*vol);R.append((r[0::2,0::2]+r[1::2,1::2])/2)
    out={n:[[float(u@r@u/(u@E@u)) for r in R] for u in us] for n,us in(('waves',WAVES),('at rest',REST))};return dict(arm=arm,box=[a,l],seed=seed,places=len(X),steps=len(V),unknowns=int(H.shape[0]),full=float(full),still=float(still),miss=float(miss),seconds=time.time()-t,**out)
JOBS=[('links',4,14,s) for s in range(301,307)]+[('size only',3,9,s) for s in range(311,315)]+[('size only',3,12,s) for s in range(321,323)]+[('uneven steps',3,12,s) for s in range(331,335)]
LONG=np.array([1.5,-.6,.1])# what a curve 1, k^2, k^4 through the three lengths says for a push that is very long
def score():
    R=json.load(open(f'{HERE}/steps_runs.json'));T={}
    for r in R:
        for n in('waves','at rest'):T.setdefault(r['arm'],{}).setdefault(n,[]).append(float((np.array(r[n])@LONG).mean()))
    ok=all(r['full']<1e-6 and r['miss']<1e-6 for r in R) and all(r['still']<1e-6 for r in R if r['arm']!='uneven steps');off=[abs(v-1) for n in T['uneven steps'].values() for v in n];can=float(np.mean(off))>.1;V={}
    for arm in('links','size only'):
        d=[abs(v-1) for n in T[arm].values() for v in n];V[arm]='nothing is said: a check failed' if not ok else 'nothing is said: the test cannot say no' if not can else "Einstein's law" if max(d)<=.03 else "not Einstein's law" if np.mean(d)>.1 else 'not decided'
    json.dump(dict(verdict=V,checks=bool(ok),control_misses_by=float(np.mean(off)),very_long={a:{n:[round(x,4) for x in v] for n,v in t.items()} for a,t in T.items()}),open(f'{HERE}/steps.json','w'),indent=1);print(open(f'{HERE}/steps.json').read())
def one():# a single step: which weights on its ten contacts let a small change of its shape cost nothing?
    rng=np.random.default_rng(1);worst=0;second=9
    for _ in range(200):
        Q=rng.random((5,4))*2;pairs=list(combinations(range(5),2));l0=np.array([np.linalg.norm(Q[a]-Q[b]) for a,b in pairs])
        def turn(l):# angles and sizes from lengths alone
            D=np.zeros((5,5))
            for x,(a,b) in zip(l,pairs):D[a,b]=D[b,a]=x*x
            G=(D[0,1:,None]+D[0,None,1:]-D[1:,1:])/2;q=np.linalg.cholesky(G);P=np.vstack([np.zeros(4),q]);g=np.linalg.inv(np.hstack([P,np.ones((5,1))]))[:4].T;N=g@g.T;th=[];A=[]
            for i,j in pairs:o=[c for c in range(5) if c not in(i,j)];u=P[o[1:]]-P[o[0]];A.append(np.sqrt(np.linalg.det(u@u.T))/2);th.append(np.arccos(-N[i,j]/np.sqrt(N[i,i]*N[j,j])))
            return np.array(th),np.array(A)
        if abs(np.linalg.det(Q[1:]-Q[0]))<.3:continue
        th,A=turn(l0);J=np.array([(turn(l0+1e-6*e)[0]-turn(l0-1e-6*e)[0])/2e-6 for e in np.eye(10)]);u,s,v=np.linalg.svd(J);worst=max(worst,1-abs(v[-1]@A)/np.linalg.norm(A));second=min(second,s[-2]/s[0])
        if s[-1]/s[0]>1e-7:print('no weights',s[-1]/s[0])
    print('the only weights that work are the sizes: they differ by at most',f'{worst:.0e}','| the next best is off by at least',f'{second:.1e}')
HERE=os.path.dirname(os.path.abspath(__file__))
if __name__=='__main__':
    if sys.argv[1]=='one':one()
    if sys.argv[1]=='try':r=world((sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5])));print(r['arm'],{n:np.round(np.array(r[n])@LONG,3) for n in('waves','at rest')},{k:r[k] for k in('places','steps','unknowns','full','still','miss','seconds')},'by length',np.round(np.mean(r['waves'],0),3),np.round(np.mean(r['at rest'],0),3))
    if sys.argv[1]=='run':
        from multiprocessing import Pool
        R=[]
        with Pool(4) as p:
            for r in p.imap_unordered(world,sorted(JOBS,key=lambda j:-j[1]**3*j[2]*(5 if j[0]=='size only' else 1)),chunksize=1):R.append(r);json.dump(R,open(f'{HERE}/steps_runs.json','w'));print(r['arm'],r['box'],r['seed'],round(r['seconds']),'s',flush=True)
        print('done')
    if sys.argv[1]=='score':score()
