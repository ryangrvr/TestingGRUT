"""The law of the steps in real time, for REAL_TIME.md. Places thrown at random into real spacetime, cut into cells. A push goes through it, slower or faster than light, and the answer is compared with Einstein's law.
python real_time.py run     the frozen test; writes real_time_runs.json
python real_time.py score   once; writes real_time.json"""
import sys,os,json,time
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);ARG=list(sys.argv);sys.argv=['x'];import steps as s,numpy as np
from itertools import combinations
PAIRS=list(combinations(range(5),2))
def cells(n,seed,eta):# one spacetime and, for each cell, how size times turn changes with the ten lengths. No square root is needed: size times turn is a ratio of whole powers, also where a contact is nearly a light ray
    rng=np.random.default_rng(seed);a=n**.25;box=np.full(4,a);X=rng.random((n,4))*box;V,Z=s.closed_box(X,box);Q=X[V]+Z*box;N=len(V);e=np.stack([Q[:,b]-Q[:,c] for c,b in PAIRS],1);sym=[(c,b) for c in range(4) for b in range(c,4)]
    B=np.linalg.inv(np.stack([e[:,:,c]*e[:,:,b]*(1 if c==b else 2) for c,b in sym],2));h=np.zeros((N,4,4,10))
    for k,(c,b) in enumerate(sym):h[:,c,b]=h[:,b,c]=B[:,k]
    vol=abs(np.linalg.det(Q[:,1:]-Q[:,:1]))/24;g=np.transpose(np.linalg.inv(np.concatenate([Q,np.ones((N,5,1))],2))[:,:4],(0,2,1));w=g*eta;G=np.einsum('cia,cja->cij',w,g);dG=-np.einsum('cia,cabk,cjb->cijk',w,h,w,optimize=True);H=np.zeros((N,10,10));near=[]
    for i,j in PAIRS:
        o=[x for x in range(5) if x not in(i,j)];u=np.stack([Q[:,o[1]]-Q[:,o[0]],Q[:,o[2]]-Q[:,o[0]]],1);q=np.einsum('cia,cja->cij',u*eta,u);ds=np.einsum('cij,cia,cabk,cjb->ck',np.linalg.inv(q),u,h,u,optimize=True)
        dt=dG[:,i,j]-.5*G[:,i,j,None]*(dG[:,i,i]/G[:,i,i,None]+dG[:,j,j]/G[:,j,j,None]);H+=6*vol[:,None,None]*ds[:,:,None]*dt[:,None,:];near.append(np.linalg.det(q)/np.einsum('cia,cia->ci',u,u).prod(1))
    lop=abs(H-H.transpose(0,2,1)).max((1,2))/abs(H).max((1,2));H=(H+H.transpose(0,2,1))/2
    J=[]
    for c,b in PAIRS:
        i,j=V[:,c],V[:,b];z=Z[:,b]-Z[:,c];f=(i>j)|((i==j)&((z*11.**np.arange(4)).sum(1)<0));J.append(np.where(f[:,None],np.column_stack([j,i,-z]),np.column_stack([i,j,z])))
    E,I=np.unique(np.concatenate(J),axis=0,return_inverse=True);I=I.reshape(10,N).T;v=X[E[:,1]]+E[:,2:]*box-X[E[:,0]];cm=np.stack([(Q[:,b]+Q[:,c])/2 for c,b in PAIRS],1)
    return dict(n=n,eta=eta,X=X,Q=Q,V=vol,h=h,H=H,E=E,I=I,v=v,cm=cm-X[0],full=abs(vol.sum()/n-1),lop=float(lop.max()),near=np.array(near),m=len(E),VZ=(V,Z))
def only_size(o):# the same steps when the two sides of a contact agree only on its size. What is unknown is the change of size times size, which stays finite on a light ray
    Q,V,Z,eta=o['Q'],o['VZ'][0],o['VZ'][1],o['eta'];N=len(Q);tri=list(combinations(range(5),3));K=np.stack([np.concatenate([V[:,t],(Z[:,t]-Z[:,t[:1]]).reshape(N,-1)],1) for t in map(list,tri)],1).reshape(10*N,-1).astype(int);v=K[:,:3];z=K[:,3:].reshape(-1,3,4);best=None
    for p in map(list,s.itertools.permutations(range(3))):
        c=np.concatenate([v[:,p],(z[:,p]-z[:,p[:1]]).reshape(len(v),-1)],1)
        if best is None:best=c;continue
        d=c-best;f=(d!=0).argmax(1);best=np.where((d[np.arange(len(d)),f]<0)[:,None],c,best)
    T,I=np.unique(best,axis=0,return_inverse=True);I=I.reshape(N,10);G=np.zeros((N,10,10));cm=np.zeros((N,10,4))
    for r,t in enumerate(map(list,tri)):
        u=Q[:,t[1:]]-Q[:,t[:1]];q=np.einsum('cia,cja->cij',u*eta,u);adj=np.stack([np.stack([q[:,1,1],-q[:,0,1]],1),np.stack([-q[:,1,0],q[:,0,0]],1)],1);G[:,r]=np.einsum('cij,cia,cabk,cjb->ck',adj,u,o['h'],u,optimize=True);cm[:,r]=Q[:,t].mean(1)-o['X'][0]
    inv=np.linalg.inv(G);H=np.einsum('cba,cbd,cde->cae',inv,o['H'],inv,optimize=True);return dict(o,H=(H+H.transpose(0,2,1))/2,I=I,m=len(T),cm=cm,G=G,inv=inv,links=o)
def dd(y):# exact mean of exp over a cell, from its five corner values
    c=y.mean(1);z=y-c[:,None];p=[(z**m).sum(1) for m in range(13)];hm=[np.ones(len(c),complex)]
    for m in range(1,13):hm.append(sum(p[i]*hm[m-i] for i in range(1,m+1))/m)
    f=[1.]
    for m in range(1,13):f.append(f[-1]*(m+4))
    return np.exp(c)*sum(hm[m]/f[m] for m in range(13))
def at(o,q,T,w=None):# equations, freedom of places, and pushes, for a wave exp(iqx)
    L=o.get('links',o);n,I,m=o['n'],o['I'],o['m'];ph=np.exp(1j*(o['cm']@q));H=o['H'] if w is None else o['H']*w[:,None,None];K=H*ph.conj()[:,:,None]*ph[:,None,:];M=np.zeros((m,m),complex);np.add.at(M,(np.repeat(I,10,1).ravel(),np.tile(I,(1,10)).ravel()),K.ravel())
    r=np.arange(L['m']);D=np.zeros((L['m'],4*n),complex);a=(o['v']@q)/2;W=2*o['v']*o['eta']
    for i in range(4):np.add.at(D,(r,4*o['E'][:,0]+i),-W[:,i]*np.exp(-1j*a));np.add.at(D,(r,4*o['E'][:,1]+i),W[:,i]*np.exp(1j*a))
    # the push is on the unit that l^2 is changed by: J = sum over cells of volume times T times the mean of the wave
    x=(o['Q']-o['X'][0])@q;f=o['V']*dd(1j*x);J=np.zeros((L['m'],len(T)),complex)
    np.add.at(J,L['I'],np.einsum('pab,cabk->ckp',T,o['h'],optimize=True)*(f[:,None]*np.exp(-1j*(L['cm']@q)))[:,:,None]);
    if L is not o:# from lengths to sizes, cell by cell
        pl=np.exp(1j*(L['cm']@q));h=np.einsum('cba,cbk->cak',o['inv'],np.einsum('pab,cabk->ckp',T,o['h'],optimize=True));J=np.zeros((m,len(T)),complex);np.add.at(J,I,h*(f[:,None]*ph.conj())[:,:,None])
        W2=np.zeros((m,4*n),complex);seen=np.unique(I.ravel(),return_index=True)[1];c,b=np.divmod(seen,10);W2[I[c,b]]=np.einsum('sk,sk,skd->sd',o['G'][c,b],pl[c]*ph[c,b].conj()[:,None],D[L['I'][c]]);D=W2
    return M,D,J
def answer(o,q,T,w=None):
    M,D,J=at(o,q,T,w);sc=np.max(abs(M),0)**-.5;A=sc[:,None]*M*sc;B=sc[:,None]*J
    if w is None:
        still=abs(M@D).max()/abs(M).max();C=D/sc[:,None];U=np.linalg.qr(C)[0];k=U.shape[1];K=np.block([[A,U],[U.conj().T,np.zeros((k,k))]]);x=np.linalg.solve(K,np.vstack([B,np.zeros((k,len(T)))]))[:len(A)];free=abs(U.conj().T@B).max()/abs(B).max()
    else:x=np.linalg.solve(A,B);still=free=0.
    return B.conj().T@x,dict(still=float(still),free=float(free),miss=float(abs(A@x-B).max()/abs(B).max()))
def shapes(q,eta):# pushes that keep what flows: all T with T q = 0, for a wave q. Six of them
    P=np.linalg.svd(q[None])[2][1:].conj();L=[np.outer(P[a],P[b])+np.outer(P[b],P[a]) for a in range(3) for b in range(a,3)];return np.array([t/np.linalg.norm(t) for t in L])
def einstein(T,q,eta):# what Einstein's law answers
    t=np.einsum('paa,a->p',T,eta);return (np.einsum('pab,rab,a,b->pr',T.conj(),T,eta,eta)-.5*np.outer(t.conj(),t))/(q@(q*eta))
def look(o,q,w=None):
    T=shapes(q,o['eta']);r,c=answer(o,q,T,w);E=einstein(T,q,o['eta'])*o['V'].sum()*FACTOR;return float(np.linalg.norm(r-E,2)/np.linalg.norm(E,2)),c
FACTOR=4.
EUC,REAL=np.ones(4),np.array([1.,1.,1.,-1.])
if __name__=='__main__' and ARG[1]=='pilot':
    for eta in(EUC,REAL):
        for n,seed in((16,1),(16,2),(24,3),(40,4)):
            t=time.time();o=cells(n,seed,eta);u=np.array([.6,.5,-.62]);u/=np.linalg.norm(u);print('real time' if eta[3]<0 else 'four alike',n,seed,'full',f"{o['full']:.0e}",'lop',f"{o['lop']:.0e}",'links',len(o['E']),'cells',len(o['V']),'nearest to a light ray',f"{abs(o['near']).min():.0e}")
            for speed in(0,.6,1.5):
                R=[]
                for k in(.2,.1,.05):q=k*np.append(u,speed)/np.hypot(1,speed);e,c=look(o,q);R.append(e)
                print('   push at',speed,'of light: off by',[f'{x:.1e}' for x in R],{a:f'{b:.0e}' for a,b in c.items()},f'{time.time()-t:.1f}s',flush=True)
SPEEDS,WAVES_=(0,.6,.95,1.05,1.5,20),(.05,.025,.0125)
JOBS=[('links',100,s_) for s_ in range(511,515)]+[('size only',30,s_) for s_ in range(531,535)]+[('links',32,s_) for s_ in range(501,509)]+[('size only',16,s_) for s_ in range(521,529)]+[('uneven steps',32,s_) for s_ in range(541,545)]
def light(o,u,k):# how fast a free ripple runs: where the answer to a push of pure shape has no end
    e=np.linalg.svd(u[None])[2][1:];T=np.zeros((2,4,4));T[0,:3,:3]=(np.outer(e[0],e[0])-np.outer(e[1],e[1]))/2**.5;T[1,:3,:3]=(np.outer(e[0],e[1])+np.outer(e[1],e[0]))/2**.5;S=[];Y=[]
    for v in(.9,.97,1.03,1.1):q=k*np.append(u,v);r,_=answer(o,q,T);S.append(1-v*v);Y.append(np.linalg.inv(r*k*k/(FACTOR*o['V'].sum())))
    c=np.linalg.solve(np.vander(np.array(S),4,increasing=True).astype(complex),np.array(Y).reshape(4,-1)).reshape(4,2,2);s0=np.linalg.eigvals(-np.linalg.solve(c[1],c[0]));return [float(abs(np.sqrt(1-x+0j)-1)) for x in s0]
def world(j):
    arm,n,seed=j;t=time.time();o=cells(n,seed,REAL);near=o['near'];rng=np.random.default_rng(seed+10**6);w=rng.uniform(.5,1.5,len(o['V'])) if arm=='uneven steps' else None;o=only_size(o) if arm=='size only' else o;u=rng.normal(size=3);u/=np.linalg.norm(u);R={};C=[]
    for v in SPEEDS:
        R[str(v)]=[]
        for k in WAVES_:e,c=look(o,k*np.append(u,v)/np.hypot(1,v),w);R[str(v)].append(e);C.append(c)
    return dict(arm=arm,places=n,seed=seed,cells=len(o['V']),unknown=int(o['m']),full=float(o['full']),checks={a:max(c[a] for c in C) for a in C[0]},off=R,light=None if w is not None else light(o,u,.025),in_space=float((near>0).mean()),nearest_to_a_light_ray=float(abs(near).min()),seconds=time.time()-t)
if __name__=='__main__' and ARG[1]=='run':
    from multiprocessing import Pool
    with Pool(4) as p:A=p.map(world,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/real_time_runs.json','w'),indent=1);print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':
    A=json.load(open(f'{HERE}/real_time_runs.json'));ctl=float(np.median([r['off'][str(v)][2] for r in A if r['arm']=='uneven steps' for v in SPEEDS]));O=dict(control_off_by_median=ctl)
    for arm in('links','size only'):
        a=[r for r in A if r['arm']==arm];g=[r for r in a if r['full']<1e-9 and r['checks']['still']<1e-6 and r['checks']['miss']<1e-2];E=np.array([[r['off'][str(v)] for v in SPEEDS] for r in g]);med=np.median(E,(0,1));last=E[:,:,2].ravel();li=np.array([r['light'] for r in g]).ravel();typical=np.median(E,0);say=len(a)-len(g)<=2 and ctl>.5
        O[arm]=dict(verdict='nothing is said' if not say else "Einstein's law" if (last<.01).mean()>=.95 and last.max()<.1 and med[0]/med[1]>3 and med[1]/med[2]>3 else "not Einstein's law" if (last>.1).mean()>.5 else 'not decided',speed='nothing is said' if not say else 'the speed of light' if li.max()<1e-3 else 'not the speed of light' if np.median(li)>1e-2 else 'not decided',worlds=len(a),worlds_that_pass_the_checks=len(g),off_median=med.tolist(),within_one_percent=float((last<.01).mean()),off_worst=float(last.max()),worst_by_speed={str(v):float(E[:,i,2].max()) for i,v in enumerate(SPEEDS)},speed_off_light_worst=float(li.max()),speed_off_light_median=float(np.median(li)),notes_of_its_own=int((E>30*typical[None]).any((1,2)).sum()),contacts_in_space=float(np.mean([r['in_space'] for r in a])),nearest_to_a_light_ray=min(r['nearest_to_a_light_ray'] for r in a))
    json.dump(O,open(f'{HERE}/real_time.json','w'),indent=1);print(json.dumps(O,indent=1))
