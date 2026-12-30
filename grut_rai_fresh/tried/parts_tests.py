"""Three questions to matter on the parts. python parts_tests.py light | cost | field ..."""
import sys;A=list(sys.argv);sys.argv=['x','n'];import parts as P;np,la,sl=P.np,P.la,P.sl
import json,time
def trembling_mass(kind,seed,h):# the program's own ripples of the law, as strong as there; lengths only
    if kind=='rows':n=sl.grid((2,2,2,2),(2.,)*4);o=P.Parts(n.X,n.box,n)
    else:o=P.chance(12,seed);n=o.net
    n.shape(n.s0);B=sl.own_ripples(n)[0];g=np.random.default_rng(seed+50);x=B@g.normal(size=B.shape[1]);x=sl.trembling(n,x,h);x=np.asarray(x);s=x if x.shape==n.s0.shape and (x>0).all() and abs(x/n.s0-1).max()<5 else n.s0+x
    L=s[n.I];M=np.zeros((o.T,5,5))
    for k,(a,b) in enumerate(sl.PAIRS):M[:,a,b]=M[:,b,a]=L[:,k]
    G=(M[:,0,1:,None]+M[:,0,None,1:]-M[:,1:,1:])/2;return o,n,s,o.mass(G=G)
if A[1:]==['light']:
    for kind,seed,h in(('rows',1,0.),('rows',2,.2),('rows',3,.4),('chance',4,1e-4),('chance',5,1e-3)):
        o,n,s,M=trembling_mass(kind,seed,h);sv=la.svdvals(o.rule(M))[::-1];n.shape(s);old=abs(np.linalg.eigvals(n.law().toarray()*np.repeat(n.vol,4)[:,None]**-.5*np.repeat(n.vol,4)[None]**-.5)).min()
        print(kind,seed,'lengths² tremble by %.3f (largest)'%abs(s/n.s0-1).max(),'| matter on the parts: light states %d, heaviest of the eight %.0e, next %.2f'%((sv<1e-6).sum(),sv[7],sv[8]),'| a loose end by the old rule weighs %.1e'%old,flush=True)
if A[1]=='cost':# does the push of active matter change when the net is strained with its space? Same nets, strains and measure (per place, second difference) as matter_active.py
    import matter_active as ma
    seed=int(A[2]);g=np.random.default_rng(seed);n=sl.net(8,np.full(4,8**.25),seed);o=P.Parts(n.X,n.box,n);Z=ma.zone(o.net,2,g);R={}
    def push(M):# minus the logarithm of the determinant for each place, and the share of each border map
        t=0
        for q in Z:t-=2*np.log(la.svdvals(o.rule(o.mass(Q=o.Q@M),q@np.linalg.inv(M).T))).sum()/2
        return t/len(o.X)/len(Z)
    p0=push(np.eye(4))
    for nm in('stretch','shear'):a,b=[push(ma.strain(ma.SHAPES[nm],x)) for x in(.2,-.2)];R[nm]=(a+b-2*p0)/.04
    print(seed,'at rest %.2f'%p0,{k:round(v,3) for k,v in R.items()},'| per one end (this matter counts as four): %.3f'%(np.mean(list(R.values()))/4),flush=True)
if A[1]=='holes':# the number of light states is fixed by how the net hangs together. Counted with whole numbers, no lengths
    for nm,o in(('rows 16',P.Parts(sl.grid((2,2,2,2),(2.,)*4).X,(2.,)*4,sl.grid((2,2,2,2),(2.,)*4))),*((f'raw chance 12 seed {s}',P.chance(12,s)) for s in(1,4)),*((f'chance 8 of the program, seed {s}',(lambda n:P.Parts(n.X,n.box,n))(sl.net(8,np.full(4,8**.25),s))) for s in(1601,1602))):
        M=o.mass();sv=la.svdvals(o.rule(M))[::-1];d=np.round(o.d.real).astype(int);r=[np.linalg.matrix_rank(d[o.off[p+1]:o.off[p+2],o.off[p]:o.off[p+1]].astype(float)) for p in range(4)]+[0];b=[o.n[p]-r[p]-(r[p-1] if p else 0) for p in range(5)]
        print(nm,'| border of a border',abs(d@d).max(),'| holes',b,'(a closed space of this kind has 1 4 6 4 1) | light states by lengths',int((sv<1e-6).sum()),'eighth %.0e'%sv[7],'| flattest cell %.0e of the mean'%(o.vol.min()/o.vol.mean()),flush=True)
if A[1]=='measure':# how much of the strain cost is the counting measure? ln det of the weights M of each kind of part, and of the rule itself
    import matter_active as ma
    seed=int(A[2]);g=np.random.default_rng(seed);n=sl.net(8,np.full(4,8**.25),seed);o=P.Parts(n.X,n.box,n);Z=ma.zone(o.net,1 if len(A)<4 else int(A[3]),g)
    def look(M):
        m=o.mass(Q=o.Q@M);t=0;W=[]
        for q in Z:t-=2*np.log(la.svdvals(o.rule(m,q@np.linalg.inv(M).T))).sum()
        q=Z[0]@np.linalg.inv(M).T;ph=o.vec@q
        for p in range(5):
            H=np.zeros((o.n[p],)*2,complex);u=np.stack([np.exp(1j*(o.Q[:,k]-o.Q[:,0])@Z[0]) for k in range(5)],1);b=o.base[p];r=np.arange(o.T);x=u[r[:,None],b];K=m[p]*x.conj()[:,:,None]*x[:,None];np.add.at(H,(o.idx[p][:,:,None],o.idx[p][:,None]),K);W.append(np.linalg.slogdet(H)[1])
        return np.array([t/len(Z)/2]+W)/len(o.X)
    p0=look(np.eye(4));R=[(look(ma.strain(ma.SHAPES[k],.2))+look(ma.strain(ma.SHAPES[k],-.2))-2*p0)/.04 for k in('stretch','shear')]
    for k,v in zip(('stretch','shear'),R):print(seed,k,'rule %.3f'%v[0],'| weights of places, contacts, walls, pieces, cells',np.round(v[1:],3),'all %.3f'%v[1:].sum(),'| rule over weights %.4f'%(v[0]/v[1:].sum()),flush=True)
