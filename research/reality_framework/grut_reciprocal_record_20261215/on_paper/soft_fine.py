"""soft_world.py with a finer ruler: what loose shapes cost is added up with 18 digits instead of 16, and the answer is improved until nothing changes. In very flat pieces large numbers have to cancel, and with 16 digits they did not cancel well enough. For DO_SHAPES_AGREE.md, section 11.
python soft_fine.py run     the frozen test; writes soft_fine_runs.json
python soft_fine.py score   once; writes soft_fine.json"""
import sys,os,json,time;ARG2=list(sys.argv);sys.argv=['x','n'];import soft_world as w,itertools as it;np=w.np;r=w.r;HERE=w.HERE;L=np.longdouble;CL=np.clongdouble;TRI=list(it.combinations(range(5),3))
def world(n,seed):
    o=r.only_size(r.cells(n,seed,r.EUC));V,Z=o['VZ'];X=o['X'].astype(L);box=np.full(4,L(n)**L(.25));Q=X[V]+Z*L(float(n**.25));N=len(V);G=np.zeros((N,10,10),L);cm=np.zeros((N,10,4),L)
    for k,t in enumerate(TRI):
        u=Q[:,list(t[1:])]-Q[:,t[:1]];q=(u[:,:,None]*u[:,None]).sum(3);cm[:,k]=Q[:,list(t)].sum(1)/3-X[0]
        for (a,b),x in (((0,1),q[:,1,1]-q[:,0,1]),((0,2),q[:,0,0]-q[:,0,1]),((1,2),q[:,0,1])):G[:,k,w.CP[t[a],t[b]]]=x
    o['same']=float(abs(G-o['G']).max()/abs(o['G']).max());inv=o['inv'].astype(L);one=np.eye(10,dtype=L)
    for _ in range(3):inv=inv+np.einsum('cab,cbd->cad',inv,one-np.einsum('cab,cbd->cad',G,inv))
    o['pieces']=[]
    for (c,p),(d,u) in w.joined(o):
        S=w.spread(w.flat3(o['Q'][c][list(p)]));rows=lambda c,p:inv[c][[w.CP[tuple(sorted((p[a],p[b])))] for a,b in w.E4]];o['pieces'].append((S,(c,rows(c,p),Q[c][list(p)].sum(0)/4-X[0]),(d,rows(d,u),Q[d][list(u)].sum(0)/4-X[0])))
    o['cml']=cm;return o
def loose(o,q):
    q=q.astype(L);o=dict(o,cm=o['cml']);m,I=o['m'],o['I'];ph=np.exp(CL(1j)*(o['cm']@q));M=np.zeros((m,m),CL)
    for S,(c,R,x),(d,W,y) in o['pieces']:B=np.hstack([R*ph[c]*np.exp(-CL(1j)*(x@q)),-W*ph[d]*np.exp(-CL(1j)*(y@q))]);J=np.concatenate([I[c],I[d]]);K=B.conj().T@(S.astype(L)@B);np.add.at(M,(J[:,None],J[None]),K)
    return M
def look(o,q,gs):
    T=r.shapes(q,o['eta']);M0,D,J=r.at(o,q,T);P=loose(o,q);U=np.linalg.qr(D)[0];k=U.shape[1];n=len(M0);E=r.einstein(T,q,o['eta'])*o['V'].sum()*r.FACTOR;out={}
    for g in gs:
        M=M0+(CL(1j)/L(g)*P if g else 0*P);sc=np.abs(M).max(1).astype(float)**-.5;A=np.block([[(sc[:,None]*M*sc).astype(complex),sc[:,None]*U],[(sc[:,None]*U).conj().T,np.zeros((k,k))]]);lu=np.linalg.inv(A);x=np.zeros((n,len(T)),CL);lam=np.zeros((k,len(T)),CL);last=None
        for step in range(12):
            res=J-M@x-U@lam;y=lu@np.vstack([(sc[:,None]*res).astype(complex),(-(U.conj().T@x)).astype(complex)]);x=x+sc[:,None]*y[:n];lam=lam+y[n:];a=(J.conj().T@x).astype(complex);ch=1. if last is None else float(abs(a-last).max()/abs(a).max());last=a
            if ch<1e-10:break
        out[str(g)]=(float(np.linalg.norm(a-E,2)/np.linalg.norm(E,2)),ch)
    return out
GS=(None,.1,1.,10.);KS=(.4,.2,.1,.05)
def job(j):
    n,seed=j;t=time.time();o=world(n,seed);u=np.random.default_rng(seed+10**6).normal(size=(3,4));u/=np.linalg.norm(u,axis=1)[:,None];R=[[look(o,k*v,GS) for k in KS] for v in u];return dict(places=n,seed=seed,look={str(g):[[x[str(g)] for x in d] for d in R] for g in GS},seconds=time.time()-t)
if __name__=='__main__' and ARG2[1]=='pilot':
    for n,seed in((20,803),(14,814)):
        t=time.time();o=world(n,seed);u=np.random.default_rng(seed+10**6).normal(size=(3,4));u/=np.linalg.norm(u,axis=1)[:,None];print(seed,'same numbers to',o['same'],[ [ (float('%.3e'%x['1.0'][0]),'%.0e'%x['1.0'][1]) for x in [look(o,k*u[0],(1.,))]][0] for k in(.2,.1,.05,.025)],round(time.time()-t))
if __name__=='__main__' and ARG2[1]=='run':
    from multiprocessing import Pool
    with Pool(4) as p:A=p.map(job,[(20,s_) for s_ in range(841,845)]+[(14,s_) for s_ in range(851,859)],chunksize=1)
    json.dump(A,open(f'{HERE}/soft_fine_runs.json','w'));print('done',len(A),'longest',round(max(a['seconds'] for a in A)))
if __name__=='__main__' and ARG2[1]=='score':
    A=json.load(open(f'{HERE}/soft_fine_runs.json'));O={}
    for g in map(str,GS):
        e=np.array([[[x[0] for x in d] for d in a['look'][g]] for a in A]);p=np.log2(e[:,:,-2]/e[:,:,-1]);O[g]=dict(off_middle=np.median(e,(0,1)).tolist(),off_most=e.max((0,1)).tolist(),power_least=float(p.min()),power_most=float(p.max()))
    miss=max(x[1] for a in A for g in a['look'].values() for d in g for x in d);o=O['1.0'];V='nothing is said' if miss>1e-3 else 'yes' if o['off_most'][-1]<=.05 and o['power_least']>=1.8 else 'no' if o['off_middle'][-1]>.2 else 'not decided'
    json.dump(dict(einstein_stays_with_loose_shapes=V,waves=KS,by_g=O,miss=miss),open(f'{HERE}/soft_fine.json','w'),indent=1);print(V,'miss %.0e'%miss);[print(g,{k:np.round(v,5).tolist() for k,v in o.items()}) for g,o in O.items()]
