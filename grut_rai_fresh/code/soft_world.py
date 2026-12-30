"""Does Einstein's law stay if walls agree exactly on their size, and on their shape only within its spread? For DO_SHAPES_AGREE.md, section 6. Closed worlds of places by chance, time like space, cut by empty spheres. The law is the one of soft.py.
python soft_world.py run     the frozen test; writes soft_world_runs.json
python soft_world.py score   once; writes soft_world.json
python soft_world.py again   the second frozen test; writes soft_again_runs.json
python soft_world.py last    once; writes soft_again.json"""
import sys,os,json,time;ARG=list(sys.argv);sys.argv=['x','n'];import real_time as r,itertools as it;np=r.np;HERE=r.HERE;s=r.s
from soft import spread,flat3
E4=list(it.combinations(range(4),2));P5=list(it.combinations(range(5),2));CP={p:i for i,p in enumerate(P5)}
def joined(o):# which cells share a piece, and in which order its corners are
    V,Z=o['VZ'];seen={}
    for c in range(len(V)):
        for w in it.combinations(range(5),4):
            b=min(tuple((int(V[c,k]),)+tuple(int(x) for x in Z[c,k]-Z[c,p[0]]) for k in p)+(p,) for p in it.permutations(w));seen.setdefault(b[:4],[]).append((c,b[4]))
    assert all(len(x)==2 for x in seen.values());return list(seen.values())
def world(n,seed):
    o=r.only_size(r.cells(n,seed,r.EUC));o['pieces']=[]
    for (c,p),(d,u) in joined(o):
        S=spread(flat3(o['Q'][c][list(p)]));rows=lambda c,p:o['inv'][c][[CP[tuple(sorted((p[a],p[b])))] for a,b in E4]];o['pieces'].append((S,(c,rows(c,p),o['Q'][c][list(p)].mean(0)-o['X'][0]),(d,rows(d,u),o['Q'][d][list(u)].mean(0)-o['X'][0])))
    return o
def loose(o,q):# what a wave costs in shapes that do not agree, for the changes of the sizes
    m,I=o['m'],o['I'];ph=np.exp(1j*(o['cm']@q));i1=[];i2=[];v=[]
    for S,(c,R,x),(d,W,y) in o['pieces']:B=np.hstack([R*ph[c]*np.exp(-1j*(x@q)),-W*ph[d]*np.exp(-1j*(y@q))]);J=np.concatenate([I[c],I[d]]);K=B.conj().T@S@B;i1.append(np.repeat(J,20));i2.append(np.tile(J,20));v.append(K.ravel())
    M=np.zeros((m,m),complex);np.add.at(M,(np.concatenate(i1),np.concatenate(i2)),np.concatenate(v));return M
def look(o,q,g):# how far the answer to all six pushes is from Einstein's law. g None: sizes only
    T=r.shapes(q,o['eta']);M,D,J=r.at(o,q,T);P=loose(o,q) if g else 0*M;still=abs(P@D).max()/max(abs(P).max(),1e-300);M=M+(1j/g*P if g else 0);U=np.linalg.qr(D)[0];k=U.shape[1];sc=np.abs(M).max();x=np.linalg.solve(np.block([[M/sc,U],[U.conj().T,np.zeros((k,k))]]),np.vstack([J/sc,np.zeros((k,len(T)))]))[:len(M)];a=J.conj().T@x;E=r.einstein(T,q,o['eta'])*o['V'].sum()*r.FACTOR;return float(np.linalg.norm(a-E,2)/np.linalg.norm(E,2)),float(still),float(abs(M@x-J).max()/abs(J).max())
if __name__=='__main__' and ARG[1]=='pilot':
    for n,seed in((12,1),(16,2)):
        t=time.time();o=world(n,seed);u=np.random.default_rng(seed).normal(size=4);u/=np.linalg.norm(u);print(n,seed,'cells',len(o['H']),'walls',o['m'],'pieces',len(o['pieces']),f'{time.time()-t:.1f}s')
        for g in(None,.1,1,10):print('  g',g,[tuple(float('%.1e'%x) for x in look(o,k*u,g)) for k in(.4,.2,.1,.05)],f'{time.time()-t:.1f}s',flush=True)
GS,KS=(None,.1,1.,10.),(.2,.1,.05,.025)
if ARG[1:] and ARG[1] in('again','last'):KS=(.4,.2,.1,.05)# the second frozen test: other worlds, and no waves so long that rounding spoils them
def job(j):
    n,seed=j;t=time.time();o=world(n,seed);u=np.random.default_rng(seed+10**6).normal(size=(3,4));u/=np.linalg.norm(u,axis=1)[:,None];return dict(places=n,seed=seed,look={str(g):[[look(o,k*v,g) for k in KS] for v in u] for g in GS},seconds=time.time()-t)
FILE='soft_again' if ARG[1:] and ARG[1] in('again','last') else 'soft_world';SEEDS=[(20,s_) for s_ in range(821,825)]+[(14,s_) for s_ in range(831,839)] if FILE=='soft_again' else [(20,s_) for s_ in range(801,805)]+[(14,s_) for s_ in range(811,819)]
if __name__=='__main__' and ARG[1] in('run','again'):
    from multiprocessing import Pool
    with Pool(4) as p:A=p.map(job,SEEDS,chunksize=1)
    json.dump(A,open(f'{HERE}/{FILE}_runs.json','w'));print('done',len(A),'longest',round(max(a['seconds'] for a in A)))
if __name__=='__main__' and ARG[1] in('score','last'):
    A=json.load(open(f'{HERE}/{FILE}_runs.json'));O={}
    for g in map(str,GS):
        e=np.array([[[x[0] for x in d] for d in a['look'][g]] for a in A]);p=np.log2(e[:,:,-2]/e[:,:,-1]);O[g]=dict(off_middle=np.median(e,(0,1)).tolist(),off_most=e.max((0,1)).tolist(),power_least=float(p.min()),power_most=float(p.max()))
    miss=max(max(x[1:]) for a in A for g in a['look'].values() for d in g for x in d);w=O['1.0'];V='nothing is said' if miss>1e-3 else 'yes' if w['off_most'][-1]<=.05 and w['power_least']>=1.8 else 'no' if w['off_middle'][-1]>.2 else 'not decided'
    json.dump(dict(einstein_stays_with_loose_shapes=V,waves=KS,by_g=O,miss=miss),open(f'{HERE}/{FILE}.json','w'),indent=1);print(V,'miss %.0e'%miss);[print(g,{k:np.round(v,5).tolist() for k,v in o.items()}) for g,o in O.items()]
