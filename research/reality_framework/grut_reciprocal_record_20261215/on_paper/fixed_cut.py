"""How fast does a long wave lose itself in a world that is cut in one fixed way? For TONES_NOT_CELLS.md. Uses the spacetimes of real_time.py.
python fixed_cut.py run      about a minute; writes fixed_cut_runs.json
python fixed_cut.py score    once; writes fixed_cut.json"""
import sys,os,json
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);ARG=list(sys.argv);sys.argv=['x','n'];import real_time as r,numpy as np
KS,SMEAR=(.4,.2,.1),(.05,.025,.0125,.00625)
def light(o):# light on the contacts between places, exact for each cell
    Q,eta=o['Q'],o['eta'];g=np.transpose(np.linalg.inv(np.concatenate([Q,np.ones((len(Q),5,1))],2))[:,:4],(0,2,1));G=np.einsum('cia,cja->cij',g*eta,g);K=np.zeros((len(Q),10,10));e=np.stack([Q[:,b]-Q[:,a] for a,b in r.PAIRS],1);s=np.sign((o['v'][o['I']]*e).sum(2))
    for x,(i,j) in enumerate(r.PAIRS):
        for y,(k,l) in enumerate(r.PAIRS):K[:,x,y]=4*o['V']*(G[:,i,k]*G[:,j,l]-G[:,i,l]*G[:,j,k])*s[:,x]*s[:,y]
    return K
def put(o,H,q):n=len(o['E']);I=o['I'];p=np.exp(1j*(o['cm']@q));M=np.zeros((n,n),complex);np.add.at(M,(np.repeat(I,10,1).ravel(),np.tile(I,(1,10)).ravel()),(H*p.conj()[:,:,None]*p[:,None,:]).ravel());return M
def leak(H,names,wave,others,norm):# the long wave as it is, and all else a world can do, without the other long waves. Where the rest has notes that cost nothing, the wave goes over into them. smear: how near to nothing counts
    c=np.max(abs(H),0)**-.5;A=c[:,None]*H*c;A=(A+A.conj().T)/2;y=wave/c[:,None];B=np.hstack([names/c[:,None],y,others/c[:,None]]);U,z,_=np.linalg.svd(B,full_matrices=True);U=U[:,int((z>1e-7*z[0]).sum()):];w,W=np.linalg.eigh(U.conj().T@A@U);C=W.conj().T@(U.conj().T@(A@y));return [float(np.trace((C.conj().T*(e/(w*w+e*e)))@C).real/2/norm) for e in SMEAR]
def world(j):
    n,seed,real=j;o=r.cells(n,seed,r.REAL if real else r.EUC);K=light(o);u=np.random.default_rng(seed+10**6).normal(size=3);u/=np.linalg.norm(u);e=np.linalg.svd(u[None])[2][1:];V=o['V'].sum();v=o['v'];i=np.arange(len(v));out=dict(places=n,seed=seed,real=real,full=float(o['full']),ripple=[],light=[])
    for k in KS:
        q=k*np.append(u,1.);T=np.zeros((2,4,4));T[0,:3,:3]=(np.outer(e[0],e[0])-np.outer(e[1],e[1]))/2**.5;T[1,:3,:3]=(np.outer(e[0],e[1])+np.outer(e[1],e[0]))/2**.5;a=(v@q)/2;s=np.sinc(a/np.pi);A,D,_=r.at(o,q,T);out['ripple'].append([x/k**2 for x in leak(A,D,np.einsum('pab,ea,eb->ep',T,v,v)*s[:,None]+0j,np.stack([v[:,x]*v[:,y] for x in range(4) for y in range(x,4)],1)*s[:,None]+0j,V*k*k/4)])
        D=np.zeros((len(v),n),complex);np.add.at(D,(i,o['E'][:,0]),-np.exp(-1j*a));np.add.at(D,(i,o['E'][:,1]),np.exp(1j*a));out['light'].append([x/k**2 for x in leak(put(o,K,q),D,np.stack([v[:,:3]@p*s for p in e],1)+0j,v*s[:,None]+0j,V*k*k)])
    return out
JOBS=[(40,s,True) for s in range(901,925)]+[(40,s,False) for s in range(931,937)]
def survive(c,ev,a=1.616255e-35):k=ev/1.9732698e-7;return 1/(c*a*a*k**3)# how far, in metres, before two thirds are gone, for places one Planck length apart
if __name__=='__main__' and ARG[1]=='run':
    from multiprocessing import Pool
    with Pool(4) as p:A=p.map(world,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/fixed_cut_runs.json','w'),indent=1);print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':
    A=json.load(open(f'{HERE}/fixed_cut_runs.json'));O={}
    for w in('ripple','light'):
        x=np.array([a[w] for a in A if a['real']]);m=x.mean(0);se=x.std(0,ddof=1)/len(x)**.5;c=np.array([a[w] for a in A if not a['real']]).mean(0);v=m[2,1];same=max(m[:,1])/min(m[:,1]);flat=max(m[2,:3])/min(m[2,:3]);fades=c[2,0]/c[2,3]
        O[w]=dict(verdict='nothing is said' if fades<2 else 'it is lost' if .08<v<.20 and same<1.25 and flat<1.2 else 'it is not lost' if v<.01 else 'not decided',lost=float(v),error=float(se[2,1]),by_wave_and_smearing=m.tolist(),same_for_all_waves_within=float(same),same_for_all_smearings_within=float(flat),control_time_like_space=c.tolist(),control_fades_by=float(fades),survives_metres={n:float(survive(v,ev)) for n,ev in(('green light',2.3),('10 TeV',1e13))},places_must_be_nearer_than_planck_lengths=float((2e25/survive(v,1e13))**-.5))
    json.dump(O,open(f'{HERE}/fixed_cut.json','w'),indent=1);print(json.dumps(O,indent=1))
