"""A mass is put somewhere, and its pull is measured elsewhere. The space between is divided in different ways. Is the answer the same, and is it gravity? For ELSEWHERE.md. The law: every wall has one size for both sides, shapes agree within their quantum spread and not better, and size times turn counts once.
python elsewhere.py run      the frozen test; writes elsewhere_runs.json
python elsewhere.py score    once; writes elsewhere.json
python elsewhere.py again    other worlds, every place takes part; writes elsewhere_again_runs.json
python elsewhere.py last     once; writes elsewhere_again.json"""
import sys,os,json,time;ARG5=list(sys.argv);sys.argv=['x','n'];import soft_world as w,itertools as it;np=w.np;r=w.r;HERE=w.HERE
from scipy.spatial import ConvexHull
plain=r.s.closed_box
def other_box(amount,seed):# the same places, but every place gets a height by chance, and the cells are those of the lower hull. With height nought it is the cut by empty spheres
    def box_(X,box,r0=None):
        n,d=X.shape;box=np.asarray(box,float);h=np.random.default_rng(seed).normal(size=n)*amount;rr=2.6*(n/box.prod())**(-1/d);k_=[int(np.ceil(rr/b)) for b in box];P=[];I=[];Z=[]
        for s in it.product(*[range(-k,k+1) for k in k_]):
            s=np.array(s);Y=X+s*box;k=np.all((Y>-rr)&(Y<box+rr),1);P.append(Y[k]);I.append(np.nonzero(k)[0]);Z.append(np.repeat(s[None],k.sum(),0))
        P=np.vstack(P);I=np.concatenate(I);Z=np.vstack(Z);c=P-box/2;H=ConvexHull(np.column_stack([c,(c*c).sum(1)+h[I]]));T=H.simplices[H.equations[:,d]<-1e-10];T=T[np.any(np.all((P[T]>=0)&(P[T]<box),2),1)];key=I[T]*11**d+((Z[T]+5)*11**np.arange(d)).sum(2);T=np.take_along_axis(T,np.argsort(key,1),1);z=Z[T]-Z[T[:,:1]];C=np.unique(np.concatenate([I[T][:,:,None],z],2).reshape(len(T),-1),axis=0).reshape(-1,d+1,d+1);return C[:,:,0],C[:,:,1:]
    return box_
def world(n,seed,amount=0.,hs=0):
    r.s.closed_box=other_box(amount,hs) if amount else plain
    try:o=w.world(n,seed)
    finally:r.s.closed_box=plain
    o['bodies']={tuple(map(int,np.concatenate([v,z.ravel()]))) for v,z in zip(*o['VZ'])};return o
REST=np.zeros((1,4,4));REST[0,3,3]=1.
def pull(o,q,g):# the answer to a mass at rest, felt by a mass at rest, for one wave, per volume. g None: walls agree on size only
    M,D,J=r.at(o,q,REST);M=M+(1j/g*w.loose(o,q) if g else 0);U=np.linalg.qr(D)[0];k=U.shape[1];sc=np.abs(M).max();A=np.block([[M/sc,U],[U.conj().T,np.zeros((k,k))]]);x=np.linalg.solve(A,np.vstack([J/sc,np.zeros((k,1))]))[:len(M)];return complex((J.conj().T@x)[0,0]/o['V'].sum())
def pull_uneven(o,q,seed):# a law that must fail: size times turn counts more in some cells than in others, by chance
    M,D,J=r.at(o,q,REST,np.exp(.3*np.random.default_rng(seed).normal(size=len(o['H']))));return complex((J.conj().T@np.linalg.solve(M,J))[0,0]/o['V'].sum())
KN,KW=np.polynomial.legendre.leggauss(12);KN=1.7*(KN+1);WIDE=1.;FAR=(2.,3.,4.,6.,8.,12.,16.)# waves up to 3.4; the mass and the one who measures are clouds, together of this width. The mean distance of places is 1
def elsewhere(A):# from waves to distances. The answer is taken apart into a part that goes as 1/k^2, which is the only one that reaches far, and a smooth part. BOTH are measured. A: for each direction and wave number
    from math import erf,pi
    D=np.mean(A,0)-2/KN**2;x=(KN/3.4)**2;B=np.column_stack([1/x]+[x**p for p in range(7)]);s=KN**2;c=np.linalg.lstsq(B*s[:,None],D*s,rcond=None)[0];far=c[0]*3.4**2/2;k=np.linspace(1e-6,6.5,26001);z=np.minimum((k/3.4)**2,1.);d=sum(c[p+1]*z**p for p in range(7));out=[]
    for x in FAR:e=2*erf(x/2/WIDE)/4/pi/x;out.append(complex(far+np.trapezoid(k*k*np.sinc(k*x/pi)*np.exp(-k*k*WIDE**2)*d,k)/2/pi**2/e))
    return out# how much is added, as a part of gravity's own pull at this distance. -1 would be no pull at all
def other(n,seed):# the first other division in which every place takes part. In the first run one place had been lifted out of it
    for hs in range(seed+5000,seed+5999,37):
        o=world(n,seed,.15,hs)
        if len(set(o['VZ'][0].ravel()))==n:return o
def job(j):
    n,seed,kind=j;t=time.time();o=other(n,seed) if kind=='other cut' else world(n,seed);u=np.random.default_rng(seed+9000).normal(size=(5,3));u/=np.linalg.norm(u,axis=1)[:,None];f=(lambda q:pull_uneven(o,q,seed)) if kind=='uneven' else lambda q:pull(o,q,1.)
    A=np.array([[f(np.append(k*v,0)) for k in KN] for v in u]);R=elsewhere(A);return dict(places=n,seed=seed,kind=kind,cells=len(o['H']),full=float(o['full']),used=len(set(o['VZ'][0].ravel())),bodies=[list(b) for b in o['bodies']],added=[[z.real,z.imag] for z in R],waves=[[[z.real,z.imag] for z in a] for a in A],seconds=time.time()-t)
AGAIN=ARG5[1:]==['again'] or ARG5[1:]==['last'];FILE='elsewhere_again' if AGAIN else 'elsewhere';A0,B0=(921,931) if AGAIN else (901,911)
JOBS=[(n,s_,k) for n,s_ in [(14,s_) for s_ in range(A0,A0+4)]+[(12,s_) for s_ in range(B0,B0+4)] for k in('empty spheres','other cut')]+[(12,B0+i,'uneven') for i in(0,1,2)]
if __name__=='__main__' and ARG5[1:]==['pilot2']:
    from multiprocessing import Pool
    with Pool(3) as p:
        for a in p.imap(job,[(12,1,'empty spheres'),(12,1,'other cut'),(12,1,'uneven')]):print(a['kind'],'cells',a['cells'],'full %.0e'%a['full'],'%.0fs'%a['seconds']);[print('    distance',x,'added to gravity %.5f %+.5fi'%tuple(z)) for x,z in zip(FAR,a['added'])]
if __name__=='__main__' and ARG5[1:] in(['run'],['again']):
    from multiprocessing import Pool
    with Pool(4) as p:A=p.map(job,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/{FILE}_runs.json','w'));print('done',len(A),'longest',round(max(a['seconds'] for a in A)))
if __name__=='__main__' and ARG5[1:] in(['score'],['last']):
    A=json.load(open(f'{HERE}/{FILE}_runs.json'));z=lambda a:np.array([complex(*v) for v in a['added']]);far=np.array(FAR)>=6;P={}
    for a in A:P.setdefault((a['places'],a['seed']),{})[a['kind']]=a
    pairs=[(p['empty spheres'],p['other cut']) for p in P.values()];same=[len(set(map(tuple,a['bodies']))&set(map(tuple,b['bodies'])))/len(a['bodies']) for a,b in pairs];sound=all(a['full']<1e-9 and a['used']==a['places'] for a in A) and max(same)<=.6
    grav=max(abs(z(a)[far]).max() for q in pairs for a in q);cut=max(abs(z(a)-z(b))[far].max() for a,b in pairs);near=[float(abs(z(a)-z(b))[0]) for a,b in pairs];bad=min(abs(z(p['uneven'])[far]).max() for p in P.values() if 'uneven' in p);say=lambda x:'yes' if x<=.01 else 'no' if x>=.05 else 'not decided'
    V=dict(it_is_gravity_elsewhere=say(grav),it_does_not_depend_on_the_division_elsewhere=say(cut)) if sound and bad>=.2 else dict(verdict='nothing is said')
    json.dump(dict(verdicts=V,worlds=len(pairs),cells_in_common=[min(same),max(same)],off_gravity_from_6_on=float(grav),divisions_differ_from_6_on=float(cut),divisions_differ_at_2=[min(near),float(np.median(near)),max(near)],control_off_at_least=float(bad),by_distance={str(x):dict(off_gravity=float(max(abs(z(a)[i]) for q in pairs for a in q)),divisions_differ=float(max(abs(z(a)[i]-z(b)[i]) for a,b in pairs))) for i,x in enumerate(FAR)}),open(f'{HERE}/{FILE}.json','w'),indent=1);print(open(f'{HERE}/{FILE}.json').read())
