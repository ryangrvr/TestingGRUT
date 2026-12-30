"""Does the oldest light show a world as small as the ceiling asks for? See SIZE.md for the rule.
python skytest.py shapes <kind>          draw worlds under the ceiling and calculate their skies
python skytest.py practise <seed> <n>    made-up skies of both sorts
python skytest.py score                  the real sky, once"""
import sys,json,glob,os
import numpy as np
import healpy as hp
import sky
from shapes import KIND,farthest,nearest
from reach import world
LMAX=16;w=world();TOP=w['all']/w['sky'];LOW=.985*2                       # in units of the distance to the oldest light
HERE=os.path.dirname(os.path.abspath(__file__));CACHE=os.environ.get('SKY_CACHE',HERE)
LM=sky.index(LMAX);CL=sky.endless(LMAX)[LM[:,0]-2]
TURNS=np.random.default_rng(77).random((9000,3))                          # orientations, even over all turns
EUL=np.stack([2*np.pi*TURNS[:,0],np.arccos(2*TURNS[:,1]-1),2*np.pi*TURNS[:,2]],1)
def under(cell,moves,me,best):return nearest(cell,moves,me)>=LOW and farthest(cell,moves,best)<=TOP
def draw(kind,n,seed,between=25):
    """Even over the shape numbers, our place and the best place, inside the allowed region (hit and run)."""
    make,k,moves=KIND[kind];b=json.load(open(f'{HERE}/shapes_{kind.split()[0]}.json'))['best'][0][1];p=np.array(b);rng=np.random.default_rng(seed)
    logs=[i for i in range(k) if not((kind[:3]=='E1 ' and i in(1,3,4)) or (len(b)==10 and i==3))]
    c=make(p[:k]);N,F=nearest(c,moves,p[k+3:k+6]),farthest(c,moves,p[k:k+3]);z=np.sqrt(LOW/N*TOP/F);p[logs]+=np.log(z)
    if kind[:3]=='E1 ':p[[1,3,4]]*=z
    scale=np.concatenate([np.full(k,.05),np.full(6,.08)]);out=[];kept=0
    ok=lambda p:under(make(p[:k]),moves,p[k+3:k+6],p[k:k+3])
    assert ok(p),(kind,N,F)
    for s in range(n*between):
        q=p+scale*rng.normal(size=len(p))*rng.choice([1,.4,.1])
        try:good=ok(q)
        except Exception:good=False
        if good:p=q;kept+=1
        if s%between==between-1:out.append(p.copy())
    return out,kept/(n*between)
def reals(alm):                                                           # healpy numbers to real ones, ordered as in sky.index
    L,M=LM[:,0],LM[:,1];a=alm[...,hp.Alm.getidx(LMAX,L,abs(M))];sg=2**.5*(-1.)**M
    return np.where(M==0,a.real,np.where(M>0,sg*a.real,-sg*a.imag))
def healpy_order(r):
    a=np.zeros(hp.Alm.getsize(LMAX),complex)
    for x,(l,m) in zip(r,LM):
        i=hp.Alm.getidx(LMAX,l,abs(m))
        if m==0:a[i]+=x
        elif m>0:a[i]+=x*(-1.)**m/2**.5
        else:a[i]+=-1j*x*(-1.)**m/2**.5
    return a
def turned(r):
    a=healpy_order(r);out=np.empty((len(EUL),len(LM)),np.float32)
    for i,e in enumerate(EUL):b=a.copy();hp.rotate_alm(b,*e,lmax=LMAX);out[i]=reals(b)
    return out
def ready():
    S=[]
    for f in sorted(glob.glob(f'{CACHE}/worlds_E*.npz')):
        d=np.load(f);K=[]
        for C in d['C']:
            v,U=np.linalg.eigh(C/np.sqrt(CL[:,None]*CL[None]));K.append((((U*(1/v-1))@U.T).astype(np.float32),float(np.log(v).sum())))
        S.append((os.path.basename(f)[7:-4],K))
    return S
def weigh(r,S):                                                           # log of (chance of this sky in such a world, mean over worlds and turns) / (chance in an endless one)
    X=turned(r)/np.sqrt(CL)[None].astype(np.float32);out={}
    for name,K in S:
        L=np.concatenate([-.5*(np.einsum('ij,ij->i',X@Q,X)+ld) for Q,ld in K]).astype(float);m=L.max();out[name]=float(m+np.log(np.mean(np.exp(L-m))))
    v=np.array(list(out.values()));out['all']=float(v.max()+np.log(np.mean(np.exp(v-v.max()))));return out
if __name__=='__main__':
    if sys.argv[1]=='shapes':
        kind=[k for k in KIND if k.split()[0]==sys.argv[2]][0];n=int(sys.argv[3]);seed=int(sys.argv[4]);make,k,moves=KIND[kind]
        P,acc=draw(kind,n,seed);C=[];info=[]
        for p in P:
            c=make(p[:k]);C.append(sky.closed(c,moves,p[k+3:k+6]@c,LMAX));info.append((nearest(c,moves,p[k+3:k+6])/2,farthest(c,moves,p[k:k+3])/2)+sky.cost(C[-1],LMAX))
        info=np.array(info);np.savez(f'{CACHE}/{"worlds" if seed==1 else "truth"}_{sys.argv[2]}.npz',C=np.array(C),p=np.array(P),info=info)
        print(kind,'kept',round(acc,3),'nearest copy',info[:,0].min().round(4),info[:,0].max().round(4),'far',info[:,1].min().round(4),'information',np.quantile(info[:,2],[0,.25,.5,.75,1]).round(1),'against',np.median(info[:,3]).round(1))
    if sys.argv[1]=='practise':                                                 # half the skies from an endless world, half from worlds under the ceiling
        seed,n=int(sys.argv[2]),int(sys.argv[3]);rng=np.random.default_rng(1000+seed);S=ready();T=[(os.path.basename(f)[6:-4],np.load(f)['C']) for f in sorted(glob.glob(f'{CACHE}/truth_E*.npz'))];assert len(S)==len(T)==9;out=[]
        for i in range(n):
            if i%2:
                k=rng.integers(9);C=T[k][1][rng.integers(len(T[k][1]))];v,U=np.linalg.eigh(C);r=U@(np.sqrt(v)*rng.normal(size=len(v)));a=healpy_order(r);hp.rotate_alm(a,*(2*np.pi*rng.random(),np.arccos(2*rng.random()-1),2*np.pi*rng.random()),lmax=LMAX);r=reals(a);true=T[k][0]
            else:r=np.sqrt(CL)*rng.normal(size=len(CL));true='endless'
            out.append(dict(true=true,**{'got':weigh(r,S)}));print(true,round(out[-1]['got']['all'],2),flush=True)
        json.dump(out,open(f'{CACHE}/practise_{seed}.json','w'))
