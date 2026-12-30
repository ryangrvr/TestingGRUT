"""The plain finite world, where every place is like every other: a finer search. See SIZE.md for the rule.
python plain.py bank <part>              worlds under the ceiling (four parts)
python plain.py practise <seed> <n>      made-up skies of both sorts
python plain.py score                    the real sky, once"""
import sys,json,os,glob
import numpy as np
import healpy as hp
import sky
import skytest as s
KIND='E1 torus';LMAX=s.LMAX;CL=s.CL;CACHE=s.CACHE;L=s.LM[:,0];EV,OD=np.where(L%2==0)[0],np.where(L%2)[0];PER=75
def turns(n,seed):r=np.random.default_rng(seed).random((n,3));return np.stack([2*np.pi*r[:,0],np.arccos(2*r[:,1]-1),2*np.pi*r[:,2]],1)
EUL=turns(48000,5)
def bank():
    out=[]
    for f in sorted(glob.glob(f'{CACHE}/plain_*.npz')):
        for C in np.load(f)['C']:
            X=C/np.sqrt(CL[:,None]*CL[None]);q=[]
            for i in(EV,OD):v,U=np.linalg.eigh(X[np.ix_(i,i)]);q+=[((U*(1/v-1))@U.T).astype(np.float32),float(np.log(v).sum())]
            out.append(q)
    return out
def weigh(r,B):
    a=s.healpy_order(r);X=np.empty((len(EUL),len(L)),np.float32)
    for i,e in enumerate(EUL):b=a.copy();hp.rotate_alm(b,*e,lmax=LMAX);X[i]=s.reals(b)
    X/=np.sqrt(CL).astype(np.float32);E,O=X[:,EV].copy(),X[:,OD].copy();M=[];top=-1e9
    for Qe,le,Qo,lo in B:
        v=(-.5*(np.einsum('ij,ij->i',E@Qe,E)+np.einsum('ij,ij->i',O@Qo,O)+le+lo)).astype(float);m=v.max();top=max(top,m);M.append(m+np.log(np.mean(np.exp(v-m))))
    M=np.array(M);return dict(mean=float(M.max()+np.log(np.mean(np.exp(M-M.max())))),top=float(top))
def world_sky(rng,T):
    C=T[rng.integers(len(T))];v,U=np.linalg.eigh(C);a=s.healpy_order(U@(np.sqrt(v)*rng.normal(size=len(v))));hp.rotate_alm(a,*turns(1,int(rng.integers(1<<30)))[0],lmax=LMAX);return s.reals(a)
if __name__=='__main__':
    from shapes import KIND as ALL
    if sys.argv[1] in('bank','truth'):
        part=int(sys.argv[2]);make,k,moves=ALL[KIND];n=PER if sys.argv[1]=='bank' else 60;P,acc=s.draw(KIND,n,(100 if sys.argv[1]=='bank' else 900)+part,12);C=[];I=[]
        for p in P:c=make(p[:k]);C.append(sky.closed(c,moves,np.zeros(3),LMAX));I.append(sky.cost(C[-1],LMAX)[0])
        np.savez(f'{CACHE}/{"plain" if sys.argv[1]=="bank" else "plaintruth"}{"_" if sys.argv[1]=="bank" else "-"}{part}.npz',C=np.array(C),p=np.array(P));print(sys.argv[1],part,n,'kept',round(acc,2),'information',np.quantile(I,[0,.5,1]).round(1))
    if sys.argv[1]=='practise':
        seed,n=int(sys.argv[2]),int(sys.argv[3]);rng=np.random.default_rng(5000+seed);B=bank();T=np.load(f'{CACHE}/plaintruth-1.npz')['C'];out=[]
        for i in range(n):
            closed=i%2;r=world_sky(rng,T) if closed else np.sqrt(CL)*rng.normal(size=len(CL));w=weigh(r,B);out.append(dict(closed=int(closed),**w));print('closed ' if closed else 'endless',round(w['mean'],2),round(w['top'],2),flush=True)
        json.dump(out,open(f'plain_practise_{seed}.json','w'))
    if sys.argv[1]=='score':
        assert not os.path.exists('plain.json');pr=sum([json.load(open(f)) for f in sorted(glob.glob('plain_practise_*.json'))],[]);c=np.array([x['mean'] for x in pr if x['closed']]);e=np.array([x['mean'] for x in pr if not x['closed']]);assert len(c)==len(e)==40
        B=bank();res={}
        for name in('smica','commander'):
            m=hp.reorder(np.load(f'sky_{name}.npy')[:,2].astype(float),n2r=True)*1e6;a=hp.map2alm(m,lmax=64,iter=6)/hp.pixwin(64,lmax=64)[hp.Alm.getlm(64)[0]]
            b=np.zeros(hp.Alm.getsize(LMAX),complex)
            for l in range(LMAX+1):
                for q in range(l+1):b[hp.Alm.getidx(LMAX,l,q)]=a[hp.Alm.getidx(64,l,q)]
            w=weigh(s.reals(b),B);res[name]=dict(w,closed_as_low=int(np.sum(c<=w['mean'])),endless_as_high=int(np.sum(e>=w['mean'])))
        v=res.values()
        verdict='the ceiling is out for the plain world' if all(x['closed_as_low']<=1 for x in v) else 'the sky speaks for a world under the ceiling' if all(x['endless_as_high']==0 for x in v) else 'nothing is said'
        cut=np.sort(c)[1];res.update(verdict=verdict,of_40_endless_practice_skies_called_out=int(np.sum(e<=cut)),of_40_closed_ones_called_for=int(np.sum(c>e.max())),practice_middle=[float(np.median(e)),float(np.median(c))]);json.dump(res,open('plain.json','w'),indent=1);print('done, unread')
