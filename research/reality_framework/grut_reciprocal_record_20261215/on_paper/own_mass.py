"""The mass that one kind of charged end gets from fields in which left and right do not match, measured in units of a cell. For AGAINST_NATURE.md, the check beside the rule.  python own_mass.py run | score"""
import sys,os,json,time
ARG18=list(sys.argv);sys.argv=['x','n'];HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import coexist as c;np=c.np
from scipy.linalg import eigh
RHO=6.;SET=[(12.,a) for a in(.4645,.55,.7,.9)]+[(16.,a) for a in(.4645,.7)];DRAWS=240
def look(w,th):# how many more left than right, the weight without the state at nought, and how the weight answers a small mass
    H=w.rule(th)-RHO*np.diag(w.g5);e,u=eigh(H,driver='evr',subset_by_value=(0,np.inf),check_finite=False,overwrite_a=True);p=np.nonzero(w.g5>0)[0];nu=u.shape[1]-len(p);s=np.linalg.svd(u[p],compute_uv=False);return int(nu),float(2*np.log(np.maximum(s,1e-300)).sum()),float(2*((1/s**2-1)/(4*RHO**2)).sum())
def job(a):
    N,al,s=a;w=c.world('chance',(N**.25,)*4);g=np.random.default_rng(91000+s);return dict(places=N,strength=al,draw=s,**dict(zip(('more','weight','answer'),look(w,w.field(al,g)))))
if __name__=='__main__' and ARG18[1:]==['run']:
    from multiprocessing import Pool
    J=[(N,al,s) for N,al in SET for s in range(DRAWS)];R=[]
    for N,_ in SET:c.world('chance',(N**.25,)*4)
    with Pool(4) as p:
        for x in p.imap_unordered(job,J,chunksize=4):
            R.append(x)
            if len(R)%200==0:json.dump(R,open(f'{HERE}/own_mass_runs.json','w'));print(len(R),'of',len(J),flush=True)
    json.dump(R,open(f'{HERE}/own_mass_runs.json','w'));print('all done')
if __name__=='__main__' and ARG18[1:]==['score']:
    R=json.load(open(f'{HERE}/own_mass_runs.json'));O=[]
    for N,al in SET:
        r=[x for x in R if x['places']==N and x['strength']==al];nu=np.array([x['more'] for x in r]);l=np.array([x['weight'] for x in r]);a=np.array([x['answer'] for x in r]);m=l.max();W=np.exp(l-m)
        def mass(i):z=i[nu[i]==0];o=i[abs(nu[i])==1];return W[o].sum()/(2*RHO)/W[z].sum()/((W[z]@a[z])/W[z].sum())
        k=np.arange(len(r));J=[mass(np.delete(k,i)) for i in k];O.append(dict(places=N,strength=al,unmatched=float((nu!=0).mean()),mass=float(mass(k)),error=float(((len(k)-1)*np.var(J))**.5)))
    x=np.array([1/o['strength'] for o in O if o['places']==12]);y=np.log([max(o['mass'],1e-12) for o in O if o['places']==12]);json.dump(dict(each=O,c_from_the_slope=float(-np.polyfit(x,y,1)[0])),open(f'{HERE}/own_mass.json','w'),indent=1);print(open(f'{HERE}/own_mass.json').read())
