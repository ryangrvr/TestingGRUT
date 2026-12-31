"""Light in our own space: what it carries on crooked cuts, and the sum of all charges.   python light.py"""
import io,contextlib,json
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    src=open('motion_law.py').read();exec(src[:src.index("def total(gen")])                     # fields on the sphere of turnings, grids, crooked cuts
eab=np.zeros((3,3,3))
for a,b,c in((0,1,2),(1,2,0),(2,0,1)):eab[a,b,c]=1;eab[a,c,b]=-1
curl=sum(np.kron(Es[b],eab[:,b,:]) for b in range(3))+2*np.eye(3*m);div=np.concatenate([Es[a] for a in range(3)],1)[:,[b*m+i for i in range(m) for b in range(3)]]
w,v=np.linalg.eigh((lambda D:D.conj().T@D)(div));free=v[:,w<1e-9];out={}                       # nothing begins or ends: no charges
def tot(gen,c,cut):
    g,sl=cut;w,V=np.linalg.eig(gen);k=np.linalg.solve(V,c);co=(V*k)@np.exp(np.outer(w,g));F=np.einsum('qi,ijq->qj',Phi,co.reshape(m,3,-1));u=.5*(abs(F)**2).sum(1);Sv=(np.cross(F.conj(),F)/2j).real;return (wt*(u-sum(Sv[:,a]*sl[a] for a in range(3)))).sum()
print('what light carries, on crooked cuts of our space, any combination (finer and finer grids):')
for nm,gen in(('the law that is left',-1j*curl),('another one with the same waves in time',-1j*(curl@curl)/3)):
    res=[]
    for N in(8,14,20):
        grid(N);r=np.random.default_rng(5);dev=0
        for _ in range(3):
            c=free@(r.normal(size=free.shape[1])+1j*r.normal(size=free.shape[1]));n0=tot(gen,c,(np.zeros(len(pts)),[0*pts[:,0].real]*3))
            for _ in range(3):dev=max(dev,abs(tot(gen,c,cutfun())/n0-1))
        res.append(float(dev))
    print('   %-42s off by %s -> %s'%(nm,', '.join('%.0e'%x for x in res),'exactly the same' if res[-1]<1e-7 else 'NOT the same'));out[nm]=res
P=free.conj().T@curl@free;print('tones of light there:',sorted(set(np.round(np.linalg.eigvals(P).real,6).tolist())),'-> whole steps from 2 on')
grid(8);one=np.linalg.lstsq(Phi,np.ones(len(pts)),rcond=None)[0];G=np.concatenate([np.zeros(0)]);rho=lambda c0:(lambda c:c-one*0+one*c0)(sum((r.normal(size=m)+1j*r.normal(size=m))*(np.arange(m)>=1)*.3 for _ in range(1)))
def rest(c):x=np.linalg.lstsq(div,c,rcond=None)[0];return np.linalg.norm(div@x-c)
z=rho(0.);print('can charges be there? if all together are nothing: rest %.0e;  if something is left over, 1: rest %.2f -> then there is no field at all'%(rest(z),rest(rho(1.))));out['closed']=[float(rest(z)),float(rest(rho(1.)))];json.dump(out,open('light.json','w'),indent=1)
