"""Would a closed world explain why the oldest light has no correlation over wide angles? For CLOSED_WORLD.md. Looked at, not frozen.    python closed_world.py     half a minute; writes closed_world.json
A closed flat world of side L (three sides alike, or one short side) has only the waves that fit. We see a shell of radius 1. The sky is made from those waves, and its correlation beyond 60 degrees is summed up in one number, S."""
import os,json,itertools,math
import numpy as np
from scipy.special import spherical_jn,sph_harm_y
HERE=os.path.dirname(os.path.abspath(__file__));LM=[(l,m) for l in range(2,11) for m in range(-l,l+1)];ls=np.array([l for l,m in LM]);U=np.arange(2,11);TOP=30.;rng=np.random.default_rng(1)
D=dict(zip(U,(1016,964,914,875,848,829,816,807,801)))# what the standard model expects for each width of patch, in (millionths of a degree) squared, rounded
C=np.array([D[l]*2*math.pi/l/(l+1) for l in U]);TILT=-.035
g=np.linspace(-9,math.log(TOP),6001);inf=np.array([np.trapezoid(np.exp(TILT*g)*spherical_jn(int(l),np.exp(g))**2,g) for l in U])
def real_Y(l,m,t,p):
    y=sph_harm_y(l,abs(m),t,p);return y.real if m==0 else 2**.5*(-1)**m*(y.real if m>0 else y.imag)
def cov(sides,top=TOP):# all waves that fit, up to a height above which wide patches do not care
    n=[int(top*s/2/math.pi)+1 for s in sides];N=np.array(list(itertools.product(*[range(-a,a+1) for a in n])))*2*math.pi/np.array(sides);k=np.linalg.norm(N,axis=1);ok=(k>0)&(k<top);N,k=N[ok],k[ok];half=(N[:,2]>1e-9)|((abs(N[:,2])<1e-9)&((N[:,1]>1e-9)|((abs(N[:,1])<1e-9)&(N[:,0]>0))));N,k=N[half],k[half];t=np.arccos(N[:,2]/k);p=np.arctan2(N[:,1],N[:,0]);w=np.sqrt(2*k**(-3+TILT)/np.prod(sides))
    A=np.stack([(1 if (l//2)%2==0 else -1)*spherical_jn(l,k)*real_Y(l,m,t,p)*w*(C[l-2]/inf[l-2])**.5 for l,m in LM],1);A*=2*math.pi*2**.5;K=A.T@A;par=(ls[:,None]-ls[None])%2==0;return K*par
x,wx=np.polynomial.legendre.leggauss(200);x=(x+1)*.75-1;wx=wx*.75;P=np.array([(2*l+1)/4/math.pi*np.polynomial.legendre.Legendre.basis(int(l))(x) for l in U]);I=(P*wx)@P.T# from -1 to 1/2
def S_of(K,n=200000):
    a=rng.normal(size=(n,len(LM)))@np.linalg.cholesky(K+1e-9*np.trace(K)/len(K)*np.eye(len(K))).T;c=np.stack([(a[:,ls==l]**2).mean(1) for l in U],1);return np.einsum('ni,ij,nj->n',c,I,c),c.mean(0)
if __name__=='__main__':
    R={};big=np.diag(C[ls-2]);OBS=(1500.,)
    norm=np.array([np.diag(cov((7.,7.,7.)))[ls==l].mean() for l in U])/C;R['check: a very large closed world gives the standard sky, by width']=norm.round(3).tolist();scale=float(np.median(norm[4:]))
    for name,s in(('endless',None),('three sides of 3.0',(3.,)*3),('three sides of 2.5',(2.5,)*3),('three sides of 2.0, the least allowed',(2.,)*3),('three sides of 1.6',(1.6,)*3),('one side of 2.0, two very long',(7.,7.,2.)),('one side of 1.4, two very long',(7.,7.,1.4)),('two sides of 2.0, one very long',(7.,2.,2.))):
        K=big if s is None else cov(s)/scale;S,c=S_of(K);R[name]=dict(usual_S=float(np.median(S)),skies_as_empty_as_ours_percent=float((S<OBS[0]).mean()*100),widest_patches_over_standard=(c[:3]/C[:3]).round(2).tolist())
    json.dump(R,open(f'{HERE}/closed_world.json','w'),indent=1)
    for a,b in R.items():print(a,b)
