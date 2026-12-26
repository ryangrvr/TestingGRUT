"""Does the acceleration scale of galaxies follow the whole universe? Published numbers only, looked at after the fact.
Four redshift bins of Ciocan et al. 2026 (arXiv 2604.22613), as tabulated by Alcock 2026 (arXiv 2609.38796), in 1e-10 m/s^2. A second to run"""
import numpy as np,json,os
z=np.array([.503,.825,1.047,1.276]);a=np.array([1.990,2.200,2.571,2.710]);e=np.array([.0855,.105,.112,.136]);OM=.307;H0=67.7e3/3.0857e22;c=2.998e8
E=lambda x:np.sqrt(OM*(1+x)**3+1-OM);R={}
def fit(f,name,k=1):
    w=1/e**2;s=f(z);A=(w*a*s).sum()/(w*s*s).sum();x=float((w*(a-A*s)**2).sum());R[name]=dict(value_today=round(float(A*f(0.)),3),error=round(float(1/np.sqrt((w*s*s).sum())),3),misfit=round(x,1),for_=3);return x
fit(lambda x:np.ones_like(np.asarray(x,float)),'does not change');fit(E,'follows the expansion rate H(z)');fit(lambda x:1.+np.asarray(x),'follows one over the size of space, 1+z');fit(lambda x:(1.+np.asarray(x))**1.5,'follows the square root of the density of matter')
g=np.linspace(-1,3,4001);X=np.array([((a-(A:=(a*(1+z)**q/e**2).sum()/((1+z)**(2*q)/e**2).sum())*(1+z)**q)**2/e**2).sum() for q in g]);i=X.argmin();ok=g[X<X[i]+1];R['best power of 1+z']=[round(float(g[i]),2),round(float((ok[-1]-ok[0])/2),2)]
cH=c*H0*1e10;R['c times H today']=round(cH,2);R['share of cH today']={'local value 1.20':round(1.2/cH,3),'from the bins, if it follows H':round(R['follows the expansion rate H(z)']['value_today']/cH,3),'1/(2 pi)':round(1/(2*np.pi),3),'1/6':round(1/6,3)}
# simplest closed-world reading: a0 = c^2/R with R the radius of a closed three-sphere. Then Omega_K = -(a0/cH)^2
for n,v in(('local value 1.20',1.2),('from the bins, if it follows 1+z',R['follows one over the size of space, 1+z']['value_today'])):R[f'curvature needed if a0 = c^2/R, {n}']=round(-(v/cH)**2,4)
R['ratio at z, H and 1+z']={x:[round(float(E(x)),2),1+x] for x in(1,2,3,5)}
json.dump(R,open(os.path.dirname(os.path.abspath(__file__))+'/galaxy_scale.json','w'),indent=1);print(json.dumps(R,indent=1))
