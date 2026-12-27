# the reviewer's counterexample: a ring with weak long contacts. Spectrum like a 3D space, every place alike, distances too long
import numpy as np
from scipy.sparse.csgraph import dijkstra
old=None
for N in(129,257,513,1025):
    m=(N-1)//2;r=np.arange(1,m+1);w=r**(-5/3.);S=w[1:].sum();T=(w[1:]**2).sum();b=S+np.sqrt(2*(S*S-T));c=2/(b+S);w=c*w;w[0]=c*b
    k=np.arange(1,m+1);lam=np.array([2*(w*(1-np.cos(2*np.pi*q*r/N))).sum() for q in k]);C=np.zeros((N,N));i=np.arange(N)
    for a,v in zip(r,w):C[i,(i+a)%N]=v;C[(i+a)%N,i]=v
    D=dijkstra(1/np.sqrt(np.where(C>0,C,np.inf)),indices=0);D2=dijkstra(np.where(C>1e-4*C.max(),1/np.sqrt(np.maximum(C,1e-300)),0),indices=0);new=(lam[0],D.mean(),D2.mean())
    print(N,'degree',round(C[0].sum(),6),'effective',round(C[0].sum()**2/(C[0]**2).sum(),6),'gap,mean,cut mean',np.round(new,5),'powers',None if old is None else np.round(np.log2(np.array(new)/old)/np.log2(N/(N//2+1)),3),flush=True);old=np.array(new)
