"""Is five still special if the burst begins early enough? The other rings, begun 8 or 15 steps before the pivot.   python rings_early.py <places> wall|step <slowness from> <to> <how many>"""
import sys,json
import numpy as np
from rings import build
import onset
class Any(onset.Ring):
    def __init__(s,n,slow,rule):
        L,ix,m=build(n,slow,rule);L=L[::-1];K=len(L);p=lambda q:K-1-ix[q];E=np.array([q.count(1) for q,_ in L],float);P=np.zeros((K,K))
        for i,(q,e) in enumerate(L):
            for c,r in e:P[i,p(c)]+=r
        o=P.sum(1);A=np.zeros((K,K))
        for i in range(1,K):
            w=P[i,:i]@A[:i];v=np.zeros(K)
            for j in range(1,i+1):v[j]=(E[i]*E[j]+w[j]+P[j,:j]@v[:j])/(o[i]+o[j]);A[i,j]=A[j,i]=v[j]
        n0=np.zeros(K);n0[K-m:]=1/m;t=np.r_[0,np.geomspace(1e-4,30/o[1:].min(),700)];s.t=t;G=P.T-np.diag(o);w,V=np.linalg.eig(G);co=np.linalg.solve(V,n0);N=np.array([(V@(np.exp(x*w)*co)).real for x in t]);N=np.maximum(N,0);N[0]=n0
        a,c=np.nonzero(P);r=P[a,c];I=N@A;s.n=N;s.M=N@E;s.F=np.einsum('ij,ij->i',N,I);d=I[:,a]-I[:,c];s.D=4*(N[:,a]*r*d*d).sum(1)/s.M**2;s.S=(N[:,a]*r*(E[a]-E[c])).sum(1)
n,rule=int(sys.argv[1]),sys.argv[2];X=np.geomspace(float(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5]));o={}
R=[Any(n,x,rule) for x in X]
for L in(8.,15.):
    fit=[]
    for x,q in zip(X,R):
        try:c,ru,ka,m,ok=onset.read(q,L)
        except Exception:continue
        fit.append((float(c),float(ru),float(x),bool(ok)))
    good=[f for f in fit if .962<=f[0]<=.979 and abs(f[1])<.017 and f[3]];b=min(fit) if fit else None;o[L]=dict(all=fit,good=good)
    print('ring of',n,rule,'| begin',L,'| reddest %.4f at slowness %.1f |'%(b[0],b[2]) if b else 'none','fits:',[(round(f[0],4),round(f[1],4),round(f[2],1)) for f in good] or 'none',flush=True)
json.dump(o,open(f'early_{n}_{rule}.json','w'),indent=1)
