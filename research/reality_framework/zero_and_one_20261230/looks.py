"""What do all changes leave alone, look by look?   python looks.py"""
import io,contextlib,json
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):from islands import table
r=np.random.default_rng(0);out={}
def null(R):w,v=np.linalg.eigh(R.T@R);return v[:,w<1e-8*max(1,w[-1])].T
def span(S):A=np.array([m.ravel() for m in S]);w,U=np.linalg.eigh(A@A.T);q=w>1e-9*w[-1];return [v.reshape(S[0].shape) for v in (U[:,q]/np.sqrt(w[q])).T@A]
for n in(8,16,32,64):
    S=table(n);k=np.arange(n);X=[]
    for a in list(range(8))+([8] if n>8 else []):l=np.zeros((n,n));l[a^k,k]=S[a];X.append(np.block([[np.zeros((n,n)),-l.T],[l,np.zeros((n,n))]]))
    def mean(m):
        for x in X:m=(m-x@m@x)/2
        return m
    A=span([mean(r.normal(size=(2*n,2*n))) for _ in range(40)])
    if len(A)>1:
        C=[a@b-b@a for a in A for b in A if a is not b];C=[c for c in C if abs(c).max()>1e-9];T=span(C) if C else []
    else:T=[]
    rot=len(span([m-m.T for m in T if abs(m-m.T).max()>1e-9])) if T else 0;bo=len(span([m+m.T for m in T if abs(m+m.T).max()>1e-9])) if T else 0
    # is there a square form (t^2 - ...) on 1 and the changes of speed that all turns and speeds keep?
    form='-'
    if bo and bo<20:
        B=span([m+m.T for m in T if abs(m+m.T).max()>1e-9]);V=[np.eye(2*n)/np.sqrt(2*n)]+B;act=[np.array([[np.sum(p*(g@q+q@g.T)) for q in V] for p in V]) for g in T];d=len(V);R=np.vstack([np.kron(a.T,np.eye(d))+np.kron(np.eye(d),a.T) for a in act]);form='%d'%len(null(R))
    print('%2d parts, %2d changes: left alone %2d numbers; turns %2d, directions %2d; states for each kind of matter %s; forms like t^2-x^2-y^2-z^2 that all keep: %s'%(n,len(X),len(A),rot,bo,{8:'half a family',16:1,32:2,64:4}[n],form),flush=True);out[n]=[len(A),rot,bo,form]
json.dump(out,open('looks.json','w'),indent=1)
