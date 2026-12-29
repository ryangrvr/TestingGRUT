"""Seven places: how many bodies has each cell for its ten sizes, and which of them fit together if NOTHING but sizes is given, no outer edge? For ELSEWHERE.md, section 2. A minute.    python whole_from_parts.py"""
import sys,os,itertools as it;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)));import numpy as np;from seven_places import P7,SIX
from multiprocessing import Pool
E5=list(it.combinations(range(5),2));T5=list(it.combinations(range(5),3));row=np.array([[E5.index(e) for e in it.combinations(t,2)] for t in T5])
F=lambda q:(lambda a:a.sum(1)**2-2*(a*a).sum(1))(q[row])
def J(q):
    M=np.zeros((10,10))
    for r in range(10):
        for i in row[r]:M[r,i]=2*q[row[r]].sum()-4*q[i]
    return M
def gram(q):D=np.zeros((5,5));[(D.__setitem__((a,b),x),D.__setitem__((b,a),x)) for (a,b),x in zip(E5,q)];return (D[0,1:,None]+D[0,None,1:]-D[1:,1:])/2
def roots(c):
    P=P7[list(c)];u=np.array([((P[a]-P[b])**2).sum() for a,b in E5]);w=F(u);g=np.random.default_rng(sum(c));R=[u]
    for t in range(6000):
        q=u*np.exp(g.normal(size=10)*g.choice([.2,.5,1.])) if t%2 else np.exp(g.normal(size=10))*u.mean()
        for _ in range(60):
            try:d=np.linalg.solve(J(q),F(q)-w)
            except np.linalg.LinAlgError:break
            m=min(1,.5*np.abs(q).max()/max(abs(d).max(),1e-300));q=q-m*d
            if abs(d).max()<1e-13*abs(q).max():break
        if abs(F(q)-w).max()<1e-8*abs(w).max() and q.min()>0 and np.linalg.eigvalsh(gram(q))[0]>1e-9 and all(abs(q-r).max()>1e-6 for r in R):R.append(q)
    return c,R
if __name__=='__main__':
    C=SIX+[(0,2,3,4,6),(0,2,3,5,6)]
    with Pool(4) as p:B=dict(p.map(roots,C,chunksize=1))
    for c,R in B.items():print(c,'bodies with these ten sizes:',len(R),'round against the first',[round(float(np.linalg.det(gram(q))/np.linalg.det(gram(R[0]))),3) for q in R])
    for nm,S in(('two cells',[SIX[0],SIX[1]]),('four cells',SIX[2:]),('two and the outer two',[SIX[0],SIX[1]]+C[6:]),('four and the outer two',SIX[2:]+C[6:])):
        best=[]
        for ch in it.product(*[range(len(B[c])) for c in S]):
            e={}
            for c,k in zip(S,ch):
                for (a,b),x in zip(E5,B[c][k]):e.setdefault((c[a],c[b]),[]).append(x)
            best.append((max(max(v)/min(v)-1 for v in e.values()),ch))
        best.sort();print(nm,'choices',len(best),'| worst quarrel over a shared edge, the best four choices:',[(round(x,4),c) for x,c in best[:4]])
