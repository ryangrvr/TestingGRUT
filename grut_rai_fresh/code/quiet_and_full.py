"""A law can look the same in a quiet world and behave otherwise in a full one. The reviewer's example, and our own two laws read in the same way, signs and all. Six cells. For TOGETHER.md, section 1.   python quiet_and_full.py   writes quiet_and_full.json"""
import sys,os,json,itertools as it
from multiprocessing import Pool
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import numpy as np,own_price as o
H,S=o.world();TRI=list(it.combinations(range(6),3));C=np.zeros((20,15))
for f,(a,b,c) in enumerate(TRI):C[f,o.L.index((a,b))]=C[f,o.L.index((b,c))]=1;C[f,o.L.index((a,c))]=-1
P=C@np.linalg.pinv(C);OPEN=np.linalg.svd(P)[0][:,:10];SHUT=np.linalg.svd(np.eye(20)-P)[0][:,:10]# walls: ten ways that end on charges, ten that close
def cases():# all ways to give and receive, with the matter that each asks for
    Z=((np.arange(1<<20)[:,None]>>np.arange(20))&1).astype(np.int8)*2-1;J=Z.astype(int)@C.astype(int);assert (J%2==0).all();return Z,J//2
def part(a):# the whole sum and its answers to weak probes on the walls: one weight of matter for each draw
    kind,seed=a;g=np.random.default_rng(seed);n=2500;th=g.uniform(0,2*np.pi,(n,15));F=th@C.T;w=2*np.cos(F/2);d=2*np.sin(F/2);lam=1.
    M=np.ones(n) if kind=='none' else 1+lam*(1-np.cos(F[:,0]))**2 if kind=='example' else o.deter(H,S,kind,th)
    y=np.concatenate([OPEN,SHUT],1).T;pre=np.cumprod(np.c_[np.ones(n),w],1);z=pre[:,-1];r=[]
    for q in y:
        v,v1,v2=np.ones(n),np.zeros(n),np.zeros(n)
        for f in range(20):a0,a1,a2=w[:,f],-q[f]*d[:,f],-q[f]**2*w[:,f];v,v1,v2=v*a0,v1*a0+v*a1,v2*a0+2*v1*a1+v*a2
        r.append([(M*v1).mean(),(M*v2).mean()])
    return np.r_[(M*z).mean(),abs(M*z).mean(),np.array(r).ravel()]
def read(R):# from the sums: how much each way trembles
    m=R.mean(0);t=m[2:].reshape(20,2);return -(t[:,1]/m[0]-(t[:,0]/m[0])**2)
if __name__=='__main__':
    Z,J=cases();A={}
    for lam in(1.,2.):
        k=[int((J==0).all(1).sum()),int((J==C[0].astype(int)).all(1).sum()),int((J==2*C[0].astype(int)).all(1).sum())];full=lambda B:120+lam*(180-132*np.cos(B)+3*np.cos(2*B));h=1e-3
        # the example, term by term from the cases: 1 + lam (3/2 - 2 cos F + cos 2F / 2)
        mine=lambda B:k[0]*(1+1.5*lam)-2*lam*k[1]*np.cos(B)+.5*lam*k[2]*np.cos(2*B);print('example, weight',lam,'cases',k,'sum at three probes, mine and theirs:',[(round(mine(B),6),round(full(B),6)) for B in(0,.7,2.)],'answer in the full world %.6f'%((mine(h)+mine(-h)-2*mine(0))/h**2/mine(0)*-1),'theirs %.6f'%(-120*lam/(120+51*lam)))
    G={'cases, no matter':(Z[(J==0).all(1)].astype(float)),'cases, no branching':None};n=G['cases, no matter'];A['no matter, all cases']=[float(((n@q.T)**2).mean(0).sum()/10) for q in(OPEN.T,SHUT.T)]
    with Pool(4) as p:
        for kind,reps in(('none',60),('example',60),(.5,60),(1.,120),(2.,60)):
            R=np.array(p.map(part,[(kind,3100+s) for s in range(reps)]));v=read(R);J_=np.array([read(np.delete(R,i,0)) for i in range(reps)]);f=lambda x:np.array([x[:10].mean(),x[10:].mean(),1-x[:10].mean()/x[10:].mean()]);q=np.array([f(x) for x in J_]);e=((reps-1)*q.var(0))**.5;A[str(kind)]=dict(ends_on_charges=[float(f(v)[0]),float(e[0])],closes=[float(f(v)[1]),float(e[1])],gap=[float(f(v)[2]),float(e[2])],sum=float(R[:,0].mean()),signs_left=float(R[:,0].mean()/R[:,1].mean()));print(kind,'| ends on charges %.4f +- %.4f | closes %.4f +- %.4f | gap %.4f +- %.4f'%(*sum(zip(f(v),e),()),),'| what the signs leave %.3f'%A[str(kind)]['signs_left'],flush=True)
    print('no matter, all cases: ends on charges %.4f, closes %.4f'%tuple(A['no matter, all cases']));json.dump(A,open(f'{HERE}/quiet_and_full.json','w'),indent=1)
