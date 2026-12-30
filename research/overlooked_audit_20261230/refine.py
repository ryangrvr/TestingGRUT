from lib import *
from scipy.optimize import minimize
rho=float(sys.argv[1]);o=sl.grid((1,1,1,1),(1.,)*4);o.shape(o.s0);N=len(o.vol);v=o.vol**-.5
G=np.einsum('ca,aij->cij',o.A,sl.GA);one=o.a[:,None,None]*np.eye(4);f=(v[o.i]*v[o.j])[:,None,None];h1=-(one-G)/2*f;h2=-(one+G)/2*f;base=np.repeat(o.S/2/o.vol,4);g5=np.tile(np.diag(sl.G5).real,N);I=np.eye(4*N)
def K(q):
    e=np.exp(1j*(o.D@q))[:,None,None];A=np.zeros((N,4,N,4),complex);np.add.at(A,(o.i,slice(None),o.j),h1*e);np.add.at(A,(o.j,slice(None),o.i),h2*e.conj());A=A.reshape(4*N,4*N);A[np.arange(4*N),np.arange(4*N)]+=base;return A
def D(q):u,s,w=np.linalg.svd(K(q)-rho*I);return I+u@w
def cost(q,k=1):return rho*np.linalg.svd(D(q),compute_uv=False)[::-1][:k]
q=np.array([.3,.7,-.2,.4]);w=np.repeat(o.vol,4)**-.5;assert abs(K(q)-o.law(q).toarray()*w[:,None]*w[None]).max()<1e-12
g=np.random.default_rng(int(sys.argv[2]));Z=[];t=time.time();n=0
S=[np.array(c)*np.pi for c in it.product((0,1),repeat=4) if sorted(c)==list(c)]+[np.full(4,x) for x in np.linspace(.3,3.,8)]
while time.time()-t<55:
    x=S[n]+.02*g.normal(size=4) if n<len(S) else g.uniform(-np.pi,np.pi,4);n+=1
    r=minimize(lambda q:cost(q)[0],x,method='Nelder-Mead',options=dict(xatol=1e-6,fatol=1e-7,maxiter=260,initial_simplex=x+np.vstack([np.zeros(4),.25*np.eye(4)])))
    if r.fun<2e-3:
        q=(r.x+np.pi)%(2*np.pi)-np.pi
        if not any(abs((q-z[0]+np.pi)%(2*np.pi)-np.pi).max()<2e-2 for z in Z):
            # chirality of the zero: winding = sum of g5 over the light space
            u,s,vh=np.linalg.svd(D(q));m=int((s*rho<.05).sum());Z.append((q,m))
print('depth',rho,'starts',n,'light points',len(Z),'light states',sum(z[1] for z in Z),'| one species = 4\n   ','\n    '.join(f'q/pi={np.round(z[0]/np.pi,3).tolist()} states {z[1]}' for z in Z),flush=True)
