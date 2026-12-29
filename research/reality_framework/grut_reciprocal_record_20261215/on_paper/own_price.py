"""What does a step of matter count if matter is a loose end with its hands kept apart? Nothing is chosen but the depth rho, which is a detail of how the hands are kept apart. The smallest closed world, six cells. After the scores of HOW_MANY_ANSWERS.md, and no test.  python own_price.py   writes own_price.json"""
import numpy as np,itertools as it,json,os
P=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]]);I2=np.eye(2);G=[np.kron(P[0],p) for p in P]+[np.kron(P[1],I2),np.kron(P[2],I2)];G=np.array(G);E4=np.eye(4)
X=np.eye(6)-1/6;B=np.linalg.svd(X)[0][:,:5];N=X@B;N/=np.linalg.norm(N,axis=1)[:,None];gam=lambda v:np.einsum('a,aij->ij',v,G);L=list(it.combinations(range(6),2))
def world(volume=1/32):# the hop from one cell to the next: the direction turns as little as it must, and an end passes only if it points that way
    a=((volume*24*2**2/5**.5)**.25);area=3**.5*0+(2**.5/12)*a**3;H=np.zeros((6,6,4,4),complex)
    for i in range(6):
        for j in range(6):
            if i==j:continue
            c=N[i]@N[j];t=(N[j]-c*N[i])/np.sqrt(1-c*c);U=(E4+gam(N[i])@gam(N[j]))/np.sqrt(2+2*c);T=1j*gam(N[i])@gam(t);H[i,j]=-area*(E4-T)/2@U# T points along the step, squares to one, and keeps with the direction in which the cell lies
    return H/volume,5*area/2/volume
def deter(H,S,rho,ph):# the weight of all histories of matter at once, for turns ph of the counted angle on the pieces
    n=len(ph);A=np.zeros((n,24,24),complex);F=np.ones((n,6,6),complex)
    for k,(i,j) in enumerate(L):F[:,i,j]=np.exp(1j*ph[:,k]);F[:,j,i]=np.exp(-1j*ph[:,k])
    A=(H[None]*F[:,:,:,None,None]).transpose(0,1,3,2,4).reshape(n,24,24)+(S-rho)*np.eye(24);u,s,v=np.linalg.svd(A);return np.linalg.det((np.eye(24)+u@v)/2)
def rounds(k):
    R=[]
    for c in it.combinations(range(6),k):
        for p in it.permutations(c[1:]):
            r=(c[0],)+p;x=np.zeros(15,int)
            for a,b in zip(r,r[1:]+r[:1]):
                if a<b:x[L.index((a,b))]+=1
                else:x[L.index((b,a))]-=1
            R.append(x)
    return np.array(R)
if __name__=='__main__':
    H,S=world();D0=(H.transpose(0,2,1,3).reshape(24,24)+S*np.eye(24));g5=lambda M:M;print('hop and way back belong together: %.0e'%max(abs(H[i,j]-gam(N[i])@H[j,i].conj().T@gam(N[j])).max() for i,j in L),'| old rule, sizes from %.3f to %.3f'%tuple(np.linalg.svd(D0,compute_uv=False)[[-1,0]]));tri=list(it.combinations(range(6),3));O=[]
    for rho in(.5,1.,1.5,2.):
        g=np.random.default_rng(7);Q={k:rounds(k) for k in(3,4,5,6)};T={k:[] for k in Q};c0=[];tot=[]
        for _ in range(24):
            ph=g.uniform(0,2*np.pi,(2500,15));d=deter(H,S,rho,ph);c0.append(d.mean())
            for k in Q:T[k].append((d[:,None]*np.exp(-1j*ph@Q[k].T)).mean())
            w=np.ones(len(ph))
            for a,b,c in tri:w=w*2*np.cos((ph[:,L.index((a,b))]+ph[:,L.index((b,c))]-ph[:,L.index((a,c))])/2)
            tot.append((d*w).mean())# two units of the count to one step of matter: half the angle
        c0,tot=np.array(c0),np.array(tot);m=c0.mean();r={k:np.mean(T[k])/m for k in T};e={k:np.std(np.array(T[k])/m)/24**.5 for k in T};O.append(dict(rho=rho,round={k:float(r[k].real) for k in r},error={k:float(e[k]) for k in e},per_step={k:float(abs(r[k].real)**(1/k)) for k in r}))
        print('rho',rho,'| a round of k steps against none:',{k:'%.5f +- %.5f'%(r[k].real,e[k]) for k in r},'| per step',{k:round(abs(r[k].real)**(1/k),3) for k in r},'not real: %.0e'%abs(np.mean(c0).imag/m.real))
    json.dump(O,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'own_price.json'),'w'),indent=1)
