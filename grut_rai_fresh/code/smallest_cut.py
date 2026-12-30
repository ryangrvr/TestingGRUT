"""The smallest cut that goes wrong. For THE_ONE_MODEL.md, section 12. One place is put inside a body, and the body falls into parts. By the law 'size times turn', how stiff is the new place's freedom that is not just a shift of the place? In three directions of space and time together, and in four. Exact but for rounding, seconds.    python smallest_cut.py"""
import numpy as np,itertools as it,math
def sizes_turns(s,n):# s: squared edges of a body with n+1 corners, complex numbers allowed. Contacts have n-1 corners
    N=n+1;G=np.array([[(s[0,i]+s[0,j]-s[i,j])/2 for j in range(1,N)] for i in range(1,N)]);I=np.linalg.inv(G);B=np.zeros((N,n),complex);B[1:]=np.eye(n);B[0]=-1;W=B@I@B.T;out={}# products of the walls' directions
    for c in it.combinations(range(N),n-1):
        i,j=[k for k in range(N) if k not in c];t=np.pi-np.arccos(W[i,j]/np.sqrt(W[i,i]*W[j,j]));M=np.array([[(s[c[0],a]+s[c[0],b]-s[a,b])/2 for b in c[1:]] for a in c[1:]]);out[c]=(np.sqrt(np.linalg.det(M))/math.factorial(n-2),t)
    return out
vol=lambda P:abs(np.linalg.det(P[1:]-P[0]))/math.factorial(len(P)-1)
def stiff(P,n):# corner 0 is new, 1..n+1 are the old body. How the law changes with the n+1 new squared edges, twice
    K=n+1;R=lambda s:s;H=np.zeros((K,K))
    for gone in range(1,n+2):
        c=[k for k in range(n+2) if k!=gone];s=np.array([[((P[a]-P[b])**2).sum() for b in c] for a in c],complex);h=1e-20;base=None;D={}
        for e in range(1,n+1):
            z=s.copy();z[0,e]+=1j*h;z[e,0]+=1j*h;D[c[e]]=sizes_turns(z,n)
        for a in D:
            for b in D:H[a-1,b-1]+=sum((D[a][t][0].imag/h)*(D[b][t][1].imag/h) for t in D[a])
    return -H
rng=np.random.default_rng(4)
for n in(3,4):
    rows=[]
    for _ in range(400):
        Q=rng.normal(size=(n+1,n));w=rng.dirichlet(np.ones(n+1)*2);P=np.vstack([w@Q,Q]);H=stiff(P,n);V=np.array([vol(np.delete(P,k,0)) for k in range(n+2)]);v=V[1:];c=v@H@v/(v@v)**2;left=np.abs(H-c*np.outer(v,v)).max()/np.abs(H).max();D=np.linalg.det(np.column_stack([np.ones(n+2),P,(P**2).sum(1)]));rows.append((c*np.prod(v)/V[0],D,left,P))
    r=np.array([x[:3] for x in rows]);print(n,'directions in all: of the',n+1,'new edges only one combination is not a mere shift of the place, miss %.0e'%np.median(r[:,2]))
    if n==3:print('   its stiffness times the parts over the whole: the same for all bodies,',round(float(np.median(r[:,0])),6),'spread %.0e'%(r[:,0].std()/abs(r[:,0].mean())))
    dep=[]
    for q in rows:# how deep the new place lies in the sphere through the old ones: radius squared less distance squared
        P=q[3];O=P[1:]-P[1];z=np.linalg.solve(2*O[1:],(O[1:]**2).sum(1))+P[1];dep.append(((P[1]-z)**2).sum()-((P[0]-z)**2).sum())
    dep=np.array(dep);V0=np.array([vol(q[3][1:]) for q in rows]);k=r[:,0]/(V0*dep);print('   divided by the whole and by how deep the new place lies in the sphere through the',n+1,'old ones: middle %.8f, spread %.0e'%(np.median(k),k.std()/abs(k.mean())),'| smallest depth %.3f'%dep.min())
    if n==4:
        P=rows[0][3].copy();c0=P[1:]-P[1];ce=np.linalg.solve(2*c0[1:],(c0[1:]**2).sum(1))+P[1];ra=np.linalg.norm(P[1]-ce)
        for f in(.0,.5,.9,.99,.999):# move the new place towards the sphere through the five others, staying inside the body only at first
            u=P[0]-ce;u/=np.linalg.norm(u);Z=P.copy();Z[0]=ce+u*(np.linalg.norm(P[0]-ce)*(1-f)+ra*f);print('   on the way to the sphere through the five old places',f,'D %.4f'%np.linalg.det(np.column_stack([np.ones(6),Z,(Z**2).sum(1)])))
