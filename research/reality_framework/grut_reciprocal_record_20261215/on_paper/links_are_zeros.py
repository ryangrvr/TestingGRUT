"""A network of links with arrows is a zero, and one contact exchanges partners. For WHAT_A_LINK_IS.md, section 2. Exact, seconds.    python links_are_zeros.py"""
# is a network of links with arrows a zero, and is the exchange of partners what one contact does?
import numpy as np,itertools as it
def loops(p,q):# lay two networks over each other: rings
    n=len(p);inv=[q.index(x) for x in range(n)];seen=set();c=0
    for i in range(n):
        if i in seen:continue
        c+=1
        while i not in seen:seen.add(i);i=inv[p[i]]
    return c
for n in(2,3,4):# n links from givers 0..n-1 to receivers n..2n-1
    N=2*n
    def net(p):# each link a pair that is zero, its arrow the order in it: (up down - down up)/sqrt2
        v=np.zeros(2**N)
        for s in it.product((0,1),repeat=n):
            b=[0]*N;g=1
            for i,x in enumerate(s):b[i]=x;b[n+p[i]]=1-x;g*=-1 if x else 1
            v[int(''.join(map(str,b)),2)]=g*2**(-n/2)
        return v
    W={p:net(p) for p in it.permutations(range(n))}
    def settle(v,a,b):# the part in which halves a and b are settled with each other: what a contact between them asks for
        t=v.reshape((2,)*N);u=np.swapaxes(t,a,b);return ((t-u)/2).ravel()
    m=0
    for p,v in W.items():
        for i in range(n):# giver i touches receiver j. If they are linked nothing changes. If not, they become linked and those they leave become linked
            for j in range(n):
                k=p.index(j);q=list(p);q[i],q[k]=j,p[i];m=max(m,np.abs(settle(v,i,n+j)-(1. if k==i else .5)*W[tuple(q)]).max())
    G=np.array([[v@w for w in W.values()] for v in W.values()]);L=np.array([[2.**(loops(p,q)-n) for q in W] for p in W]);sg=[np.linalg.det(np.eye(n)[list(p)]) for p in W]
    print(n,'links:',len(W),'networks, really different',np.linalg.matrix_rank(G,tol=1e-9),'| contact = exchange of partners with weight 1/2, largest miss %.0e'%m,'| likeness of two networks = 1/2 for every link beyond one per ring, miss %.0e'%np.abs(G-L).max(),'| even minus odd networks %.0e'%np.linalg.norm(sum(s*v for s,v in zip(sg,W.values()))))
    J=0
    for a in(np.array([[0,1],[1,0]])/2,np.array([[0,-1j],[1j,0]])/2,np.diag([.5,-.5])):J=max(J,max(np.linalg.norm(sum(np.moveaxis(np.tensordot(a,v.reshape((2,)*N),(1,i)),0,i) for i in range(N))) for v in W.values()))
    print('   every network adds up to zero, miss %.0e'%J)

# which halves touch? Three places, each with a half that gives and a half that receives. Three simple answers
n,N=3,6;W={p:net(p) for p in it.permutations(range(3))};B=np.array(list(W.values())).T;Z=np.linalg.svd(B)[0][:,:5]
def law(pairs):return -sum(Z.T@np.array([settle(z,a,b) for z in Z.T]).T for a,b in pairs)
ring=(1,2,0);home=(0,1,2)# a gives to b, b to c, c to a. Or every place to itself
for nm,pairs in(('only halves that are linked',[(i,3+ring[i]) for i in range(3)]),('all givers with all receivers, alike',[(i,3+j) for i in range(3) for j in range(3)]),('the two halves of a place',[(i,3+i) for i in range(3)])):
    H=law(pairs);w,v=np.linalg.eigh(H);s=Z.T@W[ring];d=(s@H@H@s-(s@H@s)**2);low=v[:,abs(w-w[0])<1e-9];print(nm,'| does the ring of three change?','no' if d<1e-12 else 'yes','| lowest state is the ring %.2f, every place by itself %.2f'%(np.linalg.norm(low.T@s)**2,np.linalg.norm(low.T@(Z.T@W[home]))**2),'| how many lowest',low.shape[1])
