"""Halves that together are zero, and a law that does not know them by name. How many such laws are there? For WHAT_A_LINK_IS.md, section 5. A law is any quantum rule at all, with two, three or all halves at once. Exact but for rounding, seconds.    python no_names.py"""
import numpy as np,itertools as it
def zero(N):# a basis of the ways to be zero, made of links that do not cross, and the exchange of two halves there
    def nets(r):
        if not r:yield ()
        for i in range(1,len(r),2):
            for a in nets(r[1:i]):
                for b in nets(r[i+1:]):yield ((r[0],r[i]),)+a+b
    B=[]
    for e in nets(tuple(range(N))):
        v=np.zeros((2,)*N)
        for s in it.product((0,1),repeat=len(e)):
            ix=[0]*N;g=1
            for (i,j),x in zip(e,s):ix[i],ix[j]=x,1-x;g*=1-2*x
            v[tuple(ix)]=g
        B.append(v.ravel())
    V=np.linalg.qr(np.array(B).T)[0];return V,lambda p:V.T@np.array([np.transpose(c.reshape((2,)*N),p).ravel() for c in V.T]).T
def laws(G):# all rules that stay the same under these changes of name: how many independent ones
    d=len(G[0]);M=np.vstack([np.kron(g,np.eye(d))-np.kron(np.eye(d),g.T) for g in G]);return d*d-np.linalg.matrix_rank(M,tol=1e-8)
def can(G,N,size,P):# do these laws agree with each other in any order, and can one of them change how settled two halves of a place are?
    d=len(G[0]);M=np.vstack([np.kron(g,np.eye(d))-np.kron(np.eye(d),g.T) for g in G]);u,s,v=np.linalg.svd(M);L=[x.reshape(d,d) for x in v[(s>1e-8).sum():]];p=list(range(N));p[0],p[1]=1,0;W=P(p);return max(np.abs(a@b-b@a).max() for a in L for b in L)>1e-8,max(np.abs(a@W-W@a).max() for a in L)>1e-8
def names(N,size):# generators of the changes of name: within a place, and of whole places
    out=[]
    def sw(a,b):p=list(range(N));p[a],p[b]=b,a;return p
    if size==0:return [sw(i,i+1) for i in range(N-1)]
    for q in range(N//size):out+=[sw(q*size+i,q*size+i+1) for i in range(size-1)]
    for q in range(N//size-1):p=list(range(N));p[q*size:(q+2)*size]=list(range((q+1)*size,(q+2)*size))+list(range(q*size,(q+1)*size));out.append(p)
    return out
if __name__=='__main__':
    for N in(4,6,8):
        V,P=zero(N);print(N,'halves,',V.shape[1],'ways to be zero | laws that know no half by name:',laws([P(p) for p in names(N,0)]),'(1 is the law under which nothing happens)')
        for s in range(2,N):
            if N%s==0 and N//s>1:G=[P(p) for p in names(N,s)];a,b=can(G,N,s,P);print(f'      in {N//s} places of {s}, and no place has a name either:',laws(G),'| does the order of two such laws ever matter?','yes' if a else 'no','| can two halves of one place change how settled they are?','yes' if b else 'no')
    print('now each place has halves that give and halves that receive. The law knows the two kinds apart, and nothing else')
    for places,k in((2,1),(3,1),(4,1),(2,2)):# k of each kind in every place
        N=2*k*places;V,P=zero(N);G=[]
        def sw(a,b):p=list(range(N));p[a],p[b]=b,a;return p
        for q in range(places):
            for i in range(k-1):G+=[sw(2*k*q+i,2*k*q+i+1),sw(2*k*q+k+i,2*k*q+k+i+1)]
        for q in range(places-1):p=list(range(N));p[2*k*q:2*k*(q+2)]=list(range(2*k*(q+1),2*k*(q+2)))+list(range(2*k*q,2*k*(q+1)));G.append(p)
        d=V.shape[1];M=np.vstack([np.kron(g,np.eye(d))-np.kron(np.eye(d),g.T) for g in map(P,G)]);u,s,v=np.linalg.svd(M);L=[x.reshape(d,d) for x in v[(s>1e-8).sum():]];L=[x+x.T for x in L]+[x-x.T for x in L];p=list(range(N));p[0],p[k]=k,0;W=P(p)
        print(f'      {places} places with {k} of each kind: {d} ways to be zero, laws',int((s<=1e-8).sum()),'| does the order of two such laws ever matter?','yes' if max(np.abs(a@b-b@a).max() for a in L for b in L)>1e-8 else 'no','| can a place change how settled it is within itself?','yes' if max(np.abs(a@W-W@a).max() for a in L)>1e-8 else 'no')
