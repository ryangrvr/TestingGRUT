"""Halves that together are zero, and contacts between them. Does the order of contacts matter, and what do they make together? For ONE_TWO_THREE.md, section 11. Exact but for rounding, seconds.    python contacts_are_turns.py"""
import numpy as np,itertools as it
def zero(n):# all ways in which n halves add up to nothing, and the contacts, each the exchange of two, seen from there
    d=2**n;S=[np.array(x)/2 for x in([[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]])]
    def at(s,i):return np.kron(np.kron(np.eye(2**i),s),np.eye(2**(n-i-1)))
    T=[sum(at(s,i) for i in range(n)) for s in S];J=sum(t@t for t in T).real;l,U=np.linalg.eigh(J);V=U[:,l<1e-9]
    P={}
    for i,j in it.combinations(range(n),2):
        ix=[sum((b>>(n-1-(j if k==i else i if k==j else k))&1)<<(n-1-k) for k in range(n)) for b in range(d)];E=np.zeros((d,d));E[ix,range(d)]=1;P[i,j]=(V.T@E@V)
    return V.shape[1],P
def grow(gens):# everything that can be reached by doing one, then another, forwards and backwards, in small steps: the directions
    B=[];new=[]
    def add(m):
        v=np.concatenate([m.real.ravel(),m.imag.ravel()]);w=v.copy()
        for b in B:w-=(b@w)*b
        for b in B:w-=(b@w)*b
        if np.linalg.norm(w)>1e-8*max(1,np.linalg.norm(v)):B.append(w/np.linalg.norm(w));new.append(m/np.linalg.norm(m));return True
    for g in gens:add(g)
    i=0
    while i<len(new) and len(new)<700:
        for j in range(i):add(new[i]@new[j]-new[j]@new[i])
        i+=1
    return new
if __name__=='__main__':
    for n in(2,4,6):
        k,P=zero(n);H=[1j*(p-np.trace(p)/k*np.eye(k)) for p in P.values()];H=[h for h in H if np.linalg.norm(h)>1e-9];D=grow(H) if H else []
        q=np.array(list(P.values()));w=max((np.linalg.norm(a@b-b@a) for a in q for b in q));print(f'{n} halves that are zero: {k} way(s), {len(P)} contacts. Largest difference that the order of two contacts makes: {w:.3f}. Directions they reach together: {len(D)}, all turns of {k} states have {k*k-1}')
    k,P=zero(4);a,b=P[0,1],P[1,2];u,v=[1j*(p-np.trace(p)/2*np.eye(2)) for p in(a,b)];w=u@v-v@u;ip=lambda x,y:-np.trace(x@y).real;print('four halves: u=contact 12, v=contact 23, w=the difference of their orders. w along u %.1e, along v %.1e, angle between u and v %.1f degrees'%(ip(w,u),ip(w,v),np.degrees(np.arccos(ip(u,v)/(ip(u,u)*ip(v,v))**.5))))
    print('contact 12 and contact 34 are the same:',np.allclose(P[0,1],P[2,3]),'| all three together, 12+23+13, do nothing:',np.allclose(P[0,1]+P[1,2]+P[0,2],0*P[0,1]))
    # three things exchanged: the smallest number for which the order matters
    for n in(2,3):e=[p for p in it.permutations(range(n)) if sum(x!=i for i,x in enumerate(p))==2];print(n,'things: order of exchanges matters:',any(tuple(p[i] for i in q)!=tuple(q[i] for i in p) for p in e for q in e))
