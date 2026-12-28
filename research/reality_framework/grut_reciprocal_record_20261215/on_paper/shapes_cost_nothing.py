"""Does the simplest law without names prefer any shape of links? And how well can halves alone say who is linked with whom? For GIVING_AND_RECEIVING.md, sections 3 and 5. Exact, seconds.    python shapes_cost_nothing.py"""
import numpy as np,itertools as it,links_are_zeros as l
n=4;N=8;S=[np.array([[0,1],[1,0]])/2,np.array([[0,-1j],[1j,0]])/2,np.diag([.5,-.5])]
def net(p):
    v=np.zeros(2**N)
    for s in it.product((0,1),repeat=n):
        b=[0]*N;g=1
        for i,x in enumerate(s):b[i]=x;b[n+p[i]]=1-x;g*=-1 if x else 1
        v[int(''.join(map(str,b)),2)]=g*2**(-n/2)
    return v
on=lambda a,i,v:np.moveaxis(np.tensordot(a,v.reshape((2,)*N),(1,i)),0,i).ravel()
D={}
for p in it.permutations(range(n)):
    v=net(p);B=sum(np.linalg.norm(sum(on(s,i,v) for i in range(n)))**2 for s in S);A=sum(np.vdot(v,on(s,i,on(s,n+i,v))).real for s in S for i in range(n));D.setdefault(sum(p[i]==i for i in range(n)),set()).add((round(A,9)+0.,round(B,9)))
print('four places. For every number of places linked to themselves: (A, B) of all networks of links',{k:sorted(v) for k,v in sorted(D.items())})
for m in(2,3,5,10,100,1000):print(m,'possible partners: the best question to the halves names the right one with chance %.3f'%(((1+(m-1)/4)**.5+(m-1)*.75**.5)/m)**2)
