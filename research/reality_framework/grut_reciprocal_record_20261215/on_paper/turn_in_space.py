"""For COME_AND_GO.md, section 5: the same two questions when every contact carries the smallest turn in space.    python turn_in_space.py      seconds; writes turn_in_space.json"""
import os,json
import numpy as np
from itertools import combinations
from collections import Counter
HERE=os.path.dirname(os.path.abspath(__file__));E=np.array([[0,1],[-1,0]])/2**.5;P=[np.array([[0,1],[1,0]])/2,np.array([[0,-1j],[1j,0]])/2,np.array([[1,0],[0,-1]])/2]
def balanced(n):# all states of n smallest turns that add up to nothing
    J=[sum(np.kron(np.kron(np.eye(2**i),p),np.eye(2**(n-1-i))) for i in range(n)) for p in P];w,v=np.linalg.eigh(sum(j@j for j in J));return v[:,w<1e-9]
C=balanced(4);W=lambda q:[tuple(sorted(q[:j]+q[j+1:])) for j in range(4)]
def seen(cells):# every state the cells can have, as it looks from outside: contacts inside are closed, what stands on the outer walls is kept
    cells=[tuple(sorted(q)) for q in cells];m=Counter(t for q in cells for t in W(q));outer=sorted(t for t in m if m[t]==1);inner=[t for t in m if m[t]==2];L={};nxt=iter('abcdefghijklmnopqrstuvwxyzABCDEFGH');term=[];ops=[]
    for q in cells:
        s=''
        for t in W(q):
            c=next(nxt);L.setdefault(t,[]).append(c);s+=c
        a=next(nxt);term.append(s+a);ops.append(C.reshape(2,2,2,2,-1))
    for t in inner:term.append(''.join(L[t]));ops.append(E)
    out=''.join(L[t][0] for t in outer)+''.join(x[-1] for x in term[:len(cells)]);return np.einsum(','.join(term)+'->'+out,*ops,optimize=True).reshape(2**len(outer),-1),outer
def span(M):u,s,_=np.linalg.svd(M,full_matrices=False);return u[:,s>1e-9]
R={'ways a cell can balance':C.shape[1]}
for a,b,old,new in(('one cell to four','four to one',[(0,1,2,3)],[(4,1,2,3),(0,4,2,3),(0,1,4,3),(0,1,2,4)]),('two to three','three to two',[(0,1,2,3),(0,1,2,4)],[(3,4,0,1),(3,4,1,2),(3,4,0,2)])):
    A,o1=seen(old);B,o2=seen(new);assert o1==o2;a1=span(A);b1=span(B);s=np.linalg.svd(b1.conj().T@a1,compute_uv=False);R[a]=dict(states_inside_before=A.shape[1],states_inside_after=B.shape[1],seen_from_outside_before=a1.shape[1],seen_from_outside_after=b1.shape[1],all_there_can_be=balanced(len(o1)).shape[1],of_those_before_kept=int((s>1-1e-9).sum()),overlaps=[round(float(x),4) for x in s])
json.dump(R,open(f'{HERE}/turn_in_space.json','w'),indent=1);print(json.dumps(R,indent=1))
