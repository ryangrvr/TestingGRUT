"""How many copies of the Higgs relation tie three families together, by our own rule?   python shake_copies.py"""
import numpy as np
from islands_table import table
n=16;S=table(n);k=np.arange(n);X=[]
for a in range(1,9):l=np.zeros((n,n));l[a^k,k]=S[a];X.append(np.block([[np.zeros((n,n)),-l.T],[l,np.zeros((n,n))]]))      # changes of the fourth look: eight inner ones and the outer one, which is the difference inside / outside
F=3;rng=np.random.default_rng(0);one=[np.kron(np.eye(F),x) for x in X]
# all that one gets by doing changes one after the other, three families being three copies on which each change acts alike: which family tables M occur in it?
A=[np.eye(F*2*n)];
for _ in range(60):
    w=rng.integers(0,8,rng.integers(1,9));m=np.eye(F*2*n)
    for i in w:m=m@one[i]
    A.append(m)
T=[]
for m in A:
    b=m.reshape(F,2*n,F,2*n);T+= [b[:,i,:,j] for i,j in zip(rng.integers(0,2*n,40),rng.integers(0,2*n,40))]
r1=np.linalg.matrix_rank(np.array([t.ravel() for t in T]),tol=1e-9);print('changes act alike on all families: family tables that occur:',r1,'-> copies of the Higgs relation:',r1)
print('if one allows every tie between any two families: %d for each kind, and no rule of ours says which of them there are'%(F*F))
