"""Does self-reference necessarily make another distinction?   python again.py
What has been stated so far is a list. Each entry may say yes or no of every entry, itself included. Cantor 1891: turn over what each says of itself.
The result is a statement about the list that is not in it. Here: from nothing, with 'each is itself' (yes to itself) and nothing else."""
import itertools
import numpy as np
bad=0
for n in range(0,5):                                          # every possible list with up to four entries
    for T in itertools.product((1,-1),repeat=n*n):
        f=np.array(T).reshape(n,n) if n else np.zeros((0,0));d=-np.diag(f);bad+=any((row==d).all() for row in f)
print('lists of up to four that contain their own turned-over statement:',bad,'of',sum(2**(n*n) for n in range(5)))
print('statements about nothing:',len(list(itertools.product((1,-1),repeat=0))))
L=[]
for step in range(6):
    n=len(L);new=[-L[i][i] for i in range(n)]+[1];L=[r+[None] for r in L]+[new];print('step',step+1,': the new one says',' '.join({1:'yes',-1:'no'}[v] for v in new))
r=np.random.default_rng(2);v=r.normal(size=(4000,2))+1j*r.normal(size=(4000,2));v/=np.linalg.norm(v,axis=1)[:,None];X=np.zeros((2,2),complex)
for i,w in enumerate(v,1):
    X+=np.outer(w,w.conj())
    if i in(10,100,1000,4000):print('%5d facts: time %.1f, per fact %.3f'%(i,np.sqrt(np.linalg.det(X).real),np.sqrt(np.linalg.det(X).real)/i))
print('room for facts within reach if space keeps growing at the present final rate: %.1e'%(3.26e122/np.log(2)))
