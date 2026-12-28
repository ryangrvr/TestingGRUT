"""What can a place hold that has k giving and k receiving halves, those of each side all alike? For GIVING_AND_RECEIVING.md, section 8. Exact, seconds.    python hold_its_where.py
A turn x is a unit list of four numbers. The state 'here is the turn x' with sharpness m is built from the kinds 0 to m, each as often as it has ways to be told. How well can two turns be told apart?"""
import numpy as np
from math import comb
def spin(j):n=int(2*j+1);m=j-np.arange(n);P=np.diag(np.sqrt(j*(j+1)-m[1:]*(m[1:]+1)),1);return (P+P.T)/2,(P-P.T)/2j,np.diag(m)+0j
from scipy.linalg import expm
def kind(k,x):# the kind k of the turn x: how k halves, all alike, are turned by it
    t=2*np.arccos(np.clip(x[0],-1,1));u=np.array(x[1:]);l=np.linalg.norm(u);u=u/l if l>1e-12 else np.array([0,0,1.]);return expm(-1j*t*sum(a*b for a,b in zip(u,spin(k/2))))
def here(m,x):return np.concatenate([np.sqrt(k+1)*kind(k,x).ravel() for k in range(m+1)])/np.sqrt(sum((k+1)**2 for k in range(m+1)))
rng=np.random.default_rng(1);r=lambda:(lambda v:v/np.linalg.norm(v))(rng.normal(size=4))
print('k giving and k receiving halves: ways',[(k+1)**2 for k in range(7)],'| all numbers of halves up to m:',[sum((k+1)**2 for k in range(m+1)) for m in range(7)])
# k=1 is our place: settled is the turn that does nothing, and the overlap with a turn x is its first number
q=2**-.5;eps=np.array([[0,1],[-1,0]]);sett=np.array([0,q,-q,0]);w=0
for _ in range(50):
    x=r();v=np.kron(kind(1,x),np.eye(2))@sett;w=max(w,abs(abs(np.vdot(sett,v))-abs(x[0])))
print('one giving and one receiving half: the four states are the four numbers of a turn, miss %.0e'%w)
D=lambda m,t:sum((k+1)*np.sin((k+1)*t)/np.sin(t) for k in range(m+1))/sum((k+1)**2 for k in range(m+1));z=0
for m in(1,3,6):
    for _ in range(20):x,y=r(),r();z=max(z,abs(np.vdot(here(m,x),here(m,y)).real-D(m,np.arccos(np.clip(x@y,-1,1)))))
print('likeness of two wheres depends only on the turn between them, miss %.0e'%z)
t=np.linspace(1e-4,np.pi/2,20000)
for m in(1,2,4,6,12):print('up to',m,'halves a side: a where is as wide as',round(float(np.degrees(2*t[np.argmax(D(m,t)<.5)])),0),'degrees across the sphere of turns, and',sum((k+1)**2 for k in range(m+1)),'of them can be told apart')
