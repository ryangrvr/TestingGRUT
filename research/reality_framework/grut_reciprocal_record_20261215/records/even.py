"""How far apart are cells in a round three-sphere built as evenly as possible, against one from random points? No run is read here.
python even.py scratch      half a minute. scratch: a folder that holds reach and reach_120, as made by larger.py"""
import sys,os,numpy as np;from multiprocessing import Pool
OUT=os.path.abspath(sys.argv[1]);sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)));sys.argv=['larger.py',OUT,'none'];import larger as l;from scipy.spatial import ConvexHull;b=l.b
def even(a):# push points apart on the sphere
    m,seed,steps=a;x=np.random.default_rng(seed).normal(size=(m,4));x/=np.linalg.norm(x,axis=1)[:,None]
    for t in range(steps):
        c=ConvexHull(x).simplices;s=np.zeros_like(x);n=x[c].mean(1);n/=np.linalg.norm(n,axis=1)[:,None]
        for j in range(4):np.add.at(s,c[:,j],n)
        x=s/np.linalg.norm(s,axis=1)[:,None]
    c=ConvexHull(x).simplices;return f'{len(c)} '+' '.join(map(str,c.ravel()))+'\n'
with Pool(2) as p:
    for n,m in((2010,320),(4144,640),(8300,1280)):
        o=b.facts(l.read(''.join(b.sphere(m,9000+i) for i in range(16))),n)
        for steps in(1,3,30):
            t=''.join(p.map(even,[(m,50+i,steps) for i in range(4)]));z=l.read(t);f=b.facts(z,n);k=z[:,0].mean();print(n,'steps',steps,'cells',round(k),'places/cell',round(m/k,4),'points less ordinary',round(f['points']-o['points'],1),'crowd',round(f['crowd'],1),flush=True)
