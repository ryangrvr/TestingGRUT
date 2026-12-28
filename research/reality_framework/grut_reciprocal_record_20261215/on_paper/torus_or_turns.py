"""Four equal tones: a torus or turns? For ONE_TWO_THREE.md, section 7. On a torus the four numbers at a place come in two pairs, each of the same length everywhere, so one of the nine products is always missing. Looked at, not frozen.    python torus_or_turns.py"""
import sys,json;sys.argv=['x','n'];import one_two_three as w;np=w.np;r=w.r;c=w.c
from scipy.optimize import minimize
def nine(A):# the nine products and how strong the weakest is, over the mean of the others. Torus 0, turns 1
    l,U=np.linalg.eigh(np.diag(A.sum(1))-A);x=U[:,1:5];x=x/np.linalg.norm(x,axis=1)[:,None];s=np.linalg.svd((np.einsum('ij,ik->ijk',x,x)-np.eye(4)/4).reshape(len(x),-1),compute_uv=False)[:9];return float(s[-1]/s[:-1].mean()),float(s[-2]/s[:-2].mean())
def torus(a,b,rng,shake=0):
    n=a*b;i=np.arange(n);x=w.World(n,2,1,rng);x.T=np.array([(i//b)*b+(i%b+1)%b,(i+b)%n]);x.set()
    if shake:
        keep=x.cost;x.cost=lambda:0.
        for _ in range(shake):x.swap(1.)
    return x.A
if __name__=='__main__':
    rng=np.random.default_rng(2)
    for nm,f in(('torus 9 by 9',lambda:torus(9,9,rng)),('torus, 20 links changed',lambda:torus(9,9,rng,20)),('torus, 60 links changed',lambda:torus(9,9,rng,60)),('real solid, 80',lambda:c.real('turns',80,4,rng)),('network, 80',lambda:w.o.mixed(c.real('turns',80,4,rng),rng))):
        v=np.array([(*nine(A),c.product(A,4)) for A in(f() for _ in range(6))]);print(nm,'weakest of nine %.2f (%.2f to %.2f), the one before %.2f, exam %.2f'%(v[:,0].mean(),v[:,0].min(),v[:,0].max(),v[:,1].mean(),v[:,2].mean()))
    for f in('one_two_three_runs.json','round_worlds_runs.json'):
        for a in json.load(open(f)):
            if a['alike']==4 and a['places']==80:A=w.net(a) if 'T' in a else r.net(a);v=nine(A);print(f.split('_runs')[0],a['seed'],'weakest of nine %.2f, the one before %.2f, exam %.2f'%(*v,c.product(A,4)))
