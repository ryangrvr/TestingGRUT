"""Worlds grown from fourteen places under the law for places and pairs. For SOUND_OF_ZERO.md, section 6. Looked at, not frozen.    python round_worlds_grown.py     under a minute"""
import sys;sys.argv=['x','n'];import round_worlds as r;np=r.np;c=r.c;o=r.o;c.World=r.World
def go(j):
    name,seed=j;rng=np.random.default_rng(seed);w=c.start(name,4,rng);w.pairs=True;w.E=w.cost()
    while w.n<80:
        w.grow(rng)
        for k in range(250):(w.wander if k%4==0 else w.move)(.1*(1-.8*k/250),rng)
    for k in range(15000):(w.wander if k%4==0 else w.move)(.05,rng)
    l,U=np.linalg.eigh(np.diag(w.A.sum(1))-w.A);x=U[:,1]/abs(U[:,1]).max();h=x>0;return name,seed,'lowest over next %.2f'%(l[1]/l[2]),'places in the halves %d %d'%(h.sum(),(~h).sum()),'links between the halves %d of %d'%(sum(h[a]!=h[b] for a,b in w.L),len(w.L)),'places near the middle, below 0.4 of the largest %.2f, on an even stick 0.26'%(abs(x)<.4).mean(),'steps %.2f'%o.hops(w.A)
if __name__=='__main__':
    with o.Pool(4) as p:
        for q in p.imap(go,[(a,s) for s in(1,2) for a in('no list','turns')]):print(*q,sep=' | ',flush=True)
