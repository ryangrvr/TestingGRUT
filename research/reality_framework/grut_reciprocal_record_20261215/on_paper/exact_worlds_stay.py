"""How firm is the world of 48 turns, and how firm a circle of 48? For ONE_TWO_THREE.md, section 5. Looked at, not frozen.    python exact_worlds_stay.py     half a minute"""
import sys;sys.argv=['x','n'];import exact_worlds as e;w=e.w;np=w.np;o=w.o
def go(j):
    laws,what,T=j;rng=np.random.default_rng(5)
    if what=='turns':
        G,C=e.classes(e.O48);c0=[x for x in C if len(x)==6 and abs(G[x[0]][0]-.707)<.01][0];half=[]
        [half.append(i) for i in c0 if not any(np.allclose(G[i]*np.array([1,-1,-1,-1]),G[k]) for k in half)];x=e.world([[int(np.argmin(((G-e.mul(g,G[i]))**2).sum(1))) for g in G] for i in half])
    else:x=e.world([(np.arange(48)+s)%48 for s in(1,2,3)])
    x.laws=laws;x.rng=rng;x.E=x.cost();out=[]
    for r_ in range(4):
        for m in range(8000):(x.wander if m%4==0 else x.rename if m%4==2 else x.swap)(T)
        l=w.r.low(x.A);out.append((round(x.E/48,3),l['alike'],l['tones'][:5]))
    return j,out
if __name__=='__main__':
  with o.Pool(4) as p:
    for q in p.imap(go,[(4,'turns',T) for T in(.3,.6,1.2,2.4)]+[(3,'circle',T) for T in(.3,.6,1.2,2.4)]):print(q)
