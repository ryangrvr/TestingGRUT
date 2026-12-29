"""Both laws in one world: the counted quantity, two answers, and matter as loose ends with their hands kept apart, signs and all. How much matter is there? The smallest closed world, six cells. After the scores of HOW_MANY_ANSWERS.md, and no test.  python both_laws.py   writes both_laws.json"""
import os,json,sys,numpy as np
from multiprocessing import Pool
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import own_price as o,itertools as it
H,S=o.world();TRI=[(o.L.index((a,b)),o.L.index((b,c)),o.L.index((a,c))) for a,b,c in it.combinations(range(6),3)]
def part(a):
    rho,seed=a;g=np.random.default_rng(seed);ph=g.uniform(0,2*np.pi,(2500,15));w=np.ones(2500)
    for i,j,k in TRI:w=w*2*np.cos((ph[:,i]+ph[:,j]-ph[:,k])/2)
    if rho<0:return w.mean(),0,1.# no matter: the number of balanced ways
    d=o.deter(H,S,rho,ph);h=.25;e=g.integers(15);q=[]
    for s in(1,-1):p=ph.copy();p[:,e]+=s*h;q.append(o.deter(H,S,rho,p))
    return (d*w).mean(),(-(q[0]+q[1]-2*d)/h**2*w).mean(),d.mean()
if __name__=='__main__':
    O=[]
    with Pool(4) as p:
        for rho in(-1,.5,1.,2.):
            R=np.array(p.map(part,[(rho,900+s) for s in range(60)])).real;m=R.mean(0);J=[(np.delete(R,i,0)).mean(0) for i in range(60)];f=lambda x:(x[2]*120/x[0],x[1]/x[0]);v=np.array([f(x) for x in J]);e=(59*v.var(0))**.5
            if rho<0:print('no matter: ways %.1f, all cases say 120'%m[0]);continue
            r=f(m);O.append(dict(rho=rho,weight_without_matter=float(r[0]),error=float(e[0]),out_of_balance=float(r[1]),error2=float(e[1])));print('rho %.1f'%rho,'histories without matter carry %.3f +- %.3f of the whole; a piece is out of balance (mean square) %.4f +- %.4f'%(r[0],e[0],r[1],e[1]),flush=True)
    json.dump(O,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'both_laws.json'),'w'),indent=1)
