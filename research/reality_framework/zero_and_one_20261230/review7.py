"""Three claims of the reviewer, checked: twelve or thirteen carriers, what an interference shows, and how much of our space the real history fills.   python review7.py"""
import io,contextlib
import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm
with contextlib.redirect_stdout(io.StringIO()):
    import second as s
X=s.X[:9];i=np.linalg.multi_dot(X);G=s.close(list(s.ten)+[X[k] for k in(0,1,8)]);cand=[np.eye(32)[p] for p in range(32)]+[np.eye(32)[p]+z*np.eye(32)[q] for p in range(32) for q in range(p) for z in(1,-1)]
v=max(cand,key=lambda e:len(s.keep(G,e)));v=v/np.linalg.norm(v);P=lambda v:np.outer(v,v)+np.outer(i@v,i@v);r=np.random.default_rng(0)
print('1. carriers that keep the sign %d; most that leave a state exactly as it is: %d; most that leave it as it is up to a common turn: %d'%(len(G),len(s.keep(G,v)),max(len(s.commuting(G,P(c/np.linalg.norm(c)))) for c in cand if abs(P(c/np.linalg.norm(c))@P(c/np.linalg.norm(c))-P(c/np.linalg.norm(c))).max()<1e-9)))
ray=s.commuting(G,P(v));fix=s.keep(G,v);F=np.array([m.ravel() for m in fix]).T;ex=max(ray,key=lambda m:np.linalg.norm(m.ravel()-F@np.linalg.lstsq(F,m.ravel(),rcond=None)[0]));ex=ex-(F@np.linalg.lstsq(F,ex.ravel(),rcond=None)[0]).reshape(32,32);w=abs((i@v)@(ex@v));print('   the thirteenth turns the state itself round by its common i: %s'%(np.allclose(ex@v,((i@v)@(ex@v))*(i@v))))
print('2. the state sent along two ways and brought together again: seen alone / seen in the comparison, for a turn by 0, 1/4, 1/2 of a circle:',[(round(float(np.linalg.norm(P(expm(t*i)@v)-P(v))),12),round(float(np.linalg.norm(v-expm(t*i)@v)**2/4),3)) for t in(0,np.pi/2,np.pi)])
Om,Or,k=.30,9e-5,.0031;OL=1+k-Om-Or;d=np.sqrt(k)*(quad(lambda a:1/np.sqrt(Or+Om*a-k*a*a+OL*a**4),0,1)[0]+quad(lambda a:1/np.sqrt(Or+Om*a-k*a*a+OL*a**4),1,np.inf)[0]);print('3. from the hot beginning to the end of time the real history fills %.4f of the %.4f that our empty space has: %.0f in 100; from the textbook, at most %.4f'%(d,np.pi,100*d/np.pi,2*np.pi*63/1600))
