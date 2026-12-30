"""Of three facts and what is between them: what do color and electricity leave alone?   python neutral.py"""
import io,contextlib,json
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):import three as h
from three import tab,vec,jo,null,comb,C,G,Q,col,T0,T
r=np.random.default_rng(3);out={}
def det(v):a,b,c=v[:3];ch,be,af=v[3:11],v[11:19],v[19:27];return a*b*c-a*ch@ch-b*af@af-c*be@be+2*af@np.einsum('i,j,ijk',ch,be,h.M)
F=null(np.vstack(col+[Q]));P=F.T@F;print('left alone by color and electricity: %d numbers; they are: facts %s, between first and second %d, second and third %d, first and third %d'%(len(F),np.round(np.diag(P)[:3],3).tolist(),round(np.trace(P[11:19,11:19])),round(np.trace(P[3:11,3:11])),round(np.trace(P[19:27,19:27]))))
v=(r.normal(size=5)@F);t,z=(v[0]+v[2])/2,(v[0]-v[2])/2;xy=v[19:21];print('volume = (second fact) x (t^2 - x^2 - y^2 - z^2):',np.isclose(det(v),v[1]*(t*t-xy@xy-z*z)));out['numbers']=len(F)
print('closed: asking these about each other gives such numbers again:',all(np.linalg.norm((np.eye(27)-P)@vec(jo(tab(a@F),tab(b@F))))<1e-9 for a,b in r.normal(size=(20,2,5))))
e=np.eye(27);B=np.array([(e[0]+e[2])/2**.5,e[19],e[20],(e[0]-e[2])/2**.5,e[1]]);act=[B@g@B.T for g in T0];rot=[a for a in act if np.linalg.norm(a)>1e-9];rk=np.linalg.matrix_rank(np.array([a.ravel() for a in rot]),tol=1e-8);print('turns that leave color and electricity alone: they move only x, y, z: %s; independent ones: %d; time and the second fact stay: %s'%(max(abs(a[0]).max() for a in rot)<1e-9,rk,max(abs(a[4]).max() for a in rot)<1e-9));out['turns']=int(rk)
# boosts: multiplying by a fact-difference keeps the volume
L=lambda y:np.array([vec(jo(tab(y),tab(x))) for x in np.eye(27)]).T
w=0
for y in B[1:4]:
    for x in r.normal(size=(20,27)):d=1e-5;w=max(w,abs(det(x+d*L(y)@x)-det(x-d*L(y)@x))/2/d)
print('change of speed in x, y, z keeps the volume of all three facts: %.0e; leaves color and electricity alone: %s'%(w,all(abs(L(y)@g-g@L(y)).max()<1e-9 for y in B[1:4] for g in col[:30]+[Q])))
li=np.array([(a@b-b@a).ravel() for i,a in enumerate([L(y) for y in B[1:4]]) for b in [L(y) for y in B[1:4]][:i]]);print('two changes of speed one after the other give a turn: %s'%(np.linalg.matrix_rank(np.vstack([li,[g.ravel() for g in T0]]),tol=1e-8)==len(T0)))
Wk=[g for g in comb(T,np.array([[np.sum(g*k) for k in T0] for g in T]).T)];sp=[g for g in T0 if np.linalg.norm(B@g@B.T)>1e-9];c_=max(abs(a@b-b@a).max() for a in Wk for b in sp);print('the turns that carry electric charge: %d; do they leave space alone: %s'%(len(Wk),c_<1e-9));out['weak leaves space alone']=bool(c_<1e-9);out['charged']=len(Wk)
# without electricity (color alone) and with three-part-free numbers
F9=null(np.vstack(col));print('with color alone it would be %d numbers'%len(F9));json.dump(out,open('neutral.json','w'),indent=1)
