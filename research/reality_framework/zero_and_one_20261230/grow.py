"""Can every piece of order grow to eight, and what is outside to it?   python grow.py"""
import io,contextlib,json
from collections import Counter
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    from islands import table,groups,ordered
    from edge import T,turn,M
out={}
for n in(8,16,32,64):
    S=table(n);g8=[set(G) for G in groups(n,3) if ordered(S,G)];c=Counter(sum(set(Q)<=G for G in g8) for Q in groups(n,2));print('%2d parts: pieces of 4 by the number of ordered 8s they lie in: %s'%(n,dict(sorted(c.items()))),flush=True);out[n]={str(a):b for a,b in sorted(c.items())}
# the three islands at the edge: how many of them are separate?
P=[B[1] for B in T];s=P[0]-P[1]+P[2];print('the three partners, with the right signs, add up to nothing: %.0e;  separate ones among the three: %d'%(np.linalg.norm(s),np.linalg.matrix_rank(np.array(P),tol=1e-9)))
R=turn(1)[np.ix_([1,9],[1,9])];F=np.diag([1.,-1]);X=[m.ravel() for m in(np.eye(2),R,R@R,F,F@R,F@R@R)];K=np.array([np.kron(g,np.eye(2))-np.kron(np.eye(2),g.T) for g in(R,F)]).reshape(-1,4)
u,w,v=np.linalg.svd(K);print('masses that respect the turn and the mirror: %d free number(s) for the two, so both weigh the same'%int((w<1e-9).sum()));out['separate']=int(np.linalg.matrix_rank(np.array(P),tol=1e-9))
flip=np.diag([1.]*8+[-1.]*8);from islands import mul
r=np.random.default_rng(1);S=table(16);print('the mirror (all that is outside changes its sign) is a symmetry: %.0e  -> outside x outside = inside, inside x outside = outside'%max(np.linalg.norm(flip@mul(S,a,b)-mul(S,flip@a,flip@b)) for a,b in r.normal(size=(50,2,16))))
json.dump(out,open('grow.json','w'),indent=1)
