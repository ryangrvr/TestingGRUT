"""Does 'something always stays the same' forbid the second weak force, or only that it is light?   python ranks.py"""
import io,contextlib,json
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):import second as s
G,e,par,X=s.G,s.e,s.par,s.X;E=np.eye(32);out={};i=np.linalg.multi_dot([X[k] for k in s.nine]);rk=lambda R:int(np.linalg.matrix_rank(np.array(R),tol=1e-9))
print('carriers to begin with:',len(G));K=null=s.null(np.concatenate(G));print('states that all of them leave alone:',len(K));out['common']=len(K)
wk=s.comb(s.close([a@b-b@a for a in G for b in G]),np.array([np.concatenate([(m@k-k@m).ravel() for k in s.col]) for m in s.close([a@b-b@a for a in G for b in G])]).T)
Ls=s.comb(wk,np.array([(m@s.P[1]).ravel() for m in wk]).T);Rs=s.comb(wk,np.array([(m@s.P[0]).ravel() for m in wk]).T)
def cas(W):                                                       # normalised so that a pair of states gives 3/4
    q=-sum(m@m for m in W);return q/np.linalg.eigvalsh(q)[-1]*.75
print('both weak forces together have the same size on everything (3/4): %s -> no state escapes them, whatever they weigh'%np.allclose(cas(Ls)+cas(Rs),.75*E))
n=e;Pn=np.outer(n,n)+np.outer(i@n,i@n)
for nm,R in(('the line of the unchanged state',[(g@Pn-Pn@g).ravel() for g in G]),('the unchanged state itself',[g@n for g in G]),('the relation inside / outside alone',[(g@par-par@g).ravel() for g in G])):
    N=s.comb(G,np.array(R).T);left=[k for k in N];onR=rk([(m@s.P[1]).ravel() for m in s.comb(N,np.array([np.concatenate([(m@k-k@m).ravel() for k in s.col]) for m in N]).T)]);sd=s.close([a@b-b@a for a in N for b in N]);ww=[m for m in s.comb(sd,np.array([np.concatenate([(m@k-k@m).ravel() for k in s.col]) for m in sd]).T)]
    print('   %-38s makes heavy %d, leaves %2d; the weak force that is left acts on: %s'%(nm,rk(R),len(N),'the moving half only' if all(abs(m@s.P[1]).max()<1e-9 for m in ww) else 'BOTH halves'));out[nm]=[rk(R),len(N)]
b=-s.Jm@s.B/2 if False else None
ch=[3*x for x in(-1,-1,1/3,1/3)];print('three times (quarks/3 - electrons) of each kind:',[int(round(x)) for x in ch],'-> always odd; so from an even number of matter parts it is always even, and the 1 that would be needed cannot be made');json.dump(out,open('ranks.json','w'),indent=1)
