"""What does a loose end weigh when it moves? For WHAT_AN_END_WEIGHS.md.
python loose_end.py run      the frozen test, two minutes on four cores; writes loose_end_runs.json
python loose_end.py score    once; writes loose_end.json"""
import sys,os,json
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);ARG=list(sys.argv);sys.argv=['s','n'];import steps as s,numpy as np
from scipy import sparse as sp,linalg
from scipy.sparse.linalg import splu,eigsh
from multiprocessing import Pool
P2=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]]);O2=np.zeros((2,2));GA=np.array([np.block([[O2,-1j*p],[1j*p,O2]]) for p in P2]+[np.block([[O2,np.eye(2)],[np.eye(2),O2]])])
class World:# cells without order in a closed box, and the walls between them: size times direction, and how far from middle to middle. Any number of dimensions
    def __init__(o,X,L,r):
        o.X,o.L=X,L;d=o.d=X.shape[1];o.V,o.Z=s.closed_box(X,np.full(d,L),r);o.pair=None;o.shape(1.);assert abs(o.vol.sum()/L**d-1)<1e-9
    def shape(o,N):# the same cutting with the clock, the last direction, stretched by N. Distances for the phase stay in the old clock
        d=o.d;st=np.append(np.ones(d-1),N);Q=(o.X[o.V]+o.Z*o.L)*st;M=Q[:,1:]-Q[:,:1];o.vol=np.abs(np.linalg.det(M))/s.factorial(d);g=np.linalg.inv(M).transpose(0,2,1);g=np.concatenate([-g.sum(1,keepdims=True),g],1);A=-d*o.vol[:,None,None]*g;mid=Q.mean(1)/st
        if o.pair is None:
            F={};P=[]
            for i in range(d+1):
                k=[a for a in range(d+1) if a!=i]
                for c in range(len(o.V)):
                    r=sorted((int(o.V[c,a]),*map(int,o.Z[c,a])) for a in k);b=np.array(r[0][1:]);key=tuple((q[0],*(np.array(q[1:])-b)) for q in r)
                    if key in F:e=F.pop(key);P.append((e[0],e[1],c,i,*(e[2]-b)))
                    else:F[key]=(c,i,b)
            assert not F;o.pair=np.array(P)
        p=o.pair;o.I,o.J=p[:,0],p[:,2];o.A=A[p[:,0],p[:,1]];assert np.allclose(o.A,-A[p[:,2],p[:,3]]);o.D=mid[o.J]+p[:,4:]*o.L-mid[o.I];o.sum()
    def sum(o):a=o.a=np.linalg.norm(o.A,axis=1);o.S=np.zeros(len(o.vol));np.add.at(o.S,o.I,a);np.add.at(o.S,o.J,a)
def put(o,w1,w2,diag):# blocks from cell to cell
    b=w1.shape[1];N=len(o.vol);r=np.arange(b);row=lambda c:(b*c[:,None,None]+r[None,:,None]+0*r[None,None]).ravel();col=lambda c:(b*c[:,None,None]+r[None,None]+0*r[None,:,None]).ravel();return sp.coo_matrix((np.concatenate([w1.ravel(),w2.ravel(),np.repeat(diag,b)]),(np.concatenate([row(o.I),row(o.J),np.arange(b*N)]),np.concatenate([col(o.J),col(o.I),np.arange(b*N)]))),shape=(b*N,b*N)).tocsc()
def one_hand(o):# space only. An end of one handedness goes through a contact by the turn of the contact
    w=-.5j*np.einsum('ca,aij->cij',o.A,P2)/np.sqrt(o.vol[o.I]*o.vol[o.J])[:,None,None];return put(o,w,w.conj().transpose(0,2,1),np.zeros(len(o.vol)))
def pointing(o,q,mu):# spacetime. An end goes through a wall in step with its size, and only if it points that way. mu turns one hand into the other
    G=np.einsum('ca,aij->cij',o.A,GA);one=o.a[:,None,None]*np.eye(4);return put(o,-(one-G)/2*np.exp(1j*(o.D@q))[:,None,None],-(one+G)/2*np.exp(-1j*(o.D@q))[:,None,None],o.S/2+mu*o.vol)
def even(o,q,mu):U=np.kron(o.vol[:,None],np.eye(4)).astype(complex);return np.linalg.inv(U.T@splu(pointing(o,q,mu)).solve(U)/o.vol.sum())# what is left when only the even state is watched
def energies(o,k,mu,guess,W=(.7,.9,1.1,1.3)):# at which an end moves freely with momentum k
    om=guess*np.array(W);M=np.array([even(o,np.append(k,1j*w),mu) for w in om]);c=np.linalg.solve(np.vander(om,4,increasing=True).astype(complex),M.reshape(4,-1)).reshape(4,4,4);O,I=np.zeros((4,4)),np.eye(4);w=linalg.eigvals(np.block([[O,I,O],[O,O,I],[-c[0],-c[1],-c[2]]]),np.block([[I,O,O],[O,I,O],[O,O,c[3]]]));w=w[np.isfinite(w)];return w[np.argsort(abs(w-guess))][:2]
N3=np.array([.6,.64,.48])
def space(m):
    X=np.random.default_rng(m[1]).random((m[0],3));o=World(X,1.,3.2*m[0]**(-1/3));H=one_hand(o);U=np.kron(np.sqrt(o.vol)[:,None],np.eye(2));w=eigsh(H,k=80,sigma=.02,which='LM',return_eigenvectors=False);return dict(places=m[0],seed=m[1],cells=len(o.vol),even_state_costs=float(abs(H@U).max()),levels_below_half_the_first_step=int((abs(w)<np.pi).sum()),wanted=2)
def spacetime(m):
    n,seed=m;L=n**.25;o=World(np.random.default_rng(seed).random((n,4))*L,L,2.6);U=np.kron(np.ones((len(o.vol),1)),np.eye(4));z=np.zeros(4);D0=pointing(o,z,0.);h=sp.diags(np.repeat(o.vol**-.5,4));sv=np.sort(np.linalg.svd((h@D0@h).toarray(),compute_uv=False));R=dict(places=n,seed=seed,cells=len(o.vol),even_state_costs=float(max(abs(D0@U).max(),abs(D0.T@U).max())),states_below_half_the_first_step=int((sv<np.pi/L).sum()),wanted=4,first_step_over_wanted=float(sv[4]*L/2/np.pi))
    R['speed_when_hands_are_not_turned']={k:[float(x) for x in (energies(o,k*N3,0.,k,(.5,.7,1.3,1.5))/k).real] for k in(.1,.05)};R['masses']={}
    for mu in(.05,.025):
        E0=energies(o,np.zeros(3),mu,mu).real.mean();k=mu/3;T=energies(o,k*N3,mu,np.hypot(mu,k)).real.mean()-E0;e=.01;o.shape(1+e);a=energies(o,np.zeros(3),mu,mu).real.mean();o.shape(1-e);b=energies(o,np.zeros(3),mu,mu).real.mean();o.shape(1.);R['masses'][mu]=dict(rest=float(E0/mu),inertial=float((k*k-T*T)/(2*T)/mu),clock=float((a-b)/(2*e)/mu))
    r=np.random.default_rng(seed+10**6);o.A=o.A*r.uniform(.5,1.5,len(o.A))[:,None];o.sum();R['control_rest_without_balance']=float(np.linalg.eigvals(even(o,z,0.)).real.mean());return R
def go(j):return (space if j[0]=='space' else spacetime)(j[1:])
JOBS=[('spacetime',16+i//2,901+i) for i in range(8)]+[('space',125,911+i) for i in range(8)]
def score():
    A=json.load(open(f'{HERE}/loose_end_runs.json'));T=[r for r in A if 'masses' in r];X=[r for r in A if 'masses' not in r];ctl=float(np.median([abs(r['control_rest_without_balance']) for r in T]));nothing=ctl<.05;V={};sp_=max(abs(x-1) for r in T for x in r['speed_when_hands_are_not_turned']['0.05']);cost=max(r['even_state_costs'] for r in A)
    V['a loose end at rest, hands not turned']='nothing is said' if nothing else 'weighs nothing and moves with light' if cost<1e-10 and sp_<1e-3 else 'weighs something' if cost>1e-6 or sp_>1e-2 else 'not decided'
    c=[r['levels_below_half_the_first_step'] for r in X];V['one hand alone']='clean' if max(c)<=2 else 'a crowd of companions' if min(c)>10 else 'not decided';c4=[r['states_below_half_the_first_step'] for r in T];V['both hands, pointing']='no companions' if set(c4)=={4} else 'companions' if min(c4)>4 else 'not decided'
    off={k:{mu:[abs(r['masses'][mu][k]-1) for r in T] for mu in('0.05','0.025')} for k in('rest','inertial','clock')};worst=max(max(v['0.025']) for v in off.values());fall=min(a/b for v in off.values() for a,b in zip(v['0.05'],v['0.025']));V['the three masses']='nothing is said' if nothing else 'agree for light ends' if worst<.03 and fall>=1.7 else 'do not agree' if worst>.1 else 'not decided'
    json.dump(dict(verdict=V,control_weighs=ctl,even_state_costs_at_most=cost,speed_off_at_most=sp_,companions_one_hand=c,states_both_hands=c4,masses_over_the_rate={k:{mu:[float(1-max(x)),float(1-min(x))] for mu,x in v.items()} for k,v in off.items()},errors_fall_by_at_least=fall,for_very_light=[float(f(2*r['masses']['0.025'][k]-r['masses']['0.05'][k] for r in T for k in off)) for f in(min,max)]),open(f'{HERE}/loose_end.json','w'),indent=1);print(open(f'{HERE}/loose_end.json').read())
if __name__=='__main__' and ARG[1]=='run':
    with Pool(4) as p:A=p.map(go,JOBS[::-1],chunksize=1)
    json.dump(A,open(f'{HERE}/loose_end_runs.json','w'),indent=1);print('done',len(A))
if __name__=='__main__' and ARG[1]=='try':print(go(('spacetime',16,5)) if ARG[2]=='t' else go(('space',125,125)))
if __name__=='__main__' and ARG[1]=='score':score()
