"""Places that cannot be alike: if two exchange their names the sign turns round. For NO_TWO_ALIKE.md. Each place is one thing on the sphere of all turns, with k halves on each side, and all shells up to m are filled. The law knows no names: motion k(k+2)/2, and the handing over of one half of each side, g T.
python no_two_alike.py check    spacing, the frozen lowest state, and the reviewer's prediction, seconds
python no_two_alike.py run      the frozen test; writes no_two_alike_runs.json
python no_two_alike.py score    once; writes no_two_alike.json"""
import sys,os,json,math,itertools as it,time
import numpy as np
from scipy.sparse import csr_matrix,diags,vstack
from scipy.sparse.linalg import expm_multiply
HERE=os.path.dirname(os.path.abspath(__file__));ARG=list(sys.argv);SHELL=lambda m:sum((k+1)**2 for k in range(m+1))
def orbitals(top):return [(k,p,q) for k in range(top+1) for p in range(k+1) for q in range(k+1)]# k halves on each side, p of the giving and q of the receiving ones up
def raising(top):# the four numbers of a turn, x0 to x3: the part that adds one half on each side. The rest of each is the adjoint of it
    O=orbitals(top);ix={o:i for i,o in enumerate(O)};A={}
    for s in(0,1):
        for t in(0,1):
            M=np.zeros((len(O),)*2,complex)
            for (k,p,q),j in ix.items():
                if k<top:M[ix[k+1,p+(s==0),q+(t==0)],j]=math.sqrt((p+1 if s==0 else k-p+1)*(q+1 if t==0 else k-q+1)/((k+1)*(k+2)))
            A[s,t]=M
    return O,[(A[0,0]+A[1,1])/2,(A[0,0]-A[1,1])/2j,(A[0,1]-A[1,0])/2,(A[0,1]+A[1,0])/2j]
class Sector:# all ways in which N places, no two alike, have q halves a side more than the least
    def __init__(w,m,q,O):
        w.m,w.q=m,q;w.sea=frozenset(i for i,o in enumerate(O) if o[0]<=m);sh=[o[0] for o in O];L=[()]if q==0 else []
        if q>=1:L+=[((h,),(p,)) for h in w.sea for p in range(len(O)) if sh[p]>m and sh[p]-sh[h]==q]
        if q==2:hs=[h for h in w.sea if sh[h]==m];ps=[p for p in range(len(O)) if sh[p]==m+1];L+=[(a,b) for a in it.combinations(sorted(hs),2) for b in it.combinations(ps,2)]
        w.L=[tuple(sorted((w.sea-set(x[0]))|set(x[1]))) if x else tuple(sorted(w.sea)) for x in L];w.pairs=np.array([len(x[0]) if x else 0 for x in L]);w.ix={y:i for i,y in enumerate(w.L)};w.K=np.array([sum(sh[i] for i in y) for y in w.L]);w.E=np.array([sum(sh[i]*(sh[i]+2) for i in y)/2. for y in w.L]);w.own=np.array([sum(sh[i]/(2.*(sh[i]+1)) for i in y) for y in w.L])
def lower(w,v,R):# the sum over all places of taking one half off each side, from sector w to sector v
    N=R.conj().T;J=[np.nonzero(abs(N[:,a])>1e-14)[0] for a in range(len(N))];r,c,x=[],[],[]
    for j,y in enumerate(w.L):
        has=set(y)
        for pos,a in enumerate(y):
            for b in J[a]:
                b=int(b)
                if b not in has:
                    z=y[:pos]+y[pos+1:];at=int(np.searchsorted(z,b));z=z[:at]+(b,)+z[at:];i=v.ix.get(z)
                    if i is not None:r.append(i);c.append(j);x.append((-1)**(pos-at)*N[b,a])
    return csr_matrix((x,(r,c)),(len(v.L),len(w.L)))
def hand_over(m,q):# T in the sector with q more, as a sum of four collective pieces minus what each place does with itself
    O,R=raising(m+q+1);w,v=Sector(m,q,O),Sector(m,q-1,O);D=[lower(w,v,r) for r in R];return w,D,lambda y:sum(d.conj().T@(d@y) for d in D)-(w.own*y.T).T
def pushed(w,R):# the filled world, in which a push at one spot has given one place two halves a side more: the part of (x0)^2 that adds two, summed over all places
    S=R[0]@R[0];y=np.zeros(len(w.L),complex);sea=tuple(sorted(w.sea))
    for pos,a in enumerate(sea):
        for b in np.nonzero(abs(S[:,a])>1e-14)[0]:
            if int(b) not in w.sea:
                z=sea[:pos]+sea[pos+1:];at=int(np.searchsorted(z,b));y[w.ix[z[:at]+(int(b),)+z[at:]]]+=(-1)**(pos-at)*S[b,a]
    return y/np.linalg.norm(y)
TIMES=np.linspace(0,12,61)
def passed(j):# how often has a second place been set in motion? Pairs of raised places, over time. And does the motion alone ever do it
    m,g=j;t0=time.time();O,R=raising(m+3);w,D,T=hand_over(m,2);y=pushed(w,R);e=w.E-w.E.min();from scipy.sparse.linalg import LinearOperator;H=LinearOperator((len(w.L),)*2,matvec=lambda x:e*x.ravel()+g*T(x.ravel()),matmat=lambda x:(e*x.T).T+g*T(x),dtype=complex,rmatvec=lambda x:e*x.ravel()+g*T(x.ravel()));tr=float(e.sum()+g*(sum((abs(d.data)**2).sum() for d in D)-w.own.sum()))
    A=-1j*H;Y=[y];dt=TIMES[1]
    B=vstack(D);K=diags(e-g*w.own)+g*(B.conj().T@B) if len(w.L)<5000 else None
    for _ in TIMES[1:]:Y.append(expm_multiply(-1j*dt*K,Y[-1]) if K is not None else expm_multiply(A,Y[-1]*1.,start=0,stop=dt,num=2,endpoint=True,traceA=-1j*tr)[-1])
    p=np.array([(abs(x[w.pairs==2])**2).sum() for x in Y]);return dict(shells=m,places=SHELL(m),g=g,states=len(w.L),second_place_moves=p.round(6).tolist(),largest=float(p.max()),mean=float(p[20:].mean()),seconds=time.time()-t0)
def where(m,n=40000):# T can only pass something on through the four collective pieces. How is what they pass spread over the sphere? The strength at the spot y for a piece in the direction c, over the mean; and what the four nearest places of the giver get, at best
    import io,contextlib
    with contextlib.redirect_stdout(io.StringIO()):sys.argv=['x','n'];import hold_its_where as h
    O,R=raising(m+1);a=[i for i,o in enumerate(O) if o[0]==m];b=[i for i,o in enumerate(O) if o[0]==m+1];M=R[0][np.ix_(b,a)];f=lambda y:math.sqrt(m+2)*h.kind(m+1,y).ravel()@M.conj()# strength of the raised place found at y, over all places that can be raised
    s=lambda c:float((abs(f(np.array([c,0,0,math.sqrt(1-c*c)])))**2).sum());A=[s(c) for c in(1.,.7,.3,0.,-1.)];t=np.linspace(0,math.pi,4001);v=np.interp(np.cos(t)**2,[0,1],[A[3],A[0]]);mean=float((v*np.sin(t)**2).sum()/(np.sin(t)**2).sum());N=SHELL(m);vol=np.cumsum(np.sin(t)**2)/(np.sin(t)**2).sum();cap=vol<=min(1,4/N);best=max(A)/mean
    return dict(shells=m,places=N,strength_over_mean=[round(x/mean,4) for x in A],straight_in_square_of_c=abs(A[1]-(A[3]+.49*(A[0]-A[3])))<1e-9,four_nearest_at_most=min(1.,4/N*best),even=4/N)
if __name__=='__main__' and ARG[1]=='check':
    O,R=raising(6);X=[r+r.conj().T for r in R];low=[i for i,o in enumerate(O) if o[0]<=4];s=sum(x@x for x in X)[np.ix_(low,low)];print('the four numbers of a turn: squares add up to one, miss %.0e'%np.abs(s-np.eye(len(low))).max(),'| any order, miss %.0e'%max(np.abs((a@b-b@a)[np.ix_(low,low)]).max() for a in X for b in X))
    sys.argv=['x','n'];import io,contextlib,moving_neighbours as v
    with contextlib.redirect_stdout(io.StringIO()):import hold_its_where as h
    rng=np.random.default_rng(0);r=lambda:(lambda z:z/np.linalg.norm(z))(rng.normal(size=4));orb=lambda m,x:np.concatenate([math.sqrt(k+1)*h.kind(k,x).ravel() for k in range(m+1)])
    for m in(1,2,6,9):
        w=0
        for _ in range(40):x,y=r(),r();a,b=orb(m,x),orb(m,y);n=SHELL(m);pair=(np.vdot(a,a).real*np.vdot(b,b).real-abs(np.vdot(a,b))**2)/n**2;w=max(w,abs(pair-1+np.interp(x@y,v.C,v.cost(m)[0])))
        print(m,'filled shells,',SHELL(m),'places: chance of two at x and y against 1 - (the cost put in by hand before), largest miss %.0e'%w)
    for m in(1,2,3):
        w,D,T=hand_over(m,1);M=T(np.eye(len(w.L)));e=np.linalg.eigvalsh(M);g=e.max()-np.sort(e)[0];print(m,SHELL(m),'places, one more than the least: states',len(w.L),'| different values of the hand-over',[(round(float(x),6),int((abs(e-x)<1e-8).sum())) for x in sorted(set(e.round(8)))],'| predicted gap',(m+1)*(m+2)/8,'| states with the least stock',len(Sector(m,0,orbitals(m+1)).L))
JOBS=[(4,1.),(3,1.),(4,0.),(3,0.)]
if __name__=='__main__' and ARG[1]=='run':
    from multiprocessing import Pool
    with Pool(4) as p:A=p.map(passed,JOBS,chunksize=1)
    json.dump(dict(passed=A,where=[where(m) for m in(1,2,3,4,6,9)]),open(f'{HERE}/no_two_alike_runs.json','w'),indent=1);print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':
    A=json.load(open(f'{HERE}/no_two_alike_runs.json'));G=[a['largest'] for a in A['passed'] if a['g']];Z=[a['largest'] for a in A['passed'] if not a['g']];V=dict(a_second_place_is_set_in_motion='yes' if min(G)>=.2 and max(Z)<1e-9 else 'no' if max(G)<.05 else 'not decided')
    json.dump(dict(verdicts=V,largest={str(a['places']):[a['g'],a['largest'],a['mean']] for a in A['passed'] if a['g']},motion_alone=Z,who_gets_it=A['where']),open(f'{HERE}/no_two_alike.json','w'),indent=1);print(V);[print({k:v for k,v in a.items() if k!='second_place_moves'}) for a in A['passed']];[print(w) for w in A['where']]
if __name__=='__main__' and ARG[1]=='pilot':
    for j in((1,0.),(1,1.),(1,-1.),(2,1.),(2,-1.)):r=passed(j);print({k:(v if k!='second_place_moves' else [round(x,3) for x in v[::6]]) for k,v in r.items()},flush=True)
    for m in(1,2,3):print(where(m))
