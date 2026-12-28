"""Places with one half that gives and one that receives, together zero, under the simplest law that knows no names: H = alpha A + (b/n) B. A is how unsettled each place is in itself, B how far all givers together are from zero. For GIVING_AND_RECEIVING.md.
python giving_and_receiving.py check    the shortcut and the conserved names against brute force, seconds
python giving_and_receiving.py run      the frozen tests; writes giving_and_receiving_runs.json
python giving_and_receiving.py score    once; writes giving_and_receiving.json"""
import sys,os,json,math,itertools as it,time
import numpy as np
from scipy.sparse import csr_matrix,diags
HERE=os.path.dirname(os.path.abspath(__file__));ARG=list(sys.argv)
q=2**-.5;W=np.array([[0,q,-q,0],[1,0,0,0],[0,q,q,0],[0,0,0,1.]])# settled, unsettled with +1, 0, -1. Columns: giver and receiver up-up, up-down, down-up, down-down
sp=np.array([[0,1.],[0,0]]);sz=np.diag([.5,-.5]);one=np.eye(2);up=lambda a:W@a@W.T
GZ,GP,RZ,RP=up(np.kron(sz,one)),up(np.kron(sp,one)),up(np.kron(one,sz)),up(np.kron(one,sp));M1=np.array([0,1,0,-1]);K1=np.diag([0.,1,1,1])
def short(n):# the unprobed motion from all places settled: k unsettled, k even
    k=np.arange(0,n+1,2);A=k-.75*n;B=np.diag((2*k*(n-k)+3*n-2*k)/4.);u=k[:-1];o=.25*np.sqrt((u+2.)*(u+3)*(n-u)*(n-u-1));return A,B+np.diag(o,1)+np.diag(o,-1)
class Zero:# e places with a name, and m places without. The state of those m stays the same if they change places, always
    def __init__(w,e,m):
        w.e,w.m,w.n=e,m,e+m;w.S={}
        for M in(-1,0,1):
            L=[];X=[(x,sum(M1[i] for i in x)) for x in it.product(range(4),repeat=e)]
            for a in range(m+1):
                for z in range(m+1-a):
                    for c in range(m+1-a-z):
                        for x,s in X:
                            if s+a-c==M:L.append(x+(m-a-z-c,a,z,c))
            w.S[M]={y:i for i,y in enumerate(L)}
        w.d=len(w.S[0]);Z=w.sum(GZ,0,0);P=w.sum(GP,0,1);w.B=(P.T@P+Z@Z+Z).tocsr();w.k=np.array([sum(i>0 for i in y[:e])+sum(y[e+1:]) for y in w.S[0]],float)
    def at(w,T,i,M,N):# something done to the named place i
        r,c,v=[],[],[]
        for y,j in w.S[M].items():
            for a in range(4):
                if T[a,y[i]]:
                    z=y[:i]+(a,)+y[i+1:]
                    if z in w.S[N]:r.append(w.S[N][z]);c.append(j);v.append(T[a,y[i]])
        return csr_matrix((v,(r,c)),(len(w.S[N]),len(w.S[M])))
    def rest(w,T,M,N):# the same done to all places without a name, summed
        r,c,v=[],[],[];e=w.e
        for y,j in w.S[M].items():
            f=y[e:]
            for b in range(4):
                if f[b]:
                    for a in range(4):
                        if T[a,b]:
                            g=list(f);x=T[a,b]*math.sqrt(g[b]);g[b]-=1;x*=math.sqrt(g[a]+1);g[a]+=1;z=y[:e]+tuple(g)
                            if z in w.S[N]:r.append(w.S[N][z]);c.append(j);v.append(x)
        return csr_matrix((v,(r,c)),(len(w.S[N]),len(w.S[M])))
    def sum(w,T,M,N):return w.rest(T,M,N)+sum(w.at(T,i,M,N) for i in range(w.e))
    def H(w,al,b):return al*diags(w.k-.75*w.n)+b/w.n*w.B
    def state(w,f):# named places in the state f (a dictionary), all others settled
        x=np.zeros(w.d,complex)
        for y,v in f.items():x[w.S[0][y+(w.m,0,0,0)]]=v
        return x/np.linalg.norm(x)
def line(H,x,most=260):# all that the motion ever reaches from x: a small space, found exactly. Then every later time is as easy as any other
    Q=[x/np.linalg.norm(x)];a,b=[],[]
    while 1:
        y=H@Q[-1];a.append(float(np.vdot(Q[-1],y).real));F=np.array(Q)
        for _ in range(2):y=y-F.T@(F.conj()@y)
        r=np.linalg.norm(y)
        if r<1e-6*max(1.,abs(np.array(a)).max(),max(b,default=0.)) or len(Q)>=most:break
        b.append(r);Q.append(y/r)
    w,v=np.linalg.eigh(np.diag(a)+np.diag(b,1)+np.diag(b,-1));N=np.linalg.norm(x);F=np.array(Q).T@v;c=v[0]*N;return lambda t:F@(np.exp(-1j*w*t)*c),len(Q)
TT={(1,3):1,(3,1):1,(2,2):-1}# two unsettled places that are zero together
r3=3**-.5
def bound(w,i,j):# the question put to two named places: are both unsettled and together zero?
    r,c,x=[],[],[]
    for y,a in w.S[0].items():
        s=TT.get((y[i],y[j]))
        if s:
            for (p,k),u in TT.items():z=list(y);z[i],z[j]=p,k;r.append(w.S[0][tuple(z)]);c.append(a);x.append(s*u/3)
    return csr_matrix((x,(r,c)),(w.d,w.d))
def change(w,i,j):# two named places change names
    c=[]
    for y in w.S[0]:z=list(y);z[i],z[j]=z[j],z[i];c.append(w.S[0][tuple(z)])
    return csr_matrix((np.ones(w.d),(c,range(w.d))),(w.d,w.d))
def ring(e):# named places linked in a ring: the giving half of each with the receiving half of the next. Seen as settled and unsettled places
    v=np.zeros((2,)*(2*e))
    for s in it.product((0,1),repeat=e):
        ix=[0]*(2*e);g=1.
        for i,x in enumerate(s):ix[2*i]=x;ix[2*((i+1)%e)+1]=1-x;g*=(1-2*x)*q
        v[tuple(ix)]=g
    v=v.reshape((4,)*e)
    for i in range(e):v=np.moveaxis(np.tensordot(W,v,(1,i)),0,i)
    return {y:v[y] for y in it.product(range(4),repeat=e) if abs(v[y])>1e-12}
EARLY,LATE=np.linspace(.2,20,60),np.linspace(100,200,120)
def answers(w,H,z):# place 1 is turned a little by its giving half. How strongly do the others answer, early and late? The last entry is an average place without a name
    a,_=line(H,z);c,_=line(H,w.at(GZ,0,0,0)@z);O=[[w.at(T,i,0,0) for T in(GZ,RZ)] for i in range(1,w.e)]+[[w.rest(T,0,0)/w.m for T in(GZ,RZ)]];out=[]
    for L in(EARLY,LATE):
        s=0.
        for t in L:x,y=a(t),c(t);s=s+np.array([sum((2*np.vdot(x,o@y).imag)**2 for o in p) for p in O])
        out.append(np.sqrt(s/len(L)).tolist())
    return out,a
def writes(j):# two messages between places 1 and 2, the same blank receiver 3. In the first kind the two differ only in the motion, in the second also in what the law keeps for ever
    _,b,n=j;w=Zero(3,n-3);H=w.H(1.,b);T=np.linspace(0,200,1001);K=w.at(K1,2,0,0).diagonal();kr=(w.k-w.at(K1,0,0,0).diagonal()-w.at(K1,1,0,0).diagonal()).astype(int);O=(0,0,0);t={(x,y,0):s*r3 for (x,y),s in TT.items()};P,D={},{}
    for m,f in(('+',{O:1,**{k:1j*s for k,s in t.items()}}),('-',{O:1,**{k:-1j*s for k,s in t.items()}}),('0',{O:1}),('1',t)):
        go,_=line(H,w.state(f));Y=np.array([abs(go(x))**2 for x in T]);P[m]=Y@K;D[m]=np.array([np.bincount(kr,y,minlength=n) for y in Y])
    r=dict(kind='writes',b=b,places=n)
    for nm,x,y in(('only_motion',*'+-'),('kept_by_the_law',*'01')):d=P[x]-P[y];v=abs(D[x]-D[y]).sum(1)/2;r[nm]=dict(all_blanks_peak=float(v.max()),all_blanks_late=float((v[500:]**2).mean()**.5),one_receiver_peak=float(abs(d).max()),one_receiver_late=float((d[500:]**2).mean()**.5),one_receiver_late_mean=float(abs(d[500:].mean())))
    return r
def marks(j):
    _,b,n=j;w=Zero(3,n-3);H=w.H(1.,b);x=w.state({(0,0,0):1});go,_=line(H,x);T=np.linspace(.1,20,200);y=go(T[int(np.argmax([(abs(go(t))**2*w.k).sum() for t in T]))]);E=bound(w,0,1);r=dict(kind='marks',b=b,places=n);S=[change(w,0,1),change(w,0,2)]
    for nm,z in(('no_mark',y),('marked',E@y),('asked_and_not_bound',y-E@y)):p=np.linalg.norm(z);z=z/p;s,a=answers(w,H,z);f=a(200.);r[nm]=dict(chance=float(p*p),early=s[0],late=s[1],who_is_who_changed_by=float(max(abs(np.vdot(z,o@z)-np.vdot(f,o@f)) for o in S)))
    return r
def shape(j):_,b,n=j;w=Zero(4,n-4);H=w.H(1.,b);z=w.state(ring(4));s,a=answers(w,H,z);f=a(200.);return dict(kind='shape',b=b,places=n,early=s[0],late=s[1],who_is_who_changed_by=float(max(abs(np.vdot(z,o@z)-np.vdot(f,o@f)) for o in(change(w,0,1),change(w,0,2)))))
JOBS=[(k,b,n) for n in(24,16) for k in('marks','writes') for b in(1.,-2.,4.)]+[('shape',b,n) for n in(16,12) for b in(1.,-2.,4.)]
def do(j):return dict(marks=marks,writes=writes,shape=shape)[j[0]](j)
if __name__=='__main__' and ARG[1]=='run':
    from multiprocessing import Pool
    with Pool(4) as p:A=p.map(do,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/giving_and_receiving_runs.json','w'),indent=1);print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':
    A=json.load(open(f'{HERE}/giving_and_receiving_runs.json'));w,m,s=[[a for a in A if a['kind']==k] for k in('writes','marks','shape')];say=lambda y,n:'yes' if y else 'no' if n else 'not decided'
    pk=[a['only_motion']['all_blanks_peak'] for a in w];lm=[a['only_motion']['one_receiver_late_mean'] for a in w];R=[a['marked']['late'][0]/a['marked']['late'][1] for a in m];C=[a['asked_and_not_bound']['late'][0]/a['asked_and_not_bound']['late'][1] for a in m];Z=[abs(a['no_mark']['late'][0]-a['no_mark']['late'][1]) for a in m];Q=[(a['late'][0]/a['late'][1],a['late'][1]/a['late'][3]) for a in s]
    V=dict(a_message_passes=say(sum(x>=.2 for x in pk)>=5,all(x<.05 for x in pk)),it_is_kept=say(sum(x>=.05 for x in lm)>=4,all(x<=.01 for x in lm)),the_law_makes_neighbours=say(max(Z)>1e-3,max(Z)<1e-6),a_marked_partner_stays_nearer=say(sum(x>=3 for x in R)>=5 and all(2/3<=x<=1.5 for x in C),sum(x<=1.5 for x in R)>=5),a_shape_once_made_is_kept=say(sum(x>=1.5 and y>=1.3 for x,y in Q)>=4,sum(x<1.2 or y<1.1 for x,y in Q)>=4),who_is_who_changed_at_most=max([a[k]['who_is_who_changed_by'] for a in m for k in('no_mark','marked','asked_and_not_bound')]+[a['who_is_who_changed_by'] for a in s]))
    json.dump(dict(verdicts=V,peak_all_blanks=pk,late_mean_one_receiver=lm,partner_over_other=R,control=C,ring_next_over_opposite_and_opposite_over_outsider=Q),open(f'{HERE}/giving_and_receiving.json','w'),indent=1);print(json.dumps(V,indent=1))
    for a in w:print('writes',a['places'],a['b'],{k:{x:round(y,4) for x,y in a[k].items()} for k in('only_motion','kept_by_the_law')})
    for a,r,c in zip(m,R,C):print('marks',a['places'],a['b'],'chance %.4f'%a['marked']['chance'],'late',np.round(a['marked']['late'],4),'ratio %.1f control %.2f'%(r,c))
    for a,x in zip(s,Q):print('shape',a['places'],a['b'],'late',np.round(a['late'],4),np.round(x,2))
if __name__=='__main__' and ARG[1]=='check':
    for n in(2,3,4,5):
        w=Zero(0,n);S=[[np.kron(np.kron(np.eye(4**i),T),np.eye(4**(n-i-1))) for i in range(n)] for T in(GZ,GP)];Z,P=map(sum,S);B=P.T@P+Z@Z+Z;A=sum(np.kron(np.kron(np.eye(4**i),K1-.75*np.eye(4)),np.eye(4**(n-i-1))) for i in range(n));x=np.zeros(4**n);x[0]=1;a,b=short(n);u=np.zeros(len(a));u[0]=1;worst=0
        from scipy.linalg import expm
        for t in(.7,2.3):y=expm(-1j*t*(A+.6*B))@x;z=expm(-1j*t*(np.diag(a)+.6*b))@u;k=np.array([sum((i//4**j)%4>0 for j in range(n)) for i in range(4**n)]);worst=max(worst,max(abs((abs(y[k==2*j])**2).sum()-abs(z[j])**2) for j in range(len(a))))
        sw=np.zeros((4**n,)*2)
        for i in range(4**n):d=[(i//4**j)%4 for j in range(n)][::-1];d[0],d[1]=d[1],d[0];sw[sum(v*4**(n-1-j) for j,v in enumerate(d)),i]=1
        print(n,'places: shortcut against brute force, largest miss %.0e'%worst,'| the exchange of two places commutes with the law, miss %.0e'%np.abs(sw@(A+.6*B)-(A+.6*B)@sw).max(),'| sizes of all givers together',np.round((np.sqrt(1+4*np.linalg.eigvalsh(b))-1)/2,3))
    for e,m in((2,2),(2,4),(3,3)):
        w=Zero(e,m);n=e+m;x=w.state({(0,)*e:1});go,r=line(w.H(1.,.6*n),x);a,b=short(n);l,v=np.linalg.eigh(np.diag(a)+.6*b);print(e,'named and',m,'unnamed places: size',w.d,'reached',r,'miss of the mean number unsettled %.0e'%max(abs(float((abs(go(t))**2*w.k).sum())-float((abs(v@(np.exp(-1j*l*t)*v[0]))**2*np.arange(0,n+1,2)).sum())) for t in(.5,3.,40.)))
