"""Five pieces of space that close up. Each has four walls of j halves over two, and each wall is shared by two pieces. How well can the two sides of all ten walls agree on their shape? For DO_SHAPES_AGREE.md.
The slow and plain way, with arrows, for small sizes. The large ones are in shapes_large.py.
python shapes_agree.py small    the reviewer's numbers for the smallest size, rebuilt"""
import sys,os,json,math,time,itertools as it
import numpy as np
from scipy.sparse.linalg import LinearOperator,eigsh
sys_argv=list(sys.argv);HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
from both_in_one import cg
from one_model import six
OTHER=[[(a+s)%5 for s in(1,2,3,4)] for a in range(5)]# the four neighbours of each piece, in one order for all
def piece(J):# J halves on each wall. What one piece knows of the turn between two of its walls: the product of their two arrows, for the three ways to pair the four walls
    I=np.arange(0,2*J+1,2);c=J/2*(J/2+1);D=np.diag((I/2*(I/2+1)-2*c)/2);U=lambda sw:np.array([[(-1)**((sw*(a+b))//2)*math.sqrt((a+1)*(b+1))*six(J,J,int(a),J,J,int(b)) for b in I] for a in I]);A=U(0);B=np.array([[(-1)**((a)//2)*(1 if a==b else 0) for b in I] for a in I])
    X12=D;X23=A@D@A.T;X13=-c*np.eye(len(I))-X12-X23;return dict(zip(((0,1),(2,3),(1,2),(0,3),(0,2),(1,3)),(X12,X12,X23,X23,X13,X13))),c
def lengths(P,c):# the squared edges of the piece, from its walls and its volume
    W=1j*(P[0,1]@P[1,2]-P[1,2]@P[0,1]);w,v=np.linalg.eigh(W);k=abs(w)>1e-9*max(abs(w).max(),1);inv=(v[:,k]*abs(w[k])**-.5)@v[:,k].conj().T;out={}
    for p,x in P.items():out[p]=(2*inv@(c*c*np.eye(len(x))-x@x-x)@inv)
    return out
def compare(Q,scale):# the mean of (what one side says minus what the other says)^2 over all walls and edges, as a sum of terms on two pieces
    T={}
    for a,b in it.combinations(range(5),2):
        for c in range(5):
            if c in(a,b):continue
            ia=tuple(sorted((OTHER[a].index(b),OTHER[a].index(c))));ib=tuple(sorted((OTHER[b].index(a),OTHER[b].index(c))));T[a,b,c]=(Q[ia]/scale,Q[ib]/scale)
    return T
def act(T,n,y):
    y=y.reshape((n,)*5);z=np.zeros_like(y)
    on=lambda M,k,y:np.moveaxis(np.tensordot(M,y,(1,k)),0,k)
    for (a,b,c),(A,B) in T.items():u=on(A,a,y)-on(B,b,y);z=z+on(A,a,u)-on(B,b,u)
    return z/len(T)
def value(T,n,y):return float(np.vdot(y,act(T,n,y)).real/np.vdot(y,y).real)
def walls(J):# one piece in full: the arrows of its four walls, for each way to be zero
    I=np.arange(0,2*J+1,2);d=J+1;m=J-2*np.arange(d);G=np.zeros((len(I),d,d,d,d))
    for k,i in enumerate(I):
        for a,b,c in it.product(range(d),repeat=3):
            M=m[a]+m[b];r=-M-m[c]
            if abs(r)<=J and abs(M)<=i:G[k,a,b,c,(J-r)//2]=cg(J,m[a],J,m[b],i,M)*cg(J,m[c],J,r,i,-M)*(-1)**((i-M)//2)/math.sqrt(i+1)
    return G,m
def glued(J):# every wall is the zero of its two sides, and every piece is zero: the gluing rule
    G,m=walls(J);d=J+1;e=np.zeros((d,d))
    for a in range(d):e[a,d-1-a]=(-1)**a
    # link between piece a at its place s-1 and piece a+s at its place 4-s
    names={};lab=iter('abcdefghijklmnopqrstuvwxyz');sub=[]
    for a in range(5):
        s=''
        for k,b in enumerate(OTHER[a]):
            key=(min(a,b),max(a,b))
            if key not in names:names[key]=next(lab)
            s+=names[key]
        sub.append(s)
    H=[]
    for a in range(5):
        t=G
        for k,b in enumerate(OTHER[a]):
            if a>b:t=np.moveaxis(np.tensordot(e,t,(1,k+1)),0,k+1)
        H.append(t)
    x=np.einsum('v'+sub[0]+',w'+sub[1]+'->vw'+''.join(sorted(set(sub[0])^set(sub[1]))),H[0],H[1],optimize=True);op=''.join(sorted(set(sub[0])^set(sub[1])));h='vw'
    for q,L in((2,'x'),(3,'y'),(4,'z')):new=''.join(sorted(set(op)^set(sub[q])));x=np.einsum(h+op+','+L+sub[q]+'->'+h+L+new,x,H[q],optimize=True);op=new;h+=L
    return x/np.linalg.norm(x)
def gravity(J,h=None):# the simplest rules of the kind used for gravity: two worlds glued as above, with h and J-h halves on each wall, joined at every wall into one of J halves. h=J/2: both alike
    h=J//2 if h is None else h;k=J-h;x,z=glued(h),glued(k);G,m=walls(J);g,mg=walls(h);e,me=walls(k);f=G
    F=np.array([[[cg(h,a,k,b,J,a+b) if a+b==M else 0. for b in me] for a in mg] for M in m])
    for _ in range(4):f=np.tensordot(f,F,(1,0))# each wall in turn is opened into its two parts
    f=np.einsum('iaAbBcCdD,pabcd,qABCD->ipq',f,g,e,optimize=True);y=np.multiply.outer(x,z)
    for a in range(5):y=np.tensordot(y,f,((0,5-a),(1,2)))# the pieces are joined one after the other, the finished ones wait at the end
    return y/np.linalg.norm(y)
def each_wall(T,n,y):# the comparison at each of the ten walls alone
    return [value({k:v for k,v in T.items() if k[:2]==w},n,y) for w in it.combinations(range(5),2)]
def sharp(J):# five even bodies, each as sharp as a piece can be, and not entangled
    G,m=walls(J);d=J+1;N=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/3**.5;v=[]
    for n in N:t,p=np.arccos(n[2]),np.arctan2(n[1],n[0]);v.append(np.array([math.sqrt(math.comb(J,k))*np.cos(t/2)**(J-k)*(np.sin(t/2)*np.exp(1j*p))**k for k in range(d)]))
    c=np.einsum('iabcd,a,b,c,d->i',G,*v);c/=np.linalg.norm(c);y=c
    for _ in range(4):y=np.multiply.outer(y,c)
    return y,c
def apart(T,n,start,rounds=300,tries=6):# the best that five pieces reach without entanglement, as far as a search finds it
    rng=np.random.default_rng(5);best=9.
    for t in range(tries):
        V=[(start if t==0 else rng.normal(size=n)+1j*rng.normal(size=n)) for _ in range(5)];V=[v/np.linalg.norm(v) for v in V];old=9.
        for _ in range(rounds):
            for k in range(5):
                M=np.zeros((n,n),complex)
                for (a,b,c),(A,B) in T.items():
                    e=lambda O,q:np.vdot(V[q],O@V[q]).real
                    if a==k:M+=A@A-2*A*e(B,b)+np.eye(n)*e(B@B,b)
                    elif b==k:M+=B@B-2*B*e(A,a)+np.eye(n)*e(A@A,a)
                    else:M+=np.eye(n)*(e(A@A,a)-2*e(A,a)*e(B,b)+e(B@B,b))
                w,u=np.linalg.eigh(M/len(T));V[k]=u[:,0];new=w[0]
            if old-new<1e-11:break
            old=new
        best=min(best,new)
    return float(best)
def study(J,search=True):
    t0=time.time();P,c=piece(J);n=J+1;L=lengths(P,c);out=dict(halves=J)
    st={'glued':glued(J),'sharp':None}
    if J%2==0:st['gravity']=gravity(J)
    st['sharp'],s1=sharp(J)
    for nm,Q,sc in(('angles',P,c),('edges',L,4*math.sqrt(c)/3**.5)):
        T=compare(Q,sc);cx=np.iscomplexobj(next(iter(T.values()))[0]) and nm=='edges';op=LinearOperator((n**5,)*2,matvec=lambda y:act(T,n,y).ravel(),dtype=complex if cx else float);lo=float(eigsh(op,k=1,which='SA',tol=1e-9)[0][0]) if n**5>40 else float(np.linalg.eigvalsh(np.array([act(T,n,e).ravel() for e in np.eye(n**5)]))[0])
        out[nm]=dict(best=lo,glued=value(T,n,st['glued']),sharp=value(T,n,st['sharp']),**({'gravity':value(T,n,st['gravity'])} if 'gravity' in st else {}),blind=float(np.mean([np.trace(A@A).real/n-2*np.trace(A).real*np.trace(B).real/n/n+np.trace(B@B).real/n for A,B in T.values()])),**({'apart':apart(T,n,s1)} if search else {}))
    out['seconds']=time.time()-t0;return out
if __name__=='__main__' and len(sys_argv)>1 and sys_argv[1]=='small':
    r=study(1);f=9/16;print('the smallest size, in the reviewer\'s measure:',{k:round(v*f,8) for k,v in r['angles'].items()},'| wanted best',round(.5-10**.5/20,8),'glued',round(5/14,8),'apart',.375)
