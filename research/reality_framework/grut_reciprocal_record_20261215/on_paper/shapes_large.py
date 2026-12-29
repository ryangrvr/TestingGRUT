"""Five pieces of space that close up, four walls each of J halves, every wall shared by two. How well can the sides of all ten walls agree on their shape when J grows? For DO_SHAPES_AGREE.md. The slow way for small sizes is shapes_agree.py; here the glued state is a sum of products of six-numbers.
python shapes_large.py check    against the slow way
python shapes_large.py run      the frozen test, writes shapes_large_runs.json
python shapes_large.py score    once; writes shapes_large.json
python shapes_large.py more     the second frozen test, some minutes; writes shapes_more_runs.json
python shapes_large.py last     once; writes shapes_more.json"""
import sys,os,json,math,time,itertools as it
import numpy as np
from scipy.sparse.linalg import LinearOperator,eigsh
argv=list(sys.argv);HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
from one_model import six
E3=np.array([[1,0],[-.5,3**.5/2],[-.5,-3**.5/2]])# the three ways to pair four walls, as directions in the plane of shapes
WAY=lambda s,t:{frozenset((1,3)):0,frozenset((2,4)):0,frozenset((1,2)):1,frozenset((3,4)):1,frozenset((2,3)):2,frozenset((1,4)):2}[frozenset((s,t))]
C=np.zeros((5,5,2,2))# which shape numbers of two neighbours are compared: the sum over the three edges of their wall
for a,b in it.permutations(range(5),2):
    for c in range(5):
        if c not in(a,b):C[a,b]+=np.outer(E3[WAY((b-a)%5,(c-a)%5)],E3[WAY((a-b)%5,(c-b)%5)])
def plane(J):# the two shape numbers of one piece, scaled so that a plain body with flat walls would have 0, 0 when it is even. They do not commute
    I=np.arange(0,2*J+1,2);c=J/2*(J/2+1);D=np.diag((I/2*(I/2+1)-2*c)/2);A=np.array([[math.sqrt((a+1)*(b+1))*six(J,J,int(a),J,J,int(b)) for b in I] for a in I]);R=A@D@A.T;x=(D/c+np.eye(J+1)/3);y=(2*R/c+D/c+np.eye(J+1))/3**.5;return x,y# x=e1.d, R/c+1/3=e2.d
def glued(J,s1=0,s2=0):# every wall the zero of its two sides, every piece zero
    I=np.arange(0,2*J+1,2);xs=np.arange(J%2,3*J+1,2);T=np.array([[[six(int(i),J,int(x),int(k),J,J) for k in I] for i in I] for x in xs]);w=(xs+1.)*(-1.)**(s1*((xs-J)//2));n=np.sqrt(I+1.)*(-1.)**(s2*(I//2));T=T*np.sqrt(np.outer(n**2,n**2))[None]**.5
    y=np.einsum('x,xad,xdb,xbe,xec,xca->abcde',w,T,T,T,T,T,optimize=True)# the ring 0,3,1,4,2
    for k in range(5):y=np.moveaxis(np.moveaxis(y,k,-1)*(-1.)**(s2*(I//2)),-1,k)
    return y/np.linalg.norm(y)
on=lambda M,k,y:np.moveaxis(np.tensordot(M,y,(1,k)),0,k)
def act(P,y,n):
    y=y.reshape((n,)*5);S=6*(P[0]@P[0]+P[1]@P[1]);z=sum(on(S,k,y) for k in range(5));u=[[on(M,k,y) for M in P] for k in range(5)]
    for a in range(5):
        for i in(0,1):z=z-2*on(P[i],a,sum(C[a,b,i,j]*u[b][j] for b in range(a+1,5) for j in(0,1)) if a<4 else 0*y)
    return z/30
value=lambda P,y,n:float(np.vdot(y,act(P,y,n)).real/np.vdot(y,y).real)
def apart(P,n,tries=12,seed=5):# the best without entanglement, as far as a search finds it
    g=np.random.default_rng(seed);best=9.;S=6*(P[0]@P[0]+P[1]@P[1])
    for t in range(tries):
        V=[g.normal(size=n)+1j*g.normal(size=n) for _ in range(5)];V=[v/np.linalg.norm(v) for v in V];m=np.array([[np.vdot(v,M@v).real for M in P] for v in V]);old=9.
        for r in range(500):
            for k in range(5):f=sum(C[k,b]@m[b] for b in range(5) if b!=k);w,u=np.linalg.eigh(S-2*(f[0]*P[0]+f[1]*P[1]));V[k]=u[:,0];m[k]=[np.vdot(V[k],M@V[k]).real for M in P]
            new=(sum(np.vdot(v,S@v).real for v in V)-sum(m[a]@C[a,b]@m[b] for a in range(5) for b in range(5)))/30
            if old-new<1e-12:break
            old=new
        best=min(best,new)
    return float(best)
def best(P,n):
    if n**5<=1100:return float(np.linalg.eigvalsh(np.array([act(P,e,n).ravel() for e in np.eye(n**5)]))[0])
    return float(eigsh(LinearOperator((n**5,)*2,matvec=lambda y:act(P,y,n).ravel(),dtype=float),k=1,which='SA',tol=1e-6)[0][0])
def far():# very large J: near the even body the shape numbers are like place and motion, with [x,y] = i s 8/9 / (J/2). The least that can be reached, times J/2, with the best choice of the five handednesses s
    M=np.zeros((10,10))
    for a in range(5):
        M[2*a:2*a+2,2*a:2*a+2]+=6*np.eye(2)/30
        for b in range(5):M[2*a:2*a+2,2*b:2*b+2]-=C[a,b]/30
    out={}
    for s in it.product((1,-1),repeat=5):
        if s[0]<0:continue
        O=np.zeros((10,10))
        for a in range(5):O[2*a,2*a+1],O[2*a+1,2*a]=s[a],-s[a]
        e=np.linalg.eigvals(O@M).imag;out[s]=8/9*e[e>0].sum()
    return out,np.linalg.eigvalsh(M),8/9*np.trace(M)/2
if __name__=='__main__' and argv[1]=='check':
    import shapes_agree as old
    for J in(1,2,3,4):
        P=plane(J);n=J+1;r=old.piece(J);T=old.compare(r[0],r[1]);print(J,'slow way: glued %.10f'%old.value(T,n,old.glued(J)),'| fast, four choices of signs:',[round(value(P,glued(J,a,b),n),10) for a in(0,1) for b in(0,1)],'| best',round(best(P,n),8),'apart',round(apart(P,n),8))
    o,w,p=far();print('far: numbers of the comparison',np.round(w,4),'| best times J/2, by handedness',sorted({round(v,4) for v in o.values()}),{sum(k):round(v,4) for k,v in o.items()},'| apart times J/2',round(p,4))
    for J in(4,5,6,7,8,12,16,24,40,80):print('apart',J,round(apart(plane(J),J+1,4),5),'times J/2+1/2:',round(apart(plane(J),J+1,4)*(J+1)/2,4),flush=True)
JOBS=[('best',12),('gravity alike',10),('gravity alike',8),('glued',20),('best',10),('glued',16),('gravity one to three',8),('best',8),('glued',12),('gravity alike',6),('best',6),('glued',8),('gravity alike',4),('gravity one to three',4),('glued',4)]
def job(j):
    k,J=j;t=time.time()
    if k=='best':P=plane(J);v=dict(best=best(P,J+1),apart=apart(P,J+1))
    elif k=='glued':v=dict(value=value(plane(J),glued(J),J+1))
    else:
        import shapes_agree as old;P,c=old.piece(J);T=old.compare(P,c);y=old.gravity(J,J//2 if k=='gravity alike' else 3*J//4);w=old.each_wall(T,J+1,y);v=dict(value=float(np.mean(w)),uneven=max(w)-min(w))
    return dict(kind=k,halves=J,seconds=time.time()-t,**v)
if __name__=='__main__' and argv[1]=='run':
    from multiprocessing import Pool
    with Pool(4) as p:A=p.map(job,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/shapes_large_runs.json','w'),indent=1);print('done',len(A),'longest',round(max(a['seconds'] for a in A)))
if __name__=='__main__' and argv[1]=='score':
    A={(a['kind'],a['halves']):a for a in json.load(open(f'{HERE}/shapes_large_runs.json'))};R=lambda k,a,b:A[k,b]['value']/A[k,a]['value'];say=lambda r:'yes' if r<=.6 else 'no' if r>=.8 else 'not decided'
    B={J:A['best',J] for J in(6,8,10,12)};q={J:b['best']/b['apart'] for J,b in B.items()};r=B[12]['best']/B[6]['best'];G=[R('gravity alike',4,8),R('gravity one to three',4,8)]
    V=dict(shapes_can_agree_better=say(r),advantage_of_entanglement_stays='yes' if abs(q[12]-3**.5/2)<=.02 else 'no' if q[12]>=.95 else 'not decided',the_gluing_rule_makes_them_agree=say(R('glued',4,20)),the_gravity_kind_of_rule_makes_them_agree='yes' if max(G)<=.6 else 'no' if min(G)>=.8 else 'not decided')
    json.dump(dict(verdicts=V,best={J:dict(best=b['best'],apart=b['apart'],ratio=q[J],best_times=b['best']*(J+1)/2) for J,b in B.items()},rules={f'{k}, {J}':a['value'] for (k,J),a in sorted(A.items()) if k!='best'},uneven=max(a.get('uneven',0) for a in A.values())),open(f'{HERE}/shapes_large.json','w'),indent=1);print(json.dumps(json.load(open(f'{HERE}/shapes_large.json')),indent=1))
FORETOLD=lambda J:(4/27**.5-.65/((J+1)/2))/((J+1)/2)# the far value, and one number read from the sizes 8 to 12
if __name__=='__main__' and argv[1]=='more':
    from multiprocessing import Pool
    with Pool(2) as p:A=p.map(job,[('best',16),('best',14)],chunksize=1)
    json.dump(A,open(f'{HERE}/shapes_more_runs.json','w'),indent=1);print('done',len(A),'longest',round(max(a['seconds'] for a in A)))
if __name__=='__main__' and argv[1]=='last':
    A={a['halves']:a for a in json.load(open(f'{HERE}/shapes_more_runs.json'))};off={J:a['best']/FORETOLD(J)-1 for J,a in A.items()};V='yes' if max(map(abs,off.values()))<=.03 else 'no' if A[16]['best']>=.095 else 'not decided'
    json.dump(dict(agreement_gets_better_as_foretold=V,sizes={J:dict(foretold=FORETOLD(J),best=a['best'],off=off[J],apart=a['apart'],ratio=a['best']/a['apart']) for J,a in A.items()}),open(f'{HERE}/shapes_more.json','w'),indent=1);print(open(f'{HERE}/shapes_more.json').read())
