"""Two bodies in four dimensions with the same ten sizes of walls. Which of them does the rule keep, and do neighbours hear of it? The two bodies and the measures are the reviewer's. For NO_BODY_GIVEN.md.
python two_bodies.py far    what large sizes have to do, by calculation"""
import sys,os,json,math,time,itertools as it
argv2=list(sys.argv);HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);sys.argv=['x','n']
import numpy as np
from no_body_given import Local,shares
A2=lambda j:j/2*(j/2+1)
def bodies(J,K,lim=False):# squared edges: base pairs 12 and 34, the other four of the base, the four to the top
    a,k=(J*J/4,K*K/4) if lim else (A2(J),A2(K));out={};x=math.sqrt(16*k/3);z=4*a/x+x/4;out['A']=(x,x,z)# even base
    r=k/a
    if 2<r<4:t=4-r;x=4*math.sqrt(a/t);y=t*x;out['B']=(y,x,(x+y)/4)
    return out
def corners(y,x,z,pair=(1,2)):# five corners in four dimensions
    D=np.full((5,5),x);D[0]=D[:,0]=z;p=set(pair);q=[c for c in(1,2,3,4) if c not in p];D[pair[0],pair[1]]=D[pair[1],pair[0]]=y;D[q[0],q[1]]=D[q[1],q[0]]=y;np.fill_diagonal(D,0);G=z-D[1:,1:]/2;w=np.linalg.eigvalsh(G);return np.vstack([np.zeros(4),np.linalg.cholesky(G)]) if w[0]>1e-9 else None
def pieces(P):# for each piece its two products of arrows, its volume times 9/2 with sign
    out=[]
    for a in range(5):
        Y=P[[(a+k)%5 for k in(1,2,3,4)]];e=Y[1:]-Y[0];q,_=np.linalg.qr(e.T);Z=np.vstack([np.zeros(3),e@q]);V=np.linalg.det(Z[1:])/6;n=-np.linalg.inv(np.column_stack([Z,np.ones(4)]))[:3].T*3*abs(V);out.append((n[0]@n[2],n[0]@n[1],abs(n[0]@np.cross(n[1],n[2]))))
    return out
def far(J,K,body,pair=(1,2)):# the least disagreement near one body, for large sizes: swings of ten numbers. Times size
    y=bodies(J,K,True)[body];p=pieces(corners(*y,pair));w=[[K if 0 in(a,(a+k)%5) else J for k in(1,2,3,4)] for a in range(5)]
    def R(a,X13,X12):
        j=w[a];C=[t*t/4 for t in j];X={(0,2):X13,(0,1):X12};X[0,3]=-C[0]-X12-X13;X[2,3]=(C[0]+C[1]-C[2]-C[3]+2*X12)/2;X[1,3]=(C[0]+C[2]-C[1]-C[3]+2*X13)/2;X[1,2]=(C[0]+C[3]-C[1]-C[2]+2*X[0,3])/2;Q={}
        for (b,c),x in X.items():Q[b,c]=Q[c,b]=C[b]*C[c]-x*x
        return np.array([[Q[b,c]/sum(Q[b,d] for d in range(4) if d!=b) if b!=c else 0 for c in range(4)] for b in range(4)])
    h=1e-5*J*K;L=np.zeros((30,10));r=0;zero=0
    for a,b in it.combinations(range(5),2):
        for c in range(5):
            if c in(a,b):continue
            for s,(u,v) in((1,(a,b)),(-1,(b,a))):
                f=lambda d13,d12:R(u,p[u][0]+d13,p[u][1]+d12)[(v-u)%5-1,(c-u)%5-1]
                if s==1:zero=max(zero,abs(f(0,0)-R(v,*p[v][:2])[(u-v)%5-1,(c-v)%5-1]))
                L[r,2*u]+=s*(f(h,0)-f(-h,0))/2/h;L[r,2*u+1]+=s*(f(0,h)-f(0,-h))/2/h
            r+=1
    M=L.T@L/30;out={}
    for s in it.product((1,-1),repeat=4):
        O=np.zeros((10,10))
        for a,t in enumerate((1,)+s):O[2*a,2*a+1]=t*p[a][2];O[2*a+1,2*a]=-t*p[a][2]
        e=np.linalg.eigvals(O@M).imag;out[(1,)+s]=e[e>0].sum()
    return zero,out[(1,)*5],min(out.values())
def edge_list(body,J,K,pair=(1,2),lim=False):# its ten squared edges, in the order of valleys.P10
    y,x,z=bodies(J,K,lim)[body];o=tuple(c for c in(1,2,3,4) if c not in pair);return np.array([z if 0 in p else y if p in(pair,o) else x for p in it.combinations(range(5),2)])
ALL=[('A',(1,2)),('B',(1,2)),('B',(1,3)),('B',(1,4))];NAME=['A','B1','B2','B3']
def told(s,q):# the state of each piece that comes nearest to the shares of this body. Only a start, or a probe
    D={}
    for p,x in zip(it.combinations(range(5),2),q):D[p]=D[p[::-1]]=x
    out=[]
    for a in range(5):
        M=0
        for b in range(4):
            u=(a+b+1)%5;c3=[c for c in range(5) if c not in(a,u)];tot=sum(D[tuple(k for k in c3 if k!=c)] for c in c3)
            for c in c3:r=s.R[a][b,(c-a)%5-1]-D[tuple(k for k in c3 if k!=c)]/tot*np.eye(s.n[a]);M=M+r@r
        out.append(np.linalg.eigh(M)[1])
    return out
def whole(rg,I):# the norm of the glued state, from its ring
    xs,T=rg;w=[i+1. for i in I];tot=0;order=[0,3,1,4,2]
    for a,x in enumerate(xs):
        for b,y in enumerate(xs[:a+1]):
            M=None
            for p in range(5):G=T[p][a]*T[p][b]*w[order[p]][:,None];M=G if M is None else M@G
            tot+=(2 if b<a else 1)*(x+1.)*(y+1.)*np.trace(M)
    return math.sqrt(tot)
if __name__=='__main__' and argv2[1:]==['far']:
    from fractions import Fraction
    m=1000
    for a in(1.0,1.2,1.35,1.4,1.45,1.5,1.55,1.6,1.65,1.7,1.75,1.8,1.9,1.98):
        J,K=m,int(round(a*m));o={}
        for b in bodies(J,K,True):
            if corners(*bodies(J,K,True)[b]) is None:o[b]='no body';continue
            z,e,l=far(J,K,b);o[b]='%.4f'%(e*J/2)+(' other handedness lower: %.4f'%(l*J/2) if l<e-1e-9 else '')+(' NOT ZERO %.0e'%z if z>1e-9 else '')
        print('K/J',a,'least disagreement times j:',o)
if __name__=='__main__' and argv2[1:]==['ask']:# the reviewer's numbers at 10 and 16 halves, all states kept
    from valleys import hand
    s=Local(10,16);g=s.glued().ravel();w,v=s.lowest(9);k=[i for i in range(9) if abs(w[i]-w[0])<1e-6];W=v[:,k]@(v[:,k].T@g);best=np.linalg.svd(W.reshape(s.n[0],-1),full_matrices=False);prod=None
    def probe(name):
        i=NAME.index(name);U=told(s,edge_list(ALL[i][0],10,16,ALL[i][1]));o=[]
        for a in range(5):q=U[a][:,:2];x,y=np.linalg.eigh(q.T@hand(s,a)@q);o.append(q@y[:,-1])
        return o
    E={n:probe(n) for n in NAME};one=E['A'][0]
    for a in E['A'][1:]:one=np.multiply.outer(one,a)
    states=dict(glued=g,lowest=W,product_even=one.ravel())
    for n,y in states.items():
        V={}
        for b in NAME:
            t=y.reshape(s.n)+0j
            for a in(4,3,2,1):t=np.tensordot(t,E[b][a].conj(),(a,0))
            V[b]=t
        f=lambda a,b:abs(np.vdot(V[a],V[b]))**2/np.vdot(V[a],V[a]).real/np.vdot(V[b],V[b]).real;print(n,'whole^2 %.4f'%np.vdot(y,y).real,'share seen by the probe:',{b:float('%.2e'%(np.vdot(V[b],V[b]).real/np.vdot(y,y).real)) for b in NAME},'| eta A,B1 %.3f'%f('A','B1'),'B1,B2 %.3f'%f('B1','B2'))
    print('the probes themselves: overlap^2 of A and B1 on the shared piece %.3f, on another %.3f; of B1 and B2 on the shared piece %.3f'%tuple(abs(np.vdot(E[a][p],E[b][p]))**2 for a,b,p in(('A','B1',0),('A','B1',1),('B1','B2',0))),'levels taken together',len(k))
