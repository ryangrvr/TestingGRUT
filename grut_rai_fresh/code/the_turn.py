"""The gluing rule, seen through the state in which five pieces disagree least about shape. Does it carry size times turn? For DOES_IT_TURN.md. The four walls of piece 0 have K halves each, the other six J halves.
python the_turn.py check   against the slow way
python the_turn.py run     the frozen test; writes the_turn_runs.json
python the_turn.py score   once; writes the_turn.json"""
import sys,os,json,math,time,itertools as it
import numpy as np
argv=list(sys.argv);HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
from one_model import six
from functools import lru_cache
six=lru_cache(None)(six)
E4=list(it.combinations(range(4),2))
class Five:
    def __init__(s,J,K):
        s.J,s.K=J,K;s.link=lambda a,b:K if 0 in(a%5,b%5) else J;w=s.w=[[s.link(a,a+k) for k in(1,2,3,4)] for a in range(5)]# walls of piece a towards a+1 .. a+4
        s.I=[np.arange(max(abs(p-r),abs(q-t)),min(p+r,q+t)+1,2) for p,q,r,t in w];s.n=[len(i) for i in s.I];s.body()
    def body(s):# the four-cell with these ten sizes, the turns at its walls, and how the edges of each piece change with its two shape numbers
        A=lambda j:math.sqrt(j/2*(j/2+1));a=math.sqrt(4*A(s.K)/3**.5);b=math.sqrt((2*A(s.J)/a)**2+a*a/4);s.edges=(a,b);T=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])*a/8**.5;h2=b*b-3*a*a/8
        assert h2>0;P=s.P=np.vstack([[0,0,0,math.sqrt(h2)],np.column_stack([T,np.zeros(4)])]);g=np.linalg.inv(np.column_stack([P,np.ones(5)]))[:4].T;g/=np.linalg.norm(g,axis=1)[:,None];s.turn=np.arccos(np.clip(g@g.T,-1,1))# the turn: 0 where it is flat
        s.ops=[]
        for a in range(5):# corners of piece a are the others; its wall towards b leaves out corner b
            o=[(a+k)%5 for k in(1,2,3,4)];Y=P[o];q=np.array([((Y[i]-Y[j])**2).sum() for i,j in E4])
            def num(q):
                M=np.zeros((4,4))
                for (i,j),x in zip(E4,q):M[i,j]=M[j,i]=x
                L=np.linalg.cholesky((M[0,1:,None]+M[0,None,1:]-M[1:,1:])/2);Z=np.vstack([np.zeros(3),L]);V=abs(np.linalg.det(L))/6;n=np.linalg.inv(np.column_stack([Z,np.ones(4)]))[:3].T*3*V;D=n@n.T;return np.array([D[0,0],D[1,1],D[2,2],D[3,3],D[0,2],D[0,1]])
            h=1e-5;G=np.array([(num(q+h*e)-num(q-h*e))/2/h for e in np.eye(6)]).T;s.ops.append((np.linalg.inv(G)[:,4:],num(q)[4:]))# edges^2 from the numbers 1.3 and 1.2, sizes kept
        s.X=[]
        for a in range(5):
            j=s.w[a];c=[x/2*(x/2+1) for x in j];I=s.I[a];D=np.diag((I/2*(I/2+1)-c[0]-c[2])/2);k=np.arange(max(abs(j[0]-j[1]),abs(j[2]-j[3])),min(j[0]+j[1],j[2]+j[3])+1,2);assert len(k)==len(I)
            U=np.array([[math.sqrt((x+1.)*(y+1))*six(j[0],j[1],int(x),j[3],j[2],int(y)) for y in I] for x in k]);assert abs(U.T@U-np.eye(len(I))).max()<1e-8;X12=U.T@np.diag((k/2*(k/2+1)-c[0]-c[1])/2)@U;s.X.append((D,X12))
        sc=np.mean([s.edges[0]**2,s.edges[1]**2])
        s.sc=sc;s.O=[[(M-x*np.eye(n)) for M,x in zip(s.X[a],s.ops[a][1])] for a,n in enumerate(s.n)];s.bilinear()
    def bilinear(s):
        sc=s.sc;s.S=[0*np.eye(n) for n in s.n];s.C={}
        for a,b in it.combinations(range(5),2):
            R=[]
            for p,r in((a,b),(b,a)):
                o=[(p+k)%5 for k in(1,2,3,4)];t=[c for c in range(5) if c not in(a,b)];R.append(np.array([s.ops[p][0][E4.index(tuple(sorted((o.index(u),o.index(v)))))] for u,v in it.combinations(t,2)])/sc)
            for p,Q in((a,R[0]),(b,R[1])):
                B=Q.T@Q
                for i in(0,1):
                    for l in(0,1):s.S[p]=s.S[p]+B[i,l]*(s.O[p][i]@s.O[p][l])/30
            s.C[a,b]=-2*R[0].T@R[1]/30
    def act(s,y):# the mean square of what neighbours say about the edges they share
        y=y.reshape(s.n);on=lambda M,k,y:np.moveaxis(np.tensordot(M,y,(1,k)),0,k);z=sum(on(s.S[k],k,y) for k in range(5));u=[[on(M,k,y) for M in s.O[k]] for k in range(5)]
        for a in range(4):
            for i in(0,1):z=z+on(s.O[a][i],a,sum(s.C[a,b][i,l]*u[b][l] for b in range(a+1,5) for l in(0,1)))
        return z
    def glued(s,s2=0):# the ring of six-numbers
        e=lambda p:s.I[(p%10)//2] if p%2==0 else np.array([s.link((p%10)//2,(p%10)//2+1)]);top=3*max(s.J,s.K);xs=np.arange(s.J%2 if s.K%2==s.J%2 else 0,top+1);T=[]
        for p in range(5):
            q=p+1;r=s.link(q//2,q//2+(2 if q%2==0 else -2));A,B,C,D=e(p),e(p+5),e(p+6),e(p+1);t=np.array([[[[[six(int(a),int(b),int(x),int(c),int(d),r) for d in D] for c in C] for b in B] for a in A] for x in xs]);T.append(t.reshape(len(xs),len(A)*len(B),len(C)*len(D)))
        # sections: 0:i0, 1:i3, 2:i1, 3:i4, 4:i2, 5:i0
        y=np.einsum('x,xad,xdb,xbe,xec,xca->abcde',(xs+1.)*(-1.)**((xs-xs[0])//2 if s2&2 else 0*xs),*T,optimize=True)
        for k in range(5):y=np.moveaxis(np.moveaxis(y,k,-1)*np.sqrt(s.I[k]+1.)*(-1.)**(s.I[k]//2 if s2&1 else 0*s.I[k]),-1,k)
        s.norm=float(np.linalg.norm(y));return y/s.norm
    def least(s,steps=260):# the least disagreement among all that the glued state can reach, and how much of the glued state is in it
        v=s.glued().ravel();V=np.zeros((steps+1,len(v)));V[0]=v;a=[];b=[];old=9
        for k in range(steps):
            w=s.act(V[k]).ravel();a.append(V[k]@w)
            for _ in(0,1):w=w-V[:k+1].T@(V[:k+1]@w)
            e,u=np.linalg.eigh(np.diag(a)+np.diag(b,1)+np.diag(b,-1));nb=np.linalg.norm(w)
            if nb<1e-12 or (k>25 and abs(nb*u[-1,0])<1e-5 and abs(e[0]-old)<1e-10):break
            old=e[0];b.append(nb);V[k+1]=w/nb
        x=V[:k+1].T@u[:,0];return dict(J=s.J,K=s.K,least=float(e[0]),share=float(u[0,0]**2),whole=s.norm,part=float(abs(u[0,0])*s.norm),nexts=[float(abs(z)*s.norm) for z in u[0,1:4]],levels=e[:4].tolist(),steps=k,next=float(e[1]) if len(e)>1 else None,glued=float(a[0]))
    def size_turn(s,half=0.):return sum((s.link(a,b)/2+half)*s.turn[a,b] for a,b in it.combinations(range(5),2))
def direct(J,K):# the slow way: arrows on every wall
    from both_in_one import cg
    f=Five(J,K);G=[]
    for a in range(5):
        j=f.w[a];d=[x+1 for x in j];g=np.zeros([f.n[a]]+d);m=[x-2*np.arange(x+1) for x in j]
        for k,i in enumerate(f.I[a]):
            for x,z,y in it.product(range(d[0]),range(d[2]),range(d[1])):
                M=m[0][x]+m[2][z];r=-M-m[1][y]
                if abs(r)<=j[3] and abs(M)<=i:g[k,x,y,z,(j[3]-r)//2]=cg(j[0],m[0][x],j[2],m[2][z],int(i),M)*cg(j[1],m[1][y],j[3],r,int(i),-M)*(-1)**((i-M)//2)/math.sqrt(i+1)
        from one_model import spin
        def dot(u,v):# the product of two arrows, as this piece's ways to be zero see it
            z=0
            for A,B in zip(spin(j[u]),spin(j[v])):h=np.moveaxis(np.tensordot(A,g+0j,(1,u+1)),0,u+1);h=np.moveaxis(np.tensordot(B,h,(1,v+1)),0,v+1);z=z+np.tensordot(g,h,([1,2,3,4],)*2)
            return z.real
        f.O[a]=[M-x*np.eye(f.n[a]) for M,x in zip((dot(0,2),dot(0,1)),f.ops[a][1])]
        for k in range(4):
            b=(a+k+1)%5
            if a>b:n=d[k];e=np.zeros((n,n));e[np.arange(n),n-1-np.arange(n)]=(-1.)**np.arange(n);g=np.moveaxis(np.tensordot(e,g,(1,k+1)),0,k+1)
        G.append(g)
    nm={};lab=iter('abcdefghijklmnopqrstuvwxyz');sub=[]
    for a in range(5):
        t=''
        for k in(1,2,3,4):
            q=frozenset((a,(a+k)%5))
            if q not in nm:nm[q]=next(lab)
            t+=nm[q]
        sub.append(t)
    y=np.einsum(','.join('VWXYZ'[a]+sub[a] for a in range(5))+'->VWXYZ',*G,optimize='greedy');f.bilinear();return f,y/np.linalg.norm(y),G
if __name__=='__main__' and argv[1]=='check':
    for J,K in((1,1),(2,2),(3,3),(4,2),(2,4),(3,1),(1,3),(3,5),(4,4)):
        try:f,y,G=direct(J,K)
        except AssertionError:print(J,K,'no such body');continue
        h=lambda f,y:float(np.vdot(y,f.act(y)));q=Five(J,K);print(J,K,'disagreement of the glued state: slow %.10f'%h(f,y),'fast %.10f'%h(q,q.glued()),'| least of all: slow %.8f'%np.linalg.eigvalsh(np.array([f.act(e).ravel() for e in np.eye(y.size)]))[0] if y.size<1100 else '',end=' ');print('fast %.8f'%np.linalg.eigvalsh(np.array([q.act(e).ravel() for e in np.eye(y.size)]))[0] if y.size<1100 else '',flush=True)
HELD=[(17,17),(16,16),(15,15),(14,14),(14,16),(15,13),(13,13),(13,15),(14,12),(12,14),(13,11),(12,10)]
START=(.37965732627283656,2.3911010752322315)# height and start, from the ten pilots with 9 halves or more and a difference of two at most
def job(j):s=Five(*j);t=time.time();r=s.least();N=(4*j[1]+6*j[0])/20+.5;return dict(r,S=s.size_turn(),N=N,seen=r['part']*N**2.25,seconds=time.time()-t)
def fit(S,y):# the best height and start for a given sum of turns
    best=(9.,0,0)
    for f in np.linspace(0,math.pi,361):c=abs(np.cos(S-f));A=(c@y)/(c@c);best=min(best,(math.sqrt(np.mean((A*c-y)**2))/A if A>0 else 9.,A,f))
    return best
if __name__=='__main__' and argv[1]=='foretell':
    for j in sorted(HELD):s=Five(*j);print(j,'foretold %.3f'%(START[0]*abs(math.cos(s.size_turn()-START[1]))))
if __name__=='__main__' and argv[1]=='run':
    from multiprocessing import Pool
    with Pool(4) as p:A=p.map(job,HELD,chunksize=1)
    json.dump(A,open(f'{HERE}/the_turn_runs.json','w'),indent=1);print('done',len(A),'longest',round(max(a['seconds'] for a in A)))
if __name__=='__main__' and argv[1]=='score':
    R=json.load(open(f'{HERE}/the_turn_runs.json'));S=np.array([r['S'] for r in R]);y=np.array([r['seen'] for r in R]);w=START[0]*abs(np.cos(S-START[1]));off=(y-w)/START[0];rms=float(np.sqrt(np.mean(off**2)));L=np.linspace(.5,1.5,2001);q=np.array([fit(l*S,y)[0] for l in L]);l=float(L[q.argmin()]);still=float(np.std(y)/np.mean(y))
    V='nothing is said' if still<.25 else 'yes' if rms<=.10 and abs(off).max()<=.25 and abs(l-1)<=.015 else 'no' if rms>=.30 else 'not decided'
    json.dump(dict(size_times_turn_is_there=V,off=rms,off_most=float(abs(off).max()),best_factor_of_the_turn=l,off_at_best=float(q.min()),off_if_nothing_turns=still,cases=[dict(J=r['J'],K=r['K'],foretold=float(a),seen=r['seen'],least=r['least']) for r,a in sorted(zip(R,w),key=lambda x:(x[0]['J'],x[0]['K']))]),open(f'{HERE}/the_turn.json','w'),indent=1);d=json.load(open(f'{HERE}/the_turn.json'));print({k:v for k,v in d.items() if k!='cases'});[print(c['J'],c['K'],'foretold %.3f seen %.3f'%(c['foretold'],c['seen'])) for c in d['cases']]
