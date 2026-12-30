"""The joints of the one model, for THE_ONE_MODEL.md. Sides are made of halves: a side of size j has 2j of them, all alike.
python one_model.py joints    exact, some seconds
python one_model.py matter    a turn that does not close: pilot at small sizes
python one_model.py run       the frozen test at larger sizes; writes one_model_runs.json
python one_model.py score     once; writes one_model.json"""
import sys,os,json,math
import numpy as np
from functools import lru_cache
from fractions import Fraction as Fr
HERE=os.path.dirname(os.path.abspath(__file__));ARG=list(sys.argv);F=lru_cache(None)(math.factorial)
def six(a,b,c,d,e,f):# the overlap of two ways to pair four sides that are zero: {a b c; d e f}, sizes doubled. Whole numbers until the last step
    T=((a,b,c),(a,e,f),(d,b,f),(d,e,c))
    for x,y,z in T:
        if (x+y+z)%2 or z>x+y or z<abs(x-y):return 0.
    tri=lambda x,y,z:Fr(F((x+y-z)//2)*F((x-y+z)//2)*F((-x+y+z)//2),F((x+y+z)//2+1));lo=max(sum(t)//2 for t in T);hi=min((a+b+d+e)//2,(b+c+e+f)//2,(a+c+d+f)//2);s=0
    for k in range(lo,hi+1):s+=Fr((-1)**k*F(k+1),math.prod(F(k-sum(t)//2) for t in T)*F((a+b+d+e)//2-k)*F((b+c+e+f)//2-k)*F((a+c+d+f)//2-k))
    p=math.prod((tri(*t) for t in T),start=Fr(1));q=s*s*p;return math.copysign(math.sqrt(q.numerator/q.denominator) if q else 0.,s)
def spin(j2):n=j2+1;m=j2/2-np.arange(n);P=np.diag(np.sqrt(j2/2*(j2/2+1)-m[1:]*(m[1:]+1)),1);return (P+P.T)/2,(P-P.T)/2j,np.diag(m)+0j
def zeros(J):# all ways in which sides of these sizes add up to zero, and the size of sides as arrows seen from there
    n=[j+1 for j in J];S=[[np.kron(np.kron(np.eye(int(np.prod(n[:i]))),s),np.eye(int(np.prod(n[i+1:])))) for s in spin(j)] for i,j in enumerate(J)];Q=sum(sum(S[i][a] for i in range(len(J)))@sum(S[i][a] for i in range(len(J))) for a in range(3));w,v=np.linalg.eigh(Q);return v[:,w<1e-8],S
def solid(L):# a body with six edges: L[i][j] between corners. Its volume and the angles between walls, outside, at each edge
    G=np.array([[ (L[0][i]**2+L[0][j]**2-L[i][j]**2)/2 for j in(1,2,3)] for i in(1,2,3)]);d=np.linalg.det(G)
    if d<=0:return None
    x=np.vstack([np.zeros(3),np.linalg.cholesky(G)]);V=math.sqrt(d)/6;N=[]
    for i in range(4):p=[x[k] for k in range(4) if k!=i];n=np.cross(p[1]-p[0],p[2]-p[0]);n/=np.linalg.norm(n);N.append(n if n@(x[i]-p[0])<0 else -n)
    return V,{(i,j):math.acos(max(-1,min(1,N[k]@N[l]))) for i in range(4) for j in range(i+1,4) for k,l in[[z for z in range(4) if z not in(i,j)]]}
def joints():
    print('1. Four halves that are zero');V,S=zeros((1,1,1,1));P=lambda A:V.conj().T@A@V;dot=lambda i,j:sum(S[i][a]@S[j][a] for a in range(3));vol=sum(e*S[0][a]@S[1][b]@S[2][c] for a,b,c,e in((0,1,2,1),(1,2,0,1),(2,0,1,1),(0,2,1,-1),(2,1,0,-1),(1,0,2,-1)));u,v=P(dot(0,1)),P(dot(1,2));C=u@v-v@u;W=P(vol);k=np.vdot(W,C)/np.vdot(W,W);print('   first contact 12 then 23, minus the other order = ',np.round(k,6),'x the volume, miss %.0e'%np.abs(C-k*W).max(),'| volume (three arrows) takes the values',np.round(np.linalg.eigvalsh(W),4))
    for j in(1,2,3,4):
        V,S=zeros((j,)*4);W=V.conj().T@sum(e*S[0][a]@S[1][b]@S[2][c] for a,b,c,e in((0,1,2,1),(1,2,0,1),(2,0,1,1),(0,2,1,-1),(2,1,0,-1),(1,0,2,-1)))@V;m=np.linalg.eigvalsh(W).max();A=(j+1)/2;print('   sides of',j,'halves:',V.shape[1],'ways; largest volume over that of the even body with such walls %.3f'%math.sqrt(m/(A**3*math.sqrt(16/27))))
    print('2. The overlap of two pairings, for the body with edges (j+1/2), against cos(sum of size times turn + pi/4)/sqrt(12 pi V)')
    for s in(2,4,8,16,32):
        w=[];
        for J in((4,5,5,4,5,5),(6,5,7,4,6,5),(5,5,6,5,6,5),(7,6,5,5,6,7)):
            a,b,c,d,e,f=[2*x*s//2*1 for x in J];
            if any((x+y+z)%2 for x,y,z in((a,b,c),(a,e,f),(d,b,f),(d,e,c))):a,b,c,d,e,f=[2*x for x in(a,b,c,d,e,f)]
            q=lambda x:(x+1)/2;L=[[0]*4 for _ in range(4)]
            for (i,j),x in {(0,1):a,(0,2):b,(1,2):c,(2,3):d,(1,3):e,(0,3):f}.items():L[i][j]=L[j][i]=q(x)
            V_,T=solid(L);R=sum(L[i][j]*t for (i,j),t in T.items());amp=1/math.sqrt(12*math.pi*V_);w.append(abs(six(a,b,c,d,e,f)-amp*math.cos(R+math.pi/4))/amp)
        print('   sides of about',10*s,'halves: worst miss over the size of the wave %.4f'%max(w))
    print('3. Which weights make a cut invisible?')
    a,b,c,d=6,8,7,9;X=[x for x in range(0,40) if (a+b+x)%2==0 and (c+d+x)%2==0 and abs(a-b)<=x<=a+b and abs(c-d)<=x<=c+d];Y=[y for y in range(0,40) if (a+d+y)%2==0 and (b+c+y)%2==0 and abs(a-d)<=y<=a+d and abs(b-c)<=y<=b+c];M=np.array([[six(a,b,x,c,d,y) for y in Y] for x in X]);R=np.array([M[:,i]*M[:,j] for i in range(len(Y)) for j in range(len(Y))]);t=np.array([1/(Y[i]+1) if i==j else 0 for i in range(len(Y)) for j in range(len(Y))]);w,res,rk,_=np.linalg.lstsq(R,t,rcond=None);print('   sums over a cut give back what was cut for one choice only (rank',rk,'of',len(X),'):',np.round(w,9).tolist(),'miss %.0e'%np.abs(R@w-t).max())
    def five(wt):# two bodies on a wall against three bodies round a new edge
        A=dict(j1=6,j2=7,j3=8,l1=7,l2=8,l3=9,k1=8,k2=7,k3=6)
        o=A;a,b,c,d,e,f,g,h,j=6,8,6,8,6,8,8,6,8;L=six(a,b,c,d,e,f)*six(a,b,c,g,h,j);S_=0;s=a+b+c+d+e+f+g+h+j
        for x in range(0,40):S_+=wt(x)*(-1)**((s+x)//2)*six(e,h,x,j,f,a) *six(f,j,x,g,d,b)*six(d,g,x,h,e,c) if (s+x)%2==0 else 0
        return L,S_
    L,Z=five(lambda x:x+1);L2,Z2=five(lambda x:(x+1)*(.5 if x==6 else 1));print('   two bodies %.12f, three round an edge summed over its length %.12f; the same with one kind counting half %.6f'%(L,Z,Z2))
def round_edge(N,s,L,x0,wide):# N bodies round one edge. Their other edges: s halves to both ends, L between neighbours. The edge is prepared at about x0 halves, soft by 'wide'. How strongly does each gap in the turn round it answer? A gap th enters by the turn it makes, e^(i size th), and by nothing else
    X=np.arange(0,2*s+1,2);P=np.array([six(int(x),s,s,L,s,s)*size_of_wave(s,L,x) for x in X]);g=np.exp(-((X-x0)/wide)**2/2)*np.where((N*X//2)%2,-1.,1.)*P**N;T=np.linspace(-np.pi,np.pi,7201);return T,abs(np.exp(1j*np.outer(T,(X+1)/2))@g)
def size_of_wave(s,L,x):# the overlap is a wave of size 1/sqrt(12 pi V). Divided out, so that what is left is only its turning. Outside of ordinary bodies nothing
    a,b,c=(s+1)/2,(L+1)/2,(x+1)/2;r=a*a-b*b/4-c*c/4;return math.sqrt(12*math.pi*b*c*math.sqrt(r)/6) if r>0 else 0.
def angle(s,L,x):a,b,c=(s+1)/2,(L+1)/2,(x+1)/2;r=math.sqrt(a*a-c*c/4);return 2*math.asin(min(1,b/2/r))# how far one body reaches round the edge, if it is an ordinary body with these edges
def gaps(N,s,L,x0,wide):# where it answers, against where it should. All N bodies one way round is the plain case. If some are laid backwards, as mirror images, they count the other way
    T,A=round_edge(N,s,L,x0,wide);f=angle(s,L,x0);w=lambda z:(z+math.pi)%(2*math.pi)-math.pi;should=sorted({round(w(e*(2*math.pi-(N-2*k)*f)),6) for k in range(N+1) for e in(1,-1)});top=[float(T[i]) for i in range(1,len(T)-1) if A[i]>A[i-1] and A[i]>=A[i+1] and A[i]>.05*A.max()];plain=w(2*math.pi-N*f);return dict(bodies=N,sides=s,between=L,edge=x0,plain_gap=plain,found=min(top,key=lambda z:abs(w(z-plain))),miss=min(abs(w(z-plain)) for z in top),all_found=top,worst_of_all=max(min(abs(w(z-q)) for q in should) for z in top))
if __name__=='__main__' and ARG[1]=='joints':joints()
if __name__=='__main__' and ARG[1]=='matter':
    for s,wide in((40,9),(80,14),(160,21)):
        for N,L_,e in((3,1.1,.9),(4,1.,1.),(5,.8,1.),(5,.8,.8)):q=gaps(N,s,2*int(L_*s/2),2*int(e*s/2),wide);print({k:(round(v,3) if isinstance(v,float) else [round(z,2) for z in v] if isinstance(v,list) else v) for k,v in q.items()})
