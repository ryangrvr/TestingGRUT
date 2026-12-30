"""Five in a ring, the golden ratio, and whether second-hand relations give the two speeds that the sky asks for.   python five.py"""
import json,itertools
import numpy as np
from scipy.linalg import expm
out={};phi=(1+5**.5)/2
# ---- 1. the review --------------------------------------------------------------------------------------
A=np.zeros((5,5));[A.__setitem__((i,(i+s)%5),1) for i in range(5) for s in(1,-1)]
print('A^2+A = 1+all ones:',np.array_equal(A@A+A,np.eye(5)+1));w=np.sqrt(np.linalg.eigvalsh(2*np.eye(5)-A));print('ratio of the two tones / golden ratio: %.15f'%(w[4]/w[1]/phi))
count=0
for n in range(2,7):                                     # every simple graph with up to 6 places: x = 1 - x*x on every balanced pattern?
    E=list(itertools.combinations(range(n),2));P=np.eye(n)-1/n
    for m in range(1<<len(E)):
        B=np.zeros((n,n))
        for k,(i,j) in enumerate(E):
            if m>>k&1:B[i,j]=B[j,i]=1
        if np.abs((B@B+B-np.eye(n))@P).max()<1e-9:count+=1;assert n==5 and np.all(B.sum(0)==2)
print('graphs with 2 to 6 places that obey it:',count,'(all of them the ring of five; it can be labelled in 12 ways)')
t=np.linspace(0,200,4001)[:,None];j=np.arange(5);th=2*np.pi*j/5;x=np.cos(th-t)+np.cos(2*th-phi*t)
print('sum always 0: %.0e; pair averages fixed: %.0e; three together: %.0e'%(abs(x.sum(1)).max(),max(abs((x*np.roll(x,r,1)).mean(1)-(1 if r==0 else -.25)).max() for r in range(5)),abs((x**3).mean(1)-.75*(np.cos((2-phi)*t[:,0])+np.cos((1+2*phi)*t[:,0]))).max()))
# how badly two rhythms miss each other: q*|q r - p| at its worst returns
for nm,r in(('golden',phi),('root of 2',2**.5),('e',np.e),('pi',np.pi)):print('two rhythms with ratio',nm,': closest return, weighted with the time it takes: %.3f'%min(q*abs(q*r-round(q*r)) for q in range(2,20000)))
# ---- 2. second-hand relations as the slow ones --------------------------------------------------------------
# balanced states of the ring; a step takes one from i to j and sets free d = n_i-n_j-1. Barrier b/d^3 between neighbours. Between second neighbours
# two walls have to form at once: twice the tension, 16 times the barrier. One number: b.
def states(top):return [s for s in itertools.product(range(-top,top+1),repeat=5) if sum(s)==0]
class Ring:
    def __init__(s,start,b,second=16.):
        ix={};todo=list(start);ev={}
        for q in todo:
            if q in ix:continue
            ix[q]=len(ix);ev[q]=[]
            for i in range(5):
                for k in range(5):
                    d=q[i]-q[k]-1
                    if i!=k and d>0:
                        r=list(q);r[i]-=1;r[k]+=1;h=min((i-k)%5,(k-i)%5);ev[q].append((tuple(r),np.exp(b*(1-(1 if h==1 else second)/d**3))));todo.append(tuple(r))
        order=sorted(ix,key=lambda q:sum(v*v for v in q));s.ix={q:i for i,q in enumerate(order)};n=len(order);s.E=np.array([sum(v*v for v in q)/2 for q in order]);s.A=np.zeros((n,n))
        s.ev=[(s.ix[q],s.ix[c],r) for q in order for c,r in ev[q]];s.a,s.c,s.r=(np.array(v) for v in zip(*s.ev));s.out=np.bincount(s.a,s.r,n)
        s.Q=np.zeros((n,n));np.add.at(s.Q,(s.a,s.c),s.r);P=s.Q.copy();s.Q[np.arange(n),np.arange(n)]-=s.out
        for i in range(1,n):                             # Int E_i E_j dt, from below, with positive terms only
            v=np.zeros(n);w=P[i,:i]@s.A[:i]
            for j in range(1,i+1):v[j]=(s.E[i]*s.E[j]+w[j]+P[j,:j]@v[:j])/(s.out[i]+s.out[j]);s.A[i,j]=s.A[j,i]=v[j]
    def slope(s,n):                                      # derivative written out, no small differences
        M=s.E@n;I=s.A@n;d=I[s.a]-I[s.c];F=n@I;W=np.sum(s.r*n[s.a]*d*d);g=np.bincount(s.a,s.r*d,len(n));I1=-s.E*M+g;n1=s.Q.T@n;d1=I1[s.a]-I1[s.c];S=-s.E@n1
        return F/M**2*(np.sum(s.r*(n1[s.a]*d*d+2*n[s.a]*d*d1))/W+2*S/M),M,F,S
def history(start,b,second=16.):
    """along the whole way down: own time, (color-1) x steps left, M, F, S"""
    R=Ring(start,b,second);n=np.zeros(len(R.E));[n.__setitem__(R.ix[q],1.) for q in start];x=np.r_[0,10**np.linspace(-3,3.2,150)];t0=0;L=[]
    for t in x:
        n=np.maximum(expm(R.Q.T*(t-t0))@n,0);t0=t
        if R.E@n<1e-9 or not (n>0).any():break
        L.append((t,)+R.slope(n))
    L=np.array(L);return L[np.isfinite(L).all(1)]
def sky(L,N=55):
    """for each moment as the one that we see with N steps left: color, how fast it changes per step, and whether space speeds up without a break"""
    t,h,M,F,S=L.T;o=[]
    for i in range(1,len(t)-1):
        k=F[i]/N;col=1+k*h[i]/F[i];run=(k*h[i+1]/F[i+1]-k*h[i-1]/F[i-1])/((F[i-1]-F[i+1])/k);e=k*S[i:]/(2*M[i:]**3)>1;j=np.argmax(e) if e.any() else len(e);o.append((col,run,bool(e[j:].all()),t[i],h[i]))
    return o
one=[s for s in states(1) if sorted(s)==[-1,-1,0,1,1]]
print('check, single pairs: %.3f (-1/2)'%history([(1,-1,0,0,0)],0.)[0][1])
print('allowed by the sky: color 0.962 to 0.979, change per step -0.018 to 0.017 (two sigma, Planck or ACT)')
for nm,st in(('two plus, two minus, one empty',one),('every balanced state with -1, 0, 1',[s for s in states(1) if any(s)]),('every balanced state with -2 to 2',[s for s in states(2) if any(s)])):
    hit=[];low=(9,);sm=(9,)
    for b in(0,.03,.06,.1,.15,.2,.25,.3,.35,.4,.5,.6,.7,.8):
        for c,r,u,t,h in sky(history(st,b)):
            if .962<=c<=.979 and abs(r)<abs(sm[0]):sm=(r,c,b,u,t)
            if .962<=c<=.979 and -.018<=r<=.017:hit.append((c,r,b,u,t))
            if abs(r)<.002 and c<low[0]:low=(c,r,b,u,t)
    out[nm]=dict(allowed=len(hit),unbroken=sum(x[3] for x in hit),steadiest=[float(v) for v in sm],reddest_steady=[float(v) for v in low]);print(nm,': moments that fit the sky',len(hit),', of them without a break',sum(x[3] for x in hit),'| steadiest with the right color: color %.4f change %.4f barrier %.2f unbroken %s'%sm[:4],'| reddest steady one: %.4f at barrier %.2f'%(low[0],low[2]),flush=True)
json.dump(out,open('five.json','w'),indent=1)
