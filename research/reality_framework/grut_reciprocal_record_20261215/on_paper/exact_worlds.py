"""Which worlds obey the three laws exactly, and in which of them does the order of moves matter? For ONE_TWO_THREE.md. Worlds made of a finite set of turns: a place is a turn, and a move is the same turn done everywhere. Exact, seconds.    python exact_worlds.py"""
import sys,itertools as it;sys.argv=['x','n'];import one_two_three as w;np=w.np;o=w.o;r=w.r;c=w.c
def mul(a,b):p,q=a[...,0],b[...,0];u,v=a[...,1:],b[...,1:];return np.concatenate([(p*q-(u*v).sum(-1))[...,None],p[...,None]*v+q[...,None]*u+np.cross(u,v)],-1)
s=2**-.5;f=(1+5**.5)/2;I=np.eye(4)
Q8=[x*e for x in(1,-1) for e in I];T24=Q8+[np.array(x)/2 for x in it.product((1,-1),repeat=4)]
O48=T24+[s*(a*I[i]+b*I[j]) for i in range(4) for j in range(i) for a in(1,-1) for b in(1,-1)]
even=[p for p in it.permutations(range(4)) if sum(a>b for i,a in enumerate(p) for b in p[i+1:])%2==0]
I120=T24+[np.array([0,a/2,b*f/2,d/(2*f)])[list(p)] for p in even for a in(1,-1) for b in(1,-1) for d in(1,-1)]
def classes(G):# turns that differ only by where one looks from. A move must treat them alike, else it would prefer a direction
    G=np.array(G);left=list(range(len(G)));out=[]
    while left:
        g=G[left[0]];C={int(np.argmin(((G-mul(mul(h,g),h*np.array([1,-1,-1,-1])))**2).sum(1))) for h in G};C|={int(np.argmin(((G-G[i]*np.array([1,-1,-1,-1]))**2).sum(1))) for i in C};out.append(sorted(C));left=[i for i in left if i not in C]
    return G,out
def world(T):x=w.World.__new__(w.World);x.T=np.array(T);x.k,x.n=x.T.shape;x.z=2*x.k;x.laws=3;x.set();return x
def tell(name,x):
    T=x.T;k=x.k;e=x.cost(True);l=r.low(x.A) if x.n>9 else None;pairs=[(a,b) for a in range(k) for b in range(a)];same=np.mean([(T[a][T[b]]==T[b][T[a]]).mean() for a,b in pairs]) if pairs else 1.
    print(name,'| places',x.n,'contacts',int(x.A.sum(1)[0]),'| cost of one, two, three',np.round(np.array(e)/x.n,4)+0.,'| lowest tones alike',l and l['alike'],l and l['tones'][:6],'| moves whose order does not matter %.0f%%'%(100*same))
if __name__=='__main__':
    for nm,G in(('8 turns',Q8),('24 turns',T24),('48 turns',O48),('120 turns',I120)):
        G,C=classes(G);n=len(G);print(nm,'kinds of move and how many contacts each gives:',[(round(float(G[c0[0]][0]),3),len(c0)) for c0 in C if len(c0)>1])
        for c0 in C:
            if len(c0)<2 or len(c0)>12:continue
            half=[];[half.append(i) for i in c0 if not any(np.allclose(G[i]*np.array([1,-1,-1,-1]),G[j]) for j in half)];T=[[int(np.argmin(((G-mul(g,G[i]))**2).sum(1))) for g in G] for i in half]
            if 2*len(half)!=len(c0):continue
            x=world(T);seen={0};todo=[0]
            while todo:
                for j in np.nonzero(x.A[todo.pop()])[0]:
                    if j not in seen:seen.add(int(j));todo.append(int(j))
            if len(seen)==n:tell('   '+nm,x)
    n=48
    for k in(2,3):tell(f'a circle, {k} moves',world([(np.arange(n)+s)%n for s in range(1,k+1)]))
    a=np.arange(49);tell('a torus, 2 moves',world([(a//7)*7+(a%7+1)%7,(a+7)%49]))
    a=np.arange(125);tell('a flat closed space, 3 moves',world([(a//5)*5+(a%5+1)%5,(a//25)*25+(a%25+5)%25,(a+25)%125]))
