"""Every world of up to 60 places that can be made from shuffles of up to five things, or from turns: moves that carry all equally far, with order that matters. For ONE_TWO_THREE.md, section 5. How many contacts, how many tones alike? Exact.    python exact_worlds_all.py"""
import itertools as it,numpy as np,sys
sys.argv=['x','n'];import exact_worlds as e
mul=lambda a,b:tuple(a[i] for i in b)
def close(gens):
    n=len(gens[0]);G={tuple(range(n))};todo=list(G)
    while todo:
        x=todo.pop()
        for g in gens:
            y=mul(x,g)
            if y not in G:G.add(y);todo.append(y)
    return sorted(G)
def table_turns(Q):G=np.array(Q);return [[int(np.argmin(((G-e.mul(a,b))**2).sum(1))) for b in G] for a in G]
def table_perm(G):ix={g:i for i,g in enumerate(G)};return [[ix[mul(a,b)] for b in G] for a in G]
def study(name,M):
    M=np.array(M);n=len(M);one=[i for i in range(n) if (M[i]==np.arange(n)).all()][0];inv=[int(np.nonzero(M[i]==one)[0][0]) for i in range(n)];left=set(range(n))-{one};C=[]
    while left:a=min(left);c={int(M[M[h][a]][inv[h]]) for h in range(n)};c|={inv[x] for x in c};left-=c;C.append(sorted(c))
    C=[c for c in C if not any(inv[x]==x for x in c)]# a move that is its own way back gives and receives over one link. Not in these worlds
    out=[]
    for k in range(1,4):
        for u in it.combinations(C,k):
            S=sum(u,[]);z=len(S)
            if z>12 or (M[np.ix_(S,S)]==M[np.ix_(S,S)].T).all():continue
            seen={one};todo=[one]
            while todo:
                x=todo.pop()
                for y in M[x][S]:
                    if int(y) not in seen:seen.add(int(y));todo.append(int(y))
            if len(seen)<n:continue
            A=np.zeros((n,n));[A.__setitem__((i,M[i][S]),1.) for i in range(n)];l=np.linalg.eigvalsh(z*np.eye(n)-A);t=int((abs(l-l[1])<1e-8).sum());out.append((z,t,round(float(l[1+t]/l[1]),2) if 1+t<n else None))
    if out:print(name,'| places',n,'| contacts, tones alike, jump:',sorted(set(out)))
if __name__=='__main__':
    for nm,Q in(('8 turns',e.Q8),('24 turns',e.T24),('48 turns',e.O48)):study(nm,table_turns(Q))
    P=list(it.permutations(range(5)));seen=set();rng=np.random.default_rng(0)
    P=[p for n in(5,) for p in P]
    for a,b in it.combinations_with_replacement(P[1:],2):
        G=close([a,b])
        if len(G)>60 or len(G)<3:continue
        o=[]
        for g in G:
            k,x=1,g
            while x!=tuple(range(5)):x=mul(x,g);k+=1
            o.append(k)
        key=(len(G),tuple(sorted(o)))
        if key in seen:continue
        seen.add(key);study('shuffles '+str(len(G)),table_perm(G))
    # circles with something added, 12 to 40 places
    for m in range(3,11):
        w=np.pi/m;Q=[np.array([np.cos(w*k),0,0,np.sin(w*k)]) for k in range(2*m)]+[np.array([0,np.cos(w*k),np.sin(w*k),0]) for k in range(2*m)];study(f'circle of {2*m} with something added',table_turns(Q))
