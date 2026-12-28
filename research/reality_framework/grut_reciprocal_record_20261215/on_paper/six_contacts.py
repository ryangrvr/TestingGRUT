"""How many contacts does a world of turns need? For SOUND_OF_ZERO.md, sections 5 and 6. The worlds of holds_a_turn.py, but every place gives to two or to three, and receives as many.
python six_contacts.py real     the real spaces to compare with; writes six_contacts_real.json
python six_contacts.py pilot    grown worlds, looked at and not frozen
python six_contacts.py starts   a real space and a grown world under the same law for long: where does each end?"""
import sys,os,json,time
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);ARG=list(sys.argv);sys.argv=['x','n'];import holds_a_turn as h;np=h.np;o=h.o;WANDER=True
SIZES=(50,100,140);SEEN={}
def loud(name,n,z):# as in holds_a_turn.py. The heights of pitch go with the number of contacts, so that worlds with four and with six are asked the same
    if (name,n,z) not in SEEN:p,m,_,_=h.LISTS[name];k=np.arange(30);l=np.repeat(p(k),m(k))[:n];l=l*z*n/l.sum();SEEN[name,n,z]=np.array([np.exp(-o.TS[:,None]*4/z*g*l).mean(1) for g in h.STRETCH])
    return SEEN[name,n,z]
class World(o.World):
    def __init__(w,links,name,z):
        w.name=name;w.law='';w.z=z;w.L=[tuple(x) for x in links];w.n=1+max(max(x) for x in w.L);w.A=np.zeros((w.n,)*2)
        for a,b in w.L:w.A[a,b]=w.A[b,a]=1
        w.E=w.cost()
    def cost(w):
        if w.name=='free':return 0.
        l,U=np.linalg.eigh(np.diag(w.A.sum(1))-w.A);K=(U*U)@np.exp(-np.outer(l,o.TS*4/w.z));m=K.mean(0);e=((K/m-1)**2).sum()
        if w.name!='no list':e+=w.n*((m/loud(w.name,w.n,w.z)-1)**2).sum(1).min()
        return float(e)
    def grow(w,rng):# a new place comes to lie between two links that are near each other, or three
        while 1:
            i=rng.integers(len(w.L));a,b=w.L[i];pick=[i];ends={a,b};near=np.nonzero(w.A[a]+w.A[b])[0]
            q=[j for j,(c,d) in enumerate(w.L) if j!=i and (c in near or d in near)];rng.shuffle(q)
            for j in q:
                c,d=w.L[j]
                if len(pick)<w.z//2 and not {c,d}&ends:pick.append(j);ends|={c,d}
            if len(pick)==w.z//2:break
        y=w.n;w.n+=1;B=np.zeros((w.n,)*2);B[:y,:y]=w.A;w.A=B
        for j in pick:
            a,b=w.L[j];w.A[a,b]=w.A[b,a]=0;w.A[a,y]=w.A[y,a]=w.A[y,b]=w.A[b,y]=1;w.L[j]=(a,y);w.L.append((y,b))
        w.E=w.cost()
    def wander(w,T,rng):# a place goes out here and comes in there, if the law allows it. What came to it now passes on without it
        y=int(rng.integers(w.n));come=[j for j,(a,b) in enumerate(w.L) if b==y];go=[j for j,(a,b) in enumerate(w.L) if a==y];rng.shuffle(go);new=[(w.L[i][0],w.L[j][1]) for i,j in zip(come,go)]
        if any(a==b or w.A[a,b] for a,b in new) or len({frozenset(x) for x in new})<len(new):return False
        old=w.L,w.A,w.E;A=w.A.copy();A[y]=A[:,y]=0
        for a,b in new:A[a,b]=A[b,a]=1
        out=set(come)|set(go);L=[x for j,x in enumerate(w.L) if j not in out]+new
        for _ in range(20):# three links, or two, that lie near each other
            i=int(rng.integers(len(L)));a,b=L[i];pick=[i];ends={a,b};near=A[a]+A[b]>0;q=[j for j,(c,d) in enumerate(L) if j!=i and (near[c] or near[d])];rng.shuffle(q)
            for j in q:
                c,d=L[j]
                if len(pick)<w.z//2 and not {c,d}&ends:pick.append(j);ends|={c,d}
            if len(pick)==w.z//2:break
        else:return False
        for j in pick:a,b=L[j];A[a,b]=A[b,a]=0;A[a,y]=A[y,a]=A[y,b]=A[b,y]=1;L[j]=(a,y);L.append((y,b))
        w.L,w.A=L,A;w.E=w.cost()
        if w.E<=old[2] or rng.random()<np.exp((old[2]-w.E)/T):return True
        w.L,w.A,w.E=old;return False
def start(name,z,rng,n=14):
    w=World([(i,(i+s)%n) for s in range(1,z//2+1) for i in range(n)],name,z)
    for _ in range(200):w.move(1.,rng)
    return w
def real(kind,n,z,rng):# places spread evenly over a sheet or a solid without an edge, and joined to what is near. As many contacts for every place
    d=3 if kind=='directions' else 4;x=rng.normal(size=(n,d));x/=np.linalg.norm(x,axis=1)[:,None]
    for t in range(60):D=x[:,None]-x[None];r=(D**2).sum(-1)+np.eye(n);f=(D/r[...,None]**2).sum(1);x+=.25*n**(-1/(d-1))*f/np.linalg.norm(f,axis=1).max()*(1-t/60);x/=np.linalg.norm(x,axis=1)[:,None]
    C=x@x.T;w=World([(i,(i+s)%n) for s in range(1,z//2+1) for i in range(n)],'free',z);L=w.L;A=w.A;M=400*n;R=rng.integers(len(L),size=(M,2));V=rng.random((M,2))
    for t in range(M):
        i,j=R[t];a,b=L[i];c,e=L[j]
        if V[t,1]<.5:c,e=e,c# here arrows do not matter
        if len({a,b,c,e})<4 or A[a,e] or A[c,b]:continue
        g=C[a,e]+C[c,b]-C[a,b]-C[c,e]
        if g>=0 or V[t,0]<np.exp(g/(.3*(1-t/M)**2+1e-4)):
            for p,q,v in((a,b,0),(c,e,0),(a,e,1),(c,b,1)):A[p,q]=A[q,p]=v
            L[i],L[j]=(a,e),(c,b)
    return A
def product(A,q):# do the q lowest tones multiply as turns or directions do? Their products, taken two by two, should be the next tones. The test is the reviewer's. 1 is all
    l,U=np.linalg.eigh(np.diag(A.sum(1))-A);k=q*(q+1)//2-1;x=U[:,1:q+1];x=x/np.linalg.norm(x,axis=1)[:,None];Q=(np.einsum('ij,ik->ijk',x,x)-np.eye(q)/q).reshape(len(A),-1);u,s,_=np.linalg.svd(Q,full_matrices=False);return float(np.linalg.norm(U[:,q+1:q+1+k].T@u[:,:k])**2/k)
def refs(j):
    kind,z,n,s=j;rng=np.random.default_rng(1000*n+10*z+s+(5 if kind=='turns' else 0));A=real(kind,n,z,rng);B=o.mixed(A,rng);q=h.LISTS[kind][2];return kind,z,n,o.hops(A),o.hops(B),product(A,q),product(B,q)
def film(j):
    name,z,seed,sizes=j;t=time.time();rng=np.random.default_rng(seed);w=start(name,z,rng);q=h.LISTS.get(name,h.LISTS['turns'])[2];out=[];per=o.PER*z//4
    while w.n<sizes[-1]:
        w.grow(rng)
        for k in range(per):(w.wander if WANDER and k%4==0 else w.move)(.1*(1-.8*k/per),rng)
        if w.n in sizes:l=np.linalg.eigvalsh(np.diag(w.A.sum(1))-w.A);out.append(dict(places=w.n,hops=o.hops(w.A),cost=w.E/w.n,product=product(w.A,q),lowest=(l[1:15]/l[1:q+1].mean()).round(3).tolist()))
    x,uneven,_=h.held(w.A,q);A0=w.A.copy();done=0
    while done<w.n*z/2 and time.time()-t<100:e=w.L.copy();w.move(.02,rng);done+=e!=w.L
    b=h.held(w.A,q)[0];i=np.triu_indices(w.n,1);return dict(name=name,contacts=z,seed=seed,sizes=out,uneven=uneven,keeps=float(np.corrcoef((x@x.T)[i],(b@b.T)[i])[0,1]),same_links=float((w.A*A0).sum()/A0.sum()),seconds=time.time()-t)
def real_world(name,n,z,rng):
    A=real(name,n,z,rng);w=World([(i,(i+s)%n) for s in range(1,z//2+1) for i in range(n)],name,z);adj={i:list(np.nonzero(A[i])[0]) for i in range(n)};L=[]
    for s in range(n):
        while adj[s]:
            v=s
            while adj[v]:u=adj[v].pop();adj[u].remove(v);L.append((v,u));v=u
    w.L=[tuple(map(int,x)) for x in L];w.A=A.copy();w.E=w.cost();return w
def starts(j):
    name,z,how,seed,T=j;t=time.time();rng=np.random.default_rng(seed);n=100;q=h.LISTS[name][2]
    if how=='real':w=real_world(name,n,z,rng)
    else:
        w=start(name,z,rng);per=250*z//4
        while w.n<n:
            w.grow(rng)
            for k in range(per):(w.wander if k%4==0 else w.move)(.1*(1-.8*k/per),rng)
    out=[(round(w.E/n,3),round(product(w.A,q),2))];S=[]
    while time.time()-t<80:
        for k in range(100):(w.wander if k%4==0 else w.move)(T,rng)
        S.append((w.E/n,product(w.A,q),o.hops(w.A)))
    S=np.array(S);h=len(S)//6;return j,len(S)*100,out+[tuple(S[i*h:(i+1)*h].mean(0).round(3).tolist()) for i in range(6)]
if __name__=='__main__' and ARG[1]=='starts':
    with o.Pool(4) as p:
        for r in p.imap(starts,[('turns',z,how,1,.05) for z in(6,4) for how in('real','grown')]):print(*r[0],'moves',r[1],r[2],flush=True)# cost, multiplication, steps, in six stretches of time
if __name__=='__main__' and ARG[1]=='real':
    with o.Pool(4) as p:R=p.map(refs,[(k,z,n,s) for n in SIZES[::-1] for k in('turns','directions') for z in(4,6) for s in range(6)],chunksize=1)
    T={f'{k} {z} {n}':[float(np.mean([r[i] for r in R if r[:3]==(k,z,n)])) for i in(3,4,5,6)] for k in('turns','directions') for z in(4,6) for n in SIZES};json.dump(T,open(f'{HERE}/six_contacts_real.json','w'),indent=1);[print(k,np.round(v,2)) for k,v in T.items()]
def show(r,T):print(r['name'],r['contacts'],'%.0fs'%r['seconds'],'uneven %.2f keeps %.2f same %.2f'%(r['uneven'],r['keeps'],r['same_links']),*['\n   %d cost %.3f hops %.2f real %.2f net %.2f between %.2f product %.2f real %.2f net %.2f '%((x['places'],x['cost'],x['hops'])+(lambda v:(v[0],v[1],(x['hops']-v[1])/(v[0]-v[1]),x['product'],v[2],v[3]))(T[f"{r['name']} {r['contacts']} {x['places']}"]))+str(x['lowest']) for x in r['sizes']],flush=True)
if __name__=='__main__' and ARG[1]=='pilot':
    T=json.load(open(f'{HERE}/six_contacts_real.json'))
    with o.Pool(4) as p:
        for r in p.imap(film,[(a,z,s,SIZES) for s in(41,) for a in('turns','directions') for z in(6,4)]):show(r,T)
