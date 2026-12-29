"""A whole world without an outside: six cells, fifteen pieces, twenty walls, every piece shared by two cells. What does the law say about its volume? For ITS_OWN_VOLUME.md.
python closed_world.py run     the frozen test; writes closed_world_runs.json
python closed_world.py score   once; writes closed_world.json
python closed_world.py again   closed universes without symmetry; writes closed_uneven_runs.json
python closed_world.py last    once; writes closed_uneven.json"""
import sys,os,json,math,time,itertools as it
argv6=list(sys.argv);HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);sys.argv=['x','n']
import numpy as np
from valleys import Ten,settle,valley,Small,seen,rings,hand,P10
def turnover(x1,o1,x2,o2,I2):# from the way in which one cell looks at a shared piece to the way of the other. x: products of arrows, o: which wall stands where. Fixed by the products alone, up to one sign for all
    n=len(I2);X=lambda x,o,f,g:x[tuple(sorted((o.index(f),o.index(g))))];A=X(x1,o1,o2[0],o2[2]);B=X(x1,o1,o2[0],o2[1]);w,v=np.linalg.eigh(A);v=v[:,np.argsort(w)];d=np.diag(x2[0,2]);assert abs(np.sort(w)-d).max()<1e-6*abs(d).max()+1e-6
    for k in range(1,n):
        if (v[:,k-1]@B@v[:,k])*x2[0,1][k-1,k]<0:v[:,k]*=-1
    assert abs(v.T@B@v-x2[0,1]).max()<1e-6*abs(x2[0,1]).max()+1e-6;return v.T
class World:
    def __init__(s,size,d=6):# size: triangle of three corners -> halves
        s.size=size;s.d=d;s.cells=[];cache={}
        for c in range(6):
            V=[v for v in range(6) if v!=c];j={(a,b):size[tuple(v for k,v in enumerate(V) if k not in(a,b))] for a,b in P10};key=tuple(j[p] for p in P10)
            if key not in cache:
                q=Ten(j);e,v,F=settle(q,np.random.default_rng(1));B=valley(q,F,d);w,u=Small(q,B).lowest(1);u=u[:,0];y=seen(q,B,rings(q)).ravel();cache[key]=(q,B,(u*np.vdot(u,y)).reshape([b.shape[1] for b in B]))
            s.cells.append((V,)+cache[key])
    def whole(s,hands):# all fifteen shared pieces put together. hands: for each cell which of its two mirror images
        T={};G={}
        for c,(V,q,B,w) in enumerate(s.cells):T[c]=w if hands[c]>0 else w.conj()
        for c,e in it.combinations(range(6),2):
            V,q,B,_=s.cells[c];U,r,C,_=s.cells[e];a=V.index(e);b=U.index(c);o1=[V[(a+k)%5] for k in(1,2,3,4)];o2=[U[(b+k)%5] for k in(1,2,3,4)];M=turnover(q.XX[a],o1,r.XX[b],o2,r.I[b]);B1=B[a] if hands[c]>0 else B[a].conj();B2=C[b] if hands[e]>0 else C[b].conj();G[c,e]=(M@B1).T@B2# no conjugate: the two sides of a piece are together zero
        def half(L,R):# three cells, and what they show to the other three
            X={}
            for c in L:
                t=T[c];V=s.cells[c][0]
                if c==L[0]:order=V
                for a,v in enumerate(V):
                    g=G.get((c,v))
                    if g is not None and (v in L or L[0]==0):t=np.moveaxis(np.tensordot(t,g,(a,0)),-1,a)# corrected on 29 December: the pieces shared among the last three cells had been left out
                X[c]=t
            p,q,r=L;lab={}
            def names(c):return ''.join(lab.setdefault(tuple(sorted((c,v))),chr(97+len(lab))) for v in s.cells[c][0])
            n=[names(c) for c in L];out=''.join(lab[tuple(sorted((c,v)))] for c in L for v in R);return np.einsum(f'{n[0]},{n[1]},{n[2]}->{out}',X[p],X[q],X[r],optimize=True)
        A=half((0,1,2),(3,4,5));C=half((3,4,5),(0,1,2))# legs of A: 03 04 05 13 14 15 23 24 25; of C: 30 31 32 40 ...
        return complex(np.vdot(A.conj(),C.transpose(0,3,6,1,4,7,2,5,8)))
    def regge(s):# size times what is missing at each wall, for the body that fits
        tot={t:0. for t in s.size}
        for V,q,_,_ in s.cells:
            for a,b in P10:tot[tuple(v for k,v in enumerate(V) if k not in(a,b))]+=math.pi-q.turn[a,b]
        return sum(s.size[t]/2*(2*math.pi-x) for t,x in tot.items())
def even(n,m=None):m=n if m is None else m;return {t:(m if 0 in t else n) for t in it.combinations(range(6),3)}
FIT=(1,-1,1,-1,1,-1)# the only way in which the mirror images of the six cells go together, and its mirror image
TURN=math.acos(-.25);VOL=math.sqrt(5)/18# volume of the even cell whose ten walls have size j: VOL j^2
def cell(n,d=7):
    s=Ten({p:n for p in P10});e,v,F=settle(s,np.random.default_rng(1));B=valley(s,F,d);w,u=Small(s,B).lowest(1);y=seen(s,B,rings(s));return dict(n=n,part=float(abs(np.vdot(u[:,0],y.ravel()))*(n/2+.5)**2.25*2**.5))
def world(a):
    n,m=a;W=World(even(n,m),5);z=W.whole(FIT);w=np.prod([np.linalg.norm(c[3]) for c in W.cells]);return dict(n=n,m=m,joining=float(abs(z)/w),phase=float(np.angle(z)),whole=float(abs(z)))
def best(n,y,b):# height, start and a part that fades with size are free. b: the price of volume, in the phase of one cell
    out=(9.,)
    for g in np.linspace(-6,6,49):
        S=5*n*TURN+g/(n+1)+b*(n+1)**2
        for f in np.linspace(0,math.pi,91):c=abs(np.cos(S+f));A=(c@y)/(c@c);r=math.sqrt(np.mean((A*c-y)**2))/A if A>0 else 9;out=min(out,(r,A,f,g))
    return out
SIZES=list(range(20,47,2));WORLDS=[(32,32),(36,36),(38,38),(42,42),(30,26),(36,32),(36,40),(38,34),(40,36)]
def uneven(seed,mid):# a closed universe without any symmetry: fifteen edges by chance, and from them the twenty sizes, to the next even number of halves. Its true volume is told as well
    from valleys import sizes2
    g=np.random.default_rng(seed);E={e:math.exp(g.normal()*.05) for e in it.combinations(range(6),2)};a2=4*(mid/2+.5)/3**.5;size={}
    for t in it.combinations(range(6),3):
        p,q,r=[E[e]*a2 for e in it.combinations(t,2)];size[t]=int(2*round((2*math.sqrt((4*p*q-(p+q-r)**2)/16)-1)/2))
    V=0
    for c in range(6):
        k=[v for v in range(6) if v!=c];D=np.zeros((5,5))
        for (i,x),(j,y) in it.combinations(enumerate(k),2):D[i,j]=D[j,i]=E[min(x,y),max(x,y)]*a2
        V+=math.sqrt(np.linalg.det((D[0,1:,None]+D[0,None,1:]-D[1:,1:])/2))/24
    return size,V
def uneven_world(a):
    seed,mid=a;size,V=uneven(seed,mid);t=time.time();W=World(size,5);w=np.prod([np.linalg.norm(c[3]) for c in W.cells]);z=W.whole(FIT)/w;return dict(seed=seed,mid=mid,sizes=[min(size.values()),max(size.values())],volume=V,joining=float(abs(z)),phase=float((np.angle(z)+math.pi/2)%math.pi-math.pi/2),seconds=time.time()-t)
AGAIN=[(s_,m) for m in(22,26,30,34,38,42) for s_ in(1000+m,2000+m)]
if __name__=='__main__' and argv6[1:]==['pilot']:
    from multiprocessing import Pool
    with Pool(4) as p:[print({k:(round(v,4) if isinstance(v,float) else v) for k,v in r.items()},flush=True) for r in p.imap(uneven_world,[(1,20),(2,24),(3,28),(4,32)])]
if __name__=='__main__' and argv6[1:]==['again']:
    from multiprocessing import Pool
    with Pool(4) as p:A=p.map(uneven_world,AGAIN[::-1],chunksize=1)
    json.dump(A,open(f'{HERE}/closed_uneven_runs.json','w'),indent=1);print('done',round(max(a['seconds'] for a in A)))
if __name__=='__main__' and argv6[1:]==['last']:
    A=sorted(json.load(open(f'{HERE}/closed_uneven_runs.json')),key=lambda a:a['volume']);V=np.array([a['volume'] for a in A]);p=np.array([a['phase'] for a in A]);K=np.array([a['joining'] for a in A]);C=np.linspace(-.1,.1,20001);wrap=lambda x:(x+math.pi/2)%math.pi-math.pi/2;q=np.array([np.sqrt(np.mean(wrap(p-c*V)**2)) for c in C]);c=float(C[q.argmin()]);far=float(min(np.sqrt(np.mean(wrap(p-s*.02*V)**2)) for s in(1,-1)));now=float(np.sqrt(np.mean(p**2)));pw=float(np.polyfit(np.log(V)/2,np.log(K),1)[0])
    J='yes' if now<=.3 and abs(c)<=.005 and far>=2*now and abs(pw)<=.3 else 'no' if abs(c)>=.02 and q.min()<=.3 else 'not decided'
    json.dump(dict(no_price_in_the_joining=J,price=c,off_at_best=float(q.min()),off_with_price_zero=now,off_with_price_a_fiftieth=far,goes_with_size_to_the_power=pw,worlds=A),open(f'{HERE}/closed_uneven.json','w'),indent=1);D=json.load(open(f'{HERE}/closed_uneven.json'));print({k:v for k,v in D.items() if k!='worlds'});[print({k:(round(v,4) if isinstance(v,float) else v) for k,v in w.items()}) for w in A]
if __name__=='__main__' and argv6[1:]==['run']:
    from multiprocessing import Pool
    with Pool(4) as p:a=p.map_async(world,WORLDS[::-1],chunksize=1);b=p.map_async(cell,SIZES[::-1],chunksize=1);A,B=a.get(),b.get()
    json.dump(dict(worlds=A,cells=B),open(f'{HERE}/closed_world_runs.json','w'),indent=1);print('done')
if __name__=='__main__' and argv6[1:]==['score']:
    R=json.load(open(f'{HERE}/closed_world_runs.json'));C=sorted(R['cells'],key=lambda c:c['n']);n=np.array([c['n'] for c in C]);y=np.array([c['part'] for c in C]);G=np.concatenate([np.linspace(-.02,.02,401),np.linspace(-2e-4,2e-4,41)]);q=np.array([best(n,y,b)[0] for b in G]);k=int(q.argmin());b=float(G[k]);unit=4/VOL;wrong=min(best(n,y,s*.02/unit)[0] for s in(1,-1))
    V='yes' if q[k]<=.05 and abs(b)*unit<=.005 and wrong>=2*q[k] else 'no' if q[k]<=.05 and abs(b)*unit>=.02 else 'not decided'
    W=R['worlds'];K=np.array([w['joining'] for w in W]);N=np.array([(w['n']+w['m'])/2 for w in W]);p=float(np.polyfit(np.log(np.append(N,12)),np.log(np.append(K,.6329)),1)[0]);ph=max(abs((w['phase']+math.pi/2)%math.pi-math.pi/2) for w in W if not(w['n']==w['m'] and (w['n']//2)%3==2));J='yes' if K.min()>=.4 and K.max()<=.8 and abs(p)<=.2 and ph<=.1 else 'no' if abs(p)>=1 or ph>=.5 else 'not decided'
    json.dump(dict(no_price_of_volume_in_a_cell=V,price=b*unit,off=float(q[k]),off_with_price_zero=float(best(n,y,0.)[0]),off_with_price_a_fiftieth=float(wrong),no_price_in_the_joining=J,joining=[float(K.min()),float(K.max())],goes_with_size_to_the_power=p,phase_most=float(ph),worlds=W),open(f'{HERE}/closed_world.json','w'),indent=1);D=json.load(open(f'{HERE}/closed_world.json'));print({k:v for k,v in D.items() if k!='worlds'});[print(w) for w in W]
