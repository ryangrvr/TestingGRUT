"""Does a world that also listens in threes stop at four tones? For ONE_TWO_THREE.md. The worlds of round_worlds.py. Every place gives to k others and receives from k, so the links are k moves, and each move takes every place to one other.
python one_two_three.py run      the frozen test, some minutes on four cores; writes one_two_three_runs.json
python one_two_three.py score    once; writes one_two_three.json"""
import sys,os,json,time
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);ARG=list(sys.argv);sys.argv=['x','n'];import round_worlds as r;np=r.np;c=r.c;o=r.o
class World:
    def __init__(w,n,k,laws,rng):
        w.n=n;w.k=k;w.z=2*k;w.laws=laws;w.rng=rng;w.T=np.array([(np.arange(n)+s)%n for s in range(1,k+1)]);w.set();w.E=0.
    def set(w):
        w.A=np.zeros((w.n,)*2);i=np.arange(w.n)
        for t in w.T:w.A[i,t]=w.A[t,i]=1.
    def cost(w,parts=False):
        n=w.n;l,U=np.linalg.eigh(np.diag(w.A.sum(1))-w.A);E=np.exp(-np.outer(o.TS*4/w.z,l));K=(U*U)@E.T;m=K.mean(0);e=[float(((K/m-1)**2).sum())]# one: every place hears the same
        if w.laws>1:Q=np.array([(U*x)@U.T for x in E[2:]]);e.append(n*r.unlike(Q,n))# two: pairs alike at one height are alike at every height
        if w.laws>2:# three: if all make the same move, how two hear each other stays as it was, and all have gone equally far. At the height by which pairs are compared
            k=Q[-2];g=k-k.mean();v=(g*g).mean();e3=0.
            for t in w.T:a=k[t][:,t];s=k[np.arange(n),t];e3+=((a-k)**2).mean()/(2*v)+s.var()/v
            e.append(n*e3)
        if w.laws>3:# before and after: two moves that can be exchanged without anyone noticing are not counted as two
            T=w.T;e.append(float(sum((T[a][T[b]]==T[b][T[a]]).sum() for a in range(w.k) for b in range(a))))
        return e if parts else sum(e)
    def ok(w,old,T):
        E=w.cost()
        if E<=w.E or w.rng.random()<np.exp((w.E-E)/T):w.E=E;return True
        w.T,w.A=old;return False
    def swap(w,T):# two places change the partners they reach by the same move
        q=w.rng;t=w.T[q.integers(w.k)];i=int(q.integers(w.n));b=int(t[i])
        if q.random()<.8:
            v=np.nonzero(w.A[b])[0];v=int(v[q.integers(len(v))]);j=v if q.random()<.5 else int(np.nonzero(t==v)[0][0])
        else:j=int(q.integers(w.n))
        d=int(t[j])
        if len({i,b,j,d})<4 or w.A[i,d] or w.A[j,b]:return
        old=w.T.copy(),w.A.copy();A=w.A;A[i,b]=A[b,i]=A[j,d]=A[d,j]=0;A[i,d]=A[d,i]=A[j,b]=A[b,j]=1;t[i],t[j]=d,b;w.ok(old,T)
    def rename(w,T):# the links stay. Which of them belong to one move is changed, along a whole ring, or a ring of one move is run through the other way
        if w.laws<3:return
        q=w.rng;old=w.T.copy(),w.A;i=int(q.integers(w.n))
        if w.k>1 and q.random()<.6:
            a,b=q.choice(w.k,2,replace=False);ta,tb=w.T[a],w.T[b];j=i
            while 1:
                ta[j],tb[j]=tb[j],ta[j];j=int(np.nonzero(old[0][a]==ta[j])[0][0])
                if j==i:break
        else:
            t=w.T[q.integers(w.k)];s=t.copy();j=i
            while 1:
                d=int(s[j]);t[d]=j;j=d
                if j==i:break
        w.ok(old,T)
    def wander(w,T):# a place goes out here and comes in there. What came to it by a move now goes on by the same move
        q=w.rng;y=int(q.integers(w.n));old=w.T.copy(),w.A.copy();new=set()
        for t in w.T:
            a=int(np.nonzero(t==y)[0][0]);b=int(t[y])
            if a==b or w.A[a,b] or frozenset((a,b)) in new:w.T,w.A=old;return
            new.add(frozenset((a,b)));t[a]=b;t[y]=-1
        A=w.A;A[y]=A[:,y]=0
        for x in new:a,b=x;A[a,b]=A[b,a]=1
        i=int(q.integers(w.n))
        if i==y:w.T,w.A=old;return
        near=np.nonzero(A[i])[0];near=np.append(near,i);ends=set()
        for h in q.permutation(w.k):
            t=w.T[h];f=[int(a) for a in q.permutation(near) if a!=y and a not in ends and int(t[a]) not in ends and t[a]!=y and t[a]>=0]
            if not f:w.T,w.A=old;return
            a=f[0];b=int(t[a]);ends|={a,b};t[a]=y;t[y]=b;A[a,b]=A[b,a]=0;A[a,y]=A[y,a]=A[y,b]=A[b,y]=1
        w.ok(old,T)
def cool(j):
    laws,k,n,seed,moves,hot=(*j,.6)[:6];t=time.time();rng=np.random.default_rng(seed);w=World(n,k,laws,rng);keep=w.cost;w.cost=lambda:0.
    for _ in range(80*n):w.swap(1.)
    w.cost=keep;w.E=w.cost()
    for m in range(moves):
        T=hot*(.05/hot)**min(1,m/moves/.85);(w.wander if m%4==0 else w.rename if m%4==2 and laws>2 else w.swap)(T)
    assert all(sorted(x)==list(range(n)) for x in w.T) and (w.A.sum(1)==w.z).all()
    a=r.low(w.A);return dict(laws=laws,moves=k,places=n,seed=seed,cost=[x/n for x in w.cost(True)],steps=o.hops(w.A),T=w.T.tolist(),**a,seconds=time.time()-t)
def net(a):A=np.zeros((a['places'],)*2);i=np.arange(a['places']);[(A.__setitem__((i,t),1),A.__setitem__((t,i),1)) for t in map(np.array,a['T'])];return A
def show(a):s=r.spots(net(a),max(2,a['alike']));print('laws',a['laws'],'moves',a['moves'],'places',a['places'],'seed',a['seed'],'| alike',a['alike'],'spread %.2f jump %.2f'%(a['spread'],a['jump']),'cost',np.round(a['cost'],3),'steps %.2f exam %s'%(a['steps'],'%.2f'%c.product(net(a),a['alike']) if a['alike']>2 else '-'),'same %.2f sphere %.2f clumps %.2f'%(s['same'],s['same_on_a_sphere'],s['same_in_clumps']),a['tones'],'%.0fs'%a['seconds'],flush=True)
JOBS=[(3,2,80,s,110000) for s in range(9881,9885)]+[(3,2,55,s,110000) for s in range(9871,9875)]+[(3,3,55,s,110000) for s in range(9861,9865)]+[(4,2,55,s,110000,2.) for s in(9851,9852,9853)]+[(4,3,48,s,110000,2.) for s in(9854,9855,9856)]
four=lambda a:a['alike']==4 and a['spread']<=1.1 and a['jump']>=1.6
if __name__=='__main__' and ARG[1]=='run':
    with o.Pool(4) as p:A=p.map(cool,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/one_two_three_runs.json','w'));print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':
    A=json.load(open(f'{HERE}/one_two_three_runs.json'));say=lambda x:'yes' if x>=.75 else 'no' if x<=.25 else 'not decided';f=[float(np.mean([four(a) for a in A if a['laws']==k])) for k in(3,4)];T={}
    for a in A:T.setdefault(f"{a['laws']} laws, {a['moves']} moves, {a['places']} places",[]).append([a['alike'],round(a['spread'],2),round(min(a['jump'],99.),2)])
    json.dump(dict(three_stop_at_four=say(f[0]),with_order_they_find_turns=say(f[1]),share=f,alike_spread_jump=T),open(f'{HERE}/one_two_three.json','w'),indent=1);print('three stop at four:',say(f[0]),f[0],'| with order:',say(f[1]),f[1]);[print(k,v) for k,v in T.items()]
if __name__=='__main__' and ARG[1]=='pilot':
    with o.Pool(4) as p:
        for a in p.imap(cool,eval(ARG[2])):show(a)
