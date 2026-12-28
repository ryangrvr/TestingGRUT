"""Do worlds become round by themselves? For SOUND_OF_ZERO.md, sections 6 to 8. A network without any space is cooled slowly. The law for places: every place hears the same. The law for pairs: two pairs that hear each other alike at one height do so at every height.
python round_worlds.py run      the frozen test, some minutes on four cores; writes round_worlds_runs.json
python round_worlds.py score    once; writes round_worlds.json"""
import sys,os,json,time
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);ARG=list(sys.argv);sys.argv=['x','n'];import six_contacts as c;np=c.np;o=c.o;IU={}
def unlike(K,n):# K: heights, places, places. Pairs are put in order by how they hear each other at one height, the fifth of six, in up to forty groups. How much of the difference at every other height is found inside the groups? 0 is none
    if n not in IU:IU[n]=np.triu_indices(n,1)
    i=IU[n];k=K[:,i[0],i[1]];k=k[:,np.argsort(k[-2])];P=k.shape[1];e=np.linspace(0,P,min(40,P//8)+1).astype(int);a,b=[np.concatenate([np.zeros((len(k),1)),np.cumsum(x,1)],1) for x in(k,k*k)];s,s2=[np.diff(x[:,e],axis=1) for x in(a,b)];r=np.clip((s2-s*s/np.diff(e)).sum(1)/(b[:,-1]-a[:,-1]**2/P+1e-8*b[:,-1]),0,1);return float(r.sum()-r[-2])
class World(c.World):
    pairs=True
    def cost(w):
        l,U=np.linalg.eigh(np.diag(w.A.sum(1))-w.A);E=np.exp(-np.outer(o.TS*4/w.z,l));K=(U*U)@E.T;m=K.mean(0);e=((K/m-1)**2).sum()
        if w.name!='no list':e+=w.n*((m/c.loud(w.name,w.n,w.z)-1)**2).sum(1).min()
        if w.pairs:e+=w.n*unlike(np.array([(U*x)@U.T for x in E[2:]]),w.n)
        return float(e)
def low(A):# the lowest tones, and the first place where they jump: how many are alike, how alike, and how far it is to the next
    l=np.linalg.eigvalsh(np.diag(A.sum(1))-A)[1:9];j=l[1:7]/l[:6];g=int(np.argmax(j))+1;return dict(tones=(l/l[:4].mean()).round(3).tolist(),alike=g,spread=float(l[g-1]/l[0]),jump=float(j[g-1]))
def spots(A,g):# where do the places lie, read from the g lowest tones? On a sphere everywhere. In clumps on g+1 spots. Which share of all pairs lies within 30 degrees of being at the same spot, and which share between 45 degrees and the angle between two clumps, less 20? Beside it what a sphere would have
    l,U=np.linalg.eigh(np.diag(A.sum(1))-A);x=U[:,1:g+1];x=x/np.linalg.norm(x,axis=1)[:,None];i=np.triu_indices(len(A),1);a=np.degrees(np.arccos(np.clip((x@x.T)[i],-1,1)));top=np.degrees(np.arccos(-1/g))-20;t=np.linspace(0,np.pi,4001);w=np.sin(t)**(g-2) if g>1 else np.where((t==0)|(t==np.pi),1.,0.);d=np.degrees(t);k=g*(g+1)//2-1;s=np.linalg.svd((np.einsum('ij,ik->ijk',x,x)-np.eye(g)/g).reshape(len(x),-1),compute_uv=False);return dict(weakest_product=float(s[k-1]/s[0]),same=float((a<30).mean()),same_on_a_sphere=float(w[d<30].sum()/w.sum()),same_in_clumps=1/(g+1),between=float(((a>45)&(a<top)).mean()),between_on_a_sphere=float(w[(d>45)&(d<top)].sum()/w.sum()))
def cool(j):
    law,name,z,n,seed,moves=j;t=time.time();rng=np.random.default_rng(seed);w=World([(i,(i+s)%n) for s in range(1,z//2+1) for i in range(n)],name,z);w.pairs=law=='pairs';real=w.cost;w.cost=lambda:0.
    for _ in range(60*n):w.move(1.,rng)
    w.cost=real;w.E=w.cost();first=low(w.A)
    for k in range(moves):(w.wander if k%4==0 else w.move)(.6*(.05/.6)**min(1,k/moves/.85),rng)
    return dict(law=law,list=name,contacts=z,places=n,seed=seed,cost=w.E/n,steps=o.hops(w.A),product=c.product(w.A,4),before=first,links=[[int(a),int(b)] for a,b in w.L],**low(w.A),seconds=time.time()-t)
def show(r):print(r['law'],r['list'],'contacts',r['contacts'],'places',r['places'],'seed',r['seed'],'| alike',r['alike'],'spread %.2f jump %.2f'%(r['spread'],r['jump']),'cost %.3f steps %.2f product %.2f'%(r['cost'],r['steps'],r['product']),r['tones'],'%.0fs'%r['seconds'],flush=True);A=np.zeros((r['places'],)*2);[A.__setitem__((a,b),1) or A.__setitem__((b,a),1) for a,b in r['links']];print('    ',{k:round(v,2) for k,v in spots(A,max(2,r['alike'])).items()},flush=True)
JOBS=[('pairs','no list',4,80,s,150000) for s in range(9981,9985)]+[('pairs','no list',4,55,s,150000) for s in range(9971,9979)]+[('pairs','turns',4,55,s,150000) for s in range(9961,9969)]+[('places','no list',4,55,s,150000) for s in range(9951,9955)]+[('places','turns',4,55,s,150000) for s in range(9941,9945)]
def net(r):A=np.zeros((r['places'],)*2);[A.__setitem__((a,b),1) or A.__setitem__((b,a),1) for a,b in r['links']];return A
def is_round(r):# the lowest tones are alike within ten in a hundred, the next is at least 1.6 times as high, and the places lie as on a sphere rather than in clumps
    if r['spread']>1.1 or r['jump']<1.6:return False
    if r['alike']==1:return False# a yes or no: two halves
    s=spots(net(r),r['alike']);return abs(s['same']-s['same_on_a_sphere'])<abs(s['same']-s['same_in_clumps'])
if __name__=='__main__' and ARG[1]=='run':
    with o.Pool(4) as p:A=p.map(cool,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/round_worlds_runs.json','w'));print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':
    A=json.load(open(f'{HERE}/round_worlds_runs.json'));T={}
    for k in dict.fromkeys((a['law'],a['list'],a['places']) for a in A):g=[a for a in A if (a['law'],a['list'],a['places'])==k];T[f'{k[0]}, {k[1]}, {k[2]} places']=dict(worlds=len(g),round=sum(map(is_round,g)),alike=[a['alike'] for a in g if is_round(a)])
    pairs=[a for a in A if a['law']=='pairs' and a['list']=='no list'];places=[a for a in A if a['law']=='places'];p,q=[sum(map(is_round,x))/len(x) for x in(pairs,places)]
    R='yes' if p>=.75 and q<=.25 else 'no' if p<=.25 else 'not decided';four=[a['alike']==4 for a in pairs if is_round(a)];f=sum(four)/max(1,len(four));C='nothing is said' if len(four)<6 else 'yes' if f>=.75 else 'no' if f<=.5 else 'not decided'
    json.dump(dict(worlds_become_round_by_themselves=R,they_choose_turns=C,round_with_pairs=p,round_with_places_only=q,share_of_four=f,table=T),open(f'{HERE}/round_worlds.json','w'),indent=1);print('round by themselves:',R,p,q,'| choose turns:',C,f);[print(k,v) for k,v in T.items()]
if __name__=='__main__' and ARG[1]=='pilot':
    with o.Pool(4) as p:
        for r in p.imap(cool,eval(ARG[2])):show(r)
