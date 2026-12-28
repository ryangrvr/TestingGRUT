"""A world that is given no list from real spaces. Its only music is the list of all turns, or of all directions. For WHAT_A_PLACE_HOLDS.md, sections 3 and 4.
python holds_a_turn.py run      the frozen test, about a minute on four cores; writes holds_a_turn_runs.json
python holds_a_turn.py score    once; writes holds_a_turn.json"""
import sys,os,json,time
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);ARG=list(sys.argv);sys.argv=['x','n'];import one_film as o;np=o.np
LISTS={'turns':(lambda k:k*(k+2.),lambda k:(k+1)**2,4,'solid'),'directions':(lambda k:k*(k+1.),lambda k:2*k+1,3,'sheet')}# pitch, how often, how many numbers it takes, and the real space to compare with
STRETCH=np.linspace(.6,1.2,25);SEEN={}
def loud(name,n):# how loud the first n tones of the list are at six heights. Only ratios of pitches count, so every stretch is allowed
    if (name,n) not in SEEN:p,m,_,_=LISTS[name];k=np.arange(30);l=np.repeat(p(k),m(k))[:n];l=l*4*n/l.sum();SEEN[name,n]=np.array([np.exp(-o.TS[:,None]*g*l).mean(1) for g in STRETCH])
    return SEEN[name,n]
class World(o.World):
    def __init__(w,links,name):
        w.name=name;w.law='';w.L=[tuple(x) for x in links];w.n=1+max(max(x) for x in w.L);w.A=np.zeros((w.n,)*2)
        for a,b in w.L:w.A[a,b]=w.A[b,a]=1
        w.E=w.cost()
    def cost(w):
        l,U=np.linalg.eigh(np.diag(w.A.sum(1))-w.A);K=(U*U)@np.exp(-np.outer(l,o.TS));m=K.mean(0);e=((K/m-1)**2).sum()
        if w.name!='no list':e+=w.n*((m/loud(w.name,w.n)-1)**2).sum(1).min()
        return float(e)
def held(A,q):# what each place holds: how loud the q lowest tones are there, with their signs. Returned with unit length, and how uneven the lengths were
    l,U=np.linalg.eigh(np.diag(A.sum(1))-A);x=U[:,1:q+1];r=np.linalg.norm(x,axis=1);return x/r[:,None],float(r.std()/r.mean()),l
def film(j):
    name,seed,sizes=j;t=time.time();rng=np.random.default_rng(seed);w=World(o.begin(rng),name);p,m,q,like=LISTS.get(name,LISTS['turns']);out=[]
    while w.n<sizes[-1]:
        w.grow(rng)
        for k in range(o.PER):w.move(.1*(1-.8*k/o.PER),rng)
        if w.n in sizes:
            r,z=o.MUSIC[like](w.n,slice(7,9));h=o.hops(w.A);l=np.linalg.eigvalsh(np.diag(w.A.sum(1))-w.A);out.append(dict(places=w.n,hops=h,real=float(r),network=float(z),between=float((h-z)/(r-z)),lowest=(l[1:10]/l[1:q+1].mean()).round(3).tolist()))
    x,uneven,_=held(w.A,q);A0=w.A.copy();done=0;keeps=[]# now the links go on being exchanged, until each has changed hands twice
    for goal in(.5,1.,2.):
        while done<goal*w.n:e=w.L.copy();w.move(.02,rng);done+=e!=w.L
        b=held(w.A,q)[0];i=np.triu_indices(w.n,1);keeps.append(float(np.corrcoef((x@x.T)[i],(b@b.T)[i])[0,1]))
    return dict(name=name,seed=seed,sizes=out,uneven=uneven,keeps=keeps,same_links=float((w.A*A0).sum()/A0.sum()),seconds=time.time()-t)
JOBS=[(a,s,(50,100,140)) for s in(9951,9952,9953,9954) for a in('turns','directions','no list')]
if __name__=='__main__' and ARG[1]=='run':
    with o.Pool(4) as p:A=p.map(film,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/holds_a_turn_runs.json','w'),indent=1);print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':
    A=json.load(open(f'{HERE}/holds_a_turn_runs.json'));m=lambda x:float(np.mean(x));T={};dim=lambda a,b:float(np.log(140/50)/np.log(b/a))
    for k in('turns','directions','no list'):g=[a for a in A if a['name']==k];s=[a['sizes'] for a in g];T[k]=dict(dimension=dim(m([x[0]['hops'] for x in s]),m([x[-1]['hops'] for x in s])),real_dimension=dim(s[0][0]['real'],s[0][-1]['real']),between=[m([x[i]['between'] for x in s]) for i in range(3)],uneven=m([a['uneven'] for a in g]),keeps=[m([a['keeps'][i] for a in g]) for i in range(3)],same_links=m([a['same_links'] for a in g]))
    t,d,z=[T[k] for k in('turns','directions','no list')];off=[abs(x['dimension']-x['real_dimension']) for x in(t,d)]
    space='yes' if max(off)<=.35 and t['between'][2]>=.35 and d['between'][2]>=.6 and z['between'][2]<.15 else 'no' if min(off)>.8 or max(t['between'][2],d['between'][2])<.2 else 'not decided'
    more=[x['keeps'][2]-z['keeps'][2] for x in(t,d)];keeps='yes' if min(t['keeps'][2],d['keeps'][2])>=.5 and min(more)>=.3 else 'no' if min(more)<.1 else 'not decided'
    json.dump(dict(the_list_of_turns_makes_the_space=space,places_keep_what_they_hold_only_in_a_space=keeps,table=T),open(f'{HERE}/holds_a_turn.json','w'),indent=1);print('space:',space,'| keeps:',keeps);[print(k,v) for k,v in T.items()]
