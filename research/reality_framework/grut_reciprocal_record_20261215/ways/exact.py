"""Every past of the smallest spaces, counted one by one without any of the sampler's code.   python exact.py path_to_ways
A past is grown from its first cell, one cell at a time. The same past comes up in many orders of writing. So each piece of space is named after the cell that wrote it, each cell after the pieces it read, and
each new site after the piece it was put in. Then two orders of the same past give the same set of names, and it is counted once."""
import sys,itertools,math,subprocess,json
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor as PP
MASK=(1<<64)-1
def mix(z):z=((z^(z>>30))*0xBF58476D1CE4E5B9)&MASK;z=((z^(z>>27))*0x94D049BB133111EB)&MASK;return z^(z>>31)
def look(T):# the sampler's own label for what a space looks like, only used to say which space is which
    d=defaultdict(int);l=defaultdict(int)
    for c in T:
        for x in c:d[x]+=1
        for x,y in itertools.permutations(c,2):l[x,y]+=1
    o=defaultdict(int)
    for (x,y),k in l.items():o[x]=(o[x]+mix(1000003*k+d[y]))&MASK
    return (sum(mix((o[x]*31+d[x])&MASK) for x in d)&MASK)>>12
def symmetries(T):
    T=[frozenset(c) for c in T];S=set(T);V=sorted(set().union(*T),key=str);d={x:sum(x in c for c in T) for x in V};n=0
    def go(m,rest):
        nonlocal n
        if not rest:n+=1;return
        x=rest[0]
        for y in V:
            if y not in m.values() and d[y]==d[x]:
                m[x]=y
                if all(frozenset(m[z] for z in c) in S for c in T if all(z in m for z in c)):go(m,rest[1:])
                del m[x]
    go({},V);return n
def after(names,x,once=True):# every way to write one more cell: the new names, the new space, and the sites sealed
    space,old,sealed=x;tries=set();now=old if once else set(frozenset(q) for p in space for r in range(1,5) for q in itertools.combinations(p,r))
    for p in space:
        tries.add((p,None))
        for q in space:
            if len(p&q)==3:tries.add((p|q,1))
    for s,near in tries:
        if near is None:s=s|{hash(('site',space[s]))}
        read=[frozenset(p) for p in itertools.combinations(sorted(s),4) if frozenset(p) in space]
        if len(read)==5:continue
        core=s-frozenset.intersection(*read)# the sites opposite the pieces read. Together they are the piece that must be new
        if len(read)>1 and core in now:continue
        cell=hash(('cell',frozenset(space[p] for p in read)));t={p:v for p,v in space.items() if p not in read}
        for x_ in s-core:t[frozenset(s-{x_})]=hash((cell,frozenset(s-{x_})))
        yield names|{cell},t,sealed+(len(read)==4)
def grow(most,once):# yields, for each number of cells, every past: (names, space {piece: its name}, everything ever written, sites sealed)
    first=frozenset(range(5));space={frozenset(first-{x}):('first',x) for x in first};old=frozenset(frozenset(p) for r in range(1,5) for p in itertools.combinations(range(5),r))
    level={frozenset(['first']):(space,old,0)};yield 1,level
    for c in range(2,most+1):
        new={}
        for names,x in level.items():
            for key,t,s in after(names,x,once):
                if key not in new:new[key]=(t,x[1]|{frozenset(q) for p in t if p not in x[0] for r in range(1,5) for q in itertools.combinations(p,r)},s)
        level=new;yield c,level
def reach(most):# with rewriting allowed: every past that writing and taking back can reach. Only the space it ends in has to be whole. Taking back a cell can leave a past that has no whole space at every stage
    first=frozenset(range(5));whole=lambda t:len(t)>=5
    space={frozenset(first-{x}):('first',x) for x in first};start=frozenset(['first']);seen={start:(space,{'first':None},0)};todo=[start]
    while todo:
        names=todo.pop();space,read_by,sealed=seen[names];now=set(frozenset(q) for p in space for r in range(1,5) for q in itertools.combinations(p,r));tries=set()
        for p in space:
            tries.add((p,None))
            for q in space:
                if len(p&q)==3:tries.add((p|q,1))
        for s,near in tries:
            if near is None:s=s|{hash(('site',space[s]))}
            read=[frozenset(p) for p in itertools.combinations(sorted(s),4) if frozenset(p) in space]
            if len(read)==5:continue
            core=s-frozenset.intersection(*read);write=[frozenset(s-{x}) for x in s-core]
            if len(read)>1 and core in now:continue
            if len(names)<most:
                cell=hash(('cell',frozenset(space[p] for p in read)));key=names|{cell}
                if key not in seen:
                    t={p:v for p,v in space.items() if p not in read}
                    for p in write:t[p]=hash((cell,p))
                    seen[key]=(t,{**read_by,cell:({p:space[p] for p in read},write)},sealed+(len(read)==4));todo.append(key)
        for cell,x in read_by.items():# take a cell back if everything it wrote is still open, and what comes back is not there already
            if x is None or not all(space.get(p)==hash((cell,p)) for p in x[1]):continue
            back={p:v for p,v in space.items() if p not in x[1]};left=set(frozenset(q) for p in space for r in range(1,5) for q in itertools.combinations(p,r));core=frozenset().union(*x[0])-frozenset.intersection(*[frozenset(p) for p in x[1]]) if len(x[1])>1 else frozenset(x[1][0]);core=frozenset.intersection(*x[0]) if len(x[0])<4 else frozenset()
            if len(space)<=5 and len(x[1])==4:continue
            if len(x[1])>1 and core in left:continue
            key=names-{cell}
            if key not in seen:back.update(x[0]);r=dict(read_by);del r[cell];seen[key]=(back,r,sealed-(len(x[0])==4));todo.append(key)
    return seen
def pasts(a):# how many pasts each space has, by cells and sites sealed. Counted from a first cell with named sites, so every past comes up 120 times over its symmetries
    most,once=a;n=defaultdict(int);T={}
    if once:R=((c,(x[0],x[2])) for c,L in grow(most,1) for x in L.values())
    else:R=((len(k),(x[0],x[2])) for k,x in reach(most).items())
    for c,(space,s) in R:
        if 1:k=(len(set().union(*space)),len(space),look(space));n[k,c,s]+=1;T.setdefault(k,list(space))
    return dict(n),T
def visits(a):return {tuple(map(int,l.split()[:-1])):int(l.split()[-1]) for l in subprocess.run(a,capture_output=True,text=True,check=True).stdout.splitlines()}
def steps_apart(T):# mean number of steps between two cells of a space
    near={c:[d for d in T if len(c&d)==3] for c in T};t=0
    for o in T:
        far={o:0};todo=[o]
        for c in todo:
            for d in near[c]:
                if d not in far:far[d]=far[c]+1;todo.append(d)
        t+=sum(far.values())
    return t/len(T)**2
def last(most):# as pasts, for writing once, but the last cells are counted without being kept
    n=defaultdict(int);T={}
    for c,L in grow(most-1,1):
        for space,_,s in L.values():k=(len(set().union(*space)),len(space),look(space));n[k,c,s]+=1;T.setdefault(k,list(space))
    parts=[list(L.items())[i::4] for i in range(4)]
    with PP(4) as p:
        got={}
        for g,t in p.map(one_more,parts):got.update(g);T.update({k:v for k,v in t.items() if k not in T})
    for k,s in got.values():n[k,most,s]+=1
    return dict(n),T
def one_more(items):
    got={};T={}
    for names,x in items:
        for key,space,s in after(names,x):
            h=hash(key)
            if h in got:continue
            k=(len(set().union(*space)),len(space),look(space));got[h]=(k,s);T.setdefault(k,list(space))
    return got,T
def small(most=7):
    """In every group of spaces with the same counts, among those that can be built with at most so many cells: is the one with more ways to be built also the one farther across?"""
    n,T=last(most);d={k:steps_apart([frozenset(c) for c in t]) for k,t in T.items()};sy={k:symmetries(t) for k,t in T.items()};out={}
    for name,ka,kc in(('with the price of sites',-8,1.41),('without it',0,1.64)):
        w=defaultdict(float);groups=defaultdict(list)
        for (k,c,s),v in n.items():w[k]+=v/120*sy[k]*math.exp(ka*s-kc*c)
        for k in w:groups[k[:2]].append(k)
        same=other=0;lead=[]
        for g in groups.values():
            for a,b in itertools.combinations(g,2):
                x=(d[a]-d[b])*(w[a]-w[b])
                if abs(d[a]-d[b])>1e-9 and abs(w[a]/w[b]-1)>1e-9:same+=x>0;other+=x<0
            if len(g)>1:
                mean=lambda u:sum(u[k]*math.log(d[k]) for k in g)/sum(u[k] for k in g);lead.append((100*(mean({k:w[k]/sy[k] for k in g})-mean({k:1/sy[k] for k in g})),len(g)))
        out[name]=dict(groups=len(lead),spaces=sum(m for _,m in lead),pairs=same+other,share_where_more_ways_goes_with_farther=same/(same+other),mean_lead_over_the_same_spaces_counted_once=sum(x*m for x,m in lead)/sum(m for _,m in lead))
    return dict(cells_in_a_past_at_most=most,different_spaces=len(T),pasts=round(sum(n.values())/120,3),largest_space=max(k[1] for k in T),**out)
def compare(exe,once,ka,kc,cap,N,seeds,steps):# cap: the most cells in a past
    n,T=N[once];w=defaultdict(float)# pasts of a space, over its symmetries
    for (k,c,s),v in n.items():
        if c<=cap:w[(*k,c)]+=v/120*math.exp(ka*s-kc*c)
    z=sum(w.values())
    with PP(4) as pool:H=list(pool.map(visits,[[exe,f'once={once}',f'ka={ka}',f'kc={kc}',f'cap={cap}',f'exact={steps}',f'seed={s}','eps=0','del=0'] for s in seeds]))
    assert set().union(*H)<=set(w),'the sampler found a past the count does not have'
    m=len(H);out=[]
    for k in w:
        r=[h.get(k,0)/sum(h.values()) for h in H];a=sum(r)/m;e=(sum((x-a)**2 for x in r)/(m-1)/m)**.5;q=w[k]/z
        if q>1e-4:out.append((abs(a-q)<=max(5*e,.02*q),abs(a/q-1),(a-q)/e if e else 0))
    return dict(kinds=len(w),compared=len(out),agree=sum(x[0] for x in out),largest_difference_percent=round(100*max(x[1] for x in out),2),mean_square_in_errors=round(sum(x[2]**2 for x in out)/len(out),2))
ARMS=[(1,0),(1,-1),(0,0),(0,-1)]# writing once, price of sites
def all_arms(exe,most=6,first=27126000,steps=20000000):
    with PP(2) as p:N=dict(zip((1,0),p.map(pasts,[(most,1),(most,0)])))
    return N,{('written once' if o else 'rewriting allowed')+f', price {a}':compare(exe,o,a,1.2,most,N,[first+20*i+j for j in range(16)],steps) for i,(o,a) in enumerate(ARMS)}
if __name__=='__main__':
    N,R=all_arms(sys.argv[1])
    for o in(1,0):
        r=defaultdict(int)
        for (k,c,s),v in N[o][0].items():r[c]+=v
        print('written once' if o else 'rewriting allowed',{c:round(v/120,4) for c,v in r.items()},'different spaces',len(N[o][1]))
    for k,v in R.items():print(k,v)
