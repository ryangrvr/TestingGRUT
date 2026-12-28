"""If nothing prefers how many halves go over at once: do a few partners appear again? For NO_TWO_ALIKE.md, sections 5 and 7. The worlds of moving_neighbours.py, unchanged but for the cost. Two places now compare by all kinds of turns up to m, each as often as it has ways to be told, and not by the square of that.
python any_number.py run      the frozen test, some minutes on four cores; writes any_number_runs.json
python any_number.py score    once; writes any_number.json"""
import sys,json;ARG=list(sys.argv);sys.argv=['x','n'];import moving_neighbours as v;np=v.np;HERE=v.HERE
def kernel(m):
    u0,u1=np.ones_like(v.C),2*v.C;d=u0.copy()
    for k in range(1,m+1):d=d+(k+1)*u1;u0,u1=u1,2*v.C*u1-u0
    f=d/v.spots(m);return f,np.gradient(f,v.C)
def film(j):v.cost=kernel;r=v.film(j);r['way']='any number';return r
JOBS=[('rich',n,m,.1,s,1) for n,m in((385,9),(140,6)) for s in range(9721,9731)]
if __name__=='__main__' and ARG[1]=='pilot':
    from multiprocessing import Pool
    with Pool(4) as p:
        for r in p.imap(film,[('rich',n,m,.1,s,1) for n,m in((14,2),(30,3),(55,4)) for s in(1,2)]):print({k:(round(x,3) if isinstance(x,float) else {a:round(b,2) for a,b in x.items()} if isinstance(x,dict) else x) for k,x in r.items()},flush=True)
if __name__=='__main__' and ARG[1]=='run':
    from multiprocessing import Pool
    with Pool(4) as p:A=p.map(film,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/any_number_runs.json','w'),indent=1);print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':
    A=json.load(open(f'{HERE}/any_number_runs.json'));M={}
    for n in(140,385):
        g=[a for a in A if a['places']==n];m=lambda k:float(np.mean([a[k] for a in g if a[k] is not None]));M[str(n)]=dict(share_of_four=m('share_of_four'),by_chance=g[0]['by_chance'],same_partners_after={h:float(np.mean([a['same_partners_after'][h] for a in g])) for h in map(str,v.WAITS)},new=m('new'),old=m('old'),other=m('other'),nearest=m('nearest'),motion=m('motion'),paid=m('paid'))
    both=r,R=M['140'],M['385'];say=lambda y,n:'yes' if y else 'no' if n else 'not decided'
    V=dict(a_few_partners_however_large_the_world=say(R['share_of_four']>=.25 and R['share_of_four']>=.9*r['share_of_four'],R['share_of_four']<=.6*r['share_of_four'] or R['share_of_four']<=.1),they_last_a_while_and_change=say(all(x['same_partners_after']['0.5']>=.3 and x['same_partners_after']['8.0']<=.1 for x in both),any(x['same_partners_after']['8.0']>=.5 or x['same_partners_after']['0.5']<.1 for x in both)),new_partners_take_over=say(all(x['new']>=3*max(x['old'],x['other']) for x in both),all(x['new']<=1.5*max(x['old'],x['other']) for x in both)))
    json.dump(dict(verdicts=V,means=M),open(f'{HERE}/any_number.json','w'),indent=1);print(json.dumps(V,indent=1));[print(k,{a:(round(b,3) if isinstance(b,float) else {c:round(d,2) for c,d in b.items()}) for a,b in x.items()}) for k,x in M.items()]
