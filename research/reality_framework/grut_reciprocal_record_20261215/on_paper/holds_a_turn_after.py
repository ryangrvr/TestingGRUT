"""Looked at after the score, for WHAT_A_PLACE_HOLDS.md section 5.
python holds_a_turn_after.py bigger     turns, grown on to 204 places
python holds_a_turn_after.py fair       what is kept when just as many links are still the same"""
import sys,os,json,time;WHAT=sys.argv[1];sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)));sys.argv=['x','n'];import holds_a_turn as h;np=h.np;o=h.o
def fair(j):# exchange links until a given share of the first ones is left
    name,seed=j;rng=np.random.default_rng(seed);w=h.World(o.begin(rng),name);q=h.LISTS.get(name,h.LISTS['turns'])[2]
    while w.n<100:
        w.grow(rng)
        for k in range(o.PER):w.move(.1*(1-.8*k/o.PER),rng)
    x=h.held(w.A,q)[0];A0=w.A.copy();i=np.triu_indices(w.n,1);out=[];t=0
    for left in(.8,.6,.45):
        while (w.A*A0).sum()/A0.sum()>left and t<20000:w.move(.02,rng);t+=1
        b=h.held(w.A,q)[0];out.append((left,round(float((w.A*A0).sum()/A0.sum()),2),round(float(np.corrcoef((x@x.T)[i],(b@b.T)[i])[0,1]),2)))
    return name,seed,out
def bigger(s):r=h.film(('turns',s,(55,91,140,204)));return s,[(x['places'],round(x['hops'],2),round(x['real'],2),round(x['between'],2)) for x in r['sizes']],round(r['uneven'],2),np.round(r['keeps'],2).tolist(),round(r['same_links'],2),round(r['seconds'])
if __name__=='__main__':
    with o.Pool(4) as p:R=p.map(bigger,[9961,9962,9963,9964]) if WHAT=='bigger' else p.map(fair,[(a,s) for s in(9971,9972,9973) for a in('turns','directions','no list')],chunksize=1)
    json.dump(R,open(f'{o.HERE}/holds_a_turn_{WHAT}.json','w'),indent=1);[print(r) for r in R]
