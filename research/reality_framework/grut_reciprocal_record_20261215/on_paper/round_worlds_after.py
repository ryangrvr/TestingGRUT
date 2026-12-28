"""Looked at after the score, for SOUND_OF_ZERO.md section 8.
python round_worlds_after.py exam     every round world of the test beside real spaces and networks of the same size
python round_worlds_after.py more     twelve more networks at 80 places, as in the test: how many tones are alike, and how do those with four do in the exam"""
import sys,json;WHAT=sys.argv[1];sys.argv=['x','n'];import round_worlds as r;np=r.np;c=r.c;o=r.o
def real(j):
    g,n,s=j;rng=np.random.default_rng(100*n+s+10*g);A=c.real('directions' if g==3 else 'turns',n,4,rng);B=o.mixed(A,rng);return g,n,c.product(A,g),c.product(B,g),o.hops(A),o.hops(B)
def more(s):return r.cool(('pairs','no list',4,80,s,150000))
if __name__=='__main__':
    with o.Pool(4) as p:
        R=p.map(real,[(g,n,s) for g in(3,4) for n in(55,80) for s in range(8)]);M=p.map(more,range(9985,9997),chunksize=1) if WHAT=='more' else []
    Y={(g,n):np.array([q[2:] for q in R if q[:2]==(g,n)]) for g in(3,4) for n in(55,80)}
    for k,v in Y.items():print('real spaces with',k[0],'tones,',k[1],'places: exam %.2f (%.2f to %.2f), networks %.2f (%.2f to %.2f), steps %.2f, networks %.2f'%(v[:,0].mean(),v[:,0].min(),v[:,0].max(),v[:,1].mean(),v[:,1].min(),v[:,1].max(),v[:,2].mean(),v[:,3].mean()))
    A=M or [a for a in json.load(open(f'{r.HERE}/round_worlds_runs.json')) if r.is_round(a)];out=[]
    for a in A:g=a['alike'];out.append(dict(list=a['list'],places=a['places'],seed=a['seed'],round=r.is_round(a),alike=g,exam=round(c.product(r.net(a),g),2) if 2<g<5 else None,steps=round(a['steps'],2),cost=round(a['cost'],3),spread=round(a['spread'],3),jump=round(a['jump'],2)))
    json.dump(dict(real={f'{k[0]} tones, {k[1]} places':v.mean(0).round(3).tolist() for k,v in Y.items()},worlds=out),open(f'{r.HERE}/round_worlds_{WHAT}.json','w'),indent=1)
    for x in out:print(*x.values())
