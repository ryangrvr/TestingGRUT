"""After the score of LUMPS.md: how much room does a lump need? The same 12 spacetimes, tubes of several widths, only the search for lumps.    python lumps_after.py     half a minute; writes lumps_after.json"""
import sys;sys.argv=['lumps.py','n'];import lumps as l,numpy as np,json
from multiprocessing import Pool
RS=(.7,.8,.9,.95,1.,1.05,1.1,1.15)
def look(m):
    o=l.j.Mesh(*m);l.j.rebuild(o);c=np.random.default_rng(m[1]+5*10**5).random(3)*o.L;out=[]
    for t in(0,1):
        for r in RS:
            if r>=o.L/2:continue
            c2=(c+t*o.L/2)%o.L;W,_,near=l.tube(o,c2,r);i=l.lumps(o,c2,r,np.random.default_rng(1),1)[4] if len(W) else dict(contacts=0,places=len(near),free=0,can_weigh=0.);out.append(dict(n=m[0],seed=m[1],tube=t,width=r,**{k:i[k] for k in('contacts','places','free','can_weigh')}))
    return out
if __name__=='__main__':
    with Pool(4) as p:A=sum(p.map(look,l.MESHES,chunksize=1),[])
    json.dump(A,open(f'{l.HERE}/lumps_after.json','w'),indent=1)
    for r in RS:
        q=[a for a in A if a['width']==r];print('width',r,'tubes',len(q),'with misfits that hold each other',sum(a['free']>0 for a in q),'of these can weigh',sum(a['free']>0 and a['can_weigh']>1e-8 for a in q),'| places, middle',np.median([a['places'] for a in q]),'contacts',np.median([a['contacts'] for a in q]))
    w=[a for a in A if a['free']>0 and a['can_weigh']>1e-8];n=[a for a in A if not(a['free']>0 and a['can_weigh']>1e-8)];print('fewest contacts that weigh',min(a['contacts'] for a in w),'places',min(a['places'] for a in w),'| most contacts that do not',max(a['contacts'] for a in n),'places',max(a['places'] for a in n));print('hold each other but weigh nothing:',sum(a['free']>0 and a['can_weigh']<=1e-8 for a in A))
