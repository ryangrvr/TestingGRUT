"""Does light stay light when there is one kind of matter only? Depths inside the window, 3 in rows and 3.5 by chance. For TOGETHER.md, section 11. The first draws are those of the audit by another session.
python clean_depth.py run      writes clean_depth_runs.json
python clean_depth.py score    once, all draws together; writes clean_depth.json
python clean_depth.py short    100 more short draws in rows; writes clean_depth_short_runs.json
python clean_depth.py last     all draws together; writes clean_depth_last.json"""
import sys,os,json
A=list(sys.argv);sys.argv=['x','n'];HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import coexist as c;np=c.np
if __name__=='__main__' and A[1:]==['run']:
    from multiprocessing import Pool
    J=[('light','chance',(1.7,1.7,1.7,3.4),c.TWO,3.5,5000+s) for s in range(60)]+[('light','rows',(2,2,2,4),c.TWO,3.,5000+s) for s in range(150)];R=[]
    for a in J:c.world(a[1],a[2])
    with Pool(4) as p:
        for x in p.imap_unordered(c.job,J,chunksize=1):
            R.append(x);json.dump(R,open(f'{HERE}/clean_depth_runs.json','w'),indent=1)
            if len(R)%20==0:print(len(R),'of',len(J),flush=True)
    print('all done')
if __name__=='__main__' and A[1:]==['score']:
    R=sum((json.load(open(f'{HERE}/{f}.json')) for f in('audit_clean_runs','audit_clean_chance_runs','clean_depth_runs')),[]);e2=4*np.pi*c.TWO;O={}
    for kind,rho,BS in(('rows',3.,([2]*4,[2,2,2,4])),('chance',3.5,([1.7]*4,[1.7,1.7,1.7,3.4]))):
        G=[]
        for B in BS:
            r=[x for x in R if x['what']=='light' and x['kind']==kind and x['depth']==rho and list(x['box'])==B];L=np.array([[(-np.inf if y is None else y) for y in x['logs']] for x in r]);z=int(np.isinf(L).sum());W=np.exp(L-L[np.isfinite(L)].max());g=lambda i:1+e2/r[0]['unit']*np.log((W[i,1].sum()+W[i,2].sum())/2/W[i,0].sum());a=np.arange(len(r));J=[g(np.delete(a,i)) for i in a];G.append(dict(box=B,draws=len(r),noughts=z,gap=float(g(a)),error=float(((len(a)-1)*np.var(J))**.5),draws_that_count=float(W[:,0].sum()**2/(W[:,0]@W[:,0]))))
        k=G[1]['gap']/G[0]['gap'];O[kind]=dict(depth=rho,by_length=G,kept=float(k),verdict='nothing is said' if min(x['draws_that_count'] for x in G)<12 or max(x['error'] for x in G)>.12 else 'light stays light' if k>.8 and G[1]['gap']>.5 else 'light is lost' if k<.5 else 'not decided')
    json.dump(O,open(f'{HERE}/clean_depth.json','w'),indent=1);print(open(f'{HERE}/clean_depth.json').read())
if __name__=='__main__' and A[1:]==['last']:
    R=sum((json.load(open(f'{HERE}/{f}.json')) for f in('audit_clean_runs','audit_clean_chance_runs','clean_depth_runs','clean_depth_short_runs')),[]);e2=4*np.pi*c.TWO;O={}
    for kind,rho,BS in(('rows',3.,([2]*4,[2,2,2,4])),('chance',3.5,([1.7]*4,[1.7,1.7,1.7,3.4]))):
        G=[]
        for B in BS:
            r=[x for x in R if x['what']=='light' and x['kind']==kind and x['depth']==rho and list(x['box'])==B];L=np.array([[(-np.inf if y is None else y) for y in x['logs']] for x in r]);z=int(np.isinf(L).sum());W=np.exp(L-L[np.isfinite(L)].max());g=lambda i:1+e2/r[0]['unit']*np.log((W[i,1].sum()+W[i,2].sum())/2/W[i,0].sum());a=np.arange(len(r));J=[g(np.delete(a,i)) for i in a];G.append(dict(box=B,draws=len(r),noughts=z,gap=float(g(a)),error=float(((len(a)-1)*np.var(J))**.5),draws_that_count=float(W[:,0].sum()**2/(W[:,0]@W[:,0]))))
        k=G[1]['gap']/G[0]['gap'];O[kind]=dict(depth=rho,by_length=G,kept=float(k),verdict='nothing is said' if min(x['draws_that_count'] for x in G)<12 or max(x['error'] for x in G)>.12 else 'light stays light' if k>.8 and G[1]['gap']>.5 else 'light is lost' if k<.5 else 'not decided')
    json.dump(O,open(f'{HERE}/clean_depth_last.json','w'),indent=1);print(open(f'{HERE}/clean_depth_last.json').read())
if __name__=='__main__' and A[1:]==['short']:
    from multiprocessing import Pool
    c.world('rows',(2,)*4)
    with Pool(4) as p:json.dump(p.map(c.job,[('light','rows',(2,)*4,c.TWO,3.,7000+s) for s in range(100)],chunksize=1),open(f'{HERE}/clean_depth_short_runs.json','w'),indent=1)
