"""Off-band diagnostic with all predicted modes fixed in forecast.json."""
from support import *
from spectra import krylov,measure,score
from concurrent.futures import ProcessPoolExecutor

def check(job):
    w,n,arm,live=job
    frozen=json.loads((w/'forecast.json').read_text())[str(n)+arm]
    g=read(w,n,arm)
    t=g.tangent(NU,frozen['static']['b']);K,M=t.matrices(live)
    results={}
    for pol in (1,2):
        key=str(pol)+('live' if live else 'fixed')
        target=frozen['targets'][key];rows=[];gauss=[]
        for phase in (0.,np.pi/2):
            p=np.zeros(K.shape[0]);v=g.impulse(frozen['k'],pol,phase)
            p[:g.e]=v/np.linalg.norm(v)
            gauss.append(max(abs(g.G.T@p[:g.e])))
            rows.append(krylov(K,M,p,768))
        scores={s:score(measure(rows,s),target) for s in (384,768)}
        x,y=measure(rows,768)
        hist=np.histogram(np.sqrt(np.maximum(0,x)),bins=np.linspace(0,6,301),weights=y)[0]
        out=dict(gauss=max(gauss),scores=scores,hist002=np.round(hist,9))
        results[key]=out
        print(n,arm,key,scores[768]['in_windows'],scores[768]['W1'],scores[768]['negative_mass'],flush=True)
    return results

if __name__=='__main__':
    w=Path(sys.argv[1])
    jobs=[(w,n,a,s) for n in (4096,32768) for a in ARMS for s in (False,True)]
    out={}
    with ProcessPoolExecutor(4) as pool:
        for (_,n,a,_),r in zip(jobs,pool.map(check,jobs)):
            out.setdefault(str(n)+a,{}).update(r)
    dump(w/'magnetic.json',out)
