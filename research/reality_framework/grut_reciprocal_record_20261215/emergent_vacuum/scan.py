"""Spectral structure functions on free boundaries, with aperture controls."""
from support import *
from spectra import krylov,measure
from concurrent.futures import ProcessPoolExecutor
from scipy.ndimage import gaussian_filter1d
from scipy.stats import wasserstein_distance
from functools import lru_cache
def vacuum(g):
    return (g.C.T@D(1./(g.U@np.ones(g.n)))@g.C).tocsr()

def spectrum(inputs,steps):
    x,p=measure(inputs,steps)
    assert x.min()>-1e-9
    return np.sqrt(np.maximum(x,0.)),p

def summary(omega,p,k):
    order=np.argsort(omega)
    w=omega[order];q=p[order];f=np.cumsum(q)
    lo,mid,hi=w[np.searchsorted(f,[.16,.5,.84])]
    mass=sum(q[abs(w-mid)<=.1*mid]);ref=2*math.sin(k/2)
    # Histogram centers at 0, .002, ... . For plotting reflect at zero.
    hist=np.histogram(w,bins=np.arange(2002)*.002-.001,weights=q)[0]
    assert hist.sum()>.999999
    profile=gaussian_filter1d(hist,10.,mode='reflect')
    peak=np.argmax(profile);left=right=peak
    while left>0 and profile[left]>.5*profile[peak]:left-=1
    while right<len(hist)-1 and profile[right]>.5*profile[peak]:right+=1
    return dict(median=mid,omega_lo=lo,omega_hi=hi,span68_half=(hi-lo)*.5,
            peak=.002*peak,half_width=(right-left)*.001,quality=2*peak/max(1,right-left),
            mass10=mass,near_periodic=q[abs(w-ref)<=.1*ref].sum(),periodic=ref,
            rms=math.sqrt(q@(w*w)),low_mass=q[w<.05].sum())

@lru_cache(maxsize=1)
def product(w,n,arm):
    g=read(w,n,arm)
    return g,vacuum(g),sp.eye(g.e,format='csr')
def sweep(job):
    w,n,arm,pol,waves=job
    g,V,I=product(w,n,arm)
    results=[]
    for m,k in waves:
        rows=[];norm=[]
        for phase in (0.,math.pi/2):
            if abs(k-math.pi)<1e-10 and phase>0:continue
            v=g.impulse(k,pol,phase)
            norm.append(np.linalg.norm(v))
            rows.append(krylov(V,I,v/norm[-1],384))
        o,p=spectrum(rows,384);x,q=spectrum(rows,192)
        full=summary(o,p,k);half=summary(x,q,k)
        # .02 bins, then a last bin through 4.
        hist=np.histogram(o,np.linspace(0,4,201),weights=p)[0]
        rec=dict(m=m,k=k,pol=pol,chart_norms=norm,**full,
                check_W1=wasserstein_distance(o,x,p,q),half_mass10=half['mass10'],
                half_peak=half['peak'],half_width_check=half['half_width'],
                bins002=np.round(hist,8).tolist())
        results.append(rec)
    print(n,arm,pol,len(waves),[round(d['mass10'],2) for d in results[:10]],flush=True)
    return results

def bands(rows,L):
    grid={(row['m'],row['pol']):row for row in rows}
    passed=[];passed_half=[]
    for i in range(1,L+1):
        a,b=grid[i,1],grid[i,2]
        match=abs(a['median']-b['median'])<=.05*min(a['median'],b['median'])
        if i*np.pi/L<=1 and match:
            if min(a['mass10'],b['mass10'])>=.8:passed.append(i)
            if min(a['half_mass10'],b['half_mass10'])>=.8:passed_half.append(i)
    triples=[i for i in passed if i-1 in passed and i+1 in passed]
    return dict(indices=passed,half_mass_indices=passed_half,centers=triples,
                chosen_k=(triples[0]*np.pi/L if triples else np.pi/4))

def save_scan(w,data):
    import re
    content=json.dumps(data,indent=1,allow_nan=False,default=lambda z:z.tolist())
    content=re.sub(r'"bins002": \[[^\]]*\]',lambda m:' '.join(m.group().split()),content)
    (w/'scan.json').write_text(content+'\n')

def main(w):
    supp=json.loads((w/'supports.json').read_text())
    out={};jobs=[];records={}
    for n in (4096,32768):
        L=round(n**(1/3));out[n]={}
        for arm in ARMS:
            waves=[(0,supp[str(n)][arm]['gap'])]+[(j,math.pi*j/L) for j in range(1,L+1)]+[(-1,1.)]
            for p in (1,2):
                jobs.append((w,n,arm,p,waves))
    with ProcessPoolExecutor(6) as pool:
        for job,rows in zip(jobs,pool.map(sweep,jobs)):
            _,n,a,p,_=job
            records.setdefault((n,a),[]).extend(rows)
            if p==2:
                data=records[n,a]
                out[n][a]=dict(**bands(data,round(n**(1/3))),rows=data)
                print(n,a,out[n][a]['indices'],flush=True)
    save_scan(w,out)
if __name__=='__main__':main(Path(sys.argv[1]))
