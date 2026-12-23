"""Written after the scored run, to see why the two settling gates failed. It changes no gate and no verdict.
python after.py scored_scratch"""
import sys,json
import numpy as np
D=sys.argv[1];sys.argv=['x',D,'none']
import growth as g
def series(name):r=[x for x in map(json.loads,open(f'{g.OUT}/{name}.jsonl')) if not x['warm']];return np.array([x['time'][1] for x in r]),np.array([x['N'] for x in r],float),np.array([x['mean'] for x in r])
def mean(x):return float(x.mean()),float(x.std()*(g.tau(x)/len(x))**.5)
R={}
for a in g.PRICES:
    rows=[]
    for n in g.SMALL+g.LARGE:
        q=[]
        for t in('short','long'):
            T,N,d=series(f'{a}_{n}_{t}');note=''
            if (a,n,t)==(-2,32000,'long'):h=len(T)//2;note='second half only';T,N,d=T[h:],N[h:],d[h:]# still shrinking in the first half
            m,e=mean(T);q.append((m*(n/N.mean())**.38,e,note))# carried to the same number of cells. The power used, 0.38, moves the result by under 0.5% if it is 0.33 or 0.43, except at 500 cells, where it is under 2%
        rows.append(dict(cells=n,short=round(q[0][0],2),long=round(q[1][0],2),apart_percent=round(100*abs(np.log(q[0][0]/q[1][0])),1),mean=(q[0][0]+q[1][0])/2,error=max((q[0][1]**2+q[1][1]**2)**.5/2,abs(q[0][0]-q[1][0])/2),note=q[1][2]))
    N=np.array([r['cells'] for r in rows],float);y=np.array([r['mean'] for r in rows]);e=np.array([r['error'] for r in rows]);s=g.power(N[:3],y[:3],e[:3]);l=g.power(N[3:],y[3:],e[3:]);w=1/e**2
    A=np.stack([N**(1/3),np.ones(6)],1)/e[:,None];b=np.linalg.lstsq(A,y/e,rcond=None)[0];p,_=g.power(N,y,e);z=e/y;c=((np.log(y)-p*np.log(N))/z**2).sum()/(1/z**2).sum()
    R[str(a)]=dict(sizes=rows,small=s,large=l,would_be_verdict=g.verdict(*s,*l),duration_over_cube_root=[round(float(v),3) for v in y/N**(1/3)],errors=[round(float(v),3) for v in e/N**(1/3)],misfit_one_third_with_offset=round(float(((A@b-y/e)**2).sum()),1),misfit_one_steady_power=round(float((((np.log(y)-p*np.log(N)-c)/z)**2).sum()),1),steady_power=round(p,3))
json.dump(json.loads(json.dumps(R,default=float)),open(f'{g.HERE}/after.json','w'),indent=1)
for a,x in R.items():
    print('price',a);[print('   ',r['cells'],'short',r['short'],'long',r['long'],'apart',r['apart_percent'],'%',r['note']) for r in x['sizes']];print('    small %.3f +- %.3f, large %.3f +- %.3f'%(*x['small'],*x['large']),'would be:',x['would_be_verdict']);print('    duration / N^(1/3)',x['duration_over_cube_root'],'+-',x['errors']);print('    misfit: one third with offset',x['misfit_one_third_with_offset'],'one steady power',x['misfit_one_steady_power'],'power',x['steady_power'])
T,N,d=series('-2_32000_long');print('a = -2, 32,000 cells, long start, rounds in tenths of the scored run:',[round(float(q.mean()),1) for q in np.array_split(T,10)]);T,N,d=series('-2_32000_short');print('short start:',[round(float(q.mean()),1) for q in np.array_split(T,10)])
