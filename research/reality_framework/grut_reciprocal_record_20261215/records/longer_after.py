"""Read after the score of LONGER.md: how exact is check 1, and do the two numbers of kinds really differ?
python longer_after.py scratch      about two minutes; writes longer_after.json"""
import sys,os,json
import numpy as np
OUT=os.path.abspath(sys.argv[1]);HERE=os.path.dirname(os.path.abspath(__file__));sys.argv=['larger.py',OUT,'none'];import larger as l
b=l.b;N=[2010,4144,8300,16600];b.V[2010]=320;c=np.cbrt(N);g=np.random.default_rng(1);R={}
def series(t,n):z=l.read(t);P=np.concatenate([np.ones((len(z),1)),z[:,6:]],1);V=np.cumsum(P,1);return z[:,2]-100/3*np.log(z[:,0]/n),V
p={};W={}
for n in N:x,V=series(''.join(b.sphere(b.V[n],9000+i) for i in range(16)),n);p['ordinary',n]=[float(x.mean())];W['ordinary',n]=V.mean(0)
for K in b.KINDS:
    for n in N:
        y=[series(open(f'{OUT}/both_{K}_{n}_{k}.txt').read(),n) for k in b.BEGIN];p[K,n]=[float(x.mean()) for x,_ in y];W[K,n]=(y[0][1].mean(0)+y[1][1].mean(0))/2
R['points, from crumpled and from stretched']={f'{K} of each':{n:[round(x,2) for x in p[K,n]] for n in N} for K in b.KINDS}
# two runs of the same thing: half their difference is the error of their mean. Pooled over the four sizes, for each number of kinds
err={K:{n:float(np.sqrt(np.mean([(np.diff(p[K,m])[0]/2)**2 for m in N]))) for n in N} for K in b.KINDS}
for K in b.KINDS:err[K][16600]=max(err[K][16600],abs(np.diff(p[K,16600])[0])/2)
R['error of the mean, points']={f'{K} of each':{n:round(e,2) for n,e in err[K].items()} for K in b.KINDS}
def draw(K,k=200000):return np.array([np.mean(p[K,n])+err[K][n]*g.normal(size=k) for n in N])
def ratio(q,i):d=np.exp(q/100);return ((d[i+2]-d[i+1])/(c[i+2]-c[i+1]))/((d[i+1]-d[i])/(c[i+1]-c[i]))
D={K:draw(K) for K in b.KINDS};lo=np.log(N);power=lambda q:np.polyfit(lo,q/100,1)[0]
for K in b.KINDS:
    m=np.array([np.mean(p[K,n]) for n in N]);R[f'{K} of each']={name:dict(value=round(float(ratio(m,i)),3),error=round(float(ratio(D[K],i).std()),3),share_of_draws_inside_the_limits=round(float(np.mean((ratio(D[K],i)>=.85)&(ratio(D[K],i)<=1.15))),2)) for i,name in ((0,'check 1 one size down'),(1,'check 1 now'))};q=np.polyfit(lo,D[K]/100,1)[0];R[f'{K} of each']['power over all four sizes']=[round(float(power(m)),4),round(float(q.std()),4)];h=(D[K][3]-D[K][1])/100/(lo[3]-lo[1]);R[f'{K} of each']['power from 4,144 to 16,600']=[round(float((m[3]-m[1])/100/(lo[3]-lo[1])),4),round(float(h.std()),4)]
o=np.array([p['ordinary',n][0] for n in N]);R['ordinary space']={'points':[round(x,2) for x in o],'power over all four sizes':round(float(power(o)),4),'power from 4,144 to 16,600':round(float((o[3]-o[1])/100/(lo[3]-lo[1])),4),'check 1':[round(float(ratio(o,i)),3) for i in(0,1)]}
R['24 less 32, points']={n:[round(float(np.mean(p[24,n])-np.mean(p[32,n])),2),round(float(np.hypot(err[24][n],err[32][n])),2)] for n in N}
R['24 and 32 less ordinary, points']={n:[round(float(np.mean(p[K,n])-p['ordinary',n][0]),1) for K in b.KINDS] for n in N}
R['cells within 12 steps over cells within 6']={str(K):{n:round(float(W[K,n][12]/W[K,n][6]),2) for n in N} for K in('ordinary',*b.KINDS)}
json.dump(R,open(f'{HERE}/longer_after.json','w'),indent=1);print(json.dumps(R,indent=1))
