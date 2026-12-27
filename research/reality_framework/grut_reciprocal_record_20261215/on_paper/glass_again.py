"""The second frozen test of GLASS.md, section 7: larger boxes, and only ripples whose spread is wider than the steps of the box.
python glass_again.py run      about 25 minutes on four cores; writes glass_again_runs.json
python glass_again.py score    once; writes glass_again.json"""
import sys,os,json
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)));A=list(sys.argv);sys.argv=['glass.py','none'];import glass as g
import numpy as np
from multiprocessing import Pool
from scipy.optimize import least_squares
KINDS=(('without order',3),('without order, rings as in our law',2),('hidden order',2),('crystal',1));C0={'without order':1.,'without order, rings as in our law':.885,'hidden order':1.,'crystal':1.12}
BIG=((33,850),(46,460),(67,220),(94,125),(129,75));SMALL=((21,460),(33,220),(51,110))# shells, and how long to look
JOBS=[(k,54000,70+s,sh,T,8) for sh,T in BIG for k,n in KINDS for s in range(n) if k!='crystal' or sh in(33,67)]+[('without order',16000,80+s,sh,T,8) for sh,T in SMALL for s in range(3)]
def look(j):# as before, with shells far enough out
    old=g.product;g.product=lambda r,repeat:old(range(-12,13),repeat=3) if len(r)==19 else old(r,repeat=repeat)
    try:return g.look(j)
    finally:g.product=old
def peak(c,dt,k,c0,N=None):# the line is looked for within a sixth of the known speed
    c=np.array(c)[:N];T=len(c)*dt;w=np.linspace(.6*c0*k,1.4*c0*k,700);s=g.spectrum(c,dt,w);near=abs(w/(c0*k)-1)<1/6;i=np.nonzero(near)[0][np.argmax(s[near])];line=lambda p,w:p[0]*(p[2]/2)**2/((w-p[1])**2+(p[2]/2)**2)+p[3];fit=lambda s:least_squares(lambda p:line(p,w)-s,[s[i],w[i],max(4/T,.03*w[i]),0],bounds=([0,.8*c0*k,1e-6,-np.inf],[np.inf,1.2*c0*k,.6*c0*k,np.inf]),x_scale=[s[i],k,.05*k,s[i]]).x
    f=fit(s);f1=fit(g.spectrum(np.cos(np.arange(len(c))*2*np.arcsin(f[1]*dt/2)),dt,w));return float(f[1]),float(f[2]-f1[2])
def score():
    R=json.load(open(f'{g.HERE}/glass_again_runs.json'));T={};D=1400*g.PC;E=(1.42e15,2.48e15)
    for m in(54000,16000):
        for kind,_ in KINDS:
            rows=[]
            for sh in sorted({r['shell'] for r in R if (r['points'],r['kind'])==(m,kind)}):
                q=[]
                for r in R:
                    if (r['points'],r['kind'],r['shell'])==(m,kind,sh):
                        for f in(1,.6):w,G=peak(r['signal'],r['dt'],r['k'],C0[kind],int(len(r['signal'])*f));q.append((r['k'],w/r['k'],G/(w/r['k']),r['cells']))
                q=np.array(q);k=q[:,0].mean();step=(2*np.pi)**2/q[:,3].mean()**(2/3)/(2*k);a=q[:,2]/q[:,0]**4;rows.append(dict(k=float(k),speed=float(q[:,1].mean()),one_over_free_path=float(q[:,2].mean()),over_k4=float(a.mean()),spread=float(a.std()),against_the_steps_of_the_box=float(q[:,2].mean()/step)))
            if not rows:continue
            t=T[f'{kind}, {m} points']=dict(rows=rows);use=[r for r in rows if r['against_the_steps_of_the_box']>=1.5]
            if kind!='crystal' and len(use)>=3:x=np.log([r['k'] for r in use]);y=np.log([r['one_over_free_path'] for r in use]);a=float(np.mean([r['over_k4'] for r in use]));t.update(used=len(use),power=float(np.polyfit(x,y,1)[0]),A=a,depth_if_a_cell_is_a_cubic_Planck_length={f'{e/1e15:g} PeV':float(a*g.LP**3*(e/g.HC)**4*D) for e in E},largest_cell_in_Planck_lengths={f'{e/1e15:g} PeV':float((3/(a*(e/g.HC)**4*D))**(1/3)/g.LP) for e in E})
    B=lambda k:T[f'{k}, 54000 points'];K=[k for k,_ in KINDS[:3]];o=B(K[0])['rows'];still=max(abs(c['one_over_free_path'])/min(o,key=lambda r:abs(r['k']-c['k']))['one_over_free_path'] for c in B('crystal')['rows']);enough=all('power' in B(k) for k in K[:2]) and 'A' in T[f'{K[0]}, 16000 points'];same=enough and abs(T[f'{K[0]}, 16000 points']['A']/B(K[0])['A']-1)<=.2;law=enough and all(3.5<=B(k)['power']<=4.5 for k in K[:2]);out=enough and all(B(k).get('depth_if_a_cell_is_a_cubic_Planck_length',{'1.42 PeV':0})['1.42 PeV']>10 for k in K)
    V='nothing is said: the crystal scatters too' if still>.05 else 'nothing is said: too few ripples fit the box' if not enough else 'nothing is said: it depends on the box' if not same else 'not decided: the law of scattering is another one' if not law else 'a glass of cells of Planck size is ruled out' if out else 'a glass is not ruled out';R=dict(verdict=V,crystal_against_no_order=float(still),tables=T);json.dump(R,open(f'{g.HERE}/glass_again.json','w'),indent=1);print(V,'| crystal',round(still,4))
    for k,v in T.items():
        print(k,{a:(round(b,3) if isinstance(b,float) else b if isinstance(b,int) else {c:float(f'{d:.3g}') for c,d in b.items()}) for a,b in v.items() if a!='rows'})
        for r in v['rows']:print('   ',{a:round(b,4) for a,b in r.items()})
if __name__=='__main__':
    if A[1]=='run':
        with Pool(4) as p:R=list(p.imap_unordered(look,JOBS,chunksize=1))
        json.dump(R,open(f'{g.HERE}/glass_again_runs.json','w'));print('done',len(R),flush=True)
    if A[1]=='score':score()
    if A[1]=='try':# a small box, only to see that it runs
        r=look(('without order, rings as in our law',2000,5,14,100,3));print(r['k'],peak(r['signal'],r['dt'],r['k'],.885),r['seconds'])
