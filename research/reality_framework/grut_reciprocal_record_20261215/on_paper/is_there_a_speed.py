"""Does a push travel at a speed, from one to the next? For IS_THERE_A_SPEED.md. The rich worlds of any_number.py, where halves go over with no number preferred, but cold. All is measured as the difference between a world and a copy of it that was pushed a very little.
python is_there_a_speed.py direct   the reviewer's formula for what goes over at once, seconds
python is_there_a_speed.py run      the frozen test, some minutes on four cores; writes is_there_a_speed_runs.json
python is_there_a_speed.py score    once; writes is_there_a_speed.json"""
import sys,json,math,time;ARG=list(sys.argv);sys.argv=['x','n'];import moving_neighbours as v;np=v.np;HERE=v.HERE;C=v.C
SHELL=v.spots;TH=np.arccos(C)
def U(k,c):t=np.arccos(np.clip(c,-1,1));return np.where(np.abs(np.sin(t))<1e-7,(k+1.)*np.where(c>0,1,(-1.)**k),np.sin((k+1)*t)/np.where(np.abs(np.sin(t))<1e-7,1,np.sin(t)))
def weights(m,law):# how much each kind of turn counts in the comparison. 1 for all: no number preferred. 'cost': the F of moving_neighbours.py. 'third': as no number preferred, but the third kind counts half
    w=np.ones(2*m+1);w[m+1:]=0
    if law=='third':w[3]=.5
    if law=='cost':f=v.cost(m)[0]*SHELL(m);w=np.array([np.trapezoid(f*U(k,C)*2/np.pi*np.sqrt(1-C*C),C)/(k+1) for k in range(2*m+1)])
    return w
class World(v.World):
    def __init__(w,m,law,T,seed):
        w.n=n=SHELL(m);w.rng=np.random.default_rng(seed);w.w=weights(m,law);f=sum(x*(k+1)*U(k,C) for k,x in enumerate(w.w))/n;w.f,w.g=f,np.gradient(f,C);w.e=1.;x=w.rng.normal(size=(n,4));w.x=x/np.linalg.norm(x,axis=1)[:,None]
        for s in range(24):w.T=max(T,.2*.7**s);w.v=w.warm(n);w.x,w.v=w.go(w.x,w.v,40)# cooled in steps
        w.T=T;w.v=w.warm(n);w.x,w.v=w.go(w.x,w.v,100)
    def field(w,x,others):# the push on places at x from the others at 'others'
        c=np.clip(x@others.T,-1,1);i=(c+1)*20000;a=i.astype(int);np.minimum(a,39999,out=a);g=w.g[a]+(i-a)*(w.g[a+1]-w.g[a]);np.fill_diagonal(g,0);F=-(g@others);return F-(F*x).sum(1)[:,None]*x
def drift(x,p,dt):s=np.maximum(np.linalg.norm(p,axis=1)[:,None],1e-300);return x*np.cos(s*dt)+p/s*np.sin(s*dt),p*np.cos(s*dt)-x*s*np.sin(s*dt)
def follow(w,kick,read,T,relays=(),dt=.02,eps=1e-5):# a world, a copy that is pushed, and copies in which the push may have been handed on at most r times. Row r+1 sees the others as they are in row r
    R=max(relays)+1 if relays else 0;X=[w.x.copy()]+[w.x.copy() for _ in range(R)]+[w.x.copy()];P=[w.v.copy()]+[w.v+eps*kick for _ in range(R)]+[w.v+eps*kick];src=[0]+list(range(R))+[R+1]
    F=[w.field(X[i],X[src[i]]) for i in range(R+2)];keep=[R+1]+[r+1 for r in relays];out=[[(read(X[i])-read(X[0]))/eps for i in keep]]
    for _ in range(int(round(T/dt))):
        for i in range(R+2):P[i]=P[i]+dt/2*F[i];X[i],P[i]=drift(X[i],P[i],dt)
        F=[w.field(X[i],X[src[i]]) for i in range(R+2)]
        for i in range(R+2):P[i]=P[i]+dt/2*F[i]
        out.append([(read(X[i])-read(X[0]))/eps for i in keep])
    return np.arange(len(out))*dt,np.array(out)
def slope(x,c0,df):g=df((x@c0));return g[:,None]*(c0-(x@c0)[:,None]*x)
def pitch(w,l,spots=6):# all are pushed gently in the pattern of the kind l. At what pitch does the world answer?
    want=math.sqrt(l*(l+2)*w.w[l]);T=1.1*2*math.pi/want;a=0.
    for _ in range(spots):
        c=w.rng.normal(size=4);c/=np.linalg.norm(c);d=np.gradient(U(l,C),C);t,y=follow(w,slope(w.x,c,lambda s:np.interp(s,C,d)),lambda x:U(l,x@c).sum(),T);a=a+y[:,0]
    from scipy.optimize import curve_fit
    f=lambda t,A,o,g:A*np.exp(-g*t)*np.sin(o*t);p,_=curve_fit(f,t,a/a.max(),p0=(1.,want,.1),maxfev=20000);return float(abs(p[1])),float(p[2])
WIDE=.45;ANGLES=np.radians([60,90,120,150,180])
def pulse(w,spots=6,T=4.4,relays=(1,2,4,8)):# all places near one spot are pushed away from it. When does the crowding reach places farther off? Seen through a soft window as wide as the push
    B=np.exp(-(TH/WIDE)**2/2);dB=np.gradient(B,C);dB[-2:]=dB[-3];a=0.
    rings=[]
    for g in ANGLES:# mean of the window over all spots at the angle g from the start
        s=np.linspace(0,np.pi,181);ph=np.linspace(0,np.pi,61);cc=np.cos(s)[:,None]*np.cos(g)+np.sin(s)[:,None]*np.sin(g)*np.cos(ph)[None];k=np.exp(-(np.arccos(np.clip(cc,-1,1))/WIDE)**2/2);rings.append(np.interp(TH,s,(k*np.sin(ph)).sum(1)/np.sin(ph).sum()))
    rings=np.array(rings)
    for _ in range(spots):
        c=w.rng.normal(size=4);c/=np.linalg.norm(c);t,y=follow(w,-slope(w.x,c,lambda s:np.interp(s,C,dB)),lambda x:np.array([np.interp(x@c,C,r).sum() for r in rings]),T,relays);a=a+y
    return t,a/spots
def expected(m,w,T=4.4,dt=.02):# the reviewer's cold wave: each kind swings at its own pitch
    t=np.arange(int(round(T/dt))+1)*dt;B=np.exp(-(TH/WIDE)**2/2);mu=2/np.pi*np.sqrt(1-C*C);b=[np.trapezoid(B*U(k,C)*mu,C) for k in range(3*m)];out=[]
    for g in ANGLES:out.append(sum(-(b[k]**2/(k+1))*k*(k+2)*U(k,np.cos(g))*(np.sin(math.sqrt(k*(k+2)*w[k])*t)/math.sqrt(k*(k+2)*w[k]) if k<len(w) and w[k]>1e-9 else t) for k in range(1,3*m))*SHELL(m))
    return t,np.array(out).T
def trough(t,y):i=int(np.argmin(np.where(t<=3.6,y,np.inf)));return float(t[i]),float(-y[i])# when it is emptiest there: the hollow that the push has left travels
def film(j):
    m,law,T,seed,what=j;t0=time.time();w=World(m,law,T,seed);out=dict(places=w.n,law=law,T=T,seed=seed,what=what)
    if what=='pitch':out.update(pitch={str(l):pitch(w,l) for l in(1,2,3,4)},want={str(l):math.sqrt(l*(l+2)*w.w[l]) for l in(1,2,3,4)})
    else:t,y=pulse(w,relays=(1,));out.update(t=t.tolist(),full=y[:,0].tolist(),once=y[:,1].tolist())
    out['seconds']=time.time()-t0;return out
MS=(8,11)
JOBS=[(m,'any',.01,s,w) for m in MS[::-1] for s in range(9641,9645) for w in('pitch','pulse')]+[(m,law,.01,s,'pitch') for m in MS[::-1] for law in('third','cost') for s in range(9651,9654)]
if __name__=='__main__' and ARG[1]=='run':
    from multiprocessing import Pool
    with Pool(4) as p:A=p.map(film,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/is_there_a_speed_runs.json','w'));print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':
    A=json.load(open(f'{HERE}/is_there_a_speed_runs.json'));P={};Q={};say=lambda y,n:'yes' if y else 'no' if n else 'not decided'
    for m in MS:
        n=SHELL(m)
        for law in('any','third','cost'):g=[a for a in A if a['what']=='pitch' and a['places']==n and a['law']==law];P[f'{law} {n}']={l:float(np.mean([a['pitch'][l][0] for a in g])) for l in '1234'}
        g=[a for a in A if a['what']=='pulse' and a['places']==n];t=np.array(g[0]['t']);y,o=[np.mean([a[k] for a in g],0) for k in('full','once')];te,e=expected(m,weights(m,'any'));late=(t>=2.4)&(t<=3.6);Q[str(n)]=dict(hollow_at=[trough(t,y[:,i]) for i in range(5)],cold_wave=[trough(te,e[:,i]) for i in range(5)],opposite_once_over_full=float(max(0,-o[late,4].min())/-y[late,4].min()))
    r=lambda k,w=None:[P[k][l]/math.sqrt(int(l)*(int(l)+2)) for l in '1234'];one=[r(f'any {SHELL(m)}') for m in MS];cost=[r(f'cost {SHELL(m)}') for m in MS];th=[r(f'third {SHELL(m)}') for m in MS];dt=[abs(a[0]/b[0]-1) for q in Q.values() for a,b in zip(q['hollow_at'],q['cold_wave'])];sizes=[abs(a[0]/b[0]-1) for a,b in zip(*[q['hollow_at'] for q in Q.values()])]
    V=dict(the_wave=say(all(abs(x-1)<=.1 for q in one for x in q),sum(abs(x-1)>.2 for q in one for x in q)>=4),a_pulse_travels=say(max(dt)<=.12 and max(sizes)<=.06,max(dt)>.3),it_is_handed_on=say(all(q['opposite_once_over_full']<=1/3 for q in Q.values()),all(q['opposite_once_over_full']>=.67 for q in Q.values())),one_speed_only_if_all_kinds_count_alike=say(all(max(q)/min(q)<=1.12 for q in one) and all(max(q)/min(q)>=1.2 for q in cost) and all(abs(q[2]/.5**.5-1)<=.1 and max(abs(q[i]/one[j][i]-1) for i in(0,1,3))<=.05 for j,q in enumerate(th)),all(max(q)/min(q)<=1.12 for q in cost)))
    json.dump(dict(verdicts=V,pitch=P,speed_of_each_kind=dict(any=one,third=th,cost=cost),pulse=Q),open(f'{HERE}/is_there_a_speed.json','w'),indent=1);print(json.dumps(V,indent=1));[print(k,{a:round(b,3) for a,b in x.items()}) for k,x in P.items()];print('speeds any',np.round(one,3).tolist(),'third',np.round(th,3).tolist(),'cost',np.round(cost,3).tolist())
    for k,q in Q.items():print(k,'hollow at',[(round(a,2),round(b,2)) for a,b in q['hollow_at']],'cold',[(round(a,2),round(b,2)) for a,b in q['cold_wave']],'once/full %.2f'%q['opposite_once_over_full'])
if __name__=='__main__' and ARG[1]=='direct':
    m=6;w=World(m,'any',.01,5);n=w.n;D=w.f;D1=np.gradient(D,TH);D2=np.gradient(D1,TH)
    for T in(.1,.05):
        a=[];b=[]
        for i in range(12):
            for ax in range(3):
                e=np.linalg.svd(w.x[i][None])[2][1+ax];k=np.zeros((n,4));k[i]=e;x,p=w.x.copy(),w.v.copy();u=p+1e-4*k
                xa,pa=x,p;xb,pb=x,u;h=T/40
                for _ in range(40):
                    pa=pa+h/2*w.field(xa,xa);pb=pb+h/2*w.field(xb,xb);xa,pa=drift(xa,pa,h);xb,pb=drift(xb,pb,h);pa=pa+h/2*w.field(xa,xa);pb=pb+h/2*w.field(xb,xb)
                a.append(((pb-pa)**2).sum(1)/1e-8)
            th=np.arccos(np.clip(w.x@w.x[i],-1,1));b.append(T**4/12*(np.interp(np.cos(th),C,D2)**2+2*(np.interp(np.cos(th),C,D1)/np.maximum(np.sin(th),1e-9))**2))
        a=np.array(a).reshape(12,3,n).mean(1);b=np.array(b);ok=np.ones((12,n),bool);ok[np.arange(12),np.arange(12)]=False;print('time',T,'| what goes over at once, found over the formula of the reviewer: middle %.3f, nine of ten within %.3f to %.3f'%(np.median(a[ok]/b[ok]),*np.quantile(a[ok]/b[ok],[.05,.95])))
    q=np.linspace(4,60,4000);env=lambda t,q:((10*t/q)**4);tt=lambda eps:np.array([z*(eps**.25)/10 for z in(20.,40.)]);print('a bar 16 times higher makes the false delay',float((tt(16.)/tt(1.)).mean()),'times as long')
