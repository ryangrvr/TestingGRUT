"""The question of is_there_a_speed.py again, read before small differences run away. For IS_THERE_A_SPEED.md, section 6. The worlds and pushes are the same, the times end at 2.4.
python a_speed_again.py run      the frozen test, some minutes on four cores; writes a_speed_again_runs.json
python a_speed_again.py score    once; writes a_speed_again.json"""
import sys,json,math,time;ARG=list(sys.argv);sys.argv=['x','n'];import is_there_a_speed as q;np=q.np;HERE=q.HERE
def crossing(w,l,spots=6):# all are pushed in the pattern of the kind l. When is the world back for the first time? After half a swing
    want=math.sqrt(l*(l+2)*w.w[l]);a=0.
    for _ in range(spots):
        c=w.rng.normal(size=4);c/=np.linalg.norm(c);d=np.gradient(q.U(l,q.C),q.C);t,y=q.follow(w,q.slope(w.x,c,lambda s:np.interp(s,q.C,d)),lambda x:q.U(l,x@c).sum(),1.3*math.pi/want);a=a+y[:,0]
    i=int(np.argmax(a));j=next((j for j in range(i,len(a)-1) if a[j]>0>=a[j+1]),None);return float(math.pi/(t[j]+.02*a[j]/(a[j]-a[j+1]))) if j else 0.
def film(j):
    m,law,seed,what=j;t0=time.time();w=q.World(m,law,.01,seed);out=dict(places=w.n,law=law,seed=seed,what=what)
    if what=='pitch':out['pitch']={str(l):crossing(w,l) for l in(1,2,3,4)}
    else:t,y=q.pulse(w,6,2.4,(1,));out.update(t=t.tolist(),full=y[:,0].tolist(),once=y[:,1].tolist())
    out['seconds']=time.time()-t0;return out
MS=(8,10)
JOBS=[(m,'any',s,w) for m in MS[::-1] for s in range(9741,9745) for w in('pitch','pulse')]+[(m,law,s,'pitch') for m in MS[::-1] for law in('third','cost') for s in(9751,9752)]
MARKS=((0,-1),(1,-1),(3,1),(4,1))# the hollow at 60 and 90 degrees, the crest that runs before it at 150 and 180
def when(t,y,i,s):k=int(np.argmax(s*y[:,i]));return float(t[k]),float(s*y[k,i])
if __name__=='__main__' and ARG[1]=='run':
    from multiprocessing import Pool
    with Pool(4) as p:A=p.map(film,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/a_speed_again_runs.json','w'));print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':
    A=json.load(open(f'{HERE}/a_speed_again_runs.json'));P={};Q={};say=lambda y,n:'yes' if y else 'no' if n else 'not decided'
    for m in MS:
        n=q.SHELL(m)
        for law in('any','third','cost'):g=[a for a in A if a['what']=='pitch' and a['places']==n and a['law']==law];P[f'{law} {n}']=[float(np.mean([a['pitch'][l] for a in g]))/math.sqrt(int(l)*(int(l)+2)) for l in '1234']
        g=[a for a in A if a['what']=='pulse' and a['places']==n];t=np.array(g[0]['t']);y,o=[np.mean([a[k] for a in g],0) for k in('full','once')];te,e=q.expected(m,q.weights(m,'any'),2.4);Q[str(n)]=dict(found=[when(t,y,*k) for k in MARKS],cold=[when(te,e,*k) for k in MARKS],opposite_once_over_full=float(max(0,o[:,4].max())/y[:,4].max()))
    one,third,cost=[[P[f'{l} {q.SHELL(m)}'] for m in MS] for l in('any','third','cost')];dt=[abs(a[0]/b[0]-1) for z in Q.values() for a,b in zip(z['found'],z['cold'])];sz=[abs(a[0]/b[0]-1) for a,b in zip(*[z['found'] for z in Q.values()])]
    V=dict(the_wave=say(all(abs(x-1)<=.1 for z in one for x in z),sum(abs(x-1)>.2 for z in one for x in z)>=4),a_pulse_travels=say(max(dt)<=.12 and max(sz)<=.06,max(dt)>.3),it_is_handed_on=say(all(z['opposite_once_over_full']<=1/3 for z in Q.values()),all(z['opposite_once_over_full']>=.67 for z in Q.values())),one_speed_only_if_all_kinds_count_alike=say(all(max(z)/min(z)<=1.12 for z in one) and all(abs(z[2]/.5**.5-1)<=.1 and max(abs(z[i]/one[j][i]-1) for i in(0,1,3))<=.05 for j,z in enumerate(third)) and all(max(z)/min(z)>=1.12 for z in cost),False))
    json.dump(dict(verdicts=V,speed_of_each_kind=P,pulse=Q),open(f'{HERE}/a_speed_again.json','w'),indent=1);print(json.dumps(V,indent=1));[print(k,np.round(v,3)) for k,v in P.items()];[print(k,'found',np.round(z['found'],2).tolist(),'cold',np.round(z['cold'],2).tolist(),'once/full %.2f'%z['opposite_once_over_full']) for k,z in Q.items()]
