"""Written before any motion on the new charts was computed. No spins evolve here."""
from setup import *
w=Path(sys.argv[1]).resolve();r=rules(w,8192);p=parts(w,8192,False);out={}
def drift(i):
    """The rival: the lower chamber hands back the phase it received, so delays add up trip by trip."""
    f=core(w,i);A,_,o,go=np.fromfile(f/'times').reshape(-1,4).T;L=np.fromfile(f/'length',np.int32);T=6*A/np.sqrt(486)
    ph=((go-o)/T+.5)%1-.5;first=np.full(len(A),np.inf)
    for e in range(len(A)):
        d=r[L[e]]['delay'];slow=1/r[L[e]]['rest']-1;t=go[e];x=ph[e]
        while t<END:
            x+=2*d+slow;t+=T[e]*(2+2*d+slow)
            if t<END and abs(x)>=1/36:first[e]=t;break
            t+=37*T[e]
    return first[L==3]
for i in FIRST:
    a,b=(simulate(core(w,i),r,p,60,n) for n in(True,False));five=a['legs']==5
    out[i]=dict(three=int((a['legs']==3).sum()),five=int(five.sum()),five_first_miss=np.flatnonzero(five&(a['ret']==-1)).tolist(),
                five_first_miss_without_neighbours=np.flatnonzero(five&(b['ret']==-1)).tolist())
    if i in FRESH:
        a=simulate(core(w,i),r,p,END);f=a['first'][a['legs']==3];g=drift(i)
        out[i].update(reset=[int(((f>=0)&(f<=t)).sum()) for t in TIMES],drift=[int((g<=t).sum()) for t in TIMES])
    print(i,{k:(len(v) if 'five_' in k else v) for k,v in out[i].items()})
dump(here/'forecast.json',dict(times=TIMES,rules=r,charts=out))
