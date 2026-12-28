"""Cause first, then effect, and a mark with the right sign. For WHICH_CUT.md, section 7. The law of the steps on places without order, cut by empty spheres, both sides of a contact agreeing on its shape. Time is there a direction like the others, and is turned at the end: a wave exp(i k z - i w t) enters with i w for its fourth number. w gets a small part that decides what is cause and what is effect.
A sheet of matter is stretched across for a short time. Freely falling grains in sheets farther off are asked how far apart they are, across.
python cause.py run      the frozen test, some minutes on four cores; writes cause_runs.json
python cause.py score    once; writes cause.json"""
import sys,os,json,time;ARG=list(sys.argv);sys.argv=['x','n'];import real_time as r;np=r.np;HERE=r.HERE
def solve(o,q,T,Tl):# the answer to a push T with the wave q, as a push Tl with the opposite wave would feel it. q may be complex
    n,I,m=o['n'],o['I'],o['m'];ph,pm=np.exp(1j*(o['cm']@q)),np.exp(-1j*(o['cm']@q));K=o['H']*pm[:,:,None]*ph[:,None,:];M=np.zeros((m,m),complex);np.add.at(M,(np.repeat(I,10,1).ravel(),np.tile(I,(1,10)).ravel()),K.ravel())
    def shift(q):
        D=np.zeros((m,4*n),complex);a=(o['v']@q)/2;W=2*o['v'];rr=np.arange(m)
        for i in range(4):np.add.at(D,(rr,4*o['E'][:,0]+i),-W[:,i]*np.exp(-1j*a));np.add.at(D,(rr,4*o['E'][:,1]+i),W[:,i]*np.exp(1j*a))
        return np.linalg.qr(D)[0]
    def push(q,T):
        x=(o['Q']-o['X'][0])@q;f=o['V']*r.dd(1j*x);J=np.zeros((m,len(T)),complex);np.add.at(J,I,np.einsum('pab,cabk->ckp',T,o['h'],optimize=True)*(f[:,None]*np.exp(-1j*(o['cm']@q)))[:,:,None]);return J
    R,L=shift(q),shift(-q).conj();k=R.shape[1];B=push(q,T);A=np.block([[M,L],[R.conj().T,np.zeros((k,k))]]);x=np.linalg.solve(A,np.vstack([B,np.zeros((k,len(T)))]))[:m];return push(-q,Tl).T@x,float(abs(M@x-B).max()/abs(B).max())
def ways(u):e=np.linalg.svd(u[None])[2][1:];T=np.zeros((2,4,4));T[0,:3,:3]=(np.outer(e[0],e[0])-np.outer(e[1],e[1]))/2**.5;T[1,:3,:3]=(np.outer(e[0],e[1])+np.outer(e[1],e[0]))/2**.5;return T
A_,DK,DW,NK,NW,ETA=6.,2*np.pi/200,2*np.pi/240,19,23,.035# width of the push, steps and number of waves, and the small part
def world(j):
    n,seed,sign=j;t0=time.time();o=r.cells(n,seed,r.EUC);vol=o['V'].sum();rng=np.random.default_rng(seed+10**6);u=rng.normal(size=3);u/=np.linalg.norm(u);T=ways(u);rest=np.zeros((1,4,4));rest[0,3,3]=1.;q=.0125*np.append(u,0);a,c=solve(o,q,rest,rest);pull=float((a[0,0]/vol*2*.0125**2).real)# the only thing that is used to weigh
    G=np.zeros((2*NK+1,2*NW+1),complex);S=np.zeros_like(G);bad=c
    for a in range(-NK,NK+1):
        for b in range(-NW,NW+1):
            w=b*DW+1j*sign*ETA;q=np.append(a*DK*u,1j*w)
            g,c=solve(o,q.astype(complex),T,T);G[a+NK,b+NW]=(g[0,0]+g[1,1])/2/vol/pull;S[a+NK,b+NW]=(g[0,1]+g[1,0])/2/vol/pull;bad=max(bad,c)
    return dict(places=n,seed=seed,sign=sign,pull=pull,re=G.real.tolist(),im=G.imag.tolist(),wrong=float(np.abs(S).max()/np.abs(G).max()),miss=bad,seconds=time.time()-t0)
def seen(G,sign,Z,TT):# how far apart the grains are at the distances Z and times TT, for a push of strength one at the time 40. After it has passed it should be 1/2
    k=np.arange(-NK,NK+1)*DK;w=np.arange(-NW,NW+1)*DW+1j*sign*ETA;P=np.exp(-(A_*k[:,None])**2/2-(A_*w[None])**2/2);return np.array([[((G*P*np.exp(1j*k[:,None]*z-1j*w[None]*(t-40.))).sum()*DK*DW/(2*np.pi)**2).real for t in TT] for z in Z])
def wanted(Z,TT):# Einstein's law, cause first: half of all the push from which light could have come
    s=np.linspace(-40,40,801);e=np.exp(-s*s/4/A_**2)/np.sqrt(4*np.pi*A_*A_);return np.array([[.5*np.trapezoid(np.where(s<=t-40-z,e,0),s) for t in TT] for z in Z])
JOBS=[(30,s,1) for s in range(601,605)]+[(16,s,1) for s in range(611,619)]+[(16,s,-1) for s in range(611,614)]
FAR=(30.,45.,60.)
def judge(a,flip=1):# quiet before, there in time, and a mark that stays, of the right size and sign, at each distance
    G=flip*(np.array(a['re'])+1j*np.array(a['im']));out=[]
    for z in FAR:
        T=np.arange(0,151,1.);h=seen(G,a['sign'],(z,),T)[0];before=np.abs(h[T<=40+z-20]).max();late=h[(T>=40+z+25)&(T<=40+z+45)];i=next((i for i in range(len(h)-1) if h[i]<.25<=h[i+1]),None);out.append(dict(distance=z,before=float(before),mark=float(late.mean()),drift=float(late.max()-late.min()),half_at=float(T[i]+(.25-h[i])/(h[i+1]-h[i])-40) if i is not None else None))
    return out
good=lambda q:q['before']<=.01 and abs(q['mark']-.5)<=.01 and q['drift']<=.01 and q['half_at'] is not None and abs(q['half_at']-q['distance'])<=1.
if __name__=='__main__' and ARG[1]=='run':
    from multiprocessing import Pool
    with Pool(4) as p:A=p.map(world,JOBS,chunksize=1)
    json.dump(A,open(f'{HERE}/cause_runs.json','w'));print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':
    A=json.load(open(f'{HERE}/cause_runs.json'));F=[a for a in A if a['sign']==1];B=[a for a in A if a['sign']==-1];J=[judge(a) for a in F];g=[all(map(good,j)) and a['wrong']<=.01 and a['miss']<1e-5 for a,j in zip(F,J)];ctl=[any(map(good,judge(a))) for a in B]+[any(map(good,judge(a,-1))) for a in F];marks=[q['mark'] for j in J for q in j]
    V='nothing is said' if any(ctl) else 'yes' if sum(g)>=11 else 'no' if sum(m<0 or abs(m-.5)>.1 for m in marks)>len(marks)/2 else 'not decided';json.dump(dict(verdict=V,worlds=len(F),worlds_good=sum(g),controls=len(ctl),controls_that_pass=sum(ctl),pull=[a['pull'] for a in F],mark=dict(least=min(marks),most=max(marks)),before_most=max(q['before'] for j in J for q in j),drift_most=max(q['drift'] for j in J for q in j),arrival_off_most=max(abs(q['half_at']-q['distance']) for j in J for q in j if q['half_at'] is not None),wrong_most=max(a['wrong'] for a in F),each=J,backwards=[judge(a) for a in B]),open(f'{HERE}/cause.json','w'),indent=1);d=json.load(open(f'{HERE}/cause.json'));print({k:v for k,v in d.items() if k not in('each','backwards')});print('backwards',d['backwards'][0])
