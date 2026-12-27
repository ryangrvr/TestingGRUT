"""A ripple that comes from far away: how fast does it run on a spacetime without order, and do two kinds of matter read it alike? For KINDS_OF_MATTER.md. Uses joint48.py, the reviewer's meshes and readings.
python free_ripple.py run     the frozen test; writes free_ripple.json
python free_ripple.py score   once"""
import sys,os,json
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);ARG=list(sys.argv);sys.argv=['x'];import joint48 as j,numpy as np
from scipy import sparse,linalg
from multiprocessing import Pool
def parts(o,q,T,st,w=None):# equations and pushes for a wave exp(iqx), where q may have an imaginary part: a wave in real time
    e=lambda x:np.exp(1j*x);val,ds,rows,cols=st;v=o.v;r=np.arange(len(v));a=(v@q)/2;D=np.zeros((len(v),4*o.n),complex)
    for i in range(4):D[r,4*o.ends[:,0]+i]-=2*v[:,i]*e(-a);D[r,4*o.ends[:,1]+i]+=2*v[:,i]*e(a)
    pe,pf=e(o.em@q),e(o.fm@q);s,t=np.unravel_index(o.unique,o.F.shape);df=o.J[s,t,:]*pe[s,:]/pf[s,t,None];L=sparse.coo_matrix((df.ravel(),(np.repeat(np.arange(len(s)),10),o.I[s].ravel())),shape=(len(s),len(v))).tocsr()
    put=lambda K,I,p:sparse.coo_matrix(((K*p[:,None,:]/p[:,:,None]).ravel(),(np.repeat(I,10,1).ravel(),np.tile(I,(1,10)).ravel())),shape=(I.max()+1,)*2).toarray()
    h=np.einsum('neij,pij->nep',o.h,T)*(o.V*j.moments(o.Q@q))[:,None,None];Jl=np.zeros((len(v),len(T)),complex);np.add.at(Jl,o.I,h/pe[:,:,None]);own=np.zeros((len(o.faces),len(T)),complex);np.add.at(own,o.F,(o.inv.transpose(0,2,1)@h)/pf[:,:,None])
    M=sparse.coo_matrix((val*e(-(ds@q)),(rows,cols)),shape=(len(v),len(o.faces))).tocsr();return dict(H=put(o.Ha,o.F,pf),D=L@D,joint=M.T@Jl,own=own,Hl=put(o.H,o.I,pe),Dl=D,lengths=Jl,Hu=None if w is None else put(o.H*w[:,None,None],o.I,pe))
def answer(a,b,h,d,pushes,free=True):# what a push at q gives, read at the same q. b is the same at -q, for the reading
    H=a[h];s=np.max(abs(H),0)**-.5;A=s[:,None]*H*s;B=a[d]/s[:,None];C=b[d]/s[:,None];Q=linalg.qr(B,mode='economic')[0];P=linalg.qr(C,mode='economic')[0];n=Q.shape[1]*free;K=np.block([[A,P],[Q.T,np.zeros((n,n))]]) if free else A;J=np.hstack([a[p] for p in pushes])*s[:,None];lu=linalg.lu_factor(K);R=np.vstack([J,np.zeros((n,J.shape[1]))]);x=linalg.lu_solve(lu,R);x+=linalg.lu_solve(lu,R-K@x);y=x[:len(H)];return (np.hstack([b[p] for p in pushes])*s[:,None]).T@y,float(abs(A@y-J).max()/abs(J).max())
S=np.array([.75,.5,.3,.15])# how far below the speed of light the push is moved, as 1 - (speed)^2
def ripple(o,st,frame,k):
    space,time,e1,e2=frame;T=np.array([(np.outer(e1,e1)-np.outer(e2,e2))/2**.5,(np.outer(e1,e2)+np.outer(e2,e1))/2**.5]);G={'size':[],'lengths':[],'uneven steps':[]};miss=0;wt=np.random.default_rng(o.seed+10**6).uniform(.5,1.5,len(o.V))
    for s in S:q=k*space+1j*k*np.sqrt(1-s)*time;a,b=parts(o,q,T,st,wt),parts(o,-q,T,st,wt);r,m=answer(a,b,'H','D',['joint','own']);G['size'].append(r*k*k/(4*o.vol));r,m2=answer(a,b,'Hl','Dl',['lengths']);G['lengths'].append(r*k*k/(4*o.vol));G['uneven steps'].append(answer(a,b,'Hu','Dl',['lengths'],False)[0]*k*k/(4*o.vol));miss=max(miss,m,m2)
    out=dict(k=k,miss=miss)
    def poles(Gs):# the answer is (strength)/(s - s0) + smooth. Find where its inverse goes through zero
        I=np.array([np.linalg.inv(g) for g in Gs]);V=np.vander(S,4,increasing=True);c=np.linalg.solve(V.astype(complex),I.reshape(4,-1)).reshape(4,2,2);Z=np.zeros((2,2));lin=np.block([[Z,np.eye(2),Z],[Z,Z,np.eye(2)],[-c[0],-c[1],-c[2]]]);E=np.block([[np.eye(2),Z,Z],[Z,np.eye(2),Z],[Z,Z,c[3]]]);w=linalg.eigvals(lin,E);w=w[np.isfinite(w)];w=w[np.argsort(abs(w))][:2];d=[];
        for s0 in w:# strength of the ripple as this matter reads it
            m=sum(c[i]*s0**i for i in range(4));dm=sum(i*c[i]*s0**(i-1) for i in range(1,4));u,_,vh=np.linalg.svd(m);l=u[:,-1].conj();rr=vh[-1].conj();d.append(np.outer(rr,l)/(l@dm@rr))
        return w,sum(d)
    for name,Gs in(('joint',[g[:2,:2] for g in G['size']]),('own',[g[2:,2:] for g in G['size']]),('push joint, read own',[g[2:,:2] for g in G['size']]),('lengths',G['lengths']),('uneven steps',G['uneven steps'])):
        w,d=poles(Gs);out[name]=dict(speeds=[float(np.sqrt(1-x).real) for x in w],damping=float(max(abs(np.sqrt(1-x).imag) for x in w)),strength_off_one=float(np.linalg.norm(d-np.eye(2),2)))
    return out
def frame(rng):q=np.linalg.qr(rng.normal(size=(4,4)))[0];return [q[:,i] for i in range(4)]
def one(m):o=j.Mesh(*m);j.rebuild(o);st,_=j.stencil(o);rng=np.random.default_rng(m[1]);f=frame(rng);return [dict(n=m[0],seed=m[1],full=o.info['volume'],**ripple(o,st,f,k)) for k in(.2,.1,.05)]
if __name__=='__main__' and ARG[1]=='try':
    for r in one((int(ARG[2]),int(ARG[3]))):print(r['k'],f"miss {r['miss']:.0e}",*[(n,[f'{x-1:+.2e}' for x in r[n]['speeds']],f"{r[n]['damping']:.0e}",f"{r[n]['strength_off_one']:.2e}") for n in('joint','own','push joint, read own','lengths','uneven steps')],sep='\n    ')
MESHES=[(10+i,601+i) for i in range(12)]
def score():
    A=json.load(open(f'{HERE}/free_ripple_runs.json'));K=('joint','own','push joint, read own','lengths');at=lambda w,k,f:np.array([f(r[w]) for r in A if r['k']==k]);sp=lambda d:max(abs(x-1) for x in d['speeds']);st=lambda d:d['strength_off_one'];ok=all(r['miss']<1e-5 and r['full']<1e-9 for r in A);ctl=float(np.median(at('uneven steps',.05,sp)));T={}
    for w in K:T[w]={n:dict(worst=[float(at(w,k,f).max()) for k in(.2,.1,.05)],falls_by_at_least=float((at(w,.1,f)/at(w,.05,f)).min())) for n,f in(('speed',sp),('strength',st))}
    good=lambda q,lim:q['worst'][2]<lim and q['falls_by_at_least']>3;V={'speed':'nothing is said' if not ok or ctl<1e-2 else 'the speed of light' if all(good(T[w]['speed'],1e-3) for w in K) else 'not the speed of light' if max(T[w]['speed']['worst'][2] for w in K)>1e-2 else 'not decided','kinds of matter':'nothing is said' if not ok or ctl<1e-2 else 'they read it alike' if all(good(T[w]['strength'],1e-2) for w in K) else 'they do not' if max(T[w]['strength']['worst'][2] for w in K)>5e-2 else 'not decided'}
    json.dump(dict(verdict=V,control_off_by_median=ctl,checks=ok,table=T),open(f'{HERE}/free_ripple.json','w'),indent=1);print(open(f'{HERE}/free_ripple.json').read())
if __name__=='__main__' and ARG[1]=='run':
    with Pool(4) as p:A=sum(p.map(one,MESHES[::-1],chunksize=1),[])
    json.dump(A,open(f'{HERE}/free_ripple_runs.json','w'),indent=1);print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':score()
