"""Does light hear gravity, and with which sign? Spaces glued from equal cells, as in hear_gravity.py. For TONES_NOT_CELLS.md.
python light_hears.py run      about two minutes; writes light_hears_runs.json
python light_hears.py score    once; writes light_hears.json"""
import sys,os,json,time
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);ARG=list(sys.argv);sys.argv=['x'];import hear_gravity as h,numpy as np
from scipy import sparse as sp
from scipy.linalg import eigh
E_=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
def tones_of_light(C,m,upto):# notes of a field that lives on the contacts between places and has no source: light
    T,X,n=h.fine(C,m);N=len(T);e=X[:,1:]-X[:,:1];vol=np.abs(np.linalg.det(e))/6;g=np.linalg.inv(e).transpose(0,2,1);g=np.concatenate([-g.sum(1,keepdims=True),g],1);G=np.einsum('cia,cja->cij',g,g);I=(1+np.eye(4))/20
    P=np.stack([np.sort(T[:,list(p)],1) for p in E_],1);s=np.stack([np.where(T[:,a]<T[:,b],1.,-1.) for a,b in E_],1);U,J=np.unique(P.reshape(-1,2),axis=0,return_inverse=True);J=J.reshape(N,6);K=np.zeros((N,6,6));M=K*0
    for x,(i,j) in enumerate(E_):
        for y,(k,l) in enumerate(E_):f=s[:,x]*s[:,y]*vol;K[:,x,y]=4*f*(G[:,i,k]*G[:,j,l]-G[:,i,l]*G[:,j,k]);M[:,x,y]=f*(I[i,k]*G[:,j,l]-I[i,l]*G[:,j,k]-I[j,k]*G[:,i,l]+I[j,l]*G[:,i,k])
    put=lambda A:sp.csr_matrix((A.ravel(),(np.repeat(J,6,1).ravel(),np.tile(J,(1,6)).ravel())),shape=(len(U),)*2).toarray()
    w=eigh(put(K),put(M),eigvals_only=True,subset_by_index=[n-1,min(len(U),n-1+upto)-1],overwrite_a=True,overwrite_b=True);return w,len(U)
turn=lambda b:1-b/2/np.pi
def predicted(C):# exact, for each joint: twice what a plain tone hears, less the turn itself
    d=h.Counter(e for c in C for e in h.itertools.combinations(sorted(c),2)).values();return float(sum(2*h.f(k*h.A0)-turn(k*h.A0) for k in d)),float(sum(h.f(k*h.A0) for k in d))
def heard(C,ms,ts):
    V=len(C)/6/2**.5;need=int(2*V*(16/ts[0])**1.5/(6*np.pi**2)*1.15)+60;L,A=[],[]
    for m in ms:w,n=tones_of_light(C,m,need);L.append([(4*np.pi*t)**1.5*np.exp(-t*w).sum() for t in ts]);w,_=h.tones(C,m,need);A.append([(4*np.pi*t)**1.5*np.exp(-t*w).sum() for t in ts])
    x=1/np.array(ms,float)**2;W=np.column_stack([x**i for i in range(len(ms))]);D=np.column_stack([4*np.pi*ts,ts**1.5]);out=[]
    for Y,v in((L,2*V),(A,V)):y=np.linalg.solve(W,np.array(Y))[0];out.append(float(np.linalg.lstsq(D/y[:,None],(y-v)/y,rcond=None)[0][0]))
    return out,n
def one(j):
    t=time.time();C=h.glued(*j[:2]);p=predicted(C);x,n=heard(C,*j[2:]);r=dict(seed=j[0],cells=len(C),heard_by_light=x[0],predicted_for_light=p[0],heard_by_plain_tones=x[1],predicted_for_plain_tones=p[1],contacts=n,seconds=time.time()-t);print({k:(round(v,3) if isinstance(v,float) else v) for k,v in r.items()},flush=True);return r
if __name__=='__main__' and ARG[1]=='pilot':
    from multiprocessing import Pool
    with Pool(4) as p:p.map(one,[(100,2,(3,4,5),np.array([.06,.07,.08,.1,.12])),(100,2,(4,5,6),np.array([.05,.06,.07,.08,.1])),(101,1,(4,5,7),np.array([.04,.05,.06,.07,.08])),(102,3,(3,4,6),np.array([.05,.06,.07,.08,.1]))],chunksize=1)
JOBS=[(9500+i,1+i%4,(4,5,7),np.array([.04,.05,.06,.07,.08])) for i in range(12)]
if __name__=='__main__' and ARG[1]=='show':print([(j[0],len(h.glued(*j[:2])),[round(x,3) for x in predicted(h.glued(*j[:2]))]) for j in JOBS])
if __name__=='__main__' and ARG[1]=='run':
    from multiprocessing import Pool
    with Pool(4) as p:A=p.map(one,JOBS[::-1],chunksize=1)
    json.dump(A,open(f'{HERE}/light_hears_runs.json','w'),indent=1);print('done',len(A))
if __name__=='__main__' and ARG[1]=='score':
    A=json.load(open(f'{HERE}/light_hears_runs.json'));x,p=np.array([a['heard_by_light'] for a in A]),np.array([a['predicted_for_light'] for a in A]);off=abs(x/p-1);c=float(np.corrcoef(x,p)[0,1]);w=np.array([a['heard_by_plain_tones'] for a in A])
    json.dump(dict(verdict='light hears gravity, with the sign it needs' if off.max()<.06 and c>.97 and (x<0).all() else 'it does not' if off.mean()>.25 or c<.7 else 'not decided',off_worst=float(off.max()),off_mean=float(off.mean()),correlation=c,heard=[float(x.min()),float(x.max())],louder_than_plain_tones=float(np.mean(-x/w))),open(f'{HERE}/light_hears.json','w'),indent=1);print(open(f'{HERE}/light_hears.json').read())
