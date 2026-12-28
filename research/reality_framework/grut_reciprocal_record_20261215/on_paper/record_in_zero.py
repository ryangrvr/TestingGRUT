"""A first record inside a whole that stays zero. For RECORD_IN_ZERO.md. The six-contact write is the reviewer's (issue 36); checked here in another way, and then: which patterns of touching can write at all, how few contacts are enough, and what makes it last.
python record_in_zero.py     about a minute; writes record_in_zero.json"""
import os,json,itertools,math
import numpy as np
from multiprocessing import Pool
HERE=os.path.dirname(os.path.abspath(__file__))
def turns(j):n=int(2*j+1);m=j-np.arange(n);p=np.diag(np.sqrt(j*(j+1)-m[1:]*(m[1:]+1)),1);return [(p+p.T)/2,(p-p.T)/2j,np.diag(m)+0j]
def world(sizes):# all ways for these contacts to add up to zero, and what one contact asks of another there
    d=[int(2*j+1) for j in sizes];n=len(d);S=[[np.kron(np.kron(np.eye(int(np.prod(d[:i]))),a),np.eye(int(np.prod(d[i+1:])))) for a in turns(sizes[i])] for i in range(n)];J=sum(sum(S[i][a] for i in range(n))@sum(S[i][a] for i in range(n)) for a in range(3));w,v=np.linalg.eigh(J);Z=v[:,w<1e-9];return Z.shape[1],{(i,k):(Z.conj().T@sum(S[i][a]@S[k][a] for a in range(3))@Z).real if False else Z.conj().T@sum(S[i][a]@S[k][a] for a in range(3))@Z for i in range(n) for k in range(i+1,n)}
def size_is(T,pair,ji,jk,J):# projector: this pair together has size J
    val=lambda q:(q*(q+1)-ji*(ji+1)-jk*(jk+1))/2;P=np.eye(len(T[pair]),dtype=complex);q=abs(ji-jk)
    while q<=ji+jk:
        if q!=J:P=P@(T[pair]-val(q)*np.eye(len(P)))/(val(J)-val(q))
        q+=1
    return P
DIM,T=world([.5]*6);E=list(T);MATCH=[((0,a),tuple(sorted(r[:2])),tuple(sorted(r[2:]))) for a in range(1,6) for r in [(x,)+y for x,y in ((q[0],(q[k],)+tuple(z for z in q[1:] if z!=q[k])) for q in [tuple(z for z in range(1,6) if z!=a)] for k in (1,2,3))]]
def labels():
    out=[]
    for M in MATCH:
        for b in range(3):# the middle pair receives, the other two are the source
            A,B,C=M[(b+1)%3],M[b],M[(b+2)%3];st={}
            for a,k,c in((0,0,0),(0,1,1),(1,0,1),(1,1,0),(1,1,1)):P=size_is(T,A,.5,.5,a)@size_is(T,B,.5,.5,k)@size_is(T,C,.5,.5,c);w,v=np.linalg.eigh((P+P.conj().T)/2);st[a,k,c]=v[:,-1]
            out.append((M,b,st))
    return out
LAB=labels();TIME=np.linspace(.05,40,4000)
def best(g):# the best write this pattern of touching can make: the ready middle pair stays as it is for one source and flips for the other, and the sources stay what they are
    H=sum(T[e] for e in g);H=H if len(g) else np.zeros((DIM,DIM));w,v=np.linalg.eigh(H)
    if np.ptp(w)<1e-9:return 'nothing ever happens',0.
    top=0.;U=np.exp(-1j*np.outer(TIME,w))
    for M,b,s in LAB:
        amp=lambda x,y:np.abs(U@((v.conj().T@x)*(v.conj().T@y).conj()))**2
        for one,other in(((1,1,1),(1,0,1)),((1,0,1),(1,1,1))):# written or unwritten
            go=amp(s[one],s[other])
            if one==(1,1,1):
                for idle in((0,1,1),(1,1,0)):top=max(top,float(np.minimum(go,amp(s[idle],s[idle])).max()))
            else:top=max(top,float(np.minimum(go,amp(s[0,0,0],s[0,0,0])).max()))
    return 'moves',top
def shapes():# all patterns of six contacts, up to names
    seen={};perm=[list(p) for p in itertools.permutations(range(6))];ix={e:i for i,e in enumerate(E)};pm=np.array([[ix[tuple(sorted((p[a],p[b])))] for a,b in E] for p in perm]);pw=1<<np.arange(15);done=np.zeros(1<<15,bool);out=[]
    for c in range(1<<15):
        if done[c]:continue
        bits=(c>>np.arange(15))&1;im=(bits[None]*pw[pm]).sum(1);done[im]=True;out.append([E[i] for i in range(15) if bits[i]])
    return out
if __name__=='__main__':
    R={};G=shapes()
    with Pool(4) as p:B=p.map(best,G,chunksize=4)
    ok=[g for g,(k,x) in zip(G,B) if x>.9999];R['patterns of six contacts']=dict(all=len(G),nothing_ever_happens=sum(k!='moves' for k,x in B),they_are=[len(g) for g,(k,x) in zip(G,B) if k!='moves'],write_exactly=len(ok),fewest_touches=min(len(g) for g in ok),with_fewest=[g for g in ok if len(g)==min(len(q) for q in ok)],quality=np.histogram([x for k,x in B if k=='moves'],bins=[0,.5,.8,.95,.9999,1.01])[0].tolist())
    given=[(0,2),(1,2),(2,3),(3,4),(3,5)];R["the reviewer's pattern"]=best(given)[1]
    R['all that write exactly']=ok
    d5,T5=world([.5]*4+[1]);H=T5[2,4]-T5[3,4];w,v=np.linalg.eigh(H);lab=lambda a,b:(lambda P:np.linalg.eigh((P+P.conj().T)/2)[1][:,-1])(size_is(T5,(0,1),.5,.5,a)@size_is(T5,(2,3),.5,.5,b));t=np.linspace(0,10,40001);go=lambda x,y:np.abs((np.exp(-1j*np.outer(t,w))*(v.conj().T@x)*(v.conj().T@y).conj()).sum(1))**2
    R['five contacts, one of them of size one']=dict(states=d5,write=float(np.minimum(go(lab(1,1),lab(1,0)),go(lab(0,1),lab(0,1))).max()))
    json.dump(R,open(f'{HERE}/record_in_zero.json','w'),indent=1);print(json.dumps(R,indent=1)[:2500])
