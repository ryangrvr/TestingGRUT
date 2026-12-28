"""Small checks for WHAT_OTHERS_FOUND.md. Looked at, not a frozen test.    python others_checks.py     a minute; writes others_checks.json"""
import sys,os,json,math
import numpy as np,scipy.linalg as la,scipy.sparse as sp
from scipy.sparse.linalg import spsolve
from multiprocessing import Pool
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);sys.argv=['s','n'];import steps as s
pi=math.pi;R={}
# 1. what one more bit of size brings, over the 2 pi it has to bring. A turn has 2j+1 states; a boost that keeps past and future apart has a density k sinh(2 pi k)
R['what more size brings, over what it must']={str(k):dict(turn=round(2/(2*k+1)/(2*pi),3),boost=round((1/math.tanh(2*pi*k)+1/(2*pi*k)),3)) for k in(.5,1,2,5,20)}
# 2. a horizon whose area comes in equal steps swallows only certain notes (Agullo, Cardoso, del Rio, 2007.13761, eqs 4 and 6)
g=-math.log(1-2**-.5)/pi;al=4*pi*g;sun=4.925491e-6;w1=al/(32*pi);R['steps of a horizon']=dict(step_in_planck_areas=al,lowest_note_M_omega=w1,hertz_for_30_suns=w1/(2*pi*30*sun),millihertz_for_a_million_suns=1e3*w1/(2*pi*1e6*sun),notes_below_last_orbit_no_spin=int(2*6**-1.5/w1),share_of_each_gap_that_is_swallowed_at_most=(.0842+.0320)/al)
# 3. fields on places, contacts, walls and cells: the derivative d and its mirror. A space without order, flat, and then with every length scrambled
def loose(n,L,rng):# places at random, none closer than .75
    P=[]
    while len(P)<n:
        p=rng.random(3)*L
        if not P or (np.linalg.norm((np.array(P)-p+L/2)%L-L/2,axis=1)>.75).all():P.append(p)
    return np.array(P)
def even(m,rng):# 2 m^3 places, each moved a little from an even pattern: no nearly flat cells, so space can be bent much more
    a=2**(1/3);g=np.stack(np.meshgrid(*[np.arange(m)]*3,indexing='ij'),-1).reshape(-1,3);return (np.vstack([g,g+.5])*a+rng.normal(size=(2*m**3,3))*.06+.3)%(m*a)
def forms(n,rng,scr):
    m=round((n/2)**(1/3));reg=2*m**3==n;L=n**(1/3);P=even(m,rng) if reg else loose(n,L,rng);V,Z=s.closed_box(P,np.full(3,L),3.2);S=[{},{},{}];T=len(V);rows=[]
    def key(c,idx):# a simplex by its places and shifts, sorted; sign of the sorting
        a=[(int(V[c,i]),*map(int,Z[c,i])) for i in idx];o=sorted(range(len(a)),key=lambda q:a[q]);sg=round(np.linalg.det(np.eye(len(a))[o]));b=a[o[0]][1:];return tuple((a[q][0],*(np.array(a[q][1:])-b)) for q in o),sg
    E=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)];F=[(0,1,2),(0,1,3),(0,2,3),(1,2,3)];ei=np.zeros((T,6),int);es=ei*0;fi=np.zeros((T,4),int);fs=fi*0;l2={}
    for c in range(T):
        for a,(i,j) in enumerate(E):k,sg=key(c,(i,j));ei[c,a]=S[1].setdefault(k,len(S[1]));es[c,a]=sg;l2[ei[c,a]]=((P[V[c,i]]+Z[c,i]*L-P[V[c,j]]-Z[c,j]*L)**2).sum()
        for a,f in enumerate(F):k,sg=key(c,f);fi[c,a]=S[2].setdefault(k,len(S[2]));fs[c,a]=sg
    nE,nF=len(S[1]),len(S[2]);l=np.array([l2[q] for q in range(nE)]);good=None
    def geo(l):
        q=np.zeros((T,4,4))
        for a,(i,j) in enumerate(E):q[:,i,j]=q[:,j,i]=l[ei[:,a]]
        B=(q[:,1:,:1]+q[:,:1,1:]-q[:,1:,1:])/2;return B
    s0=scr;ends=np.zeros((nE,2),int)
    for k,e in S[1].items():ends[e]=k[0][0],k[1][0]
    u=rng.normal(size=n);least=np.linalg.eigvalsh(geo(l))[:,0]# stretch space around every place by its own factor; less of it if a cell would turn inside out
    for _ in range(60):
        B=geo(l*np.exp(s0*(u[ends[:,0]]+u[ends[:,1]])))
        if (np.linalg.eigvalsh(B)[:,0]>.1*least).all():break
        s0*=.9
    else:raise SystemExit('no scrambling fits')
    turn=np.zeros(nE)
    N_=np.linalg.inv(B);g4=np.zeros((T,4,4));g4[:,1:,1:]=N_;g4[:,0,1:]=g4[:,1:,0]=-N_.sum(1);g4[:,0,0]=N_.sum((1,2))
    for a,(i,j) in enumerate(E):p,q=[x for x in range(4) if x not in(i,j)];np.add.at(turn,ei[:,a],np.arccos(np.clip(-g4[:,p,q]/np.sqrt(g4[:,p,p]*g4[:,q,q]),-1,1)))
    bend=float(np.sqrt(np.mean((2*pi-turn)**2)))
    vol=np.sqrt(np.linalg.det(B))/6;H=np.linalg.inv(B);G=np.zeros((T,4,4));G[:,1:,1:]=H;G[:,0,1:]=G[:,1:,0]=-H.sum(1);G[:,0,0]=H.sum((1,2));I=(1+np.eye(4))/20
    r=np.arange(T);M0=sp.csr_matrix(((vol[:,None,None]*I).ravel(),(np.repeat(V,4,1).ravel(),np.tile(V,(1,4)).ravel())),(n,n))
    m1=np.zeros((T,6,6))
    for a,(i,j) in enumerate(E):
        for b,(k,q) in enumerate(E):m1[:,a,b]=vol*es[:,a]*es[:,b]*(I[i,k]*G[:,j,q]-I[i,q]*G[:,j,k]-I[j,k]*G[:,i,q]+I[j,q]*G[:,i,k])
    M1=sp.csr_matrix((m1.ravel(),(np.repeat(ei,6,1).ravel(),np.tile(ei,(1,6)).ravel())),(nE,nE));m2=np.zeros((T,4,4));cyc=lambda f:[(f[0],f[1],f[2]),(f[1],f[2],f[0]),(f[2],f[0],f[1])]
    for a,f in enumerate(F):
        for b,h in enumerate(F):m2[:,a,b]=4*vol*fs[:,a]*fs[:,b]*sum(I[i,k]*(G[:,j,m]*G[:,q,p]-G[:,j,p]*G[:,q,m]) for i,j,q in cyc(f) for k,m,p in cyc(h))
    M2=sp.csr_matrix((m2.ravel(),(np.repeat(fi,4,1).ravel(),np.tile(fi,(1,4)).ravel())),(nF,nF));M3=sp.diags(1/vol)
    d0=sp.lil_matrix((nE,n));d1=sp.lil_matrix((nF,nE));d2=sp.lil_matrix((T,nF));ek={k:i for k,i in S[1].items()}
    for k,i in S[1].items():d0[i,k[0][0]]-=1;d0[i,k[1][0]]+=1
    for c in range(T):
        for a,(i,j,q) in enumerate(F):
            for (u,v),sg in(((j,q),1),((i,q),-1),((i,j),1)):b=E.index((u,v));d1[fi[c,a],ei[c,b]]=sg*es[c,b]*fs[c,a]
            d2[c,fi[c,a]]=(-1)**(3-a)*fs[c,a]
    d0,d1,d2=d0.tocsr(),d1.tocsr(),d2.tocsr();assert abs(d1@d0).max()==0 and abs(d2@d1).max()==0
    return L,(M0,M1,M2,M3),(d0,d1,d2),s0,bend,float(vol.sum())
def look(n,seed,scr):
    rng=np.random.default_rng(seed);L,M,d,used,bend,V3=forms(n,rng,scr);k2=(2*pi/V3**(1/3))**2;out={};nE,nF,T=M[1].shape[0],M[2].shape[0],M[3].shape[0]
    r1=int((np.linalg.eigvalsh((d[1].T@d[1]).toarray().astype(float))>1e-9).sum());r0=int((np.linalg.eigvalsh((d[0].T@d[0]).toarray().astype(float))>1e-9).sum());r2=int((np.linalg.eigvalsh((d[2]@d[2].T).toarray().astype(float))>1e-9).sum())# ranks of the bare derivative: nothing about lengths enters
    def low(A,B,z):return la.eigh(A,B,eigvals_only=True,subset_by_index=[z,z+13])# z = how many are exactly zero
    out['places']=low((d[0].T@M[1]@d[0]).toarray(),M[0].toarray(),n-r0);out['contacts']=low((d[1].T@M[2]@d[1]).toarray(),M[1].toarray(),nE-r1)
    q=sp.diags(np.sqrt(M[3].diagonal()));Y=q@d[2];C=Y@spsolve(M[2].tocsc(),Y.T.tocsc());C=np.asarray(C.todense());out['walls']=la.eigh((C+C.T)/2,eigvals_only=True,subset_by_index=[T-r2,T-r2+13])
    out={k:[float(x) for x in np.sqrt(np.abs(v)/k2)] for k,v in out.items()};dims=[m.shape[0] for m in M];return dict(places=n,seed=seed,stretched_by=round(used,3),usual_bend_at_a_contact=round(bend,3),at_rest_with_no_weight=int(sum(dims)-2*(r0+r1+r2)),parts=dims,notes_over_lowest=out)
if __name__=='__main__':
    R['fields on the parts themselves']=Pool(4).starmap(look,[(432,8,.3),(250,7,.3),(250,7,0),(128,9,.3),(130,6,0),(128,9,0),(54,3,.3),(70,5,0)],1)
    for q in R['fields on the parts themselves']:q['lowest_group, where 6, 12 and 6 are right']={k:[round(float(np.mean(v[:m])),3),round(max(v[:m])-min(v[:m]),3),round(v[m],3)] for (k,v),m in zip(q['notes_over_lowest'].items(),(6,12,6))};q.pop('notes_over_lowest')
    # 4. the known particles and the strength of gravity: sum of k, exact
    k=dict(scalar=1/6,weyl=1/6,vector=-2/3);R['strength from the known kinds']=dict(three_families_with_right_handed_neutrinos_no_higgs=48*k['weyl']+12*k['vector'],without_them=45*k['weyl']+12*k['vector'])
    l=np.arange(4000.);deg=(2*l+3)*(l+1)*(l+2)/6;x=l*(l+3);c=[(np.sum(deg*np.exp(-t*x*(x+2)))-1/(12*t))*t**.5 for t in(1e-6,1e-7,1e-8)];R['the 36 extra fields push gravity the way of an ordinary scalar']=dict(measured=[round(float(q),4) for q in c],expected=2/6*pi**.5/4)
    json.dump(R,open(f'{HERE}/others_checks.json','w'),indent=1);print(json.dumps(R,indent=1))
