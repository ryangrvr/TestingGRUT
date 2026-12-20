"""Charged Maxwell solution with a moving canonical basis of paths and cycles."""
from inputs import *
from scipy.fft import dct
import subprocess
ld=np.longdouble

def evolve(g):
    # Longitudinal static displacement with nonzero charge, plus a transverse impulse.
    # cos(t sqrt(K)) and sin(t sqrt(K))/sqrt(K), K=C C^T, 0<=K<=16.
    C=g.C;N=1024
    angle=(np.arange(N)+.5)*math.pi/N
    omega=4*np.cos(angle/2);times=np.arange(1,13)*27/np.sqrt(1.5)
    phase=times[:,None]*omega
    coeff=dct(np.vstack([np.cos(phase),np.sin(phase)/omega]),type=2,axis=1)/N
    coeff[:,0]*=.5
    field=.1*(g.normal==2)*bell(g.pos)[g.base]+.003*np.sin(.73*np.arange(g.f))
    prev=field;x=C@(C.T@field)/8-field
    final=np.zeros((24,g.f));block=np.empty((32,g.f))
    for j in range(N):
        if j>=2:
            prev,x=x,(C@(C.T@x))*.25-2*x-prev
        block[j%32]=prev if j==0 else x
        if j%32==31:final+=coeff[:,j-31:j+1]@block
    return field,final,times

def one(job):
    root,w,i=job;g,b,folder=graph(root,i);m=g.e-b
    angles=w/f'angles{i}'
    subprocess.run([w/'angle',folder/'initial',angles],check=True)
    prog=np.fromfile(angles).reshape(12,m)
    paths0=[u[0] for u in paths(g,b)]
    l=np.array(list(map(len,paths0)));v=np.concatenate(paths0)
    P=sp.csr_matrix((np.sign(v).astype(ld),(abs(v)-1,np.repeat(np.arange(m),l))),shape=(b,m))
    C=g.C.astype(ld);G=g.G.astype(ld)
    assert (G[:b].T@P-G[b:].T).nnz==0
    field,Z,times=evolve(g);f=field.astype(ld)
    # A single charged test with exactly representable source amplitude.
    phi=np.zeros(g.n,dtype=ld);phi[0]=ld(1)/32
    chargefield=G@phi;rho=G.T@chargefield
    norm=lambda x:np.sqrt(x@x)
    maxabs=lambda x:float(np.max(abs(x)))
    init=chargefield+C.T@f;E0=init@init
    # Derivatives for checking the symplectic one-form including the gate.
    rng=np.random.default_rng(6971+i)
    def draw(k):return rng.normal(size=k).astype(ld)/100
    da,da0,dt=draw(g.e),draw(m),draw(m)
    nonzero,maxload=0,int(max(abs(P)@np.ones(m)))
    samples=[]
    for j,t in enumerate(times):
        # The transported solution is F(theta(t)) U(t) F(theta(0))^-1.
        # No approximation that identifies a bypass integral with an edge potential.
        D0=chargefield+C.T@Z[j].astype(ld);A0=chargefield*ld(t)+C.T@Z[j+12].astype(ld)
        oldflux=C@A0
        alpha=(1-prog[j].astype(ld))*np.arccos(ld(0))
        c=np.cos(alpha);s=np.sin(alpha)
        bypass=P.T@A0[:b];loop=A0[b:]-bypass
        active=c*loop;memory=s*loop
        direct=c*D0[b:];spare=s*D0[b:]
        Dr=D0[:b]+P@(D0[b:]-direct)
        A=np.r_[A0[:b],bypass+active];Dlive=np.r_[Dr,direct]
        restored=c*direct+s*spare
        Dback=np.r_[Dr+P@(direct-restored),restored]
        Aback=np.r_[A0[:b],bypass+c*active+s*memory]
        flux=C@Aback;total=flux@flux+Dback@Dback
        # Check the full shear + rotation with nonzero arbitrary spare data.
        q0,p0=draw(m),draw(m)
        l1=c*loop-s*q0;l2=s*loop+c*q0
        p1=c*D0[b:]-s*p0;p2=s*D0[b:]+c*p0
        mom=loop*p0-q0*D0[b:]
        h=da[b:]-P.T@da[:b]
        da1=c*h-s*da0-l2*dt;da2=s*h+c*da0+l1*dt
        before=D0@da+p0@da0
        after=(D0[:b]+P@D0[b:])@da[:b]+p1@da1+p2@da2-mom@dt
        naive=np.r_[D0[:b],direct]
        nonzero+=int((prog[j]<1).sum())
        samples.append(dict(time=float(t),changed=int((prog[j]<1).sum()),
           gauss=maxabs(G.T@Dlive-rho),control_gauss=maxabs(G.T@naive-rho),
           direct_flux_relative=float(norm(C@A-oldflux)/norm(oldflux)),
           decoded_flux=maxabs(flux-oldflux),inverse_A=maxabs(Aback-A0),inverse_D=maxabs(Dback-D0),
           energy=float(abs(total/E0-1)),form_error=float(abs(after-before)),
           omitted_form=float(abs(mom@dt)),pair_energy=float((memory@memory+spare@spare)/E0)))
    assert nonzero>0
    result=dict(index=i,paths=m,maximum_path_sharing=maxload,permanent_charge=maxabs(rho),samples=samples,
                maxima={k:max(a[k] for a in samples) for k in samples[0]})
    print(i,result['maxima'],flush=True)
    return result

if __name__=='__main__':
    root,w=[Path(x).resolve() for x in sys.argv[1:]]
    subprocess.run(['g++','-O3','-std=c++17',HERE/'angles.cpp','-o',w/'angle'],check=True)
    with ProcessPoolExecutor(3) as pool:dump(w/'circulation.json',list(pool.map(one,[(root,w,i) for i in range(150,154)])))
