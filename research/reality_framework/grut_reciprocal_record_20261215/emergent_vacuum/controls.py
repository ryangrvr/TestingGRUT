"""The boundary-compatible normal mode, positive periodic calibration and quiet rest jump."""
from support import *
from scan import vacuum
from fronts import CHI,TAU
from spectra import krylov,measure,score
from prediction import poles

def sine(L):
    g=cube(L);V=vacuum(g)
    p=g.pos[g.base]+L//2+1
    data=[]
    for m in range(1,L):
        face=(g.normal==2)*np.sin(np.pi*m*p[:,0]/L)*np.sin(np.pi*p[:,1]/L)
        v=g.C.T@face
        eigen=4*(np.sin(.5*np.pi*m/L)**2+np.sin(.5*np.pi/L)**2)
        error=np.linalg.norm(V@v-eigen*v)/np.linalg.norm(v)
        assert error<1.e-11
        data.append(dict(m=m,omega=np.sqrt(eigen),residual=error))
    return data

def periodic():
    # Real cyclic chain for the y,z invariant sector of the 3D torus.
    n=32;I=sp.eye(n,format='csr');O=sp.csr_matrix((n,n))
    g=Graph.__new__(Graph);g.n=n;g.e=g.f=3*n
    z=np.arange(n);g.i=np.tile(z,3);g.j=np.r_[np.roll(z,-1),z,z]
    g.axis=np.repeat(np.arange(3),n);g.base=g.i;g.normal=g.axis
    g.G=grad(g.i,g.j,n);g.L=g.G.T.tocsr()@g.G;g.deg=np.full(n,6.)
    g.U=sp.vstack((I,I,I),format='csr')
    diff=g.G[:n]
    g.C=sp.bmat([[O,O,O],[O,O,-diff],[O,diff,O]],format='csr')
    g.flux=(g.normal==2).astype(float)
    g.owner=g.i
    t=g.tangent(NU,math.sqrt(NU))
    u=1/math.sqrt(2)
    assert np.max(abs(np.exp(t.r)-u))<1.e-10
    k=math.pi/4;h=2*math.sin(k/2)
    # Exact ordered dispersion for these microscopic parameters.
    comp=3+CHI*h*h
    out={}
    for pol in (1,2):
        for active in (False,True):
            K,M=t.matrices(active);p=np.zeros(K.shape[0])
            p[pol*n:(pol+1)*n]=np.sin(z*k)
            mix=pol==1 and active
            x,w=poles(h,1.,u,TAU*comp if mix else None,
               (u-1/u)/(2*math.sqrt(NU*comp)),other=(pol==2))
            actual,weight=measure([krylov(K,M,p,len(x))],len(x))
            expected=dict(frequencies=np.sqrt(x),weights=w)
            s=score((actual,weight),expected)
            err=np.max(abs(np.sqrt(actual)-np.sqrt(x)))
            assert s['passed'] and err<1.e-8 and s['residue_L1']<1.e-9
            # Test annihilation in the full invariant sector, beyond the fitted Krylov dimension.
            v=p
            for root in x:v=K@(M@v)-root*v
            defect=np.linalg.norm(M@v)/np.linalg.norm(M@p)
            assert defect<1e-9
            out[str(pol)+('live' if active else 'fixed')]=dict(**expected,max_dw=err,
                    residual=defect,residue_L1=s['residue_L1'])
    return out

def jumps(w):
    exe=(w/'rest').resolve()
    subprocess.run(['g++','-O3','-std=c++17','-ffp-contract=off','-I',str(CC),
                    str(ROOT/'rest.cpp'),'-o',str(exe)],check=True)
    jump={}
    for n,s in json.loads((w/'audit.json').read_text())['selected'].items():
        data=subprocess.check_output([str(exe),str(w/f's{s}'),str(s)],text=True).split()
        keys='events peak peak_damage final_active first_tile gauss naive rings'.split()
        jump[n]={k:float(v) if k in ('gauss','naive') else int(v) for k,v in zip(keys,data,strict=True)}
    return jump
if __name__=='__main__':
    w=Path(sys.argv[1]);data=dict(standing={n:sine(n) for n in [16,32]},
                    periodic=periodic(),jumps=jumps(w))
    print(data['periodic']);print(data['jumps'])
    dump(w/'controls.json',data)
