"""Fourier control for the *actual* impulse supported on the measured interior."""
from common import *
k=math.pi/4
times=np.arange(49)/4

def forecast(fs,B,pol,live):
    h=2*math.sin(k/2);nu=2*fs;u=1/math.sqrt(1+B**2/nu)
    tau=2*fs*(1-fs)/729;chi=(1-2*fs)**2/(8*fs*(1-fs))
    a=h*math.sqrt(1/u-u);b=h*math.sqrt(tau)*(u-1/u)/(2*math.sqrt(nu))
    H=np.array([[h*h,a,0.],[a,h*h+1/u,b],[0.,b,tau*h*h*(3+chi*h*h)]])
    val,vec=np.linalg.eigh(H if pol==1 and live else H[:2,:2])
    weights=vec[0]**2
    if pol==2:weights*=val/h**2
    om=np.sqrt(val)
    assert abs(weights.sum()-1)<1.e-12
    return dict(weights=weights,frequencies=om,trace=np.cos(times[:,None]*om)@weights)

def bloch(d,fs,B,live):
    # Curl = forward-difference vector cross the link amplitude.
    # M=L L*, so L* K L is Hermitian even with clamped population.
    n=len(d);lap=(abs(d)**2).sum(axis=1)
    nu=2*fs;h=math.sqrt(1+B**2/nu);u=1/h
    tau=2*fs*(1-fs)/729;chi=(1-2*fs)**2/(8*fs*(1-fs))
    C=np.zeros((n,3,3),complex)
    for j in range(3):
        C[:,j,(j+2)%3]=d[:,(j+1)%3]
        C[:,j,(j+1)%3]=-d[:,(j+2)%3]
    K=np.zeros((n,6,6),complex)
    K[:,:3,:3]=u*(C.conj().transpose(0,2,1)@C)
    K[:,:3,3]=u*B*C[:,2,:].conj();K[:,3,:3]=u*B*C[:,2,:]
    K[:,3,3]=nu*(h+lap);K[:,3,5]=K[:,5,3]=(u-h)/2
    K[:,4,4]=u*u/nu;K[:,5,5]=3+chi*lap
    L=np.zeros_like(K)
    L[:,0,0]=L[:,1,1]=L[:,2,2]=math.sqrt(h)
    L[:,3,3]=1/math.sqrt(nu);L[:,4,2]=-B*math.sqrt(h)
    L[:,4,4]=np.sqrt(nu*h*(1+h*lap))
    if live:L[:,5,5]=np.sqrt(tau*lap)
    v,V=np.linalg.eigh(L.transpose(0,2,1)@K@L)
    assert v.min()>-1.e-10
    return np.sqrt(np.maximum(0,v)),V

def exact(fs,B,live,L,src):
    nu=2*fs;h=math.sqrt(1+B*B/nu)
    om,U=bloch(np.array([[np.exp(1j*k)-1,0,0]]),fs,B,live)
    errors=[]
    for a in (1,2):
        pred=forecast(fs,B,a,live)
        out=np.cos(times[:,None]*om[0])@abs(U[0,a,:])**2
        errors.append(max(abs(pred['trace']-out)))
    assert max(errors)<1.e-10,errors
    amp=np.fft.fftn(src,axes=(0,1,2)).reshape(-1,3,2)
    bins=np.arange(0,7.005,.005)
    hist=np.zeros((len(bins)-1,2));z=np.zeros((len(times),2));den=np.zeros(2)
    below=np.zeros(2);d=np.exp(2j*math.pi*np.fft.fftfreq(L))-1
    for i in range(0,len(amp),8192):
        w=amp[i:i+8192]
        grid=np.stack(np.unravel_index(np.arange(i,i+len(w)),(L,L,L)),axis=1)
        om,U=bloch(d[grid],fs,B,live)
        wt=h*abs(U[:,:3,:].conj().transpose(0,2,1)@w)**2
        wt=wt.reshape(-1,2);om=om.ravel()
        z+=np.cos(times[:,None]*om)@wt;den+=wt.sum(axis=0)
        below+=wt[om<.2].sum(axis=0)
        for j in range(2):hist[:,j]+=np.histogram(om,bins,weights=wt[:,j])[0]
    assert np.max(abs(hist.sum(axis=0)/den-1))<1.e-10
    return [dict(trace=z[:,j]/den[j],below_02=below[j]/den[j],axial_error=errors[j],
        histogram=hist[:,j]/den[j]) for j in range(2)]
