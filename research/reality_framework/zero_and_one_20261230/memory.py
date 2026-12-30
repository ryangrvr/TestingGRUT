"""Does what a relation remembers change what happens next?   python memory.py
Two emitters (each full or empty, energy 1), a distance d apart, in one common field that is empty at the start. Nothing is chosen but the coupling and the distance.
Psi+- = (|01> +- |10>)/sqrt2: the same parts, the same numbers, the same energy, no light. Only the relation differs."""
import json
import numpy as np
from scipy.integrate import solve_ivp
out={}
f=lambda x:np.sinc(x/np.pi)
# ---- 1. exact quantum evolution, emitters + 4000 waves of the field, no rate put in ------------
def emitted(sign,d,G=.01,n=4000,top=3.,t=np.array([20.,50.,100.])):
    w=(np.arange(n)+.5)*top/n;J=G/(2*np.pi)*w*(1+sign*f(w*d) if sign else 1.);g=np.sqrt(J*top/n)                 # field in three directions; a wave reaches both emitters
    H=np.diag(np.r_[1.,w]);H[0,1:]=H[1:,0]=g;E,U=np.linalg.eigh(H);c=(U*U[0])@np.exp(-1j*np.outer(E,t));return (abs(c[1:])**2*w[:,None]).sum(0),abs(c[0])**2,float((H@np.r_[1.,np.zeros(n)])[0])
for nm,d in(('close, a twentieth of a wave',2*np.pi/20),('a quarter wave',np.pi/2),('one and a half waves',3*np.pi)):
    row={}
    for s,k in((1,'plus'),(-1,'minus'),(0,'no relation')):
        e,p,E0=emitted(s,d);row[k]=[float(x) for x in e];r=float(-np.log(p[2]/p[1])/50/.01);row[k+' rate']=r
        assert abs(E0-1)<1e-12
    row['expected']=[float(1+f(d)),float(1-f(d)),1.];out[nm]=row
    print(nm,'| energy in light after 50: + %.3f  - %.3f  none %.3f'%(row['plus'][1],row['minus'][1],row['no relation'][1]),'| rate + %.3f - %.3f none %.3f'%(row['plus rate'],row['minus rate'],row['no relation rate']),'| 1+-sin(kd)/kd: %.3f %.3f'%tuple(row['expected'][:2]))
# amplitude of the minus relation into a wave k is (1-U)/sqrt2 with U = exp(i k.d) once around the loop
x=np.linspace(-1,1,20001);print('average of |1-U|^2/2 over directions at a quarter wave: %.4f'%(np.trapezoid(abs(1-np.exp(1j*np.pi/2*x))**2/2,x)/2),' 1-sin/kd: %.4f'%(1-f(np.pi/2)))
# ---- 2. no loop, no difference: each emitter with a field of its own (any coupling, any time) -----
rng=np.random.default_rng(3);D=4
def rnd(n):a=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n));return a+a.conj().T
def light(sign,joined):
    HA,HB=rnd1,rnd2;A=np.kron(HA,np.eye(2*D))+np.kron(np.eye(2*D),HB)                                                 # order: emitter1, field1, emitter2, field2
    if joined:A=A+.7*np.kron(np.kron(np.eye(2),X1),np.kron(np.eye(2),X2))                                             # the two fields touch: a way from one to the other
    E,U=np.linalg.eigh(A);z=np.zeros((2,D,2,D),complex);z[0,0,1,0]=1/2**.5;z[1,0,0,0]=sign/2**.5;v=(U*np.exp(-1j*E*.9))@(U.conj().T@z.ravel());p=abs(v.reshape(2,D,2,D))**2;return p.sum((0,2))
rnd1,rnd2,X1,X2=rnd(2*D),rnd(2*D),rnd(D),rnd(D)
a,b=light(1,False),light(-1,False);c,e=light(1,True),light(-1,True)
o=dict(alone=float(max(abs(a.sum(0)-b.sum(0)).max(),abs(a.sum(1)-b.sum(1)).max())),joined=float(abs(c.sum(1)-e.sum(1)).max()));out['no loop']=o;print('difference in either field between + and -: fields apart %.1e, fields that touch %.3f'%(o['alone'],o['joined']))
# ---- 3. both full, no relation, no light: the first light makes the relation, the relation changes the second -----
def pair(x):
    q=f(x);P=lambda t,y:[-2*y[0],(1+q)*(y[0]-y[1]),(1-q)*(y[0]-y[2])];t=np.linspace(0,8,8001);y=solve_ivp(P,(0,8),[1,0,0],t_eval=t,rtol=1e-11,atol=1e-13).y
    I=2*y[0]+(1+q)*y[1]+(1-q)*y[2];return t,I,y
for x in(.1,np.pi/2,3*np.pi):
    q=f(x);first=[(1+q)/2,(1-q)/2];print('kd=%.2f: second light faster than without relation by %.4f = 1+f*f %.4f'%(x,first[0]*(1+q)+first[1]*(1-q),1+q*q));out[f'second, kd={x:.2f}']=float(1+q*q)
# ---- 4. many close together: N full, no light ----------------------------------------------------
N=200;r=np.array([(N-n)*(n+1.) for n in range(N)]+[0]);p0=np.zeros(N+1);p0[0]=1
s=solve_ivp(lambda t,p:np.r_[0,r[:-1]*p[:-1]]-r*p,(0,.12),p0,method='LSODA',t_eval=np.linspace(0,.12,601),rtol=1e-8,atol=1e-12);y=(np.arange(N+1)@s.y)/N;I=r@s.y
print('N=200 close together: brightest %.0f, without relations at most %d; ratio to N^2 %.3f'%(I.max(),N,I.max()/N**2));out['N=200']=dict(brightest=float(I.max()),alone=N)
# one single run of it: y' = N (y - y*y) + 1 (the 1 is the light that comes by itself)
json.dump(out,open('memory.json','w'),indent=1)
