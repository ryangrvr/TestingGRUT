"""The reviewer's find: at twice the time of the first write the receiver is back and a conditional sign is left. Rebuilt. And how contacts and pairings go together. For WHAT_A_LINK_IS.md, sections 1 and 2. Exact, seconds.    python twice_the_time.py"""
import contacts_are_turns as z,numpy as np
from scipy.linalg import expm
k,P=z.zero(6);I=np.eye(5);SS={e:(p/2-I/4) for e,p in P.items()};q=lambda a,b:SS[min(a,b)-1,max(a,b)-1];sw=lambda a,b:P[min(a,b)-1,max(a,b)-1]
H=sum(q(*e) for e in((1,3),(2,3),(3,4),(4,5),(4,6)));a=q(1,2)+.75*I;c=q(5,6)+.75*I;m=q(3,4)+.75*I
T=np.pi/2**.5;M=H+.75*I
print('M^2=2ac',np.abs(M@M-2*a@c).max(),'| U(T)=phase(1-2ac)',np.abs(expm(-1j*H*T)-np.exp(.75j*T)*(I-2*a@c)).max())
def spin(t):J=sum(q(x,y) for i,x in enumerate(t) for y in t[:i])*2+9/4*I;w,v=np.linalg.eigh(J);return v[:,abs(w-.75)<1e-9]
A=spin((1,2,3));Q=A@A.T;five=I-Q;print('triples 123 of size one half: ways',A.shape[1],'| left over',round(np.trace(five)))
U=expm(-1j*H*T)*np.exp(-.75j*T);print('on the four: loss into the fifth at T %.1e'%np.abs(five@U@Q).max(),'signs',np.round(np.linalg.eigvals(A.T@U@A).real,6))
X=(sw(1,3)-sw(2,3))/3**.5;print('X on four squares to one',np.abs(Q@X@X@Q-Q).max(),'dead on the fifth',np.abs(X@five).max(),'X(T)=(1-2c)X',np.abs(U.conj().T@X@U-(I-2*c)@X).max())
g=2**.5;w=0
for t in np.linspace(0,T,40):
    Ut=expm(-1j*H*t);Xt=Ut.conj().T@X@Ut;w=max(w,np.abs(Q@(Xt@X+X@Xt)@Q/2-Q@((I-c)+c*np.cos(g*t))@Q).max())
print('two-time comparison, largest miss',w);one=A@np.linalg.eigh(A.T@(a@c)@A)[1][:,-1:];print('transient loss from 11, largest miss',max(abs(float((np.abs(five@expm(-1j*H*t)@one)**2).sum())-np.sin(g*t)**2/9) for t in np.linspace(0,T,40)))
print('triplet-triplet weight inside the four and in the fifth',round(float(np.trace(Q@a@c)),4),round(float(np.trace(five@a@c)),4))
print('--- pairs as links');k,P=z.zero(4);sw=lambda a,b:P[a-1,b-1];I=np.eye(2)
def pair(a,b):w,v=np.linalg.eigh(sw(a,b));return v[:,0]# the way to be zero in which a and b are settled
p12,p23,p13=pair(1,2),pair(2,3),pair(1,3);print('overlaps of the three pairings',[round(abs(float(x@y)),4) for x,y in((p12,p23),(p23,p13),(p12,p13))])
for x,nm in((sw(2,3),'contact of 2 and 3'),):y=expm(-1j*np.pi/2*x)@p12;print(nm,'takes 12|34 to 13|24 with certainty',round(abs(np.vdot(p13,y))**2,10),'and to 14|23',round(abs(np.vdot(p23,y))**2,4))
