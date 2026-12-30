"""Can a neutrino be its own opposite? What the twelve carriers allow, and what the sign says to it.   python own_opposite.py"""
import io,contextlib
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):import halves as h
P=np.zeros((32,32));P[16:,16:]=np.eye(16);R=[]
for m in h.N:R.append((np.kron(np.eye(32),m)-np.kron(m.T,np.eye(32))))
A=np.concatenate(R+[np.kron(np.eye(32),h.JJ)+np.kron(h.JJ.T,np.eye(32))])                    # commutes with the twelve and turns plus into minus
s=[v.reshape(32,32).T for v in h.null(A)];print('links from matter to opposite matter that all twelve carriers allow: %d real numbers'%len(s))
for v in s:i,j=np.unravel_index(np.argmax(abs(v)),v.shape);w=np.linalg.norm(v[24:26,24:26]);print('   lies wholly in the unchanged state (fixed after, single):',abs(w-np.linalg.norm(v))<1e-9)
print('does any of them keep the sign?',any(np.allclose(v@h.JJ,h.JJ@v) for v in s))
n={'single':1,'triple':1};print('count of matter (each single 1, each triple 1): two neutrons to two protons and two electrons: before %d, after %d'%(6,6+2),'; proton to positron and pion: before %d, after %d'%(3,-1))
