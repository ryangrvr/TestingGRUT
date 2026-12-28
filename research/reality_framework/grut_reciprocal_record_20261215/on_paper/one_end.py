"""Own and shared part of a table of three made from one two-state thing, or from several. For DOORS.md, section 4. The construction is Kleppe's, 2612.28491.    python one_end.py     seconds; writes one_end.json"""
import os,json,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__));rng=np.random.default_rng(1);S=np.roll(np.eye(3),1,0)
def table(w):a=(abs(w)**2).sum(-1);z=(w**2).sum(-1)/2**.5;return a[...,None,None]*np.eye(3)+z[...,None,None]*S+z.conj()[...,None,None]*S.T
def own(A):return np.einsum('kii->k',A).real**2/3/np.einsum('kij,kji->k',A,A).real
R={f'made from {n}':[float(q) for q in(lambda s:(s.min(),np.median(s),s.max()))(own(table(rng.normal(size=(100000,n))+1j*rng.normal(size=(100000,n)))))] for n in(1,2,3)}
R['measured: leptons, up quarks, down quarks']=[.500002,.3756,.4457];json.dump(R,open(f'{HERE}/one_end.json','w'),indent=1);print(R)
