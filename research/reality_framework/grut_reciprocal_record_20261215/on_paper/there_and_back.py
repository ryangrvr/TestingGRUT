"""Own = shared from going and coming back? For DOORS.md, section 4.    python there_and_back.py     seconds; writes there_and_back.json
B is a table of n by n numbers at random, with no name preferred. A = B B+ is to go and to come back. Own part = (mean pitch of A)^2 over the mean of its squares."""
import os,json,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__));rng=np.random.default_rng(1);R={}
for n in(2,3,4,8):
    B=rng.normal(size=(400000 if n<5 else 60000,n,n))+1j*rng.normal(size=(400000 if n<5 else 60000,n,n));A=B@B.conj().transpose(0,2,1);t1=np.einsum('kii->k',A).real/n;t2=np.einsum('kij,kji->k',A,A).real/n;s=t1**2/t2
    # exact: mean of t1 is n, mean of t2 is 2 n^2 (in units of the size of one entry, here 2)
    R[str(n)]=dict(square_of_the_mean_over_mean_of_squares=float(t1.mean()**2/t2.mean()),exact=.5,one_world_at_a_time=[float(np.median(s)),float(np.quantile(s,.16)),float(np.quantile(s,.84))])
json.dump(R,open(f'{HERE}/there_and_back.json','w'),indent=1);print(json.dumps(R,indent=1))
