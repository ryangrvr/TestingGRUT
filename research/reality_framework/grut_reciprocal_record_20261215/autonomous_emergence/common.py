"""Inputs for the closed-ledger tests. Signed ports are taken from actual admissions."""
from pathlib import Path
import sys,math,json,hashlib
import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import dijkstra,connected_components
ROOT=Path(__file__).resolve().parent
EV=ROOT.parent/'emergent_vacuum'
sys.path.insert(0,str(EV))
from support import read,make_table,dump,D,solve,grad

def load(root,idx):
    z=Path(root)/str(idx);d=json.loads((z/'result.json').read_text())
    n=d['n'];seed=d['seed'];before=d['reference']['counts'][1]
    old=(z/f's{seed}0.txt').read_bytes()
    assert hashlib.sha256(old).hexdigest()==d['reference']['stream_sha256']
    assert (z/f'rep{n}.txt').read_bytes().startswith(old)
    assert (z/f'srep{n}.rings').stat().st_size==0 and d['terminal']=='terminal'
    g=read(z,n,'repair')
    assert g.e==before+sum(d['ledger']['rounds']) and g.n==n
    return g,d,before

def depth(i,j,n):
    a=grad(i,j,n);L=(a.T@a).tocsr();deg=L.diagonal()
    assert max(deg)<=6
    A=sp.diags(deg)-L
    assert connected_components(A,directed=False,return_labels=False)==1
    return dijkstra(A,indices=np.where(deg<6)[0],min_only=True,unweighted=True).astype(int)
def stats(i,j,n):
    z=depth(i,j,n)
    return dict(links=len(i),max_depth=int(z.max()),d12=int((z>=12).sum()),d21=int((z>=21).sum()))
def h0(q,r):
    x=q/54.;y=r/54.
    return x+y-2*np.sqrt(x*(1-x)*y*(1-y))
