"""First recrossing of finite reflecting repair tracks in the stationary branch.
Original raw bonds are held occupied. No post-recrossing evolution is assumed.
"""
from common import *
from ballot import P

def one(w,d):
    idx=d['index'];n=d['n'];g=read(w/'new'/str(idx),n,'repair')
    b=d['reference']['counts'][1]
    tape=(np.random.default_rng(d['seed']+903117).random((n,3,8,18))<P).sum(axis=-1)
    e=np.arange(b,g.e)
    a=g.axis[e];i=g.i[e];j=g.j[e]
    def witness(keep):
        p=np.full((n,6),-1)
        p[g.i[keep],2*g.axis[keep]]=g.j[keep]
        p[g.j[keep],2*g.axis[keep]+1]=g.i[keep]
        found=np.zeros(len(e),bool)
        for h in range(6):
            v=p[i,h];u=p[j,h]
            found|=(h//2!=a)&(v>=0)&(u>=0)&(p[v,2*a]==u)
        return found
    initial=np.arange(g.e)<b
    first=(tape[i,a,0]>=5)&witness(initial)
    assert first.any()
    # Full-occupancy graph if the simultaneous first recrossings begin.
    keep=np.ones(g.e,bool);keep[e[first]]=False
    orphan=~witness(keep)&~first
    start=d['clock']['finish'];end=start+12*27/math.sqrt(1.5)
    cases=[]
    for X in (16,32,64):
        # A slider on the plateau travels at 2/T after reaching x=1 at T.
        # Earliest T=5 and start=0 so first recrossing is exactly 5 X.
        wall=5*(X+1)/2
        recross=wall+5*(X-1)/2
        cases.append(dict(wall=X,first_bounce=wall,first_return=recross,
            margin=recross-end,completed_before_return=bool(end<recross)))
    ans=dict(index=idx,last_completion=start,end=end,min_integer_wall=math.floor(end/5)+1,
        first_simultaneous=int(sum(first)),unsupported_other_gates=int(sum(orphan)),
        edge_test=stats(g.i[keep],g.j[keep],n),cases=cases)
    print(idx,ans,flush=True)
    return ans

if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    data=json.loads((w/'symmetry.json').read_text())
    dump(w/'returns.json',[one(w,d) for d in data])
