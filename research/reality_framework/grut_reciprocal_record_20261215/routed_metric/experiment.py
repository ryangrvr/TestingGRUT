"""Rebuild, verify and summarize the routed-growth and shear experiment."""
import argparse
import concurrent.futures
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.optimize import brentq
from scipy.stats import binom

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "torsion_stitching_retention" / "tombstone_stitching_results.json"
COLUMNS = ("cap records unique edges stars radius depth ball_exponent tested_bonds mirrored "
           "square cube routed_queries routed_hits hits_beyond_5 max_hit_distance "
           "local_hops routed_hops update_hops peak_routed_query_hops").split()
FEE = math.log(2.)
TOTAL = 120
BATCHES = 12


def matched_cost():
    # Average over the original ballot law, independent of the new trajectories.
    rate = json.loads(SOURCE.read_text())["one_attempt_rates_by_local_rank"][2]
    n = np.arange(5,19)
    weights = binom.pmf(n,18,rate)
    mean = np.sum(weights*2.**(-n))/weights.sum()
    return float(-2*math.log(mean))


def compile_programs(tmp):
    for name in ("grow", "live"):
        subprocess.run(["g++", "-O3", "-ffp-contract=off", "-std=c++17", str(HERE / (name+".cpp")),
                        "-o", str(tmp/name)], check=True)


def growth(tmp, size, trials):
    rate = json.loads(SOURCE.read_text())["one_attempt_rates_by_local_rank"][2]
    seed = 18953 + size * 719 + 3 * 5393
    prefix = str(tmp/"stream") if size == 16 else "-"
    output = subprocess.check_output([str(tmp/"grow"), str(size**3), str(trials), str(seed),
                                     repr(rate), prefix], text=True)
    results = []
    for i, line in enumerate(output.splitlines()):
        row = {k: float(x) if k == "ball_exponent" else int(x)
               for k,x in zip(COLUMNS,line.split(),strict=True)}
        row["seed"] = seed + 62837*i
        row["hops_per_record"] = sum(row[k] for k in
            ("local_hops","routed_hops","update_hops"))/row["records"]
        row["star_fraction"] = row["stars"]/row["records"]
        row["ballot_inputs"] = 18*row["tested_bonds"]
        assert row["records"] == row["unique"]
        assert row["tested_bonds"]+row["mirrored"] == (row["square"]+row["cube"]
                                                        +row["routed_queries"])
        assert row["edges"] <= row["tested_bonds"]
        assert row["routed_queries"]-row["routed_hits"] >= row["records"]-1
        results.append(row)
    assert len(results) == trials
    return results


def assemble(stream, specification):
    """Replay accepted ports in order. No auditor addresses enter this function."""
    data = np.loadtxt(stream,dtype=int).tolist()
    nodes = 1 + max(max(a,b) for a,_,b,_ in data)
    ports = [[-1]*6 for _ in range(nodes)]
    depth = [-1]*nodes
    depth[0] = 0
    occupied = set()
    edges, faces, tiles = [], [], []
    # The four slots of a face are ordered as bottom, top, left, right.
    # They are edges in their own positive directions.
    for edge,(v,p,w,votes) in enumerate(data):
        assert depth[v]>=0 and 5<=votes<=18
        if depth[w] < 0:
            depth[w] = depth[v]+1
        a,b = (v,w) if p%2 == 0 else (w,v)
        axis = p//2
        stage = 1 + edge*BATCHES//len(data)
        assert ports[a][2*axis] == ports[b][2*axis+1] == -1
        ports[a][2*axis] = ports[b][2*axis+1] = edge
        edges.append((a,b,axis,votes,stage))
        for r in range(6):
            if r//2 == axis:
                continue
            left,right = ports[a][r],ports[b][r]
            if min(left,right) < 0:
                continue
            c,d = edges[left][1-r%2], edges[right][1-r%2]
            across = ports[c][2*axis]
            if across<0 or edges[across][1]!=d:
                continue
            f = (edge,across,left,right) if r%2==0 else (across,edge,left,right)
            faces.append(f)
            corners = {a,b,c,d}
            if corners.isdisjoint(occupied):
                # Use the newest edge and its opposite. Freeze that choice.
                assert len(corners)==4
                occupied.update(corners)
                tiles.append((*f,stage))
    assert min(depth)==0 and len({tuple(sorted(f)) for f in faces}) == len(faces)
    # Check each face again by starting at its unique lower corner.
    counted = 0
    for row in ports:
        for i,j in ((0,1),(1,2),(0,2)):
            x,y = row[2*i],row[2*j]
            if min(x,y)>=0:
                u,z = edges[x][1],edges[y][1]
                s,t = ports[u][2*j],ports[z][2*i]
                counted += (min(s,t)>=0 and edges[s][1]==edges[t][1])
    assert counted == len(faces)
    tile = {e:i for i,group in enumerate(tiles) for e in group[:2]}
    damage = np.zeros(len(tiles),dtype=int)
    adjacency = [set() for _ in tiles]
    incidence = []
    for f in faces:
        ids = sorted({tile[e] for e in f if e in tile})
        assert len(ids)<=2
        for i in ids:
            damage[i] += 1
            adjacency[i].update(set(ids)-{i})
        incidence.append((max(edges[j][-1] for j in f), *(ids+[-1,-1])[:2]))
    votes = np.array([edges[a][3]+edges[b][3] for a,b,*_ in tiles])
    degree = np.array([len(adj) for adj in adjacency])
    birth = np.array([t[-1] for t in tiles])
    assert min(votes)>=10 and max(damage)<=7 and max(degree)<=6
    with specification.open("w") as out:
        print(nodes,len(edges),len(tiles),len(faces),file=out)
        print(*depth,file=out)
        for item in edges+tiles+incidence:
            print(*item,file=out)
    return ({"receipt_stream_sha256": hashlib.sha256(stream.read_bytes()).hexdigest(),
             "records":nodes,"edges":len(edges),"plaquettes":len(faces),"switches":len(tiles),
             "max_neighbors":int(max(degree)), "avg_neighbors":float(degree.mean()),
             "mean_approvals_per_switch":float(votes.mean()),"damage_allowed":len(faces)//100},
            damage,degree,votes,birth)


def failure_bound(counts, damage, degree, votes, birth, price=FEE, horizon=TOTAL):
    """Tail of an independent upper process counting first possible hits.
    A switch need only be off and pass the upper-envelope proposal mark once.
    Treat every such hit as permanent and charge all affected original faces.
    """
    upper = .1*np.exp(np.minimum(0.,degree-2.-price*votes))
    hit = -np.expm1(-upper*np.maximum(0.,horizon-birth))
    allowed = counts["damage_allowed"]
    distribution = np.zeros(allowed+2)
    distribution[0] = 1.
    # Absorbing last state avoids cancellation near tail probability zero.
    for weight,prob in zip(damage,hit):
        nxt = distribution.copy()
        nxt[:-1] *= 1.-prob
        nxt[weight:-1] += prob*distribution[:-(1+weight)]
        nxt[-1] += prob*np.sum(distribution[-1-weight:-1])
        distribution = nxt
    assert abs(distribution.sum()-1)<1e-10
    return float(distribution[-1])


def bounds(args):
    price = brentq(lambda x:failure_bound(*args,price=x)-.01,0.,3.)
    time = brentq(lambda h:failure_bound(*args,horizon=h)-.01,12.,1e6)
    return {"failure_bound_120":failure_bound(*args),
            "sufficient_price_at_one_percent":price,"one_percent_bound_horizon":time}

LIVE = ("proposals accepted during_growth defect_entries first_loss peak_lost final_lost "
        "peak_u peak_v peak_shear_depth5 peak_kinetic_depth5 relative_pulse_change "
        "max_endpoint_change_depth5 growth_work switch_work absolute_switch_work "
        "max_work_residual structure_growth structure_switch momentum_error "
        "finite_difference_error final_energy uniform_shear_power_fraction").split()


def compare_tail():
    # Equal-weight upper process reduces exactly to a binomial upper tail.
    n=60
    args=({"damage_allowed":28},np.full(n,7),np.full(n,4),np.full(n,14),np.full(n,1))
    predicted=failure_bound(*args)
    p=-math.expm1(-.1*math.exp(2-14*FEE)*119)
    direct=float(binom.sf(4,n,p))
    assert abs(predicted-direct)<1.e-14
    return abs(predicted-direct)


def dynamics(tmp, trial, check_all):
    stream=tmp/f"stream{trial}.txt"
    config=tmp/f"config{trial}"
    args=assemble(stream,config)
    metadata=args[0]
    out={"trial":trial,"geometry":metadata,"bound":bounds(args)}
    seed=94311+trial*62837
    out["jump_seed"]=seed

    def replay(label,price,steps=4,control=None,forced=False):
        log=tmp/f"{trial}_{label}_events"
        endpoint=tmp/f"{trial}_{label}_state"
        args=[str(tmp/"live"),str(config),str(seed),repr(price),str(steps),
              str(log),str(int(forced)),str(endpoint)]
        if control is not None:
            args.append(control)
        raw=subprocess.check_output(args,text=True).split()
        values={k: int(v) if k in LIVE[:4]+LIVE[5:7] else float(v)
                for k,v in zip(LIVE,raw,strict=True)}
        if forced:
            del values["proposals"]
        assert abs(values["growth_work"]+values["switch_work"]-values["final_energy"])<1.e-4
        assert values["finite_difference_error"]<1.e-7
        assert values["peak_lost"]>=values["final_lost"]
        assert values["accepted"]==len(log.read_text().splitlines())
        assert (values["peak_lost"]>metadata["damage_allowed"])==(values["first_loss"]>=0)
        values["peak_loss_fraction"]=values["peak_lost"]/metadata["plaquettes"]
        values["event_sha256"]=hashlib.sha256(log.read_bytes()).hexdigest()
        states=np.fromfile(endpoint,dtype=np.float64).reshape(-1,8)
        assert len(states)==metadata["records"] and np.all(np.isfinite(states))
        diff=np.linalg.norm(states[:,:2]-states[:,6:])/np.linalg.norm(states[:,6:])
        assert abs(diff-values["relative_pulse_change"])<1.e-11
        return values,states

    for label,price in (("passive",0.),("one_bit",FEE),("half_bit",FEE/2),
                        ("redundant",-2*FEE),("matched",-matched_cost())):
        values,state=replay(label,price)
        out[label]=values
        if label in ("passive","one_bit"):
            for key,control in (("no_mean","project"),("bank_gap","1.174171")):
                arm,_=replay(label,price,control=control,forced=True)
                out[label+"_"+key]=arm
        if (trial==0 or check_all) and label in ("passive","one_bit"):
            comparison=[]
            previous=None
            for m in (1,2,4,8):
                arm,current=(values,state) if m==4 else replay(label,price,m,forced=True)
                entry={"step":1/(16*m),"max_work_residual":arm["max_work_residual"],
                       "relative_pulse_change":arm["relative_pulse_change"]}
                if previous is not None:
                    for name,region in (("pulse",slice(0,2)),("full",slice(0,6))):
                        entry[name+"_relative_difference"]=float(
                            np.linalg.norm((current-previous)[:,region])/np.linalg.norm(current[:,region]))
                comparison.append(entry)
                previous=current
            out[label+"_refinement"]=comparison
    assert len({out[x]["proposals"] for x in ("passive","one_bit","half_bit","matched","redundant")})==1
    return out


def summary(rows):
    def stats(values):
        return [float(op(values)) for op in (min,np.median,max)]
    result={}
    for arm in ("passive","one_bit","half_bit","redundant","matched","passive_no_mean","one_bit_no_mean",
                "passive_bank_gap","one_bit_bank_gap"):
        group=[r[arm] for r in rows]
        result[arm]={"failed_paths":sum(q["first_loss"]>=0 for q in group),
                     "paths_with_jumps":sum(q["accepted"]>0 for q in group),
                     "paths_with_growth_jumps":sum(q["during_growth"]>0 for q in group)}
        for k in ("peak_loss_fraction","relative_pulse_change","uniform_shear_power_fraction",
                  "max_work_residual","peak_shear_depth5","peak_kinetic_depth5","accepted",
                  "finite_difference_error"):
            result[arm][k]=stats([r[k] for r in group])
    result["one_bit_bound"]={k:stats([r["bound"][k] for r in rows]) for k in rows[0]["bound"]}
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",required=True,type=Path)
    parser.add_argument("--jobs",default=4,type=int)
    parser.add_argument("--fast",action="store_true")
    parser.add_argument("--check-all",action="store_true",help="refine every primary event stream")
    opt=parser.parse_args()
    tmpdir=tempfile.TemporaryDirectory()
    tmp=Path(tmpdir.name)
    compile_programs(tmp)
    with concurrent.futures.ThreadPoolExecutor(max_workers=opt.jobs) as pool:
        sizes=[16] if opt.fast else [16,32,64]
        trials=1 if opt.fast else 24
        runs=1 if opt.fast else 12
        first=growth(tmp,16,trials)
        later={i:pool.submit(growth,tmp,i,trials) for i in sizes[1:]}
        jobs=[pool.submit(dynamics,tmp,i,opt.check_all) for i in range(runs)]
        volumes={16:first,**{i:f.result() for i,f in later.items()}}
        coupled=[]
        for i,f in enumerate(jobs):
            r=f.result()
            assert r["geometry"]["edges"]==first[i]["edges"]
            coupled.append(r)
            print("Completed history",i,flush=True)
    medians={side:{k:float(np.median([r[k] for r in rows])) for k in rows[0] if k!="seed"}
             for side,rows in volumes.items()}
    data={"matched_extra_cost":matched_cost(),"smoke":opt.fast,"all_histories_refined":opt.check_all,"growth":volumes,
          "growth_medians":medians,"binomial_check_abs_error":compare_tail(),
          "coupled":coupled,"min_median_max":summary(coupled)}
    opt.output.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
    tmpdir.cleanup()


if __name__=="__main__":
    main()

