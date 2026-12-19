"""Grow port-labelled patches without a preset chart or shared rank parameter."""

import argparse
from collections import Counter
from dataclasses import dataclass, field
from io import StringIO
from itertools import combinations
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from discrete_sphere_check import GAIN,KINDS


MAX_RECORDS = 384
WORK_LIMIT = 2048
TRIALS = 48


class ClockLaw:
    def __init__(self, path):
        self.path = path
        self.readout = {}

    def call(self, rank, alphabet):
        key=(rank,alphabet)
        if key not in self.readout:
            path=self.path/f"d{rank}_{alphabet}_transport.txt"
            if path.exists():
                raw=np.loadtxt(path)
            else:
                # No preset rank list in the growth law. An unseen chart uses
                # the same finite-direction kernel with its own array size.
                with tempfile.TemporaryDirectory() as local:
                    source=Path(local)/"calibrate.cpp"
                    program=Path(local)/"calibrate"
                    include=Path(__file__).resolve().with_name("discrete_seam.cpp")
                    source.write_text(
                        '#define main original_calibration_main\n#include '+json.dumps(str(include))
                        +'\n#undef main\nint main(){return run<'+str(rank)+'>('
                        +json.dumps(alphabet)+',128,32768,0);}\n')
                    subprocess.run(["g++","-O3","-std=c++17",str(source),"-o",str(program)],check=True)
                    output=subprocess.run([str(program)],text=True,capture_output=True,check=True)
                    raw=np.loadtxt(StringIO(output.stdout))
            self.readout[key]=float(np.mean(-np.expm1(-GAIN*raw[:,0])))
        return self.readout[key]


@dataclass
class Record:
    germ:int
    boundary:frozenset
    previous:dict=field(default_factory=dict)
    next:dict=field(default_factory=dict)


class Frontier:
    def __init__(self, seed_rank, attempts_per_port, alphabet, pricing, rng):
        self.attempts_per_port=attempts_per_port
        self.alphabet,self.pricing,self.rng=alphabet,pricing,rng
        self.axis_serial=seed_rank
        self.germs=[tuple(range(seed_rank))]
        self.roots=[0]
        self.records=[Record(0,frozenset(self.germs[0]))]
        self.interfaces=[]
        self.work=Counter()
        self.receipts=Counter()

    def all_parents(self,site,axis):
        terminal=self.records[site]
        if axis in terminal.next:
            return None
        parents=[(site,axis)]
        for neighbor in self.germs[terminal.germ]:
            if neighbor==axis or neighbor in terminal.boundary:
                continue
            behind=terminal.previous[neighbor]
            corner=self.records[behind].next.get(axis)
            if corner is None or neighbor in self.records[corner].next:
                return None
            parents.append((corner,neighbor))
        return parents

    def opportunities(self):
        extensions,changes=[],[]
        for site,item in enumerate(self.records):
            axes=self.germs[item.germ]
            for axis in axes:
                key=(site,axis,0)
                if self.work[key]<self.attempts_per_port:
                    chain=self.all_parents(site,axis)
                    if chain is not None:
                        extensions.append((key,chain))
            for mark in (1,-1):
                key=(site,mark,1)
                if len(axes)+mark>0 and self.work[key]<self.attempts_per_port:
                    changes.append((key,None))
        return extensions,changes

    def check(self):
        results=[]
        membership=[0]*len(self.germs)
        for item in self.records:
            membership[item.germ]+=1
        assert len(self.interfaces)==len(self.germs)-1
        for germ,(parent,child) in enumerate(self.interfaces, start=1):
            assert child==self.roots[germ] and parent<child
            assert self.records[parent].germ<germ and self.records[child].germ==germ
            parent_axes=frozenset(self.germs[self.records[parent].germ])
            assert len(parent_axes.symmetric_difference(self.germs[germ]))==1
        for germ,(root,axes) in enumerate(zip(self.roots,self.germs)):
            rank=len(axes)
            points={root:(0,)*rank}
            queue=[root]
            for v in queue:
                for i,a in enumerate(axes):
                    updated=self.records[v].next.get(a)
                    if updated is None:
                        continue
                    coordinate=list(points[v])
                    coordinate[i]+=1
                    coordinate=tuple(coordinate)
                    if updated not in points:
                        points[updated]=coordinate
                        queue.append(updated)
                    else:
                        assert points[updated]==coordinate
            reversals={x:v for v,x in points.items()}
            assert len(points)==len(reversals)==membership[germ]
            cubes=0
            full_stars=0
            for v,position in points.items():
                item=self.records[v]
                assert item.germ==germ
                for i,a in enumerate(axes):
                    offset=list(position)
                    offset[i]+=1
                    assert item.next.get(a)==reversals.get(tuple(offset))
                    offset[i]-=2
                    assert item.previous.get(a)==reversals.get(tuple(offset))
                    assert (a in item.boundary)==(position[i]==0)
                full_stars+=len(item.next)==len(item.previous)==rank
                if rank==3 and tuple(x+1 for x in position) in reversals:
                    cubes+=1
            results.append({"rank":rank,"records":len(points),"full_chart_stars":int(full_stars),
                            "cubes_if_rank_three":cubes})
        return results

    def evolve(self):
        extensions,changes=self.opportunities()
        used=0
        while used<WORK_LIMIT and len(self.records)<MAX_RECORDS and (extensions or changes):
            eligible=changes if changes and (not extensions or self.rng.random()<.22) else extensions
            choice=int(self.rng.integers(len(eligible)))
            key,parents=eligible[choice]
            site,port,mutation=key
            node=self.records[site]
            previous_axes=self.germs[node.germ]
            rank=len(previous_axes)+port if mutation else len(previous_axes)
            p=self.pricing.call(rank,self.alphabet)
            self.work[key]+=1
            used+=1
            if self.rng.random()>=p:
                if self.work[key]==self.attempts_per_port:
                    eligible[choice]=eligible[-1]
                    eligible.pop()
                continue
            if mutation:
                if port==1:
                    axes=previous_axes+(self.axis_serial,)
                    self.axis_serial+=1
                else:
                    remove=int(self.rng.integers(len(previous_axes)))
                    axes=previous_axes[:remove]+previous_axes[remove+1:]
                self.records.append(Record(len(self.germs),frozenset(axes)))
                self.roots.append(len(self.records)-1)
                self.interfaces.append((site,self.roots[-1]))
                self.germs.append(axes)
                self.receipts["nucleations" if port==1 else "retirements"]+=1
                self.work[key]=self.attempts_per_port
            else:
                fresh=len(self.records)
                child=Record(node.germ,node.boundary-{port})
                for parent,tag in parents:
                    assert tag not in self.records[parent].next and tag not in child.previous
                    self.records[parent].next[tag]=fresh
                    child.previous[tag]=parent
                self.records.append(child)
                self.receipts["chart_extensions"]+=1
            extensions,changes=self.opportunities()
        germ_data=self.check()
        three=[a for a in germ_data if a["rank"]==3]
        shape=max(three,key=lambda a:a["records"]) if three else None
        outside=[a["records"] for a in germ_data if a["rank"]!=3]
        three_total=sum(a["records"] for a in three)
        return {"records":len(self.records),"germs":len(self.germs),"local_clock_attempts":used,
                "nucleations":self.receipts["nucleations"],"retirements":self.receipts["retirements"],
                "largest_rank_three_germ":shape["records"] if shape else 0,
                "rank_three_cube_count":sum(a["cubes_if_rank_three"] for a in three),
                "largest_rank_three_germ_full_stars":shape["full_chart_stars"] if shape else 0,
                "rank_three_record_fraction":three_total/len(self.records),
                "largest_other_rank_germ":max(outside,default=0),
                "maximum_rank_visited":max(a["rank"] for a in germ_data)}


def run(directory):
    pricing=ClockLaw(directory)
    results=[]
    for k,kind in enumerate(KINDS):
        for seed in (1,4):
            for allowed in (1,8):
                rng=np.random.default_rng(40790+300*k+27*seed+allowed)
                paths=[Frontier(seed,allowed,kind,pricing,rng).evolve() for _ in range(TRIALS)]
                summary={key:float(np.median([a[key] for a in paths])) for key in paths[0]}
                results.append({"alphabet":kind,"seed_rank":seed,"independent_attempts_per_port":allowed,
                                "replays":TRIALS,"median":summary,
                                "grew_a_rank_three_germ":sum(a["largest_rank_three_germ"]>0 for a in paths),
                                "formed_a_cubic_cell":sum(a["rank_three_cube_count"]>0 for a in paths),
                                "rank_three_bulk_at_least_64_records_with_full_stars":sum(
                                    a["largest_rank_three_germ"]>=64 and a["largest_rank_three_germ_full_stars"]>0 for a in paths),
                                "largest_rank_three_germ_over_replays":max(a["largest_rank_three_germ"] for a in paths),
                                "hit_record_budget":sum(a["records"]==MAX_RECORDS for a in paths),
                                "largest_other_rank_germ_over_replays":max(a["largest_other_rank_germ"] for a in paths),
                                "largest_rank_visited":max(a["maximum_rank_visited"] for a in paths),
                                "largest_total_records":max(a["records"] for a in paths)})
    return {"record_budget":MAX_RECORDS,"local_attempt_budget":WORK_LIMIT,
            "clock_gain":GAIN,"paired_ticks_per_local_attempt":10**9,
            "calibrated_seam_rates":[{"rank":k[0],"alphabet":k[1],"fast_pass_estimate":v}
                                     for k,v in sorted(pricing.readout.items())],
            "variable_rank_port_growth":results}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--samples",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    a.output.write_text(json.dumps(run(a.samples),indent=2)+"\n")


if __name__=="__main__":
    main()
