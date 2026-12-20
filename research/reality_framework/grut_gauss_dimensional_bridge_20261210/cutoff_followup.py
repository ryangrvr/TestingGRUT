"""Separate higher-regulator replay retaining the original adverse gate."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

from gauss_bridge import ROOT,grow
from compact_bridge import cycles_and_sources,cut_operator,lowest,MAGNETIC


def followup():
    archived=json.loads((ROOT/'compact_results.json').read_text())
    out=[]
    for d in (1,2,3,4):
        for trial in ((0,) if d==1 else (0,1,2)):
            G=grow(6,d,trial)
            B,C,shifts,e0,q,real,dist,pair,alpha=cycles_and_sources(G)
            arms=[]
            for cut in (20,24):
                D0,Dq,A=cut_operator(C,shifts,e0,cut)
                rows=[]
                for K in MAGNETIC:
                    zero=lowest(D0,A,K);charge=lowest(Dq,A,K)
                    rows.append({'K':K,'vacuum_energy':zero,'charged_energy':charge,
                                 'charge_difference':charge-zero})
                arms.append({'cutoff':cut,'dimension':len(D0),'rows':rows})
            maximum=max(abs(a['charge_difference']-b['charge_difference'])
                        for a,b in zip(arms[0]['rows'],arms[1]['rows'],strict=True))
            earlier=next((x for x in archived['cases']
                          if x['growth']['d']==d and x['growth']['trial']==trial),None)
            olddiff=None if earlier is None else max(abs(a['charge_difference']-b['charge_energy_difference'])
                    for a,b in zip(arms[1]['rows'],earlier['cutoffs'][-1]['rows'],strict=True))
            rec={'growth':G.info,'charges':pair,'continuous_charge_energy':real,
                 'integer_charge_energy':dist/2,'arms':arms,
                 'original_12_to_16_gate':None if earlier is None else earlier['cutoff_pass'],
                 'max_20_to_24_difference':maximum,'max_16_to_24_difference':olddiff,
                 'followup_pass':bool(maximum<=1e-6),
                 'K256_distance_from_continuous':abs(arms[-1]['rows'][-1]['charge_difference']-real)}
            if d==1:assert all(abs(row['charge_difference']-dist/2)<1e-12 for arm in arms for row in arm['rows'])
            print(d,trial,maximum,olddiff,rec['K256_distance_from_continuous'],flush=True,file=sys.stderr)
            out.append(rec)
    return {'protocol_sha256':hashlib.sha256((ROOT/'REGULATOR_FOLLOWUP.md').read_bytes()).hexdigest(),
            'original_cutoff_gate_retained':archived['gates']['cutoff_convergence'],
            'all_followup_pass':all(x['followup_pass'] for x in out),'cases':out}

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path)
    args=p.parse_args()
    text=json.dumps(followup(),indent=2,allow_nan=False)+'\n'
    if args.output:args.output.write_text(text)
    else:print(text,end='')
