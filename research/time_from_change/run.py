"""Generate raw records. Use score.py separately to apply the frozen tests."""
import csv
import json
from pathlib import Path
import platform
import numpy as np
import clock
import relay

HERE = Path(__file__).resolve().parent
SIZES = [12,16,24,32]


def table(name,rows):
    with (HERE/name).open('w', newline='') as f:
        out = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator=chr(10))
        out.writeheader()
        out.writerows(rows)


def main():
    data = dict(python=platform.python_version(),numpy=np.__version__,
                single=clock.single(),relational=clock.relational(),
                contacts=clock.transfers(),full_hamiltonian={})
    for kind in ['exchange','identity','reset','flip']:
        for delta in ([0.,-.01,.01] if kind=='exchange' else [0.]):
            data['full_hamiltonian'][kind+'_'+str(delta)] = relay.full_check(delta,kind)
    (HERE/'checks.json').write_text(json.dumps(data,indent=2,allow_nan=False)+chr(10))
    avail, rates = [],[]
    for L in SIZES:
        for width in [0.,.5,3.]:
            for seed in ([0] if not width else range(36001,36009)):
                avail.append(relay.availability(L,width,seed))
                if seed in [0,36001] and width<1:
                    for delta in [-.01,0.,.01]:
                        rates.extend(relay.rate_rows(L,width,seed,delta))
    table('availability.csv',avail)
    table('rates.csv',rates)
    print('Recorded',len(avail),'chains and',len(rates),'rate comparisons.')


if __name__=='__main__':
    main()
