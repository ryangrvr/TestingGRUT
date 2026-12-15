"""Compare the grown one-form turn with the smooth flux curvature at more scales."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np

PARENT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(PARENT))
from graph_transport import B_FAR, DIP, WIDTH, run


def smooth_turn(h):
    transverse = -h/np.sqrt(2)
    envelope = np.exp(-transverse**2/(2*WIDTH**2))
    field = B_FAR*(1-DIP*envelope)
    slope = B_FAR*DIP*envelope*transverse/WIDTH**2
    return float(h*field*slope/(1+field**2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    archived = json.loads((PARENT/'graph_transport_results.json').read_text())
    extra = run((8192,16384,65536,131072))
    results = sorted(archived['snapshot_flux_transport']+extra['snapshot_flux_transport'],key=lambda a:a['n'])
    for row in results:
        h = row['h']
        exact = smooth_turn(h)
        row.update(smooth_flux_turn=exact,carrier_turn_per_area=row['carrier_turn_radians']/h**2,
                   continuum_relative_error=abs(row['carrier_turn_radians']/exact-1))
    assert results[-1]['continuum_relative_error'] < .05
    args.output.write_text(json.dumps({'mesh_refinement':results},indent=2)+'\n')


if __name__=='__main__':
    main()
