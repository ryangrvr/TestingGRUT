"""Plot the calibrated pulse and residues from the archived unit-flux calculation."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use('Agg')
from matplotlib import pyplot as plt
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    data = json.loads(Path(__file__).with_name('results.json').read_text())
    unit = next(row for row in data['linear_transfer'] if row['field']==row['k']==1.
                and row['angle_to_flux_radians']==np.pi/2)
    frequencies = np.sqrt(unit['common_law_prediction_omega_squared'])
    weights = np.asarray(unit['common_law_prediction_weights'])

    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'svg.hashsalt':'grut-record',
                         'axes.spines.top':False,'axes.spines.right':False})
    fig,(signals,residues) = plt.subplots(1,2,figsize=(8.7,3.8),width_ratios=(1.46,1.),layout='constrained')
    colours = ('#245283','#9a3f23')
    labels = ('Perpendicular electric','In-plane electric')
    t = np.linspace(0,16,450)
    mode = np.sin(t[:,None]*frequencies)/frequencies
    for label,colour,weight in zip(labels,colours,weights):
        signals.plot(t,mode@weight,lw=2.0,c=colour,label=label)
    ruler = unit['static_ruler_omega']
    signals.plot(t,np.sin(ruler*t)/ruler,c='#737980',ls='--',lw=1.35,label='Instantaneous control')
    signals.set(title='Retarded carrier response',xlabel=r'Time $\Omega t$',ylabel='Amplitude per impulse')
    fig.legend(*signals.get_legend_handles_labels(),frameon=False,loc='outside upper center',ncols=3,fontsize=9)
    signals.grid(axis='y',alpha=.22)

    x = np.arange(2)
    for index,(colour,weight) in enumerate(zip(colours,weights)):
        bars = residues.bar(x+(index-.5)*.28,weight,width=.25,color=colour)
        residues.bar_label(bars,labels=[f'{w:.1%}' for w in weight],padding=3,fontsize=8)
    residues.set_xticks(x,[f'{f:.6f}' for f in frequencies])
    residues.set(title='Strength at each shared pole',xlabel=r'Angular frequency $\omega/\Omega$',
                 ylabel='Normalized impulse weight',ylim=(0,.98))
    residues.grid(axis='y',alpha=.22)
    residues.set_axisbelow(True)
    fig.savefig(args.output,metadata={'Date':None})
    plt.close(fig)


if __name__ == '__main__':
    main()
