"""Does the color with light taking part hang on where a wave is started? bath.py of the builder, unchanged: put its folder in ZERO_AND_ONE.  python start.py "takes part" 0 40 2.992e-14"""
import sys,os,warnings;sys.path.insert(0,os.environ['ZERO_AND_ONE']);warnings.filterwarnings('ignore');import numpy as np,bath as b
kind,keeps,ki=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]);Hi=float(sys.argv[4])
(l0,z,H,TH),_=b.sky(kind,1.,3.8,keeps,Hi=Hi,ki=ki);l=[b.sky(kind,1.,3.8,keeps,.05*np.exp(d),Hi,ki)[0][0] for d in(-1.,1.)]
print(kind,'keeps' if keeps else 'smooth','| start at k/aH',ki,'heat/H %.1f'%TH,'so k/heat at the start %.1f'%(ki/TH),'| strength %.3e'%np.exp(l0),'color %.4f'%(1+(l[1]-l[0])/2),flush=True)
