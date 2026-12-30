"""Take the public Planck 2018 sky maps and keep a coarse copy (averages over 1024 points).   python fetch_sky.py smica|commander
Nothing is looked at here: no number of the sky is printed."""
import sys,urllib.request
import numpy as np
B='https://irsa.ipac.caltech.edu/data/Planck/release_3/all-sky-maps/maps/component-maps/cmb/COM_CMB_IQU-%s_2048_R3.00_full.fits'
name=sys.argv[1];width={'smica':10,'commander':8}[name];rows=12*2048**2;block=1024*48;out=[]
with urllib.request.urlopen(B%name,timeout=60) as r:
    r.read(8640)
    for _ in range(rows//block):
        b=r.read(block*width*4);assert len(b)==block*width*4
        a=np.frombuffer(b,'>f4').reshape(-1,1024,width)[:,:,[0,3,5]].astype(np.float64);assert np.all(a[:,:,[0,2]]>-1e29);out.append(a.mean(1))
a=np.concatenate(out);assert a.shape==(12*64**2,3);np.save(f'sky_{name}.npy',a.astype(np.float32));print(name,'kept',a.shape)
