"""Shared settings. Everything here was fixed on the used charts 162 and 169."""
import json,subprocess,sys
from pathlib import Path
import numpy as np
from foresee import rule,part,simulate
here=Path(__file__).resolve().parent
FRESH=(170,172,173,175);FULL=(170,172);FIRST=(170,172,173,175,176,177,178,179,180,181,182,183,186,188);SIZES=(8192,4096,2048);TIMES=(60,120,240,480,900);END=900;LONG=2700
KAPPA=3e-6
# matched chamber, chamber computed for size, teeth, share of the site's unspent balance in the hand
ARMS=dict(original=(False,8192,0.,1),matched=(True,8192,0.,1),teeth=(True,8192,KAPPA,1),reversed=(True,8192,-KAPPA,1),
          light=(True,8192,KAPPA,0),mismatched=(True,4096,0.,1))
def core(w,i):return w/f'core{i}'/'core'
def info(w,i):return json.loads((w/f'core{i}'/'chart.json').read_text())
def rules(w,s):return {l:rule(w/'tables',s,l) for l in(3,5)}
def parts(w,at,matched):
    r=rules(w,at);return {l:part(r[l],matched) for l in(3,5)}
def reserve(w,i):
    """Unspent formation balance of each core pilot's port: 1/4 per raw bond end less 5/64 per port."""
    f=core(w,i);n,raw=map(int,(f/'size').read_text().split()[:2]);b=info(w,i)['raw']
    e=np.fromfile(f/'edges',np.int32).reshape(-1,3);deg=np.bincount(e[:b,:2].ravel(),minlength=n)
    spare=3-np.bincount(e[:b,0],minlength=n);own=e[raw:,0];return (.25*deg-5/64*spare)[own]/spare[own]
def hand(w,i,share):return 1/64+share*reserve(w,i)
def dump(p,x):p.write_text(json.dumps(x,indent=1,default=lambda a:a.tolist() if hasattr(a,'tolist') else str(a))+'\n')
