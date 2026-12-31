"""(The beginning of BURST.md and ROOM.md, refuted.) The history as ONE calculation: what is measured goes in at the start, and each result is handed on to the next step.
python chain_higgs.py [name=value ...]      for instance  python chain_higgs.py mt=171   or  python chain_higgs.py dark=0"""
import sys,json,io,contextlib
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
with contextlib.redirect_stdout(io.StringIO()):from burst_hill import run
from room import world,Mp
IN=dict(mt=172.52,als=.1180,mh=125.20,mnu=.05,h=.6826,omb=.02243,dark=.1192)       # quark, strong force, Higgs, heaviest neutrino (eV), growth today, ordinary matter, dark matter: all put in
SH=.57                                                             # third loop, from Buttazzo et al.: moves the limit for the quark up by this much
def chain(**kw):
    q=dict(IN,**kw);o=dict(inputs=q,checks=[]);ck=lambda n,v,ok,w:o['checks'].append(dict(name=n,value=v,ok=bool(ok),want=w))
    mu,s=run(q['mt']-SH,q['als'],q['mh']);lam=s[4]                    # 1. how strong is the hill of the Higgs relation, far up?
    def top(l):return .42*Mp/np.sqrt(world('independent',l)['xi'])     # up to where it has to hold
    i=0;l=None
    for lg in np.linspace(-1.5,-6,46):                              # strength and height have to fit each other
        L=10**lg;m=top(L)
        if np.interp(np.log(m),np.log(mu),lam)>=L and lam[mu<=m].min()>0:l=L;break
    ck('the hill holds up to the beginning',float(lam[mu<=1e15].min()),l is not None,'> 0')
    if l is None:o['stopped']='no plateau: with these numbers there is no burst, and nothing after it follows';return o
    b=world('independent',l);o['burst']=b;ck('slant, sky alone (0.9682 +- 0.0032)',b['ns'],abs(b['ns']-.9682)/.0032<3,'within 3 sigma');ck('slant, with galaxies (0.9728 +- 0.0029)',b['ns'],abs(b['ns']-.9728)/.0029<3,'within 3 sigma');ck('long ripples',b['r'],b['r']<.034,'< 0.034')
    y=q['mnu']/174e9;share=y*y;f=share;N=3.044+2.86*16*f/(1+f);ck('share of the heat for the halves without force',share,share<.036,'< 0.036');ck('kinds of neutrinos (2.99 +- 0.07)',N,abs(N-2.99)/.07<2,'within 2 sigma')      # 2. who gets the heat
    h,wb,wc=q['h'],q['omb'],q['dark'];wg=2.473e-5;wr=wg*(1+.2271*N);wm=wb+wc+.06/93.14;wl=h*h-wm-wr;E=lambda a:np.sqrt(wr/a**4+wm/a**3+wl)*100/299792.458                                       # 3. the later history, with N from above
    zs=1048*(1+.00124*wb**-.738)*(1+.0783*wb**-.238/(1+39.5*wb**.763)*wm**(.56/(1+21.1*wb**1.81)));a_=1/(1+zs);rs=quad(lambda a:1/(a*a*E(a))/np.sqrt(3*(1+3*wb/4/wg*a)),1e-9,a_,limit=300)[0];D=quad(lambda a:1/(a*a*E(a)),a_,1)[0];age=quad(lambda a:1/(a*E(a)),1e-9,1)[0]*3.2616e-3
    ck('size of the spots in the oldest light, in hundredths of a radian (1.0411)',100*rs/D,abs(100*rs/D-1.0411)<.01,'within 0.01');ck('age, thousand million years (13.80)',age,abs(age-13.8)<.15,'within 0.15');zeq=wm/wr-1;ck('matter outweighs light before atoms form',zeq,zeq>zs,'> %.0f'%zs);return o
def show(o):
    for c in o['checks']:print('   %-6s %-78s %.6g   (%s)'%('ok' if c['ok'] else 'FAILS',c['name'],c['value'],c['want']))
    if 'stopped' in o:print('   STOPS:',o['stopped'])
if __name__=='__main__':
    kw={k:float(v) for k,v in(a.split('=') for a in sys.argv[1:])}
    if kw:o=chain(**kw);show(o);json.dump(o,open('/dev/stdout','w')) if 0 else None;sys.exit(any(not c['ok'] for c in o['checks']))
    print('A. everything as it is measured:');A=chain();show(A);lo=lambda m:'stopped' not in chain(mt=m);m=brentq(lambda m:1. if lo(m) else -1.,170,173,xtol=.02);print('B. the heaviest quark has to weigh less than %.2f: %.1f sigma below what is measured (172.52 +- 0.33, and 0.5 for what "mass" means, 0.35 for the strong force). With %.2f:'%(m,(172.52-m)/np.sqrt(.33**2+.5**2+.35**2+.2**2),m-.1));B=chain(mt=m-.1);show(B);print('   steps %.1f, xi %.2e, heat %.1e GeV'%(B['burst']['N'],B['burst']['xi'],B['burst']['T']))
    T={}
    for nm,kw,must in(('no dark matter',dict(dark=0.),'size of the spots'),('neutrinos a million million times heavier',dict(mnu=5e10),'share of the heat'),('heaviest quark 175',dict(mt=175.),'the hill'),('twice as much ordinary matter',dict(omb=.045),'size of the spots')):
        o=chain(**{**dict(mt=m-.1),**kw});bad=[c['name'] for c in o['checks'] if not c['ok']];new=[x for x in bad if x not in [c['name'] for c in B['checks'] if not c['ok']]];T[nm]=any(x.startswith(must) for x in new);print('C. changed at the start: %s -> the end notices: %s'%(nm,new[:3]))
    json.dump(dict(measured=A,limit=m,light_quark=B,notices=T),open('chain_higgs.json','w'),indent=1,default=float)
