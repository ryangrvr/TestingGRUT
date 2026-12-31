"""The whole chain, from the first line to the sky: runs every link and checks it.   python whole.py   (about half a minute)"""
import subprocess,sys,re,json,time,os
from concurrent.futures import ThreadPoolExecutor
F,A,P='follows','assumed','put in'
# (what, where it comes from, program, what must be in its output)
L=[('Nothing is one minus one, one is one times one: to see itself, a thing doubles, always with a minus',A,'unfold',[r'2 \| -\s+\| never',r'2 \| \+\s+\| yes']),
('Something with something never gives nothing: that lasts for three looks',F,'unfold',[r'8 \| ---\s+\| never',r'16 \| ----\s+\| yes']),
('Third look: color with eight carriers, charges in thirds',F,'charges',[r'colour: 8',r'triple 2/3']),
('Fourth look: twelve carriers, left and right, all charges of a family of sixteen',F,'second',[r'wholly in one half: 12 carriers',r"\('triple', 0\.667, 0\.667\): 3"]),
('It is consistent as a quantum theory',F,'second',[r'sum y -?\d+e-1\d, sum y\^3 -?\d+e-0?\d+, weak -?\d+e-0?\d']),
('The relation of inside and outside: the Higgs relation. With it things become heavy and light does not',F,'second',[r'without mass: 9']),
('Fifth look: three directions to turn, three to move, spin one half',F+', if the copies are spin','spin',[r'turns: 3, changes of speed: 3',r'0\.75']),
('Sixth look: places with three directions and time, and a closed space that grows',F+', if it means places','places',[r'4 numbers',r'closed, with one size']),
('One thing at one place at a time, and no mirror matter',F,'mirror',[r'of one kind only at the place: True']),
('1 = 1 x 1 x 1 x ...: near and far, and three directions, from one fact times itself',F,'endless',[r'power 2\.99\d',r"kind 1: .*\[1\.0, 1\.0, 1\.0, 1\.0, 1\.0\]"]),
('Each step has its way back: x^2+y^2+z^2+w^2 = 1, only with two and two',F,'records',[r'disturb each other: 0',r'\{2: 1, 3: 0, 4: 0, 5: 0\}']),
('Found exactly once on every cut: the law of motion, and E^2 = p^2 + m^2',F,'motion_law',[r'turning x change in space, any cut\s+off by .* -> exactly once',r'\+- sqrt\(1\+p\^2\)']),
('The same whatever the carriers do: the law of light and of the weak and strong force',F+', in the simplest form','carriers',[r'like light\s+pieces to build from\s+8; charges kept:\s+1 laws',r'like the weak force\s+pieces to build from\s+192; charges kept:\s+1 laws']),
('One moment tells sizes and clocks, if matter has weight',F,'records_snapshot',[r'star: only one rule.*0\.9999 to 1\.0000']),
('0 = 1 - 1 between matter and room: relations go with the edge, matter adds what it weighs',F+' (balance demanded)','bending_table',[r'2\.0\d+\]',r'true maximum']),
('So space bends: light 1.751", Mercury 42.98", and gravity attracts',F,'bending_star',[r'light 1\.751\d", Mercury 42\.98',r'two free numbers']),
('The beginning: the Higgs relation drives a burst that ends by itself; slant and heat follow',A+' (that it was strong)','burst',[r'0\.964\d\s+0\.003\d',r'2\.01 \]']),
('Its hill holds up to there within 2 sigma of what is measured',P+' (masses); tight','burst_hill',[r'together 1\.\d sigma']),
('Whirls: how much matter there is, is fixed only after things have become heavy',F,'whirls',[r'one \[1, 1, 1, 1, 1\]', r'the difference of both 0', r'down to 131\.7 GeV']),
('Twelve things that have been measured, with 17 numbers put in',P+' (17 numbers)','reality',[r'fit: 12 of 12'])]
def run(p):
    t=time.time();r=subprocess.run([sys.executable,p+'.py'],capture_output=True,text=True,env=dict(os.environ,OMP_NUM_THREADS='1'));return p,r.stdout,r.returncode,time.time()-t
if __name__=='__main__':
    t0=time.time();ps=list(dict.fromkeys(p for _,_,p,_ in L));slow=['spin','bending_table','join','motion_law','whirls'];ps.sort(key=lambda p:p not in slow);out={}
    with ThreadPoolExecutor(3) as ex:
        for p,o,rc,dt in ex.map(run,ps):out[p]=(o,rc,dt)
    n=0;res=[]
    for k,(w,src,p,pat) in enumerate(L,1):
        o,rc,_=out[p];ok=rc==0 and all(re.search(q,o) for q in pat);n+=ok;res.append(dict(link=w,origin=src,program=p,holds=bool(ok)));print('%2d. %-7s %s\n             %s, %s.py'%(k,'holds' if ok else 'BROKEN',w,src,p))
    bad=sum(all(re.search(q,out[p2][0]) for q in pat) for _,_,p,pat in L for p2 in ps if p2!=p);print('\n(check of the checks: the tests of a link, put to the output of another program, pass in %d of %d cases; 0 is right)'%(bad,len(L)*(len(ps)-1)))
    print('\n%d of %d links hold, %.0f s'%(n,len(L),time.time()-t0));print('Not in the chain, because GRUT does not have it: why there are three families, what dark matter is, why matter was left over, why the Higgs relation was strong at first, and 34 numbers.');json.dump(res,open('whole.json','w'),indent=1);sys.exit(n!=len(L))
