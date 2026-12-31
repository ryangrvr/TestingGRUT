"""Checks every link of the theory by its numbers, and then checks the checks.   python whole.py      (about a minute)
Each entry: program, pattern with one number (or word) in brackets, condition, what it says. A link holds only if all its numbers are right.
Afterwards every one of these numbers is replaced by a wrong one, and each time the link must break."""
import subprocess,sys,re,json,time,os
from concurrent.futures import ThreadPoolExecutor
n=r'([+-]?\d+\.?\d*(?:e[+-]?\d+)?)';sm=lambda e:(lambda v:abs(v)<e);eq=lambda x,e=0:(lambda v:abs(v-x)<=e);isw=lambda w:(lambda v:v==w)
F='follows'
L=[('To see itself, a thing doubles, always with a minus','assumed',[('unfold',r' 2 \| -\s+\| (\w+)',isw('never')),('unfold',r' 2 \| \+\s+\| (\w+)',isw('yes'))]),
('Something with something never gives nothing: for three looks',F,[('unfold',r' 8 \| ---\s+\| (\w+)',isw('never')),('unfold',r'16 \| ----\s+\| (\w+)',isw('yes'))]),
('Third look: color with eight carriers, charges in thirds',F,[('charges',r'colour: '+n+r'',eq(8)),('charges',r'unchanged:.*?before, single '+n,eq(-1)),('charges',r'unchanged:.*?before, triple (-?\d/\d)',isw('-1/3')),('charges',r'unchanged:.*?after, triple (-?\d/\d)',isw('2/3')),('charges',r'three for each triple: '+n,sm(1e-9))]),
('Fourth look: twelve carriers, and the charges of a family of sixteen',F,[('second',r'wholly in one half: '+n+r' carriers',eq(12)),('second',r'the forces: color '+n+r'',eq(8)),('second',r"\('triple', 0\.667, 0\.667\): "+n,eq(3)),('second',r"\('triple', 0\.167, -0\.333\): "+n,eq(3)),('second',r"\('single', 0\.0, 0\.0\): "+n,eq(1))]),
('It is consistent as a quantum theory: three sums are zero',F,[('second',r'consistency: sum y '+n,sm(1e-6)),('second',r'sum y\^3 '+n,sm(1e-6)),('second',r'sum y\^3 \S+ weak '+n,sm(1e-6))]),
('The Higgs relation leaves nine carriers without mass, light among them',F,[('second',r'without mass: '+n+r'',eq(9))]),
('Fifth look: three directions to turn, three to move, spin one half',F+', if the copies are spin',[('spin',r'turns: '+n+r', changes',eq(3)),('spin',r'changes of speed: '+n+r'',eq(3)),('spin',r's\(s\+1\) = \[(?:np\.float64\()?'+n,eq(.75,1e-9)),('spin',r'stays the same leaves '+n+r' carriers',eq(12))]),
('Sixth look: places, three directions and time, a closed space that grows',F+', if it means places',[('places',r'it has '+n+r' numbers',eq(4)),('places',r'with the tenth change\s+in addition: '+n+r' left',eq(10)),('places',r'40 places: true numbers True; directions: plus '+n+r'',eq(2)),('places',r'40 places: true numbers True; directions: plus 2, minus '+n+r'',eq(4)),('places',r'for every observer the same \(four places against each other\): '+n,sm(1e-9)),('places',r'foretold \['+n,eq(2.696641,1e-5))]),
('One kind of thing at a place, and no mirror matter',F,[('mirror',r'of one kind only at the place: (\w+)',isw('True')),('mirror',r'tie everything there: rank '+n+r'',eq(64)),('mirror',r'unchanged state is counted: '+n+r'',eq(12))]),
('1 = 1 x 1 x 1 x ...: three directions, near and far, matter exactly once',F,[('endless',r'our fact:.*?with the power '+n,eq(3,.01)),('endless',r'for 40 pairs: '+n,eq(.125,1e-5)),('endless',r'for 40 pairs: \S+ to '+n,eq(.125,1e-5)),('endless',r'kind 1: how often each product is there, by steps: \['+n,eq(1,1e-9)),('endless',r'kind 1: .*?, '+n+r'\] all',eq(1,1e-9)),('endless',r'and time\): \{1: \(1, 2\), 2: \('+n+r', 4\)',eq(4))]),
('Each step has its way back, and that works only with two and two',F,[('records',r'disturb each other: '+n+r'',eq(0)),('records',r'= 1 on '+n+r' of 140',eq(140)),('records',r'\{2: '+n+r', 3: 0',eq(1)),('records',r'\{2: 1, 3: '+n+r', 4',eq(0))]),
('Found exactly once on every cut: the law of motion, and E^2 = p^2 + m^2',F,[('motion_law',r'turning x change in space, any cut\s+off by \S+ \S+ '+n,sm(1e-10)),('motion_law',r'the same facts combined, any cut\s+off by \S+ \S+ '+n,lambda v:v>1e-3),('motion_law',r'3: \[-'+n,eq(10**.5,1e-3)),('motion_law',r'= '+n+r' = all there can be',eq(2016))]),
('The same whatever the carriers do: one law for light, one for the weak and strong force',F+', in the simplest form',[('carriers',r'like light\s+pieces to build from\s+8; charges kept:\s+'+n+r' laws',eq(1)),('carriers',r'like the weak force\s+pieces to build from\s+192; charges kept:\s+'+n+r' laws',eq(1)),('carriers',r'turn it into, for any state: '+n,sm(1e-9))]),
('One moment tells sizes and clocks, if weight is the same everywhere',F,[('records_snapshot',r'star: .*?size put in: '+n,eq(1,.01)),('records_snapshot',r'star: .*?size put in: \S+ to '+n,eq(1,.01)),('records_snapshot',r'star: .*?common factor: '+n,eq(1,.01)),('records_snapshot',r'star: .*?common factor: \S+ to '+n,eq(1,.01)),('records_snapshot',r'other: .*?common factor: \S+ to '+n,eq(1,.01)),('records_snapshot',r'no chain is found: '+n+r' of 20',eq(20))]),
('Relations go with the edge, and matter adds what it weighs',F,[('bending_table',r'power between neighbours: \[.*? '+n+r'\]',eq(2,.06)),('bending_table',r'never above zero, largest '+n,lambda v:v<1e-6)]+[('bending_table 1 1 95',r'ratios \['+r'\S+ '*k+n,eq(1,.02)) for k in range(4)]+[('bending_table 4 2 52',r'ratios \['+r'\S+ '*k+n,eq(1,.03 if k==0 else .02)) for k in range(4)]),
('0 = 1 - 1 between matter and room: one kind of space around a star, light and Mercury',F+', with the balance',[('bending_star',r'light '+n,eq(1.7512,.001)),('bending_star',r'Mercury '+n,eq(42.98,.01)),('bending_star',r'kind 4: ways to act on six different things: \('+n+r'',eq(1)),('bending_star',r'kind 6: ways to act on six different things: \('+n+r'',eq(0))]),
('Room is measured by its edges, and that chooses one gravity',F+', with the balance',[('room',r'only this power leaves nothing: \[(\S+)\]',isw('3/2')),('room',r'it does not cost \(independent\): the balance is off by '+n,eq(0)),('room',r'steps measured by the edge, sqrt\(F\) a: (\w+)',isw('True'))]),
('How much matter there is, is fixed only after things have become heavy',F,[('whirls',r'matter \(thirds of quarks\) '+n+r'',eq(1)),('whirls',r'the difference of both '+n+r'',eq(0)),('whirls',r'halves without force '+n+r'',eq(0)),('whirls',r'down to '+n+' GeV',eq(131.7,.1))]),
('Twelve things that have been measured','put in: 17 numbers',[('reality',r'\n\s*%d\. .*?off by '%k+n+r' %',(lambda a:(lambda v:abs(v)<a))(a)) for k,a in((1,.1),(2,1),(3,.2),(4,1),(5,1),(6,1),(7,10),(8,10),(9,5),(10,1),(11,1),(12,1))]),
('The history as one calculation: a change at the start is noticed at the end','check',[('chain',r'C\. changed at the start: '+w+r'.*?notices: \[\'(\w+ \w+)',isw(x)) for w,x in(('no dark matter','size of'),('neutrinos','share of'),('heaviest quark 175','the hill'))]),
('OPEN: the beginning, with everything as it is measured','the hill of the Higgs relation must hold',[('chain',r'A\. .*?\n\s+(\w+)\s+the hill holds',isw('ok'))]),
('OPEN: the beginning, if the quark is light enough: slant with galaxies','within 3 sigma',[('chain',r'B\. .*?(\w+)\s+slant, with galaxies',isw('ok'))])]
def value(o,pat):
    m=re.search(pat,o,re.S)
    if not m:return None,None
    try:return float(m.group(1)),m.span(1)
    except ValueError:return m.group(1),m.span(1)
def holds(out,checks):
    for p,pat,ok in checks:
        v,_=value(out[p],pat)
        if v is None or not ok(v):return False
    return True
def run(p):r=subprocess.run([sys.executable,p.split()[0]+'.py']+p.split()[1:],capture_output=True,text=True,env=dict(os.environ,OMP_NUM_THREADS='1'));return p,r.stdout.replace('np.float64(','').replace(')])',']') if r.returncode in(0,) else ''
if __name__=='__main__':
    t0=time.time();ps=list(dict.fromkeys(p for _,_,c in L for p,_,_ in c));slow=['bending_table 4 2 52','spin','bending_table 1 1 95','chain','bending_table','join'];ps.sort(key=lambda p:slow.index(p) if p in slow else 99)
    with ThreadPoolExecutor(4) as ex:out=dict(ex.map(run,ps))
    res=[];good=0;need=[l for l in L if not l[0].startswith('OPEN')]
    for k,(w,src,c) in enumerate(L,1):
        ok=holds(out,c);good+=ok and not w.startswith('OPEN');res.append(dict(link=w,origin=src,holds=ok,numbers=[value(out[p],q)[0] for p,q,_ in c]));print('%2d. %-7s %s   (%s; %d numbers)'%(k,'holds' if ok else 'FAILS',w,src,len(c)))
    # the checks themselves ---------------------------------------------------------------------------------------------------------------------------------------------------
    caught=tot=0
    for w,_,c in need:
        for p,pat,ok in c:
            v,sp=value(out[p],pat)
            if v is None:continue
            wrong=('False','no','9/7') if isinstance(v,str) else (v*1.5+.7,-v-1,99.,-9.9);o=out[p]
            for x in wrong:
                if isinstance(v,float) and ok(x):continue
                tot+=1;caught+=not holds({**out,p:o[:sp[0]]+(x if isinstance(x,str) else repr(float(x)))+o[sp[1]:]},c)
    R=[('second',r'sum y\^3 -?\S+ weak \S+','sum y^3 9e-01, weak 9e-01',5),('second','without mass: 9','without mass: 99',6),('records_snapshot',r'common factor: \S+ to \S+','common factor: 0.1000 to 9.0000',14),('bending_table',r'largest \S+','largest 9.50000',15)]
    five=[not holds({**out,p:re.sub(a,b,out[p])},L[k-1][2]) for p,a,b,k in R];sys.path.insert(0,'.');import io,contextlib
    with contextlib.redirect_stdout(io.StringIO()):from chain import chain
    o=chain(mt=171.4,mnu=2.7e11);five.append(any(not c['ok'] for c in o['checks'] if c['name'].startswith('kinds')));zero=holds({**out,'second':re.sub(r'(consistency: )sum y \S+ sum y\^3 \S+ weak \S+',r'\1sum y 0e+00, sum y^3 0e+00, weak 0e+00',out['second'])},L[4][2])
    print('\n%d of %d links hold, %d numbers checked. Open: %s'%(good,len(need),sum(len(c) for _,_,c in need),'; '.join(('holds: ' if r['holds'] else 'FAILS: ')+r['link'][6:] for r in res if r['link'].startswith('OPEN'))));print('The checks themselves: %d of %d wrong numbers were caught. The five false results of the reviewer: %d caught. Sums that are exactly zero are accepted: %s. %.0f s'%(caught,tot,sum(five),zero,time.time()-t0))
    print('Not in the chain, because GRUT does not have it: why there are three families, what dark matter is, why matter was left over, a beginning that fits, and the numbers.');json.dump(dict(links=res,caught=[caught,tot],reviewer=five),open('whole.json','w'),indent=1,default=str);sys.exit(not(good==len(need) and caught==tot and all(five) and zero))
