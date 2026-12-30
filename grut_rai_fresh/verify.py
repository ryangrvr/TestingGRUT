"""Checks every result in RESULTS.md that has a program. One command, a few minutes, nothing is written into the folder.
python verify.py            all
python verify.py G3 C1      only these
Exact results are calculated again from nothing. Tests are scored again from their raw data and compared with the stored score.
This does not repeat the simulations. How to repeat them is in the first lines of each program."""
import sys,os,re,json,shutil,subprocess,tempfile,time
from concurrent.futures import ThreadPoolExecutor
HERE=os.path.dirname(os.path.abspath(__file__));W=tempfile.mkdtemp();C=W+'/code';shutil.copytree(HERE+'/code',C)
def run(*a):
    p=subprocess.run([sys.executable,*a],cwd=C,capture_output=True,text=True,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',TMPDIR=W));return p.returncode,p.stdout+('' if p.returncode==0 else p.stderr[-400:])
def same(a,b):
    if isinstance(a,dict) and isinstance(b,dict):return set(a)==set(b) and all(same(a[k],b[k]) for k in a)
    if isinstance(a,list) and isinstance(b,list):return len(a)==len(b) and all(map(same,a,b))
    if isinstance(a,(int,float)) and isinstance(b,(int,float)):return a==b or (a!=a and b!=b) or abs(a-b)<=1e-6*max(abs(a),abs(b),1e-9)
    return a==b
def score(prog,mode,js):
    def f():
        old=json.load(open(f'{HERE}/code/{js}'));c,o=run(prog,mode)
        if c:return False,o[-200:]
        return same(old,json.load(open(f'{C}/{js}'))),'scored again from raw data'
    return f
def exact(prog,args,want,what):# want: a pattern that has to be found, and what its numbers have to fulfil
    def f():
        c,o=run(prog,*args)
        if c:return False,o[-200:]
        m=re.findall(want,o);return bool(m) and what(m),'calculated again from nothing'
    return f
num=lambda x:float(x)
T=[('G1','areas are the only weights that let an empty world rest',exact('steps.py',['one'],r'they differ by at most (\S+)',lambda m:num(m[0])<1e-12)),
('G2','two cuts of seven places agree if shapes agree',exact('seven_places.py',[],r'agree on shape \| entry 06, 26: (\S+) and (\S+)',lambda m:len(m)==2 and all(abs(num(a)-num(b))<1e-9 for a,b in m))),
('G2','and do not if only sizes agree',exact('seven_places.py',[],r'agree on size \| entry 06, 26: (\S+) and (\S+)',lambda m:len(m)==2 and all(abs(num(a)-num(b))>1 for a,b in m))),
('G2','one formula for all changes of a cut',exact('flips.py',[],r'found over the formula: middle (\S+),',lambda m:len(m)==6 and all(abs(abs(num(x))-1)<1e-6 for x in m))),
('G3','Einstein for long waves, no order',score('steps_again.py','score','steps_again.json')),
('G3','the same in real time',score('real_time.py','score','real_time.json')),
('G4','no jump when the cut changes over',score('no_jump.py','score','no_jump.json')),
('G5','cause first, and the mark that stays',score('cause.py','score','cause.json')),
('G6','the pull elsewhere, however space is divided',score('elsewhere.py','last','elsewhere_again.json')),
('G7','only two things run with light',exact('how_many.py',[],r'how many inside: \((\S+?)[+-]\S*j\)',lambda m:len(m)==8 and all(abs(num(x)-2)<1e-3 for x in m))),
('G7','nothing grows by itself',score('rings_by_itself.py','score','rings_by_itself.json')),
('G8','one cell turns as gravity asks',score('the_turn.py','score','the_turn.json')),
('G8','ten sizes give the body',score('valleys.py','score','no_body.json')),
('L4','the law sets no price on volume',score('closed_world.py','last','closed_uneven.json')),
('L4','the count of cells does not hold the volume',score('one_into_five.py','score','one_into_five.json')),
('C1','a counted quantity reaches afar, and how strongly',score('counted.py','score','counted.json')),
('C2','the same strength where flux runs round',score('balance.py','score','balance.json')),
('C3','odd walls need an end inside',exact('whole_steps.py',[],r'odd in all and still possible: (\d+)',lambda m:int(m[0])==0)),
('L1','geometry holds no hidden force',exact('room_for_a_force.py',[],r'besides the number itself, at most (\d+)',lambda m:int(m[0])==0)),
('M1','an end weighs nothing where places balance',score('loose_end.py','score','loose_end.json')),
('M2','an end with its hands apart runs light',score('really_light.py','last','really_light_again.json')),
('M3','light and matter together, one species',score('clean_depth.py','last','clean_depth_last.json')),
('L2','gravity breaks on a fixed net with matter active',score('matter_active.py','score','matter_active.json')),
('L3','a fixed net loses light',score('fixed_cut.py','score','fixed_cut.json')),
('L5','whole steps: a boost by 2 pi comes back',exact('whole_steps.py',[],r'a boost by 2 pi : gamma (\S+),',lambda m:abs(num(m[0])-267.745)<.1))]
if __name__=='__main__':
    ask=set(sys.argv[1:]);J=[t for t in T if not ask or t[0] in ask]
    def go(t):
        s=time.time()
        try:ok,how=t[2]()
        except Exception as e:ok,how=False,repr(e)[:200]
        return t[0],t[1],ok,how,time.time()-s
    with ThreadPoolExecutor(4) as p:R=list(p.map(go,J))
    for i,w,ok,how,s in R:print('PASS' if ok else 'FAIL',i,'|',w,'|',how,'| %.0fs'%s)
    shutil.rmtree(W);bad=sum(not r[2] for r in R);print(len(R)-bad,'of',len(R),'pass');sys.exit(bad>0)
