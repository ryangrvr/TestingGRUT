"""Writes far_start.cpp: the frozen sampler, with one thing added for the check made after the score. While it settles, and for the first "hold" readings, busy sites are made less likely, by exp(-crowd * sum over sites of the square of how many cells touch it).
That makes space much too far across. Then this is switched off for good, the heights start again from nothing, and what is left is the sampler as it was frozen.
python far_start.py where_to_write_it"""
import sys,os
s=open(f'{os.path.dirname(os.path.abspath(__file__))}/ways.cpp').read()
def r(a,b):
    global s
    assert s.count(a)==1,(s.count(a),a);s=s.replace(a,b)
r('static bool go(Change&x,bool write){x.write=write;if(past){if(!may(x))return false;carry(x);}return true;}',
'''static double crowd=0;static bool refused=false;
static bool press(const Change&x){double e=0;for(int i=0;i<5;i++){int d=x.s[i]<0?0:deg[x.s[i]],k=x.k,g=(5-k-(i>=k))-(k-(i<k));e+=g*(2.*d+g);}return e<=0||U()<exp(-crowd*e);}// the first k sites are each opposite one of the k pieces that go, and the others each opposite one of the pieces that come
static bool go(Change&x,bool write){x.write=write;if(past){if(!may(x))return false;if(crowd>0&&!press(x)){refused=true;return false;}carry(x);}return true;}''')
r('static void step(){uint64_t z=rng()>>60;','static void step(){refused=false;uint64_t z=rng()>>60;')
r('if(done[1]+done[2]+done[3]==b)die("take back");','if(done[1]+done[2]+done[3]==b&&!refused)die("take back");')
r('{"floor",1e-7},','{"floor",1e-7},{"crowd",0},{"hold",0},');r('mu=a["mu"];nu=a["nu"];','mu=a["mu"];nu=a["nu"];crowd=a["crowd"];int hold=a["hold"];')
r('for(int r=0;r<int(a["readings"]);r++){for(int s=0;','for(int r=0;r<int(a["readings"]);r++){if(r==hold){crowd=0;H.assign(H.size(),0.);push=a["push"];end_=0;ends=0;}for(int s=0;')
r('tune(.002,x/T3,y/T3);}','tune(r<hold+20?.02:.002,x/T3,y/T3);}')
open(sys.argv[1],'w').write(s)
