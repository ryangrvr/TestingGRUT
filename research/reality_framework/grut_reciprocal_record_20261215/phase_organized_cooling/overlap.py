"""Check transfer-only heat coupling on development and transfer charts."""
from setup_chart import *
from concurrent.futures import ProcessPoolExecutor
def work(data):
    w,name,j,tag,beg,heat,snap=data
    raw=json.loads((w/'chart.json').read_text())['raw']
    if tag=='heat':
        cmd=[base/'even',w/'core',w/(name+str(j)),j,0,raw,heat,'heat',0,0]
    else:
        state=w/f'even{snap}.state' if beg and heat else '-'
        cmd=[base/'over',w/'core',w/(name+str(j)),j,3,heat,state,beg,1,tag,raw]
    subprocess.run(list(map(str,cmd)),check=True)
def windows(base,second,late):
    for z in (base,second):
        for j in [48,96]:
            if not late:yield z,'quiet',j,'quiet',0,0,64
            beg=864 if late else 0
            key='last' if late else 'first'
            if z==second:yield z,key+'cold',j,'pulse',beg,0,64
            yield z,key+'over',j,'pulse',beg,.5,64
            if late:yield z,key+'retry',j,'pulse',beg,.5,32
if __name__=='__main__':
    p,base=map(lambda a:Path(a).resolve(),sys.argv[1:3])
    second=base/'second'
    if len(sys.argv)==3:prepare(p,second,162)
    if 'late' not in sys.argv:
        subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-math-errno',here/'split.cpp','-o',base/'over'],check=True)
        work((base,'grad',48,'grad',0,.5,0))
    with ProcessPoolExecutor(5) as pool:
        if len(sys.argv)==3:list(pool.map(work,[(second,'even',j,'heat',0,.5,0) for j in [64,32]]))
        if 'late' not in sys.argv:list(pool.map(work,windows(base,second,False)))
        if 'early' not in sys.argv:list(pool.map(work,windows(base,second,True)))
