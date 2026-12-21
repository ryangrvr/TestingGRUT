"""Archive edge-level calls before computing any spin histories of charts 163 through 168."""
from conversion_inputs import *
from delay import rule,wrap,precompute,matrix
from clock import run
from contextlib import redirect_stdout
import io
extra=range(163,169)
def prepare_inputs(parent,w):
    from setup_chart import prepare
    for i in extra:
        with redirect_stdout(io.StringIO()):prepare(parent,chart(w,i),i)
def predictions(w):
    rules={l:rule(w,l) for l in [3,5]}
    result=[]
    for i in extra:
        f=chart(w,i)/'core'
        A,t,origin,old=np.fromfile(f/'times').reshape(-1,4).T
        legs=np.fromfile(f/'length',np.int32)
        assert set(legs).issubset({3,5})
        T=6*A/np.sqrt(486)
        out=t.copy()
        for j in range(36):
            waiting=abs(wrap((out-origin)/T))>=1/36
            if not waiting.any():break
            out[waiting]+=(37/18)*T[waiting]
        assert np.max(abs(out-old))<1e-10
        phi=wrap((out-origin)/T)
        for a in (5,8):
            for l in (3,5):
                ids=np.flatnonzero((A==a)&(legs==l))
                pred=precompute(phi[ids],rules[l])
                result.append(dict(chart=i,a=a,legs=l,n=len(ids),expected=ids[pred].tolist()))
    return result
def evaluate(w,freeze):
    rows=[];totals=[]
    for k in [128,64]:
        for z in freeze:
            i=z['chart'];f=chart(w,i)/'core'
            A=np.fromfile(f/'times').reshape(-1,4)[:,0]
            legs=np.fromfile(f/'length',np.int32)
            ids=np.flatnonzero((A==z['a'])&(legs==z['legs']))
            assert len(ids)==z['n']
            v=load(w,f'first{i}_{k}_1')
            assert np.array_equal(v[:,0],np.arange(len(A)))
            H,R=v[ids,4],v[ids,5]
            resolved=(H>=0)|(R>=0)
            true=(R>=0)&((H<0)|(R<H))
            calls=np.isin(ids,z['expected'])
            rows.append(dict(**z,k=k,actual=ids[true].tolist(),unresolved=ids[~resolved].tolist(),
                             **matrix(calls[resolved],true[resolved])))
        for l in (3,5):
            for chart_id in [*extra,None]:
                selected=[row for row in rows if row['k']==k and row['legs']==l and
                          (chart_id is None or row['chart']==chart_id)]
                q={key:sum(row[key] for row in selected) for key in ('n','tp','fp','fn','tn')}
                q['unresolved']=sum(len(row['unresolved']) for row in selected)
                q['precision']=q['tp']/(q['tp']+q['fp']) if q['tp']+q['fp'] else None
                q['recall']=q['tp']/(q['tp']+q['fn']) if q['tp']+q['fn'] else None
                totals.append(dict(legs=l,chart=chart_id,k=k,**q))
                print(l,chart_id,k,q)
    return dict(totals=totals,rows=rows)
if __name__=='__main__':
    parent,w=args()
    if 'forecast' in sys.argv:
        prepare_inputs(parent,w)
        z=predictions(w)
        save(w/'forecast.json',z)
        print(sum(x['n'] for x in z),sum(len(x['expected']) for x in z))
    if 'test' in sys.argv:
        freeze=json.loads((here/'forecast.json').read_text())
        assert predictions(w)==freeze
        pool(run,[(w,w,i,k,1) for k in [64,128] for i in extra],5)
        save(w/'transfer.json',evaluate(w,freeze))
