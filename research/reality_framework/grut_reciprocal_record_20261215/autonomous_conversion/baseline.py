"""Written after the transfer score was known. Do simpler rules do as well with the same number of calls?"""
from conversion_inputs import *
from delay import wrap
def run(w):
    out=[];t=json.loads((w/'transfer.json').read_text())
    for l in (3,5):
        phase=[];true=[];call=[]
        for z in t['rows']:
            if z['k']!=128 or z['legs']!=l:continue
            f=chart(w,z['chart'])/'core';A,_,origin,leave=np.fromfile(f/'times').reshape(-1,4).T
            ids=np.flatnonzero((A==z['a'])&(np.fromfile(f/'length',np.int32)==l))
            phase+=list(wrap((leave[ids]-origin[ids])/(6*z['a']/np.sqrt(486))))
            true+=list(np.isin(ids,z['actual']));call+=list(np.isin(ids,z['expected']))
        phase,true,call=map(np.array,(phase,true,call));n=int(call.sum())
        row=dict(legs=l,n=len(true),calls=n,rejected=int(true.sum()),always_accept_accuracy=float(1-true.mean()),
                 forecast_accuracy=float((call==true).mean()),earliest_rejected_phase=float(phase[true].min()),
                 latest_rejected_phase=float(phase[true].max()))
        for key,score in [('forecast',call.astype(float)),('nearest_edge',abs(phase)),('latest_departure',phase)]:
            p=np.zeros(len(true),bool);p[np.argsort(-score,kind='stable')[:n]]=True
            row[key]=dict(precision=float((p&true).sum()/n),recall=float((p&true).sum()/true.sum()))
        out.append(row);print(row)
    save(w/'baseline.json',out)
if __name__=='__main__':run(Path(sys.argv[1]).resolve())
