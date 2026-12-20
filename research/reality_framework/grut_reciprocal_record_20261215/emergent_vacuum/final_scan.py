"""Apply the same forecast and negative-control score to the second repair arm."""
from support import *
from predict import predict
from magnetic import check
from concurrent.futures import ProcessPoolExecutor
if __name__=='__main__':
    w=Path(sys.argv[1]);folder=w/'new'
    if sys.argv[2]=='forecast':
        data=json.loads((w/'ballot_scan.json').read_text());forecast={}
        for n,s in data.items():
            assert not s['centers']
            k=s['chosen_k']
            line=[x['median'] for x in s['rows'] if abs(x['k']-k)<1e-10]
            forecast[n+'repair']=predict(read(folder,int(n),'repair'),k,line)
        dump(folder/'forecast.json',forecast)
        dump(w/'ballot_forecast.json',forecast)
    else:
        assert sys.argv[2]=='score'
        jobs=[(folder,n,'repair',live) for n in (4096,32768) for live in (False,True)]
        results={}
        with ProcessPoolExecutor(4) as pool:
            for job,d in zip(jobs,pool.map(check,jobs)):
                results.setdefault(job[1],{}).update(d)
        dump(w/'ballot_magnetic.json',results)
