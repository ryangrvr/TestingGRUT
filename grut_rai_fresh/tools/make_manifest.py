"""Writes MANIFEST.json: where every file in code/ came from, and its fingerprint. python make_manifest.py <checkout of the newest line>"""
import sys,os,json,hashlib,subprocess
R=sys.argv[1];H=os.path.dirname(os.path.abspath(__file__))+'/..';P='research/reality_framework/grut_reciprocal_record_20261215/on_paper';h=lambda f:hashlib.sha256(open(f,'rb').read()).hexdigest();O=[]
for f in sorted(os.listdir(H+'/code')):
    if f.startswith('__'):continue
    s=f'{P}/{f}';a=os.path.exists(f'{R}/{s}');O.append(dict(file='code/'+f,sha256=h(f'{H}/code/{f}'),source=s if a else None,same_as_source=a and h(f'{R}/{s}')==h(f'{H}/code/{f}')))
json.dump(dict(repository='ryangrvr/TestingGRUT',commit=subprocess.run(['git','-C',R,'rev-parse','HEAD'],capture_output=True,text=True).stdout.strip(),files=O),open(H+'/MANIFEST.json','w'),indent=1);print(len(O),'files,',sum(x['same_as_source'] for x in O),'the same as their source',[x['file'] for x in O if not x['same_as_source']])
