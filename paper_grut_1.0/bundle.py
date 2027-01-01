"""Puts everything for the deposit into one folder and one zip.   python paper_grut_1.0/bundle.py <commit of the builder> [out folder]
Paper (PDF, LaTeX), textbook, theory page, predictions, programs of the chain, own checks, fingerprints. Nothing is uploaded."""
import sys,os,shutil,subprocess,json,hashlib,zipfile
here=os.path.dirname(os.path.abspath(__file__));repo=os.path.dirname(here);commit=sys.argv[1];out=sys.argv[2] if len(sys.argv)>2 else '/tmp/GRUT_1.0.1'
shutil.rmtree(out,ignore_errors=True);os.makedirs(out+'/theory/tools')
shutil.copy(repo+'/grut_rai_1.0/tools/assemble.py',out+'/theory/tools/');subprocess.run([sys.executable,out+'/theory/tools/assemble.py',repo,commit],check=True)
git=lambda p:subprocess.run(['git','-C',repo,'show',commit+':'+p],capture_output=True,check=True).stdout
shutil.copy(here+'/GRUT_1.0.1_paper.pdf',out);open(out+'/GRUT_1.0.1_textbook.pdf','wb').write(git('books/GRUT_TEXTBOOK.pdf'));open(out+'/theory/TEXTBOOK.md','wb').write(git('books/GRUT_TEXTBOOK.md'))
for f in('requirements.txt','PREDICTIONS.md'):shutil.copy(repo+'/grut_rai_1.0/'+f,out+'/theory/')
os.makedirs(out+'/paper_source/figures')
for f in('main.tex','refs.tex','refs.json','refs.py','make_refs.py'):shutil.copy(here+'/'+f,out+'/paper_source/')
for f in os.listdir(here+'/figures'):
    if f.endswith(('.pdf','.py')):shutil.copy(here+'/figures/'+f,out+'/paper_source/figures/')
shutil.copytree(here+'/check',out+'/independent_checks',ignore=shutil.ignore_patterns('__pycache__'));shutil.copy(here+'/README_DEPOSIT.md',out+'/README.md')
man={}
for d,_,fs in os.walk(out):
    for f in fs:p=os.path.join(d,f);man[os.path.relpath(p,out)]=hashlib.sha256(open(p,'rb').read()).hexdigest()
json.dump(dict(version='1.0.1',source_commit=commit,files=dict(sorted(man.items()))),open(out+'/FINGERPRINTS.json','w'),indent=1)
z=out+'_programs_and_source.zip'
with zipfile.ZipFile(z,'w',zipfile.ZIP_DEFLATED) as q:
    for d,_,fs in os.walk(out):
        for f in sorted(fs):
            p=os.path.join(d,f);r=os.path.relpath(p,os.path.dirname(out))
            if not p.endswith('_paper.pdf') and not p.endswith('_textbook.pdf'):q.write(p,r)
print(len(man),'files',os.path.getsize(z)//1024,'kB in the zip')
