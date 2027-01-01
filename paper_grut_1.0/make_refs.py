"""Writes refs.tex from refs.json: only what the paper cites, in the order of citation.   python make_refs.py"""
import re,json
d=json.load(open('refs.json'));t=open('main.tex').read();o=[]
for m in re.findall(r'\\cite\{([^}]*)\}',t):
    for k in m.split(','):
        if k.strip() not in o:o.append(k.strip())
own={'textbook':r'D.~R.~Grover, \emph{How Everything Came to Be. A textbook of the Grand Responsive Universe Theory}, GRUT 1.0 (2026), deposited with this paper.','code':r'GRUT 1.0: programs, records and discussion, \url{https://github.com/ryangrvr/GRUT-RAI} (folder \texttt{GRUT\_1.0}) and \url{https://github.com/ryangrvr/TestingGRUT}.'}
def name(a):
    if ',' not in a:return a
    l,f=[x.strip() for x in a.split(',',1)];return ' '.join(x[0]+'.' for x in re.split(r'[ ]+',f) if x)+'~'+l
def tex(s):
    s=s.replace('&','\\&').replace('%','\\%').replace('#','\\#');s=re.sub(r'(?<!\\)_(?![^$]*\$)','\\_',s) if '$' not in s else s;return s
out=['\\begin{thebibliography}{99}\\small']
for k in o:
    if k in own:out.append('\\bibitem{%s} %s'%(k,own[k]));continue
    v=d[k];A=v['authors'];col=next((a for a in A if 'Collaboration' in a),None);who=col.rstrip(':').strip() if col else ', '.join(name(a) for a in A[:3])+(' \\emph{et al.}' if len(A)>3 else '');who=who.replace('The Simons','Simons')
    out.append('\\bibitem{%s} %s, \\emph{%s}, \\href{https://arxiv.org/abs/%s}{arXiv:%s} (%s).'%(k,tex(who),tex(v['title']),k,k.replace('_','\\_'),v['date'][:4]))
out.append('\\end{thebibliography}');open('refs.tex','w').write('\n'.join(out));print(len(o),'references')
