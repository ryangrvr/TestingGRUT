"""Fetches title, authors and year of every arXiv reference, so that none is written from memory.   python refs.py"""
import subprocess,re,html,json
from concurrent.futures import ThreadPoolExecutor
ids='''2503.14454 2503.14744 2108.05897 2406.11956 2511.04732 2207.08830 2501.16416 2006.02811 1904.04493 2203.15452 1504.02102 2206.05926 2603.13226 2512.10613 2503.14738 2607.27410 2605.27221 2203.10100 1908.01773 2607.03533 2609.38305 2012.09857 1812.02675 gr-qc/0112030 gr-qc/0611154 math/0105155 1603.04078 2006.16265 2209.13016 1712.02196 1505.04753 hep-ph/9907562 hep-ph/0406262 1905.13318 hep-ph/0505220 2503.00636 2202.02773 2609.02823 2406.11438 1707.06050 1508.07161 1812.08235 2505.11263 2112.04510 gr-qc/0204062 quant-ph/0410090 1809.06923 0903.1615 1203.3551'''.split()
def one(i):
    t=subprocess.run(['curl','-sL','-m','30','https://arxiv.org/abs/'+i],capture_output=True,text=True).stdout;g=lambda n:[html.unescape(x) for x in re.findall('<meta name="%s" content="([^"]*)"'%n,t)]
    return i,dict(title=(g('citation_title') or ['?'])[0],authors=g('citation_author'),date=(g('citation_date') or ['?'])[0])
with ThreadPoolExecutor(6) as ex:d=dict(ex.map(one,ids))
json.dump(d,open('refs.json','w'),indent=1,ensure_ascii=False)
for i,v in d.items():print(i,'|',v['title'][:95],'|',(v['authors'] or ['?'])[0],'+%d'%(len(v['authors'])-1),v['date'][:4])
