import os,re,sys,json
sys.path.insert(0,'/home/claude')
from cparse import blank
os.chdir('/home/claude/repo')
pat_clock=re.compile(r'\bsrand\s*\(\s*(?:\(\s*unsigned(?:\s+int)?\s*\)\s*)?(?:clock|time)\s*\(\s*(?:NULL|0)?\s*\)\s*\)')
pat_srand=re.compile(r'\bsrand\s*\(')
pat_rand=re.compile(r'\brand\s*\(\s*\)')
stats={};incfiles=[]
def rel_inc(path):
    d=os.path.dirname(path)
    return os.path.relpath('unified/common/csprng.h',d)
def first_code_line(lines):
    for i,l in enumerate(lines):
        if re.match(r'^(static|typedef|struct|enum|const|extern|int|void|unsigned|uint\d+_t|double|float|long|char|u\d+|#define\s+COMMON_)',l): return i
    return len(lines)
for root,_,fs in os.walk('unified'):
    if '/tools' in root or root.endswith('tools'): continue
    for f in sorted(fs):
        if not f.endswith(('.c','.h')) or f=='csprng.h': continue
        p=os.path.join(root,f)
        raw=open(p,errors='surrogateescape').read()
        b=blank(raw)
        reps=[]
        for m in pat_clock.finditer(b): reps.append((m.start(),m.end(),'csp_srand_auto()','clock'))
        taken=[(s,e) for s,e,_,_ in reps]
        for m in pat_srand.finditer(b):
            if any(s<=m.start()<e for s,e in taken): continue
            reps.append((m.start(),m.end(),'csp_srand(','srand'))
        for m in pat_rand.finditer(b): reps.append((m.start(),m.end(),'csp_rand()','rand'))
        uses_common=bool(re.search(r'#include\s+"[^"]*common_[ab]\.h"',raw))
        if not reps and not uses_common: continue
        out=[];last=0
        for s,e,t,k in sorted(reps):
            out.append(raw[last:s]);out.append(t);last=e
            stats.setdefault(p,{}).setdefault(k,0);stats[p][k]+=1
        out.append(raw[last:]);new=''.join(out)
        if p.endswith('common_a.h') or p.endswith('common_b.h'): 
            open(p,'w',errors='surrogateescape').write(new);continue
        if (reps or uses_common) and 'common/csprng.h' not in new:
            lines=new.split('\n')
            if p.endswith('.h'):
                lines.insert(0,f'#include "{rel_inc(p)}"')
            else:
                fc=first_code_line(lines)
                idx=max([i for i,l in enumerate(lines[:fc]) if l.startswith('#include')],default=-1)
                lines.insert(idx+1,f'#include "{rel_inc(p)}"')
            new='\n'.join(lines)
        open(p,'w',errors='surrogateescape').write(new)
json.dump(stats,open('/tmp/mig/rand_stats.json','w'),ensure_ascii=False,indent=1)
tot=sum(sum(v.values()) for v in stats.values())
print("書き換えた箇所",tot,"/ ファイル",len(stats))
import collections;c=collections.Counter()
for v in stats.values():
    for k,n in v.items(): c[k]+=n
print(dict(c))
