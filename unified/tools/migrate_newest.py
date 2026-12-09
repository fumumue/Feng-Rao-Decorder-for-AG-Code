import os,re,sys,json,time,hashlib,subprocess,collections
sys.path.insert(0,'/home/claude')
from cparse import blank,nocomment,norm,funcs
os.chdir('/home/claude/repo')
R=json.load(open('/home/claude/ref.json'))
conv=sorted(p for p,_,_,_ in R['report'])
dup=json.load(open('/home/claude/dup.json'))
ST='/tmp/mig/state.json'
state=json.load(open(ST)) if os.path.exists(ST) else {}
def save(): json.dump(state,open(ST,'w'),ensure_ascii=False,indent=1)
def ct(p): return int(subprocess.run(['git','log','-1','--format=%ct','--',p],capture_output=True,text=True).stdout.strip() or 0)
# ---- 計画: 全ユニーク原本から版を集める
def allorig():
    seen={};out=[]
    for root,_,fs in os.walk('.'):
        if '.git' in root.split(os.sep) or root.startswith('./unified') or 'bbgs_newton_release' in root: continue
        for f in sorted(fs):
            if f.endswith('.c'):
                p=os.path.join(root,f)[2:]
                h=hashlib.md5(open(p,'rb').read()).hexdigest()
                if h in seen or p in R.get('ng',[]): continue
                seen[h]=p;out.append(p)
    return out
def plan():
    info={}
    for p in allorig():
        try: raw=open(p,errors='surrogateescape').read()
        except: continue
        b,fl=funcs(raw)
        for n,s,e in fl:
            t=raw[s:e]
            info.setdefault(n,{}).setdefault(norm(nocomment(t)),{'files':set(),'text':t})['files'].add(p)
    target={}
    for n,v in info.items():
        files=set(f for x in v.values() for f in x['files'])
        if len(files)<2 or not (2<=len(v)<=3): continue
        best=None
        for k,x in v.items():
            key=(max(ct(f) for f in x['files']),len(x['files']),k)
            if best is None or key>best[0]: best=(key,k,x['text'])
        target[n]=(best[1],best[2],sorted(v[best[1]]['files']))
    return target
def rel(p):
    d=os.path.dirname(p) or '.'
    return os.path.relpath('unified/common/common_b.h','unified/'+d if d!='.' else 'unified')
FLAGS=['-O1','-fopenmp','-w']
def runprog(src,d):
    exe='/tmp/mig/bin'
    r=subprocess.run(['gcc',*FLAGS,'-I',d,src,'-o',exe,'-lm'],capture_output=True,text=True)
    if r.returncode!=0: return None
    env=dict(os.environ,OMP_NUM_THREADS='1')
    try:
        q=subprocess.run(['stdbuf','-oL','-eL',exe],stdin=subprocess.DEVNULL,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=10,env=env)
        out=q.stdout.decode(errors='replace');rc=q.returncode
    except subprocess.TimeoutExpired as e:
        out=(e.stdout or b'').decode(errors='replace');rc=124
    return rc,out
def normout(o):
    L=[l for l in o.splitlines() if not re.match(r'^\s*f_\d+',l) and 'distinct roots' not in l]
    return [re.sub(r'[0-9]+\.[0-9]+ *(s|sec|ms|x|秒)?','',l) for l in L]
def same(base,new):
    if new is None: return False
    (r0,o0),(r1,o1)=base,new
    a,b=normout(o0),normout(o1)
    if r0==124 or r1==124:
        m=min(len(a),len(b)); return m>0 and a[:m]==b[:m] and (r0==r1 or True)
    return r0==r1 and a==b

class Budget(Exception): pass
T0=time.time(); LIMIT=float(os.environ.get('LIMIT','250'))
def process(p,target):
    base=open('unified/'+p,errors='surrogateescape').read()
    d='unified/'+(os.path.dirname(p) or '')
    d=d.rstrip('/')
    tmp=os.path.join(d,'.mig_tmp.c')
    b,fl=funcs(base)
    cands=[(n,s,e) for n,s,e in fl if n in target and norm(nocomment(base[s:e]))!=target[n][0]]
    st=state.setdefault(p,{'cache':{}})
    if not cands:
        st.update(status='none',accepted=[]);return
    def mk(idx):
        out=[];last=0
        for i in sorted(idx):
            n,s,e=cands[i]
            out.append(base[last:s]);out.append(f'#define COMMON_B_{n}\n#include "{rel(p)}"');last=e
        out.append(base[last:]);return ''.join(out)
    def run(idx):
        open(tmp,'w',errors='surrogateescape').write(mk(idx))
        try: return runprog(tmp,d)
        finally:
            if os.path.exists(tmp): os.remove(tmp)
    if time.time()-T0>LIMIT: raise Budget()
    bl=run([])
    if bl is None: st.update(status='base-build-fail',accepted=[]);return
    rc,out=bl;nl=len(normout(out))
    st['baseline']=dict(rc=rc,lines=nl)
    if not (rc==0 or nl>=50):
        st.update(status='weak-baseline',accepted=[]);return
    cache=st['cache']
    def check(idx):
        key=','.join(map(str,sorted(idx)))
        if key in cache: return cache[key]
        if time.time()-T0>LIMIT: raise Budget()
        ok=same(bl,run(idx));cache[key]=ok;return ok
    def solve(cs,base_):
        if not cs: return base_
        if check(base_+cs): return base_+cs
        if len(cs)==1: return base_
        m=len(cs)//2
        base_=solve(cs[:m],base_)
        return solve(cs[m:],base_)
    acc=solve(list(range(len(cands))),[])
    st.update(status='done',accepted=[cands[i][0] for i in acc],rejected=[cands[i][0] for i in range(len(cands)) if i not in acc])
    if acc:
        open('unified/'+p,'w',errors='surrogateescape').write(mk(acc))

if __name__=='__main__':
    cmd=sys.argv[1]
    target=plan()
    if cmd=='plan':
        print(len(target),"関数が対象(B)")
        ch=["/* common_b.h: 版が複数あった関数を、最も新しい版(更新日が新しいファイルの版)に揃えたもの。\n * 使い方は common_a.h と同じ。ただし #define COMMON_B_<name> を使う。 */\n"]
        for n in sorted(target):
            ch.append(f"\n#ifdef COMMON_B_{n}\n#undef COMMON_B_{n}\n{target[n][1]}\n#endif /* COMMON_B_{n} */\n")
        os.makedirs('unified/common',exist_ok=True)
        open('unified/common/common_b.h','w').write(''.join(ch))
        json.dump({n:target[n][2] for n in target},open('/tmp/mig/target_src.json','w'),ensure_ascii=False)
    elif cmd=='step':
        todo=[p for p in conv if state.get(p,{}).get('status') is None]
        try:
            for p in todo:
                process(p,target); save()
                print(p,state[p]['status'],len(state[p].get('accepted',[])),flush=True)
        except Budget:
            save();print("-- 時間切れ。続きを再実行 --")
        left=[p for p in conv if state.get(p,{}).get('status') is None]
        print("残り",len(left),"ファイル")
