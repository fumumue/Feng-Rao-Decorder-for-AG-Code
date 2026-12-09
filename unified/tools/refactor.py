import os,re,hashlib,subprocess,collections,shutil,json,sys
SKIP_DIRS=('bbgs_newton_release',)
NG={'FR/fr_clode.c','ag_frvote_external_api/external_caller.c','rest_of_me/mp.c','rest_of_me/vmp.c'}
KW={'if','for','while','switch','return','else','do','sizeof'}
def blank(t):
    out=list(t);i=0;n=len(t)
    while i<n:
        c=t[i]
        if t.startswith('/*',i):
            j=t.find('*/',i+2); j=n if j<0 else j+2
            for k in range(i,j): 
                if out[k]!='\n': out[k]=' '
            i=j
        elif t.startswith('//',i):
            j=t.find('\n',i); j=n if j<0 else j
            for k in range(i,j): out[k]=' '
            i=j
        elif c=='"' or c=="'":
            q=c;j=i+1
            while j<n and t[j]!=q:
                j+=2 if t[j]=='\\' else 1
            j=min(j+1,n)
            for k in range(i+1,j-1):
                if out[k]!='\n': out[k]=' '
            i=j
        else: i+=1
    return ''.join(out)
hdr=re.compile(r'(?m)^((?:static\s+|inline\s+|extern\s+)*(?:const\s+|unsigned\s+|struct\s+)*[A-Za-z_]\w*[\s\*]+\**)([A-Za-z_]\w*)\s*\(([^;{}()]*(?:\([^()]*\)[^;{}()]*)*)\)\s*\{')
def funcs(raw):
    b=blank(raw);res=[]
    # depth map
    depth=[0]*(len(b)+1);d=0
    for i,c in enumerate(b):
        depth[i]=d
        if c=='{':d+=1
        elif c=='}':d-=1
    for m in hdr.finditer(b):
        name=m.group(2)
        if name in KW or name=='main': continue
        if depth[m.start()]!=0: continue
        i=m.end()-1;d=0;j=i
        while j<len(b):
            if b[j]=='{':d+=1
            elif b[j]=='}':
                d-=1
                if d==0:break
            j+=1
        res.append((name,m.start(),j+1))
    return b,res
def nocomment(t):
    b=blank(t)
    # blank() は文字列の中身も空白化するので、コメント部分だけ空白にした版を別に作る
    out=list(t);i=0;n=len(t)
    while i<n:
        c=t[i]
        if t.startswith('/*',i):
            j=t.find('*/',i+2); j=n if j<0 else j+2
            for k in range(i,j):
                if out[k]!='\n': out[k]=' '
            i=j
        elif t.startswith('//',i):
            j=t.find('\n',i); j=n if j<0 else j
            for k in range(i,j): out[k]=' '
            i=j
        elif c=='"' or c=="'":
            q=c;j=i+1
            while j<n and t[j]!=q: j+=2 if t[j]=='\\' else 1
            i=min(j+1,n)
        else: i+=1
    return ''.join(out)
def norm(s): return re.sub(r'\s+','',s)
files={}
for root,_,fs in os.walk('.'):
    if '.git' in root.split(os.sep) or any(s in root for s in SKIP_DIRS) or root.startswith('./unified'): continue
    for f in sorted(fs):
        if f.endswith('.c'):
            p=os.path.join(root,f)[2:]
            if p in NG: continue
            files[p]=open(p,errors='surrogateescape').read()
canon={};dupmap={}
for p,t in sorted(files.items()):
    h=hashlib.md5(t.encode('utf-8','surrogateescape')).hexdigest()
    if h in canon: dupmap[p]=canon[h]
    else: canon[h]=p
cfiles=sorted(canon.values())
info={}  # name -> {normtext -> [(file)]}
spans={}
for p in cfiles:
    raw=files[p];b,fl=funcs(raw);spans[p]=fl
    for name,s,e in fl:
        info.setdefault(name,{}).setdefault(norm(nocomment(raw[s:e])),[]).append((p,raw[s:e]))
common=[n for n,v in info.items() if len(v)==1 and len(set(p for l in v.values() for p,_ in l))>=2]
common.sort()
print("共通化対象 (A):",len(common))
os.makedirs('unified/common',exist_ok=True)
ch=["/* common_a.h: 複数ファイルに全く同じ形で重複していた関数を1か所にまとめたもの。\n * 使い方: 関数が元あった場所で  #define COMMON_FN_<name>  と  #include \"common_a.h\"  を書く。\n * (インクルードガードは意図的に無し。COMMON_FN_<name> が定義されている関数だけが展開される) */\n"]
body={}
for n in common:
    (norm_t,lst),=info[n].items()
    text=lst[0][1]
    body[n]=text
    ch.append(f"\n#ifdef COMMON_FN_{n}\n#undef COMMON_FN_{n}\n{text}\n#endif /* COMMON_FN_{n} */\n")
open('unified/common/common_a.h','w').write(''.join(ch))
cs=set(common)
# 書き換え
report=[];bad=[]
def rel(p):
    d=os.path.dirname(p) or '.'
    return os.path.relpath('unified/common/common_a.h','unified/'+d if d!='.' else 'unified')
for p in cfiles:
    raw=files[p]
    targets=[(s,e,n) for n,s,e in spans[p] if n in cs]
    if not targets: continue
    out=[];last=0
    for s,e,n in sorted(targets):
        out.append(raw[last:s]);
        out.append(f'#define COMMON_FN_{n}\n#include "{rel(p)}"')
        last=e
    out.append(raw[last:])
    new=''.join(out)
    dst='unified/'+p
    os.makedirs(os.path.dirname(dst) or '.',exist_ok=True)
    open(dst,'w',errors='surrogateescape').write(new)
    # 同ディレクトリの .h をコピー
    d=os.path.dirname(p) or '.'
    for f in os.listdir(d):
        if f.endswith('.h') and os.path.isfile(os.path.join(d,f)):
            shutil.copy(os.path.join(d,f),os.path.join('unified',d if d!='.' else '',f))
    # 検証: 前処理結果が同じか
    dd=d
    def pp(path):
        r=subprocess.run(['gcc','-E','-P','-fopenmp','-I',os.path.dirname(path) or '.',path],capture_output=True,text=True)
        return r.returncode,re.sub(r'\s+','',r.stdout)
    r0,o0=pp(p);r1,o1=pp(dst)
    ok=(r0==0 and r1==0 and o0==o1)
    if not ok: bad.append(p); os.remove(dst)
    else: report.append((p,len(targets),len(raw.splitlines()),len(new.splitlines())))
print("検証OK:",len(report),"NG:",bad)
json.dump(dict(report=report,bad=bad,dupmap=dupmap,common=common),open('ref.json','w'),ensure_ascii=False)
