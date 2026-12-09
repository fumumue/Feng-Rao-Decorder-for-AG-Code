import re,os,hashlib,collections,json
def strip_comments(t):
    t=re.sub(r'/\*.*?\*/',' ',t,flags=re.S)
    t=re.sub(r'//[^\n]*',' ',t)
    return t
KW={'if','for','while','switch','return','else','do','sizeof'}
files=[];seen={}
for root,_,fs in os.walk('.'):
    if '.git' in root.split(os.sep): continue
    for f in sorted(fs):
        if f.endswith(('.c','.h')):
            p=os.path.join(root,f)[2:]
            h=hashlib.md5(open(p,'rb').read()).hexdigest()
            files.append((p,h))
# file-level dedup (identical files count once)
canon={}
for p,h in sorted(files):
    canon.setdefault(h,[]).append(p)
funcs=collections.defaultdict(list)  # name -> [(file,body_norm,lines)]
hdr=re.compile(r'(?m)^(?:static\s+|inline\s+|extern\s+)*(?:const\s+|unsigned\s+|struct\s+)*[A-Za-z_][\w]*[\s\*]+\**([A-Za-z_]\w*)\s*\(([^;{}()]*(?:\([^()]*\)[^;{}()]*)*)\)\s*\{')
for h,ps in canon.items():
    p=ps[0]
    raw=open(p,errors='ignore').read()
    t=strip_comments(raw)
    for m in hdr.finditer(t):
        name=m.group(1)
        if name in KW: continue
        i=m.end()-1;d=0;j=i
        while j<len(t):
            if t[j]=='{':d+=1
            elif t[j]=='}':
                d-=1
                if d==0:break
            j+=1
        body=re.sub(r'\s+','',t[i:j+1])
        sig=re.sub(r'\s+',' ',m.group(0)[:-1]).strip()
        lines=t[i:j+1].count('\n')+1
        funcs[name].append((p,hashlib.md5(body.encode()).hexdigest()[:8],lines,sig))
rows=[]
for n,v in funcs.items():
    fl=sorted(set(x[0] for x in v))
    if len(fl)<2: continue
    var=collections.Counter(x[1] for x in v)
    rows.append(dict(name=n,files=len(fl),variants=len(var),maxlines=max(x[2] for x in v),
        top=var.most_common(1)[0][1],sigs=len(set(x[3] for x in v)),
        flist=fl,vlist=[(x[0],x[1],x[2]) for x in v]))
json.dump(rows,open('dup.json','w'),ensure_ascii=False)
print("unique files:",len(canon),"funcs multi-file:",len(rows))
ident=[r for r in rows if r['variants']==1]
few=[r for r in rows if 2<=r['variants']<=3]
many=[r for r in rows if r['variants']>3]
print("A 全コピー同一:",len(ident),"B 2-3種類:",len(few),"C 4種類以上:",len(many))
big=sorted(rows,key=lambda r:-(r['files']*r['maxlines']))[:25]
for r in big: print(r['name'],r['files'],'files',r['variants'],'variants',r['maxlines'],'lines')
