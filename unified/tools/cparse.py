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
