import json,os,sys,time
src=open('/home/claude/migrate.py').read().split("if __name__=='__main__':")[0]
exec(src)
FS='/tmp/mig/final.json'
fin=json.load(open(FS)) if os.path.exists(FS) else {}
st=json.load(open('/tmp/mig/state.json'))
todo=[p for p,v in sorted(st.items()) if v.get('accepted') and p not in fin]
T=time.time()
for p in todo:
    if time.time()-T>230: break
    a=runprog(p,os.path.dirname(p) or '.')
    d='unified/'+(os.path.dirname(p) or '')
    b=runprog('unified/'+p,d.rstrip('/'))
    fin[p]=bool(a is not None and same(a,b)); json.dump(fin,open(FS,'w'))
    print(p,'OK' if fin[p] else 'NG',flush=True)
print("残り",len([p for p,v in st.items() if v.get('accepted') and p not in fin]))
