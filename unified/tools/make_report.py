import json,subprocess,collections
rows=json.load(open('dup.json'))
cache={}
def date(p):
    if p not in cache:
        cache[p]=subprocess.run(['git','log','-1','--format=%cs','--',p],capture_output=True,text=True).stdout.strip()
    return cache[p]
rows=[r for r in rows if r['name']!='main']
A=sorted([r for r in rows if r['variants']==1],key=lambda r:(-r['files']*r['maxlines'],r['name']))
B=sorted([r for r in rows if 2<=r['variants']<=3],key=lambda r:(-r['files']*r['maxlines'],r['name']))
C=sorted([r for r in rows if r['variants']>3],key=lambda r:(-r['files']*r['maxlines'],r['name']))
o=[]
w=o.append
w("# 重複関数レポート (Feng-Rao-Decorder-for-AG-Code)\n")
w("対象: `.c` / `.h` のうち、中身が完全に同一のファイルは1本として数えた76ファイル。コメントと空白を除いた関数本体を比較。`main` は70ファイルにあり当然別物なので除外。\n")
w("## 1. 概要\n")
w(f"| 区分 | 意味 | 関数数 |\n|---|---|---|\n| A | 全コピーの本体が同一 | {len(A)} |\n| B | 2〜3種類の版がある | {len(B)} |\n| C | 4種類以上の版がある | {len(C)} |\n")
w("- **A はそのまま共通ヘッダに移せる**(安全に1つにできる)。\n- **B は版の差分を見て、1つに統合するか引数で切り替えるか決める**。\n- **C は枝分かれが大きい**。曲線ごと・符号ごとの専用版の可能性が高く、無理に統合しない候補も含む。\n")
w("## 2. 共通化の提案順\n")
w("1. A のうち行数×ファイル数が大きいもの(`newton_basis`, `semigroup_echelon`, `sz_decode`, `poly_setup_impl` など)\n2. GF演算・乱数・時間計測の基本部品(`gf_init`, `gf_mul`, `gf_inv`, `gf_pow`, `rnd`, `now`)\n3. B の線形代数部品(`nullspace`, `eval_space`, `build_dual`, `solve_L`)\n4. 復号器本体(`feng_rao_reduce`, `decode_fr`, `bms_run`, `vote_position` など)は最後。版の違いが仕様の違いかバグ修正かを確認してから\n")
def lst(r,maxn=6):
    f=r['flist']
    s=', '.join(f'`{x}`' for x in f[:maxn])
    return s+(f' ほか{len(f)-maxn}' if len(f)>maxn else '')
w("## 3. A: 全コピーが同一 (そのまま共通化できる)\n")
w("| 関数 | ファイル数 | 行数 | 出現ファイル |\n|---|---:|---:|---|")
for r in A: w(f"| `{r['name']}` | {r['files']} | {r['maxlines']} | {lst(r,4)} |")
w("\n## 4. B: 2〜3種類の版がある\n")
w("版ごとに、その版を持つファイルと最終更新日を示す。最新の更新日の版が統合の第一候補。\n")
def variants(r):
    g=collections.defaultdict(list)
    for p,h,l in r['vlist']: g[h].append((p,l))
    out=[]
    for h,items in sorted(g.items(),key=lambda kv:-len(kv[1])):
        ps=sorted(set(p for p,_ in items))
        newest=max(date(p) for p in ps)
        out.append((h,ps,items[0][1],newest))
    return out
for r in B:
    w(f"### `{r['name']}` ({r['files']}ファイル / {r['variants']}種類)")
    for h,ps,l,nw in variants(r):
        w(f"- 版`{h}` {l}行 / {len(ps)}ファイル / 最新更新 {nw}: "+', '.join(f'`{p}`' for p in ps[:5])+(f' ほか{len(ps)-5}' if len(ps)>5 else ''))
    w("")
w("## 5. C: 4種類以上の版がある\n")
w("| 関数 | ファイル数 | 版の数 | 最大行数 | 備考 |\n|---|---:|---:|---:|---|")
for r in C:
    note='シグネチャも不一致' if r['sigs']>1 else '引数は同じ'
    w(f"| `{r['name']}` | {r['files']} | {r['variants']} | {r['maxlines']} | {note} |")
w("\n## 6. 完全に同一のファイル (7組)\n")
w("ファイルごと同一なので、旧版の位置を残したまま片方を共通化先への参照に置き換えられる。\n\n- `ECP/mkbase2.h` = `FR/mkbase2.h`\n- `FR/hermite.c` = `rest_of_me/mp-x.c`\n- `FR/bbgs_decode.c` = `yobi/bbgs_decode.c`\n- `sakusaku.c` = `yobi/sakusaku.c`\n- `FR/myu.c` = `SV/miura.c`\n- `ag_frvote_external_api/koda.c` = `ag_frvote_external_api/reelmuller.c`\n- `FR/sweet.c` = `yobi/aha.c`\n")
open('unified/duplicate_functions_report.md','w').write('\n'.join(o))
print(len(A),len(B),len(C)); print('\n'.join(o[:0]))
