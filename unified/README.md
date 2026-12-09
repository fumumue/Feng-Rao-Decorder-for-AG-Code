# unified/ — 重複関数を共通化した版

ブランチ `consolidate-common-functions` で追加したディレクトリです。**既存のファイルは1行も変更していません**(旧版はそれぞれ元の場所に残っています)。ここにあるのは、旧版から重複関数を取り除いて共通ファイルを `#include` する形にした「新版」です。

## 何をしたか

- 複数のファイルに**まったく同じ形で**コピーされていた関数 **267個** を、`unified/common/common_a.h` の1か所にまとめた。
- その関数を持っていた **51個** のプログラムを `unified/<元のフォルダ>/<元のファイル名>` として書き直した(元のフォルダ構成を保ってある)。
- 行数は 127,511 行 → 93,637 行(共通ファイル 7,692 行を足すと 101,329 行)で、約 26,182 行減った。

## 仕組み

関数が元あった場所を、次の2行に置き換えている。

```c
#define COMMON_FN_hull
#include "../common/common_a.h"
```

`common_a.h` には各関数が `#ifdef COMMON_FN_<関数名>` で囲まれて入っていて、`#define` した関数だけがその位置に展開される(インクルードガードは意図的に無し)。**関数の位置も順番も元のままなので、前方宣言やマクロの定義順に影響しない**のが利点。`static` 関数もそのまま使える。

## 正しさの確認

変換した全ファイルについて、`gcc -E -P -fopenmp` の前処理結果(空白を無視)が**元のファイルと完全に一致する**ことを確認した。つまりコンパイラに渡る内容は旧版と同一で、動作は変わらない。代表的な数本(`unified_codes.c`, `noizy.c`, `uh_newton.c`, `frvote.c`, `keri2.c`)は `-fsyntax-only` でも通ることを確認済み。実行時の動作テストまではしていない。

途中で、比較のときに文字列リテラルの中身を無視してしまい、`%-24s` と `%-22s` のように書式だけが違う関数を同一とみなす問題があった。前処理の一致検証で見つかったので、比較方法を直してやり直している。

## 変換しなかったもの

- **関数の版が4種類以上あるもの(C: 33個)**: 版の違いが仕様の違いかバグ修正か判断が要るため、手を付けていない。一覧は [duplicate_functions_report.md](duplicate_functions_report.md) の5節。`gf_init`(15種類)、`nullspace`(12種類)、`enumerate_points`(10種類)などが該当する。
- **関数の版が2〜3種類あるもの(B)**: 下の「第2段階」で、新しい版に揃えられたものだけ移行した。
- `main`: 70ファイルにあるが、プログラムごとに別物。
- `FR/fr_clode.c`, `ag_frvote_external_api/external_caller.c`, `rest_of_me/mp.c`, `rest_of_me/vmp.c`: 元のファイル単体では前処理が通らない(ヘッダ不足など)ため対象外。
- `rest_of_me/mp-origin.c`, `yobi/mp-origin.c`: `__FILE__` / `__LINE__` を出力する箇所があり、ファイルの場所が変わると出力が変わるので、厳密な一致が確認できず対象外にした。
- `bbgs_newton_release/`: 別の配布物なので対象外。

## 内容が完全に同じファイル(旧版のまま残してある)

次の組は中身がまったく同じなので、`unified/` には片方だけ作ってある(左が作った方)。

- `FR/myu.c` = `SV/miura.c`
- `ag_frvote_external_api/koda.c` = `ag_frvote_external_api/reelmuller.c`
- `FR/hermite.c` = `rest_of_me/mp-x.c`
- `FR/sweet.c` = `yobi/aha.c`
- `FR/bbgs_decode.c` = `yobi/bbgs_decode.c`
- `sakusaku.c` = `yobi/sakusaku.c`

ただし `ECP/mkbase2.h` と `FR/mkbase2.h` のようなヘッダは、各フォルダでそのままコピーしてある。

## 変換したファイルの一覧

| ファイル | 共通化した関数の数 | 行数(旧→新) |
|---|---:|---:|
| `ECP/ag_cab.c` | 2 | 581 → 560 |
| `ECP/bala.c` | 23 | 3,303 → 2,425 |
| `ECP/bbcs_ecp.c` | 81 | 5,977 → 4,274 |
| `ECP/bbgs2.c` | 7 | 1,707 → 1,652 |
| `ECP/bbgs_ecp.c` | 17 | 2,703 → 2,134 |
| `ECP/binary_ag.c` | 23 | 3,401 → 2,523 |
| `ECP/divclass.c` | 18 | 1,584 → 1,398 |
| `ECP/equ.c` | 18 | 1,004 → 819 |
| `ECP/high_way_star.c` | 7 | 1,375 → 1,323 |
| `ECP/multi.c` | 5 | 807 → 763 |
| `ECP/space.c` | 17 | 2,829 → 2,260 |
| `ECP/v2.c` | 2 | 679 → 651 |
| `FR/aaa.c` | 29 | 1,652 → 1,344 |
| `FR/ag_decoder.c` | 16 | 872 → 758 |
| `FR/aha.c` | 6 | 197 → 201 |
| `FR/bbgs_basic.c` | 6 | 462 → 425 |
| `FR/bbgs_decode.c` | 29 | 1,647 → 1,339 |
| `FR/bbgs_dinamo.c` | 6 | 643 → 613 |
| `FR/bbgs_toric.c` | 9 | 735 → 704 |
| `FR/bbsg_decode.c` | 29 | 1,726 → 1,418 |
| `FR/feng_laox.c` | 5 | 918 → 881 |
| `FR/fr71.c` | 6 | 1,026 → 1,009 |
| `FR/fr_gpt.c` | 49 | 4,072 → 3,291 |
| `FR/frvote.c` | 49 | 3,885 → 3,110 |
| `FR/msm.c` | 16 | 849 → 735 |
| `FR/multi.c` | 10 | 381 → 360 |
| `FR/myu.c` | 8 | 556 → 503 |
| `FR/newest_fr.c` | 49 | 3,953 → 3,172 |
| `FR/over.c` | 29 | 1,662 → 1,354 |
| `FR/q512.c` | 47 | 3,558 → 2,792 |
| `FR/q8.c` | 49 | 3,707 → 2,932 |
| `FR/sakatax.c` | 6 | 1,156 → 1,103 |
| `FR/suzuki.c` | 5 | 815 → 778 |
| `FR/sweet.c` | 29 | 1,692 → 1,384 |
| `FR/synd.c` | 5 | 344 → 343 |
| `FR/uh.c` | 29 | 2,760 → 2,223 |
| `FR/uh_newton.c` | 32 | 3,072 → 2,411 |
| `FR/vote.c` | 7 | 1,482 → 1,436 |
| `FR/vote_fast.c` | 7 | 1,582 → 1,536 |
| `FR/vx.c` | 10 | 898 → 845 |
| `FR/zin.c` | 4 | 406 → 393 |
| `SV/forney.c` | 8 | 725 → 672 |
| `ag_frvote_external_api/et.c` | 54 | 2,009 → 851 |
| `ag_frvote_external_api/fr_simd.c` | 92 | 6,930 → 4,124 |
| `ag_frvote_external_api/noizy.c` | 107 | 7,693 → 4,476 |
| `ag_frvote_external_api/noizy3.c` | 107 | 7,849 → 4,632 |
| `ag_frvote_external_api/unified_codes.c` | 161 | 10,214 → 5,839 |
| `ag_frvote_external_api/value.c` | 81 | 5,839 → 4,136 |
| `keri.c` | 82 | 6,129 → 4,258 |
| `keri2.c` | 92 | 6,871 → 4,065 |
| `yobi/core.c` | 18 | 594 → 409 |

## 共通化した関数

`ag_frvote_decode`, `alloc_coefm`, `altc_alloc`, `altc_build`, `altc_decode_bm`, `altc_decode_goppa`, `altc_encode`, `any_newton_place`, `b2_insert`, `b2_reduce`, `bases`, `basis_L`, `basis_syndrome`, `basis_value_at`, `bbgs_equation`, `bc_decode`, `bc_encode`, `bc_from_alt`, `bc_golay`, `bc_had`, `bc_parse`, `bc_rm`, `bm`, `build_mk_basis`, `build_omega_buckets`, `cdiv_`, `check_locator_zeros`, `choose_h`, `cls_name`, `cmp_entry`, `code_subset`, `codegen_init_fast`, `codegen_init_slow`, `codes_equal`, `coef_at`, `common_setup`, `common_zeros`, `compute_sigma`, `compute_syndrome_slow`, `count_basis_upto`, `curve_degree`, `cv_load`, `cv_normalize`, `cv_search`, `cv_store`, `cv_subst`, `cv_swap`, `cv_trial`, `cv_xmonic`, `dfr_of`, `die`, `dim_intersection`, `div_diff`, `div_inf`, `dotv`, `ech_contains`, `ech_copy`, `ech_free`, `ech_init`, `ech_insert`, `ech_reduce`, `egcd`, `eval_curve`, `eval_mon`, `evaluate`, `ext_known_b`, `fdiv_`, `fht_decode`, `find_curve`, `flag`, `floordiv`, `fr_apply`, `fr_extract_simd`, `fr_get`, `fr_locator_is_minimal`, `fr_nib_tables`, `fr_run_group`, `fr_set`, `free_coefm`, `free_pivot_rows`, `frv_build_sparse`, `frv_build_vote_convolutions`, `frv_known_syndromes_nonzero`, `frv_mod_pow`, `frv_ntt`, `fwht`, `gab_decode`, `gab_encode`, `gab_message`, `gab_new`, `gauss`, `gcdi`, `generate_bbgs_curve`, `get_characteristic`, `gf_add`, `gf_neg`, `gf_new`, `gf_sub`, `gfrob`, `gol_rem`, `golay_table`, `grand_nz`, `grs_decode`, `grs_encode`, `grs_message`, `grs_new`, `has_point`, `hibit`, `hull`, `in_tab`, `init_field`, `inv`, `inv2`, `is_principal`, `jrange`, `k_inv`, `k_mul`, `k_mul_acc`, `k_pow_u64`, `k_setup`, `k_zero`, `kidx`, `kotter_eval_derivative`, `kotter_mu`, `kotter_nf`, `kotter_partial_curve`, `kotter_prepare_module`, `kotter_rho`, `kotter_syndrome`, `kotter_toggle_poly`, `kpoly_from_dense`, `lex`, `locator_zeros`, `log2_binom`, `mLT`, `make_alt`, `make_bbgs_curve`, `make_bch`, `max_deg`, `mdel`, `mdivLT`, `mem_check`, `mk_basis`, `mon_index`, `mono_eval`, `mono_eval_row`, `monomial_value`, `monval`, `more`, `mterml`, `mtermul`, `my_log2`, `nb_fdiv`, `nb_upto`, `newton_basis`, `noize_decode`, `nullspace_gf`, `obase`, `oinv`, `otrace`, `packed_log_bytes`, `packed_log_get`, `packed_log_set`, `param`, `parse_list`, `parse_uint`, `pderiv`, `pdiv_exact`, `pdivides`, `pdivmod`, `pe`, `pgcd`, `pick`, `pirreducible`, `place_series`, `plane_decoding_radius`, `plane_enumerate`, `plane_eval_basis`, `plane_eval_poly`, `plane_make_basis_term`, `plane_print_basis`, `plane_print_point`, `pmod`, `pmonic`, `poly_ext_known`, `poly_ext_known_sparse`, `poly_finalize`, `poly_nonzero`, `poly_nonzero_sparse`, `poly_prepare`, `poly_selfcheck`, `poly_setup_impl`, `poly_syndromes`, `poly_xdisc`, `pow_u64`, `pp_at`, `pp_cmp`, `pp_shift`, `print_bits`, `print_error_vector`, `print_fr_locator_equations`, `print_ilist`, `print_list`, `print_locator_polys`, `print_point`, `print_poly_basis`, `print_syndromes`, `psqr_mod`, `q_power`, `random_codeword_fast`, `random_codeword_slow`, `rank`, `rank_error`, `rank_weight`, `resolve_and_store`, `resolve_and_store_fr_forney`, `resolve_by_forney_functions`, `resolve_by_kotter`, `right_inverse`, `rm_decode`, `rs_free`, `rs_init`, `run_bincode`, `run_concat`, `run_grs`, `run_rank`, `s_inv`, `s_mul`, `s_pow`, `schur_dim`, `semigroup_echelon`, `setup_reserved`, `show_error_values`, `single_inf_weights`, `solve_L_laurent`, `solve_rows`, `sort_ints`, `stab_init`, `stat_add`, `stat_print`, `suzuki_decoding_radius`, `suzuki_eval_basis`, `suzuki_make_basis_term`, `suzuki_print_basis`, `suzuki_print_point`, `suzuki_run`, `syn_free`, `syn_prepare`, `synd_fast`, `synd_fast2`, `syndrome`, `sz_build_basis`, `sz_charpoly`, `sz_count_upto`, `sz_decode`, `sz_enumerate`, `sz_free_all`, `sz_mat_inverse`, `term`, `test`, `total_time`, `trace2`, `vaxpy_b`, `vec_diff`, `vmul_b`, `vnew`, `xdisc_b`


## 使い方

`unified/` の中のファイルは、元のファイルと同じ手順でそのままビルドできる(例: `cd unified/ag_frvote_external_api && gcc -O2 -fopenmp unified_codes.c -o unified_codes -lm`)。`common/common_a.h` は相対パスで読まれるので、`unified/` ごと動かすこと。

## 再生成・検証用スクリプト (`unified/tools/`)

- `dup_scan.py`: 重複関数を洗い出し、版の数を数える
- `make_report.py`: その結果から `duplicate_functions_report.md` を作る
- `refactor.py`: 変換を行い、前処理結果が元と一致するか検証する(一致しなかったファイルは出力しない)。リポジトリ直下で実行する

- `migrate_newest.py` / `final_check.py` / `cparse.py`: 第2段階(最新版への差し替えと検証)に使ったもの。作業時のパス(`/home/claude`, `/tmp/mig`)が書き込んであるので、使うときは書き換えること

## 今後の候補

1. 見送った関数(上の表)は、どの版が正しいかを決めてから統合する
2. GF演算(`gf_init`, `gf_mul`, `gf_inv`, `gf_pow`)・乱数・時間計測の共通ヘッダ化
3. 同じ処理の復号器本体(`feng_rao_reduce`, `decode_fr`, `bms_run`, `vote_position`)の整理は、版の違いの意味を確認してから

## 第2段階: 版が複数ある関数を新しい版に揃えた (`common/common_b.h`)

版が2〜3種類ある関数(B)を、**更新日(最後にコミットされた日時)が最も新しいファイルの版**に揃えた。同じ日時の場合は、その版を持つファイルが多い方を選んだ。

古い版を新しい版に差し替えると動作が変わることがあるので、**ファイルごとに差し替えてビルド・実行し、元の原本と出力が同じだったものだけ採用**した。出力が変わる、またはビルドできない関数は、そのファイルに元の版を残してある(`common_a.h` / `common_b.h` には入れていない)。

- 新しい版を `common_b.h` に入れた関数: **31個**(2,269行)
- 差し替えた箇所: **77件 / 28ファイル**
- 動作が変わるため見送った箇所: **162件**
- 変更していないファイル: 動作確認の基準にできなかった 9 本と、差し替え対象が無かった/全て見送りだったファイル

### 検証の方法と限界

- 検証は「**引数なしの既定の設定で、旧版(原本)と新版の出力が同じか**」で行った。実行は1スレッド、1回10秒まで。10秒で終わらないものは、出力できた先頭部分を比べた。
- 乱数で毎回変わる行(`f_NNN = ...`, `distinct roots`)と時間の表示は除いて比べた。
- 第1段階(`common_a.h`)のように前処理結果が完全に一致するという保証ではない。**既定の設定で通らない処理(オプション指定時など)が変わっている可能性は残る**。気になる箇所は、レポートの4節で旧版と新版の違いを見てほしい。
- 動作確認の基準にできなかった次の9本は、変更していない: `ECP/ag_cab.c`, `FR/bbgs_basic.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/fr_gpt.c`, `FR/newest_fr.c`, `FR/over.c`, `FR/vote.c`, `FR/vote_fast.c`(エラーで即終了する、出力が少ない、乱数で出力が毎回変わる、のいずれか)。

### 新しい版を採用した関数と、その元のファイル

| 関数 | 新しい版の元ファイル |
|---|---|
| `basis_count` | `ECP/bbgs2.c` |
| `basis_xmax` | `ECP/bbgs2.c` |
| `bms2_syndrome_check` | `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか3 |
| `build_ab_basis` | `ECP/bbgs2.c` |
| `build_basis_from_list` | `ECP/bbgs2.c`, `ECP/high_way_star.c` |
| `build_h_basis` | `ECP/bbgs2.c` |
| `build_monomial_basis` | `ECP/bbgs2.c`, `ECP/high_way_star.c` |
| `code_from_div` | `ECP/divclass.c`, `yobi/core.c` |
| `code_init` | `SV/miura.c` |
| `codegen_free` | `ECP/bbgs2.c`, `ECP/bbgs_ecp.c`, `ECP/high_way_star.c` ほか1 |
| `codegen_init` | `ECP/bbgs2.c`, `ECP/high_way_star.c` |
| `compute_syndrome` | `ECP/bbgs2.c`, `ECP/high_way_star.c` |
| `decode_common_value_positions` | `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか3 |
| `eval_space` | `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` |
| `fr_axpy` | `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` |
| `fr_axpyp` | `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` |
| `gcd_int` | `SV/forney.c`, `SV/miura.c`, `ag_frvote_external_api/genus.c` |
| `gf_mul_slow` | `ECP/bbgs2.c`, `ECP/high_way_star.c` |
| `limit_Mmax` | `ECP/bbcs_ecp.c`, `FR/fr_gpt.c`, `FR/frvote.c` ほか10 |
| `mem_limit_bytes` | `FR/aha.c`, `FR/bbgs_toric.c`, `FR/fr71.c` ほか2 |
| `mk_count` | `ECP/bbgs2.c`, `ECP/high_way_star.c` |
| `noize_run` | `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` |
| `print_locator_basis` | `FR/multi.c` |
| `ptrim` | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbsg_decode.c` ほか17 |
| `report_fr_locator_zero_counts` | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `rr_space` | `ECP/divclass.c`, `ECP/equ.c`, `yobi/core.c` |
| `rs_add` | `ECP/bbgs2.c`, `ECP/high_way_star.c` |
| `syndrome_extend` | `FR/aha.c`, `FR/bbgs_toric.c`, `FR/multi.c` ほか1 |
| `syndrome_table` | `FR/aha.c`, `FR/bbgs_toric.c`, `FR/multi.c` ほか1 |
| `values_from_syndrome` | `FR/aha.c`, `FR/bbgs_toric.c`, `FR/multi.c` ほか1 |
| `verify` | `ECP/bbcs_ecp.c`, `FR/fr_gpt.c`, `FR/frvote.c` ほか12 |

### 差し替えたファイル

| ファイル | 差し替えた関数 |
|---|---|
| `ECP/bala.c` | `gcd_int`, `gf_mul_slow`, `rs_add`, `build_basis_from_list`, `build_monomial_basis`, `mk_count`, `codegen_free`, `codegen_init`, `compute_syndrome` |
| `ECP/bbcs_ecp.c` | `eval_space`, `decode_common_value_positions`, `bms2_syndrome_check` |
| `ECP/bbgs_ecp.c` | `gcd_int`, `gf_mul_slow`, `rs_add`, `build_basis_from_list`, `build_monomial_basis`, `mk_count`, `codegen_init`, `compute_syndrome` |
| `ECP/binary_ag.c` | `gcd_int`, `gf_mul_slow`, `rs_add`, `build_basis_from_list`, `build_monomial_basis`, `mk_count`, `codegen_free`, `codegen_init`, `compute_syndrome` |
| `ECP/equ.c` | `code_from_div` |
| `ECP/high_way_star.c` | `basis_count`, `build_ab_basis`, `basis_xmax`, `build_h_basis` |
| `ECP/multi.c` | `rr_space` |
| `ECP/space.c` | `gcd_int`, `gf_mul_slow`, `rs_add`, `build_basis_from_list`, `build_monomial_basis`, `mk_count`, `codegen_init`, `compute_syndrome` |
| `FR/aaa.c` | `eval_space`, `verify` |
| `FR/bbgs_toric.c` | `print_locator_basis` |
| `FR/fr71.c` | `syndrome_table`, `syndrome_extend`, `values_from_syndrome` |
| `FR/frvote.c` | `eval_space` |
| `FR/q512.c` | `eval_space` |
| `FR/q8.c` | `eval_space` |
| `FR/sweet.c` | `eval_space`, `verify` |
| `FR/synd.c` | `mem_limit_bytes` |
| `FR/uh.c` | `eval_space` |
| `FR/uh_newton.c` | `eval_space`, `limit_Mmax` |
| `FR/vx.c` | `print_locator_basis` |
| `SV/forney.c` | `code_init` |
| `ag_frvote_external_api/et.c` | `ptrim` |
| `ag_frvote_external_api/fr_simd.c` | `eval_space`, `report_fr_locator_zero_counts` |
| `ag_frvote_external_api/noizy.c` | `eval_space`, `fr_axpyp`, `fr_axpy`, `noize_run` |
| `ag_frvote_external_api/noizy3.c` | `fr_axpyp`, `fr_axpy` |
| `ag_frvote_external_api/unified_codes.c` | `fr_axpyp`, `fr_axpy`, `ptrim` |
| `ag_frvote_external_api/value.c` | `eval_space`, `decode_common_value_positions`, `bms2_syndrome_check` |
| `keri.c` | `eval_space` |
| `keri2.c` | `eval_space` |

### 見送った関数(出力が変わる/ビルドできない)

新しい版に替えると結果が変わるので、版ごとに意味が違うと思われるもの。**統合するなら、どの版が正しいかを決めてから**になる。

| 関数 | 見送ったファイル数 |
|---|---:|
| `build_edges` | 12 |
| `split_edge` | 12 |
| `solve_L` | 9 |
| `bms_cleanup` | 8 |
| `ne_inf_orbits` | 7 |
| `build_dual` | 7 |
| `true_syndrome` | 7 |
| `make_errors` | 7 |
| `rng_next` | 6 |
| `basis_count` | 4 |
| `build_ab_basis` | 4 |
| `basis_xmax` | 4 |
| `ext_known` | 4 |
| `set_received` | 4 |
| `mat_inverse` | 4 |
| `charpoly` | 4 |
| `print_limits` | 4 |
| `inH` | 3 |
| `poly_build` | 3 |
| `poly_eval` | 3 |
| `init_dual_logs` | 3 |
| `peval` | 3 |
| `fr_detect_simd` | 3 |
| `print_locator` | 2 |
| `print_error_comparison` | 2 |
| `feng_rao_reduce2` | 2 |
| `code_free` | 2 |
| `Tp` | 2 |
| `syndrome_table` | 2 |
| `syndrome_extend` | 2 |
| `binary_rank` | 1 |
| `divisor_degree` | 1 |
| `print_monomial` | 1 |
| `show_locator` | 1 |
| `print_poly` | 1 |
| `build_locator` | 1 |
| `plane_parse_equation` | 1 |
| `init_semigroup` | 1 |
| `vec_new` | 1 |
| `disc` | 1 |
| `vec_mul` | 1 |
| `vec_axpy` | 1 |
| `verify` | 1 |
| `print_times` | 1 |
| `values_from_syndrome` | 1 |
| `pcopy` | 1 |
| `pmul` | 1 |
| `padd` | 1 |
| `alt_decode` | 1 |
| `goppa_syndrome` | 1 |
| `make_goppa` | 1 |
| `run_product` | 1 |
| `codes_run` | 1 |

`rng_next` のように乱数生成器が違うものは、版を揃えると乱数列が変わって結果が変わる。`build_edges` / `split_edge` / `solve_L` / `build_dual` などは、ニュートン多角形版と旧版で処理そのものが違う可能性が高い。

## 第3段階: `rand()` / `srand()` を csprng に置き換えた (`common/csprng.h`)

`rand()` と `srand()` を、256ビットのシードで決まる暗号論的乱数生成器(ChaCha20、fast key erasure)に置き換えた。対象は `unified/` の新版だけで、**旧版(元の場所のファイル)は変更していない**。

- 置き換えた箇所: **66か所 / 29ファイル**(`rand()` 38、`srand(seed)` 26、`srand(clock())` 2)。`common/common_b.h` の関数1つ(`noize_run`)も含む。
- `unified/` に `rand(` / `srand(` は残っていない(`csprng.h` の説明コメントを除く)。

| 元 | 置き換え後 | 意味 |
|---|---|---|
| `rand()` | `csp_rand()` | 0〜0x7fffffff の値を返す(`rand() % N` の形はそのまま使える) |
| `srand(seed)` | `csp_srand(seed)` | 下の「シード」を参照 |
| `srand(clock())` | `csp_srand_auto()` | 時刻ではなく OS の乱数でシードする |

### シード

- **256ビットのシードは環境変数 `CSPRNG_SEED`(16進数64文字)で指定する**: `CSPRNG_SEED=000102...1f ./program`。指定があれば、プログラムの `seed` よりそれが優先される。書式が不正なら、エラーを出して終了する(終了コード2)。
- `CSPRNG_SEED` が無く、プログラムが `seed` を与えている場合: その32ビットの値から決まる列になる。**実行ごとに同じ列になる(再現実験用)が、安全性は32ビット分しかない**。
- `CSPRNG_SEED` が無く、`srand(clock())` だった場合(`srand` を呼ばずに `csp_rand()` を使う新版のファイルは無い): **OS の乱数でシードされ、実行ごとに違う列になる**。


### 確認したこと・できていないこと

- **乱数の列が変わるので、旧版と出力が一致しなくなる**(同じ `seed` を指定しても、誤り位置や曲線の係数が旧版と違う)。第1段階・第2段階のような出力の一致は、乱数を使うプログラムでは成り立たない。
- 全51本をビルドして実行し、置き換え前(第2段階の状態)と比べた。乱数を使わない22本は出力が一致した。乱数を使う28本のうち、復号の成否を表す行(`OK` / `FAIL` など)が一致したのは25本で、残り3本(`FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/over.c`)は成否の行が出ないため、この方法では確認できていない。
- 同じシードで同じ出力になること、シードを変えると出力が変わること、`CSPRNG_SEED` の書式エラーで終了することを確認した。
- `FR/bbsg_decode.c` は、元の原本でも実行のたびに落ちたり落ちなかったりする(セグメンテーション違反)。この置き換えとは関係ない。
- `rand() % N` の形は、`N` が小さければ偏りはごく小さいが、完全に一様ではない。鍵の生成に使うなら `csprng_below()` を使うこと。
- `csprng.h` 自体は、ChaCha20 の既知値(RFC 8439)と一致することを確認している。実行したのは Linux だけ。

### 置き換えていないもの

`rand()` 以外の自前の乱数関数(xorshift の `rnd()`、`rng_next` など)は、そのまま残してある。これらを持つ新版は 42 本ある。同じ csprng に揃えるかどうかは、必要なら別途やる。

再実行用のスクリプトは `unified/tools/replace_rand.py`(作業時のパスが書き込んである)。
