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

- **関数の版が複数あるもの(B: 110個 / C: 33個)**: 版の違いが仕様の違いかバグ修正か判断が要るため、手を付けていない。一覧は [duplicate_functions_report.md](duplicate_functions_report.md) の4・5節。`gf_init`(15種類)、`nullspace`(12種類)、`enumerate_points`(10種類)などが該当する。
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

## 今後の候補

1. B(2〜3種類)の関数: 更新日が新しい版を基準に、差分を確認して統合する
2. GF演算(`gf_init`, `gf_mul`, `gf_inv`, `gf_pow`)・乱数・時間計測の共通ヘッダ化
3. 同じ処理の復号器本体(`feng_rao_reduce`, `decode_fr`, `bms_run`, `vote_position`)の整理は、版の違いの意味を確認してから
