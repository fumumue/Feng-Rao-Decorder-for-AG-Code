# 重複関数レポート (Feng-Rao-Decorder-for-AG-Code)

対象: `.c` / `.h` のうち、中身が完全に同一のファイルは1本として数えた76ファイル。コメントと空白を除いた関数本体を比較。`main` は70ファイルにあり当然別物なので除外。

## 1. 概要

| 区分 | 意味 | 関数数 |
|---|---|---|
| A | 全コピーの本体が同一 | 297 |
| B | 2〜3種類の版がある | 110 |
| C | 4種類以上の版がある | 33 |

- **A はそのまま共通ヘッダに移せる**(安全に1つにできる)。
- **B は版の差分を見て、1つに統合するか引数で切り替えるか決める**。
- **C は枝分かれが大きい**。曲線ごと・符号ごとの専用版の可能性が高く、無理に統合しない候補も含む。

## 2. 共通化の提案順

1. A のうち行数×ファイル数が大きいもの(`newton_basis`, `semigroup_echelon`, `sz_decode`, `poly_setup_impl` など)
2. GF演算・乱数・時間計測の基本部品(`gf_init`, `gf_mul`, `gf_inv`, `gf_pow`, `rnd`, `now`)
3. B の線形代数部品(`nullspace`, `eval_space`, `build_dual`, `solve_L`)
4. 復号器本体(`feng_rao_reduce`, `decode_fr`, `bms_run`, `vote_position` など)は最後。版の違いが仕様の違いかバグ修正かを確認してから

## 3. A: 全コピーが同一 (そのまま共通化できる)

| 関数 | ファイル数 | 行数 | 出現ファイル |
|---|---:|---:|---|
| `newton_basis` | 14 | 111 | `ECP/bbcs_ecp.c`, `FR/fr_gpt.c`, `FR/frvote.c`, `FR/newest_fr.c` ほか10 |
| `sz_decode` | 5 | 290 | `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` ほか1 |
| `poly_setup_impl` | 5 | 281 | `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` ほか1 |
| `semigroup_echelon` | 20 | 68 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c` ほか16 |
| `nullspace_gf` | 20 | 66 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c` ほか16 |
| `right_inverse` | 20 | 60 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c` ほか16 |
| `resolve_by_kotter` | 8 | 149 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `resolve_by_forney_functions` | 8 | 148 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `kotter_prepare_module` | 8 | 144 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `compute_sigma` | 20 | 57 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c` ほか16 |
| `solve_L_laurent` | 6 | 159 | `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` ほか2 |
| `place_series` | 20 | 41 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c` ほか16 |
| `hull` | 20 | 32 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c` ほか16 |
| `s_pow` | 20 | 26 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c` ほか16 |
| `suzuki_run` | 5 | 103 | `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` ほか1 |
| `s_mul` | 20 | 25 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c` ほか16 |
| `kotter_eval_derivative` | 8 | 56 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `k_mul_acc` | 20 | 22 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c` ほか16 |
| `k_pow_u64` | 20 | 21 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c` ほか16 |
| `sz_build_basis` | 5 | 76 | `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` ほか1 |
| `mkmf` | 2 | 189 | `rest_of_me/mp.c`, `rest_of_me/vmp.c` |
| `sz_charpoly` | 5 | 70 | `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` ほか1 |
| `frv_build_vote_convolutions` | 8 | 43 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `check_locator_zeros` | 4 | 82 | `ECP/bala.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c`, `ECP/space.c` |
| `generate_bbgs_curve` | 4 | 82 | `ECP/bala.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c`, `ECP/space.c` |
| `pmod` | 20 | 16 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c` ほか16 |
| `s_inv` | 20 | 16 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c` ほか16 |
| `codegen_init_fast` | 2 | 156 | `ECP/bala.c`, `ECP/binary_ag.c` |
| `frv_ntt` | 8 | 39 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `syn_prepare` | 4 | 71 | `ECP/bala.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c`, `ECP/space.c` |
| `frv_build_sparse` | 8 | 35 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `gauss` | 4 | 69 | `rest_of_me/mp-origin.c`, `rest_of_me/mp.c`, `rest_of_me/vmp.c`, `yobi/mp-origin.c` |
| `resolve_and_store_fr_forney` | 8 | 33 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `pdiv_exact` | 20 | 13 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c` ほか16 |
| `fr_extract_simd` | 3 | 85 | `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` |
| `dfr_of` | 20 | 12 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c` ほか16 |
| `show_error_values` | 8 | 30 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `sz_enumerate` | 5 | 48 | `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` ほか1 |
| `sz_mat_inverse` | 5 | 48 | `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` ほか1 |
| `make_bbgs_curve` | 4 | 59 | `ECP/bala.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c`, `ECP/space.c` |
| `kotter_nf` | 8 | 29 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `cv_search` | 3 | 77 | `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` |
| `egcd` | 20 | 11 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c` ほか16 |
| `print_locator_polys` | 4 | 54 | `ECP/bala.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c`, `ECP/space.c` |
| `rank` | 4 | 54 | `rest_of_me/mp-origin.c`, `rest_of_me/mp.c`, `rest_of_me/vmp.c`, `yobi/mp-origin.c` |
| `poly_ext_known` | 13 | 16 | `ECP/bbcs_ecp.c`, `FR/fr_gpt.c`, `FR/frvote.c`, `FR/newest_fr.c` ほか9 |
| `gcdi` | 20 | 10 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c` ほか16 |
| `pdivides` | 20 | 10 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c` ほか16 |
| `count_basis_upto` | 28 | 7 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/ag_decoder.c`, `FR/bbgs_decode.c` ほか24 |
| `alloc_coefm` | 8 | 24 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `mono_eval_row` | 8 | 23 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `print_fr_locator_equations` | 8 | 23 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `poly_selfcheck` | 13 | 14 | `ECP/bbcs_ecp.c`, `FR/fr_gpt.c`, `FR/frvote.c`, `FR/newest_fr.c` ほか9 |
| `build_omega_buckets` | 12 | 15 | `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/fr_gpt.c` ほか8 |
| `common_zeros` | 4 | 44 | `ECP/bala.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c`, `ECP/space.c` |
| `gab_decode` | 2 | 84 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `mono_eval` | 14 | 12 | `ECP/bbcs_ecp.c`, `FR/fr_gpt.c`, `FR/frvote.c`, `FR/newest_fr.c` ほか10 |
| `k_setup` | 20 | 8 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c` ほか16 |
| `synd_fast` | 12 | 13 | `ECP/bbcs_ecp.c`, `FR/fr_gpt.c`, `FR/frvote.c`, `FR/newest_fr.c` ほか8 |
| `ag_frvote_decode` | 5 | 29 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/value.c`, `keri.c` ほか1 |
| `kpoly_from_dense` | 8 | 18 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `rs_init` | 6 | 24 | `ECP/bala.c`, `ECP/bbgs2.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c` ほか2 |
| `dotv` | 20 | 7 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c` ほか16 |
| `k_inv` | 20 | 7 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c` ほか16 |
| `run_concat` | 2 | 70 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `kotter_mu` | 8 | 17 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `kotter_syndrome` | 8 | 17 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `poly_ext_known_sparse` | 8 | 17 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `cv_trial` | 3 | 45 | `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` |
| `run_bincode` | 2 | 67 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `run_grs` | 2 | 66 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `vmul_b` | 13 | 10 | `ECP/bbcs_ecp.c`, `FR/fr_gpt.c`, `FR/frvote.c`, `FR/newest_fr.c` ほか9 |
| `cv_subst` | 3 | 42 | `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` |
| `fr_run_group` | 3 | 42 | `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` |
| `coef_at` | 20 | 6 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c` ほか16 |
| `k_zero` | 20 | 6 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c` ほか16 |
| `mdivLT` | 4 | 30 | `rest_of_me/mp-origin.c`, `rest_of_me/mp.c`, `rest_of_me/vmp.c`, `yobi/mp-origin.c` |
| `pmonic` | 20 | 6 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c` ほか16 |
| `random_codeword_fast` | 2 | 60 | `ECP/bala.c`, `ECP/binary_ag.c` |
| `altc_build` | 2 | 59 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `vaxpy_b` | 13 | 9 | `ECP/bbcs_ecp.c`, `FR/fr_gpt.c`, `FR/frvote.c`, `FR/newest_fr.c` ほか9 |
| `vnew` | 13 | 9 | `ECP/bbcs_ecp.c`, `FR/fr_gpt.c`, `FR/frvote.c`, `FR/newest_fr.c` ほか9 |
| `omul` | 2 | 58 | `rest_of_me/mp.c`, `rest_of_me/vmp.c` |
| `free_pivot_rows` | 8 | 14 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `param` | 4 | 28 | `rest_of_me/mp-origin.c`, `rest_of_me/mp.c`, `rest_of_me/vmp.c`, `yobi/mp-origin.c` |
| `print_list` | 7 | 16 | `FR/ag_decoder.c`, `FR/feng_laox.c`, `FR/msm.c`, `FR/sakatax.c` ほか3 |
| `altc_decode_goppa` | 2 | 55 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `bc_rm` | 2 | 54 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `get_characteristic` | 4 | 27 | `ECP/bala.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c`, `ECP/space.c` |
| `mLT` | 4 | 27 | `rest_of_me/mp-origin.c`, `rest_of_me/mp.c`, `rest_of_me/vmp.c`, `yobi/mp-origin.c` |
| `mk2_init` | 2 | 53 | `ECP/bbgs2.c`, `ECP/mkbase2.h` |
| `oadd` | 2 | 53 | `rest_of_me/mp.c`, `rest_of_me/vmp.c` |
| `cv_normalize` | 3 | 35 | `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` |
| `basis_syndrome` | 8 | 13 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `poly_xdisc` | 13 | 8 | `ECP/bbcs_ecp.c`, `FR/fr_gpt.c`, `FR/frvote.c`, `FR/newest_fr.c` ほか9 |
| `pp_cmp` | 13 | 8 | `ECP/bbcs_ecp.c`, `FR/fr_gpt.c`, `FR/frvote.c`, `FR/newest_fr.c` ほか9 |
| `pp_shift` | 13 | 8 | `ECP/bbcs_ecp.c`, `FR/fr_gpt.c`, `FR/frvote.c`, `FR/newest_fr.c` ほか9 |
| `bases` | 4 | 25 | `rest_of_me/mp-origin.c`, `rest_of_me/mp.c`, `rest_of_me/vmp.c`, `yobi/mp-origin.c` |
| `k_mul` | 20 | 5 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c` ほか16 |
| `run_rank` | 2 | 50 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `monomial_value` | 9 | 11 | `ECP/divclass.c`, `ECP/equ.c`, `ECP/multi.c`, `FR/feng_laox.c` ほか5 |
| `compute_syndrome_slow` | 4 | 24 | `ECP/bala.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c`, `ECP/space.c` |
| `eval_curve` | 6 | 16 | `ECP/bala.c`, `ECP/bbgs2.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c` ほか2 |
| `fr_locator_is_minimal` | 8 | 12 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `kotter_partial_curve` | 8 | 12 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `rm_decode` | 2 | 47 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `poly_nonzero` | 13 | 7 | `ECP/bbcs_ecp.c`, `FR/fr_gpt.c`, `FR/frvote.c`, `FR/newest_fr.c` ほか9 |
| `codegen_init_slow` | 2 | 45 | `ECP/bala.c`, `ECP/binary_ag.c` |
| `bc_parse` | 2 | 44 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `kotter_rho` | 8 | 11 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `noize_decode` | 3 | 29 | `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` |
| `nb_fdiv` | 14 | 6 | `ECP/bbcs_ecp.c`, `FR/fr_gpt.c`, `FR/frvote.c`, `FR/newest_fr.c` ほか10 |
| `div_diff` | 3 | 27 | `ECP/divclass.c`, `ECP/equ.c`, `yobi/core.c` |
| `frv_mod_pow` | 8 | 10 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `gab_new` | 2 | 40 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `sz_free_all` | 5 | 16 | `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` ほか1 |
| `grs_new` | 2 | 39 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `bin` | 2 | 38 | `rest_of_me/mp.c`, `rest_of_me/vmp.c` |
| `build_mk_basis` | 6 | 12 | `ECP/bala.c`, `ECP/bbgs2.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c` ほか2 |
| `free_coefm` | 8 | 9 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `parse_uint` | 4 | 18 | `ECP/bala.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c`, `ECP/space.c` |
| `poly_nonzero_sparse` | 8 | 9 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `setup_reserved` | 4 | 18 | `ECP/divclass.c`, `ECP/equ.c`, `ECP/multi.c`, `yobi/core.c` |
| `fr_apply` | 3 | 23 | `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` |
| `bm` | 2 | 34 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `mdel` | 4 | 17 | `rest_of_me/mp-origin.c`, `rest_of_me/mp.c`, `rest_of_me/vmp.c`, `yobi/mp-origin.c` |
| `curve_degree` | 6 | 11 | `ECP/bala.c`, `ECP/bbgs2.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c` ほか2 |
| `total_time` | 22 | 3 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c` ほか18 |
| `xdisc_b` | 13 | 5 | `ECP/bbcs_ecp.c`, `FR/fr_gpt.c`, `FR/frvote.c`, `FR/newest_fr.c` ほか9 |
| `ech_insert` | 3 | 21 | `ECP/divclass.c`, `ECP/equ.c`, `yobi/core.c` |
| `dbase` | 2 | 30 | `rest_of_me/mp.c`, `rest_of_me/vmp.c` |
| `lex` | 4 | 15 | `rest_of_me/mp-origin.c`, `rest_of_me/mp.c`, `rest_of_me/vmp.c`, `yobi/mp-origin.c` |
| `more` | 4 | 15 | `rest_of_me/mp-origin.c`, `rest_of_me/mp.c`, `rest_of_me/vmp.c`, `yobi/mp-origin.c` |
| `schur_dim` | 3 | 20 | `ECP/divclass.c`, `ECP/equ.c`, `yobi/core.c` |
| `single_inf_weights` | 5 | 12 | `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` ほか1 |
| `test` | 4 | 15 | `rest_of_me/mp-origin.c`, `rest_of_me/mp.c`, `rest_of_me/vmp.c`, `yobi/mp-origin.c` |
| `gf_new` | 2 | 29 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `fr_nib_tables` | 3 | 19 | `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` |
| `mk2_jrange` | 2 | 28 | `ECP/bbgs2.c`, `ECP/mkbase2.h` |
| `bc_decode` | 2 | 27 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `make_alt` | 2 | 27 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `mem_check` | 6 | 9 | `FR/aha.c`, `FR/bbgs_toric.c`, `FR/fr71.c`, `FR/multi.c` ほか2 |
| `xtrace` | 2 | 27 | `rest_of_me/mp.c`, `rest_of_me/vmp.c` |
| `bc_encode` | 2 | 26 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `oadd2` | 2 | 26 | `rest_of_me/mp.c`, `rest_of_me/vmp.c` |
| `fht_decode` | 2 | 25 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `grs_message` | 2 | 25 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `solve_rows` | 2 | 25 | `ECP/ag_cab.c`, `ECP/v2.c` |
| `basis_L` | 2 | 24 | `FR/myu.c`, `SV/forney.c` |
| `basis_value_at` | 8 | 6 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `build_mk2_basis` | 2 | 24 | `ECP/bbgs2.c`, `ECP/mkbase2.h` |
| `frv_known_syndromes_nonzero` | 8 | 6 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `kotter_toggle_poly` | 8 | 6 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `mterml` | 4 | 12 | `rest_of_me/mp-origin.c`, `rest_of_me/mp.c`, `rest_of_me/vmp.c`, `yobi/mp-origin.c` |
| `mtermul` | 4 | 12 | `rest_of_me/mp-origin.c`, `rest_of_me/mp.c`, `rest_of_me/vmp.c`, `yobi/mp-origin.c` |
| `pow_u64` | 4 | 12 | `ECP/bala.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c`, `ECP/space.c` |
| `synd_fast2` | 12 | 4 | `ECP/bbcs_ecp.c`, `FR/fr_gpt.c`, `FR/frvote.c`, `FR/newest_fr.c` ほか8 |
| `choose_h` | 2 | 23 | `FR/multi.c`, `FR/vx.c` |
| `rank_error` | 2 | 23 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `common_setup` | 3 | 15 | `ECP/divclass.c`, `ECP/equ.c`, `yobi/core.c` |
| `ech_reduce` | 3 | 15 | `ECP/divclass.c`, `ECP/equ.c`, `yobi/core.c` |
| `makefg` | 2 | 22 | `rest_of_me/mp.c`, `rest_of_me/vmp.c` |
| `mk2_enum` | 2 | 22 | `ECP/bbgs2.c`, `ECP/mkbase2.h` |
| `pirreducible` | 2 | 22 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `any_newton_place` | 3 | 14 | `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` |
| `find_curve` | 6 | 7 | `ECP/bala.c`, `ECP/bbgs2.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c` ほか2 |
| `oterml` | 2 | 21 | `rest_of_me/mp.c`, `rest_of_me/vmp.c` |
| `random_codeword_slow` | 2 | 21 | `ECP/bala.c`, `ECP/binary_ag.c` |
| `eval` | 2 | 20 | `rest_of_me/mp.c`, `rest_of_me/vmp.c` |
| `golay_table` | 2 | 20 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `inv2` | 4 | 10 | `rest_of_me/mp-origin.c`, `rest_of_me/mp.c`, `rest_of_me/vmp.c`, `yobi/mp-origin.c` |
| `kidx` | 8 | 5 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `obase` | 4 | 10 | `rest_of_me/mp-origin.c`, `rest_of_me/mp.c`, `rest_of_me/vmp.c`, `yobi/mp-origin.c` |
| `cv_xmonic` | 3 | 13 | `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` |
| `ext_known_b` | 13 | 3 | `ECP/bbcs_ecp.c`, `FR/fr_gpt.c`, `FR/frvote.c`, `FR/newest_fr.c` ほか9 |
| `mk2_valid` | 2 | 19 | `ECP/bbgs2.c`, `ECP/mkbase2.h` |
| `my_log2` | 2 | 19 | `ECP/bala.c`, `ECP/binary_ag.c` |
| `pdivmod` | 2 | 19 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `pick` | 2 | 19 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `setpol` | 2 | 19 | `rest_of_me/mp.c`, `rest_of_me/vmp.c` |
| `make_bch` | 2 | 18 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `mk2_select` | 2 | 18 | `ECP/bbgs2.c`, `ECP/mkbase2.h` |
| `plane_enumerate` | 2 | 18 | `FR/ag_decoder.c`, `FR/msm.c` |
| `printsage` | 2 | 18 | `rest_of_me/mp.c`, `rest_of_me/vmp.c` |
| `rs_free` | 6 | 6 | `ECP/bala.c`, `ECP/bbgs2.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c` ほか2 |
| `syn_free` | 4 | 9 | `ECP/bala.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c`, `ECP/space.c` |
| `sz_count_upto` | 5 | 7 | `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` ほか1 |
| `LT` | 2 | 17 | `rest_of_me/mp.c`, `rest_of_me/vmp.c` |
| `altc_decode_bm` | 2 | 17 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `minus` | 2 | 17 | `rest_of_me/mp.c`, `rest_of_me/vmp.c` |
| `suzuki_make_basis_term` | 2 | 17 | `FR/ag_decoder.c`, `FR/msm.c` |
| `dim_intersection` | 3 | 11 | `ECP/divclass.c`, `ECP/equ.c`, `yobi/core.c` |
| `b2_insert` | 2 | 16 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `bc_had` | 2 | 16 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `v2a` | 2 | 16 | `rest_of_me/mp.c`, `rest_of_me/vmp.c` |
| `v2o` | 2 | 16 | `rest_of_me/mp.c`, `rest_of_me/vmp.c` |
| `bc_golay` | 2 | 15 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `deg` | 2 | 15 | `rest_of_me/mp.c`, `rest_of_me/vmp.c` |
| `fdiv_` | 5 | 6 | `FR/aha.c`, `FR/bbgs_toric.c`, `FR/fr71.c`, `FR/multi.c` ほか1 |
| `grs_decode` | 2 | 15 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `jrange` | 5 | 6 | `FR/aha.c`, `FR/bbgs_toric.c`, `FR/fr71.c`, `FR/multi.c` ほか1 |
| `mk2_natural_shift` | 2 | 15 | `ECP/bbgs2.c`, `ECP/mkbase2.h` |
| `monval` | 5 | 6 | `FR/aha.c`, `FR/bbgs_toric.c`, `FR/fr71.c`, `FR/multi.c` ほか1 |
| `parse_list` | 2 | 15 | `FR/myu.c`, `SV/forney.c` |
| `printpol` | 2 | 15 | `rest_of_me/mp.c`, `rest_of_me/vmp.c` |
| `cmp_entry` | 7 | 4 | `FR/ag_decoder.c`, `FR/feng_laox.c`, `FR/msm.c`, `FR/sakatax.c` ほか3 |
| `inv` | 28 | 1 | `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/aha.c`, `FR/bbgs_decode.c` ほか24 |
| `nb_upto` | 4 | 7 | `ECP/divclass.c`, `ECP/equ.c`, `ECP/multi.c`, `yobi/core.c` |
| `vec_diff` | 4 | 7 | `rest_of_me/mp-origin.c`, `rest_of_me/mp.c`, `rest_of_me/vmp.c`, `yobi/mp-origin.c` |
| `ech_copy` | 3 | 9 | `ECP/divclass.c`, `ECP/equ.c`, `yobi/core.c` |
| `ech_free` | 3 | 9 | `ECP/divclass.c`, `ECP/equ.c`, `yobi/core.c` |
| `confer` | 2 | 13 | `rest_of_me/mp.c`, `rest_of_me/vmp.c` |
| `init_field` | 2 | 13 | `FR/bbgs_basic.c`, `FR/bbgs_dinamo.c` |
| `altc_alloc` | 2 | 12 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `bc_from_alt` | 2 | 12 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `codes_equal` | 3 | 8 | `ECP/divclass.c`, `ECP/equ.c`, `yobi/core.c` |
| `cv_load` | 3 | 8 | `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` |
| `cv_store` | 3 | 8 | `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` |
| `cv_swap` | 3 | 8 | `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` |
| `evaluate` | 2 | 12 | `FR/myu.c`, `SV/forney.c` |
| `fr_set` | 3 | 8 | `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` |
| `gab_message` | 2 | 12 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `has_point` | 4 | 6 | `ECP/divclass.c`, `ECP/equ.c`, `ECP/multi.c`, `yobi/core.c` |
| `hull_ccw` | 2 | 12 | `ECP/bbgs2.c`, `ECP/mkbase2.h` |
| `locator_zeros` | 2 | 12 | `FR/bbgs_basic.c`, `FR/bbgs_dinamo.c` |
| `mk2_set_shift` | 2 | 12 | `ECP/bbgs2.c`, `ECP/mkbase2.h` |
| `o2v` | 2 | 12 | `rest_of_me/mp.c`, `rest_of_me/vmp.c` |
| `packed_log_get` | 8 | 3 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `packed_log_set` | 8 | 3 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `plane_make_basis_term` | 2 | 12 | `FR/ag_decoder.c`, `FR/msm.c` |
| `plus` | 2 | 12 | `rest_of_me/mp.c`, `rest_of_me/vmp.c` |
| `psqr_mod` | 2 | 12 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `suzuki_eval_basis` | 2 | 12 | `FR/ag_decoder.c`, `FR/msm.c` |
| `altc_encode` | 2 | 11 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `b2_reduce` | 2 | 11 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `pgcd` | 2 | 11 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `ech_init` | 3 | 7 | `ECP/divclass.c`, `ECP/equ.c`, `yobi/core.c` |
| `fr_get` | 3 | 7 | `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` |
| `print_syndromes` | 3 | 7 | `FR/bbgs_toric.c`, `FR/multi.c`, `FR/vx.c` |
| `q_power` | 7 | 3 | `FR/ag_decoder.c`, `FR/feng_laox.c`, `FR/msm.c`, `FR/sakatax.c` ほか3 |
| `mk_basis` | 2 | 10 | `FR/synd.c`, `FR/zin.c` |
| `plane_eval_poly` | 2 | 10 | `FR/ag_decoder.c`, `FR/msm.c` |
| `rank_weight` | 2 | 10 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `sort_ints` | 2 | 10 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `syndrome` | 2 | 10 | `FR/myu.c`, `SV/forney.c` |
| `term` | 4 | 5 | `rest_of_me/mp-origin.c`, `rest_of_me/mp.c`, `rest_of_me/vmp.c`, `yobi/mp-origin.c` |
| `de` | 2 | 9 | `rest_of_me/mp.c`, `rest_of_me/vmp.c` |
| `die` | 2 | 9 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `ech_contains` | 3 | 6 | `ECP/divclass.c`, `ECP/equ.c`, `yobi/core.c` |
| `fwht` | 2 | 9 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `print_error_vector` | 3 | 6 | `FR/bbgs_toric.c`, `FR/multi.c`, `FR/vx.c` |
| `print_poly_basis` | 3 | 6 | `FR/bbgs_toric.c`, `FR/multi.c`, `FR/vx.c` |
| `stat_add` | 2 | 9 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `suzuki_print_basis` | 2 | 9 | `FR/ag_decoder.c`, `FR/msm.c` |
| `gab_encode` | 2 | 8 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `grs_encode` | 2 | 8 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `log2_binom` | 2 | 8 | `ECP/bala.c`, `ECP/binary_ag.c` |
| `mk2_filter_points` | 2 | 8 | `ECP/bbgs2.c`, `ECP/mkbase2.h` |
| `trace2` | 2 | 8 | `FR/bbgs_basic.c`, `FR/bbgs_dinamo.c` |
| `bbgs_equation` | 2 | 7 | `FR/bbgs_basic.c`, `FR/bbgs_dinamo.c` |
| `div_inf` | 2 | 7 | `ECP/divclass.c`, `ECP/multi.c` |
| `plane_print_basis` | 2 | 7 | `FR/ag_decoder.c`, `FR/msm.c` |
| `stab_init` | 2 | 7 | `FR/synd.c`, `FR/zin.c` |
| `stat_print` | 2 | 7 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `code_subset` | 2 | 6 | `ECP/equ.c`, `yobi/core.c` |
| `gol_rem` | 2 | 6 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `igcd` | 2 | 6 | `ECP/bbgs2.c`, `ECP/mkbase2.h` |
| `is_principal` | 3 | 4 | `ECP/divclass.c`, `ECP/equ.c`, `yobi/core.c` |
| `mon_index` | 2 | 6 | `FR/bbgs_basic.c`, `FR/bbgs_dinamo.c` |
| `pderiv` | 2 | 6 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `print_bits` | 2 | 6 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `print_ilist` | 2 | 6 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `floor_div` | 2 | 5 | `ECP/bbgs2.c`, `ECP/mkbase2.h` |
| `gfrob` | 2 | 5 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `mono_cmp` | 2 | 5 | `ECP/bbgs2.c`, `ECP/mkbase2.h` |
| `print_point` | 3 | 3 | `ECP/divclass.c`, `ECP/equ.c`, `yobi/core.c` |
| `mk2_count` | 2 | 4 | `ECP/bbgs2.c`, `ECP/mkbase2.h` |
| `packed_log_bytes` | 8 | 1 | `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c` ほか4 |
| `pe` | 2 | 4 | `ECP/ag_cab.c`, `ECP/v2.c` |
| `plane_decoding_radius` | 2 | 4 | `FR/ag_decoder.c`, `FR/msm.c` |
| `plane_eval_basis` | 2 | 4 | `FR/ag_decoder.c`, `FR/msm.c` |
| `cls_name` | 2 | 3 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `cross3` | 2 | 3 | `ECP/bbgs2.c`, `ECP/mkbase2.h` |
| `eval_mon` | 2 | 3 | `FR/bbgs_basic.c`, `FR/bbgs_dinamo.c` |
| `flag` | 2 | 3 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `in_tab` | 2 | 3 | `FR/synd.c`, `FR/zin.c` |
| `max_deg` | 2 | 3 | `ECP/bbgs2.c`, `ECP/high_way_star.c` |
| `suzuki_decoding_radius` | 2 | 3 | `FR/ag_decoder.c`, `FR/msm.c` |
| `suzuki_print_point` | 2 | 3 | `FR/ag_decoder.c`, `FR/msm.c` |
| `cdiv_` | 5 | 1 | `FR/aha.c`, `FR/bbgs_toric.c`, `FR/fr71.c`, `FR/multi.c` ほか1 |
| `floordiv` | 2 | 1 | `FR/myu.c`, `SV/forney.c` |
| `gf_add` | 2 | 1 | `FR/myu.c`, `SV/forney.c` |
| `gf_neg` | 2 | 1 | `FR/myu.c`, `SV/forney.c` |
| `gf_sub` | 2 | 1 | `FR/myu.c`, `SV/forney.c` |
| `grand_nz` | 2 | 1 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `hibit` | 2 | 1 | `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c` |
| `plane_print_point` | 2 | 1 | `FR/ag_decoder.c`, `FR/msm.c` |

## 4. B: 2〜3種類の版がある

版ごとに、その版を持つファイルと最終更新日を示す。最新の更新日の版が統合の第一候補。

### `noize_run` (3ファイル / 2種類)
- 版`ee26f5f4` 1127行 / 2ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c`
- 版`8ef1b26d` 1010行 / 1ファイル / 最新更新 2026-11-25: `ag_frvote_external_api/noizy.c`

### `build_dual` (22ファイル / 3種類)
- 版`40663810` 54行 / 12ファイル / 最新更新 2026-11-23: `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/fr_gpt.c`, `FR/frvote.c` ほか7
- 版`08e200c6` 151行 / 8ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` ほか3
- 版`a218b31f` 83行 / 2ファイル / 最新更新 2026-11-22: `FR/vote.c`, `FR/vote_fast.c`

### `solve_L` (20ファイル / 3種類)
- 版`891ee520` 92行 / 12ファイル / 最新更新 2026-11-23: `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/fr_gpt.c`, `FR/frvote.c` ほか7
- 版`626dbe01` 133行 / 6ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c`, `keri.c` ほか1
- 版`ac1d6c35` 159行 / 2ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `ag_frvote_external_api/value.c`

### `split_edge` (20ファイル / 3種類)
- 版`dba4bc6f` 44行 / 12ファイル / 最新更新 2026-11-23: `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/fr_gpt.c`, `FR/frvote.c` ほか7
- 版`7326323a` 92行 / 5ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/value.c`, `keri.c`, `keri2.c`
- 版`620f1ae2` 112行 / 3ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c`

### `decode_common_value_positions` (8ファイル / 2種類)
- 版`64d67d44` 202行 / 6ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c`, `keri.c` ほか1
- 版`997b2345` 143行 / 2ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `ag_frvote_external_api/value.c`

### `eval_space` (20ファイル / 2種類)
- 版`956fc333` 38行 / 18ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/fr_gpt.c` ほか13
- 版`4ff457a7` 70行 / 2ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c`

### `bms2_syndrome_check` (8ファイル / 2種類)
- 版`4286b42b` 165行 / 6ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c`, `keri.c` ほか1
- 版`a100664a` 142行 / 2ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `ag_frvote_external_api/value.c`

### `ext_known` (22ファイル / 3種類)
- 版`9c73efe0` 52行 / 13ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `FR/fr_gpt.c`, `FR/frvote.c`, `FR/newest_fr.c`, `FR/q512.c` ほか8
- 版`0b5fe56f` 24行 / 7ファイル / 最新更新 2026-11-23: `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/over.c`, `FR/sweet.c` ほか2
- 版`db9925cb` 34行 / 2ファイル / 最新更新 2026-11-22: `FR/vote.c`, `FR/vote_fast.c`

### `charpoly` (18ファイル / 3種類)
- 版`882ae2de` 32行 / 12ファイル / 最新更新 2026-11-23: `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/fr_gpt.c`, `FR/frvote.c` ほか7
- 版`6e9e2a5e` 52行 / 5ファイル / 最新更新 2026-11-22: `FR/feng_laox.c`, `FR/sakatax.c`, `FR/suzuki.c`, `FR/vote.c`, `FR/vote_fast.c`
- 版`fe577fd8` 27行 / 1ファイル / 最新更新 2026-11-21: `FR/synd.c`

### `feng_rao_reduce2` (10ファイル / 2種類)
- 版`f372a1a3` 101行 / 8ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` ほか3
- 版`9d817611` 53行 / 2ファイル / 最新更新 2026-11-23: `FR/frvote.c`, `FR/q8.c`

### `solve_values` (21ファイル / 2種類)
- 版`5dcb77c7` 47行 / 20ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/fr_gpt.c` ほか15
- 版`e92a1c88` 23行 / 1ファイル / 最新更新 2026-11-24: `SV/miura_basic.c`

### `build_edges` (20ファイル / 2種類)
- 版`7a97d224` 39行 / 17ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/fr_gpt.c` ほか12
- 版`bda5b53d` 43行 / 3ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c`

### `mat_inverse` (18ファイル / 3種類)
- 版`908d4a27` 22行 / 12ファイル / 最新更新 2026-11-23: `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/fr_gpt.c`, `FR/frvote.c` ほか7
- 版`ba92f7e5` 36行 / 5ファイル / 最新更新 2026-11-22: `FR/feng_laox.c`, `FR/sakatax.c`, `FR/suzuki.c`, `FR/vote.c`, `FR/vote_fast.c`
- 版`41589355` 15行 / 1ファイル / 最新更新 2026-11-21: `FR/synd.c`

### `build_basis_from_list` (6ファイル / 2種類)
- 版`b2418eb5` 126行 / 4ファイル / 最新更新 2026-11-19: `ECP/bala.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c`, `ECP/space.c`
- 版`edc4a56d` 89行 / 2ファイル / 最新更新 2026-11-26: `ECP/bbgs2.c`, `ECP/high_way_star.c`

### `mkbase` (10ファイル / 3種類)
- 版`b6bd1f42` 15行 / 6ファイル / 最新更新 2026-11-26: `ECP/bala.c`, `ECP/bbgs2.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c`, `ECP/high_way_star.c` ほか1
- 版`588960b4` 72行 / 2ファイル / 最新更新 2026-11-23: `rest_of_me/mp-origin.c`, `yobi/mp-origin.c`
- 版`e29e1659` 67行 / 2ファイル / 最新更新 2026-11-19: `rest_of_me/mp.c`, `rest_of_me/vmp.c`

### `ne_inf_orbits` (20ファイル / 2種類)
- 版`6accd6ae` 16行 / 12ファイル / 最新更新 2026-11-23: `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/fr_gpt.c`, `FR/frvote.c` ほか7
- 版`205d120f` 32行 / 8ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` ほか3

### `mul` (29ファイル / 2種類)
- 版`8bed0e13` 3行 / 28ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/aha.c`, `FR/bbgs_decode.c`, `FR/bbgs_toric.c` ほか23
- 版`45db8ae9` 19行 / 1ファイル / 最新更新 2026-11-24: `ag_frvote_external_api/irr.c`

### `compute_syndrome` (6ファイル / 2種類)
- 版`253761e5` 85行 / 4ファイル / 最新更新 2026-11-19: `ECP/bala.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c`, `ECP/space.c`
- 版`ba0f2a64` 15行 / 2ファイル / 最新更新 2026-11-26: `ECP/bbgs2.c`, `ECP/high_way_star.c`

### `dual_selftest` (22ファイル / 2種類)
- 版`93cd7022` 22行 / 20ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/fr_gpt.c` ほか15
- 版`b66634ea` 21行 / 2ファイル / 最新更新 2026-11-22: `FR/vote.c`, `FR/vote_fast.c`

### `bms_cleanup` (23ファイル / 3種類)
- 版`ffb273b4` 5行 / 12ファイル / 最新更新 2026-11-23: `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/fr_gpt.c`, `FR/frvote.c` ほか7
- 版`4ed33cfe` 21行 / 8ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` ほか3
- 版`79d3ddb4` 9行 / 3ファイル / 最新更新 2026-11-22: `FR/sakatax.c`, `FR/vote.c`, `FR/vote_fast.c`

### `init_semigroup` (23ファイル / 2種類)
- 版`1826526b` 21行 / 20ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/fr_gpt.c` ほか15
- 版`70251e02` 10行 / 3ファイル / 最新更新 2026-11-22: `FR/sakatax.c`, `FR/vote.c`, `FR/vote_fast.c`

### `make_errors` (20ファイル / 2種類)
- 版`5482fd24` 13行 / 12ファイル / 最新更新 2026-11-23: `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/fr_gpt.c`, `FR/frvote.c` ほか7
- 版`cf149735` 22行 / 8ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` ほか3

### `verify` (23ファイル / 3種類)
- 版`8c988079` 19行 / 15ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `FR/fr_gpt.c`, `FR/frvote.c`, `FR/newest_fr.c`, `FR/q512.c` ほか10
- 版`5659c3ec` 10行 / 5ファイル / 最新更新 2026-11-23: `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/over.c`, `FR/sweet.c`
- 版`a8d6e577` 18行 / 3ファイル / 最新更新 2026-11-22: `FR/sakatax.c`, `FR/vote.c`, `FR/vote_fast.c`

### `values_from_syndrome` (6ファイル / 3種類)
- 版`f3a5510a` 13行 / 4ファイル / 最新更新 2026-11-22: `FR/aha.c`, `FR/bbgs_toric.c`, `FR/multi.c`, `FR/vx.c`
- 版`3954407a` 72行 / 1ファイル / 最新更新 2026-11-22: `FR/fr71.c`
- 版`8bbc0314` 30行 / 1ファイル / 最新更新 2026-11-21: `FR/synd.c`

### `resolve_and_store` (24ファイル / 2種類)
- 版`3e657996` 16行 / 23ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/fr_gpt.c` ほか18
- 版`45eb822d` 14行 / 1ファイル / 最新更新 2026-11-23: `FR/fr_clode.c`

### `print_limits` (14ファイル / 3種類)
- 版`d1cb4787` 28行 / 8ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` ほか3
- 版`a4da4c97` 28行 / 5ファイル / 最新更新 2026-11-23: `FR/fr_gpt.c`, `FR/frvote.c`, `FR/newest_fr.c`, `FR/q512.c`, `FR/q8.c`
- 版`b366354b` 29行 / 1ファイル / 最新更新 2026-11-22: `FR/uh_newton.c`

### `set_received` (20ファイル / 2種類)
- 版`ab0231f1` 20行 / 13ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `FR/fr_gpt.c`, `FR/frvote.c`, `FR/newest_fr.c`, `FR/q512.c` ほか8
- 版`edda707b` 4行 / 7ファイル / 最新更新 2026-11-23: `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/over.c`, `FR/sweet.c` ほか2

### `codes_run` (2ファイル / 2種類)
- 版`09543bab` 163行 / 1ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/et.c`
- 版`fd026788` 198行 / 1ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/unified_codes.c`

### `rs_add` (6ファイル / 2種類)
- 版`4a77efc5` 63行 / 4ファイル / 最新更新 2026-11-19: `ECP/bala.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c`, `ECP/space.c`
- 版`af927b16` 44行 / 2ファイル / 最新更新 2026-11-26: `ECP/bbgs2.c`, `ECP/high_way_star.c`

### `report_fr_locator_zero_counts` (8ファイル / 2種類)
- 版`e3aa1c95` 27行 / 7ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c`, `ag_frvote_external_api/value.c` ほか2
- 版`b547052c` 36行 / 1ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/fr_simd.c`

### `codegen_init` (6ファイル / 3種類)
- 版`a3e82f82` 11行 / 2ファイル / 最新更新 2026-11-19: `ECP/bala.c`, `ECP/binary_ag.c`
- 版`39c3667e` 34行 / 2ファイル / 最新更新 2026-11-26: `ECP/bbgs2.c`, `ECP/high_way_star.c`
- 版`c491281f` 45行 / 2ファイル / 最新更新 2026-11-19: `ECP/bbgs_ecp.c`, `ECP/space.c`

### `poly_build` (5ファイル / 3種類)
- 版`7328c024` 14行 / 2ファイル / 最新更新 2026-11-21: `FR/aha.c`, `FR/bbgs_toric.c`
- 版`a4ecb4b3` 36行 / 2ファイル / 最新更新 2026-11-22: `FR/multi.c`, `FR/vx.c`
- 版`7b47d0fc` 46行 / 1ファイル / 最新更新 2026-11-22: `FR/fr71.c`

### `build_monomial_basis` (6ファイル / 2種類)
- 版`49a46746` 40行 / 4ファイル / 最新更新 2026-11-19: `ECP/bala.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c`, `ECP/space.c`
- 版`87bc6dd7` 31行 / 2ファイル / 最新更新 2026-11-26: `ECP/bbgs2.c`, `ECP/high_way_star.c`

### `rr_space` (4ファイル / 2種類)
- 版`3a3c28fe` 59行 / 3ファイル / 最新更新 2026-11-23: `ECP/divclass.c`, `ECP/equ.c`, `yobi/core.c`
- 版`818df99d` 3行 / 1ファイル / 最新更新 2026-11-20: `ECP/multi.c`

### `disc` (23ファイル / 2種類)
- 版`a7a21b53` 9行 / 20ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/fr_gpt.c` ほか15
- 版`5b0bf626` 10行 / 3ファイル / 最新更新 2026-11-22: `FR/sakatax.c`, `FR/vote.c`, `FR/vote_fast.c`

### `fr_setup` (2ファイル / 2種類)
- 版`f4182f8d` 60行 / 1ファイル / 最新更新 2026-11-21: `ECP/divclass.c`
- 版`d47d748a` 115行 / 1ファイル / 最新更新 2026-11-19: `FR/mp-one.c`

### `poly_prepare` (14ファイル / 2種類)
- 版`4c5cf1ca` 15行 / 13ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `FR/fr_gpt.c`, `FR/frvote.c`, `FR/newest_fr.c`, `FR/q512.c` ほか8
- 版`cc262927` 12行 / 1ファイル / 最新更新 2026-11-23: `FR/fr_clode.c`

### `mtrace` (5ファイル / 3種類)
- 版`f6ec3281` 37行 / 2ファイル / 最新更新 2026-11-23: `rest_of_me/mp-origin.c`, `yobi/mp-origin.c`
- 版`b1258cca` 35行 / 2ファイル / 最新更新 2026-11-19: `rest_of_me/mp.c`, `rest_of_me/vmp.c`
- 版`b5ae8dc0` 16行 / 1ファイル / 最新更新 2026-11-19: `FR/mp-one.c`

### `alt_decode` (2ファイル / 2種類)
- 版`d8a960d6` 100行 / 1ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/et.c`
- 版`bd671940` 100行 / 1ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/unified_codes.c`

### `peval` (22ファイル / 3種類)
- 版`b7ffe9ae` 6行 / 20ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/fr_gpt.c` ほか15
- 版`260df609` 6行 / 2ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c`
- 版`6ea24052` 9行 / 1ファイル / 最新更新 2026-11-19: `SV/forney.c`

### `poly_syndromes` (14ファイル / 2種類)
- 版`43658234` 14行 / 13ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `FR/fr_gpt.c`, `FR/frvote.c`, `FR/newest_fr.c`, `FR/q512.c` ほか8
- 版`73b1c6f5` 14行 / 1ファイル / 最新更新 2026-11-23: `FR/fr_clode.c`

### `init_dual_logs` (13ファイル / 2種類)
- 版`5e44f10f` 15行 / 8ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` ほか3
- 版`ec314151` 9行 / 5ファイル / 最新更新 2026-11-23: `FR/fr_gpt.c`, `FR/frvote.c`, `FR/newest_fr.c`, `FR/q512.c`, `FR/q8.c`

### `print_error_comparison` (3ファイル / 3種類)
- 版`94c932b3` 65行 / 1ファイル / 最新更新 2026-11-21: `FR/bbgs_toric.c`
- 版`2ad806fd` 58行 / 1ファイル / 最新更新 2026-11-22: `FR/fr71.c`
- 版`de35108c` 61行 / 1ファイル / 最新更新 2026-11-22: `FR/vx.c`

### `true_syndrome` (23ファイル / 3種類)
- 版`256194b3` 6行 / 13ファイル / 最新更新 2026-11-23: `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/fr_clode.c`, `FR/fr_gpt.c` ほか8
- 版`c1477d6b` 1行 / 8ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `ag_frvote_external_api/fr_simd.c`, `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c` ほか3
- 版`e3c4fc10` 8行 / 2ファイル / 最新更新 2026-11-22: `FR/vote.c`, `FR/vote_fast.c`

### `vec_new` (23ファイル / 2種類)
- 版`481c1300` 8行 / 20ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/fr_gpt.c` ほか15
- 版`f6612bde` 8行 / 3ファイル / 最新更新 2026-11-22: `FR/sakatax.c`, `FR/vote.c`, `FR/vote_fast.c`

### `fr_vote` (2ファイル / 2種類)
- 版`2a1a1112` 91行 / 1ファイル / 最新更新 2026-11-21: `ECP/divclass.c`
- 版`8ed10393` 12行 / 1ファイル / 最新更新 2026-11-19: `FR/miu.c`

### `xdisc` (22ファイル / 2種類)
- 版`86316257` 7行 / 20ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/fr_gpt.c` ほか15
- 版`aa1d795e` 8行 / 2ファイル / 最新更新 2026-11-22: `FR/vote.c`, `FR/vote_fast.c`

### `run_product` (2ファイル / 2種類)
- 版`0b3605fd` 85行 / 1ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/et.c`
- 版`8ac3a964` 56行 / 1ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/unified_codes.c`

### `mem_limit_bytes` (6ファイル / 2種類)
- 版`9acbdd30` 3行 / 5ファイル / 最新更新 2026-11-22: `FR/aha.c`, `FR/bbgs_toric.c`, `FR/fr71.c`, `FR/multi.c`, `FR/vx.c`
- 版`dbda308e` 8行 / 1ファイル / 最新更新 2026-11-21: `FR/synd.c`

### `binary_rank` (2ファイル / 2種類)
- 版`e37a9ba2` 3行 / 1ファイル / 最新更新 2026-11-19: `ECP/bala.c`
- 版`7482caf6` 63行 / 1ファイル / 最新更新 2026-11-19: `ECP/binary_ag.c`

### `print_locator` (7ファイル / 2種類)
- 版`f87837f6` 18行 / 5ファイル / 最新更新 2026-11-22: `FR/feng_laox.c`, `FR/sakatax.c`, `FR/suzuki.c`, `FR/vote.c`, `FR/vote_fast.c`
- 版`25364f68` 18行 / 2ファイル / 最新更新 2026-11-19: `FR/ag_decoder.c`, `FR/msm.c`

### `print_monomial` (6ファイル / 2種類)
- 版`2396b7a7` 9行 / 5ファイル / 最新更新 2026-11-22: `FR/feng_laox.c`, `FR/sakatax.c`, `FR/suzuki.c`, `FR/vote.c`, `FR/vote_fast.c`
- 版`d7d1f341` 20行 / 1ファイル / 最新更新 2026-11-19: `ECP/space.c`

### `syndrome_table` (7ファイル / 3種類)
- 版`833ee3d4` 5行 / 4ファイル / 最新更新 2026-11-22: `FR/aha.c`, `FR/bbgs_toric.c`, `FR/multi.c`, `FR/vx.c`
- 版`67462574` 14行 / 2ファイル / 最新更新 2026-11-22: `FR/synd.c`, `FR/zin.c`
- 版`c1d8664b` 15行 / 1ファイル / 最新更新 2026-11-22: `FR/fr71.c`

### `code_init` (2ファイル / 2種類)
- 版`6bce0404` 62行 / 1ファイル / 最新更新 2026-11-19: `FR/myu.c`
- 版`be7e3166` 59行 / 1ファイル / 最新更新 2026-11-19: `SV/forney.c`

### `poly_eval` (17ファイル / 2種類)
- 版`a0887fce` 5行 / 12ファイル / 最新更新 2026-11-23: `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/fr_gpt.c`, `FR/frvote.c` ほか7
- 版`5e83b758` 7行 / 5ファイル / 最新更新 2026-11-22: `FR/feng_laox.c`, `FR/sakatax.c`, `FR/suzuki.c`, `FR/vote.c`, `FR/vote_fast.c`

### `gf_mul_slow` (6ファイル / 2種類)
- 版`68a15cd0` 18行 / 4ファイル / 最新更新 2026-11-19: `ECP/bala.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c`, `ECP/space.c`
- 版`c13e0d70` 10行 / 2ファイル / 最新更新 2026-11-26: `ECP/bbgs2.c`, `ECP/high_way_star.c`

### `gf_solve` (3ファイル / 2種類)
- 版`6c9234bd` 34行 / 2ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c`
- 版`769d1755` 30行 / 1ファイル / 最新更新 2026-11-19: `FR/hermite.c`

### `limit_Mmax` (14ファイル / 2種類)
- 版`f5c4f194` 7行 / 13ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `FR/fr_gpt.c`, `FR/frvote.c`, `FR/newest_fr.c`, `FR/q512.c` ほか8
- 版`c3bf29f5` 7行 / 1ファイル / 最新更新 2026-11-22: `FR/uh_newton.c`

### `pp_at` (14ファイル / 2種類)
- 版`3e5f7014` 7行 / 13ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `FR/fr_gpt.c`, `FR/frvote.c`, `FR/newest_fr.c`, `FR/q512.c` ほか8
- 版`36e3220f` 5行 / 1ファイル / 最新更新 2026-11-23: `FR/fr_clode.c`

### `build_locator` (2ファイル / 2種類)
- 版`325a2929` 29行 / 1ファイル / 最新更新 2026-11-22: `FR/bbgs_basic.c`
- 版`efa53cb9` 46行 / 1ファイル / 最新更新 2026-11-21: `FR/bbgs_dinamo.c`

### `vec_axpy` (23ファイル / 2種類)
- 版`eba46713` 4行 / 20ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/fr_gpt.c` ほか15
- 版`59192754` 4行 / 3ファイル / 最新更新 2026-11-22: `FR/sakatax.c`, `FR/vote.c`, `FR/vote_fast.c`

### `vec_mul` (23ファイル / 2種類)
- 版`ca19906b` 4行 / 20ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/fr_gpt.c` ほか15
- 版`e0bb415d` 4行 / 3ファイル / 最新更新 2026-11-22: `FR/sakatax.c`, `FR/vote.c`, `FR/vote_fast.c`

### `mdeg` (5ファイル / 2種類)
- 版`172bd335` 18行 / 4ファイル / 最新更新 2026-11-23: `rest_of_me/mp-origin.c`, `rest_of_me/mp.c`, `rest_of_me/vmp.c`, `yobi/mp-origin.c`
- 版`ecc661d3` 11行 / 1ファイル / 最新更新 2026-11-19: `FR/mp-one.c`

### `print_poly` (3ファイル / 2種類)
- 版`47073030` 17行 / 2ファイル / 最新更新 2026-11-22: `FR/bbgs_basic.c`, `FR/bbgs_dinamo.c`
- 版`b038e4ce` 30行 / 1ファイル / 最新更新 2026-11-26: `sakusaku.c`

### `show_locator` (2ファイル / 2種類)
- 版`47d803b2` 37行 / 1ファイル / 最新更新 2026-11-19: `ECP/ag_cab.c`
- 版`e89f6428` 45行 / 1ファイル / 最新更新 2026-11-19: `ECP/v2.c`

### `set_curve` (5ファイル / 2種類)
- 版`3fd8b127` 17行 / 4ファイル / 最新更新 2026-11-23: `rest_of_me/mp-origin.c`, `rest_of_me/mp.c`, `rest_of_me/vmp.c`, `yobi/mp-origin.c`
- 版`8c082bd0` 14行 / 1ファイル / 最新更新 2026-11-19: `FR/mp-one.c`

### `ptrim` (21ファイル / 2種類)
- 版`2f47318d` 4行 / 20ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `FR/aaa.c`, `FR/bbgs_decode.c`, `FR/bbsg_decode.c`, `FR/fr_gpt.c` ほか15
- 版`54c52621` 4行 / 2ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c`

### `syndrome_extend` (7ファイル / 3種類)
- 版`5982e5bd` 7行 / 4ファイル / 最新更新 2026-11-22: `FR/aha.c`, `FR/bbgs_toric.c`, `FR/multi.c`, `FR/vx.c`
- 版`7fc9acab` 5行 / 2ファイル / 最新更新 2026-11-22: `FR/synd.c`, `FR/zin.c`
- 版`6ce5a55d` 12行 / 1ファイル / 最新更新 2026-11-22: `FR/fr71.c`

### `make_goppa` (2ファイル / 2種類)
- 版`55b16cc9` 40行 / 1ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/et.c`
- 版`1963ccb8` 40行 / 1ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/unified_codes.c`

### `rng_next` (7ファイル / 2種類)
- 版`0e03a233` 11行 / 6ファイル / 最新更新 2026-11-26: `ECP/bala.c`, `ECP/bbgs2.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c`, `ECP/high_way_star.c` ほか1
- 版`5afa5b4a` 6行 / 1ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/koda.c`

### `code_from_div` (3ファイル / 2種類)
- 版`8abe2b17` 17行 / 2ファイル / 最新更新 2026-11-23: `ECP/divclass.c`, `yobi/core.c`
- 版`23254f07` 25行 / 1ファイル / 最新更新 2026-11-19: `ECP/equ.c`

### `gcd_int` (8ファイル / 3種類)
- 版`c03ad722` 9行 / 4ファイル / 最新更新 2026-11-19: `ECP/bala.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c`, `ECP/space.c`
- 版`a9c13e21` 1行 / 3ファイル / 最新更新 2026-11-26: `FR/myu.c`, `SV/forney.c`, `ag_frvote_external_api/genus.c`
- 版`9865f8b1` 1行 / 1ファイル / 最新更新 2026-11-19: `FR/miu.c`

### `mk_count` (6ファイル / 2種類)
- 版`06d35d01` 12行 / 4ファイル / 最新更新 2026-11-19: `ECP/bala.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c`, `ECP/space.c`
- 版`721a37a8` 9行 / 2ファイル / 最新更新 2026-11-26: `ECP/bbgs2.c`, `ECP/high_way_star.c`

### `degterm` (5ファイル / 2種類)
- 版`f8b5801c` 14行 / 4ファイル / 最新更新 2026-11-23: `rest_of_me/mp-origin.c`, `rest_of_me/mp.c`, `rest_of_me/vmp.c`, `yobi/mp-origin.c`
- 版`7ab1d7ed` 8行 / 1ファイル / 最新更新 2026-11-19: `FR/mp-one.c`

### `codegen_free` (6ファイル / 2種類)
- 版`ba35466e` 6行 / 4ファイル / 最新更新 2026-11-26: `ECP/bbgs2.c`, `ECP/bbgs_ecp.c`, `ECP/high_way_star.c`, `ECP/space.c`
- 版`acb5b9ae` 11行 / 2ファイル / 最新更新 2026-11-19: `ECP/bala.c`, `ECP/binary_ag.c`

### `define_curve` (5ファイル / 2種類)
- 版`797d8254` 13行 / 4ファイル / 最新更新 2026-11-23: `rest_of_me/mp-origin.c`, `rest_of_me/mp.c`, `rest_of_me/vmp.c`, `yobi/mp-origin.c`
- 版`d0f59360` 11行 / 1ファイル / 最新更新 2026-11-19: `FR/mp-one.c`

### `mltn` (3ファイル / 2種類)
- 版`db134905` 20行 / 2ファイル / 最新更新 2026-11-23: `rest_of_me/mp-origin.c`, `yobi/mp-origin.c`
- 版`425858a0` 11行 / 1ファイル / 最新更新 2026-11-23: `yobi/chash-p.c`

### `otrace` (4ファイル / 2種類)
- 版`0813a386` 12行 / 2ファイル / 最新更新 2026-11-23: `rest_of_me/mp-origin.c`, `yobi/mp-origin.c`
- 版`1399bbdd` 15行 / 2ファイル / 最新更新 2026-11-19: `rest_of_me/mp.c`, `rest_of_me/vmp.c`

### `make_terms` (2ファイル / 2種類)
- 版`9cc5e41a` 17行 / 1ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/genus.c`
- 版`3418d06f` 28行 / 1ファイル / 最新更新 2026-11-26: `bbgs_newton_release/bbgs_newton.c`

### `poly_finalize` (14ファイル / 2種類)
- 版`39fa1959` 4行 / 13ファイル / 最新更新 2026-11-26: `ECP/bbcs_ecp.c`, `FR/fr_gpt.c`, `FR/frvote.c`, `FR/newest_fr.c`, `FR/q512.c` ほか8
- 版`86471b1d` 4行 / 1ファイル / 最新更新 2026-11-23: `FR/fr_clode.c`

### `print_locator_basis` (3ファイル / 2種類)
- 版`bae52774` 18行 / 2ファイル / 最新更新 2026-11-22: `FR/bbgs_toric.c`, `FR/vx.c`
- 版`23844891` 14行 / 1ファイル / 最新更新 2026-11-22: `FR/multi.c`

### `show_errors` (2ファイル / 2種類)
- 版`17c7e4e7` 22行 / 1ファイル / 最新更新 2026-11-19: `ECP/ag_cab.c`
- 版`5d8e2544` 26行 / 1ファイル / 最新更新 2026-11-19: `ECP/v2.c`

### `fr_detect_simd` (3ファイル / 2種類)
- 版`b2c5c911` 16行 / 3ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c`
- 版`65266eab` 1行 / 3ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c`

### `oinv` (4ファイル / 2種類)
- 版`eed6f250` 11行 / 2ファイル / 最新更新 2026-11-23: `rest_of_me/mp-origin.c`, `yobi/mp-origin.c`
- 版`7b032d18` 6行 / 2ファイル / 最新更新 2026-11-19: `rest_of_me/mp.c`, `rest_of_me/vmp.c`

### `free_basis` (7ファイル / 2種類)
- 版`5bc817f0` 6行 / 6ファイル / 最新更新 2026-11-26: `ECP/bala.c`, `ECP/bbgs2.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c`, `ECP/high_way_star.c` ほか1
- 版`264e8447` 1行 / 1ファイル / 最新更新 2026-11-19: `ECP/ag_cab.c`

### `plane_parse_equation` (2ファイル / 2種類)
- 版`3c21b060` 20行 / 1ファイル / 最新更新 2026-11-19: `FR/ag_decoder.c`
- 版`68f6d315` 18行 / 1ファイル / 最新更新 2026-11-19: `FR/msm.c`

### `gcd` (3ファイル / 2種類)
- 版`ce75f320` 1行 / 2ファイル / 最新更新 2026-11-19: `ECP/ag_cab.c`, `ECP/v2.c`
- 版`226f986b` 11行 / 1ファイル / 最新更新 2026-11-19: `FR/mp-one.c`

### `goppa_syndrome` (2ファイル / 2種類)
- 版`8ee0497c` 16行 / 1ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/et.c`
- 版`7f2f0ef5` 16行 / 1ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/unified_codes.c`

### `basis_count` (6ファイル / 3種類)
- 版`f73b975c` 5行 / 4ファイル / 最新更新 2026-11-19: `ECP/bala.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c`, `ECP/space.c`
- 版`e70bc8cb` 5行 / 1ファイル / 最新更新 2026-11-26: `ECP/bbgs2.c`
- 版`3c3cb797` 1行 / 1ファイル / 最新更新 2026-11-20: `ECP/high_way_star.c`

### `basis_xmax` (6ファイル / 3種類)
- 版`bf2bec0a` 5行 / 4ファイル / 最新更新 2026-11-19: `ECP/bala.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c`, `ECP/space.c`
- 版`4ea6dc18` 4行 / 1ファイル / 最新更新 2026-11-26: `ECP/bbgs2.c`
- 版`1493c989` 1行 / 1ファイル / 最新更新 2026-11-20: `ECP/high_way_star.c`

### `build_ab_basis` (6ファイル / 3種類)
- 版`0ca1b960` 5行 / 4ファイル / 最新更新 2026-11-19: `ECP/bala.c`, `ECP/bbgs_ecp.c`, `ECP/binary_ag.c`, `ECP/space.c`
- 版`ebdeef0c` 5行 / 1ファイル / 最新更新 2026-11-26: `ECP/bbgs2.c`
- 版`635b51d7` 2行 / 1ファイル / 最新更新 2026-11-20: `ECP/high_way_star.c`

### `code_free` (5ファイル / 2種類)
- 版`e80c3350` 6行 / 3ファイル / 最新更新 2026-11-23: `ECP/divclass.c`, `ECP/equ.c`, `yobi/core.c`
- 版`919397dd` 1行 / 2ファイル / 最新更新 2026-11-19: `FR/myu.c`, `SV/forney.c`

### `pmul` (2ファイル / 2種類)
- 版`69af2e8f` 15行 / 1ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/et.c`
- 版`502ecc93` 15行 / 1ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/unified_codes.c`

### `check_word` (3ファイル / 3種類)
- 版`7d69ab83` 7行 / 1ファイル / 最新更新 2026-11-24: `ECP/suzuki_basic.c`
- 版`1660b41a` 6行 / 1ファイル / 最新更新 2026-11-24: `ECP/suzuki_multipoint.c`
- 版`b57aeb64` 9行 / 1ファイル / 最新更新 2026-11-24: `SV/miura_basic.c`

### `inH` (5ファイル / 2種類)
- 版`cf96906a` 1行 / 3ファイル / 最新更新 2026-11-22: `FR/aha.c`, `FR/bbgs_toric.c`, `FR/fr71.c`
- 版`c4fd9274` 5行 / 2ファイル / 最新更新 2026-11-22: `FR/multi.c`, `FR/vx.c`

### `fr_axpy` (3ファイル / 2種類)
- 版`ddf7c89c` 8行 / 3ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c`
- 版`f29b943c` 4行 / 3ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c`

### `fr_axpyp` (3ファイル / 2種類)
- 版`f0dc6533` 8行 / 3ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c`
- 版`62d23b21` 7行 / 3ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/noizy.c`, `ag_frvote_external_api/noizy3.c`, `ag_frvote_external_api/unified_codes.c`

### `Tp` (7ファイル / 2種類)
- 版`30bb1bee` 1行 / 5ファイル / 最新更新 2026-11-22: `FR/aha.c`, `FR/bbgs_toric.c`, `FR/fr71.c`, `FR/multi.c`, `FR/vx.c`
- 版`f5c8a17b` 1行 / 2ファイル / 最新更新 2026-11-22: `FR/synd.c`, `FR/zin.c`

### `mlt` (3ファイル / 2種類)
- 版`44984934` 7行 / 2ファイル / 最新更新 2026-11-23: `rest_of_me/mp-origin.c`, `yobi/mp-origin.c`
- 版`15eb4a5b` 7行 / 1ファイル / 最新更新 2026-11-23: `yobi/chash-p.c`

### `print_times` (3ファイル / 2種類)
- 版`db5f80c3` 7行 / 2ファイル / 最新更新 2026-11-22: `FR/vote.c`, `FR/vote_fast.c`
- 版`42f4f3b4` 7行 / 1ファイル / 最新更新 2026-11-19: `FR/sakatax.c`

### `padd` (2ファイル / 2種類)
- 版`82d346e8` 10行 / 1ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/et.c`
- 版`7edccf16` 10行 / 1ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/unified_codes.c`

### `ginv` (6ファイル / 3種類)
- 版`da29ce17` 1行 / 3ファイル / 最新更新 2026-11-23: `ECP/ag_cab.c`, `ECP/v2.c`, `yobi/curve.c`
- 版`675692ab` 1行 / 2ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c`
- 版`b7ba4ea0` 3行 / 1ファイル / 最新更新 2026-11-19: `FR/mp-one.c`

### `gmul` (6ファイル / 3種類)
- 版`7977feb9` 1行 / 3ファイル / 最新更新 2026-11-23: `ECP/ag_cab.c`, `ECP/v2.c`, `yobi/curve.c`
- 版`d255b7b2` 3行 / 2ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c`
- 版`109758b9` 3行 / 1ファイル / 最新更新 2026-11-19: `FR/mp-one.c`

### `pcopy` (3ファイル / 2種類)
- 版`d167cd49` 5行 / 2ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c`
- 版`367b087a` 1行 / 1ファイル / 最新更新 2026-11-19: `SV/forney.c`

### `fr_free` (2ファイル / 2種類)
- 版`3988e613` 5行 / 1ファイル / 最新更新 2026-11-19: `FR/miu.c`
- 版`4ca925c2` 6行 / 1ファイル / 最新更新 2026-11-19: `FR/mp-one.c`

### `add_term` (2ファイル / 2種類)
- 版`cd481228` 5行 / 1ファイル / 最新更新 2026-11-19: `ECP/ag_cab.c`
- 版`a1c460ee` 3行 / 1ファイル / 最新更新 2026-11-26: `sakusaku.c`

### `divisor_degree` (3ファイル / 2種類)
- 版`36902189` 3行 / 2ファイル / 最新更新 2026-11-22: `FR/multi.c`, `FR/vx.c`
- 版`988e725b` 3行 / 1ファイル / 最新更新 2026-11-19: `ECP/equ.c`

### `gdiv` (3ファイル / 2種類)
- 版`327813ee` 1行 / 2ファイル / 最新更新 2026-11-26: `ag_frvote_external_api/et.c`, `ag_frvote_external_api/unified_codes.c`
- 版`0562415c` 3行 / 1ファイル / 最新更新 2026-11-19: `FR/mp-one.c`

### `build_h_basis` (2ファイル / 2種類)
- 版`694d5acc` 4行 / 1ファイル / 最新更新 2026-11-26: `ECP/bbgs2.c`
- 版`a5b564aa` 2行 / 1ファイル / 最新更新 2026-11-20: `ECP/high_way_star.c`

### `eval_monomial` (2ファイル / 2種類)
- 版`09d9e16f` 3行 / 1ファイル / 最新更新 2026-11-24: `ECP/suzuki_basic.c`
- 版`6c86cefa` 3行 / 1ファイル / 最新更新 2026-11-24: `SV/miura_basic.c`

## 5. C: 4種類以上の版がある

| 関数 | ファイル数 | 版の数 | 最大行数 | 備考 |
|---|---:|---:|---:|---|
| `ag_frvote_run` | 5 | 5 | 1002 | 引数は同じ |
| `feng_rao_reduce` | 27 | 8 | 158 | シグネチャも不一致 |
| `poly_setup` | 14 | 4 | 280 | シグネチャも不一致 |
| `resolve_by_values` | 28 | 4 | 118 | シグネチャも不一致 |
| `gf_init` | 53 | 15 | 60 | シグネチャも不一致 |
| `decode_fr` | 23 | 9 | 136 | シグネチャも不一致 |
| `decode` | 14 | 10 | 217 | シグネチャも不一致 |
| `bms_run` | 23 | 4 | 130 | シグネチャも不一致 |
| `vote_position` | 22 | 5 | 123 | 引数は同じ |
| `enumerate_points` | 45 | 10 | 49 | シグネチャも不一致 |
| `nullspace` | 27 | 12 | 72 | シグネチャも不一致 |
| `decode_fr_vote` | 11 | 4 | 157 | 引数は同じ |
| `usage` | 30 | 26 | 55 | シグネチャも不一致 |
| `decode_fr_vote_pass` | 8 | 4 | 194 | 引数は同じ |
| `decode_bms` | 23 | 6 | 57 | シグネチャも不一致 |
| `solve_unique` | 10 | 5 | 127 | シグネチャも不一致 |
| `synd` | 29 | 4 | 38 | シグネチャも不一致 |
| `fr_decode` | 4 | 4 | 252 | シグネチャも不一致 |
| `error_from_syndrome` | 7 | 5 | 140 | シグネチャも不一致 |
| `build_basis` | 14 | 7 | 64 | シグネチャも不一致 |
| `fr_run` | 12 | 5 | 35 | シグネチャも不一致 |
| `rref` | 10 | 8 | 37 | シグネチャも不一致 |
| `gf_mul` | 26 | 9 | 13 | シグネチャも不一致 |
| `gf_pow` | 25 | 8 | 12 | シグネチャも不一致 |
| `gpow` | 26 | 5 | 10 | シグネチャも不一致 |
| `synd1` | 28 | 4 | 8 | シグネチャも不一致 |
| `rnd` | 34 | 7 | 6 | シグネチャも不一致 |
| `now` | 39 | 4 | 5 | 引数は同じ |
| `random_codeword` | 8 | 4 | 21 | シグネチャも不一致 |
| `parse_int` | 11 | 4 | 14 | シグネチャも不一致 |
| `in_code` | 9 | 4 | 16 | シグネチャも不一致 |
| `gf_inv` | 25 | 8 | 4 | シグネチャも不一致 |
| `terms` | 5 | 4 | 17 | シグネチャも不一致 |

## 6. 完全に同一のファイル (7組)

ファイルごと同一なので、旧版の位置を残したまま片方を共通化先への参照に置き換えられる。

- `ECP/mkbase2.h` = `FR/mkbase2.h`
- `FR/hermite.c` = `rest_of_me/mp-x.c`
- `FR/bbgs_decode.c` = `yobi/bbgs_decode.c`
- `sakusaku.c` = `yobi/sakusaku.c`
- `FR/myu.c` = `SV/miura.c`
- `ag_frvote_external_api/koda.c` = `ag_frvote_external_api/reelmuller.c`
- `FR/sweet.c` = `yobi/aha.c`
