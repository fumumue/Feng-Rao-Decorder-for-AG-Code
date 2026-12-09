# Algebraic Geometry Codes — 統合エントリ

このリポジトリは、有限体上の代数幾何符号（AG符号）と古典誤り訂正符号の研究・実験用C実装です。Newton多角形による基底生成、Feng–Rao（FR）/BMS/VOTE復号、シンドローム核による誤り位置探索など、複数の実験系を含みます。

## まず使う統合版

AG符号と古典符号を1つの実行ファイルで切り替える統合ランナーは [`ag_frvote_external_api/unified_codes.c`](ag_frvote_external_api/unified_codes.c) です。リポジトリルートのMakefileからビルドできます。

```sh
make                 # 統合ランナーをビルド
./ag_frvote_external_api/unified_codes --family ag --help
./ag_frvote_external_api/unified_codes --family classical --help
make test            # 実行可能なサブプロジェクトのテスト
make clean           # 生成物を削除
```

OpenMPが利用できない環境では、次のようにビルドします。

```sh
make OPENMP=
```

個別のBBGS Newton基底ツールもビルド・テストできます。

```sh
make bbgs-newton
make test-bbgs
./bbgs_newton_release/bbgs_newton --terms 4 --q 2 --m 3 --out /tmp/bbgs-t4
```

### 統合ランナーの例

```sh
# BBGS AG符号の実験
./ag_frvote_external_api/unified_codes --family ag --curve bbgs --m 6 --errors 5 -fr -n 10

# 古典Reed–Muller符号の実験
./ag_frvote_external_api/unified_codes --family classical --code rm --r 1 --m 8 --errors 20 -fht -n 100

# Newton基底・有理点の前処理（復号は行わない）
./bbgs_newton_release/bbgs_newton --terms 4 --q 2 --m 3 --out /tmp/bbgs-t4
```

## 構成

```text
ag_frvote_external_api/  AG + 古典符号の統合実行ファイルと外部呼び出しAPI
bbgs_newton_release/     独立したBBGS曲線・Newton基底前処理ツール
FR/                      FR、BMS、VOTEおよびNewton多角形系の研究実装
ECP/                     C_ab曲線等の基本復号（ECP）実験
SV/                      Suzuki/Miura曲線の実験
rest_of_me/, yobi/        初期版・派生版・試作コード
 doc/                     理論・曲線・実験についての文書
```

`FR/`、`ECP/`、`SV/` の各ソースは異なる曲線モデルやアルゴリズムを試す独立した研究プログラムです。統合ランナーと同じソースを二重にビルド対象へ取り込むことはしていません。`rest_of_me/` と `yobi/` は旧版・試作として保持し、現行の統合エントリからは呼び出しません。保存方針とファイル一覧は [`archive/README.md`](archive/README.md) を参照してください。

## 重要な注意

- 研究・実験用コードです。暗号用途や本番環境での信頼性を保証しません。
- 実験での復号成功は、すべての入力に対する訂正保証の証明ではありません。
- AG符号で使用できるパラメータは、曲線・有限体・極因子・ビルド上限に依存します。まず `-limits` と `--help-all` を確認してください。
- ルートの `LICENSE` はGNU GPL v3です。

## 実装整理について

このブランチでは、既存コードを壊さずに使い始められるよう、ルートに共通ビルド・テスト入口を設け、統合ランナーを正式な最初の入口として明示しています。各研究プログラムの内部アルゴリズム統合やファイルの物理的な移動は行っていません。旧版・試作はGitの履歴にも保存され、現在は元のパスに残しています。依存関係とテストを確認しながら段階的に移動・共通化するための台帳は `archive/README.md` に記載しています。
