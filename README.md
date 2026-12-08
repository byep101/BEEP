# BEEP

BEEP (BGC-Heme Enzyme Evolution Project) は、生合成遺伝子クラスター (BGC) に含まれる heme enzyme、特に細菌および真菌由来 cytochrome P450 を対象とした、標準化データ整理および共進化解析プロジェクトである。

本プロジェクトの目的は、BGC レベルの代謝経路情報、P450 配列の共進化シグナル、三次元構造情報、文献証拠を統合し、機能決定残基 Functional Determinant Residues (FDetR) を推定するための再利用可能な解析基盤を構築することである。

最終更新日: 2026-12-08

## 現在の進捗

- データセット標準化 (TamI, TxtC, RosC, MpaDE_MpaD): v0.1 完了。
- TamI 共進化解析 (round 2): MSA 拡張、Neff、MIp/APC、DCA まで完了（`tami_project/coevolution/`）。最終 MSA は 457 配列 × 401 位置、Neff=190.20、Neff/L=0.474。DCA は `MINIMUMSTEP` で未収束扱い。既知 Leu 位点 (101/244/295) は residue top20 外。詳細は `tami_project/coevolution/TamI_round2_supplemental_search_v1/README_FINAL.md`。
- TxtC 共進化 round-one 拡張解析を 2026-11-10 に実行し、入力・QC・MIp/DCA・構造接触結果を `txtc_project/coevolution/round1_expanded_20261110/` に独立保存。これは broad-P450 の探索結果であり、TxtC-specific 結論ではなく、plmc も `MAXIMUMITERATION` で未収束扱い。
- RosC 首輪探索的スコアリング: 既存候補池の安定コア250配列×313位置、Neff=118.608896、Neff/L=0.378942で MIp/DCA と9VGM構造接触解析を完了。Top20/50/100重複は7/16/32、Spearman=0.732965。DCA は `ROUNDING_ERROR` で未収束扱い、L176は対応不確実性により除外。RosC特異的な機能解釈は引き続き HOLD。独立検証と凍結状態は [首輪最終結果](rosc_project/coevolution/round1_scoring_freeze_20261127/README_FINAL.md) を参照。
- RosC 第2段階: 同一250配列の再アラインメントと249候補のゲノム位置確認を実施し、248候補で CDS 翻訳一致を確認。系統樹とBGC証拠は [第2段階レポート](rosc_project/coevolution/round2_alignment_phylogeny_20261124/README.md) で独立追跡する。
- MpaD: 12月4日凍結コミットを取り込み、12月8日に全95,266対のMIp、MSA重み、凍結・再計算差分、構造接触と四体系の構造対応を独立検証。広義真菌P450背景は480×437、Neff=191.992903、Neff/L=0.439343。Top50共通12対、AF v6予測接触7/12、MIp/DCA各Top50は12/50と24/50。DCAはMINIMUMSTEP/ROUNDING_ERRORで収束未確認。MpaD証拠合併14×446はNeff/L=0.011851でHOLD。詳細は [MpaD統合報告](mpade_mpad_project/coevolution/replay_integration_20261208/README.md)。
- 次段階: RosC の機能範囲、FG loop と最適化の未解決事項を第2輪で検討する。MpaDE_MpaD は CYP631 単ドメイン候補と BGC 証拠による同源集拡張、TxtC は orthology/BGC context と DCA 最適化状態を再確認する。

## 現在の範囲

benchmark データセットの標準化は v0.1 まで完了し、TamI の拡張共進化解析、TxtC の探索的 round-one 解析、RosC の家族・アラインメント・近傍検証を記録済み。今後は構造・BGC 証拠との統合と機能範囲の検証を進める。各解析では出典、ファイル、ハッシュ、配列対応、構造対応を追跡できるデータパッケージを維持する。

現在の core dataset v0.1 統合版に入っている benchmark 系は以下の通り。

| Dataset | BGC / Product | Main P450 | Status | Notes |
| --- | --- | --- | --- | --- |
| `tami_project` | tirandamycin BGC / tirandamycin | TamI | v0.1 complete | 第一 benchmark。NCBI と UniProt の配列は一致し、Leu101, Leu244, Leu295 を既知参照残基として記録済み。 |
| `txtc_project` | thaxtomin BGC / thaxtomin A | TxtC | v0.1 complete | 第二 benchmark。BGC/NCBI 配列と UniProt/PDB 構造配列の由来が異なるため、配列差分表を作成済み。 |
| `metadata/per_system` | rosamicin BGC / rosamicin | RosC | integrated in master v0.1 | FG-loop と変異体情報を含む loop dynamics benchmark。P107S/L176Q、Leu176 FG loop、PDB 9VGM/9VGN/9VGQ/9VGP/9VGO を記録済み。 |
| `metadata/per_system` | mycophenolic acid BGC / mycophenolic acid | MpaDE / MpaD | integrated in master v0.1 | 真菌由来 P450-hydrolase fusion benchmark。MpaDE fusion と MpaD/MpaE domain cross-reference を一行で記録する。 |

今後の候補系として、さらに thalianol、avenacin、ginkgolide などの比較進化系を想定している。

統合版 master CSV は `metadata/core_bgc_p450_dataset_v0.1_master.csv` に置く。体系別の normalized row は `metadata/per_system/` に保存し、各 `*_project/` の原始データパッケージは移動せず保持する。

## リポジトリ構成

```text
BEEP/
  README.md
  todo.md
  concept.md
  metadata/
    core_bgc_p450_dataset_v0.1_master.csv
    data_collection_log_master_v0.1.csv
    validation_checklist_master_v0.1.md
    per_system/
  tami_project/
    data/ metadata/ literature_notes/ manuals/ reports/
    coevolution/           # TamI 共進化解析（索引: coevolution/README.md）
      round1_pilot/        # round 1: 最小キット MIp pilot（pilot MSA/系統樹は metadata/msa/TamI 等）
      round2/              # round 2: 拡張 MSA、Neff、MIp/DCA
        TamI_round2_manual_input/ ... TamI_round2_execution/
        TamI_round2_supplemental_search_v1/   # 最終結果
  txtc_project/
    data/ metadata/ literature_notes/ manuals/ reports/
    coevolution/
      round1_pilot/              # 8-sequence low-depth pipeline snapshot
      round1_expanded_20261110/  # exploratory broad-P450 analysis, separate from the pilot
  rosc_project/                    # coevolution/ に凍結 round 1 と第2段階復核
  mpade_mpad_project/               # MpaD凍結結果・復算監査・四体系構造比較
  config/, scripts/, tests/, reports/
  backup/
```

各 `*_project` ディレクトリは、できるだけ同じ構造で管理する。

- `data/raw/`: MIBiG、NCBI、UniProt、PDB/mmCIF などの未加工ダウンロードファイル。
- `data/processed/`: 後続処理結果、または legacy reference file。
- `metadata/`: コアデータ表、ダウンロードログ、検証チェックリスト、配列対応表。
- `literature_notes/`: 文献証拠、反応機構、benchmark residue の整理。
- `manuals/`: データ整理の操作手順書。
- `reports/`: 進捗報告、会議資料、解析レポート（TamI round 2 Neff レポートを含む）。
- `coevolution/`: 共進化解析を benchmark/round ごとに分けて保存する。pilot、拡張 run は並列に置き、`results/` の下に別の round を重ねない。

## データセットの状態

### TamI

`tami_project` は v0.1 データパッケージとして整備済み。

- MIBiG: BGC0001052.5
- Product: tirandamycin
- Organism: Streptomyces sp. 307-9
- Protein IDs: NCBI ADC79647.1; UniProt D3Y1J3
- Structures: PDB 6XA2, 6XA3
- Benchmark residues: Leu101, Leu244, Leu295

TamI は、residue-level coevolution が既知の機能部位や基質ポケット周辺を回収できるかを確認するための第一 benchmark として用いる。

### TxtC

`txtc_project` は v0.1 データパッケージとして整備済み。

- MIBiG: BGC0000444.5
- Product: thaxtomin A
- BGC organism: Streptomyces turgidiscabies Car8
- BGC protein: NCBI AAW49320.1
- Structure reference: UniProt Q8VS75, Streptomyces acidiscabies 84-104
- Structures: PDB 6F0B, 6F0C
- Candidate mechanism residues: Q8VS75/PDB 番号系における Ser280, Thr385

重要な注意点: AAW49320.1 と Q8VS75 はどちらも 395 aa だが、40 箇所でアミノ酸が異なる。Ser280 は Q8VS75/PDB 番号系では Ser だが、AAW49320.1 の同じ位置では Ala である。残基レベルで解釈する前に、`txtc_project/metadata/TxtC_AAW49320.1_vs_Q8VS75_sequence_mismatches_v0.1.csv` を参照する。

TxtC 共進化の成果は `coevolution/round1_pilot/` (低深度の初期 pipeline snapshot) と `coevolution/round1_expanded_20261110/` (拡張探索 run) に分離する。後者は broad-P450 の探索解析であり、TxtC/TxtE paralog・BGC context の確認と plmc convergence review が完了するまでは TxtC-specific 結果として扱わない。

### RosC

RosC は `metadata/core_bgc_p450_dataset_v0.1_master.csv` の v0.1 統合行として整備済み。

- MIBiG: BGC0002086.3
- Product: rosamicin
- Main literature source: Micromonospora rosaria IFO 13697
- Protein IDs: RosC BAM35932.1; RosD BAM35933.1
- Structures: PDB 9VGM, 9VGN, 9VGQ, 9VGP, 9VGO
- Loop/mutant evidence: Pro107, Leu176 in FG loop, P107S/L176Q mutant

注意点: MIBiG 側の taxonomy は Micromonospora carbonacea で、RosC/RosD の機能・変異体文献は Micromonospora rosaria に基づく。第2段階で直接配列を比較し、RosC は 405 対応位置中 52 置換と MIBiG 側 5 残基の追加を確認した。BGC source と reference sequence source は分けて保持する。

### MpaDE_MpaD

MpaDE_MpaD は `metadata/core_bgc_p450_dataset_v0.1_master.csv` の v0.1 統合行として整備済み。

- MIBiG: BGC0000104.4
- Product: mycophenolic acid
- Organism: Penicillium brevicompactum IBT 23078
- Fusion reference: BK008023.1 / DAA35181.1
- Legacy domain references: mpaD ADY00131.1; mpaE ADY00132.1 from HQ731031.1
- Domain architecture: N-terminal MpaD/CYP631B5 P450 + C-terminal MpaE Zn-dependent hydrolase/lactone synthase

注意点: MpaDE_MpaD は一つの比較体系として記録する。後続解析では full-fusion numbering と P450-domain-only numbering を分けて扱う必要がある。

解析は固定窓52–501に限定する。旧UniProt補足8×446、RefSeq既定8×445、証拠合併14×446、広義背景480×437を区別する。スコアは広義背景のみに属し、MpaDの機能特異性や融合ドメイン間共進化の結果ではない。四体系はMI欠損値処理や重みの分母も異なるため、単純な性能順位にはしない。Pfam envelopeは天然ドメイン境界の実験的決定とは区別する。

## 解析方針

想定する解析パイプラインは以下の通り。

1. BGC/P450 benchmark データセットを整理する。
2. 配列出典、残基番号、構造ファイル、文献証拠を確認する。
3. 各 P450 について homolog set と MSA を構築する。
4. MIp/APC、DCA、EVcouplings を実行する。
5. 共進化スコアを PDB または AlphaFold 構造へマッピングする。
6. BGC context、構造位置、文献証拠、系統特異的置換を統合する。
7. FDetR 候補表および mutation-priority report を作成する。

## データ管理ルール

- ダウンロードした raw file は `data/raw/` に保存し、手動編集しない。
- 各 raw file について、source URL、collection date、file size、SHA256 hash、validation status を `metadata/data_collection_log_*` に記録する。
- 残基番号を benchmark 証拠として使う前に、配列出典の違いや番号対応を明記する。
- 候補残基は保守的に分類する。direct mutant evidence、structure-supported residue、mechanism candidate を区別する。
- 新しい benchmark 系を追加する場合、実際の schema gap が見つかるまでは TamI/TxtC の構造を再利用する。


## TamI / TxtC pilot MSA・系統樹 (2026-08-04)

TamI と TxtC について、reference 確認、local Swiss-Prot/Bacteria homolog 検索、filter、MAFFT full-length MSA、残基・P450 motif QC、smart-gap tree MSA、IQ-TREE ModelFinder + SH-aLRT 1000 + UFBoot 1000 を実行した。結果と制約は `reports/TamI_TxtC_MSA_tree_workflow_v0.1.md`、共通 parameter は `config/p450_phylo_pilot_v0.1.json`、集計値は各 system の `metadata/msa/<System>/msa_tree_summary.csv` に記録している。

TamI は reference を含む 69 配列、TxtC は 44 配列である。TxtC は手順書の pilot 推奨 50 配列を下回るため、最終共進化解析へ進む前により広いデータベースで homolog set を拡張する。

TamI は上記 pilot の後、round 2 で homolog set を拡張し、2026-10-20 に最終 MSA と MIp/DCA を完了した（`tami_project/coevolution/`）。上記 69 配列は pilot 時点の値である。
