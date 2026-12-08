# BEEP To-Do

最終更新日: 2026-12-08

## Phase 0: リポジトリ整理

- [x] 文字化けしていた root `README.md` を、読めるプロジェクト概要に置き換える。
- [x] 文字化けしていた root `todo.md` を、現在の進捗に合わせたタスクリストに置き換える。
- [x] root の主要 Markdown を日本語で統一する。
- [x] `concept.md` を研究概要と作業仮説・直近方針をまとめるコンセプト文書として維持する。
- [x] TxtC の 2026-11-10 拡張解析を `coevolution/round1_expanded_20261110/` に分離し、round-one pilot snapshot と混在しないようにする。
- [x] root `metadata/` に core dataset v0.1 の master CSV と体系別 normalized row を追加する。

## Phase 1: Benchmark データセット基盤

- [x] `tami_project` を標準化データセット構造で作成する。
- [x] TamI の raw data を収集する: MIBiG、NCBI FASTA、UniProt FASTA、PDB/mmCIF。
- [x] TamI の metadata CSV、data collection log、literature note、validation checklist を作成する。
- [x] `txtc_project` を `tami_project` と同じ基本構造で作成する。
- [x] TxtC の raw data を収集する: MIBiG、NCBI FASTA、UniProt FASTA、PDB/mmCIF。
- [x] TxtC の metadata CSV、data collection log、literature note、validation checklist を作成する。
- [x] TxtC の AAW49320.1 と Q8VS75 の配列差分を記録する。
- [x] TamI、TxtC、RosC、MpaDE_MpaD を横断する root-level master CSV を作成する。
- [x] RosC/RosD、MpaD/MpaE/MpaDE を追加するための最低限の metadata fields を確定する。

## Phase 2: データセット検証

- [x] TamI: NCBI と UniProt の配列一致を確認する。
- [x] TamI: Leu101、Leu244、Leu295 が 6XA2/6XA3 構造中で確認できることを検証する。
- [x] TxtC: MIBiG BGC0000444.5 の parse result と source status を確認する。
- [x] TxtC: AAW49320.1 と Q8VS75 の長さ、および mismatch positions を確認する。
- [x] TxtC: Ser280 と Thr385 が 6F0B/6F0C 構造中で確認できることを検証する。
- [x] TxtC の下流解析で使う残基番号体系を決める。Q8VS75/PDB numbering を構造マッピング基準とし、AAW49320.1 は BGC/NCBI anchor として二列 mapping で保持する。
- [ ] candidate residue を benchmark residue に昇格できる条件を短く定義する。

## Phase 3: 次の Benchmark 系

- [x] RosC/RosD の対象 BGC、protein IDs、PDB availability、文献証拠を確認し、master CSV に統合する。
- [x] `rosc_project` の初期構造を作成する。
- [x] MpaD、MpaE、MpaDE を一つの fusion/domain 比較体系として扱う方針を決め、master CSV に統合する。
- [x] `mpade_mpad_project` の初期構造を作成する。
- [x] 新規系ごとに、MIBiG、NCBI、PDB または literature の source URLs を master log に記録する。
- [x] 新規系ごとに、metadata CSV、data collection log、validation checklist を共進化解析より前に作成する。

## Phase 4: MSA と共進化 MVP

- [x] 最初の解析対象を TamI と TxtC の並行 pilot に決定する。
- [x] homolog search strategy を定義する: local Swiss-Prot/Bacteria、E-value 1e-20、identity 25–95%、coverage 70%以上、最大500件。
- [x] full-length MSA と tree-building 用 smart-gap trimmed MSA を作成する。
- [ ] catalytic-domain MSA を追加する。
- [x] pilot MSA quality metrics を記録する: sequence count、gap fraction、coverage、conserved P450 motif alignment、reference residue mapping。
- [x] TamI: 最終共進化用セットを拡張した後に Neff を算出する。457 配列 × 401 位置、Neff=190.20、Neff/L=0.474（目標 0.3 達成）。2026-10-20。
- [x] TamI: 最初の軽量 baseline として MIp/APC を実行する。80,200 pair。2026-10-20。
- [x] TamI: DCA (plmc) を実行する。80,200 pair。最適化状態は `MINIMUMSTEP`（未収束扱い、`scores_generated_optimization_review`）。2026-10-20。
- [ ] TamI: DCA の最適化状態を構造マッピング・BGC 証拠と併せて再確認する。MIp/DCA の top20 重複は 4/20、top50 は 10/50。
- [x] TamI: 2026-12-07 構造検証で全75,137適格対を6XA2/6XA3にmappingし、配列間隔一致nullと3回のDCA診断を保存する。全診断ROUNDING_ERRORのため収束問題とBGC確認は継続。入口は `tami_project/coevolution/structure_validation_20261207/README.md`。
- [x] TxtC: 拡張 broad-P450 set で探索的 Neff/MIp/DCA と構造接触解析を実行し、run を独立保存する。TxtC orthology 未確認、plmc は `MAXIMUMITERATION` のため biological conclusion には使わない。
- [ ] TxtC: TxtC/TxtE paralog と BGC context を確認した curated homolog set を作り、Neff/MIp/DCA を再実行する。現行 broad-P450 run は curated ortholog set の代替にしない。
- [ ] TamI: 新規追加配列の TamI orthology と BGC 近傍を確認する（現状は P450 注釈、数値 QC、motif のみ）。
- [x] pilot 解析コマンドと parameter を、再実行可能な script、config、IQ-TREE log に保存する。
- [x] RosC: 同一250配列の L-INS-i 再アラインメント、残基索引による FG loop 感度確認、診断用 Neff 再計算を完了する。L176 は 226/250 配列で対応が変化。
- [x] RosC: 全249候補のゲノム位置を調査し、248候補の代表 CDS と翻訳を検証する。残る1候補は IPG の位置情報なしとして明記する。
- [x] RosC: TylI を近縁機能対照として追加し、全候補の比較表と探索樹を保存する。RosC偏好12、TylI偏好87、境界150。自動的な機能認定は行わない。
- [x] RosC: 2026-11-27改訂計画に基づき、既存候補池の安定コア250×313で探索的MIp/DCA、同集合比較、九位点表、9VGM A鎖接触と3図を完成し、独立検証後に凍結する。Neff=118.608896、Neff/L=0.378942。DCAはROUNDING_ERROR、機能特異性はHOLD。入口は `rosc_project/coevolution/round1_scoring_freeze_20261127/README_FINAL.md`。
- [ ] RosC第2輪: KC207・ACA25 と他の macrolide 途径の完全な近傍比較、curated family、FG loop/L176対応、最適化・正則化感度を検討する。首輪の探索的スコアとは分離し、第2段階の正式樹状態は既存runレポートで追跡する。
- [x] MpaD: 融合参考52–501、E364/R367/C449、Pfam 37.0の参照ドメイン陽性対照を検証する。
- [x] MpaD: UniProt双ドメイン注釈21件を別バッチで確認し、既知AndK除外前後のMSA/Neffを独立復核する。除外後は8×446、Neff=4.166667、Neff/L=0.00934230でHOLD。MIp/DCA未実行。
- [x] MpaD: 同じRIDのRefSeq500件と完成済み既定モデルを凍結bundleから回収し、accession.version・全長・MSA・重みを独立核証する。既定8×445、Neff=3、HOLD。
- [x] MpaD: 証拠合併14×446（HOLD）と広義真菌P450背景480×437を区別し、全95,266対のMIp再計算、DCA全対差分、12対共識の再現性を核証する。最適化収束は未確認。
- [x] MpaD: AF v6で12共識対と各方法Top100を再計算し、四体系50共識対の統計・幾何表、構造叠合と局所対応誤差を保存する。探索的な構造比較として扱う。
- [ ] MpaD: CYP631B4/C2の文献対照、単ドメイン候補、BGC近傍を照合し、多様な独立同源を追加する。AndKなど別経路の機能証拠を新規review runで管理する。

## Phase 5: 構造マッピング

- [x] TamI の共進化スコアを 6XA2 と 6XA3 にマッピングする。2026-12-07、両構造A鎖の全適格対、欠損座標、接触率、基質/Fe距離を記録。
- [ ] TxtC の共進化スコアを Q8VS75/PDB numbering で 6F0B と 6F0C にマッピングする。
- [ ] region、PDB availability、ligand/heme proximity、literature support を含む residue annotation table を作成する。
- [ ] SRS、BC loop、FG loop、substrate channel、heme-proximal residues をどのように score 化するか決める。

## Phase 6: 候補残基ランキング

- [ ] DCA/MIp rank、structure priority、literature support、uncertainty penalty を含む初期 FDetR scoring table を設計する。
- [ ] TamI の既知残基を用いて、ranking が既知の機能残基または pocket residue を回収できるか確認する。暫定: Leu101/Leu244/Leu295 は MIp/DCA とも residue top20 に入らない（MIp rank 253/238/105、DCA rank 363/157/73）。
- [ ] TxtC を用いて、dynamic/conformational-switching residue を過剰解釈せずに扱えるか確認する。
- [ ] 最初の candidate-residue report を Markdown 形式で作成する。

## 現在の優先事項

1. RosC の [首輪探索的結果](rosc_project/coevolution/round1_scoring_freeze_20261127/README_FINAL.md) は凍結済み。第2輪は機能範囲、FG loop/L176 と最適化感度を独立に検討する。MpaDの[広義背景スコア・四体系比較](mpade_mpad_project/coevolution/replay_integration_20261208/README.md)は復核済み。次はCYP631/BGC証拠による機能範囲の確認・深度拡張と、別runでのDCA精度・線探索診断を優先する。
2. TxtC は `coevolution/round1_pilot/` と `coevolution/round1_expanded_20261110/` を分けて保持する。Q8VS75/PDB numbering と AAW49320.1 BGC anchor の対応を保ち、expanded broad-P450 run の限界を README に明記する。
3. TamI: [構造検証とDCA再確認](tami_project/coevolution/structure_validation_20261207/README.md) を完了。次はDCAの数値安定性・収束条件とTamI orthology/BGC近傍の確認。H297–L321、T299–L399、およびDCA単独で回収したL295–I400を証拠付き候補として維持する。
