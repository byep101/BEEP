# RosC Stage 1 - homolog / MSA / Neff only

中文 Word 操作手册中的命令与此工具包配套。包内参考 FASTA 仅用于测试；正式实验必须使用 GitHub 中 `rosc_project/data/raw/ncbi/` 下的 RosC / RosD 原始参考文件。工具包仅依赖 Python 3.10 标准库；执行 BLAST 和 MSA 需要在你的 WSL 安装 BLAST+ (`blastp`, `makeblastdb`) 与 MAFFT。

## 不修改已有文件

三个子命令的输出均使用新目录，如果目录已经存在就停止；原始 FASTA、BLAST Hit Table、已有 TamI/TxtC/RosC 数据和仓库 README 均不会被修改。不执行 MIp/DCA。

## 标准操作示例

```bash
REPO="$HOME/projects/BEEP"                       # 必须改为你实际的 BEEP 工作树
RUN="$REPO/rosc_project/coevolution/round1_homolog_neff_20261116"
KIT="$HOME/rosc_stage1_toolkit"                     # 解压工具包的真实目录
mkdir -p "$RUN/01_search"
# 从 NCBI Protein BLAST 下载 complete-sequence FASTA，并放到：
# "$RUN/01_search/RosC_clusteredNR_batch01.fasta"
python3 "$KIT/rosc_stage1.py" normalize \
  --rosc "$REPO/rosc_project/data/raw/ncbi/BAM35932.1_RosC_Micromonospora_rosaria_IFO13697.fasta" \
  --rosd "$REPO/rosc_project/data/raw/ncbi/BAM35933.1_RosD_Micromonospora_rosaria_IFO13697.fasta" \
  --inputs "$RUN/01_search/RosC_clusteredNR_batch01.fasta" \
  --out "$RUN/02_intake"
python3 "$KIT/rosc_stage1.py" screen \
  --intake "$RUN/02_intake" --out "$RUN/02_intake/screen" --threads 4
python3 "$KIT/rosc_stage1.py" msa-neff \
  --fasta "$RUN/02_intake/screen/rosc_provisional_plus_ref.faa" \
  --reference "$RUN/02_intake/rosc_ref.faa" \
  --out "$RUN" --threads 4
cat "$RUN/05_qc/Neff_QC_summary.json"
```

## 科学与技术边界

- 这套脚本为了先做可行性初筛，只保留“数值 QC 通过、RosC 相对 RosD bitscore 较高”的**暂定**同源候选，并把不明确记录隔离审查；它**不能证明** RosC 同功能、直系同源或者 BGC 一致性。
- 真实 BLAST `qcovs` 是使用本地 `blastp` 通过明确列顺序重新计算的，不信任网页 CSV 第13列的猜测。BLAST 查询使用 RosC 与 RosD 两个 reference，RosD 只作为阴性/旁系同源筛选对照。
- 三个 anchor E283/R286/C354 用于 RosC 初筛；P107、L176 和 S248 等候选位点不要求跨同源序列完全保守。
- `Neff/L >= 0.3` 只是本项目的技术规划目标，不是“可以证明功能”或“DCA 可靠”的标准。
- `weights.txt` 是按 θ=0.8、共同有效位点 ≥70%、包含自身的 1/邻居数生成。内部 Python 权重计算适合最多 1500 条序列；更大数据集请使用经独立验证的优化版实现。
- MIp/DCA 应在之后进行系统发育、RosC/RosD 功能分群和 BGC 邻域验证，再确认是否运行。

## 测试

```bash
python3 tests/smoke.py
python3 tests/integration_mock.py
```

这些合成数据测试只验证代码行为，不代表研究结论。
