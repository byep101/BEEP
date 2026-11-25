# RosC 第二阶段研究包

日期：2026-11-18，Asia/Tokyo。基准提交：`467e9b9fa398e6b82450bdfa5b5e10615c280fb0`。

本包继续第一阶段之后的家族范围与 FG-loop 审查。已完成：冻结输入校验、独立 Neff/权重复算、全参考位点和 FG-loop 诊断、5 个结构共 12 条链的作者编号映射、参考基因区段核对、两棵探索性 FastTree 树及拓扑敏感性比较。未运行 MIp/DCA；未完成新 MSA、含 RosD 的正式树或候选基因邻域审查。

关键结果：250×382；Neff=136.117385；L176 为 151/250 有残基、99/250 gap，加权占有率 0.541328。9VGN 三条链的 176 均无 CA 坐标。两棵探索性树共有 219/247 个分裂，标准化 RF=0.113360。所有结果仍属于暂定 RosC-preferred P450 集合。

## 文件

- `results/summary.json`、`results/run_manifest.json`：本次实测、来源哈希和命令。
- `results/tables/`：候选、位点、结构、邻域和 BGC 复核表。
- `results/trees/`：两棵已执行的探索性树和日志，未加入 RosD。
- `results/figures/`：占有率和缺口图。
- `source/`：从固定提交读取的相关原始材料；不构成整个仓库副本。
- `RosC_Stage2_Manual.md`：研究手册文本；可编辑 Word 手册单独提供。
- `tools/FastTree.c`：作者发布的 FastTree 源代码，保留其原始许可证。来源 https://github.com/morgannprice/fasttree ，Git blob `2db352be51a7b659f3289942a1dc4999a4649337`。

## 复现已执行部分

在解压目录内运行。需要 Python 3.10+、NumPy、pandas、Matplotlib 和 gcc。

```bash
python3 -m unittest test_stage2.py -v
gcc -O3 -o tools/FastTree tools/FastTree.c -lm
python3 analyze_stage2.py --source-root source --out results_reproduced --fasttree tools/FastTree
```

脚本遇到已存在的输出目录会停止。结果表中的加权占有率使用冻结模型权重，绝不据此自动改变模型。结构解析只把原始记录明确映射的天然作者编号 22–405 当作参考位置，表达标签被排除；9VGN 允许记录的 P107S/L176Q 构建体差异。

## 执行下一步

确认 WSL 安装 MAFFT 与 IQ-TREE 2 后：

```bash
bash run_followup_wsl.sh followup_alignment_phylogeny_v1
```

此脚本尚未在本次环境运行。它准备相同 250 条序列的 L-INS-i 对齐、逐序列原始位置比较、另加 RosD 的树专用对齐，以及 IQ-TREE 正式树。仅 `prepare_followup.py inputs` 的真实输入准备已经执行核对；Bash 通过语法检查，比较器通过合成检查。

`BGC_review_queue.tsv` 是 16 条候选加一个参考的优先队列，不是 curated 集合；`BGC_review_all_candidates.tsv` 包含全部 249 条候选。WP_ 记录可能对应多个基因组，应按蛋白 accession、assembly、核酸位置逐实例记录。参考 AB740326.1 是局部区段，rosAI 为部分 CDS，不能代表完整 BGC。

原阶段保持冻结，所有阈值未修改；本包不自动下载新序列、不作自动功能分类、不改写 GitHub。下一步仍需对齐复核、功能分群与 BGC 证据审查，之后才决定 MIp/DCA 的输入与解释范围。

## 校验

`PACKAGE_SHA256SUMS.tsv` 记录包内全部文件（不含其自身）的 SHA256；`source_inventory.json` 记录固定提交中各源文件的 Git blob SHA。请勿把 Git blob SHA 与 SHA256 混用。`results/SHA256SUMS.tsv` 为分析输出清单。
