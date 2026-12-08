# MpaDE / MpaD 共进化分析第一轮（2026-12-04）

打开随附 PDF 阅读结论。results/ 内的 MIp、DCA、结构接触和排名全部属于广义真菌 P450 背景集。MpaD 证据合并集冻结在 HOLD 阶段，保留 MSA 和权重。

## 导入已有 BEEP 仓库

本包内的 MpaD_round1.bundle 包含完整研究提交，科学数据与复核脚本的路径都与 BEEP 对应。当前连接没有远端建分支权限，结果保存在可导入提交中。无需覆盖主分支。
- 基线提交：f81f8bc1d284606eb7dde0c20e464160e5e11cf1
- 结果提交：af3583833e69d57dadb0af2d0d8fa8a385d22a8e
- 结果分支：analysis/mpad-round1-20261204

在包含基线提交的 BEEP 克隆根目录、以下载包的实际绝对路径替换下列路径：

```bash
BUNDLE=/实际路径/MpaD_round1.bundle
git bundle verify "$BUNDLE"
git fetch "$BUNDLE" refs/heads/analysis/mpad-round1-20261204:refs/heads/analysis/mpad-round1-20261204
git show analysis/mpad-round1-20261204:mpade_mpad_project/coevolution/round1_freeze_20261204/README_FINAL.md
```

在独立工作目录打开结果：

```bash
git worktree add ../BEEP-mpad-round1 analysis/mpad-round1-20261204
cd ../BEEP-mpad-round1/mpade_mpad_project/coevolution/round1_freeze_20261204
sha256sum -c SHA256SUMS
```

完整提交包括原始 NCBI XML、500 条完整蛋白、各批次筛选经过、权重、所有配对分数、plmc 优化日志、AlphaFold DB v6 原始结构、坐标与接触核验、程序及校验值。每个批次的解释范围见 README_FINAL.md。单精度 plmc 第82次迭代以 MINIMUMSTEP 停止；本轮保留探索性排序和优化器记录。
