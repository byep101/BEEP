MpaD reference — broad fungal P450 background / 2026-12-08
在四体系比较中沿用 12 月 4 日冻结基线。frozen_Top50_shared.tsv 的模型与参考坐标均为 1-based。
MIp、CN、MIp_rank、DCA_rank 来自 12 月 4 日冻结结果。replay_ 前缀的名次来自 12 月 8 日重复运行。
min_heavy_A 取 AF-I7LRH3-F1 v6 的 A 链；contact_le5A 为距离 ≤5 Å；pLDDT_i/j 是两个端点的局部置信度。
replay_scores/ 收录本次两种方法的完整分数、运行日志、排名、外部权重、坐标映射与 TopK 交集。
replay_check.json 保存冻结和复算的对照值。MpaD 功能证据限定集合保持 HOLD。
replay_mpad.sh 用法与环境参见操作手册第 3 页；脚本从冻结包导入的 BEEP 工作副本读取输入。
还原输入和脚本版本：af3583833e69d57dadb0af2d0d8fa8a385d22a8e。
在此目录用 sha256sum -c SHA256SUMS 可校验本包。