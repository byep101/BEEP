# RosC 共进化分析记录

[第二阶段：对齐、系统发育与基因邻域复核](round2_alignment_phylogeny_20261124/README.md) 于 2026-11-24—25 推进。同批序列 L-INS-i 重比对已完成，L176 的对应有 226/250 条发生变化；248/249 条候选获得可核对翻译的基因组代表实例。新增 TylI 比较显示 12 条偏 RosC、87 条偏 TylI、150 条处于分数边界，家族功能范围仍未确认。正式树状态及全部证据以第二阶段报告为准，MIp/DCA 尚未运行。

[第一轮 homolog / MSA / Neff](round1_homolog_neff_20261116/README.md) 已于 2026-11-16 完成。暂定 RosC-preferred 模型包含 250 条序列、382 个位点，Neff=136.117385，Neff/L=0.356328。深度达到项目规划阈值，RosC 功能分群与 BGC 验证仍为 HOLD，尚未运行 MIp/DCA。L176 因占有率 60.4% 被移出最终 focus 模型，是下一阶段必须检查的限制。

- `round1_homolog_neff_20261116/`：独立 run、原始检索、筛查、MSA、权重、验证、报告和审计包。
- `round2_alignment_phylogeny_20261124/`：重比对、FG loop 对应检查、正式树运行记录、249 条候选邻域与 TylI 比较、综合证据及核验。
- `toolkit_stage2_20261118/RosC_stage2_package/`：用户提供的第二阶段研究包，原始文件保持不变。
- `toolkit_v1/RosC_Stage1_Toolkit/`：用户提供的工具包原始代码及测试，未经改动。
- `scripts/`：检索、参考核验、原工具包运行包装、独立验证与归档脚本。

参考编号固定使用 BAM35932.1 / `RosC_REF_BAM35932.1`；RosD BAM35933.1 仅作筛查对照。新的输入批次或方法修改应使用新的 run 目录，保留本次冻结结果。
