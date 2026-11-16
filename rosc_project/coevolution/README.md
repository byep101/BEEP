# RosC 共进化分析记录

[第一轮 homolog / MSA / Neff](round1_homolog_neff_20261116/README.md) 已于 2026-11-16 完成。暂定 RosC-preferred 模型包含 250 条序列、382 个位点，Neff=136.117385，Neff/L=0.356328。深度达到项目规划阈值，RosC 功能分群与 BGC 验证仍为 HOLD，尚未运行 MIp/DCA。L176 因占有率 60.4% 被移出最终 focus 模型，是下一阶段必须检查的限制。

- `round1_homolog_neff_20261116/`：独立 run、原始检索、筛查、MSA、权重、验证、报告和审计包。
- `toolkit_v1/RosC_Stage1_Toolkit/`：用户提供的工具包原始代码及测试，未经改动。
- `scripts/`：检索、参考核验、原工具包运行包装、独立验证与归档脚本。

参考编号固定使用 BAM35932.1 / `RosC_REF_BAM35932.1`；RosD BAM35933.1 仅作筛查对照。新的输入批次或方法修改应使用新的 run 目录，保留本次冻结结果。
