> 2026-12-08更新：该RID的完成结果已从冻结提交恢复并独立核验。最新入口为[已完成RefSeq快照](../round1_refseq_completed_20261204/README_FINAL.md)和[整合报告](../replay_integration_20261208/README.md)。以下文字记录的是此前的本地等待历史。

# RefSeq 主批次恢复记录

本文件记录 2026-12-04 的恢复过程，**不是最终分析结果**。最新执行状态见 `execution_status.json`，最新服务端搜索状态见 `url_api/search_record.json`。如已生成，最终判定以 `analysis/decision.json` 和 `README_FINAL.md` 为准。

恢复时目录只有已校验参考、查询和零字节 `hits.partial.xml`，没有完整同源结果。重新尝试 BLAST+ 2.12.0 的 `blastp -remote` 后仍无输出，本次客户端以 SIGTERM 结束。之后提交了单独的官方 URL API 搜索：RID **H4B37NZA014**，UTC 2026-12-04 02:58:47，RefSeq Protein / Fungi `txid4751[ORGN]`，E-value 1e-20，SEG 开启，最多500个目标。实际参数、原始响应和历次状态查询均归档在 `url_api/`。

截至本恢复记录写入时，服务端仍为 `WAITING / Searching`。这既不是零命中，也不是有效的深度不足判定；在完整结果、MSA 和权重产生前，不报告此批次的 N、L、Neff 或 GO/HOLD。

参考为 DAA35181.1（853 aa），比较窗口52–501，锚点E364/R367/C449。Pfam37.0原始库已按官方MD5和gzip完整性校验，参考P450和水解酶阳性对照通过，详见 `reference_domain_control/result.json`。

`run_stage1.py` 只恢复已存在的 RID，后续自动接续原始 XML2 下载、保真 XML1 归一化、完整蛋白下载、结构域筛选和 MSA/Neff。完整蛋白必须按精确 accession.version 和 XML 记录长度核验。邮箱从 Git 忽略的本地联系文件读取，不写入公开报告。

恢复命令（先确认没有同一流程仍在运行；在WSL的BEEP根目录执行）：

```bash
python3 mpade_mpad_project/coevolution/scripts/run_stage1.py
```

若脚本因本地等待上限退出，保留同一 RID 和所有下载，不重新提交。NCBI结果取回及分析完成后执行：

```bash
python3 mpade_mpad_project/coevolution/scripts/validate_stage1.py
python3 mpade_mpad_project/coevolution/scripts/finalize_stage1.py
python3 mpade_mpad_project/coevolution/scripts/finalize_supplements.py
```

UniProt补充池及其AndK证据排除版本已另行完成、独立复核并冻结，均为HOLD；见 [项目索引](../README.md)。这些结果不替代本RefSeq批次的正式判定。
