# plmc 参数格式核验说明

最终独立核验增加了二进制内容检查。初次适配依据 read_params.m 的变量名将字段 12 当作原始权重，因此检查失败；核对本地 src/plm.c 的 OutputParametersFull 后确认，实际写入的是 1/(weight × scale)，默认 scale=1。字段 5 保存配置的迭代上限 100，并非真实迭代数；真实日志结束于第 77 次。

已按写出函数修正核验并保留源文件与哈希，外部权重、二进制中的逆权重和 Neff 一致。该修正只影响核验适配；MIp、DCA、排名及结构计算未重跑。read_params.m 和写出函数均存于 logs/plmc_source/。
