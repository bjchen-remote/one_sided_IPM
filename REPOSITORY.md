# 代码与复现范围

日常演化从 [main.m](main.m) 进入。`src/+ipm_cr` 实现空间离散、时间推进、固定原墙规范、换网格与保存。构建和监督工具计入 [30 文件清单](docs/ARCHITECTURE.md)。[研究算法](research/README.md) 单向调用求解器，主程序不加载研究目录。`server/` 提供特定集群的启动包装，`tests/` 提供独立验证。

[原始 Gaussian 初值](data/initial.json) 引用仓库已有的固定原墙参考，`data/mesh.json` 提供已有的网格配置。自定义输入可经 `main(c,@(x,y) ...)` 提供。每个新算例使用单独的输出目录。研究者自行生成轨道、稳态近似和模态，仓库不提供研究检查点、训练权重、轨道或预编译 MEX。

[当前验证范围](docs/VALIDATION.md) 与 [部署验收要求](docs/MAINLINE_REQUIREMENTS.md) 分开记录。复现旧结果请固定生成该结果时的代码、配置、网格与输入。旧接口见 [迁移表](docs/CLEANUP.md)，旧算法和图示的来源见 [历史索引](test/README.md)。
