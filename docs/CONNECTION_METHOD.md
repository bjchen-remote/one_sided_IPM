# 阶梯核心与极坐标环带

两个重叠张量网格各自持有活动未知量。每次算导数前，`mesh.exchange` 用另一片的活动 donor 和预计算权重填充三层 ghost。两片的活动值各自演化。样条弱导数使用本片原生轴。对完整场先求水平导数，再同步源项，随后由 `ctx.velocity` 调用同一套 Poisson 因子。解析背景分拆的源装配见 [完整 RHS](ARCHITECTURE.md)。

跨网格转移由 `mesh.transfer` 完成，与单次 RHS 的 ghost 同步分开。转移后重新构造 `context`。独立测试见 `tests/test_staircase.m`、`tests/test_remesh.m` 与 `tests/test_remesh_order.m`。新的网格或方向需要重新验证。

[旧连接方案及其专用实验](https://github.com/bjchen-remote/one_sided_IPM/blob/39a14f6c7037cebe520814644a0edb03c6fa8efd/docs/CONNECTION_METHOD.md) 使用当时的软件版本和离散。
