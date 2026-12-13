# 从 39 文件版迁移

主调用 `main(c)`、`ipm_cr.init`、`ipm_cr.rhs`、`ipm_cr.step`、`ipm_cr.run`、`ctx.velocity` 和 `ctx.stats` 保持原签名。以下九个小文件已并入其调用模块，旧名字无兼容包装。

| 原调用或职责 | 现在的位置 |
|---|---|
| `ipm_cr.sample(s,ctx,x,y)` | `ctx.sample(s,x,y)` |
| `ipm_cr.refresh(s,ctx)` | `s = ctx.refresh(s)` |
| `ipm_cr.model.reference(cfg)` | `ipm_cr.model.initial.reference(cfg)` |
| `ipm_cr.gauge.peak` 和 `ipm_cr.gauge.rates` | `ipm_cr.gauge.observe.peak` 和 `ipm_cr.gauge.observe.rates` |
| `ipm_cr.io.export` | `ipm_cr.io.history('export',...)` |
| 外边界和速度恢复 | `space.poisson` 内部，通过 `ctx.velocity` 取速度 |
| 峰值跨结点分段 | `step` 内部 |

初值配置仅描述本问题的输入。网格由 `c.method.geometry` 选择，输运采用统一的五次 B 样条弱导数。保留 [旧清理记录](https://github.com/bjchen-remote/one_sided_IPM/blob/39a14f6c7037cebe520814644a0edb03c6fa8efd/docs/CLEANUP.md) 供复现旧实验。当前版本使用新的源身份，请在新目录运行。
