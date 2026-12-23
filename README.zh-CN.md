# 单侧 IPM 重叠网格求解器

[English](README.md) · **简体中文**

用 MATLAB 求解单侧不可压多孔介质方程（IPM）。笛卡尔网格分辨壁面附近的密度变化，极坐标网格向远场延伸。两个区域的 Poisson 求解、速度恢复和迎风输运都采用五次 B 样条。独立的研究模块可在固定网格上计算线性化响应和慢模。

[快速上手](#快速上手) · [线性化算子](#线性化算子) · [参考解对照](#参考解对照) · [数值方法](#数值方法) · [续算](#续算)

![左图为单位半圆中的笛卡尔与极坐标活动网格，右图用对数坐标比较三种分辨率下的流函数和速度误差。](docs/figs/green-check.webp)

*单独检验 Poisson 求解器。* 左图展示最粗一组算例的活动网格。右图将三种分辨率下的数值解与反射 Green 函数给出的参考解对照。测试固定在同一时刻，只考察椭圆问题。

## 快速上手

在 MATLAB 中打开仓库根目录。请启用 Java，并准备好用于编译原生采样内核的 C++ 编译器。首次求解时，[main.m](main.m) 会在本机构建 MEX 文件。单独调用 `main('config')` 可以查看配置，无需编译或启动求解。

```matlab
c = main('config');
c.run.tauEnd = 0.01;
c.run.wallSeconds = 60;
c.run.outputDir = 'result/quickstart';
[summary, state, ctx] = main(c);
disp(summary.status)
```

在 Apple Silicon 上使用 MATLAB R2026a，从初值出发，求解器接受三步后返回 `target_reached`。示例中的时间预算从求解开始计算，首次编译在此之前完成。

若要在默认中等网格上运行更长时间，请使用独立的输出目录。

```matlab
c = main('config');
c.run.tauEnd = 5;
c.run.outputDir = 'result/medium_0_5';
[summary, state, ctx] = main(c);
```

## 线性化算子

[算子示例](research/study_demo.m) 在粗网格上使用内置的高斯初值，无需预先生成检查点。

```matlab
addpath(fullfile(pwd, 'research'));
[op, s, ctx, report] = study_demo();
assert(report.poissonForBoth == 1)
```

对投影后的扰动 `v`，调用 `[Jv, Av, e] = op.apply(v)` 只需要求解一次 Poisson 方程，就能同时得到投影响应和物质坐标下的响应。继续用 `op.pair(e, e)` 计算二次项时可复用中间量，无需再次求解。

高斯初值会随时间演化，单个时刻的响应不足以确定稳态谱。研究慢模前，请先检查自己所用基态的残差。[算子指南](research/README.md) 介绍了如何构造线性化算子和调用 [ipm_modes](research/ipm_modes.m)。运行 [test_study](tests/test_study.m) 可以检查这些算子，并在一个四维系统中复现已知的衰减率。

## 参考解对照

运行 [Green 函数测试](tests/test_fem_green.m) 可复现图中的误差。仓库已包含[参考数据](tests/reference/fem_green_reference.json)。

```matlab
addpath(fullfile(pwd, 'tests'));
report = test_fem_green();
assert(report.passed)
disp(max(report.errors, [], 3))
```

测试区域为单位半圆，源项分别取 1 和 x。表中各项是两组源项、全部参考点上的最大绝对误差，保留三位有效数字。笛卡尔网格间距为 0.4/n。

| n | 流函数 | 水平速度 | 竖直速度 |
| ---: | ---: | ---: | ---: |
| 24 | 1.61e−7 | 1.42e−4 | 1.88e−6 |
| 48 | 6.82e−10 | 3.59e−5 | 6.31e−9 |
| 80 | 2.39e−11 | 1.29e−5 | 7.70e−10 |

在源项截断的角点附近，水平速度收敛较慢。[验证说明](docs/VALIDATION.md) 解释了局部误差与完整含时轨道精度的区别。

## 数值方法

| 环节 | 实现 |
| --- | --- |
| [网格交换](src/+ipm_cr/+mesh/exchange.m) | 笛卡尔网格的阶梯边界与极坐标环带窄幅重叠。两张网格各自演化活动点，并从另一张网格取得虚点值。 |
| [Poisson 求解](src/+ipm_cr/+space/poisson.m) | 弱形式使用原生节点上的完整源项，外圆采用齐次 Dirichlet-to-Neumann 边界条件。 |
| [时间推进](src/+ipm_cr/step.m) | 采用经典四阶 Runge–Kutta 方法，默认 CFL 数为 0.4。求解器记录各阶段的诊断量，并跟踪峰值跨越样条结点的情况。 |
| [自适应网格](src/+ipm_cr/remesh.m) | 跟踪主峰 25% 和 80% 两条与壁面相连的等值线。纵向尺度由穿过主峰的剖面给出。任一层、任一方向相对上次换网格时的变化达到 25% 就触发更新。 |

换网格时保留规范和全部时钟，重建空间算子，并重新计算一次完整的方程右端项。默认网格为 `medium`，可通过 `c.method.geometry.preset` 改选 `coarse` 或 `fine`。

## 续算

当 `c.run.resume` 为真且输出目录包含兼容的检查点时，`main(c)` 会从最后一个已接受的状态继续计算。相对路径以 `main.m` 所在目录为基准。改变初始密度、网格或数值方法时，请使用新的目录。

- `latest.json` 记录已接受的检查点及其校验和。
- `history.csv` 记录诊断量随时间的变化。
- 启用相应输出后，`mesh/` 和 `data/` 分别保存网格事件和原生场数据。

## 迁移旧脚本

`main(c)` 的调用方式保持不变。采样改用 `ctx.sample(s, x, y)`，刷新状态改用 `s = ctx.refresh(s)`。由于检查点所记录的源码标识已经改变，升级后请使用新的输出目录。其余接口变化见[迁移清单](docs/CLEANUP.md)。

## 延伸阅读

查阅[使用指南](docs/USAGE.md)、[架构](docs/ARCHITECTURE.md)、[数值方法要求](docs/MAINLINE_REQUIREMENTS.md)、[分支与复现](REPOSITORY.md)及[服务器指南](server/README.md)。[算法报告](test/ALGORITHM_REPORT.tex) 记录了早期版本的配置。
