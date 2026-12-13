# ipm_cr · 单侧 IPM 混合网格求解器

统一五次 B 样条离散用于 Poisson、速度恢复和迎风输运。默认非均匀中网格采用窄重叠的阶梯张量核心与极坐标环带。原生点上的完整源进入 Poisson 弱式，外圆采用齐次 DtN。时间用经典 RK4，默认 CFL 0.4。

## 从一个算子试验开始

在仓库根目录启动 MATLAB。首次运行需要可用于 `mex` 的 C++ 编译器。测试环境为 MATLAB R2026a。

```matlab
addpath('research')
[op,s,ctx,report] = study_demo();
```

示例用已有的 Gaussian 初值构造粗网格，执行投影线性化、物质坐标线性化、二次项和两步归一化演化。`report.poissonForBoth` 应为 1。这个初值随时间演化，示例中的衰减率不能用作稳态谱。研究代码只在显式加入路径时加载。详见 [用自己的场计算慢模和高阶系数](research/README.md)。

## 运行含时求解器

```matlab
c = main('config');
c.run.tauEnd = 5;
c.run.outputDir = 'result/medium_0_5';
[summary,s,ctx] = main(c);
```

按 25% 和 80% 主峰连墙轮廓相对最后换网格锚点的变化更新网格。纵向尺度由穿主峰的剖面给出，任一层任一方向变化达 25% 即触发。每次更新保留原规范和完整时钟，重建空间算子并求一次完整 RHS。

[使用](docs/USAGE.md) · [30 文件架构](docs/ARCHITECTURE.md) · [独立验证](docs/VALIDATION.md) · [主干契约](docs/MAINLINE_REQUIREMENTS.md) · [分支与复现](REPOSITORY.md)
