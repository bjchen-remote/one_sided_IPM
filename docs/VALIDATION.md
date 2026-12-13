# 独立复核

在仓库根目录运行。MATLAB 须能编译 C++ MEX，示例使用 R2026a。先创建空的结果目录或使用新的目录名。将 `/path/to/matlab` 换成本机可执行文件。

```bash
python3 tools/run_validation.py --matlab /path/to/matlab --suite full --output results/components
```

`full` 按 [登记表](../tools/validation.json) 运行 13 组检查，包括原墙初值、接口、采样、B 样条、Green 对照、连接、网格转移和稳态组件。在新的 MATLAB 会话中另行运行研究测试。

```matlab
addpath('tests')
r = test_study();
```

`test_study` 直接调用 [示例](../research/study_demo.m)，检查一次速度求解同时得到两种作用、投影幂等性、弱导数符号冻结时的中心差商、二次项和预条件器。另用四维已知系统核对衰减率 0.2、二阶系数 10/3 和三阶系数 40/3。测试阈值只在独立测试中使用。

## 本次对照的边界

- 在 MATLAB R2026a 的粗网格，以相同 Gaussian 起点执行一步到 $\tau=10^{-4}$。对照 [前一公开版](https://github.com/bjchen-remote/one_sided_IPM/blob/39a14f6c7037cebe520814644a0edb03c6fa8efd/README.md)，网格除构建计时以外完全相同，`W`、`eta`、`scale`、`q`、`Q`、`F`、物理速度和规范速率逐值相同。Poisson 计时随机器负载变化。
- 示例采用非稳态输入。检查算子和求解流程不能证明特征模存在、吸引性或连续极限。双精度实现不包含加宽算术扩展。
- 这次源码整理没有复跑 [主干契约](MAINLINE_REQUIREMENTS.md) 中的三段长轨道。历史验收细节可查 [旧版原始记录](https://github.com/bjchen-remote/one_sided_IPM/blob/39a14f6c7037cebe520814644a0edb03c6fa8efd/docs/VALIDATION.md)，其结论仅适用于相应算法与输入。
