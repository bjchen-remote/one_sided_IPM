# 从给定场构造线性算子

在仓库根目录启动 MATLAB R2026a，并准备可用的 C++ MEX 编译器。整个示例采用已有 Gaussian 初值，只在内存中生成扰动。

```matlab
addpath('research')
[op,s,ctx,report] = study_demo();
g = ctx.mesh;
X = op.pack(struct('core',g.core.X,'polar',g.polar.X));
Y = op.pack(struct('core',g.core.Y,'polar',g.polar.Y));
v = op.project(X.*Y.*exp(-X.^2-Y.^2));
[Jv,Av,e] = op.apply(v);
Bvv = op.pair(e,e);
[v1,logbook] = ipm_rescale(op.apply,v,1e-4,2);
```

`op.apply` 对一个扰动调用一次 `ctx.velocity`，返回 IPC 切空间的作用 `Jv`、墙面锚点下的作用 `Av` 和可复用的中间量 `e`。`op.pair` 无需求解 Poisson。`logbook` 三列依次为累计时间、累计对数振幅及本步衰减率。步长和总步数由调用方指定。示例仅演示接口，初值的瞬时响应不能用于宣称稳态的谱。

## 接自己的求解器状态

从 `[summary,s,ctx] = main(c)` 或 `[s,ctx] = ipm_cr.init(opts)` 取得匹配的状态和上下文。`op = ipm_study(s,ctx,W,x0)` 对同一张网格上的全密度构造作用。`W=[]` 使用 `s.W`，也可以传入含 `core` 和 `polar` 的结构，或活动点列向量。先按 MATLAB 线性顺序读取 `core.active`，再接 `polar.active`。`op.unpack` 将非活动点填零，算导数前由接口同步 ghost。原点值必须为零。输入为实数双精度。

`x0` 是核心网格内的墙面锚点横坐标，默认 0。用于物质坐标的稳态分析时应给出相应的墙面驻点。锚点用于速度作差，密度仍以原点为零。要求原墙峰可微、三维规范矩阵 `op.H` 可逆。`op.F` 是按全密度重算的基态残差，`op.l` 和 `op.a` 分别对应 `c_l`、`c_omega`。有解析背景的生产演化采用分拆表示，这时全密度与分拆的离散残差可有差别。先独立检查基态和选峰，再解释模态。

`ipm_study` 复用原生基函数、跨片同步、原墙观测和已分解的 Poisson 算子。网格、基态或锚点变化后须重建 `op`。主程序不调用本目录。

## 数学约定

取 $C f=f-f(0)$，$D$ 为按基态输运速度符号取支的弱导数。极坐标分量使用 $\log r,\theta$。令 $b$ 为基态 IPC 速度，$u_v$ 为扰动速度减去锚点的水平速度后在相同坐标中的分量。令 $a=c_\omega$。则

$$
 Av=C(-b\cdot Dv-u_v\cdot DW+av),\qquad
 B(v,w)=C(-u_v\cdot Dw).
$$

`op.element(v)` 给出 `e`，包含水平导数 `e.q`、两分量速度、两分量弱导数和锚点处的 `e.trace`，依次为水平导数、负的上侧竖直导数和水平应变。`op.linear(e)` 计算 $Av$，`op.pair(e,f)` 计算有序双线性项 $B(v,w)$。

令 $L$ 为原墙 I/P/C 观测的一阶变分，$G$ 的三列为尺度、密度和水平平移方向。`op.wall` 实现 $L$，`op.project` 实现 $\Pi= (I-G(LG)^{-1}L)C$。对 IPC 切向输入，`op.apply` 的首个输出为 $Jv=\Pi Av$。先用 `op.project` 处理任意种子。该公式针对稳态以及冻结符号的局部问题，未包括非稳态投影随基态变化的导数、速度换号或换网格的导数。

## 归一化演化与高阶慢模

`ipm_rescale(action,v,dt,count,weight)` 每一步用经典 RK4 计算同一个线性作用，再按 $\|w\odot v\|_2$ 归一化。`weight` 默认为全一。可传 `op.material` 或 `op.apply`。需要重复线性化时，在外层更新基态，再构造新的 `op`。

对于给定的物质坐标慢模种子 `u` 和初猜衰减率 `mu`，以下代码在该坐标内校正特征对和二阶系数。`u` 应为非零、原点为零的活动列向量，`weight` 为同形正权重。权重在取范数前直接乘到向量上。

```matlab
pc = ipm_transport_factor(ctx,op,0.062);
out = ipm_modes(op,u,mu,order=2,corrections=1,weight=weight, ...
    precondition=pc,restart=80,cycles=2,tolerance=1e-8);
disp(out.newton)
disp(out.forcedGMRES)
disp([out.absoluteResidual; out.rhsNorm])
```

`ipm_modes` 先解增广 Newton 方程，以加权正交条件确定特征向量校正。`corrections=0` 可直接使用已有特征对。设 $z=e^{-\mu t}$，按 $W+\sum_{k\ge1}z^k v_k$ 展开，在物质坐标下逐阶求解

$$
 (A+\mu I)v_1=0,\qquad
 (A+k\mu I)v_k=-\sum_{j=1}^{k-1} B(v_j,v_{k-j}).
$$

`out.V(:,1)` 使用单位加权范数。若将第一项放大 $s$ 倍，第 $k$ 项相应乘 $s^k$。`ipm_transport_factor` 用分片线性迎风和 ILU 构造可选右预条件器。所有残差都用原五次 B 样条作用重新计算。`restart` 限制单轮 Krylov 向量数，较大的空间可明显增加内存使用。

`out.newton` 每行记录校正前的衰减率、残差范数、GMRES 标志和相对残差。`out.forcedGMRES` 从二阶起记录标志和相对残差。`out.absoluteResidual` 返回各阶加权残差范数，`out.rhsNorm` 的第一项为首模范数，其余为各阶右端范数。必须检查标志和实际残差，尤其是在移位接近谱点时。未收敛的低阶项会传到高阶。这里的步长、阻尼和迭代预算仅作示例，不能保证给定问题收敛。
