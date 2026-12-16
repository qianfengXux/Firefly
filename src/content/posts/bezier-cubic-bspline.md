---
title: '贝塞尔曲线与三次 B 样条插值：从控制点到平滑轨迹'
published: 2026-12-16
description: '通过 7 张静态图和 2 张动画学习贝塞尔曲线、de Casteljau 算法、B 样条基函数与插值方程，理解节点、边界条件和参数化，并结合 PID、前馈、Pure Pursuit、Stanley 与 MPC 学习轨迹控制。'
image: ''
tags: [数值计算, 曲线插值, 轨迹处理]
category: '学习笔记'
draft: false
lang: 'zh_CN'
slug: bezier-cubic-bspline
---

在绘制一条平滑路径时，我们可能希望拖动几个点就能调整形状，也可能要求曲线准确经过一组测量位置。贝塞尔曲线擅长通过控制点描述形状，B 样条则提供了构造分段多项式的通用方式。给 B 样条加入插值约束，就能得到经过数据点的曲线。

本文从线性插值出发，先建立控制点的直觉，再推导三次 B 样条及其插值方程，最后将它们用于一维数据和二维路径。文中的静态图和动画均由配套程序生成，使用合成数据。

## 1. 先区分三个对象

| 对象 | 决定什么 | 本文的记号 |
|---|---|---|
| 数据点 | 插值曲线必须经过的位置 | $Q_j$，一维时记为 $(x_j,y_j)$ |
| 控制点或系数 | 各基函数对曲线的贡献 | 贝塞尔为 $P_i$，B 样条为 $C_i$ |
| 参数和节点 | 曲线如何分段、如何沿曲线取值 | 参数 $u$，节点向量 $U$ |

“三次”表示每段多项式最高次数为 3，“四阶”表示次数加一。下文用 $p$ 表示次数，避免将次数与阶数混用。

## 2. 从线性插值到贝塞尔曲线

### 2.1 两点之间的加权平均

给定两个点 $P_0,P_1$，参数 $t\in[0,1]$ 的线性插值为

$$
B(t)=(1-t)P_0+tP_1.
$$

当 $t$ 从 0 增加到 1，点沿线段从 $P_0$ 移到 $P_1$。两项权重非负且和为 1，所以插值点位于线段内。

### 2.2 三次贝塞尔的四个控制点

三次贝塞尔曲线由四个控制点决定。

$$
\begin{aligned}
&B(t)=(1-t)^3P_0+3t(1-t)^2P_1\\[0.5em]
&\phantom{B(t)={}}+3t^2(1-t)P_2+t^3P_3.
\end{aligned}
$$

两端点及端点导数满足

$$
\begin{aligned}
&B(0)=P_0,\\[0.5em]
&B(1)=P_3,\\[0.5em]
&B'(0)=3(P_1-P_0),\\[0.5em]
&B'(1)=3(P_3-P_2).
\end{aligned}
$$

因此，$P_1-P_0$ 决定起点切线方向，$P_3-P_2$ 决定终点切线方向。中间控制点通常位于曲线之外，可以通过控制多边形观察它们对曲线的牵引。

![三次贝塞尔控制多边形与 de Casteljau 构造](../../assets/images/posts/bezier-cubic-bspline/01-bezier-construction.png)

*灰色折线连接四个控制点，蓝色曲线由它们生成。图中其余折线展示参数为 0.4 时逐层线性插值的过程。*

### 2.3 Bernstein 基函数

$n$ 次贝塞尔曲线的一般形式为

$$
\begin{aligned}
&B(t)=\sum_{i=0}^{n}b_{i,n}(t)P_i,\\[0.6em]
&b_{i,n}(t)=\binom ni t^i(1-t)^{n-i}.
\end{aligned}
$$

在 $[0,1]$ 上，这些权重非负、总和为 1，因此曲线位于控制点的凸包内。对于内部参数 $0<t<1$，每个 Bernstein 基函数都为正，单个控制点的变化会传递到整段曲线的内部参数区间。

### 2.4 de Casteljau 算法

直接展开多项式可以求值，也可以递归进行线性插值。

$$
\begin{aligned}
&P_i^{(0)}=P_i,\\[0.6em]
&P_i^{(r)}(t)=(1-t)P_i^{(r-1)}(t)+tP_{i+1}^{(r-1)}(t),\\[0.6em]
&B(t)=P_0^{(n)}(t).
\end{aligned}
$$

三次曲线从四个点开始，依次得到三个点、两个点、一个点。每一步都能在控制多边形上画出来，因此这个算法也适合讲解曲线细分。

![de Casteljau 逐层插值动画](../../assets/images/posts/bezier-cubic-bspline/08-casteljau-animation.gif)

*动画中参数 t 从 0 走到 1。每一层都使用相同的 t，红点最终沿贝塞尔曲线运动。*

### 2.5 如何拼接两段三次贝塞尔

设前段控制点为 $P_0,\ldots,P_3$，后段为 $Q_0,\ldots,Q_3$。位置连续要求 $P_3=Q_0$。若两段都采用同样的单位参数区间，一阶导数连续还要求

$$
P_3-P_2=Q_1-Q_0.
$$

仅要求两根切向量同向、长度可以不同，对应几何切线连续 $G^1$。如果每段对应不同的真实时间长度，还需除以各段时长，再比较时间导数。

![两段三次贝塞尔的连续拼接](../../assets/images/posts/bezier-cubic-bspline/06-bezier-joining.png)

*连接点两侧的控制边向量相同，因此在相同参数时长下，两段曲线的一阶导数连续。*

## 3. B 样条如何形成局部控制

### 3.1 节点向量与基函数

令控制点为 $C_0,\ldots,C_n$，次数为 $p$，非降节点向量为

$$
U=(u_0,u_1,\ldots,u_{n+p+1}).
$$

节点数为控制点数加 $p+1$。B 样条曲线写作

$$
C(u)=\sum_{i=0}^{n}N_{i,p}(u)C_i.
$$

这里的“节点”是参数轴上的分段位置。它与空间中的控制点、待插值数据点有不同含义。

### 3.2 Cox–de Boor 递推

先定义零次基函数。

$$
N_{i,0}(u)=\begin{cases}
1,&u_i\le u<u_{i+1},\\
0,&\text{其他情况}.
\end{cases}
$$

更高次的基函数递推为

$$
\begin{aligned}
&N_{i,p}(u)=\frac{u-u_i}{u_{i+p}-u_i}N_{i,p-1}(u)\\[0.6em]
&\phantom{N_{i,p}(u)={}}+\frac{u_{i+p+1}-u}{u_{i+p+1}-u_{i+1}}N_{i+1,p-1}(u).
\end{aligned}
$$

重复节点可能使分母为零，此时对应的整项按零处理。实现右端点时，还要处理半开区间约定，例如用左极限给出闭区间右端的值。本文代码使用 SciPy 完成这部分求值。

![Bernstein 基函数与三次 B 样条基函数](../../assets/images/posts/bezier-cubic-bspline/02-basis-functions.png)

*左图的四个基函数定义一段三次贝塞尔。右图使用七个三次 B 样条基函数，各自只在有限参数范围内起作用。*

### 3.3 三次、重复节点与连续性

$N_{i,p}$ 的支撑包含在 $[u_i,u_{i+p+1}]$ 内，因此移动 $C_i$ 的直接影响只发生在这段参数范围。三次曲线在一个非零节点区间内最多有四个非零基函数。

在内部节点处，若节点重复 $r$ 次，次数为 $p$ 的样条空间一般保证 $C^{p-r}$ 连续。三次样条的简单内部节点保证 $C^2$，二重节点保证 $C^1$，三重节点保证 $C^0$。具体系数也可能带来更高连续性。

当两端节点各重复 $p+1$ 次时，常称为端点夹持节点向量，曲线经过首尾控制点。内部控制点仍主要用于调节形状。

![移动控制点对贝塞尔与 B 样条的影响](../../assets/images/posts/bezier-cubic-bspline/03-control-point-effects.png)

*两幅图使用同一组七个控制点。左边构成一段六次贝塞尔，右边构成分段三次 B 样条。移动第三个控制点后，右图在其基函数支撑之外保持原状。*

![移动单个 B 样条控制点的动画](../../assets/images/posts/bezier-cubic-bspline/09-bspline-animation.gif)

*红色星号表示被移动的控制点。实线随之变形，在对应基函数支撑以外与灰色初始曲线重合。*

### 3.4 三次均匀 B 样条的一段

在简单、等间距的内部节点区间上，将局部参数记为 $s\in[0,1]$。对应四个相邻控制点 $C_i,\ldots,C_{i+3}$，基函数权重可以写成

$$
\begin{aligned}
&w_0(s)=\frac{(1-s)^3}{6},\\[0.6em]
&w_1(s)=\frac{3s^3-6s^2+4}{6},\\[0.6em]
&w_2(s)=\frac{-3s^3+3s^2+3s+1}{6},\\[0.6em]
&w_3(s)=\frac{s^3}{6},\\[0.6em]
&C(s)=\sum_{j=0}^{3}w_j(s)C_{i+j}.
\end{aligned}
$$

例如 $s=0$ 时，曲线取 $(C_i+4C_{i+1}+C_{i+2})/6$。这个值展示了控制点加权组合如何形成曲线。端点夹持附近因节点重复，基函数形状不同，需要使用完整节点向量求值。

## 4. 三次 B 样条怎样完成插值

### 4.1 插值条件形成线性系统

给定数据点 $Q_j$ 及其参数值 $\bar u_j$，要求

$$
\begin{aligned}
&C(\bar u_j)=Q_j,\\[0.6em]
&\sum_{i=0}^{n}N_{i,3}(\bar u_j)C_i=Q_j.
\end{aligned}
$$

令 $A_{ji}=N_{i,3}(\bar u_j)$，将控制点与数据点分别堆叠，得到

$$
AC=Q.
$$

在节点、参数和约束使系统可解时，解这个系统即可得到控制点。一维插值求标量系数，二维路径的两个坐标共享同一个矩阵，分别求解对应列。数值实现应使用线性方程求解器。

![B 样条插值与直接使用数据值作为系数的比较](../../assets/images/posts/bezier-cubic-bspline/04-interpolation-vs-control.png)

*实线先根据数据求系数，经过每个黑点。虚线在相同节点向量下直接把观测值作为系数，形成另一条曲线。*

基函数具有局部支撑，但插值系数由联立方程决定。修改一个插值数据点后重新求解，可能改变多个控制点，从而影响更大的曲线范围。

### 4.2 一维三次样条的边界条件

对 $N$ 个严格递增的横坐标，共有 $N-1$ 段三次多项式，每段四个系数。每段经过两个端点，再在 $N-2$ 个内部点要求一、二阶导数连续，仍需两个附加条件确定解。

| 边界条件 | 数学含义 | 常见用途 |
|---|---|---|
| 自然边界 | $S''(x_0)=S''(x_{N-1})=0$ | 没有给定端点斜率的建模选择 |
| 指定端点斜率 | 给定两端的 $S'$ | 已知端点趋势或速度 |
| not-a-knot | 首两个分段共享同一多项式，末端同理 | 常见默认选择 |
| 周期边界 | 两端函数值及所需阶数导数相接 | 周期信号或闭合参数曲线 |

这些条件反映建模假设，应结合数据来源选择。SciPy 的 `make_interp_spline` 默认三次并采用 not-a-knot，别名 `clamped` 指两端一阶导数为零。端点夹持的**节点向量**与这个零斜率**边界条件别名**需要分别理解。[SciPy 插值构造器说明](https://docs.scipy.org/doc/scipy/reference/generated/scipy.interpolate.make_interp_spline.html)

### 4.3 二维路径的参数化

如果轨迹会转弯甚至回头，可分别插值 $x(u),y(u)$，避免强制写成单值函数 $y=f(x)$。参数常见选择包括均匀参数和弦长参数。弦长参数为

$$
\begin{aligned}
&d_j=\|Q_j-Q_{j-1}\|_2,\\[0.6em]
&\bar u_0=0,\\[0.6em]
&\bar u_j=\frac{\sum_{k=1}^{j}d_k}{\sum_{k=1}^{N-1}d_k}.
\end{aligned}
$$

相邻点重复会产生相同弦长参数，送入要求严格递增参数的函数前，应按数据含义合并重复点。若点附带真实时间戳，而且目标是估计随时间的速度，应直接讨论时间参数下的轨迹模型。

![边界条件和二维路径参数化比较](../../assets/images/posts/bezier-cubic-bspline/05-boundaries-and-parameters.png)

*左图所有曲线都经过相同数据，但端部行为不同。右图改变参数分配后，二维路径的形状也随之变化。两种参数化的效果取决于具体点集。*

### 4.4 手算一次自然三次样条

从分段多项式角度，可以直接求各数据点处的二阶导数。设 $h_i=x_{i+1}-x_i$，$M_i=S''(x_i)$。一阶导数连续给出内部方程

$$
\begin{aligned}
&h_{i-1}M_{i-1}+2(h_{i-1}+h_i)M_i+h_iM_{i+1}\\[0.6em]
&\quad=6\left(\frac{y_{i+1}-y_i}{h_i}-\frac{y_i-y_{i-1}}{h_{i-1}}\right).
\end{aligned}
$$

自然边界取 $M_0=M_{N-1}=0$，得到三对角线性系统。求出 $M_i$ 后，在区间 $[x_i,x_{i+1}]$ 内可写成

$$
\begin{aligned}
&S_i(x)=\frac{M_i(x_{i+1}-x)^3}{6h_i}
+\frac{M_{i+1}(x-x_i)^3}{6h_i}\\[0.8em]
&\quad+\left(y_i-\frac{M_i h_i^2}{6}\right)\frac{x_{i+1}-x}{h_i}\\[0.8em]
&\quad+\left(y_{i+1}-\frac{M_{i+1}h_i^2}{6}\right)\frac{x-x_i}{h_i}.
\end{aligned}
$$

例如三个数据点 $(0,0),(1,1),(2,0)$，自然边界给出 $M_0=M_2=0$，内部方程为 $4M_1=-12$，所以 $M_1=-3$。第一段因此为

$$
S_0(x)=\frac32x-\frac12x^3,\qquad 0\le x\le1.
$$

代入 $x=0.5$ 得到 $S_0(0.5)=0.6875$。同样的边界条件下，用 B 样条基求系数也会得到这条曲线。上述 $M_i$ 表示二阶导数，B 样条的 $C_i$ 表示基函数系数，两组未知量对应不同的表示。

![自然三次样条及一二阶导数](../../assets/images/posts/bezier-cubic-bspline/07-spline-derivatives.png)

*虚线标记内部连接点 x=1。函数值、一阶导数和二阶导数在此连接，二阶导数在两端为零。*

## 5. 从曲线导数理解运动

三次 B 样条在简单内部节点处通常具有连续的一、二阶导数。以真实时间为参数时，这对应位置、速度和加速度连续。三阶导数通常会在节点处发生跳变。

如果几何曲线使用 $u$ 参数，另行指定时间规律 $u(t)$，则

$$
\begin{aligned}
&\frac{dC}{dt}=\frac{dC}{du}\frac{du}{dt},\\[0.6em]
&\frac{d^2C}{dt^2}=\frac{d^2C}{du^2}\left(\frac{du}{dt}\right)^2
+\frac{dC}{du}\frac{d^2u}{dt^2}.
\end{aligned}
$$

因此，几何路径平滑以后，速度和加速度是否合适，还取决于时间分配。把参数均匀增加，也不一定得到恒定的空间速度。

## 6. 插值、噪声与方法选择

精确插值会经过每一个数据点。当测量含明显噪声时，可考虑少量控制点的最小二乘拟合，或对曲线二阶导数加入惩罚，例如

$$
\min_C\left[
\sum_j\|C(\bar u_j)-Q_j\|_2^2
+\lambda\int\|C''(u)\|_2^2\,du
\right].
$$

$\lambda$ 控制数据贴合与导数惩罚之间的权衡。参数单位改变时，惩罚项的尺度也会改变，需要重新考虑权重。

| 需求 | 可以先尝试 |
|---|---|
| 手动设计一小段路径及端点切线 | 三次贝塞尔 |
| 用较多控制点设计局部可调曲线 | 三次 B 样条 |
| 准确通过已知、可信的数据点 | 三次样条插值 |
| 从带噪声的观测中提取趋势 | 平滑样条或其他带约束拟合 |
| 一维单调数据希望避免过冲 | 具有形状保持性质的分段插值，例如 PCHIP |

三次样条可能出现过冲。外推也需要单独验证，尤其不能仅依据插值区间内的平滑程度判断区间外行为。

## 7. Python 实践与配套实验

### 7.1 安装与运行

下载 [完整实验脚本](/downloads/bezier-cubic-bspline/bezier-bspline-demo.py)，在保存脚本的文件夹打开终端运行。

```powershell
python -m pip install numpy scipy matplotlib
python bezier-bspline-demo.py
```

脚本会在旁边的 `figures` 文件夹生成本文 7 张静态图和 2 张 GIF 动画，并检查插值是否经过数据点、B 样条基函数是否和为一，以及相同条件下两种样条表示的计算结果是否一致。本文实验使用 NumPy 1.26.4、SciPy 1.15.1 和 Matplotlib 3.10.0。

### 7.2 三次贝塞尔求值

```python
import numpy as np

def cubic_bezier(control, t):
    # 四个控制点可以是二维或三维，形状为 (4, dimension)。
    points = np.asarray(control, dtype=float)
    t = np.asarray(t, dtype=float).reshape(-1, 1)
    if points.ndim != 2 or points.shape[0] != 4:
        raise ValueError("三次贝塞尔需要四个控制点")
    # 每一行的四个权重和为 1，矩阵乘法得到各采样位置。
    weights = np.hstack(((1-t)**3, 3*t*(1-t)**2,
                         3*t**2*(1-t), t**3))
    return weights @ points

control = [[0, 0], [1, 3], [3, -1], [4, 2]]
curve = cubic_bezier(control, np.linspace(0, 1, 200))
```

### 7.3 一维三次 B 样条插值

```python
from scipy.interpolate import make_interp_spline

# x 必须严格递增，这里每个 x 对应一个 y。
x = np.array([0., 1., 2., 3., 4., 5.])
y = np.array([0., 1.5, .2, 2., 1., 1.7])

# k 是次数。这里明确选择自然边界，即两端二阶导数为零。
spline = make_interp_spline(x, y, k=3, bc_type="natural")
xx = np.linspace(x[0], x[-1], 300)
yy = spline(xx)

# 求导得到的是相对于横坐标 x 的导数。
first_derivative = spline.derivative(1)(xx)
np.testing.assert_allclose(spline(x), y, atol=1e-12)
```

返回的对象使用 B 样条基表示，而 `CubicSpline` 使用分段多项式表示。在数据和边界条件相同的情况下，二者可以表示同一条三次样条。查看对象的节点和系数时，它们的存储方式有所不同。

### 7.4 用弦长参数插值二维路径

```python
points = np.array([[0., 0.], [.1, 1.8], [.3, 2.],
                   [2., 2.2], [3., 0.]])
distances = np.linalg.norm(np.diff(points, axis=0), axis=1)
if np.any(distances <= 0):
    raise ValueError("请先按数据含义合并相邻重复点")

parameter = np.r_[0., np.cumsum(distances)]
parameter /= parameter[-1]

# 每一行是一个二维点，axis=0 表示沿点序列插值。
path = make_interp_spline(parameter, points, k=3, axis=0)
uu = np.linspace(0, 1, 300)
positions = path(uu)
tangents = path.derivative(1)(uu)  # 对参数 u 求导。
np.testing.assert_allclose(path(parameter), points, atol=1e-12)
```

### 7.5 完成三个小实验

1. 拖动三次贝塞尔的 $P_1$，观察起点切线和曲线形状如何改变。
2. 固定 B 样条节点，移动一个控制点，观察变化是否限于相应基函数支撑。
3. 对同一组数据比较自然、not-a-knot 和指定斜率边界，并比较均匀参数与弦长参数下的二维路径。

## 8. 将平滑曲线用于运动控制

贝塞尔和 B 样条给出参考路径。实际设备还需要根据当前位置、朝向和速度计算执行器指令。一个常见流程是先生成几何路径，再分配速度与时间，最后通过反馈控制持续修正跟踪误差。

### 8.1 从样条提取方向与曲率

![路径曲率与速度上限](../../assets/images/posts/bezier-cubic-bspline/10-curvature-speed.png)

*合成正弦路径的曲率和局部速度上限。转弯越急，允许速度越低，图中尚未加入沿程加减速限制。*

对于平面路径 $C(u)=(x(u),y(u))$，当切向量非零时，可以计算参考航向与有符号曲率。

$$
\begin{aligned}
&\psi_r(u)=\operatorname{atan2}(y'(u),x'(u)),\\[0.8em]
&\kappa(u)=\frac{x'(u)y''(u)-y'(u)x''(u)}{\left[x'(u)^2+y'(u)^2\right]^{3/2}}.
\end{aligned}
$$

这里曲率的单位是长度的倒数。若坐标单位为米，则曲率为 $\mathrm m^{-1}$。当一阶导数接近零时，应先检查路径是否存在驻点，避免直接使用不稳定的曲率结果。

恒速沿曲线运动时，法向加速度大小为 $a_n=v^2|\kappa|$。根据允许的法向加速度，可形成局部速度上限。

$$
v_{\mathrm{curve}}=\sqrt{\frac{a_{n,\max}}{|\kappa|}}.
$$

直线处曲率为零，这项约束不限制速度，仍需施加设备速度上限。完整速度规划还要沿路径处理加减速、制动距离和可能的加加速度约束。

### 8.2 PID：根据跟踪误差修正指令

以速度控制为例，令误差为参考速度减实测速度。

$$
\begin{aligned}
&e_v(t)=v_r(t)-v(t),\\[0.6em]
&q_{\mathrm{PID}}(t)=K_Pe_v(t)+K_I\int_0^t e_v(\tau)\,d\tau
+K_D\frac{de_v}{dt}.
\end{aligned}
$$

$q$ 可以表示电压、力矩或其他执行器输入，其含义取决于设备。比例项响应当前误差，积分项积累误差，微分项响应误差变化。

学习时可以先从 P 或 PD 开始，再依据稳态误差决定是否增加积分。实际使用需要考虑采样周期、输出限幅、积分抗饱和和微分滤波。若参考速度突然跳变，对误差直接微分可能产生较大的瞬时指令。[WPILib PID 入门](https://docs.wpilib.org/en/latest/docs/software/advanced-controls/introduction/introduction-to-pid.html)

位置与速度也常组成串级环。外层根据位置误差生成参考速度，内层速度控制器再计算电机输入。两层的输出、限幅与带宽应配合设置。

### 8.3 前馈：利用参考轨迹提前计算输入

![前馈与 PID 反馈框图](../../assets/images/posts/bezier-cubic-bspline/11-feedforward-pid.png)

*模型前馈根据参考轨迹计算输入，PID 根据参考与测量的误差修正输入，两路相加后作用于对象。*

若已知简化动力学模型

$$
m\ddot x+b\dot x=q,
$$

可以从参考轨迹直接构造输入，再叠加反馈。

$$
\begin{aligned}
&q_{\mathrm{ff}}=m\ddot x_r+b\dot x_r,\\[0.6em]
&q=q_{\mathrm{ff}}+q_{\mathrm{PID}}.
\end{aligned}
$$

这说明样条导数可以直接参与控制。若插值坐标是位置、参数是真实时间，样条的一阶和二阶导数就给出参考速度和加速度。若参数是弦长归一化后的 $u$，还需使用第 5 节的链式法则换算。实际前馈模型可以进一步包含摩擦或重力。[WPILib 前馈控制说明](https://docs.wpilib.org/en/stable/docs/software/advanced-control/controllers/feedforward.html)

### 8.4 Pure Pursuit：朝前视点行驶

![Pure Pursuit 前视点与圆弧](../../assets/images/posts/bezier-cubic-bspline/12-pure-pursuit.png)

*后轴中心位于原点，车辆朝向 x 轴。前视点在左侧，得到正曲率和向左的转向。虚线表示目标点的直线距离。*

Pure Pursuit 从路径前方选取一个目标点，构造经过该点的转弯圆弧。以车辆后轴中心为参考，建立 $x$ 向前、$y$ 向左的车体坐标系。设目标点坐标为 $(x_L,y_L)$，到目标的直线距离为 $L_d$，则

$$
\begin{aligned}
&L_d^2=x_L^2+y_L^2,\\[0.6em]
&\kappa_{\mathrm{cmd}}=\frac{2y_L}{L_d^2}.
\end{aligned}
$$

对于轴距为 $L$ 的运动学自行车模型，以及理想差速底盘，常用的指令转换分别为

$$
\begin{aligned}
&\delta=\arctan(L\kappa_{\mathrm{cmd}}),\\[0.6em]
&\omega=v\kappa_{\mathrm{cmd}}.
\end{aligned}
$$

前视距离较短时，控制通常更敏捷，也更容易振荡。前视距离较长时，转向更缓，但可能切弯。可随速度增加前视距离，并对速度、曲率和转向量施加设备约束。路径上的弧长前视距离与公式中的目标点直线距离可能不同，计算时需区分。Nav2 的 Regulated Pure Pursuit 在几何跟踪基础上加入了速度调节等机制。[Nav2 控制器说明](https://api.nav2.org/nav2-rolling/html/md_nav2_regulated_pure_pursuit_controller_README.html)

### 8.5 Stanley：同时修正航向和横向误差

![Stanley 横向误差与速度的关系](../../assets/images/posts/bezier-cubic-bspline/13-stanley-errors.png)

*左图对应正文采用的误差符号。右图固定航向误差为零，只展示横向修正项随速度和偏差变化的趋势，数值为教学参数。*

Stanley 常用于车辆路径跟踪。下面采用前轴中心作为跟踪点，约定左转角为正，横向误差 $e_y$ 为参考点相对前轴位置在车辆左向轴上的有符号投影。令航向误差为路径方向减车辆航向，并归一化到 $[-\pi,\pi)$。

$$
\begin{aligned}
&e_\psi=\operatorname{wrap}(\psi_r-\psi),\\[0.6em]
&\delta=e_\psi+\arctan\left(\frac{k e_y}{v+\varepsilon}\right).
\end{aligned}
$$

这里讨论前进运动，$v\ge0$，$\varepsilon>0$ 是低速正则项，$k$ 控制横向误差修正强度。低速项是工程改写，参数需要结合模型和采样周期调整。

航向误差使车头对准路径，横向误差项使车辆靠近路径。若实现采用相反的横向误差定义，公式中的符号也要随之调整。调试时可先将车辆放在直线路径右侧、保持航向平行，确认控制器产生向左回归的转向指令。最终还需限制转角和转角变化率。[Stanley 原论文](https://robots.stanford.edu/papers/thrun.stanley05.pdf)

### 8.6 MPC：在预测窗口内考虑误差和约束

![MPC 预测窗口与第一步执行](../../assets/images/posts/bezier-cubic-bspline/14-mpc-horizon.png)

*当前时刻位于竖虚线处。预测窗口中规划多个输入，本轮只执行橙色的第一步。曲线为流程示意，并非优化器仿真结果。*

模型预测控制（MPC）根据当前状态预测未来一段运动，求出一组输入，只执行第一步，再使用新状态重新优化。对于离散线性模型，可写为

$$
z_{k+1}=Az_k+Bq_k.
$$

一种常见目标函数为

$$
\begin{aligned}
&\min_{q_0,\ldots,q_{H-1}}\sum_{k=0}^{H-1}
\left[\|z_k-z_k^r\|_Q^2+\|q_k-q_k^r\|_R^2\right]\\[0.8em]
&\qquad+\|z_H-z_H^r\|_{Q_f}^2.
\end{aligned}
$$

这里 $\|a\|_Q^2=a^\top Qa$。约束可包括系统动力学、初始状态、速度上下限、转角和输入变化率。参考状态序列 $z_k^r$ 可以从带时间参数的样条轨迹采样得到。

线性模型与二次目标配上线性约束时，可以形成二次规划。车辆的非线性运动学则需要线性化或非线性优化。预测窗口、离散时间、模型精度和优化耗时共同影响跟踪表现。若优化问题不可行或未按时求出解，还需定义控制器的后续行为。[OSQP MPC 示例](https://osqp.org/docs/examples/mpc.html)

### 8.7 如何组合这些方法

| 方法 | 主要依据 | 与样条轨迹的连接 | 需要重点检查 |
|---|---|---|---|
| PID | 实测误差及其变化 | 跟踪参考位置或速度 | 饱和、噪声、采样周期 |
| 前馈加反馈 | 动力学模型和误差 | 利用参考速度、加速度 | 单位、模型参数和导数 |
| Pure Pursuit | 车辆到前视点的几何关系 | 从样条选取前视点 | 前视距离、转弯与速度限制 |
| Stanley | 航向与横向误差 | 提取路径切线和参考位置 | 误差符号、低速和转向限幅 |
| MPC | 模型预测及优化 | 采样未来参考状态序列 | 可行性、计算时间和约束 |

例如低速移动底盘可以用 B 样条生成路径，根据曲率安排速度，使用 Pure Pursuit 计算转向或角速度，再用速度环 PID 跟踪驱动速度。这些模块分别需要对应的坐标、时间和单位约定。

### 8.8 用曲线做控制前的检查

1. 画出路径切向、曲率与速度上限，检查驻点、尖峰和不可达转弯。
2. 在直线与恒定曲率路径上验证控制符号，再逐步提高速度。
3. 在仿真中加入测量噪声、采样延迟和执行器限幅，记录横向误差、速度误差、最大输入及指令变化率。
4. 调整参考轨迹与控制器时保留相同测试路径，比较误差和控制量，判断改动对跟踪行为的影响。


## 9. 继续阅读

- SciPy 的 B 样条类文档列出了递推定义、节点与系数约定，可与第 3 节公式对照。[BSpline 文档](https://docs.scipy.org/doc/scipy/reference/generated/scipy.interpolate.BSpline.html)
- 插值构造器文档给出了边界条件、向量值插值和参数说明。[make_interp_spline 文档](https://docs.scipy.org/doc/scipy/reference/generated/scipy.interpolate.make_interp_spline.html)
- 一维插值教程比较了不同表示与插值方法。[SciPy 一维插值教程](https://docs.scipy.org/doc/scipy/tutorial/interpolate/1D.html)
