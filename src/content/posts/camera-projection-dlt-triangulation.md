---
title: '从相机投影到三维重建：DLT 标定与三角测量推导'
published: 2026-12-02
description: '整理两页手写笔记，推导针孔相机内外参、DLT 投影矩阵估计、畸变模型和多视图三角测量，补充齐次尺度、归一化与重投影优化中的注意事项。'
image: ''
tags: [相机标定, 计算机视觉, 三维重建]
category: '学习笔记'
draft: false
lang: 'zh_CN'
slug: camera-projection-dlt-triangulation
---

一个空间点如何变成像素？已知一批空间点及其像素位置，怎样估计相机的投影矩阵？当相机已经标定，又怎样从两张图像恢复空间点？

这篇笔记沿着同一条投影关系展开。先写出相机的内参和外参，再把三维点与像素的对应关系整理成线性方程，最后将思路用于多视图三角测量。文末保留两页手写原稿，便于对照。

相关阅读：[相机标定指南](/posts/camera-calibration-guide/)。

## 1. 先统一坐标与符号

| 符号 | 含义 | 维度 |
|---|---|---|
| $\mathbf X_w$ | 空间点的世界坐标 | $3\times1$ |
| $\widetilde{\mathbf X}_w$ | 世界点的齐次坐标 | $4\times1$ |
| $\mathbf X_c$ | 空间点的相机坐标 | $3\times1$ |
| $\mathbf u=(u,v)^\top$ | 像素坐标 | $2\times1$ |
| $\widetilde{\mathbf u}=(u,v,1)^\top$ | 像素的齐次表示 | $3\times1$ |
| $K$ | 相机内参矩阵 | $3\times3$ |
| $R,t$ | 世界到相机的旋转和平移 | $3\times3$、$3\times1$ |
| $M$ | 相机投影矩阵 | $3\times4$ |

用波浪号区分齐次坐标，用 $\sim$ 表示两个非零齐次向量只差一个非零尺度。这样可以明确区分二维像素与三维齐次像点。

## 2. 从针孔模型到内参矩阵

### 2.1 透视除法

![针孔投影与成像几何](../../assets/images/posts/camera-calibration-guide/pinhole-projection.svg)

*空间点、光心与像点位于同一条射线上。透视除法用深度把三维坐标转换为归一化像坐标。*

令空间点在相机坐标系中的坐标为 $\mathbf X_c=(X_c,Y_c,Z_c)^\top$。采用位于光心前方的虚拟像平面，并约定可见点通常满足 $Z_c>0$。由相似三角形得到归一化坐标。

$$
\begin{aligned}
&x_n=\frac{X_c}{Z_c},\\[0.5em]
&y_n=\frac{Y_c}{Z_c}.
\end{aligned}
$$

这里 $x_n,y_n$ 无量纲。若像平面使用米制单位，坐标会乘以物理焦距 $f$。转换为像素后，横纵方向分别使用像素焦距 $f_x,f_y$。

$$
\begin{aligned}
&f_x=fk_x,\\[0.4em]
&f_y=fk_y,\\[0.4em]
&u=f_xx_n+c_x,\\[0.4em]
&v=f_yy_n+c_y.
\end{aligned}
$$

$k_x,k_y$ 是单位长度对应的像素数，$c_x,c_y$ 是主点坐标。手写笔记中的 $\alpha,\beta$ 在正交像素轴约定下分别对应 $f_x,f_y$。

### 2.2 齐次坐标把投影写成矩阵乘法

常用的零斜切内参矩阵为

$$
K=\begin{bmatrix}
f_x&0&c_x\\
0&f_y&c_y\\
0&0&1
\end{bmatrix}.
$$

于是

$$
Z_c\widetilde{\mathbf u}
=K\mathbf X_c
=\begin{bmatrix}
f_xX_c+c_xZ_c\\
f_yY_c+c_yZ_c\\
Z_c
\end{bmatrix}.
$$

记右侧三个分量为 $a,b,c$，恢复像素时应做透视除法。

$$
\begin{aligned}
&u=\frac{a}{c},\\[0.6em]
&v=\frac{b}{c}.
\end{aligned}
$$

手稿中把矩阵乘积直接写成二维 $(u,v)$ 的位置，在整理时补上了这一步。

### 2.3 斜切项与非正交坐标轴

更一般的内参可以写成

$$
K=\begin{bmatrix}
f_x&s&c_x\\
0&f_y&c_y\\
0&0&1
\end{bmatrix}.
$$

其中 $s$ 描述横纵像素坐标的斜切。原稿还给出了含轴夹角 $\theta$ 的形式。在与原稿一致的坐标约定下，可写为

$$
K=\begin{bmatrix}
\alpha&-\alpha\cot\theta&c_x\\
0&\beta/\sin\theta&c_y\\
0&0&1
\end{bmatrix}.
$$

当 $\theta=90^\circ$ 时，它退化为零斜切形式。比较两种写法时，要对应实际矩阵元素，含角度形式中的 $\beta$ 还要经过 $1/\sin\theta$ 缩放。

## 3. 外参把世界坐标变到相机坐标

约定 $R,t$ 表示世界到相机的变换。

$$
\mathbf X_c=R\mathbf X_w+t.
$$

改用齐次坐标后，变换写成

$$
\widetilde{\mathbf X}_c=
\begin{bmatrix}
R&t\\
0_{1\times3}&1
\end{bmatrix}
\widetilde{\mathbf X}_w.
$$

将外参代入成像关系，得到完整的理想投影。

$$
\begin{aligned}
&Z_c\widetilde{\mathbf u}=K[R\;t]\widetilde{\mathbf X}_w,\\[0.6em]
&M=K[R\;t],\\[0.6em]
&\widetilde{\mathbf u}\sim M\widetilde{\mathbf X}_w.
\end{aligned}
$$

相机光心的世界坐标 $\mathbf C_w$ 满足 $R\mathbf C_w+t=0$，因此

$$
\mathbf C_w=-R^{-1}t=-R^\top t.
$$

这也是检查外参方向的方法。代入相机光心后，相机坐标应为零。

## 4. 用 DLT 从已知点估计投影矩阵

### 4.1 每组对应点提供两条方程

![三维控制点与二维像点对应](../../assets/images/posts/camera-calibration-guide/dlt-control-points.svg)

*左侧不同深度的控制点与右侧像点一一对应。每组对应提供两条 DLT 约束，控制点的空间分布决定了方程是否具备足够信息。*

现在假设已有 $n$ 个已知世界点，以及它们在图像中的像素坐标。令投影矩阵按行分块。

$$
M=\begin{bmatrix}m_1^\top\\m_2^\top\\m_3^\top\end{bmatrix}.
$$

其中每个 $m_j$ 是四维列向量。对于第 $i$ 个对应点，有

$$
\begin{aligned}
&u_i=\frac{m_1^\top\widetilde{\mathbf X}_i}{m_3^\top\widetilde{\mathbf X}_i},\\[0.8em]
&v_i=\frac{m_2^\top\widetilde{\mathbf X}_i}{m_3^\top\widetilde{\mathbf X}_i}.
\end{aligned}
$$

消去分母，得到关于投影矩阵元素的线性约束。

$$
\begin{aligned}
&m_1^\top\widetilde{\mathbf X}_i-u_i m_3^\top\widetilde{\mathbf X}_i=0,\\[0.6em]
&m_2^\top\widetilde{\mathbf X}_i-v_i m_3^\top\widetilde{\mathbf X}_i=0.
\end{aligned}
$$

手稿第二条约束中分母对应的行向量应统一为 $m_3$。

### 4.2 构建设计矩阵

将 12 个未知元素依次堆叠为向量。

$$
\mathbf m=\begin{bmatrix}m_1\\m_2\\m_3\end{bmatrix}.
$$

每个对应点生成一个 $2\times12$ 的矩阵块。

$$
A_i=\begin{bmatrix}
\widetilde{\mathbf X}_i^\top&0_{1\times4}&-u_i\widetilde{\mathbf X}_i^\top\\
0_{1\times4}&\widetilde{\mathbf X}_i^\top&-v_i\widetilde{\mathbf X}_i^\top
\end{bmatrix}.
$$

堆叠全部对应点后，得到 $A\in\mathbb R^{2n\times12}$ 和齐次方程 $A\mathbf m=0$。为了排除全零解，并处理带噪声的观测，求解

$$
\begin{aligned}
&\min_{\mathbf m}\|A\mathbf m\|_2^2,\\[0.6em]
&\text{约束}\quad\|\mathbf m\|_2=1.
\end{aligned}
$$

对 $A$ 做奇异值分解。

$$
A=U\Sigma V^\top.
$$

取最小奇异值对应的右奇异向量，即按奇异值降序排列时 $V$ 的最后一列，再按原来的行顺序重排为 $3\times4$ 的矩阵。若软件返回的是 `Vt` 或 `Vh`，应取它的最后一行。

### 4.3 点数、退化与归一化

![图像中的角点覆盖](../../assets/images/posts/camera-calibration-guide/corner-coverage.svg)

*角点分布应覆盖实际工作的图像区域。覆盖改善观测分布，三维 DLT 还需要空间控制点满足非退化条件。*

$M$ 的 12 个元素只能确定到整体尺度，因此有 11 个自由度。一般至少需要 6 组非退化的三维点与二维点对应。若所有世界点都落在同一平面上，单张图像提供的是该平面到图像的单应关系，无法据此唯一恢复一般的 $3\times4$ 投影矩阵。

数值求解前，对二维点和三维点分别平移、缩放。常用做法是把质心移到原点，使二维点到原点的平均距离为 $\sqrt2$，三维点的平均距离为 $\sqrt3$。设对应归一化矩阵为 $T_2,T_3$，在归一化坐标下得到 $M_n$，撤销变换后有

$$
M\sim T_2^{-1}M_nT_3.
$$

### 4.4 从投影矩阵恢复内外参

记估计结果为 $\widehat M=[A_0\;b_0]$。对左侧 $3\times3$ 块做 RQ 分解，可以得到上三角内参和旋转矩阵的初值。由于 DLT 保留整体尺度，整理符号与尺度后应满足

$$
\rho\widehat M=K[R\;t].
$$

通常令 $K_{33}=1$，检查焦距符号、$\det R=1$ 和点的正深度，再由 $Kt=\rho b_0$ 求平移。相机中心也可直接由 $A_0\mathbf C_w+b_0=0$ 求得。带噪声时还应检查旋转正交性，随后进行重投影优化。

## 5. 加入镜头畸变与非线性优化

### 5.1 径向和切向畸变

![径向畸变对网格的影响](../../assets/images/posts/camera-calibration-guide/radial-distortion.svg)

*比较理想网格和畸变后的网格。离主点越远，径向项对像点位置的影响通常越明显。*

设 $x_n,y_n$ 为理想归一化像点，常用模型为

$$
\begin{aligned}
&r^2=x_n^2+y_n^2,\\[0.6em]
&L(r)=1+k_1r^2+k_2r^4+k_3r^6,\\[0.6em]
&x_d=x_nL(r)+2p_1x_ny_n+p_2(r^2+2x_n^2),\\[0.6em]
&y_d=y_nL(r)+p_1(r^2+2y_n^2)+2p_2x_ny_n,\\[0.6em]
&u=f_xx_d+sy_d+c_x,\\[0.6em]
&v=f_yy_d+c_y.
\end{aligned}
$$

原稿使用到 $k_2$，上式补上可选的 $k_3$ 项，取 $k_3=0$ 即得到原稿模型。$k_1,k_2,k_3$ 为径向系数，$p_1,p_2$ 为切向系数。畸变函数的逆通常通过数值方法求解。

### 5.2 用像素重投影误差精化参数

用 $\pi(K,D,R\mathbf X+t)$ 表示包含透视除法和畸变的投影函数。预测像素和观测残差为

$$
\begin{aligned}
&\widehat{\mathbf u}_i=\pi(K,D,R\mathbf X_i+t),\\[0.6em]
&\mathbf e_i=\mathbf u_i-\widehat{\mathbf u}_i.
\end{aligned}
$$

以线性解为初值，可最小化

$$
\min_{K,D,R,t}\sum_i\|\mathbf e_i\|_2^2.
$$

多张图像共同标定时，通常共享 $K,D$，每张图像维护各自的板位姿。手稿提到牛顿法和 Levenberg–Marquardt（LM）方法，其中 LM 常用于非线性最小二乘求解。

手稿还记录了将板几何残差与像素残差共同优化的思路。实现时需要先定义几何残差所约束的点、长度单位和权重。若像素残差与三维长度残差直接混合，它们的数值尺度会影响求解结果。可以按各类残差的噪声模型白化，或明确给出权重。

## 6. 已知相机后，用 DLT 三角测量空间点

### 6.1 将多条成像射线写成线性约束

![双目射线与深度恢复](../../assets/images/posts/camera-calibration-guide/stereo-depth.svg)

*同一空间点在两个视角下形成两条观测射线。图中用校正后的双目模型说明视差与深度的关系，下文的 DLT 可用于一般已标定相机。*

设第 $j$ 台相机的投影矩阵为 $M_j$，其三行分别为 $m_{j1}^\top,m_{j2}^\top,m_{j3}^\top$。同一物理点的像素观测为 $(u_j,v_j)$。该相机提供两条方程。

$$
\begin{aligned}
&(u_jm_{j3}^\top-m_{j1}^\top)\widetilde{\mathbf X}=0,\\[0.6em]
&(v_jm_{j3}^\top-m_{j2}^\top)\widetilde{\mathbf X}=0.
\end{aligned}
$$

两台相机形成 $4\times4$ 的矩阵。

$$
B=\begin{bmatrix}
u_1m_{13}^\top-m_{11}^\top\\
v_1m_{13}^\top-m_{12}^\top\\
u_2m_{23}^\top-m_{21}^\top\\
v_2m_{23}^\top-m_{22}^\top
\end{bmatrix}.
$$

对 $B$ 做 SVD，取最小奇异值对应的右奇异向量。若结果为 $(a,b,c,w)^\top$，且 $w$ 不接近零，则恢复欧氏坐标。

$$
\mathbf X=\frac1w\begin{bmatrix}a\\b\\c\end{bmatrix}.
$$

有 $n$ 个有效视角时，设计矩阵扩展为 $2n\times4$。$w$ 接近零、视线近乎平行或基线过小时，应进一步检查重建条件与不确定性。

### 6.2 去畸变后的坐标要与矩阵匹配

若输入使用去畸变的归一化坐标，则相应投影矩阵写成 $[R_j\;t_j]$。若输入使用理想像素坐标，则使用 $K_j[R_j\;t_j]$。

原稿中的 $D^{-1}$ 可理解为撤销畸变的记号。实际处理原始像素时，还需撤销内参映射，并根据去畸变函数输出的坐标类型选择投影矩阵。

两路观测还应对应同一物理点和同一时刻。对于运动目标，即使每台相机单独定位准确，时间不同步也会造成射线偏离。

### 6.3 用重投影误差优化三维点

![像素观测与重投影残差](../../assets/images/posts/camera-calibration-guide/reprojection-residuals.svg)

*圆点与线段端点表示预测和观测位置，线段展示残差。零散误差与有空间规律的误差应分别检查，优化时也需要关注残差分布。*

线性三角测量给出初值后，保持相机参数固定，进一步优化空间点。

$$
\min_{\mathbf X}\sum_j
\left\|\mathbf u_j-\pi(K_j,D_j,R_j\mathbf X+t_j)\right\|_2^2.
$$

这个目标在像素平面评价投影偏差。若不同观测的定位精度不同，可以按测量协方差加权。

## 7. 异常视角、缺失点与时间滤波

### 7.1 解释误差门限的单位

手稿记录了平均重投影误差门限 $\tau=0.02$。使用前需要确认误差是在像素平面还是归一化平面计算，并明确采用距离还是距离平方。若是在归一化平面计算，像素误差还与焦距有关。

当某个观测存在误匹配时，可以评估不同视角子集，比较重投影误差、正深度和几何条件。过于严格的门限也可能剔除有效观测。

### 7.2 缺失点插值

手稿中“少于 2 台相机时插值”的处理，可用于已有轨迹中的短暂缺失。设缺失时刻 $t$ 位于两个有效时刻 $t_0,t_1$ 之间，线性插值为

$$
\mathbf X(t)=\mathbf X(t_0)
+\frac{t-t_0}{t_1-t_0}
\left[\mathbf X(t_1)-\mathbf X(t_0)\right].
$$

需要满足 $t_1>t_0$，并保留插值点标记。长时间遮挡、目标急转弯或轨迹身份变化时，插值误差可能明显增大。实时系统尚未取得 $t_1$ 处的观测时，需要等待未来数据或另行使用预测模型。

### 7.3 四阶 Butterworth 低通

手稿记录了四阶 Butterworth 低通，用于抑制三维轨迹中的高频波动。应用时还需指定采样率 $f_s$ 和截止频率 $f_c$。

$$
0<f_c<\frac{f_s}{2}.
$$

常规数字滤波器通常针对等间隔采样设计。不等时间戳轨迹需要先明确重采样方案。单向因果滤波会引入延迟，离线前后向滤波可消除相位偏移，但会改变等效幅频响应，并需要处理边界效应。

## 8. 手写原稿与公式核对

整理时统一了像素、齐次像点和世界点的符号，补上透视除法，将 DLT 标定与三角测量分别写成 $2n\times12$ 和 $2n\times4$ 的线性系统，并修正了第二条 DLT 方程的行向量下标。

原稿中与具体程序有关的板几何权重、`0.02` 门限和滤波设置，需要结合所用实现确定。文中的推导可用于逐项核对实现中的输入坐标、矩阵形状、尺度和输出。

![手写原稿第一页：投影模型、内外参与 DLT 标定](../../assets/images/posts/camera-projection-dlt-triangulation/notes-01.jpg)

*原稿第一页，包含投影模型、DLT 标定与畸变笔记。*

![手写原稿第二页：三角测量、优化与轨迹处理](../../assets/images/posts/camera-projection-dlt-triangulation/notes-02.jpg)

*原稿第二页，包含多视图三角测量和轨迹后处理笔记。*
