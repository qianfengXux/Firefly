"""贝塞尔曲线与三次 B 样条教学实验，运行后在 figures/ 中生成配图。"""
from pathlib import Path
from math import comb
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from scipy.interpolate import BSpline, make_interp_spline, CubicSpline

plt.rcParams.update({"font.sans-serif": ["Microsoft YaHei", "SimHei", "DejaVu Sans"],
                     "axes.unicode_minus": False, "font.size": 11})
OUT = Path(__file__).resolve().parent / "figures"
OUT.mkdir(exist_ok=True)


def bezier(control, t):
    """control 为 (n+1,d) 控制点，t 为 [0,1] 内的一维参数数组。"""
    control = np.asarray(control, dtype=float)
    t = np.asarray(t, dtype=float).reshape(-1)
    degree = len(control) - 1
    weights = np.array([comb(degree, i) * t**i * (1-t)**(degree-i)
                        for i in range(degree+1)]).T
    return weights @ control


def casteljau(control, t):
    """逐层线性插值，返回每一层点，最后一层就是曲线点。"""
    levels = [np.asarray(control, dtype=float)]
    while len(levels[-1]) > 1:
        points = levels[-1]
        levels.append((1-t)*points[:-1] + t*points[1:])
    return levels


def finish(fig, name):
    for ax in fig.axes:
        ax.grid(alpha=.2)
    fig.tight_layout()
    fig.savefig(OUT / name, dpi=170, bbox_inches="tight")
    plt.close(fig)


def main():
    t = np.linspace(0, 1, 500)
    control = np.array([[0., 0.], [1., 3.], [3., -1.], [4., 2.]])
    curve = bezier(control, t)
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.plot(*control.T, "o--", color="gray", label="控制多边形")
    ax.plot(*curve.T, lw=2.5, label="三次贝塞尔曲线")
    for i, point in enumerate(control):
        ax.annotate(f"P{i}", point, xytext=(6, 7), textcoords="offset points")
    for j, points in enumerate(casteljau(control, .4)[1:]):
        ax.plot(*points.T, "o-", label=f"t=0.4，第 {j+1} 层")
    ax.set(xlabel="x", ylabel="y", title="控制点决定形状，递推插值得到曲线点")
    ax.legend(fontsize=9)
    finish(fig, "01-bezier-construction.png")

    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    for i in range(4):
        axes[0].plot(t, comb(3, i)*t**i*(1-t)**(3-i), label=f"b{i},3")
    axes[0].set(title="三次 Bernstein 基函数", xlabel="t", ylabel="权重")
    axes[0].legend()
    knots = np.array([0., 0., 0., 0., 1., 2., 3., 4., 4., 4., 4.])
    u = np.linspace(0, 4, 600)
    basis = BSpline(knots, np.eye(7), 3, extrapolate=False)(u)
    np.testing.assert_allclose(basis.sum(axis=1), 1, atol=1e-12)
    for i in range(7):
        axes[1].plot(u, basis[:, i], label=f"N{i},3")
    axes[1].set(title="三次 B 样条基函数及局部支撑", xlabel="u", ylabel="权重")
    axes[1].legend(fontsize=8, ncol=2)
    finish(fig, "02-basis-functions.png")

    points = np.array([[0., 0.], [1., 2.], [2., -1.], [3., 2.5],
                       [4., .5], [5., 2.], [6., 0.]])
    changed = points.copy()
    changed[2, 1] += 1.5
    # 相同控制点序列，分别作为一段六次贝塞尔和分段三次 B 样条的控制点。
    spl = BSpline(knots, points, 3, extrapolate=False)
    spl_changed = BSpline(knots, changed, 3, extrapolate=False)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    pairs = [(bezier(points, t), bezier(changed, t)), (spl(u), spl_changed(u))]
    for ax, (original, edited), title in zip(axes, pairs,
            ["一段六次贝塞尔：内部参数区间全局受影响", "三次 B 样条：影响限于对应基函数的支撑"]):
        ax.plot(*original.T, label="原曲线")
        ax.plot(*edited.T, "--", label="移动一个控制点后")
        ax.plot(*points.T, "o:", color="gray", alpha=.6)
        ax.plot(*changed[2], "r*")
        ax.set(title=title, xlabel="x", ylabel="y")
        ax.legend(fontsize=8)
    # 点 2 的基函数支撑为 [0,3)，因此 [3,4] 内曲线保持一致。
    np.testing.assert_allclose(spl(u[u >= 3]), spl_changed(u[u >= 3]))
    finish(fig, "03-control-point-effects.png")

    x = np.array([0., 1., 2., 3., 4., 5.])
    y = np.array([0., 1.5, .2, 2., 1., 1.7])
    xx = np.linspace(x[0], x[-1], 500)
    interpolant = make_interp_spline(x, y, k=3)
    np.testing.assert_allclose(interpolant(x), y, atol=1e-12)
    np.testing.assert_allclose(interpolant(xx), CubicSpline(x, y)(xx), atol=1e-12)
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.plot(x, y, "ko", label="待插值数据")
    ax.plot(xx, interpolant(xx), label="求解系数后的三次 B 样条插值")
    ax.plot(xx, BSpline(interpolant.t, y, 3)(xx), "--", label="把数据值直接当系数")
    ax.set(title="插值需要求系数，直接放入数据通常不会经过各点", xlabel="x", ylabel="y")
    ax.legend(fontsize=9)
    finish(fig, "04-interpolation-vs-control.png")

    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    for bc, label in [(None, "not-a-knot"), ("natural", "自然边界"), ("clamped", "两端斜率为零")]:
        s = make_interp_spline(x, y, k=3, bc_type=bc)
        axes[0].plot(xx, s(xx), label=label)
    axes[0].plot(x, y, "ko")
    axes[0].set(title="边界条件改变端部形状", xlabel="x", ylabel="y")
    axes[0].legend(fontsize=8)
    path = np.array([[0., 0.], [.1, 1.8], [.3, 2.], [2., 2.2], [3., 0.]])
    chord = np.r_[0., np.cumsum(np.linalg.norm(np.diff(path, axis=0), axis=1))]
    chord /= chord[-1]
    for parameter, label in [(np.linspace(0, 1, len(path)), "均匀参数"), (chord, "弦长参数")]:
        s = make_interp_spline(parameter, path, k=3, axis=0)
        axes[1].plot(*s(t).T, label=label)
        np.testing.assert_allclose(s(parameter), path, atol=1e-12)
    axes[1].plot(*path.T, "ko")
    axes[1].set(title="二维路径的参数分配也影响形状", xlabel="x", ylabel="y")
    axes[1].legend(fontsize=8)
    finish(fig, "05-boundaries-and-parameters.png")
    # 拼接示例的两个参数区间长度相同，连接点处导数完全一致。
    following = np.array([[4., 2.], [5., 5.], [7., -1.], [8., 1.]])
    fig, ax = plt.subplots(figsize=(8, 4.5))
    for cp, label in [(control, "第一段"), (following, "第二段")]:
        ax.plot(*bezier(cp, t).T, lw=2, label=label)
        ax.plot(*cp.T, "o--", alpha=.45)
    ax.annotate("连接点：位置与一阶导数连续", (4, 2), xytext=(3, -.7),
                arrowprops={"arrowstyle": "->"})
    ax.set(title="两段三次贝塞尔的 C¹ 拼接", xlabel="x", ylabel="y")
    ax.legend()
    finish(fig, "06-bezier-joining.png")

    simple = make_interp_spline([0., 1., 2.], [0., 1., 0.], k=3, bc_type="natural")
    grid = np.linspace(0, 2, 401)
    fig, axes = plt.subplots(3, 1, figsize=(8, 7), sharex=True)
    for order, ax, label in zip(range(3), axes, ["函数 S(x)", "一阶导数 S′(x)", "二阶导数 S″(x)"]):
        ax.plot(grid, simple(grid, nu=order), lw=2)
        ax.axvline(1, color="gray", ls="--", alpha=.6)
        ax.set(ylabel=label)
    axes[0].plot([0, 1, 2], [0, 1, 0], "ko")
    axes[0].set_title("自然三次样条：连接处的函数与前两阶导数连续")
    axes[-1].set_xlabel("x")
    finish(fig, "07-spline-derivatives.png")

    # 数学动画由坐标直接绘制，帧率与参数增量固定，便于观察递推过程。
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.plot(*curve.T, color="lightgray", lw=2)
    ax.plot(*control.T, "o--", color="gray", alpha=.6)
    lines = [ax.plot([], [], "o-", lw=2, color=color)[0]
             for color in ["#168aad", "#f4a261", "#d62828"]]
    moving = ax.text(.03, .94, "", transform=ax.transAxes)
    ax.set(xlim=(-.4, 4.4), ylim=(-1.4, 3.4), xlabel="x", ylabel="y",
           title="de Casteljau：同一个 t，连续做三层线性插值")
    ax.grid(alpha=.2)
    fig.tight_layout()
    def animate_bezier(value):
        for line, layer in zip(lines, casteljau(control, value)[1:]):
            line.set_data(layer[:, 0], layer[:, 1])
        moving.set_text(f"t = {value:.2f}")
        return lines + [moving]
    animation = FuncAnimation(fig, animate_bezier, frames=np.linspace(0, 1, 61), interval=80)
    animation.save(OUT / "08-casteljau-animation.gif", writer=PillowWriter(fps=12))
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 4.5))
    original = spl(u)
    ax.plot(*original.T, color="gray", ls="--", label="初始曲线")
    line, = ax.plot([], [], lw=2, label="当前曲线")
    polygon, = ax.plot([], [], "o:", alpha=.6, label="控制多边形")
    star, = ax.plot([], [], "r*", ms=12)
    ax.set(xlim=(-.4, 6.4), ylim=(-2.8, 3.2), xlabel="x", ylabel="y",
           title="移动 C2：只影响基函数 N(2,3) 的支撑范围")
    ax.grid(alpha=.2)
    ax.legend(fontsize=9)
    fig.tight_layout()
    def animate_bspline(phase):
        cp = points.copy()
        cp[2, 1] += 1.4*np.sin(phase)
        values = BSpline(knots, cp, 3)(u)
        line.set_data(values[:, 0], values[:, 1])
        polygon.set_data(cp[:, 0], cp[:, 1])
        star.set_data([cp[2, 0]], [cp[2, 1]])
        return line, polygon, star
    animation = FuncAnimation(fig, animate_bspline,
                             frames=np.linspace(0, 2*np.pi, 72, endpoint=False), interval=80)
    animation.save(OUT / "09-bspline-animation.gif", writer=PillowWriter(fps=12))
    plt.close(fig)
    print("已生成 7 张静态图和 2 张动画，数学检查通过。")


if __name__ == "__main__":
    main()
