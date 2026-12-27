# PC-90962 ｜ 圆盘在所有频率下的全局最优性与唯一性

[CONSOLIDATED.md](CONSOLIDATED.md) · [CERTIFICATES.md](CERTIFICATES.md) · [README](../README.md)

Zongzheng Zhang（Tsinghua University） · 2026 年 12 月 27 日 · 供复核的本地完整解候选稿

[正式题面](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605) · [七页英文主证明](PC-90962-contact4.pdf) · [主证明源稿](contact4.md) · [主证书记录](verify_contact4-output.txt)

## 结论

设 $\Omega$ 是面积为 $\pi$ 的任意平面有界开凸集。令 $u_\Omega\in H^1_0(\Omega)$ 解
$$
(-\Delta+i\omega)u_\Omega=1,\qquad Q_\Omega=\int_\Omega u_\Omega .
$$
对于每个有限的 $\omega\ge0$，本稿得到
$$
|Q_\Omega|\le |Q_B|,\qquad
|Q_\Omega|=|Q_B|\ \Longleftrightarrow\ \Omega=B+x ,
$$
其中 $B$ 是单位圆盘，$x$ 是任意平移向量。物理量是先对复速度积分，再取模。主稿用 $q_\Omega=Q_\Omega/\pi$，这只改变共同尺度。

这是计算机辅助证明。下文给出论证路线和复核入口。主证明须与引用的引理及证书一起阅读。没有使用 Lean，尚无外部数学评审确认本轮全解。[原提交 #9471](https://github.com/OpenRSI-Foundation/physics-commons/issues/9471) 的评审仅针对当时的部分解。

## 为什么只需排除等振幅

固定任意非圆截面，考察 $|q_B|-|q_\Omega|$。它由预解算子的连续性随频率连续，在零频严格为正。如果某个频率非圆截面持平或胜出，那么必有一个频率让两个复流量的模相等。

设 $\theta_U=-\arg q_U$，则在等模处，两向量之差在平均相位方向上的投影恰好为零。具体说，$\bar\theta=(\theta_B+\theta_\Omega)/2$ 时
$$
\operatorname{Re}\{e^{i\bar\theta}(q_B-q_\Omega)\}
=(|q_B|-|q_\Omega|)\cos((\theta_B-\theta_\Omega)/2).
$$
[实参数预解算子和热含量估计](outer4.md)将剩余接触点的相位差限制在 $0.034$ 弧度以内。主证明在每个频率区间选两个固定方向夹住平均相位，并证明差向量在两个方向的投影都严格为正。夹在其中的平均方向可以写成两者的正线性组合，因而出现矛盾。

## 哪些频率由哪部分证明

记 $k=\sqrt\omega$，$d=P(\Omega)/(2\pi)-1$。左列同时用到 $k$ 与 $\omega$，注意平方关系。

| 频率 | 排除非圆竞争者的依据 |
|---|---|
| $0\le\omega\le26$ | [低频比较](mixed3.md)依次衔接 $29/4,10,14,17,22,26$ 六个上端点。 |
| $26<\omega<256$ | [主证明](contact4.md)在 $5.099\le k\le16$ 排除全部接触点。因为 $5.099^2<26$，两端均有覆盖。 |
| $16\le k\le22$ | [外围周长界](outer4.md)迫使 $d<0.51/16^2<0.00210$。[曲率测度和谱估计](inner4.md)第四行排除这一区间内的非圆截面。 |
| $22\le k\le25.5$ | $d<0.465/22^2<0.001$，适用[三阶混合模态估计](triples.md)。 |
| $25.5\le k\le33.5$ | $d<0.575/25.5^2<0.001$，仍适用同一估计。 |
| $\omega\ge1100$ | [高频全局比较](triples.md)成立，且 $33.5^2=1122.25>1100$。 |

## 低阶非对称模态的困难如何处理

把黎曼映射的原点选在最大保角半径处，旋转参数使 $F'(0)=a>0$。这个定心消去了二次项，无需假设截面本身对称。写
$$
F(z)=a_0+az+\sum_{n\ge3}a_nz^n,\qquad
p_n=n|a_n|^2,\qquad \mu=\sum_{n\ge3}p_n=1-a^2 .
$$
非圆截面一定有 $\mu>0$。下列三个步骤把原来无法控制的项连起来。

1. **用周长约束限制各阶系数能同时有多大。** 对 $\sqrt{F'}$ 的系数使用带权柯西不等式，主证明式 (2) 给出一族含自由参数的线性约束。它能区分同一总质量下集中在低阶与分散到高阶的情形。
2. **先保留三次项的符号。** 写 $g=F'/a-1$、$S=g/(1+g)$、$T=gS$。从 $T=g^2-gT$ 出发，梯度项与泊松项中指向同一输出阶数的项先合并，再取绝对值。解析函数 $S/z^2$ 的模不超过一，乘法在 Hardy 空间上为压缩映射，用它控制其余项。低阶不再承担所有高阶卷积可能带来的最坏代价。
3. **按输出阶数逐个分配误差。** 每个三次相互作用的输出阶为 $l=m+n-1$，严格大于两个输入阶。主证明式 (4) 用这个顺序做递推，式 (5) 和调和和估计覆盖 $l>140$ 的所有输出。两条投影各留下至少 $0.001\mu/A^{3/2}$ 的正下界，其中 $A$ 是该区间的 $\omega$ 左端点。这条下界用于反证中限定的参数与方向。

## 含直线段的极大截面

全局比较覆盖直边、角点和不光滑的凸边界。共形论证在开圆盘内进行，通过内层凸像的周长极限和零迹能量估计处理边界。高频的对数径向图和[中高频曲率测度估计](inner4.md)允许曲率为测度。由此可直接将每个含直边的截面纳入非圆情形，不需要逐一移动直边端点。早期局部形状变分得到的接点分类没有用作这里的假设。

## 独立复现

在解压后的目录，使用安装了 Python 3.12 的虚拟环境，保留断言，运行

~~~sh
python -m pip install -r requirements.txt
python -I -B replay.py
python -I -B coverage4.py
python -I -B kernel_audit4.py
~~~

第一步安装 NumPy 2.3.5 和 python-flint 0.9.0。安装后可离线运行。第二步核对文件校验值，在临时目录重建曲率谱数据，重跑 27 个验证程序并核对记录。第三步使用标准库独立检查覆盖关系、两个方向、周长阈值及四组径向表传递。第四步[独立核对积分表](kernel_audit4.py)，先通分再做精确整数乘法，逐个核查 2,029,019 个矩阵元素。四次项的取整误差向上取整后最大为 $85238/10^{23}$，小于证明使用的 $544100/10^{23}$，见[核对记录](kernel_audit4-output.txt)。只复查新的中频估计可运行 `python -I -B verify_contact4.py`。

[主验证器](verify_contact4.py)把 $k$ 划成 215 个闭区间，每个区间两个方向，合计 430 项、16,016 个质量子区间。程序用区间算术、整数矩阵乘法和 Bernstein 多项式上下界覆盖区间内部。最小配对余量下界为 $1.22856\times10^{-5}$，见 $k\in[15.713,15.838]$ 的负方向。这是辅助不等式的余量。由于截面可任意接近圆盘，实际振幅差不存在对所有非圆截面统一的正下界。

复跑验证的是有限不等式。还需逐项审阅从偏微分方程到这些不等式的推导、解析尾界以及程序对公式的实现。解压包的 README 提供英文依赖索引。早期附录中关于未解区间的说法记录了各自成稿时的进度。

## 来源和边界

题目、圆盘公式及距离恒等式来自 Xinglang Zhang 与 Zhiqing Cui 的[原提案及论文](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605)。[此前的 #9437](https://github.com/OpenRSI-Foundation/physics-commons/issues/9437) 已给出定性的近圆及高频定理。这里不对重合部分主张优先权。本稿在 [#9471](https://github.com/OpenRSI-Foundation/physics-commons/issues/9471) 的基础上继续推导，使用 OpenAI Codex 辅助研究、编写程序及交叉核对。未把这些核对视作外部同行评议。
