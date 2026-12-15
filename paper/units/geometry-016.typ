== 凸几何中的选择、逼近与体积不等式

#definition[有限凸包与 Carathéodory 数][
设 $E$ 为实向量空间，$P subset.eq E$。对整数 $k >= 1$，$P$ 的 $k$ 项凸包定义为
$ op("conv")_k(P) = lr(\{ sum_(i=1)^m lambda_i x_i | 1 <= m <= k,\ x_i in P,\ lambda_i >= 0,\ sum_i lambda_i = 1 \}) . $
这些集合随 $k$ 的并集就是通常的凸包。对 $S subset.eq E$，其 Carathéodory 数 $c(S)$ 是使每个 $x in op("conv")(S)$ 都能写成 $S$ 中至多 $n$ 个点的凸组合的最小 $n$，允许取无穷。
]

有限维空间给出一个统一上界，而连通性还能把它降低一维。

#theorem[Carathéodory 与 Fenchel–Bunt 定理][
设 $E$ 为 $d$ 维实赋范空间。对任意 $S subset.eq E$，有 $c(S) <= d + 1$。若 $d >= 1$ 且 $S$ 预连通，则 $c(S) <= d$；更一般地，若 $S$ 至多有 $d$ 个连通分支，结论仍成立。
]

#proof[
先把最小表示化为仿射无关。若一个表示含有超过 $d+1$ 个点，则这些点仿射相关，存在非零系数满足 $sum_i mu_i = 0$ 与 $sum_i mu_i x_i = 0$；沿这些系数扰动权重，直到某项降到零，便得到更短的表示，重复即得 $d+1$ 界。对预连通情形，若某点只能由 $d+1$ 个仿射无关点表示，则按重心坐标的符号可将 $S$ 分成两个不相交非空开集，矛盾；分支数版本对每个分支重复同一论证。标准单纯形的顶点集给出 $d+1$ 的尖锐性，而坐标蜘蛛在 $bb(R)^d$ 中路径连通且有 Carathéodory 数 $d$。
]

精确表示之外，固定点数而允许平均误差，便得到无维数限制的近似版本。

#theorem[Maurey 近似 Carathéodory 定理][
设 $E$ 为实内积空间，$P subset.eq E$ 有界，$a in op("conv")(P)$，$k >= 1$。则存在 $x_1, dots, x_k in P$ 使得
$ norm(a - 1/k sum_(i=1)^k x_i) <= op("diam")(P)/sqrt(k) . $
等价地，对任意 $epsilon > 0$，可取点数 $k$ 的量级不超过 $op("diam")(P)^2 / epsilon^2$，使上述平均与 $a$ 的距离小于 $epsilon$。
]

#proof[
取 $a$ 的有限凸表示 $a = sum_i p_i z_i$。按概率 $p_i$ 独立抽取 $k$ 个样本，其平均的期望为 $a$。两两直径的期望恒等式给出平均平方误差至多
$ 1/k sum_i p_i norm(z_i - a)^2 - 1/k^2 sum_(i j) p_i p_j norm(z_i - z_j)^2 <= op("diam")(P)^2/k . $
因此至少有一个样本平均达到不超过右端的误差；把表示取细或取极限即得所述存在性。
]

在度量极限方面，紧凸集对 Hausdorff 度量是封闭的。

#theorem[Blaschke 选择定理][
设 $V$ 为有限维实赋范空间，$cal(K)(V)$ 为非空紧凸集全体并赋 Hausdorff 度量。若一列 $K_n in cal(K)(V)$ 一致有界，则它有子列在 Hausdorff 度量下收敛到某个 $K in cal(K)(V)$。等价地，对任意紧集 $C subset.eq V$，包含于 $C$ 的凸体集合是紧的。
]

#proof[
一致有界性把序列放入一个紧包络。由紧性可取子列在 Hausdorff 度量下收敛到非空紧集 $K$；每个 $K_n$ 凸，而凸集是闭的，故极限 $K$ 仍凸。包含在固定紧包络中的凸体族是闭的且全有界，因而紧。进一步，凸体体积在 Hausdorff 度量下连续，且满维凸体与其边界的 Hausdorff 距离等于两者本身的 Hausdorff 距离，由此可用对称差控制体积误差。
]

体积不仅连续，还受差体大小的控制。

#theorem[Rogers–Shephard 差体不等式][
设 $E$ 为 $n$ 维实内积空间，$K subset.eq E$ 为紧凸集。则
$ 2^n op("vol")(K) <= op("vol")(K-K) <= binom(2n, n) op("vol")(K) . $
左端由 Brunn–Minkowski 不等式得到，当 $K$ 中心对称时取等号；右端是 Rogers–Shephard 不等式。更一般地，对 $lambda >= 0$，
$ op("vol")(K - lambda K) <= (1 + lambda)^n / 2^n op("vol")(K-K) . $
]

#proof[
在 $E times bb(R)$ 中考虑凸包 $op("conv")_((K times \{0\}) union (-K times \{1\}))$，其在高度 $nu$ 的截面恰为 $(1-nu)K - nu K$。由 Brunn–Minkowski 的凹性，截面体积在 $nu = 1/2$ 处最大，最大值为 $op("vol")(K-K)/2^n$；对截面体积积分并用 Beta 积分估计，化简后得到组合数上界。下界只需对 $K$ 与 $-K$ 应用 Brunn–Minkowski：$2^n op("vol")(K) <= op("vol")(K+(-K)) = op("vol")(K-K)$。中心对称时 $K-K = 2K$，故取等号。
]

重心则把体积分成不能过分偏斜的两部分。

#theorem[Grünbaum 重心半空间定理][
设 $E$ 为 $d$ 维实内积空间，$d >= 1$，$K subset.eq E$ 为正体积紧凸体，$b$ 为其重心，$v != 0$。则过 $b$ 且法向为 $v$ 的任一闭半空间截得的体积至少为
$ (d/(d+1))^d op("vol")(K) > e^(-1) op("vol")(K) . $
对远离重心的半空间，有由方向宽度控制的定量衰减；在 Minkowski 球邻域中也有相应的体积收缩界。
]

#proof[
沿 $v$ 方向作超平面截面，记截面体积函数为 $f(t)$。$d=1$ 时由重心定义直接得到结论；对 $d>=2$，Brunn–Minkowski 定理说明 $f$ 的 $1/(d-1)$ 次幂为凹函数。重心条件给出一阶矩位置，于是问题化为一维凹密度估计：较小子区间在重心一侧的质量比例至少为 $(d/(d+1))^d$，最坏情形由单纯形达到。远离重心的衰减则由截面凹性与方向宽度共同控制。
]

同一套度量语言还给出闭有界凸集超空间的完备性、凸包映射的非扩张性，以及 Rådström 支撑函数对非空有界集的等距描述。双描述对用有限射线族与有限不等式族表示尖多面锥，极射线由紧核的维数判定，增量割平面保持双描述性质；Fourier–Motzkin 消元在坐标投影下保持多面体与多面体并，约束 zonotope 的广义交有显式生成元公式。Chebyshev 中心在正定半范数下存在，并在本质严格凸时唯一；椭球恰由所有过内点的二维仿射截面为椭圆来刻画。Blaschke 滚动定理将紧凸体的局部 $lambda$-凸与全局 $lambda$-凸等同；Goodman–Pollack–Wenger 定理把高维超平面横截化为一致分离条件，并推出 Hadwiger 的平面线横截判据。离散方面，高斯夹逼对数凹密度的网格化、退火与量化 Metropolis 游走共同给出 Lovász–Vempala 型随机积分保证；Steiner 多项式与曲率路径的 John 位置全变差界则提供曲率路径的有限方向离散。
