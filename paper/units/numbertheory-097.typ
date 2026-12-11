== 随机乘法函数、临界乘法混沌与环面挠点

设 $(Omega, mu)$ 为概率空间。Steinhaus 分布是单位圆周上的 Haar 概率测度在 $bb(C)$ 中的像，Rademacher 分布是 $1/2 (delta_1 + delta_(-1))$。二者都是支集在单位圆周上、对共轭不变的概率测度，其上单项式 $z^a overline(z)^b$ 两两正交，一切模的幂的期望均为 $1$。

#definition[随机乘法函数][随机函数 $f : bb(N) -> Omega -> bb(C)$ 称为 Steinhaus 型的，若 $f(0) = 0$、$f(1) = 1$、$f(m n) = f(m) f(n)$，且各 $f(p)$ 独立并服从 Steinhaus 分布；称为 Rademacher 型的，若乘法性只在 $m$、$n$ 互素时要求、非无平方因子处取零，各 $f(p)$ 独立并服从 Rademacher 分布。]

两类过程在无穷乘积空间上典范地存在，其联合分布由素数处的取值唯一确定；恒等于 $1$ 的函数不是其中任何一种。

#theorem[正交性与短区间四阶矩][在 Steinhaus 情形有 $integral f(m) overline(f(n)) dif mu = 1_(m = n)$，在 Rademacher 情形右端还需加上 $m$ 无平方因子的限制；故对任意有限集 $J$ 与复权 $a_n$ 有 $integral norm(sum_(n in J) a_n f(n))^2 dif mu <= sum_(n in J) norm(a_n)^2$。此外，对整数 $0 <= u <= v$、$v >= 1$，有
$ integral norm(M_f(v) - M_f(u))^4 dif mu <= 2^70 v^(2/3) (v - u)^(4/3) (log(2 v))^(52/3). $]

#proof[一、二阶矩的恒等式由素数取值的独立性与单项式正交性直接展开得到；四阶矩展开后归结为乘积相等的除数四元组计数，再按最大素因子逐层分解并对二进区间求和。]

记 $P(n)$ 为 $n$ 的最大素因子，$F_y(s) = sum_(P(n) <= y) f(n) n^(-s)$ 为截断随机欧拉乘积。

#theorem[截断欧拉乘积的均方][设 $y >= 1$。在 Steinhaus 情形，当 $"Re"(s) > 0$ 时有 $F_y(s) = product_(p <= y) (1 - f(p) p^(-s))^(-1)$；在 Rademacher 情形，对一切 $s$ 有 $F_y(s) = product_(p <= y) (1 + f(p) p^(-s))$。量 $C_f(y) = bb(E)[norm(F_y(1/2 + i t))^2]$ 与 $t$ 无关，并分别等于 $product_(p <= y) (1 - 1/p)^(-1)$ 与 $product_(p <= y) (1 + 1/p)$。]

光滑部分和 $Psi_f(z, y) = sum_(n <= z, P(n) <= y) f(n)$ 关于由小素数取值生成的 $sigma$-代数族构成鞅；整条临界线上的能量则满足离散展开与 Parseval 恒等式。

#definition[局部欧拉能量][对整数 $N$ 与 $y > 1$，令
$ H_N(y) = 1/(log y) integral_(N - 1/2)^(N + 1/2) norm(F_y(1/2 + i t))^2 dif t, $
并以 $H_N^circle.small(y)$ 表示在同一区间上删去 $abs(t) <= (log log y)^(-1/2)$ 后所得的穿孔局部欧拉能量。]

#theorem[分数阶矩界][存在绝对常数 $C$，使对两种模型、$y >= 16$、$2/3 <= q < 1$ 及 $N in bb(Z)$，有
$ bb(E)[H_N^circle.small(y)^q] <= C (C_f(y) / log y)^q / ((1 - q) sqrt(log log y)). $
此外 $bb(E)[H_N(y)] = C_f(y) / log y$，故对 $0 <= q <= 1$ 有 $bb(E)[H_N(y)^q] <= (C_f(y) / log y)^q$。]

#proof[先以一维 Sobolev 不等式把区间上的上确界化为能量与导数能量的平均，再对每个素数的倾斜测度应用对数障碍的选票界与定量的 Lindeberg 上尾不等式，最后按二进分解与 Mertens 型界拼合。]

#corollary[几乎必然的大涨落][对任意满足 $V(x) -> infinity$ 的函数 $V$，几乎必然存在无穷多个 $x$ 使 $abs(M_f(x)) >= sqrt(x) V(x)$；特别地，$abs(M_f(x)) / sqrt(x)$ 几乎必然无界。]

$V$ 不趋于无穷时该结论失效。二进最大四阶矩不等式与超指数网格 $x_i = floor(exp(i^(c_0)))$ 上的稀疏网格插值给出从短区间到整条实轴的一致控制。

#theorem[乘法环面上的 Manin–Mumford 定理][设 $sigma$ 为有限指标集，$V subset sigma -> bb(C)$ 为 Zariski 闭且不可约的仿射子簇。若挠点集 $V inter mu_infinity^sigma$ 在 $V$ 中 Zariski 稠密，则 $V$ 是由有限多个 Laurent 二项式方程 $product_(k in sigma) z_k^(a_(i k)) = zeta_i$ 所定义的乘法陪集，其中各 $zeta_i$ 为单位根。]

#proof[先作圆分下降，把在挠点上消失的 Laurent 多项式的系数压到某个有限圆分域；再由 Mann 定理与不可约性刚性定出指数格的正交环面，最后利用二项式理想的有限生成性得出结论。]

在平面上这给出 Ihara–Serre–Tate 定理；一维情形可直接验证，不可约性与稠密性两个假设均不可去。

#theorem[定量素数定理][对任意 $A > 0$，存在 $C > 0$，使对一切 $y >= 2$ 有 $abs(theta(y) - y) <= C y / (log y)^A$。]

#proof[对 von Mangoldt 函数的二阶 Riesz 平均应用 Perron 公式，把围道移入经典的零自由矩形，并以 $log((s - 1) zeta(s))$ 的整体全纯分支的对数增长界控制复阶数 Hankel 展开的误差。]

其输入包括两侧的 Mertens 界 $c_1 log y <= product_(p <= y) (1 - 1/p)^(-1) <= c_2 log y$ 与 Chebyshev 型的加权素数和界。
