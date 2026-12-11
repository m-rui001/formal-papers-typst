== 随机过程：可测性、停时与高斯场

设 $Y$ 为开集可测的 Hausdorff 空间，$mu$ 为其上的有限测度，$s subset Y$ 为解析集。则 $s$ 对 $mu$ 零可测，且对任意 $epsilon > 0$ 存在紧集 $K subset s$ 使 $mu s <= mu K + epsilon$；在 $sigma$-有限测度下，$s$ 的外测度等于其紧子集测度的上确界。这是首达时可测性论证的基础。

#theorem[Dellacherie 的 Borel 首达定理][
设 $E$ 为 Polish 状态空间，$cal(F)$ 为 $bb(R)_(>= 0)$ 上右连续且关于有限测度 $P$ 完备的滤子，$X$ 为 $cal(F)$-适应、轨道处处右连续的 $E$-值过程，$B subset E$ 为 Borel 集。则首达时 $tau_B = inf { t >= 0 | X_t in B }$ 是 $cal(F)$-停时。
]
#proof[把事件 ${tau_B < t}$ 写成可数多个时刻的进入事件之并，用右连续性把每个进入事件化为解析集，再由零可测性与完备性补全。]

两个过程称为互为修正，若对每个指标 $t$ 有 $X_t = Y_t$ 几乎处处；若几乎处处的轨道完全相同，则称为不可区分。不可区分蕴含修正，指标集可数时二者等价。修正保持有限维分布、独立增量性与高斯性；在可分时间集上，轨道几乎处处连续或右连续的过程，其修正必不可区分。过程在 $t_0$ 处依测度连续，是指 $X_t$ 依测度收敛于 $X_(t_0)$。

#theorem[Doob 的联合可测修正定理][
设 $X : bb(R)^d -> Omega -> bb(R)$ 逐截面几乎处处可测且依测度连续，则 $X$ 有联合可测的修正。
]
#proof[紧集上的依测度连续性给出一致性，用二进格点舍入得到可数值可测逼近，再抽取几乎处处收敛的子列。]

随机时间 $tau$ 称为可料停时，若随机射线 $chevron.l tau, infinity chevron.r$ 属于可料 $sigma$-代数；若存在一列停时 $sigma_n$ 逐点递增、严格小于 $tau$ 并逐点收敛于 $tau$，则称 $tau$ 可宣布。每个可宣布的随机时间都是可料停时，因而是停时；可料停时对逐点取小与可数上确界封闭，在离散时间上可料性等同于先见性。开集的首达时在右连续滤子下是停时。

#theorem[可达与全不可达分解][
设 $P$ 为有限测度，$tau$ 为第二可数有底线性序上的停时。则存在可达停时 $tau_a$ 与全不可达停时 $tau_i$，使 $tau = min(tau_a, tau_i)$，且在 $tau_a < infinity$ 上 $tau_a != tau_i$。
]
#proof[用可数多个可料停时覆盖 $tau$ 的有限部分并作互不相交化，余下的部分即全不可达。]

若停时有连续单调补偿子且几乎必然不为零，则它与任何可宣布停时几乎处处不相等。

设 $T$ 为紧的第二可数局部紧空间，$f : Omega -> C(T, bb(R))$ 为连续轨道的实值高斯过程。由 Fernique 定理，存在 $C > 0$ 使 $integral exp(C norm(f(omega))^2) dif P < infinity$；特别地，$norm(f)$ 的任意有限次幂可积，均值函数与协方差函数分别连续。

独立同分布的中心化高斯过程作正交线性组合后仍与原过程同分布。设增广块核在 $T plus kappa$ 上为协方差核，记 $S^+$ 为观测协方差矩阵的 Moore–Penrose 伪逆，则广义 Schur 补 $k(x,x') - sum_(i j) c_i(x) (S^+)_(i j) c_j(x')$ 仍为协方差核，并给出以条件均值与该核为特征的连续指标高斯过程，它正是对有限个线性泛函作条件化所得的正则条件分布。

#theorem[Loève 定理][
设随机场 $Z$ 二阶可积、均值为常数、协方差平稳，即 $"cov"[Z_x, Z_y] = C(x - y)$。则 $Z$ 沿方向 $u$ 为 $kappa$ 次均方可微，当且仅当 $t |-> C(t u)$ 在 $0$ 处 $2 kappa$ 次可微。
]
#proof[将 $Z$ 嵌入 $L^2(P)$，由内积 $chevron.l Z_s, Z_t chevron.r = C(s - t) + m^2$ 把 Hilbert 空间值曲线的可微性化为协方差函数的可微性。]

由 Bochner 表示，这一条件又等价于谱测度下 $norm(omega)^(2 kappa)$ 可积；对高斯尺度混合协方差 $integral_0^infinity exp(-u norm(h)^2) g(u) dif u$，相应的光滑阶由 $u^kappa g(u)$ 在 $(0, infinity)$ 上的可积性决定。对零均值弱平稳场作空间卷积滤波 $(K * Z)(s) = integral K(s - u) Z(u) dif u$，$K in L^1$，则滤波结果仍二阶可积且均值为零，其协方差由频响 $hat(K)(xi) = integral exp(i chevron.l xi, v chevron.r) K(v) dif v$ 的模平方调制谱密度。

特别地，若二元零均值弱平稳场的谱密度 $f(xi)$ 逐点半正定且 $f_(1 1)(xi) > 0$，则任意线性预测的均方误差不小于 $integral (f_(0 0)(xi) - norm(f_(0 1)(xi))^2 / f_(1 1)(xi)) dif xi$，且当 $hat(K)(xi) = f_(0 1)(xi) / f_(1 1)(xi)$ 几乎处处成立时取等号。

分数布朗运动的协方差核为 $R_H(s,t) = frac(1,2)(s^(2H) + t^(2H) - abs(t - s)^(2H))$。当 $0 < H <= 1$ 时 $R_H$ 是正半定协方差核，$H = 1/2$ 时退化为 $min(s,t)$。以它为协方差的中心化高斯过程具有平稳高斯增量，其方差为 $abs(t-s)^(2H)$，有处处连续、局部 Hölder 的修正，并在 $0 < H < 1$ 时满足强局部非确定性。双侧分数布朗运动与双分数布朗运动 $2^(-K)((s^(2H) + t^(2H))^K - abs(t-s)^(2 H K))$ 的协方差核在相应参数范围内同样正半定。对 $0 < delta < H$，$[0,1]$ 上 Hölder 半范数 $N_delta(X)$ 的任意有限次矩可积，且存在 $C > 0$ 使 $P(N_delta(X) <= x) >= exp(-C/x)$，$0 < x <= 1$。

#theorem[Kahane 的图维数定理][
设 $0 < H <= 1$，$X$ 为 $m$ 维分数布朗运动，$0 <= a < b$。则几乎处处 $op("dim")_H lr(\{ (t, X_t) | t in [a, b] \}) = min(1/H, m + 1 - m H)$。
]
#proof[上界由局部 Hölder 正则性与 Besicovitch–Ursell 型图覆盖给出，下界由图上 Riesz 能量积分的有限性得到。]

当 $0 < H < 1/2$ 时，再生核 Hilbert 空间实现为支集在 $[0,1]$ 内的分数阶 Sobolev 空间，区间示性函数在其中稠密，且 $norm(1_([0,t]) - 1_([0,s]))^2 = abs(t-s)^(2H)$；在 $0$ 处为零的 $alpha$-Hölder 函数（$H + 1/2 < alpha <= 1$）嵌入其中。

#theorem[Cameron–Martin 平移公式][
设 $0 < H < 1/2$，$u$ 属于分数布朗运动的 Cameron–Martin 空间，$h_u(t) = chevron.l u, 1_([0,t]) chevron.r$，$Z_u$ 为对应的 Paley–Wiener 随机积分。则对任意可测路径事件 $A$，
$ P(X + h_u in A) = integral_A exp(Z_u - norm(u)^2 / 2) dif P $
]

独立系数、一阶矩一致有界且具有非平凡反集中性的随机幂级数，其收敛半径几乎处处为 $1$，单位圆几乎处处为它的自然边界。
