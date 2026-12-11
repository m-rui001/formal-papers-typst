== 奇异一阶方程、时滞方程与 Sturm–Liouville 渐近

设 $sigma_1 < sigma_2$，$h, q$ 在 $[sigma_1, sigma_2]$ 上连续。对实参数 $c$ 考虑奇异一阶方程
$ z'(phi) = h(phi) - c - frac(q(phi), z(phi)), quad z(phi) < 0, quad phi in (sigma_1, sigma_2). $

#definition[负解][函数 $z$ 称为该方程在 $(sigma_1, sigma_2)$ 上的负解，若 $z$ 在 $[sigma_1, sigma_2]$ 上连续，在 $(sigma_1, sigma_2)$ 内严格为负，并在其内处处可微且满足方程。]

负解在闭区间上非正，并满足能量恒等式 $(z^2 / 2)' = (h - c) z - q$；积分后对任意 $a <= b$ 有
$ frac(z(b)^2 - z(a)^2, 2) = integral_a^b lr(((h(t) - c) z(t) - q(t))) dif t, $
直到两个端点均成立。当 $q >= 0$ 时后向障碍比较成立：若 $y$ 与 $z$ 分别为上、下障碍且右端点满足 $y(b) <= z(b)$，则 $y <= z$ 于 $[a, b]$；其严格形式给出左端点分离。由此得到右端点值相同的负解唯一，以及解关于 $(c, z(sigma_2))$ 的单调性。

#theorem[右零打靶解与临界速度][设 $h, q$ 在 $[sigma_1, sigma_2]$ 上连续且 $q > 0$ 于 $(sigma_1, sigma_2)$。对每个 $c in bb(R)$，存在唯一的负解 $zeta_c$ 满足 $zeta_c(sigma_2) = 0$，它关于 $c$ 单调不减并连续。令 $c^* = sup lr(\{ c in bb(R) | zeta_c(sigma_1) < 0 \})$，则 $zeta_c(sigma_1) < 0$ 当且仅当 $c < c^*$，而两端同时为零的负解存在当且仅当 $c^* <= c$。]

#proof[从右端点 $-epsilon < 0$ 出发作向后延拓，比较原理给出解族的一致有界性与单调性，令 $epsilon -> 0$ 取一致极限即得 $zeta_c$；唯一性与关于参数的单调性由障碍比较得到，临界速度的刻画则由 $c mapsto zeta_c(sigma_1)$ 的单调连续性得到。]

从 $z(sigma_2) = s < 0$ 出发的解 $z_(c, s)$ 严格位于 $zeta_c$ 之下，并在 $s -> 0^-$ 时一致收敛到 $zeta_c$；当 $c -> +infinity$ 时 $zeta_c$ 在闭区间上一致趋于零。临界速度关于 $q, h$ 单调，关于空间平移不变，且在 $h$ 与 $c$ 同时加上常数时作相同的平移。当 $c > c^*$ 时，左端为零的负解的右端点取值恰构成区间 $[beta(c), 0)$。临界速度的界可由平均斜率与 Dini 导数的下界、逐点斜率与积分型斜率的上界得到；例如取 $q(phi) = phi^3 (1 - phi)$、$h(phi) = 3 phi^2 - 3 phi$，有 $c^* = 0$ 且 $-6 <= beta(5) <= -1$。条件 $q > 0$ 不可省略：$q$ 恒为零时相应的端值问题无解。

设 $(a, b)$ 为有界开区间，$H^1(a, b)$ 为其上的 Sobolev 空间，向量情形按坐标取 $ell^2$ 直和。每个类有唯一的连续代表，且连续嵌入到上确界范数下的连续函数空间。

#definition[有界弱导数切片][对 $alpha in bb(R)$，$V_alpha(a, b)$ 定义为 $H^1(a, b)$ 中弱导数几乎处处满足 $abs(u') <= alpha$ 的元素全体；向量情形按坐标定义。]

切片 $V_alpha$ 是闭凸集，其元素恰为连续代表是 $alpha$-Lipschitz 的类。相邻区间上在公共端点取值一致的类可以粘合，粘合满足勾股型范数恒等式；历史窗口的平移 $u mapsto u_t$ 强连续，当 $u$ 具有 $H^2$ 正则性时关于 $t$ 为 Lipschitz。

#theorem[时滞方程的局部适定性][设 $-h < 0 < T$，向量场 $G$ 在 $[0, T] times H^1(-h, 0; bb(R)^iota)$ 上联合连续，并在每个切片 $V_alpha$ 上一致 Lipschitz，初值 $Phi in V_(alpha_0)$。则存在 $T_1 in (0, T]$ 与 $alpha > 0$，使方程 $x'(t) = G(t, x_t)$、$x_0 = Phi$ 在 $[-h, T_1]$ 上有唯一的弱 $H^1$ 解，且该解属于 $V_alpha(-h, T_1)$。若向量场在开 $C^0$ 区域上局部满足同样条件，则局部解存在唯一，并可在先验导数界与闭不变集界之下延拓为全局经典解。]

#proof[用 $C^0$ 径向收缩把 $C^0$ 邻域上的向量场延拓为整体几乎一致 Lipschitz 的场，再在有界导数切片上作 Grönwall 估计与压缩映射论证；相邻时段的解按公共端点粘合即得延拓。]

弱解的连续代表实际上属于 $C^1$。条件不可减弱：$x' = 2 sqrt(abs(x))$、$x_0 = 0$ 时零解与二次延拓同时成立，唯一性失效；而状态依赖时滞泛函 $phi mapsto phi(-op("min")(1, abs(phi(0))))$ 满足上述几乎一致 Lipschitz 条件，却不存在与之相合的全局 Lipschitz 延拓。

一维复 Schrödinger 算子为 $cal(H)_V u = -u'' + V u$。设 $beta$ 为超势，$cal(D)_beta^+ u = u' + beta u$，$V_beta^(-)= beta^2 - beta'$，$V_beta^(+) = beta^2 + beta'$。

#theorem[Darboux 交织与 Chandrasekhar 变换][若 $beta$ 可微而 $u$ 是 $V_beta^-$ 的 $mu$-本征解，则 $cal(D)_beta^+ u$ 是 $V_beta^+$ 的同 $mu$-本征解；两个本征解的 Wronskian 在该算子下按由 $beta$ 决定的显式因子缩放。取 Chandrasekhar 的有理超势 $beta_"C" (M, n; r) = frac(3 M (r - 2 M), r^2 (n r + 3 M)) + frac(n (n + 1), 3 M)$，则 $beta_"C"^2 - frac(r - 2 M, r) beta_"C"' = V_"RW" + kappa_"C"^2$，且在龟坐标下相应的 Darboux 变换把 Regge–Wheeler 方程变为 Zerilli 方程。]

#proof[逐点展开 $cal(D)_beta^- cal(D)_beta^+$ 即得分解，代入本征方程便给出交织；对超势求导并整理有理分式可得势的恒等式。]

自旋 $2$ 的 Starobinsky–Teukolsky 常数模平方可写成平方和；在 Schwarzschild 极限 $a = 0$、$Q = 2 n$ 下它等于 $abs(4 n (n + 1) + 12 upright("i") M omega)^2$，并在因子 $(12 M)^2$ 之下与 Chandrasekhar 的复合常数吻合。设 $Delta_(M, a) (r) = r^2 - 2 M r + a^2$，则龟坐标在 $r > r_+$ 上以 $(r^2 + a^2) / Delta_(M, a)$ 为导数，并把该区域严格递增地双射到 $bb(R)$。令 $Y = Delta_(M, a)^((s+1)/2) R$，Teukolsky 径向方程化为正规形 $Y'' = Q Y$，再与龟坐标复合即得 Schrödinger 型方程。由 Wronskian 守恒与实势下的波通量守恒可得 Zel'dovich–Starobinsky 能量平衡，从而在 $omega > 0$ 且透射振幅非零时，放大 $norm(A_"in")^2 < norm(A_"out")^2$ 恰在 $omega < m Omega_H$ 时发生。

设 $q$ 在 $[0, 1]$ 上连续，考察 $-y'' + q y = lambda y$。把 $q$ 延拓为全直线上的连续函数，取相应一阶系统的基本矩阵 $Y(x, lambda)$，$Y(0, lambda) = 1$。

#theorem[基本解的表示与高频渐近][令 $C = Y_(0 0)$，$S = Y_(0 1)$，则 $op("det") Y = 1$，$C S' - C' S = 1$，且 $lambda mapsto C(x, lambda)$ 为整函数；对 $k != 0$ 有
$ C(x, k^2) = cos(k x) + integral_0^x frac(sin(k (x - t)), k) q(t) C(t, k^2) dif t. $
若 $q in C^1([0, 1])$，则在 $norm(k) >= 1$ 时有 $C(x, k^2) = cos(k x) + O(op("exp")(abs(op("Im") k) x) / norm(k))$，并可展开到 $norm(k)^(-2)$ 阶，余项含 $q'$ 的积分项。]

#proof[由无迹生成矩阵得行列式恒等式，把 Duhamel 公式写成 Volterra 方程后再迭代代入并分部积分，各阶余项的界由 Grönwall 型估计给出。]

复正弦在带域与方形边界上有显式下界，例如 $norm(sin z)^2 = sin^2(op("Re") z) + sinh^2(op("Im") z)$；结合矩形上的 Rouché 定理可数出正弦与 $k cos k$ 在中心方形内的零点。复合 $w mapsto Delta(w^2)$ 使零点重数加倍，Schwarz 反射保证实零点单重，按模长排序的零点序列则给出谱的枚举。特征根反演给出 $k_n = n pi + kappa_n / (n pi) + O(n^(-2))$ 及其倒数展开，并由此推出 $(0, 1)$ 上节点零点的个数与位置的渐近；例如 $cos(n pi y)$ 的零点恰为 $(j + 1 / 2) / n$。
