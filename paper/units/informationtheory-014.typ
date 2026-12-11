== 周期相关、CAZAC 序列与互补码

设 $N$ 为正整数。循环群 $bb(Z)/N bb(Z)$ 上复序列 $x, y$ 的周期互相关定义为 $ theta_(x, y)(d) = sum_(k in bb(Z)/N bb(Z)) x(k) overline(y(k + d)) $，其中 $d in bb(Z)/N bb(Z)$，自相关记作 $theta_x = theta_(x, x)$，$x$ 的离散傅里叶变换记作 $cal(F) x$。

#definition[CAZAC 序列][若对每个 $k$ 有 $abs(x(k)) = 1$，且对每个非零时延 $d$ 有 $theta_x(d) = 0$，则称 $x$ 为常幅零自相关序列，简称 CAZAC 序列。]

离散 Wiener–Khinchin 恒等式 $ (cal(F) theta_x)(k) = abs((cal(F) x)(-k))^2 $ 表明，零自相关等价于功率谱平坦。

#theorem[Benedetto 的频谱刻画][$x$ 为 CAZAC 序列，当且仅当 $x$ 具有单位模长且对每个频率 $k$ 有 $abs((cal(F) x)(k))^2 = N$。等价地，$x$ 与其归一化酉变换 $k mapsto N^(-1/2) (cal(F) x)(k)$ 同时具有单位模长；特别地，CAZAC 序列的归一化酉变换仍为 CAZAC 序列。]

#proof[对互相关应用 Wiener–Khinchin 恒等式，得零自相关当且仅当 $abs((cal(F) x)(k))^2 = sum_j abs(x(j))^2$；常幅条件把右端化为 $N$，而归一化酉变换保持内积，故两种刻画等价。]

CAZAC 性质在下列运算下封闭：乘以单位模复数、循环平移、按乘法单位元所作的抽取、线性频率调制以及逐点取共轭。长度为 $4$ 的二相序列 $(1, 1, 1, -1)$ 是 CAZAC 序列，而常值 $1$ 序列不是。

记 $W_N^m = e^(-2 pi i m / N)$。Zadoff–Chu 序列由 $ x_(N, u, q)(k) = e^(- pi i u (k + (N "mod" 2) + 2 q) k / N) $ 给出，其中 $u, q in bb(Z)$，其取值与代表元的选取无关。

#theorem[Chu–Popović 定理与 GCL 定理][若 $op("gcd")(u, N) = 1$，则 $x_(N, u, q)$ 是 CAZAC 序列。又设 $N = s m^2$，$op("gcd")(u, s m^2) = 1$，而 $w$ 是 $m$-周期的常幅序列，则广义 chirp 类序列 $k mapsto w(k) x_(N, u, q)(k)$ 仍是 CAZAC 序列。]

#proof[滞后比恒等式把 $x(k) overline(x(k + d))$ 写成公比为 $W_N^(-u d)$ 的等比形式；当 $op("gcd")(u, N) = 1$ 且 $d != 0$ 时该公比不为 $1$，故相关和为零。再把 $w$ 按周期 $m$ 分组，并利用它在 $s m$ 的非倍数时延处不产生贡献，即得调制后的情形。]

对奇数 $N$ 与 $op("gcd")(u, N) = 1$，取 $"iu"$ 使 $u "iu" equiv 1 mod N$，则变换有显式分解 $ (cal(F) x_(N, u, 0))(k) = overline(x_(N, "iu", 0)(k)) e^(2 pi i ((N + 1)/2)(1 - "iu") k / N) (cal(F) x_(N, u, 0))(0) $，其中零频项是二次 Gauss 和，模长为 $sqrt(N)$；当 $N$ 为奇素数时，其相位由 Legendre 符号给出。

转向非周期情形。

#definition[非周期相关与互补码][对 $bb(C)^N$ 中的两个序列 $a, b$，非周期互相关为 $cal(C)_(a, b)(tau) = sum_i a_i overline(b_(i + tau))$，求和遍历使两个下标都落在 $lr(\{ 0, dots, N - 1 \})$ 内的 $i$，故 $abs(tau) >= N$ 时它恒为零。对 $M times N$ 矩阵 $C_1, C_2$，令 $cal(C)(C_1, C_2)(tau) = sum_(nu = 0)^(M - 1) cal(C)_((C_1)_nu, (C_2)_nu)(tau)$。]

由 $K$ 个 $M times N$ 矩阵组成的码族称为 I 型 $(K, M, Z, N)$ 零相关区互补码集，若零时延处 $cal(C)(C_s, C_t)(0) = M N delta_(s, t)$，且 $1 <= abs(tau) < Z$ 时相关恒为零；若 $K = M$ 且相关仅在 $s = t$、$tau = 0$ 时取 $M N$，则称为 $(K, M, N)$ 完全互补码，此时它等价于 II 型 $(K, K, N, N)$ 零相关区互补码集。

#theorem[包络功率比界][对单位模序列 $a in bb(C)^M$，令 $s_a(t) = sum_(j = 0)^(M - 1) a_j e^(2 pi i j t)$，$P_a(t) = abs(s_a(t))^2$，$E(a) = sum_j abs(a_j)^2$，则 $ op("PMEPR")(a) = E(a)^(-1) op("sup")_(t in bb(R)) P_a(t) <= frac(1, M) sum_(tau = -(M - 1))^(M - 1) abs(cal(C)_a(tau)) $。特别地，$p$ 个序列组成的 Golay 互补集中，每个单位模序列满足 $op("PMEPR")(a) <= p$。]

#proof[将 $P_a(t)$ 展开为系数为 $cal(C)_a(tau)$ 的三角多项式并估计其绝对值；对互补集，非零时延的系数和为零，于是只剩零时延项。]

#theorem[码集大小上界][I 型 $(K, M, Z, N)$ 零相关区互补码集满足 $K <= M floor((N + Z - 1) / Z)$；当 $Z divides N$ 时化为 $K <= M N / Z$。特别地，完全互补码满足 $K <= M$。]

#proof[把零相关区条件写成行向量组的正交关系，再对所得 Gram 矩阵作秩估计即得。]

对称零相关区取位移集 $lr(\{ 1, dots, Z \}) inter lr(\{ t : t < N \})$ 与 $lr(\{ N - Z, dots, N - 1 \})$ 之并；码族在码数达到 $floor(M N / (Z + 1))$ 时称为最优。非退化的 $(M, N)$ 完全互补码正是非退化最优对称 $(M, M, N, N - 1)$ 零相关区互补码集。多重完全互补码、矩阵的水平拼接及其相关按块的分解，都沿用同一套零相关区条件。

下面给出显式构造。设 $p, q >= 2$ 且 $p divides q$。把 $lr(\{ 0, dots, p^n - 1 \})$ 按大端 $p$ 进制数位与 $lr(\{ 0, dots, p - 1 \})^n$ 等同，多元函数 $f$ 给出单位模相位序列 $chi(f)_I = zeta_q^(f(I_0, dots, I_(n - 1)))$。Walsh 相位 $Omega^delta (x) = (q / p) sum_j delta_j x_j$ 对不同的 $delta$ 给出零时延两两正交的序列。上三角二次型 $Q_h (x) = sum_(i < j) h_(i j) x_i x_j$ 的系数图是标号为 $q / p$ 的哈密顿路，当且仅当存在排列 $sigma$ 使其化为沿该路径的相邻乘积之和，并可加上仿射扰动。由 $k$ 条顶点不相交的哈密顿路和 $r$ 个孤立 Walsh 顶点可构造 $p^(k + r)$ 个 $p^k times p^(n + r)$ 矩阵，其全部相关与依赖行的相位偏移无关，零时延相关为 $p^(n + r) p^k delta_(s, t)$；沿路径逐位平移所得的根单位之和逐轨道相消，由此得到 II 型零相关区互补码集与完全互补码，相应子族之间的互相关恒为零。

最后考虑二维情形。$M times N$ 阵列的周期互相关给出二维完美阵列，其自相关仅在零位移处取 $M N$。非周期二维互相关在零位移处是 Frobenius 内积，行数为一且行位移为零时退化为一维矩阵相关。由 $S$ 个阵列组成的 $K$ 个集合构成二维完全互补码集与二维零相关区阵列集，后者满足 $K <= S floor((l_1 + z_1 - 1) / z_1) floor((l_2 + z_2 - 1) / z_2)$ 与 Das–Majhi 界 $K z_1 z_2 <= S (l_1 + z_1 - 1)(l_2 + z_2 - 1)$；当 $z_1 divides l_1$、$z_2 divides l_2$ 时上界化为 $S (l_1 / z_1)(l_2 / z_2)$，取等即为最优。以 $P$ 个 Frobenius 正交的 $m' times n'$ 权矩阵对二维完全互补码作块调制，可得参数为 $(K P, m times n)$ 的二维零相关区阵列集，$P = m' n'$ 时达到最优界。混合进制数位的正交性与块调制阵列的相关分解，为上述构造提供了统一的消去工具。
