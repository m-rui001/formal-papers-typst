== 狄利克雷特征与偏差理论

设 $R$ 为含零的交换幺半群，$N >= 1$。模 $N$ 的 $R$-值狄利克雷特征是乘法幺半群 $bb(Z)/N bb(Z)$ 上的 $R$-值乘法特征，它由群同态 $(bb(Z)/N bb(Z))^times -> R^times$ 唯一确定，并在非可逆元处取零。特征 $chi$ 的导数 $f(chi)$ 是诱导出 $chi$ 的最小正模数；$f(chi) = N$ 时称 $chi$ 为本原的。记 $Q parallel N$ 表示 $Q divides N$ 且 $gcd(Q, N/Q) = 1$。此时中国剩余定理给出乘法同构 $cal(X)(R, N) tilde.eq cal(X)(R, Q) times cal(X)(R, N/Q)$，导数相应地相乘，故 $chi$ 本原当且仅当两个分量都本原；对互素的模 $m, n$ 亦然，并记中国剩余乘积为 $chi_1 chi_2$。

#theorem[本原特征的计数][每个模 $N$ 的特征有唯一的导数 $f(chi) divides N$ 和唯一的本原诱导特征 $chi^*$，于是当 $R$ 为整环时 $sum_(d divides N) psi_(upright("prim"))(R, d) = |cal(X)(R, N)|$。对 $R = bb(C)$ 作默比乌斯反演得 $psi_(upright("prim"))(bb(C), N) = sum_(d divides N) mu(d) phi(N/d)$，它是乘性函数；模 $N$ 上存在本原复特征当且仅当 $N mod 4 != 2$，例如模 $15$ 恰有 $3$ 个。]

拉马努金和 $c_N(a) = sum_(u in (bb(Z)/N bb(Z))^times) e^(2 pi i a u / N)$ 即主特征的平移高斯和。

#proposition[拉马努金和的除数和公式][对任意整数 $a$，记 $m = N / gcd(a, N)$，则 $c_N(a) = sum_(d divides gcd(a, N)) d mu(N / d) = mu(m) frac(phi(N), phi(m)) in bb(Z)$。]

由此得到三角界 $abs(c_N(a)) <= phi(N)$、对互素模的可乘性，以及正交关系 $sum_(d divides N) c_d(a) = N$（若 $N divides a$）或 $0$（否则）。在素数幂模 $p^k$ 下，它按 $p$ 进赋值分为 $phi(p^k)$、$-p^(k-1)$ 与 $0$ 三种取值。

对复特征 $chi$ 与整数 $a$，平移高斯和定义为 $g(chi, e_(N, a)) = sum_(x in bb(Z)/N bb(Z)) chi(x) e^(2 pi i a x / N)$。

#theorem[高斯和的约化][沿 $Q parallel N$，高斯和分解为两个分量高斯和的乘积，并带有交叉的特征值。若 $f(chi) divides.not N / gcd(a, N)$，则 $g(chi, e_(N, a)) = 0$；否则它可约化为导数模上的本原特征的扭曲高斯和。特别地，若 $chi$ 由本原特征 $chi^*$ 诱导，$f = f(chi)$，则 $g(chi) = mu(N / f) chi^*(N / f) g(chi^*)$，故 $g(chi) != 0$ 当且仅当 $N / f$ 无平方因子且与 $f$ 互素，此时 $abs(g(chi)) = sqrt(f)$。]

非主特征指数核 $K(L, N_0, k) = frac(1, phi(L)) sum_(psi != 1) psi(N_0) sum_u overline(psi(u)) e_L(k u)$ 在 $gcd(N_0, L) = 1$ 时等于 $e^(2 pi i k N_0 / L) - c_L(k) / phi(L)$，从而模长不超过 $2$，其余情形为零。复特征是二次的当且仅当 $chi^(-1) = chi$，也当且仅当其值全为实数；本原二次特征恰由基本判别式 $D$ 的克罗内克符号给出，且 $abs(D)$ 等于模数，其整体根数为 $1$。半区间互素和 $S(n) = sum_(1 <= a <= floor(n/2), gcd(a, n) = 1) a$ 在 $4 divides n$ 时满足 $8 S(n) = n phi(n)$，奇数情形带一个素因子乘积的修正项，由此可得 $L(2, chi_D)$ 的伯恩特特征和公式。

#definition[几何偏差][对 $bb(R)^d$ 中的 $N$ 点组 $cal(P)$ 与可测集 $B$，局部偏差为 $Delta(cal(P), B) = A(cal(P), B) - N lambda(B)$，其中 $A(cal(P), B)$ 是落在 $B$ 中的点数，$lambda$ 为勒贝格测度。$L_2$ 星偏差的平方是 $integral_([0,1]^d) Delta(cal(P), B_t)^2 dif t$，其中 $B_t$ 是各坐标从 $0$ 到 $t_i$ 的半开箱；把锚定箱换成一般轴平行箱或周期箱 $I(x, y)$，分别得到极端偏差与周期偏差。$L_infinity$ 偏差则取局部偏差绝对值的上确界。]

沃诺克公式把星偏差的平方表示为点对上的显式核之和，莱夫恒等式表明周期偏差的平方是星偏差平方在全部平移上的平均；$L_infinity$ 星偏差不超过极端偏差，而极端偏差不超过 $2^d$ 倍的星偏差。希克内尔的中心化 $L_2$ 偏差对坐标置换和关于 $1/2$ 的反射不变，并具有闭式核公式。

#theorem[爱尔特希–图兰–科克斯玛不等式][对每个维数 $d$ 存在常数 $C_d$（可取 $(d + 1) 2^d$），使任意 $N$ 点组的星、极端与周期 $L_infinity$ 偏差都被截断指数和 $sum_(h != 0, norm(h)_infinity <= K) abs(sum_(n=1)^N e^(2 pi i h dot x_n)) / product_(i=1)^d max(1, abs(h_i))$ 与一个 $N / K$ 型的项之和所控制。]

#corollary[科克斯玛–赫拉夫卡不等式][若 $f$ 在 $[0,1]^d$ 上的 Hardy–Krause 变差 $V_(upright("HK"))(f)$ 有限，则 $abs(frac(1, N) sum_(n=1)^N f(x_n) - integral_([0,1]^d) f dif x) <= V_(upright("HK"))(f) frac(D_N^*(cal(P)), N)$，且常数不可改进。]

下界方面，罗特用哈尔小波证明任何 $N$ 点组的 $L_2$ 偏差至少为 $c_d sqrt(log N)$；施密特用里斯乘积法得到平面情形 $D_N^*(cal(P)) >= c log N$，陈的结果把这类下界推广到支撑在 $[0,1]^2$ 内的绝对连续概率测度。上界方面，哈尔顿序列满足 $D_N <= C (log N)^d / N$，哈默斯利点集满足 $D_N^* <= C (log N)^(d-1)$；反过来，范阿登内–埃伦费斯特定理断言序列的 $N D_N^*$ 无界。闭箱测度偏差与半开箱的计数偏差在经验测度下相互控制，并且矩形偏差不超过 $2^d$ 倍的星偏差。对任意支撑在 $[0,1]^d$ 内的概率测度，存在 $N$ 点组使其星偏差不超过 $C (log N)^(d - 1/2) / N$，一维时可达 $1 / N$。一维旋转序列 $x_j = j alpha mod 1$ 均匀分布当且仅当 $alpha$ 为无理数，在连分数渐近分母 $q_k$ 处有 $D_(q_k)^* <= 2 / q_k$。

最后考虑 $[-1,1]^d$ 中由 $(2M+1)^d$ 个子立方体中心组成的正方体中心网格，其半空间偏差 $D_(d, M)(theta, t)$ 是落入半空间 $lr(chevron.l theta, x chevron.r) <= t$ 的点数与归一化体积之差。一维时恒有 $abs(D_(1, M)(theta, t)) <= 1/2$；二维时对一切阈值有 $integral_(norm(theta) = 1) abs(D_(2, M)(theta, t)) dif sigma_2(theta) <= 8 (log (2M+1)^2)^2$；但当 $d >= 3$ 时，该网格的球面 $L^1$ 偏差不可能被点数的多对数函数控制，而中心超平面处的积分恰为 $1/2$。
