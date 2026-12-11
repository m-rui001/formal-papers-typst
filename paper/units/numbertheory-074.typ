== Dirichlet 级数的解析理论：延拓、特殊值与零点

设 $a : bb(N) -> bb(C)$ 为算术函数，记 $L(a, s) = sum_(n >= 1) a(n) n^(-s)$，并以 $sigma_a (a)$、$sigma_c (a)$ 分别表示绝对收敛与寻常收敛的横坐标。对正整数 $q$，指标的乘法扩张定义为 $(D_q a)(n) = a(n/q)$（当 $q divides n$）否则为 $0$；它满足 $D_q a * D_r b = D_(q r) (a * b)$，并且对一切 $s in bb(C)$ 有 $L(D_q a, s) = q^(-s) L(a, s)$。以 $n^(-z)$ 扭转系数相当于把求值点平移到 $s + z$，并把 $sigma_a$ 平移 $-op("Re") z$。由此可通过减去扩张来改造 Euler 因子，例如 $L(1 - 2 D_2 1, s) = (1 - 2^(1 - s)) zeta(s)$。经典乘法函数的情形由 Euler 乘积给出：$L(sigma_k, s) = zeta(s) zeta(s - k)$，$L(phi, s) = zeta(s - 1)/zeta(s)$，$L(psi, s) = zeta(s) zeta(s - 1)/zeta(2s)$；无平方因子示性函数与 Liouville 函数分别给出 $zeta(s)/zeta(2s)$ 与 $zeta(2s)/zeta(s)$，而除数函数的乘积 $sigma_a dot sigma_b$ 的 Dirichlet 级数在 $op("Re") s > 1 + a + b$ 时绝对收敛并可表为四个 zeta 函数之积。最大公因数扭曲的级数同样可分解：$sum_(c >= 1) op("gcd")(c, d)^k / c^(s + k) = zeta(s + k) product_(p divides d) E_(p, d) (s, k)$，其中 $E_(p, d)$ 是显式的局部因子。

#definition[整延拓][若存在整函数在绝对收敛半平面上与 $L(a, s)$ 相等，则称 $a$ 具有整延拓，并记这唯一的整函数为 $E_a$；否则约定 $E_a = 0$。]

整延拓对加法、数乘与 Dirichlet 卷积封闭，且 $E_(D_q a) (s) = q^(-s) E_a (s)$，而系数为 $a(n) op("log") n$ 的级数的整延拓是 $s mapsto -(E_a)'(s)$。反之，若 $L(a, s)$ 在某点的邻域内具有极点，则 $a$ 不可能有整延拓；于是常数列没有整延拓，而交错列的整延拓在 $s != 1$ 处等于 $(1 - 2^(1 - s)) zeta(s)$，在 $s = 1$ 处取值 $op("log") 2$。

#theorem[Stolz 扇形上的 Abel 定理][设 $L(a, s_0)$ 寻常收敛，$K >= 0$，并令 $cal(S)(s_0, K) = lr(\{ s in bb(C) | op("Re") s_0 <= op("Re") s, norm(s - s_0) <= K (op("Re") s - op("Re") s_0) \})$。则 Dirichlet 部分和在 $cal(S)(s_0, K)$ 上一致收敛于有序和 $L_"ord" (a, s)$；因此 $L_"ord"$ 在该扇形上连续，且当 $s -> s_0$ 时 $L_"ord" (a, s) -> L_"ord" (a, s_0)$。]

#proof[对部分和作离散的 Abel 分部求和，并用增量估计 $abs(n^(-z) - (n + 1)^(-z)) <= norm(z)/op("Re") z dot (n^(-op("Re") z) - (n + 1)^(-op("Re") z))$ 控制余项。]

在开半平面 $lr(\{ s | sigma_c (a) < op("Re") s \})$ 上，$L_"ord"$ 全纯，其 $m$ 阶导数为 $(-1)^m L_"ord" (n mapsto a(n) (op("log") n)^m, s)$，从而是 $L(a, s)$ 的解析延拓。横坐标由 Cahen 公式刻画：令 $alpha(a) = op("limsup")_(N -> infinity) op("log") norm(sum_(k = 1)^N a(k)) / op("log") N$，则 $op("max")(0, sigma_c (a)) = op("max")(0, alpha(a))$；若 $L(a, 0)$ 寻常收敛，则 $sigma_c (a)$ 等于尾项 $L_"ord" (a, 0) - sum_(k = 1)^N a(k)$ 的对数增长指数。Mertens 定理表明：若 $L(a, s)$ 绝对可和而 $L(b, s)$ 寻常收敛，则 $L(a * b, s)$ 寻常收敛且 $L_"ord" (a * b, s) = L(a, s) L_"ord" (b, s)$。

Perron 公式把部分和与竖直积分联系起来。对 $c > 0$、$T > 0$，截断的位移 Perron 积分为 $(2 pi)^(-1) integral_(-T)^T L(a, s + c + i t) x^(c + i t)/(c + i t) dif t$。当 $x$ 不是整数时，它与 $sum_(n < x) a(n) n^(-s)$ 之差由逐项截断核误差控制，其总量为 $x^c/(pi T)$ 乘以绝对收敛和；若截点为正整数 $N$，则应加上端点项 $a(N) N^(-s)/2$，相应误差由 $norm(a(N)) N^(-op("Re") s) c/(pi T)$ 控制。把系数界与绝对收敛横坐标的增长界合并，即得带显式常数的有效 Perron 公式。对严格递增的正频率列 $t_n -> infinity$，广义 $t$-Dirichlet 级数 $D_(a, t) (s) = sum_(n >= 0) a_n t_n^(-s)$ 满足相应的截断与极限 Perron 公式，其半权部分和为 $sum_(t_n < x) a_n + (1/2) sum_(t_n = x) a_n$；在系数非负、部分和二次增长的基准情形，$D_(a, t) (2 sigma)$ 收敛当且仅当 $sigma > 1$，并在 $sigma -> 1^+$ 时发散到 $+infinity$，故 $s = 1$ 是极点。

#proposition[幂—对数卷积转移][设 $sum_(n <= x) a(n) = sum_(i in iota) alpha_i x^(lambda_i) + O(x^(lambda_("err")) (op("log")(x + 1))^mu)$，且 $sum_(n <= x) norm(b(n)) = O(x^nu)$，其中 $lambda_("err"), mu, nu >= 0$。则卷积 $a * b$ 的部分和具有同型的主项：当 $nu < op("Re") lambda_i$ 时相应首项系数为 $alpha_i L(b, lambda_i)$，而误差的对数指数依 $nu$ 与 $lambda_("err") $、$op("Re") lambda_i$ 的相对位置分别取 $mu$、$mu + 1$ 或 $1$。]

#proof[对 $a$ 的部分和渐近式作部分求和，再把 $b$ 的 Dirichlet 级数在 $lambda_i$ 处求值；共振情形中的对数因子来自 $sum_(n <= x) 1/n$。取 $a = b = zeta$ 时误差指数 $1$ 不可改进。]

#theorem[分数部分积分表示][对 $op("Re") s > 0$ 且 $s != 1$，有 $zeta(s) = 1 + 1/(s - 1) - s integral_1^infinity lr(\{ t \}) t^(-s - 1) dif t$，且右端的积分在右半平面上全纯；特别地 $zeta(1/2)$ 是实数。]

Hurwitz zeta 函数可整体定义如下：取自适应阶数 $K(s) = ceil(2 - op("Re") s) + 2$，从 $(n + a)^(-s)$ 的二项式展开中减去前 $K(s)$ 项并补以正则化的系数 $c_j (s)$（即 $binom(-s, j) zeta(s + j)$ 越过可去奇点 $s = 1 - j$ 的延拓），所得表达式与截断阶数无关，在 $op("Re") s > 1$ 时化为 $sum_(n >= 0) (n + a)^(-s)$。当 $a in.not -bb(N)$ 时它关于 $s$ 全纯（$s != 1$），在 $s = 1$ 有留数为 $1$ 的单极点，并满足 $zeta(s, a + 1) = zeta(s, a) - a^(-s)$ 与 $zeta(-k, a) = -B_(k + 1) (a)/(k + 1)$；由此得到非正整数处的反射 $zeta(-k, 1 - a) = (-1)^(k + 1) zeta(-k, a)$ 以及双边级数 $sum_(m in bb(Z)) (m + a)^(-s) = zeta(s, a) + e^(pi i s) zeta(s, 1 - a)$（整数 $s >= 2$）。在互素的有理位移处，特征正交性给出反演 $zeta(s, a/N) = (N^s/phi(N)) sum_chi chi^(-1)(a) L(s, chi)$。

模 $4$ 的非主特征 $chi_4$ 是导数为 $4$ 的本原奇特征，其 Gauss 和为 $2 i$、根数为 $1$，且 $L(s, chi_4) = 4^(-s) (zeta(s, 1/4) - zeta(s, 3/4))$；于是 $L(1, chi_4) = pi/4$、$L(0, chi_4) = 1/2$，在非正整数处 $L(-n, chi_4) = E_n/2$。一般地，本原奇特征满足 $L(0, chi) = -B_(1, chi) != 0$，而偶特征在 $s = 0$ 有平凡零点，其导数可写成对数正弦的有限和 $L'(0, chi) = -sum_(1 <= a <= N/2, op("gcd")(a, N) = 1) chi(a) op("log")(2 sin(pi a/N))$；由此推出 $pi$、$op("log") 2$ 与各 $op("log")(2 sin(pi a/p^n))$ 在 $overline(bb(Q))$ 上线性无关。虚二次域的解析类数公式即 $h_K = (w_K/2) L(0, chi_K)$。

#theorem[Dirichlet L-函数的零点][对每个 Dirichlet 特征 $chi$，$L(s, chi)$ 在开临界带 $0 < op("Re") s < 1$ 内的零点都落在直线 $op("Re") s = 1/2$ 上；特别地，当 $op("Re") s > 1/2$ 且 $s != 1$ 时 $L(s, chi) != 0$，而非主特征的 $L$-函数在 $op("Re") s > 0$ 上由其有序 Dirichlet 和给出。]

零点的整体分布由零点密度估计控制：记 $cal(N)(Q, sigma, T)$ 为模不超过 $Q$ 的本原非主特征的 $L$-函数在矩形 $sigma <= op("Re") s < 1$、$abs(op("Im") s) <= T$ 中的零点总数（计重数），则存在 $B_1 in bb(N)$ 与 $C > 0$，使在 $99/100 <= sigma <= 1$、$T >= 1$ 时 $cal(N)(Q, sigma, T)$ 不超过 $C Q^(B_1)$ 与 $T$、$op("log") Q$ 的固定幂次之积；模数变化时的例外特征个数也有统一的上界。相关的大值估计由 Halász–Montgomery 对偶性给出，并用于 $L$-函数四阶矩的界。另一方面，Ingham 的积分显式公式表明，对 $x > 1$ 有 $integral_0^x psi(t) dif t = x^2/2 - op("Re") sum_rho x^(rho + 1)/(rho (rho + 1)) - x op("log")(2 pi) + R(x)$，其中 $R(x)$ 为显式的低阶项而非平凡零点级数绝对收敛；在黎曼假设下 $integral_0^x psi(t) dif t - x^2/2 = O(x^(3/2))$，从而 $psi(x) - x = O(sqrt(x) (op("log") x)^2)$。

#definition[Chowla–Milnor 猜想][对整数 $q > 1$ 与 $n > 2$，称参数 $(q, n)$ 满足 Chowla–Milnor 猜想，若实数族 $op("Re") zeta(q, m/n)$（$1 <= m < n$，$op("gcd")(m, n) = 1$）在 $bb(Q)$ 上线性无关；其等价表述是这些数张成的 $bb(Q)$-子空间 $V_q (n)$ 满足 $dim_(bb(Q)) V_q (n) = phi(n)$。]

当 $q >= 2$ 时，$a mapsto op("Re") zeta(q, a)$ 在 $(0, 1]$ 上严格递减。Gun–Murty–Rath 的等价性断言：对每个 $n >= 1$，参数 $(2n + 1, 4)$ 处的 Chowla–Milnor 猜想成立当且仅当 $op("Re") zeta(2n + 1)/pi^(2n + 1)$ 是无理数；模 $4$ 的情形对所有 $q > 1$ 成立即推出上述无理性。模 $4$ 的生成元张成的空间满足 $1 <= dim_(bb(Q)) V_q (4) <= 2$；在 $q = 2$、$n = 4$ 时猜想等价于 Catalan 常数除以 $pi^2$ 的无理性，而 $zeta(2, 1/2) = 3 zeta(2)$ 给出无条件成立的基例。假设 $q > 1$ 是必要的：$q = 0$ 时 $zeta(0, 1/4) + zeta(0, 3/4) = 0$。
