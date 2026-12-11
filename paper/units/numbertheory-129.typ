== 二次整数环、圆锥 zeta 函数与 zeta 零点

设 $d$ 为整数，记 $bb(Z)[sqrt(d)] = bb(Z) + bb(Z) sqrt(d)$。对 $z = x + y sqrt(d)$，共轭为 $overline(z) = x - y sqrt(d)$，范数为 $N(z) = z overline(z) = x^2 - d y^2$。取 $d = -1$ 得高斯整数环 $bb(Z)[i]$；当 $d < 0$ 且 $d - 1$ 被 $4$ 整除时，由 $omega_d = (1 + sqrt(d)) / 2$ 生成的极大序 $bb(Z)[omega_d]$ 是 $bb(Q)(sqrt(d))$ 的整数环。

#definition[二次环的单位与不可约元][在判别式非正的二次环中，$z$ 是单位当且仅当 $N(z) = 1$；范数为素数的元素必为不可约元。]

高斯整数环中，每个元素都有以 $1 + i$ 为底的有限展开 $z = sum_(k=0)^n delta_(n-k) (1+i)^k$，数字取自 $lr(\{0, 1, -1, i, -i\})$，且任意两个相邻的非零数字之间全为零，后一个恰为前一个的 $-i$ 倍。赋值 $v_(1+i)$ 在非零乘积上可加。取最近整数的除法给出余数 $r = a - q b$，满足 $2 N(r) <= N(b)$ 与 $2 ell_infinity(r) <= ell_1(b)$，当 $1 + i$ 不整除 $b$ 时后一不等式严格成立。

#theorem[范数欧几里得整环][高斯整数环关于范数是欧几里得整环，其 Motzkin 函数满足 $phi(z) <= N(z)$。对 $d < 0$，$bb(Z)[sqrt(d)]$ 是唯一分解整环当且仅当 $d = -1$ 或 $d = -2$；极大序 $bb(Z)[omega_d]$ 在 $d in lr(\{-1, -2, -3, -7, -11\})$ 时是唯一分解整环。]

#proof[把商的两个坐标分别取最近整数，余数落在范数至多为 $N(b) / 2$ 的格点区域；唯一分解性由欧几里得除法得到，而非唯一分解的各情形由小素数的不可约性给出。]

记 $r_2(n)$ 为范数等于 $n$ 的高斯整数个数，$chi_4$ 为模 $4$ 的非主特征。

#theorem[Jacobi 两平方公式][对每个非零自然数 $n$，有 $r_2(n) = 4 sum_(d divides n) chi_4(d)$。]

#proof[在高斯整数环中作唯一分解：$1 + i$ 的分歧与因子 $2$ 的作用相抵，模 $4$ 余 $3$ 的素数贡献为零，模 $4$ 余 $1$ 的素数每升一次幂使表示数增加 $4$。]

高斯除数个数满足 $tau_(bb(Z)[i])(n) <= 4 tau(N(n))^2$，并有 $tau_(bb(Z)[i])(n) = O_(epsilon)(N(n)^epsilon)$。高斯素数计数函数满足 $pi_(bb(Z)[i])(x) tilde.eq 4 x / log x$（$x -> infinity$），在二进壳层上相应为 $2 x / log x$。艾森斯坦整数环是范数欧几里得整环，其中 $3 = - omega^2 (1 + omega)^2$ 分歧，模 $3$ 余 $2$ 的有理素数仍为素元，模 $3$ 余 $1$ 的素数分裂为共轭的一对；于是 $a^2 + a b + b^2 = n$ 有解当且仅当每个模 $3$ 余 $2$ 的素数在 $n$ 中以偶次幂出现，此时解数为 $6 product_(p equiv 1 thin (3)) (v_p(n) + 1)$。

实二次情形由符号 Pell 方程 $x^2 - d y^2 = 1$ 或 $x^2 - d y^2 = -1$（$d >= 2$ 非平方）刻画，它与 $bb(Z)[sqrt(d)]$ 的单位群一一对应。

#proposition[符号 Pell 方程的正解][设 $delta = x_1 + y_1 sqrt(d) > 1$ 是范数为 $1$ 或 $-1$ 的最小正单位，则 $delta >= 1 + sqrt(2)$，且 $(x, y)$ 为正解当且仅当 $x + y sqrt(d) = delta^k$（$k >= 1$）。]

#proof[对正解作基本域下降：乘以 $delta^(-1)$ 仍得解，直至落入一个有限区间；再用 $delta$ 与其共轭之积为 $1$ 或 $-1$ 得到阿基米德估计 $abs(2 x_k - delta^k) = delta^(-k)$。]

广义 Pell 方程 $x^2 - d y^2 = C$ 的正解由范数为 $1$ 的单位生成的轨道给出，基本域下降给出完整参数化，而轨道模任意整数是周期的。基本单位的对数 Weil 高为 $frac(1,2) log delta$；由 $m^2 - d n^2 = 4$ 或 $-4$ 的最小正解给出的调整子 $R_d$ 满足 $R_d > frac(1,2) log d - log 2$。

虚二次序的非唯一分解性由 Euler–Rabinowitsch 多项式 $e_d(k) = k^2 + k + (1 - d) / 4$ 刻画。若 $d < -3$ 且极大序是唯一分解整环，则凡满足 $e_d(k) < ((1 - d) / 4)^2$ 的 $k$ 都使 $e_d(k)$ 为素数；反之，若有素数 $0 < p < (1 - d) / 4$ 整除某个 $e_d(k)$，该序便不是唯一分解整环。由此，$d < -7$ 且 $d - 1$ 被 $8$ 整除时极大序不是唯一分解整环；九个 Heegner 数给出相应的素数生成区间，十八个类数为 $2$ 的判别式亦均非唯一分解整环。

Apéry 数 $A_n = sum_(k=0)^n binom(n, k)^2 binom(n+k, k)^2$ 恒为正，相邻比满足 $A_(n+1) <= 34 A_n$，故 $A_n <= 34^n$；该序列在 $bb(Q)$ 上不是超几何的。其生成函数 $F_A(z) = sum_(n>=0) A_n z^n$ 在 $abs(z) < 1 / 34$ 上实解析，并满足三阶 Picard–Fuchs 方程 $ (1 - 34 z + z^2) theta^3 F_A = (51 z - 3 z^2) theta^2 F_A + (27 z - 3 z^2) theta F_A + (5 z - z^2) F_A $，其中 $theta f(z) = z f'(z)$。由此得到 Chan–Zudilin 级数 $ sum_(n=0)^infinity A_n (8 n + 4 - sqrt(6)) (5 - 2 sqrt(6))^(2n+1) = frac(1, pi sqrt(2)) $。Almkvist–Guillera 的黄金比超几何级数各项为正且绝对收敛，其和猜想等于 $3 / pi^2$，而形式共轭级数发散。

Shintani 圆锥 zeta 函数由 Bernoulli 核 $phi_-(u) = u / (e^u - 1)$ 与 $phi_+(u) = phi_-(u) + u$ 的乘积经 Mellin 变换得到。

#theorem[Shintani 圆锥 zeta 函数][对 $alpha, beta > 0$，二重 Dirichlet 级数 $Z(s; alpha, beta) = sum_(p=1)^infinity sum_(q=0)^infinity ((p + q alpha)(p + q beta))^(-s)$ 在 $s$ 的实部大于 $1$ 时收敛，并可解析延拓到去掉 $1$、$1/2$、$-1/2$ 的半平面 $lr(\{ s | Re s > -3/2 \})$；在 $s = -1$ 处它取由 $alpha, beta$ 的有理系数三次式给出的闭值。]

#proof[对圆锥核在原点附近作任意阶 Bernoulli 展开，用小参数下的一致余项界与大参数下的指数衰减作 Mellin 正则化；$s = -1$ 处的值由前几阶系数直接算出。]

与之相配，模 $4m$ 的二次同余解数 $N_D(m)$ 对互素的自变量可乘，且当 $D$ 为基本判别式时 $sum_(d divides n) chi_D(d) = sum_(g^2 divides n) N_D(n / g^2)$。对正的非平方判别式，Zagier 约化形式构成有限集，其上的有限伸缩和在 $s = -1$ 处给出相应恒等式，并给出同一除数和按约化形式的分解。

最后考虑 zeta 函数的零点。记 $N(T)$ 为虚部在 $(0, T]$ 内的零点个数，按重数计，并令 $L(T) = log T / (2 pi)$。

#theorem[Riemann–von Mangoldt 公式][对 $T >= 10$，有 $N(T) = frac(T, 2 pi) log frac(T, 2 pi e) + frac(7, 8) + S(T) + R(T)$，其中 $S(T)$ 是沿临界线的右连续辐角函数，$abs(R(T)) < frac(5, pi T)$，且 $abs(S(T)) <= 4 log T + 20$。]

#proof[把 $N(T)$ 写成 $theta(T) / pi + 1 + S(T)$，再用 Stirling 公式把光滑主项的余项估计到 $O(T^(-1))$；$S(T)$ 的界由对数导数的水平积分得到。]

零点关于 $s arrow.r 1 - overline(s)$ 的对称性保持重数，并在同一高度上把临界线外的零点两两配对。设 $P(T)$ 为同高度零点的配对计数，则 $N^*(T) + N^*_(beta != 1/2)(T) <= P(T)$ 且 $2 N(T) - P(T) <= N_(s,0)(T)$；若 $P(T) tilde.eq T L(T)$，则几乎所有零点都是简单的且落在临界线上。Montgomery–Vaughan 的加权 Hilbert 不等式给出收敛 Dirichlet 级数在短区间上的均方估计；在黎曼猜想下，它进一步给出 $psi(u) = u + O(u^(1/2) log^2 (2 u))$ 以及二阶 von Mangoldt 和的相应渐近。
