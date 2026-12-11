== Schlesinger–Zudilin 多重 $q$-zeta 值、Selberg 类与 Romanoff 型素数平方和集

设 $cal(U) = lr(\{ u_j | j in bb(N) \})$ 为可数字母表，$cal(U)^*$ 为其上的词自由幺半群，$bb(Q) lr(chevron.l cal(U) chevron.r)$ 为以词的拼接为乘法的非交换多项式代数。词 $w$ 的长度记为 $abs(w)$，深度为其中下标非零的字母个数。Schlesinger–Zudilin 混洗乘积由首字母递归

$ (u_(j_1) f) * (u_(j_2) g) = u_(j_1) (f * u_(j_2) g) + u_(j_2) (u_(j_1) f * g) + u_(j_1 + j_2) (f * g) $

确定，并双线性地延拓到整个代数上，使之成为交换代数。不以 $u_0$ 开头的词称为容许词；每个容许词唯一地写成块形式 $u_(k_1) u_0^(z_1) ... u_(k_r) u_0^(z_r)$，其中 $k_i > 0$ 而 $z_i >= 0$。在块列上把次序颠倒，并把每块 $(k, z)$ 换成 $(z + 1, k - 1)$，即得容许词代数上的一个对合 $tau$。

#definition[Schlesinger–Zudilin 形式 $q$-级数][ 对块词 $W = u_(k_1) u_0^(z_1) ... u_(k_r) u_0^(z_r)$，令
$ zeta_q^"SZ"(W) = sum_(m_0 > m_1 > ... > m_(r-1) > 0) product_(j=0)^(r-1) binom(m_j - m_(j+1) - 1, z_j) lr(( frac(q^(m_j), 1 - q^(m_j)) ))^(k_j) , $
其中约定 $m_r = 0$；它是形式幂级数环中的元素，并可等价地写成按严格递降链的平坦求和。 ]

#theorem[Hoffman–Ihara 同态与 Zhao 对偶][ 映射 $W mapsto zeta_q^"SZ"(W)$ 线性延拓为从容许词代数到形式幂级数环的交换 $bb(Q)$-代数同态；并且对每个元素 $x$ 有 $zeta_q^"SZ"(tau(x)) = zeta_q^"SZ"(x)$。 ]

#proof[ 混洗乘积的递归与级数的顶指标递归 $Z_M (u_a v) = sum_(ell=1)^M lr(( q^ell / (1 - q^ell) ))^a Z_(ell-1)(v)$ 逐项一致，故截断和是同态，令界趋于无穷即得前半部分。对偶不变性来自 $q^N$ 的系数的有限分块公式在块变换下不变。 ]

由混洗关系与对偶关系生成的理想 $I_(ast, tau)$ 落在上述同态的核中，$u_2 - u_1 u_0$ 便是一个非零的核元素。Bachmann 猜想该理想恰为同态的核，并猜想纯正下标词的值张成同态的像。

#definition[Selberg 类][ 设 $F(s) = sum_(n >= 1) a(n) n^(-s)$ 在 $op("Re")(s) > 1$ 上绝对收敛。称 $F$ 属于 Selberg 类 $cal(S)$，若存在非负整数 $m_F$、正数 $Q_F$、参数 $lambda_j > 0$ 与 $op("Re")(mu_j) >= 0$，以及模为 $1$ 的 $omega$，使
$ Phi_F(s) = s^(m_F) (s - 1)^(m_F) Q_F^s product_(j=1)^r Gamma(lambda_j s + mu_j) F(s) $
在去掉奇点后延拓为整函数并满足函数方程 $Phi_F(s) = omega overline(Phi_F(1 - overline(s)))$，同时 $F$ 具有欧拉乘积且系数满足通常的增长条件。 ]

记 $d_F = 2 sum_(j=1)^r lambda_j$ 为次数，$q_F = (2 pi)^(d_F) Q_F^2 product_(j=1)^r lambda_j^(2 lambda_j)$ 为结构导子。常值函数 $1$ 与 Riemann zeta 函数都属于 $cal(S)$；对后者，相应的广义 Riemann 猜想就是 $xi_F$ 的零点实部全为 $1/2$。

#theorem[Gamma 因子的唯一性][ 若 $F$ 在 $bb(C) without lr(\{1\})$ 上全纯、在 $op("Re")(s) > 1$ 上某点非零，并关于两个容许 Gamma 因子都满足临界带上的函数方程，则这两个因子相差一个非零常数因子。特别地，扩张 Selberg 类中每个元素的容许 Gamma 因子唯一。 ]

#proof[ 两个因子之比在右半平面上为常数，再由解析延拓推及全平面。非零假设不可去：零函数对任意 Gamma 因子都满足函数方程。 ]

Kaczorowski–Perelli 的分类给出同一结论的不变量形式：不变量根数 $omega^* = omega product_(j=1)^r lambda_j^(-2 i op("Im")(mu_j))$、结构导子与 Bernoulli 不变量 $H_n = 2 sum_(j=1)^r B_n(mu_j) / lambda_j^(n-1)$ 相同，则两个容许 Gamma 因子相差常数倍。

在 $op("Re")(s) > 1$ 上有 $F'(s) / F(s) = - sum_(n >= 1) Lambda_F(n) n^(-s)$，其中 $Lambda_F(n) = b_F(n) log n$，且在素数处 $b_F(p) = a(p)$。对完成函数 $xi_F$ 相应地有

$ frac(xi_F'(s), xi_F(s)) = frac(m_F, s) + frac(m_F, s - 1) + log Q_F + sum_(j=1)^r lambda_j psi(lambda_j s + mu_j) - L(Lambda_F, s), $

并满足反射关系 $frac(xi_F', xi_F)(1 - overline(s)) = - overline(frac(xi_F', xi_F)(s))$。竖直方向上的估计用到整数阶 Hurwitz zeta 级数与多伽马函数的桥梁 $psi^((m))(z) = (-1)^(m+1) m! zeta(m + 1, z)$，以及临界线上的 Möbius 比 $w_a(gamma) = frac(1/2 + i gamma - a, 1/2 + i gamma + a - 1)$ 与 Chebyshev 多项式的恒等式 $op("Re")(1 - w_a(gamma)^n) = 1 - T_n(op("Re")(w_a(gamma)))$。

#theorem[零点计数与显式公式][ 对每个 $F in cal(S)$ 存在常数 $C > 0$，使 $xi_F$ 在带状区域 $[0, 1] times [T, T + 1]$ 内的零点个数（计重数）不超过 $C log(abs(T) + 2)$，虚部绝对值不超过 $T$ 的零点个数不超过 $C T log T$（$T >= 2$）。Weil–Rudnick–Sarnak 显式公式则把按重数加权的零点和表示为 $s = 0, 1$ 处的极点留数与 Gamma 因子项、素数幂项的双边 Fourier 变换之和。 ]

#proof[ 由 Gamma 因子在竖直线上的上下界、$xi_F$ 的 Phragmén–Lindelöf 型估计与辐角原理得到计数界；显式公式对双边 Fourier 变换的谱项、拱点项与素数幂项逐项积分，其中各项的收敛性由水平方向上避开零点的对数导数估计保证。 ]

最后考虑素数平方的和集。给定正整数序列 $a_k$，令 $cal(S)(a)$ 为所有 $p^2 + q^2 + a_k + a_l$ 组成的集合，其中 $p, q$ 取遍素数而 $k, l >= 1$。

#theorem[Dai–Pan 定理][ 若 $a_k$ 严格递增、$a_k divides a_(k+1)$、$op("limsup")_(k -> infinity) (log a_k) / k < infinity$ 且 $sup_(k >= 1) sum_(d divides a_k) 1/d < infinity$，则 $cal(S)(a)$ 具有正的下渐近密度。 ]

#proof[ 输入是严格递增整除序列的计数界 $A(X) <= 1 + log X / log 2$、除数倒数和的欧拉乘积分解与界 $log sum_(d divides n) 1/d <= 2 sum_(q divides n) 1/q$、素数平方的 Chebyshev 型上界，以及固定模下算术级数中的素数定理。 ]

上述条件是精确的：去掉整除条件时，$a_k = k$ 的和集包含所有不小于 $10$ 的整数；常值序列 $a_k = 1$ 与超指数序列 $a_k = 2^(k^2)$ 分别说明严格单调性与指数增长假设不可省略。取 $a_k = 2^(k-1)$ 即得 Liu–Liu–Zhan 关于 $p^2 + q^2 + 2^k + 2^l$ 的定理。
