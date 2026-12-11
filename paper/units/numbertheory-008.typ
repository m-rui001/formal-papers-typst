== 解析数论中的若干基本估计

设 $iota$ 为有限指标集，$f : iota -> bb(R)$，$delta : iota -> bb(R)$ 为正函数。若对任意 $m != n$ 都有 $max(delta(m), delta(n)) <= abs(f(m) - f(n))$，则称 $f$ 被 $delta$ 最小间隔化。记核 $K_f(m, n) = (f(m) - f(n))^(-1)$（$m != n$），并约定对角项为零。

#theorem[加权 Montgomery–Vaughan 不等式][存在绝对常数 $C$，使对被 $delta$ 最小间隔化的 $f$ 及任意复值序列 $(z_n)_(n in iota)$ 有
$ norm(sum_(m in iota) sum_(n in iota) z_m overline(z_n) K_f(m, n)) <= C sum_(n in iota) frac(abs(z_n)^2, delta(n)) $。
双线性形式与实值形式有相应的变体；取 $delta(n)$ 为逐点最小间距便得到单射序列的通常形式，并可推出有限指数和在短区间上的 $L^2$ 均值估计。]

记 $e(t) = exp(2 pi i t)$。对 $k >= 1$ 定义 Weyl 和 $f_k(alpha; P) = sum_(m = 1)^P e(alpha m^k)$、完全模和 $S_k(q, a) = sum_(r = 1)^q e(a r^k / q)$ 与振荡积分 $v_k(beta; P) = integral_0^P e(beta gamma^k) dif gamma$。对整数相位作 $j$ 重前向差分，可将指数和的 $2^j$ 次幂化为 $2^j$ 个平移指数和之积的实部，这是下面估计的来源。

#lemma[Weyl 不等式][设 $k >= 2$，既约分数 $a/q$ 满足 $abs(alpha - a/q) <= q^(-2)$。则对任意 $epsilon > 0$ 存在只依赖于 $k$ 与 $epsilon$ 的常数 $C$，使
$ abs(f_k(alpha; P)) <= C P^(1 + epsilon) (q^(-1) + P^(-1) + q P^(-k))^(2^(1 - k)) $，
完全模和 $S_k(q, a)$ 满足同一形式的幂次节省。]

在主弧 $alpha = a/q + beta$ 上，Euler–Maclaurin 局部逼近给出 $f_k(a/q + beta; P) = q^(-1) S_k(q, a) v_k(beta; P) + O(q (1 + abs(beta) P^k))$，而 van der Corput 估计给出 $abs(v_k(beta; P)) <= min(P, 2 abs(beta)^(-1/k))$。

对 $s, k$ 与 $X >= 1$，以 $J_(s,k)(X)$ 记满足 $sum_(i = 1)^s x_i^j = sum_(i = 1)^s y_i^j$（$1 <= j <= k$）且全部坐标属于 $lr(\{1, ..., floor(X)\})$ 的整数解 $(x, y)$ 的个数。把所有坐标同时平移给出齐次解集之间的双射，非齐次计数不超过齐次计数，而对角解给出 $floor(X)^s <= J_(s,k)(X)$。

#theorem[Vinogradov 均值定理][设 $k >= 1$ 且 $s >= k(k+1)/2$。则对任意 $epsilon > 0$ 存在 $C > 0$，使对一切 $X >= 1$ 有
$ J_(s,k)(X) <= C X^(2s - k(k+1)/2 + epsilon) $。
带目标平移的计数与中心区间上的计数满足同样的界；而当 $s < k(k+1)/2$ 且 $epsilon < k(k+1)/2 - s$ 时，这样的统一界不成立。]

以 $R_(s,k)(N; P)$ 记 $N$ 在 $lr(\{1, ..., P\})^s$ 中表为 $s$ 个 $k$ 次幂之和的表示数；当 $N < P^k$ 时截断不改变表示数。用 Farey 分割把 $R_(s,k)(N; P)$ 表为 $integral_0^1 f_k(alpha; P)^s e(-N alpha) dif alpha$ 的主弧与次弧两部分，结合 Weyl 不等式与上述均值估计，可得 $k >= 2$ 且 $s >= 2k 2^k$ 时 $R_(s,k)(N; P)$ 关于 $N$ 的一致上界。

#corollary[Hilbert–Waring 定理][对每个 $k >= 1$ 存在最小的 $g(k) >= 1$，使每个自然数都是 $g(k)$ 个自然数的 $k$ 次幂之和。]

这是把上述一致上界与 Shnirel'man 的加法基定理相结合的结果。具体地，$g(1) = 1$，$g(2) = 4$；而 $k = 0$ 时零次幂恒为 $1$，有限项之和只能是项数本身，故结论不成立。

对绝对收敛的 Dirichlet 级数 $L(a, s) = sum_(n >= 1) a_n n^(-s)$，一次积分的 Cesàro–Perron 公式给出
$ sum_(n <= x) a_n (x - n) = frac(1, 2 pi) integral_(-infinity)^infinity L(a, c + i t) frac(x^(c + i t + 1), (c + i t)(c + i t + 1)) dif t $（$c > 0$），
在高度 $T$ 处截断的误差为 $O(x^(c+1) T^(-1) sum_(n >= 1) abs(a_n))$；当 $abs(a_n) <= M$ 时，步长为 $h$ 的差商在误差 $O(h + 1)$ 内还原未加权的部分和。

取 $c > 0$ 使 $zeta$ 在区域 $1 - c / (log(abs(op("Im") s) + 3) + 2) < op("Re") s$ 内无零点。该区域同胚于开右半平面，故 $log((s - 1) zeta(s))$ 在其上有全纯分支，由此定义复幂 $zeta(s)^w$，并有对 $abs(w) <= 1$ 一致的 Borel–Carathéodory 型增长估计。Hankel 围道恒等式 $frac(1, 2 pi i) integral_(cal(H)) e^u u^(-z) dif u = frac(1, Gamma(z))$ 给出这些幂的局部展开。称 $L(a, s)$ 具有性质 $P(w; c_0, delta, M)$，若在 $op("Re") s > 1$ 上有 $L(a, s) = zeta(s)^w G(s)$，且 $G$ 在区域 $1 - c_0 / (1 + max(0, log(abs(op("Im") s)))) <= op("Re") s$ 上全纯并满足相应的增长界。

#theorem[Selberg–Delange 定理][设 $abs(w) <= 1$，$L(a, s)$ 具有性质 $P(w; c_0, delta, M)$，且 $abs(a_n) <= M_a$。则对任意 $J$ 存在常数 $C > 0$，使对 $x >= 3$ 一致地有
$ sum_(n <= x) a_n = x (log x)^(w - 1) lr(( sum_(j = 0)^J frac(mu_j, (log x)^j) + O((log x)^(-J - 1)) )) $，
其中 $mu_j = kappa_j / Gamma(w - j)$，而 $kappa_j$ 是全纯函数 $G(s) ((s - 1) zeta(s))^w / s$ 在 $s = 1$ 处的第 $j$ 个 Taylor 系数。]

证明先把 Cesàro–Perron 积分的积分线移入无零点区域，用 Hankel 围道计算 $zeta(s)^w$ 的贡献并在 $s = 1$ 处展开 $G$，余项由 Taylor 估计控制，最后以差商还原未平滑的部分和。同一论证先给出 Cesàro 型渐近展开，其系数与上式系数由递推 $mu_(j + 1) = 2 mu^I_(j + 1) + (w - j - 1) mu^I_j$ 相联系。取 $G = 1$ 时，$w = 1$ 给出 $mu_0 = 1$，而 $w = 0$ 时 $mu_0 = 1 / Gamma(0) = 0$。

设 $chi$ 为模 $q$ 的本原非主特征。de la Vallée Poussin 型无零点区域、实特征的二次域实现以及 Siegel 关于实零点的下界相结合，给出经典的 $L(s, chi)$ 无零点区域：存在绝对常数 $c_0 > 0$，使零点都落在一条由 $q$ 与 $abs(op("Im") s)$ 的对数控制的边界之外；对 $q <= (log x)^A$ 由此得到多对数型的无零点带。

#theorem[Siegel–Walfisz 定理][对任意 $A > 0$ 存在常数 $c, C > 0$，使对 $x >= 2$、$1 <= q <= (log x)^A$ 及与 $q$ 互素的剩余类 $a$，有
$ abs(psi(x; q, a) - frac(x, phi(q))) <= C x exp(-c sqrt(log x)) $。]

同一估计对素数的对数加权和以及带非主特征扭曲的 Chebyshev 和成立。若 $a$ 与 $q$ 不互素，则相应的级数中至多出现整除 $q$ 的素数，渐近式失效，故互素条件不可省略。偶本原特征在 $s = 0$ 处有平凡零点，说明这类无零点结论不能延伸到虚轴上。
