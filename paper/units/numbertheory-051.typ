== 丰度指数、零点密度与素数的显式分布

设 $n$ 为正整数，$sigma_1(n) = sum_(d divides n) d$ 为除数和函数，并称
$I(n) = sigma_1(n) / n = sum_(d divides n) 1 / d$ 为 $n$ 的丰度指数。由
$(p - 1) sigma_1(p^a) = p^(a+1) - 1$ 得
$I(p^a) = frac(p, p - 1) (1 - p^(-(a+1)))$，于是 $I$ 在互素的整数上相乘，并且乘以大于 $1$ 的整数使它严格增大。记
$H(n) = product_(p divides n) frac(p, p - 1)$，则 $lim_(k -> infinity) I(n^k) = H(n)$；差
$S(n) = H(n) - 2$ 度量素因子在丰度指数中留下的余量。

#definition[本原非亏数][正整数 $n$ 称为本原非亏数，如果 $I(n) >= 2$，且 $n$ 的每个真因子 $d$ 都满足 $I(d) < 2$。]

每个非亏的正整数都被某个本原非亏数整除，最小的奇本原非亏数是 $945 = 3^3 dot 5 dot 7$。下面的引理把 Puchta 关于素因子大小的估计推广到带余量 $alpha$ 的情形。

#lemma[广义 Puchta 引理][设 $n$ 为本原非亏数，$alpha > 0$ 且 $alpha <= S(n)$，则存在素因子 $p divides n$，使 $p^(v_p(n) + 1)$ 严格小于一个只依赖于 $omega(n)$、$alpha$ 与 $n$ 的最大素因子的显式量。]

#proof[把 $I(n)$ 按素数幂分解并与 $H(n)$ 相减；若每个素因子上的截断误差都过小，则 $I(n)$ 将小于 $2 + alpha$，与 $n$ 非亏矛盾。]

$I(n) = 2$ 时称 $n$ 为完全数。Nielsen 的定理断言每个奇完全数至少有 $10$ 个不同素因子。由此，它的根基满足 $100280245065 <= "rad"(n) <= n$；若写成欧拉形式 $n = q^e m^2$，则平方部分 $m$ 至少有 $9$ 个不同素因子，且 $3234846615 <= m$。定理的两个假设都不可去：$28$ 是素因子少于 $10$ 个的完全数，而 $945$ 满足 $I(945) >= 2$ 却只有三个素因子。

解析部分以 Dirichlet 多项式与 zeta 函数的显式估计为基础。记 $d_r$ 为 $r$ 重除数函数，即 $d_0(n) = 1_(n = 1)$，$d_(r+1)(n) = sum_(d divides n) d_r(d)$；它满足 $d_r(a b) <= d_r(a) d_r(b)$ 与 $d_r(n) d_s(n) <= d_(r s)(n)$，而 Dirichlet 卷积的 $k$ 次幂给出相应的 Dirichlet 级数，其连续与离散均方估计都带显式常数。在 $s$ 的实部为正且 $s != 1$ 时，
$zeta(s) = frac(s, s - 1) - s integral_1^infinity lr(\{ t \}) t^(-(s+1)) dif t$，并有带显式余项的三阶 Euler–Maclaurin 公式。完全化的 $xi(s) = s(s - 1) Lambda_0(s) + 1$ 是阶不超过 $1$ 的整函数，具有亏格一的 Hadamard 分解
$xi(s) = op("exp")(a + b s) product_i (1 - s / rho_i) op("exp")(s / rho_i)$，而 $xi' / xi$ 在非平凡零点之外有对称的部分分式展开。

记 $N(T)$ 为虚部介于 $0$ 与 $T$ 之间的非平凡零点个数，$N(sigma, T)$ 为实部不小于 $sigma$、虚部绝对值不超过 $T$ 的零点个数，均计重数。Riemann–von Mangoldt 公式
$N(T) = frac(T, 2 pi) op("log") frac(T, 2 pi e) + frac(7, 8) + S(T) + O(1 / T)$
对 $T >= 10$ 有显式的 Backlund 型余项界。零点的贡献经由 Hann 窗光滑化：取
$phi_L(u) = (1 - cos(2 pi u / L)) / L$（$0 <= u <= L$），其 Laplace 变换
$Phi_L(s) = integral_0^L op("exp")(-s u) phi_L(u) dif u$ 是整函数并在竖直方向快速衰减。把
$x^s (- zeta' / zeta(s)) Phi_L(s) / s$ 沿矩形移到实部为 $-1/2$ 的直线上，并估计 $s = 1$、$s = 0$ 与各非平凡零点处的留数，即得光滑化的显式公式。

#theorem[零点密度估计][存在绝对常数 $C, B > 0$，使对 $T >= 3$ 与 $1/2 <= sigma <= 1$ 有
$N(sigma, T) <= C T^(frac(12, 5)(1 - sigma)) (op("log") T)^B$；又存在绝对常数 $C' > 0$，使
$N(sigma, T) <= C' T^(frac(3(1 - sigma), 2 - sigma)) (op("log") T)^7$。]

#proof[把零点按二进 Dirichlet 多项式的大值分组：一类由带权均方估计与 Halász–Montgomery 对偶控制，另一类由四次矩估计与零点分离得到。]

#theorem[素数定理与显式界][存在常数 $c, C > 0$，使对一切 $x >= 2$ 有
$abs(psi(x) - x) <= C x op("exp")(-c sqrt(op("log") x))$，且
$abs(sum_(p <= x) (1 - p / x) op("log") p - x / 2)$ 满足同一形式的界；无条件地，对 $x >= 750000$ 有
$theta.alt(x) >= x (1 - frac(1, 2 op("log") x))$，而光滑显式公式给出 $psi(x) / x$ 的显式上界。]

#proof[显式公式中的零点部分由零点密度估计与零点求和的 Abel 分部控制，$s = 1$ 处的留数给出主项。]

#corollary[短区间素数渐近][对每个 $theta in (7/12, 1]$ 与 $epsilon > 0$，存在 $X_0 >= 2$，使当 $x >= X_0$ 且 $x^theta <= y <= x$ 时，
$abs(theta.alt(x + y) - theta.alt(x) - y) <= epsilon y$。特别地，每个充分大的区间 $(x, x + x^theta]$ 中都有素数。]

#remark[定点验证][有限范围的结论由纯整数的定点计算核验：在尺度 $10^9$ 下，对数、指数、正弦与余弦以及 Riemann–Siegel 相位都有带误差界的求值器；借助三阶与十阶 Euler–Maclaurin 公式和四阶有理近似函数方程，可以判定 Hardy $Z$ 函数在 $13.5 <= t <= 2003$ 内的符号，并验证 Backlund 上边线上 zeta 的实部下界。]
