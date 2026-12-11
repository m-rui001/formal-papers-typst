== 算术半群、理想计数与四元圆法

设 $G$ 为交换幺半群，带有实值范数 $|dot|$ 与一个素元子集 $P$。若 $|1| = 1$ 且对每个 $p in P$ 有 $|p| > 1$，则每个非单位元都能唯一地写成素元的幂之积，这等价于把元素映到其素因子幂的分解映射为双射。记 $N_G(x)$ 与 $pi_G(x)$ 分别为范数不超过 $x$ 的元素个数与素元个数，$d_t$ 为范数恰为 $t$ 的素元个数。

#definition[算术半群与公理 A][
称这样的三元组为算术半群。若存在常数 $A_0 > 0$、$delta > 0$ 与 $0 <= eta < delta$，使
$ N_G(x) = A_0 x^delta + O(x^eta) quad (x -> infinity), $
则称 $G$ 满足指数为 $delta$ 的公理 A。
]

整数另有以 $b >= 1$ 为基的中心进制：每个整数 $x$ 有唯一的中心余数 $r in (-b/2, b/2]$ 及商 $(x - r)/b$。当 $b >= 3$ 时，由此递归展开中非零数字的个数记作 $d_b(x)$；若 $x = sum_j d_j b^j$ 是以中心数字写成的有限展开，则 $d_b(x)$ 恰为非零 $d_j$ 的个数，例如 $d_3(1) = 1$。

在算术半群上定义 von Mangoldt 函数：若 $g = p^k$（$p in P$，$k >= 1$）则 $Lambda_G(g) = log |p|$，否则为 $0$。置 $psi_G(x) = sum_(abs(g) <= x) Lambda_G(g)$，$theta_G(x) = sum_(abs(p) <= x) log |p|$。对每个 $g$，对它的全部因子求和 $Lambda_G$ 得到 $log |g|$。

#lemma[Abel 分部求和与 Chebyshev 恒等式][
设 $S$ 为有限集，$n: S -> bb(R)$ 为范数，$w: S -> bb(R)$ 为权，$g$ 在 $[a, b]$ 上可微且导数可积，则加权和可写成 $A(b) g(b) - integral_a^b A(t) g'(t) dif t$，其中 $A(t)$ 是范数不超过 $t$ 的部分和。此外
$ sum_(abs(g) <= x) log |g| = sum_(abs(a) <= x) Lambda_G(a) N_G(x / |a|). $
]

公理 A 保证级数 $zeta_G(s) = sum_(g in G) |g|^(-s)$ 在 $op("Re") s > delta$ 上绝对收敛，并且 $zeta_G(s) - (A_0 delta)/(s - delta)$ 可全纯延拓到 $op("Re") s > eta$；在收敛半平面内它等于指数形式的 Euler 乘积，故处处不为零。

#theorem[算术半群的素数定理][
若算术半群 $G$ 满足指数为 $delta$ 的公理 A，则
$ psi_G(x) tilde.eq theta_G(x) tilde.eq x^delta / delta, quad pi_G(x) tilde.eq x^delta / (delta log x). $
此外存在常数 $B_G$，使 $sum_(abs(p) <= x) |p|^(-delta) = log log x + B_G + O(1 / log x)$，并在 $x >= 2$ 上有 $pi_G(x) = O(x^delta / log x)$。
]

#proof[
对数导数的边界条件配合 Wiener–Ikehara 定理给出 $psi_G(x)/x^delta -> 1/delta$；高次素元幂的贡献由 $N_G(sqrt(x)) log x$ 控制，故 $psi_G - theta_G = o(x^delta)$。再对 $theta_G$ 作 Abel 分部求和即得 $pi_G$ 的估计，Mertens 型估计由同一恒等式与部分求和得到。
]

设 $D$ 为 Dedekind 整环，其非零理想对应的商环皆有限。记 $N(I)$ 为非零理想 $I$ 的绝对范数，$N_D(x)$ 与 $pi_D(x)$ 分别为范数不超过 $x$ 的非零理想与高度一素理想的个数。对素理想幂 $A = frak(p)^k$ 令 $Lambda_D(A) = log N(frak(p))$，其余理想取 $0$，并相应定义 $psi_D$ 与 $theta_D$；对 $I = B C$ 求和 $Lambda_D(B)$ 得到 $log N(I)$。若存在 $kappa > 0$、$rho > 0$ 与 $0 <= eta < rho$ 使 $N_D(x) = kappa x^rho + O(x^eta)$，则称 $D$ 满足指数为 $rho$ 的公理 A，此时极限 $kappa_D = lim_(x -> infinity) N_D(x)/x^rho$ 存在且为正。理想 zeta 函数 $zeta_D(w) = sum_(n >= 1) a_D(n) n^(-w)$ 在 $op("Re") w > rho$ 上绝对收敛并等于 $sum_(I != 0) N(I)^(-w)$，在 $w = rho$ 处有留数 $rho kappa_D$ 的单极点并可越过该直线延拓；其 Euler 乘积绝对收敛，故 $zeta_D$ 在 $op("Re") w > rho$ 上不为零。

#theorem[Dedekind 整环的素理想定理][
设 $D$ 满足指数为 $rho$ 的公理 A，则
$ psi_D(x) tilde.eq theta_D(x) tilde.eq x^rho / rho, quad pi_D(x) tilde.eq x^rho / (rho log x). $
此外对 $sigma > rho$ 与任意实数 $t$ 有 $1 <= norm(zeta_D(sigma)^3 zeta_D(sigma + i t)^4 zeta_D(sigma + 2 i t))$，且 $zeta_D$ 的延拓在直线 $op("Re") w = rho$ 上除 $w = rho$ 外不为零。
]

#proof[
把 $zeta_D$ 平移为在 $s = 1$ 处有单极点的 $L$ 级数并作 Abel 求和，得到 $-zeta_D' / zeta_D - 1/(w - rho)$ 连续到闭半平面的边界条件，由 Wiener–Ikehara 定理得 $psi_D(x)/x^rho -> 1/rho$。高次素理想幂的贡献为 $O(N_D(sqrt(x)) log x) = o(x^rho)$，故 $theta_D$ 有同一渐近，再经 Abel 分部求和得到 $pi_D$。
]

#corollary[Mertens 定理][
在上述假设下，
$ sum_(N(frak(p)) <= x) (log N(frak(p))) / N(frak(p))^rho = log x + O(1), quad sum_(N(frak(p)) <= x) N(frak(p))^(-rho) = log log x + C_(D, rho) + O(1 / log x). $
当 $rho < 1$ 时，级数 $sum_frak(p) N(frak(p))^(-1)$ 收敛，其尾部为 $O(X^(rho - 1) / log X)$。
]

有理整数环满足指数为 $1$ 的公理 A，常数为 $1$；数域 $K$ 的整数环满足指数为 $1$ 的公理 A，常数为 Dedekind zeta 函数在 $1$ 处的留数，二者由此重新给出通常的素数定理与 Mertens 定理。反之，域只有一个非零理想，$N_D$ 最终为常数，故不满足任何指数的公理 A。

最后考虑对角四元二次型 $sum_(j=0)^3 a_j x_j^2$，各 $a_j$ 为非零整数，符号任意。令
$ N_w(a, m, Y) = sum_(x in bb(Z)^4, sum_j a_j x_j^2 = m) exp(-(sum_j abs(a_j) x_j^2) / Y^2) $
为带 Gaussian 权的表示数，并令 $theta_b(Y, alpha) = sum_(n in bb(Z)) exp(-n^2 abs(b)/Y^2 + 2 pi i n^2 b alpha)$。Parseval 恒等式给出
$ N_w(a, m, Y) = integral_0^1 (product_(j=0)^3 theta_(a_j)(Y, alpha)) exp(-2 pi i m alpha) dif alpha. $
在有理点 $c/q + beta$ 处对每个因子作 Poisson 变换，展开中出现的对角四元 Kloosterman 和及其逆移位变体满足：任意 $epsilon > 0$ 时 $norm(S(q, a, h, m, 0)) = O(q^(5/2 + epsilon))$，$norm(S^*(q, a, h, m, u)) = O(q^(11/4 + epsilon))$，更精细的形式带有 $gcd(q, abs(m))$ 与各 $gcd(q, abs(a_j))$ 的因子。奇异级数 $frak(S)(a, m) = sum_(q >= 1) q^(-4) S(q, a, 0, m, 0)$ 绝对收敛且为实数，奇异积分 $I(a, m, Y)$ 亦为实数，并满足 $norm(I(a, m, Y)) <= (pi^2 / 2) Y^2 / product_j sqrt(abs(a_j))$；当符号平衡，即 $sum_j op("sgn")(a_j) = 0$ 时，
$ I(a, m, Y) = (pi^2 / 2) Y^2 exp(-abs(m) / Y^2) / product_j sqrt(abs(a_j)). $

#theorem[四元对角二次型的圆法渐近][
对任意 $epsilon > 0$ 与 $theta > 0$，存在常数 $C > 0$，使所有非零整数系数 $a_j$、$Y >= 1$ 与 $m != 0$ 的误差 $abs(N_w(a, m, Y) - op("Re")(I(a, m, Y) frak(S)(a, m)))$ 被 $C$ 乘以一个对 $Y$ 与 $abs(m)$ 只带任意小的幂次损失的量所控制。
]

#proof[
把单位区间按 Farey 分割分解为对称核心与两侧窄条，在有理点处对每个 theta 因子作 Poisson 变换，核心部分给出奇异积分与奇异级数；窄条与尾项由 Kloosterman 和的 Weil–Estermann 型界及带权除数和的界控制，四元的情形使奇异级数绝对收敛。
]
