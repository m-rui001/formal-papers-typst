== 圆法中的 Farey 分割、指数和与大筛

记 $norm(beta)$ 为实数 $beta$ 到最近整数的距离，令 $e(alpha) = exp(2 pi i alpha)$。函数 $norm(beta)$ 连续、以 $1$ 为周期并满足三角不等式。记 $kappa(Y, beta)$ 为几何和的截断上界：当 $norm(beta) = 0$ 时等于 $Y$，否则等于 $min(Y, norm(beta)^(-1))$；它关于 $Y$ 单调。

#definition[三角多项式与优弧、劣弧][设 $c : bb(Z) -> bb(C)$，$M in bb(Z)$，$N in bb(N)$。称
$ S_c(M, N; alpha) = sum_(n = M+1)^(M+N) c_n e(n alpha) $
为系数 $c$ 的有限三角多项式，它是连续的 $1$-周期函数。对互素的 $a, q$ 与 $K > 0$，令
$ frak(M)(q, a; K) = lr(\{ alpha in [0, 1) | norm(alpha - a/q) <= (q K)^(-1) \}) $;
令 $frak(M)(Q, K)$ 为 $1 <= q <= Q$ 时所有既约分数对应的优弧之并，并令 $frak(m)(Q, K) = [0, 1) without frak(M)(Q, K)$。]

既约分数的间距满足 $norm(a/q - a'/q') >= (q q')^(-1)$，故当 $K > 2 Q$ 时各优弧两两不交；此时对每个 $alpha in frak(m)(Q, K)$，Dirichlet 逼近定理给出既约逼近 $a/q$，其中 $Q < q <= K$ 且 $abs(alpha - a/q) <= (q K)^(-1)$。

#theorem[Farey 分割][设 $f$ 为连续的 $1$-周期函数，$Q >= 1$。则 $integral_0^1 f(alpha) dif alpha$ 等于以既约分数 $a/q$（$1 <= q <= Q$）为心、以 $1/(q(q+q'))$ 为半径的各 Farey 弧上积分之和，其中 $q'$ 是 $a/q$ 的左邻 Farey 分数的分母。]

#proof[相邻 Farey 分数的间距为 $1/(q q')$，各弧不交且覆盖 $[0, 1]$。]

在每个弧的外侧窄条上，积分可按加性特征 $e(u a^(-1)/q)$ 展开，其中 $a^(-1)$ 为 $a$ 模 $q$ 的逆；展开系数一致有界，其关于 $u < q$ 的绝对值之和不超过 $2 + log q$。若 $abs(alpha - a/q) <= q^(-2)$，则沿等差数列的截断几何和可分块估计：对 $M >= 1$、$Y >= 0$ 有
$ sum_(m = 1)^M kappa(Y, m alpha) <= (3 M/q + 1)(2 Y + 4 q (1 + log q)) $,
而把 $Y$ 换成 $N/m$ 时得到双曲型估计
$ sum_(m = 1)^M kappa(N/m, m alpha) <= (20 N/q + 24 M + 14 q)(1 + log M)(1 + log q) $.

#lemma[线性指数和、Gauss 和与 Kloosterman 和的界][对整数 $A <= B$ 有
$ abs(sum_(k = A+1)^B e(k beta)) <= kappa(B - A, beta) $,
对 $K >= 1$ 有 $abs(sum_(k = 1)^K log k thin e(k beta)) <= log K thin kappa(K, beta)$。记
$ G(q, b, h) = sum_(r = 0)^(q-1) e((b r^2 + h r)/q) $,
则 $abs(G(q, b, h)) <= sqrt(2 q gcd(q, abs(b)))$，而当 $q$ 为奇数且与 $b$ 互素时 $abs(G(q, b, h))^2 = q$。若
$ K(q, chi, A, B) = sum_((a, q) = 1) chi(a) e((A a + B a^(-1))/q) $
为带乘法权 $chi$ 的扭曲 Kloosterman 和，则对素数 $p$ 有 $abs(K(p, chi, A, B)) <= 2 p^(3/4)$，对素数幂模 $p^s$（$s >= 2$）有 $abs(K(p^s, chi, A, B)) <= 4 (p^s)^(3/4)$。]

#proof[几何和的界由等比数列求和以及 $abs(e(beta) - 1) >= 4 norm(beta)$ 得到，对数权和由分部求和得到。Gauss 和的界将和平方后按差变量求和，再用加性特征的有限正交性。Kloosterman 和在素数模的情形用四次矩方法，在素数幂的情形用 Hensel 提升与稳定相。]

Gauss 和按中国剩余定理分解，并满足素数幂递推：若 $p$ 为奇素数且 $p divides.not b$，则 $G(p^(r+2), b, 0) = p G(p^r, b, 0)$；若 $b$ 为奇数且 $r >= 2$，则 $G(2^(r+2), b, 0) = 2 G(2^r, b, 0)$。设符号向量 $epsilon = (1, 1, -1, -1)$，四元 Kloosterman 型和定义为
$ S(q; D, h, m, u) = sum_((a, q) = 1) product_(j = 0)^3 G(q, epsilon_j a D_j^2, h_j) thin e((-m a + u a^(-1))/q) $;
它对中国剩余定理分解具有乘法性，当各 $D_j$ 无平方因子时由素数幂界得到带任意小幂次损失的整体界。

在圆法的解析输入中，位移 Gauss 权的 Poisson 求和占有核心地位：设 $w in bb(C)$ 且 $op("Re") w > 0$，$q >= 1$，$r in bb(Z)$，则
$ sum_(k in bb(Z)) exp(- pi w (q k + r)^2) = 1/(q sqrt(w)) sum_(h in bb(Z)) e(h r/q) thin integral exp(- pi t^2/w) e(h t/q) dif t $,
其右端是以 $e(h r/q)$ 加权的对偶 Gauss 和。另一方面，对 $Y > 0$ 与实数 $m$ 有 Lorentz 型 Fourier 积分
$ integral_(-infinity)^(infinity) exp(- 2 pi i m beta)/(Y^(-4) + 4 beta^2) dif beta = pi/2 thin Y^2 exp(- pi abs(m)/Y^2) $,
把积分截断到 $(-A, A)$（$A > 0$）所引起的误差不超过 $1/(2 A)$。四个平方根因子在符号向量 $(1, 1, -1, -1)$ 下两两配对成上述实 Lorentz 分母。

#theorem[大筛不等式][设 $(alpha_i)$ 为模 $1$ 的 $delta$-良间隔族，$0 < delta <= 1$，$F$ 为 $C^1$ 函数且 $F$ 与 $F'$ 的绝对值可积。则 Gallagher 的 Sobolev–Fourier 不等式断言 $sum_i abs(F(alpha_i))^2$ 不超过 $delta^(-1)$ 乘以 $abs(F)^2 + abs(F')^2$ 在全直线上的积分。取 $F$ 为三角多项式即得
$ sum_i abs(S_c(M, N; alpha_i))^2 <= (N + delta^(-1)) sum_(n = M+1)^(M+N) abs(c_n)^2 $;
对既约分数 $a/q$（$1 <= q <= Q$）求和时，相应上界为 $(N + Q^2) sum_(n = M+1)^(M+N) abs(c_n)^2$。以 $q/phi(q)$ 加权的本原 Dirichlet 特征和的平方平均，以及双线性型的色散界，由同一方法得到。]

#proof[周期余切与余割 Hilbert 不等式给出常数最优的 Sobolev 型估计，代入平滑截断的三角多项式或特征和即可。]

设 $A subset (M, M+N]$ 被 $omega$ 筛到 $Q$，即每个素数 $p <= Q$ 至多除去 $omega(p)$ 个剩余类。Montgomery 的算术大筛给出
$ abs(A) <= (Q^2 + pi N)/L(Q; omega), quad L(Q; omega) = sum_(1 <= q <= Q, mu(q) != 0) product_(p divides q) omega(p)/(p - omega(p)) $,
其基础是方阵模数上指数和平方和的局部下界。取 $A$ 为算术级数中的素数，并利用
$ sum_(1 <= q <= Q, mu(q) != 0, gcd(q, k) = 1) 1/phi(q) > phi(k)/k thin log(Q + 1) $,
即得显式的 Brun–Titchmarsh 上界。

四维 Selberg 筛是筛去含小素因子变量的工具。设 $cal(D)(z, M)$ 为不超过 $z$、无平方因子且与 $M$ 互素的正整数集合，给定局部密度 $g$ 后令
$ w(q) = product_(p divides q) g(p)/(1 - g(p)), quad G(z) = sum_(q in cal(D)(z, M)) w(q) $.
最优权 $lambda_d$ 支撑在 $cal(D)(z, M)$ 上，满足 $lambda_1 = 1$ 与 $abs(lambda_d) <= 1$，且
$ sum_(d_1, d_2 in cal(D)(z, M)) lambda_(d_1) lambda_(d_2) g([d_1, d_2]) = G(z)^(-1) $;
二次型按最大公因数分组后对角化，由此得到抽象的 Selberg $Lambda^2$ 筛上界。在与 $210 M_0$ 互素的无平方因子上，$G(z)$ 不小于 $c_0 (log z)^4$ 乘以一个仅依赖 $M_0$ 的正因子。对四元型 $x_0^2 + x_1^2 - x_2^2 - x_3^2 equiv m mod p$，当 $p$ 为奇素数且不整除 $m$ 时解数为 $p(p^2 - 1)$；至少一个坐标为零的解所占比例 $g_p(m)$ 在 $p >= 11$ 时满足 $0 < g_p(m) < 1$ 与 $g_p(m)/(1 - g_p(m)) >= 4/p$。

#theorem[素数平方的四元表示][存在绝对常数 $C > 0$，使对一切整数 $Y >= 4$ 与 $1 <= abs(m) <= 2 Y^2$，方程
$ p_1^2 + p_2^2 - p_3^2 - p_4^2 = m $
的素数解四元组个数有一致的上界。]

#proof[对 Gauss 权的四元型应用圆法，劣弧由 Kloosterman 型和的界控制，优弧给出带奇异级数的主项；奇异级数在高于一次的素数幂处消失，故可分解为有限素数乘积并有统一上界；最后用四维 Selberg 筛与局部密度的下界筛去含小素因子的变量。]

取 $m = 0$ 并作对称化，得到 Rieger 的四次矩界：满足 $p_1^2 + p_2^2 = p_3^2 + p_4^2$ 的素数四元组个数不超过 $C Y^2/(log Y)^2$。对严格递增的正整除序列，对角四元组的个数不超过 $2 K^2$，而非对角四元组上因子
$ product_(p divides abs(a_(k_2) + a_(l_2) - a_(k_1) - a_(l_1))) (1 + C/p) $
的平均为 $O(K^4)$。

#example[Gauss 圆问题][Jacobi 两平方定理给出 $r_2(n) = 4 sum_(d divides n) chi_4(d)$；于是对 $r >= 0$ 有
$ N(r) = 1 + 4 sum_(j = 0)^infinity (floor(r^2/(4 j + 1)) - floor(r^2/(4 j + 3))) $.]
