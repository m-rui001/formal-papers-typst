== 带限 Tauberian 核与 Wiener–Ikehara 型定理

本节用带限的 Schwartz 核把 Laplace 变换在边界上的奇性转化为主值积分的渐近。设 $w_1$ 是实直线上的非负 Schwartz 函数，其 Fourier 变换在 $[-1, 1]$ 之外恒为零，并且对每个实数 $E$ 都存在 $C > 0$ 使 $w_1(v) <= C (1 + abs(v))^(-E)$。于是对任意实数 $s$，加权函数 $w_1(v) (1 + abs(v))^s$ 在 $bb(R)$ 上可积，这一性质使核可以任意次多项式加权。

#lemma[复 Laplace–Gamma 恒等式][对 $upright("Re") s > 0$ 与 $upright("Re") w > 0$，
$ integral_0^infinity x^(s-1) e^(-w x) dif x = w^(-s) Gamma(s) . $]

#proof[从实参数的 Gamma 积分出发，分别对 $s$ 与 $w$ 作全纯延拓，并利用积分在右半平面内的一致收敛性。]

#definition[带限 Tauberian 核][令
$ Psi(v) = frac(w_1(v), integral_(bb(R)) w_1(t) dif t), quad Psi_R(v) = R Psi(R v) quad (R > 0) . $
则 $Psi$ 是质量为 $1$ 的非负 Schwartz 函数，其 Fourier 符号 $hat(Psi)$ 紧支于 $[-1, 1]$ 且为 $C^1$ 函数，Fourier 反演给出
$ Psi_R(v) = integral_(-R)^R hat(Psi)(u / R) e^(2 pi upright("i") u v) dif u . $]

核 $Psi_R$ 的质量集中在原点附近：对每个 $eta > 0$，当 $R -> infinity$ 时，$integral_(-eta)^eta Psi_R(v) dif v -> 1$。若 $e^(-sigma x) f(x)$ 在 $(0, infinity)$ 上可积，则 Laplace 积分与上面的 Fourier 积分可以交换次序；再由紧区间上的 Riemann–Lebesgue 引理以及被积函数在闭带 $0 <= upright("Re") z <= delta$ 上的连续性，可以令 $sigma -> 0^+$ 逐次取极限。

#proposition[幂密度卷积渐近][对任意 $beta > -1$ 与 $R > 0$，
$ lim_(T -> +infinity) frac(1, T^beta) integral_0^infinity x^beta Psi_R(T - x) dif x = 1 . $]

#proof[积分的主要贡献来自 $x$ 接近 $T$ 的区域，此处 $x^beta / T^beta -> 1$；$x$ 趋于零时的奇性由 $beta > -1$ 控制，$x -> infinity$ 时的衰减由 $Psi_R$ 的速降给出。]

一般抽取定理把这种卷积渐近还原为点值渐近：若 $S >= 0$ 在 $[0, infinity)$ 上非减，$a > 0$，$l > -1$，且带权卷积 $T^(-l) integral_0^infinity e^(-a x) S(x) Psi_R(T - x) dif x$ 趋于常数 $c >= 0$，则 $S$ 自身具有相应的 $T^l e^(a T)$ 型渐近。此外，非负密度的 Laplace 变换在边界上的简单极点，其留数必为非负。

#theorem[Wiener–Ikehara 定理][设 $S$ 在 $[0, infinity)$ 上非负且非减，$a > 0$，$delta > 0$，$A in bb(R)$。假设对每个 $sigma > a$，函数 $e^(-sigma x) S(x)$ 在 $(0, infinity)$ 上可积，并且
$ integral_0^infinity e^(-s x) S(x) dif x - frac(A, s - a) $
可连续延拓到带状域 $a <= upright("Re") s <= a + delta$ 上（闭半平面版本则要求延拓到整个闭半平面 $upright("Re") s >= a$）。则 $e^(-a T) S(T) -> A$，特别地 $A >= 0$。]

#proof[用 $Psi_R$ 的 Fourier 表示把卷积写成有限区间上的振荡积分：被减去的一阶极点给出主值 $A$，余项由紧区间上的 Riemann–Lebesgue 引理与边界连续性消去；最后由单调性经一般抽取定理把卷积极限还原为点值极限。]

#theorem[Ikehara–Delange 定理][设 $S$ 在 $[0, infinity)$ 上非负且非减，$a > 0$，$l > -1$，$delta > 0$，其 Laplace 变换在 $a < upright("Re") s < a + delta$ 上等于 $G(s) / (s - a)^(l + 1)$，其中 $G$ 在闭带 $a <= upright("Re") s <= a + delta$ 的邻域内全纯。则存在常数 $C >= 0$，使 $x -> infinity$ 时 $e^(-a x) S(x) / x^l -> C$。]

#proof[在奇点处对 $G$ 作有限 Taylor 分解，把奇性化为 Gamma 极点 $z^(-l-1+k)$ 的有限线性组合；余项的振荡积分以 $O(1 / T)$ 衰减，再代入幂密度卷积渐近与一般抽取定理。]

这里分解所用的恒等式 $G(z) = sum_(k < m) G^((k))(0) z^k + z^m G^((m))(z)$ 可由在 $0$ 处反复取差商斜率得到，该操作保持全纯性。对一般非负密度，若其 Laplace 变换在 $-theta_0$ 处有 $(theta_0 + lambda)^(-l-1)$ 型奇性，则相应的指数加权累积量具有同型的渐近。

#theorem[Carr–Chmaj 逐点 Tauberian 定理][设 $phi >= 0$ 于 $(0, infinity)$，并在某条射线 $[xi_0, infinity)$ 上单调不增（或经指数阻尼后单调不增），$l > -1$，$theta_0 > 0$。若其 Laplace 变换在 $-theta_0 < upright("Re") lambda < -theta_0 + delta$ 上等于 $cal(H)(lambda) / (theta_0 + lambda)^(l + 1)$，其中 $cal(H)$ 在闭带的邻域内全纯并满足相应的解析延拓条件，则 $phi(xi)$ 与 $xi^l e^(-theta_0 xi)$ 同阶；复值极限的版本给出同样的结论。]

#proof[与 Ikehara–Delange 情形相同，先把分支奇性分解为 Gamma 极点与衰减的振荡余项；逐点结论所需的额外信息由 $phi$（或其指数阻尼）的单调性提供，它使核的平滑平均可以控制点值。]

复值阻尼积分 $phi(xi) e^(-z xi)$ 的可积性等价于实值函数 $e^(-(upright("Re") z) xi) phi(xi)$ 的可积性，因此定理中的条件可以用实指数表述。作为例子，$phi(xi) = e^(-xi)$ 对应 $l = 0$、$theta_0 = 1$ 与 $cal(H) = 1$，此时比值 $phi(xi) / (xi^0 e^(-xi))$ 恒为 $1$。
