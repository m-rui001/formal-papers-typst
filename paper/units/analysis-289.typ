== 齐次核的傅里叶渐近、量子马尔可夫半群与 Schatten 类的几何

设 $d >= 1$，$E$ 为完备赋范复向量空间，$Phi : bb(R)^d without \{0\} -> E$ 光滑且正齐次于次数 $alpha > -d$。取在原点附近恒等于 $1$ 的光滑紧支函数 $zeta$，截断积分 $integral e^(-i lr(chevron.l x, xi chevron.r)) zeta(x) Phi(x) dif x$ 在整个 $bb(R)^d$ 上一致有界且光滑。

#definition[主傅里叶符号][对 $xi != 0$，令
$ X_infinity(xi) = lim_(R -> infinity) integral e^(-i lr(chevron.l x, xi chevron.r)) zeta(x / R) Phi(x) dif x . $]

主符号不依赖截断函数的选取，在 $bb(R)^d without \{0\}$ 上光滑且正齐次于次数 $-(d + alpha)$，并且是唯一与截断积分相差速降的齐次函数。它与连续复线性映射相容：$L(X_infinity[Phi](xi)) = X_infinity[L(Phi)](xi)$。

对标量核 $norm(x)^alpha$ 与梯度核 $(alpha + 1) norm(x)^(alpha - 1) x$，相应常数为
$ c_(d, alpha) = 2^(d + alpha) pi^(d / 2) frac(Gamma((d + alpha) / 2), Gamma(- alpha / 2)) , quad tilde(c)_(d, alpha) = (alpha + 1) 2^(d + alpha) pi^(d / 2) frac(Gamma((d + alpha + 1) / 2), Gamma((1 - alpha) / 2)) . $
二者由 $tilde(c)_(d, alpha) = - c_(d, alpha + 1)$ 与移位关系 $c_(d, alpha + 2) = -(alpha + 2)(d + alpha) c_(d, alpha)$（$alpha > -d$）相联系。

#lemma[齐次符号的格点计数渐近][设 $g$ 在 $bb(R)^d without \{0\}$ 上连续且正齐次于次数 $-tau$，$tau > 0$。则
$ lim_(t -> 0^+) t^(d / tau) \# lr(\{ k in bb(Z)^d without \{0\} | g(k) > t \}) = op("vol") lr(\{ xi in bb(R)^d | g(xi) > 1 \}) . $]
#proof[超水平集的体积按 $t^(-d / tau)$ 伸缩，它有界且边界为零测集；用单位立方体铺砌作格点计数即可。]

#theorem[齐次核的高频渐近][设 $alpha > -d$，$zeta$ 为在原点附近恒等于 $1$ 的光滑紧支函数。则对每个 $M in bb(N)$ 存在常数 $C$，使
$ norm(integral e^(-i lr(chevron.l x, xi chevron.r)) zeta(x) norm(x)^alpha dif x - c_(d, alpha) norm(xi)^(-d - alpha)) <= C norm(xi)^(-M) . $]
#proof[在球外作光滑截断并分部积分，奇异部分由齐次核的分布傅里叶变换给出主符号，余项的傅里叶变换速降。]

梯度核 $(alpha + 1) norm(x)^(alpha - 1) x$ 及其各坐标分量满足同一类型的渐近，其主符号的欧氏范数由 $abs(tilde(c)_(d, alpha)) norm(xi)^(-(d + alpha))$ 给出；这一情形由标量结论经 $epsilon$-正则化的分部积分与控制收敛得到。球面上坐标的一维边缘积分可写成 Beta 函数之比，从而谱渐近常数
$ mu_(alpha, d) = frac(1, Gamma(d / 2 + 1)) lr(( frac(Gamma((d + alpha) / 2), pi^(alpha / 2) abs(Gamma(- alpha / 2))) )^(d / (d + alpha))) , quad nu_(alpha, d) = frac(1, Gamma(d / 2 + 1)) lr(( frac(abs(alpha + 1) Gamma((d + alpha + 1) / 2), pi^(alpha / 2) abs(Gamma((1 - alpha) / 2))) )^(d / (d + alpha))) $
可以显式计算，并且 $mu_(alpha, d) = (2 pi)^(-d) op("vol") lr(\{ xi | abs(c_(d, alpha)) norm(xi)^(-d - alpha) > 1 \})$。例如 $mu_(1, 3) = frac(1, 3) (2 / pi)^(5 / 4)$，$nu_(0, 3) = frac(4, 3 pi)$。

设 $H$ 为完备复 Hilbert 空间，$cal(S)_1(H)$ 为迹类算子构成的 Banach 空间，范数为奇异值之和。由 $v$ 与 $u$ 生成的秩一算子 $P_(v, u)$ 满足 $norm(P_(v, u))_1 = norm(v) norm(u)$ 与 $op("tr")(P_(v, u)) = lr(chevron.l u, v chevron.r)$。左乘与右乘超算子 $rho arrow.r.bar A rho$、$rho arrow.r.bar rho B$ 的范数分别等于 $norm(A)$、$norm(B)$，三明治超算子 $rho arrow.r.bar A rho B$ 的范数不超过 $norm(A) norm(B)$。伴随对合、迹的循环性、酉共轭保迹与保迹范数等性质照常成立，Bochner 积分与上述超算子及迹可交换。

正迹类算子满足 $op("tr")(rho) = norm(rho)_1$；迹为 $1$ 的正迹类算子称为密度态。超算子称为完全正的是指它逐元素作用时保持任意阶算子矩阵的正性，保迹是指它保持迹。

#theorem[迹范数压缩][设 $Phi$ 为 $cal(S)_1(H)$ 上保迹且完全正的超算子。则对每个 $rho in cal(S)_1(H)$ 有 $norm(Phi rho)_1 <= norm(rho)_1$，故 $norm(Phi) <= 1$；当 $H$ 非平凡时 $norm(Phi) = 1$。]
#proof[完全正映射可由有限 Kraus 形式的超算子按范数逼近，而保迹性给出 $sum_l K_l^dagger K_l = 1$；代入迹范数的对偶刻画即得逐点压缩。]

这类超算子对二元凸组合、范数极限以及区间上的 Bochner 积分封闭。有界 GKSL 生成元由哈密顿部分 $rho arrow.r.bar -i (H_0 rho - rho H_0)$ 与有限个跳跃耗散子 $rho arrow.r.bar Gamma rho Gamma^dagger - frac(1, 2)(Gamma^dagger Gamma rho + rho Gamma^dagger Gamma)$ 相加而成，它湮灭迹。当 $H_0$ 自伴时，相应的非自治传播子 $cal(P)_(t, s)$ 在 $s <= t$ 时完全正且压缩迹范数，在 $H$ 非平凡时范数恰为 $1$；它满足 $cal(P)_(t, t) = op("Id")$、Chapman–Kolmogorov 恒等式、关于两个时间变量联合连续，并满足正向与反向微分方程。自治情形下 $exp(s cal(L))$（$s >= 0$）是保迹完全正的；若所有跳跃算子为零，则传播子退化为 Schrödinger 传播子的酉共轭。在完备化的 Hilbert 张量积上，交换映射诱导迹类算子的等距同构，迹类算子的张量积与对两个因子的偏迹构成有界超算子。

转向复 Schatten 类 $cal(S)_p(H)$，其中 $1 <= p < infinity$。极分解 $X = U abs(X)$ 给出 $U^dagger X = abs(X)$、$abs(X^dagger) = U abs(X) U^dagger$ 等恒等式，并由此得到分数次幂的交织关系。对正的紧算子，实幂的奇异值满足 $sigma_n(A^r) = sigma_n(A)^r$，于是 $norm(A^r)_s = norm(A)_(r s)^r$；若 $X in cal(S)_p(H)$，则 $abs(X)^p$ 为迹类且 $op("tr")(abs(X)^p) = norm(X)_p^p$。模映射 $T arrow.r.bar abs(T)$ 在算子范数下连续。对正算子 $A$、$B$，$B^(1 / 2) A^(1 / 2) = 0$ 当且仅当 $B A = 0$；若 $A B$ 为迹类，则 $A B = 0$ 当且仅当 $op("tr")(A B) = 0$，并与其余等价条件一起构成四重等价。

#definition[Schatten 半内积][设 $1 <= p < infinity$，$X, Y in cal(S)_p(H)$，且 $X = U abs(X)$ 为极分解。令
$ lr([Y, X]_p) = norm(X)_p^(2 - p) op("tr")(abs(X)^(p - 1) U^dagger Y) . $]

当 $1 < p$ 时该定义与 $U$ 的选取无关；$lr([X, X]_p) = norm(X)_p^2$，$p = 2$ 时它与 Hilbert–Schmidt 内积一致，$X$ 为正时化为 $norm(X)_p^(2 - p) op("tr")(X^(p - 1) Y)$。模 Cauchy–Schwarz 不等式给出
$ abs(lr([Y, X]_p))^2 <= lr([abs(Y)^dagger, abs(X)^dagger]_p) lr([abs(Y), abs(X)]_p) , $
并有 Dragomir–Sándor 型精细化；特别地 $abs(lr([Y, X]_p)) <= norm(Y)_p norm(X)_p$。映射 $Z arrow.r.bar abs(Z)^(p - 1) U_Z^dagger$ 在弱对偶意义下连续，故半内积沿直线连续。由范数的 Gâteaux 导数
$ lim_(t -> 0^+) frac(norm(X + t Y)_p - norm(X)_p, t) = frac(op("Re") lr([Y, X]_p), norm(X)_p) $
（$X != 0$）可得 Birkhoff–James 正交的刻画：$X perp_B Y$ 当且仅当 $lr([Y, X]_p) = 0$；在正算子上该正交关系对称，有限维时 $op("Id") perp_B Y$ 当且仅当 $op("tr")(Y) = 0$。$p$-范平行性则由 $abs(lr([Y, X]_p)) = norm(Y)_p norm(X)_p$ 刻画。
