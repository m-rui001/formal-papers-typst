== 加权切比雪夫问题与 Jacobi 权的最佳逼近

设 $K subset bb(C)$ 为紧集，$w : K -> bb(R)$ 为权函数。多项式 $P$ 的加权范数取为 $norm(P)_(w,K) = sup_(z in K) abs(w(z)) abs(P(z))$，实、复两种情形用同一公式。

#definition[加权切比雪夫常数][设 $n in bb(N)$。在所有首一的 $n$ 次多项式 $P$ 中取 $norm(P)_(w,K)$ 的下确界，所得的数称为 $K$ 上关于权 $w$ 的 $n$ 次加权切比雪夫常数，记作 $t_n(w,K)$。]

由紧性可知该下确界总能取到。若某个首一的 $n$ 次多项式在 $n+1$ 个点 $z_0, dots, z_n$ 上达到加权范数，且数值 $w(z_i) P(z_i)$ 的符号随 $i$ 交替，则它就是最优多项式并且唯一。这是 de la Vallée-Poussin 型下界的直接后果：任何 $n$ 次多项式若在这些点上取到符号交替的值 $sigma$，其加权范数便不小于 $sigma$；在共轭对称的集合与权上，最优多项式还可取为系数共轭对称的。

#theorem[交错判据][设 $K$ 为紧集，$w$ 为其上的权。若首一的 $n$ 次多项式 $P$ 在 $n+1$ 个点上达到 $norm(P)_(w,K)$ 且符号交替，则 $norm(P)_(w,K) = t_n(w,K)$，并且 $P$ 是唯一的极小化多项式。]

#proof[两个首一的 $n$ 次多项式之差次数至多 $n-1$；若二者都在交错点上达到同一范数，则该差在这些点上被迫变号 $n$ 次，与其次数矛盾。下界则由在交错点上逐点比较得到。]

单位圆上的问题带有额外的代数结构。Pólya–Szegő 组合
$ X^m product_(k=1)^n (X - a_k) + u product_(k=1)^n (1 - overline(a_k) X) $
把零点 $a_k$ 与其共轭倒数配对，是研究圆上加权极值问题的基本构件；Joukowsky 提升
$ J_n p (X) = sum_(k=0)^n c_k (X^2+1)^k (2X)^(n-k) $
则把次数不超过 $n$ 的实多项式 $p = sum c_k X^k$ 变成次数为 $2n$ 的多项式，从而把区间上的极值问题搬到圆上。实系数对称性、唯一性及其余变体由共轭对称化统一处理。

以下固定 Jacobi 权 $w^(alpha, beta)(t) = (1-t)^alpha (1+t)^beta$ 与边界因子 $phi(t) = sqrt(1-t^2)$。函数 $phi$ 在 $(-1,1)$ 上连续、严格为正且为偶函数，并满足 $phi(cos theta) = abs(sin theta)$。对 $p >= 1$，加权范数取为 $norm(f)_(L_w^p) = (integral_(-1)^1 abs(f(t) w(t))^p dif t)^(1/p)$，$p = 1$ 时即 $integral_(-1)^1 abs(f(t) w(t)) dif t$；它满足 Minkowski 不等式，并且对几乎处处相等的函数取相同的值。

#definition[加权 Sobolev 空间][设 $r >= 1$，$p >= 1$。称 $f in W_r^p(w)$，如果 $f in L_w^p$，$f$ 在 $(-1,1)$ 上 $r-1$ 次连续可微，$f^((r-1))$ 在 $(-1,1)$ 上局部绝对连续，且 $f^((r)) in L_(phi^r w)^p$。范数取为 $norm(f)_(W_r^p(w)) = norm(f)_(L_w^p) + norm(f^((r)))_(L_(phi^r w)^p)$。]

当 $alpha, beta > -1$ 时，多项式与 $[-1,1]$ 上的连续函数都属于这些空间。对 $f in L_w^p$ 记最佳逼近误差 $E_n(f)_(w,p)$ 为 $norm(f-P)_(L_w^p)$ 在次数不超过 $n$ 的多项式 $P$ 中所取的下确界；它对 $n$ 单调不增，对 $f$ 次可加、正齐次，而次数不超过 $n$ 的多项式自身的误差为零。

#theorem[最佳 $L^1$ 逼近的存在性][设权 $w$ 在 $(-1,1]$ 上几乎处处不为零且对常数函数可积。则对每个 $f in L_w^1$ 和每个 $n$，存在次数不超过 $n$ 的多项式 $P$ 使 $norm(f-P)_(L_w^1) = E_n(f)_(w,1)$。特别地，这对 $alpha, beta > -1$ 的 Jacobi 权成立。]

#proof[次数不超过 $n$ 的多项式构成有限维空间。取极小化序列；权几乎处处非零使加权 $L^1$ 范数在系数空间上与任一范数等价，故该序列有界，抽取收敛子列后由范数的连续性即得极限。]

Hardy 不等式是这些空间的基本工具：若 $h$ 在 $(-1,1)$ 上局部绝对连续、$h(0) = 0$ 且 $h' in L^p(phi w^(alpha,beta))$，其中 $1 <= p$，$-1 < p alpha$，$-1 < p beta$，则 $norm(h)_(L^p(w^(alpha,beta))) <= C norm(h')_(L^p(phi w^(alpha,beta)))$，常数只依赖于 $alpha, beta, p$。由此得到导数嵌入 $W_(r+1)^p(w^(alpha,beta)) arrow.r.hook W_r^p(phi w^(alpha,beta))$ 及其把参数平移为 $(alpha + 1/2, beta + 1/2)$ 的变体，并且每个中间导数 $f^((k))$ 属于 $L^p(phi^k w^(alpha,beta))$。把 $h$ 换成在 $[-1+delta, 1-delta]$ 上截断的函数，可得尾部估计 $norm(h - h compose c_delta)_(L^p(w^(alpha,beta))) <= C sqrt(delta) norm(h')_(L^p(phi w^(alpha,beta)))$。

在 $p = 1$ 的情形还有端点迹的结果：若 $2 alpha + 2 <= r$，则 $W_r^1(w^(alpha,beta))$ 中的函数在 $+1$ 处有有限左极限；若 $2 beta + 2 <= r$，则在 $-1$ 处有有限右极限。两者同时成立时，函数在 $(-1,1)$ 上与 $[-1,1]$ 上唯一的连续函数一致，且 $g(a)$ 在 $a$ 趋于端点时被 Sobolev 范数的常数倍控制。指标是临界的：$alpha = beta = 0$、$r = 2$ 时 $(1-t)^(3/2)$ 即为反例。

证明 Bernstein 型不等式的工具是三角坐标。代换 $t = cos theta$ 把 Jacobi 加权 $L^1$ 范数变为关于权 $abs(sin(theta/2))^(2 alpha + 1) abs(cos(theta/2))^(2 beta + 1)$ 的周期积分，并多出因子 $2^(alpha+beta)$。用 Fejér 核的 $s$ 次幂作归一化卷积可光滑化周期函数；该卷积保持常数，并在 $t = cos theta$ 坐标下由次数不超过 $s(m-1)$ 的代数多项式实现。当 $max(0, A) + 2 <= 2s$ 时有对 $abs(sin(theta/2))^A$ 的矩估计；对正则化权 $(abs(sin(u/2)) + 1/n)^A (abs(cos(u/2)) + 1/n)^B$ 作 Fejér 平均，可得次数 $s(n-1)$ 的三角多项式，它与正则化权逐点可比且对数导数有界。导数支集远离 $0$ 与 $pi$ 的函数，其 Fejér 卷积的加权 $L^p$ 范数与逼近误差均受相应控制。

#theorem[加权 $L^1$ Bernstein 不等式][设 $alpha, beta > -1$。存在只依赖于 $alpha, beta$ 的常数 $C$，使每个次数不超过 $n$ 的实多项式 $P$ 满足
$ integral_(-1)^1 abs(P'(t)) phi(t) w^(alpha,beta)(t) dif t <= C n integral_(-1)^1 abs(P(t)) w^(alpha,beta)(t) dif t $。
对 $r$ 阶导数有以 $phi^r w^(alpha,beta)$ 为权的相应形式，并由此得到多项式的 $W_r^1$ 范数的 $C(n^r + 1)$ 型估计。]

#proof[在三角坐标下问题化为带权三角多项式的 Bernstein 不等式。先对正则化权作 Fejér 平均，用其对数导数界与无权的三角 Bernstein 不等式（由 Riesz 插值公式得到）得到与次数无关的常数，再令正则化参数趋于无穷。]

#theorem[Favard 逼近定理][设 $1 <= p < infinity$，$-1 < p alpha$，$-1 < p beta$，$r >= 1$。存在只依赖于 $alpha, beta, p, r$ 的常数 $C$，使对每个 $n >= r$ 与 $f in W_r^p(w^(alpha,beta))$，最佳逼近误差 $E_n(f)_(w^(alpha,beta),p)$ 不超过 $C n^(-r)$ 乘以 $f^((r))$ 的 $L^p(phi^r w^(alpha,beta))$ 范数。$p = 1$ 时还可取次数不超过 $n$ 的多项式同时逼近 $f$ 与 $f'$，并得到以相应最佳逼近误差表示的导数误差估计。]

#proof[反复使用单步的 Favard 不等式，每一步把导数提高一阶并把权乘以 $phi$；单步情形由 Hardy 不等式与 Fejér 卷积的加权逼近误差给出，同时逼近由同一构造得到。]

例如 $alpha = beta = 0$、$p = 1$、$n = 1$ 时，$f(t) = t^2$ 满足 $E_1(f) = 1/2$ 且 $E_0(f') = 4/3$。
