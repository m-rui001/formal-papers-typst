== 单变量与多元 Markov–Bernstein 不等式及环面分析

设 $d >= 0$。若存在复数 $a_k, b_k$（$0 <= k <= d$），使

$ f(theta) = sum_(k=0)^d (a_k cos(k theta) + b_k sin(k theta)) $

对一切 $theta in bb(R)$ 成立，则称 $f : bb(R) -> bb(C)$ 为次数不超过 $d$ 的三角多项式。记 M. Riesz 插值节点为 $theta_j = frac((2 j + 1) pi, 2 d)$，其中 $0 <= j <= 2 d - 1$。

#lemma[M. Riesz 离散插值公式][
设 $d >= 1$，$f$ 为次数不超过 $d$ 的三角多项式，则

$ f'(0) = sum_(j=0)^(2 d - 1) frac((-1)^j, 4 d sin^2(theta_j / 2)) f(theta_j). $
]
#proof[
把 $f$ 展开为指数 Fourier 级数并在节点上求和；三角函数系在节点处的正交关系使求和只剩一次谐波的贡献，比较系数即得所求公式。
]

#theorem[Bernstein 不等式][
设 $f$ 的三角次数不超过 $d$，且在 $bb(R)$ 上 $|f| <= M$，则对一切 $theta_0$ 有 $|f'(theta_0)| <= d M$。若 $P$ 为次数不超过 $d$ 的实多项式，且在 $[-1, 1]$ 上 $|P| <= M$，则

$ sqrt(1 - t^2) |P'(t)| <= d M quad (t in [-1, 1]), $

特别地 $|P'(0)| <= d M$。
]
#proof[
三角情形由 M. Riesz 插值公式给出，此时节点上的函数值均以 $M$ 为界。代数情形作代换 $t = cos theta$：$P(cos theta)$ 是次数不超过 $d$ 的三角多项式，对它应用三角情形并用链式法则即得带权估计，$t = 0$ 处的结论是它的特例。
]

#theorem[Schur 加权不等式与 Markov 不等式][
设 $R$ 的次数不超过 $m$，且在 $[-1, 1]$ 上 $sqrt(1 - s^2) |R(s)| <= L$，则对一切 $t in [-1, 1]$ 有 $|R(t)| <= (m + 1) L$。设 $P$ 的次数不超过 $d$，且在 $[-1, 1]$ 上 $|P| <= M$，则 $|P'(t)| <= d^2 M$；若 $a < b$，而 $Q$ 在 $[a, b]$ 上满足同样的条件，则 $|Q'(s)| <= frac(2 d^2, b - a) M$。
]
#proof[
Schur 不等式把 Bernstein 型的加权估计转换为不带权的估计，Markov 不等式由它与端点附近的 Bernstein 不等式结合得到。一般区间的情形由线性换元归结为 $[-1, 1]$。
]

这些常数都是精确的。设 $T_d$ 为第一类 $d$ 次 Chebyshev 多项式，则 $T_d$ 的次数恰为 $d$，在 $[-1, 1]$ 上 $|T_d| <= 1$，且 $T_d'(1) = d^2$；取 $t_0 = cos(pi / (2 d))$，还有 $sqrt(1 - t_0^2) |T_d'(t_0)| = d$。

下面转向多元情形。设 $sigma$ 为有限指标集，$P = sum_alpha c_alpha(P) X^alpha in bb(C)[X_i : i in sigma]$。记系数上确界范数 $norm(P)_infinity = sup_alpha |c_alpha(P)|$、系数长度 $ell_1(P) = sum_(alpha in "supp"(P)) |c_alpha(P)|$，以及相应的 $ell_2(P)$。若对每个 $i in sigma$ 有 $"deg"_(X_i) P <= L_i$，则 $ell_1(P) <= (product_(i in sigma) (L_i + 1)) norm(P)_infinity$。记 $bb(T)^sigma$ 为 $sigma$ 维加法单位环面，求值同态 $op("ev")_(bb(T)^sigma) : bb(C)[X_i : i in sigma] -> C(bb(T)^sigma, bb(C))$ 把 $X_i$ 送到特征 $theta |-> e^(2 pi i theta_i)$。

#theorem[环面上的 Parseval 恒等式与系数估计][
设 $sigma$ 有限，则 $op("ev")_(bb(T)^sigma)$ 是单射，并且

$ integral_(bb(T)^sigma) op("ev")_(bb(T)^sigma)(P)(theta) overline(op("ev")_(bb(T)^sigma)(Q)(theta)) dif theta = sum_(alpha in "supp"(P)) c_alpha(P) overline(c_alpha(Q)). $

特别地，$integral_(bb(T)^sigma) |op("ev")_(bb(T)^sigma)(P)(theta)|^2 dif theta = ell_2(P)^2$，且

$ norm(P)_infinity <= ell_2(P) <= norm(op("ev")_(bb(T)^sigma)(P))_(L^infinity) <= ell_1(P). $
]
#proof[
每个系数 $c_alpha(P)$ 都是 $op("ev")_(bb(T)^sigma)(P)$ 的 $alpha$ 次 Fourier 系数，并可由它与共轭特征 $theta |-> e^(-2 pi i lr(chevron.l alpha, theta chevron.r))$ 的积分显式求出，由此得到单射性。Parseval 恒等式来自特征的正交性，其余估计分别是 Cauchy 不等式与三角不等式的直接推论。
]

设 $E_sigma = ell^2(sigma, bb(R))$。对 $P in bb(R)[X_i : i in sigma]$，形式欧氏梯度 $nabla P(x)$ 的第 $i$ 个坐标为 $(partial_i P)(x)$；它与沿方向 $v$ 的求值的导数一致，即 $lr(chevron.l nabla P(x), v chevron.r)$ 是 $t |-> P(x + t v)$ 在 $0$ 处的导数。于是，若 $K subset E_sigma$ 凸，$P$ 在 $K$ 上满足 $|P| <= M$ 且总次数不超过 $d$，则对任意满足 $c + [-1, 1] w subset K$ 的弦，有 $lr(chevron.l nabla P(c + t w), w chevron.r)$ 在 $[-1, 1]$ 上以 $d^2 M$ 为界；由对称线段 $x plus.minus r v in K$ 得到的 Bernstein 型界、中心对称凸体在原点的 Wilhelmsen 界及其变体同理。

#theorem[单位球上的方向与梯度估计][
设 $P$ 的总次数不超过 $d$，且在闭单位球 $overline(B)(0, 1)$ 上 $|P| <= M$。则对 $x in overline(B)(0, 1)$ 与垂直于 $x$ 的单位向量 $u$ 有

$ |lr(chevron.l nabla P(x), u chevron.r)| <= d M, quad sqrt(1 - norm(x)_2^2) norm(nabla P(x))_2 <= d M, $

而对任意向量 $v$ 有

$ |lr(chevron.l nabla P(x), v chevron.r)| <= d^2 M norm(v)_2, quad norm(nabla P(x))_2 <= d^2 M. $

对半径 $R > 0$ 的球 $overline(B)(x_0, R)$，相应地有 $norm(nabla P(x))_2 <= frac(d^2 M, R)$。
]
#proof[
把 $P$ 限制在过 $x$ 的弦上，应用单变量的 Bernstein、Schur 与 Markov 不等式；整体梯度界由方向估计对 $v$ 取上确界得到，一般半径的球由平移与伸缩归结为单位球。
]

球上的界同样是精确的。取非零向量 $e in E_sigma$，令脊 Chebyshev 多项式为 $P_(d, e)(X) = T_d(sum_(i in sigma) e_i X_i)$。则 $P_(d, e)$ 的总次数恰为 $d$；当 $norm(e)_2 <= 1$ 时它在闭单位球上绝对值不超过 $1$；当 $e$ 为单位向量时 $norm(nabla P_(d, e)(e))_2 = d^2$，并在 $x_0 = cos(pi / (2 d)) e$ 处达到带权 Bernstein 界。具体地，$P_(2, e_0) = 2 X_0^2 - 1$ 在 $0$、$e_0 / 2$ 与 $e_0$ 处的梯度范数分别为 $0$、$2$ 与 $4$。

最后考虑环面上的积分。对非零的 $P in bb(C)[X_i : i in sigma]$，定义对数 Mahler 测度

$ m(P) = integral_(bb(T)^sigma) log norm(op("ev")_(bb(T)^sigma)(P)(theta)) dif theta, $

并令 $M(P) = exp(m(P))$，约定 $M(0) = 0$。把一元多项式代入某个变量不改变其对数 Mahler 测度。

#theorem[Mahler 测度的乘性与 Landau 不等式][
非零多项式在环面上的零点集 Haar 测度为零，因而 $m(P)$ 中的被积函数可积，且

$ M(P Q) = M(P) M(Q), quad M(P^n) = M(P)^n, quad M(P) <= ell_2(P) <= ell_1(P). $
]
#proof[
可积性由零点集测度为零与一元切片的对数可积性得到，Fubini 定理把 $m(P)$ 写成各个一元切片的对数 Mahler 测度的积分；乘性由对数把乘积变为和得到，Landau 不等式则由一元 Landau 不等式沿切片逐变量迭代得到。
]
