== 三角级数的精确求和、Wiener 代数与 X 射线变换

Dirichlet 的分部求和判别法是本节所有条件收敛求和的共同出发点。设 $E$ 为完备赋范空间，$(a_n)$ 是递减趋于 $0$ 的实数列，$(b_n)$ 是 $E$ 中的序列，并记 $B_n = sum_(k < n) b_k$。

#lemma[Dirichlet 判别法][
  若存在常数 $M$ 使 $norm(B_n) <= M$ 对一切 $n$ 成立，则级数 $sum_(n=0)^infinity a_n b_n$ 在 $E$ 中收敛。
]
#proof[由分部求和，部分和可改写为 $a_n B_n$ 与 $sum_(k<n)(a_k - a_(k+1)) B_k$ 之和。前者趋于零，后者的系数非负且总和不超过 $a_0$，故由 $B_k$ 的一致有界性得到收敛。]

取 $b_n = e^(i n x)$，便得到经典 Fourier 级数的逐点求和。

#theorem[经典三角级数][
  对 $0 < x < 2 pi$，
  $ sum_(m=1)^infinity frac(sin(m x), m) = frac(pi - x, 2) $；
  对 $0 < theta < pi$，
  $ sum_(n=0)^infinity frac(sin((2 n + 1) theta), 2 n + 1) = frac(pi, 4) $。
  以 $frac(pi, 2) f$ 代入奇次谐波并取高次幂分母，还得到对 $0 <= f <= 2$ 成立的
  $ sum_(n=0)^infinity frac(sin((2 n + 1) frac(pi, 2) f), (2 n + 1)^3) = frac(pi^3, 16) f (1 - f / 2) $
  及其变体。
]
#proof[先用 Dirichlet 判别法得到逐点收敛，再对部分和作 Abel 变换并取极限；高次幂分母的情形可由所得等式逐项积分得到。]

把指标平移一个非整数 $theta$，同一判别法给出整数格点上的扭转级数。

#theorem[扭转格点和][
  设 $0 < theta < 1$。当 $x in.not 2 pi bb(Z)$ 时，对称部分和
  $ sum_(m=-M)^M frac(e^(i x (m + theta)), m + theta) $
  收敛于
  $ frac(pi, sin(pi theta)) e^(2 pi i theta (floor(x / (2 pi)) + 1 / 2)) $。
  二次分母的情形对一切 $x in bb(R)$ 绝对可和；若 $z = x - 2 pi floor(x / (2 pi) + 1 / 2)$，则
  $ sum_(m in bb(Z) without \{0\}) frac(e^(i x m), m^2) = frac(pi^2, 3) - pi abs(z) + frac(z^2, 2) $。
]
#proof[将正负指标配对，并对对称部分和应用 Dirichlet 判别法；二次分母的级数绝对收敛，其和由已知的锯齿函数展开逐项积分得到。]

判别法的积分版本是区间上的一致 Riemann–Lebesgue 引理：若 $f$ 在 $[a, b]$ 上可积，则部分积分 $x mapsto integral_a^x e^(i omega t) f(t) dif t$ 当 $abs(omega) -> infinity$ 时关于 $x$ 一致趋于零；把指数函数换成圆周上的特征标，结论不变。在圆周上，函数 $theta mapsto (1 - e^(i theta))^(lambda - j)$（取主值）在 $theta = 0$ 处有分数阶奇性。若 $N, D$ 由整数次指数函数与这类分数幂有限组合而成，$norm(D(theta)) >= c_0 > 0$，且 $m - 1 < lambda < m$，则 $m$ 次分部积分给出 Fourier 积分 $O(n^(-1-lambda))$ 的衰减，因而其 Fourier 系数绝对可和。

接下来考虑卷积代数。

#definition[Wiener 代数][
  设 $G$ 为加法群，$omega : G -> bb(R)$ 满足 $omega(0) = 1$、$omega(g) > 0$ 与 $omega(g + h) <= omega(g) omega(h)$。则
  $ ell^1_(omega)(G) = lr(\{ a : G -> bb(C) | sum_g abs(a(g)) omega(g) < infinity \}) $
  关于卷积成为含单位元的 Banach 代数，范数为 $sum_g abs(a(g)) omega(g)$。取 $omega equiv 1$ 即得 $ell^1(G)$，其 $bb(Z)$ 情形称为 Wiener 代数。
]

#theorem[Wiener 的 $1/f$ 定理][
  设 $f$ 是圆周上的连续函数，其 Fourier 系数绝对可和。若 $f$ 处处不为零，则 $1/f$ 的 Fourier 系数也绝对可和。等价地，$ell^1(bb(Z))$ 中的元素可逆，当且仅当它的 Fourier 级数处处不为零。
]
#proof[$ell^1(bb(Z))$ 的特征标恰为各点处的 Fourier 级数取值，故其谱等于 Fourier 级数的值域；可逆性等价于谱不含零，再由 Wiener 的 Tauber 定理得到逆元的系数可和性。]

由此可得零自由元素的 Bohr–Wiener–Lévy 分解 $a = e^(i m theta) e^w$，其中 $m in bb(Z)$ 为绕数而 $w in ell^1(bb(Z))$；以及 Wiener–Lévy 定理：若 $h$ 在 $f$ 的值域的邻域上全纯，则 $h$ 与 $f$ 的复合仍属于 Wiener 代数。连续群的情形与之平行：$L^1(E)$ 的非零特征标恰为 Fourier 变换在各频率处的取值，因此存在 $g in L^1(E)$ 使 $g + f * g = f$，当且仅当 $1 + hat(f)(xi) != 0$ 对一切 $xi in E$ 成立。$L^1(bb(R))$ 的 Tauber 唯一性定理则说，若 $K in L^1(bb(R))$ 的 Fourier 变换光滑且处处不为零，则 $K$ 的平移在 $L^1(bb(R))$ 中张成稠密子空间，从而与 $K$ 的卷积为零的本质有界函数必为零。与之呼应，Rudin 的零指数型定理断言：若整函数 $F$ 对每个 $epsilon > 0$ 满足 $abs(F(z)) <= gamma (1 + norm(z))^N e^(epsilon norm("Im" z))$，则 $F$ 是多项式。

最后考虑欧氏空间中的投影与 X 射线变换。

#theorem[X 射线变换的单射性][
  设 $E$ 为实内积空间，其维数至少为 $2$，$g in L^1(E)$。若对每个单位向量 $omega$ 与每个紧支连续函数 $psi$ 都有
  $ integral_E psi(P_omega x) g(x) dif x = 0 $，
  其中 $P_omega x = x - chevron.l x, omega chevron.r omega$ 是到 $omega^perp$ 的正交投影，则 $g = 0$ 几乎处处。
]
#proof[Fubini 定理把投影积分写成 $omega^perp$ 上的积分，其被积函数是 $g$ 沿直线 $y + bb(R) omega$ 的积分，即 X 射线变换，故后者几乎处处为零；Fourier 切片定理再把它换成 $hat(g)$ 在垂直于 $omega$ 的频率上消失，取足够多的方向即得 $g = 0$。]

其余方向的结果包括：de la Vallée Poussin 核的一致 $L^1$ 界与 Hölder 空间上的 Fejér–Jackson 逼近估计；实指数 Müntz–Szász 定理中条件 $sum_(omega != 0) abs(omega)^(-1) = infinity$ 的必要性；加权 Fourier 空间的再生核公式与核插值的最优性；以及圆周上等距点配置对周期 Gaussian 能量的普遍最优性。
