== 分数阶热演化与分数阶 p-拉普拉斯算子

设 $m in bb(N)$，$alpha > 0$，$t > 0$。分数阶热半群 $e^(-t (-Delta)^alpha)$ 在 $bb(R)^m$ 上的 Fourier 乘子 $xi mapsto e^(-t (2 pi norm(xi))^(2 alpha))$ 可积，其逆变换给出热核。

#definition[分数阶热核与 Fujita 指数][
  分数阶热核为
  $ G_alpha(t, x) = "Re" integral_(bb(R)^m) e^(2 pi i lr(chevron.l x, xi chevron.r)) e^(-t (2 pi norm(xi))^(2 alpha)) dif xi , $
  半群作用由空间卷积给出：$ (e^(-t (-Delta)^alpha) u)(x) = integral_(bb(R)^m) G_alpha(t, x - y) u(y) dif y $。
  半线性分数阶热方程的临界指数定义为 $ p_F(m, alpha) = 1 + frac(2 alpha, m) $。
]

#theorem[色散估计与 Fujita 二分][
  热核满足自相似律 $ G_alpha(t, x) = t^(-m / (2 alpha)) G_alpha(1, t^(-1 / (2 alpha)) x) $，关于 $x$ 为偶函数，且 $G_alpha(t, 0) > 0$。因此对可积的 $u$，
  $ abs((e^(-t (-Delta)^alpha) u)(x)) <= G_alpha(1, 0) t^(-m / (2 alpha)) integral_(bb(R)^m) abs(u(y)) dif y . $
  当 $alpha = 1$ 时热核退化为经典 Gauss 核。若 $p > p_F(m, alpha)$，则 $(1 + s)^(-(p - 1) m / (2 alpha))$ 在 $(0, infinity)$ 上可积，抽象空间上的小初值温和解整体存在；若 $1 < p < p_F(m, alpha)$，或在 $p = p_F(m, alpha)$ 时初值超过锐阈值，则相应的非负连续解不可能在整个区间上存在。
]
#proof[
  在 Fourier 积分中作代换 $xi mapsto t^(-1 / (2 alpha)) xi$ 即得自相似律与逐点界。Fujita 阈值的二分归结为幂函数在无穷远处的可积性；爆破部分把 Sugitani 型积分不等式迭代到与初值矛盾。
]

一维算子 $s - upright(d)^2 / upright(d) x^2$（$s > 0$）在全直线上的 Green 核为 $frac(e^(-sqrt(s) abs(x - y)), 2 sqrt(s))$，其总质量为 $s^(-1)$；周期、Dirichlet 与 Neumann 边界下的核同样有显式表达，质量分别等于、不超过、等于 $s^(-1)$。把该核代入 Kato–Balakrishnan 预解式积分并用 Fubini 定理，得到归一化常数 $c_(1, alpha) = frac(sin(pi alpha), pi) Gamma(2 alpha + 1)$ 与恒等式
$ frac(sin(pi alpha), pi) integral_0^infinity s^(alpha - 1) s K_s(z) dif s = c_(1, alpha) abs(z)^(-(1 + 2 alpha)) , $
其中 $K_s$ 为全直线 Green 核。在抽象 Banach 空间上，Kato 负幂 $frac(sin(pi alpha), pi) integral_0^infinity s^(-alpha) R(s) u dif s$ 与 Balakrishnan 正幂给出预解族的分数幂；$alpha = 1 / 2$ 时标量核积分化为 $(lambda + sqrt(kappa))^(-1)$，闭凸锥在 Kato 幂与相应预解式下保持不变。

#theorem[半拉普拉斯的求值与切片降维][
  记 $ cal(A) u(x) = integral_0^infinity frac(u(x + t) + u(x - t) - 2 u(x), t^2) dif t $。则 $cal(A) u = - pi (-Delta)^(1 / 2) u$，且对 $alpha > 0$ 及
  $ u(x) = "arctan"(x / alpha), quad v(x) = frac(alpha^2, alpha^2 + x^2) $
  有
  $ cal(A) u(x) = - frac(pi x, alpha^2 + x^2), quad cal(A) v(x) = frac(pi alpha (x^2 - alpha^2), (alpha^2 + x^2)^2) . $
  若把一维函数 $g$ 按 $x mapsto g(x_1)$ 延拓到 $bb(R)^2$，则二维半拉普拉斯算子在该切片上等于 $2 cal(A) g(x_1)$。
]
#proof[
  第一个等式由 Kato–Balakrishnan 公式在 $alpha = 1 / 2$ 时 $c_(1, 1 / 2) = pi^(-1)$ 得出；两处求值由直接积分得到；降维等式只需先对竖直纤维积分 $integral_(bb(R)) (a^2 + t^2)^(-3 / 2) dif t = 2 / a^2$。
]

半拉普拉斯热方程 $partial_t u + (-Delta)^(1 / 2) u = 0$ 在带状区域 $bb(R) times (0, T)$ 上有 Poisson–Radon 表示，即 Cauchy–Poisson 核 $K_t (x - y)$ 关于测度 $mu$ 的积分。只要 $(1 + y^2)^(-1)$ 关于 $mu$ 可积，该积分就是古典解；反之，若两个局部有限 Borel 测度的 Poisson–Radon 积分在带状区域上相同，则两测度相等。

设 $X$ 为实 Banach 空间，$S$ 为其上的强连续半群。半线性问题 $u' = A u + F(u)$、$u(0) = u_0$ 的温和解，是指在 $[0, T]$ 上连续并满足
$ u(t) = S(t) u_0 + integral_0^t S(t - s) F(u(s)) dif s $
的函数。

#theorem[温和解的适定性与爆破准则][
  若 $norm(S(t)) <= M e^(omega t)$（$M > 0$，$omega >= 0$）且 $F$ 局部 Lipschitz，则存在局部温和解，且在共同存在区间上唯一。
  若正函数 $I$ 满足 $I I'' - (1 + alpha_0) (I')^2 >= 0$ 且 $I'(0) > 0$，则 $T < I(0) / (alpha_0 I'(0))$；在 Hilbert 空间中，负能量 virial 条件同样排除整体解。
  对线性非自治的 Duhamel 方程，闭凸锥在演化下保持不变。
]
#proof[
  存在性用压缩映射原理作用在 Duhamel 算子上，唯一性由局部 Lipschitz 条件与 Grönwall 型估计得到。爆破部分先用 $I^(-alpha_0)$ 的凹性得到切线上界，再与 Kaplan 特征函数方法给出的一维超线性常微分不等式比较；锥不变性由闭凸锥对 Bochner 积分封闭得到。
]

右侧 Riemann–Liouville 积分 $I_(b^-)^alpha f(x) = integral_x^b frac((t - x)^(alpha - 1), Gamma(alpha)) f(t) dif t$ 通过时间反转与左侧积分相联系；右侧分数阶导数与 Caputo 导数分别定义为 $I_(b^-)^(1 - alpha) f$ 的负导数与 $-I_(b^-)^(1 - alpha) f'$。因果 Young 卷积不等式保证它在 $L^p(0, T; E)$ 上有界。

#proposition[右侧分数阶演算的半群律与对偶性][
  设 $0 < alpha < 1$。分数阶积分在 $C([a, b], E)$ 上满足半群律，在 $L^2(0, T; E)$ 上几乎处处满足半群律，并且是单射。若 $H$ 为实内积空间，则左右两侧的分数阶积分在 $L^2(0, T; H)$ 中互为伴随；对 $C^1([0, T], H)$ 中的函数，Caputo 导数满足分部积分公式。
]
#proof[
  半群律由卷积的结合律与 Beta–Gamma 恒等式得到，时间反转把右侧情形化为左侧情形；对偶性与分部积分公式是 Fubini 定理的直接推论。
]

设 $E$ 为 $n$ 维实内积空间，$1 < p < infinity$，$0 < s < 1$。分数阶 $(s, p)$ 差商为 $frac(u(x) - u(y), norm(x - y)^((n + p s) / p))$，其 $L^p(E times E)$ 范数就是 Gagliardo 半范数。逐点主值意义下的分数阶 $p$-拉普拉斯算子在局部 $C^(1,1)$ 且属于加权尾空间的函数上存在，并对等距变换不变、对常数恒为零；超平面反射给出移动平面法所需的核比较。$W^(s,p)(E)$ 的范数对平移连续，光滑紧支乘子与磨光保持 $W^(s,p)$；在有界光滑区域上，$C_c^infinity(Omega)$ 在 $W_0^(s,p)(Omega)$ 中稠密，且可同时保持 $L^infinity$ 界。

#theorem[分数阶 p-拉普拉斯方程的弱解与重整化解][
  设 $Omega subset E$ 有界。对 $f in L^infinity(Omega)$，存在 $W_0^(s,p)(Omega)$ 中的弱解；比较原理与几乎处处唯一性成立，且 $f >= 0$ 时 $u >= 0$。对称截断满足 $ lr([T_k u])_(W^(s,p)(E))^p <= k integral_Omega abs(f(x)) dif x $，弱解同时是相应能量的极小点。
  在有界光滑区域上，对 $0 <= f in L^1(Omega)$ 存在非负的重整化解，其各阶截断满足同一能量界。
]
#proof[
  存在性由 Gagliardo 范数的弱下半连续性与有界数据的逼近得到；比较原理取正部为检验函数并用逐点 Young 凸性不等式。重整化解由弱解的单调逼近序列取极限得到，截断能量界在这一极限下保持。
]
