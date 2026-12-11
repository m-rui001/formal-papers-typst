#import "/paper/lib/preamble.typ": *
#let unit-label = "分析学"
#set document(title: "分析学（5/10）——Analysis", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[分析学（5/10）]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Analysis]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[60 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 径向椭圆权、非线性位势与正则化方程的内部正则性

#definition[径向椭圆权][
设 $mu$ 是 $[0, infinity)$ 上的光滑正函数，存在常数 $0 < c_0 <= c_1$ 与 $theta_0 < 1$、$theta_1 > 0$，使得对一切 $s >= 0$ 有
$ c_0 <= mu(s) <= c_1 $，且
$ - theta_0 <= frac(2 s mu'(s), mu(s)) <= theta_1 $。
]

由权 $mu$ 构造势能密度、通量场与缩放梯度映射：
$ F(xi) = frac(1, 2) integral_0^(norm(xi)^2) mu(s) dif s $，
$ A(xi) = mu(norm(xi)^2) xi $，
$ V(xi) = sqrt(mu(norm(xi)^2)) xi $。
通量场在 $xi$ 处的导数为
$ D A(xi) = mu(norm(xi)^2) "id" + 2 mu'(norm(xi)^2) xi xi^T $，
其中第二项是秩一算子 $eta mapsto 2 mu'(norm(xi)^2) lr(chevron.l xi, eta chevron.r) xi$。条件 $theta_0 < 1$ 保证 $D A$ 一致椭圆。

#definition[Hedberg–Wolff 位势][
设 $X$ 为伪度量空间，$nu$ 为其上的测度，$alpha, p, s in bb(R)$ 且 $p > 1$。置
$ w(x, r) = frac(lr([ nu(B(x, r)) r^(alpha p - s) ])^(1/(p - 1)), r) $。
连续位势、$R$-截断位势与二进级数分别定义为
$ cal(W)_(alpha, p, s)(x) = integral_0^infinity w(x, r) dif r $，
$ cal(W)_(alpha, p, s)^R (x) = integral_0^R w(x, r) dif r $，
$ cal(W)_(alpha, p, s)^"dyad" (x) = sum_(k in bb(Z)) lr([ nu(B(x, 2^k)) 2^(k (alpha p - s)) ])^(1/(p - 1)) $。
]

#theorem[二进比较与 $p = 2$ 时的线性退化][
若 $1 < p$ 且 $alpha p <= s$，则存在只依赖 $alpha, p, s$ 的常数 $c_1, c_2 > 0$，使得
$ c_1 cal(W)_(alpha, p, s)^"dyad" (x) <= cal(W)_(alpha, p, s)(x) <= c_2 cal(W)_(alpha, p, s)^"dyad" (x) $。
若 $p = 2$ 且 $s = 2 alpha + gamma$、$gamma > 0$，则连续位势与同一测度的线性 Riesz 位势相等。
]

#proof[被积函数在每个二进区间上单调，故积分与二进级数可逐区间比较，常数可显式写出。$p = 2$ 时被积函数关于半径的幂次可分解，交换积分次序即把非线性位势化为线性位势。]

零测度的连续位势恒为零；位势对测度单调，并对测度的数乘具有 $1/(p-1)$ 次齐次性；沿趋于无穷的递增截断半径，截断位势单调收敛到连续位势。对点质量 $delta_(x_0)$，连续位势在极点处为无穷，而当 $alpha p < s$ 时在 $x != x_0$ 处有精确的径向公式，截断位势在 $R <= d(x, x_0)$ 时为零。若局部成立上 Ahlfors 衰减 $nu(B(x, r)) <= M r^sigma$ 且 $sigma > s - alpha p$，则截断位势有限；再加上 $alpha p < s$ 与有限总质量即可得到全局有限。条件 $alpha p < s$ 不可减弱：在 $bb(R)^3$ 上取限制在单位球上的体积测度，临界指数 $(alpha, p, s) = (1, 3, 3)$ 时全局位势仍为无穷。

为应用这些位势估计，需要一套测试函数演算。欧氏球的体积关于半径有精确的径向缩放，且存在支撑严格位于 $B(x_0, R)$ 内、在闭球 $overline(B)(x_0, r)$ 上等于 $1$ 的光滑径向截断 $eta$，其梯度满足 $norm(nabla eta) <= c / (R - r)$。弱 Dirichlet 梯度类对数乘、加法、与满足 $Phi(0) = 0$ 且 $abs(Phi') <= L$ 的 $C^1$ 函数复合、以及与有界且梯度有界的 $C^1$ 函数相乘都封闭；$C_c^1(Omega)$ 中的函数本身属于该类，而由 $C_c^1$ 逼近所得的极限自动给出对每个测试函数的分部积分。弱梯度在每个水平集上几乎处处为零，并可在任意开子集上限制为 $W^(1,p)$ 函数。对 $1 < p <= N$，记
$ kappa(N, p) = frac(2 N, 2 N - p) in (1, 2] $；
由上述演算得到尺度不变的球 Sobolev 不等式：存在只依赖 $N, p$ 的常数 $C$，使支撑在 $B(x_0, r)$ 内的 $w$ 满足
$ norm(w)_(L^(kappa p)(B(x_0, r))) <= C r norm(nabla w)_(L^p(B(x_0, r))) $。
该不等式对局部化乘积 $eta w$ 同样成立，无需球包含于定义域。

#lemma[容量弥散测度下的消去][
设 $1 <= p$，$Omega$ 为开集，$nu$ 为 $Omega$ 上有限的 $p$-容量弥散测度。若 $w$ 在 $Omega$ 上有弱 Dirichlet 梯度 $g_w$ 且 $g_w = 0$ 几乎处处，则 $w = 0$ 在 $nu$-几乎处处意义下成立；若可测集 $E subset Omega$ 在高度 $c > 0$ 上被梯度 $L^p(Omega)$ 范数任意小的 $W_0^(1,p)(Omega)$ 函数 $nu$-几乎处处控制，则 $nu(E) = 0$。
]

#proof[以梯度范数任意小的截断函数作测试函数并取极限。]

借助这条引理，有界开集上非负重整化 $p$-Laplace 解的容量消失性质与方程恒等式可以合并为一组结构条件，其中 $1 < p <= N$ 且边值测度有限。

#theorem[正则化径向椭圆方程的内部 $C^2$ 正则性][
设 $mu$ 为径向椭圆权，$Omega subset bb(R)^(n+1)$ 为开集。若 $h in W^(1,2)(Omega)$ 是方程
$ - op("div")(A(nabla h)) = 0 $
的弱解，则 $h in C^2(Omega)$。
]

#proof[先用 Nirenberg 差商估计得到局部 $H^2$ 界，再由 Sobolev 嵌入得到局部 $C^(1, beta)$ 正则性；代入方程并利用 $D A$ 的光滑性与一致椭圆即可提升到 $C^2$。]

对经典 $C^2$ 解还可得到尺度不变的定量估计。归一化线性化系数矩阵 $mu(norm(xi)^2)^(-1) D A(xi)$ 的椭圆常数为 $1 - theta_0$ 与 $1 + theta_1$，与全局界 $c_0, c_1$ 无关；加权 Hessian 密度
$ 2 sum_j lr(chevron.l D(nabla h) b_j, D A(nabla h)(D(nabla h) b_j) chevron.r) $
非负。以它为测试量作 Moser 迭代，给出只依赖维数与 $(theta_0, theta_1)$ 的内部梯度界，并在水平集上给出相应的择一估计。另一方面，通量差可线性化为割线平均矩阵
$ bar(A)(xi_0, xi) = integral_0^1 D A(xi_0 + t (xi - xi_0)) dif t $
作用的结果，即 $A(xi) - A(xi_0) = bar(A)(xi_0, xi)(xi - xi_0)$；沿割线的椭圆性给出 Meyers 型高阶可积性。

#theorem[梯度过剩的尺度不变衰减][
设 $h$ 是方程 $- op("div")(A(nabla h)) = 0$ 的 $C^2$ 解，结构常数 $(theta_0, theta_1, C_2)$ 一致有界。则 $nabla h$ 的 Campanato $L^2$ 过剩按尺度不变的方式衰减。
]

#proof[若冻结点满足 $c_0 M <= norm(xi_0) <= M$ 且球上的 $L^2$ 过剩不超过 $eta_B M^2$，则冻结系数方程结合割线线性化与高阶可积性给出一步衰减；其余情形由 Moser 梯度界控制。两种情形交替迭代即得所需衰减。]

按 Campanato 判据，这样的过剩衰减给出梯度的局部 Hölder 连续性。

== k-Hessian 算子、p-Laplace 方程与无穷 Laplace 特征值

设 $R$ 为交换环，$A$ 为 $N times N$ 矩阵。$A$ 的第 $k$ 个初等对称多项式 $S_k(A)$ 由生成恒等式 $op("det")(I + s A) = sum_(j=0)^N S_j(A) s^j$ 唯一确定；当 $A$ 为实对称矩阵时，它是 $A$ 的特征值的第 $k$ 个初等对称函数。递推定义 Newton 张量 $T_0(A) = I$、$T_(m+1)(A) = S_(m+1)(A) I - T_m(A) A$，则 $sum_(m=0)^(N-1) s^m T_m(A)$ 是 $I + s A$ 的伴随矩阵，$S_(m+1)$ 在 $A$ 处的导数为 $B arrow.r.bar op("tr")(T_m(A) B)$，并有 Euler 恒等式 $op("tr")(T_m(A) A) = (m + 1) S_(m+1)(A)$。此外还有 Newton 与 Maclaurin 不等式。

#definition[$k$-Hessian 算子与 Gårding 锥][设 $Omega subset.eq bb(R)^N$ 为开集。对 $u in C^2(Omega)$，定义 $F_k[u](x) = S_k(D^2 u(x))$。开 Gårding 锥 $Gamma_k$ 由满足 $S_j(A) > 0$（$1 <= j <= k$）的实对称矩阵 $A$ 组成，其闭包 $overline(Gamma)_k$ 由满足 $S_j(A) >= 0$ 的实对称矩阵组成。]

Gårding 双曲性给出锥的几何性质。

#theorem[Gårding 双曲性与凹性][设 $1 <= k <= N$。若 $A in Gamma_k$ 而 $B$ 为实对称矩阵，则多项式 $t arrow.r.bar S_k(t A + B)$ 在 $bb(R)$ 上完全分裂；若还有 $B in Gamma_k$，则它的所有根均为负。因此 $Gamma_k$ 与 $overline(Gamma)_k$ 对加法与非负数乘封闭，且对 $A, B in overline(Gamma)_k$ 有
$ S_k(A)^(1/k) + S_k(B)^(1/k) <= S_k(A + B)^(1/k) , $
即 $S_k^(1/k)$ 在 $overline(Gamma)_k$ 上超可加且凹。]
#proof[双曲性由 $S_k$ 的连续性以及 $t arrow.r.bar S_k(t I + X)$ 对实对称 $X$ 的完全分裂经逼近得到，根的符号再由 $B$ 趋于零时的连续性确定。超可加性与凹性是双曲多项式的标准推论，其线性化形式则由 Newton 张量的正定性给出。]

对 $C^3$ 函数 $u$，$T_m(D^2 u)$ 的每一行都是无散向量场，由此得到一阶与二阶分部积分恒等式，特别地 $j integral_D eta S_j(D^2 u) dif x = integral_D u op("tr")(T_(j-1)(D^2 u) D^2 eta) dif x$。把它与显式径向截断的二阶导数估计相结合，在超临界情形 $2k > N$ 下可得到光滑 $k$-Hessian 算子的 Wolff 位势上界。另一方面，欧氏球上的非负 $C^2$ 上解满足 Krylov–Safonov 弱 Harnack 不等式，其证明是二进立方体上的幂次衰减与分层积分；中心二阶差商的平均值表示给出纯方向二阶导数情形下的极限形式。一致 $C^(2,alpha)$ 有界的 $C^2$ 函数列可由对角 Arzelà–Ascoli 抽取在紧集上连同导数一致收敛的子列。

在黏性框架下，$u$ 称为 $Omega$ 上的 $k$-下调和函数，如果它在 $Omega$ 上取有限值、上半连续，并且对每个相对紧开子域 $D$ 及 $v in C^2(D) inter C(overline(D))$，只要 $v$ 在 $D$ 内 $k$-调和且在 $partial D$ 上不小于 $u$，就有 $v >= u$ 于 $D$。不恒为 $-infinity$ 的 $k$-下调和函数构成锥 $Phi^k(Omega)$，它对递减序列的逐点下确界以及递增序列的负上确界封闭。Trudinger–Wang 测度算子把每个 $u in Phi^k(Omega)$ 映为局部有限 Borel 测度，并在 $C^2$ 函数上与经典算子一致；在一致 $(k-1)$-凸的 $C^2$ 区域上可定义带零 Dirichlet 迹的弱解。

#lemma[向量 $p$-Laplace 非线性与 Tartar–Lindqvist 不等式][设 $E$ 为实内积空间，$1 < p$，$J_p(xi) = norm(xi)^(p-2) xi$。函数 $xi arrow.r.bar norm(xi)^p / p$ 严格凸，$J_p$ 是它的梯度，故 $J_p$ 严格单调，且 $norm(J_p(xi)) = norm(xi)^(p-1)$。当 $2 <= p$ 时
$ 2^(1-p) norm(xi - eta)^p <= lr(chevron.l J_p(xi) - J_p(eta), xi - eta chevron.r) ; $
当 $1 < p <= 2$ 时成立以 $(p-1)(norm(xi) + norm(eta))^(p-2) norm(xi - eta)^2$ 为下界的奇异估计及其 Hölder 形式变体。]
#proof[前两条由 $norm(xi)^p / p$ 的二阶导数的正定性得到。Tartar–Lindqvist 型估计则由极化恒等式与标量情形的相应不等式推出。]

设 $Omega$ 为开集，$1 < p < infinity$。记 $A_p(u, v) = integral_Omega lr(chevron.l J_p(nabla u), nabla v chevron.r) dif x$，则 $abs(A_p(u, v)) <= norm(nabla u)_(L^p)^(p-1) norm(nabla v)_(L^p)$，$p$-Dirichlet 能量 $E_p(u) = norm(nabla u)_(L^p)^p / p$ 沿方向 $w$ 的 Gâteaux 导数为 $A_p(u, w)$，并且 $A_p(u, u - v) - A_p(v, u - v) >= 0$，等号当且仅当 $nabla u = nabla v$。弱解、上解、下解分别由对几乎处处非负的 $phi in W_0^(1,p)(Omega)$ 成立的 $A_p(u, phi) = ell(phi)$ 及其单侧不等式定义。

#theorem[$p$-Dirichlet 问题的存在唯一性与弱比较原理][设 $1 < p < infinity$，且 $W_0^(1,p)(Omega)$ 上成立 Poincaré 不等式 $norm(u)_(L^p) <= C_P norm(nabla u)_(L^p)$。则对任意 $g in W^(1,p)(Omega)$ 与 $ell in (W_0^(1,p)(Omega))^*$，问题 $-Delta_p u = ell$、$u - g in W_0^(1,p)(Omega)$ 存在唯一弱解；若 $u$ 为弱下解、$w$ 为弱上解且 $(u - w)^+ in W_0^(1,p)(Omega)$，则 $u <= w$ 几乎处处成立。]
#proof[泛函 $v arrow.r.bar E_p(v) - ell(v - g)$ 在闭的仿射 Dirichlet 类上连续且强制，由直接方法取极小元，一阶变分即给出 Euler–Lagrange 刻画。唯一性与比较原理由 $J_p$ 的严格单调性得到。]

经典 $p$-Laplace 算子可写成 $Delta_p phi = norm(nabla phi)^(p-2) Delta phi + (p - 2) norm(nabla phi)^(p-4) Delta_infinity phi$，其中 $Delta_infinity phi = lr(chevron.l D^2 phi nabla phi, nabla phi chevron.r)$；当 $nabla phi != 0$ 时，$Delta_p phi / ((p - 2) norm(nabla phi)^(p-2))$ 随 $p -> infinity$ 趋于 $Delta_infinity phi / norm(nabla phi)^2$。

#theorem[弱解与黏性解的等价及比较原理][设 $2 < p < infinity$。若 $u in W^(1,p)(Omega)$ 是 $-Delta_p u = g(u)$ 的弱上解，具有连续代表 $u_c$，且 $g$ 连续，则 $u_c$ 是同一方程的黏性上解；下解的情形取负得到。又若 $Omega$ 有界，$f$ 在 $overline(Omega)$ 上连续，$u$、$v$ 分别是 $Delta_p u = f$ 的有界连续黏性下解与上解，且在 $partial Omega$ 上 $u <= v$，则在 $Omega$ 内 $u <= v$；特别地连续黏性 Dirichlet 解唯一。]
#proof[当 $p > 2$ 时 $J_p(nabla phi)$ 对 $C^2$ 试验函数 $phi$ 是 $C^1$ 的，其散度等于经典 $Delta_p phi$，分部积分把弱上解不等式转为试验函数不等式。比较原理由二阶上半射的刻画与算子的 Loewner 单调性得到。]

第一变分 $(p, q)$-特征值定义为 $Lambda_(p,q)(Omega) = op("inf") lr(\{ integral_Omega norm(nabla u)^p dif x | u in W_0^(1,p)(Omega), norm(u)_(L^q) = 1 \})$，并记 $lambda_(1,p)(Omega) = Lambda_(p,p)(Omega)$。在超临界情形 $p > op("dim") E$ 下，$W_0^(1,p)$ 中的函数具有连续代表并满足 $p$-一致的 Morrey 估计与 $L^infinity$ 界，故梯度范数一致有界的序列当 $p_k -> infinity$ 时有 Lipschitz 极限。

#theorem[$(p, q)$-特征值向无穷特征值的收敛][设 $Omega$ 为非平凡有限维实内积空间中的有界非空开集，$R(Omega) = op("sup")_(x in Omega) op("dist")(x, partial Omega)$ 为其内半径。则当 $p, q -> infinity$ 时
$ Lambda_(p,q)(Omega)^(1/p) -> R(Omega)^(-1) = lambda_(1,infinity)(Omega) . $]
#proof[上界取边界距离函数 $delta_Omega$ 为检验函数并利用 $norm(nabla delta_Omega) <= 1$。下界由范数与梯度的序列弱下半连续性以及指数降低映射得到。]

相应地，沿 $q_k / p_k -> ell > 0$ 的非负归一化 $(p_k, q_k)$-特征函数列，其黏性极限满足次线性无穷特征值方程 $op("min") lr(\{ -Delta_infinity u, norm(nabla u) - lambda u^ell \}) = 0$。当 $0 < ell < 1$ 时该方程有比较原理与唯一性；解 $v_ell$ 关于 $ell$ 递减，$hat(v) = op("inf")_(ell in (0,1)) v_ell$ 是 $ell = 1$ 时的极大解，而当脊集含于最大距离集时 $R(Omega)^(-1) delta_Omega$ 是精确解。分数阶方面，主值意义下的 $(-Delta)_p^s$ 可由球面与球上的方向矩恒等式 $integral_(partial B_1) abs(lr(chevron.l v, u chevron.r))^alpha dif sigma(u) = mu_alpha norm(v)^alpha$ 给出渐近均值展开，$p = 2$ 时回到经典分数 Laplace 算子。最后，紧区间 $[a, b]$ 上可赋予由 $bb(R)$ 拉回得到的平坦黎曼度量：坐标投影是局部等距，Laplace–Beltrami 算子化为 $h''$，体积测度的推前为 Lebesgue 测度，外法向导数在两端分别为 $-h'(a)$ 与 $h'(b)$。

== 重整化 $p$-拉普拉斯方程的容量分解与 Wolff 势条件

设 $Omega subset.eq bb(R)^N$，$p > 0$。重整化解理论建立在两类截断对象之上：关于 $Omega$ 的本质下极限正则化，以及对称截断。

#definition[本质下极限与对称截断][
设 $u : bb(R)^N -> [-infinity, infinity]$，$x in bb(R)^N$。定义
$ u^Omega(x) = sup lr(\{ a | exists r > 0, quad a <= u(y) " 对几乎处处的 " y in B_r(x) inter Omega \}) . $
若对每个 $x in Omega$ 都有 $u(x) = u^Omega(x)$，则称 $u$ 在 $Omega$ 上本质下半连续。对 $k >= 0$，对称截断定义为
$ T_k(t) = max(-k, min(k, t)), quad T_k(-infinity) = -k, quad T_k(infinity) = k . $
]

函数 $u^Omega$ 在 $bb(R)^N$ 上下半连续且 Borel 可测；当 $Omega$ 可测时，它关于 $u$ 逐点单调，在 Lebesgue 几乎处处相等下不变，并保持非负性。开集上的连续函数与常数函数都是本质下半连续的，而单点示性函数 $chi_(lr(\{x_0\}))$ 不是。截断 $T_k$ 单调、奇，满足 $abs(T_k(t)) <= k$，在 $[-k, k]$ 上为恒等映射，且整数高度的截断能分离扩张实数。

记 $"Cap"_p(E)$ 为 $E subset.eq Omega$ 的相对 Sobolev $p$-容量（取 Choquet 外容量）。

#definition[$p$-容量分解][
若对每个满足 $"Cap"_p(E) = 0$ 的可测集 $E subset.eq Omega$ 都有 $mu(E) = 0$，则称 Borel 测度 $mu$ 在 $Omega$ 上是 $p$-容量扩散的；若 $mu$ 由某个零容量可测集承载，则称它是 $p$-容量集中的。若 $f in L^1(Omega)$，$g in L^(p/(p-1))(Omega; bb(R)^N)$，且在 $Omega$ 上按分布意义有 $mu_0 = f - op("div") g$，则称 $mu_0$ 具有散度表示。非负容量分解是指
$ mu|_(Omega) = mu_0|_(Omega) + mu_s|_(Omega) , $
其中 $mu_0$ 有限、扩散并具有散度表示，$mu_s$ 有限且 $p$-容量集中。带号情形写成 $mu = (mu_0^+ - mu_0^-) + (mu_s^+ - mu_s^-)$，其中正负两部分互相奇异。
]

扩散性对零测度、可数和、密度加权与限制封闭。有界集上的 Lebesgue 测度是扩散的（由球上的 $p$-Poincaré 外容量不等式），但它不是单位球上的集中测度。

#theorem[容量分解的唯一性][
设 $p > 0$。非负 Borel 测度的任意两个容量分解在 $Omega$ 上给出相同的扩散部分与相同的奇异部分。把非负的 $L^1(Omega)$ 密度加到扩散部分上只改变 $mu_0$ 与 $f$，而不改变 $mu_s$ 与 $g$；非负容量分解可以自然地嵌入带号分解。
]
#proof[
零容量集上的取值分别决定了扩散部分与奇异部分，故二者由 $mu|_(Omega)$ 唯一确定；其余断言由定义直接验证。
]

#definition[重整化解][
给定带号容量分解，称 $u$ 是方程
$ -Delta_p u = (mu_0^+ - mu_0^-) + (mu_s^+ - mu_s^-) quad "于" Omega, quad u = 0 quad "于" partial Omega $
的重整化解（依 Dal Maso–Murat–Orsina–Prignet 的定义）。若 $mu$ 是非负 Borel 测度，称 $u$ 是 $-Delta_p u = mu$ 的重整化解，是指存在 $mu$ 的一个容量分解，使 $u$ 是相应的带号重整化解。
]

解的概念可以通过容量分解刻画：$mu$ 的任一重整化解对其每个有效容量分解都是带号重整化解。它在 $Omega$ 上相等的测度下不变；当 $Omega$ 有界可测、$N >= 1$、$p >= 1$ 时，它在 $p$-拟处处修改下不变。零函数是零测度的重整化解。

最后考虑与 Lane–Emden 方程相关的容量条件。典范 Fourier–Bessel 容量由实值 Schwartz 函数的 Bessel 势空间范数给出。

#definition[典范 Bessel 容量][
对 $alpha >= 0$、$s >= 1$ 与 $E subset.eq bb(R)^N$，令
$ "Cap"_(alpha, s)(E) = inf_(phi in cal(S)(bb(R)^N), thin phi >= 1 " 于 " E) norm(phi)_(L^(alpha, s)) . $
]

空集的 Bessel 容量为零，容量关于集合单调，每个紧集具有有限容量；当 $alpha >= 0$、$s > 1$ 时，集合的体积被其 Bessel 容量控制，这是 Mihlin–Hörmander 乘子定理的推论。对 $p >= 2$，截断 Wolff 势关于测度次可加（在标准公理下）。

#definition[Lane–Emden 条件][
设 $Omega$ 有界，$p > 1$，$q > p - 1$，$mu$ 为非负 Borel 测度。下列四条称为 Phuc–Verbitsky 条件：
+ 幂源可解性：存在 $epsilon > 0$ 与 $u$，使 $-Delta_p u = u^q dif x + epsilon mu$ 在 $Omega$ 中成立；
+ Bessel 容量控制：存在 $C_1 >= 0$，使对每个紧集 $E subset.eq Omega$ 有 $mu(E) <= C_1 "Cap"_(p, q/(q - p + 1))(E)$；
+ 局部 Wolff 检验：存在 $C_2 >= 0$，使每个球 $B_r(x_0)$ 上成立截断 Wolff 势的局部积分不等式；
+ 迭代 Wolff 条件：$cal(W)_(1, p)^(2 op("diam") Omega)[mu|_(Omega)]$ 的 $q$ 次幂在 $Omega$ 上可积，且几乎处处满足迭代自改进估计。
]

这四条各有等价的刻画。零测度在相应参数范围内满足全部条件；有上界密度 $f <= M$ 在 $1 < p$、$q > p - 1$ 时满足 Bessel 容量控制。反之，$bb(R)^3$ 中单位球上的单位 Dirac 质量在 $(p, q) = (2, 4)$ 时不满足局部 Wolff 检验，而无限点质量 $(+infinity) dot delta_(x_0)$ 既不满足幂源可解性，也不满足 Bessel 容量控制。此外，当 $N >= 2$ 时，球 $B_R(0)$ 上的径向扭转函数 $x |-> max(0, R^2 - norm(x)^2)$ 满足无条件的双侧 $(1, 2)$-Wolff 估计。

== 赋范空间的结构与几何

设 $E$ 为实或复赋范空间。群 $G$ 在 $E$ 上的等距仿射作用 $alpha$ 由线性等距表示 $pi$ 与平移 $1$-上循环 $b(g) = alpha_g 0$ 决定，二者满足 $alpha_g v = pi(g) v + b(g)$ 与 $b(g h) = pi(g) b(h) + b(g)$。反之，任一线性等距表示及其上循环都唯一重组出一个等距仿射作用。

#definition[上循环与上边缘][设 $pi$ 为 $G$ 的线性等距表示。若映射 $b : G -> E$ 满足 $b(g h) = pi(g) b(h) + b(g)$，称 $b$ 为 $pi$ 的 $1$-上循环；若存在 $v in E$ 使 $b(g) = v - pi(g) v$ 对一切 $g$ 成立，称 $b$ 为上边缘。]

作用有全局不动点当且仅当其上循环为上边缘。称作用沿滤子 $l$ 度量真，若 $norm(alpha_g 0)$ 沿 $l$ 趋于无穷；这等价于每个范数水平集沿 $l$ 相对小（离散情形为有限，余紧情形为含于紧集），并在有界扰动、仿射共轭及上循环的非零数乘下不变。沿非平凡滤子真的作用没有不动点，而固定一点的子群必有限。在算子范数拓扑下，仿射等距群是平移群与线性等距群的拓扑半直积。

对子集 $s subset E$，记 $P_s(x)$ 为 $x$ 在 $s$ 中的最佳逼近全体。称 $s$ 近端，若每个 $P_s(x)$ 非空；称 $s$ 为 Chebyshev 集，若每个 $P_s(x)$ 恰含一点，此时记其唯一元为 $pi_s(x)$。

#theorem[最佳逼近的存在与唯一][自反空间中非空闭凸集近端；严格凸空间中凸集为 Chebyshev 集当且仅当它近端；特别地，自反严格凸空间的非空闭凸集是 Chebyshev 集。]
#proof[存在性由弱紧性得到，唯一性由严格凸性得到。]

Singer 的对偶刻画指出，对子空间 $M$ 与 $y_0 in M$，$y_0 in P_M(x)$ 当且仅当存在范数不超过 $1$、在 $M$ 上为零的连续线性泛函 $g$ 使 $g(x - y_0) = norm(x - y_0)$。Chebyshev 子空间的度量投影固定 $M$ 的点，对沿 $M$ 的平移与数乘等变，并且为线性映射当且仅当其度量核是线性子空间。紧 Chebyshev 集上的度量投影连续。

#theorem[范数可达性与自反性][可分 Banach 空间自反当且仅当每个连续线性泛函在闭单位球上达到范数；一般 Banach 空间自反当且仅当它的每个闭线性子空间近端。]
#proof[对非零泛函 $f$，$x$ 到 $op("ker") f$ 的距离为 $norm(f x) / norm(f)$，故其核近端当且仅当 $f$ 达到范数；再用 Simons 不等式取可数凸组合的边界点即可。]

二进泛函在 $c_0$ 的闭单位球上达不到范数，其核是闭超平面而不近端，故 $c_0$ 不自反。

在基理论中，界完备 Schauder 基的对偶基是收缩的，且空间拓扑同构于坐标泛函张成的闭包的对偶。基称为 Besselian，若每个向量的坐标序列平方可和；称为 Hilbertian，若每个平方可和标量序列都给出收敛的级数。Holub 对偶断言基为 Besselian 当且仅当其对偶基序列为 Hilbertian，二者同时成立时空间拓扑同构于 $ell^2$。任何两个基数相同的无限维 Banach 空间线性同构，而任何无限维赋范空间都含有 $(1, 4)$-有界双正交序列。

#theorem[闭值域分裂与 Mbekhta 分解][对 Banach 空间上的连续线性自同态 $A$，$A$ 的值域与核为拓扑补当且仅当 $A = S P$，其中 $S$ 可逆、$P$ 为连续幂等元且二者交换。]
#proof[必要性取 $P$ 为沿核到值域的投影并令 $S = A + (1 - P)$，可逆性由值域与核的闭性得到；充分性由交换性直接验证。]

若值域与核拓扑互补且 $norm(A^n)^(1/n) -> 0$，则 $A = 0$。Halperin 定理断言：若 $1 - T$ 的值域闭且 $T^n x$ 对每个 $x$ 收敛，则该值域与核拓扑互补，极限为相应的投影。数值半径 $w(T)$ 在复 Banach 空间上满足 Bohnenblust–Karlin 不等式 $norm(T) <= e w(T)$ 与 $norm(exp(z T)) <= exp(abs(z) w(T))$。Hermitian 算子由数值域全为实数定义，在复 Banach 空间上等价于对一切实数 $t$ 有 $norm(exp(i t T)) <= 1$，也等价于无穷小条件 $norm(1 + i t T) - 1 = o(t)$。当定义域自反时，紧算子空间的对偶单位球的实端点恰为秩一泛函。

#theorem[分数阶 Khintchine–Kahane 不等式][对任意 $0 < p$ 与实赋范空间中的有限族 $y_i$，Rademacher 矩满足 $kappa(p)^(-1) R_2(y) <= R_p(y) <= K_p R_2(y)$，常数仅依赖于 $p$；当 $0 < p <= 1$ 时左端常数可取 $2^((2 - p) / (2 p))$，且该指数最佳。]
#proof[先由 $L^1$–$L^2$ 估计与矩的对数凸性得到 $p <= 1$ 的情形，再用四阶矩的 Littlewood–Hölder 提升到一般 $p$。]

#theorem[Krivine 有限维块定理][对任意 $1 < p < infinity$、$m >= 1$、$C >= 1$ 与 $epsilon > 0$，存在 $n$ 使每个满足 $C^(-1) norm(a)_p <= nu(a) <= norm(a)_p$ 的 $bb(R)^n$ 上的范数都含有有序块基，在其上 $nu$ 与 $ell_m^p$ 范数 $(1 + epsilon)$-等价。]
#proof[先取 Brunel–Sucheston 扩张模型，再用截断 Pareto 分布的精确矩恒等式构造 $1$-无条件块，$p$ 阶矩估计给出等价性；交替块论证处理一般的扩张范数。]

其余结果可概括如下。Blei 的 $(ell^1, ell^2)$ 混合范数不等式给出指数 $2 t / (t + 1)$ 下的张量估计，并在坐标基张量上取等。有限维 $ell_q$ 空间满足 $2$-一致光滑不等式，由此得到确定性贪心 Maurey 平均以 $d^(-1/2)$ 的速率逼近凸组合。复化保持紧性、本质范数与 Gelfand 谱半径不变，实数属于复化算子的谱当且仅当它属于原算子的谱，广义特征空间按实部与虚部分解。$L$-嵌入空间的典型像在双对偶中是 $L$-直和项，有限测度上的实 $L^1$ 空间均如此，而 $c_0$ 不是。Bourgain–Diestel 定理给出：不含 $ell^1$ 序列的 Banach 空间中，limited 集相对弱序列紧。最大投影常数满足 Kadec–Snobar 界 $lambda(r) <= sqrt(r)$，并由 Parseval 框架的变分公式刻画。

== 赋范空间的结构、延拓与几何

设 $E$ 为赋范空间，$P$ 为其上幂等的有界线性算子。若对每个 $x in E$ 都有 $norm(x) = norm(P x) + norm((1 - P) x)$，则称 $P$ 为 $L$-投影；若 $norm(x) = max(norm(P x), norm((1 - P) x))$，则称 $P$ 为 $M$-投影。二者的值域分别称为 $L$-直和项与 $M$-直和项。闭子空间 $Z$ 称为 $M$-理想，若其连续零化子 $Z^perp$ 是对偶空间中的 $L$-直和项。

#theorem[$M$-结构的基本性质][
  同一环作用下的两个 $M$-投影必交换，并构成布尔代数，其交、并与补分别由 $P Q$、$P + Q - P Q$ 与 $1 - P$ 给出；$L$-直和项总是闭的，且唯一地是某个 $L$-投影的值域。一个投影是 $M$-投影，当且仅当与它预复合的算子是对偶空间上的 $L$-投影。若 $E$ 严格凸，则其上的 $L$-投影只有 $0$ 与 $1$；在内积空间中，$M$-投影与 $L$-投影同样只能是 $0$ 与 $1$。
]
#proof[范数的可加性直接展开即得布尔代数的运算律；交换性由两个 $M$-投影之间的增长估计 $norm(n ((1 - P) Q P) x) <= norm(P x)$ 推出，严格凸情形则由范数的等号条件得到。]

二阶挠群 $bb(Z)_2 times bb(Z)_2$ 上存在不交换的两个 $M$-投影，故交换性不能推广到一般加法群。设 $Z$ 为 $M$-理想，则 $Y^*$ 分解为 $Z^*$ 与 $Z^perp$ 的范数可加直和，因而 $Z$ 上每个连续线性泛函有唯一的保范延拓；闭对偶单位球的极点恰由 $Z^*$ 的极点的延拓与 $Z^perp$ 的极点组成。每个 $M$-直和项都是 $M$-理想，线性等距同构保持并反映上述全部概念。在双对偶中，$(Z^perp)^perp$ 是 $M$-直和项，相应投影给出到 $Z$ 的距离；若 $Z$ 还是 $L_1$-预对偶，则可分空间到 $Y/Z$ 的有界算子有范数任意接近 $1$ 倍的线性提升。

#theorem[Neumann 展开的定量形式][
  设 $A$ 为几何级数可和的赋范环，$norm(x) < 1$。则 $1 + x$ 可逆，其逆为交错 Neumann 级数，且 $n$ 阶余项满足
  $ norm((1 + x)^(-1) - sum_(i < n) (-x)^i) <= norm(x)^n / (1 - norm(x)). $
]
#proof[级数的绝对收敛给出可逆性，余项的界由几何级数的尾部求和得到。]

一阶与二阶余项还满足精确恒等式，例如 $ (1 + x)^(-1) - (1 - x) = (1 + x)^(-1) x^2 $；当 $x_t -> 0$ 时，$n$ 阶余项是 $O(norm(x_t)^n)$。在 Banach 空间上，若 $norm(T) < 1$，则方程 $(1 + T) u = v$ 有唯一解，且 $norm(u) <= norm(v) / (1 - norm(T))$。若 $P_0 D_0 = 1$ 且 $norm(P_0 K) < 1$，则 $(1 + P_0 K)^(-1) P_0$ 是 $D_0 + K$ 的左逆，并给出强制性估计；两个尺度之间相容的嵌入使这一机制在高低正则性空间之间传递。

#theorem[Mankiewicz 延拓定理][
  设 $E$ 与 $F$ 为实赋范空间，不必完备。半径 $r > 0$ 的两个以原点为中心的闭球之间的满射等距映射保持原点，并唯一地延拓为 $E$ 与 $F$ 之间的满射实线性等距同构。
]
#proof[先证球心被保持，再由中点的保持推出实线性，最后用径向齐次性延拓到全空间。]

局部形式断言：若 $E$ 非空、开且连通，$f$ 在 $E$ 上保距且 $f(E)$ 开，则 $f$ 唯一延拓为满射实仿射等距同构；对内部非空的凸体同样成立。由球面出发的延拓由径向公式唯一确定，实线性延拓为复线性当且仅当它与乘以 $i$ 交换。满射性不可去，闭球间的保距嵌入可以移动球心。伪度量空间称为可塑的，若其上每个双射的非扩张自映射都是等距；全有界空间皆可塑，因而紧空间与有限维实赋范空间的闭球皆可塑，而实直线不是可塑的。

#theorem[Rosenthal 的 $ell^1$ 二分定理][
  设 $E$ 为实或复赋范空间，$(x_n)$ 为有界序列。则存在严格递增的子列，要么弱 Cauchy，要么是 $ell^1$-序列，即其闭线性张成与 $ell^1$ 拓扑线性同构。
]
#proof[有界序列的 $ell^1$ 性质可由有限和的下界刻画；核心是子集对序列的组合引理：任何一对子集序列都有子列或相互独立、或逐点收敛。]

同一引理给出有界函数序列的逐点 Cauchy 与布尔独立的二分。若 $E$ 不含 $ell^1$ 序列，则对偶空间中的有界序列有弱星收敛的凸块子列。Grothendieck 判据说：实 Banach 空间中范数有界集 $A$ 若对每个 $epsilon > 0$ 有弱紧集 $W$ 使 $A subset W + epsilon B$，则 $A$ 相对弱紧；$ell^infinity$ 中的尾指示函数族说明这一条件不能减弱。弱星 Szlenk 导数满足次乘法性。

#theorem[度量余型的两点下界][
  设 $cal(M)$ 为含两个不同点的伪度量空间。若它在维数 $n$、边长 $m$ 处具有常数 $Gamma$ 的度量余型 $q$，则 $m >= n^(1/q) / Gamma$。
]
#proof[把映射取成只取两个值的映射，离散环面上的二点位移便迫使边长与维数之间出现上述关系。]

度量余型 $q$ 的定义基于离散环面 $bb(Z)_m^n$ 上的三元移位，要求各坐标方向的二点位移所贡献的 $q$ 次幂距离之和，被 $Gamma^q n$ 乘以全体三元位移上的平均 $q$ 次幂距离所控制。尺度参数 $m_q(cal(M); n, Gamma)$ 满足同样的下界；单点空间的最优常数为 $0$，而 $ell^infinity(bb(N))$ 对任何 $q > 0$ 都没有有限度量余型。

其余方向包括数值值域与 Vidav–Lumer 厄米元、单位球面的极大凸子集及其对偶 $F^diamond = -F$、Myers 的 T-集、最佳逼近的极点刻画与强唯一性、上弱平行四边形不等式、投影常数的平方根下界、级数系数空间与 Schauder 基的等价判别，以及非阿基米德内积空间上的伴随与投影。

== 范数几何、绝对值与渐近凸性

设 $X$ 为实或复赋范空间，$X^*$ 为其连续对偶，$S_X$ 与 $B_X$ 分别表示单位球面与闭单位球。对 $x in X$，称 $ D(X,x) = lr(\{ x^* in S_(X^*) | x^*(x) = norm(x) \}) $ 为 $x$ 的赋范状态集。单位向量 $x in S_X$ 称为 $B_X$ 的顶点，若 $D(X,x)$ 分离 $X$ 的点；称为光滑点，若 $D(X,x)$ 只含一个元素；而 $B_X$ 的极点是指不能写成 $B_X$ 中两个不同点之中点的点。

#theorem[单位球几何][设 $X$ 为非平凡赋范空间。对每个 $x in X$，$D(X,x)$ 非空；当 $norm(x) != 0$ 时它还是实凸集；而 $D(X,0) = S_(X^*)$ 不是凸集，故该假设不可去掉。每个顶点都是 $B_X$ 的极点。线性等距同构保持赋范状态集、顶点、光滑点与极点。]

#proof[非空性是 Hahn–Banach 延拓的直接推论，凸性则由单位球面的凸性与取值的线性性得到；顶点的分离性迫使任何以它为中点的两个球内点都与它重合。]

以下设 $R$ 为交换半环，$v : R -> bb(R)$ 为实值绝对值。对 $0 < t <= 1$，凹幂 $x |-> v(x)^t$ 仍是绝对值，并保持非平凡性与非阿基米德性。

#theorem[绝对值的幂、Artin 刻画与 Ostrowski 分类][
1. 若 $v(1+1) = 2$，则 $x |-> v(x)^t$ 是绝对值当且仅当 $t <= 1$；特别地，在 $bb(Q)$ 上 $x |-> abs(x)^t$ 是绝对值当且仅当 $t <= 1$。
2. $v$ 非阿基米德，当且仅当对所有 $n in bb(N)$ 有 $v(n) <= 1$，也当且仅当 $v$ 在自然数上一致有界；在 $v(2) <= 1$ 时还有 $v(k) <= op("log")_2 k + 1$。
3. $bb(Q)$ 上每个非平凡绝对值恰好等价于唯一一个标准绝对值，即欧氏绝对值或某个 $p$-进绝对值；非阿基米德者唯一地写成 $x |-> abs(x)_p^t$，阿基米德者唯一地写成 $x |-> abs(x)^t$。
4. 域上等价的非平凡绝对值之间存在唯一的正指数 $c$ 使 $v^c = w$；等价性保持非阿基米德性与赋值子环。]

#proof[凹幂的次可加性来自 $t <= 1$ 时幂函数的次可加性，非阿基米德刻画则由二进制展开给出的对数界推出。分类先用自然数上的增长区分两种情形，再由素数上的取值确定唯一的标准代表与指数。]

非阿基米德绝对值与取值于 $bb(R)_(>=0)$ 的零反映赋值一一对应。其闭单位球是子环，开单位球是它的理想；在域上该子环是整闭的赋值子环与局部环。有限多个非平凡绝对值可同时逼近任意目标，并可使逼近元非零。

设 $E$ 为实赋范空间。渐近一致凸模 $overline(delta)_E (t)$ 与渐近中点一致凸模 $tilde(delta)_E (t)$ 都以 $t$ 为截断值，先对闭且余维有限的子空间取上确界，再对单位向量取下确界而得；前者对所有 $t > 0$ 为正时称 $E$ 渐近一致凸，后者对应渐近中点一致凸。称 $C subset E$ 弱可碎，若对每个 $epsilon > 0$ 存在弱开集 $U$ 使 $U inter C$ 非空、有界且直径不超过 $epsilon$；称 $E$ 具有点连续性质，若对每个非空有界闭集，恒等映射从弱拓扑到范数拓扑在某点连续。

#theorem[渐近凸性、点连续性质与 Daugavet 性质][
1. 对所有 $t >= 0$ 有 $overline(delta)_E (t) <= tilde(delta)_E (t)$，且两个模在线性等距同构下不变。
2. $E$ 渐近一致凸，当且仅当对每个 $epsilon > 0$ 存在 $delta > 0$，使闭单位球中范数接近 $1$ 的每个点都落在某个与单位球的交直径不超过 $epsilon$ 的相对弱开集中。
3. 实 Banach 空间具有点连续性质，当且仅当它的每个非空有界闭集弱可碎；该性质在连续线性同构下不变。
4. 渐近中点一致凸，等价于对每个 $epsilon > 0$ 存在 $delta > 0$，使闭单位球中每个 $epsilon$-蜘蛛的根 $x$ 满足 $norm(x) <= 1 - delta$；若每个 $epsilon$-蜘蛛的根都满足 $norm(x) <= 1 - frac(epsilon, 2)$，则 $tilde(delta)_E (t) >= frac(t, 2)$。
5. 非平凡实赋范空间若有 Daugavet 性质，则其闭单位球的每个非空相对弱开子集的范数直径为 $2$；它不具有点连续性质，不渐近一致凸，且必为无限维。]

#proof[蜘蛛根的分离条件给出模的线性下界，反向则由在中点处取两个渐近极端序列得到。相对弱开集的刻画是 Baire–Banach–Alaoglu 型论证的推论；Daugavet 性质与直径 2 的关系由秩一算子的范数等式与切片引理给出。]

最后设 $p$ 为实向量空间 $E$ 上的非对称范数，即非负、次可加、正齐次且分离的泛函。共轭范数 $p^*(x) = p(-x)$ 满足 $p^(**) = p$。前向开球 $lr(\{ y | p(y - x) < r \})$ 生成第一可数的拓扑，其收敛等价于 $p(u_n - x) -> 0$，且粗于对称化范数拓扑。对偶锥 $cal(D)(p)$ 由满足 $phi(x) <= C p(x)$（某个 $C >= 0$）的线性泛函组成，其范数为 $norm(phi)_p^* = op("sup") lr(\{ phi(x) | p(x) < 1 \})$。此时恒有 $phi(x) <= norm(phi)_p^* p(x)$，且
$ p(x) = op("sup") lr(\{ phi(x) | phi in cal(D)(p), norm(phi)_p^* <= 1 \}) $；
当 $p(x) > 0$ 时存在范数为 $1$ 的 $phi$ 使 $phi(x) = p(x)$。对 $f : E -> overline(bb(R))$，非对称 Fenchel 共轭 $f^*(phi) = op("sup")_(x in E) (phi(x) - f(x))$ 满足 $phi(x) - f(x) <= f^*(phi)$，二次共轭不超过 $f$，三次共轭回到 $f^*$，且其上镜图凸并在对偶锥的前向拓扑下下半连续。

设 $X$ 为完备赋范空间，$(tau_n)_(n in bb(N))$ 为非零向量序列。Grunblum 判别法断言，它是某个 Schauder 基的基向量序列，当且仅当其线性张成在 $X$ 中稠密，且存在 $b > 0$，使对任意 $n < m$ 与标量 $a_k$ 有
$ norm(sum_(k < n) a_k tau_k) <= b norm(sum_(k < m) a_k tau_k) $。
部分和的范数估计使初始投影一致有界，稠密张成则保证部分和逐点收敛到恒等算子，由此即得基。坐标映射是线性单射，并使 $X$ 成为 BK 空间与 AK 空间；坐标序列空间以部分和范数的极限为范数，它与 $X$ 线性等距同构。

== Banach 格：实心范数、抽象 M-范数与 L-范数

设 $E$ 为赋范格群。其范数称为实心的，若 $abs(x) <= abs(y)$ 蕴含 $norm(x) <= norm(y)$。实心性在有限乘积、坐标逐点作用的序列空间以及紧空间上取值于赋范格的连续函数空间上均成立；紧空间上的连续函数格在确界范数下是这类结构的基本例子。

#definition[抽象 M-范数与 L-范数][
设 $E$ 为半赋范格。若对一切非负元 $x$、$y$ 有
$ norm(x union.sq y) = op("max")(norm(x), norm(y)) , $
则称 $E$ 带有抽象 M-范数；若 $E$ 为半赋范偏序群，且对一切非负元 $x$、$y$ 有
$ norm(x + y) = norm(x) + norm(y) , $
则称 $E$ 带有抽象 L-范数。
]

实直线带有抽象 M-范数；抽象 M-范数对有限乘积与确界范数封闭，抽象 L-范数对有限 $ell^1$ 型乘积封闭。

#lemma[范数演算][
在实心赋范格群中，$0 <= x <= y$ 蕴含 $norm(x) <= norm(y)$，且当 $abs(x) inter.sq abs(y) = 0$ 时有 $norm(x + y) = norm(x - y)$。若范数是抽象 M-范数，则
$ norm(x) = op("max")(norm(x^+), norm(x^-)) ; $
若范数是抽象 L-范数，则非负元的有限和满足范数可加性，且 $0 <= x <= y$ 蕴含 $norm(y - x) = norm(y) - norm(x)$。实心集合的范数闭包仍是实心的。
]

#proof[
前两条由 $abs(x union.sq y) = abs(x) union.sq abs(y)$ 与实心性直接得到；抽象 L-范数的等式由 $y = x + (y - x)$ 的范数可加性相减得出。
]

序结构方面，称正锥是生成的，若每个元都是两个非负元之差；称正锥是正规的，若存在常数 $C > 0$，使 $0 <= x <= y$ 蕴含 $norm(x) <= C norm(y)$。格序群的正锥总是生成的，因为 $x = x^+ - x^-$；赋范空间中的正锥若有非空内部也是生成的。实心赋范格群的正锥是正规的，正规性等价于序区间的一致范数有界性。在有序赋范空间 $X$ 上，锥张成 $X_+ - X_+$ 可赋予分解范数
$ norm(u) = op("inf") lr(\{ norm(y) + norm(z) | 0 <= y, 0 <= z, u = y - z \}) , $
它在 $X$ 完备且正锥闭时仍是 Banach 空间，在正锥闭且生成时与 $X$ 连续线性同构。

#theorem[正线性映射的自动有界性][
设 $E$ 为实 Banach 格，$F$ 为赋范 Riesz 空间。则每个正线性映射 $T : E -> F$ 都满足
$ norm(T x) <= C norm(x) $
其中 $C >= 0$ 与 $x$ 无关，因而 $T$ 自动连续。
]

#proof[
在闭生成锥的实 Banach 空间中，由 Baire 纲论证可得常数 $c > 0$，使每个 $x$ 写成 $x = y - z$，其中 $y, z >= 0$ 且 $norm(y) + norm(z) <= c norm(x)$。正性给出 $abs(T x) <= T y + T z$，而 $F$ 的实心范数把序区间上的取值控制为线性增长，合并即得所需的常数。完备性不可省：有限支撑实序列空间在确界范数下不完备，而泛函 $u |-> sum_n n u_n$ 是正线性却无界。
]

序连续性刻画了格结构与范数拓扑的相容程度。设 $E$ 为实 Banach 格；称其范数序连续，若对每个以 $0$ 为下确界的非空向下有向集 $S$ 有 $op("inf") lr(\{ norm(x) | x in S \}) = 0$。称 $E$ 单调完备，若正锥中每个非空、向上有向且范数有界的集合都有上确界。

#theorem[序连续范数与 KB-空间][
实 Banach 格 $E$ 是 KB-空间，当且仅当它的范数序连续且它单调完备；此时每个范数有界的递增序列依范数收敛。反之，若 $E$ 的范数序连续但 $E$ 不是 KB-空间，则存在正锥中两两不交的序列，其范数一致地远离零而部分和的范数有界。
]

#proof[
充分性由序连续性把单调序列变成范数 Cauchy 列得到；必要性则通过逐次取分量构造不交序列，再由不交序列的部分和给出矛盾。
]

序连续性使序区间成为弱紧集：若 $E$ 的范数序连续，则每个序区间弱紧，因而弱序列紧，并且 $E$ 作为序理想嵌入其连续双对偶。对偶一侧，正线性泛函的 Riesz–Kantorovich 上确界使赋范 Riesz 空间的有序对偶成为带实心范数的 Banach 格，且该有序对偶是 Dedekind 完备的；闭生成锥对应正规的对偶锥，正规锥则对应生成的对偶锥，正的 Hahn–Banach 扩张由 Bauer–Namioka 判据给出。

#theorem[Kakutani 表示定理][
设 $X$ 为带序单位 $e$ 的完备实 AM-空间。则存在紧 Hausdorff 空间 $K$ 以及格同构的线性等距
$ X arrow.r.double.long C(K, bb(R)) , $
它把 $e$ 送到常值函数 $1$。对偶地，AM-空间的有序对偶是抽象 L-空间，而抽象 L-空间的有序对偶是带序单位的 AM-空间。
]

#proof[
取 $K$ 为满足 $phi(e) = 1$、$norm(phi) <= 1$ 的正弱星连续泛函全体，赋值映射给出线性等距；满射性由格运算的连续性与 Hahn–Banach 分离得到。对偶断言由 Riesz–Kantorovich 上确界的范数恒等式推出。
]

#corollary[典型空间][
对任意测度 $mu$ 与 $1 <= p < infinity$，$L^p(mu)$ 是 KB-空间；$c_0$ 的范数序连续却不是 KB-空间；$ell^infinity$ 单调完备但其范数不序连续。二维的 $ell^infinity$ 型空间不带抽象 L-范数，而 $ell^1$ 型空间与欧氏平面不带抽象 M-范数。
]

同样的自动有界性原理也适用于非线性情形：从 Banach 格到赋范 Riesz 空间的单调次线性算子自动有界，并以算子范数为 Lipschitz 常数。复化使实 Banach 格的正锥延拓为复空间中的实非负锥，并由此定义复格模与复 Banach 格的中心；中心是闭的交换赋范代数，其上的幂满足范数恒等式。当 $X$ 为实 Banach 格而 $Y$ 为完备抽象 L-空间时，完备射影张量积带有由正锥张量生成的格结构，并在两两不交的有限张量和上与射影范数相容。

== 张量范数、块稀疏逼近与直径二性质

设 $(alpha, mu)$ 为测度空间，$1 <= p < infinity$，$X$ 为 $bb(K)$-赋范空间。映射 $(f, x) |-> (s |-> f(s) x)$ 把 $L^p(mu) times X$ 双线性地送入 Bochner 空间 $L^p(mu; X)$，并满足乘积范数恒等式
$ norm(s |-> f(s) x) = norm(f) norm(x) $，
因而诱导线性单射 $L^p(mu) times.o X arrow.r.hook L^p(mu; X)$。

#definition[Bochner 张量范数][
代数张量积 $L^p(mu) times.o X$ 上由上述单射拉回 $L^p(mu; X)$ 的范数而得的范数记作 $Delta_p$，其完备化记作 $L^p(mu) times.o^(Delta_p) X$。
]

#theorem[乘积测度上的等距同构][
若 $mu$、$nu$ 为 $sigma$-有限测度且 $1 <= p < infinity$，则 $f times.o g |-> ((s, t) |-> f(s) g(t))$ 诱导线性等距同构
$ L^p(mu) times.o^(Delta_p) L^p(nu) tilde.eq L^p(mu times nu) $。
]
#proof[乘积映射关于 $Delta_p$ 等距，而示性函数的张量在其中稠密，故完备化后得到满射等距同构。]

设有限维欧氏空间按块分解为 $sum_(j in alpha) bb(K)^(iota_j)$，等宽块 $alpha times m$ 的情形与之线性等距。记 $x[j]$ 为第 $j$ 块，$norm(x)_(2,0)$ 为非零块的个数。

#definition[混合块范数][
对 $1 <= q < infinity$，令
$ norm(x)_(2,q) = lr(( sum_j norm(x[j])_2^q ))^(1/q) $，
而 $q = infinity$ 时取 $sup_j norm(x[j])_2$。
]

这些范数关于指数单调，$q >= 1$ 时为凸范数，并满足块 Hölder 不等式 $lr(chevron.l x, y chevron.r) <= norm(x)_(2,1) norm(y)_(2,infinity)$ 与支撑基数估计 $norm(x)_(2,1) <= norm(x)_(2,0)^(1 - 1/q) norm(x)_(2,q)$；当 $1 < q < infinity$ 时它们在非零点处 Fréchet 可微，并有显式梯度与支撑超平面不等式。由各块范数占比的熵定义的块 $q$-比稀疏度 $k_q(z)$ 具有尺度不变性，对 $z != 0$ 满足 $1 <= k_q(z) <= norm(z)_(2,0)$，关于 $q$ 单调递减，并在 $q -> 0^+$ 与 $q -> 1$ 时分别趋于 $norm(z)_(2,0)$ 与熵值 $k_1(z)$。

#theorem[块稀疏逼近与受限最小奇异值][
设 $A$ 为实矩阵，$1 < q$。存在 $beta_(q,s)(A) >= 0$，使对一切满足 $k_q(z) <= s$ 的非零 $z$ 有
$ beta_(q,s)(A) norm(z)_(2,q) <= norm(A z) $，
且当 $s >= 1$ 时该下确界可达。此外，在混合 $ell_1$ 范数下，$x$ 的最佳块 $k$-稀疏逼近 $u$ 可取为块截断：存在基数不超过 $k$ 的块集 $S$，使 $norm(x_(S^c))_(2,1) = norm(x - u)_(2,1)$。特别地，对 $A = mat(delim: "[", I_K, c bold(1)_K)$，当 $K c^2 = 1$ 且 $1 <= s <= K/9$ 时有 $beta_(q,s)(A) > 0$。
]
#proof[锥上的下界由稀疏度不等式直接给出；可达性由有限维紧性得到，截断刻画则由逐块比较得到。]

称赋范空间 $X$ 具有 Daugavet 性质，若每个秩至多一的连续线性算子 $T$ 满足 $norm("Id" + T) = 1 + norm(T)$。此时亦有 $norm("Id" - T) = 1 + norm(T)$ 与 $norm("Id") = 1$，且该性质在线性等距同构下保持。

#theorem[Daugavet 性质的几何刻画][
设 $X$ 为实或复赋范空间。$X$ 具有 Daugavet 性质，当且仅当 $X$ 非平凡，且对每个单位向量 $y$、单位泛函 $f$ 与 $epsilon > 0$，单位球中由 $f$ 截出的弱切片含有与 $y$ 距离至少 $2 - epsilon$ 的点。此时每个值域有限维的连续算子 $T$ 都满足 $norm("Id" + T) = 1 + norm(T)$；特别地，任何有限维赋范空间都不具有 Daugavet 性质。
]
#proof[切片条件对秩一算子展开即得 Daugavet 等式；对有限秩算子按其值域的有限维分解逐个切片逼近。]

紧 Hausdorff 空间 $K$ 上的 $C(K)$ 具有 Daugavet 性质当且仅当 $K$ 非空且无孤立点；非零有限无原子的标准 Borel 测度空间上的 $L^1(mu)$ 亦具有该性质。

对实赋范空间 $E$，以 $S(f, alpha) = lr(\{ x in E | norm(x) <= 1 and f(x) > 1 - alpha \})$ 记单位球的切片。局部、全局与强直径二性质分别要求每个切片、每个非空相对弱开子集、每个切片凸组合的直径均为 $2$；把结论加强为“存在距离恰为 $2$ 的两点”即得相应的可达变体。

#theorem[直径二性质与 Bourgain 引理][
在非平凡实赋范空间中，单位球的每个非空相对弱开子集都含有某个切片凸组合。由此，强直径二性质蕴含直径二性质与局部直径二性质，而 Daugavet 性质蕴含强直径二性质。几乎平方空间具有强直径二性质；$E$ 具有局部直径二性质当且仅当每个单位向量都是 $delta$ 点，具有 Daugavet 性质当且仅当每个单位向量都是 Daugavet 点。
]
#proof[Bourgain 引理由弱开集内对有限个泛函的逼近得到；其余蕴含关系由取特殊的切片凸组合及直径的定义推出。]

实直线既不具有局部直径二性质也不具有 Daugavet 性质，带上确界范数的 $bb(R) times bb(R)$ 亦然，而 $c_0$ 是几乎平方的。

有界自同态 $T$ 称为 demi Dunford–Pettis 算子，若对弱零序列 $(x_n)$，由 $x_n - T x_n -> 0$ 可推出 $norm(x_n) -> 0$；弱 demi Dunford–Pettis 算子则要求对弱零序列 $(x_n)$ 与对偶中的弱零序列 $(f_n)$，当 $x_n - T x_n -> 0$ 时有 $f_n(x_n) -> 0$。$E$ 具有 Dunford–Pettis 性质当且仅当恒等算子弱 demi Dunford–Pettis；该性质也等价于每个有界自同态都是弱 Dunford–Pettis 算子。在自反空间中两种 demi 概念重合；$-"Id"_E$ 总是 demi Dunford–Pettis 算子，而这些性质在同构共轭、加上 Dunford–Pettis 算子以及分块算子矩阵下封闭。Schur 性质即弱收敛序列必范数收敛，$ell^1$ 具有该性质，$ell^2$ 与 $c_0$ 则不具有。

最后考虑实双复数代数 $bb("BC")$。它在幂等元 $e_+$、$e_-$ 下分解为两个复坐标 $Z_+$、$Z_-$，非可逆元恰落在零锥 $bb(C) e_+ union bb(C) e_-$ 上。双曲模定义为
$ abs_k(Z) = norm(Z_+) e_+ + norm(Z_-) e_- $，
它取值于正双曲锥，满足代数恒等式与范数恒等式
$ Z overline(Z) = abs_k(Z)^2, quad norm(abs_k(Z)) = norm(Z) $，
其中 $overline(Z)$ 表示对 $j$ 取共轭；它还满足幂等平行四边形恒等式，并关于欧氏范数是 $1$-Lipschitz 的。以双曲值半范数为结构的双曲赋范 $bb("BC")$-模，其数乘满足 $norm(mu x) <= sqrt(2) norm(mu) norm(x)$ 且联合连续；模按幂等元分裂为两个复赋范空间 $e_+ X$ 与 $e_- X$ 的扭直和，$X$ 完备当且仅当两个因子都是复 Banach 空间；有界双复线性算子空间与两族复有界算子的扭直和等距同构，其算子范数关于复合次乘。

== 赋范空间中的若干结构定理

设 $X$ 为伪度量空间，$r > 0$。

#definition[等距集][子集 $S subset X$ 称为 $r$-等距的，若 $S$ 中任意两个不同点 $x, y$ 都满足 $d(x, y) = r$。指标族 $a : iota -> X$ 称为 $r$-等距族，若对一切 $i != j$ 都有 $d(a_i, a_j) = r$。]

等距族的值域是等距集；在度量空间中等距族自动为单射。等距性在等距映射下保持。实直线不含三点等距族，欧氏平面含有等边三角形，Kronecker 指示函数给出有界函数空间中的无穷 $1$-等距序列。

设 $X, Y$ 为实或复赋范空间，$T : X -> Y$ 为有界线性算子。$T$ 降到商空间 $X / "ker" T$ 上诱导一个保范单射，其值域与 $T$ 相同。记
$ gamma(T) = op("inf") { norm(T x) | x in X, d(x, "ker" T) = 1 } $
为 $T$ 的约化最小模数。

#theorem[Kato 闭值域判别][设 $X, Y$ 为实或复 Banach 空间，$T : X -> Y$ 为非零有界线性算子。则 $T$ 的值域在 $Y$ 中闭，当且仅当 $gamma(T) > 0$。]

#proof[由 $gamma(T) d(x, "ker" T) <= norm(T x)$，$gamma(T) > 0$ 时商空间上的单射有下界，因而值域闭；反之闭值域排除了商空间中单位向量列的像趋于零的可能。]

若 $A$ 满足 $norm(A x) <= mu_1 norm(x) + mu_2 norm((1 + A) x)$，$mu_1 < 1$，$0 <= mu_2 < 1$，则 $1 + A$ 可逆，并且 $norm((1 + A)^(-1)) <= (1 + mu_2) / (1 - mu_1)$。

映射 $f : X -> Y$ 称为 $1$-齐次的，若 $f(r x) = r f(x)$；若存在 $C$ 使 $norm(f x) <= C norm(x)$，则称有界。有界 $1$-齐次映射按算子范数构成赋范空间，$Y$ 完备时它也完备，连续线性算子等距地嵌入其中，而 $dim X >= 2$ 时确有非加性的例子。若 $f(x + z) = f(x) + f(z)$ 对 $z in M$ 成立，称 $f$ 在 $M$ 上拟加法。满足 $P^2 = P$ 且在自身值域上拟加法的 $P$ 称为拟线性投影；此时每个 $x$ 唯一分解为 $P x$ 与 $x - P x$ 之和，值域与零集给出齐次直和分解，且值域闭。特别地，Chebyshev 子空间的度量投影是有界拟线性投影，范数不超过 $2$，而 $1 - P$ 不膨胀。

称 Banach 空间 $X$ 为 $mu$-单射的（$mu >= 1$），若定义在赋范空间子空间上、取值于 $X$ 的连续线性算子都能延拓到全空间，且延拓范数不超过原范数的 $mu$ 倍。空间 $ell_infinity(I)$ 是 $1$-单射的；每个赋范空间线性等距地嵌入 $ell_infinity(B_(X^*))$，而 $mu$-单射空间给出范数不超过 $mu$ 的收缩。

#theorem[Goodner–Kelley–Hasumi 定理][Banach 空间 $X$ 是 $1$-单射的，当且仅当存在紧 Hausdorff 极端不连通空间 $K$，使 $X$ 与连续函数空间 $C(K)$ 线性等距同构。]

由此，每个无穷维 $1$-单射空间都含有 $ell_infinity(bb(N))$ 的线性等距副本。

设 $E$ 为实赋范空间，$J$ 为归一化对偶映射。定义 Lyapunov 泛函
$ phi(x, y) = norm(x)^2 - 2 J(y)(x) + norm(y)^2 . $
它非负且夹在 $(norm(x) - norm(y))^2$ 与 $(norm(x) + norm(y))^2$ 之间，满足三点恒等式，内积空间中等于 $norm(x - y)^2$。一致凸性给出范数平方的 $N$ 项凸组合不等式，一致光滑性给出 $phi$ 的对偶不等式；$phi(x_n, y_n) -> 0$ 且一列有界时，$norm(x_n - y_n) -> 0$。在光滑、严格凸、自反的 $E$ 上，$J$ 满射，其逆保范；一致光滑与一致凸时二者都是有界集上的一致连续映射，互为同胚。

#theorem[广义投影的存在唯一性][设 $E$ 为光滑、严格凸、自反的实赋范空间，$C subset E$ 为非空闭凸集。则对每个 $x in E$，$y mapsto phi(y, x)$ 在 $C$ 上有唯一极小点 $pi_C (x)$。它由条件 $z in C$ 及对一切 $y in C$ 有 $(J(x) - J(z))(y - z) >= 0$ 刻画，并且 $phi(y, pi_C x) + phi(pi_C x, x) <= phi(y, x)$。]

#proof[极小化序列有界，由自反性取弱收敛子列；闭凸集弱闭而 $y mapsto phi(y, x)$ 弱下半连续，故极小点存在。严格凸性给出唯一性，变分刻画与投影不等式由凸组合上的一阶条件得到。]

实赋范空间 $E$ 中的正常闭凸锥 $K$ 若满足 $K - K$ 稠密则称全锥，若内部非空则称实心锥。对偶锥由在 $K$ 上非负的连续线性泛函组成，它是闭凸锥，并可分离 $K$ 外的点。$K$ 中的点 $u$ 若满足每个非零对偶锥泛函在 $u$ 处严格为正，则称非支撑点。

#theorem[Krein–Rutman 定理][设 $E$ 为实 Banach 空间，$K$ 为全锥，$T$ 为保持 $K$ 的紧算子，其谱半径 $r(T) > 0$。则 $r(T)$ 是 $T$ 的特征值，其非零特征向量 $u$ 属于 $K$；同时 $r(T)$ 是伴随算子的特征值，对应的非零特征泛函属于对偶锥。]

#proof[借助预解式的正性在 $K$ 中构造逼近特征向量，再由紧性取极限；对偶方向对伴随算子重复同一论证。]

若 $K$ 为实心锥而 $T$ 把 $K$ 的非零点映入内部，则 $r(T) > 0$ 且 $u$ 是内点。若 $r(T) < lambda$，则 $lambda - T$ 的逆保 $K$；其逆否命题给出谱半径的下界。被稠密值域单射线性映射交织的两个紧算子非零谱相同。设 $T_1 <= T_2$ 在 $K$ 上成立且 $T_2$ 半非支撑，则 $r(T_1) < r(T_2)$。对紧算子，半非支撑性等价于 $r(T)$ 是单极点且主特征空间由非支撑点张成。若 $T$ 的某个正幂紧，结论仍成立；在 Banach 格上，理想不可约的正算子还给出严格正的对偶特征泛函与 Collatz–Wielandt 型谱半径界。

#theorem[Aron–Berner 扩张的保范性][设 $P$ 为 $E$ 上的连续 $n$-次齐次多项式。其对称极化唯一，由 Arens 扩张得到的双对偶上的扩张保持范数；$n = 1$ 时它就是二次伴随。]

#proof[极化由有限差分公式唯一确定；Arens 扩张每次把最后一个变量延拓到双对偶，逐步归纳即得范数不变。]

二次伴随保范，且二次伴随达到范数的算子在取值空间完备时稠密；$ell^1$ 上存在范数为 $1$ 而在闭单位球上不达范的泛函。

== $L_1$-预对偶空间与球相交性质

设 $X$ 为伪度量空间。称 $X$ 具有 $n$-球相交性质，如果任意 $n$ 个半径非负且两两相交的闭球都有公共点。$n = 4$ 的情形即 Lindenstrauss 的四球相交性质；此时两两相交已迫使四个半径都非负，故两种表述等价，在度量空间中甚至只需检验半径严格为正的四元组。这些性质在满等距与线性等距下保持不变。

#definition[$L_1$-预对偶空间][设 $X$ 为实半赋范空间。若存在测度空间 $(alpha, mu)$，使 $X$ 的连续对偶 $X^*$ 与 $L_1(alpha, mu)$ 线性等距同构，则称 $X$ 为 $L_1$-预对偶空间。]

直线 $bb(R)$ 以及任意指标集 $alpha$ 上的上确界空间 $ell^infinity(alpha)$，对每个 $n$ 都满足 $n$-球相交性质。另一方面，任何实半赋范空间 $X$ 都典范地线性等距嵌入到其对偶闭单位球 $B_(X^*)$ 上的 $ell^infinity$ 中：$x$ 对应于 $B_(X^*)$ 上的求值泛函。嵌入并非总是满的，欧氏平面就不具有四球相交性质——边长为 $2$ 的正三角形三个顶点处的单位球两两交于中点，却无公共点。

#definition[局部补子空间][设 $Y$ 为实赋范空间 $X$ 的线性子空间。若对任意有限维子空间 $E subset.eq X$ 与任意 $epsilon > 0$，存在连续线性算子 $T : E -> Y$，它在 $E inter Y$ 上为恒等且 $norm(T) <= 1 + epsilon$，则称 $Y$ 在 $X$ 中局部补。]

局部补性在环境空间的线性等距下不变；整个空间以及承认收缩投影的子空间都是局部补的。由局部反射原理，$X$ 在其双对偶 $X^(**)$ 中局部补。典范的 Dixmier 投影 $X^(***) -> X^*$ 是收缩算子，在非平凡情形下范数恰为 $1$，并在 $X^*$ 的典范像上为恒等。作为反例，$ell_1^3$ 中的零和超平面不是局部补的，因为到它上面的任何线性收缩投影都不存在。

#definition[算子延拓性质][设 $X$ 为实赋范空间。若从任意 Banach 空间到 $X$ 的紧算子都能对任意 $epsilon > 0$ 延拓到包含其定义域的任意 Banach 空间上，且延拓后范数不超过 $(1 + epsilon) norm(T)$，则称 $X$ 具有紧算子延拓性质。把紧算子换成有限维赋范空间之间的算子，得到有限维延拓性质；若取值于 $X^(**)$ 的有界线性算子都能保范延拓，则称 $X$ 具有双对偶延拓性质。]

#theorem[Lindenstrauss 刻画][设 $X$ 为实 Banach 空间，则以下五条等价：$X$ 是 $L_1$-预对偶空间；$X$ 具有紧算子延拓性质；$X$ 具有有限维延拓性质；$X$ 具有双对偶延拓性质；$X$ 具有四球相交性质。]

#proof[从四球相交性质出发，在 $X^*$ 上构造由闭球相交关系诱导的偏序，并证明它 Dedekind 完备，于是 $X^*$ 成为带序单位的 AM-空间。其分量的布尔代数给出紧 Hausdorff 全不连通空间；$X$ 的正元素作 $L$-分解后，由 Riesz–Markov 定理在每个正元素上得到有限正则 Borel 测度，Freudenthal 谱逼近与 Krein–Šmulian 定理保证相应的带投影在原空间上弱星连续，从而得到预对偶的 $L$-投影，最后由 Kakutani 表示定理得到 $X$ 与某个 $L_1(mu)$ 的线性等距同构。反方向则利用 $L_1(mu)$ 的对偶具有二元相交性质（正锥上的 Riesz–Kantorovich 构造）以及 Zorn 引理得到它的 $1$-内射性，再经局部反射原理与 Hahn–Banach 定理推出各种延拓性质。]

#corollary[][$L_1$-预对偶性在线性等距下不变；子空间是 $L_1$-预对偶空间当且仅当其范数闭包是；$X$ 是 $L_1$-预对偶空间当且仅当其双对偶 $X^(**)$ 是。特别地，$L_1$-预对偶空间的任意局部补子空间（不必闭）仍是 $L_1$-预对偶空间，而 $ell^infinity(alpha)$ 对任意指标集 $alpha$ 都是 $L_1$-预对偶空间。局部补这一假设不可省：$ell^infinity_3$ 具有四球相交性质，其零和超平面却不具有。欧氏平面则既不是 $L_1$-预对偶空间，也不具有四球相交性质。]

== 可线性化性质、序列空间上的算子与自由 $p$-空间

设 $bb(K)$ 为除环，$V$ 为其上的向量空间，$A subset V$。称 $A$ 是 $kappa$-可线性化的，若 $A union \{0\}$ 含有代数维数为 $kappa$ 的子空间。当 $V$ 带有拓扑时，若该子空间还可取为闭的，则称 $A$ 是 $kappa$-可空间化的。更精细地，称 $A$ 是 $(alpha, beta)$-可线性化的，若它是 $alpha$-可线性化的，且 $A union \{0\}$ 中每个 $alpha$ 维子空间都能在其中扩张为 $beta$ 维子空间；逐点版本要求每个 $x in A$ 都落在这样的 $beta$ 维子空间内，可空间化的情形类似。

#theorem[基数退化的情形][
  $A$ 是 $(0, beta)$-可线性化的，当且仅当它是 $beta$-可线性化的；可空间化的相应陈述同样成立。若 $A union \{0\}$ 对数乘封闭，则 $(1, beta)$-可线性化等价于：$A$ 含有非零向量，且每个非零的 $x in A$ 都被 $A union \{0\}$ 中一个 $beta$ 维子空间所包含。
]
#proof[
  两个退化情形只需对零维与一维子空间验证定义。
]

配套的线性代数工具是：含于两个子空间之并的子空间必含于其中一个；无限子集 $S subset bb(N)$ 可分划为可数多个值域不交的递增子列；有限个线性无关的序列在限制到前 $n_0$ 个坐标后仍线性无关。

设 $(E_i)_(i in I)$ 是一族实或复赋范空间，以 $ell^p(I, E)$ 记其 $ell^p$-直和。

#theorem[$ell^p$ 直和的对偶][
  设 $p, q$ 为共轭指数且 $q < infinity$。则 $ell^q(I, E)$ 的连续对偶与 $ell^p(I, E^*)$ 等距同构，配对由级数 $sum_(i in I) g_i (x_i)$ 给出，其逆把泛函 $f$ 送到它的坐标限制族。当 $1 < p < infinity$ 时，$ell^p(I, E)$ 自反当且仅当每个 $E_i$ 自反。
]
#proof[
  坐标限制不增大算子范数，每个泛函沿坐标嵌入无条件展开；反向的范数等式由共轭指数不等式取上确界得到。自反性的两个方向分别由对偶表示与坐标投影给出。
]

该对偶在 $q = infinity$ 时失效：$ell^1$ 与 $ell^infinity$ 的自然配对对无限指标集不是满射。逐坐标的线性等距同构诱导直和之间的等距同构；闭子空间族给出的逐坐标商映射是满射，且纤维上范数的下确界恰为商范数。当 $1 <= p < infinity$ 时标量序列空间具有 Opial 性质及其下极限一致形式，若每个 $E_i$ 都有该性质则直和也有；$ell^infinity$ 中的标准坐标列弱收敛于零，但平移一个非零坐标向量后范数不变，故 Opial 性质失效。

设 $(G, o)$ 为有根树，$V$ 为其顶点集。对 $f : V -> bb(C)$ 定义后向差分 $nabla f(u) = f(u) - sum_(v in "ch"(u)) f(v)$、扇形和 $Delta f(u) = sum_(v in "sec"(u)) f(v)$、父移位 $f_-(v)$ 与树导数 $f' = f - f_-$。在 $ell^1$ 上 $nabla$ 与 $Delta$ 互为左右逆，且 $sum_v norm(nabla f(v)) <= 2 sum_v norm(f(v))$；双重计数给出 $sum_v Delta a(v) = sum_u (l(u) + 1) a(u)$，$l(u)$ 为 $u$ 到根的距离。以 $phi$ 为符号的树 Toeplitz 算子定义为 $T_phi f = Delta(phi dot nabla f)$，在 $phi, phi' in ell^q$ 与 $f in ell^p$ 的共轭指数假设下有分部求和公式
$ T_phi f(u) = f(u) phi_-(u) + Delta(f dot phi')(u) $。
对核 $K(x, y)$，若行和不超过 $A$、列和不超过 $B$，则其在 $ell^p$ 上的范数不超过 $A^(1 - 1/p) B^(1/p)$。分块算子 $(x, y) mapsto (A y, B x)$ 的平方是分块对角算子，故 $gamma$ 在其谱中当且仅当 $gamma^2$ 属于 $A B$ 或 $B A$ 的谱。

#theorem[树上的离散 Haagerup 不等式][
  设 $G$ 为最大度不超过 $d + 1$（$d >= 1$）的局部有限树，球面和算子为 $(S_n f)(x) = sum_(op("dist")(x, y) = n) f(y)$，且每个半径为 $n$ 的球面至多含 $M$ 个点。则对 $1 <= p <= infinity$，
  $ norm(S_n)_(ell^p -> ell^p) <= ((n + 1)(d + 1) d^(n / 2))^(1 - abs(2 / p - 1)) M^(abs(2 / p - 1)) $。
]
#proof[
  先对后代壳计数得到 $ell^2$ 上的界 $(n + 1)(d + 1) d^(n / 2)$，再由 $ell^1$ 与 $ell^infinity$ 上的一致界 $M$ 经插值推出其余指数。
]

转向 $0 < p <= 1$。$p$-度量是满足 $d(x, z)^p <= d(x, y)^p + d(y, z)^p$ 的对称、分离点的非负函数，其 $p$ 次幂是通常的度量。$p$-Banach 空间是范数 $p$-次可加、实齐次且关于距离 $norm(x - y)^p$ 完备的实向量空间；每个 Banach 空间都是 $p$-Banach 空间，且此性质关于指数单调。子集称为 $p$-凸的，若它对满足 $a^p + b^p = 1$ 的非负系数 $a, b$ 的组合封闭；$p$-凸包是包含它的最小 $p$-凸集，在 $p = 1$ 时即通常的凸包。$p$-次可加范数下的闭球总是 $p$-凸的。若 $Z$ 位于单位球内且其 $p$-凸包恰为单位球，则单位球面上的每个向量都可表示为 $Z$ 中某个线性无关有限族的组合，且 $norm(x)^p$ 是所有这类基表示下 $sum_i abs(a_i)^p$ 的最小值。

#definition[分子空间与自由 $p$-空间][
  对带基点的 $p$-度量空间 $(M, d, o)$，分子空间是 $M without \{o\}$ 上有限支撑的实值函数所成的向量空间，以 $delta_x$ 记点质量，$m_(x, y) = d(x, y)^(-1) (delta_x - delta_y)$ 记归一化的基本分子。其范数由
  $ norm(mu) = lr(( inf sum_i abs(c_i)^p ))^(1 / p) $
  给出，下确界取遍所有分解 $mu = sum_i c_i m_(x_i, y_i)$。自由 $p$-空间是分子空间关于距离 $norm(mu - nu)^p$ 的完备化。
]

#theorem[自由 $p$-空间的泛性质][
  设 $(M, d, o)$ 为带基点的 $p$-度量空间，$Y$ 为任意 $p$-Banach 空间，$f : M -> Y$ 为满足 $f(o) = 0$ 的 Lipschitz 映射。则存在唯一的有界线性算子 $T$ 使 $T(delta_x) = f(x)$，其范数等于 $f$ 的最小 Lipschitz 常数。Dirac 嵌入是等距的，即 $norm(delta_x - delta_y) = d(x, y)$；基点的改变给出线性等距同构。
]
#proof[
  由 $delta_x mapsto f(x)$ 线性延拓，基本分子的范数为 $1$ 给出范数估计，再由稠密性延拓到完备化；唯一性同样来自稠密性。
]

若 $M$ 有限，则分子空间与自由 $p$-空间线性等距同构，其闭单位球等于基本分子的 $p$-凸包。对 $p$-赋范空间，$C$-同构线性嵌入、粗糙有限可表示性以及基的小扰动稳定性均成立：与基充分接近的向量族仍线性无关，并给出 $C$-同构嵌入。

#example[非赋范的见证][
  在二维空间 $ell^(1/2)_2$ 中，闭单位球是 $1/2$-凸的，却不是凸的；而在 $bb(R)$ 上，$p$-凸包 $lr(\{-1, 1\})$ 恰为闭区间 $lr([-1, 1])$。
]

== 单调无条件基、Gähler n-范数与正单位球面上的等距延拓

#definition[单调无条件基][设 $b = (b_i)_(i in bb(N))$ 是赋范空间 $X$ 的无条件 Schauder 基，记 $P_n$ 为前 $n$ 个坐标的投影，$P_A$ 为有限坐标集 $A$ 的投影。称 $b$ 单调，如果对每个 $n$ 有 $norm(P_n) <= 1$。]

单调性等价于对每个 $x in X$ 数列 $norm(P_n x)$ 单调不减，而非空初始段投影的范数恰为 $1$。记抑制常数 $K(b) = sup_A norm(id_X - P_A)$，其中 $A$ 取遍有限坐标集；任何无条件基都满足 $K(b) >= 1$。

#theorem[内积空间中的单调基][实内积空间上的单调无条件基两两正交；特别地，每个有限坐标投影都是压缩，且 $K(b) = 1$。]

#proof[实内积空间上的有界幂等算子 $P$ 若满足 $norm(P) <= 1$，则 $P x$ 与 $y - P y$ 正交，于是 $norm(x)^2 = norm(P x)^2 + norm(x - P x)^2$。把 $P$ 取为两个坐标的投影即得两两正交，再取为初始段投影即得结论。]

$ell^p(bb(N), bb(R))$（$1 <= p < infinity$）的标准单位向量基单调，抑制常数为 $1$；单调性不可去，在容许此类基的实 Banach 空间中总能找到抑制常数任意大的无条件基。设 $p > 1$ 并记 $p^* = max(p, frac(p, p - 1))$。Choi 的三项渐近近似为 $frac(p^*, 2) + alpha_1 + frac(alpha_2, p^*)$，其中 $alpha_1 = frac(1, 2) log frac(1 + e^(-2), 2)$ 严格介于 $-frac(1,2)$ 与 $0$ 之间，$alpha_2 = alpha_1^2 + frac(1, 2) - 3 q + 2 q^2$ 严格介于 $0$ 与 $frac(1,2)$ 之间，$q = frac(e^(-2), 1 + e^(-2))$。该近似严格小于 Burkholder 中点界 $frac(p^*, 2)$，并在 $p$ 与其共轭指数处取相同的值。

#definition[Gähler n-范数][设 $X$ 是实向量空间，$n >= 2$。$X^n$ 上的实值函数 $N$ 称为 $n$-范数，如果它置换不变、对每个坐标齐次且次可加，并且 $N(v) = 0$ 恰在 $v$ 线性相关时成立。]

由此可得非负性与剪切不变性：给某一坐标加上其余坐标的线性组合不改变 $N$ 的值。固定辅助 $(n-1)$-元组 $mu$ 时，$x mapsto N(x, mu_1, dots, mu_(n-1))$ 是 $X$ 上的半范数；当 $mu$ 线性无关时，其零点集恰为 $mu$ 的张成空间。Gähler 球 $B_alpha (a; v) = lr(\{ x in X | N(a - x, v_1 - x, dots, v_(n-1) - x) < alpha \})$ 与相应辅助半范数的球重合。

#theorem[n-赋范空间][设实向量空间 $X$ 含有 $n$ 个线性无关向量并赋有 $n$-范数 $N$。由全体辅助半范数生成的拓扑使 $X$ 成为局部凸 Hausdorff 拓扑向量空间，该拓扑也由全体 Gähler 球生成。]

#proof[线性相关的元组所对应的辅助半范数恒为零，故只需考虑线性无关的元组；Steinitz 交换论证保证每个非零向量都能扩充为线性无关的 $n$-元组，于是辅助半范数分离点。]

序列 $x_k -> zeta$ 当且仅当对每个固定的 $mu$ 有 $N(x_k - zeta, mu) -> 0$；若要求对 $mu$ 一致，则收敛退化为最终为常值列。称多重线性映射 $f : X^n -> bb(R)$ 是有界的，如果 $abs(f(v)) <= norm(f) N(v)$；这样的 $f$ 自动交替，且 $norm(f) = sup_(N(v) != 0) frac(abs(f(v)), N(v))$，等价的 $n$-范数在对偶空间之间诱导连续线性同构。任意实赋范空间 $E$ 上有 Gähler 典范 2-范数 $N(x_1, x_2) = sup_(norm(phi_1), norm(phi_2) <= 1) abs(phi_1 x_1 phi_2 x_2 - phi_1 x_2 phi_2 x_1)$，其 $(2,2)$-对偶与反对称连续双线性形式构成的闭子空间连续线性同构，范数满足 $frac(1,2) norm(B) <= norm(f) <= norm(B)$。在实内积空间中，Gram 行列式的平方根 $N(v) = sqrt(op("det") (lr(chevron.l v_i, v_j chevron.r))_(i j))$ 给出 $n$-范数，Hadamard 不等式给出上界 $product_i norm(v_i)$，两两正交时取等，并且其辅助半范数诱导原范数拓扑。

#theorem[Bartle–Graves 定理][设 $E, F$ 是 $bb(R)$ 或 $bb(C)$ 上的 Banach 空间，$f : E -> F$ 是满射连续线性算子。则存在连续映射 $s : F -> E$ 使 $f(s(y)) = y$；若 $Y$ 是 $E$ 的闭子空间，则 $E$ 同胚于 $Y times (E / Y)$。]

#proof[满射连续线性映射是开映射，对开映射逐点选取原像并保持连续性即得 $s$；映射 $x mapsto (x - s(f x), f x)$ 给出所需的同胚。]

设 $V$ 是实赋范偏序向量空间，其序对加法平移不变且对数乘单调，$e in V$。称 $(V, e)$ 为序单位空间，如果 $e$ 是序单位且 $norm(v) = inf lr(\{ r > 0 | -r e <= v <= r e \})$。此时正锥闭，范数在正锥上单调，非平凡时 $norm(e) = 1$，正单位球 $lr(\{ u | 0 <= u, norm(u) <= 1 \})$ 就是序区间 $[0, e]$。实直线与含单位元 $C^*$-代数的自伴部分是例子；对任意实赋范空间 $X$，$bb(R) times X$ 赋以 $ell^1$ 范数后也是序单位空间。绝对序单位空间还带有绝对值运算，在 $C^*$-代数中，非负元 $a, b$ 绝对 $infinity$-正交当且仅当 $a b = 0$。

有限族 $(f_j)_(j in iota) subset X^*$ 称为 $X$ 的 Parseval $p$-框架（$1 <= p < infinity$），如果对每个 $x$ 有 $norm(x)^p = sum_j abs(f_j x)^p$。对 $x != 0$ 令 $w_j = abs(f_j (x / norm(x)))^p$，则 $p$-Shannon 熵 $S_f(x) = - sum_j w_j log w_j$ 满足 $0 <= S_f(x) <= log abs(iota)$，而 $alpha$ 阶 Rényi 熵 $frac(1, 1 - alpha) log sum_j w_j^alpha$ 在 $alpha -> 1$ 时趋于 $S_f(x)$；对偶框架的相应结论同样成立。有限 $p$-正交规范基（$1 < p < infinity$）的坐标泛函构成 Parseval $p$-框架，而容许这种基的空间必有限维且完备。

有序赋范空间 $E$ 的正单位球面是 $S^+(E) = lr(\{ x in E | norm(x) = 1 and 0 <= x \})$。复线性等距序同构限制到正单位球面上同时是相位等距与范数可加映射，而范数可加性正是延拓问题的关键。

#theorem[Tingley 型延拓][设 $1 <= p <= infinity$。复 $L^p$ 空间正单位球面之间的每个满射等距都唯一延拓为全空间上的复线性等距序同构；实 $L^p$ 空间（$1 <= p <= infinity$）以及 $1 < p < infinity$ 时的满射范数可加映射也具有同样的延拓性质。]

#proof[$1 < p < infinity$ 时严格凸性把球面上的范数可加性转成正锥上的可加与正齐次延拓，再由格结构得到线性等距；$p = 1$ 依靠不交可加性，$p = infinity$ 经 Gelfand 变换化为紧 Hausdorff 空间上连续函数的情形，此时球面等距由底空间的唯一同胚诱导。]

在 $L^infinity$ 上，复线性等距序同构自动是交换 $C^*$-代数的对合同构。

== 六次扰动范数的投影刚性、概率赋范空间与扩张模型

设 $E = bb(R)^n$ 带标准内积，$Q$ 为有限集，$a_q in E$，$t_q >= 0$。六次扰动能量定义为 $F_t(x) = norm(x)^6 + sum_(q in Q) t_q lr(chevron.l a_q, x chevron.r)^6$，并令 $N_t(x) = F_t(x)^(1/6)$。由 $norm(x) <= N_t(x) <= lr((1 + sum_(q in Q) t_q norm(a_q)^6)^(1/6)) norm(x)$ 可知，赋范空间 $E_t = (E, N_t)$ 与欧氏空间的 Banach–Mazur 距离不超过后一常数。

#definition[六次极化形式][$F_t$ 的对称六线性极化形式 $B_t$ 由 $B_t(x, dots, x) = F_t(x)$ 确定，它是 $norm(x)^6$ 的极化形式与各秩一形式 $product_(r=1)^6 lr(chevron.l a_q, x_r chevron.r)$ 按权 $t_q$ 的和。]

沿仿射直线展开 $F_t(u + s v)$ 得到六次二项式，其系数正是 $B_t$ 在 $u$ 与 $v$ 的混合元组上的取值。

#theorem[极化阻碍][若 $P : E_t -> E_t$ 是幂等算子且 $norm(P) <= 1$，则对值域中任意 $u_1, dots, u_5$ 与核中任意 $v$ 都有 $B_t(u_1, dots, u_5, v) = 0$。特别地，若 $M$ 是 $E_t$ 的 $1$-可补子空间，则存在补空间 $K$，使 $B_t$ 在 $M^5 times K$ 上恒为零。]

#proof[把 $F_t$ 沿过 $u$ 与 $v$ 的直线展开，并利用 $N_t(P z) <= N_t(z)$；一阶项的非正性及其反向迫使该一阶系数为零。]

为此取格点集 $cal(G)_n = lr(\{0, dots, 6\}^n) without \{0\}$，其元素个数为 $7^n - 1$。每个变量次数不超过六的多项式若在 $cal(G)_n$ 上消失便恒为零，故六次齐次多项式由格点值唯一确定。对互补的坐标指标集 $I, J$，用矩阵 $Y$ 与 $Z$ 参数化一对子空间，每个互补子空间对都落在这样的坐标图中。阻碍方程以 $I$ 上五元组与 $j in J$ 为行、格点为列，当 $abs(I) >= 2$ 时其个数 $binom(abs(I) + 4, 5) abs(J)$ 严格大于图的参数维数 $2 abs(I) abs(J)$，而线性化矩阵在图的开集上满秩。于是使某个中间维数的 $1$-可补子空间存在的权构成零测集。

#theorem[刚性赋范空间][对每个 $n$ 与 $epsilon > 0$，存在严格正的权 $t$，使 $E_t$ 与欧氏空间 $bb(R)^n$ 的 Banach–Mazur 距离小于 $1 + epsilon$，且 $E_t$ 不含维数在 $2$ 与 $n - 1$ 之间的 $1$-可补子空间。]

#proof[若存在这样的子空间，其所在的坐标图使阻碍映射为零，故权落在坏权集合中；对所有坐标图取并集仍为零测集，而正权可取得任意小。]

#corollary[余维遮蔽][对每个 $k >= 1$ 存在只依赖 $k$ 的 $c > 1$，使每个维数 $n >= k + 2$ 都有这样的 $E_t$：余维数在 $1$ 到 $k$ 之间的每个子空间的相对投影常数至少为 $c$；这一性质经有限 $ell_infinity$-直和以统一常数传递，并给出有限维算子的不动点刚性。]

子空间是 $1$-可补的，当且仅当它是某个范数不超过 $1$ 的幂等算子的值域；实或复赋范空间中的一维子空间总是 $1$-可补的。有限维空间上压缩算子的 Cesàro 平均在算子范数下收敛，对幂有界算子更以 $O(1/N)$ 的速率收敛到值域为 $op("ker")(T - 1)$ 的投影。

设 $p$ 是半范数，若 $p(x) = 0$ 蕴含 $x = 0$，则称 $p$ 为定号的。有限维赋范空间上的定号半范数与原范数等价，因而连续、闭球紧。其关于内积的共轭半范数 $p^*(y) = sup lr(\{ lr(chevron.l x, y chevron.r) | p(x) <= 1 \})$ 满足 $abs(lr(chevron.l x, y chevron.r)) <= p(x) p^*(y)$。

#proposition[局部到整体的光滑性][设 $f$ 是有限维实内积空间的开凸集 $V$ 上的 $C^1$ 凸函数，$p$ 为定号半范数，$alpha >= 0$。则以下条件等价：$f$ 的梯度在 $V$ 上关于 $p$ 为 $alpha$-Lipschitz；在每点的 $p$-球上成立二次上界 $f(y) <= f(x) + lr(chevron.l nabla f(x), y - x chevron.r) + frac(alpha, 2) p(y - x)^2$。]

若局部二次上界只在开稠密集 $U$ 上成立，且 $U$ 中两点间的线段至多有限次离开 $U$,则梯度仍全局 $gamma$-Lipschitz；欧氏空间中只需在坐标全非零的开稠密集上验证。

三角模 $T$ 是 $[0, 1]$ 上单调、交换、结合并以 $1$ 为单位的二元运算。连续三角模可剩余化：$z <= R_T(x, y) <=> T(z, x) <= y$，并满足 $min(x, y) = T(x, R_T(x, y))$。距离分布函数是单调、左连续，并在 $-infinity$ 处趋于 $0$、在 $+infinity$ 处趋于 $1$ 的函数。

#definition[概率赋范空间][设 $X$ 为实向量空间，$T$ 为连续三角模。若每个 $theta(x, dot)$ 都是距离分布函数，$theta(x + y, t + r) >= T(theta(x, t), theta(y, r))$，并满足零元、对称性与数乘的通常条件，则称 $(X, theta, T)$ 为概率赋范空间。]

#theorem[概率赋范拓扑][由 $B(x, lambda, r) = lr(\{ y | 1 - lambda < theta(y - x, r) \})$ 生成的拓扑是 Hausdorff 且第一可数的，向量运算连续，且 $u_n -> xi$ 当且仅当对每个 $t > 0$ 有 $theta(u_n - xi, t) -> 1$。]

赋范空间上的标准概率范数 $theta(x, t) = t / (t + norm(x))$（$t > 0$）给出概率赋范空间，其诱导拓扑与原范数拓扑一致；阶跃型概率范数亦然，但它的闭球都不是闭集。把隶属函数与非隶属函数配对并改用三角余模，便得到直觉模糊赋范空间，其拓扑也与范数拓扑一致。

无限 Ramsey 定理保证：无限集的 $k$ 元子集的任意有限染色都有无限单色子集。扩张模型则是这样的基本序列，其有限线性组合的范数在保序选取子列时趋于稳定。

#theorem[扩张模型的存在与无条件性][实赋范空间中每个归一化弱零序列都有严格递增子列，它生成的扩张模型是归一化的基本序列，且删去任意多个坐标不增大范数；每个有界序列生成的扩张模型的闭线性张成在原空间中有限可表示。]

Mazur 选择定理给出无限维空间中的归一化基本序列。若紧 Hausdorff 空间 $K$ 的 Cantor–Bendixson 完美核为空（特别地，$K$ 可数紧），则 $C(K)$ 的每个闭无限维子空间都含有与 $c_0$ 线性同胚的闭子空间，因而不含无限维自反子空间；Cantor 空间上的连续函数空间则等距地包含每个可分实赋范空间。

== 弱紧生成空间、线性 2-赋范空间与 Tsirelson 空间的无条件基

设 $bb(K)$ 为非平凡赋范域，$X$ 为其上的半赋范空间。

#definition[弱紧生成空间][若存在在弱拓扑下紧的子集 $W subset X$，其 $bb(K)$-线性张成在 $X$ 中按范数稠密，则称 $X$ 是#emph[弱紧生成]的。]

#proposition[封闭性与典型例子][弱紧生成性对连续线性映射的稠密像（特别地对商空间）、有限直积、连续线性等价与线性等距同构封闭。实或复数域上每个可分半赋范空间与每个自反空间都是弱紧生成的；若弱紧算子 $T : E -> F$ 的像稠密，则 $F$ 也是弱紧生成的。]

对任意离散指标集 $Gamma$，空间 $C_0(Gamma, bb(K))$ 由零元与单位坐标向量见证，是弱紧生成的；实或复数域上它可分当且仅当 $Gamma$ 可数。在 $ell^1(Gamma)$ 中弱紧集恰为范数紧集（由序列弱紧性刻画与 Schur 性质），故其弱紧生成当且仅当 $Gamma$ 可数；而 $1 < p < infinity$ 时 $ell^p(Gamma)$ 自反，总是弱紧生成。于是不可数 $Gamma$ 上的 $C_0(Gamma)$ 给出弱紧生成但既不可分也不自反的例子。紧线性算子的值域总是可分的。

#definition[线性 2-赋范空间][设 $E$ 是 $bb(K)$ 上的向量空间。称 $E$ 为线性 2-赋范空间，如果其上给定二元映射，其值记作 $lr(|| x, y ||) in bb(R)$，满足：非负；$lr(|| x, y ||) = 0$ 当且仅当 $x$ 与 $y$ 线性相关；$lr(|| x, y ||) = lr(|| y, x ||)$；$lr(|| alpha x, y ||) = abs(alpha) lr(|| x, y ||)$；以及 $lr(|| x + y, z ||) <= lr(|| x, z ||) + lr(|| y, z ||)$。]

此类空间必满足反三角不等式，维数严格大于 $1$，且每个非零向量都被某个方向分离。

#lemma[Gähler 共线恒等式][设 $E$ 是实线性 2-赋范空间。若 $x, y, z$ 线性相关，则 $lr(|| x, y + z ||) = lr(|| x, y ||) + lr(|| x, z ||)$ 与 $lr(|| x, y - z ||) = lr(|| x, y ||) + lr(|| x, z ||)$ 至少有一个成立。若 $dim_bb(R) E = 2$，则该结论对任意三元组成立。]

固定一个方向 $b$，则 $x$ 对应的数 $lr(|| x, b ||)$ 是 $E$ 上的半范数。全体方向半范数在 $E$ 上生成 Hausdorff 拓扑；当 $bb(K)$ 为实或复数域时它使 $E$ 成为局部凸拓扑向量空间，而在有限维 Hausdorff 拓扑向量空间上它与原拓扑重合。若存在线性无关的 $y, z$ 使 $lr(|| u_m - u_n, y ||) -> 0$ 且 $lr(|| u_m - u_n, z ||) -> 0$，则称序列 $(u_n)$ 是 2-Cauchy 的；若对每个方向 $z$ 都有 $lr(|| u_n - x, z ||) -> 0$，则称它 2-收敛于 $x$。完备性按此定义，则完备赋范域上的二维空间以及实或复数域上的每个有限维线性 2-赋范空间都是 2-Banach 空间。二维实或复线性 2-赋范空间总是严格凸的。

#example[内积 2-范数与 Wronskian 2-范数][内积空间 $H$ 上有 Gram 型 2-范数 $lr(|| x, y ||) = sqrt(norm(x)^2 norm(y)^2 - abs(lr(chevron.l x, y chevron.r))^2)$。对单位向量 $u$ 有正交投影公式 $lr(|| x, u ||) = norm(x - lr(chevron.l u, x chevron.r) u)$，并成立 2-平行四边形恒等式 $lr(|| x + y, z ||)^2 + lr(|| x - y, z ||)^2 = 2 lr(|| x, z ||)^2 + 2 lr(|| y, z ||)^2$ 以及关于标准正交对的 Bessel 型下界及其变体。]

内积 2-赋范空间严格凸，其方向半范数拓扑与原范数拓扑一致，并且是 2-Banach 空间当且仅当 $H$ 完备；平面情形化为行列式的绝对值。维数 3 时取叉积的 $ell^infinity$ 范数，得到一个 2-Banach 但不严格凸的空间，说明二维的严格凸性结论是最优的。在特征零的域上，多项式 $f, g$ 的 Wronskian 恒为零当且仅当二者线性相关，且当次数均不超过 $n$ 时其次数不超过 $2n - 2$。White 取 $2n$ 个两两不同的节点 $t_k$，以 $sum_k abs(W(f, g)(t_k))$ 为 2-范数，使次数不超过 $n$ 的多项式空间成为 2-Banach 空间；$n = 1$ 时它严格凸。

把三角不等式换成 $lr(|| x + y, z ||) <= K (lr(|| x, z ||) + lr(|| y, z ||))$（$K >= 1$），即得拟 2-赋范空间；允许线性无关对上的取值为零，则得到伪拟 2-赋范空间。每个线性 2-赋范空间是 $K = 1$ 的拟 2-赋范空间。以有限个方向球 $lr(\{ x : forall z in F, lr(|| x, z ||) < r \})$ 的交为邻域基，得到自然的向量拓扑与平移不变的一致结构；序列收敛当且仅当它在每个方向上的 2-范数趋于零，非退化的拟 2-赋范空间上该拓扑是 Hausdorff 的，而在真正的线性 2-赋范空间上它与前述方向半范数拓扑重合。

下面转向 Tsirelson 空间。所用的概率工具是有限乘积空间上的有界差分不等式：若各坐标独立且均匀分布，且改变第 $i$ 个坐标使函数值改变不超过 $c_i$，则 $op("Pr")(f - op("E") f >= t) <= exp(-2 t^2 / sum_i c_i^2)$。

#theorem[Tsirelson 空间无条件基的置换唯一性][设 $bb(K)$ 为实数域或复数域，$T$ 为参数 $p = 1$ 的 Tsirelson 空间，$(e_n)$ 为其典范无条件基。则 $T$ 的每个规范化无条件 Schauder 基 $(u_n)$ 都与 $(e_n)$ 置换等价：存在置换 $pi$ 与只依赖于该基的常数 $C > 0$，使对任意有限集 $A subset bb(N)$ 与标量族 $(a_n)$，
$ C^(-1) norm(sum_(n in A) a_n e_(pi(n))) <= norm(sum_(n in A) a_n u_n) <= C norm(sum_(n in A) a_n e_(pi(n))). $]

#proof[取实部双正交系数 $b_(n j)$，令 $m(n)$ 为使前若干项之和达到 $1/2$ 的最小指标，把 $(n, m(n))$ 按字典序排成双射即得置换 $pi$。对每个 $n$ 至少捕获四分之一实部双正交质量的截断谓词 $Q$，相应的格最大函数控制 $norm(sum_(n in A) a_n u_n)$，其中上界由区间上的 $ell^1$ 型间隙估计与尾部 $ell^1$ 逼近化为平方函数估计，随机分割中的集中性则由上述有界差分不等式给出。下界方向依赖 $T$ 的反欧性、二型余型估计与无条件乘子估计，$1/2$-网用来处理不可分情形。]

== 赋范空间的几何、对偶与算子结构

设 $E$ 为实赋范空间。范数在非零向量 $x$ 处称为 Gâteaux 可微，若对每个方向 $h$，差商 $(norm(x + t h) - norm(x)) / t$ 当 $t -> 0$ 时有极限；称为 Fréchet 可微，若该极限由一个连续线性泛函给出。光滑性可用支撑泛函刻画：范数在 $x$ 处 Gâteaux 可微，当且仅当在 $x$ 处取值为 $norm(x)$ 的单位范数连续线性泛函唯一；Fréchet 可微则等价于对称差商 $(norm(x + h) + norm(x - h) - 2 norm(x)) / norm(h)$ 随 $h -> 0$ 趋于零。

#definition[$p$-对偶映射与局部一致凸性][
对 $p > 1$ 与 $x in E$，$p$-对偶集合定义为
$ J_p(x) = lr(\{ f in E^* | f(x) = norm(x) norm(f) and norm(f) = norm(x)^(p-1) \}) $。
范数光滑当且仅当每个 $J_p(x)$ 为单点，此时其唯一元素记作 $j_p(x)$。空间称为局部一致凸，若对单位向量 $x$ 与任意 $epsilon > 0$，存在 $delta > 0$，使闭单位球中满足 $norm(x - y) >= epsilon$ 的 $y$ 都有 $norm(x + y) <= 2 - delta$。
]

在光滑空间中，$j_p$ 由范数拓扑到弱星拓扑连续，$norm(x)^p / p$ 的方向导数为 $j_p(x)(h)$，严格凸性等价于 $p$-对偶映射严格单调。相应的 $p$-Bregman 距离
$ D_p(x, y) = norm(x)^p / p - norm(y)^p / p - j_p(y)(x - y) $
非负、连续，关于左变量凸且可微，并满足三点恒等式；在局部一致凸的光滑空间中，$D_p(u_n, x) -> 0$ 与 $u_n -> x$ 等价。其水平集有界且星形，内积空间中化为 $norm(x - y)^2 / 2$，$p$-凸性则由下界 $C norm(x - y)^p / p <= D_p(x, y)$ 刻画。

凸性之间存在层级：一致凸蕴含完全 $k$-旋转（$k >= 2$），后者又蕴含严格凸；完全 $k$-旋转对 $k$ 单调，并对子空间与线性等距封闭。

#theorem[Fan–Glicksberg 定理][
设 $E$ 为实 Banach 空间，$k >= 1$。若 $E$ 完全 $k$-旋转，即闭单位球中任何满足 $norm(sum_(i=1)^k x_(n i)) -> k$ 的序列 $x_n$ 都依范数收敛，则 $E$ 自反。
]
#proof[完全 $k$-旋转使单位球中的任意序列可抽出范数收敛的子列，从而单位球弱序列紧；再由 Eberlein–Šmulian 定理得到自反性。]

范数弱序列下半连续；实直线局部一致凸且具有 Kadec–Klee 性质（弱收敛加范数收敛蕴涵范数收敛），$l^1$ 因 Schur 性质也具有该性质，却不是局部一致凸的。

Birkhoff–James 正交 $x perp_B y$ 意为对一切实数 $t$ 有 $norm(x) <= norm(x + t y)$。光滑空间中它由 Lumer 半内积刻画。

#theorem[Blanco–Turnšek–Wójcik 定理][
设 $X, Y$ 为 $bb(R)$ 或 $bb(C)$ 上的赋范空间，$V : X -> Y$ 为非零的线性或共轭线性映射。若 $V$ 保持 Birkhoff–James 正交，则 $V$ 单射，且是某个线性等距的标量倍。
]

有限维实 $l^p$ 空间（$1 < p < infinity$）的范数光滑，正交性可由坐标显式判别。若单位球面上任意 $u, v$ 满足 $(u + v) perp_B (u - v)$，则范数满足平行四边形恒等式，从而 $E$ 是内积空间，其逆亦然；此时 Birkhoff–Thales 圆恰是以中点为心的球面。

Maligranda 的 $p$-角距离 $alpha_p[x, y] = norm(norm(x)^(p-1) x - norm(y)^(p-1) y)$ 统一了 Clarkson 角距离（$p = 0$）与范数度量（$p = 1$），幂径向映射满足 $norm(phi_p(x)) = norm(x)^p$、正齐次性与乘法复合律。$p > 1$ 时有 $alpha_p[x, y] <= p max(norm(x), norm(y))^(p-1) norm(x - y)$；$0 < p < 1$ 时 Byström 的最佳估计为 $alpha_p[x, y] <= 2^(1-p) norm(x - y)^p$，等号在 $y = -x$ 时成立。

下面转向算子。

#theorem[Hilding–Casazza–Christensen 扰动定理][
设 $E$ 为 $bb(R)$ 或 $bb(C)$ 上的 Banach 空间，$T : E -> E$ 线性且不必预先连续。若存在 $alpha < 1$ 与 $0 <= beta < 1$，使对一切 $x$ 有
$ norm(T x - x) <= alpha norm(x) + beta norm(T x) $，
则 $T$ 是连续线性同构，并且
$ (1 - alpha) / (1 + beta) norm(x) <= norm(T x) $，$ norm(T^(-1)) <= (1 + beta) / (1 - alpha) $。
]
#proof[假设直接给出逐点上下界，故 $T$ 连续且有界下方；单射与闭值域合起来给出满射性，逆算子的范数估计随即由同一不等式对换 $x$ 与 $T x$ 得到。]

有界下方与单射且值域闭等价。常数在二维欧氏空间上同时最佳，在 $(alpha, beta) = (1, 0)$ 处结论失效。压缩投影 $P$ 的值域等于其不动点集；实赋范空间中，$P$ 与 $op("id") - P$ 皆压缩且 $norm(2 P - op("id")) <= 1$，当且仅当 $P$ 是某个保范线性对合 $U$ 的半和。实内积空间中的压缩投影自动正交。

#theorem[Banach–Saks 定理][
实 Hilbert 空间具有一致 Banach–Saks 性质；一致凸空间以及对偶一致凸的 Banach 空间具有 Banach–Saks 性质；对 $1 < p < infinity$，空间 $L^p(mu)$ 亦然。
]
#proof[前两者分别由 Hilbert 空间中 Gram 矩阵的估计与一致凸性给出的平均值增量论证得到；对偶一致凸的情形经由对偶映射在闭球上的一致连续性化为同一论证。]

#theorem[Mazur 基本序列定理][
每个无限维实 Banach 空间含有闭子空间，其上存在归一化 Schauder 基，且坐标泛函的范数一致有界；特别地，每个无限维实 Banach 空间含有归一化基本序列。
]
#proof[用 Riesz 引理逐次选取与已张成的有限维子空间几乎正交的单位向量，并保持坐标泛函范数的几何控制，再取一个保证部分和投影一致有界的子列。]

部分和投影一致有界时，沿自由滤子的基自动成为 Schauder 基，坐标泛函在解析滤子下自动连续。含无条件基且具有 Schur 性质的空间是 $l^1$-饱和的。

#lemma[Bourgain 引理][
非平凡实赋范空间的闭单位球中，任何非空相对弱开集都含有单位球的有限个切片的一个凸组合。
]

最后是对偶与等距。Banach–Alaoglu 定理给出 $E$ 到 $C(B_(E^*), bb(R))$ 的线性等距嵌入；紧算子空间等距嵌入到 $B_(X^(**)) times B_(Y^*)$ 上的连续函数空间，Ruess–Stegall 定理刻画其对偶单位球的端点。有限维 $l^2$ 乘积的对偶是各因子对偶的 $l^2$ 乘积；当 $F$ 有限维时，$E^*$ 与 $F^*$ 的完备射影张量积线性等距同构于完备内射张量积 $E ⊗ F$ 的对偶。实 Banach 空间的基数等于其拓扑密度的 $aleph_0$ 次幂；满射的 $d$-等距在一致距离 $2 d$ 之内贴近某个满射线性等距。

== 赋范空间的几何：正交性、凸性与光滑性

设 $Y$ 为 $bb(R)$ 或 $bb(C)$ 上的向量空间，函数 $rho : Y -> bb(R)$ 称为 Nakano 模，若它非负、忠实（$rho u = 0 <=> u = 0$）、在模为 $1$ 的数乘下不变，且对 $a, b >= 0$、$a + b = 1$ 满足 $rho (a u + b v) <= rho u + rho v$。凸性给出径向单调性与次齐次性，并由此得到有限凸组合的 Jensen 型不等式；集合 $Y_rho = lr(\{ u in Y | rho (t u) -> 0, t -> 0 \})$ 是 $Y$ 的子空间。若存在 $tau > 0$ 使 $rho (s u) <= tau rho u$ 对一切 $u in Y_rho$ 成立，则称 $rho$ 满足 $Delta_s$ 条件；此时迭代可得 $rho (s^k u) <= tau^k rho u$，在非平凡的凸模空间上必有 $s <= tau$。赋范空间的范数是凸模，其 $Delta_s$ 条件可取常数 $tau = s$，模意义下的完备性则等价于通常的完备性。

正交性是研究几何的主要手段。

#definition[Birkhoff–James 正交与等腰正交][设 $E$ 为半赋范空间。称 $x$ 与 $y$ Birkhoff–James 正交，若对一切标量 $c$ 有 $norm(x) <= norm(x + c y)$；称二者等腰正交，若 $norm(x + y) = norm(x - y)$。]

Roberts 正交（对一切 $c$ 有 $norm(x + c y) = norm(x - c y)$）蕴含等腰正交，在实空间中也蕴含 Birkhoff–James 正交；线性等距保持并反射这些关系。

#theorem[James 对偶集刻画][在赋范空间 $E$ 中，$x$ 与 $y$ Birkhoff–James 正交，当且仅当存在连续线性泛函 $f$，使 $norm(f) = 1$、$f x = norm(x)$ 且 $f y = 0$。]

由此可得：非零泛函 $f$ 在非零向量 $x$ 处达到算子范数，当且仅当 $x$ 与 $op("ker") f$ 中每个向量 Birkhoff–James 正交。在内积空间中，Birkhoff–James 正交（实情形下等腰正交亦然）化为内积为零；但一般不对称，例如上确界范数下 $bb(R)^2$ 中的 $(1,1)$ 与 $(1,0)$。

#theorem[$L^p$ 中的正交与勾股型不等式][设 $1 < p < infinity$，$f, g in L^p (mu; bb(C))$。则 $f$ 与 $g$ Birkhoff–James 正交，当且仅当 $integral |f|^(p-2) overline(f) g dif mu = 0$。此时 $norm(f + g)^2 <= norm(f)^2 + (p-1) norm(g)^2$（$2 <= p$），而 $1 < p <= 2$ 时不等号反向。]

$p$ 次幂的对应不等式及其变体同样成立。

凸性与光滑性互为对偶。实赋范空间 $E$ 称为超自反，若它线性同胚于某个一致凸空间；一致凸空间必超自反，完备的超自反空间由 Milman–Pettis 定理自反。若一族空间的凸性模量在 $(0, 2]$ 上有共同的严格正下界，则其 $ell^2$ 直和与 $L^2(mu; E)$ 一致凸，并由此得到有界轨道不动点与唯一 Chebyshev 中心的存在性。

光滑性由范数的方向导数刻画。记 $tau_+(x, y) = op("inf")_(t > 0) (norm(x + t y) - norm(x)) / t$，$tau_-$ 类似地取上确界。

#theorem[Ascoli–Mazur 表示定理][对每个 $gamma in [tau_-(x, y), tau_+(x, y)]$，存在 $f$ 满足 $norm(f) <= 1$、$f x = norm(x)$、$f y = gamma$；并且 $tau_+(x, y)$ 是所有此类 $f$ 的 $f y$ 的最大值。]

称 $E$ 的范数光滑，若每个 $x$ 的赋范泛函至多一个。James 定理断言：范数光滑当且仅当 Birkhoff–James 正交对右加法封闭。对偶空间严格凸蕴含原空间光滑，反之在自反空间中二者等价；更精确地，若 $1/p + 1/q = 1$，则 $E$ 的模 $p$ 凸性等价于其对偶的 $q$ 光滑性。$L^p$ 空间在 $1 < p < infinity$ 时是 $op("max")(p, 2)$ 凸、$op("min")(p, 2)$ 光滑的。

非阿基米德情形另行处理。设 $K$ 为超度量赋范域，$X$ 为其上的赋范空间；称双线性配对 $B$ 为 $p$ 进内积，若它非退化且满足 $norm(B x y) <= norm(x) norm(y)$。若 $B x x = B y y = 1$，则 $B (x - y) (x - y) = 2 - 2 B x y$，从而 $norm(2 - 2 B x y) <= norm(x - y)^2$。当 $K$ 与 $X$ 皆完备时称 $X$ 为 $p$ 进 Hilbert 空间；上确界范数下的有限乘积 $K^d$ 与离散指标集上消失于无穷的族空间 $c_0 (I, K)$ 都是这样的例子。

其余方向上的结果可以概括如下。Rainwater 定理指出：赋范空间中的有界序列弱收敛，当且仅当它在强对偶单位球的每个极端点上逐点收敛；这一结论由 Simons 不等式导出。Opial 性质、一致 Kadec–Klee 性质与近一致凸性彼此相关：实 Banach 空间近一致凸，当且仅当它自反且具有一致 Kadec–Klee 性质。Kadets 定理断言每个可分实 Banach 空间都容许 $(1 + epsilon)$ 等价的局部一致凸范数。此外，在拟赋范空间上，Aoki–Rolewicz 重赋范把模 $K$ 的拟范数换成等价的 $p$ 范数，其中 $p = op("log") 2 / op("log") (2 K)$。

== 弱紧性、弱星闭性与光滑模

设 $E$ 为 $bb(R)$ 或 $bb(C)$ 上的赋范空间。$E$ 上的弱拓扑是使全体连续线性泛函连续的最粗拓扑，$E^*$ 上的弱星拓扑是使赋值 $f mapsto f(x)$ 连续的最粗拓扑；二者都粗于相应的范数拓扑，故弱星闭集必范数闭。以下用 $op("co")(A)$ 记凸包，$overline(op("co")(A))$ 记其范数闭包。

弱拓扑与范数拓扑的差距由维数决定。无限维时，任意有限多个连续线性泛函的公共核含非零向量，故任一点的弱邻域都包含一条仿射直线，因而无界。由此开单位球不是弱开集，弱拓扑不满足第一可数性。

对实赋范空间，下列条件彼此等价：$E$ 有限维；恒等映射从弱拓扑到范数拓扑连续；弱开集与范数开集相同；弱拓扑可度量化。有限维时两个拓扑相同；无限维时上述构造说明弱邻域无界，故各条件均不成立。

把标量域换成实数不改变弱拓扑，故弱紧性在两种标量下等价，弱紧集的平衡包仍弱紧。

#theorem[Krein–Šmulian 弱紧性定理][设 $E$ 为 Banach 空间，$A subset E$ 的弱闭包弱紧。则 $op("co")(A)$ 的弱闭包弱紧，范数闭凸包 $overline(op("co")(A))$ 弱紧；$A$ 的绝对凸包及其范数闭包同样弱紧。]

#proof[关键是可分约化：在由 $A$ 生成的可分闭子空间中，利用强 Fréchet–Urysohn 性质取出逼近序列，再由完备性得到极限；绝对凸包的情形由前两者的结果组合而成。]

完备性不可省：$ell^2(bb(N); bb(R))$ 中有限支撑序列张成的子空间不完备，其中 ${0} union lr(\{ (n+1)^(-1) e_n \})$ 范数紧，但其凸包的弱闭包不弱紧。

#theorem[自反性的弱星刻画][赋范空间 $E$ 是自反的 Banach 空间，当且仅当 $E^*$ 的每个范数闭线性子空间在弱星拓扑中闭。]

自反时 $E^*$ 上的弱星拓扑与弱拓扑重合，范数闭子空间由 Hahn–Banach 定理是弱闭的；反之，若自然嵌入非满射，分离定理便给出一个范数闭而非弱星闭的子空间。

该条件对 $ell^2(bb(N); bb(R))$ 与有限维复空间成立，对 $ell^1(bb(N); bb(R))$ 及上述不完备子空间不成立。

弱紧集还具有强 Fréchet–Urysohn 性质：若 $X subset E$ 弱紧，$S_n$ 是递减的集合列且 $S_n subset X$，点 $a$ 属于每个 $S_n$ 的弱闭包，则经 Whitley 的可分约化与对角抽取，存在 $u_n in S_n$ 弱收敛于 $a$，且相应范数序列同时收敛。

其推论是：自反实赋范空间中范数为 1 的连续线性泛函在某单位向量处达到范数；无限维自反空间存在弱星收敛于 0 的单位泛函列，有限维空间则不然。

弱星零序列的另一来源是 Krein–Krasnoselskii–Milman 倾斜引理：若 $W$ 有限维且 $op("dim") W < op("dim") V$，则 $V$ 中有单位向量 $e$ 使 $op("dist")(e, W) = 1$，并有范数为 1 的泛函在 $W$ 上为零、在 $e$ 取 1。由此得到 Day 定理：无限维可分赋范空间都有 Auerbach 系统 $(e_n, f_n)$，其中 $f_n$ 弱星收敛于 0；有限维空间不可能有可数的 Auerbach 系统。范数有界的弱星零序列在紧子集上一致收敛于 0。

光滑性由模度量。设 $E$ 为实半赋范空间，$B_E$ 为闭单位球，光滑模为
$ rho_E(tau) = sup_(x, y in B_E) lr(( frac(norm(x + tau y) + norm(x - tau y), 2) - 1 )). $
它是凸函数且在 $[0, infinity)$ 上单调不减；等距嵌入增大光滑模，等距同构保持它，子空间继承此性质。若
$ lim_(tau -> 0^+) frac(rho_E(tau), tau) = 0 $
则称 $E$ 一致光滑。对偶地，$q$-一致凸要求存在 $C > 0$ 使 $delta_E(epsilon) >= C epsilon^q$（$0 < epsilon <= 2$），$p$-一致光滑要求存在 $K > 0$ 使 $rho_E(tau) <= K tau^p$（$tau > 0$）；前者蕴含一致凸，$p > 1$ 时后者蕴含一致光滑。实内积空间 2-一致凸且 $p$-一致光滑（$1 < p <= 2$）；$bb(R)^2$ 上的上确界范数对任何 $q$ 都不是 $q$-一致凸的。

#theorem[Lindenstrauss 对偶公式][设 $E$ 为非平凡赋范空间，则对 $tau >= 0$ 有
$ rho_(E^*)(tau) = sup_(epsilon in [0, 2]) lr(( frac(tau epsilon, 2) - delta_E(epsilon) )), $
且双对偶上的光滑模与 $rho_E$ 相同。特别地，$E^*$ 一致光滑当且仅当 $E$ 一致凸，$E$ 一致光滑当且仅当 $E^*$ 一致凸。]

#proof[把两个模写成单位球上极值函数的 Legendre–Fenchel 共轭即得第一式；双对偶不变性由 $E$ 在其双对偶中范数稠密及等距嵌入对光滑模的单调性推出。]

于是有 Milman–Pettis 定理：一致光滑的 Banach 空间自反。含两个正交单位向量的内积空间满足 $rho(tau) = sqrt(1 + tau^2) - 1$，而 $bb(R)^2$ 上的上确界范数给出 $rho(tau) = abs(tau)$，不是一致光滑的。

若存在 $D >= 1$ 使 $norm(x + y)^2 + norm(x - y)^2 <= 2 norm(x)^2 + 2 D norm(y)^2$ 对一切 $x, y in E$ 成立，则称 $E$ 为 $(2, D)$-光滑。此时 $rho_E(tau) <= sqrt(1 + D tau^2) - 1$，故 $E$ 一致光滑且范数光滑，并对 $x$ 的归一化对偶泛函 $f$ 有 $norm(x + y)^2 <= norm(x)^2 + 2 f(y) + D norm(y)^2$。实数轴是 $(2, 1)$-光滑的，$L^p$（$2 <= p < infinity$）是 $(2, p-1)$-光滑的，上确界范数下的 $bb(R)^2$ 则对任何 $D$ 都不是。

最后设 $mu : bb(R) -> bb(R)$ 在 $[0, infinity)$ 上连续、严格递增、$mu(0) = 0$ 且趋于无穷，令 $Phi_mu(t) = integral_0^t mu(s) dif s$。称 $J : E -> E^*$ 为 $mu$-对偶映射，若 $J(x)(x) = norm(x) mu(norm(x))$ 且 $norm(J(x)) = mu(norm(x))$。Asplund 的次梯度不等式为 $J(x)(z - x) <= Phi_mu(norm(z)) - Phi_mu(norm(x))$。

#theorem[Gossez–Lami Dozo 不等式][设实赋范空间 $E$ 存在弱连续的对偶映射，即有规范函数 $mu$ 与 $mu$-对偶映射 $J$，把弱收敛序列映为弱星收敛序列。若 $u_n$ 弱收敛于 $x_0$ 且 $y != x_0$，则
$ op("limsup")_(n -> infinity) norm(u_n - x_0) < op("limsup")_(n -> infinity) norm(u_n - y). $]

证明只需对 $u_n - y$ 与 $u_n - x_0$ 应用次梯度不等式，取上极限并利用 $J(u_n)$ 的弱星极限。

对下极限有相应的 Opial 型严格不等式。该性质对等距嵌入与子空间封闭：$ell^p$（$1 < p < infinity$）存在弱连续对偶映射，而带上确界范数的 $ell^2 times bb(R)$ 因不满足 Opial 性质而不存在。

== 赋范空间的直和、增广模与局部一致圆性

设 $bb(K)$ 为非平凡赋范域，$iota$ 为指标集，$(X_i)_(i in iota)$ 为一族赋范 $bb(K)$-向量空间。

#definition[代数 $ell^1$-直和][
代数 $ell^1$-直和 $ell^1(iota; X)$ 由有限支撑的族 $x=(x_i)_(i in iota)$ 组成，其范数为 $norm(x)=sum_(i in iota) norm(x_i)$。
]

每个元素都是其坐标向量的无条件和，而线性映射由它在各坐标嵌入上的取值唯一决定。坐标嵌入与坐标投影都是连续的，有限块投影的值域与相应的有限直和等距同构；重排指标、逐坐标作用以及乘积指标上的结合也给出等距同构。由一族范数有界的连续线性映射 $phi_i : X_i -> M$ 可唯一诱导出 $ell^1(iota; X) -> M$ 的连续线性映射，其范数为 $sup_i norm(phi_i)$，因此收缩映射族与收缩映射一一对应，直和成为赋范空间范畴中的余积。有限指标集时它与 $ell^1$ 乘积空间等距同构；一般情形下，自然嵌入到完备的 $ell^1$-直和是稠密等距嵌入却非满射，故代数直和通常不完备。张量积在直和上按坐标分配。

#theorem[直和的对偶][
设 $1 <= q < infinity$，$p$ 为 $q$ 的 Hölder 共轭指数，$bb(K) in lr(\{ bb(R), bb(C) \})$。配对 $chevron.l a, x chevron.r = sum_i a_i (x_i)$ 给出等距同构
$ ell^p (iota; X_i^*) tilde.equiv (ell^q (iota; X_i))^* . $
当 $q=1$ 时，代数直和与完备直和的对偶都同 $ell^infinity (iota; X_i^*)$ 等距同构。
]
#proof[坐标泛函的范数不超过原泛函的范数，在有限集上应用 Hölder 不等式即得所需的范数估计，再用有限支撑的元素逼近任意元素。]

该同构还给出单位向量上的等号情形：若 $norm(x)=norm(g)=1$ 且 $op("Re") sum_i g_i (x_i) = 1$，则每个坐标上都达到等号。

#theorem[直和的一致凸性][
设 $1 < p < infinity$，$(E_i)_(i in iota)$ 为一族实赋范空间。若它们的凸性模在 $(0,2]$ 上有共同的正下界，则 $ell^p(iota; E)$ 一致凸；常值族与标量序列空间都是其特例。若各 $E_i$ 完备，则 $ell^p(iota; E)$ 自反。
]
#proof[把各坐标上的幂平均改进与 Clarkson 型不等式逐坐标求和，再用有限支撑的元素逼近任意元素。]

以下设 $Lambda$ 为含幺结合 $bb(K)$-代数，$tau : Lambda -> bb(K)$ 为增广。增广赋范模是赋范 $bb(K)$-向量空间 $M$ 带有相容的左 $Lambda$-作用，且该作用经 $tau$ 还原为标量乘法，即 $a dot x = tau(a) x$，因而 $norm(a dot x) = norm(tau(a)) norm(x)$。把区间 $[c,d]$ 在内点 $xi$ 处分成左右两半，并记下两半与整体之间的保序双射及权重 $w_0, w_1$，便得到一个剖分测度空间，其测度为 Lebesgue 测度。坐标立方体 $[c,d]^n$ 赋予乘积测度 $mu^n$，每个布尔向量标记一个子立方体，其权重为各坐标权重的乘积；拼接算子 $gamma_xi$ 把 $2^n$ 个函数按子立方体拼成一个，它是连续线性的。积分 Banach 模范畴 $cal(A)^p_Lambda$ 的对象是赋范增广模 $N$ 连同一个标记点 $v$ 与一个把 $2^n$ 个元素合并起来的运算 $delta$，态射是保持这两者的连续线性映射。

#theorem[阶梯函数的稠密性与初对象][
设 $1 <= p < infinity$。由二进剖分递归得到的各层阶梯函数子模 $E_u$ 的并在 $L^p(mu^n; bb(K))$ 中稠密，而 $L^p(mu^n; bb(K))$ 连同标记点与拼接运算成为 $cal(A)^p_Lambda$ 的初对象：对每个对象 $(N, v, delta)$ 存在唯一的态射。
]
#proof[在各层利用子立方体与整体立方体之间的保序双射递归地定义取值映射，稠密性保证它唯一地延拓到整个 $L^p$ 空间。]

由此，到标量对象 $(bb(K), mu^n([c,d]^n), m)$ 的唯一态射恰为 Bochner 积分；在一维 Lebesgue 情形，它与 $[c,d]$ 上的区间积分一致。

最后设 $E$ 为实赋范空间。单位支撑集由满足 $norm(f)=1$ 与 $f(x)=1$ 的泛函组成，由泛函和向量确定的切片分别为 $S(B(E), f, alpha)$ 与弱\* 切片 $S(B(E^*), x, alpha)$。球面凸性模与切片直径的界把一致凸性同弱\* 切片几何联系起来。Mazur 交性质要求每个非空闭有界凸集被某个闭球包含而把给定的点排除在外；其对偶刻画由弱\* 半切片点给出，一致形式对应弱\* 单位球的一致半切片性质，另有超平面形式及其变体。

#definition[几乎局部一致圆点][
设 $x in E$，$norm(x)=1$。若对单位球内的序列 $u_n$ 与对偶单位球内的序列 $f_m$，只要
$ lim_(m -> infinity) liminf_(n -> infinity) f_m ((u_n + x)/2) = 1 $
就有 $u_n -> x$，则称 $x$ 为几乎局部一致圆点；把范数收敛换成弱收敛得到弱几乎局部一致圆点，对偶地得到弱\* 版本。
]

局部一致凸空间的每个单位向量都是几乎局部一致圆点，而后者又是弱版本；球面圆点是单位球的端点，严格凸空间的每个单位向量都是球面圆点。

#theorem[圆点的对偶刻画][
设 $x'$ 为 $E^*$ 的单位向量。$x'$ 是对偶单位球的球面圆点、$x'$ 是弱\* 几乎局部一致圆点，以及用渐近赋范序列、无界嵌套球序列与半空间给出的条件，这六种刻画彼此等价。类似地，单位向量 $x$ 的近圆性与弱紧型几乎局部一致圆性可由双对偶中的八种条件互相刻画。
]
#proof[关键是：若一个有界序列的弱\* 聚点都落在 $E$ 的标准像中，则它有弱收敛子列；其余等价由范数可达与分离论证互相推出。]

== 常微分方程的存在性、比较原理与长期行为

设 $E$ 为实 Banach 空间。本节围绕自治方程 $Z'(t) = P(Z(t))$ 展开，并兼顾非自治、线性与分数阶情形。当右端只在解的轨迹上实解析时，局部理论可由优级数法直接建立。

#theorem[解析 Cauchy 定理][设 $P$ 在 $z_0$ 处实解析。则对任意 $t_0$，存在 $delta > 0$ 及定义在 $(t_0 - delta, t_0 + delta)$ 上的实解析曲线 $Z$，满足 $Z(t_0) = z_0$ 与 $Z' = P compose Z$；这样的解芽唯一。若解在紧区间 $[a, b]$ 上连续且满足方程，则它在 $(a, b)$ 上实解析，并可延拓为包含 $[a, b]$ 的开邻域上的实解析解。]

#proof[在 $z_0$ 的邻域内取收敛幂级数作为控制级数，构造优级数方程并由压缩映射原理求解；唯一性来自同一控制级数给出的差估计。紧区间上的结论由局部定理沿有限覆盖粘合得到。]

右端的解析性不可去掉：标量场 $P(z) = 2 sqrt(abs(z))$ 连续但非解析，零解与 $t mapsto (max(t, 0))^2$ 同为初值问题的解。在有限维空间上，解析向量场的流对初值与时间联合实解析；有界局部 Lipschitz 向场则生成整体流，满足加法法则、时间反演与联合连续性。右端仅连续时，Euler 折线与紧性给出标量情形的 Peano 存在定理；若时间可测、空间连续且被 $L^1$ 函数控制，则 Carathéodory 理论适用。

#theorem[Carathéodory–Peano 存在定理][设 $f(t, x)$ 关于 $t$ 可测，关于 $x$ 几乎处处连续，并被可积函数 $m$ 控制。则从任意初值出发存在连续曲线 $x$，使 $x(t) = x_0 + integral_(t_0)^t f(s, x(s)) dif s$。若进一步有几乎处处非负的可积权 $k$ 使 $norm(f(t, p) - f(t, q)) <= k(t) norm(p - q)$，则解唯一，且相邻解之差满足 $L^1$ 型 Grönwall 估计。]

#proof[存在性由 Nemytskii 算子的可积性与逐次逼近的紧性得到；唯一性对差函数应用积分 Grönwall 不等式。]

对于集合值右端，下半连续且取值非空紧有界时，即使速度集非凸，Bressan 定理仍保证有限维空间中的局部解存在。对标量非自治方程，上下栅栏围成的反漏斗给出解的存在性；当其宽度趋于零且右端关于状态单调不减时解唯一。平面自治场若经 Dulac 函数加权后散度定号，则由 Green 公式排除简单闭轨。

比较原理是非线性估计的核心。设 $omega$ 在 $[0, infinity)$ 上连续、单调不减，$omega(0) = 0$，且在正半轴上严格为正。

#definition[Osgood 模][若对每个 $delta > 0$ 都有 $integral_0^delta 1 / omega(r) dif r = infinity$，则称 $omega$ 为 Osgood 模。]

#theorem[比较原理][设 $u, alpha, beta$ 在 $[a, b]$ 上连续，$beta >= 0$，且 $u(t) <= alpha(t) + integral_a^t beta(s) u(s) dif s$。则 $u(t) <= alpha(t) + integral_a^t beta(s) alpha(s) op("exp")(integral_s^t beta) dif s$；当 $alpha$ 单调不减时，$u(t) <= alpha(t) op("exp")(integral_a^t beta)$。若 $u(t) <= c + integral_a^t beta(s) omega(u(s)) dif s$，则 $u$ 被 $Omega^(-1)(Omega(c) + integral_a^t beta)$ 控制，其中 $Omega(r) = integral_(r_0)^r 1/omega$。特别地，当 $omega$ 为 Osgood 模时，这样的 $u$ 恒为零。]

#proof[线性情形由积分因子得到；非线性情形对 $Omega(u)$ 应用线性估计。后一结论的证明与向量场满足 Osgood 型 Lipschitz 条件时的解唯一性相同。]

由此得到 Osgood 唯一性定理及其在区间、半直线与全直线上的变体；线性模 $r mapsto L r$ 满足条件，而 $r mapsto 2 sqrt(r)$ 不满足，并对应 Peano 分支反例。权函数只需可积时结论仍成立，凹模与可测函数的情形亦然。$L^1 + L^infinity$ 型导数条件则推出半直线上一致连续，从而由广义 Barbalat 引理得到可积解趋于零。

线性理论具有完整的常数变易表示。设 $A(t)$ 为局部可积的有界线性算子族。

#theorem[线性传播子与常数变易][存在传播子 $U(t, s)$，满足 $U(t, t) = 1$、$U(t, r) U(r, s) = U(t, s)$，并关于 $t$ 几乎处处满足 $partial_t U(t, s) = A(t) U(t, s)$。对 $y' = A(t) y + g(t)$、$y(t_0) = x_0$，其唯一整体解为 $y(t) = U(t, t_0) x_0 + integral_(t_0)^t U(t, s) g(s) dif s$。]

#proof[传播子由压缩映射逐段构造，反向传播子给出逆；常数变易公式对两类解的差应用 Grönwall 不等式即得等价性与唯一性。]

周期系数下，单值矩阵的特征值刻画 Floquet 乘子。二阶标量方程 $y'' = q y$ 的温和解由初值唯一确定，其 Wronskian 守恒；四阶双二次方程在 $b < 0$ 时分解为两个 Helmholtz 算子之积，解由双曲与三角四模态唯一表示。相应的高阶 Taylor 步由迭代 Lie 导数给出，并具有 $O(abs(h)^(k+1))$ 的余项估计。

长期行为由 Lyapunov 方法与平均法控制。径向无界的 Lyapunov 函数保证解的整体存在与有界性，严格耗散时得到 Barbashin–Krasovskii 全局渐近稳定性；其正向不变集由切锥的内向条件刻画。正定函数的正向漂移则给出 Chetaev 不稳定性。含小参数 $epsilon$ 的快变场在有限时间 $[0, epsilon^(-1)]$ 上与平均场之差为 $O(sqrt(epsilon))$，在 Hurwitz 平衡点附近则给出无限时间吸引。Caputo 分数阶方程等价于弱奇异 Volterra 方程，在全局 Lipschitz 漂移下整体唯一可解，其线性解由 Mittag–Leffler 函数表示，并满足比较原理与极值原理。沿 Filippov 解，局部 Lipschitz 函数的 Clarke Lie 导数给出非光滑链式法则。

== 常微分方程的比较、不变性与线性稳定性

设 $E$ 为实赋范空间。曲线在紧区间上绝对连续，指它可表示为其几乎处处导数的积分；两条绝对连续曲线的内积仍绝对连续，并满足乘积法则与微积分基本定理。全文以 $integral_s^t$ 记区间积分。

#definition[常数速率的 Grönwall 上界][对 $delta, K, epsilon, x in bb(R)$，令 $G(delta, K, epsilon, x) = delta e^(K x) + epsilon integral_0^x e^(K (x - s)) dif s$。当 $delta, epsilon, x >= 0$ 时，$G$ 关于 $delta$、$epsilon$ 与 $K$ 单调不减，且 $G <= e^("max"(K, 0) x) (delta + epsilon x)$；当 $K <= 0$ 时进一步有 $G <= delta e^(K x) + epsilon x <= delta + epsilon x$。]

#lemma[Grönwall 比较][设 $u$ 在 $[t_0, t_1]$ 上绝对连续，$a, b$ 在其上可积，且几乎处处有 $u'(t) <= a(t) u(t) + b(t)$。则 $u(t) <= u(t_0) e^(integral_(t_0)^t a(r) dif r) + integral_(t_0)^t e^(integral_s^t a(r) dif r) b(s) dif s$。在内积空间中，若 $u$ 连续且有右导数，$norm(u(a)) <= delta$，并对所有 $s$ 有 $chevron.l u(s), u'(s) chevron.r <= alpha norm(u(s))^2 + epsilon norm(u(s))$，其中 $epsilon >= 0$，则 $norm(u(t)) <= e^("max"(alpha, 0) (t - a)) (delta + epsilon (t - a))$。]

#proof[第一式由对 $u(t) e^(- integral_(t_0)^t a)$ 求导并积分得到；第二式先对平方范数应用同一论证，再取平方根，速率的三种符号统一为上述包络。]

#theorem[箱体与质量单纯形的不变性][设 $iota$ 为有限指标集，$l <= u$，且 $v(t, x)$ 对 $t$ 连续、在闭超立方体 $Q = lr(\{ x | forall i, l <= x_i <= u \})$ 上对 $x$ 一致 $L$-Lipschitz，并在 $Q$ 的每个边界面指向内部。则对任意 $x_0 in Q$ 与紧区间 $[a, b]$，初值问题 $x' = v(t, x)$ 在 $[a, b]$ 上有唯一解，且解始终留在 $Q$ 内。若 $v$ 的各分量之和恒为零，并在非负象限的边界指向内部，则质量单纯形 $lr(\{ x | (forall i, 0 <= x_i) and sum_i x_i = N \})$ 正向不变；该单纯形紧，并含于闭超立方体 $lr([0, N])^iota$。]

#proof[对到达边界的分量用单侧导数与 $L$-Lipschitz 条件作比较即可阻止越界；把各分量相加得质量守恒，结合非负象限的不变性即得单纯形的不变性。存在唯一性由一致 Lipschitz 条件与紧集上的 Grönwall 界给出。]

右端受到扰动时，两条轨道的差满足 $norm(x(t) - y(t)) <= G(norm(x(a) - y(a)), L, delta, t - a)$，其中 $delta$ 控制扰动的范数；线性方程的反向终值问题有同一形式的界。常时滞方程 $u'(t) = f(t, u(t), u(t - tau))$ 在 $[-tau, 0]$ 上给定连续初值历史后，若 $f$ 联合连续且在每个紧区间上一致 Lipschitz，则逐步法给出有限时域与半直线上的唯一解。

#lemma[加权对数范数][设 $P$ 为正定实对称矩阵，$A$ 为同阶实方阵。$A$ 关于 $P$ 的加权对数范数是使 $P A + A^T P <= (2 b) P$ 成立的最小实数 $b$；等价地，$mu_P(A) <= b$ 当且仅当 $(2 b) P - (P A + A^T P)$ 半正定。当 $P$ 为单位矩阵时它退化为通常的对数范数。]

#theorem[收缩流的指数收敛][设 $E$ 为实 Banach 空间，$C subset E$ 为凸集，向量场 $f(t, x)$ 在 $C$ 上强无穷小收缩，速率 $c > 0$，即它在 $C$ 上导数的对数范数不超过 $-c$。则 $C$ 中任意两条前向轨道满足 $norm(x(t) - y(t)) <= e^(- c (t - t_0)) norm(x(t_0) - y(t_0))$。若 $F$ 全局 Lipschitz 且满足同一条件，则它有唯一平衡点 $z^*$，且任意轨道满足 $norm(gamma(t) - z^*) <= e^(- c t) norm(gamma(0) - z^*)$；在幅值不超过 $W$ 的加性扰动下，右端再加 $(W / c) (1 - e^(- c t))$。]

#proof[凸性使线段上的方向导数控制两端之差，沿轨道积分即得；线性化算子由加权对数范数的刻画给出二次型形式的收缩条件，有限维时再用 Rademacher 定理推广到局部 Lipschitz 向量场。]

在 Hilbert 空间中，全局指数稳定的 $C^1$ 全局 Lipschitz 向量场具有二次 Lyapunov 函数；沿轨道的导数不超过 $-c V^alpha$ 且 $0 < alpha < 1$ 时出现有限时间熄灭；类 KL 比较函数连同 Lambert W 型有理饱和族给出显式的轨道界。拟单调系统的 Kamke–Müller 比较与不可约 Metzler 导数下的强单调性，则保证序区间内的轨道单调收敛到平衡点。

#theorem[复系数 Routh–Hurwitz 判据][设 $P(mu) = sum_(j=0)^n (a_j + i b_j) mu^(n - j)$，$n >= 1$，首项系数非零，$Delta_(2k)$ 为由实部与虚部系数排成的 $2k$ 阶 Bilharz 行列式。则 $P$ 的全部根满足 $op("Re")(i mu) < 0$，当且仅当对 $1 <= k <= n$ 有 $0 < (-1)^k Delta_(2k)$；该条件在乘以非零复相位时不变。二次时它化为 $0 < -b_1$ 与 $0 < a_1 b_1 b_2 - a_2 b_1^2 - b_2^2$，四次时化为广义 Hastir–Muolo 表的四个实主元全为正，而 $s^2 + a s + mu$ 的根全在左半平面当且仅当 $0 < a$ 且 $op("Im")(mu)^2 < a^2 op("Re")(mu)$。]

#proof[对 $P$ 与其共轭作实部、虚部分解并应用 Hermite–Biehler 型交替变号准则；低次情形由直接因式分解与根的显式公式验证。]

阻尼二阶方程 $u'' + c u' + q(t) u = 0$ 经积分因子 $e^(c t)$ 化为 Sturm–Liouville 形式，Sturm–Picone 比较给出欠阻尼情形的零点与振动，过阻尼情形则由特征根给出指数障碍与锥不变性；常数系数阻尼振子有模态叠加、Rayleigh 耗散恒等式与 Haraux–Komornik 能量指数衰减，受迫共振时出现长期项 $t sin(omega t)$。重根算子 $(dif / dif t + lambda)^m$ 的解是次数低于 $m$ 的多项式与 $e^(- lambda t)$ 的乘积，其系数由初值射流唯一确定，$lambda > 0$ 时呈指数衰减。一维 Schrödinger 算子的 Wronskian 演算给出迭代 Darboux–Crum 等谱变换。周期矩阵方程有 Floquet 表示与乘法子刻画，并可按调制频率折叠作微扰展开；复 Hamiltonian 矩阵与连续代数 Riccati 方程由有序 Schur 分解给出唯一稳定解；时滞特征拟多项式的纯虚根由 Beretta–Kuang 穿越条件刻画。此外还有圆周上循环负载均衡的 Lyapunov 指数衰减、弱收敛的 Opial 原理与 Gelfand 三元组插值、$L^1$ 中可分解集值映射的连续选择，以及衰减卷积估计与 Serrin 周期极限收敛。

== 比较原理、谱信息与非光滑流的稳定性

微分方程的定性分析沿三条线索展开：线性化所携带的谱信息、微分不等式的比较原理，以及非光滑与集值情形下的稳定性。以下设 $E$ 为实赋范空间。

周期线性系统的谱信息集中在单值矩阵上。设 $A(t)$ 是周期为 $T$ 的连续矩阵值函数，$Phi(t,t_0)$ 为其发展算子，记 $M(t_0) = Phi(t_0 + T, t_0)$。另一种谱刻画来自形式伴随：对 $n$ 阶线性算子 $L y = sum_(k=0)^n a_k y^((k))$，其伴随 $L^* z = sum_(k=0)^n (-1)^k (a_k z)^((k))$ 满足 Lagrange–Green 恒等式，二阶形式自伴算子因此恰为 Sturm–Liouville 型。Ermakov–Pinney 方程则由 Lewis–Ermakov 不变量的守恒给出非线性叠加公式。

#theorem[Floquet 分解与 Hill 判别式][单值矩阵随基点共轭，即 $M(t_0) = Phi(t_0,0) M(0) Phi(0,t_0)$，故其特征多项式与迹均与基点无关，且 $M(t_0 + k T) = M(t_0)^k$。若 $A$ 是无迹的二维周期矩阵，$Delta = op("tr") M(0)$，则 $abs(Delta) < 2$ 时所有解有界；$abs(Delta) > 2$ 时存在指数增长解与指数衰减解；$Delta = 2$ 当且仅当存在非零的 $T$-周期解。]
#proof[共轭关系与幂律由发展算子的复合律给出；三种情形由 $M(0)$ 的特征方程 $mu^2 - Delta mu + 1 = 0$ 的根位于单位圆内、圆上或圆外决定。]

谱信息通常经由微分不等式传递到非线性系统。与之平行的一维分布解理论表明：连续解的一阶导数在每点都有左右极限，其跳跃恰为强迫测度的点质量，因而无原子的强迫给出整体 $C^1$ 正则性。

#theorem[微分不等式的比较原理][设 $A$ 在 $[t_0,t_1]$ 上连续、在 $(t_0,t_1)$ 上可微，且 $alpha > 0$。若 $A'(t) <= C - alpha A(t)$，则
  $ A(t_1) <= e^(-alpha (t_1 - t_0)) A(t_0) + C/alpha (1 - e^(-alpha (t_1 - t_0))) . $
  同一估计对绝对连续函数在几乎处处导数意义下成立，并可沿手术时刻分段拼接。若 $V$ 在 $[-r, infinity)$ 上连续，满足延迟窗口收缩不等式 $V(t) <= rho op("sup")_(s in [t-r,t]) V(s) + D$，其中 $0 < rho < 1$，$V <= M_0$ 于 $[-r,0]$，则 $V(t) <= M_0 e^((op("ln") rho) t / r) + D/(1 - rho)$；无扰动时右端为纯指数衰减。]
#proof[前一部分对 $e^(alpha t) (A(t) - C/alpha)$ 求导并积分；后一部分按长度 $r$ 的时段作最大值归纳，再把几何衰减换算成指数衰减。]

#theorem[固定时间比较原理][设 $V$ 在 $[t_0, infinity)$ 上连续、非负，右导数满足
  $ V'(t) <= -Theta_1 g_1(t) V(t)^(p_1) - Theta_2 g_2(t) V(t)^(p_2) , $
  其中 $Theta_1, Theta_2 > 0$，$p_1 < 1 < p_2$，$g_1, g_2$ 非负且累计权重在无穷远处发散。则存在与初值无关的时刻 $T$，使 $V(t) = 0$ 对一切 $t >= t_0 + T$ 成立；常权重时 $T$ 由双幂次标量流的闭式包络给出。]
#proof[先由比较引理把 $V$ 控制在标量双幂次方程解的包络之下，再以累计权重的逆函数求出到达零的有限时刻；障碍函数与预定义时间的变体同此思路。]

非光滑情形把向量场替换为集值映射，滑动现象与存在性理论都在这一框架内展开。

#definition[Marchaud 映射与 Filippov 凸化][集值映射 $H : E -> cal(P)(E)$ 称为 Marchaud 映射，若其值非空且凸、图像闭并且局部有界；此时在真赋范空间中其值为紧集且 $H$ 上半连续。对向量场 $F$ 与测度 $mu$，定义
  $ cal(K)_mu [F](x) = inter.big_(delta > 0) inter.big_(mu(N) = 0) overline(op("conv")(F(lr((B_delta (x) without N))))) . $
  该集合闭且凸，并且不依赖于零测集上的修改。]

#theorem[Filippov 解、滑动与扰动估计][设 $E$ 完备，$gamma$ 是 $dot(gamma)(t) = F(gamma(t))$ 在 $[a,b]$ 上的 Filippov 解，则 $gamma$ 绝对连续，几乎处处可微且 $dot(gamma)(t) in cal(K)_mu [F](gamma(t))$。若切换面是连续函数 $g$ 的水平集且两侧向量场连续，则 $cal(K)_mu [F](x)$ 恰为两个极限向量的闭线段，滑动区上的切向速度因而唯一。在有限维 Hilbert 空间上，若 Marchaud 映射在紧集上 $L$-Lipschitz，则任一几乎满足包含关系的绝对连续曲线附近存在真解，其偏差由初值偏差与缺陷经因子 $e^(L T)$ 控制，且该因子不可改进。]
#proof[第一部分由积分表示与几乎处处可微性得到；线段结论由两侧极限的邻域刻画推出；最后一部分用逐段常值逼近、Grönwall 估计与紧性抽取极限，指数因子的尖锐性由线性场取到。]

最后，谱信息与比较原理汇合为稳定性判据。

#theorem[间接法与 LaSalle 不变性原理][设 $f$ 在有限维实赋范空间上满足 $f(x_0) = 0$ 且在 $x_0$ 处可微。若导数 $A = "D" f(x_0)$ 的特征值实部全为负，则 $x_0$ 局部渐近稳定；若 $A$ 有实部为正的特征值，则 $x_0$ 不稳定。另一方面，设 $v$ 在开集 $D$ 上局部 Lipschitz，$V$ 在 $D$ 上可微且沿 $v$ 非增，则留在紧集 $Omega subset D$ 中的轨线的 $omega$-极限集含于 $lr(\{x in Omega | "D" V(x)(v(x)) = 0\})$ 的最大不变子集；若该极限集由稳定平衡点组成，则整条轨线收敛于其中一点。]
#proof[第一部分作谱位移并把空间分解为稳定块与不稳定块，分别构造二次型 Lyapunov 函数；第二部分由紧性取出极限点，再用轨线的连续性与不变性完成。]

== 常微分方程的全局解、定性与稳定性

设 $E$ 为实 Banach 空间。若向量场 $a : E -> E$ 满足全局 Lipschitz 条件 $norm(a(x) - a(y)) <= K norm(x - y)$，则初值问题 $x' = a(x)$ 的解同时依赖于时间与初值，从而给出一个整体流。

#definition[全局流与双参数演化][
对全局 $K$-Lipschitz 的自治向量场 $a$，记 $Phi^a_s (x)$ 为满足 $alpha(0) = x$、$alpha'(s) = a(alpha(s))$ 的唯一整体解在时刻 $s$ 的取值。对依赖时间的向量场 $f : bb(R) -> E -> E$，记 $Phi^f_(t_0, t)(x_0)$ 为满足 $alpha(t_0) = x_0$、$alpha'(t) = f(t, alpha(t))$ 的整体解在时刻 $t$ 的取值。
]

#theorem[全局存在唯一性与流性质][
设 $a$ 为 $E$ 上全局 $K$-Lipschitz 的向量场。则对每个 $x in E$ 存在唯一整体解，并且
$ Phi^a_0 (x) = x, quad Phi^a_(s_1 + s_2)(x) = Phi^a_(s_1)(Phi^a_(s_2)(x)), quad Phi^a_(-s)(Phi^a_s (x)) = x, $
$ norm(Phi^a_s (x) - Phi^a_s (y)) <= exp(K abs(s)) norm(x - y). $
此外 $(s, x) mapsto Phi^a_s (x)$ 连续，平衡点保持不动。若 $f$ 关于时间连续且关于空间一致 $K$-Lipschitz，则 $Phi^f_(t_0, t)$ 在整个 $bb(R)$ 上有定义，并满足传递律
$ Phi^f_(t_1, t_2)(Phi^f_(t_0, t_1)(x_0)) = Phi^f_(t_0, t_2)(x_0) $
以及沿时间正反两个方向的互逆性。
]
#proof[先由 Grönwall 不等式得到唯一性与指数型空间 Lipschitz 估计，再把局部解逐段延拓到全直线；时间依赖的情形对固定的初值时刻重复同一论证。]

当空间 Lipschitz 常数仅在每个紧区间上连续时，Picard 迭代仍给出半直线 $[0, infinity)$ 上的整体解，并且解等价于积分方程 $x(t) = x_0 + integral_0^t f(s, x(s)) dif s$。

一阶线性方程可以显式求解。

#theorem[积分因子公式][
设 $g, h : bb(R) -> bb(R)$ 连续，$a, y_0 in bb(R)$。则 $y' = g y + h$、$y(a) = y_0$ 的唯一整体解为
$ y(s) = y_0 exp(integral_a^s g(xi) dif xi) + integral_a^s exp(integral_tau^s g(xi) dif xi) h(tau) dif tau. $
当 $g, h$ 仅为区间可积时，同一公式给出 Carathéodory 意义下积分方程的唯一解；把初值条件换成终端条件时公式反向成立。
]
#proof[对乘以积分因子后的函数求导即得公式，唯一性则由齐次方程的解只能为零得到。]

对 $d$ 阶线性方程 $L_d (y) = rho$，解组的 Wronskian 矩阵满足 $Z' = C(x) Z$，其中 $C$ 为相应的伴随矩阵。由此得到 Cauchy 唯一性，以及线性无关解组的 Wronskian 处处非零。推迟 Green 函数在 $x > xi$ 一侧满足齐次方程，在 $x = xi$ 处的 $(d-1)$ 阶右导数为 $(a_d (xi))^(-1)$，因而常数变易给出非齐次方程的特解，其在锚点处低于 $d$ 阶的导数全为零。二阶常系数情形中，受迫谐振子 $y'' + lambda^2 y = -F(t)$ 在各模态非共振时具有由模态系数 $f_j / (omega_j^2 - lambda^2)$ 叠加而成的整体解；共振时解含 $t sin(omega t)$ 型的长期项，因而无界。

时滞方程的稳定性由特征根的位置控制。

#theorem[Hayes 特征根定位定理][
设 $alpha, beta in bb(R)$，$tau > 0$，特征拟多项式为
$ Delta_(alpha, beta, tau)(z) = z - alpha - beta e^(-tau z). $
其所有复根的实部严格为负，当且仅当 $(tau alpha, tau beta)$ 落在稳定性楔形
$ lr(\{ (alpha, beta) in bb(R)^2 | alpha <= 1, b(alpha) <= beta <= -alpha \}) $
内，其中 $b(alpha) = -theta(alpha) / sin theta(alpha)$，而 $theta(alpha) in (0, pi)$ 是方程 $theta cos theta / sin theta = alpha$ 的唯一解。特别地，若 $abs(beta) + alpha < 0$，则对一切 $tau > 0$ 所有特征根的实部均为负。
]
#proof[用缩放 $Delta_(alpha, beta, tau)(z) = tau^(-1) Delta_(tau alpha, tau beta)(tau z)$ 化为单位时滞；纯虚根恰由主 Hopf 曲线参数化，而其余各分支均与楔形不相交。]

#theorem[扰动 Halanay 型时滞不等式][
设 $b, r >= 0$，$v$ 在 $[-r, T]$ 上连续，并在 $[0, T)$ 上满足
$ D^+ v(t) <= -a v(t) + b sup_(s in [-r, 0]) v(t + s) + alpha c e^(-beta t). $
若 $b + alpha < a$，则方程 $b e^(lambda r) + lambda + alpha = a$ 有唯一正根 $lambda$，且 $v$ 以速率 $lambda$ 指数衰减，初值由历史区间 $[-r, 0]$ 上的上界控制；$alpha = 0$ 时即经典的 Halanay 不等式。
]
#proof[把 $v$ 与 $e^(-lambda t)$ 比较，并利用特征方程消去时滞项，再由右 Dini 导数的比较原理推出结论。]

#theorem[全局渐近稳定性][
设 $E$ 为真赋范空间，$f$ 局部 Lipschitz 且 $f(x_0) = 0$。若连续函数 $V$ 正定、径向无界，且沿向量场严格递减，则 $x_0$ 是全局渐近稳定的；若 $f$ 在 $x_0$ 处的导数为 Hurwitz 稳定的，则 $x_0$ 局部指数稳定。
]
#proof[径向无界性使轨道留在紧的子水平集中，从而解整体存在；严格递减性排除非平凡的极限集。后一断言由线性化与指数二分得到。]

若导数的特征根既有正实部又有负实部，则平衡点是双曲鞍点，由 Chetaev 定理不稳定。对依赖参数的自治向量场族，若线性化有一对穿越虚轴的简单共轭复特征根，则 Poincaré–Andronov–Hopf 定理给出平衡点分支附近的周期轨道分支。齐次向量场在齐次度为负时具有有限时间稳定性，而在非负齐次度下不可能如此。含脉冲的线性微分不等式可由逐段的 Grönwall 估计与跳跃项的加权和控制。

复域上，右端全纯时由 Cauchy 控制函数法给出局部解与定量的存在半径，并在连通域上唯一；解对初值与参数联合全纯，实解析右端时则联合实解析。在 Hilbert 空间中，右端上半连续且取非空闭凸值的集值微分包含 $dot(x)(t) in F(t, x(t))$ 有局部解；对保守的最速下降包含 $dot(gamma) in -alpha G(gamma)$，能量沿解严格耗散，并可结合非光滑的 LaSalle 不变性原理与 Polyak–Łojasiewicz 条件得到收敛与指数衰减。实解析势的阻尼二阶梯度系统在 Łojasiewicz 不等式下收敛到单个平衡点。

== 常微分方程的比较、爆破与渐近结构

设 $E$ 为有限维实赋范空间。向量场族 $X_i$ 在点 $x$ 张成的线性子空间记为 $cal(D)(x)$。称该族在开集 $U$ 上对合，若对一切 $i, j$ 与 $x in U$，括号 $[X_i, X_j](x)$ 仍属于 $cal(D)(x)$；这一条件对可微线性组合封闭，并可由 $cal(D)(x)$ 的零化子刻画。

#theorem[Frobenius 定理][设 $X_i$ 在 $x_0$ 的邻域 $U$ 上为 $C^(k+1)$ 类，$k >= 1$，且诸 $X_i(x_0)$ 线性无关。则该族在 $U$ 上对合，当且仅当存在 $x_0$ 的邻域 $W$ 及 $C^(k+1)$ 类函数 $h_1, dots, h_m$，其导数逐点张成 $cal(D)(x)$ 的零化子；此时分布局部可积。]

#proof[必要性由对括号求导得到零化子在括号下的不变性；充分性经局部坐标变换化为常系数情形，再用隐函数定理构造积分叶。]

在 $bb(R)^n$ 上取分量偏序。向量场 $f$ 称为拟单调，若 $x <= y$ 且第 $i$ 个分量相等时 $f_i(x) <= f_i(y)$；若 $f$ 可微且雅可比矩阵的非对角元均非负，则称 $f$ 合作。合作性在凸集上推出拟单调性，在开集上二者等价；线性场 $x |-> A x$ 合作当且仅当 $A$ 的非对角元非负。

#theorem[Kamke 比较定理][设 $f$ 在开集 $U$ 上为 $C^1$ 类并在凸集 $D subset U$ 上合作，$x, y$ 在 $[a, b]$ 上连续且取值于 $D$，并满足 $x(a) <= y(a)$、$x'(t) <= f(x(t))$ 与 $f(y(t)) <= y'(t)$。则对一切 $t in [a, b]$ 有 $x(t) <= y(t)$。]

#proof[对差 $x - y$ 的正部作一阶变分估计；缺少光滑性时，改用逐坐标取极大与 Lipschitz 逼近。]

二阶不等式给出有限时间爆破。设 $H$ 凸、非负，$H(0) = 0$，$H'(0) >= 0$，并满足 $B t^q <= H(t)$ 与 $K t^(-gamma) H(t)^p <= H''(t)$，其中 $p > 1$。记次临界间隙 $delta = (p - 1) q + 2 - gamma$。

#theorem[Kato–Rammaha 寿命上界][若 $delta > 0$，则满足上述条件的 $H$ 的存在区间长度有显式上界 $T <= C(p, q, gamma, K) B^(-(p - 1))$，其中常数由 $p, q, gamma, K$ 显式给出且为正。]

#proof[在二进区间 $[L, 4L]$ 上由凸性得到 $H$ 的加倍增长，再迭代积分不等式；$delta = 0$ 时二次型整体解说明该条件是本质的。]

带阻尼的不等式 $c (1 + t)^(-lambda) N(I(t)) <= I''(t) + I'(t)$，$0 <= lambda <= 1$，在 $N$ 严格递增且满足两端幂次增长 $c_1 p^(1 + alpha) <= N(p) <= c_2 p^(1 + beta)$（$p in [0, 1]$）时同样给出小初值爆破，故不存在整体解。

积分型估计是另一条主线。几乎处处成立的带符号权 Grönwall 不等式断言：若 $0 <= y <= M$ 且 $y(t) <= C + integral_a^t w(s) y(s) dif s$，$w in L^1(a, b)$，则 $y(t) <= C "exp"(integral_a^t w_+(s) dif s)$ 几乎处处成立；$C = 0$ 时 $y = 0$ 几乎处处。

#theorem[Komornik 能量衰减][设 $E$ 在 $[t_0, infinity)$ 上非负且非增，并且对 $t_0 <= s <= T$ 有 $integral_s^T E(t) dif t <= M E(s)$，$M > 0$。则 $E(t) <= E(t_0) "exp"(1 - (t - t_0) / M)$，其尾积分按同一速率指数衰减。]

#proof[反复平移长度 $M$ 的窗口并用单调性比较；指数率 $1/M$ 与前置常数均不可改进。]

谱与渐近方面，连续短程势 $q$ 的一维方程 $y'' = (kappa^2 - q) y$ 存在衰减与增长两个 Jost 解，其 Wronskian 恒为 $-2 kappa$；一切解唯一表示为二者的线性组合，而平方可积性恰等价于增长分支的系数为零。Liouville 变换把径向 Dirichlet 问题化为区间上的 Sturm–Liouville 问题，其第 $j$ 个特征值随 $j$ 严格递增，相应特征函数恰有 $j - 1$ 个内部零点。

在动力系统一侧，紧前向不变集上的 LaSalle 原理说明：若连续向量场沿 Lyapunov 函数 $V$ 的导数非正，则轨道的 $omega$-极限集落在导数为零的集合的最大不变子集中。严格 Lyapunov 函数进一步排除非常数周期轨道。线性增长的光滑向量场则生成全时间连续流，其轨道满足先验估计 $norm(x(t)) <= (norm(x(0)) + B abs(t)) "exp"(A abs(t))$，且一切整体解均由此流唯一确定。

坐标二标架给出对合与局部可积的正例，而接触二标架在任何非空集合上都不对合，故对合性不可省略。积分不等式的各种假设也均有反例：去掉权函数的可积性或函数的非负性，结论即告失效。

矩阵与奇点情形亦纳入同一框架：Lax 对 $L' = [L, M]$ 保持各次幂的迹不变；可交换的线性微分代数方程由 Drazin 逆给出广义矩阵指数形式的解；秩一非正则奇点方程在适当半平面锥上由 Volterra 算子的压缩映射得到形式解的扇形全纯实现，而扇形开角小于 $pi$ 的限制是本质的。

== 常微分方程的渐近、稳定性与守恒结构

设 $kappa > 0$，$eta$ 在半直线 $[xi_0, infinity)$ 上连续且可积。振荡型方程 $W'' + kappa^2 W = eta W$ 的解可用一对缓变振幅表示。

#definition[缓变振幅][
方程 $W'' + kappa^2 W = eta W$ 的解的两个振幅定义为
$ a_1 (xi) = cos(kappa xi) W(xi) - kappa^(-1) sin(kappa xi) W'(xi) $
与
$ a_2 (xi) = sin(kappa xi) W(xi) + kappa^(-1) cos(kappa xi) W'(xi) $。
]

二者由 $W$ 与 $W'$ 精确重构，并满足恒等式 $norm(a_1 (xi))^2 + norm(a_2 (xi))^2 = norm(W(xi))^2 + kappa^(-2) norm(W'(xi))^2$。沿方程求导得 $a_1' = -kappa^(-1) sin(kappa xi) eta(xi) W(xi)$ 及其对称形式，右端可积；由 Grönwall 型估计，两个振幅一致有界并各有极限。

#theorem[振荡型 Liouville–Green 渐近][
设 $W$ 为 $W'' + kappa^2 W = eta W$ 在 $[xi_0, infinity)$ 上的解。则存在 $d_+, d_- in bb(C)$ 使
$ W(xi) - d_+ e^(i kappa xi) - d_- e^(-i kappa xi) -> 0 $ $(xi -> infinity)$。
实解相应地写成 $W(xi) = A sin(kappa xi - phi_0) + o(1)$。若两个振幅都趋于 $0$，或 $W(xi) -> 0$，则 $W$ 与 $W'$ 在 $[xi_0, infinity)$ 上恒为零。
]

#proof[
振幅的导数可积，故振幅收敛；代入重构公式即得渐近式。零振幅情形由上述平方和恒等式推出。
]

指数型方程 $W'' - kappa^2 W = eta W$ 用 Volterra 压缩映射构造衰退解与主导解，二者的 Wronskian 为 $2 kappa$；若 $e^(kappa xi) W(xi) -> 0$，则 $W$ 恒为零。沿幂坐标 $z$ 作规范变换 $W(xi) = (sqrt(z'(xi)))^(-1) w(z(xi))$，方程化为带势
$ psi = (z')^2 g(z) + 3 (z'')^2 slash (4 (z')^2) - z''' slash (2 z') $
的同型方程，该势在幂坐标下有显式表达。

标量线性方程的解集是齐次解空间的平移，二阶方程可由 Wronskian 作常数变易；常数系数与 Cauchy–Euler 方程按根的重数显式分类，仿射重标度把任意闭区间化为 $[-1, 1]$。

设 $v$ 为赋范空间上的向量场，其极大流定义域在时刻 $t$ 的切片记为 $D_t$。时刻 $t$ 的映射在 $D_t$ 上单射，带定义域保护的原像满足半群律；雅可比行列式严格为正，零测集的原像仍为零测集。

#theorem[Liouville 定理][
设 $E$ 为有限维实赋范空间，$v : E -> E$ 为 $C^1$ 向量场，$Phi$ 为其流。则 $det D Phi_t (x)$ 沿轨道的变化率由散度决定，即
$ d slash (d t) det D Phi_t (x) = op("tr")(D v(Phi_t (x))) det D Phi_t (x) $。
若 $v$ 无散，则 $det D Phi_t (x) = 1$，且每个时刻的映射保持任意加性 Haar 测度。
]

#proof[
对变分方程取迹并应用算子值 Liouville–Jacobi 公式；无散时行列式恒为 $1$，再由变量替换得测度守恒。
]

哈密顿向量场关于辛形式反对称因而无散，故自治与含时哈密顿流都保持相空间体积；径向膨胀流则因散度为正而不保体积。

对全局 Lipschitz 的非自治方程 $gamma' = F(t, gamma)$，解由积分方程唯一确定并满足群胚律；解之差有 Grönwall 型估计，解对初值任意阶光滑依赖。对连续向量场，极大延拓若有限，则轨道不能始终留在开区域内的紧集中；时间分片连续且状态局部 Lipschitz 的向量场，其 Carathéodory 解唯一。

比较原理是共同工具：标量方程在单侧 Lipschitz 条件下保持上下解的序，去掉该条件时 Peano 分支给出反例；带单调权的 Grönwall 不等式、logistic 方程的显式解与超线性零俘获是其变体。

#theorem[Nagumo 可行性定理][
设 $E$ 为闭球紧的实赋范空间，$S subset E$ 闭，$f : E -> E$ 全局 Lipschitz，且 $f(x)$ 对每个 $x in S$ 属于 $S$ 在 $x$ 处的 Bouligand 切锥。则从 $x_0 in S$ 出发的解对所有 $t >= 0$ 留在 $S$ 中。线性情形：闭凸集在 $t mapsto e^(t L)$ 下正不变、切锥条件 $L x in T_S x$、小步长后向 Euler 预解式保持该集，三者等价。
]

#proof[
切锥的差商刻画与标量 Dini 比较原理给出不变性；线性情形用预解式的 Laplace 表示与切锥的右极限刻画互推。
]

稳定性理论建立在谱信息与 Lyapunov 函数之上：对数范数给出线性 Carathéodory 方程解范数的双侧指数估计，Gershgorin 行和判据及其加权形式给出 Hurwitz 稳定的充分条件。

#theorem[平衡点的局部与一致渐近稳定性][
设 $f : E -> E$ 在平衡点 $x_0$ 处可微，导数 $A$ 为 Hurwitz 稳定，则从 $x_0$ 附近出发的解局部指数衰减；若 $A$ 有实部为正的特征值，则 $x_0$ 不稳定。非自治情形下，若 $f$ 联合连续且一致有界，Lyapunov 导数负半定并由一个在紧球壳上确实非零的辅助函数控制，则原点一致渐近稳定。
]

#proof[
稳定情形用 Lyapunov 二次型 $Q(u) = integral_0^infinity lr(chevron.l e^(s A) u, e^(s A) u chevron.r) dif s$ 的强制性与恒等式 $2 Q(u, A u) = -norm(u)^2$；不稳定情形用 Chetaev 移位二次型；一致渐近稳定性由辅助函数排除非零极限集。
]

非光滑情形以 Clarke 正则的 Lyapunov 函数给出 LaSalle 不变原理，并由上右 Dini 导数得到有限时间稳定判据。

矩阵 Riccati 方程与线性块方程的对应是另一条主线。

#theorem[矩阵 Radon 引理][
设系数块连续，$W$ 为 $m times n$ 矩阵值函数。则 $W$ 满足
$ W' = M_21 + M_22 W - W M_11 - W M_12 W $
当且仅当存在线性块系统 $Q' = M_11 Q + M_12 P$、$P' = M_21 Q + M_22 P$ 的解，使 $Q$ 可逆且 $W = P Q^(-1)$。
]

#proof[
对 $P Q^(-1)$ 求导并代入块方程即得正向结论，反向由线性系统的存在唯一性给出。解 $W = tan t$ 在 $pi slash 2$ 处爆破，说明 $Q$ 的可逆性不可去掉。
]

最后，化学与种群模型给出具体实例。质量作用网络的漂移可分解为 $F(x) = Y A(k) x^Y$，化学计量守恒律沿轨道保持，非负卦限前向不变。平面捕食-食饵系统以
$ H(x, y) = (x - bar(x) - bar(x) log(x slash bar(x))) + (y - bar(y) - bar(y) log(y slash bar(y))) $
为守恒量，其子水平集紧致，故正轨道整体存在且周期；广义系统在相互作用矩阵 Lyapunov 对角稳定时全局渐近稳定。单位区间上的四阶 Navier 边值问题具有非负 Green 函数与任意阶正则提升；Nikiforov–Uvarov 方法把广义超几何型方程化为标准型并给出量子化条件；分数阶线性系统的扇形稳定性在二阶情形有显式的临界阶判据。

== 常微分方程：存在唯一性、周期解与稳定性

本节讨论非自治与参数化常微分方程的存在唯一性、周期解的构造以及平衡点的稳定性。设 $E$ 为实赋范空间，向量场 $g : bb(R) times E -> E$ 的解指连续曲线 $z$ 满足 $z'(t) = g(t, z(t))$。

#definition[单侧 Lipschitz 条件][设 $E$ 为实内积空间，$s subset E$，$L in bb(R)$。映射 $g : E -> E$ 称为在 $s$ 上以常数 $L$ 单侧 Lipschitz，如果对任意 $x, y in s$ 都有
$ lr(chevron.l g(x) - g(y), x - y chevron.r) <= L norm(x - y)^2. $
$L = 0$ 时称为耗散。该条件只控制内积而不控制范数，因而比双侧 Lipschitz 条件弱得多。]

#theorem[线性增长下的整体存在唯一性][设 $E$ 为完备的实内积空间，$g$ 在 $[a, b] times E$ 上联合连续，满足线性增长条件 $norm(g(t, x)) <= K (1 + norm(x))$，并且对每个紧集 $U subset E$ 存在常数 $H$，使 $g(t, thin dot)$ 在 $U$ 上对 $t in [a, b]$ 一致地单侧 Lipschitz。则对每个 $xi in E$，初值问题 $z'(t) = g(t, z(t))$、$z(a) = xi$ 在 $[a, b]$ 上存在唯一解，并且解连续依赖于初值。]

#proof[线性增长给出先验估计 $norm(z(t)) <= (norm(xi) + K (b - a)) e^(K (b - a))$，它把 Cauchy–Peano 局部解逐步延拓到整个区间；唯一性由单侧 Lipschitz 条件下的能量估计给出，无需双侧 Lipschitz 假设。]

场 $g(x) = - norm(x)^2 x$ 在任意实内积空间上耗散，但只要 $E$ 非平凡便对任何常数都不全局 Lipschitz；反之，$x' = 3 |x|^(2/3)$ 满足线性增长却不满足任何单侧 Lipschitz 条件，其初值问题不唯一。这说明两个假设各自都不可去。

#theorem[参数线性系统的基本矩阵][设 $M(t, mu)$ 是 $n times n$ 复矩阵族，关于时间与有限维实参数 $mu$ 联合实解析。则初值问题 $partial_t Phi(t, mu) = M(t, mu) Phi(t, mu)$、$Phi(t_0, mu) = 1$ 在任意凸时间区间上存在唯一解，且 $Phi$ 可逆并关于 $(t, mu)$ 联合实解析；初值问题 $partial_t v(t, mu) = M(t, mu) v(t, mu)$ 的解亦然。若生成元与初值都以 $a$ 为参数周期，则解与基本矩阵都以 $a$ 为周期。]

#proof[对每个参数逐点构造解，再由解析向量场的参数依赖性得到联合解析性；周期性直接由唯一性得到。]

两个生成元 $p$、$q$ 的传播子之差满足精确的 Duhamel 扰动恒等式，传播子关于参数的导数由同一积分核给出，因而传播子与左 Dyson 级数对参数均为 $C^1$。矩阵求逆映射在可逆矩阵 $A$ 处的导数为 $H mapsto - A^(-1) H A^(-1)$，并在一般线性群上任意阶光滑。

#theorem[有限时间周期平均][设 $E$ 为实赋范空间，$f(t, tau, x)$ 关于 $tau$ 以 $T > 0$ 为周期，在开集 $Omega subset E$ 上对 $x$ 一致 $L$-Lipschitz，并记周期平均场为 $overline(f)(t, x) = (1/T) integral_0^T f(t, tau, x) dif tau$。则对任意 $epsilon > 0$，振荡方程 $x'(s) = f(s, s/epsilon, x(s))$ 的解与平均方程 $y'(s) = overline(f)(s, y(s))$ 的解在任意紧时间区间上相差 $O(epsilon)$，常数只依赖于 $f$ 的界与区间长度。]

#proof[两条解之差满足 Grönwall 型积分不等式，其中零平均振荡积分关于相位周期且范数不超过 $M T / 2$，故误差为 $O(epsilon)$。]

例如 $x' = -x + cos(t/epsilon)$ 的解与平均解 $e^(-t)$ 在紧区间上一致相差 $C epsilon$；而 $x' = 1 + cos(t/epsilon)$ 的平均非零，其解不趋于零流，说明零平均条件不可省。对周期阻尼线性方程 $y' + 2 a sin^2(omega t) y = e^(eta t) q(t)$，非共振条件 $a + eta != 0$ 给出 Floquet 型分解，共振时分解不成立。周期受迫的 Bernoulli–logistic 方程 $v' = v (a - b v)$ 则有唯一的正周期解，并吸引所有正解。

#theorem[闭球上的周期轨道][设 $E$ 为有限维实内积空间，$f(t, x)$ 关于 $t$ 以 $omega > 0$ 为周期、联合连续并在 $x$ 上一致 $L$-Lipschitz。则周期为 $omega$ 的 Poincaré 返回映射是 $E$ 上 $e^(L omega)$-Lipschitz 的连续映射；若它把某个闭球映入自身，则该闭球内存在 $omega$-周期解。特别地，闭球边界上的向量场指向内部时这一条件成立。]

#proof[返回映射由唯一解定义，其 Lipschitz 界由 Grönwall 不等式给出；闭球是紧凸集，Brouwer 不动点定理给出不动点，再由周期粘合定理把一个周期上的解延拓为整体周期解。]

#theorem[平面间接 Lyapunov 定理][设 $f : bb(R)^2 -> bb(R)^2$ 在平衡点 $x_0$ 处可微，导数为矩阵 $M$。若 $op("tr") M < 0$ 且 $op("det") M > 0$，则 $x_0$ 局部渐近稳定；若 $f$ 在 $x_0$ 附近局部 Lipschitz 且 $op("det") M < 0$，则 $x_0$ 不稳定。前一情形按 $op("tr") M^2$ 与 $4 op("det") M$ 的大小关系分为稳定焦点、稳定结点与退化结点。]

#proof[令 $Q = (op("det") M) 1 + (M - (op("tr") M) 1)^T (M - (op("tr") M) 1)$，则 $Q M + M^T Q = 2 op("tr") M op("det") M 1$，由此得到线性化系统的二次 Lyapunov 函数与显式衰减率，再由局部线性化比较推出非线性结论；负行列式情形由线性化的鞍点结构给出。]

稳定性的定义可限制在任意开区域上，并在连续线性等价下保持；稳定吸引域在 $C^1$ 场下是开集且正不变。平面系统若有一条 $C^1$ 周期轨道围成 Jordan 曲线，其内部正不变，外部轨道不能进入，极限环所围的吸引域由 Lyapunov 函数精确刻画。轨道尾闭包紧时，$omega$-极限集非空、连通并吸引整条轨道，而仅有界性时该结论不成立。

其余方向各有相应结论：二至四阶 Painlevé 方程的 $C^2$ 解在非奇异处自动光滑；线性 Pfaffian 系统的可积性等价于零曲率条件，在单连通区域上给出整体实解析解与矩形和乐交换律；正算子 Riccati 方程有整体正自伴解，反单调正算子族强收敛；Petrovitsch 平方根比较、Osgood 模与平衡点不可达性、分片 $C^1$ 粘合与两区 Melnikov 分岔、可观测性与 Luenberger 观测器、Novikov–Yakovenko 超平面交点界等，则给出各自的判据与尖锐反例。

== 线性化稳定性、比较原理与渐近估计

设 $E$ 为实赋范空间，$v: E -> E$ 为向量场。在平衡点 $x_0$ 处冻结导数 $A = D v(x_0)$，得到分解 $v(u) = A u + g(u)$，其中非线性余项 $g$ 在展开点处的导数为零。若 $D v$ 在闭球上满足 $norm(D v(z) - D v(x_0)) <= L_2 norm(z - x_0)$，则 $norm(g(u) - g(x_0)) <= (L_2 / 2) norm(u - x_0)^2$；沿解曲线，余项的一阶时间导数在展开点处为零。对半线性场 $u |-> L u + N(u)$，余项与线性算子 $L$ 无关，刚性参数被线性部分吸收。

#definition[Hurwitz 稳定与特征斜率][称实矩阵 $A$ 是 Hurwitz 稳定的，如果它的全部复特征值的实部严格为负。平面实矩阵 $mat(delim: "(", a, b; c, d)$ 的特征根是 $mu^2 - (a + d) mu + (a d - b c) = 0$ 的复根。对平面奇异方程 $G(x, y) y'(x) = F(x, y)$，设 $F$、$G$ 在平衡点处同时消失，其线性化为 $a u + b v$ 与 $c u + d v$；称满足 $b m^2 + (a - d) m - c = 0$ 的实数 $m$ 为特征斜率。]

#theorem[Routh–Hurwitz 判据][平面实矩阵的特征根实部全为负，当且仅当其迹为负而行列式为正；等价地，$mu^2 + p mu + q$ 的根实部全为负当且仅当 $p > 0$ 且 $q > 0$。对首一三次式 $z^3 + a_1 z^2 + a_2 z + a_3$，条件为 $a_1 > 0$、$a_2 > 0$、$a_3 > 0$ 且 $a_3 < a_1 a_2$；对首一四次式 $z^4 + a_3 z^3 + a_2 z^2 + a_1 z + a_0$，条件为四个系数全为正、$a_1 < a_3 a_2$ 且 $a_1^2 + a_3^2 a_0 < a_3 a_2 a_1$。]

#proof[二次情形由根与系数的对称关系直接得到；三次与四次情形先把多项式分解为实二次因子之积，再逐个因子应用二次判据，最后化归为各阶主子式之和的符号条件。]

判据在边界上的退化给出分支现象：当 $a_3 = a_1 a_2$ 时三次式出现纯虚根，而当迹横截地穿过零时，二维参数族的稳定性发生切换，源点则由时间反演化为汇点。二阶 Metzler 矩阵 Hurwitz 稳定当且仅当两个对角元为负且非对角元之积小于对角元之积，此时 $-A^(-1)$ 逐元非负。

#theorem[比较原理与衰减估计][设向量场 $G(t, w)$ 关于 $w$ 拟单调不减，并在序区间上对第二个变元满足上 Lipschitz 条件。若在 $[a, b)$ 上有 $v' <= G(t, v)$、$rho' >= G(t, rho)$ 几乎处处成立，且 $v(a) <= rho(a)$，则 $v(t) <= rho(t)$ 对一切 $t in [a, b]$ 成立。Metzler 矩阵的仿射场自动拟单调，故相应的分量比较与盒不变性成立。又若非负函数 $sigma$ 局部绝对连续且 $sigma' <= -alpha sigma^q$ 几乎处处成立，则 $q < 1$ 时解有限时间熄灭，$q = 1$ 时指数衰减，$q > 1$ 时 $sigma(t) = O(t^(-1 / (q - 1)))$。]

#proof[比较结论由正部函数的右导数逐分量估计得到；三种衰减率分别由对 $sigma^(1 - q)$、$log sigma$ 与 $sigma^(1 - q)$ 求导后积分得到。]

同一思路给出连续时间的拟 Fejér 结论：若 $F$ 局部绝对连续、有下界，且 $F' <= G$ 几乎处处成立而 $G$ 可积，则 $F$ 收敛；若 $F$ 非负且属于 $L^p$、$G$ 属于 $L^r$，则 $F$ 趋于零。有界轨道的 $omega$ 极限集非空、闭且连通。

#theorem[Riccati 方程的比较、爆破与交比不变性][设 $w$ 满足 $w' = a_0 + a_1 w + a_2 w^2$，而 $w_1$ 是同一方程的解。则差 $v = w - w_1$ 满足 Bernoulli 方程 $v' = (a_1 + 2 a_2 w_1) v + a_2 v^2$，其倒数满足线性方程；反之，该线性方程的非零解通过 $w_1 + z^(-1)$ 给出全部解。同一 Riccati 方程的四个解的交比与时间无关，故第四个解可由三个已知解代数地恢复。若 $m' <= -c m^2 + K$ 且初值严格低于负平衡点 $-sqrt(K / c)$，则解在有限时间内爆破；若双侧扰动 $abs(m' + c m^2) <= K$ 且 $m(t) -> -infinity$，则 $(T - t) m(t) -> -c^(-1)$。]

#proof[差方程与倒数线性化由直接求导得到，交比不变性由差方程的线性化推出；爆破时刻与速率由显式上解的比较及 $1 / m$ 的夹逼得到。]

矩阵值的情形经 Radon 线性化处理：分块线性方程的解在第一块可逆时给出矩阵 Riccati 解，反之亦然。

#theorem[时滞方程的适定性与稳定性][设 $tau >= 0$，记 $norm(phi)_(tau)$ 为连续函数 $phi$ 在 $[-tau, 0]$ 上的上确界范数。若 $f$ 满足 $norm(f(phi_1) - f(phi_2)) <= L norm(phi_1 - phi_2)_(tau)$，则初值问题 $x'(t) = f(x_t)$ 有唯一的整体解，并且 $norm((x_1 - x_2)_t)_(tau) <= norm(phi_1 - phi_2)_(tau) e^(L t)$。对线性常时滞方程 $x' = a x(t) + b x(t - tau)$，若特征拟多项式 $z - a - b e^(-tau z)$ 的根实部全为负，则基本解指数衰减，受迫方程满足常数变易公式，并由此得到零平衡点的线性化稳定性。]

#proof[存在性用 Bielecki 加权范数把积分算子变成压缩映射，再逐段拼接；连续依赖由 Grönwall 不等式得到；基本解的指数衰减由谱隙与预解式估计得到。]

以右 Dini 导数表述的 Razumikhin 判据不要求全局 Lipschitz 条件：只要函数在取到时滞窗口上确界的时刻其 Dini 导数为负，窗口上确界即不增，并可推出渐近收敛。

#theorem[平面奇点附近的分界线][设 $F$、$G$ 在平衡点处为 $C^1$ 且同时消失，其线性化给出双曲鞍点。则对每个特征斜率 $m$，存在 $C^1$ 解 $y$ 满足 $G(x, y(x)) y'(x) = F(x, y(x))$、$y(x_0) = y_0$ 与 $y'(x_0) = m$；其图像在对应向量场下不变，并且当鞍点比值 $(d - b m) / (a + b m) < 0$ 时这样的解在两侧分别唯一。若 $F$、$G$ 实解析，则这些解自动实解析。]

#proof[存在性由沿特征方向的压缩映射得到，唯一性由鞍点比值为负所导致的法向排斥得到，解析性由解析向量场的局部理论推出。]

一维情形中，若标量场在两个相邻平衡点之间恒正，则存在连接它们的严格递增异宿轨道，而中间的平衡点会阻断这种连接。其余专题各自展开：散射方程的振幅—相位与零能渐近、幂势 WKB 渐近、Poincaré 紧化、多项式微分算子、幂律动力学、径向孤子剖面与可达集包络。

== 微分不等式、比较原理与稳定性

微分不等式的比较原理是本节诸多估计的共同来源。设 $u$ 在 $[t_0, t_1]$ 上连续、在 $(t_0, t_1)$ 上可微，并且

$ u'(t) <= a(t) u(t) + b(t) $ ，

其中 $a, b$ 在 $(t_0, t_1)$ 上连续并在 $[t_0, t_1]$ 上可积。

#theorem[变系数非齐次 Grönwall 不等式][对一切 $t in [t_0, t_1]$，

$ u(t) <= u(t_0) exp(integral_(t_0)^t a(s) dif s) + integral_(t_0)^t exp(integral_s^t a(r) dif r) b(s) dif s $ . ]

#proof[对 $exp(-integral_(t_0)^t a(s) dif s) u(t)$ 求导后积分即得。]

同一结论在 $u$ 绝对连续、导数不等式几乎处处成立时仍然成立，此时既不要求 $u'$ 可积，也不要求 $a, b$ 连续；常系数、齐次以及右端点形式都是它的特例。取 $a(t) = -2t$、$b(t) = 2t e^(-t^2)$ 可见系数、强迫项与解都可以变号，而 $u = sinh t$ 说明积分核的取法不可随意更换。

#theorem[端点爆破比较原理][设 $y$ 在 $[t_0, T)$ 上连续、在 $(t_0, T)$ 上可微，$Phi$ 在 $(t_0, T)$ 上连续可微且 $Phi(t) -> +infinity$ 当 $t arrow.b t_0$。若只要 $y(t) >= Phi(t)$ 就有 $y'(t) <= Phi'(t)$，则对一切 $t in (t_0, T)$ 有 $y(t) <= Phi(t)$。]

#proof[若 $y - Phi$ 在某处为正，则其正集有左端点；该点处的导数不等式与 $Phi$ 在 $t_0$ 处的爆破相矛盾。]

右端点爆破与下障碍爆破的版本分别由时间反演与符号对偶得到。作为推论，Riccati 型阻尼不等式 $y' + p y^2 <= q$（$p > 0$，$q >= 0$）的解满足与初值无关的奇异上界

$ y(t) <= 1/(p (t - t_0)) + sqrt(q/p) $ ；

$p = 0$ 时的常数解说明二次阻尼不可去。任意 $alpha > 1$ 的超线性阻尼给出相应的幂律界，Moser 迭代的指数序列 $gamma_0 = 1$、$gamma_(k+1) = 2 gamma_k + n/2$ 有闭式 $gamma_k = (1 + n/2) 2^k - n/2$。

核带弱奇性时，相应的估计由 Volterra–Grönwall 不等式给出。设 $sigma < 1$，$b >= 0$，$u$ 非负有界，若 $u(t) <= a + b integral_0^t (t-s)^(-sigma) u(s) dif s$，则 $u$ 被一个只依赖于 $a, b, sigma$ 的 Mittag–Leffler 型函数控制，齐次情形 $a = 0$ 给出唯一性。

#lemma[弱奇异预解式][函数 $v(t) = E_(1-sigma)(b Gamma(1-sigma) t^(1-sigma))$ 精确地满足

$ v(t) = 1 + b integral_0^t (t-s)^(-sigma) v(s) dif s $ . ]

#proof[核 $(t-s)^(-sigma) s^gamma$ 在 $(0, t)$ 上可积并满足欧拉 Beta 卷积恒等式，逐次迭代该卷积即得。]

Schwarzian 导数把二阶线性方程与一阶 Riccati 方程联系起来。

#definition[Schwarzian 导数][在 $g'(x) != 0$ 处，

$ S(g)(x) = g'''(x)/g'(x) - 3/2 (g''(x)/g'(x))^2 $ . ]

它对 Möbius 后复合不变并满足上链法则；若 $w = g''/g'$，则 $w' = S(g) + w^2/2$。Hille 的定理断言：$G_1, G_2$ 解 $G'' + K G = 0$ 且 Wronskian 非零时，$g = G_1/G_2$ 满足 $S(g) = 2K$；反之由 $S(g) = 2K$ 出发，取 $s^2 = g'$ 即得 Wronskian 为 $-1$ 的基解 $s^(-1)$ 与 $g/s$。在开连通区间上，$S(g) = 0$ 的解恰为 Möbius 变换，常负值 $-a^2/2$ 的解为其与指数函数的复合。

Sturm–Liouville 方程 $(p u')' + q u = 0$ 可写成拟导数形式 $u' = u_1/p$、$u_1' = -q u$，其拟 Wronskian 在区间上为常数，Cauchy 问题唯一，非零解的零点都是单零点。

#theorem[Sturm–Picone 比较定理][设 $a < b$，$p_1, q_1, p_2, q_2$ 在 $[a, b]$ 上连续，且 $0 < p_2 <= p_1$、$q_1 <= q_2$。若 $u$ 与 $v$ 分别为相应方程的解，而 $u$ 在 $(a, b)$ 内有两个相邻零点，则 $v$ 在这两个零点之间至少有一个零点。]

#proof[在 $v$ 不为零的区间上对 Picone 商 $u u_1 - u^2 v_1/v$ 求导，其导数在上述系数比较下非负；结合 $u$ 在零点处的行为即得。]

Prüfer 变换 $u = r sin theta$、$u_1 = r cos theta$ 给出相位方程 $theta' = cos^2(theta)/p + q sin^2(theta)$，零点恰对应 $theta in pi bb(Z)$，并直接给出相位比较。

二阶阻尼方程 $x'' + a x' + b x = f$ 在系数局部可积时由积分恒等式定义温和解，Cauchy 问题整体唯一。以原点归一化的基本解对的 Wronskian 满足 Abel–Liouville 公式 $W(s) = exp(-integral_0^s a)$，故恒不为零；双参数基本函数

$ X(t, s) = (u_1(s) u_2(t) - u_2(s) u_1(t))/W(s) $

满足 $X(s, s) = 0$ 与 $partial_t X(s, s) = 1$，并给出常数变易表示。

#theorem[阻尼二阶方程的一致指数稳定性][若 $alpha <= a(t) <= A$、$beta <= b(t) <= B$ 且 $4B <= alpha^2$，则存在 $K, lambda > 0$ 使 $0 < X(t, s) <= K exp(-lambda (t - s))$（$s < t$），从而齐次方程的每个 Cauchy 解及其导数一致指数衰减。]

#proof[阻尼条件使每时刻的瞬时特征根都落在左半平面，对基本函数作能量估计并对系数取一致常数即可。]

条件 $4B <= alpha^2$ 不可去：$a = 0$、$b = 1$ 时解不衰减。

对自治方程 $x' = v(x)$，$alpha$ 极限集是 $omega$ 极限集在时间反演下的像。若轨道尾部相对紧，则极限集非空、连通，轨道到极限集的距离趋于零；紧集内正向轨道的每个极限点处都有一条完全的两侧解。

#theorem[LaSalle 零耗散判据][设轨道 $gamma$ 留在紧集 $K$ 内并满足 $gamma' = v(gamma)$，$V, W$ 在 $K$ 上连续，$W >= 0$，且沿轨线有 $V(gamma)' <= -W(gamma)$。则 $omega$ 极限集含于 $lr(\{ y in K | W(y) = 0 \})$，且其中每一点都落在一条始终停留在该零点集内的两侧解上；若该零点集全不连通，则 $gamma(t)$ 收敛到其中一点。]

#proof[极限集的不变性由 Arzelà–Ascoli 抽取完全解得到，$V$ 沿任何完全解单调且有下界，故 $W$ 在其上恒为零；连通性迫使全不连通情形的极限集为单点。]

对紧的不变目标集，同样的论证给出集合目标的全局一致渐近稳定性。

线性化稳定性由谱条件控制。Hurwitz 稳定实多项式的系数全为正，$k$ 阶主子式之和满足 $(-1)^k sigma_k > 0$，这些条件必要而不充分，Gershgorin 行和条件则给出充分判据。若 $P$ 为幂等矩阵，$A P = P A = 0$ 且 $P$ 固定 $op("ker") A$，则

$ exp(t A) = P + exp(t (A - P)) - e^(-t) P $ ，

且当 $A - P$ 的非零特征值都在开左半平面时，$exp(t A) -> P$，解一致指数收敛到 $P x(0)$；这等价于 $op("ker")(A^2) = op("ker") A$ 加上非零特征值实部为负的条件。反之，若线性化有正实部特征值，则平衡点不稳定；Jordan 块与 $op("diag")(0, 1)$ 说明半单性与谱条件均不可去。

其余主题与上述工具相衔接：Walter 的上下解定理在右端仅连续时给出夹在 $v <= w$ 之间的解，Kamke 的 K 型条件与 Metzler 雅可比保证合作系统的保序与序区间俘获；斜自伴路径的 Dyson 级数取酉值并满足时间平移与网格分解；Airy 型 Stokes 连接矩阵满足 $M_+ M_- M_+ = -T$，$N$ 势阱链的传递矩阵行列式为 1。

== 线性传播子、WKB 递推与安全屏障

设 $B$ 为实 Banach 代数，$p : bb(R) -> B$ 为连续路径。取路径 $p$ 的左时序 Dyson 级数在时刻 $t$ 的值，与路径 $-p$ 的时序 Dyson 级数在时刻 $s$ 的值相乘，所得元素记作 $U(t, s) in B$，称为 $p$ 从初始时刻 $s$ 到目标时刻 $t$ 的线性传播子。它满足 $U(t, t) = 1$、$U(t, u) U(u, s) = U(t, s)$ 与 $U(s, t) U(t, s) = 1$，并在 $bb(R) times bb(R)$ 上联合连续。固定 $s$ 时，$t |-> U(t, s)$ 满足 $dif/(dif t) U(t, s) = p(t) U(t, s)$；固定 $t$ 时，$s |-> U(t, s)$ 满足 $dif/(dif s) U(t, s) = -U(t, s) p(s)$。常值生成元 $a$ 给出 $U(t, s) = exp((t - s) a)$。

在实 Banach 空间 $X$ 上，若 $M : bb(R) -> cal(L)(X)$ 与 $f$ 连续，则齐次方程 $w' = M(t) w$ 的解满足 $w(t) = U(t, s) w(s)$，而非齐次初值问题 $w' = M(t) w + f(t)$、$w(t_0) = x_0$ 有唯一全局解

$ w(t) = U(t, t_0) x_0 + integral_(t_0)^t U(t, s) f(s) dif s . $

对两个标量函数 $u, v$，Wronskian $W(u, v) = u v' - u' v$ 在方程 $y'' = q y$ 的任意两个解上为常数；对 $(p y')' + r y' + q y = 0$ 的拟导数解有相应的加权 Abel 恒等式，自伴情形 $r = 0$ 时拟 Wronskian 恒定。

#theorem[Liouville–Abel–Jacobi 迹-行列式公式][设 $J subset.eq bb(R)$ 为区间，$A : bb(R) -> M_n(bb(R))$ 在 $J$ 上连续，$X$ 满足 $X' = A X$。则 $t |-> op("det") X(t)$ 在 $J$ 上可微，且

$ dif/(dif t) op("det") X(t) = op("tr")(A(t)) op("det") X(t) . $

特别地，$op("det") X$ 在 $J$ 上或者恒为零、或者恒不为零；$X(t)$ 的可逆性以及列向量的线性无关性也各自呈现同样的二分性。]

#proof[对行列式逐行求导并使用伴随矩阵恒等式，无需假设 $X(t)$ 可逆；所得一维线性方程给出结论。]

对连续矩阵路径还有 $op("det") U(t, s) = exp(integral_s^t op("tr")(A(tau)) dif tau) > 0$。

设 $F$ 为交换 $bb(K)$-代数，$D$ 为其 $bb(K)$-线性导子，势 $Q(planck) = sum_n Q_n planck^n$。设 $S(planck) = sum_n S_n planck^(n - 1)$，其中首项 $S_0 = s_0$ 给定且可逆。代入方程 $S^2 + D S = planck^(-2) Q$ 并比较 $planck$ 的各次幂，即得下述递推。

#theorem[形式 WKB Riccati 递推][序列 $S_n$ 满足 $S_0^2 = Q_0$ 以及

$ sum_(p + q = n + 1) S_p S_q + D S_n = Q_(n + 1) , $

后者对每个 $n$ 成立，且满足这些关系的序列唯一。记 $S^(+)$、$S^(-)$ 分别为以 $s_0$ 与 $-s_0$ 为首项的解，令 $S_"odd" = (S^(+) - S^(-)) / 2$、$S_"even" = (S^(+) + S^(-)) / 2$，则

$ 2 S_"odd" S_"even" + D S_"odd" = 0 , quad S_"odd"^2 + S_"even"^2 + D S_"even" = planck^(-2) Q . $]

当 $Q$ 只含 $planck$ 的偶次幂时，奇部与偶部分别只保留相应奇偶阶的系数。对波函数 $psi_(+)(x) = exp(phi(x) + A(x))$、$psi_(-)(x) = exp(phi(x) - A(x))$，其 Wronskian 等于 $-2 A'(x) exp(2 phi(x))$；若 $phi' = -s_"odd"' / (2 s_"odd")$，则 $exp(2 phi) s_"odd"$ 为常数。

设 $E$ 为实 Banach 空间，$F : bb(R) -> E -> E$，$x$ 为曲线，$rho > 0$。若 $F$ 在闭管 $lr(\{ (t, y) | t in [a, b] and norm(y - x(t)) <= rho \})$ 上联合 $C^1$，且空间导数关于 $y$ 为 $L$-Lipschitz，则称 $F$ 在 $x$ 附近管光滑。将 $F$ 沿径向收缩截断到闭管内，得到在整个空间上有定义且全局 Lipschitz 的向量场及其流 $Phi(t; t_0, xi)$。只要初值离 $x(t_0)$ 足够近，该流在整个区间上留在开管内，因而也就是原方程的解。

#theorem[管状流对初值的 Fréchet 可微性][设 $F$ 在 $x$ 附近管光滑，$0 < rho_1 < rho$，并设 $gamma_0(t) = Phi(t; t_0, xi_0)$ 在 $[a, b]$ 上始终留在半径 $rho_1$ 的开管内。则对每个 $t in [a, b]$，映射 $xi |-> Phi(t; t_0, xi)$ 在 $xi_0$ 处 Fréchet 可微，其导数为沿 $gamma_0$ 的变分方程 $V' = D_y F(t, gamma_0(t)) V$ 所生成的线性传播子；以该传播子作线性近似时，误差有关于 $norm(xi_1 - xi_0)^2$ 的二次界。]

#proof[把流写成截断场的积分方程，对初值线性化，并用空间导数的 Lipschitz 估计控制余项。]

相应地，若 $z' = A(t) z$ 而 $p' = -p A(t)$，则配对 $p(t)(z(t))$ 恒定；对偶轨迹由原传播子拉回得到，并满足后向伴随方程。

再设 $E$ 为实赋范空间。映射 $"wp" : E times E -> bb(R)$ 称为相容弱配对，如果它对第一变元次可加、对两个变元非负齐次、对同时变号不变，且 $"wp"(v, v) = norm(v)^2$；此时有 $abs("wp"(u, v)) <= norm(u) norm(v)$。若曲线 $z$ 在 $t$ 处可微、导数为 $v$，且 $s |-> norm(z(s))$ 也在 $t$ 处可微，则

$ norm(z(t)) (d/(dif t)) norm(z(t)) = "wp"(v, z(t)) . $

而 $"wp"_(+)(u, v) = norm(v) tau_(+)(v, u)$ 是相容弱配对，只要 $z$ 在 $t$ 处右可微，就有 $norm(z(t)) D^(+) norm(z)(t) <= "wp"_(+)(v, z(t))$。

连续、严格递增且在 $0$ 处取值为 $0$ 的函数 $alpha : bb(R) -> bb(R)$ 称为扩展 $cal(K)$ 类函数。给定控制仿射系统 $dot(x) = f(x) + g(x) u$、状态集 $X$、避开集 $A$、标量函数 $B$ 与输入约束集 $U_"set"$，安全集为 $lr(\{ x in X | B(x) <= 0 \})$，而 $x$ 处的容许控制集为

$ lr(\{ u in U_"set" | D B(x)(f(x) + g(x) u) <= -alpha(B(x)) \}) . $

#theorem[零化控制屏障函数的正向不变性][设 $alpha$ 为扩展 $cal(K)$ 类函数，$B$ 在 $X$ 上可微，且每个 $x in X$ 处的容许控制集非空。则安全集对 $dot(x) = f(x) + g(x) u$ 正向不变；任一在 $X$ 上选取容许控制的反馈 $pi$ 都使闭环系统从安全集出发的轨迹始终留在 $X without A$ 中。若控制空间为 Hilbert 空间、$U_"set"$ 闭凸，则对每个标称控制存在唯一的容许控制，使它到标称控制的距离最小；若标称控制本身容许，则它就是该解。]

沿轨迹对 $B$ 求导并应用比较函数不等式即得正向不变性；最小距离解的存在唯一性来自闭凸集上的投影。

== 阻尼行波、固支梁边值问题与分数阶初值问题

#definition[双稳态非线性][
设 $eta in (0,1)$。称 $f in C^1([0,1])$ 为具有不稳定阈值 $eta$ 的双稳态非线性，若它在 $[0,1]$ 中的零点恰为 $0$、$eta$、$1$，并且 $f'(0)<0$、$f'(eta)>0$、$f'(1)<0$。
]

于是 $f$ 在 $(0,eta)$ 上严格为负，在 $(eta,1)$ 上严格为正。三次 Allee 非线性 $u mapsto u(u-eta)(1-u)$ 是标准例子，并满足 $integral_0^1 u(u-eta)(1-u) dif u = (1-2eta)/12$。把 $f$ 在 $[0,1]$ 之外按端点处的一阶导数作仿射延拓，可得保持同样符号结构的整体 $C^1$ 函数。考虑阻尼二阶方程 $-u'' - c u' = f(u)$，它等价于平面向量场 $(u,v) mapsto (v,-c v - f(u))$。当 $f$ 全局 Lipschitz 时，该向量场也全局 Lipschitz，故整体解存在唯一，并在紧区间上连续依赖于初值与阻尼系数。令 $F(u) = integral_0^u f(s) dif s$，则机械能 $E(u,v) = v^2/2 + F(u)$ 沿解满足 $dif/(dif s) E(u(s),u'(s)) = -c (u'(s))^2$：$c>0$ 时能量严格递减，$c=0$ 时能量守恒。

#theorem[行波速度的符号][
设 $U$ 是 $-U'' - c U' = f(U)$ 的整体解，取值于 $(0,1)$，且 $U(s) -> 0$（$s -> -infinity$）、$U(s) -> 1$（$s -> +infinity$）。则 $c<0$ 当且仅当 $integral_0^1 f(u) dif u > 0$，而 $c>0$ 当且仅当 $integral_0^1 f(u) dif u < 0$。
]
#proof[
由 $s -> -infinity$ 时能量非正、$s -> +infinity$ 时能量趋于 $F(1) = integral_0^1 f$，再结合能量沿解的单调性即得。
]

例如对三次非线性，$U(s) = (1+exp(-s/sqrt 2))^(-1)$ 是波速 $c = sqrt 2 (eta - 1/2)$ 的精确行波。

#theorem[鞍点分支与阻尼比较][
设 $f$ 是全局 Lipschitz 的 Allee 型双稳态非线性，$c in bb(R)$ 任意。则存在不稳定鞍点分支 $u$，即 $u(s) -> 0$、$u'(s) -> 0$（$s -> -infinity$），且在充分小的 $s$ 处 $u>0$、$u'>0$；这样的分支在水平平移意义下唯一。记 $p(x) = u'(s)$，其中 $s$ 由 $u(s)=x$ 唯一确定，则 $p$ 满足 $p'(x) = -c - f(x)/p(x)$，且 $p(x)/x$ 在 $x -> 0^+$ 时趋于 $lambda^2 + c lambda + f'(0) = 0$ 的正根。若 $c_1 < c_2$，则在两条分支的公共上升段上有 $0 < p_2(x) < p_1(x)$，并且在 $(0,eta)$ 上一致地有 $abs(p_1(x)-p_2(x)) <= abs(c_1-c_2) x$。
]
#proof[
存在性与唯一性来自原点在相平面中的双曲鞍点结构；相速度方程由原方程消去时间变量得到，阻尼比较则由该一阶方程的逐点比较给出。
]

对偶变换 $(f,c,u) mapsto (-f(1-·),-c,1-u(-·))$ 把不稳定分支换成 $(1,0)$ 处的稳定分支。上述分支至少上升穿过整个 $(0,eta)$；对三次非线性，精确行波的相速度为 $x(1-x)/sqrt 2$。

四阶固支梁边值问题 $u^((4)) = phi$、$u(0)=u(1)=u'(0)=u'(1)=0$ 的 Green 函数为
$ G_0(t,s) = frac(1,6) cases(s^2 (1-t)^2 (3t - s - 2 t s) & "若" s <= t, t^2 (1-s)^2 (3s - t - 2 t s) & "若" s > t). $
记 $cal(G)_0 phi (t) = integral_0^1 G_0(t,s) phi(s) dif s$，并以 $G_1,G_2,G_3$ 表示它关于 $t$ 的各阶导数核。

#theorem[固支梁 Green 函数的精确界与边值问题][
$G_0$ 在 $[0,1]^2$ 上连续、非负，在内部严格为正，且关于 $(t,s)$ 对称、关于反射 $(t,s) mapsto (1-t,1-s)$ 不变；$G_0(t,s) <= 1/192$，并且 $integral_0^1 abs(G_0(t,s)) dif s <= 1/384$，等号在 $t = 1/2$ 处取得。对连续的 $phi$，$cal(G)_0 phi$ 是该边值问题的唯一经典解，且算子 $cal(G)_0$ 把 $C^n$ 提升为 $C^(n+4)$。
]
#proof[
正性与逐点界由显式表达式直接估计；精确的 $L^1$ 范数由 $integral_0^1 G_0(t,s) dif s = t^2(1-t)^2/24$ 取极大得到。解的刻画由 Green 函数表示与四重分部积分给出。
]

复合梯形求积对 $cal(G)_0$、$cal(G)_1$、$cal(G)_2$ 给出显式常数的 $O(N^(-2))$ 一致误差估计；对在对角线上有跳跃的 $G_3$，改用中点平均核可在内节点上得到 $O(N^(-2))$，而在端点处只有 $O(N^(-1))$，且误差 $1/(4N)$ 是精确的。

设 $E$ 为实 Banach 空间，$0 < m <= 1$。对 $f:[a,b] -> E$，令
$ D^m_(a^+) f(t) = frac(1,Gamma(1-m)) dif/(dif t) integral_a^t (t-s)^(-m) (f(s)-f(a)) dif s, $
并约定 $m=1$ 时它就是 $f'(t)$。在 $C^1$ 函数上，这一正则化导数与经典 Caputo 导数一致，并满足幂函数法则 $D^m_(a^+)(s-a)^beta = frac(Gamma(beta+1),Gamma(beta-m+1))(t-a)^(beta-m)$；连续线性映射与它交换。

#theorem[Volterra 等价与 Mittag-Leffler 比较][
设 $F$ 连续。则 $x$ 是初值问题 $D^m_(t_0^+) x(t) = F(t,x(t))$、$x(t_0)=x_0$ 在 $[t_0,T]$ 上的连续解，当且仅当
$ x(t) = x_0 + frac(1,Gamma(m)) integral_(t_0)^t (t-s)^(m-1) F(s,x(s)) dif s. $
在标量情形，若 $F(t) <= -lambda u(t)+mu$ 且 $lambda != 0$，则
$ u(t) <= (u(t_0)-mu/lambda) E_m(-lambda (t-t_0)^m) + mu/lambda, $
反向不等式以及逻辑斯蒂型上界同理。又若 $D^m_(t_0^+) x = x g(t)$、$g >= -K$ 且 $x(t_0)>0$，则 $x(t) >= x(t_0) E_m(-K(t-t_0)^m) > 0$。
]
#proof[
Volterra 等价由 Riemann–Liouville 积分的半群性质反演得到；比较原理利用核 $w^(m-1) E_(m,m)(-b w^m)$ 的正性及其尾积分 $integral_R^infinity w^(m-1) E_(m,m)(-b w^m) dif w = E_m(-b R^m)/b$。
]

在自治情形，扇形线性化判据表明：若线性化的谱与不稳定扇形 $lr(\{ abs(arg lambda) < m pi/2 \})$ 不相交，则平衡点局部渐近稳定；若谱落入该扇形内部，则平衡点不稳定。Hankel 围道变形给出不稳定扇形内 $E_m(mu r^m)$ 与 $r^(m-1) E_(m,m)(mu r^m)$ 的指数增长，增长率由 $op("Re")(mu^(1/m))$ 决定。

最后考虑分段光滑向量场。设 $F_1$、$F_2$ 分别作用于切换函数 $H$ 的两侧，李导数为 $L_F H(x) = D H(x)(F(x))$。在切换流形上，$L_F H != 0$ 刻画横截穿越；$L_F H = 0$ 而二阶李导数非零刻画非退化二次切触，此时恰为可见或不可见之一，且 $H mapsto -H$ 交换二者；沿 Filippov 滑动向量场，$L_F H$ 恒为零。设边界平衡分岔发生于 $(x^*,mu^*)$，记 $N$ 为可逆的 Jacobi 矩阵，$M = partial_mu F_1$，$C = D H$，$D = partial_mu H$，$E = F_2 - F_1$，均在分岔点取值。一阶线性化给出正则平衡的位移 $-(mu-mu^*) N^(-1) M$、容许性标量 $lambda_1 = (D - C^T N^(-1) M)(mu-mu^*)$，以及伪平衡的凸组合权重 $alpha_P = lambda_1/(C^T N^(-1) E)$。

#theorem[线性化边界平衡分岔的二分][
设 $sigma = -1$（取正侧）或 $sigma = 1$（取负侧）。若 $C^T N^(-1) E != 0$，则 $lambda_1 = (C^T N^(-1) E) alpha_P$。当 $sigma C^T N^(-1) E > 0$ 时，对每个 $mu != mu^*$ 恰有一条分支存留：$alpha_P<0$ 时正则平衡容许，$alpha_P>0$ 时正则平衡虚拟而由伪平衡替代。当 $sigma C^T N^(-1) E < 0$ 时，两条分支出现在同一侧，另一侧则都不容许。
]
#proof[
两个一阶方程组分别唯一可解，代入即得恒等式；分支的存留与消失由 $lambda_1$ 与 $alpha_P$ 的符号决定。
]

退化情形 $C^T N^(-1) E = 0$ 有实例表明一阶线性化不足以判定分岔类型。

== 常系数与全纯线性微分方程、退化行波与达布多项式

设 $U subset bb(C)$ 为开集，$A(z)$ 为元素在 $U$ 上全纯的 $n times n$ 复矩阵。称 $y$ 为一阶线性系统 $y'(z) = A(z) y(z)$ 在 $U$ 上的解，若每个分量在 $U$ 上复可微并满足该方程。给定全纯系数 $a_0, dots, a_(n-1)$，标量 $n$ 阶方程
$ psi^((n))(z) + sum_(j=0)^(n-1) a_j(z) psi^((j))(z) = 0 $
可经伴随矩阵化为一阶系统：前 $n-1$ 行把向量移位，最后一行给出各阶导数的线性组合。

#theorem[全纯线性方程的柯西问题][
设 $R > 0$，$A$ 的元素在圆盘 $D(z_0, R)$ 上全纯。则对任意 $y_0 in bb(C)^n$，存在唯一的解 $y$ 定义在整个 $D(z_0, R)$ 上，满足 $y(z_0) = y_0$；若 $A$ 的元素为整函数，则 $y$ 为整函数。标量 $n$ 阶方程同理。特别地，方程 $psi'' - z psi = 0$ 有整函数基本解组，其 Wronskian 恒等于 $1$。
]
#proof[在紧子圆盘上用柯西积分估计得到与中心无关的一致延拓步长，沿半径归纳并用凸性中点延拓覆盖整个圆盘；唯一性由局部唯一性限制到各子圆盘得到。]

若全纯函数在 $z_0$ 处的直到 $k-1$ 阶导数全为零，则它在整个圆盘上可分解为 $(z - z_0)^k g(z)$，其中 $g$ 全纯。二阶方程 $psi'' + a_1 psi' + a_0 psi = 0$ 的两个解的 Wronskian 满足 $W' = -a_1 W$，故 $a_1 = 0$ 时它为常数。

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$。对 $c_0, dots, c_n in bb(K)$，令
$ D_c f = sum_(k=0)^n c_k f^((k)), quad P_c(X) = sum_(k=0)^n c_k X^k . $
算子 $D_c$ 对加法、数乘、平移与求导封闭，并把 $C^(n+m)$ 函数映为 $C^m$ 函数。$D_c f = 0$ 在区间 $I$ 上的 $C^n$ 解构成 $bb(K)$-线性空间，对限制、和、差、数乘与求导封闭。

#theorem[常系数齐次方程的解空间][
设 $n >= 1$，$c_n = 1$，$I$ 为非空开凸集，$t_0 in I$。则 $f mapsto (f(t_0), f'(t_0), dots, f^((n-1))(t_0))$ 是解空间到 $bb(K)^n$ 的线性同构；特别地解空间为 $n$ 维，初值问题存在唯一，解自动光滑并可延拓到整个 $bb(R)$。
]
#proof[一阶化：解的喷量向量满足 $Y' = A_c Y$，其中 $A_c$ 为 $c$ 的伴随矩阵；常系数一阶系统的解为 $t mapsto exp((t - t_0) A_c) Y_0$，其半群性质给出存在唯一性与光滑性，而 $Y$ 的第一分量即原方程的解。]

若 $P_c$ 在 $bb(C)$ 上分解为 $product_i (X - lambda_i)^(m_i)$，则指数单项式 $t^j e^(lambda_i t)$（$0 <= j < m_i$）在任意非空开集上线性无关，并构成解空间的一组基；实系数情形可换成由实指数、衰减余弦与衰减正弦单项式组成的基。根互异时解为 $sum_i c_i e^(lambda_i t)$。重复根不可省：$y'' = 0$ 的解 $x$ 不属于互异指数函数张成的空间；而 $y'' + y = 0$ 的实解恰为 $a cos x + b sin x$。

#definition[退化行波的剖面][
设 $a_0 <= b_0$，$f, D, g : bb(R) -> bb(R)$，$c in bb(R)$，并记 $h = f'$。区间 $I$ 上取值于 $[a_0, b_0]$ 的连续函数 $phi$ 称为方程 $rho_t + f(rho)_x = (D(rho) rho_x)_x + g(rho)$ 的行波 $rho(x, t) = phi(x - c t)$ 的弱解，若它在分布意义下满足剖面方程
$ (D(phi) phi')' + (c - h(phi)) phi' + g(phi) = 0 . $
若此外 $A compose phi$ 在每个闭子区间上绝对连续，其中 $A(rho) = integral_(a_0)^rho D(s) dif s$，且其增量等于剖面方程在该区间上积分所得的右端，则称 $phi$ 为 Kirchhoff 解。
]

#theorem[通量化与奇异一阶方程][
设 $p < q$，$h, D, g$ 在 $[p, q]$ 上连续且 $D g > 0$ 于 $(p, q)$。严格递减的古典行波 $phi$ 经通量 $z(phi(xi)) = D(phi(xi)) phi'(xi)$ 化为奇异一阶方程
$ z'(r) = h(r) - c - D(r) g(r) / z(r), quad z < 0 $
的解；反之，其解经求积坐标 $T(r) = integral^r D(s) / z(s) dif s$ 的反函数给出剖面，重构至多相差一个水平平移。对每个 $c in bb(R)$ 与每个 $ell <= 0$，该方程存在唯一解 $z$，在 $[p, q]$ 上连续、在 $(p, q)$ 上严格为负且 $z(q) = ell$。
]

若 $f, D in C^1[a_0, b_0]$、$g in C^0[a_0, b_0]$，则 Kirchhoff 解在每个开子区间上是 $C^2$ 古典解。弱解在内点 $xi_0$ 两侧拼接，当且仅当左右通量极限相等；在平衡点处通量为零时可接上常值尾段，左导数不为零时延拓在接合点处不可微。

设 $D > 0$ 于 $(p, q)$，$g > 0$ 于 $[p, q)$，$g(q) = 0$。对每个速度 $c$ 都存在从 $-infinity$ 处的平衡点 $q$ 递减连接到有限右端点处 $p$ 的半波前；若 $D(p) = 0$，则存在临界速度 $c_*$，使右端点通量消失当且仅当 $c >= c_*$。在 $g(p) > 0$ 的退化端点，记 $s_(-)$、$s_(+)$ 为方程 $s^2 - (h(p) - c) s + D'(p^+) g(p) = 0$ 的两个根，则 $z / D$ 在端点处的极限当 $c_* < c$ 时为 $g(p) / s_(-)$，当 $c = c_*$ 且 $D'(p^+) > 0$ 时为 $g(p) / s_(+)$，当 $c = c_*$ 且 $D'(p^+) = 0$ 时为 $-infinity$；端点通量严格为负时极限为 $-infinity$。

#definition[达布函数与达布多项式][
设 $iota$ 为有限指标集，$phi$ 为 $bb(R)^iota$ 上的映射，$U subset bb(R)^iota$。函数 $p$ 称为沿 $phi$ 在 $U$ 上的离散达布函数，若存在余因子 $C$ 使 $p(phi(x)) = C(x) p(x)$ 对所有 $x in U$ 成立；$p$ 为多项式时称为离散达布多项式。对多项式向量场 $F$，多项式 $P$ 称为连续达布多项式，若其李导数 $sum_i F_i partial_i P$ 等于 $bar(C) P$；对一般向量场 $f$，可微函数 $p$ 满足 $cal(L)_f p = bar(c) p$ 时称为连续达布函数。
]

#theorem[达布多项式的代数闭包][
离散达布函数对限制到子集、数乘、同余因子的加法、逐点乘积与非负整数幂封闭。若余因子在 $U$ 上为有理函数 $N / D$ 且 $D$ 在 $U$ 上不消失，则总次数不超过 $d$ 的离散达布多项式恰为满足 $D(x) P(phi(x)) = N(x) P(x)$ 的多项式，构成有限维线性空间；由正次数因子构造的次数受限的有理余因子候选只有有限多个。
]

沿向量场 $f$ 的积分曲线 $gamma$，连续达布函数满足 $(p compose gamma)' = bar(c)(gamma) (p compose gamma)$，故在余因子连续时
$ p(gamma(t)) = exp(integral_s^t bar(c)(gamma(u)) dif u) p(gamma(s)) . $
于是零点集沿积分曲线不变，余因子恒为零时 $p$ 为首次积分。离散关系是连续关系的步长极限：若离散余因子满足 $(C_h - 1) / h -> bar(c)$，则极限函数满足连续达布关系。

以雅可比行列式为余因子的离散达布关系使逆密度测度 $abs(p)^(-1) dif x$ 在像集上保持不变。沿流 $Phi_t$，雅可比矩阵满足变分方程 $dif / dif t J_(Phi_t)(x) = J_f(Phi_t(x)) J_(Phi_t(x))$，从而
$ det J_(Phi_t)(x) = exp(integral_0^t op("div") f(Phi_s(x)) dif s) . $
特别地，无散向量场的全局 $C^2$ 流保体积。

== 时滞微分方程、非共轭性与迟滞算子

设 $B$ 为赋范实代数，$A_0, A_1 in B$，$tau >= 0$。考虑带零初值的离散时滞线性方程 $X'(t) = A_0 X(t) + A_1 X(t - tau)$。

#definition[步进基本解][设 $tau > 0$。基本解 $X(t)$ 由步进法递归定义：$t < 0$ 时 $X(t) = 0$；在首段 $[0, tau]$ 上 $X(t) = op("exp")(t A_0)$，第 $k+1$ 段由以 $A_1 X(t - tau)$ 为非齐次项的常数变易公式延拓。它在 $[0, infinity)$ 上连续，$X(0) = 1$，并同时满足积分方程
$ X(t) = 1 + integral_0^t (A_0 X(s) + A_1 X(s - tau)) dif s $
与
$ X(t) = 1 + integral_0^t (X(s) A_0 + X(s - tau) A_1) dif s $。]

由 Grönwall 不等式有先验估计 $norm(X(t)) <= norm(1) op("exp")((norm(A_0) + norm(A_1)) t)$；当 $tau = 0$ 时基本解退化为 $op("exp")(t (A_0 + A_1))$。取 $B$ 为 $d$ 阶实矩阵代数，即得线性系统 $x'(t) = J_0 x(t) + J_1 x(t - tau)$ 的基本矩阵解。

#theorem[常数变易公式][设 $J_0, J_1 in M_d(bb(R))$，$X(t)$ 为相应的基本矩阵解，$tau >= 0$，$T >= 0$。若 $x$ 在 $[-tau, T]$ 上连续，$f$ 在 $[0, T]$ 上连续，且 $x$ 在 $[0, T]$ 上满足
$ x(t) = x(0) + integral_0^t (J_0 x(s) + J_1 x(s - tau) + f(s)) dif s $，
则
$ x(t) = X(t) x(0) + integral_0^t X(t - s) f(s) dif s $。]

#proof[在每个步长区间上写出非齐次方程的常数变易公式并逐段拼接，端点处取值一致。]

首一滞后型指数拟多项式 $P(z; tau) = z^n + sum_k p_(0 k) z^k + sum_j (sum_k p_(j k) z^k) op("exp")(-z tau_j)$ 是整函数，其导数与时滞参数联合连续。对参数化整函数族，有

#theorem[右半平面零点数的不变性][设 $F(t, z)$ 在 $[a, b] times bb(C)$ 上连续，$z mapsto F(t, z)$ 为整函数，$z$-导数关于 $(t, z)$ 联合连续，且存在统一的根半径界：存在 $R > 0$，使 $Re z >= -sigma_0$、$norm(z) >= R$ 时 $F(t, z) != 0$。若 $F(t, z)$ 在虚轴上处处不为零，则它在开右半平面内的零点总数与 $t$ 无关。]

#proof[零点只能出现在某个紧圆盘内，由辐角原理，零点总数是 $t$ 的连续整数值函数，因而为常数。]

应用于离散时滞系统的特征函数 $op("det")(z I - J_0 - op("exp")(-z tau) J_1)$，得稳定性判据：若某个非负时滞处所有特征根位于开左半平面，且沿非负时滞的连续路径虚轴上始终无根，则路径上处处稳定。谱稳定还蕴含谱间隙 $gamma_0 > 0$，借助预解式的解析延拓与 Fourier 反演，基本矩阵解指数衰减，即 $norm(X(t)) <= M op("exp")(-gamma t)$；非线性项连续且在原点超线性相切时即得线性化指数稳定性原理。在简单虚轴根 $plus.minus i omega_0$ 与横截条件下，方程 $x'(t) = J_0 x(t) + J_1 x(t - tau) + N(x(t), x(t - tau))$（$N$ 在原点实解析，$N(0, 0) = 0$，$D N(0, 0) = 0$）在 $(tau_0, 0)$ 附近有解析的非常数周期解分支。例：$x'(t) = -x(t - tau) - x(t)^3$ 在 $tau_0 = pi/2$、$omega_0 = 1$ 处发生 Hopf 分岔，而在 $tau in [0, pi/2)$ 上原点局部指数稳定。解析叠加基于以 $(1 + abs(n))^k$ 为权的周期 Wiener 代数：Fourier 求值对卷积乘法，导数对应系数乘以 $i n$，一阶消失的解析非线性项可提升为该代数上的解析算子。

设权函数 $rho_j$ 在开区间 $I$ 上非零。Pólya–Trench 准导数定义为 $D_0 u = u / rho_0$、$D_(k+1) u = (D_k u)' / rho_(k+1)$，其线性性、局部性与正则性对复合封闭。

#theorem[核的展开与非共轭性][设 $I$ 为含基点 $x_0$ 的开凸集。由迭代积分定义的 Trench–Frobenius 基 $phi_0, dots, phi_(m-1)$ 满足 $D_k phi_j = delta_(k j)$，其 Wronskian 为 $product_(j=0)^(m-1) rho_j^(m - j)$，故构成扩充完全 Chebyshev 系。每个满足 $D_m u = 0$ 的 $C^m$ 解唯一地展开为它们的线性组合；当权解析且为正时，非零解的零点阶数之和不超过 $m-1$。]

#proof[对偶关系由迭代积分的定义归纳得到，Wronskian 乘积公式随之成立；展开的存在性由关于 $x_0$ 的递推给出，唯一性由在 $x_0$ 处的对偶求值给出。]

设 $v in bb(R)$，$alpha > 0$，$cal(L) u = -u'' - v u' + alpha u$。齐次方程的特征根为 $lambda_1 = (-v - sqrt(v^2 + 4 alpha)) / 2$ 与 $lambda_2 = (-v + sqrt(v^2 + 4 alpha)) / 2$，Green 核在 $r >= 0$ 时为 $(sqrt(v^2 + 4 alpha))^(-1) op("exp")(lambda_1 r)$，在 $r < 0$ 时为 $(sqrt(v^2 + 4 alpha))^(-1) op("exp")(lambda_2 r)$。两支在原点相接，核连续且双边指数衰减，$integral bb(R) G(r) dif r = 1/alpha$。卷积 $u = G * h$ 给出整直线预解式：对有界 $h$ 有 $abs(u(x)) <= M / alpha$ 与 $abs(u'(x)) <= 2 M / sqrt(v^2 + 4 alpha)$；对连续 $h$ 它是 $C^2$ 的并满足 $cal(L) u = h$，且保持亚临界指数衰减。

#theorem[整直线最大值原理][若 $w$ 连续且有上界，并且在每个满足 $w(x) > 0$ 的点 $x$ 处存在局部 $C^2$ 的支撑下解 $u$：$u <= w$，$u(x) = w(x)$，$cal(L) u(x) <= 0$，则 $w <= 0$。]

#proof[取对称指数障碍 $psi_mu(x) = op("exp")(mu x) + op("exp")(-mu x)$，其中 $0 <= mu$ 小于核的衰减率。此时 $cal(L) psi_mu > 0$，且在充分大的 $abs(x)$ 处障碍严格大于 $w$；由支撑下解排除正的极大值，再令 $mu -> 0$ 即得结论。]

由此得到与预解式的比较、有界解的唯一性，以及允许严格角点的分段 $C^2$ 变体。配合指数权 $op("exp")(-mu abs(x))$ 下的整直线 Arzelà–Ascoli 判别，等度连续且在无穷远一致消失的函数族有紧闭包；预解式把有界集映为等度连续族，故它在亚临界指数衰减集上的像是相对紧的。

设输入 $u$ 在 $[0, infinity)$ 上局部绝对连续。标量 Duhem 方程为 $y(0) = gamma_0$，$y'(t) = f_1(u(t), y(t)) u'(t)$（当 $u'(t) >= 0$）或 $y'(t) = f_2(u(t), y(t)) u'(t)$（当 $u'(t) < 0$），解局部绝对连续且方程几乎处处成立。

#theorem[全局适定性与算子性质][设 $f_1, f_2$ 连续，且存在 $mu_1, mu_2$ 使
$ (f_1(v, gamma_1) - f_1(v, gamma_2))(gamma_1 - gamma_2) <= mu_1(v)(gamma_1 - gamma_2)^2 $
与
$ (f_2(v, gamma_1) - f_2(v, gamma_2))(gamma_1 - gamma_2) >= -mu_2(v)(gamma_1 - gamma_2)^2 $
成立。则对每个初值存在唯一解，从而定义迟滞算子 $cal(H)(u, gamma_0)$。它对初值连续依赖，是 Volterra 因果的，在输入右移下满足半群性质，并在单调的局部绝对连续时间重参数化下率无关。]

#proof[存在性由 Carathéodory 定理给出，唯一性与对初值的连续依赖由扰动方程的平方型 Grönwall 比较得到；因果性、半群性质与率无关性由解的积分表示推出。]

在单调输入段上，率无关性把时间参数换成输入参数：上升分支是 $gamma'(v) = f_1(v, gamma(v))$ 的解，下降分支是 $gamma'(v) = f_2(v, gamma(v))$ 的解。分支保序且不同初值的上升分支互不相交；反向单侧 Lipschitz 条件保证分支方程在全直线上双向可解。对简单周期输入，Poincaré 返回映射是上升支与下降支的复合，净增量有积分表示；它在反向条件下严格单调，谷值与峰值序列共单调，且一旦相邻两个谷值相等，以后各周期完全重复。

== 周期 Hill 方程与加权半线性 Dirichlet 问题的谱

设 $q in L^1([0,1])$ 取实值，考察带谱参数的 Hill 方程
$ -y'' + q(x) y = lambda y, quad x in [0,1]. $
解按 Carathéodory 意义理解：$y$ 与 $y'$ 在 $[0,1]$ 上连续，并满足积分恒等式
$y(t) = y(0) + integral_0^t y'(s) dif s$ 与
$y'(t) = y'(0) + integral_0^t (q(s) - lambda) y(s) dif s$。
由 Grönwall 不等式，初值问题有唯一解，解空间是二维的。

#definition[基本解与判别式][
设 $theta$ 与 $phi$ 分别为满足初值 $(1,0)$ 与 $(0,1)$ 的实基本解，基本矩阵为
$ mat(delim: "(", theta, phi; theta', phi') $。
判别式定义为 $Delta(q,lambda) = theta(1) + phi'(1)$，即基本矩阵在 $x=1$ 处的迹。
]

#lemma[判别式与 Prüfer 相位][
Green 恒等式给出 $theta phi' - theta' phi = 1$。函数 $lambda |-> Delta(q,lambda)$ 连续可微，在 $|Delta| < 2$ 处有 $phi(1) Delta'(lambda) < 0$，且当 $lambda -> -infinity$ 时 $Delta(q,lambda) -> +infinity$。
若 $alpha = alpha(q,lambda,x)$ 是方程
$ alpha' = "cos"^2 alpha + (lambda - q) "sin"^2 alpha, quad alpha(0) = 0 $
的解，则有极坐标表示 $phi = rho "sin" alpha$，其中 $rho > 0$；对 $x > 0$，相位关于 $lambda$ 严格递增且连续，并在每个 $k pi$ 处向上穿过。
]

#theorem[Dirichlet 谱、谱带交错与高频渐近][
对每个 $k >= 0$，存在唯一的 $D_k$ 使 $alpha(q,D_k,1) = (k+1) pi$；它是 $[0,1]$ 上 Dirichlet 问题的第 $k$ 个特征值，$D_k$ 关于 $k$ 严格递增并趋于 $+infinity$。
若 $lambda_n$ 与 $mu_n$ 分别为由 $Delta = 2$ 与 $Delta = -2$ 排成的周期与反周期特征值，则
$ mu_(2m) <= D_(2m) <= mu_(2m+1) < lambda_(2m+1) <= lambda_(2m+2) < D_(2m+2). $
此外
$ D_k - (k+1)^2 pi^2 -> integral_0^1 q(t) dif t, $
且第 $n$ 个不稳定带的长度随 $n -> infinity$ 趋于 $0$。
]

#proof[
取 $lambda = s^2$，$s>0$，并引入修正相位 $beta$，它满足 $beta' = s - (q/s) sin^2 beta$、$beta(0)=0$。估计 $abs(beta(1) - s) <= s^(-1) integral_0^1 abs(q)$ 与 $abs(alpha - beta) < pi/2$ 把相位夹在 $s$ 的邻域内，于是每个水平 $(k+1) pi$ 恰被取到一次，并给出
$ ((k+1/2) pi)^2 <= D_k <= ((k+3/2) pi)^2. $
谱带的交错由判别式在稳定区间内的单调性读出；渐近式则来自判别式的二阶高频展开。
]

将 $Q$ 换成 $L$ 周期连续函数，周期算子 $L_Q = -upright("d")^2 / upright("d")x^2 + Q$ 定义在 $H^2_"per"([0,L])$ 上，它关于 $L^2$ 内积自伴，特征值 $lambda_n(Q)$ 按重数不减排列并趋于 $+infinity$，相应特征函数构成标准正交基。基态特征值是单重的，其特征函数在圆周上处处不为零；$f$ 属于 $L_Q$ 的值域当且仅当它与核中每个元素正交。

#theorem[Floquet 惯性定理][
设核中含有在 $[0,L)$ 内恰有两个单零点的周期解 $p$。若 $y$ 与 $p$ 线性无关，并令 $theta$ 由
$ y(x+L) = y(x) + theta p(x) $
确定，则 $theta > 0$ 时 Morse 指数为 $2$、零度为 $1$；$theta = 0$ 时零度为 $2$。常势 $Q = -1$、$L = 2 pi$、$p = "sin" x$ 时相应数据为 $(1,2)$。
Morse 指数与零度在势函数的平移下保持不变；若 $Q$ 处处严格为正，则二者同时为零。
]

#proof[
Wronskian 的守恒给出平移常数 $theta$，并刻画核的维数。Picone 恒等式与在零点处粘合的二次型把 $p$ 的两个零点区间上的能量化为零，由此得到二维非正子空间；Courant–Fischer 极小极大刻画给出反向的不等式。
]

#definition[加权半线性 Dirichlet 问题][
设 $p > 1$，$"Phi"_p(s) = abs(s)^(p-2) s$，$P$ 与 $q$ 在 $[a,b]$ 上连续且严格为正。考察
$ (P(t) "Phi"_p(v'(t)))' + lambda q(t) "Phi"_p(v(t)) = 0, quad v(a) = v(b) = 0. $
]

分部积分给出能量恒等式
$ integral_a^b P(t) abs(v'(t))^p dif t = lambda integral_a^b q(t) abs(v(t))^p dif t, $
故非平凡解对应的 $lambda$ 为正；又由准导数能量的 Grönwall 估计，解的零点都是单重的。常权情形由广义正弦函数给出全部解：它在 $k$ 阶模的内部零点恰为 $k-1$ 个。

#theorem[加权半线性 Dirichlet 谱与 Zhang 估计][
对每个 $k >= 1$ 存在唯一的特征值 $lambda_k$，其特征函数在 $(a,b)$ 内恰有 $k-1$ 个零点；$lambda_k$ 关于 $k$ 严格递增并趋于 $+infinity$，且每个非平凡 Dirichlet 解都落在唯一的节点模中。
常权时
$ lambda_k = lr((frac(k pi_(p)^"Z", b - a)))^p, quad pi_(p)^"Z" = (p-1)^(1/p) pi_(p), $
其中 $pi_(p)$ 是广义正弦函数的半周期；对 $P = 1$ 的一般正权 $q$ 有双侧估计
$ lr((frac(k pi_(p)^"Z", integral_a^b "max"(1, q(t)) dif t)))^p <= lambda_k <= lr((frac(k pi_(p)^"Z", integral_a^b "min"(1, q(t)) dif t)))^p. $
]

#proof[
写 $lambda = (p-1) alpha^p$，构造加权 $p$-Prüfer 相位 $psi_alpha$，它满足
$ psi_alpha' = alpha lr((P^(-1/(p-1)) abs("cos"_p psi_alpha)^p + q abs("sin"_p psi_alpha)^p)), quad psi_alpha(a) = 0, $
并令射击解为 $v = e "sin"_p psi_alpha / alpha$，其中 $e>0$ 为显式的振幅。终端相位关于 $alpha$ 严格递增且在 $alpha -> infinity$ 时无界，故每个水平 $k pi_(p)$ 恰被取到一次；零点计数由相位的严格单调性读出，双侧界由相位方程右端关于权函数的比较得到。
]

== 周期线性方程的谐波平衡、差分包含不变性与 Liénard 中心

设 $n >= 1$，系数 $a_0, dots, a_(n-1) : bb(R) -> bb(R)$ 连续。标量方程
$ y^((n))(t) + sum_(j=0)^(n-1) a_j(t) y^((j))(t) = 0 $
可写成一阶系统 $v' = A(t) v$，其中伴随矩阵 $A(t)$ 的前 $n-1$ 行是移位行，最后一行为 $-a_0(t), dots, -a_(n-1)(t)$，因而 $op("tr") A(t) = -a_(n-1)(t)$。系数的连续性与周期性逐项转移为矩阵的相应性质，反之亦然。

#theorem[伴随系统等价][设 $n >= 1$ 且系数连续。函数 $y$ 是上述标量方程的 $C^n$ 解，当且仅当它的射流向量 $v(t) = (y(t), y'(t), dots, y^((n-1))(t))$ 满足 $v' = A(t) v$；此时 $v$ 由初值经 Dyson 级数传播子给出。若系数以 $T$ 为周期，则单值矩阵的行列式由 Liouville–Floquet 公式给出，由 $a_(n-1)$ 的积分给出。]
#proof[前 $n-1$ 个分量方程只是求导的记法，最后一个分量方程还原标量方程；反之把解的各阶导数排成向量即可。行列式公式由迹的积分得到。]

基本对象是 Floquet 模式 $Y(xi) = e^(s xi) r(xi)$，其中 $s in bb(C)$，$r$ 以 $T$ 为周期。它满足 $Y' = A Y$ 当且仅当 $r' = (A - s) r$；等价地，$e^(s T)$ 是单值矩阵的特征值。把指数平移 $i k Omega$ 同时把周期因子乘以 $e^(- i k Omega xi)$ 不改变模式，故指数可折叠到第一布里渊区 $[-Omega / 2, Omega / 2)$，其中 $Omega = 2 pi / T$。实系数系统的模式成共轭对出现；按 $op("Re") s$ 的符号，模式分别有界、指数衰减或无界。虚部落在 $Omega bb(Z)$ 中时模式以 $T$ 为周期，落在 $(k + 1/2) Omega$ 时反周期并以 $2 T$ 为周期，虚部为 $(p / q) Omega$ 时以 $q T$ 为周期；频率与 $Omega$ 不可公度且模式至少含两个非零谐波时，Bohr–Fourier 系数表明模式不是周期的。

当 $A(xi) = sum_(k in S) e^(i k Omega xi) J_k$ 是有限三角矩阵值函数时，把模式展开为 $Y(xi) = sum_(h in bb(Z)) e^((i h Omega + s) xi) r_h$，方程就变成关于系数序列的谐波平衡方程
$ (cal(H) r)_h = sum_(k in S) J_k r_(h-k) - i h Omega r_h = s r_h . $

#theorem[谐波平衡与截断残差][设 $Omega > 0$。若 $sum_h (abs(h) + 1) norm(r_h) < infinity$，则上述 Floquet 级数是 $Y' = A Y$ 的 $C^1$ 解，当且仅当 $r$ 满足谐波平衡方程。把谐波指标截断到 $-M, dots, M$ 得到有限维矩阵，其特征向量给出截断多项式；该截断解的残差只落在溢出频带 $M < abs(h) <= M + K$ 内，其中 $K = max_(k in S) abs(k)$，并且边缘模的残差范数有显式界。]
#proof[逐项求导后比较各谐波的系数即得等价性；截断只破坏有限个指标之间的耦合，溢出项的频率支集由 $abs(h) <= M + K$ 限制。]

下面转向差分包含。设 $E$ 为有限维赋范空间，$H$ 为 Marchaud 集值映射，考虑 $dot(gamma)(t) in -H(gamma(t))$ 的离散扰动格式，扰动项满足 Kushner–Clark 条件，此类噪声对加法、取负与差封闭。扰动轨道留在紧集内时，其 $omega$-极限集非空且含于该紧集，轨道到它的距离趋于零；由此可抽出极限曲线并实现短时跟踪。若漂移一致有界、等度连续且按块平均一致收敛到 $H$，步长缓变递减，则格式可化为带 Kushner–Clark 噪声的扰动图扩大系统。

#definition[内部链传递集][非空紧集 $L subset E$ 称为关于 $H$ 内部链传递，若对任意 $epsilon > 0$、$T > 0$ 与 $z_1, z_2 in L$，存在有限段解轨道，每段历时超过 $T$，相邻两段的端点相距小于 $epsilon$，且整条链停留在 $L$ 内。]

#theorem[集值不变性原理][设 $L$ 是 Marchaud 映射 $H$ 的内部链传递集，$Psi$ 是 $X$ 上相对于 $A$ 的 Lyapunov 函数，且 $Psi(A inter L)$ 的内部为空，则 $Psi$ 在 $L$ 上取常值。特别地，扰动 Kushner–Clark 轨道与 Cesàro 平均漂移轨道的极限集落在 $L$ 内，且 $Psi$ 沿轨道收敛到该常值。]
#proof[内部链传递集是弱不变的：其中每一点都能出发一段留在 $L$ 内的有限时域解。把链连接起来并与 $Psi$ 的单调性比较，若 $Psi$ 在 $L$ 上取两个不同值，就得到一条使 $Psi$ 严格下降的链，与 $Psi(A inter L)$ 无内部矛盾。]

再考虑 Liénard 方程 $y'' + f(y) y' + g(y) = 0$。原点附近每条轨道都闭时称原点为局部相位中心，周期相同时称等时中心。Sabatini 的 $tau$ 泛函为
$ tau(y) = lr(( integral_0^y s f(s) dif s ))^2 - y^3 (g(y) - g'(0) y) . $
Cherkas 坐标变换实解析且局部逆为奇函数；配合极角提升与角速度的单调估计，可得恢复力为奇函数时的局部比较盒。

#theorem[Liénard 相位中心的奇性判据][设 $f, g$ 在 $0$ 处实解析，$f(0) = g(0) = 0$ 且 $g'(0) > 0$。则原点是局部相位中心，当且仅当 $f$ 与 $g$ 在 $0$ 的某个邻域内都是奇函数。]
#proof[充分性用 Cherkas 坐标把系统化为可比较的角向方程，奇性使角速度的估计在比较盒内对称，每条轨道因而闭合。必要性沿分支方程作 Grönwall 比较，再用绕数的步长得到矛盾：阻尼或恢复力不奇时，轨道转过固定角度后无法回到出发的一侧。]

简谐振子给出等时中心与相位中心的例子，二次阻尼给出反例。

最后考虑竞争型捕食–猎物系统
$ m_1' = alpha (1 - m_1 / K) m_1 - beta m_1 m_2, quad m_2' = -delta m_2 + gamma m_1 m_2 . $
当参数为正时，它有唯一的正平衡点 $(u, w) = (delta / gamma, alpha (gamma K - delta) / (beta gamma K))$，其第二个分量为正当且仅当 $delta < gamma K$。函数
$ V(x, y) = gamma (x - u - u log(x / u)) + beta (y - w - w log(y / w)) $
在正象限上非负，且只在平衡点处为零。

#theorem[全局渐近稳定性][设 $alpha, K, beta, delta, gamma > 0$ 且 $delta < gamma K$。从正初值出发的解在 $[0, infinity)$ 上整体存在且唯一，始终保持严格正并留在一个紧的正矩形内；平衡点 $(u, w)$ 是 Lyapunov 稳定的，且任意正初值的解都收敛到它。]
#proof[沿解求导得 $V'(t) = -(alpha gamma / K) (m_1(t) - u)^2 <= 0$，故 $V$ 沿轨道不增；结合一致正界与极限集的不变性即得收敛。整体存在性由有限时域的先验界给出，不需要 $delta < gamma K$。]

== Lyapunov 极限点排除、平面全局结构与测度微分方程的谱理论

设 $E$ 为实赋范向量空间，$U subset E$ 为开集，$F : E -> E$ 为向量场，$V : E -> bb(R)$ 为标量函数。$V$ 沿 $F$ 的一阶轨道导数定义为 $cal(L)_F V (x) = D V(x)(F(x))$，二阶轨道导数为 $cal(L)_F^2 V (x) = D(cal(L)_F V)(x)(F(x))$。若 $gamma$ 是 $F$ 在 $U$ 中的正向轨道而 $V$ 可微，则 $V(gamma(t))$ 的导数为 $cal(L)_F V(gamma(t))$；当 $F in C^1(U)$、$V in C^2(U)$ 时，$cal(L)_F V$ 仍为 $C^1$，且 $cal(L)_F V(gamma(t))$ 的导数为 $cal(L)_F^2 V(gamma(t))$。

#theorem[严格 Lyapunov 排除][
设 $E$ 为实 Banach 空间，$U subset E$ 为开集，$F in C^1(U)$。若 $V$ 在 $U$ 上可微且 $cal(L)_F V < 0$ 于 $U$，则 $U$ 中没有点是任何正向轨道的 $omega$-极限点；若 $U$ 单连通，$V in C^2(U)$，且 $cal(L)_F V$ 与 $cal(L)_F^2 V$ 在每点不同时为零，则同样结论成立。
]

#proof[第一种情形中，$V(gamma(t))$ 严格递减；若 $x^*$ 是极限点，则在 $x^*$ 的小邻域上轨道导数严格为负，轨道反复进入该邻域将与单调性矛盾。第二种情形需处理 $cal(L)_F V$ 的零点集：它与向量场横截，沿零点集方向导数严格保号，由此得到的两片图卡整数覆盖给出穿越指数，该指数在零点集之外局部常值而沿轨道单调不减，从而排除极限点。]

若轨道自某时刻起留在紧集 $K$ 中而轨道导数在 $U$ 上严格为负，则其 $omega$-极限点落在 $K without U$ 中；正象限上的最小值衰减及其符号相反的变体由对称性得到。单连通性不可去：在穿孔平面上取线性旋转场与 $V(x_1, x_2) = x_1$，则两种轨道导数不同时为零，却存在周期轨道。

平面情形中，二阶实矩阵 $A$ 称为 Hurwitz 矩阵，若 $op("tr") A < 0$ 且 $op("det") A > 0$；若其对角元与行列式均为正，则称为 $P$-矩阵。这两类矩阵由其特征值的符号刻画。Gale–Nikaido 定理断言：若可微映射 $G : bb(R)^2 -> bb(R)^2$ 在每点的 Jacobi 矩阵都是 $P$-矩阵，则 $G$ 是整体单射；同一理论还给出平面 Bendixson–Dulac 型的无周期轨道判据，并借助角速度与绕数指标排除无界轨道所对应的半 Reeb 分量。

#theorem[有界时间重标度流][
设 $F$ 为平面 $C^1$ 向量场，令 $tilde(F)(p) = F(p) / (1 + norm(F(p))^2)$。则 $tilde(F)$ 仍为 $C^1$，其范数处处不超过 $1/2$，从而在 $bb(R) times bb(R)^2$ 上生成整体双向 $C^1$ 流；$F$ 的平衡点对两种流具有相同的吸引区域，故局部渐近稳定平衡点的吸引区域是开集。
]

#proof[除以恒正的光滑函数保持光滑性，范数界来自 $norm(v) / (1 + norm(v)^2) <= 1/2$，有界向量场的解可延拓到整个时间轴；重标度只改变轨道的时间参数而不改变轨道曲线。]

若 $F$ 的所有平衡点处的 Jacobi 矩阵都是 Hurwitz 矩阵，则其吸引区域的边界不含平衡点；结合横截线段上的相继穿越单调性以及轨道段所成 Jordan 曲线的分离性质，边界上的轨道向两个时间方向都逃逸到无穷。

现在转向测度微分方程。设 $a < b$，$mu$ 为 $[a, b]$ 上的 Radon 符号测度。对集合 $S$ 与函数 $f$ 定义集合上的 Lebesgue–Stieltjes 积分 $integral_S f dif mu$，它对测度与被积函数均线性，并满足全变差界。$L^1([a, b])$ 中的函数 $q$ 给出密度测度，其全变差范数等于 $norm(q)_(L^1)$；符号测度的累积函数右连续且有界变差。符号测度自然地嵌入 $C([a, b])$ 的弱\* 对偶：弱\* 收敛序列的全变差范数一致有界，全变差范数关于弱\* 收敛下半连续，非正测度构成的锥是弱\* 闭的。

#theorem[线性测度微分方程的适定性][
考虑 $dif y^bullet + y dif mu = h dif t$，$t in [a, b]$，初值 $y(a) = y_0$、$y^bullet(a) = z_0$。对任意 Radon 符号测度 $mu$ 与 $h in L^1([a, b])$，存在唯一的连续解 $y$。其广义导数在 $[a, b]$ 上有界变差，在 $(a, b)$ 上是 $y$ 的右导数，并且解由任一时刻的初值唯一确定，对 $mu$ 的弱\* 收敛连续依赖。
]

#proof[解的存在唯一性由它与以 $(t, s) mapsto (t - s)_+$ 为核的 Green–Volterra 积分方程的等价性以及压缩型估计得到；全变差与右导数性质由累积函数的性质直接推出。]

例如在 $[0, 1]$ 上，$mu = 2 delta_(1/2)$ 时解为 $y(t) = min(t, 1/2)$，而 $mu = pi^2 dif t$ 时解为 $y(t) = sin(pi t)$。

最后考虑齐次 Dirichlet 边值问题 $y(a) = y(b) = 0$。在 $H_0^1(a, b)$ 上，Agmon 不等式 $norm(u)_infinity^2 <= norm(u)_(L^2) norm(u')_(L^2)$ 保证连续代表元的紧嵌入；变分形式
$ a_mu (u, v) = integral_a^b u' v' dif t - integral_([a, b]) u v dif mu $
对称连续，且加上充分大的 $L^2$ 内积项后强制。

#theorem[变分刻画与谱][
方程 $dif y^bullet + y dif mu = h dif t$ 的 Dirichlet 解与弱变分解 $u in H_0^1(a, b)$ 相互对应。相应特征值问题 $dif y^bullet + lambda y dif t + y dif mu = 0$ 的第 $m$ 个特征值由 $a_mu$ 的 Courant–Fischer 极小极大刻画。
]

#proof[分部积分的 Fubini 恒等式把测度积分与 $H_0^1$ 中的弱形式互相转换；强制性与紧嵌入给出移位算子的特征基，再由极小极大原理得到特征值序列。]

若对每个非负连续函数 $f$ 都有 $integral f dif mu_1 <= integral f dif mu_2$，则 $a_(mu_2)(u,u) <= a_(mu_1)(u,u)$，从而每个特征值关于测度单调非增；特别地，$mu <= 0$ 时特征值不小于自由 Dirichlet Laplace 算子的特征值。特征值关于 $mu$ 的弱\* 收敛连续，且前两个特征函数具有 Sturm 结点结构：第一特征值严格小于第二特征值，基态在 $(a, b)$ 上严格保号。

== 非自治二分性、非局部边值问题与 Painlevé I 方程

设 $E$ 为实 Banach 空间。对两个非自治方程 $x'(t) = f(t, x(t))$ 与 $y'(t) = g(t, y(t))$，称映射族 $(H(t), G(t))$ 给出二者之间的全局非自治拓扑共轭，如果对每个 $t$ 映射 $H(t)$ 与 $G(t)$ 互为连续的逆，且它们与恒等映射之差关于 $t$ 一致有界；局部版本把这一要求限制在给定集合上。每个时间截面因此给出 $E$ 的一个同胚。自治情形的共轭关系对恒等映射、交换与复合封闭，全局共轭可限制为任意子集上的局部共轭；若线性部分具有均匀指数二分性且非线性项在原点取零值，则任何这样的全局共轭都固定原点。Hartman–Grobman 正则性尖锐性猜想（全局与局部）断言，存在 $C^1$ 的有界 Lipschitz 扰动，使所得共轭映射的正则性不能再提高；在欧氏空间上该猜想要求对每个维数 $n >= 2$ 成立，其成立即在每个这样的维数中给出谱双曲自治系统的相应反例。

对线性部分 $x'(t) = A(t) x(t)$，指数二分性要求演化算子沿投影 $P(t)$ 的像在时间正向指数衰减、在 $P(t)$ 的核上反向指数衰减；均匀情形中常数与指数率不依赖于时间，非均匀情形则允许依赖于初值时刻的指数修正。二分性给出整条实轴上的 Green 核算子。

#definition[非自治 Green 算子][设 $A(t)$ 为连续算子族，$P(t)$ 为投影算子族，$U(t,s)$ 为相应的演化算子。定义 Green 核
$ k(t,s) = cases(U(t,s) P(s) & "若" s <= t, - U(t,s)(1 - P(s)) & "若" s > t) $
并令 $(cal(G) phi)(t) = integral_(-infinity)^infinity k(t,s) phi(s) dif s$。]

当核可积时，$cal(G)$ 在半直线上给出常数变易公式；Tonelli 型的指数核移位不等式给出其指数权估计。

#theorem[半线性流的全局适定性][设 $A$ 与 $f$ 在 $bb(R) times E$ 上联合连续，且存在局部可积函数 $r$ 使 $norm(f(t,x) - f(t,y)) <= r(t) norm(x-y)$。则初值问题 $x'(t) = A(t)x(t) + f(t,x(t))$ 对任意初值在整个实轴上有唯一经典解 $X(t, t_0, x_0)$，它满足初值条件 $X(t_0, t_0, x_0) = x_0$、上链恒等式 $X(t,s,X(s,t_0,x_0)) = X(t,t_0,x_0)$ 以及稳定性估计
$ norm(X(t,t_0,x_0) - X(t,t_0,y_0)) <= norm(x_0 - y_0) exp(abs(integral_(t_0)^t (norm(A(s)) + r(s)) dif s)) $。]

#proof[局部解的存在唯一性由压缩映射给出，局部 Lipschitz 率在紧区间上可积；用 Grönwall 比较估计控制解的范数，即可把解延拓到整条实轴，所得估计同时给出唯一性。]

在截断方面，到半径 $epsilon$ 的闭球的径向收缩在一般赋范空间中是 $2$-Lipschitz 的，在实内积空间中是 $1$-Lipschitz 的；因此 $F(t, rho_epsilon(x))$ 在全空间上联合连续、全局 $2 r(t)$-Lipschitz，并且在 $F(t,0) = 0$ 时有界于 $r(t) epsilon$。

转向区间 $[a,b]$ 上的 $n$ 阶首一线性微分算子
$ T_n[M] u(t) = u^((n))(t) + sum_(k=0)^(n-1) c_k(t) u^((k))(t) + M u(t) $。

#definition[非局部两点边值问题][设 $B_i(u) = sum_(j=0)^(n-1) (alpha_(i j) u^((j))(a) + beta_(i j) u^((j))(b))$ 为两点边值泛函，$C$ 为 $C([a,b])$ 上的连续线性泛函，$delta_i in bb(R)$。非局部边值问题是指求 $u in C^n([a,b])$，使
$ T_n[M] u = sigma, quad B_i(u) = delta_i C(u) quad (1 <= i <= n) $；
$C = 0$ 时即回到通常的两点边值问题。]

#theorem[齐次 Green 函数的存在唯一性][设 $a < b$，$n >= 1$。齐次 Green 函数 $G(t,s)$ 在 $[a,b] times [a,b]$ 上至多一个；当 $n >= 2$ 且系数连续时，$G$ 在整个正方形上联合连续。$G$ 存在当且仅当齐次边值问题只有零解，也当且仅当 $n$ 个单位边值问题 $T_n[M] omega_i = 0$、$B_j(omega_i) = delta_(i j)$ 同时唯一可解。]

#proof[把 $n$ 阶方程写成 $n$ 维一阶伴随方程组，并用 Dyson 传播子表示其解；在 $t = s$ 处对 $n-1$ 阶导数规定跳跃条件，即得 Green 函数与单位边值解之间的显式对应。]

#theorem[秩一非局部扰动][设 $n >= 2$，$G$ 为 $(T_n[M], B)$ 的齐次 Green 函数，$omega_i$ 为第 $i$ 个单位边值问题的解，$C$ 为连续线性泛函。若 $1 - sum_j delta_j C(omega_j) != 0$，则扰动后的非局部 Green 函数存在，并由 $G$、$omega_i$ 与 $C$ 显式给出，其形状与 Sherman–Morrison 公式一致。]

作为对照，$M = 0$ 时 $[0,1]$ 上的周期问题 $u'' = 0$、$u(0) - u(1) = 0$、$u'(0) - u'(1) = 0$ 是共振的，不存在齐次 Green 函数。

最后考虑第一 Painlevé 方程 $y''(z) = 6 y(z)^2 - z$。在 Boutroux 坐标下，形式渐近级数的各项由分支系数给出；在带割线的复平面以及共轭对称的移位楔形域 $D_R = lr(\{ t in bb(C) | op("Re") t + abs(op("Im") t)/3 >= R \})$ 上可以逐项截断并得到余项估计。借助移位射线上的 Green 算子与压缩映射，可以构造出唯一的全纯 Boutroux tritronquée 解 $y_0$，其定义域包含扇形 $lr(\{ z in bb(C) | abs(op("arg") z) <= 7 pi / 15, abs(z) >= R_0 \})$。五重旋转对称给出旋转分支 $y_1(z) = omega^2 y_0(omega z)$ 与 $y_(-1)(z) = overline(omega)^2 y_0(overline(omega) z)$，其中 $omega = exp(2 pi i / 5)$；沿正实轴，$y_1$ 与 $y_(-1)$ 之间的 Stokes 跳跃指数小，其振幅 $c$ 为纯虚数。

该方程可写成等单值的 Lax 对：谱矩阵 $A(lambda; x, y, y')$ 与形变矩阵 $B(lambda; y)$ 满足零曲率恒等式，并可经精确规范变换化为标准形。沿五条典型 Stokes 射线 $op("arg") lambda = 2 pi k / 5$ 构造次主导解 $psi_k$ 后，相邻解的 Wronskian 满足 $W(psi_k, psi_(k+1)) = i$，Stokes 乘子则为 $s_k = -i W(psi_(k-1), psi_(k+1))$。

#theorem[Painlevé I 的等单值性][设 $y$ 为开集 $U subset bb(C)$ 上方程 $y'' = 6 y^2 - x$ 的全纯解。则典型 Stokes 解满足 Jimbo–Miwa–Ueno 形变方程 $partial_x Psi_k(0; x) = B(0; y(x)) Psi_k(0; x)$，从而每个 Stokes 乘子 $s_k(x, y(x), y'(x))$ 在 $U$ 上导数为零；若 $U$ 连通，则这些乘子与 $x$ 无关。]

#proof[沿复线段把 $x$-导数从 Lax 方程输运到射线上的 Volterra 算子，对核中的指数项作二阶 Taylor 余项估计，再用压缩映射控制参数 $x$ 的扰动；令 $x$ 趋于 $x_0$ 即得形变方程，对 Wronskian 求导即得乘子不变。]

在正实轴 $x = 6 s^2 -> +infinity$ 上，$lambda = s$ 是 Lax 相位的简单鞍点。在鞍点附近，四次根分支与相位满足精确恒等式，如 $u_2(s) = -u_0(s)$ 与 $Phi_2(s) = Phi_0(s)$；据此得到 $psi_0$ 与 $psi_2$ 的鞍点射线 Volterra 表示及最速下降型扰动估计。把它与钥匙孔形 Cauchy 色散关系以及正实轴上的精确 Wronskian 跳跃结合，即得鞍点 Stokes 连接公式，并精确确定 tritronquée 解的跳跃振幅 $c$。

== 圆管定常流动、预定时间稳定与平面 Hopf 分支

圆管截面积 $A(D) = pi D^2 / 4$ 随管径递增；轴向质量流量 $Q_m = rho v A(D)$ 给出 $v$ 与 $Q_m$ 之间的线性同构，雷诺数 $"Re" = 4 abs(Q_m) / (pi mu D)$ 在反流下不变。

Nikuradse 完全粗糙律 $lambda_"N"(r) = (-2 log_10 (r / 3.71))^(-2)$ 在 $0 < r < 3.71$ 上为正且严格递增。Hofer 律取内层宗量 $alpha(r, "Re") = r / 3.71 + 4.518 log_10 ("Re" / 7) / "Re"$ 并令 $lambda_"H" = (-2 log_10 alpha)^(-2)$；当 $0 < r$、$7 < "Re"$ 且 $alpha < 1$ 时它为正并随 $r$ 递增，在有限雷诺数处严格大于前者，当 $"Re" -> infinity$ 时收敛于它。Darcy–Weisbach 摩阻梯度 $cal(G) = -(lambda / (2 D)) rho v abs(v)$ 关于 $v$ 为奇函数，正向流动时为负；改用质量流量坐标则为 $-8 lambda Q_m abs(Q_m) / (pi^2 D^5 rho)$，对管径严格递减。

#definition[定常一维管流动量方程][设管长 $L > 0$、管径 $D != 0$。称压力 $P$、高程 $h$ 与密度 $rho$、流速 $v$ 在 $[0, L]$ 上满足该方程，若 $P$、$rho v^2$、$h$ 处处可微，且
$ P'(x) = (rho v^2)'(x) + rho(x) g h'(x) + cal(G)(lambda, D, rho(x), v(x)) . $]

#theorem[沿程积分与出口压力判据][在常密度 $rho_0 > 0$ 与常质量流量 $Q_m$ 下，沿 $[0, L]$ 积分得
$ P(L) - P(0) = rho_0 g (h(0) - h(L)) - cal(D)(lambda, D, rho_0, Q_m) L . $
对 $Q_m >= 0$，出口压力高于入口压力当且仅当静压增益超过总摩阻降。]

于是正摩阻的平管必有 $P(L) < P(0)$；地形下降时，把出口压力取为平管解的出口压力可得更低的入口压力。

整定时间 $T(x, t_0)$ 是使轨道在 $[t_0 + tau, infinity)$ 上恒为零的最小的 $tau >= 0$；对连续轨道，$T(x, t_0) <= T$ 当且仅当轨道在 $[t_0 + T, infinity)$ 上恒为零。在原点处 Lyapunov 稳定的基础上，所有轨道整定时间有限即为全局有限时间稳定；若存在与初值无关的 $T_max$ 使轨道此后恒为零，则称具有整定时间上界 $T_max$ 的固定时间稳定。

时间尺度规范化函数 $Phi$ 在 $(0, infinity)$ 上连续、严格为正、可积，且 $integral_0^infinity Phi(z) dif z = 1$；它诱导奇反馈 $Psi(z) = op("sgn")(z) / Phi(abs(z))$ 与累积积分 $I(r) = integral_0^r Phi(z) dif z$。

#theorem[预定时间 Lyapunov 比较定理][设 $T_c > 0$。若连续函数 $v >= 0$ 在 $[t_0, infinity)$ 上除一个局部有限集之外、凡 $v(t) > 0$ 处满足 $v'(t) <= -(1 / T_c) Psi(v(t))$，则 $v$ 的整定时间不超过 $T_c I(v(t_0))$。有限维实赋范空间上，连续、正定、径向无界的 Lyapunov 函数满足该不等式时，系统具有整定时间上界 $T_c$ 的固定时间稳定。]

#proof[标量方程 $x' = -(1 / T_c) Psi(x)$ 的解由 $I$ 的反函数显式写出，恰在 $t_0 + T_c I(abs(x_0))$ 到达零并保持为零，故全体初值上整定时间的上确界为 $T_c$。取 $Phi(z) = e^(-z)$ 时整定时间为 $T_c (1 - e^(-abs(x_0)))$。]

二阶实矩阵 $J$ 称为频率 $omega > 0$ 的 Hopf 线性化，若 $op("tr") J = 0$ 且 $op("det") J = omega^2$；此时存在线性同构把它化为标准旋转，沿规范基的方向导数给出 Taylor 系数。第一 Lyapunov 系数 $op("Re")(c_1)$ 在基向量换成 $c e_1$ 时乘以 $c^2$，在向量场反号时反号，并可写成 $op("Re")(i a_(2 0) a_(1 1)) / omega + op("Re")(a_(2 1))$；五阶 Bautin 第二系数 $op("Re")(c_2)$ 在二、三、四次项消失时退化为 $op("Re")(a_(3 2))$。线性中心的两个系数皆为零，超临界三次振子的第一系数为负，五次 Bautin 振子的第一系数为零、第二系数非零。

可逆对称性是满足 $R^2 = id$ 且 $f(R p) = - R f(p)$ 的连续线性算子 $R$。在 $R$ 的不动点处，$f$ 的导数与 $R$ 反对易，故线性化的迹为零，该点对 $f$ 与 $-f$ 都不可能渐近稳定。穿过不动点集的周期轨道满足 $gamma(-t) = R gamma(t)$，其单值矩阵行列式为 $1$、迹为 $2$；谐振子与关于 $y$ 轴的反射是实例。

对满足 $(op("tr") M)^2 < 4 op("det") M$ 的二阶实矩阵，特征根为共轭对 $alpha plus.minus i omega$，其中 $alpha = op("tr") M / 2$、$omega = sqrt(op("det") M - (op("tr") M)^2 / 4) > 0$。

#proposition[平面焦点的实规范形][存在显式的连续线性同构把 $M$ 共轭为标准螺旋映射 $(p_1, p_2) arrow.r (alpha p_1 - omega p_2, omega p_1 + alpha p_2)$。]

#theorem[平面焦点轨线的普遍振荡][设 $f(x_0) = 0$，$f$ 在 $x_0$ 处的导数矩阵 $M$ 处于焦点情形，轨道 $gamma$ 满足 $gamma'(t) = f(gamma(t))$，当 $t -> infinity$ 时趋于 $x_0$ 而不恒等于 $x_0$。则任一在 $x_0$ 处可微且导数双射的坐标变换，其两个坐标函数沿 $gamma$ 在任何半无限区间上都既不递增也不递减。]

#proof[向量场在原点以标准螺旋映射为导数，故在原点附近有 Wronskian 下界 $p_1 (g p)_2 - p_2 (g p)_1 >= (omega / 2)(p_1^2 + p_2^2)$，沿收敛轨道该下界渐近成立。于是第二坐标不能停留在上半或下半平面，穿越横轴的时刻符号交替。]

对角矩阵 $(-1, -2)$ 满足 $4 op("det") M < (op("tr") M)^2$，其非平衡轨道单调收敛，故焦点条件不可放宽。局部 Lipschitz 场的解一旦取到平衡点便恒为该点，故非平凡轨道不经过平衡点；Hölder 场 $-2 sqrt(max(u, 0))$ 说明这一正则性不可减弱。预紧正向解的 $omega$ 极限集非空、紧、连通且不变，平面不稳定源不在其中。

#theorem[平面 Poincaré–Andronov–Hopf 分支与 Floquet 稳定性交换][设 $F(mu, x)$ 是 $C^4$ 平面向量场族，在 $(\mu_0, p_0)$ 附近有非退化平衡点，其线性化为频率 $omega > 0$ 的 Hopf 线性化，穿越速度与第一 Lyapunov 系数非零。则存在局部 $C^3$ 的平衡点分支与周期轨道分支，且稳定性在分支上交换：超临界情形在一侧出现稳定周期轨道，其单值矩阵行列式介于 $0$ 与 $1$ 之间；亚临界情形在另一侧出现不稳定周期轨道，行列式大于 $1$。]

#proof[把平衡点移到原点并把线性部分化为标准旋转；平衡点分支上迹的导数的一半即穿越速度。旋转积分因子给出变分方程的常数变易公式，对一个周期平均得到 $(pi / omega) op("tr") A_1$，三阶周期积分的首坐标为 $(12 pi / omega) op("Re")(c_1)$。对 Hadamard 返回映射应用隐函数定理即得周期分支，Floquet 迹积分的三阶展开给出稳定性交换。]

若 $op("Re")(c_1) = 0$，线性中心族 $(mu x - y, x + mu y)$ 的非恒定周期轨道迫使 $mu = 0$，说明非退化条件不可去掉。

== 共振振子、黎曼收缩与一维谱边值问题

设 $f, g : bb(R) -> bb(R)$ 连续，$e$ 是以 $2 pi$ 为周期的连续函数，$n >= 1$ 为整数。考虑受迫共振 Liénard 方程
$ x'' + f(x) x' + g(x) + n^2 x = e(t) . $
记 $F(x) = integral_0^x f(z) dif z$，并定义第 $n$ 阶 Fourier 系数与振幅
$ a_n = integral_0^(2 pi) e(t) cos(n t) dif t , quad b_n = integral_0^(2 pi) e(t) sin(n t) dif t , quad A_n = sqrt(a_n^2 + b_n^2) . $

#definition[共振 Liénard 振子][
若 $x$ 在 $bb(R)$ 上二阶连续可微且逐点满足上述方程，则称 $x$ 为整体经典解；若它还以 $2 pi$ 为周期，则称为周期解。取 $delta in [0, 2 pi)$ 使 $a_n cos(n t) + b_n sin(n t) = A_n cos(n t - delta)$。沿解定义 Liénard 能量与相位对齐的 Lyapunov 泛函
$ E(x, v) = frac(n^2 x^2 + (v + F(x))^2, 2) , quad V(x, v) = (v + F(x)) cos delta - n x sin delta . $
]

#theorem[共振发散][
设 $F$ 与 $g$ 有界，且
$ 2 n (op("sup") F - op("inf") F) + 2 (op("sup") g - op("inf") g) <= A_n . $
则方程的每个整体经典解满足 $x(t)^2 + x'(t)^2 -> infinity$，当 $t -> plus.minus infinity$。
]

#proof[
在一个周期上对 $V$ 分部积分，周期解的边界项恒等相消；利用 $integral_0^(2 pi) abs(cos(n t - delta)) dif t = 4$ 以及在余弦正、负位集上的严格积分分裂估计，可得 $V$ 沿解严格增加。再由离散发散引理得到周期点处 $x(2 pi k)^2 + x'(2 pi k)^2 -> infinity$，最后借助能量与相空间的双侧 Grönwall 估计过渡到连续时间。
]

线性部分可在圆周上显式求逆：当 $a > 0$ 时，$u' + a u = h$ 的周期解为
$ u(t) = frac(1, 1 - e^(-2 pi a)) integral_0^(2 pi) e^(-a s) h(t - s) dif s , $
且 $norm(u)_infinity <= norm(h)_infinity / a$；对位移频率 $omega_n = sqrt(n^2 + 1/2)$，$u'' + omega_n^2 u = h$ 的周期解由核 $cos(omega_n (pi - s))$ 的卷积给出，此处 $omega_n^2$ 不是整数，故 $sin(omega_n pi) != 0$。

#proposition[共振补的一致先验界][
设 $P_n$ 是到 $n$ 阶谐波平面 $lr([cos(n t), sin(n t)])$ 的 $L^2$ 正交投影，$Q_n x = x - P_n x$。若 $0 <= mu <= 1/2$，$x$ 是 $x'' + (n^2 + mu) x = h$ 的 $2 pi$-周期二阶连续可微解，且 $abs(h) <= M$，则 $abs(Q_n x (t)) <= (1 + 2 pi) M$。阻尼形式 $x'' + c x' + n^2 x = p' + q$ 有相应的界，只依赖于 $norm(p)_infinity$ 与 $norm(q)_infinity$。
]

#proof[
投影保持周期性并消去第 $plus.minus n$ 阶系数，其余频率的系数不变；结合 Parseval 恒等式与一维周期 Sobolev 嵌入
$ abs(u(t)) <= sqrt(frac(1, 2 pi) integral_0^(2 pi) u^2 dif t) + 2 pi sqrt(frac(1, 2 pi) integral_0^(2 pi) (u')^2 dif t) $
即得所述界。
]

一致有界且导数一致有界的周期函数族在圆周上相对紧，这给出有界解列的紧性判据。

#definition[黎曼收缩度量][
设 $M(x)$ 是对称矩阵场，存在 $a > 0$ 使 $a norm(v)^2 <= chevron.l v, M(x) v chevron.r$ 对一切 $x, v$ 成立。若向量场 $f$ 一阶连续可微，且其黎曼收缩算子
$ C(x) = J_f(x)^T M(x) + M(x) J_f(x) + (D_(f(x)) M)(x) $
满足 $C(x) <= -beta M(x)$，其中 $beta > 0$，则称 $f$ 以速率 $beta$ 关于 $M$ 收缩。
]

欧氏对数范数 $mu_2(A) = op("sup")_(norm(x) = 1) chevron.l x, A x chevron.r$ 等于对称部分的最大特征值，并对 Loewner 序单调。收缩性在连续线性等价下不变；若含参向量场关于同一度量一致收缩，则原点全局指数稳定，且受迫系统对每个容许周期输入存在唯一周期解，轨道指数收敛于它。恒等度量下 $f(x) = -x$ 以速率 $2$ 收缩，而 $f(x) = x$ 不可能关于任何度量场收缩。

再设 $a < b$，$p$ 在 $[a, b]$ 上一阶连续可微，$r, w$ 连续，且 $p > 0$、$w > 0$。考虑正则双边 Robin 问题
$ (p u')' + (r - lambda w) u = 0 , quad p(a) u'(a) + kappa_a u(a) = 0 , quad p(b) u'(b) - kappa_b u(b) = 0 , $
其 Rayleigh 分子为
$ cal(N)(v) = kappa_a v(a)^2 + kappa_b v(b)^2 + integral_a^b lr(( r v^2 - p (v')^2 )) dif x . $

#theorem[主特征对][
在上述正则条件下，存在唯一的实数 $lambda_0$ 与在 $[a, b]$ 上严格正的二阶连续可微函数 $phi_0$，满足边值问题及归一化 $integral_a^b w phi_0^2 dif x = 1$。它满足 $lambda_0 = cal(N)(phi_0)$，且对任意一阶连续可微的 $v$ 有
$ cal(N)(v) <= lambda_0 integral_a^b w v^2 dif x . $
此外，每个非平凡特征对 $(lambda, u)$ 满足 $lambda <= lambda_0$；若 $u$ 在 $(a, b)$ 上为正，则 $lambda = lambda_0$，归一化后 $u = phi_0$。
]

#proof[
存在性由 Prüfer 相位打靶给出：线性传播子生成相位函数，其单调性给出唯一的打靶值，并由此得到严格正的主特征函数。Rayleigh 恒等式来自对 $u$ 乘以方程后分部积分并代入边界条件；Picone 缺陷恒等式把 $lambda_0 integral w v^2 - cal(N)(v)$ 写成 $p$ 乘以某个平方的非负积分，从而给出变分极大性与谱极大性；正特征函数的唯一性则由 Lagrange–Wronskian 正交关系推出。
]

主特征值对系数 $p, r, w$、边界参数 $kappa_a, kappa_b$ 与端点 $a, b$ 的同时变化联合连续，主特征函数及其导数在移动区间上一致收敛；进一步，$lambda_0$ 关于端点与参数联合一阶连续可微，端点与参数导数由 Kong–Zettl 与 Hellmann–Feynman 公式给出。常系数 Neumann 问题给出 $lambda_0 = c$ 与常值特征函数；区间 $[-1, 1]$ 上取 $kappa_a = kappa_b = tanh 1$ 时，$lambda_0 = 1$ 而 $phi_0 = cosh$。当 $a -> b$ 且 $kappa_a + kappa_b > 0$ 时 $lambda_0$ 可发散，故条件 $a < b$ 不可省去。

最后设势 $Q : bb(R) -> bb(C)$ 满足 $(1 + abs(x)) Q(x)$ 在 $bb(R)$ 上可积。称 $y$ 为 $-y'' + Q y = rho^2 y$ 的 Carathéodory 解，若 $y$ 可微、$y'$ 连续且
$ y'(b) - y'(a) = integral_a^b (Q(t) - rho^2) y(t) dif t . $
这类解对线性组合、取负、共轭与空间反射封闭；其 Wronskian 恒为常数，并由此得到初值问题的唯一性。

#theorem[Jost 解][
设 $rho in bb(C)$ 且 $op("Im") rho >= 0$。存在右 Levin 变换核 $A^+(x, t)$，$x <= t$，使得
$ f^+(x, rho) = e^(i rho x) + integral_x^infinity A^+(x, t) e^(i rho t) dif t $
是方程的 Carathéodory 解，且当 $x -> infinity$ 时 $f^+(x, rho) e^(-i rho x) -> 1$、$(f^+)'(x, rho) e^(-i rho x) -> i rho$。左 Jost 解由对势 $Q(-x)$ 作反射得到。凡满足同一渐近条件的解必等于 $f^+$。
]

#proof[
变换核由特征 Goursat–Volterra 级数构造，满足相应的积分方程，且对角值为 $A^+(x, x) = frac(1, 2) integral_x^infinity Q(s) dif s$；边界射线上的绝对连续性使得可以微分积分表示并验证方程。唯一性由 Wronskian 的恒定性与 $x -> infinity$ 时的极限条件得到。零势时 $f^+ = e^(i rho x)$；而 $e^(i rho x) + e^(-i rho x)$ 虽是自由解却不满足右 Jost 条件，说明该渐近条件是本质的。
]

== 奇异一阶方程、时滞方程与 Sturm–Liouville 渐近

设 $sigma_1 < sigma_2$，$h, q$ 在 $[sigma_1, sigma_2]$ 上连续。对实参数 $c$ 考虑奇异一阶方程
$ z'(phi) = h(phi) - c - frac(q(phi), z(phi)), quad z(phi) < 0, quad phi in (sigma_1, sigma_2). $

#definition[负解][函数 $z$ 称为该方程在 $(sigma_1, sigma_2)$ 上的负解，若 $z$ 在 $[sigma_1, sigma_2]$ 上连续，在 $(sigma_1, sigma_2)$ 内严格为负，并在其内处处可微且满足方程。]

负解在闭区间上非正，并满足能量恒等式 $(z^2 / 2)' = (h - c) z - q$；积分后对任意 $a <= b$ 有
$ frac(z(b)^2 - z(a)^2, 2) = integral_a^b lr(((h(t) - c) z(t) - q(t))) dif t, $
直到两个端点均成立。当 $q >= 0$ 时后向障碍比较成立：若 $y$ 与 $z$ 分别为上、下障碍且右端点满足 $y(b) <= z(b)$，则 $y <= z$ 于 $[a, b]$；其严格形式给出左端点分离。由此得到右端点值相同的负解唯一，以及解关于 $(c, z(sigma_2))$ 的单调性。

#theorem[右零打靶解与临界速度][设 $h, q$ 在 $[sigma_1, sigma_2]$ 上连续且 $q > 0$ 于 $(sigma_1, sigma_2)$。对每个 $c in bb(R)$，存在唯一的负解 $zeta_c$ 满足 $zeta_c(sigma_2) = 0$，它关于 $c$ 单调不减并连续。令 $c^* = sup lr(\{ c in bb(R) | zeta_c(sigma_1) < 0 \})$，则 $zeta_c(sigma_1) < 0$ 当且仅当 $c < c^*$，而两端同时为零的负解存在当且仅当 $c^* <= c$。]

#proof[从右端点 $-epsilon < 0$ 出发作向后延拓，比较原理给出解族的一致有界性与单调性，令 $epsilon -> 0$ 取一致极限即得 $zeta_c$；唯一性与关于参数的单调性由障碍比较得到，临界速度的刻画则由 $c mapsto zeta_c(sigma_1)$ 的单调连续性得到。]

从 $z(sigma_2) = s < 0$ 出发的解 $z_(c, s)$ 严格位于 $zeta_c$ 之下，并在 $s -> 0^-$ 时一致收敛到 $zeta_c$；当 $c -> +infinity$ 时 $zeta_c$ 在闭区间上一致趋于零。临界速度关于 $q, h$ 单调，关于空间平移不变，且在 $h$ 与 $c$ 同时加上常数时作相同的平移。当 $c > c^*$ 时，左端为零的负解的右端点取值恰构成区间 $[beta(c), 0)$。临界速度的界可由平均斜率与 Dini 导数的下界、逐点斜率与积分型斜率的上界得到；例如取 $q(phi) = phi^3 (1 - phi)$、$h(phi) = 3 phi^2 - 3 phi$，有 $c^* = 0$ 且 $-6 <= beta(5) <= -1$。条件 $q > 0$ 不可省略：$q$ 恒为零时相应的端值问题无解。

设 $(a, b)$ 为有界开区间，$H^1(a, b)$ 为其上的 Sobolev 空间，向量情形按坐标取 $ell^2$ 直和。每个类有唯一的连续代表，且连续嵌入到上确界范数下的连续函数空间。

#definition[有界弱导数切片][对 $alpha in bb(R)$，$V_alpha(a, b)$ 定义为 $H^1(a, b)$ 中弱导数几乎处处满足 $abs(u') <= alpha$ 的元素全体；向量情形按坐标定义。]

切片 $V_alpha$ 是闭凸集，其元素恰为连续代表是 $alpha$-Lipschitz 的类。相邻区间上在公共端点取值一致的类可以粘合，粘合满足勾股型范数恒等式；历史窗口的平移 $u mapsto u_t$ 强连续，当 $u$ 具有 $H^2$ 正则性时关于 $t$ 为 Lipschitz。

#theorem[时滞方程的局部适定性][设 $-h < 0 < T$，向量场 $G$ 在 $[0, T] times H^1(-h, 0; bb(R)^iota)$ 上联合连续，并在每个切片 $V_alpha$ 上一致 Lipschitz，初值 $Phi in V_(alpha_0)$。则存在 $T_1 in (0, T]$ 与 $alpha > 0$，使方程 $x'(t) = G(t, x_t)$、$x_0 = Phi$ 在 $[-h, T_1]$ 上有唯一的弱 $H^1$ 解，且该解属于 $V_alpha(-h, T_1)$。若向量场在开 $C^0$ 区域上局部满足同样条件，则局部解存在唯一，并可在先验导数界与闭不变集界之下延拓为全局经典解。]

#proof[用 $C^0$ 径向收缩把 $C^0$ 邻域上的向量场延拓为整体几乎一致 Lipschitz 的场，再在有界导数切片上作 Grönwall 估计与压缩映射论证；相邻时段的解按公共端点粘合即得延拓。]

弱解的连续代表实际上属于 $C^1$。条件不可减弱：$x' = 2 sqrt(abs(x))$、$x_0 = 0$ 时零解与二次延拓同时成立，唯一性失效；而状态依赖时滞泛函 $phi mapsto phi(-op("min")(1, abs(phi(0))))$ 满足上述几乎一致 Lipschitz 条件，却不存在与之相合的全局 Lipschitz 延拓。

一维复 Schrödinger 算子为 $cal(H)_V u = -u'' + V u$。设 $beta$ 为超势，$cal(D)_beta^+ u = u' + beta u$，$V_beta^(-)= beta^2 - beta'$，$V_beta^(+) = beta^2 + beta'$。

#theorem[Darboux 交织与 Chandrasekhar 变换][若 $beta$ 可微而 $u$ 是 $V_beta^-$ 的 $mu$-本征解，则 $cal(D)_beta^+ u$ 是 $V_beta^+$ 的同 $mu$-本征解；两个本征解的 Wronskian 在该算子下按由 $beta$ 决定的显式因子缩放。取 Chandrasekhar 的有理超势 $beta_"C" (M, n; r) = frac(3 M (r - 2 M), r^2 (n r + 3 M)) + frac(n (n + 1), 3 M)$，则 $beta_"C"^2 - frac(r - 2 M, r) beta_"C"' = V_"RW" + kappa_"C"^2$，且在龟坐标下相应的 Darboux 变换把 Regge–Wheeler 方程变为 Zerilli 方程。]

#proof[逐点展开 $cal(D)_beta^- cal(D)_beta^+$ 即得分解，代入本征方程便给出交织；对超势求导并整理有理分式可得势的恒等式。]

自旋 $2$ 的 Starobinsky–Teukolsky 常数模平方可写成平方和；在 Schwarzschild 极限 $a = 0$、$Q = 2 n$ 下它等于 $abs(4 n (n + 1) + 12 upright("i") M omega)^2$，并在因子 $(12 M)^2$ 之下与 Chandrasekhar 的复合常数吻合。设 $Delta_(M, a) (r) = r^2 - 2 M r + a^2$，则龟坐标在 $r > r_+$ 上以 $(r^2 + a^2) / Delta_(M, a)$ 为导数，并把该区域严格递增地双射到 $bb(R)$。令 $Y = Delta_(M, a)^((s+1)/2) R$，Teukolsky 径向方程化为正规形 $Y'' = Q Y$，再与龟坐标复合即得 Schrödinger 型方程。由 Wronskian 守恒与实势下的波通量守恒可得 Zel'dovich–Starobinsky 能量平衡，从而在 $omega > 0$ 且透射振幅非零时，放大 $norm(A_"in")^2 < norm(A_"out")^2$ 恰在 $omega < m Omega_H$ 时发生。

设 $q$ 在 $[0, 1]$ 上连续，考察 $-y'' + q y = lambda y$。把 $q$ 延拓为全直线上的连续函数，取相应一阶系统的基本矩阵 $Y(x, lambda)$，$Y(0, lambda) = 1$。

#theorem[基本解的表示与高频渐近][令 $C = Y_(0 0)$，$S = Y_(0 1)$，则 $op("det") Y = 1$，$C S' - C' S = 1$，且 $lambda mapsto C(x, lambda)$ 为整函数；对 $k != 0$ 有
$ C(x, k^2) = cos(k x) + integral_0^x frac(sin(k (x - t)), k) q(t) C(t, k^2) dif t. $
若 $q in C^1([0, 1])$，则在 $norm(k) >= 1$ 时有 $C(x, k^2) = cos(k x) + O(op("exp")(abs(op("Im") k) x) / norm(k))$，并可展开到 $norm(k)^(-2)$ 阶，余项含 $q'$ 的积分项。]

#proof[由无迹生成矩阵得行列式恒等式，把 Duhamel 公式写成 Volterra 方程后再迭代代入并分部积分，各阶余项的界由 Grönwall 型估计给出。]

复正弦在带域与方形边界上有显式下界，例如 $norm(sin z)^2 = sin^2(op("Re") z) + sinh^2(op("Im") z)$；结合矩形上的 Rouché 定理可数出正弦与 $k cos k$ 在中心方形内的零点。复合 $w mapsto Delta(w^2)$ 使零点重数加倍，Schwarz 反射保证实零点单重，按模长排序的零点序列则给出谱的枚举。特征根反演给出 $k_n = n pi + kappa_n / (n pi) + O(n^(-2))$ 及其倒数展开，并由此推出 $(0, 1)$ 上节点零点的个数与位置的渐近；例如 $cos(n pi y)$ 的零点恰为 $(j + 1 / 2) / n$。

== 线性两点边值问题、Green 算子与行波楔形

设 $[a,b]$ 为紧区间，$a<b$，$n$ 为正整数。考虑首一 $n$ 阶线性微分算子 $L u(t) = u^{(n)}(t) + sum_(j=0)^(n-1) p_j(t) u^{(j)}(t)$，其系数连续。两点边界条件由 $n$ 个线性泛函 $B_i(u) = sum_(j=0)^(n-1) (alpha_(i j) u^{(j)}(a) + beta_(i j) u^{(j)}(b))$ 给出，其系数排成 $n times 2n$ 的增广矩阵 $mat(delim: "[", alpha, beta)$。给定实数 $M$、连续强迫项 $sigma$ 与向量 $h in bb(R)^n$，边值问题写作 $(L+M)u = sigma$、$B u = h$，其解取自 $C^n([a,b])$。

把 $L+M$ 化为一阶伴随方程组，其系数算子连续，初值问题由 Dyson 级数给出全局 $C^n$ 解，双侧 Grönwall 不等式则给出紧区间上的唯一性。以 $u_k$ 表示由 $u_k^{(j)}(a) = delta_(j k)$ 确定的 Cauchy 基解，它们线性无关并张成齐次解空间。

#theorem[Fredholm 判别准则][齐次边值问题 $(L+M)u = 0$、$B u = 0$ 在 $[a,b]$ 上只有零解，当且仅当特征边界矩阵 $(B_i(u_k))_(i,k)$ 的行列式非零；该条件与齐次解基的选取无关。此时对任意 $sigma in C([a,b])$ 与 $h in bb(R)^n$，非齐次问题 $(L+M)u = sigma$、$B u = h$ 有唯一解。]

#proof[在 Cauchy 基下，$B u = 0$ 化为关于展开系数的线性方程组，可逆性即行列式非零；换基只改变右乘的可逆矩阵。非齐次问题则由齐次解的线性组合加上常数变易给出的特解得到。]

增广矩阵满行秩是唯一可解的必要条件，却并不充分：边值条件 $u(0)+u(1)=0$、$u'(0)-u'(1)=0$ 的系数矩阵秩为 $2$，但对任意 $M$，问题 $u''+M u=0$ 都有关于 $t=1/2$ 反射对称的非零解。

在唯一可解情形，可以把 Cauchy 基换成规范边界基 $omega_i$，它由特征矩阵的逆确定并满足 $B_i(omega_k) = delta_(i k)$。再取 Cauchy 核 $C_M(t,s)$，即以 $s$ 为初值点的齐次初值解：它对 $t$ 满足齐次方程，对角线上低于 $n-1$ 阶的导数为零，而 $partial_t^(n-1) C_M(t,s) |_(t=s) = 1$。由 $C_M$ 与规范边界基可构造两点 Green 函数 $g_M(t,s)$。

#theorem[Green 表示公式][设齐次问题只有零解。则满足相应跳跃与边界条件的 Green 函数在 $[a,b] times [a,b]$ 上唯一，并且对任意 $sigma in C([a,b])$、$h in bb(R)^n$，边值问题的唯一解为 $ u(t) = sum_(i=0)^(n-1) h_i omega_i(t) + integral_a^b g_M(t,s) sigma(s) dif s $。此外，积分算子把连续函数映为 $C^n([a,b])$ 函数。]

三阶情形可以显式化。设边界泛函为 $B[u] = alpha_0 u(0) + beta_0 u'(0) + gamma_0 u''(0) + alpha_1 u(a) + beta_1 u'(a) + gamma_1 u''(a)$。把它作用在二次基 $1$、$t$、$t^2/2$ 上得到 $3 times 3$ 的配置矩阵；若其行列式非零，则称边界条件在 $[0,a]$ 上非共振。此时配置矩阵的逆给出对偶基 $q_k$，而 Green 核为 $ G(t,s) = cases((t-s)^2/2 & "若" s <= t, 0 & "否则") - sum_(k=0)^2 q_k(t) r_k(s) $，其中 $r_k$ 是右端系数给出的二次多项式。

#theorem[三阶非共振边值问题][设 $0<a$ 且边界条件非共振。对任意 $psi in C([0,a])$ 与 $b in bb(R)^3$，函数 $u$ 满足 $u in C^3([0,a])$、$u''' = psi$、$B_i[u] = b_i$，当且仅当 $ u(t) = sum_(k=0)^2 b_k q_k(t) + integral_0^a G(t,s) psi(s) dif s $。Green 算子把 $C^n([0,a])$ 映入 $C^(n+3)([0,a])$，并满足 $abs((G psi)(t)) <= K norm(psi)_infinity$，其中 $K$ 是 $integral_0^a abs(G(t,s)) dif s$ 关于 $t in [0,a]$ 的上确界。]

#proof[对偶基保证右端为插值多项式且边界值匹配；对 $s$ 分段求导可得三阶导数恰为 $psi$，而由唯一性定理得到反向蕴含。核关于 $(t,s)$ 联合连续，故 $K$ 有限。]

核关于 $s$ 是整体 $C^1$、分段 $C^2$ 的，且有与 $t,s$ 无关的界。

#proposition[梯形求积的一致误差][设 $0<a$。存在只依赖于边界泛函与 $a$ 的常数 $C >= 0$，使得对一切 $N > 0$、$t in [0,a]$ 以及本身及其前两阶导数有界的 $psi in C^2([0,a])$，都有 $abs(integral_0^a G(t,s) psi(s) dif s - T_N(psi)(t)) <= C/N^2$，其中 $T_N$ 是步长 $a/N$ 的复合梯形和。对 $abs(G(t,s)) psi(s)$ 的积分以及对 $integral_0^a abs(G(t,s)) dif s$ 的逼近，同一类型的估计也成立。]

例如边界条件 $u(0)=u'(0)=u'(1)=0$ 在 $[0,1]$ 上非共振，其 Green 核可显式写出，且 $integral_0^1 abs(G(t,s)) dif s = t^2/4 - t^3/6$，上确界为 $1/12$。

最后考虑两种群反应扩散方程的行波。设 $c>0$ 为波速，$d>0$ 为扩散比，$F_1$ 为食饵反应项，$g$ 为捕食者的单位增长率。行波方程经坐标变换化为四维自治系统 $ X' = c^2 (X-Y), quad Y' = F_1(X,W), quad W' = (c^2/d)(W-Z), quad Z' = W g(X,W) $。记 $m = (c^2 + sqrt(c^4 + 4 d c^2))/(2 c^2)$，它是平面比较场的稳定特征向量斜率，满足 $m>1$ 与 $(c^2/d) m(m-1)=1$。楔形区域为 $lr(\{ (X,Y,W,Z) | 0 <= X <= u_1, 0 <= W, W/2 <= Z <= m W \})$。把向量场截断到矩形内可得全局 Lipschitz 场，由 Grönwall 不等式可得 $(W,Z)$ 分量的后向不变性、$W$ 的非消失性以及两个出面的严格离开方向。

#theorem[Huang 的行波楔形定理][设 $0<d$、$0<c$、$0<a<u_1$、$W_0>0$，$F_1$ 与 $g$ 在 $[a,u_1] times [0,2 m W_0]$ 的开邻域上属于 $C^1$，并满足 $F_1(X,0)>0$（$a <= X < u_1$）、$F_1(u_1,0)=0$、$g(u_1,0)>0$ 以及严格超临界条件 $4 d g(u_1,0) < c^2$。则四维系统存在一条始终停留在楔形区域内的全局轨道，它由左入面进入并从右出面离开。]

#proof[把初值压缩为方形区域上的二维参数族；若不存在这样的轨道，则由出面的严格方向得到一个没有不动点的连续自映射，与 Brouwer 不动点定理矛盾。]

由此可得相应的二阶 $C^2$ 行波的存在性。阈值 $2 sqrt(d g(u_1,0))$ 是精确的：若 $0<c<2 sqrt(d g(u_1,0))$，则 Sturm–Picone 恒等式排除非负的全局行波；临界情形 $4 d g(u_1,0) = c^2$ 由严格超临界波速的解族取紧性极限得到。

扫掠过程给出另一类非光滑常微分方程。设 $H$ 为实 Hilbert 空间，$C(t)$ 为移动的集合族，其纤维非空且一致地 $rho$-近端正则，位移由绝对连续函数控制。绝对连续曲线 $x$ 称为扰动扫掠过程 $dot(x)(t) in -N^P(C(t);x(t)) + h(t)$ 的解，如果对几乎处处的 $t$ 有 $h(t)-dot(x)(t) in N^P(C(t);x(t))$。

#theorem[Moreau 分解与扫掠解的等价性][设 $C_0$ 为凸集且 $x in C_0$。则任意 $u in H$ 唯一地分解为 $u = p + v$，其中 $p$ 是 $u$ 到法锥 $N(C_0;x)$ 的度量投影，$v$ 属于其极锥，并且 $lr(chevron.l p, v chevron.r) = 0$。因此在非退化区间上，固定凸集的扫掠过程解、慢解与投影动力系统的解三者互相等价。]

#proof[法锥是闭凸锥，其度量投影由变分不等式刻画。三个解概念的等价性由逐点的变分刻画直接推出，其中唯一性依赖于 Bochner 绝对连续函数的 Grönwall 比较引理。]

== 周期变指数 $p(t)$-Laplacian 方程与带权径向 Robin 特征值

固定 $T>0$。记 $C_T^1$ 为 $[0,T]$ 上满足 $v(0)=v(T)$ 与 $v'(0)=v'(T)$ 的实值 $C^1$ 函数全体，赋以范数 $norm(v)_1 = norm(v)_infinity + norm(v')_infinity$ 后成为 Banach 空间。常值嵌入 $bb(R) -> C_T^1$ 与在 $0$ 处取值的泛函均为连续线性映射，二者复合给出秩一投影 $P u = u(0)$；每个元素也可由其导函数积分并配以初值得到。

#theorem[Arzelà–Ascoli 型紧性判别][设 $S subset C_T^1$。若初值族 $lr(\{ u(0) | u in S \})$ 有界，导函数族在 $[0,T]$ 上一致有界且等度连续，则 $S$ 的闭包在 $C_T^1$ 中紧。]
#proof[对函数族与其导函数族分别应用 Arzelà–Ascoli 定理，再按 $C^1$ 范数的定义合并即可。]

变指数算子的基本构件是标量 $p$-Laplacian 映射：对 $p>1$ 令 $phi_p(x) = abs(x)^(p-2) x$，并记共轭指数 $p' = p/(p-1)$。

#proposition[标量 $p$-Laplacian 的同胚性][对每个 $p>1$，$phi_p : bb(R) -> bb(R)$ 是奇函数、严格递增且连续，因而是同胚，其逆为 $phi_(p')$；$(p,x) |-> phi_p(x)$ 在 $(1,infinity) times bb(R)$ 上联合连续。若 $1 < p_"min" <= p$ 且 $R >= 1$，则 $abs(phi_p(x)) <= R$ 蕴含 $abs(x) <= R^(1/(p_"min"-1))$，而 $abs(x) >= 1$ 蕴含 $abs(x)^(p_"min"-1) <= abs(phi_p(x))$。]

称 $g(t,x,y)$ 在 $[0,T] times bb(R)^2$ 上为 Carathéodory 函数，若它对几乎处处的 $t$ 关于 $(x,y)$ 连续、关于 $t$ 可测，且在每个有界集上有可积控制函数。此时对 $[0,T]$ 上的连续函数 $u,v$，复合函数 $t |-> g(t,u(t),v(t))$ 几乎处处强可测且可积，相应的 Nemytskii 算子在一致收敛并带一致界时于 $L^1([0,T])$ 中连续。联合连续函数、Carathéodory 函数之和、以及加上 $L^1$ 强迫项与自治连续函数所得的函数都保持这一性质。

记区间平均 $overline(v) = T^(-1) integral_0^T v(t) dif t$ 与零均值部分 $tilde(v) = v - overline(v)$。若 $v$ 在 $[0,T]$ 上绝对连续，则 $abs(tilde(v)(t)) <= integral_0^T abs(v'(s)) dif s$。结合 $L^1$–$L^p$ 型 Hölder 不等式与变指数截断（在 $1 < p_"min" <= p(t)$ 且 $integral_0^T abs(w(t))^(p(t)) dif t <= M$ 时有 $integral_0^T abs(w(t))^(p_"min") dif t <= T+M$），得到零均值 Poincaré–Wirtinger 不等式 $integral_0^T abs(v(t))^p dif t <= T^p integral_0^T abs(v'(t))^p dif t$ 以及逐点嵌入估计 $W^(1,p)([0,T]) arrow.r.hook C([0,T])$。另一个常用的代数事实是：当 $1<p$、$A>=0$、$B>0$ 时，$x^p - A x - B = 0$ 有唯一正根 $R$，且 $x>=0$ 与 $x^p <= A x + B$ 一起蕴含 $x <= R$。

设 $E$ 为实 Banach 空间。连续函数 $y$ 称为非线性 Volterra 积分方程 $y(t) = f(t) + integral_(t_0)^t K(t,s,y(s)) dif s$ 在集合 $I$ 上的解，若该等式对所有 $t in I$ 成立；积分微分初值问题 $y'(t) = f(t,y(t)) + integral_(t_0)^t K(t,s,y(s)) dif s$、$y(t_0)=y_0$ 的解则要求 $y$ 连续、满足初值并在 $I$ 上具有所述导数。

#theorem[积分形式与微分形式的等价][设 $f$ 在 $[t_"min",t_"max"] times u$ 上连续，$K$ 在 $([t_"min",t_"max"] times [t_"min",t_"max"]) times u$ 上连续，$t_0 in [t_"min",t_"max"]$，且 $y$ 在该闭区间上连续并取值于 $u$。则 $y$ 是上述积分微分初值问题的解，当且仅当它是相应 Volterra 积分方程的解。]
#proof[右端关于 $t$ 连续，对它应用微积分基本定理即可在两种形式之间互相转化。]

据此，$T$-周期变指数方程 $(phi_(p(t))(u'(t)))' = g(t,u(t),u'(t))$（其中 $p(0)=p(T)$）的 Carathéodory 周期解可定义为 $C_T^1$ 中使 $t |-> phi_(p(t))(u'(t))$ 在 $[0,T]$ 上绝对连续且等式几乎处处成立的元素，其右端由 Nemytskii 算子 $N_g(u)(t) = g(t,u(t),u'(t))$ 给出。

设 $m>=1$ 为整数，$ell in bb(N)$，$R>0$，$h in C^1([0,R])$。带权径向 Sturm–Liouville 方程为
$ w''(r) + (frac(m-1,r) + h'(r)) w'(r) + (lambda - frac(ell(ell+m-2), r^2)) w(r) = 0 . $
其解要求在 $(0,R]$ 上二阶连续可微、在 $[0,R]$ 上连续可微，并在 $(0,R)$ 上满足方程。方程可写成散度形式
$ (r^(m-1) e^(h(r)) w'(r))' = (frac(ell(ell+m-2), r^2) - lambda) r^(m-1) e^(h(r)) w(r) $。
对两个解，加权 Wronskian 满足
$ (r^(m-1) e^(h(r)) (w_1' w_2 - w_1 w_2'))' = (lambda_2 - lambda_1) r^(m-1) e^(h(r)) w_1 w_2 $，
并可积分到任意 $[a,b] subset [0,R]$；分部积分给出能量恒等式与对 $C^1$ 检验函数的弱双线性恒等式，而对正的 Robin 解及单节面解分别有奇异 Picone 变分不等式。

Frobenius–Volterra–Dyson 构造给出正则因子 $y_lambda in C^1(bb(R)) inter C^2((0,R])$，它满足 $y_lambda(0)=1$、$y_lambda'(0) = -frac(ell h'(0), m+2ell-1)$ 及变换后的方程
$ y''(r) + (frac(m+2ell-1, r) + h'(r)) y'(r) + (frac(ell h'(r), r) + lambda) y(r) = 0 $，
且关于 $(lambda,r)$ 联合连续。令 $w_lambda(r) = r^ell y_lambda(r)$，则它是原方程的解；当 $ell=0$ 时 $w_lambda(0)=1$、$w_lambda'(0)=0$，当 $ell>=1$ 时 $w_lambda(0)=0$。反过来，$ell=0$（或 $ell=1$ 且在 $0$ 处消失）时每个正则解都是 $w_lambda$ 的常数倍。

#proposition[Sturm 比较、振荡与边界比][非平凡解在 $(0,R]$ 上的零点都是单零点。若 $lambda <= 0$，则 $w_lambda$ 在 $(0,R]$ 上为正、$y_lambda$ 在 $[0,R]$ 上为正；对任意 $0<a<b<=R$，当 $lambda$ 充分大时每个解在 $(a,b)$ 内有零点。若 $lambda_1 <= lambda_2$ 且 $w_(lambda_2)$ 在 $(0,b]$ 上为正，则 $w_(lambda_1)$ 在 $(0,b]$ 上为正；若 $lambda_1 < lambda_2$ 且 $w_(lambda_1)$ 在 $(0,b)$ 上为正、$w_(lambda_1)(b)=0$，则 $w_(lambda_2)$ 在 $(0,b)$ 内有零点。只要 $w_lambda$ 在 $(0,b]$ 上为正，边界比 $lambda |-> w_lambda'(b)/w_lambda(b)$ 关于 $lambda$ 严格递减。]
#proof[以上结论分别由加权 Wronskian 恒等式、能量恒等式与 Picone 不等式推出；高频振荡则由 Sturm–Picone 比较得到。]

令 $lambda_D$ 为使 $w_lambda$ 在 $(0,R]$ 上为正的参数集合的上确界。则 $lambda_D > 0$；当 $lambda < lambda_D$ 时 $w_lambda$ 在 $(0,R]$ 上为正，而 $w_(lambda_D)$ 在 $(0,R)$ 上为正、$w_(lambda_D)(R)=0$ 且 $w_(lambda_D)'(R)<0$。边界比在 $(-infinity,lambda_D)$ 上连续且严格递减，并在 $lambda -> lambda_D^(-)$ 时趋于 $-infinity$。

#theorem[第一、第二 Robin 特征对][对任意 $m>=1$、$ell in bb(N)$、$R>0$、$h in C^1([0,R])$ 与 $alpha in bb(R)$，存在第一 Robin 特征值 $mu_1 < lambda_D$ 及在 $(0,R]$ 上严格为正的正则解 $w$，满足 $w'(R) + alpha w(R) = 0$；这样的 $mu_1$ 唯一，满足 Picone 变分不等式，并关于角向次数 $ell$ 严格递增。在 $ell=0$ 时还存在第二特征对 $(tau_2,f)$，其中 $tau_1 < tau_2$，$f$ 在 $(0,R)$ 内恰有一个零点，且开区间 $(tau_1,tau_2)$ 内没有非平凡的 $ell=0$ 阶 Robin 特征函数。]
#proof[当 $lambda$ 充分负时 $w_lambda$ 为正且 $w_lambda'(R)+alpha w_lambda(R)>0$，结合边界比的连续性、严格递减性与在 $lambda_D$ 处的爆破，由介值定理得到 $mu_1$ 及其唯一性；第二特征对则由单节面解的振荡与节点域 Picone 不等式得到。]

#example[单位区间上的解][取 $m=1$、$R=1$、$h=0$、$alpha=0$：常函数 $1$ 对应 $ell=0$、$lambda=0$；$sin(frac(pi r, 2))$ 对应 $ell=1$、$lambda=(pi/2)^2$；$cos(pi r)$ 对应 $ell=0$、$lambda=pi^2$。]

== 实八元数的自同构、指数映射与切片正则函数

设 $bb(O)$ 为四元数代数经 Cayley–Dickson 倍增得到的实八元数代数，它是含单位元的八维实非结合除代数，范数满足 $norm(x y) = norm(x) norm(y)$。其虚部 $op("Im") bb(O)$ 是与 $1$ 正交的七维实子空间，自然同构于 $bb(R)^7$，内积记作 $chevron.l a, b chevron.r$。对虚部元素 $a, b$，由它们生成的虚部四元数子代数记作 $Q(a, b) = op("span")_(bb(R)) \{a, b, a times b\}$；结合子在 $op("span")_(bb(R)) \{1, a, b, a times b\}$ 上恒为零。

#definition[虚部上的叉积、结合子与自同构群][
虚部上带有七维叉积 $a times b$ 与结合子 $[a, b, c] = (a b) c - a (b c)$，二者均落在虚部中。实代数自同构群记作 $G_2 = op("Aut")_(bb(R))(bb(O))$；每个自同构自动保持范数，因而其限制是虚部上的线性等距。
]

固定 $a, b$，把 $x$ 送到 $[a, b, x]$ 的算子是虚部上的连续线性自同态，其平方为到 $Q(a, b)$ 的正交投影的非正实数倍；在 $Q(a, b)$ 的正交补上有 $norm([a, b, x]) = 2 norm(a times b) norm(x)$。

#proposition[结合子范数恒等式][
对任意虚部元素 $a, b, c$，有 $norm([a, b, c]) = 2 norm(a times b) op("dist")(c, Q(a, b))$。若记 $I_4(a, b, c) = chevron.l a times b, c chevron.r$、$I_5(a, b, c) = norm([a, b, c])$，并以 $Delta_3(a, b, c)$ 记三元组的 Gram 行列式，则 $I_4(a, b, c)^2 + frac(1, 4) I_5(a, b, c)^2 = Delta_3(a, b, c)$，特别地 $Delta_3 >= 0$。当 $a times b != 0$ 时，$[a, b, c] = 0$ 当且仅当 $c in Q(a, b)$。
]

据此定义扭转角：当 $Delta_3(a, b, c) > 0$ 时令 $psi(a, b, c) = op("arccos")(I_4(a, b, c) / sqrt(Delta_3(a, b, c))) in [0, pi]$，否则令 $psi(a, b, c) = 0$。于是恒有 $I_4 = sqrt(Delta_3) cos psi$；在 $Delta_3 > 0$ 时，$psi in \{0, pi\}$ 刻画结合子为零，$psi = pi / 2$ 刻画 $I_4 = 0$。

#theorem[$G_2$ 的传递性与完备性][
$G_2$ 在 Cayley 三元组上传递：若标准正交的虚部三元组 $(u, v, ell)$ 与 $(u', v', ell')$ 分别满足 $ell perp u times v$ 与 $ell' perp u' times v'$，则存在自同构把前者送到后者。若两个虚部三元组的 Gram 矩阵与扭转角相同，则同样存在这样的自同构；特别地，在 $(S^6)^3$ 上只需三个内积与扭转角相同。此外，由 $chevron.l b, c chevron.r$、$chevron.l a, c chevron.r$、$chevron.l a, b chevron.r$、$I_4$、$I_5$ 构成的不变量映射在非结合三元组处 Fréchet 可微，其微分限制到 $(S^6)^3$ 的切空间上秩为 $4$。
]
#proof[倍增公式给出把标准基送到任一 Cayley 三元组的显式自同构；对一般三元组先作 Gram–Schmidt 正交化，再用结合子范数恒等式比较扭转角，即可化归为正交情形。秩的计算只需在一条 $G_2$ 轨道上取代表点直接求导。]

同一构造还表明：若两对虚部元素范数分别相等且内积相等，则存在自同构把一对送到另一对，因而 $G_2$ 在虚部球面上传递。扭转角被每个自同构保持。标准三元组 $(bb(i), bb(j), ell)$ 满足 $I_4 = 0$、$I_5 = 2$、$Delta_3 = 1$、$psi = pi / 2$，而四元数三元组 $(bb(i), bb(j), bb(i) times bb(j))$ 满足 $I_4 = 1$、$I_5 = 0$、$psi = 0$。

#theorem[八元数的指数映射][
以左迭代幂 $x^0 = 1$、$x^(n+1) = x^n x$ 定义 $exp(x) = sum_(n=0)^infinity frac(1, n!) x^n$。若 $x = s dot 1 + v$，其中 $s in bb(R)$ 而 $v$ 为虚部元素，则 $exp(x) = e^s (cos norm(v) dot 1 + frac(sin norm(v), norm(v)) v)$，特别地 $norm(exp(x)) = e^s$。
]

把 $x$ 嵌入由虚单位 $U$ 确定的复切片 $iota_U (z) = op("Re")(z) dot 1 + op("Im")(z) dot U$，即可由复指数的经典公式推出上式，并得到切片等变性 $exp(iota_U (z)) = iota_U (exp_(bb(C)) (z))$。不动点 $exp(s dot 1 + v) = s dot 1 + v$ 当且仅当 $v != 0$ 且复数 $s + i norm(v)$ 为复指数的不动点。

记 $bb(S)_bb(O) = lr(\{ U in op("Im") bb(O) | norm(U) = 1 \})$ 为虚单位球面，此时切片嵌入是实线性等距。对 $p in bb(O)$，过 $p$ 的轴向球面为 $[p] = lr(\{ q in bb(O) | op("Re")(q) = op("Re")(p), norm(q) = norm(p) \})$；若 $p in U$ 总蕴含 $[p] subset U$，则称 $U$ 轴对称。共轭不变开集 $D subset bb(C)$ 的圆化为 $Omega_D = lr(\{ iota_U (z) | U in bb(S)_bb(O), z in D \})$。满足 $F_1 (bar(z)) = F_1 (z)$ 与 $F_2 (bar(z)) = - F_2 (z)$ 的映射对称为茎对，它诱导左切片函数 $cal(I)(F_1, F_2)(x) = F_1 (z_x) + I_x F_2 (z_x)$；若 $F_1, F_2$ 实 Fréchet 可微并满足相应的 Cauchy–Riemann 条件，则称全纯茎对。称 $f$ 沿虚单位 $I$ 在 $z$ 处有左切片导数 $b$，若 $f(iota_I (w))$ 在 $z$ 处实 Fréchet 可微且导数把 $h$ 送到 $iota_I (h) b$；若对每个虚单位 $I$ 及 $z in iota_I^(-1)(U)$ 这样的 $b$ 都存在，则称 $f$ 在 $U$ 上左切片正则。

#theorem[表示公式、刚性原理与系数估计][
设 $U$ 为轴对称切片域。在 $U$ 上，左切片正则等价于由某个全纯茎对诱导；此时成立表示公式，即函数在任一点的值由它在过该点的切片上的取值线性表示。沿标准虚单位 $bb(i)$ 的切片导数处处存在，当且仅当 $f$ 在该切片上的四个坐标投影全纯。全 $bb(O)$ 上有界的左切片正则函数必为常数；若两个左切片正则函数在 $U$ 的实轴部分上相等，则它们在 $U$ 上相等。在单位球 $bb(B) = lr(\{ x in bb(O) | norm(x) < 1 \})$ 上，$f$ 等于收敛的右系数幂级数 $sum_(k=0)^infinity x^k a_k$，系数由 $f$ 唯一确定；若在 $bb(B)$ 上 $norm(f(x)) <= 1$，则对 $k >= 1$ 有 $norm(a_k) <= 1 - norm(a_0)^2$，并且对 $norm(x) <= frac(1, 3)$ 有 $sum_(k=0)^infinity norm(x^k a_k) <= 1$，半径 $frac(1, 3)$ 是最佳的。
]

证明思路是把函数限制到复切片上，利用坐标投影与分裂引理化归为全纯函数，再由经典的复分析结论逐条推出；系数估计与最佳性则由切片 Möbius 极值族给出，其半空间变体同样成立。作为对照，八元数共轭在任何非空子集上都不是左切片正则的。

== 模理论、非幺元 K 理论与类型分解

设 $M$ 为复 Hilbert 空间 $H$ 上的冯·诺依曼代数，$Omega$ 为 $M$ 的循环且分离向量。把 $H$ 看作实 Hilbert 空间，其内积取复内积的实部，并记 $K = overline(M_"sa" Omega)$ 与 $i K = overline(i M_"sa" Omega)$，并以 $P$、$Q$ 记到 $K$、$i K$ 的实正交投影。

#definition[模对象][
令 $R = P + Q$，$T = P - Q$。则 $R$ 是满足 $0 <= R <= 2$ 的复线性正算子，$T$ 是共轭线性的实自伴算子，其模为 $abs(T) = sqrt(R(2 - R))$。模共轭 $J$ 是 $T$ 的极因子，模酉群为 $U_t = ((2 - R) R^(-1))^(i t)$。
]

#theorem[Rieffel–van Daele 实正交对偶][
若 $Omega$ 对 $M$ 循环，则 $K$ 的实正交补是 $overline(i M'_"sa" Omega)$，而 $i K$ 的实正交补是 $overline(M'_"sa" Omega)$。
]
#proof[由 $M$ 与 $M'$ 的对称性及 $Omega$ 的分离性，实内积下的正交性化为算子乘积为零。]

Sakai 的根–尼科迪姆定理在参数 $1$ 处给出线性映射 $Phi : M' -> M$，它满足 $Phi(x') Omega = R(x' Omega)$，且满足对称双线性恒等式
$ chevron.l Omega, y x' Omega chevron.r = frac(1, 2) lr(( chevron.l Omega, Phi(x') y Omega chevron.r + chevron.l Omega, y Phi(x') Omega chevron.r )) $。
对 $x' in M'$ 令 $x = frac(1, 2) Phi(x')$，则有界的 Lyapunov 匹配恒等式
$ (2 - R) x R + R x (2 - R) = abs(T) (J x'^* J) abs(T) $。

一般地，设自伴算子 $R$ 满足 $0 <= R <= 2$ 且 $R$ 与 $2 - R$ 均单射。用连续谱截断与正则化对数作连续函数演算，得到 $E_epsilon(z) = exp(i z ell_epsilon(R))$；令 $epsilon -> 0$ 取强极限即得 $U_t$，它构成强连续的等距单参数群。权函数 $(2 cosh(pi t))^(-1)$ 的带状域 Cauchy 积分恒等式给出 $U_t$ 的积分表示。以该权为密度的弱算子积分 $I_1(A)$ 满足
$ (2 - R) I_1(A) R + R I_1(A) (2 - R) = sqrt(R(2 - R)) A sqrt(R(2 - R)) $，
而齐次方程只有零解，故 $I_1(A)$ 由此唯一确定。谱重标度 $R_lambda = frac(2 lambda R, (2 - R) + lambda R)$ 给出标度律 $U_t(R_lambda) = exp(- i t log lambda) U_t(R)$。特别地，对 $x' in M'$ 有 $I_1(J x'^* J) = frac(1, 2) Phi(x') in M$。

#theorem[Tomita–Takesaki 基本定理][
$J$ 是固定 $Omega$ 的反酉对合，且 $J M J = M'$；$U_t$ 是固定 $Omega$ 的强连续酉群，且对每个 $t in bb(R)$ 有 $U_t M U_(-t) = M$。
]
#proof[由 Lyapunov 匹配恒等式与弱模积分的成员性得 $J M' J subset M$；对 $M'$ 施行同一论证并取伴随得反向包含。模自同构群的情形由同一积分表示与唯一性得到。]

在 K 理论一侧，设 $A$ 为含单位元的复 $C^*$-代数。将各阶矩阵酉群按稳定同伦关系取商，即允许在左上角垫入单位块并要求所得矩阵与恒等矩阵位于同一路径连通分支，得到稳定的拓扑 $K_1$ 群 $K_1(A)$，其群结构由块对角直和给出。$*$-同态与 $*$-同构分别诱导群同态与群同构，；特别地 $K_1(bb(C)) = K_1(M_k(bb(C))) = 0$，且 $K_1(A times B) tilde.eq K_1(A) times K_1(B)$。对非幺元代数 $A$，取单位化 $A^(+1)$ 与标量增广，定义 $"NK"_0(A) = op("ker")(K_0(A^(+1)) -> K_0(bb(C)))$，$"NK"_1(A) = K_1(A^(+1))$；二者函子化并具有同伦不变性，在含单位元的情形分别与 $K_0$、$K_1$ 自然同构。每个 $"NK"_0$ 元素有形如 $[p] - ["diag"(1_n, 0_n)]$ 的规范代表，每个 $"NK"_1$ 元素可由标量部分为 $1$ 的矩阵酉代表；两个投影的 $K_0$ 类相等当且仅当垫入共同的单位块并补零后酉等价。稳定性方面，左上角嵌入 $A arrow.r.hook M_N^"nu"(A)$ 与紧稳定化 $A arrow.r.hook cal(K)_pi(A) subset cal(B)(ell^2(bb(N), H))$ 均在 $"NK"_0$ 与 $"NK"_1$ 上诱导双射，而由等距元给出的共轭 $b |-> S b S^*$ 诱导恒等。

#theorem[Bott 周期性与六项正合列][
对任意非幺元 $C^*$-代数 $A$ 有自然同构 $"NK"_0(A) tilde.eq "NK"_1(S A)$。对任意短正合列 $0 -> I -> A -> B -> 0$，指数连接同态 $op("exp") : "NK"_0(B) -> "NK"_1(I)$ 与指标同态给出完整的六项正合列，其中 $op("ker")(op("exp")) = op("im")("NK"_0(A -> B))$，$op("ker")("NK"_1(I -> A)) = op("im")(op("exp"))$；若两个连接同态均为双射，则中间代数的 $"NK"_0$ 与 $"NK"_1$ 均为零。对 $A$ 的 $*$-自同构 $alpha$，交叉积 $A times_alpha bb(Z)$ 的 Pimsner–Voiculescu 序列的边界映射由 $op("id") - K_*(alpha^(-1))$ 给出，且该序列对等变 $*$-同态自然。
]
#proof[周期同构由平凡 Toeplitz 扩张的指标映射与紧稳定化构造，正合性则由单位化与锥的构造逐项验证。Pimsner–Voiculescu 情形是把 Toeplitz 扩张的边界映射与 $op("id") - K_*(alpha^(-1))$ 认同，再由五引理得到等变不变性。]

在有限迹一侧，中心谱切片把恒等元分成 $K$ 个正交中心投影，使给定的中心正收缩在每片上的取值落在区间 $lr([j/K, (j + 1)/K])$；借助 Murray–von Neumann 比较作极分解补全，并以收缩的 Følner 族控制切片误差，可得弥散有限迹代数的单投影量子化引理。迹配对、Powers–Størmer 不等式与 Halmos 的 $2 times 2$ 酉膨胀为这些估计提供范数工具。

#proposition[Popa 代数穷竭定理][
设 $M$ 为可分的、弥散的、有限的、可注入的冯·诺依曼代数，$tau$ 为其上忠实的超弱–范数极限迹态。则对 $M$ 的任意有限子集与任意 $epsilon > 0$，存在有限维矩阵代数的直和 $product.co_(j) M_(c_j)(bb(C))$ 及其在 $M$ 中的酉共轭，使该有限子集在 $tau$ 诱导的 $L^2$ 范数下以 $epsilon$ 被逼近。
]
#proof[反复使用中心谱切片与单投影量子化，把有限多个元素逐步逼近到同一个矩阵直和子代数之中。]

类型分解方面，可分可注入的冯·诺依曼代数沿中心投影 $z$ 分裂为 AFD 的角 $M_z$ 与没有迹角的角 $M_(1 - z)$；可注入、投影中心或为因子且没有迹角的可分代数是 AFD 的。在可分的 II 型无限代数中，恒等投影是 Murray–von Neumann 无限的。限制到分离的闭不变子空间上是 $*$-同构。

#theorem[纯 III 型代数的投影结构][
设 $M$ 为可分、投影中心且没有迹角的冯·诺依曼代数。则 $M$ 没有非零交换投影，任意非零投影 $p$ 都与 $1$ Murray–von Neumann 等价，从而对任意 $N >= 1$ 存在 $N$ 个和为 $1$ 的等距元。若恒等投影有限，则由二进投影分割得到的归一化维数函数的值域为 $lr([0, 1])$，而没有迹角的因子不含非零有限投影。
]
#proof[无交换投影由迹角的定义排除；精确的对半分割给出二进投影族，取二进部分和的计数即得维数函数，其单调性来自 Murray–von Neumann 比较。]

== Cuntz 比较、有限维分类与 Kirchberg 代数的同伦唯一性

设 $A$ 为 $C^*$-代数。对 $epsilon > 0$ 与 $t in bb(R)$，记截断函数 $t arrow.r.bar "max"(t - epsilon, 0)$、平台函数 $t arrow.r.bar "min"("max"(t / epsilon, 0), 1)$ 与有理饱和函数 $t arrow.r.bar "max"(t, 0) / ("max"(t, 0) + epsilon)$；借助非保单位连续函数演算，它们作用于正元 $a$ 分别记作 $(a - epsilon)_+$、$g_epsilon (a)$ 与 $f_epsilon (a)$。

#definition[Cuntz 次序][
对 $a, b in A$，称 $a$ Cuntz 次于 $b$，记作 $a prec.eq b$，若对每个 $epsilon > 0$ 存在 $d in A$ 使 $norm(d^* b d - a) < epsilon$；这等价于存在序列 $(d_n)$ 使 $norm(d_n^* b d_n - a) -> 0$。若 $a prec.eq b$ 且 $b prec.eq a$，则称 $a$ 与 $b$ Cuntz 等价，记作 $a tilde.eq b$。
]

Cuntz 次序在正锥上自反且传递，并沿任意非保单位 $*$-同态保持；若 $0 <= a <= b$，则 $a prec.eq b$，而任意压缩 $d^* b d$ 均 Cuntz 次于 $b$。对正元 $a$、$r > 0$ 与 $c != 0$ 还有 $a tilde.eq a^r$ 与 $a tilde.eq norm(c)^2 a$，对任意 $x in A$ 有 $x^* x tilde.eq x x^*$，且 $a prec.eq b$ 与 $b >= 0$ 一起保证 $a$ 为正元。

#theorem[截断演算与投影的比较][
对 $a in A_+$ 与 $epsilon >= 0$，$(a - epsilon)_+$ 是正元，$(a - epsilon)_+ <= a$，$norm((a - epsilon)_+ - a) <= epsilon$ 且 $(a - epsilon)_+ prec.eq a$；两次截断满足半群律，而 $(a - epsilon)_+ = 0$ 当且仅当 $norm(a) <= epsilon$。若 $0 < delta < epsilon$，则存在 $c in A$ 使 $(a - epsilon)_+ = c^* (a - delta)_+ c$，平台函数亦给出相应的精确分解。对 $*$-投影 $p, q$，以下三条等价：$p prec.eq q$；存在 $d in A$ 使 $norm(d^* q d - p) < 1$；$p$ 在 Murray–von Neumann 意义下次于 $q$。
]

前一部分由函数演算的单调性与范数估计直接得到，分解式取自 Rørdam 的构造；投影情形利用谱隙，范数压缩严格小于 $1$ 时可在谱隙上构造部分等距元，从而恢复 Murray–von Neumann 次序。

#definition[迹维数与严格比较][
设 $tau : A -> bb(C)$ 为正线性泛函。$a$ 的迹维数（Cuntz 秩）定义为 $d_tau (a) = "sup"_(epsilon > 0) op("Re") tau (g_epsilon (a)) in [0, infinity]$，它同样可以用有理饱和函数 $f_epsilon (a)$ 计算。对正线性泛函的集合 $T_1$，称 $A$ 对正元具有严格比较，若对任意 $n$ 与 $0 <= a, b in M_n (A)$，只要 $b != 0$ 且对每个 $tau in T_1$ 都有 $d_(tau_n) (a) < d_(tau_n) (b)$，便有 $a prec.eq b$，其中 $tau_n (M) = sum_i tau (M_(i i))$；把 $d_(tau_n)$ 换成迹值即得投影的严格比较。
]

有 $d_tau (0) = 0$；$d_tau$ 在投影上取精确值，对 Cuntz 次序单调，并对 Cuntz 等价、幂与伴随不变（$d_tau (x^* x) = d_tau (x x^*)$），在正交正元上可加。正元的严格比较蕴含投影的严格比较；矩阵代数 $M_k (bb(C))$ 具有严格比较，其中存在非投影正元与单位元 Cuntz 等价，而 $bb(C) times M_3 (bb(C))$ 不具有严格比较。

设 $c, b$ 为正整数的有限重数向量，$A_c = product_i M_(c_i) (bb(C))$。保序群同态 $bb(Z)^(r_1) -> bb(Z)^(r_2)$ 与非负整矩阵一一对应，矩阵 $M$ 满足 $sum_j M_(i j) c_j <= b_i$ 时给出标准块对角 $*$-同态 $A_c -> A_b$。

#theorem[多重矩阵代数的 Bratteli–Elliott 分类][
设 $A_(d_1)$、$A_(d_2)$ 为多重矩阵代数。两个非保单位 $*$-同态 $phi, psi : A_(d_1) -> A_(d_2)$ 酉共轭，当且仅当它们在 $K_0$ 上诱导相同的同态；每个保序同态 $K_0 (A_(d_1)) -> K_0 (A_(d_2))$ 均可提升为 $*$-同态（保单位情形要求把单位类映到单位类，非保单位情形要求 $alpha (d_1) <= d_2$），且每个非保单位 $*$-同态都酉共轭于某个标准 Bratteli 同态。
]

#proof[在单纯坐标下 $K_0 (A_d) = bb(Z)^r$，其正锥为 $bb(N)^r$，提升由块对角嵌入给出；酉共轭则由各矩阵块上的初等酉轨道定理逐块比较得到。]

在具体 von Neumann 代数 $M$ 的子代数 $A$ 上，$C^*$-条件期望 $E : M -> A$ 称为忠实的，若 $E (x^* x) = 0$ 蕴含 $x = 0$；称为正规的，若它保持非空向上有向正元集的上确界。Feldman–Moore 意义下的 Cartan 子代数以忠实正规条件期望为其基本构件。

设 $A$ 为含单位纯无限单 $C^*$-代数。对任意非零正元 $a$，存在 $y in A$ 使 $y^* a y = 1$；由此 $A$ 含有任意有限多个两两正交的等距元，并且在 $bb(C)$ 上无限维；单性与纯无限单性在矩阵代数 $M_k (A)$ 上均保持。两个正交等距元在角投影 $p = 1 - s_0 s_0^*$ 上给出 $O_2$ 的生成元，而与这些生成元可交换的酉元可由显式的平面旋转路径连到 $(1 - p) + z p$。对不可约表示的向量态有 Akemann–Anderson–Pedersen 的纯态切除；结合核性的 CPAP 分解与 Choi 矩阵分解，可在任意有限子集上构造近似中心的精确正交等距元。记序列代数 $B_infinity = "ell"^infinity (bb(N), B) / c_0 (bb(N), B)$，其中存在与常值嵌入的像及给定有限族可交换的精确正交等距元，它们给出任意两个保单位 $*$-同态之间的精确交织等距元。

#theorem[Kirchberg–Phillips 同伦唯一性][
设 $A$ 为含单位、核的纯无限单 $C^*$-代数，$B$ 为含单位纯无限单 $C^*$-代数。若保单位 $*$-同态 $phi, psi : A -> B$ 同伦，则存在从单位元出发的连续酉元路径 $t arrow.r.bar u_t in B$，使 $u_t phi (a) u_t^* -> psi (a)$ 对每个 $a in A$ 成立，即 $phi$ 与 $psi$ 强渐近酉等价。
]

#proof[第一步用 $O_2$ 角分解与 Givens 旋转跟踪，把同伦提升为近似酉等价；第二步在序列代数中用精确的正交交织等距元把渐近关系化为单个酉共轭，并在各个 $O_2$ 角上逐段粘合由换位子构造的酉路径。]

== 可数矩阵放大、$"II"_infinity$ 型单位角分解与核性

设 $K$ 为复希尔伯特空间，$H = ell^2(bb(N), K)$ 为可数个 $K$ 的希尔伯特直和。第 $i$ 个坐标给出等距嵌入 $iota_i : K arrow.r.hook H$ 与坐标投影 $P_i : H -> K$；对 $T in cal(B)(H)$，其无穷矩阵元定义为 $T_(i j) = P_i T iota_j in cal(B)(K)$。矩阵元完全决定算子，乘法按矩阵元展开为弱收敛级数 $(T S)_(i j) = sum_k T_(i k) S_(k j)$，特别地 $(C^* C)_(i i) = sum_k C_(k i)^* C_(k i)$。记 $e_(i j) = iota_i P_j$ 为矩阵单位。

#definition[可数无限矩阵代数][设 $N subset.eq cal(B)(K)$ 为具体冯·诺依曼代数。令 $M_infinity(N) = lr(\{ T in cal(B)(H) | forall i, j in bb(N), T_(i j) in N \})$，并令对角放大 $N times.o 1$ 由矩阵元只落在对角线上、且对角元属于 $N$ 的算子组成。二者都是 $cal(B)(H)$ 中的冯·诺依曼代数，且 $N$ 与 $N times.o 1$ 典范同构。]

#theorem[矩阵代数与对角放大的换位][对任意具体冯·诺依曼代数 $N subset.eq cal(B)(K)$，有 $(N times.o 1)' = M_infinity(N')$ 与 $M_infinity(N)' = N' times.o 1$。]

#proof[算子 $T$ 与任意元的对角放大换位，当且仅当它的每个矩阵元与该元换位，由此得到第一个等式；第二个等式利用矩阵单位把 $T$ 的各对角元逐一分离出来。]

若 $theta : N_1 -> N_2$ 为两个具体冯·诺依曼代数之间的 $*$‑同构，则逐矩阵元作用给出 $M_infinity(N_1)$ 与 $M_infinity(N_2)$ 之间的 $*$‑同构，并与同构的复合相容；有限阶矩阵放大亦然。

#theorem[空间列分解][设 $M subset.eq cal(B)(H)$，$(e_n)_(n in bb(N))$ 为 $M$ 中两两正交且强收敛于 $1$ 的投影，$(v_n)_(n in bb(N))$ 为部分等距元，满足 $v_n^* v_n = e_0$ 与 $v_n v_n^* = e_n$。则 $H$ 与 $ell^2(bb(N), e_0 H)$ 等距同构，并且 $M$ 与 $M_infinity(e_0 M e_0)$ 之间有 $*$‑同构，其矩阵元为 $v_i^* T v_j$ 在 $e_0 H$ 上的角压缩。]

#proof[各列等距 $v_n$ 限制在 $e_0 H$ 上，其值域两两正交且张成 $H$，故给出所需的酉等价；该等价把 $M$ 中的算子送到矩阵元为相应角压缩的算子。]

现设 $(M, D)$ 为 $"II"_infinity$ 型具体冯·诺依曼代数，$D$ 为 Murray–von Neumann 维数函数。在因子情形，$D$ 取遍 $[0, infinity]$ 且 $D(1) = infinity$；一般地，$M$ 中存在维数为 $1$ 的投影 $p_0$，且任意投影 $p$ 都有维数 $r <= D(p)$ 的子投影。若 $p$ 的维数有限且非零，则角 $p M p$ 仍为 $"II"_1$ 型；维数为 $1$ 的角亦然。投影之间的 Murray–von Neumann 等价满足 Cantor–Bernstein 型定理：若两个投影的值域可互相由部分等距元嵌入，则它们等价。

#definition[可数正交列分割][设 $M subset.eq cal(B)(H)$，$e_0 in M$ 为投影。以 $e_0$ 为锚的列分割是指投影族 $(e_n)$ 与部分等距族 $(v_n)$，满足 $e_n$ 两两正交并强收敛于 $1$、$v_0 = e_0$、$v_n^* v_n = e_0$、$v_n v_n^* = e_n$。此时每个 $e_n$ 与 $e_0$ 等价，且 $v_i^* v_j = 0$（$i != j$）。]

#theorem[$"II"_infinity$ 型因子的单位角分解][设 $(M, D)$ 为可分希尔伯特空间上的 $"II"_infinity$ 型因子，$p_0 in M$ 为满足 $D(p_0) = 1$ 的投影。则存在以某个与 $p_0$ 等价的投影 $e_0$ 为锚的可数正交列分割；特别地，$M$ 与 $M_infinity(e_0 M e_0)$ 同构，而 $e_0 M e_0$ 是 $"II"_1$ 型因子。若 $M$ 可注入，则该角作用在可分的非平凡希尔伯特空间上。]

#proof[用 Zorn 引理取极大的、两两正交且与 $p_0$ 等价的投影族；对余下的角反复对半分割以保证可数性，再由 Cantor–Bernstein 定理把其上确界补足为 $1$，最后配上相应的部分等距元。]

#definition[完全正逼近性质][非含幺 $C^*$‑代数 $A$ 称为核的，如果对任意有限集 $F subset A$ 与 $epsilon > 0$，存在 $n in bb(N)$ 及压缩完全正映射 $phi : A -> M_n(bb(C))$、$psi : M_n(bb(C)) -> A$，使得对所有 $a in F$ 有 $norm(psi(phi(a)) - a) < epsilon$。]

完全正映射在复合、$*$‑同态、合同、坐标乘积与分块对角压缩下封闭；由 Paulsen 范数定理，含幺情形下压缩性等价于 $norm(phi(1)) <= 1$。核性对矩阵代数、$bb(C)$、$*$‑同构、二元直积、近似与精确的压缩完全正收缩、投影角、条件期望下降以及带压缩完全正收缩的有向并（例如 AF 与 UHF 情形）封闭。

#theorem[Elliott 两侧逼近交织定理][设 $(A_n, alpha_(m,n))$ 与 $(B_n, beta_(m,n))$ 为非含幺 $C^*$‑代数的归纳序列，极限锥分别为 $(A_infinity, mu_n)$ 与 $(B_infinity, nu_n)$。若存在阶段映射 $phi_n : A_n -> B_n$、$psi_n : B_n -> A_(n+1)$、子集族 $F_n subset A_n$、$G_n subset B_n$ 及可和的误差列 $(epsilon_n)$，使阶段交换的偏差分别被 $2 epsilon_n$ 与 $epsilon_n + epsilon_(n+1)$ 控制，且各阶段元素可在 $F_n$、$G_n$ 中作范数逼近，则 $A_infinity$ 与 $B_infinity$ 之间存在等距 $*$‑同构 $Phi$，满足 $Phi(mu_m a) = lim_(n -> infinity) nu_n (phi_n (alpha_(m,n) a))$，其逆由 $psi_n$ 的相应阶段极限给出。]

#proof[极限锥的条件可由相容性、渐近半范数与各阶段像之并的稠密性刻画，阶段映射单射时自动等距。正向与反向阶段序列在极限代数中范数柯西，故收敛；这些极限给出互为逆的等距 $*$‑同态。]

对离散群 $G$，在 $ell^2(G)$ 上由 $(J xi)(g) = overline(xi(g^(-1)))$ 定义 Tomita 对合，右乘算子 $R_x = J x^* J$ 落在 $L(G)'$ 中；对含迹子代数 $N$，闭子空间 $L^2(N) = overline(N delta_1)$ 上的 Hilbert 代数换位定理把换位中的算子提升回 $N$，由此得到 $L(G)$ 到 $N$ 的唯一正规保迹条件期望。

== 导子、联络与量子度量：非交换几何及其 Jordan 对偶

设 $k$ 为交换环，$A$ 为结合含幺 $k$-代数，$M$ 为 $A$-双模。

#definition[双模导子与内导子][若 $k$-线性映射 $D : A -> M$ 满足 $D(a b) = a D(b) + D(a) b$，则称 $D$ 为双模导子；取 $a = b = 1$ 可得 $D(1) = 0$。当 $M = A$ 时，形如 $D_X (a) = X a - a X$ 的导子称为内导子。]

导子按点态运算构成 $k$-模，自值导子在换位子括号下成为 Lie 代数，并与通常的导子 Lie 代数同构。星代数上的共轭线性对合 $D^* (a) = D(a^*)^*$ 是 Lie 代数自同构，自伴导子构成实 Lie 子代数。映射 $X mapsto D_X$ 是 Lie 代数同态，其核恰为中心。

#theorem[矩阵代数的导子][设 $R$ 为交换环，$N$ 为有限指标集，则 $M_N (R)$ 的每个 $R$-导子都是内导子。若底为域 $K$ 且 $|N|$ 在 $K$ 中非零，则生成元可唯一地取为迹为零的矩阵；复矩阵代数上的自伴导子恰由迹为零的反自伴矩阵生成。]

#proof[取 $X = sum_k D(E_(k i_0)) E_(i_0 k)$ 并验证 $X a - a X = D(a)$。内导子的核是数量矩阵，故唯一性来自减去迹的倍数；自伴性由 $D_X^* = D_(-X^*)$ 得出。]

设 $A$ 为含幺星环，$M$ 为右 $A$-模。$A$-值 Hermitian 型是映射 $h : M times M -> A$，它对第二个变元右 $A$-线性并满足共轭对称 $h(u, v) = h(v, u)^*$。若 $u mapsto (v mapsto h(u, v))$ 是到右线性对偶的双射，则称 $h$ 可逆；标准型均可逆，可逆性在右线性等价下保持。有限生成投射模上由坐标分裂得到逆 Gram 矩阵，满足 $sum_k h^(i k) h(e_k, e_j) = p_(i j)$ 及其共轭变体。

设 $d : A -> Omega$ 为双模导子，若 $Omega$ 由 $d$ 的像在 $A$ 上张成，则称演算满射。左联络是满足 $nabla(a e) = d a times_A e + a nabla(e)$ 的线性映射 $nabla : E -> Omega times_A E$；双模联络再附加一个广义辫 $sigma : V times_A Omega -> Omega times_A V$。在满射演算中，辫由底层线性映射唯一确定，保持联络的双模同态自动与辫相容；张量积上的诱导联络保持辫的双射性。二阶演算给出 2-形式与外积，此时联络的挠率是外积与 $nabla$ 的复合减去 $d_1$；它右 $A$-线性当且仅当联络与外积相容，无挠联络总是相容的。有限投射对偶上可诱导保持求值映射的对偶联络，两点演算给出相容与不相容的例子。

在复星代数上，带内部分次的微分演算可配备非交换近复结构 $J$：它是零次导子，在 $A$ 上为零且平方为 $-1$。$J$ 在 $Omega^(p+q)$ 上特征值为 $i (p - q)$ 的特征子空间记作 $Omega^(p, q)$，$(0, 1)$-外微分是取值于 $Omega^(0, 1)$ 的双模导子。Hodge 星算子把 $Omega^k$ 送到 $Omega^(N-k)$，并给出典范的 $A$-值度量 $g_kappa$；Kähler 结构要求演算在 $2n$ 次以上消失并给出 $(1, 1)$-形式 $kappa$，其乘法算子为 Lefschetz 算子，核给出本原形式。复维数为 $1$ 时每个 $(0, 1)$-联络自动平坦，并可在 $Omega times_A E$ 上构造扭曲度量。

设 $D$ 为复 Hilbert 空间 $H$ 上的无界自伴算子。有界算子 $T$ 称为 $D$-Lipschitz，若 $T$ 保持 $D$ 的定义域且 $[D, T]$ 有界；此时换位子唯一延拓为有界算子。$D$-Lipschitz 算子构成含幺星子代数 $"Lip"(D)$，由预解式恒等式可知它对求逆封闭且谱不变；酉共轭与有界扰动都保持这一性质。谱三元组由复星代数在 $H$ 上的表示与 $D$ 组成，要求表示元均为 $D$-Lipschitz，偶情形再加分次；Connes 的扩张 Lip 半范数取 $L(b)$ 为 $[D, pi(b)]$ 的算子范数。实结构由反酉 $J$ 与符号对给出，相反表示为 $pi^o (b) = J pi(b^*) J^(-1)$；一阶条件 $lr([ [D, pi^o (b)], pi(a) ]) = 0$ 成立时，每个微分一形式都与它对易。

#definition[扩张 Lip 半范数与紧量子度量空间][设 $A$ 为含幺 $C^*$-代数，扩张 Lip 半范数是 $L : A -> [0, infinity]$，满足 $L(0) = 0$、次可加性以及与数乘和对合相容的条件。记 $cal(A)_L = lr(\{ a in A | L(a) < infinity \})$。若 $L(1) = 0$、$cal(A)_L$ 依范数稠密，且 $rho_L (phi, psi) = sup lr(\{ abs(phi(a) - psi(a)) | L(a) <= 1 \})$ 在态空间上有限并诱导其弱\*拓扑，则称 $(A, L)$ 为紧量子度量空间。]

Lipschitz 域在 Leibniz 不等式下是星子代数。Rieffel 的判别准则用中心化 Lip 单位球的范数全有界性刻画紧量子度量空间；紧度量空间 $X$ 上 $C(X, bb(C))$ 的 Lipschitz 半范数是 Lip 范数，非平凡代数上 $L$ 的零点只能是标量。量子 Gromov–Hausdorff 距离是 $A times B$ 上一切容许耦合的态空间 Hausdorff 距离的下确界；桥半范数由两个 Lip 范数与一个有限且范数连续的桥取最大值得到，它仍是容许耦合，并给出由代数同态与保单位正分裂得到的估计。Kerr 的矩阵化改进把态空间换成 $k times k$ 矩阵态空间，其直径有与 $k$ 无关的一致界，一级情形与态空间等距。

#theorem[二次对偶的 JBW 结构][含幺 JB 代数 $A$ 的 Banach 二次对偶 $A^(**)$ 上存在 Jordan 乘积，使典范嵌入 $A -> A^(**)$ 为等距含幺 Jordan 同态，且 $A^(**)$ 成为 JB 代数。]

#proof[平方由 $phi^2 (rho) = norm(eta_rho (phi))^2$ 唯一确定，再由极化公式定义乘积；逐变量弱\*连续性与 Jordan 恒等式经状态上的逼近论证得到。]

$A^(**)$ 中的正性由在一切态上取值非负刻画，有界向上有向族有最小上界并可强逼近。极小投影的中心覆盖给出 I 型因子的压缩，Peirce 分解与对称元生成的 Jordan 自同构给出坐标化工具。秩 $3$ 的情形有典范迹与三项谱分解，可实现为 $3 times 3$ 复 Hermitian 矩阵；秩不小于 $4$ 时，坐标星代数给出矩阵元与行和乘法律，进而得到到复化坐标 Hilbert 空间上有界自伴算子的单射含幺 Jordan 同态。

== 算子膨胀理论

设 $H$ 为复 Hilbert 空间，$cal(B)(H)$ 为其上有界线性算子全体，$T^dagger$ 表示伴随，$P_M$ 表示到闭子空间 $M$ 的正交投影。

#definition[压缩与膨胀][算子 $T in cal(B)(H)$ 称为压缩，若 $norm(T) <= 1$。设 $j : H arrow.r.hook K$ 为线性等距嵌入，$X in cal(B)(K)$。若对每个 $n >= 1$ 都有 $j^dagger X^n j = T^n$，则称 $X$ 是 $T$ 的幂膨胀；$X$ 为酉算子时称酉膨胀，为等距算子时称等距膨胀。若向量 $X^n j h$（$n in bb(N)$，$h in H$）张成的闭子空间等于 $K$，则称该膨胀极小。]

正算子的基本工具先汇总如下。对正算子 $B$ 与任意 $x, y$，实部 $op("re") chevron.l B x, y chevron.r$ 满足 Cauchy–Schwarz 不等式；若 $B <= C thin 1$，则 $norm(B x)^2 <= C thin op("re") chevron.l B x, x chevron.r$。自伴性、正性与 Loewner 序在强算子拓扑的逐点极限下封闭，上有界的单调网按强算子拓扑收敛到自伴算子。正算子 $T$ 有唯一正平方根 $T^(1/2)$，满足 $norm(T^(1/2) x)^2 = op("re") chevron.l T x, x chevron.r$，并与交织关系相容：若 $S A = B S$ 且 $A, B >= 0$，则 $S A^(1/2) = B^(1/2) S$。这些事实连同 Sarason 的半不变子空间引理，是构造膨胀的主要手段。

#theorem[Sz.-Nagy 酉膨胀定理][复 Hilbert 空间上的每个压缩 $T$ 都有极小酉膨胀。]

#proof[对正实部算子值函数 $z mapsto (1 + z T)(1 - z T)^(-1)$ 应用算子值 Herglotz 表示定理，得到某个 Hilbert 空间上的酉算子 $U$ 与等距嵌入 $j$，使 $j^dagger (1 + z U)(1 - z U)^(-1) j$ 与该函数一致；比较幂级数系数即得 $j^dagger U^n j = T^n$，再取循环子空间得到极小性。]

单算子的结构由规范分解给出：$H$ 分解为 $T$ 的最大酉部分与其正交补，后者的限制完全非酉。对等距算子 $V$，酉部分是 $inter.big_(n >= 0) "ran"(V^n)$，其余部分是单侧移位；$V$ 是单侧移位当且仅当它完全非酉，也当且仅当对每个 $x$ 有 $(V^dagger)^n x -> 0$。压缩 $T$ 的缺陷算子 $D_T = (1 - T^dagger T)^(1/2)$ 与缺陷空间给出特征函数 $Theta_T (z) = -T + z D_(T^dagger) (1 - z T^dagger)^(-1) D_T$，它是缺陷空间之间的算子值全纯函数，在单位圆盘内纯压缩。

多变量情形在交换性之外还需要额外的正性条件。

#theorem[Brehmer–Sz.-Nagy–Halperin–Solel 膨胀定理][设 $T = (T_i)_(i in iota)$ 是 $H$ 上一族两两交换的压缩。对有限子集 $F subset.eq iota$，令 $T_G = product_(i in G) T_i$ 与 $Delta_F = sum_(G subset.eq F) (-1)^(abs(G)) T_G T_G^dagger$。则下列条件等价：$Delta_F >= 0$ 对一切有限 $F$ 成立；$T$ 有极小星号正则等距膨胀；$T$ 有极小双交换等距膨胀。极小星号正则等距膨胀在保持 $H$ 的酉等价下唯一。]

#proof[必要性来自压缩的单项式算子所满足的正性；充分性则由多指标移位模型构造等距膨胀，并验证其星号正则性。]

两个变量时上述条件自动满足，因此任意一对交换的压缩都有交换的酉膨胀（Ando 定理），而任意有限个斜交换的等距算子也同时有酉扩张。

#corollary[von Neumann 与双圆盘不等式][对压缩 $T$ 与一元多项式 $p$ 有 $norm(p(T)) <= op("sup")_(abs(z) <= 1) abs(p(z))$；对交换压缩对 $T_1, T_2$ 与二元多项式 $p$ 有 $norm(p(T_1, T_2)) <= op("sup")_(abs(z_1) <= 1, abs(z_2) <= 1) abs(p(z_1, z_2))$。两者都有矩阵值形式。]

设 $(X, Sigma)$ 为可测空间。$H$ 上的正算子值测度是把可测集映为正算子并满足 $Q(emptyset) = 0$、$Q(X) = 1$ 与弱可数可加性的映射 $Q$；它的每个值都是压缩，且 $Q$ 由对角标量测度唯一确定。

#theorem[Naimark 膨胀定理][每个正算子值测度 $Q$ 都是投影值测度的压缩：存在 Hilbert 空间 $K$、线性等距嵌入 $V : H arrow.r.hook K$ 与投影值测度 $P$，使 $V^dagger P(A) V = Q(A)$ 对一切可测集 $A$ 成立。取 $K$ 为交核 $(A, B) mapsto Q(A inter B)$ 的算子值再生核 Hilbert 空间即得极小膨胀，极小膨胀在酉等价下唯一。]

#proof[由算子值正定核的 Kolmogorov 分解得到等距嵌入，再在再生核向量上定义投影即得 $P$；乘积测度与张量积的构造同这一分解相容。]

模型空间给出抽象定理的具体实现。向量值 Hardy 空间 $H^2(bb(D)^iota, E)$，即多重指标上的平方可和族所成的空间，其中，单项式向量 $z^alpha e$ 张成稠密子空间，坐标移位 $M_(z_i)$ 是两两交换且相互双交换的纯等距算子，后向移位的公共核恰为常值向量；闭子空间约化所有坐标移位当且仅当它形如 $H^2(bb(D)^iota, E_0)$。与全部坐标移位交织的有界算子恰为有界全纯符号的乘法算子，等距情形对应内函数。

同一框架还容纳若干变体：有限列压缩族有行等距余扩张，且列压缩条件是必要的；酉 $rho$-膨胀给出类 $cal(C)_rho$，其中 $cal(C)_1$ 恰为压缩，而 $cal(C)_rho$ 中的算子满足 $norm(T^n) <= rho$；扩张算子与 $m$-等距、凹算子的 $Q$-等距存在性以及算子加权移位的多项式实现相联系。矩阵补全方面，Parrott 引理断言分块算子的范数由其第一列与第二行控制。函数论方面，多圆盘上的 Schur–Agler 类恰为可分 Agler 模型的类，并可实现为酉收缩的传递函数；在双圆盘上它与 Schur 类重合，这正是 Ando 不等式的推论；对有理内函数，Agler 分解等价于全局平方和分解。

== 算子理想与 Schatten 类

设 $E$、$F$ 为赋范空间，$T$ 为从 $E$ 到 $F$ 的有界线性算子。记 $a_n(T)$、$delta_n(T)$、$c_n(T)$ 分别为 $T$ 的第 $n$ 个近似数、Kolmogorov 数与 Gelfand 数，它们分别由秩不超过 $n$ 的算子、秩不超过 $n$ 的余核以及相应的对偶逼近给出。

#definition[Schatten 类][设 $E$、$F$ 为 Hilbert 空间，$a_n(T)$ 为 $T$ 的奇异值。对 $p > 0$ 令 $norm(T)_(cal(S)_p) = (sum_(n=0)^infinity a_n(T)^p)^(1/p)$，并称该值有限的算子属于 Schatten 类 $cal(S)_p(E, F)$。$p = 1$ 给出迹类，$p = 2$ 给出 Hilbert–Schmidt 类；当 $1 <= p < infinity$ 时这是范数，当 $0 < p < 1$ 时只有拟范数。]

近似数与 Kolmogorov 数都是可加 $s$-数：它们随 $n$ 单调不增，满足混合指标次可加性与双边理想不等式，并在秩不超过 $n$ 的算子上取零。其前缀和 $K_k(T) = sum_(j < k) s_j(T)$ 满足 2-次可加性，且常数 2 不可改进。若 $E$ 具有度量提升性质，则 $a_n(T) = delta_n(T)$；若 $F$ 具有度量延拓性质，则 $a_n(T) = c_n(T)$。对称化近似数 $tau_n(T) = delta_n(J_F T)$ 在 Banach 伴随下不变，且 $T$ 为紧算子当且仅当 $tau_n(T) -> 0$，这是 Schauder 定理的精细化。

对紧算子 $T$ 与 $alpha > 0$，$abs(T)^alpha$ 的奇异值恰为 $a_n(T)^alpha$，因而 $T in cal(S)_r$ 当且仅当 $abs(T)^(r/t) in cal(S)_t$，且 $norm(T)_(cal(S)_r)^r = norm(abs(T)^(r/t))_(cal(S)_t)^t$。

#lemma[Schatten–Hölder 不等式][设 $1 <= p, q, r$ 且 $1/r = 1/p + 1/q$。若 $S in cal(S)_q(F, G)$、$T in cal(S)_p(E, F)$，则 $S T in cal(S)_r(E, G)$，且 $norm(S T)_(cal(S)_r) <= norm(S)_(cal(S)_q) norm(T)_(cal(S)_p)$。]
#proof[奇异值在复合下满足 Horn 的乘法前缀优超，再对凸单调函数求和即可。]

Hilbert–Schmidt 算子空间 $cal(L)_2(E, F)$ 本身是 Hilbert 空间，其内积为 $chevron.l S, T chevron.r = sum_i chevron.l S b_i, T b_i chevron.r$，其中 $b$ 为 $E$ 的任意 Hilbert 基；有限秩算子在其中稠密。秩一算子 $h times.o y$ 的 Hilbert–Schmidt 能量为 $norm(h)^2 norm(y)^2$。迭代的多线性空间 $cal(L)_2^i(H, Y)$ 由 $cal(L)_2^0(H, Y) = Y$ 与 $cal(L)_2^(i+1)(H, Y) = cal(L)_2(H, cal(L)_2^i(H, Y))$ 递归定义，其纯张量满足交叉范数恒等式。

#theorem[$L^2$ 核的等距表示][设 $(X, mu)$、$(Y, nu)$ 为 sigma-有限测度空间。映射 $K mapsto T_K$（其中 $(T_K f)(x) = integral_Y K(x, y) f(y) dif nu(y)$）是从 $L^2(mu times.o nu)$ 到 $cal(L)_2(L^2(nu), L^2(mu))$ 的线性等距同构；特别地 $norm(T_K)_(cal(S)_2) = norm(K)_(L^2)$，且每个 Hilbert–Schmidt 算子都是紧算子。]
#proof[取 $L^2(nu)$ 的点态共轭 Hilbert 基展开，得到能量恒等式；满射性由核的逐项构造给出。伴随由共轭转置核给出，两个 Hilbert–Schmidt 积分算子的乘积是迹类算子，其迹等于 $integral_X integral_X K_1(x, y) K_2(y, x) dif nu(y) dif mu(x)$。]

在 Hilbert 空间上，投射核算子与由奇异值定义的迹类算子重合，二者范数相等并线性等距同构；迹类算子恰为两个 Hilbert–Schmidt 算子的复合。迹由对角级数给出，即 $op("tr")(T) = sum_i chevron.l b_i, T b_i chevron.r$，它与基的选取无关，并满足 $tr(T^*) = overline(tr(T))$、$tr(A T) = tr(T A)$ 以及 $sum_i lr(|chevron.l b_i, T b_i chevron.r|) <= norm(T)_(cal(S)_1)$。弱迹类由 $norm(T)_(1, infinity) = sup_n (n+1) a_n(T)$ 定义，其计数函数 $N(t; T)$ 次可加，截断能量满足 $Lambda_tau(T) <= 2 tau norm(T)_(1, infinity)$。

#corollary[Calkin 定理][在无限维可分 Hilbert 空间 $H$ 上，紧算子理想是 $cal(B)(H)$ 中唯一的非零真闭双边理想，因而是极大的；商代数 $cal(B)(H) / cal(K)(H)$ 是单环。]
#proof[本质范数满足 $norm(T)_("ess") = inf_n a_n(T)$ 与 $norm(T^* T)_("ess") = norm(T)_("ess")^2$；任一非零双边理想包含全部秩一算子，从而包含全部有限秩算子，而任一非紧算子生成的理想含有恒等算子。]

在 $L^p$ 空间上，$1 <= p < infinity$ 时 $L^p(mu)$ 具有度量逼近性质，故核算子上的典范迹泛函有定义。

#theorem[$L^p$ 上核算子的核表示][设 $(X_1, mu_1)$、$(X_2, mu_2)$ 为 sigma-有限测度空间，$1 <= p_1 < infinity$，$1 <= p_2 <= infinity$，且 $1/p_1 + 1/p_1' = 1$。有界算子 $T : L^(p_1)(mu_1) -> L^(p_2)(mu_2)$ 为核算子，当且仅当存在 $L^(p_1')(mu_1)$ 中的 $h_n$ 与 $L^(p_2)(mu_2)$ 中的 $g_n$，使得 $sum_n norm(h_n) norm(g_n) < infinity$ 且 $T f = sum_n chevron.l h_n, f chevron.r g_n$。]
#proof[充分性由秩一核级数的几乎处处绝对可和性得到；必要性由 $L^p$ 的度量逼近性质把核算子表示为有限秩算子的级数极限推出。此时 $tr(T) = integral_X K(x, x) dif mu(x)$，在序列空间上化为对角矩阵元之和。]

有限秩算子构成双边理想，并由幂等元线性张成；只要对偶分离点，$cal(B)(E)$ 就是素环。

#proposition[Fuchs–van de Graaf 界][设 $rho$、$sigma$ 为密度算子，保真度为 $F(rho, sigma) = norm(rho^(1/2) sigma^(1/2))_1$。则 $F(rho, sigma) <= 1$，且 $1/2 norm(rho - sigma)_1 <= sqrt(1 - F(rho, sigma)^2)$。]
#proof[保真度在纯态上化为内积模，从而对称；一般情形由算子单调性与量子效应的迹距检验界给出。]

投影对方面，若复 Hilbert 空间上的正交投影 $P$、$Q$ 满足 $(P - Q)^(2m+1)$ 为迹类，则限制算子 $P|_(op("ran") Q) : op("ran") Q -> op("ran") P$ 为 Fredholm 算子，其指标等于 $tr((P - Q)^(2m+1))$；取 $Q = U P U^*$ 即得酉算子共轭情形的相应公式。以 $gamma$-radonifying 算子为例，其度量由标准正交组上的高斯二阶矩上确界给出，值域为 Hilbert 空间时它与 Hilbert–Schmidt 类重合，并同样对左右复合封闭。

== 算子理想：Araki 展开式、双算子积分与 Gelfand–Bernstein 数

设 $E, F$ 为赋范空间，$T : E -> F$ 为有界线性算子。其第 $n$ 个 Gelfand 数 $c_n(T)$ 是 $T$ 在余维数不超过 $n$ 的子空间上限制范数的下确界，Kolmogorov 数 $d_n(T)$ 是 $T$ 模去维数不超过 $n$ 的子空间所得商算子范数的下确界，逼近数 $a_n(T)$ 是用秩不超过 $n$ 的算子逼近 $T$ 的误差下确界，Bernstein 数 $b_n(T)$ 则是 $T$ 在维数大于 $n$ 的子空间的单位球面上所取最小范数的上确界。这些量有良好的演算性质：Gelfand 数满足混合指标次可加性与次乘性、后复合与前复合的范数界以及标量齐次性，从而满足 $s$-数的五条公理；Kolmogorov 数同样次可加，并在与度量满射预复合时保持不变。

#theorem[s-数的比较与对偶][
在实数域或复数域上，恒有 $c_n(T) <= a_n(T)$、$d_n(T) <= a_n(T)$ 与 $b_n(T) <= min(c_n(T), d_n(T))$。对伴随算子有 $d_n(T^*) = c_n(T)$ 与 $c_n(T^*) <= d_n(T)$，当 $F$ 自反时后一式取等。若 $E$ 为 Hilbert 空间而 $F$ 为内积空间，则四种数完全重合：$b_n(T) = c_n(T) = d_n(T) = a_n(T)$。此外逼近数可由 Gelfand 数控制：$a_n(T) <= (1 + sqrt(n)) c_n(T)$。
]

#proof[前几条由子空间与商空间的对偶性以及 Borsuk–Ulam 型论证得到，Hilbert 空间情形用正交分解。最后一条把 $T$ 分解为核空间上的秩 $n$ 扰动与限制在余维数 $n$ 的子空间上的部分，再取拓扑闭包并与 Gelfand 数比较。]

#example[三维空间上的严格分离][
对 $B : ell_infinity^3 -> ell_2^3$，$B(x_0, x_1, x_2) = (x_0 + x_1, x_0 + x_2, x_1 + x_2)$，有 $b_1(B) = c_1(B) = sqrt(2) < sqrt(8/3) = d_1(B) = a_1(B)$；其转置 $B^* : ell_2^3 -> ell_1^3$ 满足 $c_1(B^*) = sqrt(8/3)$。
]

现设 $H$ 为复 Hilbert 空间，$D$ 为 $H$ 上可能无界的自伴算子，$E_D$ 为其谱测度。谱酉群定义为 $ e^(i t D) = integral_(-infinity)^infinity e^(i t r) dif E_D(r) $，它满足群律、伴随关系 $(e^(i t D))^* = e^(-i t D)$、保范性与强连续性，并在 $D$ 的本征向量上按相应本征值作用。给定有界算子 $R$，Araki 的第 $n$ 个 Dyson 单形项由 $ E_n (xi) = (i xi)^n integral_(Delta_n) e^(i s_0 xi D) R e^(i s_1 xi D) ... R e^(i s_n xi D) dif s $ 定义，其中积分取遍 $n$ 维满单形上的重心坐标；它满足 $norm(E_n(xi)) <= (abs(xi) norm(R))^n / n!$ 以及 Volterra 型递推。

#theorem[Araki 展开式][
级数 $sum_(n=0)^infinity t^n E_n (xi)$ 在算子范数下绝对收敛，其和记作 $e^(i xi (D + t R))$，并满足 $norm(e^(i xi (D + t R))) <= exp(abs(t) abs(xi) norm(R))$、Duhamel 方程 $ e^(i xi (D + t R)) x = e^(i xi D) x + i t integral_0^xi e^(i (xi - sigma) D) R (e^(i sigma (D + t R)) x) dif sigma $ 以及上链恒等式 $e^(i (xi_1 + xi_2)(D + t R)) = e^(i xi_1 (D + t R)) compose e^(i xi_2 (D + t R))$。
]

#proof[单形项的范数界给出级数的绝对收敛，Duhamel 方程与上链恒等式由单形上的分部积分与重排得到。]

若 $f(x) = integral hat(f)(xi) e^(i xi x) dif xi$ 且各阶矩满足 $integral abs(hat(f)(xi)) abs(xi)^n dif xi <= C^(n+1)$（$C >= 1$），则可定义扰动函数演算 $ f(D + t R) = integral hat(f)(xi) e^(i xi (D + t R)) dif xi $。当 $abs(t) C norm(R) < 1$ 时有 $norm(f(D + t R)) <= C / (1 - abs(t) C norm(R))$，且它按 $t$ 展开的幂级数在算子范数下收敛。高斯函数 $x |-> e^(-x^2)$ 满足上述条件（可取 $C = 3$），而权函数 $(1 + xi^2)^(-1)$ 因二阶矩发散而不满足。若进一步 $(D - i)^(-s)$ 属于迹类理想，且 $f$ 与各 $f(x)(x - i)^m$（$m <= s$）同时满足上述条件，则 $f(D + t R)$ 为迹类算子，其迹作为 $t$ 的函数实解析且光滑，在 $t = 0$ 处的第 $n$ 阶 Taylor 系数为 $n!$ 乘以第 $n$ 个展开项的迹。

设 $P, Q$ 为分别作用在标准 Borel 空间 $X, Y$ 上且相互可交换的投影值测度。二者在 $X times Y$ 上存在唯一的联合乘积投影值测度 $P times.o Q$，满足 $(P times.o Q)(A times B) = P(A) Q(B)$；沿第一投影推前即回到 $P$，且乘积符号的积分分解为 $integral f(x) g(y) dif(P times.o Q) = (integral f dif P) compose (integral g dif Q)$。在紧 Hausdorff 第二可数空间上，由连续函数代数上的张量表示构造的乘积测度与之一致。在 Hilbert–Schmidt 空间上，左乘与右乘给出可交换的谱测度，其乘积测度对符号 $Phi$ 的积分即 Birman–Solomyak 双算子积分，它满足伴随律与迹配对对称性。借助迹类空间与有界算子之间的等距对偶，可定义迹类 Schur 乘子及其范数；若 $Phi(x, y) = sum_n phi_n(x) psi_n(y)$ 且两族函数的平方和分别有界于 $M_1, M_2$，则 $Phi$ 为迹类 Schur 乘子，范数不超过 $M_1 M_2$。

#theorem[Birman–Solomyak 奇异值尾界][
设 $T : H_1 -> H_2$ 为有界算子且 Hilbert–Schmidt 能量有限，则 $s_n(T) <= norm(T)_(upright("HS")) / sqrt(n + 1)$。若 $T$ 的有限秩 Hilbert–Schmidt 逼近误差按多项式速率衰减（逼近的秩不超过 $(2N+1)^d$），则其奇异值具有逐点弱 $ell^p$ 型衰减；若误差按二进尺度可和，则奇异值满足某个 $gamma >= 0$ 的加权平方可和性，而反序非负序列的加权平方可和性又蕴含 $(k + 1)^(1/2 + gamma/2) s_k -> 0$。
]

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

== 群上的 D-序列、弱 Schatten 类与迹公式

设 $G$ 为可测群，$mu$ 为其上的测度。

#definition[D-序列与 D'-序列][
$G$ 上的一个 D-序列是单调递减的可测集列 $(U_k)_(k in bb(N))$，其中每个 $U_k$ 具有正且有限的测度，并且存在与 $k$ 无关的常数 $C > 0$ 使
$ mu(U_k U_k^(-1)) <= C mu(U_k) . $
若 $G$ 还是拓扑群，且 $U_k$ 最终落入单位元的任何邻域之内，则称该序列为 D'-序列。
]

两个 D-序列（相应地，两个 D'-序列）在乘积群 $G times H$ 上关于乘积测度仍给出 D-序列（相应地 D'-序列），且开性与对称性在取乘积时保持。固定一个 D-序列 $U$，对取值于赋范空间的函数 $f$ 定义其极大函数
$ M_U f(x) = sup_(k in bb(N)) frac(1, mu(x U_k)) integral_(x U_k) norm(f(y)) dif mu(y) , $
其值取在 $[0, infinity]$ 中。

#theorem[D-序列的极大不等式][
设 $G$ 上的乘法映射联合可测，$mu$ 左不变且 $sigma$-有限。若 $norm(f)$ 可测，则 $M_U f$ 可测，并且对每个 $t > 0$，
$ t mu(lr(\{ x in G | t < M_U f(x) \})) <= C integral_G norm(f(y)) dif mu(y) . $
当 $1 < p < infinity$ 时还有强型估计 $norm(M_U f)_(L^p) <= C_p norm(f)_(L^p)$。
]
#proof[
对超水平集施行 Vitali 型覆盖：从该集合中选出可数个点，使相应的平移 $y U_(k(y))$ 两两不交，而它们的加倍平移覆盖整个超水平集。代入加倍条件并对被选中的集合求和即得弱型估计；$L^infinity$ 端点显然，再由 Marcinkiewicz 插值得到强型结论。
]

现在设 $U$ 为 D'-序列，$f : G -> E$ 取值于实赋范空间。称 $x in G$ 为 $f$ 的 D'-正则点，如果平移平均
$ frac(1, mu(x U_k)) integral_(x U_k) f(y) dif mu(y) $
在 $k -> infinity$ 时收敛。$f$ 沿 $U$ 的光滑化在正则点处取上述极限，在其余点处取零。正则性与光滑化都只依赖于 $f$ 的几乎处处等价类；对 Borel 可测函数，正则点集是 Borel 集，而强可测函数的光滑化本身是 Borel 可测的。

#theorem[D'-序列的 Lebesgue 微分定理][
设 $f : G -> E$ 局部可积。则对 $mu$-几乎处处的 $x in G$，
$ lim_(k -> infinity) frac(1, mu(x U_k)) integral_(x U_k) norm(f(y) - f(x)) dif mu(y) = 0 , $
从而几乎处处的点都是 D'-正则点，且 $f$ 与其光滑化几乎处处相等。
]

转向算子理想。设 $E, F$ 为 Hilbert 空间，$T : E -> F$ 为连续线性算子，$a_n(T)$ 为其第 $n$ 个奇异值。

#definition[弱 Schatten 类][
对 $p > 0$ 令
$ norm(T)_(p, infinity) = sup_(n >= 0) (n+1)^(1/p) a_n(T) , $
并以 $cal(S)_(p, infinity)$ 表示使该量有限的算子全体，其可分子空间记为 $cal(S)^0_(p, infinity)$。相应的上、下渐近泛函为
$ Lambda_p(T) = limsup_(n -> infinity) (n+1)^(1/p) a_n(T) , quad lambda_p(T) = liminf_(n -> infinity) (n+1)^(1/p) a_n(T) . $
]
以 $N(t; T)$ 记 $T$ 的奇异值中不小于 $t$ 的个数，则有计数函数刻画
$ norm(T)_(p, infinity) = sup_(t > 0) t N(t; T)^(1/p) , quad Lambda_p(T) = limsup_(t -> 0^+) t N(t; T)^(1/p) , $
而 $Lambda_p(T)^p$ 正是 Birman–Solomyak 意义下的渐近泛函。Gram 恒等式
$ norm(T^* T)_(p/2, infinity) = norm(T)_(p, infinity)^2 , quad Lambda_(p/2)(T^* T) = Lambda_p(T)^2 $
说明这些量对取 Gram 算子是相容的。

在完备 Hilbert 空间上，每个迹类算子都是 Hilbert–Schmidt 算子。若 $A_n$ 强收敛于 $B$，则对每个 Hilbert–Schmidt 算子 $T$，
$ norm((A_n - B) T)_(op("HS")) -> 0 , $
而对迹类的 $T$，相应地有迹范数收敛与 $op("tr")(A_n T) -> op("tr")(B T)$。在 $L^2(mu)$ 上，$L^infinity$ 符号给出的乘法算子在符号有界且几乎处处收敛时强连续；左乘核 $rho(x) K(x,y)$ 的 $L^2$ 范数不超过 $norm(rho)_infinity norm(K)$，秩一核 $u(x) overline(v(y))$ 的 $L^2$ 范数恰为 $norm(u) norm(v)$，其 Hilbert–Schmidt 积分算子就是秩一算子。若 $mu$ 为 $sigma$-有限测度，则 $L^2(mu)$ 上的每个迹类算子都由唯一的 $L^2(mu times mu)$ 核表示，并具有在 $L^2$ 中无条件收敛的 Schmidt 展开 $K = sum_i sigma_i u_i(x) overline(e_i(y))$，其中 $(sigma_i)$ 非负可和。

#theorem[Brislawn 迹公式][
设 $G$ 为局部紧、第二可数的拓扑群，$mu$ 为其上局部有限的左不变测度，$U$ 为 $G$ 上的 D'-序列。设 $T$ 为 $L^2(mu)$ 上的迹类算子，$K$ 为其唯一的 $L^2(mu times mu)$ 核，$tilde(K)$ 为 $K$ 沿 $U$ 的自乘积序列的光滑化。则 $K$ 的乘积极大函数在对角线上几乎处处有限，几乎处处的对角点都是 $K$ 的正则点，对角函数 $x |-> tilde(K)(x,x)$ 可积，且
$ integral_G norm(tilde(K)(x,x)) dif mu(x) <= norm(T)_1 , quad op("tr")(T) = integral_G tilde(K)(x,x) dif mu(x) . $
对任意 $rho in L^infinity(mu)$，还有
$ op("tr")(M_rho T) = integral_G rho(x) tilde(K)(x,x) dif mu(x) . $
]
#proof[
将 $K$ 写成 Schmidt 展开并对展开式逐项取乘积平移平均；乘积 D-序列的极大函数控制逐项求和，使极限与求和可以交换。对角光滑化的可积性由极大不等式给出，迹的等式则由强收敛下迹的连续性取极限得到。乘子情形归结为光滑化与连续 $L^infinity$ 左乘法在极大函数有限之点处的交换。
]

#corollary[连续核的情形][
若核 $K$ 与某个连续函数 $k_0 : G times G -> bb(C)$ 几乎处处相等，则 $tilde(K) = k_0$ 处处成立，此时
$ op("tr")(T) = integral_G k_0(x,x) dif mu(x) , quad op("tr")(M_rho T) = integral_G rho(x) k_0(x,x) dif mu(x) , $
并且 $integral_G norm(k_0(x,x)) dif mu(x) <= norm(T)_1$。
]

== 算子半群的正则性、核与外推空间

设 $X$ 为实 Banach 空间，$S = (S(t))_(t >= 0)$ 为 $X$ 上的强连续半群，$A$ 为其无穷小生成元，$R(lambda, A) = (lambda - A)^(-1)$ 为预解式，$rho(A)$ 为预解集。若存在 $omega in bb(R)$ 与 $M >= 1$，使 $norm(S(t)) <= M e^(omega t)$ 对一切 $t >= 0$ 成立，则称 $(omega, M)$ 为 $S$ 的一个增长界。

#definition[正则性类][设 $t_0 >= 0$。若映射 $t |-> S(t)$ 在每个 $t > t_0$ 处按算子范数连续，则称 $S$ 在 $t_0$ 之后范数连续；存在这样的 $t_0$ 时称最终范数连续，$t_0 = 0$ 可取时称立即范数连续。若每个 $S(t)$（$t > t_0$）为紧算子，则相应地称 $S$ 在 $t_0$ 之后紧、最终紧与立即紧。]

紧性具有单时刻持久性：若 $S(t_0)$ 紧，则由 $S(t) = S(t - t_0) S(t_0)$ 知 $S(t)$ 对一切 $t >= t_0$ 都紧。在 Banach 空间上，紧算子把强连续性提升为算子范数连续性，故 $S(t_0)$ 紧蕴含 $S$ 在 $t_0$ 之后范数连续；这两类性质对指数平移与拓扑线性相似均不变。

#theorem[Pazy 刻画][设 $S$ 为实 Banach 空间上的强连续半群，生成元为 $A$。则 $S$ 立即紧当且仅当 $S$ 立即范数连续且 $A$ 具有紧预解式；等价地，$S$ 立即紧当且仅当 $S$ 立即范数连续且对每个 $lambda in rho(A)$，$R(lambda, A)$ 为紧算子。]

#proof[立即范数连续时，预解式可写成算子值 Bochner 积分 $R(lambda, A) = integral_0^infinity e^(-lambda t) S(t) dif t$，紧预解式与局部轨道积分的紧性由紧算子族的积分逼近得到；反向则从紧预解式出发，经预解式恒等式推出各 $S(t)$ 的紧性。]

两种正则性在 $t = 0$ 处有本质差别：$S(0) = id$ 紧当且仅当 $X$ 有限维。在 $ell^2(bb(N))$ 上，对角热半群 $S(t) x_n = e^(-t (n + 1)) x_n$ 立即紧，却不在 $t = 0$ 处按算子范数连续；恒等半群在 $[0, infinity)$ 上一致连续，却既不最终紧也没有紧预解式。

对偶转置 $S(t)^*$ 满足半群律与 $norm(S(t)^*) = norm(S(t))$，但轨道 $t |-> S(t)^* phi$ 一般只弱星连续。记 $X^"sun"$ 为使该轨道在 $t = 0$ 处按范数连续的所有 $phi in X^*$ 构成的太阳对偶子空间，它对每个 $S(t)^*$ 不变。Phillips 稠密性定理断言对偶生成元的定义域 $D(A^*)$ 在 $X^"sun"$ 中按范数稠密；当 $X$ 自反时 $X^"sun" = X^*$，此时 $S^*$ 是 $X^*$ 上的强连续半群，其生成元恰为 $A^*$，增长界原样转移。在 $ell^2(bb(N))$ 上 $D(A^*)$ 严格小于 $X^"sun"$，说明稠密性一般不能加强为等号。

#lemma[不变核][设 $D$ 为 $A$ 的定义域中的稠密子空间，且对每个 $S(t)$ 不变，则 $D$ 是 $A$ 的核。特别地，光滑向量空间 $inter.big_(m >= 0) D(A^m)$ 与各迭代定义域 $D(A^k)$ 都是核。若另一强连续半群 $T$ 的生成元在这样一个核上与 $A$ 一致，则 $T = S$。]

#proof[不变性使 $D$ 在图范数下稠密：对 $x in D(A)$，用 $S(t) x$ 逼近 $x$，并用差商 $t^(-1) (S(t) x - x)$ 逼近 $A x$。闭算子由其在核上的取值唯一确定。]

Chernoff 乘积公式给出由核生成半群的另一途径。设算子族 $V(t)$ 满足 $V(0) = id$ 与 $norm(V(t)^m) <= M e^(m omega t)$，并在核上与 $A$ 相容，即 $h^(-1) (V(h) x - x) -> A x$（$h -> 0^+$）。在相应的相容性假设下，
$ V(t/n)^n -> S(t) $
在每个紧时间区间上按算子范数一致收敛，逐点形式由 Poisson 估计给出。压缩半群的后向 Euler 公式 $((n/t) R(n/t, A))^n x -> S(t) x$ 与 Lie–Trotter 乘积公式是其特例。

#definition[第一外推空间][固定一个预解点 $lambda_0$，例如取 $lambda_0 = omega_0 + 1$，其中 $omega_0$ 为典范增长指数。在 $X$ 上赋范数 $norm(x)_(-1) = norm(R(lambda_0, A) x)$，其完备化记为 $X_(-1)$。]

#theorem[外推空间的基本性质][范数与预解点的选取无关：对任意 $mu, nu in rho(A)$，$x |-> norm(R(mu, A) x)$ 与 $x |-> norm(R(nu, A) x)$ 在 $X$ 上等价。典范嵌入 $X arrow.r.hook X_(-1)$ 连续、单射且像稠密。$S$ 沿预解式等距延拓为 $X_(-1)$ 上的强连续半群 $S_(-1)$，并在嵌入像上与 $S$ 一致；对每个 $mu in rho(A)$，$(mu - A_(-1))^(-1)$ 是 $X_(-1)$ 到 $X$ 的连续线性同构，且 $mu R(mu, A_(-1)) z -> z$（$mu -> +infinity$）。若 $X$ 有序且正锥闭，则 $S$ 正当且仅当某个增长指数之上的一切预解式 $R(mu, A)$ 都正；$X_+$ 在 $X_(-1)$ 中的闭包 $X_(-1,+)$ 是闭锥，$z in X_(-1,+)$ 当且仅当对充分大的 $mu$ 有 $R(mu, A_(-1)) z >= 0$，且 $X_(-1,+) inter X = X_+$。]

此外，$X_(-1)$ 自反当且仅当 $X$ 自反；$(X_(-1))^*$ 与对偶生成元 $A^*$ 的图（赋图范数）连续线性同构，而预解式在嵌入下的限制恰为 $R(mu, A)$。

#theorem[复外推与 Hilbert 对偶][设 $X$ 为复 Banach 空间，$S$ 为复线性强连续半群。则复外推空间 $X_(-1)^(bb(C))$ 具有同样的范数无关性、稠密嵌入、延拓半群与延拓预解式；典范嵌入为满射当且仅当复生成元的定义域是整个 $X$，且延拓生成元的定义域恰为嵌入像。若 $X$ 为复 Hilbert 空间，则 $X_(-1)^(bb(C))$ 亦为复 Hilbert 空间，其内积为 $lr(chevron.l x, y chevron.r)_(-1) = lr(chevron.l R(lambda_0, A) x, R(lambda_0, A) y chevron.r)$。对 Hilbert 伴随生成元 $A^*$，$overline(lambda) in rho(A^*)$ 且 $R(overline(lambda), A^*)$ 是 $R(lambda, A)$ 的 Hilbert 伴随；若 $A^* psi = overline(lambda) psi$，则 $lr(chevron.l psi, S(t) x chevron.r) = e^(lambda t) lr(chevron.l psi, x chevron.r)$。]

伴随定义域中的每个 $psi$ 给出 $X_(-1)$ 上的连续线性泛函，它在嵌入向量上与内积一致，并沿延拓半群按伴随特征向量指数演化。对角复乘法半群提供了具体例子：抛物型与振荡型两种情形都说明典范嵌入一般不是满射。外推空间亦用于边界控制系统：生成元可延拓为 $X$ 到 $X_(-1)$ 的有界算子，而系统算子在边界算子的核上的限制给出钳制算子。

== 算子空间、完全正映射与扩张

设 $bb(K)$ 为实数域或复数域。#definition[抽象算子空间][赋范 $bb(K)$-线性空间 $E$ 称为抽象算子空间，如果对每个 $m, n in bb(N)$，矩阵空间 $M_(m,n)(E)$ 上赋有范数 $norm(x)_(m,n)$，满足 $norm(x)_(1,1) = norm(x)$，对任意标量矩阵 $alpha, beta$ 有
$ norm(alpha x beta)_(p,q) <= norm(alpha) norm(x)_(m,n) norm(beta) ， $
且分块对角矩阵的范数等于各块范数的最大值。沿指标嵌入的零延拓保持这些范数。]

这种结构在基本对象上是典范的：$bb(K)$ 自身取 Euclid 算子范数；内积空间之间的有界算子取 平方可和 直和上的算子范数；子空间与有限 上确界范数 直积继承结构；$C^*$-代数则以自由右 Hilbert $C^*$-模上的算子范数作为矩阵范数，此时矩阵乘法次乘、共轭转置等距。任何忠实 星表示在所有矩阵阶上都是完全等距的。

#theorem[Ruan 表示定理][每个抽象复算子空间都可完全等距地嵌入某个复 Hilbert 空间 $H$ 上的有界算子代数 $B(H)$。]

对连续线性映射 $u : E -> F$，其 $(m,n)$ 阶放大 $u^((m,n))$ 逐元作用在矩阵上。放大范数随 $m, n$ 增大而单调不减，矩形上确界与方形上确界相同。令 $norm(u)_"cb" = op("sup")_n norm(u^((n,n)))$；若其有限，称 $u$ 完全有界；若不超过 $1$，称完全收缩；若每个放大保范，称完全等距。标量值连续泛函自动完全有界，且完全有界范数等于算子范数。Smith 定理断言，值域为两个有限维内积空间之间的算子时，$u$ 自动完全有界，并且 $norm(u)_"cb"$ 在阶数等于两空间维数较大者的放大处达到。矩阵转置 $tau_n$ 是典型例子：它是 $M_n(bb(C))$ 上保单位的正线性等距，但当 $n$ 非平凡时不是 $2$-正的，其完全有界范数恰为 $n$。

#theorem[Choi 定理][设 $A$ 为 $C^*$-代数，$Phi : M_n(bb(C)) -> A$ 为线性映射，$C_Phi = ("id"_n times.o Phi)(Omega_n)$ 为其 Choi 矩阵。则 $Phi$ 完全正当且仅当 $C_Phi$ 正；这又等价于 $n$-正性，等价于存在有限族 $K_s$ 使 $Phi(X) = sum_s K_s^* X K_s$；当 $A = M_m(bb(C))$ 时还等价于存在矩阵压缩 $Phi(X) = V^* (X times.o 1) V$。]

正性可由 $2 times 2$ 压缩矩阵刻画：$norm(x) <= 1$ 当且仅当 $mat(delim: "(", 1, x; x^*, 1)$ 正。由此得到 Kadison–Schwarz 不等式：保单位 $2$-正映射满足 $phi(a)^* phi(a) <= phi(a^* a)$，完全正映射满足带因子 $norm(phi(1))$ 的未归一化形式；条件期望是完全正且完全收缩的。Paulsen 定理给出完全正映射的范数：含单位元 $C^*$-代数之间的完全正映射满足 $norm(phi)_"cb" = norm(phi) = norm(phi(1))$。交换情形下条件更强：$C(X, bb(C))$ 作为定义域或值域时，正线性映射自动完全正；转置的例子说明非交换情形这一结论失效。

#theorem[Wittstock 延拓与 Haagerup–Paulsen–Wittstock 分解][设 $E$ 是含单位元 $C^*$-代数 $A$ 的子空间，$phi : E -> B(H)$ 完全有界。则存在 Hilbert 空间 $cal(K)$、保单位 星表示 $pi : A -> B(cal(K))$ 与算子 $V_1, V_2 : H -> cal(K)$，使 $phi(x) = V_1^* pi(x) V_2$；特别地，完全收缩可延拓为 $A$ 上的完全收缩。]
#proof[把 $E$ 嵌入 $2 times 2$ 离对角算子系统并利用完全正性作延拓，再把所得表示作压缩即得分解。]

完全收缩情形即 Paulsen 扩张定理，其中 $V_1, V_2$ 可取为等距算子。对完全有界的保单位代数同态 $theta : A -> B(H)$，Paulsen 相似定理断言存在可逆算子 $S$ 使 $S^(-1) theta(a) S$ 为完全收缩，且 $norm(theta)_"cb"$ 等于所有这类相似变换条件数的下确界。

#definition[算子子系统][含单位元复 $C^*$-代数 $A$ 中的算子子系统是包含 $1$ 且对共轭封闭的复线性子空间；其上的正性、$k$-正性、完全正性与完全序嵌入按矩阵放大逐阶定义，态是保单位且正的弱 星连续泛函。]

态空间是弱星紧的凸集，非平凡情形下非空；Krein 引理把算子子系统上的正泛函延拓到整个代数，Arveson 延拓定理则把值域为矩阵代数的完全正映射延拓到整个代数。边界表示是那种其限制具有唯一保单位完全正延拓的不可约表示；Arveson 边界定理在适当条件下保证其存在，本质范数判据给出可验证的充分条件。保单位完全正幂等的逐点不动点空间在修正乘积下成为 $C^*$-代数，而互相为逆的两个保单位完全正映射必为 星同构。

#theorem[Hamana 单射包络][每个含单位元复 $C^*$-代数 $A$ 都可等距嵌入一个单射 $C^*$-代数 $I(A)$，它在保单位完全正映射下是极大的；任何两个这样的包络由唯一的保单位 星同构相联系。]

同一主题在抽象方向上有矩阵有序算子系统及其上的 Choi–Jamiołkowski 对偶和抽象的 Arveson 延拓；在分析方向上，有限维量子动力学半群由 GKLS 生成元刻画，Potapov–Möbius 变换保持算子单位球，而一致代数上的半线性矩阵放大引出尚未解决的范数上界问题。

== Haagerup 张量积与离散 Schur 乘子

设 $iota$、$kappa$ 为任意指标集，记 $ell^2(iota)$、$ell^2(kappa)$ 为复值平方可和函数构成的 Hilbert 空间，$e_i$ 为其标准基向量。有界线性算子 $T : ell^2(kappa) -> ell^2(iota)$ 由矩阵元 $a_T(i, j) = lr(chevron.l e_i, T e_j chevron.r)$ 完全决定，且 $abs(a_T(i, j)) <= norm(T)$。有限矩阵按零延拓为算子时，其算子范数与原矩阵的算子范数相等，而把 $T$ 压缩到任意有限行、列子集不会增大范数。

#definition[离散 Schur 乘子][
称核 $Phi : iota -> kappa -> bb(C)$ 为离散 Schur 乘子，如果对每个有界算子 $T : ell^2(kappa) -> ell^2(iota)$，逐项乘积核 $Phi(i, j) a_T(i, j)$ 仍是某个有界算子 $S$ 的矩阵元。由闭图像定理，逐项乘法给出算子空间上的有界线性算子 $M_Phi$；定义
$ norm_("Schur")(Phi) = op("sup") lr(\{ norm(S) | norm(T) <= 1, a_S(i, j) = Phi(i, j) a_T(i, j) \}) $,
它与 $norm(M_Phi)$ 相等。
]

离散 Schur 乘子对加法、数乘、取负与逐项乘法封闭，相应范数满足齐次性、三角不等式与次乘性，并在转置与逐项共轭下不变，因而构成一个 Banach 代数。对任意指标映射 $f : iota' -> iota$、$g : kappa' -> kappa$（不必单射），拉回核 $(i', j') |-> Phi(f(i'), g(j'))$ 仍是离散 Schur 乘子，且范数不增。在有限测度空间上，若可测核族的 Schur 乘子范数一致不超过 $C$，则逐项取 Bochner 积分所得的平均核仍是离散 Schur 乘子，范数不超过 $mu(Omega) C$；范数可积时则有
$ norm_("Schur")(integral K_x dif mu(x)) <= integral norm_("Schur")(K_x) dif mu(x) $。
沿滤子逐点收敛且范数最终不超过 $C$ 的乘子族，其极限仍是离散 Schur 乘子，范数不超过 $C$。此外，$Phi$ 的 Schur 乘子范数不超过 $C$，当且仅当它在每个有限子矩阵上的 Schur 乘子范数都不超过 $C$。

#theorem[Pisier 分解定理][
设 $C >= 0$。核 $Phi : iota -> kappa -> bb(C)$ 是范数不超过 $C$ 的离散 Schur 乘子，当且仅当存在复 Hilbert 空间 $H$ 及向量族 $u_i, v_j in H$，使得
$ Phi(i, j) = lr(chevron.l u_i, v_j chevron.r), quad norm(u_i)^2 <= C, quad norm(v_j)^2 <= C quad (i in iota, j in kappa) $。
]
#proof[
若核有内积表示 $Phi(i, j) = lr(chevron.l u_i, v_j chevron.r)$ 且 $norm(u_i) <= r$、$norm(v_j) <= c$，则 Grothendieck 恒等式把逐项乘积实现为向量值平方可和空间之间的压缩算子，故范数不超过 $r c$。反之，先对有限子矩阵构造范数受控的正半定分块核，再用 Kolmogorov–Aronszajn 构造把正半定核实现为某个 Hilbert 空间中的 Gram 核，最后取完备化并作范数归一化。
]

最简单的例子是外积核 $Phi(i, j) = a_i b_j$：若 $abs(a_i) <= r$、$abs(b_j) <= c$，则它是离散 Schur 乘子，范数不超过 $r c$。恒等核 $delta_(i j)$ 也是离散 Schur 乘子，在非空指标集上范数恰为 $1$；当指标集无限时，它不能经由任何有限维内积空间分解，说明分解所需的 Hilbert 空间一般不能取成有限维的。

#example[Livshits 分离例][
取 $2 times 2$ 矩阵 $L = mat(delim: "(", 1, 0; 1, 1)$，其 $m$ 次 Kronecker 幂的 Schur 乘子范数至少为 $(2 / sqrt(3))^m$。把这些幂依次放在 $bb(N) times bb(N)$ 的互不相交的对角块上，得到一个 $0$-$1$ 值核；它逐项有界，却不是离散 Schur 乘子，因而也不具有一致有界的内积表示。
]

在函数空间的情形，还需把分解与连续性结合起来。取值于 Hilbert 空间的映射弱连续，当且仅当它与每个固定向量的内积是连续函数；对范数有界的映射，只需在稠密线性张成集上验证。若向量族沿滤子范数最终有界，且其内积在稠密张成集上收敛，则它有弱极限。

#theorem[弱连续实现与可数展开][
设 $alpha$、$beta$ 为拓扑空间，分别连续的核 $Phi : alpha -> beta -> bb(C)$ 可表为 $Phi(x, y) = lr(chevron.l u(x), v(y) chevron.r)$，其中 $u : alpha -> H$、$v : beta -> H$ 一致范数有界。则 $u$、$v$ 可换成弱连续的向量族而保持同一表示。若 $H$ 可分，取可数标准正交基 $e_n$ 并令 $phi_n(x) = lr(chevron.l u(x), e_n chevron.r)$、$psi_n(y) = lr(chevron.l e_n, v(y) chevron.r)$，则
$ Phi(x, y) = sum_(n=0)^infinity phi_n(x) psi_n(y) $,
且行平方和 $sum_n abs(phi_n(x))^2$ 与列平方和 $sum_n abs(psi_n(y))^2$ 分别一致有界。若 $X$、$Y$ 对一致收敛封闭，且所有函数 $x |-> lr(chevron.l u(x), v(y) chevron.r)$ 属于 $X$、所有函数 $y |-> lr(chevron.l u(x), v(y) chevron.r)$ 属于 $Y$，则可取 $phi_n in X$、$psi_n in Y$。
]
#proof[
先由内积判据把弱连续性延拓到整个空间；当 $alpha$ 可分且 $u$ 的像线性张成稠密时，$H$ 必可分，于是可数标准正交基存在，展开由 Parseval 恒等式给出。闭子空间的保持由提升引理保证，其关键是范数有界性以及一致收敛下的封闭性。
]

上述条件都是必要的：去掉分别连续性时，有界核可能没有任何弱连续实现；去掉一致范数界时，弱极限可能不存在，闭子空间的提升也会失败；在不可分的 Hilbert 空间中，不存在对所有向量成立的 $bb(N)$ 指标展开。

#definition[Haagerup 张量积][
设 $X$、$Y$ 分别为 $alpha -> bb(C)$ 与 $beta -> bb(C)$ 的线性子空间。$X times.o_h Y$ 由形如 $sum_(n=0)^infinity phi_n(x) psi_n(y)$ 的核组成，其中 $phi_n in X$、$psi_n in Y$，并且存在常数 $M$、$N$，使对所有 $x$、$y$ 有 $sum_n abs(phi_n(x))^2 <= M^2$、$sum_n abs(psi_n(y))^2 <= N^2$；其范数是 $M N$ 对所有这类表示取的下确界。
]

#theorem[与离散 Schur 乘子的等距对应][
对由分解得到的行空间与列空间 $X$、$Y$，Haagerup 张量积 $X times.o_h Y$ 与相应的离散 Schur 乘子等距同构：核 $Phi$ 属于 $X times.o_h Y$ 当且仅当它是离散 Schur 乘子，并且两种范数相等。
]
#proof[
由 Pisier 分解定理与可数展开，把一致有界的内积表示转成行、列平方和一致有界的级数，反向则由内积表示给出的范数估计得到。
]

== 算子系统与算子理论

设 $V$ 为有限维复星线性空间。抽象算系统在每个矩阵阶数 $s$ 上给出自伴矩阵空间 $op("Her")_s (V)$ 中的一个正则真凸锥 $cal(C)_s$，它对分块对角直和与矩阵合同 $W^* A W$ 封闭，并含有充当阶单位的内部正元。给定厄米矩阵组 $M_1, dots, M_d$，经典谱体锥为 $lr(\{ a in bb(R)^d | sum_i a_i M_i >= 0 \})$，由它生成的自由谱体 $cal(S)(M)$ 与自由数值域 $cal(W)(M)$ 分别由矩阵级线性矩阵不等式与合同锥给出，其投影为自由谱体阴影。

#definition[Hermitian 阶同构][设 $phi : "Mat"_d (bb(C)) -> "Mat"_r (bb(C))$ 为保单位、保伴随的复线性映射。若对每个自伴矩阵 $A$ 有 $A >= 0 <=> phi(A) >= 0$，则称 $phi$ 为 Hermitian 阶同构。]

保单位的保伴随线性映射是 Hermitian 阶同构，当且仅当它在自伴矩阵上保持谱范数；保持全算子范数的映射必如此；这样的映射是单射，并对任意矩阵保持半正定性。记 $E_1 (M) = op("ker")(I_r - M)$。若 $P_1 <= P_2 <= I_d$，则 $E_1 (phi(P_1)) subset E_1 (phi(P_2))$；若 $P_1 + P_2 <= I_d$，则二者正交。于是 $d <= r$。

#theorem[小尺寸刚性][设 $d >= 2$，$r <= 2 d - 2$。则每个 Hermitian 阶同构 $phi : "Mat"_d (bb(C)) -> "Mat"_r (bb(C))$ 都是简单矩阵等距，即经酉共轭并选取转置后成为到恒等算子的 Kraus 和压缩。]

#proof[秩一投影的像给出两两正交或重合的单位不动向量，由鸽巢原理得到标准正交向量组，再作压缩即可恢复 $phi$。]

设 $E, F$ 为赋范空间。初等乘法算子 $M_(A,B)(X) = A X B$ 与广义导子 $delta_(S,T)(X) = S X - X T$ 的范数分别不超过 $norm(A) norm(B)$ 与 $norm(S) + norm(T)$，其幂有二项式展开。若每个向量 $x$ 的轨道 $x, T x, dots, T^n x$ 线性相关，则存在一个首一多项式同时零化 $T$；无限维空间上，被非零多项式零化的自同态有无限维特征子空间。

#theorem[Fong–Sourour 定理][设 $E, F$ 为无限维复赋范空间，$S, T$ 为其上的连续线性自同态。则 $delta_(S,T)$ 幂零当且仅当存在 $c in bb(C)$，使 $S - c I$ 与 $T - c I$ 同时幂零；$delta_(S,T)$ 的某个正幂为紧算子时，同样的刻画在定量的次数上成立。]

#proof[幂零性由二项式展开与对偶空间上的预复合得到；紧性一侧由局部代数性得到公共标量，再用无穷维性与 Hahn–Banach 分离排除其余可能。]

代数算子的极小多项式的互异根给出广义特征子空间的有限闭直和分解，谱等于各限制的谱之并，且 $norm(T^n) <= alpha n^(m-1) r^n$，其中 $m$ 为极小多项式次数、$r$ 为谱半径。在 Hilbert 空间上，若其谱位于单位圆上，则 $T$ 为酉算子当且仅当 $norm(T) <= 1$。

秩一正交投影恰是 Loewner 序中的极小非零投影，其距离满足 $norm(P - Q) = sqrt(1 - abs(v^* w)^2)$，取到 $1$ 当且仅当二者正交；有限维时投影空间同胚于复射影空间。

#theorem[Wigner–Uhlhorn 定理][设 $H, K$ 为复内积空间。秩一正交投影之间的每个满射等距都由酉算子或反酉算子诱导；若 $op("dim") H >= 3$，则仅保持正交性的双射也由酉算子或反酉算子诱导。]

#proof[距离公式把投影的度量关系翻译为转移概率的比较，再由相位的一致性构造酉或反酉；维数 $2$ 时正交关系有额外的对称性，故定理不再成立。]

复对称算子由共轭 $C$（共轭线性等距对合）给出：$T = C T^* C$ 时称 $T$ 为 $C$-对称的，存在这样的 $C$ 时称 $T$ 复对称。每个共轭有逐点固定的标准正交基，故复对称等价于在某组标准正交基下矩阵对称，秩一算子总是复对称的。$C T^* T C = T T^*$ 时称 $C$-正规，此时 $C abs(T) C = abs(T^*)$，且此类算子对伴随与直和封闭；$T$ 是 $C$-正规的当且仅当 $T C$ 关于反线性伴随正规。

算子变换由极分解 $T = U abs(T)$ 给出，包括 Duggal 变换、Aluthge 变换与平均变换；$T$ 等于其平均变换当且仅当 $T$ 拟正规，幂等拟正规算子是正交投影。无界算子的数值域仍为凸集。

有界算子 $T$ 的最小模为 $m(T) = inf lr(\{ norm(T x) | norm(x) = 1 \})$。完备空间上 $m(T) > 0$ 当且仅当 $T$ 单射且值域闭，且 $m(T^* T) = m(T)^2$；对正算子，最小模是最小谱点。紧算子总达到范数且本质最小模为 $0$。

自换位子 $T^* T - T T^*$ 在有限维子空间上的迹等于两个压缩块的 Hilbert–Schmidt 范数平方之差；次正规算子在 Krylov 子空间上的投影迹不超过 $norm(T)^2$，单侧移位说明此界可达。

抽象算子系统的自由对偶一阶上等于欧氏内对偶锥，对包含反变，二次对偶回到自身。有限维抽象算系统等于包含它的自由谱体的逐阶交；若阶单位位于一阶锥内部，则存在到 Hilbert 空间上有界算子空间的保单位保伴随完全序嵌入。锥外矩阵元可由包含它的自由谱体分离。正则真凸锥 $C$ 之上，最大的抽象算子系统是自由谱体当且仅当 $C$ 多面体，最小的当且仅当 $C$ 单纯形；自由谱体阴影的对偶仍是自由谱体阴影。

#theorem[自由谱体包含定理][设 $M, N$ 为厄米矩阵组。则 $cal(S)(M) subset cal(S)(N)$ 当且仅当存在有限多个矩阵 $V_j$ 使 $N_i = sum_j V_j^* M_i V_j$ 对每个 $i$ 成立；等价地，$cal(W)(N) subset cal(W)(M)$。特别地，$cal(W)(M) subset cal(S)(N)$ 当且仅当 $sum_i M_i times.o N_i$ 半正定。]

#proof[自由对偶把谱体的包含变为数值域的反向包含；Kraus 表示由分离定理与正性构造得到。]

== 切比雪夫多项式与经典正交多项式族

设 $R$ 为交换环，$X$ 为不定元。

#definition[切比雪夫多项式][
第一类多项式由 $T_0 = 1$、$T_1 = X$、$T_(n+2) = 2 X T_(n+1) - T_n$ 递推定义；第二类多项式由 $U_0 = 1$、$U_1 = 2 X$、$U_(n+2) = 2 X U_(n+1) - U_n$ 定义。约定 $U_(-1) = 0$，第三类与第四类多项式分别为 $V_n = U_n - U_(n-1)$ 与 $W_n = U_n + U_(n-1)$。
]

代数恒等式在任意交换环上成立。反射给出 $T_n(-X) = (-1)^n T_n(X)$ 与 $V_n(-X) = (-1)^n W_n(X)$；平方线性化 $2 T_d^2 = T_(2 d) + 1$ 以及乘积化和差公式把乘积化为指标之和与指标之差；Turán 型恒等式 $U_n^2 - 1 = U_(n-1) U_(n+1)$ 与 $V_n^2 - 1 = 2 (X - 1) U_(n-1) U_n$ 对一切自然数 $n$ 成立。其形式生成函数为
$ sum_(n >= 0) U_n(x) t^n = (1 - 2 x t + t^2)^(-1), quad sum_(n >= 0) T_n(x) t^n = (1 - x t) (1 - 2 x t + t^2)^(-1). $
若 $alpha + beta = 2 x$ 且 $alpha beta = 1$，则 $2 T_n(x) = alpha^n + beta^n$，这是不需要除法的 Binet 型公式。迭代形式导数满足 $T_(k+2)^((d+1)) = 2 X T_(k+1)^((d+1)) + 2 (d+1) T_(k+1)^((d)) - T_k^((d+1))$ 与 $T_k^((d))(-x) = (-1)^(k+d) T_k^((d))(x)$，端点处 $T_k' (1) = k^2$，$3 T_k'' (1) = k^2 (k^2 - 1)$；第二类多项式满足一阶微分递推 $2 (1 - X^2) U_n' = (n+2) U_(n-1) - n U_(n+1)$ 与二阶方程 $(X^2 - 1) U_n'' = n (n+2) U_n - 3 X U_n'$。

#theorem[三角表示与判别式][
对实数 $theta$ 且 $sin theta != 0$，有 $U_n (cos theta) = sin((n+1) theta) / sin theta$；对 $x in [-1, 1]$，有 $T_d (x) = cos(d "arccos" x)$。当 $abs(x) >= 1$ 时，$T_d (x) = ((x + sqrt(x^2 - 1))^d + (x - sqrt(x^2 - 1))^d) / 2$。判别式为 $op("disc") T_n = 2^((n-1)^2) n^n$（$n >= 1$）与 $op("disc") U_n = 2^(n^2) (n+1)^(n-2)$（$n >= 2$）。
]

#proof[
三角表示由递推与和差化积归纳得到；平方根表示是 Binet 公式取 $alpha = x + sqrt(x^2 - 1)$ 的特例；判别式由根的显式表达式与首项系数算出。
]

在 $[1, infinity)$ 上，$T_d$ 严格递增而 $T_d^2$ 为凸函数。首一多项式 $2^(1-d) T_d$ 在 $[-1, 1]$ 上恰于 $d+1$ 个点取得绝对值 $2^(1-d)$ 的交错极值，首一的第二类多项式在权 $sqrt(1 - x^2)$ 下有类似的交错极值。切比雪夫–高斯–罗巴托节点 $x_k = - cos(k pi / (N - 1))$ 恰为 $(1 - X^2) T_(N-1)'$ 的全部实根；在这些节点上作 Lagrange 插值所得的配点微分矩阵能精确微分次数小于 $N$ 的多项式，且每行元素之和为零。

#proposition[切比雪夫基][
设 $K$ 为域且 $2 != 0$。则 $T_0, T_1, dots, T_d$ 构成次数不超过 $d$ 的一元多项式空间的一组基。对满足 $sum_i alpha_i <= d$ 的多指标 $alpha$，张量积 $product_i T_(alpha_i)(X_i)$ 构成总次数不超过 $d$ 的 $n$ 元多项式空间的一组基；这样的多指标共有 $binom(d + n, n)$ 个。在超立方体 $[-1, 1]^n$ 上有 $abs(product_i T_(alpha_i)(x_i)) <= 1$。
]

由 $T_d$ 的幂基展开，其首项系数为 $2^(d-1)$，而系数绝对值之和不超过 $e^d$，说明从单项式基到切比雪夫基的变换是指数病态的。

二元化是同一递推的自然推广。

#lemma[二元第二类切比雪夫多项式][
设 $A$ 为结合含幺环，$x, y in A$。令 $U_0 (x, y) = 1$，$U_1 (x, y) = x$，$U_(k+2)(x, y) = x U_(k+1)(x, y) - y U_k (x, y)$。则无论 $x$ 与 $y$ 是否交换，都有 $U_(k+1)(x, y) = x U_k (x, y) - y U_(k-1)(x, y)$；若 $x$ 与 $y$ 交换，则 $U_k (x, y)$ 与 $U_m (x, y)$ 交换。在交换环上有 $U_k (1 + y, y) = sum_(j=0)^k y^j$、$U_k (1 + y, y)(1 - y) = 1 - y^(k+1)$ 与加权齐次性 $U_k (s x, s^2 y) = s^k U_k (x, y)$。
]

#proof[
左、右两个三项递推分别由对 $k$ 归纳得到；交换性由 $x$、$y$ 交换时递推系数可交换推出；几何级数恒等式与齐次性直接对 $k$ 归纳。
]

实数情形给出若干精确的界：若 $x^2 <= 4 y$，则 $abs(U_k (x, y)) <= (k+1) sqrt(y^k)$；若 $abs(x) <= 1 + y$，则 $abs(U_k (x, y)) <= sum_(j=0)^k y^j$；当 $0 <= y <= 1$ 且 $abs(x) <= 1 + y$ 时还有 $abs(U_k (x, y)(1 - y)) <= 1$，并且映射 $x arrow.r U_k (x, y)$ 在 $[2 sqrt(y), infinity)$ 上单调递增。

#theorem[单位圆周上的正交多项式][
设 $mu$ 为单位圆周上支撑无限的有限测度，$Phi_n$ 为其首一正交多项式。则存在 Verblunsky 系数 $a_n = - overline(Phi_(n+1)(0))$，满足 $abs(a_n) < 1$ 与 $Phi_(n+1)(X) = X Phi_n (X) - overline(a_n) Phi_n^* (X)$，其中 $P^*$ 表示反射多项式。把系数换成 $-a_n$ 的同一递推给出第二类多项式 $Psi_n$，并有 Wronskian 恒等式 $Psi_n^* Phi_n + Psi_n Phi_n^* = 2 X^n$。首一正交多项式序列由这些系数唯一决定，其平方范数有显式乘积公式。
]

#proof[
在 $L^2 (mu)$ 中作 Gram–Schmidt 正交化即得存在唯一性；对递推取内积并利用圆周上 $z overline(z) = 1$ 得到系数关系与 Wronskian 恒等式。
]

第二类多项式在单位圆盘内有 Herglotz 核的积分表示；Poisson 积分沿半径与非切向在几乎处处意义下趋于测度的密度，这给出 Fatou 型极限定理。Wall 多项式与 Bernstein–Szegő 逼近由同一组系数构造。

离散族的情形类似。同一模式还给出伴随 Laguerre、伴随 Charlier、伴随 Meixner、Bessel、连续 Hahn 与连续对偶 Hahn 等多项式族：它们由平移指标后的三项递推定义，参数取零时退化为经典族，并可写成终止的超几何级数。首一归一化的 Jacobi 多项式在参数趋于无穷时合流为 Laguerre 多项式，再合流为 Hermite 多项式；基本超几何的 $q$-Askey 族则满足关于变量 $x$ 的二阶格点差分方程与关于次数 $n$ 的对偶三项递推。

#corollary[Charlier 多项式的零点][
设 $a > 0$，$C_n (X; a) = sum_(k=0)^n binom(n, k) a^(-k) (-X)_k$，其中 $(X)_k$ 为上升阶乘。则 $C_n$ 恰有 $n$ 个互异的正实根，最大根 $x_max$ 满足 $x_max <= (n - 1) + a + 2 sqrt((n - 1) a)$。关于 Poisson 权 $e^(-a) a^m / m!$，有 $sum_(m=0)^infinity C_n (m; a) C_l (m; a) e^(-a) a^m / m! = cases(n! / a^n & n = l, 0 & n != l)$。
]

== 正交多项式：形式矩泛函、三项递推与经典族

设 $R$ 为交换环。$R[X]$ 上的 $R$-线性泛函 $cal(L)$ 由其矩 $mu_n = cal(L)(X^n)$ 唯一确定，称为形式矩泛函。

#definition[准定性与形式正交族][记 $cal(H)_n = lr((cal(L)(X^(i+j)))_(0 <= i, j < n))$ 为 $cal(L)$ 的 $n$ 阶 Hankel 矩阵。若对每个 $n$ 都有 $op("det") cal(H)_n != 0$，则称 $cal(L)$ 准定。称多项式序列 $(P_n)_(n >= 0)$ 为 $cal(L)$ 的形式正交族，若每个 $P_n$ 非零且次数恰为 $n$，对一切 $i != j$ 有 $cal(L)(P_i P_j) = 0$，并且 $cal(L)(P_i^2) != 0$。]

#lemma[Gram–Hankel 分解][设 $(P_i)_(i < n)$ 是长度为 $n$ 的形式正交前缀，$c_i$ 为 $P_i$ 的首项系数，则
$ (product_(i < n) c_i)^2 op("det") cal(H)_n = product_(i < n) cal(L)(P_i^2). $
特别地，在整环上，任何形式正交族都迫使 $cal(L)$ 准定。]

#proof[以 $P_i$ 的系数为元素的下三角矩阵把单项式基换成 $(P_i)$，于是 $cal(H)_n$ 合同于以 $cal(L)(P_i^2)$ 为对角元的对角矩阵，取行列式即得等式。]

首一三项递推 $P_0 = 1$、$P_1 = X - alpha_0$、$P_(n+2) = (X - alpha_(n+1)) P_(n+1) - beta_(n+1) P_n$ 在任意非平凡交换环上给出 $R[X]$ 的一组基；相应的 Favard 泛函满足 $cal(L)(P_m P_n) = 0$（$m != n$）与 $cal(L)(P_n^2) = product_(k < n) beta_(k+1)$。

#theorem[Favard 定理][设 $alpha, beta : bb(N) -> bb(R)$，且对一切 $k$ 有 $beta_(k+1) > 0$。则存在 $bb(R)$ 上的概率测度，其各阶矩有限，使上述首一多项式序列在 $L^2$ 中两两正交；此外 $P_n$ 恰有 $n$ 个互异实零点，相邻次数的零点严格交错。]

#proof[递推给出平方范数 $h_n = product_(k < n) beta_(k+1) > 0$，Favard 泛函在非零平方上严格为正，故矩序列的 Hankel 矩阵正定，由矩问题的解得到表示测度。零点结论由 $cal(L)(P_n q) = 0$（$op("deg") q < n$）与符号变化计数推出；取 $beta_1 < 0$ 时 $P_2 = X^2 + 1$ 无实零点，说明正性不可去。]

对偶结构同样可以纯代数地建立。首一逐次升次序列有唯一的对偶泛函序列 $(u_n)$，使 $u_n(P_m) = delta_(n m)$；若 $cal(L)(P_n) = 0$ 对一切 $n >= m$ 成立，则 $cal(L) = sum_(nu < m) cal(L)(P_nu) u_nu$。给定 $d$ 个泛函 $U_0, dots, U_(d-1)$，称 $(P_n)$ 为 $d$-正交的，若 $U_r(P_m P_n) = 0$ 对 $d n + r < m$ 成立而 $U_r(P_(d n + r) P_n) != 0$；这等价于把 $P_m P_n$ 换成 $X^m P_n$。系数提取泛函是单项式基的对偶序列，而 $P_(n+1) = X P_n - P_(n-d)$ 给出非平凡的 $d$-正交例子。

经典族是这些结构的具体化。物理学家 Hermite 多项式满足 $H_(n+2) = 2 X H_(n+1) - 2(n+1) H_n$、降阶公式 $H'_(n+1) = 2(n+1) H_n$、微分方程 $H''_n - 2 X H'_n + 2n H_n = 0$ 与奇偶性 $H_n(-X) = (-1)^n H_n(X)$，并有展开 $H_n(x) = sum_m (-1)^m frac(n!, m! (n - 2m)!) (2x)^(n-2m)$；其零点关于原点对称并随次数严格交错。Gegenbauer 多项式由 $(n+2) C_(n+2)^lambda = 2(n+1+lambda) X C_(n+1)^lambda - (n+2 lambda) C_n^lambda$ 定义，满足 $(1 - X^2) P'' - (2 lambda + 1) X P' + n(n + 2 lambda) P = 0$ 与导数移位 $(C_(n+1)^lambda)' = 2 lambda C_n^(lambda+1)$，在权 $(1 - t^2)^(lambda - 1/2)$ 下正交。广义 Laguerre 多项式 $L_n^(alpha) = sum_(k=0)^n (-1)^k binom(alpha + n, n - k) frac(X^k, k!)$ 满足 $X P'' + (alpha + 1 - X) P' + n P = 0$，当 $-1 < alpha$ 时有 $n$ 个互异正零点；它还具有 Bateman 生成函数与 Bessel 型的 Hankel–Laplace 积分表示。引入 Dunkl 算子 $T_mu p = p' + mu frac(p(X) - p(-X), X)$，它在偶多项式上退化为求导并交换奇偶部分；广义 Hermite 多项式满足 $T_mu H_(n+1)^mu = 2(n+1) H_n^mu$ 与 $(T_mu^2 - 2 X T_mu) H_n^mu = -2 gamma_n H_n^mu$，并在权 $abs(x)^(2 mu) e^(-x^2)$ 下正交。

#corollary[一致衰减界][设 $0 < lambda$，则存在只依赖于 $lambda$ 的常数 $C_lambda > 0$，使对一切 $n$ 与 $theta in [0, pi]$ 有
$ (sin theta)^lambda abs(frac(C_n^lambda (cos theta), C_n^lambda (1))) <= C_lambda (n + lambda)^(-lambda). $
]

这由生成函数 $sum_k C_k^lambda(x) t^k = (1 - 2 x t + t^2)^(-lambda)$ 与 Laplace 积分表示推出；参数 $1/2 < lambda$ 时还可得到加法定理与乘积公式，而 $lambda = 1$ 化为第二类 Chebyshev 多项式的情形。

离散方面，Hahn 多项式在格点 ${0, dots, N}$ 上关于权 $frac((xi + 1)_x, x!) frac((eta + 1)_(N-x), (N-x)!)$ 正交，并满足差分形式的 Rodrigues 公式与 Christoffel 变换；Krawtchouk、对偶 Hahn 与 Racah 多项式则满足相应的二阶差分方程与对偶三项递推。以 $N$ 次正交多项式的零点为节点的高斯求积对次数低于 $2N$ 的多项式精确，Christoffel 数严格为正。实多项式的非负 Chebyshev 锥对加法、非负数乘与乘法封闭，离散正交多项式在其中的正性由 Cohn–Kumar 锥定理与 Christoffel 核的下降归纳给出。

#proposition[Gasper 正性定理][设 $-1/2 <= beta$、$beta <= alpha$ 且 $alpha + beta + 2 <= delta$，则 Jacobi 多项式展开的 $(C, delta)$ 阶 Cesàro 核在 $[-1, 1] times [-1, 1]$ 上处处非负；临界端点 $beta = -1/2$ 的情形化归为一个端点多项式的非负性。]

#proof[端点处的 Christoffel–Darboux 闭式给出核在 $t = 1$ 处按 $(1+s)/2$ 的幂展开，临界阶由 Beta 积分提升为一般参数，再由 Koornwinder 的正乘积表示与关于阶数的单调性推广到整个参数锥。]

== 经典正交多项式：Jacobi 族及其特例

设 $K$ 为特征零的域，$alpha, beta in K$。

#definition[经典 Jacobi 多项式][
$ P_n^((alpha, beta))(X) = sum_(k=0)^n binom(alpha + n, k) binom(beta + n, n - k) lr((frac(X - 1, 2)))^(n - k) lr((frac(X + 1, 2)))^k . $
]

它满足反射对称 $P_n^((alpha, beta))(-X) = (-1)^n P_n^((beta, alpha))(X)$，次数不超过 $n$，且当 $k + n + alpha + beta + 1 != 0$ 对所有 $k < n$ 成立时次数恰为 $n$；首项系数以及按 $lr((X - 1)/2)$ 的幂展开由 Chu–Vandermonde 恒等式给出。导数与参数平移相容：
$ (P_n^((alpha, beta)))^((k)) = frac((n + alpha + beta + 1)_k, 2^k) P_(n - k)^((alpha + k, beta + k)) , $
其中 $(a)_k$ 为升 Pochhammer 记号。参数平移、乘以 $lr((X plus.minus 1)/2)$ 的公式以及三项递推在 $K[X]$ 中成立，只需相应分母非零；在边界 $alpha = -1$ 处，$P_(n + 1)^((-1, beta))$ 被 $X - 1$ 整除。

#theorem[Jacobi 微分方程][
$ (1 - X^2) y'' + (beta - alpha - (alpha + beta + 2) X) y' + n (n + alpha + beta + 1) y = 0 $
以 $P_n^((alpha, beta))$ 为解；若上述非共振条件成立，则它在次数不超过 $n$ 的多项式解中张成整个解空间。
]
#proof[对定义式逐项求导，用 Chu–Vandermonde 恒等式比较系数即得微分方程；把低次解按 $X^k$ 展开，递推关系在非共振条件下迫使 $k < n$ 的系数全为零。]

以下设 $alpha, beta in bb(R)$，$-1 < alpha$，$-1 < beta$，权函数 $w_(alpha, beta)(x) = (1 - x)^alpha (1 + x)^beta$。Rodrigues 公式 $w_(alpha, beta)(x) P_n^((alpha, beta))(x) = frac((-1)^n, 2^n n!) frac(dif^n, dif x^n) lr([(1 - x)^(alpha + n) (1 + x)^(beta + n)])$ 对任意实参数成立。

#theorem[正交性与范数][
对 $m != n$ 有
$ integral_(-1)^1 w_(alpha, beta)(x) P_m^((alpha, beta))(x) P_n^((alpha, beta))(x) dif x = 0 , $
而 $n$ 次平方范数有 Gamma 函数闭式；$alpha = beta = 0$ 时它化为 $2 / (2n + 1)$。
]
#proof[把微分方程写成自伴形式，对两个次数不同的解分部积分，边界项因端点指数为正而消失；范数公式由 Rodrigues 公式反复分部积分得到。]

#theorem[零点与交错][
$P_n^((alpha, beta))$ 在 $(-1, 1)$ 内恰有 $n$ 个单实根。将其递增排列为 $x_(1, n) < dots < x_(n, n)$，则
$ x_(k, n + 1) < x_(k, n) < x_(k + 1, n + 1) , $
且 $P_n^((alpha, beta))$ 在相邻零点之间严格变号；最大零点随 $n$ 严格递增并趋于 $1$，并满足 $1 - x_(n, n) <= 2 (alpha + 1) / (alpha + beta + 2n)$。
]
#proof[正交性说明次数低于 $n$ 的多项式不可能有 $n$ 个变号点，故零点恰为 $n$ 个且落在开区间内；相邻次数的多项式互素并满足交错条件，由此得到严格交错与符号交替；极端零点的界由端点归一化多项式的乘积分解与符号估计给出。]

#theorem[Gauss–Jacobi 求积][
以 $n$ 个零点为节点、以 Lagrange 基多项式的加权积分为权 $lambda_(j, n)$，则对每个次数小于 $2n$ 的实多项式 $p$，
$ integral_(-1)^1 w_(alpha, beta)(x) p(x) dif x = sum_(j=1)^n lambda_(j, n) p(x_(j, n)) , $
且所有权为正；次数低于 $n$ 的 Jacobi 多项式关于该离散测度仍然正交。
]
#proof[把 $p$ 除以节点多项式写成 $p = q P_n + r$，对 $q P_n$ 用正交性，对 $r$ 用 Lagrange 插值；权的正性来自它等于相应基多项式的加权平方范数。]

把两端点并入节点，得到 $(n + 2)$ 点 Gauss–Jacobi–Lobatto 公式，它对次数不超过 $2n + 1$ 的多项式精确，端点权有 Gamma 闭式，误差由最佳一致逼近控制。

#theorem[完备性][
归一化多项式 $p_n = P_n^((alpha, beta)) / norm(P_n^((alpha, beta)))$ 构成 $L^2(w_(alpha, beta) dif x)$ 的一组 Hilbert 基；若 $f$ 与所有 $P_n^((alpha, beta))$ 正交，则 $f$ 几乎处处为零。
]
#proof[指数权可积，故多项式在该 $L^2$ 中稠密；Gram–Schmidt 正交化保持多项式空间不变，于是得到正交归一基。]

对称情形 $alpha = beta = lambda - 1/2$ 给出 Gegenbauer 多项式，其完备性是上述结论的特例。Legendre 情形 $alpha = beta = 0$ 有 Rodrigues 公式 $2^n n! P_n(X) = frac(dif^n, dif X^n) (X^2 - 1)^n$、Bonnet 递推与端点值 $P_n(1) = 1$；在 $[-1, 1]$ 上有 Szegő 界 $abs(P_n(x)) <= 1$，Christoffel 常数为 $m^2 / 2$。归一化 Legendre 多项式的高阶导数按指标奇偶性展开，系数非负。Laguerre 多项式 $L_n(X) = sum_(k=0)^n (-1)^k binom(n, k) / k! X^k$ 满足 $X L_n'' + (1 - X) L_n' + n L_n = 0$ 与三项递推，其乘积可按线性化系数展开，Laplace 变换给出超几何闭式。

在有界区间 $(a, b)$ 上，Klibanov 基 $psi_n(theta) = P_n(theta) e^(theta - (a + b) / 2)$ 构成 $L^2(a, b)$ 的正交归一 Hilbert 基，其中 $P_n$ 由平移单项式在权 $e^(2 (theta - (a + b) / 2))$ 下正交化得到；导数矩阵 $S_(m, n) = integral_a^b psi_m(theta) psi_n'(theta) dif theta$ 为上三角且对角元为 $1$，故任意阶截断的行列式为 $1$。

界与渐近方面，Sonin 能量函数 $E(x) = P_n^((alpha, beta))(x)^2 + frac(1 - x^2, n (n + alpha + beta + 1)) ((P_n^((alpha, beta)))'(x))^2$ 的导数有显式符号，由此得到 Szegő 端点极大定理：当 $-1/2 <= op("max")(alpha, beta)$ 时 $abs(P_n^((alpha, beta))(x)) <= binom(op("max")(alpha, beta) + n, n)$，且在端点取到；阈值 $-1/2$ 是尖锐的。Chow–Gatteschi–Wong 的 Bernstein 型不等式给出内点导数界。在复平面上，外部 Darboux–Szegő 渐近把首一 Jacobi 多项式写成 Joukowsky 逆映射的幂与外因子的乘积，余项为 $O(n^(-1))$；Legendre 多项式的内点渐近余项为 $O(k^(-3/2))$。对称 Jacobi 多项式的 Fourier 变换由 Bessel 函数表示。连接公式、Schläfli 围道积分与终止超几何求和（Chu–Vandermonde、Pfaff–Saalschütz、Dougall）提供了统一的证明工具。

== 正交多项式的结构理论

设 $mu$ 为 $bb(R)$ 上的 Borel 测度。若每个单项式 $x mapsto x^n$ 都关于 $mu$ 可积，则称 $mu$ 具有有限矩。此时每个实多项式都属于 $L^2(mu)$，任意两个多项式的乘积可积，并且
$ chevron.l f, g chevron.r_mu = integral f(x) g(x) dif mu $
给出多项式空间上的内积；乘以固定多项式的运算关于它自伴。区间 $[-1, 1]$ 上的 Chebyshev 测度具有有限矩，而 $bb(R)$ 上的 Lebesgue 测度没有。

#definition[标准正交系与再生核][设 $P_0, P_1, dots$ 为实多项式序列。若每个 $P_n$ 属于 $L^2(mu)$ 且 $chevron.l P_m, P_n chevron.r_mu = delta_(m n)$，则称它为关于 $mu$ 的标准正交多项式系。对 $N >= 1$ 定义 Christoffel–Darboux 核与归一化测度
$ K_N(x, y) = sum_(k=0)^(N-1) P_k(x) P_k(y), quad dif nu_N = frac(K_N(x, x), N) dif mu. $
]

标准正交系在 $bb(R)$ 上线性无关，而次数两两不同的非零多项式族在任何无零因子的环上也线性无关。核 $K_N$ 具有再生性质：对 $k < N$ 有 $integral K_N(x, t) P_k(t) dif mu(t) = P_k(x)$，对 $k >= N$ 则积分为零。$nu_N$ 是概率测度，并且不改变 $mu$ 的支集。

#lemma[带状递推][设 $Q$ 为实多项式，$L$ 为非负整数。若对每个 $n$，$Q P_n$ 属于 $P_0, dots, P_(n+L)$ 的线性张成，则存在系数 $u(n, j)$ 使
$ Q P_n = sum_(j=-L)^L u(n, j) P_(n+j), $
其中负指标处的 $P_(n+j)$ 取零；这些系数唯一，且 $u(n, j) = u(n+j, -j) = chevron.l Q P_n, P_(n+j) chevron.r_mu$。]
#proof[乘以 $Q$ 关于内积对称，故矩阵元关于指标对称；把 $Q P_n$ 按前缀空间分解即得结论，唯一性由标准正交性给出。]

特别地，若 $P_n$ 的次数为 $n + d$，而 $Q$ 的次数不超过 $L$ 并保持每个前缀空间，则上述对称带状递推自动成立。与此平行，一阶 Darboux 算子 $A(f) = b f' - g f$ 的复合是二阶 Sturm–Liouville 算子 $cal(L) f = p f'' + q f' + r f$。若权函数 $W$ 满足 Pearson 方程 $(p W)' = q W$，则有 Lagrange–Green 恒等式
$ (p W (u' v - u v'))' = W (cal(L)(u) v - u cal(L)(v)). $
因此当带权 Wronskian 在区间两端消失时，对应不同特征值的特征函数在 $(a, b)$ 上关于 $W$ 正交。

#definition[圆周上的首一正交多项式][设 $mu$ 为单位圆周上的有限 Borel 测度，赋予 $bb(C)[X]$ 半双线性内积 $chevron.l f, g chevron.r_mu = integral f(z) overline(g(z)) dif mu$。当 $mu$ 的支集无限时，矩 Gram 矩阵 $G_n(i, j) = chevron.l X^j, X^i chevron.r_mu$ 正定可逆。令 $Phi_n = X^n - sum_(i<n) c_i X^i$，其中 $c$ 是方程组 $G_n c = b$ 的解；再定义 $n$ 阶反转 $p^{*,n} = sum_(k=0)^n overline(p_(n-k)) X^k$、$Phi_n^* = (Phi_n)^{*,n}$ 以及 Verblunsky 参数 $alpha_n = Phi_n(0)$。]

#theorem[Szegő 递推与零点定位][设 $mu$ 为单位圆周上支集无限的有限测度，$Phi_n$ 为其首一正交多项式。则
$ Phi_(n+1) = X Phi_n + alpha_(n+1) Phi_n^*, quad chevron.l Phi_(n+1), Phi_(n+1) chevron.r_mu = (1 - norm(alpha_(n+1))^2) chevron.l Phi_n, Phi_n chevron.r_mu, $
且 $norm(alpha_(n+1)) < 1$。此外 $Phi_n$ 的零点全部落在开单位圆盘内，而 $Phi_n^*$ 在闭单位圆盘上无零点。]
#proof[反转把正交条件对偶化，代入首一投影恒等式即得两个递推，范数递推给出参数的严格压缩性。逐次应用恒等式 $abs(Phi_(n+1)^*(z))^2 - abs(Phi_(n+1)(z))^2 = (1 - norm(alpha_(n+1))^2)(abs(Phi_n^*(z))^2 - norm(z)^2 abs(Phi_n(z))^2)$ 并在闭圆盘上估计，即得零点定位。]

#theorem[Verblunsky 定理][设 $(a_n)_(n in bb(N))$ 为开单位圆盘内的复数序列。由 $Phi_0 = 1$ 与 $Phi_(n+1) = X Phi_n - overline(a_n) Phi_n^*$ 生成的 Szegő 多项式列，恰为某个支集无限的圆周概率测度的首一正交多项式列，且该测度唯一；反之，支集无限的圆周概率测度由其 Verblunsky 参数唯一决定。]
#proof[取密度为 $rho_N^2 / abs(Phi_N^*(z))^2$ 的 Bernstein–Szegő 逼近测度，其矩随 $N$ 增大而稳定，极限由 Herglotz 构造给出；唯一性来自矩对测度的决定性。全零参数对应 Haar 测度。]

在实直线一侧，设 $x_k$ 为无限单射节点集，$w_k > 0$ 且各阶绝对矩可和。泛函 $p mapsto sum_k w_k p(x_k)$ 严格正定，故其 Hankel 矩阵的各阶顺序主子式为正；正交多项式于是完全分裂、根皆为单实根并与节点交错，节点有界时根落在其凸包内部。Markov 单调性定理进一步断言：若两个严格正权 $w_1, w_2$ 的比值 $w_2 / w_1$ 沿节点严格单调，则两组正交多项式的对应零点之间有严格的单调比较，其方向由比值的单调方向决定。

零点还具有静电解释。对首一节点多项式 $f = product_k (X - x_k)$，在每个单根处有
$ frac(f''(x_j), 2 f'(x_j)) = sum_(k != j) frac(1, x_j - x_k). $
因此 Jacobi 多项式的零点恰好是能量
$ -sum_(i<j) log abs(x_i - x_j) - p sum_i log abs(1 - x_i) - q sum_i log abs(1 + x_i) $
在严格递增构型空间上的极小点，其中 $p, q > 0$ 时该能量严格凸；Hermite 零点则由平衡条件 $sum_(k != j) frac(1, x_j - x_k) = x_j$ 刻画。

各族都落入上述框架并带有各自的精细恒等式。Meixner 多项式关于负二项权离散正交，并满足三项递推与生成函数；Meixner–Pollaczek 多项式关于权 $e^((2 phi - pi) x) abs(Gamma(lambda + i x))^2$ 连续正交，其根在 $lambda > 0$ 时全为实单根。Romanovski 多项式满足 $(1 + X^2) R'' + (2 beta X + alpha) R' - n(n + 2 beta - 1) R = 0$，且只对有限多个次数关于权 $(1 + x^2)^(beta-1) e^(alpha arctan x)$ 正交。经典 Hermite、Laguerre、Jacobi 的首一归一化满足结构关系与三项递推，para-Jacobi 多项式则由两个 Jacobi 基表示并满足导数的参数移位。二元 Hermite 多项式满足热方程 $partial_y H_n = partial_(x x) H_n$ 与抛物齐次性 $H_n(c x, c^2 y) = c^n H_n(x, y)$，高斯矩由
$ integral xi^n e^(-alpha (xi - x)^2) dif xi = sqrt(frac(pi, alpha)) H_n(x, frac(1, 4 alpha)) $
给出。多重正交方面，I 型与 II 型在次数界相容时双正交，而矩的满秩条件刻画正规性。

#corollary[Legendre 再生导数核][设 $P_m$ 为经典 Legendre 多项式，$K_l = sum_(m=0)^l (2m+1) P_m'(0) P_m$。则对任意次数不超过 $l$ 的实多项式 $Q$，
$ frac(1, 2) integral_(-1)^1 Q(r) K_l(r) dif r = Q'(0). $
]
#proof[按 Legendre 基展开 $Q$，由正交性只需验证单项式情形，而奇次数 Legendre 多项式在原点的导数有显式闭式。]

Legendre 乘积的线性化系数由三重积分给出，Fejér 型部分和 $sum_(k=0)^n P_k(x)$ 在 $[-1, 1]$ 上非负；圆周上 Szegő 类的相对熵在开圆盘内非负，并沿非切向几乎处处趋于零。

== Askey–Wilson 多项式与二元正交多项式系

设 $K$ 为特征零的域，固定 $r in K$ 表示 $q^(1/2)$，即 $q = r^2$。记
$alpha(r) = (r + r^(-1)) / 2$，$gamma_k(r) = (r^k - r^(-k)) / (r - r^(-1))$，$delta_k(r) = (r^k + r^(-k)) / 2$，
并以 $x(z) = (z + z^(-1)) / 2$ 记 Joukowsky 坐标。

#definition[Askey–Wilson 差分算子与平均算子][
设 $r != 0$ 且 $r^2 != 1$。在 $K[X]$ 上以第一类与第二类 Chebyshev 多项式 $T_n$、$U_n$ 定义线性算子 $D_q$ 与 $S_q$：
$ D_q T_0 = 0, quad D_q T_(n+1) = gamma_(n+1)(r) U_n, quad S_q T_n = delta_n(r) T_n. $
在 Joukowsky 坐标下，
$ (S_q f)(x(z)) = (f(x(r z)) + f(x(r^(-1) z))) / 2, $
而 $D_q$ 是同两点的差商。又 $T_n(x(z)) = delta_n(z)$，且 $(z - z^(-1)) U_n(x(z)) = z^(n+1) - z^(-(n+1))$。
]

令 $U_1 = (alpha(r)^2 - 1) X$，$U_2 = (alpha(r)^2 - 1)(X^2 - 1)$。这两个算子满足乘法法则
$ D_q(f g) = D_q(f) S_q(g) + S_q(f) D_q(g), quad S_q(f g) = U_2 D_q(f) D_q(g) + S_q(f) S_q(g), $
以及二阶恒等式
$ S_q^2 f = alpha(r) U_2 D_q^2 f + U_1 S_q D_q f + f, quad D_q S_q f = alpha(r) S_q D_q f + U_1 D_q^2 f. $
若对一切 $m >= 1$ 有 $gamma_m(r) != 0$，则 $D_q$ 使非零多项式的次数严格下降，其核恰为常数多项式；而多项式由它在余有限多个 $z$ 处的 Laurent 取值唯一确定。参数函数 $alpha$、$gamma_k$、$delta_k$ 自身满足双曲恒等式 $delta_k^2 - (alpha^2 - 1) gamma_k^2 = 1$ 与加法公式 $gamma_(m+k) = gamma_m delta_k + delta_m gamma_k$。

#theorem[特征多项式与三项递推][
令 $phi_k(x; a, q) = product_(j=0)^(k-1) (1 - 2 a q^j x + a^2 q^(2j))$，并以它为基由终止的平衡超几何展开定义四参数 Askey–Wilson 多项式 $p_n(x; a, b, c, d | q)$ 及其首一归一化。每个五元组 $A = (A_0, A_1, A_2, A_3, A_4)$ 给出次数分别不超过 $2$ 与 $1$ 的多项式 $f_A$、$g_A$，从而定义 $L_A = f_A D_q^2 + g_A S_q D_q$。则
$ L_A p_n = mu_n(A) p_n, quad mu_n(A) = frac(4 q, (1 - q)^2) (1 - q^(-n)) (A_0 - A_4 q^(n-1)), $
且 $D_q$ 与 $L_A$ 满足一阶交织关系 $D_q L_A = q^(-1) L_(A^(1)) D_q + mu_1(A) D_q$，其中 $A^(1)$ 是把 $A_i$ 换成 $r^i A_i$ 的参数平移，迭代形式相同。在非共振条件 $q^m != 1$、$A_0 != A_4 q^m$ 下特征值两两不同，此时首一的 $n$ 次特征多项式存在且唯一，并满足系数显式的三项递推；算子还满足三次的 Askey–Wilson 关系。
]

#theorem[二阶特征刻画][
设 $K$ 代数闭，$P_n$ 是次数为 $n$ 的多项式族，并且是某个二阶算子 $f D_q^2 + g S_q D_q + h$ 的特征多项式，特征值两两不同。若相应的五元组不退化且非共振，则 $P_n$ 与某个五元组的首一特征多项式相差非零常数倍；该五元组或分解为四个根 $a, b, c, d$（此时得到四参数 Askey–Wilson 族），或退化为连续 $q$-Hermite 族。
]

在 $abs(a), abs(b), abs(c), abs(d) < 1$ 且 $0 < q < 1$ 时，由无穷 $q$-Pochhammer 乘积给出的三角权 $w(cos theta; a, b, c, d | q)$ 使 $p_n$ 两两正交，并可写出显式的平方范数公式。以势函数
$cal(A)(z) = frac((1 - a z)(1 - b z)(1 - c z)(1 - d z), (1 - z^2)(1 - q z^2))$
写出的二阶差分算子同样以 $p_n$ 为特征多项式，特征值为 $(q^(-n) - 1)(1 - a b c d q^(n-1))$；半步差分算子则把 $p_(n+1)$ 降次为参数平移后的 $p_n$。上述刻画包含 Chebyshev 的 $T_n$、$U_n$ 以及 Al–Salam–Chihara 等子族。

#definition[二元首一正交多项式系][
设 $Omega subset.eq bb(R) times bb(R)$ 可测，$W$ 非负且各阶矩有限，定义
$ chevron.l p, q chevron.r_W = integral_Omega p(z) q(z) W(z) dif z. $
一族多项式 $P_(n,k)$（$0 <= k <= n$）称为首一的，若 $P_(0,0) = 1$ 且 $P_(n+1,k) - x_0^(n+1-k) x_1^k$ 的总次数不超过 $n$；若 $m != n$ 时 $chevron.l P_(m,i), P_(n,j) chevron.r_W = 0$，则称它关于 $W$ 正交，并记 Gram 矩阵 $G_n = (chevron.l P_(n,i), P_(n,j) chevron.r_W)$。
]

#theorem[存在性、唯一性与三项递推][
每个二元权都存在首一正交多项式系，且在给定权下它连同 Gram 矩阵序列唯一。每个 $G_n$ 可逆，$P_(n,i)$ 与所有总次数小于 $n$ 的多项式正交，而次数不超过 $d$ 的多项式由 $P_(m,k)$（$m <= d$）线性张成。以 $L_(n,k)$ 记坐标平移矩阵，则
$ x_k P_n = L_(n,k) P_(n+1) + D_(n,k) P_n + C_(n,k) P_(n-1), $
其中 $D_(n,k) = chevron.l x_k P_n, P_n chevron.r G_n^(-1)$，$C_(n+1,k) = G_(n+1) L_(n,k)^T G_n^(-1)$；这些系数矩阵由递推唯一确定，且 $C_(n+1,k)$ 列满秩。
]

标准单项式族 $x_0^(n-k) x_1^k$ 本身是首一的，其成员总次数恰为 $n$ 且线性无关；单位正方形上的常值权是一个典型的二元权，而恒为零的权不是二元权。

若把权改为 $W^* = (a x + b y) W$，两个正交多项式系由短关系
$P_(n+1) = P^*_(n+1) + M_(n+1) P^*_n$ 与
$(a x + b y) P^*_n = (a L_(n,1) + b L_(n,2)) P_(n+1) + N_n P_n$
连接，其中 $M_(n+1) = G_(n+1)(a L_(n,1)^T + b L_(n,2)^T)(G^*_n)^(-1)$ 列满秩，$N_n = G^*_n G_n^(-1)$ 可逆。在关于两个坐标对称的区域上，奇函数在对称区域上的积分为零，而偶函数关于二次变换 $(x, y) -> (x^2, y^2)$ 的积分可折合到非负象限：对偶权 $W$ 有
$ integral_Omega f(x^2, y^2) W(x, y) dif x dif y = 4 integral_(Omega^*) f(q) W^((0,0))(q) dif q. $

#corollary[生成函数与反对角恒等式][
在任意交换环上，第一类 Chebyshev 多项式满足
$ (T_(r+1)(alpha) - beta T_r(alpha)) - (T_(r+1)(beta) - alpha T_r(beta)) = 2 (alpha - beta) sum_(n+p=r) T_n(alpha) T_p(beta). $
在复数情形，
$ sum_(n=0)^infinity T_n(alpha) w^n = frac(1 - alpha w, w^2 - 2 alpha w + 1) $
在两根 $alpha plus.minus i sqrt(1 - alpha^2)$ 的共同收敛圆盘内成立，二元乘积生成函数为相应的两个因子的乘积。
]

== 多指标正交多项式、矩投影与抛物双角形上的乘积公式

两扇多指标 $D=(d^I,d^{II})$ 记录 I 型与 II 型扇区中有限个非负整数种子次数。对有限集 $S$ 记 $ell_S=sum_(d in S)d-abs(S)(abs(S)-1)/2$，并令 $ell_D=ell_(d^I)+ell_(d^{II})+abs(d^I)abs(d^{II})$。非空正多指标满足 $ell_D>=1$；删去 $d$ 时有 $ell_(S without {d})+d=ell_S+abs(S)-1$，把 $d$ 换成更小的 $epsilon$ 则使 $ell_S$ 严格下降。扭曲导数 $p mapsto p+p'$ 是算子 $e^(-t)(d/(d t))e^t$ 在多项式上的对应，仿射幂扭曲导数 $cal(D)_(s,c,a)^k$ 满足 $ (d/(d t))^k((s t+c)^a p(t))=(s t+c)^(a-k)(cal(D)_(s,c,a)^k p)(t) $。两者都不提高次数，并按二项式 Leibniz 公式展开。

#definition[清除的 Wronskian 子式][设 $R$ 为交换环，$r_1,dots,r_N$ 为多项式，$j_1,dots,j_N$ 为求导阶数。清除的 Wronskian 子式是把函数 $(s x+c)^a r_k(x)$ 的解析 Wronskian 子式乘以 $(s x+c)^(M N-a N)$ 后得到的多项式，它按单射多重指标 $u_t<=j_t$ 的 Leibniz 展开求和定义。]

#theorem[清除子式的求值与次数界][若 $s eta+c>0$，则上述多项式在 $eta$ 处的值等于解析 Wronskian 子式乘以 $(s eta+c)^(M N-a N)$；若 $j$ 单射且 $j_t<M+N$，则其次数不超过 $M N+sum_k op("deg") r_k-sum_t j_t$。对指数扭曲的情形，行列式 $op("det")((1+(d)/(d t))^(i_t) q_k)$ 的次数不超过 $sum_k op("deg") q_k-sum_t i_t$。]

#proof[把 Leibniz 展开代入子式并逐项比较 $(s x+c)$ 的指数即得求值恒等式；次数界由每行求导使次数减少 $i_t$、而清除因子只补回 $M N$ 次得到。]

沿前 $M$ 列与后 $N$ 列的分块 Laplace 展开以及末列展开，把这些行列式化为清除子式之和，是下列两类构造的共同基础。在 Pöschl–Teller 势 $U(x)=g(g-1)/sin^2 x+h(h-1)/cos^2 x-(g+h)^2$（$0<x<pi/2$）中，基态 $phi_0=(sin x)^g(cos x)^h$ 的本征函数为 $phi_n=phi_0 P_n^{(g-1/2,h-1/2)}(cos 2x)$。以 I、II 型虚态种子构造分母多项式 $Xi_D$，形变势 $U_D=U-2(log abs(W(tilde(phi)_D)))''$ 与原势等谱，多指标 Jacobi 多项式无条件满足清除后的 Fuchs 型本征方程。对谐振子，取偶分拆 $lambda$（各部分成对相等），种子次数 $k_j=lambda_j+j$，分母多项式 $H_lambda$ 为物理 Hermite 多项式的 Wronskian。例外 Hermite 多项式 $H_(lambda,n)$ 满足清除微分方程 $H_lambda P''-2(X H_lambda+H_lambda')P'+(H_lambda''+2X H_lambda'+(2m-2r)H_lambda)P=0$，并在权 $e^(-x^2)/H_lambda(x)^2$ 下正交，只要 $H_lambda$ 无实根；对二部分偶分拆 $[a,a]$，恒有 $H_([a,a])(x)>=2^(a+1)a!$，故该条件自动成立。

#theorem[正交投影与矩][设 $s subset bb(R)$，$w$ 为权，$lr(\{p_j\}_(j>=0))$ 为 $s$ 上关于 $w$ 的标准正交多项式系。对满足 $Psi^2/w$ 可积的 $Psi$，记 $c_j=integral_s p_j Psi$，则 Bessel 不等式 $sum_j c_j^2<=integral_s Psi^2/w$ 成立，故 $c_j->0$；若 $integral_s e^(a abs(x))w(x)dif x<infinity$，则等号成立。若 $Psi=Q w$ 且 $op("deg")Q<=d$，则 $j>d$ 时 $c_j=0$，此时各阶矩由低阶矩递推确定。]

首一正交多项式系经 $h_j^(-1/2)$ 归一化即得标准正交系，并满足三项递推。记矩 $m_k=integral_s x^k w(x)dif x$，Hankel 矩阵 $H_i^{(j)}=(m_(i+r+c))_(0<=r,c<j)$，$Delta_i^{(j)}=op("det")H_i^{(j)}$。Heine 公式表明加边 Hankel 行列式等于 $Delta_0^{(j)}P_j(x)$，且 $Delta_0^{(j+1)}=Delta_0^{(j)}h_j$；当 $s subset (0,infinity)$ 且 $w>=0$ 时各阶 $Delta_1^{(j)}$ 严格为正。把投影系数按矩方程矩阵展开，其行列式为零刻画量子化条件：若 $c_N,dots,c_(N+m_s)$ 全为零，则 $(m_s+1)$ 阶矩方程行列式为零；对 $2times 2$ 的多项式环情形，该行列式被准精确可解多项式整除。

Laguerre 部分。设 $alpha>-1$，$w_alpha(t)=t^alpha e^(-t)$，$ell_k^{(alpha)}=sqrt(k!/Gamma(k+alpha+1))L_k^{(alpha)}$。则 $lr(\{ell_k^{(alpha)}\})$ 是 $L^2((0,infinity),w_alpha)$ 的一组完备标准正交基，且 $(d/(d t))^r ell_k^{(alpha)}=(-1)^r sqrt(k!/(k-r)!) ell_(k-r)^(alpha+r)$。令 $phi_k^{(alpha)}(t)=ell_k^{(alpha)}(t)t^(alpha/2)e^(-t/2)$，则 $phi_m^{(beta)}$ 满足 $(t phi')'+(nu/4-t/4-beta^2/(4t))phi=0$，其中 $nu=4m+2beta+2$。小自变量估计用到 Wendel 型界 $m^beta<=Gamma(m+beta+1)/m!$；大自变量估计基于 Sonine–Hankel 积分表示与 Hille–Hardy 双线性生成公式，并辅以 Bessel 函数 $J_1$ 的最佳包络 $abs(sqrt(z)J_1(z))<825031/1000000$（$z>=0$）。

#theorem[Muckenhoupt 一致界][设 $beta>=0$。存在只依赖于 $beta$ 的常数 $C$，使对一切 $m$ 与 $t>0$ 有 $abs(phi_m^{(beta)}(t))<=C(t nu)^(beta/2)$，特别地 $abs(phi_m^{(beta)}(t))<=C$；在 $t<=R/nu$ 的范围内常数可显式取为 $I_0(2 sqrt(R))/Gamma(beta+1)$。]

#proof[在 $[0,nu/2]$ 上用级数展开与 Sturm–Liouville 能量论证，在 $[nu/2,infinity)$ 上用 Hille–Hardy 公式给出的对角大自变量界，两端在 $nu/2$ 处拼接。条件 $beta>=0$ 是尖锐的，$beta=-1/2$ 时零次函数在原点附近无界。]

Laguerre 变换 $c_n^nu=integral_0^infinity x^nu e^(-x)L_n^{(nu)}(x)f(x)dif x$ 对多项式与 $x mapsto e^(s x)$（$op("Re")s<1$）收敛，并在有限 Laguerre 展开上由 $n!/Gamma(nu+n+1)$ 精确反演；相应的生成函数为 $sum_(n>=0)L_n^{(nu)}(x)t^n=(1-t)^(-(nu+1))exp(-x t/(1-t))$。

抛物双角形 $Pi=lr(\{x in bb(R)^2 | x_1^2<=x_2<=1\})$ 带权 $(1-x_2)^a(x_2-x_1^2)^(b-1/2)$。Koornwinder 基 $P_(k,n)^(a,b)$ 由 Jacobi 多项式给出，其平方范数有显式表达式，由此得到 $n$ 次再生核、部分和核与 Cesàro $(C,delta)$ 核。四个变量 $(r,psi_1,psi_2,psi_3)$ 的乘积映射把 $Pi$ 映入自身；当 $0<=b<=a$ 时相应的乘积测度是概率测度，由此定义广义平移。

#theorem[乘积公式与 Cesàro 求和][设 $0<=b<=a$，$k<=n$，$x,y in Pi$，则 $P_(k,n)^(a,b)(x)P_(k,n)^(a,b)(y)$ 等于 $P_(k,n)^(a,b)$ 在乘积映射下的像点处关于乘积测度的积分。广义平移在 $L^p$ 上是压缩，卷积满足 Young 不等式；若 $delta>0$，则 Cesàro $(C,delta)$ 平均对二元多项式一致收敛；当 $delta>a+b+3/2$ 时角点 Cesàro 核的 $L^1$ 范数一致有界，而 $delta>=a+2b+4$ 时核非负。]

#proof[先在球面上对调和 Gegenbauer 多项式作旋转平均，得到半整数参数 $b=p/2-1$、$a=r/2-1$（$4<=p<r$）的径向–极角乘积公式，再用径向–极角矩与球面平均的匹配把参数延拓到实数 $0<=b<=a$；角点核的 $L^1$ 界由其单变量 Jacobi 积分表示与推前密度控制得到。]

条件 $b<=a$ 是尖锐的：$a=0$、$b=1$ 时不存在实现乘积公式的概率测度。
#context metadata(counter(page).get().first()) <pages>
