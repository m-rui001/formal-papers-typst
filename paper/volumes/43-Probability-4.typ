#import "/paper/lib/preamble.typ": *
#let unit-label = "概率论"
#set document(title: "概率论（4/4）——Probability", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[概率论（4/4）]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Probability]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[42 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 随机过程的连续性修正、可选 $sigma$-代数与投影极限

#definition[Kolmogorov 条件与 Hölder 正则性][
  设 $(Omega, cal(F), P)$ 为概率空间，$E$ 为度量空间，$T$ 为度量空间的子集。称过程 $X : T -> Omega -> E$ 满足指数为 $(p, q)$、常数为 $M$ 的 Kolmogorov 条件，若 $p > 0$、$q > 1$、$M >= 0$，且
  $ integral norm(X_t - X_s)^p dif P <= M d(s, t)^q $
  对一切 $s, t in T$ 成立；只要求上述估计对几乎处处的参数成立时，得到它的几乎处处形式。设 $gamma > 0$。称 $f : T -> E$ 在 $S subset.eq T$ 上 $gamma$-Hölder 连续，若存在 $C >= 0$ 使 $norm(f(s) - f(t)) <= C d(s, t)^gamma$ 对一切 $s, t in S$ 成立；若每个 $t in T$ 都有邻域 $U$ 使 $f$ 在 $U$ 上 $gamma$-Hölder 连续，则称 $f$ 局部 $gamma$-Hölder 连续。
]

这两种正则性对集合包含与指数都向下封闭，局部 $gamma$-Hölder 的映射在紧集上 $gamma$-Hölder，在 $bb(R)_(>= 0)$ 上等价于在每个 $[0, N]$ 上成立。$t |-> t^2$ 局部 $1$-Hölder 而非全局，$(0, infinity)$ 的特征函数不是局部 $1/2$-Hölder 的。

连续性定理的标准工具是二进骨架。对 $a < b$，令 $D_n([a, b])$ 为第 $n$ 层二进点 $a + k 2^(-n) (b - a)$ 组成的集合，并令 $D([a, b]) = union.big_(n in bb(N)) D_n([a, b])$；它可数且在 $[a, b]$ 中稠密。

#lemma[二进链式估计][
  设 $a < b$，$f : [a, b] -> E$。若存在 $C_0 >= 0$ 与 $n_0$，使对一切 $n >= n_0$ 及第 $n$ 层相邻二进点 $t_(n, k)$、$t_(n, k+1)$ 有
  $ norm(f(t_(n, k+1)) - f(t_(n, k))) <= C_0 2^(-n gamma), $
  则 $f$ 在 $D([a, b])$ 上 $gamma$-Hölder 连续。
]

另一条路线是 Garsia–Rodemich–Rumsey 不等式：设 $Psi$ 与 $p$ 在 $[0, infinity)$ 上连续严格递增且在 $0$ 处为零，$Psi -> infinity$，不要求 $Psi$ 凸。若连续轨道 $phi$ 满足
$ integral.double_([a, b]^2) Psi(norm(phi(t) - phi(s)) / p(abs(t - s))) dif s dif t <= B, $
则当 $p$ 在 $(0, infinity)$ 上可微时，
$ norm(phi(t) - phi(s)) <= integral_0^(abs(t - s)) Psi^(-1)(4 B / u^2) p'(u) dif u. $
取 $Psi(x) = x^q$、$p(u) = u^gamma$ 即回到幂函数形式，此时要求 $q > 2 / gamma$；临界情形 $q <= 2 / gamma$ 下右端积分发散。

#theorem[Kolmogorov–Chentsov 连续性定理][
  设 $E$ 为完备度量空间，过程 $X$ 在紧区间 $[a, b]$ 上满足指数为 $(p, q)$ 的 Kolmogorov 条件。则 $X$ 有修正 $Y$，其样本轨道在 $[a, b]$ 上处处连续，并且对每个 $0 < gamma < (q - 1) / p$ 都是 $gamma$-Hölder 连续的；这样的连续修正在不可区分的意义下唯一。当 $E$ 可分时，$Y$ 的各坐标映射可测。
]
#proof[
  第 $n$ 层相邻增量超过阈值 $2^(-n gamma)$ 的概率可和，由 Borel–Cantelli 引理，几乎每条轨道从某层起满足链式估计的假设，因而在二进骨架上一致 Hölder，再由稠密性延拓到整个区间；唯一性来自稠密可数集上几乎处处相等。
]

同一论证适用于 $bb(R)$ 的任意有界子集 $T$：$T$ 上的 Hölder 映射唯一延拓到 $overline(T)$，即得可测的连续修正。在 $d$ 维立方体上把条件加强为 $q > d$，Hölder 指数的范围变为 $0 < gamma < (q - d) / p$；在 $bb(R)^d$ 与 $bb(R)_(>= 0)$ 上拼接各紧集上的修正，得到整体连续且局部 Hölder 的修正。有界性不可省去：$t |-> t^2$ 在整个 $bb(R)$ 上不是 Hölder 的。

下面转向过程的构造。设 $(alpha_i)_(i in I)$ 为可测空间族，对每个有限子集 $J subset.eq I$ 给定 $product_(j in J) alpha_j$ 上的有限测度 $P_J$；若 $J subset.eq K$ 时 $P_J$ 是 $P_K$ 沿坐标限制的像，则称 $(P_J)$ 为投影测度族。柱集生成的环上的内容量由 $P_J$ 给出；在标准 Borel 坐标空间上，或在边缘测度对闭紧集内正则时，它可数可加。

#theorem[Kolmogorov 投影延拓定理][
  设 $(alpha_i)_(i in I)$ 为标准 Borel 空间，$(P_J)$ 为有限测度的投影测度族。则在乘积空间 $product_(i in I) alpha_i$ 上存在唯一测度 $mu$，使对每个有限集 $J subset.eq I$，$mu$ 沿坐标限制的像恰为 $P_J$。
]
#proof[
  柱内容量在柱集半环上可数可加，由 Carathéodory 延拓定理得到 $mu$；投影性保证相容性，柱集生成的 $sigma$-代数上的唯一性由 $pi$-$lambda$ 论证给出。
]

投影极限沿坐标嵌入与子集限制具有函子性。

称 $K : T times T -> bb(R)$ 为协方差核，若每个有限 Gram 矩阵都半正定；此时 $K$ 对称、对角元非负，并满足 $abs(K(s, t))^2 <= K(s, s) K(t, t)$。

#theorem[典范高斯过程][
  设 $m : T -> bb(R)$，$K$ 为 $T$ 上的协方差核。则在路径空间 $T -> bb(R)$ 上存在测度 $mu_(m, K)$，使坐标过程 $(t, omega) |-> omega(t)$ 是均值为 $m$、协方差为 $K$ 的高斯过程；反之，概率空间上可测的高斯过程的路径空间分布由其均值与协方差唯一确定。
]
#proof[
  各有限维高斯边缘构成投影测度族，应用投影延拓定理即可；边缘分布由均值向量与协方差矩阵唯一确定。
]

取 $T = bb(R)_(>= 0)$、$m = 0$、$K(s, t) = op("min")(s, t)$，便得到预布朗运动的坐标分布。预布朗运动 $B$ 的增量 $p$ 阶绝对矩满足
$ integral abs(B_t - B_s)^p dif P = m_p d(s, t)^(p / 2), quad m_p = 2^(p / 2) Gamma((p + 1) / 2) / sqrt(pi), $
于是 Kolmogorov 条件对每个 $p > 0$ 成立，由连续性定理，每个预布朗运动都有处处连续、局部 $gamma$-Hölder（$gamma < 1/2$）的布朗运动修正。带噪声方差 $tau$ 的观测下，条件均值 $m(z) + frac(K(z, x), K(x, x) + tau) (y - m(x))$ 与条件协方差 $K(w, z) - frac(K(w, x) K(x, z), K(x, x) + tau)$ 仍给出路径空间上的高斯后验核，依次更新与批量矩阵公式一致。

最后考虑滤子 $cal(F) = (cal(F)_t)_(t in bb(R)_(>= 0))$。停时射线 $sigma$-代数由一切停时 $tau$ 的闭上射线 $lr(\{ (t, omega) | tau(omega) <= t \})$ 生成；过程对该 $sigma$-代数可测时称为可选的，对可料 $sigma$-代数可测时称为可料的。

#theorem[可选–可料–渐进层次][
  设滤子右连续。则可料 $sigma$-代数含于停时射线 $sigma$-代数，后者与可选 $sigma$-代数相同并含于渐进 $sigma$-代数，停时的随机区间与图像都是可选集。在离散时间 $bb(N)$ 上可选 $sigma$-代数与渐进 $sigma$-代数相同，过程可选当且仅当适应。若 $X$ 是强适应的右连续有左极限过程，则 $X$ 及其左极限过程强可选，跳过程 $Delta X_t = X_t - X_(t-)$ 也强可选。
]
#proof[
  各包含关系通过检验生成元得到：停时射线的指标过程强可选，可料集可由停时射线逼近，可选集在每个有限时段上逐步可测。右连续性保证用振荡停时序列把可选集写成随机区间的可数并；右连续有左极限的轨道在紧时段内的大跳只有有限多个，不连续点至多可数。
]

== 随机 Wishart 矩阵的游走展开与渐近计数

设 $R$ 与 $C$ 分别为行标签集与列标签集。长度为 $2p$ 的二部闭游走由行标签 $r_0, dots, r_(p-1) in R$ 与列标签 $c_0, dots, c_(p-1) in C$ 给出：它依次经过 $c_0, r_0, c_1, r_1, dots, c_(p-1), r_(p-1)$ 再回到 $c_0$，共走出 $2p$ 条有向边。

#definition[二部闭游走与边重数][二部闭游走的第 $t$ 条偶步边为 $(r_t, c_t)$，第 $t$ 条奇步边为 $(r_t, c_(t+1))$，指标按模 $p$ 计算。边 $e in R times C$ 在游走 $w$ 中的重数 $M_w(e)$ 是它作为偶步边与作为奇步边出现的次数之和，故 $sum_e M_w(e) = 2p$。游走的顶点集与边集分别是它实际访问的顶点与边所成的有限集。]

对 $E subset R times C$，以 $G(E)$ 记以 $R$ 与 $C$ 的不交并为顶点集、以 $E$ 为边集的二部图。

#lemma[桥的偶次穿越][设闭游走 $w$ 的边集含于 $E$，且 $e_0$ 是 $G(E)$ 的桥，则 $M_w(e_0)$ 为偶数，并且 $w$ 在两个方向上经过 $e_0$ 的次数相等。]

#proof[删去桥 $e_0$ 把 $G(E)$ 分成两个连通分支，闭游走每次从一支进入另一支后都必须原路返回，因此穿越次数为偶数，且两个方向的次数相同。]

将闭游走族按共享边的关系分解为边连通分支，并记 $V_S$、$E_S$、$M_S(e)$ 为分支 $S$ 的顶点并、边并与总重数。欧拉示性数给出 $abs(V_S) <= sum_(i in S) p_i + 1$；当分支至少含两条游走且每条边的总重数不小于 $2$ 时，这改进为 $abs(V_S) <= sum_(i in S) p_i$，并且超额重数满足 $sum_(e in E_S) max(M_S(e) - 4, 0) <= 2 (sum_(i in S) p_i - abs(V_S))$。取到等号 $abs(V_S) = p_i + p_j$ 的二元分支恰分两类：并图为树且只共享一条边的树对，以及共享一个长度为 $2r$（$2 <= r <= min(p_i, p_j)$）的简单圈的单圈对。

接下来是代数框架。设 $bb(F)$ 为 $bb(R)$、$bb(C)$ 或四元数代数 $bb(H)$，其实维数 $beta in {1, 2, 4}$，并取标准实正交基 $e_0, dots, e_(beta-1)$。实部泛函 $"Re" x = chevron.l 1, x chevron.r$ 满足 $abs("Re" x) <= norm(x)$、$"Re"(x y) = "Re"(y x)$ 与 $x^* x = norm(x)^2$。于是对 $bb(F)$ 上的矩阵 $B$，$"Re" op("tr")((B^* B)^p)$ 可按长度为 $2p$ 的二部闭游走展开：每条游走贡献其各步矩阵元（偶步取共轭）之有序乘积的实部，而有序乘积中相邻的一对 $z^*, z$ 化为实数 $norm(z)^2$。沿一条 $2r$-圈，任意共轭选择模式下的交替基乘积的期望都等于同一个圈权

$ psi_beta(rho; r) = sum_sigma lr(( (1/beta) sum_u chi_sigma(u) rho_u ))^(2r), $

其中 $chi_sigma(u) = (-1)^(sum_j sigma_j u_j)$ 由二进制数字配对给出。反向遍历该圈不改变其值；在各向同性情形 $rho_u = c$ 下，$psi_beta(rho; r) = c^(2r)$。

#definition[Narayana 游走权][对 $mu, nu in bb(R)$ 与 $1 <= m <= p$，令 $ W_(p,m)(mu, nu) = (m/p) sum_(a=0)^(p-m) binom(p, a) binom(p, p-m-a) nu^a mu^(p-m-a) $；其余情形规定为 $0$。]

设 $G_R(z)$ 与 $G_C(z)$ 分别为行根、列根平面二部树的生成级数，则 Marchenko–Pastur 的 Catalan 级数 $H_(mu,nu)(z) = z G_R(z) G_C(z)$ 是方程 $H = z (1 + nu H)(1 + mu H)$ 的唯一不动点解，且 $G_R = 1 + nu H$、$G_C = 1 + mu H$。Lagrange–Bürmann 反演给出 $lr([ z^p ]) H_(mu,nu)^m = W_(p,m)(mu,nu)$。当参数取自然数 $M, N$ 时，$W_(p,r)(M,N)$ 恰为 $r$ 棵行根树与 $r$ 棵列根树、总边数为 $p - r$ 的有序森林的数目。固定一个单射的 $2r$-圈 $c$，其上长度为 $2p$ 的首圈游走与“模 $p$ 的起始指标加一个附着在圈上的平面树森林（新标签两两不同且不落在圈上）”一一对应，由此得到按顶点池计数的下降阶乘公式。

#theorem[半圆正弦谐波][对 $mu, nu >= 0$ 与 $p, m >= 1$，有 $ I_p(m; mu, nu) = (2/pi) integral_0^pi (mu + nu + 2 sqrt(mu nu) cos theta)^(p-1) sin theta sin(m theta) dif theta = (sqrt(mu nu))^(m-1) W_(p,m)(mu, nu). $]

以 $zeta(r, phi) = r e^(i phi)$ 参数化上半圆。对 $p_1, p_2 >= 1$，双半圆对数核 $K_("log")(q)$ 是 $(mu_1 + nu_1 + 2 "Re" zeta_1)^(p_1-1) (mu_2 + nu_2 + 2 "Re" zeta_2)^(p_2-1)$ 与一个对数因子在 $(0, pi] times (0, pi]$ 上的二重积分。

#theorem[双半圆围道核的取值][设 $beta != 0$、$mu_i, nu_i > 0$、$theta > 0$ 且 $abs(q) theta sqrt(mu_1 nu_1) sqrt(mu_2 nu_2) <= 1$，则对数核的被积函数绝对可积，且 $K_("log")(q)$ 等于 $1 <= m <= min(p_1, p_2)$ 上由 $W_(p_1,m)(mu_1, nu_1)$、$W_(p_2,m)(mu_2, nu_2)$ 与 $q^m$ 组成的有限和；误差核则满足 $K_("err")(kappa) = kappa theta p_1 p_2 (mu_1 nu_1 W_(p_1,1)(mu_1, nu_1)) (mu_2 nu_2 W_(p_2,1)(mu_2, nu_2))$。]

#proof[在 $abs(u) < 1$ 时把对数比值展开成一致收敛的 Fourier 正弦级数并逐项积分，每个正弦谐波由半圆正弦谐波恒等式化为 Narayana 权；上述条件保证对数主项可积，故求和与积分可以交换。]

最后把这些计数接回随机矩阵。设 $Z_(a,b)$ 是取值于 $bb(F)$ 的随机阵列，其各坐标相互独立、零均值、方差为 $1/beta$，并满足一致的 $L^(4+epsilon)$ 矩界；沿单射的行、列指标取出有限子矩阵 $B(omega)$，令 $W(omega) = L^(-1) B(omega)^* B(omega)$，考虑实部迹统计量 $X_p = "Re" op("tr")(W^p)$ 及其中心化 $tilde(X)_p = X_p - bb(E) X_p$。以 $L^tau$（$tau = 1/2 - epsilon/(4(4+epsilon))$）逐元素截断并减去截断后的均值，在矩条件与 $2p$ 阶矩可积的假设下，相应的中心化统计量与 $tilde(X)_p$ 依概率渐近等价。

#theorem[游走对的渐近计数][设行、列标签池随 $L$ 增大，两族游走的顶点密度分别趋于 $mu_1, nu_1$ 与 $mu_2, nu_2$，共享标签的密度趋于 $mu_(12), nu_(12)$。则树对的数目除以 $L^(p_1+p_2)$ 收敛到 $p_1 p_2 mu_(12) nu_(12) W_(p_1,1)(mu_1, nu_1) W_(p_2,1)(mu_2, nu_2)$；对每个 $2 <= r <= min(p_1, p_2)$，共享 $2r$-圈的单圈对的数目除以 $L^(p_1+p_2)$ 收敛到 $(2 p_1 p_2/r) (mu_(12) nu_(12))^r W_(p_1,r)(mu_1, nu_1) W_(p_2,r)(mu_2, nu_2)$。]

#proof[树对由共享单边上的唯一首圈游走刻画，计数化为下降阶乘与平面树森林的乘积；单圈对则对共享圈作双重计数，并除以圈的有向步数。两种情形的主项都由森林计数的生成级数给出。]

== 次线性期望、Choquet 积分与弱大数定律

设 $E$ 为半赋范实向量空间。若存在 $C > 0$ 与 $m in bb(N)$，使函数 $phi : E -> bb(R)$ 满足
$ abs(phi(x) - phi(y)) <= C (1 + norm(x)^m + norm(y)^m) norm(x - y) quad (x, y in E), $
则称 $phi$ 属于局部 Lipschitz 且多项式增长的检验函数类 $C_(l, "Lip")(E)$；一致有界且全局 Lipschitz 的函数构成 $C_(b, "Lip")(E)$。这两个类对有限元复合封闭，$C_(l, "Lip")(E)$ 对自然数幂封闭；$x mapsto abs(x)^p$（$p >= 1$）以及 $abs(x)$ 与 $1$ 的较大者的 $p$ 次幂（$p >= 0$）都属于 $C_(l, "Lip")(bb(R))$，截断的指数函数属于 $C_(b, "Lip")(bb(R))$。

#definition[次线性期望空间][
设 $Omega$ 为可测空间，$cal(H) subset.eq Omega -> bb(R)$ 由可测函数组成，并且对任意 $n in bb(N)$、$X_1, dots, X_n in cal(H)$ 与 $phi in C_(l, "Lip")(bb(R)^n)$ 有 $phi(X_1, dots, X_n) in cal(H)$。泛函 $hat(E) : cal(H) -> [-infinity, infinity]$ 称为次线性期望，若它单调、保常数、次可加且正齐次；此时 $(Omega, cal(H), hat(E))$ 称为次线性期望空间，其共轭下期望定义为 $underline(E)(X) = -hat(E)(-X)$。
]

由次可加性与正齐次性可得现金可加性 $hat(E)(X + c) = hat(E)(X) + c$。若 $hat(E)(abs(X)) != infinity$，则 $hat(E)(X)$ 与 $underline(E)(X)$ 皆为有限实数，且 $-hat(E)(abs(X)) <= hat(E)(X) <= hat(E)(abs(X))$。其诱导的上容量为 $V(A) = inf lr(\{ hat(E)(xi) : xi in cal(H), 1_A <= xi \})$，下容量为 $v(A) = 1 - V(A^c)$；以示性函数代入即得 Markov 型不等式。若改在有限维向量空间上以序单位 $u$ 表述，则次线性期望与一致性风险度量等价，且满足 $underline(epsilon)(-x) = -epsilon(x)$ 的元素构成均值确定子空间，$epsilon$ 在其上为正线性泛函。

#definition[Choquet 积分][
设 $V : cal(P)(Omega) -> bb(R)$ 为集合函数，$X : Omega -> bb(R)$。令
$ C_V[X] = integral_0^infinity V lr(\{ omega : X(omega) >= t \}) dif t - integral_(-infinity)^0 (1 - V lr(\{ omega : X(omega) >= t \})) dif t, $
其中两个尾积分取非负广义实值。两者皆有限时，称 $X$ 关于 $V$ Choquet 可积。
]

正的尾积分关于 $V$ 单调，负的尾积分关于 $V$ 反单调。若 $V(Omega) = 1$ 且 $X >= 0$，则负部消失且 $C_V[X] >= 0$；在 $V(Omega) = 1$ 时常值观测量 $c$ 的 Choquet 积分为 $c$。正尾积分可由二进单调尾块之和从上下两侧夹逼，其变体给出带符号积分的相应估计。

#theorem[线性包络表示][
设 $E$ 为带偏序的实向量空间，$u in E$ 为序单位，$epsilon : E -> bb(R)$ 为次线性期望。令 $cal(M)_epsilon$ 为满足 $phi(u) = 1$ 且 $phi(x) <= epsilon(x)$（对一切 $x in E$）的正线性泛函 $phi$ 之集。则 $cal(M)_epsilon$ 非空，在代数对偶中为凸集，并且
$ epsilon(x) = sup_(phi in cal(M)_epsilon) phi(x), quad underline(epsilon)(x) = inf_(phi in cal(M)_epsilon) phi(x). $
]
#proof[对给定的 $x_0$，先在由 $u$ 与 $x_0$ 张成的子空间上构造满足 $phi(x_0) = epsilon(x_0)$ 的正线性泛函，再用 Hahn–Banach 定理保序延拓到整个 $E$，故上确界可达。反向不等式由 $cal(M)_epsilon$ 的定义直接得到，凸性来自正线性泛函的凸组合仍为正线性泛函。]

反之，非空、归一化且逐点有上界的正线性泛函族的上包络总是次线性期望。因此次线性期望可由一致性、两点归一化与线性包络表示三者互相刻画。

记 $N_p(X) = (epsilon(abs(X)^p))^(1/p)$（$p > 0$）。

#proposition[次线性期望的积分不等式][
设 $Phi : bb(R) -> bb(R)$ 为凸函数，$p, q > 1$ 为共轭指数。则
$ Phi(epsilon(X)) <= epsilon(Phi compose X), quad epsilon(abs(X Y)) <= N_p(X) N_q(Y), $
$ N_p(X + Y) <= N_p(X) + N_p(Y) quad (p >= 1), quad N_r(X) <= N_s(X) quad (0 < r <= s). $
]
#proof[Jensen 不等式由凸函数的支撑仿射下界与单调性、次可加性得到；其余各条由 Young 不等式与次可加性、正齐次性推出。]

特别地，$p = q = 2$ 给出次线性 Cauchy–Schwarz 不等式。若 $epsilon(-X) = -epsilon(X)$，则含混方差满足 $inf_mu epsilon((X - mu)^2) = epsilon(X^2) - epsilon(X)^2$，并有相应的 Steiner 型分解。

给定非空的可数可加概率测度族 $cal(P)$，上概率 $V(A) = sup_(P in cal(P)) P(A)$ 与下概率 $v(A) = inf_(P in cal(P)) P(A)$ 满足 $v(A) = 1 - V(A^c)$；$V$ 有限次可加，$v$ 对不交可测集超可加。由此得到 Markov、Chebyshev 与指数型 Chernoff 尾界，以及 Borel–Cantelli 第一引理：若 $sum_n V(A_n) < infinity$，则 $V(lim sup_n A_n) = 0$。在广义实值框架下，同一结论对满足规范性、单调性与可数次可加性的公理化次可加容量成立，并可由扩展次线性期望经示性函数相容性诱导。全体 Dirac 测度组成的族表明，向下的单调连续性一般不成立。

设 $X : Omega -> V_1$ 与 $Y : Omega -> V_2$ 为有界连续观测量。若对每个有界连续函数 $phi : V_1 times V_2 -> bb(R)$，有界连续函数 $psi$ 满足 $psi(omega) = epsilon(phi(X(omega), Y))$ 且 $epsilon(phi(X, Y)) = epsilon(psi)$，则称 $Y$ 次线性独立于 $X$。当 $V_1, V_2$ 为 $bb(R)$ 或有限维坐标空间时，$psi$ 可取为迭代切片，故该定义与无辅助函数的表述等价。由此得到连续检验函数的解耦、非负观测量矩的分解 $epsilon(X Y) = epsilon(X) epsilon(Y)$，以及中心化时的二阶矩可加性 $epsilon((X + Y)^2) = epsilon(X^2) + epsilon(Y^2)$。

#example[六状态空间上的不对称性][
在 $Omega = {1, 2, 3} times {1, 2}$ 上取由两个乘积测度组成的可信集，并令 $epsilon$ 为相应的上期望。则存在中心化的 $X, Y$，即 $epsilon(plus.minus X) = epsilon(plus.minus Y) = 0$，使 $Y$ 次线性独立于 $X$ 而反向不成立，并且 $X$ 与 $Y$ 不具有相同的次线性分布。
]

#theorem[最大分布与弱大数定律][
设 $epsilon$ 为有界连续函数空间上的次线性期望，$a <= b$，观测量列 $X_1, X_2, dots$ 依次次线性独立，且每个 $X_i$ 在 $[a, b]$ 上最大分布，即对一切有界连续 $phi$ 有 $epsilon(phi compose X_i) = sup_(v in [a, b]) phi(v)$。记 $overline(X)_n = (1/n) sum_(i=1)^n X_i$。则 $overline(X)_n$ 仍在 $[a, b]$ 上最大分布，并且
$ lim sup_(n -> infinity) epsilon(phi compose overline(X)_n) <= sup_(v in [a, b]) phi(v), quad lim inf_(n -> infinity) underline(epsilon)(phi compose overline(X)_n) >= inf_(v in [a, b]) phi(v). $
]
#proof[关键估计是 $epsilon(d^2(overline(X)_n)) = O(1/n)$，其中 $d$ 为到区间 $[a, b]$ 的距离；它由逐点二次铰链不等式与对 $n$ 的归纳得到。再与 $phi$ 的 Lipschitz 性结合，即得 $O(n^(-1/2))$ 的两侧估计。]

在均值确定的情形，即 $underline(epsilon)(X_i) = epsilon(X_i) = mu$ 且二阶矩一致有界时，两侧极限重合为 $phi(mu)$。取区间乘积空间上的坐标投影可知，在严格含混 $a < b$ 时上述速率不可改进。同分布与扩展负相依的相应概念在多项式增长的检验函数类上定义，其典型例子由乘积可信集给出，常数 $K = 2$ 即为尖锐的。

== 树上的热核与变分随机偏微分方程

设 $G$ 为局部有限简单图，顶点集为 $V$，$N(x)$ 为 $x$ 的邻点集。定义平均算子与随机游走拉普拉斯算子
$ cal(M) f (x) = (abs(N(x)))^(-1) sum_(y in N(x)) f(y) ， quad cal(L) = I - cal(M) $。
在 $d$-正则图上，$cal(M)$ 是每个 $ell^p(V)$（$1 <= p <= infinity$）上范数不超过 $1$ 的连续线性算子，$cal(L)$ 的范数不超过 $2$，故热半群 $e^(-t cal(L)) = e^(-t) e^(t cal(M))$ 在 $ell^p(V)$ 上有界，满足半群律与算子范数意义下的热方程。以 $p_n(x, y) = (cal(M)^n delta_y)(x)$ 记 $n$ 步简单随机游走的转移核，连续时间逐点热核定义为
$ h_t(x, y) = e^(-t) sum_(n >= 0) (t^n / n!) p_n(x, y) $。

#theorem[热核的基本性质][
在 $d$-正则图上，热核与半群的作用一致：$ (e^(-t cal(L)) f)(x) = sum_(y in V) h_t(x, y) f(y) $。热核非负、对称，在每个顶点处质量为 $1$，并满足逐点热方程与 Chapman–Kolmogorov 恒等式
$ h_(s + t)(x, y) = sum_(z in V) h_s(x, z) h_t(z, y) $。
当 $t > 0$ 时，可达顶点之间的热核严格为正。图同构保持热核。
]

正则树是距离传递的，因而其热核只依赖于时间与图距离，球面调和分析由此展开。设 $cal(T)_(q+1)$ 为 $(q+1)$-正则齐次树，$q >= 2$，以 $o$ 为根。球面函数 $phi_lambda(n)$ 是平均算子的径向特征函数，满足递推式
$ q/(q+1) phi_lambda(n+1) + 1/(q+1) phi_lambda(n-1) = gamma(lambda) phi_lambda(n) ， quad gamma(lambda) = (2 sqrt(q))/(q+1) cos(lambda log q) $，
并在 $sin(lambda log q) != 0$ 时具有 Harish-Chandra 展开。其 Plancherel 测度 $mu$ 支撑在 $[0, pi / log q]$ 上，密度为 Harish-Chandra 函数模平方的倒数，且为概率测度；实球面函数关于 $mu$ 正交，并满足 $abs(phi_lambda(n)) <= phi_0(n)$。热核的径向剖面另有 Bessel 级数表示与双侧估计，且关于距离单调不增。

#theorem[Helgason–Fourier 反演与 Plancherel 等式][
设 $nu_o$ 为边界上的调和测度，$h_omega(x)$ 为 Busemann 函数。核 $psi_(x, omega, s) = q^((1/2 - i s) h_omega(x))$ 在 $L^2(Omega times bb(R), nu_o times mu; bb(C))$ 中构成以 $V$ 为指标的完备标准正交基；对满足 $sum_y abs(f(y)) q^(d(o, y) / 2) < infinity$ 的函数，Helgason–Fourier 变换给出精确反演。由此得到酉等价
$ ell^2(V; bb(C)) tilde.eq L^2(Omega times bb(R), nu_o times mu; bb(C)) $。
]

边界的几何同样重要：测地射线按有界距离取商得到 Gromov 边界 $Omega$，圆柱集生成其 Borel 结构，调和测度在圆柱集上的取值由球面大小精确给出，Busemann 函数满足 $abs(h_omega(x)) <= d(o, x)$。半齐次树上的等分布边界测度由保根自同构的不变性唯一确定，并以广义 Poisson 核作为换基点的 Radon–Nikodym 导数。

变分随机偏微分方程在 Gelfand 三元组 $V arrow.r.hook H equiv H^* arrow.r.hook V^*$ 上讨论。设 $iota : V -> H$ 为连续线性嵌入，$A : V -> V^*$ 为对偶值算子，$B : V -> cal(L)_2(U, H)$ 为 Hilbert–Schmidt 值扩散系数。

#definition[联合变分单调性与强制条件][
算子 $A$ 称为半连续的，若对任意 $u, v, w in V$，函数 $t |-> (A(u + t v))(w)$ 连续。称 $(A, B)$ 满足常数为 $c$ 的联合变分单调性，若对一切 $u, v in V$，
$ 2 (A u - A v)(u - v) + norm(B u - B v)_("HS")^2 <= c norm(iota (u - v))^2 $；
称其满足参数为 $(p, alpha, c, K)$ 的联合变分 $p$-强制条件，若 $p > 1$ 且对一切 $v in V$，
$ 2 (A v)(v) + norm(B v)_("HS")^2 + alpha norm(v)^p <= c norm(iota v)^2 + K $。
]

#lemma[位移的 Minty–Browder 刻画][
若 $A$ 半连续且相对 $iota$ 为 $c$-位移耗散的，即 $ (A u - A v)(u - v) <= c norm(iota (u - v))^2 $，则 $eta = A(u)$ 当且仅当对一切 $v in V$，配对 $chevron.l A(v) - eta, v - u chevron.r$ 满足相应的位移不等式；$c = 0$ 时即纯耗散情形。以 $-c iota^* iota$ 平移 $A$ 可把一般情形化为纯耗散情形。
]

噪声取为柱状布朗族。有限维 Galerkin 投影后的漂移继承半连续性、位移耗散性与增长条件；当投影算子为压缩时，联合单调性与强制性以相同常数沿投影传递，而这一压缩假设是精确的。散焦的立方 Allen–Cahn 漂移给出单调性的典型例子，聚焦情形则破坏联合单调性。弱极限的识别由积分型的 Minty–Browder 正交性完成。

#theorem[柱状 Wiener 积分][
设 $U$ 可分完备，$H$ 完备，$(beta_k)_(k in kappa)$ 为相对滤流的柱状布朗族。对每个强渐进过程 $Phi in L^2([0, T] times Omega; cal(L)_2(U, H))$，存在柱状 Hilbert–Schmidt Wiener 积分 $I_t = integral_0^t Phi_s dif W_s$；它是具有连续轨道的 $L^2$ 鞅，在几乎处处相等的被积函数下唯一，并满足
$ bb(E) norm(I_b - I_a)^2 = bb(E) integral_a^b norm(Phi_s)_("HS")^2 dif s ， quad bb(E) op("sup")_(t <= T) norm(I_t)^2 <= 4 bb(E) integral_0^T norm(Phi_s)_("HS")^2 dif s $。
此外有 $p >= 2$ 的 Da Prato–Zabczyk 型矩估计，以及 Hilbert 空间半鞅的平方范数 Itô 公式。
]

#theorem[能量估计与唯一性][
若 $(A, B)$ 满足联合变分 $p$-强制条件，且解满足平均变分 Itô 能量平衡，则有指数加权的 $H + V$ 先验估计；在联合变分单调性下，两解之差的 $L^2(Omega; H)$ 范数满足 Lipschitz 稳定性，故初值相同时解唯一，局部单调情形有相应的逐轨道结论。若位移常数为严格耗散的，则解的二阶矩被吸收球 $bb(E) norm(Y_t)^2 <= K / (2 gamma)$ 控制，且该集合正不变。
]

存在性在若干情形得到：全局 Lipschitz 的 Hilbert 空间方程由 Picard 迭代给出强解，仿射漂移加加性噪声以及恢复型漂移的情形有相应的可容许性判据与常值解。

== 二次 Wasserstein 距离的基础与弱收敛

设 $E$ 为可分赋范空间，其开集均 Borel 可测。$E$ 上概率测度 $mu$ 与 $nu$ 的耦合，是指 $E times E$ 上以 $mu$ 与 $nu$ 为边缘的概率测度。

#definition[二次 Wasserstein 距离][
$mu$ 与 $nu$ 的二次 Wasserstein 广义距离定义为
$ W_2 (mu, nu)^2 = op("inf")_pi integral_(E times E) norm(x - y)^2 dif pi(x, y), $
其中 $pi$ 遍历 $mu$ 与 $nu$ 的全部耦合。
]

#theorem[Kantorovich 原始表示][
$W_2 (mu, nu)^2$ 等于以 $norm(x - y)^2$ 为代价的原始 Kantorovich 运输代价，任意耦合 $pi$ 都给出上界。若 $L : E -> F$ 为连续线性映射，则推前后的二次距离平方不超过 $norm(L)_"op"^2 W_2 (mu, nu)^2$；线性等距同构的推前保持任意指数 $p$ 的 Wasserstein 广义距离不变。
]

#proof[上界由任取耦合得到，反向不等式由下确界的定义给出。线性情形把耦合沿乘积映射推前，并用 $norm(L (x - y)) <= norm(L)_"op" norm(x - y)$。]

记 $S_k (mu)$ 为 $mu$ 的 $k$ 个独立样本的归一化和 $k^(-1/2) sum_(i=0)^(k-1) Y_i$ 的分布，约定 $S_0 (mu) = delta_0$。于是 $S_1 (mu) = mu$，且归一化和与连续线性映射交换。若 $mu = cal(N)(m, S)$，其中 $S$ 半正定且 $k >= 1$，则 $S_k (mu) = cal(N)(sqrt(k) m, S)$，故标准高斯测度保持不变。四阶矩也反复出现：若 $norm(y)^4$ 关于 $mu$ 可积，则恒等映射属于 $L^4 (mu; E)$ 并可积，且以 $integral y_i y_j norm(y)^2 dif mu(y)$ 为元素的四阶矩矩阵的 Frobenius 范数不超过 $integral norm(y)^4 dif mu$。

对称张量幂给出一类非线性统计量。把 $op("Sym")_d (bb(R)^n)$ 按多重指标等同于欧氏空间，并令
$ x^(times.o d)_alpha = sqrt(frac(d!, product_r alpha_r!)) product_r x_r^(alpha_r). $
则 $chevron.l x^(times.o d), y^(times.o d) chevron.r = chevron.l x, y chevron.r^d$ 且 $norm(x^(times.o d)) = norm(x)^d$。对 $w ~ cal(N)(0, I_n)$，$w^(times.o d)$ 的分布的协方差矩阵对称半正定，中心化不改变协方差，其 $k$ 个独立样本的归一化和给出 Wishart 型对称张量分布；$d = 1$ 时该分布就是中心高斯测度。

以下转向 $bb(R)^d$ 上的弱收敛。记闭下象限 $O_x = lr(\{ y in bb(R)^d | forall i, y_i <= x_i \})$，称 $F_mu (x) = mu (O_x)$ 为有限 Borel 测度 $mu$ 的联合分布函数。$O_x$ 的内部是严格下象限，边界含于过 $x$ 的坐标超平面之并，故 $F_mu$ 在 $x$ 处连续当且仅当 $mu (partial O_x) = 0$，连续点稠密，半开盒的质量由 $F_mu$ 在角点处的交错和给出。

#theorem[多元 Helly–Bray 定理][
沿可数生成的滤子，$bb(R)^d$ 上的概率测度族弱收敛于 $mu$，当且仅当其联合分布函数在 $F_mu$ 的每个连续点处逐点收敛；对 $bb(R)^d$-值随机向量，依分布收敛与此逐点收敛等价。
]

#proof[闭下象限在连续点处边界为零测，可直接用弱收敛的等价刻画；反向由半开盒的容斥公式与连续点的稠密性延拓到生成 Borel $sigma$-代数的一族半开盒上。]

联合分布函数间的 Kolmogorov 距离为 $op("sup")_x abs(F_mu (x) - F_nu (x))$，对概率测度不超过 $1$。

#theorem[多元 Pólya 定理][
设概率测度族 $mu_i$ 沿滤子弱收敛于 $mu$，且 $mu$ 在每个坐标超平面上为零测。则 $op("sup")_x abs(F_(mu_i) (x) - F_mu (x)) -> 0$。随机向量的版本同样成立，两族测度收敛到同一无原子边缘的极限时其 Kolmogorov 距离也趋于 $0$。
]

#proof[$F_mu$ 全局连续等价于 $mu$ 在所有坐标超平面上为零测，此时它一致连续；结合 Helly–Bray 定理的逐点收敛与对角线上的紧性即得一致收敛。]

协方差半正定且对角元全为正的多元高斯测度在每个坐标超平面上为零测，故定理适用；对角元为零时失效。

#theorem[Skorokhod 表示定理][
设 $E$ 为 Polish 空间，概率测度族 $mu_i$ 沿任意滤子弱收敛于 $mu$。则存在概率空间 $(Omega, P)$ 及可测映射 $Y_i, Y : Omega -> E$，其分布分别为 $mu_i$ 与 $mu$，且 $Y_i -> Y$ 几乎处处成立；实直线上可取 $Omega = (0, 1)$ 并取下分位数函数。
]

#proof[实直线情形由广义逆分布函数在极限分位数函数连续点处的收敛与单调性得到；一般情形用零边界球的可数嵌套分割构造 Borel 分割树并按质量之比重整化。]

Fernique 的参数化定理更强：在 Polish 空间 $Y$ 上存在映射 $Phi$，对每个概率测度 $nu$ 给出可测的 $Phi (nu) : [0, 1] -> Y$，其推前恰为 $nu$。但它不能连续：在 $bb(R)$ 上不存在推前为 $frac(1, 2) delta_0 + frac(1, 2) delta_1$ 的连续映射；只要 $Y$ 含两个不同的点，在零测集 $\{0\}$ 上改动仍合法，故几乎处处收敛不能加强为处处收敛。

连续映射定理：若 $X_i$ 几乎处处或依测度收敛于 $X_0$，且 $g$ 在 $X_0$ 处几乎处处连续，则复合序列几乎处处、依测度与依分布收敛于 $g (X_0)$，且此假设不可减弱。若连续映射 $f_i : D -> Y$ 在真度量空间的开子集 $D$ 的紧子集上一致收敛于 $f_0$，则 $D$ 上弱收敛的测度族沿 $f_i$ 的推前弱收敛于沿 $f_0$ 的推前。Rao 的一致弱收敛定理断言：若 $mu_i$ 弱收敛于 $mu$ 且族 $\{mu\} union \{mu_i\}_i$ 紧，则对一致有界、逐点等度连续的函数族 $f_i$，
$ op("sup")_i abs(integral f_i dif mu_i - integral f_i dif mu) -> 0. $
等度连续性不可去：$delta_(1/(n+1)) -> delta_0$ 与 $f_i (x) = op("min")(1, (i+1) abs(x))$ 即给出反例。

最后设 $bb(T)^d$ 为 $d$ 维单位加法环面，$h$ 为其 Haar 概率测度，$chi_m$ 为整格频率 $m$ 对应的特征标。

#theorem[环面上的 Weyl 判别][
概率测度族 $mu_i$ 沿任意滤子弱收敛于 $mu$，当且仅当对每个频率 $m$ 有 $integral chi_m dif mu_i -> integral chi_m dif mu$；特别地，$mu_i$ 弱收敛于 $h$ 当且仅当每个非零频率的 Fourier 矩都趋于 $0$。Fourier 矩唯一决定环面上的 Borel 概率测度。
]

经几乎处处连续的坐标图把环面推前到半开盒 $[0, p)^d$，即得模 $p$ 约化的 Weyl 判别。若实随机变量 $X$ 的特征函数在无穷远处趋于 $0$，且对每个非零 $m in bb(Z)^d$ 有 $abs(sum_i m_i g_i (t)) -> infinity$，则向量 $(x_0 (t)_i + g_i (t) X)_i$ 模 $p$ 约化后依分布收敛于盒上的乘积均匀分布。特征函数不消失或某个非零频率组合不散开时结论失效。

== 仿射递推与仿射期限结构

设 $iota$ 为非空有限指标集，$bb(R)^iota$ 赋欧氏范数。随机向量 $V$ 称为尾指数为 $alpha$ 的多元正则变化向量，是指 $alpha > 0$，径向尾部 $x arrow.r.bar mu({ omega | x < norm(V(omega)) })$ 以指数 $-alpha$ 正则变化，并且存在单位球面 $bb(S)^iota$ 上的概率测度 $P_Theta$，使对每个有界连续检验函数 $f$ 有 $integral f(V / norm(V)) dif mu -> integral f dif P_Theta$。零向量不满足此条件，而沿标准坐标方向嵌入的 $"Pareto"(1, alpha)$ 标量满足它。

#definition[矩阵乘积与因果仿射递推][
对双侧矩阵序列 $(M_t)_(t in bb(Z))$，记前向乘积 $M_1 M_2 ... M_k$ 与自时刻 $t$ 出发、长度为 $k$ 的后向乘积 $M_t M_(t-1) ... M_(t-k+1)$。给定向量序列 $(Q_t)$，令
$ S_t = sum_(k=0)^infinity M_t M_(t-1) ... M_(t-k+1) Q_(t-k). $
若右端在 $t-1$ 处可和，则 $S_t = M_t S_(t-1) + Q_t$。以 $op("truncLog")_L (x) = max(log x, -L)$（$x > 0$）记下截断对数，随机矩阵序列称为具有负的上 Lyapunov 指数，是指存在 $k >= 1$ 与 $L >= 0$ 使
$ integral op("truncLog")_L (norm(M_1 ... M_k)) dif mu < 0. $
]

对独立同分布的随机矩阵，以 $nu_n$ 记其 $n$ 重有序乘积的分布，并定义谱矩半径 $kappa_nu (s) = inf_(n >= 1) lr(( integral norm(A)^s dif nu_n (A) ))^(1/n)$；它与独立同分布前向乘积的相应量一致。标量情形 $M_t = c I_iota$ 给出了精确判别：$abs(c) < 1$ 时上述条件成立，$abs(c) >= 1$ 时不成立。

设 $mu$ 与 $m$ 是 $bb(R)$ 上的 Borel 测度。$mu$ 是谱正 Lévy 测度，当且仅当 $mu((-infinity, 0]) = 0$ 且 $integral_(0, infinity) min(1, y^2) dif mu(y) < infinity$；$m$ 是从属过程的 Lévy 测度，当且仅当 $m((-infinity, 0]) = 0$ 且 $integral_(0, infinity) min(1, y) dif m(y) < infinity$。

#definition[CBI 参数与特征机制][
容许的保守 CBI 参数是五元组 $(c, beta, tilde(b), m, mu)$，其中 $c >= 0$，$tilde(b) >= 0$，而 $mu$ 与 $m$ 分别是集中在 $(0, infinity)$ 上的谱正 Lévy 测度与从属 Lévy 测度。分支机制与移民机制定义为
$ cal(R)_P (lambda) = -c lambda^2 + beta lambda + integral_(0, infinity) lr(( 1 - e^(-lambda y) - lambda min(1, y) )) dif mu(y), $
$ cal(F)_P (lambda) = tilde(b) lambda + integral_(0, infinity) lr(( 1 - e^(-lambda y) )) dif m(y). $
相应的无穷小生成元 $cal(A)_P$ 作用于 $C^2$ 函数 $f$ 的表达式为
$ c x f''(x) + (beta x + tilde(b)) f'(x) + integral_(0, infinity) lr(( f(x+y) - f(x) )) dif m(y) + x integral_(0, infinity) lr(( f(x+y) - f(x) - y f'(x) bold(1)_(y <= 1) )) dif mu(y). $
]

特例包括零参数、确定性仿射参数 $(0, a, b, 0, 0)$（$b >= 0$）以及 CIR 扩散参数 $(c, a, b, 0, 0)$。两个机制都在 $[0, infinity)$ 上连续，并且 $cal(R)_P (lambda) <= beta lambda + mu((1, infinity))$。

#theorem[指数特征函数与参数可识别性][
对 $lambda > 0$ 与检验函数 $e_lambda (x) = e^(-lambda x)$，有
$ (cal(A)_P e_lambda)(x) = -lr(( cal(R)_P (lambda) x + cal(F)_P (lambda) )) e^(-lambda x). $
若两个容许参数组的分支机制与移民机制在 $(0, infinity)$ 上相等，则两组参数完全相同；生成元在检验域 $cal(E) union C_c^2 (bb(R))$ 上相等亦然，其中 $cal(E)$ 是衰减指数函数的线性张成。此外，若 $cal(F)_P (lambda_0) > 0$ 对某个 $lambda_0 > 0$ 成立，则 $cal(F)_P (lambda) > 0$ 对所有 $lambda > 0$ 成立。
]
#proof[指数函数的特征作用由生成元的定义逐项计算得到。唯一性所依据的事实是：集中在 $(0, infinity)$ 上的 Borel 测度由其指数加权积分 $integral e^(-n y) w(y) dif nu(y)$（$n in bb(N)$，$w$ 为正连续权）唯一确定；将此事实分别用于两个机制，即可逐项恢复五个参数。]

#theorem[保守性准则与广义 Riccati 方程的全局适定性][
容许参数组 $P$ 称为满足 Kawazu–Watanabe 保守性准则，是指对每个 $epsilon > 0$ 有
$ integral_0^epsilon lr(( max(0, cal(R)_P (y)) ))^(-1) dif y = infinity. $
若 $integral_(1, infinity) y dif mu(y) < infinity$，则该准则成立；反之，存在重尾分支测度 $mu(dif z) = z^(-3/2) bold(1)_((1, infinity))(z) dif z$ 使之不成立。对任意容许参数组、$kappa >= 0$ 与 $lambda >= 0$，只要 $kappa > 0$、$lambda > 0$ 或 $P$ 保守三者之一成立，广义 Riccati 方程 $B' = kappa + cal(R)_P (B)$、$B(0) = lambda$ 就有非负的整体前向 $C^1$ 解。特别地，$B' = 1 + cal(R)_P (B)$、$B(0) = 0$ 与 $A(v) = integral_0^v cal(F)_P (B(u)) dif u$ 无条件地给出唯一的 $C^1$ 非负债券定价指数。
]
#proof[以常数变易的 Picard 迭代在局部区间上构造解，再由 Grönwall 稳定性与保守性准则逐段延拓。]

保守参数组给出齐次 Riccati 流 $psi(t, lambda)$ 与 $phi(t, lambda) = integral_0^t cal(F)_P (psi(s, lambda)) dif s$，其中 $lambda arrow.r.bar psi(t, lambda)$ 是 Bernstein 函数。相应的贴现债券累积量指数 $Phi(t, lambda)$、$Psi(t, lambda)$ 满足指数仿射表示
$ bb(E)_x lr([ e^(-integral_0^t R_s dif s - lambda R_t) ]) = e^(-Phi(t, lambda) - x Psi(t, lambda)) $
以及半流方程 $Phi(s + t, lambda) = Phi(s, lambda) + Phi(t, Psi(s, lambda))$、$Psi(s + t, lambda) = Psi(t, Psi(s, lambda))$；它们在 $(0, infinity)$ 上解析，在 $[0, infinity)$ 上连续，并在 $t -> 0$ 时分别趋于 $0$ 与 $lambda$。

#theorem[平稳极限律][
设 $P$ 为保守参数组，$psi$ 为齐次方程 $psi' = cal(R)_P (psi)$ 的非负整体解。若 $cal(R)_P (lambda) < 0$ 对所有 $lambda > 0$ 成立，则自 $0$ 出发的解恒为零，而自 $u > 0$ 出发的解严格递减并保持正值，且有换元公式
$ integral_0^T cal(F)_P (psi(s)) dif s = integral_(psi(T))^u frac(cal(F)_P (lambda), -cal(R)_P (lambda)) dif lambda. $
保守 CBI 族的边际律收敛到某概率测度 $nu_infinity$ 的充分必要条件由 Keller–Ressel 与 Mijatović 的定理给出，极限分布的 Laplace 变换由上述 Riccati 流的长期行为显式确定。
]
#proof[次临界情形下 $psi$ 单调下降，换元公式把时间积分化为关于 $lambda$ 的积分；令 $T -> infinity$ 并使用单调收敛，即得平稳 Laplace 变换及其与收敛条件的等价性。]

#theorem[仿射债券市场的刻画与保守 CBI 过程的实现][
设 $((cal(F)_t), P, R)$ 是非负 càdlàg Markov 族，在 $t = 0^+$ 随机连续并满足 Feller 正则性。则它生成仿射债券市场，当且仅当它是某组容许参数 $P$ 的保守 CBI 族；此时贴现零息债券过程 $hat(P)^(A, B)(t, T) = e^(-integral_0^t R_s dif s - A(T - t) - B(T - t) R_t)$ 在每个 $P_x$ 下都是真鞅，参数组由该族唯一确定，且同参数的任意两个保守 CBI 族具有相同的边际律。反方向上，每个保守参数组都给出 Laplace 变换为 $e^(-phi(t, lambda) - x psi(t, lambda))$ 的 Markov 转移核，并通过 Kolmogorov 扩张与 Skorokhod 修正得到路径空间上的保守 CBI 过程。
]
#proof[充分性由条件贴现 Laplace 推移与指数检验函数的鞅问题结合 Feynman–Kac 公式给出；必要性则从债券的无穷小累积量机制出发，利用负二阶前向差分的完全单调性与 Hausdorff–Bernstein–Widder 定理恢复 Lévy–Khintchine 表示，从而得到唯一的容许参数组。实现部分先构造有限维链分布，再取射影极限，并借助有理上穿次数的 Doob 不等式得到 càdlàg 修正。]

上述条件都是锐利的：确定性轨线 $r_(a, b)(t, x) = e^(a t) x + b integral_0^t e^(a u) dif u$ 在 $b < 0$ 时自 $0$ 出发即取负值，故 $tilde(b) >= 0$ 不可放宽；满足 $R' = -R^2$ 的确定性非负 Markov 族不生成仿射债券市场，故漂移的仿射性不可省略；常值零过程不满足无穷远处的 Feller 衰减条件。

== 形状参数不超过 1 时的稳定律吸引域

设 $mu$ 为实直线上的 Borel 概率测度。对 $R > 0$，记
$ m(mu, R) = integral_(abs(x) <= R) x dif mu(x) $
为其截断一阶矩；若恒等函数 $mu$-几乎处处非负，则 $m(mu,R) >= 0$。当 $alpha < 1$ 时，尺度化 $n^(-1/alpha)$ 已足以使部分和稳定，极限定理不需要定心；当 $alpha = 1$ 时，部分和的发散仅是对数级的，其主部恰由截断一阶矩给出，因此必须减去 $n m(mu,n)$ 才能得到非退化的极限。下面先描述这两种情形所涉及的稳定吸引子。

#definition[小形状稳定吸引子][
设 $alpha in (0,1)$，$c > 0$，$abs(beta) <= 1$。记 $s(alpha,c) > 0$ 为由
$ s(alpha,c)^alpha = c / (2 kappa_alpha) $
唯一确定的尺度参数，其中 $kappa_alpha$ 是形状参数为 $alpha$ 的标准稳定律的尾常数；记 $mu_(alpha,beta,c)$ 为形状参数 $alpha$、偏度 $beta$、尺度 $s(alpha,c)$ 的稳定概率测度，其位置参数取为零。
当 $alpha = 1$ 时，尺度为 $s(1,c) = c pi / 2$。此时稳定律采用 $S_0$ 参数化：给定 $S_1$ 位置参数 $l$，相应的 $S_0$ 位置参数为
$ l + (2/pi) beta s(1,c) log s(1,c) $，
并记所得稳定概率测度为 $mu_(1,beta,c,l)$。
]

#theorem[吸引子的性质][
对 $alpha in (0,1)$、$c > 0$ 与 $abs(beta) <= 1$，$mu_(alpha,beta,c)$ 是概率测度，其 $S_1$ 位置参数为零，特征函数由形状参数 $alpha$、偏度 $beta$ 与尺度 $s(alpha,c)$ 的稳定律特征函数显式给出。对 $c > 0$、$abs(beta) <= 1$ 与任意 $l$，$mu_(1,beta,c,l)$ 是概率测度，其 $S_1$ 位置参数恰为 $l$，特征函数由 $alpha = 1$ 的稳定律显式给出，其中含有对数项，这一对数项正是 $S_0$ 参数化与 $S_1$ 参数化相差一个对数位移的原因。
]

#lemma[截断一阶矩的增长与对数增量][
设 $y mu(lr(\{x | x >= y\}))$ 与 $y mu(lr(\{x | x <= -y\}))$ 在 $(0, infinity)$ 上有界。则存在 $M_0, K >= 0$，使得对一切 $R > 0$ 有
$ abs(m(mu,R)) <= M_0 + K op("max")(0, log R) $。
特别地，$m(mu,m)/m -> 0$ 且 $m(mu,m)^2/m -> 0$（$m -> infinity$）。若进一步 $y mu(lr(\{x | x >= y\})) -> c > 0$ 且 $y mu(lr(\{x | x <= -y\})) -> 0$，则对每个 $t != 0$，
$ m(mu, m/abs(t)) - m(mu,m) -> -c log abs(t) $。
]

#proof[
将积分按 $abs(x)$ 的二进制分层求和，每一层贡献一个几何级数，由此得到对数增长界；次线性衰减由对数增长界直接推出。对数增量只需比较两个截断区域上的积分，其差由尾部的正则变化性给出。
]

#theorem[形状参数小于 1 的广义中心极限定理][
设 $alpha in (0,1)$，$c > 0$，且 $mu$ 满足
$ y^alpha mu(lr(\{x | x >= y\})) -> c $，$ y^alpha mu(lr(\{x | x <= -y\})) -> 0 $。
则特征函数在零点有展开
$ (phi_mu(u) - 1)/abs(u)^alpha + s(alpha,c)^alpha (1 - i op("sgn")(u) tan(pi alpha/2)) -> 0 quad (u -> 0) $。
设 $X_k$ 独立同分布且服从 $mu$，则无需任何有限均值假设，
$ n^(-1/alpha) sum_(k<n) X_k $
弱收敛（等价地，依分布收敛）到 $mu_(alpha,1,c)$。左尾占优的情形由反射 $x |-> -x$ 得到，极限为 $mu_(alpha,-1,c)$。
]

#proof[
由单侧幂律尾部作 Abel 变换可得上述特征函数展开。尺度化后的部分和的特征函数是 $phi_mu(u n^(-1/alpha))^n$，展开式表明它趋于 $mu_(alpha,1,c)$ 的特征函数，再应用特征函数收敛定理即得结论。
]

#theorem[形状参数等于 1 的广义中心极限定理][
设 $c > 0$，$y mu(lr(\{x | x >= y\})) -> c$ 且 $y mu(lr(\{x | x <= -y\})) -> 0$，$X_k$ 独立同分布且服从 $mu$。则
$ n^(-1) (sum_(k<n) X_k - n m(mu,n)) $
弱收敛（等价地，依分布收敛）到 $mu_(1,1,c,c(1-gamma))$，其中 $gamma$ 为欧拉常数。若 $X_k$ 几乎处处非负，则改用 $integral op("min")(x,n) dif mu(x)$ 定心时结论仍成立，极限的位置参数相应平移 $-c$。
]

#proof[
截断一阶矩的对数增量给出小频率特征函数展开的主部，它与 $mu_(1,1,c,l)$ 的特征函数在零点附近一致；结合次线性衰减控制定心项的贡献，即得结论。
]

#example[Pareto 律的非空性见证][
对 $alpha > 0$，单位尺度 Pareto 律 $pi_alpha$ 满足 $y^alpha pi_alpha(lr(\{x | x >= y\})) = 1$（$y >= 1$），左尾为零，且恒等函数 $pi_alpha$-几乎处处非负。在 $alpha = 1$ 时有 $m(pi_1,R) = log R$（$R >= 1$）以及 $integral op("min")(x,R) dif pi_1(x) = log R + 1$。
因此，服从 $pi_alpha$ 的独立同分布随机变量在不作定心时经 $n^(-1/alpha)$ 尺度化弱收敛到 $mu_(alpha,1,1)$，尽管恒等函数不可积；在 $alpha = 1$ 时，
$ n^(-1)(sum_(k<n) X_k - n log n) -> mu_(1,1,1,1-gamma) $，
而 $ n^(-1) sum_(k<n) X_k - (log n + 1) -> mu_(1,1,1,-gamma) $。
]

== 随机交图、随机置换与随机超图

设 $V$ 与 $W$ 为集合，$omega : V times W -> {0, 1}$ 为二值数组。对 $v in V$，称
$ W_v (omega) = lr(\{ w in W | omega(v, w) = 1 \}) $
为 $v$ 的特征集；$omega$ 同时给出顶点集为 $V union.sq W$ 的二部图，其中 $v$ 与 $w$ 相连当且仅当 $omega(v, w) = 1$。

#definition[交图与随机交图][
给定特征集族 $S : V -> cal(P)(W)$，其交图是 $V$ 上的简单图：相异的 $u, v$ 相邻当且仅当 $S(u) inter S(v) != emptyset$。由特征数组 $omega$ 的特征集族诱导的交图称为随机交图，记作 $G(V, W, omega)$。
]

当 $W$ 有限而各坐标 $omega(v, w)$ 独立地以概率 $p$ 取 $1$ 时，得到 $G(V, W, p)$ 的分布；此时每个特征集的大小服从参数为 $(|W|, p)$ 的二项分布。

#theorem[边概率的容斥公式][
设 $W$ 有限且 $u != v$。在 $G(V, W, p)$ 中，
$ P(u "与" v "相邻") = 1 - (1 - p^2)^(|W|) . $
]

#proof[
两点不相邻当且仅当对每个特征 $w$，$omega(u, w)$ 与 $omega(v, w)$ 不同时为 $1$；各坐标相互独立，故不相邻的概率为 $(1 - p^2)^(|W|)$。容斥函数 $x |-> 1 - (1 - x)^m$ 的二阶余项可写成 $m x - m (m - 1) / 2 (1 - c)^(m - 2) x^2$（$0 < c < x$），因而当 $m x -> 0$ 时它与 $m x$ 渐近等价。
]

#definition[均匀随机置换的循环数据][
设 $alpha$ 为有限集，$sigma$ 为 $alpha$ 上的置换。$x$ 的循环长度 $l(sigma, x)$ 是使 $sigma^k (x) = x$ 的最小正整数 $k$；其循环轨道是 $lr(\{ y in alpha | sigma^m (x) = y "对某个" m in bb(Z) \})$，基数为 $l(sigma, x)$。记 $c_j (sigma)$ 为长度恰为 $j$ 的循环个数，$C(sigma) = sum_(j >= 1) c_j (sigma)$ 为循环总数。$alpha$ 上的均匀随机置换指全体置换上的均匀概率测度。
]

循环长度在取逆、共轭与重标号下不变，同一循环上的点循环长度相同，并且恒有柯西恒等式
$ sum_(x in alpha) l(sigma, x)^(-1) = C(sigma) . $
对均匀随机置换作积分即为对全体置换取平均。

#theorem[边际分布与循环长度的均匀性][
设 $sigma$ 在 $n = |alpha|$ 元集合上均匀分布。则对任意 $x, y in alpha$，
$ P(sigma(x) = y) = 1 / n , $
而对相异的 $x_1, x_2$ 与相异的 $y_1, y_2$，
$ P(sigma(x_1) = y_1 and sigma(x_2) = y_2) = 1 / (n (n - 1)) . $
又对 $1 <= k <= n$ 与 $x in alpha$，
$ P(l(sigma, x) = k) = 1 / n , $
从而 $E[l(sigma, x)] = (n + 1) / 2$，$E[l(sigma, x)^(-1)] = H_n / n$，其中 $H_n$ 为调和数。
]

#proof[
所述概率均由计数得到：恰有 $(n - 1)!$ 个置换使 $l(sigma, x) = k$，而在有限个点上指定单射取值后恰余 $(n - |s|)!$ 个置换。由此作循环收缩可得各阶矩。
]

不动点个数 $c_1(sigma)$ 满足 $P(c_1(sigma) = k) = 1 / k! sum_(j = 0)^(n - k) (-1)^j / j!$（$k <= n$），故 $E[c_1] = 1$，且当 $n >= 2$ 时 $E[c_1^2] = 2$；错排概率为 $sum_(j = 0)^n (-1)^j / j!$。循环总数的期望恰为 $H_n$，并夹在 $log(n + 1)$ 与 $1 + log n$ 之间。

#theorem[换位 Lipschitz 观测量上的集中][
设 $f$ 为置换群上的实值函数。若对任意换位 $tau$ 与任意 $sigma$ 都有 $abs(f(sigma tau) - f(sigma)) <= c$，则称 $f$ 为 $c$-换位 Lipschitz 的，用左乘换位刻画是等价的。则对均匀随机置换成立单侧 McDiarmid–Maurey 型指数集中不等式；特别地，对任意 $C >= 0$ 与 $epsilon > 0$，存在只依赖于 $C$ 与 $epsilon$ 的阈值，使任何有限集上的 $C$-换位 Lipschitz 观测量超出该阈值的概率不超过 $epsilon$。
]

#proof[
对中心化矩母函数作换位分解并逐次换位比较，再用 Markov 不等式；常数与底集大小无关。
]

这类性质对取负、数乘与相加封闭。不动点个数是 $2$-换位 Lipschitz 的，且常数 $2$ 不能换成 $1$。

#theorem[短循环规避与 Poisson 逼近][
记 $a_k (n) = P(c_1 (sigma) = dots.c = c_k (sigma) = 0)$，其中 $sigma$ 为 $n$ 元集合上的均匀随机置换。则当 $n > k$ 时
$ n a_k (n) = sum_(j = 0)^(n - k - 1) a_k (j) , $
当 $k < n <= 2 k + 1$ 时 $a_k (n) = 1 / n$，并且
$ abs(e^(H_k) a_k (n) - 1) <= 6 / floor((n - 1) / k)! , $
从而固定 $k$ 时 $a_k (n) -> e^(-H_k)$。更一般地，向量 $(c_1, ..., c_k)$ 的分布被独立 Poisson 乘积控制：其点质量不超过 $e^(H_k)$ 乘以参数为 $1/j$ 的独立 Poisson 乘积测度的点质量，两者的全变差距离则被一个显式的非增包络函数控制。
]

#proof[
精确的点质量来自循环收缩与 $(n - r)! / n!$ 型乘积公式，并由此得到二项矩恒等式
$ E product_(j = 1)^k binom(c_j (sigma), a_j) = product_(j = 1)^k 1 / (j^(a_j) a_j!) $
（要求 $sum_j j a_j <= n$）。再结合 Stein–Chen 型尾部估计与加权循环和的 Chernoff 界 $P(sum_j j C_j >= t b) <= e^(-1) (e / t)^t$，即得 Poisson 控制；全变差包络的对数渐近为 $log F(x) ~ - x log x$。
]

在 Poisson 一侧相应的 Buchstab 型估计为：若 $u = s / b > 1$，则 $abs(e^(H_b) a_b (s) - 1) <= 7 / 4 (e / u)^u / u$。

#proposition[无放回样本均值][
设 $E$ 为实内积空间，$X_1, dots, X_n in E$，$sigma$ 为 $n$ 个下标上的均匀随机置换。记
$ bar(X)_k (sigma) = 1 / k sum_(j < k) X_(sigma(j)) , quad bar(x) = 1 / n sum_(i < n) X_i . $
则对 $1 <= k <= n$ 有 $E[bar(X)_k] = bar(x)$，且
$ E norm(bar(X)_k - bar(x))^2 = (n - k) / (k (n - 1)) * 1 / n sum_(i < n) norm(X_i - bar(x))^2 . $
]

#proof[
将偏差按 $sigma(j) -$ 均值展开，交叉项由边际公式 $P(sigma(x) = y) = 1 / n$ 与两点边际公式求出。
]

把各前缀的方差相加，可得与经验方差成正比的精确恒等式：未归一化前缀和的方差之和为 $n (n + 1) / 6$ 倍经验方差，前缀均值的加权方差之和为 $(n + 1) / (6 n)$ 倍经验方差。独立均匀随机向量的乘积测度可沿任一坐标分裂为该坐标与其余坐标的乘积。

#definition[二项随机一致超图][
设 $V$ 有限，$k >= 1$。$k$-一致超图是 $V$ 的 $k$ 元子集组成的一个集合族，其全体共有 $2^(binom(|V|, k))$ 个。二项随机 $k$-一致超图是全体 $k$-一致超图上的概率测度，其中每个 $k$ 元集独立地以概率 $p$ 成为超边；当 $p = 1 / 2$ 时它就是均匀计数测度。
]

#theorem[图的情形与余度分布][
当 $k = 2$ 时，$V$ 上的简单图与 $2$-一致超图之间有保持相邻关系的自然双射，二项随机图沿此双射的推前正是二项随机 $2$-一致超图。设 $k >= 2$ 且 $x != y$，则点对 $lr(\{x, y\})$ 的余度，即同时含 $x$ 与 $y$ 的超边个数，服从二项分布
$ "Bin"(binom(|V| - 2, k - 2), p) , $
其期望为 $p binom(|V| - 2, k - 2)$。
]

#theorem[余度的一致集中][
设 $k >= 3$ 固定，$p in (0, 1]$，$delta > 0$。在 $n$ 个顶点上的二项随机 $k$-一致超图中，当 $n -> infinity$ 时，以趋于 $1$ 的概率，所有相异点对的余度同时与其期望的相对偏差不超过 $delta$。
]

#proof[
对单个点对应用两侧乘性 Chernoff 界
$ P(abs(X - p M) >= epsilon p M) <= 2 e^(- epsilon^2 p M / 3) $
（$epsilon in (0, 1]$，此限制是尖锐的），再对全部点对取并界。又
$ binom(n - 2, k - 2) = n^(k - 2) / (k - 2)! product_(r = 2)^(k - 1) (1 - r / n) , $
故该二项参数与 $n^(k - 2) / (k - 2)!$ 之比以 $O(1 / n)$ 的速度趋于 $1$，并界随 $n$ 增大而消失。
]

== 高斯二次型的谱矩与次高斯上尾

设 $A in bb(R)^(m times n)$，并记其 Gram 矩阵为 $Sigma = A^"T" A$。全文以 $norm(M)$ 表示矩阵的算子范数，以 $norm(x)_2$ 表示向量的欧氏范数。二次型 $norm(A x)_2^2 = chevron.l x, Sigma x chevron.r$ 的分布由 $Sigma$ 的谱完全决定。

#lemma[Gram 矩阵的谱矩][$Sigma$ 的全部特征值之和等于 $op("tr")(Sigma)$，特征值的上确界范数等于 $norm(Sigma)$。]

#proof[前一等式是迹的谱分解，后一等式由实对称矩阵的谱定理给出。]

因此，二次型的典型大小由迹控制，而单个方向上可能出现的最大涨落由算子范数控制；下面所有尾界都只用这两个量。

独立标准高斯变量的二次—线性型给出全部估计的原型。设 $z_1, dots, z_n$ 相互独立且均服从 $cal(N)(0, 1)$，$alpha_i >= 0$，$beta_i in bb(R)$。

#theorem[高斯二次—线性型的指数矩界][在上述记号下，对一切使指数矩有限的 $s >= 0$，
$ bb(E) exp(s sum_i (alpha_i z_i^2 + beta_i z_i)) $
不超过一个由 $alpha$、$beta$ 与 $s$ 显式给出的有限量；其对数即累积量生成函数，同样有显式上界。多维形式为：若 $z ~ cal(N)(0, I_n)$，$A in bb(R)^(m times n)$，$w in bb(R)^m$，且 $gamma >= 0$ 满足 $2 norm(A^"T" A) gamma < 1$，则
$ bb(E) exp(gamma (norm(A z)_2^2 + chevron.l w, A z chevron.r)) $
有由 $A$、$w$ 与 $gamma$ 显式给出的上界。]

#proof[逐坐标计算高斯积分并对线性项配方，再对权重求和；多维情形经 $Sigma$ 的谱分解归约为一维情形。]

对指数矩作 Markov 估计并优化参数，即得相应的上尾不等式。

#theorem[加权 $chi^2_1$ 与各向同性高斯二次型的上尾][设 $q_i$ 相互独立且服从 $chi^2_1$，$gamma_i >= 0$。则对任意 $t >= 0$，存在由权重向量显式给出的偏差量 $Delta(t)$，使
$ bb(P)[sum_i gamma_i q_i > sum_i gamma_i + Delta(t)] <= e^(-t). $
特别地，若 $X$ 是 $bb(R)^n$ 上中心各向同性的高斯随机向量，$Sigma = A^"T" A$，则对任意 $t >= 0$，
$ bb(P)[norm(A X)_2^2 > op("tr")(Sigma) + Delta(t)] <= e^(-t), $
其中 $Delta(t)$ 只通过 $op("tr")(Sigma)$ 与 $norm(Sigma)$ 依赖于 $A$，因而界与维数无关。]

#proof[前一断言由二次—线性型的指数矩界作 Markov 估计得到；后一断言把 $norm(A X)_2^2$ 按 $Sigma$ 的特征方向分解为独立的加权 $chi^2_1$ 之和。]

将高斯情形推广到矩母函数被高斯控制的随机向量。

#definition[次高斯随机向量][设 $X$ 是取值于 $bb(R)^n$ 的随机向量，$mu in bb(R)^n$，$sigma >= 0$。称 $X$ 具有以 $mu$ 为均值替代、参数为 $sigma$ 的次高斯矩母函数，若对一切 $alpha in bb(R)^n$，
$ bb(E) exp(chevron.l alpha, X - mu chevron.r) <= exp(frac(sigma^2 norm(alpha)_2^2, 2)). $
]

该条件等价于每个方向上的投影 $chevron.l alpha, X chevron.r$ 都是参数为 $sigma norm(alpha)_2$ 的一维次高斯随机变量。

#theorem[次高斯正半定二次型的上尾不等式][设 $X$ 具有参数为 $sigma$、均值替代为 $mu$ 的次高斯矩母函数，$Sigma = A^"T" A$。若 $eta >= 0$ 满足 $2 sigma^2 norm(Sigma) eta < 1$，则 $bb(E) exp(eta norm(A X)_2^2)$ 不超过以 $sigma^2 Sigma$ 为协方差的高斯向量的同一指数矩，并可化为只含 $Sigma$、$mu$、$sigma$ 与 $eta$ 的显式闭式。相应地，对任意 $t >= 0$，
$ bb(P)[norm(A X)_2^2 > op("tr")(Sigma) + Delta(t)] <= e^(-t), $
其中 $Delta(t)$ 由 $op("tr")(Sigma)$、$norm(Sigma)$、$sigma$ 与 $mu$ 显式给出，不依赖于维数。当 $mu = 0$ 且 $sigma = 1$ 时，此界恰为各向同性高斯情形的上尾界。]

#proof[将 $A X$ 沿 $Sigma$ 的特征方向分解，用方向次高斯性把每个坐标的二次指数矩与相应高斯坐标比较，再对 $eta$ 作 Markov 估计并优化参数。]

作为特例，若 $x_1, dots, x_n$ 相互独立、均值为零且几乎必然取值于 $[-1, 1]$（特别地，Rademacher 变量），则相应的二次型上尾界同样成立。

#example[正例与反例][二维各向同性高斯随机向量满足参数为 $1$、均值替代为 $0$ 的次高斯矩母函数条件，而具有单位尺度拉普拉斯分布的随机向量不满足任何有限参数的条件。在 $bb(R)^2$ 上取 $A = I_2$ 时，高斯二次型的上尾不等式在非平凡的偏差范围内成立。]

== 二元 copula：测度、逼近与不对称性

记 $I = lr([0, 1])$。#definition[二元 copula][函数 $C : I times I -> bb(R)$ 称为二元 copula，若 $C(u, 0) = C(0, v) = 0$，$C(u, 1) = u$，$C(1, v) = v$，且对任意 $a_1 <= a_2$、$b_1 <= b_2$ 有矩形体积
$ V_C lr([a_1, a_2] times [b_1, b_2]) = C(a_2, b_2) - C(a_2, b_1) - C(a_1, b_2) + C(a_1, b_1) >= 0. $]

二增性的验证可归结为局部条件。#theorem[二增性的判据][设 $C$ 在 $I^2$ 上联合连续。若对每个 $0 < epsilon < 1/2$，$V_C$ 在内部方块 $lr([epsilon, 1 - epsilon])^2$ 的每个子矩形上非负，则 $V_C$ 在 $I^2$ 上处处非负。矩形体积对有限网格具有可加性，故只需在边长小于 $delta$ 的子矩形上验证。若 $C$ 光滑且混合偏导 $frac(partial^2 C, partial a partial b) >= 0$，或更一般地 $a |-> C(a, b)$ 连续且 $partial_a C(a, b_1) <= partial_a C(a, b_2)$，则相应的二增性成立。]

每个 copula 带有规范概率测度。设 $lambda_I$ 为 $I$ 上的均匀概率测度，$K(u, dot)$ 是 $C$ 的正则条件分布核，即 $K(u, dot)$ 为 $I$ 上的分布函数、$u |-> K(u, v)$ 可测且 $integral_0^u K(x, v) dif x = C(u, v)$，令 $Q_u$ 为其广义逆。#theorem[规范测度][映射 $(u, t) |-> (u, Q_u(t))$ 把 $lambda_I times lambda_I$ 推前为 $bb(R)^2$ 上的概率测度 $mu_C$；其二元分布函数处处等于 $C$，其两个边缘均为 $lambda_I$，且 $C |-> mu_C$ 是单射。反之，分布函数等于 $C$ 的概率测度必为 $mu_C$。独立 copula 的规范测度是乘积测度，上 Fréchet 界 $M$ 的规范测度是对角映射的推前。]

对 $I$ 的有限分拆 $0 = u_0 <= u_1 <= dots <= u_n = 1$、置换 $pi in S_n$ 及定向 $omega_i in plus.minus 1$，$M$-洗牌是把正方形按水平分拆切成 $n$ 条、依 $pi$ 重排竖条并按 $omega$ 定向所得的 copula。在网格顶点处其值为满足 $i < p$ 且 $pi i < q$ 的各条长度之和，与定向无关；第 $(p, q)$ 个网格矩形上的体积当 $pi p = q$ 时等于该条长度，否则为 $0$。恒等置换与全正定向给出 $M$，反序置换与全负定向给出下界 $W$。洗牌类对转置、生存变换与两个反射封闭，相应操作只改变分拆、置换与定向。

双随机矩阵给出另一类显式 copula。若 $m times m$ 矩阵 $A$ 非负且各行各列之和为 $1 slash m$，则 $cal(C)_A (u, v) = sum_(i j) A_(i j) ell_(m, i)(u) ell_(m, j)(v)$ 是 copula，其中 $ell_(m, i)(u)$ 为第 $i$ 个网格单元被覆盖的比例。#theorem[棋盘逼近][对任意 copula $C$ 与 $m >= 1$，由 $C$ 在 $m$ 等分网格上的矩形体积构成的矩阵给出 copula $B_m (C)$，它在全部 $(m + 1)^2$ 个网格顶点上与 $C$ 相等，且对一切 $u, v in I$ 有 $abs(B_m (C)(u, v) - C(u, v)) <= 2 slash m$。因此 $B_m (C)$ 一致收敛于 $C$。]

高斯 copula 是另一个显式族：$rho in (-1, 1)$ 时由二元标准正态分布经 Sklar 定理得到，其密度满足 Sklar 分解式，$rho = 0$ 时退化为独立 copula，且参数由 copula 唯一确定。copula 上有八阶二面体群的作用，由两个反射、转置与生存变换生成，其中每个作用都是上确界范数等距，而 copula 全体在该范数下紧。

记 $hat(C)$ 为生存 copula。#theorem[不对称度量的极值][令 $mu_T (C) = sup_(u, v) abs(C(u, v) - C(v, u))$，$mu_R (C) = sup_(u, v) abs(C(u, v) - hat(C)(u, v))$。则对每个 $u, v in I$，
$ sup_C abs(C(u, v) - C(v, u)) = min(u, v, 1 - u, 1 - v, abs(u - v)), $
$ sup_C abs(C(u, v) - hat(C)(u, v)) = min(u, v, 1 - u, 1 - v, max(abs(u - v), abs(u + v - 1))). $
两者都是关于一致范数的 $2$-Lipschitz 泛函，其值域恰为 $lr([0, 1/3])$，且上界由序数和 $C_(1/3)$ 及其反射取到。]

对角截面 $delta_C (u) = C(u, u)$ 满足 $delta(0) = 0$、$delta(1) = 1$、$delta(u) <= u$、单调且 $delta(u_2) - delta(u_1) <= 2 (u_2 - u_1)$；反之满足这些条件的函数都是某个对称 copula 的对角线，$K_delta (u, v) = min(min(u, v), (delta(u) + delta(v)) / 2)$ 即为一例。尾依赖系数由 $C(u, u) / u$ 在 $0$ 处的极限定义：Clayton copula 的下尾依赖系数为 $2^(-1 slash theta)$，其生存 copula 则上尾依赖而下尾独立。序自同构 $psi$ 给出 $I$ 上的伪乘积 $a dot.o_psi b = psi(psi^(-1)(a) psi^(-1)(b))$ 与扭曲 $C_psi (u, v) = psi(C(psi^(-1)(u), psi^(-1)(v)))$，后者在二增时为 copula；幂律型与指数型的 $psi$ 分别决定尾依赖系数的幂律变换与湮灭。平面测度的 Kendall 分布函数在边缘无原子时只依赖于其 Sklar copula，并可由积分恢复 Kendall 的 $tau$。

对边缘任意的二元概率测度，Rüschendorf 的分布变换 $x, theta |-> pi((-infinity, x)) + theta pi(lr(\{x\}))$ 关于 $(x, theta)$ 可测且在 $pi times lambda_I$ 下均匀，由此得到一般 Sklar 定理：任何二元 Borel 概率测度都有 copula 表示，且这样的 copula 在边缘分布值域的闭包乘积上唯一；边缘无原子时即通常的 Sklar copula，而离散情形确有多个 copula。在 $bb(R)^2$ 上取欧氏二次 Wasserstein 距离，则其平方等于所有耦合的二次输运代价的下确界且可取到；反射与转置是等距，$M$ 与 $W$ 之间的平方距离为 $1/3$。边缘无原子的两个随机变量同单调当且仅当其 Sklar copula 为 $M$，反单调当且仅当为 $W$。

#theorem[Markov 乘积与 Fuglede 恒等式][定义 $(C * D)(u, v) = integral_0^1 partial_2 C(u, t) partial_1 D(t, v) dif t$。则 $M$ 是单位元、独立 copula 是零元，$W$ 的作用为反射，且 $(C * D)^top = D^top * C^top$。变换 $Psi(C) = C^top * C$ 总是对称 copula，满足 $u^2 <= Psi(C)(u, u)$，而 Fuglede 恒等式断言 Chatterjee 型的回归依赖系数等于 $Psi(C)$ 的 Spearman 脚规则。]

== 阿基米德 Copula 的生成元与参数族

设 $phi$ 是 $[0, 1]$ 上的连续严格递减函数，满足 $phi(1) = 0$；若 $phi$ 还在 $[0, 1]$ 上为凸函数，则称 $phi$ 为有限阿基米德生成元。其截断伪逆定义为 $phi^([-1])(s) = inf lr(\{ u in [0, 1] | phi(u) <= s \})$，相应的二元运算是 $C_phi (u, v) = phi^([-1])(phi(u) + phi(v))$。伪逆与 $phi$ 构成 Galois 联络：$phi^([-1])(s) <= u$ 当且仅当 $phi(u) <= s$；凸性在这一对应下互相转移。运算 $C_phi$ 满足结合律，且在把 $phi$ 换成正数倍 $c phi$ 时保持不变。

#theorem[Schweizer–Sklar 凸性定理][设 $phi$ 为有限阿基米德预生成元，则 $C_phi$ 是二元 Copula 当且仅当 $phi$ 在 $[0, 1]$ 上为凸函数。]

#proof[必要性来自 Copula 的二维递增性与边界条件；充分性由伪逆的 Galois 联络把体积不等式化为 $phi$ 的凸性不等式。]

严格的 Laplace 型生成元是 $[0, infinity)$ 上的连续、严格递减凸函数 $psi$，满足 $psi(0) = 1$ 且 $lim_(s -> infinity) psi(s) = 0$。此时 $psi$ 在 $(0, 1]$ 上有反函数 $psi^(-1)$，令 $A_psi (u, v) = psi(psi^(-1)(u) + psi^(-1)(v))$，并在任一坐标为 $0$ 时取 $0$。这样得到的 Copula 对称、可结合，在 $(0, 1]^2$ 上严格为正，并在对角线上满足 $A_psi (u, u) < u$（$0 < u < 1$）。若 $psi$ 二阶可微，则其混合二阶偏导为

$ frac(psi'' (s_0 + t_0), psi' (s_0) psi' (t_0)) $

其中 $s_0 = psi^(-1)(u_0)$，$t_0 = psi^(-1)(v_0)$。

标准族给出这一构造的具体例子：指数生成元 $psi(s) = exp(-s)$ 产生独立 Copula；$phi(u) = 1 - u$ 产生 Fréchet–Hoeffding 下界；$phi(u) = 1 - u^2$ 严格凹，故不产生 Copula。上界则无论由有限生成元还是严格 Laplace 型生成元都不能产生。

#theorem[参数族的显式形式与序][Clayton 族 $psi_("Cl", theta)(s) = (1 + theta s)^(-1\/theta)$（$theta > 0$）、Frank 族与 Gumbel–Hougaard 族 $psi_("GH", theta)(s) = exp(-s^(1\/theta))$（$theta >= 1$）均为严格 Laplace 型生成元；它们在 $(0, 1]^2$ 上分别取值 $lr((u^(-theta) + v^(-theta) - 1)^(-1\/theta))$、$lr(-theta^(-1) log lr((1 + (exp(-theta u) - 1)(exp(-theta v) - 1)/(exp(-theta) - 1))))$ 与 $exp(-lr(((-log u)^theta + (-log v)^theta)^(1\/theta)))$，并随参数递增而按一致性序严格递增。Gumbel–Barnett 族 $psi_("GB", theta)(s) = exp((1 - exp s)\/theta)$ 恰在 $0 < theta <= 1$ 时为严格 Laplace 型生成元，此时 $C_("GB", theta)(u, v) = u v exp(-theta log u log v)$，随参数严格递减，并在 $theta -> 0^+$ 时逐点收敛于独立 Copula。]

#proof[各族的凸性由二阶导数的符号直接验证，Gumbel–Barnett 的参数界是精确的。单调性由下文的次可加比较准则统一给出。]

Clayton 与 Frank 族严格位于独立 Copula 之上、Fréchet–Hoeffding 上界之下；Gumbel–Barnett 族则严格位于独立 Copula 之下、下界之上。Gumbel–Hougaard Copula 在 $theta = 1$ 时退化为独立 Copula，其上尾相关系数为 $2 - 2^(1\/theta)$，相应的 Kendall 统计量为 $(theta - 1)\/theta$。

高维情形需要更精细的单调性。称 $psi$ 在 $(0, infinity)$ 上为 $d$-单调的，若它 $d - 2$ 次可微、各阶导数交错非负，且最高阶带符号导数单调递减；完全单调函数对一切 $d >= 2$ 都是 $d$-单调的。若 $psi$ 在 $[0, infinity)$ 上连续、$psi(0) = 1$、趋于 $0$ 且在正半轴上 $d$-单调，则称其为 $d$ 维阿基米德生成元。令 $psi^(-1)(v) = inf lr(\{ x >= 0 | psi(x) <= v \})$，并定义

$ C_psi (u_1, dots, u_d) = psi lr((sum_(i=1)^d psi^(-1)(u_i))) $

任一坐标为 $0$ 时取 $0$。

#theorem[多维阿基米德 Copula][每个 $d$ 维阿基米德生成元按上式产生一个 $d$ 维 Copula；该 Copula 关于坐标置换不变，且其边缘分布由把其余坐标置为 $1$ 得到。若 $psi_2^(-1) compose psi_1$ 在 $[0, infinity)$ 上超可加，则 $C_(psi_1) <= C_(psi_2)$。]

#proof[充分性由 $d$ 单调性给出的符号交错前向差分不等式保证体积非负；比较准则把 $C_(psi_1) <= C_(psi_2)$ 化为超可加不等式。]

阿基米德生成元在正半轴上严格递减，其广义逆在 $(0, 1]$ 上连续且严格递减。多维 Clayton、Frank 与 Gumbel–Hougaard 生成元在各自参数范围内完全单调，因而对一切维数产生 Copula，并随参数递增而按一致性序递增；截断幂形式 $lr((max(1 + gamma t, 0))^(-1\/gamma))$ 在 $-1\/(d - 1) <= gamma < 0$ 时仍为 $d$-单调，这一界是精确的。分段线性函数 $max(1 - t, 0)$ 是二维生成元，但因在 $t = 1$ 处不可微而并非三维单调。

作为对照，Ali–Mikhail–Haq 族在二维有非阿基米德形式的显式表达式：$C^("AMH")_delta (u, v) = u v \/ (1 + delta (1 - u)(1 - v))$，$delta in [-1, 1]$，其中 $delta = -1$ 时补充约定 $C^((-1))(0, 0) = 0$。其分母在参数区间上非负，且除 $delta = -1$ 且 $u v = 0$ 外严格为正。

#proposition[Ali–Mikhail–Haq 族的性质][Ali–Mikhail–Haq 族在 $delta = 0$ 时退化为独立 Copula，对坐标交换对称，并按参数严格递减：当 $-1 <= delta_1 < delta_2 <= 1$ 时 $C^("AMH")_(delta_2) < C^("AMH")_(delta_1)$。参数为负时该族位于独立 Copula 之上，参数为正时位于其下。其多维生成元 $psi_("AMH", gamma)(t) = (1 - gamma)\/(exp t - gamma)$ 在 $0 <= gamma < 1$ 时完全单调，所得多维 Copula 随参数递增。]

#proof[平面矩形体积经多重仿射的角点化简逐角验证；参数单调性由分母对 $delta$ 的单调性得到，多维情形则应用超可加比较准则。]

== 遍历分解、次可加遍历定理与条件期望的格论

设 $(Omega, cal(B))$ 为标准 Borel 空间，$T : Omega -> Omega$ 保持有限测度 $mu$，记 $cal(I)_T$ 为 $T$-不变可测集生成的 $sigma$-代数。$mu$ 关于 $cal(I)_T$ 的正则条件概率给出 $mu$ 的遍历分解。

#definition[遍历分量与遍历混合测度][记 $kappa_(mu,T)(omega, B)$ 为 $mu$ 关于 $cal(I)_T$ 的正则条件概率在 $omega$ 处的纤维，并令 $pi_(mu,T)$ 为 $mu$ 沿把 $omega$ 送到该纤维的映射在概率测度空间 $cal(P)(Omega)$ 上诱导的推前测度。]

#theorem[遍历分解定理][对 $mu$-几乎处处的 $omega$，纤维 $kappa_(mu,T)(omega, B)$ 是 $T$-不变的遍历概率测度，并且
$ mu(A) = integral_Omega kappa_(mu,T)(omega, A) dif mu(omega) quad (A in cal(B)). $
若 $pi$ 是 $cal(P)(Omega)$ 上几乎处处取遍 $T$-不变遍历概率测度的概率测度，且其重心等于 $mu$，则 $pi = pi_(mu,T)$。特别地，$T$ 关于 $mu$ 遍历当且仅当 $pi_(mu,T)$ 是 Dirac 测度。]

#proof[纤维的轨道不变性来自条件期望与 $T$ 的交换，纤维的遍历性则由它在 $cal(I)_T$ 上的条件概率只能取 $0$ 或 $1$ 得出；重心的唯一性是遍历测度凸分解的唯一性。]

把动力系统编码成过程：若 $g : Omega -> alpha$ 可测，则 $X_n(omega) = g(T^n omega)$ 严格平稳，而当 $T$ 遍历时该过程也遍历。在有限测度空间上，称坐标几乎处处可测的过程 $X : bb(N) -> Omega -> alpha$ 严格平稳，若其轨道律在单侧移位下不变；若移位关于轨道律遍历，则称过程遍历。平稳性与遍历性都对可测滑动块因子编码封闭，可交换过程必严格平稳，而独立同分布序列必遍历。逐点遍历定理断言：若 $f : alpha -> bb(R)$ 可测且 $f compose X_0$ 可积，则 $frac(1, n) sum_(k < n) f(X_k (omega))$ 几乎处处收敛到条件期望，过程遍历时收敛到常数 $integral f(X_0) dif mu$，并且同时在 $L^1$ 中收敛。

双侧情形以 $bb(Z) -> alpha$ 上的可逆移位为基础：时间反转与滑动块因子保持严格平稳性与遍历性，独立同分布的双侧 Bernoulli 移位遍历，而单侧过程在标准 Borel 状态空间上可完备化为保持相应性质的双侧过程。遍历的双侧过程满足 Banach 值的 Cesàro 强律：若 $f$ 取值于实 Banach 空间且 $f(Z_0)$ 可积，则 $frac(1, n) sum_(k < n) f(Z_k (omega))$ 几乎处处收敛到 $integral f(Z_0) dif mu$。

过程的相依性有逐级增强的刻画。记 $alpha_X(r)$ 为 Rosenblatt 强混合系数，即过去 $sigma$-代数中的事件 $A$ 与滞后 $r$ 的将来 $sigma$-代数中的事件 $B$ 的 $abs(P(A inter B) - P(A) P(B))$ 的上确界；$alpha_X(m+1) = 0$ 等价于 $m$-依赖。$phi$-混合与 $psi$-混合分别用条件概率比与乘法比定义。

#proposition[弱相依与光滑化][若 $Y$ 关于过去 $sigma$-代数可测、$Z$ 关于滞后 $r$ 的将来 $sigma$-代数可测，且二者绝对值均不超过 $1$，则
$ abs(op("cov")(Y, Z)) <= 4 alpha_X(r). $
反之，Doukhan–Louhichi 意义下的 $alpha$-混合界蕴含 $alpha_X(r) <= alpha(r)$。此外，块最大值示性函数的分段线性光滑化在 $ell^1$ 距离下是 $1/u$-Lipschitz 的，其 Lipschitz 常数与块长无关，而 $L^1$ 逼近误差不超过 $s (F(v+u) - F(v))$，其中 $F$ 为边际分布函数。]

平稳 $phi$-混合过程的词柱测度呈指数衰减。平稳实过程的遍历性还由 Parzen 特征函数判别法刻画，由此得到 Maruyama–Itô 定理：自协方差趋于零的平稳中心化高斯序列遍历。空间情形中，有限维实内积空间上带标记的平稳 Poisson 随机测度，其空间移位关于 Poisson 律强混合，因而遍历并满足不变事件的 0-1 律。

#definition[次可加上循环与渐近时间常数][序列 $F : bb(N) -> Omega -> bb(R)$ 称为 $T$ 上的可积次可加上循环，如果每个 $F_n$ ($n >= 1$) 关于 $mu$ 可积，且
$ F_(m+n)(omega) <= F_m(omega) + F_n(T^m omega) $
对 $mu$-几乎处处的 $omega$ 成立。其渐近时间常数定义为 $gamma(F, mu) = inf_(n >= 1) frac(1, n) integral F_n dif mu$。]

#theorem[Kingman 次可加遍历定理][设 $T$ 保持有限测度 $mu$，$F$ 为 $T$ 上的可积次可加上循环，且归一化期望 $frac(1, n) integral F_n dif mu$ 有下界。则存在 $cal(I)_T$-可测函数 $F_*$，使得 $frac(F_n(omega), n) -> F_*(omega)$ 对 $mu$-几乎处处的 $omega$ 成立，且该收敛在 $L^1(mu)$ 中也成立；此外
$ integral F_* dif mu = gamma(F, mu), quad F_* <= frac(1, n) mu[F_n | cal(I)_T] quad (n >= 1). $
若 $T$ 遍历，则 $F_* = gamma(F, mu)$ 几乎处处。]

#proof[先减去 $F_1$ 的 Birkhoff 和，把 $F$ 化为非正的次可加上循环，再用贪婪的有限时域分块铺砌证明非正情形的几乎处处收敛与 $L^1$ 收敛；极限函数的不变可测性来自分块分解的渐近不变性。]

这一结论可延拓到取值于 $[-infinity, infinity)$ 的上循环：以斜率 $-M$ 作下截断，再取各截断极限函数的下确界即得广义极限；对可逆保测变换，时间反转上循环给出正向与反向极限的同一性。特别地，可积观测 $f$ 满足 $f(T^n omega) / n -> 0$ 几乎处处，这一现象也由 Tiozzo 的次线性跟踪引理给出。Liggett 的双指标次可加阵列去掉了不变性假设：在概率空间上，若 $X_(m,n)$ 可测、次可加且行分布平稳，则 $X_(0,n) / n$ 几乎处处收敛到扩展实数常数 $inf_n tilde(bb(E))[X_(0,n)] / n$。

#corollary[Furstenberg–Kesten 定理][设 $V$ 为非平凡赋范空间，$A : Omega -> op("Aut")(V)$ 为强可测的可逆连续线性算子族，$A^((n))(omega) = A(T^(n-1) omega) compose dots compose A(omega)$，并设 $log norm(A)$ 与 $log norm(A^(-1))$ 可积。则 $frac(1, n) log norm(A^((n))(omega))$ 几乎处处收敛到 $cal(I)_T$-可测的顶 Lyapunov 指数 $lambda_1(omega)$，并在 $L^1(mu)$ 中收敛；$T$ 遍历时 $lambda_1$ 几乎处处等于常数 $gamma$。]

#proof[对数范数序列 $F_n = log norm(A^((n)))$ 是可积次可加上循环，而由逆算子的范数估计可得归一化期望有下界，于是结论由 Kingman 定理给出。]

最后是条件期望的格论。设 $E$ 为 Dedekind 完备的实向量格，$e >= 0$ 为弱序单位，$T : E -> E$ 为严格正、序连续、幂等且保单位的线性算子，则称 $(E, e, T)$ 为条件 Riesz 三元组；其值域是序理想，并在主序理想上满足平均性质。以 $e$ 的正交单位分解作局部截面并按共同加细取商，得到 $E$ 的泛完备化 $E^u$；它是 Dedekind 完备且侧完备的交换 $f$-代数，而 $E$ 序连续地嵌入其中成为主序理想。

#theorem[Riesz 空间上的 $L^p(T)$ 理论][设 $(E, e, T)$ 为条件 Riesz 三元组，$hat(T)$ 为 $T$ 在 $L^1(T)$ 上的延拓。则 $(L^1(T), 1, hat(T))$ 仍是条件 Riesz 三元组，且关于 $hat(T)$ 是泛完备的。令
$ norm(f)_(T,p) = hat(T)_+(abs(f)^p)^(1/p), quad norm(f)_(T,infinity) = inf { u in "ran"(hat(T)) | abs(f) <= u }, $
则对 $f in L^infinity(T)$、$g in L^1(T)$ 有 $abs(hat(T)(f g)) <= norm(f)_(T,infinity) norm(g)_(T,1)$；若 $f, g in L^infinity(T)$ 对所有 $1 < q$ 满足 $norm(f)_(T,q) = norm(g)_(T,q)$，则 $norm(f)_(T,infinity) = norm(g)_(T,infinity)$。]

#proof[正部延拓由下逼近的单调极限构造，$L^1(T)$ 的完备性来自 $E^u$ 的 Dedekind 完备性与序连续性；Hölder 型估计由 $E^u$ 正锥上的实幂演算与 Young 不等式推出。]

遍历 Markov 链的理论与上述结构平行：不可约平稳链的移位遍历，其不变概率测度唯一，且满足几乎处处的强大数定律；一般地，任意初始分布下的强大数定律等价于有界处处调和函数恒为常数，这一条件还给出 Poisson 方程解的中心极限定理。

== 极值吸引域、重尾正则变化与 GARCH 波动率

设 $mu$ 为 $bb(R)$ 上的 Borel 概率测度，其生存函数记为 $bar(F)(x) = mu((x, infinity))$，右端点记为 $x_F$。若独立同分布样本的最大值经线性规范化后依分布收敛于某个非退化分布，则称 $mu$ 属于该分布的最大吸引域。

#definition[典型极值分布][
标准 Gumbel 分布的分布函数为 $e^(-e^(-x))$，右端点为 $+infinity$。指数为 $alpha > 0$ 的典型 Fréchet 分布，其分布函数在 $(0, infinity)$ 上为 $e^(-x^(-alpha))$，在 $(-infinity, 0]$ 上为 $0$，右端点为 $+infinity$。典型反 Weibull 分布的分布函数在 $(-infinity, 0)$ 上为 $e^(-(-x)^alpha)$，在 $[0, infinity)$ 上为 $1$，右端点为 $0$。形状参数为 $xi != 0$ 的单位尺度广义 Pareto 分布，在 $z >= 0$ 且 $1 + xi z > 0$ 处的生存函数为 $(1 + xi z)^(-1/xi)$。
]

若 $mu$ 属于形状参数非零的极值分布吸引域，则存在全局正的尺度函数 $sigma$，使超阈值生存比 $bar(F)(u + sigma(u) y) / bar(F)(u)$ 在紧集上一致收敛于广义 Pareto 生存函数，并满足尺度上链关系 $sigma(u + sigma(u) t) / sigma(u) -> 1 + xi t$。此外，上分位数 $mu^(-1)(1 - 1/n)$ 恒收敛于右端点。

Fréchet 部分由 Potter 界与独立和的尾等价得到，反 Weibull 部分经反射与倒数变换化归前者。

#theorem[Gnedenko 吸引域定理][
设 $alpha > 0$。$mu$ 属于典型 Fréchet 分布的最大吸引域，当且仅当 $bar(F)$ 以指数 $-alpha$ 正则变化；等价地，可用上分位数的幂律刻画。$mu$ 属于典型反 Weibull 分布的最大吸引域，当且仅当 $x_F < infinity$ 且函数 $u |-> bar(F)(x_F - 1/u)$ 以指数 $alpha$ 正则变化；等价地，可用上分位数的间隔刻画。
]

例如参数为 $(x_0, alpha)$ 的 Pareto 分布，生存函数为 $(x_0/x)^alpha$（$x >= x_0$），取 $a_n = x_0 n^(1/alpha)$、$b_n = 0$ 即属于典型 Fréchet 分布的最大吸引域；区间 $[a, b]$ 上的连续均匀分布取 $gamma_n = (b - a)/n$、$b_n = b$ 即属于指数为 $1$ 的典型反 Weibull 分布的最大吸引域。二者把两个吸引域分开：Pareto 分布不属于任何典型反 Weibull 分布的吸引域，均匀分布不属于任何典型 Fréchet 分布的吸引域。

#definition[多元正则变化][
设 $iota$ 为有限非空指标集，在 $bb(R)^iota$ 上取上确界范数 $norm(x) = max_(i in iota) abs(x_i)$，记 $S$ 为其单位球面。称随机向量 $R$ 以指数 $alpha > 0$ 多元正则变化，若存在 $S$ 上的概率测度 $Theta$，使对每个 $x > 0$ 与 $S$ 上的每个连续函数 $f$，
$ (bb(E)[f(R / norm(R)) bb(1)_(norm(R) > x t)]) / (bb(P)(norm(R) > t)) -> x^(-alpha) integral_S f dif Theta quad (t -> infinity). $
]

径向投影 $x |-> x / norm(x)$ 在原点处取常值向量，给出极分解 $norm(x) pi(x) = x$，且可测并在原点之外连续。由此，范数尾 $t |-> bb(P)(norm(R) > t)$ 必以指数 $-alpha$ 正则变化，上述定义等价于归一化角测度在紧球面上的弱收敛；对任意连续的正一齐次泛函 $g$，超阈值概率与范数尾之比收敛于 $x^(-alpha) integral_S (g^+(theta))^alpha dif Theta$。独立同分布正则变化变量的有限线性组合仍多元正则变化，其谱测度是原子位于各列球面投影上的有限原子测度。

正则变化尾保证 $abs(xi)^delta$ 对每个 $delta in (0, alpha)$ 可积，而系数满足 $0 < delta <= beta$ 与 $sum_u abs(psi_u)^delta < infinity$ 时自动有 $sum_u abs(psi_u)^beta < infinity$。

#theorem[无穷移动平均的单大跳尾渐近][
设 $(xi_u)_(u in iota)$ 独立同分布，其双侧尾以指数 $-alpha$ 正则变化，上尾平衡比 $p = lim_(t -> infinity) bb(P)(xi_u > t) / bb(P)(abs(xi_u) > t)$ 存在，且 $sum_u abs(psi_u)^delta < infinity$ 对某个 $delta in (0, alpha) inter (0, 1]$ 成立。则级数 $Z = sum_u psi_u xi_u$ 几乎必然绝对收敛，且
$ (bb(P)(abs(Z) > x)) / (bb(P)(abs(xi_0) > x)) -> sum_u abs(psi_u)^alpha quad (x -> infinity). $
右尾与左尾的相应极限分别为 $p$ 与 $1-p$ 乘以同一和。
]

#proof[绝对收敛由分数阶矩的可积性与可数项截断得到；尾渐近先对有限和应用单大跳原理，再令截断集趋于全指标集，Chernoff–Potter 界保证余项可忽略。]

特别地，只要有一个系数非零，$Z$ 的双侧尾仍以指数 $-alpha$ 正则变化；系数不超过 $1$ 时有统一的 Chernoff–Potter 上界。

设 $(xi_v)_(v in bb(Z))$ 独立同分布，因子 $A_v = alpha_1 xi_v^2 + beta_1$。因果 GARCH(1,1) 的平方波动率为永续级数 $Z_v^2 = alpha_0 (1 + sum_(k=0)^infinity product_(j=0)^k A_(v-1-j))$，波动率为 $Z_v = sqrt(Z_v^2)$。若存在 $s in (0, 1]$ 使 $bb(E)[A_0^s] < 1$，或 Kesten 的对数漂移条件 $bb(E)[op("log") A_0] < 0$ 成立，则该级数对所有 $v$ 几乎必然收敛，过程满足递推 $Z_v^2 = alpha_0 + A_(v-1) Z_(v-1)^2$ 并严格平稳。

#theorem[GARCH(1,1) 波动率的 Kesten–Goldie 尾渐近][
设 $A_0 > 0$，$bb(E)[op("log") A_0] < 0$，且存在 $kappa_0 > 0$ 使 $bb(E)[A_0^(kappa_0)] in (1, infinity)$。则方程 $bb(E)[A_0^s] = 1$ 在 $(0, kappa_0)$ 中有唯一解 $alpha$，并且存在常数 $c_1, c_2 > 0$ 使
$ x^alpha bb(P)(Z_0^2 > x) -> c_1, quad x^(2 alpha) bb(P)(Z_0 > x) -> c_2 quad (x -> infinity). $
]

#proof[令 $nu$ 为 $op("log") A_0$ 在权重 $A_0^alpha$ 下的倾斜分布，则指数化尾函数满足更新方程 $r(t) = g(t) + integral r(t - z) dif nu(z)$，其中强迫项非负、可积且积分严格为正；由关键更新定理即得极限。]

长度为 $2m+1$ 的块满足展开式 $Z_(-m+k)^2 = (R_k^m)^2 Z_(-m)^2 + W_k^m$，前向乘积块与初始值独立且具有所需有限阶矩。以 $norm(R^m)^(2 alpha)$ 加权的角分布给出块谱测度 $Theta^m$；加权 Breiman 定理给出块向量的多元正则变化，范数尾比收敛于 $bb(E)[norm(R^m)^(2 alpha)]$，归一化角积分收敛于 $x^(-2 alpha) integral phi dif Theta^m$。在分数阶矩压缩与创新密度严格为正时，平稳波动率过程是几何强混合的，证明用 Foster–Lyapunov 漂移与两步 Doeblin 小集下界。此外，$bb(E)[A_0^(alpha/2)] < 1$ 给出反聚类界，簇泛函可精确表为谱测度上的积分。

#theorem[指数序列的记录值][
设 $(X_n)_(n in bb(N))$ 独立同分布，服从参数为 $1$ 的指数分布，$R_k$ 为其第 $k$ 个严格上记录值。则 $R_0$ 与各增量 $R_(k+1) - R_k$ 相互独立且均服从参数为 $1$ 的指数分布；特别地 $R_k$ 服从形状参数为 $k+1$ 的 Gamma 分布，且 $bb(P)(R_k > r) = e^(-r) sum_(s=0)^k r^s / s!$。
]

#proof[指数分布的无记忆性使每个记录时刻之后的等待仍为指数分布，逐次条件化即得独立性。]

若 $X$ 的分布函数 $F$ 连续，则 $-op("log")(1 - F(X))$ 服从参数为 $1$ 的指数分布。严格下记录则几乎必然无穷多且严格递减，且第 $k$ 个严格下记录值超过 $r$ 的概率严格小于 $R_k$ 超过 $r$ 的概率。

== 规范维纳空间、等距正态过程与多重指标 Hermite 基

取配置空间 $Omega = bb(N) -> bb(R)$，其上赋予标准正态测度 $gamma$ 的可数重乘积 $mu = product.co_(k in bb(N)) gamma$。对 $N in bb(N)$，令 $r_N : Omega -> bb(R)^N$ 为取前 $N$ 个坐标的映射，则 $mu$ 沿 $r_N$ 的推前测度恰为 $N$ 重标准正态乘积测度 $gamma^N$。于是各坐标在 $mu$ 下相互独立且均服从标准正态分布，这就是维纳空间的序列模型。

#definition[切 Hilbert 空间与坐标正态族][
  切 Hilbert 空间取为 $cal(H) = L^2(bb(R))$，即关于 Lebesgue 测度平方可积的实函数空间，内积记作 $lr(chevron.l f, g chevron.r)$。对每个 $k in bb(N)$，坐标函数 $X_k (omega) = omega_k$ 属于 $L^2(mu)$，并且族 $(X_k)_(k in bb(N))$ 在 $L^2(mu)$ 中标准正交。
]

设 $(h_k)_(k in bb(N))$ 为 $cal(H)$ 中的 Hermite 函数标准正交基。存在线性等距 $T : cal(H) -> L^2(mu)$，使 $T h_k = X_k$ 对每个 $k$ 成立；换言之，$cal(H)$ 与 $L^2(mu)$ 通过 Hermite 函数与坐标正态族相互等同。此等距把切空间中的任意元素 $h$ 送到其形式展开所对应的坐标级数平方可积极限，从而把抽象的等距正态过程与具体的坐标序列模型联系起来。

#theorem[规范等距正态过程][
  存在线性映射 $W : cal(H) -> (Omega -> bb(R))$，使 $h |-> W(h)$ 是 $Omega$ 上的等距正态高斯过程：对任意 $h_1, dots, h_n in cal(H)$，随机向量 $(W(h_1), dots, W(h_n))$ 服从均值为零、协方差为 $lr(chevron.l h_i, h_j chevron.r)$ 的联合正态分布。由 $W$ 诱导的 $L^2$-等距 $cal(H) -> L^2(mu)$ 与上述 $T$ 重合。
]

#proof[
  取 $cal(H)$ 的一组向量基，为每个基向量选取其 $T$-像的可测代表，再线性延拓得到处处有定义的线性映射 $W$。有限维分布由 Gram 矩阵决定，故 $W$ 是等距正态过程；由构造，其诱导的 $L^2$-等距就是 $T$。
]

过程的联合分布完全由 Gram 矩阵决定。

#theorem[Gram 矩阵决定联合分布][
  设 $(g_i)_(i in I)$ 与 $(g'_i)_(i in I)$ 是 $cal(H)$ 中的两族元素，若对一切 $i, j in I$ 有 $lr(chevron.l g_i, g_j chevron.r) = lr(chevron.l g'_i, g'_j chevron.r)$，则随机族 $(W(g_i))_(i in I)$ 与 $(W(g'_i))_(i in I)$ 在 $mu$ 下同分布。
]

#proof[
  两族的有限维分布均为协方差由同一 Gram 矩阵给出的中心化联合正态分布，因而有限维分布相同，再由柱集测度的唯一性得到整体同分布。
]

特别地，若 $e : I -> cal(H)$ 是有限标准正交族，则 $omega |-> (W(e_i)(omega))_(i in I)$ 把 $mu$ 推前为乘积标准正态测度 $gamma^I$。

#proposition[线性等距不变性][
  设 $U : cal(H) -> cal(H)$ 为线性等距。则对任意指标族 $(g_i)_(i in I)$，随机族 $(W(U g_i))_(i in I)$ 与 $(W(g_i))_(i in I)$ 同分布；特别地，整个过程 $(W(h))_(h in cal(H))$ 的分布在 $U$ 下不变。
]

#proof[
  线性等距保持内积，故两族的 Gram 矩阵相同，应用上一条定理即可。
]

#definition[多重指标 Hermite 多项式][
  设 $alpha = (alpha_k)_(k in bb(N))$ 是仅有限多个分量非零的自然数指标，记其支撑为 $S(alpha) = lr(\{ k in bb(N) | alpha_k != 0 \})$。定义
  $ H_alpha (omega) = product_(k in S(alpha)) frac(H_(alpha_k)(omega_k), sqrt((alpha_k)!)) , $
  其中 $H_n$ 为 $n$ 次 Hermite 多项式；归一化因子取为 $sqrt((alpha_k)!)$ 的倒数。
]

#theorem[多重指标 Hermite 基][
  族 $(H_alpha)_(alpha)$ 在 $L^2(mu)$ 中标准正交，且其线性张成在 $L^2(mu)$ 中的正交补为零；因此它构成 $L^2(mu)$ 的一组以多重指标为下标的 Hilbert 基。
]

#proof[
  各坐标相互独立，故不同指标对应的多项式正交，而同一指标的平方积分由单变量 Hermite 多项式的归一化正交性化为 $1$。完备性则由每个坐标上的多项式在单变量 $L^2$ 中稠密、结合可数乘积结构得到。
]

作为基的向量 $H_alpha$ 的几乎处处代表可以取为上述处处有定义的多项式函数本身。

上述构造给出了经典维纳空间的一种无泛函分析负担的模型：配置空间只是实数序列，测度是可数乘积测度，过程则由 Hermite 函数基与坐标函数之间的等距实现。有限维投影 $r_N$ 的推前测度为标准正态乘积测度，因此关于 $W$ 的有限维结论可以先在有限重乘积空间上验证，再通过可数乘积结构推广。

== 单位速率泊松过程与连续时间的 Wiener–Hopf 分解

设 $(Omega, cal(F), P)$ 为概率空间。

#definition[单位速率泊松过程][称实值随机过程 $N = (N_t)_(t in bb(R))$ 为单位速率泊松过程，如果它是右连续且有左极限的从属过程，在 $(-infinity, 0]$ 上恒等于 $0$，并且对每个 $t >= 0$，$N_t$ 服从均值为 $t$ 的泊松分布，即对每个 $k in bb(N)$ 有 $ P(N_t = k) = e^(-t) t^k / k! $。]

这组条件是刻画性的：过程是单位速率泊松过程当且仅当它满足上述三条要求。典型的构造来自泊松随机测度：取强度为 Lebesgue 测度的泊松随机测度，令 $N_t$ 为它在 $[0,t]$ 上所计的点数，所得过程即满足定义。反过来，从属过程的单调性与右连续性保证了对几乎处处的 $omega$ 及所有 $t in bb(R)$ 都有 $N_t (omega) in bb(N)$。若指标集 $I$ 上的过程族 $(N^(i))_(i in I)$ 的轨道随机元 $omega |-> (t |-> N_t^(i) (omega))$ 相互独立，且每个 $N^(i)$ 都是单位速率泊松过程，则称它为独立单位速率泊松族。无论 $I$ 是何种集合，这样的族都可以构造：在乘积空间 $I -> cal(M)(bb(R) times bb(R))$ 上赋予无穷乘积测度，再逐坐标取计数过程即可。泊松边缘分布这一条件并不能由从属过程的性质推出：确定性的单位速率漂移 $N_t = op("max")(t, 0)$ 是右连续、有左极限的从属过程，并在 $(-infinity, 0]$ 上为零，但它在时刻 $1$ 的分布是集中在 $1$ 的点质量，而不是均值为 $1$ 的泊松分布。

#theorem[泛函强大数定律][设 $N$ 为单位速率泊松过程。则当 $u -> +infinity$ 时 $N_u / u -> 1$ 几乎必然成立。更强地，对几乎处处的 $omega$ 和每个 $U >= 0$，函数 $u |-> N(n u, omega) / n$ 在 $[0, U]$ 上随 $n -> infinity$ 一致收敛于恒等函数。]

#proof[把增量分解为独立同分布的整值随机变量之和，在整数格点上应用强大数定律；再利用单调性与右连续性把格点上的收敛推广到整个区间，紧区间上的一致收敛由单调阶梯函数的逼近得到。]

下面转向一般的实值 càdlàg Lévy 过程 $L$。记 $M_t = op("sup")_(0 <= s <= t) L_s$ 与 $I_t = op("inf")_(0 <= s <= t) L_s$，并设 $e_q$ 为独立于 $L$、参数为 $q > 0$ 的指数时刻。若 $L$ 是谱负的，记其 Laplace 指数为 $psi$，即 $bb(E)[e^(lambda L_t)] = e^(t psi(lambda))$，并记 $Phi(q)$ 为方程 $psi(theta) = q$ 的最大根。此时 $psi$ 在 $(0, infinity)$ 上实解析；对任意实值 càdlàg Lévy 过程，$I_(e_q)$ 的 Laplace 变换在 $(0, infinity)$ 上同样实解析。

#lemma[时间反转对偶][对任意实值 càdlàg Lévy 过程 $L$ 和任意 $t >= 0$，$L_t - M_t$ 与 $I_t$ 同分布。]

#proof[把路径在 $[0,t]$ 上反向：$s |-> L_t - L_(t-s)$ 仍是同分布的 Lévy 过程，而它的运行上确界正是 $L_t - M_t$，其分布等于反向路径的运行下确界。]

#theorem[连续时间 Wiener–Hopf 分解][设 $L$ 为实值 càdlàg Lévy 过程，$q > 0$。在独立的指数时刻 $e_q$ 处，$M_(e_q)$ 与 $-I_(e_q)$ 相互独立。因此对任意有界连续函数 $f, g$ 有 $ bb(E)[f(M_(e_q)) g(-I_(e_q))] = bb(E)[f(M_(e_q))] bb(E)[g(-I_(e_q))] $；等价地，$L_(e_q)$ 的特征函数分解为 $M_(e_q)$ 与 $-I_(e_q)$ 的特征函数之积。]

#proof[沿二进网格逼近指数时刻，对每个网格上的离散时间 Wiener–Hopf 分解取极限；指数时刻的随机性使离散分解中的独立因子收敛到所需的连续时间因子，特征函数形式与有界连续函数形式分别由特征函数收敛与控制收敛得到。]

若 $L$ 谱负且 $psi(theta) = q > 0$，则对 $0 <= w < theta$，$e^(w M_t)$ 对每个 $t >= 0$ 可积，并且 $ bb(E)[e^(w M_(e_q))] = theta / (theta - w) $；相应的指数矩也按 Wiener–Hopf 方式分解为上确界因子与下确界因子之积。在同一条件以及小时间线性界 $bb(E)[op("max")(0, L_s)] = O(s)$ 下成立连续时间的 Spitzer 期望恒等式；对任意从属过程 $X$，同一恒等式对 $t - X_t$ 成立。

#theorem[负 Wiener–Hopf 因子的显式公式][设谱负 Lévy 过程的 Laplace 指数满足 $psi(theta) -> +infinity$（$theta -> +infinity$），且 $q > 0$。则对所有 $w > 0$ 有 $ bb(E)[e^(w I_(e_q))] (psi(w) - q) = q / Phi(q) (w - Phi(q)) $，特别地，当 $w != Phi(q)$ 时 $ bb(E)[e^(w I_(e_q))] = q / Phi(q) (w - Phi(q)) / (psi(w) - q) $。此外，若 $psi(w)/w -> +infinity$，则 $bb(P)(I_(e_q) = 0) = 0$；若 $psi(w)/w -> c > 0$，则 $bb(P)(I_(e_q) = 0) = q / (c Phi(q))$。]

#proof[把 Wiener–Hopf 指数分解与 $bb(E)[e^(w M_(e_q))] = theta/(theta - w)$ 合并，再对 $w$ 作解析延拓并清去分母，即得在 $(0, infinity)$ 上成立的恒等式；零点的概率由该式在 $w -> +infinity$ 时的渐近行为读出。]

#corollary[零处的溢出][设 $X_t - t$ 是谱正 Lévy 过程，其负 Laplace 指数 $psi$ 满足 $psi(w)/w -> +infinity$。则对每个 $t > 0$ 有 $ bb(P)(op("sup")_(0 <= s <= t) (X_s - s) > 0) = 1 $。]

对无漂移从属过程 $X$，Takács 公式给出同一概率的显式积分表达式，即 $1$ 减去 $t^(-1)$ 与 $(0,t)$ 上一个由 $X$ 的 Lévy 测度决定的积分之积。上述公式在确定性正线性漂移 $L_t = c t$（$c > 0$）上具体化时给出相应的闭式解。

== 有限划分上的聚并过程与可数状态跳过程

设 $cal(P)_n$ 为 $[n] = lr(\{0, 1, dots, n-1\})$ 的全体划分，一个划分等同于其等价关系 $i tilde.eq_pi j$。按粗化排序：$pi <= pi'$ 当且仅当 $pi$ 的每个关系在 $pi'$ 中成立；最小元是单点划分 $perp$，最大元是只有一个块的划分。记 $b(pi)$ 为块数，$B_pi(i)$ 为含 $i$ 的块，并按各块最小元递增给块编号。若 $pi <= pi'$，则合并规模元组 $k(pi, pi') = (k_1, dots, k_(b(pi')))$ 的第 $r$ 项是 $pi$ 中含于 $pi'$ 第 $r$ 块内的块数。沿 $m <= n$ 的限制把 $cal(P)_n$ 映到 $cal(P)_m$；粗于给定 $pi$ 的划分则与 $cal(P)_(b(pi))$ 一一对应。

#definition[聚并概率族][
族 $Phi = (Phi_j)_(j in bb(N))$，其中 $Phi_j$ 是 $j$ 元正整数元组上的实函数，称为聚并概率族，若它在各分量均不小于 $1$ 处非负，关于合并规模单调（$l <= j$ 且 $m_i <= k_i$ 时 $Phi_j(k) <= Phi_l(m)$），并满足归一化恒等式
$ sum_(sigma in cal(P)_b) Phi_(b(sigma))(k(perp, sigma)) = 1 quad (b >= 1). $
]

由这样的族得到 $cal(P)_n$ 上的一步转移矩阵
$ P^((n))(pi, pi') = cases(Phi_(b(pi'))(k(pi, pi')) & "若" pi <= pi', 0 & "否则"), $
其每一行之和为 $1$。

#theorem[采样一致性][
对 $m <= n$、$pi in cal(P)_n$ 与 $sigma in cal(P)_m$，
$ sum_(pi' in cal(P)_n, pi'|_m = sigma) P^((n))(pi, pi') = P^((m))(pi|_m, sigma). $
]
#proof[把 $[n]$ 的划分按其在 $[m]$ 上的限制分类；限制映射与合并规模元组相容，逐块求和即得。]

因此从单点划分出发的离散时间 $n$-聚并链对样本量相容，其条件一步转移概率就是矩阵 $P^((n))$ 的元素。可交换的 Cannings 模型给出这类族的典型来源：若 $W_1, dots, W_N$ 是概率空间上取值于单纯形的可交换随机权，则
$ Phi_j^((N))(k) = (N)_j bb(E) lr([W_1^(k_1) dots W_j^(k_j)]) quad (j <= N) $
是聚并概率族（$j > N$ 时取 $0$），其中 $(N)_j$ 为下降阶乘。成对聚并概率 $c_N = Phi_1^((N))(2) = N bb(E) lr([W_1^2])$ 满足 $1/N <= c_N <= 1$，从而有效群体大小 $N_e = 1/c_N <= N$；等权 $W_i = 1/N$ 的 Wright–Fisher 模型给出 $c_N = 1/N$。混合多项式后代分布的联合下降阶乘矩为 $(N)_(sum_r k_r) bb(E) lr([product_r W_r^(k_r)])$。

转向连续时间。设 $S$ 为可数状态空间，$Q(x,y)$ 为保守速率矩阵，即非对角元非负且每行之和为零。记离开率 $q(x) = -Q(x,x)$；嵌入跳核在 $y != x$ 处取 $Q(x,y)/q(x)$，在 $q(x) = 0$ 处取恒等。Gillespie 样本空间为 $(bb(N) -> S) times (bb(N) -> bb(R))$，其第一分量是嵌入链的轨道，第二分量是独立的单位率指数时钟 $E_i$。令 $h_i = E_i / q(Y_i)$，$J_m = sum_(i < m) h_i$，爆炸时间 $zeta = sup_m J_m$；当 $J_m <= t < J_(m+1)$ 时令 $X_t = Y_m$，爆炸之后取固定的墓地状态。嵌入链的律与指数时钟的无穷乘积给出路径测度，其推前即转移核 $P_t$。若 $q(x) <= Lambda$ 对一切 $x$ 成立，则 $zeta = infinity$ 几乎必然，即过程非爆炸。

#theorem[Kolmogorov 方程与半群][
设 $Q$ 保守且非爆炸，记 $P^((m))(t,x,y)$ 为 $t$ 之前跳数少于 $m$ 的截断转移概率。则
$ P^((m+1))(t,x,y) = e^(-q(x)t) 1_(y=x) + integral_0^t e^(-q(x)s) sum_(z != x) Q(x,z) P^((m))(t-s,z,y) dif s, $
$ P_t(x,y) = e^(-q(y)t) 1_(y=x) + integral_0^t (sum_(z != y) P_s(x,z) Q(z,y)) e^(-q(y)(t-s)) dif s, $
且 $P_(s+t)(x,y) = sum_z P_s(x,z) P_t(z,y)$。
]
#proof[按首次跳的时刻分解，并对剩余时间用强马氏性；非爆炸时令 $m -> infinity$ 并用单调收敛得到第二个等式与半群律。]

精确 $k$ 跳概率 $p_k(t;x,y) = bb(P)_x(J_k <= t < J_(k+1), Y_k = y)$ 满足同样的后向递推与卷积恒等式，$p_0(t;x,y) = e^(-q(x)t) 1_(y=x)$，且 $P_t(x,y) = sum_(k >= 0) p_k(t;x,y)$。截断的余项为 $P_t(x,y) - P^((m))(t,x,y) = bb(P)_x(J_m <= t, X_t = y)$，总质量 $sum_y P^((m))(t,x,y) = bb(P)_x(t < J_m)$ 随 $m -> infinity$ 趋于 $1$。若 $mu$ 对所有 $P_t$ 不变，则生成元平衡 $sum_(z != y) mu(z) Q(z,y) = mu(y) q(y)$ 成立，且 $mu(z) q(z)$ 经嵌入跳核不变。嵌入链不可约时 $P_t$ 对每个 $t > 0$ 不可约；又因每个状态有正的留驻概率，连续时间链总是非周期的。

#theorem[扰动与遍历性][
若保守速率矩阵列 $Q^((N))$ 逐元收敛于保守非爆炸的 $Q$，则对每个 $T >= 0$ 与 $x in S$，
$ sup_(t in [0,T]) sup_(A subset S) abs(P_t^((N))(x,A) - P_t(x,A)) -> 0. $
若 $Q$ 的嵌入跳链不可约且 $mu$ 是对半群不变的概率测度，则
$ sup_(A subset S) abs(P_t(x,A) - mu(A)) -> 0 quad (t -> infinity). $
]
#proof[先对可数空间建立 Scheffé 型引理，再对每个固定 $m$ 证明截断概率在紧时间区间上的一致 $l^1$ 收敛，并用非爆炸性控制截断误差；第二部分由全变差距离关于 $t$ 的单调性与不可约性得到。]

连续时间聚并过程由合并速率给出：设 $Lambda$ 为 $[0,1]$ 上的有限测度，
$ lambda_(b,k) = integral_0^1 x^(k-2)(1-x)^(b-k) dif Lambda(x) quad (2 <= k <= b). $
在 $cal(P)_n$ 上，令 $b$ 个块中有 $k$ 个同时合并的速率为 $lambda_(b,k)$，其余情形为零，得到保守生成元；用泊松一致化（时钟速率取最大离开率加 $1$）构造 Skorokhod 空间中的路径律，其 $t$ 时刻的边缘转移概率为 $e^(t Q)$ 的矩阵元。

#theorem[时间尺度收敛与吸引域][
设 $Phi^((N))$ 为聚并概率族，$c_N > 0$ 且 $c_N -> 0$。若 $c_N (P^((N)) - I)$ 在 $cal(P)_n$ 上逐元收敛于保守生成元 $Q$，则离散链按 $t |-> omega_(floor(c_N t))$ 时间尺度化后的路径在 Skorokhod $J_1$ 拓扑下弱收敛于以 $Q$ 为生成元的连续时间链。特别地，当单块合并概率的重标度极限由上述 $Lambda$ 的合并速率给出时，极限即 $Lambda$-聚并过程。若 $Phi^((N))_j(k) -> Phi_j(k)$ 对每个 $(j,k)$ 成立且 $Phi$ 是聚并概率族，则相应的离散时间链弱收敛于以 $Phi$ 为碰撞族的链。
]
#proof[时间尺度映射连续且 Borel 可测，故有限状态离散链的逐元收敛可提升为路径测度的弱收敛；$Lambda$ 的情形再用交错和逼近把单块合并概率换成 $lambda_(b,k)$。]

#example[典型情形][
取 $Lambda = delta_0$ 得 Kingman 聚并过程，$Lambda$ 为 $[0,1]$ 上的均匀测度得 Bolthausen–Sznitman 聚并过程，$Lambda$ 为 $Beta(2-alpha, alpha)$ 测度（$0 < alpha < 2$）得 Beta 聚并过程。离散时间方面，星形聚并每代把所有现存谱系并入一个祖先块，而 $"PD"(alpha,0)$ 聚并（$0 < alpha < 1$）的碰撞概率由 $alpha$ 与 $Gamma$ 函数显式给出。跳过程方面，两状态电报链以速率 $r$ 翻转，其嵌入链周期为 $2$ 而连续时间半群非周期，并以全变差收敛于均匀分布；$bb(N)$ 上的复位–前进链离开率恒为 $1$，非爆炸且嵌入链不可约；零速率矩阵保持单点测度不变，但从另一状态出发时全变差距离恒为 $2$，说明不可约性不可省略。
]

== 一点紧化、环形耗尽与贴现 Feynman–Kac 势

设 $E$ 为局部紧、Hausdorff、第二可数的拓扑空间，记 $E^* = E union lr(\{ infinity \})$ 为其一点紧化。借助紧耗尽列可以证明 $E^*$ 是 Polish 空间，其 Borel 集构成标准 Borel 结构，因而在其上可以直接使用可分度量空间上的测度论与泛函分析工具。下面的构造给出把 $E$ 上的分析搬到 $E^*$ 上的标准方式。

#definition[紧支集函数的延拓与截断][
对 $f in C_c(E, bb(R))$，令
$ overline(f)(x) = cases(f(x) & "若" x in E, 0 & "若" x = infinity). $
则 $overline(f)$ 是 $E^*$ 上的连续函数，并在无穷远点取零。此外，映射
$ x |-> min(max(f(x), 0), 1) $
仍属于 $C_c(E, bb(R))$。
]
#proof[延拓的连续性归结为 $f$ 在紧支集之外恒为零，即 $f$ 沿补紧集趋于零；截断后的函数连续，其支集包含在原支集中。]

这两个构造彼此相容，并给出所需的唯一性：有限 Borel 测度由它在紧支集函数上诱导的 Laplace 变换唯一确定。

设 $V : bb(R) -> bb(R)$ 为正的非减体积函数，$a > 0$。第 $n$ 个二进时间步定义为
$ Delta t_n = frac((a 2^n)^2, op("max")(op("log") V(a 2^n), 1)). $
这一族时间步把半径的二进增长与体积的对数增长匹配起来，是环形耗尽构造的核心。

#theorem[环形耗尽与 Caccioppoli 估计][
设 $V$ 为正的非减体积函数。则由上述二进时间步得到 $E$ 的一个环形耗尽；在每个环上成立的椭圆 Caccioppoli 能量估计给出相应的 Green 函数与截断估计，而由这些估计导出的鞅不等式保证过程在有限时间内不爆破。
]
#proof[在每个环上对截断的 Green 函数作能量估计，用二进半径控制时间步长与能量项，再对所得上鞅应用极大值不等式。]

现在转向路径空间上的贴现势。设 $S$ 为拓扑 Borel 空间，$Omega = C(bb(R)_(>=0), S)$ 赋予连续路径的拓扑。路径平移 $theta_t omega (s) = omega(t+s)$ 构成实时间半流：$theta_(s+t) = theta_t compose theta_s$（$s,t >= 0$），且 $(t, omega) |-> theta_t omega$ 联合连续、联合 Borel 可测。设 $P = (P_x)_(x in S)$ 为 $Omega$ 上的一族 Markov 路径律，由时刻 $t$ 的坐标映射诱导转移核 $P_t$。给定初始测度 $m$，令
$ bb(P)_m = integral_S P_x dif m(x); $
当 $m$ 为概率测度时 $bb(P)_m$ 是概率测度，若 $m$ 对每个 $P_t$ 不变，则每个 $theta_t$ 保持 $bb(P)_m$。

#definition[贴现 Feynman–Kac 势与预解式][
设 $K, q : S -> bb(R)$。对 $0 <= t <= T$ 令
$ I_(K,q)(t,T)(omega) = integral_t^T q(omega_s) "exp"lr((- integral_t^s K(omega_tau) dif tau)) dif s, $
并定义无限时域势与状态空间预解式
$ U_(K,q)(omega) = integral_0^infinity q(omega_u) "exp"lr((- integral_0^u K(omega_tau) dif tau)) dif u, quad R_K q(x) = integral_Omega U_(K,q)(omega) dif P_x(omega). $
]

若 $0 < M <= K$ 且 $abs(q) <= L$，则有一致界 $abs(U_(K,q)(omega)) <= L / M$ 与 $abs(R_K q(x)) <= L / M$；$U_(K,q)$ 在 $Omega$ 上 Borel 可测，$R_K q$ 在 $S$ 上 Borel 可测，并且
$ integral_Omega U_(K,q)(omega) dif bb(P)_m(omega) = integral_S R_K q(x) dif m(x). $
平移分解给出截断估计
$ abs(U_(K,q)(theta_t omega) - I_(K,q)(t,T)(omega)) <= frac(L, M) "exp"(-M (T - t)), $
从而时间平均
$ A_T(omega) = frac(1, T) integral_0^T I_(K,q)(t,T)(omega) dif t $
与 $U_(K,q)$ 沿半流的 Birkhoff 平均之差不超过 $frac(L (1 - "exp"(-M T)), M^2 T)$。

#theorem[遍历 Feynman–Kac 时间平均][
设 $m$ 为概率测度，$bb(P)_m$ 对平移半流不变且遍历，并设 $0 < M <= K$、$abs(q) <= L$。则对 $bb(P)_m$ 几乎处处的路径 $omega$，
$ lim_(T -> infinity) A_T(omega) = integral_S R_K q(x) dif m(x). $
]
#proof[由截断估计，$A_T$ 与 $U_(K,q)$ 的 Birkhoff 平均之差趋于零；对 $U_(K,q)$ 应用遍历定理，再用上面的积分换位公式。]

特别地，若 $K$ 为常数 $K_0 > 0$ 且 $m$ 不变，则 $integral_S R_(K_0) q(x) dif m(x) = integral_S frac(q(x), K_0) dif m(x)$。若 $K$ 连续、$0 < M <= K$ 且 $q = c K$，则对每条路径有 $I_(K,q)(t,T)(omega) = c (1 - "exp"(- integral_t^T K(omega_tau) dif tau))$，从而 $U_(K,q)(omega) = c$、$R_K q(x) = c$，且 $A_T(omega) -> c$。

#theorem[严格指数凸性间隙][
设 $K : S -> bb(R)$ 连续，$0 < M <= K <= B$，$c > 0$，$m$ 为对每个 $P_t$ 不变的概率测度。若在正 $bb(P)_m$ 测度的路径集上 $K$ 沿轨道非常数，则由指数凸性得到的相应平均值不等式严格成立。
]
#proof[关键是二次下界：当 $B_0 <= z$、$B_0 <= w$ 时，
$ "exp" z - "exp" w - "exp" w (z - w) >= frac(1, 2) "exp"(B_0) (z - w)^2. $
把它代入路径积分中的指数因子，非退化性保证余项在正测度的路径集上严格为正，积分后即得严格间隙。]

#example[遍历性不可省][
在 $bb(R)$ 上取 $m_2 = frac(1, 2) delta_0 + frac(1, 2) delta_1$。相应的平稳路径测度不是遍历的，上述时间平均极限一般不再成立，说明遍历性假设是本质的。另一方面，对常值路径律，任意测度对所有 $P_t$ 都不变。
]

== 随机矩阵采样、度量图上的斜扩散与混合截断

随机矩阵采样的核心工具是把非对角的双线性型与独立选择子解耦。设 $E$ 为实 Banach 空间，$(xi_i)_(i in I)$ 为相互独立的有界实随机变量，$(x_(i j))_(i, j in I)$ 为 $E$ 中对角元为零的数组。

#definition[割范数与 $ell_infinity arrow.r ell_1$ 范数][对实矩阵 $A in bb(R)^(m times n)$，定义
$ norm(A)_C = max_(I, J) abs(sum_(i in I) sum_(j in J) A_(i j)), $
其中 $I$ 与 $J$ 分别取遍行指标与列指标的子集；又定义
$ norm(A)_(infinity arrow.r 1) = max_(x in lr(\{ -1, 1 \})^n) sum_(i=1)^m abs(sum_(j=1)^n A_(i j) x_j). $
两者满足 $norm(A)_C <= norm(A)_(infinity arrow.r 1) <= 4 norm(A)_C$，且均在转置下不变。]

#theorem[非对角去耦与随机主子矩阵的割范数衰减][若 $(xi_i)$ 相互独立、有界且均值为零，则
$ integral norm(sum_(i != j) xi_i xi_j x_(i j)) dif mu <= 4 integral norm(sum_(i != j) xi_i xi'_j x_(i j)) dif mu, $
其中 $xi'$ 是 $xi$ 的独立副本；去掉零均值假设时常数换成 $20$。若 $A in bb(R)^(n times n)$，而 $Q subset.eq [n]$ 是坐标指示变量相互独立、均值为 $p$ 的随机子集，则主子矩阵 $A_Q$ 的割范数的期望随 $p arrow.r 0$ 衰减；行 Bernoulli 采样对 $ell_infinity arrow.r ell_1$ 范数的期望至多放大 $p$ 倍。]

#proof[把指标集随机地二剖分，并在每个剖分上做零均值的坐标拼接，即可把耦合的 $xi_i xi_j$ 换成独立副本；再对符号逐列应用 Talagrand 收缩不等式即得采样界。]

工具之一是 Talagrand 的 Rademacher 收缩不等式：对每个 $1$-Lipschitz 的 $phi_i$ 与任意偏移 $g$，
$ bb(E)_epsilon sup_t lr(( g_t + sum_i epsilon_i phi_i(a_(i t)) )) <= bb(E)_epsilon sup_t lr(( g_t + sum_i epsilon_i a_(i t) )). $
其单侧的 $ell_infinity arrow.r ell_1$ 形式比较 $sup_x sum_i epsilon_i abs(sum_j y_(i j) x_j)$ 与 $sum_j abs(sum_i epsilon_i y_(i j))$。列欧氏范数之和 $sum_j sqrt(sum_i A_(i j)^2)$ 不超过 $sqrt(n) norm(A)_F$。

度量多重图由有限长的边与无界的射线在顶点处粘合而成。在顶点 $v$ 处沿每条半边 $h$ 取局部坐标，记 $partial_h u(v)$ 为函数 $u$ 沿 $h$ 的向外右导数。

#definition[斜 Kirchhoff 扩散算子][给定顶点处半边上的权 $alpha(h) >= 0$ 且 $sum_h alpha(h) = 1$，定义加权通量
$ cal(K)_alpha (u)(v) = sum_(h in cal(H)(v)) alpha(h) partial_h u(v). $
经典 Kirchhoff 区域由逐边二阶可微且在每个顶点满足 $cal(K)_alpha (u)(v) = 0$ 的函数组成，其上的算子逐边为二阶扩散算子。]

Green–Lagrange 分部积分给出一个反对称的边界恒等式；以光滑的紧支函数试验可知，一般的斜权破坏 $L^2$-对称性。通量核的包含关系 $op("ker") cal(K)_alpha subset op("ker") cal(K)_c$ 成立当且仅当 $c = kappa alpha$，而 Kolmogorov 圈判据把对称性归结为沿每个闭路的正反两个方向的传递权乘积相等。极大值原理断言：连通紧度量多重图上的经典 $alpha$-Kirchhoff 调和函数必为常数。

#theorem[斜布朗运动与 Walsh 蜘蛛的热核][记 $phi_t(z) = (2 pi t)^(-1/2) e^(-z^2/(2t))$，$p_t^D(x, y) = phi_t(x - y) - phi_t(x + y)$。对单顶点星形图与一组权 $p$，有
$ q_t^(p)(iota_i(r), iota_j(s)) = delta_(i j) p_t^D(r, s) + 2 p_j phi_t(r + s). $
当 $sum_j p_j = 1$ 且 $t > 0$ 时质量守恒：$sum_j integral_0^infinity q_t^(p)(x, iota_j(u)) dif u = 1$；对 $r, s > 0$ 有细致平衡 $p_j q_t^(p)(iota_i(r), iota_j(s)) = p_i q_t^(p)(iota_j(s), iota_i(r))$。]

#proof[第一项是各条射线上的 Dirichlet 半直线核，第二项是来自顶点的像电荷；镜像法同时给出热方程与顶点处的零通量条件。]

在一条直线上，斜布朗运动的转移密度 $p_t^(beta)(x, y)$ 由同样的像电荷构造得到；当 $beta in [-1, 1]$ 时它给出马尔可夫核，并关于速度权 $m_beta(y) = cases(1 + beta & y >= 0, 1 - beta & y < 0)$ 满足细致平衡。把星形图按径向折叠后，其半群退化为半直线上的 Neumann 半群；射线上的占位概率可用误差函数写出。

#definition[混合时间与截断现象][对偏差剖面 $d : bb(N) -> bb(R)$ 与 $epsilon in (0, 1)$，定义
$ tau(d, epsilon) = inf lr(\{ k in bb(N) | d(k) <= epsilon \}), $
并以阈值 $(2 e)^(-1)$ 定义标准混合时间。称剖面族 $(d_n)$ 在尺度 $t_n arrow.r infinity$ 处呈现 Aldous–Diaconis 截断，若对每个 $epsilon in (0, 1)$，有 $d_n(floor((1 + epsilon) t_n)) arrow.r 0$ 且 $d_n(floor((1 - epsilon) t_n)) arrow.r 1$。]

#theorem[截断的混合时间刻画][设 $d_n$ 单调不增并在尺度 $t_n$ 处截断，则对每个 $epsilon in (0, 1)$ 有 $tau(d_n, epsilon) / t_n arrow.r 1$；若还有 $c_0 lambda_n^k <= d_n(k)$，其中 $c_0 > 0$，则 $t_n (1 - lambda_n) arrow.r infinity$。连续时间的情形同样成立，并且反过来由任意两个阈值的混合时间之比趋于一刻画。]

#proof[单调性把截断的两侧估计夹在 $tau(d_n, epsilon)$ 的两侧；对指数下界取对数即得乘积条件。]

连续时间剖面的混合时间定义为 $inf lr(\{ t >= 0 | d(t) <= epsilon \})$；当 $d$ 连续且取到阈值时，它在混合时间处恰好达到 $epsilon$。连续时间截断在渐近等价的尺度替换下不变，并可由窗口条件 $abs(tau(d_n, epsilon) - t_n) <= C w_n$（其中 $w_n / t_n arrow.r 0$）刻画；取值无界的剖面与度量转移各有相应的版本。集邮者问题给出典型例子：$k$ 次抽样后仍有奖券未覆盖的概率在 $k >= n log n + c n$ 时不超过 $e^(-c)$，并在 $t_n = n log n$ 处截断。

对 $P = delta I + (1 - delta) Q$（$0 < delta < 1$），生成元按 $1 - delta$ 缩放，平稳分布与 $Q$ 相同，且有一步总变差正则性 $O(k^(-1/2))$。因此连续时间链在尺度 $t_c (n)$ 处截断时，懒惰离散链在 $t_c (n) / (1 - delta)$ 处截断，两者混合时间之比趋于 $1 - delta$。所用的 Tauberian 论证建立在 Poisson 尾的 Chebyshev 界、标准化 Poisson 中心极限定理、分段线性插值与 Arzelà–Ascoli 对角线抽子列之上。

无需可逆性，有限马尔可夫核的 Poincaré 常数 $gamma$ 与等周常数 $Phi$ 满足非可逆的 Cheeger 不等式 $1/2 Phi^2 <= gamma <= 2 Phi$；平稳分布由马尔可夫链树定理的权给出，矩阵指数 $e^(t(K - I))$ 的每个元素在 $t > 0$ 时为正，总变差距离关于时间 $1$-Lipschitz，Salez 的变熵窗口界也只要求谱隙为正。

分离距离 $d_("sep")(x, t) = max_y lr(( 1 - P^t(x, y) / pi(y) ))$ 总是控制总变差距离，其 Gumbel 截断剖面为 $c arrow.r.bar 1 - op("exp")(-op("exp")(-c))$。对随机换位链，$n = 2$ 时分离距离恰为 $e^(-t)$，而一般情形下尺度为 $1/2 n log n$ 的 Gumbel 分离截断猜想蕴含 Aldous–Diaconis 截断。

最后，连续时间截断也可定义为任意两个阈值的混合时间之比趋于一。扩张图序列等价于随机游走矩阵的 Cheeger 常数有一致正下界，而 Levin–Peres 猜想断言任何顶点传递的扩张图序列的随机游走都呈现这种截断。对 $(d, mu)$-谱扩张图，Poincaré 常数有下界 $1 - mu/d$。

== 向量值随机信号的交叉矩与块 Wiener 滤波

设 $mu$ 为概率测度，$L^2(mu; bb(R)^m)$ 为 $bb(R)^m$ 值平方可积随机向量所成的空间。交叉矩矩阵逐坐标地记录两个随机向量之间的全部二阶混合矩，是把向量值滤波问题化为矩阵代数问题的基本工具。

#definition[交叉矩矩阵][设 $x in L^2(mu; bb(R)^m)$，$y in L^2(mu; bb(R)^n)$。其交叉矩矩阵 $E_(x y) in bb(R)^(m times n)$ 的第 $(i, j)$ 元定义为 $ E_(x y)(i, j) = integral x_i(omega) y_j(omega) dif mu(omega) $。]

矩阵对随机向量的作用是逐点的：每个矩阵 $A in bb(R)^(m times n)$ 诱导有界线性算子 $T_A : L^2(mu; bb(R)^n) -> L^2(mu; bb(R)^m)$，使 $T_A y$ 在 $omega$ 处的取值为 $A y(omega)$。以 $lr(chevron.l u, v chevron.r)$ 记 $L^2$ 内积，以 $lr(chevron.l A, B chevron.r)_F$ 记矩阵的 Frobenius 内积，则有传递恒等式
$ lr(chevron.l T_A y, x chevron.r) = lr(chevron.l A, E_(x y) chevron.r)_F $
以及
$ norm(T_A y)^2 = norm(A E_(y y)^(1/2))_F^2 $，
其中 $E_(y y)^(1/2)$ 是自矩矩阵的半正定平方根。

#lemma[交叉矩的基本性质][对平方可积的随机向量 $x$、$y$，有矩阵形式的 Cauchy–Schwarz 不等式 $ norm(E_(x y))_F^2 <= norm(x)^2 norm(y)^2 $；自矩矩阵 $E_(y y)$ 半正定。]
#proof[把积分按坐标展开，并对每个分量应用 Cauchy–Schwarz 不等式后对 $i$、$j$ 求和，即得第一个结论。对任意 $c in bb(R)^n$，有 $ chevron.l E_(y y) c, c chevron.r_F = norm(sum_j c_j y_j)^2 >= 0 $，故自矩矩阵半正定。]

记 $S^(+)$ 为矩阵 $S$ 的 Moore–Penrose 伪逆。半正定性保证平方根存在，且对半正定矩阵有 $(S^(1/2))^(+) = S^(+) S^(1/2)$。无需任何可逆性假设，交叉矩矩阵总满足正规方程
$ E_(x y) E_(y y)^(+) E_(y y) = E_(x y) $，$ E_(x y) (E_(y y)^(1/2))^(+) E_(y y)^(1/2) = E_(x y) $，
等价地，$E_(x y)$ 与正交投影 $I - E_(y y) E_(y y)^(+)$ 的乘积为零。这些恒等式可由自矩矩阵的谱分解在其值域上逐项验证。

有限样本情形是上述框架的特例。

#proposition[经验测度下的样本矩阵][设 $mu_N$ 为 $N$ 个样本点上的均匀概率测度，样本矩阵 $X in bb(R)^(m times N)$、$Y in bb(R)^(n times N)$ 的各列分别视为 $bb(R)^m$ 与 $bb(R)^n$ 中的一个实现。则 $ E_(X Y) = (1/N) X Y^t $，且 $ norm(X)_(L^2(mu_N))^2 = (1/N) norm(X)_F^2 $。]

#definition[互正交与块 Wiener 滤波器][随机向量族 $(w_j)_(j<p)$ 称为互相正交，若对 $i != j$ 有 $E_(w_i w_j) = 0$。对 $x in L^2(mu; bb(R)^m)$ 与互相正交的 $w_j in L^2(mu; bb(R)^n)$，定义块 Wiener 增益矩阵及相应的滤波器为
$ T_j^* = E_(x w_j) E_(w_j w_j)^(+), quad P_p (x, w) = sum_(j<p) T_j^* w_j $，
其中矩阵对随机向量的作用仍按逐点乘法理解。对任意矩阵组 $(T_j)$，定义超出风险
$ J(x, w, T) = sum_(j<p) norm(T_j E_(w_j w_j)^(1/2) - E_(x w_j) (E_(w_j w_j)^(1/2))^(+))_F^2 $。]

互相正交的信号可由逐次块 Gram–Schmidt 过程得到。给定有限族 $(v_i)_(i<p)$ 及任意给定的矩阵组 $M_(i l)$，令 $w_0 = v_0$，并递推地取
$ w_i = v_i - sum_(l<i) K_(i l) w_l $，
其中增益矩阵为 $ K_(i l) = E_(v_i w_l) E_(w_l w_l)^(+) + M_(i l) (I - E_(w_l w_l) E_(w_l w_l)^(+)) $。第二项只作用在自矩矩阵的核上，故可自由选取。

#theorem[块 Gram–Schmidt 正交化][按上述方式构造的 $(w_i)$ 互相正交，且无需对 $(v_i)$ 作任何可逆性或线性无关性假设。若 $(v_i)$ 在 $bb(R)$ 上线性无关，则存在有界线性算子 $R_i$，使 $R_i v_i = w_i$。]
#proof[对 $i$ 归纳：第 $i$ 步的增益矩阵 $K_(i l)$ 正是 $v_i$ 在 $w_l$ 所张成的方向上的最小二乘系数，故减去 $sum_(l<i) K_(i l) w_l$ 后与所有 $w_l$ 的交叉矩为零。算子 $R_i$ 由各步增益矩阵的逐点作用复合而成。]

#theorem[Wiener 误差分解][设 $(w_j)_(j<p)$ 互相正交。则对任意矩阵组 $(T_j)$，
$ norm(x - sum_(j<p) T_j w_j)^2 = norm(E_(x x)^(1/2))_F^2 - sum_(j<p) norm(E_(x w_j) (E_(w_j w_j)^(1/2))^(+))_F^2 + J(x, w, T) $。
特别地，Wiener 滤波器自身的均方误差等于上式右端的前两项之差。]
#proof[用传递恒等式展开平方范数，互正交性使交叉项消失；再借助关于平方根的正规方程对每个 $j$ 配方，即得超出风险项。]

#corollary[最优性][在所有形如 $sum_(j<p) T_j w_j$ 的线性矩阵组合中，$P_p (x, w)$ 使均方误差最小。若各 $E_(w_j w_j)$ 均正定，则把增益中的矩换成估计量所得的代入式滤波器在均方误差意义下渐近最优。]
#proof[第一部分由分解式中 $J(x, w, T) >= 0$ 且在 $T_j = T_j^*$ 时取等号得到；第二部分利用伪逆在可逆矩阵处的连续性。]

== 泊松随机测度的子图耦合与时间重标度

设 $(X, cal(A))$ 为可测空间，$mu$ 为其上的测度，$m$ 为 $RR$ 上的勒贝格测度。对可测的广义非负函数 $g : X -> [0, infinity]$，定义

#definition[强度子图][
  $ S_g = lr(\{ (x, t) in X times RR | 0 < t and t <= g(x) \}) subset X times RR. $
]

给定 $X times RR$ 上的测度 $Xi$，把 $Xi$ 限制在 $S_g$ 上，再沿第一坐标投影推前，所得的 $X$ 上的测度称为 $g$ 关于 $Xi$ 的子图投影测度，记作 $Q_g(Xi)$。对可测的 $g_1, g_2$ 与可测集 $W subset X$，记 $D(g_1, g_2) = (S_(g_1) without S_(g_2)) union (S_(g_2) without S_(g_1))$，并记 $pi_1$ 为第一坐标投影。

#lemma[对称差的精确质量][
  $ (mu times m)(D(g_1, g_2) inter pi_1^(-1)(W)) = integral_W |g_1(x) - g_2(x)| dif mu(x), $
  右端按广义非负积分理解，允许取 $infinity$。把 $m$ 换成它在正半直线上的限制时，同一公式成立。
]

因此，若 $Xi$ 在 $D(g_1, g_2) inter pi_1^(-1)(W)$ 上的质量为零，则 $Q_(g_1)(Xi)$ 与 $Q_(g_2)(Xi)$ 在 $W$ 上的限制相等。

#theorem[Kurtz–Kingman 子图耦合][
  设 $Xi$ 是强度为 $mu times m$ 的泊松随机测度。则对每个可测的 $g$，映射 $omega |-> Q_g(Xi_omega)$ 是强度为 $g dif mu$ 的泊松随机测度。此外，对任意可测的 $g_1, g_2$ 与 $W$，
  $ "PP"( Q_(g_1)(Xi)|_W != Q_(g_2)(Xi)|_W ) <= 1 - e^(- integral_W |g_1 - g_2| dif mu) <= integral_W |g_1 - g_2| dif mu. $
  将强度换成 $mu$ 与正半直线上的勒贝格测度的乘积，结论同样成立。
]

#proof[泊松随机测度限制在可测集上仍是泊松随机测度，其强度为原强度在该集上的限制；对 $S_g$ 的竖直切片积分即得投影测度的强度。两个投影测度在 $W$ 上不同，蕴含对称差中至少有一个配置点，其概率由泊松无点公式给出；线性界来自 $1 - e^(-x) <= x$。]

重叠耦合给出不依赖拓扑结构的另一种比较方式。设 $Lambda_1, Lambda_2$ 为 $X$ 上的 $sigma$-有限测度，$Lambda_0$ 为二者的下确界测度。

#proposition[重叠耦合与全变差稳定性][
  取相互独立的泊松随机测度 $N_0, N_1, N_2$，强度依次为 $Lambda_0$、$Lambda_1 without Lambda_0$、$Lambda_2 without Lambda_0$。则 $N_0 + N_1$ 与 $N_0 + N_2$ 分别是强度为 $Lambda_1$ 与 $Lambda_2$ 的泊松随机测度，而事件 $lr(\{ N_1(W) > 0 "或" N_2(W) > 0 \})$ 的概率恰为
  $ 1 - e^(-((Lambda_1 without Lambda_0)(W) + (Lambda_2 without Lambda_0)(W))). $
  当 $Lambda_1(W)$ 与 $Lambda_2(W)$ 有限时，指数中的量等于二者限制在 $W$ 上的全变差距离。特别地，若 $cal(P)(Lambda)$ 表示强度为 $Lambda$ 的泊松随机测度的分布，则
  $ d_(upright("TV"))(cal(P)(Lambda_1), cal(P)(Lambda_2)) <= 2(1 - e^(- d_(upright("TV"))(Lambda_1, Lambda_2))). $
]

#proof[独立泊松测度按强度相加仍为泊松测度，残余分量在 $W$ 上无点的概率由泊松无点公式给出。重叠耦合把两个泊松律放在同一概率空间上，其不一致的概率不超过残余活动概率，全变差界即由此得到。]

若 $Lambda_i = f_i dif mu$ 且 $f_1 - f_2$ 可积，则即便单个强度的总质量无限，也有 $d_(upright("TV"))(cal(P)(f_1 dif mu), cal(P)(f_2 dif mu)) <= 2 integral |f_1 - f_2| dif mu$；该界是精确的，取 $Lambda_1$ 为 $m$ 在 $[0, 1]$ 上的限制、$Lambda_2 = 0$ 时等号成立，所得值为 $2(1 - e^(-1))$。在有限维实赋范空间上，若 $mu$ 为加法 Haar 测度，则强度为 $c mu$ 的泊松随机测度沿可逆仿射变换 $x |-> L x + b$ 推前后强度变为 $(c / abs(op("det") L)) mu$，特别地平移保持强度不变。

现在转向时间重标度。设 $M$ 为 $RR$ 上的计数测度，$tau_k$ 为其第 $k$ 个跳跃时刻，$lambda$ 为给定的强度轨道。累积强度重标度间隔为 $E_0 = integral_0^(tau_0) lambda(u) dif u$ 与 $E_k = integral_(tau_(k-1))^(tau_k) lambda(u) dif u$（$k >= 1$），若某个跳跃时刻为无穷则相应间隔记为零。反向构造则从一列正数 $e = (e_k)$ 出发：对依赖时间与历史的强度函数 $Lambda$，递归取最小的 $t_k$ 使 $integral_(t_(k-1))^(t_k) Lambda(u, (t_0, dots, t_(k-1))) dif u >= e_k$，并记 $M_e^Lambda$ 为以 $(t_k)$ 为跳跃时刻的计数测度。

#theorem[逆重标度过程的随机强度][
  在独立同分布的单位指数序列 $e$ 的乘积测度下，$M_e^Lambda$ 几乎必然不爆破，并以 $Lambda$ 为随机强度。
]

#proof[由定义直接得到每个 $t_k$ 有限且严格递增。跳跃时刻满足指数型 Chernoff 尾界，在线性增长条件下还有平方倒数型尾界，级数收敛即给出不爆破；逐级的累积强度方程表明补偿过程是鞅，故 $Lambda$ 为随机强度。]

#theorem[时间重标度定理][
  设 $M$ 为有序计数过程，其随机强度由历史决定且至多线性增长。则重标度间隔序列 $(E_k)_(k in NN)$ 独立同分布，每个 $E_k$ 服从参数为 $1$ 的指数分布；由该序列构造的更新到达测度是 $[0, infinity)$ 上强度为勒贝格测度的泊松随机测度。
]

#proof[在由独立指数间隔生成的概率空间上，逆构造给出以 $Lambda$ 为随机强度的计数过程；对这样的过程作重标度即恢复原间隔，因此重标度间隔与 $e$ 同分布。]

#example[尖锐性][
  对任意常数速率 $r > 0$，齐次泊松过程满足时间重标度定理。反之，取 $lambda(t) = 1_(t >= 0) e^(-t)$，则总强度有限，“几乎必然不爆破”的结论失效，其概率为 $"PP"(N_infinity = 0) = e^(-1)$，且重标度后的到达不构成泊松过程。
]

== 随机矩阵的软边普适性

设 $H$ 为 $N times N$ 厄米随机矩阵，其上三角元素相互独立、均值为零、方差为 $1/N$，并满足一致的 $(4+epsilon)$ 阶矩界；实对称情形允许对角元方差为 $sigma^2$。在此归一化下，$H$ 的经验谱分布收敛于支撑为 $[-2,2]$ 的半圆律，记其 Stieltjes 变换为 $m_"sc"(z)$。软边普适性讨论最大特征值在 $2$ 附近的极限分布。论证分两步：先建立边缘处的强局部半圆律与特征值刚性，再用逐坐标替换把一般系综与高斯系综比较。

分析的基本对象是预解式的虚部，以及删去若干行列后得到的子式预解式。

#definition[边缘观测量与子式预解式][
设 $A$ 为厄米矩阵，$E, eta in bb(R)$，$eta > 0$。称
$ W_E(A) = eta "Im" "Tr" (A - (E + i eta) I)^(-1) $
为 $E$ 处的归一化谱权，而
$ N_(E_1, E_2, eta)(A) = 1/pi integral_(E_1)^(E_2) "Im" "Tr" (A - (E + i eta) I)^(-1) dif E $
为区间 $[E_1, E_2]$ 上分辨率为 $eta$ 的 Poisson 平滑计数。取一个在 $(-infinity, 1/3]$ 上等于 $1$、在 $[2/3, infinity)$ 上等于 $0$ 的单调 $C^5$ 截断函数 $chi$，令 $chi_eta(x) = chi((x-2)/eta)$，则 $integral chi_eta dif N_(dot.op, eta)$ 是谱边缘处的一个光滑计数函数。

对指标集 $T$，记 $G^{(T)}(z)$ 为删去 $T$ 中全部行与列所得主子阵的预解式，并按自然方式延拓为 $N times N$ 矩阵，使其在 $T$ 之外的块与该预解式一致；$T = emptyset$ 时 $G^{(emptyset)}(z) = (H - z I)^(-1)$。
]

边缘处的刚性来自两类工具：子式预解式的精确代数恒等式，以及逐行的条件期望与大偏差估计。

#lemma[子式预解式恒等式][
设 $A$ 厄米，$"Im" z != 0$。对 $i in.not T$ 有 Ward 恒等式
$ sum_j abs(G^{(T)}_{i j})^2 = "Im" G^{(T)}_{i i} / "Im" z; $
对 $k in.not T union {i}$ 有秩一更新公式
$ G^{(T)}_{i j} - G^{(T union {k})}_{i j} = G^{(T)}_{i k} G^{(T)}_{k j} / G^{(T)}_{k k}; $
并且
$ (G^{(T)}_{i i})^(-1) = A_(i i) - z - sum_(a,b) A_(i a) G^{(T union {i})}_{a b} A_(b i). $
]
#proof[三式都是分块矩阵求逆公式的直接推论；将最后一个等式中的二次型与 $G^{(T)}_{i i}$ 作差，即得逆对角元的秩一更新公式，它是涨落平均的核心恒等式。]

在概率一侧，把矩阵写成上三角坐标的乘积分布。对第 $i$ 行，记 $bb(E)_i$ 为给定第 $i$ 行与第 $i$ 列之外全部元素后的条件期望，$Q_i = "id" - bb(E)_i$。$Q_i$ 与无关行的替换可交换，并在 $L^m$ 中是压缩的；行内线性项与 Schur 二次型的中心化涨落满足无条件的大偏差尾部界，其概率由矩常数与 $t^(-2q)$ 控制。逐坐标的 Lindeberg 替换分两个阶段进行：先作硬截断并重新中心化，再把剩余测度分解为有限混合的乘积测度；单步误差由预解式的稳定性与 Fubini 解耦控制，最后沿对称坐标对作望远镜求和。

#proposition[涨落平均][
设非对角元满足 $abs(G_(i j)) <= Phi$（$i != j$），对角涨落满足 $abs(H_(i i) - "diagFluct"_i) <= Phi$，且 $abs(G_(i i)) >= c_"lo"$，上述事件 complement 的概率不超过 $delta$。则对任意整数 $p >= 1$，
$ bb(E) norm(1/N sum_i Q_i ((G_(i i))^(-1)))^(2p) <= C(p, c_"lo") Phi^(4p) + "误差项", $
其中误差项随 $delta$ 趋于零；由 Markov 不等式得到相应的高概率尾部界。
]
#proof[把 $2p$ 次幂展开为因子之积，在好事件上用逐因子的大偏差估计控制每个因子，再用 Hölder 不等式与凸性估计合并；坏事件由 $delta$ 控制。]

#theorem[强边缘局部半圆律与上边缘刚性][
在上述矩条件下，对任意 $epsilon, gamma, delta > 0$，以趋于 $1$ 的概率，对所有 $E in [3/2, 4]$ 与 $eta in [N^(-1+gamma), 2]$，$z = E + i eta$，有
$ max_i abs(G_(i i)(z) - m_"sc"(z)) + max_(i != j) abs(G_(i j)(z)) <= N^epsilon (Psi(N, z) + N^(-1/3 - delta)), $
其中
$ Psi(N, z) = sqrt("Im" m_"sc"(z) / (N eta)) + 1/(N eta). $
此外，以趋于 $1$ 的概率有 $abs(lambda_(max)(H) - 2) <= N^(-2/3 + epsilon)$。
]
#proof[在间距 $N^(-6)$ 的二维网格上对误差指数作有限步自举：每一步把指数 $beta$ 改进为 $beta/2 + 5 zeta$，所用的输入是半圆律的二次稳定性、块 Schur 估计与涨落平均；再由预解式的 Lipschitz 稳定性延拓到整个区域。刚性由局部律与半圆分布函数的反演得到，辅助的 Dyson 耦合给出所需的矩估计。]

#theorem[Tracy–Widom 边缘普适性][
记 $F_2$ 为由 Airy 核的 Fredholm 行列式给出的分布函数，$F_1$ 为由 Ferrari–Spohn 的 Hankel 型 Airy 行列式给出的分布函数。则对满足一致 $(4+epsilon)$ 阶矩界的渐近广义 Wigner 系综，
$ lim_(N -> infinity) bb(P)(N^(2/3)(lambda_(max)(H_N) - 2) <= s) = F_beta(s), $
其中实对称情形 $beta = 1$，复厄米情形 $beta = 2$。次指数尾的系综与下边缘情形得到同样的极限。
]
#proof[强局部律与刚性把问题化为光滑边缘计数函数的期望；借由两阶段 Lindeberg 替换将一般系综与高斯系综逐坐标比较，而高斯系综的极限由 Airy 行列式的展开给出。]

四阶矩条件是最优的。

#example[重尾反例][
设 $alpha in (2, 4)$，取方差为 $1$、尾指数为 $alpha$ 的对称 Pareto 分布，令 $H_N$ 为对角为零、非对角元独立同分布于该分布的实对称矩阵（复厄米情形类似）。则 $H_N$ 满足广义 Wigner 的方差上下界条件，但四阶矩发散；最大非对角元的尺度为
$ a_N = t_alpha 2^(-1/alpha) N^(2/alpha - 1/2), quad t_alpha = sqrt((alpha - 2)/alpha), $
最大特征值由最大元素支配，因而不服从 Tracy–Widom 极限。
]

== 随机测度的淡收敛与几类典型过程

设 $X$ 为拓扑可测空间。局部有限测度是指在每个紧集上取有限值的测度，其全体记作 $cal(M)(X)$，点 $x$ 处的 Dirac 测度 $delta_x$ 是其中的元素。

#definition[淡拓扑][
$cal(M)(X)$ 上的淡拓扑是使所有映射 $mu mapsto integral_X f dif mu$（$f$ 取遍 $X$ 上紧支连续实值函数）都连续的最弱拓扑。因此 $mu_n$ 淡收敛于 $mu$ 当且仅当对每个紧支连续函数 $f$ 有 $integral f dif mu_n -> integral f dif mu$。
]

若 $X$ 是局部紧、第二可数、Hausdorff 的 Borel 空间，则淡拓扑可度量且第二可数，其 Borel $sigma$-代数与沿自然嵌入拉回的 Giry $sigma$-代数一致，因而随机测度的可测性可以用其底测度来刻画。固定紧支连续函数时，Laplace 型泛函 $mu mapsto op("exp")(- integral f dif mu)$ 淡连续。

#theorem[Laplace 泛函收敛定理][
设 $X$ 为局部紧、第二可数、Hausdorff 的 Borel 空间，$xi_n$ 与 $xi$ 为取值于 $cal(M)(X)$ 的随机测度。若对每个非负紧支连续函数 $f$ 都有
$ bb(E) op("exp")(- integral f dif xi_n) -> bb(E) op("exp")(- integral f dif xi) $，
则 $xi_n$ 的分布依淡拓扑弱收敛于 $xi$ 的分布。
]

#proof[取可数稠密的检验函数族，把 Laplace 泛函的收敛由稠密族推广到全部非负紧支连续函数，再利用 Laplace 泛函对分布的唯一性。]

相对紧性由紧穷竭给出：若 $(K_m)$ 是 $X$ 的紧穷竭，则集合 $lr(\{ mu | forall m, mu(K_m) <= M_m \})$ 的淡闭包紧；若非负的 $chi_m in C_c(X, bb(R))$ 在 $K_m$ 上恒为 $1$，则 $lr(\{ mu | forall m, integral chi_m dif mu <= B_m \})$ 本身淡紧。取整数值的局部有限测度构成淡闭子集，故局部有限计数测度的空间是 Polish 空间，并继承上述紧性、唯一性与收敛定理；平移、限制以及沿同胚的推前都保持其结构。

#definition[完全随机测度][
概率空间 $(Omega, P)$ 上的随机测度 $xi$ 称为完全随机的，若对任意两两不交的可测集族 $(A_i)$，随机变量族 $(xi(A_i))$ 相互独立。
]

这一条件等价于限制独立性，也等价于 Laplace 泛函在两两不交可测集上分解为乘积。完全随机性在可测推前、可测密度加权与可数独立叠加下保持。给定漂移测度 $mu_0$ 与 $X times bb(R)_(>=0)$ 上的 Poisson 强度 $nu$，由跳积分构造的测度
$ mu_0 + integral_(X times bb(R)_(>=0)) u delta_(x,u) dif N $
是完全随机测度，其 Laplace 泛函由 Lévy–Khintchine 公式给出。

#theorem[Gamma 过程的 Laplace 泛函][
设 $alpha, beta : X -> bb(R)$ 可测且处处为正，$mu$ 为 $sigma$-有限测度。强度为 $alpha(x) s^(-1) op("exp")(-beta(x) s) dif mu(x) dif s$ 的 Gamma 过程 $Phi$ 的 Laplace 泛函为
$ bb(E) op("exp")(- integral f dif Phi) = op("exp")(- integral_X integral_0^infinity (1 - op("exp")(- s f(x))) alpha(x) s^(-1) op("exp")(-beta(x) s) dif s dif mu(x)) $，
其均值测度为 $(alpha/beta) mu$；在常速率情形下，它在可测集 $A$ 上的取值服从 Gamma 分布。
]

#proof[对 $x$ 积分并应用 Frullani 恒等式 $integral_0^infinity (1 - op("exp")(-t s)) s^(-1) op("exp")(-beta s) dif s = op("log")(1 + t/beta)$，完全随机性则来自 Poisson 随机测度的跳积分构造。]

把 Lévy 密度换成 $c(x) u^(-1) (1-u)^(c(x)-1)$（$0 < u < 1$）便得到 beta 过程，在固定原子处再乘以 beta 分布的权重；负二项过程对应于 $r s^(-1) op("exp")(-s)$ 型强度与负二项原子权重。两者均由 Laplace 泛函唯一确定，且都是完全随机测度。

若强度本身随机，则得到有向 Cox 过程：在给定随机强度 $Lambda$ 的条件下，$N$ 是强度为 $Lambda$ 的 Poisson 随机测度。其无条件 Laplace 泛函为 $bb(E) op("exp")(- integral (1 - op("exp")(-f)) dif Lambda)$，空集概率为 $bb(E) op("exp")(-Lambda(A))$；当 $Lambda(A)$ 平方可积时，$"Var"(N(A)) = bb(E)[N(A)]$ 成立当且仅当 $Lambda(A)$ 几乎必然为常数。由参数随机元导向的 Poisson 过程是同一框架的推广，对联合可测检验函数与随机集合的空集概率公式同样成立。

#theorem[Dirichlet 过程的折棒表示][
设 $alpha$ 为有限非零测度，$(V_n)$ 相互独立且各自服从参数为 $1$ 与 $alpha(X)$ 的 Beta 分布，$(theta_n)$ 相互独立同分布于 $alpha(X)^(-1) alpha$，且两族独立。则
$ D = sum_(n >= 0) V_n product_(j < n) (1 - V_j) delta_(theta_n) $
是以 $alpha$ 为基测度的 Dirichlet 过程。
]

#proof[折棒权重的前 $N$ 项之和为 $1 - product_(j < N)(1 - V_j)$，独立的 Beta 比例使其几乎必然趋于 $0$，故总质量为 $1$；再由 Gamma–Beta–Dirichlet 折棒加法律归纳得到有限维 Dirichlet 分布。]

Dirichlet 过程在可测集 $B$ 上的取值服从 Beta 分布，均值测度为 $alpha(X)^(-1) alpha$，Campbell 公式给出积分与均值的交换；互补集上的两个取值并不独立，故非退化的 Dirichlet 过程不是完全随机测度。

#theorem[简单点过程的淡收敛判据][
设 $xi_n$ 为 $bb(R)^d$ 上几乎必然在半开盒上取整数值的随机局部有限测度，$Lambda$ 为弥散的局部有限测度。若在每个半开盒上 $bb(E)[xi_n(B)] -> Lambda(B)$，且在有限个半开盒的并上空集概率趋于 $op("exp")(-Lambda(B))$，则 $xi_n$ 依分布淡收敛于强度为 $Lambda$ 的 Poisson 随机测度。
]

#proof[用二进网格把紧支检验函数的积分逼近为有限个盒上的分段常数积分，由容斥原理把空集指示的乘积展开为联合下降阶乘矩，再用网格上的 Laplace 误差估计与 Laplace 泛函收敛定理。]

== 粗糙路径的缝合与积分及可逆扩散的遍历性

设 $E$ 为赋范空间。双参数芽 $Xi : bb(R) times bb(R) -> E$ 的三点上边缘为
$ (delta Xi)(s,u,t) = Xi(s,t) - Xi(s,u) - Xi(u,t) $，
函数 $f$ 的弦增量为 $delta_1 f(s,t) = f(t)-f(s)$。对单调分割 $pi$，记分割芽和
$ cal(S)(Xi,pi) = sum_(i=0)^(m-1) Xi(pi_i, pi_(i+1)) $。

#definition[双参数变差与超可加控制][对 $p>0$ 与 $R : bb(R) times bb(R) -> E$，其双参数 $p$-变差为
$ norm(R)_(p"-"upright("var")) = sup_pi (sum_i norm(R(pi_i, pi_(i+1)))^p)^(1/p) $，
上确界取遍所论区间上的一切单调分割；$delta_1 f$ 的双参数变差与 $f$ 的一参数 $p$-变差一致。若非负函数 $omega$ 满足 $omega(t,t)=0$ 且对 $s<=u<=t$ 有 $omega(s,u)+omega(u,t)<=omega(s,t)$，则称 $omega$ 为超可加控制。两个超可加控制的几何插值仍是超可加控制；有限 $p$-变差等价于存在这样的控制逐点控制 $R$。]

若上边缘受超可加控制的 $theta$ 次幂控制，则分割粗化的贪心估计给出二进加细和的一步压缩，压缩量形如 $2^(-n(theta-1))$，从而得到柯西列。

#theorem[Gubinelli 缝合引理][设 $omega$ 为 $[a,b]$ 上的连续超可加控制，$theta>1$，且 $delta Xi$ 由 $omega$ 的 $theta$ 次幂局部控制。则二进加细和收敛，且沿任意网格趋于零的单调分割族，$cal(S)(Xi,pi)$ 收敛到同一极限，记作 $cal(I)Xi(s,t)$。]

#proof[在 $2^n$ 等分网格上反复应用粗化估计并对被舍弃的子区间求和，得到显式的柯西界；一般分割族则由逐块加细估计归结为二进情形。]

缝合映射满足 Chasles 可加性并对 $Xi$ 线性，且 $cal(I)(delta_1 f)(s,t)=f(t)-f(s)$。当 $Y$ 为 $alpha$-Hölder、$X$ 为 $beta$-Hölder 且 $alpha+beta>1$ 时，左点芽的缝合给出 Young 积分，它在 $C^1$ 情形与 Bochner 区间积分一致。临界指数不可缝合：芽 $Xi_("crit")(s,t)=(t-s)log_2 abs(t-s)$ 满足 $0<=(delta Xi_("crit"))(s,u,t)<=t-s$，但 $cal(D)_n Xi_("crit")(0,1)=-n$ 发散到负无穷。

#definition[$alpha$-受控路径][设 $X$ 为 $alpha$-Hölder 双参数增量，$Y$ 取值于 $E$，$Y'$ 取值于 $cal(L)(V,E)$，余项为 $R^Y(s,t)=Y(t)-Y(s)-Y'(s)X(s,t)$。若 $delta_1 Y'$ 为 $alpha$-Hölder 而 $R^Y$ 为 $2alpha$-Hölder，则称 $(Y,Y')$ 为 $X$ 上的 $alpha$-受控路径，其全体记为 $cal(D)_X^(2alpha)([a,b],E)$，齐次半范数为 $norm(delta_1 Y')_alpha+norm(R^Y)_(2alpha)$。]

在紧区间上有 $norm(Y'(t))<=norm(Y'(a))+norm(delta_1 Y')_alpha (b-a)^alpha$，$Y$ 本身为 $alpha$-Hölder；当 $alpha>0$ 时 $Y$ 与 $Y'$ 连续。Gubinelli 导数一般不唯一，纯导数对与弦对是基本例子，标量情形下与 $C^2$ 函数的复合保持受控性。受控路径对连续线性推前、子区间限制与拼接封闭，粗糙积分在这些操作下不变。

#theorem[粗糙积分与线性粗糙微分方程][设 $bold(X)=(X,bb(X))$ 为 $[a,b]$ 上的二阶 $alpha$-Hölder 粗糙路径，$alpha>1/3$。则对任意受控路径 $(Y,Y')$，增强芽的上边缘满足 $3alpha$ 阶估计，故可缝合，且 $Z(t)=integral_a^t (Y,Y') dif bold(X)$ 与 $Y$ 构成受控路径，映射 $Y|->Z$ 连续线性。若 $E$ 为 Banach 空间，$L:E->cal(L)(V,E)$ 连续线性，则方程 $dif Y=L(Y)dif bold(X)$、$Y(a)=y_0$ 存在唯一的受控解。]

#proof[上边缘估计经缝合引理给出积分增量；受控闭包由余项估计得到。线性方程先在短区间上用粗糙积分的压缩估计作不动点迭代，再用子区间拼接覆盖整个区间，唯一性来自同一压缩估计与解的线性性。]

标量情形有 $integral_s^t (x,1)dif bold(X)=x(s)X(s,t)+bb(X)(s,t)$ 及相应的分部积分公式。线性方程的解关于初值与驱动在 $p$-变差粗糙路径距离下局部 Lipschitz 连续并沿滤子收敛；驱动为 $C^1$ 路径时，解与经典常微分方程 $y'(t)=L(y(t))(x'(t))$ 的解一致。

对 $1/3<H<=1/2$，坐标独立的高斯过程的锚定二进 Stratonovich 矩阵在 $L^2$ 中收敛，其偶数阶矩的高斯标度给出 Kolmogorov 准则，从而得到几何粗糙路径提升；提升几乎必然唯一且在正交变换下等变，分数布朗运动是其特例。分数布朗运动的协方差核在 $[s,t]^2$ 上有有限的 $1/(2H)$ 阶二维变差且不超过 $6(t-s)$，$H=1/2$ 时恰为 $t-s$。

#definition[散度型生成元][设 $pi,a in C^(2,gamma)_("loc")(bb(R)^d)$ 且严格为正。漂移为 $b_(pi,a)=(a/pi)nabla pi+nabla a$，生成元为
$ cal(L)_(pi,a)V=lr(chevron.l b_(pi,a),nabla V chevron.r)+a Delta V=pi^(-1)op("div")(pi a nabla V) $，
不变测度为 $Pi(dif x)=Z_pi^(-1)pi(x)dif x$。]

#theorem[遍历性与实现][在上述假设下，存在带滤子的概率律族与过程 $(P_x,X)$，实现极大局部扩散，并具有关于 $pi$ 可逆的最小预爆炸转移密度。非爆炸时，$Pi$ 在转移核下不变；任意正步长骨架核对 Lebesgue 测度不可约，紧集是 Doeblin 小集，故骨架全局 Harris 常返且不变概率测度唯一；对每个 $x$，$X_t$ 的边缘分布按全变差收敛到 $Pi$。在半群 Lyapunov 漂移条件下收敛是指数的，在多项式矩条件下是多项式速率。]

#proof[Lyapunov 估计给出闭球命中时的指数尾与非爆炸，Lyons–Zheng 的 $14T$ 狄利克雷能量估计给出球退出概率界及临界非爆炸；小集与不可约性经反射过程的正向—反向鞅表示得到，再由一般 Harris 理论推出常返性与全变差收敛。指数与多项式速率分别由 Foster–Lyapunov 漂移与加权 $f$-变差估计给出；零扩散与平坦密度的例子表明这些速率不能改进。]

== 自归一化过程与集值鞅

设 $X_1, X_2, dots$ 是实随机变量序列，$S_n = sum_(j<n) X_j$ 为部分和，$V_n = sqrt(sum_(j<n) X_j^2)$ 为自归一化尺度。自归一化方法研究 $S_n / V_n$ 这类不含未知方差的量，其代价是尺度本身也随机。

#definition[截断矩核与截断尺度][
截断三阶矩核定义为 $F(z) = z^2 min(abs(z), 1)$。对 $2 <= p <= 3$ 有 $F(z) <= abs(z)^p$，且对任意 $a > 0$ 有
$ min(a^2, a^3) F(z) <= F(a z) <= max(a^2, a^3) F(z). $
设 $X$ 是随机变量，$sigma^2 = integral_Omega X^2 dif P > 0$。$p$ 阶 Lyapunov 比与截断误差尺度分别定义为
$ beta_(n,p) = frac(integral_Omega abs(X)^p dif P, n^((p-2)/2) sigma^p), quad R_n(x) = n integral_Omega F(frac((1+x) X, sigma sqrt(n))) dif P. $
]

函数 $x |-> R_n(x)$ 在 $x >= 0$ 上连续且严格递增，满足 $R_n(x) <= beta_(n,p) (1+x)^p$，且 $x -> infinity$ 时 $R_n(x)/(1+x)^2 -> 1$；相邻点之间有常数倍的双向比较。三阶绝对矩有限时，$sqrt(n) R_n(0) -> integral_Omega abs(X)^3 dif P / sigma^3$。Cauchy–Schwarz 删除引理说明：若某个非空前缀和达到 $t sqrt(sum_i x_i^2)$，则删去至多 $t^2$ 个指标并保序重排后，仍有非空前缀和达到该阈值。

设 $(cal(F)_i)$ 是滤子，$X_i$ 是 $bb(R)^d$ 值的适应协变量，$eta_i$ 关于 $cal(F)_(i+1)$ 可测，且对每个 $r$ 有 $bb(E)[e^(r eta_i) | cal(F)_i] <= e^(sigma^2 r^2 / 2)$，即条件 $sigma$-次高斯。记
$ V_n = V + sum_(i<n) X_i X_i^T, quad S_n = sum_(i<n) eta_i X_i, quad norm(v)_(V^(-1))^2 = chevron.l v, V^(-1) v chevron.r. $
有界噪声给出 Hoeffding 判据。指数过程 $exp(chevron.l z, S_n chevron.r - sigma^2 sum_(i<n) chevron.l z, X_i chevron.r^2 / 2)$，以及 $V$ 正定、$sigma > 0$ 时的高斯混合过程 $sqrt(det V / det V_n) exp(norm(S_n)_(V_n^(-1))^2 / (2 sigma^2))$，都是上鞅。

#theorem[自归一化鞅集中不等式][
设 $V$ 正定，$sigma > 0$，$0 < delta < 1$。则以至少 $1-delta$ 的概率，对所有 $n$ 同时有 $norm(S_n)_(V_n^(-1))$ 不超过由 $sigma$、$delta$ 与对数行列式比 $log(det V_n / det V)$ 给出的显式阈值。
]
#proof[
对指数上鞅与高斯混合过程作混合论证，再用测度变换得到平方范数的尾界；严格阈值的形式对任意 $sigma$ 成立。
]

#proposition[椭圆势引理][
设 $V$ 正定，且每步的杠杆分数满足 $norm(X_i)_(V_i^(-1))^2 <= C$。则
$ sum_(i<n) norm(X_i)_(V_i^(-1))^2 <= frac(C, log(1+C)) log(frac(det V_n, det V)). $
对岭设计 $V_t = lambda I + sum_(k<t) x_k x_k^T$，$lambda > 0$，有未平方形式
$ sum_(t<T) min(1, norm(x_t)_(V_t^(-1))) <= sqrt(2 T log(frac(det V_T, lambda^d))). $
]
#proof[
秩一更新公式 $det(A + x x^T) = det A (1 + norm(x)_(A^(-1))^2)$ 把行列式比写成逐项乘积，再用 $u <= frac(C, log(1+C)) log(1+u)$（$0 <= u <= C$）逐项估计。
]

椭圆势引理与行列式–迹估计给出岭估计 $hat(theta)_n = V_n^(-1) sum_(k<n) y_k x_k$ 的误差分解
$ norm(theta - hat(theta)_n)_(V_n) <= sqrt(lambda) norm(theta) + norm(sum_(k<n) eta_k x_k)_(V_n^(-1)), $
从而得到时间一致的置信椭球及其有限时域版本。独立、中心化且有界的增量 $Z_1, dots, Z_m$（$abs(Z_i) <= M$）满足指数倾斜二阶矩估计
$ integral_Omega (sum_i Z_i)^2 e^(s sum_i Z_i) dif P <= (e^2 v + e^4 s^2 v^2) e^(e s^2 v), quad v = sum_i bb(E)[Z_i^2], $
其中 $s M <= 1$；由此得到尾界，三阶绝对矩有限时补全不等式给出样本量下界。

下面转向集值情形。

#definition[集值随机变量与选择集][
设 $E$ 是拓扑实向量空间。记 $cal(K)(E)$、$cal(K)_c(E)$、$cal(K)_(b c)(E)$ 分别为非空闭、非空闭凸、非空有界闭凸子集族，并定义集范数 $norm(C) = sup lr(\{ norm(x) | x in C \})$。对应 $F : Omega -> cal(P)(E)$ 称为闭命中可测的，若每个闭集的原像可测；称为 Effros 可测的，若每个开集的原像可测。对子 $sigma$-代数 $cal(A)$ 与指数 $p$，$L^p$ 选择集 $S_F^p(cal(A))$ 由 $L^p(Omega, P; E)$ 中几乎处处落入 $F$ 的函数组成。
]

在伪度量空间中闭命中可测蕴含 Effros 可测，纤维紧时反向成立；完备 $s$-有限测度与 Polish 空间上两者对闭值对应一致。若 $E$ 完备且纤维几乎处处闭，则 $S_F^p(cal(A))$ 在 $L^p$ 中闭，纤维几乎处处凸时它也凸；它总是 $cal(A)$-可分解的，即沿可测集逐片拼接后仍留在其中。可积有界随机闭集的选择集非空，分解闭包把任意子集变成可分解集。

#theorem[Hiai–Umegaki 分解性定理][
设 $(Omega, m_Omega, P)$ 是有限测度空间，$E$ 是可分实 Banach 空间，$1 <= p < infinity$，$cal(A) <= m_Omega$。则非空范数闭集 $M subset L^p(Omega, P; E)$ 形如某个 $cal(A)$-随机闭集的选择集 $S_F^p(cal(A))$，当且仅当 $M$ 是 $cal(A)$-可分解的；此时 $F$ 几乎处处唯一。
]
#proof[
必要性来自沿可测集逐片拼接保持选择性质。充分性取 $M$ 的可数稠密子族作 Castaing 表示，再取逐点闭包，并用分解包刻画所得对应的选择集。
]

Castaing 表示定理进一步给出：逐点强可测的 $L^p$ 选择在每个纤维中稠密，其分解包生成整个选择集。

弱紧性是集值条件期望的关键。逐点配对给出 $L^2(Omega, mu; E^*)$ 到 $L^2(Omega, mu; E)$ 的连续对偶的线性等距；在 $sigma$-有限测度、$E$ 及其对偶可分时它是满射，故可分自反空间上的 $L^2$ 空间自反。Assani–Klei 定理说明：有限测度空间上，取值于可分自反 Banach 空间的 $L^1$-可积有界随机闭集，其可积选择集弱紧；这对 $cal(A)$-可测选择与条件期望的像同样成立，且后者的像范数闭。

集值期望取 Aumann 积分的闭包。集值条件期望 $bb(E)_P[F | cal(A)]$ 由
$ S_(bb(E)_P[F | cal(A)])^1(cal(A)) = overline(lr(\{ bb(E)_P[f | cal(A)] | f in S_F^1(m_Omega) \})) $
确定：它是 $cal(A)$-随机闭集，几乎处处唯一，$F$ 几乎处处凸时纤维非空闭凸；可分自反空间中闭包可以省去，直接得到 $L^1$ 与 $L^p$ 选择公式。Molchanov 的单点判别准则说明 Aumann 积分何时退化为单点，初值为单点的集值鞅也相应退化。

可分自反空间中，Tychonoff 选择定理保证 $L^p$-可积有界的闭凸值集值下鞅含有鞅选择；Kisielewicz 稠密性定理说明 $L^2$-鞅选择在全部 $L^2$ 选择中稠密。

#theorem[集值鞅的随机积分表示][
设 $H$ 是可分实 Hilbert 空间，$B$ 是与滤子独立的 Brownian 运动族。对由 $H$ 中初值与平方可积适应过程组成的非空集 $cal(G)$，广义集值 Itô 积分 $integral_Theta^t cal(G) dif B$ 是 $cal(F)_t$-随机闭集，其 $L^2$ 选择集等于随机积分像的分解闭包。任何 $L^2$-可积有界的闭凸值集值鞅都几乎处处等于这种积分，初值为零时退化为 $integral_0^t G dif B$；集值下鞅以扩展积分的形式成立。
]
#proof[
选择集的刻画由 Itô 等距与分解闭包的定义得到。表示部分先用 Tychonoff 选择与 Kisielewicz 稠密性取出稠密的鞅选择族，再用随机积分表示逐个写成积分，最后取逐点闭包。
]

== 高斯测度的 Ehrhard–Borell 不等式、协方差表示与极值渐近

设 $phi$ 与 $Phi$ 分别为标准正态分布的密度与分布函数，$Q(u) = 1 - Phi(u)$ 为其上尾。分位数函数 $Phi^(-1)$ 在 $(0,1)$ 上连续可微，导数为 $1 / phi(Phi^(-1)(p))$，并且 $Phi^(-1)(Q(x)) = -x$；当 $p -> 0^+$ 时 $Phi^(-1)(p) -> -infinity$。把它延拓到整条实轴：$p <= 0$ 时取 $-infinity$，$p >= 1$ 时取 $+infinity$，得到取值于扩充实数的严格递增函数，仍记作 $Phi^(-1)$。

#definition[高斯热流][设 $E$ 为 $d$ 维欧氏空间，$Z$ 为 $E$ 上的标准高斯向量。对 $t in [0,1]$ 与函数 $f : E -> bb(R)$，定义
$ (P_t f)(x) = bb(E)[f(x + sqrt(1 - t) Z)] . $
$t = 0$ 时它是高斯卷积，$t = 1$ 时退化为 $f$。若 $f$ 连续且取值于 $(0,1)$，则 $(t, x) -> (P_t f)(x)$ 联合连续并保持严格介于 $0$ 与 $1$ 之间；对 $t < 1$ 还有反向热方程 $partial_t u + frac(1, 2) Delta u = 0$。]

#theorem[Ehrhard–Borell 不等式][设 $E$ 为有限维实内积空间，$mu$ 为 $E$ 上中心化（可以退化）的高斯测度，$A, B, C subset E$ 非空且 $mu$-可测，$t in [0, 1]$，并设 $t thin A + (1 - t) thin B subset C$。则
$ t thin Phi^(-1)(mu(A)) + (1 - t) thin Phi^(-1)(mu(B)) <= Phi^(-1)(mu(C)) . $]
#proof[先设 $A, B$ 紧。此时 $P_t$ 给出反向热方程的解，对距离函数障碍的逼近应用抛物极值原理，并用分位数的导数公式比较边界值，即得紧集情形。一般可测集与退化测度分别由紧集逼近和向低维子空间的投影得到。]

由此立得平移分位数的凹性：若 $K$ 凸且 $mu(v + K) in (0,1)$ 对一切 $v$ 成立，则 $v -> Phi^(-1)(mu(v + K))$ 是凹函数；特别地，对凸的中心对称集 $K$ 有 $mu(v + K) <= mu(K)$。半直线使不等式取等，而当 $t in.not [0, 1]$ 时不等式不再成立。

#theorem[高斯协方差表示][设 $S$ 为半正定矩阵，$mu$ 为均值向量。对 $alpha in [-1, 1]$，以 $mat(delim: "(", S, alpha S; alpha S, S)$ 为协方差、以 $(mu, mu)$ 为均值的联合高斯律，其两个边缘都是均值为 $mu$、协方差为 $S$ 的高斯律；$alpha = 0$ 时两块独立，$alpha = 1$ 时两块几乎处处相等。对梯度有界的可微函数 $f, g$，$op("Cov")(f(X), g(X))$ 可沿此插值族写成积分；当 $S$ 正定时，Lipschitz 函数同样成立。标准高斯测度下的等价形式是
$ op("Cov")(f, g) = integral_0^infinity bb(E)[lr(chevron.l nabla f(X), nabla (P_t g)(X) chevron.r)] dif t . $]

插值族的特征函数关于 $alpha$ 有显式表达式，对它求导并积分，便把 $alpha = 1$ 的完全相关情形与 $alpha = 0$ 的独立情形连接起来；Lipschitz 情形由对称截断逼近得到。

同一协方差加权梯度范数给出集中不等式。记 $L_S(f)^2 = sup_x norm(S^(1/2) nabla f(x))^2$，则对协方差为 $S$ 的高斯向量 $X$ 与 Lipschitz 函数 $f$ 有 $op("Var")(f(X)) <= L_S(f)^2$，并且对 $x > 0$，
$ P(f(X) - bb(E)[f(X)] >= x) <= (bb(E)[(f(X) - bb(E)[f(X)])^+] / x) exp(- x^2 / (2 L_S(f)^2)) <= (sqrt(pi) / (2 sqrt(2) x)) L_S(f) exp(- x^2 / (2 L_S(f)^2)) . $
这里 $L_S(f)^2 <= lambda_"max"(S) thin sup_x norm(nabla f(x))^2$；对坐标最大函数则有 $L_S^2 = max_i S_(i i)$。其证明是先用 Poincaré 不等式控制中心化正部的一阶矩，再对 Laplace 变换作一阶估计。

#theorem[Banaszczyk 向量平衡定理][设 $E$ 为有限维实内积空间，$K subset E$ 闭、凸且关于原点对称，$gamma$ 为标准高斯测度。若 $gamma(K) >= 3/4$，则对任意有限向量族都存在符号选择，使全部和落入 $K$ 的一个固定倍数膨胀；若 $gamma(K) >= 1 - 1/(4(n+1))$，则可以要求所有前缀和同时落入该膨胀。]
#proof[关键是凸步算子 $K * u = ((K - u) inter (K + u)) + [-2, 2] thin u$。它保持凸性、原点对称性与闭性，并且当 $norm(u)$ 足够小时保持高斯测度不低于阈值；对向量族归纳地选取符号即得结论。]

#theorem[Pickands 常数与方差峰尾部渐近][对 $0 < alpha <= 2$，令
$ cal(H)_alpha (S) = bb(E)[op("sup")_(t in [0, S]) exp(sqrt(2) B_alpha (t) - t^alpha)] , $
其中 $B_alpha$ 为 Hurst 指数为 $alpha/2$ 的双边分数布朗运动。则 $cal(H)_alpha = lim_(S -> infinity) cal(H)_alpha (S) / S$ 存在且严格为正，并且 $cal(H)_2 (S) = 1 + S / sqrt(pi)$，$cal(H)_2 = 1 / sqrt(pi)$。
设 $X_t$ 为中心化、几乎必然连续的高斯过程，在 $(a, b)$ 内一点 $t_0$ 达到唯一的单位方差峰，方差在该点附近按幂律衰减。则存在由局部幂律参数决定的常数 $C > 0$，使 $P(op("sup")_(t in [a, b]) X_t >= u)$ 与 $cal(H)_alpha C thin u^(2/alpha - 2/beta) Q(u)$ 渐近等价（$u -> infinity$）。]
#proof[以 $lambda = A^(-1/alpha)$ 重整化时间，把峰邻域化为单位方差过程；内区用 Riemann 和与 Gamma–Laplace 积分 $integral_0^infinity exp(-B x^beta) dif x = Gamma(1/beta + 1) / B^(1/beta)$ 估计，外区用领口尾界与 Borell–TIS 的超指数小性，相邻短区间则用 Slepian 比较与短区间 Pickands 界给出上下界。]

作为极值问题的另一侧，负漂移高斯随机游走的全时上确界有显式矩母函数。设增量为 $cal(N)(-mu delta, delta)$，$mu, delta > 0$，$M_infinity$ 为全过程上确界，则对 $theta < 2 mu$，
$ bb(E)[e^(theta M_infinity)] = exp(sum_(k=0)^infinity (1/(k+1)) bb(E)[e^(theta max(S_(k+1), 0)) - 1]) , $
而级数的连续对应物满足 $integral_0^infinity g(theta, mu, t) / t dif t = log(2 mu / (2 mu - theta))$。小步长时，$sqrt(delta)$ 阶的修正由常数 $c = - "Re" upright("zeta")(1/2) / sqrt(pi) > 0$ 决定：$log bb(E)[e^(theta M_infinity)]$ 与 $log(2 mu / (2 mu - theta))$ 之差除以 $sqrt(delta)$ 趋于 $- theta c / sqrt(2)$。

== 折扣马尔可夫博弈：正则化对偶、遍历极限与 Blackwell 最优性

#definition[马尔可夫博弈与正则化策略值][
设 $S$、$A$、$B$ 为有限集。映射 $P : S times A times B times S -> bb(R)$ 称为马尔可夫博弈核，如果对每个 $(a, b)$，矩阵 $(P(s, a, b, s'))_(s, s' in S)$ 行随机。实矩阵 $x in bb(R)^(S times A)$ 是行随机策略，当且仅当每个 $x_s$ 是 $A$ 上的概率分布；$y in bb(R)^(S times B)$ 同理。给定代价核 $c$，令
$ c_(x, y)(s) = sum_(a in A) sum_(b in B) x(s, a) y(s, b) c(s, a, b), quad P_(x, y)(s, s') = sum_(a in A) sum_(b in B) x(s, a) y(s, b) P(s, a, b, s'). $
设 $w_A$、$w_B$ 分别为两方的凸、凹正则项，记 $h_(x, y)(s) = w_A(x_s) - w_B(y_s)$。对 $0 <= gamma < 1$ 与 $tau in bb(R)$，定义折扣状态访问分布与正则化值函数
$ d_s^(x, y)(s') = (1 - gamma) (I - gamma P_(x, y))^(-1)(s, s'), quad V_tau^(x, y) = (I - gamma P_(x, y))^(-1) (c_(x, y) + tau h_(x, y)). $
]

#lemma[预解式的性质][
若 $M$ 为行随机矩阵且 $0 <= gamma < 1$，则 $I - gamma M$ 可逆，并且
$ ((I - gamma M)^(-1) r)(s) = sum_(t = 0)^infinity gamma^t (M^t r)(s). $
此外 $norm((I - gamma M)^(-1) r)_infinity <= norm(r)_infinity / (1 - gamma)$，映射 $r mapsto (I - gamma M)^(-1) r$ 保序，且常向量 $lambda bold(1)$ 被送到 $lambda / (1 - gamma) bold(1)$。
]
#proof[由 $norm(gamma M)_infinity <= gamma < 1$ 得 Neumann 级数收敛并给出展开式；其余性质由级数的逐项非负性与范数估计得到。]

由此，$V_tau^(x, y)$ 满足 Bellman 评估方程 $V_tau^(x, y) = c_(x, y) + tau h_(x, y) + gamma P_(x, y) V_tau^(x, y)$，并有两种形式的性能差引理：两策略的值之差等于各自的折扣访问分布对相应阶段差分的加权平均。若 $D_A$、$D_B$ 为两方正则项的界，则单侧扰动满足 $- tau D_B / (1 - gamma) <= V_tau^(x, y)(s) - V_0^(x, y)(s) <= tau D_A / (1 - gamma)$，进而 $norm(V_tau^(x, y) - V_(tau')^(x, y))_infinity <= abs(tau - tau') (D_A + D_B) / (1 - gamma)$。

给定阶段值函数 $Phi : bb(R)^(A times B) -> bb(R)$，令 $Q_v(s)(a, b) = c(s, a, b) + gamma sum_(s' in S) P(s, a, b, s') v(s')$，并定义 Shapley Bellman 算子 $(T_Phi v)(s) = Phi(Q_v(s))$。若 $Phi$ 是 $1$-Lipschitz 的，则 $T_Phi$ 是 $gamma$-压缩，其唯一不动点记为 $V_Phi^*$。

#theorem[Shapley 强对偶定理][
设 $P$ 为马尔可夫博弈核，$0 <= gamma < 1$，$Phi$ 为 $1$-Lipschitz 的阶段值函数。则存在行随机策略对 $(x^*, y^*)$，使它在每个状态上都是阶段博弈的鞍点，并且博弈的极大极小值与极小极大值在每个状态 $s in S$ 处都等于 $V_Phi^*(s)$。在代价与正则项归一化时 $norm(V_Phi^*)_infinity <= 1 / (1 - gamma)$。
]
#proof[压缩性给出最优值函数的唯一性。定义正则化对偶间隙 $G_tau(x, y) = op("max")_(s in S) (op("sup")_(y' in Pi_B) V_tau^(x, y')(s) - op("inf")_(x' in Pi_A) V_tau^(x', y)(s))$；间隙为零恰好刻画逐状态的鞍点性，而若每个状态的阶段间隙不超过 $kappa$，则 $G_tau(x, y) <= 2 kappa / (1 - gamma)$。此外 $G_0(x, y) <= G_tau(x, y) + tau (D_A + D_B) / (1 - gamma)$。]

对有限状态空间上的行随机矩阵 $Q$，令 $C_n(Q) = (n + 1)^(-1) sum_(m = 0)^n Q^m$，并逐元素定义其极限 $Q^*$。

#theorem[Cesàro 极限与 Blackwell 预解式展开][
设 $Q$ 为有限状态空间 $S$ 上的行随机矩阵。则 $bb(R)^S = op("ker")(I - Q) plus.o op("im")(I - Q)$，$C_n(Q) -> Q^*$ 逐元素成立，因而对任意 $r in bb(R)^S$ 有 $C_n(Q) r -> Q^* r$；$Q^*$ 仍行随机，满足 $Q Q^* = Q^* = Q^* Q^*$，并保持所有 $Q$-不变向量。令 $Z(Q) = (I - Q + Q^*)^(-1)$、$H(Q) = Z(Q)(I - Q^*)$，则对任意 $r in bb(R)^S$ 有多链 Poisson 方程
$ (I - Q) H(Q) r + Q^* r = r, $
且对 $0 <= gamma < 1$ 有精确分解
$ (I - gamma Q)^(-1) r = (1 - gamma)^(-1) Q^* r + H(Q) r - (1 - gamma)(I - gamma Q)^(-1) Q H(Q) r, $
其截断误差满足 $norm((I - gamma Q)^(-1) r - (1 - gamma)^(-1) Q^* r - H(Q) r)_infinity <= 2(1 - gamma) norm(H(Q) Q H(Q) r)_infinity$。
]
#proof[直和分解给出到调和子空间上的投影 $Q^*$，并说明 $I - Q + Q^*$ 可逆；$H(Q)$ 是 $I - Q$ 在 $I - Q^*$ 上的 Drazin 群逆，由此得到 Poisson 方程。把预解式展开到二阶即得分解与误差界。]

特别地，$lim_(gamma -> 1^-) (1 - gamma)(I - gamma Q)^(-1) r = Q^* r$，且相对偏差 $(I - gamma Q)^(-1) r - (1 - gamma)^(-1) Q^* r$ 趋于 $H(Q) r$。周期翻转矩阵 $mat(delim: "(", 0, 1; 1, 0)$ 的幂在 $0$ 与 $1$ 之间振荡而不收敛，但其 Cesàro 极限的每个元素均为 $1 / 2$。

在一般和情形，设收益核为 $r$，则未正则化的折扣策略值 $V_gamma^(x, y) = (I - gamma P_(x, y))^(-1) r_(x, y)$ 是 $tau = 0$ 的特例；它是 Bellman 评估方程的唯一解，满足超调比较原理，并对 $(x, y)$ 联合连续。固定对手策略 $y$，最佳响应 Bellman 算子 $T_y$ 是 $gamma$-压缩，其唯一不动点 $v^*(y)$ 对 $y$ 连续。最佳响应对应 $op("BR")_1(y)$ 由逐状态最大化 $Q^*(y)(s, dot)$ 的行随机策略组成，它非空、凸且具闭图，并且 $V_gamma^(x, y) = v^*(y)$ 当且仅当 $x in op("BR")_1(y)$。例如折扣匹配硬币博弈没有纯策略平稳纳什均衡，混合策略均衡则由下述定理保证存在。

#theorem[Fink 均衡存在定理][
设玩家集 $iota$ 与状态集 $S$ 有限，每个玩家 $j$ 的动作集 $A_j$ 非空有限。若 $P : S times (product_(j in iota) A_j) times S -> bb(R)$ 为随机博弈转移核，$u_i(s, a)$ 为玩家 $i$ 的收益，$0 <= gamma < 1$，则存在平稳行为策略组 $sigma$，使得对每个玩家 $i$、状态 $s$ 与任意只改变玩家 $i$ 策略的平稳偏离 $tau$，都有 $V_i^sigma(s) >= V_i^(sigma[i mapsto tau])(s)$，其中
$ r_i^sigma(s) = sum_(a in product_(j in iota) A_j) (product_(j in iota) sigma_j(s, a_j)) u_i(s, a), quad V_i^sigma = (I - gamma P_sigma)^(-1) r_i^sigma. $
]
#proof[对固定策略组，$V_i^sigma$ 是 Bellman 评估方程的唯一解，且关于策略组连续；一步偏离刻画把均衡条件化为每个状态上的有限维阶段最优性条件。策略空间的紧性与最佳响应对应的非空、凸、闭图性给出所需的不动点。两人一般和情形是它的特例。]

最后转向 Blackwell 最优性。设每个状态 $s$ 有非空有限动作集 $A_s$，转移族 $q(s, a, s')$ 与收益 $r(s, a)$ 给定。平稳策略 $f$ 诱导 $Q_f(s, s') = sum_(a in A_s) f(s, a) q(s, a, s')$ 与 $r_f(s) = sum_(a in A_s) f(s, a) r(s, a)$，其归一化折扣值为 $V_gamma^f = (1 - gamma)(I - gamma Q_f)^(-1) r_f$，且 $lim_(gamma -> 1^-) V_gamma^f = Q_f^* r_f$。称 $f$ 是 Blackwell 最优的，如果存在 $0 <= gamma_0 < 1$，使对所有 $gamma_0 <= gamma < 1$、任意平稳策略 $f'$ 与任意状态 $s$ 都有 $V_gamma^(f')(s) <= V_gamma^f(s)$。

#theorem[Blackwell 纯策略存在定理][
每个有限状态、动作集依状态给定且非空的马尔可夫决策过程，都存在确定性决策规则 $d^*$，使纯策略 $delta_(d^*)$ 是 Blackwell 最优的。任意 Blackwell 最优策略在每个初始状态上都达到最大的 Cesàro 平均收益 $Q_f^* r_f$。
]

若 $f$ 是 Blackwell 最优的，则其增益 $phi = Q_f^* r_f$ 与偏差 $h = H(Q_f) r_f$ 满足多链的增益–偏差最优性不等式；反之，从任何满足这些嵌套不等式的 $phi$、$h$ 出发，给 $h$ 加上充分大的正倍数 $M phi$ 即压缩为修正偏差势。存在两状态的例子说明 Blackwell 最优严格强于 Cesàro 增益最优。在两人零和且具完美信息的马尔可夫博弈中，互为 Blackwell 最佳响应的纯策略对拥有满足 Raghavan–Syed 增益与势不等式的修正偏差对；交替纯策略最佳响应轨道从任意初始策略出发都存在，单控制者情形在第 $0$ 步即达到互为最佳响应。一般情形的终止性是 Raghavan–Syed 猜想，已知只需对各状态动作集大小分别形如 $m_A(s) + 1$ 与 $m_B(s) + 1$ 的规范有限博弈验证即可。

== 鞅变换的弱型 (1, 1) 不等式与分数次矩不等式

设 $(Omega, cal(F), mu)$ 为有限测度空间，$(cal(F)_k)_(k in bb(N))$ 为其上的离散滤流。设 $X = (X_k)$ 为实值适应可积过程，$H = (H_k)$ 为可预测过程，即 $H_(k+1)$ 关于 $cal(F)_k$ 可测。鞅变换定义为
$ (H bullet X)_0 = 0， (H bullet X)_(k+1) = (H bullet X)_k + H_(k+1) (X_(k+1) - X_k) $，
并记其运行上确界为 $ (H bullet X)^*_m = max_(0 <= k <= m) abs((H bullet X)_k) $。本节讨论乘子满足 $abs(H_(k+1)) <= 1$ 时的最优弱型估计，以及由它导出的 $0 < p < 1$ 的分数次矩估计。

#definition[Burkholder 的 Bellman 函数][
在 $bb(R)^2$ 上定义
$ U(x, y) = cases(y^2 - x^2 & "若" abs(x) + abs(y) <= 1, 1 - 2 abs(x) & "否则") $。
与之相伴的水平支撑斜率为
$ p(x, y, a) = cases(2 a y - 2 x & "若" abs(x) + abs(y) <= 1, - 2 op("sgn")(x) & "否则") $，
其中 $op("sgn")(0) = 1$。
]

Bellman 函数刻画了弱型估计中的障碍：它在单位菱形内取抛物型表达式 $y^2 - x^2$，在菱形外退化为只依赖 $abs(x)$ 的线性函数。下面的三条性质是证明的骨架。

#lemma[Bellman 函数的初值与线性下界][
对一切 $x in bb(R)$ 有 $U(x, 0) <= 0$；对一切 $x, y in bb(R)$ 有 $- 2 abs(x) <= U(x, y)$，并且
$ bb(1)_(lr(\{ abs(y) >= 1 \})) - 2 abs(x) <= U(x, y) $。
此外，只要 $abs(a) <= 1$，就有 $abs(p(x, y, a)) <= 2$。
]

#proof[
三条下界与初值估计都只需按 $abs(x) + abs(y) <= 1$ 是否成立分两种情形直接计算；斜率界在菱形内由 $abs(2 a y - 2 x) <= 2 (abs(x) + abs(y)) <= 2$ 得到，在菱形外则显然。
]

关键的一步是如下的初等凹性不等式，它把 Bellman 函数与鞅变换的增量对应起来。

#lemma[Bellman 凹性不等式][
对任意 $x, y, d, a in bb(R)$，若 $abs(a) <= 1$，则
$ U(x + d, y + a d) <= U(x, y) + p(x, y, a) d $。
]

#proof[
按点 $(x, y)$ 与 $(x + d, y + a d)$ 是否落在单位菱形内分四种情形讨论；菱形内的情形由 $y^2 - x^2$ 的凹性与 $abs(a) <= 1$ 给出，跨越边界的两种情形利用函数在边界上的连续性，其余情形由对称性得到。
]

#theorem[Burkholder 的最优弱型 (1, 1) 极大不等式][
设 $X$ 为有限测度空间上的实值鞅，$H$ 为可预测乘子且 $abs(H_(k+1)) <= 1$ 几乎处处成立。则对任意 $lambda > 0$ 与任意 $m in bb(N)$，
$ lambda mu(lr(\{ (H bullet X)^*_m > lambda \})) <= 2 integral abs(X_m) dif mu $。
常数 $2$ 是最优的。
]

#proof[
对任意 $lambda > 0$，对截断后的过程反复使用 Bellman 凹性不等式并沿滤流取条件期望，可得障碍下界 $bb(1)_(lr(\{ abs(y) >= 1 \})) <= U(x, y) + 2 abs(x)$ 的随机对应形式；再由初值估计 $U(x, 0) <= 0$ 消去 Bellman 项，即得所述不等式。
]

常数 $2$ 的最优性由两点取值的概率空间上的中心化鞅与取值于 $lr(\{ -1, 1 \})$ 的确定性乘子给出：对任意 $C < 2$，总可以构造这样的例子使弱型不等式在常数 $C$ 下失效。

由弱型估计可通过 Cavalieri 公式（即 $abs(z)^p = p integral_0^infinity t^(p - 1) bb(1)_(lr(\{ abs(z) > t \})) dif t$）得到分数次矩估计。记
$ K_p = frac(2^p, 1 - p)， quad 0 < p < 1 $；
它对 $p < 1$ 严格为正。

#corollary[分数次 $L^p$ 极大矩不等式][
设 $0 < p < 1$。在有限测度空间上，对任意实值鞅 $X$ 与满足 $abs(H_(k+1)) <= 1$ 的可预测乘子 $H$，有
$ integral ((H bullet X)^*_m)^p dif mu <= K_p lr((integral abs(X_m) dif mu))^p $。
特别地，在概率空间上 $bb(E)[((H bullet X)^*_m)^p] <= K_p (bb(E) abs(X_m))^p$。
]

#proof[
对层饼公式中的每一层应用弱型 (1, 1) 估计并积分，积分 $integral_0^infinity t^(p - 2) dif t$ 在 $p < 1$ 时收敛，其值给出因子 $(1 - p)^(-1)$。
]

上述论证还可以局部化到某个确定性时刻 $s$ 之后。令 $cal(F)'_l = cal(F)_(s + l)$，并把过程平移为 $Y_l = X_(s + l) - X_s$，乘子平移为 $H'_(l + 1) = H_(s + l + 1)$，则逐轨道恒有
$ (H' bullet Y)_l = (H bullet X)_(s + l) - (H bullet X)_s $。
把 $X$ 限制在 $cal(F)_s$ 可测事件 $A$ 上并在 $mu|_A$ 下考察时，$Y$ 仍是关于平移滤流的鞅。因此可以在任意滤流上（无需原子性或有限分割假设）得到条件形式。

#theorem[时刻 $s$ 之后的条件分数次极大不等式][
设 $0 < p < 1$，$s <= m$，并设 $A$ 为 $cal(F)_s$ 可测事件。则在任意滤流上几乎处处有
$ bb(E)[ max_(0 <= l <= m - s) abs((H bullet X)_(s + l) - (H bullet X)_s)^p | cal(F)_s ] <= K_p (bb(E)[abs(X_m) | cal(F)_s])^p $。
结合 $abs(X_s) <= bb(E)[abs(X_m) | cal(F)_s]$，可得对整体上确界 $(H bullet X)^*_m$ 的相应估计，其常数仍只依赖 $p$。
]

#proof[
在 $mu|_A$ 下对平移后的鞅 $Y$ 与乘子 $H'$ 应用分数次矩不等式，再用逐轨道恒等式换回原过程；由于 $A$ 可取遍 $cal(F)_s$ 可测事件，集合积分形式等价于条件期望形式。
]

最后，鞅性假设不可去除：在两点空间上取适应可积过程 $X_0 = X_2 = 0$、$X_1 = 1$ 及恒等于 $1$ 的乘子，则 $integral abs(X_2) dif mu = 0$ 而 $(H bullet X)^*_2 = 1$。另一方面，公平硬币游走配以单位乘子给出严格为正的超水平集测度，说明弱型估计的内容并非空泛。

== 分位数过程、纯跳马氏过程与二次量化

设 $P$ 为 $bb(R)$ 上的 Borel 概率测度，$F_P$ 为其分布函数，$q_P$ 为 $F_P$ 的广义逆。把 $q_P$ 延拓到 $bb(R)$：在 $(-infinity, 0]$ 上取其在 $(0, 1)$ 上取值的下确界，在 $[1, infinity)$ 上取上确界；只要 $q_P$ 在 $(0, 1)$ 上有界，该延拓便单调不减，且当 $P$ 无原子时两者沿 $F_P$ 几乎处处相等。记 $ell^infinity(0, 1)$ 为 $(0, 1)$ 上有界函数组成的 Banach 空间，可测函数构成其子空间 $ell_m^infinity(0, 1)$。对样本 $x = (x_1, dots, x_n)$，经验测度的分位数在 $(k/n, (k+1)/n] inter (0, 1)$ 上恰为第 $k$ 个次序统计量，样本含任意多重复值时亦然。

#lemma[经验分位数的有限样本结构][映射 $(bb(R))^n -> ell^infinity(0, 1)$，$x |-> q_(hat(P)_x)$，关于上确界范数是 $1$-Lipschitz 的，并且与单调不减变换相容。]
#proof[次序统计量对逐点扰动的变化不超过扰动的上确界范数，相容性则由次序的保序性得到。]

若 $P$ 的支集含于紧区间 $[a, b]$，并有连续且在该区间上远离零的密度 $f$，则 $q_P$ 在 $(0, 1)$ 上处处可微，导数为 $1/f(q_P(u))$，并满足中值公式 $ q_P(u) - q_P(v) = (u - v) / f(q_P(xi)) $，其中 $xi$ 介于 $u$ 与 $v$ 之间。有界的分位数函数还可由一致有界的连续函数列逐点逼近；$[a, b]$ 上的归一化均匀分布是满足这些假设的例子。

#definition[纯跳马氏链的规范路径律][设 $S$ 为可数离散状态空间，$iota$ 为有限通道集，$Delta_i : S -> S$ 为跳映射，$Phi_i : S -> bb(R)$ 为通道速率，总跳率为 $lambda(x) = sum_(i in iota) Phi_i(x)$。从 $x$ 出发，等待时间服从参数为 $lambda(x)$ 的指数分布（$lambda(x) = 0$ 时取为 $+infinity$），跳后状态以概率 $Phi_i(x)/lambda(x)$ 取 $Delta_i(x)$。由这两个核生成的取值于 $S times [0, infinity]$ 的马氏链路径律记为 $bb(P)_(x_0)$。]

由轨道读出第 $l$ 次跳时 $sigma_l$、时段 $(0, t]$ 内的跳数 $N_t$ 以及右连续分段常值的状态过程 $X_t$。

#theorem[非爆炸与 Lyapunov 矩估计][若总跳率一致有界，$lambda(x) <= Lambda$，则对任意 $theta > 0$、$T >= 0$ 有 $ bb(P)_(x_0)(sigma_n <= T) <= e^(theta T) (Lambda/(Lambda + theta))^n $，故跳时几乎必然趋于无穷，各时刻的跳数几乎必然有限。更一般地，设 $V : S -> bb(R)$ 非负、水平集 $lr(\{ x | V(x) <= B \})$ 皆有限，且生成元 $L$ 满足 $L V <= c V$（$c >= 0$），则 $ bb(E)_(x_0)[V(X_T)] <= e^(c T) V(x_0) $，且跳时几乎必然趋于无穷。]
#proof[指数等待时间的尾概率给出指数界，对 $n$ 个增量求和即得跳时的下界。Lyapunov 情形下，在过程离开水平集之前作 Dynkin 型估计并令水平集趋于整个空间，同时得到矩界与非爆炸。]

同一论证给出 Dynkin 公式：若 $f^2 <= K W$ 且 $(L f)^2 <= K W$，则 $ bb(E)_(x_0)[f(X_T)] - f(x_0) = integral_0^T bb(E)_(x_0)[(L f)(X_s)] dif s $。被 Lyapunov 函数线性控制的观测量均可积；在有限水平集之外停止跳的链，其路径律在轨道始终留在该水平集内的事件上与原链一致。

状态空间有限时，条件等待时间积分给出更新积分方程，由此认出半群 $ bb(E)_(x_0)[f(X_t)] = (e^(t Q) f)(x_0) $，其中 $Q$ 是由跳映射与速率确定的零行和保守速率矩阵。矩阵指数的一阶与二阶 Duhamel 扰动公式及其逐坐标变体给出有限增量 $e^(t(X + Z)) - e^(t X)$ 的积分表示，同样的公式在一般实 Banach 代数中成立。两个系统的分裂耦合在共享通道上以速率 $min(Phi_(1,i)(x_1), Phi_(2,i)(x_2))$ 同时跳，总跳率等于 $sum_i max(Phi_(1,i)(x_1), Phi_(2,i)(x_2))$，两边缘的生成元不变，从对角线出发的两个相同系统几乎必然始终重合。速率 $2^n$ 的纯生过程几乎必然爆炸，而在 $lr(\{ 0 \})$ 之外停止后得到的链几乎必然非爆炸；线性速率 $n + 1$ 的 Yule 过程速率无界却几乎必然非爆炸，并满足 $ bb(E)_(n_0)[X_t + 1] <= e^t (n_0 + 1) $。

#definition[二次量化误差与最优 n-均值][设 $X$ 为伪度量空间，$P$ 为其上的测度。对非空有限码本 $alpha subset.eq X$，点 $a in alpha$ 的闭 Voronoi 区域是 $lr(\{ x in X | d(x, a) = min_(b in alpha) d(x, b) \})$，失真为 $ D(P, alpha) = integral x, min_(a in alpha) d(x, a)^2 dif P $。第 $n$ 个量化误差是 $V_n(P) = inf_lr(\{ D(P, alpha) | abs(alpha) <= n \})$（码本取遍非空者）；失真达到 $V_n(P)$ 的码本称为最优 $n$-均值。]

#theorem[重心 Voronoi 性质][设 $E$ 为可分实 Hilbert 空间，$P$ 为其二阶矩有限的概率测度，$n$ 不超过 $P$ 的支集的势。若 $alpha$ 是 $P$ 的最优 $n$-均值，则每个码点都是其 Voronoi 区域上关于 $P$ 的条件期望；开、闭 Voronoi 区域 $P$-几乎处处相等，区域的边界与不同区域的两两交叠都是 $P$-零测集，所有码点都落在 $P$ 的支集的闭凸包中。]
#proof[把每个码点换成其 Voronoi 区域的重心，由平方距离的 Pythagoras 恒等式知失真不增，最优性迫使它不能严格下降，故码点已是重心；重心表示随即给出边界与交叠的零测性以及码点的凸包定位。]

在适当赋范群上，二阶矩有限的概率测度对每个 $n >= 1$ 都存在最优 $n$-均值；若支集无限，则最优 $n$-均值恰有 $n$ 个点且 $V_n(P) > 0$。Hilbert 空间上唯一的最优 $1$-均值是均值 $integral x dif P$，且 $V_1(P)$ 等于方差。量化维数由 $ 2 log n / (-log V_n(P)) -> D $ 定义，几何衰减蕴含维数为零。Voronoi 区域是闭集、可测且覆盖全空间，增大码本不增大失真。例如 $P = (delta_0 + delta_2)/2$ 的唯一最优 $1$-均值为 $lr(\{ 1 \})$ 且 $V_1(P) = 1$；$[0, 2)$ 上均匀分布的 $V_1(P) = 1/3$，码本 $lr(\{ 1/2, 3/2 \})$ 的失真为 $1/12$。对正整数上严格正的离散律，最优 $n$-均值由唯一的严格递增整数分割点 $1 = c_0 < dots < c_(n-1)$ 刻画：码点是各连续 Voronoi 区间上的条件均值，失真等于各区间平方误差之和；几何分布 $p_j = 2^(-j)$ 是满足全部假设的例子。

== 路径二次变差、Stieltjes 积分与时间加权 Wiener 增量

设 $a <= b$，$X$ 与 $V$ 是 $[a, b]$ 上的连续函数，$(tau_k)$ 是 $[a, b]$ 的一族单调分割，其网格随 $k$ 趋于零。记左端点二次和为 $sum_i (X_(tau_(k, i+1)) - X_(tau_(k, i)))^2$。若这些和以及对连续测试函数加权后的版本都收敛，则称 $V$ 为 $X$ 沿 $(tau_k)$ 的路径二次变差。

#theorem[Föllmer 前缀和刻画][
在上述连续性假设下，若对每个 $t in [a, b]$，阈值二次和
$ sum_(tau_(k, i) <= t) (X_(tau_(k, i+1)) - X_(tau_(k, i)))^2 $
收敛到 $V$ 在 $[a, t]$ 上的相应增量，则把 $tau_(k, i)$ 换成 $tau_(k, i+1)$ 所得的右端点阈值和同样收敛，反之亦然；该条件又与对连续测试函数的加权二次和的收敛等价。
]

#proof[右端点与左端点阈值和只相差至多两个小区间上的项，由 $X$ 的一致连续性知其贡献随网格趋于零；测试函数形式与前缀和形式的相互推出则由连续函数的一致逼近与 $V$ 的连续性得到。]

于是 $X$ 对自身的左端点 Itô 和收敛到 $(X_b^2 - X_a^2 - (V_b - V_a)) / 2$。若 $A$ 在 $[a, b]$ 上连续且有界变差，则它沿任何网格趋于零的单调分割族的路径二次变差为零，由此得到沿分割的确定性分部积分公式。光滑轨道 $t^2$ 沿均匀分割的路径二次变差为零，而存在连续轨道其路径二次变差为恒等函数却不具有界变差，说明二次变差与全变差互不控制。

逐轨道地，对随机过程 $Y$ 与 $A$ 定义有限变差 Stieltjes 过程积分：当 $r arrow.r.bar A_r (omega)$ 在 $[0, t]$ 上有界变差时取它在 $(0, t]$ 上的 Riemann–Stieltjes 积分，否则定义为 $0$。若两条轨道连续，则带标签的 Riemann–Stieltjes 和与左端点 Itô 和都收敛到该积分；它对被积函数左可加，对积分器右线性，常数被积函数给出 $c (A_t - A_0)$，且关于时间连续。若 $A$ 由局部可积密度给出，即 $A_u = integral_0^u b_s dif s$，则该积分就是 $integral_0^t Y_s b_s dif s$。当 $Y$ 与 $A$ 连续且适应时，所得过程仍适应；若 $A$ 的轨道局部有界变差，则它还是可预测的。

#theorem[有限变差 Stieltjes 分部积分][
设 $A (omega)$ 与 $B (omega)$ 在 $[0, t]$ 上连续且有界变差，则
$ integral_0^t A_s dif B_s + integral_0^t B_s dif A_s = A_t B_t - A_0 B_0 $
特别地，
$ integral_0^t A_s dif A_s = (A_t^2 - A_0^2) / 2 $
]

#proof[在每个分割上对乘积 $A B$ 作 Abel 分部求和，再令网格趋于零；连续性保证端点项与余项收敛。]

#definition[时间加权 Wiener 增量][
设 $W$ 是取值于实向量空间的随机过程，$s <= t$。其时间加权增量定义为
$ Delta_(s, t) (omega) = (t - s) W_t (omega) - integral_s^t W_r (omega) dif r $
其 $m$ 点等距左矩形近似为
$ Delta_(s, t)^(m) (omega) = (t - s) W_t (omega) - (t - s) / m sum_(ell = 0)^(m - 1) W_(s + ell (t - s) / m) (omega) $
]

当轨道在 $[s, t]$ 上连续时，这些近似逐点收敛到 $Delta_(s, t)$。对有限维柱状布朗运动 $W_t = sum_j beta_j (t) e_j$，其中 $e_j$ 为正交归一系，各项矩公式是标量情形的逐坐标叠加。

#theorem[加权增量的分布、矩与求积误差][
设 $B$ 为标准布朗运动，$s <= t$。则 $Delta_(s, t)$ 服从中心高斯分布 $cal(N)(0, (t - s)^3 / 3)$，二阶矩为 $(t - s)^3 / 3$，一般地
$ bb(E)[abs(Delta_(s, t))^(2 q)] = (2 q - 1)!! ((t - s)^3 / 3)^q $
且 $bb(E)[(B_t - B_s) Delta_(s, t)] = (t - s)^2 / 2$。近似 $Delta_(s, t)^(m)$ 仍为中心高斯变量，其二阶矩为 $(t - s)^3 (m + 1)(2 m + 1) / (6 m^2)$，并且
$ bb(E)[(Delta_(s, t) - Delta_(s, t)^(m))^2] = (t - s)^3 / (3 m^2) <= (t - s)^3 / (3 m) $
右端在 $m = 1$ 时取到。若 $e_1, dots, e_M$ 正交归一，则相应地 $bb(E)[norm(W_t - W_s)^2] = M (t - s)$，$bb(E)[norm(Delta_(s, t))^2] = (M / 3) (t - s)^3$，而求积误差的平方为 $M (t - s)^3 / (3 m^2)$；特别地当 $m (t - s) >= 1$ 时它不超过 $(M / 3) (t - s)^5$，并在 $m (t - s) = 1$ 时取到。
]

#proof[由 Paley–Wiener–Zygmund 分部积分，$Delta_(s, t)$ 几乎必然等于随机积分 $integral_s^t (r - s) dif B_r$，故为中心高斯变量，矩公式由 Itô 等距与高斯矩的递推给出；求积误差由精确二阶矩相减得到。]

此外，区间 $[s, t]$ 上全体增量所生成的 $sigma$-代数与 $cal(F)_s$ 独立，因而 $Delta_(s, t)$ 及其近似也与 $cal(F)_s$ 独立，并与任意 $cal(F)_s$-可测的平方可积变量正交；相应的乘积期望分解成立。

对布朗 Itô 积分，定义累积二次协变差 $chevron.l H, K chevron.r_t = integral_0^t H_s K_s dif s$。若 $A$ 适应、连续、递增、初值为零且每时刻可积，并使 $M^2 - A$ 成为鞅，则称 $A$ 为 $M$ 的可预测二次变差。

#theorem[Kunita–Watanabe 不等式][
对局部平方可积的 $H, K$，有
$ abs(integral_0^t H_s K_s dif s) <= sqrt(integral_0^t H_s^2 dif s) sqrt(integral_0^t K_s^2 dif s) $
更强地，$chevron.l H, K chevron.r_t$ 在 $[s, t]$ 上的全变差等于 $integral_s^t abs(H_u K_u) dif u$；$chevron.l H, K chevron.r_t$ 可由 $chevron.l H + K chevron.r$ 与 $chevron.l H - K chevron.r$ 经极化恒等式表示。
]

#proof[在每个分割上对离散二次协变差应用 Cauchy–Schwarz 不等式，取极限得积分形式；再对分割取上确界，并用单调逼近得到全变差形式。]

作为其后果，平方 Itô 积分减去其括号后是鞅，两个 Itô 积分之积减去相应协变差后也是鞅，而 $chevron.l H chevron.r$ 正是 Itô 积分 $integral H dif B$ 的可预测二次变差。

#corollary[分解与可预测二次变差的唯一性][
在有限测度空间上，若连续局部鞅 $M$ 满足 $M_0 = 0$ 且其轨道局部有界变差，则 $M$ 几乎必然恒为零。因此，若 $M + A$ 与 $N + B$ 是同一连续半鞅的两个分解，其中 $M, N$ 为连续局部鞅，$A, B$ 为初值为零的连续局部有界变差过程，则 $M = N$ 且 $A = B$ 几乎必然成立；可预测二次变差在不可区分的意义下唯一。
]

#proof[两个分解相减后，$M - N = B - A$ 是连续局部鞅且轨道局部有界变差，由有界变差局部鞅消失定理为零。]

在 Wiener 空间上存在非平凡概率空间、滤子以及非常值鞅及其可预测二次变差，说明上述概念并非空泛；反例则表明零过程未必是给定非平凡连续鞅的可预测二次变差。

== 多元 copula：Fréchet–Hoeffding 界、Sklar 定理与生存结构

设 $d$ 为正整数，记 $I = [0, 1]$。对 $a <= b$ 属于 $I^d$ 与 $S subset.eq \{1, dots, d\}$，令 $v_S^(a, b)$ 为超矩形 $[a, b]$ 的顶点：第 $i$ 个坐标在 $i in S$ 时取 $a_i$，否则取 $b_i$。

#definition[超矩形体积与 $d$ 维 copula][
对函数 $C : I^d -> bb(R)$，定义
$ V_C([a, b]) = sum_(S subset.eq \{1, dots, d\}) (-1)^(|S|) C(v_S^(a, b)) $。
称 $C$ 为 $d$ 维 copula，如果：某个坐标为 $0$ 时 $C(u) = 0$；把一个坐标换成 $t$、其余坐标保持为 $1$ 时，$C$ 的值为 $t$；并且对一切 $a <= b$ 有 $V_C([a, b]) >= 0$。
]

若 $C$ 是随机向量 $Y$ 的联合分布函数，则 $V_C([a, b])$ 等于矩形事件 $lr(\{ omega : a_i < Y_i(omega) <= b_i, i in \{1, dots, d\} \})$ 的概率。$d$ 维 copula 按逐点比较构成偏序集，两个 copula 的凸组合仍是 copula。

#proposition[基本性质][
每个 $d$ 维 copula 取值于 $[0, 1]$，对每个坐标单调不减，并且
$ abs(C(v) - C(u)) <= sum_(i=1)^d abs(v_i - u_i) $，
因而在 $I^d$ 上连续。把若干坐标固定为 $1$ 得到低维边缘，它仍是 copula；坐标置换给出该偏序集上的序自同构；$d = 2$ 时这一概念与二元 copula 完全一致。
]
#proof[固定其余坐标时，体积的非负性给出单坐标单调性，体积公式给出单坐标增量不超过该坐标的增量；沿各坐标依次移动并累加即得所述的界。]

两个典型 copula 是独立 copula $Pi_d(u) = product_(i=1)^d u_i$ 与同单调 copula $M_d(u) = op("min")_i u_i$。

#theorem[Fréchet–Hoeffding 界及其尖锐性][
设 $d >= 1$。对任意 $d$ 维 copula $C$ 与 $u in I^d$，
$ W_d(u) <= C(u) <= M_d(u), quad W_d(u) = op("max")(sum_(i=1)^d u_i - (d - 1), 0) $。
$M_d$ 是 copula，且是该偏序集中的最大元；$W_d$ 是 copula 当且仅当 $d <= 2$。对每个点 $u^*$，存在 copula $C$ 使 $C(u^*) = W_d(u^*)$，所以 $W_d$ 是逐点下包络；但当 $d >= 3$ 时不存在按逐点序最小的 copula。
]
#proof[上界由单调性与均匀边缘直接得到，下界由接地性与边缘条件经容斥得到。$W_d$ 在 $[1/2, 1]^d$ 上的体积等于 $1 - d/2$，在 $d >= 3$ 时为负，故此时它不是 copula。逐点达到下界由锚定在 $u^*$ 的循环移位 copula 实现。]

每个 copula 唯一决定 $I^d$ 上的一个 Borel 概率测度 $mu_C$，它满足 $mu_C(lr(\{ x : x_i <= u_i, i in \{1, dots, d\} \})) = C(u)$，各一维边缘都是均匀测度且无原子，每个坐标超平面都是零测集。反之，$bb(R)^d$ 上的概率测度由它对下正象限的概率唯一确定。

#theorem[多元 Sklar 定理][
设 $pi$ 是 $bb(R)^d$ 上的 Borel 概率测度，$F_pi(x) = pi(lr(\{ z : z_i <= x_i, i in \{1, dots, d\} \}))$ 为其联合分布函数，$F_i$ 为第 $i$ 个坐标的边缘分布函数。则存在 $d$ 维 copula $C$ 使得
$ F_pi(x) = C(F_1(x_1), dots, F_d(x_d)) $。
若各边缘无原子，则这样的 $C$ 唯一。
]
#proof[无原子时，下正象限构成生成乘积 $sigma$-代数的 $pi$-系，表示式中的 copula 由这些概率唯一确定。一般情形借助 Rüschendorf 的随机化概率积分变换，把任意边缘分布拉成均匀分布后再取联合律的 copula。]

若边缘有原子，唯一性可能失效：对点质量测度，每个 copula 都满足 Sklar 等式。另一方面，独立 copula 对应的测度是乘积测度，$M_d$ 对应的测度是对角线上的推前测度；沿各坐标作严格单调变换不改变 Sklar copula。

生存对偶 $hat(C)(u) = V_C([1 - u, 1])$ 仍是 $d$ 维 copula，并满足 $V_(hat(C))([a, b]) = V_C([1 - b, 1 - a])$；它是对合，且与凸组合、边缘和坐标置换相容。$Pi_d$ 与 $M_d$ 在对合下不变。

#example[Farlie–Gumbel–Morgenstern 族][
当 $d >= 2$ 且 $theta in [-1, 1]$ 时，
$ C_theta^"FGM"(u) = (product_(i=1)^d u_i) (1 + theta product_(i=1)^d (1 - u_i)) $
是 $d$ 维 copula。$theta = 0$ 时它是独立 copula；它的每个真子集边缘以及每个低维边缘都退化为独立 copula；其生存 copula 是参数为 $(-1)^d theta$ 的同一族成员。$d = 1$、$theta = 1$ 时该表达式不满足均匀边缘，因而不是 copula。
]

#theorem[分位数推前联合律与次序统计量][
设 $C$ 为 $d$ 维 copula，$mu_1, dots, mu_d$ 为 $bb(R)$ 上任意概率测度，允许有原子。把 $mu_C$ 沿 $u mapsto (F_(mu_1)^(-1)(u_1), dots, F_(mu_d)^(-1)(u_d))$ 推前，得到 $bb(R)^d$ 上的概率测度，其第 $i$ 个边缘恰为 $mu_i$，联合分布函数为 $C(F_(mu_1)(x_1), dots, F_(mu_d)(x_d))$；对任意坐标子集也有相应的边缘公式。把 $C$ 换成生存 copula 并把自变量换成 $1 - u_i$，得到生存联合律，它与生存分位数耦合一致，且各边缘仍为 $mu_i$；若每个 $mu_i$ 在 $(-infinity, 0]$ 上无质量，则该测度几乎必然支撑在正象限内。
此外，记 $N(omega) = abs(lr(\{ i in \{1, dots, d\} : omega in B_i \}))$ 为事件 $B_1, dots, B_d$ 中含有 $omega$ 的个数。对 $1 <= m <= d$，
$ P(m <= N(omega)) = sum_(J subset.eq \{1, dots, d\}, abs(J) >= m) (-1)^(abs(J) - m) binom(abs(J) - 1, m - 1) P(inter.big_(i in J) B_i) $。
代入 $B_i = \{ Y_i <= x \}$ 得到联合律下第 $m$ 小次序统计量的分布函数；特别地，最大值的分布函数为 $C(F_(mu_1)(x), dots, F_(mu_d)(x))$，最小值的生存函数由生存 copula 给出。
]
#proof[边缘与联合分布函数的结论由分位数变换和 $mu_C$ 的下正象限公式直接算出；次序统计量的公式是 Jordan 的容斥恒等式在相应事件上的应用。]

== 风险包络、对偶理论与鲁棒马尔可夫决策过程

设 $iota$ 为有限集合，$Delta_iota$ 为其上概率分布构成的单纯形。风险包络理论从一个取值于扩充实数的函数 $g : (iota -> bb(R)) -> overline(bb(R))$ 出发，由它同时生成一个概率分布的模糊集与一个最坏情形风险度量。

#definition[风险包络生成元][
称 $g$ 为凸风险包络生成元，如果它是真函数，其实上图 $lr(\{ (p, t) | g(p) <= t \})$ 为凸集，它下半连续，并且存在概率分布 $p$ 使 $g(p) < 0$。其生成的模糊集为
$ Q(g) = lr(\{ q in Delta_iota | g(q) <= 0 \}) , $
相应的风险度量为
$ rho_g (eta) = sup_(q in Q(g)) sum_(i in iota) q_i eta_i . $
]

#theorem[风险包络的基本性质][
若 $g$ 为凸风险包络生成元，则 $Q(g)$ 为凸集，上确界 $rho_g(eta)$ 由某个 $q in Q(g)$ 取到，并且 $rho_g$ 是相干风险度量：它单调、平移不变、正齐次且次可加。若 $g$ 在所有概率分布上取有限值，则 $Q(g)$ 中存在严格正的分布。
]
#proof[凸性由上图的凸性直接得到；上确界的取到依赖单纯形的紧性与 $g$ 的下半连续性；相干性各条都是取上确界的直接后果。]

若 $delta mapsto g_delta (q)$ 对每个概率分布 $q$ 严格递减，则模糊集随 $delta$ 扩大，$rho_(g_delta)(eta)$ 关于 $delta$ 单调。两个极端情形是：$Q(g) = lr(\{ q_0 \})$ 时 $rho_g$ 退化为线性期望 $sum_i q_(0,i) eta_i$；$Q(g) = Delta_iota$ 时退化为坐标最大值 $op("max")_i eta_i$，此时 $rho_g(eta) <= c$ 当且仅当每个 $eta_i <= c$。

对偶理论以 $chevron.l x, y chevron.r = sum_i x_i y_i$ 作配对。记 $g^star$ 为 $g$ 的 Legendre–Fenchel 共轭，$tilde(P)_f (w, lambda)$ 为 $f$ 的闭透视函数，它在 $lambda > 0$ 时由透视函数给出，在 $lambda = 0$ 时由衰退函数给出。

#theorem[Fenchel–perspective 强对偶][
对任意凸风险包络生成元 $g$ 与 $eta : iota -> bb(R)$，有 $(g^star)^star = g$，并且
$ rho_g(eta) = inf_(lambda > 0) sup_(q in Delta_iota) lr(( chevron.l q, eta chevron.r - lambda g(q) )) = inf_(lambda >= 0) tilde(P)_(g^star) (eta, lambda) . $
若 $g$ 在某个概率分布的邻域上有界，或 $g$ 的有效定义域含于 $Delta_iota$，则下确界可以取到。
]
#proof[弱对偶由共轭不等式与透视函数的定义给出。反向不等式对二元扰动集作 Lagrange 乘子分离，再用 Fenchel–Moreau 定理把 $g$ 换成其双共轭。]

三个典型生成元都可以用上述对偶写出显式表达。固定严格正分布 $p$。条件风险价值由 $g^("CVaR")_alpha (q) = (1 - alpha) op("max")_i (q_i / p_i) - 1$ 生成，其模糊集与范数对称形式 $op("max")_i abs(q_i) / p_i <= (1 - alpha)^(-1)$ 生成的模糊集相同，并满足 Rockafellar–Uryasev 型下确界公式。熵风险价值由 $g^("EVaR")_alpha (q) = sum_i q_i op("log")(q_i / p_i) + op("log")(1 - alpha)$ 生成，它在单纯形外取 $+infinity$，并且
$ rho_(g^("EVaR")_alpha) (eta) = inf_(lambda > 0) lambda op("log") lr(( (1 - alpha)^(-1) sum_i p_i op("exp")(eta_i / lambda) )) . $
全变差生成元 $g^("TV")_delta (q) = 1/2 sum_i abs(q_i - p_i) - delta$ 生成的模糊集是半径 $delta$ 的全变差球，其风险度量可分解为条件风险价值与最坏情形风险的凸组合。

#definition[鲁棒马尔可夫决策过程的不确定集][
设状态空间 $S$ 与动作空间 $A$ 有限。平稳随机策略是映射 $pi : S -> A -> bb(R)$，使每个 $pi(s)$ 为概率分布；转移核是 $P : S -> A -> S -> bb(R)$，使每个 $P(s,a)$ 为概率分布。不确定集 $cal(P)$ 是转移核的集合。其 $(s,a)$-矩形扩张是各切片 $lr(\{ P(s,a) | P in cal(P) \})$ 的直积，$s$-矩形扩张是各状态切片 $lr(\{ P(s) | P in cal(P) \})$ 的直积；$r$-矩形与广义矩形不确定集则由有限个因子集与因子权重生成。
]

给定报酬 $r$ 与折扣因子 $gamma in [0,1)$，名义策略 Bellman 算子为
$ (T^pi_P v)(s) = sum_a pi(s,a) sum_(s') P(s,a,s') lr(( r(s,a,s') + gamma v(s') )) . $
鲁棒 $s$-矩形算子对 $P in cal(P)$ 取下确界，$(s,a)$-矩形算子先对每个 $(s,a)$ 取下确界再按策略加权，最优算子再对策略取上确界。

#theorem[压缩性与平稳最优性][
设 $cal(P)$ 非空且 $s$-矩形。则鲁棒 Bellman 算子在 $S -> bb(R)$ 上是压缩系数为 $gamma$ 的压缩映射，其不动点分别给出策略值 $u^pi$ 与最优值 $u^*$。对每个初始分布 $mu$ 有
$ sum_s mu(s) u^pi(s) = inf_(P in cal(P)) sum_s mu(s) v^(pi,P)(s) , $
其中 $v^(pi,P)$ 为名义值函数；并且存在与 $mu$ 无关的最优平稳策略。
]
#proof[压缩性对下确界与上确界封闭，故由 Banach 不动点定理得到唯一不动点，名义值函数另有 Neumann 级数表示；最优策略由逐状态取最大值得到。]

#theorem[动态规划相容性与矩形性][
设 $cal(P)$ 非空、紧且凸。强 $s$-动态规划相容性、值可行性条件与强 $s$-同时可解性三者等价，并且等价于 $cal(P)$ 为 $s$-矩形；这里强 $s$-同时可解性是指对任意张量 $V$，存在 $P in cal(P)$ 在所有状态上同时极小化 $sum_a sum_(s') P(s,a,s') V(s,a,s')$。$(s,a)$ 情形有相应的等价。
]

于是在弱 $s$-相容性、紧性与凸性下，历史依赖策略与历史依赖对手所给出的四个极小极大值都等于 $sum_s mu(s) u^*(s)$，且存在与 $mu$ 无关的最优平稳策略；弱 $(s,a)$-相容性下该策略可取为确定性的。这些条件不可减弱：非凸的五点不确定集可以满足两种强同时可解性却不是矩形集；三点状态空间上存在紧凸核集，违反弱 $s$-同时可解性并具有严格的对偶间隙。

== 群试：模型、信息论下界与成对检验算法的最优性

设 $U$ 为有限总体，其上给定缺陷标记。完美混合检验以池 $Q subset.eq U$ 为查询：池中含缺陷元时答“是”，否则答“否”。自适应策略是一棵二叉决策树，内部结点标有被检池，两个子树对应两种回答，叶结点输出一个缺陷元集合。称树在 $U$ 上可分辨，若它查询的每个池都含于 $U$，且对每个标记都输出 $U$ 中恰为缺陷元的集合。树的查询代价是所走路径的长度。

#definition[二项期望代价][设每个元独立地以概率 $p$ 为缺陷元。树 $T$ 在 $U$ 上的二项期望代价是对 $U$ 上所有标记求和所得的 $sum_(w) product_(i in U) cases(p & "若" w(i) = 1, 1 - p & "否则") c(T, w)$，其中 $c(T, w)$ 是 $T$ 在标记 $w$ 下的查询代价。在独立伯努利乘积空间上，路径代价的积分与此相等。]

更一般的模型把缺陷集看作随机超边：设 $V$ 为有限顶点集，$cal(D)$ 为 $2^V$ 上的概率分布。记 $p_v$ 为含 $v$ 的超边的总概率，$mu = sum_(v in V) p_v$ 为感染顶点数的期望，$w(S) = sum_(e subset.eq S) cal(D)(e)$。检验结果由贝叶斯公式给出后验分布；独立伯努利先验与按社群分层的先验是其两个特例。

#proposition[熵与感染数的集中][社群先验的以 2 为底的香农熵有精确公式，并按社群可加地分解。感染顶点数的方差在独立先验下为 $sum_(v in V) p_v (1 - p_v)$，在社群先验下为 $sum_(j in iota) q_j (abs(F_j) p_j (1 - p_j) + (1 - q_j) (abs(F_j) p_j)^2)$，由切比雪夫不等式给出尾部界 $"Pr"(abs(e^*) > 2 mu) <= "Var"(abs(e^*)) / mu^2$。]

下界来自查询轨迹的前缀自由性：轨迹是沿路径记录的回答串，其长度等于查询代价；若输出映射是单射，则轨迹映射是单射的无前缀码。

#theorem[信息论下界][设先验的支集为非空超边族 $cal(E)$，$P_e$ 为误差概率，$h_2$ 为二元熵函数。任何自适应决策树的期望检验次数满足 $H_2(cal(D)) - h_2(P_e) - P_e log_2 abs(cal(E)) <= bb(E)[L]$，且 $log_2 abs(cal(E))$ 可换成 $log_2 (abs(cal(E)) - 1)$；零误差时得到 $H_2(cal(D)) <= bb(E)[L]$，此界对随机化算法与非自适应方案同样成立。]

#proof[零误差时轨迹给出单射的无前缀码，由 Kraft 不等式与熵的凹性即得期望长度至少为 $H_2(cal(D))$；有误差时用 Fano 不等式，随机化情形再对随机币取平均并应用 Jensen 不等式。]

朴素界 $(1 - P_e) H_2(cal(D)) <= bb(E)[L]$ 一般不成立：单顶点上两个概率各为 $1/2$ 的目标，不作任何查询的树已有 $P_e = 1/2$；误差预算任意小时，线性界与真实下界的差距也可以无界。结构化实例上另有缺块下界与嵌套前缀族上的分离例子。

#theorem[Kraft 型上界][设 $c$ 为 $A$ 上的无前缀二元码。先整池检验 $A$，阳性时按码递归二分，则对每个超边 $e$ 都能恢复 $e inter A$，所用检验次数至多为 $1 + 2 sum_(v in e inter A) op("len")(c(v))$。由此，对任意超边先验存在期望代价由先验熵控制的零误差自适应树。]

贪心自适应算法分两个阶段。第一阶段从候选集 $S$ 出发反复删去顶点，直到 $w(S')$ 落入 $lr([c, 1 - c])$，或再删去任一顶点都会使 $w$ 跌破 $c$。第二阶段在候选集上逐个检验，在 $d$-正则超图上则依次检验已排除超边的补集。

#theorem[贪心自适应树的零误差性][对任意超边先验与任意阈值 $c in (0, 1/2)$，两阶段贪心自适应树都能零误差地恢复真实超边，$d$-正则变体亦然。其查询代价恰为两阶段代价之和。]

#proof[每步检验后按贝叶斯公式更新后验并删去与观测不相容的超边，故真实超边始终留在候选集中；第二阶段可靠，于是整体零误差。]

嵌套算法把状态分为三个两两不交的集合：已确认的缺陷集 $D$、尚未检验的二项集 $B$、已知含缺陷的活跃集 $C$，每个查询池或含于 $B$，或含于 $C$。每个嵌套算法都可分辨 $U$。成对检验算法每次只在 $C$ 中取两个元作检验。记 $gamma_p(n)$ 为它在 $n$ 个元上的二项期望代价，令 $q = 1 - p$，则 $gamma_p(0) = 0$，$gamma_p(1) = 1$，且 $gamma_p(n + 2) = 2 - q^2 + q gamma_p(n) + (1 - q) gamma_p(n + 1)$。

#theorem[成对检验算法的最优性][设 $p in lr([(2 - sqrt(2)) / 2, (3 - sqrt(5)) / 2])$。则 $U$ 上任何嵌套算法的二项期望代价都不小于 $gamma_p(abs(U))$，成对检验算法取到等号；在开区间上取等号的嵌套算法必为成对检验算法。端点处等号可由别的嵌套算法取到。对所有规模同时成立的最优性恰在闭区间上成立，唯一最优性恰在开区间上成立；同样的结论对积分意义下的期望代价也成立。]

#proof[对嵌套状态 $(B, C)$ 的加权条件代价作归纳，关键在于一步差分不等式 $gamma_p(m + 1) - gamma_p(m) <= 1$ 以及各步差分的次序。]

二项随机 $d$-一致超图 $G_r(n, d)$ 中每个 $d$-元子集独立地以概率 $r$ 成为超边，其期望超边数存在相变，稠密团情形与稀疏情形各有相应的界。

== 序贯蒙特卡洛：重采样方案与粒子滤波

设 $Delta_n = lr(\{ w in bb(R)^(n+1) | w_i >= 0, sum_i w_i = 1 \})$ 为标准单纯形，其元素称为权重。记累积权重 $S_w(i) = sum_(j <= i) w_j$，并约定 $S_w(-1) = 0$。对 $u in [0, 1)$，广义逆分布函数 $F_w^(-1)(u)$ 是满足 $u < S_w(i)$ 的最小指标 $i$。它由条件 $S_w(i-1) <= u < S_w(i)$ 唯一刻画，并且 $(w, u) mapsto F_w^(-1)(u)$ 在 $Delta_n times bb(R)$ 上联合可测。对权重 $w$ 与函数 $phi$ 记 $mu_w(phi) = sum_i w_i phi(i)$。

#definition[重采样方案][给定祖先向量 $a : {0, dots, m} -> {0, dots, n}$，令 $C_j(a)$ 为 $a$ 中等于 $j$ 的分量个数，并记重采样经验均值为 $hat(phi)_(m+1)(a) = frac(1, m+1) sum_(k=0)^m phi(a_k)$。多项式重采样按权重 $w$ 独立抽取 $m+1$ 个指标；分层重采样取独立的均匀变量 $V_0, dots, V_m$，令第 $k$ 个指标为 $F_w^(-1)(frac(k + V_k, m+1))$；系统重采样只取一个均匀变量 $V$，令第 $k$ 个指标为 $F_w^(-1)(frac(k + V, m+1))$。]

三者都是从 $Delta_n$ 到祖先向量的马尔可夫核，多项式重采样下后代计数向量服从参数为 $(m+1, w)$ 的多项分布。称重采样核 $R$ 以常数 $C >= 0$ 为 $L^2$ 相合的，若它无偏，即 $bb(E)_(R(w))[hat(phi)_(m+1)] = mu_w(phi)$，且均方误差被 $C norm(phi)_infinity^2 / (m+1)$ 控制。

#theorem[重采样均值的方差][在多项式重采样下，后代计数的边缘方差为 $(m+1) w_j (1 - w_j)$，且 $op("Var")(hat(phi)_(m+1)) = frac(1, m+1) op("Var")_w(phi)$；因此均方误差不超过 $op("osc")(phi)^2 / (4(m+1))$，也不超过 $norm(phi)_infinity^2 / (m+1)$，特别地多项式重采样以常数 $1$ 为 $L^2$ 相合的。对分层重采样，各边缘律的平均恰为权重 $w$ 所给的分布，且对一切 $w$ 与 $phi$ 都有 $op("Var")_("strat")(hat(phi)_(m+1)) <= op("Var")_("mult")(hat(phi)_(m+1))$，故它同样以常数 $1$ 为 $L^2$ 相合的。]

#proof[多项式情形的方差公式由独立同分布变量的方差可加性直接得到。分层情形中，方差差可写成非负项之和：各层的位置已经固定，均匀变量只贡献层内涨落，故总方差不会超过独立抽取的情形。]

#theorem[系统重采样的性质与反例][系统重采样保持精确无偏，即 $bb(E)[hat(phi)_(m+1)] = mu_w(phi)$；几乎必然有 $abs(C_j(a) - (m+1) w_j) <= 1$；并且 $op("Var")_("syst")(C_j) <= op("Var")_("mult")(C_j) = (m+1) w_j (1 - w_j)$。但未经打乱的系统重采样不存在对一切 $(n, m)$ 一致成立的 $L^2$ 相合常数：取均匀权重与交错函数 $phi(j) = (-1)^j$，均方误差不随粒子数增大而衰减；在权重 $(1/8, 3/8, 1/8, 3/8)$ 与同一交错函数下，其方差甚至超过多项式重采样的方差。]

#proof[无偏性来自单个均匀变量在等距格点上的平均。计数偏差的界是确定性的：每个格点至多跨越两个权重区间。反例由直接计算给出。]

现转向粒子滤波。给定可测空间 $X$ 上的势函数 $G$ 与粒子组 $x = (x_0, dots, x_n)$，若 $G(x_i) >= 0$ 且 $sum_i G(x_i) > 0$，则自归一化权重为 $w_i^N(x) = G(x_i) / (sum_j G(x_j))$，否则退化为均匀权重；映射 $x mapsto w^N(x)$ 在 $G$ 可测时可测。预测经验测度为 $eta^N(x) = frac(1, n+1) sum_i delta_(x_i)$，它对可测函数的取值就是经验均值。更新经验测度在 $eta^N(x)(G) > 0$ 时取 Boltzmann–Gibbs 变换 $Psi_G(eta^N(x))$，否则取 $eta^N(x)$；在前一种情形下，它对 $phi$ 的取值等于 $mu_(w^N(x))(phi)$。

#definition[一步 SMC 转移核][设 $M$ 是 $X$ 到 $Y$ 的马尔可夫核，$G : X -> bb(R)$ 可测，$R$ 是重采样核。粒子云上的一步转移核由 $K^("SMC")(x) = integral (product.co_(k=0)^m M(x_(a_k))) R(w^N(x), dif a)$ 给出：先按自归一化权重重采样出祖先向量 $a$，再从 $M(x_(a_k))$ 独立抽取 $m+1$ 个新粒子。]

设 $((E_t, cal(E)_t))_(t in bb(N))$ 为可测空间序列，$M_t$ 是 $E_t$ 到 $E_(t+1)$ 的马尔可夫核，$G_t$ 为势函数，$N_t$ 为粒子数安排。粒子系统在时刻 $t$ 的边缘律 $bb(P)_t^N$ 以 $eta_0$ 的独立同分布粒子为初值，即 $bb(P)_0^N = eta_0^(times.o (N_0 + 1))$，其后每一步由相应的一步转移核推进。

#theorem[非渐近 $L^2$ 误差界][记 $eta_t$ 为极限 Feynman–Kac 流，$eta_t^N$ 为预测经验流，$hat(eta)_t^N$ 为更新经验流。存在由 $kappa_0 = (N_0 + 1)^(-1/2)$ 出发、按形如 $kappa_(t+1) = (1 + sqrt(C_t)) / sqrt(N_(t+1) + 1)$ 的一步递推定义的序列 $(kappa_t)$，使 $lr(( bb(E)_(bb(P)_t^N)[(eta_t^N(phi) - eta_t(phi))^2] ))^(1/2) <= kappa_t norm(phi)_infinity$；更新经验流满足相应的界。若粒子数安排满足 $min_(s <= t) N_s^((k)) -> infinity$ 且 $0 <= C_s^((k)) <= overline(C)_s$，则 $kappa_t^((k)) -> 0$。]

#proof[Boltzmann–Gibbs 变换对势函数的扰动比有确定性界，将它与重采样核的 $L^2$ 相合常数 $C_t$ 复合即得上述递推。]

于是沿粒子数发散的安排，预测经验流在 $L^2$ 中收敛并依概率收敛，更新经验流的期望收敛到 $Psi_(G_t)(eta_t)(phi)$。

#example[正则性假设不可省][在 $bb(R)$ 上取 $eta_0$ 为标准高斯分布，$G_1(x) = exp(x^2)$，则尽管 $G_t > 0$，Feynman–Kac 正则性与势函数的可积性仍然失效。]

== 置换子的结构、采样与自相似性

记 $lambda$ 为 $[0, 1]$ 上的均匀概率测度。平面上的 Borel 概率测度 $mu$ 称为一个置换子，若它的两个坐标边缘测度都等于 $lambda$。此时 $mu$ 支集在单位正方形内，并可由条带质量刻画：对任意 $0 <= a <= b <= 1$，竖直条带 $[a, b] times [0, 1]$ 与水平条带 $[0, 1] times [a, b]$ 的质量都等于 $b - a$；反之亦然。置换子与二元 copula 典范一一对应。

#definition[典型置换子][对角置换子集中在 $lr(\{ (u, u) | u in [0, 1] \})$ 上，反角置换子集中在 $lr(\{ (u, 1 - u) | u in [0, 1] \})$ 上，独立置换子即 $lambda times lambda$。置换子对坐标转置、反射与凸组合封闭。]

#theorem[弱紧性与 Wasserstein 几何][赋予置换子由概率测度的弱拓扑诱导的拓扑，则置换子空间是紧的。每个置换子都有任意有限阶矩，因而可定义由上确界度量诱导的 $1$-Wasserstein 距离；其拓扑与弱拓扑一致，并使置换子空间成为紧的 Polish 空间。]

#proof[紧性来自单位正方形上概率测度的弱紧性；两个拓扑的一致性由 Lipschitz 测试函数得到。]

设 $sigma$ 为 $n$ 元置换。其经验置换子是在每个网格方块 $[i / n, (i + 1) / n] times [sigma(i) / n, (sigma(i) + 1) / n]$ 上放置密度为 $n$ 的 Lebesgue 测度所得的置换子；它正是置换棋盘 copula 的诱导测度，并由 $sigma$ 唯一确定。转置对应 $sigma$ 的逆，水平反射对应其反转。

#definition[采样模式与模式密度][从置换子 $mu$ 独立抽取 $k$ 个点，几乎必然地它们的横坐标两两不同、纵坐标也两两不同；按横坐标排序后由纵坐标的相对次序得到一个 $k$ 元置换，称为采样模式；$mu$ 的模式密度即采样模式等于给定 $tau$ 的概率。有限置换 $sigma$ 的归一化模式密度为 $tau$ 在 $sigma$ 中的嵌入个数除以 $binom(n, k)$；当 $k <= n$ 时，所有 $k$ 元模式的归一化模式密度之和为 $1$。]

模式密度是置换子的弱连续函数，因为 $k$ 重乘积测度弱连续。对 $k <= n$，从经验置换子采样得到 $tau$ 的概率与归一化模式密度只相差 $k^2 / n$ 量级的误差；因此随机经验置换子依概率收敛于 $mu_0$ 时，各模式的归一化模式密度依概率收敛于 $mu_0$ 的模式密度。相容置换族中均匀删去一个位置给出模式密度的双计数恒等式。

#theorem[模式决定性][若两个置换子的 $k$ 点采样模式律对所有 $k >= 1$ 都相同，则这两个置换子相等。]

#proof[由各阶采样律恢复各阶矩，再用单位正方形上概率测度的矩决定性。]

对可测函数 $phi : bb(R) -> bb(R)$，$x arrow.r (x, phi(x))$ 的推前测度是置换子，当且仅当 $phi$ 保持 $lambda$。若 $R$ 是几乎处处意义下的连续统全序，则其序水平函数 $t arrow.r lambda(lr(\{ x | R(x, t) \}))$ 保持 $lambda$，从而给出一个置换子；此时 $R(x, y)$ 几乎处处等价于序水平函数在 $x$ 处的值小于在 $y$ 处的值，且这种保测实现几乎处处唯一。对几乎处处取值于 $[0, 1]$ 的可测函数，$L^p(lambda)$ 收敛（$1 <= p < infinity$）等价于其图测度的弱收敛。

随机置换子的依概率收敛可由积分泛函刻画：对每个有界连续函数 $f$，$integral f dif mu_n$ 依概率收敛于 $integral f dif mu_0$。对经验置换子，这可由格点平均的一阶与二阶矩判据或两点均匀样本的联合分布收敛来判定；恒等置换的经验置换子弱收敛于对角置换子。

#theorem[块粘合的压缩性][固定分裂参数 $u$ 与方向 $s$，把两个置换子分别仿射地压入单位正方形的两块，所得的块粘合满足
$ W_1(mu_0 ast_(u, s) nu_0, mu_1 ast_(u, s) nu_1) <= u^2 W_1(mu_0, mu_1) + (1 - u)^2 W_1(nu_0, nu_1) $
且关于分裂参数是 $2$-Lipschitz 的。相应的分布算子在置换子律的 $1$-Wasserstein 空间上是 $2 / 3$-压缩，因而有唯一不动点。]

#proof[把耦合限制在两个块内并比较上确界距离即得定量界；压缩性来自 $u^2 + (1 - u)^2 <= 2 / 3$。]

偏置布朗可分置换子由参数 $p in [0, 1]$ 标定：在标准布朗游程与独立的参数为 $p$ 的 Bernoulli 符号序列的乘积空间上，由带符号的游程极小点关系构造连续统全序，再取其序水平函数给出的置换子；$p = 0$ 时退化为对角置换子上的点质量，竖直反射给出对称性。同一关系还给出相应的余图极限对象，其有限样本在淬火与退火意义下可分。

#theorem[Maazoun 的自相似性][对每个 $p$，偏置布朗可分置换子律是三块重标度算子的精确不动点：取 Dirichlet $(1/2, 1/2, 1/2)$ 的分裂向量、一个来自该律的置换子、其上采样的一点、两个独立同分布的置换子及一个参数为 $p$ 的 Bernoulli 符号，把单位正方形分成一个外块与两个内部子方块并分别作仿射重标度，所得置换子的律仍等于原律。几乎必然地，所得置换子由某个几乎处处保测双射的图测度给出。]

#proof[依赖游程分解、内部子方块质量的精确计算，以及重标度后各块边缘仍为均匀分布。]

这是锐利的：对任意 $p$，独立置换子上的点质量都不是三块重标度算子的不动点。

== 随机逼近的方差缩减与双时间尺度迭代

本节在实内积空间中讨论随机逼近的三类方差缩减机制：有限总体上的无放回小批量抽样、周期重置的 SPIDER 递推以及带动量的 STORM 递推，最后把它们与双时间尺度迭代的跟踪分析结合起来。

#definition[小批量平均与无放回方差][设 $E$ 为实内积空间，$S$ 为有限总体，$v : S -> E$。对 $B subset.eq S$，令
$ bar(v)_B = frac(1, abs(B)) sum_(r in B) v_r $。
当 $1 <= b <= abs(S)$ 时，定义无放回均匀小批量方差为
$ V_b (S, v) = frac(1, binom(abs(S), b)) sum_(abs(B) = b) norm(bar(v)_B - bar(v)_S)^2 $。
]

#theorem[有限总体上的方差恒等式与上界][设 $abs(S) >= 2$，$1 <= b <= abs(S)$。则 $V_b (S, v)$ 等于总体离差平方和
$ sum_(r in S) norm(v_r - bar(v)_S)^2 = sum_(r in S) norm(v_r)^2 - abs(S) norm(bar(v)_S)^2 $
乘以一个只依赖于 $b$ 与 $abs(S)$ 的显式因子。特别地，若对所有 $r in S$ 有 $norm(v_r) <= M$，则
$ V_b (S, v) <= frac(M^2, b) $。
]

#proof[对每个 $B$ 展开平方并交换求和次序，利用等势子集之间元素两两对称的计数恒等式即可得到精确公式；范数有界时把离差平方和控制在 $M^2$ 的倍数以内，除以 $b$ 后即得所述上界。]

同样的结论适用于逐分量 Lipschitz 的算子族：若对每个 $r in S$ 有 $norm(g_r (x) - g_r (y)) <= L norm(x - y)$，则相应的小批量方差由 $L^2$ 与输入差的均方控制。空集、单点与常值向量族的情形，以及平均对向量族的加性与实数齐次性，均由定义直接得到。

设 $q >= 1$ 为刷新周期，记刷新指标 $s_q (k) = k - k mod q$，它是不超过 $k$ 的最后一个刷新时刻。

#lemma[周期重置的窗口表示][若序列 $e_k, xi_k$ 满足 $e_k = 0$（当 $k mod q = 0$）以及 $e_(k+1) = e_k + xi_(k+1)$（当 $(k+1) mod q != 0$），则
$ e_k = sum_(s_q (k) < j <= k) xi_j $。
又若 $a_j >= 0$ 且 $sum_j a_j < infinity$，则
$ sum_k sum_(s_q (k) < j <= k) a_j <= q sum_j a_j $。
]

#proof[第一式对窗口长度归纳；第二式只需注意每个指标至多落入 $q$ 个相邻的刷新窗口。]

#theorem[SPIDER 误差的平方可和与几乎必然收敛][设在概率空间上，$e_k$ 在刷新步取零，非刷新步上的增量 $xi_(k+1)$ 构成关于滤子的平方可积鞅差，且 $sum_j bb(E) norm(xi_j)^2 < infinity$。则
$ bb(E) norm(e_k)^2 = sum_(s_q (k) < j <= k) bb(E) norm(xi_j)^2 $，
从而 $sum_k norm(e_k)^2 < infinity$ 几乎必然成立，因而 $e_k -> 0$ 几乎必然。
]

#proof[鞅差的正交性使窗口内增量的平方范数积分相加，得到二阶矩恒等式；再由窗口的双计数界知 $sum_k bb(E) norm(e_k)^2$ 有限，应用单调收敛即得几乎必然平方可和，而窗口表示又给出 $e_k$ 为可和级数的尾和。]

若非刷新步上有 $bb(E) norm(xi_j)^2 <= L^2 bb(E) norm(Delta_j)^2$ 且右端可和，则同样的平方可和与几乎必然收敛成立。

STORM 的分析以独立新息为出发点：若 $X$ 关于 $m$ 可测而新息 $Z$ 与 $m$ 独立，则 $phi (X, Z)$ 的条件二阶矩被可积函数 $M(X)$ 控制；把条件期望从估计量中减去只会减小条件方差。

#theorem[STORM 的一步收缩与有限时域误差界][设 $0 <= beta <= 1$，$e_t$ 关于 $m$ 强可测且平方可积，$delta_1, delta_2$ 的条件期望都为零，且 $e_(t+1)$ 是 $e_t$、$delta_1$、$delta_2$ 的线性组合，其系数由 $beta$ 给出。则 $bb(E)[norm(e_(t+1))^2 | m]$ 不超过当前误差的二阶矩按 $beta$ 的平方系数收缩后的量，加上两个增量条件二阶矩的加权和。若逐步期望收缩成立且权 $eta_t$ 逐样本非增，则加权误差和由初始误差与累积噪声控制。
]

#proof[在条件期望下展开平方，交叉项由增量的中心性消失；再对逐步不等式按 $t$ 求和并利用权的单调性作望远镜相消。]

在独立均匀随机停止时刻 $tau$ 处，Cauchy–Schwarz 不等式给出 $bb(E) norm("grad" f (x_tau)) <= frac(1, sqrt(T)) bb(E) sqrt(sum_(t < T) norm("grad" f (x_t))^2)$，这是把有限时域界转成梯度范数界的标准手段。去掉 $delta_2$ 的中心化条件后，一步收缩不再成立；对 $0 < p <= 1$ 的凹幂 Jensen 不等式在 $p > 1$ 时也失效。

最后考虑两条时间尺度耦合的迭代。

#definition[耦合的双时间尺度迭代][设 $E$ 为实向量空间，$F : E times S times bb(R) -> E$，$M_n : E -> E$，$f : E -> bb(R)$，$Gamma : bb(R) -> bb(R)$，步长序列为 $a_n$ 与 $a'_n$。给定初值 $(x_0, lambda_0)$，令
$ x_(n+1) = x_n + a_n (F(x_n, Y_n, lambda_n) - x_n + M_(n+1) (x_n)) $，
而慢变量 $lambda_(n+1)$ 以步长 $a'_n$ 更新，其漂移由 $f(x_n)$ 与 $Gamma(lambda_n)$ 给出。
]

#theorem[快时间尺度迭代的有界性与跟踪误差][若 $0 <= a_k <= 1$，$0 <= alpha < 1$，且 $norm(F(x_k, Y_k, lambda_k) + M_(k+1) (x_k)) <= K + alpha norm(x_k)$，则
$ norm(x_n) <= product_(k = N)^(n-1) (1 - (1 - alpha) a_k) norm(x_N) + frac(K, 1 - alpha) $。
设 $x^* (lambda)$ 为平均算子 $x mapsto sum_i pi (w, i) F(x, i, lambda)$ 的公共不动点，$z_n$ 为从 $x_(n_0)$ 出发的确定性比较轨道，则 $norm(z_n - x^* (lambda_n))$ 以 $exp(-(1 - alpha) (C_n - C_(n_0)))$ 的速率衰减，其中 $C_n = sum_(k < n) a_k$，余项正比于 $lambda$ 的漂移量。若 $Gamma$ 为 $1$-Lipschitz 且有不动点 $beta$，$f(x^* (beta)) = 0$，且 $f(x^* (lambda))$ 在 $beta$ 两侧具有线性斜率界，则慢变量的误差同样由该漂移量线性控制。
]

#proof[第一步把递推代入范数并对线性增长条件作归纳，乘积因子由步长不超过 $1$ 保证非负。跟踪界则是对比较轨道与不动点之差应用同一收缩估计，再用 $x^*$ 关于 $lambda$ 的 Lipschitz 稳定性控制漂移带来的扰动；慢变量部分把该扰动代入斜率界即可。]

== 岭函数类与 Rademacher 复杂度演算

设 $cal(Z)$ 为样本空间，$z_1, dots, z_kappa$ 为固定样本，$epsilon_1, dots, epsilon_kappa$ 为独立的 Rademacher 随机变量，$cal(F) subset cal(Z) -> bb(R)$ 为实函数类。

#definition[经验 Rademacher 复杂度][ 函数类 $cal(F)$ 的单侧经验 Rademacher 复杂度为
$ hat(R)_kappa(cal(F)) = bb(E)_epsilon op("sup")_(f in cal(F)) sum_(i=1)^kappa epsilon_i f(z_i) $，
绝对值型经验 Rademacher 复杂度为
$ hat(R)_(kappa,"abs")(cal(F)) = bb(E)_epsilon op("sup")_(f in cal(F)) abs(sum_(i=1)^kappa epsilon_i f(z_i)) . $
]

Minkowski 和的恒等式、坐标收缩以及有界变换下的收缩，构成估计此类复杂度的主要工具。

#lemma[复杂度演算][ 设 $cal(F), cal(G)$ 为取值向量类。
(i) 单侧复杂度对 Minkowski 和满足恒等式
$ hat(R)_kappa(cal(F) + cal(G)) = hat(R)_kappa(cal(F)) + hat(R)_kappa(cal(G)) $；
(ii) 绝对值型复杂度对 Minkowski 和以及二元并均次可加；
(iii) 设每个 $phi_i$ 为满足 $phi_i(0) = 0$ 的 1-Lipschitz 函数，则逐坐标作用所得的类 $cal(F)_phi$ 满足
$ hat(R)_(kappa,"abs")(cal(F)_phi) <= hat(R)_(kappa,"abs")(cal(F)) $；
(iv) 若类中的函数一致有界，则与一致有界乘子相乘、取平方、以及取平移后的二次残差这三类变换，均给出由原类复杂度与相应有界常数控制的复杂度。
]

#proof[ 恒等式与次可加性由上确界和期望的线性性直接得到；逐坐标收缩是 Ledoux–Talagrand 论证在每个坐标上的应用，乘子与平方两种情形则把相应变换并入类中后重复同一论证。 ]

总体版本在独立同分布样本的乘积测度 $P^(times.o kappa)$ 下逐条成立，即把上述各式的经验复杂度换成对 $P^(times.o kappa)$ 取期望的相应复杂度。在高斯乘子等变体中，结论只需把 Lipschitz 常数作相应修改。

#definition[有界权重岭函数类][ 设 $phi, sigma : bb(R) -> bb(R)$，$B_w >= 0$，$d in bb(N)$。有界权重岭函数类为
$ cal(R)_(B_w)(phi) = lr(\{ z mapsto phi(lr(chevron.l w, z chevron.r) + b) mid norm(w) <= B_w, b in bb(R) \}) $。
对多重指标 $beta in bb(N)^d$，相应的导数字典由下列函数组成：先取 $sigma$ 的 $abs(beta)$ 阶导数在 $lr(chevron.l w, z chevron.r) + b$ 处的值，再乘以坐标幂 $product_(j=1)^d w_j^(beta_j)$，其中 $norm(w) <= B_w$，$b$ 任意。
]

这两类函数都可以用经验过程的常规工具处理。

#proposition[逐点可分性][ 若 $phi$ 连续，则 $cal(R)_(B_w)(phi)$ 逐点可分；若 $sigma$ 的各阶导数连续，则导数字典也逐点可分。 ]

#proof[ 把权重球与偏置直线离散化为有理点上的可数稠密子集，再用连续性逼近每个函数在有限个样本点上的取值。 ]

下面把这些工具用于岭函数类。设 $N_p$ 个输入样本的范数均不超过 $R_Omega$，激活函数 $phi$ 为 $L$-Lipschitz。

#theorem[岭函数类的 Rademacher 界][ 若偏置一致有界，则存在只依赖 $L, B_w, R_Omega$ 与偏置界的显式常数 $C$，使得
$ hat(R)_(N_p)(cal(R)_(B_w)(phi)) <= C / sqrt(N_p) . $
若偏置无界而激活函数具有指数衰减的尾部，则仍有同阶的界，其常数可显式给出。
]

#proof[ 把岭函数写成线性函数与 Lipschitz 激活的复合，用逐坐标收缩把复杂度化归为线性函数类；对内积项应用 Cauchy–Schwarz 不等式并代入权重界与输入范数界，再对偏置项分类估计：一致有界时直接计入常数，指数尾时用尾部积分控制超出部分。 ]

#corollary[指数尾激活函数的显式常数][ 设激活函数在原点附近由 $c_0$ 控制，在正负两侧分别由 $c_"pos"$ 与 $c_"neg"$ 控制，且尾部以 $e^(-alpha t)$ 衰减，其中 $alpha > 0$。则上一定理中的常数可取为
$ c_0 + 2 L sqrt(B_w^2 + (B_w R_Omega + 1)^2) sqrt(R_Omega^2 + 1) + c_"neg" + c_"pos" + frac(2 (C_0 + 2 C_1 sqrt(B_w^2 + 1) sqrt(R_Omega^2 + 1)), e^alpha - 1) . $
]

当权重界随函数而变时，可把类放入由权重界参数化的凸包，并利用凸包不改变 Rademacher 复杂度这一事实，得到依赖权重的缩放界；这类界同样适用于导数字典。

== 广义回火稳定过程与各向同性稳定过程

回火稳定律在稳定律的 Lévy 密度上乘以指数衰减因子，使过程既保留无限活动性，又具有指数矩。设参数七元组 $(mu, beta_+, beta_-, alpha_+, alpha_-, lambda_+, lambda_-)$ 满足 $0 <= beta_+, beta_- <= 1$ 且 $alpha_+, alpha_-, lambda_+, lambda_- >= 0$，并记非对称回火函数为
$ q(x) = cases(e^(-lambda_+ x) & "若" x > 0, e^(-lambda_- abs(x)) & "若" x < 0, 0 & "若" x = 0) $.

#definition[广义回火稳定 Lévy 测度][
  设
  $ g(x) = cases(alpha_+ e^(-lambda_+ x) / x^(1 + beta_+) & "若" x > 0, alpha_- e^(-lambda_- abs(x)) / abs(x)^(1 + beta_-) & "若" x < 0) $.
  以 $g(x) dif x$ 为密度的测度 $nu$ 称为该参数的广义回火稳定 Lévy 测度。它等于未回火稳定密度与 $q$ 的乘积所给出的测度，并可分解为正跳从属子的 Lévy 测度与负跳从属子的 Lévy 测度（经反射）之和。
]

在参数七元组上取负把 $mu$ 换成 $-mu$，同时交换正负两侧的 $(alpha, beta, lambda)$；这一变换保持严格内部的参数范围。

#theorem[活动性与有限变差][
  若 $alpha_+ + alpha_- > 0$，则 $nu$ 的总质量为无穷；若 $alpha_+ = alpha_- = 0$，则 $nu$ 恒为零。在小跳一阶矩有限的参数范围内，若正侧满足 $alpha_+ = 0 or lambda_+ > 0 or beta_+ > 0$、负侧满足 $alpha_- = 0 or lambda_- > 0 or beta_- > 0$，则 $nu$ 是有限变差 Lévy 测度；反之，若 $beta_+ >= 1$、$alpha_+ > 0$ 且 $lambda_+ > 0$，则它不是有限变差的。
]

以 $nu$ 为 Lévy 测度、$mu$ 为漂移的过程可由两个独立的从属子实现。记
$ Psi(xi) = upright("i") mu xi + alpha_+ op("Gamma")(-beta_+) ((lambda_+ - upright("i") xi)^(beta_+) - lambda_+^(beta_+)) + alpha_- op("Gamma")(-beta_-) ((lambda_- + upright("i") xi)^(beta_-) - lambda_-^(beta_-)) $.

#theorem[特征函数与独立从属子分解][
  设 $0 < beta_+, beta_- < 1$，$alpha_+, alpha_- >= 0$ 且 $lambda_+, lambda_- > 0$。则存在独立的零漂移右连续从属子 $X^+$ 与 $X^-$，其 Lévy 测度分别为 $nu$ 的正跳部分与负跳部分，使 $Y_t = mu t + X_t^+ - X_t^-$ 构成广义回火稳定过程，并且 $Y_t$ 的特征函数等于 $e^(t Psi(xi))$。
]

这一族包含若干常见分布：取两侧指标相等即得 KoBoL 族；取 $mu = 0$、$alpha_+ = alpha_- = C$、$beta_+ = beta_- = Y$、$lambda_+ = M$、$lambda_- = G$ 时，$nu$ 与 $Psi$ 分别化为 CGMY 族的 Lévy 测度与特征指数；在 $beta_+ = beta_- = 0$ 的极限下，特征指数变为 $upright("i") mu xi - alpha_+ log(1 - upright("i") xi / lambda_+) - alpha_- log(1 + upright("i") xi / lambda_-)$，即双侧 Gamma 族。

#theorem[尾部估计与矩][
  设参数位于严格内部，即 $0 < beta_+, beta_- < 1$、$alpha_+ + alpha_- > 0$ 且 $lambda_+, lambda_- > 0$。则单位时刻的分布具有连续有界的概率密度，其分布函数 $F$ 连续且严格递增；其特征函数 $phi$ 满足 $norm(phi(xi)) <= e^(-c abs(xi)^beta)$（$abs(xi) >= R$）。对任意 $0 < theta < lambda_+$ 有 $1 - F(x) <= C e^(-theta x)$，而存在 $c > 0$ 与 $M$ 使 $c (x + 1)^(-(1 + beta_+)) e^(-lambda_+ x) <= 1 - F(x)$（$x >= M$）。若 $-lambda_- < theta < lambda_+$，则 $e^(theta y)$ 关于该分布可积，特别地一阶矩有限。
]

对参数取负时，单位时刻的分布变为交换正负参数并把漂移取负所得参数的分布；特别地，当两侧参数相同且漂移为零时，分布关于原点对称。参数取 $(0, 1/2, 1/2, 1, 1, 1, 1)$ 时位于严格内部；取 $(0, 1, 1/2, 1, 1, 1, 1)$ 时因 $beta_+ = 1$ 而不具有有限变差；取 $(0, 1/2, 1/2, 0, 0, 1, 1)$ 时 Lévy 测度为零。小跳一阶矩的有限性是上述有限变差判别的基础，它保证 $abs(x)$ 在原点邻域内关于 $nu$ 可积。

各向同性稳定过程是稳定过程的多维对应。设 $X$ 是 $bb(R)^d$ 上的右连续 Lévy 过程，若存在 $alpha in (0, 2]$ 与 $C > 0$ 使
$ bb(E) e^(upright("i") chevron.l xi, X_t chevron.r) = e^(-t C norm(xi)^alpha) $
对一切 $t >= 0$ 与 $xi in bb(R)^d$ 成立，则称 $X$ 为指标 $alpha$、尺度 $C$ 的各向同性稳定 Lévy 过程；$alpha$ 与 $C$ 由过程唯一确定。

#theorem[自相似性、对称性与典型实现][
  对任意 $c, t >= 0$，$X_(c t)$ 与 $c^(1 / alpha) X_t$ 同分布，且 $-X_t$ 与 $X_t$ 同分布。对 $t > 0$，$X_t$ 具有关于 Lebesgue 测度的转移密度。$alpha = 2$ 时该过程由 $d$ 个独立的标准 Brown 运动给出，尺度为 $C = 1 / 2$；一般情形可由 Brown 运动的从属化得到。
]

把映射 $(t, omega) |-> X_(max(t, 0))(omega)$ 视为乘积空间上的函数时，它关于乘积可测域可测，且对每个固定的 $omega$，轨道作为时间函数是 Borel 可测的。典型实现的构造给出真正的非 Brown 情形：当 $0 < alpha < 2$ 时，由从属化得到的过程对每个 $d >= 1$ 都非退化，而恒为零的过程从不满足上述定义。

#theorem[尾部衰减与立方体覆盖][
  单位时刻密度 $p_1$ 径向单峰，且存在 $K > 0$ 使 $p_1(x) <= K norm(x)^(-d - alpha)$（$x != 0$）；对 $0 <= beta < d$ 有 $integral_(bb(R)^d) p_1(x) norm(x)^(-beta) dif x < infinity$。此外存在只依赖于 $d$、$alpha$、$C$ 的常数，使对任意 $s_0 >= 0$ 与 $c > 0$，用边长 $c^(1 / alpha)$ 的二进网格立方体覆盖路径在 $[s_0, s_0 + c]$ 上的像所需立方体个数的期望一致有界。
]

== 双侧维纳空间上的平稳 Ornstein–Uhlenbeck 过程与遍历性

设 $Omega$ 为在 $0$ 处取零的连续函数 $omega : bb(R) -> bb(R)$ 所成的空间，赋予由连续函数空间 $C(bb(R), bb(R))$ 的紧开拓扑诱导的拓扑。这一空间是后者的闭子空间，坐标求值 $(omega, t) mapsto omega(t)$ 联合连续；映射进入该空间可测当且仅当其与所有坐标求值复合后可测。

#definition[保增量的平移与双侧维纳测度][对 $t in bb(R)$，定义平移 $theta_t omega (s) = omega(s+t) - omega(t)$。由两条独立的标准布朗运动在原点拼接，得到 $Omega$ 上的概率测度 $bb(P)$，使其坐标过程 $t mapsto omega(t)$ 为高斯过程，协方差为 $frac(abs(s) + abs(t) - abs(s-t), 2)$，且增量 $omega(t) - omega(s)$ 服从方差为 $abs(t-s)$ 的中心高斯分布。]

平移给出 $bb(R)$ 在 $Omega$ 上的流：$theta_0$ 为恒等，$theta_(s+t) = theta_t compose theta_s$，且 $(t, omega) mapsto theta_t omega$ 联合连续并联合 Borel 可测。

#theorem[平移不变性与强混合][对每个 $t in bb(R)$，$theta_t$ 保持 $bb(P)$；当 $t != 0$ 时，$theta_t$ 关于 $bb(P)$ 强混合，从而遍历。]

#proof[测度不变性来自拼接测度的构造与增量的平稳性。强混合则由不相交时间区间上增量相互独立得到：把两个事件各自逼近由有限多个坐标增量生成的柱集，当平移量足够大时，两组增量落在不相交区间上，故乘积测度分解。由此立得非平凡平移的遍历性。]

考虑亚线性增长的路径所成的集合
$ W = lr(\{ omega in Omega | lim_(t -> plus.minus infinity) omega(t)/t = 0 \}) $
它是 Borel 集，对每个平移不变，并在 $bb(P)$ 下测度为 $1$。零路径属于 $W$，而线性路径 $t mapsto t$ 不属于 $W$，说明这一条件并非平凡。以 $W$ 取代 $Omega$，并把 $bb(P)$ 与 $theta_t$ 限制到 $W$ 上，所得概率空间与流分别记作 $bb(P)_W$ 与 $theta_t$；限制后的流仍保持测度，且关于 $bb(P)_W$ 强混合。

对 $omega in W$，亚线性增长蕴含全局线性界 $abs(omega(t)) <= C(1 + abs(t))$，因而对任意 $T$ 与任意 $r$，指数加权函数 $s mapsto e^r omega(r)$ 在半直线 $lr((-infinity, T])$ 上 Lebesgue 可积。

#definition[平稳 Ornstein–Uhlenbeck 变量][对 $omega in W$，定义
$ X(omega) = - integral_(-infinity)^0 e^r omega(r) dif r $
并令 $X_t(omega) = X(theta_t omega)$。]

映射 $X$ 是 Borel 可测的，在零路径上取零。

#theorem[路径积分的 Langevin 方程][对每个 $omega in W$ 与 $t in bb(R)$，
$ X_t(omega) - X(omega) + integral_0^t X_s(omega) dif s = omega(t) $
且 $t mapsto X_t(omega)$ 在 $bb(R)$ 上连续。]

#proof[将 $X(theta_t omega)$ 写成半直线表示
$ X(theta_t omega) = omega(t) - e^(-t) integral_(-infinity)^t e^u omega(u) dif u $
并与 $t=0$ 时的表达式相减，即得所求等式。连续性由被积函数在有限区间上的连续性与积分对端点的连续依赖给出。]

沿轨道还有若干增长性质：$X_t(omega)/t -> 0$ 当 $t -> +infinity$；对任意 $gamma > 0$ 有 $e^(-gamma t) abs(X_t(omega)) -> 0$；Cesaro 平均 $t^(-1) integral_0^t X_s(omega) dif s -> 0$。带阻尼的指数尾积分
$ s mapsto exp(c s + a X_s(omega) + b integral_s^0 X_r(omega) dif r) $
在每条半直线 $lr((-infinity, T])$ 上可积，并在平移下以多项式速率衰减，这些性质随后用于交换积分与极限。

#theorem[平稳高斯律与绝对矩][在 $bb(P)_W$ 下，$X$ 服从方差为 $1/2$ 的中心高斯分布；特别地 $X$ 可积，且 $bb(E)[abs(X)] = 1/sqrt(pi)$。]

#proof[$X$ 是布朗运动的线性泛函，故为高斯变量。由平移不变性，其分布不随时间改变；由 Langevin 方程取方差可得 $op("Var")(X) = 1/2$。绝对矩则由高斯密度直接积分得到。]

最后取出使双向 Cesaro 平均
$ t^(-1) integral_0^t abs(X_s(omega)) dif s -> 1/sqrt(pi) $
当 $t -> plus.minus infinity$ 同时成立的路径所成的集合 $E subset W$。它是 Borel 集，对每个平移严格不变，在 $bb(P)_W$ 下测度为 $1$；零路径不属于 $E$，说明这一要求确实排除了退化轨道。

#corollary[遍历的缓增路径空间][把测度与平移流限制到 $E$ 上，仍得到保持测度的连续流；该流及其时间反向流均遍历。对 $E$ 中的每个路径，$X_t(omega)$ 连续且满足 Langevin 方程，$abs(X_t)$ 的正向 Cesaro 平均收敛于 $1/sqrt(pi)$，而 $X_t$ 本身正向 Cesaro 平均收敛于 $0$。]

#proof[对几乎处处的路径应用平稳过程的双向 Birkhoff 遍历定理，$abs(X)$ 的时间平均收敛于其期望 $1/sqrt(pi)$；平移不变性保证 $E$ 的满测度性与严格不变性，限制到 $E$ 后遍历性由原流的强混合直接继承。]

== 辅助尾函数、von Mises 判别法与高斯极值

设 $mu$ 是实直线上的 Borel 概率测度，$F$ 为其分布函数，$S = 1 - F$ 为生存函数，并记 $x^*$ 为 $F$ 的右端点。Gumbel 分布是极值理论中三类极限分布之一；若 $mu$ 的独立样本最大值经适当的仿射规范化后依分布收敛于 Gumbel 分布，则称 $mu$ 属于 Gumbel 最大吸引域。刻画这一吸引域的核心工具是 de Haan 引入的辅助尾函数，它给出了尾部的自相似尺度。

#definition[de Haan 辅助尾条件][设 $h : bb(R) -> bb(R)$。称 $h$ 是 $mu$ 的辅助尾函数，若当 $t -> x^*$ 时最终有 $h(t) > 0$，并且对每个 $y in bb(R)$ 都有
$ frac(S(t + y h(t)), S(t)) -> exp(-y) quad (t -> x^*). $]

记标准 Gumbel 分布的分布函数为 $Lambda(x) = exp(-exp(-x))$。Gumbel 吸引域恰好由具有辅助尾函数的测度组成，因此该条件既必要又充分。除比值形式外，同一条件还可以用分位数函数表述：令 $U$ 为 $mu$ 的尾部分位数函数，则辅助函数相当于要求 $(U(t+x)-U(t))/h(U(t))$ 趋于某个只依赖 $x$ 的线性函数。两种表述互相等价，实际应用中可按方便任选其一。

#lemma[位置与尺度的不变性][设 $m in bb(R)$，$s > 0$。$mu$ 属于位置为 $m$、尺度为 $s$ 的 Gumbel 分布的最大吸引域，当且仅当它属于标准 Gumbel 分布的最大吸引域。]

#proof[位置与尺度参数只改变规范化常数：对样本作仿射变换即可把两个极限问题互相化归，故吸引域的归属与参数无关。]

#theorem[Gnedenko–de Haan 定理][对任意 Borel 概率测度 $mu$，以下条件等价：
（1）$mu$ 属于标准 Gumbel 分布的最大吸引域；
（2）存在 $mu$ 的辅助尾函数；
（3）以分位数函数表述的规范归一化公式对 $mu$ 的所有辅助尾函数成立。]

#proof[由（1）到（2），取分位数函数并在其上构造 $h(t)$ 为尾部在尺度 $t$ 处的增量长度，再利用规范化序列的极限行为验证比值条件。反过来，由（2）到（1），把 $h$ 取作规范化尺度，则 $n S(b_n + a_n x)$ 的极限由比值条件与 $S(b_n) tilde.eq 1/n$ 给出，从而得到 Gumbel 极限。（3）与（2）的等价性来自分位数函数与生存函数之间的单调对应。]

在实际应用中，更方便的是只涉及导数的判别法。若分布函数在尾部足够光滑，则辅助函数可取为倒数危险率，此时 de Haan 条件化为一个关于 $S/f$ 的微分条件。

#remark[规范化常数的取法][在条件（2）成立时，可取 $b_n$ 使 $n S(b_n) -> 1$，再取 $a_n = h(b_n)$，于是 $(M_n - b_n)/a_n$ 依分布收敛于标准 Gumbel 分布。这一取法说明辅助尾函数正是规范化尺度的渐近形式。]

#theorem[von Mises 判别法][设存在 $x_0 < x^*$，使得 $F$ 在开区间 $(x_0, x^*)$ 上具有正密度 $f$，并且倒数危险率 $S/f$ 在该区间上可微。若
$ frac(dif, dif t) frac(S(t), f(t)) -> 0 quad (t -> x^*), $
则 $h(t) = S(t)/f(t)$ 是 $mu$ 的辅助尾函数，因而 $mu$ 属于标准 Gumbel 分布的最大吸引域。]

#proof[将比值 $S(t + y h(t))/S(t)$ 写成倒数危险率在区间 $[t, t + y h(t)]$ 上的变化量之比。由导数趋于零与 $h(t) > 0$，该比值趋于 $exp(-y)$。]

作为判别法的典型应用，正态分布的尾部由 Mills 比控制。

#proposition[高斯 Mills 比的双边估计][设 $phi$ 与 $Phi$ 分别为标准正态分布的密度与分布函数。则对每个 $t > 0$，
$ (frac(1, t) - frac(1, t^3)) phi(t) <= 1 - Phi(t) <= frac(1, t) phi(t), $
并且 $ t (1 - Phi(t)) / phi(t) -> 1$ 当 $t -> infinity$。]

#proof[上界由 $1 - Phi(t) = integral_t^infinity phi(x) dif x$ 与 $x phi(x) >= t phi(t)$ 得到；下界由分部积分得到；两条估计合起来给出渐近式。]

对一般位置与尺度的高斯分布，相应的估计由线性换元得到，其常数只依赖方差。Mills 比说明高斯尾部衰减得比任何指数函数都快，但比辅助尾条件所要求的“局部指数型”仍属同一类型，这正是高斯分布落入 Gumbel 吸引域而非 Fréchet 吸引域的原因。

#example[Gumbel 吸引域中的常见分布][每个非退化的高斯分布、每个正参数的指数分布，以及每个形状参数与尺度参数均为正的 Weibull 分布，都属于标准 Gumbel 分布的最大吸引域。]

#proof[对高斯分布，Mills 比的渐近式表明倒数危险率 $S/f$ 的导数趋于零；对指数分布，危险率为常数；对 Weibull 分布，倒数危险率是线性函数。三者均可由 von Mises 判别法直接得出。]

== 一般 $beta$ 随机 Airy 算子的谱与 Tracy–Widom $beta$ 分布的尾部

设 $u$ 是 $[0, infinity)$ 上的绝对连续函数，并且 $u$、$u'$ 都平方可积、$integral_0^infinity x u(x)^2 dif x < infinity$。这样的函数构成 Airy 型形式空间 $L^*$，其范数由
$ norm(u)^2 = norm(u')^2 + norm(u)^2 + integral_0^infinity x u(x)^2 dif x $
给出。若存在 $L >= 0$ 使 $u$ 在 $[L, infinity)$ 上恒为零，则称 $u$ 是紧支撑的；紧支撑元构成子空间 $L_c^*$，它在 $L^*$ 中稠密，而且对任意有限个 $L^2$ 函数 $h_1, dots, h_r$，$L_c^*$ 中与它们都正交的元素在 $L^*$ 的相应正交子空间中仍然稠密。这一稠密性使得所有变分问题都可以先在紧支撑元上求解再取极限。记 $J u$ 为 $u$ 作为 $L^2$ 函数的代表。

称噪声 $B$ 是可容许的，若它的移动平均分解给出的两部分满足通常的局部平方可积与振荡控制；记其振荡常数为 $C$。可容许性在乘以常数时振荡常数按绝对值缩放，在加上常数时保持不变，并且只依赖于 $B$ 在 $[0, infinity)$ 上的取值。

#definition[一般 $beta$ 的随机 Airy 型][设 $beta > 0$，$B$ 为可容许噪声。在 $L^*$ 上定义对称双线性型 $H_beta(B)$，它形式上对应于算子
$ -frac(dif^2, dif x^2) + x + 2 beta^(-1/2) B'(x). $
它连续，且满足 $ abs(H_beta(B)(u, v)) <= (1 + 6 C beta^(-1/2)) norm(u) norm(v) $。]

#theorem[Gårding 不等式][设 $beta > 0$，$B$ 为振荡常数为 $C$ 的可容许噪声。则对一切 $u in L^*$，
$ frac(1, 2) norm(u)^2 <= H_beta(B)(u, u) + lr((1 + frac(4 C^2, beta) + frac(64 C^4, beta^2))) norm(J u)^2. $]
#proof[将噪声型分解为局部平均部分与振荡部分，对紧支撑元作分部积分，再用 Cauchy–Schwarz 不等式控制振荡项；稠密性给出一般情形。]

更精细地，把 $H_beta(B)(u,u)$ 分解为带权 $delta$ 的 Airy 能量积分与 $(1-delta) integral_0^infinity x u(x)^2 dif x$ 两部分，则前者有只依赖 $beta$、$C$、$delta$ 的下界。这一分解是后面尾部估计的主要工具。

形式空间上的另一个基本工具是一维 Sz.-Nagy 插值不等式。它先在紧区间上对端点处为零的绝对连续函数成立：若 $v(b)=0$，则
$ lr((integral_a^b v(x)^4 dif x))^2 <= frac(1, 3) lr((integral_a^b v(x)^2 dif x))^3 integral_a^b v'(x)^2 dif x, $
并且逐点地有 $v(x)^2 <= norm(v)_2 norm(v')_2$。利用 $L_c^*$ 的稠密性，这两条不等式提升到整个 $L^*$。

#theorem[整体插值与 Keller 势界][对一切 $u in L^*$，
$ integral_0^infinity u(x)^4 dif x <= 3^(-1/2) norm(J u)^3 norm(u'). $
此外，若势 $W$ 的负部平方可积，且存在非零的 $v in L^*$ 使 $W v^2$ 可积并满足相应的 Rayleigh 能量上界，则动能与势能之和有只依赖该上界的下界；这一条件并非空条件，例如支在 $[0,1]$ 上的分段线性帐篷函数与常负势阱即可满足。]
#proof[紧区间情形由基本微积分恒等式与 Hölder 不等式得到，逐点界给出四次的可积性与连续性；Keller 界由插值不等式与 $L^2$ 势能估计推出。]

#definition[变分谱][记 $Lambda_r^beta(B)$ 为 $H_beta(B)$ 的第 $r$ 个变分特征值（从 $0$ 起按非降次序排列），即
$ Lambda_r^beta(B) = inf_(V subset.eq L_c^*, dim V = r+1) sup_(u in V, u != 0) frac(H_beta(B)(u, u), norm(J u)^2). $
当 $B$ 可容许时，$Lambda_r^beta(B)$ 是有限实数，并随 $r$ 单调非降且趋于 $+infinity$；若两个型逐点可比，则相应的全部特征值逐点可比；把 $B$ 换成 $B + c_0$ 不改变任何特征值。]

#theorem[紧支撑的 Courant–Fischer 刻画][对每个 $r$，
$ Lambda_r^beta(B) = sup_(h_1, dots, h_r) inf_(u in L_c^*, u perp h_1, dots, h_r, u != 0) frac(H_beta(B)(u, u), norm(J u)^2), $
其中上确界取遍 $r$ 个 $L^2$ 函数。特别地，基态特征值 $Lambda_0^beta(B)$ 等于 Rayleigh 商在 $L^* without lr(\{0\})$ 上的下确界，也等于在 $L^2$ 范数为 $1$ 的紧支撑元上的下确界。]
#proof[由紧支撑正交稠密性把无穷维极小极大问题化为有限余维子空间上的问题，再对有限维子空间应用经典的 Courant–Fischer 论证。]

当 $B$ 取标准布朗运动的样本轨道时，$B$ 几乎必然可容许，并且 $-Lambda_r^beta(B)$ 的联合分布与具体布朗运动的取法无关。由此定义 $op("TW")_beta$ 为 $-Lambda_0^beta(B)$ 的分布律；对每个 $beta$，它是 $bb(R)$ 上的 Borel 概率测度。

#theorem[尾部的精确渐近][设 $beta > 0$。则 $op("TW")_beta$ 没有原子，其分布函数连续，并且两侧尾部对一切 $a in bb(R)$ 都严格为正。进一步，
$ lim_(a -> infinity) a^(-3) log op("TW")_beta((-infinity, -a)) = -frac(beta, 24), $
$ lim_(a -> infinity) a^(-3/2) log op("TW")_beta((a, infinity)) = -frac(2 beta, 3). $]
#proof[左尾下界与右尾下界分别由 Wiener 测度下的 Cameron–Martin 分段线性平移和带权 $delta$ 的 Gårding 估计得到；与之匹配的上界来自变分刻画与插值估计，两侧相合即得极限。闭区间与实数幂的变体相同。]

在确定性的情形，$H_beta(B)$ 退化为广义 Airy 型 $A_(a,b)(u,v) = a lr(chevron.l u', v' chevron.r) + b integral_0^infinity x u(x) v(x) dif x$，其正性由系数 $a$、$b$ 判别；空间伸缩 $(S_s f)(y) = f(y/s)$ 是 $L^*$ 上的连续线性同构，并把可容许噪声映为可容许噪声，从而给出随机 Airy 型之间的 Loewner 比较。

== 标准布朗游程与离散 Catalan 树游程

记 $cal(C)$ 为单位区间上连续实值函数按一致范数构成的空间。对三条连续路径 $b = (b_0, b_1, b_2)$，令
$ N(b)(t) = sqrt(b_0(t)^2 + b_1(t)^2 + b_2(t)^2). $
由平方和开方的一致连续性，$N$ 关于乘积拓扑与一致拓扑连续，并满足 $norm(N(b)) <= norm(b_0) + norm(b_1) + norm(b_2)$。

#definition[标准单位时长布朗游程][
  设 $P$ 为 $[0,1]$ 上标准布朗桥的分布，$P^3$ 为三个独立副本的乘积测度。标准单位时长布朗游程的分布定义为 $P^3$ 在 $N$ 下的像测度。
]

这正是 Lévy–Williams–McKean 的三维 Bessel 桥表示。

#theorem[几乎必然性质与边缘分布][
  设 $e$ 服从标准单位时长布朗游程的分布。则几乎必然地 $e(0) = e(1) = 0$，对一切 $t in [0,1]$ 有 $e(t) >= 0$，而对每个 $t in (0,1)$ 有 $e(t) > 0$。又对每个 $t in (0,1)$，$e(t)$ 服从尺度为 $sqrt(t(1-t))$ 的三自由度 $chi$ 分布，即 Maxwell–Boltzmann 律，其在正半轴上的密度正比于 $x^2 exp(-x^2/(2t(1-t)))$。
]
#proof[在 $P^3$ 下三条桥在两个端点同时为零，取模后仍为零；模长非负，而内点处三维正态向量几乎必然非零，故严格为正。三个坐标在时刻 $t$ 是独立且方差为 $t(1-t)$ 的正态变量，其模长即为所述分布。]

此外，标准布朗桥的上确界具有任意阶多项式矩与任意速率的指数矩，这一可积性保证了下面定理中积分与期望的交换。

#theorem[一阶矩与期望面积][
  对每个 $t in [0,1]$，$ bb(E) e(t) = 2 sqrt(frac(2, pi)) sqrt(t(1-t)) $；并且
  $ bb(E) (integral_0^1 e(s) dif s) = sqrt(frac(pi, 8)), quad bb(E) (2 integral_0^1 e(s) dif s) = sqrt(frac(pi, 2)). $
]
#proof[逐点一阶矩由边缘分布直接积分得到。再对 $s$ 积分，由上述可积性交换积分与期望，并利用 $integral_0^1 sqrt(s(1-s)) dif s = pi/8$，即得面积公式。]

#definition[归一化中序高度游程][
  设 $t$ 为二叉树，$n(t)$ 为其节点数，内部节点与叶均计入。按中序遍历依次写出各顶点的高度，得到长度 $2n(t)+1$ 的高度表 $h_0, dots, h_(2n(t))$。在等分网格 $j/(2n(t)+2)$ 上取节点值：$j = 0$ 与 $j = 2n(t)+2$ 处为零，其余处为 $h_(j-1)/(2 sqrt(2n(t)+1))$。连接这些节点的分段仿射函数称为 $t$ 的归一化中序高度游程，记作 $e_t$。
]

记 $cal(T)_n$ 为全体含 $n$ 个节点的二叉树，$C_n$ 为第 $n$ 个 Catalan 数。

#proposition[离散面积的精确公式][
  梯形公式给出
  $ 2 integral_0^1 e_t(s) dif s = frac(sum_(j=0)^(2n(t)) h_j, (2n(t)+2) sqrt(2n(t)+1)). $
  并且
  $ sum_(t in cal(T)_n) sum_(j=0)^(2n) h_j(t) = 2 dot 4^n - (n+2) C_(n+1) = 2 dot 4^n - binom(2n+2, n+1). $
]
#proof[第一式是两端节点值为零时梯形公式的直接化简。第二式对 $n$ 归纳：按根的左右子树分解并使用 Catalan 递推，整理后得到上述闭式。]

#example[单节点树][
  含一个节点的树由一个根与两片叶组成，其高度表为 $(1, 0, 1)$，于是 $2 integral_0^1 e_t(s) dif s = 1/(2 sqrt(3))$；此时 $cal(T)_1$ 只含这一个树，$mu_1$ 即其上的点质量。
]

在 $cal(T)_n$ 上取均匀分布，并把每个树映到它的归一化中序高度游程，所得的像测度记作 $mu_n$；于是对连续泛函 $f$ 有 $integral f dif mu_n = frac(1, C_n) sum_(t in cal(T)_n) f(e_t)$。将这一有限平均公式与上面的精确公式结合，即得期望加倍面积的闭式。

#theorem[离散到连续的收敛][
  当 $n -> infinity$ 时，
  $ integral lr(( 2 integral_0^1 e(s) dif s )) dif mu_n -> sqrt(frac(pi, 2)). $
  也就是说，均匀 Catalan 树游程的期望加倍面积收敛到标准布朗游程的期望加倍面积，这表明以中序高度构造的离散游程在面积这一泛函上逼近连续的 Bessel 桥表示。
]
#proof[由离散面积公式与高度总和的闭式，期望加倍面积可写成 $n$ 的显式函数；将其中出现的 Catalan 数与二项式系数换成其渐近式，即得极限 $sqrt(pi/2)$。]

== 多元随机微分方程的欧拉–丸山格式与强解

设 $(Omega, cal(F), P)$ 为带滤流的概率空间，$W^{(1)}, dots, W^{(m)}$ 为 $m$ 个相互独立且适应于该滤流的布朗运动。考虑 $bb(R)^d$ 上的随机微分方程
$ dif X_t = a(t, X_t) dif t + b(t, X_t) dif W_t , quad X_0 = x_0 , $
其中漂移 $a(t, x)$ 取值于 $bb(R)^d$，扩散 $b(t, x)$ 为 $d times m$ 矩阵，矩阵空间以 Frobenius 范数度量。对矩阵值的被积过程 $Phi$，记 $I_t(Phi) = integral_0^t Phi_s dif W_s$ 为向量值 Itô 积分；它按坐标定义，并可由初等增益过程逼近。

#definition[强解][过程 $X : [0, infinity) times Omega -> bb(R)^d$ 称为上述方程的强解，若它几乎必然具有连续样本轨道、逐坐标强可预测、每个时刻属于 $L^2(P)$，$X_0 = x_0$ 几乎必然成立，并且对每个坐标 $i$ 与每个 $t >= 0$，
$ X_t^i = x_0^i + integral_0^t a_i(s, X_s) dif s + sum_k integral_0^t b_(i k)(s, X_s) dif W_s^{(k)} quad "a.s." $
]

以下设系数不显含时间。给定 $[0, T]$ 的单调分割 $tau_0 = 0 < tau_1 < dots < tau_n = T$，记 $Delta tau_k = tau_(k+1) - tau_k$，$Delta W_k = W_(tau_(k+1)) - W_(tau_k)$。

#definition[欧拉–丸山格式][由 $Y_0 = X_0$ 出发，网格迭代定义为
$ Y_(k+1) = Y_k + a(Y_k) Delta tau_k + b(Y_k) Delta W_k . $
在每个子区间 $[tau_k, tau_(k+1)]$ 上令
$ bar(Y)_t = Y_k + a(Y_k)(t - tau_k) + b(Y_k)(W_t - W_(tau_k)) , $
所得过程称为连续时间的欧拉–丸山插值；它在每个网格点 $tau_k$ 处与网格迭代逐点相等，扩散项消失时则退化为初值加漂移之和。
]

格式的分析依赖于两类工具。其一是向量值的矩估计：若 $2 <= p$，由坐标分量上的 Burkholder–Davis–Gundy 不等式与范数比较，存在只依赖于 $d, m, p$ 的常数 $C_(d m p)$，使得
$ bb(E) norm(I_t(Phi))^p <= C_(d m p) bb(E) lr(( integral_0^t norm(Phi_s)_F^2 dif s ))^(p / 2) . $
其二是积分型 Grönwall 不等式。

#lemma[积分型 Grönwall 不等式][设 $phi : bb(R) -> bb(R)$ 单调且在 $[0, T]$ 上有上界，$B >= 0$。若对一切 $t in [0, T]$ 有
$ phi(t) <= A + B integral_0^t phi(s) dif s , $
则 $phi(t) <= A e^(B t)$。
]

#proof[对积分不等式作 Picard 迭代，逐步代入，并利用 $phi$ 的单调性与有界性控制余项。]

设 $a, b$ 满足线性增长条件 $norm(a(x)) <= C_a (1 + norm(x))$ 与 $norm(b(x))_F <= C_b (1 + norm(x))$，其中 $C_a, C_b >= 0$。则每个网格迭代与连续插值都适应于滤流，并且属于 $L^p$（$2 <= p$）。

#theorem[一致 $L^p$ 矩界][在上述线性增长条件下，存在只依赖于 $d, m, p, T, C_a, C_b$ 与 $bb(E) norm(X_0)^p$ 的常数 $M$，使得对 $[0, T]$ 的任意单调分割与任意 $t in [0, T]$ 都有
$ bb(E) norm(bar(Y)_t)^p <= M ; $
其指数增长速率由 $6^(p-1)(T^(p-1) C_a^p + C_(d m p) T^(p / 2 - 1) C_b^p)$ 给出。
]

#proof[将一步增量分为漂移与扩散两部分，漂移部分用 Hölder 不等式，扩散部分用向量值 Burkholder–Davis–Gundy 不等式，再对所得积分不等式应用 Grönwall 引理。]

若 $a, b$ 还全局 Lipschitz，Lipschitz 常数分别为 $L_a, L_b$，且 $X_0 in L^p$，则强解本身满足 $X_t in L^p$ 并具有与网格无关的一致矩界。

#theorem[强 $L^p$ 收敛][设 $2 <= p$，$a, b$ 全局 Lipschitz 且具有线性增长。对最大步长不超过 $h$ 的任意单调分割，误差的漂移部分为 $O(h^p)$，扩散部分为 $O(C_b^p h^(p / 2))$。特别地，在均匀网格 $t_k = k T / n$ 上存在只依赖于 $d, m, p, T, L_a, L_b, C_a, C_b$ 与初值矩的常数 $K$，使得
$ bb(E) norm(bar(Y)_t - X_t)^p <= K n^(-p / 2) , quad t in [0, T] ; $
在终端网格点 $T$ 处，网格迭代满足同样的估计。
]

#proof[将误差按时间区间分解；漂移部分用 Lipschitz 条件与 Hölder 不等式，扩散部分用向量值 Burkholder–Davis–Gundy 不等式与 Itô 等距，再结合强解与格式的一致矩界并应用 Grönwall 不等式。]

#theorem[强解的存在唯一性][设系数关于 $(t, x)$ 连续，并在每个紧时段 $[0, T]$ 上关于空间变量满足局部 Lipschitz 条件。则任两个具有相同初值的强解不可区分；并且由 $X^{(0)} = x_0$ 与
$ X^(n+1)_t = x_0 + integral_0^t a(s, X^(n)_s) dif s + integral_0^t b(s, X^(n)_s) dif W_s $
给出的 Picard 迭代在每个紧时段上一致 $L^2$ 收敛，其极限是原方程的强解。
]

#proof[唯一性由两个解之差的 $L^2$ 估计、Doob 的 $L^2$ 极大不等式与 Grönwall 不等式得到；存在性则对 Picard 迭代作一致的 $L^2$ 估计以得到柯西列，取极限后验证积分方程。]

在典范维纳空间上，上述 Picard 极限给出具体的强解，且任一强解与它不可区分。若扩散系数恒为零，则格式退化为确定性的欧拉格式，其强 $L^p$ 误差在均匀网格上改进为 $O(n^(-p))$。
#context metadata(counter(page).get().first()) <pages>
