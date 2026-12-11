#import "/paper/lib/preamble.typ": *
#let unit-label = "分析学"
#set document(title: "分析学（4/10）——Analysis", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[分析学（4/10）]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Analysis]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[60 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 积分方程：Volterra 预解式、Grönwall 不等式与配置收敛

设 $E$ 为 Banach 空间，$a <= b$，核 $K$ 在 $[a,b] times [a,b]$ 上联合连续且取值于有界线性算子。锚定于 $a$ 的 Volterra 算子为 $(cal(V)_K u)(t) = integral_a^t K(t,s) u(s) dif s$，其迭代核由 $K_0 = K$ 与 $K_(n+1)(t,s) = integral_s^t K(t,tau) compose K_n(tau,s) dif tau$ 递推，预解核为 $R_K = sum_(n>=0) K_n$。

#lemma[阶乘估计][若 $norm(K(t,s)) <= M$，则 $norm(K_n(t,s)) <= M^(n+1) abs(t-s)^n / n!$，从而 $norm(R_K(t,s)) <= M e^(M abs(t-s))$。]

#proof[对 $n$ 归纳并对单纯形积分即得阶乘估计，预解核的界由指数级数求和得到。]

#theorem[第二类 Volterra 方程的适定性][对任意连续 $f$，方程 $u - cal(V)_K u = f$ 在 $C([a,b];E)$ 中有唯一解，且 $u(t) = f(t) + integral_a^t R_K(t,s) f(s) dif s$；解满足形如 $norm(u(t)) <= C e^(M(t-a))$ 的先验界。]

#proof[阶乘估计给出 Neumann 级数的一致收敛，代入方程并用预解核方程验证；唯一性由同一估计作用于两个解之差得到。]

标量情形中，核与预解核定义在闭三角形 $cal(T) = lr(\{ (x,y) | a <= y <= x <= b \})$ 上，预解核满足 $l(x,y) - k(x,y) = integral_y^x l(x,tau) k(tau,y) dif tau$ 以及指数界 $abs(l(x,y)) <= K e^(K(x-y))$。由此得到连续函数空间上的双向反演：$w = u - V_k u$ 当且仅当 $u = w + V_l w$。在 $L^2(a,b)$ 上，恒等算子加减三角 Volterra 算子均有界可逆。核的光滑性会传递：$k in C^1(cal(T))$ 时预解核与三角算子保持 $C^1$；$k in C^2(cal(T))$ 时它们把 $W^{2,2}(a,b)$ 映入自身，并给出弱一、二阶导数的显式公式。

半直线上，指数加权空间 $lr(\{ x | sup_(t >= 0) e^(-gamma t) norm(x(t)) < infinity \})$ 完备；非线性 Picard–Volterra 积分算子在 $L < gamma$ 时为压缩，故闭的非空不变集上存在不动点。标量第二类方程在紧区间上的解可在加权尾压缩条件 $integral_V^u e^(-kappa(u-v)) abs(K(u,v)) dif v <= theta < 1$ 下延拓到 $[V,infinity)$，而半直线上的唯一性不需要任何增长条件。

#theorem[Grönwall 型不等式][设 $1 <= p < q <= infinity$，$A, w >= 0$。若非负函数 $f in L^q(t_0,T)$ 满足 $f(t) <= A + w (integral_(t_0)^t f(s)^p dif s)^(1/p)$ 几乎处处成立，则存在仅依赖 $t_0,T,p,q,w$ 的常数 $C$ 使 $norm(f)_(L^q) <= C A$；当 $A = 0$ 时 $f = 0$ 几乎处处。其 $p = 1$ 的情形退化为线性 Grönwall 不等式。]

#proof[迭代积分不等式并用 Hölder 不等式控制余项，再取 $L^q$ 范数。]

迭代型引理及其弱奇异变体也成立：若 $phi_0 <= M$ 且 $phi_(n+1)(t) <= C integral_0^t phi_n(s) dif s$，则 $phi_n(t) <= M (C t)^n / n!$；核换成 $(t-s)^(-1/2)$ 时，相应的积分不等式迫使非负有界解恒为零。任意阶 $beta > 0$ 的分数阶情形中，弱奇异预解级数可闭式求和为 $w Gamma(beta)(t-s)^(beta-1) E_(beta,beta)(w Gamma(beta)(t-s)^beta)$，从而得到 Mittag–Leffler 型界；对尺度函数 $psi$ 的 $psi$-分数阶变体，只需以 $psi(t) - psi(a)$ 替换 $t - a$，等号由同一 Mittag–Leffler 函数达到。

Hammerstein 算子的基础是连续核 Fredholm 算子、节点求积泛函与 Nemytskii 叠加映射的连续性。基数 Lagrange 基满足 $L_i(x_j) = delta_(i j)$，线性无关并诱导插值投影 $P v = sum_j v(x_j) L_j$，其范数由 Lebesgue 常数控制。

#theorem[插值投影的刻画][设 $D$ 为紧 Hausdorff 空间，节点互异，$X_n$ 为维数不超过节点个数的子空间，$P$ 为到 $X_n$ 的插值投影。则 $X_n$ 的维数等于节点个数，$X_n$ 由唯一的基数 Lagrange 基张成，并且 $P r = 0$、$P r$ 在所有节点处为零、$r in X_n$ 三者互相等价。]

#proof[基给定时间值条件直接决定 $P$ 在 $X_n$ 上的作用；一般情形先由维数恒等式推出基的存在唯一性，再逐点比较。]

设 $H : E -> E$ 全局 Lipschitz，$g$ 连续。初值问题 $u' = -u + H(u) + g$、$u(0) = v$ 的解在 $[0,T]$ 上连续可微，并等价于 Volterra 积分形式与 Duhamel 公式 $u(t) = e^(-t) v + integral_0^t e^(-(t-s)) (H(u(s)) + g(s)) dif s$。存在性由压缩映射得到，唯一性由 Grönwall 不等式得到；包含初值、$H$ 与 $g$ 的闭子空间保持解。

#theorem[配置解的准最优性与收敛][设 $P$ 为有界投影，$u_P$ 是以投影数据得到的解。则 $(1 + norm(P))^(-1) norm(u - P u)_infinity <= norm(u - u_P)_infinity <= C norm(u - P u)_infinity$，其中 $C$ 仅依赖 $norm(P)$、$L$ 与 $T$。若有界投影列 $P_n$ 逐点强收敛于恒等算子，则相应配置解在 $[0,T]$ 上一致收敛于 $u$，且上述界中的常数可与 $n$ 无关。]

#proof[把 $P u$ 视为投影方程的近似解，由 Duhamel 公式与 Grönwall 不等式得上界；下界由 $u - P u = (u - u_P) - P(u - u_P)$ 得到。逐点强收敛与一致有界原理给出算子范数的一致有界性，再由连续轨道上的一致收敛推出结论。]

脉冲网格 $0 = tau_0 < dots < tau_(m+1) = T$ 上的分段连续空间 $cal("IC")([0,T];E)$ 由在每个 $[tau_j, tau_(j+1)]$ 上连续、在内节点左连续且右极限有限的函数组成，范数为上确界范数；每个内节点处有跳跃 $Delta z(tau_(j+1)) = z(tau_(j+1)^+) - z(tau_(j+1)^-)$，减去阶跃和后即在整个区间上连续。当 $0 < kappa < 1$ 时，阶为 $kappa$ 的 Caputo 分数阶问题与相应的积分方程等价，改用正则化导数后无需 $C^1$ 假设。

#theorem[脉冲分数阶 Volterra 方程的全局适定性][设 $0 < p < kappa < 1$，$z_0 in E$，脉冲映射连续。则带脉冲的分数阶 Volterra 积分方程在 $cal("IC")([0,T];E)$ 中存在唯一解，并满足一致先验界 $norm(z(t)) <= k_1 (1 + D^* E_kappa(k_2 Gamma(kappa) T^kappa))^m E_kappa(k_2 Gamma(kappa) T^kappa)$。]

#proof[先由脉冲弱奇异分数阶 Grönwall 不等式得到先验界，再在分段连续空间中对分数阶积分算子作 Picard 迭代；全程不需要非线性项的小 Lipschitz 条件。]

区间 $(a,b]$ 上因子 $1 + alpha(dif u)$ 的乘积积分由剖分乘积的网格极限定义，极限唯一；当区间函数可加且被单调右连续函数的增量控制时，它在相邻区间上可乘，连续单调函数 $A$ 的增量给出 $e^(A(b)-A(a))$。相应的 Stieltjes 乘积积分 Volterra 方程在离散与 Lebesgue–Stieltjes 两种情形下均存在唯一解，而跳跃因子 $1 + c x = 0$ 时存在性与唯一性均失效。

卷积与部分积分算子方面，$phi in L^1(E;bb(C))$ 给出 $L^2(E;bb(C))$ 上的有界卷积算子，范数不超过 $norm(phi)_1$，在 Fourier 变换下它是乘子 $hat(phi)$；实核对应的算子自伴当且仅当 $hat(phi)$ 处处取实值。乘积空间上连续核积分算子紧，部分积分算子及其和张成三粒子模型算子；对紧自伴的 $K_1$、$K_2$，张量和的谱为 $sigma(K_1) + sigma(K_2)$，两因子均无限维时本质谱为 $sigma(K_1) union sigma(K_2)$。

== Fréchet–Volterra 积分级数与二次卷积算子

设 $K_n : bb(R)^n -> bb(R)$ 为 $n$ 元实核，$x : bb(R) -> bb(R)$ 为输入信号。对 $n >= 1$，记 $K_s$ 为把 $s$ 置于第一变元所得到的 $(n - 1)$ 元核。核族 $K = (K_n)_(n >= 0)$ 称为连续的是指每个 $K_n$ 联合连续；除特别说明外，下文中的核与输入都取为连续函数。

#definition[定常 Fréchet–Volterra 项][齐次 $n$ 次定常 Fréchet–Volterra 积分算子递归地定义为 $V_0(K_0, x)(t) = K_0()$ 与
$ V_n(K, x)(t) = integral_0^t V_(n - 1)(K_s, x)(t) x(t - s) dif s quad (n >= 1). $
正次数项的有限部分和与无穷级数分别为 $sum_(n = 1)^N V_n(K_n, x)(t)$ 与 $sum_(n = 1)^infinity V_n(K_n, x)(t)$。]

展开递归可知，$n$ 次项就是 $n$ 重卷积积分
$ V_n(K, x)(t) = integral_([0, t]^n) K(s_1, dots, s_n) product_(i = 1)^n x(t - s_i) dif s . $
因此 $V_n(K, x)(t)$ 只依赖输入在 $[0, t]$ 上的取值，这一因果性是下面平移等变性的来源。齐次性与递归定义使得部分和与无穷级数都可以逐项处理：关于输入的齐次次数、连续性以及与平移核的桥接，都先对单个 $n$ 次项证明，再对有限部分和求和即可，级数情形只需相应的逐项极限。

#theorem[齐次性与连续性][对每个 $n$，$V_n(K, x)$ 关于输入是 $n$ 次齐次的。若核与输入连续，则 $t |-> V_n(K, x)(t)$ 在 $bb(R)$ 上连续；若核连续地依赖于某个拓扑空间中的参数，则算子也连续地依赖于该参数。]

#proof[齐次性由递归对 $n$ 归纳得到；连续性由积分在紧区间上的一致收敛得到。]

#theorem[定常性与因果性][设输入满足 $x(s) = 0$ 对一切 $s <= 0$ 成立，且 $tau, t >= 0$。以 $s |-> x(s - tau)$ 为输入时，算子在 $t + tau$ 处的值等于 $V_n(K, x)(t)$，而在 $0 <= t <= tau$ 上恒为零。此外，$V_n(K, x)(t)$ 与以平移核 $(t', u_1, dots, u_n) |-> K(t' - u_1, dots, t' - u_n)$ 作用于 $x$ 的非定常 Volterra 算子一致；这两条性质对部分和与级数同样成立。]

#proof[作代换 $u_i = t - s_i$ 即得定常性的桥接；平移等变性由输入在非正半轴上消失、积分区间随之平移得到。因果条件不可去掉：常值输入 $x = 1$ 给出反例。]

低次情形可以写成显式的卷积算子。

#definition[一次与二次因果卷积算子][对一元核 $K_1$ 与二元核 $K_2$，令
$ L_(K_1)(x)(t) = integral_0^t K_1(s) x(t - s) dif s , $
$ Q_(K_2)(x)(t) = integral_0^t integral_0^t K_2(s_1, s_2) x(t - s_1) x(t - s_2) dif s_1 dif s_2 , $
并称 $cal(V)_(K_1, K_2)(x)(t) = L_(K_1)(x)(t) + Q_(K_2)(x)(t)$ 为二次因果卷积算子。]

#proposition[二次卷积算子的结构][设 $K_1$ 连续、$K_2$ 联合连续、$x$ 连续。则 $L_(K_1)(x)$、$Q_(K_2)(x)$ 与 $cal(V)_(K_1, K_2)(x)$ 都连续，且 $L_(K_1)(x)$ 关于核线性。若 $K_2(s_1, s_2) = f(s_1) g(s_2)$，则
$ Q_(K_2)(x)(t) = L_f(x)(t) L_g(x)(t) , $
并可按有限张量积展开逐项推广。$Q_(K_2)(x)$ 在核的转置与对称化下不变，因而反对称核被它消去。]

#proof[连续性由被积函数的联合连续性得到，线性与分离核的分解直接由积分的线性性得到；转置不变性是交换积分次序的结果。]

由展开式，$V_1(K_1, x) = L_(K_1)(x)$，而二阶部分和正是 $cal(V)_(K_1, K_2)(x)$。给定输出 $y$ 与 $T >= 0$，残差的一致范数记为
$ rho(T) = op("sup")_(0 <= t <= T) abs(y(t) - cal(V)_(K_1, K_2)(x)(t)) . $

#theorem[残差范数与扰动估计][设 $T >= 0$ 且数据连续。则 $rho(T)$ 是残差在 $[0, T]$ 上所取值的最大元，并且 $abs(y(0)) <= rho(T)$；$rho(T) <= M$ 当且仅当残差在 $[0, T]$ 上处处不超过 $M$，特别地 $rho(T) = 0$ 当且仅当 $y$ 与 $cal(V)_(K_1, K_2)(x)$ 在 $[0, T]$ 上相同。核与输入的扰动分别以线性方式控制 $cal(V)_(K_1, K_2)(x)$ 的逐点改变与 $rho(T)$ 的改变，输入与输出的联合扰动界由三角不等式合并而成。]

#proof[残差在紧区间上连续，故上确界可达；算子在 $t = 0$ 处为零，给出初值下界。扰动界由被积函数之差的估计积分得到。]

#remark[扰动界的形式][核扰动的估计具有 Lipschitz 型：存在只依赖核与输入在 $[0, T]$ 上界的常数 $C$，使得把 $K_1$、$K_2$ 换成 $K_1'$、$K_2'$ 时，算子的逐点改变与 $rho(T)$ 的改变都不超过 $C$ 乘以核差的相应一致范数。输入扰动的界由一次项与二次项各自的估计相加得到；若输入与输出同时变动，则把两项估计相加即可。特别地，当 $y$ 本身等于 $cal(V)_(K_1, K_2)(x)$ 在 $[0, T]$ 上时，相应的残差范数为零。]

例如在 $[0, 1]$ 上取 $y(t) = 1 + t$，则对任意连续的 $x$、$K_1$、$K_2$ 都有 $rho(1) >= 1$，即这一模型不能精确拟合该输出。这说明二次卷积模型在初值处有刚性限制：算子在 $t = 0$ 处恒为零，故输出在零点的值无法由模型产生。

== 积分算子与实根多项式的交错

设 $(alpha, mu)$、$(beta, nu)$ 为测度空间，$bb(K)$ 为 $bb(R)$ 或 $bb(C)$，$E$ 为赋范空间，$L^p(mu; E)$ 记 $E$-值函数的 $p$ 次可积空间。

#definition[乘法算子与积分核算子][
  对 $a in L^infinity(mu)$，由 $(M_a f)(x) = a(x) f(x)$ 定义的算子 $M_a : L^p(mu; E) -> L^p(mu; E)$ 称为符号 $a$ 的乘法算子。对几乎处处强可测的核 $K : alpha times beta -> bb(K)$，形式积分
  $ T_K u (x) = integral_beta K(x, y) u(y) dif nu(y) $
  称为 $K$ 的积分核算子。
]

乘法算子由 Hölder 不等式延拓到整个 $L^p(mu; E)$，并对 $1 <= p <= infinity$ 一致有界。

#theorem[乘子算子的范数][
  设 $mu$ 为 $sigma$-有限测度，$E$ 非平凡，$1 <= p <= infinity$，$a in L^infinity(mu)$。则 $norm(M_a) = norm(a)_(L^infinity)$，且 $a ↦ M_a$ 是单射的代数同态。反之，若 $L^p(mu; E)$ 上的有界线性算子几乎处处由强可测函数 $b$ 的逐点乘法给出，则 $b in L^infinity(mu)$，且该算子恰为 $M_b$。
]

#proof[范数的上界由逐点估计得到；反向不等式用示性函数试验。反向结论则由对 $L^p$ 中示性函数的检验与 $sigma$-有限性推出。]

乘法算子的复合对应符号相乘，因而彼此交换，多项式函数演算也逐点成立：$F(M_a) f$ 几乎处处等于 $x ↦ F(a(x)) f(x)$。对有限测度的可测集 $S_1, S_2$，若 $f$ 与每个 $x in L^p(mu)$ 的乘积在 $S_1$ 与 $S_2$ 上积分总相等，则 $f = g$ 几乎处处，此判别对任意测度与 $0 <= p <= infinity$ 成立。$[0, 1]$ 的示性函数给出范数为 $1$ 的非零乘法算子，而 $t ↦ t$ 不属于 $L^infinity(bb(R))$，故不诱导有界乘法算子。

#theorem[Hille–Tamarkin 定理][
  设 $1 < p, q < infinity$ 互为共轭指数，核 $K$ 在 $mu times nu$ 上几乎处处强可测，且
  $ norm(K)_(L^p(mu; L^q(nu))) = lr(( integral_alpha lr(( integral_beta norm(K(x, y))^q dif nu(y) ))^(p / q) dif mu(x) ))^(1 / p) < infinity . $
  则 $T_K$ 延拓为有界线性算子 $L^p(nu) -> L^p(mu)$，且 $norm(T_K) <= norm(K)_(L^p(mu; L^q(nu)))$。
]

#proof[对每个固定的 $x$ 用 Hölder 不等式，再对 $x$ 取 $L^p$ 范数并用 Fubini 定理。]

Schur 检验给出另一类有界核：若行积分与列积分分别几乎处处不超过 $A, B$，则 $T_K$ 在 $L^p$ 上有界，范数不超过 $max(A, B)$。任一 Hille–Tamarkin 核以及由 $a in L^p(mu)$、$c in L^q(nu)$ 构成的秩一核 $a(x) c(y)$ 都满足 Krasnosel'skii 正则性，即存在常数 $C$ 使
$ norm(x ↦ integral_beta norm(K(x, y)) g(y) dif nu(y))_(L^p) <= C norm(g)_(L^p) $
对一切非负可测 $g$ 成立，正则核同样诱导有界算子。加权 Schur 检验借助一对权函数与分解 $delta_1 + delta_2 = 1$ 给出 $L^p(nu) -> L^q(mu)$ 的有界性（$1 < p <= q < infinity$）；非对角的 $(p_1, q_1, p_2)$ 混合范数条件则给出 $L^(p_1)(nu) -> L^(p_2)(mu)$ 的有界性，其中 $p_2$ 可以小于 $p_1$。核的迭代 $K_0 = K$、$K_(m+1)(t, s) = integral K(t, tau) K_m(tau, s) dif mu(tau)$ 与算子的幂相对应：若 $K$ 正则且算子 $A$ 由 $K$ 表示，则 $A^(m+1)$ 由 $K_m$ 表示，其界为 $C^(m+1)$。

#theorem[核算子的紧性][
  设 $(alpha, mu)$、$(beta, nu)$ 为 $sigma$-有限测度空间，$1 < p, q < infinity$ 互为共轭。则每个 Hille–Tamarkin 核的积分算子在 $L^p$ 上是紧算子。特别地，$L^2(mu times mu)$ 中的平方可积核给出 $L^2(mu)$ 上的紧算子；当 $overline(K(y, x)) = K(x, y)$ 时该算子自伴。
]

#proof[有限个矩形示性核的线性组合在 Hille–Tamarkin 范数中稠密，而秩一核算子的值域至多一维，故紧；紧算子按算子范数收敛的极限仍紧。自伴性由 Fubini 定理与伴随核的共轭转置得到。]

在紧度量测度空间 $(Omega, mu)$ 上，若核 $w$ 的每个截面可积且 $x ↦ w(x, dot.c)$ 在 $L^1(mu)$ 中连续，则 $T_w$ 是连续函数空间上的紧算子，范数恰为 $op("sup")_x integral norm(w(x, y)) dif mu(y)$，并在某点达到。在有限测度空间上，Harris 条件要求非负有界可测核 $m$ 的某个迭代核被正常数夹住：$0 < c_1 <= K_(k_0)(x, y) <= c_2$。此时存在正数 $rho$ 与非负可积的右特征函数，使 $rho$ 等于 $L^p(mu)$ 上核算子的谱半径，且 $rho$ 关于核逐点单调。

#definition[根的交错][
  设 $f, g in bb(R)[X]$ 的根全为实数，按降序计重数排列为 $a_0 >= dots.h >= a_(m-1)$ 与 $b_0 >= dots.h >= b_(n-1)$。若 $n = m$ 或 $n = m+1$，且 $a_i <= b_i$、$b_(i+1) <= a_i$（下标在范围内），则称 $f$ 与 $g$ 的根交错。若 $f, g$ 的首项系数都为正且根交错，记作 $f lt.double g$；并约定零多项式与任何首项系数为正的实根多项式满足此关系。有限族 $(f_i)$ 称为交错序列，若 $i < j$ 时 $f_i lt.double f_j$。
]

#theorem[Obreschkoff 定理][
  设 $f, g in bb(R)[X]$ 首项系数为正且根全为实数。则每个实线性组合 $alpha f + beta g$ 的根全为实数，当且仅当 $f lt.double g$ 或 $g lt.double f$。此时对 $alpha, beta >= 0$ 且 $alpha + beta > 0$，有 $f lt.double alpha f + beta g lt.double g$。
]

#proof[必要性来自根处的符号交错判据与 Wronskian $W(g, f) = g' f - g f'$ 的非负性；充分性则由正锥上的交错逐次逼近。]

交错的判据有多种等价形式：若 $g$ 的根均为单根 $b_0 > dots.h > b_(n-1)$，则 $f lt.double g$ 等价于符号交错 $(-1)^k f(b_k) >= 0$，也等价于 Wronskian 在实轴上非负。Wagner 引理给出交错的保持性：若 $h lt.double f$ 且 $h lt.double g$，则对 $alpha, beta >= 0$ 有 $h lt.double alpha f + beta g$；若 $f lt.double h$ 且 $g lt.double h$，则 $alpha f + beta g lt.double h$；对根全为非正的多项式，$f lt.double g$ 等价于 $g lt.double X f$。Liu–Wang 定理断言，若 $g lt.double f$ 且 $F = a f + b g$、$G = c f + d g$ 首项系数为正、次数相近，则在适当的符号条件下 $G lt.double F$；其微分递推形式给出一族次数递增的多项式保持实根性。

实根性还有若干保持性结论。首项系数为正的实根多项式的导数仍实根，且 $p' lt.double p$。有限族首项系数为正的实根多项式称为相容的，若每个非平凡非负线性组合仍非零且根全为实数；这等价于存在公共的实根多项式 $h$，使每个成员的根都与 $h$ 的根交错。基变换 $X^k ↦ ⟨X⟩_k$、$X^k ↦ S_(k, 2)(X)$ 与广义上升阶乘 $(X | mu)_k$ 都保持根全为非正的性质，后两者还保证根为单根；矩形加法卷积保持根全为非负的性质。若 $p$ 的根全为互异负实数，则其系数序列严格超对数凹；根全为非正时系数超对数凹因而单峰。Hirzebruch 步进算子 $q ↦ (1 + a X) q + X (1 - X) q'$ 在 $q$ 的根为互异负实数且 $op("deg") q < a$ 时保持这一性质并与 $X q$ 交错，由此得到 Hirzebruch–Eulerian 多项式 $p_m$ 具有互异负实根且 $p_(m+1) lt.double X p_m$。复平面中沿实仿射直线 $beta + bb(R) gamma$ 的根坐标给出与实轴情形等价的交错概念，二者由仿射拉回互相转化。

== 实插值、复插值与算子插值

实插值理论从相容对出发。设 $X_0$、$X_1$ 是同一拓扑线性空间 $V$ 中的两个赋范空间，其嵌入在 $V$ 中线性连续；和空间 $X_0 + X_1$ 赋予范数 $inf lr(\{ norm(x_0)_(X_0) + norm(x_1)_(X_1) : x_0 + x_1 = u \})$，交空间 $X_0 inter X_1$ 赋予范数 $max lr(\{ norm(x)_(X_0), norm(x)_(X_1) \})$。

#definition[Peetre 泛函与实插值空间][
对相容对 $(X_0, X_1)$、$u in X_0 + X_1$、$x in X_0 inter X_1$ 与 $t > 0$，令
$ K(t, u) = inf lr(\{ norm(x_0)_(X_0) + t norm(x_1)_(X_1) : x_0 + x_1 = u \}) $，
$ J(t, x) = max lr(\{ norm(x)_(X_0), t norm(x)_(X_1) \}) $。
对 $0 < theta < 1$ 与 $1 <= q <= infinity$，实插值空间 $(X_0, X_1)_(theta, q)$ 是使
$ integral_0^(infinity) (t^(-theta) K(t, u))^q dif t / t $
有限的元素全体。
]

#lemma[$J$-泛函与二进刻画][
固定 $x in X_0 inter X_1$，映射 $t |-> J(t, x)$ 在 $[0, infinity)$ 上凸，并且
$ inf_(t > 0) t^(-theta) J(t, x) = norm(x)_(X_0)^(1 - theta) norm(x)_(X_1)^theta $。
对 $q != 0$，$u in (X_0, X_1)_(theta, q)$ 当且仅当二进序列 $(2^(-m theta) K(2^m, u))_(m in bb(Z))$ 属于 $ell^q(bb(Z))$，且两种范数彼此等价。
]

#theorem[Peetre 的 $J$-方法与 $K$-方法的等价][
设 $0 < theta < 1$，$1 <= q <= infinity$。若 $u in X_0 + X_1$ 可写成交空间中元素的双边级数 $u = sum_(m in bb(Z)) v_m$，令
$ norm(u)_(theta, q; J) = inf_v norm lr(( 2^(-m theta) J(2^m, v_m) )_(m in bb(Z)))_(ell^q(bb(Z))) $，
其中下确界取遍所有这样的表示。则 $J$-方法空间 $(X_0, X_1)_(theta, q; J)$ 与 $(X_0, X_1)_(theta, q)$ 作为线性空间相等，范数等价。
]
#proof[一个方向由估计 $K(t, u) <= min lr(\{ 1, t / s \}) J(s, x)$ 对分解逐项求和得到；另一个方向依赖 Peetre 的分解引理：当 $K(t, u) -> 0$（$t -> 0^+$）且 $t^(-1) K(t, u) -> 0$（$t -> infinity$）时，可把 $u$ 分解为满足 $J(2^m, v_m) <= c K(2^m, u)$ 的双边级数。]

#theorem[Lions–Peetre 类与重申定理][
称中间空间 $X$（带嵌入 $iota : X arrow.r.hook X_0 + X_1$）属于类 $cal(C)_K(theta)$，若存在常数 $M$ 使 $t^(-theta) K(t, iota x) <= M norm(x)$ 对一切 $t > 0$ 与 $x in X$ 成立；属于类 $cal(C)_J(theta)$，若交空间的嵌入可以提升为 $j : X_0 inter X_1 -> X$ 且 $norm(j u) <= M t^(-theta) J(t, u)$；同时满足两者时记作 $cal(C)(theta)$。则 $(X_0, X_1)_(theta, q)$ 属于 $cal(C)(theta)$，而 $cal(C)_K(theta)$ 与 $cal(C)_J(theta)$ 分别由 $(X_0, X_1)_(theta, infinity)$ 与 $(X_0, X_1)_(theta, 1)$ 极值刻画。若 $Y_i$ 属于 $cal(C)(theta_i)$（$theta_0 != theta_1$），则对 $0 < eta < 1$ 有线性同胚
$ (Y_0, Y_1)_(eta, q) tilde.eq (X_0, X_1)_((1 - eta) theta_0 + eta theta_1, q) $。
]
#proof[关键是乘法律变量 $t |-> t^lambda$ 下 Haar 测度的伸缩公式与 Hardy 型不等式，它们把两个 $K$-估计与 $J$-估计分别合成为插值参数的凸组合；对实插值尺度自身取 $Y_i = (X_0, X_1)_(theta_i, q_i)$ 即得通常的重申定理。]

实方法在具体空间上可以精确计算。对有限维序列空间对 $(ell^(p_0)_m, ell^(p_1)_m)$，$K$-泛函与共轭指数下的对偶范数互相控制，即
$ abs(lr(chevron.l w, y chevron.r)) <= max lr(\{ norm(w)_(q_0), norm(w)_(q_1) / t \}) K(t, y) $，
而 $(ell^2_m, ell^(infinity)_m)$ 与 $(ell^1_m, ell^2_m)$ 两种情形有 Holmstedt 型的双向显式公式。对带权 Hilbert 谱尺度，二次泛函 $K_2 (t, u)^2 = inf lr(\{ norm(x_0)^2 + t^2 norm(x_1)^2 : x_0 + x_1 = u \})$ 逐坐标对角化并可写出极小元，配合 Mellin 积分得到 $(H^(s_0)(lambda), H^(s_1)(lambda))_(theta, 2)$ 与 $H^((1 - theta) s_0 + theta s_1)(lambda)$ 的范数等价，其常数只依赖 $theta$；二元乘积尺度上的交叉情形同样成立。对拟赋范交换群，Peetre–Sparr 逼近尺度与二次 $K_2$-尺度之间有精确的 Tonelli 对偶，由此得到 Bernstein–Jackson 型双向不等式与算子插值。

#theorem[带状 Poisson 表示与复方法到实方法的嵌入][
设 $X_0$、$X_1$ 是相容的复 Banach 空间对，$0 < theta < 1$。若 $F$ 在竖带 $0 <= op("Re") z <= 1$ 上连续有界、在内部全纯且取值于 $X_0 + X_1$，边界值 $g_0 (t) = F(i t) in X_0$、$g_1 (t) = F(1 + i t) in X_1$，则
$ F(theta) = integral_(-infinity)^(infinity) P_0 (theta, t) g_0 (t) dif t + integral_(-infinity)^(infinity) P_1 (theta, t) g_1 (t) dif t $，
其中 $P_0$、$P_1$ 是竖带的 Poisson 核，满足总质量恒等式 $integral_(-infinity)^(infinity) (P_0 (theta, t) + P_1 (theta, t)) dif t = 1$ 与指数衰减 $P_0 (theta, t) <= (sin(pi theta))^(-1) e^(-pi abs(t))$。于是对 $x in X_0 inter X_1$ 有乘法不等式 $norm(x)_([X_0, X_1]_theta) <= norm(x)_(X_0)^(1 - theta) norm(x)_(X_1)^theta$，并且复插值空间连续地嵌入实插值空间 $[X_0, X_1]_theta arrow.r.hook (X_0, X_1)_(theta, infinity)$。
]
#proof[Poisson 核的正性、总质量恒等式与指数衰减保证积分收敛并给出表示；取常值带状函数并对 $s > 0$ 估计 $s^(-theta) K(s, F(theta))$，即得 $J$-泛函界与乘法不等式；对数形式的 Poisson 不等式给出同一结论的次调和证明。]

#theorem[Stein 复插值定理][
设 $(alpha, mu)$、$(beta, nu)$ 为测度空间，$(T_z)$ 是竖带 $0 <= op("Re") z <= 1$ 上的一族线性算子，关于 $z$ 弱解析，算子范数沿竖直方向至多指数增长，并在两条边界上分别满足 $L^(p_0) -> L^(q_0)$ 与 $L^(p_1) -> L^(q_1)$ 的界 $M_0$、$M_1$。则对 $0 < theta < 1$、$1 / p = (1 - theta) / p_0 + theta / p_1$ 与 $1 / q = (1 - theta) / q_0 + theta / q_1$，有
$ norm(T_theta f)_(L^q) <= M_0^(1 - theta) M_1^theta norm(f)_(L^p) $。
]
#proof[先用高斯阻尼因子吸收竖直方向的指数增长，得到带阻尼的 Hadamard 三线定理；再对简单函数取双线性配对并用 Hölder 不等式逐层估计，最后令阻尼尺度趋于零得到精确的几何平均常数。竖直方向的指数增长假设不可去除。]

复方法的主要应用是算子插值，Riesz–Thorin 定理是上述结果的特例：它对 Hilbert 空间值函数、Bochner 序列空间（含加权情形）以及有限集上的离散 $ell^p$ 空间都成立，并给出精确的几何平均常数。混合范数空间 $L^q(nu_1; L^r(nu_2))$ 满足 Minkowski 与 Hölder 不等式，在 $1 < q, r < infinity$ 时与迭代空间等距同构，其对偶由共轭指数的混合范数空间实现。对多重线性情形，Blei 的块混合范数不等式用所有 $m$ 元坐标块上混合范数的几何平均控制各向同性的 $ell^(p_d)$ 范数，其中 $p_d = frac(2 d, d + 1)$。当端点只有受限弱型时，Stein–Weiss 与 Hunt 的离对角插值把两个受限弱型端点插值为 Lorentz 空间之间的界，并在 $p <= q$ 时给出强型 $L^p -> L^q$ 估计。

== 区间演算与不变子空间

记 $I(bb(R))$ 为非空紧实区间的全体，元素写作 $X = [a, b]$（$a <= b$）。

#definition[区间运算与优势序][对 $X = [a, b]$ 与 $Y = [c, d]$，数乘、Minkowski 和与 Moore 乘积分别由 $r dot X = [op("min")(r a, r b), op("max")(r a, r b)]$、$X + Y = [a + c, b + d]$ 以及包住一切乘积 $x y$ 的最小区间给出，而两种差（Markov 差与广义 Hukuhara 差）在此重合为
$ cal(D)(X, Y) = [op("min")(a - c, b - d), op("max")(a - c, b - d)] . $
优势序 $X <=_I Y$ 指 $a <= c$ 且 $b <= d$；严格优势与强严格优势分别要求至少一个或两个不等式严格。该序不是全序。]

令 $norm(X)_I = op("max")(abs(a), abs(b))$，$d_I (X, Y) = norm(cal(D)(X, Y))_I$。端点映射 $X |-> (a, b)$ 把 $I(bb(R))$ 等距地嵌入 $bb(R)^2$ 中的闭锥，闭球紧，故 $I(bb(R))$ 完备且恰当；$d_I$ 正是 $X$ 与 $Y$ 视为紧子集时的 Hausdorff 距离。用中心 $c(X) = (a + b) / 2$ 与宽度 $w(X) = (b - a) / 2$ 表示，则
$ norm(X)_I = abs(c(X)) + w(X), quad d_I (X, Y) = abs(c(X) - c(Y)) + abs(w(X) - w(Y)) . $
因此收敛等价于中心与宽度同时收敛。Ishibuchi–Tanaka 序 $X <=_(c w) Y$ 要求 $c(X) <= c(Y)$ 且 $w(X) <= w(Y)$；它同样不是全序，且与优势序互不蕴涵。

#theorem[区间扩张的基本定理][设 $e$ 是由变量、常数与四则运算构成的表达式，$X$ 是使每个除数子式在 $X$ 上都不含 $0$ 的区间盒。则联合扩张 $union.big_(x in X) \{e(x)\}$ 包含于 $e$ 的自然区间扩张；若 $e$ 中没有重复出现的变量，则二者相等。]

#proof[每个基本运算的区间扩张都包住精确值域，故包含关系对表达式的结构归纳即得。变量不重复时每一步的输入值域彼此独立，区间扩张因而逐步精确。]

重复变量造成的损失是实质性的：$e(x) = x - x$ 在 $[0, 1]$ 上的自然扩张为 $[-1, 1]$，而联合扩张只是 $\{0\}$。同一结论对向量值映射成立：区间盒上任何包含单调的区间扩张都是该映射的区间包络。区间盒等于其 $2^d$ 个顶点的凸包，区间矩阵乘积的宽度则由行和范数与列和范数控制。

一维 Markov 微积分把导数定义在 $cal(D)$ 之上：若 $y -> x$、$y != x$ 时 $(y - x)^(-1) dot cal(D)(f(y), f(x))$ 趋于 $F$，则称 $F$ 为 $f$ 在 $x$ 处的 Markov 导数；这等价于余项满足 $cal(D)(cal(D)(f(x + h), f(x)), h dot F) = abs(h) dot E(h)$ 且 $E(h) -> 0$。

#theorem[Markov 中值包含定理][设 $p < q$，区间值函数 $f$ 在 $[p, q]$ 上连续并在 $(p, q)$ 上处处有 Markov 导数 $f'(xi)$。则
$ cal(D)(f(q), f(p)) subset union.big_(xi in (p, q)) (q - p) dot f'(xi) . $]

#proof[把 Markov 差写成两个端点函数之差，对端点分别应用通常的中值定理，再用区间运算包住所得值域。]

在 $bb(R)^n$ 上，沿坐标方向的一维 Markov 导数给出区间偏导数与区间梯度；若 $F$ 在凸集上满足 Markov–Fréchet 可微条件，则 $cal(D)(F(v), F(u))$ 包含于线段上各点处 $sum_i (v_i - u_i) dot partial_i F$ 的并。另一条路线是广义 Hukuhara 微积分：区间值映射区间凸当且仅当其两个端点函数都凸，此时它在内部广义 Hukuhara 连续，并沿每个方向有单侧方向导数。

#proposition[次微分与最优性][设 $T$ 在凸集 $S$ 上区间凸，$h dot G$ 为向量与区间元组的配对。则广义 Hukuhara 次微分 $partial_(g H) T(x_0)$ 是闭的区间凸集；若 $x_0$ 为内点且 $T$ 在此 Fréchet 广义 Hukuhara 可微，则它是单点集 $\{nabla_(g H) T(x_0)\}$。此外，$T(x_0) <=_I T(x)$ 对一切 $x in S$ 成立当且仅当 $0 in partial_(g H) T(x_0)$。]

#proof[闭性与区间凸性直接由定义中的优势不等式族得到；可微时把任意次梯度与梯度逐方向比较即得唯一性，Fermat 条件则是把定义中的线性下界取成零。]

设 $H$ 为复 Hilbert 空间，$T in cal(B)(H)$；子空间 $E$ 称为在 $T$ 下双不变，若 $T E subset.eq E$ 且 $T^* E subset.eq E$。对酉算子，这等价于 $T E = E$。

#theorem[Wiener 双不变子空间定理][设 $alpha$ 为紧 Hausdorff 空间，$mu$ 为其上的有限弱正则 Borel 测度，$cal(A) subset.eq C(alpha, bb(C))$ 为含常数函数、对取共轭封闭且稠密的子代数。则闭子空间 $E subset.eq L_mu^2 (alpha)$ 在 $cal(A)$ 的所有乘法算子下不变，当且仅当存在可测集 $sigma$，使 $E$ 恰由在 $sigma$ 外几乎处处为零的函数组成；$sigma$ 在零测集意义下唯一。]

#proof[指示函数乘法算子的值域刻画给出充分性；必要性先用稠密性把不变性延拓到整个连续函数代数，再由 $E$ 中函数的支持集构造 $sigma$。]

特例取 $alpha = bb(T)$、$cal(A)$ 为三角多项式代数：闭子空间 $E$ 满足 $M_z E = E$ 当且仅当 $E$ 是某个可测集 $sigma$ 的指示乘法算子的值域。

#theorem[Scott Brown 定理][设 $H$ 为无限维复 Hilbert 空间，$cal(R)$ 为 $cal(B)(H)$ 的含单位元交换子代数。则存在非零向量 $x, y in H$，使 $abs(lr(chevron.l y, R x chevron.r)) <= norm(R)_e$ 对一切 $R in cal(R)$ 成立，其中 $norm(R)_e$ 为本质范数。]

#proof[由自反性，闭单位球在弱拓扑下紧，而紧算子在闭球的像上弱收敛蕴含范数收敛。对换位子代数构造取值于范数球的连续自映射，由 Tychonoff 不动点定理取不动点，再以有限秩扰动逼近即得所需的向量对。]

局部化代数给出另一条路线：若含单位元的算子代数强紧，且其伴随代数传递、局部化并弱星算子闭，则它在无限维复 Banach 空间上有非平凡的闭不变子空间。在可分无限维复 Hilbert 空间上，若 $U$ 是 Rota 意义下的泛算子，则不变子空间问题成立当且仅当 $U$ 的每个极小不变子空间都是一维的；满射且核无限维的算子以及闭值域、核无限维而伴随核有限维的算子都是泛算子。若 $X T - T X$ 的值域有限，则 $ker T$ 在 $X$ 下几乎不变，其最小亏格不超过该值域的维数。

== Jordan–Banach 代数、指标配对与装配问题

设 $A$ 为 $C^*$-代数，$E, F$ 为其上的右 Hilbert $C^*$-模。映射 $T : E -> F$ 与 $S : F -> E$ 称为一对伴随，若对一切 $x in E$、$y in F$ 有 $ lr(chevron.l T x, y chevron.r)_A = lr(chevron.l x, S y chevron.r)_A $；存在这样的 $S$ 时称 $T$ 可伴随，可伴随算子构成 Banach 空间 $cal(L)_A(E, F)$。模上的正性估计 $ lr(chevron.l a dot.op x, a dot.op x chevron.r)_A <= norm(x)^2 dot.op (a^* a) $ 与右乘估计 $ norm(b dot.op x) <= norm(x) norm(b) $ 成立。对 $xi in F$、$eta in E$，广义秩一算子 $theta_(xi, eta)(zeta) = lr(chevron.l eta, zeta chevron.r)_A dot.op xi$ 可伴随，其伴随为 $theta_(eta, xi)$，并且 $norm(theta_(xi, eta)) <= norm(xi) norm(eta)$；秩一自同态张成的空间 $cal(F)_A(E)$ 是双边理想，其范数闭包记为 $cal(K)_A(E)$。

#proposition[紧算子理想的稳定性][
夹心、酉等价与分块对角直和都保持 $cal(K)_A(E)$。对任意不必有单位的 $C^*$-代数 $B$，左乘给出星代数同构 $B tilde.eq cal(K)_B(B)$ 与 $cal(M)(bb(C), B) tilde.eq cal(L)_B(B)$。在复 Hilbert 空间 $H$ 上，$cal(L)_bb(C)(H)$ 正是全体有界线性算子，$cal(K)_bb(C)(H)$ 正是经典的紧算子理想；例如 $ell^2(bb(N), bb(C))$ 上的恒等算子不属于后者。
]

在分次结构一侧，$bb(Z)/2bb(Z)$-分次的 $G$-$C^*$-代数带有与 $G$ 交换的对合自同构。$sigma$-单性要求存在递增的正收缩近似单位；含单位元的与可分的 $C^*$-代数都满足，而离散实直线上的 $C_0$ 代数不满足。分次 Clifford 张量积的第二步同构于 $M_2(bb(C))$，因而是非交换的。

设 $G$ 为离散群，$lambda_g$ 为 $ell^2(G, bb(C))$ 上的左正则酉算子。约化群 $C^*$-代数 $C^*_r(G)$ 是由 $lr(\{ lambda_g | g in G \})$ 生成的星子代数的范数闭包；群代数 $bb(C)[G]$ 到其中的典范映射是单射。泛函 $tau_G(T) = lr(chevron.l delta_1, T delta_1 chevron.r)$ 是 $C^*_r(G)$ 上忠实的迹态。

#theorem[Kadison–Kaplansky 型定理][
若对 $C^*_r(G)$ 的每个自伴投影 $p$ 都有 $op("Re") tau_G(p) in bb(Z)$，则 $C^*_r(G)$ 的自伴投影只有 $0$ 与 $1$，从而 $bb(C)[G]$ 没有非平凡幂等元。
]
#proof[忠实迹态在投影上取值于 $lr([0, 1])$，整性迫使其为 $0$ 或 $1$；Kaplansky 的公式 $p = e e^* z^(-1)$，其中 $z = 1 + (e - e^*)(e^* - e)$，把幂等元变为自伴投影。]

该结论对挠群不成立：$bb(C)[bb(Z)/2bb(Z)]$ 中的 $frac(1, 2)(1 + g)$ 是非平凡幂等元，它在 $C^*_r(bb(Z)/2bb(Z))$ 中的像是非平凡自伴投影，迹值为 $1/2$。

等变 Kasparov 环由带分次的右 Hilbert $C^*$-模、$G$-等变的零次表示与基本齐次算子组成。$KK^G(A, B)$ 是这些环生成的自由阿贝尔群对算子同伦关系的商，显式的旋转同伦给出 $[c] + [c^("op")] = 0$。用 Clifford 张量积定义分次群 $KK_i^G(A, B)$，实情形给出 $"KKR"_(p, q)^G(A, B)$，而 $K_i(B) = KK_i(bb(C), B)$。

#theorem[指标配对的性质][
设 $Q$ 为复 Hilbert 空间上的正交投影，$T_Q(U)$ 为 $U$ 到 $op("ran") Q$ 上的抽象 Toeplitz 压缩。若 $[Q, U]$、$[Q, V]$、$(V U - 1) Q$ 与 $(U V - 1) Q$ 皆为紧算子，则 $T_Q(U)$ 是 Fredholm 算子；当 $[Q, U_2]$ 为紧算子时 $op("ind") T_Q(U_1 U_2) = op("ind") T_Q(U_1) + op("ind") T_Q(U_2)$，并且 $op("ind") T_Q(U^*) = - op("ind") T_Q(U)$。
]
#proof[这是 Atkinson 定理应用于压缩算子的直接推论；紧扰动与连续同伦不改变指标。]

奇 Fredholm 模给出投影指标与酉指标两种配对，偶 Fredholm 模给出正手征算子 $D_p^+$ 及其伴随 $D_p^-$，后者对自伴投影总是 Fredholm 的。两种配对在酉共轭、紧扰动、正交直和与接近的投影之间不变，并沿连续投影族同伦不变；矩阵放大把模提升到有限矩阵代数上。在 $ell^2(bb(N), bb(C))$ 上，单边左移的指标为 $+1$，右移为 $-1$；由移位构造的偶 Fredholm 模与 $1$ 配对得 $-1$，把双边移位压缩到 Hardy 投影上得到指标 $-1$。

装配一侧，子群族 $cal(F)$ 非空且对子群与共轭封闭，$E_(cal(F))(G)$ 的不动点集在 $cal(F)$ 内可缩、在其外为空。有限群、$bb(Z)$、自由群、字双曲群、$"CAT"(0)$ 群、几乎连通的实 Lie 群与局部域上的线性群都属于 Farrell–Jones 类。

转向 Jordan 理论。单个元素生成的闭 Jordan 子代数是交换结合的 Banach 代数；任意 $C^*$-代数的自伴部分在对称化乘积 $frac(1, 2)(x y + y x)$ 下是 JB-代数，其中二次算子满足 $norm(U_a b) <= norm(a)^2 norm(b)$。

#theorem[序单位范数与纯态][
在含单位元的 JB-代数 $A$ 中，正锥由平方给出，范数等于使 $r dot.op 1 - a$ 与 $r dot.op 1 + a$ 皆为正元的 $r >= 0$ 的下确界。含单位元的 Jordan 同态自动压缩，且为等距映射当且仅当单射。态空间在弱星拓扑下紧；对非平凡的 $A$，
$ norm(a) = sup_(omega in cal(P)(A)) abs(omega(a)) $，
其中 $cal(P)(A)$ 是纯态集合。
]

Jordan 指数 $op("exp") a = sum_(n=0)^infinity frac(1, n!) a^n$ 绝对收敛，满足射线加法律 $op("exp")((s + t) dot.op a) = op("exp")(s dot.op a) op("exp")(t dot.op a)$，$op("exp")(-a)$ 是 $op("exp") a$ 的 Jordan 逆，并在 JB-代数中满足 $norm(op("exp") a) <= op("exp") norm(a)$ 与局部 Lipschitz 估计 $norm(op("exp") a - op("exp") b) <= op("exp")(max(norm(a), norm(b))) norm(a - b)$，因而连续。在结合的闭 Jordan 子代数内指数满足加法公式，沿射线的导数为 $a op("exp")(t dot.op a)$。

#theorem[广义 Lie–Trotter 公式][
设 $f$ 为含单位元 Jordan–Banach 代数中的曲线，$f(0) = 1$，在 $0$ 处可微且导数为 $c$。则 $op("exp") c = lim_(n -> infinity) (f(1/n))^n$，收敛在有界集上一致。任意括号树的多个因子、McCrimmon 二次算子分裂与归一化 Jordan 三重积都有相应的公式。
]
#proof[把曲线在 $0$ 处展开到二阶，利用 Cauchy 乘积的范数控制与指数级数的绝对收敛；二次分裂在 JB-代数中具有 $O(1/n^2)$ 的速率。]

复 JB*-代数在 Jordan–Banach 代数上附加共轭线性的对合。Jordan 酉 $u$ 满足 $u u^* = 1$ 与 $(u u) u^* = u$；斜自伴元的指数是 Jordan 酉，其二次算子是线性等距。任何复 $C^*$-代数的对称化代数典范地成为 JB*-代数。

实 Hilbert 空间 $V$ 上的自旋因子 $bb(R) plus.o V$ 配以范数 $abs(alpha) + norm(u)$ 是 JB-代数。自旋–Clifford 映射 $s : V -> B$ 满足自伴性、$s(u)^2 = norm(u)^2 dot.op 1$ 与非标量性，它诱导等距的 Jordan 嵌入 $(alpha, u) |-> alpha dot.op 1 + s(u)$ 到 $B$ 的自伴部分。

#theorem[Shirshov–Cohn 定理][
含单位元的 JB-代数中，任意两个元素生成的闭 Jordan 子代数等距地嵌入某个含单位元的复 $C^*$-代数的自伴部分；若代数本身已等距嵌入某个 $C^*$-代数的自伴部分，则该嵌入在二元生成子代数上的限制具有闭值域。
]
#proof[先处理已等距嵌入 $C^*$-代数自伴部分的特殊情形，再结合自旋因子的 Clifford 嵌入与二次算子的精确范数估计完成一般情形。]

== 动理学输运：自由流、碰撞算子与自洽场

设 $d >= 1$。自由输运方程 $(partial_t + v dot nabla_x) u = F$ 在相空间 $bb(R)^d times bb(R)^d$ 上的特征流是剪切 $(x, v) mapsto (x - t v, v)$。它保持乘积 Lebesgue 测度，因而传播算子 $(U(t) f)(x, v) = f(x - t v, v)$ 构成单参数群，在每个 $L^a$ 上等距，并在 $1 <= a < infinity$ 时强连续，其 $L^2$ 伴随为 $U(-t)$。速度权 $chevron.l v chevron.r^ell = (1 + norm(v)^2)^(ell/2)$ 与 $U(t)$ 交换，所以带权与无权的动理学 Strichartz 估计彼此等价；借助对偶的 Duhamel 算子，同样的结论适用于带强迫项的温和解。

#definition[平移动理学矩][对 $tau in bb(R)$ 与 $k >= 0$，定义逐点速度矩 $m_k(tau, x) = integral_(bb(R)^d) norm(x - tau v)^k f(x, v) dif v$ 与总平移矩 $M_k(tau)[f] = integral_(bb(R)^d) m_k(tau, x) dif x$。]

剪切换元把总质量与平移矩分别化为 $integral integral f(x + tau v, v) dif v dif x = integral integral f dif v dif x$ 与 $M_k(tau)[f] = integral norm(y)^k (integral f(y + tau v, v) dif v) dif y$。

#theorem[空间密度的色散界][设 $tau > 0$，$k >= 0$，$F > 0$，$0 <= f(x, v) <= F$，并记 $rho(x) = integral f(x, v) dif v$。则
$ norm(rho)_(L^((d+k)/d)(bb(R)^d)) <= (omega_d + 1) F^(k/(d+k)) tau^(-k d/(d+k)) M_k(tau)[f]^(d/(d+k)). $]

#proof[先固定 $x$ 证明 $rho(x) <= (omega_d + 1) F^(k/(d+k)) tau^(-k d/(d+k)) m_k(tau, x)^(d/(d+k))$：把速度空间分成 $norm(x - tau v) < r$ 及其补集，前者用上界 $F$ 积分，后者用 $k$ 次矩控制，再对 $r$ 优化；两端取 $frac(d+k, d)$ 次幂后在 $bb(R)^d$ 上积分即得。]

示性函数表明该估计关于 $d >= 1$、$tau > 0$ 以及一致上界 $F$ 都是最优的。另一方面，对 $0 <= p <= ell$、$q >= 0$、$p + q > 0$ 有矩插值 $M_ell(tau)[f] <= M_(ell-p)(tau)[f]^(q/(p+q)) M_(ell+q)(tau)[f]^(p/(p+q))$，其逐点形式与乘积可积形式相同。

#definition[麦克斯韦平衡态与 BGK 碰撞算子][给定密度 $rho$、平均速度 $u$ 与温度 $theta > 0$，令 $M_(rho,u,theta)(v) = rho (2 pi theta)^(-d/2) "exp"(-norm(v-u)^2/(2 theta))$。对速度分布 $f$，记其质量、平均速度与温度为 $(rho[f], u[f], theta[f])$，并令局部平衡态 $M[f] = M_(rho[f], u[f], theta[f])$。BGK 算子定义为 $Q(f)(v) = frac(tau, epsilon) (M[f](v) - f(v))$。]

麦克斯韦分布的总质量为 $rho$，一阶与二阶中心矩分别为 $0$ 与 $d rho theta$；反过来，从 $M_(rho,u,theta)$ 提取流体矩恰好还原参数 $(rho, u, theta)$，且投影 $f mapsto M[f]$ 是幂等的。

#theorem[BGK 算子的守恒律与平衡态][设 $f$ 可积且 $theta[f] > 0$。则 $integral Q(f)(v) dif v = 0$；在相应的可积性假设下，动量与动能也守恒。若 $tau != 0$ 且 $epsilon != 0$，则 $Q(f) = 0$ 当且仅当 $f = M[f]$。对正的 $f$，由对数不等式 $(a-b) "log"(b/a) <= 0$ 可得碰撞熵产非正。]

#proof[守恒律来自 $M[f]$ 与 $f$ 具有相同的流体矩；把 $M[f]$ 的对数展开为 $1$、$v$、$norm(v)^2$ 的线性组合并与守恒律配对，即得熵产估计；零点刻画由 $tau/epsilon != 0$ 时 $Q(f) = 0$ 直接读出。]

一维多项式热算子 $cal(T)_s = "exp"(frac(s,2) partial_X^2)$ 在 $bb(R)[X]$ 上由有限微分级数定义，满足群律 $cal(T)_s compose cal(T)_t = cal(T)_(s+t)$，与求导交换，保持次数与首项系数，并满足递推 $cal(T)_s (X P) = X cal(T)_s P + s cal(T)_s P'$。

#theorem[后向热算子保持实根性][设 $s > 0$。若非零多项式 $P in bb(R)[X]$ 的根全为实数，则 $cal(T)_(-s) P$ 的根也全为实数，并且全是单根。]

#proof[把 $cal(T)_(-s)$ 写成 Euler 型因子 $(I - frac(s, 2(m+1)) partial_X^2)^(m+1)$ 当 $m -> infinity$ 时的极限；每个因子由 Rolle 型交错性质保持实根性，再用根的连续性与 Cauchy 根界取极限。]

正向热算子则不保持实根性，因为 $cal(T)_s(X^2) = X^2 + s$。一维高斯矩多项式 $Delta_k(v, theta)$ 正是 $cal(T)_theta$ 作用于单项式的结果，满足三项递推 $Delta_(k+2) = v Delta_(k+1) + (k+1) theta Delta_k$ 与热方程；正半程高斯矩满足同一递推，并与负半程矩之和为 $Delta_k$。普朗克核的积分 $integral_0^infinity x^3/("exp"(x)-1) dif x = pi^4/15$ 则给出 Stefan–Boltzmann 定律 $integral_0^infinity 4 pi B(nu, T) dif nu = a_r c T^4$。

#theorem[相对论速度映射的雅可比行列式][设 $E$ 为 $d$ 维实内积空间，$1 <= c <= infinity$，$theta in [0,1]$，$gamma_c(p) = sqrt(1 + c^(-2) norm(p)^2)$，$v_(c,theta)(p) = theta gamma_c(p)^(-1) p + (1-theta) p$。则 $v_(c,theta)$ 光滑且全局单射，并且
$ op("det") D v_(c,theta)(p) = (theta gamma_c(p)^(-1) + 1 - theta)^(d-1) (theta gamma_c(p)^(-3) + 1 - theta) >= gamma_c(p)^(-(d+2)) > 0. $]

#proof[导数在径向 $p$ 及其正交补上分别是 $theta gamma_c(p)^(-3) + 1 - theta$ 与 $theta gamma_c(p)^(-1) + 1 - theta$ 倍的恒等，故行列式为两个特征值之积；单射性由严格单调性 $chevron.l v_(c,theta)(p_1) - v_(c,theta)(p_2), p_1 - p_2 chevron.r > 0$ 得到。]

相应的自由流 $T_c^theta[h](t, x) = integral h(x - t v_(c,theta)(p), p) dif p$ 满足 $L^1$ 守恒；当 $h$ 受 $chevron.l x chevron.r^s chevron.l p chevron.r^(d+2)$ 加权控制且 $s > d$ 时，其 $L^infinity$ 范数有一致于 $(c, theta)$ 的 $(1+t)^(-d)$ 衰减。

#theorem[牛顿场的分解估计与散度恒等式][设 $d >= 2$，$K_d(z) = (d omega_d)^(-1) norm(z)^(-d) z$，$E_d[rho](x) = integral rho(y) K_d(x - y) dif y$。若 $1 <= p < d < q < infinity$，则 $E_d[rho]$ 的逐点大小由 $norm(rho)_(L^p)$ 与 $norm(rho)_(L^q)$ 控制；$d = 3$ 时 $K_3$ 即库仑核。若 $rho$ 可微、有界且可积，则 $E_d[rho]$ 可微，满足 $op("div") E_d[rho] = rho$，且其导数有对数型分解界。]

相应的势 $U_d[rho] = -(G_d * rho)$ 满足 $Delta U_d[rho] = rho$ 与 $nabla U_d[rho] = E_d[rho]$；对 $rho in L^1 inter L^infinity$，场能量 $integral norm(E_d[rho])^2$ 有限，并在 $integral rho > 0$ 时严格为正，同时有分部积分与维里恒等式。对排斥型 Vlasov–Poisson 方程，特征流解 $X' = V$、$V' = E(t, X)$，在局部正则场假设下存在唯一并保持相空间体积；沿特征线，非负性、$L^infinity$ 界与总质量均被保持，真空初值给出整体经典解。

伽利略群 $bb(G)(E) = bb(R) times E times E$ 的乘法非交换，其左不变自由输运场与速度场的换位子生成纯空间平移；各向异性膨胀 $D_lambda^((theta))(t, x, v) = (lambda^theta t, lambda^(theta+1) x, lambda v)$ 给出 $theta$-齐次范数与左不变拟距离，并与对称的 Imbert–Silvestre 距离可比。球面 $S^(n-1)$ 上，弦角算子 $T_ell phi(eta) = integral ell(norm(eta - v)) phi(v) dif sigma(v)$ 是紧自伴算子；对非负归一核，第一谐波特征值在 $n >= 2$ 时严格小于 $1$，并由此得到正交流体分解 $f = Pi_1 f + (f - Pi_1 f)$ 的唯一性。半空间问题中，通量守恒的反照率算子与壁面反射算子的复合 $I - P compose R$ 在紧性假设下是 Fredholm 算子，其可解性由法向通量权的正交条件刻画。

== 拉普拉斯变换：积分、反演与唯一性

设 $f$ 为 $(0, infinity)$ 上的函数，$s$ 为实数或复数。其单侧拉普拉斯变换定义为
$ cal(L)[f](s) = integral_0^infinity e^(-s t) f(t) dif t $，
只要右端积分收敛。若 $f$ 可测且 $abs(f(t)) <= C e^(sigma t)$，则变换在 $op("Re")(s) > sigma$ 时存在，端点处 $t^(-1/2)$ 型的奇异性不破坏这一判据。变换对加法与数乘是线性的，并在几乎处处相等下不变。

初等变换来自分部积分与欧拉积分：$cal(L)[t^alpha](s) = Gamma(alpha + 1) / s^(alpha + 1)$（$alpha > -1$，$s > 0$），正弦与余弦的变换分别为 $omega / (s^2 + omega^2)$ 与 $s / (s^2 + omega^2)$。求导对应于 $cal(L)[f'](s) = s cal(L)[f](s) - f(0)$，二阶导数的情形类似，在零初值下化为 $s^2 cal(L)[f](s)$；指数平移满足 $cal(L)[e^(-alpha t) f(t)](s) = cal(L)[f](s + alpha)$。由此得到带阻尼的三角函数 $e^(-a t) t^m sin(k t)$ 与 $e^(-a t) t^m cos(k t)$（$m <= 2$）的闭式变换，以及误差函数核、反高斯核、一维反应扩散单层热核、Robin 核与 Dirichlet 边界通量核的变换，后两者的短时展开分别为 $O(t)$ 与 $O(t^(3/2))$。正则化贝塞尔核 $J_1(a t) / t$ 在原点取值 $a / 2$，以 $(1 + a t)^(-3/2)$ 衰减，其变换为 $(-s + sqrt(s^2 + a^2)) / a$。

因果卷积 $integral_0^t f(t - tau) g(tau) dif tau$ 的变换等于两个变换之积；在 $abs(g) <= M$ 时它被 $M integral_0^t abs(f(tau)) dif tau$ 控制。把 $c delta_0 + f(tau) dif tau$ 视为 $[0, infinity)$ 上的原子加密度核，其乘法可交换、结合，全变差范数次乘性，而变换把卷积变为乘积。二阶阻尼线性方程 $q'' + alpha q' + lambda q = u$ 在零初值下的频域解为 $cal(L)[u](s) / (s^2 + alpha s + lambda)$，有限个模态的叠加给出传递函数 $sum_n c_n b_n / (s^2 + alpha s + lambda_n)$。

#theorem[阿贝尔极限][设 $f$ 在 $(0, infinity)$ 上可测且有界，$lim_(t -> infinity) f(t) = L$，则
$ lim_(mu -> 0^+) mu integral_0^infinity e^(-mu t) f(t) dif t = L $。]
#proof[把积分分成 $[0, T]$ 与 $[T, infinity)$ 两段：后一段用极限假设与指数核的显式积分估计，前一段用有界性估计；所需的逐项求导与求和交换由非负项的 Tonelli 定理及二项式卷积恒等式保证。]

唯一性有两类。其一是 Lerch 型：若连续函数 $f$ 使 $e^(-s_0 t) f(t)$ 可积，且变换在等差数列 $s_0 + c k$ 上为零，则 $f$ 恒为零；证明是作指数换元，把问题化为多项式矩为零，再用支集紧的二次型检验函数。其二是 Müntz–Szász 型。

#theorem[Müntz–Szász 唯一性][设 $h in L^1(0, infinity)$ 的拉普拉斯变换沿正数列 $(lambda_k)$ 为零，且 $sum_k lambda_k / (1 + lambda_k^2) = infinity$，或有正下界且 $sum_k 1 / lambda_k = infinity$，则 $h$ 几乎处处为零。等价地，幂系 $(t^(lambda_k))$ 在 $L^1(0, 1)$ 中完备。]
#proof[先对有界且在闭右半平面连续、开右半平面全纯的函数建立 Blaschke 型唯一性，再把 $L^1$ 函数的拉普拉斯变换代入；两个发散条件由 $lambda / (1 + lambda^2)$ 与 $1 / lambda$ 的比较互相转化。]

发散条件不可省去：缺项数列 $lambda_k = 2^(k + 1) - 1$ 给出反例。对非负函数，下述定理说明解析延拓会强制积分本身收敛。

#theorem[Landau–Pringsheim 定理][设 $g >= 0$ 于 $[t_0, infinity)$ 上几乎处处成立，其拉普拉斯积分在 $lambda > omega_0$ 时收敛，并与一个沿正实轴越过收敛横坐标解析延拓的函数 $F$ 重合，则对一切 $op("Re")(z) > omega_0$，积分 $integral_(t_0)^infinity e^(-z t) g(t) dif t$ 收敛且等于 $F(z)$。系数最终非负的幂级数有相应的离散版本：级数在收敛半径所确定的整个圆盘上绝对收敛。]

#definition[半平面衰减与 Bromwich 积分][设 $sigma_0 in bb(R)$，$m in bb(N)$。称 $F$ 满足 $m$ 阶半平面衰减，若它在 $lr(\{ z | op("Re")(z) > sigma_0 \})$ 上全纯，且对每个 $sigma_1 > sigma_0$ 存在常数 $C$ 使 $norm(F(z)) <= C (1 + norm(z))^(-m-2)$。此时对 $sigma > sigma_0$ 定义
$ cal(B)_sigma(F)(t) = 1 / (2 pi i) integral_(sigma - i infinity)^(sigma + i infinity) e^(z t) F(z) dif z $。]

#theorem[Bromwich 反演][若 $F$ 满足零阶半平面衰减且 $sigma > sigma_0$，则 $cal(B)_sigma(F)$ 与 $sigma$ 无关，在 $t <= 0$ 时为零，在 $bb(R)$ 上连续，并且对每个 $op("Re")(z) > sigma_0$ 有 $cal(L)[cal(B)_sigma(F)](z) = F(z)$。若 $F(overline(z)) = overline(F(z))$，则该反演取实值。]
#proof[横坐标无关性来自两条竖直线之间的柯西变形，因果消失由向左半平面闭合围道得到；连续性与反演公式则由二次衰减下的绝对收敛与积分交换给出。]

若衰减阶为 $m$，则反演属于 $C^m$，各阶时间导数可移到积分号下；逐阶衰减时它光滑。带参数的版本给出一致的竖直衰减条件，保证关于 $(t, x)$ 的联合 $C^m$ 正则性。乘以 $e^(-z tau)$（$tau >= 0$）保持衰减条件并把反演平移到 $t - tau$。例如 $F(z) = (z + s_0 + 1)^(-7)$ 的反演在 $t > 0$ 时等于 $t^6 / 6! e^(-(s_0 + 1) t)$，而在 $t <= 0$ 时为零；$(z + 1)^(-1)$ 说明二次衰减不可减弱，$e^(-c_0 t) norm(cal(B)_(c_0)(F)(t)) -> 0$ 则是竖直线上的 Riemann–Lebesgue 型衰减。

沿竖直线的归一化积分在缩放 $z -> N z$ 下变为原来的 $1 / N$，并可在可积控制下与无穷级数交换。阻尼的 Laplace–Riesz 核 $x^(s - 1) e^(-a x) / Gamma(s)$（$x > 0$，其余处为零）在 $op("Re")(s) > 1$ 时连续，满足 $integral_bb(R) f_(a, s)(x) dif x = a^(-s)$，其拉普拉斯变换为 $(a + b)^(-s)$，Mellin 变换为 $Gamma(s + z - 1) / (Gamma(s) a^(s + z - 1))$。在奇点一侧，$1 / Gamma(s)$ 有对数极坐标的 Hankel 表示并给出扇形区域上的反演；对 $0 < alpha < 1$，$s^alpha$ 在割缝扇形上实部有正下界，竖直积分可变形到虚轴并得到 $O(t^(-(1 + 2 alpha)))$ 的衰减估计。

#theorem[Doetsch 奇点转移][若 $cal(L)[f]$ 在以实奇点 $s_0$ 为顶点的钝角 Hankel 扇形上全纯，且 $t^(1 - beta) e^(-s_0 t) f(t) -> A / Gamma(beta)$，则 $cal(L)[f](s) - A (s - s_0)^(-beta)$ 在该扇形上全纯。]
#proof[在扇形内对拉普拉斯积分作阿贝尔型的渐近分析，再用钝角扇形上的解析延拓；$f(t) = 1 + cos t$ 说明张角条件不可减弱为直角。]

最后，$e^(-l s^alpha)$（$0 < alpha < 1$）的 Bromwich 反演是单侧稳定从属密度，它满足时空缩放律，并等于 $l alpha t^(-alpha - 1) M_alpha(l t^(-alpha))$，其中 $M_alpha$ 为 Mainardi 的 M-Wright 函数，半阶时化为 $pi^(-1/2) e^(-z^2/4)$。核 $e^(-l_1 s^alpha) / (1 - sigma e^(-l_2 s^alpha))$（$abs(sigma) <= 1$）的反演由稳定密度的级数给出，在非负情形下非负并满足短时的有理指数型 $L^1$ 估计。Euler 二项式加速则给出权 $binom(M, k) 2^(-M)$ 的凸组合，故保持极限；对交错部分和 $S_b(n) = sum_(j=0)^n (-1)^j b_j$ 有
$ abs(cal(E)(S_b, M_1, M_2) - L) <= 2^(-M_1) abs((Delta^(M_1) b)(M_2 + 1)) $。

== 拉普拉斯变换的指数凸表示与数值反演

设 $mu : bb(R) -> bb(C)$ 在 $bb(R)$ 上局部有界变差。此时 $mu$ 处处有左、右极限，至多在可数多个点不连续，并在每个有界区间上可积。中点归一化要求 $mu(0) = 0$ 且 $mu(t) = (mu(t+) + mu(t-)) / 2$ 对一切 $t$ 成立；局部有界变差函数的中点归一化仍局部有界变差，并且与原函数只差一个常数，故几乎处处相等。对 $A < B$，分部积分形式的指数 Riemann–Stieltjes 积分定义为

$ integral_A^B e^(-s t) dif mu(t) = e^(-s B) mu(B) - e^(-s A) mu(A) + s integral_A^B e^(-s t) mu(t) dif t . $

它对区间可加；把 $mu(t)$ 换成 $-mu(-t)$ 相当于把 $s$ 换成 $-s$ 并反转区间；当 $mu$ 是局部可积函数的原函数时它退化为 Lebesgue 积分，当 $mu$ 是 Stieltjes 函数时它就是 $e^(-s t)$ 关于相应 Lebesgue–Stieltjes 测度的积分。

若当 $A -> -infinity$、$B -> +infinity$ 时该积分趋于 $L$，则称双边 Laplace–Stieltjes 积分在 $s$ 处收敛到 $L$；此时两个半直线积分分别收敛，其差为 $L$。对局部有限 Borel 测度 $M$，只要 $e^(-(op("Re") s) t)$ 关于 $M$ 可积，其累积 Stieltjes 函数的双边积分就收敛到 $integral_(bb(R)) e^(-s t) dif M(t)$。收敛点组成开竖带 $a < op("Re") s < b$。若 $mu$ 局部有界变差且积分在 $c_0 > 0$ 处收敛，则 $mu$ 在 $-infinity$ 处有极限，并且 $e^(-c_0 t) (mu(t) - mu(-infinity))$ 在 $bb(R)$ 上有界、随 $t -> -infinity$ 趋于零。变换在竖带内全纯，而且对任意闭子区间 $[x_1, x_2] subset (a, b)$，$F(x + i y) / y -> 0$ 关于 $x in [x_1, x_2]$ 一致成立。

#theorem[复反演公式][设 $mu$ 局部有界变差且中点归一化，$F$ 为它在竖带 $a < op("Re") s < b$ 上的双边 Laplace–Stieltjes 变换。若 $0 < c in (a, b)$，则对每个 $t$ 有

$ lim_(R -> infinity) 1 / (2 pi i) integral_(-R)^R F(c + i y) / (c + i y) e^((c + i y) t) i dif y = mu(t) - mu(-infinity) . $]

#proof[把 $F(c + i y) / (c + i y)$ 写成 $mu$ 的截断指数积分，交换积分次序后被积函数化为对称 Dirichlet 核，再由其逐点收敛性得到极限；中点归一化保证极限取左右极限的平均。]

例如对中点归一化的单位跳跃，$F(s) = 1$ 在 $op("Re") s > 0$ 上反演为 $0$、$1/2$、$1$，分别对应 $t < 0$、$t = 0$、$t > 0$；对 $F(s) = (1 + s)^(-1) + (1 - s)^(-1)$，取 $0 < c < 1$ 反演得到 $t >= 0$ 时的 $2 - e^(-t)$ 与 $t < 0$ 时的 $e^t$。

下面转向指数凸性。设 $f : bb(R) -> bb(C)$。

#definition[指数凸函数][若对任意正整数 $N$、任意正数 $t_1, dots, t_N$ 与任意复数 $c_1, dots, c_N$，二次型

$ sum_(j,k=1)^N f(t_j + t_k) c_j overline(c_k) $

的虚部为零、实部非负，则称 $f$ 在 $(0, infinity)$ 上指数凸。实值函数 $g$ 的指数凸性定义为同一二次型（系数取实数）非负；这等价于 $g$ 的复化指数凸。]

指数凸函数在 $(0, infinity)$ 上取实值且非负，并满足中点型的 Cauchy–Schwarz 不等式

$ (op("Re") f((t_1 + t_2) / 2))^2 <= (op("Re") f(t_1)) (op("Re") f(t_2)) ; $

若 $op("Re") f(t_0) = 0$ 于某点 $t_0 > 0$，则 $f$ 在 $(0, infinity)$ 上恒为零。指数凸函数全体对加法与非负数乘封闭。若 $f$ 在 $(0, infinity)$ 上连续，则指数凸性还等价于 Hankel 核 $(t, s) mapsto f(t + s)$ 对一切紧支撑连续函数（或光滑检验函数）$u$ 给出 Hermite 半正定的积分型，即二重积分 $integral_0^infinity integral_0^infinity f(t + s) u(t) overline(u(s)) dif s dif t$ 的虚部为零、实部非负。正向由二维中点 Riemann 和逼近得到，反向用越来越窄的光滑峰恢复有限和。

表示定理的证明用到三样工具：实直线上的正分布都是零阶的并由唯一的局部有限 Borel 测度表示；Lukács 定理断言实多项式在 $[0, infinity)$ 上非负当且仅当它可写成 $A^2 + X B^2$ 的形式，由此结合正线性泛函的延拓与 Riesz–Markov–Kakutani 定理得到 $[0, infinity)$ 上的 Stieltjes 矩定理；光滑截断 $x mapsto chi_1(x / (n + 1)) W(x)$ 及相应的 Fatou 型积分界则控制测度在两端的增长。

#theorem[Widder 表示定理][设 $f$ 在 $(0, infinity)$ 上连续。则 $f$ 在 $(0, infinity)$ 上指数凸，当且仅当存在 $bb(R)$ 上的局部有限 Borel 测度 $M$，使对每个 $t > 0$ 函数 $x mapsto e^(-t x)$ 关于 $M$ 可积并且 $f(t) = integral_(bb(R)) e^(-t x) dif M(x)$。这样的测度唯一。]

#proof[由 Hankel 积分刻画在试验函数空间上构造正线性泛函，再用正分布的测度表示得到 $M$；截断函数与 Fatou 型界保证各个指数权可积。唯一性则来自双边 Laplace 积分的开区间唯一性：若两个测度在 $(a, b)$ 上可积两端指数权且积分处处相等，则它们相等。]

特别地，表示测度的双边 Laplace 积分在右半平面全纯。

最后考虑单边变换的数值反演。设 $cal(L){f}(s) = integral_0^infinity e^(-s t) f(t) dif t$；当 $t mapsto e^(-sigma t) f(t)$ 可积时，$op("Re") cal(L){f}(sigma + i omega)$ 是半直线上的阻尼余弦积分，由此得到沿竖线的因果 Bromwich 余弦反演。对单位周期函数 $F$，对称 Fourier 部分和

$ S_ell F(x) = sum_(k=-ell)^ell lr(( integral_0^1 F(y) e^(-2 pi i k y) dif y )) e^(2 pi i k x) $

等于 $integral_0^1 F(y) D_ell(x - y) dif y$，其中 $D_ell(y) = sum_(k=-ell)^ell e^(2 pi i k y) = 1 + 2 sum_(k=1)^ell cos(2 pi k y)$。

#theorem[对称 Dini 逐点收敛][设 $F$ 单位周期且在 $[0, 1]$ 上可积。若存在 $delta > 0$ 使 $t mapsto (F(x + t) + F(x - t) - 2 L) / t$ 在 $(0, delta)$ 上可积，则 $S_ell F(x) -> L$ 当 $ell -> infinity$。]

#proof[把 $S_ell F(x) - L$ 写成对称差商与 $D_ell$ 的乘积在 $(0, 1/2)$ 上的积分，Dini 条件控制原点附近的贡献，而 $D_ell$ 的振荡使远离原点的部分趋于零。]

固定 $x > 0$ 与 $a > 0$，令 $s_k = (a + 2 k pi i) / (2 x)$，并定义截断和

$ s_ell(f, a, x) = e^(a/2) / (2 x) op("Re") cal(L){f}(a / (2 x)) + e^(a/2) / x sum_(k=1)^ell (-1)^k op("Re") cal(L){f}(s_k) . $

它是沿竖线 $op("Re") s = a / (2 x)$、步长 $pi / (2 x)$ 的复合梯形和。折叠阻尼函数 $G(u) = sum_(m=0)^infinity e^(-(a/(2x)) (2 m x + u)) f(2 m x + u)$ 周期化为 $y mapsto G(2 x (y - floor(y)))$，其 Fourier 系数由 $op("Re") cal(L){f}(s_k)$ 给出，因而 $s_ell$ 正是该周期函数在 $1/2$ 处的对称 Fourier 部分和。

#theorem[Abate–Whitt 离散反演][设 $x > 0$，且上述周期化在对应点满足对称 Dini 条件，其 Dini 值为 $L$。则 $s_ell(f, a, x) -> e^(a/2) L$ 当 $ell -> infinity$。若单侧极限 $G_+$、$G_-$ 存在且 $f$ 与其右导数满足 Lipschitz 型界，则 $s_ell(f, a, x) -> e^(a/2) (G_+ + G_-) / 2$，无穷梯形和 $f_"disc"$ 也等于这一中点值。]

#proof[前一结论是 Dini 收敛定理在周期化折叠函数上的直接应用；后一结论先由中点恒等式 $e^(a/2) G(x) = f(x) + sum_(k=0)^infinity e^(-a (k+1)) f((2 k + 3) x)$ 识别混叠项，再用 Lipschitz 界控制跳跃处的逼近。]

#example[混叠误差与闭式][在 Dini 条件与右导数的指数界之下，误差有精确表示

$ f_"disc"(f, a, x) - f(x) = sum_(k=0)^infinity e^(-a (k + 1)) f((2 k + 3) x) . $

若 $0 <= f <= 1$，则该误差不超过 $e^(-a) / (1 - e^(-a))$；若 $f$ 与其右导数非负有界，则误差非负。对 $f(t) = e^(-beta t)$（要求 $a + 2 beta x > 0$）以及区间 $[0, x]$ 的特征函数，$f_"disc"$ 有闭式，后者在 $x$ 处取中点值 $1/2$。对截断和作 Euler 二项式加速，所得近似在加速阶数趋于无穷时收敛到 $f_"disc"$。]

== 指数—线性 Dirichlet 级数、单边 Paley–Wiener 理论与象限拉普拉斯变换

设 $E$ 是 $bb(C)$ 上的拓扑模，$(mu_k)$ 是实指数序列，$c_k, d_k in E$。第 $k$ 个指数—线性模态是 $e^(-mu_k z) (c_k + z d_k)$，限制在实轴上即得实变量模态；相应的级数是这些模态之和。

#definition[半平面正规可和性][称系数序列 $(c_k), (d_k)$ 关于指数 $(mu_k)$ 是半平面正规可和的，如果对每个 $delta > 0$ 都有
$ sum_(k in bb(N)) (norm(c_k) + norm(d_k)) e^(-delta mu_k) < infinity. $]

关键估计与指数的符号无关：对任意实数 $m$ 与 $r_1 <= x <= r_2$，有 $e^(-x m) <= e^(-r_1 m) + e^(-r_2 m)$。用在有界竖直带上便得到可和的 Weierstrass 控制级数，级数及其逐项导数因此局部一致收敛。

#theorem[右半平面上的全纯性与恒等原理][在上述可和性条件下，复化级数在开右半平面上全纯，实变量级数在完备实 Banach 空间中于 $(0, infinity)$ 上连续。若 $E$ 是完备复 Banach 空间，且级数在某个非退化子区间 $(a, b) subset (0, infinity)$ 上逐点为零或几乎处处为零，则它在整个右半平面上恒为零。]
#proof[控制级数给出局部一致的收敛与求导；恒等原理是解析函数唯一性定理的应用，几乎处处的情形先用连续性扩充零点集。]

系数的唯一性依赖指数的渐近分离。令 $tau -> infinity$ 并乘以 $e^(mu_0 tau)$ 归一化，尾项因指数差为正而趋于零；由 $C + tau D + R(tau) = 0$（$R(tau) -> 0$）依次读出 $D = 0$ 与 $C = 0$，再逐个模态归纳。

#proposition[系数的唯一性][设 $E$ 为完备实 Banach 空间，指数严格递增，且级数在 $(a, b) subset (0, infinity)$ 上逐点为零，则 $c_k = d_k = 0$。若指数序列趋于正无穷，则每个谱纤维 $lr(\{ j | lambda_j = mu_0 \})$ 是有限集，且纤维上的系数之和为零；纯指数情形与几乎处处为零的假设给出相应的变体。]

正半轴上的测试函数空间 $cal(D)(bb(R)_(+), bb(C))$ 由支撑含于某个 $[a_0, a] subset (0, infinity)$ 的光滑函数组成。$n$ 阶导数的一致上确界给出平移不变的半范数族，序列收敛即共同紧支撑区间上的各阶半范数收敛；序列连续的线性泛函构成分布空间，它是全体线性泛函的真子空间。

单边拉普拉斯变换 $cal(L) f (z) = integral_0^infinity e^(-z t) f(t) dif t$ 把求导变为乘以 $z$，并把逐点共轭变为 Schwarz 反射 $w^\#(z) = overline(w(overline(z)))$。固定区间的 Paley–Wiener 类 $cal(Y)_(a_0, a)$ 由这样的整函数组成：对每个 $N$ 存在常数 $C$，使 $(1 + norm(z))^N e^(a op("Re") z) norm(w(z)) <= C$ 在 $op("Re") z <= 0$ 上成立，右半平面上则把 $a$ 换成 $a_0$；$cal(Y)$ 是这些类之并，Schwarz 反射保持它们。若 $f$ 光滑且支撑于 $[a_0, a]$，则 $cal(L) f in cal(Y)_(a_0, a)$。反方向由竖直直线上的 Bromwich 积分给出：
$ cal(B)_sigma w (t) = frac(1, 2 pi) integral_(bb(R)) e^((sigma + i xi) t) w(sigma + i xi) dif xi, $
其值与 $sigma$ 的选取无关。

#theorem[单边 Paley–Wiener 同构][单边拉普拉斯变换给出线性同构 $cal(L): cal(D)(bb(R)_(+), bb(C)) tilde.eq cal(Y)$，其逆为 Bromwich 反演；该同构关于两个空间各自的序列收敛是同胚，并诱导对偶空间之间的转置同构 $cal(Y)' tilde.eq cal(D)(bb(R)_(+), bb(C))'$。]
#proof[正向命题由分部积分与半平面上的定量估计得到，反演公式的右逆、左逆以及与竖直直线的无关性给出双射性；序列收敛的对应由半范数的相互控制得到，对偶同构由取转置得到。]

双边的情形把支撑区间取为 $[-R, R]$：积分 $integral_(-R)^R f(x) e^(-2 pi i zeta x) dif x$ 是整函数，并满足 $norm(F(zeta)) <= C e^(2 pi R abs(op("Im") zeta))$。若每个多项式倍 $zeta^k F(zeta)$ 都属于这个类，则 $F$ 在实轴上的限制是 Schwartz 函数，其逆 Fourier 变换支撑于 $[-R, R]$，再作区间上的变换即恢复 $F$。酉 Fourier 变换下的 Gel'fand–Shilov 空间 $cal(Z)(bb(R))$ 是满足 $norm(z)^k norm(F(z)) <= C e^(B abs(op("Im") z))$ 的整函数的实轴限制之并，它对逐点乘法与实平移封闭并单射地嵌入 Schwartz 空间。

因果卷积 $(f * g)(t) = integral_0^infinity f(s) g(t - s) dif s$ 的支撑区间相加，并满足 $cal(L)(f * g)(z) = (cal(L) f)(z) (cal(L) g)(z)$；共轭版本给出 $cal(L)(f star tilde(g))(z) = (cal(L) f)(z) overline((cal(L) g)(overline(z)))$，特别地 $cal(L)(f star tilde(f))(r) = norm((cal(L) f)(r))^2 >= 0$。Hankel 配对的双重积分恒等式由 Fubini 定理给出。

最后考虑第一象限 $Q = (0, infinity)^2$ 上的二元拉普拉斯变换 $cal(L)_Q f (x, y) = integral.double_Q e^(-x u - y v) f(u, v) dif u dif v$，其中 $f$ 取值于实赋范空间；Fubini 定理把它化为累次积分。由一维的 Lerch 唯一性定理，若 $f, g$ 在 $(x_0, y_0)$ 处象限可积，且在所有整数平移点 $(x_0 + m, y_0 + n)$ 上，或在开锥 $x > x_0$、$y > y_0$ 上变换值相等，则 $f = g$ 几乎处处成立；连续时逐点相等。

#theorem[单项式与调和多项式的象限变换][对 $alpha, beta > -1$ 与 $x, y > 0$，
$ cal(L)_Q (u^alpha v^beta)(x, y) = frac(Gamma(alpha + 1) Gamma(beta + 1), x^(alpha + 1) y^(beta + 1)). $
参数求导可在积分号下进行：$partial_x^a partial_y^b cal(L)_Q f = (-1)^(a + b) cal(L)_Q (u^a v^b f)$，特别地 $(partial_x^2 + partial_y^2) cal(L)_Q f = cal(L)_Q ((u^2 + v^2) f)$。齐次调和多项式 $H_j = op("Im")((u + i v)^(2 j)) = r^(2 j) sin(2 j phi)$ 的变换是有理函数
$ cal(L)_Q H_j (x, y) = (2 j)! frac(x^(-2 j) - (-1)^j y^(-2 j), x^2 + y^2), $
双调和多项式的情形由频率 Laplace 恒等式给出。]
#proof[求导公式由控制收敛定理得到，单项式公式由一维的 Gamma 积分经 Fubini 定理相乘得到，调和多项式的公式则逐项代入单项式公式后求和。]

平面上的常系数各向异性椭圆算子 $cal(G)_Sigma = frac(1, 2) sigma_11 partial_1^2 + sigma_12 partial_1 partial_2 + frac(1, 2) sigma_22 partial_2^2$ 的符号是 $gamma_Sigma (x, y) = frac(1, 2) (sigma_11 x^2 + 2 sigma_12 x y + sigma_22 y^2)$。当 $sigma_22 > 0$ 且 $D_Sigma = sigma_11 sigma_22 - sigma_12^2 > 0$ 时，协方差剪切 $Phi_Sigma (u, v) = ((sigma_22 u - sigma_12 v) / sqrt(sigma_22 D_Sigma), v / sqrt(sigma_22))$ 是平面上的线性同胚。

#theorem[象限 Laplace–Green 恒等式][设 $E$ 为实 Banach 空间，$f$ 在 $[0, infinity)^2 without lr(\{(0, 0)\})$ 上为 $C^2$，在两条正坐标轴上为零，且其二阶偏导数在 $(x, y)$ 处象限可积。则 $cal(L)_Q (cal(G)_Sigma f) (x, y)$ 可表示为两条边界法向导数变换与符号 $gamma_Sigma (x, y)$ 的线性组合；对非齐次方程 $cal(G)_Sigma f = h$ 由此得到 $cal(L)_Q f$ 所满足的函数方程。]
#proof[一维的广义 Laplace 分部积分无需无穷远处额外的衰减假设即可成立，并给出边界法向迹的自动可积性。把象限积分化为累次积分后逐项应用该公式，混合偏导项因边界值为零而不产生角点贡献。]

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

== 格点上的离散 Sobolev 理论、遍历变换与原子能量的渐近

设 $N >= 1$。在整数格点 $bb(Z)^N$ 上，两点相邻当且仅当其 $ell^1$ 距离为 $1$；每个顶点恰有 $2N$ 个邻点，所得最近邻图是连通的。对格点函数 $u, v : bb(Z)^N -> bb(R)$，逐点定义离散梯度型与能量如下。

#definition[离散梯度型与 Dirichlet 能量][
  $ Gamma(u, v)(x) = frac(1, 2) sum_(y tilde x) (u(y) - u(x))(v(y) - v(x)) $，$ cal(E)(u) = sum_(x in bb(Z)^N) Gamma(u, u)(x) $，
  离散 Laplace 算子为 $ (Delta u)(x) = sum_(y tilde x) (u(y) - u(x)) $；$H^1(bb(Z)^N)$ 是由平方可和函数连同能量内积构成的完备空间。
]

能量在平移下不变，等于各坐标方向差分平方之和，并被 $4N norm(u)_(ell^2)^2$ 控制。分部积分公式 $ sum_x Gamma(u, v)(x) = sum_x (-Delta u)(x) v(x) $ 对平方可和函数成立；有限区域上则有带边界法向导数项的 Green 恒等式。

#theorem[格点上的离散 Sobolev 与 Gagliardo–Nirenberg 不等式][
  设 $N >= 3$，则对任意 $u in ell^2(bb(Z)^N)$ 有
  $ sum_(x in bb(Z)^N) abs(u(x))^(2N/(N-2)) <= C_N cal(E)(u)^(N/(N-2)) $；
  对任意 $N >= 1$ 有
  $ sum_(x in bb(Z)^N) abs(u(x))^(2+4/N) <= K_N cal(E)(u) (sum_(x in bb(Z)^N) u(x)^2)^(2/N) $。
  这里 $C_N = frac(4 (N-1)^2, N (N-2)^2)$，而 $K_N$ 在 $N = 1, 2$ 时分别等于 $1$ 与 $1/2$，在 $N >= 3$ 时等于 $C_N$。
]

#proof[
  先对有限支撑函数沿每个坐标方向作一维望远镜估计，再用离散 Loomis–Whitney 不等式控制各方向差分的几何平均。能量在 $H^1(bb(Z)^N)$ 中连续，故由稠密性推广到一般平方可和函数。
]

同一方法还给出 $ell^1$ 型的整格点 Sobolev 不等式，其常数是尖锐的；反过来，常值函数说明平方可和性不可省略，且格点上不存在齐次的 $ell^2$ 型 Poincaré 不等式。

重排理论依赖于整数轴的螺旋枚举 $0, 1, -1, 2, -2, dots.h$：其初始段恰为连续区间，并在给定基数下使两集合的最近邻对数达到最大。称非负且每个正超水平集有限的函数为可容许的，一维 Schwarz 重排保持超水平集的基数、$ell^p$ 成员资格与 $ell^p$ 范数，使内积不减，并在螺旋序上单调不增。沿各坐标依次迭代即得高维重排；它保持可容许性，一次迭代即达到对称并且幂等。对称函数在原点取到最大值，且其空间紧嵌入到指标更大的 $ell^q$ 空间。

#theorem[离散 Pólya–Szegő 不等式][
  设 $u in ell^2(bb(Z)^N)$ 非负，$u^*$ 为其迭代离散 Schwarz 重排，则
  $ cal(E)(u^*) <= cal(E)(u) $，且 $norm(u^*)_(ell^2) = norm(u)_(ell^2)$。
]

#proof[
  一维情形中把两个集合换成螺旋初始段不减少最近邻对数，于是对示性函数逐层比较差分平方；一般情形由逐坐标迭代得到。
]

设 $(X, mu)$ 为有限测度空间，$T$ 为保测变换。对可测集 $A$，点 $x$ 的首次返回时间为 $tau_A(x) = inf { n >= 1 : T^n x in A }$，取值于 $bb(N) union {infinity}$；轨道扫掠集为 $union.big_(k >= 0) T^(-k)(A)$。

#theorem[Kac 公式][
  设 $T$ 保持有限测度 $mu$，$A$ 可测。则
  $ integral_A tau_A(x) dif mu = mu(union.big_(k >= 0) T^(-k)(A)) $。
  特别地，若 $T$ 遍历且 $mu(A) > 0$，则右端等于 $mu(X)$。
]

#proof[
  按首次返回时间把扫掠集分层，各层是 $A$ 的原像的不交并，且保测性使每层测度与 $A$ 中相应部分的测度相同，对层数求和即得。
]

遍历时扫掠集为全测度，由返回时间定义的诱导变换在 $A$ 上也保持限制测度并遍历。极大遍历定理断言 $integral_(lr(\{ x : exists n >= 1, S_n f(x) > 0 \})) f dif mu >= 0$；Birkhoff 逐点遍历定理则断言时间平均几乎处处收敛到关于不变 $sigma$ 代数的条件期望，遍历时即为空间平均。

#theorem[遍历性的退相关刻画][
  设 $T$ 保持有限测度 $mu$。则下列条件等价：$T$ 遍历；$ell^2(mu)$ 中 $T$ 的不动向量几乎处处为常数；对任意可测集 $A, B$，
  $ frac(1, n) sum_(k=0)^(n-1) abs( mu(T^(-k)(A) inter B) - frac(mu(A) mu(B), mu(X)) ) -> 0 $；
  任意两个正测度可测集在某个正步迭代下相交。
]

#proof[
  对示性函数应用逐点遍历定理与极大不等式，再由简单函数逼近；反向推论由不变集的指示函数立即得到。
]

强混合蕴含弱混合，弱混合蕴含遍历；弱混合又等价于乘积变换 $T times T$ 遍历。强混合在保测半共轭与直积下封闭，单侧 Bernoulli 移位是其典型例子。

最后考虑非相对论多体库仑体系。库仑核可写成重叠球示性函数的正叠加：当 $x != y$ 时
$ frac(1, norm(x - y)) = frac(1, pi) integral_0^infinity frac(dif r, r^5) integral_(bb(R)^3) bold(1)_(B_r(z))(x) bold(1)_(B_r(z))(y) dif z $，
在 $x = y$ 处两边同为无穷。半经典 Thomas–Fermi 常数为 $C_d^"TF" = 4 pi frac(d, d+2) Gamma(1 + d/2)^(2/d)$，它来自相空间单位球积分的精确求值与尺度优化，。

多体波函数取自位置与自旋乘积空间上的反对称闭子空间。多电子库仑算子的核心由光滑紧支撑反对称函数组成，它有下界 $-2 Z^2 N$，其 Friedrichs 扩张给出自伴的原子 Hamiltonian。对正迹类单体密度矩阵 $gamma$，单体密度 $rho_gamma(x) = sum_n lambda_n abs(phi_n(x))^2$ 与谱分解的选取无关，其积分为 $gamma$ 的迹范数，而动能由动量空间密度给出：$"Tr"(-Delta gamma) = integral norm(p)^2 rho_(hat(gamma))(p) dif p$。

Hoffmann–Ostenhof 不等式断言
$ integral_(bb(R)^3) norm(nabla sqrt(rho_gamma))^2 dif x <= "Tr"(-Delta gamma) $，
且当 $gamma$ 是到非负实函数上的秩一投影时取等。Hartree–Fock 泛函与 Müller 泛函在粒子数不超过 $N$ 的可容许密度矩阵类上都有统一下界 $-(4 Z^2 + 2) N$。氢原子的 Thomas–Fermi 基态能量严格为负。

#theorem[中性原子基态能量的三阶渐近][
  固定自旋重数 $q >= 1$，设 $E_"Q"(q, Z)$、$E_"HF"(q, Z)$ 与 $E_"M"(q, Z)$ 分别为量子、Hartree–Fock 与 Müller 的中性原子基态能量。则当 $Z -> infinity$ 时
  $ E_"Q"(q, Z) = E_"FS"(q, Z) + o(Z^(5/3)) $，其中
  $ E_"FS"(q, Z) = (q/2)^(2/3) e_"TF" Z^(7/3) + frac(q, 4) Z^2 - frac(9 + q, 11) (q/2)^(1/3) c_"S" Z^(5/3) $；
  并且这三个基态能量两两相差 $o(Z^(5/3))$。
]

#proof[
  下界来自 Fefferman–Seco 的三阶渐近估计，上界来自变分原理与 Hardy 型估计；Müller 泛函对 Hartree–Fock 泛函的夹逼给出后一结论。
]

当 $q = 2$ 时回到 $e_"TF" Z^(7/3) + frac(1, 2) Z^2 - c_"S" Z^(5/3)$；$Z = 0$ 时两端取等，参数为正这一条件是尖锐的。

== 线性正则变换与利普希茨延拓

设 $A = mat(delim: "(", a, b; c, d) in "SL"(2, bb(R))$。三个基本因子是下三角剪切 $Q(kappa) = mat(delim: "(", 1, 0; kappa, 1)$、正对角伸缩 $S(s) = mat(delim: "(", s, 0; 0, s^(-1))$（$s > 0$）与平面旋转 $R(theta)$。剪切构成单参数子群，$Q(kappa_1 + kappa_2) = Q(kappa_1) Q(kappa_2)$，$Q(kappa)^(-1) = Q(-kappa)$；$S(s)$ 是参数为 $2 op("log") s$ 的双曲膨胀；转角为 $pi/2$ 的旋转是傅里叶矩阵，其平方为 $-1$。由第一行可读出规范参数 $s = sqrt(a^2 + b^2)$、$eta = op("log") s$、$kappa = (a c + b d)/(a^2 + b^2)$ 与 $theta = op("arg")(a + i b) in (-pi, pi]$。

#theorem[剪切–伸缩–旋转分解][
每个 $A in "SL"(2, bb(R))$ 可写成 $A = Q(kappa) S(s) R(theta)$，参数由上述公式给出；当两个转角都取在 $(-pi, pi]$ 内时，这样的三元组唯一确定。
]
#proof[逐项比较 $Q(kappa) S(s) R(theta)$ 与 $A$ 的矩阵元：第一行给出 $s$ 与 $theta$，第二行给出 $kappa$。参数化 $(kappa, eta, theta) mapsto Q(kappa) S(e^eta) R(theta)$ 光滑且满射，参数相等的判别归结为 $R(theta_1) = R(theta_2)$。]

当 $b != 0$ 时，一维线性正则变换的核为
$ K_A(x,u) = (2 pi abs(b))^(-1/2) e^(i (a x^2 - 2 x u + d u^2)/(2b)) $，
其模为常数 $(2 pi abs(b))^(-1/2)$；当 $b = 0$ 时，变换退化为归一化伸缩与二次啁啾乘法的复合。

#theorem[一维线性正则变换][
对每个 $A in "SL"(2, bb(R))$，算子 $cal(L)_A f(u) = integral f(x) K_A(x,u) dif x$ 是 Schwartz 空间 $cal(S)(bb(R), bb(C))$ 上的连续线性同构，并唯一地延拓为 $L^2(bb(R))$ 上的酉算子。在 $b != 0$ 时该延拓的逆为 $cal(L)_(A^(-1))$；在 $b = 0$ 且 $d < 0$ 时主值平方根带来一个负号，即 $cal(L)_(A^(-1)) cal(L)_A f = -f$。
]
#proof[把算子分解为啁啾乘法、$L^2$ 归一化伸缩与酉傅里叶变换的复合，各步都是酉的；Schwartz 空间在 $L^2$ 中稠密，故延拓唯一。]


偏移变换再引入仿射参数 $(p,q)$：$K_(A,p,q)(t,w) = e^(i q w) K_A(t, w - p)$，于是 $cal(L)_(A,p,q) = M_q T_p cal(L)_A$，其中 $T_p f(w) = f(w - p)$，$M_q f(w) = e^(i q w) f(w)$；零偏移时它退化为 $cal(L)_A$。

#theorem[偏移变换的 Plancherel–Parseval 恒等式][
设 $b != 0$，$f, g in L^1(bb(R)) inter L^2(bb(R))$，则 $cal(L)_(A,p,q) f in L^2(bb(R))$，且
$ integral norm(cal(L)_(A,p,q) f(w))^2 dif w = integral norm(f(t))^2 dif t $，
$ integral overline(cal(L)_(A,p,q) f(w)) cal(L)_(A,p,q) g(w) dif w = integral overline(f(t)) g(t) dif t $。
若 $f$ 及其变换都可积，则反演公式 $integral cal(L)_(A,p,q) f(w) overline(K_(A,p,q)(t,w)) dif w = f(t)$ 几乎处处成立，$f$ 连续时逐点成立。
]


记 $bb(H)$ 为实四元数代数，$i$、$j$ 为其两个虚单位。对非对角元 $b_1, b_2$ 均非零的 $M_1, M_2 in "SL"(2, bb(R))$，双边四元数线性正则变换为
$ cal(Q)_(M_1,M_2) f(w) = integral_(bb(R)^2) K_(M_1)^i (x_1, w_1) f(x) K_(M_2)^j (x_2, w_2) dif x $。它可分解为啁啾算子与四元数傅里叶变换的复合，在 $L^1 inter L^2$ 上满足 Plancherel 恒等式与几乎处处反演，并延拓为 $L^2(bb(R)^2, bb(H))$ 上的实线性等距同构。

#theorem[方向型不确定性原理][
设 $f in cal(S)(bb(R)^2, bb(H))$，$s in lr(\{1, 2\})$ 为方向指标，$B_s$ 为 $M_s$ 的非对角元。则
$ (abs(B_s)/2) integral norm(f(x))^2 dif x <= sqrt(integral x_s^2 norm(f(x))^2 dif x) sqrt(integral w_s^2 norm(cal(Q)_(M_1,M_2) f(w))^2 dif w) $。
]


转向利普希茨延拓。在有限维实内积空间 $E$ 中，凸多面体是有限点集的凸包，有界多面体是有界的有限个闭仿射半空间之交，紧多面体集是有限个凸多面体之并；闭单纯形是非空仿射无关有限点集的凸包，其面由顶点子集张成，满维指内部非空。Minkowski–Weyl 定理断言有界多面体与凸多面体是同一类集合；每个凸多面体是有限个闭单纯形之并，闭单纯形满维当且仅当其顶点数为 $op("dim") E + 1$。对 $T$ 的有限单纯剖分，若 $op("dim") E >= 2$、$T = overline(op("int") T)$ 且内部连通，则任意两个满维单纯形可由一列满维单纯形相连，相邻两者交于一个余维一的面。

在伪度量空间的有限子集 $S$ 上，多尺度球平均按半径 $r in [a,b]$ 上闭球 $overline(B)(x,r) inter S$ 的计数对 $S$ 中的点加权平均 $f$；当 $f$ 在半径 $b$ 的球上与某向量相距不超过常数时，平均值与该向量的偏差受此常数控制，而两个中心处的平均值之差由半径 $a - d(x,y)$ 与 $b + d(x,y)$ 处球内点数之比的对数控制。粘合引理说明：两两不交的开集上各自在闭包上 $L$-利普希茨的映射，与并集之外的一个全局 $L$-利普希茨映射，可以拼成全局 $L$-利普希茨映射；局部利普希茨与边界利普希茨的条件同样足以粘合。实值情形里，与锥从上、从下的比较刻画了绝对极小利普希茨延拓，从而任意实赋范空间上任意利普希茨实值函数都存在绝对极小利普希茨延拓；值域为实 Hilbert 空间时，任意子集上的利普希茨映射都可保半范数地延拓到全空间。

#definition[有限基数延拓常数][
设 $M$ 为扩张伪度量空间，$X$ 为实赋范阿贝尔群，$k$ 为自然数。令 $e_k(M, X)$ 为所有 $lambda > 0$ 的下确界，使得对每个基数不超过 $k$ 的有限子集 $S subset M$ 及每个有限利普希茨映射 $f: S -> X$，存在 $g: M -> X$ 在 $S$ 上等于 $f$ 且 $op("Lip")(g) <= lambda op("Lip")(f)$。
]

#theorem[Lee–Naor 定理][
对每个 $k >= 3$、每个扩张伪度量空间 $M$ 与每个实赋范空间 $V$，有
$ e_k(M, V) <= 256 frac(op("log") k, op("log") op("log") k) $。
因此，$M$ 的任意至多 $k$ 个点的子集上的 $c$-利普希茨映射都能延拓到 $M$，其利普希茨常数不超过 $256 c frac(op("log") k, op("log") op("log") k)$。
]
#proof[以球平均核的偏差估计把给定值逐层外推，再用粘合引理控制跨层误差。]

$e_k$ 关于 $k$ 单调且不超过全空间延拓常数，$M$ 本身至多 $k$ 个点时两者相等；$k <= 1$ 或 $X$ 平凡时 $e_k = 0$。McShane–Whitney 给出 $e_k(M, bb(R)) <= 1$，Kirszbraun 定理给出实内积空间到实 Hilbert 空间时 $e_k <= 1$，这两种情形在 $k >= 2$ 时都等于 $1$；但 $e_3(bb(R)^2, ell^2_2) > 1$，故一般赋范值域不能降到 $1$。

== Lipschitz 自由空间与三维 Maxwell 方程的正则性

设 $(M, o)$ 为赋点伪度量空间，$X$ 为实赋范空间。记 $op("Lip")_0(M, X)$ 为在基点处取零值的 Lipschitz 映射 $f : M -> X$ 所成的空间，范数取最优 Lipschitz 常数。求值 $f mapsto f(x)$ 是连续线性的，其算子范数等于 $d(x, o)$；当 $X$ 完备时该空间也完备。

#definition[Lipschitz 自由空间][对 $x in M$，令 $delta(x)$ 为 $op("Lip")_0(M, bb(R))$ 上的求值泛函。$cal(F)(M)$ 是 $lr(\{ delta(x) | x in M \})$ 的线性张成在强对偶空间中的范数闭包。]

映射 $x mapsto delta(x)$ 是等距的，且 $delta(o) = 0$。对 $p != q$ 令 $m(p, q) = (delta(p) - delta(q)) / d(p, q)$，称为基本分子；在度量空间中 $norm(m(p, q)) = 1$，而 $cal(F)(M)$ 的闭单位球等于基本分子与零元之集的凸包的范数闭包。更换基点只给出一个线性等距同构，含基点的子集诱导线性等距嵌入 $cal(F)(s) arrow.r.hook cal(F)(M)$。等距群作用在 $cal(F)(M)$ 与 $op("Lip")_0(M, X)$ 上诱导满射线性等距，二者由对偶对应相互缠绕，并把 $delta$-几乎不变性翻译成 $norm(g dot f - f) <= delta$。

#theorem[泛线性化][设 $X$ 为实 Banach 空间。每个 $f in op("Lip")_0(M, X)$ 唯一地延拓为连续线性算子 $T_f : cal(F)(M) -> X$，满足 $T_f(delta(x)) = f(x)$ 且 $norm(T_f) = norm(f)$。因此 $f mapsto T_f$ 给出线性等距同构 $op("Lip")_0(M, X) tilde.eq cal(L)(cal(F)(M), X)$，特别地 $cal(F)(M)^*$ 线性等距同构于 $op("Lip")_0(M, bb(R))$。]

#proof[先在 Dirac 泛函的有限线性组合上定义 $T_f$，由 $norm(f(x) - f(y)) <= norm(f) d(x, y)$ 得到范数不超过 $norm(f)$ 的算子，再用稠密性延拓；反向不等式由在 Dirac 泛函上取值得到。]

称 $f : M -> X$ 为 Lipschitz 紧的，如果差商集合 $lr(\{ (f(x) - f(y)) / d(x, y) | x != y \})$ 的闭包在 $X$ 中紧。该性质对平移、限制到子集、与连续线性算子复合及逐点加法封闭。

#theorem[Lipschitz 紧映射的线性化][设 $X$ 为实 Banach 空间。$f in op("Lip")_0(M, X)$ 是 Lipschitz 紧的，当且仅当 $T_f : cal(F)(M) -> X$ 是紧算子。]

#proof[差商集合正是 $T_f$ 在基本分子上的像，而闭单位球是这些分子的凸包的闭包，故像集的相对紧性在两边相互传递。]

例如离散度量空间 $bb(N)$ 上把 $n + 1$ 送到 $e_(n+1)$ 的映射是 $1$-Lipschitz 的，却不是 Lipschitz 紧的，因为其差商含有 $1$-分离序列。

#theorem[长度空间与 Daugavet 性质][若 $M$ 为度量长度空间，则对任意基点，$cal(F)(M)$ 具有 Daugavet 性质。]

#proof[长度空间中任意两点都可用折线以任意小的误差逼近，据此可在单位球的任一切片中把范数推到二。]

与之相关，性质 $(Z)$ 要求对相异的 $x, y$ 与 $epsilon > 0$ 存在异于二者的 $z$ 使 $d(x, z) + d(z, y) <= d(x, y) + epsilon min(d(x, z), d(z, y))$。长度空间满足 $(Z)$，完备度量空间满足 $(Z)$ 则为长度空间；若 $cal(F)(M)$ 具有局部直径二性质，则 $M$ 满足 $(Z)$。反之，非平凡可分度量空间的自由空间既无可达的局部直径二性质，也无完美 Daugavet 性质。

在三维 Maxwell 方程一侧，$bb(R)^3$ 复化为 $bb(C)^3$，其上按经典方式定义叉积、梯度、散度与旋度，并满足 $nabla times (nabla psi) = 0$ 与 $op("div")(nabla times Phi) = 0$。多重指标弱导数由对 $C_c^infinity(Omega)$ 检验函数的分部积分定义，几乎处处唯一且与经典导数一致；由此得到弱旋度 $nabla times u = w$、带权弱散度 $op("div")(epsilon u) = g$ 以及 $H^m(Omega)$ 的 Sobolev 喷流范数。相应的旋度图与散度图在 $L^2$ 乘积空间中闭，因而是 Hilbert 空间。

区域边界由局部图卡描述：一致 $C^(k, gamma)$ 边界必为一致 Lipschitz 边界，开球是有界 Lipschitz 区域，其边界曲面测度是限制在 $partial Omega$ 上的二维 Hausdorff 测度。Gauss–Green 定理在球上由极坐标得到，在有界 $C^2$ 区域上由外法向的整体 $C^1$ 延拓得到，且此时曲面测度与外法向由区域唯一确定。分布意义下的切向迹 $u times nu$ 与带权法向迹由对光滑检验场的 Gauss–Green 公式定义；$upright("H")_0(op("curl"), Omega)$ 中的场具有零切向迹，其弱旋度具有零散度与零法向迹。边界 Slobodeckij 空间 $H^s(partial Omega)$ 由差商半范数定义，$upright("H")^(3/2)(partial Omega)$ 由到区域内的连续 $H^2$ 提升的商范数定义。

#theorem[旋度–带权散度图空间上的紧性][设 $Omega subset bb(R)^3$ 有界，$epsilon in L^infinity(Omega)$ 为实值函数。则由满足 $nabla times u = w$、$op("div")(epsilon u) = g$ 且具有齐次切向边界条件的 $(u, w, g)$ 构成的闭 Hilbert 图空间 $upright("X")_N(Omega, epsilon)$，其场投影 $(u, w, g) mapsto u$ 是紧算子。]

当 $epsilon$ 恒为零或区域无界（如上半空间）时，该投影不再紧。界面腔体、分片常数材料参数与局部界面分割给出分片 $C^(0,1)$ 的矩阵场；Lipschitz 函数的 Rademacher 弱导数给出乘子 Leibniz 法则与 $upright("H")^1$ 上的矩阵乘子界。

#theorem[有界凸区域上的全局 $H^2$ 提升][设 $Omega subset bb(R)^3$ 为有界开凸集，$kappa > 0$。则存在只依赖于 $Omega$ 与 $kappa$ 的常数 $C$，使得 $-op("div")(kappa nabla u) = f$ 的每个弱解 $u in H_0^1(Omega)$ 属于 $H^2(Omega)$，且其 $H^2$ 范数被 $norm(f)_(L^2(Omega)) + norm(u)_(L^2(Omega))$ 的 $C$ 倍控制。]

#proof[先对光滑严格凸的子水平集建立 Bochner–Reilly 型不等式，再用 Minkowski 规范的光滑化构造有界开凸区域的单调内竭，取极限并控制常数。]

对一致 $C^(1,1)$ 区域，同样的结论由图卡拉回系数与半空间上的定量估计得到；边界消失的 $W^(2,2)$ 函数可由 $C^3$ 且属于 $H_0^1$ 的函数按 $W^(2,2)$ 范数逼近。

== 低维紧凸族的 Lipschitz 选择与紧量子群的 Haar 理论

设 $X$ 为实赋范向量空间，$M$ 为扩张伪度量空间。对自然数 $m$，记 $cal(K)_m(X)$ 为 $X$ 中所有非空紧凸子集 $K$ 所成的族，其中 $K$ 的仿射包的方向空间的实维数不超过 $m$。零维成员恰为单点集，一维成员恰为闭线段；若 $X$ 有限维且维数不超过 $m$，则一切非空紧凸集都属于 $cal(K)_m(X)$。有限性指数 $ell(m, X) = min(m+1, "dim"_(bb(R)) X)$ 与有限性数 $N(m, X) = 2^(ell(m, X))$ 分别控制平衡加细的深度与有限性原理所需的点数。

#definition[平衡加细与核][设 $F$ 为从 $M$ 到 $X$ 的子集族的映射，$lambda > 0$。对每个 $x in M$ 令
$ cal(B)_l a m b d a b d a(F)(x) = inter.big_(z in M) (F(z) + overline(B)(0, lambda d(x, z))) $，
其中 $overline(B)(0, r)$ 为闭球。若对一切 $x in M$ 有 $G(x) subset.eq F(x)$ 与 $G(x) in cal(K)_m(X)$，且对一切 $x, y in M$ 有 $d_H(G(x), G(y)) <= gamma d(x, y)$，则称 $G$ 为 $F$ 的 $gamma$-核。]

每个 $lambda$-Lipschitz 选择都取值于 $cal(B)_l a m b d a b d a(F)$，所以 $cal(B)_l a m b d a b d a$ 的不动点恰好是 $lambda$-Hausdorff-Lipschitz 映射，而 $G$ 是 $gamma$-核当且仅当 $cal(B)_gamma(G) = G$。沿参数序列反复加细所得的映射在逐点非空且再加一步不再变化时即为核。两个猜想彼此等价；$m = 0$ 时二者无条件成立，此时两点上的 $1$-Lipschitz 选择已给出全局的 $1$-Lipschitz 选择。

#theorem[有限性原理][设 $F$ 的值均在 $cal(K)_m(X)$ 中。若 $F$ 在每个基数不超过 $N(m, X)$ 的有限集上都容许 $1$-Lipschitz 选择，则存在依赖于 $M$、$X$ 与 $m$ 的常数 $gamma > 0$，使 $F$ 有全局的 $gamma$-Lipschitz 选择。]

#proof[反复作平衡加细，深度取为有限性指数；有限选择条件保证每一步逐点非空，于是加细稳定为一个核，再对核取选择子即得所需映射。]

该原理是尖锐的：$N(1, bb(R)^2) = 4$ 不能换成 3，即使限制在四个点的伪度量空间上也不存在一致的常数。

#theorem[Steiner 型选择子][在任意实赋范空间中，$cal(K)_1(X)$ 上的线段中点选择子关于 Hausdorff 距离是 $1$-Lipschitz 的。在 $d$ 维欧氏空间中，由单位球面上支撑函数的积分给出的 Steiner 点属于 $K$，且关于 Hausdorff 距离是 $d$-Lipschitz 的。于是维数不超过 $d$ 的有限维实赋范空间上存在常数 $max(d^3, 1)$ 的选择子，而在维数不超过 2 的实内积空间中常数可取 2。]

#proof[中点选择子与线段端点的次序无关，其 Lipschitz 性归结为赋范空间中点的不等式；Steiner 点的常数来自支撑函数之差在球面上的积分估计。有限维情形通过 Auerbach 基同构搬到欧氏空间。]

记 $e(M, X)$ 为 $X$ 相对于 $M$ 的 Lipschitz 延拓常数，即把任意子集上具有有限 Lipschitz 半范数的映射延拓到全空间所需放大因子的下确界。

#theorem[延拓常数的界][恒有 $e(M, bb(R)) = 1$，只要 $M$ 含两个距离有限且为正的点。实内积空间的子集到实 Hilbert 空间的延拓常数不超过 1，在非平凡情形等于 1。有限维实赋范空间满足 $e(M, X) <= sqrt("dim"_(bb(R)) X)$；维数不超过 2 时有 $e(M, X) <= 4/3$，且此界可达。]

#proof[实直线与坐标空间的情形由 McShane–Whitney 的上确界构造给出，Hilbert 空间的情形是 Kirszbraun 定理；一般有限维情形由投影常数控制，二维的界则由 Chalmers–Lewicki–Rieffel 的构造得到。]

现在转向代数紧量子群。设 $A$ 为复 Hopf $*$-代数，$Delta$、$S$、$epsilon$ 分别为余乘、对极与余单位。线性泛函 $h$ 称为左不变积分，若对一切 $a in A$ 有 $(id times.o h) Delta(a) = h(a) 1$；右不变积分类似地定义。Haar 态是满足 $phi(1) = 1$ 的代数正泛函，其底层线性映射为双侧不变积分。

#theorem[Haar 态的存在性与唯一性][设 $h_L$、$h_R$ 分别为复 Hopf $*$-代数 $A$ 上的左、右不变积分，则对一切 $a in A$ 有 $h_R(1) h_L(a) = h_L(1) h_R(a)$。因此归一化的右不变积分自动双侧不变，Haar 态若存在则唯一。若 $A$ 为有限维复 $C^*$-Hopf 代数，则存在唯一的双侧不变态 $pi$，它是忠实的；并且对 Haar 态而言，$pi$ 为迹、$S^2 = id$ 与 $S(a^*) = S(a)^*$ 三者彼此等价。]

#proof[卷积刚性由余乘的余结合性直接推出。有限维情形的存在性归结为忠实态的 Markov 切片 $T_omega$ 的遍历核定理，其不动点空间为 $bb(C) 1$；迹性与对极的对合性则由 Haar 态在卷积下的不变性互相转换。]

群代数 $bb(C)[G]$ 上取单位元系数的泛函是迹 Haar 态，其对极对合；函数代数 $C(G)$ 上的 Haar 态是群上的平均。Sweedler 的四维 Hopf 代数则满足 $S(S(x)) = -x$，且无归一化右不变积分。

#theorem[幂等态与群状投影][设 $A$ 为有限维复 $C^*$-Hopf 代数。非零 $*$-投影 $p$ 称为群状投影，若 $Delta(p)(1 times.o p) = p times.o p$。对应 $phi |-> p_phi$ 与 $p |-> pi(p)^(-1) pi(a p)$ 给出幂等态与群状投影之间的双射；$p$ 位于中心当且仅当相应的态双侧不变。任一状态的卷积幂的 Cesàro 平均收敛到一个幂等态。]

每个泛函唯一地写作 $phi(a) = pi(a f_phi)$，正性对应 $f_phi >= 0$，且全变差满足 $norm(phi)_("TV") = norm(f_phi)_1 / 2$。代数 $A$ 作为余代数线性约化，是各不可约余模的矩阵系数空间的内直和，故 $sum_alpha d_alpha^2 = "dim"_(bb(C)) A$；矩阵系数满足 Schur 正交关系。Fourier 变换把卷积变为矩阵乘法，并给出 Plancherel 公式。

分析一侧的工具是完备 Hilbert 张量积 $hat(E times.o F)$，即 $E times.o F$ 关于 $ell^2$ 范数的完备化；纯张量在其中稠密，故连续线性映射由纯张量上的值唯一确定，伴随满足 $(S hat(times.o) T)^* = S^* hat(times.o) T^*$。对 $sigma$-有限测度 $mu$、$nu$，有典范的 Fubini 酉算子 $L^2(mu) hat(times.o) L^2(nu) equiv L^2(mu times.o nu)$，它把纯张量送到逐点乘积。向量泛函切片 $(omega_(xi, eta) times.o id)(T)$ 满足范数界 $norm((omega_(xi, eta) times.o id)(T)) <= norm(T) norm(xi) norm(eta)$，而全体切片分离有界算子。

== 局部凸空间：有界圆盘、桶空间与 Mackey 拓扑

设 $E$ 为实局部凸拓扑向量空间。称 $B subset E$ 为有界圆盘，若 $0 in B$，且 $B$ 平衡、凸并按 von Neumann 意义有界；闭者称为闭有界圆盘。以 $B$ 的 Minkowski 泛函为范数，其线性张成空间 $E_B$ 成为赋范空间，包含映射 $E_B -> E$ 连续。若 $B$ 与 $D$ 为有界圆盘且 $T(B) subset.eq c D$，则线性映射 $T$ 限制为 $E_B -> E_D$ 的连续线性算子，范数不超过 $c$。

#definition[Banach 圆盘与便利空间][若 $E_B$ 完备，则称 $B$ 为 Banach 圆盘。若 $E$ 的每个闭有界圆盘都是 Banach 圆盘，则称 $E$ 为便利空间。]

有界性对凸包运算封闭：von Neumann 有界集的平衡包、实凸包与闭绝对凸包仍有界，Hausdorff 局部凸空间中的每个有界集都含于某个闭有界圆盘。

#theorem[Kriegl–Michor 刻画][设 $E$ 为 Hausdorff 局部凸实拓扑向量空间。则 $E$ 为便利空间当且仅当 $E$ 局部完备，即每个趋于零的序列之值域的闭绝对凸包为紧集；特别地，赋范空间为便利空间当且仅当它完备。]

#proof[把闭有界圆盘张成空间中的 Cauchy 网与 $E$ 中趋于零的序列互相转化，两者都归结为闭绝对凸包的紧性；赋范情形取单位球即可。]

以下设 $bb(K) in {bb(R), bb(C)}$，$E$ 为其上的拓扑向量空间。闭、实吸收且绝对凸的集合称为桶；吸收每个 von Neumann 有界集的集合称为有界吸收集；把每个有界集映为上有界集的半范数称为有界吸收半范数。

#definition[桶空间与有界型空间][若 $E$ 的每个桶都是零邻域，则称 $E$ 为桶空间；若 $E$ 上每个有界吸收半范数都连续，则称 $E$ 为有界型空间。]

桶的 Minkowski 泛函下半连续，且其单位水平集恰为桶本身；反之，下半连续半范数的闭球是桶。第一可数空间总为有界型空间，桶空间与有界型空间对局部凸归纳极限封闭。

#theorem[桶空间与有界性的对偶刻画][设 $E$ 为 $bb(K)$ 上的局部凸空间。则 $E$ 为桶空间当且仅当每个逐点有界的 $H subset E'$ 等度连续，也即 $H$ 含于某个桶的极集。此外，$S subset E$ 按 von Neumann 意义有界当且仅当它在每个连续线性泛函下一致有界，故有界性在原拓扑与弱拓扑之间不变。]

#proof[由 Hahn–Banach 分离，桶的极集与逐点有界集互为对应，再用桶的 Minkowski 泛函把等度连续性化为零邻域条件。]

现设 $E$ 与 $F$ 由双线性型 $B$ 配对。$F$ 的子集 $K$ 称为 Mackey 圆盘，若它含零、平衡、凸且在弱拓扑 $sigma(F, E; B)$ 下紧；此时 $p_K(x) = sup_(y in K) norm(B(x, y))$ 是 $E$ 上的半范数。由全体 Mackey 圆盘生成的拓扑记作 $mu(E, F; B)$，它强于弱拓扑。

#theorem[Mackey–Arens 定理][$E$ 上的局部凸向量拓扑 $tau$ 的连续对偶恰为 $lr(\{ x |-> B(x, y) | y in F \})$，当且仅当 $sigma(E, F; B) subset.eq tau subset.eq mu(E, F; B)$。]

#proof[若 $tau$ 的对偶由 $F$ 给出，则 Mackey 圆盘上的极集由代数双极定理表示出全部连续泛函，从而 $tau$ 不强于 $mu$；反向则由弱拓扑与 Mackey 拓扑具有同一连续对偶得出。]

于是任意两个与 $B$ 相容的拓扑在实凸集上给出相同的闭包，而 $mu(E, F; B)$ 的连续对偶仍为 $F$。作为特例，强对偶 $X^*$ 上的 Mackey 拓扑 $mu(X^*, X^(**))$ 与算子范数拓扑一致，对强双对偶的真子模则严格更粗。

完备化方面，连续半范数唯一延拓到分离一致完备化，可数生成半范数族的完备化是 Fréchet 空间。完备、Hausdorff、第一可数且由半范数族生成拓扑的拓扑向量空间称为 Fréchet 空间；它完备可度量，是 Baire 空间，也是桶空间，并具有单调的生成半范数序列。对单个半范数 $p$，商空间 $E \/ op("ker") p$ 稠密等距地嵌入局部 Banach 完备化 $E_(p)$，满足 $norm(f(x)) <= C p(x)$ 的线性映射唯一延拓到 $E_(p)$。

#theorem[Fréchet 空间的同态—转置对偶][设 $u : E -> F$ 为 Fréchet 空间之间的连续线性映射。则 $u$ 是单射拓扑同态（即连续且开到其像）当且仅当其对偶转置 $psi |-> psi compose u$ 满射，也当且仅当 $u$ 单射且值域闭。]

#proof[单射拓扑同态的转置满射由 Hahn–Banach 延拓给出；反之，转置满射蕴含值域闭，再由 Fréchet 空间的开映射定理得到嵌入。]

分离理论给出相应的支撑结果：局部凸空间中每个非空闭凸锥都是包含它的闭齐次半空间的交，尖锥的双极锥等于其弱闭包；局部紧的尖闭凸锥有只交于顶点的支撑超平面。实 Banach 空间中闭凸集的支撑点在其边界中稠密，有限维时支撑点集恰为边界。

这些结论的假设都不可省：$ell^2$ 赋弱拓扑不是桶空间；$c_(00)$ 上的算子 $T_n x = n x_n$ 渐近等度连续而不等度连续；$bb(R)^2$ 的非负象限不能由单个连续线性泛函表示；$ell^1 -> ell^2$ 的自然包含是绝对可和的，而 $ell^2$ 上的恒等映射不是。

== 局部凸空间的对偶、混合拓扑与核性

设 $bb(K)$ 为实数域或复数域，$E$ 为其上的 Hausdorff 局部凸空间，其拓扑由一族连续半范数生成。记 $E'$ 为连续对偶，$sigma(E, E')$ 为弱拓扑，$beta(E', E)$ 为强对偶拓扑。

#definition[Saks 空间与混合拓扑][
设 $X$ 为 $bb(K)$ 上的 Banach 空间，范数记为 $norm(x)$，$tau$ 为 $X$ 上粗于范数拓扑的 Hausdorff 局部凸拓扑，且闭单位球是 $tau$-闭的，则称 $(X, norm(x), tau)$ 为 Saks 空间。等价地，$tau$ 由非空有向的半范数族 $Gamma$ 生成，其中每个 $p in Gamma$ 满足 $p(x) <= norm(x)$，并且 $norm(x) = sup_(p in Gamma) p(x)$。Wiweger 混合拓扑由所有满足下述条件的半范数 $q$ 生成：对任意 $epsilon > 0$，存在 $tau$-连续半范数 $p$，使 $q(x) <= p(x) + epsilon norm(x)$。
]

#theorem[Wiweger 定理][
在 Saks 空间上，混合拓扑与 $tau$ 在范数有界集上一致，且混合拓扑是具有这一性质的加法群拓扑中最细者。半范数 $q$ 对混合拓扑连续，当且仅当它在闭单位球上的限制在 $0$ 处对 $tau$ 连续；混合拓扑的 von Neumann 有界集恰为范数有界集；序列在混合拓扑中收敛，当且仅当它范数有界并在 $tau$ 中收敛。
]
#proof[
混合拓扑在 $0$ 处的邻域基由二进邻域给出，其构造保证在有界集上与 $tau$ 的邻域互相包含；最细性则由任何在有界集上与 $tau$ 一致的加法群拓扑都必须连续化上述半范数得到。
]

由可数上确界半范数 $sup_n a_n p_n(x)$（$0 <= a_n <= 1$，$a_n -> 0$）生成的次混合拓扑满足 $tau subset gamma_s subset gamma$；当闭单位球在 $tau$ 中紧时二者重合。混合空间完备当且仅当闭单位球在 $tau$ 中完备。在强算子拓扑与紧空间上 Radon 测度构成的 Saks 空间中，次混合拓扑与混合拓扑重合。

#theorem[任意乘积的连续对偶][
设 $T$ 为任意指标集。乘积空间 $bb(R)^T$ 的每个连续线性泛函都是有限个坐标泛函的线性组合，故其连续对偶线性同构于有限支撑实数族构成的空间。更一般地，对任意一族拓扑向量空间 $(E_t)_(t in T)$，乘积的连续对偶线性同构于各因子连续对偶的代数直和。
]
#proof[
连续泛函在某个基本邻域上有界，而基本邻域只限制有限个坐标，于是泛函在其余坐标上恒为零；反向构造只需验证有限和的连续性。相应地，不存在连续泛函在每个标准基向量上取值 $1$。
]

乘积约束映射 $x |-> (H x, (g_t x)_(t in T))$ 的 Fréchet 可微性及其法锥条件均按坐标分量刻画，由此得到无穷多个约束的乘子刻画。

#definition[Schwartz 空间与核空间][
设 $E$ 为 Hausdorff 局部凸空间。对连续半范数 $p$，记 $E_p$ 为相应的局部 Banach 完备化。称 $E$ 为 Schwartz 空间，若对每个连续半范数 $p$ 存在连续半范数 $q$，使链接映射 $E_q -> E_p$ 为紧算子；称 $E$ 为核空间，若这些链接映射可取为核算子。
]

#theorem[核空间的结构性质][
每个核空间都是 Schwartz 空间，且其每个连续半范数都被某个连续 Hilbert 半范数控制。赋范的 Schwartz 空间必为有限维空间；完备的 Schwartz 空间，特别地每个核 Fréchet 空间，是 Montel 空间，即闭的 von Neumann 有界集都是紧集。
]
#proof[
在局部完备化之间逐级分解链接映射，可将紧性提升为核算子，并得到 Hilbert 半范数的控制；Montel 性质则由链接映射的紧性与有界集在各局部完备化中的相对紧性推出。
]

若 $E$ 为核 Fréchet 空间而 $F$ 为 Fréchet 空间，则二者完备射影张量积的每个 von Neumann 有界集都来自某个单步的局部 Banach 完备化；联合连续的双线性映射唯一地延拓到该完备化上。

#theorem[自反性的刻画][
Hausdorff 局部凸空间 $E$ 是半自反的，当且仅当每个 von Neumann 有界集在弱拓扑 $sigma(E, E')$ 中的闭包是紧的；$E$ 自反当且仅当它半自反且为桶空间。
]
#proof[
由 Bourbaki–Alaoglu 紧性与 Banach–Steinhaus 定理，对偶上的弱有界性与等度连续性相互对应，从而半自反性化为有界集的弱紧性；半自反空间的强对偶是桶空间，于是得到第二个刻画。
]

Hilbert 空间、有限维空间以及 $ell^p$（$1 < p < infinity$）都是自反的；$ell^1$ 与 $c_0$ 是桶空间但不是半自反的，而带弱拓扑的 $ell^2$ 半自反却不自反。赋范空间的弱拓扑总是 angelic 的：相对可数紧集必相对紧，相对紧、相对可数紧与相对序列紧三者等价；可分赋范空间的弱星对偶亦然，但 $ell^infinity$ 的弱星对偶不是 angelic 的。

== 自由局部凸空间、Alexiewicz 范数与 Asplund 空间

设 $eta$ 为实直线上的有限支撑函数，以下称为有限脉冲分布。固定阻尼参数 $alpha$（非负实数或 $infinity$），令阻尼核 $k_alpha (d) = exp(- alpha d)$，$alpha = infinity$ 时取 $d = 0$ 处的示性函数，并定义因果部分和 $S_alpha (eta, t) = sum_(s in "supp" eta, s <= t) eta(s) k_alpha (t - s)$。

#definition[指数阻尼的 Alexiewicz 范数][
$ norm(eta)_alpha = max_(t in "supp" eta) abs(S_alpha (eta, t)) $，$eta = 0$ 时取 $0$。
]

对一切 $t$ 有逐点界 $abs(S_alpha (eta, t)) <= norm(eta)_alpha$，且最大值可在任何包含支撑的非空有限集上取到；滞后小于最小脉冲间距时范数保持稳定。取所有区间上截断部分和的最大值得到双侧差异范数 $D_alpha (eta)$，它满足 $norm(eta)_alpha <= D_alpha (eta) <= 2 norm(eta)_alpha$。分布 $eta$ 还线性单射地嵌入为符号测度 $sum_t eta(t) delta_t$，其在 $(-infinity, t]$ 上的取值正是 $S_0 (eta, t)$。

下双对角差分矩阵给出了未阻尼单位球的一个刻画，并给出全变差界 $2N - 1$。对整数值分布，带符号前缀截断给出范数恰为 $1$ 的一层，剥离后范数减 $1$，迭代即得单位范数分解。在支撑或给定格点上取部分和平方和的平方根，则得到欧氏型的 leaky 范数。把序列 $u$ 视为整数时刻上的脉冲，即得离散 Alexiewicz 范数 $max_n abs(sum_(k <= n) u_k beta^(n - k))$；把部分和换成阻尼积分原语 $integral_0^t k_alpha (t - s) f(s) dif s$，便得到积分型的 Alexiewicz 范数与差异。

设 $X$ 为拓扑空间。其上有限支撑实值函数构成的向量空间赋予使典范映射 $delta : X -> L(X)$、$x |-> delta_x$ 连续的最细局部凸实拓扑，所得的 $L(X)$ 称为自由局部凸空间。

#theorem[自由局部凸空间的泛性质][
设 $E$ 为实局部凸空间。每个连续映射 $f : X -> E$ 唯一地延拓为连续线性映射 $L(X) -> E$，从而 $C(X, E)$ 与连续线性映射空间 $"Hom"_c (L(X), E)$ 自然同构。
]

映射 $delta$ 单射，其像的线性张成为全空间。若 $X$ 完全正则，则 $delta$ 是拓扑嵌入；若 $X$ 是 Tychonoff 空间，则 $L(X)$ 是 Hausdorff 的且 $delta$ 是闭嵌入。连续映射诱导函子作用，同胚诱导拓扑线性同构，满射诱导满射，而商映射诱导商映射。增广泛函的核 $L_0 (X)$ 是闭超平面，且任取基点有 $L(X) tilde.equiv L_0 (X) times bb(R)$。

对伪度量 $d$，Arens–Eells 半范数在 $L_0 (X)$ 上取所有表示的代价下确界。

#theorem[Kantorovich–Rubinstein 对偶][
$L_0 (X)$ 中元素 $v$ 的 Arens–Eells 半范数等于 $abs(lr(chevron.l f, v chevron.r))$ 在所有 $d$-非扩张函数 $f : X -> bb(R)$ 上的上确界；固定基点时可只取在该点为零的函数。
]

整数 Arens–Eells 半范数与实的一致。$L_0 (X)$ 的拓扑由全体连续伪度量的 Arens–Eells 半范数生成，自由阿贝尔拓扑群 $A(X)$ 典范地拓扑嵌入 $L(X)$，在 Tychonoff 情形下是闭嵌入。空间 $L(X)$ 完备当且仅当 $L_0 (X)$ 完备；离散空间时它总是完备的。典范映射 $L(X) -> L(beta X)$ 有稠密像，在伪紧空间上是拓扑嵌入，故非紧伪紧空间给出不完备的自由局部凸空间。若 $j : Y -> X$ 是嵌入且 $Y$ 上每个连续伪度量可延拓到 $X$，则 $L(Y) -> L(X)$ 与 $A(Y) -> A(X)$ 都是拓扑嵌入；仿紧 Hausdorff 空间的闭子集与 Tychonoff 空间的紧子集满足此条件。此外 $L(X_1 union.sq X_2) tilde.equiv L(X_1) times L(X_2)$。

设 $E, F$ 为实拓扑向量空间。称 $f : E -> F$ 在 $x_0$ 处有有界 Fréchet 导数 $f'$，若对每个有界集 $B$ 与 $F$ 的零邻域 $V$，当 $t -> 0$ 且 $t != 0$ 时，差 $t^(-1) (f(x_0 + t x) - f(x_0)) - f'(x)$ 对 $x in B$ 一致地落入 $V$。这种导数是 Gâteaux 导数，且在 Hausdorff 情形唯一；可微性是局部性质，并沿开满射、界覆盖的连续线性映射下降。

#definition[Asplund 空间][
若 $E$ 上每个非空开凸集上的连续凸函数的有界 Fréchet 可微点集稠密，则称 $E$ 为 Asplund 空间；把有界 Fréchet 可微性换成 Gâteaux 可微性，得到弱 Asplund 空间。
]

Sharp 定理断言每个可分 Baire 实拓扑向量空间都是弱 Asplund 空间。在局部凸空间中，各可微性类可由全局连续凸函数的稠密可微点集刻画；借助渐近半范数，即连续、全局凸、偶且满足 $lambda^(-1) f(lambda x) -> g(x)$ 的函数，弱 Asplund 性质等价于每个渐近半范数在稠密 $G_delta$ 集上 Gâteaux 可微。凸性条件不可去。

#theorem[Namioka–Phelps 定理][
实 Banach 空间是 Asplund 空间，当且仅当它的每个可分子空间的强对偶都可分；此时每个连续半范数在稠密 $G_delta$ 集上 Fréchet 可微。
]

赋范空间上 Fréchet 可微性空间与 Asplund 空间重合，且凸函数的 Fréchet 可微点集自动是 $G_delta$ 集。开映射因子定理保证弱 Asplund 的完全可伪度量空间的开线性商仍为弱 Asplund；任意多个 Asplund Banach 空间的笛卡尔积仍为 Asplund 空间。空间 $ell^1 (bb(N))$ 是弱 Asplund 空间但不是 Asplund 空间。

对 Tychonoff 空间 $X$ 与 $bb(K) = bb(R)$ 或 $bb(C)$，$L(X)$ 典范同构于 $C_p (X, bb(K))$ 的强对偶。称子集 $s subset X$ 函数有界，若每个连续实函数在 $s$ 上有界。$C_p (X, bb(K))$ 总是拟桶式的。

#theorem[Buchwalter–Schmets 定理][
设 $X$ 为 Tychonoff 空间。$C_p (X, bb(K))$ 是桶式空间，当且仅当 $X$ 的每个函数有界子集都是有限集。
]

== 核空间、Köthe 序列空间与局部凸归纳极限

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$。指标集 $J$ 上的 Köthe 矩阵是一族实数 $A = (a_(j k))_(j in J, k in bb(N))$，其元素非负，对每个 $j$ 关于 $k$ 单调不减，并且对每个 $j$ 存在 $k$ 使 $a_(j k) > 0$。指数 $p$ 取自 $lr(\{0\}) union [1, infinity)$。

#definition[Köthe 序列空间][Köthe 序列空间 $lambda_p(A, J)$ 是所有标量族 $x = (x_j)_(j in J)$ 构成的空间，使得 $p = 0$ 时对每个 $k$ 有 $norm(x_j) a_(j k) -> 0$（沿余有限滤子），$p >= 1$ 时对每个 $k$ 级数 $sum_j (norm(x_j) a_(j k))^p$ 收敛。其第 $k$ 个半范数是 $sup_j norm(x_j) a_(j k)$（$p = 0$）或 $lr((sum_j (norm(x_j) a_(j k))^p)^(1/p))$（$p >= 1$）。]

#theorem[Köthe 空间的结构][半范数族 $norm(dot.c)_(A, k)$ 关于 $k$ 单调不减且向上有向，给出 $lambda_p(A, J)$ 的局部凸拓扑。坐标泛函 $x mapsto x_j$ 连续，坐标向量 $e_j$ 满足 $norm(e_j)_(A, k) = a_(j k)$，且每个元素按坐标无条件收敛地展开为 $x = sum_(j in J) x_j e_j$。常值矩阵给出 $lambda_0(A, J) tilde.eq c_0(J)$ 与 $lambda_p(A, J) tilde.eq ell^p(J)$；$J = bb(Z)$ 或 $bb(N)$ 时单位向量族是规范基。]

对双侧权 $w = (w_j)_(j in bb(Z))$，后向移位 $B_w x_j = w_(j+1) x_(j+1)$ 是连续算子，当且仅当对每个 $k$ 存在 $m$，使 $a_(j+1, m) = 0$ 时必有 $a_(j k) = 0$，且比值 $a_(j k) norm(w_(j+1)) / a_(j+1, m)$ 关于 $j$ 一致有界（约定 $0 / 0 = 1$）。前向移位及其可逆性由对称条件刻画，此时 $F_w^(-1) = B_(w')$，$w'_j = w_(j-1)^(-1)$；单侧情形类似。

#theorem[可数局部凸归纳极限][设 $T_n : E_n -> E_(n+1)$ 是局部凸空间之间的连续线性映射。则存在局部凸空间 $L$ 及相容的连续线性映射 $iota_n : E_n -> L$，使线性映射 $g : L -> G$ 连续当且仅当每个 $g compose iota_n$ 连续，并且每个 $x in L$ 来自某个阶段。若每个 $T_n$ 是拓扑嵌入，则 $iota_n$ 也是拓扑嵌入，Hausdorff 性自动成立；若 $T_n$ 是闭嵌入，则 $L$ 的每个 von Neumann 有界集都是某个阶段中有界集的像。]

沿拓扑嵌入的连续半范数可延拓到环境空间，完全空间到 Hausdorff 空间的拓扑线性嵌入必为闭嵌入。在局部凸空间中，集合 von Neumann 有界当且仅当它在每个连续半范数下有界；准完备空间中预紧集的闭绝对凸包紧，而无穷维 Fréchet 空间的弱星对偶准完备却不完备。

称局部凸空间 $E$ 为核空间，若每个连续半范数 $p$ 都被某个连续半范数 $q >= p$ 控制，使由 $q$ 诱导的局部链接映射绝对 $2$-可和。

#theorem[核空间的刻画][对 Hausdorff 的多赋范空间 $E$，以下条件等价：$E$ 为核空间；每个连续半范数被某个连续 Hilbert 半范数控制，而后者的链接映射绝对 $2$-可和；比较映射 $E times.o.big_pi ell^1 -> E times.o.big_epsilon ell^1$ 是同胚。核空间中的恒等算子可在每个紧集上由有限秩算子一致逼近；值域为 Banach 空间的连续线性算子为核算子，当且仅当它可写成 $T x = sum_n a_n f_n(x) y_n$，其中 $(a_n) in ell^1$，而 $(f_n)$ 与 $(y_n)$ 是零序列。相反，$ell^2 times.o.big_pi ell^1 -> ell^2 times.o.big_epsilon ell^1$ 不是同胚。]

核性对任意直积、分离一致完备化以及射影与单射张量积封闭，完备的多赋范核空间是 Montel 空间。

#corollary[核 Fréchet 空间与核定理][核 Fréchet 空间 $E$ 的强对偶 $E'$ 仍为核空间，且 $E$ 与其强双对偶拓扑线性同构。若 $E$ 为核 Fréchet 空间、$F$ 为 Fréchet 空间，则 $E' times.o.big_pi F tilde.eq op("Hom")(E, F)$，而连续线性算子 $E -> F'$ 与 $E times.o.big_pi F$ 上的连续线性泛函一一对应。特别地，$cal(S)(bb(R)^m) -> cal(S)'(bb(R)^n)$ 的连续线性算子与 $cal(S)'(bb(R)^(m+n))$ 的元素一一对应。]

#theorem[向量值全纯函数][设 $E$ 为准完备 Hausdorff 局部凸复空间，$Omega subset bb(C)$ 为开集。取值于 $E$ 的函数在 $Omega$ 上弱全纯（即与每个连续线性泛函复合后全纯）当且仅当它在 $Omega$ 上全纯；此时它连续、任意阶可微，连续线性泛函与各阶导数可交换，且在圆盘上其 Taylor 级数在紧子集上一致收敛。闭区间上连续函数的弱 Riemann 积分存在且唯一，并由连续半范数给出估计。]

一般拓扑向量空间中，方向导数与 Gâteaux 导数的存在性远弱于连续性：平面上抛物线的特征函数在原点沿每个方向的导数为零，却在该点不连续。弱星代数对偶中的可微性可由逐点求值刻画，在有限维定义域上它与标量可微性等价。

== 局部凸空间的开映射定理、严格归纳极限与 Schauder 基

设 $E$ 是 $bb(K)$ 上的拓扑向量空间。绝对凸完备网对每个指标组 $(n_0, dots, n_k)$ 指派绝对凸子集 $C_(n_0, dots, n_k)$，关于指标单调；沿指标序列 $s$ 取出的第 $k$ 股 $W_k (s) = C_(s(0), dots, s(k))$ 递降嵌套，且股中元素组成的级数收敛。若存在正数列 $(lambda_k)$ 使沿含零的股 $lambda_k W_k (s)$ 最终落入 $0$ 的任一邻域，则称该网是严格的。

#definition[网状空间][拓扑向量空间称为网状的，若它承认一个绝对凸完备网；承认严格网时称为严格网状的，此时它也网状。]

#proposition[网状性的永久性][完备的第一可数多赋范空间（特别地 Fréchet 空间与 Banach 空间）是严格网状的。两种网状性对闭线性子空间、连续线性满射的像及可数多个连续线性像的并封闭；可数局部凸归纳极限的各台阶网状时，极限也网状。]

#proof[可数半范数族给出的显式网由半范数球排列而成；闭子空间取交，满射取像，可数并作对角化，严格性均保持。]

另一条途径是 Pták 的 B-完备性。记 $E'$ 为连续对偶，$U^degree$ 为 $0$-邻域 $U$ 的极集。

#definition[近开映射与 Pták 空间][线性映射 $T : E -> F$ 称为近开的，若对每个 $0$-邻域 $U subset E$，闭包 $overline(T(U))$ 在 $T$ 的值域上诱导的迹是值域中的 $0$-邻域；$T$ 满射时即 $overline(T(U))$ 为 $F$ 中的 $0$-邻域。$Q subset E'$ 称为几乎弱\*闭的，若对每个 $U$ 都有 $Q inter U^degree$ 弱\*闭。$E$ 称为 Pták 空间（或 B-完备的），若每个几乎弱\*闭的线性子空间在弱\*拓扑下闭。]

#theorem[Pták 开映射定理][设 $E$ 是局部凸 Pták 空间，$F$ 是 Hausdorff 局部凸空间。则连续、满射且近开的线性映射 $T : E -> F$ 是开映射；若 $F$ 是桶空间，则任何连续线性满射都是开映射。]

#proof[对 $0$-邻域反复取极集与闭包，利用 $0$-邻域的极集弱\*紧这一 Banach–Alaoglu 型定理，以及 Pták 空间中几乎弱\*闭子空间弱\*闭，把近开性提升为开性；从局部凸空间到桶空间的满射自动近开。Pták 性对商封闭。]

#theorem[De Wilde 的开映射与闭图定理][设 $E$ 是网状局部凸空间，$F$ 是 Hausdorff 第一可数 Baire 拓扑向量空间。则每个连续线性满射 $T : E -> F$ 是开映射；每个从第一可数 Baire 空间到 $E$ 的闭图线性映射都连续，对源空间取第一可数 Baire 空间族的终局部凸归纳极限仍成立。]

#proof[沿网的一条股把 $0$-邻域分成可数层，由 Baire 性质得到某层闭包具有非空内部，再由股的嵌套性得开性；闭图情形对图作同样分层。]

满射性还可换成值域的非贫乏性：从网状局部凸空间（特别地 Fréchet 空间）到 Hausdorff 第一可数空间的连续线性映射，其值域要么贫乏，要么是全空间，后一情形映射满射且开。若目标带严格网，W. Robertson 的局部化定理把闭图映射在某个 $0$-邻域或某个有界集上的像控制在一条固定的股内。这些假设互不蕴涵：$bb(R)^2$ 三者兼备，而 $ell^2(bb(N); bb(R))$ 赋予最细局部凸拓扑后既非 Pták 也非严格网状。

最后考虑严格可数局部凸归纳极限。设 $S_0 subset S_1 subset dots$ 是覆盖 $E$ 的递增子模序列，$S_n$ 带局部凸拓扑 $tau_n$，$tau_n$ 是 $tau_(n+1)$ 的诱导拓扑；由包含生成的终局部凸拓扑称为严格归纳拓扑。若 $S_n$ 在 $S_(n+1)$ 中闭，则称有闭台阶。极限正则，指有界集必落在某个 $S_N$ 中且在其中有界。

#theorem[Dieudonné–Schwartz 定理][设 $(S_n, tau_n)$ 是 $E$ 上的严格可数局部凸归纳系统。(i) 严格归纳拓扑在每个 $S_n$ 上诱导原拓扑，每个台阶在极限中闭；若各台阶 Hausdorff，则极限 Hausdorff。(ii) 若系统有闭台阶，则极限正则。(iii) 若各台阶完备，则极限完备；极限是桶空间；若 $S_n$ 真包含于 $S_(n+1)$ 对无穷多个 $n$ 成立，则极限不是 Baire 空间，台阶完备时也不是第一可数的。]

#proof[第 (i) 部分依靠 Hahn–Banach 的台阶扩张引理：闭子空间中的绝对凸 $0$-邻域可扩张到全空间。第 (ii) 部分由有界集的刻画得到。第 (iii) 部分用正则性把柯西滤子限制到某个台阶，非 Baire 性由范畴论证得出。]

设 $E$ 是非平凡赋范域 $bb(K)$ 上的局部凸空间，$L$ 为指标集 $I$ 上有限子集的求和滤子。若存在族 $(b_i)$ 与连续坐标泛函 $(f_i)$，使每个 $x$ 的部分和沿 $L$ 收敛于 $x$，则称 $(b_i)$ 为广义 Schauder 基；沿无条件滤子收敛时称为无条件基，按自然顺序收敛时即经典 Schauder 基。若对每个连续半范数 $p$ 与每个 $x$，级数 $sum_i abs(f_i(x)) p(b_i)$ 收敛，则称基是绝对的。

局部凸 Schauder 基线性无关、线性张成稠密，Hausdorff 空间中展开系数唯一；绝对性只需对生成拓扑的半范数族验证，并在完备 Hausdorff 多赋范空间中自动推出无条件性；Hausdorff 空间中的 Schauder 基是 Markushevich 基；这些性质沿连续线性同构与重新编号保持。完备 Hilbert 空间中，Riesz 基恰为 Hilbert 基在连续线性自同构下的像，此时可取界 $norm(T^(-1))^(-2)$ 与 $norm(T)^2$；稠值域推前则只保持 Markushevich 基。

== 缺陷算子、乘法算子的谱与磁薛定谔二次型

设 $H$ 为实或复希尔伯特空间，$T$ 为其上的有界线性算子，$T^*$ 为伴随算子。对自然数 $m$，$T$ 的 $m$ 阶 Agler–Stankus 遗传缺陷算子为
$ B_m(T) = sum_(k=0)^m (-1)^(m-k) binom(m, k) (T^*)^k T^k . $
它总是自伴的，并满足递推式 $B_(m+1)(T) = T^* B_m(T) T - B_m(T)$；特别地 $B_0(T) = 1$，$B_1(T) = T^* T - 1$。

#definition[$m$-等距算子][称 $T$ 为 $m$-等距算子，若 $B_m(T) = 0$；称 $T$ 为拟 $m$-等距算子，若 $T^* B_m(T) T = 0$。]

#theorem[$m$-等距算子的结构][若 $T$ 为 $m$-等距算子，则 $T$ 为单射，并且对每个 $n >= m$，$T$ 也是 $n$-等距算子；$m$-等距算子都是拟 $m$-等距算子，而拟 $m$-等距算子同样沿 $m$ 单调。$1$-等距算子恰为等距算子，拟 $1$-等距算子恰为满足 $(T^*)^2 T^2 = T^* T$ 的算子，后者等价于对所有 $x in H$ 有 $norm(T^2 x) = norm(T x)$。若 $m >= 1$，则 $T$ 为 $m$-等距算子当且仅当对每个 $x in H$，数列 $k |-> norm(T^k x)^2$ 与一个实系数多项式处处相等。特别地，$2$-等距算子满足
$ norm(T^k x)^2 = norm(x)^2 + k (norm(T x)^2 - norm(x)^2) , $
因而 $norm(x) <= norm(T x)$。]
#proof[这些结论来自缺陷算子的 Pascal 递推及其在向量上的二次型展开；沿 $k$ 作差分即得多项式刻画，$2$ 阶情形可直接对 $k$ 归纳。]

在 $L^2(bb(N), bb(C))$ 上由 $(D f)_(n+1) = sqrt((n+2)/(n+1)) f_n$ 定义的 Dirichlet 单侧移位是 $2$-等距但非等距；零扩张到它与 $bb(C)$ 的正交直和上即得拟 $2$-等距、但非任何 $m$-等距的算子。

设 $(alpha, mu)$ 为测度空间，$f : alpha -> beta$ 取值于拓扑空间。$f$ 关于 $mu$ 的本质值域由所有这样的 $y in beta$ 组成：$y$ 的每个邻域 $U$ 的原像 $f^(-1)(U)$ 测度非零。它是闭集，在几乎处处相等下不变，并随测度的绝对连续性单调；若 $beta$ 第二可数，则本质值域含于闭集 $s$ 当且仅当 $f(x) in s$ 几乎处处成立。

#theorem[乘法算子的谱][设 $(alpha, mu)$ 为 sigma-有限测度空间，$a in L^infinity(alpha, mu; bb(C))$。则 $a$ 在 $L^infinity(alpha, mu; bb(C))$ 中的谱等于其本质值域；$L^2(alpha, mu; bb(C))$ 上由 $a$ 定义的乘法算子 $M_a$ 的谱也等于这一本质值域。特别地，对任意闭集 $s subset.eq bb(C)$，有 $sigma(M_a) subset.eq s$ 当且仅当 $a(x) in s$ 几乎处处成立。]

设 $R$ 为交换环，$N$ 为自然数，记 $R[X_0, dots, X_(N-1)]$ 为 $N$ 元多项式环。坐标 $q$-位移 $T_(q,i)$ 是把 $X_i$ 送到 $q X_i$、其余变元不动的 $R$-代数自同态，$q$ 可逆时它是自同构。记 Vandermonde 乘积 $Delta_N(X) = product_(k=0)^(N-1) product_(l=k+1)^(N-1) (X_k - X_l)$。把 Macdonald 第一有理 $q$-差分算子乘以 $Delta_N(X)$ 清去分母，得到 $R$-线性算子 $tilde(D)_N^1(q, t)$。在域上，对坐标两两不同的点求值后再除以非零的 $Delta_N(X)$，即还原为该有理差分算子。

#theorem[清分母 Macdonald 算子的本征函数][对任意交换环 $R$ 与任意参数 $q, t in R$：当 $r <= N$ 时，初等对称多项式 $e_r$ 是 $tilde(D)_N^1(q, t)$ 的本征函数；当 $t = 1$ 时，单项式对称多项式 $m_mu$ 是其本征函数；当 $t = q$ 时，Schur 多项式 $s_mu$ 是其本征函数，此时第 $i$ 个权恰为 $T_(q,i)(Delta_N(X))$。在 $t = 1$ 处有 $tilde(D)_N^1(q, 1)(f) = Delta_N(X) sum_(i=0)^(N-1) T_(q,i)(f)$；$q = 0$ 时位移变为抹去第 $i$ 个变元，由此得到初等对称多项式的消去恒等式。]

在赋范域 $K$ 上，当 $norm(q) < 1$ 时可定义无穷 $q$-Pochhammer 符号 $(a;q)_infinity = (1-a) product_(n=1)^infinity (1 - q^n a)$；有限符号 $(a;q)_m$ 收敛于它，并满足移位分解与范数界。Macdonald 权因子为 $Delta_(q,t)(w) = (w;q)_infinity/(t w;q)_infinity$，在 $t = q^(k+1)$ 处化为 $(w;q)_(k+1)$，在 $t = q$ 处化为 $1 - w$。

设 $sigma$ 为有限字母表，$N$ 为其元素个数，$bb(T)^sigma$ 为单位环面。环面求值把 $X_i$ 送到第 $i$ 个坐标的特征标；多元 Fourier 特征标关于 Haar 概率测度正交归一，故多项式的环面求值是单射并满足 Parseval 恒等式。

#definition[Macdonald 环面内积][对 $f, g in bb(C)[X_sigma]$，令
$ chevron.l f, g chevron.r_(q,t) = 1/N! integral_(bb(T)^sigma) f(z) overline(g(z)) Delta_(q,t)(z) dif z , $
其中 $Delta_(q,t)(z) = product_(i != j) Delta_(q,t)(z_i z_j^(-1))$ 为环面权；令权恒为 $1$ 即得常数项配对。]

#theorem[正定性与特殊化][当 $q, t$ 为实数且 $abs(q), abs(t) < 1$ 时，上述内积共轭对称且严格正定，环面权在环面上连续并取实非负值。在 $t = q$、$abs(q) < 1$ 时，环面权化为 Weyl 根乘积 $product_(i != j)(1 - z_i z_j^(-1))$，Schur 多项式关于该内积正交归一，不同次数者正交。首一 Macdonald 多项式由占优序下的单位三角展开与对严格被占优形状的正交性刻画，实参数下唯一；Schur、单项式对称与初等对称多项式分别给出 $t = q$、$t = 1$ 与最小形状 $(1^n)$ 处的特例。]

两个变元的情形可以显式写出：对 $b <= a$，令
$ P_((a,b))(X_0, X_1; q, t) = (X_0 X_1)^b sum_(r=0)^(a-b) c_(a-b,r)(q,t) X_0^(a-b-r) X_1^r , $
其中系数 $c_(d,r)$ 是 $q$-Pochhammer 符号之比。在分母非零时它对称、齐次、占优三角，并满足
$ tilde(D)_2^1(q,t) P_((a,b)) = (q^a t + q^b)(X_0 - X_1) P_((a,b)) . $
在 $t = 1$、$t = q$、$q = 0$ 处分别化为 $m_((a,b))$、$s_((a,b))$ 与 $(1-t) s_((a,b)) + t m_((a,b))$，且有主求值公式 $(t;q)_(a-b) P_((a,b))(1, t; q, t) = t^b (t^2;q)_(a-b)$。

设 $E$ 为有限维实内积空间，$mu$ 为其上的 Haar 测度，$Omega$ 为开集。复 Sobolev 空间 $W^(1,2)(Omega; bb(C))$ 实现为实部与虚部组成的 $L^2$ 对，其 $L^2$ 嵌入单射且压缩。给定向量势 $A : E -> E$，磁梯度为 $(nabla - i A) u$，磁能量为
$ E_A(u) = integral_Omega norm((nabla - i A) u)^2 dif mu , $
相应的半双线性形式为 $integral_Omega chevron.l (nabla - i A) u, (nabla - i A) v chevron.r dif mu$。若 $norm(A) <= M$，则该形式有界，且 Gårding 不等式 $1/2 norm(u)^2 <= E_A(u) + (1/2 + M^2) norm(u)_(L^2)^2$ 成立。

在平面横向规范中，对连续磁场 $B$ 有 $A(x) = (integral_0^1 B(tau x) tau dif tau) (-x_1, x_0)$，总磁通 $Phi_B = (2 pi)^(-1) integral_(bb(R)^2) B dif x$。该规范忠实：横向势为零则 $B$ 恒为零，渐近通量的角平均等于总磁通。角向算子 $i partial_theta + alpha_infinity(theta)$ 的特征函数
$ phi_m(theta) = (2 pi)^(-1/2) exp(-i((m + Phi_B) theta - integral_0^theta alpha_infinity(tau) dif tau)) $
构成 $L^2(0, 2 pi)$ 的完备正交归一基；总磁通到整数格点的距离控制相应的一维 Poincaré–Wirtinger 不等式。

#theorem[抗磁不等式与谐振子基态][对任意这样的 $A$，几乎处处有 $norm(nabla abs(u))^2 <= norm((nabla - i A) u)^2$，积分后得 $integral norm(nabla abs(u))^2 dif mu <= E_A(u)$；若 $A$ 连续有界且径向正交 $chevron.l x, A(x) chevron.r = 0$，而 $abs(u)$ 几乎处处等于严格正的 $C^1$ 函数，则等号迫使 $u$ 分解出常值相位。在平面 $E = bb(R)^2$ 上，带权空间 $W^(1,2)(bb(R)^2; bb(C)) inter L^2(bb(R)^2, norm(x)^2 dif x; bb(C))$ 到 $L^2$ 的嵌入是紧的；谐振子能量
$ E_("HO")(v) = integral_(bb(R)^2) (norm(nabla v)^2 + 1/16 norm(y)^2 abs(v)^2) dif y $
满足 $1/2 norm(v)_(L^2)^2 <= E_("HO")(v)$，等号成立当且仅当 $v$ 为高斯基态 $exp(-norm(y)^2/8)$ 的复数倍；相应的 Kato 型算子自伴，变分基态能量为 $1/2$。]
#proof[逐点不等式由对 $u$ 的实部与虚部作 Cauchy–Schwarz 估计得到，平方和的分解给出等号情形。谐振子的下界来自配方恒等式 $E_("HO")(v) - 1/2 norm(v)_(L^2)^2 = integral (norm(nabla op("Re") v + 1/4 op("Re") v y)^2 + norm(nabla op("Im") v + 1/4 op("Im") v y)^2) dif y$。]

== 矩阵分解、分块结构与谱不等式

设标量域为 $bb(R)$ 或 $bb(C)$，$A^*$ 表示共轭转置，$norm(dot)$ 与 $norm(dot)_p$ 分别为 Euclid 谱算子范数与 Schatten $p$-范数。

#definition[升序谱与单调锥][设 $A$ 为 $n$ 阶 Hermite 矩阵。将其特征值按非降次序排列为 $lambda_1 <= dots <= lambda_n$，称为 $A$ 的升序谱。$bb(R)^n$ 中全体非降向量构成闭凸锥，严格递增向量构成包含于其中的开凸锥。]

升序谱由特征多项式唯一确定：其和为迹，平方和为 Frobenius 范数的平方，酉共轭不改变它，实对称矩阵可正交对角化为以它为对角元的对角阵。它在 Frobenius 度量下是 $1$-Lipschitz 的，值域恰为单调锥。

#theorem[Autonne–Takagi 分解][设 $A$ 为复对称矩阵，即 $A^T = A$。则存在酉矩阵 $U$ 与非负实数 $d_1, dots, d_n$，使 $U^T A U = op("diag")(d_1, dots, d_n)$。这些 $d_i$ 可按非降次序排列，此时由 $A$ 唯一确定，且 $d_i^2$ 恰为 $A^* A$ 的特征值。反之，能经酉合同化为非负实对角阵的矩阵必为复对称矩阵。]

#proof[在 $A^* A$ 的各特征空间中依次取出满足 $A u = d overline(u)$ 的单位向量并正交化，即得所需的 $U$。]

对偶地，斜 Hermite 矩阵可酉对角化为纯虚对角阵，其虚部按非降次序排列时唯一。实方阵正交相似于分块上三角阵，对角块为 $2 times 2$ 实模态块或一阶块；块三角矩阵的特征多项式等于各对角块之积，故其实矩阵 Hurwitz 稳定当且仅当每个对角块都稳定。

#theorem[升序 Weyl 不等式][设 $A, B$ 为 $n$ 阶 Hermite 矩阵，$lambda_i$ 为升序特征值。若 $i + j < n$，则
$ lambda_i(A + B) <= lambda_(i+j)(A) + lambda_(n-1-j)(B) $；
若 $j <= i$，则
$ lambda_(i-j)(A) + lambda_j(B) <= lambda_i(A + B) $。
特别地，最大特征值对有限求和次可加，最小特征值对有限求和超可加。]

#proof[由极小极大原理，对 $A + B$ 的极值子空间与 $A$、$B$ 的适当子空间取交并比较维数，即得两个方向的估计。]

仿射变换的谱可直接写出：$c_2 >= 0$ 时 $lambda_k(c_1 I + c_2 A) = c_1 + c_2 lambda_k(A)$，$c_2 < 0$ 时指标次序反转。若实对称矩阵 $C$ 以 $1$ 为最大特征值，其余特征值绝对值严格小于 $1$，则 $C^t$ 收敛于相应特征向量的秩一外积。

分块结构贯穿其余结果。每个块的谱范数不超过整体范数；若每个块行至多含 $gamma_R$ 个非零块、块列至多含 $gamma_C$ 个非零块，且每块范数不超过 $M$，则整体范数不超过 $sqrt(gamma_R gamma_C) M$。对 Hermite 矩阵，块对角部分的降序特征值被原矩阵的降序特征值优超；正定矩阵的对角块之逆不超过逆矩阵的对应块。

#theorem[分块特征值扰动][设 $T = mat(delim: "(", T_1, 0; 0, T_2)$ 与 $hat(T) = mat(delim: "(", T_1, E^*; E, T_2)$ 为 Hermite 矩阵，$r = norm(E)$，$eta$ 为 $T$ 的第 $i$ 个降序特征值到 $T_1$、$T_2$ 的谱的距离。则 $T$ 与 $hat(T)$ 的第 $i$ 个降序特征值之差的绝对值不超过
$ frac(2 r^2, eta + sqrt(eta^2 + 4 r^2)) $，
且在 $2 times 2$ 情形等号可以成立。]

#proof[谱间隙为零时该界退化为 Weyl 界；一般情形把耦合块视为秩二扰动，并结合块对角情形的谱分裂。]

记方阵的最小增益为 $m(X) = inf lr(\{ norm(X x) | norm(x) = 1 \})$，可逆时它等于 $norm(X^(-1))^(-1)$。Feingold–Varga 分块 Gershgorin 定理断言，其特征值 $lambda$ 必使某个 $i$ 满足 $m(B_(i i) - lambda I) <= sum_(j != i) norm(B_(i j))$。严格块谱对角占优蕴含可逆；Hermite 情形下严格与弱占优分别蕴含正定与半正定。合同变换满足 Ostrowski 界 $lambda_(min)(A) lambda_(min)(C^* C) <= lambda_(min)(C^* A C)$ 与 $lambda_(max)(C^* A C) <= lambda_(max)(A) norm(C)^2$。

#theorem[分块 Schatten 范数压缩不等式][设 $mat(delim: "(", P, Q; Q^*, R)$ 半正定。若 $1 <= p <= 2$，则
$ norm(mat(delim: "(", P, Q; Q^*, R))_p^p <= norm(P)_p^p + norm(R)_p^p + (2^p - 2) norm(Q)_p^p $；
若 $p >= 2$，则不等号反向。$p = 1$ 与 $p = 2$ 时为等式。]

#proof[关键是倍增步骤：若不等式在指数 $r$ 处对一切维数成立，则在 $2 r$ 处也成立；由 $2 <= p <= 4$ 的情形即可推出 $p >= 2$ 的全部结论。]

#proposition[Kantorovich 与 Bauer–Householder 不等式][设 $T$ 正定，$kappa = lambda_(max)(T) / lambda_(min)(T)$，$kappa_psi = kappa (1 + sin psi) / (1 - sin psi)$。对非零向量 $x$，
$ frac(4 lambda_(max) lambda_(min), (lambda_(max) + lambda_(min))^2) <= frac(norm(x)^4, lr(chevron.l x, T x chevron.r) lr(chevron.l x, T^(-1) x chevron.r)) $；
若非零向量 $p, q$ 满足 $cos psi <= lr(chevron.l p, q chevron.r) / (norm(p) norm(q))$，其中 $0 <= psi < pi/2$，则
$ frac(4 kappa_psi, (kappa_psi + 1)^2) <= frac(lr(chevron.l p, q chevron.r)^2, lr(chevron.l p, T p chevron.r) lr(chevron.l q, T^(-1) q chevron.r)) $。
两个界都可由极值特征向量的适当组合取到。]

其余结果沿同一思路展开。Birkhoff–James 正交等价于存在单位向量 $x, y$ 使 $lr(chevron.l x, A y chevron.r) = norm(A)$ 且 $lr(chevron.l x, B y chevron.r) = 0$。Frobenius 范数下交换子满足 $norm(A B - B A)^2 <= 2 norm(A)^2 norm(B)^2$，常数 $2$ 最佳。Goldberg–Straus $C$-数值域非空且紧，关于两个变元对称；每个复方阵都酉相似于对角元全等于 $op("tr")(A) / n$ 的矩阵，迹为零时恰可化为零对角。双重交换的复矩阵族可同时酉共轭为张量槽直和，故其联合数值域为凸集。

正保序映射给出 Bhatia–Davis 方差不等式，取坐标泛函即得对角元的界，再结合带符号的 Gershgorin 行和与子集 Schur 优超可定位谱。Cauchy–Binet 公式把 Gram 矩阵 $J^T J$ 的 $k$ 阶主子式写成 $J$ 的 $k$ 阶子式的平方和，故实对称矩阵特征值的第 $k$ 个初等对称多项式等于 $k$ 阶主子式之和。Lieb 幂凹性与 Ando 联合凸性表明：当 $p, q >= 0$ 且 $p + q <= 1$ 时，$(X, Y) mapsto op("Re") op("tr")(X^p K^* Y^q K)$ 在正定矩阵上联合凹，在 Ando 区域上联合凸。

加边矩阵的特征对满足长期方程，节点权重有显式乘积公式；给定子矩阵的单谱与严格交错的目标谱，可构造实现该谱的加边矩阵。标量块加边矩阵的正定性与行列式都化为一个二次式，相应矩阵束的广义谱半径界可达。形变族 $Phi(t)$ 满足 $Phi(0) = I$、$Phi'(0) = D$ 时，右 Cauchy–Green 张量在 $0$ 处的导数为 $D + D^T$，短时 FTLE 的正向极限为 $frac(1, 2)(D + D^T)$ 的最大特征值，反向极限为其最小特征值的相反数。Sinkhorn 迭代满足 Csiszár–Tusnády 五点性质并以 $O(1/ell)$ 的速率收敛；平衡 Procrustes 分解给出 Frobenius 最优的低秩逼近与对齐界；中心 Hermite 扩张经酉变换化为实矩阵。

== 矩阵分解、微扰与稳定性

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$，把矩阵等同于欧氏空间（取标准内积）上的线性映射，记 $A^*$ 为共轭转置，$norm(A)$ 与 $norm(A)_F$ 分别为欧氏算子范数与 Frobenius 范数。矩阵乘法对应线性映射的复合；关于标准内积，$A^*$ 是 $A$ 的伴随，实矩阵时转置即伴随。Gram 矩阵的二次型满足 $lr(chevron.l x, L^* L x chevron.r) = norm(L x)^2$，并有 $norm(L^* L) = norm(L)^2$；于是 Gram 矩阵相同的两个矩阵在每一点处的作用范数相同。矩阵求逆在可逆点处 Fréchet 可微，导数为 $H mapsto - A^(-1) H A^(-1)$。

#theorem[半正定 Cholesky 分解][设 $M$ 为 $n$ 阶半正定矩阵。则存在上三角矩阵 $R$ 与下三角矩阵 $L$，二者对角元均非负，使
$ M = R^* R = L^* L ; $
实矩阵情形写作 $M = L^T L$。反之，具有这种分解的矩阵必半正定。]

#proof[沿有限线性序对 $M$ 的列向量作标准化的 Gram–Schmidt 展开，线性相关时余项为零向量，故展开在有限步内终止并给出三角因子。]

因子 $L$ 与 $M$ 同秩，$norm(L)^2 = norm(M)$，且 $det M = (product_i L_(i i))^2$。分解 $M mapsto L$ 在正定点处严格 Fréchet 可微：设 $L$ 为 $M$ 的下三角因子，则方向 $H$ 上的导数是满足 $L Y^T + Y L^T = H$ 的唯一下三角矩阵 $Y$，它由保留严格下三角部分并把对角元减半的算子显式解出。线段 $M + t (hat(M) - M)$ 在 $epsilon < 1$ 时全程正定，沿该线段对导数积分并用算子范数与 Frobenius 范数的混合次乘性估计上述 Sylvester 方程的解，即得下面的界。

#theorem[Cholesky 分解的前向扰动界][设 $M$ 正定，$hat(M)$ 实对称，令 $epsilon = norm(M^(-1)) norm(M - hat(M))_F$。若 $epsilon < 1$，则 $hat(M)$ 正定，且相应的下三角因子 $L, hat(L)$ 满足
$ norm(L - hat(L))_F <= frac(1, sqrt(2)) frac(sqrt(1 + epsilon), 1 - epsilon) norm(L) epsilon . $
特别地，当 $epsilon <= 1/5$ 时有线性界 $norm(L - hat(L))_F <= norm(L) epsilon$，且首项常数 $1/sqrt(2)$ 渐近最优。]


复合对称矩阵是对角元恒为 $a$、非对角元恒为 $b$ 的方阵 $A_(a,b) = (a - b) 1 + b J$。

#proposition[复合对称矩阵的行列式与投影][设指标集有限，基数 $d >= 2$。则 $det A_(a,b) = (a - b)^(d-1) (a + (d - 1) b)$；实矩阵 $A_(a,b)$ 正定当且仅当 $a - b > 0$ 且 $a + (d - 1) b > 0$。任意实矩阵 $B$ 在 Frobenius 范数下到复合对称矩阵的最近点存在且唯一，由对角元取平均、非对角元取平均给出；$B$ 正定时该投影仍正定。]


简并微扰理论处理 $F_0$ 的重特征值 $f_0$。记 $P$ 为到 $f_0$-特征子空间的投影，$Q = 1 - P$；约化预解式 $G$ 由 $G P = P G = 0$ 与 $G (f_0 1 - F_0) = Q$ 刻画，它若存在则唯一，并对可逆的合同变换等变。

#theorem[二阶简并微扰][设 $F_epsilon = F_0 + epsilon F_1 + epsilon^2 F_2$，$P F_0 = f_0 P$，并设 $F_epsilon v = f v$，其中 $P v_0 = v_0$，$P v_1 = 0$，$v = v_0 + epsilon v_1 + epsilon^2 v_2 + O(epsilon^3)$，$f = f_0 + epsilon f_1 + epsilon^2 f_2 + O(epsilon^3)$。则
$ P F_1 P v_0 = f_1 v_0 , quad P (F_1 G F_1 + F_2) P v_0 = f_2 v_0 , $
且 $v_1 = G (F_1 - f_1 1) v_0$。反之，满足这两个约化特征方程的 $v_0$ 可提升为 $O(epsilon^3)$ 近似特征向量。]

#proof[把特征方程分别投影到 $P$ 与 $Q$；用 $G$ 从 $Q$-方程解出 $Q v$ 并代回，得到精确的 Schur–Feshbach 主方程，再按 $epsilon$ 的幂比较系数。]

连续 Lyapunov 方程 $S X + X S = C$ 的可解性由系数矩阵的谱决定。在特征基下 $S X + X S$ 的特征值为 $lambda_i + lambda_j$，故当 $S$ 正定时该算子是线性同胚，方程对每个 $C$ 有唯一解 $X(S, C)$，且 $C$ 为 Hermitian 时解亦为 Hermitian。映射 $(S, C) mapsto X(S, C)$ 在正定点处实解析，其导数把 $(d S, d C)$ 送到 $S_0 Y + Y S_0 = "dC" - "dS" X_0 - X_0 "dS"$ 的唯一解，其中 $X_0 = X(S_0, C_0)$。若 $A$ 为 Hurwitz 稳定矩阵，则 $X mapsto A^T X + X A$ 可逆，$X A + A^T X = C$ 的唯一解由无穷可控 Gramian 表示。

实矩阵的奇异值分解与对称矩阵的子空间扰动是同一谱理论的两面。

#theorem[奇异值分解与 Davis–Kahan 定理][每个实矩阵都有有序正交奇异值分解 $A = U Sigma V^T$，其正奇异值的个数等于秩，首奇异值等于 $norm(A)$；奇异值关于 $norm(A - B)$ 是 1-Lipschitz 的。设 $S, tilde(S)$ 为实对称矩阵，$V$ 的列是 $S$ 的属于特征值区间 $[r, s]$ 的特征向量，$tilde(V)$ 为 $tilde(S)$ 的同维数标准正交列向量。若 $S$ 的其余特征值与 $[r, s]$ 相距至少 $delta > 0$，则
$ norm(sin Theta) <= frac(2 norm(S - tilde(S)), delta) , $
其中 $Theta$ 为两组列向量之间的典型角矩阵；单个特征向量时存在符号 $sigma in {1, -1}$，使相应向量之差的范数不超过 $2^(3/2) norm(S - tilde(S)) / delta$。]

#proof[由 Sylvester 区间界把残差 $S tilde(V) - tilde(V) tilde(Lambda)$ 分解到 $V$ 与其正交补，再用典型角与投影的谱范数恒等式；奇异值部分由极小极大原理得到。]

其余结构可概括如下。合同变换保持 Hermitian 矩阵的惯性指数，Ostrowski 定理把 $S B S^*$ 的各阶特征值夹在 $S$ 的极端奇异值的平方之间；同时合同对角化可把一对正定矩阵化为单位阵与对角阵。行列式在半正定锥上超模：若 $Q <= P$ 且 $B$ 半正定，则 $det P + det (Q + B) <= det (P + B) + det Q$，由此得到 Lin 的四矩阵不等式；$M mapsto log op("Re") det M$ 在复正定矩阵上是凹的且 Loewner 单调，其导数为 $H mapsto op("Re") op("tr")(M^(-1) H)$。行循环矩阵被离散 Fourier 酉矩阵对角化，正半定循环矩阵的平方根仍是循环矩阵，Toeplitz 与循环矩阵的对数行列式之差由带宽与符号上下界控制。存在正对角矩阵 $D$ 使 $-(A^T D + D A)$ 正定的矩阵是 Hurwitz 稳定的。密度矩阵集合是紧凸集，其极点恰为秩一投影。若 $m times n$ 矩阵满足阶 $2k$、常数 $delta < 1$ 的限制等距性质，则 $m >= 2 c_delta k log(n / (2k))$，其中 $c_delta = 0.18 / log(sqrt((1 + delta) / (1 - delta)) + 1)$。

== 矩阵的谱分解、奇异值与变分原理

设 $bb(K)$ 为实数域或复数域，本节中的矩阵均为有限维矩阵。矩阵的谱结构既可由显式分解给出，也可由变分刻画与极限过程得到。

#definition[奇异值、谱半径与从属范数][
设 $A$ 为 $m times n$ 矩阵。其奇异值 $sigma_0(A) >= sigma_1(A) >= dots$ 按非增次序排列，即半正定矩阵 $A^H A$ 的特征值的平方根。给定 $bb(K)^n$ 上的向量范数 $v$，称
$ norm(A)_v = sup_(v(x) <= 1) v(A x) $
为从属于 $v$ 的矩阵范数。Hermite 矩阵的谱半径 $rho(A)$ 是其特征值模的最大值，并等于它的算子范数。
]

奇异值最有效的估计来自极小极大刻画，它把一个全局量化为在子空间上的取值。

#theorem[子空间上的奇异值上界与核正交强制性][
设 $T : E -> F$ 为有限维内积空间之间的线性映射。若在 $E$ 的一个维数至少为 $k$ 的子空间 $V$ 上有 $norm(T x) <= c norm(x)$，则对每个指标 $j >= dim E - k$ 都有 $sigma_j(T) <= c$。对偶地，若子空间 $S subset.eq ker T$ 的维数至少为 $r$ 且 $r + 1 <= dim E$，则对每个与 $S$ 正交的向量 $z$ 都有
$ sigma_(dim E - r - 1)(T) norm(z) <= norm(T z) $ .
]
#proof[
把 $V$ 代入奇异值的 Courant–Fischer 极小极大刻画即得第一部分。第二部分取 $S$ 与 $z$ 张成的 $(r + 1)$ 维子空间，在其上应用同一刻画；由对称性，其余变体（如标准正交族或矩阵形式）随之成立。
]

当特征值互异时，谱结构可完全显式地写出。

#theorem[Sylvester–Lagrange 谱分解][
设方阵 $A$ 的特征多项式分裂为互异的一次因子 $product_i (X - mu_i)$，并令
$ P_i = product_(j != i) frac(A - mu_j 1, mu_i - mu_j) $ .
则诸 $P_i$ 幂等、两两乘积为零且和为恒等矩阵，$A = sum_i mu_i P_i$；对任意多项式 $p$ 与标量 $t$ 还有
$ p(A) = sum_i p(mu_i) P_i, quad exp(t A) = sum_i exp(t mu_i) P_i $ .
]
#proof[
这是 Lagrange 插值公式在矩阵上的代入：节点互异保证分母非零，完备性来自对多项式 $1$ 与 $X$ 的插值恒等式，指数公式由幂级数逐项求和得到。
]

正定矩阵的谱分解在辛结构下有相应的版本：每个 $2n$ 阶实正定矩阵都辛合同于一个对角元成对出现的标准形，其正对角元由原矩阵唯一确定，并满足行列式与迹的相应恒等式。

模与实部的比较给出矩阵版三角不等式。

#theorem[极分解与 Thompson 三角不等式][
对任意方阵 $C$ 存在酉矩阵 $W$ 使 $W C = abs(C)$，其中 $abs(C) = (C^H C)^(1/2)$。并且对任意 $A, B$ 存在酉矩阵 $U, V$ 使
$ abs(A + B) <= U abs(A) U^H + V abs(B) V^H $ .
]
#proof[
关键是 Hermite 实部的 Loewner 控制：存在酉矩阵 $U$ 使 $(A + A^H)/2 <= U abs(A) U^H$。分别对 $A$ 与 $B$ 取出这样的酉矩阵，再用实部的可加性及模在酉共轭下的协变性即得结论。
]

迹范数与核范数满足同一类的对偶原理：Hermite 矩阵的核范数等于在对称压缩 $abs(Z) <= 1$ 上取 $op("tr")(Z X)$ 的最大值，而迹范数可由半正定分解的迹之和的最小值刻画。凸函数 $f$ 作用于 Hermite 矩阵后，$op("tr")(f(A))$ 关于 $A$ 在谱含于某个凸区间的 Hermite 矩阵上仍为凸，这是 Peierls 不等式的迹形式。

渐近行为同样由符号决定。

#theorem[Szegő 第一极限定理][
设 $f$ 为连续、$2 pi$-周期的正函数，$T_N(f)$ 为由 $f$ 的 Fourier 系数生成的 $N$ 阶 Toeplitz 矩阵。则
$ lim_(N -> infinity) frac(1, N) log det T_N(f) = frac(1, 2 pi) integral_(-pi)^pi log f(theta) dif theta $ .
]
#proof[
用三角多项式一致逼近 $f$，再对 $log det$ 使用 Loewner 单调性从上下两侧夹逼；二次型的积分表示保证两侧的极限均为符号的对数积分。
]

变分原理还直接给出优化问题的结构。迹比问题 $max_(V^top V = 1) op("tr")(V^top B V) \/ op("tr")(V^top W V)$ 在分母处处为正时，可化为辅助函数 $f(rho) = sum_(i = 0)^(k - 1) lambda_i(B - rho W)$ 的唯一零点；相应的迭代单调收敛到全局最优值，在谱间隙下最优子空间在右乘正交矩阵的意义下唯一。

双随机缩放、三对角矩阵的正定性判别与指数公式、分段常数 Floquet 传播子、Stroh 表面阻抗的 Riccati 方程以及 Grothendieck 型不等式，都以本节的谱分解与变分估计为基础。

== 酉不变矩阵函数、奇异值不等式与矩阵分解

设 $A$ 为实 $m times n$ 矩阵，$q$ 为 $m$ 与 $n$ 中较小者，$sigma(A)$ 为按非增次序排列的 $q$ 个奇异值组成的向量，$norm(A)$ 为 Frobenius 范数。函数 $f : bb(R)^q -> bb(R)$ 称为绝对对称的，若它在任意坐标置换与各坐标变号下不变；矩阵函数 $F$ 称为正交不变的，若对任意正交矩阵 $U, V$ 有 $F(U A V) = F(A)$。

#definition[酉不变矩阵函数的表示][矩阵函数 $F$ 正交不变，当且仅当存在绝对对称函数 $f$ 使 $F(A) = f(sigma(A))$。映射 $A |-> sigma(A)$ 关于 Frobenius 范数是 $1$-Lipschitz 的，因而连续。]

#theorem[凸性、次微分与梯度][设 $f$ 绝对对称且取实值。则 $A |-> f(sigma(A))$ 在全空间上凸当且仅当 $f$ 凸；此时其 Legendre–Fenchel 共轭仍为 $A |-> f^*(sigma(A))$，且它在 $A$ 处可微当且仅当 $f$ 在 $sigma(A)$ 处可微。若 $A = U D V^T$ 为正交奇异值分解，$D$ 为以 $sigma(A)$ 为对角元的矩形对角矩阵，则该矩阵函数在 $A$ 处的梯度为 $U (nabla f(sigma(A))) V^T$；更一般地，$Y$ 属于其次微分当且仅当 $Y = U Z V^T$，其中 $Z$ 属于 $f$ 在 $sigma(A)$ 处的次微分。]

#proof[凸性与下半连续性沿连续的奇异值映射转移，共轭公式来自 Frobenius 内积下奇异值分解的变分刻画；次微分与梯度公式把矩阵函数沿正交分解拉回为 $f$ 在奇异值向量上的相应对象。]

酉不变半范数的插值理论把算子范数与核范数的估计推广到全部酉不变半范数：对二者均以 $c$ 为界的线性映射，对每个 Ky Fan $k$-和也以 $c$ 为界。记 $mu(M)$ 为矩阵 $M$ 的 Schur 乘子范数，则 $A$ 与 $B$ 的 Hadamard 乘积满足 $N(A B) <= mu(A) N(B)$；若 $P$ 半正定且对角元的实部不超过 $c$，则 $P$ 与 $B$ 的 Hadamard 乘积满足 $N <= c N(B)$，特别地对角元全为 $1$ 的半正定矩阵给出每个酉不变半范数的压缩。

以下设 $A$ 为 $n times n$ 复矩阵，$lambda_1 >= dots >= lambda_n$ 为特征值模的非增排列，$sigma_1 >= dots >= sigma_n$ 为奇异值。

#theorem[Weyl 型不等式][对每个 $k <= n$，
$ product_(j=1)^k lambda_j <= product_(j=1)^k sigma_j $，
且 $k = n$ 时取等号；等价地，特征值模被奇异值对数优超。由此得到 $r$ 次幂和不等式与单调凸函数不等式，实矩阵有相应形式。扰动情形满足 $sigma_(i+j)(A + B) <= sigma_i(A) + sigma_j(B)$。]

#proof[乘性不等式由极分解与正定因子的 Loewner 单调性得到，加性不等式由奇异值的极小极大刻画得到；幂与凸函数形式是对数优超的直接推论。]

在半正定分块矩阵 $M = mat(delim: "(", A, X; X^*, B)$ 中有 $2 lambda_j(abs(X)) <= lambda_j(M)$；半正定矩阵之间的弱对数优超等价于对所有 $alpha > 0$ 与酉不变半范数 $N$ 有 $N(X^alpha) <= N(Y^alpha)$。Hermite 矩阵之和的特征值满足 Lidskii 不等式，而差矩阵的特征值绝对值被其奇异值弱优超。

#theorem[迹的极值不等式][对 Hermite 矩阵 $A, B$，有
$ sum_i lambda_i(A) lambda_(n+1-i)(B) <= op("tr")(A B) <= sum_i lambda_i(A) lambda_i(B) $，
等号在二者可同时奇异值对角化时达到。对半正定矩阵 $F, G$ 与严格递增指标 $i_1 < dots < i_k$，$F^(1/2) G F^(1/2)$ 的相应特征值之和夹在 $sum_t lambda_(i_t)(F) lambda_(n+1-i_t)(G)$ 与 $sum_t lambda_(i_t)(F) lambda_(i_t)(G)$ 之间。]

#proof[上界由 Schur–Horn 优超与 Wielandt 极小极大定理给出，下界由反向配对得到；等号情形要求两侧奇异向量对齐。]

#theorem[矩阵分解的存在与唯一性][列数不超过行数的矩阵有酉奇异值分解 $A = W mat(delim: "(", D; 0) V^*$；每个方阵有酉极分解 $A = U abs(A)$，其极因子唯一当且仅当 $A$ 列满秩；每个正定矩阵有唯一的对角元为正的上三角因子 $R$ 使 $R^* R = S$。堆叠矩阵列满秩的实矩阵对存在 Van Loan 广义奇异值分解。]

#proof[奇异值分解与极分解由谱定理应用于 Gram 矩阵得到；上三角因子的唯一性来自对角元非负的上三角酉矩阵必为单位矩阵；广义分解由堆叠矩阵的奇异值分解诱导。]

#theorem[加权矩阵几何平均][对正定矩阵 $A, B$ 与 $t in [0, 1]$，$A \#_t B = A^(1/2)(A^(-1/2) B A^(-1/2))^t A^(1/2)$ 在 Loewner 序下对两个变元单调，并满足
$ ((1 - t) A^(-1) + t B^(-1))^(-1) <= A \#_t B <= (1 - t) A + t B $。]

#proof[Loewner–Heinz 单调性与 Furuta 不等式给出单调性，算术与调和均值界由凸性与逆的合同等变性得到。]

其余结果给出结构性的补充。酉群作为紧致无边光滑流形具有有限 CW 型，极分解诱导一般线性群与酉群的同伦等价。每个酉矩阵有斜 Hermite 主对数，其特征值虚部落在 $(-pi, pi]$。酉群上非常数实多项式的零点集 Haar 测度为零，因而所有方子式均非零的酉矩阵构成开稠密的满测度集。两个复方阵酉相似当且仅当每个二元星字在二者上的迹相同，有限阶情形只需长度不超过 $2 n^2$ 的字。以对称半正定矩阵加权的 Frobenius 内积给出闭凸集上的投影及其勾股型不等式；正权 $u$ 的加权 $ell^1$ 算子范数在所有正权上的下确界恰为逐元素绝对值矩阵的 Perron 根。

== 厄米矩阵的谱分解、Hadamard 乘积与扰动

设 $K$ 为 $bb(R)$ 或 $bb(C)$。设 $A$ 是有限维厄米矩阵，其特征值全为实数。把互异特征值之集记为 $Lambda(A)$；取 $A$ 的特征向量标准正交基 $(v_i)$，对每个实数 $mu$ 令
$ P_mu = sum_(lambda_i = mu) v_i v_i^* $，
即到 $mu$-特征空间的正交投影。这些投影厄米、幂等、半正定，属于不同特征值的投影乘积为零；当 $mu in.not Lambda(A)$ 时 $P_mu = 0$。

#theorem[谱分解][
$ sum_(mu in Lambda(A)) P_mu = I $，$ A = sum_(mu in Lambda(A)) mu P_mu $，并且对任意 $c in K$ 有
$ exp(c A) = sum_(mu in Lambda(A)) e^(c mu) P_mu $。
]

#proof[在特征向量基下 $A$ 与各 $P_mu$ 同时对角化，逐个基向量验证即可。]

更一般地，设 $f$ 为整函数，$A$ 为复方阵，定义 $ f(A) = sum_(m >= 0) f^((m))(0) / m! A^m $。该级数绝对收敛，演算对加法、数乘与乘法封闭，并与转置、酉共轭及分块对角相容；恒等函数给出 $A$，指数函数给出矩阵指数。

#theorem[整函数演算的谱映射][
若 $lambda$ 是 $A$ 的特征值，则 $f(lambda)$ 是 $f(A)$ 的特征值，重数按像计算；对整函数 $f, g$，复合函数 $z mapsto f(g(z))$ 在 $A$ 处的演算等于 $f(g(A))$。
]

在 $r$ 阶上 Jordan 块上，演算的第 $(i, j)$ 元当 $i <= j$ 时等于 $f^((j - i))(lambda) / (j - i)!$，对角线以下为零。指数还可由乘积公式得到：在 $K$ 上的 Banach 代数中，若 $m_i -> infinity$ 且 $m_i z_i -> t$，则 $(1 + z_i a)^(m_i) -> exp(t a)$；特别地 $(1 + a / n)^n -> exp(a)$，矩阵情形按逐元拓扑成立。

对实对称半正定矩阵 $A$ 与实数 $s$，以连续函数演算定义 $A^s$，并约定 $0^s = 0$。于是 $A^0$ 是到 $A$ 的值域的正交投影，$A^s A^t = A^(s + t)$，核与秩都不变。若 $P$ 为对称幂等元且 $A P = 0$，则 $A^s = (A + P)^s - P$；这一恒等式把半正定情形化为正定情形，从而映射 $A mapsto A^s$ 在正定锥上任意阶光滑。

Hadamard 乘积 $A dot.o B$ 是逐元乘积。取对角选择矩阵 $J_m$，有等距压缩
$ A dot.o B = J_m^* (A times.o B) J_n $，其中 $times.o$ 为 Kronecker 乘积。由此得到谱范数次乘性 $norm(A dot.o B) <= norm(A) norm(B)$，以及更精确的行列范数界 $norm(A dot.o B) <= r_max (A) c_max (B)$。

#proposition[Hadamard 乘积的范数与行列式][
设 $A, B in M_(n times n)(K)$。若 $P >= 0$，则
$ norm(P dot.o B) <= (max_i op("Re") P_(i i)) norm(B) $。
若 $A, B >= 0$，则
$ op("det")(A) product_i B_(i i) <= op("det")(A dot.o B) $，
$ op("det")(A) op("det")(B) <= op("det")(A dot.o B) $；
特别地 $op("det")(A) <= product_i A_(i i)$。
]

分块正半定矩阵满足 Fischer 不等式 $op("det")(M) <= op("det")(M_(1 1)) op("det")(M_(2 2))$；对任意分划 $f$ 有 $op("det")(A) <= product_k op("det")(A[f^(-1)(k)])$，单点分划即还原 Hadamard 不等式。若厄米矩阵 $A, B$ 的特征值按递减次序排列为 $alpha_i, beta_i$，且最小特征值之和非负，则 Fiedler 上界给出 $op("det")(A + B) <= product_i (alpha_i + beta_(n - 1 - i))$，复情形取实部。

迹不等式方面，厄米矩阵满足 Golden–Thompson 不等式 $op("Re") op("tr") e^(A + B) <= op("Re") op("tr")(e^A e^B)$，$A, B$ 交换时取等。Lieb 幂凹性断言：当 $0 < s < 1$ 时，$(X, Y) mapsto op("Re") op("tr")(K^* X^s K Y^(1 - s))$ 在正定矩阵对上联合凹；由此推出 Epstein 凹性，即 $X mapsto op("Re") op("tr")((K^* X^s K)^(1 / s))$ 在正定锥上为凹函数。

对数值半径 $w(X) = sup_(norm(x) = 1) abs(lr(chevron.l x, X x chevron.r))$，有 $w(X^2) <= w(X)^2$ 与 $w(X Y) <= 4 w(X) w(Y)$，交换时常数降为 $2$，左因子正规时降为 $1$；逐元情形有 $w(X dot.o Y) <= 2 w(X) w(Y)$，而当 $A >= 0$ 且 $op("Re") A_(i i) <= c$ 时 $w(A dot.o B) <= c w(B)$。常数 $4$ 与 $2$ 由二阶幂零移位矩阵取到。

Schur 乘子范数 $norm(A)_m$ 是算子 $B mapsto norm(A dot.o B)$ 的范数。定义分解范数 $gamma_2 (A)$ 为 $r_max (X) c_max (Y)$ 对一切分解 $X Y = A$ 的下确界。

#theorem[Grothendieck 分解恒等式][
对任意有限矩阵 $A$ 有 $norm(A)_m = gamma_2 (A)$；等价地，$gamma_2 (A) <= c$ 当且仅当存在半正定矩阵 $D_1, D_2$ 使分块矩阵 $mat(delim: "(", D_1, A; A^*, D_2)$ 半正定。
]

#proof[上界由分解 $A = X Y$ 逐元写出 $A dot.o B$ 的分解得到；下界取紧性保证的平衡分解，再由内积表示构造相应的 Schur 乘子。]

若 $A$ 的秩不超过 $k$ 且各元绝对值不超过 $M$，则 $gamma_2 (A) <= sqrt(k) M$，因而 $norm(A dot.o B) <= sqrt(k) M norm(B)$；全一矩阵与二阶 Hadamard 矩阵说明该界不可改进。

设 $t mapsto A(t)$ 为光滑厄米矩阵族，$(lambda(t), u(t))$ 为归一化特征对。

#theorem[Hadamard 变分公式][
$ lambda'(t_0) = lr(chevron.l u(t_0), A'(t_0) u(t_0) chevron.r) $；
对线性扰动 $A(t) = A_0 + t V$，若 $lambda(t_0)$ 为单特征值，$b_j$ 为 $A(t_0)$ 的特征基、特征值为 $mu_j$，则
$ lambda''(t_0) = 2 sum_(j != i) abs(lr(chevron.l b_j, V b_i chevron.r))^2 / (mu_i - mu_j) $。
]

#proof[对特征方程求导并与特征向量作内积，一阶导给出前式；将正交的特征向量导数公式代入二阶导即得后式。]

特征值对矩阵连续：若 $A_k -> A$ 逐元收敛，则特征值多重集最终可与 $A$ 的特征值一一对应，使对应特征值之差小于任意给定的 $epsilon$；单特征值矩阵构成开集，实矩阵的实特征值个数在该集合上局部不变。Gershgorin 圆盘给出谱半径上界 $hat(rho)(A) = min (max_i sum_j abs(A_(i j)), max_j sum_i abs(A_(i j)))$，每个特征值 $mu$ 满足 $abs(mu) <= hat(rho)(A)$；对厄米矩阵还有 $norm(A) <= max_i (abs(A_(i i)) + sum_(j != i) abs(A_(i j)))$。若 $A - I$ 厄米且各行圆盘半径不超过 $r < 1$，则 $A$ 可逆，$norm(A^(-1)) <= (1 - r)^(-1)$，条件数不超过 $(1 + r) / (1 - r)$。

最后考虑带参数矩阵的拓扑不变量。对环面上光滑且有能隙的厄米 Bloch 哈密顿量 $H(p)$，Matsubara Green 函数为 $G(omega, p) = (i omega I - H(p))^(-1)$，令 $X_0 = i G$，$X_a = - G frac(partial H, partial p_a)$。

#theorem[Green 函数拓扑不变量][
$ N_3 [H] = 1 / (6 (2 pi)^2) integral sum_(sigma in S_3) op("sgn")(sigma) op("tr")(X_(sigma(0)) X_(sigma(1)) X_(sigma(2))) dif omega dif p_1 dif p_2 $
在光滑且有能隙的形变下不变。
]

#proof[被积函数在频率与动量上可积；对一条形变道路求导时，各项由循环迹的反对称性相消。]

该不变量对常酉共轭与指标重排不变，对分块直和可加，常值哈密顿量取零；两带 Pauli 模型下它化为绕数，Wilson–Dirac 模型在质量 $m = 1$ 时取值 $1$。

其余结构可概括如下。特殊酉群中每个元素都是某个无迹反厄米矩阵的指数，故 $op("SU")(N)$ 道路连通；酉矩阵的换位子满足 $norm(A B A^(-1) B^(-1) - I) <= sqrt(2) norm(A - I) norm(B - I)$。一般线性群的一步稳定化 $op("GL")_n (K) -> op("GL")_(n + 1) (K)$ 是闭嵌入，其像具有同伦扩张性质。对称矩阵束在正定度量 $B$ 下有 $B$-标准正交广义特征基，使 $A = B V op("diag")(d) V^T B$，并给出位移逆 $(A + c B)^(-1)$ 的谱公式与相应的斜投影。Paige–Saunders 广义奇异值分解同时对角化共享列维数的两个实矩阵。Grassmann 投影差的弦距离满足 $norm(X X^T - Y Y^T)_F^2 = 2 abs(p) - 2 norm(X^T Y)_F^2$，正定矩阵上的 Förstner–Moonen 距离在合同变换下不变，而二阶矩阵的数值域宽度恰等于其内切圆直径。

== 矩阵的谱变分原理、扰动界与算子范数

设 $bb(K)$ 为实数域或复数域，$A$ 为有限指标集 $n$ 上的 Hermite 矩阵。把 $A$ 的特征值按重数排成非减序列 $lambda_0 (A) <= lambda_1 (A) <= dots <= lambda_(n-1) (A)$，并简记最小、最大特征值为 $lambda_("min") (A)$ 与 $lambda_("max") (A)$。

#definition[Rayleigh 商][对非零向量 $x$，令 $R_A (x) = frac(lr((chevron.l x, A x chevron.r)), lr((chevron.l x, x chevron.r)))$。]

二次型满足 $lambda_("min") (A) chevron.l x, x chevron.r <= chevron.l x, A x chevron.r <= lambda_("max") (A) chevron.l x, x chevron.r$，且两端分别由相应特征值的单位特征向量取到。Hermite 矩阵的对角元实部都不超过 $lambda_("max") (A)$；半正定矩阵的 $k$ 次幂的对角元实部不超过 $lambda_("max") (A)^k$，而最大对角元的 $1/k$ 次幂随 $k -> infinity$ 趋于 $lambda_("max") (A)$。若 $A$ 半正定，则二次型为零蕴含 $A x = 0$；若 Rayleigh 商取到最小特征值，则 $x$ 是相应的特征向量。

#theorem[Courant–Fischer 变分刻画][设 $0 <= k < n$。对任意 $k$ 个向量 $y_1, dots, y_k$，存在与它们全部正交的单位向量 $x$ 使 $R_A (x) <= lambda_k (A)$；又存在线性无关的 $y_1, dots, y_k$，使每个与它们正交的非零向量 $x$ 满足 $R_A (x) >= lambda_k (A)$。]

#proof[取 $A$ 的标准正交特征基。属于前 $k+1$ 个特征值的特征向量张成一个 $k+1$ 维子空间，它与 $y_1, dots, y_k$ 所张成空间的正交补之交非零，取其中单位向量即得第一部分。第二部分取 $y_1, dots, y_k$ 为属于前 $k$ 个特征值的特征向量。]

#theorem[特征值交错][设 $A$、$B$ 分别为 $n$ 阶、$m$ 阶 Hermite 矩阵，$m <= n$。若存在单射线性映射 $e_1, e_2 : bb(K)^m -> bb(K)^n$，使对一切非零 $x$ 有 $R_A (e_1 x) <= R_B (x) <= R_A (e_2 x)$，则对 $0 <= i < m$ 有 $lambda_i (A) <= lambda_i (B) <= lambda_(i+n-m) (A)$。]

#proof[把 Courant–Fischer 刻画分别用于上下两侧：两个单射把 $bb(K)^m$ 中的 $k$ 维子空间映为 $bb(K)^n$ 中的 $k$ 维子空间，在这些像空间上取 Rayleigh 商的极值并比较即可。]

Hermite 矩阵的等距压缩是交错定理的特例；余维一的情形即 $lambda_i (A) <= lambda_i (B) <= lambda_(i+1) (A)$。更精细的紧交错要求存在阈值 $k$，使前 $k$ 个特征值与 $A$ 的对应特征值相等，其余取 $A$ 的高位特征值。交错还给出谱计数：若 $B$ 交错 $A$，则 $A$ 的不小于 $c$ 的特征值个数不少于 $B$ 的相应个数；特别地，若等距压缩 $U^* A U$ 的对角元都不小于 $c$，则 $A$ 至少有 $m$ 个不小于 $c$ 的特征值。

#theorem[Weyl 型扰动与逆的稳定性][设 $A$、$B$ 为同阶 Hermite 矩阵，则
$ abs(lambda_("min") (A) - lambda_("min") (B)) <= norm(A - B) $，$ lambda_("max") (A + B) <= lambda_("max") (A) + lambda_("max") (B) $。
若 $A$ 正定、$B$ Hermite、$0 <= b < 1$ 且 $norm(A - B) <= b lambda_("min") (A)$，则 $B$ 正定，且
$ norm(B^(-1) - A^(-1)) <= norm(A - B) / ((1 - b) lambda_("min") (A)^2) $。]

#proof[前两条由 Rayleigh 商的变分刻画对 $A - B$ 的二次型作估计得到。后一条先用 Weyl 界控制 $lambda_("min") (B)$ 的相对偏移，再代入预解式恒等式 $B^(-1) - A^(-1) = B^(-1) (A - B) A^(-1)$。]

对正定矩阵还有 $norm(A^(-1)) = lambda_("min") (A)^(-1)$ 与 $norm(A) norm(A^(-1)) = lambda_("max") (A) / lambda_("min") (A)$；二阶实对称矩阵在迹为正时满足 $op("det") M / op("tr") M <= lambda_("min") (M)$。对一般复矩阵，Schur 上三角化 $U^* A U = D + N$ 给出 Henrici 型扰动界：$A + E$ 的特征值到 $A$ 的谱的距离由 $norm(E)$ 的某个分数次幂控制，二阶幂零 Jordan 块的例子表明线性界不成立；正规矩阵则有精确的线性界 $norm(E)$。

#theorem[Jordan–Wielandt 扩张的谱][对 $m times n$ 矩阵 $X$，令 $S(X) = mat(delim: "(", 0, X; X^*, 0)$。则 $S(X)$ 的特征值按重数恰为 $sigma_j (X)$ 与 $- sigma_j (X)$，其中 $sigma_j (X)$ 是 $X$ 的奇异值；当 $m != n$ 时还须补上 $abs(m - n)$ 个零。按非增次序排列时，$S(X)$ 的正特征值与 $X$ 的奇异值逐项相等。]

#proof[分块特征方程给出 $X z_2 = c z_1$ 与 $X^* z_1 = c z_2$，它表明非零特征值 $c$ 的特征空间与 $X^* X$ 的 $c^2$-特征空间线性同构，重数由此相等；零特征值由维数比较给出。]

残差型界与之平行：若 $A$ Hermite、$x != 0$ 且 $norm(A x - mu x) <= epsilon norm(x)$，则 $A$ 有特征值与 $mu$ 相距不超过 $epsilon$；对任意方阵 $B$、单位向量 $u, v$ 与 $sigma >= 0$，$B$ 有奇异值与 $sigma$ 相距不超过 $frac(1, sqrt(2)) sqrt(norm(B^* u - sigma v)^2 + norm(B v - sigma u)^2)$。

#theorem[对数行列式的凹性][在正定 Hermite 矩阵锥上，$A -> log op("det") A$ 对 Loewner 序单调且严格凹。对半正定矩阵族 $B_1, dots, B_r$，逐次干扰抵消的和
$ sum_m log op("det") lr((1 + (1 + sum_(i<m) B_i)^(-1) B_m)) $
等于 $log op("det") (1 + sum_m B_m)$，因而与解码顺序无关。]

#proof[单调性由特征值的 Loewner 单调性得到；严格凹性经实化把复情形化为实对称情形，再用特征值函数的凹性。逐次干扰抵消的和是矩阵行列式引理的反复应用，故望远镜相消。]

最后考虑算子范数与矩阵族。$m times m$ 矩阵 $H_m$ 的 $(j,k)$ 元为 $1/(j+k+1)$，加权 Schur 检验给出 $norm(H_m) < pi$，其下三角 Cholesky 因子有闭式 $C_m (j,k) = sqrt(2k+1) (j!)^2 / ((j+k+1)! (j-k)!)$，且 $norm(H_n^(-1)) <= e^(4n)$。对有限矩阵族 $A_i$，记 $N_k$ 为长度 $k$ 的词乘积范数的最大值，则联合谱半径 $rho = inf_k N_(k+1)^(1/(k+1))$ 非负、相似不变，且不小于任一生成元特征值的模；若可逆矩阵 $S$ 把全体 $A_i$ 同时化为上三角阵，则 $rho$ 等于这些上三角阵对角元模的上确界。若复矩阵的特征多项式在单位圆上无根，则存在幂等投影把空间分解为稳定与不稳定子空间，双侧有界轨道必恒为零。

== 矩阵扰动、谱变分原理与对数行列式

设 $bb(R)$ 或 $bb(C)$ 为标量域，矩阵均为有限阶。下文的范数除特别说明外指欧氏算子范数。

#theorem[Neumann 扰动准则][设 $u$ 是完备赋范环中的可逆元。若 $norm(u - b) < norm(u^(-1))^(-1)$，则 $b$ 可逆，且
$ norm(b^(-1)) <= lr(( norm(u^(-1))^(-1) - norm(u - b) ))^(-1). $]

#proof[写成 $b = u (1 - u^(-1) (u - b))$，用 Neumann 级数展开 $(1 - x)^(-1)$ 并估计几何级数的余项。界是严格的：取 $u = 1$、$b = 0$ 时距离恰好等于阈值，而零元不可逆。]

同一准则可搬到 Banach 空间上的连续线性映射，并特化到实矩阵：若 $op("det") A != 0$ 且 $norm(A - B) < norm(A^(-1))^(-1)$，则 $B$ 可逆、$norm(B^(-1))$ 满足同型上界，正行列式在小扰动下保持为正。矩阵的每个元素都被算子范数控制，Frobenius 范数与算子范数互相控制，行列式在有界闭球上 Lipschitz 连续；每个正行列式矩阵可分解为任意接近单位矩阵的正行列式矩阵之积。在 无穷范数 范数下，严格行对角占优矩阵满足 $norm(A^(-1)) <= delta^(-1)$，其中 $delta$ 为各行占优余量；对角占优的行随机矩阵满足 $norm(S^(-1)) <= frac(1 + epsilon, 1 - epsilon)$，条件数同界。线性方程组 $A x = b$ 的扰动给出后验误差界 $norm(hat(x) - x) <= norm(hat(A)^(-1)) (norm(hat(b) - b) + norm(hat(A) - A) norm(x))$。在一般 $ell_p$ 诱导范数下，若 $A = V op("diag")(d) V^(-1)$，则 $A + E$ 的每个特征值与某个 $d_i$ 的距离不超过 $kappa_p(V) norm(E)$。秩一扰动满足 $op("det")(1 + u v^T) = 1 + lr(chevron.l u, v chevron.r)$，并在 $1 + lr(chevron.l v, u chevron.r) != 0$ 时具有显式逆。

#theorem[Ky Fan 变分原理][设 $A$ 为 Hermite 矩阵，特征值按递增排列为 $lambda_1 <= dots <= lambda_n$。当 $q <= n$ 时，
$ sum_(i=1)^q lambda_i = inf_(v) sum_(r=1)^q frac(lr(chevron.l v_r, A v_r chevron.r), norm(v_r)^2), $
其中下确界取遍所有标准正交 $q$ 元组，并由前 $q$ 个特征向量取到。对偶地，$q$ 个最大特征值之和等于 $op("tr")(U^H A U)$ 在列正交矩阵 $U$ 上的最大值，等号成立当且仅当 $U$ 的列空间是 $A$ 不变的。]

#proof[下界由把 $v_r$ 按特征基展开并用排序特征值的部分和不等式得到；取前 $q$ 个特征向量即达到下界。最大原理由对 $-A$ 应用最小原理得到，等号刻画由 Rayleigh 商在不变子空间上的刚性得出。]

由此得到：Loewner 序单调（$A <= B$ 时逐个排序特征值不减）、最小特征值之和的超可加性与最大特征值之和的次可加性、平移与正数倍下的协变，以及算子范数下的 Lipschitz 界 $abs(S_q(B) - S_q(A)) <= q norm(B - A)$。残差型的 Krylov–Bogoliubov 界断言：存在特征值与给定实数 $mu_0$ 的距离不超过 $norm(A v - mu_0 v) slash norm(v)$；在子空间上若 $A - mu_0$ 一致远离零，则该邻域内的特征值个数受余维数控制。

#theorem[最小奇异值][对实矩阵 $M$，令 $sigma_("min") (M) = sqrt(lambda_("min") (M M^T))$（行指标集为空时取 $0$）。则对所有 $q$ 有
$ sigma_("min") (M) norm(q) <= norm(M^T q), $
且在单位向量上取等；反之，若该不等式对某个常数 $c$ 成立，则 $c <= sigma_("min") (M)$。]

#proof[把 $M M^T$ 的最小特征向量代入 Rayleigh 商即得等号情形，一般情形由谱分解展开；逆向由取到最小特征值的单位向量得到。]

于是 $sigma_("min") (M) > 0$ 当且仅当 $M$ 行满秩，并且有 Weyl 型扰动界 $abs(sigma_("min") (M + E) - sigma_("min") (M)) <= norm(E)$；满行秩时伪逆满足 $norm(M^+) <= sigma_("min") (M)^(-1)$，并有相应的 Lipschitz 界。增列不减最小奇异值。

#theorem[对数行列式的切线不等式][设 $A$、$B$ 为正定矩阵（实对称或复 Hermite）。则
$ log op("det") B <= log op("det") A + op("tr")(A^(-1) (B - A)), $
等号成立当且仅当 $A = B$。特别地，$log op("det") A$ 在正定锥上严格凹。]

#proof[用合同变换 $A^(-frac(1,2)) B A^(-frac(1,2))$ 化为单位矩阵处的情形，再对每个特征值使用 $log t <= t - 1$ 并求和；等号要求全部特征值为 $1$。]

在可逆点处 $log op("det")$ 的 Fréchet 导数为 由 $op("tr")(A^(-1) H)$ 给出。取扩张实值函数 $phi(A) = - log op("det") A$（正定锥外取 $+infinity$），则 $phi$ 下半连续，沿正定矩阵趋近非正定矩阵时发散到 $+infinity$，因而在与正定锥相交的紧集上取到正定最小点，在凸集上最小点唯一。一阶最优性刻画为：$A$ 在凸集 $K$ 上极小化 $phi$，当且仅当对一切 $B in K$ 有 $op("tr")(A^(-1)(B - A)) <= 0$。其 Legendre–Fenchel 共轭由 Fenchel–Young 不等式 $op("tr")(Z X) <= - log op("det") Z - log op("det")(-X) - n$ 给出，等号当且仅当 $Z = (-X)^(-1)$。Loewner 序下还有次可加性：若 $0 <= B <= A$，则 $log op("det")(1 + A) - log op("det")(1 + B)$ 介于 $0$ 与 $log op("det")(1 + A - B)$ 之间。Koteljanskii 不等式 $op("det") A[S union T] op("det") A[S inter T] <= op("det") A[S] op("det") A[T]$ 表明 $log op("det") A[S]$ 在正定矩阵上次模；对奇异半正定矩阵需取扩张实值版本，不定矩阵则给出反例。相应的 Bregman 散度非负且对第一变元凸，块对角投影满足勾股型恒等式。

#remark[][其余结果包括：Kronecker 偏迹收缩是 Frobenius 内积的伴随，$norm(A times.o B) = norm(A) norm(B)$，并由此得到最小二乘投影与梯度链式法则；任意矩阵可分解为列正交矩阵与上三角矩阵之积，并给出 Schur 补型行列式界；秩 $r$ 决定性流形的切空间投影 $P_c H + H P_r - P_c H P_r$ 是 Frobenius 正交投影，最佳秩 $r$ 逼近的 Frobenius 误差与谱误差分别由奇异值尾平方和与第 $r$ 个奇异值给出；Keldysh 定理给出全纯矩阵值函数在奇点处逆的主部与正则部分分解；Kadison–Singer 二分定理、矩阵对数优超与 Lieb 凹性、连续时间 Lyapunov 正性以及 Kac–Murdock–Szegő 矩阵的 Szegő 极限定理也各有完整刻画。]

== 矩阵范数、奇异值分解与核范数邻近算子

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$，$A in M_(m times n)(bb(K))$，$A^H$ 表示共轭转置。$A$ 的紧奇异值分解是指
$ A = U op("diag")(sigma) V^H $，
其中 $U^H U = 1$，$V^H V = 1$，奇异值 $sigma_1 >= sigma_2 >= dots >= sigma_r > 0$，$r = op("rank") A$。这样的分解总存在，内维数必等于 $r$，而奇异值与分解的选取无关。在实矩阵上，核范数还可写成正半定平方根的迹 $norm(A)_"nuc" = op("tr") sqrt(A^t A)$。

#definition[矩阵范数][
对实矩阵 $A in M_(m times n)(bb(R))$，令
$ norm(A)_F = sqrt(sum_(i j) A_(i j)^2) ，quad norm(A)_"op" = sigma_1 ，quad norm(A)_"nuc" = sum_(i=1)^r sigma_i $，
依次称为 Frobenius 范数、欧氏算子范数与核范数。若 $A$ 正半定，则 $norm(A)_"nuc" = op("tr") A$。
]

#theorem[范数的比较与对偶][
对任意实矩阵 $A$ 有
$ norm(A)_"op" <= norm(A)_F <= norm(A)_"nuc" <= sqrt(min(m, n)) norm(A)_F $，
并且
$ norm(A)_F^2 <= norm(A)_"op" norm(A)_"nuc" ，quad norm(A)_"nuc" = sup_(norm(G)_"op" <= 1) op("tr")(G^t A) $。
]

前两个不等式由 $norm(A)_F^2 = sum_i sigma_i^2$ 与 $sigma_1 = norm(A)_"op"$ 得出，后两个是 Cauchy–Schwarz 不等式的直接后果；对偶公式则是 von Neumann 迹不等式取极因子 $G = U V^t$ 的结论。

算子范数还可由行、列的绝对值和估计：若每行绝对值之和不超过 $R$，每列绝对值之和不超过 $C$，则 $norm(A)_"op" <= sqrt(R C)$，这是 Schur 判别法。有界范数插值是它的对偶形式：存在 $M$ 使 $M P = Q$ 且 $norm(M)_"op" <= L$，当且仅当 $L^2 P^H P - Q^H Q$ 正半定。

奇异值对扰动相当稳定。若 $R$ 为 $n$ 阶正交矩阵而 $M$ 为任意 $n$ 阶实矩阵，则对每个指标 $k$ 有
$ abs(sigma_k(R + M) - 1) <= norm(M)_"op" $。
更精细地，$R + M$ 中异于 $1$ 的奇异值个数恰为某个 Gram 缺陷矩阵的秩，因而不超过 $2 op("rank") M$，其中常数 $2$ 不可改进。若 $A$ 与 $B - A$ 均正半定，则 $B$ 的每个奇异值、每个 Ky Fan 部分和以及任意酉不变范数都不小于 $A$ 的相应量。

#theorem[低秩逼近的最优性][
设 $A in M_(m times n)(bb(K))$，$A_r$ 为保留前 $r$ 个奇异值及相应奇异向量所得的截断奇异值分解。则对任意满足 $op("rank") X <= r$ 的 $X$ 以及任意酉不变范数 $Phi$，有
$ Phi(A - A_r) <= Phi(A - X) $。
]

#proof[
秩不超过 $r$ 的扰动使第 $j + r$ 个奇异值不超过原矩阵的第 $j$ 个奇异值，而截断残差的奇异值恰为原奇异值去掉前 $r$ 个；Ky Fan 支配不等式随即给出结论。
]

核范数的邻近算子由奇异值的逐坐标软阈值给出。

#definition[奇异值阈值算子][
对 $nu >= 0$ 与 $Y in M_(m times n)(bb(R))$，设其紧奇异值分解为 $Y = U op("diag")(sigma) V^t$，定义
$ S_nu(Y) = U op("diag")(max(sigma_i - nu, 0)) V^t $。
]

#theorem[核范数邻近算子][
设 $nu >= 0$。则 $S_nu(Y)$ 是函数
$ X mapsto nu norm(X)_"nuc" + frac(1, 2) norm(X - Y)_F^2 $
在 $M_(m times n)(bb(R))$ 上的唯一极小点。若 $nu > 0$，则 $X_0$ 为极小点当且仅当 $nu^(-1)(Y - X_0)$ 属于核范数在 $X_0$ 处的次微分；该次微分由条件 $norm(G)_"op" <= 1$ 与 $op("tr")(G^t X_0) = norm(X_0)_"nuc"$ 刻画。
]

#proof[
恒等式 $op("tr")((Y - S_nu(Y))^t S_nu(Y)) = nu norm(S_nu(Y))_"nuc"$ 给出以 $S_nu(Y)$ 为中心的变分不等式，展开二次项即得唯一性；次微分刻画由核范数的对偶公式推出。
]

阈值算子不增加秩与核范数，并且是强非扩张的：
$ norm(S_nu(Y_1) - S_nu(Y_2))_F^2 + norm((Y_1 - S_nu(Y_1)) - (Y_2 - S_nu(Y_2)))_F^2 <= norm(Y_1 - Y_2)_F^2 $。
若 $gamma > 0$ 且不超过 $norm(Z)_"nuc"$，则闭核范数球 $lr(\{ C | norm(C)_"nuc" <= gamma \})$ 上的 Frobenius 投影存在且唯一，它等于 $S_zeta(Z)$，其中 $zeta >= 0$ 是满足 $norm(S_zeta(Z))_"nuc" = gamma$ 的唯一阈值。

#theorem[正交 Procrustes 问题][
设 $L, M in M_(m times n)(bb(R))$。则
$ min_(Q^t Q = 1) norm(L - M Q)_F^2 = norm(L)_F^2 + norm(M)_F^2 - 2 norm(L^t M)_"nuc" $。
正交矩阵 $Q$ 达到该极小值，当且仅当 $Q$ 属于使 $P mapsto op("tr")(L^t M P)$ 在算子范数单位球上达到最大值的压缩矩阵之集；该集合为单点集当且仅当 $L^t M$ 可逆。
]

#proof[
展开平方后只需在正交群上最大化 $op("tr")(L^t M Q)$，von Neumann 迹不等式给出上界 $norm(L^t M)_"nuc"$，极因子 $V U^t$ 给出等号；由奇异值分解的块参数化可得全部极大元。
]

正交极分解是同一变分原理的另一种表述：当 $m >= n$ 时，$B = P Lambda$，其中 $P$ 列正交，$Lambda$ 为 $B^H B$ 的正半定平方根且唯一，而 $P$ 唯一当且仅当 $op("rank") B = n$；此时 $norm(B)_"nuc"$ 正是 $op("tr")(P^H B)$ 在列正交矩阵上取到的最大值。最小正奇异值 $sigma_min$ 则刻画值域上的强制性：$B^H$ 在 $B$ 的值域上把每个向量至少伸长 $sigma_min$ 倍，而 Moore–Penrose 伪逆的算子范数恰为 $sigma_min^(-1)$。

== 矩阵铅笔、扰动理论与伪逆

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$，$n$ 为有限指标集；矩阵均为 $n times n$ 矩阵，$A^H$ 表示共轭转置，$norm(dot)$ 与 $norm(dot)_F$ 分别为欧氏算子范数与 Frobenius 范数，$rho$ 为谱半径。

#definition[粒子-空穴矩阵][对 $A,B$，令 $H(A,B)=mat(delim: "(", A, B; overline(B), overline(A))$，$Sigma=mat(delim: "(", 1, 0; 0, -1)$，其中 $overline(B)$ 为逐元素共轭。$H(A,B)$ 为厄米矩阵当且仅当 $A$ 厄米且 $B$ 对称。]

#definition[谱正部分与谱伪行列式][对厄米矩阵 $A$，令 $A_+=f_+(A)$，其中 $f_+(t)=max(t,0)$；并令 $op("det")^*(A)$ 为 $A$ 的非零特征值（计重数）之积，空积取 $1$。]

#theorem[Casida 约化与伪酉对角化][设 $A,B$ 为实对称矩阵，$S=frac(1,sqrt(2))mat(delim: "(", 1, 1; 1, -1)$。则 $S^top H(A,B)S=mat(delim: "(", A+B, 0; 0, A-B)$，故 $H(A,B)$ 正定当且仅当 $A+B$ 与 $A-B$ 均正定。此时存在 $X,Y$ 与严格正的 $omega_1,dots,omega_n$，使配对矩阵 $U=mat(delim: "(", X, Y; Y, X)$ 在 $Sigma$-正交意义下将 $H(A,B)$ 对角化；铅笔 $H(A,B)-z Sigma$ 在 $z != plus.minus omega_i$ 时可逆，其预解式经 $U$ 分解。]

#proof[第一式由分块乘法直接得到；其余由正定矩阵的谱定理与 Sylvester 惯性定理推出。]

#theorem[铅笔正性的谱半径判据][设 $A$ 正定、$B$ 半正定。则 $A-B$ 半正定当且仅当 $rho(A^{-1}B)<=1$，$A-B$ 正定当且仅当 $rho(A^{-1}B)<1$；两者分别等价于 $norm(A^{-1/2}B A^{-1/2})<=1$ 与 $<1$。若只设 $B$ 厄米，则 $A-B$ 与 $A+B$ 同时半正定当且仅当 $rho(A^{-1}B)<=1$。]

#proof[令 $K=A^{-1/2}B A^{-1/2}$，则 $A-B=A^{1/2} (1-K)A^{1/2}$，而 $A^{-1}B$ 与 $K$ 相似；厄米矩阵 $1-K$ 半正定当且仅当 $K$ 的特征值均不超过 $1$。]

更一般地，对可逆 $S$ 与厄米 $A$，$S^H A S$ 的第 $i$ 个特征值形如 $theta lambda_i(A)$，其中 $lambda_"min"(S S^H)<=theta<=lambda_"max"(S S^H)$；特征值非正时两端互换。由此得到对称化铅笔 $Q^{-1/2}P Q^{-1/2}$ 在 $0<=P<=Q$ 时特征值落在 $[0,1]$ 内等变体。对实对称铅笔 $(A,B)$，若 $B$ 正定，则广义 Rayleigh 商 $frac(v^top A v, v^top B v)$ 的下确界可达，称为最小广义特征值，并对合同变换不变。

#theorem[特征值与极因子的扰动界][设 $A=V D V^{-1}$，$D$ 为对角矩阵。则 $A+E$ 的每个特征值 $mu$ 满足 $min_i abs(mu-d_i)<=norm(V)norm(V^{-1})norm(E)$。若 $A$ 可逆，则使 $A+E$ 奇异的秩一扰动的最小算子范数恰为 $norm(A^{-1})^{-1}$。设 $B_i=U_i H_i$ 为列酉的极分解，$H_i$ 半正定，则 $norm(U_1-U_2)<=frac(2, sigma_"min"(B_1)+sigma_"min"(B_2)) norm(B_1-B_2)$。]

#proof[前两式由 $V^{-1}(A+E)V=D+V^{-1}E V$ 与秩一扰动的显式构造得到；末式由缺陷 $U_2^H U_1-1$ 所满足的 Sylvester 方程及正定部分的强制性得到。]

厄米铅笔 $H_0+t F$ 的排序特征值关于 $t$ 以 $norm(F)$ 为常数 Lipschitz 连续；单特征值处可微，导数为 $chevron.l u, F u chevron.r$，其中 $u$ 为单位特征向量，重特征值处有无条件的右 Dini 斜率界与积分型变分界。残差方法给出 Krylov–Bogoliubov–Weinstein 界与 Kato–Temple 不等式。对伪逆 $A^dagger$ 有 Wedin 型界 $norm(B^dagger-A^dagger)<=(norm(B^dagger)norm(A^dagger)+norm(B^dagger)^2+norm(A^dagger)^2)norm(B-A)$，且伪逆在秩不变时连续。

#theorem[半正定投影与伪行列式不等式][对厄米 $A$ 与半正定 $B$，有 $norm(A-A_+)_F<=norm(A-B)_F$，等号仅当 $B=A_+$；映射 $A mapsto A_+$ 非扩张，且 $norm(A_+-B_+)_F^2<=chevron.l A-B, A_+-B_+ chevron.r$。若 $A,B$ 半正定、像空间相同且秩为 $r>=1$，则 $op("det")^*(A+B)^(1/r)>=op("det")^*(A)^(1/r)+op("det")^*(B)^(1/r)$。]

#proof[正、负谱部分在 Frobenius 内积下正交，故 $norm(A-B)_F^2>=norm(A-A_+)_F^2+norm(A_+-B)_F^2$；伪行列式的结论由限制到共同像空间上的合同分解得到。]

其余方向可概括如下。厄米矩阵伪逆的迹等于非零特征值倒数之和；伪逆序 $D^dagger<=C^dagger$（$C<=D$ 厄米）当且仅当两者核相同且负惯性相同，半正定时只需核相同。两个半正定矩阵可同时合同对角化为非负对角矩阵。复矩阵族的同时酉相似由星字迹的等式刻画，次数不超过 $2n^2$ 的字即足够。对 $1<=p$，$p$-数值半径满足 $frac(1,2)norm(A)_p<=omega_p(A)<=norm(A)_p$，且等于 $sup_(alpha^2+beta^2=1)norm(alpha op("Re")A+beta op("Im")A)_p$；$q$-数值域是紧凸集。Stiefel 矩阵对的主角度满足 Mirsky 扰动不等式与 CS 分解。半正定乘积 $A B$ 与对称化 $A^{1/2}B A^{1/2}$ 同谱且特征值非负，并满足 Fiedler 行列式不等式与 Lidskii–Wang–Zhang 乘积界。分块拼接的参数导数满足乘积、求逆与幂的 Leibniz 法则，并给出指数矩阵导数的 Laplace 变换恒等式。

== 矩阵分解、范数与谱扰动

设 $K$ 为 $bb(R)$ 或 $bb(C)$，本节矩阵均定义在有限指标集上。

#definition[奇异值分解与伪逆][矩阵 $W in M_(m times n)(K)$ 的有序酉奇异值分解是 $W = U Sigma V^H$，其中 $U$、$V$ 为酉矩阵，$Sigma$ 为矩形对角矩阵，对角元为非负递减的奇异值 $sigma_1 >= dots >= sigma_(min(m,n))$。相应的伪逆为 $W^dagger = V Sigma^dagger U^H$，$Sigma^dagger$ 把非零奇异值换成倒数。]

#theorem[分解的存在性与唯一性][每个有限矩阵都有有序酉奇异值分解，奇异值向量唯一，正奇异值的个数等于 $W$ 的秩。列数不超过行数的实矩阵有正交薄奇异值分解，从而有右极分解 $M = W H$：$W$ 列正交，$H = (M^T M)^(1/2)$ 半正定且由 $M$ 唯一确定，列满秩时 $W = M H^(-1)$ 也唯一。四元数方阵也可写成 $A = U D V$，$U$、$V$ 为四元数酉矩阵，$D$ 为非负递减对角阵。]

证明是对 Gram 矩阵 $W^H W$ 作谱分解并归一化各列；极分解由平方根给出，四元数情形经 $2 times 2$ 复块表示化归复情形。

范数估计以 Rayleigh 商夹逼为基础：实对称 $B$ 满足 $lambda_("min")(B) norm(x)^2 <= chevron.l x, B x chevron.r <= lambda_("max")(B) norm(x)^2$；$B$ 半正定时 $lambda_("min")(B) norm(x) <= norm(B x) <= lambda_("max")(B) norm(x)$，且 $lambda_("max")(B) <= op("tr")(B)$。$M^T M$ 半正定，故 $norm(M x)$ 夹在 $sqrt(lambda_("min")(M^T M)) norm(x)$ 与 $sqrt(lambda_("max")(M^T M)) norm(x)$ 之间。岭正则预解式 $(A^T A + 1)^(-1)$ 的谱范数不超过 $1$、迹不超过阶数，更一般的正定正则化形式有相应的范数界与迹界。

#proposition[秩一平方的 Frobenius 距离][设 $iota$ 为含 $n$ 个元素的非空有限指标集，$x, y in bb(R)^iota$，$R = x y^T$。则
$ norm(1 - R^2)_F^2 = n - 2 chevron.l x, y chevron.r^2 + chevron.l x, y chevron.r^2 norm(x)^2 norm(y)^2 >= n - 1, $
等号当且仅当 $x$ 为 $y$ 的标量倍且 $norm(x) norm(y) = 1$；故全局最小值为 $n - 1$。]

#proof[代入 $R^2 = chevron.l x, y chevron.r x y^T$ 并按元素展开平方和；下界来自一个非负代数分解，等号条件即柯西–施瓦茨不等式的等号情形。]

#theorem[加性秩一扰动的交错与单调性][设 $lambda_1 > dots > lambda_n$，$b in bb(R)^n$ 各分量非零，$alpha > 0$。则 $op("diag")(lambda) + alpha b b^T$ 的特征值 $mu_1, dots, mu_n$ 唯一地满足
$ mu_1 > lambda_1 > mu_2 > dots > mu_n > lambda_n, $
且 $mu_j$ 是方程 $alpha sum_k b_k^2 / (x - lambda_k) = 1$ 在第 $j$ 个间隙中的唯一根。固定 $j$ 时 $alpha |-> mu_j$ 严格递增；对应于 $mu_j$ 的归一化特征向量正比于 $b_k / (mu_j - lambda_k)$，不同根的特征向量两两正交。]

#proof[行列式恒等式 $op("det")(op("diag")(lambda) + alpha b b^T - x I) = product_k (lambda_k - x) lr((1 - alpha sum_k b_k^2 / (x - lambda_k)))$ 把问题化为有理函数在各间隙上的严格单调性。]

单点对角扰动有平行的预解式刻画：若 $B + t E_(x x)$ 有特征值 $z$ 的单位特征向量且其 $x$ 分量非零，则 $B - z I$ 可逆时 $t = -1 / ((B - z I)^(-1))_(x x)$，$B - z I$ 奇异时 $t$ 仍由同一条件唯一确定。

#theorem[实矩阵的块三角化][每个实方阵 $M$ 都正交相似于实准上三角矩阵：对角块为 $1 times 1$ 与 $2 times 2$，每个 $2 times 2$ 块的特征多项式在 $bb(R)$ 上不可约。若只要求可逆相似，则可化为实共形块 Schur 形，对角块为实数或 $mat(delim: "(", a, -b; b, a)$（$b > 0$），且对任意 $epsilon > 0$ 可用正对角相似把严格块下三角部分的 Frobenius 范数压到 $epsilon$ 以下。]

这是沿实特征根或不可约二次因子取一维、二维不变子空间并逐块压缩的结果。由此得到实矩阵指数的判据：没有非正实特征根的方阵是某个实矩阵的指数，行列式为正的方阵恰为两个实矩阵指数之积，行列式为负时再左乘一个单坐标反射，可逆矩阵的连通分支由行列式的符号决定。又 $A^k -> 0$ 当且仅当谱半径小于 $1$，此时对任意更大的 $r$ 存在正定 $P$ 使 $norm(A x)_P <= r norm(x)_P$；对有限矩阵族，联合谱半径小于 $r < 1$ 时 Rota–Strang 适配范数使每个生成元成为压缩，相应的仿射迭代函数系统双曲。

#theorem[矩阵符号函数的旋转积分表示][设 $N in M_m(bb(C))$ 的谱与虚轴不交。令
$ S(N) = frac(1, pi) integral_0^pi (cos theta I + i sin theta N)^(-1) (cos theta N + i sin theta I) dif theta. $
则 $S(N)$ 可逆、$S(N)^2 = I$ 且与 $N$ 交换；$N$ 的特征值全在开右半平面时 $S(N) = I$。若 $N V = V E$ 且 $V$ 的列作用单射，则 $S(N) V = V$ 当且仅当 $E$ 的特征值全在开右半平面。]

#proof[谱条件保证被积矩阵对一切角度可逆；预解式的交织恒等式把积分沿 $V$ 化为对 $E$ 的同类积分，右半平面情形逐元求值。]

以递减奇异值定义 $norm(A)_p = (sum_i sigma_i(A)^p)^(1/p)$（$p > 0$）：它控制算子范数并在 $p -> infinity$ 时收敛于算子范数；当 $1/r = 1/p + 1/q$ 时 $norm(A B)_r <= norm(A)_p norm(B)_q$。Hermitian 矩阵指数满足 $norm(exp(t H))_(1/t) = (op("tr")(exp H))^t$，结合交错乘积的 Hölder 界给出 $X |-> op("tr")(exp X)$ 各阶导数的范数界。变分一侧，多维复二次分式变换在 $B$ 正定时以 $chi = B^(-1) a$ 为唯一最大点，最大值为 $"Re" chevron.l a, B^(-1) a chevron.r$，对偶的 MMSE 二次型唯一极小并由 Sherman–Morrison 恒等式给出 MMSE–SINR 关系；Hermitian 矩阵上 $log det$ 的一阶切线不等式取等当且仅当两矩阵相等，$A |-> -log det A$ 在正定矩阵上严格凸，相对对数行列式在正定矩阵上凸。

交错与泛型性方面，分块压缩的特征值与原矩阵交错，紧交错迫使分块为等距分块。Hermitian 矩阵的相邻首主子矩阵满足单步 Cauchy 交错，谱不相交即推出全部首主子矩阵特征值单重；由此得到 Deift 定理：首正则对称矩阵构成开集，在含有正则矩阵的对称子空间中稠密且补集为零测集。压缩感知一侧，$k$-限制等距常数是使 $(1 - delta) norm(x)^2 <= norm(G x)^2 <= (1 + delta) norm(x)^2$ 对一切 $k$-稀疏 $x$ 成立的最小的 $delta$；它可达并随 $k$ 单调，小于 $1$ 时 $k$ 小于 $G$ 的 spark。秩限制版本对秩不超过 $r$ 的矩阵给出等距常数，其小于 $1$ 保证低秩矩阵上的单射性与双线性极化界。

== 酉三角化、正定锥与奇异值不等式

设 $A^dagger$ 表示复矩阵 $A$ 的伴随，$norm(A)_F$ 为 Frobenius 范数。矩阵的正规性可由它与自身伴随的交换子刻画，而 Schur 三角化把这一性质化为对三角矩阵的估计。

#definition[自交换子与偏离量][
设 $A in M_n(bb(C))$。其自交换子为 $[A^dagger, A] = A^dagger A - A A^dagger$，且 $A$ 正规当且仅当它为零。记 $lambda_1, dots, lambda_n$ 为 $A$ 的特征值（计代数重数），定义 Schur 偏离量
$ Delta_F^2(A) = norm(A)_F^2 - sum_(i=1)^n abs(lambda_i)^2. $
]

#theorem[酉三角化与 Henrici–Eberlein 界][
每个复方阵都酉相似于上三角矩阵；一族两两交换的复方阵可被同一个酉矩阵同时化为上三角矩阵。正规的上三角矩阵必为对角矩阵，因而在 $T = U^dagger A U$ 为上三角时
$ Delta_F^2(A) = sum_(i<j) abs(T_(i j))^2 >= 0, $
并且
$ 12 (Delta_F^2(A))^2 <= (n^3 - n) norm([A^dagger, A])_F^2. $
]
#proof[对维数归纳，每一步取一个特征向量并扩充为标准正交基；交换族情形取公共特征向量。正规性由比较三角矩阵与其伴随的元素得到。末一不等式由自交换子的元素估计与非对角元的平方和估计推出。二阶幂零块满足 $Delta_F^2 = 1$、$norm([N^dagger, N])_F^2 = 2$，说明常数在 $n = 2$ 时最佳。]

对于 Hermite 矩阵，三角化可加强为对角化。

#theorem[交换族的同时对角化][
一族 Hermite 矩阵可由同一个酉矩阵同时对角化，当且仅当它们两两交换；对实对称矩阵，酉矩阵可取为实正交矩阵。指标族不必有限。
]
#proof[必要性来自对角矩阵的交换性。充分性对维数归纳：交换的算子保持彼此的特征空间，且对称算子保持正交补，故可取公共特征向量张成标准正交基。]

若两两交换的实对称矩阵 $W_1, dots, W_m$ 被正交矩阵 $U$ 同时对角化，特征值记为 $lambda_(i k)$，则 Kronecker 铅笔 $I times.o A + sum_i W_i times.o M_i$ 相似于分块对角矩阵，其特征多项式为 $product_k chi_(A + sum_i lambda_(i k) M_i)(X)$。在 $3 times 3$ 的情形，酉相似由七个混合迹不变量完全刻画；六个迹相同而第七个不同的矩阵则不酉相似。

对分块 Hermite 矩阵 $mat(delim: "(", A, B; B^dagger, D)$，当 $D$ 可逆时称 $A - B D^(-1) B^dagger$ 为其 Schur 补。

#theorem[Schur 补的变分刻画与单调性][
设 $D$ 正定。块矩阵半正定当且仅当其 Schur 补半正定，且
$ x^dagger (A - B D^(-1) B^dagger) x = min_u lr((x, u))^dagger mat(delim: "(", A, B; B^dagger, D) lr((x, u)). $
若两组块矩阵在 Loewner 序下有序，右下块均正定，则相应的 Schur 补保持同一序。
]
#proof[配方恒等式给出变分刻画，并由此得到块正性的等价性；单调性由最小值表示直接比较得到。右下块只可逆而不正定时，单调性失效。]

Hadamard 乘积 $A dot.o B$ 与几何平均是正定锥上的两种基本运算。

#theorem[Schur 乘积与几何平均][
两个半正定矩阵的 Hadamard 乘积仍半正定；若其中之一正定而另一个的对角元全为正，则乘积正定。半正定矩阵的 Kubo–Ando 几何平均 $G(A, B)$ 是 $(A + epsilon I)$ 与 $(B + epsilon I)$ 的正定几何平均当 $epsilon -> 0^+$ 时的逐元极限；它对称、幂等、联合单调，满足合同等变性与算术–几何平均不等式，并且是使块矩阵 $mat(delim: "(", A, H; H, B)$ 半正定的最大 Hermite 矩阵 $H$。
]
#proof[Schur 乘积定理由 $A dot.o B = P^dagger (A times.o B) P$ 得到，其中 $P$ 是对角选取矩阵，而 Kronecker 乘积的正性来自谱分解。几何平均的性质由正定情形的相应性质沿单调正则化取极限得到；最大性则由块正性的 Schur 补刻画推出。]

记 $sigma_1(A) >= dots >= sigma_n(A)$ 为奇异值。

#theorem[奇异值重排与行列式不等式][
对任意复方阵 $A, B$ 有
$ abs(op("det")(A + B)) <= product_(i=1)^n (sigma_i(A) + sigma_(n+1-i)(B)). $
特别地 $abs(op("det")(A)) <= (norm(A)_F / sqrt(n))^n$；若各元素模不超过 $M$，则 $abs(op("det")(A)) <= n^(n/2) M^n$。
]
#proof[第一个不等式由反向配对的乘法重排不等式与奇异值分解得到，后两条分别把 Frobenius 范数与元素模的界代入即可。]

乘法重排还给出：若 $B$ 半正定，则
$ log op("det")(I + A B A^T) <= sum_i log (1 + sigma_i(A)^2 sigma_i(B)), $
而 von Neumann 迹不等式取等当且仅当两个矩阵具有同时的正交奇异值分解。扰动方面，奇异值满足 $abs(sigma_i(A) - sigma_i(B)) <= norm(A - B)$；秩为 $r$ 的矩阵 $A$ 与其扰动的前 $r$ 维左奇异子空间满足
$ norm(U U^T - hat(U) hat(U)^T) <= 2 norm(hat(A) - A) / sigma_r(A), $
单个简单奇异向量的主角估计则由奇异值间隙控制。

对角矩阵的秩一扰动可化为长期方程 $f(x) = sum_k w_k / (a_k - x)$：扰动矩阵的行列式分解为 $product_k (a_k - x)(1 - c f(x))$。当 $a_k$ 严格递增、$w_k = v_k^2 > 0$、$c > 0$ 时，$c f(x) = 1$ 的根唯一地与 $a_k$ 交错，相应特征向量构成标准正交基；对称矩阵的对角预解式具有 Stieltjes 分式表示，其奇点集至多有 $2n - 1$ 个点。

== 矩阵的谱、几何与最佳逼近

设 $A$ 为 Hermite 矩阵，特征值为 $lambda_1, dots, lambda_n$，$f$ 为实函数。一阶差商矩阵 $Gamma(f, A)_(i j) = f lr([lambda_i, lambda_j])$ 刻画了谱函数 $A -> f(A)$ 的导数：若 $A = U "diag"(lambda) U^*$，则 $D f(A)(H) = U (Gamma(f, A) dot.o (U^* H U)) U^*$，其中 $dot.o$ 为 Schur 乘积。迹谱函数 $Phi_f(A) = op("tr")(f(A))$ 的梯度为 $H -> op("tr")(f'(A) H)$，二阶导数由对 $f'$ 的同一公式给出；当 $f'$ 在包含谱的凸集上为凸函数时，$Gamma(f, A)_(i j) <= (f'(lambda_i) + f'(lambda_j)) / 2$。对长方矩阵 $X$，Hermite 块扩张 $S(X) = mat(delim: "(", 0, X; X^*, 0)$ 保持 Euclid 谱范数；若 $f$ 为偶函数且 $f(0) = 0$，则 $op("tr")(f(S(X))) = 2 sum_i f(sigma_i(X))$，特别地核范数加倍。

借助连续函数演算，在特征值 $x$ 处取 $x^(-1)$（在 $0$ 处取 $0$）可定义 Hermite 矩阵的谱伪逆 $A^+$。它满足四个 Penrose 方程并由之唯一刻画，保持 Hermite 性与正半定性，且 $(A^+)^+ = A$。投影 $A A^+$ 是到 $A$ 的值域的正交投影，幂等且算子范数不超过 $1$。Albert 广义 Schur 补定理断言：分块矩阵 $mat(delim: "(", A, B; B^*, D)$ 半正定，当且仅当 $A$ 半正定、$B (1 - A A^+) = 0$ 且 $A - B A^+ B^*$ 半正定。

#theorem[谱块 Gershgorin 定位][设 $B = (B_(i j))$ 为分块方阵，$mu$ 为其特征值。则存在指标 $i$，使 $B_(i i) - mu$ 不可逆，或 $1 <= sum_(j != i) norm((B_(i i) - mu)^(-1) B_(i j))$。特别地，若每个 $B_(i i)$ 可逆且 $sum_(j != i) norm(B_(i i)^(-1) B_(i j)) < 1$，则 $B$ 可逆。]

#proof[将特征向量按块分解并估计各块方程；可逆性结论是 $mu = 0$ 情形的逆否命题。]

记 $sqrt(A)$ 为正半定矩阵的主平方根。

#theorem[平方根的 Hölder 扰动估计][对任意正半定矩阵 $S, T$，有 $norm(sqrt(S) - sqrt(T)) <= sqrt(norm(S - T))$，常数 $1$ 不可改进。]

#proof[由正锥上平方根的算子单调性与块矩阵表示，把差分解为可交换部分与交换子部分分别估计。]

即使秩退化，平方根仍保持 Lipschitz 正则性：若矩阵场 $A(x)$ 二阶连续可微、处处半正定且二阶导数一致有界，则 $x -> sqrt(A(x))$ 为 Lipschitz 映射；仅有一阶连续可微性则不够。对长方矩阵，Gram 矩阵的平方根满足 $norm(sqrt(A A^*) - sqrt(B B^*)) <= sqrt(norm(A - B) (norm(A - B) + 2 norm(B)))$。

记 $d(A, "SO"(n)) = op("inf")_(R in "SO"(n)) norm(A - R)$，范数取 Frobenius 范数。特殊正交群紧，故下确界可达；该距离在左乘特殊正交矩阵与转置下不变，且为零当且仅当 $A in "SO"(n)$。

#theorem[平面矩阵到特殊正交群的距离][对任意 $2 times 2$ 实矩阵 $A$，有 $d(A, "SO"(2))^2 = norm(A)^2 + 2 - 2 sqrt(norm(A)^2 + 2 op("det") A)$。若 $op("det") A >= 0$，则 $d(A, "SO"(2)) <= norm(A^T A - 1)$。]

#proof[恒等式 $norm(A)^2 + 2 op("det") A = (a_(11) + a_(22))^2 + (a_(21) - a_(12))^2$ 把极小化化为单变量三角极值问题；后一断言由 $norm(A^T A - 1)^2 = norm(A)^4 - 2 (op("det") A)^2 - 2 norm(A)^2 + 2$ 与前一公式比较得出。]

设 $v_1, v_2, v_3$ 为平面上单位正三角形的三条边向量。则 Cauchy–Green 应变 $norm(A^T A - 1)^2$ 可由三个伸长量 $norm(A v_i)^2 - 1$ 精确重构；若 $op("det") A >= 0$ 且 $abs(norm(A v_i) - 1) <= 1$，则 $d(A, "SO"(2))^2 <= 58 norm(A^T A - 1)^2$，对一般的非负误差界也有相应的定量形式。

#theorem[Kabsch–Umeyama 定理][设 $A = U Sigma V^T$ 为实矩阵 $A$ 的奇异值分解，取 $s = 1$ 若 $op("det")(U V) > 0$，否则取 $s = -1$，并令 $R_0 = U "diag"(1, dots, 1, s) V^T$。则 $R_0 in "SO"(n)$，且对一切 $R in "SO"(n)$ 有 $op("tr")(R A^T) <= op("tr")(R_0 A^T)$。]

#proof[把迹改写为 $op("tr")(R V Sigma U^T)$ 并对正交矩阵的对角元作 Abel 分部估计；行列式为 $-1$ 的正交矩阵以 $-1$ 为特征值，其迹不超过 $n - 2$，故最后一位奇异值须带符号修正。]

若 $H = sum_i w_i x_i y_i^T$ 是两族向量的加权互协方差矩阵，则以其奇异值分解代入上述定理，即得加权最小二乘 $Q -> sum_i w_i norm(x_i - Q y_i)^2$ 在 $"SO"(n)$ 上的全局极小点。

#definition[Stiefel 流形的切空间与法空间][实 Stiefel 流形为 $cal(S)(n, r) = lr(\{ Z in bb(R)^(n times r) | Z^T Z = 1 \})$。在 $Z$ 处，切空间由满足 $D^T Z + Z^T D = 0$ 的 $D$ 组成，法空间由形如 $Z S$（$S$ 对称）的矩阵组成；环境 Euclid 梯度 $G$ 对应的典范梯度为 $op("grad") f(Z) = G - Z G^T Z$。]

切空间投影有显式公式，其法向分量为 $Z$ 乘以对称矩阵，并满足勾股分解；典范梯度与该投影的范数相差不超过两倍。极分解回缩满足一阶界 $norm(P(Z + D) - Z) <= norm(D)$，QR 回缩满足二阶界 $norm(Q(Z + D) - (Z + D)) <= 2 norm(D)^2$。流形在每点法向正则，Fréchet 法锥恰为法空间；线性函数限制在流形上的临界点由典范梯度为零刻画。

#corollary[典范梯度的充分下降性][在 $Z in cal(S)(n, r)$ 处有 $norm(op("grad") f(Z))^2 <= 2 lr(chevron.l G, op("grad") f(Z) chevron.r)$。因此对具有一阶与二阶界的回缩，沿负典范梯度回缩一步所得函数值充分下降。]

其余结果可概括如下。旋转 Stroh 矩阵族的旋转声学张量在一切角度正定，当且仅当首末系数正定且二次矩阵铅笔对一切实参数正定；此时 Barnett–Lothe 积分矩阵对称正定，平均 Stroh 矩阵的平方为 $-1$ 并与原 Stroh 矩阵可交换，表面阻抗矩阵为 Hermite 且满足代数 Riccati 方程，相应二次特征值方程的解在谱实部为正的条件下唯一。若 $A = H J H^(-1)$ 且 $norm(J) <= 1 - gamma$、$norm(H) norm(H^(-1)) <= kappa$，则 $norm(A^k) <= kappa (1 - gamma)^k$，幂级数可和且等于 $(1 - A)^(-1)$。Pick 不等式给出反对称部分元素有界时特征值虚部的界，并推出反对称矩阵的谱范数界。沿单射取子矩阵不增大任何奇异值、谱范数与低秩截断残差。正半定矩阵族的迹、正则化对数行列式与秩分别给出多阵秩函数与次模函数。Kiefer–Wolfowitz 最优设计与 Batson–Spielman–Srivastava 谱稀疏化分别给出有限生成集上的最优权与稀疏近似。特殊酉群的指数映射满射，Lie–Trotter 乘积公式成立，且生成其 Lie 代数的子集的单参数子群生成整个群。

== 矩阵分析专题：块奇异值、块圆盘与各向同性矩阵函数

设 $E$ 为有限维复内积空间。记 $sigma_0(M) >= sigma_1(M) >= dots$ 为算子 $M$ 的奇异值，$K_k(M) = sum_(j<k) sigma_j(M)$ 为第 $k$ 个 Ky Fan 和，$prec_w$ 表示弱优超。若实对称矩阵 $A = U "diag"(d) U^T$，而 $f$ 是坐标置换等变的元组映射，则定义谱提升 $Phi_f(A) = U "diag"(f(d)) U^T$；它与特征基的选取无关，并给出正交等变的矩阵映射。对分块矩阵 $A$，以 $A_(i j)$ 记其第 $(i,j)$ 块，并记最小模 $m(M) = norm(M^(-1))^(-1)$，它等于 $M$ 的最小奇异值。

#theorem[Ando 弱优超不等式][设 $S_1, dots, S_m$ 为正算子，$alpha_1, dots, alpha_m$ 为复标量。则
$ sigma(sum_l alpha_l S_l) prec_w sigma(sum_l abs(alpha_l) S_l) $，
特别地 $K_k(sum_l alpha_l S_l) <= K_k(sum_l abs(alpha_l) S_l)$。若这些正算子两两交换，则逐点有 $sigma_j(sum_l alpha_l S_l) <= sigma_j(sum_l abs(alpha_l) S_l)$。]

#proof[借助 Hermitian 膨胀把复组合化为自伴情形，再对 Ky Fan 和使用凸性；交换情形由联合谱分解逐点比较得到。]

逐点控制一般不成立：取 $S = mat(delim: "(", 1, 0; 0, 0)$ 与 $T = mat(delim: "(", 1, 1; 1, 1)$，则 $sigma_1(S+T) < sigma_1(S+i T)$，而最大奇异值与迹范数的不等式仍然成立。

#theorem[块奇异值不等式][设分块矩阵 $M = mat(delim: "(", A, C^*; C, B)$ 半正定。则对每个 $j$，
$ sigma_j(C) <= sigma_j(A plus.o B) $，且
$ 2 sigma_j(C) <= sigma_j(M) <= 2 sigma_j(A plus.o B) $；
Ky Fan 和与酉不变半范数有相应的形式。若 $X$ 自伴且 $-Y <= X <= Y$，则 $sigma_j(X) <= sigma_(floor(j/2))(Y)$。]

#proof[用 $J$-共轭把分块正性化为 Hermitian 膨胀与分块对角矩阵之间的 Loewner 链，再比较奇异值；Hermitian 膨胀使每个奇异值重复两次，由此得到指标的折半。]

转向谱的定位。令 $R_i(A) = sum_(j != i) norm(A_(i j))$，$delta_i(A) = m(A_(i i)) - R_i(A)$。

#theorem[Feingold–Varga 块圆盘定理][设 $G_i(A) = lr(\{ mu | m(A_(i i) - mu I) <= R_i(A) \})$。则 $A$ 的每个特征值都属于 $union.big_i G_i(A)$；当 $A_(i i)$ 为 Hermitian 时，$G_i(A)$ 是以 $A_(i i)$ 的特征值为圆心的闭圆盘之并。若 $delta = inf_i delta_i(A) > 0$，则 $A$ 可逆且 $norm(A^(-1)) <= delta^(-1)$；若列向余量 $delta_c$ 也为正，则 $norm(A^(-1)) <= (delta delta_c)^(-1/2)$。]

#proof[最小模的强制性给出分块向量在混合范数下的估计，对特征向量取范数最大的块即得圆盘包含；可逆性与逆的范数界由同一估计的 Neumann 级数论证得到。]

对带状块 Toeplitz 矩阵，相应的界与矩阵的阶无关。

设 $b$ 为 $[-pi, pi]^2$ 上的连续符号，$T_(N_1, N_2)(b)$ 为由 $b$ 的 Fourier 系数生成的二维块 Toeplitz–Toeplitz 块矩阵。实值符号给出实对称矩阵，可分离符号的矩阵分解为两个一维 Toeplitz 矩阵的 Kronecker 积。

#theorem[符号矩阵的二次型与谱包络][对任意向量 $w$，令 $P_w(theta_1, theta_2) = sum_j w_j e^(i(j_1 theta_1 + j_2 theta_2))$。则
$ w^* T_(N_1, N_2)(b) w = (4 pi^2)^(-1) integral_(-pi)^pi integral_(-pi)^pi b(theta_1, theta_2) abs(P_w(theta_1, theta_2))^2 dif theta_2 dif theta_1 $。
特别地，若实符号满足 $c <= f <= C$，则 $c <= lambda_"min"$ 且 $lambda_"max" <= C$；若 $f >= 0$，则矩阵半正定，若 $f$ 至少在一点严格为正，则矩阵正定。]

#proof[把二次型展开并交换求和与积分，再用 Parseval 恒等式；谱包络由 Rayleigh 商与符号的逐点比较得到。]

例如符号 $2 - cos theta_1 - cos theta_2$ 生成正定的离散 Laplace 矩阵。

设 $M$ 为复矩阵，$phi$ 在 $M$ 的谱的某开邻域上全纯。由 Riesz–Dunford 积分定义的 $phi(M)$ 与邻域的选取无关，在多项式上与代入一致，并满足谱映射定理、复合定理与相似等变性。

#theorem[主平方根][设 $A$ 的谱位于去掉负实轴的平面上。则 $A^(1/2)$ 是唯一满足 $X^2 = A$ 且特征值均在开右半平面的平方根；若 $norm(Y) < 1$，则
$ (1 - Y)^(1/2) = sum_(j >= 0) binom(1/2, j) (-Y)^j $，
并且 $norm((1-Y)^(1/2)) <= 2 - sqrt(1 - norm(Y))$，$sqrt(norm(A)) <= norm(A^(1/2))$。]

#proof[唯一性由全纯函数演算的谱映射定理得到；级数展开来自标量二项级数在单位圆盘上的一致收敛，范数界由系数绝对值之和给出。]

最后考虑各向同性矩阵函数。

#theorem[各向同性矩阵函数的表示与单调性][设 $Phi$ 是定义在谱落入 $S subset bb(R)$ 的实对称矩阵上的正交等变映射。则存在置换等变的元组映射 $f$ 使 $Phi = Phi_f$；若 $Phi$ 仅特殊正交等变而维数不低于 $3$，结论仍成立。三维时 $Phi(A) = gamma_0 I + gamma_1 A + gamma_2 A^2$，系数是三个主不变量的函数。若 $S$ 开且凸、$f$ 在 $S^n$ 上为 $C^1$，则 $Phi_f$ 在相应谱域上为 $C^1$，其 Fréchet 导数由 Daleckii–Krein 差商公式给出；$Phi_f$ 矩阵单调当且仅当 $f$ 向量单调，强单调亦然。]

#proof[同轴性表明等变映射把对角矩阵映为对角矩阵，置换等变性给出谱提升表示；导数公式由差商矩阵的对称化得到，单调性的等价性即 Birkhoff 论证。]

维数 $2$ 时该表示失效：存在保持对称性的特殊正交等变映射不把对角矩阵映为对角矩阵。类似地，归一化正半定核的样本 Gram 矩阵半正定，其归一化核矩阵的迹为 $1$；对数 Vendi 得分等于经验核协方差矩阵的 von Neumann 熵，取值介于 $1$ 与样本量之间。

== Stiefel 流形、Loewner 序与对数行列式散度

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$，$iota, kappa$ 为有限指标集，$A^H$ 表示矩阵 $A$ 的共轭转置。

#definition[Stiefel 集与 $k$-数值域][
Stiefel 集是列标准正交的 $iota times kappa$ 矩阵全体：
$ "St"(iota, kappa) = lr(\{ U | U^H U = 1 \}) $。
给定 Hermite 矩阵 $B$，$B$-加权 Stiefel 集由满足 $X^H B X = 1$ 的矩阵组成；再给定子空间 $S subset bb(C)^iota$，子空间限制的加权 Stiefel 集由列落在 $S$ 中且满足同一等式的矩阵组成。对 $k = |kappa|$，矩阵 $A$ 的 $k$-数值域是
$ W_k(A) = lr(\{ op("tr")(U^H A U) | U in "St"(iota, kappa) \}) $，
加权与子空间限制的 $k$-数值域以相应的矩阵族代替 "St"。
]

当 $B$ 正定时，左乘 $B^(1/2)$ 与 $B^(-1/2)$ 给出 "St" 与加权 Stiefel 集之间的同胚，加权 Stiefel 集因而是闭的、紧的，在复数情形下还是路径连通的；它非空当且仅当 $k$ 不超过 $iota$ 的大小，且其中每个矩阵满足 $norm(X)^2 <= k / lambda_"min"(B)$。对子空间限制的情形，取 $S$ 的任一标准正交框架 $V$ 并作压缩 $Y arrow.r.bar V Y$，即可把问题化归为 $S$ 上的矩阵 $V^H A V$。若 $U_0$ 是 $U arrow.r.bar abs(op("tr")(U^H A U))$ 在 "St" 上的局部极值点，则一阶变分条件成立，并由此得到 $A$ 沿 $U_0$ 的 Hermite 块对角化；加权与子空间限制的情形有相应的结论。

#theorem[Ky Fan 变分原理][
设 $M$ 为 $n$ 阶 Hermite 矩阵，特征值按降序排列为 $lambda_1 >= dots >= lambda_n$。若 $k <= n$ 且 $U^H U = 1$，则
$ sum_(i=n-k+1)^n lambda_i <= op("tr")(U^H M U) <= sum_(i=1)^k lambda_i $，
且两端都能取到。等号成立当且仅当 $U$ 的列空间是 $M$-不变的，且 $U^H M U$ 的特征值恰为相应的 $k$ 个极端特征值；若第 $k$ 与第 $k+1$ 个特征值之间有严格间隙，则取等框架在右乘酉矩阵的意义下唯一。
]
#proof[
把 $M$ 酉对角化并将 $U$ 的列按特征子空间展开，压缩矩阵的迹是特征值的凸组合；取极端特征向量即达到界，等号条件由逐项比较得到。
]

对 Hermite 矩阵对 $(A, B)$，若 $B$ 正定并令 $N = B^(-1/2) A B^(-1/2)$，则 $X^H A X = (B^(1/2) X)^H N (B^(1/2) X)$，而 $X^H B X = 1$ 等价于 $(B^(1/2) X)^H (B^(1/2) X) = 1$。于是 $B$-正交框架上的 Ky Fan 原理恰好对应于 $N$ 的普通 Ky Fan 原理。

#theorem[Berger 凸性定理][
实矩阵的 $k$-数值域是 $bb(R)$ 中的凸集。若 $B$ 正定，则加权 $k$-数值域以及子空间限制的加权 $k$-数值域也是凸集。
]
#proof[
考察方向支撑函数 $h(theta) = sup_(z in W_k(A)) op("Re")(e^(-i theta) z)$，把它写成旋转 Hermite 铅笔 $e^(-i theta) A + e^(i theta) A^H$ 的 Ky Fan 极值问题，再用凸集由其支撑函数刻画。
]

对位于第一象限的紧凸集 $K$，其最小范数点 $z_0$ 的辐角 $theta_1 in (0, pi/2)$ 使方向反支撑函数在 $[0, pi/2]$ 上取得最大值 $norm(z_0)$；代入 $K = W_k(A)$ 及其加权变体，即得最小范数的 minimax 定理。

以下设矩阵均为正定。二次分式型 $cal(Q)(X, Y) = X^H Y^(-1) X$ 满足分块 Schur 刻画：$mat(delim: "(", Y, X; X^H, Z)$ 半正定当且仅当 $cal(Q)(X, Y) <= Z$。由此得到 Kiefer 次可加性
$ cal(Q)(sum_i X_i, sum_i Y_i) <= sum_i cal(Q)(X_i, Y_i) $
以及 $cal(Q)$ 关于 $(X, Y)$ 的联合 Loewner 凸性。求逆在正定锥上反序且 Loewner 凸。并行和
$ A : B = A (A+B)^(-1) B = (A^(-1)+B^(-1))^(-1) $
关于两个变元单调、超可加且联合凹，并满足变分刻画
$ op("Re") chevron.l x, (A : B) x chevron.r = inf_(y+z=x) lr(( op("Re") chevron.l y, A y chevron.r + op("Re") chevron.l z, B z chevron.r )) $，
下确界在 $y = (A+B)^(-1) B x$、$z = (A+B)^(-1) A x$ 处取到。其两倍不超过算子几何均值，后者又不超过 $(A+B)/2$。

#theorem[算子幂的 Loewner 凹凸性][
若 $0 <= p <= 1$，则 $A^p$ 在半正定锥上关于 $A$ 是 Loewner 凹的；若 $1 <= p <= 2$，则它是 Loewner 凸的；若 $-1 <= p <= 0$，则它在正定锥上反序且 Loewner 凸。
]
#proof[
把 $A^p$ 写成谱积分表示，再对积分使用 Loewner 序的保持性与凸组合的 Jensen 型估计。
]

等距压缩给出算子 Jensen 不等式：对 $V^H V = 1$，当 $0 <= p <= 1$ 时 $V^H A^p V <= (V^H A V)^p$，当 $-1 <= p <= 0$ 时不等号反向；正定情形还给出 $(V^H A V)^(-p) <= (V^H A^p V)^(-1)$ 及其变体。指数越出上述区间时结论失效：二阶矩阵的例子表明 $p = 2$ 时幂映射既不单调也不凹，$p = 3$ 时中点凸性失效。另一方面，若 $A - B$ 正定且 $0 < alpha <= 1$，则 $A^alpha - B^alpha$ 也正定。若 $b I <= P, Q$ 且 $0 < theta <= 1$，则对任意酉不变半范数 $N$ 有 Bhatia 估计
$ N(P^theta - Q^theta) <= theta b^(theta-1) N(P - Q) $，
负幂有相应形式。Furuta 的条件数幂比不等式给出：若 $m_1 I <= A <= M_1 I$、$A <= B$ 且 $r >= 1$，则 $A^r <= (M_1/m_1)^(r-1) B^r$。

作为压缩与求逆反序的定量版本，若 $0 < m <= M$ 且 $m I <= A <= M I$，则对任意等距 $V$ 有
$ (V^H A V)^(-1) <= V^H A^(-1) V <= ((m+M)^2 / (4 m M)) (V^H A V)^(-1) $；
取 $V$ 为单个单位向量即得标量 Kantorovich 不等式。

矩阵值映射的 Bochner 可积性等价于逐元素可积，而积分保持 Hermite 性、半正定性与逐点的 Loewner 序。特别地，合同积分 $integral_a^b F(t) M(t) F(t)^H dif t$ 在 $M(t) >= 0$ 时半正定，关于 $M$ 单调，并在 $d_1 I <= M(t) <= d_2 I$ 时被 $d_1 integral_a^b F(t) F(t)^H dif t$ 与 $d_2 integral_a^b F(t) F(t)^H dif t$ 夹住。降序特征值关于 Loewner 序单调，因而这些积分不等式可逐个特征值地传递。区间积分要求 $a <= b$：在反向区间上，常值正定被积函数的积分不再是半正定的。

#proposition[谱压缩][
设 $A$ 为 Hermite 矩阵，$P_A(mu)$ 为由连续函数演算给出的特征投影（$mu$ 不在 $A$ 的实谱中时为零），并定义
$ E_A(B) = sum_(mu in bb(R)) P_A(mu) B P_A(mu) $。
则 $E_A$ 是保单位的正线性映射，$E_A(E_A(B)) = E_A(B)$，$op("tr")(E_A(B)) = op("tr")(B)$，且 $E_A(B) = B$ 当且仅当 $B$ 与 $A$ 交换；对与 $A$ 交换的 $X$ 还有 $op("tr")(X (B - E_A(B))) = 0$。
]
#proof[
由谱投影的两两正交与单位分解直接验证；正性来自各对角块 $P_A(mu) B P_A(mu)$ 的正性。
]

当 $A$ 为对角矩阵时，$E_A(B)$ 保留 $A$ 的相等对角元所对应的块而消去其余元素。

#theorem[对数行列式散度][
对正定矩阵 $X, Y$，令
$ D(X, Y) = op("Re") op("tr")(X Y^(-1)) - log(op("det")(X Y^(-1))) - n $。
则 $D(X, Y) >= 0$，且等号成立当且仅当 $X = Y$。
]
#proof[
以 $phi(M) = -log op("det") M$ 为生成元，$D$ 是它的 Bregman 散度，其梯度为 $-Y^(-1)$；把 $X Y^(-1)$ 对角化后即归结为标量不等式 $t - log t - 1 >= 0$。
]

该散度满足合同不变性 $D(Q X Q^H, Q Y Q^H) = D(X, Y)$、反演对偶 $D(X^(-1), Y^(-1)) = D(Y, X)$ 以及对称化恒等式
$ D(X, Y) + D(Y, X) = op("tr")(X Y^(-1) + Y X^(-1)) - 2 n $。
以单位矩阵为锚点时它是各特征值处标量核 $g(t) = t - log t - 1$ 之和；对角时 $D(op("diag") x, op("diag") y) = sum_i g(x_i / y_i)$。一般地，若 $X = V op("diag")(x) V^H$、$Y = U op("diag")(y) U^H$，则 $D(X, Y)$ 按权 $omega_(i j) = abs((U^H V)_(i j))^2$ 展开为标量核之和，而 $omega$ 是双随机矩阵，由此得到谱下界 $sum_i g(lambda_i(X) / lambda_i(Y)) <= D(X, Y)$，其中特征值均按降序排列。同一双随机矩阵给出 Ruhe 的迹不等式
$ sum_i lambda_i(A) lambda_(n+1-i)(B) <= op("tr")(A B) <= sum_i lambda_i(A) lambda_i(B) $，
并推出 Bushell–Trustrum 下界 $sum_i lambda_i(A) / lambda_i(B) <= op("tr")(A B^(-1))$。

== 矩阵范数、算子均值、极分解与 Lyapunov 稳定性

设 $bb(K) in {bb(R), bb(C)}$，以 $M_(m,n)(bb(K))$ 记 $bb(K)$ 上的 $m times n$ 矩阵，并以 $n$ 记有限指标集的基数。若 $1 <= p <= q <= infinity$，则 $norm(x)_q <= norm(x)_p$，且反向估计 $norm(x)_p <= n^(1/p - 1/q) norm(x)_q$ 中的常数是最优的。把 $ell^2$ 坐标空间与欧氏空间等同之后，可微性沿两种等同相互传递，Fréchet 导数亦逐坐标转移；欧氏梯度与 $v$ 的内积等于原函数导数在 $v$ 上的取值，其第 $i$ 个坐标就是第 $i$ 个偏导数。矩阵 $A$ 诱导的欧氏线性算子在坐标下就是矩阵乘法，其伴随由共轭转置诱导。

参数可分离模型取 $A(p) = sum_i alpha_i(p) A_i$，$B(p)$、$C(p)$ 同理，原始状态为 $x(p) = A(p)^(-1) B(p)$，对偶状态为 $x_d(p) = (A(p)^(*))^(-1) C(p)^(*)$，输出为 $hat(y)(p) = C(p) x(p)$，误差为 $J = integral norm(y(p) - hat(y)(p))_F^2 dif mu(p)$。可容许性要求各系数与 $y$ 可测且平方可积、$A(p)$ 几乎处处可逆，以及由 $norm(A(p)^(-1))$ 与系数绝对值之和构成的加权平方和可积；此时误差可积，梯度有显式公式，例如关于 $C_k$ 的梯度为 $2 integral overline(gamma_k(p)) (hat(y)(p) - y(p)) x(p)^(*) dif mu(p)$。Neumann 级数给出 $norm((A + Delta)^(-1)) <= (1 - norm(A^(-1) Delta))^(-1) norm(A^(-1))$，故可容许矩阵族是开集。

#definition[算子单调与算子均值函数][设 $f : bb(R) -> bb(R)$。若对一切阶数与半正定矩阵 $A <= B$ 都有 $f(A) <= f(B)$，其中 $f(A)$ 由连续函数演算给出，则称 $f$ 在 $[0, infinity)$ 上#emph[算子单调]。二元函数 $Lambda$ 称为 Kubo–Ando #emph[算子均值函数]，若它在 $[0, infinity)^2$ 上连续非负，且存在算子单调、满足 $h(1) = 1$ 的表示函数 $h$，使 $Lambda(s, t) = s h(t / s)$。]

由表示函数立得 $Lambda(s, s) = s$、正齐次性、联合凹性以及 $Lambda(a, b) + Lambda(b, a) <= a + b$。对正定 $A$ 与半正定 $B$，Kubo–Ando 均值 $Lambda(A, B) = A^(1/2) h(A^(-1/2) B A^(-1/2)) A^(1/2)$ 是 Hermitian 的并保持半正定；算术均值、凸组合与对数均值都是算子均值函数。

#theorem[Löwner–Heinz 定理与 Hansen 压缩不等式][对 $0 <= s <= 1$，函数 $t mapsto t^s$ 在 $[0, infinity)$ 上算子单调；对数函数与对数均值 $Lambda(s, t) = (s - t) / (log s - log t)$ 及其在边界处的连续延拓亦然。若 $f$ 在 $[0, infinity)$ 上连续、$f(0) >= 0$ 且算子单调，则对任意半正定 $A$ 与压缩 $C$（即 $C^(*) C <= 1$）有 $C^(*) f(A) C <= f(C^(*) A C)$；特别地 $f$ 是算子凹的。]

#proof[对正定矩阵作合同变换可把问题化为对角情形的谱比较，对数情形由 $log t = lim_(s -> 0) (t^s - 1) / s$ 逼近；压缩不等式把单调性用于 $A$ 与 $C^(*) A C$ 的比较，算子凹性则由凸组合形式推出。]

Donoghue 的有限维二次插值定理给出算子单调函数的二次插值表示。

主矩阵函数由 Riesz–Dunford 全纯函数演算定义：设 $U$ 为包含谱 $sigma(A)$ 的开邻域，$f$ 在 $U$ 上全纯，则 $f(A)$ 由围绕谱的 Cauchy 型积分给出。

#theorem[主矩阵函数的谱性质][$f(A)$ 只依赖于 $f$ 在 $U$ 上的取值；映射 $f mapsto f(A)$ 是保单位的代数同态，$z^k$ 映为 $A^k$，$(w - z)^(-1)$ 映为 $(w I - A)^(-1)$（$w in.not U$），且与 $A$ 可交换的矩阵也与 $f(A)$ 可交换。对可逆 $P$ 有 $f(P A P^(-1)) = P f(A) P^(-1)$；若 $A v = mu v$，则 $f(A) v = f(mu) v$；对角矩阵与可对角化矩阵有逐项公式。谱映射定理 $sigma(f(A)) = f(sigma(A))$ 与复合定理成立；对 Hermitian $A$，$f(A)$ 与实连续函数演算一致，$exp(A)$ 即 Banach 代数指数。若 $A$、$B$ 可逆并记 $tilde(f)(z) = z f(z^(-1))$，则 $A f(A^(-1) B) = B tilde(f)(B^(-1) A)$；若 $A$ 正定，则 $A f(A^(-1) B) = A^(1/2) f(A^(-1/2) B A^(-1/2)) A^(1/2)$。]

#proof[把全纯函数演算沿矩阵与欧氏空间上连续线性映射之间的代数同构转移即可；对偶恒等式与平方根化简由相似等变公式得到。]

矩阵 $A$ 的规范极因子记作 $op("polar")(A)$。

#theorem[极因子与矩阵符号函数][$op("polar")(A)$ 是唯一满足 $op("polar")(A) (A^(*) A)^(1/2) = A$ 且在 $ker A$ 上为零的矩阵；它满足左、右极分解，与共轭转置相容，对正数倍不变且幂等，其平方 Frobenius 范数等于 $op("rank")(A)$，算子范数在 $A != 0$ 时恰为 $1$。若 $A = U D V^(*)$ 是紧奇异值分解且 $D$ 的对角元非负，则 $op("polar")(A) = U E V^(*)$，其中 $E$ 的第 $k$ 个对角元在第 $k$ 个奇异值严格为正时取 $1$，否则取 $0$。对 Hermitian $B$ 有 $op("polar")(B) = op("sgn")(B)$，即矩阵符号函数；此时它与 $B$ 可交换且 $op("polar")(B)^3 = op("polar")(B)$，而 $op("polar")(B)^2$ 是到 $op("range")(B)$ 的正交投影。]

#proof[唯一性来自 $(A^(*) A)^(1/2)$ 在 $ker A$ 的正交补上可逆；奇异值分解公式直接验证极分解与零化条件，Hermitian 情形则把符号函数在谱上的取值与极分解比较。]

以 $sigma_0(A) >= sigma_1(A) >= dots$ 记 $A$ 的奇异值，$A_r$ 记保留前 $r$ 个右奇异向量的截断奇异值分解。

#theorem[Eckart–Young–Mirsky 定理及其谱隙唯一性][$A_r$ 的秩至多为 $r$，前 $r$ 个奇异值严格为正时恰为 $r$；对任意满足 $op("rank")(B) <= r$ 的 $B$，在谱范数与 Frobenius 范数下都有 $norm(A - A_r) <= norm(A - B)$，且 $norm(A - A_r)_F = sqrt(sum_(j >= r) sigma_j(A)^2)$。若 $r >= 1$ 且 $sigma_r(A) < sigma_(r-1)(A)$，则 Frobenius 范数下秩不超过 $r$ 的最佳逼近唯一，只能是 $A_r$。]

#proof[下界由奇异值的极小极大刻画给出，Frobenius 误差公式由奇异值分解直接计算；唯一性则因严格谱隙迫使 $B$ 的行空间落在前 $r$ 个右奇异向量张成的子空间内。]

有界实算子称为 Hurwitz 的，若其复化的谱全在左开半平面；在有限维空间上这等价于一致指数衰减。矩阵 $A$ 的 Lyapunov 算子为 $cal(L)_A (X) = A X + X A^top$，$A$ Hurwitz 稳定当且仅当 $cal(L)_A$ 是 Hurwitz 算子。Kraus 算子 $Phi(X) = sum_k N_k X N_k^top$ 是完全正的。

#theorem[Damm–Benner 广义 Lyapunov 定理][设 $A$ Hurwitz 稳定，$Phi$ 为对称矩阵空间上保持半正定锥的线性算子。则下列条件等价：$cal(L)_A + Phi$ 是 Hurwitz 算子；$cal(L)_A^(-1) Phi$ 的谱半径小于 $1$；对每个正定 $Y$，方程 $cal(L)_A X + Phi X = -Y$ 有唯一正定解；以及小增益条件与 Hermitian 锥上的正性判据这两个表述。对 Kraus 算子，同一五等价在全矩阵空间上成立；若 $(A, B)$ 可控，则取 $Y = B B^top$ 时解是正定的。]

#proof[此时 $cal(L)_A^(-1) W = - integral_0^infinity e^(t A) W e^(t A^top) dif t$，且 $-cal(L)_A^(-1)$ 在对称矩阵上为正；解由 Neumann 级数给出，其余由锥上的单调性得到。]

最后，对 Hermitian 矩阵 $A$ 记 $lambda_min^+(A) = inf { mu in sigma(A) | mu > 0 }$，有效正条件数为 $norm(A) / lambda_min^+(A)$，该下确界在 $ker A$ 的正交补上由 Rayleigh 商达到；Kronecker 恒等提升保持 Hermitian 性、伪逆与正谱隙。

== 谱函数的光滑性、Takagi 分解与瞬态增长

设 $cal(S)_n(bb(R))$ 为 $n$ 阶实对称矩阵空间，赋以逐元素上确界范数，$bb(R)^{n times m}$ 中的矩阵取同一范数。

#definition[有序谱数据][对 $A in cal(S)_n(bb(R))$，以 $lambda(A) in bb(R)^n$ 记其特征值按不增顺序排列所得的向量；对 $X in bb(R)^{n times m}$（$m <= n$），以 $s(X) in bb(R)^m$ 记其奇异值按不增顺序排列所得的向量。若 $g : bb(R)^n -> bb(R)$ 在坐标的任意置换下不变，称其为对称不变的；若 $h : bb(R)^m -> bb(R)$ 在坐标置换与任意变号下不变，称其为符号不变的。]

两个实对称矩阵的有序特征值向量相同，当且仅当它们的特征多项式相同；有序特征值之积等于行列式。特征值向量与奇异值向量都连续依赖于矩阵，并且每个 $X$ 有实奇异值分解 $X = U op("Diag")_(n,m)(s(X)) V^T$，其中 $U in O(n)$、$V in O(m)$。

#theorem[对称谱函数的光滑性][设 $g in C^p(bb(R)^n, bb(R))$ 对称不变，$p in bb(N) union \{infinity\}$。则 $A |-> g(lambda(A))$ 是 $cal(S)_n(bb(R))$ 上的 $C^p$ 函数。]

#proof[紧支情形是核心：光滑轨道 Fourier 核给出 $C^infinity$ 情形，Šilhavý 的齐次 $r$ 阶导数估计（由 Givens 旋转交换子的差商积分得到）给出任意有限阶情形，再用对称化磨光与截断过渡到一般函数。]

局部形式同样成立：若 $g$ 在 $lambda(A_0)$ 的置换稳定子下局部不变，则 $g compose lambda$ 在 $A_0$ 处为 $C^p$ 当且仅当 $g$ 在 $lambda(A_0)$ 处为 $C^p$；这一结论对任意有限指标集以及经连续线性等价得到的任意实赋范模型都成立。

#proposition[奇异值函数的光滑性][设 $m <= n$，$h in C^p(bb(R)^m, bb(R))$ 符号不变。则 $X |-> h(s(X))$ 是 $bb(R)^{n times m}$ 上的 $C^p$ 函数，其局部与逐点形式与对称情形相同。]

#proof[Jordan–Wielandt 扩张 $X |-> mat(delim: "(", 0, X; X^T, 0)$ 把 $bb(R)^{n times m}$ 线性连续地嵌入 $cal(S)_(n+m)$，其特征值由 $s(X)$、$-s(X)$ 与 $n - m$ 个零组成，于是符号不变函数沿相应的符号嵌入延拓为对称不变函数。]

上述假设都是锐的：$cal(S)_2(bb(R))$ 上的最大特征值在零矩阵处不可微；$bb(R)^2$ 上的坐标投影光滑但不对称不变，复合后在原点不可微；若 $n = 1 < 2 = m$，则符号不变的 $h(y_1, y_2) = abs(y_1 y_2)$ 给出恒为零的光滑复合，$h$ 自身却在原点不可微。

#theorem[Autonne–Takagi 分解][设 $T in M_n(bb(C))$ 满足 $T^T = T$。则存在酉矩阵 $U$ 与非负不增的 $d in bb(R)^n$，使 $T = U op("diag")(d) U^T$；$d$ 恰为 $T$ 的奇异值向量。]

#proof[对 $T$ 的奇异值分解作相位修正，把左右奇异向量调整为同一酉矩阵的列；复对称酉矩阵的实正交相位合同刻画保证了这一步可以完成。]

若 $op("rank") T = r$，则 $d$ 的前 $r$ 个分量为正，其余为零。对 $T$ 的任意有序奇异值分解 $T = U op("diag")(d) V^H$，前 $r$ 列给出的信号子空间外积 $P = U_1 V_1^H$ 与分解的选取无关，它是复对称的秩 $r$ 部分等距且为收缩；在零空间上叠加任意酉旋转仍给出这样的对齐，相应的迹配对等于 $r$ 个非零奇异值之和。复对称酉矩阵恰为实正交相位合同 $V op("diag")(e^{i theta}) V^T$；它属于实对称矩阵的 Cayley 变换的像，当且仅当 $det(1 + Theta)$ 可逆。对称化外积 $T = f g^H + (f g^H)^T$ 的奇异值之和为 $2 norm(f)_2 norm(g)_2$，且存在复对称酉矩阵 $Theta_0$ 使 $abs(op("Re")(overline(f)^T Theta_0 g)) = norm(f)_2 norm(g)_2$。

以下设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$，$A in M_n(bb(K))$。其谱横坐标为 $alpha(A) = sup_(mu in sigma(A)) op("Re") mu$，其反应性为 $r(A) = sup_(norm(x)_2 = 1) op("Re")(overline(x)^T A x)$；若 $r(A) > 0$，称 $A$ 为反应性的。

#theorem[瞬态增长的包络][对一切 $t >= 0$，$norm(e^{t A}) <= e^{t r(A)}$ 且 $e^{t alpha(A)} <= norm(e^{t A})$。并且 $lim_(t -> 0^+) frac(norm(e^{t A}) - 1, t) = lim_(t -> 0^+) frac(log norm(e^{t A}), t) = r(A)$，而 $lim_(t -> +infinity) frac(log norm(e^{t A}), t) = alpha(A)$。]

#proof[上界是数值值域给出的对数范数估计，下界由谱半径控制；$t -> 0^+$ 时的两个极限是 $e^{t A}$ 在原点处的方向导数，$t -> infinity$ 时的极限由谱投影的 Laplace 表示得到。]

因此 $A$ 为反应性的当且仅当存在 $t > 0$ 使 $norm(e^{t A}) > 1$；实矩阵为 Hurwitz 稳定的当且仅当 $alpha(A) < 0$，为耗散的当且仅当 $r(A) <= 0$。

对复方阵 $A in M_N(bb(C))$ 与 $epsilon > 0$，开 $epsilon$-伪谱定义为 $Lambda_epsilon(A) = lr(\{ z in bb(C) | z in sigma(A) or norm((z 1 - A)^(-1)) > epsilon^(-1) \})$。它也可以刻画为存在单位向量 $x$ 使 $norm((z 1 - A) x) < epsilon$，或存在范数小于 $epsilon$ 的扰动 $E$ 使 $z in sigma(A + E)$；它总是开、有界且非空。

#theorem[Kreiss 矩阵定理][记 $alpha_epsilon(A) = sup_(z in Lambda_epsilon(A)) op("Re") z$ 与 $cal(K)(A) = sup_(epsilon > 0) alpha_epsilon(A) / epsilon$。若 $cal(K)(A) < infinity$，则对一切 $t >= 0$ 有 $norm(e^{t A}) <= e N cal(K)(A)$；$A$ 为 Hurwitz 稳定时同样成立。]

#proof[关键是预解式的 Laplace 变换界与 Spijker 的预解积分不等式，后者把半群范数化为右半平面上预解式范数的积分，再由 Kreiss 比值控制。]

在 Kreiss 比值有界时，$cal(K)(A) = sup_(op("Re") z > 0) op("Re") z norm((z 1 - A)^(-1))$；若 $cal(K)(A) > 1$，则存在 $t > 0$ 使 $norm(e^{t A}) > 1$。数值值域给出 $alpha_epsilon(A) <= r(A) + epsilon$，以及当 $op("Re") z > r(A)$ 时 $norm((z 1 - A)^(-1)) <= (op("Re") z - r(A))^(-1)$。矩阵 $A$ 正规当且仅当对一切 $epsilon > 0$，$Lambda_epsilon(A)$ 等于以各特征值为心、半径 $epsilon$ 的开圆盘之并，此时预解式范数等于到谱的距离的倒数。伪谱的每个连通分支至少含一个特征值，故分支数不超过 $N$；二阶对角阵在 $epsilon = 1$ 时有两个分支，在 $epsilon = 3$ 时合并为一个，而二阶幂零 Jordan 块的伪谱严格大于其谱邻域。

二阶情形可以写成显式公式：上三角矩阵的指数由对角元的差商给出，对角元相同时退化为 Jordan 公式，二阶 Kreiss 界则改进为 $norm(e^{t A}) <= 2 e cal(K)(A)$。对实矩阵 $M = mat(delim: "(", a, b; c, d)$，有

$ r(M) = frac(a + d + sqrt((a - d)^2 + (b + c)^2), 2) $

故 $M$ 为反应性的当且仅当 $a + d > 0$ 或 $a d - (b + c)^2 / 4 < 0$；它既 Hurwitz 稳定又为反应性的，当且仅当 $a + d < 0$、$a d - b c > 0$ 且 $a d - (b + c)^2 / 4 < 0$。

== 正算子极大不等式与均值不等式

设 $(X, mu)$ 为测度空间，记 $L^2 = L^2(X, mu)$。$L^2$ 上的有界线性算子 $T$ 称为保正的，若它保持几乎处处非负性；若对 $0 <= h <= 1$ 几乎处处恒有 $0 <= T h <= 1$，则称 $T$ 为次 Markov 的。保正性保持逐点控制：若 $0 <= H$ 且 $abs(h) <= H$ 几乎处处，则 $abs(T h) <= T H$ 几乎处处；保正的次 Markov 算子在单位球上是 $L^infinity$ 压缩。对自伴的保正算子，两个二次型之差可由 $integral abs(u - v) (T H) dif mu$ 控制。实数上的对称截断 $C_R(u) = op("max")(-R, op("min")(R, u))$ 是 $1$-Lipschitz 压缩，并在 $R > 0$ 时满足尾部估计 $abs(u - C_R(u))^p <= frac(abs(u)^(p + q), R^q)$，其中 $p > 0$，$q >= 0$。

#lemma[正算子的 Cauchy–Schwarz 不等式][设 $E$ 为内积空间，$(D_k)_(k in s)$ 为 $E$ 上一族正算子，且 $sum_(k in s) D_k <= 1$。则对任意向量族 $(h_k)_(k in s)$，
$ norm(sum_(k in s) D_k h_k)^2 <= sum_(k in s) lr(chevron.l D_k h_k, h_k chevron.r) $。
特别地，被 $1$ 控制的正算子是压缩。]

#proof[由 $D_k$ 诱导的半内积满足 Cauchy–Schwarz 不等式；展开左端后逐项应用，再用 $sum_(k in s) D_k <= 1$ 控制交叉项即得。]

#theorem[$L^2$ 极大不等式][设 $(T_n)_(n in bb(Z))$ 是 $L^2$ 上的一列保正算子，满足 $0 <= T_(n + 1) <= T_n <= 1$。则对任意整数 $a <= b$ 与任意 $h in L^2$，有限上确界仍属于 $L^2$，且
$ norm(sup_(a <= n <= b) abs(T_n h))_(L^2) <= 2 norm(h)_(L^2) $。
常数 $2$ 是最优的，并且同一结论对 $bb(Z)$ 上的上确界成立。]

#proof[把上确界对偶化：取逐点绝对值之和受控的符号函数族，把上确界的范数写成内积之和，再将 $T_n$ 拆成单调增量 $D_k = T_(k - 1) - T_k$ 的和，应用正算子的 Cauchy–Schwarz 不等式与保正性给出的逐点控制。]

同一论证还给出单调增量 $D_k$ 的能量估计；在附加一致 $L^infinity$ 算子界或次 Markov 假设时，也有相应的 $L^infinity$ 型版本。

#definition[广义均值][设 $s$ 为非空有限指标集，$x = (x_i)_(i in s)$ 为一组实数据，$w = (w_i)_(i in s)$ 为权。若 $f$ 在非负半轴上严格单调，则 Kolmogorov 的 $f$-均值为
$ M_f(x) = f^(-1)(frac(1, abs(s)) sum_(i in s) f(x_i)) $。
加权 Hölder 幂均值为 $ H_alpha(x) = (frac(sum_(i in s) w_i x_i^alpha, sum_(i in s) w_i))^(1 / alpha) $，并在 $alpha = 0$ 时取加权几何均值；加权 Lehmer 均值为 $ L_alpha(x) = frac(sum_(i in s) w_i x_i^alpha, sum_(i in s) w_i x_i^(alpha - 1)) $。
若 $r$ 取值于扩展实数，则 $r$ 阶幂均值在 $r = 0$ 时为几何均值，在 $r$ 趋于正无穷时为最大值，在 $r$ 趋于负无穷时为最小值，其余情形为通常的幂均值。
二元 Stolarsky 均值 $S_alpha(a, b)$ 由下列条件刻画：$S_0$ 为对数均值，$S_1$ 为指数均值 $I(a, b) = exp(frac(b log b - a log a, b - a) - 1)$，而当 $alpha != 0, 1$ 时 $S_alpha(a, b)^(alpha - 1) = frac(b^alpha - a^alpha, alpha (b - a))$；它在对角线上连续延拓为 $a$。]

#theorem[幂均值不等式][设 $a_1, dots, a_k > 0$，$r <= s$ 为两个扩展实数阶。则
$ M_r(a_1, dots, a_k) <= M_s(a_1, dots, a_k) $；
若 $r < s$，则等号成立当且仅当 $a_1 = dots = a_k$。对非负数据该不等式同样成立。]

#proof[实阶情形由 Jensen 不等式给出；$r = 0$ 与无穷阶的端点情形由 $M_r$ 关于 $r$ 的连续性及相应极限得到，等号情形则由严格凸性给出。]

幂均值对正数乘法齐次且满足倒数反转律；Kolmogorov 均值与加权 Hölder 均值均落在最小值与最大值之间。

#proposition[Lehmer 均值与 Hölder 均值的比较][设数据为正，权非负且总权为正。若 $alpha <= 1$，则 $L_alpha <= H_alpha$；若 $alpha >= 1$，则 $H_alpha <= L_alpha$。若数据非退化（至少两个取不同值的正权样本），则 $L_alpha$ 关于 $alpha$ 严格递增，且 $alpha != 1$ 时上述比较均严格。]

#proof[当 $alpha != 0, 1$ 时有桥恒等式 $L_alpha = frac(H_alpha^alpha, H_(alpha - 1)^(alpha - 1))$，把它与 $H_alpha$ 关于 $alpha$ 的单调性结合即得；严格性由对称化的双重求和恒等式给出。]

上述均值可纳入一个统一的模式。设 $I$ 为非空开区间，$f$ 在 $I$ 上连续且严格单调，权函数 $p_i$ 非负且总权为正，则广义 Bajraktarević 均值
$ B_f(x) = f^(-1)(frac(sum_i p_i(x_i) f(x_i), sum_i p_i(x_i))) $
是 $I$ 上的均值，并在对角线上取幂等值；取 $f$ 为恒等函数得算术均值，取 $f = log$ 得几何均值。若 $f$ 与诸权均为 $C^ell$ 类，$f$ 的导数不为零且诸权严格正，则 $B_f$ 在 $I^n$ 上亦为 $C^ell$ 类，沿对角线的一、二阶偏导数有显式公式。开区间上严格单调函数的反函数也属于同一类：一阶导数为原函数导数的倒数，二阶导数由原函数的一阶与二阶导数表示。

#proposition[Páles–Zakaria 局部比较判据][设 $I$ 为非空开区间，$M, N$ 为 $I$ 上的 $n$ 元均值，并设 $M$ 在对角线附近局部小于 $N$。若两者沿对角线可微，则它们的一阶偏导数在对角线上处处相同；若二阶可微，则 $D^2 N - D^2 M$ 在对角线上半正定。反之，若 $n >= 2$，$M, N$ 在每条对角线上为 $C^2$ 类，一阶偏导数相同且二阶导数之差半正定，则 $M$ 局部小于 $N$。]

#proof[沿坐标射线把 $M$ 与 $N$ 展开到二阶，局部优势迫使一阶项消失且二阶项之差半正定；充分性由 Taylor 余项的局部估计得到。对广义 Bajraktarević 均值，二阶导数之差的正定性可化为一个平方和型矩阵的正定性。]

与这些均值相配的是一批有限加权反向不等式。设权非负且和为 $1$，$0 < m <= a_i <= M$，则 Kantorovich 不等式给出
$ (sum_i w_i a_i)(sum_i w_i a_i^(-1)) <= frac((M + m)^2, 4 M m) $，
且等号由两点分布达到；对两列分别有界的序列有 Pólya–Szegő 与 Cassels 反向不等式，它们在正定矩阵上也有对应形式。若 $f$ 与 $g$ 同向单调，则 Chebyshev 重排不等式给出 $(sum_i w_i f_i)(sum_i w_i g_i) <= sum_i w_i f_i g_i$，反向单调时不等号反向。对有界随机变量，Bhatia–Davis 与 Popoviciu 不等式给出方差的上界，Grüss 不等式给出协方差的上界 $frac(1, 4)(M_f - m_f)(M_g - m_g)$，常数是最优的。此外，二进带覆盖引理保证每个不超过 $m$ 的正数落在某个二进带中，非负扩展实数上的离散 Hölder 与 Cauchy–Schwarz 不等式以及几何望远镜归纳为迭代与二进分解提供了工具；带参数的 Young 不等式与幂和的上下界也一并备好。

== 梅林变换与亚纯函数

设 $E$ 为复赋范空间。对 $(0, infinity)$ 上取值于 $E$ 的函数 $f$，梅林变换定义为
$ cal(M) f (s) = integral_0^infinity t^(s-1) f(t) dif t, $
其中幂取主值。权测度 $dif t / t$ 在伸缩 $t arrow.r a t$、取逆 $t arrow.r t^(-1)$ 与反射 $t arrow.r x / t$ 下不变，经代换 $t = e^(-u)$ 化为 $bb(R)$ 上的勒贝格测度。记
$ norm(f)_(sigma) = integral_0^infinity t^(sigma-1) norm(f(t)) dif t. $

#theorem[收敛带与唯一性][
  若 $norm(f)_(sigma_1)$ 与 $norm(f)_(sigma_2)$ 有限，则对 $sigma = (1-theta) sigma_1 + theta sigma_2$（$0 <= theta <= 1$）有
  $ norm(f)_(sigma) <= norm(f)_(sigma_1)^(1-theta) norm(f)_(sigma_2)^theta, $
  因而收敛域是一条竖直带。沿每条收敛竖线，$y arrow.r cal(M) f (sigma + i y)$ 连续，且当 $abs(y) -> infinity$ 时趋于 $0$。若两个函数在同一条竖线上的梅林变换处处相等，则它们在 $(0, infinity)$ 上几乎处处相等；两者均连续时逐点相等。
]
#proof[
  对数坐标下 $norm(f)_(sigma)$ 是拉回函数的勒贝格 $L^1$ 范数，赫尔德不等式给出对数凸性；其余结论由傅里叶变换的黎曼--勒贝格引理及其反演得到。
]

乘法卷积由连续双线性映射 $B$ 定义：
$ (f star_M g)(x) = integral_0^infinity B(f(x/t), g(t)) dif t / t. $
它对两个因子分别满足伸缩等变性，并在对数坐标下变为加法卷积。带权互相关
$ integral_0^infinity t^(w-1) B(f(x t), g(t)) dif t $
可归结为对核 $u arrow.r u^(-w) g(u^(-1))$ 的卷积。

#theorem[梅林卷积定理][
  若 $f$ 与 $g$ 在 $s$ 处梅林收敛，则 $f star_M g$ 亦然，且
  $ cal(M)(f star_M g)(s) = B(cal(M) f(s), cal(M) g(s)). $
  带权互相关在 $s$ 处的梅林变换为 $B(cal(M) f(s), cal(M) g(w - s))$，相应的加权 $L^1$ 范数满足杨氏不等式。
]
#proof[
  对数拉回把卷积化为 $bb(R)$ 上的加法卷积，再由 Fubini 定理与傅里叶变换的卷积公式得到。
]

尺度不变的欧拉算子 $theta = t dif/(dif t)$ 把幂函数 $t^a$ 变为 $a t^a$，并满足
$ cal(M)(theta f)(s) = -s cal(M) f(s), $
迭代 $n$ 次得到因子 $(-s)^n$。由此可得竖直方向的 $n$ 阶多项式衰减；当 $f$、$theta f$ 与 $theta^2 f$ 均在实横坐标 $sigma$ 处收敛时，$cal(M) f$ 沿该竖线可积，逐点反演成立。反演积分记作
$ cal(M)^(-1) phi (x) = frac(1, 2 pi) integral_(-infinity)^infinity x^(-sigma - i y) phi(sigma + i y) dif y. $

#theorem[竖带内的轮廓平移与反演][
  设 $phi$ 在竖带 $lr(\{ s in bb(C) | a < op("Re") s < b \})$ 上全纯，沿其中每条竖线可积，并在水平线段上一致趋于 $0$。则 $cal(M)^(-1) phi$ 与 $sigma in (a, b)$ 的选取无关，且
  $ cal(M)(cal(M)^(-1) phi)(s) = phi(s). $
  若 $norm(phi(sigma + i y)) <= M e^(-theta_0 abs(y))$，则复平面上的反演积分在主值扇形 $abs(arg z) < theta_0$ 上全纯。
]
#proof[
  由柯西定理平移积分路径，水平线段上的一致衰减使端项消失；扇形上的解析性由竖直指数衰减给出的局部一致收敛得到。
]

调和和 $F(t) = sum_i lambda_i g(mu_i t)$ 在 $sum_i norm(lambda_i) mu_i^(-sigma) < infinity$ 时满足
$ cal(M) F(s) = (sum_i lambda_i mu_i^(-s)) cal(M) g(s). $
若 $f$ 在 $0^+$ 处有展开 $f(t) = sum_j t^(alpha_j) (log t)^(m_j) c_j + r(t)$，则梅林变换可向左延拓为亚纯函数，极点为 $-alpha_j$，主部为
$ frac((-1)^(m_j) m_j!, (s + alpha_j)^(m_j + 1)) c_j. $
在 $+infinity$ 处的展开 $f(t) = sum_j t^(-beta_j) (log t)^(m_j) d_j + r(t)$ 同样给出向右的延拓，极点为 $beta_j$。典型核的变换为
$ cal(M)(1+t)^(-w)(s) = frac(Gamma(s) Gamma(w-s), Gamma(w)), quad cal(M)(e^t - 1)^(-1)(s) = Gamma(s) op("zeta")(s), quad cal(M)(1+t)^(-1)(s) = frac(pi, sin(pi s)). $

#proposition[实奇点定理][
  设 $w >= 0$ 可测，且对每个 $sigma > sigma_1$，函数 $v arrow.r w(v) e^(-sigma v)$ 在 $(0, infinity)$ 上可积。若其拉普拉斯积分在半平面 $op("Re") z > sigma_1$ 上与亚纯函数 $F$ 一致，而 $F$ 在实轴上处处解析，则 $F$ 在 $op("Re") z > sigma_*$ 上没有极点。上尾梅林积分有相应的结论。
]
#proof[
  在右半平面内用非负性与关于实横坐标的单调性控制积分，再以解析函数的唯一性把延拓与原积分连接起来。非负性不可去：核 $sin v$ 的拉普拉斯积分延拓为 $(z^2+1)^(-1)$，它在实轴上解析。
]

#definition[正则化哈尔积分][
  设 $f(u) = u^(-1) c_(-1) + c_0 + O(u^(delta_0))$ 当 $u -> 0^+$，且 $f(u) = c_top + O(u^(-delta_top))$ 当 $u -> infinity$。从 $f$ 中减去这两段渐近主部后分别积分，所得
  $ integral_0^1 frac(f(u) - u^(-1) c_(-1) - c_0, u) dif u + integral_1^infinity frac(f(u) - c_top, u) dif u - c_(-1) + gamma_E (c_0 - c_top) $
  称为 $f$ 的 zeta 正则化乘法哈尔积分，其中 $gamma_E$ 为欧拉常数。
]

常数函数与纯奇异项 $u^(-1) c$ 的正则化积分皆为零。若 $f(u) = u g'(u)$，而 $g$ 在 $0^+$ 与 $+infinity$ 处各有极限，则正则化积分等于这两个极限之差。把上述积分写成含参数 $s$ 的 Gamma 归一化函数，可得一个在竖带 $-delta_0 < op("Re") s < delta_top$ 上除 $s = 1$ 外解析的函数，它在 $s = 0$ 处的值与导数分别给出 $c_0 - c_top$ 与正则化积分；在伸缩 $u arrow.r a u$ 下，该函数乘以 $a^(-s)$。

#theorem[魏尔斯特拉斯分解][
  对任意局部有限的有效除子 $D : bb(C) -> bb(N)$，存在整函数 $g$ 使其零点重数恰为 $D$；两个具有相同除子的整函数只相差一个无零点的整函数因子。任意整数值除子可实现为两个整函数之商，因而 $bb(C)$ 上每个亚纯函数都等于两个整函数之商。
]
#proof[
  取初级因子 $E_p(z) = (1-z) exp(sum_(j=1)^p z^j / j)$，并利用 $abs(z) <= 1/2$ 时 $abs(E_p(z) - 1) <= 4 abs(z)^(p+1)$ 控制无穷乘积的收敛。
]

在一点 $a$ 处，亚纯函数芽按阶 $op("ord")_a$ 构成离散赋值环，其极大理想由局部坐标生成，剩余域等同于底域。形式洛朗展开保持阶，并把求导对应于 $dif/(dif X)$；特征为零时，阶为 $n$ 的芽的导数阶为 $n-1$。对数导数的留数等于阶，这是辐角原理的局部形式。特征为零的完备赋范域上，芽族的朗斯基行列式非零当且仅当它们线性无关；连通开集上的亚纯函数代数按余离散等价构成域，其导子的核恰为常数。

多元情形在正象限 $(0, infinity)^p$ 上平行成立：可分离乘积的梅林变换分解为各坐标变换之积，反演积分可逐坐标平移轮廓，竖直指数衰减保证多扇形上的解析性。例如 $product_i e^(-x_i)$ 的多元梅林变换为 $product_i Gamma(u_i)$。

== 亚纯函数差分域与相空间上的辛表示

设 $cal(M)(bb(C))$ 为复平面上的亚纯函数域。对每个步长 $c in bb(C)$，平移 $z arrow.r.bar z + c$ 是双全纯映射，拉回给出 $bb(C)$-代数自同构 $T_c$，并满足 $T_c T_d = T_(c+d)$。由此得到差分算子 $Delta_c = T_c - upright("id")$、移位比 $Q_c(f) = T_c f / f$ 与对数差分 $L_c(f) = Delta_c f / f$。对 $c != 0$，伸缩 $z arrow.r.bar c z$ 同样诱导代数自同构，并把 $T_c$ 交织为单位步长平移 $T_1$。

#definition[周期子域与有理函数嵌入][
固定 $c in bb(C)$，周期子域是不动点域
$ cal(P)_c = lr(\{ f in cal(M)(bb(C)) | T_c f = f \}) $。
坐标函数 $z_cal(M)(z) = z$ 属于 $cal(M)(bb(C))$，而代入给出典范的代数嵌入
$ iota : bb(C)(X) arrow.r.hook cal(M)(bb(C)) $。
]

#theorem[周期子域上的线性无关与一阶差分方程][
设 $c != 0$。
(1) 有限组 $f_0, dots, f_(n-1) in cal(M)(bb(C))$ 的 Casorati 行列式非零，当且仅当它们在 $cal(P)_c$ 上线性无关。因此 $m$ 阶齐次线性差分方程的解空间在 $cal(P)_c$ 上的维数不超过 $m$，并且等于 $m$ 当且仅当其中有 $m$ 个解的 Casorati 行列式非零。
(2) 乘法差分方程 $T_1 f = z_cal(M) f$ 的亚纯解恰为 $f = p Gamma_cal(M)$，其中 $p in cal(P)_1$ 且由 $f$ 唯一确定；这里 $Gamma_cal(M)$ 为 Euler 的 Gamma 函数在亚纯函数域中的元素，满足 $T_1 Gamma_cal(M) = z_cal(M) Gamma_cal(M)$。特别地，$Gamma_cal(M)$ 不是有理函数。
(3) 对任意非零多项式 $P in bb(C)[X]$ 与任意非零有理函数 $R in bb(C)(X)$，存在单位 $u in cal(M)(bb(C))^times$ 分别满足 $T_1 u = P(z_cal(M)) u$ 与 $T_1 u = iota(R) u$；一般步长的情形由伸缩得到。
]

#proof[Casorati 行列式是系数在周期子域中的线性递推的 Wronski 型行列式，按最后一列展开即得线性无关的判别，维数界随之而来。乘法方程的解由商 $f / Gamma_cal(M)$ 的周期性读出；秩一情形则借助平移 Gamma 函数的有限乘积逐因子地构造单位解。]

记 $N(r, f)$、$m(r, f)$ 与 $T(r, f) = m(r, f) + N(r, f)$ 分别为亚纯函数 $f$ 的极点计数函数、迫近函数与 Nevanlinna 特征函数。称 $f$ 的增长级不超过 $sigma$，若对每个 $sigma' > sigma$ 都有 $T(r, f) = O(r^(sigma'))$；其增长级 $rho(f)$ 是所有这类非负指数的下确界，取值于 $[0, infinity]$。

#theorem[特征函数的平移、复合与增长级][
设 $f : bb(C) -> bb(C)$ 亚纯。
(1) 若 $f$ 不在离散集之外为常数，则存在常数 $C$ 使 $log r - C <= T(r, f)$ 对一切 $r >= 1$ 成立，特别地 $T(r, f) -> infinity$；反之，$T(dot, f) = O(1)$ 当且仅当 $f$ 在某个离散集之外为常数。
(2) 设 $P, Q in bb(C)[X]$ 非零且互素。若 $Q(f)$ 在每一点具有有限亚纯阶，则
$ T(r, (P(f)) / (Q(f))) = max(op("deg") P, op("deg") Q) T(r, f) + O(1) $；
当 $f$ 非常数时该有限阶条件自动成立。多项式情形有精确的极点计数恒等式 $N(r, P(f)) = op("deg") P · N(r, f)$。
(3) 给定步长 $c$ 与 $lambda > 1$，令 $r_0 = max(1, frac(2 lambda - 1, lambda - 1) norm(c))$。则当 $r >= r_0$ 时，平移函数 $z arrow.r.bar f(z + c)$ 的计数函数与特征函数都被 $f$ 在半径 $lambda r$ 处的相应函数控制，常数只依赖于 $lambda$ 与 $c$；多重差分与迭代单步差分也有相应的最终估计。
(4) 增长级在平移下不变：$rho(f(z + c)) = rho(f)$，而差分、对数差分与多重差分的增长级均不超过 $rho(f)$。对整函数，Nevanlinna 增长级与最大模增长级等价，并由 Poisson--Jensen 内点最大不等式给出：$log^+ norm(f(w)) <= frac(R + norm(w), R - norm(w)) T(R, f)$，其中 $R > norm(w)$。若 $f$ 为有限增长级且满足自治差分 Riccati 方程 $f(z + c) = P(f(z)) / Q(f(z))$，其中 $P, Q$ 互素且 $max(op("deg") P, op("deg") Q) >= 2$，则 $f$ 必为有理函数。
]

以下设 $E = bb(R)^iota$ 为有限维实欧氏空间，$cal(S)(E)$、$L^p(E)$ 与 $cal(S)'(E)$ 分别为其上的 Schwartz 空间、Lebesgue 空间与缓增分布空间。二次 chirp 乘子 $gamma_C(t) = exp(pi i lr(chevron.l t, C t chevron.r))$（$C$ 为实矩阵）模长恒为 $1$，且各阶导数具有多项式增长，故逐点乘法给出 $cal(S)(E)$ 的连续线性自同构与 $L^2(E)$ 的等距自同构；它与 Fourier 变换复合即得上剪切生成元。

#definition[相空间与对称时频平移][
相空间 $E times E$ 的元素记作 $z = (x, omega)$，其标准辛形式为
$ [z_1, z_2] = lr(chevron.l x_1, omega_2 chevron.r) - lr(chevron.l omega_1, x_2 chevron.r) $；
实线性映射为辛的，当且仅当它保持该形式。设 $M_omega$ 为乘以调制特征 $t arrow.r.bar exp(2 pi i lr(chevron.l omega, t chevron.r))$ 的算子，$T_x$ 为平移 $f(t) arrow.r.bar f(t - x)$，则对称时频平移
$ rho(x, omega) = T_(x/2) M_omega T_(x/2) $
在 $cal(S)(E)$、$L^p(E)$（$1 <= p <= infinity$）与 $cal(S)'(E)$ 上分别给出自同构，并满足射影合成律
$ rho(z_1 + z_2) = exp(pi i [z_1, z_2]) rho(z_1) rho(z_2) $。
]

#theorem[缓增分布的核定理与不变分布][
设 $E_1, E_2, E_3$ 为有限维实内积空间。Schwartz 空间上的张量积 $f times.o g$，即 $(f times.o g)(z_1, z_2) = f(z_1) g(z_2)$，是双连续的，其线性扩张给出完备射影张量积 $cal(S)(E_1) times.o cal(S)(E_2)$ 与 $cal(S)(E_1 times E_2)$ 之间的拓扑同构，且初等张量的线性张成在右端稠密；$L^2$ 情形有相应的张量积，范数满足 $norm(f times.o g) = norm(f) norm(g)$。进一步，弱星连续的线性算子 $cal(S)(E_1) -> cal(S)'(E_2)$ 与缓增分布 $cal(S)'(E_1 times E_2)$ 典范地线性同构，而分别弱星连续的双线性映射 $cal(S)(E_1) times cal(S)(E_2) -> cal(S)'(E_3)$ 由唯一的缓增分布核表示。平移不变的缓增分布恰为 Lebesgue 测度的标量倍，调制不变的缓增分布恰为原点处 Dirac 分布的标量倍。
]

#theorem[不可约性与 metaplectic 算子][
设 $E$ 非平凡。
(1) 对任意非零 $F_0 in cal(S)(E)$，轨道 $lr(\{ rho(z) F_0 | z in E times E \})$ 的线性张成在 $cal(S)(E)$ 中稠密，在 $L^2(E)$ 中的像按范数稠密；特别地，当 $1 <= p < infinity$ 时不存在非零的 $L^p$ 特征分布。
(2) 与所有 $rho(z)$ 交换的连续线性算子 $cal(S)(E) -> cal(S)'(E)$ 是典范嵌入的标量倍；$L^2(E)$ 上与所有 $rho(z)$ 交换的线性等距自同构是单位模标量的倍数。
(3) 对每个实辛矩阵 $A$，存在相容的 metaplectic 算子 $hat(A)$，分别是 $cal(S)(E)$ 的连续线性自同构、$L^2(E)$ 的线性等距自同构与 $cal(S)'(E)$ 的自同构，满足 $hat(A) rho(z) hat(A)^(-1) = rho(A z)$；当 $A$ 不是恒等矩阵时这些算子均非平凡。
]

#proof[二次 chirp 乘子、Fourier 变换与上剪切生成元分别与下剪切、旋转与上剪切等辛变换相交织；任一辛矩阵可分解为五个辛剪切的乘积，逐个复合即得 $hat(A)$，交织关系沿复合传递。轨道稠密性则由射影合成律以及 Fourier 变换把平移变为调制、把调制变为平移得到。]

== 度量图：最短路度量、周期轨道与谱迹公式

设 $cal(V)$、$cal(E)_b$、$cal(R)$ 为指标集。度量多重图给每条有界边 $e$ 指定起点、终点与正长度 $ell_e$，给每条射线 $r$ 指定附着顶点。

#definition[点载体][
图 $cal(G)$ 的点载体是三类点的不交并：顶点、每条有界边的内部 $union.sq.big_e (0, ell_e)$，以及每条射线的内部 $cal(R) times (0, infinity)$。闭边参数化 $iota_e : bb(R) -> cal(G)$ 把 $t <= 0$ 送到起点、把 $t >= ell_e$ 送到终点、其余点送到边的内部，闭射线参数化 $iota_r$ 类似。
]

每条有界边按方向贡献两个关联半边，自环贡献两次，顶点的度即关联半边的基数。链空间 $bb(F)_2^(cal(E)_b)$ 经关联算子 $partial_1$ 映到 $bb(F)_2^((cal(V)))$，其核是二元圈空间 $Z_1(cal(G); bb(F)_2)$；链 $c$ 的长度是 $sum_(e in op("supp") c) ell_e$。

#theorem[最短路度量][
设 $cal(G)$ 由步行预连通。点载体上有典范的最短路伪度量 $d$，即连接两点的一切分段线段步行长度的下确界；若边长有正下界，则它是度量。沿每条闭边与闭射线为 $1$-Lipschitz 的函数自动全局 $1$-Lipschitz；射线的参数化是等距嵌入；有界边上两点的距离是弦长与绕行距离两者之小。
]

#proof[
把步行按边分段，在每段上估计增量再求和即得全局界；反向不等式由长度趋近下确界的步行得到。
]

开边与开射线是开集，顶点集是闭集，闭边紧，故连通的组合紧图的点载体紧。组合同构诱导点载体之间的满等距。

#proposition[圈空间与最短圈系][
设 $cal(G)$ 有限且连通，则
$ dim_(bb(F)_2) Z_1(cal(G); bb(F)_2) = abs(cal(E)_b) + 1 - abs(cal(V)) =: beta_1(cal(G)) . $
生成树的每条非树边给出唯一的基本圈，它们构成圈空间的一组基。存在按长度排序的分量极小基，即最短圈系；其长度序列在组合同构下不变，且对每个 $r$，长度不超过 $r$ 的圈所张成的子空间的维数等于不超过 $r$ 的最短圈长度的个数。
]

#proof[
维数公式由握手引理与秩—零化度定理给出，基本圈的张成性来自树删边后的连通性，最短圈系的存在与阈值刻画是拟阵交换论证的结果。
]

以顶点 $v_0$ 为基点的距离势函数沿每条边是帐篷函数 $f(iota_e(t)) = min(f(op("src") e) + t, f(op("tgt") e) + ell_e - t)$。

在无射线的图中，非空闭步列按循环旋转取商即得周期轨道 $p$，其长度 $ell(p)$ 与标准 Kirchhoff 顶点散射权 $S_V(p)$ 都与代表元无关，且 $S_V(p^m) = S_V(p)^m$、有限边时 $abs(S_V(p)) <= 1$。每个周期轨道有本原部分与重数。以有向边为指标的键散射矩阵在连通紧图上是酉矩阵；乘以对角传播子 $exp(i k ell_e)$ 得到的一步演化算子 $U(k)$ 在上半平面满足 $norm(U(k)) <= exp(- op("Im") k dot ell_0)$。

#theorem[最短轨道长度][
设 $cal(G)$ 非空、有限边且无射线。则 $ell_min(cal(G)) := inf_p ell(p) > 0$，且下确界由某个周期轨道达到；它等于 $inf_e ell_e$（存在自环时）与 $2 inf_e ell_e$ 中的较小者，无自环时即 $2 inf_e ell_e$。对每个 $R$，长度不超过 $R$ 的周期轨道只有有限多个。
]

#proof[
任何闭步列或者在同一条边上折返，或者至少经过一条边两次；有限边数使长度有界的闭步列只有有限多个，故下确界可达。
]

#definition[分片仿射函数与图 Laplace 算子][
函数 $F : cal(G) -> bb(R)$ 称为分片仿射的，若它沿每条闭边在 $[0, ell_e]$ 上连续且分片线性，沿每条闭射线分片线性并在充分远处线性；按流出斜率约定，$Delta_cal(G) F(x)$ 在顶点处是各关联半边流出斜率之和，在边或射线的内部是右斜率减左斜率。
]

有限边时 $Delta_cal(G) F$ 是有限支撑的原子测度，并有 Dirichlet 型 $cal(E)_cal(G)(F, H) = sum_e integral_0^(ell_e) F'_e(t) H'_e(t) dif t$。在紧图上逐边分部积分得 $sum_x (Delta_cal(G) F)(x) H(x) = - cal(E)_cal(G)(F, H)$，特别地 $Delta_cal(G) F$ 的总质量为零；由此得到极值原理：Dirichlet 能量为零当且仅当函数为常数，全局调和函数必为常数。有限支撑的原子测度是某个分片仿射函数的图 Laplace 算子，当且仅当其总质量为零。于是对 $a != b$ 存在唯一的归一化两点 Green 核 $g_(a, b)$，满足 $Delta_cal(G) g_(a, b) = delta_b - delta_a$ 与 $g_(a, b)(b) = 0$；它非负且在 $a$ 处取最大值， $g_(a, b)(a) = cal(E)_cal(G)(g_(a, b), g_(a, b)) > 0$。

#theorem[Kirchhoff 谱与迹公式][
设 $cal(G)$ 为连通的紧无射线度量多重图，总长度为 $cal(L)$，记 $lambda_j^K$、$lambda_j^D$ 分别为 Kirchhoff 条件与完全解耦 Dirichlet 条件下的零势变分特征值，$k_j = sqrt(lambda_j^K)$。则 $lambda_0^K = 0 < lambda_1^K$，且对每个 $j$ 有
$ lambda_j^K <= lambda_j^D <= lambda_(j + abs(cal(V)))^K , quad ((j + 1 - abs(cal(V))) pi) / cal(L) <= k_j <= ((j + 1 + abs(cal(E)_b)) pi) / cal(L) , $
特别地 $k_j / j -> pi / cal(L)$。对任意 Schwartz 测试函数 $psi$，
$ 2 psi(0) + sum_(m=0)^infinity lr(( psi(k_(m+1)) + psi(- k_(m+1)) )) = chi(cal(G)) psi(0) + cal(L) / pi integral_(-infinity)^infinity psi(k) dif k + 1 / pi sum_p ell(op("prim") p) S_V(p) integral_(-infinity)^infinity cos(k ell(p)) psi(k) dif k . $
]

#proof[
特征值由 Courant—Fischer 变分刻画给出，夹逼与 Weyl 律由各边上 Dirichlet 正弦模式的计数及变分比较得到；迹公式把谱分布与键散射算子幂的迹展开相接，再用轨道余弦级数的绝对可和性取极限。
]

称度量空间为实树，若其中任意两点间的度量线段等距于闭区间且测地三角形是 $0$-薄的。实树满足 Buneman 四点条件，反之，满足四点条件的有限伪度量空间可等距嵌入某棵有限度量树的顶点集。由连续函数 $f : [0, 1] -> bb(R)$ 构造的轮廓树 $[0, 1] / lr(\{ d_f = 0 \})$，其中 $d_f(s, t) = f(s) + f(t) - 2 inf_(r in [min(s, t), max(s, t)]) f(r)$，是紧实树。有限度量树，即连通、无射线且圈空间为零的有限图，恰是点载体为实树的那些图；实树的一阶内蕴 Čech 同调在每个尺度上消失。

== 度量测度空间与微局部分析

设 $X$ 为伪度量空间，$mu$ 为其上的测度。称 $mu$ 在有界集上有限，若每个有界集 $S$ 都满足 $mu(S) < infinity$；称 $mu$ 在开集上为正，若每个非空开集具有正测度。称 $mu$ 具有指数 $delta$ 的环状衰减，若存在 $K >= 1$，使对一切 $x in X$、$r > 0$ 与 $0 < epsilon < 1$，
$ mu(B(x, r) without B(x, (1 - epsilon) r)) <= K epsilon^delta mu(B(x, r)) $
成立；把 $delta$ 换成更小的指数时该性质保持。一维 Lebesgue 测度满足 $1$-环状衰减，而两个 Dirac 测度之和不具有任何 $delta > 0$ 的环状衰减。

#definition[倍测度与 Ahlfors 正则性][
称 $mu$ 为常数 $C$ 的全局倍测度，若对一切 $x in X$ 与 $r > 0$ 有 $mu(overline(B)(x, 2 r)) <= C mu(overline(B)(x, r))$。称 $mu$ 为 $Q$-Ahlfors 正则的，若存在常数 $0 < C_1 <= C_2$，使得当 $r$ 小于全空间的直径时，
$ C_1 r^Q <= mu(overline(B)(x, r)) <= C_2 r^Q . $
]

#theorem[体积比较与维数界][
若 $mu$ 是常数 $C$ 的全局倍测度，则闭球与开球的体积可以互相控制，且对 $0 < r <= R$ 与任意 $x, y in X$，
$ mu(overline(B)(y, R)) <= C ((R + d(x, y)) / r)^s mu(overline(B)(x, r)), $
其中 $s$ 满足 $C <= 2^s$。于是全空间的 Assouad 维数不超过 $"log" C / "log" 2$，Hausdorff 维数也不超过它。若 $mu$ 是 Ahlfors $Q$-正则的，则全空间的 Hausdorff 维数与 Assouad 维数同时等于 $Q$，并且 $mu$ 与 $Q$ 维 Hausdorff 测度互相控制。
]
#proof[二进迭代给出任意尺度上的体积比较，再由球的包含关系得到跨中心与跨尺度的估计；维数界由倍测度所蕴含的 Assouad 齐次性推出。]

在 $kappa$-拟度量空间上，Aoki–Rolewicz 幂次度量化把拟度量换成与之等价的度量，并保持加倍性。在加倍度量测度空间上，中心与非中心的 Hardy–Littlewood 极大函数可以逐点比较，并满足弱型 $(1, 1)$ 估计与强型 $(p, p)$ 估计（$1 < p <= infinity$）。若 $mu$ 还在有界集上有限、在开集上为正并具有某个 $delta > 0$ 的环状衰减，则中心极大算子把有界连续函数映为有界连续函数，而且是 $1$-Lipschitz 的。

曲线族的 $p$-模由容许密度的 $L^p$ 积分的下确界定义，它对曲线族的包含单调，并对可数并次可加。Fuglede 的刻画断言，$p$-模为零当且仅当存在一个 $L^p$ 可积密度，其沿族中每条曲线的线积分都不小于 $1$。由此定义 $p$-弱上梯度；局部 Lipschitz 函数的下降斜率是弱上梯度，且这一性质在几乎处处相等下不变。

#definition[Hajłasz 梯度与 Hajłasz–Sobolev 空间][
设 $u : X -> E$，$g : X -> [0, infinity]$。若存在零测集 $N$，使对一切 $x, y in X without N$ 有
$ norm(u(x) - u(y)) <= d(x, y) (g(x) + g(y)), $
则称 $g$ 为 $u$ 的 Hajłasz 上梯度。称 $u$ 属于 $M^(1, p)$，若 $u in L^p(mu)$ 且存在几乎处处可测的 Hajłasz 上梯度 $g in L^p(mu)$；其齐次半范数是所有这类 $g$ 的 $L^p$ 范数的下确界。该空间对加法、数乘、绝对值与有界乘积封闭。
]

#theorem[Poincaré 型估计与 Riesz 势的 Sobolev 嵌入][
若 $(X, d, mu)$ 支持 $(q, p)$-Poincaré 不等式且 $mu$ 全局加倍，则在开球 Lebesgue 点处成立 Hajłasz–Koskela 极大振荡估计；当 $p$ 大于 Poincaré 指数时，$M^(1, p)$ 连续地嵌入到 Hölder 连续函数空间，在临界指数处嵌入到有界平均振荡空间。若 $mu$ 是 Ahlfors $Q$-正则的，$0 < alpha < Q$，$1 < p$，$alpha p < Q$ 且 $1 / q = 1 / p - alpha / Q$，则度量 Riesz 势满足
$ norm(I_(Q, alpha) f)_(L^q) <= C norm(f)_(L^p) . $
]
#proof[点态估计由 Poincaré 不等式与加倍性在二进尺度上迭代得到；Riesz 势的估计先把积分按二进环分解，再用逐点不等式把它与极大函数的几何平均比较。]

现在转向微局部分析。设 $E$ 为有限维实内积空间，$Omega subset E$ 为开集。分布的奇异支集是使它不能局部由光滑函数表示的点的集合，波前集则进一步记录这些点处的方向。$tau$-量子化把相空间符号沿内插弦 $(1 - tau) x + tau y$ 取值，$tau = 0$、$1$ 与 $1/2$ 分别给出左、右量子化与 Weyl 量子化；Weyl 量子化与 Moyal 星积在多项式符号上相容。

#theorem[非平稳相位原理][
设 $phi$ 为实相位，$u$ 为紧支光滑振幅，且在 $op("supp") u$ 上 $norm(nabla phi) != 0$。记 $L_phi$ 为相应向量场的形式转置算子，则对每个自然数 $N$ 与 $omega != 0$，
$ I(phi, u, omega) = omega^(-N) I(phi, L_phi^N u, omega), $
因而 $norm(I(phi, u, omega)) = O(omega^(-N))$；在半经典形式下相应地得到 $O(h^N)$。
]
#proof[沿向量场作 $N$ 次分部积分，每次提出一个 $omega^(-1)$ 的因子。]

#theorem[Hörmander 微局部正则性][
设 $P(x, D)$ 为阶数不超过 $m$ 的线性偏微分算子，其主象征为 $p_m(x, xi)$，特征集为
$ "Char"_m (P, Omega) = lr(\{ (x, xi) in Omega times (E without \{0\}) | p_m(x, xi) = 0 \}) . $
则对任意分布 $T$ 有 $"WF"(T) subset "WF"(P(x, D) T) union "Char"_m (P, Omega)$。特别地，若 $P$ 椭圆，则 $"WF"(P T) = "WF"(T)$ 且 $op("singsupp")(P T) = op("singsupp")(T)$。若光滑映射 $f$ 的法集与 $"WF"(T)$ 不相交，则拉回 $f^* T$ 有定义，且 $"WF"(f^* T) subset f^* "WF"(T)$。
]
#proof[把局部 Fourier 变换沿方向导数展开，分离出主象征的因子，再用参数化的非平稳相位估计控制余项；拉回情形在横截条件下作同样的振荡积分展开。]

== 模空间、平面 Mumford–Shah 泛函与 Musielak–Sobolev 空间

模空间理论以一个不必齐次、也不必凸的广义“长度”为出发点，支配着 Orlicz 型积分空间与自由不连续变分问题。

#definition[函数模与模向量空间][
设 $bb(K)$ 为实数域或复数域，$Y$ 为 $bb(K)$ 上的向量空间。映射 $rho : Y -> [0, infinity]$ 称为函数模，如果 $rho(u) = 0$ 当且仅当 $u = 0$，并且对满足 $norm(alpha) = 1$ 的标量 $alpha$ 有 $rho(alpha u) = rho(u)$。若对 $a, b >= 0$、$a + b = 1$ 恒有
$ rho(a u + b v) <= a rho(u) + b rho(v) , $
则称 $rho$ 为凸模。模向量空间定义为
$ Y_rho = lr(\{ u in Y | lim_(t -> 0) rho(t u) = 0 \}) , $
它是 $Y$ 的向量子空间。称 $u_n$ 模收敛于 $u$，若 $rho(u_n - u) -> 0$；若 $rho(u_n - u_m) -> 0$，则称其为模 Cauchy 序列。若 $Y_rho$ 中每个模 Cauchy 序列都模收敛于其中元素，则称模空间完备。若模收敛蕴含 $rho(u) <= lim inf_n rho(u_n)$，则称 $rho$ 具有 Fatou 性质；若存在 $tau > 0$ 使 $rho(2 u) <= tau rho(u)$，则称其满足 $Delta_2$ 条件。
]

径向单调性与次凸组合不等式 $rho(a u + b v) <= rho(u) + rho(v)$（$a + b <= 1$）对任意函数模成立，凸性给出带系数的加强形式及有限凸组合的 Jensen 不等式。在 $Delta_2$ 条件下，$rho$ 在 $Y_rho$ 上有限，模收敛对加法与标量乘法封闭，且模收敛序列必为模 Cauchy 序列。若凸模满足 $rho(k u) <= tau rho(u)$ 且 $k > 1$，则 $Y_rho$ 含有非零元时 $k <= tau$，故 $Delta_2$ 常数至少为 $2$。

#theorem[拟压缩不动点定理][
设 $C subset.eq Y_rho$ 为对 $T$ 不变的模完备子集。设 $0 <= K < 1$，且对任意 $x, y in C$，
$ rho(T x - T y) <= K max lr(\{ rho(x - y), rho(x - T x), rho(y - T y), rho(x - T y), rho(y - T x) \}) . $
若 $rho$ 具有 Fatou 性质，且 $x$ 的轨道直径有限，则 $T^n x$ 模收敛于唯一的 $omega in C$，$T omega = omega$，且 $rho(T^n x - omega) <= K^n sup_(m, n) rho(T^n x - T^m x)$。
]
#proof[
拟压缩条件使尾部轨道直径 $d_k = sup_(m, n >= k) rho(T^n x - T^m x)$ 满足 $d_(k+1) <= K d_k$，故轨道为模 Cauchy 序列。完备性给出极限 $omega$，Fatou 性质使 $rho(omega - T omega) = 0$；唯一性同理。严格压缩的情形是特例。
]

由模构造范数的方式是 Luxemburg 规范。

#proposition[Luxemburg 规范][
对凸模 $rho$ 令
$ norm(u)_(rho) = inf lr(\{ r > 0 | rho(u / r) <= 1 \}) . $
则该规范在 $Y_rho$ 上非负、仅在零元处为零、绝对齐次并满足三角不等式，故 $k = 1$ 时给出 $Y_rho$ 上的范数；当 $0 < k <= 1$ 时，$norm(u)_(rho)^k$ 给出 $k$ 次齐次的 $F$-范数。若再加上 $Delta_2$ 条件，则该度量下的收敛与模收敛一致，且模空间的完备性保证相应度量空间的完备性。
]
#proof[
齐次性由规范的定义直接得到；三角不等式来自凸模的次可加性以及 $rho(u/r) <= 1$、$rho(v/s) <= 1$ 所给出的 $rho((u+v)/(r+s)) <= 1$。$k < 1$ 时由凹性把范数的三角不等式转化为 $F$-范数的次可加性。
]

典型模说明了各假设的独立性。范数幂模 $rho_p(u) = norm(u)^p$（$p >= 1$）是凸的，模空间是整个空间，模收敛等同于范数收敛，$Delta_2$ 常数为 $2^p$；$p > 1$ 时它不满足一次正齐次性。指数 Orlicz 序列模 $sum_n (e^(abs(u_n)) - 1)$ 具有 Fatou 性质，其模空间恰为绝对可和序列。变指数序列模 $sum_n abs(u_n)^(n+1)$ 同样具有 Fatou 性质并完备，却对任何 $k > 1$ 都不满足 $Delta_k$ 条件。实直线上的跳跃模在 $abs(u) < 1$ 时取 $abs(u)$、否则取 $2 abs(u)$：它完备且满足 $Delta_2$，却不凸且无 Fatou 性质。以二进集 ${0} union lr(\{ 2^(-n) | n in bb(N) \})$ 上的映射 $0 mapsto 1$、$x mapsto x/2$ 为例，该映射满足定理中除 Fatou 性质外的全部假设，却没有不动点。

平面自由不连续问题以能量给出另一类模结构。

#definition[平面 Mumford–Shah 能量][
设 $u : bb(C) -> bb(R)$ 具有弱梯度。对 $O subset.eq bb(C)$ 与闭集 $K$，定义
$ E(u, K; O) = integral_(O without K) norm(D u)^2 dif x + cal(H)^1 (K inter O) , $
其中 $cal(H)^1$ 为一维 Hausdorff 测度。称 $(u, K)$ 可容许，若 $K$ 闭、$u in W^(1,2)_("loc")(bb(C) without K)$，且 $E(u, K; B) < infinity$ 对每个有界开集 $B$ 成立。若它在每个有界开集上相对于在紧集外与之相同的可容许对使能量最小，则称为绝对整体极小元。
]

爆破重标 $u_r(z) = r^(-1/2) u(p + r z)$ 使弱 Dirichlet 能量按 $r^(-1)$ 缩放。若连通集 $S$ 含 $x$ 及距 $x$ 至少 $delta$ 的点，则 $cal(H)^1 (S inter B(x, delta)) >= delta$；Jordan 曲线的内部是开集。

#theorem[Dirichlet 型问题的截断与比较][
设 $B subset.eq bb(C)$ 为开集，$g$ 为外部边值，$(u, K)$ 为相应 Dirichlet 问题在 $B$ 上的可容许对。若 $M >= 0$ 且在 $B$ 外有 $abs(g) <= M$，则把 $u$ 截断到 $[-M, M]$ 不增加弱 Dirichlet 能量与 Mumford–Shah 能量，并保持可容许性与极小性。圆周 $partial B(c, r)$ 的一维 Hausdorff 测度为 $2 pi r$，而对任意 $C^1$ 边值，以圆周为裂缝集的容许对都不是圆盘上的极小元。
]
#proof[
截断函数的弱梯度几乎处处为原梯度乘以区间示性函数，故能量不增。局部间隙打开比较给出严格更小的能量，从而排除圆周作为极小裂缝集。
]

最后考虑带空间依赖的 Orlicz 结构。设 $(X, Sigma, mu)$ 为测度空间，$Phi(x, dot)$ 为可测的 $N$-函数族。Musielak 模为 $rho_Phi(f) = integral Phi(x, norm(f(x))) dif mu$，Luxemburg 范数取使 $integral Phi(x, norm(f(x))/r) dif mu <= 1$ 的最小 $r > 0$。有限范数的几乎处处相等类构成完备赋范空间 $L^Phi(mu; E)$，且在一致伸缩界下范数收敛与模收敛等价。若 $tilde(Phi)$ 为互补函数，则 $integral norm(u(x)) norm(v(x)) dif mu <= 2 norm(u)_(L^Phi) norm(v)_(L^(tilde(Phi)))$；连续线性泛函由关于互补空间的积分配对表示，由此得到反射性与弱序列紧性。

#theorem[分数阶 Musielak–Sobolev 嵌入][
设 $Omega subset.eq bb(R)^(n+1)$ 为有界 Lipschitz 区域，$0 < s < 1$，$G(x, y, dot)$ 为两点 $N$-函数族，$W^(s, G)(Omega)$ 为由对角模与两点 Gagliardo 模
$ integral.double_(Omega times Omega) G lr((x, y, frac(abs(u(x) - u(y)), norm(x - y)^s))) frac(dif x dif y, norm(x - y)^(n+1)) $
定义的分数阶 Musielak–Sobolev 空间。记 $hat(G)_x$ 为 $G(x, x, dot)$，$hat(G)_x^*$ 为其分数阶 Sobolev 共轭。则在标准增长与一致伸缩假设下，存在连续线性嵌入 $W^(s, G)(Omega) arrow.r.hook L^(hat(G)_x^*)(Omega)$；若 $A$ 本质慢于 $hat(G)_x^*$，则 $W^(s, G)(Omega) arrow.r.hook L^A(Omega)$ 为紧嵌入。
]
#proof[
在立方体格剖分上把两点积分分为对角线附近与远场两部分：远场由 $L^1$ 预紧性控制，对角线附近由共轭函数的积分估计控制。慢增长条件把临界嵌入与 $L^1$ 预紧性复合，即得紧性。
]

限制到子区域是连续线性的，模与范数可在格立方体上可数分解；紧支 Lipschitz 函数与光滑函数属于该空间，联合模积分可微，其导数具有 $(S_+)$ 单调性。

== 球面调和函数与带核函数

设 $sigma$ 为非空有限集，$E$ 为以 $sigma$ 为指标的欧氏空间，$S$ 为其单位球面，$sigma_S$ 为球面的极坐标面积测度，$mu_S$ 为归一化的均匀概率测度。记 $r^2 = sum_(i in sigma) X_i^2$，$Delta$ 为多项式环上的形式拉普拉斯算子。

#definition[球面调和空间与带核函数][若 $d$ 次齐次多项式 $P$ 满足 $Delta P = 0$，则称 $P$ 为调和的；调和的 $d$ 次齐次多项式在 $S$ 上的限制构成 $d$ 次球面调和空间 $cal(Y)_d$。经连续函数到 $L^2(mu_S)$ 的嵌入，$cal(Y)_d$ 等距同构于 $L^2(mu_S)$ 的闭子空间。固定极点 $xi in S$，由 Riesz 表示定理存在唯一的函数 $eta mapsto Z_d(eta, xi)$，$Z_d(dot, xi) in cal(Y)_d$，使对一切 $Y in cal(Y)_d$ 有
$ integral_S Y(eta) Z_d(eta, xi) dif mu_S (eta) = Y(xi) . $
称 $Z_d$ 为 $d$ 次带核函数。]

#theorem[正交性与完备性][不同次数的球面调和空间在 $L^2(mu_S)$ 中两两正交；球面多项式在 $C(S)$ 中按一致收敛稠密，故 $union.big_(d >= 0) cal(Y)_d$ 在 $C(S)$ 中稠密，其在 $L^2(mu_S)$ 中的正交补为零。]

#proof[对次数分别为 $a$、$b$ 的齐次多项式 $P$、$Q$，极坐标—高斯恒等式给出 $integral_E P(x) Q(x) e^(- norm(x)^2) dif x = frac(1, 2) Gamma(frac(abs(sigma) + a + b, 2)) integral_S P Q dif mu_S$；取 $P$、$Q$ 为不同次数的调和多项式即得正交性。稠密性由 Stone–Weierstrass 定理与齐次多项式的调和分解得到。]

#theorem[带核函数的性质][对 $cal(Y)_d$ 的任一 $L^2(mu_S)$-标准正交基 $lr(\{ Y_j \})$，有加法定理
$ Z_d(eta, xi) = sum_j Y_j(eta) Y_j(xi) . $
此外 $Z_d$ 关于两个变量对称，在任意线性等距变换下不变，对角线上取常值 $op("dim") cal(Y)_d$，并满足最佳一致界 $abs(Z_d(eta, xi)) <= op("dim") cal(Y)_d$。零次时 $Z_0$ 为常值函数 $1$，一次时 $Z_1(eta, xi)$ 是内积 $lr(chevron.l eta, xi chevron.r)$ 的常数倍。]

#theorem[Funk–Hecke 公式][设 $n >= 2$，$l in bb(N)$，$K$ 为实函数且 $t mapsto K(t) (1 - t^2)^((n - 2) / 2)$ 在 $lr([ -1, 1 ])$ 上可积。则对任意 $Y in cal(Y)_l$ 与极点 $xi$，
$ integral_(S^n) K(lr(chevron.l xi, eta chevron.r)) Y(eta) dif sigma_S (eta) = lambda_(n, l)(K) Y(xi) , $
其中特征值由
$ lambda_(n, l)(K) = frac(omega_(n - 1), C_l^((n - 1) / 2)(1)) integral_(-1)^1 K(t) C_l^((n - 1) / 2)(t) (1 - t^2)^((n - 2) / 2) dif t $
给出，$C_l^((n - 1) / 2)$ 为 Gegenbauer 多项式，$omega_(n - 1)$ 为球面面积。]

#proof[把球面积分沿极轴化为 $lr([ -1, 1 ])$ 上带权 $(1 - t^2)^((n - 2) / 2)$ 的积分，再对核作 Gegenbauer 展开并使用带核函数的再生性质。]

#example[低维情形][三维球面上 $n$ 次调和多项式空间维数为 $2n + 1$，带核函数为 $Z_n(x, y) = (2n + 1) P_n(lr(chevron.l x, y chevron.r))$，其中 $P_n$ 为 Legendre 多项式；此时 Funk–Hecke 特征值化为 $lambda_n(f) = 2 pi integral_(-1)^1 P_n(t) f(t) dif t$，而弱奇异弦积分 $integral_(S^2) norm(x - y)^(-1) dif sigma_S (y)$ 恰为球面面积 $4 pi$。在平面单位圆上，调和空间维数在零次为 $1$、其余次数为 $2$，带核函数由第一类 Chebyshev 多项式给出，圆周上的 Funk–Hecke 特征值由 $integral_0^pi g(cos theta) T_j(cos theta) dif theta$ 的常数倍给出。]

#theorem[Schoenberg 定理][设 $n >= 2$，$K : S^(n - 1) times S^(n - 1) -> bb(R)$ 联合连续且正交不变。则 $K$ 半正定当且仅当存在非负数列 $lr((a_k))$，使
$ K(x, y) = sum_(k >= 0) a_k P_k^((n))(lr(chevron.l x, y chevron.r)) , $
其中 $P_k^((n))$ 是满足 $P_k^((n))(1) = 1$ 的归一化 Gegenbauer 多项式，级数在 $S^(n - 1) times S^(n - 1)$ 上一致收敛，并且 $sum_k a_k = K(x, x)$。]

#proof[正交不变性先给出单变量表示 $K(x, y) = phi(lr(chevron.l x, y chevron.r))$，其中 $phi$ 在 $lr([ -1, 1 ])$ 上连续；再把 $phi$ 按 Gegenbauer 多项式展开，并用正定核在球面调和分解下的系数刻画证明系数非负。]

#remark[相关的分析工具][本节其余结果概述如下。多指标偏导 $partial^alpha$ 与常系数算子 $P(partial) = sum_alpha P_alpha partial^alpha$ 给出带积分余项的多元 Taylor 公式及余项估计，并在多项式上与代数微分算子一致。Hobson 定理把 $P(partial) norm(x)^p$ 展开为 $P$ 的各阶迭代拉普拉斯的组合，由此得到 $lr((W r^(2m)))(partial)$ 零化 Riesz 核 $norm(x)^(2m - n)$。在平面上，多项式拉普拉斯在任意交换 $bb(Q)$-代数上具有显式组合右逆，它把齐次次数提高 $2$，故该算子满射，并给出 Poisson 方程的显式解。球面反射平均算子是对称子空间上的正交投影，该子空间的维数占比不超过 $(d - 1) / d$，其中 $d$ 为坐标个数。以调和投影定义的球面 Sobolev 空间满足尾估计 $norm(f - Pi_M f) <= (M + 1)^(-r) norm(f)_(H^r)$。此外还有归一化球面 Legendre 多项式的 Bernstein 型衰减不等式、球面上的 $L^p$ 型 Pawelke 不等式、正交群上的 Schur 正交性恒等式，以及同心球面层位势的模态分解。
]

== 费希尔–邦比耶里内积、对偶多项式基与复球谐

设 $sigma$ 为有限指标集，$R$ 为交换环，$cal(A) = R[X_i | i in sigma]$。对多重指标 $alpha$ 记 $alpha! = product_i (alpha_i)!$。

#definition[费希尔–邦比耶里内积][
若 $p = sum_alpha c_alpha(p) X^alpha$，$q = sum_alpha c_alpha(q) X^alpha$，则
$ lr(chevron.l p, q chevron.r)_F = sum_alpha alpha! c_alpha(p) c_alpha(q) $。
在 $bb(C)$ 上改用半双线性形式 $lr(chevron.l p, q chevron.r)_F = sum_alpha alpha! overline(c_alpha(p)) c_alpha(q)$，并令 $norm(p)_F = sqrt(lr(chevron.l p, p chevron.r)_F)$。
]

单项式彼此正交，次数不同的齐次多项式正交；该形式正定，于是 $cal(A)$ 成为内积空间，柯西–施瓦茨不等式与三角不等式成立。常数系数微分算子给出代数同态 $p mapsto p(partial)$，它把 $X_i$ 送到 $partial_i$，把乘积送到算子复合，并以 $p(partial) q$ 的常数项等于 $lr(chevron.l p, q chevron.r)_F$。

#theorem[伴随性与调和分解][
$ lr(chevron.l X_i p, q chevron.r)_F = lr(chevron.l p, partial_i q chevron.r)_F $，$ lr(chevron.l norm(x)^2 p, q chevron.r)_F = lr(chevron.l p, Delta q chevron.r)_F $；
每个次数为 $e + 2$ 的齐次多项式唯一地写成 $p = h + norm(x)^2 q$，其中 $h$ 调和而 $q$ 的次数为 $e$，并且 $norm(p)_F^2 = norm(h)_F^2 + norm(norm(x)^2 q)_F^2$。
]

#proof[
伴随性由单项式正交性逐项比较系数得到；被 $norm(x)^2$ 整除的多项式与调和多项式正交，故分解正交，而维数计数给出存在性与唯一性。
]

核 $L_(y,d) = (d!)^(-1) (sum_i overline(y_i) X_i)^d$ 再生求值，即 $lr(chevron.l L_(y,d), p chevron.r)_F = p(y)$，并给出逐点估计 $abs(p(y)) <= norm(y)^d norm(p)_F / sqrt(d!)$。内积在正交线性变换下不变；取标准复高斯乘积测度 $gamma_sigma$，则 $lr(chevron.l p, q chevron.r)_F = integral overline(p(z)) q(z) dif gamma_sigma (z)$。

#theorem[邦比耶里乘积不等式][
若 $P$、$Q$ 分别为 $k$、$l$ 次齐次，则
$ norm(P)_F norm(Q)_F <= norm(P Q)_F <= sqrt(binom(k + l, k)) norm(P)_F norm(Q)_F $。
以 $(m!)^(-1/2) norm(P)_F$ 归一化后，上界成为次乘性。
]

把乘积的系数按偏导展开并利用单项式正交性即得两界，同一展开还给出魏克正规序恒等式。此外，$k$ 次齐次的 $P$ 与任意 $f$ 满足 $norm(P f)_F <= norm(f)_F (1 + deg f)^(k/2) sum_alpha abs(c_alpha(P)) sqrt(alpha!)$。

设 $W$ 为有限正交变换群，$epsilon$ 为其特征标。等型投影自伴，并在等变子空间上恒等。根的乘积 $cal(D) = product_alpha ell_alpha$ 整除每个关于这些反射变号的多项式，且商唯一。沿各根方向依次求代数反导数再做投影，得到 $cal(D)(partial)$ 在对称等变子空间上的右逆，同时也是除以 $cal(D)$ 的费希尔伴随，其结果与根的排列无关。

设 $iota$ 为有限非空指标集，$Delta^iota$ 为标准单纯形，$K$ 次齐次多项式以 $lr(chevron.l P, Q chevron.r)_Delta = integral_(Delta^iota) P(r) Q(r) dif r$ 构成实内积空间。记 $c_k = K! / product_i k_i!$ 及 $M_k = c_k x^k$。

#theorem[对偶多项式基][
矩阵 $G_(k,l) = product_i (k_i + l_i)!$ 对称正定，而
$ D_l = sum_k ((2K + abs(iota) - 1)! / c_l) (G^(-1))_(k,l) x^k $
满足 $integral_(Delta^iota) M_k D_l dif r = delta_(k,l)$，因而是唯一确定的。每个 $D_l$ 在单纯形上的积分为 $1$，且 $sum_l D_l$ 在 $sum_i r_i = 1$ 上恒等于 $((K + abs(iota) - 1)!) / K!$。
]

当 $abs(iota) = 2$ 时，$D_l$ 限制到线段上恰为对偶伯恩斯坦多项式。

把 $bb(C)^m$ 与 $bb(R)^(2m)$ 等距等同，在 $bb(C)[z_1, dots, z_m, w_1, dots, w_m]$ 中以 $B_(j,k)$ 记 $(j,k)$ 次双齐次子空间，其维数为 $binom(m + j - 1, j) binom(m + k - 1, k)$。令 $Delta_bb(C) = sum_r partial_(z_r) partial_(w_r)$，$rho = sum_r z_r w_r$，$H_(j,k)$ 为 $B_(j,k)$ 中的调和子空间。

#theorem[双分次费希尔分解][
当 $m >= 1$ 时 $B_(j+1,k+1) = H_(j+1,k+1) plus.o rho B_(j,k)$，故 $B_(j,k) = plus.o_(s <= min(j,k)) rho^s H_(j-s,k-s)$，从而 $H_(j,k)$ 的维数由二项式差给出闭式。
]

#proof[
关键恒等式是对 $B_(j,k)$ 中任意 $P$ 成立的 $Delta_bb(C)(rho P) = rho Delta_bb(C) P + (m + j + k) P$；由此对 $min(j,k)$ 归纳即得分解。
]

限制到球面 $S^(2m-1)$ 得复球谐子空间 $cal(H)_(j,k)$，不同双次数在球面 $L^2$ 中正交。取实部并限于 $j <= k$ 得实折叠子空间，其维数在 $j = k$ 时为 $dim_bb(C) H_(j,j)$，在 $j < k$ 时为其两倍；这些实子空间两两正交，其线性张成在 $L^2(S^(2m-1))$ 中完备，可取为一组正交希尔伯特基。酉群在球面上传递并保持均匀测度，其拉回保持各 $cal(H)_(j,k)$ 且与 $Delta_bb(C)$ 交换；全部双分次球谐的线性张成在 $C(S^(2n-1), bb(C))$ 中一致稠密。对 $n >= 2$，均匀球面平均 $eta mapsto f(lr(chevron.l xi, eta chevron.r)_bb(C))$ 可化为单位圆盘上以 $(1 - r^2)^(n-2)$ 为权的极坐标积分。

对全纯多项式 $h$ 记 $abs(h)^2 = h(z) overline(h(w))$。多项式 $P(z, w)$ 称为埃尔米特的，若交换 $z_r$ 与 $w_r$ 并取系数共轭后不变；这等价于 $P(z, overline(z))$ 恒为实数。其埃尔米特秩为全体切片 $P(z, overline(w))$（$w$ 视为参数）所张成的全纯多项式空间的维数。

#theorem[符号平方和分解][
每个埃尔米特多项式可写成 $P = sum_(i=1)^p abs(h_i)^2 - sum_(j=1)^q abs(g_j)^2$，其中 $h_i$、$g_j$ 线性无关且 $p + q$ 等于 $P$ 的埃尔米特秩。最小分解的 $p$、$q$ 唯一，但分解本身在不定酉群 $U(p,q)$ 的作用下不唯一；齐次情形可取各 $h_i$、$g_j$ 同次齐次。线性拉回不增秩，可逆拉回与埃尔米特齐次化保持秩。
]

平方和多项式是最小分解中 $q = 0$ 的特殊情形，此时秩等于任一平方和表示中生成元所张成空间的维数。埃本费尔特猜想断言：若 $A$ 为非零埃尔米特多项式且 $A rho$ 是平方和，则其埃尔米特秩受 $n$ 的三角数阈值控制，落入由满足 $k(k+1)/2 < n$ 的最大 $k$ 所确定的区间。$A = 1$ 给出秩 $n$；$n = 2$、$A = rho$ 给出秩 $3$，恰达上界。多项式 $abs(z_0)^2 - abs(z_1)^2$ 是埃尔米特的，却不是平方和。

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

== 巢代数、交换子空间格与幂零距离

设 $H$ 为完备的实或复 Hilbert 空间。$H$ 的闭线性子空间全体按包含关系构成完备格，其上确界为闭线性张成，下确界为交。记 $P^perp$ 为子空间 $P$ 的正交补，$E_P$ 为到 $P$ 的正交投影，则 $E_(P^perp) = 1 - E_P$，而 $P subset.eq Q$ 等价于 $E_P E_Q = E_P$。

#definition[子空间格、巢与巢代数][
  设 $cal(L)$ 为由 $H$ 的若干闭子空间组成的集合。若 $cal(L)$ 含有 $bot$ 与 $top$，对任意子集的上确界与下确界封闭，并且 $lr(\{ E_P | P in cal(L) \})$ 在强算子拓扑下为闭集，则称 $cal(L)$ 为 #emph[子空间格]；按包含关系全序的子空间格称为 #emph[巢]。对巢中元 $P$ 记 $P_- = sup lr(\{ Q in cal(L) | Q subset P, Q != P \})$，若恒有 $P_- = P$，则称该巢为 #emph[连续巢]。对任意闭子空间集合 $cal(L)$，令
  $ op("Alg") cal(L) = lr(\{ T in cal(B)(H) | forall P in cal(L), T(P) subset P \}) $
  并称之为 $cal(L)$ 的 #emph[巢代数]。
]

若 $cal(L) subset cal(L)'$，则 $op("Alg") cal(L)' subset op("Alg") cal(L)$。每个巢代数在算子范数下闭，在弱算子拓扑下闭，而且是自反的：若 $op("Lat") cal(S)$ 表示被算子族 $cal(S)$ 的每个成员保持不变的闭子空间所成的格，则 $op("Alg")(op("Lat")(op("Alg") cal(L))) = op("Alg") cal(L)$，并且 $cal(S) subset op("Alg") cal(L)$ 当且仅当 $cal(L) subset op("Lat") cal(S)$。当 $cal(L)$ 为巢时，每个 $E_P$ 本身属于 $op("Alg") cal(L)$，而取伴随把 $op("Alg") cal(L)$ 变为 $op("Alg") cal(L)^perp$，其中 $cal(L)^perp = lr(\{ P^perp | P in cal(L) \})$。这些结论在一般 Banach 空间上同样成立：巢代数对范数收敛封闭，且当 $norm(T) < abs(mu)$ 时，$mu - T$ 的预解式仍属于该代数。

#theorem[秩一算子的成员判据][
  设 $cal(L)$ 为 $H$ 上的巢，$x, y in H$，$x != 0$，并以 $x times.o y$ 表示算子 $z |-> lr(chevron.l z, y chevron.r) x$。则 $x times.o y in op("Alg") cal(L)$ 当且仅当存在 $P in cal(L)$，使 $x in P$ 且 $E_(P_-) y = 0$；等价地，$E_((P_x)_-) y = 0$，其中 $P_x = inf lr(\{ P in cal(L) | x in P \})$ 是 $x$ 的支撑子空间。若 $cal(L)$ 为连续巢，则条件化为 $P_x subset.eq hat(P)_y$，其中 $hat(P)_y = sup lr(\{ P in cal(L) | E_P y = 0 \})$；特别地，此时 $x times.o y in op("Alg") cal(L)$ 蕴含 $lr(chevron.l x, y chevron.r) = 0$。
]
#proof[秩一算子与投影相乘只在相应一侧压缩向量，即 $E_P (x times.o y) E_Q = (E_P x) times.o (E_Q y)$。把它与不变性的投影刻画 $E_(P^perp) T E_P = 0$ 合并，并注意 $P_-$ 与 $P$ 之间没有 $cal(L)$ 中的子空间，即得所述判据。]

#example[Volterra 巢][
  在 $H = L^2(bb(R))$ 上，对 $t in bb(R)$ 令 $V_t$ 为在 $(-infinity, t]$ 上几乎处处为零的函数所成的闭子空间。则 $cal(V) = lr(\{ bot, top \}) union lr(\{ V_t | t in bb(R) \})$ 是 $H$ 上的连续巢。
]
#proof[$E_(V_t)$ 是乘以区间 $(-infinity, t]$ 的示性函数，故该族全序，且对 $s < t$ 有 $sup_(s<t) V_s = V_t$、$inf_(s>t) V_s = V_t$，左右跳跃均为零。]

对巢 $cal(L)$ 的有限单调分割 $bot = P_0 subset.eq P_1 subset.eq ... subset.eq P_k = top$，记 $Delta_i = E_(P_i) - E_(P_(i-1))$，并令 $U(T) = sum_(i=1)^k E_(P_(i-1)) T Delta_i$、$D(T) = sum_(i=1)^k Delta_i T Delta_i$。任一算子可分解为 $T = U(T) + L(T) + D(T)$，其中 $U(T)$ 与 $L(T)^*$ 都属于 $op("Alg") cal(L)$，$D(T)$ 是块对角部分。

#theorem[连续巢的对角小步定理][
  设 $cal(L)$ 为 $H$ 上的连续巢，不要求 $H$ 可分。则对任意 $x, y in H$ 与 $epsilon > 0$，存在 $cal(L)$ 的有限分割，使其块对角部分满足 $norm(D(x times.o y)) < epsilon$。
]
#proof[由 $norm(D(x times.o y)) <= max_i norm(Delta_i x) norm(y)$，只需使每一步的 $norm(Delta_i x)$ 充分小；连续性 $P_- = P$ 保证在任一区间内还能插入新的分点，故有限次细分即可。]

若子空间格 $cal(L)$ 的投影两两交换，则称 $cal(L)$ 为 #emph[交换子空间格]；每个巢都是交换子空间格，正交对偶 $cal(L)^perp$ 仍属此类。有限集合生成的有限子格由其子集之交的上确界全体组成，它仍是有限交换子空间格；这些有限子格按包含关系构成有向族并穷尽 $cal(L)$，因而 $op("Alg") cal(L)$ 是相应巢代数的有向交。

#theorem[有限交换子空间格上的插值][
  设 $H$ 为复 Hilbert 空间，$cal(L)$ 为有限交换子空间格，向量 $x, y in H$。若 $y$ 属于 $op("Alg") cal(L) x$ 的闭包，则存在 $T in op("Alg") cal(L)$，使 $norm(T) <= 1$ 且 $T x = y$；对偶地，对 $op("Alg") cal(L)^perp$ 有相应的插值结论。
]
#proof[有限格生成的投影代数把 $H$ 分解为有限多个正交原子块，问题化为有限维情形；逐块选取部分等视并作修正，即可得到所需的压缩。]

最后考虑有限链。设 $bot = K_0 subset.eq K_1 subset.eq ... subset.eq K_n = top$ 为有限闭子空间链，记 $E_j = E_(K_j)$。对 $n > 0$ 与 $A in cal(B)(H)$，令 $d_n (A)$ 为 $A$ 到 $n$ 次幂零算子集合的算子范数距离。它非负、不超过 $norm(A)$，对 $A$ 是 $1$-Lipschitz 的，并具有正齐次性与酉不变性。

#theorem[Power–Arveson 距离公式][
  对 $n > 0$ 与 $A in cal(B)(H)$，
  $ d_n (A) = inf_K max_(0 <= j < n) norm((1 - E_j) A E_(j+1)) $
  其中下确界取遍 $H$ 上所有有限闭子空间链。
]
#proof[若每一步压缩均不超过 $c$，则向下的 Parrott 构造给出 $n$ 次幂零的 $N$ 使 $norm(A - N) <= c$，此为上界；反向不等式由任一 $n$ 次幂零算子在任意长度为 $n+1$ 的链上必有一步压缩为零得到。]

== Poisson–Jensen 公式与亚纯函数的值分布

设 $f$ 是复平面上的亚纯函数。记 $T(r,f)$、$m(r,f)$、$N(r,f)$ 分别为它的特征函数、接近函数与极点计数函数；更一般地，$m(r,a,f)$ 与 $N(r,a,f)$ 表示 $a$ 值点的接近函数与计数函数，$overline(N)(r,a,f)$ 表示截断计数函数。全节以这些量以及例外半径集的度量为基本工具。

#definition[圆盘上的 Blaschke 因子][
设 $0 < R$ 且 $abs(a) < R$。半径 $R$ 的圆盘上以 $a$ 为零点的 Blaschke 因子定义为
$ B_(R,a)(z) = frac(R (z - a), R^2 - overline(a) z) $。
其分母在闭圆盘 $abs(z) <= R$ 上不为零，故 $B_(R,a)$ 在该处全纯，且除 $a$ 外没有零点；在边界圆周上有 $abs(B_(R,a)(z)) = 1$，在闭圆盘上有 $abs(B_(R,a)(z)) <= 1$。
]

#theorem[Poisson–Jensen 公式][
设 $0 < R$，$f$ 在闭圆盘 $overline(B)(0,R)$ 上亚纯，在圆周 $abs(z) = R$ 上既无零点也无极点，$z$ 为圆盘内 $f$ 的全纯点。则 $log abs(f(z))$ 等于 $log abs(f)$ 在该圆周上关于 Poisson 核的加权平均，加上 $f$ 在圆盘内的零点与极点所对应的 Blaschke 因子的对数之差，零点取正号、极点取负号，均按重数计。对 $z$ 求导即得 $f'/f$ 的相应表示。
]
#proof[把 $f$ 写成圆盘内无零点全纯函数与 Blaschke 因子之商，再对 $log abs(f)$ 应用圆周上的 Green 公式；圆周上无零点与极点保证积分有限。]

例外半径集的度量在此起关键作用。集合 $E subset.eq [1, infinity)$ 的对数测度为 $integral_E dif t / t$；若它有限，称 $E$ 具有有限对数测度；若 $E inter [1,R]$ 的对数测度与 $log R$ 之比趋于零，称 $E$ 具有零对数密度。这两类集合都对可数对角化封闭：任给一列这样的集合，存在一个同类集合最终包含其中每一个。有限 Lebesgue 测度集必有有限对数测度，零上密度集必有零对数密度。

#definition[阶、下阶与对数超阶][
设 $f$ 为亚纯函数。其阶为 $rho(f) = limsup_(r -> infinity) (log^+ T(r,f)) / (log r)$，下阶为同一表达式取 $liminf$；其对数超阶为 $rho_("log")(f) = limsup_(r -> infinity) (log^+ log^+ T(r,f)) / (log r)$。若 $log^+ T(r,f) / r -> 0$，则称 $f$ 具有次正规增长。对整函数，用最大模 $M(r,f)$ 定义的阶与上述阶相同。
]

#theorem[凸性与对数导数引理][
对任意亚纯函数 $f$，映射 $t mapsto T(e^t, f)$ 在 $[0, infinity)$ 上是凸的。若 $f$ 超越，则 $T(r,f) / log r -> infinity$，且该商在充分大的半径上严格递增。又若 $rho(f) < 1/2$，则 $m(r, f'/f) -> 0$，且对每个 $k$ 有 $m(r, f^((k))/f) -> 0$，无需除去任何例外半径。一般地，对超越亚纯函数有 $m(r, f'/f) = S(r,f)$，$T(r,f') <= 2 T(r,f) + S(r,f)$，$T(r, f^((k))) <= (k+1) T(r,f) + S(r,f)$，以及 $T(r, S(f)) <= 5 T(r,f) + S(r,f)$，其中 $S(r,f)$ 表示零上密度集之外不超过 $epsilon T(r,f)$ 的小误差项。
]
#proof[对 $log abs(f)$ 的圆周平均作凸性分析即得第一部分，超越情形由该商的单调性推出。对数导数的估计来自 Poisson–Jensen 公式的导数形式以及二进圆环上的例外半径排除。]

#theorem[有限阶亚纯函数的 Hadamard 分解][
设 $f$ 为阶不超过 $rho$ 的亚纯函数且不恒为零，$p = floor(rho)$。则存在次数不超过 $rho$ 的多项式 $Q$、整数 $m$ 以及分别由 $f$ 的零点与极点构成的 $p$ 阶 Weierstrass 典型乘积 $P_1$、$P_2$，使得
$ f(z) = z^m e^(Q(z)) frac(P_1(z), P_2(z)) $。
特别地，无处为零的有限阶整函数是次数不超过 $rho$ 的多项式的指数。
]
#proof[阶不超过 $rho$ 保证零点与极点的重数加权倒数 $r$ 次幂（$r > rho$）可和，故典型乘积收敛且增长可控；相除所得的无零点整函数的对数必为次数不超过 $rho$ 的多项式。]

#theorem[第二基本定理与四值定理][
设 $f$ 为超越亚纯函数，$S subset.eq bb(C) union \{ infinity \}$ 为有限目标集。则存在小误差项 $S(r,f)$，使得
$ (\#S - 1) T(r,f) <= sum_(a in S) overline(N)(r,a,f) + S(r,f) $。
若两个非常数亚纯函数以计重数方式共享四个互异值，则二者由一个 Möbius 变换相联系。
]
#proof[逐点比较 $f'$ 的零点与各 $a$ 值点的重数，得到分歧项的估计，再与第一基本定理及对数导数引理合并。]

作为推论，非常数亚纯函数至多遗漏两个值，无极点时至多遗漏一个；整函数至多有两个可达到的全分歧值。又若 $f$ 的阶为零，则它在仿射伸缩 $z mapsto q z + c$（$q != 0$）下阶不变，特征函数与计数函数的相应差仍为小误差项；若 $y$ 与次数为 $d$ 的非常数多项式复合，则复合函数的特征函数与 $y$ 在半径 $r^d$ 量级处的特征函数可互相用常数倍控制。

== 亚纯函数的值分布：Schwarzian 导数、第二基本定理与唯一性

设 $f$ 为复平面上的亚纯函数。对 $a in bb(C) union \{infinity\}$，以 $N(r, a; f)$ 记 $f$ 的 $a$-点按重数计数的积分计数函数，以 $overline(N)(r, a; f)$ 记不计重数的精简计数函数，以 $m(r, a; f)$ 记邻近函数，并令 $T(r, f) = m(r, infinity; f) + N(r, infinity; f)$。相对 $T(r, f)$ 可忽略的量记作 $S(r, f)$。对 $p in bb(N)$，以 $N_p(r, a; f)$ 记把每个 $a$-点的重数截断为 $min(m, p)$ 所得的截断计数函数；更一般地，可以只保留重数满足给定性质的 $a$-点，得到过滤计数函数及其精简形式。

#definition[亏量][
设 $f$ 亚纯，$a in bb(C) union \{infinity\}$，$p in bb(N)$。则
$ delta(a, f) = 1 - limsup_(r -> infinity) frac(N(r, a; f), T(r, f)), quad delta_p(a, f) = 1 - limsup_(r -> infinity) frac(N_p(r, a; f), T(r, f)), quad Theta(a, f) = 1 - limsup_(r -> infinity) frac(overline(N)(r, a; f), T(r, f)) $
依次称为经典亏量、截断亏量与分歧亏量。
]

截断只减小计数，故 $delta(a, f) <= delta_p(a, f)$，且 $delta_p$ 关于 $p$ 反单调；相应地有渐近估计 $N_p(r, a; f) <= (1 - delta_p(a, f) + epsilon) T(r, f)$。

Schwarzian 导数 $S_f = frac(f''', f') - frac(3, 2) (frac(f'', f'))^2$ 保持亚纯性，并且由函数在离散集之外的值唯一确定。

#lemma[Schwarzian 导数的局部二择性][
设 $f$ 在点 $z$ 处亚纯。则 $S_f$ 在 $z$ 处或正则，或恰有二阶极点；特别地，其在 $z$ 处的阶不小于 $-2$。二阶极点恰好出现在 $f'$ 的零点或 $f$ 的重极点处，而在 $f$ 的单极点处 $S_f$ 正则。
]
#proof[在 $f'(z) != 0$ 的解析点处表达式本身解析；在解析临界点或重极点处，$f'' / f'$ 的一阶极点占主导而给出二阶极点；单极点处各主部相消。]

因此，对 $bb(C)$ 上的亚纯函数，$S_f$ 的每个极点都是二阶的，且
$ N(r, infinity; S_f) <= 2 N(r, 0; f') + N(r, infinity; f) $。
指数函数 $w mapsto e^(c w)$（$c != 0$）的 Schwarzian 导数恒为 $-c^2 / 2$；正弦函数与 Weierstrass 椭圆函数的情形有显式公式，后者的半周期值是三次式 $4 w^3 - g_2 w - g_3$ 的三个互异根，并满足平移恒等式。

计数函数的对数凸性是 Cartan 的经典结果：若 $D$ 为非负的局部有限支撑除子，则 $t mapsto N(e^t, D)$ 在 $[0, infinity)$ 上凸，从而 $t mapsto T(e^t, f)$ 也是凸的。由此得到增长二分：亚纯函数或满足 $T(r, f) = O(log r)$，或为超越的。对任意非常数亚纯函数及任意 $k in bb(N)$，有 $m(r, f^((k)) / f) = S(r, f)$。

#theorem[分歧第二基本定理][
设 $f$ 为非常数亚纯函数，$A subset bb(C)$ 为非空有限集。则存在小误差项 $S(r, f)$，使得当 $r -> infinity$ 时
$ (op("card")(A) - 1) T(r, f) <= overline(N)(r, infinity; f) + sum_(a in A) overline(N)(r, a; f) + S(r, f) $。
另有带显式常数、对一切 $r >= 1$ 成立的定量形式。
]
#proof[把 $f$ 在各目标值与极点处的重数分歧用精简计数函数表达，再对各目标值应用对数导数引理；凸性保证余项可估计。]

在整函数情形，极点项消失，于是得到 Picard 小定理：非常数整函数的值域或为全平面，或为去掉一个点的平面。进一步，非常数整函数至多有两个全分歧值；指数函数只有一个全分歧值 $0$，正弦函数恰有两个，即 $1$ 与 $-1$，说明上界是精确的。若整函数的阶不超过 $1$，且有两个互异的可取全分歧值 $a != b$，则它必为正弦型：
$ f(z) = frac(a - b, 2) sin(c z + d) + frac(a + b, 2), quad c != 0 $。
对超越整函数还有两值估计与 Clunie 的一致径向带下界：存在严格递增趋于无穷的半径序列，使未积分计数函数在每个环带上一致地大。

#theorem[高阶导数零点的 Yamanoi 定理][
设 $f$ 为超越亚纯函数，$k in bb(N)$，$A subset bb(C)$ 有限，$epsilon > 0$。则存在零对数密度的集合 $E subset (e, infinity)$，使得对一切 $r > e$ 且 $r in.not E$，
$ k overline(N)(r, infinity; f) + sum_(a in A) (N(r, a; f) - overline(N)(r, a; f)) <= N(r, 0; f^((k + 1))) + epsilon T(r, f) $。
]
#proof[对 $f$ 及其各阶导数反复应用第二基本定理，并把重数分歧项逐阶累加；零对数密度的例外集来自对数导数引理的积分估计。]

取 $A = \{0\}$ 即得零点情形，并推出 Gol'dberg 关于重数至少为 $2$ 的界；超越性不可省略，$z mapsto z^(-1)$ 与三次多项式均给出反例。

对超越的次正规亚纯函数，位移后的对数导数引理同样成立：$m(r, f(z + c) / f(z)) = S(r, f)$，且位移前后的邻近函数、极点计数函数与特征函数之差都是小误差项；其证明从 Poisson 核差在圆周上的平均值估计出发。有理函数给出增长的基准：其特征函数为 $O(log r)$，且临界点有限；超越亚纯函数在有理函数域上代数无关，二元 Valiron–Mohon'ko 定理把有理组合 $P(f) / Q(f)$ 的特征函数归结为 $f$ 的特征函数。零点的收敛指数不超过 Nevanlinna 阶，并在平移下不变；零阶且除子平凡的亚纯函数必为常数。几何方面，对到 $n$ 维复射影空间的整曲线，以球面积 $A(t, f)$ 定义特征函数 $T(r, f) = integral_1^r frac(A(t, f), t) dif t$，并有 Green–Jensen 型的圆周平均表示。

在分担理论中，Lahiri 的加权分担把重数 $m$ 截断为 $min(m, k + 1)$；Banerjee 的加权分担不等式用公共单点与重数不等的点的精简计数函数控制两侧的精简计数函数。Yi 的辅助函数
$ H = (frac(F'', F') - 2 frac(F', F - 1)) - (frac(G'', G') - 2 frac(G', G - 1)) $
的零点包含 $F, G$ 的公共单 $1$-点，其极点由 $F, G$ 的重零点与重数不等的公共 $1$-点控制；若 $H$ 恒为零，则 $F$ 是 $G$ 的非退化莫比乌斯变换。

#theorem[Fang 的一值唯一性定理][
设 $f, g$ 为不恒为常数的亚纯函数，并以计重数方式分担 $1$。若
$ delta_2(0, f) + delta_2(0, g) + delta_2(infinity, f) + delta_2(infinity, g) > 3 $，
则在离散集之外有 $f g = 1$ 或 $f = g$。
]
#proof[对辅助函数 $H$ 的极点计数与零点计数分别估计，再结合截断亏量的假设排除例外情形。]

条件中的界是精确的：$e^z$ 与 $2 - e^z$ 以计重数方式分担 $1$，其截断亏量之和等于 $3$，但两种结论均不成立。$e^z$ 与 $e^(-z)$ 以计重数方式分担 $0, 1, -1, infinity$，是四值定理的基准例子。

== 非阿贝尔 Radon 变换与非紧性测度

设 $E$ 为实赋范空间，$A : E times E -> M_n(bb(R))$ 为矩阵势。沿定向射线 $tau |-> x + tau xi$ 由 Dyson 级数定义传播子 $T_(A,x,xi)(t,s)$，它满足 $partial_t T = A(x+t xi, xi) T$、Volterra 积分方程与乘法上闭链律 $T(t,r) T(r,s) = T(t,s)$，故 $T(t,s)^(-1) = T(s,t)$；此外有平移协变性与 Grönwall 型范数界。记入射基本矩阵 $Sigma_A(x,xi) = lim_(s_0 -> -infinity) T_(A,x,xi)(0,s_0)$，并定义非阿贝尔 Radon 变换
$ S(A)(x,xi) = lim_(s -> infinity) Sigma_A(x+s xi, xi) . $
势沿射线紧支时，$S(A)(x,xi)$ 就是传播子在有限区间两端的值；反对称势的传播子恒为特殊正交矩阵。把势扩充为分块上三角矩阵 $tilde(A)^(f) = mat(delim: "(", A(x,xi), f(x); 0, 0)$，其非阿贝尔 Radon 变换由 $S(A)$ 与矩阵衰减 X 射线变换
$ I_A(f)(x,xi) = integral_(-infinity)^(infinity) Sigma_A(x+tau xi,xi)^(-1) f(x+tau xi) dif tau $
显式给出。

在平面情形 $E = bb(R)^2$，取连接加 Higgs 势 $A(x,xi) = xi_1 A_1(x) + xi_2 A_2(x) + A_0(x)$。若光滑映射 $g : bb(R)^2 -> "GL"_n(bb(R))$ 在某球外恒为 $I_n$，并满足
$ B(x,xi) = g(x) A(x,xi) g(x)^(-1) + ((xi dot nabla_x) g(x)) g(x)^(-1) , $
则称 $g$ 为从 $(A_1,A_2,A_0)$ 到 $(B_1,B_2,B_0)$ 的交织规范变换。此时 $Sigma_B(x,xi) = g(x) Sigma_A(x,xi)$，故非阿贝尔 Radon 变换在规范变换下不变，而 $g$ 可由 $Sigma_B Sigma_A^(-1)$ 重构，在紧支三元组之间唯一。

#theorem[平面非阿贝尔 Radon 变换的唯一性][对任意阶数 $n$，两个光滑紧支的平面三元组在 $bb(R)^2 times bb(S)^1$ 上具有相同的非阿贝尔 Radon 变换，当且仅当它们平面规范等价。]
#proof[充分性即规范不变性。必要性沿各方向求解传输方程，由散射数据构造规范变换，并验证其光滑性与唯一性。]

纯 Higgs 势的规范变换必满足 $D g = 0$，故散射数据相同当且仅当 $A_0 = B_0$；矩阵衰减 X 射线变换在光滑紧支向量源上单射。

#definition[非紧性测度][设 $X$ 为伪度量空间，$Q subset X$ 为有界集。以 $chi(Q)$ 记使 $Q$ 具有有限 $epsilon$-网的正半径的下确界，$alpha(Q)$ 记覆盖 $Q$ 的有限个集合的直径下确界，$beta(Q)$ 记 $Q$ 中两两距离至少为 $r$ 的无限序列所给出的 $r$ 的上确界，$nu(Q)$ 记使 $Q$ 具有可数闭 $epsilon$-网的正半径下确界；依次称为 Hausdorff、Kuratowski、Istrăţescu 非紧性测度与不可分性测度。]

它们满足 $chi(Q) <= beta(Q) <= alpha(Q) <= 2 chi(Q)$。$chi(Q) = 0$ 当且仅当 $Q$ 全有界，$X$ 完备时等价于闭包紧；$chi$ 对取闭包与取凸包不变，对有限并取最大值，在 $K$-Lipschitz 映射下不超过 $K$ 倍。无限维赋范空间中 $chi(Q + t overline(B)) = chi(Q) + t$，半径 $r$ 的球面满足 $chi = r$。另有 $nu(Q) <= chi(Q)$，且 $nu(Q) = 0$ 当且仅当 $Q$ 可分；$ell^1$ 的闭单位球 $nu = 0$ 而 $chi = 1$。

弱非紧性测度借助双对偶定义：$omega(A)$ 是 $A$ 在双对偶中的弱星闭包到典则像的定向 Hausdorff 距离，$op("wk")(A)$ 是 $A$ 中序列的弱星聚点集到典则像的集合间下确界距离的上确界。

#theorem[弱非紧性测度的比较][对实或复赋范空间的有界集 $A$，有 $op("wk")(A) <= omega(A) <= 2 op("wk")(A)$。在 Banach 空间中，$omega(A) = 0$ 当且仅当 $A$ 相对弱紧；若空间非自反，则闭单位球上 $omega = op("wk") = 1$，空间自反时二者均为零。]
#proof[聚点集包含于闭包给出第一个不等式；对角选取并估计定向 Hausdorff 距离给出第二个。零值刻画由弱紧性与弱星紧性的对应得到，单位球的情形再用零一择一性。]

设 $(p_i)_(i in I)$ 为 $E$ 上定向的赋范半范数族，即 $norm(x) = op("sup")_i p_i(x)$。集合 $A$ 称为等赋范的，若对每个 $epsilon > 0$ 存在 $k$ 使 $norm(x) <= epsilon + p_k(x)$ 对所有 $x in A$ 成立。若每个 $p_i$ 都能从有界序列中抽出 Cauchy 子列，则 $A$ 全有界当且仅当 $A$ 有界且 $A - A$ 等赋范，$E$ 完备时等价于闭包紧。坐标半范数族给出 $ell^1$、$c_0$ 中相对紧性的尾消失刻画，以及 $ell^infinity(K)$ 与有界连续函数空间中的点态有界加振幅一致小刻画。

在 $ell^p(bb(N), bb(R))$（$1 <= p < infinity$）中，逐点有界序列可由对角法抽取收敛子列，Brezis–Lieb 恒等式给出范数分解，且 $beta(Q) <= 2^(1/p) chi(Q)$ 在有界 $alpha$-极小集上取等号。Goebel–Sękowski 模
$ Delta_(E,phi)(epsilon) = op("inf") lr(\{ 1 - op("dist")(0, op("conv") A) | A subset overline(B)_E, phi(A) > epsilon \}) $
满足 $delta_E <= Delta_(E,alpha) <= Delta_(E,beta) <= Delta_(E,chi)$，$delta_E$ 为 Clarkson 凸性模；在 $ell^p$（$1 < p < infinity$）上三模均有精确闭式。Bothe 归约给出 $Q$ 中的序列 $u$ 使 $chi(Q) <= 2 chi(lr(\{ u_n : n in bb(N) \}))$。

#proposition[等度连续族的非紧性][设 $Phi$ 为 $C([a,b], E)$ 中的有界等度连续族，$a <= b$。则 $chi(Phi) = op("sup")_(t in [a,b]) chi(Phi(t))$，且上确界可取到，$t |-> chi(Phi(t))$ 连续；对 $t in [a,b]$，
$ chi lr(\{ integral_a^t f(s) dif s : f in Phi \}) <= integral_a^t chi lr(\{ f(s) : f in Phi \}) dif s . $
右端为点态非紧性测度的 Bochner 积分，一般 Banach 空间上需带因子 $2$。]
#proof[等度连续性把各截面的有限网提升为函数族的有限网，得到逐点公式；积分不等式先对简单函数用凸包不变性，再取极限。]

单位指示函数给出 $alpha = 1$ 而 $chi = 1/2$。完备伪度量空间中，非空有界闭集的递降列若 $chi$ 趋于零，则其交非空且紧。对非空有界闭凸集 $C$ 与自映射 $f$，令 $C_0 = C$，$C_(n+1) = overline(op("conv") f(C_n))$。

#theorem[Darbo 不动点定理][设 $C$ 为实 Banach 空间的非空有界闭凸集，$f : C -> C$ 连续。若对 $C$ 的任意子集 $B$ 有 $chi(f(B)) <= k chi(B)$，其中 $0 <= k < 1$，则 $f$ 在 $C$ 中有不动点。]
#proof[由凸包不变性，$chi(C_(n+1)) = chi(f(C_n)) <= k^(n+1) chi(C_n)$，故 $chi(C_n) -> 0$。嵌套交定理给出非空紧凸的 $f$-不变集，再在紧集上应用不动点定理。]

若存在 $n_0 >= 1$、$0 <= p < 1$，使每个非空闭凸子集 $B subset C$ 满足 $chi(C_(n_0)(B)) <= p chi(B)$，亦有不动点。$k < 1$ 不可放宽：$c_0$ 闭单位球上的 Kakutani 位移是无不动点的连续 $1$-集压缩自映射。

对有界线性算子 $L$，令 $chi(L) = chi(L(overline(B)_E))$；值域完备时，$chi(L) = 0$ 当且仅当 $L$ 紧。若强连续半群 $S$ 对所有 $t >= 0$ 满足 $chi(S(t)) <= M e^(omega t)$，则称 $(omega, M)$ 为本质增长界，并令 $omega_(upright("ess"))(S)$ 为一切此类 $omega$ 的下确界；半群在某个时刻为紧算子时取 $-infinity$。

#theorem[紧扰动下的本质增长界][设 $S, T$ 为 Banach 空间上的强连续半群。若 $B$ 为紧算子，且 $T$ 的生成元是 $S$ 的生成元与 $B$ 之和，则 $omega_(upright("ess"))(T) = omega_(upright("ess"))(S)$。]
#proof[Duhamel 公式表明 $T(t) - S(t)$ 为紧算子，故二者在每个时刻的算子非紧性测度相同，本质增长界随之相同。]

== 碰撞、输运、守恒律与解耦不等式

在 $bb(R)^d$ 中考虑二体弹性碰撞。给定单位偏转方向 $omega in bb(S)^(d-1)$，碰撞后的速度为
$ v' = v - chevron.l (v - v_*) chevron.r omega, quad v_*' = v_* + chevron.l (v - v_*) chevron.r omega, $
而 $T_omega : (v, v_*) mapsto (v', v_*')$ 是 $bb(R)^d times bb(R)^d$ 上对合的线性保测变换。

#definition[碰撞算子][设碰撞核 $B(z, omega) >= 0$ 可测、关于角度可积且增长温和，角截面为 $A(z) = integral_(bb(S)^(d-1)) B(z, omega) dif omega$。Boltzmann 碰撞算子定义为
$ Q(f, f)(v) = integral_(bb(R)^d) integral_(bb(S)^(d-1)) B(v - v_*, omega) lr(( f(v') f(v_*') - f(v) f(v_*) )) dif omega dif v_*. $]

#theorem[Boltzmann H 定理][若 $f > 0$ 且碰撞积分可积，则由碰撞核与 $log f$ 的增量构成的熵产生率 $D(f)$ 非负，且
$ - integral_(bb(R)^d) Q(f, f)(v) log f(v) dif v = D(f) >= 0. $
等号成立当且仅当在 $lr(\{ B(v - v_*, omega) > 0 \})$ 上几乎处处有细致平衡 $f(v') f(v_*') = f(v) f(v_*)$。]
#proof[利用 $T_omega$ 的对合性与保测性作变量替换，并作 Darrozès–Guiraud 四重对称化，熵产生即化为 $(a - b)(log a - log b) >= 0$ 型的积分。]

特别地，Maxwell 分布 $cal(M)_(rho, u, T)(v) = rho (2 pi T)^(-d/2) exp(- norm(v - u)^2 / (2 T))$ 是碰撞算子的平衡态，而质量、动量与动能在碰撞下守恒。

线性输运方程的情形与之平行。设 $E$ 为有限维实内积空间，$mu$ 为其上的加性 Haar 测度，$rho_epsilon$ 为标准磨光子。Friedrichs 交换子
$ R_epsilon(b, u)(x) = integral_E u(y) lr(( chevron.l b(x) - b(y), nabla rho_epsilon (x - y) chevron.r + op("tr")("Db"(y)) rho_epsilon (x - y) )) dif mu(y) $
对 $b in W^(1,1)_("loc")(E)$ 与本质有界的 $u$ 在每个紧集上依 $L^1$ 收敛于零，这只需把差商的一致 $L^1$ 估计与磨光核的缩放恒等式结合起来。

#theorem[DiPerna–Lions 重整化定理][设漂移场 $b$ 及其空间弱导数 $"Db"$ 在 $(0, T) times E$ 上局部可积并满足相应的可积性界。若 $u in L^infinity((0, T) times E)$ 是 $partial_t u + chevron.l b, nabla_x u chevron.r = 0$ 的弱解，初值为 $u_0$，则对任意 $C^1$ 函数 $beta$，$beta(u)$ 也是同一输运方程的弱解，初值为 $beta(u_0)$。特别地，弱解唯一，并具有 $L^p$ 稳定性、$L^infinity$ 压缩性与极值原理。]
#proof[磨光后出现的交换子由上述引理在局部 $L^1$ 中消失，零速度与常速度两种基本情形直接验证。]

条件不可减弱：$b(x) = 2 op("sgn")(x) sqrt(abs(x))$ 虽属于 $W^(1,1)_("loc")$，其散度却无界，此时锥形指示函数 $u(t, x) = 1_(abs(x) < t^2)$ 给出零初值的非零重整化解。

#definition[Kružkov 熵解][设 $F in C^1(bb(R); bb(R)^d)$。称局部可积的 $u$ 为 $partial_t u + op("div")_x F(u) = 0$ 的熵解，若对每个 $k in bb(R)$ 与非负的 $phi in C_c^infinity$，
$ integral lr(( abs(u - k) partial_t phi + chevron.l op("sgn")(u - k) (F(u) - F(k)), nabla_x phi chevron.r )) dif x dif t >= 0, $
并且在 $t = 0$ 时取初值 $u_0$。]

#theorem[标量守恒律的适定性][对任意维数 $d >= 1$、$C^1$ 通量 $F$ 与 $u_0 in L^infinity(bb(R)^d)$，熵解存在且在每个时刻几乎处处唯一，并满足 $L^1$ 压缩
$ norm(u(t) - v(t))_(L^1) <= norm(u_0 - v_0)_(L^1), $
以及极值原理、比较原理与有限传播速度。]
#proof[存在性来自 Lax–Friedrichs 格式：格式单调、保持 $L^infinity$ 界并满足离散熵不等式，分片常值延拓具有一致的 $L^1$ 平移与时间连续模，由 Fréchet–Kolmogorov 紧性抽取子列后把离散熵不等式传至极限。唯一性与压缩性则由变量加倍与 Kato 锥估计得到。]

作为严格双曲系统的例子，通量 $F(u_0, u_1) = (-u_0, u_1)$ 的特征速度为 $-1 < 1$，其解沿特征反向传播，形如 $(x, t) mapsto (a(x + t), b(x - t))$；自相似的两波 Riemann 扇满足 Lax 熵不等式，并具有有限传播速度与 $L^1$ 稳定性。

解耦不等式始于投影估计：$n = k + 2$ 维的连续 Loomis–Whitney 不等式由 Fubini 定理与迭代 Hölder 不等式得到，Guth 的尺度归纳则给出坐标对齐管族的 $R^epsilon$ 多线性 Kakeya 不等式，并推广到抛物面法向管的 $nu$-横截族。一般框架以混合范数 $ell^q(s; L^p(mu))$ 与最优常数表述：$ell^2 L^p$ 界可由离散 Hölder 升级为 $ell^p L^p$ 界，常数在多尺度细分下次乘、在测度缩放下不变。

#theorem[弯曲超曲面的解耦不等式][设 $phi in C^3([-1,1]^m)$ 的 Hessian 在 $[-1,1]^m$ 上定号且 $abs(op("det") D^2 phi) >= K^(-1)$。对 $2 <= p <= 2(m+2)/m$ 与任意 $epsilon > 0$，把 $[-1,1]^m$ 分割为边长 $delta^(1/2)$ 的立方体 $cal(T)$，则存在只依赖于 $m, p, K, epsilon$ 的常数 $C_epsilon$，使 Fourier 支集分别落在 $phi$ 的图上厚度 $delta$ 的邻域内的 Schwartz 函数族 $lr(\{ f_c \})$ 满足
$ norm( sum_(c in cal(T)) f_c )_(L^p(bb(R)^(m+1))) <= C_epsilon lr(( sum_(c in cal(T)) norm(f_c)_(L^p)^2 ))^(1/2), $
其 $ell^p(L^p)$ 变体亦成立。]
#proof[先对标准椭圆抛物面作球膨胀与多尺度归纳，再用 Hessian 对角化、二阶 Taylor 逼近与仿射重标度把结论搬到一般的定号 Hessian 曲面；负定情形由反射得到。]

一维情形中，若 $eta in C^2([-1,1])$ 且 $c_eta <= abs(eta'') <= M$，则对 $2 <= p <= 6$ 有相应的 $ell^2(L^p(bb(R)^2))$ 解耦；其证明沿 $K$-进区间分解、抛物重标度与宽窄归纳进行，最后由 $L^2$ 与 $L^6$ 两个端点的混合范数插值得出。

离散方向上，在模 $p^(k N)$ 的剩余类群上取矩曲线延拓算子与 $ell^2 L^(k(k+1))$ 混合范数，记 $D_k(p, N)$ 为相应的解耦常数。则
$ 1 <= D_k(p, N) <= p^(N/2), $
而 $k = 1$ 时 $D_1(p, N) = 1$。双线性常数 $B_r(p, k, N; a, b)$ 满足平凡细分估计、Hölder 插值
$ B_r(a, b) <= B_(r-1)(a, b)^((k-r)/(k-r+1)) B_(k-r)(b, a)^(1/(k-r+1)) $
以及抛物重标化上界 $B_r(a, b; N) <= D_k(N-a)^(e_r/q) D_k(N-b)^((q-e_r)/q)$，其中 $e_r = r(r+1)$、$q = k(k+1)$；与低次解耦结合的同余提升和 $dif u / u^2$ 型压缩迭代给出严格指数增益，为 Vinogradov 均值定理的证明提供离散框架。

== 多线性 Kakeya、抛物面解耦与动理学输运的稳定性

设 $E$ 为有限维实内积空间，$mu$ 为其上平移不变的 Haar 测度。本节先陈述多线性 Kakeya 不等式、抛物面解耦与 Vinogradov 均值定理，再转入动理学方程的输运、色散与稳定性理论，最后讨论双曲守恒律的熵与激波。

对 $d >= 2$，记方向为 $j$、基点为 $a$、斜率为 $v$、横截半径为 $r$ 的轴向 $ell^infinity$-管为
$T_j(a, v, r) = lr(\{ x in bb(R)^d | forall k != j, abs(x_k - a_k - (x_j - a_j) v_k) <= r \})$，
并记轴平行立方体 $Q(b, S) = product_k lr([b_k, b_k + S])$。欧氏管则是直线 $a + bb(R) v$ 的半径 $r$ 邻域。

#theorem[Loomis–Whitney 与多线性 Kakeya 不等式][若 $f_j$ 是 $bb(R)^d$ 上不依赖于第 $j$ 个坐标的函数，则
$ integral_(bb(R)^d) product_(j=1)^d abs(f_j)(x) dif x <= product_(j=1)^d norm(f_j)_(L^(d-1)) $，
且常数 $1$ 是最优的。若欧氏管 $T_1, dots, T_d$ 的方向满足 $abs(op("det")(v_1, dots, v_d)) >= nu$，且各管位于半径 $r S$ 的球内，则对任意 $epsilon > 0$ 有
$ integral_(bb(R)^d) product_(j=1)^d chi_(T_j)(x) dif x <= C_(d, nu, epsilon) S^epsilon product_(j=1)^d abs(T_j)^(1/d) $.]

#proof[轴向情形由 Loomis–Whitney 不等式与对维数的归纳得到。一般情形用 Guth 的尺度归纳：把球分割成小尺度球，对每个小球应用归纳假设，再用横截性控制不同方向的管之间的交叠。损失 $S^epsilon$ 来自归纳中每一步的固定倍增。]

抛物面一侧，把频率立方体 $[-1, 1]^m$ 按尺度 $N$ 切成 $N^m$ 个网格帽，并取每个帽上方厚度 $N^(-2)$ 的竖直邻域。抛物缩放
$(v', v_(m+1)) |-> (rho v', rho chevron.l c, v' chevron.r + rho^2 v_(m+1))$
的行列式为 $rho^(m+2)$，它把粗网格帽精确映到细网格帽，故解耦不等式在缩放下不变。光滑波包、加权格点平均与帽的有界重叠性给出尺度不变的估计。

#theorem[抛物面的 $ell^2(L^p)$ 解耦][设 $m >= 1$，$2 <= p <= 2(m+2)/m$，$N >= 1$。若 Schwartz 函数族 $(f_theta)$ 的傅里叶支集位于尺度 $N$ 的各个网格帽内，则对任意 $epsilon > 0$ 与半径 $N^2$ 的球 $B$，
$ norm(sum_theta f_theta)_(L^p(B)) <= C_(m, epsilon) N^epsilon (sum_theta norm(f_theta)_(L^p(w_B))^2)^(1/2) $，
其中 $w_B$ 为球上的多项式权；结论对任意孔径 $A >= 1$ 同样成立。]

#proof[证明是 Bourgain–Guth 的宽–窄归纳。窄项用板解耦：一维情形由计数得到，更高维经 Householder 旋转化归到低维抛物面；宽项用横截帽上的多线性解耦，并通过格点平均的六步过渡在尺度 $N_k = N^(2^k)$ 上反复平方。最后对维数归纳，并利用抛物缩放的不变性把结论搬到一般尺度与孔径。]

Vinogradov 均值问题计数 $J_(s, k)(N)$，即满足
$sum_i x_i^j = sum_i y_i^j$（$1 <= j <= k$）的 $bb(N)^s times bb(N)^s$ 中的解对数。它等于 $k$ 次 Weyl 指数和在单位立方体上的 $2s$ 次矩。

#theorem[Vinogradov 均值定理][对任意 $s >= 1$、$k >= 1$ 与 $epsilon > 0$，存在常数 $C > 0$ 使
$ J_(s, k)(N) <= C N^epsilon (N^s + N^(2s - k(k+1)/2)) $
对一切 $N >= 1$ 成立。]

#proof[证明把解数表为 $p$-进嵌套有效合同法给出的界，再与矩曲线的 $p$-进解耦对接。对角贡献 $N^s$ 与主弧贡献 $N^(2s - k(k+1)/2)$ 分别给出下界，说明两支都不可省。]

在相空间 $E times V$ 上，给定速度映射 $Phi : V -> E$，自由流为 $Xi_(Phi, t)(x, v) = (x + t Phi(v), v)$，输运拉回为 $(S_(Phi, t) f_0)(x, v) = f_0(x - t Phi(v), v)$。映射 $Xi_(Phi, t)$ 以 $Xi_(Phi, -t)$ 为逆；当 $Phi$ 连续时它是同胚，可测时它是保测双射。因此 $S_(Phi, t)$ 在乘积测度 $mu_E times mu_V$ 上是任意 $p in [0, infinity]$ 的等距算子，并保持非负泛函与值域范数空间上的 Casimir 积分。若 $y |-> f_0(y, v)$ 在 $x - t Phi(v)$ 处有 Fréchet 导数，则 $g(t, x, v) = (S_(Phi, t) f_0)(x, v)$ 满足
$partial_t g + chevron.l Phi(v), nabla_x g chevron.r = 0$。

色散性由速度映射的雅可比控制。

#definition[雅可比色散][设 $Phi : E -> E$ 在可测集 $U$ 上单射且可微。若对一切 $v in U$ 有 $abs(op("det") D Phi(v)) >= kappa$，则称 $Phi$ 在 $U$ 上是 $kappa$-雅可比色散的。]

恒等映射在任意可测集上是 $1$-雅可比色散的。由强单调性
$chevron.l Phi(v_1) - Phi(v_2), v_1 - v_2 chevron.r >= lambda norm(v_1 - v_2)^2$
可推出 $norm(Phi(v_1) - Phi(v_2)) >= lambda norm(v_1 - v_2)$，在开集上并给出导数二次型的强制性。相对论速度映射 $Phi_("rel")(v) = v / sqrt(1 + norm(v)^2)$ 是 $E$ 到开单位球的双射，其导数为
$D Phi_("rel")(v)[w] = w / sqrt(1 + norm(v)^2) - chevron.l v, w chevron.r v / (1 + norm(v)^2)^(3/2)$。
它在闭球 $overline(B)(0, R)$ 上是 $((1 + R^2)^(-3/2))^(op("dim") E)$-雅可比色散的，但在整个 $E$ 上因高动量饱和而不存在一致的 $kappa$；常值速度映射同样不色散。

周期 Vlasov–Poisson 理论在 $bb(T)^d times bb(R)^d$ 上展开。记 $tilde(g)(k, eta)$ 为空间-速度混合 Fourier 变换，并定义带 Gevrey 半径 $lambda$、Sobolev 权 $mu$ 与指数 $nu$ 的 Hilbert 范数。自由流满足
$tilde(S_0(t) g)(k, eta) = tilde(g)(k, eta + t k)$，
故其密度模为 $hat(rho)_0(t, k) = tilde(g)(k, t k)$。结合 $s > d/2$ 时的 Sobolev 嵌入 $H^s(bb(R)^d) arrow.r.hook L^infinity(bb(R)^d)$，即得密度模的拉伸指数衰减，即线性 Landau 阻尼。标准 Maxwell 分布 $cal(M)(v) = (2 pi)^(-d/2) e^(-norm(v)^2/2)$ 在任意维数满足 Penrose 线性稳定条件，裕度为 $1/2$；而 $bb(R)^2$ 上光滑的双流平衡在某非负实增长率处使色散符号为零，故线性不稳定。

现在设 $b$ 为 $W_("loc")^(1,1)$ 速度场，$u$ 为有界弱解，初值为 $u_0$。对 $u$ 作空间磨光后，所得函数关于时间绝对连续，其导数由 $-chevron.l b, nabla_x u_epsilon chevron.r + R_epsilon$ 给出，其中 $R_epsilon$ 是交换子误差。

#theorem[DiPerna–Lions 重整化与稳定性][对每个 $beta in C^1(bb(R))$，$beta compose u$ 是初值 $beta compose u_0$ 的弱解。若 $u_1, u_2$ 是同一速度场下的两个有界弱解，则对 $1 <= p <= infinity$ 与几乎处处的 $t$，
$ norm(u_1(t) - u_2(t))_(L^p) <= C_t norm(u_1(0) - u_2(0))_(L^p) $，
其中 $C_t$ 只依赖于散度 $op("div") b$ 的时间可积上界。]

#proof[磨光后的原函数表示把弱解化为常微分不等式，一维 $L^1$ Grönwall 不等式给出第一步的一致 $L^1$ 界。再取对数截断把大空间区域上的误差送为零，即得无权的 $L^p$ 与 $L^infinity$ 估计。]

最后考虑一维守恒律 $partial_t u + partial_x F(u) = 0$。严格双曲性要求 $"DF"(u)$ 的特征值两两不同，Lax 二分法要求每个特征族真正非线性或线性退化。分布全变差满足差商对偶
$op("TV")(v) = sup_(h > 0) h^(-1) norm(tau_h v - v)_(L^1)$。
对分段 $C^1$ 的激波曲线 $x = gamma(t)$，弱解条件等价于 Rankine–Hugoniot 条件
$F(u_+) - F(u_-) = dot(gamma)(t) (u_+ - u_-)$，
熵不等式则给出
$q(u_+) - q(u_-) <= dot(gamma)(t)(eta(u_+) - eta(u_-))$。
标量情形下，Oleinik 弦条件与 Kružkov 熵条件彼此等价。

#example[Burgers 激波、膨胀激波与稀疏波][对通量 $F(s) = s^2/2$，左状态 $u_- = 1$、右状态 $u_+ = 0$、速度 $sigma = 1/2$ 的压缩激波是弱解并满足 Kružkov 熵条件。左状态 $u_- = 0$、右状态 $u_+ = 1$ 的同速跳跃同样是弱解，却违反熵条件；而连续的稀疏波 $u(t, x) = max(0, min(1, x/t))$ 是熵解。]

== 连续性方程的 Friedrichs 交换子与超曲面的 $ell^p(L^p)$ 解耦

设 $b$ 是时空 $(0,T) times bb(R)^d$ 上的向量场，$D b$ 是它的空间弱导数，$u$ 是标量函数，$rho_epsilon$ 是标准磨光核，并记 $b_t(x) = b(t,x)$、$u_t(x) = u(t,x)$。

#definition[Friedrichs 交换子][
对 $epsilon > 0$ 与 $x in bb(R)^d$，令
$ R_epsilon(b, D b, u)(x) = integral_(bb(R)^d) u(y) lr(( chevron.l b(x) - b(y), nabla rho_epsilon(x - y) chevron.r + op("tr")(D b(x)) rho_epsilon(x - y) )) dif y. $
]

时空 Lebesgue 测度限制到柱集 $(0,T) times K$ 上时分解为时间与空间两个测度的乘积，因此时空上的弱导数恒等式可以切成空间切片上的恒等式。

#lemma[弱导数的空间切片][
若 $b$ 与 $D b$ 在 $(0,T) times bb(R)^d$ 上局部可积，且对所有光滑紧支的时空检验函数成立空间弱导数恒等式，则对几乎处处的 $t in (0,T)$，切片 $b_t$ 在 $bb(R)^d$ 上局部可积并以 $D b_t$ 为弱导数；局部 $L^p$ 可积性同样按时间切片几乎处处成立。
]

#proof[由乘积测度的分解与 Fubini 定理，把检验函数取成时间变量紧支的乘积形式，即得切片上的弱导数恒等式；可积性则由切片 $L^q$ 半范数的可测性及其积分的有限性得到。]

#theorem[Friedrichs 交换子的消失][
设 $b in L^1((0,T); W^(1,p)_("loc")(bb(R)^d))$，$u in L^infinity((0,T); L^(p'))$，其中 $1 <= p, p' <= infinity$ 且 $1/p + 1/p' = 1$。则对任意紧集 $K subset bb(R)^d$，当 $epsilon_n = (n+1)^(-1) -> 0$ 时，
$ norm(R_(epsilon_n)(b_t, D b_t, u_t))_(L^1(K)) -> 0, quad norm(R_(epsilon_n)(b_t, D b_t, u_t))_(L^1((0,T) times K)) -> 0. $
]

#proof[先对空间变量磨光，用 Minkowski 积分不等式得到与 $epsilon$ 无关的 $L^p(K)$ 差商界；再用光滑函数逼近 $b_t$ 并在 $L^1(K)$ 中取极限，对时空范数则对时间积分。]

重整化流量 $beta(u) b$ 与散度缺陷 $op("div") b (u beta'(u) - beta(u))$ 的局部可积性由同一套切片与磨光论证给出。

下面转向超曲面的 $ell^p(L^p)$ 解耦。设 $w_(N, y)$ 是以 $y$ 为中心的 $N$ 次多项式权，$N > d$。对有限族 Schwartz 函数成立加权 $L^p$ 局部化；当各函数的频率支集经 $R^(-1)$ 增厚后重叠至多 $B$ 次时，还成立加权 $L^2$ 正交性，两者的常数只依赖于 $d$ 与 $N$。

#theorem[加权 Bernstein 估计][
设 $N > d$，$p >= 2$。存在只依赖于 $d$、$p$ 与 $N$ 的常数 $C$，使得对任意 $r_0 > 0$、$R > 0$（满足 $r_0 R >= 1$）、中心 $xi_0$、$y$ 以及频率支集含于以 $xi_0$ 为心、半径 $r_0$ 的球内的有限族 Schwartz 函数 $(f_i)$，有
$ norm(sum_i f_i)_(L^p(w_(N,y))) <= C norm(sum_i f_i)_(L^2(w_(N,y))). $
]

#proof[把频率支集按 $R^(-1)$ 增厚分解，在每一片上用加权 $L^2$ 正交性，再对指数插值；权的多项式衰减使常数不依赖于两个半径之比。]

沿方向 $n$ 的各向异性管权
$ w_(rho,n)(y,z) = (1 + rho norm((z-y) - chevron.l ((z-y), n) chevron.r n) + rho^2 abs(chevron.l ((z-y), n) chevron.r))^(-N) $
满足 Peetre 型次乘性不等式，并给出管上的加权 $L^2$ 常值性估计，其常数只依赖于 $d$、$N$ 与给定的界。离散 Loomis–Whitney 不等式与 Guth 的尺度归纳则给出 $nu$-横截管族的 $epsilon$-损失多线性 Kakeya 不等式。

对分段 Fourier 乘子成立多片 Riesz–Thorin 插值定理，介于 $(2,2)$ 型与 $(p_1,p_1)$ 型估计之间。由此得到任意维数的平坦 $ell^p(L^p)$ 解耦，并可在 $p = 2$（重叠数为 $B$）与 $p = p_1$（解耦常数为 $D_1$）之间插值：若片数为 $n$，则
$ norm(sum_c f_c)_(L^p) <= C(d) B^(1/2) max(1, D_1) n^(1/2 - 1/p) (sum_c norm(f_c)_(L^p)^p)^(1/p). $

设
$ Phi_(m,s)(x) = frac(1,2) sum_(i < s) x_i^2 - frac(1,2) sum_(i >= s) x_i^2, $
$J_(m,s)$ 是对应的对角对合。图形在 $c$ 处的单位法向量为 $(1 + norm(c)^2)^(-1/2) (-J_(m,s) c, 1)$，以它为轴的抛物缩放把解耦不等式从局部方块搬到标准图形上。$[-2,2]^m$ 中边长 $r$ 的方块装填至多含 $(6/r)^m$ 个方块，其 $B$ 倍膨胀的方块在任一点的重叠至多 $ceil(B+1)^m$ 次；若 $delta <= rho^2$，则频率支集落在竖直厚度 $A delta$ 邻域内的片，其支集含于切向板 $(C rho)^m times C rho^2$ 中。

任何对称矩阵在算子范数与行列式下界的控制下可定量地谱对角化；若它与 $J_s$ 的双线性距离小于 $1/4$，则存在可逆线性映射 $T$ 使 $T^T H T = J_s$ 且 $norm(T), norm(T^(-1)) <= 2$。

主证明在临界指数 $p = 2(m+2)/m$ 处进行。频率方块按二进尺度分层，硬球多线性泛函由平移不变的球上 $L^2$ 平均定义，格点权 $(1 + norm(q))^(-r)$（$r > d$）的可和性把它化为有限和；单步球膨胀把泛函从尺度 $M$ 提升到 $M^2$，只付出 $M^epsilon$ 型的损失，终端 Hölder 估计与逐层望远镜给出任意小的负幂损失，且前置常数与尺度无关。窄的部分由低维归纳提供：法向量行列式恰等于 $m$ 维单纯形体积，贪心选取给出“横截单纯形或落入超平面邻域”的二分；后一种情形经仿射频率切片化为低维模型，再用一维平坦解耦。

#theorem[模型二次超曲面的解耦][
设 $m >= 1$，$s$ 为任意符号，$2 <= p <= 2(m+2)/m$。则对任意 $epsilon > 0$ 与 $A >= 1$，存在只依赖于 $m$、$p$、$epsilon$、$A$ 的常数 $C$，使得对任意 $delta in (0,1]$、$[-2,2]^m$ 中任意 $sqrt(delta)$-装填的方块族 $cal(S)$ 以及支集含于 $N_(A delta)^(Phi_(m,s))$ 的 Schwartz 函数族 $(f_c)_(c in cal(S))$，
$ norm(sum_(c in cal(S)) f_c)_(L^p(bb(R)^(m+1))) <= C delta^(-epsilon) (sum_(c in cal(S)) norm(f_c)_(L^p(bb(R)^(m+1)))^p)^(1/p). $
]

#proof[对维数 $m$ 归纳：在固定尺度上用宽窄归纳，广义部分由多线性 Kakeya 不等式与球膨胀望远镜控制，窄部分由低维的超平面解耦控制；再把整个 $sqrt(delta)$ 网格分解代入，并用解耦插值从临界指数推广到 $2 <= p <= 2(m+2)/m$。]

一般曲面的情形经谱约化归入上述模型。记 $N_(A delta)^phi$ 为图形上方的竖直厚度 $A delta$ 的邻域。

#theorem[非退化 $C^3$ 超曲面的解耦][
设 $m >= 1$，$phi$ 在 $[-1,1]^m$ 上属于 $C^3$ 且 $norm(phi)_(C^3) <= M$，并设对所有 $x in [-1,1]^m$ 有 $abs(op("det") D^2 phi(x)) >= K^(-1)$。则对任意 $epsilon > 0$、$2 <= p <= 2(m+2)/m$ 与 $A >= 1$，存在只依赖于这些参数的常数 $C$，使得对任意 $delta in (0,1]$、任意 $sqrt(delta)$-装填 $cal(S)$ 及支集含于 $N_(A delta)^phi$ 的 Schwartz 函数族，
$ norm(sum_(c in cal(S)) f_c)_(L^p(bb(R)^(m+1))) <= C delta^(-epsilon) (sum_(c in cal(S)) norm(f_c)_(L^p(bb(R)^(m+1)))^p)^(1/p). $
]

#proof[Hessian 的 Lipschitz 连续性与二阶 Taylor 余项估计把 $phi$ 在每个锚点处化为与模型二次相位双线性距离很小的二次型，谱对角化与抛物缩放给出三次缺陷任意小的归一化 $C^3$ 相位；Pramanik–Seeger 尺度归纳再把这一缺陷调到模型二次情形。]

== 非线性抛物方程的正则性与延拓

设 $E$ 为有限维欧氏空间，$K_t$ 为其上的热核。对 $lambda > 0$ 与方向 $v, w in E$，因果热预解核在 $t > 0$ 时等于 $e^(- lambda t) K_t(x)$，在 $t <= 0$ 时为零；它的空间梯度核与二阶核由 $D K_t(x) v$ 与 $D^2 K_t(x)(v, w)$ 乘以同一时间因子得到，时间截断核则把条件 $t > 0$ 换成 $t > epsilon$。这些核都可测，并且它们及其梯度核、二阶核满足显式的 $L^1$ 界，常数只依赖于 $lambda$、$epsilon$ 与空间维数。

#definition[抛物度量与抛物柱体][
在时空 $bb(R)^n times bb(R)$ 上取抛物距离
$ d_P ((x, t), (y, s)) = op("max") (norm(x - y)_infinity, sqrt(abs(t - s) / 2)) $，
并以它定义抛物 $alpha$-Hölder 连续性。级为 $k$、指标为 $(m, j)$ 的抛物二进箱是
$ product_i [m_i 2^k, (m_i + 1) 2^k) times [j 4^k, (j + 1) 4^k) $。
向后抛物柱体为 $B(0, r) times [- r^2, 0]$，其半空间版本再与 $lr(\{ x | x_(n-1) >= 0 \})$ 相交。
]

以二进箱为基本单元可作抛物 Calderón–Zygmund 分解：在高度 $h$ 处取所有使 $f$ 的平均值超过 $h$ 的极大二进箱，在每个箱上以 $f$ 减去箱内平均值作为坏部，其余部分为好处。分解给出弱型 $(1, 1)$ 估计，并由此得到 $1 < p < infinity$ 时的强型 $(p, p)$ 估计。记上述二阶核为 $K_(v, w, lambda)$，则它关于 $lambda$ 一致地满足抛物 Hörmander 条件，并在远离原点处有逐点衰减界。

#theorem[热预解二阶乘子的 $L^p$ 估计][
设 $1 < p < infinity$。以 $K_(v, w, lambda)$ 为核的卷积算子，即 $partial_v partial_w (partial_t + lambda - Delta)^(-1)$，在 $L^p (bb(R)^N times bb(R))$ 上有界，其算子范数关于 $lambda > 0$ 一致有界。零阶与一阶空间导数分别给出 $lambda^(-1)$ 与 $lambda^(-1/2)$ 尺度的界。
]
#proof[
把算子表示为时空 $L^2$ Fourier 乘子，再用时间反射下的伴随对偶性化归到上述二阶核；一致的 Hörmander 条件与抛物 Calderón–Zygmund 分解给出弱型 $(1, 1)$ 估计，插值与对偶即得所需结论。
]

线性理论从常系数情形出发。半空间上先对常系数矩阵作对称化与保持边界的线性剪切使其块对角化，再用奇延拓把半空间估计化为整空间估计；变系数情形借助半空间边界校正函数与 Seeley 延拓算子把边界数据化为零边值。Seeley 延拓算子由 Lagrange 插值构造的矩序列给出，它把紧支光滑函数光滑地延拓过边界，并保持上半空间上的值不变。

#theorem[线性抛物 Schauder 估计][
设 $a^(i j)$ 一致抛物，$a^(i j)$、$b^i$、$c$ 与 $f$ 均属于抛物 $C^(0, alpha)$。若 $u$ 是
$ partial_t u - sum_(i, j) a^(i j) partial_i partial_j u - sum_i b^i partial_i u - c u = f $
在 $Q_(3/4)$ 内的光滑解，则 $u$ 在 $Q_(1/2)$ 上的抛物 $C^(2, alpha)$ 范数由 $u$ 在 $Q_(3/4)$ 上的 $C^0$ 范数与 $norm(f)_(C^(0, alpha))$ 控制。相应的半空间版本对在 $lr(\{ x_(n-1) = 0 \})$ 上为零的解成立，一般半径由抛物伸缩与平移得到。
]
#proof[
常系数块对角算子的奇延拓给出半空间估计，再由冻结系数、边界校正与 Seeley 延拓过渡到变系数情形；内部估计先在单位柱体上建立，然后缩放。
]

几何准备包含三部分。光滑有界区域的每个边界点都有内切球与局部 Fermi 法向图卡，可把区域局部展平为上半空间；整体上存在有限 Fermi 图册，其法向不变的单位分解在闭包上逐点求和为一。

#lemma[高斯障碍与正向正性传播][
设算子 $L_A = partial_t - sum_(i, j) a^(i j) partial_i partial_j - sum_i b^i partial_i$ 一致抛物，常数为 $(lambda, Lambda)$。取 $beta = 1 / (4 lambda)$ 与 $alpha = n Lambda / (2 lambda)$，则
$ g(x, t) = (t - t_s)^(- alpha) e^(- beta norm(x - c)^2 / (t - t_s)) $
在 $t > t_s$ 上满足 $L_A g <= 0$。若 $u$ 在 $B(c, R) times [t_1, t_2]$ 上非负、$L_A u >= - f_0$，且在 $t = t_1$ 时 $u >= s_0$，则 $u$ 在 $B(c, R / 2) times [t_1, t_2]$ 上有由 $s_0$ 与 $f_0$ 给出的正下界。
]
#proof[
直接计算 $L_A g$ 并用一致抛物性估计二次型。反复沿连接两球心的线段应用半径扩张步，即得正性沿凸区域内的线段传播。
]

边界正则性的另一条线索是 Krylov 边界 Harnack 不等式：在平坦半柱体上，对在 $y_n = 0$ 处为零的解作抛物伸缩并迭代，可得法向斜率 $q$ 是 Hölder 连续的，且 $abs(u(y, s) - q(z_0) y_n) <= C_1 d_P((y, s), z_0)^(beta_1) y_n$。无界柱体上的弱比较原理与带权 $C^0$ 估计给出柱状区域线性初边值问题的唯一性。

在光滑有界连通区域上，Neumann Laplace 算子有 $L^2$ 谱分解，相应的热核 $p(t, x, y) = sum_i e^(- lambda_i t) phi_i(x) phi_i(y)$ 对 $t > 0$ 关于 $(t, x, y)$ 光滑，并满足热方程、齐次 Neumann 边值、质量守恒与 Chapman–Kolmogorov 恒等式。

拟线性部分把上述线性工具组织成高阶 bootstrap。抛物 Hölder 代数对四则运算封闭，复合函数 $Phi(x, u, D u)$ 的各阶导数有统一估计；相容性条件给出在 $t = 0$ 处与初值相容的形式时间 Taylor 多项式及其光滑延拓。半空间上的 bootstrap 对法向导数个数作内层归纳，利用切向与时间导数在边界上为零这一事实。

#theorem[整体正则性与最大延拓][
设 $Q subset bb(R)^n$ 为光滑有界区域，$u$ 是拟线性抛物方程
$ partial_t u = sum_(i, j) a_(i j)(x, u, D u) D^2_(i j) u + b(x, u, D u) $
在 $overline(Q) times [0, T_max)$ 上满足相容初边值条件的光滑解。则存在只依赖于 $n$、抛物常数与系数界的 $beta in (0, 1)$，使 $u$ 的抛物 $C^(2, beta)$ 范数与任意阶空间导数的界在 $overline(Q) times [0, T]$ 上关于 $T < T_max$ 一致。若这些先验界在每个有限时域上都成立，则解可延拓到 $overline(Q) times [0, infinity)$。对 Hessian 凸的方程、标量迹方程以及时间线性的 Dirichlet 数据有相应的变体。
]
#proof[
在边界附近用局部展平图卡、Seeley 延拓与半空间 bootstrap 得到边界带状邻域上的一致估计，在内部用正时间处的抛物 Schauder 估计与各阶导数估计；由紧性与有限覆盖把局部估计拼成闭包上的整体估计。最大延拓则由短时存在性与上述先验界的延拓判据得到。
]

== 非线性抛物方程的正则性：局部化、障碍与梯度估计

时空点 $z=(x,t)$ 之间的距离须与抛物缩放相容。

#definition[抛物距离与抛物 Hölder 类][设 $z_i=(x_i,t_i)$，定义抛物距离 $d_p(z_1,z_2)=norm(x_1-x_2)+sqrt(abs(t_1-t_2))$。设 $0<beta<1$。称 $u$ 在时空子集 $S$ 上属于抛物 $C^{2,beta}$ 类并以 $C_2$ 为界，如果在每点 $z in S$ 处 $u$ 关于空间变量二阶可微、关于时间可微，且 $u$、$nabla u$、$D^2u$、$partial_t u$ 的绝对值及其关于 $d_p$ 的 Hölder 商均不超过 $C_2$。]

这类函数在 $S$ 的每一点处是联合 $C^1$ 的；常值函数（当界小于其绝对值时）与时间的有理数示性函数不属于该类。

称 $Omega subset bb(R)^n$ 为光滑有界区域，如果它开、有界，并且每个边界点都有邻域，其上存在光滑函数 $phi$，使 $Omega$ 局部位于 $lr(\{phi>0\})$ 一侧而 $nabla phi$ 在边界上不为零；开球、有界开区间以及闭包不交的两个区域的并都是例子。由隐函数定理，边界上每点都有内单位法向，由 $phi$ 的负梯度单位化给出，且在 $C^1$ 图卡上唯一。

#theorem[光滑区域上的 Green 恒等式][设 $Omega subset bb(R)^n$ 为光滑有界区域，$n>=2$。存在 $overline(Omega)$ 的开邻域上的 $C^2$ 函数 $rho$，使得 $rho>0$ 于 $Omega$，$rho=0$ 且 $norm(nabla rho)=1$ 于 $partial Omega$；于是 $nu=nabla rho$ 是内单位法向，边界面积测度有限，且在每个以边界点为心的开球上取正测度。对光滑向量场成立高斯–格林散度定理，对 $u in C^2(bb(R)^n)$、$v in C^1(bb(R)^n)$ 成立
$ integral_Omega (Delta u) v dif x = - integral_Omega chevron.l nabla u, nabla v chevron.r dif x - integral_(partial Omega) v chevron.l nabla u, nu chevron.r dif sigma $,
且边界项在 $chevron.l nabla u,nu chevron.r=0$ 时消失；反过来，若对所有紧支光滑试验函数 $v$ 恒有 $integral_Omega (Delta u) v dif x = - integral_Omega chevron.l nabla u, nabla v chevron.r dif x$，则 $chevron.l nabla u,nu chevron.r=0$ 于边界。]

#proof[局部定义函数给出边界图卡，单位分解把法向场粘成整体的 $rho$；散度定理在图卡坐标下把内部积分化为边界积分，弱形式的恒等式则借助以边界点为心的小球上的正测度把边界项逐点读出。]

同一套图卡把 $Omega$ 变成常数为 $1$ 的 Lipschitz 区域，给出有界线性延拓、次临界 Sobolev 嵌入与到边界上的有界迹算子；迹为零恰好刻画 $W_0^(1,2)(Omega)$，并由此得到 $H^1$ 版的 Green 恒等式、分部积分与 $epsilon$-迹不等式
$ integral_(partial Omega) ("Tr" u)^2 dif sigma <= epsilon integral_Omega norm(nabla u)^2 dif x + C integral_Omega u^2 dif x $。
跨超平面的 $C^K$ 粘合与半空间上的 Seeley 反射则给出保持各阶导数界的整体延拓。

#theorem[抛物弱 Harnack 不等式][设 $u>=0$ 是凸时空区域 $Omega times [-1,0]$ 上方程 $partial_t u - sum_(i,j) a_(i j) D^2_(i j) u >= -f_0$ 的 $C^2$ 上解，其中 $lambda norm(xi)^2 <= sum_(i,j) a_(i j) xi_i xi_j <= Lambda norm(xi)^2$。存在只依赖 $n$、$lambda$、$Lambda$ 的常数 $epsilon>0$ 与 $mu in (0,1)$，使得当 $f_0<=epsilon$，且 $u>=1$ 在较早时刻球柱 $B(c,rho) times (-1,-1/2)$ 中一个测度至少为 $mu$ 的子集上成立时，$u$ 在较晚时刻的闭柱上有一致正下界；单位柱与平坦半球的情形由缩放与坐标限制得到。]

#proof[先证点到测度引理：抛物仿射缩放把体积乘以 $r^(n+2)$，用光滑截断的高斯型障碍把抛物 ABP 估计应用于截断后的上解，把一点处的正性换成正测度集上的正性。再作测度增长：二进抛物方块按层堆叠，一维堆叠引理表明把每个半开区间向左延长其长度的 $gamma$ 倍后并集的测度至多乘以一个只依赖 $gamma$ 的因子，再配合墨迹引理迭代。]

#theorem[半线性热方程的自举正则性][设 $0<alpha<1$，$F:bb(R) -> bb(R)$ 为 $C^1$ 且 $F'$ 局部 $alpha$-Hölder，$u$ 是 $partial_t u = Delta u + F(u)$ 在 $(0,T) times bb(R)^N$ 上的经典解。若 $abs(u)<=M$ 于 $[t_a/2,t_b] times bb(R)^N$，其中 $0<t_a<=t_b<T$，则存在只依赖 $N$、$alpha$、$M$ 及 $F$ 在 $[-M,M]$ 上的界的常数 $B$，使 $u$、$nabla u$、$D^2u$、$partial_t u$ 及其抛物 Hölder 商在 $[t_a,t_b] times bb(R)^N$ 上都不超过 $B$。特别地，每个正时刻的空间切片是 $C^3$ 的，且 $partial_t nabla u = nabla partial_t u$。]

#proof[把解在 $t_1>0$ 处切开并写成精确的 Duhamel 表示，初值取切片 $u(t_1)$，右端取 $F(u)$；对热核求导后在较早的切片上取上确界，反复用 Young 不等式与迭代引理吸收低阶项。]

光滑的 $C^2$ 反应项与符号次二次幂 $s |-> s abs(s)^alpha$ 满足上述条件；同一框架还给出有界连续初值的短时经典解的存在性与闭子柱上的唯一性。

#theorem[拟线性抛物方程的梯度 Hölder 估计][设 $a_(i j)(x,u,nabla u)$ 与 $b(x,u,nabla u)$ 光滑，$a_(i j)$ 一致抛物，$F$ 有界，$u$ 是单位柱 $B_1 times [-1,0]$ 上方程 $partial_t u = sum_(i,j) a_(i j)(x,u,nabla u) D^2_(i j) u + b(x,u,nabla u) + F(x,t)$ 的光滑解。若 $u$、$nabla u$ 与 $F$ 有先验界，则存在只依赖 $n$、一致抛物常数与这些界的 $gamma in (0,1)$，使 $nabla_x u$ 满足抛物 $C^(0,gamma)$ 估计。]

#proof[对梯度作指数变换 $v = 1 - exp(K_0 (norm(nabla u - c)^2 - M_c))$；按 $a_(i j)$ 的正定性配方，可取定只依赖一致抛物常数与系数界的 $K_0$ 使 $v$ 满足上解型不等式。弱 Harnack 不等式于是给出斜率的测度控制，再经内部缩放与一维插值换成逐点 Hölder 界；论证不需要小振幅假设或有限 $epsilon$-网。]

#corollary[高阶估计与边界情形][在上述假设下，若 $0<r_1$ 且 $4r_1<r_2$，则解在半径 $r_1$ 的柱上有一致抛物 $C^(2,beta)$ 估计；对微分后的线性抛物方程迭代，可得任意阶时空导数在内部柱上的一致界。若解在半空间平坦边界 $lr(\{y_n=0\})$ 上连续且为零，则 $nabla_x u$ 直到边界满足抛物 $C^(0,beta)$ 估计；对光滑有界区域，先用边界展平化到半空间，再把各阶界搬回原坐标。]

#proof[冻结系数后应用一般半径的线性抛物 Schauder 估计；边界情形先由边界 Harnack 斜率估计控制法向斜率，再与内部估计拼接。]

上述步骤依赖共同的局部化工具：球与半球上的 $1$-Lipschitz 径向收缩、局部抛物插值不等式、抛物磨光核，以及保持范数可加的时间粘合。

== 柱面算子与抛物型完全非线性方程的内正则性

设 $n > 0$，把 $bb(R)^n$ 分解为截面与轴向的乘积 $bb(R)^(n-1) times bb(R)$。对截面区域 $Omega subset bb(R)^(n-1)$，记 $D(Omega)$ 为以 $Omega$ 为截面、沿轴向无限延伸的柱体，$Gamma(Omega)$ 为其侧边界，$D_I(Omega)$ 为轴向坐标落在 $I subset bb(R)$ 内的截段。截面向量 $nu'$ 可提升为轴向分量为零的向量 $tilde(nu)$；若 $nu'$ 是 $Omega$ 在 $y_0 in partial Omega$ 处的内单位法向量，则 $tilde(nu)$ 是 $D(Omega)$ 在每个 $(y_0, s)$ 处的内单位法向量。开性与连通性从截面和轴向区间遗传给柱体，$D(Omega)$ 的拓扑边界恰为 $Gamma(Omega)$，其闭包是 $overline(Omega)$ 的柱面逆像。

#definition[柱面漂移算子与整柱解][设 $k$ 为 $bb(R)^n$ 上的向量场，$f : bb(R) -> bb(R)$，令 $L_k w = -Delta w + chevron.l k(x), nabla w chevron.r$。称 $u(t, x)$ 是方程 $partial_t u + L_k u = f(u)$ 在 $bb(R) times D(Omega)$ 上的古典整柱解，若它在 $bb(R) times overline(D(Omega))$ 上连续，关于 $t$ 可微、关于 $x$ 二阶连续可微，并在 $Gamma(Omega)$ 上满足齐次 Neumann 条件 $chevron.l nabla u, tilde(nu) chevron.r = 0$。]

设 $f in C^2([0, 1])$ 满足 $f(0) = f(1) = 0$，存在 $theta in (0, 1)$ 使 $f$ 在 $(0, theta)$ 上为负、在 $(theta, 1)$ 上为正，且两端导数为负，则称 $(f, theta)$ 为侵入型双稳非线性。若 $c > 0$ 且 $phi$ 满足 $phi''(z) - c phi'(z) + f(phi(z)) = 0$、$0 < phi < 1$、$phi' > 0$，则称 $(phi, c)$ 为正向侵入行波。由此可定义解在 $t -> -infinity$ 时从该波均匀辐射、在 $t -> +infinity$ 时以相移 $beta$ 均匀收敛，以及被两个平移波夹住的陷获条件；正向渐近相移由极限唯一确定。

#proposition[平面柱面波与轴向障碍][若漂移场 $k$ 在 $D(Omega)$ 上的轴向分量为零，则平面提升 $u(t, x) = phi(x_1 + c t)$ 是整柱解，它在 $t -> -infinity$ 时从 $(phi, c)$ 辐射，在 $t -> +infinity$ 时以零相移收敛。一维的 Fife–McLeod 上下障碍 $phi(x_1 + xi t) - q(t)$ 经同一提升给出柱面上的下解与上解；把轴向坐标不超过 $a$ 的定常解在右侧用 $1$ 延拓，得到 $a$-界面的容许定常上解，它在 $t -> -infinity$ 时渐近地控制任意正向侵入行波。]

下面转向抛物型完全非线性方程 $partial_t u = F(x, t, u, nabla u, D^2 u)$ 的内正则性。设 $0 < lambda_0 <= Lambda_0$，并称 $F$ 一致抛物，若对每个对称半正定矩阵 $N$ 有 $lambda_0 op("tr")(N) <= F(x, t, z, p, R + N) - F(x, t, z, p, R) <= Lambda_0 op("tr")(N)$。

#theorem[秩一锥分解][给定 $0 < lambda_1 <= Lambda_1$，存在有限个单位向量 $gamma_1, dots, gamma_N$ 及正数 $0 < delta_1 <= delta_2$，使得每个满足 $lambda_1 norm(xi)^2 <= chevron.l A xi, xi chevron.r <= Lambda_1 norm(xi)^2$ 的对称矩阵 $A$ 都可表示为秩一矩阵 $gamma_k gamma_k^T$ 的正系数组合，系数由 $A$ 的元素经一个与 $A$ 无关的线性映射给出，并带有由 $delta_1, delta_2$ 给出的一致定量控制。]

最大原理一侧的关键是抛物型 Aleksandrov–Bakelman–Pucci–Krylov–Tso 估计：设 $v$ 在 $overline(B)(x_0, R) times [t_1, t_2]$ 的邻域上二阶连续可微，在抛物边界上非正，在内部某点取正值，且漂移项的范数不超过阈值 $min(1/2, lambda_0/2)$，则 $sup v$ 被抛物型上接触集上方程右端的 $L^(n+1)$ 范数控制，常数只依赖 $n, lambda_0, Lambda_0$；上接触集由存在空间仿射函数在先前时刻从上方接触 $v$ 的点组成，且可测。取高斯型障碍 $h(x, t) = (t + tau_0)^(-p) exp(-q norm(x)^2/(t + tau_0))$，并作抛物型仿射重标 $(y, s) mapsto (x_0 + r y, a + r^2 s)$（其 Jacobi 行列式为 $r^(n+2)$），即可把上述原理化为单位柱上的测度估计：存在只依赖 $n, lambda_0, Lambda_0$ 的 $M > 1$ 与 $c_"vol" > 0$，只要解在某内点超过 $M$，其下方柱体中集合 $\{u <= 0\}$ 的测度就至少为 $c_"vol"$。

#theorem[抛物型弱 Harnack 不等式][设 $n >= 1$，$0 < lambda_0 <= Lambda_0$。存在 $p_0 in (0, 1/2]$ 与 $C_"wh" > 0$，只依赖 $n, lambda_0, Lambda_0$，使对任意 $r > 0$ 及向后抛物柱 $overline(B)(x_c, 10 sqrt(n) r) times [t_c - 8 h_0 r^2, t_c]$ 上的非负古典解 $u$，有
$ (integral.double_Phi u^(p_0) dif x dif t)^(1/p_0) <= C_"wh" inf_(overline(B)(x_c, r/4) times [t_c - 4 h_0 r^2, t_c]) u, $
其中 $Phi$ 是该柱内由抛物重标得到的下方平均柱，$h_0 = 8 n T_0$，$T_0 = 1/(8 n Lambda_0 + 4)$。]

#proof[把单位柱测度估计逐层地施加在抛物型二进盒上；盒的边长为 $2^k$、时间步长为 $h_0 4^k$，由嵌套性、互不相交性与极大元性质，每个与例外集交密度超过 $1 - mu$ 的盒子都把其时间平移父盒并入被控制的集合。再用墨迹覆盖引理把这些盒子的体积和控制在例外集体积的常数倍以内，即得平均柱上的积分下界。]

在二阶导数一侧，取 $N + 1$ 个 Evans–Krylov 函数：$-partial_t u$ 以及沿上述方向向量的二阶导数 $chevron.l D^2 u gamma_k, gamma_k chevron.r$。借助 2-jet 集的紧性及其定量加厚、矩阵对称化、关于 Hessian 的凹性，以及把方程对 $x$ 与 $t$ 求导后得到的线性化抛物不等式，可以证明这组函数在向后抛物柱上的局部振幅按固定比例 $theta in (0, 1)$ 收缩。

#theorem[Evans–Krylov 内正则性][设 $K subset U$ 紧，$Omega_"jet"$ 为开 2-jet 区域且其对称矩阵纤维为凸集，$F$ 在其上光滑、关于 Hessian 凹并一致抛物，$K_"jet" subset Omega_"jet"$ 紧。若光滑解的 2-jet 落在 $K_"jet"$ 中且满足一致的 $C^(2,1)$ 界，则存在 $beta in (0, 1)$，使 $u$ 在 $K times [t_0 + epsilon, T]$ 上有一致的抛物型 $C^(2,beta)$ 界，并进而有各阶时空导数的一致界；初值时刻 $t = 0$ 的情形同样成立。]

#proof[由局部振幅收缩的迭代得到 $C^(2,beta)$ 界，再以它为起点作抛物型 Schauder 自举，得到各阶导数的界。初值时刻的情形先用半空间的光滑延拓算子把解延拓到 $t < 0$，并在 $\{t = 0\}$ 上按各阶 jet 拼接；光滑演化方程保证该拼接是唯一的，于是正时刻的估计可以一致地搬到初值时刻。]

#corollary[无凹性的标量迹情形][若 $F$ 具有标量迹结构，即 $F(x, t, z, p, R) = Phi(x, t, z, p, sum_(i j) a_(i j)(x, p) R_(i j))$，其中系数光滑且对称，则无需任何 Hessian 凹性或凸性假设，上述 $C^(2,beta)$ 界与各阶导数界仍然成立：先用弱 Harnack 不等式得到 $partial_t u$ 的 $C^(0,beta_1)$ 估计，再把它反解为一致椭圆的标量方程。]

== 全非线性抛物方程：Pucci 极值算子、混合范数极大正则性与内部有界性

设 $N >= 1$，记 $bb(S)^N$ 为 $N$ 阶实对称矩阵空间，并赋 Loewner 序：$A <= B$ 当且仅当 $B - A$ 半正定。对任意方阵 $M$，以 $M^"s" = (M + M^T)/2$ 记其对称部分。

#definition[Pucci 可容许系数集与极值算子][固定 $0 < lambda <= Lambda$。可容许系数集定义为
$ cal(A)_(lambda, Lambda) = lr(\{ A in bb(S)^N | lambda 1 <= A <= Lambda 1 \}) $，
其中 $1$ 为单位矩阵。该集合非空：凡 $lambda <= c <= Lambda$，各向同性矩阵 $c 1$ 均属于其中。设 $mu_1, dots, mu_N$ 为 $M^"s"$ 的特征值，定义极大与极小算子
$ cal(M)^+_(lambda, Lambda)(M) = sum_(i=1)^N lr(( Lambda max(mu_i, 0) + lambda min(mu_i, 0) )) $，
$ cal(M)^-_(lambda, Lambda)(M) = sum_(i=1)^N lr(( lambda max(mu_i, 0) + Lambda min(mu_i, 0) )) $。
]

#theorem[极值算子的变分刻画][对任意方阵 $M$，
$ cal(M)^+_(lambda, Lambda)(M) = max_(A in cal(A)_(lambda, Lambda)) op("tr")(A M) $，
$ cal(M)^-_(lambda, Lambda)(M) = min_(A in cal(A)_(lambda, Lambda)) op("tr")(A M) $。
]

#proof[由 $M^"s"$ 的谱分解，$op("tr")(A M)$ 只依赖 $A$ 在各特征方向上的对角元，而这些对角元的可行范围恰为 $lr([lambda, Lambda])$；逐方向取端点即得上、下界，且两端均由对角矩阵达到。]

由此得到 $cal(M)^- (M) = - cal(M)^+(-M)$，以及 $cal(M)^+$ 的次可加性、正齐次性与关于对称部分的 Loewner 单调性；各向同性情形退化为 $cal(M)^+_(lambda, lambda)(M) = lambda op("tr")(M)$，相应的差值不等式及其变体也由变分刻画直接得到。

#definition[退化椭圆性与抛物粘性解][设 $Q subset bb(R) times bb(R)^N$，$F = F(t, x, r, p, M)$ 为二阶算子。若对对称矩阵 $M <= N$ 恒有 $F(t, x, r, p, M) <= F(t, x, r, p, N)$，则称 $F$ 在 $Q$ 上退化椭圆；若 $0 < lambda <= Lambda$ 且
$ cal(M)^-_(lambda, Lambda)(M - N) <= F(t, x, r, p, M) - F(t, x, r, p, N) <= cal(M)^+_(lambda, Lambda)(M - N) $，
则称 $F$ 在 $Q$ 上 $(lambda, Lambda)$-一致椭圆。设 $u$ 在 $I times Omega$ 上连续。若对每个在 $(t_0, x_0)$ 处从上方抛物地接触 $u$ 的测试函数 $phi$，都有
$ partial_t phi(t_0, x_0) - F(t_0, x_0, u, nabla_x phi, D^2_x phi) <= 0 $，
则称 $u$ 为粘性下解；从下方接触时的不等式反向，给出粘性上解；二者兼得者称为粘性解。
]

一致椭圆蕴含退化椭圆，而纯极大 Pucci 算子是一致椭圆的典型例子。在退化椭圆假设下，对时间可微、空间二阶连续可微的函数，经典下解与粘性下解等价，经典解与粘性解等价。

#theorem[全非线性抛物比较原理][设 $K subset bb(R)^N$ 紧，$F$ 在 $(0, T) times K$ 的内部上退化椭圆，并在零阶变量上满足单侧 Lipschitz 条件。设 $u, v$ 是相应初边值问题的粘性解，且在抛物边界
$ lr(\{0\} times K) union (lr([0, T]) times partial K) $
上 $u <= v$。则对一切 $t in lr([0, T])$ 与 $x in K$ 有 $u(t, x) <= v(t, x)$；特别地，初边值问题的解唯一。
]

#proof[令 $w = u - v$。由退化椭圆性得到 $w$ 所满足的定量抛物边界超量估计，对 $e^{-gamma t} w$ 的正部作截断并在抛物边界上取极大值，即推出 $w <= 0$。唯一性由对 $u - v$ 与 $v - u$ 分别应用上述结论得到。]

转向线性理论。设 $lambda > 0$，记 $G_lambda = (partial_t + lambda - Delta)^-1$ 为因果热预解式，并简记混合范数空间 $L^m_t L^r_x = L^m(bb(R); L^r(bb(R)^N))$。

#theorem[热预解式的混合范数极大正则性][设 $1 < r < infinity$，$1 < m < infinity$，$g$ 为时空上紧支的连续函数，$u = G_lambda star g$。则存在与 $lambda$ 无关的常数 $C$，使
$ norm(partial_t u)_(L^m_t L^r_x) + norm(D^2_x u)_(L^m_t L^r_x) + lambda norm(u)_(L^m_t L^r_x) <= C norm(g)_(L^m_t L^r_x) $。
]

#proof[预解式空间 Hessian 的核是取值于 $L^r$ 上卷积算子的时间核。由向量值 Calderón–Zygmund 定理与该核的 Hörmander 条件，先得 $1 < m <= r$ 时的估计；再用时间反转 $(x, t) mapsto (x, -t)$ 及对偶论证延拓到全部 $1 < r, m < infinity$。零阶项由切片 Young 卷积估计给出，而预解式的逐点左逆恒等式则由热核的经典性质得到。]

借助光滑时空截断，上述估计可局部化到内部柱体 $B_(2 R) times lr([s_0, s_0 + 1])$，且界对中心时刻 $s_0$ 一致；低阶项 $w$ 与 $nabla_y w$ 的控制不可省去，这由热多项式反例说明。

最后考虑内部正则性。设 $v$ 在柱体 $(0, infinity) times B_R$ 上经典地满足 $partial_t v - Delta v + chevron.l b, nabla v chevron.r = H$。

#theorem[内部抛物 De Giorgi 有界性][设 $v$ 为上述方程的经典解，漂移满足 $norm(b)_(L^infinity) <= mu_1$，源项 $H$ 满足线性增长条件，且 $v$ 在某个单位时间层上的 $L^2$ 范数不超过 $mu_3$。则对任意内部柱体 $K$ 存在仅依赖于 $N$、$R$ 及 $mu_1, mu_2, mu_3$ 的常数 $C$，使 $norm(v)_(L^infinity(K)) <= C$。时间平移后的方程具有与初始时刻无关的同一界。
]

#proof[对正部 $(v - k)_+$ 用光滑截断局部化，得到带漂移项的抛物 Caccioppoli 能量估计；再用抛物 Sobolev 嵌入与各向异性 Hölder–Sobolev 配对估计，把能量界转成截断测度的非线性递推，迭代后令层 $k$ 趋于无穷即得一致上界。负部由对 $-v$ 的同样论证得到。]

条件中的时间层 $L^2$ 界不可省去：常数解 $v equiv K$ 满足方程，却使任何与 $K$ 无关的内部界失效。

== 多孔介质自相似解与抛物型 Neumann 问题

设 $E$ 为有限维实内积空间，$n = op("dim") E$。多孔介质方程 $partial_t u = Delta(u^m)$（$m > 1$）的基本解由自相似构造给出，其自由边界的位置与质量衰减速率由三个标度指数决定。

#definition[多孔介质标度指数与 Barenblatt–Pattle 解][
  记 $alpha_(n,m) = frac(n, n(m-1)+2)$，$beta_(n,m) = frac(1, n(m-1)+2)$，$kappa_(n,m) = frac(m-1, 2m(n(m-1)+2))$。对 $A > 0$ 与 $t > 0$，令界面半径 $R_(n,m,A)(t) = sqrt(frac(A, kappa_(n,m))) t^(beta_(n,m))$，并定义
  $ B_(m,A)(t,x) = t^(-alpha_(n,m)) op("max")(A - kappa_(n,m) norm(x)^2 t^(-2 beta_(n,m)), 0), quad v_(m,A)(t,x) = frac(m, m-1) B_(m,A)(t,x)^(m-1), $
  二者分别称为 Barenblatt–Pattle 基本解与相应的 Darcy 压力。
]

当 $m > 1$ 时 $alpha_(n,m)$ 与 $beta_(n,m)$ 均为正，并满足 $alpha_(n,m) = n beta_(n,m)$ 与 $(m-1) alpha_(n,m) + 2 beta_(n,m) = 1$；在分母退化为零的临界情形，这些量按约定取零。

#theorem[有限传播、自相似标度与精确方程][
  设 $m > 1$，$A > 0$，$t > 0$。则 $B_(m,A)(t,x) > 0$ 当且仅当 $norm(x) < R_(n,m,A)(t)$，故正性集恰为开球 $lr(\{ x | norm(x) < R_(n,m,A)(t) \})$，且空间切片 $x tack.r B_(m,A)(t,x)$ 连续。对任意 $lambda > 0$ 有
  $ B_(m,A)(lambda t, lambda^(beta_(n,m)) x) = lambda^(-alpha_(n,m)) B_(m,A)(t,x). $
  在正性锥内，$B_(m,A)$ 关于 $t$ 可微、非线性通量 $y tack.r B_(m,A)(t,y)^m$ 在 $x$ 附近光滑，并且
  $ partial_t B_(m,A)(t,x) = Delta_x (B_(m,A)(t,x)^m), quad Delta v_(m,A)(t,x) = - frac(alpha_(n,m), t). $
]

压力的空间切片总是整体 Lipschitz 连续的；当 $m >= 2$ 时基本解的空间切片整体 $frac(1, m-1)$-Hölder 连续，而当 $m > 2$ 时它在自由边界球面的每一点都不可微，说明这一指数已无法改进。切片具有紧支集，故关于 $E$ 上任意加性 Haar 测度可积，且质量精确守恒：$integral_E B_(m,A)(t,x) dif x = integral_E B_(m,A)(1,x) dif x > 0$。

转向齐次 Neumann 边值问题。设 $Omega subset.eq bb(R)^N$ 为开集，$T > 0$，$1 <= p < infinity$。

#definition[抛物柱面上的弱导数、弱 Laplace 算子与初值迹][
  柱面 $Omega times (0,T)$ 上取乘积 Lebesgue 测度 $mu_Q$，当 $Omega$ 有界时它是有限测度。对任意实 Banach 空间 $X$，$W^(1,p)(0,T;X)$ 由 $L^p$ 轨迹及其弱时间导数给出，弱导数算子 $partial_t : W^(1,p)(0,T;X) -> L^p(0,T;X)$ 连续线性。对 $u in W^(2,p)(Omega)$，弱 Laplace 算子 $Delta_w u in L^p(Omega)$ 定义为弱 Hessian 的迹，对 $C^2$ 代表元它几乎处处等于经典 Laplace 算子。若 $T > 0$，则每个 $U in W^(1,p)(0,T;X)$ 有在闭区间上连续的代表，其在 $t = 0$ 处的初值迹存在且唯一；反之，由 $L^p$ 轨迹与其弱导数可构造 $W^(1,p)$ 元素，范数由两者范数之和控制。
]

#definition[齐次 Neumann 相容性][
  称 $u_0 in W^(2,p)(Omega)$ 与齐次 Neumann 边界条件相容，若对一切 $psi in C_c^1(bb(R)^N)$ 成立
  $ integral_Omega lr(chevron.l nabla u_0, nabla psi chevron.r) dif x = - integral_Omega (Delta_w u_0) psi dif x. $
]

当 $Omega$ 有界时，上述条件由紧支测试函数延拓到一切 $psi in C^1(bb(R)^N)$；相容元素对加法与数乘封闭，常值函数总是相容的，而坐标函数 $x tack.r x_1$ 在任何非空有界开集上都不相容。相容性给出弱解的变分表述：方程 $kappa partial_t u - Delta u = f$（$kappa > 0$）在 $Omega times (0,T)$ 上按空间测试函数积分的意义下成立。强解则要求轨迹同时属于 $L^p(0,T;W^(2,p)(Omega))$、$W^(1,p)(0,T;L^p(Omega))$ 与 $L^p(Omega times (0,T))$，这三部分由柱面上的等价类唯一确定。

#theorem[De Giorgi–Moser 临界指数][
  记 $r_N = op("max")(2, 1 + frac(N,2))$，$q_"LSU"(N) = frac(r_N^2, r_N - 1)$。则 $r_N >= 2$ 且 $q_"LSU"(N) >= 4$；当 $N <= 2$ 时 $q_"LSU"(N) = 4$，当 $N >= 2$ 时 $q_"LSU"(N) = frac((N+2)^2, 2N)$。
]

带阻尼的弱解满足 $kappa partial_t u - Delta u + beta u = F$（$beta >= 0$），其定义可分解为有界性、可积性、逐切片等同与变分恒等式。若 $rho$ 满足 $kappa partial_t rho - Delta rho = G$，且 $G$ 的弱时间导数为 $-beta u + F$，则 $u = partial_t rho$ 是以 $kappa^(-1)(Delta_w rho_0 + G_0)$ 为初值的弱解。

#example[抛物面见证与尖锐性反例][
  二维衰减抛物面 $u(x,t) = e^(-t)(1 - norm(x)^2)$ 在单位球上满足 $partial_t u = Delta u - 2 lr(chevron.l x, nabla u chevron.r) + 3 u$，是一致抛物性常数为 $(1,1)$ 的光滑解，并在整个时间半轴上给出 $k = infinity$、$T_"max" = infinity$ 的极大抛物延拓，其各阶导数在闭单位球上具有与时间跨度无关的界。另一族振荡解 $u_m(x,t) = t (m^(-4) cos(m^2 x_1) + m^(-1) x_2)$ 是某个奇异反应算子的光滑解，并满足一致的 $C^(2,1)$ 界。
]

这些见证同时说明：边界正则性结论中的领口包含条件不可去掉，算子在射流紧集上的光滑性以及整体的连续性，分别是内部正则性与极大延拓结论的必要条件。

== 抛物延拓：对称化、唯一性与时间导数层级

设 $Q subset bb(R)^n$ 为有界开集，$tau > 0$，记抛物柱体 $overline(Q) times [0, tau]$。完全非线性二阶算子写作 $F(x, z, p, R)$，其中 $z$ 为函数值，$p$ 为梯度，$R$ 为二阶导矩阵，其 2-射流定义域记为 $Omega subset bb(R)^n times bb(R) times bb(R)^n times bb(R)^(n times n)$。

#definition[矩阵变元对称化][令 $tilde(F)(x, z, p, R) = F(x, z, p, frac(1, 2) (R + R^top))$，并令 $tilde(Omega)$ 为映射 $(x, z, p, R) mapsto (x, z, p, frac(1, 2) (R + R^top))$ 下 $Omega$ 的原像。]

对称化不改变问题的本质。若 $Omega$ 开且 $F$ 在其上光滑，则 $tilde(Omega)$ 开且 $tilde(F)$ 在其上光滑；$tilde(F)$ 关于矩阵变元的偏导在任意矩阵处都是对称的，并且在对称矩阵处与 $F$ 的相应偏导相同。于是 $F$ 的任意阶角点相容性都传递给 $tilde(F)$，而 $tilde(F)$ 的极大抛物延拓给出 $F$ 的极大延拓。在二维中，非对称算子 $R_(1 1) + R_(2 2) + z (R_(1 2) - R_(2 1))$ 经对称化后恰好成为 $R_(1 1) + R_(2 2)$。

#theorem[弱最大值原理与指数型先验界][设 $a$ 在 $Q times (t_0, t_1]$ 上的二次型非负，$c <= M_c$，$w$ 在 $overline(Q) times [t_0, t_1]$ 上连续并在柱体内部具有二阶空间导数与一阶时间导数。若 $w$ 在抛物边界上不超过 $M_"bdy"$ 且 $P w <= M_"rhs"$，则 $w$ 在整个柱体上被一个只依赖于 $M_"bdy"$、$M_"rhs"$ 与 $M_c$ 的指数型上界控制；对 $|w| <= M_"bdy"$ 与 $|P w| <= M_"rhs"$ 的情形有相应的双侧界。]

#proof[在 $w$ 上减去一个指数型空间屏障并对 $P$ 展开，用二次型的非负性与 $c$ 的上界估计所得的符号，再用连续性把内部估计推到抛物边界。]

#theorem[初边值问题的唯一性][设 $Omega$ 为不必凸的开 2-射流集，$F$ 在其上光滑、自治且一致抛物。若 $u_1$、$u_2$ 是同一初边值问题在 $overline(Q) times [t_0, t_1]$ 上的光滑解，则 $u_1 = u_2$。对退化椭圆系数下的齐次线性方程，唯一性在抛物型 $C^(2, alpha)$ 类中成立。]

#proof[差 $w = u_1 - u_2$ 满足以线性化系数构成的线性抛物方程，且在抛物边界上为零，由弱最大值原理得 $w = 0$。]

例如在一维单位区间上，抛物边界上为零的光滑反应扩散方程 $partial_t u = partial_x^2 u + u^2$ 的解恒为零；在二维单位圆盘上，抛物边界上等于 $norm(x)^2 + 4t$ 的热方程解即为该函数。

空间正则性的提升在内部与边界两条路线中共用一批与定义域无关的分析事实。有界 Lipschitz 场在给定尺度上可插值为 $delta$-Hölder 场；存在只依赖维数且不小于 $1$ 的常数控制格点隆起函数的前三阶导数；有界的 $alpha$-Hölder 空间场以及有界的 $C^(2, alpha)$ 截断函数都可提升为柱体上与时间无关的 Hölder 元素。逐坐标方向导数连续推出 Fréchet 可微性，空间导数与时间导数分别连续推出联合 Fréchet 可微性，连续的时空偏导则给出光滑性与连续的高阶导数。

#lemma[抛物型极限的抽取][设序列 $W_k$ 的空间支集含于闭球 $overline(B)(x_0, R)$，在 $overline(B)(x_0, R) times [0, tau]$ 上一致有界并逐点收敛，则其极限仍属于抛物型 $C^(2, 1/2)$ 类。]

#proof[一致界给出各阶导数的等度连续性，由紧性取出子列，再用抛物型 Hölder 范数的下半连续性。]

时间方向的正则性由一族线性化问题逐阶构造。对 $C^(2, 1/2)$ 解 $w$，其线性化 2-射流扰动为 $(0, w, nabla w, D^2 w)$，它仍是柱体上的 $1/2$-Hölder 元素。记 $u_j$ 为解在初始时刻的时间 Taylor 系数，第 $k$ 次时间微分后的线性化方程的低阶强迫项由递归式 $Phi_k$ 给出，相容性系数在 $(x, 0)$ 处满足 $u_(m+1)(x) = D F(q_0) q_m + Phi_m(q)$。把线性化系数提升为 $1/2$-Hölder 场，并在紧集上建立时间差商的一致收敛，即可把差商极限识别为时间导数。

#theorem[任意阶时间导数提升][设 $u$ 是自治光滑一致抛物初边值问题在 $overline(Q) times [0, tau_0]$（$tau_0 <= 1$）上的 $C^(2, 1/2)$ 短时解。则存在包含初始射流管的开 2-射流邻域，使得可以构造一列 $w_k$，满足 $w_0 = u$ 且 $w_(k+1)$ 是 $w_k$ 的时间导数；每个 $w_k$ 都属于抛物型 $C^(2, 1/2)$ 类，并在相应的柱体上满足第 $k$ 阶线性化方程。]

#proof[对 $k$ 归纳。归纳步骤把时间差商代入线性化方程，由差商的一致收敛与线性问题的唯一性识别其极限，再利用时间导数与空间导数的交换性。]

边界处的高阶步进则沿切向坐标取差商。把解的 4-射流沿切向坐标平移后作差商并局部化，所得函数逐点满足线性化抛物方程。

#proposition[切向差商的一致估计][局部化后的切向差商在 $overline(B)(0, r) inter lr(\{ y | y_n >= 0 \})$ 与 $[0, tau]$ 的乘积上逐点满足以线性化系数构成的抛物方程，其强迫项的 $1/2$-Hölder 范数关于差商步长一致有界。]

#proof[沿切向坐标对 4-射流应用基本定理，把差商按射流空间的基分解，再用截断函数与平移后的低位网格求值的一致 $C^(0, 1/2)$ 界控制余项。]

== 容量、Schauder 估计与 p-拉普拉斯正则性

设 $X$ 为拓扑空间。取值于 $[0, infinity]$ 的集函数 $C$ 称为 Choquet 容量，若 $C(emptyset) = 0$，$C$ 单调，且沿递增集列取上确界连续、沿递减紧集列取下确界连续；满足 $C(A union B) <= C(A) + C(B)$ 时称次可加。以紧子集上的上确界定义内容量 $C_*(E)$，以开超集上的下确界定义外容量 $C^*(E)$，二者都等于 $C(E)$ 时称 $E$ 可容。次可加的 Choquet 容量可数次可加，即 $C(union.big_k E_k) <= sum_k C(E_k)$：先在开集上用单调性与连续性，再用外开正则化与紧逼近。称性质 $P$ 在 $S$ 上 $C$-准处处成立，若 $C(lr(\{ x in S | not P(x) \})) = 0$；可数个准处处成立的性质的合取仍准处处成立。变分 $(k, p)$-容量由核势不小于 $1$ 的可测函数的 $integral f^p dif nu$ 取下确界得到，相对 Sobolev $p$-容量则对 $integral_Omega norm(nabla phi)^p dif m$ 取下确界；零延拓给出对区域的反向单调性，可数个零容量集之并仍为零容量。

在可测集上取实值本性下确界、上确界与振幅。Liao 的下半连续正则化 $u_*(x)$ 是使 $u >= c$ 几乎处处成立于某个含于 $Omega$ 的球 $B(x, r)$ 的 $c$ 的上确界，上半连续正则化为 $u^* = -(-u)_*$。性质 $(cal(D))$ 由局部本性下有界与一个一致的“由测度下界推出逐点下界”的传播条件组成。

#theorem[Liao 半连续性定理][设 $Omega$ 开，$u$ 在 $Omega$ 上局部可积并满足性质 $(cal(D))$。则在 $u$ 的每个 Lebesgue 点 $x$ 处有 $u(x) = u_*(x)$，从而 $u_* = u$ 在 $Omega$ 上几乎处处成立；对 $-u$ 应用即得上半连续的对偶结论。]

#proof[在 Lebesgue 点处用球平均把 $u(x)$ 与本性下界比较，再用性质 $(cal(D))$ 把局部本性下界提升为逐点下界。]

开集上的连续函数处处等于其下半连续正则化，而 $norm(x - x_0)^(-1)$、阶梯函数与带收缩凹陷的有界可测函数都不满足性质 $(cal(D))$。

闭单位球上的 $C^(2, alpha)(overline(B)_1)$ 实现为闭 jet $(u, D u, D^2 u)$ 的 Banach 空间，边界上恒为零的函数构成闭子空间；范数有界序列有子列使函数、梯度与 Hessian 一致收敛，并有二阶导数插值不等式。每一边界点都有把上半空间映入球内的光滑拉平图及其逆。第零坐标反射给出奇延拓，把上半空间上边界为零的函数提升到 $W^(2,2)$，再由内部 Campanato 衰减得到边界 $C^(2, alpha)$ Schauder 估计：闭上半空间与 $B(0, 4R)$ 的交上零边值古典解的二阶导数 $C^(0, alpha)$ 范数被右端项控制，常系数一致椭圆算子同样成立。

回到闭单位球。设 $L u = sum_(i j) a_(i j) partial_i partial_j u + sum_i b_i partial_i u + c u$，系数属于 $C^(0, alpha)(overline(B)_1)$；当 $c <= 0$ 时最大值原理给出 $norm(u)_infinity$ 被 $norm(L u)_infinity$ 的常数倍控制。

#theorem[闭单位球上的 Dirichlet 定理][设 $0 < alpha < 1$，系数一致椭圆且 $c <= 0$。则存在只依赖于 $(n, alpha, lambda, M)$ 的常数 $C$，使 $norm(u)_(C^(2, alpha)(overline(B)_1)) <= C norm(L u)_(C^(0, alpha)(overline(B)_1))$ 对所有零边值的 $u$ 成立；并且 $L$ 是从零边值 $C^(2, alpha)$ 空间到 $C^(0, alpha)(overline(B)_1)$ 的连续线性同构，因而 $L u = f$ 有唯一解。]

#proof[先对拉普拉斯证明满射，再沿连续段 $t |-> (1 - t) Delta + t L$ 用一致先验估计与范数界的满射判据过渡到一般算子。]

设 $S_k(A)$ 是恒等式 $det(t I + A) = sum_(j=0)^N S_j(A) t^(N-j)$ 中 $t^(N-k)$ 的系数。Newton 变换由 $T_0(A) = I$ 与 $T_(m+1)(A) = S_(m+1)(A) I - T_m(A) A$ 递推，满足 $(I + s A) sum_(m=0)^(N-1) s^m T_m(A) = det(I + s A) I$ 与迹恒等式 $op("tr")(T_m(A) A) = (m + 1) S_(m+1)(A)$；对 $C^3$ 函数 $u$，$T_m(D^2 u)$ 的每一行与每一列都无散度。

#theorem[Gårding 双曲性与对偶锥刻画][设 $1 <= k <= N$，开锥 $Gamma_k$ 由满足 $S_j(A) > 0$（$1 <= j <= k$）的对称矩阵组成。若 $B in Gamma_k$ 而 $A$ 对称，则 $z |-> S_k(z B + A)$ 的所有复根都是实数；若 $A, B in Gamma_k$，则这些根严格为负。在闭锥上有 $op("tr")(T_(k-1)(B) A) >= 0$，且 $A in overline(Gamma)_k$ 当且仅当此不等式对所有 $B in Gamma_k$ 成立。]

闭锥对加法与非负数乘封闭，$S_j$ 在其上单调；对 $A in overline(Gamma)_k$ 与 $m < k$，$T_m(A)$ 半正定。

设 $M$ 为紧致黎曼流形。$W^(1,p)(M)$ 由弱梯度刻画：$u in L^p$、$norm(g) in L^p$，且 $(u, g)$ 属于古典梯度图在 $L^p times L^p$ 中的闭包；这一性质对几乎处处相等与线性运算封闭，紧致连通流形上零能量蕴含 $u$ 几乎处处为常数。弱 Neumann $p$-拉普拉斯特征对 $(u, g)$ 是指对所有测试函数成立 $integral chevron.l Phi_p(g), g_phi chevron.r dif V = lambda integral Phi_p(u) phi dif V$，其中 $Phi_p(s) = abs(s)^(p-2) s$。第一正特征值是 Rayleigh 商 $integral norm(g)^p dif V \/ integral abs(u)^p dif V$ 在零符号幂平均锥上的下确界；特征对满足能量恒等式，非常数 $C^1$ 特征对的特征值严格为正。

对称正定算子 $T$ 的度量 $p$-拉普拉斯通量为 $chevron.l T xi, xi chevron.r^((p-2)/2) T xi$，其导数一致椭圆。差商估计给出方向导数属于局部 $H^1$，线性化变分方程再经 Schauder 估计升级为内部的 $C^(2, alpha)$ 与半空间上的 $C^2$ 正则性。

#theorem[度量 p-拉普拉斯方程的局部正则性][设 $1 < p < infinity$，$u$ 是球 $B_R(x_0)$ 上方程 $-div(rho(x) A_(G(x))(nabla u)) = f(x)$ 的弱 $W^(1,p)$ 解，其中 $rho$ 有界、正且 Lipschitz，$G$ 一致椭圆、对称且 Lipschitz，$f$ 有界可测。则存在只依赖于 $n$、$p$ 与结构常数的 $alpha in (0, 1)$，使 $u$ 在 $B_(R\/2)(x_0)$ 上与一个 $C^(1, alpha)$ 函数几乎处处相等。]

#proof[冻结系数替代与能量极小性给出超量的单球衰减，迭代得到 Campanato 衰减，再把积分衰减提升为梯度的 Hölder 连续性。]

Moser 迭代与负幂 Caccioppoli 估计给出弱 $p$-调和函数的定量梯度界，径向椭圆权的变分理论与光滑逼近把这些估计传给弱解。无边界光滑黎曼流形上的 $C^1$ 弱解 $-Delta_p v = h(v)$ 经坐标拉回后同样具有局部 $C^(1, alpha)$ 与内部 $C^2$ 正则性。
#context metadata(counter(page).get().first()) <pages>
