#import "/paper/lib/preamble.typ": *
#let unit-label = "概率论"
#set document(title: "概率论（1/4）——Probability", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[概率论（1/4）]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Probability]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[60 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 本章范围

本章按依赖顺序叙述 3886 个模块的内容，分为 222 节，涵盖 概率分布、随机矩阵普适性、集中不等式、随机矩阵、Markov Chain、中心极限定理、Stochastic Calculus、组合数学、Moments、判定、Markov Process、随机游走、Empirical Process、Martingale、Spin Glass Conformal KPZ、扩散过程，等 131 个方向。各节先给出定义，再给出主要结果。

#remark[规模][概率分布 284 个模块；随机矩阵普适性 267 个模块；集中不等式 224 个模块；随机矩阵 124 个模块；Markov Chain 120 个模块；中心极限定理 117 个模块；Stochastic Calculus 112 个模块；组合数学 109 个模块；Moments 109 个模块；判定 106 个模块；Markov Process 93 个模块；随机游走 82 个模块；Empirical Process 78 个模块；Martingale 75 个模块；Spin Glass Conformal KPZ 73 个模块；扩散过程 71 个模块。]
#pagebreak()
== 概率论中的树路径、紧性与二阶估计

#definition[树词、过程与紧性][
设 $alpha$ 为有限非空字母表，$Omega_alpha=alpha^bb(N)$。序列 $omega$ 的长度 $n$ 前缀记为 $pi_n(omega)$，有限词 $w$ 的圆柱定义为
$ C_w=lr(\{omega in Omega_alpha | pi_(abs(w))(omega)=w\}) $。
在离散字母表上，这些圆柱既开又闭，并生成乘积 $sigma$-代数；第 $n$ 层前缀 $sigma$-代数 $cal(F)_n$ 由 $pi_n$ 生成。给定转移概率 $p(w,a)>=0$，且对每个词 $w$ 有 $sum_(a in alpha)p(w,a)=1$，定义词权
$ W_p(w)=product_(k=0)^(abs(w)-1)p(w_(0:k),w_k) $。

设 $cal(L)$ 为指标集上的滤子。若 $f_i:Omega->[0,infinity]$，称该族沿 $cal(L)$ 紧，是指对每个 $epsilon>0$，存在 $M>=0$，使得最终有
$ mu(lr(\{omega | f_i(omega)>M\}))<=epsilon $。
对赋范空间中的随机元 $X_i$，将 $f_i$ 换成 $norm(X_i)$ 即得到相应的紧性定义。对 $t>=0$，过程在 $[0,t]$ 上的扩展上确界范数记为
$ S_t(X)(omega)=op("sup")_(s in [0,t])norm(X_s(omega)) $；
它取值于 $[0,infinity]$，因而无需对无界轨道另作约定。
]

#definition[Rademacher–Menshov 常数与整数盒][
对维数 $d in bb(N)$，令
$ C(d)=op("log")(3/2)^(-2d) $。
于是 $C(0)=1$，且 $C(d)>0$。给定 $a,b in bb(N)^d$，坐标闭整数盒定义为
$ B(a,b)=lr(\{n in bb(N)^d | forall r,\ a_r<=n_r<=b_r\}) $。
它非空当且仅当每个坐标均满足 $a_r<=b_r$。盒中指标按坐标偏序排列，相应的矩形部分和记为 $S_n$。
]

#theorem[Rademacher–Menshov 极大不等式][
设 $H$ 为实 Hilbert 空间，$X_k$ 为以 $bb(N)^d$ 为指标、取值于 $H$ 的随机向量。若这些随机向量两两正交且平方可积，则在任意整数盒 $B(a,b)$ 上，矩形部分和的平方极大值
$ integral_Omega op("sup")_(n in B(a,b))norm(S_n)^2 dif mu $
由 $C(d)$ 乘以该盒的二进笛卡尔分解所给出的 Rademacher–Menshov 二次控制量控制。若 $X_k$ 两两独立、均值为零且平方可积，同一结论仍成立。维数 $d=1$ 时即为闭整数区间上的极大不等式。

在扩展非负积分形式中，两两独立且均值为零的可积随机向量无需预先假设平方可积；此时不等式允许两侧取无穷值，并可等价地以扩展范数表述。
]
#proof[
独立均值为零的随机向量具有零交叉内积，故有限和满足勾股型 $L^2$ 恒等式。对整数盒逐坐标作二进分解，并用正交性控制各层部分和；再将一维估计张量化，即得到因子 $C(d)=C(1)^d$。扩展非负版本由截断及单调收敛得到。
]

#theorem[紧性、截断期望与变测度判据][
沿滤子的紧性可由尾部概率的上极限刻画。若 $r>0$，且非负随机变量族最终满足
$ integral_Omega f_i^r dif mu<=C<infinity $，
则由 Markov 不等式可知该族紧。对赋范随机元，若
$ integral_Omega norm(X_i)^r dif mu<=C phi_i^r $
且最终有 $phi_i>0$，则 $phi_i^(-1)X_i$ 紧。在闭有界集紧的赋范群中，随机元族的紧性等价于其推前分布族的紧性；特别地，这一结论适用于有限维实赋范空间。

在有限测度空间上，$X_i->0$ 依测度当且仅当对任意 $r>0$，
$ integral_Omega op("min")(norm(X_i)^r,1) dif mu -> 0 $，
也等价于 Ky Fan 型积分
$ integral_Omega norm(X_i)/(1+norm(X_i)) dif mu -> 0 $。
紧族乘以趋于零的确定性标量后依测度收敛于零；过程族在 $[0,t]$ 上按上确界范数紧时，其在每个固定时刻以及几乎处处取值于 $[0,t]$ 的随机时刻处均紧。

设非负密度 $D_i$ 不向零损失质量，即对每个 $epsilon>0$，存在 $delta>0$，使最终有 $mu(lr(\{D_i<=delta\}))<=epsilon$。若最终有
$ integral_Omega D_i f_i^r dif mu<=C<infinity $，
则 $f_i$ 在原测度下紧；同一判据也可用倾斜测度 $D_i mu$ 表述，并给出相应的依概率收敛准则。固定几乎处处为正的权 $M$ 时，条件 $integral norm(X_i)^r M dif mu<=C$ 给出 Bochner 积分版本；若变化的非负密度依测度趋于 $1$，则上述下尾条件自动成立。
]
#proof[
Markov 不等式给出各尾部概率的统一控制，而闭有界集紧性将范数尾部与推前分布的紧性联系起来。截断积分判据由按范数分层及有限测度上的控制收敛得到。变测度部分将事件分成 $D_i<=delta$ 与 $D_i>delta$ 两部分，前者由下尾假设控制，后者由倾斜矩控制。
]

#theorem[树指标 Markov 路径测度][
由转移概率 $p$ 可在 $Omega_alpha$ 上构造概率测度 $mu_p$，使得每个词圆柱满足
$ mu_p(C_w)=W_p(w) $。
该测度由这些圆柱质量唯一确定，并可由根分布及逐步转移核通过 Ionescu–Tulcea 构造得到。只依赖前 $n$ 个坐标的函数的期望可按长度 $n$ 的有限词逐项求和；给定 $cal(F)_n$ 时，下一步的前缀条件期望为
$ bb(E)lr([g(pi_(n+1)) | cal(F)_n])(omega)=sum_(a in alpha)p(pi_n(omega),a)g(pi_n(omega),a) $，
其中右端以当前前缀后接字母 $a$ 所形成的词代入 $g$。
]
#proof[
根词上的概率分布与每个当前词后的转移分布确定全部有限时域分布，Ionescu–Tulcea 定理给出相容的路径测度。圆柱质量由逐步相乘得到，而圆柱构成生成乘积 $sigma$-代数的半环，故单调类论证给出唯一性；条件期望公式则直接来自一步转移核。
]

公平二值情形取 $p(w,a)=1/2$，此时 $mu_p(C_w)=2^(-abs(w))$，所得测度就是公平 Bernoulli 投掷的无穷乘积测度，累计出现 $1$ 的个数在下一步的条件期望为当前计数加 $1/2$。另一二值例子取
$p([],0)=1/3$、$p([],1)=2/3$、$p([0],0)=1/4$、$p([0],1)=3/4$、$p([1],0)=3/4$、$p([1],1)=1/4$，其余转移概率均为 $1/2$；其前两个坐标不独立，因而该路径测度不同于任何无穷乘积概率测度。

#theorem[方差亏损与等号条件][
设 $X$ 在概率空间上几乎处处取值于 $[a,b]$，其中 $a<=b$，并令 $m=bb(E)_mu[X]$。则有精确恒等式
$ (b-m)(m-a)-op("Var")_mu(X)=integral_Omega(b-X)(X-a)dif mu $
以及
$ ((b-a)/2)^2-op("Var")_mu(X)=integral_Omega(b-X)(X-a)dif mu+(m-(a+b)/2)^2 $。
因此 Bhatia–Davis 界取等号当且仅当 $X$ 几乎处处等于 $a$ 或 $b$；Popoviciu 界取等号当且仅当 $X$ 几乎处处取这两个端点且 $m=(a+b)/2$。当 $a<b$ 时，后一条件又等价于
$mu(lr(\{X=a\}))=mu(lr(\{X=b\}))=1/2$。

若有限集 $I$ 上的权 $q_i>=0$ 满足 $sum_(i in I)q_i=1$，且 $X_i in [a,b]$，令 $m_q=sum_i q_i X_i$，则
$ sum_(i in I)q_i(X_i-m_q)^2<=(b-m_q)(m_q-a)<=((b-a)/2)^2 $。
第一处等号成立当且仅当每个正权指标均满足 $X_i in lr(\{a,b\})$；当 $a<b$ 时，第二处等号成立当且仅当两个端点的加权质量均为 $1/2$。若所有权严格为正，则取等还迫使两个端点都在有限集中出现。
]
#proof[
两条亏损恒等式均由 $op("Var")_mu(X)=bb(E)_mu[X^2]-m^2$ 展开得到。积分项 $(b-X)(X-a)$ 非负且仅在端点处为零，第二条恒等式再加入均值偏离中点的平方；有限加权情形由相应的离散概率测度直接化归。
]

在二点空间上，以各 $1/2$ 的概率取 $a,b$ 可达到 Popoviciu 等号，均值为 $(a+b)/2$。若分别以 $1/3$ 与 $2/3$ 的概率取 $a,b$，则达到 Bhatia–Davis 等号，方差为 $2/9(b-a)^2$，严格小于 $(b-a)^2/4$。退化情形 $a=b$ 中常值随机变量仍达到 Popoviciu 等号，但端点质量为 $1$ 而非 $1/2$，说明半质量表述必须保留严格不等式 $a<b$。

== 反集中不等式与 Arak 逼近

设 $(Omega, P)$ 为概率空间，以下记 $bb(P)$ 为概率。对 $bb(R)^d$ 上的有限测度 $F$，写 $Q(F, tau)$ 为半径 $tau/2$ 的闭球所获质量的上确界。覆盖论证给出 $Q(F, mu) <= (1 + floor(mu / lambda)) Q(F, lambda)$，在 $bb(R)^d$ 中则为 $Q(F, mu) <= (1 + floor(sqrt(d) mu / lambda))^d Q(F, lambda)$。Fourier 一侧的基本工具是 Esseen 不等式
$ Q(F, tau) <= (4 op("max")(1, sqrt(d)))^d tau^d integral_(norm(t) <= 1/tau) norm(hat(F)(t)) dif t $，
当特征函数的实部处处非负时还有反向界；一维小球形式为 $ bb(P)(abs(Z - x) <= delta) <= 8 delta integral_(-delta^(-1))^(delta^(-1)) norm(hat(F)(t)) dif t $。

#definition[浓度函数][
实值随机变量 $X$ 在尺度 $r >= 0$ 处的 Lévy 浓度函数定义为
$ Q(X, r) = op("sup")_(x in bb(R)) bb(P)(abs(X - x) <= r) $。
向量情形把绝对值换成欧氏范数。区间形式 $Q_L(X) = op("sup")_a bb(P)(X in [a, a + L])$ 恒等于 $Q(X, L/2)$。浓度函数在与独立随机变量作卷积时不增，因而对独立和取子集不会使其增大。
]

#theorem[Kolmogorov–Rogozin–Kesten–Petrov 不等式][
设 $(X_j)_(j in s)$ 为相互独立的实值随机变量，$L > 0$，$0 < l_j <= L$。则
$ Q_L(sum_(j in s) X_j) sqrt(sum_(j in s) l_j^2 (1 - Q_(l_j)(X_j))) <= C sum_(j in s) l_j $，
其中 $C$ 为绝对常数；令所有 $l_j = L$ 即得单尺度形式。若每个 $X_j$ 的点浓度满足 $Q(X_j, 0) <= p < 1$ 且 $s$ 有 $m$ 个元素，则和的点浓度不超过 $C p / sqrt(m)$；若每个 $X_j$ 都无原子，则其和也无原子。
]

#proof[
对每个 $X_j$ 使用 Esseen 型的 Fourier 界，再由卷积的 $L^2$ 估计与 Cauchy–Schwarz 不等式合并各项的贡献。
]

Poisson–二项分布是独立事件计数的典型模型，其点质量可用 Fourier 方法精确估计。

#theorem[Poisson–二项分布的反集中][
设成功概率为 $(p_i)_(i in iota)$，方差 $v = sum_i p_i (1 - p_i)$，$sigma = sqrt(v)$。若 $sigma > 0$，则每个点质量满足 $ bb(P)({k}) <= (sqrt(pi) / (2 sqrt(2))) sigma^(-1) $；进一步，对任意 $epsilon.alt > 0$ 存在与参数无关的阈值 $sigma_0 > 0$，使 $sigma >= sigma_0$ 时有 $sigma bb(P)({k}) <= 1 + epsilon.alt$。同一结论适用于相互独立事件的发生次数。
]

#proof[
由整数 Fourier 特征的正交性作反演，精确计算 Bernoulli 因子 $(1 - p) + p e^(2 pi i theta)$ 的模并在半周期上积分。
]

这类分布还是对数凹的：$bb(P)({k}) bb(P)({k+2}) <= bb(P)({k+1})^2$。若所有 $p_j in (0, 1)$，均值 $D = sum_j p_j$ 是整数且 $1 <= D < abs(iota)$，则 $D$ 是全局众数，并有 $bb(P)({D}) >= (3/4) / (4 sigma + 1)$。对 $v > 0$ 还有一阶差分界 $abs(bb(P)({D+1}) - bb(P)({D-1})) / 2 <= 1 / (pi v)$ 与曲率缺陷界 $bb(P)({D})^2 - bb(P)({D-1}) bb(P)({D+1}) <= 6 / v^2$。

#theorem[Rademacher 和的小球不等式][
设 $epsilon_i$ 独立且均匀地取 $plus.minus 1$。若 $q$ 为奇素数，$1 <= abs(I) <= q$，且 $v_i in bb(F)_q^times$，则对任意 $x in bb(F)_q$ 有
$ bb(P)(sum_(i in I) epsilon_i v_i = x) <= 6 / sqrt(abs(I)) $。
在 $bb(C)$ 上，若对所有 $j in S$ 有 $norm(c_j) >= R > 0$，则对任意 $zeta$ 有
$ bb(P)(norm(sum_(j in S) epsilon_j c_j - zeta) <= R) <= (2 sqrt(2)) / sqrt(abs(S) + 1) $。
实系数情形可由 Sperner 计数得到直径小于 $2r$ 的集合上的界；若随机平移 $Z$ 只依赖于 $S$ 之外的坐标，则上述小球界对 $norm(sum_(j in S) epsilon_j c_j - Z) <= R$ 仍然成立。
]

#proof[
有限域情形用离散 Fourier 变换与 Littlewood–Offord 型的区间计数；复情形把单位球分解为若干小圆盘并对每个圆盘应用实情形的计数。
]

转到欧氏空间。对 $v in bb(R)^n$，记 $norm(w)_(bb(Z)^n)$ 为 $w$ 到整数格 $bb(Z)^n$ 的欧氏距离。Rudelson–Vershynin 的最小公分母为
$ D_(alpha, gamma)(v) = op("inf") { t > 0 : norm(t v)_(bb(Z)^n) < op("min")(gamma norm(t v)_2, sqrt(alpha n)) } $；
Dirichlet 鸽巢原理保证定义集非空，且对非零 $v$ 有 $D_(alpha, gamma)(v) >= 1 / (2 norm(v)_infinity)$。与之配套的是独立变量的多尺度小球张量化：若 $bb(P)(abs(X_i) <= epsilon) <= K epsilon$ 对所有 $epsilon >= epsilon_0$ 成立，则 $bb(P)(sum_i X_i^2 <= epsilon^2 n)$ 随 $n$ 指数衰减。对数凹测度满足 Bobkov–Chistyakov 界 $ mu([x, x + t]) <= t / sqrt(op("Var")(mu) + t^2 / 12) $，且独立和对数凹边际仍是对数凹的。

#theorem[逆 Littlewood–Offord 定理][
设 $X$ 为 $bb(R)^n$ 中各分量独立同分布的次高斯随机向量。若对某个 $v$ 小球概率 $bb(P)(norm(sum_j a_j X_j - v) <= sqrt(n))$ 很小，则存在维数只依赖于次高斯参数与小球指数的子空间 $V$，使绝大多数 $a_j$ 落在 $V$ 的常数邻域内。若对称化律非退化，即在环带 $C_1 < abs(x) < C_2$ 上有正质量，则存在秩有界的真对称广义等差数列 $P$，使至少 $n - n^epsilon.alt$ 个 $a_j$ 落在 $P$ 的像的 $tau$-邻域内。
]

#proof[
先由特征函数的指数倾斜估计与环面距离的二次次可加性控制小球概率，再用水平集抽取与 Fejér 填充把集合的体积增长转化为广义等差数列的逼近。
]

最后叙述 Arak 逼近。对称广义等差数列（GAP）由秩 $r$、生成元 $g_1, dots, g_r$ 与正实数维数 $L_1, dots, L_r$ 给出，其像为 $lr(\{ sum_j nu_j g_j : abs(nu_j) <= floor(L_j) \})$；$t$-膨胀把 $L_j$ 换成 $t L_j$，尺寸增长不超过 $ceil(2t)^r$ 倍。凸 GAP 类 $cal(K)_(r,m)$ 由 $bb(Z)^r$ 中对称闭凸体的像构成，Arak 尾部泛函为 $beta_(r,m)(W, tau) = op("inf")_(K in cal(K)_(r,m)) W(bb(R) without [K]_tau)$；对 GAP 投影作同样构造得到 $gamma_(r,s)$。

#theorem[Arak 不等式与结构定理][
设 $Pi(alpha, W) = e(alpha W)$ 为 $bb(R)$ 上强度 $alpha$、跳跃分布 $W$ 的复合 Poisson 分布。则 $exp(-alpha) <= Q(Pi(alpha, W), tau) <= 1$，且 $abs(op("log") Q(Pi(alpha, W), tau)) <= alpha$。Arak 不等式表明 $Q(Pi(alpha, W), tau)$ 随 $alpha beta_(r,m)(W, tau)$ 指数衰减，指数中的亏损项只依赖于 $r$ 与 $m$。此外，若 $L = abs(op("log") Q(Pi(alpha, W), delta)) + 1$，则存在秩与尺寸由 $L$ 显式控制的单位立方体型 GAP，其 $delta$-邻域承载 $W$ 的绝大部分质量。对独立同分布实随机变量的加权和 $F_a$，记 $p(delta)$ 为对称化律的尾部概率，则有约化 $Q(F_a, tau) <= C_d Q(H^(p(tau / kappa)), kappa)$，其中 $H^b$ 为相应的伴随对称复合 Poisson 分布。
]

#proof[
先用对称化把加权和的浓度函数约化到伴随复合 Poisson 分布，再用 Esseen–Jensen–Fubini 估计与 Fejér 填充把 Fourier 水平集转化为 GAP 的体积增长，最后以 John 型包含定理和真秩约化控制 GAP 的形状。
]

John 型定理保证：给定 $bb(R)^r$ 中有界对称凸体 $V$ 与格 $Lambda$，存在对称 GAP $P$ 及 $t > 0$ 使 $P subset V inter Lambda subset P^t$；而在无挠交换群中，每个对称 GAP 都含于秩不增的 $s$-真对称 GAP 中。由此得到 $gamma_(r,s)(W, tau) <= beta_(r,m)(W, tau)$，其中 $m$ 由 $s$ 与 $r$ 显式给出。

== 赋范空间上的正则变化与二元分数阶布朗运动

记正部幂函数 $u_+^beta$ 在 $u > 0$ 时等于 $u^beta$，在 $u <= 0$ 时等于 $0$。对 $0 < H < 1$，令
$ K_t^+(x) = (t - x)_+^(H - 1/2) - (-x)_+^(H - 1/2) $
并称之为因果移动平均核；因果核与其时间反转核 $K_t^-$ 之差称为良平衡核。两者分别乘以归一化常数
$ c_H = sqrt(Gamma(2 H + 1) sin(pi H)) / Gamma(H + 1/2) $
以及由 Euler 反射公式确定的对应常数，即得尺度为 $sigma$ 的分数阶布朗运动核；这两个常数在 $0 < H < 1$ 时均为正。

#lemma[分数阶积分][
  对 $beta > -1$ 与实部为正的复数 $z$，有 $ integral_0^infinity u^beta e^(- z u) dif u = Gamma(beta + 1) z^(-(beta + 1)) $。对 $0 < p < 2$ 与 $x >= 0$，
  $ integral_0^infinity (1 - cos(x y)) y^(-p-1) dif y = x^p pi / (2 Gamma(p + 1) sin(pi p / 2)) $，
  而对 $a > 0$ 有 $ integral_0^infinity (sin(a y) - a sin y) / y^2 dif y = - a log a $。在 $p = 1$ 时三重差分的相应积分为
  $ integral_0^infinity (sin((t - s) y) - sin(t y) + sin(s y)) / y^2 dif y = -(t - s) log abs(t - s) + t log abs(t) - s log abs(s) $。
]

对每个 $t$，因果核与良平衡核都属于 $L^2(bb(R))$。以 $e^(-epsilon u) u_+^beta$ 取代 $u_+^beta$ 得到的阻尼核在 $epsilon -> 0^+$ 时按 $L^2$ 范数收敛于原核，故可在 $L^1 inter L^2$ 中取 Fourier 变换再取极限；Plancherel 定理于是把时域内积改写为 $(0, infinity)$ 上的调和型谱积分。

取两个独立的预布朗运动，把 $phi in L^2(bb(R))$ 分成正、负半轴两部分，可定义双侧 Wiener 积分 $I(phi)$。它是到 $L^2(P)$ 的线性等距，均值为零，协方差为 $L^2(bb(R))$ 内积。

#definition[移动平均二元分数阶布朗运动][
  设 $0 < H_1, H_2 < 1$，$sigma_1, sigma_2 > 0$，$rho in bb(R)$。在两个独立的双侧 Wiener 概率空间的乘积上令
  $ Z_1(t) = I_1(K_(sigma_1, H_1, t)), quad Z_2(t) = rho I_2(K_(sigma_2, H_2, t)) $，
  其中核取因果型或良平衡型。过程 $(Z_1(t), Z_2(t))_(t in bb(R))$ 称为移动平均二元分数阶布朗运动，其差分 $b(n) = Z(n + 1) - Z(n)$ 称为离散时间二元分数阶 Gauss 噪声。
]

#theorem[协方差结构][
  上述过程的各时刻边缘均值为零，分量自协方差即通常的分数阶布朗运动协方差。互协方差具有显式闭式：它等于 $sigma_1 sigma_2 / 2$ 乘以若干项 $w(u) abs(u)^(H_1 + H_2)$ 的组合，权函数 $w$ 由对称互相关系数 $rho_(12)$ 与时间反转不对称系数 $eta_(12)$ 构成；当 $H_1 + H_2 = 1$ 时权函数含对数因子 $log abs(u)$，其余情形由幂函数因子代替。离散噪声的互协方差满足滞后反射对称，即把 $h$ 换成 $-h$ 相当于交换 $(H_1, sigma_1)$ 与 $(H_2, sigma_2)$。当 $h -> infinity$ 时
  $ op("Cov")(b_1(n + h), b_2(n)) = C h^(H_1 + H_2 - 2) + o(h^(H_1 + H_2 - 2)) $，
  其中常数 $C$ 有显式表达，此结论对 $H_1 + H_2 = 1$ 同样成立。
]

#proof[
  协方差由 Wiener 积分的等距性化为核的 $L^2$ 内积，再用 Plancherel 等价写成谱积分；分数阶积分公式给出各项的精确值，对数情形来自三重差分积分在 $p = 1$ 处的取值。滞后反射对称是核的变量替换，大滞后渐近由权函数的幂律展开得到。
]

#theorem[谱表示][
  对 $H_1, H_2 in (0, 1)$，存在 $(-pi, pi]$ 上可积的互谱密度 $f$，使 $f$ 的第 $h$ 个 Fourier 矩等于滞后 $h$ 的互协方差。谱密度由 $2 pi bb(Z)$ 周期化级数乘以因子 $abs(1 - e^(- i mu))^2$ 给出。当 $H_1 + H_2 < 1$ 时互协方差在 $bb(Z)$ 上可和，此时谱密度在 $mu in.not 2 pi bb(Z)$ 处逐点等于其 Fourier 级数；当 $mu -> 0$ 时，谱密度及其对角情形 $H_1 = H_2 = H$ 均呈幂律渐近。
]

#proof[
  周期化级数对每个频率绝对收敛，乘以差分因子后给出可积函数；Fourier 矩与互协方差的一致性由核的 Fourier 变换逐项积分得到，可和情形再用 Fourier 级数反演。
]

以下设 $E$ 为实赋范空间。称测度 $mu$ 在零之外有限，如果 $mu({0}) = 0$ 且对每个 $r > 0$ 有 $mu(lr(\{ x | norm(x) >= r \})) < infinity$；称 $mu$ 在零之外具有指标 $alpha$ 的齐次性，如果对 $t > 0$ 与不含零的可测集 $A$ 有 $mu(t A) = t^(-alpha) mu(A)$。这样的测度是 $sigma$ 有限的，且至多可数个以零为心的球面具有正测度。

#definition[$M_0$ 收敛][
  设 $mu_i$ 为 $E$ 上的测度族，$l$ 为指标集上的滤子。称 $mu_i$ 沿 $l$ 在 $M_0$ 中收敛到 $mu$，如果 $mu$ 在零之外有限，$mu_i$ 最终在零之外有限，并且对每个在零的某邻域上为零的有界连续函数 $f$，有 $ integral f dif mu_i -> integral f dif mu $。
]

#theorem[$M_0$ 收敛的刻画][
  设 $E$ 的开集可测且 $l$ 可数生成。则 $mu_i$ 在 $M_0$ 中收敛到 $mu$，当且仅当 $mu$ 与最终的 $mu_i$ 在零之外有限，且对每个远离零、边界为 $mu$ 零测的可测集 $A$ 有 $mu_i(A) -> mu(A)$。此外，若 $f$ 有界可测、在 $norm(x) < r$ 上为零并在 $mu$ 几乎处处连续，则 $ integral f dif mu_i -> integral f dif mu $。
]

#proof[
  正向由边界零测集逼近得到；反向用紧支撑截断函数在可数生成的滤子下逼近指示函数。
]

设 $X$ 为取值于 $E$ 的随机元，$alpha > 0$，$b_n -> infinity$。称 $X$ 沿 $b$ 正则变化，如果随机元 $b_n^(-1) X$ 的分布限制在 $E without {0}$ 上所得的测度族（可再乘以常数）在 $M_0$ 中收敛到某个非零、在零之外有限且齐次指标为 $alpha$ 的测度 $mu$。

#theorem[极坐标表示][
  设 $E$ 可分。齐次测度 $mu$ 可分解为尺度因子 $c$、单位球面 $S$ 上的概率测度 $Gamma$ 与尾部指数为 $alpha$ 的 Pareto 测度的乘积，即对 $t > 0$ 与球面 Borel 集 $B$ 有
  $ mu(lr(\{ x | norm(x) > t, x / norm(x) in B \})) = c t^(-alpha) Gamma(B) $。
  反之，沿 $b$ 的正则变化等价于相应的极坐标测度弱收敛，即 $P(norm(X) / b_n > t, X / norm(X) in B) -> c t^(-alpha) Gamma(B)$。
]

#proof[
  把 $mu$ 限制在 $norm(x) > 1$ 上并投影到球面，归一化后得到 $Gamma$；径向部分由齐次性唯一确定为 Pareto 测度，反向命题由 $M_0$ 收敛在球面与径向坐标上的分解得到。
]

Pareto 测度在 $(0, infinity]$ 上由密度 $alpha r^(-alpha-1)$ 给出，它局部有限且单点质量为零；$(0, infinity]$ 上的淡收敛可由所有上闭射线 $[r, infinity]$ 上的测度收敛来刻画。随机局部有限测度依概率淡收敛到确定性极限，等价于对每个紧支撑连续函数的积分依测度收敛。二阶矩泛函在有界区间上关于淡收敛连续，在无界区间上则不然。

#example[无穷维现象][
  在 $ell^2$ 中，$delta_(e_0 + e_(n+1)/(n+1))$ 在 $M_0$ 中收敛到 $delta_(e_0)$，而标准正交基上的 Dirac 测度虽然都在零之外有限，却不收敛到任何 Borel 测度。
]

== Borel–Cantelli 引理的精细化

设 $(Omega, mu)$ 为测度空间，$(E_n)_(n in bb(N))$ 为 $Omega$ 的子集列，并记
$ op("limsup") E_n = inter.big_(m) union.big_(n >= m) E_n $。
经典的第一 Borel–Cantelli 引理用 $sum_n mu(E_n) < infinity$ 保证 $mu(op("limsup") E_n) = 0$。下面把这一条件换成相邻事件之差的级数，并给出定量的加强。

#definition[相邻差与窗口差][
对 $m, n in bb(N)$，令
$ D_n^+ = E_(n+1) without E_n, quad D_n^- = E_n without E_(n+1) $，
分别称为前向与后向相邻差。更一般地，$m$ 阶前向窗口差与后向窗口差为
$ F_n^(m) = E_(n+m) inter inter.big_(j < m) E_(n+j)^c, quad B_n^(m) = E_n inter inter.big_(1 <= j <= m) E_(n+j)^c $。
前者由那些落入 $E_(n+m)$ 而避开了此前 $m$ 个事件的点组成，后者由属于 $E_n$ 而避开其后 $m$ 个事件的点组成。有限时域 $[n, N]$ 上的最后出现事件为 $E_i inter inter.big_(i < j <= N) E_j^c$。
]

把尾并按首次进入分解：
$ union.big_(k >= n) E_k = union.big_(j < m) E_(n+j) union union.big_(k >= n) F_k^(m) $。
对 $m = 1$，这就是相邻差分解，也是下面定理的最常用情形。

#theorem[m 阶窗口差 Borel–Cantelli 定理][
若
$ op("liminf")_(n -> infinity) sum_(j < m) mu(E_(n+j)) = 0 $
且 $sum_n mu(F_n^(m)) < infinity$，则 $mu(op("limsup") E_n) = 0$，即几乎每个点只属于有限多个 $E_n$。在测度空间上，若 $mu(E_n) -> 0$ 且 $sum_n mu(B_n^(m)) < infinity$，则同一结论成立；并且 $m$ 增大时后向窗口差级数单调不增。
]
#proof[将尾并分解为前 $m$ 项与各窗口差之并，用外测度的次可加性得到尾并上界，再令起点趋于无穷。]

取 $m = 1$ 得相邻差形式：若 $op("liminf")_n mu(E_n) = 0$，且前向级数 $sum_n mu(D_n^+)$ 或后向级数 $sum_n mu(D_n^-)$ 收敛，则 $mu(op("limsup") E_n) = 0$。两个级数都收敛时还有 Barndorff–Nielsen 不等式
$ mu(op("limsup") E_n) <= op("liminf")_n mu(E_n) $。
对有限个事件，Hunter–Worsley 的生成树界给出
$ mu(union.big_(k <= n) E_k) <= sum_(k <= n) mu(E_k) - sum_(1 <= k <= n) mu(E_k inter E_(pi(k))) $，
其中 $pi(k) < k$；Kounias 的锚点相减界是其特例，对嵌套链等号成立。

#lemma[集合型 Fatou–Borel–Cantelli 不等式][
对任意子集列 $(A_n)$，
$ mu(op("liminf") A_n) <= op("liminf")_n mu(A_n) $；
若 $mu$ 为有限测度，则反向不等式
$ op("limsup")_n mu(A_n) <= mu(op("limsup") A_n) $
也成立。特别地，若 $mu(A_n) >= c$ 对无穷多个 $n$ 成立，则 $mu(op("limsup") A_n) >= c$。
]
#proof[头交 $inter.big_(n >= m) A_n$ 递增而尾并递减，分别用测度沿单调列的连续性。]

同类的反向估计给出下尾界。在概率空间上，若 $H$ 可积且 $H <= B$ 几乎处处，$a < B$，则
$ (integral H dif mu - a) / (B - a) <= mu(lr(\{ H >= a \})) $；
若 $Z >= 0$ 且 $Z$、$Z^2$ 可积，则对任意 $t >= 0$，
$ max(0, integral Z dif mu - t)^2 <= mu(lr(\{ Z >= t \})) integral Z^2 dif mu $。

记前缀计数 $N_n = sum_(k < n) 1_(E_k)$，以及相关比
$ R_n = (sum_(k < n) mu(E_k))^2 / (sum_(i < n) sum_(j < n) mu(E_i inter E_j)) $。

#theorem[Kochen–Stone 不等式][
在有限测度空间上，若 $sum_n mu(E_n) = infinity$，则
$ op("limsup")_(n -> infinity) R_n <= mu(op("limsup") E_n) $。
]
#proof[对 $N_n$ 与确定性权 $sum_(k < n) mu(E_k)$ 的乘积用 Cauchy–Schwarz 不等式，再除以二阶矩并取极限。]

#theorem[Philipp 定量 Borel–Cantelli 律][
设 $S_n = sum_(k < n) mu(E_k)$ 发散，且事件列满足单侧混合条件，其混合系数序列 $(c_k)$ 可和。则对每个 $epsilon > 0$，几乎处处有
$ N_n - S_n = O(S_n^(1/2) (log S_n)^(3/2 + epsilon)) $。
]
#proof[先由混合条件得到窗口计数的二阶矩界
$ integral (N_(a,b) - (S_b - S_a))^2 dif mu <= (1 + 2 sum_k c_k) (S_b - S_a) $，
再把 $[0, n)$ 分成二进块并沿链逐块估计。]

若事件列两两拟独立，即 $mu(E_i inter E_j) <= mu(E_i) mu(E_j)$，则二阶矩估计给出 Erdős–Rényi 强律 $N_n / S_n -> 1$ 几乎处处；对两两独立的实随机变量列，相应的上尾可和条件给出极值上极限定律。同一思路还可用于多参数二进格点：若可数参数集上 $integral norm(Phi(omega, p)) dif mu <= Psi(p)$，且权 $p_0^(-epsilon)$ 在该参数集上可和，则在同一个与 $epsilon$ 无关的全测度集上同时得到一致的定量界。

#theorem[Lévy 条件 Borel–Cantelli 二分律][
设 $(cal(F)_n)$ 为流，$E_n in cal(F)_n$，且 $mu$ 有限。令
$ p_k = mu(E_(k+1) mid cal(F)_k), quad A_n = sum_(k < n) p_k $。
则几乎处处
$ omega in op("limsup") E_n quad <=> quad sum_k p_k(omega) = infinity $；
并且在补偿子发散的事件上，Dubins–Freedman 比率律给出 $N_n / A_n -> 1$ 几乎处处。
]
#proof[对补偿序列 $1_(E_(k+1)) - p_k$ 用鞅收敛定理与 Kronecker 引理；加权补偿鞅有一致的平方可积界，因而几乎处处收敛。]

对单个子 $sigma$-代数 $cal(F)$，条件概率 $mu(A mid cal(F))$ 满足条件第一 Borel–Cantelli 引理、条件 $m$ 阶 Barndorff–Nielsen 定理与条件 Kochen–Stone 定理；条件独立事件族对这些运算封闭。

上述条件不可减弱。在 $[0, 1]$ 上取 $E_n = (0, 1 / (n+1)]$，则 $sum_n mu(E_n) = infinity$，但前向相邻差级数为 $0$、后向相邻差级数为 $1$，而 $mu(op("limsup") E_n) = 0$；周期性的 $m$ 阶谐波区间族表明，$m$ 阶窗口差级数的收敛性严格强于任何低阶。Kochen–Stone 的二阶矩条件在二进打字机区间上达到尖锐，Philipp 定理中混合系数的可和性与概率级数的发散性也都不能去掉。

== 分枝过程：树、级联与极限定理

设 $beta$ 为可数集，$beta^*$ 为有限词的集合。Ulam–Harris 树由配置 $omega : beta^* -> bb(N)$ 给出，$omega(u)$ 是顶点 $u$ 的后代数，$omega(u) = 0$ 时称 $u$ 为叶。记 $L_n(omega)$ 为第 $n$ 代存活词集，$Z_n(omega) = |L_n(omega)|$ 为第 $n$ 代种群大小，$B_R(omega) = union.big_(n <= R) L_n(omega)$ 为根周围半径 $R$ 的闭测地球。对 $v in beta^*$，子树平移 $theta_v omega$ 由 $theta_v omega(u) = omega(v u)$ 给出，其中 $v u$ 表示词的连接。若各顶点的标号独立地按概率测度 $pi$ 分布，则乘积测度在坐标映射下推前为 $pi$，在子树平移下不变，不同子树上的可测函数相互独立。

#theorem[König 引理与 Łukasiewicz 编码][ 树 $omega$ 含无穷存活射线，当且仅当每一代 $Z_n(omega) > 0$。有限有根有序树与 Łukasiewicz 路径一一对应：按字典序排列顶点，以 $k_u - 1$ 为步长作部分和，所得路径非负且终止于 $-1$。]
#proof[ 第一部分是 König 无穷引理。第二部分中，非负性来自每个真前缀的顶点数不少于其内部顶点数；逆向构造由 Kemperman 循环引理给出，即对步长均不小于 $-1$ 且总和为 $-1$ 的整数序列，恰有一个循环旋转满足上述条件。]

把配置在死顶点处归零即得局部有限平面树，按共同截断深度赋以超度量后它成为波兰空间。

在同一个乘积空间上取可测权重 $W_b : alpha -> bb(R)$，$b in beta$，定义沿长 $k$ 的词 $u$ 的级联权 $product_(r < k) W_(u_r)(omega(u_0, dots, u_(r-1)))$，并令第 $k$ 层总质量 $M_k$ 为对所有长 $k$ 的词求和。记 $m = sum_b integral W_b dif pi$，$rho = sum_b integral W_b^2 dif pi$。则 $bb(E)[M_k] = m^k$，且当 $m = 1$ 时

$ bb(E)[M_k^2] = 1 + (sum_(j < k) rho^j) integral (sum_b W_b - 1)^2 dif pi . $

#theorem[乘法级联的收敛][ 设 $W_b >= 0$，$m = 1$ 且 $rho < 1$。则 $M_k$ 几乎必然收敛到 $M_infinity$，极限属于 $L^2$ 且 $bb(E)[M_infinity] = 1$，并满足平滑方程 $M_infinity(omega) = sum_b W_b(omega(emptyset)) M_infinity(theta_[b] omega)$。若 $|beta| >= 2$ 且每个 $W_b$ 几乎必然为正，则 $M_infinity > 0$ 几乎必然。]
#proof[ 二阶矩公式给出 $L^2$ 增量的几何衰减，故可在平移不变的全测度事件上逐层取极限；根与各子树的独立性给出平滑方程，$L^2$ 收敛给出期望守恒。]

离散时间 Galton–Watson 过程由 $bb(N)$ 上的后代分布 $mu$ 决定。复合随机和 $cal(C)(nu, mu) = integral mu^{*m} dif nu(m)$ 满足结合律，其生成函数为 $G_nu$ 与 $G_mu$ 的复合；从 $i$ 个祖先出发的 $n$ 步转移测度 $P_n(mu, i)$ 满足分枝性质与 Chapman–Kolmogorov 方程，生成函数为 $G_mu^((n))(s)^i$，一阶矩为 $i m(mu)^n$，这里 $G_mu^((n))$ 是 $G_mu$ 的 $n$ 次迭代，$m(mu) = integral k dif mu(k)$。分枝机制 $Psi_mu(u) = 1 - u - G_mu(1 - u)$ 的最小零点即灭绝概率 $q = sup_n G_mu^((n))(0)$；当 $q < 1$ 时，Harris–Sevastyanov 变换给出均值为 $G_mu'(q)$ 的次临界分布，灭绝概率的收敛速度由 $G_mu'(q)$ 的幂次控制。有限树的 Galton–Watson 树权之和恰为 $q$。

#theorem[临界二分与 Kesten–Stigum 定理][ 设 $mu$ 的均值有限。若 $m(mu) < 1$，或 $m(mu) = 1$ 且 $mu({1}) < 1$，则 $q = 1$；若 $m(mu) > 1$，则 $q < 1$。再设函数 $k log k$ 关于 $mu$ 可积，则归一化鞅 $W_n = Z_n / m(mu)^n$ 在 $L^1$ 中收敛到 $W_infinity$，$bb(E)[W_infinity] = 1$，且 $bb(P)(W_infinity = 0) = q$。]
#proof[ 灭绝概率的刻画由 $G_mu$ 的单调性与不动点给出。二阶矩有限时 $W_n$ 在 $L^2$ 中收敛；一般情形对后代分布作截断，并用 $k log k$ 的可积性控制截断误差。]

多类型情形考虑有限类型集 $iota$ 上的随机替换过程：类型 $i$ 的个体抽取后代向量，一步转移核由卷积幂给出，后代均值矩阵 $M_(i j)$ 决定一阶矩的传播。记 $M$ 的正右特征向量为 $r$，相应特征值为 $rho$。

#theorem[多类型 Kesten–Stigum 定理][ 设 $M$ 为本原矩阵，$r > 0$，$M r = rho r$，$rho > 1$，且后代分布满足 $L log L$ 条件。则 $W_t = chevron.l alpha_t, r chevron.r / rho^t$ 几乎必然收敛到 $W_infinity$，在存活事件上 $W_infinity > 0$，且 $alpha_t / rho^t$ 收敛到 $W_infinity$ 与 $M$ 的左特征向量的乘积。若 $rho < 1$，则过程在有限随机时刻灭绝。]

从单个类型 $i$ 出发的总后代数，其多元生成函数满足 Good 隐函数方程；对独立的 Poisson 后代，几乎必然灭绝当且仅当 $M$ 的 Perron 根不超过 $1$。

连续时间部分先取二元出生–死亡树：每个顶点独立地带有持留时间、分裂指示与突变数，出生率 $b > 0$，死亡率 $d >= 0$。根与两棵子树在该树测度下具有乘积分布。中性位点频率谱可积，并可表为出生时间的积分。

#theorem[连续时间分枝的矩与 Kolmogorov 方程][ 对二元出生–死亡树，种群大小几乎必然有限，$bb(E)[Z(t)] = e^((b - d) t)$，生成函数 $bb(E)[s^(Z(t))]$ 是二元 Riccati 方程的闭式解。更一般地，设 $P_(i j)(t)$ 为由强度序列 $(a_j)$ 生成的连续时间 Markov 分枝半群，$f(z) = sum_j a_j z^j$，$F(t; z) = sum_j P_(1 j)(t) z^j$，则 $partial_t F(t; z) = f(F(t; z))$，且当 $|z| < 1$ 时 $f(F(t; z)) = f(z) partial_z F(t; z)$。]
#proof[ 第一部分由沿存活词的出生时间分解与子树独立性得到。Kolmogorov 方程由 $t = 0^+$ 处差商按 $ell^1$ 范数收敛到强度序列，再对半群复合恒等式求导得到。]

临界时一阶矩守恒，存活概率趋于 $0$；条件于长期存活的 $Q$-过程以 $cal(Q)_(i j)(t) = (j/i) P_(i j)(t)$ 为转移律，其不变测度由 $s / f(s)$ 的系数给出。重尾临界强度可取 $f(s) = a_0 (1 - s)^(1 + nu)$，且满足 $0 < a_0 < -a_1 = sum_(j != 1) a_j < infinity$ 与 $sum_j j a_j = 0$ 的强度序列都生成一个分枝半群。

Bellman–Harris 过程给每个顶点独立的寿命，出生时间沿祖先链累加，$t$ 时刻的存活顶点满足 $B_u <= t < D_u$。若后代均值 $m$ 有限且 $m mu({0}) < 1$，则过程几乎必然不爆破。

#theorem[Bellman–Harris 更新方程][ 平均种群满足 $M(t) = mu((t, infinity)) + m integral_0^t M(t - x) dif mu(x)$，生成函数满足 $F_t(s) = s mu((t, infinity)) + integral_0^t G_nu(F_(t - x)(s)) dif mu(x)$；在 $m mu({0}) < 1$ 时，两者的局部有界可测解唯一。]

寿命取单位分布时，上述理论在整数时刻恢复离散时间的迭代；取速率为 $r$ 的指数分布时，$M(t) = e^((m - 1) r t)$，且 $partial_t F_t(s) = r (G_nu(F_t(s)) - F_t(s))$。

在亚临界二元 Galton–Watson 树上以概率 $beta$ 标记叶。记 $K$ 为被标记叶数，$L_*$ 为均匀选取的被标记叶，$x = sqrt(1 - 4 p (1 - p)(1 - beta))$。则 $bb(P)(K = 0) = (1 - x) / (2 p)$，$bb(E)[K] = beta (1 - p) / (1 - 2 p)$，被标记叶深度总和的期望为 $2 p beta (1 - p) / (1 - 2 p)^2$；给定 $K = k >= 1$，均匀选取被标记叶与均匀选取叶同分布。

== 分支过程的 Ulam–Harris 树、乘积测度与增长渐近

设 $cal(U) = bb(N)^*$ 为有限自然数序列全体，空字记作 $o$，字 $v$ 是字 $u$ 的前缀记作 $v prec.eq u$。一个繁殖配置是映射 $omega : cal(U) -> bb(N)$，$omega(u)$ 表示顶点 $u$ 的子代数。配置在顶点 $v$ 处的子树平移定义为 $theta_v omega (u) = omega(v u)$，其中 $v u$ 表示两字的拼接。存活谓词递归给出：空字总是存活的，而 $i u$ 存活当且仅当 $i < omega(o)$ 且 $u$ 在 $theta_i omega$ 下存活，这里 $i$ 视为单字母字。记 $cal(T)(omega)$ 为存活字全体。

#definition[根子树与截断][
称 $S subset cal(U)$ 是 $S'$ 的根子树，如果 $o in S$、$S subset S'$，且 $S$ 对前缀封闭。给定 $t in bb(N)$，示性截断配置定义为 $omega^(<= t)(u) = omega(u) bold(1)_(omega(u) <= t)$，度数平移配置定义为 $omega^(+m)(u) = omega(u) + m$。
]

在 $cal(U)$ 上取环境简单图 $G_cal(U)$：两字相邻当且仅当其中一个是另一个的子字。将其邻接关系限制到 $cal(T)(omega)$ 上，得到诱导树 $T(omega)$，其根为 $o$。若逐坐标地有 $omega_1 <= omega_2$，则 $cal(T)(omega_1) subset cal(T)(omega_2)$，从而得到保持根的诱导图嵌入 $T(omega_1) arrow.r.hook T(omega_2)$；对任意存活字 $v$，平移子树 $T(theta_v omega)$ 也典范地嵌入 $T(omega)$。这些嵌入与平移、截断及度平移相容，相应的顶点集单调性与前缀封闭性合并为一条原则：存活集随配置逐坐标增大而扩大，随子树平移而自相似。

#definition[免疫存活集][
给定 $t in bb(N)$，令 $V_"imm"(omega, t) = lr(\{ u in cal(T)(omega) | omega(v) <= t " 对所有" v prec.eq u \})$，并在 $V_"imm"(omega, t)$ 上取 $G_cal(U)$ 的诱导子图，记作 $T_"imm"(omega, t)$。
]

由于免疫条件保证沿途每个顶点都未被截断，$V_"imm"(omega, t)$ 落在截断配置的存活集内，因此有典范诱导嵌入 $T_"imm"(omega, t) arrow.r.hook T(omega^(<= t))$，与 $T(omega^(<= t)) arrow.r.hook T(omega)$ 复合即得 $T_"imm"(omega, t) arrow.r.hook T(omega)$。

设 $mu$ 是 $bb(N)$ 上的概率测度。齐次 Galton–Watson 乘积测度是配置空间 $cal(U) -> bb(N)$ 上的乘积测度 $bb(P)_mu = product.co_(u in cal(U)) mu$；两阶段版本则在根处取 $mu_0$、在其余顶点取 $mu$。在 $bb(P)_mu$ 下，各坐标取值相互独立，测度在子树平移下不变；截断映射的像仍是同类型的乘积测度。两阶段测度满足根与子树的分解：根的子代数与各棵平移子树独立，前者服从 $mu_0$，后者独立同分布于 $bb(P)_mu$。由此，第 $n$ 代规模的分布与通常的 Galton–Watson 后代分布一致，无限射线存活概率的两种表述也随之吻合，两阶段情形给出 $1 - G_(mu_0)(q_"ext"(mu))$。

#theorem[二阶矩存活下界][
设 $mu$ 是 $bb(N)$ 上的概率测度，均值 $m > 1$，二阶矩有限，方差为 $sigma^2$。则存活概率满足
$ frac(m(m - 1), sigma^2 + m(m - 1)) <= p_"surv"(mu). $
]

#proof[
对第 $n$ 代规模应用 Paley–Zygmund 不等式 $m(nu)^2 <= lr((integral k^2 dif nu(k))) nu(bb(N)_(>= 1))$，再利用后代分布的一步方差递推控制二阶矩与均值的比值，令 $n -> infinity$ 取极限即得。
]

若繁殖数有界，即 $mu((M, infinity)) = 0$ 且均值不超过 $m >= 1$，则矩母函数方法给出第 $n$ 代规模的上尾指数型 Chernoff 界：对于 $1 <= n$、$k <= n$ 以及 $0 <= s <= (4 n M m^n)^(-1)$，$bb(E) e^(s Z_n)$ 有显式上界，从而 $bb(P)(Z_n >= k)$ 随偏离均值而指数衰减；该界对转移测度与树上的第 $n$ 代规模同时成立。

#theorem[增长渐近与子树可观测量的强律][
设 $mu$ 的均值 $m > 1$ 并满足 $L log L$ 条件。则几乎必然有
$ Z_n / m^n -> W_infinity, quad abs(B_R) / m^R -> W_infinity dot m / (m - 1), $
其中 $B_R$ 是根的测地球。进一步，对任意可测且可积的配置观测量 $g$，在事件 ${W_infinity > 0}$ 上，$g$ 沿第 $n$ 代球面以及沿半径 $R$ 的测地球所取的子树平均均几乎必然收敛。
]

#proof[
第一式是鞅极限的 $L log L$ 收敛性；测地球的体积是各代球面大小的加权和，由确定性的加权 Cesàro 比值引理得出第二式：若 $Z_n / m^n -> W > 0$ 且 $A_n / Z_n -> L$，则 $lr((sum_(n <= R) A_n)) / lr((sum_(n <= R) Z_n)) -> L$。子树平均的收敛则把这一引理逐轨道地应用于由 $g$ 诱导的加权量。
]

#example[非退化性][
取二元繁殖分布，$mu({0}) = 0$ 且 $mu({1}) = mu({2}) = 1 / 2$，则 $m = 3 / 2$；此时根的子代平均几乎必然收敛到 $m$，上述增长渐近与子树强律均非空。
]

== 连续时间 Markov 分枝过程与 Crump–Mode–Jagers 过程

#definition[强度序列与无穷小母函数][
设 $(a_j)_(j in bb(N))$ 为实数列，满足 $a_0 > 0$、$a_j >= 0$（$j != 1$）、$sum_(j=0)^infinity abs(a_j) < infinity$、$sum_(j=0)^infinity a_j = 0$、$a_0 < -a_1$ 以及 $sum_(j=0)^infinity j abs(a_j) < infinity$。它描述一个连续时间单型 Markov 分枝过程：每个粒子以速率 $a_j$ 变为 $j$ 个粒子。相应的无穷小母函数与无穷小均值为
$ f(s) = sum_(j=0)^infinity a_j s^j, quad mu = f'(1) = sum_(j=0)^infinity j a_j. $
按 $mu < 0$、$mu = 0$、$mu > 0$ 区分次临界、临界与超临界情形。
]

在上述条件下，$f$ 在 $[-1,1]$ 上以 $sum_j j abs(a_j)$ 为 Lipschitz 常数，在 $(-1,1)$ 内可逐项求导两次，并在 $[0,1]$ 上严格凸。记
$ q = op("inf") lr(\{ s in (0,1] | f(s) = 0 \}), quad beta = op("exp")(f'(q)), quad hat(f)(s) = f(q s)/q. $

#theorem[灭绝根][
$q$ 是 $f$ 在 $(0,1]$ 中的最小零点，且 $q = 1$ 当且仅当 $mu <= 0$。在 $[0,q]$ 上有
$ -f'(q)(q - s) <= f(s) <= (a_0/q)(q - s), $
在 $[0,1]$ 上有 $-op("log")(beta)(1 - s) <= hat(f)(s)$。
]
#proof[由 $f(0) = a_0 > 0$、$f(1) = 0$ 与严格凸性，$f$ 在 $(0,1)$ 内至多有一个零点，其下确界即最小零点；$f'(1) = mu$ 的符号决定 $f$ 在 $1$ 左侧是否保持正值。两条界分别由凸函数的切线下界与割线上界给出，缩放形式由代换 $s mapsto q s$ 得到。]

以 $nu_t$ 记单个祖先在时刻 $t$ 的后代数分布，$P_i(t)$ 为其 $i$ 重卷积幂，$P_(i j)(t) = P_i(t)(lr(\{ j \}))$，并令 $F(t;s) = sum_(j=0)^infinity P_(1 j)(t) s^j$。这些量由 Duhamel 积分迭代取上确界得到，因而给出极小解，并满足可加性 $P_(i_1+i_2)(t) = P_(i_1)(t) * P_(i_2)(t)$ 与 $P_(0 j)(t) = delta_(0 j)$。

#theorem[后向 Kolmogorov 方程与转移半群][
对一切 $t >= 0$ 与 $s in [-1,1]$，$F(t;s)$ 关于 $t$ 连续并满足
$ partial_t F(t;s) = f(F(t;s)), quad F(0;s) = s. $
由于 $f$ 在 $[-1,1]$ 上 Lipschitz，该初值问题在取值于 $[-1,1]$ 的函数类中唯一，并且 $F(t;1) = 1$，$nu_t$ 与 $P_i(t)$ 均为概率测度。此外
$ F(t + tau;s) = F(t; F(tau;s)), quad sum_(j=0)^infinity P_(i j)(t) s^j = F(t;s)^i, $
且对 $0 <= u <= t$ 有 $P_(i j)(t) = sum_(k=0)^infinity P_(i k)(u) P_(k j)(t-u)$。
]
#proof[对 Duhamel 积分方程求导即得微分方程，唯一性来自 $f$ 的 Lipschitz 性。半群方程与幂等式由分枝的可加性与独立性得到，Chapman–Kolmogorov 方程是其在测度层面与系数层面的两种写法。]

特别地，$q$ 是 $F(t;dot)$ 的不动点，而缩放母函数 $hat(F)(t;s) = F(t;q s)/q$ 满足 $partial_t hat(F)(t;s) = hat(f)(hat(F)(t;s))$。二元生灭情形取 $a_0 > 0$、$a_2 > 0$、$a_1 = -(a_0 + a_2)$、其余为零，则 $q = op("min")(1, a_0/a_2)$。又取 $a_j = (-1)^j binom(1+nu, j)$（$0 < nu <= 1$），则 $f(s) = (1-s)^(1+nu)$，过程临界，且当 $nu < 1$ 时 $lim_(s -> 1^-) f''(s) = infinity$。

#definition[Crump–Mode–Jagers 分枝律与爆炸时间][
设 $P_xi$ 为非负半轴上点测度空间上的概率律。在由有限自然数序列构成的 Ulam–Harris 树上，令每个节点独立地按 $P_xi$ 抽取一个繁殖点测度，所得乘积测度称为由 $P_xi$ 生成的 Crump–Mode–Jagers 分枝律。节点的出生时间由其祖先链上繁殖点测度的到达时间累加定义；全体有限出生时间组成非负半轴上的点测度，其第 $n$ 个到达时间记为 $tau_n$，爆炸时间定义为 $tau_infinity = op("sup")_n tau_n$。
]

该分枝律在子树平移下不变；根的繁殖点测度与各第一代子树相互独立，谱系不可比的两棵子树也相互独立。爆炸事件 $lr(\{ omega | tau_infinity(omega) < infinity \})$ 等价于某个有限时刻之前出生了无穷多个节点。

#theorem[爆炸的零一律与判别][
若 $P_xi$ 几乎必然使每个个体产生无穷多个有限时刻的后代，则爆炸概率只能是 $0$ 或 $1$。若 $P_xi$ 集中在局部有限且在 $0$ 处无原子的点测度上，并且存在 $t_0 > 0$ 使 $bb(E)_xi [nu([0, t_0])] < infinity$，则过程非爆炸；这两个假设都不可去。又若存在可和的窗口序列 $(t_i)$ 与阈值序列 $(M_i)$，使
$ sum_(i=0)^infinity P_xi lr(\{ nu | nu([0, t_i]) <= M_(i+1) \}) < infinity, $
则爆炸概率为正；在无穷后代条件下同一条件给出几乎必然爆炸，其发散型变体亦保证爆炸概率为正。
]
#proof[零一律由爆炸事件在子树平移下的不变性与独立分枝性得到；一阶矩判据用有限窗口内第一代后代数的期望控制各代个体数的期望；世代队列判据逐代比较窗口内的出生数。两条假设的必要性由分别构造的反例说明。]

纯生情形取独立的指数间隔：给定正速率序列 $(r_k)$，每个个体依次等待参数为 $r_k$ 的指数时间后产生下一个后代，所得繁殖律记为 $P_r$。指数和的下尾可由 Chernoff–Laplace 估计控制；特别地，$d$ 个参数为 $alpha$ 的独立指数变量之和服从整数形状的 Gamma 分布，并满足 $op("exp")(-alpha t)(alpha t/d)^d <= (alpha t)^d op("exp")(-alpha t)/d! <= "Gamma"(d, alpha)([0,t])$。

#theorem[纯生过程、时序枚举与 Pittel 等价][
若 $sum_k r_k^(-1) < infinity$，则纯生过程爆炸；若该级数发散，则 $P_r$ 几乎必然给出局部有限且在 $0$ 处无原子的点测度。把速率逐点调大时爆炸时间随机地变小，故较快的非爆炸过程推出较慢的非爆炸过程；爆炸时间在任何有限值处无原子。

在纯生过程几乎必然处于的正则配置上，出生时间严格递增，按出生时间排序的顶点给出从 $bb(N)$ 到爆炸前顶点集的双射，其父子关系确定一个可测的递归树父序列，相应的递归树与爆炸前谱系图根图同构。Pittel 的泊松化等价断言：在 Crump–Mode–Jagers 分枝律下，该时序父序列的分布恰为以 $(r_k)$ 为权重的优先连接律。
]
#proof[爆炸判别由指数和下尾估计给出的期望后代数可和性与零一律得到，单调性来自间隔的随机占优。时序枚举的唯一性来自出生时间的严格递增；Pittel 等价由有限前缀柱集概率的精确乘积公式确定。]

递归树局部有限当且仅当每个顶点的渐近出度有限。按 Iyer 的结构刻画，若 $sum_k r_k^(-1) = infinity$ 且相应的纯生过程爆炸，则所得优先连接递归树几乎必然局部有限，即不含无限星形子图。

== 布朗运动、布朗桥与游程

设 $(Omega, cal(F), P)$ 为概率空间，$(cal(F)_t)_(t >= 0)$ 为其滤子。适应过程 $W$ 称为标准一维布朗运动，若它从 $0$ 出发、样本轨道几乎必然连续、增量相互独立，且 $W_t - W_s$ 服从方差为 $t - s$ 的中心高斯分布。从非负二进有理数上的可数高斯骨架出发，经 Kolmogorov–Chentsov 链式估计可得处处连续的标准布朗运动；取有限个独立副本的乘积便得到协方差矩阵为单位阵的多维布朗运动，而 Lévy–Ciesielski 的 Schauder 级数则给出单位区间上连续函数空间中的标准 Wiener 测度。

协方差矩阵为半正定阵 $K$ 的多维布朗运动在线性映射 $A$ 下的像仍是多维布朗运动，其协方差矩阵为 $A K A^T$；补偿平方范数 $norm(B_t)^2 - op("tr")(K) t$ 是鞅，故对有界停时 $tau <= T$ 有 $bb(E)[norm(B_tau)^2] = op("tr")(K) bb(E)[tau]$。各坐标相互独立时，沿单位向量的投影仍是一维布朗运动，正交变换保持这种独立性；位移过程 $x + W_t$ 的范数给出 Bessel 过程，其平方减去 $d t$ 是鞅，而范数本身是非负下鞅。空间-时间 Hermite 多项式 $cal(H)_n (t, x)$ 满足后向热方程 $partial_t cal(H)_n + frac(1, 2) partial_(x x) cal(H)_n = 0$，于是 $cal(H)_n (t, W_t)$ 对每个 $n$ 都是鞅，并在 $L^2$ 中按次数正交。此外，强 Markov 性质、对任意 $gamma < 1/2$ 的 Hölder 正则性、积分布朗运动的精确协方差以及指数时刻处的 Wiener–Hopf 分解均成立。

#definition[布朗桥][设 $T > 0$，$W$ 为布朗运动。零端点布朗桥定义为 $B_t^T = W_t - frac(t, T) W_T$（$0 <= t <= T$，其后恒为 $0$）；从 $a$ 到 $b$ 的钉端布朗桥为 $B_t^(T, a, b) = (1 - frac(t, T)) a + frac(t, T) b + B_t^T$。]

#theorem[布朗桥的基本性质][对 $0 < s, t <= T$，有 $"Cov" (B_s^T, B_t^T) = min(s, t) - frac(s t, T)$，且 $B_t^T$ 服从方差为 $t (1 - t/T)$ 的中心高斯分布。整个桥过程与终端值 $W_T$ 独立，时间反演 $t |-> T - t$ 不改变桥的有限维分布；但桥不具有独立增量，其前后两段增量的协方差为 $- T/4$。]

#proof[协方差由布朗运动的增量协方差展开得到，边缘分布由高斯性得到；桥与 $W_T$ 的独立性来自高斯向量之间的零协方差，时间反演不变性则由协方差核关于 $s, t$ 的对称性给出。]

#theorem[Karhunen–Loève 展开][在独立标准正态序列 $eta$ 驱动下，级数 $frac(sqrt(2 T), pi) sum_(j >= 0) frac(sin((j + 1) pi t / T), j + 1) eta_j$ 的 $J$ 项截断在 $L^2$ 中收敛，其极限在 $s, t in [0, T]$ 上的协方差为 $min(s, t) - frac(s t, T)$，而截断的平方 $L^2$ 误差不超过 $frac(2 T, pi^2 J)$。]

#proof[正弦模态在 $L^2 ([0, T])$ 中两两正交且平方范数为 $T/2$，故有限截断的二阶矩恰为对应的部分和；余项估计归结为平方倒数级数的伸缩界，核恒等式则由 Bernoulli 傅里叶级数给出。]

#theorem[桥的极大值][标准布朗桥在 $[0, 1]$ 上的单侧上确界 $M$ 满足 $P (M <= x) = 1 - exp(- 2 x^2)$（$x > 0$），因而 $bb(E) [M] = sqrt(pi / 8)$；双侧上确界的分布函数为交错级数 $sum_(k in bb(Z)) (- 1)^k exp(- 2 k^2 x^2)$，它在 $bb(R)$ 上连续且无原子。]

#proof[单侧结论由反射原理给出。双侧情形把 Wiener 测度沿割线投影推前为桥测度，而投影与终端取值独立；交错级数则由对称最近邻格点游走的两势垒交错反射恒等式经不变原理取连续极限得到。]

#theorem[调和测度与出口分布][设 $U$ 为有界开集，$z in U$，$h$ 在 $overline(U)$ 的邻域上调和且连续。则从 $z$ 出发的多维布朗运动在首次离开 $U$ 时的位置 $X_tau$ 满足 $bb(E) [h (X_tau)] = h(z)$。当 $U$ 为球时，$X_tau$ 的分布是以 $z$ 为极点的球面调和测度；对有界 Lipschitz 域有相应的 Kakutani 表示，而对平面 Jordan 域，调和测度在共形映射下不变，并等于布朗运动的出口分布。]

#proof[在有界域上对调和函数应用可选停时定理，边界附近的一致出口估计由外部锥条件保证；球的情形归结为 Poisson 积分的再生性，Jordan 域的情形则由 Carathéodory 映射化归单位圆盘。]

#corollary[布朗游程][从布朗桥中减去连接两端点的弦，再以最早的全局最小点为起点作循环平移，所得的 Vervaat 变换把标准桥测度推前为标准布朗游程测度。几乎必然地，游程在两端点为 $0$、在 $(0, 1)$ 内严格为正，且在任何非退化的有理子区间上既不单调也不反单调；该测度在时间反演下不变。]

#proof[桥的全局最小点几乎必然唯一且位于区间内部，故变换几乎处处有定义；正性与无单调性由桥在有理区间上极小点位置的内点性转移而来。]

== 指数泛函、移动边界与 Azéma–Yor 停时

设 $B = (B_t)_(t >= 0)$ 是概率空间 $(Omega, cal(F), bb(P))$ 上的标准布朗运动，$mu in bb(R)$ 为漂移参数。Yor 的指数泛函是如下路径泛函。

#definition[指数泛函][
令
$ A_t^((mu)) = integral_0^t e^(2 (B_s + mu s)) dif s, quad t >= 0. $
若样本路径连续，则 $t |-> A_t^((mu))$ 连续、严格递增，在 $t > 0$ 时严格为正，并且一阶连续可微，其导数为 $e^(2 (B_t + mu t))$。路径意义下有双侧极值界
$ t e^(2 op("min")_(0 <= s <= t) (B_s + mu s)) <= A_t^((mu)) <= t e^(2 op("max")_(0 <= s <= t) (B_s + mu s)). $
对任意 $c != 0$，过程 $u |-> c B_(u / c^2)$ 仍是布朗运动，并且
$ integral_0^t e^(2 (c B_s + nu s)) dif s = c^(-2) tilde(A)_(c^2 t), $
其中 $tilde(A)$ 是漂移为 $nu / c^2$、由 $u |-> c B_(u / c^2)$ 生成的指数泛函。
]

指数泛函的矩可以显式求出，并且对一切实指数都有限。

#theorem[指数泛函的矩][
对每个 $mu in bb(R)$ 与 $t >= 0$，$A_t^((mu))$ 可积，且
$ bb(E)[A_t^((mu))] = cases((e^((2 mu + 2) t) - 1) / (2 mu + 2) & "若" mu != -1, t & "若" mu = -1). $
零漂移时
$ bb(E)[(A_t^((0)))^2] = (e^(8 t) - 4 e^(2 t) + 3) / 24, quad op("Var")(A_t^((0))) = (e^(8 t) - 6 e^(4 t) + 8 e^(2 t) - 3) / 24. $
对每个 $t > 0$ 与每个实指数 $p$（包括 $p < 0$），$bb(E)[(A_t^((mu)))^p]$ 有限且严格为正；这些矩只依赖于 $(mu, p, t)$，与布朗运动所在的概率空间无关。特别地，正矩随时间指数增长，$sqrt(t) bb(E)[(A_t^((0)))^2] -> infinity$（$t -> infinity$）。

对 $m > 0$ 记 $M_m(t) = bb(E)[(A_t^((mu)))^(-m)]$。则 $M_m$ 在 $(0, infinity)$ 上连续、单调不增且任意阶连续可微，并满足微分递推
$ frac(dif M_m, dif t)(t) = -m M_(m+1)(t) + 2 m (m - mu) M_m(t), quad M_m(t) <= t^(-m) e^((2 m abs(mu) + 2 m^2) t). $
]
#proof[一阶矩由布朗运动的指数矩逐点积分得到，其余各阶矩的公式与有限性由同一方法结合路径极值界得到。]

下面转向一维布朗运动相对于连续移动边界的首达问题。

#definition[移动边界的首达时与杀死转移密度][
设 $F : bb(R) -> bb(R)$ 连续，$x_0 < F(0)$。一维布朗运动的热核为 $G(t,x) = (2 pi t)^(-1/2) e^(-x^2 / (2t))$（$t > 0$），它满足 $partial_t G = frac(1,2) partial_(x x) G$。定义首达时
$ tau_F = op("inf") lr(\{ t >= 0 : x_0 + B_t >= F(t) \}). $
它是停时且严格为正；在 $tau_F < infinity$ 上有 $x_0 + B_(tau_F) = F(tau_F)$，且对 $s <= tau_F$ 有 $x_0 + B_s <= F(s)$。以 $nu_F$ 记 $tau_F$ 在有限首达事件上的分布，杀死转移密度定义为
$ p(t,x) = G(t, x - x_0) - integral_0^t G(t - s, x - F(s)) dif nu_F(s). $
]

#theorem[杀死密度的热方程与唯一性][
对一切 $t > 0$ 与 $x in bb(R)$ 有 $0 <= p(t,x) <= G(t, x - x_0)$，且 $x_0 + B_t$ 在生存事件 $lr(\{ t < tau_F \})$ 上的分布以 $p(t, dot)$ 为密度，因此
$ bb(P)(t < tau_F) = integral_(-infinity)^(F(t)) p(t,x) dif x. $
当 $x > F(t)$ 时，外侧 Fortet 恒等式给出 $p(t,x) = 0$。在区域 $lr(\{ 0 < t, x < F(t) \})$ 上，$p$ 联合连续、关于 $x$ 二阶连续可微，并满足
$ partial_t p = frac(1,2) partial_(x x) p. $
当 $t -> 0$ 时，$abs(p(t,x) - G(t, x - x_0)) <= C t$ 关于 $x$ 一致成立；若 $F$ 在 $[0,T]$ 上 Lipschitz，则 $p(t,x) <= C (F(t) - x)$，故 $p$ 的零延拓直到移动边界联合连续。移动区域上的抛物极大值原理与比较原理给出初边值问题的唯一性，从而满足上述条件且沿边界消失的古典解恰为 $p$。此外，首达时在 $(0,T]$ 上的分布具有 Lebesgue 密度 $-frac(1,2) partial_x p(tau, F(tau))$，即
$ bb(P)(tau_F <= t) = -frac(1,2) integral_0^t partial_x p(tau, F(tau)) dif tau. $
常值边界 $F equiv 1$、$x_0 = 0$ 时，$p(t,x) = G(t,x) - G(t, 2 - x)$。
]
#proof[密度表示与非负性来自沿首达时的强 Markov 分解；热方程与边界行为由热核的导数估计和积分号下求导得到，唯一性则由移动区域上的极大值原理给出。]

Azéma–Yor 停时是用过程自身的运行最大值定义的停时，其终端分布可以精确求出。

#theorem[Azéma–Yor 停时的终端分布][
设 $x_0 > 0$，$alpha > 1$，$M_t = op("max")_(0 <= s <= t) (x_0 + B_s)$，并令
$ tau_alpha = op("inf") lr(\{ t >= 0 : M_t / alpha <= x_0 + B_t \}). $
则 $tau_alpha$ 是停时且几乎必然有限；在 $tau_alpha < infinity$ 上有 $M_(tau_alpha) = alpha (x_0 + B_(tau_alpha))$，且 $x_0 + B_(tau_alpha) >= x_0 / alpha$。若 $0 < x_0 < m$，以 $tau_m$ 记 $x_0 + B$ 首达水平 $m$ 的时刻，则
$ bb(P)(tau_m <= tau_alpha) = (x_0 / m)^(alpha / (alpha - 1)). $
特别地，$x_0 + B_(tau_alpha)$ 服从参数为 $x_0 / alpha$ 与 $alpha / (alpha - 1)$ 的 Pareto 分布，$M_(tau_alpha)$ 服从参数为 $x_0$ 与 $alpha / (alpha - 1)$ 的 Pareto 分布。
]
#proof[取 $r = alpha / (alpha - 1)$，函数 $H_r(x,y) = (1 - r) y^r + r y^(r - 1) x$ 满足 $H_r(x,x) = x^r$ 与 $H_r(x, alpha x) = 0$；将 $H_r$ 作用于停止过程 $(x_0 + B_(t and tau_alpha), M_(t and tau_alpha))$ 并取期望，即得所述分布。]

最后考虑标准单位时长布朗游程。布朗运动首达正水平 $z$ 的时刻具有 Lévy 密度 $z (2 pi t^3)^(-1/2) e^(-z^2 / (2t))$；三维 Bessel 过程的转移密度可由三维布朗运动在原点处的杀死密度得到，它在二进网格上作 Markov 望远镜式展开并由单调收敛取极限，同时给出受限布朗桥三元组的 Radon–Nikodym 导数。

#theorem[布朗游程的骨架分布][
记标准单位时长布朗游程为 $cal(E)$。对 $0 < u_1 < ... < u_k < 1$，游程在 $u_1, ..., u_k$ 处的取值与相邻区间上最小值的联合分布具有显式 Lebesgue 密度，它由多区间生存概率的精确公式给出。游程的样本路径几乎必然在每个紧内区间上严格为正。进一步，由均匀时刻把区间分成 $k$ 段所得的各段最小值所确定的笛卡尔二叉树，在具有 $k - 1$ 个内部节点的二叉树上均匀分布。
]

== 布朗运动的首达、反射与抛物逼近

设 $(Omega, cal(F), P)$ 为概率空间，$W$ 为其上的一维布朗运动，样本轨道几乎必然连续。增量的偶数阶矩可以精确求出，
$ bb(E)[(W_t - W_s)^(2n)] = product_(k=1)^n (2k-1) abs(t-s)^n , $
这给出任意偶数阶的 Kolmogorov 连续性条件。此外 $W_t / t -> 0$（$t -> infinity$）几乎必然成立，而时间反演过程 $hat(W)_t = t W_(1/t)$（$t > 0$，并令 $hat(W)_0 = 0$）仍是一维布朗运动。

#definition[跑动最大值与首达时][对 $[0, infinity)$ 上的实值过程 $X$、时刻 $T >= 0$ 与水平 $a in bb(R)$，定义
$ M_T^X = op("sup")_(t in [0,T]) X_t , quad tau_a^X = op("inf") lr(\{ t >= 0 | X_t >= a \}) , $
其中永不达到时取 $tau_a^X = infinity$。若 $X$ 的轨道连续且 $X_0 <= a$，则
$ tau_a^X <= T <=> a <= M_T^X , $
而且轨道在 $tau_a^X$ 处恰好命中 $a$，并在此之前不超过 $a$。]

带漂移的布朗运动 $W_t^mu = mu t + W_t$ 在 $mu >= 0$、$a > 0$ 时几乎必然命中水平 $a$；若 $X$ 适应于滤流且轨道处处连续，则 $tau_a^X$ 是停时，$M_T^X$ 是可测随机变量。

#theorem[首达与反射的分布律][设 $a > 0$。对任意实漂移 $mu$ 与速率 $lambda >= 0$，
$ bb(E)[e^(- lambda tau_a^mu) bb(1)_(tau_a^mu < infinity)] = exp(a (mu - sqrt(mu^2 + 2 lambda))) . $
特别地，$mu = 0$ 时 $tau_a$ 服从 Lévy 分布，且对 $T > 0$ 有
$ P(tau_a <= T) = 2 P(W_T >= a) = P(abs(W_T) >= a) ; $
$mu > 0$ 时 $tau_a^mu$ 服从逆高斯分布，$bb(E)[tau_a^mu] = a / mu$，$"Var"(tau_a^mu) = a / mu^3$；$mu < 0$ 时 $P(tau_a^mu < infinity) = e^(2 mu a) < 1$。同时 $M_T^W$ 服从半正态分布，$bb(E)[M_T^W] = sqrt(2 T / pi)$。]

#theorem[零点处的零一律与符号振荡][由 $W$ 的自然滤流在 $t = 0$ 生成的零扩张 $sigma$-代数满足零一律：其中每个事件的概率为 $0$ 或 $1$，每个可测实随机变量几乎必然为常数。几乎必然地，对每个 $epsilon > 0$，$W$ 在 $(0, epsilon]$ 中取正值与负值各无穷多次，并有无穷多个零点；借助强 Markov 性，对任意几乎必然有限的停时 $tau$，同样的结论对平移后的过程 $W_(tau + t) - W_tau$ 成立。]

离散随机游走的持续性来自 Sparre Andersen 与 Feller 的时间反演对偶：步长分布对称且无原子时，$m$ 步部分和全为正的概率等于 $binom(2m, m) / 2^(2m)$。把这一精确结果转移到布朗运动的有限网格上，得到网格持续概率的比较不等式。

#proposition[有限网格上的持续概率][对有限网格 $t_1 < dots < t_n$，记 $p(t_1, dots, t_n) = P(W_(t_1) > 0, dots, W_(t_n) > 0)$。它不依赖于具体的布朗运动，并在缩放 $t_i |-> c t_i$（$c > 0$）下不变；删去格点、把网格整体右移或压缩后段增量，均不减小该概率。等距情形有精确值
$ p(1, dots, n) = binom(2n, n) / 2^(2n) , quad 1 / (2 sqrt(n)) <= p(1, dots, n) <= 1 / sqrt(2n + 1) , $
非等距网格也有由最大间距控制的同类上界。]

对 $s < t$，抛物倾斜量
$ H_(s,t)(W) = - (W_t - W_s) / 2 + 1 / (t - s) integral_s^t (W_u - W_s) dif u $
与端点值 $W_s$、$W_t$ 一起唯一确定 $[s, t]$ 上次数不超过 $2$ 的插值多项式。把 $[0, T]$ 等分为 $N$ 个单元并逐段拼接，便得到连续的逐段抛物逼近；粗细两级网格之间，增量与居中积分可逐轨道分解为细单元的增量与倾斜量。

#proposition[抛物逼近的高斯结构][记单元长度 $h = T / N$。各单元上的归一化增量 $(W_(t_(i+1)) - W_(t_i)) / sqrt(h)$ 与归一化倾斜 $sqrt(12) H_(t_i, t_(i+1)) (W) / sqrt(h)$ 构成相互独立的同分布标准正态族，并且整条残差过程 $u |-> W_u - B_u^N$ 与这有限个系数独立。残差的逐点方差在单元中点处等于 $h / 16$，且处处不超过 $h / 12$。]

作为反射原理的推论，
$ P(exists s in [0, h], abs(W_s) >= a) <= 4 exp(- a^2 / (2 h)) , $
并且 $W_s / s^2 -> 0$（$s -> infinity$）几乎必然。因此一致小球 $lr(\{ omega | forall s in [0, R], abs(W_s (omega)) < eta \})$ 以及围绕任一过零的 $C^1$ 确定性轨道的管道都有正概率；带线性漂移 $mu > 0$ 时，命中 $-h$ 的概率恰为 $e^(- 2 mu h)$。

平面布朗运动 $W_t = (W_(1,t), W_(2,t))$（两坐标独立）几乎必然连续，其增量服从中心各向同性高斯分布，故球概率可以精确写出：
$ P(norm(W_u - W_t) < r) = 1 - exp(- r^2 / (2 abs(u - t))) . $
内部不相交的区间上的增量相互独立；两个区间有正重叠时，联合球事件有由重叠长度与对称差长度控制的界。

#theorem[相关平面布朗运动与正交去相关][设 $rho in [-1, 1]$，$X$ 与 $Y$ 为联合高斯的布朗运动对，协方差为 $"cov"(X_t, Y_s) = rho min(t, s)$。若 $abs(rho) < 1$，则
$ B_t = (Y_t - rho X_t) / sqrt(1 - rho^2) $
仍是一维布朗运动。正交旋转保持不相关对；沿可预测的 $lr(\{0, 1\})$ 值过程在两个相关副本之间切换，仍得到相关平面布朗运动。]

在 $tau_b <= 1$ 的条件下，首达时具有密度 $f_b(s) = g_b(s) / (2 Q(b))$，其中 $g_b$ 为 Lévy 密度。区间权重 $P(u < tau_b <= v | tau_b <= 1)$ 沿单位区间的任意分割望远镜求和为 $1$，并有显式的上、下两侧包络；条件密度作为 $b$ 的函数只有一个交点，由此得到按阈值单调的加权和。强 Markov 性把这些密度估计转化为有限网格上的分解：击中之后越过其后各格点的概率，被两个显式和式夹住。

== 布朗运动的调和测度、格林势与分布函数

设 $bb(R)^d$ 赋予欧氏内积，$D subset.eq bb(R)^d$ 为开集。从 $x in D$ 出发的标准布朗运动记为 $(X_t)_(t >= 0)$，首次离开 $D$ 的时刻为 $tau_D$。

#definition[布朗调和测度][对 $x in D$，令 $omega_D^x$ 为退出点 $X_(tau_D)$ 的分布，即对 Borel 集 $A$ 有 $omega_D^x (A) = bb(P)^x (X_(tau_D) in A)$。对边界函数 $f$，随机 Dirichlet 算子定义为
$ (H_D f)(x) = integral f(z) dif omega_D^x (z). $
当 $D$ 有界时，$omega_D^x$ 是概率测度，并且在边界之外不赋任何质量。]

#theorem[停时调和再生与球的平均退出时间][设 $V subset.eq bb(R)^d$ 为有界开集，$u$ 在 $overline(V)$ 的邻域上调和，则 $(H_V u)(z) = u(z)$ 对每个 $z in V$ 成立。又对球 $B(c, R)$ 及 $x in B(c, R)$，
$ bb(E)^x [tau_(B(c, R))] = frac(R^2 - norm(x - c)^2, d). $
因此若 $D subset.eq B(0, R)$，则 $bb(E)^x [tau_D] <= R^2 / d$。]

#proof[对 $u(X_(t and tau_V))$ 应用可选停止定理即得再生性；球的情形利用 $norm(X_t - c)^2 - d t$ 是鞅来计算期望，再由区域包含关系比较退出时刻。]

#definition[格林核与格林紧权][设 $d >= 3$。记 $c_d = Gamma(d / 2 - 1) / (2 pi^(d / 2))$，牛顿核为 $N_d(z) = c_d norm(z)^(2 - d)$，区域 $D$ 上的格林核为 $G_D(x, y) = integral_0^infinity p_D(t, x, y) dif t$，其中 $p_D$ 是被杀死过程的转移密度。若对每个 $x in D$，函数 $y mapsto |w(y)| / norm(x - y)^(d - 2)$ 在 $D$ 上可积且其积分对 $x$ 一致有界，则称 $w$ 在 $D$ 上格林紧，并以 $norm(w)_D$ 记该上确界。]

#theorem[格林势的正则性][设 $d >= 3$，$D$ 为有界正则开集，$q$ 在 $D$ 上格林紧。则格林势
$ (G_D q)(x) = integral_D G_D(x, y) q(y) dif y $
在 $D$ 上连续，沿 $D$ 趋于任一边界点时趋于 $0$，并在分布意义下满足 $frac(1, 2) Delta (G_D q) = -q$。]

#proof[关键是 Hunt–Doob 减法公式 $G_D(x, y) = N_d(x - y) - bb(E)^x [N_d(X_(tau_D) - y)]$，它把牛顿核的奇性与调和部分分开；后一项由调和测度的边界性质控制，由此得到连续性与边界消失，分布恒等式则对光滑检验函数分部积分得到。]

#theorem[Feynman–Kac 边界表示与唯一性][设 $D subset.eq bb(R)^d$ 为有界开集，$d >= 3$，$q <= 0$ 在 $D$ 上格林紧，$phi$ 为边界上的有界 Borel 函数。令
$ (H_D^q phi)(x) = bb(E)^x [e_q(tau_D) phi(X_(tau_D)) ; tau_D < infinity], quad e_q(t) = exp(integral_0^t q(X_s) dif s). $
则 $H_D^q phi - H_D phi = G_D(q H_D^q phi)$。若 $D$ 正则，则 $H_D^q phi$ 是方程 $frac(1, 2) Delta u + q u = 0$ 的弱解；此外，满足同一弱方程并在同一控制函数下收敛到同一 Borel 边界数据的两个有界函数必相等。]

#proof[把 $e_q(tau_D)$ 按路径积分展开并作停时分解，即得边界值与格林势的 Duhamel 公式；弱解性质由格林势的分布恒等式给出，唯一性则由受控收敛的差消去引理得到。]

实直线上的分布函数是另一条线索。单调不减、右连续且在 $plus.minus infinity$ 处分别趋于 $0$ 与 $1$ 的函数 $F$ 称为分布函数，它恰是某个 Lebesgue–Stieltjes 概率测度的分布函数。

#definition[广义逆与分布函数距离][$F$ 的广义逆为 $Q_F (u) = inf lr(\{ x | u <= F(x) \})$，在 $u in (0, 1)$ 上满足 $Q_F (u) <= x <=> u <= F(x)$。对概率测度 $mu, nu$ 及其分布函数，Lévy 距离是使
$ F_mu (x - epsilon) - epsilon <= F_nu (x) <= F_mu (x + epsilon) + epsilon $
对一切 $x$ 成立的正数 $epsilon$ 的下确界；Cramér 距离为 $lr((integral (F_mu (x) - F_nu (x))^2 dif x))^(1/2)$。]

#theorem[随机化概率积分变换][设随机变量 $X$ 的律为 $nu$，$U$ 服从 $(0, 1)$ 上的均匀分布，且 $X$ 与 $U$ 独立。记 $F$ 为 $nu$ 的分布函数，$F(x^-)$ 为其左极限，则 $V = U F(X) + (1 - U) F(X^-)$ 在 $[0, 1]$ 上均匀分布。]

#proof[在 $X = x$ 的条件下，$V$ 在跳跃区间 $(F(x^-), F(x)]$ 上均匀分布，再用 Fubini 定理对 $X$ 的律积分即得 $bb(P)(V <= v) = v$。]

#theorem[多元分布函数收敛准则][设 $mu_i$ 与 $nu$ 为 $bb(R)^d$ 上的概率测度，联合分布函数为 $F_mu (x) = mu(lr(\{ y | forall k, y_k <= x_k \}))$。沿可数生成的滤子，$mu_i$ 弱收敛于 $nu$ 当且仅当 $F_(mu_i)(x) -> F_nu (x)$ 对 $nu$ 的每个边际连续点 $x$ 成立。]

#proof[必要性由弱收敛的 Portmanteau 定理给出；充分性先用容斥公式把半开盒子上的概率写成各角点处分布函数值的交错和，再利用边际连续点的稠密性逼近连续函数。]

#proposition[Gil–Pelaez 反演][对概率测度 $mu$、$x in bb(R)$ 与特征函数 $phi_mu$，
$ frac(1, 2) - frac(1, pi) lim_(epsilon -> 0^+, T -> infinity) integral_epsilon^T frac("Im"(e^(-i omega x) phi_mu (omega)), omega) dif omega = frac(mu((-infinity, x)) + mu((-infinity, x]), 2). $
在 $F_mu$ 的连续点处，右端等于 $F_mu (x)$。]

#proof[对截断区间应用 Fubini 定理把特征函数写成积分，再用 Dirichlet 积分的一致估计与控制收敛定理取极限。]

同样的框架还给出生存函数与半直线单调函数的广义逆、概率扭曲函数及其分位数等变性、对数凹分布函数的反危险率单调性，以及高斯律的 Kolmogorov–Smirnov 距离与 Lévy 集中函数估计等结论。

== 中心极限定理及其精化

弱收敛的论证以特征函数为枢纽。设 $E$ 为有限维实内积空间，沿任意可数生成的滤子，$E$ 上的概率测度弱收敛于 $mu$ 当且仅当其特征函数逐点收敛；当 $E = bb(R)^k$ 时，由 Cramér–Wold 装置只需检验一切线性组合的一维分布。特征函数对扰动稳定：若 $Y - X$ 可积，则 $abs(hat(mu)_Y(t) - hat(mu)_X(t)) <= norm(t) integral norm(Y - X) dif P$，$L^2$ 形式以二阶矩的平方根代替积分，故依概率收敛的误差项不影响极限。把它与双极限转移结合，许多具体情形可化归为独立和的经典定理。

#definition[Lindeberg 条件][设 $(X_(n j))_(j < k_n)$ 是概率空间 $(Omega_n, P_n)$ 上行内相互独立、均值为零的实随机变量三角阵。称它满足 Lindeberg 条件，若每个 $X_(n j)$ 平方可积，且对一切 $epsilon > 0$，
$ sum_(j < k_n) integral_(abs(X_(n j)) > epsilon) X_(n j)^2 dif P_n -> 0 quad (n -> infinity). $]

#theorem[Lindeberg–Feller 中心极限定理][若上述三角阵满足 Lindeberg 条件，且行二阶矩之和 $sum_(j < k_n) E[X_(n j)^2]$ 收敛于 $v >= 0$，则行和依分布收敛于 $cal(N)(0, v)$。]
#proof[在给定截断水平上用二阶 Taylor 余项比较 $exp(i t X_(n j))$ 与 $1 - frac(t^2, 2) X_(n j)^2$，Lindeberg 条件使尾部贡献一致地小，行和的特征函数遂趋于 $exp(-frac(t^2, 2) v)$，再由特征函数连续性定理得出结论。]

#theorem[Feller–Lévy–Lindeberg 等价][设行内相互独立、均值为零的平方可积三角阵的行二阶矩之和收敛于 $v$。则 Lindeberg 条件成立，当且仅当行和依分布收敛于 $cal(N)(0, v)$ 且行内最大方差 $max_(j < k_n) E[X_(n j)^2]$ 趋于零。]
#proof[充分性即上一定理。反向由特征函数的指数近似与确定性截断不等式得到：极限分布为高斯迫使 $sum_j integral_(abs(X_(n j)) > epsilon) X_(n j)^2$ 的平方平均部分消失，而最大方差趋于零排除单个大项。]

#theorem[鞅差阵中心极限定理][设 $(xi_(n j))_(j < k_n)$ 为平方可积的实鞅差阵。若 $max_(j < k_n) abs(xi_(n j))$ 依概率趋于零、可选二次变差 $sum_(j < k_n) xi_(n j)^2$ 依概率收敛于 $v$，且 $E[max_(j < k_n) xi_(n j)^2]$ 对 $n$ 一致有界，则行和依分布收敛于 $cal(N)(0, v)$。]
#proof[以可料停时截断后伸缩 McLeish–Brown 补偿指数过程，逐因子使用 $norm(exp(i u) - (1 + i u) exp(-frac(u^2, 2))) <= 2 abs(u)^3$，余项由最大项的渐近可忽略性与二次变差的收敛控制。]

对系数阵列 $a(n, k)$，令行生成多项式 $f_n(x) = sum_(k=0)^n a(n, k) x^k$，并记归一化系数 $p(n, k) = frac(a(n, k), f_n(1))$，其均值 $mu_n$ 与方差 $sigma_n^2$ 由 $f_n$ 在 $1$ 处的导数给出。

#theorem[Bender 局部极限定理][设 $f_n$ 最终为实根多项式、系数非负，且 $sigma_n^2 -> infinity$。则对 $k in bb(Z)$ 一致地有
$ sigma_n p(n, k) - phi(frac(k - mu_n, sigma_n)) -> 0, $
其中 $phi$ 为标准正态密度。]
#proof[实根性给出 Bernoulli 因子分解，于是 $sigma_n p(n, k)$ 由 $product_j psi_(p_j)(u \/ sigma_n) e^(-i k u)$ 在 $lr([-pi sigma_n, pi sigma_n])$ 上的 Fourier 反演表示；恒等式 $abs(psi_p(t))^2 = 1 - 2 p (1 - p) (1 - cos t)$ 提供全局 Gaussian 衰减，局部用三次累积量近似，三段估计合并即得一致界。]

取 $f_n(x) = (1 + x)^n$ 即得 de Moivre–Laplace 定理；对二项分布另有 Petrov 的非渐近局部极限定理，其误差为 $O(sigma^(-1))$，而多项分布的点质量有 $O(n^(-(r-1)/2))$ 的上界。

#theorem[一项 Edgeworth 展开][设独立同分布的实随机变量有有限三阶绝对矩，标准化和的分布函数为 $F_n$，共同分布的偏度为 $gamma_1$。若共同分布满足 Cramér 非格条件 $limsup_(t -> infinity) abs(hat(mu)(t)) < 1$，则
$ sup_z abs(F_n(z) - Phi(z) - frac(gamma_1, 6 sqrt(n)) (1 - z^2) phi(z)) = o(n^(-frac(1, 2))). $]
#proof[把 $n$ 重卷积的特征函数展开到 $n^(-frac(1, 2))$ 阶，用 Cramér 条件给出的谱隙控制远离原点部分的积分，再以 Esseen 型光滑不等式把特征函数的误差转成分布函数的一致误差。]

同一套特征函数与二次变差方法还给出：随机指标与更新过程停止的 Anscombe–Rényi 定理、完全随机化下有限总体的 Hájek 中心极限定理、平稳 $m$-相依序列的中心极限定理、联合可交换且联合离解阵列的中心极限定理、基于累积量的 Fréchet–Shohat 与 Soshnikov 定理、平稳高斯向量序列非线性泛函的中心极限定理、加权二进三角和的定量 Berry–Esseen 定理，以及带对数尾因子的对称稳定中心极限定理。

== 中心极限定理：鞅差阵列、稳定吸引域与极限分布的传递

设每一行给定概率空间 $(Omega_n, P_n)$ 及离散时间滤子 $(cal(F)_(n j))_j$。实值三角阵列 $(xi_(n j))_(j < k_n)$ 称为平方可积鞅差阵列，如果每个 $xi_(n j)$ 平方可积、关于 $cal(F)_(n (j+1))$ 可测，且关于 $cal(F)_(n j)$ 的条件期望为零。其行可料二次变差为 $V_n = sum_(j < k_n) E[xi_(n j)^2 | cal(F)_(n j)]$，逐轨道的平方和 $U_n = sum_(j < k_n) xi_(n j)^2$ 是行可选二次变差。鞅差的两两正交性给出 $E[(sum_(j < k_n) xi_(n j))^2] = E[V_n]$。以有界可料因子相乘仍得到鞅差阵列，其条件方差乘以该因子的平方；欧氏空间中的内积投影也保持这一结构。

#theorem[鞅差阵列的中心极限定理][设 $(xi_(n j))$ 为平方可积鞅差阵列，行和记为 $S_n = sum_(j < k_n) xi_(n j)$。若行最大跳跃依概率趋于零，可料二次变差 $V_n$ 依概率收敛到常数 $v >= 0$，并且条件 Lindeberg 条件成立，即对任意 $epsilon > 0$ 与 $delta > 0$，

$ P_n (delta <= sum_(j < k_n) E[xi_(n j)^2 bold(1)_{abs(xi_(n j)) > epsilon} | cal(F)_(n j)]) -> 0, $

则 $S_n$ 依分布收敛到方差为 $v$ 的中心正态分布。在滤子嵌套、极限方差随机而不稳定的场合，相应的自归一化形式是 $S_n / sqrt(U_n)$ 依分布收敛到标准正态分布。]

#proof[截断大跳跃后，条件 Lindeberg 条件把阵列化为有界跳跃情形；此时行和的特征函数由各步条件特征函数的乘积控制，可料二次变差的稳定化给出高斯极限。自归一化情形在嵌套滤子下先使随机方差稳定，再套用同一论证。]

这类结论对随机指标同样成立：由 Doob 的 $L^2$ 极大不等式，$tau_n / n -> 1$ 时 $M_(tau_n) / sqrt(tau_n)$ 与 $M_n / sqrt(n)$ 有相同的极限分布。对几乎必然收敛的平方可积有界鞅 $(M_n)$，在加权平方可和条件与一步条件期望几乎处处收敛时，尾级数 $n sum_(k >= 0) X_(n+k) / (n+k+1)^2$ 收敛到 $X_infinity$，由此得到尾部差 $sqrt(n)(M_n - M_infinity)$ 的几乎必然条件中心极限定理。

重尾情形需要另一套工具。设 $E$ 为有限维实内积空间，$alpha in (0, 2)$，$Gamma$ 为单位球面上的谱测度。

#definition[极正则变化尾][概率测度 $mu$ 称为具有指数 $alpha$、谱测度 $Gamma$ 的极正则变化尾，如果对每个 $x > 0$ 和每个谱边界为零的 Borel 集 $B$，

$ n mu (lr(\{ y : norm(y) > n^(1/alpha) x, y / norm(y) in B \})) -> Gamma(B) x^(-alpha). $]

#theorem[稳定吸引域的刻画][设独立同分布随机变量 $X_k$ 的公共分布为 $mu$。存在趋于零的中心化常数 $b_n$，使 $n^(-1/alpha) (sum_(k < n) X_k - n b_n)$ 依分布收敛到由 $(alpha, Gamma)$ 决定的稳定分布，当且仅当 $mu$ 具有指数 $alpha$、谱测度 $Gamma$ 的极正则变化尾。特别地，当 $alpha < 1$、或 $mu$ 对称、或 $alpha > 1$ 且均值为零时，不必中心化。]

#proof[充分性由三角形阵列的极限定理给出：极正则变化尾确定了 Lévy 测度的伸缩极限，截断协方差矩阵与截断漂移向量的极限由尾条件算出。必要性则把收敛后稳定律的极尾渐近式反推回 $mu$。]

稳定律本身由卷积幂的伸缩性质刻画：其 $n$ 重卷积幂等于按 $n^(1/alpha)$ 伸缩后的像测度，而二项伸缩恒等式对所有正数 $a, b$ 成立，当且仅当 $alpha != 1$ 或 $Gamma$ 的重心为零。零点邻域之外的淡收敛在消失的平移下不变，故中心化只影响小跳跃的漂移。一维时，若 $alpha in (1, 2)$ 且右尾渐近于 $c y^(-alpha)$、左尾可忽略，则 $n^(-1/alpha) sum_(k < n) X_k$ 收敛到均值为零的全偏稳定分布。

#theorem[一致分布函数收敛与极限的传递][实直线上，概率测度序列弱收敛到无原子的概率测度，当且仅当其分布函数之差的上确界趋于零。多元时，若极限的每个坐标边缘无原子，则弱收敛等价于下正象限分布函数的一致收敛。在有限维内积空间中，依分布收敛又等价于沿所有方向的内积投影依分布收敛。]

#proof[正方向由无原子性给出的一致连续性得到，反方向取有限个分点逼近即可；投影刻画是 Cramér–Wold 装置。]

借此，多元 Lindeberg–Feller 定理与平稳 $m$-相依序列的中心极限定理都归结为一维结论。范数空间中的随机 Delta 方法说，若 $r_n (Y_n - theta)$ 依分布收敛且 $g$ 在 $theta$ 处 Fréchet 可微，则 $r_n (g(Y_n) - g(theta))$ 收敛到导数作用下的极限；矩阵情形中，正定矩阵的平方根与求逆对极限连续，于是矩阵 Slutsky 定理与学生化白化给出多元正态极限。矩的收敛有两种保证：在某个 $L^q$（$q > p$）中最终一致有界的依分布收敛序列，其 $p$ 阶绝对矩收敛；矩母函数在原点邻域内逐点收敛时，分布与各阶矩同时收敛。

最后是几类具体的极限。平方可和的 Rademacher 级数几乎必然收敛；权重数组满足方差收敛与渐近正交时，$K$ 维 Rademacher 级数依分布收敛到独立高斯向量。独立均匀相位的单位圆增量之和经 $n^(-1/2)$ 归一化后依分布收敛到标准二维高斯分布。均匀单纯形顶点上的多项分布满足定量局部中心极限定理。对称分布的 Prawitz 光滑化不等式用特征函数的积分给出上尾概率的下界。乘性 $psi$-混合序列满足 $L^2$ 协方差不等式、尾部零一律与 Kolmogorov 两级数定理。

== 稳定收敛与三角阵列极限定理

设 $(Omega, cal(F), P)$ 为概率空间，$cal(G) subset.eq cal(F)$ 为子 $sigma$-代数。稳定收敛刻画的正是极限与 $cal(G)$ 中事件的关系。

#definition[稳定收敛][设 $X_i : Omega -> E$ 取值于可分度量空间，$l$ 为滤子，$kappa$ 为从 $Omega$ 到 $E$ 上概率测度的马尔可夫核。称 $X_i$ 沿 $l$ $cal(G)$-稳定收敛于 $kappa$，若对每个 $F in cal(G)$ 且 $P(F) > 0$，$X_i$ 在条件律 $P(dot | F)$ 下的推前测度弱收敛于测度 $A mapsto integral kappa(omega, A) P(dif omega | F)$。若 $kappa$ 为常值核，则称 $X_i$ $cal(G)$-混合收敛。]

取 $F = Omega$ 可知稳定收敛蕴含依分布收敛；把极限核换成与它 $P$-几乎处处相等且 $cal(G)$-可测的核，结论不变。

#theorem[稳定收敛的条件刻画与连续映射][设滤子 $l$ 可数生成。(1) $X_i$ 沿 $l$ $cal(G)$-稳定收敛于 $kappa$，当且仅当对每个 $F in cal(G)$、$P(F) > 0$，条件特征函数逐点收敛于 $kappa$ 对条件律的积分；在 $E = bb(R)$ 上，这又等价于条件分布函数在极限分布的每个连续点处收敛。(2) 若 $g : E -> E'$ 可测，且在 $integral kappa(omega, dot) P(dif omega)$ 几乎处处连续，则 $g(X_i)$ 沿 $l$ $cal(G)$-稳定收敛于核 $omega mapsto kappa(omega)∘g^(-1)$。]

#proof[对条件特征函数作截断逼近即可在可数生成的滤子下恢复条件律的弱收敛；连续映射部分则对每个条件律应用几乎处处连续的映射定理。]

三角阵列与鞅阵列的极限理论还需要不同测度空间上的一致可积性。

#definition[一致可积][设 $(Omega_i, P_i)$ 为一族测度空间，$X_i : Omega_i -> bb(R)$ 可积。称族 $(X_i)$ 一致可积，若对每个 $epsilon > 0$ 存在 $K >= 0$，使 $ integral_{abs(X_i) > K} abs(X_i) dif P_i <= epsilon $ 对一切 $i$ 成立。]

一致可积性对几乎处处相等、取绝对值、逐点控制与求和封闭，并蕴含一致的 $L^1$ 界与小测度控制；二阶矩一致有界即足以保证一致可积，四阶矩一致有界则保证平方族一致可积。Williams 定理断言：若 $(X_i)$ 在概率空间族上一致可积，则关于任意子 $sigma$-代数族的条件期望族仍一致可积；Vitali 定理则给出，一致可积且几乎处处收敛的序列必在 $L^1$ 中收敛。

在 $bb(R)^d$ 上，称 $m_n mu_n$ 远离零点半淡收敛于 $nu$，若对每个在零点某邻域上为零的有界连续函数 $f$，有 $ m_n integral f dif mu_n -> integral f dif nu $。这可由远离零点的 Borel 连续集上的测度收敛刻画，也可由带权有限测度的特征函数逐点收敛推出。

#definition[截断特征][经典的无穷可分特征为三元组 $c = (a, b, nu)$，其中 $a$ 为对称半正定矩阵，$b$ 为向量，$nu$ 为 $bb(R)^d$ 上的 Lévy 测度，截断函数取单位球的示性函数。其特征指数为
$ psi_c(u) = i lr(chevron.l u, b chevron.r) - 1/2 lr(chevron.l u, a u chevron.r) + integral (e^(i lr(chevron.l u, x chevron.r)) - 1 - i lr(chevron.l u, x chevron.r) 1_(norm(x) <= 1)) nu(dif x) . $
]

经典特征与光滑截断的三元组互为精确双射，且每个无穷可分概率测度有唯一的经典特征。对半径 $h > 0$，截断协方差 $a^(h)_(i j) = a_(i j) + integral_{norm(x) < h} x_i x_j nu(dif x)$ 半正定，修正漂移 $b^(h)$ 由 $b$ 加上或减去 $nu$ 在球壳 $h <= norm(x) <= 1$ 上的一阶矩得到，特征指数可在任意 $h$ 处精确分裂。

#theorem[三角阵列的卷积幂极限定理][设 $mu_n$ 为 $bb(R)^d$ 上的概率测度，$m_n -> infinity$，$c = (a, b, nu)$ 为经典特征。则卷积幂 $mu_n^("* " m_n)$ 弱收敛于 $c$ 对应的无穷可分律，当且仅当对某个（因而对每个）使球面 $nu$-零测的半径 $h > 0$：(i) $m_n mu_n$ 远离零点半淡收敛于 $nu$；(ii) 截断协方差逐元收敛，$ m_n integral_{norm(x) < h} x_i x_j dif mu_n -> a_(i j) + integral_{norm(x) < h} x_i x_j dif nu $；(iii) 截断漂移收敛，$ m_n integral_{norm(x) < h} x dif mu_n -> b^(h) $。]

#proof[依特征函数证明。截断展开把 $m_n (hat(mu)_n(u) - 1)$ 分解为线性漂移项、二次协方差项与关于 $nu$ 的积分项；条件 (i)–(iii) 与复指数的二阶 Taylor 估计给出它在每个闭球上一致收敛于 $psi_c(u)$，而 $m_n -> infinity$ 使卷积幂的特征函数趋于 $e^(psi_c(u))$，再由特征函数的唯一性定理得结论。]

若第 $n$ 行的 $m_n$ 个随机向量独立同分布、边缘律为 $mu_n$，则行和依分布收敛于该无穷可分律。行长 $m_n = n + 1$ 的 Bernoulli 阵列给出单位 Poisson 律，而 $m_n = 1$ 时两个方向均失效。

对于 $alpha in (0, 2)$ 的多元 $alpha$-稳定吸引域，谱测度 $Gamma$ 给出径向 Lévy 测度，即一维稳定 Lévy 测度与 $Gamma$ 的乘积在极坐标映射下的推前；相应的无穷可分特征为 $(0, kappa_alpha integral s dif Gamma, nu_(alpha, Gamma))$，其指数即多元稳定指数。尾条件 $r^alpha mu(lr(\{ y | norm(y) > r \})) <= M$ 推出重整化测度远离零点的淡收敛，以及一致的截断矩估计，例如 $ n integral_{norm(z) < delta} norm(z)^2 dif mu_n <= M / (1 - alpha / 2) delta^(2 - alpha) $；$alpha != 1$ 时另有相应的一阶矩界。适当的中心化向量满足 $b_n / n -> 0$。

#theorem[稳定 Slutsky 定理与稳定 Cramér–Wold 定理][设滤子 $l$ 可数生成。(1) 若 $X_i$ 沿 $l$ $cal(G)$-稳定收敛于 $kappa$，$Y_i$ 依概率收敛于 $cal(G)$-可测的 $Y$，则 $(X_i, Y_i)$ 沿 $l$ $cal(G)$-稳定收敛于核 $omega mapsto kappa(omega) times.o delta_(Y(omega))$；对连续映射 $g$ 有 $g(X_i, Y_i)$ 稳定收敛于相应的推前核。在 $bb(R)$ 上取乘、除运算即得随机尺度的传递，矩阵情形只需逐元依概率收敛。(2) 在有限维实内积空间上，$X_i$ 沿 $l$ $cal(G)$-稳定收敛于 $kappa$，当且仅当对每个 $u in E$，$lr(chevron.l u, X_i chevron.r)$ 沿 $l$ $cal(G)$-稳定收敛于 $u$ 诱导的像核；特别地，随机均值与随机协方差的高斯核的稳定收敛由一切一维投影刻画。]

#proof[(1) 把联合条件律分解为 $X_i$ 的条件律与集中于 $Y$ 的 Dirac 核，再应用连续映射定理。(2) 由一维投影的线性张成与特征函数唯一性。]

作为 (1) 的矩阵形式，若 $W_n$ 稳定收敛于零均值高斯核，协方差矩阵列依概率收敛于几乎处处正定的极限，则经矩阵平方根白化后的序列仍稳定收敛于相应的高斯核。

== Berry–Esseen 不等式与精确常数

设 $mu$ 为实直线上的概率测度，其分布函数记为 $F_mu(x) = mu((-infinity, x])$，特征函数记为 $phi_mu(t) = integral e^(i t x) dif mu(x)$，标准正态分布函数记为 $Phi$。对相互独立的实随机变量 $X_1, dots, X_n$，记 $mu_j = E[X_j]$，$sigma_j^2 = op("Var")(X_j)$，$B_n = sum_(j=1)^n sigma_j^2$，并设 $B_n > 0$；标准化和 $S_n = B_n^(-1/2) sum_(j=1)^n (X_j - mu_j)$ 是本节估计的对象。

#definition[Kolmogorov 距离][两个概率测度 $mu, nu$ 的 Kolmogorov 距离定义为 $d_K(mu, nu) = sup_(x in bb(R)) abs(F_mu(x) - F_nu(x))$。]

正态逼近的定量估计以特征函数在零点附近的展开为起点。若 $abs(x)^(n+1)$ 关于 $mu$ 可积，则 $phi_mu$ 在零点的 $n$ 阶 Taylor 多项式由各阶矩给出，余项不超过 $abs(t)^(n+1)/(n+1)!$ 乘以 $(n+1)$ 阶绝对矩；特征函数差的这一类估计也导出矩方法判据，即各阶矩收敛且偶数阶矩尾项消失时分布收敛。

#lemma[特征函数的三阶余项与模估计][设 $mu$ 为零均值、方差为 $sigma^2$ 的概率测度，且 $beta_3 = integral abs(x)^3 dif mu(x) < infinity$，则对每个 $t in bb(R)$ 有
$ norm(phi_mu(t) - (1 - sigma^2 t^2 / 2)) <= (1/6) beta_3 abs(t)^3 $
以及
$ norm(phi_mu(t)) <= exp(-sigma^2 t^2 / 2 + (2/3) beta_3 abs(t)^3). $
此外，对一切 $u in bb(R)$ 成立余弦上界 $cos u <= 1 - u^2 / 2 + c_* abs(u)^3$，其中 $c_* = 0.09917$。]

#proof[将 $e^(i t x)$ 展开到二阶并估计积分余项即得第一式。模的估计先作对称化，把模写成余弦的积分，再用 $cos u <= 1 - u^2/2 + abs(u)^3/6$ 逐次相乘；常数 $c_*$ 来自余弦的最优三次上界。]

#theorem[Berry–Esseen 不等式][设 $X_1, dots, X_n$ 相互独立、中心化且三阶绝对矩可积，则
$ d_K(cal(L)(S_n), cal(N)(0, 1)) <= 27 frac(sum_(j=1)^n E[abs(X_j - mu_j)^3], B_n^(3/2)). $
特别地，若各 $X_j$ 同分布且方差为 $sigma^2 > 0$，则右端等于 $27 beta_3 / (sigma^3 sqrt(n))$，其中 $beta_3 = E[abs(X_1 - mu_1)^3]$。]

#proof[由 Esseen 或 Prawitz 的平滑不等式，对带宽 $T > 0$，两个分布函数之差由 $integral_0^T norm(phi_(S_n)(t) - e^(-t^2/2)) / t dif t$ 与 $O(1/T)$ 阶的平滑误差控制。特征函数 $phi_(S_n)$ 是各因子特征函数之积，用加权的乘积望远镜不等式与上面的模估计，再取 $T$ 与 $B_n$ 同阶即可。]

把三阶矩换成分数阶矩，同样的方法给出 Katz–Petrov 不等式：若 $delta in (0, 1]$ 且各 $E[abs(X_j - mu_j)^(2+delta)]$ 有限，则
$ d_K(cal(L)(S_n), cal(N)(0, 1)) <= C frac(sum_(j=1)^n E[abs(X_j - mu_j)^(2+delta)], B_n^((2+delta)/2)), $
其中 $C$ 为显式常数；同分布时误差阶为 $n^(-delta/2)$，$delta = 1$ 即回到上面的经典情形。此时关键的解析输入是 $cos u <= 1 - u^2/2 + (1/2) abs(u)^(2+delta)$ 及其指数形式。存在重尾分布，其 $(2+delta)$ 阶矩有限而三阶矩无穷，说明这确是严格推广。

#proposition[Bikelis 非一致不等式][设各 $X_j$ 同分布，方差 $sigma^2 > 0$，且 $(2+delta)$ 阶绝对矩有限，其中 $delta in (0, 1]$，则对每个 $t in bb(R)$ 有
$ abs(P(S_n <= t) - Phi(t)) <= 10^6 frac(E[abs(X_1 - mu_1)^(2+delta)], sigma^(2+delta) n^(delta/2) (1 + abs(t))^(2+delta)). $]

#proof[对上尾作指数倾斜，用 Laplace 尾与分布函数的分部积分把尾概率改写为倾斜测度下的分布函数，再对倾斜后的和作一致的 Berry–Esseen 估计。]

若只假设二阶矩有限，则可在 $sigma sqrt(n)$ 的水平上截断：截断变量满足三阶矩条件，而高斯分布函数在伸缩与平移下满足 $abs(Phi(a x + b) - Phi(x)) <= 4 abs(a - 1) + abs(b)$（$a >= 1/2$），由此得到以截断三阶矩表示的 Osipov 不等式；存在二阶矩有限而三阶矩无穷的重尾例子落在其适用范围内。

#theorem[Shevtsova 精确常数][设各 $X_j$ 独立同分布、零均值、方差 $sigma^2 > 0$ 且三阶绝对矩有限，则
$ sup_(x in bb(R)) abs(P(S_n <= x) - Phi(x)) <= 0.4748 frac(beta_3, sigma^3 sqrt(n)). $]

#proof[按 $beta_3 / sqrt(n)$ 的大小分三个区域。大 Lyapunov 比的情形直接由 Cantelli 型的 Kolmogorov 界给出；渐近小比值的情形由特征函数展开的精细估计给出；中间区域则用定点区间算术与分支定界，对小样本量逐一验证，对大样本量在参数平面上作二叉剖分，并认证特征函数模的衰减界与平滑积分的上下界。]

#remark[][常数 $0.4748$ 的证明依赖余弦的三次上界、Rademacher 扰动界以及 Prawitz 核的极值性质；这些估计同时给出独立高斯和与 Rademacher 和等基本情形。]

== 中心极限定理的精细化：Edgeworth 展开、Fejér–Esseen 平滑与 Hilbert 空间情形

记 $phi(x)$ 为标准正态密度，$Phi$ 为其分布函数。一阶 Edgeworth 密度因子是 $psi_1(x) = (1 - x^2) phi(x)$。它是偶函数，在 $x = 1$ 与 $x = -1$ 处取零，导数为 $(x^3 - 3 x) phi(x)$，在实轴上一致有界 $abs(psi_1(x)) <= 1$，导数满足 $abs(psi_1'(x)) <= 2$，且全积分为零。给定三阶累积量 $kappa_3$、标准差 $sigma$ 与样本量 $n$，一阶 Edgeworth 逼近为

$ E_(kappa_3, sigma, n)(x) = Phi(x) + frac(kappa_3, 6 sigma^3 sqrt(n)) psi_1(x). $

当 $kappa_3 = 0$ 时它退化为 $Phi$，一般情形下是全局 Lipschitz 的连续函数。

设 $mu$ 为实轴上的概率测度，$hat(mu)$ 为其特征函数。称 $mu$ 满足 Cramér 条件，若对每个 $delta > 0$ 存在 $rho < 1$，使 $abs(t) >= delta$ 时恒有 $abs(hat(mu)(t)) <= rho$。由特征函数的共轭对称性，只需在正半轴上验证；该条件在非退化仿射变换与标准化下不变。绝对连续于 Lebesgue 测度的概率测度都满足它，特别是一切非退化均匀分布与非退化正态分布；Dirac 质量与 Rademacher 分布则不满足。

平滑工具是实轴上的 Fejér–sinc 核 $k_T(x) = frac(T, 2 pi) "sinc"^2 lr((T x / 2))$。对 $x != 0$ 有闭式 $k_T(x) = frac(1 - cos(T x), pi T x^2)$，并有余弦积分表示 $k_T(x) = pi^(-1) integral_0^T (1 - t/T) cos(t x) dif t$。当 $T > 0$ 时 $k_T$ 是概率密度，其中心化原函数 $K_T$ 满足 $K_T' = k_T$ 与 $abs(K_T(y)) <= 1/2$，尾部满足 $integral_(abs(y) > s) k_T(y) dif y <= frac(4, pi T s)$。对概率测度 $mu$、$nu$，分布函数之差与 $k_T$ 的卷积可由 Parseval–Fubini 恒等式写成区间 $[-T, T]$ 上的带限 Fourier 积分；结合空间上的斜率与单调性去平滑引理，得到 Esseen 平滑不等式：若 $F_nu$ 为 $M$-Lipschitz，且 $t mapsto norm(hat(mu)(t) - hat(nu)(t))/abs(t)$ 在 $[-T, T]$ 上可积，则 $F_mu - F_nu$ 的一致范数由其平滑像以及依赖于 $M$、$T$ 的误差项控制。将 Fourier 变换 $integral psi_1(z) e^(i t z) dif z = t^2 e^(-t^2/2)$ 代入同一恒等式，即得一阶 Edgeworth 修正项的 Fejér–Fourier 平滑不等式。

#theorem[一阶 Edgeworth 展开][设独立同分布实随机变量具有有限三阶矩与正方差，其共同分布满足 Cramér 条件。记 $F_n$ 为标准化部分和的分布函数，$kappa_3$、$sigma$ 分别为标准化变量的三阶累积量与标准差，则

$ sup_(x in bb(R)) abs(F_n(x) - E_(kappa_3, sigma, n)(x)) = o(n^(-1/2)). $]

#proof[将所求之差与 $k_T$ 卷积，用 Parseval–Fubini 恒等式化为 $[-T, T]$ 上的带限积分；代入特征函数在零点的展开并分离出 $kappa_3$ 的一次修正项，Cramér 条件给出高频部分的一致可积控制，最后用去平滑引理转回分布函数本身。]

该展开对任何特征函数形如 $(hat(mu)(t/sqrt(n)))^n$ 的测度序列都成立，并可改写为累积量形式，逐点版本是它的特例。条件不可去：对称的 Rademacher 变量不满足 Cramér 条件，沿偶数样本量在 $x = 0$ 处达不到 $o(n^(-1/2))$ 的精度。

另一条精细化路线是 Gauss 混沌的极限定理。设 $(X, Y)$ 为中心化、方差为一、相关系数为 $rho$ 的联合正态对，$H_n$ 为概率论 Hermite 多项式。

#lemma[Hermite 相关与收缩不等式][对任意 $m$、$n$ 有 $bb(E)[H_m(X) H_n(Y)] = delta_(m n) n! rho^n$。若 $(U, V)$ 是 $bb(R)^r times bb(R)^r$ 中具有标准乘积正态边缘的中心化联合正态对，$h_1, h_2 in L^2(gamma_r)$ 的 Hermite 展开不含零次与一次项，则 $abs(bb(E)[h_1(U) h_2(V)])$ 被 $rho^2 norm(h_1)_2 norm(h_2)_2$ 控制。]

Hermite 多项式本身可按部分匹配展开：$H_n(x) = sum_M (-1)^(abs(M)) x^(n - 2 abs(M))$，其中 $M$ 取遍 $n$ 个指标上两两不相交的二元组；代入乘积累积量恒等式，得到无自环的 Gauss–Hermite 累积量图公式，即联合累积量等于按无自环图对协方差乘积求和。对平方可和的相关函数，连通图剥离引理断言：若 $p >= 3$，边多重集的底图连通且每个顶点至少与两条边相关，则相应的 $p$ 重相关和以 $N^(-p/2)$ 的尺度趋于零。

#theorem[秩不低于二的 Hermite 多项式的中心极限定理][设 $Y_1, Y_2, dots$ 为中心化平稳 Gauss 向量序列，$Y_1$ 服从标准乘积正态分布，各分量间的交叉协方差平方可和。则总次数不低于二的多元 Hermite 多项式的任意有限线性组合的部分和依分布收敛于正态分布，其极限方差由交叉协方差的平方可和级数给出。]

#proof[用 Hermite 相关公式把部分和的方差写成协方差乘积的图求和；收缩不等式与连通图剥离引理使一切非成对的高阶图对极限无贡献，成对图则给出 Cesàro 意义下的方差收敛。]

最后考虑无穷维情形。

设 $H$ 为实内积空间，$(b_i)_(i in I)$ 为其标准正交基，$X_(n m)$（$m < k_n$）为取值于 $H$ 的三角阵。若每个有效项属于 $L^2$，且对每个 $i in I$ 与 $epsilon > 0$ 都有

$ sum_(m < k_n) integral_(abs(lr(chevron.l X_(n m), b_i chevron.r)) > epsilon) lr(chevron.l X_(n m), b_i chevron.r)^2 dif P_n -> 0, $

则称该三角阵满足逐坐标的 Hilbert 空间 Lindeberg 条件。范数型 Lindeberg 条件蕴含上述逐坐标条件；条件对几乎处处修改不变，严格阈值与弱阈值给出同一条件。

#theorem[Hilbert 空间三角阵 Lindeberg 中心极限定理][设 $H$ 为可分实 Hilbert 空间，$X_(n m)$ 为行内相互独立、中心化的三角阵，满足上述条件。若沿基 $(b_i)$ 的有限维坐标投影依分布收敛于有限维正态分布，且行二阶矩迹 $sum_(m < k_n) bb(E)[norm(X_(n m))^2]$ 收敛于迹类算子 $C$ 的迹，则行和依分布弱收敛于协方差为 $C$ 的中心化 Hilbert 空间 Gauss 分布。]

#proof[坐标投影的有限维正态收敛由经典 Lindeberg 定理给出；迹的收敛补上二阶矩的一致控制，从而保证行和的胎紧性，有限维分布与胎紧性合起来给出弱收敛。]

若 $C != 0$，则平方范数分布无原子，其分布函数连续且在 $[0, infinity)$ 上严格递增，因此平方范数 $norm(sum_(m < k_n) X_(n m))^2$ 的分布函数按 Pólya 定理一致收敛于极限分布函数。

== 格点局部极限定理与 Edgeworth 展开

记 $phi(x) = (2 pi)^(-1/2) e^(-x^2/2)$ 为标准正态密度。由整数特征在 $[-pi, pi]$ 上的正交性，整数值随机变量的点质量可由特征函数在该区间上的积分反演。

#definition[格点分布与最大跨度][设 $\mu$ 为 $bb(R)$ 上的 Borel 测度，$a, h in bb(R)$。若 $h > 0$ 且 $\mu$ 集中在格点集 $lr(\{ a + k h | k in bb(Z) \})$ 上，则称 $\mu$ 是平移为 $a$、跨度为 $h$ 的格点分布。若 $\mu$ 是平移为 $a'$、跨度为 $h'$ 的格点分布时总有 $h' <= h$，则称 $h$ 为 $\mu$ 的最大跨度。]

格点性在正仿射变换、中心化与 $n^(-1/2)$ 缩放、以及具有共同跨度的独立和之下保持。特征函数满足对偶周期相移
$ hat(mu)(t + 2 pi/h) = e^(2 pi i a/h) hat(mu)(t) $，
故 $abs(hat(mu))$ 以 $2 pi/h$ 为周期。若 $h$ 是最大跨度，则对 $0 < abs(t) < 2 pi/h$ 有 $abs(hat(mu)(t)) < 1$，并在每个紧集 $epsilon <= abs(t) <= M$（$M < 2 pi/h$）上一致小于 $1$。两个相邻格点具有正质量，或三个正质量格点的下标差互素，就足以保证最大跨度。若 $abs(x)^m$ 关于 $\mu$ 可积，则 $hat(mu)$ 为 $C^m$，且 $abs(hat(mu)^((r))(u)) <= integral abs(x)^r dif mu$（$r <= m$）。在格点上，以 $(i (a' + k delta))^m$ 乘点质量，等价于把 $e^(-i u (a' + k delta))$ 换成特征函数的 $m$ 阶导数来积分，此即格点上的分部积分。

累积量 $kappa_n(\mu)$ 由各阶矩按对数 Leibniz 递推定义：$kappa_0 = 0$，$kappa_1 = m_1$，$kappa_2 = m_2 - m_1^2$，$kappa_3 = m_3 - 3 m_2 m_1 + 2 m_1^3$；当矩母函数在 $0$ 的邻域内有限时，它与通常的累积量一致。若概率测度 $\mu$ 满足 $abs(x)^s in L^1(\mu)$，则主值对数特征函数在 $0$ 处为 $C^s$，其 $j$ 阶导数在 $0$ 处等于 $i^j kappa_j$，从而
$ log hat(mu)(t) = sum_(j=1)^s kappa_j/j! (i t)^j + o(abs(t)^s) $。

#definition[Edgeworth 多项式与近似密度][设 $(gamma_r)_(r>=2)$ 为实数序列，$P_ell(X)$ 为形式幂级数 $exp(sum_(r>=2) gamma_r/r! X^r)$ 的 $ell$ 次齐次分量。设 $"He"_d$ 为概率论 Hermite 多项式，$Q_ell(x) = sum_d c_d "He"_d(x)$，其中 $P_ell(X) = sum_d c_d X^d$。阶 $s$、样本量 $n$ 的 Edgeworth 近似密度与近似特征函数分别为
$ f_(s,n)(x) = phi(x) (1 + sum_(ell=1)^(s-2) Q_ell(x) n^(-ell/2)) $
与
$ hat(f)_(s,n)(u) = e^(-u^2/2) (1 + sum_(ell=1)^(s-2) P_ell(i u) n^(-ell/2)) $。]

这里 $P_0 = 1$，$P_1 = (gamma_3/6) X^3$，$P_ell$ 的次数不超过 $3 ell$，$ell >= 1$ 时 $P_ell(0) = 0$，且出现的单项式 $X^d$ 满足 $ell + d$ 为偶数；相应地 $Q_1(x) = (gamma_3/6)(x^3 - 3 x)$。所依据的是 Hermite–Gaussian 恒等式
$ integral "He"_j(x) phi(x) e^(i u x) dif x = (i u)^j e^(-u^2/2) $，$ integral x^r phi(x) e^(i t x) dif x = i^r "He"_r(t) e^(-t^2/2) $，
以及 $e^(-u^2/2)$ 的 $m$ 阶导数等于 $(-1)^m "He"_m(u) e^(-u^2/2)$。于是 $f_(s,n)$ 与 $hat(f)_(s,n)$ 互为 Fourier 变换，二者及其各阶导数（多项式加权）可积，并有 $m$ 次分部积分
$ (i x)^m f_(s,n)(x) = (2 pi)^(-1) integral e^(-i u x) hat(f)_(s,n)^((m))(u) dif u $。
复合指数的高阶导数由完全指数 Bell 多项式给出：若 $g$ 在 $u$ 处为 $C^m$，则 $e^g$ 的 $m$ 阶导数等于 $B_m(g'(u), dots, g^((m))(u)) e^(g(u))$，且 $abs(B_m) <= m! (1 + B)^m$。

#theorem[格点局部中心极限定理][设 $(Omega, P)$ 为概率空间，$S_n : Omega -> bb(Z)$ 可测，$m in bb(R)$，$v > 0$。若中心化并重标度后的特征函数逐点收敛于 $e^(-v t^2/2)$，且在远离原点的区域上一致收缩，则
$ lim_(n -> infinity) sup_(x in bb(Z)) abs( sqrt(n) P(S_n = x) - (2 pi v)^(-1/2) e^(-(x - n m)^2/(2 n v)) ) = 0 $。
参数 $m$ 与 $v$ 由这一性质唯一确定；$m = 0$ 时即为中心化的情形。]

证明的思路是把点质量的反演积分与高斯密度的 Fourier 表示相减，内区用原点处的 Taylor 展开控制，外区与尾部用一致次单位收缩控制。独立同分布整数值随机变量具有有限三阶绝对矩且在两个相邻整数上有正质量（跨度为 $1$ 的充分条件）时满足上述假设，Petrov 的定理则给出加权卷积的相应结论。常值零序列显然不满足该定理；公平 $\pm 1$ 随机游走虽有界且方差为正，却因 $S_n$ 与 $n$ 恒同奇偶而失败。懒惰对称随机游走（步长 $-1, 0, 1$，概率 $1/4, 1/2, 1/4$）与公平 Bernoulli 游走（均值 $1/2$、方差 $1/4$）分别满足中心化与带漂移的版本。

#theorem[格点 Edgeworth 局部中心极限定理][设独立同分布随机变量序列的共同分布是中心化、单位方差的最大跨度格点分布，$delta$ 为标准化后的跨度，且 $abs(x)^s$ 可积，$s >= 2$。记 $x_(n,k)$ 为标准化后第 $k$ 个格点的位置。则
$ n^((s-1)/2) sup_(k in bb(Z)) (1 + abs(x_(n,k))^s) abs( sqrt(n) P(S_n = x_(n,k)) - delta f_(s,n)(x_(n,k)) ) -> 0 $。]

证明的思路是：在内区 $[-epsilon_0 sqrt(n), epsilon_0 sqrt(n)]$ 上把特征函数的 $n$ 次幂及其各阶导数与截断累积量指数作 $L^1$ 比较，外区与尾部用次单位区域的导数界和指数衰减处理，再经 Fourier 反演与格点分部积分转回点质量。Rademacher 分布（平移 $-1$、最大跨度 $2$、前四阶累积量 $0, 1, 0, -2$）给出 $s = 3$ 的实例，其偏差一致为 $o(n^(-1))$。

#theorem[鞍点 Edgeworth 展开][设格点剖面 $\mu_w : bb(Z) -> bb(R)$ 的累积量调制双边 Laplace 变换在水平带 $beta_1 < "Re" z < beta_2$ 上以多项式速率局部一致收敛，极限幅值为 $W_oo$，极限累积量生成函数为 $phi.alt$。设 $K subset (beta_1, beta_2)$ 为紧区间，$r in bb(N)$。则当 $w -> infinity$ 时
$ sup_(k in bb(Z), beta in K) abs( mu_w(k) - W_oo(beta) e^(-x(k, beta)^2/2)/(sigma(beta) sqrt(2 pi w)) (1 + sum_(j=1)^r G_j(x(k, beta); beta) w^(-j/2)) ) = o(w^(-r/2)) $，
其中 $sigma(beta) = sqrt("Re" phi.alt'' (beta))$，$x(k, beta) = (k - w "Re" phi.alt' (beta))/(sigma(beta) sqrt(w))$。]

鞍点多项式 $P_j(Z; beta)$ 由重标度鞍点被积函数的第 $j$ 个 Taylor 系数给出，次数不超过 $3 j$，$W_oo(beta) != 0$ 时 $P_0 = 1$；$G_j$ 由把 $P_j$ 中的 $Z^m$ 换成 $"He"_m$ 得到。证明的思路是把点质量写成双边 Laplace 变换的 Fourier 反演，在鞍点处作 Taylor 展开，用复圆盘上的 Cauchy 余项估计控制误差，并把多项式型的 Gaussian Fourier 积分整体求值。取 $phi.alt = exp$ 与未归一化的 Poisson 剖面 $\mu_w(k) = w^k/k!$（$k >= 0$，其余为 $0$），其双边 Laplace 变换恰为 $exp(w e^z)$；在任意有界区间上该剖面满足全部假设，给出任意阶展开的非退化实例。此外，均匀取值于 $lr(\{0, 1, dots, n-1\})$（$n >= 2$）的 $D$ 个独立同分布变量之和满足带漂移的局部极限定理，均值为 $(n-1)/2$、方差为 $(n^2-1)/12$；特别地
$ sqrt(D) n^(-D) abs(lr(\{ x in lr(\{0, dots, n-1\})^D | sum_(i=1)^D x_i = floor((n-1) D/2) \})) -> (pi (n^2-1)/6)^(-1/2) $。

#proposition[有界鞅差序列的 $L^4$ 归约][设 $(\xi_j)_(j<m)$ 是关于滤子的 $epsilon$-有界鞅差序列，$epsilon > 0$。则其和与标准正态分布的 Kolmogorov–Smirnov 距离，不超过某个具有确定性单位可预测二次变差的 $epsilon$-有界鞅差序列的相应距离，再加上由四阶矩控制的显式误差项。]

归约所用的工具是高斯分布的扰动不等式：尺度比较 $abs(Phi(s x) - Phi(x)) <= 2 abs(s - 1)$，乘法与加法的 Kolmogorov–Smirnov 扰动界，以及在 $L^2$ 扰动中取阈值 $delta = (integral U^2 dif P)^(1/3)$ 得到的优化界；四阶矩误差由显式的 Burkholder–Rosenthal 型不等式控制。

== 特征函数的光滑性、矩与解析延拓

#definition[特征函数、复变换与指数可积集][
设 $mu$ 为 $bb(R)$ 上的有限 Borel 测度。定义其特征函数与复 Laplace–Fourier 变换为
$ phi_mu(t)=integral_(-infinity)^infinity e^(i t x) dif mu(x), quad M_mu(z)=integral_(-infinity)^infinity e^(i z x) dif mu(x) $，
其中 $t in bb(R)$，$z in bb(C)$。二者在实轴上重合。指数可积集
$ cal(E)(mu)=lr(\{a in bb(R) | integral_(-infinity)^infinity e^(a x) dif mu(x)<infinity\}) $
由使指数矩有限的实参数组成。
]

原点处特征函数的光滑程度控制着矩的有限性。其基本工具是逐点极限
$ (1-cos(t x))/t^2 -> x^2/2 $，对非负函数族应用 Fatou 引理即可把原点处的二阶可微性转换为二阶矩的有限性。

#theorem[原点处的光滑性与矩的存在性][
设 $mu$ 为 $bb(R)$ 上的有限测度。若 $phi_mu$ 的实部在 $0$ 处二阶连续可微，则 $mu$ 具有有限二阶矩；若 $phi_mu$ 在 $0$ 处 $2k$ 阶连续可微，则 $mu$ 具有有限 $2k$ 阶矩。特别地，若 $phi_mu$ 在 $0$ 处光滑，则每个单项式 $x^m$ 都关于 $mu$ 可积，$phi_mu$ 在整个 $bb(R)$ 上光滑，并且在 $0$ 处成立导数—矩公式
$ phi_mu^((m))(0)=i^m integral_(-infinity)^infinity x^m dif mu(x) $。
]
#proof[
二阶情形由上述非负函数的 Fatou 引理给出；高阶情形对 $1-cos(t x)$ 的 Taylor 展开作同样处理，并结合归纳。光滑情形下各项估计一致成立，于是可以逐阶积分号下求导，得到导数—矩公式；整体光滑性则由导数的显式表达推出。
]

矩的增长速度进一步决定特征函数是否唯一决定测度。

#corollary[阶乘增长界、矩决定性与退化情形][
设 $mu$ 为有限测度。若存在 $C,r>0$，使对每个 $k in bb(N)$ 都有
$ integral_(-infinity)^infinity x^(2k) dif mu(x) <= C (2k)!/r^(2k) $，
则存在 $a>0$ 使 $e^(a abs(x))$ 关于 $mu$ 可积。若 $mu$ 与 $nu$ 为有限 Borel 测度，$phi_mu$ 在 $0$ 处光滑，$0$ 属于 $cal(E)(nu)$ 的内部，且两个特征函数在 $0$ 处的各阶导数都相等，则 $mu=nu$。若概率测度 $mu$ 的特征函数在 $0$ 处二阶连续可微且二阶导数为零，则 $mu$ 是 $0$ 处的点质量；相应地，概率空间上特征函数满足同样条件的实随机变量几乎处处为零。
]
#proof[
阶乘增长界使矩级数在某个正半径内收敛，从而得到指数可积性。在 $0$ 附近由导数相等得到两个复变换在一条水平带内重合，再由解析函数的唯一性以及特征函数决定测度这一基本事实推出 $mu=nu$。退化情形中二阶矩为零，测度只能集中在原点。
]

圆值映射的相位提升为研究满足特殊对称关系的特征函数提供了表示工具。

#proposition[圆值映射的连续相位提升][
设 $u:bb(R)->bb(C)$ 连续，$norm(u(t))=1$ 且 $u(0)=1$。则存在唯一的连续函数 $rho:bb(R)->bb(R)$，使得 $rho(0)=0$ 且
$ u(t)=e^(i rho(t)) quad (t in bb(R)) $。
若 $u$ 还满足共轭对称 $u(-t)=overline(u(t))$，则 $rho$ 是奇函数。
]
#proof[
指数映射是圆周的覆盖映射，沿实轴连续提升并规范化 $rho(0)=0$ 即得存在性与唯一性。共轭对称使 $t |-> -rho(-t)$ 成为同一规范下的提升，由唯一性得奇性。
]

#example[相位表示与归一化的必要性][
对任意连续奇函数 $rho$，$phi(t)=(1+e^(i rho(t)))/2$ 满足
$ phi(t)phi(-t)=(phi(t)+phi(-t))/2 $。
反过来，满足 $phi(0)=1$ 的连续共轭对称映射 $phi$ 解此方程，当且仅当它具有上述形式，其中 $rho$ 为满足 $rho(0)=0$ 的连续奇函数。归一化条件 $phi(0)=1$ 不可省略：常零映射也满足该方程，却不能写成这种形式。取 $rho(t)=2 arctan(t/lambda)$，则当 $lambda>0$ 时
$ (1+e^(i rho(t)))/2=frac(lambda, lambda-i t) $，
这正是指数分布的特征函数。
]

特征函数在无穷维空间上同样具有有限维决定性，关键在于指数映射的 Lipschitz 界。

#theorem[连续函数空间上的唯一性与 $L^2$ 稳定性][
设 $Y$ 为局部紧且第二可数的拓扑空间。若 $C(Y,bb(R))$ 上的两个 Borel 概率测度，对所有有限个点 $y_1,dots,y_n in Y$ 与实数 $t_1,dots,t_n$ 给出的有限维评价特征函数都相等，则这两个测度相等。同一结论对 $C(X,C(Z,bb(R)))$ 成立，其中 $X$ 与 $Z$ 均为局部紧且第二可数的拓扑空间。此外，指数映射 $u -> e^(i u)$ 是 $1$-Lipschitz 的，因此对概率空间上的实可测函数 $f,g$ 有
$ norm(integral e^(i f) dif mu-integral e^(i g) dif mu)<=sqrt(integral (f-g)^2 dif mu) $。
]
#proof[
有限维评价生成的代数分离连续函数，由 Stone–Weierstrass 定理与测度扩张的唯一性得到结论。稳定性估计则由逐点界 $norm(e^(i u)-e^(i v))<=abs(u-v)$、积分的三角不等式与 Cauchy–Schwarz 不等式推出。
]

最后考虑特征函数向复平面的延拓。指数可积集在原点附近非空时，复变换自动在一条水平带内全纯。

#theorem[解析带延拓、脊不等式与 Marcinkiewicz 定理][
设 $mu$ 为 $bb(R)$ 上的概率测度。若 $phi_mu$ 可解析延拓到半径 $r>0$ 的开圆盘，则 $(-r,r) subset cal(E)(mu)$，$M_mu$ 在水平带
$ lr(\{z in bb(C) | abs(op("Im") z)<r\}) $
上全纯，并在该圆盘内与所给的解析延拓重合。反之，只要 $(-r,r) subset cal(E)(mu)$，$M_mu$ 就在这条带内全纯。进一步，若 $-op("Im") z in cal(E)(mu)$，则成立脊不等式
$ abs(M_mu(z))<=integral_(-infinity)^infinity e^(-(op("Im") z) x) dif mu(x) $。
Marcinkiewicz 定理：若存在复系数多项式 $P$，$P(0)=0$，使 $phi_mu(t)=e^(P(t))$，则 $P$ 的次数不超过 $2$。
]
#proof[
带内全纯性由被积函数的一致控制与积分号下求导得到，圆盘上的重合则由解析函数的唯一性。脊不等式来自逐点取模 $abs(e^(i z x))=e^(-(op("Im") z) x)$。Marcinkiewicz 定理则结合带内的增长估计与指数多项式的增长阶限制，迫使 $P$ 只能是至多二次的多项式。
]

== 概率组合学中的若干基本工具

设 $alpha$ 为 $M$ 元集合，独立地、有放回地从中均匀抽取。$i$ 次抽取恰好出现 $k$ 个不同元素的概率为 $frac(M(M-1) dots.c (M-k+1) S(i,k), M^i)$，其中 $S(i,k)$ 为第二类 Stirling 数。由此得到：$i$ 次抽取后不同元素个数的期望为 $M(1 - (1 - 1/M)^i)$；集齐 $r$ 种元素所需次数的期望为 $M(H_M - H_(M-r))$，其中 $H_M = sum_(j=1)^M 1/j$，特别地集齐全部元素需要 $M H_M$ 次。

#theorem[集邮者问题的极限律][设 $n -> infinity$。若 $(r_n - n log n)/n -> c$，则 $r_n$ 次抽取后仍未集齐全部 $n$ 种元素的概率趋于 $1 - exp(-e^(-c))$；若 $(r_n - n log n)/n -> -c$，则集齐全部元素的概率趋于 $exp(-e^(-c))$。]

#proof[未出现某元素这一事件的概率为 $(1-1/n)^(r_n)$，其并界给出指数上界 $n e^(-r_n/n)$，奇数阶 Bonferroni 和给出同阶的下界；代入 $r_n = n log n + c n + o(n)$ 并取极限即得所述两式。]

在有限顶点集上，带参数的指数族给出随机图的一般框架。

#definition[指数随机图模型][设 $mu$ 为简单图上的非负基准权，$T_1, dots.c, T_d$ 为图上的实值统计量，$theta in bb(R)^d$ 为自然参数。令权 $w(G) = exp(sum_(i=1)^d theta_i T_i(G)) mu(G)$，配分函数 $Z = sum_G w(G)$。当 $Z > 0$ 时，图的概率质量定义为 $w(G)/Z$。]

独立边模型是其中的特例：给定对称矩阵 $P = (p_(u v))$，各条边独立地以概率 $p_(u v)$ 出现，图 $G$ 的质量为 $product_(e in E(G)) p_e product_(e in.not E(G)) (1 - p_e)$。取常值 $p$ 即得二项随机图，按社群取常值得到随机块模型，取 $p_(u v) = sigma(chevron.l z_u, z_v chevron.r)$ 则得到 logistic 随机点积图。把边集换成非对角的有向序对便得到二项随机有向图，其弧指示变量相互独立，正向与反向弧数相互独立且服从二项分布；限制在完全二部图的边集上则得到二部随机图，交换两部是保测变换，度与公共邻域的偏差有乘法 Chernoff 界。

#proposition[非齐次随机图的度集中][设非负权 $w_1, dots.c, w_n$ 满足 $w_i w_j <= sum_k w_k$，并令边 $(i,j)$ 独立地以概率 $w_i w_j / (sum_k w_k)$ 出现。则各边指示变量相互独立，顶点 $i$ 的期望度为 $w_i$ 减去对角项，且全部顶点的度同时集中在各自期望附近。]

#proof[与固定顶点相邻的边指示变量独立，Chernoff 界给出单点偏差的指数估计；对所有顶点取并界即得同时集中。]

反集中不等式刻画符号和或子集和落在一点或一小区间内的概率。

#theorem[Littlewood–Offord 型不等式][在均匀 Boolean 立方体 $lr(\{0,1\})^n$ 上，对任意非零向量 $v in bb(R)^n$ 与任意 $a in bb(R)$，有 $bb(P)(sum_j x_j v_j = a) <= 1/sqrt(abs(op("supp") v))$。更一般地，若任意 $k$ 个坐标的绝对值之和至少为 $alpha$，则符号和落在任一长度为 $alpha$ 的开区间内的概率不超过 $2^(-n)$ 乘以 Pascal 三角第 $n$ 行中 $k$ 个最大的二项式系数之和。]

#proof[使和取固定值或落入固定区间的立方体顶点构成不含长度 $k+1$ 的严格递增链的集合族，由 Erdős 的无链 Sperner 定理控制其基数；$k=1$ 时即经典的 Sperner 定理。]

偏差较大的坐标使上述界进一步加强：若向量具有 $S$ 个尺度比恒定的几何尺度或 $S$ 个不同的十进制量级，则其符号和的最大点质量随 $S$ 指数衰减；在坐标概率属于 $[1/3, 2/3]$ 的偏置立方体上，该概率不超过 $(2/3)^((S+1)/2)$。另一类工具是集中函数：对概率测度 $mu$ 与 $h > 0$ 令 $Q(mu,h) = sup_x mu((x, x+h])$，则 $0 < Q(mu,h) <= 1$，$Q$ 关于 $h$ 单调，并在平移、反射、伸缩与卷积下不变或压缩；取 $m$ 个均匀分位点作离散化，所得测度 $mu_m$ 的分布函数误差不超过 $1/m$，且 $abs(Q(mu_m,h) - Q(mu,h)) <= 2/m$。

#theorem[局部引理][设 $(A_i)_(i in J)$ 为可测事件，$D$ 为其依赖有向图，即 $A_i$ 与所有不指向 $i$ 的事件独立。若存在 $x_i in [0,1)$ 使 $bb(P)(A_i) <= x_i product_(j in N^+(i)) (1 - x_j)$，则 $bb(P)(inter.big_(i in J) A_i^c) > 0$。若各事件概率不超过 $p$、出度不超过 $d$，则 $e p (d+1) <= 1$ 或 $4 p d <= 1$ 即足够。]

#proof[对非邻接事件归纳，从补集的有限交中分离出 $A_i$，得到条件概率不超过 $x_i$ 的 Spencer 界；取遍所有事件即得正概率。]

作为应用，若超图每条边至少含 $k$ 个顶点、至多与 $d$ 条其他边相交，且 $e(d+1) <= 2^(k-1)$，则存在二染色使每条边均非单色；对独立 Bernoulli 变量定义的子集包含事件族，“无一发生”的概率有由集合概率与重叠量给出的 Janson 型指数上界。

#theorem[局部弱收敛与连通分支][设有限局部有限多重图序列 $(G_n)$ 依概率局部收敛到根图空间上的概率测度 $mu$。则每顶点的连通分支数依概率收敛到 $integral abs(C(o))^(-1) dif mu$，且对任意 $epsilon > 0$，最大连通分支的顶点数超过 $(mu(abs(C(o)) = infinity) + epsilon) abs(V(G_n))$ 的概率趋于 $0$。]

#proof[图的连通分支数恒等于各顶点所在分支大小倒数之和，故分支密度是根图泛函的经验平均；分支大小的尾部事件只依赖有限半径的球，局部收敛给出其概率极限。]

其余工具各有其用：差分方程方法把满足漂移与方差条件的离散过程与微分方程的解作高概率比较；解耦不等式把事件概率的 $2^r$ 次幂控制为原事件与某个替换事件同时发生的概率；子集和的零阶 Rényi 熵不超过无穷阶熵的两倍，常数 $2$ 不可改进；独立标记模型中用 $s$ 比特消息恢复 $t$ 个标记元素的成功概率不超过 $2^s p^t$；优先连接模型按度数加权逐步生成多重图。

== 球盒模型与二项随机图

把 $r$ 个可区分的球独立均匀地投入 $V$ 个可区分的盒子，一次投掷由映射 $f : lr(\{ 1, dots, r \}) -> lr(\{ 1, dots, V \})$ 描述。称恰被一个球命中的盒子为单盒；单盒按盒号递增排列，名次自 $0$ 起算。占用盒数是 $f$ 的像的基数：它不超过 $V$，取到 $V$ 当且仅当 $f$ 为满射，而单盒数不超过 $min(r, V)$。单盒数恰为 $s$ 的概率有精确的容斥表达式，由此得到固定球占据单盒名次 $k$ 的边缘概率，以及它落入前 $K$ 个名次的概率。

#definition[占用概率][设 $N$ 个球独立均匀地投入 $M$ 个盒子，以 $X$ 记占用盒数，并令 $ P(N, M, K) = bb(P)(X <= K) $。逐个加球给出递推 $ P(N-1, M, K) (min(K, M))/M <= P(N, M, K) $，满射计数则给出展开
$ P(N, M, K) = sum_(i=0)^K binom(M, i) (i/M)^N P(N, i, i) $。]

#theorem[占用数的期望与尾部][设 $M >= 1$。则
$ bb(E)[X] = M (1 - ((M-1)/M)^N) >= M (1 - e^(-N/M)) $。
改变一个球的落点至多使 $X$ 改变 $1$，故有界差分不等式给出以该均值为中心的指数型下尾界；若 $ bb(E)[X] <= K $，则反方向有 $ 1/(K+1) <= P(N, M, K) $。]

#proof[对每个盒子取“被命中”的指示变量并求和即得均值公式；下尾界是 $N$ 个坐标、差分常数为 $1$ 的有界差分不等式，下界则由 $ bb(E)[X] >= (K+1) bb(P)(X > K) $ 整理而得。]

#theorem[占用概率的大偏差率][设 $c > 0$，$delta in (0, 1)$，$N_M / M -> c$ 且 $K_M / M -> delta$。则
$ lim_(M -> infinity) -(1/M) op("log") P(N_M, M, K_M) = f(c, delta) $，
其中当 $delta <= 1 - e^(-c)$ 时，$r in (delta, 1]$ 是方程 $ 1 - e^(-c/r) = delta/r $ 的唯一解，以 $H$ 记二元熵函数，
$ f(c, delta) = -c op("log") r - H(delta) + r H(delta/r) $，
其余情形取 $f = 0$；并且 $ f(c, delta) > 0 $ 当且仅当 $ delta < 1 - e^(-c) $。若改用泊松化模型，即 $M$ 个盒子独立地各接收均值为 $N/M$ 的泊松个球，则占用盒数服从二项分布，相应率函数为二元相对熵 $ D(delta parallel 1 - e^(-c)) $，且总不超过 $f(c, delta)$。]

#definition[随机图模型][对顶点集 $V$ 与 $0 <= p <= 1$，$G(V, p)$ 是每条无序顶点对独立地以概率 $p$ 成为边所给出的概率测度；对自然数 $m$，$G(V, m)$ 是恰有 $m$ 条边的图上的均匀分布。更一般地，在有限顶点集上对每条无序对 $e$ 指定 $0 <= p_e <= 1$，非齐次独立边模型以权重 $ product_(e in E(G)) p_e product_(e in.not E(G)) (1 - p_e) $ 定义概率测度。]

所有 $p_e$ 取同一常数时即回到 $G(V, p)$。当 $0 < p < 1$ 时，把 $G(V, p)$ 条件于边数等于 $m$ 恰得 $G(V, m)$；无条件地，$G(V, p)$ 是各 $G(V, m)$ 按二项权重的混合。取补把 $G(V, p)$ 变为 $G(V, 1-p)$，顶点的双射重标号保持测度不变。

在非齐次模型中，支集两两不相交的边束上的观测量相互独立，特别地各边指示变量相互独立。因此在 $G(V, p)$ 中，顶点度、公共邻居数与总边数分别服从二项分布 $op("Bin")(|V|-1, p)$、$op("Bin")(|V|-2, p^2)$ 与 $op("Bin")(binom(|V|, 2), p)$，Chernoff 型界与边翻转的有界差分不等式给出它们的指数型集中。

#theorem[连通性、直径与哈密顿性][设 $n = |V| >= 2$。若 $ 4 op("log") n <= (n-1) p $，则 $G(V, p)$ 不连通的概率不超过 $1/n$，故沿满足该条件的 $p_n$ 连通概率趋于 $1$。对固定的 $0 < p < 1$，$G(n, p)$ 以趋于 $1$ 的概率连通且直径为 $2$。若 $ p >= (op("log") n + 2 op("log") op("log") n)/n $，则 $G(n, p)$ 以趋于 $1$ 的概率含哈密顿圈。在亚临界情形 $n q < 1$ 下，$G(n, q)$ 不是伪森林的概率不超过 $ 2/((1 - n q)^3 n) $。]

#theorem[子图与极值结论][对至少含一条边的有限图 $F$，记
$ Phi_F(n, p) = min_(H subset.eq F, E(H) != emptyset) n^(|V(H)|) p^(|E(H)|) $。
存在仅依赖于 $F$ 的常数 $c > 0$，使 $G(V, p)$ 不含 $F$ 的概率不超过 $ exp(-c Phi_F(|V|, p)) $；拷贝数的高阶中心矩给出多项式型上尾界，Janson 不等式给出下尾界。取 $p = 1/2$ 并用一阶矩方法，对 $k >= 3$ 得对角 Ramsey 数 $ R(k, k) > 2^(k/2) $。此外，$G(n, p)$ 的谱能量 $cal(E)(G)$ 满足 $ cal(E)(G)/n^(3/2) -> (8/(3 pi)) sqrt(p(1-p)) $ 依概率收敛，故几乎所有 $n$ 阶标号图的能量都不小于 $n$。同一框架还给出稀疏超饱和 Turán 定理：当 $p n^2 -> infinity$ 且 $p$ 高于 $F$ 的 $2$-密度阈值时，$G(n, p)$ 以趋于 $1$ 的概率满足相应的超饱和结论。]

== 生日问题、占位统计、猜牌与配置模型

设 $iota$ 与 $kappa$ 为有限集，$N = |kappa| >= 1$。在全体映射 $iota -> kappa$ 上取均匀分布，等价于做 $n = |iota|$ 次独立均匀抽样，此时各坐标相互独立且均匀。对映射 $w$，记 $D(w)$ 为其像的基数，即不同占位数；记 $T(w)$ 为至少被命中两次的值的个数，即重占位数。条件 $D(w) = n$ 刻画无碰撞。

#theorem[碰撞与占位的精确概率][
无碰撞概率有乘积表示
$ product_(k=0)^(n-1) (1 - frac(k, N)) = frac((N)_n, N^n) $，
其中 $(N)_n$ 为降阶乘；当 $n > N$ 时两边均为零。只要 $2(n-1) <= N$，就有
$ exp(-frac(n(n-1), 2N) - frac(n^3, 3N^2)) <= frac((N)_n, N^n) <= exp(-frac(n(n-1), 2N)) $，
因而 Poisson 逼近的误差满足
$ abs((1 - frac((N)_n, N^n)) - (1 - exp(-frac(n(n-1), 2N)))) <= frac(n^3, 3N^2) $。
此外
$ E[D] = N (1 - (1 - 1/N)^n) $，
$ E[T] = N (1 - (1 - 1/N)^n - frac(n, N) (1 - 1/N)^(n-1)) $，
且不同占位指示变量两两负相关，故 $op("Var")(D) <= N/4$、$op("Var")(T) <= E[T]$。
]
#proof[
乘积表示来自链式法则：第 $k$ 次抽样避开此前 $k$ 个不同值的条件概率为 $1 - k/N$。上界由 $log(1-x) <= -x$ 逐项求和得到，下界则用 $x in [0, 1/2]$ 时的 $log(1-x) >= -x - x^2$。占位指示变量的协方差可由容斥精确算出，其符号来自 $(1 - 2/N)^n <= (1 - 1/N)^(2n)$。
]

#corollary[平方根阈值与线性阈值][
令
$ t(N, p) = frac(1 + sqrt(1 + 8 N log(1/(1-p))), 2) $。
则 $1 - exp(-frac(t(t-1), 2N)) = p$，且
$ sqrt(2 log 2) sqrt(N) <= t(N, 1/2) <= sqrt(2 log 2) sqrt(N) + 1 $。
于是 $n >= sqrt(2 log 2) sqrt(N) + 1$ 时碰撞概率至少为 $1/2$，而 $n <= sqrt(N)$ 时碰撞概率严格小于 $1/2$。作为对照，命中一个固定目标只需线性阈值：$N log 2 <= m$ 时 $1 - ((N-1)/N)^m >= 1/2$。
]

更精确地，若 $N_m -> infinity$ 且 $n_m / sqrt(N_m) -> c$，则无碰撞概率趋于 $exp(-c^2/2)$。由矩估计与 Chebyshev 不等式可得占位数的集中：对任意 $t > 0$ 有 $P(|D - E[D]| >= t) <= frac(N, 4t^2)$；当 $N >= 2$ 且 $n = floor(N log 2)$ 时，$P(|D - N/2| < 2 sqrt(N)) >= 3/4$。重占位数有类似的次线性下尾界：若 $12 C^2 <= N$ 且 $C sqrt(N) <= n$，则 $P(T < C^2/4) <= 48/C^2$。

再考虑完全反馈的猜牌问题。牌堆是有限集 $alpha$ 上长度为 $n$ 的字，其分布为任意离散分布；第 $k$ 轮时已翻开前缀 $(w_0, dots, w_(k-1))$，策略据此猜下一张牌，随机化策略则给出 $alpha$ 上的一个分布。记 $H_n = sum_(k=1)^n 1/k$。

#theorem[猜牌的最优策略与调和数基准][
若确定性策略在每个正概率前缀之后都选取条件概率最大的下一张牌，则它使期望猜对次数在所有确定性策略中最大，且其期望收益至少为 $H_n$。对均匀随机排列，任何在单射前缀之后总猜未出现之牌的策略，其期望猜对次数恰为 $H_n$。若牌堆分布是置换分布，则此类策略超出 $H_n$ 的收益不超过该分布与均匀排列分布之间全变差距离的 $n$ 倍。
]
#proof[
把期望收益按前缀展开，第 $k$ 轮的贡献是条件分布下的命中概率，逐点取最大值即得最优性。均匀排列下条件分布是剩余牌上的均匀分布，命中概率为 $1/(n-k)$，求和得 $H_n$。与均匀情形的偏差逐轮由全变差距离控制。
]

最后转向配置模型。给定有限顶点集 $V$ 与度数序列 $d : V -> bb(N)$，每个顶点 $v$ 带有 $d(v)$ 个带标号的半边，半边总数 $L = sum_v d(v)$。半边集上的配对指无不动点的对合；每个配对把半边两两配成边，若所得图无自环且无重边，则称配对为简单的。$L$ 为偶数时，在所有配对上取均匀分布即得配置模型，每个配对诱导 $V$ 上的一个简单图。

#theorem[配对计数与纤维定理][
若 $|alpha| = 2k$，则 $alpha$ 上配对的个数为 $product_(j=0)^(k-1) (2j+1) = (2k-1)!!$，而 $|alpha|$ 为奇数时配对不存在。设简单图 $G$ 的度数序列恰为 $d$，则诱导出 $G$ 的简单配对恰有 $product_(v in V) d(v)!$ 个。因此在简单配对事件上对配置模型取条件并取诱导图，所得分布正是度数序列为 $d$ 的简单图上的均匀分布。
]
#proof[
配对数由依次为最小未配对元素选取对象得到。固定 $G$ 后，每个顶点的 $d(v)$ 条半边需按邻接关系分配给各条边，恰有 $d(v)!$ 种分配。
]

#theorem[简单配对概率的渐近][
记 $Delta = max_v d(v)$，
$ lambda = frac(sum_v d(v)(d(v)-1), 2L) $。
若 $L$ 为偶数且 $10000 Delta^4 <= L$，则简单配对概率 $p_"simple"$ 满足
$ abs(log p_"simple" + lambda + lambda^2) <= eta(d) $，
其中 $eta(d)$ 是显式误差项；特别地，当 $Delta^4 / L -> 0$ 时 $p_"simple" -> exp(-lambda - lambda^2)$。该参数在缩减度数序列时保持稳定：若 $r(v) <= d(v)$ 且 $sum_v (d(v) - r(v)) <= 2m$，则 $abs(lambda(r) - lambda(d)) <= frac(2m Delta, L)$。
]
#proof[
把配对按自环数、重边对数与超出重数分类，阶乘矩尾界给出各类缺陷数量的指数小估计；对相邻两类施行两次对换即可得到双向比值界，逐级比较并求和即得结论。
]

#theorem[巨型分量与扩张图][
设 $p$ 为有限均值的极限度数分布，$mu$ 为其均值。若 $p$ 超临界，且 $xi in (0,1)$ 满足 $sum_(j >= 1) j p_j xi^(j-1) = mu xi$，则对充分大的逼近度数序列，巨型连通分支的度分布剖面由指数倾斜分布 $q_j = p_j xi^j / sum_k p_k xi^k$ 给出，而第二大连通分支为次线性；若 $p$ 非超临界，则线性大小的连通分支出现的概率趋于零。此外，在阈值 $1/3$ 以下小割集的概率以二元熵的常数倍指数衰减，由此可推出在充分大的顶点集上存在 $d_1$-正则的 $d_1/3$-边扩张图。
]
#proof[
按半边的均匀排列依次配对，剩余半边数经停时与缩放后构成鞅，其方差为 $O((2m-r)^(-3))$，Chebyshev 不等式给出在所有秩上一致的集中。所得确定性极限曲线为 $mu s^2 - sum_j j p_j s^j$，其中 $s = (2m-r)/(2m)$，其符号决定巨型分支是否出现。
]

== 极值图论中的概率方法与随机图过程

设 $G$ 是有限顶点集 $V$ 上的简单图。对 $S subset.eq V$，记 $E_G(S, V without S)$ 为横跨 $S$ 与其补集的边集，并令 $G$ 的二分密度为 $b(G) = sup_(S subset.eq V) abs(E_G(S, V without S)) / abs(E(G))$。把每个顶点独立地以概率 $1/2$ 放入 $S$，则每条边被割开的概率是 $1/2$；在所有 $k$ 元子集中均匀选取 $S$ 时，割的期望大小是 $frac(2 k (abs(V) - k), abs(V)(abs(V) - 1)) abs(E(G))$。

#theorem[Erdős 的割定理][每个有限简单图 $G$ 都有顶点子集 $S$ 使 $abs(E(G)) <= 2 abs(E_G(S, V without S))$，等价地，$G$ 有生成二部子图 $H$ 使 $abs(E(G)) <= 2 abs(E(H))$。若 $abs(V) = 2m$，则存在平衡割 $abs(S) = m$ 使 $frac(m, 2m-1) abs(E(G)) <= abs(E_G(S, V without S))$。另一方面，对任意 $epsilon > 0$ 存在非空的无三角形图 $G$ 使 $b(G) <= 1/2 + epsilon$，故下界 $1/2$ 不能再改进。]

#proof[对随机选取的 $S$ 取期望。无三角形的情形取随机图 $G(V,p)$：用 Chernoff 界与对全部割的并界控制最大割，再用 Markov 不等式估计三角形个数，删去少量边即得所需图。]

随机排列全部顶点并取先于其所有邻点出现的顶点，所得集合是独立集，其期望大小是 $sum_(v in V) 1/(d_G(v)+1)$；对补图同理，再配合 Cauchy–Schwarz 不等式，即得平均度形式的下界与 Turán 定理的边数上界。

#theorem[Caro–Wei 与 Turán 型界][对任意有限简单图 $G$，有 $sum_(v in V) 1/(d_G(v)+1) <= alpha(G)$ 与 $sum_(v in V) 1/(abs(V) - abs(N_G(v))) <= omega(G)$。特别地 $abs(V)^2/(2 abs(E(G)) + abs(V)) <= alpha(G)$；若 $omega(G) <= r$，则 $2 r abs(E(G)) <= (r-1) abs(V)^2$。此外对任意 $p in [0,1]$ 有 $p abs(V) - p^2 abs(E(G)) <= alpha(G)$。]

竞赛图是给每对顶点恰定向一条弧的有向图，$n$ 个顶点上共有 $2^(binom(n, 2))$ 个。Rédei 定理说每个有限竞赛图都含有生成有向哈密顿链，而传递竞赛图恰有一条。称竞赛图是 $k$-悖论的，如果每个 $k$ 元顶点集都被某个不在其中的顶点全部击败。

#theorem[Szele 与 Erdős 的竞赛图定理][设 $h(D)$ 为竞赛图 $D$ 的生成有向哈密顿链的条数。在 $n$ 个顶点的均匀随机竞赛图 $D$ 上有 $bb(E)[h(D)] = n! / 2^(n-1)$，从而存在 $D$ 使 $h(D) >= n! / 2^(n-1)$。又对每个 $k$ 存在 $n > k$ 以及 $n$ 个顶点上的 $k$-悖论竞赛图。]

#proof[每条哈密顿链要求 $n-1$ 条弧按指定方向出现，其概率为 $2^(-(n-1))$，对全部 $n!$ 条链求和即得期望。固定一个 $k$ 元集，它不被任何外部顶点全部击败的概率是 $(1 - 2^(-k))^(n-k)$，对 $binom(n, k)$ 个集合用并界，$n$ 充分大时总概率小于 $1$。]

设 $H$ 是 $V$ 上的宿主图，$F$ 是禁用图。对不含 $F$ 的子图 $G <= H$，把 $H$ 中不属于 $G$、加入后仍不含 $F$ 的边称为 $G$ 的开边；$H$ 的不含 $F$ 且没有开边的子图称为 $(H,F)$-饱和的。饱和子图边数的上确界与下确界分别记为 $"ex"(H,F)$ 与 $"sat"(H,F)$。$(H,F)$-自由过程从空图出发，每一步在当前全体开边中均匀选一条加入，没有开边时停止。

#theorem[自由过程的终端分布][设 $V$ 有限且空图不含 $F$。则 $H$ 的每个不含 $F$ 的子图都能扩张为 $(H,F)$-饱和图，过程的终端分布以概率 $1$ 集中在 $(H,F)$-饱和图上；宿主图为完全图时 $"ex"(H,F)$ 即经典极值数。若 $H$ 本身不含 $F$，则过程确定地加入 $H$ 的全部边并终止于 $H$。]

#proof[每一步都严格增加边数，故过程在有限步内停止；停止时没有开边而所得图仍不含 $F$，因而是饱和的。反之，从任一不含 $F$ 的子图出发逐条加入开边，即得所需的饱和扩张。]

终端分布还有等价的耦合刻画：给 $H$ 的边取均匀随机排列并依次贪心地加入不产生 $F$ 的边，或给每条边独立地赋 $[0,1]$ 上均匀分布的到达时间再按到达次序扫描，所得终端图的分布都与上述过程相同。边 $e$ 落入终端图，当且仅当对每个含 $e$ 的 $F$ 的拷贝，其中还有另一条边到达得更晚；该判据只依赖于与 $e$ 共处某个拷贝的边，故在不相交的邻域上相互独立。

步长上升阶乘 $x^{[n,h]} = product_(j=0)^(n-1) (x + j h)$ 满足 $(a+b)^{[n,h]} = sum_(k=0)^n binom(n,k) a^{[k,h]} b^{[n-k,h]}$。设 $n$ 次抽球中抽到第一种颜色的次数为 $k$。实参数 $a,b,c$ 可容许，是指 $a,b >= 0$、$a+b>0$ 且 $a+(n-1)c, b+(n-1)c >= 0$。

#theorem[Pólya–Eggenberger 步长分布][在可容许参数下，$p_(n,a,b,c)(k) = frac(binom(n,k) a^{[k,c]} b^{[n-k,c]}, (a+b)^{[n,c]})$（$0 <= k <= n$）是 $lr(\{0, dots, n\})$ 上的概率分布，其一阶矩为 $n a/(a+b)$，与步长 $c$ 无关。]

#proof[概率质量之和为 $1$ 是上述二项型恒等式在 $a+b$ 处的特例，一阶矩则由 Koźniewska 的部分中心化一阶矩恒等式给出。]

再看置换子。固定 $p in [0,1]$。对二叉树的每个节点独立地以概率 $p$ 取正号，否则取负号；叶子给出单点置换，内部节点按其符号把左右子树的置换作直和或斜和。在节点数为 $k$ 的二叉树上均匀混合，得到规模 $k$ 的 Catalan 符号树置换律。

#theorem[Maazoun 自相似性与图双射表示][对每个 $p in [0,1]$ 与 $k > 0$，Maazoun 重标度算子保持规模 $k$ 的 Catalan 符号树置换律不变，因而保持具有这些退火边缘的随机置换子律不变。又带偏布朗运动驱动的可分置换子律的样本，几乎必然是 $[0,1]$ 上某个几乎处处保测双射的图测度。]

#proof[重标度相当于在符号树中把一个节点嫁接为一棵子树，Dirichlet $(1/2,1/2,1/2)$ 权重的可加性与二叉树的均匀混合相容，故分布不变。图双射表示则来自布朗偏移的左极小点与相应区间上的极小点几乎必然一致。]

== 集合伯努利测度、Janson 下尾不等式与 Shearer 测度

设 $iota$ 为指标集。给定 $u subset iota$ 与 $p in [0, 1]$，集合伯努利测度 $mu_(u,p)$ 是 $iota$ 的子集空间上的概率测度：随机子集 $S$ 中，$u$ 的每个元素以概率 $p$ 独立地被选入，而 $u$ 之外的元素几乎必然不被选入。

#definition[柱集律][若 $B, C subset u$ 是互不相交的有限集，则
$ mu_(u,p) lr(\{ S | B subset S and S inter C = emptyset \}) = p^(|B|) (1-p)^(|C|) . $
特别地，包含柱集的概率为 $p^(|B|)$，不交柱集的概率为 $(1-p)^(|C|)$；当 $B$ 不含于 $u$ 时，包含柱集的概率为 $0$。]

该测度对基本集合运算具有函子性：与固定集合 $v$ 取交把 $mu_(u,p)$ 变为 $mu_(u inter v,p)$，沿单射取原像得到 $mu_(g^(-1)(u),p)$，沿单射取像得到 $mu_(f(u),p)$；互不相交区域上的事件相互独立，取相对补 $S mapsto u without S$ 把 $mu_(u,p)$ 变为 $mu_(u,1-p)$。它也是伯努利乘积测度在 $omega mapsto lr(\{ i in u | omega_i \})$ 下的像。

#proposition[二阶矩方法与相关性][在任意概率空间上，若 $Z >= 0$ 平方可积且 $integral Z dif P > 0$，则对 $0 <= theta <= 1$ 有
$ P(Z >= theta E Z) >= (1-theta)^2 (E Z)^2 / E Z^2 . $
对事件指示函数之和 $X = sum_(i in s) bold(1)_(A_i)$，方差可精确分解为各对协方差之和，并以均值与交叉协方差之和为上界。在 $mu_(u,p)$ 上，递增事件正相关，并成立相应的负相关不等式。]

#example[整除命中指示变量][取 $u = lr(\{1, ..., n\})$，令 $I_r(S)$ 表示 $S$ 含有 $1, ..., n$ 中某个 $r$ 的倍数。则 $E I_r = 1 - (1-p)^(floor(n/r))$，$I_r$ 与 $I_s$ 的协方差有显式上界，加权之和的方差亦然。当 $p = 1/2$ 时，$mu_(u,p)$ 下性质的概率等于满足该性质的子集所占的比例；于是若 $g_n$ 相对依概率收敛于 $y_n$，则相对误差超过 $epsilon$ 的子集个数为 $o(2^n)$。]

设 $(B_i)_(i in s)$ 是 $iota$ 的有限子集族，$B_i subset u$ 且非空，$X(S) = sum_(i in s) bold(1)_(B_i subset S)$。记
$ mu = sum_(i in s) p^(|B_i|) , quad Delta = sum_(i != j,\ B_i inter B_j != emptyset) p^(|B_i union B_j|) , quad overline(Delta) = mu + Delta . $

#theorem[Janson–Riordan–Warnke 下尾不等式][若 $overline(Delta) > 0$，则对任意 $a >= 0$，
$ mu_(u,p)(X <= mu - a) <= exp(-a^2 / (2 overline(Delta))) ; $
取 $a = gamma mu$ 得乘法形式，而下界由 Harris–FKG 不等式给出。]

对非负实权重 $w_i$，加权和 $X_w = sum_i w_i bold(1)_(B_i subset S)$ 满足以 $mu_w$ 与 $overline(Delta)_w$ 表述的同一不等式，权取负值时结论不再成立；各坐标概率不同的非齐次乘积测度上有对应的形式。在有限指标集上，$mu_(iota,p)$ 是均匀 $m$-子集测度的二项混合，故 $|S|$ 服从二项律。子集性质称为凸的，若它是一个上闭集与一个下闭集的交；对凸性质，二项尾概率有正下界的两个参数 $p_1 <= p_2$ 所对应的测度值之间有显式比较不等式。作为应用，把 $n$ 个球独立均匀地投入有限个箱子时，单箱负载服从二项律，空箱概率不超过 $exp(-n/|B|)$，最大负载的偏差由 Chernoff 界控制。

设 $G$ 是有限顶点集 $V$ 上的简单图。临界函数定义为 $Xi_W(p) = sum_(T subset W,\ T "独立") (-(1-p))^(|T|)$，它关于 $p$ 连续，并满足递推 $Xi_(W union \{v\})(p) = Xi_W(p) - (1-p) Xi_(W without N(v))(p)$。对配置 $sigma: V -> {"Bool"}$，记 $B(sigma) = \{ v | sigma_v = "假" \}$；带符号的 Shearer 权之和为 $1$，且当 $B(sigma)$ 独立时等于 $(1-p)^(|B(sigma)|) Xi_(V without N[B(sigma)])(p)$。概率测度称为 $(G,p)$ 的 Shearer 测度，若 $G$ 是其强依赖图且每个顶点取真的概率为 $p$。临界值定义为 $p_"Sh"(G) = sup \{ p in [0,1] | exists W, Xi_W(p) <= 0 \}$，它是 $Xi_V$ 在 $[0,1]$ 中的最大根，并随诱导嵌入单调。

#theorem[Shearer 测度的存在唯一性][对有限图 $G$ 与 $p in [0,1]$，存在 $(G,p)$ 的 Shearer 测度当且仅当 $p in [p_"Sh"(G), 1]$，此时该测度唯一；它由带符号权的非负部分给出，且独立集全取假的概率为 $(1-p)^(|B|)$，全取真的概率为 $Xi_W(p)$。Shearer 最小性引理给出任意强依赖图测度下联合取真与条件取真概率的下界。]

单边图是基本例子：此时 $Xi(p) = 2p - 1$，临界值为 $1/2$。

最后考虑 $n$ 个顶点的递归树。$n$ 阶附接序列给每个 $i in \{1, ..., n-1\}$ 指定一个标号更小的父顶点，其个数为 $(n-1)!$；由它生成的图恰为递增树，即每个正顶点有唯一更小的邻点，两者一一对应。均匀随机递归树测度是乘积均匀测度在上述对应下的像，限制到前缀保持到根的距离；边 ${u, v}$（$u < v$）出现的概率为 $1/v$，较大端点互异的边事件相互独立。

#theorem[根高度的尾界][在 $n$ 个顶点的均匀随机递归树中，对 $h >= 1$，
$ P(exists v, d(0, v) >= h) <= H_(n-1)^h / h! . $
于是对任意 $delta > 0$，存在到根距离至少 $e log n + e log(e/delta)$ 的顶点的概率不超过 $delta$。]

#proof[对各顶点的父顶点按层数做一阶矩估计并取并界，再对指数矩作优化即得两个尾界。]

== 概率集中不等式

设 $(Omega, cal(F), P)$ 为概率空间。集中不等式刻画的是：若干弱相依随机变量之和，或乘积空间上的整体函数，偏离其均值超过 $epsilon$ 的概率如何随 $epsilon$ 与样本量衰减。下面先引入有界差分与指数矩两类工具，再依次给出 Bennett–Bernstein 型、McDiarmid 型与 Cantelli 型尾界，最后说明它们对经验分布函数与重对数律的应用。

#definition[有界差分][
设 $I$ 为有限指标集，$(alpha_i, mu_i)_(i in I)$ 为概率空间族。称 $f : product_(i in I) alpha_i -> bb(R)$ 具有有界差分常数 $c = (c_i)_(i in I)$，如果对每个 $i in I$ 与任意 $x, x' in product_(i in I) alpha_i$，只要 $x_j = x'_j$ 对一切 $j != i$ 成立，就有
$ abs(f(x) - f(x')) <= c_i . $
]

这样的常数必为非负，而全局振幅满足 $abs(f(x) - f(x')) <= sum_(i in I) c_i$。可分和 $x |-> sum_(i in I) g_i(x_i)$ 具有有界差分，只要每个 $g_i$ 的振幅不超过 $c_i$；若各坐标空间是直径不超过 $D_i$ 的伪度量空间而 $f$ 逐坐标 $L_i$-Lipschitz，则可取 $c_i = L_i D_i$。有界差分对坐标重排与逐坐标取平均封闭。

#proposition[Bennett 率函数][
记 $phi(u) = e^u - 1 - u$，$psi(u) = (1 + u) log(1 + u) - u$（$u > -1$）。对一切 $u >= 0$ 与 $s in bb(R)$ 有 $s u - phi(s) <= psi(u)$，并在 $s = log(1 + u)$ 处取等号。此外
$ frac(u^2, 2(1 + u/3)) <= psi(u), quad 1 + u - sqrt(1 + 2u) <= psi(u), quad frac(u^2, 2) <= psi(-u) quad (u in [0, 1)), $
其中第一式在 $u > 0$ 时严格成立。
]

#proof[
指数余项的积分表示 $phi(u) = u^2 integral_0^1 (1 - s) e^{s u} dif s$ 表明 $phi(u)/u^2$ 单调不减，逐点余项估计与凸性给出上述比较；对偶不等式则是 Legendre–Fenchel 对偶的直接计算。
]

#theorem[Bennett 与 Bernstein 指数尾界][
设 $(X_i)_(i in s)$ 相互独立，均值为零，几乎必然满足 $X_i <= b$（$b > 0$），并记 $v = sum_(i in s) bb(E)[X_i^2] > 0$。则对每个 $epsilon > 0$，
$ P lr(( sum_(i in s) X_i >= epsilon )) <= exp lr(( -frac(v, b^2) psi lr((frac(b epsilon, v))) )) . $
若改为 $abs(X_i) <= b$，则双侧偏差的概率至多为右端的两倍。由于 $psi$ 控制 Bernstein 率函数，特别地有
$ P lr(( sum_(i in s) X_i >= epsilon )) <= exp lr(( -frac(epsilon^2, 2(v + b epsilon/3)) )) . $
]

#proof[
由 $e^{t x} <= 1 + t x + (phi(t b)/b^2) x^2$（$x <= b$，$t >= 0$）得到逐项矩母函数上界，相乘后对 $t$ 取最优倾斜 $t = b^(-1) log(1 + b epsilon/v)$。
]

特别地，对成功概率为 $q$ 的 $m$ 个独立 Bernoulli 变量之和，双侧尾概率不超过 $2 exp(-theta^2/(2 m q(1 - q) + 2 theta/3))$；对参数为 $r$ 的 Poisson 变量，有 $P(K - r >= t) <= exp(-r psi(t/r))$，而当 $t in [0, r)$ 时 $P(K - r <= -t) <= exp(-t^2/(2r))$。

没有独立性时，一个自然的替代是适应过程：长度为 $q$ 的轨迹 $h = (h_0, dots, h_(q-1))$ 逐步生成，第 $t$ 步取值的分布可任意依赖于已出现的取值。记 $N(h)$ 为使给定标志成立的下标个数。若每一步使标志成立的条件概率至多为 $p$，则上尾 $P(N >= q(p + tau))$ 随 $q$ 指数衰减，其指数由 Bennett 型率函数给出；若条件概率至少为 $p$，则下尾有相应的乘法型 Chernoff 界。另一方面，若有限域上的函数值分布是成对独立的，则经验均值满足 Chebyshev 型集中；稀疏化保证 $t$-独立分布可以用至多 $abs(alpha)^t abs(beta)^t + 1$ 个函数支撑起来。

#theorem[McDiarmid 型不等式][
设 $f$ 在有限乘积概率空间 $(product_(i in I) alpha_i, product_(i in I) mu_i)$ 上可测且具有有界差分常数 $c$。则 $f$ 可积，方差满足
$ op("Var")(f) <= frac(1, 4) sum_(i in I) c_i^2, $
且对每个 $epsilon >= 0$，
$ P lr(( abs(f - bb(E) f) >= epsilon )) <= 2 exp lr(( -frac(2 epsilon^2, sum_(i in I) c_i^2) )) . $
]

#proof[
逐坐标取条件期望并用 Hoeffding 引理，得中心化矩母函数不超过 $exp(t^2 sum_(i in I) c_i^2/8)$，再作 Chernoff 界。方差估计是 Efron–Stein 不等式与 Popoviciu 振幅不等式的组合。
]

在 Bernoulli 乘积上，单坐标的 Hoeffding 常数 $1/8$ 可换成 Kearns–Saul 常数 $kappa(p) <= 1/8$（$p != 1/2$ 时严格），使矩母函数界改进为 $exp(t^2 sum_(i in I) kappa(p_i) c_i^2)$；改用 Bennett 型估计则得到方差敏感的 Bernstein 型尾界。常数 $1/8$ 的必要性可由两点分布上的单坐标函数看出。

#theorem[Cantelli 单侧不等式][
设 $X$ 平方可积，$sigma^2 = op("Var")(X)$。则对每个 $t > 0$，
$ P(X - bb(E) X >= t) <= frac(sigma^2, sigma^2 + t^2), $
且当 $sigma^2 > 0$ 时右端严格小于 Chebyshev 比 $sigma^2/t^2$。若 $bb(E) X > 0$，则对每个 $theta < 1$ 还有反向的 Paley–Zygmund 型下界
$ P(X >= theta bb(E) X) >= frac((1 - theta)^2 (bb(E) X)^2, sigma^2 + (1 - theta)^2 (bb(E) X)^2) . $
]

#proof[
关键是移位平方恒等式 $bb(E)[(X - bb(E) X + u)^2] = sigma^2 + u^2$；取 $u = sigma^2/t$ 并在事件上比较被积函数即可。下界由同一恒等式用于 $X - theta bb(E) X$ 得到。
]

界是精确的：以 $sigma^2/(sigma^2 + t^2)$ 的概率取 $t$、以其余概率取 $-sigma^2/t$ 的两点分布达到等号。

#corollary[无分布假设的 DKW 不等式][
设 $X_1, dots, X_n$ 独立同分布，共同分布为 $bb(R)$ 上任意 Borel 概率测度 $Q$，经验分布函数为 $F_n$。则存在绝对常数 $C, c > 0$，使对每个 $epsilon >= 0$，
$ P lr(( op("sup")_(t in bb(R)) abs(F_n(t) - F(t)) >= epsilon )) <= C exp(-c n epsilon^2) . $
]

证明用二进链把实轴分层，并在每一层上应用 Bernstein 不等式。若 $Q$ 的分布函数连续且在其支撑内部导数至少为 $p_"low" > 0$，则经验 $beta$-分位数满足 $P(abs(hat(q)_beta - q_beta) > epsilon) <= 2 exp(-2 n p_"low"^2 epsilon^2)$。

重对数律给出同一图景的几乎必然版本：若独立中心化变量满足 $abs(X_i) <= b$，则几乎必然地，当 $n$ 充分大时 $abs(sum_(i < n) X_i) <= sqrt(2) b (1 + epsilon) sqrt(n log log n)$；对 Bernoulli 序列，相应的归一化部分和的上极限几乎必然等于 $1$。几何与高斯情形有平行的结论：Prékopa–Leindler 不等式推出中心对称凸集的高斯测度在平移与收缩下不增，并由此得到 Šidák 不等式。稀疏随机投影则以二阶矩方法给出子空间嵌入：桶数 $s >= 2/(epsilon^2 delta)$ 时，以至少 $1 - delta$ 的概率保持 Frobenius 范数在 $(1 - epsilon)$ 与 $(1 + epsilon)$ 之间。

== 经验测度与高斯过程的集中不等式

设 $(Omega, mu)$ 为概率空间，$X_1, dots, X_N$ 为其上相互独立且同分布的实随机变量，共同分布为 $nu$，分布函数为 $F(t) = nu((-infinity, t])$。本节先给出经验分布函数与经验矩的偏差界，再转向高斯二次型与高斯过程上确界的指数尾界。

#definition[经验分布函数与经验量][
定义经验分布函数
$ F_N(t) = frac(1, N) sum_(i=1)^N bb(1)_(X_i <= t) $，
经验均值 $bar(X) = frac(1, N) sum_(i=1)^N X_i$，以及无偏样本方差
$ V_N = frac(1, N - 1) sum_(i=1)^N (X_i - bar(X))^2 $。
]

#theorem[Dvoretzky–Kiefer–Wolfowitz–Massart 不等式][
对任意 $N >= 1$ 与 $eta >= 0$，
$ mu lr(\{ omega | sup_(t in bb(R)) abs(F_N(t) - F(t)) > eta \}) <= 2 exp(-2 N eta^2) $；
单侧形式把右端换成 $exp(-2 N eta^2)$；对 $[0, 1]$ 上均匀或被其控制的样本，单侧界对一切 $eta >= 0$ 成立。
]

#proof[
把一般分布律经分布函数变换化为 $[0, 1]$ 上的均匀样本，问题化为线性边界穿越概率；该概率由一个显式多项式控制，其紧的指数估计给出因子 $exp(-2 N eta^2)$。含原子的分布律同样适用。
]

单样本的均匀分布表明前因子 $2$ 不可改进，指数中的常数也不能任意放大；该不等式同时给出分布无关的 Kolmogorov–Smirnov 一致置信带。

#proposition[有限状态空间上的经验频率集中][
设 $S$ 为有限状态空间，$X_1, dots, X_N$ 独立同分布，共同分布为 $p_0$，经验频率为 $hat(p)(s) = frac(1, N) sum_(i=1)^N bb(1)_(X_i = s)$。则对 $0 < alpha <= 1$，以至少 $1 - alpha$ 的概率有
$ sum_(s in S) abs(hat(p)(s) - p_0(s)) <= sqrt(frac(2 (abs(S) log 2 + log(1/alpha)), N)) $。
]

#proof[
利用 Scheffé 对偶：两个概率向量的 $ell_1$ 距离等于有限子集上概率差的两倍取上确界，且上确界可达。对每个固定子集施加 Hoeffding 界，再作有限并界。
]

借助 Dobrushin 的最优重叠耦合，有限支撑上的 $1$-Wasserstein 距离由直径与 $ell_1$ 距离控制；对有界观测值族，一致 Hoeffding 界给出同时成立的偏差界。

#theorem[经验 Bernstein 不等式][
设 $Y_1, dots, Y_N$（$N >= 2$）独立同分布且几乎必然取值于 $[a, b]$，$V_N$ 为其无偏样本方差。则样本标准差 $sqrt(V_N)$ 满足指数型下尾界：存在只依赖 $b - a$ 的常数 $c > 0$，使
$ mu lr(\{ sqrt(V_N) <= bb(E)[sqrt(V_N)] - t \}) <= exp(-c N t^2 / (b - a)^2) $。
由此得到均值偏差的上下两侧界，其阈值由 $sqrt(V_N t)$ 与 $(b - a) t$ 型的量组成。
]

#proof[
样本方差是无偏的，而样本标准差的自界性质给出熵方法所需的指数矩不等式；解一个线性微分不等式即得次伽马矩母函数界，再作 Chernoff 优化并反解分位数。
]

用本质振幅替代区间长度可得本质有界情形的变体。熵方法给出更一般的结论：对非负有界函数族，经验上确界满足次伽马矩母函数界与方差敏感尾界，并可推广到可数函数类与平方型函数类。

下尾方向还有两类普适结果。若 $Y_1, dots, Y_n$ 独立、非负、可积且 $bb(E)[Y_k] <= 1$，则 Feige 小偏差不等式给出
$ bb(P) lr(\{ sum_(k=1)^n Y_k <= sum_(k=1)^n bb(E)[Y_k] + 1 \}) >= 1/13 $，
去掉非负性或期望界时该下界均不成立。若 $X_i$ 为独立的从 $1$ 开始的几何随机变量，成功概率 $p_i >= p_* > 0$，记 $M = sum_i 1/p_i$，则对 $0 < l <= 1$，$bb(P)(sum_i X_i <= l M)$ 被一个只依赖 $l$ 与 $p_* M$ 的指数型上界控制。指数分布的 Poincaré 不等式则以最优常数成立：速率为 $r > 0$ 时
$ op("Var")(g) <= frac(4, r^2) bb(E)[(g')^2] $，
并经 Efron–Stein 不等式张量化到有限乘积测度。

高斯情形具有更精确的常数。

#theorem[高斯二次型的 Hsu–Kakade–Zhang 界][
设 $S$ 为半正定实对称矩阵，$g$ 服从标准高斯分布。则对任意 $t >= 0$，
$ bb(P) lr(\{ chevron.l g, S g chevron.r > op("tr")(S) + 2 sqrt(op("tr")(S^2) t) + 2 norm(S) t \}) <= exp(-t) $。
]

#proof[
对中心化二次型建立次伽马矩母函数界，其方差因子由 $op("tr")(S^2)$ 给出、尺度由算子范数给出；作 Chernoff 优化即得所述阈值。正半定情形下，下尾方向还成立次高斯界。
]

该结果对一般协方差的高斯向量及非负权重的卡方和均有相应形式，并给出线性像欧氏范数的高概率半径界。多元线性型的二阶矩是等距的，其 $L^p$ 范数满足次高斯型上界，并可归纳解耦到多重线性型。Chen–Goldstein–Shao 的高斯 Hölder 不等式允许协方差退化；中心化的高斯线性型与折叠高斯都是次高斯的。

#theorem[高斯过程上确界的 Borell–TIS 集中][
设 $(X_t)_(t in T)$ 为中心化高斯过程，$S subset T$ 非空可分，样本连续，且对一切 $t in S$ 有 $op("Var")(X_t) <= sigma^2$。记 $M = sup_(t in S) abs(X_t)$。则 $M$ 可积，且对一切 $u >= 0$，
$ bb(P)(M > bb(E)[M] + u) <= exp(-u^2 / (2 sigma^2)) $。
]

#proof[
先对有限指标集证明：最大值减去其期望后是次高斯的；对可分且样本连续的过程取极限，并用单调收敛保证可积性。增量上确界与中位数比较的版本同理。
]

随机投影方面，平衡高斯投影的范数平方满足卡方型双侧尾界，由此得到 Udell–Townsend 的乘性内积 Johnson–Lindenstrauss 定理：当 $8 log(m+1) / epsilon^2 <= r$ 时，存在线性映射把 $m$ 个向量映入 $r$ 维空间，并以乘性误差 $epsilon$ 保持内积。行正交矩阵保持标准高斯乘积测度不变，Srebro–Shraibman 定理则给出逐元素 $ell_infinity$ 意义下的低秩压缩。

最后，迹方法给出随机矩阵算子范数的非渐近界。对称矩阵幂的迹可展开为闭游走之和；典型闭游走的数目由带根树的分支不等式控制，其上界形如 $4^(2k) (k+1)^(4(e+1-v))$ 乘以只依赖 $k$ 的多项式因子，$v$ 为顶点数、$e$ 为不同边数。对具有独立、中心、有界上三角元素的对称随机矩阵，此计数给出偶数阶迹矩界与期望算子范数的界，其主项为 $sigma sqrt(N)$。

== 集中不等式：希尔伯特空间、无放回抽样与自归一化

指数矩方法是贯穿本节的主线。设 $psi : bb(R) -> bb(R)$，其逆勒让德变换是
#definition[逆勒让德变换][
  $(cal(T) psi)(x) = inf_(t > 0) t^(-1) (psi(t) + x)$。
]
当 $psi$ 在 $(0, infinity)$ 上非负且 $x >= 0$ 时，该值非负、对 $psi$ 单调，并且不超过 $s^(-1) (psi(s) + x)$；若两个剖面 $psi_1, psi_2$ 都使 $t^(-1) psi_i(t)$ 在 $(0, infinity)$ 上单调且下有界，则变换对剖面次可加。变换对 $(psi, x)$ 正齐次，把 $psi(t)$ 换成 $psi(b t)$ 相当于把结果乘以 $b$。二次剖面 $psi(t) = v t^2 / 2$ 的变换恰为 $sqrt(2 v x)$；对有理障碍 $psi(t) = v t^2 / (2(1 - c t))$，相应的下确界为 $c x + sqrt(2 x v)$，因而它既给出上界，也在剖面取等时给出精确值。与之配套的标量工具是阶乘尾界：对 $q > 2$ 与 $x >= 0$ 有 $sum_(k >= q) x^k / k! <= min(1/q, 1/5) x exp(x)$。

把它与双曲余弦不等式结合，就得到希尔伯特空间中与维数无关的指数界。
#theorem[希尔伯特空间中的 Pinelis–Hoeffding 不等式][
  设 $H$ 为可分实希尔伯特空间，$(Y_i)_(i in s)$ 为 $H$ 中相互独立、零均值的随机向量，且几乎必然有 $norm(Y_i) <= d_i$。则对 $t >= 0$，
  $ P( norm(sum_(i in s) Y_i) >= t ) <= 2 exp( - t^2 / (2 sum_(i in s) d_i^2) ). $
]
#proof[
  先对和的双曲余弦矩建立由各分量界 $d_i$ 控制的乘积型上界，再结合 $cosh u >= exp(u) / 2$ 与 Markov 不等式优化参数。
]
若进一步有 $norm(Y_i) <= M$ 且 $integral norm(Y_i)^2 dif P <= sigma^2$，则 Pinelis–Bennett 的累计量形式给出更精细的指数界，其经验平均版本即 Smale–Zhou 的置信界；对数型 Bernstein 不等式把偏差写成 $log(2/eta)$ 的函数，并可直接用于乘积网格上的两样本 U 统计量。

抽样不放回时，偏差可以进一步改进。Hoeffding 的凸序控制断言：对有限总体上的得分 $v$、样本量不超过总体大小 $n$ 的无放回样本以及凸函数 $phi$，无放回样本和的 $phi$ 的平均不超过有放回独立样本和的相应平均；因此超几何分布的尾概率被二项分布控制，由此得到加性下尾界与半均值下尾界。
#theorem[无放回抽样的浓度][
  设 $A$ 为实内积空间 $H$ 的有限子集，$f : A -> H$ 满足 $norm(f(u)) <= gamma$，记 $mu = abs(A)^(-1) sum_(u in A) f(u)$，并设 $1 <= s <= abs(A)$。对均匀随机的大小为 $s$ 的子集 $Q subset A$，
  $ integral cosh( h norm( sum_(u in Q) f(u) - s mu ) ) dif P <= exp( 2 h^2 gamma^2 s (1 - (s - 1) / abs(A)) ). $
  特别地，相应的尾概率指数界比有放回情形多出有限总体修正因子 $1 - (s - 1) / abs(A)$。
]
#proof[
  沿前向 Serfling 鞅逐个揭示样本并条件化，每一步用 Pinelis 的双曲余弦不等式控制条件矩，累乘后即得所述矩母函数界。
]

伯努利变量的最优次高斯常数由对数赔率决定。
#lemma[中心化伯努利变量的 Kearns–Saul 界][
  设 $X$ 为参数 $p in (0, 1)$ 的伯努利变量，$beta_p = log((1 - p) / p)$，并令 $K(p) = (1 - 2 p) / (4 beta_p)$，在 $p = 1/2$ 时取 $K(p) = 1/8$。则对一切 $t in bb(R)$ 有
  $ E exp(t (X - p)) <= exp(K(p) t^2), $
  且常数最优：若 $E exp(t (X - p)) <= exp(A t^2)$ 对所有 $t$ 成立，则 $K(p) <= A$。
]
#proof[
  令 $psi_p(s) = - p s + log(1 - p + p exp(s))$。比值 $psi_p(s) / s^2$ 的严格单峰性表明：当 $p < 1/2$ 时它在 $(0, 2 beta_p]$ 上严格递增，当 $p = 1/2$ 时它在 $(0, infinity)$ 上严格递减且恒小于 $1/8$；其峰值正是 $K(p)$。
]

卡方尾界给出线性降维的保证。
#theorem[Johnson–Lindenstrauss 引理][
  设 $M >= 2$，$0 < eta < 1$，且 $k >= 4 log M / (eta^2 / 2 - eta^3 / 3)$。则 $bb(R)^n$ 中任意 $M$ 个点可经线性映射映入 $bb(R)^k$，使任意两点距离保持在 $(1 - eta)$ 与 $(1 + eta)$ 之间。内积保持版本把 $M$ 换成 $N^2 + 1$。
]
#proof[
  先证卡方变量的上尾界 $P(chi^2_k >= (1 + eta) k) <= exp(- k (eta^2 / 2 - eta^3 / 3) / 2)$ 以及 $eta < 1$ 时的下尾界 $exp(- k eta^2 / 4)$，再对高斯投影的平方范数应用双侧偏差的联合界。
]

最后考虑自归一化情形。称可积的零均值随机变量 $X$ 为重左的，若对每个 $a > 0$ 都有 $integral T_a(X) dif P <= 0$，其中 $T_a(x) = min(abs(x), a) op("sgn")(x)$；对称分布的变量必重左。单步不等式 $integral exp(t X - t^2 X^2 / 2) dif P <= 1$（$t >= 0$）使相应的指数过程成为上鞅。
#theorem[Bercu–Touati 自归一化不等式][
  设 $(xi_n)$ 为关于滤子条件重左的鞅差序列，$M_n$ 为其部分和，$V_n$ 为其二次变差。则对 $x > 0$、$a >= 0$、$b > 0$ 与 $y in bb(R)$，
  $ P( x <= M_n / (a + b V_n) and y <= V_n ) <= exp( - x^2 (a b + b^2 y / 2) ). $
]
取 $a = 0$、$b = 1$ 即得平方根型自归一化不等式及其截断形式；条件对称的情形给出高斯混合型尾界，$L^p$ 正则化形式则给出更尖锐的指数。

同一工具箱还覆盖若干相邻方向：几何随机变量之和的 Janson 上尾不等式及其序贯等待时间递推；$k$ 元独立下 $[0, 1]$ 值随机变量和的 Schmidt–Siegel–Srinivasan 界，其证明把偶数阶矩转移到独立乘积空间；高斯二次型的集中、多探针 Hutchinson 迹估计的无偏性，以及由高斯对数 Sobolev 不等式得到的无维 Lipschitz 集中；非齐次随机图邻接矩阵算子范数的非渐近集中；有限群稀疏平均算子的谱逼近；以及重对数律与经验过程的强耦合，后者的偏差阶为 $O(log n / sqrt(n))$，Kolmogorov–Smirnov 统计量的相应阶为 $O(log n / n)$。

== 鞅差阵列与独立和的指数集中不等式

设 $(Omega, cal(F), P)$ 为概率空间，$(cal(F)_k)_(k in bb(N))$ 为递增的子 $sigma$-代数族。称 $(d_k)$ 为鞅差序列，若每个 $d_k$ 可积、关于 $cal(F)_k$ 可测且 $bb(E)[d_k | cal(F)_k] = 0$；称 $(xi_k)$ 为可预测权重，若每个 $xi_k$ 关于 $cal(F)_(k-1)$ 可测。记加权和 $S_(k,n) = sum_(j=k)^(n-1) xi_j d_j$。

设 $bb(E)[exp(epsilon abs(d_m)) | cal(F)_m] <= C$，$abs(xi_m) <= A_m$，$sum_(m=k)^(n-1) A_m <= gamma_1$，$A_m <= gamma_2 w$，并令
$ c = min(frac(epsilon^2, 4 C gamma_1 gamma_2), frac(epsilon, 4 gamma_2)) $。

#theorem[两段式指数鞅阵列不等式][
在上述条件下，对任意 $B in cal(F)_k$ 与 $delta > 0$，事件 $B inter lr(\{ omega : delta < abs(S_(k,n)(omega)) \})$ 的概率不超过 $P(B)$ 乘以两段式指数因子：在 $delta <= C gamma_1 / epsilon$ 的次高斯区域取 $c$ 中的二次项，一般情形取线性项。
]
#proof[对 $abs(r) <= epsilon$ 用 Taylor 余项界 $exp(r x) <= 1 + r x + frac(r^2, epsilon^2) exp(epsilon abs(x))$ 得到一步条件指数矩界，再对步数归纳并作 Markov 截断。]

相应的生存估计是：若 $B_0$ 为初始事件，$B_(j+1) = B_j inter E_j$，且 $P(B_j inter E_j^c) <= u_j P(B_j)$，其中 $u_j >= 0$、$sum_(j=0)^infinity u_j < infinity$，则 $P(B_0 inter inter.big_j E_j) >= (1 - sum_j u_j) P(B_0)$。

独立和的无维 Hilbert 空间情形由偶次幂双曲级数的二阶微分方程控制。设 $H$ 为实 Hilbert 空间。

#theorem[Pinelis 无维 Hoeffding 不等式][
设 $(X_i)_(i in s)$ 为相互独立、中心化、可积的 $H$-值随机向量，几乎处处 $norm(X_i) <= D_i$ 且 $sum_(i in s) D_i^2 > 0$。则对任意 $t >= 0$，
$ P lr(\{ omega : t < norm(sum_(i in s) X_i (omega)) \}) <= 2 exp(- frac(t^2, 2 sum_(i in s) D_i^2)) $。
]
#proof[对 $tau mapsto op("cosh")(c norm(u + tau v))$ 求二阶导得到单步确定性界，对零均值随机向量取期望得 $bb(E)[op("cosh")(c norm(u + X))] <= exp(c^2 D^2/2) op("cosh")(c norm(u))$，再对独立和归纳。]

Efron–Stein 型估计给出矩层面的界。设 $(alpha_i, mu_i)$ 为有限族概率测度，$f$ 为乘积空间上的可测函数，$x^(i,y)$ 表示把第 $i$ 个坐标换成 $y$，记
$ V_+(x) = sum_i integral (max(f(x) - f(x^(i,y)), 0))^2 dif mu_i(y) $，并令 $kappa = frac(exp(1/2), 2 (exp(1/2) - 1)) <= 2$。

#theorem[矩 Efron–Stein 不等式][
设 $q >= 2$，随机向量 $X$ 的各坐标独立，$f$ 可测且 $f(X) in L^q$，$h = max(f(X) - bb(E)[f(X)], 0)$。则
$ norm(h)_q <= sqrt(2 kappa q) norm(sqrt(V_+(X)))_q $。
若各坐标差有界 $abs(f(x) - f(x^(i,y))) <= c_i$，则 $norm(f(X) - bb(E)[f(X)])_q <= sqrt(2 kappa q) sqrt(sum_i c_i^2)$，即 McDiarmid 矩不等式，其中 $sqrt(q)$ 的因子不可去掉。
]
#proof[对幂熵建立两因子及有限乘积的张量化不等式，再沿 Efron–Stein 的归纳格式把熵增量控制为条件方差和 $V_+$。]

最后考虑由 Poincaré 不等式导出的集中性。设 $mu$ 满足常数为 $C$ 的 Poincaré 不等式。

#theorem[Poincaré 型次 gamma 集中][
设 $f$ 光滑且 $norm(f') <= K$。则 $f - integral f dif mu$ 具有参数为 $(C K^2, sqrt(C) K / 2)$ 的双侧次 gamma 矩母函数；特别地对 $t >= 0$，
$ mu lr(\{ x : t <= f(x) - integral f dif mu \}) <= exp(- frac(t^2, 2 C K^2 + sqrt(C) K t)) $。
Lipschitz 情形以及高斯、两点 Bernoulli 测度的特例由此得到。
]
#proof[由 Bobkov–Ledoux 的二进递推 $op("mgf")(t) <= (1 - C K^2 t^2/4)^(-1) op("mgf")(t/2)^2$ 迭代并用几何级数控制乘积。]

其余的独立和不等式可以概括如下。Kolmogorov 的下尾不等式给出反向的次高斯界，其指数由总方差 $sum_i bb(E)[xi_i^2]$ 控制。对 $m_0$-依赖的坐标族，按模 $m_0 + 1$ 的剩余类分成 $m_0 + 1$ 个独立子族，次高斯参数为 $c$ 时有 $P(abs(sum_q w_q X_q) >= t) <= 2 exp(- frac(t^2, 2 (m_0+1) c sum_q w_q^2))$。Einmahl–Mason 的首次越界分解给出独立、中心化、有界变量的极大部分和的两尾 Bernstein 界，离散时间鞅的 Bernstein 极大不等式则把方差换成可预测的方差包络。

取值于 $[0, 1]$ 的独立变量满足 $bb(E)[exp(t sum_i X_i)] <= exp(m (exp t - 1))$，其中 $m = sum_i bb(E)[X_i]$，从而上尾由 Bennett 率控制并松弛为 $exp(- m delta^2/(2 + 2 delta/3))$；同一组界对负相关的 $\{0, 1\}$ 值变量成立，均匀抽取固定大小子集所得的指示变量族即为其例。矩阵情形由 Lieb 凹性给出特征值上下尾的 Bennett 型与二次型界，以杠杆分数抽样的行子采样矩阵则给出夹在 $1 - epsilon$ 与 $1 + epsilon$ 之间的 Loewner 夹逼。Mendelson–Pajor 不等式控制独立同分布有界随机向量的经验协方差算子范数偏差。Molloy–Reed 版 Talagrand 不等式适用于具有坐标有界差且各阈值可由少数坐标认证的函数。不支撑在任何真仿射超平面上的独立同分布随机向量，其归一化和的小球概率至多为 $C n^(-1/2)$ 量级；Harper 的正态逼近给出复随机变量线性组合的实部最大值与高斯向量之间的定量距离。

在分布鲁棒框架下，固定均值 $mu$ 与平均绝对偏差 $d$ 的非负分布族非空当且仅当 $0 <= d < 2 mu$；对 $t > mu$，其上尾概率不超过 $d / (2 (t - mu))$，并由两点分布取到等号。条件化于 $(-infinity, t)$ 的截断使闭区间上尾概率单调下降，由此得到单侧 Cantelli 型集中界。

指数平方 Orlicz 条件 $bb(E)[exp(X^2)] <= 2$ 给出尖锐的次高斯方差代理 $log 2$，证明把偶次 Taylor 系数之差按相邻二次型拆分并逐项验证判别式非负。乘积 Laplace 测度上，修正对数 Sobolev 不等式的张量化给出 Ledoux 的两层指数集中。二项分布上尾的 Penrose 型界配合 $sum_n exp(- c n^delta) < infinity$ 给出 Borel–Cantelli 型的几乎必然标度结论。

Rademacher 对称化给出实内积空间中的正交恒等式与 $0 < p <= 2$ 时的 $ell_2 <= ell_p$ 比较，由此得到小批量样本均值的 $p$ 阶有界中心矩界 $bb(E) norm(frac(1,b) sum_(i < b) g(omega_i) - m) <= 2 sigma / b^(1 - 1/p)$。独立穿越时刻的加权嵌套指标部分和满足 $L^2$ 与 $L^4$ 极大不等式。KMT 型树耦合的第一阶段把均值零、方差一且具有指数矩的分布截断为有界核与高斯替换的混合。

== 次指数尾部、无放回抽样与球面上的集中

集中不等式的共同骨架是对矩母函数的控制。设 $(Omega, cal(F), P)$ 为概率空间，以 $bb(E)$ 与 $bb(P)$ 分别记其上的期望与概率。

#definition[次伽马矩母函数][ 随机变量 $X$ 称为具有参数 $(v, c)$ 的右尾次伽马矩母函数，若对每个满足 $t >= 0$ 与 $c t < 1$ 的 $t$，
  $ bb(E) e^(t X) <= exp( v t^2 / (2 (1 - c t)) ) ; $
  若 $X$ 与 $-X$ 同时满足此条件，则称 $X$ 具有双侧次伽马矩母函数。 ]

#theorem[次伽马尾界][ 设 $X$ 具有参数 $(v, c)$ 的右尾次伽马矩母函数，则对每个 $t >= 0$，
  $ bb(P) lr(\{ omega | t <= X(omega) \}) <= exp( - t^2 / (2 (v + c t)) ) ; $
  双侧情形下右端多出因子 $2$，并把 $X$ 换成 $abs(X)$。 ]
#proof[ 对矩母函数作 Chernoff 变换，取有理倾斜 $s = t / (v + c t)$ 即得有理 Bernstein 指数；取 Legendre–Fenchel 最优倾斜则得到精确界 $exp( - (v / c^2) h_1 (c t / v) )$，其中 $h_1 (u) = 1 + u - sqrt(1 + 2 u)$。 ]

参数 $(nu, alpha)$ 的次指数随机变量满足 $abs(t) < 1 / alpha$ 时 $bb(E) e^(t (X - bb(E) X)) <= exp( nu^2 t^2 / 2 )$，其尾部呈两段：$0 <= t <= nu^2 / alpha$ 时为 $exp( - t^2 / (2 nu^2) )$，$t >= nu^2 / alpha$ 时为 $exp( - t / (2 alpha) )$。这两类对独立和、中心化与数乘封闭，并可与次高斯类、单参数次指数类互相转换。次 Weibull 尾部 $bb(P)(abs(X) >= t) <= c_0 exp( - (t / K)^r )$ 经层蛋糕公式给出矩界 $bb(E) abs(X)^p <= c_0 K^p Gamma(p / r + 1)$，$r >= 1$ 时化为 $bb(E) abs(X)^m <= c_0 K^m m!$；代入矩条件即得独立中心化变量之和的 Bernstein 界 $bb(P)(abs(sum_i Y_i) >= t) <= 2 exp( - t^2 / (2 (V + M t)) )$，其中 $V = sum_i v_i$。反方向，Orlicz 条件 $bb(E) exp((X / sigma)^2) <= 2$ 对中心化变量推出方差代理为 $(log 2) sigma^2$ 的次高斯界，此常数由对称 Rademacher 变量取到。

#theorem[Serfling 不等式][ 设有限总体 $A$ 含 $N$ 个元素，权函数 $x : A -> bb(R)$ 满足 $a <= x_u <= b$，均值 $mu = N^(-1) sum_(u in A) x_u$。从所有 $s$ 元子集中均匀抽取 $Q$，则
  $ bb(E) exp( t (sum_(u in Q) x_u - s mu) ) <= exp( t^2 s (b - a)^2 (1 - (s - 1) / N) / 8 ) , $
  从而其尾界带有有限总体修正因子 $1 - (s - 1) / N$。 ]
#proof[ 关键是逐次抽样的鞅方差和满足 $(N - s)^2 sum_(j = N - s)^(N - 1) 1 / j^2 <= s (1 - (s - 1) / N)$。据此把条件矩母函数逐步相乘，再作 Chernoff 变换。 ]

特别地，$N$ 个元素中有 $K$ 个成功时，无放回抽 $s$ 个所得的成功数 $k$ 满足 $bb(P)(lambda sqrt(s) <= abs(k - s K / N)) <= 2 exp( - 2 lambda^2 / (1 - (s - 1) / N) )$。

#theorem[球面上的集中][ 设 $E$ 为 $d$ 维实内积空间，$sigma$ 为单位球面上的均匀概率测度。存在普适常数 $C > 0$，使对球面上每个 $L$-Lipschitz 函数 $f$、其中位数 $m$ 与每个 $r >= 0$，
  $ sigma lr(\{ u | r <= abs(f(u) - m) \}) <= 2 exp( - d r^2 / (C L^2) ) ; $
  以均值为中心的情形以及 $L^p$ 范数的相应转移同样成立。 ]
#proof[ 由高斯对数 Sobolev 不等式与球面测度的径向表示得到球面 Lévy 集中，再把中位数换成期望。 ]

线性投影是最简单的情形：$bb(E) e^(t chevron.l v, xi chevron.r) <= exp( t^2 norm(v)^2 / (2 d) )$。球面上另有几条定量结果：$n >= 12$ 时 $sigma lr(\{ u | t <= sqrt(n) norm(u)_infinity \}) <= 4 n exp( - t^2 / 4 )$，且 $n$ 个均匀向量的期望最大 $L_infinity^n$ 范数不超过 $5 sqrt(log n)$；Shamir 的四阶矩界给出 $sqrt(bb(E) (f - bb(E) f)^4) <= (sqrt(80) / 3) K^2 / d$；König–Kwapień 的尖锐 Khintchine 不等式断言 $n >= 2$、$p >= 2$ 时，独立均匀单位向量 $X_i$ 满足 $( bb(E) norm(sum_i alpha_i X_i)^p )^(1 / p) <= sqrt(2 / n) (Gamma((p + n) / 2) / Gamma(n / 2))^(1 / p) (sum_i alpha_i^2)^(1 / 2)$。

#theorem[特殊酉群上的集中][ 设 $m >= 1$，$mu$ 为 $"SU"(m)$ 上的 Haar 概率测度，$f$ 关于 Frobenius 范数为 $kappa$-Lipschitz。则存在仅依赖于 $m$ 的常数 $C_m > 0$，使
  $ mu lr(\{ U | t <= abs(f(U) - bb(E) f) \}) <= 2 exp( - t^2 / (C_m kappa^2) ) . $ ]
#proof[ 在 $frak("su")(m)$ 上取 Frobenius 标准正交基 $E_a$，由 Killing 形式恒等式 $sum_a norm(lr([E_a, Y]))_F^2 = 2 m norm(Y)_F^2$ 得到 Bakry–Émery 曲率维数不等式 $Gamma_2 (f) >= (m / 2) Gamma(f, f)$，再由熵方法过渡到对数 Sobolev 不等式与集中不等式。 ]

同一套几何还给出指数映射 $exp : frak("su")(m) -> "SU"(m)$ 的满射性。Rademacher 和的向量值情形由熵方法给出：Herbst 论证把二次指数熵不等式变成次高斯尾界，于是对有界线性算子 $T$，范数 $norm(T epsilon)$ 围绕其均值的偏差以 $exp( - c t^2 / norm(T)^2 )$ 的形式衰减；秩一矩阵的 Rademacher 和由矩阵 Bernstein 界与 Rudelson 的层蛋糕期望界控制。Eaton 的优超比较与 Pinelis 的凸序比较给出：若 $f$ 为偶函数、二阶连续可微且 $f''$ 凸，则 $bb(E) f(sum_i a_i xi_i) <= bb(E) f( sqrt(sum_i a_i^2) Z )$，其中 $xi_i$ 为独立 Rademacher 变量，$Z$ 为标准高斯变量。

#theorem[停时序贯 Chernoff 界][ 设 $(cal(H)_j)$ 为单调滤流，$J_j$ 为取值于单位区间的适应随机变量，$A_0 supset.eq A_1 supset.eq ...$ 为可预测的嵌套事件列。若在 $A_j$ 上几乎处处有 $p <= bb(E)(J_j | cal(H)_j)$，则对 $epsilon >= 0$，
  $ bb(P)(A_n inter \{ omega | sum_(j < n) J_j (omega) <= (p - epsilon) n \}) <= exp( - n epsilon^2 / (2 p) ) ; $
  上尾方向以 $bb(E)(J_j | cal(H)_j) <= p$ 为条件给出 $exp( - n epsilon^2 / (2 p + 2 epsilon / 3) )$。 ]
#proof[ 对每一步用单位区间上变量的弦界控制条件矩母函数，沿嵌套事件逐步相乘，再用 Bennett 速率及其有理下界。 ]

嵌套性与可预测性都不可去。沿同一思路，独立部分和的极大不等式与 Prohorov 的二进剥离引理给出带负线性漂移的上确界尾界。对独立同参数的双侧次伽马序列，重对数律的上界成立：几乎处处 $abs(sum_(j < n) X_j) = O(sqrt(n log log n))$，并推出强大数定律；同一结论对中心化多元高斯向量的对称二次型与经验协方差分量成立。

分层多类成对风险估计量是 McDiarmid 型界的直接应用：各层独立抽取 $m$ 个样本，跨层与层内成对均值的经验估计量无偏，其有界差分给出双侧指数尾界与高概率置信界，配合覆盖数即得有限类与一致收敛的 PAC 泛化界。在连续均匀分布的两层样本上，偏差以至少 $1 / 10$ 的概率超过 $1 / sqrt(48 m)$，而无容量限制的 Borel 可测类上确界偏差以概率 $1$ 至少为 $1$，说明容量条件不可去。其余工具沿同一脉络展开：自界函数的 McDiarmid–Reed 下尾 Bernstein 界、样本标准差的指数与分位数集中、凸欧氏 Lipschitz 函数在对数维依赖下的集中，以及概率阶 $O_(bb(P))$ 与 $Omega_(bb(P))$ 的乘法形式及其在和、积与数乘下的封闭性。岭杠杆分数给出矩阵 Chernoff 型的子空间嵌入：按杠杆分数抽样约 $(op("statDim") + 1) log(2 d / delta) / epsilon^2$ 行，即以高概率得到脊 Gram 矩阵在 $(1 - epsilon)$ 与 $(1 + epsilon)$ 之间的 Loewner 近似。

== 凸距离、乘积空间上的集中与向量值 Bernstein 不等式

设 $iota$ 为有限指标集，$(alpha_i, mu_i)$ 为概率空间，记 $X = product_(i in iota) alpha_i$ 与 $mu = product_(i in iota) mu_i$。对 $x, y in X$，令 $Delta(x, y) = lr(\{ i in iota | x_i != y_i \})$ 为不一致坐标集，并以 $delta(x, y) in bb(R)^iota$ 表示其示性向量。

#definition[凸距离与扩大集][
对 $x in X$ 与 $A subset X$，定义
$ d_T(x, A) = sup_(w in bb(R)_+^iota, sum_(i in iota) w_i^2 <= 1) inf_(y in A) sum_(i in Delta(x, y)) w_i . $
当 $A$ 非空时该值有限，且对任意 $y in A$ 不超过 $x$ 与 $y$ 的汉明距离的平方根。集合 $A$ 的 $t$-扩大集为 $A_t = lr(\{ x in X | d_T(x, A) <= t \})$。
]

凸距离具有原对偶刻画：$d_T(x, A)$ 等于不一致向量族 $lr(\{ delta(x, y) | y in A \})$ 的凸包中向量欧氏范数的下确界，并且当 $A$ 非空时该下确界由凸包中唯一的向量达到。对乘积矩形 $A = product_(i in iota) B_i$，有 $d_T(x, A)$ 等于 $x$ 落在矩形之外的坐标个数的平方根。这一几何刻画是下列浓度不等式的核心。

#theorem[凸距离的浓度不等式][
设每个 $alpha_i$ 为标准 Borel 空间。则对任意可测集 $A subset X$ 与 $t >= 0$，
$ mu(A) mu(lr(\{ x in X | d_T(x, A) >= t \})) <= exp(-t^2 / 4) . $
]

#proof[
对紧集 $K$ 先证明指数矩不等式 $mu(K) integral exp(d_T(x, K)^2 / 4) dif mu <= 1$，再由测度的紧内正则性过渡到一般可测集。证明沿坐标个数归纳：单点指标集与乘积矩形是基例，归纳步依赖次水平集与凸包之间的凸 Lipschitz 几何引理。
]

#theorem[凸 Lipschitz 函数的中位数集中][
设 $mu$ 支撑在乘积盒 $B = product_(i in iota) [a_i, b_i]$ 上，各坐标直径不超过 $D > 0$，$f : bb(R)^iota -> bb(R)$ 可测、凸，且关于欧氏范数 $L$-Lipschitz。则对 $f$ 的任一中位数 $m$ 与 $s >= 0$，
$ mu(lr(\{ f <= m \})) mu(lr(\{ m + s <= f \})) <= exp(-s^2 / (4 L^2 D^2)) , $
下尾 $mu(lr(\{ f <= m - s \})) mu(lr(\{ m <= f \}))$ 满足同一界，因而得到围绕中位数的两侧高斯型尾部估计；在单位立方体上取 $D = 1$。
]

#proof[把 $f$ 的次水平集代入凸距离不等式，并利用次水平集到 $f$ 的凸 Lipschitz 几何引理把函数值偏差转化为凸距离的下界。]

#theorem[两级不等式与非均匀差分][
若可测集 $E_1, E_2$ 互不相交，且分别落在 $A_(s_1)$ 与 $A_(s_2)$ 的补集中，则乘积 $mu(A) mu(E_1) mu(E_2)$ 有只依赖于 $s_1, s_2$ 的高斯型指数上界。特别地，若 $f(x) <= f(y) + sum_(i in Delta(x, y)) w_i(x)$，其中 $w_i(x) >= 0$ 且 $sum_(i in iota) w_i(x)^2 <= c$，则对任一中位数 $M$ 与 $t >= 0$，
$ mu(lr(\{ t <= abs(f - M) \})) <= 2 exp(-t^2 / (4 c)) . $
]

#proof[沿树状结构逐坐标暴露，用两层扩大集给出凸距离的下界，再代入两级不等式；单层情形与上下尾形式由同一论证得到。]

#proposition[凸距离与凸性假设的必要性][
对每个 $t >= 3$ 及充分大的 $m$，布尔超立方体 $lr(\{0, 1\})^(2 m)$ 上的半立方体 $H = lr(\{ y | sum_i y_i <= m \})$ 给出反例：在均匀乘积测度下，把凸距离换成汉明距离、甚至其平方根，指数集中不等式均不成立；另一方面，到嵌入半立方体的欧氏距离函数在 $[0, 1]^(2 m)$ 上全局 $1$-Lipschitz、中位数为 $0$ 但非凸，它同样破坏凸 Lipschitz 集中不等式。
]

#theorem[Hilbert 空间中的 Bernstein 型不等式][
设 $H$ 为可分实 Hilbert 空间，$(X_i)_(i in s)$ 相互独立且均值为零。若对一切 $p >= 2$ 有 $integral norm(X_i)^p dif P <= (p! / 2) sigma_i^2 L^(p - 2)$，则对 $u >= 0$，
$ P(lr(\{ u <= norm(sum_(i in s) X_i) \})) <= 2 exp(-u^2 / (2 (sum_(i in s) sigma_i^2 + L u))) . $
若改为 $norm(X_i) <= mu$ 几乎必然且二阶矩不超过 $sigma^2$，则凸 $1$-Lipschitz 观测的指数矩有同型的 Bernstein 控制，从而得到和的范数围绕其期望的尾部不等式，以及单样本、两样本经验平均的偏差界与显式样本复杂度。
]

#proof[先建立单项的指数矩余项估计，再用光滑化的双曲余弦不等式对独立和作归纳；Pinelis–Gross 情形以凸 $1$-Lipschitz 函数的单步指数矩界代替。]

其余结果沿同一主题展开。次高斯性有两种等价刻画：方差代理的指数矩控制与 $L^p$ 矩增长 $norm(X)_p <= B sqrt(p)$ 互相推出（常数显式），中心化单位方差类在独立高斯扰动下稳定，并由此得到平方指数矩与乘积指数矩的精确高斯因子界，以及按色类或分块独立时的和的尾部界。独立次高斯变量的半正定二次型满足次伽马型上尾不等式，阈值由迹、$op("tr")(A^2)$ 与算子范数给出；经 Gram 矩阵可化为 Hilbert 空间中向量和平方范数的偏差界。球面上，$K$-Lipschitz 的正齐次函数在维数 $d >= 2$ 时有方差代理 $K^2 / (d - 1)$ 的精确次高斯集中，而在 $d = 1$ 时失效；酉群上的 Haar 测度对 Frobenius-Lipschitz 函数给出同型集中，并可精确计算共轭平均。组合结构方面，均匀 $q$-子集与均匀排列上的换元 Lipschitz 观测量满足 Azuma–Hoeffding 型指数尾界，由此得到超几何交集大小与随机诱导超图边数的集中；完全有序 $U$-统计量有 Hoeffding 型次高斯界。加权中心化经验分布函数的上确界满足二阶矩界 $16 sum_i w_i^2$ 与 McDiarmid 型指数尾界，并有 Ottaviani 型极大不等式。形状约束下的单侧分位数界（Cantelli、对称 Chebyshev、Gauss 与 Vysochanskij–Petunin）及其锐性，以及由二进树与正态分位数耦合给出的经验桥 $O(log n / sqrt(n))$ 尾界，构成同一图景的另外两端。

== 离散 Hardy–Poincaré 不等式、Hanson–Wright 集中与重对数律

设 $mu$ 为 $bb(N)$ 上的概率测度，记前向差分 $D f(k) = f(k+1) - f(k)$。只有有限多个跳跃的函数在任意有限测度下都属于下述 Dirichlet 定义域，并在一切 $L^p(mu)$ 中。

#definition[生灭 Dirichlet 型与离散 Hardy 常数][
对 $bb(N)$ 上的有限测度 $mu$，令
$ cal(E)(f, g) = sum_(k=0)^infinity D f(k) D g(k) mu(\{k\}) , $
并以 $cal(H)$ 记满足 $f in L^2(mu)$ 且 $cal(E)(f, f) < infinity$ 的函数所成的定义域。若存在 $C >= 0$，使
$ integral (f(k) - f(0))^2 dif mu(k) <= C cal(E)(f, f) $
对一切 $f in cal(H)$ 成立，则称 $mu$ 满足常数为 $C$ 的离散 Hardy 不等式，其最优常数记为 $hat(C)_H$；以方差代替左端即得生灭 Poincaré 不等式及其最优常数 $hat(C)_P$。再定义离散 Muckenhoupt–Miclo 常数
$ C_mu = sup_(k >= 1) mu(lr(\{ l in bb(N) | l >= k \})) sum_(l=0)^(k-1) mu(\{l\})^(-1) . $
]

#theorem[Miclo 离散 Hardy 刻画][
设 $mu$ 为 $bb(N)$ 上每个原子皆为正的概率测度。则
$ C_mu <= hat(C)_H <= 4 C_mu , $
因而 $mu$ 满足某个有限常数的离散 Hardy 不等式，当且仅当 $C_mu < infinity$。
]
#proof[下界由把 Hardy 不等式作用于尾部截断的阶梯函数并展开尾质量得到；上界则对 $f(k) - f(0)$ 作分部求和，再用 Cauchy–Schwarz 不等式与 $C_mu$ 的定义逐段估计。]

结合比较式 $2 mu(\{0\}) hat(C)_H <= hat(C)_P <= 2 hat(C)_H$，可知离散 Hardy 不等式与生灭 Poincaré 不等式彼此等价。记尾质量 $T_k = mu(lr(\{ l in bb(N) | l >= k \}))$，则 $C_mu$ 有限时相邻尾比满足 $1 + C_mu^(-1) <= T_(k-1) / T_k$，且一阶矩满足 $integral k dif mu(k) <= 1 + C_mu$。参数为 $p$ 的几何分布满足 $C_mu <= (1-p)/p^2$；而原子为 $((k+1)(k+2))^(-1)$ 的重尾测度给出反例：$C_mu = hat(C)_H = infinity$，其一阶矩亦为无穷。

#theorem[Hanson–Wright 不等式][
设 $X_1, dots, X_n$ 为相互独立的 $K$-次高斯随机变量，$A$ 为 $n$ 阶实矩阵，$Q(X) = sum_i sum_j A_(i j) X_i X_j$。则对一切 $t >= 0$，
$ P(abs(Q(X) - bb(E) Q(X)) >= t) <= 2 exp( - c t^2 / (K^2 sum_i sum_j A_(i j)^2 + K norm(A) t) ) , $
其中 $norm(A)$ 为算子范数，$c > 0$ 为普适常数。
]
#proof[把二次型拆成对角部分与非对角部分：对角部分用平方变量的次 gamma 矩母函数界；非对角部分用 Bourgain 的随机指标集选择作解耦，把矩母函数化为乘积空间上的双线性型，再逐坐标求期望。]

高斯坐标与 Rademacher 坐标分别给出更好的常数。若仅假设指数 Orlicz 范数 $norm(Y)_(psi_2) <= b$，则 $Y$ 为 $2 b^2$-次高斯，并由此得到 Lamperski 型的单侧尾界。作为应用，Hutchinson 迹估计 $hat(tau)(omega) = sum_i sum_j A_(i j) X_i(omega) X_j(omega)$ 对独立、中心化且二阶矩为一的探测向量无偏。Rademacher 探测时，对称矩阵的方差恰为 $2 sum_(i != j) A_(i j)^2$；实高斯探测时方差为 $2 sum_i sum_j A_(i j)^2$，取 $m$ 个独立探测的平均使方差降为原来的 $1/m$，并由上述尾界给出以 Frobenius 范数、精度与置信度表示的样本复杂度。复 Hermitian 矩阵的情形化为其实部二次型。

球面平均矩母函数定义为 $Phi(lambda, x) = integral_S exp(lambda lr(chevron.l l, x chevron.r)) dif sigma(l)$，其中 $sigma$ 为单位球面上的均匀概率测度；对半正定矩阵 $M$ 再令 $Phi_M(lambda, x) = Phi(lambda, M^(1/2) x)$。由正交不变性，$Phi(lambda, x)$ 只依赖于 $lambda norm(x)$，故可写成 $d$ 维径向剖面 $phi_d(lambda norm(x))$。其幂级数核 $K_d(q) = sum_k c_(d k) q^k$ 的系数满足 $(2k+2)(2k+d) c_(d, k+1) = c_(d k)$，核本身满足 $4 q K_d''(q) + 2 d K_d'(q) = K_d(q)$，并有高斯上界 $K_d(q) <= exp(q/2)$。

#theorem[球面平均矩母函数的指数下界][
设 $d > 0$，$epsilon in (0, 1)$，$r >= 0$。则
$ (1 - epsilon^2)^(d/2) exp(epsilon r) <= phi_d(r) . $
对指标集非空、$M$ 半正定的情形，相应地有
$ (1 - epsilon^2)^(n/2) exp(epsilon abs(lambda) norm(M^(1/2) x)) <= Phi_M(lambda, x) , $
并且 $Phi_M(lambda, x)^k <= Phi_M(k lambda, x)$。
]
#proof[由矩系数递推导出径向常微分方程，再用比较论证得到指数下界；最后一个不等式是对球面测度逐点应用 Jensen 不等式。]

一维时 $phi_1(r) = cosh r$；$d = 0$ 时上述下界不成立，说明正维数假设必要。结合高斯上界与指数下界，可得随机向量加权范数的次高斯型集中不等式。

#theorem[Hartman–Wintner 重对数律][
设 $(X_i)_(i >= 1)$ 为相互独立同分布的实随机变量，$0 < sigma^2 = "Var"(X_1) < infinity$，$S_n = sum_(i=1)^n (X_i - bb(E) X_1)$。则几乎必然
$ limsup_(n -> infinity) S_n / sqrt(2 sigma^2 n log log n) = 1 , quad liminf_(n -> infinity) S_n / sqrt(2 sigma^2 n log log n) = -1 . $
]
#proof[先由截断与 Kolmogorov 极大不等式得到 $(1+epsilon)$ 的最终上界，再由独立增量与中心极限定理给出 $(1-epsilon)$ 的频繁振荡，两者合并即得。]

借助正交规范基与 Parseval 恒等式，对取值于有限维实内积空间的独立同分布序列可得范数型上界
$ limsup_(n -> infinity) norm(S_n) / sqrt(2 n log log n) <= sqrt(bb(E) norm(X_1 - bb(E) X_1)^2) $
几乎必然成立。Rademacher 无穷乘积给出非退化实例；参数为 $(1, 3/2)$ 的 Pareto 分布则说明去掉有限方差假设后结论失效。

#proposition[四次矩 Paley–Zygmund 窗口下界][
设概率空间上的 $Z$ 满足 $Z in L^4$，$bb(E) Z^2 = v_2 > 0$，$bb(E) Z^4 <= M_4$。则对任意 $theta in (0, 1)$、相对于 $sqrt(v_2)$ 充分小的 $a >= 0$ 以及任意 $b > 0$，事件 $lr(\{ omega | a < abs(Z(omega)) < b \})$ 的概率有只依赖于 $theta$、$v_2$、$M_4$ 的正下界。特别地，独立的单位方差次高斯变量之差满足这样的下界。
]

这是对截断变量应用 Paley–Zygmund 不等式、并用二阶与四阶矩控制截断误差所得；它说明独立次高斯变量之差不会过度集中在零附近。

== 超几何分布、超图多项式与矩阵 Bernstein 型集中不等式

设 $0 < K <= N$，$n <= N$。从含有 $K$ 个标记元素的 $N$ 元总体中不放回地抽取 $n$ 个，记抽得的标记元素个数为 $X$，其均值为 $mu = K n / N$。超几何分布的中位数可以由均值精确控制。

#theorem[超几何中位数定理][
  设 $0 < N$，$K <= N$，$n <= N$，$m$ 为非负整数。若 $m N <= K n$，则
  $ "Pr"(m <= X) >= 1 / 2. $
]
#proof[
  每个超几何分布都可实现为某个泊松–二项分布，于是结论化为泊松–二项分布的中位数定理；后者由二项分布的中位数不等式，以及 Beta 分布的中位数不超过均值、不小于众数这两个不等式归纳得到。
]
条件 $m N <= K n$ 关于取整是尖锐的：$N = 5$、$K = 1$、$n = 2$、$m = 1$ 时该概率为 $2 / 5 < 1 / 2$。

#theorem[凸比较与超几何尾界][
  设 $E$ 为实向量空间，$S subset E$ 为凸集，$phi$ 为 $S$ 上的凸函数，$x_1, dots, x_N in S$。设 $pi$ 为 $lr(\{1, dots, N\})$ 上的均匀随机排列，$sigma_1, dots, sigma_n$ 为独立均匀的指标，则
  $ bb(E) phi(sum_(i=1)^n x_(pi(i))) <= bb(E) phi(sum_(i=1)^n x_(sigma_i)); $
  凹函数时不等号反向。特别地，对 $0 < M < N$、$p = M / N$、$0 < t$ 且 $p + t < 1$，
  $ "Pr"((p + t) n <= X) <= exp(- n D(p + t parallel p)), $
  其中 $D(q parallel p) = q log(q / p) + (1 - q) log((1 - q) / (1 - p))$；对一切 $t >= 0$ 还有次高斯界 $"Pr"((p + t) n <= X) <= exp(- 2 t^2 n)$。乘性 Chernoff 界及其变体给出 $delta in [0, 1]$ 时的上尾界 $exp(- mu delta^2 / 3)$ 与二次型下尾界。
]
#proof[
  固定其余指标，逐次把一个重复出现的指标换成未出现的指标，并用凸性把有放回抽样的项写成无放回抽样的项的凸组合；由此超几何分布的矩母函数被参数为 $n$、$p$ 的二项分布控制，再结合指数矩的 Markov 不等式与二元 Pinsker 不等式 $2 (q - p)^2 <= D(q parallel p)$ 即得。
]

#definition[多重超图多项式][
  设 $H$ 为顶点集 $V$ 上的有限多重超图，$w$ 为边权函数。定义
  $ f(x) = sum_(e in "E"(H)) w_e product_(v in e) x_v. $
  对顶点子集 $A$，部分多项式为 $f_A (x) = sum_(e supset.eq A) w_e product_(v in e without A) x_v$，它在参数为 $p$ 的独立 Bernoulli 采样下的期望为 $bb(E)_p [f_A] = sum_(e supset.eq A) w_e p^(abs(e without A))$。记 $mu_i = max_(abs(A) = i) bb(E)_p [f_A]$，$mu = max_(0 <= i <= abs(V)) mu_i$。
]

#theorem[超图多项式的集中不等式][
  对每个 $k$，存在只依赖 $k$ 的常数 $C, C' > 0$，使得对边大小不超过 $k$、权非负的多重超图 $H$ 与独立 Bernoulli 顶点采样，偏离量 $abs(f - bb(E) f)$ 的尾概率由 $mu$ 与各阶部分期望控制，其指数中 $lambda$ 的幂次为 $lambda^k$；把 $lambda^k$ 换成 $lambda^(k/2)$ 时结论不成立。
]
#proof[
  对 $L^q$ 矩作关于顶点的归纳，每一步用 Efron–Stein 不等式控制 $f$ 的正部增量，再由矩界与 Markov 不等式得到指数尾界。对均匀 $t$-子集采样，先用单调非负观测量对 Bernoulli 乘积期望之比不超过 $2$ 的比较把问题化回独立情形，并得到带 $(log n)^k$ 因子的上尾界；常数 $2$ 不能换成 $1$。
]

#theorem[矩阵 Bernstein 不等式][
  设 $Z_1, dots, Z_n$ 为独立、中心化、几乎必然对称的随机 $d times d$ 实矩阵，$norm(Z_i) <= b$，且 $V = sum_i bb(E) Z_i^2$ 半正定。则对 $s >= 0$，
  $ "Pr"(lambda_max(sum_i Z_i) >= s) <= d exp(- s^2 / (2 (norm(V) + b s / 3))), $
  两侧算子范数的界把 $d$ 换成 $2 d$。若以 $V$ 的内在维数 $op("tr")(V) / norm(V)$ 代替 $d$，则分别得到前置因子为 $2$ 与 $4$ 的无维数界。
]
#proof[
  由迭代的 Lieb 凹性，迹指数矩母函数被各因子矩母函数之积控制；再用 $op("tr")(exp(c V) - 1) <= (op("tr")(V) / norm(V)) (exp(c norm(V)) - 1)$ 与标量 Bernstein 矩母函数不等式，对参数优化后应用 Markov 不等式。
]

上述矩阵不等式有一系列变体。只假设单侧上界 $Z_i <= b$ 时结论仍成立，所得尾界只依赖 $b$、$norm(V)$ 与内在维数；对不放回抽样，借助迹指数矩母函数的 Hoeffding 型比较可得到同样的界。Oliveira 的形式允许矩阵不中心化，此时方差代理取 $sum_i bb(E) M_i^2$。对矩形矩阵，用 Girko 或 Jordan–Wielandt 的对称膨胀把算子范数化为最大特征值，前置因子为两个维数之和；对向量，膨胀平方的内在维数至多为 $2$，从而得到无维数的向量 Bernstein 界。借助有限维 Galerkin 压缩的范数逼近，结论可提升到可分实 Hilbert 空间上的自伴算子；通过实化可进一步处理复矩阵，并推出欧氏空间与 Hilbert 空间中样本协方差算子的集中不等式。若去掉有界性而只要求最大谱范数的 $psi_1$ 范数有限，则有带绝对常数的无界内在维数版本。对尾界作层蛋糕积分，还得到期望估计 $bb(E) norm(sum_i Z_i) <= sqrt(2 norm(V) log(2 d)) + b log(2 d) / 3$。

在 Lindeberg 型比较中，需要把示性函数光滑化。取五次 Hermite 阶梯函数 $q$，它在 $t <= 0$ 处为 $0$，在 $[0, 1]$ 上为 $10 t^3 - 15 t^4 + 6 t^5$，在 $t >= 1$ 处为 $1$。则 $q$ 二阶连续可微，$abs(q') <= 2$，$abs(q'') <= 6$，$q''$ 以 $60$ 为 Lipschitz 常数，三次 Taylor 余项不超过 $10 abs(h)^3$。对 $eta > 0$ 作缩放 $phi_(eta, t)(x) = q((t - x) / eta)$ 并取各坐标之积，可得偏导数界 $2 eta^(-1)$、$6 eta^(-2)$ 以及相应的多变量三次余项界。

== 矩阵加权 Poincaré 不等式与离散对数 Sobolev 集中

矩阵值权给出向量值函数的积分结构。设 $Omega subset.eq bb(R)^n$ 为开集，$M : bb(R)^n -> bb(R)^(d times d)$ 为连续可积的矩阵值权，并在 $Omega$ 上逐点正定。

#definition[矩阵加权均值与方差][
设 $Z = integral_Omega M(g) dif g$ 为矩阵总质量。对 $f : bb(R)^n -> bb(R)^d$，定义
$ bar(f)_M = Z^(-1) integral_Omega M(g) f(g) dif g, quad op("Var")_M (f) = integral_Omega lr(chevron.l f(g) - bar(f)_M, M(g) (f(g) - bar(f)_M) chevron.r) dif g. $
当 $Omega$ 非空时 $Z$ 正定，故均值有定义；方差恒非负，并满足分解 $op("Var")_M (f) = integral_Omega lr(chevron.l f(g), M(g) f(g) chevron.r) dif g - lr(chevron.l bar(f)_M, Z bar(f)_M chevron.r)$。
]

曲率条件由矩阵值 Bakry–Émery 张量给出：其 $(i, j)$ 块为 $cal(R)_(i j) = (partial_i M) M^(-1) (partial_j M) - partial_i partial_j M$，这些块拼成一个 $(n d) times (n d)$ 矩阵 $cal(R)$，与之比较的是分块度量 $cal(G)(g) = I_n times.o M(g)$。

#theorem[矩阵加权 Poincaré 不等式][
设 $M$ 光滑、逐点正定且可积，并存在 $kappa > 0$ 使 $kappa cal(G)(g) <= cal(R)(g)$ 对一切 $g in bb(R)^n$ 成立。则对每个光滑紧支的 $f : bb(R)^n -> bb(R)^d$，
$ op("Var")_M (f) <= frac(1, kappa) sum_(i=1)^n integral_(bb(R)^n) lr(chevron.l partial_i f(g), M(g) partial_i f(g) chevron.r) dif g. $
]
#proof[
在球 $B(0, 3R)$ 上对弱解 $- sum_i partial_i (M partial_i u) = M h$ 建立带光滑截断的四项 Bochner–Bakry–Émery 恒等式，曲率下界使其中的 Hessian 项非负，得到全局曲率不等式。再对移位预解式 $(-L + epsilon I) u_epsilon = f - bar(f)_M$ 令 $epsilon -> 0$，并用光滑紧支逼近把结论从测试函数推广到 $C^1$ 类。
]

一维标准高斯权与线性观测量满足全部假设；曲率下界则不能放大到超过其真实值，否则该不等式失效。

离散一侧的出发点是一个统一的差核。

#definition[p-对数 Sobolev 核][
对 $p in bb(R)$ 记 $p' = p/(p-1)$，并令
$ H_p (x) = cases((x - 1) log x & "若" p = 1, p p' (x^(1/p) - 1) (x^(1/p') - 1) & "否则") , $
其齐次化形式为 $K_p (a, b) = a H_p (b/a)$，$a, b > 0$。
]

当 $p in (0, 2]$ 时，$H_p$ 在 $(0, infinity)$ 上凸，在 $1$ 处取零且导数为零；$K_p$ 对两个变量对称、正齐次、非负，而 $p |-> K_p (a, b)$ 在 $(0, 2]$ 上递减。$p = 2$ 时 $H_2 (x) = 4 (sqrt(x) - 1)^2$，且对 $x >= 1$ 恒有 $(log x)^2 <= H_p (x)$。

设 $mu$ 为 $bb(N)$ 上处处正的概率测度，生灭生成元为 $L f (k) = D f (k) - (mu_(k-1)/mu_k) D f (k-1)$，其中 $D$ 为前向差分；其 Dirichlet 型满足分部积分 $cal(E)(f, g) = - integral f L g dif mu$。$p$-能量为 $cal(E)_p^("bd") (f) = sum_k K_p (f(k), f(k+1)) mu_k$，并有 $cal(E)(sqrt(f), sqrt(f)) = cal(E)_2^("bd") (f)/4$ 与 $cal(E)_1^("bd") (f) = cal(E)(f, log f)$。

#theorem[生灭链的 p-对数 Sobolev 不等式与尾部估计][
设 $mu$ 为 $bb(N)$ 上处处正的概率测度，$p in (0, 2]$，$C > 0$。若对所有正且有限跳跃的 $f$ 有
$ "Ent"_mu (f) <= frac(C, 4) cal(E)_p^("bd") (f), $
则 $mu$ 满足常数 $C$ 的 Poincaré 不等式；对 $0 <= q <= p$，$mu$ 也满足 $q$-对数 Sobolev 不等式，常数仍为 $C$。若 $p in (0, 1]$，则 $k |-> e^(lambda k)$ 对一切 $lambda > 0$ 可积，且存在 $c > 0$ 使当 $n$ 充分大时 $c p n log n <= log (1/mu([n, infinity)))$。
]
#proof[
先用非降主控 $g(n) = f(0) + sum_(k < n) max(D f (k), 0)$ 把测试函数化为单调函数，其 $p$-能量不超过原来的。再把尾部熵写成水平集上的积分，并以 $K_p$ 的逐步伸缩所构成的变分转移代价控制每一步，由此得到只须对单调函数验证的充分判据；指数可积性与尾部估计则由 Herbst 方法给出。
]

两点测度满足常数 $4$ 的 $p$-对数 Sobolev 不等式，而几何测度对任何 $p in (0, 2]$ 与任何常数都不满足，这说明 $p$-对数 Sobolev 不等式严格强于 Poincaré 不等式。

在乘积空间上，若有界非负可测函数 $Z$ 带有逐坐标的去一近似 $Z_i$，使 $0 <= Z - Z_i <= 1$ 且 $sum_i (Z - Z_i) <= a Z + b$，则称 $Z$ 为 $(a, b)$-自界的。

#theorem[自界函数的集中不等式][
设 $Z$ 是有限乘积概率空间上有界非负可测的 $(a, b)$-自界函数，其中 $a >= 1$，$b >= 0$。则对一切 $t >= 0$，
$ P lr(\{ Z <= bb(E) Z - t \}) <= exp lr((- t^2 / (2 (a bb(E) Z + b)))) . $
此外 $Z - bb(E) Z$ 具有次 gamma 矩母函数，因而上尾有 $exp(- c t^2 / (v + b t))$ 型的界，方差代理 $v$ 与 $a bb(E) Z + b$ 同阶。
]
#proof[
熵方法：对 $s |-> bb(E) e^(- s Z)$ 求导，用自界条件把熵项化为 $a$ 乘以 Bennett 余项，再由缩放指数主控 $a phi (s) + s <= (e^(a s) - 1)/a$ 闭合微分不等式；$a >= 1$ 是这一主控成立的充要条件。上尾则对正倾斜重复同一论证并优化参数。
]

二次型是自界与矩母函数方法的标准应用场景。

#theorem[有限样本 Hanson–Wright 不等式][
设随机向量 $X = (X_1, dots, X_n)$ 的坐标相互独立，且每个 $X_i$ 为尺度 $K$ 的次高斯变量，$A$ 为非零的 $n times n$ 实矩阵。则中心化二次型 $X^top A X - bb(E)(X^top A X)$ 具有次 gamma 矩母函数，并对 $t >= 0$ 满足双侧尾部界，其高斯型区域由 $K^4 norm(A)_F^2$ 决定，指数型区域由 $K^2 norm(A)_("op")$ 决定。若各坐标方差均为 $1$，则 $bb(E)(X^top A X) = op("tr") A$。
]
#proof[
把 $A$ 分为对角部分与非对角部分。对角部分直接展开矩母函数；非对角部分先用 Bourgain 解耦把坐标换成独立副本，再作高斯比较，最后合并两部分的次 gamma 参数。
]

== 条件自由概率与配置模型

设 $R$ 为交换半环，$A$ 为 $R$-代数，$phi : A -> R$ 为线性泛函。布尔独立性是非含幺子代数族上最弱的独立性概念之一，它要求交错词上的混合矩完全分解。

#definition[布尔独立性][设 $(I_i)_(i in iota)$ 为 $A$ 的非含幺子代数族。称该族关于 $phi$ 布尔独立，如果对任意 $n >= 1$、相邻指标两两不同的指标 $i_1, dots, i_n$ 以及 $a_k in I_(i_k)$，有 $ phi(a_1 dots.c a_n) = product_(k=1)^n phi(a_k). $]

该性质对子代数、子族以及保持泛函的代数同态封闭；元素 $a_i$ 的布尔独立性由它们生成的非含幺子代数定义，来自不同子代数的两个或三个元素分别满足 $phi(a b) = phi(a) phi(b)$ 与 $phi(a b c) = phi(a) phi(b) phi(c)$。$3 times 3$ 有理矩阵的例子表明这一条件既非空洞也不恒真，且与自由独立性严格分离。

条件自由独立性由一对泛函给出，它把自由独立性与一个分解条件结合起来。

#definition[条件自由独立性][设 $A$ 为含幺 $R$-代数，$phi, psi : A -> R$ 为线性泛函。称含幺子代数族 $(B_i)_(i in iota)$ 关于 $(phi, psi)$ 条件自由独立，如果 $(B_i)$ 关于 $psi$ 自由独立，并且对任意非空交错词 $a_1 dots.c a_n$（其中 $a_k in B_(i_k)$ 且 $psi(a_k) = 0$）有 $ phi(a_1 dots.c a_n) = product_(k=1)^n phi(a_k). $]

当 $phi = psi$ 时这就退化为通常的自由独立性，归一化时 $phi$ 在所有 $psi$-中心化的交错词上分解。该性质在子代数、子族与代数同态下封闭，可沿任意映射的纤维合并，归一化时可增删标量子代数。归一化情形下三阶交错矩满足 $ phi(a b a') = psi(b) phi(a a') + (phi(b) - psi(b)) phi(a) phi(a'), $ 其中 $a, a' in B_i$，$b in B_j$，$i != j$。$4 times 4$ 有理矩阵给出条件自由独立而不自由独立的例子。

累积量为这两种独立性提供判别工具。设 $s$ 为线性序中的有限位置集，$n = |s|$，则 $s$ 的区间分拆共有 $2^(n-1)$ 个；布尔累积量由区间分拆上的 Möbius 反演定义，即 $ b_s^phi(a) = sum_pi (-1)^(|pi| - 1) product_(B in pi) phi(product_(i in B) a_i). $ 由此得到矩—累积量公式 $ phi(product_(i in s) a_i) = sum_pi product_(B in pi) b_B^phi(a) $ 与累积量的唯一性，二阶布尔累积量正是协方差；布尔累积量对每个变元可加，并且在布尔独立族上可加。

#theorem[混合累积量判别法][非含幺子代数族关于 $phi$ 布尔独立，当且仅当所有混合布尔累积量都为零，这里不需要 $phi(1) = 1$。对归一化的 $phi, psi$，含幺子代数族关于 $(phi, psi)$ 条件自由独立，当且仅当所有混合 $psi$-自由累积量与混合条件自由累积量同时为零。]

条件自由累积量由非交叉分拆递归定义：分拆的每个外块贡献一个条件自由累积量，每个内块贡献一个 $psi$-自由累积量。相应的矩—累积量公式对非交叉分拆求和；$phi = psi$ 时它就是自由累积量，而当内块的 $psi$-累积量全为零时它退化为布尔累积量。条件自由累积量对每个变元可加，阶数至少为二时对标量平移不变；乘法泛函的高阶自由累积量恒为零。

用非交换词级数可以把上述关系写成函数方程。多变元布尔累积量级数 $eta^phi$ 与条件自由累积量级数 $R^(phi, psi)$ 的常数项为零，矩级数分别记为 $M^phi$ 与 $M^psi$。归一化时有 $(1 - eta^phi) M^phi = 1$，因而 $eta^phi = 1 - (M^phi)^(-1)$。结合左右移代入可得 Bożejko–Leinert–Speicher 关系：布尔累积量级数等于条件自由累积量级数经右移代入后与 $M^psi$ 的乘积；Voiculescu 的自由函数方程则说矩级数等于 $1$ 加上自由累积量级数的右移代入。在自伴自由代数上，线性泛函与词级数一一对应，由此可定义布尔加法卷积与自由加法卷积，它们分别使相应的累积量级数相加。

下面转向配置模型。

#definition[配置模型][设 $V$ 为有限顶点集，$d : V -> bb(N)$ 为半边数序列。半边是二元组 $(v, j)$，其中 $j < d(v)$；配置 $C$ 是半边集上的无不动点对合，其全体记为 $"CM"(d)$。擦除自环与重边后得到简单图 $G(C)$。]

记 $L = sum_(v in V) d(v) = 2m$。配置总数为 $(2m - 1)!! = (2m)! / (2^m m!)$，因而包含 $r$ 条互不相交的指定配对的概率不超过 $(2m - 2r + 1)^(-r)$，单条配对的概率恰为 $(2m - 1)^(-1)$。

对 $A subset V$ 记 $s = "vol"_d(A) = sum_(v in A) d(v)$，并令 $e_C(A, A^c)$ 为跨越该割的多重边数。若 $s = r + 2a$ 且 $L - s = r + 2b$，则 $ "Pr"_d(e_C(A, A^c) = r) = (2^r m! / (r! a! b!)) / binom(2m, s). $ 结合 Stirling 估计与二元熵 $H(p) = -p log p - (1 - p) log(1 - p)$ 的单调性，可以把这一精确分布换成指数型上界。

#theorem[小割衰减与电导][设 $L = 2m$ 且 $1 <= s <= L / 2$。则 $ "Pr"_d(e_C(A, A^c) <= s / 100) <= sqrt(2) exp(- (2 / 5) L H(s / L)), $ 而零割概率不超过 $sqrt(2) exp(- (L / 2) H(s / L))$。若每个顶点满足 $d(v) >= 3$，则 $ "Pr"_d(G(C) "不连通") <= 1000 / L, $ 并且此时一致地存在正的电导下界。]

电导条件给出确定性的直径界：若每个非空且半边体积不超过 $L / 2$ 的集合都满足 $phi "vol"_d(A) < e_C(A, A^c)$，则 $G(C)$ 连通且 $ "diam" G(C) <= (2 / log(1 + phi)) log L + 2. $ 当半边总体积为多项式或线性、或者最大度有界时，这给出 $O(log n)$ 的直径界。把每个顶点拆成若干个半边数属于 ${3, 4, 5}$ 的拷贝，可以得到保持均匀分布的配置双射。

#theorem[巨分量相变][设顶点集序列与度数序列满足 Janson–Łuczak 正则性，极限度分布为 $p$。若 $p(1) < sum_(j=3)^infinity j (j - 2) p(j)$，记 $xi_p$ 为方程 $g_p'(s) = mu_p s$ 在 $(0, 1]$ 中的最小根，其中 $g_p$ 与 $mu_p$ 分别为 $p$ 的概率母函数与均值，则最大分量的顶点数、其中度为 $j$ 的顶点数以及多重边数都依概率收敛到由 $xi_p$ 决定的常数。]

== 接触过程的相变

设 $G = (V, E)$ 为简单图，$lambda$ 为感染率：感染者以速率 $1$ 恢复，并沿每条边以速率 $lambda$ 传染。组合工具是有限指标集 $I$ 上的乘积 Bernoulli 测度：参数 $pi = (pi_e)_(e in I)$ 下配置 $omega$ 的权为 $product_(e in I) pi_e^(omega_e) (1 - pi_e)^(1 - omega_e)$，加权求和即得期望与概率，并满足边缘化与独立分解。沿 logistic 轨道 $p(u) = frac(e^u p_0, (1 - p_0) + e^u p_0)$（满足 $p' = p(1 - p)$）对单调事件求导，导数为各坐标翻转概率之和，这是 Margulis–Russo 公式；单调事件的概率关于参数向量单调。

#definition[Harris 图环境][
环境 $omega$ 为每个顶点 $u$ 指定恢复标记集 $R_u (omega) subset bb(R)$，为每个有序对 $(u, v)$ 指定箭头集 $A_(u v)(omega) subset bb(R) times bb(R)$；$(t, r) in A_(u v)(omega)$ 表示时刻 $t$ 有一条阈值为 $r$ 的箭头由 $u$ 指向 $v$，当 $u, v$ 相邻且 $r in [0, lambda)$ 时称其在速率 $lambda$ 下活跃。开感染路径 $(s, u) arrow.r.squiggly (t, v)$ 归纳定义：$u$ 在 $[s, t]$ 上无恢复标记时可原地停留，遇到活跃箭头时可跳到相邻顶点。初始感染集 $A$ 在时刻 $t$ 的感染集为 $xi_t^A (omega) = lr(\{ v in V | exists u in A, (0, u) arrow.r.squiggly (t, v) \})$。环境可作时间平移 $theta_s omega$、以 $T$ 为终点的反射 $cal(R)_T omega$（时刻变为 $T - tau$，箭头端点互换），也可沿顶点映射拉回。
]

#theorem[路径式的聚合自对偶][
对任意 $t >= 0$ 与 $A, B subset V$，$xi_t^A (omega) inter B != emptyset$ 当且仅当 $xi_t^B (cal(R)_t omega) inter A != emptyset$。
]

把从 $A$ 通往 $B$ 的开路径反向：反射把箭头时刻变为 $T - tau$ 并互换端点，恢复标记随之反射，故反向路径恰是反射环境中从 $B$ 通往 $A$ 的开路径，反向映射给出逆命题；路径可在任意中间时刻分解为两段，拼接性质同时给出 Chapman–Kolmogorov 分解。

典型概率空间上，每个顶点配一条速率为 $1$ 的恢复时钟流，每个有序对配一条速率为 $lambda$ 的箭头流，各流为独立的单位速率指数间隔序列，其无穷乘积测度给出典型环境；可数图上几乎必然没有同时发生的活跃箭头，相关事件均可测，有限图上图表示给出的期望与半群完全一致。在确定性时刻 $t$ 把每条时钟流拆成 $[0, t]$ 上的过去部分与 $t$ 之后重启的未来部分，二者独立且各自保持原测度，由此得到感染集的半群复合与多时刻 Harris–FKG 不等式。

有限图上感染配置是 $V$ 的有限子集，生成元 $cal(L)_(G, lambda)$ 由恢复跳跃与沿边的传染跳跃速率给出，半群为 $P_t = exp(t cal(L)_(G, lambda))$。它关于击中核 $H(xi, eta) = bb(1)_(xi inter eta != emptyset)$ 自对偶，保持包含单调性、并次可加性以及关于子图和速率的单调性，并在边封闭的两两不交的顶点块上分解为各诱导子图半群的乘积。动态 Harris–FKG 断言单调可观测量 $f, g$ 满足 $(P_t f)(xi) (P_t g)(xi) <= (P_t (f g))(xi)$。每个有限图上存在 $delta in (0, 1]$ 使存活概率经单位时间后至多为 $1 - delta$，故有限图上存活概率随时间趋于零。

记 $s_t (G, lambda, A)$ 为包含 $A$ 的有限顶点集上有限子图存活概率的上确界，$theta (G, lambda, A) = inf_(t >= 0) s_t (G, lambda, A)$，并令 $lambda_c (G, v)$ 为使 $theta (G, lambda, lr(\{v\})) > 0$ 的非负速率的下确界；有限图上 $theta = 0$ 且 $lambda_c = infinity$。

#theorem[亚临界灭绝与 Hammersley 下界][
设图的最大度不超过 $Delta$，$A$ 为有限初始集。若 $op("max")(lambda, 0) Delta < 1$，则 $s_t (G, lambda, A) <= abs(A) e^(-(1 - op("max")(lambda, 0) Delta) t)$ 且 $theta (G, lambda, A) = 0$；若每个顶点的邻域至多含 $Delta$ 个点且 $Delta >= 1$，则 $lambda_c (G, v) >= 1 / Delta$。
]

#proof[
对感染质量 $cal(N)(xi) = abs(xi)$ 计算生成元：每个感染者以速率 $1$ 减少一点，每条边至多以速率 $lambda$ 增加一点，故 $(cal(L) cal(N))(xi) <= (op("max")(lambda, 0) Delta - 1) cal(N)(xi)$。由此得质量的指数衰减，再对有限子图取上确界；令 $t -> infinity$ 即得灭绝，并给出临界速率的下界。超临界一侧由 $lambda_c$ 的定义与单调性得到。
]

砖块重整化需要两个组合输入。其一是两点全感染门：若 $u, v$ 相邻，$lambda >= 1$，$h >= 0$，且 $u in xi$ 或 $v in xi$，则时间 $h$ 后 $u, v$ 同时感染的概率至少为 $e^(-2h) - e^(-(1 + lambda) h)$；单边传染下界由同一计算给出。其二是第一象限上的有向点渗流：记 $theta_("op")(p)$ 为从原点出发的湿簇无限的概率，若 $p in (255/256, 1]$，则
$ 1 - theta_("op")(p) <= (1 - p) + frac(1, 4) sum_(m = 0)^infinity (16 sqrt(1 - p))^(m + 2) . $
这是 Peierls 论证：有限湿簇的有向对偶边界是锚定的简单有向闭轮廓，按长度与其右手象限上的闭格点数分层计数即得。

#theorem[整数格点上的 Harris 相变][
对每个 $d >= 1$ 与 $x in bb(Z)^d$，
$ 0 < frac(1, 2 d) <= lambda_c (bb(Z)^d, x) <= 45056 < infinity . $
]

#proof[
下界由期望质量衰减给出，因为 $bb(Z)^d$ 的度为 $2 d$。上界：取 $T > 0$ 与 $lambda >= 1$，令 $p = e^(-2T) - e^(-(1 + lambda) T)$，把第一象限的格点 $(x, y)$ 对应到直线上的两点门区间 $I_(x y) = lr(\{x - y, x - y + 1\})$；同层的门区间两两不交，相邻层的恰交于一点。由两点全感染门界与块分解，直线上沿砖块方向的存活概率控制参数为 $p$ 的有向点渗流，即 $theta_("op")(p) <= theta (bb(Z), lambda, 0)$。取 $lambda = 45056$ 及适当的 $T$ 使 $p >= 1023/1024$，此时 $theta_("op")(p) >= 895/1024$；直线到 $bb(Z)^d$ 的图嵌入把结论搬到所有维数。
]

零维格点上对一切 $lambda$ 都有 $lambda_c = infinity$。对 $d$ 次正则树 $bb(T)^d$，$d <= 1$ 时树有限，故 $lambda_c = infinity$；$d >= 2$ 时 $1/d <= lambda_c (bb(T)^d, v) <= 45056$，且 $bb(T)^2$ 与 $bb(Z)$ 的临界速率相同。把存活加强为某固定顶点在任意大时刻仍被感染，即局部存活，它蕴含整体存活，临界速率不小于 $lambda_c$；有限图上局部存活概率恒为零，亚临界时期望灭绝时间有限。

== 随机控制：漂移加惩罚、动态规划与 HJB 验证

排队网络的约束控制可化为虚拟队列的稳定性问题。给定约束过程 $Y(t)$ 与初值 $Q_0$，虚拟队列由 $Q(0) = Q_0$ 与 $Q(t+1) = "max"(Q(t) + Y(t), 0)$ 递归给出。

#definition[漂移加惩罚界][一步二次漂移 $Delta(t) = Q(t+1)^2 - Q(t)^2$ 满足 $Delta(t) <= Y(t)^2 + 2 Q(t) Y(t)$；因此对惩罚权重 $V$ 与惩罚过程 $P(t)$，有 $ Delta(t)/2 + V P(t) <= Y(t)^2/2 + Q(t) Y(t) + V P(t) . $]

对 $t$ 求和后，约束增量的累积由 $Q(T) - Q_0$ 控制。若零初值虚拟队列满足 $Q(T)/T -> 0$，则 $Y$ 的任一时间平均极限不超过零。常值单位到达给出 $Q(T) = T$，因而不稳定；反之存在 $Y$ 使队列取严格正值而仍均值率稳定。在概率空间上，记 $Y_x$、$P_x$ 为策略 $x$ 诱导的增量与惩罚。

#theorem[漂移加惩罚最优性][设 $S(omega)$ 为样本点 $omega$ 处的可行集，$x^*(omega) in S(omega)$ 逐点极小化 $Q(t) Y(t) + V P(t)$。则对任意可积的可行策略 $x$，有 $ bb(E)[Delta(t)/2 + V P_x(t)] <= bb(E)[Y(t)^2/2] + bb(E)[Q(t) Y_x(t) + V P_x(t)] <= bb(E)[Y(t)^2/2] + bb(E)[Q(t) Y_(x^*)(t) + V P_(x^*)(t)] . $]

#proof[对逐点漂移界取期望，再以 $x^*$ 的逐点极小性比较右端的第二项。]

离散时间动态规划的分析框架由 Markov 期望算子给出：线性映射 $K$ 保序且保持常函数 $1$ 时称为 Markov 期望算子，确定性转移 $phi$ 与有限转移核 $kappa$ 分别给出 $(K_phi f)(x) = f(phi(x))$ 与 $(P_kappa f)(x) = integral f(y) dif kappa(x, dif y)$。对有界函数定义跨度半范数 $op("sp")(u) = "sup"_z u(z) - "inf"_z u(z)$；它次可加、平移不变，且仅对常函数取零。

#lemma[跨度半范数压缩][若状态–动作转移族 $eta(z, a)$ 在每个可行动作上都控制 $alpha nu$，其中 $alpha >= 0$ 而 $nu$ 为概率测度，则参考状态处的相对 Bellman 算子 $cal(T)_(z_0)$ 满足 $op("sp")(cal(T)_(z_0) f - cal(T)_(z_0) g) <= (1 - alpha) op("sp")(f - g)$。当 $alpha > 0$ 时，相对值迭代几何收敛，平均代价最优方程有可积解。]

#proof[两个概率测度都控制 $alpha nu$，故其差被质量不超过 $1 - alpha$ 的测度控制，积分的振荡随之缩小；取 $f - g$ 的上、下确界之差即得压缩。]

加权函数空间 $B_v(X) = lr(\{ f : X -> bb(R) | exists C >= 0, forall x, abs(f(x)) <= C v(x) \})$ 通过 $f |-> f/v$ 与 $ell^infinity(X)$ 等距同构。闭集上保持该集合的单调压缩算子有唯一不动点，并满足一侧比较：若 $F J <= J$，则不动点不超过 $J$。

在有限或可数状态空间、有限非空动作空间上，代价最小化的 Bellman 算子 $(B V)(s) = min_a lr(( c(s, a) + gamma sum_(s') P(s, a, s') V(s') ))$ 当 $0 <= gamma < 1$ 时在有界函数空间上是 $gamma$-压缩。

#theorem[折现最优性与策略最优性][设 $V^*$、$Q^*$ 为相应 Bellman 算子的不动点。则 $V^*(s) = min_a Q^*(s, a)$，$Q^*(s, a) = c(s, a) + gamma sum_(s') P(s, a, s') V^*(s')$；在每个状态取到极小的贪心规则 $pi^*$ 满足 $V^(pi^*) = V^*$，且 $V^*(s)$ 等于对所有随机因果策略的折现代价的下确界。]

#proof[压缩映射给出唯一不动点；对 $Q^*$ 的方程取关于 $a$ 的极小即得 $V^*$ 的 Bellman 方程，贪心规则的逐步比较给出 $V^(pi^*) = V^*$，对一般策略则由望远镜求和得到下界。]

记 $P^pi$ 为策略诱导的转移矩阵，则 $(I - gamma P^pi)^(-1) = sum_(t >= 0) gamma^t (P^pi)^t$，从而 $V^pi = (I - gamma P^pi)^(-1) c_pi$。以此为基础，线性规划原问题在 Bellman 次调和向量 $v$ 上极大化 $sum_s w(s) v(s)$，对偶问题在非负占用流 $mu$ 上极小化 $sum_(s, a) mu(s, a) c(s, a)$，二者均可达且取值相等；严格正权重下原问题的极大点唯一。若代价仿射地依赖于参数，则 $V^*$ 关于该参数凹，并可写成有限多个仿射函数的逐点极小。

平均代价情形考虑方程 $g + h(x) = "sup"_a Q_mu^h(x, a)$，其中 $Q_mu^h(x, a) = r(x, a) - mu c(x, a) + (K_a h)(x)$。

#proposition[平均代价与消失折现][策略 Poisson 方程给出恒等式 $sum_(t=0)^(N-1) (P_pi^t r_(mu, pi))(x) = N g + h(x) - (P_pi^N h)(x)$；若 $abs(h) <= B$，则前 $N$ 步平均增益与 $g$ 的差不超过 $2B/N$。在非空紧伪度量状态空间上，相对折现值函数等度连续，由 Arzelà–Ascoli 定理可取收敛子列，其极限给出平均代价最优方程的一个 Lipschitz 解。]

#proof[前一部分是 Poisson 方程的逐步求和；后一部分对下确界归一化的相对值函数应用相对 Bellman 恒等式与等度连续性，再取子列极限。]

连续时间部分设 $D$ 为欧氏空间中的区域，受控过程具有漂移 $b(x, a)$ 与扩散矩阵 $Phi(x, a)$。记 $(cal(L)_0^a Q)(x) = chevron.l b(x, a), nabla Q(x) chevron.r + op("tr")(Phi(x, a) Phi(x, a)^top nabla^2 Q(x))/2 - gamma Q(x)$，Hamiltonian 为 $H(x, a, Q) = f(x, a) + (cal(L)_0^a Q)(x)$，首出时为 $tau_D = inf lr(\{ t >= 0 | X_t in.not D \})$。二阶方向导数的迹等于沿弯曲探针的二阶导数之和，这给出算子的概率解释；在强负单调假设下，解在 $L^2$ 中几乎处处唯一。

#theorem[首出时 HJB 验证][设 $(Q, u)$ 满足 $Q = g$ 于 $partial D$、$H(x, a, Q) >= 0$ 于 $D$，且 $u(x)$ 使 $(cal(L)^u Q)(x) = 0$。则在停止 Itô–Dynkin 展开、出射横截条件与可积性假设下，$Q(x_0)$ 等于从 $x_0$ 出发的所有容许受控扩散的折现出射代价的下确界，并由 $(X^*, u^* compose X^*, tau_D)$ 取到。]

#proof[沿受控过程展开停止的折现值过程，取期望后漂移项由 HJB 方程控制，鞅项消失；再令 $t -> infinity$ 并用横截条件。]

对于由计数过程驱动的跳过程，Hamiltonian $H_mu(g, u) = u g - u^2/(2 mu)$ 在 $u >= 0$ 上的唯一极大点为 $u^* = mu "max"(g, 0)$，极大值为 $(mu/2) "max"(g, 0)^2$；路径上的跳积分满足补偿恒等式 $bb(E)[integral_(t < u <= T) H_u dif N_u] = bb(E)[integral_t^T H_u r_u dif u]$，由此得到有限时域的 HJB 验证不等式。有限燃料的奇异控制由适应、非负、递增且右连续的 $(xi^+, xi^-)$ 描述，状态为 $Y_t = x + W_t + xi^+_t - xi^-_t$，代价是折现的二次运行代价、终端代价与 Lebesgue–Stieltjes 燃料代价之和。

若把状态按映射 $psi$ 聚合，权重在每个纤维上非负且和为一，则当 $Q^*$ 在每个纤维内的变化不超过 $epsilon$ 时，$abs(hat(V)^*(psi(s)) - V^*(s)) <= epsilon/(1 - gamma)$，而提升的贪心策略的次优性不超过 $2 epsilon/(1 - gamma)^2$。分段线性插值在节点处精确并保持凹性，对 $L$-Lipschitz 函数的误差不超过两倍 Lipschitz 常数乘以网格宽度；参数化的逐点上确界保持凹性，这为折现值函数关于代价参数的凹性提供了另一条途径。

== 有限状态控制：折扣决策过程、平均场博弈与吸收博弈

设 $cal(P)_2(E)$ 为可分希尔伯特空间 $E$ 上概率测度的 2-Wasserstein 空间。Lions 微积分把泛函沿分布律映射提升到 $L^2(P;E)$ 上并求 Fréchet 导数。

#definition[Lions 导数][设 $f : cal(P)_2(E) -> bb(R)$。若提升 $theta |-> f("law" theta)$ 在每个 $theta in L^2(P;E)$ 处 Fréchet 可微，导数由 $partial_mu f("law" theta)(theta) in L^2(P;E)$ 经 Riesz 表示给出，则称 $partial_mu f$ 为 $f$ 的 Lions 导数。]

由此得到 $C^1$、$C^2$、$C^(2,2)$、$C^(1,2)$ 等正则类及其局部一致有界变体，核心结论是可交换性：对 $f in C_(b,"loc")^(2,2)$，$partial_x partial_mu f = partial_mu partial_x f$ 几乎处处成立，时间导数与测度导数同样可交换。

设 $S$、$A$ 有限，$E(s) subset A$ 为可行动作集，$Delta(s,a) subset S$ 为转移对应，$0 <= gamma < 1$。轨道 $(s_t,a_t)$ 称为可容许的，若 $a_t in E(s_t)$ 且 $s_(t+1) in Delta(s_t,a_t)$ 。乐观贝尔曼算子为 $(overline(T)^*v)(s) = max_(a in E(s)) (r(s,a) + gamma max_(s' in Delta(s,a)) v(s'))$。

#theorem[折扣非确定性过程的值][乐观贝尔曼算子及其 $Q$-版本都是上确界范数下的 $gamma$-压缩，故有唯一不动点 $overline(v)^*$ 与 $overline(q)^*$，满足 $overline(v)^*(s) = max_(a in E(s)) overline(q)^*(s,a)$ 与 $overline(q)^*(s,a) = r(s,a) + gamma max_(s' in Delta(s,a)) overline(v)^*(s')$。对确定性策略 $pi$ 同样有唯一的 $overline(v)^pi$；任何相容轨道的折扣回报不超过 $overline(v)^pi(s_k)$，且可处处取等号。]

#proof[压缩性来自最大值算子的 1-Lipschitz 性，不动点由压缩映射定理给出，可达性由逐步选取实现最大值的继任状态得到。]

悲观版本对偶成立；任意策略满足 $overline(v)^pi <= overline(v)^*$，贪心策略达到后者。

设 $T$ 为有限指标集上的 $gamma$-压缩，迭代只更新部分坐标，并以步长 $alpha_n(i) in [0,1]$ 混入有界零条件均值噪声。

#proposition[异步随机迭代][若对每个坐标有 $sum_n alpha_n(i) = infinity$ 且 $sum_n alpha_n(i)^2 < infinity$，则迭代几乎处处按上确界范数收敛到 $T$ 的唯一不动点。]

#proof[把迭代写成 $w_(n+1) = (1-alpha_n) w_n + alpha_n (T w_n + e_n)$，用压缩估计控制误差的加权和，再应用鞅收敛定理。]

应用于最优 $Q$-贝尔曼算子即得异步 Q 学习的收敛；把继任状态上的最大值与最小值分别代入，则得到非确定性过程的区间 Q 学习迭代。

有限时域 $T$ 的决策过程由初始分布 $mu_0$、转移核 $P$、阶段代价 $c_t$ 与历史依赖策略给出；状态前缀分布族由初始边缘、截断相容性与一步条件转移公式唯一刻画。

#theorem[有限时域最优性与马尔可夫化][令 $V_T equiv 0$，并逆向归纳定义 $V_t(s) = min_(a in A) (c_t(s,a) + sum_(s') P_t(s,a,s') V_(t+1)(s'))$。则任意历史依赖策略的总期望代价不小于 $sum_s mu_0(s) V_0(s)$，而在每个阶段与状态都取到该最小值的马尔可夫策略达到此下界，因而在所有历史依赖策略中最优。]

#proof[对状态前缀分布作逆向归纳，把总代价与贝尔曼值之差写成逐步非负的余项。]

熵正则平均场博弈在有限状态空间 $S_t$ 与依赖状态的动作空间 $A_t(x)$ 上展开。负熵与 KL 散度满足 Gibbs 不等式，温度 $epsilon > 0$ 的 Gibbs 软极小值为 $g_epsilon(c) = -epsilon op("log") sum_a op("exp")(-c(a)/epsilon)$，对应策略严格正且落在单纯形内。给定边缘流 $M$，价值函数由终端代价逆向递归，$V_t^M(x) = g_epsilon(a |-> ell_t(M_t,x,a) + sum_y P_t(x,a,y) V_(t+1)^M(y))$，相应 Gibbs 策略的前向传播定义最佳响应流。

#theorem[熵正则平均场博弈均衡][设 $epsilon > 0$。可容许策略及其前向流相对参考流 $M$ 的总熵正则代价与 $sum_x M_0(x) V_0^M(x)$ 之差恰为 $epsilon$ 乘以路径加权的 KL 散度，故 $V_0^M$ 是全局最优值。最佳响应映射在可容许流的紧凸集上连续，因而存在均衡；若代价可分离且满足 Lasry–Lions 单调性，则均衡唯一。]

#proof[望远镜恒等式给出最优性，存在性由 Brouwer 不动点定理给出，唯一性由对称化的 KL 对偶恒等式与反单调性不等式推出。]

该结论不要求边缘流处处严格正；去掉单调性后，一步两状态的反单调代价即给出多个均衡。

对称性方面，$n$ 个智能体的经验分布 $frac(1,n) sum_i delta_(x_i)$ 在坐标置换下不变，两个剖面诱导同一经验分布当且仅当相差一个置换，故置换不变的概率空间上的条件期望可在置换纤维上取均匀平均。若子 $sigma$-代数 $cal(G)$ 是 $d$-丰富的，即每个 2-Wasserstein 概率律都有 $cal(G)$-可测的平方可积实现，则由逆变换抽样可从一个均匀随机变量分裂出分布任意指定的可数族独立变量。

两人零和吸收博弈由 $(g,q,w)$ 给出，$q_(i j) in [0,1]$：在唯一的活动状态下，行动对 $(i,j)$ 以概率 $q_(i j)$ 被吸收并永久获得 $w_(i j)$，否则获得 $g_(i j)$。平稳策略对的折扣收益为 $gamma_lambda(x,y) = lambda sum_(i,j) x_i g_(i j) y_j + (1-lambda) sum_(i,j) x_i q_(i j) w_(i j) y_j$，折扣值 $v_lambda(G)$ 是它对两个单纯形的上确界下确界；辅助矩阵为 $W_lambda(z)_(i j) = lambda g_(i j) + (1-lambda) q_(i j) w_(i j) - z(lambda + (1-lambda) q_(i j))$。

#theorem[吸收博弈的折扣值与极限值][对 $0 < lambda <= 1$，$v_lambda(G)$ 是使 $"val"(W_lambda(z)) = 0$ 的唯一实数，且 $gamma_lambda$ 的最优平稳策略对恰为 $W_lambda(v_lambda(G))$ 的混合鞍点。映射 $lambda |-> v_lambda(G)$ 连续，并在 $lambda -> 0^+$ 时收敛到极限值 $v(G)$；若 $g$、$q$、$w$ 的元素皆有理，则 $v(G)$ 在 $bb(Q)$ 上代数。]

#proof[双线性分解把 $gamma_lambda$ 写成 $x^top W_lambda(z) y + z$，于是结论归结为 $z |-> "val"(W_lambda(z))$ 的严格单调性与介值定理；极限的存在性由 Shapley–Snow 核定理对辅助矩阵的子式行列式消元得到，代数性则来自极限值所满足的有理系数非零多项式。]

折扣值与极限值对矩阵元素 Lipschitz，角色互换并取负时值取相反数，且 $v(G_(a,b)) = a v(G) + b$。Everett 大博弈中 $g = w = mat(delim: "(", 1, 0; 0, 1)$，各折扣值均为 $1/2$，故 $v(G) = 1/2$，而任何平稳策略在消失折扣极限下至多保证 0。

== 凸随机序、鞅耦合与高阶变体

设 $E$ 为实赋范空间。概率测度 $mu$ 具有有限一阶矩，是指恒等映射在 $mu$ 下可积；在这样的有限测度下，Lipschitz 函数可积，而有限多个连续仿射泛函的逐点上确界是凸函数且仍可积。

#definition[凸序与看涨期权序][
  设 $mu, nu$ 为 $E$ 上具有有限一阶矩的概率测度。若对每个连续凸函数 $f$ 都有 $ integral f dif mu <= integral f dif nu $，则称 $mu$ 按凸序不超过 $nu$，记作 $mu prec_(c x) nu$；在第二可数的 Borel 赋范空间上，只需对 Lipschitz 凸函数检验，去掉连续性则得到无约束凸序。在 $bb(R)$ 上令
  $ C_mu(x) = integral (y - x)^+ dif mu, quad u_mu(x) = integral abs(y - x) dif mu, $
  二者分别称为看涨期权价格变换与势函数，并由 $u_mu(x) = x - integral y dif mu + 2 C_mu(x)$ 相联系。若 $mu, nu$ 均值相等且对每个执行价 $x$ 有 $C_mu(x) <= C_nu(x)$，则称 $mu$ 按看涨期权序不超过 $nu$。
]

凸序是预序，具有传递性。预序时间集 $T$ 上的测度族 $(mu_t)$ 若每项具有有限一阶矩，且 $s <= t$ 时 $mu_s prec_(c x) mu_t$，则称为孔雀。

#theorem[实直线上的等价刻画][
  设 $mu, nu$ 为 $bb(R)$ 上的 Borel 概率测度。则凸序、无约束凸序与看涨期权序彼此等价。
]
#proof[
  凸函数可由等距网格上的割线包络从下方一致逼近：相邻割线斜率之差给出看涨期权铰链展开，在每个网格区间上误差不超过 $2 K delta$，其中 $K$ 为 Lipschitz 常数。沿步长趋于零的加密网格取极限即得反向蕴含，其余方向由 $(y - x)^+$ 的凸性得到。
]

#definition[鞅耦合与膨胀核][
  $E times E$ 上的概率测度 $pi$ 称为 $mu$ 与 $nu$ 的鞅耦合，若其两个边缘分别为 $mu$ 与 $nu$，且 $pi$ 几乎必然满足 $integral y dif pi_x = x$。Markov 核 $kappa$ 称为膨胀核，若对每个 $x$ 都有 $integral y dif kappa(x) = x$。
]

#theorem[Strassen 鞅耦合定理][
  设 $mu, nu$ 为 $bb(R)$ 上的 Borel 概率测度，则 $mu prec_(c x) nu$ 当且仅当存在 $mu$ 与 $nu$ 的鞅耦合。在有限维实内积空间上，以及局部凸空间中紧凸的第二可数子集上，连续凸序同样等价于重心保持的 Markov 膨胀核的存在。
]
#proof[
  必要性是条件 Jensen 不等式。充分性在紧凸集情形由 Choquet 重心与对凸上图的 Hahn–Banach 一致逼近给出，一维与有限维情形则由势函数与看涨期权价格变换的刻画推出。
]

膨胀核满足核 Jensen 不等式 $f(x) <= integral f dif kappa(x)$，因此若 $mu$ 与它经 $kappa$ 推送所得的测度都有有限一阶矩，则 $mu$ 按凸序不超过该推送测度。满足复合律 $P_(t u) compose P_(s t) = P_(s u)$ 的膨胀核族构成鞅转移族。随机变量层面的对应是：若 $P[Y | m] = X$ 几乎必然成立，则 $X$ 的分布按凸序不超过 $Y$ 的分布；一维时看涨期权价格变换与势函数沿条件期望同样收缩。

#theorem[单调变体与高阶变体][
  设 $mu, nu$ 为 $bb(R)$ 上具有有限一阶矩的概率测度。对单调递增凸函数的积分比较称为递增凸序，它等价于上生存分位数 $q_mu$ 的尾部积分比较 $integral_0^p q_mu(u) dif u <= p x + C_mu(x)$，并在 $x = q_mu(p)$ 处取等；再要求均值相等即回到凸序。递减凸序在反射 $x |-> -x$ 下与递增凸序对应，并可由看跌期权价格 $integral (x - y)^+ dif mu$ 刻画。一般地，弱 $n$-凸序要求 $1$ 至 $n-2$ 阶矩相等且对所有 $x$ 有
  $ integral (y - x)_+^(n-1) dif mu <= integral (y - x)_+^(n-1) dif nu; $
  再要求 $n-1$ 阶矩相等则得到 $n$-凸序。$n = 2$ 时二者分别退化为递增凸序与凸序。
]

高阶序的期望效用刻画是：$n-2$ 阶导数凸（弱情形还要求其单调）的 $C^n$ 函数给出积分比较；一般次数的弱 $n$-凸序与 $(n, m)$-凸序之间的分离问题仍被表述为猜想。

#proposition[不可约分解][
  设 $mu prec_(c x) nu$。势差 $u_nu - u_mu$ 是 2-Lipschitz 的，并在 $+infinity$ 处趋于零。若严格势集 $I = lr(\{ x | u_mu(x) < u_nu(x) \})$ 开、序连通且承载 $mu$ 的全部质量，则称此凸序不可约。此时任意鞅耦合在势重合集上退化为对角耦合，并沿 $I$ 的可数多个开区间分支可数地重构；限制到各分支并归一化后仍不可约。
]

凸序还导出若干不等式理论。Lorenz 曲线 $L_nu(u)$ 是分位数积分按均值归一化的结果，均值相等时 Lorenz 序与凸序等价；Gini 指数 $2 integral_0^1 (u - L_nu(u)) dif u$ 与 Pietra 指数均沿 Lorenz 序单调，并满足 $P <= G <= 2 P$。二维超模序由联合分布函数的逐点比较刻画，并可由 copula 诱导的分位数耦合实现：同单调耦合使超模成本最大，对偶耦合使其最小；Fréchet 极大值与 Meilijson–Nádas 凸主化给出和的极值界。完全可混性由常和耦合刻画，均匀律与高斯律均完全可混，二元情形下对偶耦合使和的方差最小；而 $bb(N)$ 上的对数凸似然比保证离散的两点交叉准则。

== 耦合方法：全变差、随机序与混合

设 $X$ 为可测空间。测度 $mu$ 与 $nu$ 的#emph[耦合]是 $X times X$ 上两个边缘分别为 $mu$ 与 $nu$ 的测度 $pi$。把它看作一对随机元 $(xi, eta)$ 的联合分布，耦合方法就把分布间的距离化为“两者不一致”这一事件的概率。记 $gamma$ 为两有限测度逐点取小的格交，$Delta$ 为对角线。则对任意耦合与可测集 $A$ 有 $mu(A) <= nu(A) + pi(A times A^c)$，且 $pi(Delta) <= gamma(X)$。

#definition[极大耦合][耦合 $pi$ 称为 $mu$ 与 $nu$ 的极大耦合，若 $pi(Delta) = gamma(X)$。]

#theorem[Dobrushin 极大耦合定理][设 $mu, nu$ 为可测空间 $X$ 上的概率测度，$Delta$ 可测。则 $mu$ 与 $nu$ 存在极大耦合。以 $d$ 记全变差距离，有
$ d(mu, nu) / 2 = op("inf")_pi pi(Delta^c) $
其中下确界取遍 $mu$ 与 $nu$ 的一切耦合。]

#proof[把格交 $mu and nu$ 沿对角线推送，再叠加残差测度的归一化乘积，即得所需的耦合；此构造不需要拓扑或可数性假设。反向不等式由上面的事件不一致界取上确界得到。]

以 $H(mu, nu)$ 记 Hellinger 亲和度，则极大耦合的对角线概率夹在 $H(mu, nu)^2 / 2$ 与 $H(mu, nu)$ 之间。

在预序可测空间 $E$ 上，以序图代替对角线，得到一阶随机占优的耦合刻画。

#definition[随机占优与单调耦合][称 $mu$ 被 $nu$ 随机占优，若 $mu(E) = nu(E)$ 且对每个可测上集 $I$ 有 $mu(I) <= nu(I)$。耦合 $pi$ 称为单调的，若 $pi$ 几乎必然地集中在序图 $lr(\{ (x, y) | x <= y \})$ 上。]

#theorem[Strassen 单调耦合定理][设 $E$ 为具有序闭拓扑的波兰预序空间，$mu$ 为有限 Borel 测度，$nu$ 为 Borel 测度。则 $mu$ 被 $nu$ 随机占优，当且仅当存在 $mu$ 与 $nu$ 的单调耦合。]

#proof[占优方向由上集上的测度比较直接得到。反向利用最优传输：序图的余集是开集，其示性代价下半连续，故最大序耦合在波兰空间上可以达到；占优时序外代价为零。]

序耦合上确界与序外 Kantorovich 代价互补；在紧可度量序闭偏序集上，序亲和度等于 $1$ 减去上集测度差的上确界，由此得到全序变差的完备性以及单调马尔可夫链的收缩与几何遍历性。实直线上的占优等价于分布函数的逐点比较。进一步，若非负密度 $f, g$ 满足 $x <= y$ 时 $f(y) g(x) <= f(x) g(y)$，则相应测度随机占优，且此结论对条件化与离散质量函数同样成立；几何分布与 Poisson 分布随参数增大、复合 Poisson 分布随速率与跳分布增大，都是这一机制的实例。

耦合还给出相依随机变量的集中估计。

#theorem[Marton 耦合的集中不等式][设 $mu$ 为有限维乘积空间上的概率测度，具有混合矩阵为 $Gamma$ 的 Marton 耦合，函数 $h$ 的坐标差以 $c$ 为界。则对 $t >= 0$，
$ mu lr(\{ x | t <= abs(h(x) - integral h dif mu) \}) <= 2 op("exp")( -2 t^2 / sum_k (sum_j Gamma_(k j) c_j)^2 ) . $
]

#proof[沿条件后缀核逐个坐标作有界差分展开，由 Marton 耦合的混合矩阵控制条件增量的方差代理，再对指数矩应用 Markov 不等式。]

独立乘积测度是 $(1, 1)$-Marton 可化的，按块划分则得到 $(gamma, s)$-Marton 化并给出方差界 $gamma^2 B^2 s / n$。在有限分配格上，Holley 的逐点格不等式蕴含随机占优与单调耦合，对数超模测度则满足 FKG 正相关。另一方面，一依赖 Bernoulli 序列可以与独立 Bernoulli 乘积测度作保序耦合，从而把占优结论搬到相依情形。

最后考虑马尔可夫核的收缩。

#theorem[Doeblin 几何混合][设 $X$ 非空，马尔可夫核 $kappa$ 满足全空间 Doeblin 下界，即存在概率测度 $nu$ 与 $epsilon > 0$，使 $epsilon nu(B) <= kappa(x, B)$ 对一切 $x$ 与可测集 $B$ 成立。则 $kappa$ 有唯一的不变概率测度 $rho$，且对任意概率测度 $mu, mu'$ 有
$ d(kappa^n mu, kappa^n mu') <= (1 - epsilon)^n d(mu, mu') $
特别地 $d(kappa^n mu, rho) -> 0$。]

#proof[Doeblin 下界使 Dobrushin 遍历系数不超过 $1 - epsilon$，而该系数控制全变差距离在核作用下的收缩；迭代即得几何收敛，不变测度的存在性由压缩映射型论证给出。]

该框架的变体包括两步下界、漂移函数与小集下界、Roberts–Rosenthal 成对伪下界，以及带显式速率的 Rosenthal 型估计；有限状态情形可用转移矩阵的列下确界或逐行重叠量来验证下界。在度量状态空间上，沿边收缩 $1$-Wasserstein 距离的核经路径耦合得到全局收缩，并经 Ollivier 曲率给出全变差混合界。有限空间上的指数竞赛式大耦合可以同时耦合一族概率测度并达到全变差下界，Skorokhod 表示定理则把弱收敛实现为几乎处处收敛的耦合。连续时间过程用首次相遇时间度量耦合成功与否，由此推出有界调和函数的 Liouville 型定理；多元高斯分布可用反射耦合实现极大耦合，而共噪声同步耦合在均值不同时对角线质量为零。

== 击中时间、覆盖时间与收集问题

设 $iota$ 为带最小元的条件完备线性序，离散时间情形取 $iota = bb(N)$，并设 $(u_k (omega))_(k in iota)$ 为取值于可测空间 $S$ 的过程。

#definition[击中时间与覆盖时间][对目标集 $A subset S$ 与起始时刻 $n in iota$，令
$ H_A^n (omega) = op("inf") lr(\{ k >= n : u_k (omega) in A \}), quad C_A^n (omega) = op("sup")_(y in A) H_(lr(\{ y \}))^n (omega) , $
二者取值于添入无穷元的序 $iota union {infinity}$。把 $A$ 取为全空间并令 $n$ 为最小元，即得全局覆盖时间。]

击中时间对并集表现良好：$H_(A union B)^n = min (H_A^n, H_B^n)$，对任意指标族则取下确界；同一条轨道上，两个不同状态不可能有相同的有限单点击中时间。于是 $C_A^n <= t$ 当且仅当 $n <= t$ 且每个 $y in A$ 在 $[n, t]$ 内被访问。离散时间下 $C_A^n$ 有限当且仅当 $A$ 有限且其中每个状态最终被访问，此时存在唯一的最后被访问状态，过程在覆盖时刻的取值仍落在 $A$ 中。

#theorem[覆盖时间是停时][设过程适应于滤子，$iota$ 可数且良基，$A$ 有限且单点可测，则 $C_A^n$ 是停时；若 $S$ 有限且单点可测，则全局覆盖时间也是停时。在路径空间 $bb(N) -> S$ 上，有限目标集从时刻 $m$ 起在有限时间内被覆盖这一事件可测。]
#proof[把 $C_A^n <= t$ 写成有限个事件 $H_(lr(\{ y \}))^n <= t$ 的交，每个事件由适应性与单点可测性可测；全局情形与路径空间上的可测性同此。]

命中与覆盖是两个不同的概念：在任何非平凡状态空间上，存在轨道与多元素集合使其击中时间为零而覆盖时间为无穷，也存在覆盖时间严格介于零与无穷之间的例子。

以下设 $kappa$ 为可测状态空间 $S$ 上的离散时间齐次马尔可夫核。取 $bb(N) union {infinity}$ 值的随机变量 $tau$ 的期望可写成严格尾和 $bb(E)[tau] = sum_(k in bb(N)) P(tau > k)$，并有分块上界 $bb(E)[tau] <= m sum_(k in bb(N)) P(tau >= k m)$。记
$ m_A (x) = bb(E)_x [H_A^0], quad h(x, y) = m_(lr(\{ y \})) (x), quad c(x, y) = h(x, y) + h(y, x) , $
分别为平均集合击中时间、平均击中时间与通勤时间。

#theorem[平均击中时间的首步刻画][若 $x in A$，则 $m_A (x) = 0$；若 $x in.not A$，则
$ m_A (x) = 1 + integral m_A (y) dif kappa (x, y) . $
若非负可测函数 $g$ 在 $A$ 上为零且在 $A$ 外满足 $1 + integral g dif kappa (x) <= g(x)$，则 $m_A <= g$；有界解唯一。]
#proof[在时刻零处使用强马氏性作首步分解；对 $g$ 沿轨道反复迭代该不等式并取期望下极限，即得最小性，有界性使反向估计闭合。]

此外 $h$ 与 $c$ 都满足三角不等式，$x != y$ 时 $c(x, y) >= 2$；这两个界是精确的，因为存在核与状态 $a != b$ 使 $h(a, b) = 1$ 而 $h(b, a) = infinity$。记最坏情形的生存尾概率
$ q_A (m) = op("sup")_(x in S) P_x (H_A^0 >= m) , $
并类似地定义覆盖版本。尾概率关于时间次可乘，$q_A (m + k) <= q_A (m) q_A (k)$，因而按块几何衰减；又 $m q_A (m) <= op("sup")_x m_A (x)$。若某个 $m > 0$ 使 $q_A (m) < 1$，则一致地有 $m_A (x) <= m (1 - q_A (m))^(-1) < infinity$。在有限状态空间上，只要目标集从每个状态都以正概率可达，这样的压缩即自动成立，故平均击中时间与通勤时间一致有界。

沿路标序列 $w_0, dots, w_L$ 有 $h(w_0, w_L) <= sum_(i < L) h(w_i, w_(i+1))$，从而覆盖 $lr(\{ w_0, dots, w_L \})$ 的子集的平均时间不超过相继通勤时间之和。

#theorem[Matthews 覆盖时间界][设 $A$ 为含 $m$ 个元素的有限集，$x_0 in A$，$H_j$ 为第 $j$ 个调和数。则
$ (op("inf")_(x != y in A) h(x, y)) H_(m-1) <= bb(E)_(x_0) [C_A^0] <= (op("sup")_(x, y in A) h(x, y)) H_m . $
若所有非对角击中时间都等于 $mu$，则 $bb(E)_(x_0) [C_A^0] = mu H_(m-1)$。]
#proof[把前缀覆盖时间对目标集的全部排列取平均，并在换位下配对最后击中指示函数，期望便化为调和数。]

#example[均匀收集链][设 $|S| = w$ 且 $kappa (x, dot)$ 为 $S$ 上的均匀分布。则 $x != y$ 时 $h(x, y) = w$，$c(x, y) = 2 w$，平均返回时间为 $w$；从 $x in A$ 出发覆盖 $A$ 的平均时间为 $w H_(|A| - 1)$，特别地平均全局覆盖时间为 $w H_(w-1)$，满足 $w log (w + 1) <= 1 + bb(E)_x [C_S^0] <= w (1 + log w)$。]

均匀抽样下，收集 $m$ 个不同元素所需次数的期望恰为 $w (H_w - H_(w-m))$，其尾概率有指数型与幂律型上界。更一般地，对有限集的上闭族 $cal(F)$，前缀集合首次进入 $cal(F)$ 的平均时间等于
$ sum_(S in.not cal(F)) binom(w - 1, |S|)^(-1) ; $
当 $emptyset in cal(F)$ 时该时间恒为零，否则可与收集全部元素的基线 $w H_w$ 作差。

#theorem[可逆链的循环三角恒等式][若有限不可约核 $kappa$ 关于概率测度 $pi$ 可逆，则对任意 $x, y, z in S$ 有
$ h(x, y) + h(y, z) + h(z, x) = h(x, z) + h(z, y) + h(y, x) . $
特别地，这对连通有限无向图上的简单随机游走成立。]
#proof[将击中时间的反对称部分分解为电势差，沿闭合回路求和即消去。]

分组抽取的情形同样有精确公式：从 $s$ 元总体中独立均匀地抽取 $m$ 元子集，$T$ 次抽取后在 $l$ 元目标集内覆盖至多 $n$ 个元素的概率由一个交错二项和给出；等价地，$y$ 次抽取后目标集 $W$ 中被收集元素个数的期望为 $|W| (1 - (1 - m/s)^y)$。

最后，在 $n$ 个顶点的连通有限简单图上，以任一顶点为基点存在长度至多 $2 (n - 1)$ 的支撑闭游走，因而简单随机游走的平均全局覆盖时间有限；若图是 $d$-正则的，则该时间不超过 $2 d n^2$。更精细的估计由有效电阻平方根度量下的泛型链复杂度给出。

== 统计决策：信息、检验与风险度量

设状态空间 $Omega$ 有限，$mu$ 为概率质量函数。信息划分由等价关系给出，状态 $omega$ 的信息胞腔是与 $omega$ 等价的全部状态。若事件 $K$ 包含其每个状态的信息胞腔，则称 $K$ 自明；对两个划分均自明的事件称为共同知识。给定信息胞腔 $C$ 与事件 $E$，条件概率为 $mu(E inter C)/mu(C)$。

#theorem[一致定理][若两名决策者共享先验 $mu$，$K$ 是正概率的共同知识事件，且在 $K$ 上各自的信息条件概率处处相同，则二者必取同一数值。]

#proof[在自明事件上，条件概率在全概率公式中分解为各信息胞腔的加权平均；两个划分相互细化后得到共同的精化划分，条件概率在该划分上仍相同，由正概率性与有限可加性迫使两者的数值一致。]

若两人的划分相同，则在每个状态上一致；缺少共同知识时结论可能失效。

在一般的可测空间上，二元分类由两类密度 $N$、$P$ 与先验流行率 $q$ 决定：正判域为 $(1-q) N < q P$，负判域与等似然边界由反向不等式与等式给出。当边界的参考测度为零时，这两个判域在所有可测划分中极小化加权损失，随机化分类器的逐点最优性给出同一结论。

统计实验的比较通过无参数马尔可夫核实现。若存在这样的核把实验 $P$ 映为 $Q$，则称 $P$ 对 $Q$ 充分。此时 $P$ 的贝叶斯风险不超过 $Q$ 的，全变差与 Kullback–Leibler 散度也沿该核收缩。在有限离散情形下，充分性与贝叶斯风险、极小极大风险及 DeGroot 统计信息的占优彼此等价。

#theorem[Neyman–Pearson 引理][设 $P_0$、$P_1$ 为有限测度，$k >= 0$，$gamma in [0,1]$。以似然比 $p_1/p_0$ 的阈值 $k$ 并在等号处按 $gamma$ 随机化的检验，在其自身的第一类错误水平下是最有功效的。]

#proof[对任意检验比较其与阈值检验的功效之差，在似然比大于、小于 $k$ 的区域上分别估计被积函数，由测度的单调性得到非负性。]

取分位数阈值并在原子处随机化，可在任意水平上取得最大功效；两类错误概率之和的最小值等于 $integral min(p_0, p_1) dif(P_0 + P_1)$，亦即 $1 - "TV"(P_0, P_1)/2$。对具单调似然比的分布族，统计量阈值检验对单侧复合假设一致最有功效；检验族与置信区域互为对偶。

风险度量方面，设 $R$、$D$、$V$、$E$ 分别为风险、偏差、遗憾与误差泛函，则 $D(X) = R(X) - bb(E)[X]$ 与 $R(X) = bb(E)[X] + D(X)$ 互为充要条件，$E(X) = V(X) - bb(E)[X]$ 与 $V(X) = bb(E)[X] + E(X)$ 亦然。下确界投影 $R(X) = inf_c (c + V(X - c))$ 与 $D(X) = inf_c E(X - c)$ 分别生成风险与偏差度量，极小点集在有限误差下为非空有界闭区间；每个正则误差度量都生成完整的风险四边形。

#definition[上尾条件风险][对概率测度 $mu$ 与水平 $beta$，记分位数函数为 $F^(-1)$，定义期望亏空为 $"ES"_beta(mu) = (1-beta)^(-1) integral_beta^1 F^(-1)(u) dif u$。]

其变分公式为 $"ES"_beta(mu) = inf_t (t + (1-beta)^(-1) integral max(x - t, 0) dif mu)$，在分位数处取到；它在 $L^1$ 上相容，并与下尾条件风险对偶。原子自由时它等于尾部条件期望；一阶随机占优下，分位数、风险价值与期望亏空均单调。风险水平与分布的扰动由 Kolmogorov–Smirnov 距离与 $L^1$ 范数控制。

谱风险度量 $integral_0^1 sigma(u) F^(-1)(u) dif u$ 是期望亏空的连续混合，在 $L^infinity$ 上相容，在 $L^1$ 上当谱有界时相容；离散情形由分部求和分解为有限个条件风险的凸组合。熵风险价值由指数矩与 Kullback–Leibler 球的变分给出，是相容的且不小于期望亏空。均值方差风险在参数非负时凸且平移等变，但不单调也不正齐次；不适效用风险在适当条件下具有单调性、凸性与正齐次性，并退化为期望亏空或熵风险。

最后，由 $f$-散度生成的相容风险度量可写成
$ rho_(phi,delta)(X) = inf_(t>0, mu) lr( bb(E)[X] + t delta + t bb(E)[psi(X/t - mu) - (X/t - mu)] ) $，
其中 $psi$ 是生成元 $phi$ 的 Fenchel 共轭。

#theorem[散度风险的强对偶][设 $phi$ 为适当、下半连续、凸的生成元，且在负半轴取 $+infinity$、$phi(1)=0$。则 $rho_(phi,delta)(X)$ 等于 $integral X Z dif P$ 在所有满足 $integral Z dif P = 1$、$integral phi(Z) dif P <= delta$ 的密度 $Z$ 上的上确界；在有限状态空间、$L^1$ 与散度 Orlicz 空间中均成立。]

#proof[弱对偶由 Fenchel–Young 不等式逐点积分得到；反向不等式在有界损失下由有限维划分的紧性与 Hahn–Banach 分离得到，再由下半连续性与单调逼近推广到一般损失。]

在适当条件下原问题与对偶问题均可达，并由 Fenchel 等式刻画最优解。散度风险关于半径单调，半径为零时退化为名义期望；其谱表示为风险谱球上的上确界，由此推出期望亏空在相应可行条件下的被控性。同方差多元正态分布的全变差距离由马氏距离的分布函数精确给出；异方差一维正态的极小极大阈值使两侧标准化距离相等。多臂老虎机的累积遗憾按各臂拉动次数分解，并可由上置信界策略的并界控制。

== 风险度量、分位数对偶与统计决策

设 $(Omega, cal(F), P)$ 为概率空间。风险价值是分布尾部的阈值，自然取值于扩展实数。

#definition[扩展实值风险价值][
对可测的扩展实值随机变量 $Z$ 与水平 $alpha < 1$，令
$ "VaR"_alpha[Z] = sup lr(\{ z in bb(R) | P(lr(\{ omega | Z(omega) < z \})) <= alpha \}) $，
并约定 $alpha >= 1$ 时取 $+infinity$；对 $bb(R)$ 上的测度 $mu$ 以同样方式定义其上分位数。
]

实阈值 $z$ 满足 $z <= "VaR"_alpha[Z]$ 当且仅当 $P(lr(\{ omega | Z(omega) < z \})) <= alpha$；在水平 $0$ 处它是本性下确界，在 $(0,1)$ 上与分布律的上分位数一致，且对实值随机变量是 1-Lipschitz 的。

预算集 $cal(Z)_alpha(nu)$ 由期望水平不超过 $alpha$ 的可测风险水平分配 $zeta : E -> [0,1]$ 组成。

#theorem[风险价值分解定理][
设 $nu$ 为概率测度，$kappa$ 为 Markov 核，$Z$ 为可测的扩展实值随机变量。则 $kappa$ 与 $nu$ 复合所得测度下水平 $alpha$ 的风险价值，等于在预算集 $cal(Z)_alpha(nu)$ 上取上确界、在条件测度 $kappa(y)$ 下按水平 $zeta(y)$ 取风险价值再取下确界所得的值。
]

#proof[
由 Galois 刻画把条件尾概率化为逐点的概率不等式，再利用预算约束。
]

正则条件分布与分位数变换给出同一结论的变体，其关键是上半连续单调映射的右连续性；条件风险价值不等式给出无条件风险价值的上界及其迭代形式。

对 $bb(R)$ 上的概率测度 $mu$，分位数区间 $Q_alpha(mu)$ 是上下分位数之间的闭区间，且 $x in Q_alpha(mu)$ 当且仅当 $mu((-infinity, x)) <= alpha <= F_mu(x)$。尾部期望亏空 $integral_alpha^1 F_mu^(-1)(u) dif u$ 在有限一阶矩下于 $[0,1)$ 上连续，在 $[0,1]$ 上凹。

#theorem[Rockafellar–Uryasev 极小化子刻画][
设 $mu$ 为 $bb(R)$ 上的概率测度，$alpha in (0,1)$。过剩损失目标函数在阈值 $c$ 处的值不小于尾部期望亏空，等号成立当且仅当 $c in Q_alpha(mu)$；因而其全局极小化子集恰为分位数区间 $Q_alpha(mu)$。
]

#proof[
将目标函数按 $c$ 两侧的尾部分别积分，再用分位数区间的概率刻画比较两项。
]

对偶地，$integral max(y - x, 0) dif mu$ 等于 $(1 - alpha)(op("ES")_alpha(mu) - x)$ 在 $[0,1]$ 上的最大值，最大化子构成闭区间 $lr([ mu((-infinity, x)), F_mu(x) ])$。$op("ES")_alpha(X)$ 还等于在绝对连续于 $P$ 且密度不超过 $(1 - alpha)^(-1)$ 的概率测度 $Q$ 上取 $integral X dif Q$ 的上确界。

边际期望亏空 $op("MES")_p(X, S) = E[X | S > "VaR"_p(S)]$ 与左期望亏空 $op("LES")_p(X) = E[X | X <= "VaR"_p(X)]$ 对几乎处处相等不变，前者对 $X$ 线性并在条件事件为正测度时对现金平移等变。当 $F_S("VaR"_p(S)) = p$ 时，$op("MES")_p(S, S) = op("ES")_p(S)$，且 $(1 - p) op("ES")_p(X) + p op("LES")_p(X) = E[X]$。Fréchet–Hoeffding 界把联合分布函数夹在 $max(F_X(x) + F_S(s) - 1, 0)$ 与 $min(F_X(x), F_S(s))$ 之间，故 $op("MES")_p$ 介于反单调与同单调分位数副本的相应值之间。平台跨越阈值时等式失效。

上尾分位数 $Q_X(u) = inf lr(\{ t | P(X > t) < u \})$ 满足 $t <= Q_X(u)$ 当且仅当 $u <= P(X >= t)$，对 $u$ 递减，且 $op("ES")_(1-u)(X) = u^(-1) integral_0^u Q_X(s) dif s$。熵分位数 $Q_X^("ent")(u) = inf_(t > 0) t^(-1) log(u^(-1) E[e^(t X)])$ 只对使指数可积的 $t$ 取值，Chernoff 界给出 $Q_X(u) <= Q_X^("ent")(u)$ 与 $op("ES")_(1-u)(X) <= Q_X^("ent")(u)$；它次可加。对非负离散时间次鞅，运行最大值的上尾分位数由相应的期望亏空控制。

在非空有限状态空间上，围绕 $q$、半径 $gamma$ 的总变差模糊球由与 $q$ 的总变差距离不超过 $gamma$ 的概率分布组成，它凸且紧。$T_(q, gamma)(Z) = gamma sup Z + (1 - gamma) op("CVaR")_(q, gamma)(Z)$ 给出总变差相干风险泛函。

强对偶成立：$T_(q, gamma)(Z)$ 等于模糊球上期望损失的最大值，故该泛函是相干的；最坏分布由损失低于分位数、介于分位数与最大损失之间、以及达到最大损失这三类场景上的取值刻画，其证明是把概率质量自低损失场景移至高损失场景，直至总变差预算用尽，平尾情形单独讨论。

在有限状态、观测与行动空间上，观测通道是状态到观测分布的转移矩阵。给定信念 $b$ 与通道 $k$，后验信念在边际概率非零时为 $k(o | s) b(s) / m_(b,k)(o)$，否则退回先验，其先验期望恢复 $b$。决策区域是凸多面体，最优值函数凸且分片仿射，信息价值 $E[V^*(B')] - V^*(b)$ 非负并等于后验期望遗憾；只观测联合通道的一个坐标不会提高它。

随机化检验是取值于 $[0,1]$ 的可测函数。在 $sigma$-有限测度空间上，任意一列随机化检验都有子列使功效函数收敛；在 $L^1$ 对偶的弱星拓扑下这被加强为紧性。

#theorem[随机化检验的弱星紧性与表示][
设 $(X, nu)$ 为 $sigma$-有限测度空间。$L^1(nu)$ 上满足 $0 <= T(h) <= integral h dif nu$（对非负 $h$）的连续线性泛函构成弱星紧集，其中每个泛函都是对某个可测随机化检验的积分；水平 $alpha$ 的子集仍弱星紧，故相应的极大极小问题可达。紧性来自范数有界性与弱星紧性定理，表示则由 $sigma$-有限性下的对偶定理给出。
]

逐点振荡或逃逸到无穷的检验序列说明一致上界与可积性不可去。

加权风险资本分配 $Pi_w(X, S) = E[X w(S)] / E[w(S)]$ 对 $X$ 可加且齐次，对常数风险给出该常数；取上尾示性权重时它就是条件期望。

若 $E[X | S] = alpha + beta S$ 几乎处处成立且 $E[w(S)] != 0$，则把仿射条件期望代入乘积积分得 $E[X w(S)] = alpha E[w(S)] + beta E[S w(S)]$，从而 $Pi_w(X, S) = alpha + beta Pi_w(S, S)$；单调或可测有界的权重下所需的可积性自动成立，取上尾示性权重即得边际期望亏空的相应恒等式。

== 决策理论：可容许性、容量与马尔可夫决策过程

设 $S$、$A$ 为有限状态与行动空间，$P(s' | s, a)$ 为转移概率，$r(s, a)$ 为阶段报酬，$gamma in [0, 1)$ 为折扣因子。状态—行动值算子为 $ Q(v)(s, a) = r(s, a) + gamma sum_(s' in S) P(s' | s, a) v(s') $，最优 Bellman 算子为 $ (T^* v)(s) = max_(a in A) Q(v)(s, a) $；沿确定性策略 $d$ 取值得到 $T^d$，随机策略则按 $pi(a | s)$ 加权平均。

#theorem[折扣 Bellman 压缩与最优策略][当 $0 <= gamma < 1$ 时，$T^*$ 与每个策略算子在上确界范数下都是压缩比为 $gamma$ 的压缩映射，因而各有唯一不动点 $v^*$ 与 $v^pi$。若 $v^d <= T^(d') v^d$ 则 $v^d <= v^(d')$，一处严格则该处严格；存在确定性平稳策略 $d^*$ 使 $v^(d^*) = v^*$，而任意随机平稳策略满足 $v^pi <= v^*$。]

#proof[逐点取最大值与加权平均都保持单调性，三角不等式给出 $norm(T^* v - T^* w)_(infinity) <= gamma norm(v - w)_(infinity)$；压缩映射定理给出不动点及其唯一性，策略改进由单调迭代得到。]

可数或一般可测状态空间上的有界函数同理，仍有最优平稳策略与几何收敛的误差界 $ norm((T^*)^n v_0 - v^*)_(infinity) <= gamma^n / (1 - gamma) norm(T^* v_0 - v_0)_(infinity) $。折扣问题还有线性规划刻画：策略 $pi$ 的占用流 $nu_pi(s, a) = rho_pi(s) pi(a | s)$ 满足状态流平衡方程，最优值 $sum_s mu(s) v^*(s)$ 同时是超调和向量上的最小值与占用流上的最大值。

若时域有限且模型非平稳，以终端报酬 $r_N$ 为初值，按 $V_t^pi = T_t^(pi_t) V_(t+1)^pi$ 与 $V_t^* = T_t^* V_(t+1)^*$ 后向定义策略值与最优值函数。

#theorem[有限时域的后向归纳][任何可行策略都满足 $V_t^pi <= V_t^*$，等号对一切 $t$ 成立当且仅当 $pi$ 逐阶段 Bellman 贪心，而这样的策略存在并处处达到 $V_t^*$。最优值函数从下方控制任意依赖历史策略的剩余代价，故只考虑马尔可夫策略不损失最优性。]

#proof[对剩余步数归纳：Bellman 算子单调，而 $T_t^*$ 在所有可行决策规则的算子中逐点最大；累次转移算子的展开式 $V_t^pi = sum_(k=t)^(N-1) Phi_(t,k)^pi r_k^(pi_k) + Phi_(t,N)^pi r_N$ 给出逐项比较。]

状态空间带偏序时，次可加的报酬与上尾转移核保证存在逐阶段单调的最优贪心策略，超可加情形有对偶结论；单调投影算子保持单调性且逐点非扩张，调和步长与先搜索后收敛的步长都满足 Robbins–Monro 条件。

在无限时域平均代价问题中，假设每个确定性平稳策略诱导的转移矩阵都是单链的。

#theorem[平均代价最优性方程][此时平均代价 Bellman 方程 $g + h(s) = min_(a in A) (c(s, a) + sum_(s') P(s, a, s') h(s'))$ 有解，增益 $g$ 唯一而 $h$ 只相差一个常数；处处取到该最小值的确定性规则达到最优平均代价，且任意马尔可夫策略的 Cesàro 平均代价都不低于 $g$。该最优值也等于占用测度线性规划的最优值。]

#proof[对折扣值函数作 Laurent 展开并令 $gamma -> 1$ 得到解的存在性，最大值原理给出增益的唯一性；弱可达条件已足够，非周期时相对值迭代全局收敛。]

统计决策一侧，设 $R(theta, kappa)$ 为决策规则 $kappa$ 在参数 $theta$ 处的风险。$kappa_1$ 弱占优 $kappa_2$ 指对一切 $theta$ 有 $R(theta, kappa_1) <= R(theta, kappa_2)$，严格占优还要求在某个参数处严格；$kappa$ 可容许指没有规则严格占优它。

#theorem[极小极大对偶与可容许性][若概率先验 $pi$ 与规则 $kappa$ 满足 $sup_(theta in Theta) R(theta, kappa) <= r^*(pi)$，其中 $r^*(pi)$ 为 Bayes 风险，则 $kappa$ 既是极小极大的又是 $pi$ 的 Bayes 规则，$pi$ 是最不利先验，且极小极大风险等于 $r^*(pi)$。若 Bayes 规则的风险曲线唯一则可容许；先验处处赋正质量时亦然。]

#proof[先验平均风险与最坏情形风险之间只有弱对偶，取到鞍点即得等式；可容许性则由唯一性与严格占优会改进先验平均风险推出。]

对可积估计量取关于子 $sigma$-代数 $m$ 的条件期望保持其期望；若损失为下半连续凸函数，则 Rao–Blackwell 不等式的逐点形式与积分形式都成立。在 Hilbert 空间中平方误差不增，等号当且仅当 $delta = E[delta | m]$ 几乎处处成立。

设 $X$ 有限。容量 $nu$ 是满足 $nu(emptyset) = 0$、$nu(X) = 1$ 的单调集函数；若对一切 $A, B$ 有 $nu(A) + nu(B) <= nu(A union B) + nu(A inter B)$ 则称为凸。其核 $cal(C)(nu)$ 由逐事件占优 $nu$ 的概率分布组成。

#theorem[凸容量的下包络表示][若 $nu$ 凸，则 $cal(C)(nu)$ 非空，且对每个 $K subset X$ 有 $ nu(K) = min_(p in cal(C)(nu)) sum_(x in K) p(x) $；核相同的两个凸容量相等。]

#proof[沿 $X$ 的一个枚举用贪心边际构造核中的分布；按权函数非增的顺序枚举时它极小化相应的线性泛函，由此得到下包络与唯一性。]

全单调的信念函数都是凸容量；概率分布诱导的容量、有限凸组合与一致博弈都是信念函数，而凸容量不必是信念函数。

在加性随机效用模型中，备选项 $j$ 的效用为 $u_j + epsilon_j$。称噪声无平局，若不同备选项的效用差几乎必然不等于常数；此时最大效用几乎处处唯一，弱选择概率与严格选择概率相同，期望剩余 $ W(u) = integral max_j (u_j + epsilon_j) dif P $ 对 $u$ 是 $1$-Lipschitz 的。

#theorem[Williams–Daly–Zachary 定理][若噪声无平局且各分量可积，则 $W$ 在每一点 Fréchet 可微，其梯度为各备选项的选择概率，且 $W$ 连续可微。]

#proof[单坐标的右导数等于该备选项的选择概率，局部 Lipschitz 性把逐坐标导数升级为 Fréchet 导数。]

== 在线预测的遗憾界与极小极大理论

设 $E$ 为有限非空专家集，$ell_t : E -> bb(R)$ 为第 $t$ 轮的损失。预测者每轮给出 $E$ 上的概率分布 $p_t$，记
$ hat(L)_T = sum_(t < T) sum_(e in E) p_t(e) ell_t(e), quad L_T(e) = sum_(t < T) ell_t(e). $

#definition[外部遗憾][ 预测者在时域 $T$ 内的外部遗憾为 $R_T = hat(L)_T - min_(e in E) L_T(e)$。]

给定先验 $pi_0$ 与学习率 $eta > 0$，指数加权预测器在第 $t$ 轮取
$ p_t(e) = frac(pi_0(e) exp(-eta L_t(e)), sum_(e' in E) pi_0(e') exp(-eta L_t(e'))). $

#theorem[指数加权预测器的遗憾界][ 若 $t < T$ 时 $ell_t(e) in [a, b]$，则对支集含于 $pi_0$ 的任意比较分布 $q$，
$ hat(L)_T - sum_(t < T) sum_(e in E) q(e) ell_t(e) <= frac(D(q parallel pi_0), eta) + frac(eta T (b - a)^2, 8). $
特别地，均匀先验下取 $eta = sqrt(8 log |E| / (T (b - a)^2))$，得 $R_T <= (b - a) sqrt(T log |E| / 2)$。]

#proof[ 对势函数 $W_t = sum_e pi_0(e) exp(-eta L_t(e))$ 建立递推，用 Hoeffding 引理控制单步比值，再对 $t$ 求和并望远镜相消；取 $q$ 为单点分布即得外部遗憾界。]

学习率的其它取法给出不同的界。递减的 $eta_t = sqrt(log |E|) / (B sqrt(t + 1))$ 给出免时限的同阶界；取 $eta_t = min(1, sqrt(log |E| / (hat(L)_t + 1)))$ 的自适应形式给出一阶界 $R_T <= 2 sqrt(2 L_T^* log |E|) + 9 log |E|$，其中 $L_T^*$ 为最优专家的累积损失；若存在零损失专家，则界只依赖 $log |E|$。若在更新前先代入对下一轮损失的可预测猜测 $M_t$，则遗憾界中多出猜测误差的二次惩罚项，猜测完全准确时该项消失，此时界为 $epsilon^(-1) D(q parallel w_0)$；其基础是 Gibbs 更新的三点 KL 恒等式与离散 Pinsker 不等式。

AdaHedge 则完全免去学习率：记 $delta_t$ 为期望损失与混合损失之差（可混合性间隙），$Delta_T = sum_(t < T) delta_t$。

#theorem[AdaHedge 的免时限遗憾界][ 恒有 $R_T <= 2 Delta_T$；若 $ell_t(e) in [a, b]$，则 $Delta_T <= (b - a)(frac(1, 2) sqrt(T log |E|) + 1)$，故 $R_T <= (b - a)(sqrt(T log |E|) + 2)$，从而时均遗憾趋于零。]

#proof[ 由势函数关于尺度 $Delta$ 的单调性与 $1$-Lipschitz 性逐轮累加，再对 $2 Delta delta <= (b - a)^2 log |E| / 4$ 求和。]

下界方面，在两个专家上用 Rademacher 符号构造损失序列，可得任何因果预测者的最坏情形遗憾至少为 $c sqrt(T)$，其中 $c > 0$ 为绝对常数，故上述界在阶上不可改进。对二元序列的绝对损失预测，Cover 给出完整刻画：损失剖面可实现，当且仅当其二进补全的平均值恒为 $n / 2$ 且逐位差不超过 $1$；相应的极小极大遗憾为
$ V_n = frac(n, 2^n) binom(n - 1, floor(n / 2)), quad abs(V_n - sqrt(n / (2 pi))) <= 1 / 4, $
并且存在在每条序列上恰好达到 $V_n$ 的等化预测器。

将比较对象从固定专家放宽为固定变换 $phi : E -> E$，得到交换遗憾 $R_T^"swap" = max_phi (hat(L)_T - sum_(t < T) sum_(e in E) p_t(e) ell_t(phi(e)))$，它总不小于外部遗憾，并在时域拼接下次可加。广式博弈中因果全信息学习者的交换遗憾下界，则归约为一个关于 $[0, 1]$-值报酬序列的存在性假设。

可实现在线学习由组合维度刻画。概念类 $H$ 打散深度 $d$ 的错误树，是指每条根到叶路径上的查询与标号都被某个假设实现；Littlestone 维数 $op("Ldim")(H)$ 是此类深度的上确界。

#theorem[Littlestone 维数的最优性][ 若 $H$ 打散深度 $d$ 的错误树，则任何确定性在线分类器都存在可实现序列使其犯满 $d$ 个错误；反之，若 $H$ 不打散深度 $d + 1$ 的错误树，则标准最优算法在任意可实现序列上至多犯 $d$ 个错误。]

#proof[ 下界沿错误树逐步选择与算法预测相反的分支；上界对版本空间递归，并注意每犯一次错误，维数至少下降一。]

实值函数类有带阈值的加权版本：$alpha$-加权 Littlestone 维数满足 $2^d <= |F|$，经典错误树以零权嵌入后在 $alpha = 2$ 处与二进制情形完全对应，维数有界时还可用常数值的稠密子族逼近函数类。压缩方案给出另一种刻画：$d$-压缩方案由压缩映射与重构函数族组成，其存在性对子类封闭，而零压缩方案至少需要 $|cal(C)|$ 个重构函数。对实值函数类，$epsilon$-eluder 维数控制置信集宽度：平方误差置信集在 $u_t$ 处宽度超过 $epsilon$ 的轮数至多为 $(4 beta / epsilon^2 + 1) op("eluderDim")(F_0, epsilon)$，从而宽度的二进求和具有 $alpha T + O(beta / alpha) op("eluderDim")(F_0, alpha)$ 型的界。序列 Rademacher 复杂度 $frak(R)_T(ell)$ 则给出对抗性时变行动集上的上界：存在因果策略，其极小极大遗憾不超过 $2 frak(R)_T(ell)$。

其余框架包括：有限时域随机多臂老虎机中，共享策略下两个环境轨迹测度的相对熵等于各轮各臂相对熵的期望之和，并在有限行动集上化为拉臂次数的散度分解；独立采样下有界凸损失的在线遗憾经 Cesàro 平均转换为总体风险的超出量；睡眠专家问题经替代损失归约为非负象限上的无尺度 FTRL；在线线性回归的 Vovk–Azoury–Warmuth 预测器满足 $sum_(t < T) x_t^top V_(t + 1)^(-1) x_t <= log(op("det") V_T / op("det")(lambda I))$，由此给出对数型平方损失遗憾；一步极小极大对偶则由弱\*紧的 Radon 概率状态空间与 Sion 定理保证鞍点可达。

== 密度的本质上确界与密度型不等式

设 $lambda$ 为 $bb(R)$ 上的 Lebesgue 测度。以下先固定密度的本质上确界这一贯穿全节的不变量，再依次讨论顺序统计量的边际密度、次水平集指示函数的稳定性、卷积下的单调性，以及密度与方差的不等式。

#definition[密度的本质上确界][设 $mu$ 为 $bb(R)$ 上的 Borel 测度，$frac(d mu, d lambda)$ 为其 Radon–Nikodym 导数。定义
$ D(mu) = op("ess sup")_lambda frac(d mu, d lambda) in [0, infinity] $
并记 $M(mu)$ 为 $D(mu)$ 的实值化，即 $D(mu) < infinity$ 时取其值，否则取 $0$。]

#theorem[本质上确界的性质][导数几乎处处不超过 $D(mu)$，反之导数的任何几乎处处上界都是 $D(mu)$ 的上界；$D(mu) = 0$ 当且仅当导数几乎处处为零，从而与 $lambda$ 互相奇异的测度（特别地零测度与任意 Dirac 测度）的本质上确界为零。若 $mu <= c dot lambda$，则 $D(mu) <= c$；若 $mu$ 绝对连续于 $lambda$，则 $mu <= D(mu) dot lambda$，因而对任意集合 $s$ 有 $mu(s) <= D(mu) lambda(s)$，实值形式同样成立。平移不改变 $D(mu)$；以 $c$ 伸缩时，$D(mu)$ 变为 $abs(c)^(-1) D(mu)$，而 $c = 0$ 时两侧均为零。]

#proof[前两条由本质上确界的定义直接得到，互相奇异的情形用 Lebesgue 分解。绝对连续性与测度比较给出集合上的估计；平移与伸缩情形只需对密度作变量代换。]

对加权测度 $p dot lambda$，$D(p dot lambda)$ 就是 $p$ 的本质上确界。若非负密度 $p$ 在 $(0, infinity)$ 上连续而在 $(-infinity, 0]$ 上为零，则 $D(p dot lambda)$ 等于 $p$ 在 $(0, infinity)$ 上的逐点上确界，有界时其值有限；对 $bb(R)$ 上连续的非负密度亦然。特别地，$(a, b]$ 上均匀分布的 $M$ 等于 $(b - a)^(-1)$。若有限 Borel 测度 $mu$ 的特征函数可积，则 Fourier 反演给出密度，且 $D(mu)$ 等于该密度的逐点上确界、为有限值，并有
$ M(mu) <= frac(1, 2 pi) integral_bb(R) norm(hat(mu)(t)) dif t $

在概率空间上，若实随机变量 $X$ 的分布具有 Lebesgue 密度，则 $D(P_X) > 0$，从而 $X$ 的方差非零。

#definition[顺序统计量的边际密度][设 $F$ 为分布函数，$f$ 为密度。$n$ 个独立同分布样本的第 $k$ 个顺序统计量（从 $0$ 计）的边际密度为
$ g_(n,k)(x) = (k + 1) binom(n, k + 1) F(x)^k (1 - F(x))^(n - k - 1) f(x) $
而 $k >= n$ 时取 $0$。]

#theorem[顺序统计量的密度公式][设概率测度 $mu$ 由非负 Lebesgue 密度 $f$ 给出，$F$ 为其分布函数。则独立同分布样本的第 $k$ 个顺序统计量的分布以 $g_(n,k)$ 为 Lebesgue 密度；函数 $g_(n,k)$ 非负、可测、可积，且在 $bb(R)$ 上的积分为 $1$。]

#proof[将“恰有 $k$ 个样本不超过 $x$、一个样本落在 $x$ 附近”的事件分解为 $binom(n, k+1)$ 个互斥情形并积分；非负性与可测性由表达式读出，积分为 $1$ 则因为它是概率测度的密度。]

#theorem[Avikainen 的次水平集不等式][设 $p > 0$，$X$ 与 $Y$ 为同一概率空间上的实随机变量，$X$ 的分布具有有界的 Lebesgue 密度。则对任意阈值 $x in bb(R)$，存在只依赖于 $p$ 与密度上界的常数 $C$，使
$ norm(1_(X <= x) - 1_(Y <= x))_(L^p) <= C norm(X - Y)_(L^p)^(frac(p, p + 1)) $
对 $x$ 取上确界即得一致形式；$p = 2$ 时有 Bochner 积分与 $L^2$ 范数两种等价表述。]

#corollary[分布函数的稳定性][在同一假设下，逐点有 $abs(F_X(x) - F_Y(x)) <= C norm(X - Y)_(L^p)^(frac(p, p + 1))$，取上确界即得 Kolmogorov 距离的估计；$p = 2$ 时指数为 $2/3$。]

#proof[对指示函数之差积分并用有界密度控制 $X$ 落在阈值附近的概率，在偏差的 $L^p$ 范数与该概率之间作权衡；逐点估计由对指示函数积分得到。指数 $p/(p+1)$ 是精确的：在 $(0, 1)$ 上均匀测度与 $Y_delta$（在 $[0, delta]$ 上取 $0$、其余取恒等）的例子中可见，任何更大的指数都被破坏；特别地不存在形如 $abs(F_X(0) - F_Y(0)) <= C norm(X - Y)_(L^2)$ 的一致 Lipschitz 估计。]

#theorem[卷积下的密度与单调性][设 $f : bb(R) -> [0, infinity]$ 几乎处处可测，$nu$ 为 $sigma$-有限 Borel 测度。则卷积 $(f dot lambda) * nu$ 绝对连续于 $lambda$，其密度在 $z$ 处取值为 $integral_y f(z - y) dif nu(y)$。若 $mu$ 绝对连续于 $lambda$，则 $mu * nu$ 仍绝对连续；若 $mu$ 有限而 $nu$ 为概率测度，则 $D(mu * nu) <= D(mu)$，实值形式同样成立。]

#proof[密度公式由卷积的定义与 Fubini 定理得到，绝对连续性随之而来；单调性则因卷积密度是 $f$ 的平移族的积分平均，故其本质上确界不超过 $f$ 的本质上确界。]

在随机变量语言中，若 $X$ 与 $Y$ 独立、$X$ 具有 Lebesgue 密度，则 $X + Y$ 也具有 Lebesgue 密度，且 $D(P_(X+Y)) <= D(P_X)$。若两个可积非负密度 $p, q$ 在 $(-infinity, 0]$ 上几乎处处为零，则其卷积密度在 $x > 0$ 处为 $integral_0^x p(x - y) q(y) dif y$，在 $x <= 0$ 处为零。

#theorem[Statulyavichus 的密度–方差不等式][若实随机变量 $X$ 的分布具有 Lebesgue 密度，则
$ frac(1, 12) <= D(P_X)^2 "Var"(X) $
在扩充实数值意义下成立；若 $X$ 平方可积且 $D(P_X) < infinity$，则实值形式成立。]

#proof[将密度按水平集作层叠表示，并用方差对密度的集中程度的约束估计本质上确界与方差之积。]

常数是最优的：每个非退化区间上的均匀分布都取等。标准正态分布的 $M$ 等于 $frac(1, sqrt(2 pi))$，其平方严格大于 $frac(1, 12)$；而 $0$ 处的 Dirac 测度不满足密度假设，其密度–方差乘积为 $0$，说明密度假设不可去掉。

#definition[对数凹密度的卷积、缩放与条件均值][对两个实值密度 $f, g$，定义其卷积密度为 $(f * g)(z) = integral_y f(z - y) g(y) dif y$；对 $c in bb(R)$，定义缩放密度为 $f_c (y) = abs(c)^(-1) f(y / c)$。对独立随机变量 $U, V$ 的密度 $f_U, f_V$，定义条件均值函数
$ m(w) = frac(integral_v (w - v) f_U (w - v) f_V (v) dif v, integral_v f_U (w - v) f_V (v) dif v) $
即 $U$ 在 $U + V = w$ 条件下的条件均值。]

一维对数凹密度具有完整的解析理论：尾部衰减、单峰性与 $L^1$ 变差性质都由对数凹性推出，且对数凹性在卷积与缩放下保持。Efron 定理说明条件均值函数 $m$ 与卷积密度的导数同号。

== 扩散过程：生成元、鞅问题与随机完备性

一维扩散的生成元通常写成方差形式。

#definition[扩散生成元与 carré du champ][
设 $b, a : bb(R) -> bb(R)$，$f$ 二阶可微，定义
$ L_(b,a) f (x) = b(x) f'(x) + frac(1,2) a(x) f''(x) $。
其 carré du champ 为 $ Gamma_L (f,g)(x) = frac(1,2) a(x) f'(x) g'(x) $，与漂移无关。若 $a = sigma^2$，则 Stratonovich 漂移与 Itô 漂移相差 $frac(1,2) sigma sigma'$，两种写法互相转化。
]

在有限坐标空间 $bb(R)^iota$ 上，生成元取
$ L f = sum_i b_i partial_i f + frac(1,2) sum_(i,j) A_(i j) partial_i partial_j f $
的形式，其 carré du champ 由 $A$ 的对称部分给出，并在 $A(x)$ 半正定时于对角线上非负。一般地，称 $L$ 为扩散算子，若对二阶可微的 $Phi$ 恒有
$ L(Phi(f)) = Phi'(f) L f + Phi''(f) Gamma_L(f,f) $；
上述两类生成元都满足这一链式法则，而三阶微分算子以及两点空间上的跳过程算子都不满足。

与之配套的是 Stroock–Varadhan 鞅问题：过程 $X$ 是算子对 $(L, cal(D))$ 的解，若对每个 $f in cal(D)$，补偿过程
$ M_t^f = f(X_t) - f(X_0) - integral_0^t L f (X_s) dif s $
是鞅。由此得到 Dynkin 公式的逐轨道、条件与期望三种形式，调和函数给出鞅而次调函数给出次鞅，以及平方补偿过程与 carré du champ 的二次变差公式；布朗运动与常系数扩散给出非平凡的解。

#theorem[加性噪声积分方程的适定性][
设 $b$ 为 $K$-Lipschitz 漂移，$w$ 为连续驱动轨道。方程
$ Y_t = y_0 + integral_0^t b(Y_s) dif s + (w_t - w_0) $
有唯一的整体连续解 $Phi(y_0, w)$，它由 Picard 迭代逐点取极限得到，并满足时间平移的余圈律
$ Phi(y_0, w)_(s+t) = Phi(Phi(y_0, w)_s, w_s') $，其中 $w_s'$ 是把 $u$ 映为 $w_(s+u)$ 的轨道；若驱动过程强适应且样本轨道处处连续，则解过程也强适应。两个解之差由驱动增量之差经 Grönwall 型估计控制，界只依赖于 Lipschitz 常数与时间区间长度。
]
#proof[Picard 迭代在 Bielecki 范数下是压缩映射，其逐点极限给出解；唯一性与稳定性由 Grönwall 不等式给出，余圈律与适应性则由解的唯一性推出。局部 Lipschitz 漂移的情形由对称截断的解粘合而成。]

#theorem[Fisher–Wright 扩散的矩与转移核][
设 $D >= 0$，生成元为 $L_D f(s) = D s (1 - s) f''(s)$，$s in [0,1]$。$n$ 次多项式矩 $m_n(t,s)$ 满足
$ frac(dif m_n (t,s), dif t) = D n (n-1) (m_(n-1)(t,s) - m_n(t,s)) quad (n >= 2) $，
且 $m_0 = 1$，$m_1 = s$，
$ m_2(t,s) = s - s(1-s) e^(-2 D t) $。
单项式矩唯一确定单位区间上的概率测度，由此得到转移核与 $C([0,1])$ 上的 Feller 压缩半群，多项式在其中构成算子核。相应的路径空间测度给出连续轨道过程，其增量满足
$ bb(E)[(X_t - X_s)^4] <= frac(3,4) D^2 (t - s)^2 $。
]
#proof[矩半群由有限状态 Kingman 纯死亡生成元的指数矩阵作用在单项式上得到，其生成元给出上述方程组；Moran 链的频率矩在种群规模趋于无穷时一致收敛到 $m_n$，再由矩的唯一性确定转移核。]

#proposition[Fokker–Planck 方程的势解][
设 $a$ 为漂移场，$B$ 为扩散矩阵场。概率流为
$ J_alpha(x) = a_alpha(x) F(x) - frac(1,2) sum_beta partial_beta (B_(alpha beta) F)(x) $，
定常 Fokker–Planck 算子满足 $ cal(L)^*_(a,B) F = - sum_alpha partial_alpha J_alpha $。若 $B(x)$ 可逆、$F(x) > 0$ 且 $F$ 满足势条件
$ partial_beta op("log") F(x) = (B(x)^(-1) (2 a(x) - op("div") B(x)))_beta $，
则 $J(x) = 0$，从而 $cal(L)^*_(a,B) F = 0$。特别地，对 $F = c e^(-phi)$，势条件化为 $-partial_beta phi = (B^(-1)(2 a - op("div") B))_beta$。
]

在欧氏空间上，分部积分与散度定理给出后向 Kolmogorov 算子
$ cal(L)_(F,sigma) u = chevron.l F, nabla u chevron.r + frac(sigma^2, 2) Delta u $
与 Fokker–Planck 算子
$ cal(L)^*_(F,sigma) p = - op("div")(p F) + frac(sigma^2,2) Delta p $
在 $L^2(bb(R)^d)$ 中的形式伴随性；对梯度漂移 $F = - nabla V$，Gibbs–Boltzmann 密度 $Z^(-1) e^(-2 V / sigma^2)$ 是平稳解。

Lamperti 变换 $Lambda(x) = integral_(x_0)^x sigma(u)^(-1) dif u$ 在 $sigma$ 一阶连续可微且处处为正时是整体二阶连续可微的；当它两端趋于无穷时给出 $bb(R)$ 的保序同构，其逆同样二阶连续可微。生成元通过约化漂移
$ tilde(b)(y) = b(Psi(y)) / sigma(Psi(y)) - frac(1,2) sigma'(Psi(y)) $
与单位波动率扩散的生成元互相交织，两个鞅问题彼此等价，几何布朗运动由此得到实现。

Ornstein–Uhlenbeck 算子（漂移 $-gamma(x - mu)$，方差 $sigma^2$）的迭代 carré du champ 满足
$ Gamma_2(f,f) = gamma Gamma(f,f) + frac(1,4) sigma^4 (f''(x))^2 >= gamma Gamma(f,f) $，
因而半群具有指数梯度收缩与局部 Poincaré 不等式；路径解
$ X_t = mu + e^(-gamma t) (x_0 - mu) + sigma (W_t - W_0) - gamma sigma integral_0^t e^(-gamma (t - s)) (W_s - W_0) dif s $
由连续驱动轨道唯一确定。

#theorem[一维边界的 Feller 分类][
设尺度导数 $s'$ 与速度密度 $m$ 在 $(a,r]$ 上连续且 $m > 0$。令
$ Sigma(a,r) = integral_a^r s'(y) lr(( integral_y^r m(z) dif z )) dif y $，
并以 $s'$ 与 $m$ 互换的方式定义对偶量 $N(a,r)$。则左端点 $a$ 恰属于四类之一：$Sigma < infinity$ 且 $N < infinity$（正则），$Sigma < infinity$ 且 $N = infinity$（出口），$Sigma = infinity$ 且 $N < infinity$（入口），$Sigma = infinity$ 且 $N = infinity$（自然）。边界可达当且仅当 $Sigma(a,r) < infinity$，即正则或出口。
]
#proof[四类由两个积分的有限性穷尽且互斥；对偶积分的有限性刻画能否从边界出发。]

对 $dif Y_t = c dif t + sqrt(2 a_0 Y_t) dif W_t$，有 $s'(y) = y^(-c / a_0)$：$c <= 0$ 时原点为出口，$0 < c < a_0$ 时为正则，$c >= a_0$ 时为入口，可达当且仅当 $c < a_0$；几何布朗运动在 $0$ 处为自然边界。更一般地，Feller 算子 $D_v D_u$ 由一对尺度与速度 Stieltjes 函数刻画，取 $u = id$、$v = 2 id$ 时即为 $frac(1,2) f''$；Feller 势满足 $D_v D_u Psi = 1$，并由可选停止给出出口概率的上界。

#theorem[体积增长的随机完备性判别][
设 $(M,g)$ 为连通、测地完备的光滑无边黎曼流形，$V(x,r)$ 为体积函数。若
$ integral_a^R frac(r, op("max")(op("log") V(x, r), 1)) dif r -> infinity quad (R -> infinity) $，
则 $M$ 随机完备。特别地，体积增长不超过 $C e^(c r^2)$ 的流形、紧流形以及欧氏空间都是随机完备的；而 $e^(c r^alpha)$（$alpha > 2$）的增长使上述积分有界。
]
#proof[在预紧区域上构造迭代的 Dirichlet 预解链，对预解余项作高斯加权 Caccioppoli 估计与二进能量衰减，再用停时 Dynkin 公式控制有限时间爆炸概率。]

余下的工具包括：强对数凹势给出的 Gibbs 测度及其梯度矩界，高斯磨光与 ULA、MALA 核的显式密度和细致平衡，流形上由紧支撑光滑函数完备化得到的 $H_0^1(Omega)$、预解型的强制性与弱解的内部光滑性，以及经 Nash 嵌入得到的黎曼布朗运动的外蕴 Itô 方程。边界层的对数坐标变换、停时超鞅的出口概率界与 Doeblin 小化给出的一致收缩，是这些分析中反复使用的辅助工具。

== 扩散过程：转移核、不变分布与边界问题

设 $iota$ 为有限指标集。给定实矩阵 $M in bb(R)^(iota times iota)$、向量 $b in bb(R)^iota$ 与 $sigma_0 > 0$，仿射 Ornstein–Uhlenbeck 方程为
$ dif X_t = (-M X_t + b) dif t + sigma_0 dif W_t . $

#definition[仿射 Ornstein–Uhlenbeck 转移核][
记矩阵指数为 $exp(-t M)$。均值轨道与有限时域协方差分别为
$ m(t, x_0) = exp(-t M) x_0 + integral_0^t exp(-s M) b dif s , quad Sigma_t = sigma_0^2 integral_0^t exp(-s M) exp(-s M^T) dif s . $
转移核 $P_t(x, dot)$ 是以 $m(t, x)$ 为均值、$Sigma_t$ 为协方差的高斯测度。
]

对每条连续驱动轨道，积分因子法给出方程的全局唯一连续解，且不需要漂移的 Lipschitz 假设；解对初值仿射，并满足时间平移的 cocycle 恒等式。把它作用在独立布朗坐标族上，即得半直线连续轨道空间上的路径律，其 $t$ 时刻边缘恰为 $P_t(x_0, dot)$。一维情形 $M = (gamma)$ 给出 $m_t(x) = mu + e^{-gamma t}(x - mu)$ 与 $v_t = (sigma^2 / (2 gamma))(1 - e^{-2 gamma t})$，并满足 Chapman–Kolmogorov 复合律。

#theorem[平稳分布与 Lyapunov 方程][
设 $-M$ 的全部特征值实部为负。则 $M$ 可逆，$mu_infinity = M^(-1) b$ 与
$ Sigma_infinity = sigma_0^2 integral_0^infinity exp(-s M) exp(-s M^T) dif s $
满足 $M Sigma_infinity + Sigma_infinity M^T = sigma_0^2 I$，且这是该方程的唯一解。高斯测度 $pi = cal(N)(mu_infinity, Sigma_infinity)$ 是 $P_t$ 的不变概率测度，也是唯一的不变概率测度；均值、协方差与二阶矩均以指数速率收敛到相应的平稳量。
]

#proof[
把解分解为确定性均值流与中心化噪声积分。稳定性使 $exp(-t M)$ 指数衰减，故无穷 Gramian 积分收敛，分部积分给出 Lyapunov 方程，其唯一性来自伴随算子的谱条件。不变性与收敛率由 $m(t, x) - mu_infinity = exp(-t M)(x - mu_infinity)$ 及尾协方差恒等式 $Sigma_infinity = Sigma_t + exp(-t M) Sigma_infinity exp(-t M)^T$ 读出。
]

反之，若 $-M$ 不稳定且 $sigma_0 != 0$，则 $op("tr")(Sigma_t) >= sigma_0^2 t$，从而不存在不变概率测度。各向同性情形 $M = alpha I$ 给出 $Sigma_infinity = (sigma_0^2 / (2 alpha)) I$。

Langevin 方程是同一框架下带势能的特例。

#theorem[Gibbs 测度的不变性][
设 $f : bb(R)^d -> bb(R)$ 可微、$L$-光滑且 $mu$-强凸，$mu > 0$。则过阻尼 Langevin 方程 $dif Y_t = -gradient f(Y_t) dif t + sqrt(2) dif B_t$ 的解保持 Gibbs 测度不变，且梯度平方沿平稳轨道可积。对欠阻尼方程，相空间密度 $rho(x, v) = exp(-kappa (2 U(x) + norm(v)^2) / sigma^2)$ 在其生成元下不变。
]

#proof[
过阻尼情形由生成元与前向算子在 $L^2$ 中的分部积分对偶得到。欠阻尼情形的生成元逐点分裂为反对称的 Hamiltonian Liouville 算子与速度方向的 Ornstein–Uhlenbeck 算子，二者分别关于 $rho$ 积分为零。
]

相空间密度分解为位置密度与速度高斯密度之积，故位置边缘的期望可由边缘测度计算。Euler–Maruyama 离散化取二进步长 $Delta_l = 2^(-l)$：加入位置噪声后，一步转移核对任意两个初态有正重叠；而不加位置噪声时，只要 $u_1 + Delta u_2 != tilde(u)_1 + Delta tilde(u)_2$，相应转移核便互相奇异。

一维扩散的另一套工具是 Feller 的尺度与速度演算。

#definition[尺度函数与速度测度][
对漂移 $b$ 与方差 $a > 0$，固定基点 $x_0$，令
$ s'(x) = exp(-integral_(x_0)^x (2 b(u)) / a(u) dif u) , quad S(x) = integral_(x_0)^x s'(y) dif y , quad m(x) = 2 / (a(x) s'(x)) . $
速度测度为 $m(x) dif x$。
]

#theorem[调和函数与 Green 势][
生成元可写成散度形式 $cal(L)_(b,a) f = (1 / m) (dif / dif x)(f' / s')$。于是全局 $C^2$ 调和函数在任意 $[l, r]$ 上由两端值唯一确定：
$ h(x) = h(l) + (h(r) - h(l)) (S(x) - S(l)) / (S(r) - S(l)) . $
对称 Green 核 $G_(l,r)(x, y) = ((S(min(x, y)) - S(l))(S(r) - S(max(x, y)))) / (S(r) - S(l))$ 所给出的势 $u(x) = integral_l^r G_(l,r)(x, y) psi(y) m(y) dif y$ 满足 $-(cal(L)_(b,a) u)(x) = psi(x)$，$x in (l, r)$。
]

#proof[
与尺度函数复合消去生成元的一阶项，得到散度形式；对它分部积分即得调和分类与 Green 核的对称性，Green 势的二阶导数可直接算出。
]

概率流 $cal(J)(p) = b p - (1/2)(a p)'$ 与前向算子 $cal(L)^* p = -cal(J)(p)'$ 是同一结构的另一面。零通量稳态权 $w(x) = sigma(x)^(-2) exp(integral_(x_0)^x 2 b / sigma^2)$ 恰为速度密度的一半；多元情形中，负梯度漂移与各向同性扩散下的 Gibbs 权 $exp(-2 Phi / sigma^2)$ 逐点满足 $cal(L)^* p = 0$。

在流形上，生成元为 $1/2 Delta_M$。紧致流形上的布朗运动几乎必然不爆炸；测地球的黎曼体积有限、随半径单调且在半径为正时严格为正。增长条件 $V(r) = exp(r^3 - 1)$ 给出了随机不完备的快速增长模型。

#theorem[双壁反射方程的强存在唯一性][
设 $alpha < beta$，漂移与扩散系数在 $[alpha, beta]$ 上 $K$-Lipschitz。则对任意初值与连续滤过的布朗运动，双壁反射随机微分方程存在强解且路径唯一，解取值于 $[alpha, beta]$；系数全局 $C^1$ 时，唯一性在无约束的 càglàd 控制表述下仍然成立。
]

#proof[
解等价于 Skorokhod 双壁反射算子的不动点表示，且把系数截断到 $[alpha, beta]$ 不改变解。先对 Itô 差过程用运行上确界范数的 $L^2$ Grönwall 判据得到路径唯一性，再以 Picard 迭代构造强解。
]

下壁局部时只在 $X_s = alpha$ 处增长，因而对连续 $g$ 有 $integral_0^T g(X_s) dif ell_s^+ = g(alpha)(ell_T^+ - max(0, alpha - x))$。

路径空间一侧，半直线连续轨道上的分布收敛等价于各紧区间限制的分布收敛；借助 Skorokhod 拓扑中的一致加厚与越界集，这一判据可搬到随空间变化的概率空间。Duhamel 映射
$ u |-> e^(-alpha u) y_0 + w(u) - alpha integral_0^u e^(-alpha (u - s)) w(s) dif s $
联合连续，且可由任意连续轨道 $Z$ 经 $W(u) = Z(u) - Z(0) + alpha integral_0^u Z$ 反解。平稳 Ornstein–Uhlenbeck 轨道在双侧 Wiener 平移下满足 Langevin 恒等式，其拉回能量积分在 $lambda > 0$ 时收敛、严格为正并且是缓增随机变量。

== 仿射扩散的预解式、朗之万–福克–普朗克方程与混沌传播

设 $a, c in bb(R)$，$sigma > 0$，$lambda > 0$。一维仿射系数扩散在 $(0, infinity)$ 上的生成元为
$ cal(L)^0 psi(u) = frac(1, 2) sigma^2 u^2 psi''(u) + (a u + c) psi'(u) $，
相应的预解方程是 $cal(L)^0 psi - lambda psi = 0$。它的特征二次式
$ Q(rho) = frac(1, 2) sigma^2 rho^2 + (a - frac(1, 2) sigma^2) rho - lambda $
有一正一负两个实根 $rho_+$、$rho_-$。基本解由 Kummer 型积分构造：$(0,1)$ 上的 Beta 型积分
$ integral_0^1 s^(p-1) (1-s)^q exp(epsilon x s) dif s $
与 $(0, infinity)$ 上的 Gamma 型积分
$ integral_0^infinity (1+t)^(p-1) t^q exp(-x(1+t)) dif t $
分别在 $p > 0$、$q > -1$ 与 $p > 0$、$q > -1$、$x > 0$ 时可积，并满足 Kummer 微分恒等式；倒数变换 $psi(u) = u^(-p) w(kappa / u)$ 把标准 Kummer 方程化为上述预解方程。记 $kappa = 2 abs(c) / sigma^2$，按 $c$ 的符号取上述积分之一并乘以适当的幂，得到一对基本解 $psi_"up"$ 与 $psi_"down"$。

记 $cal(W)$ 为其 Wronskian。速度权与对称 Green 核为
$ m(v) = frac(2, sigma^2 v^2 abs(cal(W)(v))) $ 与
$ G_lambda(u, v) = m(v) psi_"up"(min(u, v)) psi_"down"(max(u, v)) $，
预解算子定义为 $ K_lambda[f](u) = integral_0^infinity G_lambda(u, v) f(v) dif v $。

#theorem[基本解组][
$psi_"up"$ 与 $psi_"down"$ 是预解方程的 $C^2$ 严格正解，分别严格递增与严格递减。Wronskian 处处为负，并满足 Liouville 公式
$ cal(W)(v) = C_cal(W) v^(-2a/sigma^2) exp(2c/(sigma^2 v)) $，$C_cal(W) < 0$。
方程的每个 $C^2$ 解都是二者的线性组合。若 $c > 0$，则在 $(0,1)$ 上有界的解必与 $psi_"up"$ 成比例。在无穷远处 $psi_"down"(v) / v^(rho_-)$ 趋于正常数且 $psi_"down"(v) -> 0$；在原点附近，$c < 0$ 时 $psi_"up"(u)$ 渐近于 $C u^beta exp(-kappa/u)$ 而 $psi_"down"(0+)$ 是有限正数，$c >= 0$ 时 $psi_"down"(u) -> infinity$。
]
#proof[
$c = 0$ 时方程是 Euler–Cauchy 方程，结论直接可见。$c != 0$ 时，对 Kummer 积分求导并代入方程即得解的恒等式，Wronskian 的形状由 Liouville 公式给出，单调性则来自被积函数的正性；线性张成是二阶线性方程的通解理论。
]

#theorem[预解算子的正则性与反演][
$G_lambda$ 在 $(0, infinity)^2$ 上严格为正；对有界可测函数 $f$，$v$ 的函数 $G_lambda(u, v) f(v)$ 在 $(0, infinity)$ 上可积，并且 $abs(K_lambda[f](u)) <= M/lambda$，其中 $M$ 是 $abs(f)$ 的上界。若 $f$ 有界连续，则 $K_lambda[f]$ 属于 $C^2(0, infinity)$ 且
$ (cal(L)^0 - lambda) K_lambda[f](u) = -f(u) $；
在 $f$ 的孤立间断点 $b$ 处，$K_lambda[f]''$ 的左右极限之差由 $f(b^+) - f(b^-)$ 显式给出。常值输入有闭式：$c >= 0$ 时 $K_lambda[1] = 1/lambda$，$c < 0$ 时
$ K_lambda[1](u) = frac(1, lambda)(1 - psi_"down"(u)/psi_"down"(0+)) $，
且此时 $K_lambda[f](u) -> 0$（$u -> 0^+$）。
]
#proof[
在 $v = u$ 处把积分分成两段并对 $u$ 求导，可得 $K_lambda[f]$ 的一阶与二阶导数公式。代入 $cal(L)^0$ 后两端由基本解所满足的方程相消，只剩下 Green 核在 $v = u$ 处导数跳跃所产生的 $-f(u)$；闭式则由 $K_lambda[1]$ 所满足的方程连同边界渐近行为确定。
]

#theorem[预解式的概率表示][
设 $W$ 为布朗运动，$Y$ 是随机微分方程 $dif Y_t = (a Y_t + c) dif t + sigma Y_t dif W_t$、$Y_0 = u > 0$ 的解，其中 $ E_t = exp((a - sigma^2/2) t + sigma W_t) $，$ Y_t = E_t (u + c integral_0^t E_s^(-1) dif s) $。
记 $tau$ 为 $Y$ 首次到达 $(-infinity, 0]$ 的时刻。则对 $(0, infinity)$ 上的有界 Borel 函数 $f$，
$ K_lambda[f](u) = bb(E)[integral_0^tau exp(-lambda t) f(Y_t) dif t] $。
特别地，当 $c < 0$ 时，$bb(P)(tau > T) = 1 - psi_"down"(u)/psi_"down"(0+)$，其中 $T$ 是独立的参数为 $lambda$ 的指数随机变量。
]
#proof[
对指数因子应用 Itô 公式即可验证 $Y$ 的方程。折现占有积分作为 $u$ 的函数满足同一预解方程，并在无穷远处有界，故与 $K_lambda[f]$ 重合；取 $f = 1$ 并对指数时刻作条件化即得存活概率的公式。
]

朗之万方程的福克–普朗克算子与后向算子分别为
$ cal(L)(p) = op("div")(p nabla Psi) + frac(v, 2) Delta p $ 与
$ cal(L)^*(f) = -lr(chevron.l nabla Psi, nabla f chevron.r) + frac(v, 2) Delta f $，
其中 $Psi in C^2(bb(R)^d)$，$v > 0$；二者对势函数与扩散系数的参数是线性的。

#theorem[福克–普朗克方程的刚性][
非归一化 Gibbs 密度 $exp(-2 Psi / v)$ 属于 $cal(L)$ 的核；$cal(L)$ 与 $cal(L)^*$ 互为形式伴随，并在共轭 $p = exp(-2 Psi / v) q$ 下化为加权散度形式 $frac(v, 2) op("div")(exp(-2 Psi / v) nabla q)$。若 $p in C^1(bb(R)^d)$ 非负且可积，$u in C^2(bb(R)^d)$ 的梯度至多线性增长，并且 $op("div")(p nabla u) = 0$，则在 $p$ 严格正的稠密集上 $nabla u = 0$；若 $p$ 处处严格正，则 $p$ 唯一确定 $Psi$（相差常数）。此外，若非负的时空连续函数 $p(x, t)$ 满足演化方程 $partial_t p = cal(L)(p)$ 且初值非零，则 $p$ 在 $(0, T] times bb(R)^d$ 上严格正。
]
#proof[
加权散度形式把 $op("div")(p nabla u) = 0$ 化为截断后取极限的能量恒等式，从而梯度恒为零；稳态的唯一性随即由势函数梯度的线性增长条件得到。抛物严格正性是强极值原理的结论。
]

设 $E$ 为有限维实内积空间。对有限测度 $P$、$v in E$ 与 $s in bb(R)$，指数–二次–线性倾斜由
$ Z_(v,s) = integral_E exp(lr(chevron.l v, x chevron.r) - frac(s, 2) norm(x)^2) dif P(x) $，
$ dif P_(v,s) = Z_(v,s)^(-1) exp(lr(chevron.l v, x chevron.r) - frac(s, 2) norm(x)^2) dif P $
定义。Ornstein–Uhlenbeck 平滑信道为 $U = sqrt(1 - sigma^2) X + sigma Z$，其中 $Z$ 为独立的标准高斯元；其平滑密度是
$ p_sigma(u) = integral_E (2 pi sigma^2)^(-d/2) exp(-norm(u - sqrt(1 - sigma^2) x)^2/(2 sigma^2)) dif P(x) $，
而给定 $U = u$ 时 $X$ 的正则条件分布是参数为 $v(u) = frac(sqrt(1 - sigma^2), sigma^2) u$、$s = frac(1 - sigma^2, sigma^2)$ 的倾斜测度 $P_(v(u), s)$。

#theorem[Tweedie 公式][
若 $s > 0$，则对每个 $k in bb(N)$，函数 $norm(x)^k exp(lr(chevron.l v, x chevron.r) - frac(s, 2) norm(x)^2)$ 关于 $P$ 可积，因而 $P_(v,s)$ 是具有各阶有限矩的概率测度；设 $P$ 为概率测度，$0 < sigma <= 1$，则 $p_sigma$ 处处可微，且
$ nabla log p_sigma(u) = -frac(u, sigma^2) + frac(sqrt(1 - sigma^2), sigma^2) integral_E x dif P_(v(u), s)(x) $。
标准高斯测度在正向平滑下不变，此时 $nabla log p_sigma(u) = -u$。
]
#proof[
高斯核的梯度有全局界，故可在积分号下求导；核的指数分解把导数化为反向核下的期望。
]

最后考虑可交换随机元族，其联合分布在任意指标置换下不变；点–边联合可交换与排除某一指标的可交换性分别适用于带交互的数组与单点标记。有限总体上均匀抽样的碰撞概率有 $r^2/n$ 型的界，条件 Slutsky 引理则把边缘收敛提升为联合收敛。

#theorem[混沌传播][
设三角阵列 $(X^n_1, dots, X^n_(m_n))$ 取值于波兰 Borel 空间，且每个 $X^n$ 可交换，$m_n -> infinity$。若单个二元组 $(X^n_(j_1), X^n_(j_2))$ 依分布收敛到 $eta times.o eta$，其中 $eta$ 为确定性概率测度，则对每个固定的 $r$，前 $r$ 个分量的联合分布收敛到 $eta^(times.o r)$，并且经验测度 $frac(1, m_n) sum_(j < m_n) delta_(X^n_j)$ 依分布收敛到 $eta$；反之，经验测度依分布收敛到 $eta$ 也推出同样的有限维收敛。若单个非排除边缘的分布族相对紧，则经验测度的分布族也相对紧。
]
#proof[
由可交换性，任意固定个分量的联合分布由二元边缘决定；再用碰撞界把经验测度的积分与确定性前缀的积分比较，并以条件 Slutsky 引理提升为有限维收敛。
]

== 连续 Itô 过程与 Feller 分支扩散

设 $(Omega, cal(F), P)$ 为概率空间，$(cal(F)_t)_(t >= 0)$ 为其滤流，$W$ 为关于该滤流几乎必然连续的前布朗运动。对实值过程 $X$ 与有限时域 $T$，记

$ X^*_T (omega) = sup_(p, q in bb(N), p/(q+1) <= T) abs(X_(p/(q+1))(omega)), $

即沿 $[0, T]$ 中的非负有理时刻取值所得的运行上确界；它逐点控制每个时刻的取值，并且关于 $omega$ 可测。

#definition[连续 $L^2$ Itô 过程][称过程 $X$ 关于 $(cal(F), W, P)$ 为连续 $L^2$ Itô 过程，若它连续且强可预测，并存在漂移系数 $mu$ 与扩散系数 $sigma$，使对几乎处处的轨道有

$ X_t = X_0 + integral_0^t mu_u dif u + integral_0^t sigma_u dif W_u, $

其中随机积分按 $L^2$ Itô 积分理解。]

每个这样的过程在任意时刻的取值属于 $L^2(P)$，并且对每个有限时域 $T >= 0$ 有 $(X^*_T)^2 in L^1(P)$。过程类对线性运算封闭：同一布朗运动驱动的两个过程之差仍是过程，其系数相应相减；加上确定性线性漂移 $c t$ 使漂移系数平移 $c$ 而扩散系数不变，且这一操作给出过程类上的等价关系。特别地，确定性仿射轨道 $X_t = x + c t$ 是漂移为 $c$、扩散为零的过程；而恒为零的过程在 $c > 0$ 时不是漂移为 $c$、扩散为零的过程。

#theorem[空间与时空 Itô 公式][设 $X$ 为漂移 $mu$、扩散 $sigma$ 的连续 $L^2$ Itô 过程。若 $f in C^2(bb(R))$ 的一阶与二阶导数有界且 $f''$ 一致连续，则在任意可测集 $A$ 上有集合积分形式的 Itô 公式

$ f(X_t) = f(X_0) + integral_0^t (f'(X_u) mu_u + 1/2 f''(X_u) sigma_u^2) dif u + integral_0^t f'(X_u) sigma_u dif W_u. $

对 $[s, t] times bb(R)$ 上满足二阶时间与三阶空间 Taylor 余项一致有界条件的有界连续检验函数 $(F, F_t, F_x, F_(x x))$，相应的时空 Itô 公式同样成立。取 $A = Omega$ 即得各自的期望形式。]

#proof[将检验函数沿过程作 Taylor 展开，余项由导数的有界性与一致连续性控制，再对 Itô 积分取极限即得；时空情形需同时展开时间与空间两个变量。]

#theorem[全局 Lipschitz 方程的适定性][设一维漂移与扩散系数满足全局 Lipschitz 条件，因而满足线性增长条件。则相应的 Itô 随机微分方程存在连续 $L^2$ 强解；解在有限时域上的运行上确界满足由 Gronwall 不等式给出的线性增长 $L^2$ 估计，且估计常数不依赖于 Lipschitz 常数；解唯一。]

#proof[以逐步逼近构造解，Lipschitz 条件给出二阶矩的 Gronwall 估计，同一估计也给出两个解之差的消失。]

#definition[Feller 分支与平方 Bessel 方程][设 $a, b, c in bb(R)$。称 $X$ 为系数 $(a, b, c)$ 的 Feller 分支方程（亦即 CIR 或平方 Bessel 型方程）的连续 $L^2$ Itô 解，若它是漂移为 $b X_t + c$、扩散为 $sqrt(2 a max(X_t, 0))$ 的连续 $L^2$ Itô 过程，即

$ dif X_t = (b X_t + c) dif t + sqrt(2 a max(X_t, 0)) dif W_t. $]

以下设 $b = 0$，$a >= 0$，$c >= 0$。令

$ psi_a(h, lambda) = lambda/(1 + a lambda h), quad Phi_(a, c)(h, lambda) = cases(e^(- c lambda h) & "若" a = 0, (1 + a lambda h)^(-c/a) & "若" a != 0), $

并对固定的 $t$ 置

$ F(r, x) = Phi_(a, c)(t - r, lambda) e^(- psi_a(t - r, lambda) x). $

#theorem[Laplace 检验函数与后向 Kolmogorov 方程][对 $a >= 0$，$c >= 0$，$lambda >= 0$ 与 $r <= t$，函数 $F$ 满足

$ partial_r F + c partial_x F + a x partial_(x x) F = 0, $

并且在 $r <= t$、$x >= 0$ 上有 $abs(F) <= 1$ 与 $abs(partial_r F) <= (a + c) lambda$；此外它满足时间上一致二阶、空间上一致二阶与三阶的 Taylor 余项估计。]

#proof[将 $psi_a$ 与 $Phi_(a, c)$ 的显式表达式代入并逐项求导即得方程；一致余项估计由各阶导数的显式表达式及其有界性推出。]

几乎必然连续的实值过程可典范地实现为 Skorokhod 路径空间中的连续路径：在某个可测集上它等于连续路径的嵌入，在其外取零值；逐点求值由示性函数给出，且当各坐标可测时该实现严格可测。于是过程的律成为路径空间上的概率测度。

#theorem[Feller 指数鞅恒等式与律唯一性][设 $a >= 0$，$c >= 0$，$X$ 为非负连续 $L^2$ Itô 解

$ dif X_t = c dif t + sqrt(2 a X_t^+) dif W_t. $

则过程 $F(u, X_u)$ 是指数鞅：对任意 $s <= u$、$lambda > 0$ 与 $A in cal(F)_s$ 有集合积分形式的 Laplace 鞅恒等式，对任意有限过去网格 $t_1, dots, t_r <= s <= u$ 有有限维指数鞅恒等式。因此，若两个这样的解均自 $0$ 出发，则它们在路径空间上的律相同。]

#proof[将上一条定理代入时空 Itô 公式，随机积分项消失而得鞅恒等式；有限维情形取乘积后，利用非负象限上 Laplace 变换对概率测度的唯一性，即得路径律的唯一性。]

最后，恒为零的过程在 $a = c = 0$ 时是退化的解并满足上述恒等式，而在 $a = 0$、$c > 0$ 时不满足，说明条件是精确的。

== 离散随机矩阵的反集中与奇异性

设 $(Omega, P)$ 为概率空间。对可测空间 $alpha$ 上的测度 $mu$，记其最大点质量为
$ abs(mu)_infinity = sup_(a in alpha) mu(lr(\{ a \})) $，
并把满足 $mu(lr(\{ a \})) > 0$ 的点称为原子；随机变量 $xi$ 的最大点质量即其分布的最大点质量 $sup_a P(xi = a)$。有限支撑的概率测度必有正的最大点质量；有限测度的原子集至多可数，而单点集去掉原子集后的部分总是零测集。

#definition[独立同分布随机矩阵][
设 $M$ 为取值于 $n times n$ 实矩阵的随机矩阵。若每个元素可测、$n^2$ 个元素相互独立且同分布于 $mu$，则称 $M$ 为以 $mu$ 为元素分布的独立同分布随机矩阵；若此外每个元素的最大点质量不超过 $p$，则称 $M$ 为参数 $p$ 的独立集中度有界矩阵。
]

元素分布为 $mu$ 的独立同分布矩阵的典型模型是坐标乘积测度 $mu^(n^2)$ 上的坐标矩阵；沿行、列的单射重编号保持这一性质。实参数 Bernoulli 测度 $upright("Ber")(p) = p delta_1 + (1 - p) delta_0$（$delta_a$ 为 $a$ 处的点质量）在 $0 <= p <= 1$ 时是概率测度，其最大点质量为 $max(p, 1 - p)$；特别地公平 Bernoulli 测度的最大点质量为 $1/2$。

#lemma[独立性与点质量界][
设 $X$ 与 $Y$ 为有限测度空间上独立的可测随机变量，且 $Y$ 的每个单点质量不超过 $q >= 0$。则对任意可测集 $E$ 与函数 $f$，
$ P(X in E and Y = f(X)) <= q P(X in E) $。
取 $E$ 为全空间得 $P(Y = f(X)) <= q$，其补形式为 $ (1 - q) P(X in E) <= P(X in E and Y != f(X)) $。
]
#proof[对 $X$ 的取值作条件化；固定 $X = x$ 后由独立性，事件 $Y = f(x)$ 的概率至多为 $q$，再对 $x in E$ 取期望即可。]

#definition[最小奇异值][
对实矩阵 $M in bb(R)^(m times n)$，定义 $ sigma_min (M) = inf_(norm(v)_2 = 1) norm(M v)_2 $。
]

#proposition[最小奇异值的性质][
对任意 $M$ 与 $v in bb(R)^n$ 有 $sigma_min (M) norm(v)_2 <= norm(M v)_2$；当列指标集非空且有限时，定义中的下确界由某个单位向量取到。对 $n times n$ 矩阵，$sigma_min (M) = 0$ 当且仅当 $det M = 0$。映射 $M mapsto sigma_min (M)$ 按元素上确界范数是 $sqrt(m n)$-Lipschitz 的，因而连续且 Borel 可测。若 $M$ 可逆，则
$ norm(M^(-1) w)_2 <= norm(w)_2 / sigma_min (M) $，$ abs(lr(chevron.l u, M^(-1) w chevron.r)) <= norm(u)_2 norm(w)_2 / sigma_min (M) $。
]
#proof[把单位向量代入定义并按齐次性放缩即得基本界；下确界的可达性来自单位球面的紧性，奇异性刻画则是核空间非平凡的另一种说法。]

一维情形尤为简单：$sigma_min (A) = abs(A_(0,0))$，故参数 $p$ 的独立集中度有界一阶矩阵满足 $P(det M = 0) <= p$，而元素分布为 $mu$ 时恰有 $P(det M = 0) = mu(lr(\{ 0 \}))$。二维时，同样的方法给出 $P(det M = 0) <= p + 2 p^2$；对公平的 $lr(\{ 0, 1 \})$-Bernoulli 矩阵，这个概率恰好等于 $5/8$。

设 $R$ 为有限交换环，$xi$ 为 $R$ 上的概率分布。$m times n$ 随机矩阵的独立同分布模型由
$ cal(M)_(m,n)(M) = product_(i,j) xi(M_(i j)) $
给出，$xi$ 为均匀分布时即 $R^(m times n)$ 上的均匀分布。另一方面，对 $op("GL")_n (R)$ 的子群 $H$ 可取其上的 Haar（即均匀）概率测度并推前到 $op("GL")_n (R)$；重要的特例是初等子群 $E_n (R)$ 与 $op("SL")_n (R)$，其中 $E_n (R) subset.eq op("SL")_n (R)$。对有限加法群上的分布 $xi$，记其加性特征 $chi$ 的 Fourier 系数为 $hat(xi)(chi) = sum_(x in R) xi(x) chi(x)$，并考察模长严格小于 $1$ 的 Fourier 系数的最大模长。

#theorem[有限局部环上的全变差估计][
设 $R$ 为有限局部环，$xi$ 为 $R$ 上的概率分布，$epsilon > 0$。假设 $xi$ 模极大理想不集中于单个剩余类，其支集不包含于任何真子环的仿射平移，且其模长小于 $1$ 的 Fourier 系数的最大模长有定量余量。则存在显式常数 $K$，使独立同分布矩阵 $cal(M)_(m,n)$ 与 Haar 矩阵 $cal(G)_(n,n)$ 之间的全变差距离有显式上界；该上界由 $R$ 的加法子群个数、$abs(R)$ 以及 $ sup_(j > 0) (j^T + 1) / (1 + epsilon)^j $ 给出。对 $R = bb(Z) / p^a bb(Z)$ 与 $op("SL")_n (R)$ 有相应的特化形式。
]
#proof[对矩阵的列逐列作 Fourier 展开并比较特征的平均值，误差由加法子群的个数以及多项式除以指数函数的上确界控制。]

对素数 $p$ 与 $a != 0$，$bb(Z) / p^a bb(Z)$ 的剩余域同构于 $bb(Z) / p bb(Z)$，其基数为 $p$、特征为 $p$；$bb(Z) / n bb(Z)$ 没有真子环，而 $bb(Z) / p^a bb(Z)$ 恰有 $a + 1$ 个加法子群。

#theorem[Bourgain–Vu–Wood 指数奇异性界][
设 $M$ 为 $n times n$ 随机实矩阵，其 $n^2$ 个元素相互独立，且每个元素的最大点质量不超过 $p_0 < 1$。则存在只依赖于 $p_0$ 的 $c < 1$，使 $P(det M = 0) <= c^n$。
]
#proof[将奇异事件按列的线性相关性分解，反复对已生成子空间作条件化，并用独立性与最大点质量界控制每一列落入该子空间的概率，最后对例外事件作并界。]

这两个假设都是尖锐的。取 $p_0 = 1$ 时，恒为零的坐标矩阵系综满足参数 $1$ 的独立集中度有界条件，但 $P(det M = 0) = 1$；更一般地，不存在 $delta < 1$ 与 $n_0$，使 $P(det M = 0) <= delta^n$ 对所有 $n >= n_0$ 及所有满足该点质量条件的随机矩阵一致成立。完全的 $n^2$ 个元素的相互独立性同样不可减弱：对每个 $n >= 2$，取各行相同、每行由独立公平 Bernoulli 变量组成的矩阵，则该系综恒奇异。

== 概率分布的构造、矩估计与集中不等式

设 $p,q>0$ 且 $a<b$，四参数 Beta 分布在 $(a,b)$ 上的密度为 $f_(p,q,a,b)(y)=(y-a)^(p-1)(b-y)^(q-1)/(B(p,q)(b-a)^(p+q-1))$。其核满足 Pearson 型方程 $((x-a)(b-x)g(x))'=((p b+q a)-(p+q)x)g(x)$，其解在相差常数倍的意义下唯一。取 $a=-1$、$b=1$、$p=(1+gamma)/L$、$q=(1-gamma)/L$（$L>0$，$abs(gamma)<1$），相应分布的均值为 $gamma$，二阶矩为 $(L+2gamma^2)/(2+L)$。

Beta 分布的分布函数是正则化不完全 Beta 函数，其分位数满足反射公式 $q_(a,b)(u)=1-q_(b,a)(1-u)$。当 $1<=a<b$ 时，众数 $(a-1)/(a+b-2)$ 严格小于中位数，中位数又严格小于均值 $a/(a+b)$；其余情形由对称性得到。

#lemma[二项分布的中位数][对任意 $n$ 与 $p in [0,1]$，二项分布 $"Bin"(n,p)$ 的下中位数等于 $floor(n p)$ 或 $ceil(n p)$；当 $n p$ 为整数 $m$ 时，中位数恰为 $m$。]

Beta 分布的集中性质由指数倾斜控制。当 $0<beta<=alpha$ 时，$"Beta"(alpha,beta)$ 经 $e^(u x)$（$u>=0$）倾斜后的方差不超过原方差，因而对 $t>=0$ 有单侧界 $bb(E)e^(t(X-alpha/(alpha+beta)))<=exp("Var"(X)t^2/2)$，另一侧由反射得到；两侧同时成立的界需要更精细的常数。记 $sigma(alpha,beta)=1/(4(alpha+beta+1))$。

#theorem[Beta 分布的最优次高斯界][对任意 $alpha,beta>0$，中心化变量 $X-alpha/(alpha+beta)$ 的矩母函数不超过 $exp(sigma(alpha,beta)t^2/2)$。对对称分布 $"Beta"(alpha,alpha)$，$sigma(alpha,alpha)$ 是最小的次高斯方差代理，故 $P(abs(X-1/2)>=t)<=2 exp(-2(2 alpha+1)t^2)$。]

#proof[对密度作分部积分，把矩母函数化为指数倾斜测度下的方差并控制之；对称情形下该常数恰等于方差，而任何次高斯方差代理都不小于方差。]

将 Beta 分布沿正态分位数映射推前得到 Beta-正态分布，$alpha=beta=1$ 时退化为正态分布。Bernstein–Beta 基密度 $(m+1)binom(m,j)t^j(1-t)^(m-j)$ 即 $"Beta"(j+1,m-j+1)$ 的密度，其生存函数等于二项尾概率；它们的凸组合给出密度与生存函数均被 $(m+1)/tau$ 控制的混合分布，并可由升阶算子表为任意更高次数的混合。有限维实内积空间 $E$ 的单位球面均匀分布是 $1/(op("dim")E)$-次高斯的，且该常数最优。

有偏 Rademacher 分布 $mu_p=((1-p)/2)delta_(-1)+((1+p)/2)delta_1$ 是概率测度当且仅当 $p in [-1,1]$，方差为 $1-p^2$。若 $g$ 服从方差 $v!=0$ 的正态分布，则 $op("sgn")(g-c)$ 服从 $mu_(op("erf")((mu-c)/sqrt(2v)))$。平移与取符号保持独立性，故两两独立的有偏 Rademacher 序列的经验均值几乎必然收敛于 $p$，相互独立的正态符号序列亦然。

二项分布的矩由大小偏倚恒等式 $bb(E)[K f(K)]=(n+1)p bb(E)[f(K'+1)]$ 递推，其中 $K tilde.eq "Bin"(n+1,p)$、$K' tilde.eq "Bin"(n,p)$；由此均值为 $n p$，方差为 $n p(1-p)$。Jensen 不等式给出 $(n p)^ell<=bb(E)[K^ell]$，Ahle 的上界为 $bb(E)[K^ell]<=(n p+ell/2)^ell$。同一恒等式把加权尾概率化为少一次试验的上尾概率，并给出乘法型 Chernoff 界 $P(K>(1+delta)n p)<=exp(-n p delta^2/3)$（$delta in [0,1]$）与 $P(K<(1-delta)n p)<=exp(-n p delta^2/2)$。

二元分布由独立约化构造。二元 Poisson 分布取三个独立 Poisson 变量 $W,U,V$ 并令 $(W+U,W+V)$，可容许参数满足 $lambda_(X Y)<=lambda_X$ 与 $lambda_(X Y)<=lambda_Y$；边缘为参数 $lambda_X$、$lambda_Y$ 的 Poisson 分布，协方差为 $lambda_(X Y)$。二元二项分布是四格多项分布按坐标求和的推前，参数满足 Fréchet–Hoeffding 条件，边缘为二项分布，协方差为 $N(p_(X Y)-p_X p_Y)$。两者都由特征函数唯一确定。以 $"Beta"(a,b)$ 变量为共同成功概率的两次条件独立抽样给出组内相关为 $1/(a+b+1)$ 的 Pólya 罐对。当 $N->infinity$ 且 $b_N/N->1/omega$ 时，Beta-二项分布依全变差收敛于负二项分布，再令 $omega->0^+$ 则收敛于 Poisson 分布。

Burr XII 分布在 $x>0$ 上的分布函数为 $1-(1+(x/s)^tau)^(-alpha)$，$alpha=1$ 时化为 log-logistic 分布，正数倍缩放把尺度 $s$ 乘以同一因子。有界 Pareto 分布在 $[l,r]$ 上的密度为 $alpha l^alpha x^(-(alpha+1))/(1-(l/r)^alpha)$。Birnbaum–Saunders 分布是标准正态变量在 $z|->beta(alpha z/2+sqrt((alpha z/2)^2+1))^2$ 下的像，中位数为 $beta$，均值为 $beta(1+alpha^2/2)$。标准 Cauchy 分布是 $(-pi/2,pi/2)$ 上均匀分布经 $tan$ 的像；若 $X,Y$ 独立且服从标准 Cauchy 分布，则 $(X+Y)/(1-X Y)$ 仍服从标准 Cauchy 分布并与 $Y$ 独立。

#theorem[二元高斯的象限概率与 Bussgang 协方差][设 $(X,Y)$ 服从标准二元高斯分布，相关系数为 $rho$，则 $P(X<=0,Y<=0)=1/4+arcsin(rho)/(2pi)$。对平方可积的 $h$，令 $alpha=bb(E)[X h(X)]$，则 $h(X)=alpha X+w$，其中 $bb(E)[w X]=0$ 且 $op("Cov")(h(X),Y)=alpha rho$。]

#proof[象限概率由符号乘积期望 $bb(E)[op("sgn")(X)op("sgn")(Y)]=(2/pi)arcsin(rho)$ 得到；Bussgang 部分用高斯分部积分 $alpha=bb(E)[h'(X)]$，再对条件于 $X$ 的 $Y$ 展开。]

正定协方差下，残差 $X_1-(K_(12)/K_(22))X_2$ 与 $X_2$ 独立。卡方分布的标准化变量 $(x-k)/sqrt(2k)$ 在 $k->infinity$ 时依分布收敛于标准正态分布，上尾满足 $P(chi^2_k>=(1+epsilon)k)<=exp(-k(epsilon-log(1+epsilon))/2)$，各阶标准化矩关于 $k$ 一致有界，且 $(bb(E)[chi_k])^2<=k-1/2+1/(7k)$。独立非中心卡方变量的正系数线性组合具有闭式 Laplace 变换。

#theorem[复高斯的 Wick 公式][对联合中心化的复高斯变量 $Z_1,Z_2,Z_3,Z_4$，有 $bb(E)[Z_1 Z_2 Z_3 Z_4]=bb(E)[Z_1 Z_2]bb(E)[Z_3 Z_4]+bb(E)[Z_1 Z_3]bb(E)[Z_2 Z_4]+bb(E)[Z_1 Z_4]bb(E)[Z_2 Z_3]$。特别地，$op("Cov")(abs(Z)^2,abs(W)^2)=abs(bb(E)[Z overline(W)])^2+abs(bb(E)[Z W])^2$。]

#proof[对联合复高斯的特征函数求四次导数，或将实高斯的四因子 Isserlis 公式复化；协方差公式是它取共轭后的特例。]

方差为 $v$ 的圆对称复高斯变量的实部与虚部独立，各服从方差 $v/2$ 的正态分布；$abs(z-m)^2$ 服从指数分布，$abs(z)$ 服从 Rayleigh 分布。独立真复高斯的卷积仍是真复高斯，均值与协方差相加；同一向量的两个线性像独立当且仅当交叉协方差为零。标准复高斯下二次型的 Laplace 变换为 $bb(E)e^(-c abs(lr(chevron.l v,x chevron.r))^2)=(1+c sum_k abs(v_k)^2)^(-1)$。

最后考虑对称 Bernoulli 卷积 $nu_c$，即独立公平符号的随机级数 $sum_(k=0)^infinity c^(k+1)epsilon_k$（$abs(c)<1$）的分布，其特征函数满足 $hat(nu)_c(t)=cos(t c)hat(nu)_c(t c)$，支集含于广义 Cantor 集 $K_c$；按下标集稀疏化时它分解为两个互补稀疏卷积的卷积。

#theorem[纯类型二分与黄金比例处的奇异性][对每个参数 $c$，$nu_c$ 或关于 Lebesgue 测度绝对连续，或与之相互奇异。$c=1/2$ 时它是 $[-1,1]$ 上的均匀分布，$c=1/3$ 时它是三分 Cantor 测度，$c=(sqrt(5)-1)/2$ 时它与 Lebesgue 测度相互奇异。]

#proof[纯类型性是独立随机级数的 Jessen–Wintner 定理的结论；$c<1/2$ 时 $K_c$ 的 Lebesgue 测度为零，黄金比例情形则由有界系数幂级数与稀疏化卷积的横截性估计得到。]

== 指数分布的变体与若干分布族的结构

设 $r > 0$，以 $op("Exp")(r)$ 记速率为 $r$ 的指数分布，其分布函数在 $x >= 0$ 处等于 $1 - e^(- r x)$。本节考察由指数分布经截断、变换与取极值得到的若干分布族，并给出指数次序统计量的表示。

#definition[截断指数分布与对数伽马分布][设 $r > 0$、$W > 0$。把 $op("Exp")(r)$ 条件化在 $(0, W)$ 上，得到上截断指数分布，其密度为 $ f_(r, W)(x) = frac(r e^(- r x), 1 - e^(- r W)) quad (0 < x < W) $，在其余点处取 $0$。又设 $alpha > 0$、$beta > 0$：形状为 $beta$、速率为 $alpha$ 的伽马分布在 $t mapsto e^(- t)$ 下的推前称为对数伽马分布，它支于 $[0, 1]$，在 $(0, 1)$ 上的密度为 $ frac(alpha^beta, Gamma(beta)) (- op("log") x)^(beta - 1) x^(alpha - 1) $。]

截断指数分布的均值为 $ 1/r - frac(W e^(- r W), 1 - e^(- r W)) $。对数伽马分布在 $alpha + q > 0$ 时有 $q$ 阶矩 $ (alpha / (alpha + q))^beta $，故其方差为 $ (alpha / (alpha + 2))^beta - (alpha / (alpha + 1))^(2 beta) $，而 $x mapsto x^c$（$c > 0$）把参数为 $(alpha, beta)$ 的对数伽马分布变为参数为 $(alpha/c, beta)$ 的对数伽马分布。参数越界时上述测度均取为零测度。

#theorem[指数化分布与最大值][设 $mu$ 为 $bb(R)$ 上的 Borel 概率测度，$alpha > 0$，记其分布函数为 $F_mu$。由分布函数 $F_mu^alpha$ 生成的 Lebesgue–Stieltjes 测度记作 $mu^alpha$。则 $mu^alpha$ 是概率测度，$mu^1 = mu$，并且 $(mu^alpha)^beta = mu^(alpha beta)$（$beta > 0$）；当 $alpha = d$ 为正整数时，$mu^d$ 恰为 $d$ 个独立 $mu$ 分布随机变量最大值的分布。]

#proof[$u mapsto u^alpha$ 把 $[0, 1]$ 映入自身并保持端点与单调性，故 $F_mu^alpha$ 仍是分布函数；幂的复合给出指数相乘，最大值的分布由独立性直接算出。]

此外，若 $alpha >= 1$，则 $F_(mu^alpha)(x) <= F_mu(x)$ 对一切 $x$ 成立；若 $0 < alpha <= 1$，则不等号反向。广义分位数满足 $ F_(mu^alpha)^(-1)(u) = F_mu^(-1)(u^(1/alpha)) $（$u in [0, 1]$）。

取 $mu = op("Exp")(r)$ 即得指数化指数分布，其密度为 $ alpha r (1 - e^(- r x))^(alpha - 1) e^(- r x) $（$x > 0$）；把底分布换成 Weibull 分布则得到三参数的指数化 Weibull 分布，其分布函数为 $(1 - e^(- b x^a))^theta$，并在 $a <= 1$、$theta <= 1$ 时具有递减失效率。

#theorem[指数次序统计量的 Rényi 表示][设 $n >= 1$、$r > 0$，$X_0, dots, X_(n-1)$ 独立同分布于 $op("Exp")(r)$，其降序排列记作 $X_((0)) >= dots >= X_((n-1))$。则 $ (X_((k)))_(k < n) tilde.eq (sum_(j >= k) X_j / (j + 1))_(k < n) $。因此对任意系数 $c_k$，加权和 $sum_k c_k X_((k))$ 与独立加权和 $sum_k (frac(1, k + 1) sum_(j <= k) c_j) X_k$ 同分布。]

#proof[把间距按 $1/(j+1)$ 缩放再作部分和，所得线性变换的行列式为 $(n!)^(-1)$；指数分布的尺度不变性说明缩放后的间距仍独立同分布于 $op("Exp")(r)$。]

由此可得降序次序统计量的线性组合的期望、方差与 Chebyshev 型集中界。特别地，$L$ 个独立 $op("Exp")(r)$ 变量的最大值的密度为 $ L r e^(- r x) (1 - e^(- r x))^(L - 1) $，其矩母函数在 $t < r$ 时等于 $ L! / product_(l = 1)^L (l - t/r) $，而 $t >= r$ 时指数矩不可积。两个独立的指数时钟竞争时，先响者由 $P(X < Y) = r_0 / (r_0 + r_1)$ 给出。

#proposition[独立指数和的分布函数][设 $M > 0$，$c_0, dots, c_(M-1) > 0$，$X_i$ 相互独立且 $X_i tilde.eq op("Exp")(c_i^(-1))$。则对 $y >= 0$，
$ P(sum_(i < M) X_i <= y) = frac(y^M, (product_(i < M) c_i) M!) "Phi"_2^((M))(1, dots, 1; M + 1; - y / c) $，
其中 $"Phi"_2^((M))$ 为 Lauricella 型级数，并满足 $ abs("Phi"_2^((M))(1, dots, 1; M + 1; z) - 1) <= e^(sum_i abs(z_i)) - 1 $。]

#proof[对卷积个数归纳，卷积积分由单项式区间积分 $ integral_0^y frac((y - z)^A, A!) frac(z^B, B!) dif z = frac(y^(A + B + 1), (A + B + 1)!) $ 展开，余项估计由级数的绝对收敛性给出。]

在伽马一侧，两个独立伽马变量之和的密度由 Kummer 函数给出，率偏移为零时退化为同率伽马分布；多维相关伽马分布与相关的 Nakagami 分布可由一个潜在伽马变量作条件混合得到。

#theorem[单变量阶乘猜想][设 $p in bb(C)[X]$。若对每个整数 $m >= 1$，$p^m$ 的阶乘矩泛函——它把 $sum_k c_k X^k$ 送到 $sum_k c_k k!$——都等于零，则 $p = 0$。]

#proof[由半直线 Laplace 公式，$p^m$ 的阶乘矩等于 $ integral_0^infinity p(t)^m e^(- t) dif t $，即 $p$ 在 $op("Exp")(1)$ 下的 $m$ 阶矩；再对 $p$ 的值域上的复测度应用矩的唯一性，即得 $p$ 恒为零。]

条件 $m >= 1$ 不可减弱：$X - 1$ 的一阶阶乘矩为零，而 $(X - 1)^2$ 的阶乘矩为 $1$。

#remark[指数分布的稳定性][对几乎处处非负的随机变量 $X$ 与 $0 < rho < 1$，缩放后的 $rho X$ 与 $op("Exp")(1)$ 的 Kolmogorov–Smirnov 距离不超过 $1 - rho$；若 $X$、$Y$ 独立、几乎处处非负且 $Y$ 可积，则 $X + Y$ 与 $op("Exp")(1)$ 的距离不超过 $bb(E)[Y]$。一般地，任意两个非负随机变量的 Laplace 变换之差被它们的 Kolmogorov–Smirnov 距离控制。]

#theorem[Cramér 分解定理][设 $mu_1$、$mu_2$ 是 $bb(R)$ 上的 Borel 概率测度。若卷积 $mu_1 * mu_2$ 为高斯测度，则 $mu_1$、$mu_2$ 均为高斯测度；有限维实内积空间上的 Borel 概率测度也满足同一结论。]

#proof[特征函数把卷积化为乘积，取对数后比较二阶导数所给出的正定二次型，可推出两个因子各自为高斯型。]

高斯假设不可换成别的稳定律：参数为 $1$ 与 $2$ 的两个 Poisson 测度的卷积仍是 Poisson 测度，而两者都不是高斯。

在计数分布一侧，$bb(N)$ 上具有有限二阶矩的概率测度所能实现的均值—方差对，恰好是满足 $mu >= 0$、$mu = 0$ 时 $sigma^2 = 0$ 且 $sigma^2 >= (mu - floor(mu))(1 - mu + floor(mu))$ 的那些对，并且每个可行的对都可由四类分布显式构造。$bb(N)$ 上概率测度的弱收敛等价于全变差收敛、单点质量收敛与上尾概率收敛，概率母函数在 $(0, 1)$ 内某点邻域上的逐点收敛即已足够。Dirichlet 分布的坐标对数矩由 digamma 函数给出，其微分熵有 Gamma 函数闭式；椭球对称分布的一维投影则是球对称分布的尺度变换。

== 伽马分布族与高斯分布族的精细结构

形状–尺度伽马分布是本节的基础对象。设 $a>0$、$r>0$，记 $"Gamma"(a, r)$ 为 $(0, infinity)$ 上密度为 $frac(r^a, Gamma(a)) x^(a-1) e^(-r x)$ 的概率测度；形状–尺度参数 $(k, theta)$ 对应 $a=k$、$r=theta^(-1)$，指数分布是 $a=1$ 的特例。伽马密度的尾部比任何多项式衰减都快，而峰值附近的集中程度由形状参数控制。

#definition[指数幂矩][设 $a>0$、$r>0$。对实数 $q$、$tau$，函数 $x |-> x^q e^(-tau x)$ 关于 $"Gamma"(a, r)$ 可积，当且仅当 $-a<q$ 且 $-r<tau$；此时
$ integral x^q e^(-tau x) dif "Gamma"(a, r) = frac(r^a Gamma(a+q), Gamma(a) (r+tau)^(a+q)). $]

#proof[可积性由被积函数在 $0$ 与 $infinity$ 两端的渐近行为决定，边界 $q=-a$ 与 $tau=-r$ 处积分发散；公式由代换 $x |-> (r+tau) x$ 与伽马函数的定义得到。]

对数矩同样有封闭形式。若 $psi$ 为 digamma 函数，则 $integral (log x)^2 dif "Gamma"(a, r) = (psi(a) - log r)^2 + psi^((1))(a)$，因而 $log X$ 的方差恰为 $psi^((1))(a)$；结合形状平移 $a |-> a+k$ 的倾斜恒等式，可得中心化 Fisher 得分的协方差。

#proposition[对数矩与得分协方差][设 $a>0$、$r>0$。则
$ integral (x - a/r) (log x - psi(a) + log r) dif "Gamma"(a, r) = 1/r. $]

独立伽马随机变量的和仍留在同一族内：有限或可数个独立伽马分布的卷积仍是伽马卷积，其拉普拉斯变换为各因子的乘积，正阶累积量逐项相加。按恒等函数作尺寸偏置时，$"Gamma"(a, r)$ 变为 $"Gamma"(a, r) * "Gamma"(1, r)$；而以伽马先验与指数似然作共轭更新时，后验只是把参数换成 $(a+1, r+t)$，预测分布是广义 Pareto 分布。实际计算中常以两矩匹配代替精确卷积：取形状 $mu^2/sigma^2$、尺度 $sigma^2/mu$，所得伽马分布的均值与方差恰为 $mu$ 与 $sigma^2$。

#lemma[尾部衰减与区间反集中][设 $a>0$、$r>0$。则对任意 $c>0$ 存在 $C>0$，使 $R>=1$ 时 $"Gamma"(a, r)({x | R < abs(x)}) <= C R^(-c)$；又存在 $C'>0$，使任意 $0<=u<=v$ 都有 $"Gamma"(a, r)([u, v]) <= C' (v-u)^(min(1, a))$。]

#proof[上尾的 Chernoff 界给出指数衰减，因而弱化为任意多项式阶；区间界由密度在 $0$ 附近的奇性与在正半轴上的有界性分别估计，指数 $min(1, a)$ 是尖锐的。]

两个独立标准伽马变量 $X$、$Y$（形状分别为 $a$、$b$）之积的密度可由修正 Bessel 函数写出：在 $x>0$ 处为
$ frac(2 x^((a+b)/2 - 1) "K"_(a-b)(2 sqrt(x)), Gamma(a) Gamma(b)), $
实幂 $x^q$ 可积当且仅当 $q > -min(a, b)$；当 $a -> infinity$ 时，$a X Y$ 的分布函数趋于 $"Gamma"(b, 1)$ 的分布函数。同一类的 Gamma–Gamma 分布（两个单位均值伽马变量之积）则由 Mellin 变换给出全部矩。

转向高斯分布。设 $mu in bb(R)^d$，$S$ 为半正定矩阵，记 $"N"(mu, S)$ 为相应的多元高斯测度，$phi_(mu, S)$ 为其密度。独立高斯向量之和的均值与协方差分别相加，可数乘积的等价性则由方差序列的平方可和性决定。中心高斯测度几乎必然落在 $S$ 的值域上，其期望泛函在正半定锥上对连续且多项式有界的函数连续。二次型 $chevron.l x, Theta x chevron.r$ 在 $"N"(0, S)$ 下的分布是按 $sqrt(S) Theta sqrt(S)$ 的特征值加权的卡方分布，其 $n$ 阶累积量为 $2^(n-1) (n-1)! op("tr")((Theta S)^n)$。对正定协方差，密度在整个空间上全局 Lipschitz。

#theorem[高斯似然比的有界性][设 $S$、$hat(S)$ 正定。密度之比 $L(delta) = frac(phi_(mu, S)(delta), phi_(hat(mu), hat(S))(delta))$ 在 $bb(R)^d$ 上有上界，当且仅当 $S^(-1) - hat(S)^(-1)$ 半正定；当该差正定时，最大值在
$ delta_0 = (S^(-1) - hat(S)^(-1))^(-1) (S^(-1) mu - hat(S)^(-1) hat(mu)) $
处唯一取得，均值相同的情形下其值为 $sqrt(frac(op("det") hat(S), op("det") S))$。]

#proof[两个非退化高斯密度互相绝对连续；平方配方把 $log L$ 写成常数项减去一个以 $S^(-1) - hat(S)^(-1)$ 为矩阵的二次型，故其上界恰由该矩阵的半正定性决定，正定情形下最大值在配方中心处取得。]

联合高斯变量的条件结构同样是线性的：即使预测变量的协方差矩阵奇异，正规方程也有解，回归残差与预测向量独立，条件期望等于线性预测，条件方差等于残差的无条件方差。标准高斯测度下，两个单位向量的符号相关为 $frac(2, pi) op("arcsin") chevron.l x, x' chevron.r$，由此得到 Grothendieck 恒等式。Stein 型恒等式给出例如
$ integral U V cos Z dif P = ("Cov"(U, V) - "Cov"(U, Z) "Cov"(V, Z)) e^(-"Var"(Z)/2). $
标准高斯的逆 Mills 比 $lambda(z) = phi(z)/(1-Phi(z))$ 满足 $lambda'(z) = lambda(z)(lambda(z) - z)$，并给出截断正态的条件期望 $mu + sigma lambda((c-mu)/sigma)$。

#theorem[Kakutani 二分法与 Feldman–Hájek 定理][设 $lambda_n>0$。可数乘积测度 $product_n "N"(0, lambda_n)$ 与标准高斯乘积测度等价，当且仅当 $sum_n (lambda_n - 1)^2 < infinity$；否则二者互相奇异。更一般地，可分实 Hilbert 空间上两个协方差算子单射的中心高斯测度要么等价、要么互相奇异；在共同的正交基下对角化后，其判据化为上述平方可和条件。]

#proof[一元情形的 Hellinger 亲和度有显式表达式并可按 $1 - O((lambda-1)^2)$ 估计，乘积测度的等价性由亲和度乘积的收敛与否决定；一般情形经协方差算子的谱分解化为一元乘积。]

#remark[其他分布族][同一框架还处理了：单位球面上的 Fisher–Bingham 分布，其归一化常数在矩阵参数平移 $A |-> A + c I$ 下按 $e^(-c)$ 缩放而分布本身不变；四参数 Beta 分布，其偏度与超额峰度可反解出形状参数与支撑端点；形状–尺度 Fréchet 分布，在四次幂律尾下有双侧界 $frac(c, 2) t^(-4) <= mu({x | t <= abs(x)}) <= 2 c t^(-4)$ 与截断高阶矩的对数界；广义 beta-prime 分布，其实幂矩可积当且仅当 $-alpha p < r < beta p$；以及广义伽马卷积类，即有限伽马卷积的弱闭包，其成员由拉普拉斯指数的 Thorin–Bernstein 性质刻画。]

== 高斯展开、有限总体抽样与矩阵指数分布

设 $gamma$ 为标准正态测度，$H_d$ 为概率论 Hermite 多项式，$h_d = H_d slash sqrt(d!)$。这族多项式在 $L^2(gamma)$ 中标准正交，满足奇偶性 $h_d(-x) = (-1)^d h_d(x)$ 以及平移指数生成恒等式
$ integral h_d(x) e^(t x - t^2 slash 2) dif gamma(x) = t^d slash sqrt(d!) $。

#definition[高斯 Hermite 系数][对 $f in L^2(gamma)$ 与 $k in bb(N)$，令
$ c_k(f) = integral f(x) H_k(x) dif gamma(x) $。]

#theorem[Hermite 展开的范数与协方差][对每个 $q > 1$，
$ liminf_(d -> infinity) norm(h_d)_(L^q(gamma))^(1 slash d) >= sqrt(q - 1) $；
若 $norm(h_d)_(L^q(gamma)) <= (q - 1)^(d slash 2)$ 最终成立（例如 $q >= 2$ 时由高斯超压缩性给出），则该下极限是极限并等于 $sqrt(q - 1)$。此外有 Parseval 恒等式
$ sum_(k = 0)^infinity c_k(f)^2 slash k! = integral f(x)^2 dif gamma(x) $，
并且对相关系数为 $rho$ 的标准二元高斯对 $(U, Y)$，
$ "Cov"(f(U), g(Y)) = sum_(k = 1)^infinity rho^k c_k(f) c_k(g) slash k! $。]

#proof[用 Hölder 不等式把 $h_d$ 与指数倾斜 $e^(t x - t^2 slash 2)$ 配对，取 $t = sqrt((q - 1) d)$ 并代入初等 Stirling 上界 $d! <= e d (d slash e)^d$，得到 $norm(h_d)_(L^q(gamma)) >= (q - 1)^(d slash 2) slash sqrt(e d)$，开 $d$ 次方即得所求下界。协方差展开由二元高斯的生成函数逐项积分得到。]

由此得到 Gebelein 不等式 $abs("Cov"(f(U), g(Y))) <= abs(rho) norm(f)_(L^2(gamma)) norm(g)_(L^2(gamma))$；若 $f$ 或 $g$ 为偶函数，则界改进为 $rho^2$ 倍，并由 $x^2 - 1$ 取等。区间示性函数的系数有闭式
$ c_(k+1)(1_([a, b])) = H_k(a) phi(a) - H_k(b) phi(b) $。

设 $H$ 为可分完备实 Hilbert 空间。

#theorem[Hilbert 空间上的高斯测度][若 $mu$ 是 $H$ 上具有有限二阶矩的 Borel 测度，则其中心化协方差双线性型由一个有界自伴正算子 $C_mu$ 表示，$C_mu$ 属于迹类且
$ op("tr")(C_mu) = integral norm(z - m)^2 dif mu(z) $，其中 $m$ 为 $mu$ 的均值。反之，给定 $m in H$ 与正迹类算子 $C$，存在唯一的高斯 Borel 概率测度以 $m$ 为均值、以 $C$ 为中心化协方差算子；当 $C$ 单射时，该测度的拓扑支撑是整个 $H$。]

#proof[迹类性由 Bessel 型的核范数界得到；存在唯一性由特征函数 $hat(mu)(t) = exp(i lr(chevron.l t, m chevron.r) - lr(chevron.l C_mu t, t chevron.r) slash 2)$ 决定。]

协方差算子的特征向量给出 Karhunen–Loève 展开，其部分和在均方意义下收敛；对应于正交特征向量的中心化投影相互独立。

#theorem[超几何分布的反集中与二项逼近][从含 $K$ 个标记个体的 $N$ 个个体中不放回抽取 $n$ 个，所得超几何律的点质量在众数 $floor(((K + 1)(n + 1)) slash (N + 2))$ 处最大；在平衡范围 $N slash 4 <= n <= 3 N slash 4$、$sqrt(N) <= K <= N slash 2$ 内，每个单点的质量不超过 $40 slash N^(1 slash 4)$。记 $p = K slash N$，则超几何计数与二项计数的全变差距离为 $(n - 1) slash (N - 1)$ 量级，并且两者的中心化计数都是方差代理为 $n slash 4$ 的次高斯变量：
$ P(abs(X - n p) >= n eta) <= 2 e^(-2 n eta^2) $。]

#proof[单峰性来自相邻点质量之比的单调性，反集中界由众数处的初等估计给出；全变差界用交换性论证，Hoeffding 界由矩母函数的比较推出。]

联合下降阶乘矩由 Vandermonde 卷积给出闭式 $bb(E)[(X)_a (n - X)_b] = frac((K)_a (N - K)_b (n)_(a + b), (N)_(a + b))$。对含 $m$ 个球、$k$ 种颜色的罐子，不放回与有放回抽取 $r$ 次所得分布律之间的全变差距离不超过 $(k - 1) r slash m$。

#definition[矩阵指数表示][设 $alpha, t in bb(R)^n$，$T$ 为 $n$ 阶实矩阵。若 $T$ 的特征值实部皆为负，函数 $x |-> alpha^T e^(x T) t$ 在 $(0, infinity)$ 上非负且积分为 $1$，则称 $(alpha, T, t)$ 为一个矩阵指数表示，其密度在 $x > 0$ 处取 $alpha^T e^(x T) t$，在 $x <= 0$ 处取 $0$。]

#theorem[矩阵指数分布的最小阶][矩阵指数表示的 Laplace 变换是有理函数
$ integral_0^infinity e^(-theta x) alpha^T e^(x T) t dif x = alpha^T (theta I - T)^(-1) t = P(theta) slash Q(theta) $，
其中 $Q(theta) = op("det")(theta I - T)$；若 $P$ 与 $Q$ 互素，则最小表示阶至少为 $op("deg") Q$。对阻尼振荡密度
$ e^(-x) (c_0 + sum_(l = 1)^L (c_l cos(l omega x) + d_l sin(l omega x))) $，
当 $omega > 0$、$c_0 != 0$ 且各 $(c_l, d_l) != (0, 0)$ 时，其最小表示阶恰为 $2 L + 1$。]

#proof[有理性由预解式恒等式与伴随矩阵公式给出；下界来自既约分母必须整除任何表示的特征多项式；阻尼振荡情形中极点的个数为 $2 L + 1$，从而达到该下界。]

相型分布是出口向量取 $-T bold(1)$ 的特例，并被矩阵指数分布严格包含：密度 $frac(5, 3) e^(-x) cos^2 x$ 是 3 阶矩阵指数分布，却不是任何相型分布。此外形状为 $alpha$ 的 Gamma 分布的平方变异系数等于 $1 slash alpha$。

三参数广义逆高斯分布的密度与 $x^(q - 1) e^(-(a x + b slash x) slash 2)$ 成比例，归一化常数为 $2 (b slash a)^(q slash 2) K_q(sqrt(a b))$。当 $a, b > 0$ 时任意实幂都可积，且
$ bb(E)[X^s] = (b slash a)^(s slash 2) K_(q + s)(sqrt(a b)) slash K_q(sqrt(a b)) $；
取倒数把参数 $(q, a, b)$ 变为 $(-q, b, a)$。其密度在 $frac(q - 1 + sqrt((q - 1)^2 + a b), a)$ 处取得唯一严格极大值。当 $q > 0$ 且 $b -> 0^+$ 时，该族弱收敛到形状为 $q$、速率为 $a slash 2$ 的 Gamma 分布。矩阵变体在正定锥上以行列式幂代替幂函数，并满足同样的求逆对偶。

在对称群上，Kendall $tau$ 距离即逆序数。以 $e^(-theta d_tau(sigma, pi_0))$ 为权重的 Mallows 分布的配分函数有乘积分解
$ psi_J(theta) = product_(j = 1)^J sum_(k = 0)^(j - 1) e^(-k theta) $，
由此得到平均距离的闭式；独立同分布样本的平均距离满足中心极限定理
$ sqrt(n slash v_J(theta)) (bar(D)_n - kappa_J(theta)) arrow.r cal(N)(0, 1) $。

其余分布族的主要结果如下。Hoyt 分布是两个独立中心高斯变量的欧氏模长，其四阶矩为 $2 + cos^2(2 phi)$，在 $phi = pi slash 4$ 时退化为 Rayleigh 分布。Kou 双指数分布是上下两个指数律的混合，均值为 $u slash eta_1 - (1 - u) slash eta_2$。Kummer–Beta 分布在变换 $x |-> 1 - x$ 下交换形状参数并反转倾斜。对数卡方分布是卡方律取对数后的像，矩母函数为 $2^t Gamma(nu slash 2 + t) slash Gamma(nu slash 2)$。广义 Marcum $Q$ 函数有 Bessel 积分表示与小参数渐近。逆 Wishart 分布的迹矩与二阶矩分别在 $p + 1 < nu$ 与 $p + 3 < nu$ 时可积，且阈值精确。Johnson $S_B$ 分布在上界趋于无穷时弱收敛到平移对数正态分布。

== 若干分布族的结构、混合表示与极限

设 $iota$ 为有限指标集。相型分布由初始概率向量 $alpha$ 与暂态的 Metzler 次强度矩阵 $M$ 决定，其生存函数为 $lr(chevron.l alpha, exp(y M) 1 chevron.r)$。这一族对有限凸混合封闭，单相情形退化为指数分布，二相 Erlang 分布的均值为 $2 / theta$。与之平行的离散结构是计数分布的递推类。

#definition[Sundt–Jewell 类与复合计数律][
  设 $mu$ 为 $bb(N)$ 上的测度，$a, b in bb(R)$。称 $mu$ 属于 $(a, b, 0)$ 类，若对每个 $k in bb(N)$ 都有
  $ (k + 1) mu(\{k + 1\}) = (a (k + 1) + b) mu(\{k\}) $。
  给定 $bb(N)$ 上的跳跃律 $xi$，以 $mu$ 为主分布的复合计数律定义为 $nu = sum_(n >= 0) mu(\{n\}) xi^n$，其中 $xi^n$ 表示 $n$ 次卷积幂。
]

#theorem[Sundt–Jewell 分类与 Panjer 递推][
  $bb(N)$ 上的概率测度属于某个 $(a, b, 0)$ 类，当且仅当它是零点处的点质量、正速率的泊松律、非退化的二项律或负二项律。进一步，若 $a xi(\{0\}) < 1$，则复合计数律的点质量满足
  $ nu(\{m\}) = frac(1, 1 - a xi(\{0\})) sum_(j = 1)^m lr((a + frac(b j, m))) xi(\{j\}) nu(\{m - j\})，quad m >= 1 $。
]

#proof[
  单点质量由递推逐项确定，$a + b$ 的符号给出四种情形；卷积幂的对称恒等式对 $m$ 归纳即得递推式。
]

多项试验的占用问题可以精确求解。设 $K$ 个被区分的格各自具有概率 $q$，$T$ 次独立试验占满全部 $K$ 个格的概率由容斥给出。

#proposition[占用概率的单调性与指数上界][
  在 $0 <= q <= 1$、$K q <= 1$ 的范围内，
  $ P(K, q, T) = sum_(j = 0)^K (-1)^j binom(K, j) (1 - j q)^T $
  非负，关于试验次数 $T$ 单调不减，关于格数 $K$ 单调不增，并满足一个不含积分的尖锐指数上界。超出该范围时，单调性与上界都可能失效。
]

这类计算还有多种分解方式：$N$ 个类别的多项分布可由逐坐标的二项抽样实现，也可先抽粗粒度的分组计数再独立抽各组内的纤维计数，两种方式给出同一分布；把试验拆成两个独立块，次可加观测量的期望不超过两块期望之和，对 $K$ 重拆分并乘以 $1 / K$ 即得子抽样上界。

若干偏态分布族由 Gamma 尺度混合统一起来。形状为 $m$、逆尺度向量为 $h$ 的多元 Pareto II 分布可表为 $Z_i = E_i / (h_i G)$，其中 $E_i$ 为独立的标准指数变量，$G$ 为与之独立的形状 $m$ 的 Gamma 变量。其联合生存函数为 $lr((1 + sum_i h_i z_i))^(-m)$，边缘与子向量仍属同一族，加权和 $sum_i h_i Z_i$ 服从 beta 素分布；当 $m > 2$ 时不同坐标的相关系数恒为 $1 / m$。多元非对称 Laplace 分布是 Gamma–高斯混合 $W mu + sqrt(W) Z$，其均值 $lambda mu$ 与协方差 $lambda (S + mu mu^T)$ 有显式表达，并对线性变换等变。

多元 Cauchy 分布是多元 $t$ 分布取自由度 $1$ 的特例，尺度矩阵正定时具有 Lebesgue 密度，特征函数为 $exp(i chevron.l theta, m chevron.r - sqrt((chevron.l theta, S theta chevron.r)))$；尺度成比例的两个多元 Cauchy 律的卷积仍是多元 Cauchy 律，位置相加、尺度按 $c_1 + c_2$ 相加。独立 Weibull 乘积分布的坐标 $q$ 次幂矩为 $lambda_j^q Gamma(1 + q / k_j)$，固定形状时构成典则指数族。卷积双曲正割分布生成的自然指数族在形状 $n > 0$ 时均值为 $n mu$、方差为 $n (mu^2 + 1)$。Mittag–Leffler 等待时间分布的 Laplace 变换在整个半轴上等于 $xi_0 / (xi_0 + s^alpha)$，$alpha = 1$ 时退化为指数分布。一维自然指数族关于自然参数具有单调似然比，由此得到随机占优；共轭先验的更新把 $(a, b)$ 变为 $(a + sum_i T(x_i), b + n)$。

高斯向量的平方范数把复高斯与非中心卡方分布联系起来：各向同性的适当复高斯向量的平方范数是 Gamma 律，一般情形则是缩放的非中心卡方律，偶数自由度的分布函数由广义 Marcum $Q$ 函数给出。

#theorem[非中心卡方分布的中心极限定理][
  设 $k_n >= 0$ 且 $k_n + 2 l_n -> infinity$，$X_n$ 服从自由度 $k_n$、非中心参数 $l_n$ 的非中心卡方分布。则
  $ (X_n - (k_n + l_n)) / sqrt(2 (k_n + 2 l_n)) $
  依分布收敛于标准正态分布；固定 $k$ 时，该收敛在 Kolmogorov–Smirnov 距离下也成立。
]

#proof[
  三阶中心矩为 $8 (k + 3 l)$，故偏度趋于 $0$；标准化后的矩母函数逐点收敛到 $exp(t^2 / 2)$，并有定量的累积量余项估计，由此得到弱收敛与分布函数的一致逼近。
]

次序统计量的期望可由 Beta 分布与分位数函数表示：$n$ 个独立同分布样本的第 $h$ 降序统计量的律，是 $"Beta"(h + 1, n - h)$ 经 $u |-> F^(-1)(1 - u)$ 的推前。若 $h_n / n -> x$ 且底层分布有一阶矩，则归一化的尾平均趋于 $integral_x^1 F^(-1)(1 - u) dif u$；连续性与可积性假设均不可去掉。

在可分核空间上，特征泛函 $phi |-> exp(- q_0(phi)^2 / 2)$ 对每个连续 Hilbert 半范数 $q_0$ 唯一确定强对偶上的一个中心化高斯测度。

多元 $alpha$-稳定分布由单位球面上的谱测度 $Gamma$ 参数化，对称时其特征指数为 $-integral |chevron.l u, s chevron.r|^alpha dif Gamma(s)$；独立和的谱测度相加，$n$ 个独立同分布变量之和与 $n^(1 / alpha) X$ 同分布。

阶乘矩收敛到 $y^r$ 的非负整值随机变量依分布并依全变差收敛到泊松律。若两个非负律的分布函数在原点附近分别等价于 $c_1 x^alpha$ 与 $c_2 x^beta$，则其卷积的分布函数等价于 $c_1 c_2 frac(Gamma(alpha + 1) Gamma(beta + 1), Gamma(alpha + beta + 1)) x^(alpha + beta)$。泊松–二项分布的点质量由初等对称多项式给出；$k$ 阶泊松分布的质量函数为 $e^(-k r) P_(k, n)(r)$。无放回的枢轴抽样给出固定大小的子集，其一阶包含概率恰为给定值，二阶联合包含概率不超过相应乘积，且线性统计量的方差不超过 $sum_i pi_i a_i^2 - r^(-1) lr((sum_i pi_i a_i))^2$。

== 球面对称分布的径向律与高斯矩演算

设 $E$ 为 $d$ 维实内积空间，$S$ 为其单位球面，$nu$ 为 $S$ 上的均匀概率测度。$nu$ 的各阶矩都是显式的：二阶矩给出 $integral_S u_i u_j dif nu(u) = delta_(i j) / d$，而四阶矩由指标的两两配对完全决定。

#theorem[球面四阶矩][对任意指标 $i, j, k, l$，
$ integral_S u_i u_j u_k u_l dif nu(u) = (delta_(i j) delta_(k l) + delta_(i k) delta_(j l) + delta_(i l) delta_(j k)) / (d (d + 2)) $。
特别地，$ integral_S chevron.l u, M u chevron.r dif nu(u) = op("tr")(M) / d $，而矩阵值恒等式 $ integral_S chevron.l u, M u chevron.r u u^"T" dif nu(u) = (M + M^"T" + op("tr")(M) 1) / (d (d + 2)) $ 只通过对称化与迹出现。]

#proof[把 $S$ 上的积分换成球极坐标下高斯测度的积分，再用高斯坐标的独立性与 Wick 配对；子空间上的相应公式由正交投影化归到全空间。]

标准高斯测度 $gamma_d$ 可按半径与方向分解。

#theorem[高斯测度的球极分解][在 $E$ 上，标准高斯向量可写成 $X = R v$，其中方向 $v$ 服从 $nu$，半径 $R$ 服从自由度为 $d$ 的卡方律，二者独立；即
$ integral_E f(x) dif gamma_d(x) = integral_S integral_0^infinity f(r v) chi_d(r) dif r dif nu(v) $。
协方差为 $L L^"T"$ 的多元高斯律是 $gamma_d$ 在仿射映射 $z mapsto mu + L z$ 下的推前，因而同样具有球极坐标下的积分公式与事件概率公式。]

半径的分布在低维时就是熟知的 Rayleigh 律与 Rice 律。

#definition[Rayleigh 分布与 Rice 分布][设 $sigma > 0$。Rayleigh 分布是 $(0, infinity)$ 上密度为 $f_sigma(x) = (x / sigma^2) exp(-x^2 / (2 sigma^2))$ 的概率测度。Rice 分布另有非中心参数 $nu >= 0$，其密度为 $ (x / sigma^2) exp(-(x^2 + nu^2) / (2 sigma^2)) I_0 (x nu / sigma^2) $，其中 $I_0$ 是零阶修正 Bessel 函数。]

Rayleigh 分布就是自由度为 $2$ 的卡方律，也是形状参数为 $2$ 的 Weibull 律；当 $nu = 0$ 时 Rice 分布退化为 Rayleigh 分布，一般情形下它是自由度为 $2$ 的非中心卡方律。Rayleigh 分布的众数在 $sigma$ 处严格唯一，均值为 $sigma sqrt(pi / 2)$，方差为 $(2 - pi / 2) sigma^2$；实幂 $x^q$ 可积当且仅当 $q > -2$。Rice 分布的二阶矩为 $nu^2 + 2 sigma^2$，均值至少为 $nu$，且 $integral (x - nu)^2 dif mu <= 2 sigma^2$；其均值与方差由半阶 Laguerre 函数 $L_(1/2)(-nu^2 / (2 sigma^2))$ 显式给出。

三维球面上的随机游走给出另一类球面对称律。

#theorem[球面随机游走的径向密度][设 $X_1, dots, X_n$ 独立且均匀分布于 $bb(R)^3$ 的单位球面，$S_n = sum_i X_i$。当 $n >= 3$ 时，$S_n$ 关于三维勒贝格测度绝对连续，其径向密度 $g_n$ 为偶函数，整体连续，在 $abs(r) >= n$ 处为零，在 $0 <= abs(r) < n$ 上严格为正；$S_n$ 的特征函数为 $"sinc"(norm(t))^n$。]

#proof[对一步的球面积分作 Fourier 反演，得到特征函数为 $n$ 次幂；密度由反演积分给出，分段多项式表达式与振荡积分表达式逐点相同。]

$n = 2$ 时密度为 $(8 pi norm(z))^(-1)$，支集为半径 $2$ 的开球；$n >= 3$ 时拓扑支集恰为半径 $n$ 的闭球，向量求和映射在非共线的点处是浸没。给定和 $y$ 的条件分布可取成 $O(3)$ 等变、随 $y$ 弱连续的概率测度族，从而给出乘积球面测度沿求和映射的连续 Tjur 分解。

复高斯向量的四阶矩具有同样干净的配对结构。

#proposition[真复高斯的四阶矩][设 $z$ 为标准真复高斯向量，$u^"H"$ 表示共轭转置。则
$ bb(E)[abs(u^"H" z)^2 abs(v^"H" z)^2] = norm(u)^2 norm(v)^2 + abs(u^"H" v)^2 $，
更一般的四因子半双线性 Wick 恒等式以及带平移、正交切片分解的变体由同一递推得到。]

#proof[利用单位模旋转的反不变性消去含奇数个共轭因子的项，再把余下的项按配对方式求和。]

高斯二次型的分布则由伽马混合级数显式给出。

#theorem[Ruben 级数][设 $Y_i$ 独立且服从标准正态分布，$Q = sum_i lambda_i (Y_i + eta_i)^2$，$beta > 0$ 且 $abs(1 - beta / lambda_i) < 1$。则 $Q$ 具有勒贝格密度 $sum_(k >= 0) a_k g_k$，其中 $g_k$ 是形状为 $n / 2 + k$、率为 $1 / (2 beta)$ 的伽马密度，系数 $a_k$ 由 $a_0 = exp(-sum_i eta_i^2 / 2) product_i sqrt(beta / lambda_i)$ 及卷积型递推确定；该级数绝对收敛、逐点非负，且 $sum_k a_k = 1$。]

其余各族的结论可归为几条统一的现象。密度收敛方面，Scheffé 引理说：非负可积密度几乎处处收敛且积分收敛时，$L^1$ 差趋于零，相应的概率测度弱收敛。把它用于均值 $-lambda t$、方差 $t + c$ 的正态在区间上截断的密度，即得它按 $L^1$ 收敛于截断指数密度，乘积情形逐坐标成立。同类的截断律还有对称区间截断的 Laplace 分布，其密度是截断的 Laplace 密度除以 $1 - exp(-s / b)$，均值为 $mu$，二阶中心矩严格小于 $2 b^2$；以及条件于欧氏球的截断高斯坐标边缘及其尺度混合，其分位数随混合权重单调。

矩与变换方面：两个独立 $U(0, 1)$ 变量之差有帐篷密度 $max(1 - abs(z), 0)$，绝对间距有密度 $2 (1 - r)$，其均值为 $1 / 3$、方差为 $1 / 18$；半圆律的偶数阶矩是 Catalan 数、奇数阶矩为零，矩收敛加上紧支集即推出弱收敛；以计数 $k$ 加权的尺寸偏倚把 Poisson 律变成其后继律，并满足复合 Poisson 的 Mecke 分解；Steinhaus 随机乘法函数满足特征正交性，其 $2 k$ 阶矩等于指标乘积相等的 $k$ 元组对的数目。

绝对连续性与构造方面：多元 $alpha$-稳定律集中在谱测度支撑所张成的子空间上，谱 Gram 行列式非零时它在该子空间上绝对连续；对几乎处处的 $c in (1 / 2, 1)$，对称 Bernoulli 卷积关于勒贝格测度绝对连续；统一偏正态密度在 Schur 补正定时严格为正，其尺度混合给出偏 $t$ 分布；白噪声是缓增分布空间上由 $L^2$ 因子分解得到的中心高斯测度，其特征泛函为 $exp(-A(s, s) / 2)$。此外，广义均匀比法给出由核函数与指数 $r$ 决定的区域、包围矩形以及到目标密度的推前，移位几何分布之和则满足指数型尾界。

== 均匀变量的模拟、变换与高阶矩

连续分布函数与均匀律由概率积分变换相联系。称概率测度 $P$ 下的实值随机变量 $X$ 具有连续分布函数，是指 $X$ 几乎处处可测且其分布律的分布函数连续；在概率测度下，这等价于 $X$ 的分布不含原子。此时 $F(X)$ 服从 $[0,1]$ 上的均匀分布。闭区间 $[a,b]$ 上的均匀律就是限制在该区间上的勒贝格测度，$a<b$ 时它无原子；非零仿射变换把均匀律映为另一区间上的均匀律，例如 $2X-1$ 把 $[0,1]$ 上的均匀律变为 $[-1,1]$ 上的均匀律。

#theorem[通用模拟][设 $alpha$ 为标准 Borel 空间，$mu$ 为其上的 Borel 概率测度。则存在 Borel 可测映射 $T : [0,1] -> alpha$，使标准均匀律沿 $T$ 的推前等于 $mu$。若 $Xi$ 为均匀分布的随机变量而 $Z$ 为任意随机元，则 $T(Xi)$ 服从 $mu$ 且仍与 $Z$ 独立。乘积空间上的概率测度可由同一个均匀变量经一对可测映射同时模拟。]
#proof[实直线情形取 $mu$ 的分位函数；一般情形借助标准 Borel 空间到实直线的可测嵌入化归到实直线。独立性由可测映射保持独立性得到。]

Deng 与 George 给出了保持独立性的显式变换。设 $U,V$ 独立且均匀分布于 $(0,1)$，并记 $lr(\{ t \})$ 为 $t$ 的小数部分，则 $min(U/V,(1-U)/(1-V))$ 与 $lr(\{ U+V \})$ 都服从均匀分布，并分别与 $V$ 独立；等价地，标准均匀律的乘积在 $(u,v) |-> (min(u/v,(1-u)/(1-v)),v)$ 与 $(u,v) |-> (lr(\{ u+v \}),v)$ 下不变。独立性假设不可去：取 $U=V$ 或 $U=1-V$ 时相应的两个变量不再独立。

球面上的均匀律在三维时投影为均匀律。

#proposition[阿基米德定理][设 $E$ 为三维实内积空间，$U$ 服从其单位球面上的均匀分布，$v$ 为单位向量，则 $chevron.l v, U chevron.r$ 服从 $[-1,1]$ 上的均匀分布。]
#proof[取正交基把 $v$ 化为坐标向量，在球面坐标下计算投影的分布函数。]

其矩阵形式断言：各行均为单位向量的矩阵作用于 $U$ 后，每个分量都服从 $[-1,1]$ 上的均匀分布。维数是本质的：二维时单位向量投影的四阶矩为 $3/8$，不同于均匀律的 $1/5$；一维时投影是 Rademacher 分布，在 $1$ 与 $-1$ 处各有质量 $1/2$。

#theorem[球面上的矩][设 $U$ 为 $d$ 维欧氏单位球面上的均匀随机向量。对多重指标 $k$，若某个 $k_i$ 为奇数，则 $E[product_i U_i^(k_i)] = 0$；否则该矩等于参数为 $lr((1/2, dots, 1/2))$ 的对称 Dirichlet 分布的 Gamma 比。特别地，
$ E[U_(i_1) U_(i_2) U_(i_3) U_(i_4)] = frac(delta_(i_1 i_2) delta_(i_3 i_4) + delta_(i_1 i_3) delta_(i_2 i_4) + delta_(i_1 i_4) delta_(i_2 i_3), d(d+2)) $
六阶矩由同类的配对张量给出；线性观测量 $chevron.l v, U chevron.r$ 的四阶与六阶矩则由同一配对与内积给出。]
#proof[各坐标的平方服从对称 Dirichlet 分布，矩由其积分算出；奇偶性来自关于相应坐标的对称性。]

高斯向量的偶数阶矩由二阶矩的配对决定。设 $g$ 为 $r$ 维标准实高斯向量，$L_j(g) = sum_a c_(j a) g_a$ 为复系数线性函数。

#theorem[复 Wick 公式][奇数个 $L_j$ 之积的期望为零。$2E$ 个之积的期望等于对所有二元配对划分的求和，每个配对 $lr(\{ i,j \})$ 贡献 $sum_a c_(i a) c_(j a)$；配对划分的个数为 $(2E-1)!!$。若两组系数各自自迷向，即同组任意两个系数向量的双线性配对均为零，则两组个数不等时乘积的期望为零，个数相等时化为一个永久式。]
#proof[对 $E$ 归纳，或把标准高斯测度写成各坐标乘积测度后逐坐标积分。]

#theorem[复对称高斯积分][设 $S$ 为 $d$ 阶复对称矩阵，其实部正定，$v$ 为复向量，则
$ (2 pi)^(-d/2) integral_(bb(R)^d) exp(-frac(1,2) x^top S x + v^top x) dif x = (det S)^(-1/2) exp(frac(1,2) v^top S^(-1) v) $
其中 $(det S)^(-1/2)$ 由左端的积分本身定义；正定实矩阵时它等于 $1/sqrt(det S)$，单位矩阵时等于 $1$。]
#proof[实合同对角化把 $S$ 化为 $upright("diag")(1 + upright(i) mu_a)$，于是积分分解为一维高斯积分之积。]

零和高斯分布是另一个显式族。设指标集含 $n$ 个元素，$sigma > 0$，协方差矩阵的对角元为 $sigma^2$，非对角元为 $-sigma^2/(n-1)$。当 $n>1$ 时该矩阵半正定，各坐标均服从 $cal(N)(0,sigma^2)$，而坐标之和几乎处处为零。任意 $q$ 个坐标之和是方差为 $q(1-(q-1)/(n-1))sigma^2$ 的中心高斯变量，故其绝对值的期望不超过 $sqrt(2/pi) sigma sqrt(q)$。正部之和的期望为 $n sigma/sqrt(2 pi)$，$ell^1$ 范数的期望为 $n sqrt(2/pi) sigma$；$sigma=0$ 时该分布退化为原点处的 Dirac 测度。

#definition[Versatile 分布][三参数 Versatile 分布的分布函数为 $F(x) = (1 + e^(-a(x-c)))^(-b)$，其中 $a,b>0$，$c in bb(R)$；其分位函数为 $Q(u) = c - frac(1,a) log(u^(-1/b) - 1)$，$u in (0,1)$。]

此时 $F$ 连续、严格递增且取值于 $(0,1)$，$Q$ 是它的严格递增逆函数，并与广义逆分布函数一致；位置与尺度由 $F_(a,b,c)(x) = F_(1,b,0)(a(x-c))$ 读出。Variance–Gamma 分布则是以 Gamma 分布混合正态律所得的均值–方差混合分布，其密度含修正 Bessel 函数 $K_(lambda - 1/2)$。当 $abs(beta) < alpha$ 且 $lambda > 0$ 时它是概率测度，特征函数为
$ hat(nu)(t) = e^(upright(i) mu t) lr((1 + frac(t^2 - 2 upright(i) beta t, alpha^2 - beta^2)))^(-lambda) $
矩母函数在 $(-(alpha+beta), alpha-beta)$ 上有限，均值为 $mu + 2 lambda beta/(alpha^2-beta^2)$，方差为 $2 lambda (alpha^2+beta^2)/(alpha^2-beta^2)^2$；对称情形的四阶中心矩为 $12 lambda(lambda+1)/alpha^4$，峰度为 $3(1+1/lambda)$，$lambda=1$ 时化为 Laplace 分布。

最后是两个精确的算法与依赖结构。Welford 递推用状态 $(n, overline(x), M_2)$ 逐个并入观测值：$n$ 加一，均值加上新值与旧均值之差除以新的 $n$，$M_2$ 加上该差与新值减新均值之积；Chan–Golub–LeVeque 合并把两个状态的均值按样本量加权，并在离差平方和上补上两个均值之差的修正项。对任意有限样本，所得 $M_2$ 恰好等于 $sum_i (x_i - overline(x))^2$，且先分别递推再合并与对拼接样本递推的结果相同。

设 $X_1, X_2, dots$ 独立且均匀分布于 $(0,1)$，相邻绝对间距 $R_k = abs(X_(k+1) - X_k)$。则 $E[R_k R_(k+1)] = 7/60$，协方差为 $1/180$，Pearson 相关系数为 $1/10$；不相邻的间距相互独立；$M$ 步间距之和的期望为 $M/3$。

== Bell 分布、二项尾部、二元正态与 Benford 律

Bell 数 $B_n$ 计数 $n$ 元集合的划分，并以 Dobiński 级数与泊松律相连。

#theorem[Dobiński 公式][对每个 $n in bb(N)$，
  $ e^(-1) sum_(k=0)^infinity k^n / k! = B_n $，
  且 $ sum_(n=0)^infinity B_n / n! x^n = exp(exp x - 1) $。
  特别地，速率为 $1$ 的泊松分布的 $n$ 阶原点矩恰为 $B_n$。]

#proof[将 $exp(exp x - 1)$ 按 $exp x - 1$ 展开并比较系数即得；矩的断言由泊松律矩母函数的展开得到。]

#definition[Bell 分布][设 $theta >= 0$。$bb(N)$ 上的 Bell 分布指由质量函数
  $ p_theta (z) = theta^z exp(1 - exp theta) B_z / z! quad (z in bb(N)) $
  所确定的概率测度 $mu_theta$；$theta = 0$ 时它退化为 $0$ 处的点质量。]

幂级数求和给出 $ sum_z mu_theta (lr(\{z\})) s^z = exp(exp(s theta) - exp theta) $，故其矩母函数为 $ exp(exp(theta e^t) - exp theta) $，所有指数矩有限，均值与方差分别为 $ theta e^theta $ 与 $ theta (1 + theta) e^theta $；$theta > 0$ 时分布严格过离散，离散指数为 $1 + theta$。该分布是强度为 $e^theta - 1$ 的复合泊松律，其跳分布为零截断泊松律，因而无限可分。均值函数 $theta mapsto theta e^theta$ 是 $bb(R)_(>=0)$ 上的严格递增双射，故参数由均值唯一确定。质量函数满足单调似然比：当 $theta_1 <= theta_2$、$z_1 <= z_2$ 时
$ p_(theta_1)(z_2) p_(theta_2)(z_1) <= p_(theta_1)(z_1) p_(theta_2)(z_2) $，
因此上尾概率以及递增可积函数的期望都随参数不减。它与泊松族只在退化情形相交；当 $theta -> 0$ 时它与同参数泊松律 $pi_theta$ 的总变差距离不超过 $2 theta^2$，相应地，$mu_(lambda / n)$ 的 $n$ 次卷积幂依总变差收敛到 $pi_lambda$。

二项分布的尾部有精确的非渐近估计。

#theorem[二项分布的尾部估计][记 $X_(n,p)$ 为参数为 $n$、$p$ 的二项随机变量。
  其一，若整数 $1 <= r < k$，则 $ bb(P)(X_(k, r/k) > r) >= (r/(r+1))^(r+1) >= 1/4 $，且把 $(k, r/k)$ 换成 $(k+1, r/(k+1))$ 时上尾概率不减。
  其二，若 $1/n <= p < 1$，则 $ bb(P)(X_(n,p) > n p) >= 1/4 $；对称地，$ bb(P)(X_(n,1/2) >= n/2) >= 1/2 $。
  其三，若 $p <= 1/2$ 且 $t >= 0$，则 $ bb(P)(X_(n,p) <= n p - t) <= exp(- t^2 / (2 n p (1 - p))) $。]

#proof[下界先在固定均值下比较相邻质量比并对试验次数归纳，再用 $(r/(r+1))^(r+1)$ 对 $r$ 的单调性取统一常数；上界由相对熵的二次下界与 Chernoff 方法得到。]

常数 $1/4$ 在 $n = 2$、$p = 1/2$ 处取到，而条件 $p < 1$ 不可省去。

设 $|rho| < 1$。标准二元正态分布的密度为
$ phi_2 (x, y; rho) = (2 pi sqrt(1 - rho^2))^(-1) exp(- (x^2 - 2 rho x y + y^2) / (2 (1 - rho^2))) $，
其分布函数 $Phi_2 (x, y; rho)$ 可写成迭代积分
$ Phi_2 (x, y; rho) = integral_(-infinity)^x phi(u) Phi((y - rho u) / sqrt(1 - rho^2)) dif u $，
其中 $phi$、$Phi$ 为一元标准正态的密度与分布函数。相关矩阵 $mat(delim: "(", 1, rho; rho, 1)$ 半正定当且仅当 $|rho| <= 1$。在退化端点有 $Phi_2 (x, y; 1) = Phi(min(x, y))$ 与 $Phi_2 (x, y; -1) = max(Phi(x) + Phi(y) - 1, 0)$，且 $rho$ 自区间内部趋于端点时分布函数趋于这两个值。

#theorem[Plackett 恒等式与 Sheppard 公式][对任意 $x, y in bb(R)$ 与 $|rho| < 1$，
  $ partial_rho Phi_2 (x, y; rho) = phi_2 (x, y; rho) $。
  因此 $rho mapsto Phi_2 (x, y; rho)$ 在 $(-1, 1)$ 上严格递增、在 $[-1, 1]$ 上连续，并取遍两个 Fréchet–Hoeffding 界之间的每个值。特别地，$ Phi_2 (0, 0; rho) = 1/4 + arcsin(rho) / (2 pi) $ 对一切 $|rho| <= 1$ 成立。]

#proof[对迭代积分表示关于 $rho$ 求导并整理即得 Plackett 恒等式；将它自 $rho = 0$ 积分到端点便得到象限概率公式。]

多元正态向量的两个方差为正的坐标经标准化后服从某个 $rho$ 的标准二元正态分布，故上述结论直接给出其上象限概率。

泊松律可由一阶差分算子唯一刻画。对速率 $r$ 与函数 $f : bb(N) -> bb(R)$，令
$ (cal(D)_r f)(k) = r f(k+1) - k f(k) $。

#theorem[Chen–Stein 刻画与 Poisson 逼近][概率测度 $mu$ 是速率为 $r$ 的泊松律，当且仅当恒等函数在 $mu$ 下可积且
  $ integral cal(D)_r f dif mu = 0 $
  对所有有界 $f$ 成立。对任意 $A subset bb(N)$，方程 $cal(D)_r g = 1_A - pi_r (A)$ 有显式解 $g_(r, A)$，且当 $r > 0$ 时
  $ abs(g_(r,A)(k+1) - g_(r,A)(k)) <= (1 - e^(-r)) / r <= min(1, r^(-1)) $，
  $ abs(g_(r,A)(k)) <= min(1, 4 / sqrt(r)) $。]

#proof[必要性来自泊松律的生成函数恒等式；充分性取点指示函数逐步定出各点质量。显式解由 Green 分解给出，其差分界由对角跳跃量随 $k$ 递减得到。]

把这些估计代入差分恒等式，即得泊松–二项分布 $mu_p$ 与速率为 $r = sum_i p_i$ 的泊松律之间的 Barbour–Eagleson 总变差上界，以及局部相依情形下的 Arratia–Goldstein–Gordon 界和 Le Cam 定理的 Barbour–Hall 改进。反向地，Barbour–Hall 下界断言
$ (1/32) min(1, r^(-1)) sum_i p_i^2 <= d_"TV" (mu_p, pi_r) $；
而 Barbour–Holst–Janson 定理给出方差严格小于均值的随机变量与泊松律之间带对数因子的非零下界。

#definition[Benford 测度][设 $b > 1$。正数 $x$ 的 $b$ 进制尾数 $S_b (x)$ 是使 $x = S_b (x) b^k$、$S_b (x) in [1, b)$ 成立的唯一数。Benford 测度 $mu_b$ 是映射 $t mapsto b^t$ 把 $[0, 1)$ 上的勒贝格测度推前所得的概率测度，其密度为 $1 / (t log b)$。]

序列 $u_n$ 服从 $b$ 进制 Benford 律，当且仅当 $log_b u_n$ 模 $1$ 均匀分布；由 Weyl 判据，这又等价于对每个非零整数 $h$ 有 $ N^(-1) sum_(n=1)^N exp(2 pi i h log_b u_n) -> 0 $。特别地，几何级数 $c^n$ 是 Benford 的当且仅当 $log_b c$ 为无理数。对随机变量序列，强 Benford 收敛等价于 $log_b X_N$ 模 $1$ 均匀分布、尾数分布弱收敛到 $mu_b$，也等价于相应的 Fourier 判据；它对正数倍伸缩不变，并推出首位数字律，例如十进制下首位数字为 $d$ 的概率趋于 $log_10 ((d+1)/d)$。若 $X$ 几乎必然为正且其分布绝对连续，则 $X^n$ 几乎必然服从 Benford 律。

Fourier 分析还给出密度的一致界：若 $[0, 1)$ 上的概率密度被 $a$ 控制，则
$ abs(integral_0^1 p(x) exp(2 pi i h x) dif x) <= a / pi sin(pi / a) $，
并有平方根形式 $sqrt(1 - 1/a^2)$；尾数密度经 $u mapsto b^u log b f(b^u)$ 拉回后得到对应估计，单峰密度的周期化给出形如 $sqrt(1 - 1/(4(1+2d)^2))$ 的界。特别地，绝对连续概率测度的非零整数频率 Fourier 系数模严格小于 $1$，支撑在正半轴时 $abs(integral exp(2 pi i h log_b x) dif mu(x)) < 1$；而具有可数临界点的 $C^1$ 映射保持绝对连续性。

首位数字的离散分布为 $B_j = log_b (1 + 1/j)$，其部分和为 $log_b (n+1)$，十进制下严格递减。相对于它的平均绝对偏差满足
$ "MAD"(p) = 1/9 sum_(j=1)^9 abs(p_j - B_j) = 2/9 d_"TV"(p, B) $，
在单点质量处达到最大值 $2 (1 - B_9) / 9$，由此得到 Nigrini 的符合性阈值 $0.006$、$0.012$ 与 $0.015$。

== 复 Wishart 分布、相关指数分布族与能量距离

记 $p$ 为正整数。复多元 Gamma 函数定义为
$ Gamma_p(L) = pi^(p(p-1)/2) product_(i<p) Gamma(L-i) $。
Goodman 的复 Wishart 族是 $p times p$ Hermite 矩阵锥上的概率测度。

#definition[复 Wishart 密度][
设 $S$ 为 $p times p$ 正定 Hermite 矩阵，$L > p-1$。尺度为 $S$、自由度为 $L$ 的复 Wishart 分布在正定矩阵 $W$ 处的密度为
$ L^(p L) op("det")(W)^(L-p) / (op("det")(S)^L Gamma_p(L)) $，
在其余处为零。
]

在 $2 times 2$ 情形，Hermite 矩阵由对角元 $(a,b)$ 与非对角元 $z$ 参数化，其正定当且仅当 $a>0$、$b>0$ 且 $norm(z)^2 < a b$；取 $z = sqrt(sigma_11 sigma_22) rho_c$ 即得由信道相关系数参数化的协方差矩阵。该分布的矩阵期望恰为 $S$。对复随机变量 $X, Y$，信道相关系数定义为
$ rho_c(X,Y) = (integral X overline(Y) dif mu) / (sqrt(integral norm(X)^2 dif mu) sqrt(integral norm(Y)^2 dif mu)) $；
对中心化的两信道真复高斯向量，其值与协方差矩阵中的参数 $rho_c$ 一致。

设 $Y$ 为 $m times N$ 复随机矩阵，其列相互独立，各列为均值 $M_(dot k)$、公共协方差 $Sigma$ 的真复高斯向量。Gram 矩阵 $W = Y Y^*$ 恒为 Hermite 半正定；左乘 $A$ 使其变为 $A W A^*$，而以 $Sigma^(1/2)$ 的逆作白化则把其分布化为协方差为恒等阵的相应分布。

#theorem[Gram 矩阵的一阶矩][
若 $Sigma$ 半正定，则 $W = Y Y^*$ 的每个元素皆可积，且
$ bb(E)(W_(i j)) = N Sigma_(i j) + (M M^*)_(i j) $。
]

#proof[按列的独立性与真复高斯向量的二阶矩展开，再对矩阵元素逐项积分。]

当均值矩阵为秩一矩阵 $v u^*$ 时，非中心性迹可写成 $op("tr")(Sigma^(-1) M M^*) = (overline(u) dot u)(overline(v) dot Sigma^(-1) v)$。

设 $E$ 为赋范交换群，$mu, nu$ 为其上的测度。

#definition[能量得分与能量距离][
$mu$ 在 $y$ 处的能量得分为
$ S(mu, y) = integral norm(x-y) dif mu - (1/2) integral norm(x-x') dif(mu times mu) $；
平方能量距离为
$ D^2(mu,nu) = integral norm(x-y) dif(mu times nu) - (1/2) integral norm(x-x') dif(mu times mu) - (1/2) integral norm(y-y') dif(nu times nu) $。
]

二者满足 $D^2(mu,nu)$ 等于期望能量得分之差，因而构成恰当评分规则；$D^2$ 对两个测度对称，在平移下不变，在数乘下按绝对值齐次，并且对等距映射不变。对具有有限一阶矩的有限测度，距离函数可积，期望能量得分可写成对观测取期望。

#theorem[能量距离的判别性][
设 $E$ 为有限维实内积空间，$mu, nu$ 为具有有限一阶矩的概率测度。则 $D^2(mu,nu) >= 0$，且 $D^2(mu,nu) = 0$ 当且仅当 $mu = nu$；相应地，期望能量得分在 $nu$ 处取得唯一最小值。
]

#proof[把欧氏距离写成余弦差的积分并交换积分次序，得到由特征函数之差给出的非负表示，再用特征函数唯一确定测度。]

设 $c >= 0$、$w > 0$。条件 Bessel–指数密度在 $x >= 0$ 上为
$ (1/w) e^(-c t - x/w) "0F"_1(;1; c t x/w) $，
在负半轴上为零，其中 $op("0F")_1$ 为 Bessel 型超几何函数。它在 $c = 0$ 时退化为指数密度，关于 $x$ 的积分为 $1$，一阶矩为 $w(1+c t)$。Beaulieu–Hemachandra 的秩一混合族以边际尺度 $mu_k$ 与相关参数 $lambda_k$ 为参数，其密度为上述条件密度之积对单位速率指数潜变量的混合；相关 Rayleigh 律经坐标平方映射推前即得相关指数律。各坐标边际为指数分布，均值为 $mu_k$、方差为 $mu_k^2$，不同坐标的混合矩为 $mu_k mu_l (1+lambda_k^2 lambda_l^2)$，相应的相关系数严格小于 $1$，而平方坐标的相关系数为 $lambda_k^2 lambda_l^2$；零相关时分布分解为边际之积。

#theorem[相关指数和的分布][
设 $mu_k > 0$ 且 $abs(lambda_k) < 1$。记 $E$ 为对角元为 $1$、非对角元为 $abs(lambda_i) abs(lambda_j)$ 的相关矩阵，$F = op("diag")(mu)$，并令 $delta_1, dots, delta_M$ 为 $F E$ 的特征值。则坐标和 $sum_k X_k$ 与尺度为 $delta_k$ 的独立指数变量之和同分布，其分布函数有由这些特征值给出的闭式。
]

#proof[在条件混合表示中对潜变量积分，再对对称化的矩阵 $F^(1/2) E F^(1/2)$ 作谱分解。]

设 $iota$ 为有限状态集，$p$ 为次概率行向量，$P$ 为行次随机矩阵。离散相位型分布的质量序列为 $p_X(0) = 1 - sum_i p_i$，$p_X(n+1) = (p P^n) dot (bold(1) - P bold(1))$。当 $P$ 的 Perron 根小于 $1$ 时，它归一化为 $bb(N)$ 上的概率测度，生存概率为 $(p P^n) dot bold(1)$；把吸收态添入后所得 Markov 链的吸收时恰有此分布。矩阵二项级数给出
$ sum_k binom(k+m, m) P^k = (1-P)^(-(m+1)) $，
由此得到下降阶乘矩 $F_m = m! (p P^(m-1) (1-P)^(-m) dot bold(1))$，且各阶矩有限。

最后设 $iota$ 为有限非空指标集，$d$ 为其元素个数，$q>0$，$Sigma$ 正定。多元指数幂分布的密度为
$ q Gamma(d/2)/(2 Gamma(d/q)) 2^(-d/q) pi^(-d/2) op("det")(Sigma)^(-1/2) exp(-(1/2) chevron.l x-mu, Sigma^(-1)(x-mu) chevron.r^(q/2)) $。
它是概率测度当且仅当指标集非空、$q>0$ 且 $Sigma$ 正定；$q=2$ 时即为多元高斯分布。其标准形式经仿射映射 $z mapsto mu + Sigma^(1/2) z$ 推前得到一般形式，径向与方向独立，$norm(Z)^q$ 服从形状为 $d/q$、尺度为 $1/2$ 的 Gamma 分布。均值为 $mu$，协方差矩阵为 $s_(q,d) Sigma$，其中
$ s_(q,d) = 2^(2/q) Gamma((d+2)/q) / (d Gamma(d/q)) $。

#theorem[各向同性指数幂族的 Fisher–Rao 距离][
对以位置与尺度为参数的各向同性族，Fisher 信息在位置与尺度方向上分别为 $c_mu / sigma^2$ 与 $c_sigma / sigma^2$，其中 $c_sigma = q d$。相应的 Fisher–Rao 距离由 $c_mu, c_sigma$ 的闭式反双曲余弦给出；特别地，$q=2$ 时
$ sqrt(2 d) op("arcosh")(1 + (norm(mu_1-mu_0)^2 + 2 d abs(sigma_1-sigma_0)^2)/(4 d sigma_0 sigma_1)) $。
]

#proof[位置与尺度得分的协方差分别为 $c_mu sigma^(-2)$ 倍的内积与 $c_sigma sigma^(-2)$，故度量与上半空间的双曲度量成比例。]

== 伽马中位数、高斯混合与广义 Sibuya 分布

设 $alpha > 0$，$r > 0$，记形状为 $alpha$、率为 $r$ 的伽马分布的中位数为 $m_(alpha, r)$。Lyon 的对称分位数对数比函数
$ Lambda(d) = log frac(e^d (d - 1) + 1, e^d - 1 - d) $
是奇函数，$Lambda(0) = 0$，在 $(0, infinity)$ 上严格为正且严格凹，并满足 $Lambda(d) < min(log(1 + d), d / 3)$ 与 $Lambda'(d) < 1 / 3$。割线斜率 $d mapsto Lambda(d) / d$ 在 $(0, infinity)$ 上严格递减，在 $0^+$ 处趋于 $1 / 3$，在 $+infinity$ 处趋于 $0$。令 $u(d) = d / (e^d - 1)$，$v(d) = d e^d / (e^d - 1)$，二者给出伽马众数两侧的等熵点。

#theorem[伽马中位数的 Chen–Rubin 界与 Berg–Pedersen 导数不等式][设 $alpha > 0$，$r > 0$。则
$ frac(alpha - 1 / 3, r) < m_(alpha, r) < frac(alpha, r) $。
映射 $alpha mapsto m_(alpha, 1)$ 在 $(0, infinity)$ 上可微且严格递增，并满足 $0 < m'_(alpha, 1) < 1$，从而 $alpha mapsto m_(alpha, 1) - alpha$ 严格递减。此外 $m_(1, 1) = log 2$，且 $lim_(alpha -> infinity) (alpha - m_(alpha, 1)) = 1 / 3$。]

#proof[以 $phi(w) = w - 1 - log w$ 为熵剖面，配对累积分布和 $P(alpha, x v(d)) + P(alpha, x u(d))$ 在 $d > 0$ 时严格小于 $1$，由此定出中位数所在的区间；形状导数界由中位数所满足的隐式方程求导得到。]

设 $m >= 1$ 为整数，$lambda in (0, m]$。截断多项式
$ H_(m, lambda)(u) = sum_(r=0)^(m-1) frac((-lambda)_r, r!) u^r = sum_(r=0)^(m-1) (-1)^r binom(lambda, r) u^r $
满足 $H'_(m, lambda)(u) = -lambda H_(m-1, lambda-1)(u)$，并在 $u = 1$ 处等于 $(-1)^(m-1) binom(lambda - 1, m - 1)$；当 $1 - lambda$ 不是非正整数时，它也等于 $frac(Gamma(m - lambda), Gamma(1 - lambda) Gamma(m))$。广义 Sibuya 质量函数由 $psi_(m, lambda)(0) = 0$ 与
$ psi_(m, lambda)(t + 1) = frac(lambda (m - lambda)_t, (m)_(t + 1)) $
给出，其中 $(a)_t$ 为升阶 Pochhammer 符号；$lambda = m$ 时它退化为点质量 $delta_1$，$m = 1$ 时回到经典 Sibuya 分布。

#theorem[广义 Sibuya 分布的生存函数、母函数与尾部][设 $m >= 1$，$0 < lambda <= m$。则 $psi_(m, lambda)$ 是 $bb(N)$ 上概率测度的质量函数，其生存概率为 $Phi_(m, lambda)(t) = frac((m - lambda)_t, (m)_t)$。若 $m - 1 < lambda <= m$ 且 $abs(z) <= 1$，则
$ z^(m-1) sum_(t=0)^infinity psi_(m, lambda)(t) z^t = frac(H_(m, lambda)(z) - (1 - z)^lambda, H_(m, lambda)(1)) $。
当 $lambda < m$ 时 $psi_(m, lambda)(t) tilde.eq frac(lambda Gamma(m), Gamma(m - lambda)) t^(-lambda - 1)$（$t -> infinity$），而当 $lambda > 1$ 时均值为 $frac(m - 1, lambda - 1)$。]

#proof[生存概率由部分和的望远镜求和得到；母函数恒等式把 $H_(m, lambda)$ 按 $(1 - u)$ 的展开与二项级数逐项比较；尾部渐近由伽马函数表示与比值渐近给出。]

设 $nu$ 为 $bb(R)$ 上的概率测度。中心高斯的尺度混合定义为 $mu_nu = integral t, cal(N)(0, t^2) dif nu(t)$，即先按 $nu$ 取尺度 $t$，再取方差为 $t^2$ 的中心高斯。它关于取负对称，特征函数为 $xi mapsto integral t, exp(- t^2 xi^2 / 2) dif nu(t)$。若 $nu$ 几乎必然为正，则 $mu_nu$ 关于 Lebesgue 测度绝对连续，且 $mu_nu$ 为高斯分布当且仅当 $nu$ 为点质量。其 $p$ 阶绝对矩有限当且仅当 $nu$ 的 $p$ 阶矩有限，并可精确写出；独立同分布坐标的线性组合仍是尺度混合，混合尺度为 $sqrt(sum_i a_i^2 Y_i^2)$ 的分布，其中 $Y_i$ 独立同分布于 $nu$。对称广义伽马投影律 $X_q$（$q > 1$）的密度正比于 $abs(t)^((2 - q) / (q - 1)) exp(- abs(t)^(q / (q - 1)))$，当 $q > 2$ 时它是高斯尺度混合，但不是高斯分布。作为特例，Andrews–Mallows 表示断言：对每个 $b > 0$，中心 Laplace 分布是以 $sqrt(W)$ 为混合尺度的高斯尺度混合，其中 $W$ 服从率为 $1 / (2 b^2)$ 的指数分布；这只需把指数密度代入尺度混合的密度公式并在 $(0, infinity)$ 上计算积分。

设 $iota$ 为有限指标集。均值为 $m$、协方差为 $C$ 的正则复高斯密度在 $iota -> bb(C)$ 上连续、全局有界，并在余紧滤子下消失。取单纯形权重 $p$，有限混合测度 $sum_k p_k "CN"(m_k, C_k)$ 的密度为 $z mapsto sum_k p_k p_(m_k, C_k)(z)$；当每个正权重分量的协方差正定时，该密度积分为 $1$。在欧氏空间上，连续非负、在无穷远处消失的概率密度可由正定有限多元高斯混合密度一致逼近；反之，可由有限高斯混合一致逼近的连续概率密度必在余紧滤子下消失，此条件不可省去。

设 $C$、$S$ 为 Hermite 正定矩阵，$mu$ 为先验均值，$y$ 为观测。共轭后验的协方差为 $C (C + S)^(-1) S = (C^(-1) + S^(-1))^(-1)$，后验均值为 $mu + C (C + S)^(-1) (y - mu)$。先验密度与噪声似然之积逐点分解为边缘密度（均值 $mu$、协方差 $C + S$）与该后验密度之积；对潜变量积分即得边缘复高斯密度，按边缘密度归一化后的积分则给出条件期望。这些恒等式由精度的可加性与高斯密度的显式配方逐项比较得到。

设 $X$ 为实赋范空间。有限内正则 Borel 测度集中在某个可分闭线性子空间上；由此，任意实 Banach 空间上的内正则高斯测度具有各阶有限矩（$p != infinity$），恒等映射 Bochner 可积，Cameron–Martin 空间可分。相应的典型 Borel Radon $i$ 重乘积测度可由任何承载该测度的可分闭线性子空间上的乘积测度推得，并满足 Tonelli 与 Fubini 拆分以及混合矩的可积性；$X$ 可分时它与通常的乘积测度一致。此外，对有限测度、实 Banach 空间 $E$ 与 $1 <= p < infinity$，条件期望 $mu[f | cal(F)_n]$ 在 $L^p(mu, E)$ 中收敛到 $mu[f | union.big_(k) cal(F)_k]$。

#theorem[精确高斯 $gamma$-radonifying 定理][设 $gamma$ 为实 Banach 空间 $X$ 上的中心内正则高斯测度，$L : X -> Y$ 为有界线性算子。则 $L$ 与 Cameron–Martin 嵌入的复合是 $gamma$-radonifying 的，其范数平方等于 $integral h, norm(L h)^2 dif gamma(h)$；特别地，典范嵌入自身的范数平方为 $integral h, norm(h)^2 dif gamma(h)$。]

#proof[先在承载 $gamma$ 的可分闭线性子空间上把算子化为可数正交分解，再用各阶矩有限性控制尾部。]

最后设 $mu$ 为 $bb(R)$ 上的 Borel 概率测度。其 Gini 平均差为 $G(mu) = integral abs(x - y) dif (mu times.o mu)$，Gini 指数为 $G(mu) / (2 integral x dif mu(x))$。对平方可积的随机变量 $X$、$Y$ 有 $bb(E) abs(X - Y) <= sqrt(op("Var")[X - Y]) + abs(bb(E) X - bb(E) Y)$；$n$ 元组情形有 Vila–Balakrishnan–Saulo 上界，等均值等方差时化为 Schmid–Semeniuk 界，其右端由 $sqrt(2) sigma_0$ 与两两相关系数给出。若 $mu$ 一阶矩有限、$Q_mu$ 为其分位数函数，则 $G(mu) = 2 integral_0^1 (2 u - 1) Q_mu(u) dif u$；若 $mu$ 平方可积，则 $G(mu) <= frac(2, sqrt(3)) sqrt(op("Var")[mu])$，等号在 $(0, 1)$ 上的均匀分布处取到，此时 Gini 平均差与 Gini 指数均为 $1 / 3$。分位数表示来自两样本期望最大值的表示与 $abs(x - y) = 2 max(x, y) - x - y$，方差界则是 Barry 的 $L^p$ 界在 $p = 2$ 时的特例。

== 双曲正割、无限可分律、混合泊松与次序统计量

双曲正割分布是实直线上的概率测度，其 Lebesgue 密度为 $(pi op("cosh") x)^(-1)$。对自然数 $k$，把 $(0, 1)$ 映到正半轴的映射 $phi(z) = (1/2) op("log") lr(((1 + sqrt(1 - z^2)) / z))$ 给出 beta 分布的半直线像。

#theorem[半直线逆双曲正割的像密度][
设 $Z$ 服从 $op("Beta")(1/2, k + 1/2)$。则 $phi(Z)$ 在正半轴上有密度，其常数因子为 $2^(2k + 3/2) / (pi binom(2k, k))$，其余部分由 $op("cosh") x$、$op("cosh") 2x$ 与 $op("sinh") x$ 的幂次有理组合给出。
]

#proof[写出 $phi$ 的显式反函数并作变量替换。]

概率测度称为无限可分的，如果对每个正整数 $n$ 存在概率测度，其 $n$ 重卷积等于它。这一性质对卷积、卷积幂、可测加法幺半群同态的像、连续线性映射与连续仿射映射的像以及对称化封闭；点质量、复合泊松律、平移的复合泊松律与高斯测度都是无限可分的。

#theorem[零自由性与弱闭性][
设 $E$ 为有限维实内积空间。无限可分概率测度的特征函数在 $E$ 上处处不为零；并且无限可分概率测度族在弱收敛下封闭。
]

#proof[零自由性由卷积根的特征函数取对数并连续延拓得到；弱闭性利用卷积根在紧集上的一致估计。]

对称两点分布 $(1/2) delta_0 + (1/2) delta_1$ 的特征函数在 $pi$ 处为零，因而不无限可分。有限活动的带符号 Lévy–Khintchine 指数在原点无原子时表示唯一；若它给出无限可分律的特征函数，则跳跃测度必非负；一般的带符号表示可写成两个无限可分复合泊松特征函数之商。

零截断泊松律在率 $r > 0$ 时是泊松律在非零自然数上的条件化，在 $r = 0$ 时取 $delta_1$；其概率母函数 $(e^(r z) - 1)/(e^r - 1)$ 对 $r$ 连续。均值函数 $m(r) = r/(1 - e^(-r))$ 在非负半轴上连续、严格递增并趋于无穷，故在均值不小于 $1$ 处有唯一反函数，以均值参数化的二阶矩严格凸。以率参数上的混合测度 $rho$ 混合后，一阶矩与二阶矩为 $E m(Lambda)$ 与 $E[m(Lambda)(Lambda + 1)]$。

#theorem[混合零截断泊松的严格过离散][
设混合测度不是点质量，且 $m(Lambda) in L^2(rho)$。则混合零截断泊松律的方差严格大于具有相同均值的零截断泊松律的方差。
]

#proof[全方差公式把两者方差之差化为 $m(Lambda)$ 的方差；严格凸性表明同均值的零截断泊松律使二阶矩最小。]

零截断的混合泊松律构成混合零截断泊松类的真子类：$delta_1$ 属于后者而不属于前者，$delta_2$ 不属于后者；概率母函数在左半平面的解析延拓若沿实轴趋于负无穷，则该分布不是零截断混合泊松律。若复合泊松律的零截断跳跃律是混合零截断泊松律，则它本身是混合泊松律。

设 $R$ 为交换环，$P$ 为精度矩阵。令 $L_i(X) = sum_j P_(i j) X_j$，升算子为 $R_i(f) = L_i f - partial_i f$。

#definition[相关多元 Hermite 多项式][
设 $P$ 对称。对有限支撑的多元指标 $alpha$，令 $H_alpha(X; P) = (product_i R_i^(alpha_i))(1)$。
]

升算子两两交换当且仅当 $P$ 对称。$H_alpha$ 满足递推 $H_(alpha + e_i) = L_i H_alpha - partial_i H_alpha$ 与和指标公式 $H_(alpha + beta) = sum_(q <= alpha) (-1)^(|q|) binom(alpha, q) H_(alpha - q) partial^q H_beta$；当 $P$ 对称可逆时 $H_alpha$ 非零且总次数恰为 $|alpha|$。对角精度矩阵时多项式分解为单坐标因子之积。

记符号幂为 $abs(x)^a op("sgn") x$。单位球面上的有限测度若在对径映射下不变，称为对称谱测度，并定义谱尺度指数 $sigma_alpha^alpha(theta) = integral abs((chevron.l theta, s chevron.r))^alpha dif Gamma$。多元对称 $alpha$-稳定随机向量由谱测度刻画：每个一维投影都是中心对称的标量 $alpha$-稳定律，尺度为 $(sigma_alpha^alpha(u))^(1/alpha)$；投影的 $q$ 次绝对矩可积当且仅当谱尺度指数为零、$alpha = 2$ 或 $q < alpha$；$alpha > 1$ 时投影与欧氏范数均可积且投影均值为零。对实随机变量定义经验尺度幂 $sigma_Y^alpha = - op("log") op("Re") E e^(i Y)$ 与协变差 $[X, Y] = (E[X op("sgn") Y] sigma_Y^alpha) / E abs(Y)$。

#theorem[谱协变差与经验协变差的一致性][
设 $Z$ 为谱测度是 $Gamma$ 的多元对称 $alpha$-稳定随机向量，$1 < alpha <= 2$。则对任意方向 $u, v$，
$ [chevron.l u, Z chevron.r, chevron.l v, Z chevron.r] = integral chevron.l u, s chevron.r abs((chevron.l v, s chevron.r))^(alpha - 1) op("sgn") chevron.l v, s chevron.r dif Gamma $，
且协变差范数等于 $(sigma_alpha^alpha(u))^(1/alpha)$。
]

#proof[由特征函数关于方向参数的导数恒等式与分数矩表示得到。]

协变差对第一个变元线性，对第二个变元符号幂齐次，并满足 $abs([X, Y]) <= norm(X) norm(Y)^(alpha - 1)$。$alpha = 2$ 时两倍协变差等于协方差；$1 < alpha < 2$ 时两个投影独立当且仅当对 $Gamma$-几乎处处的 $s$ 有 $chevron.l u, s chevron.r chevron.l v, s chevron.r = 0$，此时存在协变差为零但不独立的二维例子。

$n$ 个独立同分布样本的第 $k$ 个次序统计量的密度为 $frac(n!, k! (n - 1 - k)!) F^k (1 - F)^(n - 1 - k) f$。

#theorem[Rényi–Sukhatme 表示与正协方差][
设 $r > 0$，$E_1, dots, E_n$ 独立且服从参数为 $r$ 的指数分布。则样本最大值与调和加权和 $sum_(j=0)^(n-1) E_(j+1)/(j+1)$ 同分布；并且任意两个次序统计量的协方差非负。
]

#proof[二者的分布函数都等于 $(1 - e^(-r x))^n$；协方差的非负性由次序统计量的坐标单调性与重排不等式得到。]

二元样本的最小值与最大值的协方差为 $(E abs(X_0 - X_1))^2 / 4$。排序不增大平方欧氏距离；$L^p$ 随机变量的分位数函数仍属于 $L^p$，单调平方可积函数可被单调有界 Lipschitz 函数在 $L^2$ 中逼近；两个独立样本的经验分位数内积的均方收敛到由分位数函数决定的极限，同分布时为 $(E X^2)^2$。
#context metadata(counter(page).get().first()) <pages>
