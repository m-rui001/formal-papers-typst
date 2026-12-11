== 时滞微分方程、差分方程与时间尺度演算

设 $tau : bb(R) -> bb(R)$，记 $tau_min(t) = inf lr(\{ tau(v) | v >= t \})$。称 $tau$ 在 $[a, infinity)$ 上可容许，若它在 $[a, infinity)$ 上几乎处处可测，对所有 $t >= a$ 有 $tau(t) <= t$，并且 $tau(t) -> infinity$。可容许性向上传递；恒等时滞与常时滞 $t - r$ 是基本例子，超前变元 $t + 1$ 则不可容许。在有下界的射线上 $tau_min$ 单调，其迭代在 $tau(t) -> infinity$ 时仍趋于无穷。

#definition[线性时滞方程的解][设 $c$ 在 $[a, infinity)$ 上局部可积，$tau$ 可容许。称 $x$ 是方程 $x'(t) + c(t) x(tau(t)) = 0$ 在 $[t_0, infinity)$ 上的解，若 $x$ 在 $[tau_min(t_0), infinity)$ 上局部绝对连续，并且对几乎处处的 $t >= t_0$ 有 $x'(t) + c(t) x(tau(t)) = 0$。]

解集对取负与数乘封闭，零函数恒为解；局部绝对连续性给出积分形式与增量估计。在 $c$ 局部可积、时滞一致有界时成立尾部唯一性。对最终连续的函数有三分法：振荡、最终严格正或最终严格负。例如 $sin t$ 满足 $x'(t) + x(t - pi\/2) = 0$。

#theorem[常时滞方程的存在唯一性][设 $E$ 为实 Banach 空间，$Delta > 0$，$F : E times E -> E$ 连续且对第一个变元一致 $K$-Lipschitz。给定 $[-Delta, 0]$ 上的连续历史 $phi$，方程 $q'(t) = F(q(t), q(t - Delta))$ 在 $[-Delta, infinity)$ 上存在唯一解，且在 $[-Delta, 0]$ 上与 $phi$ 一致。]

#proof[用步进法在长度 $Delta$ 的区间上逐段求解常微分方程，段与段之间由已确定的历史衔接；唯一性由区间上的积分 Grönwall 不等式给出，逐段延拓即得整体结论。]

设 $r >= 0$，$cal(H) = C([-r, 0], E)$，历史段 $x_t$ 定义为 $x_t(theta) = x(t + theta)$。

#theorem[线性历史方程的适定性][设 $L(t) : cal(H) -> E$ 为连续线性算子，$z$ 连续。则初值问题 $x'(t) = L(t) x_t + z(t)$、$x_s = phi$ 在 $[s - r, infinity)$ 上有唯一解；解算子 $T(t, s)$ 构成半直线发展族，并在 $L$ 一致有界时满足指数增长界。解对历史与外力连续依赖；在有限维情形下该发展族最终紧。]

#proof[先在紧区间上用 Picard 迭代构造解，由历史范数上的 Grönwall 估计得到界与唯一性，再按区间粘合；发展族性质与紧性由解对初值的连续依赖及有限维空间上的有界集列紧性推出。]

分数阶情形把导数换成 Caputo 导数；向量场称为因果的，若 $F(t, x)$ 只依赖 $x$ 在 $[-r, t]$ 上的限制，连续性与 Lipschitz 条件逐层加强。

#proposition[Caputo 分数阶时滞方程的积分等价][设 $0 < alpha <= 1$，$F$ 为具有时滞视界 $r$ 的连续因果向量场，$x$ 在 $[-r, T]$ 上连续并与历史 $phi$ 在 $[-r, 0]$ 上一致。则 $x$ 在 $(0, T)$ 上满足 Caputo 分数阶方程当且仅当它满足以 $(t - s)^(alpha - 1) \/ Gamma(alpha)$ 为核的 Volterra 积分方程；整体解由逐段延拓得到。]

#proof[对连续函数应用 Riemann–Liouville 积分与求导的互逆关系，再结合因果性把滞后项固定在已确定的区间上。]

转向离散指标。设 $x(n + 2) = p(n) x(n + 1) + q(n) x(n)$，Casoratian $W(x, y)(n) = x(n) y(n + 1) - x(n + 1) y(n)$ 满足乘积公式；两个尾部解只要其 Casoratian 非零便张成全部尾部解，$q$ 非零时尾部解可向后延拓为整体解。非零解 $psi$ 称为极小解，若任何不与它成比例的整体解最终非零且 $psi(n)\/x(n) -> 0$；极小解在相差非零常数因子的意义下唯一。

#theorem[Birkhoff–Adams 渐近实现与极小解][设系数 $A, B$ 具有全阶 Poincaré 展开，极限特征根为 $r_1 != r_2$。则存在尾部解 $x_i (n) tilde.eq r_i^n n^(alpha_i) sum_k c_(i k) n^(-k)$，其 Casoratian 趋于非零极限；若 $B$ 处处非零，它们可延拓为整体基，且模较小的一支为极小解。双根情形下出现 Frobenius 型解 $r^n n^alpha$，指标根相差正整数或相等时第二解含 $log n$ 项；等模且指数实部相等时不存在极小解。]

#proof[把形式级数代入差分算子并逐阶比较系数，得到可实现的形式解，再用 Borel–Ritt 实现与压缩映射把形式解修正为真解；极小性由 Casoratian 的渐近与比值判据得出。]

在有界变差情形，$c_n -> q > 1$ 且 $sum_n abs(c_(n+1) - c_n) < infinity$ 时存在一对共轭振荡解，而不存在极小解。分数阶差分以二项记忆核 $k^alpha(n) = (-1)^n binom(-alpha, n)$ 为基础，它满足 Chu–Vandermonde 卷积恒等式；负阶核在 $0 <= gamma <= 1$ 时绝对可和且绝对值之和为 $2$。单边 $Z$ 变换把卷积化为乘积并满足前移公式，$T$ 抽取由单位根滤波给出；绝对可和序列的因果卷积代数上，可逆性等价于其幂级数在闭单位圆盘上无零点。

格点方面，离散 Dirichlet 能量与逆平方 Hardy 质量给出尖锐的 Hardy 不等式；有限程位移卷积方程具有唯一性、对称性保持、叠加原理与 Duhamel 公式。格点热核 $K_ell(t) = e^(-2 a t) I_ell(2 a t)$ 由修正 Bessel 函数的 Laurent 生成函数得到，其 Laplace 变换为 $1\/sqrt(s^2 + 4 a s)$ 乘以 $((s + 2a - sqrt(s^2 + 4 a s))\/(2a))^abs(ell)$。

最后设 $bb(T)$ 为实直线的非空闭子集，前跳算子 $sigma(t)$ 与粒度 $mu(t) = sigma(t) - t$ 区分右散点与右稠点；Hilger delta 导数、右稠连续函数类与由阶梯延拓定义的 delta 积分构成其微积分，并满足微积分基本定理与平均值不等式。右稠连续函数在紧区间上有界。

#theorem[时间尺度指数与常数变易][设 $p$ 回归。则指数函数 $e_p(t, s)$ 处处非零，满足半群律、前跳关系 $e_p(sigma(t), s) = (1 + mu(t) p(t)) e_p(t, s)$ 与 delta 导数关系 $(e_p(tau, s))^Delta(t) = p(t) e_p(t, s)$；齐次初值问题的解唯一。非齐次方程 $x^Delta = d x + f$ 的解为 $x(t) = e_d(t, a) x_a + integral_a^t e_d(t, sigma(s)) f(s) Delta s$。]

#proof[指数函数由柱面变换的 delta 积分与负跳变符号计数构造，上述诸律由 delta 积分的区间可加性与单跳公式推出；常数变易公式对右稠连续函数逐点求 delta 导数即得。]
