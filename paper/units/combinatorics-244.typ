== 扩展 Schur Laurent 多项式与 Hall–Littlewood 多项式

设 $R$ 为交换环，$n$ 为自然数，$X_0, dots, X_(n-1)$ 为 $n$ 个变元，$cal(L)_n(R)$ 为 $R$ 上由这些变元的整数次幂张成的多变元 Laurent 多项式环。每个置换 $sigma in S_n$ 诱导换元自同构 $X_i mapsto X_(sigma(i))$，对交换 $R$-代数中的 $n$ 元组可逆元则有代入求值的同态。反对称化算子
$ cal(A)(f) = sum_(sigma in S_n) op("sgn")(sigma) sigma(f) $
是 $cal(L)_n(R)$ 的 $R$-线性自同态，满足 $tau(cal(A)(f)) = op("sgn")(tau) cal(A)(f)$；特别地，若 $f$ 在某个对换下不变，则 $cal(A)(f) = 0$。

#definition[扩展完全齐次对称 Laurent 多项式][设 $S subset.eq lr(\{0, dots, n-1\})$，$k in bb(Z)$。当 $k >= 0$ 时，
$ h_k(S) = sum_(gamma) product_(j in S) X_j^(gamma(j)) $，
其中 $gamma$ 遍取 $S$ 上和为 $k$ 的非负整数配置；对负次数 $k$ 则按互反律延拓。全体变元的情形记作 $h_k(X_0, dots, X_(n-1))$。]

#proposition[间隙消失与互反律][设 $S$ 非空。若 $-|S| < k < 0$，则 $h_k(S) = 0$；对任意 $k in bb(Z)$，
$ h_k(S) = (-1)^(|S|+1) product_(j in S) X_j^(-1) dot iota(h_(-k-|S|)(S)) $，
其中 $iota$ 把每个变元换成倒数。]

延拓后的序列仍满足 Pascal 型删元递推 $h_k(S union lr(\{i\})) = h_k(S) + X_i h_(k-1)(S union lr(\{i\}))$（$i in.not S$）以及前缀—后缀分解。矩阵 $lr((h_(-1-i-j)(X_0, dots, X_(n-1)))_(0 <= i, j < n))$ 与 $lr(((-1)^(i+j) e_(i+j+1)(X_0, dots, X_(n-1)))_(0 <= i, j < n))$ 互为逆矩阵，相应的全整数卷积为 $sum_(k=0)^n (-1)^k e_k h_(m-k) = 0$，$m in bb(Z)$。

记 $h^+_k$ 为 $h_k$ 的非负次数截断，$h^-_k = iota(h^+_k)$。对弱递减的整数权 $lambda in bb(Z)^n$，以 $s_lambda$ 记相应的扩展 Schur Laurent 多项式。

#theorem[Koike 复合 Jacobi–Trudi 恒等式][设 $p, q in bb(N)$ 满足 $p + q <= n$，$a in bb(N)^p$，$b in bb(N)^q$。令 $b$ 与 $a$ 的复合蛇形权为
$ (b_0, dots, b_(q-1), 0, dots, 0, -a_(p-1), dots, -a_0) in bb(Z)^n $，
则 $s_(b tack.r a) = op("det") M_(p,q)(b, a)$，其中 $M_(p,q)(b,a)$ 是元素由 $h^-$、$h^+$ 按 $a$、$b$ 的分量给出的 $(p+q) times (p+q)$ 矩阵。]

这里不需要 $a$、$b$ 单调；$p = 0$ 时退化为通常的 Jacobi–Trudi 行列式，$(p, q) = (1, 1)$ 时即 $s_((b, 0, dots, 0, -a)) = h^-_a h^+_b - h^-_(a-1) h^+_(b-1)$。取逆对偶把 $s_lambda$ 送到 $s_(-lambda^*)$，其中 $lambda^*$ 为逆序权。Pieri 规则同样成立：$h^+_k s_lambda$ 按 Schur Laurent 多项式展开，求和遍取满足 $lambda_i <= mu_i <= lambda_i + k$、$mu$ 与 $lambda$ 蛇形交错（即 $mu_0 >= lambda_0 >= mu_1 >= lambda_1 >= dots$）且 $sum_i mu_i = sum_i lambda_i + k$ 的 $mu$；$h^-_k$ 的展开是相应的对偶变体。由于这些指标集有限且展开系数为 $1$，族 $(s_lambda)$（$lambda$ 弱递减）在 $cal(L)_n(R)$ 上线性无关。

#definition[Hall–Littlewood 多项式][设 $t in R$，$mu$ 为分拆，$ell(mu) <= n$。令
$ R_mu(x_0, dots, x_(n-1); t) = cal(A)(x^mu product_(0 <= i < j < n) (x_i - t x_j)) $，
其中 $cal(A)$ 为多项式环上的反对称化算子。$P_mu(x_0, dots, x_(n-1); t)$ 是 $R_mu$ 除以交错式 $a_delta$ 所得的商；它先在 $bb(Z)[t]$ 上构造，再经基变换 $t mapsto t$ 得到 $R$ 上的多项式。]

$P_mu$ 是对称的、$|mu|$ 次齐次的多项式。取 $t = 0$ 得 Schur 多项式 $s_mu$，取 $t = 1$ 得单项式对称多项式 $m_mu$。它在 Schur 基下按支配序三角且对角元为 $1$，故对每个 $d$，族 $lr(\{ P_mu(x; t) | mu tack.r d, ell(mu) <= n \})$ 是 $n$ 个变元的 $d$ 次对称齐次多项式模的 $R$-基。把末尾变元取零即回到变量数较少的情形。

Kostka–Foulkes 多项式 $K_(lambda, mu)(t) in bb(Z)[t]$ 由展开式
$ s_lambda(X_n) = sum_(mu tack.r d) K_(lambda, mu)(t) P_mu(X_n; t) $
定义；它只在 $lambda$ 支配 $mu$ 时可能非零，$K_(lambda, lambda)(t) = 1$，$K_(lambda,mu)(0) = delta_(lambda,mu)$，而 $K_(lambda,mu)(1)$ 是通常的 Kostka 数，次数不超过 $n(mu) = sum_i binom(mu'_i, 2)$。记 $H_mu(X_n; t) = sum_(lambda tack.r d) K_(lambda, mu)(t) s_lambda(X_n)$，则对任意交换 $R$-代数 $S$ 中的元组 $u$、$v$ 有对偶 Cauchy 恒等式
$ sum_(mu tack.r d) (omega H_mu)(u; t) P_mu(v; t) = e_d(u_i v_j) $。
此外 $H_mu(X_m; t) = sum_(sigma) t^("coinv"(sigma)) x^sigma$，求和遍取共轭图形 $mu'$ 的弱列填充 $sigma$；$omega H_mu$ 的公式改用严格列填充。修正多项式 $tilde(K)_(lambda,mu)(t) = t^(n(mu)) K_(lambda,mu)(t^(-1))$ 给出 $tilde(H)_mu(X_n;t) = t^(n(mu)) H_mu(X_n; t^(-1))$。

#theorem[Macdonald 的 $e_r$-Pieri 规则][设 $t in R$，$r in bb(N)$。则
$ e_r(X_n) P_nu(X_n; t) = sum_(mu) psi'_(mu without nu)(t) P_mu(X_n; t) $，
其中 $mu$ 遍取 $mu tack.r |nu| + r$ 且 $mu without nu$ 为竖条的分拆，而
$ psi'_(mu without nu)(t) = product_(c >= 0) mat(delim: "(", mu'_c - mu'_(c+1); mu'_c - nu'_c)_t $。]

上述规则的证明可归结为带类型字母表的列填充：每个字母标记为弱或严格，列内按相应次序递增，填充的权重为 $t$ 的逆序数幂与字母权重之积。生成多项式在交换相邻两列（列高相差 $1$）时不变，在字母表顶部同时添加权重为 $x$ 与 $-x$ 的一弱一严两个字母时恒等抵消，这正是竖条情形下高斯二项式系数出现的原因。

取变量数趋于稳定的极限即得对称函数环中的 $P_mu(t)$、$Q_mu(t) = b_mu(t) P_mu(t)$，其中 $b_mu(t) = product_(i >= 1) product_(k=1)^(m_i(mu)) (1 - t^k)$。Green 多项式 $X^lambda_rho(t) = sum_(mu) chi^mu(rho) K_(mu, lambda)(t)$ 给出幂和展开 $p_rho = sum_(lambda) X^lambda_rho(t) P_lambda(t)$；在 $t$-变形 Hall 内积下，$chevron.l phi_t(H_lambda(t)), P_mu(t) chevron.r_t = delta_(lambda, mu)$。

完全对称 $q$-超对称数定义为 $S_(w, mu)(q) = sum_(eta tack.r d) K_(eta, w) K_(eta, mu)(q)$，它只依赖于 $w$ 的内容。修正版满足 $tilde(S)_(w,mu)(q) = q^(n(mu)) S_(w,mu)(q^(-1))$。对两部分内容 $(d - M, M)$ 与 $mu tack.r d$、$M <= d$，Schilling 的 A_1 公式给出无抵消的 $q$-二项式多重和：用 $mu'$ 的列长函数 $c$ 与截断 $ell >= c_0$，
$ tilde(S)_((d-M, M), mu)(q) = sum_(m_1 + dots + m_ell = M) q^(Phi(c, m)) product_(i < ell) mat(delim: "[", T_i(c, m); m_i)_q $，
其中 $Phi(c,m) = sum_(i+1 < ell) (c_(i+1) - m_(i+1)) m_i$，$T_i$ 是由 $c$ 与 $m$ 给出的空位参数；当 $M > d$ 时该和恒为零。

#theorem[Andrews–Robbins 的 $q$-TSPP 定理][对每个 $n$，$n times n times n$ 盒子中全对称平面分拆按 $S_3$-轨道数作 $q$ 加权的生成多项式等于
$ product_((i, j, k) in Delta(n)) frac(1 - q^(i+j+k-1), 1 - q^(i+j+k-2)) $，
其中 $Delta(n) = lr(\{ (i, j, k) | 1 <= i <= j <= k <= n \})$。]

令 $q -> 1$ 即得 Stembridge 的计数公式 $T_3(n) = product_((i,j,k) in Delta(n)) frac(i+j+k-1, i+j+k-2)$；例如 $T_3(2) = 5$。以格子体积代替轨道数，或放弃全对称性，公式在 $n = 2$ 时即告失效。
