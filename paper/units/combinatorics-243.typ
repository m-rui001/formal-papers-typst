== 对称函数：基、Cauchy 恒等式与 Schur 函数的结构

设 $R$ 为交换环。有限个变量的对称多项式沿令新变量为零的映射相容，取稳定极限得到稳定对称函数环 $Lambda_R$，它是各齐次分量 $Lambda_R^n$ 的直和；当 $d >= n$ 时，$Lambda_R^n$ 与 $d$ 个变量中次数为 $n$ 的对称齐次多项式空间线性同构。

#definition[基本对称函数][对 $n$ 的分拆 $mu$，分别以 $m_mu$、$e_mu$、$h_mu$、$p_mu$ 记单项式、初等、完全齐次与幂和对称函数按 $mu$ 的各部分相乘所得的元素，并以 $s_mu$ 记 Schur 函数。]

#theorem[基与对偶][对每个 $n$，$lr((m_mu)_(mu tack.r n))$、$lr((h_mu)_(mu tack.r n))$ 与 $lr((e_mu)_(mu tack.r n))$ 均为 $Lambda_R^n$ 的基；若 $R$ 是 $bb(Q)$-代数，则 $lr((p_mu)_(mu tack.r n))$ 也是基。关于 Hall 内积有 $lr(chevron.l h_lambda, m_mu chevron.r)_n = delta_(lambda, mu)$ 与 $lr(chevron.l p_rho, s_mu chevron.r)_n = chi^mu(rho)$，其中 $chi^mu$ 为分拆 $mu$ 的特征标。]

#proof[单项式基由各单项式的对称群轨道之和给出；$h$、$e$ 两族由对偶基的构造得到，$p$ 族则需在 $bb(Q)$-代数上作三角化。]

设 $S$ 为交换 $R$-代数，$u$、$v$ 为 $S$ 中的两族元素，记 $u_i v_j$ 为逐项乘积所得的族。

#theorem[Cauchy 型恒等式][对每个 $n$ 有 $sum_(lambda tack.r n) s_lambda(u) s_(lambda^prime)(v) = e_n(u_i v_j)$，等价地 $sum_(n >= 0) sum_(lambda tack.r n) s_lambda(u) s_(lambda^prime)(v) t^n = product_i product_j (1 + u_i v_j t)$。同一核还有 $sum_(lambda tack.r n) h_lambda(u) m_lambda(v) = h_n(u_i v_j)$，以及在 $bb(Q)$-代数上带因子 $z_lambda^(-1)$ 的幂和形式。]

#proof[把两侧都展开为乘积字母上的初等生成级数，再比较 Schur 基下的系数；幂和形式由 $omega$ 作用或特征标的正交关系得到。]

#theorem[Jacobi–Trudi 恒等式与 Littlewood–Richardson 规则][对分拆 $lambda$ 及 $r >= ell(lambda)$ 有 $s_lambda = op("det")(h_(lambda_i - i + j))_(0 <= i, j < r)$，把 $h$ 换成 $e$ 并取共轭分拆即得对偶形式。对嵌套的 Young 图 $mu subset.eq lambda$，斜 Schur 函数满足 $s_(lambda slash mu) = sum_nu c_(mu, nu)^lambda s_nu$；特别地 $s_lambda s_mu = sum_nu c_(lambda, mu)^nu s_nu$。]

#proof[行列式公式由 Cauchy–Binet 公式作用于双交错式得到；乘法规则与斜形规则由字母分裂恒等式以及 Schur 函数的余乘积，即把 $s_lambda$ 送到 $sum_(mu subset.eq lambda) s_mu$ 与 $s_(lambda slash mu)$ 的张量积之和，读出。]

基本对合 $omega$ 交换 $e_n$ 与 $h_n$，满足 $omega(p_mu) = (-1)^(n - ell(mu)) p_mu$，保持 Hall 内积，并把 $s_lambda$ 送到 $s_(lambda^prime)$。因此 $f_mu := omega(m_mu)$ 给出遗忘基，满足 $lr(chevron.l e_lambda, f_mu chevron.r)_n = delta_(lambda, mu)$；$omega$ 与分次符号自同构复合得到 Hopf 反极 $S$，且 $S(s_lambda) = (-1)^n s_(lambda^prime)$。Newton 恒等式 $k e_k = (-1)^(k+1) sum_(i=0)^(k-1) (-1)^i e_i p_(k-i)$ 与 $k h_k = sum_(i=0)^(k-1) h_i p_(k-i)$ 表明，在 $bb(Q)$-代数上 $p_1, p_2, dots$ 代数无关并生成 $Lambda_R$，而在 $bb(Z)$ 上幂和不能生成整个环。

#theorem[交错式展开与指数的极值性][设 $P$ 是 $n$ 个变量的反对称多项式，各变量次数均小于 $B$。若 $R$ 无 $2$-挠，则 $P$ 在交错式 $a_alpha = op("det")(X_i^(alpha_j))$（$alpha$ 严格递增且各项小于 $B$）所成的基下唯一展开。Vandermonde 多项式 $Delta_n = product_(i < j) (X_j - X_i)$ 的 $m$ 次幂的每个指数向量都被均匀向量 $(m i)_i$ 支配；于是对严格凸函数 $g$ 与支撑中的单调 $mu$ 有 $sum_i g(mu_i) <= sum_i g(m i)$，等号仅当 $mu_i = m i$ 时成立。]

#proof[反对称性迫使非单射指数处的系数为零，交错式的三角性给出展开的唯一性；极值性由 Karamata 不等式得到，因为均匀向量的尾部部分和最大。]

#theorem[Schur 函数的 Newton 多面体][在特征零的交换半环上，$s_mu$ 的 Newton 多面体是行长向量 $lr((mu_0, dots, mu_(N-1)))$ 的置换轨道的凸包；等价地，点 $x$ 属于该多面体当且仅当 $x$ 被行长向量支配。该多面体是饱和的，即其中每个非负整点都已出现在指数支撑中。]

#corollary[主特殊化与钩长内容公式][设 Young 图 $mu$ 至多有 $n$ 行，$q$ 为交换环中的元素，则
$ s_mu(1, q, dots, q^(n-1)) = q^(b(mu)) product_(u in mu) frac(1 - q^(n + c(u)), 1 - q^(h_mu(u))) $
其中 $h_mu(u)$ 为钩长，$c(u)$ 为内容，$b(mu) = sum_(u in mu) i$ 为行权重。在域上且分母非零时可写成 $q$-整数的商；令 $q = 1$ 即得半标准 Young 表的计数公式。]

其余方向可概括如下。斜 Schur 函数在任意交换半环上对称，并在稳定环中与 Hall 内积的斜化算子互为伴随。双字母环 $Lambda_R ⊗_R Lambda_R$ 上有 plethystic 加法与减法，满足消去律，并给出 $h_n[(t-1)X] = sum_(j=0)^n (-1)^(n-j) h_j[X] e_(n-j)[X] t^j$。Kronecker 余乘积由 $Delta^*(p_n) = p_n ⊗ p_n$ 刻画，在 Schur 基下以 Kronecker 系数展开。超对称特殊化把 $p_n$ 送到 $p_n(x) - p_n(y)$，其核恰由不满足 $(k, l)$-钩条件的 Schur 函数张成。Koike–Terada 的普适正交与辛特征标由 $h$ 的行列式定义，二者由 $omega$ 互换，且最高次齐次分量都是 $s_lambda$。此外还有盒补与反变对偶、对称多项式的 Lagrange 插值、有序集合分拆上的偏 Schur 函数、对角导数、稳定 Pieri 规则与圈拟阵的 $Z$-多项式、$t$-Frobenius 分裂算子以及 Lyndon 对称函数等专题。
