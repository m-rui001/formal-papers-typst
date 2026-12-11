== 加权序列空间及其对偶

设 $\io t a$ 为指标集，$w : \io t a -> bb(R)$ 满足 $w_i > 0$，$X$ 为赋范加法交换群。对 $p in [0, infinity]$，加权序列空间 $ell^p_w(iota, X)$ 由所有使 $(w_i norm(f_i))_(i in iota) in ell^p$ 的族 $f : iota -> X$ 组成，范数即该加权范数列的 $ell^p$ 范数。构造时不要求 $X$ 上有实数数乘：先在每个坐标上把范数换成 $r norm(x)$（$r > 0$），再取依坐标的 $ell^p$ 空间。于是 $norm(f) = sup_i w_i norm(f_i)$（$p = infinity$），$norm(f) = sum_i w_i norm(f_i)$（$p = 1$），而对 $0 < p < infinity$ 有 $sum_i (w_i norm(f_i))^p = norm(f)^p$。逐坐标的加法、数乘与有限和按定义成立，坐标求值算子连续且范数不超过 $w_i^(-1)$。

#definition[加权零序列空间][对严格正权 $w$，$c_0(w, X)$ 是所有满足 $w_i norm(f_i) -> 0$（沿余有限滤子）的族 $f : iota -> X$ 构成的空间，范数为 $sup_i w_i norm(f_i)$。]

若两组权满足 $w_(1, i) <= C w_(2, i)$（$C >= 0$），则恒等映射给出连续线性包含 $ell^p_(w_2) -> ell^p_(w_1)$，其算子范数不超过 $C$。给定每个坐标上的闭子空间 $V_i$，逐坐标落在 $V_i$ 中的元素构成闭子空间，$X$ 完备时它也完备；支撑在集合 $S subset iota$ 内的元素同样构成闭子空间。$p != 0$ 时有逐坐标估计 $norm(f_i) <= norm(f) / w_i$。

$c_0(w, X)$ 等距嵌入 $ell^infinity_w(iota, X)$，单坐标向量 $e_i (x)$ 的范数恰为 $w_i norm(x)$，且每个元素有无条件坐标展开 $f = sum_i e_i (f_i)$。若 $X$ 非平凡，则坐标求值算子的范数恰为 $w_i^(-1)$。

#theorem[坐标伸缩等距同构][设 $1 <= p$，$X$ 为赋范空间。映射 $f mapsto (i mapsto w_i f_i)$ 是 $ell^p_w(iota, X)$ 到无加权 Bochner 空间 $ell^p(iota, X)$ 的线性等距同构。]

#proof[范数逐坐标相同，故该映射及其逆 $g mapsto (i mapsto w_i^(-1) g_i)$ 都保范且线性。]

由此，$p <= q$ 时有压缩的连续线性包含 $ell^p_w subset.eq ell^q_w$；$p != infinity$ 时有限支撑序列在 $ell^p_w$ 中稠密，$1 <= q <= p < infinity$ 时 $ell^q_w$ 在 $ell^p_w$ 中稠密。若 $p, q$ 为共轭指数且 $q != infinity$，则 Hölder 配对 $(a, x) mapsto sum_i a_i x_i$ 给出等距同构 $ell^p_(w^(-1))(iota, bb(K)) tilde.equiv (ell^q_w(iota, bb(K)))^*$，其 Bochner 形式把标量换成 $X^*$。特别地 $c_0(w, bb(K))^* tilde.equiv ell^1_(w^(-1))(iota, bb(K))$，且 $norm(Lambda) = sum_i w_i^(-1) norm(Lambda(e_i(1)))$。

对角共轭 $A mapsto (s_n A_(n k) / r_k)$ 把 $c_0(r) -> c_0(s)$ 的矩阵算子化为 $c_0 -> c_0$ 的矩阵算子。矩阵 $A$ 属于类 $(c_0(r), ell^infinity(s))$ 当且仅当加权行和 $sum_k s_n norm(A_(n k)) / r_k$ 对 $n$ 一致有界；它属于 $(c_0(r), c_0(s))$ 当且仅当还满足每列 $s_n norm(A_(n k)) -> 0$。相应算子的范数等于这些行和的上确界，其非紧性测度为行和的 $lim sup$，而算子紧当且仅当行和趋于零。

例如取权 $w_n = (n + 1)^(-1)$，则无界序列 $n mapsto sqrt(n + 1)$ 属于 $c_0(w, bb(C))$，却既不属于 $c_0$ 也不属于 $ell^infinity$，说明加权与不加权的零序列空间并不一致。

当 $X$ 是 $bb(K)$（$bb(R)$ 或 $bb(C)$）上的内积空间时，$ell^2_w(iota, X)$ 是内积空间，$chevron.l f, g chevron.r = sum_i w_i^2 chevron.l f_i, g_i chevron.r$，$X$ 完备时它是 Hilbert 空间。标量情形下 $u_i = w_i^(-1) e_i(1)$ 构成标准正交基，$f = sum_i (w_i f_i) u_i$ 无条件收敛。

#proposition[广义加权离散 Hardy 不等式][设 $lambda_n > 0$，$g_n > 0$（$n >= 1$），并令
$ w_n = 1/lambda_n + 1/lambda_(n+1) - g_(n-1)/(lambda_n g_n) - g_(n+1)/(lambda_(n+1) g_n) $。
则对所有紧支撑且 $A_0 = 0$ 的序列 $A$，有 $ sum_n w_(n+1) norm(A_(n+1))^2 <= sum_n norm(A_(n+1) - A_n)^2 / lambda_(n+1) $。]

#proof[在有限时域上把两边之差写成平方和加边界项；当 $A_N = 0$ 或 $g$ 单调时边界项非负，再令 $N -> infinity$。]

对幂权 $g_n = n^beta$，$0 < beta < 1$ 且 $lambda$ 不减时，$w_n$ 有严格二次下界 $beta(1-beta)/(2n^2) (1/lambda_n + 1/lambda_(n+1))$；其最优性由趋于常值的截断族给出。

#definition[实心、单调与完美序列空间][设 $bb(K)$ 为赋范域，$X subset.eq bb(N) -> bb(K)$。称 $X$ 实心，若 $x in X$ 且 $norm(a_k) <= 1$ 时 $(a_k x_k) in X$；称 $X$ 单调，若对任意 $s subset bb(N)$，$x$ 在 $s$ 上的坐标限制仍属于 $X$。其 $alpha$-对偶为 $X^alpha = lr(\{ a | forall x in X, (a_k x_k) in ell^1 \})$；若 $X^(alpha alpha) = X$，则称 $X$ 完美。]

每个 $alpha$-对偶都实心且完美，$X subset.eq X^(alpha alpha)$，且取 $alpha$-对偶反序；完美蕴含实心，实心蕴含单调（$norm(1) = 1$ 时）。$ell^infinity$ 实心，而收敛序列空间 $c$ 不单调。在乘子语言下 $X^alpha = M(X, ell^1)$、$X^gamma = M(X, "bs")$；差分矩阵与前缀和矩阵互为三角逆，$"bs"^gamma$ 恰为有界变差序列空间 $"bv"$，一般三角矩阵域的乘子对偶由共轭对角矩阵给出。

#theorem[双边加权移位的混合性][设 $E$ 为以 $(e_j)_(j in bb(Z))$ 为标准双边基的 Fréchet 序列空间，$B_w$ 为可逆的双边加权后向移位。则 $B_w$ 拓扑混合当且仅当对每个 $j in bb(Z)$，$B_w^n e_j -> 0$ 且 $(B_w^(-1))^n e_j -> 0$（$n -> infinity$）。]

#proof[必要性由混合性作用于单个基向量得到；充分性先用基的稠密性把收敛推广到任意向量，再作平移与有限线性组合。]

若上述收敛只沿某严格递增子列成立，则 $B_w$ 拓扑传递，$E$ 可分时 $B_w$ 超循环。应用于 $c_0(bb(Z), bb(K))$ 与 $ell^p(bb(Z), bb(K))$（$1 <= p < infinity$ 时可分）：权有界且远离零时 $B_w$ 可逆，且 $norm(B_w^n e_j) = product_(i=0)^(n-1) norm(w_(j - n + i + 1))$。
