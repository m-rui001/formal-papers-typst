== 泛采样离散化与超限直径

设 $(Omega, mu)$ 为概率空间，$I$ 为指标集，$cal(D) = (D_i)_(i in I)$ 是 $Omega$ 上的一族复值可测函数，称为字典。对有限集 $J subset.eq I$，令 $V_J(cal(D))$ 为由 $D_j$（$j in J$）张成的子空间，并记
$ Sigma_v(cal(D)) = union.big_(abs(J) <= v) V_J(cal(D)) $
为 $v$ 项稀疏逼近元的集合。泛离散化寻求一组与被逼近函数无关的采样点，使它们同时恢复整族子空间上的 $L_p$ 范数。

#definition[泛采样离散化][设 $cal(X)$ 是 $Omega$ 上子空间的一个集合，$p >= 1$，$0 < epsilon < 1$。称点 $xi_1, dots, xi_m in Omega$ 给出 $cal(X)$ 的 $epsilon$-精度 $L_p$-泛离散化，若对一切 $V in cal(X)$ 与 $f in V$ 都有
$ (1 - epsilon) norm(f)_(L_p(mu))^p <= 1/m sum_(j=1)^m abs(f(xi_j))^p <= (1 + epsilon) norm(f)_(L_p(mu))^p. $
取 $epsilon = 1/2$ 即得通常意义下的泛离散化；使上式成立的最小 $m$ 称为样本复杂度，记作 $m(cal(X), p)$。]

称字典一致有界，若 $abs(D_i(x)) <= 1$ 对一切 $i in I$ 与 $x in Omega$ 成立。若对任意有限集 $J$ 与系数 $a_j$ 有
$ sum_(j in J) abs(a_j)^2 <= K norm(sum_(j in J) a_j D_j)_(L_2(mu))^2, $
则称其为常数 $K$ 的 Bessel 系；若上式两侧都有比较，即
$ R_1 lr(( sum_(j in J) abs(a_j)^2 ))^(1/2) <= norm(sum_(j in J) a_j D_j)_(L_2(mu)) <= R_2 lr(( sum_(j in J) abs(a_j)^2 ))^(1/2), $
则称其为常数 $R_1, R_2$ 的 Riesz 系，$R_1 = R_2 = K = 1$ 时即为 $L_2(mu)$ 中的标准正交系。把规模为 $m_0$ 的 $(1/4)$-精度离散化循环重复，可得任意规模 $m >= 5 m_0$ 的 $(1/2)$-精度离散化。

#theorem[Dai–Temlyakov 随机 $L_p$-泛离散化][设 $cal(D)$ 是概率空间上有限、可测且一致有界的 Bessel 系，常数为 $K$。若 $1 <= p <= 2$ 且 $0 < epsilon < 1$，则对每个 $u >= 1$ 存在只依赖 $K, p, epsilon, u$ 而与 $abs(I)$ 无关的样本数 $m$，使得独立均匀抽取的 $m$ 个点以正概率给出 $Sigma_u(cal(D))$ 的 $epsilon$-精度 $L_p$-泛离散化；特别地，对 $1$-稀疏逼近元有显式的样本数界。]

#proof[先对 $u$ 项稀疏组合建立 $L_2$ 与 $L_p$ 的 Nikolskii 型不等式，把问题化为 $L_2$ 情形；再用 Maurey 的经验方法估计 $ell_1$ 凸包在 $ell_infinity^m$ 中的覆盖数，并对有限 Rademacher 族作多尺度链式估计与 Giné–Zinn 对称化，以控制随机采样点上的经验过程。]

#theorem[$epsilon$-精度 $L_p$-泛离散化（$p > 2$）][设 $cal(D)$ 是概率空间上有限、可测且一致有界的 Riesz 系，常数为 $R_1, R_2$。若 $2 < p < infinity$ 且 $0 < epsilon < 1$，则对每个 $u >= 1$ 存在只依赖 $R_1, R_2, p, epsilon, u$ 的样本数 $m$ 与点 $xi_1, dots, xi_m in Omega$，给出 $Sigma_u(cal(D))$ 的 $epsilon$-精度 $L_p$-泛离散化。]

#proof[把 $abs(f)^p$ 按二进尺度分层截断并作望远镜求和，在每一层上用 Rademacher 最大值不等式与对称化控制偏差。]

#theorem[Bourgain–Haviv–Regev $L_2$-泛离散化][设 $cal(D)$ 是概率空间上有限、可测且一致有界的标准正交系。则对每个 $0 < epsilon < 1$，存在只依赖 $epsilon$ 的样本数 $m$ 与点 $xi_1, dots, xi_m in Omega$，使这些点给出 $V_I(cal(D))$ 中一切函数的 $epsilon$-精度 $L_2$-泛离散化。]

#proof[给每个原子配上标号并扩充为 $plus.minus 2 D_j$ 与 $plus.minus 2 upright(i) D_j$，考察这些原子的 $k$ 字母词的经验平均。在乘积测度上用 Bernstein–Chernoff 型集中不等式控制每个词的偏差，并同时对所有词作 Maurey 逼近以处理例外集。]

样本复杂度有不可改进的下界：若 $m < u <= abs(I)$，则限制在某个 $u$ 元指标集上的取值算子有非零核，故任何 $m$ 个点都不能给出 $Sigma_u(cal(D))$ 的 $epsilon$-精度 $L_p$-泛离散化。一致有界性同样不可去掉：对任意 $p > 0$ 与 $m$，存在两点概率空间上的可测标准正交系，使任何 $m$ 个点都无法给出所需的泛离散化；Bessel 常数的阈值 $K >= 1$ 在概率空间上也是尖锐的。

#definition[Fekete 直径与超限直径][设 $K subset.eq bb(R)$ 为紧集。对 $n >= 2$，令
$ d_n(K) = sup_(x_1, dots, x_n in K) lr(( product_(1 <= i < j <= n) abs(x_i - x_j) ))^(2/(n(n-1))), $
并约定 $n < 2$ 时 $d_n(K) = 0$。当 $K$ 紧时上确界有限且 $d_n(K)$ 关于 $n$ 单调不增，故极限 $d(K) = lim_(n -> infinity) d_n(K)$ 存在，称为 $K$ 的超限直径（对数容量）。]

记 $tau_n(K)$ 为 $K$ 上首一 $n$ 次多项式的一致范数的下确界。

#theorem[Fekete–Chebyshev 定理][对任意紧集 $K subset.eq bb(R)$ 有 $tau_(m+n)(K) <= tau_m(K) tau_n(K)$，从而 $tau_n(K)^(1/n)$ 收敛，并且
$ lim_(n -> infinity) tau_n(K)^(1/n) = d(K). $
此外，向 $K$ 添加一点不增大超限直径，且 $d(lr([-1, 1])) = 1/2$，更一般地 $d(lr([a, b])) = (b - a)/4$。]

#proof[次乘性由首一多项式的乘积给出，极限的存在性是 Fekete 次乘性引理的直接应用。极限与 $d(K)$ 相等，则由 Fekete 点上的插值与 Chebyshev 多项式零点的交错比较得到。]

现转向整系数多项式的逼近。记 $B(K, bb(Z))$ 为在 $K$ 上一致范数严格小于 $1$ 的整系数多项式全体，它在乘法下封闭。定义小多项式零核 $J_0(K, bb(Z))$ 为 $K$ 中被 $B(K, bb(Z))$ 中每个多项式消去的点，它是闭集；又定义 Fekete 代数核 $J(K, bb(Z))$ 为 $K$ 中所有复共轭根仍落在 $K$ 内的代数整数。Hewitt–Zuckerman 逼近引理断言：$K$ 上每个在 $J_0(K, bb(Z))$ 上为零的连续函数都能被整系数多项式一致逼近，其基础是 $lr([0, 1])$ 上在两端点为零的连续函数的整系数 Bernstein 逼近。Fekete 的包含关系 $J(K, bb(Z)) subset.eq J_0(K, bb(Z))$ 来自共轭范数的整数性：若 $bb(Q)$ 上不可约的首一整系数多项式 $Q$ 与 $P in bb(Z)[X]$ 有公共根，则 $Q divides P$，从而 $P$ 在 $Q$ 的一切复根上为零。

#theorem[Ferguson 代数核定理][设紧集 $K subset.eq bb(R)$ 满足 $d(K) < 1$。则存在次数至少为 $1$ 的首一整系数多项式 $P_0 in B(K, bb(Z))$，并且
$ J_0(K, bb(Z)) = J(K, bb(Z)). $
特别地，代数核是有限集；$K$ 上的连续函数 $f$ 能被整系数多项式一致逼近，当且仅当 $f$ 在代数核上与某个整系数多项式取值一致。]

#proof[由 $d(K) < 1$ 与 Fekete–Chebyshev 定理可构造首一的小整系数多项式；结合共轭范数的整数性与上述可除性引理，两个核相等。有限性来自首一小多项式在代数核上取值的限制，逼近刻画则是 Hewitt–Zuckerman 引理与在有限核上作整系数插值的推论。]

例如 $J(lr([0, 1]), bb(Z)) = lr(\{ 0, 1 \})$，故 $lr([0, 1])$ 上的连续函数可由整系数多项式一致逼近，当且仅当它在 $0$ 与 $1$ 处的取值为整数；$lr([0, 1/2])$ 上条件仅为 $f(0) in bb(Z)$；$lr([1/4, 3/4])$ 的代数核为空。
