== 对称群的整系数 Specht 模、模情形与特征标估计

设 $R$ 为交换环，$mu tack.r n$，以 $D(mu)$ 记其 Young 图，$m_i(mu)$ 记 $D(mu)$ 中长度为 $i$ 的行的条数；这些重数完全确定 Young 图。置换模 $M_R^mu$ 是以 $mu$-tabloid 为基的自由 $R$-模，$frak(S)_n$ 以标准方式作用。对 $mu$-形的 Young 表 $t$，令 $C(t)$ 为保持 $t$ 的各列的置换群，并置
$ e_t = sum_(sigma in C(t)) op("sgn")(sigma) sigma dot lr(\{ t \}) . $
Specht 模 $S_R^mu$ 是由全体 $e_t$ 张成的 $R[frak(S)_n]$-子模。

#definition[标准 tabloid][] 若 $t$ 的各行自左向右递增、各列自上向下递增，则称 $e_t$ 为标准 tabloid；记 $f^mu$ 为 $mu$-形标准 Young 表的个数。

#theorem[整系数整理与标准基][] 对任意交换环 $R$，Garnir 关系及其无除法的改写给出直化算法：每个 tabloid 都是标准 tabloid 的 $R$-线性组合，而标准 tabloid 在 $R$ 上线性无关。因此它们构成 $S_R^mu$ 的 $R$-基；在满足强秩条件的环上，$S_R^mu$ 的秩为 $f^mu$。若 $R -> S$ 是环同态，则有典范的 $frak(S)_n$-等变同构 $S times.o_R S_R^mu tilde.eq S_S^mu$，它把 $1 times.o e_t$ 送到 $e_t$。

#proof[Garnir 关系的整系数形式断言：当 $X$ 的标签全落在长度不超过 $r$ 的列中且 $r < abs(X)$ 时，反对称化算子零化 $e_t$。反复使用该关系即可把任意 tabloid 直化，而 James 的引理 $b_t dot v = lr(chevron.l e_t, v chevron.r) dot e_t$ 给出线性无关性。]

#theorem[James 子模定理][] 设 $k$ 为任意特征的域。在 $M_k^mu$ 上有 $frak(S)_n$-不变的 对称双线性型，使得对每个 $t$ 成立上述 James 引理。则 $M_k^mu$ 的每个子表示 $U$ 或者包含 $S_k^mu$，或者含于 $S_k^mu$ 的正交补。特别地，$S_k^mu$ 的每个真子表示都含于根 $op("rad")(S_k^mu) = S_k^mu inter (S_k^mu)^perp$；当该根不等于 $S_k^mu$ 时，它是唯一的极大子表示，商 $D^mu = S_k^mu / op("rad")(S_k^mu)$ 是单模。特征零时 $S_k^mu$ 本身是单模。

#proof[若 $lambda$ 不支配 $mu$，则支配引理说明 $b_t$ 零化整个 $M_R^mu$。把 $U$ 中元素按标准 tabloid 展开，取其最低的非零项即可判断 $U$ 落在哪一侧。]

#theorem[模情形的单模分类][] 设 $k$ 为特征 $p$ 的域，$p$ 为素数。若 $mu$ 是 $p$-核，则 $S_k^mu$ 是单且投射的 $k[frak(S)_n]$-模。一般地，$k[frak(S)_n]$ 的单模同构类由 $p$-正则分拆（即每个部件重数小于 $p$ 的分拆）标记，Glaisher 的 $p$-进双射把 $p$-正则分拆对应到不含被 $p$ 整除的部件的分拆；相应的重数为一的结论亦成立。

#proof[取剩余域为 $k$ 的离散赋值环 $R$。若有限生成自由 $R[frak(S)_n]$-格 $L$ 的一般纤维同构于 $S_K^mu$，则 $L / frak(m)_R L$ 与 $k times.o_R L$ 同构；$p$-核的钩长乘积不被 $p$ 整除，故约化模单且投射，而 Brauer–Nesbitt 的格不变性说明合成因子重数与格的选取无关。]

对类函数 $chi$ 与方阵 $A in M_n(R)$，定义 $chi$-immanant
$ "Imm"_chi(A) = sum_(sigma in frak(S)_n) chi(sigma) product_(i=1)^n A_(sigma(i), i) ; $
它对 $chi$ 是 $R$-线性的、$n$ 次齐次的，转置把 $chi$ 换成 $sigma mapsto chi(sigma^(-1))$，而当 $chi$ 共轭不变时它对行列的同时置换不变。取 $chi = chi^mu$ 得 Specht immanant：$mu = (n)$ 时是积和式，$mu = (1^n)$ 时是行列式。取钩形分拆得第 $k$ 个钩 immanant $"Imm"_k$，Merris–Watkins 递推把 $"Imm"_k(B) + "Imm"_(k-1)(B)$ 写成对 $(k-1)$ 阶主子阵的积和式与行列式之积的交错和。

在任意交换 $bb(Q)$-代数 $K$ 上，$z_mu = frac(f^mu, n!) sum_(sigma in frak(S)_n) chi^mu(sigma) sigma$ 是 $K[frak(S)_n]$ 的中心幂等元，满足 $z_mu z_nu = delta_(mu, nu) z_mu$ 与 $sum_(mu tack.r n) z_mu = 1$，并在 $S^nu$ 上按 $delta_(mu, nu)$ 作用。取 $N = (r-1)(c-1)+1$，则每个 $mu tack.r N$ 的首列长度不小于 $r$ 或首行长度不小于 $c$，于是 $1$ 被分解为两个相应的中心幂等元之和。

以 Young 图为基的有限支集函数 $P = sum_rho P_rho e_rho$ 称为特征多项式，它在置换 $sigma$ 处的取值由循环型 Young 图给出。Macdonald 的转移系数 $F^lambda_rho$ 在 $abs(rho) > abs(lambda)$ 时为零，于是 $P_lambda = sum_(abs(rho) <= abs(lambda)) F^lambda_rho e_rho$ 的加权次数恰为 $abs(lambda)$；相应的单变量维数多项式 $g_lambda(X) = sum_b F^lambda_((1^b)) binom(X, b)$ 的次数恰为 $abs(lambda)$，首项系数为 $f^lambda / abs(lambda)!$。

群代数中 $J_k = sum_(i < k) (i thin k)$ 两两交换。令 $T_n = sum_(u < v) (u thin v)$，则 $T_n$ 在 $S^lambda$ 上按总含量 $c(lambda) = sum_((i, j) in D(lambda)) (j - i)$ 数量作用，Frobenius 的换位公式为 $frac(chi^lambda((u thin v)), f^lambda) = frac(c(lambda), binom(n, 2))$。

#theorem[Roichman 特征标比值界][] 记 $tilde(chi)^mu(sigma) = chi^mu(sigma) / chi^mu(1)$。存在与 $n$ 无关的常数 $c > 0$ 与 $q in (0,1)$，使得对一切 $n >= 5$、$mu tack.r n$ 与 $sigma in frak(S)_n$，$abs(tilde(chi)^mu(sigma))$ 有一个随 $sigma$ 的支撑大小指数衰减的上界。

#proof[把 $sigma$ 的非平凡循环长度排成序列，对 $mu$ 的大小作强归纳。Murnaghan–Nakayama 规则把 $abs(chi^mu(sigma))$ 控制在迭代 rim-hook 权重之下；主体区域用角概率的矩形上界与双角单调性得到单步衰减，边缘区域用 abacus 的分裂不等式，有限范围则直接验证。]

结合 Giambelli 行列式与钩特征标的 1-盒、2-盒 Murnaghan–Nakayama 分支，Larsen–Shalev 的错排界断言：对任意 $epsilon > 0$，存在 $N$ 使 $n >= N$ 时对一切 $mu tack.r n$ 与错排 $sigma$ 有 $abs(chi^mu(sigma)) <= chi^mu(1)^(1/2 + epsilon)$。

#theorem[Plethysm 的 Schur 展开与 Hermite 互反][] 对任意交换半环上的有限字母表，
$ h_d[h_k] = sum_(lambda tack.r d k) p_lambda^(d, k) s_lambda , $
其中 $p_lambda^(d, k)$ 是 $op("Sym")^d(op("Sym")^k(bb(C)^n))$ 中 Weyl 模 $bb(S)^lambda(bb(C)^n)$ 的重数，当 $n$ 不小于 $lambda$ 的行数时与 $n$ 无关。若 $mu$ 至多两行，则 $p_mu^(d, k) = p_mu^(k, d)$，且 $p_mu^(a, b) = g_((b^a), (b^a), mu)$。

#proof[在 $bb(Z)$ 上把 $h_d[h_k]$ 乘以交错式 $a_delta$，用 Jacobi 双交错式提取系数即得整数系数 $p_lambda^(d, k)$；它与重数的等同来自对角环面特征与完全可约性。两行情形由盒图的双射与 Cayley–Sylvester 公式给出，Hermite 互反则是两变量恒等式 $h_d[h_k](X_0, X_1) = h_k[h_d](X_0, X_1)$ 的表示论形式。]

以 $p_r(a, b)$ 记含于 $a times b$ 矩形中的 $r$ 个方格的 Young 图个数，Vallejo–Macdonald 公式给出 $g_((b^a), (b^a), (a b - r, r)) = p_r(a, b) - p_(r-1)(a, b)$，而 Sylvester 的单峰性断言当 $2 r <= a b$ 时 $p_(r-1)(a, b) <= p_r(a, b)$。若 $mu$ 的各部件互异，则对角收缩 $S^mu times.o S^mu -> M^mu$ 在 $bb(Q)$ 上满射并可等变分裂，因而当 $nu$ 支配 $mu$ 时 $g_(mu, mu, nu) > 0$。

最后看几个具体情形。全删置换模 $V_m(K) = U_m(K) / (U_m(K) inter D_m(K))$ 在 $m >= 3$ 时对任意域 $K$ 不可约；当 $m >= 5$ 时，$rho(sigma) - upright("id")$ 的秩为 $1$ 当且仅当 $sigma$ 是换位。$frak(S)_3$ 的中心幂等元有显式公式 $z_((3)) = frac(1, 6) sum_sigma sigma$、$z_((1,1,1)) = frac(1, 6) sum_sigma op("sgn")(sigma) sigma$ 与 $z_((2,1)) = 1 - frac(1, 3)(1 + c + c^(-1))$，故特征零的表示分解为平凡、符号与标准等型分量之直和。随机换位游走的 Diaconis–Shahshahani 上界由 Plancherel 界的中心形式与 Fourier 乘子 $theta(lambda) = frac(n + 2 c(lambda), n^2)$ 的谱隙估计给出；而 $n = 4$ 时 $mu = (2, 2)$ 在双换位处取到比值 $1$，说明 Roichman 界中的 $n >= 5$ 不能减弱。
