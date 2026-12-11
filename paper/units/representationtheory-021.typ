== 对称群的表示：Specht 模、Garnir 呈现与 Plancherel 测度

设 $n$ 为自然数，$S_n$ 为 $n$ 个字母上的对称群。对分拆 $lambda tack.r n$，记 $D(lambda)$ 为其 Young 图，$lambda^t$ 为共轭分拆，$f^lambda$ 为形状 $D(lambda)$ 的标准 Young 表个数，$chi^lambda$ 为 Specht 特征标。把 $1, dots, n$ 填入 $D(lambda)$ 的格子得到 $lambda$-表，各列自上而下递增的表称为列严格表。设 $R$ 为交换环，以全体 $lambda$-表为基的自由 $R$-模模去关系 $[t] + [(x y) t]$（$x != y$ 位于 $t$ 的同一列）所得的商模 $M^lambda_R$ 称为列牌空间，其元素 $[t]$ 称为列牌，$S_n$ 以重标号作用于其上。列牌空间由列严格表自由生成：$[t] mapsto op("sgn")(sigma_t) t$ 是线性同构，其中 $sigma_t$ 把 $t$ 的各列排成递增，故在域上其维数等于列严格表的个数。

#definition[Garnir 关系][记 $lambda_c$ 为第 $c$ 列的长度。给定相邻两列 $c, c+1$ 与 $1 <= k <= lambda_(c+1)$，Fulton 的 Garnir 元为
$ g^t_(c,k) = [t] - sum_(I) [sigma_I t], $
其中 $I$ 取遍第 $c$ 列中 $k$ 个格子的集合，$sigma_I$ 交换 $I$ 与第 $c+1$ 列最上面的 $k$ 个格子并保持竖直次序。由所有 Garnir 元生成的子模记为 $G^lambda_R$，只由 $k = 1$ 的 Garnir 元生成的子模记为 $G^(lambda, "min")_R$；二者都是 $S_n$-子表示。]

#theorem[Garnir 呈现][设 $k$ 为特征零的域，$Psi : M^lambda_k arrow.r.twohead S^lambda_k$ 为把列牌 $[t]$ 送到多牌 $e_t$ 的典范满射。则
$ ker Psi = G^(lambda, "min")_k = G^lambda_k, quad M^lambda_k / G^lambda_k tilde.eq S^lambda_k. $]

#proof[列置换把 $[t]$ 变为带符号的同一列牌，故 Garnir 元属于 $Psi$ 的核。反过来对 $k$ 归纳，把 $k$ 个格子的交换拆成极小交换的组合，即得每个 Garnir 元属于 $G^(lambda, "min")_k$，而核中任意关系由列关系与 Garnir 元生成。]

在特征为零或 $d < op("char")(F)$ 的域 $F$ 上，$d!$ 可逆，群代数 $F[S_d]$ 半单。

#theorem[Specht 块中心幂等元][对每个 $lambda tack.r d$，令
$ e_lambda = f^lambda / d! sum_(sigma in S_d) chi^lambda(sigma) sigma in F[S_d]. $
则 $e_lambda in Z(F[S_d])$，$e_lambda^2 = e_lambda$，当 $lambda != mu$ 时 $e_lambda e_mu = 0$，且 $sum_(lambda tack.r d) e_lambda = 1$。它在 $S^lambda$ 上作用为恒等，在其余 Specht 模上为零。]

#proof[展开乘积并用不可约特征标的正交关系，即得幂等性与正交性，完备性则由特征标表的完备性给出。由此推出 Specht 模在 $F$ 上不可约且自同态空间一维，不同分拆给出互不等价的表示，每个不可约表示恰为某个 Specht 模。]

对任意表示 $rho$，$rho(e_lambda)$ 的像 $V_lambda$ 是 $lambda$-同型分量，$V$ 分解为各 $V_lambda$ 的直和，且 $dim_F V_lambda = m_lambda dim_F S^lambda$，其中 $m_lambda = dim_F op("Hom")_(F[S_d])(S^lambda, V)$ 是重数。正则表示中 $S^lambda$ 的重数为 $f^lambda$，其同型分量维数为 $(f^lambda)^2$；对子群 $H <= S_d$，$S^lambda$ 的不变空间维数等于它在置换表示 $F[S_d / H]$ 中的重数。

#theorem[分支、Pieri 与 Littlewood–Richardson 规则][记 $iota_n : S_n arrow.r.hook S_(n+1)$ 为固定末点的嵌入。对 $lambda tack.r n+1$，
$ chi^lambda(iota_n(sigma)) = sum_(mu tack.r n, mu subset.eq lambda) chi^mu(sigma), $
即限制到 $S_n$ 后 $S^lambda$ 是各 $S^mu$（$mu subset.eq lambda$）的无重数直和；对偶地，$S^mu$ 沿 $iota_n(S_n)$ 的诱导是各 $S^lambda$（$mu subset.eq lambda$，$lambda tack.r n+1$）的无重数直和。若 $lambda tack.r a$，$mu tack.r b$，则 $S^lambda$ 与 $S^mu$ 的外张量诱导的特征标为 $sum_(nu tack.r a+b) c^nu_(lambda mu) chi^nu$；当 $mu = (b)$ 时只有使 $D(nu) without D(lambda)$ 为水平条带的 $nu$ 出现。]

#proof[第一式由 $S_n$ 上特征标的正交关系计算重数得到，第二式是其 Frobenius 互反对偶。外诱导乘积在 Frobenius 特征映射下对应于 Schur 函数的乘积，故由 Littlewood–Richardson 规则与 Pieri 规则给出末一断言。]

作为组合推论，Young 格是微分偏序集：$mu, nu tack.r m+1$ 的共同上覆盖数比共同下覆盖数多 1，并且 $f^lambda = sum_(c in cal(C)(lambda)) f^(lambda without c)$，$(n+1) f^mu = sum_(c in cal(A)(mu)) f^(mu union c)$，其中 $cal(C)$ 与 $cal(A)$ 分别为可去角格与可添格。

#theorem[全正交性与交错群上的限制][复 Specht 表示可在实数域上实现，故每个 $chi^lambda$ 的 Frobenius–Schur 指标为 1，$S_n$ 全正交；等价地，满足 $sigma^2 = 1$ 的置换个数等于 $sum_(lambda tack.r n) f^lambda$。限制 $S^lambda$ 到交错群 $A_n$ 不可约，当且仅当 $lambda != lambda^t$ 或 $n <= 1$；若 $lambda = lambda^t$ 且 $n >= 2$，则该限制分裂为两个互不同构的不可约模，且 $f^lambda$ 为偶数。]

#proof[有理 Specht 模给出实形式，Frobenius–Schur 判据于是给出指标为 1；对合计数由特征标展开 $sum_lambda f^lambda chi^lambda(sigma)$ 等于满足 $tau^2 = sigma$ 的置换个数这一事实取 $sigma = 1$ 得到。限制情形用符号特征扭曲把 $S^lambda$ 变为 $S^(lambda^t)$，再由 Clifford 理论判断分裂。]

模表示方面，若域的特征不整除 $|alpha|$ 且 $|alpha| >= 4$，则交错群 $A_alpha$ 在 $F[alpha]$ 中的增广子表示不可约，维数为 $|alpha| - 1$。

Jucys–Murphy 元 $J_k = sum_(i < k) (i k)$ 满足 $J_(k+1) s_k = s_k J_k + 1$，其对称多项式位于群代数中心。在 Young 正交实现中，$J_k$ 在标准表 $T$ 对应的基向量上按数 $k$ 所在格子的内容 $c(T^(-1)(k))$ 作用，从而给出 Gelfand–Tsetlin 标准正交特征基；全对换之和 $sum_k J_k$ 在 $S^lambda$ 上按总内容 $kappa(lambda)$ 作用。

#corollary[钩形表示、Stanley 生成函数与 Plancherel 测度][对钩形分拆有 $dim S^((n-k, 1^k)) = binom(n-1, k)$ 与 $chi^((n-k, 1^k))((n)) = (-1)^k$，非钩形分拆在 $n$-轮换上取零；对任意交换环、$rho tack.r n$，
$ (1 - X) sum_(s=0)^(n-1) chi^((n-s, 1^s))(rho) (-X)^s = product_(q in rho) (1 - X^q), $
故标准表示的外幂满足 $and.big^k S^((n-1, 1)) tilde.eq S^((n-k, 1^k))$。又 $sum_(lambda tack.r n) (f^lambda)^2 = n!$，于是权 $mu_("Pl")(lambda) = (f^lambda)^2 / n!$ 给出 Young 图上的概率测度，而 RSK 把 $S_n$ 上的均匀分布推前为该测度。]

#proof[钩形维数是钩长公式的特例，生成函数由 Murnaghan–Nakayama 规则逐个轮换剥离得到，外幂的断言则是它的特征标推论。平方和恒等式来自群代数的半单分解；RSK 中形状为 $lambda$ 的置换恰有 $(f^lambda)^2$ 个。]
