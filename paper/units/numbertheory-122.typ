== 互素匹配与半素数筛

设 $n$ 为正整数，记奇数块 $O_n = lr(\{ 1, 3, dots, 2n - 1 \})$。给定整数 $a, b$，我们问是否存在 $n$ 元排列 $sigma$，使每个 $2i + 1$（$0 <= i < n$）都与 $a + b sigma(i)$ 互素。问题的核心是估计每个奇数 $2i+1$ 在任意 $n$ 个连续整数中的互素伙伴数。

#definition[区间互素伙伴数下界][设 $d >= 1$，记 $P$ 为 $d$ 的所有素因子之积，$omega(d)$ 为其个数。在任意 $n$ 个连续整数 $a, a + 1, dots, a + n - 1$ 中，与 $d$ 互素的数的个数至少为
$ L(n, d) = max(b_1 (n, d), b_2 (n, d)), quad b_1 (n, d) = n - sum_(p divides d) floor((n + p - 1) / p), quad b_2 (n, d) = frac(n phi(P), P) - (2^(omega(d)) - 2), $
其中 $d = 1$ 时约定 $b_2 (n, 1) = n$。]

在 $n$ 个连续整数中，$e$ 的倍数个数介于 $floor(n / e)$ 与 $floor((n + e - 1) / e)$ 之间；由此对 $d$ 的素因子作并集估计得 $b_1$，而 $b_2$ 来自容斥原理与欧拉函数公式。

#lemma[阈值匹配准则][设 $alpha, beta$ 为等势有限集，$abs(alpha) = n$，$R subset alpha times beta$。若函数 $ell(x)$ 不超过 $x$ 在 $R$ 下的伙伴数，且对每个 $m < n$ 至少有 $m + 1$ 个 $x in alpha$ 满足 $n - m <= ell(x)$，则存在双射 $f : alpha -> beta$ 使 $(x, f(x)) in R$ 对一切 $x$ 成立。]

#proof[将 $alpha$ 的元素按 $ell$ 从大到小排列并依次选取尚未使用的伙伴；阈值条件保证第 $m + 1$ 步时仍至少有一个可用伙伴，这正是霍尔条件的排序形式。]

#theorem[算术级数上的互素匹配][设 $n$ 为正整数，$a, b$ 为整数，且不存在奇素数 $p <= 2n - 1$ 同时整除 $a$ 与 $b$。则存在 $n$ 元排列 $sigma$，使 $op("gcd")(2i + 1, a + b sigma(i)) = 1$ 对一切 $0 <= i < n$ 成立。特别地，对任意整数 $a$ 存在排列使 $2i + 1$ 与 $a + sigma(i)$ 互素。]

#proof[由中国剩余定理，只需对每个整数平移 $A$ 证明步长为 $1$ 的情形，再拼出一般算术级数的匹配；于是归结为验证：对每个 $m < n$，至少有 $m + 1$ 个 $i$ 满足 $n - m <= L(n, 2i + 1)$。$n < 300$ 的情形逐一验证；$n >= 300$ 时按 $m$ 的范围分为四段：高阈值区 $n <= 2m$ 用初等估计，中阈值区 $n / 16 <= m < n / 2$ 分别以模数 $105$ 与 $3$ 作素数平方筛，小阈值区用素数计数的显式上界（Chebyshev 型估计与阿贝尔求和），余下的渐近区用平移的 Mertens 界与截断 Bonferroni 筛。]

#example[假设的必要性][取 $n = 2, a = b = 3$，则素数 $3 <= 2n - 1$ 同时整除 $a$ 与 $b$，此时 $lr(\{ 1, 3 \})$ 与 $lr(\{ 3, 6 \})$ 无法互素配对；反之取 $n = 2, a = 1, b = 3$，恒等排列给出互素对 $(1, 1)$ 与 $(3, 4)$。]

后半部分讨论平方自由半素数，即两个不同素数之积，以下称为 $E_2$-数。记 $q_0 < q_1 < dots$ 为它们的递增枚举，并定义 $rho$-簇间隙为 $lim inf_(j -> infinity) (q_(j + rho) - q_j)$。Sono 的下界函数 $beta_(N, eta)$ 是示性函数，其支撑由满足 $N^eta < p_1 <= N^(1/2) < p_2$ 的乘积 $p_1 p_2$ 组成，$0 < eta < 1/4$。

#definition[可容许组与 $W$-技巧][整数 $k$-元组 $h_1, dots, h_k$ 称为可容许的，若其各项互异，且对每个素数 $p$，$h_m$ 模 $p$ 的剩余类未占满全部 $p$ 类。置 $W = product_(p <= log log log N) p$；由中国剩余定理，存在 $nu_0$ 使每个 $nu_0 + h_m$ 都与 $W$ 互素。]

对截断尺度 $R = N^(theta/2 - delta)$ 与轮廓函数 $F$（定义在标准单纯形 $cal(R)_k$ 上），Maynard–Selberg 权 $w_n$ 由 $k$ 元除数系数给出。筛和定义为
$ S(N, rho) = sum_(N <= n < 2N, n equiv nu_0 mod W) lr(( sum_(m = 1)^k beta_(N, eta)(n + h_m) - rho )) w_n. $
其归一化因子为 $frac(2, theta - 2 delta) frac(phi(W)^k N (log R)^k, W^(k + 1))$。记 $I_k (F)$ 为 $F^2$ 在 $cal(R)_k$ 上的积分，$A_m$ 为沿第 $m$ 个坐标的纤维积分，$B_(m, xi)$ 为其仿射变换后的对应物，并由它们定义泛函 $J_k^(m)$、$L_(k, 0)^(m)$、$M_(k, 0)^(m)$。

#theorem[半素数筛的渐近公式][设 $h$ 为可容许 $k$-元组，$0 < 2 delta < theta$，$0 < eta < 1/4$。在素数分布的 Bombieri–Vinogradov 假设下，记 $theta' = theta - 2 delta$，则当 $N -> infinity$ 时，归一化的筛和趋于
$ frac(theta', 2) (1 - rho) I_k (F) + sum_(m = 1)^k lr(( - theta' L_(k, 0)^(m) (F) + frac((theta')^2, 4) log frac(1 - eta, eta) J_k^(m) (F) + M_(k, 0)^(m) (F) )). $
该假设对一切 $theta <= 1/2$ 无条件成立，故此时结论同样无条件成立。]

#proof[将 $S(N, rho)$ 精确分解为 $sum_m S_2^(m) - rho S_1$，再按除数分解把每个 $S_2^(m)$ 拆成 $S_(2, A)^(m) + 2 S_(2, A B)^(m) + S_(2, B)^(m)$。误差项由 Bombieri–Vinogradov 型分布估计控制，主项则经多维 Selberg 筛的双线性对角化化为黎曼–斯蒂尔杰斯积分，并归结为上述泛函；其中关键的解析输入是平方自由互素欧拉函数倒数和的一致估计 $sum_(u <= x, mu(u)^2 = 1, (u, W) = 1) 1 / phi(u) = frac(phi(W), W) log x + O(d(W)(1 + log W) + 1)$。]

#corollary[簇和的正性][若上述极限的系数严格为正，则对充分大的 $N$ 有 $S(N, rho) > 0$，即存在 $N <= n < 2N$ 使 $n + h_1, dots, n + h_k$ 中至少有 $rho + 1$ 个 $E_2$-数。]

反之，可容许性不可省去：相邻对 $(0, 1)$ 模 $2$ 占满两个剩余类，因而不存在 $nu_0$ 使 $nu_0$ 与 $nu_0 + 1$ 同时为奇数。
