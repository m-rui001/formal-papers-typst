== 整数分拆与置换的枚举分析

设 $n$ 为非负整数。$n$ 的整数分拆是部件之和为 $n$ 的正整数不增多重集，记 $p(n)$ 为分拆数，$f_k (lambda)$ 为部件 $k$ 在分拆 $lambda$ 中的重数。对 $t>0$，Euler 乘积 $Z(t) = product_(k>=1) (1 - e^{-t k})^{-1}$ 收敛且为正。

#definition[Boltzmann 测度][对 $t>0$，以权重 $e^{-t abs(lambda)} / Z(t)$ 在全体分拆上定义概率测度 $bb(P)_t$；以权重 $p(n)^{-1}$ 在 $n$ 的分拆上定义均匀测度。]

#theorem[部件重数的独立性与精确条件化][设 $t>0$。在 $bb(P)_t$ 下，$(f_k)_(k>=1)$ 相互独立，$f_k$ 服从参数为 $1 - e^{-t k}$ 的几何分布，且对任意实数列 $alpha(k)$ 有
$ bb(E)_t [e^{i sum_k alpha(k) f_k}] = product_(k>=1) (1 - e^{-t k}) / (1 - e^{-t k} e^{i alpha(k)}) . $
把 $bb(P)_t$ 条件于大小为 $n$ 的事件并拉回到 $n$ 的分拆，所得恰为均匀测度，与 $t$ 无关。]

#proof[按部件展开 Euler 乘积即得独立性与特征函数乘积；条件化概率由 Euler 恒等式 $sum_n p(n) e^{-t n} = Z(t)$ 约去 $e^{-t n}$ 得到，格点 Fourier 反演给出其积分形式。]

记 $S_k (n) = sum_(lambda tack.r n) f_k (lambda)$，$g_k (lambda)$ 为 $lambda$ 中重数至少为 $k$ 的不同部件的个数。Fine–Stanley 恒等式断言 $S_k (n) = sum_(lambda tack.r n) g_k (lambda)$，其证明是把 $m$ 个 $k$ 与 $k$ 个 $m$ 互换的对合；同一对合给出 $S_k (n) = sum_(1<=m<=n/k) p(n - m k)$，而 $sum_(k=1)^n k S_k (n) = n p(n)$。

若 $A subset bb(N)$，记 $p_A (n)$ 为部件全在 $A$ 中的分拆数，$p_k (n)$ 为恰有 $k$ 个部件的分拆数。当 $A without {0}$ 与 $B without {0}$ 不交时，$p_(A union B) (n) = sum_(j=0)^n p_A (j) p_B (n-j)$。若 $m$ 是 $A without {0}$ 的元素个数，则初段极值性给出 $p_A (n) <= p_(lr({1,dots,m})) (n)$，而 $p_(lr({1,dots,k})) (n) = p_k (n+k)$。定长分拆满足二项式夹逼
$ binom(n-1, k-1) <= k! p_k (n) <= binom(n + binom(k,2) - 1, k-1) ， $
这是把分拆分别映为弱合成与正合成的结果。初段计数的 Szekeres 型与 Dixmier–Nicolas 型对数渐近也成立。

不含部件 $1$ 的分拆数 $p_1 (n)$ 满足 $p(n+1) = p(n) + p_1 (n+1)$，故 $p$ 在 $n>=1$ 上严格递增，且 $(1-X) sum_n p(n) X^n = sum_n p_1 (n) X^n = product_(k>=2) (1-X^k)^{-1}$。Sun 猜想断言 $n>1$ 时 $p(n)$ 不是完全幂；对素数指数成立即推出全部情形，偶数指数情形归约到平方情形。关于 $6$-正则分拆数与互异分拆数的截断线性不等式猜想亦已获证。

解析方面，在单位圆盘内 $sum_n p(n) z^n = exp(L_1 (z))$，其中 $L_1 (z) = sum_(m>=1) sigma_1 (m) z^m / m$；沿圆周 $|z|=r<1$ 的三阶导数有 $(1-r)^{-4}$ 量级的统一界，由此得到 $p(m) r^m$ 的圆积分表示。又 $log Z(t) = sum_(k>=1) -log(1 - e^{-t k})$。

#theorem[弱 Hardy–Ramanujan 渐近与鞍点][对一切 $n$ 有 $p(n) <= exp(pi sqrt(2n/3))$，且 $log p(n) tilde.eq pi sqrt(2n/3)$。若 $t_n > 0$ 是 $mu(t_n) = n$ 的唯一正解，其中 $mu(t) = sum_(k>=1) k / (e^{t k} - 1)$，则 $t_n tilde.eq pi / sqrt(6n)$，并且存在常数 $C$ 使 $p(n-s)/p(n) <= C e^{-s pi / sqrt(6n)}$ 对 $0<=s<=n$ 一致成立。]

#proof[对核 $-log(1-e^{-x})$ 作 Riemann 和估计得 $t log Z(t) -> pi^2/6$，再由 $p(n) e^{-t n} <= Z(t)$ 取 $t=t_n$ 并代入 $mu$ 与方差的小参数渐近；圆周上的 $L^1$ 估计给出比值界。]

$t$ 色分拆数有相对误差 $O(m^{-1/2})$ 的鞍点主项，其 $t=1$ 的特例即 $p(n) tilde.eq exp(pi sqrt(2n/3)) / (4 sqrt(3) n)$。

置换方面，长度为 $n$ 的次越函数（位置 $i$ 的取值不超过 $i$）共有 $n!$ 个，并经递归构造与 $frak(S)_n$ 双射；最大编码对应恒等置换，最小编码对应循环移位。对全序集上的序列 $X$，洗牌上升序列数 $upright("SUS")(X)$ 等于贪心耐心排序产生的堆数，也等于把 $X$ 分成保序上升链所需的最少条数。

#lemma[记录数与耐心排序][均匀随机置换的左起最小值个数的期望为调和数 $H_n$；任一置换的左起最小值个数不超过其 $upright("SUS")$，故 $bb(E)[upright("SUS")] >= H_n$。]

#proof[按末位取值分解置换得到记录数的递推；对堆顶表证明单步支配不变式，即得贪心轨迹支配任意上升链分解的链签名。]

翻转每个极大递减段得到 pop-stack 排序：它在无重复序列上保持非逆序对，值逆序数严格下降，故至多 $n(n-1)/2$ 步到达恒等置换。有限字母表的排名之间的 Ulam 距离为元素个数减去最长公共子序列长度，它等于插入删除编辑距离的一半并满足三角不等式；循环分块构造把 Ulam 中位数的最优值转为中心半径的最优值。

峰集的可容许性由如下条件刻画：$S$ 可容许当且仅当对每个 $s in S$ 有 $2 op("card") lr(\{ p in S | p <= s \}) + 1 <= op("card") lr(\{ x in X | x <= s \})$；在 $lr([1,n])$ 上此类集合共 $binom(n-1, floor((n-1)/2))$ 个。Stirling 置换中最大字母的两次出现必相邻，插入一对相邻的最大字母给出递推双射，故其个数为 $product_(k<n) (2k+1)$；每个字母出现 $m$ 次的推广给出 $product_(k<n) (m k + 1)$，并由此得到相应 Eulerian 数的递推。

在有限支撑整数置换群上，Bruhat 秩函数 $k_w (p,q) = op("card") lr(\{ a <= p | w(a) > q \})$ 给出 Bruhat 偏序，Coxeter 长度等于 Rothe 图的格数，图与逆序集双射；只需在本质集上比较秩函数即可判定 Bruhat 序。Grassmannian 置换与 Young 图保序双射，外自同构与平移都是 Bruhat 序自同构。有偏 riffle 洗牌由独立数字串的稳定排序给出，满足步数半群律且总变差距离随步数单调下降。

置换类、模式规避、和分解与相对 Wilf 等价构成统一框架。$4132$ 与 $2413$ 的生成树具有相同的后继规则，故两者 Wilf 等价；规避 $12 dots k$ 的置换数渐近于 $r (k-1)^{2n} / n^{(k^2-2k)/2}$，其中 $r>0$ 仅依赖于 $k$。
