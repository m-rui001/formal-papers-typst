== 受限等距常数、约束基追踪与 Vapnik–Chervonenkis 维数

设 $cal(F)$ 是论域 $alpha$ 上的集合族。对 $S subset alpha$，称 $cal(F)|_S = lr(\{ F inter S | F in cal(F) \})$ 为 $cal(F)$ 在 $S$ 上的迹；若它等于 $S$ 的幂集，则称 $S$ 被 $cal(F)$ 打散。实轴上的闭半射线族 $lr(\{ (-infinity, a] | a in bb(R) \})$ 提供了这类集合族的基本例子。

#definition[Vapnik–Chervonenkis 维数][集合族 $cal(F)$ 的 Vapnik–Chervonenkis 维数 $op("VC")(cal(F))$ 是被 $cal(F)$ 打散的有限集合的最大基数；若被 $cal(F)$ 打散的集合可以任意大，则记 $op("VC")(cal(F)) = infinity$。]

记 $Pi_cal(F)(n)$ 为 $cal(F)$ 在 $n$ 元集合上所取迹的最大基数，称为增长函数；它关于 $n$ 单调不减，且不超过 $2^n$。组合上的关键是 Pajor 引理：有限集合族中被打散的子集个数至少与族本身的基数同阶，即若 $cal(F)$ 是有限集合 $X$ 上的集合族，则 $cal(F)$ 打散的子集个数不少于 $abs(cal(F))$。

#theorem[Sauer–Shelah–Perles 定理][若 $op("VC")(cal(F)) = d < infinity$，则对每个 $n >= d$ 有
$ Pi_cal(F)(n) <= sum_(i=0)^d binom(n, i). $]

证明是对 $n$ 与 $d$ 的归纳：把 $cal(F)$ 分成不含 $x$ 的集合族与含 $x$ 的集合族删去 $x$ 后所得的集合族，后者的 Vapnik–Chervonenkis 维数至多为 $d-1$；两个迹的规模相加，再代入二项式系数的递推即得所述界。

设 $J$ 为非空有限指标集，$x in bb(R)^J$。除通常的 $norm(dot)_p$ 范数外，记 $M(x) = max_(j in J) abs(x_j)$ 与 $m(x) = min_(j in J) abs(x_j)$。由 Cauchy–Schwarz 不等式，$0 <= norm(x)_2 - norm(x)_1 \/ sqrt(abs(J))$，且等号当且仅当各坐标的绝对值相等。

#theorem[$norm(dot)_2$–$norm(dot)_1$ 离散度不等式][
$ norm(x)_2 - frac(norm(x)_1, sqrt(abs(J))) <= frac(sqrt(abs(J)), 4)(M(x) - m(x)), $
且等号情形可由各坐标绝对值的分布完全刻画。]

证明的要点是把坐标按绝对值排序，并把 $norm(x)_2^2$ 与 $norm(x)_1^2 \/ abs(J)$ 的差改写为坐标对之差的平方和，再以最大与最小绝对值之差控制；等号情形则要求坐标绝对值的分布取到相应的极端构型。

由 Hölder 对偶 $abs(lr(chevron.l u, v chevron.r)) <= norm(u)_infinity norm(v)_1$ 立得 $norm(x)_2 <= norm(x)_1 \/ sqrt(abs(J)) + sqrt(abs(J)) \/ 4 norm(x)_infinity$。对块 $B subset J$，若 $abs(B) = s$，则
$ norm(x_B)_2 <= frac(norm(x_B)_1, sqrt(s)) + frac(sqrt(s), 4)(max_(j in B) abs(x_j) - min_(j in B) abs(x_j)); $
若 $abs(B) < s$，把块补零到 $s$ 个坐标后得到 $norm(x_B)_2 <= frac(norm(x_B)_1, sqrt(s)) + frac(sqrt(s), 4) max_(j in B) abs(x_j)$。

设 $Phi in bb(R)^(m times n)$。

#definition[受限等距常数与受限正交常数][$k$-受限等距常数 $delta_k(Phi)$ 是使
$ (1 - delta) norm(c)_2^2 <= norm(Phi c)_2^2 <= (1 + delta) norm(c)_2^2 $
对一切 $k$-稀疏向量 $c in bb(R)^n$ 成立的最小 $delta >= 0$。$(k, k')$-受限正交常数 $theta_(k, k')(Phi)$ 是使
$ abs(lr(chevron.l Phi c, Phi c' chevron.r)) <= theta norm(c)_2 norm(c')_2 $
对一切支集不交的 $k$-稀疏 $c$ 与 $k'$-稀疏 $c'$ 成立的最小 $theta >= 0$；该下确界可以取到。]

于是对 $k$-稀疏 $c$ 有 $sqrt(1 - delta_k(Phi)) norm(c)_2 <= norm(Phi c)_2 <= sqrt(1 + delta_k(Phi)) norm(c)_2$。两个常数都非负，$theta_(k, k') = theta_(k', k)$，且各自关于稀疏阶单调；$Phi$ 的列标准正交时 $theta_(k, k')(Phi) = 0$。Candès–Tao 的基本关系是 $theta_(k, k') <= delta_(k + k')$ 与 $delta_(k + k') <= theta_(k, k') + max\{delta_k, delta_(k')\}$。

#theorem[受限正交常数的精细界][对正整数 $k, k' >= 1$，
$ delta_(k + k')(Phi) <= theta_(k, k')(Phi) + frac(k delta_k(Phi) + k' delta_(k')(Phi), k + k'), $
并有以几何平均权重 $2 sqrt(k k') \/ (k + k')$ 代替上述加权平均的变形。若 $1 <= k' <= s$，则平方根提升不等式 $theta_(k, s)(Phi) <= sqrt(frac(s, k')) theta_(k, k')(Phi)$ 成立。]

特别地 $delta_(4 k) <= 3 delta_(2 k)$，而对 $k >= 1$ 有 $delta_(3 k) <= frac(1, 3) delta_k + (sqrt(2) + frac(2, 3)) delta_(2 k)$。分块形式给出 $theta_(k, sum_(i in I) s(i)) <= sqrt(sum_(i in I) theta_(k, s(i))^2) <= sqrt(sum_(i in I) delta_(k + s(i))^2)$。

最后考虑约束极小化。设 $cal(B) subset bb(R)^m$，约束 $norm(dot)_1$ 极小化程序要求 $hat(beta)$ 满足 $y - Phi hat(beta) in cal(B)$，并对一切满足 $y - Phi gamma in cal(B)$ 的 $gamma$ 有 $norm(hat(beta))_1 <= norm(gamma)_1$。取 $cal(B) = \{0\}$ 得无噪基追踪；取 $cal(B) = lr(\{ z | norm(z)_2 <= epsilon \})$ 得基追踪去噪；取 $cal(B) = lr(\{ z | norm(Phi^top z)_infinity <= lambda \})$ 得 Dantzig 选择器。三者是同一程序的特例，$epsilon = 0$ 时去噪情形退化为无噪情形。

#theorem[极小元的存在性与零空间锥界][若 $cal(B)$ 是闭集且存在可行点，则约束 $norm(dot)_1$ 极小化程序有解。特别地，$y$ 属于 $Phi$ 的列空间时无噪基追踪有解，残差球或相关约束非空时去噪与 Dantzig 情形分别有解。若 $norm(hat(beta))_1 <= norm(beta)_1$ 且 $beta$ 在 $Omega$ 外为零，则 $h = hat(beta) - beta$ 满足 $norm(h_(Omega^c))_1 <= norm(h_Omega)_1$。]

证明的要点是取可行点 $beta_0$，可行集与 $norm(dot)_1 <= norm(beta_0)_1$ 的交是非空紧集，连续函数 $norm(dot)_1$ 在其上取到最小值。锥界则由 $norm(beta)_1 - norm(hat(beta))_1 <= norm(h_Omega)_1 - norm(h_(Omega^c))_1$ 得出。

若 $beta$ 是 $k$-稀疏的，$norm(hat(beta))_1 <= norm(beta)_1$，$k <= k_1$ 且 $8(k_1 - k) <= k_2$，则 $h$ 可分解为 $h = h_(S_0) + sum_(B in cal(L)) h_B$，其中 $abs(S_0) <= k_1$，每块 $abs(B) <= k_2$ 且与 $S_0$ 不交，尾部满足由零空间锥界给出的 $norm(dot)_1$ 控制；具体地，若 $Omega$ 是 $beta$ 的支集、$abs(Omega) <= k$，而 $T$ 是由 $abs(h_j)$ 最大的 $min(k, n)$ 个坐标组成的集合，则 $norm(h_(T^c))_1 <= norm(h_T)_1$。这一分解的代价是尾块上的离散度项，其系数为 $sqrt(k_2) \/ 4$；尾块全为单点时该项消失，常数改进为 $sqrt(k)$。若进一步 $sum_(B in cal(L)) norm(h_B)_2 <= c norm(h_(S_0))_2$，则 $norm(Phi h)_2$ 可由 $norm(h_(S_0))_2$ 乘以一个由受限等距常数、受限正交常数与 $c$ 表达的显式因子自下控制，从而把极小化误差的估计归结为头块上的 $norm(dot)_2$ 范数。
