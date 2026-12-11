== 数值半群

#definition[数值半群及其不变量][设 $S subset.eq bb(N)$ 含 $0$ 且对加法封闭。若 $bb(N) without S$ 有限，则称 $S$ 为数值半群，并记亏格 $g(S) = |bb(N) without S|$，Frobenius 数 $F(S) = max (bb(N) without S)$，导子 $c(S) = F(S) + 1$，其中约定 $bb(N)$ 本身的 $F$ 为 $-1$。$S$ 的最小正元称为重数 $m(S)$，极小生成元的个数称为嵌入维数 $e(S)$。对正元 $d in S$，其 Apéry 集定义为 $op("Ap")(S, d) = lr(\{ s in S | s - d in.not S \})$。伪 Frobenius 数是满足 $x in.not S$ 且对一切非零 $s in S$ 有 $x + s in S$ 的整数，其个数称为类型 $t(S)$。]

余集有限这一条件使数值半群的结构相当刚性。

#theorem[结构定理与 Apéry 分解][$bb(N)$ 的加法子半群 $A$ 或为 $lr(\{0\})$，或含正元。后一情形下存在正整数 $d$，使 $A subset.eq d bb(N)$ 且 $d bb(N) without A$ 有限；这样的 $d$ 唯一，即 $A$ 中全体元素的最大公因数。特别地，$A$ 有限生成，且 $A$ 为数值半群当且仅当该最大公因数等于 $1$。若 $S$ 为数值半群而 $d in S$ 为正元，则 $S$ 是 $op("Ap")(S, d)$ 与 $S + d$ 的不交并，$|op("Ap")(S, d)| = d$，并且
$ F(S) = op("max") op("Ap")(S, d) - d, quad g(S) = sum_(w in op("Ap")(S, d)) floor(w / d). $]

#proof[把 $A$ 的元素按模 $d$ 分类，可得每类中的最小元及其后的全部倍数；Apéry 分解则来自 $S$ 中每个元素唯一地写成 $q d + w$。]

整数环上的情形同样可完全分类：$bb(Z)$ 的非空加法子半群恰为 $lr(\{0\})$、$d bb(Z)$、$d bb(N)$ 的余有限子集或 $-d bb(N)$ 的余有限子集，其中 $d > 0$，且四种情形互斥。

#theorem[刚性定理][设 $S_1, S_2$ 为数值半群。任意加法半群同态 $S_1 -> S_2$ 都是乘以某个固定的自然数 $d$；若该同态为满射，则 $d = 1$。于是两个同构的数值半群必相等，每个数值半群的加法自同构群平凡。]

其要点在于：因 $S_1$ 的余集有限，任意两个元素在充分大的倍数下可以互相比较，故同态在 $S_1$ 上必为乘法；满射时 $S_2$ 的最大公因数为 $1$，迫使 $d = 1$。

生成函数把这些不变量统一起来。记间隙多项式 $Phi_S(X) = sum_(g in.not S) X^g$，Hilbert 级数 $H_S(X) = sum_(s in S) X^s$，则 $H_S(X) + Phi_S(X) = 1 / (1 - X)$，且 $(1 - X^d) H_S(X) = sum_(w in op("Ap")(S, d)) X^w$。对生成元次数族 $d_i$，Hilbert 分子 $Q_S = product_i (1 - X^(d_i)) H_S(X)$ 是多项式；由 Apéry 多项式与间隙多项式的恒等式，间隙的任意次幂和都可用 Apéry 集的元素表示，而 $lr(chevron.l a, b chevron.r)$ 的分子即 $1 - X^(a b)$。

余集有限这一假设不可去：$bb(N)$ 与 $2 bb(N)$ 由 $x mapsto 2x$ 同构却不相等。

不可约性由间隙关于 $F(S)$ 的反射性质刻画。称数值半群 $S$ 不可约，如果它不能写成两个严格更大的数值半群的交；则 $S$ 不可约当且仅当 $c(S) = 2 g(S)$ 或 $c(S) + 1 = 2 g(S)$，这两种情形分别称为对称与伪对称，等价地说，对每个间隙 $x$ 都有 $F(S) - x in S$ 或 $2x = F(S)$。两个生成元的情形是显式的：若 $a, b$ 互素，则 $lr(chevron.l a, b chevron.r)$ 对称，$F = a b - a - b$，$g = (a - 1)(b - 1) / 2$，关于 $a$ 的 Apéry 集为 $lr(\{0, b, 2b, dots, (a-1)b\})$。例如 $lr(chevron.l 2, 3 chevron.r)$ 对称，$lr(chevron.l 3, 4, 5 chevron.r)$ 伪对称，而 $lr(chevron.l 4, 6, 7, 9 chevron.r)$ 可约。每个数值半群都可分解为有限多个不可约数值半群的交，其最少分量数不超过大伪 Frobenius 数的个数。

Wilf 猜想至今未决，它断言 $F(S) <= e(S) n(S) - 1$，其中 $n(S)$ 是 $S$ 中小于 $F(S)$ 的元素个数。该不等式在下列情形成立：$S$ 对称；$S$ 具有极大嵌入维数；$t(S) + 1 <= e(S)$；$e(S) <= 3$；以及 $c(S) <= 3 m(S)$。此外恒有
$ 2 n(S) + t(S) <= c(S) + 1, quad 2 c(S) <= 2 e(S) n(S) + (e(S) - 2)(m(S) - 1), $
前式取等当且仅当 $S$ 几乎对称。

亏格分层还带有一棵自然的树。记 $cal(S)_g$ 为亏格 $g$ 的数值半群全体，$N(g) = |cal(S)_g|$。对 $S in cal(S)_g$，大于 $F(S)$ 的极小生成元称为有效生成元，其个数记为 $h(S)$；映射 $(S, s) mapsto S without lr(\{s\})$ 给出带标记的半群与 $cal(S)_{g+1}$ 之间的双射，故 $sum_(S in cal(S)_g) h(S) = N(g+1)$。

#theorem[亏格的渐近计数][集合 $cal(S)_g$ 有限且 $N(g) <= 2^(2g)$。令 $phi = (1 + sqrt(5)) / 2$，则存在常数 $C > 0$ 使
$ lim_(g -> infinity) N(g) / phi^g = C. $
若 $t(g, h)$ 表示 $cal(S)_g$ 中恰有 $h$ 个有效生成元的半群个数，则
$ phi^(-g) sum_(h >= 0) |t(g, h) - C phi^(g - h - 2)| -> 0 quad (g -> infinity). $]

#proof[在以有效生成元为边的半群树上逐层求和，可得有效生成元个数的分布收敛到一个公比为 $phi^(-1)$ 的几何分布；对 $h$ 求和即得 $N(g)$ 的渐近式。]

满足 $c(S) <= 2 m(S)$ 的亏格 $g$ 的半群恰有 Fibonacci 数 $F_(g+1)$ 个，因此 $C >= phi / sqrt(5)$，相邻亏格的个数之比趋于 $phi$，而有效生成元的平均个数趋于 $phi$。Bras-Amorós 的猜想 $N(g-1) + N(g-2) <= N(g)$ 蕴含 $N(g)$ 的单调性。
