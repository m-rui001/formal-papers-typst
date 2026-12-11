== 组成、加权 Lah 数与格路的生成函数

设 $n$ 为非负整数。$n$ 的正组成是各项均为正整数、和为 $n$ 的有限序列，其全体记为 $cal(C)_+(n)$，其中长度为 $ell$ 的那些记为 $cal(C)_+(ell, n)$；把“正”换成“非负”并固定长度为 $ell$，得到弱组成 $cal(W)(ell, n)$。每个正整数列的长度不超过其各项之和，故 $cal(C)_+(ell, n)$ 在 $ell > n$ 时为空。当 $n >= 1$ 时，$cal(C)_+(n)$ 中的每个组成唯一地写成 $(k, L)$，其中 $1 <= k <= n$，而 $L in cal(C)_+(n - k)$。

设 $R$ 为交换环，$g = sum_(k >= 1) a_k X^k in R[[X]]$。则 $g^ell$ 的第 $n$ 个系数等于对 $cal(C)_+(ell, n)$ 中所有组成取 $product_(k in K) a_k$ 之和；若不要求 $g$ 的常数项为零，则右端改对弱组成 $cal(W)(ell, n)$ 求和。

#theorem[幂级数代入的系数公式][设 $R$ 为交换环，$f in R[[X]]$，$g = sum_(k >= 1) a_k X^k in R[[X]]$。则对每个 $n >= 1$，
$ [X^n] f(g) = sum_(ell = 1)^n lr(([X^ell] f)) sum_(K in cal(C)_+(ell, n)) product_(k in K) a_k . $]

取 $Y = 1 + sum_(k >= 1) y_k X^k$，则 $Y^(-1)$ 的第 $m$ 个系数等于 $sum_(K in cal(C)_+(m)) (-1)^(abs(K)) product_(k in K) y_k$。于是单位三角递推 $theta_n = x_n - sum_(i < n) theta_i y_(n - i)$ 有唯一解 $theta_n = sum_(i = 0)^n x_i sum_(K in cal(C)_+(n - i)) (-1)^(abs(K)) product_(k in K) y_k$；等价地，$theta$ 是形式幂级数除法 $(sum_n x_n X^n) / Y$ 的系数序列。

设 $alpha$ 是 $n$ 元有限全序集。非空有序块 $L = (b_1, dots, b_s)$ 的权定义为严格小于首元 $b_1$ 的元素个数。把 $alpha$ 分成 $m$ 个非空有序块、总权为 $ell$ 的划分个数记为 $W(ell, n, m)$，它只依赖于 $n$。当 $m > n$ 时此数为零，而当 $1 <= m <= n$ 且 $ell <= n - m$ 时这样的划分存在。按块分解可得权生成多项式 $sum_(ell) W(ell, n, m) X^ell = sum_pi product_(L in pi) sum_(j = 0)^(abs(L) - 1) X^j$，其中 $pi$ 遍历把 $alpha$ 分成 $m$ 个非空有序块的所有划分。以 $c(n, m)$ 与 $S(n, m)$ 分别记第一类无符号 Stirling 数与第二类 Stirling 数，则零权情形回到经典情形 $W(0, n, m) = c(n, m)$，权一情形满足 $W(1, n + 1, m + 1) + (n + 1) c(n, m) = (m + 1) S(n + 1, m + 1)$。

#theorem[Ferroni 的闭公式][对任意 $ell, n in bb(N)$ 与 $m >= 1$，$W(ell, n, m)$ 可写成关于 $ell, n, m$ 的有限二重交错和，其通项由二项式系数 $binom(n, j)$ 与 $binom(m + ell - j - 1, m - 1)$ 的乘积给出。]

对称单峰性对多项式乘法封闭，由上述按块分解可知权生成多项式对称单峰，次数不超过 $n - m$。因此当 $m <= n$ 且 $ell <= n - m$ 时，$W(ell, n, m) = W(n - m - ell, n, m)$，且 $W(0, n, m) <= W(ell, n, m)$。

再转向格路。设 $A, E in bb(Z)^2$，从 $A$ 到 $E$ 的东—北格路每步使横坐标或纵坐标增加 $1$。若其每个顶点 $(x, y)$ 都满足 $x <= y$，则称格路为上的，其个数记为 $op(P)_A^E$。从 $A$ 到 $(A_1 + beta, A_2 + alpha)$ 的格路共有 $binom(alpha + beta, beta)$ 条；上格路存在当且仅当 $A_1 <= E_1$、$A_2 <= E_2$、$A_1 <= A_2$ 且 $E_1 <= E_2$。

#theorem[选票公式][约定下指标取整数时，$binom(n, r)$ 在 $r < 0$ 或 $r > n$ 时为零。设 $A_1 <= A_2$，$E_1 <= E_2 + 1$，并令 $n = (E_2 - A_2) + (E_1 - A_1)$。则
$ op(P)_A^E = binom(n, E_1 - A_1) - binom(n, E_1 - A_2 - 1) . $]

#proof[用 André 反射原理：把从 $A$ 到 $E$ 的非上格路与从 $A$ 到 $(E_2 + 1, E_1 - 1)$ 的任意格路一一对应，再从格路总数中减去。]

特别地，$A = (0, 0)$、$E = (k, k)$ 时上格路数是 Catalan 数。把上步与下步分别旋转 $pi/4$ 变成北步与东步，即得半长为 $k$ 的 Dyck 字与这类上格路之间的标准双射。

设 $alpha : bb(N) -> bb(N)$ 是颜色重数序列。$n$ 的 $alpha$-着色分拆数 $p_alpha(n)$ 是满足 $0 <= m_k <= alpha(k)$ 与 $sum_(k >= 1) k m_k = n$ 的重数向量 $(m_k)$ 的个数，相应的加权除数和为 $sigma_alpha(m) = sum_(d divides m) d alpha(d)$。常值权重 $1$ 给出通常的分拆数，恒等权重给出平面分拆数。

#theorem[Euler 乘积与对数恒等式][设 $R$ 为交换环。形式幂级数 $sum_(n >= 0) p_alpha(n) X^n$ 等于无穷乘积 $product_(m >= 1) (1 - X^m)^(-alpha(m))$，其含义是：对每个 $N$，前 $N$ 个系数与有限乘积 $product_(m < N) (1 - X^(m + 1))^(-alpha(m + 1))$ 的相应系数相同。若 $R$ 是含 $bb(Q)$ 的交换代数，则
$ log (sum_(n >= 0) p_alpha(n) X^n) = sum_(m >= 1) frac(sigma_alpha(m), m) X^m , $
从而对每个 $n >= 1$ 有 $n p_alpha(n) = sum_(m = 1)^n sigma_alpha(m) p_alpha(n - m)$。]

#proposition[Kostant 的有序组成公式][设 $A$ 为含 $bb(Q)$ 的交换代数。则
$ p_alpha(n) = sum_(k = 0)^n frac(1, k!) sum_(K in cal(C)_+(k, n)) product_(m in K) frac(sigma_alpha(m), m) . $]

在解析方面，若存在 $C, k$ 使 $alpha(m) <= C m^k$ 对一切 $m >= 1$ 成立，则 $sigma_alpha(m) <= C m^(k + 2)$，并且级数 $sum_(n >= 0) p_alpha(n) q^n$ 在单位圆盘内收敛且等于上述无穷乘积；在实数情形它在整个 $(-1, 1)$ 上为正。该增长条件是本质的：取 $alpha(m) = 2^m$ 时，级数在 $q = 1/2$ 处发散。

Carlitz 的加权 Stirling 数定义为 $S(n, i, x) = sum_(m = 0)^n binom(n, m) S(m, i) x^(n - m)$。它满足三角递推 $S(n + 1, i, x) = S(n, i - 1, x) + (x + i) S(n, i, x)$ 与二项式加法定理 $S(n, i, x + y) = sum_(m = 0)^n binom(n, m) S(m, i, x) y^(n - m)$。在交换环上还有交错和公式 $i! S(n, i, x) = sum_(j = 0)^i (-1)^(i - j) binom(i, j) (x + j)^n$，以及按下降阶乘的展开 $(x + y)^n = sum_(l = 0)^n S(n, l, x) y (y - 1) dots (y - l + 1)$。当 $x = r$ 为自然数时，它就是 Broder 的 $r$-Stirling 数；Rahmani 的连接恒等式则用带号第一类 Stirling 数把两类 Stirling 数与 $r$-Stirling 数联系起来。在含 $bb(Q)$ 的交换代数上，其指数生成级数为 $sum_(n >= 0) S(n, i, x) / n! X^n = e^(x X) (e^X - 1)^i / i!$。

#theorem[多元 Ward 多项式的生成恒等式][Ward 数 $W(n, k)$ 是把 $n + k$ 元集合分成 $k$ 个元素个数至少为 $2$ 的子集的划分数。设 $R$ 为含 $bb(Q)$ 的交换代数，$a = (a_1, a_2, dots)$，并令 $cal(W)_a (X) = sum_(n >= 1) a_n / (n + 1)! X^n$。则
$ frac(1, k!) cal(W)_a (X)^k = sum_(n >= 0) W_(n, k)(a) / (n + k)! X^n , $
且取全一序列时 $W_(n, k)(1, 1, dots) = W(n, k)$。]

Ward 数满足 $W(n + 1, k + 1) = (k + 1) W(n, k + 1) + (n + k + 1) W(n, k)$，$W(n, 1) = 1$，$W(n, n) = (2 n)! / (2^n n!)$，并在 $n < k$ 时为零；行和 $W_n = sum_(k = 1)^n W(n, k)$ 计数 Schröder 第四问题。多元多项式 $W_(n, k)(a)$ 只依赖于 $a_1, dots, a_(n - k + 1)$，满足 $W_(n + 1, k + 1)(a) = sum_(i = 1)^(n - k + 1) binom(n + k + 1, i) a_i W_(n + 1 - i, k)(a)$，并且对 $a'_m = c a_m$ 有 $W_(n, k)(a') = c^k W_(n, k)(a)$，对 $a'_m = r^m a_m$ 有 $W_(n, k)(a') = r^n W_(n, k)(a)$。
