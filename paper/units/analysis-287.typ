== 算子理想与 Schatten 类

设 $E$、$F$ 为赋范空间，$T$ 为从 $E$ 到 $F$ 的有界线性算子。记 $a_n(T)$、$delta_n(T)$、$c_n(T)$ 分别为 $T$ 的第 $n$ 个近似数、Kolmogorov 数与 Gelfand 数，它们分别由秩不超过 $n$ 的算子、秩不超过 $n$ 的余核以及相应的对偶逼近给出。

#definition[Schatten 类][设 $E$、$F$ 为 Hilbert 空间，$a_n(T)$ 为 $T$ 的奇异值。对 $p > 0$ 令 $norm(T)_(cal(S)_p) = (sum_(n=0)^infinity a_n(T)^p)^(1/p)$，并称该值有限的算子属于 Schatten 类 $cal(S)_p(E, F)$。$p = 1$ 给出迹类，$p = 2$ 给出 Hilbert–Schmidt 类；当 $1 <= p < infinity$ 时这是范数，当 $0 < p < 1$ 时只有拟范数。]

近似数与 Kolmogorov 数都是可加 $s$-数：它们随 $n$ 单调不增，满足混合指标次可加性与双边理想不等式，并在秩不超过 $n$ 的算子上取零。其前缀和 $K_k(T) = sum_(j < k) s_j(T)$ 满足 2-次可加性，且常数 2 不可改进。若 $E$ 具有度量提升性质，则 $a_n(T) = delta_n(T)$；若 $F$ 具有度量延拓性质，则 $a_n(T) = c_n(T)$。对称化近似数 $tau_n(T) = delta_n(J_F T)$ 在 Banach 伴随下不变，且 $T$ 为紧算子当且仅当 $tau_n(T) -> 0$，这是 Schauder 定理的精细化。

对紧算子 $T$ 与 $alpha > 0$，$abs(T)^alpha$ 的奇异值恰为 $a_n(T)^alpha$，因而 $T in cal(S)_r$ 当且仅当 $abs(T)^(r/t) in cal(S)_t$，且 $norm(T)_(cal(S)_r)^r = norm(abs(T)^(r/t))_(cal(S)_t)^t$。

#lemma[Schatten–Hölder 不等式][设 $1 <= p, q, r$ 且 $1/r = 1/p + 1/q$。若 $S in cal(S)_q(F, G)$、$T in cal(S)_p(E, F)$，则 $S T in cal(S)_r(E, G)$，且 $norm(S T)_(cal(S)_r) <= norm(S)_(cal(S)_q) norm(T)_(cal(S)_p)$。]
#proof[奇异值在复合下满足 Horn 的乘法前缀优超，再对凸单调函数求和即可。]

Hilbert–Schmidt 算子空间 $cal(L)_2(E, F)$ 本身是 Hilbert 空间，其内积为 $chevron.l S, T chevron.r = sum_i chevron.l S b_i, T b_i chevron.r$，其中 $b$ 为 $E$ 的任意 Hilbert 基；有限秩算子在其中稠密。秩一算子 $h times.o y$ 的 Hilbert–Schmidt 能量为 $norm(h)^2 norm(y)^2$。迭代的多线性空间 $cal(L)_2^i(H, Y)$ 由 $cal(L)_2^0(H, Y) = Y$ 与 $cal(L)_2^(i+1)(H, Y) = cal(L)_2(H, cal(L)_2^i(H, Y))$ 递归定义，其纯张量满足交叉范数恒等式。

#theorem[$L^2$ 核的等距表示][设 $(X, mu)$、$(Y, nu)$ 为 sigma-有限测度空间。映射 $K mapsto T_K$（其中 $(T_K f)(x) = integral_Y K(x, y) f(y) dif nu(y)$）是从 $L^2(mu times.o nu)$ 到 $cal(L)_2(L^2(nu), L^2(mu))$ 的线性等距同构；特别地 $norm(T_K)_(cal(S)_2) = norm(K)_(L^2)$，且每个 Hilbert–Schmidt 算子都是紧算子。]
#proof[取 $L^2(nu)$ 的点态共轭 Hilbert 基展开，得到能量恒等式；满射性由核的逐项构造给出。伴随由共轭转置核给出，两个 Hilbert–Schmidt 积分算子的乘积是迹类算子，其迹等于 $integral_X integral_X K_1(x, y) K_2(y, x) dif nu(y) dif mu(x)$。]

在 Hilbert 空间上，投射核算子与由奇异值定义的迹类算子重合，二者范数相等并线性等距同构；迹类算子恰为两个 Hilbert–Schmidt 算子的复合。迹由对角级数给出，即 $op("tr")(T) = sum_i chevron.l b_i, T b_i chevron.r$，它与基的选取无关，并满足 $tr(T^*) = overline(tr(T))$、$tr(A T) = tr(T A)$ 以及 $sum_i lr(|chevron.l b_i, T b_i chevron.r|) <= norm(T)_(cal(S)_1)$。弱迹类由 $norm(T)_(1, infinity) = sup_n (n+1) a_n(T)$ 定义，其计数函数 $N(t; T)$ 次可加，截断能量满足 $Lambda_tau(T) <= 2 tau norm(T)_(1, infinity)$。

#corollary[Calkin 定理][在无限维可分 Hilbert 空间 $H$ 上，紧算子理想是 $cal(B)(H)$ 中唯一的非零真闭双边理想，因而是极大的；商代数 $cal(B)(H) / cal(K)(H)$ 是单环。]
#proof[本质范数满足 $norm(T)_("ess") = inf_n a_n(T)$ 与 $norm(T^* T)_("ess") = norm(T)_("ess")^2$；任一非零双边理想包含全部秩一算子，从而包含全部有限秩算子，而任一非紧算子生成的理想含有恒等算子。]

在 $L^p$ 空间上，$1 <= p < infinity$ 时 $L^p(mu)$ 具有度量逼近性质，故核算子上的典范迹泛函有定义。

#theorem[$L^p$ 上核算子的核表示][设 $(X_1, mu_1)$、$(X_2, mu_2)$ 为 sigma-有限测度空间，$1 <= p_1 < infinity$，$1 <= p_2 <= infinity$，且 $1/p_1 + 1/p_1' = 1$。有界算子 $T : L^(p_1)(mu_1) -> L^(p_2)(mu_2)$ 为核算子，当且仅当存在 $L^(p_1')(mu_1)$ 中的 $h_n$ 与 $L^(p_2)(mu_2)$ 中的 $g_n$，使得 $sum_n norm(h_n) norm(g_n) < infinity$ 且 $T f = sum_n chevron.l h_n, f chevron.r g_n$。]
#proof[充分性由秩一核级数的几乎处处绝对可和性得到；必要性由 $L^p$ 的度量逼近性质把核算子表示为有限秩算子的级数极限推出。此时 $tr(T) = integral_X K(x, x) dif mu(x)$，在序列空间上化为对角矩阵元之和。]

有限秩算子构成双边理想，并由幂等元线性张成；只要对偶分离点，$cal(B)(E)$ 就是素环。

#proposition[Fuchs–van de Graaf 界][设 $rho$、$sigma$ 为密度算子，保真度为 $F(rho, sigma) = norm(rho^(1/2) sigma^(1/2))_1$。则 $F(rho, sigma) <= 1$，且 $1/2 norm(rho - sigma)_1 <= sqrt(1 - F(rho, sigma)^2)$。]
#proof[保真度在纯态上化为内积模，从而对称；一般情形由算子单调性与量子效应的迹距检验界给出。]

投影对方面，若复 Hilbert 空间上的正交投影 $P$、$Q$ 满足 $(P - Q)^(2m+1)$ 为迹类，则限制算子 $P|_(op("ran") Q) : op("ran") Q -> op("ran") P$ 为 Fredholm 算子，其指标等于 $tr((P - Q)^(2m+1))$；取 $Q = U P U^*$ 即得酉算子共轭情形的相应公式。以 $gamma$-radonifying 算子为例，其度量由标准正交组上的高斯二阶矩上确界给出，值域为 Hilbert 空间时它与 Hilbert–Schmidt 类重合，并同样对左右复合封闭。
