== Carleson–Hunt 定理与 Calderón–Zygmund 算子的加权推论

设 $I_(k,n) = [n 2^k, (n+1) 2^k)$ 为二进区间。一个相空间瓦片 $P$ 由三个整数 $(k,n,m)$ 标记，其空间区间为 $I_P = I_(k,n)$，频率区间 $omega_P$ 是同一尺度上的二进区间，并配有波包 $phi_P$：空间中心位于 $I_P$ 内，频率集中在 $omega_P$ 内，且对任意 $N$ 满足衰减 $(1 + abs(x - c_P) / 2^k)^(-N)$。波包系数 $chevron.l f, phi_P chevron.r$ 给出 $f$ 在该瓦片上的时频局部化。

#definition[树、能量、质量与模型算子][设 $cal(P)$ 为有限瓦片族，$N$ 为可测的频率选择函数。称 $cal(T) subset cal(P)$ 为一棵树，若存在顶瓦片 $P_top$，使每个 $P in cal(T)$ 的频率区间含于 $omega_(P_top)$ 且 $I_(P_top) subset I_P$；把 $omega_(P_top)$ 换成其右半区间即得 2-树。族 $cal(P)$ 的能量是 $cal(E)(cal(P), f) = sup_(cal(T)) lr(( sum_(Q in cal(T)) abs(lr(chevron.l f, phi_Q chevron.r))^2 )^(1/2))$，上确界取遍 $cal(P)$ 中的 2-树；其质量是 $cal(M)(cal(P)) = sup_(x in bb(R)) sum_(P in cal(P), x in I_P) abs(I_P) 1_(E(P))(x)$，其中 $E(P) = lr(\{ x : N(x) in omega_(P_2) \})$，另有以完整频率区间代替右半区间的变体。相应的模型算子为 $C_(N,cal(P)) f(x) = sum_(P in cal(P)) chevron.l f, phi_P chevron.r phi_P(x) 1_(E(P))(x)$，其双线性型为 $Lambda_(N,cal(P))(f,g) = integral g(x) overline(C_(N,cal(P)) f(x)) dif x$。]

#lemma[单树估计][若 $cal(T)$ 是顶尺度为 $k_top$ 的树，能量不超过 $E$，质量不超过 $mu$，则 $abs(Lambda_(N,cal(T))(f,g)) <= C_M E mu 2^(k_top)$，其中常数只依赖衰减阶 $M$。]

#proof[把 $bb(R)$ 按顶区间的五重二进邻域作 Whitney 型分解，在每个小块上用波包的 Bessel 正交性控制系数之和，外部区域则直接积分波包的空间衰减；1-树与 2-树两部分合并即得。]

两个贪心选择引理把这一估计用于一般瓦片族：给定阈值 $mu$，质量选择把有限瓦片族分解为两两不交的树与一个质量不超过 $mu$ 的余项；给定阈值 $E$，能量选择把它分解为能量不超过 $E$ 的余项与不交的树，且各树顶区间的长度之和不超过 $C E^(-2) norm(f)_(L^2)^2$。交替使用二者（森林剥离）表明任意瓦片族的质量有普适上界，并使位于例外集深处的树的贡献迅速衰减。所需能量由两条估计提供：若 $abs(f) <= C$，则任意瓦片族的能量不超过 $C_0 C$；若 $norm(f) <= 1_F$ 且某棵树含有一块空间区间不在 $lr(\{ M 1_F > lambda \})$ 内的瓦片，则该树的能量不超过 $C_1 lambda$。

#theorem[离散模型算子的限制弱型估计][设 $1 < p < infinity$，$p != 2$。对可测集 $F, G$，当 $abs(F) < abs(G)$ 时令 $G' = G without lr(\{ x : M(1_F)(x) > 8 abs(F) / abs(G) \})$，否则令 $G' = G$。则存在只依赖 $p$ 的常数 $C_p$，使 $abs(Lambda_(N,cal(P))(1_F, 1_(G'))) <= C_p norm(1_F)_(L^p) norm(1_(G'))_(L^(p'))$。]

#proof[由森林剥离结合上述两条能量估计，对例外的超水平集作归纳分解；$abs(F) >= abs(G)$ 的情形直接估计，其余情形由对称性得到。]

将这一估计对伸缩 $a in [1,2]$、空间平移、频率平移与尺度 $k in [-K,K]$ 取平均，得到平均核与尺度截断的连续 Carleson 算子，再令空间截断趋于无穷。由限制弱型估计与 Marcinkiewicz 插值，并利用极大算子关于频率参数的次可加性，得到强型结论。

#theorem[Carleson–Hunt 定理][对每个 $1 < p < infinity$，存在常数 $C_p$，使连续 Carleson 算子 $C_N$ 的极大算子满足 $norm(sup_(N) abs(C_N f))_(L^p(bb(R))) <= C_p norm(f)_(L^p(bb(R)))$。由周期化转移，圆周 $bb(T)$ 上 Fourier 部分和的极大算子在 $L^p(bb(T))$ 上同样有界。]

Calderón–Zygmund 理论给出如下推论。设 $V$ 为有限维实内积空间。每个 $(1,q)$-原子（$2 <= q <= infinity$）属于 $L^2$；任一 Calderón–Zygmund 算子把原子一致地映入 $L^1$，因而给出原子 Hardy 空间上的有界算子 $H_"at"^1(V) arrow.r L^1(V)$，Hilbert 变换是其中的特例。对 $1 < p < infinity$ 与 Muckenhoupt 权 $w in A_p(V)$，算子延拓为 $L^p(w)$ 上的有界实线性算子；对 Riesz 变换还有关于 $[w]_(A_2)$ 线性的 $L^2(w)$ 估计，以及 Coifman–Fefferman 的 $A_p$ 加权界及其变体。

#corollary[幂权与范数等价][对 $1 < p < infinity$ 及 $-1 < alpha < p - 1$，Hilbert 变换在 $L^p(bb(R), abs(x)^alpha dif x)$ 上有界；对 $w in A_p(bb(R))$，有 $norm(H f)_(L^p(w)) approx norm(f)_(L^p(w))$，这是 $H compose H = -"id"$ 的推论。又存在只依赖 $V$ 与 $p$ 的 $A > 0$ 与 $K$，使当 $b in "BMO"(V)$ 且 $norm(b)_("BMO") <= 1$ 时，$e^(A b)$ 是 $A_p$ 权，其 $A_p$ 常数不超过 $K$。]

#theorem[Coifman–Rochberg–Weiss 交换子定理][设 $T$ 为 $L^2(V; bb(C))$ 上的复线性 Calderón–Zygmund 算子。对每个 $1 < p < infinity$，存在常数 $C_p$，使对一切 $b in "BMO"(V; bb(C))$ 有 $norm(lr([ b, T ]) f)_(L^p) <= C_p norm(b)_("BMO") norm(f)_(L^p)$；Hilbert 变换的交换子满足同一估计。]

#proof[对指数共轭 $e^(z b) T e^(-z b)$ 使用 Cauchy 积分公式，并结合 John–Nirenberg 指数权与 Coifman–Fefferman 加权估计。]
