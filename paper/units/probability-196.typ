== 有限划分上的聚并过程与可数状态跳过程

设 $cal(P)_n$ 为 $[n] = lr(\{0, 1, dots, n-1\})$ 的全体划分，一个划分等同于其等价关系 $i tilde.eq_pi j$。按粗化排序：$pi <= pi'$ 当且仅当 $pi$ 的每个关系在 $pi'$ 中成立；最小元是单点划分 $perp$，最大元是只有一个块的划分。记 $b(pi)$ 为块数，$B_pi(i)$ 为含 $i$ 的块，并按各块最小元递增给块编号。若 $pi <= pi'$，则合并规模元组 $k(pi, pi') = (k_1, dots, k_(b(pi')))$ 的第 $r$ 项是 $pi$ 中含于 $pi'$ 第 $r$ 块内的块数。沿 $m <= n$ 的限制把 $cal(P)_n$ 映到 $cal(P)_m$；粗于给定 $pi$ 的划分则与 $cal(P)_(b(pi))$ 一一对应。

#definition[聚并概率族][
族 $Phi = (Phi_j)_(j in bb(N))$，其中 $Phi_j$ 是 $j$ 元正整数元组上的实函数，称为聚并概率族，若它在各分量均不小于 $1$ 处非负，关于合并规模单调（$l <= j$ 且 $m_i <= k_i$ 时 $Phi_j(k) <= Phi_l(m)$），并满足归一化恒等式
$ sum_(sigma in cal(P)_b) Phi_(b(sigma))(k(perp, sigma)) = 1 quad (b >= 1). $
]

由这样的族得到 $cal(P)_n$ 上的一步转移矩阵
$ P^((n))(pi, pi') = cases(Phi_(b(pi'))(k(pi, pi')) & "若" pi <= pi', 0 & "否则"), $
其每一行之和为 $1$。

#theorem[采样一致性][
对 $m <= n$、$pi in cal(P)_n$ 与 $sigma in cal(P)_m$，
$ sum_(pi' in cal(P)_n, pi'|_m = sigma) P^((n))(pi, pi') = P^((m))(pi|_m, sigma). $
]
#proof[把 $[n]$ 的划分按其在 $[m]$ 上的限制分类；限制映射与合并规模元组相容，逐块求和即得。]

因此从单点划分出发的离散时间 $n$-聚并链对样本量相容，其条件一步转移概率就是矩阵 $P^((n))$ 的元素。可交换的 Cannings 模型给出这类族的典型来源：若 $W_1, dots, W_N$ 是概率空间上取值于单纯形的可交换随机权，则
$ Phi_j^((N))(k) = (N)_j bb(E) lr([W_1^(k_1) dots W_j^(k_j)]) quad (j <= N) $
是聚并概率族（$j > N$ 时取 $0$），其中 $(N)_j$ 为下降阶乘。成对聚并概率 $c_N = Phi_1^((N))(2) = N bb(E) lr([W_1^2])$ 满足 $1/N <= c_N <= 1$，从而有效群体大小 $N_e = 1/c_N <= N$；等权 $W_i = 1/N$ 的 Wright–Fisher 模型给出 $c_N = 1/N$。混合多项式后代分布的联合下降阶乘矩为 $(N)_(sum_r k_r) bb(E) lr([product_r W_r^(k_r)])$。

转向连续时间。设 $S$ 为可数状态空间，$Q(x,y)$ 为保守速率矩阵，即非对角元非负且每行之和为零。记离开率 $q(x) = -Q(x,x)$；嵌入跳核在 $y != x$ 处取 $Q(x,y)/q(x)$，在 $q(x) = 0$ 处取恒等。Gillespie 样本空间为 $(bb(N) -> S) times (bb(N) -> bb(R))$，其第一分量是嵌入链的轨道，第二分量是独立的单位率指数时钟 $E_i$。令 $h_i = E_i / q(Y_i)$，$J_m = sum_(i < m) h_i$，爆炸时间 $zeta = sup_m J_m$；当 $J_m <= t < J_(m+1)$ 时令 $X_t = Y_m$，爆炸之后取固定的墓地状态。嵌入链的律与指数时钟的无穷乘积给出路径测度，其推前即转移核 $P_t$。若 $q(x) <= Lambda$ 对一切 $x$ 成立，则 $zeta = infinity$ 几乎必然，即过程非爆炸。

#theorem[Kolmogorov 方程与半群][
设 $Q$ 保守且非爆炸，记 $P^((m))(t,x,y)$ 为 $t$ 之前跳数少于 $m$ 的截断转移概率。则
$ P^((m+1))(t,x,y) = e^(-q(x)t) 1_(y=x) + integral_0^t e^(-q(x)s) sum_(z != x) Q(x,z) P^((m))(t-s,z,y) dif s, $
$ P_t(x,y) = e^(-q(y)t) 1_(y=x) + integral_0^t (sum_(z != y) P_s(x,z) Q(z,y)) e^(-q(y)(t-s)) dif s, $
且 $P_(s+t)(x,y) = sum_z P_s(x,z) P_t(z,y)$。
]
#proof[按首次跳的时刻分解，并对剩余时间用强马氏性；非爆炸时令 $m -> infinity$ 并用单调收敛得到第二个等式与半群律。]

精确 $k$ 跳概率 $p_k(t;x,y) = bb(P)_x(J_k <= t < J_(k+1), Y_k = y)$ 满足同样的后向递推与卷积恒等式，$p_0(t;x,y) = e^(-q(x)t) 1_(y=x)$，且 $P_t(x,y) = sum_(k >= 0) p_k(t;x,y)$。截断的余项为 $P_t(x,y) - P^((m))(t,x,y) = bb(P)_x(J_m <= t, X_t = y)$，总质量 $sum_y P^((m))(t,x,y) = bb(P)_x(t < J_m)$ 随 $m -> infinity$ 趋于 $1$。若 $mu$ 对所有 $P_t$ 不变，则生成元平衡 $sum_(z != y) mu(z) Q(z,y) = mu(y) q(y)$ 成立，且 $mu(z) q(z)$ 经嵌入跳核不变。嵌入链不可约时 $P_t$ 对每个 $t > 0$ 不可约；又因每个状态有正的留驻概率，连续时间链总是非周期的。

#theorem[扰动与遍历性][
若保守速率矩阵列 $Q^((N))$ 逐元收敛于保守非爆炸的 $Q$，则对每个 $T >= 0$ 与 $x in S$，
$ sup_(t in [0,T]) sup_(A subset S) abs(P_t^((N))(x,A) - P_t(x,A)) -> 0. $
若 $Q$ 的嵌入跳链不可约且 $mu$ 是对半群不变的概率测度，则
$ sup_(A subset S) abs(P_t(x,A) - mu(A)) -> 0 quad (t -> infinity). $
]
#proof[先对可数空间建立 Scheffé 型引理，再对每个固定 $m$ 证明截断概率在紧时间区间上的一致 $l^1$ 收敛，并用非爆炸性控制截断误差；第二部分由全变差距离关于 $t$ 的单调性与不可约性得到。]

连续时间聚并过程由合并速率给出：设 $Lambda$ 为 $[0,1]$ 上的有限测度，
$ lambda_(b,k) = integral_0^1 x^(k-2)(1-x)^(b-k) dif Lambda(x) quad (2 <= k <= b). $
在 $cal(P)_n$ 上，令 $b$ 个块中有 $k$ 个同时合并的速率为 $lambda_(b,k)$，其余情形为零，得到保守生成元；用泊松一致化（时钟速率取最大离开率加 $1$）构造 Skorokhod 空间中的路径律，其 $t$ 时刻的边缘转移概率为 $e^(t Q)$ 的矩阵元。

#theorem[时间尺度收敛与吸引域][
设 $Phi^((N))$ 为聚并概率族，$c_N > 0$ 且 $c_N -> 0$。若 $c_N (P^((N)) - I)$ 在 $cal(P)_n$ 上逐元收敛于保守生成元 $Q$，则离散链按 $t |-> omega_(floor(c_N t))$ 时间尺度化后的路径在 Skorokhod $J_1$ 拓扑下弱收敛于以 $Q$ 为生成元的连续时间链。特别地，当单块合并概率的重标度极限由上述 $Lambda$ 的合并速率给出时，极限即 $Lambda$-聚并过程。若 $Phi^((N))_j(k) -> Phi_j(k)$ 对每个 $(j,k)$ 成立且 $Phi$ 是聚并概率族，则相应的离散时间链弱收敛于以 $Phi$ 为碰撞族的链。
]
#proof[时间尺度映射连续且 Borel 可测，故有限状态离散链的逐元收敛可提升为路径测度的弱收敛；$Lambda$ 的情形再用交错和逼近把单块合并概率换成 $lambda_(b,k)$。]

#example[典型情形][
取 $Lambda = delta_0$ 得 Kingman 聚并过程，$Lambda$ 为 $[0,1]$ 上的均匀测度得 Bolthausen–Sznitman 聚并过程，$Lambda$ 为 $Beta(2-alpha, alpha)$ 测度（$0 < alpha < 2$）得 Beta 聚并过程。离散时间方面，星形聚并每代把所有现存谱系并入一个祖先块，而 $"PD"(alpha,0)$ 聚并（$0 < alpha < 1$）的碰撞概率由 $alpha$ 与 $Gamma$ 函数显式给出。跳过程方面，两状态电报链以速率 $r$ 翻转，其嵌入链周期为 $2$ 而连续时间半群非周期，并以全变差收敛于均匀分布；$bb(N)$ 上的复位–前进链离开率恒为 $1$，非爆炸且嵌入链不可约；零速率矩阵保持单点测度不变，但从另一状态出发时全变差距离恒为 $2$，说明不可约性不可省略。
]
