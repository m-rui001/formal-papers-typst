== 紧集上光滑映射空间与离散 Hardy 空间的原子分解

设 $E$、$F$ 为实赋范空间。把微分结构与一致范数结合起来的 $C^m$ 映射空间，既是连续一侧极大函数估计的框架，也是离散一侧 Whitney 覆盖与原子分解的出发点。

#definition[$C^m$ 映射空间][
设 $U subset.eq E$ 为子集，$m in bb(N)$。映射 $f : U -> F$ 称为 $U$ 上的 $C^m$ 映射，若它到 $E$ 的零延拓在 $U$ 上 $m$ 次连续 Fréchet 可微；记全体此类映射为 $C^m(U, F)$。当 $U$ 紧，且 $m = 0$ 或 $U$ 上唯一可微时，令
$ norm(f) = sum_(k=0)^m op("sup")_(u in U) norm(D^k f(u)) , $
其中 $D^k f(u)$ 是 $k$ 阶迭代 Fréchet 导数。则 $C^m(U, F)$ 关于逐点加法与数乘成为实赋范空间。
]

该空间对逐点加法与数乘封闭，各阶导数场 $u |-> D^k f(u)$ 在 $U$ 上连续；逐点求值与求导对 $f$ 和 $u$ 联合连续，且任一点处 $k <= m$ 阶导数的算子范数都不超过 $norm(f)$。若对每个 $k <= m$ 有 $norm(D^k f(u)) <= C_k$ 在 $U$ 上一致成立，则 $norm(f) <= sum_(k=0)^m C_k$。包含映射 $C^m(U, F) -> C(U, F)$ 以及 $m <= n$ 时的降阶映射 $C^n(U, F) -> C^m(U, F)$ 都是范数不超过 $1$ 的连续线性映射。在 $E = bb(R)^d$ 的情形，沿坐标词定义的多重指标偏导数与迭代导数一致，而总阶数不超过 $m$ 的多重指标恰有 $binom(m+d, d)$ 个。若 $F$ 完备、$U$ 紧凸，且 $m >= 1$ 时 $U$ 的内部非空，则 $C^m(U, F)$ 完备；$m = 0$ 时这归结为有界连续映射空间的完备性，$m >= 1$ 时由各阶导数场的一致收敛逐阶恢复极限的导数。

#theorem[Arzelà–Ascoli 型紧性][
设 $E$ 有限维，$F$ 为真赋范空间，$U$ 为紧凸集，且当 $m >= 1$ 时内部非空。$C^m(U, F)$ 中任一闭的、范数有界的子集，若其成员的 $m$ 阶导数在 $U$ 上具有一致的 Lipschitz 常数，则相对紧。特别地，
$ B_(R, L) = lr(\{ f in C^m(U, F) | norm(f) <= R, norm(D^m f(x) - D^m f(y)) <= L norm(x - y) \}) $
在 $C^m(U, F)$ 中闭且紧。
]
#proof[范数有界与 $m$ 阶导数的一致 Lipschitz 性给出直到 $m$ 阶导数的等度连续与一致有界性，再由紧集上的 Arzelà–Ascoli 定理及 $E$ 的有限维性得到相对紧性；闭性由范数与导数差的连续性直接得到。]

光滑性的提高并不带来紧性：在对称单位区间 $U = [-1, 1]$ 上，对任意 $R >= 3$，$C^(m+1)(U, bb(R))$ 中半径 $R$ 的闭球在 $C^m(U, bb(R))$ 中的像既不闭也不相对紧。另一方面，只要 $U$ 内部非空，多元单项式在 $C^m(U, bb(R))$ 中线性无关，因而球 $B_(R, L)$ 的线性张成是无限维的；这一结论对一般的非平凡赋范空间 $E$、$F$ 同样成立。

#definition[离散 Whitney 覆盖][
设 $n >= 1$，$Omega subset.eq bb(Z)^n$ 为有限集，$d$ 为矩阶。第 $s$ 层二进立方体的边长为 $L(s) = 4 (d + 1) 2^s$。取所有与 $Omega$ 相交的基尺度立方体，并向每个方向扩张一个单位立方体得到缓冲集；对缓冲集中的每个基立方体取其某个二进祖先，层数由它到 $Omega$ 外格点的距离确定，所得有限立方体族记为 $W(Omega)$，缓冲集之外的基尺度立方体记为 $W_("ext")(Omega)$。
]

每个 $Q in W(Omega)$ 在 $ell^infinity$ 距离不超过 $10 L(Q)$ 处有 $Omega$ 之外的格点；$W(Omega) union W_("ext")(Omega)$ 中立方体的闭盒覆盖 $bb(R)^n$；与 $Q$ 的 $3/2$ 倍膨胀相交的立方体组成有限的邻域集，且当 $Omega_1 subset.eq Omega_2$ 时相应立方体的层数至多相差 $1$。该覆盖配有全局光滑的单位分解：权函数 $eta_Q$ 由重标伸缩的紧支光滑函数经光滑求逆归一化得到，支集含于以 $c_Q$ 为中心、半径 $L(Q)$ 的对称立方体中，并满足与 $Omega$、$Q$ 无关的估计 $norm(D^k eta_Q) <= C(n, N) L(Q)^(-k)$。在每个 $Q in W(Omega)$ 上，格点函数 $h$ 可按权 $eta_Q$ 投影为次数不超过 $d$ 的多项式 $P_Q$，使 $h - P_Q eta_Q$ 的次数不超过 $d$ 的离散矩全部为零，且
$ abs(P_Q(j)) <= C(n, d) max_(abs(beta) <= d) abs(frac(1, abs(Q)) sum_(i in Q) h(i) e_beta^Q(i)) , $
其中 $e_beta^Q$ 是以 $c_Q$ 为中心、按 $L(Q)$ 重标的多项式。以 $eta_Q$ 加权的多项式矩则由离散大极大函数控制。

连续一侧的出发点是 Poisson 核 $P_t(x) = c_n t (t^2 + norm(x)^2)^(-(n+1)/2)$ 及其延拓 $(P_t F)(x) = integral_(bb(R)^n) P_t(x - y) F(y) dif y$。径向极大函数为 $P_* F(x) = op("sup")_(t > 0) abs((P_t F)(x))$，切向 Peetre 极大函数为 $U_lambda^(**) F(x) = op("sup")_(t > 0) op("sup")_(y) abs((P_t F)(y)) (1 + norm(x - y)/t)^lambda$，大极大函数 $cal(M)_N F$ 则对光滑、支集在单位球内且各阶导数不超过 $1$ 的检验函数取上确界。

#theorem[径向极大函数控制大极大函数][
设 $0 < p <= 1$，$lambda = n/p + 1$。对每个有界连续函数 $F : bb(R)^n -> bb(C)$，
$ integral_(bb(R)^n) (U_lambda^(**) F)^p dif x <= C(n, p) integral_(bb(R)^n) (P_* F)^p dif x , $
并且 $cal(M)_N F$ 逐点被 $U_lambda^(**) F$ 控制，因而也有 $integral_(bb(R)^n) (cal(M)_N F)^p dif x <= C integral_(bb(R)^n) (P_* F)^p dif x$。
]
#proof[取带消失矩的 Poisson 核组合 $Psi = sum_j c_j P_(a_j)$，其中 $a_j = 1 + j/(2L+1)$，$sum_j c_j = 1$，$sum_j c_j a_j^m = 0$ 对 $1 <= m <= 2L+1$ 成立；以 $Psi$ 及其半尺度之差作二进望远镜求和，把各尺度的增量归结为径向极大函数，再用 Peetre 极大函数控制检验函数在 $x$ 处的取值。]

回到格点。取频域支集在 $[-3/8, 3/8]$ 内的一维光滑截断函数，其逆 Fourier 变换的张量积给出 $bb(R)^n$ 上的带限 Schwartz 核 $K$。对格点函数 $b$，连续带限延拓为 $F(x) = sum_(j in bb(Z)^n) b(j) K(x - j)$，并且 $integral_(bb(R)^n) (P_* F)^p dif x <= C norm(b)_(H^p(bb(Z)^n))^p$。把 $b$ 分裂为低频卷积 $b_("low")(k) = sum_(j in bb(Z)^n) b(j) K(k - j)$ 与高频残差 $b_("high") = b - b_("low")$，上述连续极大函数不等式即转移为 $b_("low")$ 的离散大极大函数的 $ell^p$ 估计。

#theorem[离散 Calderón–Zygmund 原子分解][
设 $n >= 1$，$0 < p <= 1$，$N in bb(N)$。若格点函数 $f : bb(Z)^n -> bb(C)$ 的离散大极大函数 $cal(M)_N^d f$ 属于 $ell^p(bb(Z)^n)$，则存在离散 $(p, infinity, d_p)$ 原子 $a_r$ 与系数 $lambda_r$，使得 $f = sum_r lambda_r a_r$ 逐点收敛，且 $sum_r abs(lambda_r)^p$ 由 $norm(cal(M)_N^d f)_(ell^p)^p$ 控制。
]
#proof[在离散大极大函数的水平集上作 Whitney 覆盖，用单位分解与加权多项式投影把 $f$ 分解为局部多项式部分与消失矩部分；前者由大极大函数的加权矩估计控制，高频残差再按带限核的超多项式衰减与矩的消失展开为原子级数。]
