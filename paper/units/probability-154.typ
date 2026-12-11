== 二进壳层演算、粗糙路径与周期 Besov 空间

设 $E_1, E_2, E$ 为实 Banach 空间，$B : E_1 times E_2 -> E$ 为连续双线性映射。对壳层序列 $u = (u_j)_(j in bb(N))$，记低频部分和 $S_(j-1) u = sum_(i=0)^(j-2) u_i$（在 $j = 0, 1$ 时为零），并定义旁积壳层与近对角共振壳层
$ cal(T)_B(u, v)_j = B(S_(j-1) u, v_j), quad cal(R)_B(u, v)_j = sum_(abs(j-k) <= 1) B(u_j, v_k). $

#definition[二进壳层空间][设 $alpha in bb(R)$。若存在 $M >= 0$ 使 $norm(u_j) <= M 2^(-j alpha)$ 对一切 $j in bb(N)$ 成立，则称 $u$ 具有二进正则性 $alpha$。具有该正则性的壳层序列构成 $bb(N) -> E_1$ 的实向量子空间，记作 $cal(B)^alpha(E_1)$，其上赋半范数
$ norm(u)_(cal(B)^alpha) = sup_(j in bb(N)) 2^(j alpha) norm(u_j). $
]

#theorem[Bony 分解与共振阈值][对任意截断 $N in bb(N)$ 有恒等分解
$ B(sum_(j < N) u_j, sum_(k < N) v_k) = sum_(j < N) cal(T)_B(u, v)_j + sum_(k < N) cal(T)_B(v, u)_k + sum_(j < N) cal(R)_B(u, v)_j, $
其中共振和只取满足 $0 <= j, k < N$ 的指标对。若 $u in cal(B)^alpha(E_1)$、$v in cal(B)^beta(E_2)$，则 $cal(R)_B(u, v)$ 具有二进正则性 $alpha + beta$，常数为 $norm(B) M_u M_v (2^beta + 1 + 2^(-beta))$；当 $alpha + beta > 0$ 时共振级数在 $E$ 中收敛，自第 $m$ 项起的余项为 $O(2^(-m(alpha+beta)))$。反之若 $alpha + beta <= 0$，取标量序列 $u_j = 2^(-j alpha)$、$v_j = 2^(-j beta)$，则它们分别属于 $cal(B)^alpha(bb(R))$ 与 $cal(B)^beta(bb(R))$，而 $cal(R)(u, v)_j >= 1$，级数发散。]

#proof[有限截断的分解只是把二重和按 $abs(j - k)$ 的大小重新分组；壳层估计来自 $abs(j - k) <= 1$ 时 $2^(-j alpha) 2^(-k beta) <= 2^(-j(alpha+beta)) max(2^beta, 2^(-beta))$，而等比序列说明阈值不可改进。]

当 $alpha > 0$ 时，旁积 $cal(T)_B(u, v)$ 保持 $v$ 的正则性 $beta$；在临界情形 $alpha = 0$，壳层估计多出对数因子 $j - 1$，因而 $cal(T)_B(u, v) in cal(B)^(beta - epsilon)$ 对每个 $epsilon > 0$ 成立。记 $Sigma(f) = sum_(j=0)^infinity f_j$。

#theorem[旁控换位子的收敛][设 $A$ 为实 Banach 代数，$f in cal(B)^alpha(A)$、$g in cal(B)^beta(A)$、$h in cal(B)^gamma(A)$，其中 $alpha > 0$ 且 $alpha + beta + gamma > 0$。则换位子壳层
$ cal(C)(f, g, h)_j = cal(R)(cal(T)(f, g), h)_j - Sigma(f) cal(R)(g, h)_j = (S_(j-1) f - Sigma(f)) cal(R)(g, h)_j $
具有二进正则性 $alpha + beta + gamma$，从而级数 $sum_j cal(C)(f, g, h)_j$ 在 $A$ 中收敛。若 $u = cal(T)(u', g) + u^sharp$，其中 $u' in cal(B)^alpha(A)$、$u^sharp in cal(B)^(alpha+beta)(A)$，则对每个截断从 $u$ 与 $h$ 的共振截断和中减去 $Sigma(u') sum_(j < N) cal(R)(g, h)_j$ 恰好消去奇异部分，重整化后的截断和收敛。]

#proof[关键是因子 $S_(j-1) f - Sigma(f)$ 为 $f$ 的高频尾部，其衰减与 $f$ 相同，与共振壳层相乘后即得 $alpha + beta + gamma$ 的正则性。]

截断张量代数 $T^((N))(bb(R)^d) = product.co_(k=0)^N (bb(R)^d)^(times k)$ 的乘法由字的拼接给出，单位元在零层取 $1$、其余各层取零；该乘法满足结合律与双线性性，零层为 $1$ 的元素具有乘法逆元。沿节点序列的有限乘积还满足去点与望远镜恒等式。

#definition[截断张量代数与粗糙路径][设 $p >= 1$，并记
$ norm(X)_q = sup_(m, t_0 <= dots <= t_m) lr(( sum_(i=0)^(m-1) norm(X_(t_i, t_(i+1)))^q )^(1/q)) $
为两参数映射的扩展 $q$-变差半范数。映射 $X : [a, b]^2 -> T^((floor p))(bb(R)^d)$ 称为 $p$-粗糙路径，若它满足陈氏乘法恒等式 $X_(s, u) times X_(u, t) = X_(s, t)$，且第 $k$ 层 $X^((k))$ 具有有限的 $(p/k)$-变差（$1 <= k <= floor p$）。其距离取非齐次 $p$-变差
$ sum_(1 <= k <= floor p) norm(X^((k)) - Y^((k)))_(p/k). $
]

#theorem[完备性与洗牌恒等式][在上述距离下，$p$-粗糙路径空间是完备的；光滑路径的截断签名在该空间中的闭包给出几何 $p$-粗糙路径，它构成完备的闭子空间。对 $C^1$ 路径 $z$，第 $k$ 层迭代签名 $S^((k))(z)_(s, t)$ 满足洗牌恒等式
$ S^((a))(z)_(s, t)(u) S^((b))(z)_(s, t)(v) = sum_(w in op("Sh")(u, v)) S^((a+b))(z)_(s, t)(w). $
]

控制函数在对角线上为零、非负且超可加；$q$-变差的 $q$ 次幂是控制，右连续控制允许贪心分割，其段数不超过 $floor(omega(a, b)/delta) + 1$，每段的控制增量不超过 $delta$。近似乘法泛函的分割乘积与自身的偏差由乘法缺陷线性控制，两条路径的粗化余项之差关于增量差线性有界。光滑签名的第 $k$ 层 $(p/k)$-变差由 $C^k (t - s)^k$ 控制，并关于端点连续。与之配套，$"Lip"(gamma)$ 正则性要求 $f in C^k$（$k = ceil(gamma) - 1$）且各阶导数有界、$D^k f$ 为 Hölder 连续；该性质对常值映射成立，对有限乘积封闭，且高阶导数关于其变元的任意置换对称。

#definition[周期 Besov–Hölder 空间][设 $bb(T)^d = (bb(R)/bb(Z))^d$。周期分布是多项式增长的 Fourier 系数序列，其全体记作 $cal(S)'(bb(T)^d)$。固定光滑二进 Littlewood–Paley 单位分解 $(chi, rho)$，记 $Delta_j u$ 为第 $j$ 个有限和块。称 $u in cal(C)^beta(bb(T)^d) = B_(infinity, infinity)^beta$，若存在 $C >= 0$ 使
$ norm(Delta_j u)_infinity <= C 2^(-j beta) quad (j >= -1). $
若还有 $2^(j beta) norm(Delta_j u)_infinity -> 0$（$j -> infinity$），则称 $u in c^beta(bb(T)^d)$。]

块乘积的 Fourier 系数给出分布意义下的低频—高频旁积 $u prec v$、交换项与近对角共振部分，三者之和即 Bony–Young 乘积，它在光滑常数模态上与通常乘积一致；相应的三项换位子的壳层级数按模态收敛。周期 Laplace 算子、Bessel 势与热半群分别以符号 $-4 pi^2 norm(k)^2$、$(1 + 4 pi^2 norm(k)^2)^(-1)$ 与 $e^(-4 pi^2 norm(k)^2 t)$ 作用于 Fourier 系数。用径向光滑磨子作周期磨光，在二维时 Wick 重整化常数为 $c_epsilon = sum_(k in bb(Z)^2) abs(hat(phi)(epsilon k))^2 / (1 + 4 pi^2 norm(k)^2)$。例如实值模态 $cos(2 pi x_0)$ 非零、光滑且属于所有 $c^beta$，而当 $beta > 0$ 时 Dirac 质量 $delta_0$ 不属于 $cal(C)^beta$。

最后考虑一维整直线上的乘法型随机热方程 $partial_t cal(Z) = (alpha/2) partial_(x x) cal(Z) + lambda cal(Z) xi$（$alpha > 0$，$xi$ 为时空白噪声）。其温和 Duhamel 方程与相应的鞅问题确定支撑在 $C([0, T], C(bb(R)))$ 上的唯一 Borel 概率律，窄楔初值的情形则支撑在 $C((0, T], C(bb(R)))$ 上。严格正性定理保证样本轨道严格为正，因此 Cole–Hopf 映射在严格正路径集上由 $F |-> ((t, x) |-> lambda^(-1) log F_t(x))$ 给出，在其外取零。
