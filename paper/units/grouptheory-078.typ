== 元素阶之和、相对阶和与差基

设 $M$ 为有限幺半群，$G$ 为有限群，元素 $x$ 的阶记作 $op("ord")(x)$。本节讨论阶和的算术与极值问题，以及与之相关的差基理论。

#definition[阶和及其变体][
元素阶之和为 $psi(M) = sum_(x in M) op("ord")(x)$，对子集 $S subset.eq M$ 同样定义；循环群的阶和记作 $psi(C_n)$，规范化阶和为 $psi'(G) = psi(G) / psi(C_(abs(G)))$。倒数阶和为 $m(M) = sum_(x in M) 1 / op("ord")(x)$，平均阶为 $o(M) = psi(M) / abs(M)$。对子群 $H <= G$，令 $op("ord")_H (x) = abs(chevron.l x chevron.r) / abs(chevron.l x chevron.r inter H)$，并定义相对阶和 $psi_H (G) = sum_(x in G) op("ord")_H (x)$。当 $M$ 或 $G$ 无限时上述各量约定为 $0$；它们都在同构下不变。
]

#definition[乘积基、差基与分解数][
设 $G$ 为群。子集 $S subset.eq G$ 满足 $S dot S = G$ 时称为乘积基，满足 $S dot S^(-1) = G$ 时称为差基；子集对 $A, B$ 满足 $A dot B = G$ 时称为子集分解。分别以 $b_"prod" (G)$、$b_"diff" (G)$ 记乘积基与差基的最小基数，以 $d(G)$ 记分解中 $abs(A) + abs(B)$ 的最小值。
]

循环情形的算术是精确的：对 $n > 0$ 有 $psi(C_n) = sum_(d divides n) d phi(d)$，对素数 $p$ 有 $(p+1) psi(C_(p^n)) = p^(2n+1) + 1$，从而 $psi(C_n) = product_(p divides n) psi(C_(p^(nu_p (n))))$。若 $q$、$p$ 分别为 $n > 1$ 的最小与最大素因子，则 $q / (p+1) n^2 <= psi(C_n)$；对奇素数 $p$ 还有 $p^n / psi(C_(p^n)) <= 3 / 7$。两个群的阶互素时 $psi(G times H) = psi(G) psi(H)$，反之亦然；对 $m$ 恒有 $m(G) m(H) <= m(G times H)$，等号同样当且仅当两阶互素。整除性方面，$psi(C_(p^a)) divides psi(C_(p^b))$ 当且仅当 $(2a+1) divides (2b+1)$。若对每个子群 $H$ 都有 $psi(H) divides psi(G)$，则称 $G$ 为阶和可整除的；交换群满足此性质当且仅当它是平方自由阶的循环群。

#proposition[阿贝尔 $p$-群的闭式][
设 $p$ 为素数，$0 <= alpha_0 <= dots <= alpha_(k-1)$，则 $A = product_(i < k) C_(p^(alpha_i))$ 的阶和等于某个首一多项式 $P_alpha in bb(Z)[X]$ 在 $p$ 处的值，该多项式的次数为 $2 alpha_(k-1) + sum_(i+1<k) alpha_i$。特别地，$psi(C_p^k) = p^(k+1) - p + 1$，且当所有 $alpha_i >= 1$ 时有 $psi(A) equiv p^(k+1) - p + 1 mod p^(k+2)$。
]
#proof[
阶不超过 $p^m$ 的元素恰为 $p^m$-挠元素，其个数为 $p^(sum_i min(m, alpha_i))$；按阶分层并作分部求和即得闭式，右端关于 $p$ 显然是整系数多项式。
]

相对阶满足 $op("ord")_H (x) dot abs(chevron.l x chevron.r inter H) = op("ord")(x)$，故 $psi_bot (G) = psi(G)$，$psi_top (G) = abs(G)$，而对正规子群 $H$ 有 $psi_H (G) = abs(H) psi(G / H)$，从而 $abs(H) (psi(G / H) - 1) <= psi(G) - psi(H)$，等号刻画了 $G without H$ 中每个元素生成的循环子群与 $H$ 平凡相交这一情形。此外，$H <= K$ 时 $psi_K (G) <= psi_H (G)$。

#theorem[循环极值定理][
对任意有限群 $G$ 有 $psi(G) <= psi(C_(abs(G)))$，等号成立当且仅当 $G$ 为循环群；等价地，$psi'(G) <= 1$，且取等当且仅当 $G$ 为循环群。倒数阶和满足相反的不等式 $m(C_(abs(G))) <= m(G)$，等号同样当且仅当 $G$ 为循环群。
]
#proof[
若 $P$ 是 $G$ 的循环正规 Sylow $p$-子群，则 $psi(G) <= psi(P) psi(G / P)$，等号当且仅当 $P <= Z(G)$；指数小于素数 $p$ 的循环子群必含 $G$ 的循环正规 Sylow $p$-子群。对群的阶归纳，把上述半直积公式与循环群情形的精确公式反复结合即可。倒数阶和的论证平行进行。
]

#theorem[非循环群的精确上界][
设 $q$ 为 $abs(G)$ 的最小素因子，$f(q) = (((q^2 - 1) q + 1)(q + 1)) / (q^5 + 1)$。若有限群 $G$ 非循环，则 $psi'(G) <= f(q)$，且等号成立当且仅当 $G$ 同构于 $(C_q times C_q) times C_m$，其中 $abs(G) = q^2 m$ 且 $op("gcd")(q, m) = 1$。特别地，$psi'(G) <= 7 / 11$，并且 $psi'(G) < 1 / (q - 1)$。
]
#proof[
先把 $G$ 归约为具有循环正规 Sylow 子群的情形，例如阶为 $2^a 3^b$ 且 $psi'(G) >= 37 / 63$ 的非循环群必有循环正规的 Sylow $3$-子群；再对商群归纳，极值由初等阿贝尔群 $C_q times C_q$ 取得，其规范化阶和恰为 $f(q)$。
]

以 $cal(C)(G)$ 记 $G$ 的循环子群全体，$n_d (G)$ 为阶为 $d$ 的循环子群个数，并令 $sigma(G) = sum_(H in cal(C)(G)) abs(H)$。每个 $d$ 阶循环子群恰含 $phi(d)$ 个 $d$ 阶元素，因此 $abs(Omega_d (G)) = phi(d) n_d (G)$，$psi(G) = sum_(d divides abs(G)) d phi(d) n_d (G)$，$sigma(G) = sum_(d divides abs(G)) d n_d (G)$，而 $abs(cal(C)(G)) = sum_(d divides abs(G)) n_d (G) = sum_(x in G) 1 / phi(op("ord")(x))$。对合的个数恰为 $n_2 (G)$。对循环群，$n_d (G)$ 当 $d divides abs(G)$ 时为 $1$，否则为 $0$；在二面体群与广义四元数群中，循环子群数分别为 $sigma_0 (n) + n$ 与 $sigma_0 (2n) + n$。

#theorem[Kozma–Lev 定理][
对任意有限群 $G$ 与任意实数 $1 <= x <= abs(G)$，存在有限子集 $A, B subset.eq G$ 使 $A dot B = G$ 且 $abs(A) / x + abs(B) x / abs(G) <= 4 / sqrt(3)$。特别地，$d(G) <= 4 / sqrt(3) sqrt(abs(G))$，且 $b_"prod" (G)$、$b_"diff" (G)$ 均严格小于 $4 / sqrt(3) sqrt(abs(G))$。常数 $4 / sqrt(3)$ 是最佳的：对任意 $c < 4 / sqrt(3)$，存在有限群（可取 $C_3$）使 $c sqrt(abs(G)) < d(G)$。
]
#proof[
关键输入是每个有限非阿贝尔单群都有指数严格小于 $sqrt(abs(G))$ 的真子群；由此对群的阶作归纳，可解群情形则可直接构造。对 $C_3$ 的计算给出常数不能改小的例子，而任何乘积基的基数至少为 $sqrt(abs(G))$。
]

最后看若干具体群：$psi(S_3) = 13$，$psi(A_4) = 31$，$psi(Q_8) = 27$；对二面体群与广义四元数群有 $psi(D_m) = psi(C_m) + 2m$ 与 $psi(Q_m) = psi(C_(2m)) + 8m$。平均阶在商群上单调：$N$ 正规时 $o(G / N) <= o(G)$，交换群中 $H <= G$ 蕴含 $o(H) <= o(G)$，但这一单调性在非交换群中失效，例如 $o(A_3) = 7 / 3 > 13 / 6 = o(S_3)$。
