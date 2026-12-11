== 量子 MDS 码的稳定子构造与密码学

设 $Q$ 为有限字母表，$iota$ 为有限坐标集，$q = |Q|$，$n = |iota|$，并记 $cal(H) = ell^2(Q^iota, bb(C))$ 为 $n$ 个 qudit 的复 Hilbert 空间，配置 $x in Q^iota$ 对应的计算基向量记作 $e_x$。称 $cal(H)$ 上的线性算子支撑在坐标集 $S subset iota$ 上，如果它在 $S$ 之外恒等，且其矩阵元只依赖于 $S$ 上的坐标。

#definition[量子纠错码][
子空间 $C subset.eq cal(H)$ 能检出 $t$ 个量子错误，如果对每个满足 $|S| <= t$ 的 $S$ 以及每个支撑在 $S$ 上的算子 $E$，存在 $c in bb(C)$ 使 $lr(chevron.l psi, E phi chevron.r) = c lr(chevron.l psi, phi chevron.r)$ 对一切 $psi, phi in C$ 成立；称它能纠正 $e$ 个量子错误，如果对任意两个支撑在至多 $e$ 个坐标上的算子 $E_1, E_2$，存在 $c$ 使 $lr(chevron.l psi, E_1^* E_2 phi chevron.r) = c lr(chevron.l psi, phi chevron.r)$。若 $op("dim")_bb(C) C = K$ 且 $C$ 能检出 $d - 1$ 个错误，则称 $C$ 为 $((n, K, d))_q$ 量子码；$K = q^k$ 时记作 $[[n, k, d]]_q$。若此时还有 $k = n - 2(d - 1)$，则称 $C$ 为量子 MDS 码。
]

#theorem[量子 Singleton 界][
子空间 $C$ 能检出 $2e$ 个量子错误当且仅当它能纠正 $e$ 个量子错误。设 $q >= 2$。若 $C$ 是 $((n, K, d))_q$ 量子码且 $2(d - 1) <= n$，则 $K <= q^(n - 2(d - 1))$；若 $n < 2(d - 1)$，则 $K = 1$。每个 $[[n, k, d]]_q$ 量子码都满足 $k + 2d <= n + 2$。
]

#proof[
检错与纠错的等价由 $E_1^* E_2$ 支撑在至多 $2e$ 个坐标上直接得到。Singleton 界则把支撑在 $S$ 上的离散 Weyl 算子展开为局部算子，作 Parseval 恒等式并比较 Shor–Laflamme 权枚举式的系数。
]

特别地，任何计算基乘积态都不是 $d >= 2$ 的 $((n, 1, d))_q$ 量子码，因而四个量子比特全取同一基态的乘积态不能充当 $[[4, 0, 3]]_2$ 量子 MDS 码。

设 $E/F$ 为有限域的二次伽罗瓦扩张，$sigma$ 为其非平凡自同构。对字 $x in E^iota$ 逐坐标施加 $sigma$ 记作 $x^sigma$，对线性码 $C$ 记 $C^sigma = lr(\{ x^sigma | x in C \})$。共轭保持维数、极小 Hamming 距离与 MDS 性质。

#proposition[Hermitian 对偶与伽罗瓦下降][
记 $C^(perp, sigma)$ 为 $sigma$-Hermitian 对偶，$C^perp$ 为欧氏对偶，则 $C^(perp, sigma) = (C^sigma)^perp = (C^perp)^sigma$。因此 $C subset.eq C^(perp, sigma)$ 当且仅当 $C^sigma subset.eq (C^sigma)^perp$，且此时 $2 op("dim")_E C <= n$。设 $A$ 为 $E$ 上的矩阵，其右核非零、在逐坐标共轭下稳定且为 $E$-一维的，则方程 $A x = 0$ 在固定域 $F$ 上有非零解，当且仅当 $A$ 与逐项施加 $sigma$ 所得的矩阵行等价。
]

回到 $cal(H) = ell^2(F^iota, bb(C))$，其中 $F$ 为有限域。Heisenberg–Weyl 算子 $W(x, z)$（$x, z in F^iota$）的作用为 $W(x, z) psi (y) = chi(sum_i z_i y_i) psi(y + x)$，其中 $chi$ 为 $F$ 的标准加性特征；它们满足乘法律与伴随公式，辛正交的两元素给出可交换的算子，且每个 Weyl 算子都支撑在它的辛支集上。对辛迷向子空间 $S subset F^iota times F^iota$，即 $S subset.eq S^perp_s$，稳定子投影的像给出辛稳定子码，其维数满足 $|S| op("dim")_bb(C) cal(Q)_S = q^n$；若 $S^perp_s without S$ 中每个元素的辛权至少为 $d$，则该码能检出 $d - 1$ 个量子错误。

#theorem[Ashikhmin–Knill 稳定子定理][
设 $C subset E^iota$ 为 $sigma$-Hermitian 自正交的 $E$-线性码，$k = op("dim")_E C$，$1 <= d <= n + 1$。若 $C^(perp, sigma) without C$ 中每个字的 Hamming 权至少为 $d$，且 $C^perp without lr(\{ 0 \})$ 中每个字的权也至少为 $d$，则相应的 Hermitian 稳定子码是 $[[n, n - 2k, d]]_q$ 量子码。特别地，若 $C = lr(\{ 0 \})$ 或 $C$ 为 MDS 码，则它是 $[[n, n - 2k, k + 1]]_q$ 量子 MDS 码。
]

#proof[
稳定子投影由各个生成元的 $p$-挠谱投影的乘积给出，维数由特征平均的 Parseval 恒等式算出；检错条件则由 Weyl 算子在稳定子上的作用归结为对偶码的权条件。
]

在秘密共享方面，设 $P$ 为参与者集合。访问结构是授权联盟的族 $cal(A)$，对取超集封闭；每个授权联盟包含一个极小授权联盟，有限情形下每个非授权联盟含于一个极大非授权联盟。$(t, n)$ 阈值结构与加权阈值结构是基本例子；在有限参与者集上，非负实权给出的访问结构总可由严格正实权实现，而可由严格正整数权实现当且仅当可由严格正实权实现。

秘密共享方案由秘密集、随机性与各参与者的份额函数组成。组合意义下的无丢弃条件要求：非授权联盟看到的份额，对任何秘密都能由某个随机性重现。设方案满足该条件，记参与者 $i$ 可能得到的份额集合为 $Gamma_i$，信息率为 $rho = op("max")_i op("log") |Gamma_i| / op("log") |S|$。若 $|S| >= 2$ 且每个参与者都是必要的，则 $|S| <= |Gamma_i|$，从而 $rho >= 1$；$rho = 1$ 当且仅当每个 $|Gamma_i| = |S|$。带下界的分舱访问结构在只有一个舱时退化为阈值结构，在至少两个舱时没有单点授权联盟；对有限加法群 $G$（$|G| >= 2$）的 $(2, 2)$ 加法方案，以 $r$ 与 $s - r$ 为份额具有均匀完美保密性，因而是完美理想的。

线性码也能给出秘密共享。Ashikhmin–Barg 判据表明：若有限域 $K$ 上的线性码 $cal(C)$ 满足 $(q - 1) w_max (cal(C)) < q d(cal(C))$，则其每个非零码字都是极小的。

#theorem[Massey 对应与 Ding–Yuan 计数][
设 $cal(C)$ 为有限域 $K$（$|K| = q$）上长为 $n$、维数为 $k$ 的线性码，$i_0$ 为庄家坐标，方案取自对偶码 $cal(C)^perp$。则 $cal(C)^perp$ 的极小访问集与 $cal(C)$ 中满足 $c(i_0) = 1$ 的极小码字一一对应，对应为 $c arrow.r.bar lr(\{ p != i_0 | c(p) != 0 \})$。若 $cal(C)$ 的每个非零码字都是极小的且 $d(cal(C)^perp) >= 2$，则极小访问集恰有 $q^(k - 1)$ 个；参与者 $p$ 的坐标若是庄家坐标的标量倍，则 $p$ 属于所有极小访问集，否则它恰属于 $(q - 1) q^(k - 2)$ 个。
]

#proof[
对偶码中的码字在 $P$ 上为零蕴含在 $i_0$ 处为零，等价于 $cal(C)$ 中存在满足 $c(i_0) = 1$ 且在 $P$ 之外为零的码字，极小性遂对应码字的极小性。计数只需把满足 $c(i_0) != 0$ 的码字按非零标量归一化。
]

随机性提取在有限字母表上进行。分布 $p$ 的最小熵为 $H_infinity(p) = - op("log")_2 op("max")_u p(u)$；$k$-源是满足 $H_infinity(p) >= k$ 的分布，等价于每点概率至多 $2^(-k)$。映射 $E : U times S -> V$ 称为强 $(k, epsilon)$ 种子提取器，如果对每个 $k$-源 $p$，联合分布 $(E(X, Y), Y)$ 与均匀分布的统计距离至多 $epsilon$，其中 $Y$ 为独立均匀种子。种子取自有限集 $S$ 的族 $H : S times U -> V$ 称为 2-泛的，如果对任意 $x != y$，使 $H_s(x) = H_s(y)$ 的种子数不超过 $|S| / |V|$。

#theorem[剩余哈希引理][
设 $H : S times U -> V$ 为 2-泛哈希族，$p$ 为 $U$ 上的 $k$-源。则联合分布 $(H_S(X), S)$ 与均匀分布的统计距离至多 $frac(1, 2) sqrt(|V| 2^(-k))$。特别地，若 $|V| <= 4 epsilon^2 2^k$，则 $H$ 是强 $(k, epsilon)$ 种子提取器。
]

#proof[
记 $p$ 的碰撞概率为 $sum_u p(u)^2$，它不超过 $2^(-k)$。2-泛性给出联合分布的碰撞概率不超过 $frac(1 + (|V| - 1) sum_u p(u)^2, |S| |V|)$，再与 $ell^2$ 距离到总变差距离的估计合并即得结论。
]

有限域乘法族 $x arrow.r.bar pi(a x)$（$pi$ 为满的加法同态）与仿射族 $x arrow.r.bar pi(a x + b)$ 都是 2-泛的；取二元扩域到 $m$ 位比特串的坐标投影，即得大小为 $2^n$ 的二进 2-泛哈希族。反面结果表明：当 $K < |V|$ 且 $epsilon < 1 - K / |V|$ 时，任何映射都不是强 $(op("log")_2 K, epsilon)$ 种子提取器。

最后记录两类相关的密码学事实。设 $F$ 为有限域，$f : F -> F$，$c, a, b in F$。乘法 $c$-导数为 $D^c_a f(x) = f(x + a) - c f(x)$，$c$-差分均匀度是方程 $f(x + a) - c f(x) = b$ 的解数对 $a, b$ 的最大值，$c = 1$ 时要求 $a != 0$。对幂函数 $x arrow.r.bar x^d$，当 $c != 1$ 时该均匀度等于 $op("max")(op("max")_b lr(\{ x in F | (x + 1)^d - c x^d = b \}), op("gcd")(d, |F| - 1))$。另一方面，RSA 的正确性是初等的：若 $p, q$ 为不同素数且 $e d equiv 1 quad "mod" quad (p - 1)(q - 1)$，则对任意自然数 $m$ 有 $m^(e d) equiv m quad "mod" quad p q$。
