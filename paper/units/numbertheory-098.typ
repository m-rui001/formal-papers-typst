== 多二次域的二次子域、ζ 函数分解与类数公式

设 $K$ 为 $bb(Q)$ 的有限 Galois 扩张，并设其 Galois 群 $G = "Gal"(K / bb(Q))$ 的每个元素的阶都整除 $2$。此时 $G$ 交换，这样的扩张称为初等交换 $2$-扩张。多二次域 $bb(Q)(sqrt(d_1), dots, sqrt(d_n))$ 是其典型例子：若 $d_1, dots, d_n$ 的平方类无关，则 $[K : bb(Q)] = 2^n$。

#definition[二次子域与子域特征][
记 $cal(Q)(K)$ 为 $K / bb(Q)$ 的全体二次中间域。对每个 $F in cal(Q)(K)$，以 $D_F = "discr"(F)$ 记其基本判别式，并以 $chi_(D_F)$ 记导数为 $abs(D_F)$ 的本原二次 Dirichlet 特征。]

#theorem[二次子域的计数与符号][
初等交换 $2$-扩张 $K / bb(Q)$ 恰有 $[K : bb(Q)] - 1$ 个二次子域，它们与非平凡复特征 $G -> bb(C)^times$ 一一对应。若 $K$ 为数域，则 $K$ 全实当且仅当每个 $F in cal(Q)(K)$ 的判别式为正，全虚当且仅当至少有一个 $F in cal(Q)(K)$ 的判别式为负；全虚时判别式为负的二次子域恰有 $[K : bb(Q)] / 2$ 个，判别式为正的恰有 $[K : bb(Q)] / 2 - 1$ 个。]

#proof[指标为 $2$ 的子群与非平凡二次特征一一对应，Galois 对应又把前者等同于二次中间域。$G$ 传递地作用在无穷位上，故实嵌入的存在性可由二次子域判定；全虚时 $G$ 中有非平凡的复共轭自同构，实二次子域恰对应含该自同构的指标 $2$ 子群，计数随之得出。]

此外，$K$ 的单位秩等于各二次子域单位秩之和；单位群挠子群的阶 $w(K)$ 整除 $24$，且 $w(K) in \{2, 4, 6, 8, 12, 24\}$，上界由 $bb(Q)(i, sqrt(2), sqrt(-3)) = bb(Q)(zeta_(24))$ 取到。

#theorem[子域乘积判别式公式][
对初等交换 $2$-扩张 $K / bb(Q)$，有
$ abs("discr"(K)) = product_(F in cal(Q)(K)) abs("discr"(F)) $。
特别地，双二次域的判别式等于其三个二次子域判别式之积；例如 $"discr"(bb(Q)(i, sqrt(2))) = 256$，$"discr"(bb(Q)(sqrt(2), sqrt(3))) = 2304$。]

#proof[判别式等于各非平凡特征导数之积，而 $chi_(D_F)$ 的导数正是 $abs(D_F)$。两个例子分别用到 $-4, 8, -8$ 与 $8, 12, 24$ 三组二次子域判别式。]

在这样的数域中，任一素理想的剩余次数只能是 $1$ 或 $2$，$2$ 上方素理想的分歧指数整除 $4$。若 $p$ 上方有 $g$ 个素理想、剩余次数同为 $f$，则 $p$ 在其中不分歧的二次子域恰有 $g f - 1$ 个，并且局部 Euler 因子满足
$ (1 - X^f)^g = (1 - X) product_(F in cal(Q)(K)) (1 - chi_(D_F)(p) X) $。

#theorem[Brauer–Kuroda 分解][
设 $K / bb(Q)$ 为初等交换 $2$-扩张。则在 $"Re"(s) > 1$ 上
$ zeta_K(s) = zeta(s) product_(F in cal(Q)(K)) L(s, chi_(D_F)) $；
若 $[K : bb(Q)] > 1$，还有
$ zeta_K(s) zeta(s)^([K : bb(Q)] - 2) = product_(F in cal(Q)(K)) zeta_F(s) $。
两式都作为亚纯函数恒等式在 $s != 1$ 处逐点成立，且 $"Res"_(s = 1) zeta_K(s) = product_(F in cal(Q)(K)) L(1, chi_(D_F))$。]

#proof[把局部 Euler 因子恒等式逐素数相乘，并注意二次子域的 Dedekind ζ 函数等于 $zeta$ 与对应 $L$-函数之积，即得两式；再由解析延拓推广到 $s != 1$，在 $s = 1$ 处取留数。]

记 $E_"sub"(K)$ 为各 $cal(O)_F^times$（$F in cal(Q)(K)$）在 $cal(O)_K^times$ 中生成的子群，$mu(K)$ 为挠子群，并令 $Q(K) = [cal(O)_K^times : E_"sub"(K) mu(K)]$。Brauer–Kuroda 群环恒等式给出：$cal(O)_K^times$ 中每个单位的 $2^(n-1)$ 次幂都属于 $E_"sub"(K)$，故 $Q(K)$ 有限，且当 $[K : bb(Q)] = 2^n$ 时有 $Q(K) divides 2^((n - 1) r(K))$，其中 $r(K)$ 为单位秩。

#theorem[Kuroda 类数公式][
设 $[K : bb(Q)] = 2^n$。若 $K$ 全实，则
$ 2^(n(2^(n-1) - 1)) h(K) = Q(K) product_(F in cal(Q)(K)) h(F) $。
双二次情形给出 Herglotz 公式：全实时 $4 h(K) = Q(K) product_(F in cal(Q)(K)) h(F)$ 且 $Q(K) in \{1, 2, 4\}$；全虚且 $w(K) = 2$ 时 $2 h(K) = Q(K) product_(F in cal(Q)(K)) h(F)$ 且 $Q(K) in \{1, 2\}$。]

#proof[对 $K$ 及每个二次子域分别使用解析类数公式，再代入留数分解、判别式乘积公式以及符号与虚二次子域的计数；全实时还需用调节子恒等式 $Q(K) R(K) = 2^(n(2^(n-1) - 1)) product_(F in cal(Q)(K)) R(F)$ 消去调节子。全虚情形须按挠子群的阶加权，当 $K$ 既不含 $sqrt(-1)$ 也不含 $sqrt(-3)$ 时权化为 $1$。]

例如 $bb(Q)(sqrt(2), sqrt(3))$ 的三个二次子域类数均为 $1$ 且 $Q(K) = 4$，故 $h(K) = 1$；$bb(Q)(i, sqrt(5))$ 与 $bb(Q)(i, sqrt(2)) = bb(Q)(zeta_8)$ 的整数环均为主理想整环，而在 $bb(Q)(i, sqrt(3)) = bb(Q)(zeta_(12))$ 中单位 $eta = frac((1 + sqrt(3))(1 + i), 2)$ 给出 $Q(K) = 2$。

记 $S(K) = sum_(F in cal(Q)(K)) cal(O)_F subset cal(O)_K$ 为各子域整数之和构成的格，$R_"sub"(K)$ 为由这些 $cal(O)_F$ 生成的 $bb(Z)$-子代数。每个二次域有整基 $lr(\{1, omega_F\})$，其中 $omega_F = frac(D_F + sqrt(D_F), 2)$，于是 $S(K)$ 有一组显式整基，并且
$ [cal(O)_K : S(K)] = 2^(n 2^(n-1) + 1 - 2^n) $。
因此 $n >= 2$ 时该指数大于 $1$，双二次时等于 $2$；若双二次域有两个二次子域的判别式互素，则 $R_"sub"(K) = cal(O)_K$。在 $bb(Q)(sqrt(2), sqrt(3))$ 中，代数整数 $frac(sqrt(2) + sqrt(6), 2)$ 不属于 $S(K)$，说明指数 $2$ 确可达到。

称数域 $K$ 单生成，若存在代数整数 $theta$ 使 $bb(Z)[theta] = cal(O)_K$；若素数 $p$ 整除每个 $bb(Z)[theta]$ 在 $cal(O)_K$ 中的指数，则称 $p$ 为 $K$ 的公共指数因子。这两个性质在数域同构下不变。

#theorem[完全分裂障碍与多二次域判据][
若素数 $p < [K : bb(Q)]$ 在数域 $K$ 中完全分裂，则 $p$ 是 $K$ 的公共指数因子，因而 $K$ 不是单生成的。特别地，设 $K = bb(Q)(sqrt(d_1), dots, sqrt(d_n))$ 且 $d_i$ 平方类无关：若奇素数 $p < [K : bb(Q)]$ 不整除任何 $d_i$，且每个非空子集 $S$ 的乘积 $product_(i in S) d_i$ 都是模 $p$ 的平方，则 $K$ 不是单生成的；若 $d_i equiv 1 ("mod" 8)$ 且 $n >= 2$，则 $2$ 是公共指数因子，$K$ 也不是单生成的。]

#proof[完全分裂时 $(p)$ 分解为 $[K : bb(Q)]$ 个剩余次数为 $1$ 的素理想，而 $bb(F)_p[X]$ 中的首一线性多项式只有 $p$ 个，由 Dedekind 指数定理即得。二次特征在 $p$ 处的取值表明上述同余条件等价于 $p$ 在每个二次子域中完全分裂；$d_i equiv 1 ("mod" 8)$ 时 $2$ 在每个二次子域中完全分裂。]

例如 $bb(Q)(sqrt(7), sqrt(13))$ 不是单生成的，$3$ 是其公共指数因子；而 $bb(Q)(i, sqrt(2)) = bb(Q)(zeta_8))$ 是单生成的，说明上述条件不可略去。
