== Cuntz 比较、有限维分类与 Kirchberg 代数的同伦唯一性

设 $A$ 为 $C^*$-代数。对 $epsilon > 0$ 与 $t in bb(R)$，记截断函数 $t arrow.r.bar "max"(t - epsilon, 0)$、平台函数 $t arrow.r.bar "min"("max"(t / epsilon, 0), 1)$ 与有理饱和函数 $t arrow.r.bar "max"(t, 0) / ("max"(t, 0) + epsilon)$；借助非保单位连续函数演算，它们作用于正元 $a$ 分别记作 $(a - epsilon)_+$、$g_epsilon (a)$ 与 $f_epsilon (a)$。

#definition[Cuntz 次序][
对 $a, b in A$，称 $a$ Cuntz 次于 $b$，记作 $a prec.eq b$，若对每个 $epsilon > 0$ 存在 $d in A$ 使 $norm(d^* b d - a) < epsilon$；这等价于存在序列 $(d_n)$ 使 $norm(d_n^* b d_n - a) -> 0$。若 $a prec.eq b$ 且 $b prec.eq a$，则称 $a$ 与 $b$ Cuntz 等价，记作 $a tilde.eq b$。
]

Cuntz 次序在正锥上自反且传递，并沿任意非保单位 $*$-同态保持；若 $0 <= a <= b$，则 $a prec.eq b$，而任意压缩 $d^* b d$ 均 Cuntz 次于 $b$。对正元 $a$、$r > 0$ 与 $c != 0$ 还有 $a tilde.eq a^r$ 与 $a tilde.eq norm(c)^2 a$，对任意 $x in A$ 有 $x^* x tilde.eq x x^*$，且 $a prec.eq b$ 与 $b >= 0$ 一起保证 $a$ 为正元。

#theorem[截断演算与投影的比较][
对 $a in A_+$ 与 $epsilon >= 0$，$(a - epsilon)_+$ 是正元，$(a - epsilon)_+ <= a$，$norm((a - epsilon)_+ - a) <= epsilon$ 且 $(a - epsilon)_+ prec.eq a$；两次截断满足半群律，而 $(a - epsilon)_+ = 0$ 当且仅当 $norm(a) <= epsilon$。若 $0 < delta < epsilon$，则存在 $c in A$ 使 $(a - epsilon)_+ = c^* (a - delta)_+ c$，平台函数亦给出相应的精确分解。对 $*$-投影 $p, q$，以下三条等价：$p prec.eq q$；存在 $d in A$ 使 $norm(d^* q d - p) < 1$；$p$ 在 Murray–von Neumann 意义下次于 $q$。
]

前一部分由函数演算的单调性与范数估计直接得到，分解式取自 Rørdam 的构造；投影情形利用谱隙，范数压缩严格小于 $1$ 时可在谱隙上构造部分等距元，从而恢复 Murray–von Neumann 次序。

#definition[迹维数与严格比较][
设 $tau : A -> bb(C)$ 为正线性泛函。$a$ 的迹维数（Cuntz 秩）定义为 $d_tau (a) = "sup"_(epsilon > 0) op("Re") tau (g_epsilon (a)) in [0, infinity]$，它同样可以用有理饱和函数 $f_epsilon (a)$ 计算。对正线性泛函的集合 $T_1$，称 $A$ 对正元具有严格比较，若对任意 $n$ 与 $0 <= a, b in M_n (A)$，只要 $b != 0$ 且对每个 $tau in T_1$ 都有 $d_(tau_n) (a) < d_(tau_n) (b)$，便有 $a prec.eq b$，其中 $tau_n (M) = sum_i tau (M_(i i))$；把 $d_(tau_n)$ 换成迹值即得投影的严格比较。
]

有 $d_tau (0) = 0$；$d_tau$ 在投影上取精确值，对 Cuntz 次序单调，并对 Cuntz 等价、幂与伴随不变（$d_tau (x^* x) = d_tau (x x^*)$），在正交正元上可加。正元的严格比较蕴含投影的严格比较；矩阵代数 $M_k (bb(C))$ 具有严格比较，其中存在非投影正元与单位元 Cuntz 等价，而 $bb(C) times M_3 (bb(C))$ 不具有严格比较。

设 $c, b$ 为正整数的有限重数向量，$A_c = product_i M_(c_i) (bb(C))$。保序群同态 $bb(Z)^(r_1) -> bb(Z)^(r_2)$ 与非负整矩阵一一对应，矩阵 $M$ 满足 $sum_j M_(i j) c_j <= b_i$ 时给出标准块对角 $*$-同态 $A_c -> A_b$。

#theorem[多重矩阵代数的 Bratteli–Elliott 分类][
设 $A_(d_1)$、$A_(d_2)$ 为多重矩阵代数。两个非保单位 $*$-同态 $phi, psi : A_(d_1) -> A_(d_2)$ 酉共轭，当且仅当它们在 $K_0$ 上诱导相同的同态；每个保序同态 $K_0 (A_(d_1)) -> K_0 (A_(d_2))$ 均可提升为 $*$-同态（保单位情形要求把单位类映到单位类，非保单位情形要求 $alpha (d_1) <= d_2$），且每个非保单位 $*$-同态都酉共轭于某个标准 Bratteli 同态。
]

#proof[在单纯坐标下 $K_0 (A_d) = bb(Z)^r$，其正锥为 $bb(N)^r$，提升由块对角嵌入给出；酉共轭则由各矩阵块上的初等酉轨道定理逐块比较得到。]

在具体 von Neumann 代数 $M$ 的子代数 $A$ 上，$C^*$-条件期望 $E : M -> A$ 称为忠实的，若 $E (x^* x) = 0$ 蕴含 $x = 0$；称为正规的，若它保持非空向上有向正元集的上确界。Feldman–Moore 意义下的 Cartan 子代数以忠实正规条件期望为其基本构件。

设 $A$ 为含单位纯无限单 $C^*$-代数。对任意非零正元 $a$，存在 $y in A$ 使 $y^* a y = 1$；由此 $A$ 含有任意有限多个两两正交的等距元，并且在 $bb(C)$ 上无限维；单性与纯无限单性在矩阵代数 $M_k (A)$ 上均保持。两个正交等距元在角投影 $p = 1 - s_0 s_0^*$ 上给出 $O_2$ 的生成元，而与这些生成元可交换的酉元可由显式的平面旋转路径连到 $(1 - p) + z p$。对不可约表示的向量态有 Akemann–Anderson–Pedersen 的纯态切除；结合核性的 CPAP 分解与 Choi 矩阵分解，可在任意有限子集上构造近似中心的精确正交等距元。记序列代数 $B_infinity = "ell"^infinity (bb(N), B) / c_0 (bb(N), B)$，其中存在与常值嵌入的像及给定有限族可交换的精确正交等距元，它们给出任意两个保单位 $*$-同态之间的精确交织等距元。

#theorem[Kirchberg–Phillips 同伦唯一性][
设 $A$ 为含单位、核的纯无限单 $C^*$-代数，$B$ 为含单位纯无限单 $C^*$-代数。若保单位 $*$-同态 $phi, psi : A -> B$ 同伦，则存在从单位元出发的连续酉元路径 $t arrow.r.bar u_t in B$，使 $u_t phi (a) u_t^* -> psi (a)$ 对每个 $a in A$ 成立，即 $phi$ 与 $psi$ 强渐近酉等价。
]

#proof[第一步用 $O_2$ 角分解与 Givens 旋转跟踪，把同伦提升为近似酉等价；第二步在序列代数中用精确的正交交织等距元把渐近关系化为单个酉共轭，并在各个 $O_2$ 角上逐段粘合由换位子构造的酉路径。]
