== Jordan–Banach 代数、指标配对与装配问题

设 $A$ 为 $C^*$-代数，$E, F$ 为其上的右 Hilbert $C^*$-模。映射 $T : E -> F$ 与 $S : F -> E$ 称为一对伴随，若对一切 $x in E$、$y in F$ 有 $ lr(chevron.l T x, y chevron.r)_A = lr(chevron.l x, S y chevron.r)_A $；存在这样的 $S$ 时称 $T$ 可伴随，可伴随算子构成 Banach 空间 $cal(L)_A(E, F)$。模上的正性估计 $ lr(chevron.l a dot.op x, a dot.op x chevron.r)_A <= norm(x)^2 dot.op (a^* a) $ 与右乘估计 $ norm(b dot.op x) <= norm(x) norm(b) $ 成立。对 $xi in F$、$eta in E$，广义秩一算子 $theta_(xi, eta)(zeta) = lr(chevron.l eta, zeta chevron.r)_A dot.op xi$ 可伴随，其伴随为 $theta_(eta, xi)$，并且 $norm(theta_(xi, eta)) <= norm(xi) norm(eta)$；秩一自同态张成的空间 $cal(F)_A(E)$ 是双边理想，其范数闭包记为 $cal(K)_A(E)$。

#proposition[紧算子理想的稳定性][
夹心、酉等价与分块对角直和都保持 $cal(K)_A(E)$。对任意不必有单位的 $C^*$-代数 $B$，左乘给出星代数同构 $B tilde.eq cal(K)_B(B)$ 与 $cal(M)(bb(C), B) tilde.eq cal(L)_B(B)$。在复 Hilbert 空间 $H$ 上，$cal(L)_bb(C)(H)$ 正是全体有界线性算子，$cal(K)_bb(C)(H)$ 正是经典的紧算子理想；例如 $ell^2(bb(N), bb(C))$ 上的恒等算子不属于后者。
]

在分次结构一侧，$bb(Z)/2bb(Z)$-分次的 $G$-$C^*$-代数带有与 $G$ 交换的对合自同构。$sigma$-单性要求存在递增的正收缩近似单位；含单位元的与可分的 $C^*$-代数都满足，而离散实直线上的 $C_0$ 代数不满足。分次 Clifford 张量积的第二步同构于 $M_2(bb(C))$，因而是非交换的。

设 $G$ 为离散群，$lambda_g$ 为 $ell^2(G, bb(C))$ 上的左正则酉算子。约化群 $C^*$-代数 $C^*_r(G)$ 是由 $lr(\{ lambda_g | g in G \})$ 生成的星子代数的范数闭包；群代数 $bb(C)[G]$ 到其中的典范映射是单射。泛函 $tau_G(T) = lr(chevron.l delta_1, T delta_1 chevron.r)$ 是 $C^*_r(G)$ 上忠实的迹态。

#theorem[Kadison–Kaplansky 型定理][
若对 $C^*_r(G)$ 的每个自伴投影 $p$ 都有 $op("Re") tau_G(p) in bb(Z)$，则 $C^*_r(G)$ 的自伴投影只有 $0$ 与 $1$，从而 $bb(C)[G]$ 没有非平凡幂等元。
]
#proof[忠实迹态在投影上取值于 $lr([0, 1])$，整性迫使其为 $0$ 或 $1$；Kaplansky 的公式 $p = e e^* z^(-1)$，其中 $z = 1 + (e - e^*)(e^* - e)$，把幂等元变为自伴投影。]

该结论对挠群不成立：$bb(C)[bb(Z)/2bb(Z)]$ 中的 $frac(1, 2)(1 + g)$ 是非平凡幂等元，它在 $C^*_r(bb(Z)/2bb(Z))$ 中的像是非平凡自伴投影，迹值为 $1/2$。

等变 Kasparov 环由带分次的右 Hilbert $C^*$-模、$G$-等变的零次表示与基本齐次算子组成。$KK^G(A, B)$ 是这些环生成的自由阿贝尔群对算子同伦关系的商，显式的旋转同伦给出 $[c] + [c^("op")] = 0$。用 Clifford 张量积定义分次群 $KK_i^G(A, B)$，实情形给出 $"KKR"_(p, q)^G(A, B)$，而 $K_i(B) = KK_i(bb(C), B)$。

#theorem[指标配对的性质][
设 $Q$ 为复 Hilbert 空间上的正交投影，$T_Q(U)$ 为 $U$ 到 $op("ran") Q$ 上的抽象 Toeplitz 压缩。若 $[Q, U]$、$[Q, V]$、$(V U - 1) Q$ 与 $(U V - 1) Q$ 皆为紧算子，则 $T_Q(U)$ 是 Fredholm 算子；当 $[Q, U_2]$ 为紧算子时 $op("ind") T_Q(U_1 U_2) = op("ind") T_Q(U_1) + op("ind") T_Q(U_2)$，并且 $op("ind") T_Q(U^*) = - op("ind") T_Q(U)$。
]
#proof[这是 Atkinson 定理应用于压缩算子的直接推论；紧扰动与连续同伦不改变指标。]

奇 Fredholm 模给出投影指标与酉指标两种配对，偶 Fredholm 模给出正手征算子 $D_p^+$ 及其伴随 $D_p^-$，后者对自伴投影总是 Fredholm 的。两种配对在酉共轭、紧扰动、正交直和与接近的投影之间不变，并沿连续投影族同伦不变；矩阵放大把模提升到有限矩阵代数上。在 $ell^2(bb(N), bb(C))$ 上，单边左移的指标为 $+1$，右移为 $-1$；由移位构造的偶 Fredholm 模与 $1$ 配对得 $-1$，把双边移位压缩到 Hardy 投影上得到指标 $-1$。

装配一侧，子群族 $cal(F)$ 非空且对子群与共轭封闭，$E_(cal(F))(G)$ 的不动点集在 $cal(F)$ 内可缩、在其外为空。有限群、$bb(Z)$、自由群、字双曲群、$"CAT"(0)$ 群、几乎连通的实 Lie 群与局部域上的线性群都属于 Farrell–Jones 类。

转向 Jordan 理论。单个元素生成的闭 Jordan 子代数是交换结合的 Banach 代数；任意 $C^*$-代数的自伴部分在对称化乘积 $frac(1, 2)(x y + y x)$ 下是 JB-代数，其中二次算子满足 $norm(U_a b) <= norm(a)^2 norm(b)$。

#theorem[序单位范数与纯态][
在含单位元的 JB-代数 $A$ 中，正锥由平方给出，范数等于使 $r dot.op 1 - a$ 与 $r dot.op 1 + a$ 皆为正元的 $r >= 0$ 的下确界。含单位元的 Jordan 同态自动压缩，且为等距映射当且仅当单射。态空间在弱星拓扑下紧；对非平凡的 $A$，
$ norm(a) = sup_(omega in cal(P)(A)) abs(omega(a)) $，
其中 $cal(P)(A)$ 是纯态集合。
]

Jordan 指数 $op("exp") a = sum_(n=0)^infinity frac(1, n!) a^n$ 绝对收敛，满足射线加法律 $op("exp")((s + t) dot.op a) = op("exp")(s dot.op a) op("exp")(t dot.op a)$，$op("exp")(-a)$ 是 $op("exp") a$ 的 Jordan 逆，并在 JB-代数中满足 $norm(op("exp") a) <= op("exp") norm(a)$ 与局部 Lipschitz 估计 $norm(op("exp") a - op("exp") b) <= op("exp")(max(norm(a), norm(b))) norm(a - b)$，因而连续。在结合的闭 Jordan 子代数内指数满足加法公式，沿射线的导数为 $a op("exp")(t dot.op a)$。

#theorem[广义 Lie–Trotter 公式][
设 $f$ 为含单位元 Jordan–Banach 代数中的曲线，$f(0) = 1$，在 $0$ 处可微且导数为 $c$。则 $op("exp") c = lim_(n -> infinity) (f(1/n))^n$，收敛在有界集上一致。任意括号树的多个因子、McCrimmon 二次算子分裂与归一化 Jordan 三重积都有相应的公式。
]
#proof[把曲线在 $0$ 处展开到二阶，利用 Cauchy 乘积的范数控制与指数级数的绝对收敛；二次分裂在 JB-代数中具有 $O(1/n^2)$ 的速率。]

复 JB*-代数在 Jordan–Banach 代数上附加共轭线性的对合。Jordan 酉 $u$ 满足 $u u^* = 1$ 与 $(u u) u^* = u$；斜自伴元的指数是 Jordan 酉，其二次算子是线性等距。任何复 $C^*$-代数的对称化代数典范地成为 JB*-代数。

实 Hilbert 空间 $V$ 上的自旋因子 $bb(R) plus.o V$ 配以范数 $abs(alpha) + norm(u)$ 是 JB-代数。自旋–Clifford 映射 $s : V -> B$ 满足自伴性、$s(u)^2 = norm(u)^2 dot.op 1$ 与非标量性，它诱导等距的 Jordan 嵌入 $(alpha, u) |-> alpha dot.op 1 + s(u)$ 到 $B$ 的自伴部分。

#theorem[Shirshov–Cohn 定理][
含单位元的 JB-代数中，任意两个元素生成的闭 Jordan 子代数等距地嵌入某个含单位元的复 $C^*$-代数的自伴部分；若代数本身已等距嵌入某个 $C^*$-代数的自伴部分，则该嵌入在二元生成子代数上的限制具有闭值域。
]
#proof[先处理已等距嵌入 $C^*$-代数自伴部分的特殊情形，再结合自旋因子的 Clifford 嵌入与二次算子的精确范数估计完成一般情形。]
