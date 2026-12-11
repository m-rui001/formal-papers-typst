== 半 Fredholm 算子、Toeplitz 指标与单值延拓性质

设 $E$、$F$ 为赋范空间，$T colon E -> F$ 为连续线性算子。记 $alpha(T) = "dim" "ker" T$ 与 $beta(T) = "dim" (F / "ran" T)$，二者取值于 $bb(N) union {infinity}$，分别称为零化度与亏量。若 $T$ 的值域闭且核有限维，则称 $T$ 为上半 Fredholm 算子，记作 $T in Phi_+(E, F)$；若 $T$ 的值域闭且余维有限，记作 $T in tilde(Phi)_-(E, F)$。两个缺陷均有限时，$T$ 是 Fredholm 算子。

#definition[扩展指标][连续线性算子 $T colon E -> F$ 的扩展指标 $"ind"_("ext")(T)$ 定义如下：两个缺陷均有限时取整数指标 $alpha(T) - beta(T)$；核有限而 $beta(T) = infinity$ 时取 $-infinity$；核无限维而 $beta(T)$ 有限时取 $+infinity$；其余情形取 $0$。]

#theorem[伴随对偶与 Kato 稳定性][设 $E$、$F$ 为 Hilbert 空间。则 $T^* in Phi_+(F, E)$ 当且仅当 $T in Phi_-(E, F)$；若 $T$ 有闭值域，则 $"ind"_("ext")(T^*) = -"ind"_("ext")(T)$。此外存在 $epsilon > 0$，使满足 $norm(S - T) < epsilon$ 的任意 $S colon E -> F$ 仍具有闭的有限余维值域，且 $beta(S) <= beta(T)$、$"ind"_("ext")(S) = "ind"_("ext")(T)$。]

#proof[上半 Fredholm 性是范数开条件，核的维数在扰动下不会突然增大；亏量的单调性来自值域的包含关系，指标则由两侧缺陷的局部不变性得到。]

Peetre 判据给出了上半 Fredholm 性的先验估计形式：设 $E$ 为实或复 Banach 空间，$T colon E -> F$ 连续线性，$K colon E -> G$ 紧，若存在 $C > 0$ 使 $norm(x) <= C norm(T x) + norm(K x)$ 对一切 $x in E$ 成立，则 $T in Phi_+(E, F)$；该估计只需在稠密子集上验证，也可带两个紧误差算子与任意实系数。证明在于此估计表明 $T$ 模紧算子有下界，于是核有限维，且 $T$ 在商去核之后下有界，从而值域闭。

指标沿连续族不变：设 $X$ 为拓扑空间，$A colon X -> cal(L)(E, F)$ 连续，且每个 $A x$ 上半 Fredholm，则 $x |-> "ind"_("ext")(A x)$ 局部常值，因而在每个预连通子集上为常数。特别地，连续路径的两端有相同的扩展指标；若路径上某点是 Fredholm 算子，则另一端也是 Fredholm 算子且指标相同；若某点可逆，则另一端为指标 $0$ 的 Fredholm 算子。对闭的有限余维值域算子族以及 Hilbert 空间上的下半 Fredholm 算子族，结论同样成立。紧算子族的 Bochner 积分仍为紧算子。

若存在连续线性 $L colon F -> E$ 使 $L compose T = "id"_E$，则称 $T$ 左可逆，记作 $T in G_l(E, F)$；右可逆类似。可逆当且仅当同时左可逆与右可逆。在 Hilbert 空间上，左可逆等价于单射且值域闭，右可逆等价于满射，且 $T^* in G_l(F, E)$ 当且仅当 $T in G_r(E, F)$。上半 Fredholm 算子 $T$ 若满足 $"ind"_("ext")(T) <= 0$，则称为上半 Weyl 算子，这等价于 $alpha(T) <= beta(T)$。据此定义左谱 $sigma_l(T)$、上半 Fredholm 谱 $sigma_("SF"+)(T)$ 与上半 Weyl 谱 $sigma_("aw")(T)$，后两者分别由 $T - lambda I$ 不属于 $Phi_+(E, E)$、不属于上半 Weyl 算子来刻画。

若对每个闭的无限余维子空间 $N subset.eq F$ 都有 $"ran" T + N != F$，则称 $T colon E -> F$ 严格余奇异。严格余奇异性对取负、数乘与前复合封闭，零算子严格余奇异；Banach 空间上严格余奇异算子按算子范数构成闭集。若 $T$ 的 Banach 转置 $T'$ 严格奇异，则 $T$ 严格余奇异；特别地紧算子都是严格余奇异的，而 $l^1(bb(N))$ 上的恒等算子不是。转置还给出对偶：$T'$ 上半 Fredholm 当且仅当 $T$ 具有闭的有限余维值域，反之亦然；$T$ 是 Fredholm 算子当且仅当 $T'$ 是 Fredholm 算子，且当 $T$ 有闭值域时 $"ind"_("ext")(T') = -"ind"_("ext")(T)$。赋范空间称为超射影的，若每个闭的无限余维子空间都含于某个闭的无限余维子空间 $N$，而商空间 $X / N$ 仍含有闭的无限余维子空间；完备内积空间都是超射影的。

#theorem[Gohberg–Krein 指标公式][设 $a in C(bb(T), bb(C))$，$T_a$ 为 $H^2(bb(T))$ 上由连续符号 $a$ 诱导的 Toeplitz 算子。则 $T_a$ 是 Fredholm 算子当且仅当 $a$ 在 $bb(T)$ 上处处不为零；此时 $"ind"(T_a) = -"wind"(a)$，其中 $"wind"(a)$ 是 $a$ 绕 $0$ 的环绕数。]

#proof[符号映射 $a |-> T_a$ 在 Calkin 代数中诱导等距的星代数同态，其核由紧算子理想给出，故 Fredholm 性等价于 $a$ 的可逆性。又 $a$ 可整体分解为 $e_("wind"(a))$ 与一个连续指数之积，而单侧移位的指标为 $-1$。]

此外 $norm(T_a) = norm(a)_infinity$，连续符号由其 Toeplitz 算子唯一确定；半交换子 $T_a T_b - T_(a b)$ 总是紧的，而 $T_a$ 紧当且仅当 $a = 0$。本质谱满足 $sigma_("ess")(T_a) = a(bb(T))$，谱 $sigma(T_a)$ 是 $a(bb(T))$ 与 $bb(C) without a(bb(T))$ 中含 $0$ 的连通分支之并，Browder 谱与 $sigma(T_a)$ 重合。环绕数在连续符号的单位群上局部常值。例如 $e_1(t) = e^(2 pi i t)$ 给出指标 $-1$ 的 Fredholm 算子；$1 + e_1 / 2$ 给出指标 $0$ 的可逆算子；$1 - e_1$ 在 $0$ 处消失，其 Toeplitz 算子既非 Fredholm 也非紧。

设 $E$ 为复赋范空间，$T colon E -> E$。称 $T$ 在 $z_0 in bb(C)$ 处具有单值延拓性质，若存在 $r > 0$，使对任意开集 $V subset.eq B(z_0, r)$ 与任意 $E$-值解析函数 $f$，只要 $(T - mu I) f(mu) = 0$ 对一切 $mu in V$ 成立便有 $f = 0$；若该性质在每点成立，则称 $T$ 具有单值延拓性质。具有该性质的点构成开集，缺陷集是闭集并含于 Drazin 谱；若 $z_0$ 不是谱的聚点，或 $T - z_0 I$ 广义 Drazin 可逆，则 $T$ 在 $z_0$ 处具有该性质；该性质在拓扑线性共轭下保持。若 $T - z_0 I$ 的下降有限，则 $T$ 在 $z_0$ 处具有该性质当且仅当 $T - z_0 I$ 的上升有限。设 $E$ 为复 Banach 空间：若 $T - z_0 I$ 具有闭的有限余维值域且 $T$ 在 $z_0$ 处具有单值延拓性质，则 $"ind"_("ext")(T - z_0 I) <= 0$；若 $T - z_0 I$ 上半 Fredholm 且其转置 $T'$ 在 $z_0$ 处具有该性质，则 $"ind"_("ext")(T - z_0 I) >= 0$。

#theorem[Bottcher 的分裂定理][设 $A in C(bb(T), M_n(bb(C)))$ 可逆，$H_m(A)$ 为块 Toeplitz 算子 $T_A$ 的 $m$ 阶有限截断，并令 $K(A) = "dim" "ker" T_A + "dim" "ker" T_(tilde(A))$。则当 $r < K(A)$ 时，$H_m(A)$ 的第 $r$ 小奇异值趋于 $0$；当 $r >= K(A)$ 时，它趋于分裂算子 $T_A plus.o T_(tilde(A))$ 在 $H_n plus.o H_n$ 上的第 $r$ 小奇异值。]

#proof[将有限截断按两个边界分解为直和，再用奇异值的变分刻画比较两侧的子空间；核的维数给出恰好 $K(A)$ 个趋于零的模态，其余模态由分裂算子的下奇异值控制。]
