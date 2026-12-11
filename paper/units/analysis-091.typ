== 稳定秩与单位圆盘上的有界解析函数代数

设 $A$ 为含幺交换环。称 $(f_1, f_2) in A^2$ 为可逆对，若存在 $g_1, g_2 in A$ 使 $f_1 g_1 + f_2 g_2 = 1$；称它为可约对，若存在 $h in A$ 使 $f_1 + h f_2 in A^times$。可约对必可逆：若 $f_1 + h f_2 = u in A^times$，则 $f_1 u^(-1) + f_2 (h u^(-1)) = 1$。反之不然，整数环上 $(2, 5)$ 可逆而不可约，$(2, 4)$ 不可逆，$(1, 0)$ 可约。

#definition[稳定秩与有界单位 Bézout 解][
若 $A$ 中每个可逆对都可约，则称 $A$ 的 Bass 稳定秩为 $1$，记作 $"bsr"(A) = 1$。设 $A$ 为赋范交换环，若单位群 $A^times$ 在 $A$ 中依范数稠密，则称 $"tsr"(A) = 1$；若 $A^times$ 不稠密而 $A^2$ 中可逆对的集合依范数稠密，则称 $"tsr"(A) = 2$。对 $C in bb(R)$，称 $(f_1, f_2)$ 具有界为 $C$ 的单位 Bézout 解，若存在单位 $g_1 in A^times$ 及 $g_2 in A$ 使 $f_1 g_1 + f_2 g_2 = 1$，且 $norm(g_1), norm(g_1^(-1)), norm(g_2) <= C$。
]

#proposition[基本性质][
赋范交换环中，具有界单位 Bézout 解的对必可约；交换 Banach 环中，$"tsr"(A) = 1$ 推出 $"bsr"(A) = 1$。
]

#proof[
若 $f_1 g_1 + f_2 g_2 = 1$ 且 $g_1$ 为单位，则 $f_1 + (g_2 g_1^(-1)) f_2 = g_1^(-1)$ 为单位。后一断言是 Banach 环的一般不等式 $"bsr"(A) <= "tsr"(A)$ 在秩 $1$ 时的情形。
]

这些概念在最简单的环上即可区分：有理数域的 Bass 稳定秩为 $1$，而整数环不是；实数域的拓扑稳定秩为 $1$，因而不会等于 $2$。在实数域上，对 $(1, 0)$ 具有界为 $1$ 的单位 Bézout 解，而 $(0, 0)$ 对任何界都没有这样的解。

记 $D = B(0, 1) subset bb(C)$ 为开单位圆盘，$H^infinity_b(D)$ 为 $D$ 上有界解析函数组成的 Banach 代数。Schwarz 共轭反射 $f^*(z) = overline(f(overline(z)))$ 是 $C_b(D, bb(C))$ 上的等距对合，并保持 $H^infinity_b(D)$。其中满足 $f^* = f$ 的元称为实对称的；它们构成 $H^infinity_b(D)$ 的含幺实子代数 $H^infinity_(bb(R))(D)$，且在范数下闭，故自身为交换 Banach 代数。实对称性的典型例子是坐标函数 $z$，常值函数 $i$ 则不是。实轴刻画给出：$f in H^infinity_(bb(R))(D)$ 当且仅当对所有 $x in (-1, 1)$ 有 $op("Im") f(x) = 0$；并且 $H^infinity_(bb(R))(D)$ 中的对在该子代数中可逆，当且仅当它在 $H^infinity_b(D)$ 中可逆。

对 $f_1, f_2 in H^infinity_b(D)$，称 $f_1$ 在 $f_2$ 的实零点处具有常号，若对每个满足 $f_2(x) = 0$ 的 $x in (-1, 1)$ 都有 $op("Re") f_1(x) > 0$，或者都有 $op("Re") f_1(x) < 0$。对 $(1, z)$ 而言这是平凡成立的。其定量近似形式把条件 $f_2(x) = 0$ 换成 $abs(f_2(x)) < epsilon$。这一条件关于阈值 $epsilon$ 反单调，正阈值情形推出精确情形，并在正实数伸缩下保持。

#lemma[Corona 下界][
对 $f_1, f_2 in H^infinity_b(D)$ 记 $eta(f_1, f_2) = inf_(z in D) (abs(f_1(z)) + abs(f_2(z)))$。若 $f_1 g_1 + f_2 g_2 = 1$，则 $eta(f_1, f_2) >= (max(norm(g_1), norm(g_2)) + 1)^(-1) > 0$。特别地，每个可逆对都满足 $eta(f_1, f_2) > 0$。
]

#proof[
在每点 $z in D$ 对恒等式取模并用三角不等式，再取下确界即可。该下确界非负、不超过 $norm(f_1) + norm(f_2)$，且对非负实数正齐次。
]

#theorem[单位圆盘上的稳定秩定理][
其一（Treil）：对每个 $delta > 0$ 存在 $C >= 0$，使任意满足 $norm(f_1) <= 1$、$norm(f_2) <= 1$ 且 $eta(f_1, f_2) = delta$ 的对 $(f_1, f_2)$ 都具有界为 $C$ 的单位 Bézout 解。其二（Suárez）：$"tsr"(H^infinity_b(D)) = 2$。
]

在 Treil 定理的表述中，条件 $eta(f_1, f_2) = delta$ 可等价地换成逐点下界 $abs(f_1(z)) + abs(f_2(z)) >= delta$，两种表述经缩放互相转化。在该定理的假设下，满足此下界的对都可约，故 $"bsr"(H^infinity_b(D)) = 1$。另一方面，无需任何假设，每个单位 $u$ 都满足 $norm(z - u) >= 1$；由 Rouché 定理可知坐标函数 $z$ 不在单位群的范数闭包中，因此 $"tsr"(H^infinity_b(D)) >= 2$。结合 Suárez 定理，$H^infinity_b(D)$ 中任意一对都能在范数下被可逆对任意逼近，即可逆对的集合稠密。

#theorem[实对称子代数中的稳定化][
对任意 $delta > 0$ 与 $epsilon > 0$，存在 $C >= 0$，使 $H^infinity_(bb(R))(D)$ 中任意满足 $norm(f_1) <= 1$、$norm(f_2) <= 1$、$eta(f_1, f_2) = delta$ 且在 $f_2$ 的 $epsilon$-近似实零点处具有常号的对 $(f_1, f_2)$，都具有界为 $C$ 的单位 Bézout 解。
]

常号条件的必要性无需上述定理：$H^infinity_(bb(R))(D)$ 中每个可约对都在 $f_2$ 的实零点处具有常号，并且存在 $epsilon > 0$ 使近似形式成立。于是，在上述定理的假设下，$H^infinity_(bb(R))(D)$ 中的对可约，当且仅当它可逆且存在 $epsilon > 0$ 使近似常号条件成立。

#example[Bass 稳定秩的障碍][
在 $H^infinity_(bb(R))(D)$ 中，对 $(z, 4z^2 - 1)$ 可逆，因为 $z dot (4z) + (4z^2 - 1) dot (-1) = 1$；但 $4z^2 - 1$ 的实零点为 $plus.minus 1/2$，而 $z$ 在这两点取相反的符号，故常号条件不成立，该对不可约。因此 $"bsr"(H^infinity_(bb(R))(D)) >= 2$，从而 $"tsr"(H^infinity_(bb(R))(D)) >= 2$。
]
