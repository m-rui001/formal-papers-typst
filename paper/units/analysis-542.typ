== 冯·诺依曼代数的空间张量积

设 $M_1$ 与 $M_2$ 分别是复希尔伯特空间 $H_1$ 与 $H_2$ 上的具体冯·诺依曼代数。记 $H_1 times.o H_2$ 为它们的希尔伯特张量积；对 $a in cal(B)(H_1)$、$b in cal(B)(H_2)$，以 $a times.o b$ 表示作用在初等张量上的初等张量算子。

#definition[空间张量积][
$M_1 overline(times) M_2$ 是 $H_1 times.o H_2$ 上由全体初等张量算子 $a times.o b$（$a in M_1$，$b in M_2$）生成的冯·诺依曼代数。
]

由于初等张量算子之集对伴随封闭，空间张量积的载体可以等价地描述为该算子集合的双中心化子；等价地，它是初等张量算子生成的含单位元的 $⋆$-子代数在弱算子拓扑下的闭包。由定义立刻得到 $a in M_1$、$b in M_2$ 时 $a times.o b in M_1 overline(times) M_2$，特别地左因子嵌入把 $M_1$ 送入张量积。当 $H_2$ 非平凡时，$a times.o 1$ 属于张量积当且仅当 $a in M_1$。张量积对两个变元单调：若 $M_1 subset.eq N_1$ 且 $M_2 subset.eq N_2$，则 $M_1 overline(times) M_2 subset.eq N_1 overline(times) N_2$。

张量积与“取生成的冯·诺依曼代数”可交换：若 $s_1 subset cal(B)(H_1)$ 与 $s_2 subset cal(B)(H_2)$ 是含单位元且对伴随封闭的生成集，则由 $lr(\{ a times.o b | a in s_1, b in s_2 \})$ 生成的代数等于 $"adjoin"(s_1) overline(times) "adjoin"(s_2)$。作为特例，
$ bb(C) 1 overline(times) bb(C) 1 = bb(C) 1 $，$cal(B)(H_1) overline(times) cal(B)(H_2) = cal(B)(H_1 times.o H_2)$，并且
$ (M_1 overline(times) cal(B)(H_2))' = M_1' overline(times) bb(C) 1 $；
左因子为全算子代数或标量代数时的对偶公式由对称性得到。空间张量积与交运算相容：
$ (M_1 inter N_1) overline(times) (M_2 inter N_2) = (M_1 overline(times) M_2) inter (N_1 overline(times) N_2) $。

#lemma[交换子的切片刻画][
算子 $T in cal(B)(H_1 times.o H_2)$ 属于 $(M_1 overline(times) M_2)'$ 当且仅当它与每个 $a times.o b$（$a in M_1$，$b in M_2$）交换；也当且仅当它与所有 $a times.o 1$ 及所有 $1 times.o b$ 交换。此时 $T$ 的任意左切片属于 $M_2'$，任意右切片属于 $M_1'$。若 $T in M_1 overline(times) M_2$，则其左切片属于 $M_2$，右切片属于 $M_1$。
]

#proof[
初等张量算子生成张量积，故只需检验与生成元的交换性；又因 $a times.o b = (a times.o 1)(1 times.o b)$，只需分别与两个因子上的放大算子交换。切片结论由切片算子与张量积中元素的交换关系直接计算得到。
]

循环与分离向量也沿张量积传递：若 $Omega_i$ 分别是 $M_i$ 的循环（或分离）向量，则 $Omega_1 times.o Omega_2$ 是 $M_1 overline(times) M_2$ 的循环（或分离）向量。有限维时无需取闭包，张量积即等于初等张量算子生成的含单位元的 $⋆$-子代数。

模理论方面，若 $p in M$ 是投影，记 $M_p = p M p$ 为角代数；若 $p' in M'$ 是投影，则 $M$ 在 $p' H$ 上限制所生成的代数，其交换子为角代数 $p' M' p'$，对偶地 $M_p$ 的交换子由 $M'$ 的压缩生成。此外，设 $q$ 为循环子空间 $overline(M xi)$ 上的投影，则 $M$ 限制到 $q H$ 后，$xi$ 仍是该限制代数的循环向量；若 $xi$ 原本是分离向量，则对限制代数仍为分离向量。

两个反线性算子 $J_1$、$J_2$ 分别满足 $chevron.l J_i x, J_i y chevron.r = chevron.l y, x chevron.r$ 时，它们在希尔伯特张量积上有唯一的反线性延拓 $J_1 times.o J_2$，在纯张量上逐因子作用并同样反转内积；当两个因子都是对合时其张量积也是对合。给定这样的 $J$ 与有界线性算子 $T$，$T arrow.r.bar J T J$ 是有界线性算子，称为 $T$ 关于 $J$ 的共轭。

#proposition[模共轭的张量分解][
设 $Omega_i$ 是 $M_i$ 的循环分离向量，$J_i$ 为相应的模共轭。则由 $J_1 times.o J_2$ 给出的共轭把 $M_1' overline(times) M_2'$ 双射地映到 $M_1 overline(times) M_2$ 上。
]

#proof[
在纯张量上，$ (J_1 times.o J_2)(a times.o b)(J_1 times.o J_2) = (J_1 a J_1) times.o (J_2 b J_2) $，而模共轭把 $M_i'$ 映到 $M_i$；再利用双边连续性延拓到整个空间张量积。
]

模酉群沿张量积同样分解：$U_1(t) times.o U_2(t)$ 是 $H_1 times.o H_2$ 上的酉算子群，且对每个向量强连续；纯张量映射关于两个变元联合连续。对 $A in cal(B)(H_1 times.o H_2)$，被积函数 $t arrow.r.bar (2 cosh(pi t))^{-1} U_(12)(t) A U_(12)(-t)$ 是 Bochner 可积的，范数被 $norm(A) norm(u) norm(v) / 2$ 控制。于是可定义弱算子积分
$ integral_(-infinity)^(infinity) e^(-2 pi i t s) frac(1, 2 cosh(pi t)) U_(12)(t) A U_(12)(-t) dif t $，它由内积恒等式唯一刻画。

#theorem[张量算子李雅普诺夫方程][
设 $A$ 是 $H_1 times.o H_2$ 上的有界算子，$R_1$、$R_2$ 是满足 $0 <= R_i <= 2$ 且 $R_i$ 与 $2 - R_i$ 均为单射的有界自伴算子。则两侧张量算子李雅普诺夫方程有唯一解，且该解由上述弱傅里叶模积分给出。
]

#proof[
以谱截断把 $R_i$ 的谱分解截到有界区间，得到相应的预解式恒等式，再令截断参数趋于无穷；唯一性由 $R_1 times.o 1 + 1 times.o R_2$ 及其补的谱分离保证。
]

最后是整个理论中最关键的结果，即 Tomita 交换定理。

#theorem[Tomita 交换定理][
对任意具体冯·诺依曼代数 $M_1$ 与 $M_2$，
$ (M_1 overline(times) M_2)' = M_1' overline(times) M_2' $。
]

#proof[
若 $M_i$ 各有分离向量，则在张量积上取循环分离向量并应用模共轭的张量分解即得结论。一般情形下，先以循环子空间上的投影作角化约化，把 $M_i$ 约化到具有循环分离向量的角代数，再用分离向量情形及角交换子公式拼回。
]

循环分离情形是这一论证的核心：张量积向量 $Omega_1 times.o Omega_2$ 对张量积既循环又分离，模共轭在两个因子上分解，从而直接给出交换定理。

#corollary[因子与中心][
$ M_1 overline(times) M_2 $ 的中心等于中心的空间张量积：$ Z(M_1 overline(times) M_2) = Z(M_1) overline(times) Z(M_2) $。因此两个因子的空间张量积仍是因子；若 $H_1$、$H_2$ 非平凡，则 $M_1 overline(times) M_2$ 是因子当且仅当 $M_1$ 与 $M_2$ 都是因子。
]

由生成集形式的交换定理，对含单位元且对伴随封闭的集合 $s_1$、$s_2$，由 $lr(\{ a times.o b | a in s_1, b in s_2 \})$ 生成的代数的交换子等于 $"adjoin"(s_1)' overline(times) "adjoin"(s_2)'$。例如在 $bb(C)^2$ 上取 $M = cal(B)(bb(C)^2) overline(times) bb(C) 1$，则 $M$ 是非交换因子，其平方张量积及其交换子都非交换。
