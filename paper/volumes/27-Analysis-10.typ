#import "/paper/lib/preamble.typ": *
#let unit-label = "分析学"
#set document(title: "分析学（10/10）——Analysis", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[分析学（10/10）]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Analysis]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[15 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 约束预解式、度量投影与椭圆拟变分不等式的罚逼近

设 $X$ 为实 Hilbert 空间，内积记为 $lr(chevron.l x, y chevron.r)$，范数记为 $norm(x)$。设 $K subset X$ 非空、闭且凸，$psi : X -> bb(R)$ 为凸下半连续泛函。对 $z in X$，二次正则化泛函
$ v |-> frac(1, 2) norm(v - z)^2 + psi v $
在 $K$ 上有唯一极小点。

#definition[约束预解式与度量投影][
上述唯一极小点记作 $"prox"_(K, psi) z$，称为 $z$ 关于 $(K, psi)$ 的#emph[约束预解式]；它等同于把 $psi$ 与 $K$ 的示性函数相加后取通常的近端算子。取 $psi = 0$ 时，$"prox"_(K, 0) z$ 就是 $z$ 到 $K$ 的#emph[度量投影]，记作 $P_K z$。
]

#theorem[变分刻画与强非扩张性][
$w = "prox"_(K, psi) z$ 当且仅当 $w in K$ 且对所有 $v in K$ 有
$ lr(chevron.l z - w, v - w chevron.r) <= psi v - psi w. $
特别地，$w = P_K z$ 当且仅当 $w in K$ 且 $lr(chevron.l z - w, v - w chevron.r) <= 0$ 对所有 $v in K$ 成立。映射 $z |-> "prox"_(K, psi) z$ 与 $z |-> P_K z$ 都是强非扩张的，因而是全局 $1$-Lipschitz 的；$K$ 中每一点都是 $P_K$ 的不动点，映射 $z |-> z - P_K z$ 也是强非扩张的。
]

#proof[
变分刻画是把极小化问题的一阶条件限制在凸集 $K$ 上。把 $z_1, z_2$ 对应的两个不等式相加并利用 $psi$ 的凸性，得到
$ norm(w_1 - w_2)^2 <= lr(chevron.l w_1 - w_2, z_1 - z_2 chevron.r), $
再由 Cauchy–Schwarz 不等式得 $1$-Lipschitz 性；投影与投影补的情形分别是 $psi = 0$ 的特例与同一不等式的改写。
]

约束预解式的变分刻画把凸约束与单调算子纳入同一个不等式框架，由此得到变分不等式的两种解概念。

#definition[第二类变分不等式与拟变分不等式的解][
设 $A : X -> X$，$f in X$。称 $u in K$ 是第二类变分不等式的解，若对所有 $v in K$ 有
$ lr(chevron.l f, v - u chevron.r) <= lr(chevron.l A u, v - u chevron.r) + psi v - psi u. $
若把 $psi v$ 换成依赖状态 $u$ 的项 $j(u, v)$，即要求
$ lr(chevron.l f, v - u chevron.r) <= lr(chevron.l A u, v - u chevron.r) + j(u, v) - j(u, u), $
则称 $u$ 是椭圆拟变分不等式的解。当 $psi = 0$ 时，前者就是以 $x |-> A x - f$ 为算子的 Stampacchia 变分不等式；当 $j$ 与第一个变量无关时，后者回到前者。
]

对任意步长 $gamma > 0$，$u$ 是第二类变分不等式的解，当且仅当它是近端梯度映射 $v |-> "prox"_(K, gamma psi)(v - gamma (A v - f))$ 的不动点。

#theorem[Sofonea–Matei 存在唯一性定理][
设约束集 $K^* subset X$ 非空、闭且凸（一般情形中它随状态由 $j$ 决定），$A : X -> X$ 为 $m$-强单调且 $M$-Lipschitz 的算子，$0 < m <= M$。设 $j : X times X -> bb(R)$ 对每个 $eta$ 关于 $v$ 凸且下半连续，关于 $eta$ 连续，并存在常数 $alpha < m$ 使四点交叉差分满足
$ abs(j(eta, v) - j(eta, u) - j(eta', v) + j(eta', u)) <= alpha norm(eta - eta') norm(v - u). $
则对任意 $f in X$，存在唯一的 $u in K^*$ 使
$ lr(chevron.l f, v - u chevron.r) <= lr(chevron.l A u, v - u chevron.r) + j(u, v) - j(u, u), quad v in K^*. $
$j$ 与状态无关的特例给出第二类变分不等式的存在唯一性。
]

#proof[
把两个解的变分不等式相减，强单调性给出 $m norm(u_1 - u_2)^2$ 的下界，而四点交叉差分估计给出不超过 $alpha norm(u_1 - u_2)^2$ 的上界；$alpha < m$ 迫使 $u_1 = u_2$。存在性借助近端梯度不动点刻画与罚逼近的先验估计得到。
]

为去掉约束集 $K^* subset K$，引入外罚方法。称 $G : X -> X$ 是约束对 $(K, K^*)$ 的#emph[罚算子]，若 $G$ 单调、全局 Lipschitz，并与约束相容：对 $u in K$、$v in K^*$ 有 $lr(chevron.l G u, v - u chevron.r) <= 0$，且 $K^*$ 中的成员由这族不等式刻画。给定 $lambda > 0$，相应的罚化算子为 $A_lambda u = A u + frac(1, lambda) G u$。

#theorem[Sofonea–Tarzia 罚逼近定理][
在上述假设下，设 $K^* subset K$，$G$ 是 $(K, K^*)$ 的罚算子，$lambda_n > 0$ 且 $lambda_n -> 0$，$f_n -> f$ 于 $X$。则对每个 $n$，罚拟变分不等式
$ lr(chevron.l f_n, v - u_n chevron.r) <= lr(chevron.l A u_n + frac(1, lambda_n) G u_n, v - u_n chevron.r) + j(u_n, v) - j(u_n, u_n), quad v in K, $
有唯一解 $u_n in K$，并且 $u_n$ 在 $X$ 中强收敛到目标拟变分不等式的唯一解 $u^* in K^*$。
]

#proof[
罚化算子仍强单调且 Lipschitz，故唯一可解性沿用存在唯一性定理。相容性使罚项在 $K^*$ 上消失；结合 $lambda_n -> 0$ 时的先验估计可得 $(u_n)$ 有界且为 Cauchy 列，其极限满足目标不等式，再由唯一性识别为 $u^*$。条件 $f_n -> f$ 用于把罚不等式中的数据换成目标数据。
]

一个具体例子是双投影罚算子 $G x = 2x - P_K x - P_(K^*) x$：它全局 $2$-Lipschitz，在 $K$ 上化为 $x |-> x - P_(K^*) x$，从而满足罚算子的全部条件。

定理中的两个条件都是严格的。在 $lr([0, 1]) subset bb(R)$ 上取 $A$ 为恒等算子与 $j(eta, v) = - eta v$，此时 $m = M = alpha = 1$，其余假设成立，但解不唯一。另一方面，取 $K = K^* = bb(R)$、$A$ 为恒等算子、$j = 0$、$lambda_n = frac(1, n + 1)$、$f = 0$ 以及不收敛的右端项序列 $f_n$，罚问题的解不再收敛到目标解。

#example[平面 Coulomb 型摩擦基准][
取 $X = bb(R)^2$ 与摩擦泛函 $j(eta, v) = frac(1, 2) norm(eta) norm(v)$。以 $(3/5, 4/5)$ 为参考单位力时，单位闭圆盘 $lr(\{ v | norm(v) <= 1 \})$ 上的拟变分不等式有显式解 $(6/25, 8/25) = frac(2, 5)(3/5, 4/5)$，可直接验证。在嵌套圆盘 $lr(\{ v | norm(v) <= 1 \}) subset lr(\{ v | norm(v) <= 2 \})$ 上，双投影罚算子给出唯一可解性与罚解的强收敛。
]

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

== 相关布尔信源、层投影与输出散度

设 $I$ 为有限坐标集，记 $Omega_I = lr(\{ +1, -1 \}^I)$ 为布尔串空间，其上赋均匀分布。对 $S subset I$，Walsh 特征标定义为 $chi_S (x) = product_(i in S) x_i$。任意实值函数 $f : Omega_I -> bb(R)$ 有展开 $f = sum_S hat(f)(S) chi_S$，其中 $hat(f)(S) = 2^(-abs(I)) sum_(x in Omega_I) f(x) chi_S (x)$。记 $T_rho$ 为相关系数 $rho$ 的噪声算子。

#definition[相关布尔信源][
  设 $rho in [-1, 1]$。$rho$-相关均匀布尔信源是 $Omega_I times Omega_I$ 上的概率测度 $P_rho$，其点质量为
  $ P_rho (x, y) = 2^(-abs(I)) product_(i in I) frac(1 + rho x_i y_i, 2) . $
  等价地，先取 $X$ 均匀，再逐坐标独立地以概率 $(1 - rho)/2$ 翻转 $X$ 的坐标得到 $Y$。
]

#definition[齐次层与带符号独裁者][
  函数 $f$ 称为第 $k$ 层齐次的，若对所有满足 $abs(S) != k$ 的 $S subset I$ 均有 $hat(f)(S) = 0$。函数 $f$ 称为带符号独裁者，若存在坐标 $i in I$ 使 $f(x) = x_i$ 对一切 $x$ 成立，或 $f(x) = -x_i$ 对一切 $x$ 成立。
]

每个特征标 $chi_S$ 是第 $abs(S)$ 层齐次的，因此齐次层是特征标按次数的分级。

#theorem[噪声算子与噪声稳定性][
  设 $f$ 为第 $k$ 层齐次函数且 $k > 0$。则 $T_rho f = rho^k f$，并且
  $ "Stab"_rho (f) = rho^k W^k [f], quad W^k [f] = sum_(abs(S) = k) hat(f)(S)^2 . $
]

#proof[
  噪声算子在每个特征标上是对角的，其特征值为 $rho^(abs(S))$，故齐次函数被按层缩放；与自身的内积即给出稳定性恒等式。
]

#theorem[一层的分类][
  取值于 $lr(\{ +1, -1 \})$ 的函数 $f$ 是第一层齐次的，当且仅当它是带符号独裁者。
]

#proof[
  第一层齐次函数形如 $sum_i hat(f)(lr(\{ i \})) x_i$；取值为 $plus.minus 1$ 迫使展开中恰有一个系数非零且其绝对值为 $1$。反向显然。
]

这一分类不能推广到第二层。在四个坐标 $lr(\{ 0, 1, 2, 3 \})$ 上令
$ g = frac(1, 2) lr(( chi_(lr(\{0, 2\})) + chi_(lr(\{0, 3\})) + chi_(lr(\{1, 2\})) - chi_(lr(\{1, 3\})) )) , $
则 $g$ 取值于 $plus.minus 1$ 且为第二层齐次，但不等于任何 $plus.minus chi_S$。

给定 $f, g : Omega_I -> bb(R)$，记 $P_rho^((f, g))$ 为输出对 $(f(X), g(Y))$ 在 $bb(R)^2$ 上的联合分布；当参数取遍 $bb(R)$ 时，以截断 $max(-1, min(1, rho))$ 延拓为单参数族。边缘概率为 $"Pr"[f(X) = +1] = frac(1 + hat(f)(emptyset), 2)$，归一化协方差参数为
$ theta_rho (f, g) = frac(1, 4) lr(( lr(chevron.l f, T_rho g chevron.r) - hat(f)(emptyset) hat(g)(emptyset) )) . $

#theorem[输出散度与 Fisher 信息恒等式][
  设 $f, g$ 取值于 $lr(\{ +1, -1 \})$。则输出联合分布相对于边缘乘积分布的 Kullback–Leibler 散度有精确恒等式：当 $f, g$ 无偏时由 $theta_rho (f, g)$ 给出；当 $f, g$ 同为第 $k$ 层（$k > 0$）时亦有精确恒等式。又分布族 $rho |-> P_rho^((f, g))$ 在 $(-1, 1)$ 上的得分与 Fisher 信息可精确计算，并在无偏且 $abs(lr(chevron.l f, T_rho g chevron.r)) < 1$ 时以及同层情形下各有一显式公式。
]

#proof[
  布尔值性使输出分布只落在四个点上，其质量由两个边缘概率与 $theta_rho (f, g)$ 决定；对数比直接化为 $theta_rho$ 的函数。对参数求导并在四个点上求和即得得分与 Fisher 信息的表达式；同层情形中噪声算子化为乘子 $rho^k$。
]

相关布尔散度猜想断言：对任意 $n$、任意 $rho_0, rho_1 in (-1, 1)$ 以及取值于 $plus.minus 1$ 的 $f, g$ 定义在 $n$ 个坐标的布尔串空间上，两个相关系数下输出分布的散度满足一个由噪声算子内积给出的普适上界。Amari–Kobayashi 猜想断言：同一分布族在 $rho$ 处的 Fisher 信息不超过由各层的 $k^2 rho^(2 k - 2)$ 及其归一化因子组成的显式上界。二者在一般情形仍是未解决的问题。

#theorem[猜想的无条件验证][
  对任意有限坐标集 $I$ 及 $1 <= k <= abs(I)$，上述两个猜想对每一对第 $k$ 层布尔值函数成立。此外，两个猜想对所有 $n <= 1$ 成立。
]

#proof[
  同层情形中噪声算子在内积里化为乘子 $rho^k$，输出分布与 Fisher 信息于是可以显式写出，所得表达式与猜想中的界逐项比较即得。$n <= 1$ 时只有常数函数与带符号独裁者，直接验证即可。
]

界在坐标独裁者 $d(x) = x_0$ 以及任意非空特征标 $chi_S$ 上被精确达到。在两个坐标的立方体上取 $rho = 3/4$，全奇偶函数（$k = 2$）的 Fisher 信息严格大于独裁者（$k = 1$）的 Fisher 信息。四个坐标上的非特征标二层函数给出另一个基准例子。

== 算子代数的结构与分类

设 $H$ 为复希尔伯特空间，$M subset.eq cal(B)(H)$ 为具体冯·诺依曼代数。对自伴投影 $p in M$，记 $p H$ 为 $1 - p$ 的核；$M$ 中算子到 $p H$ 的压缩所成的代数 $p M p$ 称为 $M$ 在 $p$ 处的角代数。它仍是作用在 $p H$ 上的冯·诺依曼代数，在 $p = 1$ 时与 $M$ 典范同构，并保持投影中心性与注入性。若 $(M, D)$ 是 $"II"_1$ 型因子而 $p != 0$，则 $(p M p, D_p)$ 仍是 $"II"_1$ 型因子，其中 $D_p (x) = D(p)^(-1) D(x)$ 是按 $p$ 归一化的维数函数。

#lemma[投影比较][在任意具体冯·诺依曼代数 $N$ 中，对任意两个自伴投影 $e, f in N$，存在中心投影 $z in Z(N)$，使 $z e prec z f$ 且 $(1 - z) f prec (1 - z) e$。]

特别地，因子中任意两个投影可比较。投影 $e$ 的中心支撑是闭线性张成 $lr(\{ a e a^* | a in N \})$ 的正交投影，它刻画交换投影的分解，并把非零交换投影经由部分等距送入极大交换子代数。扩散性保证分割的任意性：在没有非零交换投影的有限冯·诺依曼代数中，任意非零投影含有相互等价的正交子投影，并可分成任意多份等价投影；配合正规迹的完全可加性与中心二分，可在非零中心子投影上把有限个自伴元同时块对角化。

#definition[注入性与近似有限维][称 $M$ 为注入的，若存在从 $cal(B)(H)$ 到 $M$ 的保单位完全正收缩投影；称 $M$ 为近似有限维的，若 $M$ 可由一列递增的有限维 $*$-子代数按强算子拓扑逼近。]

注入性对约化、矩阵放大与换位封闭：若 $M$ 注入，则 $p M p$ 与 $M_n (M)$ 注入，并且 $M$ 注入当且仅当其换位 $M'$ 注入。离散群的酉交叉积在群顺从时保持注入性，二进交叉积是其特例；逐块矩阵代数同样保持注入性。反过来，近似有限维代数总是注入的。

#theorem[Connes–Haagerup 分类][在可分希尔伯特空间上，$M$ 注入当且仅当 $M$ 近似有限维；任意两个可分的注入 $"II"_1$ 型因子彼此 $*$-同构，任意两个近似有限维的 $"II"_infinity$ 型因子亦然。]
#proof[有限维子代数所生成的紧酉群上的 Haar 平均给出近似有限维代数到自身的完全正逼近；可分情形下用可数稠密性把这种逼近与换位不变性结合起来，再由因子的结构定理得到唯一性。]

可分性不可省略：在不可分的希尔伯特空间上，$cal(B)(H)$ 注入却不近似有限维。自由群因子 $L(bb(F)_2)$ 是不可注入的因子；若可数离散群 $G$ 的群冯·诺依曼代数 $L(G)$ 近似有限维，则 $G$ 顺从。

在子代数一侧，$A$ 是 $M$ 的极大交换子代数，若 $A' inter M = A$；其酉正规化子生成的冯·诺依曼代数含于 $M$，并包含相对换位 $A' inter M$。Cartan 子代数是其正规化子生成整个 $M$、且存在忠实正规条件期望的极大交换子代数；$cal(B)(H)$ 中没有扩散的 Cartan 子代数。称 $M$ 强实体，若每个扩散注入子代数的正规化子代数仍注入；有限维代数总是强实体的。Popa 的双模交织关系以渐近正交性之否定来定义：若某个酉元把 $Q$ 共轭进 $B$，则 $Q prec_M B$。

#proposition[强实体性的阻碍][非注入的强实体冯·诺依曼代数既不含扩散的注入 Cartan 子代数，也不存在含注入因子的交换 $"II"_1$ 型分解。]

在 $C^*$-代数一侧，紧稳定化 $cal(K) times.o A$ 是有限支撑矩阵代数按归纳 $C^*$-范数的完备化；上左角嵌入 $A arrow.r.hook cal(K) times.o A$ 在 $K_0$ 与 $K_1$ 上诱导双射。锥 $C A$、悬置 $S A$ 与环路代数 $L A$ 分别由在端点消失或首尾相等的连续路径组成；锥可缩，悬置保持正合性。

#theorem[Bott 周期性][对任意（可以不含单位元的）复 $C^*$-代数 $A$，存在自然的群同构 $K_1 (S A) tilde.eq K_0 (A)$，并与 $*$-同态相容。]
#proof[沿 Cuntz 的 Toeplitz 扩张进行：平凡作用下的整数交叉积等同于 $C(bb(T), A)$，Toeplitz 核的 $K_0$ 消失，于是扩张的连接同态为双射，再与紧稳定化的 $K_0$ 稳定性复合。]

设 $alpha$ 为含单位 $C^*$-代数 $A$ 的 $*$-自同构。$A$ 关于 $alpha$ 的整数交叉积具体实现为 $ell^2(bb(Z), H)$ 上由正则协变表示与双侧移位生成的闭 $C^*$-子代数；它由 $A$ 与移位酉元上的取值唯一确定，并满足到任意含单位 $C^*$-代数的泛性质。核性对矩阵代数、有限直积与整数交叉积封闭，后者的逼近由 Følner 窗口压缩与归一化协变重构给出。

== 有界 $C^{1,alpha}$ 区域上层位势的 Schauder 理论

设 $Omega subset.eq bb(R)^n$（$n >= 2$）为有界 $C^{1,alpha}$ 区域，$0 <= alpha <= 1$，记 $nu_Omega$ 为外单位法向，$sigma$ 为 $partial Omega$ 上的欧氏曲面测度。局部地，$partial Omega$ 由图卡给出；每个图卡决定一个刚性仿射等距 $bb(R)^n tilde.eq bb(R) times bb(R)^(n-1)$，它把图卡的图像点等同于标准的法向图嵌入，并在该片上把 $nu_Omega$ 与图卡的外法向一致起来。有界性给出 $overline(Omega) subset.eq B(0,R)$，而 $C^{1,alpha}$ 性保证 $sigma(partial Omega) < infinity$。对有界 Lipschitz 区域，曲面测度满足一致的球估计 $sigma(B(x,r) inter partial Omega) <= C r^(n-1)$；由此得到弱奇异核在曲面上的可积性：当 $0 <= beta < n-1$ 时，

$ integral_(partial Omega inter B(x,delta)) norm(x-y)^(-beta) dif sigma(y) <= C delta^(n-1-beta) $

而当 $gamma > n-1$ 时，在球外有

$ integral_(partial Omega without B(x,r)) norm(x-y)^(-gamma) dif sigma(y) <= C r^(n-1-gamma) $

图卡上的变量替换把这些积分化为 $bb(R)^(n-1)$ 上的积分，紧集上有限的光滑单位分解则把它们拼接成整体结论。

#lemma[法向弦估计][对任意 $x, y in partial Omega$，有 $abs(lr(chevron.l x - y, nu_Omega(y) chevron.r)) <= C norm(x-y)^(1+alpha)$；交换 $x, y$ 的对称形式同样成立。]
#proof[在图卡坐标下把弦向量分解为切向与法向分量，切向分量与法向的一阶项相消，余下的误差由法向的 $alpha$-Hölder 连续性控制；再用有限覆盖取一致的常数。]

法向弦估计是层位势核估计的核心输入。有界 $C^{1,alpha}$ 区域及其外部 $overline(Omega)^c$ 各只有有限多个连通分支，每个分支仍是边界包含于 $partial Omega$ 的有界 $C^{1,alpha}$ 区域，外法向与曲面测度由限制或取负得到，因此下述结论可对各分支分别应用。

#theorem[Gauss–Green 公式与 Green 恒等式][设向量场 $F$ 在 $overline(Omega)$ 上连续、在 $Omega$ 内为 $C^1$ 且散度有界，则

$ integral_Omega op("div") F dif x = integral_(partial Omega) lr(chevron.l F(x), nu_Omega(x) chevron.r) dif sigma(x) $

对在 $Omega$ 内 $C^2$、在 $overline(Omega)$ 上 $C^1$ 的函数 $u, v$，相应的极化 Green 第一恒等式成立。]
#proof[先在平移后的上图上对紧支向量场证明散度公式，此时积分化为竖直边界迹的积分；再用图卡与单位分解把它搬到 $partial Omega$ 上。Green 恒等式是对 $u nabla v - v nabla u$ 应用散度公式的结果。]

把 Green 恒等式用于调和函数，即得内、外区域的 Green 表示公式：$Omega$ 内的调和函数由其边界值与法向导数表示，$overline(Omega)^c$ 上在无穷远调和的函数有相应的外部表示。

为把位势的梯度化为切向运算，引入 Maue 切向旋度算子：对常向量 $v, w in bb(R)^n$ 与 $mu in C^{1,alpha}(partial Omega)$，

$ M_(v,w) mu(z) = lr(chevron.l nu_Omega(z), v chevron.r) lr(chevron.l nabla_T mu(z), w chevron.r) - lr(chevron.l nu_Omega(z), w chevron.r) lr(chevron.l nabla_T mu(z), v chevron.r) $

它线性连续地作用于 $C^{1,alpha}(partial Omega)$，切向梯度满足乘积法则，并且

$ integral_(partial Omega) M_(v,w) mu dif sigma = 0, quad integral_(partial Omega) phi M_(v,w) mu dif sigma = - integral_(partial Omega) (M_(v,w) phi) mu dif sigma $

这是 Gauss–Green 公式在曲面上的分部积分形式。

设 $S_n$ 为 $bb(R)^n$ 的基本解，单层位势与双层位势分别为 $v_Omega[mu](x) = integral_(partial Omega) S_n(x-y) mu(y) dif sigma(y)$ 与 $w_Omega[mu](x) = integral_(partial Omega) partial_(nu_Omega(y)) S_n(x-y) mu(y) dif sigma(y)$。

#theorem[层位势的正则性与跳跃关系][设 $n >= 3$，$0 < alpha < 1$。对 $mu in C^{0,alpha}(partial Omega)$，位势 $v_Omega[mu]$ 在 $bb(R)^n$ 上连续、在 $partial Omega$ 外调和且在无穷远调和，$w_Omega[mu]$ 在 $partial Omega$ 外调和且在无穷远调和；两者在 $Omega$ 内以及在任一包围 $overline(Omega)$ 的壳层内都满足 $C^{1,alpha}$ 估计，其范数由 $norm(mu)_(C^{0,alpha})$ 控制。$v_Omega[mu]$ 的梯度在 $partial Omega$ 两侧都有 $C^{0,alpha}$ 极限，法向导数满足跳跃关系；$w_Omega[mu]$ 的法向导数在穿过 $partial Omega$ 时连续。]
#proof[用 Maue 分解把梯度写成单层位势对切向核的导数，法向弦估计给出切向换位核的弱奇异性以及 $C^{0,alpha}$/$C^0$ 插值估计，从而得到梯度的一致 Hölder 估计；在图卡上把核分为主部与余项，主部给出跳跃，余项由法向弦估计控制。]

以 $W_(partial Omega)$、$W^*_(partial Omega)$、$V_Omega$ 分别记双层、伴随双层与单层边界算子。弱奇异核估计给出 $W_(partial Omega): C^0(partial Omega) -> C^{0,alpha}(partial Omega)$ 的连续线性性，$W^*_(partial Omega)$ 在 $C^{0,alpha}(partial Omega)$ 上有界，且二者关于 $L^2(partial Omega)$ 配对互为伴随；常密度情形下 $w_Omega[1] = 1$ 于 $Omega$ 内。

#theorem[紧性与 Fredholm 性质][$W^*_(partial Omega)$ 作为 $C^{0,alpha}(partial Omega)$ 的自同态是紧算子，$V_Omega$ 作为 $C^{0,alpha}(partial Omega)$ 的自同态、$W_(partial Omega)$ 作为 $C^{1,alpha}(partial Omega)$ 的自同态也都是紧算子；对任意 $c != 0$ 与 $tau in bb(R)$，算子 $c "id" + tau W^*_(partial Omega)$ 是指标为 $0$ 的 Fredholm 算子。]
#proof[由 $C^{0,alpha}$ 到 $C^0$ 的定量插值估计，对每个 $eta > 0$ 用紧嵌入把算子范数压到 $eta$ 量级，再应用抽象的 $epsilon$-插值紧性判据；Fredholm 结论是紧扰动的标准结果。]

#theorem[Dirichlet 问题的可解性][对任意有界 $C^{1,alpha}$ 区域（不要求 $Omega$ 或 $overline(Omega)^c$ 连通），内、外 Dirichlet 问题在 $C^{1,alpha}$ 类中整体可解：给定边界值，存在唯一的 $u in C^{1,alpha}(overline(Omega))$ 在 $Omega$ 内调和并取该边界值；外部问题同样可解，其解在无穷远调和。]
#proof[在 $C^{1,alpha}(partial Omega)$ 上对 $plus.minus (1/2) "id" + W_(partial Omega)$ 作有限秩紧扰动，由 Fredholm 理论得到可解性；唯一性则由连通分支分解以及法向导数消失的调和函数必为常数这一事实得到。]

#corollary[单层位势的同构定理][$V_Omega: C^{0,alpha}(partial Omega) arrow.l.r.double C^{1,alpha}(partial Omega)$ 是连续线性同构。若 $Omega$ 连通，则 $(1/2) "id" - W^*_(partial Omega)$ 的核是一维的，由平衡密度 $mu_"eq" = V_Omega^(-1) 1$ 张成，且 $integral_(partial Omega) mu_"eq" dif sigma < 0$。]
#proof[同构性由内、外 Dirichlet 可解性与跳跃关系给出；核的刻画由伴随关系与常值函数的单层位势表示得到。]

== 热半群乘子与高斯热核的估计

设 $(Y, rho, mu)$ 为度量测度空间，$B(x, r)$ 为以 $x$ 为心、$r$ 为半径的开球。齐次型空间上的热半群乘子理论所需的体积假设如下。

#definition[体积条件][
称 $mu$ 满足指标为 $(d, C_d)$ 的多项式体积倍增条件 (D)，若 $d > 0$、$C_d > 0$，且对任意 $x in Y$、$r > 0$ 与 $gamma >= 1$ 有
$ mu(B(x, gamma r)) <= C_d gamma^d mu(B(x, r)). $
若对每个球还有 $0 < mu(B(x, r)) < infinity$，则称球体积正有限。条件 (Y) 是指：对每个 $x in Y$，$r |-> mu(B(x, r))$ 是从 $(0, infinity)$ 到 $(0, infinity)$ 的双射。多项式倍增与闭球倍增条件可以互相转换；结合正有限球体积即得到闭球倍增的度量测度空间。
]

在 $L^2(mu)$ 上，热半群由 $bb(R)$ 上的投影值测度 $E$ 生成。称 $E$ 非负，若 $E((-infinity, 0)) = 0$。对 $op("Re") z >= 0$，符号 $lambda |-> op("exp")(-z lambda)$（在负半轴取零）是有界 Borel 可测函数，其谱积分定义热半群 $op("exp")(-z A)$，符号 $lambda |-> -lambda op("exp")(-z_0 lambda)$ 给出相应的导数。集中在一点 $a in bb(R)$ 的 Dirac 投影值测度是最基本的例子。欧氏直线上的标准高斯热核为 $(4 pi t)^(-1/2) op("exp")(-(x - y)^2 / (4 t))$。

#definition[高斯热核][
设 $P = (P_t)_(t > 0)$ 为实值核族。称 $P$ 满足上高斯界 (UG)，若存在 $C_2, c_2 > 0$，使对一切 $t > 0$ 与 $x, y in Y$ 有
$ abs(P_t(x, y)) <= C_2 mu(B(y, sqrt(t)))^(-1) op("exp")(- rho(x, y)^2 / (c_2 t)). $
下高斯界 (LG) 是将右端换成左端、要求 $P_t(x, y)$ 不小于它的同一形式的不等式。称 $P$ 满足 Chapman–Kolmogorov 恒等式，若对 $s, t > 0$ 有
$ P_(s + t)(x, y) = integral P_s(x, w) P_t(w, y) dif mu(w) $
对 $mu$-几乎处处的 $x$ 成立；逐点版本要求它对每个 $x, y$ 成立。核 $P$ 的正则化定义为
$ tilde(P)_t(x, y) = integral P_(t / 2)(x, w) P_(t / 2)(w, y) dif mu(w). $
]

记热核质量为 $m_t(x) = integral P_t(x, y) dif mu(y)$。在 (D) 与 (UG) 下，$m_t(x)$ 关于 $t$ 与 $x$ 一致有界；在 (LG) 与对称性下，它有一致正下界，并且 $m_t$ 关于 $x$ 可测。仅假设几乎处处的 Chapman–Kolmogorov 恒等式时，Fubini 论证给出逐点的传播恒等式：对有界可测函数 $v$、$s, t > 0$ 与每个 $x in Y$，
$ integral P_s(x, w) (integral P_t(w, y) v(y) dif mu(y)) dif mu(w) = integral P_(s + t)(x, y) v(y) dif mu(y). $
取 $v = 1$ 得到质量的逐点半群传播，并推出 $tilde(P)$ 逐点满足半群律、与 $P$ 几乎处处相等，且满足高斯常数为 $4 c_2$ 的上高斯界。

#theorem[热极大算子][
设 $mu$ 满足 (D)，$P$ 满足 (UG)，并令
$ cal(M)_P f (x) = op("sup")_(t > 0) abs(integral P_t(x, y) f(y) dif mu(y)). $
则存在只依赖 $d, C_d, C_2, c_2$ 的 $C > 0$，使 $cal(M)_P f (x) <= C cal(M) f (x)$ 逐点成立，$cal(M)$ 为中心 Hardy–Littlewood 极大函数。特别地，$cal(M)_P$ 在 $L^infinity$ 上有界，满足弱型 $(1, 1)$ 估计，并在 $1 < p <= infinity$ 时满足强型 $(p, p)$ 估计。
]
#proof[由 (UG)，对 $y$ 的积分按 $rho(x, y)$ 的二进环分解，每一环用倍增性估计后被中心极大函数控制，再对 $t$ 取上确界；强型估计由 $L^infinity$ 界、弱型 $(1, 1)$ 与插值得到。]

在算子层面，对称性与几乎处处的恒等式保证 $P_t f$ 逐点等于以 $tilde(P)_t$ 为核的积分，因而两个核给出同一个极大算子。若 $P$ 是 Markov 核，则 $tilde(P)$ 逐点仍是 Markov 核，$t |-> P_t f (x)$ 在 $(0, infinity)$ 上右连续，且对 $L^1$ 函数逐点成立半群律。

#theorem[多尺度振荡收缩][
设 $P$ 对称、联合可测，满足 (D)、(UG)、(LG) 与正有限球体积条件。则存在 $L >= 4$ 与 $rho in (0, 1)$，只依赖结构常数，使由 $P$ 传播的一对热解 $f, g$ 的比值在尺度 $L r$ 上的振荡不超过其在尺度 $r$ 上振荡的 $rho$ 倍，只要该比值被两个正数 $a_1 <= a_2$ 界住。由此存在 $gamma > 0$ 与 $C_0 > 0$，使振荡以 $C_0 (r / R)^gamma$ 衰减。
]
#proof[用上下高斯界比较不同尺度上热核的质量（Dobrushin 技巧），对比值作归纳即得二进尺度上的收缩；连续尺度的衰减由二进结论按标准方式内插得到。]

#theorem[有界正调和权][
在 (D)、(UG)、(LG)、对称性、联合可测性、几乎处处的 Chapman–Kolmogorov 恒等式与正有限球体积条件下，存在可测函数 $omega : Y -> bb(R)$ 及常数 $0 < c <= C$，使 $c <= omega (x) <= C$ 且
$ integral P_t(x, y) omega (y) dif mu(y) = omega (x) $
对一切 $t > 0$ 与 $x in Y$ 成立。这样的 $omega$ 在相差一个正数因子的意义下唯一；若两个这样的函数在某一点取值相同，则它们处处相等。此外，对任意有界可测的 $P$-调和函数 $v$，比值 $v / omega$ 是常数。
]
#proof[质量比 $t |-> m_t(x) / m_t(x_0)$ 当 $t -> infinity$ 时是 Cauchy 列，其极限给出满足 $omega(x_0) = 1$ 的调和权，无需可分性或紧性；唯一性与刚性由一致正下界与调和性推出。]

令 $dif tilde(mu) = omega^2 dif mu$，并定义 $hat(P)_t(x, y) = P_t(x, y) / (omega (x) omega (y))$，则得到 Doob 变换下的 Markov 核。在这些假设下，正则化核满足加权 Hölder 正则性：存在只依赖结构常数的 $gamma in (0, 1)$ 与 $C > 0$，使当 $rho(y, z) <= sqrt(t)$ 时，$y |-> tilde(P)_t(x, y) / omega (y)$ 是 $gamma$-Hölder 的，其 Hölder 常数由 $C$ 统一控制。对 $P$ 本身，相应的逐点结论需要逐点 Chapman–Kolmogorov 恒等式，否则只有几乎处处的版本与 $L^1$ 型 Hölder 估计；欧氏直线上在原点处作单点扰动的热核说明这一点。

#theorem[大极大算子与 Whitney 分解][
设 $mu$ 满足 (D) 与正有限球体积条件。对 $0 < alpha <= 1$，归一化 $alpha$-Hölder 检验函数是支集在 $B(z, r)$ 内、以 $mu(B(z, r))^(-1)$ 为界并满足相应 Hölder 条件的连续函数。定义非中心大极大函数
$ cal(G)_alpha g (x) = op("sup")_(x in B(z, r)) op("sup")_phi abs(integral phi (y) g(y) dif mu(y)), $
其中上确界取遍含 $x$ 的球与所有归一化检验函数 $phi$。则 $cal(G)_alpha g$ 的严格超水平集是开集，因而它是 Borel 可测的；并且对 Borel 正则空间上的 $g in L^1(mu)$，有 $abs(g(x)) <= C cal(G)_alpha g (x)$ 对 $mu$-几乎处处的 $x$ 成立，常数 $C$ 只依赖 $d$ 与 $C_d$。此外，任意非空真开集 $Omega$ 都有 Whitney 覆盖以及从属于它的 Lipschitz 单位分解，其膨胀球的重叠数一致有界。
]
#proof[检验函数的连续性给出超水平集的开性；可数极大分离网与指数大于 $d$ 的二进环尾积分估计结合几乎处处的 Lebesgue 点性质给出所述控制，Whitney 覆盖则由分离网按到边界的距离分层得到。]

对嵌套开集 $Omega' subset.eq Omega$，相交的膨胀球满足 $r'_j <= 2 r_i$ 且小者含于 $B(z_i, 15 r_i)$，乘积 $phi'_j phi_i$ 有统一的 Lipschitz 估计，而每个 $j$ 至多与 $ceil(C_d 76^d)$ 个 $i$ 相交。支集在球内的 Lipschitz 函数经重整化即给出归一化检验函数。

== 增生算子、纤维化谱理论与含时传播子

设 $H$ 为实内积空间，$T$ 是 $H$ 上的部分线性映射，其定义域记作 $op("dom") T$。增生性要求 $T$ 与恒等算子在定义域上夹出的内积非负。

#definition[增生算子与 m-增生算子][
称 $T$ 为增生的，若对每个 $x in op("dom") T$ 都有 $0 <= lr(chevron.l x, T x chevron.r)$。称 $T$ 为 m-增生的，若 $T$ 增生，并且存在 $lambda > 0$ 使 $T + lambda I$ 满射。
]

增生性恰好等价于 $-T$ 的耗散性，因而实 Hilbert 空间上的 m-增生理论可以从耗散半群的观点得到。

#theorem[m-增生算子的基本性质][
设 $H$ 为实 Hilbert 空间，$T$ 为 m-增生算子。则 $op("dom") T$ 在 $H$ 中稠密，$T$ 为闭算子；对每个 $lambda > 0$，$T + lambda I$ 满射，$-lambda$ 属于 $T$ 的预解集，且 $norm((T + lambda I)^(-1)) <= lambda^(-1)$。对 $epsilon > 0$，算子 $(1 + epsilon T)^(-1)$ 是压缩，在定义域上与 $T$ 交换，并在 $epsilon -> 0^+$ 时强收敛于恒等算子。又 $T$ 的伴随 $T^dagger$ 增生；反之，若 $T$ 稠定、闭，且 $T$ 与 $T^dagger$ 皆增生，则 $T$ 是 m-增生算子。
]

#proof[
把增生性改写为 $-T$ 的耗散性后，预解式的压缩估计由内积展开直接得到；稠密性与闭性来自伴随算子的增生性，最后的刻画是同一论证的逆向。
]

稠密定义的增生算子总是可闭化的。若 $T - c I$ 对某个 $c > 0$ 为 m-增生算子，则 $0$ 属于 $T$ 的预解集，且 $T^(-1)$ 的范数不超过 $c^(-1)$；m-增生算子也没有真增生扩张。

下面转向复 Hilbert 空间，设 $B : bb(R) -> op("B")(H)$ 是依算子范数连续的算子族。

#definition[含时传播子][
由 Dyson 级数定义
$ U_B(t, s) = sum_(n = 0)^infinity (-i)^n integral_(Delta_n(t, s)) B(tau_n) ... B(tau_1) dif tau_1 ... dif tau_n, $
其中 $Delta_n(t, s)$ 是 $s$ 与 $t$ 之间的有序单纯形，$n = 0$ 时该积分为恒等算子。
]

#theorem[传播子的性质][
映射 $(t, s) |-> U_B(t, s)$ 依算子范数联合连续，并且
$ partial_t U_B(t, s) = -i B(t) U_B(t, s), quad partial_s U_B(t, s) = i U_B(t, s) B(s). $
它满足 Volterra–Dyson 积分方程 $U_B(t, s) = 1 - i integral_s^t B(tau) U_B(tau, s) dif tau$ 与群胚律 $U_B(t, r) U_B(r, s) = U_B(t, s)$。若每个 $B(t)$ 自伴，则 $U_B(t, s)^* = U_B(s, t)$，因而 $U_B(t, s)$ 保持内积并且是等距算子。
]

#proof[
级数的各项由有界算子的连续性控制，逐项求导给出两个微分方程；群胚律与伴随关系则由级数的拼接与反向积分得到。
]

方程 $i partial_t psi(t) = B(t) psi(t)$ 的可微解是唯一的，并由 $psi(t) = U_B(t, s) psi(s)$ 给出。对两个连续族 $B_1, B_2$，Duhamel 公式
$ U_(B_1)(t, s) - U_(B_2)(t, s) = -i integral_s^t U_(B_1)(t, tau) (B_1(tau) - B_2(tau)) U_(B_2)(tau, s) dif tau $
说明传播子如何依赖生成元。

在谱的一侧，设 $T_0$ 是非负自伴算子并令 $A = T_0 + 1$。由谱演算得到的 $A^(1/2)$ 是参考半幂，其定义域 $Q = op("dom")(A^(1/2))$ 是参考形式域；有界算子 $R_A = A^(-1/2)$ 自伴、为正且是压缩，其值域含于 $Q$，并且 $A^(1/2) R_A x = x$，$R_A A^(1/2) u = u$。$T_0 + 1$ 的谱测度支集落在 $[1, infinity)$ 内，而自伴算子平移 $mu$ 时其谱测度随之平移。

#theorem[参考二次型的估计][
对每个 $u in Q$ 有 $norm(u) <= norm(A^(1/2) u)$，对每个 $w in Q$ 有 $norm(w)^2 <= norm(R_A w) norm(A^(1/2) w)$。若 $y in H$ 满足对所有 $z in Q$ 都有 $abs(lr(chevron.l A^(1/2) z, y chevron.r)) <= M norm(z)$，其中 $M >= 0$，则 $y in Q$ 且 $norm(A^(1/2) y) <= M$。
]

#proof[
前两个不等式由 $A >= 1$ 及 $R_A$ 的谱表示得到；最后一条把 $z |-> lr(chevron.l A^(1/2) z, y chevron.r)$ 看作 $Q$ 上的有界泛函，应用 Riesz 表示定理。
]

最后考虑纤维化情形。给定 $bb(R)$ 上的 Borel 谱测度 $P$ 与 Borel 集 $U$，局部绝对连续谱子空间由这样的向量 $psi$ 组成：其对角谱测度限制在 $U$ 上关于 Lebesgue 测度绝对连续；这是一个闭线性子空间。局部化时反复使用的是截断预解符号，即在 $r$ 的 $epsilon$-邻域之外等于 $(r - t)^(-1)$、在其内为零的有界 Borel 函数。

#definition[常纤维直积分算子][
设 $(M, mu)$ 为测度空间，$A(m)$ 是 $H'$ 上的一族部分线性算子。直积分算子（常纤维时记作 $A(m)$ 沿 $mu$ 的直积分）把 $f in L^2(M, H'; mu)$ 映为 $m |-> A(m) f(m)$；其定义域取为极大的，即由使 $m |-> A(m) f(m)$ 仍平方可积的那些 $f$ 组成。
]

直积分算子的对称性由纤维逐点检验；谱一侧则用辅助的谱测度族，即在 $A(m)$ 自伴处取其谱测度、其余处取 $0$ 处的 Dirac 谱测度。

== 实数上的几何 o-极小结构与可定义管状邻域

设 $S = (S_n)_(n in bb(N))$，其中 $S_n$ 是 $bb(R)^n$ 的子集所成的集合。称 $S$ 是实有序域的 o-极小扩张，如果它对取补、有限并、哑坐标与坐标投影封闭，包含多项式零点集，且每个一元可定义集都是有限个点与开区间之并。

#definition[几何 o-极小结构][满足上述条件的分次族称为 $bb(R)$ 上的 o-极小结构，记作 $D$；$S_n$ 的元素称为 $n$ 元可定义集；可定义集按元数逐层包含给出结构之间的偏序。]

可定义性由图像给出：$f : U -> bb(R)$ 在 $U subset.eq bb(R)^n$ 上可定义，是指其图像可定义；映射 $U -> bb(R)^k$ 可定义，是指各坐标函数可定义。可定义性对复合、有限和与拼接封闭，映射可定义当且仅当其图像可定义，纤维下确界在纤维非空有下界时可定义，因而可定义关系有可定义选择函数。

#theorem[一阶语言桥][令 $cal(L)_D$ 为纯关系一阶语言，其 $n$ 元关系符号恰为全部 $n$ 元 $D$-可定义集。则 $bb(R)^n$ 的子集在 $D$ 中可定义，当且仅当它在 $cal(L)_D$ 中可定义；于是 $bb(R)$ 按 $cal(L)_D$ 成为一阶意义下的 o-极小结构。]

#proof[对公式结构归纳，原子公式对应可定义集，布尔运算与投影正是封闭性质。]

由此立即得到，整数集 $bb(Z)$ 与正弦函数在任何 o-极小结构中都不可定义。

设 $F$ 是一族实函数。称 $D$ 扩张 $F$，如果 $F$ 的每个函数整体可定义。$F$ 的无量词可定义集与存在可定义集在任何这样的 $D$ 中都可定义，若可定义集允许消去量词则全部一阶可定义集也是如此。反过来，一阶 o-极小的实扩张诱导出扩张 $F$ 的几何 o-极小结构；空函数族诱导出半代数结构。

一元函数称为最终可定义的，如果它在某条上射线上可定义。$D$ 称为多项式有界的，如果每个最终可定义的一元函数最终满足 $abs(f(t)) <= t^N$。可定义指数集由使 $t^r$ 最终可定义的 $r in bb(R)$ 组成；它随结构的扩大而扩大，且包含 $bb(Q)$。

#theorem[Miller 幂律赋值定理][设 $D$ 为 $bb(R)$ 上多项式有界的 o-极小结构。若一元函数 $f$ 最终可定义且最终不为零，则 $f$ 最终可微，其导数可定义，且其增长由某个可定义指数控制。]

#proof[关键在于可定义函数的最终单调性与增长比较，由此把 $f$ 与幂函数作最终比较。]

半代数集构成 $bb(R)$ 上的典型 o-极小结构，它多项式有界，可定义指数恰为 $bb(Q)$。若 $D$ 扩张指数函数，则对数在正射线上可定义，可定义指数集是整个 $bb(R)$，且 $D$ 扩张任意子域的幂函数族；这样的 $D$ 不是多项式有界的。若 $D$ 扩张限制解析函数族，则在紧盒子邻域上实解析的函数在该盒子上可定义。

称 $D$ 是 Pfaffian 闭的，如果可定义开集上处处非零的可定义 $C^1$ 1-形式的 Rolle 叶仍可定义。Pfaffian 闭结构对原函数封闭：整体可定义的 $C^1$ 函数的原函数、指数函数，以及系数可定义的一阶线性方程 $g'(t) = a(t) g(t) + b(t)$ 的整体解都可定义；特别地，它不是多项式有界的。

在欧氏空间 $bb(R)^n$ 上，可定义性经坐标等同拉回：范数、距离与各种球面都可定义，双射可定义映射的逆也可定义。记 $cal(D)^+(A)$ 为 $A$ 上严格正、连续且可定义的函数所成的集合。若 $m$ 是 $[0, infinity)$ 上正的可定义反单调函数，则存在沿径向非增的 $epsilon in cal(D)^+(bb(R)^n)$，处处满足 $epsilon(x) < m(norm(x))$。若 $M$ 是可定义闭集或局部闭集，$f$ 在 $M$ 上可定义、正且局部远离 $0$，则存在 $epsilon in cal(D)^+$ 使 $epsilon < f$。

可定义族由总空间刻画：以可定义集 $B subset.eq bb(R)^k$ 为参数的集合族可定义，是指 $union.big_(t in B) lr(\{ t \}) times Z_t$ 可定义；映射族可定义，当且仅当去卷曲后的映射在总空间上可定义。球面族与伸缩族总是可定义的，而以整数格点为纤维的族以及单点族 $t$ 处的 $"sin"(t)$ 不是。

#definition[可定义管状邻域][设 $M subset.eq bb(R)^n$，$q >= 1$。称 $(U, r)$ 是 $M$ 的 $D$-可定义 $C^q$ 管状邻域，如果 $U$ 是 $M$ 的可定义开邻域，$r : U -> M$ 是可定义的 $C^q$ 映射，它在 $M$ 上为恒等，并且对每个 $x in U$，$r(x)$ 是 $M$ 中唯一的最近点。]

此时 $norm(x - r(x))$ 是 $x$ 到 $M$ 的距离；若 $M$ 是 $C^s$ 嵌入子流形，则位移 $x - r(x)$ 与 $r(x)$ 处的切向量正交。给定 $delta in cal(D)^+(M)$，收缩管 $U_delta = lr(\{ x in U | norm(x - r(x)) < delta(r(x)) \})$ 与 $r$ 仍构成 $M$ 的可定义 $C^q$ 管状邻域；若 $M$ 闭，则可取 $delta < 1$ 使 $U_delta$ 的闭包包含于 $U$。

#theorem[可定义管状邻域的存在性][设 $M subset.eq bb(R)^n$ 是 $D$-可定义的 $C^s$ 嵌入子流形，$1 <= q$ 且 $q + 1 <= s$。则 $M$ 有 $D$-可定义的 $C^q$ 最近点管状邻域。特别地，$C^p$ 子流形（$p >= 2$）有 $C^(p-1)$ 管状邻域，$C^infinity$ 子流形有 $C^infinity$ 管状邻域。]

#proof[唯一最近点集可定义，最近点投影在其上可定义；光滑性由法向纤维的局部表示与正则性给出。]

#corollary[反例][整数格点集虽是 $C^infinity$ 嵌入子流形，却在任何 o-极小结构中都没有可定义管状邻域；半代数折线 $lr(\{ (p_0, p_1) | p_1 = abs(p_0) \})$ 也没有，因为折点处的最近点不唯一。]

== 马库斯–山下问题：平面定理、强制情形与尖锐性

设 $E$ 为实赋范空间，$f : E -> E$ 为连续可微的向量场。称 $x_* in E$ 为 $f$ 的平衡点，若 $f(x_*) = 0$；称 $x_*$ 全局渐近稳定，若对每个初值 $x_0$ 都存在定义在 $[0, infinity)$ 上的解 $x(t)$，并且当 $t -> infinity$ 时 $x(t) -> x_*$。马库斯–山下问题问：若 $f$ 在每一点 $x$ 处的导数都是 Hurwitz 稳定的，平衡点是否必然全局渐近稳定。

#definition[Hurwitz 稳定][
线性算子 $L : E -> E$ 称为 Hurwitz 稳定的，若其复化算子的全部特征值都具有严格为负的实部。
]

这一提法不依赖于坐标的选取。若 $e : E -> F$ 是连续线性同构，令 $g(y) = e(f(e^(-1)(y)))$，则 $f$ 与 $g$ 的整体正解的存在性、Lyapunov 稳定性以及全局渐近稳定性彼此对应；同样，$x_*$ 对 $f$ 的稳定性等价于原点对平移场 $z |-> f(z + x_*)$ 的稳定性。因此只需在标准空间上研究，并且总可以把平衡点移到原点。

#lemma[低维 Hurwitz 判别][
设 $E$ 为实赋范空间。若 $"dim" E = 1$，则 $L : E -> E$ 是 Hurwitz 稳定的当且仅当 $op("tr") L < 0$；若 $"dim" E = 2$，则 $L$ 是 Hurwitz 稳定的当且仅当 $op("tr") L < 0$ 且 $op("det") L > 0$。在欧氏空间中，这又等价于 $L$ 关于标准正交基的矩阵是 Hurwitz 稳定的。
]
#proof[复化之后特征多项式的系数由迹与行列式给出，Routh–Hurwitz 判据在一维与二维时恰好化为上述条件。]

一维情形可以完全解决，而且不需要任何附加假设。

#theorem[一维马库斯–山下定理][
设 $E$ 为一维实赋范空间，$f : E -> E$ 为 $C^1$ 映射，$f(x_*) = 0$，且对所有 $x in E$，导数 $D f(x)$ 都是 Hurwitz 稳定的。则每个初值都有定义在 $[0, infinity)$ 上的整体正解，并且 $x_*$ 全局渐近稳定。
]
#proof[利用线性同构与平移把问题化到实直线上，此时条件就是 $f' < 0$。于是 $f$ 严格递减，平衡点唯一；初值在 $x_*$ 右侧的解单调向左、左侧的解单调向右，并且始终留在 $x_*$ 与初值之间，因而不会在有限时间内爆破，其极限只能是平衡点 $x_*$。]

同样的论证还给出整体单射性：在任意一维或二维实赋范空间上，导数处处 Hurwitz 稳定的 $C^1$ 映射是整体单射，即使并不假设它有平衡点。二维情形则是马库斯–山下问题的核心。

#theorem[平面马库斯–山下定理][
设 $E$ 为二维实赋范空间，$f : E -> E$ 为 $C^1$ 映射，$f(x_*) = 0$，且对所有 $x in E$，导数 $D f(x)$ 都是 Hurwitz 稳定的。则每个初值都有唯一的定义在 $[0, infinity)$ 上的整体正解；$x_*$ 是 $f$ 的唯一平衡点，并且全局渐近稳定。特别地，每条整体正解都在 $t -> infinity$ 时收敛到 $x_*$。
]
#proof[这是由 Glutsyuk、Feßler 与 Gutiérrez 各自独立证明的平面定理。与前面的不变性及二维判别合并，即得坐标无关的迹–行列式表述：只需在每一点验证 $op("tr") D f(x) < 0$ 与 $op("det") D f(x) > 0$。]

若导数具有一致的强制性，则不需要限制维数。

#theorem[强制情形][
设 $E$ 为实内积空间，$f : E -> E$ 处处 Fréchet 可微，且存在 $c > 0$，使
$ lr(chevron.l v, D f(x) v chevron.r) <= -c norm(v)^2 $
对所有 $x, v in E$ 成立。则
$ lr(chevron.l x - y, f(x) - f(y) chevron.r) <= -c norm(x - y)^2 $
对所有 $x, y in E$ 成立，因而 $f$ 是整体单射。若还有 $f(x_*) = 0$，则任意两条解之间的距离按指数速率收缩；若 $E$ 有限维且 $f$ 为 $C^1$ 映射，则 $x_*$ 全局渐近稳定。
]
#proof[沿连接两点的线段对差函数应用中值公式，再代入强制性估计；单射性由所得内积不等式直接推出，指数收缩则来自对 $norm(x(t) - y(t))^2$ 求导。]

最后说明上述假设都是尖锐的。

#example[尖锐性反例][
在 $bb(R)^3$ 上取多项式向量场
$ F(x_1, x_2, x_3) = (-x_1 + x_3 (x_1 + x_2 x_3)^2, -x_2 - (x_1 + x_2 x_3)^2, -x_3) . $
它是 $C^1$ 的，以原点为平衡点，并且在每一点 $D F(x)$ 的特征多项式都是 $(X + 1)^3$，因此处处 Hurwitz 稳定。然而 $t |-> (18 e^t, -12 e^(2 t), e^(-t))$ 是它的整体正解，范数趋于无穷，所以原点不是全局渐近稳定的：猜想在三维时不成立。在 $bb(R)^2$ 上，向量场 $x |-> (-e^(x_1), -e^(x_2))$ 以 $t |-> (-ln(1 + t), -ln(1 + t))$ 为过原点的无界解，因而没有一点是全局渐近稳定的，这说明平衡点的存在性不可省略；而线性中心场 $x |-> (-x_2, x_1)$ 的导数特征多项式恒为 $X^2 + 1$，单位圆周是它的周期轨道，原点同样不是全局渐近稳定的，这说明特征值严格位于左半平面这一条件不可减弱。
]

这些例子表明，维数不超过二维、平衡点的存在以及特征值严格位于左半平面，三者缺一不可。

== 修正贝塞尔函数比值的最优有理界与小参数渐近

记 $K_0$、$K_1$ 为第二类修正贝塞尔函数的零阶与一阶函数，它们的比值在正半轴上有定义。本节先确定这个比值的一族有理上下界，并刻画使双边有理不等式对一切正自变量成立的全部位移参数；随后转向 $K_0$ 在原点右侧的小参数行为，它由一个对数型奇异性支配。

#definition[有理界族][对 $x > 0$ 记
$ R(x) = frac(K_1(x), K_0(x)) . $
给定位移参数 $p, q >= 0$，相应的 Yang–Chu 型双边有理不等式为
$ 1 + frac(1, 2 (x + p)) < R(x) < 1 + frac(1, 2 (x + q)) . $
增大 $p$ 会使下界的要求变弱，而减小 $q$ 会使上界的要求变弱，因此问题的实质是找出下界所能容许的最小位移与上界所能容许的最大位移。]

#theorem[最优有理界][对一切 $x > 0$ 都有
$ 1 + frac(1, 2 (x + frac(1, 4))) < frac(K_1(x), K_0(x)) < 1 + frac(1, 2 x) . $
也就是说，下界中所能取到的最小位移是 $frac(1, 4)$，上界中所能取到的最大位移是 $0$。]

#proof[这是下面完整刻画在 $p = frac(1, 4)$、$q = 0$ 处的特例；两个位移的最优性也由该刻画一并给出。]

#theorem[可容许位移参数的完整刻画][设 $p, q >= 0$。则双边不等式
$ 1 + frac(1, 2 (x + p)) < frac(K_1(x), K_0(x)) < 1 + frac(1, 2 (x + q)) $
对一切 $x > 0$ 成立，当且仅当 $frac(1, 4) <= p$ 且 $q = 0$。]

#proof[充分性由最优有理界及位移参数的单调性得到：$p$ 增大时下界变弱，故一切 $p >= frac(1, 4)$ 仍可行；$q$ 减小时上界变弱，故 $q = 0$ 可行。必要性则比较两端的渐近阶：$x -> infinity$ 时比值与 $1 + frac(1, 2 x)$ 的二阶项之差要求 $p >= frac(1, 4)$，而 $x -> 0^+$ 时比值以 $frac(1, 2 x)$ 的阶发散，若 $q > 0$ 则上界在该处有界，矛盾。]

#theorem[原点右侧的对数发散][当 $x -> 0^+$ 时，
$ K_0(x) -> infinity . $]

#proposition[小参数差值极限与商极限][设 $c > 0$。则
$ lim_(x -> 0^+) (K_0(x) - K_0(c x)) = op("log") c , quad lim_(x -> 0^+) frac(K_0(x), K_0(c x)) = 1 . $]

#proof[差值极限表明 $K_0$ 的小参数主部是 $-op("log") x$：尺度变换 $x arrow.r c x$ 恰好使其值改变 $op("log") c$。若 $K_0$ 在原点右侧有界，则差值极限给出 $K_0(c x) = K_0(x) - op("log") c + o(1)$，而商极限要求两者之比趋于 $1$，这与 $op("log") c != 0$ 矛盾；故 $K_0(x) -> infinity$，而主部无界又使差值极限中的常数项相对于主部可以忽略，从而商极限为 $1$。]

这里得到的不是某一条不等式，而是整族有理界的完整图像：位移参数 $(p, q)$ 落在第一象限 $p, q >= 0$ 中，可行部分恰为射线 $p >= frac(1, 4)$、$q = 0$。因此上下界各自都是紧的，任何进一步的改进都必须放弃有理函数 $1 + frac(1, 2 (x + t))$ 这一形状。特别地，不能靠把上界的位移取为正数来换取更精细的估计，也不能把下界的位移压到 $frac(1, 4)$ 以下。

把最优有理界与上述小参数结论合起来，可以读出比值在两端的完整趋势：两端分别对最优上下界用夹逼，得到
$ 2 x R(x) -> 1 quad (x -> 0^+) , $
以及
$ R(x) -> 1 , quad x (R(x) - 1) -> frac(1, 2) quad (x -> infinity) . $
在原点附近 $R(x)$ 与 $frac(1, 2 x)$ 同阶，而在无穷远处 $R(x) - 1$ 夹在 $frac(1, 2 (x + frac(1, 4)))$ 与 $frac(1, 2 x)$ 之间，特别地始终有 $R(x) > 1$。

差值极限与商极限从两个角度描述同一个对数型奇异性：前者给出奇异性的精确常数，后者说明这一常数相对于 $K_0$ 本身的无界主部可以忽略，因此尺度变换不改变比值的极限。

#example[倍增尺度下的常数][取 $c = 2$。差值极限化为
$ K_0(x) - K_0(2 x) -> op("log") 2 quad (x -> 0^+) , $
即把自变量放大一倍所引起的 $K_0$ 的变化在原点附近趋于固定常数 $op("log") 2$，而相应地 $K_0(x) / K_0(2 x) -> 1$。]

== 半代数 Łojasiewicz 梯度不等式与梯度流

设 $cal(D)$ 是实数域 $bb(R)$ 上的一个几何 o-极小结构：一维 $cal(D)$-可定义集恰为有限多个点与开区间的并，高维可定义集由一维截面控制。在这样的结构中可以作典范的可定义选择，它是下面所有论证的起点。

#theorem[可定义选择][设 $A subset.eq bb(R)^(n+1)$ 是 $cal(D)$-可定义关系，并记 $pi(A)$ 为它向 $bb(R)^n$ 的投影。则存在 $cal(D)$-可定义的映射 $f : bb(R)^n -> bb(R)$，使得对每个 $x in pi(A)$ 都有 $f(x)$ 有定义且 $(x, f(x)) in A$。多维纤维的情形同样成立：若 $A subset.eq bb(R)^(n+m)$，则有 $cal(D)$-可定义的 $f : bb(R)^n -> bb(R)^m$ 在 $A$ 的投影上取到 $A$ 中的点。]

#proof[先处理一维纤维：可定义集是有限多个点与开区间的并，按点集、单个区间、多个区间等有限种情形各取一个由结构决定的典范元。再对纤维的维数作归纳，把多维纤维拆成逐坐标的一维选择。]

取 $n=1$ 便得一参数的可定义曲线选择：任何可定义关系 $A subset.eq bb(R)^(1+m)$ 都有一条可定义曲线 $gamma : bb(R) -> bb(R)^m$ 穿过其投影中的每个点。可定义选择并非空话：关系 $z_0^2 < z_1^2$ 在 $bb(R)^2$ 上可定义、投影为全空间，并容许整体可定义的选择。

#definition[局部 Łojasiewicz 梯度不等式][设 $f : bb(R)^n -> bb(R)$ 在 $x_0$ 的邻域内可微，$theta in [0, 1)$。称 $f$ 在 $x_0$ 处以指数 $theta$ 满足局部 Łojasiewicz 梯度不等式，若存在常数 $c > 0$ 与 $delta > 0$，使得对所有满足 $norm(x - x_0) < delta$ 的 $x$ 都有
$ abs(f(x) - f(x_0))^theta <= c norm(nabla f(x)) $.]

#theorem[o-极小 Łojasiewicz 梯度不等式][设 $cal(D)$ 是多项式有界的几何 o-极小结构，$U subset.eq bb(R)^n$ 是开集，$f$ 在 $U$ 上 Fréchet 可微且在 $cal(D)$ 中可定义。则对每个 $x_0 in U$，存在 $theta in [0,1)$ 使 $f$ 在 $x_0$ 处满足局部 Łojasiewicz 梯度不等式。]

#proof[用可定义曲线选择把问题化到一维：若梯度在 $x_0$ 附近相对于函数值的变化衰减过快，就沿一条可定义曲线取极限，得到一个与可定义函数的增长性矛盾的关系。多项式有界性保证可定义函数沿曲线的增长受幂函数控制，从而给出所需的指数。]

#corollary[半代数与多项式情形][若 $U$ 是半代数开集，$f$ 在 $U$ 上 Fréchet 可微且图像在 $U$ 上半代数，则 $f$ 在 $U$ 的每一点满足局部 Łojasiewicz 梯度不等式。特别地，任意多元多项式在每一点都满足该不等式，并且可取有理指数。]

不等式的用处在于控制梯度流的长时间行为。设 $f$ 在 $bb(R)^n$ 上为 $C^1$ 函数，且在每一点满足局部 Łojasiewicz 梯度不等式，$u$ 是梯度流方程 $u'(t) = - nabla f(u(t))$ 在半直线 $[t_0, infinity)$ 上的有界解。

#theorem[梯度流的有限弧长收敛][在上述假设下，$norm(u'(t))$ 在 $(t_0, infinity)$ 上可积，$u$ 的弧长有限，并且 $u(t)$ 当 $t -> infinity$ 时收敛。]

#proof[由梯度不等式得到 $norm(u')$ 被 $abs(f(u) - f(u^*))^theta$ 的导数控制，再沿轨迹积分；$f(u(t))$ 单调下降且有界，故积分收敛。]

把这一结论用于图像半代数的 $C^1$ 函数与多元多项式便得到相应的特例；经由线性等距同构，这些结论还可搬到任意完备实赋范空间上的多项式拉回函数。类似的论证给出局部极小点附近的稳定性：若 $x_0$ 是 $f$ 的局部极小点且在该点满足 Łojasiewicz 梯度不等式，则存在 $x_0$ 的一个球形邻域，使从其中充分靠近 $x_0$ 的点出发的梯度流轨迹始终留在该球内。

#example[指数的尖锐性][在 $bb(R)^2$ 上，$f(x, y) = x^2 + y^4$ 在原点以指数 $theta = 3/4$ 满足局部 Łojasiewicz 梯度不等式，而对任何 $theta < 3/4$ 都不满足。]

例中的指数不能改进。反之，在原点各阶导数均为零的平直光滑函数在任何指数下都不满足该不等式，这说明可定义性假设不可或缺；同样，在实数域上加入正弦函数后，$sin(pi t) = 0$ 的零点集是整数集 $bb(Z)$，不再是有限多个点与开区间的并，因而所得结构不是 o-极小的。

== 非线性抛物初边值问题的短时存在性与极大延拓

设 $Q subset bb(R)^n$ 是光滑有界区域，$F$ 是定义在 2-射流空间上的自治光滑函数，并且关于二阶导数矩阵一致抛物。考虑初边值问题 $partial_t u = F(x, u, nabla u, D^2 u)$，初值为 $u(dot.c, 0) = u_0$，边界值为 $u|_(partial Q) = g$。所用的函数空间是抛物 Hölder 空间：其中函数本身、空间梯度与二阶导数关于空间变量以指数 $alpha$  Hölder 连续，关于时间变量以指数 $alpha\/2$ 连续，初值时刻为零的解还满足二阶导数被 $tau^(alpha\/2)$ 控制的衰减估计。

线性理论是全部论证的支柱。在半空间上，任意对称一致抛物矩阵可以经一个保持边界的线性切变换化为块对角形式，再用偶反射或二阶 Seeley 反射把半空间问题延拓为全空间问题；配合无穷阶 Seeley 权，可以把半空间、初时刻与时空角点上的光滑函数延拓到超平面的另一侧。

#theorem[光滑有界区域上的线性抛物 Dirichlet 解算子][设 $0 < alpha <= 1$。对光滑有界区域 $Q$ 上的一致抛物系数 $a^(i j)$ 与低阶系数 $b^i, c$，齐次初值与齐次边值的线性问题
$ (partial_t - a^(i j) D_(i j)^2 - b^i D_i - c) w = f $
在 $overline(Q) times [0, tau]$ 上有属于抛物 $C^(2, alpha)$ 空间的解 $w$，并且 $norm(w) <= C norm(f)$，其中常数只依赖区域与系数的界。冻结系数的情形是它的特例。]

#proof[取边界的光滑图册并在每个尺度上作格点单位分解，把解写成紧支局部解之和；在每个格点上用边界图把区域拉平为半空间并冻结系数，用半空间常系数解算子与吸收估计给出先验界，再由有限重叠的 Hölder 估计与 McShane 延拓拼回整体。]

非线性问题先用相容性多项式处理初值。

#definition[相容性多项式][递归定义 $P_0 = u_0$，并令 $P_(k+1)$ 的 $k$ 次时间导数等于算子 $F$ 作用在 $P_k$ 的 2-射流上所得的表达式。这样得到的 $P_k$ 是关于时间的 $k$ 次多项式，在 $t = 0$ 处与 $u_0$ 相等，并且在 $t = 0$ 处使方程成立到时间 $k$ 阶；其残差连同不超过 $k-1$ 阶的各阶导数在 $t = 0$ 处消失。]

#theorem[短时光滑存在性][设初值 $u_0$ 与边界值 $g$ 光滑，且满足各阶相容性条件，并且初始 2-射影落在 $F$ 的定义域中。则存在 $tau > 0$，使初边值问题在 $overline(Q) times [0, tau]$ 上有属于抛物 $C^(2, 1\/2)$ 空间的解。]

#proof[以第一个相容性多项式 $P_1$ 为近似，把解写成 $u = P_1 + w$；$w$ 满足一个右端含 $P_1$ 的残差的方程。以初始时刻线性化的右逆解算子作 Picard 迭代，并用截断使非线性算子在抛物范数下成为压缩映射；残差与 2-射流偏差的小时间界为 $O(tau^(1 - alpha\/2))$，故迭代在短时间上收敛。]

得到的 $C^(2, 1\/2)$ 解随即被提升为光滑解：内部用空间差商与 Hölder 估计逐阶提升，切向导数在半空间上用冻结系数吸收估计处理，法向导数由切向与时间导数的方程逐次恢复，最后用角点的 Seeley 延拓把解延拓到边界点处的一个时空邻域。

#theorem[极大延拓][在上述假设下，存在极大时间 $T_max$ 与定义在 $overline(Q) times [0, T_max)$ 上的光滑解，它满足方程、初值与边界条件。若 $T_max < infinity$ 而解的 2-射流在闭包上保持紧、方程保持一致抛物且各阶相容性在终端时刻成立，则解可以延拓过 $T_max$。]

#proof[把短时存在性与光滑唯一性沿递增的时间序列粘接成极大解；终端时刻用反向的 Seeley 延拓与终端相容性把解、2-射流与抛物性界传给延拓后的函数，再在 $T_max$ 处重新应用短时存在性。]

#example[二维单位圆盘上的例子][在 $bb(R)^2$ 的单位圆盘上，取 $F(x, z, p, R) = op("tr")(R) - 2 chevron.l x, p chevron.r + 3z$，边界值为零，初值为 $u_0(x) = 1 - norm(x)^2$，则上述短时存在性与极大延拓的假设全部满足。]

== 解析 Hardy–Sobolev 空间及其闭理想

设 $bb(D)$ 是复平面上的开单位圆盘，$H^2(bb(D))$ 是解析 Hardy 空间，即 Taylor 系数平方可和的圆盘内解析函数所成的 Hilbert 空间。记 $e_n(z) = z^n$ 为它的标准正交基。复 Volterra 算子定义为
$ V f(z) = integral_0^z f(w) dif w $。

#lemma[Volterra 算子的基本性质][$V$ 是 $H^2(bb(D))$ 上的压缩算子，且其算子范数等于 $1$。它在基上的作用为 $V e_n = e_(n+1) \/(n+1)$，其第 $n+1$ 个 Taylor 系数为 $hat(f)_n \/ (n+1)$，而第零个系数为零。在圆盘内 $V f$ 可微且导数为 $f$；反之，若两个 Hardy 空间函数的导数相同，则它们相差一个常数。]

这些性质都可以直接从系数读出：积分把第 $n$ 个系数除以 $n+1$ 并把次数提高一次，因此系数平方和不会增加；范数等于 $1$ 则由基向量 $e_n$ 的像的范数趋于 $1$ 得到。径向表示
$ V f(z) = integral_0^1 z f(t z) dif t $
则把积分号下的求导变成被积函数中的求值。

解析 Hardy–Sobolev 空间由导数仍属于 $H^2$ 的解析函数组成：
$ cal(S)^2(bb(D)) = lr(\{ f in H^2(bb(D)) | D f in H^2(bb(D)) \}) $，
其内积与范数由
$ chevron.l f, g chevron.r = chevron.l f, g chevron.r_(H^2) + chevron.l D f, D g chevron.r_(H^2) $
给出，在此内积下它是完备的 Hilbert 空间。给定复数 $c$ 与 $g in H^2(bb(D))$，恰有一个元素在原点取值 $c$ 而导数为 $g$。单项式 $z^n$ 的范数平方为 $1 + n^2$。

#proposition[代数结构与连续嵌入][$cal(S)^2(bb(D))$ 是交换的复 Banach 代数，乘法满足 $norm(f g) <= 5 norm(f) norm(g)$。遗忘映射 $f mapsto f$ 与求导映射 $D$ 都是到 $H^2(bb(D))$ 的连续线性映射，$cal(S)^2$ 连续地单射到圆盘代数 $A(bb(D))$ 与 $H^infinity(bb(D))$ 中，而多项式在 $cal(S)^2$ 中稠密。]

#proof[由 $norm(f(z) - f(0)) <= 2 norm(D f)_(H^2)$ 推出 Taylor 系数绝对可和，故 $f$ 连续地延拓到闭圆盘；乘积的导数用 Leibniz 法则与有界函数的乘法估计控制。延拓后的函数在单位圆周上定义一个 $H^infinity$ 的乘子，其 Toeplitz 作用在常数函数上恢复 $f$ 本身。多项式的稠密性则来自对 Taylor 级数作截断，因为截断同时在 $H^2$ 范数与导数的 $H^2$ 范数下收敛。]

在 $cal(S)_0^2$ 中，坐标函数 $z$ 是循环元，即它所生成的闭线性张成就是整个 $cal(S)_0^2$。这是因为 $cal(S)_0^2$ 中的函数在原点为零，其 Taylor 展开从一次项开始。乘法算子 $M_z$ 在 $cal(S)_0^2$ 上有界，其范数可由乘法估计与 $norm(z)$ 给出。

在原点取值为零的函数构成闭的余维数一的理想 $cal(S)_0^2(bb(D)) = { f | f(0) = 0 }$，并且 $cal(S)^2 = bb(C) dot.op 1 plus.o cal(S)_0^2$。Volterra 算子给出 $H^2(bb(D))$ 到 $cal(S)_0^2(bb(D))$ 的有界线性同构，并把它上面的算子 $T = S + V$（$S$ 为移位）相似为 $cal(S)_0^2$ 上的乘以 $z$ 的算子。

为刻画闭理想，引入与闭集 $K subset.eq partial bb(D)$ 相伴的内函数。称内函数 $G$ 与 $K$ 相伴，若 $G$ 在圆盘内的零点不向 $K$ 之外的边界点聚积，且 $G$ 在 $K$ 之外几乎处处为零。常数 $1$ 与每个集合相伴，坐标函数 $z$ 与每个集合相伴，而零函数不与任何集合相伴。给定内函数 $G$ 与闭集 $K$，定义
$ I_(cal(S)^2)(G; K) = lr(\{ f in cal(S)^2 | exists h in cal(S)^2, f = G h "且" h "在" K "上为零" \}) $。

#theorem[Korenblum 闭理想分类定理][$cal(S)^2(bb(D))$ 的子空间 $J$ 是闭理想，当且仅当存在闭集 $K subset.eq partial bb(D)$ 及与 $K$ 相伴的内函数 $G$ 使 $J = I_(cal(S)^2)(G; K)$。同样的刻画对 $cal(S)_0^2(bb(D))$ 的闭理想成立。]

#proof[每个 $I_(cal(S)^2)(G; K)$ 对乘以任意 $cal(S)^2$ 的元素封闭，并在范数下闭；反方向用 F. 与 M. Riesz 的边界唯一性定理：若 $K$ 的弧长测度为正，则在 $K$ 上为零的函数必为零，由此把非零闭理想分解为最大公因式与零点集。]

定理中闭性的假设不可去：多项式所张成的子空间是 $cal(S)^2$ 的一个非闭的理想，而零理想可写成 $I_(cal(S)^2)(1; partial bb(D))$，全空间可写成 $I_(cal(S)^2)(1; emptyset)$。相反，取单点集 $K = {1}$ 与常数内函数 $G = 1$，得到一个非零的 Korenblum 理想，说明零测度的闭集同样可以承载非平凡的理想。相伴性对闭集单调：若 $G$ 与 $K$ 相伴，则对每个包含 $K$ 的闭集它也相伴。

== 最小 Toeplitz 核与模型空间上的乘子

设 $bb(T)$ 为单位圆周，$m$ 为其上的归一化 Haar 测度，$H^2(bb(T))$ 是 $L^2(bb(T))$ 中负 Fourier 系数全为零的函数构成的闭子空间。记 $e_n(t) = e^(2 pi integral)$，则 $H^2(bb(T))^perp$ 恰由形如 $e_(-1) overline(g)$（$g in H^2(bb(T))$）的函数组成。对 $h in L^infinity(bb(T))$，Toeplitz 算子 $T_h$ 是先乘以 $h$ 再正交投影回 $H^2(bb(T))$ 所得到的算子。

#definition[内乘子、外函数与 Toeplitz 核][
称 $I in L^infinity(bb(T))$ 为内乘子，若它几乎处处模为 $1$ 且把某个外函数映入 $H^2(bb(T))$。称 $O in H^2(bb(T))$ 为外函数，若它不含非平凡的内因子。每个非零的 $f in H^2(bb(T))$ 均可写成 $f = T_I O$，其中 $I$ 为内乘子而 $O$ 为外函数。
]

#lemma[Smirnov 外除法][
设 $O in H^2(bb(T))$ 为外函数，$r in L^2(bb(T))$。若对所有 $n < 0$ 有 $hat(r O)(n) = 0$，则 $r in H^2(bb(T))$；等价的积分形式给出同样的结论。又若 $h in L^infinity(bb(T))$，$p, q in H^2(bb(T))$，$q$ 为外函数，且 $h q = p$ 几乎处处成立，则 $h in H^infinity(bb(T))$；若 $h$ 几乎处处模为 $1$，则它是内乘子，而当 $overline(h) in H^infinity(bb(T))$ 时 $h$ 是模为 $1$ 的常数。
]

外性对乘积稳定：若 $p O_0 = w O_F$ 几乎处处成立，且 $w$ 与 $O_F$ 均为外函数，则 $p$ 为外函数；外函数乘以 $H^infinity(bb(T))$ 中的外乘子仍为外函数，可逆的 $H^infinity$ 乘子本身也是外函数。反过来，若 $I$ 为内乘子而 $T_I w$ 是外函数，则 $I$ 必为模为 $1$ 的常数，且 $w$ 本身是外函数。

#theorem[最小 Toeplitz 核][
对 $f in H^2(bb(T))$，令 $K_"min" (f)$ 为所有包含 $f$ 的 Toeplitz 核的交。则 $K_"min" (f)$ 是包含 $f$ 的最小 Toeplitz 核，它是 $H^2(bb(T))$ 的闭子空间，且 $K_"min" (0) = \{0\}$。设 $f = T_I O$ 是非零 $f$ 的内–外分解，则
$ u = overline(z) overline(I) overline(O) / O in L^infinity(bb(T)) $
几乎处处模为 $1$，并且
$ K_"min" (f) = ker T_u. $
特别地，$K_"min" (f)$ 与内–外分解的选取无关，并总等于某个模为 $1$ 的符号的 Toeplitz 核。
]
#proof[
符号 $u$ 的有界性与模 $1$ 性来自外函数的边界性质，而 $f in ker T_u$ 由定义直接验证。若 $f in ker T_h$，则 Smirnov 外除法连同“$T_I g in ker T_h$ 蕴含 $g in ker T_h$”给出 $ker T_u subset.eq ker T_h$，这正是所需的最小性。
]

#definition[Carleson 乘子与外 Smirnov 商][
设 $X$ 为 $H^2(bb(T))$ 的子空间。称可测函数 $k : bb(T) -> bb(C)$ 为 $X$ 的 Carleson 乘子，若对每个 $f in X$ 都有 $k f in H^2(bb(T))$；这一性质对较小的子空间遗传，且 $L^infinity(bb(T))$ 中的函数是任意子空间的 Carleson 乘子。称 $k$ 为外 Smirnov 商，若它几乎处处等于两个外函数之商 $w / O$。外 Smirnov 商在零测集之外可测、几乎处处非零，逐点取倒数仍为外 Smirnov 商；非零常数与可逆的 $H^infinity$ 乘子都是外 Smirnov 商。
]

#theorem[Toeplitz 核之间的乘子与 Crofoot 定理][
设 $g, h in L^infinity(bb(T))$ 的 Toeplitz 核均非零。若 $k : bb(T) -> bb(C)$ 使乘法把 $ker T_g$ 映满 $ker T_h$，则 $k$ 是外 Smirnov 商；反之，对外 Smirnov 商 $k$，何时有 $k ker T_g = ker T_h$ 由符号 $g$ 与 $h$ 之间的相容条件刻画。取 $g = theta$、$h = psi$ 为内乘子，并设模型空间 $K_theta$ 与 $K_psi$ 均非零，即得 Crofoot 定理：把 $K_theta$ 映满 $K_psi$ 的乘子必为外 Smirnov 商；把符号乘以模为 $1$ 的常数不改变模型空间。
]

对 $u in S^1$ 与开单位圆盘中的 $a$，圆盘自同构 $psi_(u,a)(z) = u (a - z)/(1 - overline(a) z)$ 把闭单位圆盘映为自身，在圆周上模为 $1$，其逆为 $psi_(u,a)^(-1)(w) = (a - overline(u) w)/(1 - overline(a) overline(u) w)$。它在圆周上诱导同胚 $tilde(psi)_(u,a)$，而 $t mapsto psi_(u,a)(e^(2 pi i t))$ 是 $H^infinity(bb(T))$ 中的内乘子。拉回 $f mapsto f compose tilde(psi)_(u,a)$ 是 $L^infinity(bb(T))$ 上保持乘法、共轭与单位元的等距代数自同构，并保持 $H^infinity(bb(T))$ 与内乘子；其 Poisson 密度 $(1 - abs(a)^2) / abs(1 - overline(a) e^(2 pi i t))^2$ 给出 Haar 测度的变量替换公式。

#theorem[圆盘自同构与模型空间的酉等价][
复合算子 $C_psi : f mapsto f compose psi_(u,a)$ 是 $H^2(bb(T))$ 上的可逆算子，并与移位算子 $S$ 交织：$C_psi S C_psi^(-1) = T_psi$。由 Szegő 权得到的算子
$ U_psi f (z) = sqrt(1 - abs(a)^2) / (1 - overline(a) z) F_f (psi_(u,a)(z)) $
是 $H^2(bb(T))$ 上的酉算子，且满足 $U_psi (T_theta f) = T_(theta compose psi) (U_psi f)$。因此对任意内乘子 $theta$，$U_psi$ 限制为模型空间 $K_theta$ 到 $K_(theta compose psi)$ 的酉同构。
]

例如，$K_"min" (1) = ker T_(overline(z)) = bb(C) dot 1$ 是一维的，而 $z in.not K_"min" (1)$；常数函数是外 Smirnov 商而零函数不是；不属于 $L^2(bb(T))$ 的函数不是整个 $H^2(bb(T))$ 的 Carleson 乘子；非平凡的圆盘自同构确实存在，如 $psi_(1, 1/2) != "id"$。

== 实解析 Weierstrass 消元与 Jacobian 子式线性代数

闭坐标盒是实解析消元中描述局部区域的基本对象。

#definition[闭坐标盒][
设 $z_0 in bb(R)^m$ 且 $rho in bb(R)^m$。称
$ B(z_0, rho) = lr(\{ z in bb(R)^m | forall i, abs(z_i - z_(0,i)) <= rho_i \}) $
为以 $z_0$ 为中心、以 $rho$ 为半轴的闭坐标盒。
]

解析函数族在这样的盒上先作线性正则化，再逐个变量消元。

#theorem[单变量 Weierstrass 消元][
设在 $k'$ 个立方体变量上，量词消去与 Puiseux 选取性质已经成立。设 $F$ 是有限个在点 $(z_0, y_0) in bb(R)^(k') times bb(R)$ 附近解析的函数，并且对每个 $f in F$，竖直切片 $y mapsto f(z_0, y)$ 不恒为零。则存在坐标的线性正则化与正半径 $rho$，使得在闭盒 $B((z_0, y_0), rho)$ 上每个 $f in F$ 关于新的 $y$ 坐标是正则的，即为 Weierstrass 多项式与一个在该盒上处处非零的解析函数之积；并且该盒可划分为有限多个闭子盒，使得在每个子盒上，$F$ 中函数的零点与符号由量词无式的 Puiseux 选取函数给出。
]

#proof[
先取坐标的线性变换，使各切片在 $y_0$ 处的最低阶项非零且彼此不抵消，于是每个 $f$ 关于新的 $y$ 坐标正则。实 Weierstrass 准备定理把它分解为 Weierstrass 多项式与单位之积。对这些多项式应用归纳假设，在 $k'$ 个变量上作 Puiseux 选取，把根按重数与符号分到有限多个子盒上；关于盒的辅助引理保证所选半径使上述分解与符号判断在整个闭盒上成立。
]

反复使用这一步并按变量个数归纳，即得受限解析函数族的量词消去；这是 Denef–van den Dries 关于受限解析扩张的 o-极小性证明中的核心步骤。

盒的辅助性质是上述构造得以在闭集上封闭的原因：闭坐标盒对有限交与坐标重排封闭，有限多个半轴同时收缩所得的盒仍含于原盒；若把一个盒按每个坐标的二分划分为子盒，则这些子盒两两内部不交且其并为原盒。选取函数只在盒的内部取值，而与之相关的符号判断可由量词无式条件表达，因此有限划分之后，零点的局部形状在每个子盒上是统一的。

下面转向幂多项式族。设 $x_1, dots, x_n$ 与 $y_1, dots, y_m$ 是两组变量，$t_1, dots, t_s$ 是带实指数 $alpha_1, dots, alpha_s$ 的幂变量，$H = (H_1, dots, H_c)$ 是系数在 $bb(R)$ 中的幂多项式族。

#definition[$y$-Jacobian 的子式][
$H$ 的 $y$-Jacobian 是矩阵 $J_y H = lr(( frac(partial H_a, partial y_b) )_(1 <= a <= c, 1 <= b <= m))$。给定 $r <= min(c, m)$ 以及行指标 $iota_1, dots, iota_r$、列指标 $kappa_1, dots, kappa_r$，令
$ M_(iota, kappa)(H) = op("det") lr(( frac(partial H_(iota_p), partial y_(kappa_q)) )_(1 <= p, q <= r)) $。
取 $r = m$ 及全部指标，即得完整的 $y$-Jacobian 行列式。
]

#lemma[子式消失时的线性代数][
设 $A$ 是实矩阵。若 $A$ 的所有 $r$ 阶子式均为零，则 $op("rank") A < r$，并且列向量之间的线性关系可由相应的余子式显式写出。应用于 $A = J_y H$：若 $H$ 的 $y$-Jacobian 的所有 $m$ 阶子式都为零，则 $x$-坐标映射限制在 $H$ 的零点集上不满射。
]

#proof[
秩由子式刻画，故第一个结论直接成立；Cramer 型关系由伴随矩阵恒等式展开余子式得到。最后的结论把同一秩论证用于零点集在 $y$ 方向的切空间。
]

这些子式判据在光滑幂片的纤维切割与 Hilbert 跳跃论证中反复出现：它们把零点集在 $x$ 方向是否投影满射化为有限个子式多项式的消失条件。相应地，光滑幂片之间的坐标等价关系在加入自由的 $y$-列之后仍然保持，因而同一套坐标变换可以在不同片之间复用。

#remark[子式多项式的意义][
每个 $M_(iota, kappa)(H)$ 是幂变量 $t_1, dots, t_s$ 的实系数多项式，其指数由 $alpha_1, dots, alpha_s$ 的非负整数组合给出；幂导数按指数 $alpha_j t_j^(alpha_j - 1)$ 计算，因此对固定的幂变量取值，子式多项式就是相应取值点处 Jacobian 的普通子式。于是“所有 $m$ 阶子式为零”这一条件在幂变量空间中由有限个多项式方程定义，可以直接代入前一段的解析消元与符号选取。
]
#context metadata(counter(page).get().first()) <pages>
