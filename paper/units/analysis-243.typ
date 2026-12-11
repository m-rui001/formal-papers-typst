== 重整化 $p$-拉普拉斯方程的容量分解与 Wolff 势条件

设 $Omega subset.eq bb(R)^N$，$p > 0$。重整化解理论建立在两类截断对象之上：关于 $Omega$ 的本质下极限正则化，以及对称截断。

#definition[本质下极限与对称截断][
设 $u : bb(R)^N -> [-infinity, infinity]$，$x in bb(R)^N$。定义
$ u^Omega(x) = sup lr(\{ a | exists r > 0, quad a <= u(y) " 对几乎处处的 " y in B_r(x) inter Omega \}) . $
若对每个 $x in Omega$ 都有 $u(x) = u^Omega(x)$，则称 $u$ 在 $Omega$ 上本质下半连续。对 $k >= 0$，对称截断定义为
$ T_k(t) = max(-k, min(k, t)), quad T_k(-infinity) = -k, quad T_k(infinity) = k . $
]

函数 $u^Omega$ 在 $bb(R)^N$ 上下半连续且 Borel 可测；当 $Omega$ 可测时，它关于 $u$ 逐点单调，在 Lebesgue 几乎处处相等下不变，并保持非负性。开集上的连续函数与常数函数都是本质下半连续的，而单点示性函数 $chi_(lr(\{x_0\}))$ 不是。截断 $T_k$ 单调、奇，满足 $abs(T_k(t)) <= k$，在 $[-k, k]$ 上为恒等映射，且整数高度的截断能分离扩张实数。

记 $"Cap"_p(E)$ 为 $E subset.eq Omega$ 的相对 Sobolev $p$-容量（取 Choquet 外容量）。

#definition[$p$-容量分解][
若对每个满足 $"Cap"_p(E) = 0$ 的可测集 $E subset.eq Omega$ 都有 $mu(E) = 0$，则称 Borel 测度 $mu$ 在 $Omega$ 上是 $p$-容量扩散的；若 $mu$ 由某个零容量可测集承载，则称它是 $p$-容量集中的。若 $f in L^1(Omega)$，$g in L^(p/(p-1))(Omega; bb(R)^N)$，且在 $Omega$ 上按分布意义有 $mu_0 = f - op("div") g$，则称 $mu_0$ 具有散度表示。非负容量分解是指
$ mu|_(Omega) = mu_0|_(Omega) + mu_s|_(Omega) , $
其中 $mu_0$ 有限、扩散并具有散度表示，$mu_s$ 有限且 $p$-容量集中。带号情形写成 $mu = (mu_0^+ - mu_0^-) + (mu_s^+ - mu_s^-)$，其中正负两部分互相奇异。
]

扩散性对零测度、可数和、密度加权与限制封闭。有界集上的 Lebesgue 测度是扩散的（由球上的 $p$-Poincaré 外容量不等式），但它不是单位球上的集中测度。

#theorem[容量分解的唯一性][
设 $p > 0$。非负 Borel 测度的任意两个容量分解在 $Omega$ 上给出相同的扩散部分与相同的奇异部分。把非负的 $L^1(Omega)$ 密度加到扩散部分上只改变 $mu_0$ 与 $f$，而不改变 $mu_s$ 与 $g$；非负容量分解可以自然地嵌入带号分解。
]
#proof[
零容量集上的取值分别决定了扩散部分与奇异部分，故二者由 $mu|_(Omega)$ 唯一确定；其余断言由定义直接验证。
]

#definition[重整化解][
给定带号容量分解，称 $u$ 是方程
$ -Delta_p u = (mu_0^+ - mu_0^-) + (mu_s^+ - mu_s^-) quad "于" Omega, quad u = 0 quad "于" partial Omega $
的重整化解（依 Dal Maso–Murat–Orsina–Prignet 的定义）。若 $mu$ 是非负 Borel 测度，称 $u$ 是 $-Delta_p u = mu$ 的重整化解，是指存在 $mu$ 的一个容量分解，使 $u$ 是相应的带号重整化解。
]

解的概念可以通过容量分解刻画：$mu$ 的任一重整化解对其每个有效容量分解都是带号重整化解。它在 $Omega$ 上相等的测度下不变；当 $Omega$ 有界可测、$N >= 1$、$p >= 1$ 时，它在 $p$-拟处处修改下不变。零函数是零测度的重整化解。

最后考虑与 Lane–Emden 方程相关的容量条件。典范 Fourier–Bessel 容量由实值 Schwartz 函数的 Bessel 势空间范数给出。

#definition[典范 Bessel 容量][
对 $alpha >= 0$、$s >= 1$ 与 $E subset.eq bb(R)^N$，令
$ "Cap"_(alpha, s)(E) = inf_(phi in cal(S)(bb(R)^N), thin phi >= 1 " 于 " E) norm(phi)_(L^(alpha, s)) . $
]

空集的 Bessel 容量为零，容量关于集合单调，每个紧集具有有限容量；当 $alpha >= 0$、$s > 1$ 时，集合的体积被其 Bessel 容量控制，这是 Mihlin–Hörmander 乘子定理的推论。对 $p >= 2$，截断 Wolff 势关于测度次可加（在标准公理下）。

#definition[Lane–Emden 条件][
设 $Omega$ 有界，$p > 1$，$q > p - 1$，$mu$ 为非负 Borel 测度。下列四条称为 Phuc–Verbitsky 条件：
+ 幂源可解性：存在 $epsilon > 0$ 与 $u$，使 $-Delta_p u = u^q dif x + epsilon mu$ 在 $Omega$ 中成立；
+ Bessel 容量控制：存在 $C_1 >= 0$，使对每个紧集 $E subset.eq Omega$ 有 $mu(E) <= C_1 "Cap"_(p, q/(q - p + 1))(E)$；
+ 局部 Wolff 检验：存在 $C_2 >= 0$，使每个球 $B_r(x_0)$ 上成立截断 Wolff 势的局部积分不等式；
+ 迭代 Wolff 条件：$cal(W)_(1, p)^(2 op("diam") Omega)[mu|_(Omega)]$ 的 $q$ 次幂在 $Omega$ 上可积，且几乎处处满足迭代自改进估计。
]

这四条各有等价的刻画。零测度在相应参数范围内满足全部条件；有上界密度 $f <= M$ 在 $1 < p$、$q > p - 1$ 时满足 Bessel 容量控制。反之，$bb(R)^3$ 中单位球上的单位 Dirac 质量在 $(p, q) = (2, 4)$ 时不满足局部 Wolff 检验，而无限点质量 $(+infinity) dot delta_(x_0)$ 既不满足幂源可解性，也不满足 Bessel 容量控制。此外，当 $N >= 2$ 时，球 $B_R(0)$ 上的径向扭转函数 $x |-> max(0, R^2 - norm(x)^2)$ 满足无条件的双侧 $(1, 2)$-Wolff 估计。
