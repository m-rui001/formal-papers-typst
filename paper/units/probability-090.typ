== 大偏差原理

设 $X$ 为拓扑空间，其开集均可测，$(mu_i)$ 是沿滤子 $l$ 的一族测度，$(epsilon.alt_i)$ 是满足 $epsilon.alt_i -> 0$ 的正数列，称为速度。

#definition[大偏差原理][
设 $I : X -> [0, infinity]$ 下半连续。若对每个开集 $G$ 有
$ op("liminf")_i epsilon.alt_i op("log") mu_i (G) >= - op("inf")_(x in G) I(x) $
且对每个闭集 $F$ 有
$ op("limsup")_i epsilon.alt_i op("log") mu_i (F) <= - op("inf")_(x in F) I(x) $
则称 $(mu_i)$ 以速率 $I$ 满足大偏差原理。若上界只对紧集要求，则称满足弱大偏差原理；此时若 $I$ 的有限水平集皆紧，则称 $I$ 为好速率函数。
]

指数紧性要求对每个 $M > 0$ 存在紧集 $K$ 使
$ op("limsup")_i epsilon.alt_i op("log") mu_i (K^c) < - M $。
与之配合的是最大项原理，它使有限并与有限和的指数尺度由最大项决定。

#lemma[最大项原理][
设 $epsilon.alt_i -> 0$。对任意非空有限指标集 $s$ 及非负数族 $a_(k i)$，
$ op("limsup")_i epsilon.alt_i op("log") sum_(k in s) a_(k i) = op("sup")_(k in s) op("limsup")_i epsilon.alt_i op("log") a_(k i) $。
对测度的有限并 $union.big_(k in s) A_k$ 也有同样的等式，且不要求各集合可测。
]

若两族取值于伪度量空间的映射 $Y_i, Z_i$ 满足对每个 $delta > 0$ 都有
$ op("limsup")_i epsilon.alt_i op("log") bb(P)(d(Y_i, Z_i) > delta) = - infinity $，
则称它们指数等价；指数等价是自反、对称、传递的，并保持大偏差原理及其速率函数。

#theorem[指数紧性与速率的唯一性][
若 $(mu_i)$ 指数紧且满足以 $I$ 为速率的弱大偏差原理，则它满足完整的大偏差原理；在 Hausdorff 空间上，此时 $I$ 必为好速率函数。在正则空间上，沿非平凡滤子，大偏差原理的速率函数由逐点公式
$ I(x) = - op("inf")_(G in cal(N)(x)) op("liminf")_i epsilon.alt_i op("log") mu_i (G) $
唯一确定，其中 $cal(N)(x)$ 为 $x$ 的开邻域族；局部紧空间上的弱大偏差原理有同样的唯一性。
]

一维情形的主要速率函数是 Cramér 速率函数。设实值随机变量 $X$ 的累积量生成函数为 $Lambda(t) = op("log") bb(E)[e^(t X)]$，其定义域为使 $e^(t X)$ 可积的 $t$ 全体；令
$ I(x) = op("sup")_t (t x - Lambda(t)) $，
其中上确界取遍定义域。它下半连续且凸，在期望处取 $0$，并在期望右侧单调不减；若 $0$ 是定义域的内点，则它线性强制，因而是好速率函数，且仅在期望处取零。闭形式包括高斯分布的 $(x - m)^2 / (2 v)$、Bernoulli 分布的二元相对熵，以及自由度为 $k$ 的卡方分布的 $(x - k - k op("log")(x / k)) / 2$；Cauchy 分布的速率函数恒为零，故不是好速率函数。

#theorem[Cramér 定理][
设 $X_1, X_2, dots$ 独立同分布且 $0$ 属于 $e^(t X_1)$ 的可积域的内部，$S_n = X_1 + dots + X_n$。则 $S_n / n$ 的分布以速度 $n^(-1)$、速率
$ I(x) = op("sup")_t (t x - Lambda(t)) $
满足大偏差原理。特别地，对 $x < bb(E)[X_1]$ 有
$ op("lim")_(n -> infinity) n^(-1) op("log") bb(P)(S_n / n <= x) = - I(x) $。
]

#theorem[Gärtner–Ellis 定理][
设 $(mu_n)$ 是有限维欧氏空间上的概率测度，其尺度化的对数矩母函数的上极限在每个方向 $lambda$ 上不超过处处有限的 $Psi$。则 $(mu_n)$ 自动指数紧，且对每个闭集 $F$ 有
$ op("limsup")_n epsilon.alt_n op("log") mu_n (F) <= - op("inf")_(x in F) I(x) $，
其中
$ I(x) = op("sup")_lambda (lr(chevron.l lambda, x chevron.r) - Psi(lambda)) $。
一维时，若尺度化累积量生成函数逐点收敛于处处可微的 $Lambda$，则 $(mu_n)$ 以速率 $Lambda$ 的 Legendre 变换满足完整的大偏差原理。
]

概率测度的弱拓扑在 Polish Borel 空间上由有界 Lipschitz 距离 $d_("BL")$ 度量。相对熵 $D(nu parallel mu)$ 在该拓扑下下半连续且有限水平集紧。

#theorem[Sanov 定理][
设 $E$ 为 Polish Borel 空间，$mu$ 为其上的概率测度，$X_1, X_2, dots$ 独立同分布且共同分布为 $mu$。则经验测度
$ hat(mu)_n = n^(-1) sum_(i=1)^n delta_(X_i) $
在概率测度的弱拓扑下以速度 $n^(-1)$、速率 $I(nu) = D(nu parallel mu)$ 满足大偏差原理。有限字母表情形可由型方法给出精确的非渐近上下界。
]

Varadhan 积分引理表明：若 $(mu_i)$ 以速率 $I$ 满足大偏差原理，$phi$ 下半连续且其上尾指数积分可忽略，则
$ epsilon.alt_i op("log") integral e^(phi / epsilon.alt_i) dif mu_i -> op("sup")_x (phi(x) - I(x)) $；
有界连续函数自动满足尾条件，而尾条件本身不可省。与之对偶的 Dupuis–Ellis Laplace 原理断言，对有界连续函数 $F$，
$ - epsilon.alt_i op("log") integral e^(- F / epsilon.alt_i) dif mu_i -> op("inf")_x (F(x) + I(x)) $；
在 Borel 伪度量空间上，对好速率函数，大偏差原理与 Laplace 原理等价，且 Laplace 下界只需对有界 Lipschitz 函数验证。以连续势 $phi$ 作指数倾斜后，倾斜测度满足速率
$ I_phi(x) = I(x) - phi(x) + op("sup")_y (phi(y) - I(y)) $
的大偏差原理，在超线性指数矩条件下它仍为好速率函数。

Csiszár–Gibbs 勾股恒等式把相对熵与指数倾斜联系起来，并推出 Gibbs 条件化原理：经验测度在闭凸集上指数集中于相对熵的唯一极小点。对有限状态不可约 Markov 链，经验对测度的速率函数是它相对于自身首边缘与转移核的乘积测度的相对熵，对非移位不变的对测度取 $infinity$；它有 Fenchel–Legendre 变分表示，并以平稳对测度为唯一零点。在 $L^p$-Wasserstein 拓扑下，Sanov 定理成立当且仅当 $mu$ 具有所有尺度的 $p$-指数矩。

连续映射下的收缩原理、连续单射下的逆收缩原理以及指数好的逼近均成立。子列紧性与对角线抽取表明：若 $(mu_n)$ 指数紧，且每个满足大偏差原理的子列的速率函数都是 $I_0$，则整列以 $I_0$ 满足大偏差原理。

逃逸的 Dirac 质量 $delta_n$ 满足速率恒为 $infinity$ 的弱大偏差原理，但既不指数紧，也不满足任何速率函数的完整原理；交替的 $delta_0, delta_1$ 序列指数紧却不满足任何大偏差原理；常数的对称 Rademacher 测度说明 Gärtner–Ellis 定理中的可微性不可省。Petrov 的有界独立同分布和的指数尾界、Fan–Grama–Liu 的超鞅极大不等式以及条件 Hoeffding 引理，给出上述原理的非渐近定量版本。
