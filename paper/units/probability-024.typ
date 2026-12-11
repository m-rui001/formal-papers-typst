== 概率集中不等式

设 $(Omega, cal(F), P)$ 为概率空间。集中不等式刻画的是：若干弱相依随机变量之和，或乘积空间上的整体函数，偏离其均值超过 $epsilon$ 的概率如何随 $epsilon$ 与样本量衰减。下面先引入有界差分与指数矩两类工具，再依次给出 Bennett–Bernstein 型、McDiarmid 型与 Cantelli 型尾界，最后说明它们对经验分布函数与重对数律的应用。

#definition[有界差分][
设 $I$ 为有限指标集，$(alpha_i, mu_i)_(i in I)$ 为概率空间族。称 $f : product_(i in I) alpha_i -> bb(R)$ 具有有界差分常数 $c = (c_i)_(i in I)$，如果对每个 $i in I$ 与任意 $x, x' in product_(i in I) alpha_i$，只要 $x_j = x'_j$ 对一切 $j != i$ 成立，就有
$ abs(f(x) - f(x')) <= c_i . $
]

这样的常数必为非负，而全局振幅满足 $abs(f(x) - f(x')) <= sum_(i in I) c_i$。可分和 $x |-> sum_(i in I) g_i(x_i)$ 具有有界差分，只要每个 $g_i$ 的振幅不超过 $c_i$；若各坐标空间是直径不超过 $D_i$ 的伪度量空间而 $f$ 逐坐标 $L_i$-Lipschitz，则可取 $c_i = L_i D_i$。有界差分对坐标重排与逐坐标取平均封闭。

#proposition[Bennett 率函数][
记 $phi(u) = e^u - 1 - u$，$psi(u) = (1 + u) log(1 + u) - u$（$u > -1$）。对一切 $u >= 0$ 与 $s in bb(R)$ 有 $s u - phi(s) <= psi(u)$，并在 $s = log(1 + u)$ 处取等号。此外
$ frac(u^2, 2(1 + u/3)) <= psi(u), quad 1 + u - sqrt(1 + 2u) <= psi(u), quad frac(u^2, 2) <= psi(-u) quad (u in [0, 1)), $
其中第一式在 $u > 0$ 时严格成立。
]

#proof[
指数余项的积分表示 $phi(u) = u^2 integral_0^1 (1 - s) e^{s u} dif s$ 表明 $phi(u)/u^2$ 单调不减，逐点余项估计与凸性给出上述比较；对偶不等式则是 Legendre–Fenchel 对偶的直接计算。
]

#theorem[Bennett 与 Bernstein 指数尾界][
设 $(X_i)_(i in s)$ 相互独立，均值为零，几乎必然满足 $X_i <= b$（$b > 0$），并记 $v = sum_(i in s) bb(E)[X_i^2] > 0$。则对每个 $epsilon > 0$，
$ P lr(( sum_(i in s) X_i >= epsilon )) <= exp lr(( -frac(v, b^2) psi lr((frac(b epsilon, v))) )) . $
若改为 $abs(X_i) <= b$，则双侧偏差的概率至多为右端的两倍。由于 $psi$ 控制 Bernstein 率函数，特别地有
$ P lr(( sum_(i in s) X_i >= epsilon )) <= exp lr(( -frac(epsilon^2, 2(v + b epsilon/3)) )) . $
]

#proof[
由 $e^{t x} <= 1 + t x + (phi(t b)/b^2) x^2$（$x <= b$，$t >= 0$）得到逐项矩母函数上界，相乘后对 $t$ 取最优倾斜 $t = b^(-1) log(1 + b epsilon/v)$。
]

特别地，对成功概率为 $q$ 的 $m$ 个独立 Bernoulli 变量之和，双侧尾概率不超过 $2 exp(-theta^2/(2 m q(1 - q) + 2 theta/3))$；对参数为 $r$ 的 Poisson 变量，有 $P(K - r >= t) <= exp(-r psi(t/r))$，而当 $t in [0, r)$ 时 $P(K - r <= -t) <= exp(-t^2/(2r))$。

没有独立性时，一个自然的替代是适应过程：长度为 $q$ 的轨迹 $h = (h_0, dots, h_(q-1))$ 逐步生成，第 $t$ 步取值的分布可任意依赖于已出现的取值。记 $N(h)$ 为使给定标志成立的下标个数。若每一步使标志成立的条件概率至多为 $p$，则上尾 $P(N >= q(p + tau))$ 随 $q$ 指数衰减，其指数由 Bennett 型率函数给出；若条件概率至少为 $p$，则下尾有相应的乘法型 Chernoff 界。另一方面，若有限域上的函数值分布是成对独立的，则经验均值满足 Chebyshev 型集中；稀疏化保证 $t$-独立分布可以用至多 $abs(alpha)^t abs(beta)^t + 1$ 个函数支撑起来。

#theorem[McDiarmid 型不等式][
设 $f$ 在有限乘积概率空间 $(product_(i in I) alpha_i, product_(i in I) mu_i)$ 上可测且具有有界差分常数 $c$。则 $f$ 可积，方差满足
$ op("Var")(f) <= frac(1, 4) sum_(i in I) c_i^2, $
且对每个 $epsilon >= 0$，
$ P lr(( abs(f - bb(E) f) >= epsilon )) <= 2 exp lr(( -frac(2 epsilon^2, sum_(i in I) c_i^2) )) . $
]

#proof[
逐坐标取条件期望并用 Hoeffding 引理，得中心化矩母函数不超过 $exp(t^2 sum_(i in I) c_i^2/8)$，再作 Chernoff 界。方差估计是 Efron–Stein 不等式与 Popoviciu 振幅不等式的组合。
]

在 Bernoulli 乘积上，单坐标的 Hoeffding 常数 $1/8$ 可换成 Kearns–Saul 常数 $kappa(p) <= 1/8$（$p != 1/2$ 时严格），使矩母函数界改进为 $exp(t^2 sum_(i in I) kappa(p_i) c_i^2)$；改用 Bennett 型估计则得到方差敏感的 Bernstein 型尾界。常数 $1/8$ 的必要性可由两点分布上的单坐标函数看出。

#theorem[Cantelli 单侧不等式][
设 $X$ 平方可积，$sigma^2 = op("Var")(X)$。则对每个 $t > 0$，
$ P(X - bb(E) X >= t) <= frac(sigma^2, sigma^2 + t^2), $
且当 $sigma^2 > 0$ 时右端严格小于 Chebyshev 比 $sigma^2/t^2$。若 $bb(E) X > 0$，则对每个 $theta < 1$ 还有反向的 Paley–Zygmund 型下界
$ P(X >= theta bb(E) X) >= frac((1 - theta)^2 (bb(E) X)^2, sigma^2 + (1 - theta)^2 (bb(E) X)^2) . $
]

#proof[
关键是移位平方恒等式 $bb(E)[(X - bb(E) X + u)^2] = sigma^2 + u^2$；取 $u = sigma^2/t$ 并在事件上比较被积函数即可。下界由同一恒等式用于 $X - theta bb(E) X$ 得到。
]

界是精确的：以 $sigma^2/(sigma^2 + t^2)$ 的概率取 $t$、以其余概率取 $-sigma^2/t$ 的两点分布达到等号。

#corollary[无分布假设的 DKW 不等式][
设 $X_1, dots, X_n$ 独立同分布，共同分布为 $bb(R)$ 上任意 Borel 概率测度 $Q$，经验分布函数为 $F_n$。则存在绝对常数 $C, c > 0$，使对每个 $epsilon >= 0$，
$ P lr(( op("sup")_(t in bb(R)) abs(F_n(t) - F(t)) >= epsilon )) <= C exp(-c n epsilon^2) . $
]

证明用二进链把实轴分层，并在每一层上应用 Bernstein 不等式。若 $Q$ 的分布函数连续且在其支撑内部导数至少为 $p_"low" > 0$，则经验 $beta$-分位数满足 $P(abs(hat(q)_beta - q_beta) > epsilon) <= 2 exp(-2 n p_"low"^2 epsilon^2)$。

重对数律给出同一图景的几乎必然版本：若独立中心化变量满足 $abs(X_i) <= b$，则几乎必然地，当 $n$ 充分大时 $abs(sum_(i < n) X_i) <= sqrt(2) b (1 + epsilon) sqrt(n log log n)$；对 Bernoulli 序列，相应的归一化部分和的上极限几乎必然等于 $1$。几何与高斯情形有平行的结论：Prékopa–Leindler 不等式推出中心对称凸集的高斯测度在平移与收缩下不增，并由此得到 Šidák 不等式。稀疏随机投影则以二阶矩方法给出子空间嵌入：桶数 $s >= 2/(epsilon^2 delta)$ 时，以至少 $1 - delta$ 的概率保持 Frobenius 范数在 $(1 - epsilon)$ 与 $(1 + epsilon)$ 之间。
