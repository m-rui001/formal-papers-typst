== Orlicz 函数、Baire 测度与求和矩阵

#definition[Orlicz $N$-函数][设 $phi : bb(R) -> bb(R)$ 连续、偶，在 $bb(R)$ 上凸，满足 $phi(0) = 0$，在 $(0, infinity)$ 上严格递增，并且 $lim_(x -> 0) phi(x) / x = 0$，$lim_(x -> infinity) phi(x) / x = infinity$。]

这类函数在原点处可微且导数为 $0$，处处非负，并且 $abs(x) <= abs(y)$ 蕴含 $phi(x) <= phi(y)$。其 Legendre–Fenchel 共轭由 $phi^*(y) = sup_(x in bb(R)) (x y - phi(x))$ 给出；超线性增长保证上确界有限，于是得到减法形式的 Fenchel–Young 不等式 $x y - phi(x) <= phi^*(y)$。共轭保持偶性并对函数的逐点序反转，伸缩公式 $(x mapsto a phi(b x))^*(y) = a phi^*(y / (a b))$ 对 $a > 0$、$b != 0$ 成立。若 $phi$ 偶且在 $0$ 处连续，则对 $a > 0$、$epsilon > 0$，估计 $phi^*(epsilon / a) <= B$ 等价于对所有 $lambda > 0$ 有 $lambda epsilon - phi(a lambda) <= B$；对 $N$-函数而言，偶性、连续性与有界性条件自动满足。

#theorem[Legendre–Fenchel 对偶][若 $phi$ 为 Orlicz $N$-函数，则 $phi^*$ 也是 Orlicz $N$-函数。]

#proof[偶性与凸性由共轭的一般性质得到，$phi^*(0) = 0$ 来自 $phi$ 的超线性增长；严格单调性与两个极限由 Fenchel–Young 不等式及其反向估计得到。]

若一个 $N$-函数在 $abs(x) <= x_0$ 上等于 $c x^2$（$c > 0$），则称其为二次 $N$-函数；此时共轭在 $abs(y) <= 2 c x_0$ 上等于 $y^2 / (4 c)$。标准的幂二次族为
$ phi_p(x) = cases(x^2 / 2 & "若" abs(x) <= 1, abs(x)^p / p - 1 / p + 1 / 2 & "否则")。 $
当 $1 < p$ 时 $phi_p$ 是二次 $N$-函数，$p = 2$ 时它就是 $x^2 / 2$；$p = 1$ 时得到 Huber 损失，此时 $phi_1(x) / x -> 1$，故不满足超线性条件。设 $1 < p$、$1 < q$ 且 $1/p + 1/q = 1$，则 $phi_p^* = phi_q$，其证明在二次核心之外归结为幂函数的共轭 $abs(x)^p / p mapsto abs(y)^q / q$，在核心之内由二次型直接计算；特别地 $phi_2$ 自对偶。作为应用，对 $K > 0$、$beta > 0$ 有 $integral_0^infinity e^(-K x^beta) dif x = (1/beta) K^(-1/beta) Gamma(1/beta)$，且级数 $sum_(n >= 1) e^(-K n^beta)$ 收敛，积分判别法同时给出其尾和的定量上界。

#definition[Baire $sigma$-代数][设 $X$ 为拓扑空间。使所有紧支撑连续实值函数都可测的最小 $sigma$-代数称为 $X$ 上的 Baire $sigma$-代数。]

Baire 可测集总是 Borel 可测的。若 $f$ 紧支撑连续且 $a > 0$，则 $f^(-1)(lr([a, infinity)))$ 是紧 $G_delta$ 集；反之在局部紧 Hausdorff 空间上，每个紧 $G_delta$ 集是某个取值于 $[0,1]$ 的紧支撑连续函数的水平集 $f^(-1)(\{1\})$。

#theorem[Baire $sigma$-代数的刻画][在局部紧 Hausdorff 空间上，由紧支撑连续实值函数生成的 $sigma$-代数等于由紧 $G_delta$ 集生成的 $sigma$-代数；特别地，每个紧 $G_delta$ 集都是 Baire 可测的。]

两个方向的包含关系分别由上述两类水平集表示给出。Lebesgue 可积函数在有限测度中按 vague 拓扑稠密：对 $bb(R)^n$ 上的每个有限 Borel 测度 $mu$，存在可积函数列 $(f_k)$，使对每个有界连续函数 $g$ 有 $integral g f_k dif x -> integral g dif mu$。Fubini–Tonelli 定理的假设不可削弱。在 $[0,1] times [0,1]$ 上，第一因子取 Lebesgue 测度，第二因子取计数测度，则存在与乘积测度在所有可测集上一致的 Borel 测度 $pi$，使对角线集的两个累次积分不相等：它在第二因子上的截面是单点，在第一因子上的截面测度为零。又取核 $f(m,n)$，当 $m = n$ 时为 $1$，当 $m = n+1$ 时为 $-1$，其余为 $0$，在 $bb(N) times bb(N)$ 上配计数测度，则每一片与外层被积函数都可积，两个累次积分存在但不相等，而 $abs(f)$ 的二重积分发散。在可数–余可数 $sigma$-代数与只取 $0$、$1$ 的测度下，以第一不可数序数为例可得乘积可测性失效的反例。

#definition[正则求和矩阵][设 $a_(i j) in bb(C)$。若对每个收敛序列 $s_j -> L$，级数 $sigma_i = sum_(j=0)^infinity a_(i j) s_j$ 对每个 $i$ 收敛且 $sigma_i -> L$，则称 $(a_(i j))$ 为正则求和矩阵。]

#theorem[Silverman–Toeplitz 定理][矩阵 $(a_(i j))$ 是正则求和矩阵，当且仅当每一列趋于 $0$、各行的 $ell^1$ 范数一致有界，并且行和趋于 $1$。]

#proof[必要性由对常值序列与特征序列的检验得到；充分性把 $s_j$ 写成 $L$ 与一个趋于零的余项之和，用行和条件处理主项，用行范数的一致界与列条件控制余项。]

算术平均矩阵 $a_(i j) = 1/(i+1)$（$j <= i$）把某个无界序列变为收敛于 $0$ 的序列，因而严格推广普通收敛；零矩阵则不是正则的。给定 $r_i in [0,1)$ 且 $r_i -> 1$，Abel 矩阵 $a_(i j) = (1 - r_i) r_i^j$ 是正则求和矩阵，并把无界交错序列 $(-1)^j (j+1)$ 变为收敛于 $0$ 的序列。
