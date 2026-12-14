== 时间尺度演算与 Toeplitz 算子的渐近谱理论

时间尺度是实直线上的非空闭子集，它同时涵盖连续情形 $bb(R)$、离散情形 $bb(Z)$ 以及几何情形 $lr(\{ q^n | n in bb(N) \})$（$q > 1$）。

#definition[时间尺度与跳跃算子][设 $bb(T)$ 为时间尺度。对 $t in bb(T)$，令 $sigma(t) = op("inf") lr(\{ s in bb(T) | t < s \})$，当 $bb(T)$ 中没有大于 $t$ 的点时取 $sigma(t) = t$；对称地定义后向跳跃算子 $rho(t) = op("sup") lr(\{ s in bb(T) | s < t \})$。粒度函数为 $mu(t) = sigma(t) - t$ 与 $nu(t) = t - rho(t)$。]

若 $t < sigma(t)$，称 $t$ 为右散点，若 $t$ 不是上界且 $sigma(t) = t$，则称为右稠点；左散点与左稠点对称定义。右散点集至多可数，且当 $a, b in bb(T)$ 时，$lr([a, b) without bb(T))$ 被开区间族 $lr((t, sigma(t)))$ 不交地分割。在去掉最大元所得的 $bb(T)^kappa$ 上，$Delta$-导数由沿 $bb(T)$ 取的极限
$ f^Delta(t) = lim_(s -> t) (f(sigma(t)) - f(s)) / (sigma(t) - s) $
定义；$nabla$-导数与带权 $alpha in [0, 1]$ 的菱形导数类似定义，且当两者都存在时菱形导数等于 $alpha f^Delta(t) + (1 - alpha) f^nabla(t)$。

$Delta$-测度是限制在 $bb(T)$ 上的 Lebesgue 测度加上集中在每个右散点 $t$ 处、质量为 $mu(t)$ 的原子测度，$nabla$-测度对称地定义。于是 $integral_a^b f(s) Delta s$ 是 $f$ 在 $lr([a, b) inter bb(T))$ 上关于 $Delta$-测度的积分，而菱形积分是 $alpha$ 倍 $Delta$-积分与 $1 - alpha$ 倍 $nabla$-积分之和；它对区间可加、对被积函数线性，并在 $alpha in [0, 1]$ 时保持非负性与单调性。在 $bb(R)$ 上它退化为通常的 Lebesgue 积分，在 $bb(Z)$ 上退化为有限和。

#theorem[Guseinov 推送表示][设时间尺度 $bb(T)$ 含于有界区间 $lr([a, b])$ 且 $a, b in bb(T)$。则 $Delta$-测度恰是限制在 $lr([a, b])$ 上的 Lebesgue 测度在后向跳跃算子 $rho$ 下的推送；特别地，对任意 $Delta$-可积的 $f$ 有 $ integral_a^b f(s) Delta s = integral_a^b f(rho(s)) dif s $。]

右稠点处沿 $bb(T)$ 的连续性与左稠点处沿 $bb(T)$ 的左极限给出右稠连续函数的概念，这类函数在紧区间上有界并且 $Delta$-可积。回归函数 $p$ 要求在 $bb(T)^kappa$ 上 $1 + mu(t) p(t) != 0$，其 Hilger 圆加法为 $p ⊕ q = p + q + mu p q$，据此可定义广义指数函数；对非负右稠连续函数的 Gronwall–Bellman 型不等式及其迭代形式亦随之成立。

Toeplitz 矩阵是元素只依赖于指标差 $i - j$ 的方阵。$2k + 1$-带状 Toeplitz 矩阵 $T_(k) = (n; k; sigma, delta, tau)$ 由主对角线 $delta$、下对角线 $sigma$ 与上对角线 $tau$ 决定。

#theorem[带状 Toeplitz 矩阵的正规性][设 $k <= n / 2$。实 $2k + 1$-带状 Toeplitz 矩阵 $T_(k) = (n; k; sigma, delta, tau)$ 正规，当且仅当它对称（$sigma = tau$）或平移反对称（$sigma = -tau$）。]

以 Frobenius 范数度量，矩阵到对称矩阵的投影由对角线平均给出，到 Toeplitz 子空间与带状 Toeplitz 子空间的最近元分别是逐条对角线取平均与截断平均。记 $T_(1,(k))^*$ 为对称部分，$C = sum_(j=0)^(k-1) (n - j - 1) sigma_j tau_j$；当 $C >= 0$ 时对称部分是 $T_(k)$ 的最近正规带状 Toeplitz 矩阵，$C > 0$ 时它唯一。三对角情形的精确距离为 $d_F (T_(1))^2 = ((n - 1) / 2) (abs(sigma_0) - abs(tau_0))^2$。

对称情形对应三角符号 $g(theta) = delta + 2 sum_(j=1)^k sigma_j cos(j theta)$，它连续、偶，并且满足 $abs(g(theta)) <= abs(delta) + 2 sum_(j=1)^k abs(sigma_j)$。二次型可写成
$ x^T T_(k) x = (1 / (2 pi)) integral_(-pi)^pi g(theta) abs(sum_r x_r e^(i r theta))^2 dif theta $，
故 $g >= 0$ 蕴涵半正定，而 $g$ 不在任何非空开区间上恒为零时得到正定。

#theorem[Szegő 第一极限定理][设 $F$ 连续，$g$ 为对称带状 Toeplitz 矩阵的符号。则当 $n -> infinity$ 时，$ (1 / n) sum_(h=1)^n F(lambda_h (T_(k)^((n)))) -> (1 / pi) integral_0^pi F(g(theta)) dif theta $。]

对系数绝对可和的实序列 $f$ 生成的实对称 Toeplitz 矩阵 $T_n(f)$，相应的极限为 $(1 / (2 pi)) integral_(-pi)^pi Phi(g(theta)) dif theta$；若符号满足 $g >= m > 0$，则还有对数行列式极限 $lim_(n -> infinity) (1 / n) log op("det") T_n(f) = (1 / (2 pi)) integral_(-pi)^pi log g(theta) dif theta$。多级情形下，对任意 $f in L^1(lr([-pi, pi]^k))$，多级 Toeplitz 矩阵的奇异值按 $abs(f)$ 渐近分布，而对实值 $f$ 其特征值按 $f$ 渐近分布；这一结论同样可由逼近类序列的收敛定理得到。

圆周上处处非零的连续函数的环绕数定义为其规范化所得单位圆路径的拓扑度。它在同伦下不变，对逐点乘积可加，取逆、取共轭或反向时变号，而 $t |-> e^(2 pi integral)$ 的环绕数为 $n$。任何处处非零的连续闭路都同伦于相应的 Fourier 单项式，可逆矩阵值闭路则可化归为对角 Fourier 特征。

#theorem[块 Toeplitz 算子][设 $f$ 是单位圆上连续的 $k times k$ 矩阵值符号。块 Toeplitz 算子 $T_f$ 是 Fredholm 算子，当且仅当对所有 $t$ 都有 $op("det") f(t) != 0$；其本质谱为 $lr(\{ mu in bb(C) | exists t, op("det")(f(t) - mu I) = 0 \})$，指标由行列式函数的环绕数决定，环绕数为零时 $T_f$ 是 Weyl 算子。]

其余结构可由上述结果读出：行循环矩阵被离散 Fourier 变换同时酉对角化且对求逆封闭；Hermite 半正定 Toeplitz 矩阵可分解为噪声项与单位圆节点上的加权 Vandermonde 秩一外积之和；带状 Toeplitz 算子在符号曲线之外绕数非零处的伪谱呈指数增长；单位圆上的正交多项式则给出 Szegő 再生核与加权 Hardy 空间。
