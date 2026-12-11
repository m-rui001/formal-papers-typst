== 加权图上的等周不等式与 Sobolev 不等式

设 $X$ 为顶点集，权函数 $b : X times X -> bb(R)$ 满足对称性 $b(x, y) = b(y, x)$ 与非负性，并且对每个 $x$ 级数 $sum_y b(x, y)$ 收敛；此时称 $(X, b)$ 为局部可和的加权图，并记 $op("deg")_b(x) = sum_y b(x, y)$。对函数 $f : X -> bb(R)$，沿有序点对的差分梯度为 $nabla_(x y) f = f(y) - f(x)$，平均 Laplace 算子为 $ (Delta f)(x) = op("deg")_b(x)^(-1) sum_y (f(y) - f(x)) b(x, y) $，度为零时取 $0$。它与非归一化的正形式算子 $L_b$ 的关系是 $ (Delta f)(x) = - op("deg")_b(x)^(-1) (L_b f)(x) $，所以 $Delta$ 在权函数乘以正常数时保持不变；对局部有限的简单图取 $0$ 与 $1$ 值的权时，它退化为按组合度归一化的邻点平均。

#definition[顶点测度与边边界测度][对有限集 $Omega subset.eq X$，顶点测度与边边界测度分别为 $ mu(Omega) = sum_(x in Omega) op("deg")_b(x) $ 与 $ sigma(partial Omega) = sum_(x in Omega) sum_(y in.not Omega) b(x, y) $。]

单点的边边界测度等于其加权度，有限顶点集上取补集不改变边边界测度，而在连通的非平凡加权图上每个非空有限集的顶点测度严格为正。对有限集 $Omega$ 与函数 $f$，若 $op("deg")_b$ 在 $Omega$ 上处处非零，则有散度型 Green 公式 $ sum_(x in Omega) (Delta f)(x) op("deg")_b(x) = sum_(x in Omega) sum_(y in.not Omega) (f(y) - f(x)) b(x, y) $；对紧支撑的 $g$，分部积分公式给出 $ sum_x (Delta f)(x) g(x) op("deg")_b(x) = - (1/2) sum_(x, y) b(x, y) (f(y) - f(x)) (g(y) - g(x)) $。

#theorem[离散余面积公式与层蛋糕恒等式][对紧支撑函数 $f$ 与 $t > 0$，令 $ Omega_t(f) = lr(\{ x in op("supp") f | t <= abs(f(x)) \}) $。则对任意 $q > 0$ 有 $ sum_x abs(f(x))^q op("deg")_b(x) = integral_0^infinity q t^(q - 1) mu(Omega_t(f)) dif t $，并且 $ integral_0^infinity sigma(partial Omega_t(f)) dif t = (1/2) sum_(x, y) b(x, y) abs(abs(f(x)) - abs(f(y))) $。]

#proof[有关的差分级数均可和，故可逐项交换求和与积分；把绝对值之差按层分解，再对点对逐个求和即得。]

由此还得到以边边界测度控制加权 $ell^s$ 范数的层蛋糕不等式。

设 $G_b$ 为 $b$ 的支撑图，$d$ 为其组合距离。严格测地球 $ B_r(xi) = lr(\{ x | d(xi, x) < r \}) $ 在连通且局部有限时是有限集。向心边权 $ w_x^xi = sum_(d(xi, y) < d(xi, x)) b(x, y) $ 度量从 $x$ 指向基点方向的边，连通图上 $x != xi$ 时它严格为正。相对等周维数 $ nu_r = inf lr(\{ op("deg")_b(x) / w_x^xi | xi in X, x in B_r(xi) without \{xi\} \}) $ 随 $r$ 单调不增，连通非平凡时恒有 $nu_r >= 1$，而对无权图在 $r = 2$ 时它等于最小度。

#definition[性质 $P$][称 $(X, b)$ 满足性质 $P(delta, iota, R_0)$，如果 $delta > 0$、$iota >= 1$、$R_0 > 0$，支撑图连通，并且对任意基点及半径不超过 $R_0$ 的严格球内的每条边，存在与基点的距离严格更小、同时与该边两端相邻的顶点，使相应的两条边权均不小于原边权的 $delta$ 倍。]

在此条件下每个顶点的加权度严格为正，且 $nu_(R_0 + 1) >= 1$。严格球的边界有分解 $ sigma(partial B_r(xi)) = sum_(y in B_(r + 1)(xi) without B_r(xi)) w_y^xi $，即球边界测度是球外一层的向心边权之和。

#theorem[性质 P 下的球体积增长][设 $(X, b)$ 满足性质 $P(delta, iota, R_0)$，并记 $n = delta nu_(R_0 + 1)$。则对 $0 < r <= R_0$ 及任意有限集 $S subset.eq B_r(xi)$，有 $ (delta / (r + iota)) mu(S) <= sigma(partial S) $；特别地 $ (1 + n / (r + iota)) mu(B_r(xi)) <= mu(B_(r + 1)(xi)) $。逐层迭代，对 $1 <= r <= R_0 + 1$ 有 $ op("deg")_b(xi) ((floor(r) + iota + n) / (1 + iota + n))^n <= mu(B_r(xi)) $。]

#proof[把球边界分解与性质 P 给出的向心边权下界结合起来即得一步增长估计，再对半径逐层累乘。]

#theorem[小体积子集等周不等式][设 $(X, b)$ 满足性质 $P(delta, iota, R_0)$，$n = delta nu_(R_0 + 1)$，并且 $op("deg")_b(x) >= omega > 0$。令 $ v_0 = op("max")(3 omega / 2, (omega / 2) e^(-n) ((floor(R_0) + 1 + iota + n) / (1 + iota + n))^n) $。则每个满足 $mu(Omega) <= v_0$ 的非空有限集 $Omega$ 都满足 $ sigma(partial Omega) >= c mu(Omega)^(1 - 1/n) $，其中常数 $c > 0$ 只依赖于上述参数。]

#proof[用有限 Vitali $3r$-覆盖引理把集合换成若干半径受控的严格球，对每个球使用球体积增长与边界下界，合并即得。]

小体积限制不可去除：有限图上阈值 $v_0$ 严格小于总顶点测度。

#theorem[Sobolev 不等式与 Nash 不等式的等价][设 $n > 2$，$1 <= p < n$，$q = n p / (n - p)$。若每个满足 $mu(Omega) <= v_0$ 的有限集都满足 $sigma(partial Omega) >= c mu(Omega)^(1 - 1/n)$，则紧支撑函数满足 $ell^1$-与 $ell^p$-Sobolev 不等式，其常数带有一项由支撑体积决定的截断修正：当支撑测度不超过 $v_0$ 时该项为 $0$，否则为 $v_0^(-1/n)$；取 $v_0 = infinity$ 时得到全局形式。此外，对任意 $D subset.eq X$，$C_c(D)$ 上的齐次 $ell^2$-Sobolev 不等式与 Nash 不等式 $ norm(f)_2^(2 + 4/n) <= B h_(b, 0)(f) norm(f)_1^(4/n) $ 互相等价，其中 $ h_(b, 0)(f) = (1/2) sum_(x, y) b(x, y) (f(y) - f(x))^2 $；Nash 不等式又推出 $ell^2$-Dirichlet Poincaré 不等式以及有限域上的 Faber–Krahn 型谱下界。]

#proof[前一部分由余面积公式与层蛋糕恒等式给出。等价性则按二进截断 $f_k$ 逐层分解能量，利用 $sum_k h_(b, 0)(f_k) <= h_(b, 0)(f)$ 以及二进超水平集的测度估计，在两种不等式之间互相转换。]

三个顶点的完全图满足 $P(1, 1, 1)$，但不满足 $P(2, 1, 1)$；在其两个顶点的子域上，对任意 $n > 2$ 都有常数 $B = 1$ 的 Nash 不等式与相应的齐次 Sobolev 不等式，而在整个顶点集上常值函数的 Dirichlet 能量为零，故不存在正的 Nash 常数。
