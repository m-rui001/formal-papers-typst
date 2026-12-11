== 函数空间的重排、Orlicz 结构与范数的光滑性

设 $(alpha, mu)$ 为测度空间，$f : alpha -> [0, infinity]$ 几乎处处可测。$f$ 的递减重排 $f^*$ 是 $(0, infinity)$ 上单调不增且与 $f$ 等测的函数。Hardy–Littlewood 极大重排在 $t > 0$ 时等于 $t^(-1) integral_0^t f^*(s) dif s$，在 $t <= 0$ 时取 $f$ 的本质上确界；它逐点控制 $f^*$，在 $bb(R)$ 上单调不增，并满足次可加性，而递减重排本身逐点并不次可加，这正是取平均的原因。若对一切 $t > 0$ 都有 $integral_0^t f^*(s) dif s <= integral_0^t g^*(s) dif s$，则称 $f$ 被 $g$ 次优超；这一关系等价于两个极大重排的逐点比较，并可由水平截断的对偶刻画给出。卷积的极大重排则由 O'Neil 不等式控制，其右端是 $t$ 乘以两个函数的极大重排在 $t$ 处取值之积，再加上尾部积分 $integral_t^infinity f^*(s) g^*(s) dif s$。

#definition[Lorentz 范数][对 $0 < p, q < infinity$，令
$ norm(f)_(L^(p,q)) = lr(( integral_0^infinity (s^(1/p) f^*(s))^q dif s / s ))^(1/q), $
并在 $q = infinity$ 时取 $op("sup")_(s > 0) s^(1/p) f^*(s)$。几乎处处强可测且此量有限的函数构成 Lorentz 空间 $L^(p,q)(mu)$。]

#theorem[Hardy 平均不等式与指数阶梯][对任意测度与 $1 < p$，极大重排的 $L^p(0, infinity)$ 半范数被 $f^*$ 的 $L^p(0, infinity)$ 半范数控制；当 $f$ 几乎处处可测时，后者等于 $integral f^p dif mu$ 的 $p$ 次根。又若 $0 < p < infinity$、$0 < q_1 <= q_2 <= infinity$，则
$ norm(f)_(L^(p,q_2)) <= (q_1/p)^(1/q_1 - 1/q_2) norm(f)_(L^(p,q_1)), $
特别地 $L^(p,q_1)(mu) subset.eq L^(p,q_2)(mu)$，而对角情形 $q = p$ 恰好回到 $L^p(mu)$ 范数。]

Young 函数是 $[0, infinity) -> [0, infinity]$ 上的凸函数 $Phi$，满足 $Phi(0) = 0$、左连续、强制，且不在正数处恒为 $0$ 或 $infinity$。其 Legendre–Fenchel 余函数 $Phi^*(s) = op("sup")_(t >= 0) (t s - Phi(t))$ 仍是 Young 函数，并有 Young 不等式 $t s <= Phi(t) + Phi^*(s)$。幂函数 $t^p$（$1 <= p < infinity$）、$op("exp") t - 1$ 与在 $[0,1]$ 上为 $0$、在 $(1, infinity)$ 上取 $infinity$ 的障碍函数都是例子。给定 $Phi$，定义模 $rho_Phi(f) = integral Phi(norm(f(x))) dif mu$ 与 Luxemburg 半范数 $norm(f)_(L^Phi) = op("inf") lr(\{ c > 0 : rho_Phi(f/c) <= 1 \})$；几乎处处强可测且此半范数有限的函数构成 Orlicz 空间 $L^Phi(mu)$。实值情形下，$Phi$ 为偶的凸函数，在原点以外严格为正，且满足 $Phi(t)/t -> 0$（$t -> 0^+$）与 $Phi(t)/t -> infinity$，这就是 $N$-函数；由密度 $phi$ 生成的 $Phi(t) = integral_0^abs(t) s phi(s) dif s$ 是其典型来源。

#theorem[Orlicz–Hölder 不等式与 $Delta_2$ 准则][对任意测度空间与 Young 函数 $Phi$，
$ integral norm(f(x)) norm(g(x)) dif mu <= 2 norm(f)_(L^Phi) norm(g)_(L^(Phi^*)). $
若 $Phi$ 满足整体 $Delta_2$ 条件 $Phi(2t) <= K Phi(t)$，则 $f in L^Phi(mu)$ 当且仅当 $rho_Phi(f) < infinity$；在有限测度空间上，渐近 $Delta_2$ 条件保证 Luxemburg 半范数对集合的绝对连续性以及尾部截断的范数收敛。取 $Phi(t) = t^p$ 时 Luxemburg 半范数恰为 $L^p$ 范数，取障碍函数时恰为本质上确界。]

对 $1 < p < infinity$，带符号幂映射 $s mapsto abs(s)^(p-2) s$ 是 $s mapsto abs(s)^p / p$ 的导数，严格单调，且与共轭指数 $q$ 的对应映射互为逆映射；它逐点提升为 $L^p(mu) -> L^q(mu)$ 的算子，并给出幂泛函的梯度。

#theorem[$L^p$ 幂泛函的 Fréchet 可微性][设 $1 < p < infinity$。泛函 $u mapsto norm(u)^p / p$ 在整个 $L^p(mu)$ 上（含 $u = 0$）严格 Fréchet 可微，其导数为
$ h mapsto integral abs(f(x))^(p-2) f(x) h(x) dif mu, $
算子范数等于 $norm(f)^(p-1)$。于是范数 $u mapsto norm(u)$ 在原点之外严格可微，$u mapsto norm(u - q_0)$ 在 $u != q_0$ 处严格可微。]

#proof[导数的连续性来自带符号幂映射的模估计：当 $1 < p <= 2$ 时它整体 $(p-1)$-Hölder 连续，当 $2 <= p$ 时在有界集上 Lipschitz；余项估计即给出严格可微性。端点 $p = 1$ 不可放宽，因为 $abs(s)$ 在 $0$ 处不可微。约束 $integral K(x) u(x) dif mu = c$ 下的范数极值点则满足 $K$ 与 $abs(u)^(p-2) u$ 之间的 Euler–Lagrange 型关系。]

一维的两点极化把函数在关于 $b$ 对称的两点上的值重新分配，使较大值落在选定半直线上。它保持可测性、等测性、各 $L^p$ 范数与 Lipschitz 常数，不增大 $L^1$ 距离，并使非负函数乘积的积分不减；沿适当的轴序列反复极化，在 $L^1$ 中收敛到对称递减重排，而对称递减重排本身是所有极化的不动点。由此得到重排不等式。

#theorem[Riesz 重排不等式][设 $E$ 为有限维实内积空间，$f, g, h : E -> [0, infinity]$ 非负且几乎处处可测。把三者分别换成各自的对称递减重排后，
$ integral_E integral_E f(x) g(x - y) h(y) dif y dif x $
不会减小。对可测集 $A, B, C$，结论是把它们换成同测度的中心球；若核严格径向递减，则等号成立当且仅当这些集合是相差平移的中心球。]

#proof[先用层蛋糕公式化为集合情形，再对单位向量作 Steiner 对称化；每次对称化不减小三重积分，迭代后逼近中心球。]

其余方向可概括如下。混合范数空间先对第一变量取 $L^q$ 半范数、再对第二变量取 $L^r$ 半范数；当 $q = r$ 时它与乘积测度上的 $L^q$ 重合，并满足各向异性 Hölder 不等式，Orlicz 情形有相应的迭代 Luxemburg 范数比较。反向 Hölder 不等式断言：若 $0 < p < 1$ 且 $1/p + 1/q = 1$，则 $norm(f)_p norm(g)_q <= integral f g dif mu$。在任意可测空间上，若可测随机向量序列的范数下极限有限，则可抽出可测的严格递增随机指标子列使其有界。下解析函数在 s-有限测度下几乎处处可测，其下确界投影仍为下解析函数。
