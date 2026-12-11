== 度量测度空间与微局部分析

设 $X$ 为伪度量空间，$mu$ 为其上的测度。称 $mu$ 在有界集上有限，若每个有界集 $S$ 都满足 $mu(S) < infinity$；称 $mu$ 在开集上为正，若每个非空开集具有正测度。称 $mu$ 具有指数 $delta$ 的环状衰减，若存在 $K >= 1$，使对一切 $x in X$、$r > 0$ 与 $0 < epsilon < 1$，
$ mu(B(x, r) without B(x, (1 - epsilon) r)) <= K epsilon^delta mu(B(x, r)) $
成立；把 $delta$ 换成更小的指数时该性质保持。一维 Lebesgue 测度满足 $1$-环状衰减，而两个 Dirac 测度之和不具有任何 $delta > 0$ 的环状衰减。

#definition[倍测度与 Ahlfors 正则性][
称 $mu$ 为常数 $C$ 的全局倍测度，若对一切 $x in X$ 与 $r > 0$ 有 $mu(overline(B)(x, 2 r)) <= C mu(overline(B)(x, r))$。称 $mu$ 为 $Q$-Ahlfors 正则的，若存在常数 $0 < C_1 <= C_2$，使得当 $r$ 小于全空间的直径时，
$ C_1 r^Q <= mu(overline(B)(x, r)) <= C_2 r^Q . $
]

#theorem[体积比较与维数界][
若 $mu$ 是常数 $C$ 的全局倍测度，则闭球与开球的体积可以互相控制，且对 $0 < r <= R$ 与任意 $x, y in X$，
$ mu(overline(B)(y, R)) <= C ((R + d(x, y)) / r)^s mu(overline(B)(x, r)), $
其中 $s$ 满足 $C <= 2^s$。于是全空间的 Assouad 维数不超过 $"log" C / "log" 2$，Hausdorff 维数也不超过它。若 $mu$ 是 Ahlfors $Q$-正则的，则全空间的 Hausdorff 维数与 Assouad 维数同时等于 $Q$，并且 $mu$ 与 $Q$ 维 Hausdorff 测度互相控制。
]
#proof[二进迭代给出任意尺度上的体积比较，再由球的包含关系得到跨中心与跨尺度的估计；维数界由倍测度所蕴含的 Assouad 齐次性推出。]

在 $kappa$-拟度量空间上，Aoki–Rolewicz 幂次度量化把拟度量换成与之等价的度量，并保持加倍性。在加倍度量测度空间上，中心与非中心的 Hardy–Littlewood 极大函数可以逐点比较，并满足弱型 $(1, 1)$ 估计与强型 $(p, p)$ 估计（$1 < p <= infinity$）。若 $mu$ 还在有界集上有限、在开集上为正并具有某个 $delta > 0$ 的环状衰减，则中心极大算子把有界连续函数映为有界连续函数，而且是 $1$-Lipschitz 的。

曲线族的 $p$-模由容许密度的 $L^p$ 积分的下确界定义，它对曲线族的包含单调，并对可数并次可加。Fuglede 的刻画断言，$p$-模为零当且仅当存在一个 $L^p$ 可积密度，其沿族中每条曲线的线积分都不小于 $1$。由此定义 $p$-弱上梯度；局部 Lipschitz 函数的下降斜率是弱上梯度，且这一性质在几乎处处相等下不变。

#definition[Hajłasz 梯度与 Hajłasz–Sobolev 空间][
设 $u : X -> E$，$g : X -> [0, infinity]$。若存在零测集 $N$，使对一切 $x, y in X without N$ 有
$ norm(u(x) - u(y)) <= d(x, y) (g(x) + g(y)), $
则称 $g$ 为 $u$ 的 Hajłasz 上梯度。称 $u$ 属于 $M^(1, p)$，若 $u in L^p(mu)$ 且存在几乎处处可测的 Hajłasz 上梯度 $g in L^p(mu)$；其齐次半范数是所有这类 $g$ 的 $L^p$ 范数的下确界。该空间对加法、数乘、绝对值与有界乘积封闭。
]

#theorem[Poincaré 型估计与 Riesz 势的 Sobolev 嵌入][
若 $(X, d, mu)$ 支持 $(q, p)$-Poincaré 不等式且 $mu$ 全局加倍，则在开球 Lebesgue 点处成立 Hajłasz–Koskela 极大振荡估计；当 $p$ 大于 Poincaré 指数时，$M^(1, p)$ 连续地嵌入到 Hölder 连续函数空间，在临界指数处嵌入到有界平均振荡空间。若 $mu$ 是 Ahlfors $Q$-正则的，$0 < alpha < Q$，$1 < p$，$alpha p < Q$ 且 $1 / q = 1 / p - alpha / Q$，则度量 Riesz 势满足
$ norm(I_(Q, alpha) f)_(L^q) <= C norm(f)_(L^p) . $
]
#proof[点态估计由 Poincaré 不等式与加倍性在二进尺度上迭代得到；Riesz 势的估计先把积分按二进环分解，再用逐点不等式把它与极大函数的几何平均比较。]

现在转向微局部分析。设 $E$ 为有限维实内积空间，$Omega subset E$ 为开集。分布的奇异支集是使它不能局部由光滑函数表示的点的集合，波前集则进一步记录这些点处的方向。$tau$-量子化把相空间符号沿内插弦 $(1 - tau) x + tau y$ 取值，$tau = 0$、$1$ 与 $1/2$ 分别给出左、右量子化与 Weyl 量子化；Weyl 量子化与 Moyal 星积在多项式符号上相容。

#theorem[非平稳相位原理][
设 $phi$ 为实相位，$u$ 为紧支光滑振幅，且在 $op("supp") u$ 上 $norm(nabla phi) != 0$。记 $L_phi$ 为相应向量场的形式转置算子，则对每个自然数 $N$ 与 $omega != 0$，
$ I(phi, u, omega) = omega^(-N) I(phi, L_phi^N u, omega), $
因而 $norm(I(phi, u, omega)) = O(omega^(-N))$；在半经典形式下相应地得到 $O(h^N)$。
]
#proof[沿向量场作 $N$ 次分部积分，每次提出一个 $omega^(-1)$ 的因子。]

#theorem[Hörmander 微局部正则性][
设 $P(x, D)$ 为阶数不超过 $m$ 的线性偏微分算子，其主象征为 $p_m(x, xi)$，特征集为
$ "Char"_m (P, Omega) = lr(\{ (x, xi) in Omega times (E without \{0\}) | p_m(x, xi) = 0 \}) . $
则对任意分布 $T$ 有 $"WF"(T) subset "WF"(P(x, D) T) union "Char"_m (P, Omega)$。特别地，若 $P$ 椭圆，则 $"WF"(P T) = "WF"(T)$ 且 $op("singsupp")(P T) = op("singsupp")(T)$。若光滑映射 $f$ 的法集与 $"WF"(T)$ 不相交，则拉回 $f^* T$ 有定义，且 $"WF"(f^* T) subset f^* "WF"(T)$。
]
#proof[把局部 Fourier 变换沿方向导数展开，分离出主象征的因子，再用参数化的非平稳相位估计控制余项；拉回情形在横截条件下作同样的振荡积分展开。]
