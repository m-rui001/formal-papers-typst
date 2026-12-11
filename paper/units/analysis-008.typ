== 逼近宽度、Chebyshev 函数系与正算子

设 $E$ 为赋范空间，$S subset E$。$S$ 被子空间 $V$ 逼近的最坏误差为 $op("sup")_(x in S) op("inf")_(v in V) norm(x - v)$；对它关于有限维逼近工具取下确界，便得到刻画 $S$ 内在复杂度的各种宽度。

#definition[逼近宽度][设 $n in bb(N)$。$S$ 的 Kolmogorov $n$-宽度是
$ d_n(S) = op("inf")_(op("dim") V <= n) op("sup")_(x in S) op("inf")_(v in V) norm(x - v) $，
下确界取遍 $E$ 中维数不超过 $n$ 的子空间。把子空间换成余维数不超过 $n$ 的闭子空间 $M$ 并取 $op("sup")_(x in S inter M) norm(x)$，得到 Gelfand 宽度 $d^n(S)$；换成秩不超过 $n$ 的连续线性算子 $P$ 并取 $op("sup")_(x in S) norm(x - P x)$，得到线性宽度 $lambda_n(S)$；换成 $n$ 个连续线性泛函的公共核，纤维直径的上确界给出线性余宽度 $lambda^n(S)$。]

这些宽度关于集合的包含单调、关于数乘齐次，并在线性等距嵌入下保持不变。在实或复赋范空间中，对有界、凸且关于原点对称的 $S$ 有 $lambda^n(S) = 2 d^n(S)$，且恒有 $d_n(S) <= lambda_n(S)$。若先允许把 $S$ 等距嵌入任意赋范空间再取线性宽度，则得绝对线性宽度 $Lambda_n(S)$。

#theorem[Ismagilov 对偶][设 $S$ 为赋范空间中的有界、平衡、实凸集，则 $Lambda_n(S) = d^n(S)$。]

#proof[将泛函延拓到 $ell_infinity(B_(E^*))$，在其中作有限余维的最佳逼近，再与 Gelfand 宽度的核刻画比较。]

把线性子空间换成连续编码与解码映射的复合，得到流形宽度、稳定流形宽度与解码宽度；在有界集上，流形宽度不超过稳定流形宽度，后者又不超过 Kolmogorov 宽度。平面抛物弧 $lr(\{ (t, t^2) | t in [-1, 1] \})$ 的流形 $1$-宽度为零，而其 Kolmogorov $1$-宽度等于 $1$，可见非线性逼近确实强于线性逼近。与之相关，线性信息复杂度给出自适应线性信息算法的最小预算，它等于使第 $n$ 个逼近数不超过给定误差的最小 $n$。

凸包中的元素可以用少量元素的平均来逼近，这是神经网络逼近定理的核心。设 $H$ 为实内积空间，$G subset H$，且对所有 $g in G$ 有 $norm(g) <= b$。

#theorem[Maurey–Jones–Barron 定理][若 $f$ 属于 $G$ 的凸包，则对任意正整数 $N$，存在 $g_1, dots, g_N in G$ 使
$ norm(f - frac(1, N) sum_(i=1)^N g_i)^2 <= frac(b^2 - norm(f)^2, N) $。
若 $f$ 只属于 $G$ 的凸包的闭包，则对任意 $epsilon > 0$，右端可加上 $epsilon$。]

#proof[反复选取使当前误差下降最多的原子，并利用 $norm(g) <= b$ 控制误差平方的下降量。]

宽度为 $N$ 的浅层 ReLU 脊网络是形如 $x |-> c_0 + sum_(i=1)^N c_i op("relu")(lr(chevron.l w_i, x chevron.r) + b_i)$ 的函数。由上述定理可知，这类网络在任意紧集上一致稠密。一维情形有显式构造：把 $[a, b]$ 等分为 $N$ 段，$L$-Lipschitz 函数的分段线性 ReLU 插值误差不超过 $L (b - a) / (2 N)$，常数 $1/2$ 最优。逐坐标作用的 $1$-Lipschitz 激活不增大欧氏范数，因而多层感知机的全局 Lipschitz 常数不超过各层权重矩阵谱范数之积。

零点个数的控制是最佳逼近唯一性的来源。设 $u_1, dots, u_n$ 为区间 $(a, b)$ 上的光滑函数，其各阶顺序 Wronskian 行列式在 $(a, b)$ 上处处非零。

#theorem[Karlin–Studden 零点定理][任何非零线性组合 $sum_(i=1)^n c_i u_i$ 在 $(a, b)$ 中的零点个数（按重数计）严格小于 $n$；等价地，$u_1, dots, u_n$ 构成完全 Chebyshev 系。]

这一条件在 Pólya 的商导数约化下保持不变，并与离散 Wronskian 行列式在严格递增节点上非零等价；指数函数组 $x |-> e^(mu_j x)$（$mu_j$ 严格递增）与单项式组都是完全 Chebyshev 系。有限维 Haar 子空间恰对应最佳一致逼近的唯一性；反之，Mairhuber–Curtis 障碍表明平面三叉与圆周上不存在正偶数维的 Haar 子空间，而圆周上次数不超过 $N$ 的实三角多项式构成 $2 N + 1$ 维 Haar 子空间。

正算子给出一族具体的逼近过程。设 $B_m$ 为 $[0, 1]$ 上的 Bernstein 算子，$omega_2^sigma(f; delta)$ 为带权 $sigma(x) = sqrt(x (1 - x))$ 的 Ditzian–Totik 二阶光滑模。

#theorem[Păltănea 估计][对任意 $m >= 1$ 与 $x in [0, 1]$，有
$ abs(B_m f(x) - f(x)) <= frac(3, 2) omega_2(f; sigma(x) / sqrt(m)) $；
一致地有 $norm(B_m f - f)_(C([0, 1])) <= 2 omega_2^sigma(f; 1 / sqrt(m))$。]

更一般地，Korovkin 定理说明正线性算子列的收敛性只需在检验函数 $1$、$t$、$t^2$ 上验证，而正性不可省去；Voronovskaya 定理给出 Bernstein 算子的二阶渐近。迭代布尔和 $B_(m, ell) = I - (I - B_m)^ell$ 在 Ditzian–Totik 加权 Sobolev 空间 $W_r([0, 1])$ 上以 $m^(- r / 2)$ 的速度收敛（$1 <= r <= 2 ell$），超过 $2 ell$ 阶则出现饱和。

代数多项式逼近以 Legendre 基为自然工具，$sqrt(2 m + 1) P_m(2 x - 1)$ 构成 $L^2(0, 1)$ 的标准正交基，其 $n$ 项投影是次数小于 $n$ 的多项式中的最佳 $L^2$ 逼近。代数 Jackson 定理给出 $C^k([0, 1])$ 的 $n^(- k)$ 阶逼近，分数阶 $C^s$ 情形与 Legendre 投影的 $L^2$ 速率同样成立；在 $[-1, 1]$ 上，$L$-Lipschitz 函数可用次数不超过 $m$ 的多项式以 $16 L / m$ 的误差一致逼近。

#corollary[Müntz–Szász 定理][设 $(lambda_k)$ 为两两不同的正指数。$op("span") lr(\{ t^(lambda_k) \})$ 在 $L^2([0, 1])$ 中稠密当且仅当 $sum_k 1 / lambda_k = infinity$；在 $C([0, 1])$ 中添入常数函数 $1$ 后的一致稠密性也由同一条件刻画。]

最后，叠加表示给出另一种降维方式：对每个维数 $d$，存在 $2 d + 1$ 族连续单调内函数，使 $[0, 1]^d$ 上每个连续函数可写成 $sum_(i=1)^(2 d + 1) phi_i (sum_(q=1)^d psi_(i, q)(x_q))$，而单个外函数项在 $d >= 2$ 时不足以表示全部连续函数。
