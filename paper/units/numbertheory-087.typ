== 模形式、theta 级数与模单位

设 $bb(H)$ 为上半平面，$q = e^(2 pi i tau)$。权 12 的 1 级尖点形式判别式
$ Delta(tau) = q product_(m=1)^infinity (1 - q^m)^24 = sum_(n=1)^infinity tau(n) q^n $
的系数定义 Ramanujan 函数 $tau$，其前几项为 $tau(1) = 1$、$tau(2) = -24$、$tau(3) = 252$。

#theorem[判别式的算术性质][$tau$ 是乘性函数：若 $op("gcd")(m, n) = 1$，则 $tau(m n) = tau(m) tau(n)$；对素数 $p$ 与 $r in bb(N)$ 有
$ tau(p^(r+2)) = tau(p) tau(p^(r+1)) - p^11 tau(p^r) $。
1 级 Hecke 算子 $T_n$ 作用于 $Delta$ 相当于乘以 $tau(n)$，并且权 12 的 1 级尖点形式等于 $Delta$ 当且仅当其首个 $q$ 系数等于 1。]

#proof[把 $Delta$ 的 $q$ 展开代入 Hecke 算子的定义并比较系数，即得乘性与素数幂递推；末一断言由权 12 尖点形式空间的一维性给出。]

#definition[Lehmer 猜想][对每个整数 $n >= 1$，$tau(n) != 0$。]

由乘性与递推，该猜想等价于对每个素数 $p$ 与每个指数 $r$ 有 $tau(p^r) != 0$；特别地，若 $tau(p) != 0$，则所有 $tau(p^r)$ 皆非零。由于 $tau(0) = 0$，下界 $n >= 1$ 不可去掉。

记 $p(n)$ 为分拆数，$E(X) = sum_(k in bb(Z)) (-1)^k X^(k(3k-1)/2)$ 为欧拉五边形级数。恒等式 $Delta(X) = X E(X)^24$ 把判别式与分拆生成函数联系起来，而权 2、4、6 的 Eisenstein 级数的整系数 $q$ 展开满足 Ramanujan 的微分恒等式。

#theorem[Ramanujan 分拆同余][对一切 $n in bb(N)$，有 $5 divides p(5 n + 4)$，$7 divides p(7 n + 5)$，$11 divides p(11 n + 6)$。]

#proof[将上述微分恒等式模相应素数约化，所得关系迫使分拆生成函数在 $(5,4)$、$(7,5)$、$(11,6)$ 剖分下的分量恒为零。]

设 $Gamma$ 为 $"SL"_2(bb(Z))$ 的子群。权 $k$、深度至多 $p$ 的拟模形式，是指其权 $k$ 的 slash 变换可写成联络 1-上链 $Lambda_gamma(tau) = (2 pi i)^(-1) gamma_(1 0) / (gamma_(1 0) tau + gamma_(1 1))$ 的次数不超过 $p$ 的多项式，且各系数分量全纯并在尖点处有界的函数；深度 0 的情形正是经典模形式。Serre 导数保持深度并把权提高 2。

#theorem[Kaneko–Zagier 分解][设 $Gamma$ 为有限指数子群，则分解
$ product_(j=0)^p M_(k - 2 j)(Gamma) tilde.eq tilde(M)_k^(<= p)(Gamma) $
是典范的线性同构；特别地 $dim_(bb(C)) tilde(M)_k^(<= p)(Gamma) = sum_(j=0)^p dim_(bb(C)) M_(k - 2 j)(Gamma)$。此外 $E_2$ 是权 2、深度 1 的拟模形式而不属于深度 0，且 $E_2, E_4, E_6$ 代数无关。]

#proof[分解由分量映射的线性无关性得到，后者依赖二元多项式在有限指数子群上的 Zariski 稠密性；$E_2$ 的非模性由其 slash 变换的联络项不为零推出。]

对正定实矩阵 $S$ 与 $u in bb(C)^d$，多变量矩阵 theta 级数
$ Theta_S(u; tau) = sum_(n in bb(Z)^d) exp(pi i n^T S n tau + 2 pi i u^T n) $
绝对收敛，关于 $u$ 整纯，并对整向量平移不变。格上的多变量 Jacobi theta 函数是 $S$ 取偶正定整 Gram 矩阵的特例，并带有 Böcherer–Kohnen slash 作用与 Bringmann–Raum–Richter 升权算子。

#theorem[矩阵 theta 反演][对任意维数 $d$ 与正定实矩阵 $S$，$Theta_S(u / tau; -1 / tau)$ 等于因子 $(-i tau)^(d/2) exp(pi i u^t S^(-1) u / tau)$ 与对偶矩阵 $S^(-1)$ 在 $S^(-1) u$ 处的 theta 级数之积。]

#proof[对高斯型函数作 Poisson 求和并配方；正定性保证级数与积分的绝对收敛。]

Maass 升算子 $R_(tau, k) = 2 i partial_tau + k / v$ 与降算子 $L_tau = -2 i v^2 partial_(bar(tau))$ 满足 $Delta_k = - R_(tau, k-2) L_tau$ 及相应的换位关系，并在 $"GL"_2^+(bb(R))$ 的 slash 作用下等变。借助影子算子与权 $k$ 双曲 Laplace 算子可以定义调和弱 Maass 形式，其全纯部分即 mock 模形式；Zwegers 的非全纯补全 $R(u; tau)$ 与 Mordell 积分
$ h(u; tau) = integral_(bb(R)) exp(pi i x^2 tau - 2 pi x u) / op("cosh")(pi x) dif x $
由 $S$ 变换公式相联系，而 $h$ 由它的两个拟周期函数方程与整函数的 Liouville 唯一性刻画。

设 $X_H$ 为子群 $H$ 的紧化模曲线。模单位是 $X_H$ 上在上半平面内既无零点也无极点的亚纯函数单位，其主除子给出到零次尖点除子的嵌入，核恰为非零常数；解析上，模单位就是在 $bb(H)$ 上全纯无零点、$H$ 不变且在每个尖点至多指数增长的函数。

#theorem[Kubert–Lang 定理][设 $N >= 1$ 与 6 互素，且 $N = 1$ 或 $N$ 为素数幂。则 $X(N)$ 上的模单位恰为非零常数与 Siegel 函数 $g_a$（$a in (bb(Z) / N bb(Z))^2 without lr(\{ 0 \})$）之积，其指数向量满足 Kubert–Lang 的四条二次与线性同余条件。]

#proof[正向由 Siegel 函数在尖点处的阶公式及同余条件给出 $Gamma(N)$ 不变性；反向把模单位的除子与 Siegel 函数乘积的除子逐尖点比较。条件与 6 互素是本质的：$N = 2$ 时同余条件已不足以保证不变性。]

最后，模曲线上的下降理论说明：算术行列式 1 子群在 $"PSL"_2(bb(R))$ 中的投影是余有限 Fuchsian 群，其紧化商紧致；同权模形式之比下降为模曲线上的亚纯函数，其阶由上半平面内的消失阶与稳定子阶算出。权 2 挠 Eisenstein 级数有显式全纯原函数，其周期给出 1-上链；奇 Jacobi theta 函数的对数导数与 Weierstrass $zeta$ 函数相联系，并给出 Legendre 拟周期关系。Iseki 的三变量对数级数满足 $Lambda_3(alpha, beta, w) = Lambda_3(1 - beta, alpha, w^(-1)) + g_0(alpha, beta, w)$。可复制函数的 Grunsky 系数对称并满足 Norton 递推，Norton 猜想断言整系数可复制 $q$ 级数只能是模虚构或亏格零的主模函数；而在 $bb(Q)$ 上，权 2 Hilbert 尖形式与 $Gamma_0(N)$ 上的经典权 2 尖形式线性同构，由此得到椭圆曲线的 Hilbert 模性。
