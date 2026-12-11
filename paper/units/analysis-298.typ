== 正交多项式的结构理论

设 $mu$ 为 $bb(R)$ 上的 Borel 测度。若每个单项式 $x mapsto x^n$ 都关于 $mu$ 可积，则称 $mu$ 具有有限矩。此时每个实多项式都属于 $L^2(mu)$，任意两个多项式的乘积可积，并且
$ chevron.l f, g chevron.r_mu = integral f(x) g(x) dif mu $
给出多项式空间上的内积；乘以固定多项式的运算关于它自伴。区间 $[-1, 1]$ 上的 Chebyshev 测度具有有限矩，而 $bb(R)$ 上的 Lebesgue 测度没有。

#definition[标准正交系与再生核][设 $P_0, P_1, dots$ 为实多项式序列。若每个 $P_n$ 属于 $L^2(mu)$ 且 $chevron.l P_m, P_n chevron.r_mu = delta_(m n)$，则称它为关于 $mu$ 的标准正交多项式系。对 $N >= 1$ 定义 Christoffel–Darboux 核与归一化测度
$ K_N(x, y) = sum_(k=0)^(N-1) P_k(x) P_k(y), quad dif nu_N = frac(K_N(x, x), N) dif mu. $
]

标准正交系在 $bb(R)$ 上线性无关，而次数两两不同的非零多项式族在任何无零因子的环上也线性无关。核 $K_N$ 具有再生性质：对 $k < N$ 有 $integral K_N(x, t) P_k(t) dif mu(t) = P_k(x)$，对 $k >= N$ 则积分为零。$nu_N$ 是概率测度，并且不改变 $mu$ 的支集。

#lemma[带状递推][设 $Q$ 为实多项式，$L$ 为非负整数。若对每个 $n$，$Q P_n$ 属于 $P_0, dots, P_(n+L)$ 的线性张成，则存在系数 $u(n, j)$ 使
$ Q P_n = sum_(j=-L)^L u(n, j) P_(n+j), $
其中负指标处的 $P_(n+j)$ 取零；这些系数唯一，且 $u(n, j) = u(n+j, -j) = chevron.l Q P_n, P_(n+j) chevron.r_mu$。]
#proof[乘以 $Q$ 关于内积对称，故矩阵元关于指标对称；把 $Q P_n$ 按前缀空间分解即得结论，唯一性由标准正交性给出。]

特别地，若 $P_n$ 的次数为 $n + d$，而 $Q$ 的次数不超过 $L$ 并保持每个前缀空间，则上述对称带状递推自动成立。与此平行，一阶 Darboux 算子 $A(f) = b f' - g f$ 的复合是二阶 Sturm–Liouville 算子 $cal(L) f = p f'' + q f' + r f$。若权函数 $W$ 满足 Pearson 方程 $(p W)' = q W$，则有 Lagrange–Green 恒等式
$ (p W (u' v - u v'))' = W (cal(L)(u) v - u cal(L)(v)). $
因此当带权 Wronskian 在区间两端消失时，对应不同特征值的特征函数在 $(a, b)$ 上关于 $W$ 正交。

#definition[圆周上的首一正交多项式][设 $mu$ 为单位圆周上的有限 Borel 测度，赋予 $bb(C)[X]$ 半双线性内积 $chevron.l f, g chevron.r_mu = integral f(z) overline(g(z)) dif mu$。当 $mu$ 的支集无限时，矩 Gram 矩阵 $G_n(i, j) = chevron.l X^j, X^i chevron.r_mu$ 正定可逆。令 $Phi_n = X^n - sum_(i<n) c_i X^i$，其中 $c$ 是方程组 $G_n c = b$ 的解；再定义 $n$ 阶反转 $p^{*,n} = sum_(k=0)^n overline(p_(n-k)) X^k$、$Phi_n^* = (Phi_n)^{*,n}$ 以及 Verblunsky 参数 $alpha_n = Phi_n(0)$。]

#theorem[Szegő 递推与零点定位][设 $mu$ 为单位圆周上支集无限的有限测度，$Phi_n$ 为其首一正交多项式。则
$ Phi_(n+1) = X Phi_n + alpha_(n+1) Phi_n^*, quad chevron.l Phi_(n+1), Phi_(n+1) chevron.r_mu = (1 - norm(alpha_(n+1))^2) chevron.l Phi_n, Phi_n chevron.r_mu, $
且 $norm(alpha_(n+1)) < 1$。此外 $Phi_n$ 的零点全部落在开单位圆盘内，而 $Phi_n^*$ 在闭单位圆盘上无零点。]
#proof[反转把正交条件对偶化，代入首一投影恒等式即得两个递推，范数递推给出参数的严格压缩性。逐次应用恒等式 $abs(Phi_(n+1)^*(z))^2 - abs(Phi_(n+1)(z))^2 = (1 - norm(alpha_(n+1))^2)(abs(Phi_n^*(z))^2 - norm(z)^2 abs(Phi_n(z))^2)$ 并在闭圆盘上估计，即得零点定位。]

#theorem[Verblunsky 定理][设 $(a_n)_(n in bb(N))$ 为开单位圆盘内的复数序列。由 $Phi_0 = 1$ 与 $Phi_(n+1) = X Phi_n - overline(a_n) Phi_n^*$ 生成的 Szegő 多项式列，恰为某个支集无限的圆周概率测度的首一正交多项式列，且该测度唯一；反之，支集无限的圆周概率测度由其 Verblunsky 参数唯一决定。]
#proof[取密度为 $rho_N^2 / abs(Phi_N^*(z))^2$ 的 Bernstein–Szegő 逼近测度，其矩随 $N$ 增大而稳定，极限由 Herglotz 构造给出；唯一性来自矩对测度的决定性。全零参数对应 Haar 测度。]

在实直线一侧，设 $x_k$ 为无限单射节点集，$w_k > 0$ 且各阶绝对矩可和。泛函 $p mapsto sum_k w_k p(x_k)$ 严格正定，故其 Hankel 矩阵的各阶顺序主子式为正；正交多项式于是完全分裂、根皆为单实根并与节点交错，节点有界时根落在其凸包内部。Markov 单调性定理进一步断言：若两个严格正权 $w_1, w_2$ 的比值 $w_2 / w_1$ 沿节点严格单调，则两组正交多项式的对应零点之间有严格的单调比较，其方向由比值的单调方向决定。

零点还具有静电解释。对首一节点多项式 $f = product_k (X - x_k)$，在每个单根处有
$ frac(f''(x_j), 2 f'(x_j)) = sum_(k != j) frac(1, x_j - x_k). $
因此 Jacobi 多项式的零点恰好是能量
$ -sum_(i<j) log abs(x_i - x_j) - p sum_i log abs(1 - x_i) - q sum_i log abs(1 + x_i) $
在严格递增构型空间上的极小点，其中 $p, q > 0$ 时该能量严格凸；Hermite 零点则由平衡条件 $sum_(k != j) frac(1, x_j - x_k) = x_j$ 刻画。

各族都落入上述框架并带有各自的精细恒等式。Meixner 多项式关于负二项权离散正交，并满足三项递推与生成函数；Meixner–Pollaczek 多项式关于权 $e^((2 phi - pi) x) abs(Gamma(lambda + i x))^2$ 连续正交，其根在 $lambda > 0$ 时全为实单根。Romanovski 多项式满足 $(1 + X^2) R'' + (2 beta X + alpha) R' - n(n + 2 beta - 1) R = 0$，且只对有限多个次数关于权 $(1 + x^2)^(beta-1) e^(alpha arctan x)$ 正交。经典 Hermite、Laguerre、Jacobi 的首一归一化满足结构关系与三项递推，para-Jacobi 多项式则由两个 Jacobi 基表示并满足导数的参数移位。二元 Hermite 多项式满足热方程 $partial_y H_n = partial_(x x) H_n$ 与抛物齐次性 $H_n(c x, c^2 y) = c^n H_n(x, y)$，高斯矩由
$ integral xi^n e^(-alpha (xi - x)^2) dif xi = sqrt(frac(pi, alpha)) H_n(x, frac(1, 4 alpha)) $
给出。多重正交方面，I 型与 II 型在次数界相容时双正交，而矩的满秩条件刻画正规性。

#corollary[Legendre 再生导数核][设 $P_m$ 为经典 Legendre 多项式，$K_l = sum_(m=0)^l (2m+1) P_m'(0) P_m$。则对任意次数不超过 $l$ 的实多项式 $Q$，
$ frac(1, 2) integral_(-1)^1 Q(r) K_l(r) dif r = Q'(0). $
]
#proof[按 Legendre 基展开 $Q$，由正交性只需验证单项式情形，而奇次数 Legendre 多项式在原点的导数有显式闭式。]

Legendre 乘积的线性化系数由三重积分给出，Fejér 型部分和 $sum_(k=0)^n P_k(x)$ 在 $[-1, 1]$ 上非负；圆周上 Szegő 类的相对熵在开圆盘内非负，并沿非切向几乎处处趋于零。
