== Vilenkin 群上的调和分析、弱铺砌与加权矩估计

设 $m = (m_k)_(k in bb(N))$ 为满足 $m_k >= 2$ 的整数序列，称之为 Vilenkin 序列；其值域有界时记 $m_* = sup_k m_k$。令 $M_0 = 1$、$M_(k+1) = m_k M_k$，并把 $n in bb(N)$ 写成广义 $m$-进展开 $n = sum_(j >= 0) n_j M_j$，其中 $n_j$ 是 $floor(n / M_j)$ 除以 $m_j$ 的余数。

#definition[Vilenkin 群、柱集与特征][
群 $G_m = product_(k in bb(N)) bb(Z) / m_k bb(Z)$ 赋逐坐标加法与乘积拓扑，各坐标上的归一化计数测度之无穷乘积记为 $mu_m$。对 $x in G_m$ 与 $n in bb(N)$，令
$ I_n(x) = lr(\{ y in G_m | forall j < n, y_j = x_j \}) , quad I_n = I_n(0) . $
广义 Rademacher 函数为 $r_k(x) = exp(2 pi upright("i") x_k / m_k)$，Vilenkin 特征为 $psi_n(x) = product_(k < n) r_k(x)^(n_k)$，Dirichlet 核为 $D_n = sum_(k < n) psi_k$。对 $f in L^1(G_m, mu_m)$，记
$ hat(f)(k) = integral_(G_m) f(x) overline(psi_k(x)) dif mu_m(x) , quad S_n f = sum_(k < n) hat(f)(k) psi_k . $
]

柱集构成 $G_m$ 的零维拓扑基，并具有超度量性质：任意两个柱集或者相互包含，或者不交。又 $n < M_N$ 时 $psi_n$ 在每个 $I_N(z)$ 上为常数。

#theorem[柱集测度、Dirichlet 核与 Fourier 展开][
对任意 $x in G_m$ 与 $n in bb(N)$ 有 $mu_m(I_n(x)) = M_n^(-1)$，且
$ G_m without I_N = union.sq.big_(s < N) (I_s without I_(s+1)) . $
Dirichlet 核满足 $D_(M_n) = M_n bold(1)_(I_n)$，故 $S_n f = f * D_n$，并且
$ S_(M_n) f(x) = M_n integral_(I_n(x)) f(t) dif mu_m(t) , $
即 $S_(M_n) f$ 是关于由全体 $I_n(z)$ 生成的 $sigma$-代数的条件期望。特征系 $(psi_n)_(n in bb(N))$ 是 $L^2(G_m, mu_m)$ 的完备标准正交基，而每个连续幺模加法特征恰为某个 $psi_n$。特别地，
$ sum_(k=0)^infinity abs(hat(f)(k))^2 = integral_(G_m) abs(f(x))^2 dif mu_m(x) , quad f in L^2(G_m, mu_m) , $
且 $f in L^1(G_m, mu_m)$ 时 $hat(f)(n) -> 0$；若 $g$ 连续，则 $S_(M_N) g$ 一致收敛于 $g$。
]

#proof[柱集的测度由乘积测度的定义给出，壳层分解即柱集的嵌套性；恒等式 $D_(M_n) = M_n bold(1)_(I_n)$ 由有限群上特征的正交性推出，条件平均公式与卷积表示随即得出。完备性、Parseval 恒等式与 Fourier 系数的消失性则由标准的逼近论证得到。]

若 $x in I_ell without I_(ell+1)$，则 $abs(D_n(x)) <= sum_(j <= ell) n_j M_j$；当 $m$ 有界且 $n <= M_N$ 时，
$ integral_(G_m) abs(D_n(x)) dif mu_m(x) <= 1 + m_* N , $
即 Dirichlet 核的 $L^1$ 范数仅按对数阶增长。

适应于上述 $sigma$-代数滤子的可积函数列 $f = (f^((n)))$ 称为 Vilenkin 鞅，若 $n <= k$ 时 $E_n f^((k)) = f^((n))$。令 $f^* = sup_n abs(f^((n)))$，并对 $0 < p < infinity$ 定义 $norm(f)_(H_p(G_m)) = norm(f^*)_(L^p(G_m, mu_m))$。零均值简单 $p$-原子是支集含于某个 $I_N(z)$、在 $I_N(z)$ 上积分为零且 $norm(a)_(L^infinity) <= M_N^(1/p)$ 的 Borel 函数；简单 $p$-原子还包括模不超过 $1$ 的常数函数。

#theorem[Hardy 空间的原子分解][
设 $m$ 有界，$0 < p <= 1$。Vilenkin 鞅 $f$ 属于 $H_p(G_m)$，当且仅当存在简单 $p$-原子族 $(a_j)$ 与系数 $(lambda_j) in ell^p$，使
$ f^((n)) = sum_j lambda_j a_j^((n)) $
对每个 $n$ 一致收敛；此时 $norm(f)_(H_p)$ 与原子范数 $inf (sum_j abs(lambda_j)^p)^(1/p)$ 等价。若 $f^((0)) = 0$，则可只取零均值原子。
]

#proof[对极大函数的水平集 $lr(\{ x | f^*(x) > 2^j \})$ 取可预测的父区间停时并停住鞅，再把停止后的各层增量分解为支集含于父区间的原子；反向估计来自对每个原子的一致界 $norm(S_(M_n) a)_(L^infinity) <= M_n^(1/p)$。]

常值鞅 $1$ 不能由零均值原子的级数表示，故常数原子是必要的。作为推论，若次线性算子在简单原子上有 $L^infinity$ 界，且在原子支集之外有一致的 $L^p$ 界，则它从 $H_p(G_m)$ 到 $L^p(G_m, mu_m)$ 有界。

设 $G$ 为有限阿贝尔群，实值卷积为 $(f * g)(x) = sum_(y in G) f(x - y) g(y)$。有限子集 $A subset G$ 称为铺砌集，若存在 $B subset G$ 使每个 $g in G$ 唯一地写成 $a + b$；称为谱集，若存在基数等于 $abs(A)$ 的特征族两两正交。称 $A$ 弱 pd-铺砌 $G$，若存在 $h : G -> bb(R)$，使 $h >= 0$、$h(0) = 1$、$bold(1)_A * h = 1_G$，且 $hat(h)$ 处处取实非负值。若 $G$ 的每个弱 pd-铺砌集都是铺砌集，则称 $G$ 是 pd-平坦的。

在 $G = (bb(Z) / p bb(Z))^d$ 上，由 $t$ 与 $x$ 的点积给出的特征实现自对偶。对子空间 $W$ 有 $hat(bold(1)_W) = abs(W) bold(1)_(W^perp)$、$abs(W) abs(W^perp) = p^d$ 与 $(W^perp)^perp = W$。在指数为素数 $p$ 的有限阿贝尔群上，$hat(bold(1)_A)(gamma) = 0$ 蕴含 $p divides abs(A)$，且零点集在非零伸缩下不变。

#theorem[Ferguson–Sothanaphan 谱非铺砌集][
对任意奇素数 $p$ 与非平方元 $beta in bb(Z) / p bb(Z)$，集合
$ A = lr(\{ (0, x, 0, x^2) | x in bb(Z) / p bb(Z) \}) union lr(\{ (1, 0, y, beta y^2) | y in bb(Z) / p bb(Z) \}) $
是 $(bb(Z) / p bb(Z))^4$ 中的谱集，却不是铺砌集，因为 $2p divides.not p^4$。特别地，对每个奇素数 $p$，群 $(bb(Z) / p bb(Z))^4$ 不是 pd-平坦的。
]

正交性由取两条二次曲线参数化的频率集得到，其特征和的模平方的 Fourier 变换借助 $beta$ 为非平方元化简。

最后设 $E$ 为有限维实内积空间，$F$ 为复赋范空间。对 $gamma in bb(R)$，$L^(1,gamma)(E, F)$ 是使 $x |-> (1 + norm(x)^gamma) norm(f(x))$ 可积的函数空间，范数为 $norm(f)_(1,gamma) = integral_E (1 + norm(x)^gamma) norm(f(x)) dif x$。角频率 Fourier 变换定义为 $cal(F)_("ang") f(xi) = integral_E exp(- upright("i") lr(chevron.l x, xi chevron.r)) f(x) dif x$；它在 $L^1 inter L^2$ 上满足 Plancherel 恒等式，并延拓为 $L^2$ 上的算子。

#theorem[Fourier 变换的矩余项估计][
设 $gamma in [0, 1]$，$f in L^(1,gamma)(E, F)$，则对一切 $xi in E$ 有
$ norm(cal(F)_("ang") f(xi) - integral_E f(x) dif x) <= 2 norm(xi)^gamma norm(f)_(1,gamma) , $
且 $gamma = 1$ 时常数 $2$ 可改进为 $1$。若 $f$ 为实值且 $1 <= gamma <= 2$，记 $P = integral_E f$、$P_1 = integral_E f(x) x dif x$，则减去一阶矩项 $P - upright("i") lr(chevron.l xi, P_1 chevron.r)$ 后的余项由 $norm(xi)^2 norm(f)_(1,gamma)$ 的常数倍控制；$gamma = 2$ 时常数可取 $1/2$。
]

#proof[将 $exp(- upright("i") t) - 1$ 按 $abs(t)^gamma$ 估计并逐点积分；二阶情形先减去线性项，再对二阶余项作同样估计。]

若 $f$ 的总质量与各坐标一阶矩皆为零，则余项为 $norm(xi)^2$ 的常数倍。Gaussian 函数 $exp(- norm(x)^2)$ 属于所有 $L^(1,gamma)$（$gamma >= 0$）；而临界函数 $(1 + norm(x)^2)^(-n/2) (log(2 + norm(x)^2))^(-1)$ 在 $n >= 4$ 时属于 $L^2$ 却不属于 $L^1$，说明矩条件不可随意减弱。相应地，对 $0 <= p < 5$ 与 $t >= e$，振荡积分 $integral_0^infinity e^(-r^2) sin^2(t r^2) r^(-p) dif r$ 有仅依赖于 $p$ 的正下界；当 $p = 1$ 时
$ integral_0^infinity e^(-r^2) sin^2(t r^2) r^(-1) dif r >= (e^(-1) / 8) log t . $
