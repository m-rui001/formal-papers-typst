== 康托尔二进群、凝聚方程与紧阿贝尔群上的投影

设 $G = product_(n in bb(N)) bb(Z)/2bb(Z)$ 为二进序列构成的紧群，加法为逐坐标模 $2$。在 $G$ 上取平移不变的 Pontryagin–Fine 度量
$ d(x,y) = sum_(i=0)^infinity 2^(-i-1) abs(x_i - y_i) , $
并以 $lambda$ 记归一化 Haar 概率测度。

#definition[二进滤链与陪集][
对 $n in bb(N)$，令 $G_n = lr(\{ x in G | x_i = 0 "对所有" i < n \})$，并记 $K_n(x) = x + G_n$。则 $G_n$ 是开闭子群，$G/G_n tilde.eq (bb(Z)/2bb(Z))^n$，且 $lambda(K_n(x)) = 2^(-n)$。集合 $G_(n-1) without G_n$ 称为第 $n$ 层二进壳。
]

度量与滤链彼此相容：若 $d(x,y) < 2^(-n)$，则 $y in K_n(x)$；反之 $y in K_n(x)$ 蕴含 $d(x,y) <= 2^(-n)$，且 $K_n(x)$ 的直径恰为 $2^(-n)$。每个非零元恰属于唯一一层二进壳。由此可得 $G$ 的一维 Hausdorff 测度不超过 $1$，而其 Hausdorff 维数等于 $1$。

以 $k_i$ 记 $k$ 的第 $i$ 个二进数字，Walsh 特征 $w_k(x) = (-1)^(sum_i k_i x_i)$ 给出 $G$ 的全部连续特征，并在 $L^2(lambda)$ 中标准正交；前 $2^n$ 个特征之和在 $G_n$ 上恒为 $2^n$，在其余处为 $0$。记 Dirichlet 核 $D_n = sum_(k<n) w_k$，Fejér 核 $K_n = n^(-1) sum_(k=1)^n D_k$。

#theorem[Fejér 核的非负性与最佳 $L^1$ 界][
对每个 $m$，二进阶 Fejér 核 $K_(2^m)$ 逐点非负且 $L^1(lambda)$ 范数为 $1$。对任意 $n >= 1$ 有
$ norm(K_n)_(L^1(lambda)) <= 17/15 , quad sup_(n>=1) norm(K_n)_(L^1(lambda)) = 17/15 . $
]
#proof[用 $D_(2^n)$ 的二进分裂恒等式把 $K_(2^n)$ 展开为 Rademacher 函数的乘积，再按壳层上的符号分裂逐层估计。]

若函数列 $(F_n)$ 满足每个 $F_n$ 在第 $n$ 层陪集上为常数，且 $F_n(x)$ 等于 $F_(n+1)$ 在 $K_n(x)$ 上的平均，则称其为二进鞅。令 $F^* = sup_n abs(F_n)$，以 $norm(F)_(H_p)^p = integral abs(F^*)^p dif lambda$ 定义二进 Hardy 空间 $H_p(G)$，$0 < p <= 1$。支撑在某个陪集上、平均为零且 $norm(a)_infinity <= 2^(-M/p)$ 的函数称为二进 $p$-原子。

#theorem[二进原子分解][
每个 $F in H_p(G)$，$0 < p <= 1$，可写成 $F_n = sum_(k=0)^infinity c_k S_(2^n)(a_k)$，其中 $a_k$ 为二进 $p$-原子，$S_(2^n)$ 为第 $2^n$ 阶 Walsh 部分和，并且
$ sum_(k=0)^infinity abs(c_k)^p <= (2 dot 9^p/(1-2^(-p))) norm(F)_(H_p)^p . $
反之，$ell^p$-可和的原子级数仍给出 $H_p(G)$ 中的二进鞅。
]
#proof[在极大函数超过阈值的陪集处停止鞅，把所得停止鞅按层级合并为原子，再估计停止集的测度。]

转向 $(0,infinity)$ 上的连续 Smoluchowski 凝聚方程。称核 $K(v,w)$ 容许，若它可测、非负、对称，满足幂增长 $K(v,w) <= kappa(1+v^gamma+w^gamma)$（$gamma >= 0$）以及半区间次单调性：$w <= v/2$ 时 $K(v-w,w) <= kappa K(v,w)$。常数核、加法核 $v^gamma+w^gamma$、沉降核 $(v^beta+w^beta) abs(v^(gamma-beta)-w^(gamma-beta))$ 及其雨核特例均容许。相应的凝聚算子为
$ Q(K,f)(v) = 1/2 integral_0^v K(v-w,w) f(v-w) f(w) dif w - f(v) integral_0^infinity K(v,w) f(w) dif w . $

#theorem[尾通量恒等式与渐近质量守恒][
设 $K$ 为增长指数 $gamma$ 的容许核，$f$ 可测且 $abs(f(v)) <= A(1+v)^(-q)$，其中 $q > 2$ 且 $q > 1+gamma$。则对每个 $M > 0$，
$ integral_0^M v Q(K,f)(v) dif v = - integral_0^M integral_(M-w)^infinity w K(w,u) f(w) f(u) dif u dif w , $
且右端随 $M -> infinity$ 趋于 $0$，因而截断一阶矩在极限下守恒。
]
#proof[在增益项中令 $v = w+u$ 并交换积分次序，被截断的恰是穿过 $M$ 的凝聚通量；再用幂增长界与 $(1+v)^(-q)$ 的衰减控制包络积分。]

#theorem[Rudin 平均定理][
设紧拓扑群 $G$ 强连续地作用于 Banach 空间 $Y$，并保持闭子空间 $X$。若 $Q: Y -> X$ 是到 $X$ 的连续线性投影，则其 Haar 平均
$ P y = integral_G pi(a) Q pi(a)^(-1) y dif mu(a) $
仍为到 $X$ 的投影，且与作用交换。若作用由等距算子给出，则 $norm(P) <= norm(Q)$；此时若等变投影唯一，它在所有到 $X$ 的投影中范数最小。
]
#proof[轨道连续性给出算子范数的一致界，使被积函数可积；Haar 测度的平移不变性给出等变性，而在 $X$ 上 $pi(a)^(-1) pi(a) = 1$，故 $P$ 在 $X$ 上为恒等。]

由此，有限维子空间在 $C(K,bb(C))$ 中的相对投影常数与绝对投影常数相等。

#theorem[Lebesgue 常数与投影常数][
设 $L_m = integral_(bb(T)) abs(sum_(k=-m)^m z^k) dif mu(z)$ 为圆周上的对称 Lebesgue 常数。则对每个 $m >= 1$，
$ (4/pi^2) log(m+1) < L_m <= 3 + (4/pi^2) log(m+1) , $
故 $lim_(m->infinity) L_m / log(m+1) = 4/pi^2$。对各向异性盒 $product_j lr(\{ -m_j, dots, m_j \}) subset bb(Z)^n$，相应三角多项式子空间的投影常数等于 $product_(j=1)^n L_(m_j)$。此外
$ lambda_(bb(C))(ell_1^n(bb(C))) = integral_0^infinity (1 - J_0(t)^n)/t^2 dif t , quad lim_(n->infinity) lambda_(bb(C))(ell_1^n(bb(C)))/sqrt(n) = sqrt(pi)/2 . $
]
#proof[前两条分别由正弦商积分表示与乘积测度的 Fubini 定理得到；最后一条将投影常数写成 Bessel 函数 $J_0$ 的积分，并用 $J_0(s/sqrt(n))^n -> exp(-s^2/4)$ 求渐近。]

对欧氏格点球，当 $n >= 2$ 时相应投影常数的阶为 $m^((n-1)/2)$。同样的方法给出 Sidon 常数的估计：若有限特征集 $Lambda$ 中每个特征至多有 $N$ 种方式写成 $Lambda$ 中两个特征之积，则 $lambda_(bb(C))(C_Lambda(G)) >= sqrt(abs(Lambda)/N)$；特别地对乘法 Sidon 集有
$ sqrt(abs(Lambda)^2/(2abs(Lambda)-1)) <= lambda_(bb(C))(C_Lambda(G)) <= sqrt(abs(Lambda)) . $
圆周上的解析单项式谱 $lr(\{1,dots,d\})$ 满足 $sqrt(d)/sqrt(2) <= "Sid" <= sqrt(d)$；在多维环面上，超收缩的 Bohnenblust–Hille 型估计给出
$ 500^(-m) ((n+m)/m)^((m-1)/2) <= "Sid"(Lambda_1(m,n)) <= (32 e)^m ((n+m)/m)^((m-1)/2) . $
