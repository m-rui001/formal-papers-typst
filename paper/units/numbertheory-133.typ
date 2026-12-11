== 同余单尖点群的散射行列式与超 Kloosterman 和的界

设 $Gamma <= "GL"_2(bb(R))$ 为离散子群。若 $infinity$ 的稳定化子含有抛物元，则称 $infinity$ 为 $Gamma$ 的尖点；若 $Gamma$ 在其全体尖点上传递，则称 $Gamma$ 为单尖点群。群 $Gamma$ 中下行为 $(c, d)$（$0 <= d < c$）的元素个数记作 $cal(A)_Gamma(c)$，称为底行重数，由此得到底行 Dirichlet 级数
$ H_Gamma(s) = sum_(c > 0) cal(A)_Gamma(c) c^(-2 s) . $
对 $cal(S)cal(L)$ 本身有 $cal(A)_(cal(S)cal(L))(n) = phi(n)$。

#definition[单位宽余有限单尖点群][
称 $Gamma$ 为单位宽的余有限单尖点 Fuchsian 群，若 $Gamma$ 离散，其行列式为 $1$ 的射影像在 $"PSL"_2(bb(R))$ 中余有限，$infinity$ 是其唯一尖点，且尖点宽度为 $1$。
]

若 $Gamma$ 的亏格为 $g$、尖点数为 $k$、椭圆锥点阶为 $m_1, dots, m_ell$，则 Gauss–Bonnet 公式给出双曲面积 $2 pi (2 g - 2 + k + sum_i (1 - 1/m_i))$；单尖点情形即 $2 pi (2 g - 1 + sum_i (1 - 1/m_i))$，并要求 $m_i >= 2$ 且面积为正。相应的 Selberg 几何—抛物迹核由面积项与各椭圆锥点项组成，它在实极点 $2 s in bb(Z) without {1}$ 之外处处连续，其沿矩形 $lr([1/2, A] times [-T, T])$（$1 < A < 3/2$）边界的围道积分是 $T$ 的连续函数。给定单调递增趋于无穷的离散 Laplace 特征值序列 $lambda_0 = 0 < lambda_1$，记小特征值个数 $n(lambda) = op("card") lr(\{ k in bb(N) | lambda_k < 1/4 \})$，重数 $m_(1/4)(lambda) = op("card") lr(\{ k in bb(N) | lambda_k = 1/4 \})$，以及尖点谱计数 $cal(N)(lambda, T) = op("card") lr(\{ k in bb(N) | lambda_k > 1/4, sqrt(lambda_k - 1/4) <= T \})$。对亚纯函数 $phi$，用 $Q_A(phi, T)$ 与 $Q(phi, T)$ 记带状区域与上半平面中的零点个数，用 $d_"real"(phi, A)$ 记区间 $(1/2, A) without {1}$ 上的实除子。Eisenstein 散射行列式是指这样的亚纯函数：处处具有有限阶，在 $Re(s) > 1$ 上全纯且不为零，在 $s = 1$ 有单极点，在 $Re(s) > 1/2$ 的非实点全纯。

现固定 $N >= 1$，设 $Gamma_0(N) <= Gamma <= cal(N)_N$，其中 $cal(N)_N$ 是 $Gamma_0(N)$ 在 $"GL"_2(bb(R))$ 中的正规化子里行列式为 $1$ 的部分。

#proposition[同余单尖点群的结构][
若 $Gamma$ 是位于 $Gamma_0(N)$ 与其正规化子之间的余有限单尖点群，则 $N = h^2 Q$，其中 $h divides 24$，$Q$ 无平方因子。此外 $Gamma$ 的底行重数与 $cal(N)_N$ 的底行重数相同，并由无平方因子除子参数给出双射；尖点稳定化子满足 $"Stab"_Gamma(infinity) <= Gamma_0(N)$，尖点标号与射影指数之比确定 $Gamma$ 的单尖点双曲符号。
]

#theorem[同余散射行列式][
设 $N = h^2 Q$，$h divides 24$，$Q$ 无平方因子，令
$ H_(h, Q)(s) = h^s product_(p divides Q) (p^s + 1) dot Xi(2 s) / (s (2 s - 1)) , $
其中 $Xi$ 是 zeta 函数的整完备化。则 $phi_(h, Q)(s) = H_(h, Q)(1 - s) / H_(h, Q)(s)$ 是层 $N$ 的余有限单尖点同余群的 Eisenstein 散射行列式；它满足 $phi_(h, Q)(z) phi_(h, Q)(1 - z) = 1$，其实散射除子恒为零，并且在 $Re(s) > 1$ 上等于带 Gamma 权重的底行 Dirichlet 级数。
]
#proof[显式乘积由 $Xi$ 的函数方程与底行 Dirichlet 级数的 Euler 乘积逐项比较得到；零点与极点由一般矩形辐角原理在边界上正则且无零点的半矩形上计数，函数方程与除子的结论随之而来。]

为处理迹公式中的正则化，需要 Barnes 双伽马函数。局部可和的整函数无穷乘积仍是整函数，其零点由各因子的零点刻画，对数导数可逐项求导，亚纯阶在尾部因子非零处等于某个有限前缀的阶。以 Weierstrass 因子
$ E_k(z) = (1 + z/(k+1))^(k+1) exp(-z + z^2 / (2(k+1))) $
作无穷乘积并乘上指数型因子，即得 Barnes 双伽马函数 $G(u)$。

#lemma[Barnes 双伽马函数][
有分解 $G(u) = u dot G_0(u)$，其中 $G_0$ 在 $Re(u) > -1$ 上整且无零点；$G$ 的零点恰为 $0, -1, -2, dots$；并且
$ G'(u)/G(u) + G'(1 + u)/G(1 + u) = log(2 pi) + 1 - 2 u + (2 u - 1) psi(u) .
$]

最后考虑有限域上的超 Kloosterman 和。设 $E$ 为有限域，$psi$ 为其非平凡复加性特征，$a in E^times$，定义
$ "Kl"_n(psi; a) = sum_(u_1 dots u_n = 1) psi(a (u_1 + dots + u_n)) , $
其中求和遍历 $(E^times)^n$；加权形式在 $a$ 为单位时等同于适当参数的超 Kloosterman 和。

#theorem[Deligne 界][
对任意有限域 $E$、非平凡复加性特征 $psi$、$n >= 1$ 与 $a in E^times$，有 $norm("Kl"_n(psi; a)) <= n |E|^((n - 1)/2)$。若 $M_n(E, psi)$ 是该范数关于 $a$ 的最大值，则当 $|E| >= 3$ 时还有 $sqrt(3)/2 |E|^((n - 1)/2) < M_n(E, psi) <= n |E|^((n - 1)/2)$。素数模数与无平方因子合数模数 $q$ 另有相应形式，后者的界为 $n^(omega(q)) q^((n - 1)/2)$。
]
#proof[维数 $1$ 时和式只有一项；维数 $2$ 归结为 Weil 界；一般情形由 $p$ 进 Dwork 上同调、Borel–Dwork 有理性与张量积的微分纯性推出。]

这些假设是尖锐的：平凡特征、维数 $0$ 或退化参数 $a = 0$ 都给出反例。中国剩余定理给出互素模数下的扭曲乘法性，沿迹映射提升特征则把界搬到有限扩张上，而不完全模逆和的 Pólya–Vinogradov 型界是同一原理的另一种应用。
