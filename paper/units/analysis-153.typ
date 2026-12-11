== 极大算子、Calderón–Zygmund 理论与傅里叶级数的收敛

设 $V$ 为非平凡的有限维实内积空间，$n$ 为其维数，$H$、$G$ 为 Hilbert 空间，函数空间均关于 Lebesgue 测度。记 $op("BMO")$ 为有界平均振动函数空间，其半范数是 $b$ 在各球上的平均值与 $b$ 的平均之差的平均积分的上确界。

#definition[标准 Calderón–Zygmund 核][
设 $K : V times V -> "Hom"(H, G)$。若存在常数 $C_0, C >= 0$ 与 $delta > 0$，使得当 $x != y$ 时
$ norm(K(x, y)) <= C_0 norm(x - y)^(-n) $，
且当 $2 norm(y - y') <= norm(x - y)$ 时
$ norm(K(x, y) - K(x, y')) <= C norm(y - y')^delta norm(x - y)^(-n - delta) $，
则称 $K$ 为标准 Calderón–Zygmund 核。
]

有界线性算子 $T : L^2(V; H) -> L^2(V; G)$ 称为 Calderón–Zygmund 算子，如果它与一个标准核相结合：凡是支集含于紧集内的 $f$，在紧集之外几乎处处成立 $T f(x) = integral K(x, y) f(y) dif y$，并且伴随算子也有同样的表示。

#theorem[非加权 Calderón–Zygmund 理论][
每个 Calderón–Zygmund 算子都是弱 $(1, 1)$ 型的；对每个 $1 < p < infinity$ 它是强 $(p, p)$ 型的，并唯一地延拓为 $L^p(V; H) -> L^p(V; G)$ 上的有界算子；此外 $T$ 把 $L^2 inter L^infinity$ 送入 $op("BMO")$，且 $norm(T f)_(op("BMO")) <= C norm(f)_infinity$。
]

#proof[对 $f$ 作 Calderón–Zygmund 分解，好部由 $L^2$ 有界性控制，坏部用核的尺寸与光滑性估计并作大小分解；$op("BMO")$ 的结论由对偶得到。]

权的理论以 Muckenhoupt 的 $A_2$ 条件为中心，记 $[w]_(A_2)$ 为权 $w$ 的特征量。二进结构来自 $3^n$ 个平移的二进立方体网格：边长小于 $2^k / 3$ 的闭盒必含于某个网格中第 $k$ 层的某个立方体，而每个立方体的五倍扩张又含于某一网格中第 $k + 4$ 层的立方体。对这些网格可以定义稀疏族与相应的稀疏平均算子。

#lemma[稀疏算子的 $A_2$ 估计][
设 $cal(S)$ 是某个平移二进网格中的可数稀疏族，$w$ 为二进 $A_2$ 权，其特征量不超过 $K_w$。则稀疏平均算子 $cal(A)_(cal(S))$ 满足
$ norm(cal(A)_(cal(S)) h)_(L^2(w)) <= C sqrt(K_w) norm(h)_(L^2(w)) $，
其中 $C$ 只依赖于稀疏常数。
]

#theorem[Hytönen 的尖锐 $A_2$ 定理][
对每个 Calderón–Zygmund 算子 $T$ 与每个 $A_2$ 权 $w$，有
$ norm(T f)_(L^2(w)) <= C [w]_(A_2) norm(f)_(L^2(w)) $。
]

#proof[在 $L^2$ 上把 $T$ 的截断用大极大截断算子逐点控制，由此得到稀疏分解；结合上一引理并在 $3^n$ 个网格上取平均，即得线性于 $[w]_(A_2)$ 的估计。]

由 Rubio de Francia 的外推定理，上述 $A_2$ 估计推出 $1 < p < infinity$ 时关于 $[w]_(A_p)$ 的加权估计。同一外推机制还给出 $L^p(ell^r)$（$1 < p, r < infinity$）上 Hardy–Littlewood 极大算子的 Fefferman–Stein 向量值不等式，中心与非中心两种算子都成立。

#theorem[David–Journé 的 $T(1)$ 定理][
设 $T$ 是从检验函数空间到分布空间的连续线性算子，在对角线之外与一个标准 Calderón–Zygmund 核相结合。若 $T(1)$ 与 $T^t(1)$ 都属于 $op("BMO")$，且 $T$ 满足弱有界性，则 $T$ 唯一地延拓为 $L^2(V; bb(C))$ 上的有界算子，并且该延拓是 Calderón–Zygmund 算子。
]

#proof[先对核作光滑截断以获得 $L^2$ 有界的逼近算子，再利用弱有界性与 $T(1)$、$T^t(1)$ 的 $op("BMO")$ 条件作抵消估计，最后取极限。]

周期情形中，设 $T > 0$，记 $S_N f$ 为 $f$ 在周期为 $T$ 的圆周上的对称傅里叶部分和，并令 $cal(C) f(x) = op("sup")_N abs(S_N f(x))$。

#theorem[Carleson–Hunt 定理][
对每个 $1 < p < infinity$，存在只依赖于 $p$ 的常数 $C$，使得对所有 $f in L^p$ 有 $norm(cal(C) f)_p <= C norm(f)_p$，从而 $S_N f$ 几乎处处收敛于 $f$。实直线上的对称截断逆傅里叶积分满足同样的 $L^2$ 极大不等式，其截断积分几乎处处收敛于 $L^2$ 意义下的逆傅里叶变换。
]

#proof[把部分和写成带截断核的算子，对水平集作停止时间分解，用 $L^2$ 正交性与核的光滑性估计各层的贡献；实直线情形经单位频率与角频率之间的变量代换归结为同一估计。]

端点不能改进：圆周上 Dirichlet 核的 $L^1$ 范数发散，故部分和在 $L^1$ 上不一致有界，存在 $L^1$ 函数其部分和几乎处处发散，也存在连续函数其极大算子在某点取无穷。周期 Riesz 投影与共轭函数算子在 $1 < p < infinity$ 时有界，因而傅里叶部分和在 $L^p$ 中依范数收敛。在多维环面上，Kolmogorov–Seliverstov–Plessner 极大不等式与 Kaczmarz–Kojima 定理表明：若 $f in L^2$ 的傅里叶系数满足 $sum_k abs(hat(f)(k))^2 product_(j) log(abs(k_j) + 2) < infinity$，则矩形部分和按 Pringsheim 意义几乎处处收敛。对以 $4$ 为底的 lacunary 余弦和 $S_N(t) = sum_(k=1)^N c_k cos(2 pi 4^k t)$，成立精确的 $L^2$ 恒等式、$L^4$ 上界与 $L^1$ 下界；无权情形还有 $norm(S_N)_(op("BMO")) <= 12 sqrt(N)$。

其余方向的结果如下。热半群：Schwartz 函数的热扩张满足热方程，并且对 $1 <= p <= infinity$ 是 $L^p$ 压缩；沿 Rademacher 游走离散化的反向热扩张构成鞅，其 $L^r$ 极限回到原函数，相应配对收敛到迭代方向 Riesz 变换的 $L^2$ 配对，而离散步的 Burkholder 型估计来自正则化 Burkholder 势的二阶 Taylor 估计。原子 Hardy 空间：由 $(1, q)$ 原子生成的 $cal(H)^1_(upright("at"))$ 嵌入 $L^1$、满足消失积分条件，并在与 $op("BMO")$ 的配对下构成对偶。Carleson 测度：若 $nu(T(c, r)) <= C mu(B(c, r))$ 对一切帐篷成立，则非切向极大函数的 $L^p$ 嵌入成立，常数只依赖倍增常数与张角。平面 Kakeya：$1 times delta$ 管满足 Córdoba 的 $L^2$ 极大不等式。此外还有卷积的消失于无穷、Poisson 核的 $L^p$ 逼近恒等式、离散群的 Zak 变换与 Plancherel 等距、积分正定函数与连续正定函数的局部对应、平坦与锥面的解耦不等式，以及由半群作用与 delta 序列族构造的 Boehmian 空间及其两种收敛。
