== 局部紧交换群上的调和分析与非阿基米德分数阶演算

设 $G$ 为 Hausdorff 局部紧交换群，$mu$ 为其正则 Haar 测度；全文不假设 $mu$ 为 sigma-有限，也不假设 $G$ 满足第二可数性。记 $hat(G)$ 为 $G$ 的 Pontryagin 对偶，即取值于单位圆群的连续特征所成的拓扑群。对偶配对 $(g, chi) |-> chi(g)$ 关于两个变量联合连续；连续同态诱导对偶上的反向同态，连续同构诱导对偶的连续同构，而求值给出自然同态 $G -> hat(hat(G))$。

#definition[卷积、对合与 Fourier 变换][
对可测函数 $f_1, f_2 : G -> bb(C)$，逐点卷积与对合分别定义为
$ (f_1 * f_2)(x) = integral_G f_1(g) f_2(g^(-1) x) dif mu(g), quad tilde(f)(x) = overline(f(x^(-1))) $.
对 $f in L^1(G, mu)$ 与 $chi in hat(G)$，Fourier 变换取正特征约定
$ hat(f)(chi) = integral_G f(g) chi(g) dif mu(g) $.
]

在交换群上卷积处处可交换；它保持紧支集，紧支集连续函数与连续函数的卷积仍连续，并在紧支集连续函数上满足结合律。Young 不等式给出 $norm(f_1 * f_2)_1 <= norm(f_1)_1 norm(f_2)_1$，两个可积函数的卷积几乎处处有定义且仍可积。两个平方可积函数的卷积是 $C_0(G)$ 中的元素，其自相关 $f * tilde(f)$ 正定，并在单位元处取值 $norm(f)_2^2$；紧支集连续函数之卷积在 $C_0(G)$ 中一致稠密。

#theorem[Weil 商积分公式][
设 $H$ 为 $G$ 的闭子群，$mu_H$ 为 $H$ 上的正则 Haar 测度。则存在 $G / H$ 上唯一的正则测度 $nu$，使得对每个 $f in C_c(G, bb(R))$ 都有
$ integral_(G / H) lr(( integral_H f(x h) dif mu_H(h) )) dif nu(x) = integral_G f(g) dif mu(g) $，
并且 $nu$ 是 $G / H$ 上的 Haar 测度。
]

沿陪集的平均把 $C_c(G)$ 满射到 $C_c(G / H)$，且非负函数可取非负原像；商测度由正线性泛函经 Riesz–Markov–Kakutani 表示定理构造，$mu$ 乘以正常数时 $nu$ 乘以同一常数。该公式可延拓到任意实 Banach 空间 $E$ 上的 $L^1(G, E)$，并给出零测集沿纤维的转移；在 $mu$ 为 sigma-有限时，还得到非负可测函数的 Tonelli 型公式及其可积性判别的逆命题。对偶零化子 $H^perp = lr(\{ chi in hat(G) | chi|_H = 1 \})$ 在 $hat(G)$ 中闭且局部紧，并有典范拓扑群同构 $hat(G / H) -> H^perp$，借此把 $hat(G / H)$ 上的测度拉回到 $H^perp$。

Fourier 变换连续且在无穷远处消失，这是 Riemann–Lebesgue 引理；调制对应平移，平移对应乘以特征，对合对应复共轭，而卷积变为逐点乘积。$C_c(G)$ 的 Fourier 像在 $C_0(hat(G))$ 中一致稠密，这是局部紧情形的 Stone–Weierstrass 定理；$hat(G)$ 中单位元的邻域所定的极集是紧的。

#theorem[Plancherel 定理][
存在 $hat(G)$ 上唯一的正则 Haar 测度 $hat(mu)$，使得对每个 $f in C_c(G, bb(C))$ 都有
$ integral_(hat(G)) abs(hat(f)(chi))^2 dif hat(mu)(chi) = integral_G abs(f(g))^2 dif mu(g) $。
Fourier 变换由此唯一地延拓为酉等价 $L^2(G, mu) -> L^2(hat(G), hat(mu))$，并保持 $L^2$ 内积。
]

#proof[
由 Bochner 表示定理，连续正定函数由对偶上唯一的有限内正则测度表示。对 $f$ 的自相关取其 Bochner 测度 $nu_f$，则 $nu_f = abs(hat(f))^2 hat(mu)$，再由 Riesz–Markov–Kakutani 定理得到 $hat(mu)$。稠密性由 Stone–Weierstrass 定理保证，等距延拓的满性由对偶的对称论证得到，唯一性则由 $C_c(G)$ 上恒等式对 Haar 测度的刻画推出。
]

#theorem[Fourier 反演][
设 $f in L^1(G, mu)$ 且 $hat(f) in L^1(hat(G), hat(mu))$。则 $f$ 几乎处处等于
$ x |-> integral_(hat(G)) hat(f)(chi) chi(x) dif hat(mu)(chi) $；
若 $f$ 还连续，则等式处处成立。特别地，Fourier 变换在 $L^1(G, mu)$ 上是单射。
]

#proof[
先对 $C_c(G)$ 中的卷积 $f * tilde(g)$ 证明反演公式，此时被积函数可积且变换可逐点计算；再由 $C_c(G)$ 在 $L^1$ 中的稠密性取极限，并利用 $L^2$ 上的酉延拓处理几乎处处的情形。
]

现在转向非阿基米德情形。设 $K$ 为非阿基米德局部域，$q$ 为其剩余域的基数。在 $K^n$ 上取上确界范数 $norm(x)_(K^n) = max_i abs(x_i)_K$ 与归一化乘积 Haar 测度 $mu_(K^n)$，闭球 $B_N(K^n) = lr(\{ x in K^n | norm(x)_(K^n) <= q^N \})$ 的体积恰为 $q^(n N)$，球面的体积为 $(1 - q^(-n)) q^(n N)$。对 $alpha > 0$，外幂核在球外可积且
$ integral_(norm(y)_(K^n) > q^N) norm(y)_(K^n)^(-(n + alpha)) dif mu_(K^n)(y) = frac(1 - q^(-n), q^alpha - 1) q^(-N alpha) $；
当 $alpha <= 0$ 时该核不可积。

#definition[Vladimirov-Taibleson 算子][
对 $alpha > 0$，令 $c_(n, alpha) = frac(q^alpha - 1, 1 - q^(-alpha - n))$，并定义
$ (D^(alpha, n) u)(x) = c_(n, alpha) integral_(K^n) frac(u(x) - u(y), norm(x - y)_(K^n)^(n + alpha)) dif mu_(K^n)(y) $.
]

取 $K$ 的秩零光滑酉加法特征 $chi$，它总存在，并在 $K^n$ 上定义 Fourier 变换
$ (cal(F) f)(xi) = integral_(K^n) chi(x dot xi) f(x) dif mu_(K^n)(x) $。

#theorem[乘子表示][
设 $alpha > 0$，$u$ 为 $K^n$ 上的 Bruhat-Schwartz 函数。则 $D^(alpha, n) u$ 局部常值且属于 $L^1(K^n)$，并且
$ cal(F)(D^(alpha, n) u)(xi) = norm(xi)_(K^n)^alpha (cal(F) u)(xi) $.
]

#proof[
关键在于精确求出核积分 $c_(n, alpha) integral_(K^n) (1 - chi(- y dot xi)) norm(y)_(K^n)^(-(n + alpha)) dif mu_(K^n)(y)$，它给出乘子 $norm(xi)_(K^n)^alpha$。局部常值性由核在球外的可积性与球上差核的对称抵消得到。
]

最后，设 $L / K$ 为次数 $n$ 的非分歧扩张，$B$ 为其整数环的一组 $K$-整数基。坐标同构 $Phi_B : K^n -> L$ 是保测的拓扑同构，满足 $abs(Phi_B(x))_L = norm(x)_(K^n)^n$；相应的常数满足 $c^((L))_(1, alpha / n) = c^((K))_(n, alpha)$，因而两个算子互相交织：$D_K^(alpha, n)(u compose Phi_B) = (D_L^(alpha / n, 1) u) compose Phi_B$。
