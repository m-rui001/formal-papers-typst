== 齐次群与双曲调和函数

本节分两部分：实内积空间单位球上的 Möbius 变换与双曲 Laplace 算子，以及齐次群上的伸缩结构、拟范数与卷积。

#definition[单位球的 Möbius 对合][
设 $E$ 为实内积空间，$B$ 为开单位球。对 $a, x in E$ 令
$ [a, x]^2 = 1 - 2 lr(chevron.l a, x chevron.r) + norm(a)^2 norm(x)^2 . $
当 $a in B$ 时，映射
$ phi_a(x) = [a, x]^{-2} lr((1 - 2 lr(chevron.l a, x chevron.r) + norm(x)^2) a - (1 - norm(a)^2) x) $
称为单位球的 Ahlfors–Stoll 变换。
]

平方括号关于 $a, x$ 对称，并可写成平方和 $[a, x]^2 = (1 - norm(a)^2)(1 - norm(x)^2) + norm(x - a)^2$；因此当 $a in B$、$x$ 属于闭单位球时它严格为正。

#lemma[Möbius 变换的基本性质][
设 $a in B$，$x, y$ 属于闭单位球。则 $phi_a$ 是对合，且
$ norm(phi_a(x) - phi_a(y))^2 = frac((1 - norm(a)^2)^2 norm(x - y)^2, [a, x]^2 [a, y]^2) , quad 1 - norm(phi_a(x))^2 = frac((1 - norm(a)^2)(1 - norm(x)^2), [a, x]^2) . $
进一步，$phi_a$ 的导数把内积按 $lr((frac(1 - norm(a)^2, [a, x]^2)))^2$ 伸缩，故 $phi_a$ 保角，并把 $B$ 与单位球面分别映为自身。两个这样的变换之积等于一个变换与一个线性等距的复合。
]

#proof[前两个等式由定义直接展开得到；对合性与保角性由它们推出，复合律则由保角性与球面的对称性得到。]

#theorem[双曲 Laplace 算子及其不变性][
设 $E$ 为 $n$ 维实内积空间，$F$ 为实赋范空间，$u : E -> F$ 在 $x$ 处二阶连续可微。定义
$ Delta_h u(x) = (1 - norm(x)^2)^2 Delta u(x) + 2 (n - 2)(1 - norm(x)^2) D u(x)(x) . $
若 $u$ 在 $B$ 上二阶连续可微且处处满足 $Delta_h u = 0$，则称 $u$ 在 $B$ 上双曲调和。对 $a, x in B$ 有
$ Delta_h u(a) = Delta(u compose phi_a)(0) , $
并且把 $u$ 换成 $x arrow.r.bar u(phi_a(x))$ 之后，$Delta_h$ 在 $x$ 处的值等于 $Delta_h u(phi_a(x))$。因此双曲调和性在 Möbius 变换与线性等距下保持。当 $n = 2$ 时一阶项消失，双曲调和与经典调和重合。
]

#proof[在原点处展开二阶导数，利用 $phi_a$ 在原点的导数为 $-(1 - norm(a)^2)$ 的倍数以及保角伸缩公式，即得原点的等式；一般情形再复合一个变换化归到原点。]

#definition[双曲 Poisson 核与 Poisson 积分][
在 $n$ 维欧氏空间中，对 $x in B$ 与单位球面 $S$ 上的点 $zeta$ 令
$ P_h(x, zeta) = lr((frac(1 - norm(x)^2, norm(x - zeta)^2)))^(n-1) . $
对球面上关于归一化球面测度 $sigma$ 可积的函数 $f$，定义
$ P_h[f](x) = integral_S P_h(x, zeta) f(zeta) dif sigma(zeta) . $
]

#theorem[Poisson 表示与 Dirichlet 问题][
设 $n >= 2$。对每个 $zeta in S$，函数 $x arrow.r.bar P_h(x, zeta)$ 在 $B$ 上双曲调和，核的总质量为一，且对 $a, x in B$ 成立
$ P_h(phi_a(x), phi_a(zeta)) P_h(a, zeta) = P_h(x, zeta) . $
对连续的 $f$，$P_h[f]$ 在闭球上连续、在 $B$ 上双曲调和并以 $f$ 为边值；反之，闭球上连续且在 $B$ 上双曲调和的函数必为其自身边值的 Poisson 积分。
]

#proof[调和性由核的 Möbius 变换公式与 $Delta_h$ 的 Möbius 不变性推出；边值收敛来自核的质量归一化以及球面测度在边界变换下的 Radon–Nikodym 公式，唯一性则是同心子球上弱极值原理的推论。]

#proposition[梯度估计][
若 $abs(f) <= M$ 几乎处处，则对每个 $x in B$ 有
$ norm(nabla P_h[f](x)) <= frac(2 (n - 1) M, 1 - norm(x)^2) . $
]

#proof[把 $P_h[f]$ 拉回到原点并使用原点处的梯度公式 $nabla P_h[f](0) = 2 (n - 1) integral_S f(zeta) zeta dif sigma(zeta)$，再对边界函数取 $L^infinity$ 界。]

#definition[齐次群与齐次拟范数][
设 $G$ 为局部紧拓扑群，并经坐标同胚与 $bb(R)^n$ 认同。若存在正权 $d_1, dots, d_n$，使伸缩 $delta_r(x)_i = r^(d_i) x_i$（$r > 0$）为群自同构，则称 $G$ 为齐次群，数 $Q = sum_(i=1)^n d_i$ 称为齐次维数。连续函数 $N : G -> [0, infinity)$ 若满足 $N(x^{-1}) = N(x)$、$N(delta_r x) = r N(x)$ 且仅在单位元处取零，则称为齐次拟范数。群乘法在坐标下光滑时，称 $G$ 为光滑齐次群。
]

#theorem[拟球体积与极坐标分解][
设 $mu$ 为 $G$ 上双不变的 Haar 测度，$B_N(x, r) = lr(\{ y in G | N(x^{-1} y) < r \})$。则任意两个齐次拟范数彼此双向等价，闭拟球紧，且
$ mu(B_N(x, r)) = r^Q mu(B_N(1, 1)) , quad mu(B_N(x, 2 r)) = 2^Q mu(B_N(x, r)) . $
存在单位拟球面 $frak(S)_N$ 上的有限测度 $sigma_N$，使对每个非负可测函数 $f$ 有
$ integral_G f(x) dif mu(x) = integral_0^infinity r^(Q-1) integral_(frak(S)_N) f(delta_r omega) dif sigma_N(omega) dif r , $
并且每个拟球面都是零测集。
]

#proof[体积公式是伸缩下 Haar 测度按 $r^Q$ 缩放与拟范数齐次性的直接推论；极坐标公式则由映射 $(r, omega) arrow.r.bar delta_r omega$ 是去掉单位元的群与 $(0, infinity) times frak(S)_N$ 之间的同胚得到。]

#proposition[卷积与 Rockland 谱演算][
对 $G$ 上有限复 Borel 测度 $tau$，左卷积 $tau * f$ 是 $L^p(G)$（$1 <= p <= infinity$）上的有界算子；$L^1$ 核的卷积满足结合律，其 $L^2$ 伴随由核 $K^*(x) = overline(K(x^{-1}))$ 给出。设 $cal(R)$ 是光滑齐次群上齐次次数 $nu > 0$ 的正 Rockland 算子，$Phi_j$ 为二进核 $Phi_j(x) = 2^(-j Q) Phi(delta_(2^(-j)) x)$。则二进部分和在 $L^2(G)$ 中收敛到原函数，并且在分数次幂界之下，二进平滑卷积算子具有随二进尺度按 $2^(-a abs(k))$ 衰减的 $L^2$ 范数估计。
]

欧氏空间取全部权为 $1$ 是光滑齐次群，其齐次维数等于维数；实 Heisenberg 群取权 $(1, 1, 2)$，齐次维数为 $4$，其 Korányi 范数与标准拟范数双向等价。
