== 径向 $p$-Laplace 演算、Schwarz 对称化与 Moser–Trudinger 不等式

设 $n >= 1$，$B_R = B(0,R) subset bb(R)^n$。径向函数 $x |-> g(norm(x))$ 在球上可积当且仅当 $r |-> r^(n-1) g(r)$ 在 $(0,R)$ 上可积，因而球与环域上的积分化为带权的一维积分；一般的可积函数按极坐标分解为单位球面上的积分与径向积分的累次积分。这一分解是本节所有径向构造的基础。

#definition[超临界球 Green 函数与截断对数函数][
设 $0 < n < p < infinity$，$R > 0$。径向轮廓 $g_(n,p,R)(r) = 1 - (r/R)^((p-n)/(p-1))$ 给出 $u_R in W_0^{1,p}(B_R)$，其 $p$-Dirichlet 能量为
$ cal(E)_(n,p,R) = n omega_n ((p-n)/(p-1))^(p-1) R^(n-p). $
当 $p = n$ 时，取 $0 < delta < R$，定义截断对数轮廓：$m_(delta,R)(r) = 1$ 若 $r <= delta$，$m_(delta,R)(r) = op("log")(R/r) / op("log")(R/delta)$ 若 $r > delta$；相应的 $u_(delta,R) in W_0^{1,n}(B_R)$。
]

径向构造的另一半是 $W_0^{1,p}(B_R)$ 中函数的通用生成法：若轮廓 $f$ 在 $[0,R]$ 上 Lipschitz 且在 $R$ 处取零，则 $x |-> f(norm(x))$ 给出 $W_0^{1,p}(B_R)$ 中的元素，其梯度几乎处处为 $f'(norm(x)) x / norm(x)$，能量精确地等于 $omega_(n-1) integral_0^R abs(f'(r))^p r^(n-1) dif r$；若轮廓仅在原点带奇性但在 $(0,R]$ 上连续、属于相应的一维加权 Sobolev 空间，同样的结论仍然成立。链式法则只在远离原点处使用，因此奇性不影响几乎处处的陈述。

#theorem[球 Green 函数的弱 Dirac 恒等式与尖锐逐点界][
对每个 $phi in C_c^infinity(B_R)$ 有
$ integral_(B_R) norm(nabla u_R)^(p-2) chevron.l nabla u_R, nabla phi chevron.r dif x = cal(E)_(n,p,R) phi(0). $
从而 $abs(phi(0)) <= cal(E)_(n,p,R)^(-1/p) norm(nabla phi)_(L^p(B_R))$，且该常数是尖锐的。临界情形下 $integral_(B_R) norm(nabla u_(delta,R))^n dif x = n omega_n (op("log")(R/delta))^(1-n)$。
]
#proof[在球面上直接计算通量 $norm(nabla u_R)^(p-2) nabla u_R$ 为常向量场，对 $B_R without B_epsilon$ 用散度定理再令 $epsilon -> 0$；逐点界由代入 $phi$ 并用 Hölder 不等式得到，尖锐性由 Green 函数本身达到。]

#theorem[Pólya–Szegő 不等式][
设 $E$ 为有限维实内积空间，$mu$ 为加性 Haar 测度，$1 < p < infinity$，$Omega subset E$ 为有界开集。对 $u in W_0^{1,p}(Omega)$，其 Schwarz 对称化 $u^*$ 属于 $W_0^{1,p}(Omega^*)$，其中 $Omega^*$ 是与 $Omega$ 等测度的球，并且
$ norm(nabla u^*)_(L^p(Omega^*)) <= norm(nabla u)_(L^p(Omega)). $
同时对每个 $q in [0,infinity]$ 有 $norm(u^*)_(L^q) = norm(u)_(L^q)$，对任意可测函数 $F$ 有 $integral_(Omega^*) F(abs(u^*)) dif mu = integral_Omega F(abs(u)) dif mu$。
]
#proof[先对非负 Lipschitz 紧支函数用 Riesz 重排不等式与差商得到梯度估计，再由稠密性延拓到 $W_0^{1,p}$；$L^q$ 范数与更一般积分的保持来自水平集测度的保持。]

#theorem[尖锐次临界 Moser–Trudinger 不等式][
设 $n >= 2$，$Omega subset bb(R)^n$ 为有界开集，$alpha_n = n (n omega_n)^(1/(n-1))$。若 $0 <= beta < alpha_n$ 且 $u in W_0^{1,n}(Omega)$ 满足 $norm(nabla u)_(L^n) <= 1$，则 $x |-> op("exp")(beta abs(u(x))^(n/(n-1)))$ 在 $Omega$ 上可积并有一致上界。特别地，$n = 2$ 时临界指数为 $4 pi$；若 $Phi$ 具有次临界指数增长，则相应的 $Phi(abs(u)^n)$ 亦可积，并可得到 Vitali 型的收敛定理。
]
#proof[将 $u$ 换成其 Schwarz 对称化，用 Pólya–Szegő 不等式化为径向函数；再把径向积分化为一维积分并用带权的 Hölder 估计，最后由 Fatou 引理得到次临界指数的结论。]

上述结果在最简单的情形中都可以直接验证。维数 $1$、$p = 2$、$R = 1$ 时，超临界 Green 函数退化为帐篷函数 $1 - abs(x)$，其 Dirichlet 能量恰为 $2$；维数 $2$ 的单位圆盘上取内半径 $delta = e^(-1)$，截断对数函数的能量等于 $2 pi$。这些例子说明常数中的体积因子 $omega_n$ 与对数因子不可略去，也说明 $p > n$ 时 Green 函数在原点处的 Dirac 型奇性是真实的。

#theorem[热核刻画与 $D_0^{1,2}$ 提升][
设 $K_s$ 为 Euclid 热核。对 $u in W^{1,2}(E)$ 有
$ frac(1, s) lr(( integral u^2 - chevron.l u, K_s * u chevron.r )) <= integral norm(D u)^2; $
反之，若 $v in L^2(E)$ 使该量对充分小的 $s$ 一致有界，则 $v$ 有 $L^2$ 弱梯度。当 $d > 2$ 时，若 $v in L^{2^*}(bb(R)^d)$ 有 $L^2$ 弱梯度，则它有唯一的提升 $V in D_0^{1,2}(bb(R)^d)$，且 $norm(V)^2 = integral norm(D)^2$；截断 $(f-epsilon)_+$ 平方可积、弱梯度能量不超过 $norm(f)^2$，并在 $L^{2^*}$ 中趋于 $f$。
]
#proof[上界由二次差恒等式与二阶矩公式得到；反向由有界泛函的弱紧性取出弱梯度；提升的存在性由 Sobolev 嵌入与范数下半连续性给出。]
