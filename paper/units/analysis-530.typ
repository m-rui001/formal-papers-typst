== Bessel 函数的 Chebyshev 展开、Hankel 渐近与零点理论

记 $J_nu$ 为第一类 Bessel 函数，$j_(nu,k)$ 为其正零点，$j'_(n,k)$ 为 $J_n'$ 的正零点。本节汇集三类结果：Wimp 的 Chebyshev 展开、Hankel 渐近展开的定量余项，以及零点与 Hermite 基数插值。

#definition[Wimp 系数与 Hankel 部分和][
对 $m, ell in bb(N)$，令 $epsilon_ell = 1$（$ell = 0$）或 $epsilon_ell = 2$（$ell >= 1$）。Wimp 的偶数阶系数为 $a_(m,ell)(x) = epsilon_ell J_(m+ell)(x/2) J_(m-ell)(x/2)$，奇数阶系数为 $b_(m,ell)(x) = 2 J_(m+ell+1)(x/2) J_(m-ell)(x/2)$。对阶 $nu$ 与截断长度 $K$，Hankel 渐近部分和为 $S_K(nu,x) = sum_(k=0)^(K-1) i^k a_k(nu) x^(-k)$，余项为 $E_K(nu,x) = J_nu(x) - sqrt(2/(pi x)) op("Re")(e^(i chi(nu,x)) S_K(nu,x))$。
]

#theorem[Wimp 的 Chebyshev 展开][
对每个 $m in bb(N)$、$x in bb(R)$ 与 $y in [-1,1]$ 有
$ sum_(ell=0)^infinity a_(m,ell)(x) T_(2 ell)(y) = J_(2m)(x y), $
其中 $T_k$ 为第一类 Chebyshev 多项式，$T_k(y) = op("cos")(k op("arccos") y)$。级数绝对收敛，截断余项在 $[-1,1]$ 上有一致界。
]
#proof[由双线性 Jacobi–Anger 展开出发，取特殊角参数并用 $T_k$ 的三角参数化即可；余项界由 $abs(T_k) <= 1$ 与移位乘积尾的绝对可和性得到。]

#theorem[指数型整函数的 Bernstein 不等式][
设 $f$ 为整函数，满足 $norm(f(z)) <= M e^(abs(op("Im") z))$ 且在实轴上一致有界。则对每个实数 $x$ 有 $norm(f'(x)) <= op("sup")_(t in bb(R)) abs(f(t))$。特别地，对每个整数阶 $n$ 与 $x in bb(R)$ 有 $abs(J_n'(x)) <= op("sup")_y abs(J_n(y))$。
]
#proof[用 Riesz–Boas 插值公式把导数表示为实轴取值的平移组合，再估计系数；Bessel 函数的情形由其积分表示给出指数型界。]

#theorem[Hankel 余项的定量界][
对任意 $K in bb(N)$、$-1/2 < nu$ 与 $x > 0$，
$ abs(E_K(nu,x)) <= sqrt(2/(pi x)) lr(( abs(a_K(nu)) x^(-K) + abs(a_(K+1)(nu)) x^(-K-1) )). $
若 $-1/2 < nu <= m + 1/2$，则振幅满足 $norm(A_nu(x) - S_m(nu,x)) <= abs(a_m(nu)) x^(-m)$。半整数阶 $nu = m + 1/2$ 时，三角截断在 $m < 2M$ 时给出精确等式；而 $M = 1$ 的余项界在负半整数阶处不成立。
]
#proof[将 $J_nu$ 写成振幅与相位的乘积，用 $(1+i t)^alpha$ 的二项 Taylor 余项界控制竖直半轴上的积分，再取实部；一般 $K$ 项形式由 Sonin–Pólya 能量 $E_"SP"(nu,x)$ 的单调性与极限 $2/pi$ 得到。]

#theorem[Sonin–Pólya 能量的精确极限][
设 $E_"SP"(nu,x) = (1 - (nu^2 - 1/4)/x^2)(sqrt(x) J_nu(x))^2 + ((sqrt(t) J_nu)'(x))^2$。对 $nu >= 1/2$ 它在 $(0,infinity)$ 上单调，且对一切 $nu > -1/2$ 有 $E_"SP"(nu,x) -> 2/pi$（$x -> infinity$）。对整数阶 $n$ 特别有
$ (sqrt(x) J_n(x))^2 + ((sqrt(t) J_n)'(x))^2 -> 2/pi. $
]
#proof[由 Bessel 方程直接计算 $E_"SP"$ 的导数，其符号由 $nu$ 的范围决定；极限值由 Hankel 渐近的首项代入得到。]

#theorem[Siegel 界与转折点单调性][
设 $psi(p) = op("log") p + sqrt(1-p^2) - op("log")(1 + sqrt(1-p^2))$，$0 < p <= 1$。则 $psi$ 在 $(0,1]$ 上严格递增，$psi(1) = 0$，$psi(p) < 0$（$p < 1$），且 $psi'(p) = sqrt(1-p^2)/p$。对 $nu > 0$ 与 $p in (0,1)$ 有 $J_nu(nu p) < J_nu(nu) e^(nu psi(p))$；对非零整数 $k$ 与 $0 < x <= abs(k)$ 有 $abs(J_k(x)) <= e^(abs(k) psi(x/abs(k)))$。又 $sqrt(nu(nu+2)) < j_(nu,1)$，故 $J_nu$ 在 $[0,sqrt(nu(nu+2))]$ 上严格递增且为正。
]
#proof[用 Rayleigh–Kishore 控制：把归一化 Bessel 因子的对数导数展开，与平方根生成级数 $a - sqrt(a^2 - w)$ 的系数逐项比较，再对级数取指数。]

#theorem[导数零点、Lommel 恒等式与 Prüfer 相位界][
$k |-> j'_(n,k)$ 严格递增且趋于无穷，$J_n'$ 的正零点恰为这些点；对 $n >= 1$ 有 $n < j'_(n,k)$ 且 $j'_(n,1) < j_(n,1)$。Lommel 恒等式给出
$ integral_0^a x J_n(x)^2 dif x = frac(1,2) lr(( a^2 J_n'(a)^2 + (a^2 - n^2) J_n(a)^2 )), $
因此在临界点 $a$ 处 $integral_0^1 r J_n(a r)^2 dif r = frac(1,2)(1 - n^2/a^2) J_n(a)^2$。以 Olver 相位 $theta_n(x) = sqrt(x^2-n^2) - n op("arccos")(n/x)$（$x >= n$）表示，有 $theta_n(j'_(n,k)) < (k + 1/4) pi$，且差在 $k -> infinity$ 时趋于零。
]
#proof[Lommel 恒等式由 Bessel 方程乘以 $x J_n$ 后分部积分得到；相位界由 Prüfer 变换与一阶方程的积分比较给出，渐近精确性由相位积分的精确值 $integral_0^x theta(u,x) dif u = pi x^2 / 8$ 得到。]

关于 $J_1$ 的零点还有两条定量结论。其一，零点满足线性下界 $r pi <= j_(1,r)$，并且在每个正零点处 $J_0(j_(1,r))^2$ 与 $1/(4 j_(1,r))$ 可比较，因此权 $1/J_0(j_(1,r))^2$ 至多按 $4 j_(1,r)$ 增长。其二，在复平面上沿扩张的方形围道 $max(abs(op("Re") z), abs(op("Im") z)) = (N + 3/4) pi$（$N >= 2$），有
$ norm(J_1(z)) >= e^(abs(op("Im") z)) / (8 sqrt(pi norm(z))). $
这两条分别控制采样级数的系数增长与围道估计中的指数因子。

#theorem[Grozev–Rahman Hermite 基数插值][
设 $j_(1,r)$（$r >= 0$，$j_(1,0) = 0$）为 $J_1$ 的非负零点。存在偶整函数 $A_r$ 与 $B_r$，使 $A_r$ 在 $plus.minus j_(1,s)$ 处对函数值插值并在所有节点处导数为零，$B_r$ 在所有节点处取零值并对 $j_(1,r)$ 处的导数插值。若偶整函数 $F$ 的指数型不超过 $2$ 且在实轴上满足 $norm(F(t)) <= C abs(t)^(-3)$（$abs(t) >= 1$），则
$ F(z) = sum_(r=0)^infinity lr(( F(j_(1,r)) A_r(z) + F'(j_(1,r)) B_r(z) )) $
在每个 $z in bb(C)$ 处收敛并恒等于 $F$。进一步，$integral_0^infinity A_r(u) u dif u = 2 / J_0(j_(1,r))^2$，而 $integral_0^infinity B_r(u) u dif u = 0$，由此得到半直线上的 Plancherel 型采样恒等式。
]
#proof[在方形围道上用留数与沿实轴的三次衰减估计无穷级数的收敛，再由节点处的插值性质与整函数唯一性得到恒等式；半直线积分由 Hankel–Plancherel 恒等式逐项给出。]
