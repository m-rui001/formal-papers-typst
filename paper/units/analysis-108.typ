== 遍历对偶原理、可延拓流与有限域限制

设 $E$ 为有序实向量空间，$u in E$。若对每个 $x in E$ 存在 $r >= 0$ 使 $x <= r u$，则称 $u$ 为序单位，并记上、下规范为 $p_u (x) = op("inf") lr(\{ c | x <= c u \})$ 与 $q_u (x) = op("sup") lr(\{ c | c u <= x \})$。设 $T$ 为保持 $u$ 的正线性算子，$S_n f$ 与 $A_n f$ 分别表示 $f$ 沿 $T$ 的 $n$ 阶 Birkhoff 和与平均。把 $f$ 换成上边缘 $f + T g - g$ 并取最小、最大控制常数，即得遍历包络。

#definition[上、下遍历包络][
$U(T,u,f) = op("inf") lr(\{ c in bb(R) | exists g in E, thin f + T g - g <= c u \})$，$L(T,u,f) = op("sup") lr(\{ c in bb(R) | exists g in E, thin c u <= f + T g - g \})$。
]

序列 $n mapsto p_u (A_n f)$ 次可加，$n mapsto q_u (A_n f)$ 超可加，因而分别收敛到 $U(T,u,f)$ 与 $L(T,u,f)$。归一化的 Cesàro 势把有限时域平均写成上边缘。

#lemma[Cesàro 势的上边缘恒等式][
设 $tau : X -> X$，$g : X -> M$，并令 $u_n (x) = n^(-1) sum_(m=0)^(n-1) S_m g (x)$。则 $g + u_n "compose" tau - u_n$ 恰为 $g$ 的有限时域 Birkhoff 平均。
]

#proof[
由 Birkhoff 和的递推关系逐项相消即得；对线性算子与恒等映射，这一恒等式化为 $x - (u_n (x) - T u_n (x)) = A_n x$ 的 $upright("I") - T$ 型上边缘形式，连续性与线性性在各种变体下均保持。
]

#theorem[遍历对偶原理][
对每个 $f in E$ 存在 $T$-不变状态 $phi$（即 $phi(u) = 1$ 且 $phi "compose" T = phi$）使 $phi(f) = U(T,u,f)$，从而 $U(T,u,f) = op("sup")_phi phi(f)$。若 $X$ 为非空紧 Hausdorff 空间，$tau : X -> X$ 连续，$T g = g "compose" tau$ 作用于 $C(X, bb(R))$，则 $T$-不变状态与 $tau$-不变正则 Borel 概率测度一一对应，于是
$ U(T,1,f) = op("sup")_mu integral_X f dif mu = inf_(g in C(X,bb(R))) op("sup")_(x in X) lr(( f(x) + g(tau(x)) - g(x) )) = inf_(n >= 1) op("sup")_(x in X) A_n f(x) $，
且上确界由遍历的不变概率测度达到。
]

#proof[
Hahn–Banach 延拓给出在 $f$ 处取到上包络的不变状态，不变状态空间弱星紧且由遍历测度生成；Riesz–Markov–Kakutani 定理完成泛函与测度的对应，次可加性与 Fekete 引理给出有限时域公式。
]

#corollary[Oxtoby–Lorentz 一致遍历等价][
在上述紧空间情形，对 $f in C(X,bb(R))$ 与 $c in bb(R)$，以下等价：$A_n f$ 一致收敛于 $c$；$A_n f(x) -> c$ 对每个 $x$ 成立；$L(T,1,f) = U(T,1,f) = c$；对每个 $tau$-不变概率测度 $mu$ 有 $integral_X f dif mu = c$；对每个 $epsilon > 0$ 存在连续函数 $g$ 使上边缘 $f + g "compose" tau - g$ 与 $c$ 的误差一致小于 $epsilon$。
]

特别地，每个连续自映射都承认遍历的不变正则概率测度。

现设 $E$ 为 $n$ 维实赋范空间，$Omega subset E$ 为开集。

#definition[可延拓流与可延拓上同调][
$Omega$ 上的 $r$ 维复流是光滑紧支复值 $r$-形式空间 $cal(D)^r (Omega)$ 上的连续复线性泛函；其边界为 $partial T = T "compose" upright("d")$，外导数为 $upright("d") T = (-1)^(n - r) partial T$。若 $T$ 是 $E$ 上某个整体流的限制，则称 $T$ 可延拓。闭可延拓 $r$ 维流模去恰当可延拓 $r$ 维流所得的商空间记作 $H_"ext"^(n-r)(Omega)$。
]

可延拓性对加法、数乘、边界与外导数封闭，故闭、恰当可延拓流分别构成子空间；$H_"ext"^p (Omega) = 0$ 当且仅当每个闭可延拓 $(n-p)$ 维流是某个可延拓流的外导数。若 $n = k + 1$，则紧支 $k$ 维复形式的外导数的最高次系数对 Haar 测度的积分为零。非空性由正半直线上的 Dirac 质量给出，而局部可积流 $omega mapsto integral e^(1 / x_0) omega$ 不能延拓到整条直线。

最后设 $F$ 为有限交换环，$e$ 为本原加性特征，多数结论要求 $F$ 为奇特征有限域。抛物面 $P_(m+1) = lr(\{ (xi, xi dot xi) | xi in F^m \}) subset F^m times F$ 赋归一化曲面测度 $dif sigma$，环境空间赋计数测度；Fourier 变换与延拓算子分别记作 $hat(g)$ 与 $cal(E) f$。对共轭指数 $r, r'$，延拓界 $L^2 (P, dif sigma) -> L^r$ 与限制界 $L^(r') -> L^2 (P, dif sigma)$ 互相等价且常数相同，一般有限子集 $V subset F^n$ 上的最佳常数满足 $R^*_V (p -> r) = R_V (r' -> p')$，关于两个指数单调并关于插值参数对数凸。核 $K = (dif sigma)^(∨) - delta_0$ 在非零高度处可由二次 Gauss 和配方算出，并满足 $abs(K) <= abs(F)^(-m \/ 2)$，由此得到 Stein–Tomas 型 $L^2$-$L^1$ 限制不等式、六维加法能量界以及高维 Bourgain 端点延拓界。

#theorem[三维与四维抛物面的强型延拓界][
设 $F$ 为奇特征有限域且 $-1$ 不是平方。则对每个 $r > 32 \/ 9$ 存在只依赖于 $r$ 的常数 $C_r$，使 $R^*_(P_3)(2 -> r) <= C_r$；若 $F$ 为素数域且其特征模 $4$ 余 $3$，则范围改进为 $r > 188 \/ 53$。对奇素数域上的四维抛物面有 $R^*_(P_4)(2 -> 3) <= C$，而 $r < 3$ 时一致有界性不成立。
]

#proof[
将 $g$ 按水平切片作二进分解，结合切片 $L^4$ 核卷积估计、双线性切片矩形界与点线关联界；在素数域情形再用以正交标架变换得到的二进网格关联估计改进中间区域，各区域由单调性合并。
]

与之相关，Kakeya 极大算子 $h^* (v) = op("max")_(z_0) sum_(t in F) abs(h(z_0 + t v, t))$ 在维数 $d >= 3$ 时满足只依赖于 $d$ 的界 $K_(F,d)(d -> d) <= C_d$，平面情形有 $K_(F,2)(2 -> 2) <= sqrt(2)$，而 $p > d$ 时常数随域的增大而无界。平坦圆盘 $V_d = lr(\{ (u, u dot u, v, u dot v) | u, v in F^(d-1) \}) subset F^(2d)$ 的延拓猜想断言：当 $1 \/ r <= (d-1) \/ (2d)$ 且 $(d-1) \/ p + (d+1) \/ r <= d-1$ 时延拓常数对有限域一致有界；这一指数区域的必要性已由体积条件与仿射子空间条件给出。
