== 树上的热核与变分随机偏微分方程

设 $G$ 为局部有限简单图，顶点集为 $V$，$N(x)$ 为 $x$ 的邻点集。定义平均算子与随机游走拉普拉斯算子
$ cal(M) f (x) = (abs(N(x)))^(-1) sum_(y in N(x)) f(y) ， quad cal(L) = I - cal(M) $。
在 $d$-正则图上，$cal(M)$ 是每个 $ell^p(V)$（$1 <= p <= infinity$）上范数不超过 $1$ 的连续线性算子，$cal(L)$ 的范数不超过 $2$，故热半群 $e^(-t cal(L)) = e^(-t) e^(t cal(M))$ 在 $ell^p(V)$ 上有界，满足半群律与算子范数意义下的热方程。以 $p_n(x, y) = (cal(M)^n delta_y)(x)$ 记 $n$ 步简单随机游走的转移核，连续时间逐点热核定义为
$ h_t(x, y) = e^(-t) sum_(n >= 0) (t^n / n!) p_n(x, y) $。

#theorem[热核的基本性质][
在 $d$-正则图上，热核与半群的作用一致：$ (e^(-t cal(L)) f)(x) = sum_(y in V) h_t(x, y) f(y) $。热核非负、对称，在每个顶点处质量为 $1$，并满足逐点热方程与 Chapman–Kolmogorov 恒等式
$ h_(s + t)(x, y) = sum_(z in V) h_s(x, z) h_t(z, y) $。
当 $t > 0$ 时，可达顶点之间的热核严格为正。图同构保持热核。
]

正则树是距离传递的，因而其热核只依赖于时间与图距离，球面调和分析由此展开。设 $cal(T)_(q+1)$ 为 $(q+1)$-正则齐次树，$q >= 2$，以 $o$ 为根。球面函数 $phi_lambda(n)$ 是平均算子的径向特征函数，满足递推式
$ q/(q+1) phi_lambda(n+1) + 1/(q+1) phi_lambda(n-1) = gamma(lambda) phi_lambda(n) ， quad gamma(lambda) = (2 sqrt(q))/(q+1) cos(lambda log q) $，
并在 $sin(lambda log q) != 0$ 时具有 Harish-Chandra 展开。其 Plancherel 测度 $mu$ 支撑在 $[0, pi / log q]$ 上，密度为 Harish-Chandra 函数模平方的倒数，且为概率测度；实球面函数关于 $mu$ 正交，并满足 $abs(phi_lambda(n)) <= phi_0(n)$。热核的径向剖面另有 Bessel 级数表示与双侧估计，且关于距离单调不增。

#theorem[Helgason–Fourier 反演与 Plancherel 等式][
设 $nu_o$ 为边界上的调和测度，$h_omega(x)$ 为 Busemann 函数。核 $psi_(x, omega, s) = q^((1/2 - i s) h_omega(x))$ 在 $L^2(Omega times bb(R), nu_o times mu; bb(C))$ 中构成以 $V$ 为指标的完备标准正交基；对满足 $sum_y abs(f(y)) q^(d(o, y) / 2) < infinity$ 的函数，Helgason–Fourier 变换给出精确反演。由此得到酉等价
$ ell^2(V; bb(C)) tilde.eq L^2(Omega times bb(R), nu_o times mu; bb(C)) $。
]

边界的几何同样重要：测地射线按有界距离取商得到 Gromov 边界 $Omega$，圆柱集生成其 Borel 结构，调和测度在圆柱集上的取值由球面大小精确给出，Busemann 函数满足 $abs(h_omega(x)) <= d(o, x)$。半齐次树上的等分布边界测度由保根自同构的不变性唯一确定，并以广义 Poisson 核作为换基点的 Radon–Nikodym 导数。

变分随机偏微分方程在 Gelfand 三元组 $V arrow.r.hook H equiv H^* arrow.r.hook V^*$ 上讨论。设 $iota : V -> H$ 为连续线性嵌入，$A : V -> V^*$ 为对偶值算子，$B : V -> cal(L)_2(U, H)$ 为 Hilbert–Schmidt 值扩散系数。

#definition[联合变分单调性与强制条件][
算子 $A$ 称为半连续的，若对任意 $u, v, w in V$，函数 $t |-> (A(u + t v))(w)$ 连续。称 $(A, B)$ 满足常数为 $c$ 的联合变分单调性，若对一切 $u, v in V$，
$ 2 (A u - A v)(u - v) + norm(B u - B v)_("HS")^2 <= c norm(iota (u - v))^2 $；
称其满足参数为 $(p, alpha, c, K)$ 的联合变分 $p$-强制条件，若 $p > 1$ 且对一切 $v in V$，
$ 2 (A v)(v) + norm(B v)_("HS")^2 + alpha norm(v)^p <= c norm(iota v)^2 + K $。
]

#lemma[位移的 Minty–Browder 刻画][
若 $A$ 半连续且相对 $iota$ 为 $c$-位移耗散的，即 $ (A u - A v)(u - v) <= c norm(iota (u - v))^2 $，则 $eta = A(u)$ 当且仅当对一切 $v in V$，配对 $chevron.l A(v) - eta, v - u chevron.r$ 满足相应的位移不等式；$c = 0$ 时即纯耗散情形。以 $-c iota^* iota$ 平移 $A$ 可把一般情形化为纯耗散情形。
]

噪声取为柱状布朗族。有限维 Galerkin 投影后的漂移继承半连续性、位移耗散性与增长条件；当投影算子为压缩时，联合单调性与强制性以相同常数沿投影传递，而这一压缩假设是精确的。散焦的立方 Allen–Cahn 漂移给出单调性的典型例子，聚焦情形则破坏联合单调性。弱极限的识别由积分型的 Minty–Browder 正交性完成。

#theorem[柱状 Wiener 积分][
设 $U$ 可分完备，$H$ 完备，$(beta_k)_(k in kappa)$ 为相对滤流的柱状布朗族。对每个强渐进过程 $Phi in L^2([0, T] times Omega; cal(L)_2(U, H))$，存在柱状 Hilbert–Schmidt Wiener 积分 $I_t = integral_0^t Phi_s dif W_s$；它是具有连续轨道的 $L^2$ 鞅，在几乎处处相等的被积函数下唯一，并满足
$ bb(E) norm(I_b - I_a)^2 = bb(E) integral_a^b norm(Phi_s)_("HS")^2 dif s ， quad bb(E) op("sup")_(t <= T) norm(I_t)^2 <= 4 bb(E) integral_0^T norm(Phi_s)_("HS")^2 dif s $。
此外有 $p >= 2$ 的 Da Prato–Zabczyk 型矩估计，以及 Hilbert 空间半鞅的平方范数 Itô 公式。
]

#theorem[能量估计与唯一性][
若 $(A, B)$ 满足联合变分 $p$-强制条件，且解满足平均变分 Itô 能量平衡，则有指数加权的 $H + V$ 先验估计；在联合变分单调性下，两解之差的 $L^2(Omega; H)$ 范数满足 Lipschitz 稳定性，故初值相同时解唯一，局部单调情形有相应的逐轨道结论。若位移常数为严格耗散的，则解的二阶矩被吸收球 $bb(E) norm(Y_t)^2 <= K / (2 gamma)$ 控制，且该集合正不变。
]

存在性在若干情形得到：全局 Lipschitz 的 Hilbert 空间方程由 Picard 迭代给出强解，仿射漂移加加性噪声以及恢复型漂移的情形有相应的可容许性判据与常值解。
