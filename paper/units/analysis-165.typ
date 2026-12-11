== Herz 空间与高阶椭圆算子的 L^p 正则性

设 $E$ 为有限维实赋范空间，$A$ 为其上的线性自同构且 $abs(op("det") A) > 1$。取一个吸收、开、有界、对称且凸的集合 $B_0$，对每个整数 $k$ 令 $B_k = A^k (B_0)$，$R_k = B_k without B_(k-1)$。球族关于 $k$ 单调嵌套，其并为整个空间而交为 $lr(\{0\})$，壳的并为 $E without lr(\{0\})$；存在整数 $m$ 使 $B_k + B_k subset B_(k+m)$，且 Haar 测度满足 $mu(B_k) = abs(op("det") A)^k mu(B_0)$。对角膨胀 $A = op("diag")(lambda_1, dots, lambda_d)$（$abs(lambda_i) > 1$）是这类结构的典型例子，其行列式底数为 $product_i abs(lambda_i)$。

#definition[阶梯齐次拟范数][对 $x != 0$，令 $j(x)$ 为使 $x in R_(j(x)+1)$ 成立的唯一整数，并令 $rho_A (x) = abs(op("det") A)^(j(x))$；规定 $rho_A (0) = 0$。]

#lemma[拟范数的齐次性与拟三角不等式][记 $b = abs(op("det") A)$。则 $rho_A (A x) = b rho_A (x)$，且 $rho_A (x + y) <= b^m (rho_A (x) + rho_A (y))$；当 $x$ 与 $y$ 的尺度充分分离时，成立相应的反向拟三角下界。]

#proof[球族的嵌套性与倍增步长给出 $j(A x) = j(x) + 1$ 以及 $j(x + y) <= max(j(x), j(y)) + m$，两个方向的估计随即由壳的定义得到。]

在伪度量测度空间 $(E, mu)$ 上，以原点为中心的二进球 $B_k = B(0, 2^k)$ 与壳 $R_k$ 给出空间的尺度分解。

#definition[二进 Herz 拟范数][设 $alpha in bb(R)$，$p, q in lr([0, infinity])$。齐次 Herz 拟范数定义为
$ norm(f)_(dot("K")_p^(alpha, q)) = lr(( sum_(k in bb(Z)) 2^(k alpha q) norm(f)_(L^p (R_k))^q ))^(1/q) $
其中 $norm(f)_(L^p (R_k))$ 为 $f$ 限制在 $R_k$ 上的 $L^p$ 范数；$q = infinity$ 时改为对 $k$ 取上确界，$q = 0$ 时取 $0$。非齐次 Herz 拟范数以 $f$ 在 $B_0$ 上的 $L^p$ 范数加上对 $k >= 1$ 的同类加权序列范数。]

#theorem[Herz 空间的完备性与嵌入][设 $1 <= p, q <= infinity$，值域完备。齐次 Herz 空间在拟范数下完备：每个快速 Cauchy 列收敛于空间中的元素。指数与权重的单调性给出 $norm(f)_(q_2) <= norm(f)_(q_1)$（$q_1 <= q_2$）与 $norm(f)_(alpha_2) <= norm(f)_(alpha_1)$（$alpha_2 <= alpha_1$）。当 $alpha = 0$、$p = q$ 时非齐次 Herz 拟范数与 $L^p$ 范数重合；对 $alpha > 0$ 有 $K_p^(alpha, q) = dot("K")_p^(alpha, q) inter L^p$，并有幂权 $L^p$ 范数的上下界。]

这些空间的元素要求几乎处处强可测且拟范数有限；当 $p, q >= 1$ 时它们构成模，其上成立拟三角不等式与 Minkowski 不等式。同一框架还包含加权 Wiener 融合空间：对权 $w, v$、指数 $p, q$ 与尺度 $t$，先取以 $x$ 为中心、半径 $t$ 的球上的加权局部 $L^p$ 平均，再关于测度 $v dif mu$ 取 $L^q$ 范数。在球测度为常数的伪度量测度空间上，对共轭指数有加权 Hölder 不等式，而球示性函数的融合拟范数由其外侧扩大球上的 $L^q(v dif mu)$ 范数控制。

现在转向高阶椭圆方程。设 $Omega subset bb(R)^N$ 为开集，$mu$ 为 Haar 测度，$1 <= p <= infinity$。多重指标的坐标偏导数满足经典的 Leibniz 法则，并在试验函数上给出分部积分公式。实 Sobolev 空间 $W^(k, p)(Omega, mu)$ 经 Taylor 范数复化得到复 Sobolev 空间，其元素可典范地嵌入 $L^p$，并配有降阶投影与区域限制映射。零迹子空间 $W_0^(k, p)$ 由实部与虚部均落在实零边值子空间中的元素组成；高阶零 Dirichlet 迹要求降阶投影落在相应的零迹子空间中。局部类 $L^p_"loc"$、$W^(k, p)_"loc"$、$C^(k, gamma)_"loc"$ 要求在每个紧含于 $Omega$ 的开集上成立。多重指标弱导数 $D^alpha : W^(k, p) -> L^p$ 连续，并与光滑截断函数满足弱 Leibniz 公式。在有限测度开集上有 $W^(k, p) arrow.r.hook W^(k, q)$（$1 <= q <= p$）；球上的高阶 Gagliardo–Nirenberg–Sobolev 嵌入给出 $W^(k, p)(B) arrow.r.hook L^q(B)$，其中 $k p < N$ 且 $q <= N p / (N - k p)$；若 $N / (1 - gamma) < p$，则 $W^(k+1, p)_"loc" subset C^(k, gamma)_"loc"$。

#definition[高阶强椭圆算子][设 $a_alpha in L^infinity(Omega; bb(C))$，定义
$ L u = (-1)^m sum_(abs(alpha) <= 2 m) a_alpha D^alpha u : W^(2 m, p)(Omega; bb(C)) -> L^p(Omega; bb(C)) $
其主象征为 $P_(2 m)(x, xi) = sum_(abs(alpha) = 2 m) a_alpha (x) xi^alpha$。若存在 $lambda > 0$，使对一切 $x in Omega$ 与 $xi in bb(R)^N$ 有 $op("Re") P_(2 m)(x, xi) >= lambda norm(xi)^(2 m)$，则称 $L$ 在 $Omega$ 上一致强椭圆。]

#theorem[L^p Dirichlet 预解式与内部正则性][设 $N >= 1$，$m >= 1$，$1 < p < infinity$，$B = B(x_0, r) subset bb(R)^N$。若 $L$ 的系数属于 $L^infinity(B)$ 且 $L$ 在 $B$ 上一致强椭圆，则存在 $zeta_0 > 0$，使对一切 $zeta >= zeta_0$，算子 $L + zeta I$ 给出 $W^(2 m, p)(B) inter W_0^(m, p)(B)$ 与 $L^p(B)$ 之间的拓扑线性同构，并有先验估计 $norm(u)_(W^(2 m, p)(B)) <= C (norm(L u)_(L^p(B)) + norm(u)_(L^p(B)))$。另一方面，设 $G$ 为有界开集，$1 < p, q < infinity$；若 $u in L^q_"loc"(G)$ 在分布意义下满足 $L^* u = f in L^p_"loc"(G)$，则 $u in W^(2 m, p)_"loc"(G)$；等指数情形下 $u, f in L^r_"loc"(G)$ 蕴含 $u in W^(2 m, r)_"loc"(G)$。]

#proof[在光滑截断函数 $eta$ 下，$L(eta u) = eta L u$ 加上 $u$ 的低阶导数项；把系数在一点冻结并用小振荡扰动（Neumann 级数）即可把局部模型化为常系数情形。单位球上的内部坐标图与边界坐标图分别给出局部参数构造，再用有限的光滑单位分解把它们拼接成整体预解式。内部正则性由弱 Leibniz 分部积分、系数冻结与 Sobolev 空间的一阶提升逐步归纳得到。]

上述构造的常系数模型位于上半空间：符号多项式 $tau mapsto P_(2 m)(eta, tau) + mu^(2 m)$ 的根在闭单位半球上一致有界且远离实轴，因而上半平面恰有 $m$ 个根；由 Newton 恒等式与围道积分得到的首一谱因子在该半球的一个邻域上系数光滑，并与对偶多项式满足围道双正交关系。相应的 Poisson 核符号由围绕上半平面根的围道积分定义，满足常系数椭圆常微分方程、在 $t = 0$ 处取 Kronecker 边界值，并随 $t -> infinity$ 指数衰减。由它构造的 Poisson 边界校正子 $K_mu v$ 消去 $v$ 的低阶边界迹，而 Hardy–Hilbert 积分不等式与 Mihlin–Hörmander 乘子定理给出与 $mu$ 无关的估计 $mu^(2 m - abs(alpha)) norm(D^alpha K_mu v)_(L^p) <= C norm(v)_(W^(2 m, p))$，从而得到半空间 Dirichlet 预解式。

作为特例，取 $m = 1$ 且 $L = -Delta$，其主象征为 $norm(xi)^2$，椭圆常数为 $1$；在任意开集 $U$ 上有 $zeta norm(u)_(L^2(U)) <= norm((-Delta + zeta) u)_(L^2(U))$，且当 $zeta > 0$ 时 $-Delta + zeta$ 在 Dirichlet 区域上单射。强椭圆性条件不可减弱：在二维单位圆盘上取退化的 $L = -partial_(x_0)^2$，相应的内部正则性结论失效。
