== 非局部能量、Neumann 抛物演化与抛物 Hölder 正则性

设 $E$ 为有限维实内积空间，$d = dim_R E$，$Omega subset E$。给定视界 $delta$，非局部相互作用环带为 $Omega_delta = Omega^c inter B_delta(partial Omega)$，扩张区域为 $tilde(Omega)_delta = Omega union Omega_delta$。环带与 $Omega$ 不交，有界性与 Borel 可测性分别由 $Omega$ 继承，一维区间的环带与扩张区域有显式表达式。

对径向核 $gamma$ 与 $delta > 0$，扩散型缩放核取 $gamma_delta^("diff")(r) = delta^(-(d + 2)) gamma(r \/ delta)$，对流型缩放核取 $gamma_delta^("conv")(r) = delta^(-(d + 1)) gamma(r \/ delta)$，二者在 $r > delta$ 处均为零。归一化扩散核要求 $gamma >= 0$、在 $r > 1$ 处为零、在 $[0, 1]$ 上非增，并满足 $integral_(B_1) gamma(norm(s)) norm(s)^2 dif s = 1$；归一化对流核带参数 $eta > 0$，满足 $integral_(B_1) gamma(norm(s)) norm(s) dif s = d \/ eta$。若 $gamma_("conv")(r) = (r \/ eta) gamma_("diff")(r)$，则两种缩放核逐点对应。核的 Borel 可测性、乘积可测性以及内部阈值处的正性保证由它们诱导的算子良定。

#definition[体积约束非局部能量空间][$S_delta(Omega)$ 是 $L^2(tilde(Omega)_delta)$ 中在环带 $Omega_delta$ 上几乎处处为零且非局部能量有限的函数全体，其上配以对称双线性型
$ cal(E)_(delta, gamma)(u, v) = integral_(E times E) gamma_delta^("diff")(norm(y - x)) (u(y) - u(x)) (v(y) - v(x)) dif x dif y $
当 $gamma >= 0$ 时有 $cal(E)_(delta, gamma)(u, u) >= 0$。]

#theorem[非局部 Poincaré 不等式与 Hilbert 完备性][设 $E$ 非平凡，$Omega$ 为有界 Borel 集，$delta > 0$，$gamma$ 为归一化扩散核。则存在常数 $C > 0$ 使 $norm(u)_(L^2(Omega))^2 <= C cal(E)_(delta, gamma)(u, u)$，故能量型正定；$S_delta(Omega)$ 关于该双线性型诱导的内积是完备的实 Hilbert 空间，且到 $L^2(tilde(Omega)_delta)$ 与 $L^2(Omega)$ 的自然嵌入连续。]

#proof[在环带上几乎处处为零把能量化为区域内部的非局部差分积分，核的归一化与区域的有界性给出强制性。完备性则由 $L^2$ 的完备性以及能量范数控制 $L^2$ 范数得到。]

维数假设是尖锐的：零维空间上零核合法，却存在能量为零的非零元；在无界域 $Omega = bb(R)$ 上不存在正的 Poincaré 常数。一维核 $gamma(r) = frac(3, 2)$（$abs(r) <= 1$）与 $gamma(r) = frac(3, 2) abs(r)$（$abs(r) <= 1$）分别是归一化扩散核与 $eta = 1$ 的归一化对流核，区间 $(frac(1, 4), frac(3, 4))$ 的示性函数给出 $S_(frac(1, 2))((0, 1))$ 的非零元，而常数函数因不满足外部体积约束被排除。

转向 Neumann 边值问题。设 $Omega subset E$ 开，$a_lambda(u, v) = lr(chevron.l nabla u, nabla v chevron.r)_(L^2) + lambda lr(chevron.l u, v chevron.r)_(L^2)$ 为 $W^(1, 2)(Omega)$ 上的移位 Neumann 型。当 $lambda > 0$ 时它以 $lambda$ 与 $1$ 的较小者为强制常数，故相应的变分问题唯一可解。

#theorem[Neumann 拉普拉斯算子的压缩半群与谱分解][对每个 $lambda > 0$，弱 Neumann 预解式 $R_2(lambda) : L^2(Omega) -> L^2(Omega)$ 连续；由 $u = R_2(1) g$ 时取 $u - g$ 定义的 $Delta_(N, 2)$ 生成 $L^2(Omega)$ 上的压缩 $C_0$-半群。当 $Omega$ 的测度有限且 $1 <= p < infinity$ 时，同一算子在 $L^p(Omega)$ 上生成压缩半群，并在 $L^p$–$L^q$ 对偶下 $p$ 侧半群的伴随恰为 $q$ 侧半群。若 $Omega subset bb(R)^N$ 光滑有界，则存在可数正交归一特征基 $b_i$ 与非负特征值 $mu_i$，使
$ sum_i mu_i lr(chevron.l u, b_i chevron.r) lr(chevron.l v, b_i chevron.r) = lr(chevron.l nabla u, nabla v chevron.r)_(L^2) . $]

#proof[强制性给出预解式的有界性，耗散性与稠定性经 Yosida 逼近产生压缩半群。$L^p$ 情形来自正、对称、次马尔可夫算子在有限测度空间上的 $L^p$ 压缩性。光滑有界域上的 Rellich–Kondrachov 紧性给出紧预解式，谱分解随之成立。]

设 $Omega subset bb(R)^N$ 光滑有界，$T > 0$，$kappa > 0$，$u_0 in W^(1, 2)(Omega)$，$h in L^2(0, T; L^2(Omega))$。称 $u$ 为强意义下的线性 Neumann 抛物解，若 $u in C^0([0, T]; W^(1, 2)(Omega))$，$u' in L^2(0, T; L^2(Omega))$，$u(0) = u_0$，且对几乎处处的 $t$ 与一切 $v in W^(1, 2)(Omega)$ 有 $kappa lr(chevron.l nabla u(t), nabla v chevron.r) = lr(chevron.l h(t) - u'(t), v chevron.r)$。

#theorem[线性 Neumann 抛物方程的适定性][在上述假设下存在唯一的强意义解，并且对每个 $t in [0, T]$ 有能量恒等式
$ frac(kappa, 2) norm(u(t))_(L^2)^2 + integral_0^t norm(nabla u(s))_(L^2)^2 dif s = frac(kappa, 2) norm(u_0)_(L^2)^2 + integral_0^t lr(chevron.l h(s), u(s) chevron.r) dif s . $]

#proof[在 Neumann 特征基上作 Galerkin 逼近，由抛物能量估计得一致界，再用 Rellich–Kondrachov 紧性与弱紧性取极限。唯一性由同一恒等式作用于两个解之差得到。]

以 $(u - c)^+$ 作检验函数可得上水平集能量恒等式，于是若 $u_0 <= c$ 且在 $lr(\{ x | u(s)(x) > c \})$ 上 $h(s) <= 0$，则 $(u(t) - c)^+ = 0$。更一般地，Bochner–Sobolev 意义下的 Lipschitz 原函数链式法则给出 $t$ 映射到 $integral_Omega Phi(u(t))$ 的绝对连续性及其几乎处处的导数；强意义解还可提升为弱热解。

#theorem[平面非线性双曲 Goursat 问题的唯一性][设 $H$ 对后三个变量满足局部 Lipschitz 条件。若两个 $C^2$ 解定义在包含 $[a, b] times [c, d]$ 的开集上，并在特征线段 $lr(\{ a \}) times [c, d]$ 与 $[a, b] times lr(\{ c \})$ 上相同，则二者在整个矩形上相等；围绕内部或边界基点的对称情形同样成立。]

#proof[在带指数权重的 Bielecki 范数下把方程写成第二类 Volterra 型积分方程，局部 Lipschitz 条件给出压缩，从而由 Gronwall 型估计得到唯一性。]

最后考虑抛物 Hölder 空间中的非线性项。设 $F(x, z, p, R)$ 光滑，$alpha in (0, 1]$，$w$ 属于抛物 $C^(2, alpha)$ 空间，记其空间 2-射流为 $"jet" w = (x, w, nabla w, D^2 w)$。在参考函数 $P$ 与初值 $u_0$ 的 2-射流管邻域内，截断 Nemytskii 残差算子 $N(w)$ 逐点等于 $F$ 在该射流处的取值减去线性化部分，并在 $w = 0$ 处退化为参考残差。

#theorem[截断 Nemytskii 算子的压缩估计][在 $0 < tau <= 1$ 上，$N$ 是 $alpha$-Hölder 范数下的压缩算子，其压缩常数由 $F$ 的各阶射流偏导在管上的一致界与 Lipschitz 界控制；若扰动 $w$ 的范数不超过管半径，则 $"jet"(P + w)$ 始终落在管内，且 $N(w)$ 在初值时间片上为零。]

#proof[沿射流空间中的线段作 Hadamard 型基本定理线性化，用管内一阶与二阶导数的一致界以及 Hölder 范数的乘法估计逐项控制积分表示。]

抛物 2-射流的增量满足抛物尺度的 $alpha$-Hölder 估计，空间平移拉回不增大范数，空间差商与射流映射可交换；一致有界的抛物 $C^(2, alpha)$ 序列有子列极限，且沿射流线段对称化的主矩阵保持一致抛物性。
