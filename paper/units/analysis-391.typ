== 复值 Sobolev 空间与 Bessel 位势范数

设 $E$ 为有限维实内积空间，$F$ 为复赋范空间，$d = op("dim")_bb(R) E$。对 $q >= 1$ 与 $beta in bb(R)$，记 $cal(R)_(q,beta)(f)$ 为所有这样的 $g in L^q(E; F)$：存在缓增分布 $u$，$f$ 是 $u$ 的一个代表，且 $J^beta u = g$。

#definition[Bessel 位势范数][$f$ 的 $beta$ 阶、$q$ 次 Bessel 位势范数定义为
$ norm_(H^(beta,q))(f) = op("inf")_(g in cal(R)_(q,beta)(f)) norm(g)_(L^q) . $
若 $Omega subset E$ 可测，则 $f$ 在 $Omega$ 上的相应半范数定义为 $norm_(H^(beta,q)_Omega)(f) = op("inf") norm_(H^(beta,q))(U)$，其中 $U$ 遍历所有在 $Omega$ 上与 $f$ 几乎处处相等的函数。]

当 $q < 1$ 时该范数恒为 $+infinity$；$beta = 0$ 时它退化为 $L^q$ 范数。它只依赖几乎处处等价类，关于复数乘正齐次，并在 $q >= 1$ 时满足三角不等式。区域半范数关于 $Omega$ 的包含单调，在 $Omega = E$ 时与整体范数一致，并由任一延拓的整体范数控制。若 $s > 0$ 且 $d(1 - 1/sigma) < s$，则 Bessel 核 $G_s$ 属于 $L^sigma(E)$，且对 $g in L^q(E; bb(C))$ 有 $J^(-s) g = G_s ast g$；这给出有限 Bessel 位势范数的核表示。

#theorem[Plancherel 等式与虚 Bessel 位势][若 $f$ 可积，则对任意 $beta in bb(R)$，
$ norm_(H^(beta,2))(f) = norm((1 + norm(xi)^2)^(beta/2) cal(F) f(xi))_(L^2_xi) . $
右端关于 $beta$ 单调且对数凸。又对 $sigma in bb(R)$，符号 $m_sigma(xi) = (1 + xi^2)^(-i sigma / 2)$ 处处模为 $1$，$J^(-i sigma)$ 是 $L^2(bb(R))$ 上的等距算子；对 $1 < q < infinity$ 存在只依赖 $q$ 的常数 $C_q$，使
$ norm(J^(-i sigma) f)_(L^q) <= C_q (1 + abs(sigma)) norm(f)_(L^q) . $]

#proof[前两条由 Fourier 变换的 Plancherel 定理与 Hölder 不等式直接得到；后一条对 $m_sigma$ 的各阶导数作一致估计，再应用 Mihlin–Hörmander 乘子定理。]

#theorem[Triebel–Rellich 紧嵌入][设 $Omega subset E$ 为有界可测集，$1 <= p, r < infinity$，$s > 0$ 且 $d(1/p - 1/r) < s$。若 $L^r(Omega; bb(C))$ 中的序列在 $H^(s,p)_Omega$ 半范数下一致有界，则它有在 $L^r(Omega; bb(C))$ 中收敛的子列；实值情形由复化得到。]

#proof[由核表示把各元素写成 $G_s ast g$，其中 $norm(g)_(L^p)$ 一致有界；Bessel 核的显式 $L^sigma$ 估计与平移在 $L^r$ 中的强连续性给出列紧性。]

#definition[复值 Sobolev 空间][设 $Omega subset E$ 为开集，$mu$ 为 $E$ 上的加性 Haar 测度。$W^(1,2)(Omega, mu; bb(C))$ 定义为实空间 $W^(1,2)(Omega, mu)$ 的 $L^2$-Hilbert 复化，其元素由实部与虚部唯一确定。在一维情形，对每个 $k$ 同样定义复 Hilbert 空间 $H^k(Omega; bb(C))$，并以 $H_0^1(a, b; bb(C))$、$H_0^2(a, b; bb(C))$ 记相应的零边值子空间。]

其范数平方分解为函数值与实部、虚部弱梯度的 $L^2$ 范数平方之和，值嵌入 $W^(1,2)(Omega, mu; bb(C)) arrow.r.hook L^2(Omega, mu; bb(C))$ 是单射；$W_0^(1,2)$ 是闭子空间并在 $L^2$ 中稠密，混合边界子空间 $H_(Gamma_0)^1$ 由光滑核函数张成后取闭包而得，并包含 $W_0^(1,2)$。弱梯度具有局部性：函数几乎处处为零处，其实部与虚部的弱梯度也几乎处处为零。局部零迹空间 $W_(0,"loc")^(1,p)(Omega)$ 要求在每个有界开子集上由零边值元代表，在有界开集上它与整体零迹空间一致，并对光滑微分同胚与线性等距的拉回稳定。

#theorem[复链式法则][设 $1 <= p < infinity$，$F : bb(C) -> bb(C)$ 全局 $C^1$ 且 Lipschitz，$F(0) = 0$。若 $u_1, u_2 in W^(1,p)(Omega, mu)$，则 $F(u_1 + i u_2)$ 的实部与虚部仍属于 $W^(1,p)$，其梯度由 $D F$ 沿 $1$ 与 $i$ 方向取实部后与 $nabla u_1$、$nabla u_2$ 线性组合给出。特别地，$W^(1,2)(Omega, mu; bb(C))$ 上把 $u$ 送到 $F compose u$ 的复合算子范数连续。]

#proof[以光滑函数逼近 $u_1, u_2$，对导数项应用推广的控制收敛定理，即得强 $L^2$ 收敛与梯度公式。]

取闭单位圆盘上的径向截断 $P(z) = (1 and abs(z)) op("sgn")(z)$。光滑 $U(1)$-等变逼近 $F_n(z) = z (1 + abs(z)^(2(n+1)))^(-1/(2(n+1)))$ 使 $F_n compose u$ 在 $W^(1,2)$ 中强收敛于 $P compose u$，故 $P$ 诱导 $W^(1,2)(Omega, mu; bb(C))$ 上的截断算子；它保持 $W_0^(1,2)$ 与混合边界子空间，并对任意实增生算子族满足截断不等式。在有界 Lipschitz 区域上，边界迹与复合交换，即 $op("tr")(F compose u) = F(op("tr") u)$ 与 $op("tr")(P compose u) = P(op("tr") u)$ 几乎处处成立。

#theorem[一维区间上的 Dirichlet 理论][设 $a < b$。每个 $u in W^(1,2)(a, b; bb(C))$ 在 $[a, b]$ 上有连续代表，其端点迹为零当且仅当 $u in W_0^(1,2)(a, b; bb(C))$；此时
$ norm(u)_(L^2) <= (b - a) norm(u')_(L^2) . $
此外，值嵌入 $W^(1,2)(a, b; bb(C)) arrow.r.hook L^2(a, b; bb(C))$ 是紧算子；对每个 $f in L^2(a, b; bb(C))$，存在 $u in H^2(a, b; bb(C)) inter H_0^1(a, b; bb(C))$ 使 $-u'' = f$。]

#proof[连续代表与端点迹由绝对连续表示和基本定理得到，Poincaré 不等式由 $u(t) = integral_a^t u'$ 推出；紧性利用有界区间上平移的强连续性；满射性先取变分恒等式的解，再用变分正则性桥把它提升到 $H^2$。]

高阶理论沿同一路线展开：$H^k(Omega; bb(C))$ 的范数平方分解为各阶弱导数的 $L^2$ 范数平方之和，在 $H_0^2(a, b; bb(C))$ 中有 $norm(w')_(L^2) <= (b - a) norm(w'')_(L^2)$ 与 $norm(w) <= sqrt(1 + (b - a)^2 + (b - a)^4) norm(w'')$，并成立分部积分 $lr(chevron.l w'', v chevron.r) = -lr(chevron.l w', v' chevron.r)$。铰支空间 $H^2(a, b; bb(C)) inter H_0^1(a, b; bb(C))$ 与固支空间 $H^4(a, b; bb(C)) inter H_0^2(a, b; bb(C))$ 都是闭的复 Hilbert 空间，后者在 $H_0^2$ 中稠密。实值方面，$w in W_0^(2,2)(a, b)$ 当且仅当 $w$ 与 $w'$ 的端点迹同时为零，且对每个 $f in L^2(a, b; bb(R))$ 存在 $w in W^(4,2)(a, b)$，其二阶投影属于 $W_0^(2,2)$ 且 $w'''' = f$。
