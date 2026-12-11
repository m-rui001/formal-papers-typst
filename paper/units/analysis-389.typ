== 周期 Sobolev 空间与各向异性嵌入

设 $T>0$，$m$ 为非负整数，$C_T$ 为周期 $T$ 的圆周。周期 Sobolev 空间由 Fourier 系数刻画。

#definition[周期 Sobolev 空间][$H^m_T$ 是由实系数族 $(c_n)_(n in bb(Z))$ 构成的 Hilbert 空间，其内积为 $sum_(n in bb(Z)) w_n^2 c_n d_n$，其中 $w_n = sqrt(T sum_(j=0)^m frac(2 pi n, T)^(2 j))$。]

权 $w_n$ 与圆周 Sobolev 空间的标准权互相控制，两侧常数显式且只依赖于 $T$ 与 $m$；于是 $H^m_T$ 与实平方可和序列空间 $ell^2(bb(Z), bb(R))$ 等距同构。逐项求导把 $H^(m+1)_T$ 连续映到 $H^m_T$，$j$ 阶导数把第 $n$ 个系数乘以 $frac(2 pi i n, T)^j$；当 $m_1 <= m_2$ 时有范数不超过 $1$ 的连续嵌入，且 $H^(m_2)_T$ 在 $H^(m_1)_T$ 中稠密。

#theorem[物理空间表示][对 $u, v in H^m_T$，内积等于 $sum_(j=0)^m integral_(C_T) u^((j)) v^((j))$，范数平方等于 $sum_(j=0)^m norm(u^((j)))_(L^2(C_T))^2$；特别地 $H^0_T$ 与 $L^2(C_T)$ 等距同构。]

当 $m >= 1$ 时，$H^m_T$ 的元素有连续代表，其在 $bb(R)$ 上的提升当 $k+1 <= m$ 时是 $C^k$ 的；乘法是连续双线性映射并满足 Leibniz 法则，且可延拓为 $H^1_T times L^2 -> L^2$。空间均值 $u |-> c_0$ 是连续线性泛函，圆周上的平移与反射是等距同构。偶、奇与零均值子空间都是闭的，偶与奇互补；导数限制在这些子空间之间，并给出奇空间 $H^(m+1)_T$ 到零均值偶空间 $H^m_T$ 的拓扑同构，其逆为原函数。三角模态两两正交，并给出无条件收敛的实 Fourier 展开。

转向平面上的各向异性二阶空间。

#definition[各向异性空间][设 $q >= 1$。称 $u in W^((2,1))_q(bb(R)^2)$，若 $u$、$u_(x x)$、$u_y$ 均属于 $L^q(bb(R)^2)$，且 $u_(x x)$ 与 $u_y$ 分别是 $u$ 关于 $x$ 的二阶与关于 $y$ 的一阶弱导数。]

该条件对几乎处处相等、平移、数乘以及 $q >= 1$ 时的加减封闭，并包含导数可积的经典 $C^2$ 函数。关键估计由一维热核给出：把热核与 $(partial_y + partial_(x x))v$ 在矩形上卷积，再关于 $x$ 分部积分以消去 $v_x$，即得 $q > 3/2$ 时的逐点局部估计。

#theorem[各向异性 Morrey 嵌入][若 $q > 3/2$，则存在只依赖于 $q$ 的常数 $C>0$，使每个 $u in W^((2,1))_q(bb(R)^2)$ 有连续代表 $u^*$，属于 $C_0(bb(R)^2) inter L^infinity(bb(R)^2)$，并满足 $abs(u^*(z_0)) <= C (norm(u)_(L^q(B_2(z_0))) + norm(u_(x x))_(L^q(B_2(z_0))) + norm(u_y)_(L^q(B_2(z_0))))$。]

#proof[先对三元组作光滑化，把分布情形化归为 $C^2$ 函数并应用热核估计；所得界与光滑化参数无关，由此得到连续代表与一致的 $L^infinity$ 控制，卷积的平移不变性给出无穷远处的衰减。]

两个代表之差有全局 $L^infinity$ 估计，故该空间中的收敛蕴含代表的一致收敛以及在无穷远处的一致衰减。

再设 $E$ 为有限维实内积空间。对 $u in W^(1,infinity)(E)$，其精确代表 $u^*$ 全局 Lipschitz、几乎处处等于 $u$，并且几乎处处 Fréchet 可微，导数与弱梯度一致；若 $u$ 与弱梯度还可积，则 $u in W^(1,p)(E)$ 对一切 $1 <= p <= infinity$ 成立。沿方向 $xi$ 有单侧增量界 $u^*(x+t xi) - u^*(x) <= t op("ess sup")_y (chevron.l nabla u(y), xi chevron.r)_+$ 及其 $L^p$ 形式，由此得到 $0 < s < 1$ 时方向 $W^(s,1)$ 能量有限，以及 $s -> 1^-$ 时的方向 Bourgain–Brezis–Mironescu 收敛。Schwarz 对称化 $u^ast$ 径向对称、径向非增，Lipschitz 常数不超过 $u^*$ 的，$L^p$ 半范数不超过 $u$ 的，并在 $u >= 0$ 时与之相等；Brock–Solynin 定理保证 $u in L^1$ 时 $nabla u^ast in L^1$。保体积仿射映射 $x |-> phi x + b$ 保持 $W^(1,p)$、连续代表与径向轮廓，链式法则给出弱梯度为 $phi$ 的伴随作用于 $nabla u(phi x + b)$。

给定有界星体 $K$ 与 $0 < s < 1$，各向异性 $s$-Hölder 半范数定义为 $[f]_(s,K) = sup_(x != y) frac(abs(f(x)-f(y)), gamma_K(x-y)^s)$，其中 $gamma_K$ 是 $K$ 的度规函数；单侧版本只取正增量。

#theorem[各向异性 Pólya–Szegő 不等式][设 $K$ 为有界星体，$0 < s < 1$。对非负的 $u in W^(1,1)(E) inter W^(1,infinity)(E)$，同时作函数的 Schwarz 对称化与星体的对称化后，单侧及对称的各向异性 Hölder 半范数均不增；对 $1 < p < infinity$，相应的各向异性分数 Gagliardo 能量亦不增。]

#proof[对水平集应用各向异性 hinge 型 Riesz 重排不等式，再按 $L^p$ 层逐层积分；端点情形由沿方向的单侧增量界与 Bourgain–Brezis–Mironescu 型极限得到。当 $K$ 与保体积线性变换对齐时，相应仿射拉回取等号。]

对称化是幂等的；帐篷函数给出非平凡的 $W^(1,1) inter W^(1,infinity)$ 例子，其对称化回到自身，平移后的帐篷则给出非径向的例子。

最后设 $Omega subset bb(R)^N$ 为开集。开轴对齐盒 $Q(c,r) = product_i (c_i - r_i, c_i + r_i)$ 是凸的有界开集，测度为 $2^N product_i r_i$。给定指数向量 $bold(p)$ 且 $p_i >= 1$，空间 $W^(1,bold(p))(Omega)$ 由 $u in W^(1,1)(Omega)$ 且每个坐标弱导数 $partial_i u in L^(p_i)(Omega)$ 构成，加上零边值条件即得 $W^(1,bold(p))_0(Omega)$；二者是 $W^(1,1)(Omega)$ 的子模，与有界 $C^1$ 截断函数相乘保持其成员资格。

对 $N >= 2$ 的开立方体 $Q$，成立与尺度无关的相对等周不等式 $min(abs(A inter Q), abs(Q without A))^(1-1/N) <= C_"iso"(N) P(A, Q)$，其中 $P(A, Q)$ 为相对周长。由此得到 DiBenedetto 的加权 Poincaré 不等式：若 $Z$ 是 $u in W^(1,q)(Q)$ 的零点集，$1 <= q < infinity$，则 $abs(Z)^(1-1/N) norm(u)_(L^q(Q)) <= gamma(N) norm(nabla u)_(L^q(Q))$，常数只依赖于 $N$。零集为零测度时常函数给出反例，说明商形式必须附加非退化条件。迭代坐标极大算子由一维中心 Hardy–Littlewood 极大算子逐坐标复合而成，满足 $1 < p < infinity$ 的显式强型界；据此得到 Jessen–Marcinkiewicz–Zygmund 强微分定理：$L^p(bb(R)^N)$ 中函数几乎处处是强 Lebesgue 点，沿任意收缩开盒的平均趋于函数值。

#theorem[临界 Troisi 嵌入][设 $N >= 2$，$1 < p_i < infinity$，$sum_i p_i^(-1) = 1$，$E subset bb(R)^N$ 为任意有界开集。则对每个 $1 <= q < infinity$ 与 $u in W^(1,bold(p))_0(E)$，有 $u in L^q(E)$，且 $norm(u)_(L^q(E))$ 由各坐标弱导数的 $L^(p_i)(E)$ 范数控制，常数显式，只依赖于 $N$、指数与 $q$，不要求 $E$ 的边界正则性。]

#proof[反复应用多线性 Loomis–Whitney 不等式与各向异性嵌入，按指数序列 $R_k = 1 + k frac(N, N-1)$ 迭代提升可积性；临界条件保证每一步指数严格增长。]

该结果是最优的：在 $N=2$、$bold(p)=(2,2)$ 时，任何非空有界开集上都不存在与 $q$ 无关的嵌入常数；更强地，存在单个 $u_infinity in W^(1,(2,2))_0(E)$，其导数范数有限而 $norm(u_infinity)_(L^q(E)) -> infinity$。
