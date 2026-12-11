== 坐标切片提升、傅里叶乘子与半空间算子

设 $d >= 1$。把 $bb(R)^d$ 的第 $j$ 个坐标与其余坐标分开，得到保测的线性同胚 $bb(R)^d tilde.eq bb(R) times bb(R)^(d-1)$。借助这一分解与 Fubini 定理，一维的结论可以沿任意坐标切片搬到 $bb(R)^d$ 上。特别地，一维的半直线族与齐次 Littlewood–Paley 估计给出任意有限个坐标半直线族的 $ell^2$ 值 $L^p(bb(R)^d; F)$ 界，其常数与坐标的选取无关；对 $m in L^infinity(bb(R); bb(C))$，提升符号 $tilde(m)_j (xi) = m(xi_j)$ 仍属于 $L^infinity(bb(R)^d; bb(C))$。

#theorem[张量积的傅里叶分解与切片乘子][设 $E$、$F$ 为有限维实内积空间。在 $E times F$ 上，$L^p$ 范数对张量积 $f_1 times.o f_2$ 是乘性的（$1 <= p < infinity$），并且在 $L^2$ 中有 $cal(F)(f_1 times.o f_2) = cal(F) f_1 times.o cal(F) f_2$。若 $m in L^infinity(F; bb(C))$，则提升符号 $tilde(m)(xi_1, xi_2) = m(xi_2)$ 给出 $L^2(E times F)$ 上的有界乘子，它在初等张量上逐因子作用；当 $1 <= p < infinity$ 且相应的 $L^p(F)$ 乘子估计成立时，它延拓为 $L^p(E times F)$ 上的有界算子。]

取 $F = bb(R)^2$，即得上半空间 $H = bb(R) times bb(R)^2$ 上的切向二维 Hessian 乘子 $xi = (xi_0, xi') |-> m_(v,w)(xi')$，它在 $1 < p < infinity$ 时是 $L^p(H)$ 上的有界算子。分数次积分一侧由一维高斯次级核逐坐标迭代得到：设 $beta in (0, 1)$，坐标乘积 Riesz 位势为
$ (I_beta^(times.o d) f)(x) = integral_(bb(R)^d) product_(j=0)^(d-1) abs(x_j - y_j)^(beta - 1) f(y) dif y ，$
其常数由一维估计中的 $c_beta = frac(pi^(-(1 - beta) / 2) Gamma((1 - beta) / 2), pi^(-beta / 2) Gamma(beta / 2))$ 给出。

#definition[空间微分算子与弱导数][对 $u : bb(R)^3 -> bb(C)^3$，记弱空间梯度为 $D u = (partial_(x_k) u_j)_(j, k)$，弱 Hessian 为 $D^2 u$；散度为 $op("div") u = sum_(k=0)^2 partial_(x_k) u_k$，向量 Laplace 算子为 $Delta u = (sum_(k=0)^2 partial_(x_k)^2 u_j)_j$。对 $w in bb(R)^3$，方向对流定义为 $((w dot nabla) u)_j = sum_(k=0)^2 w_k partial_(x_k) u_j$，旋转漂移定义为 $(T^("rot") u)(x) = e_1 times u(x) - ((e_1 times x) dot nabla) u(x)$。]

光滑紧支向量场的古典梯度与 Hessian 就是它的弱导数，并属于任意 $L^q$；紧支试验函数的空间偏导数在区域上的积分为零，而复值弱导数对实值试验函数满足分部积分恒等式。对 $chi in C_c^infinity(bb(R)^3; bb(R))$，旋度型隆起场 $nabla times (chi e_1) = (0, partial_3 chi, - partial_2 chi)$ 是光滑紧支的无散场。相应地定义一阶 Sobolev 范数 $norm(v)_(1,q;U) = norm(v)_(L^q(U)) + norm(D v)_(L^q(U))$，负阶范数 $norm(v)_(-1,q;U)$ 取共轭指数下的对偶半范数，并记零积分相容条件 $integral_U h dif x = 0$。

#definition[旋转 Oseen 预解空间][设 $Omega subset bb(R)^3$ 为开集。零 Dirichlet 迹是指 $v$ 在每个局部截断域上可由紧支光滑函数在 $W^(1,q)_("loc")(overline(Omega))$ 中逼近。对 $q in (1, 2)$ 与 $lambda, omega > 0$，齐次旋转 Oseen 预解速度空间由具有弱梯度与弱 Hessian、满足局部截断域上的漂移与频率估计、并具有零 Dirichlet 迹的向量场组成；压力空间（$q in (1, 3)$）由弱可微的 $p$ 组成，其范数为 $norm(nabla p)_(L^q(Omega)) + norm(p)_(L^(3q / (3 - q))(Omega))$。]

#theorem[分布解与通量消失][光滑紧支无散向量场与光滑紧支压力是相应旋转 Oseen 预解方程组的分布解；齐次 Dirichlet 的 Stokes 预解方程组同样在分布意义下理解。又若 $1 < q < infinity$，$v$ 具有零 Dirichlet 迹且 $op("div")(D v) = 0$ 几乎处处，则对每个 $phi in C_c^infinity(B(0, R); bb(R))$ 有
$ integral_(Omega_R) sum_(k=0)^2 v_k partial_k phi dif x = 0 ，$
即通量消失。]

这些条件的非退化性由反例保证：常向量场 $e_0$ 在单位球外不属于预解速度空间，零解也不是 $g equiv e_0$ 时方程组的分布解。证明的关键在于 $op("Re") chevron.l e_1 times v, v chevron.r = 0$ 的斜对称性，以及由 Hermite 型 Cauchy–Schwarz、Hölder 与 Young 不等式得到的局部能量估计；负阶范数的对偶配对有上界，并给出嵌入 $L^q(U)^3 arrow.r.hook W^(-1,q)(U)^3$。

在有界开集 $D subset bb(R)^3$ 上，零 Dirichlet 迹等价于 $C_c^infinity(D; bb(C)^3)$ 中的序列在 $H^1(D)$ 中逼近 $(v, D v)$，而后者恰好给出弱空间梯度；光滑径向截断函数的存在使这一逼近与区域无关地成立。

#theorem[一致的 Sobolev 嵌入与 Poincaré 不等式][存在与有界开集 $D subset bb(R)^3$ 无关的常数 $C > 0$，使每个零 Dirichlet 迹向量场 $(w, D w) in H_0^1(D; bb(C)^3)$ 满足 $norm(w)_(L^6(D)) <= C norm(D w)_(L^2(D))$；同一常数给出 $L^2(D)$ 中的 Poincaré 型估计。]

#proposition[半空间切片卷积的有界性][设 $E$ 为有限维实内积空间，$alpha > 0$。若对每个 $t > 0$ 有 $norm(K(t, dot.op))_(L^1(E)) <= C$，则算子
$ (T u)(y) = integral_E K(alpha y_1, z') u(alpha y_1, y' - z') dif z' quad (y_1 > 0) $
在 $L^p(bb(R) times E)$ 上有界（$1 <= p < infinity$）。]

二维 Poisson 核 $P_t(y') = (2 pi)^(-1) t (t^2 + norm(y')^2)^(-3 / 2)$ 可写成热核的积分表示，其切向傅里叶变换为 $cal(F)_2 P_t (xi') = e^(-2 pi t norm(xi'))$；它的三个一阶导数核的 $L^1$ 范数具有尺度不变性，于是上述命题给出半高度 Poisson 导数算子的 $L^p$ 有界性。切向傅里叶变换是 $L^2(H)$ 上的酉算子，并把三维傅里叶变换分解为法向一维与切向二维两部分；法向一侧用到 $e^(-a abs(t))$、$op("sgn")(t) e^(-a abs(t))$、$abs(t) e^(-a abs(t))$ 与 $t e^(-a abs(t))$ 的精确傅里叶变换。把这些估计拼合起来，即得 $1 < p < infinity$ 时上半空间 Stokes 方程的 $L^p(H)$ 有界解算子。
