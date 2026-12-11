== 有界全纯代数、Beltrami 方程与黎曼单值化

设 $Omega subset.eq bb(C)$。$Omega$ 上的有界全纯函数构成复代数 $H^infinity(Omega)$，上确界半范数为 $norm(f)_(H^infinity(Omega)) = sup_(z in Omega) norm(f(z))$。

#definition[Corona 组与 Bézout 解][
设 $f = (f_1, dots, f_n)$ 为 $H^infinity(Omega)$ 中的 $n$ 元组。若 $norm(f_j) <= 1$，且对每个 $z in Omega$ 存在 $j$ 使 $delta <= norm(f_j(z))$，则称 $f$ 为一致有界的 $delta$-corona 组。若存在 $g_j in H^infinity(Omega)$ 满足 $norm(g_j) <= C$ 与 $sum_j f_j(z) g_j(z) = 1$，则称该组以界 $C$ Bézout 可解。
]

#theorem[重标化归约][
若对每个 $B > 0$，一致有界的 $(delta / B)$-corona $n$ 元组都可解，则任意一致有界的 $delta$-corona $n$ 元组也可解。
]
#proof[把元组除以 $B$ 归一化后求解，再把所得解乘回相应常数。]

Cayley 变换 $cal(C)(z) = (z - i)/(z + i)$ 是上半平面与开单位圆盘 $bb(D)$ 之间的双射，其逆为 $i(1 + w)/(1 - w)$。沿这两个变换拉回，corona 组的条件与 Bézout 可解性连同界 $C$ 在两个区域之间等价。

记 $rho(z, w) = norm((z - w)/(1 - overline(w) z))$ 为伪双曲距离。圆盘内的点列称为一致分离的，若存在 $delta > 0$ 使 $product_(j != k) rho(z_j, z_k) >= delta$；称为 Blaschke 列，若 $sum_k (1 - norm(z_k)) < infinity$。一致分离列必为 Blaschke 列。

#definition[规范 Blaschke 乘积][
对 $a in bb(D) without lr(\{ 0 \})$，令 $b_a(z) = overline(a)/norm(a) dot (a - z)/(1 - overline(a) z)$，并取 $b_0(z) = z$。给定 $u in S^1$ 与 Blaschke 列 $(z_k)$，令 $B(z) = u product_k b_(z_k)(z)$。
]

#theorem[Blaschke 乘积的性质][
恒有 $norm(b_a(z)) = rho(z, a)$。若 $(z_k)$ 是 Blaschke 列，则 $B$ 在 $bb(D)$ 上有界全纯，$norm(B) <= 1$，其零点集恰为 $lr(\{ z_k \})$；若 $B$ 处处不为零，则它是模为 1 的常数。有限 Blaschke 乘积与一致分离列的无穷乘积称为插值 Blaschke 元，其有限乘积组成 Carleson–Newman 类 $cal(F)$；该类对乘法封闭，其中处处不为零的元只能是模为 1 的常数。
]

点列 $a_n = 1 - 8^(-(n+1))$ 一致分离，其伪双曲乘积有下界 $exp(-8/7)$；相应的无穷乘积在 $7/8$ 处为零而在 $0$ 处不为零。Riesz 性质断言每个 Blaschke 元都是内函数，在此性质下 $cal(F)$ 中的元也都是内函数。

对 $norm(B) <= 1$ 与 $w in bb(D)$，Frostman 位移 $B_w = (B - w)/(1 - overline(w) B)$ 仍满足 $norm(B_w) <= 1$，且 $norm(B - B_w) <= 2 norm(w)/(1 - norm(w))$。对 $norm(zeta) = 1$，Stolz 角为 $Gamma_alpha(zeta) = lr(\{ z in bb(D) | norm(z - zeta) < alpha (1 - norm(z)) \})$。有限个 Stolz 角不能覆盖 $bb(D)$；若 $B$ 的零点均为实数，则它们都落在 $Gamma_2(-1) union Gamma_2(1)$ 之中。

对 $Gamma subset bb(C)$ 记弧长测度 $sigma_Gamma = cal(H)^1|_(Gamma)$。可求长集指 $sigma_Gamma$ 为一维可求长测度的可测集；Ahlfors–David 1-正则集指 $sigma_Gamma(B(z, r))$ 与 $r$ 在每个球上相互比较的集合。紧区间的 Lipschitz 像可求长；非退化紧区间、Lipschitz 常数为 $L$ 的图像、$L$-弦弧曲线的像分别是常数为 $2$、$2(1 + L)$、$2 L^2$ 的正则集。

#theorem[曲线外 Cauchy 积分][
设 $Gamma$ 闭且 $f in L^1(sigma_Gamma)$，令 $cal(C)_Gamma f(z) = 1/(2 pi i) integral_Gamma f(zeta)/(zeta - z) dif sigma_Gamma(zeta)$，其中 $z in.not Gamma$。则它在 $bb(C) without Gamma$ 上全纯；若 $Gamma$ 有界，则它在无穷远处趋于零；若在 $Gamma$ 上有 $norm(zeta - z) >= d > 0$，则其模由 $norm(f)_(L^1(sigma_Gamma))$ 与 $d^(-1)$ 控制。
]
#proof[在积分号下对 $z$ 求导，被积函数的导数在远离 $Gamma$ 的紧集上一致可积；后两个断言由积分的绝对值估计得到。]

#definition[Beltrami 拉回][
对 $mu, F : bb(C) -> bb(C)$，令
$ (F^* mu)(z) = (partial_(overline(z)) F(z) + mu(F(z)) overline(partial_z F(z))) / (partial_z F(z) + mu(F(z)) overline(partial_(overline(z)) F(z))) $。
]

在 $F$ 复可微的点，拉回化为 $mu(F(z)) overline(F'(z))/F'(z)$，故在共形点保持 $norm(mu)$。若 $norm(mu(F(z))) <= k_2 < 1$、$norm(partial_(overline(z)) F(z)) <= k_1 norm(partial_z F(z))$ 且 $k_1 < 1$，则 $norm((F^* mu)(z)) <= (k_1 + k_2)/(1 + k_1 k_2) < 1$。把定义中的等式交叉相乘得到不带除法的几乎处处交织形式，它在分母几乎处处非零时与拉回等价，对复合满足链式法则，并可在可数开覆盖上分片黏合。

称 $f$ 绝对连续于直线，若它在每个闭的轴平行矩形内几乎每条水平线与竖直线上的限制都绝对连续；实 $C^1$ 映射具有这一性质，而实轴上的阶跃函数几乎处处可微却不然。解析 $K$-拟共形同胚是绝对连续于直线、$norm(D f)^2$ 局部可积、几乎处处可微并满足 $K$-失真不等式的同胚；去掉同胚条件即得 $K$-拟正则映射。

整体 $k$-Beltrami 系数指几乎处处满足 $norm(mu) <= k < 1$ 的 Lebesgue 强可测函数。扩充复平面 $bb(C) union lr(\{ infinity \})$ 的自同胚若在平面部分给出最大伸张由 $k$ 控制的拟共形同胚，便称为 $mu$ 的球面解；再要求它固定 $0$、$1$ 与无穷远点即得规范化解。固定无穷远点的球面解与 Möbius 自同胚复合仍是球面解，并可限制为平面解。

最后设 $S$ 为一维复流形，以 $p$ 为心取全纯坐标圆盘 $d$。函数在 $S$ 上调和或次调和，是指它在每个坐标图下与坐标的复合调和或次调和；圆盘上的边界值可由 Poisson 积分提升为调和函数。在 $S without lr(\{ p \})$ 上次调和、在某个紧集之外非正、且在 $d$ 内满足 $v + log norm(d) <= C$ 的函数构成 Green 函数的 Perron 族；先取圆盘内的 Poisson 提升再解外部 Dirichlet 问题，即得 Schwarz 交错算子。若 $S$ 上的有界次调和函数皆为常数且成立外部极大值原理，则 Green 函数与抛物偶极子的构造都归结为相应的外部问题。
