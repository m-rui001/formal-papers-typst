== 可测 Riemann 映射定理与 Cauchy 奇异积分

设 $0 <= k < 1$。平面上的 Beltrami 方程写作 $ partial_(overline(z)) f = mu partial_z f $，其中 $mu : bb(C) -> bb(C)$ 可测且几乎处处满足 $norm(mu(z)) <= k$；若 $mu$ 的支集紧，则称 $mu$ 为紧支 $k$-Beltrami 系数。实线性映射 $v |-> a v + b overline(v)$ 的两个 Wirtinger 导数分别是 $a$ 与 $b$，其 Jacobi 行列式为 $norm(a)^2 - norm(b)^2$。这些导数的弱版本由绝对连续线上的映射给出：若连续映射在几乎处处的直线上绝对连续、导数平方局部可积且几乎处处可微，则其经典导数就是弱导数。

#definition[Beltrami 解][设 $mu$ 为 $k$-Beltrami 系数。全局同胚 $rho : bb(C) -> bb(C)$ 称为 $mu$ 的 $k$-Beltrami 解，若它属于局部 Sobolev 空间 $W^(1,2)_("loc")$ 且几乎处处满足 Beltrami 方程；若还有 $lim_(z -> infinity) (rho(z) - z) = 0$，则称它为流体动力学规范化解。]

方程的线性部分由 Beurling 算子 $B$ 控制，$M_mu$ 记乘以 $mu$ 的算子。

#lemma[Beurling 压缩性与主解][算子 $B$ 在 $L^2(bb(C))$ 上是压缩的，即 $norm(B)_2 <= 1$，并由 Riesz–Thorin 插值与 Mihlin–Hörmander 估计在每个 $L^p(bb(C))$（$1 < p < infinity$）上有界。若 $k norm(B_p) < 1$，则 $I - M_mu compose B_p$ 在 $L^p(bb(C))$ 上可逆，其 Neumann 级数给出 $h = (I - M_mu compose B_p)^(-1) mu$，而 $f(z) = z + T h$ 是满足 $f(z) - z -> 0$ 的 Beltrami 方程主解。]

#theorem[紧支可测 Riemann 映射定理][对每个紧支 $k$-Beltrami 系数 $mu$（$0 <= k < 1$），存在唯一的流体动力学规范化的 $k$-Beltrami 解 $rho$；它是 $bb(C)$ 上的全局同胚，在 $mu$ 的支集之外全纯，且其极大膨胀率只依赖于 $k$。]

#proof[在 $L^p$ 上解 Neumann 级数得到主解，Cauchy 变换的正则性把 $L^p$ 数据变为局部 Hölder 连续的绝对连续线映射，再由 Hadamard 型整体同胚判别得到 $rho$ 是同胚。对光滑紧支系数，此论证给出整体 $C^1$ 微分同胚；磨光逼近与一致的逆 Morrey 界把它推广到可测系数。唯一性来自紧支解的导数在无穷远处以 $O(norm(z)^(-2))$ 衰减，从而属于 $L^2(bb(C))$。]

三个规范化条件都是尖锐的：$k < 1$ 不能放宽，单位闭圆盘的特征函数在 $k = 1$ 时没有解；去掉无穷远处的规范化时平移破坏唯一性；非零常系数的仿射解说明紧支性不可省。基例 $mu = 0$ 给出恒等映射。

#theorem[全局 Ahlfors–Bers–Morrey 定理][对每个 $k$-Beltrami 系数 $mu$（不必紧支），存在 $mu$ 的全局 $k$-Beltrami 解；若 $rho_1, rho_2$ 是同一系数的两个解，则存在 Möbius 变换 $M in "PSL"_2(bb(C))$ 使 $rho_2 = M compose rho_1$。]

#proof[以外域的 Beltrami 解为出发点，用 Weyl 引理把分布意义下的全纯性还原为经典全纯性，得到全局解。刚性部分借助 Courant–Lebesgue 振荡估计、Luzin 性质与平面换元公式，把复合映射的 $W^(1,2)$ 能量写成零 Lagrange 恒等式，从而复合为 Möbius 变换。]

#theorem[Ahlfors–Bers 连续依赖][设 $mu_n$ 与 $mu$ 为 $k$-Beltrami 系数且 $norm(mu_n - mu)_(L^infinity) -> 0$，则相应的规范化解 $rho_n$ 在 $bb(C)$ 的紧子集上一致收敛于 $rho$，逆映射亦然。]

#proof[先对光滑紧支系数作小膨胀线性估计，再用 Arzelà–Ascoli 定理与球面弦距离下的一致界得到紧性；一对系数同时用磨光逼近，最后取极限。]

另一条线索是 Ahlfors–David 正则集上的 Cauchy 奇异积分。设 $Gamma subset bb(C)$，$sigma_Gamma$ 为其弧长测度；$(1,D)$-Ahlfors–David 正则性要求 $sigma_Gamma$ 在所有球上与半径可比。这类集合的弧长测度满足一致的倍增估计 $sigma_Gamma(overline(B)(x, K r)) <= 128 D^2 K sigma_Gamma(B(x, r))$，有界集的弧长测度由直径控制，而紧连通且弧长有限的集合可由一条闭曲线以 Lipschitz 方式参数化。

#theorem[Calderón–David 定理][对任意 $D >= 1$ 与 $1 < p < infinity$，存在只依赖于 $(D,p)$ 的常数 $C$，使得对每个连通的 $(1,D)$-Ahlfors–David 正则集 $Gamma$、每个 $epsilon > 0$ 与每个 $f in L^p(sigma_Gamma)$，截断 Cauchy 奇异积分 $ T_(Gamma, epsilon) f(zeta) = integral_(Gamma without overline(B)(zeta, epsilon)) frac(f(eta), eta - zeta) dif sigma_Gamma(eta) $ 满足 $norm(T_(Gamma, epsilon) f)_(L^p(sigma_Gamma)) <= C norm(f)_(L^p(sigma_Gamma))$。]

#proof[升日引理给出 Lipschitz 图的大片性质。Lipschitz 图上的 Cauchy 算子借助二进 Haar 系统与 Menger 曲率的 Plancherel 估计得到 $L^2$ 有界性，水平涂抹的 balayage 把它连同弱 $(1,1)$ 估计搬到 Ahlfors–David 正则集上，最后插值。]

端点 $p = infinity$ 不成立，单位线段上即有反例；Lipschitz 图与 chord-arc 曲线上的 Coifman–McIntosh–Meyer 定理是上述结论的特例。单元的另一半工具属于单位圆盘上的有界解析函数与 Blaschke 乘积：有限 Blaschke 插值给出有界单位 Bézout 解，Carleson 装填与双曲导数界导出 Carleson–Newman 分解；解析拟共形解的局部 Stoïlow 分解则写成 $f = F compose rho$，其中 $F$ 全纯。
