== 周期色散方程、周期光栅边值问题与二维趋化方程

设 $T>0$。周期函数上的积分演算由分部积分及其高阶形式支配。

#lemma[周期分部积分][若 $f,g$ 均为 $T$-周期的 $C^1$ 实函数，则
$ integral_0^T f'(x) dif x = 0, quad integral_0^T f(x) g'(x) dif x = - integral_0^T f'(x) g(x) dif x. $]

#proof[周期性与连续性使端点项相消；把一个导数移到另一因子上时符号改变，对各阶导数反复施行即得高阶形式。]

由此可得各种消失型恒等式：$integral_0^T f^n f' dif x = 0$，$integral_0^T f^((k)) f^((k+1)) dif x = 0$，以及对 $C^3$ 的周期函数
$ integral_0^T (f')^2 f''' dif x = -2 integral_0^T f' (f'')^2 dif x, quad integral_0^T f f'' f''' dif x = -frac(1,2) integral_0^T f' (f'')^2 dif x. $
若 $G(s,x)$ 对参数与空间变量均连续可微，则可在周期积分号下对参数求导；特别地，当参数导数是某个周期函数的空间导数时，积分与参数无关。

一维环面上的显式 Sobolev 嵌入给出点值控制。

#theorem[周期 Sobolev 不等式][对 $mu>0$ 与任意 $C^1$ 的 $T$-周期函数 $f$，有
$ f(x)^2 <= lr((frac(1,T) + frac(1,sqrt(mu)))) integral_0^T lr((f(y)^2 + mu f'(y)^2)) dif y. $
对 $C^2$ 的周期函数，$abs(f(x))$ 由 $integral_0^T (f^2 + (f'')^2) dif y$ 线性控制。]

#proof[由周期情形下的基本定理与 Cauchy--Schwarz 不等式分别估计函数的增量与均值，再对 $f^2$ 与 $f'$ 平方加权即得。]

利用一阶方程的周期格林函数，可以显式构造色散算子的预解式。设 $zeta in bb(C)$ 且 $op("Re") zeta != 0$，令
$ (zeta - partial_x)^(-1) f (x) = frac(e^(zeta x), 1 - e^(-zeta T)) integral_x^(x+T) e^(-zeta y) f(y) dif y. $
它是 $T$-周期函数，求导得 $u' = zeta u - f$，并且把 $C^n$ 的周期函数映为 $C^(n+1)$ 的周期函数。取 $r = 1/sqrt(mu)$ 并复合 $r$ 与 $-r$ 两侧的一阶预解式，得到 Helmholtz 逆 $(1 - mu partial_x^2)^(-1)$；它满足 $u - mu u'' = f$，在周期 $C^2$ 解中唯一，并提升两阶正则性。同理由四次因式分解可得 $(1 + partial_x^4)^(-1)$，它提升四阶正则性且解唯一。这些预解式在周期有界连续函数空间上有界，故通量算子 $partial_x (1 - mu partial_x^2)^(-1)$ 与 $partial_x (1 + partial_x^4)^(-1)$ 是有界线性算子。预解式与参数的光滑依赖使光滑化自举成为可能，由此得到整体解。

#theorem[正则化色散方程的整体周期解][设 $mu>0$，$T>0$，$F$ 为光滑通量。对任意光滑的 $T$-周期初值 $u_0$，方程
$ (1 - mu partial_x^2) u_t + partial_x (F(u)) = 0 $
存在对所有时间光滑的空间周期解；对四阶方程 $(1 + partial_x^4) u_t + partial_x (F(u)) = 0$ 结论同样成立。]

#proof[把方程写成 $u_t = -P(F(u))$，其中 $P$ 为有界通量算子；在周期连续函数空间上用压缩映射得到局部解，再用预解式的光滑化效应逐阶提升空间正则性并延拓到任意长时间。]

空间常值解保持不变；对 Benjamin--Bona--Mahony 方程取 $u_0 = cos x$ 可得非平凡的非定常整体解。另有中心平衡点附近的可逆二阶自治方程 $w'' = G(w,w')$ 的小振幅实解析周期解存在性，其线性化满足 $partial_w G(0,0) = -omega^2$，$omega != 0$。

下面转向周期光栅。设周期为 $Lambda>0$，准动量为 $alpha$，波数为 $kappa$。第 $n$ 阶准周期切向波数为 $alpha_n = alpha + frac(2 pi, Lambda) n$，相应的 Rayleigh 纵向波数在 $abs(alpha_n) <= abs(kappa)$ 时为 $beta_n = sqrt(kappa^2 - alpha_n^2)$，否则为 $beta_n = i sqrt(alpha_n^2 - kappa^2)$，恒满足 $beta_n^2 = kappa^2 - alpha_n^2$。对 $u in H^(1/2)$，外域 Rayleigh 展开为
$ U(x,y) = sum_(n in bb(Z)) u_n e^(i alpha_n x + i beta_n (y-h)). $

#definition[外域 Dirichlet--Neumann 算子][外域 Dirichlet--Neumann 算子 $T : H^(1/2) -> H^(-1/2)$ 以 $i beta_n$ 为 Fourier 乘子，相应的边界形式为
$ b(u,v) = Lambda sum_(n in bb(Z)) (-i beta_n) u_n overline(v_n). $]

#proof[由色散关系可直接验证 $0 <= op("Re")(-i beta_n)$，即该形式实部非负；虚部恰为 $-Lambda sum_n op("Re")(beta_n) abs(u_n)^2$，即辐射损耗。]

展开式在上半平面光滑，逐项可求导并逐点满足 $Delta U + kappa^2 U = 0$；水平切片与 $e^(-i alpha_n x)$ 配对恢复 $Lambda u_n e^(i beta_n (y-h))$，因而给出 Parseval 恒等式、一致切片估计与切片唯一性。若所有传播模式消失，则展开式及其一阶偏导随高度指数衰减。截断胞腔 $Omega_h = lr(\{ (x,y) in bb(R)^2 | 0 < x < Lambda, f(x) < y < h \})$ 上的准周期 Sobolev 空间 $H^1_("qp")(Omega_h)$ 取光滑准周期核心函数的闭包；竖直方向的带状 Poincaré 不等式使全范数由梯度的 $L^2$ 范数控制，值映射 $H^1_("qp") arrow.r.hook L^2(Omega_h)$ 紧。配合 Green 恒等式、顶边界迹与外域形式，得到 Gårding--Fredholm 可解性。

#theorem[周期光栅边值问题的适定性][设 $Lambda>0$，$f$ 为 $C^2$ 的 $Lambda$-周期轮廓且 $f<h$，$kappa>0$，$alpha in bb(R)$。对任意顶边界数据 $rho in H^(-1/2)$，齐次 Dirichlet 条件下的准周期 Helmholtz 边值问题在 $H^1_("qp")(Omega_h)$ 中存在唯一变分解。]

#proof[齐次问题中取检验函数为解本身，由带状 Poincaré 不等式与外域形式的 accretivity 得解为零；存在性则由 Gårding 不等式与紧嵌入给出 Fredholm 择一，再由唯一性消去核。]

解可准周期地延拓到多个胞腔并与外域展开在 $y=h$ 处粘合，从而在内部实解析，并沿轮廓连续；经剪切坐标 $(x,y) mapsto (x,y-f(x))$ 拉平边界后可得 $W^(2,2)$ 边界正则性。

最后考虑平面上的抛物--椭圆 Patlak--Keller--Segel 方程组
$ partial_t n = Delta n - nabla dot (n nabla c), quad (-Delta) c = n. $
其趋化漂移核为 $-(2 pi norm(x)^2)^(-1) x$，$nabla c(x) = -(2 pi)^(-1) integral (x-y)/norm(x-y)^2 n(y) dif y$。热核散度算子满足 $abs(e^(tau Delta) op("div") F (x)) <= (4 pi tau^(3/2))^(-1) norm(F)_(L^1)$。Wei 的对称化热漂移核
$ K_sigma(u,v) = frac(lr(chevron.l p_sigma(u) u - p_sigma(v) v, u - v chevron.r), norm(u-v)^2) $
（对角线上取零）满足 $abs(K_sigma(u,v)) <= (2 pi sigma)^(-1)$，并有以 $frac(3,2)(p_sigma(u)+p_sigma(v))$ 为主的逐点下界；它使热散度趋化通量可写成二重积分，并在非负温和解上关于 $(tau,sigma,x)$ 联合连续。温和解在弱 $L^1$ 意义下连续，且当 $t -> 0^+$ 时 $p_(s-t) * n_t -> p_s * n_0$。

#theorem[临界质量二分性][对任意几乎处处非负的可积初值 $n_0$，存在极大非负温和解 $(T^*,n)$。总质量守恒，且 $t mapsto (p_(s-t) * n_t)(z)$ 在 $(0,min(s,T^*))$ 上单调并可微。进一步地，
$ T^* = infinity quad arrow.l.r.double quad integral n_0 dif x <= 8 pi. $
若初值质量严格大于 $8 pi$，则 $T^* < infinity$。]

#proof[极大解由局部存在性与延拓唯一性拼接而成。单调性不等式来自对称化核的下界与质量守恒：它给出超临界质量下某个二阶矩量的有限时间爆破，而次临界与临界质量下则给出整体存在性。]

零初值的唯一极大解为恒零解；质量恰为 $8 pi$ 的高斯初值 $8 pi p_1$ 亦有整体非负解。
