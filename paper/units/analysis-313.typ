== 平面 Green 公式、退化算子与层位势

把平面等同于 $bb(C)$，并设 $F$ 为实 Banach 空间。

#definition[平面环量、旋度与通量][设 $P, Q, X, Y : bb(C) -> F$，曲线 $gamma$ 写作 $gamma(t) = x(t) + i y(t)$。环量被积函数为 $x'(t) P(gamma(t)) + y'(t) Q(gamma(t))$，旋度为 $partial_x Q - partial_y P$；外通量 1-形式为 $X dif y - Y dif x$，沿 $gamma$ 的外通量被积函数为 $X(gamma(t)) y'(t) - Y(gamma(t)) x'(t)$，散度为 $partial_x X + partial_y Y$。]

这些运算与连续线性映射相容，并满足 Leibniz 法则；实值向量场的散度等于其 Fréchet 导数的迹。记 $w_gamma$ 为闭曲线 $gamma$ 的绕数。

#theorem[绕数加权的 Green 公式][设 $U subset bb(C)$ 为开 $C^1$ 域，$gamma$ 为闭绝对连续曲线且在 $U$ 外的绕数为零，$P, Q : bb(C) -> F$ 在 $U$ 上为 $C^1$。则 $ integral_a^b lr((x'(t) P(gamma(t)) + y'(t) Q(gamma(t)))) dif t = integral.double_U w_gamma (partial_x Q - partial_y P) dif x dif y $。对有限 $bb(Z)$-加权曲线族与零同调闭链同样成立；若向量场在整个平面上为 $C^1$，则绕数条件可以去掉。]

#proof[在 $U$ 的光滑逼近上对带权区域应用经典 Green 公式，并以绝对连续曲线的逼近及绕数的局部常值性取极限；一般值域的情形由连续线性泛函的作用与对偶性得到。]

取 $F = bb(C)$ 并令 $f = P + i Q$，上式成为复 Green–Stokes 公式 $ integral.cont_gamma f dif z = 2 i integral.double_U w_gamma overline(partial) f dif x dif y $；全纯函数沿闭曲线的积分为零，而在曲线外的点处得到 Cauchy–Pompeiu 表示，全纯时即退化为 Cauchy 积分公式。

#theorem[星凸域上的 Poincaré 引理][设 $U subset bb(C)$ 为关于 $z_0$ 星凸的开集，$P, Q$ 在 $U$ 上为 $C^1$。则以下条件等价：$P dif x + Q dif y$ 在 $U$ 上有势函数；沿 $U$ 中任意闭绝对连续曲线的环量为零；在 $U$ 上处处有 $partial_x Q = partial_y P$；沿 $U$ 中任意正向圆周的环量为零。]

#proof[沿直线段 $[z_0, z]$ 作径向积分定义势函数，对参数求导后用 $partial_x Q = partial_y P$ 消去交叉项；反向推论则由恰当形式的环量与路径无关得到。]

恰当形式沿曲线的积分只依赖端点，因而闭形式在同伦与同调变形下环量不变，零同调闭曲线上的环量为零。星凸性不可去掉：穿孔平面上的角形式 $-y/(x^2+y^2) dif x + x/(x^2+y^2) dif y$ 是闭的，但绕任一圆周的环量为 $2 pi$。

#theorem[平面 Green 恒等式][设 $U$ 为开域，$u, v in C^2(U; bb(R))$，$gamma$ 为闭绝对连续曲线且在 $U$ 外的绕数为零。则 $ integral_a^b v(gamma(t)) lr(chevron.l nabla u(gamma(t)), -i gamma'(t) chevron.r) dif t = integral.double_U w_gamma lr((v Delta u + lr(chevron.l nabla v, nabla u chevron.r))) dif x dif y $。]

#proof[把向量场 $v nabla u$ 代入绕数加权的 Green 公式，并注意外法向与 $-i gamma'$ 的对应；交换 $u, v$ 后相减即得第二恒等式。]

于是调和函数的法向通量守恒，第二恒等式给出 Green 第三恒等式及其边界层表示；在 Jordan 域上，边界取常值的调和函数恒为常数。

对实矩阵 $M$，记 $tau_+(M)$ 与 $tau_-(M)$ 为其对称部分特征值的正部与负部之和。Pucci 极值算子由二者线性表出，而 $tau_+(M) + tau_-(M)$ 等于 $M$ 的核范数；对任一子空间 $V$ 的正交投影 $P_V$，子空间迹满足 $-tau_-(M) <= op("tr")(P_V M) <= tau_+(M)$，且两端可由子空间逼近达到。

在 $bb(R)^(N_1) times bb(R)^(N_2)$ 上固定 $s >= 0$，Grushin 算子为 $Delta_s u = Delta_x u + norm(x)^(2 s) Delta_y u$，其各向异性伸缩为 $delta_r (x, y) = (r x, r^(1+s) y)$，齐次维数为 $N_s = N_1 + (1 + s) N_2$，齐次规范为 $norm((x, y))_s = (norm(x)^(2(s+1)) + norm(y)^2)^(1/(2(s+1)))$。

#theorem[Grushin 算子的齐次性与极值原理][$Delta_s$ 与 $norm(nabla_s u)^2$ 关于 $delta_r$ 均为二次齐次，且 $ integral f(delta_r z) dif z = r^(-N_s) integral f(z) dif z $；乘积法则 $ Delta_s (u v) = u Delta_s v + 2 lr(chevron.l nabla_s u, nabla_s v chevron.r) + v Delta_s u $ 成立；若 $u$ 在内点 $z_0$ 处二阶可微并取局部极大值，则 $Delta_s u(z_0) <= 0$。]

#proof[齐次性由链式法则及伸缩下 $norm(r x)^(2s) = r^(2s) norm(x)^(2s)$ 得到；极值原理把 $Delta_s$ 写成水平方向二阶导数与 $norm(x)^(2s)$ 加权的竖直方向二阶导数之和，在极大点处每一项均非正。]

当 $s = 0$ 时 $Delta_s$ 退化为欧氏 Laplace 算子，而在 $norm(y)^2$ 上有 $Delta_s = 2 N_2 norm(x)^(2s)$，沿退化轨迹 $x = 0$ 为零。

对屏蔽 Poisson 算子 $-Delta + I$，平面基本解为 $G(x) = (2 pi)^(-1) K_0(norm(x))$，其在上半平面 $Pi$ 的齐次 Dirichlet Green 函数为 $G_Pi (x, y) = G(x - y) - G(x^* - y)$，其中 $x^*$ 为关于水平轴的反射。相应的势与动能泛函在 $omega in L^1(Pi) inter L^2(Pi)$ 上满足由 $norm(omega)_1^(1/2) norm(omega)_2^(1/2)$ 给出的统一界，边界迹为零，并在无穷远处衰减；经奇延拓后它可写成全平面上的 Bessel 核卷积，并获得 $W^(2,q)$ 正则性。

设 $n >= 3$，$Omega subset bb(R)^n$ 为有界 $C^(1,alpha)$ 域，$0 < alpha < 1$。记 $s_n$ 为单位球面的面积，$S_n(x) = norm(x)^(2-n) / ((2-n) s_n)$ 为 Laplace 算子的基本解。单层位势为 $v_Omega[mu](x) = integral_(partial Omega) S_n(x - y) mu(y) dif sigma_y$，双层位势为 $w_Omega[mu](x) = - integral_(partial Omega) nu_Omega(y) dot nabla S_n(x - y) mu(y) dif sigma_y$，二者的边界迹分别记为 $V_Omega$ 与 $W_(partial Omega)$。

#theorem[层位势的 Schauder 理论与 Fredholm 择一][单层位势把 $C^(0,alpha)(partial Omega)$ 连续地映入 $C^(1,alpha)$ 调和函数空间，且 $V_Omega : C^(0,alpha)(partial Omega) -> C^(1,alpha)(partial Omega)$ 为同构；双层位势在内部满足 Schauder 正则性与法向导数的跃变关系，$W_(partial Omega)$ 在 $C^(1,alpha)(partial Omega)$ 上紧；若 $Omega$ 及其外部均连通，则 $1/2 I + W_(partial Omega)$ 是 $C^(1,alpha)(partial Omega)$ 上的自同构。]

#proof[用边界上的奇异积分估计与冻结系数法得到 Schauder 估计和紧性；跃变关系与 Green 表示由 Green 恒等式和立体角积分给出；Fredholm 性质则由紧性结合内部与外部 Dirichlet 唯一性得到。]

作为自由边界问题的例子，拟静态液滴模型在光滑连通有界初值域上有短时间经典解，且公共初值域上的解唯一。单位球上的扭转函数给出边界梯度模 $r_n = (n I_n)^(-1)$，其中 $I_n = integral_(B_1) (1 - norm(x)^2) / (2 n) dif x$；速度律满足 $F(r_n) = 0$ 时常值族是解，而 $F(r_n) != 0$ 时不是，说明该条件不可去。
