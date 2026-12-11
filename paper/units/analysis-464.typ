== 球面平均、显式解与运动点源的势

设 $E$ 为 $d$ 维实内积空间，$d >= 1$，$F$ 为实 Banach 空间。对 $f : E -> F$、半径 $r in bb(R)$ 与球心 $x in E$，令 $M_f(r, x)$ 表示函数 $theta |-> f(x + r theta)$ 在单位球面上关于球面测度的归一化平均，称为 $f$ 在球心 $x$、半径 $r$ 处的球面平均；相应地，$R_f(r,x)$ 是 $theta |-> D f(x + r theta)(theta)$ 的同一平均，它正是 $M_f$ 关于半径的导数。球面平均在正交变换下不变，关于半径为偶函数，而 $R_f$ 关于半径为奇函数；$M_f(0,x) = f(x)$，$R_f(0,x) = 0$，常值函数的球面平均仍为该常值。若 $f in C^k(E,F)$，则 $(r,x) |-> M_f(r,x)$ 属于 $C^k(bb(R) times E, F)$。维数为零时单位球面为空，球面平均恒等于零。

#definition[球面 Helmholtz 特征函数][令 $phi(x)$ 为函数 $theta |-> op("exp")(chevron.l x, theta chevron.r)$ 在单位球面上关于球面测度的归一化平均，并记 $phi_lambda(x) = phi(lambda x)$。]

函数 $phi$ 满足修正的 Helmholtz 方程 $Delta phi(x) = phi(x)$，其缩放 $phi_lambda$ 满足 $Delta phi_lambda(x) = lambda^2 phi_lambda(x)$。它正交不变、实解析且任意阶光滑，并满足双向估计 $1 <= phi(x) <= op("exp")(norm(x))$；一维时 $phi(x) = op("cosh")(x_1)$。此外有 Yordanov–Zhang 型的双边渐近界，以及常数只依赖于 $d$ 与 $theta$ 的尺度不变 $L^theta$ 积分界。

#lemma[欧氏达布方程][若 $f in C^2(E,F)$，则 $Delta_x M_f(r,x) = M_(Delta f)(r,x)$，并且对一切 $r != 0$ 有
$ partial_r^2 M_f(r,x) + frac(d-1, r) partial_r M_f(r,x) = M_(Delta f)(r,x) $；
去奇异形式 $ r partial_r^2 M_f(r,x) + (d-1) partial_r M_f(r,x) = r M_(Delta f)(r,x) $ 对包括 $r = 0$ 在内的一切 $r$ 成立。]

#proof[在球坐标下把拉普拉斯算子分解为径向部分与球面部分，并逐点对半径求导即可。$r = 0$ 处的情形由 $M_f$ 的偶对称性与 $R_f$ 的奇对称性取极限得到。]

三维时达布方程化为 $partial_r^2 (r M_f(r,x)) = r M_(Delta f)(r,x)$，这给出波动方程的显式解。

#theorem[三维波动方程的 Kirchhoff 解][设 $d = 3$，$f in C^3(E,F)$，$g in C^2(E,F)$，并令
$ u(tau, x) = partial_tau lr(( (tau - tau_0) M_f(tau - tau_0, x) )) + (tau - tau_0) M_g(tau - tau_0, x) $。
则 $partial_tau^2 u - Delta_x u = 0$ 在 $bb(R) times E$ 上处处成立，且 $u(tau_0, x) = f(x)$，$partial_tau u(tau_0, x) = g(x)$。当 $tau_0 < tau$ 时，$u(tau,x)$ 等于球面 $S(x, tau - tau_0)$ 上的曲面积分
$ frac(1, 4 pi (tau - tau_0)^2) integral_(S(x, tau - tau_0)) lr(( f(y) + (tau - tau_0) D f(y)lr(( frac(y - x, norm(y - x)) )) + (tau - tau_0) g(y) )) dif S_y $。]

#proof[对 $tau$ 求导两次并代入三维达布方程即得方程本身；初值由 $M_f(0,x) = f(x)$ 与 $R_f(0,x) = 0$ 得到。曲面表示是在球面平均中作代换 $y = x + r theta$。]

#corollary[Huygens 原理与紧支集衰减][若 $f$ 与 $g$ 的支集都含于以 $x_0$ 为心、半径 $R$ 的闭球，则当球面 $S(x, abs(tau - tau_0))$ 与该闭球不交时 $u(tau,x) = 0$；特别地，在光锥内部 $abs(tau - tau_0) > norm(x - x_0) + R$ 与光锥外部 $abs(tau - tau_0) < norm(x - x_0) - R$ 都有 $u(tau,x) = 0$。若 $f$ 与 $g$ 一致有界，则 $norm(u(tau,x)) = O(abs(tau - tau_0)^(-1))$。]

二维时把初值沿第三坐标常值延拓，三维 Kirchhoff 解便退化为平面 Poisson 公式
$ P_(f,g)(t,x) = frac(1, 2 pi) integral_(norm(xi) < 1) frac(f(x + t xi) + t D f(x + t xi)(xi) + t g(x + t xi), sqrt(1 - norm(xi)^2)) dif xi $。
这一下降法同时说明初值的光滑性如何传递到解上。

#proposition[平面波动方程的 Poisson 解][设 $f in C^3(bb(R)^2,F)$，$g in C^2(bb(R)^2,F)$。则 $u(t,x) = P_(f,g)(t,x)$ 满足 $partial_t^2 u - Delta_x u = 0$，并取初值 $u(0,x) = f(x)$ 与 $partial_t u(0,x) = g(x)$。若 $f$ 与 $g$ 的支集含于以 $x_0$ 为心、半径 $R$ 的闭球，且 $abs(t) < norm(x - x_0) - R$，则 $u(t,x) = 0$。]

非齐次项的处理沿用同一思想。一维波动方程 $partial_t^2 u = partial_x^2 u + w$ 在零初值下的解由 Duhamel 算子
$ frac(1, 2) integral_0^t integral_(x - t + s)^(x + t - s) w(s,y) dif y dif s $
给出，一般初值的解是它与达朗贝尔公式之和。二维的对应算子由 Poisson 解对时间积分得到。两种情形都只依赖后向光锥上的源项，因而有唯一延拓与有限传播速度；连续源项给出 $C^1$ 解，且这一阶数是精确的。

点源的情形先由基本解给出。函数 $G_p(x,t) = bb(1)_(norm(x-p) <= t) norm(x-p)^(-1)$ 在三维时空中局部可积并在每个紧集上平方可积，它所定义的分布在过去半空间上为零、支集恰为实心前光锥，并满足 $ (partial_t^2 - Delta_x) G_p = 4 pi H(t) delta(x-p) $，其中 $H$ 为 Heaviside 分布。

#theorem[运动点源的 Liénard–Wiechert 势][设 $c > 0$，$b : bb(R) -> bb(R)^3$ 为 $C^1$ 曲线且 $norm(b') <= K < c$。对每个 $(x,t)$，方程 $r + norm(x - b(r))/c = t$ 有唯一解 $r = r(x,t)$，映射 $(x,t) |-> r(x,t)$ 联合 Lipschitz 且在世界线之外是 $C^1$ 的。记多普勒因子 $D(r) = 1 - chevron.l b'(r), x - b(r) chevron.r / (c norm(x - b(r)))$，并令
$ psi(x,t) = frac(lambda, 4 pi norm(x - b(r)) D(r)) $
当 $r >= 0$，否则取零。则 $psi$ 所定义的分布在过去半空间上为零，并且是方程
$ lr(( c^(-2) partial_t^2 - Delta_x )) psi = lambda H(t) delta(x - b(t)) $
在所有满足同一因果条件的分布中唯一的解。]

#proof[不动点映射 $s |-> t - norm(x - b(s))/c$ 以 $K/c$ 为压缩比，故推迟时刻存在唯一；势的积分表示代入波动算子后归约为沿世界线的点源。唯一性来自常速波动算子的因果唯一性，它由向后 Duhamel–Kirchhoff 试验函数解得到。]

洛伦兹几何一侧给出相应的能量结构。对符号为 $(-,+,dots,+)$ 的对偶度量，能量动量张量 $Q_(alpha beta)(v) = partial_alpha v partial_beta v - frac(1,2) g_(alpha beta) g^(gamma delta) partial_gamma v partial_delta v$ 满足散度形式的乘子恒等式，而能量密度符号在非零余向量上处处为正恰好等价于乘子为前向类时符号。在函数空间一侧，对 $1+3$ 维三次半线性方程，初值问题是在时空 Sobolev 空间 $cal(H)^s(Omega,T) = inter.big_(k=0)^s C^k([0,T]; H^(s-k)(Omega))$ 中表述的，其源到解映射在有界源球上具有局部适定性与线性增长稳定性。
