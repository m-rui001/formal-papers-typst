== 圆盘上的 Biot–Savart 速度场与平面哈密顿系统的周期轨道

设 $D subset bb(C)$ 为以 $i$ 为心、半径 $1$ 的开圆盘，它在原点处与实轴相切。令 $rho(y) = -overline(y)$ 为关于竖直轴的反射，$J(y) = i + norm(y-i)^(-2) (y-i)$ 为关于 $partial D$ 的 Kelvin 反演。由镜像法，$D$ 的 Dirichlet Green 函数为
$ G(x,y) = frac(1, 4 pi) log frac(norm(x-y)^2, norm((y-i) overline(x-i) - 1)^2) $，
其符号约定为 $Delta_x G(x,y) = delta_y$。$G$ 关于 $x$ 的旋转梯度给出 Biot–Savart 核 $K(x,y)$。

对有界可测函数 $omega : D -> bb(R)$，Biot–Savart 速度场定义为
$ u(x) = integral_D omega(y) K(x,y) dif y $。

#theorem[速度场的性质][对任意有界可测的 $omega$，$u$ 在闭圆盘 $overline(D)$ 上连续，满足一致界 $norm(u(x)) <= 4 norm(omega)_infinity$ 以及对数 Lipschitz 估计。若 $omega$ 关于竖直轴为奇函数，则 $u(rho(x)) = rho(u(x))$，故 $u$ 的水平分量在对称轴上恒为零。又对每个内部源点 $y in D$，$K(dot, y)$ 在 $partial D$ 上与边界相切，因而 $u$ 在边界上亦处处相切。若 $omega$ 还局部 $alpha$-Hölder 连续（$alpha > 0$），则 $u in C^1(D)$，$op("div") u = 0$，且 $-op("curl") u = omega$；涡度依赖于时间且联合连续时，$u$ 的导数关于时空联合连续。]

#proof[镜像表示把核写成标准核与反演项之差，反演项在边界上抵消法向分量，一致界与正则性估计由对核的积分估计得到；奇涡度时把积分折叠到右半圆盘即得对称性。Hölder 情形下把核的导数分解为固定内球上的奇异积分与光滑余项，前者由圆盘上的 Gauss–Newton 恒等式 $integral_(B(x_0, r)) overline(x-y)^(-1) dif y = pi (x - x_0)$ 控制。]

转向平面哈密顿系统。设 $mu, epsilon in bb(R)$，$q > 0$，令 $P_q(x) = x abs(x)^(q-1)$，$Q(x) = -mu x + epsilon P_q(x)$，$U(x) = mu x^2 - frac(2 epsilon, q+1) abs(x)^(q+1)$，$E(x,y) = y^2 + U(x)$。系统 $x' = y$、$y' = Q(x)$ 与二阶方程 $w'' + mu w = epsilon w abs(w)^(q-1)$ 彼此等价，其中 $P_q$ 严格递增且连续，$U$ 处处可微并满足 $U' = -2 Q$。

#lemma[能量守恒与唯一性][当 $q>0$ 时，沿任意经典解能量 $E(x(t), y(t))$ 守恒，因而成立轨道方程 $y^2 = E - U(x)$。当 $1<q$ 时 $Q$ 局部 Lipschitz，初值问题的解整体唯一；当 $0<q<1$ 时 $Q$ 在原点不可微，但沿避开原点的轨道仍唯一。]

能量守恒把运动化为求积。对保守方程 $w'' = Q(w)$ 与能量 $E$，时间积分为 $ I(x) = integral_a^x frac(1, sqrt(E-U(u))) dif u $；在速度恒正的区间上 $I(w(t))$ 随时间线性增长，故反演 $I$ 即得解。在单转折点处被积函数可积，两个转折点之间的解于是延拓为周期解，最小正周期为 $2 T$；在退化端点处，若 $E-U(u) <= C (c-u)^2$，则 $I(x) -> infinity$，反演给出连接 $-c$ 与 $c$ 的异宿轨道。两种情形下，同一能量且进入相应区间的整体解都等于所构造解的时间平移或其时间反演，无需假设 $Q$ 满足 Lipschitz 条件。

在次线性聚焦情形 $epsilon = 1$、$mu > 0$、$0<q<1$，令 $omega = frac(1-q, 2) sqrt(mu)$，$x_* = (frac(q+1, 2) mu)^(1/(q-1))$，则
$ w_0(t) = x_* abs(sin(omega t))^(2/(1-q)) $
是非负的整体 $C^2$ 零能解，最小正周期为 $T_0 = 2 pi / omega$；把绝对值换成带符号幂即得变号解。零能周期解在单个拱上由拱长唯一确定，但当周期大于 $T_0$ 时，在每个拱后拼接长度 $T - T_0$ 的零段仍得到整体 $C^2$ 解。

与轨道形状相配的是绕数理论。对避开点 $S$ 的连续平面曲线，存在整体连续的极角提升 $theta$，沿可微曲线有
$ theta'(t) = frac((gamma(t)-S)_1 gamma'(t)_2 - (gamma(t)-S)_2 gamma'(t)_1, norm(gamma(t)-S)^2) $。
对周期曲线，$theta(t+tau) = theta(t) + 2 pi d$，其中 $d$ 是相应环路的度数；若叉积恒正，则 $theta$ 严格递增，旋转数由 $theta$ 的增长刻画。

周期函数的单调性由势阱的高阶导数控制。设 $W$ 是非退化中心 $v_0$ 附近的 $C^3$ 势阱，并令 $N(v) = 6 W(v) W''(v)^2 - 3 W'(v)^2 W''(v) - 2 W(v) W'(v) W'''(v)$。引入带符号平方根坐标 $u(v) = "sgn"(v-v_0) sqrt(W(v))$ 及其反函数 $g$，周期可写成无奇性的三角积分
$ T(E) = sqrt(2) integral_(-pi/2)^(pi/2) g'(sqrt(E) sin theta) dif theta $，
且当 $E -> 0^+$ 时 $T(E) -> 2 pi / sqrt(W''(v_0))$。

#theorem[周期函数的单调性判别][若在势阱内除去中心处恒有 $N(v) > 0$，则周期函数关于能量严格递增；若 $N<0$，则严格递减。特别地，若 $W''>0$ 且四阶量 $5 W'''^2 - 3 W'' W''''$ 在势阱上为正，则周期严格递增；该量为负时结论相反。]

#proof[周期关于能量的导数可表为 $g''$ 在正弦参数下的积分，而 $g''$ 是 $N$ 经 $g$ 拉回的两倍；四阶条件通过直接比较把 $N$ 的符号归结为四阶量的符号。]

可分离系统 $x' = -s G'(y)$、$y' = s F'(x)$ 的周期为
$ T(E) = frac(1, 2) integral_0^(2 pi) g_1'(sqrt(E) cos theta) g_2'(sqrt(E) sin theta) dif theta $，
小振动极限为 $2 pi / sqrt(F''(x_0) G''(y_0))$。两个势阱都满足四阶正条件时周期严格递增；此时角坐标的反演给出显式的整体周期轨道，其最小正周期即 $T(E)$。

回到带符号幂势。变号轨道的时间映射 $ T(X) = 4 integral_0^X frac(1, sqrt(U(X)-U(x))) dif x $ 在 $epsilon(q-1)<0$ 时严格递减，转折点关于初速度的对应在各类势阱几何中都是同胚。正轨道情形中，转折分支 $y(s) < c < z(s)$ 围绕 $c = abs(mu)^(1/(q-1))$，并成立分离不等式
$ y''(s) < -frac(2 U'''(c), 3 U''(c)^2) < z''(s) $，
由此
$ T'(s) = 2 integral_0^1 frac((z''(s t) - y''(s t)) t, sqrt(1-t^2)) dif t > 0 $。
端点极限给出精确值域：次线性聚焦时两端分别为 $2 pi / sqrt(mu(1-q))$ 与 $2 pi / ((1-q) sqrt(mu))$，超线性散焦时为 $(2 pi / sqrt(-mu(q-1)), infinity)$。

#theorem[常解与周期解的分类][设 $epsilon$ 取值 $1$ 或 $-1$，$q>0$ 且 $q != 1$。常解恰为零解，以及在 $epsilon mu > 0$ 时的一对非零平衡点 $c$ 与 $-c$。聚焦情形下只要 $mu <= 1$，所有 $2 pi$-周期经典解都是常解。对每个整数 $k >= 1$，方程 $T = 2 pi / k$ 的可解性由参数区间确定：例如 $epsilon = -1$、$1<q$、$mu > 0$ 的变号轨道当且仅当 $sqrt(mu) < k$ 时存在唯一解，$mu = 0$ 时对每个 $k$ 都有唯一解。]

周期理论可直接用于两点 Dirichlet 半波：$q>1$ 时半波零点有限，模式数由区间长度唯一确定，各阶幂矩可由重标度核 $ K_p(sigma,t) = 1 - t^2 + frac(sigma, p^*) (1 - t^(2 p^*)) $ 表示。记 $ V_p(sigma) = abs(sigma)^(p-1) integral_0^1 frac(t^2, sqrt(K_p(sigma,t))) dif t $，则 $p >= 3/2$ 时 $V_p$ 在 $lr([0, infinity))$ 上严格递增，$1<p<3/2$ 时单调性失效。

等时势可由对合刻画。设 $H$ 是原点邻域上 $C^1$ 的对合，$H(0)=0$，$H'(0)=-1$，则 $ V(x) = frac(omega^2, 8) (x - H(x))^2 $ 的闭轨道周期恒为 $2 pi / omega$；反之，周期恒定的 $C^3$ 势阱在原点邻域内必具有这种形式。取 $H(x) = -x$ 回到谐振子，取 $H(x) = -x/(1+a x)$ 得到非线性的等时势。对数势阱 $W(x) = frac(a K, r) log(1 + e^(r x)) - b x$ 的四阶量 $5 W'''^2 - 3 W'' W''''$ 可分解为 $2 a^2 r^4 K^2 p^2 (1-p)^2 (1 - p(1-p))$，其中 $p = (1 + e^(-r x))^(-1)$，故恒正。
