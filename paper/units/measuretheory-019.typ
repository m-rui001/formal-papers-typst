== 积分表示、容量积分与极坐标分解

设 $Omega$ 为集合，$H subset Omega -> bb(R)$ 为实值函数构成的实向量子空间。若 $f in H$ 时点态绝对值 $|f|$ 仍属于 $H$，则称 $H$ 为向量格。由 $H$ 中全体函数对 Borel $sigma$-代数的拉回生成的 $sigma$-代数记作 $sigma(H)$。

#definition[向量格上的 Daniell 积分][若 $H$ 为向量格，正线性泛函 $I : H -> bb(R)$ 满足：对每个点态递减且逐点收敛到 $0$ 的序列 $(u_n) subset H$，有 $I(u_n) -> 0$，则称 $I$ 为 $H$ 上的 Daniell 积分。]

#theorem[幺元 Daniell–Stone 表示定理][设向量格 $H$ 含常函数 $1$，$I$ 为 $H$ 上的 Daniell 积分。则存在 $(Omega, sigma(H))$ 上的测度 $mu$，使 $integral_Omega f dif mu = I(f)$ 对一切 $f in H$ 成立；每个这样的测度都满足 $mu(Omega) = I(1)$，而 $I(1) = 1$ 时可取概率测度。]

#proof[先用单调类论证把 $I$ 沿递增序列延拓到 $sigma(H)$ 上的非负可测函数，再用单调逼近得到可数可加测度；Dini 型控制保证延拓的良定义。]

该定理在有界连续函数空间 $C_b(X)$ 上有直接的形式：若 $X$ 为伪度量 Borel 空间，则有界连续函数生成的 $sigma$-代数就是 Borel $sigma$-代数，自上在 $0$ 处有序连续且满足 $I(1) = 1$ 的正线性泛函恰由概率测度的积分给出，而在有界连续函数上取值相同的两个有限 Borel 测度必相等。更一般地，对凸、单调且自上连续的泛函 $Psi : C_b(X) -> bb(R)$，有对偶表示 $Psi(f) = sup_mu (integral_X f dif mu - Psi^*(mu))$，其中 $Psi^*(mu) = sup_(f in C_b(X)) (integral_X f dif mu - Psi(f))$ 取遍有限 Borel 测度；次线性情形与两点最大值泛函是它的特例。连续性假设不可去：收敛序列空间上的极限泛函不是 Daniell 积分（由尾部示性函数见证），也不存在可数可加测度表示它；尾上确界泛函同样破坏对偶表示。

#definition[非对称 Choquet 积分][设 $nu$ 为 $Omega$ 上的实值集函数，$h : Omega -> bb(R)$ 可测，令上尾分布为 $T_nu(h)(t) = nu(lr(\{ omega | t < h(omega) \}))$。若 $T_nu(h)$ 在 $(0, infinity)$ 上 Lebesgue 可积，且 $t |-> T_nu(h)(t) - nu(Omega)$ 在 $(-infinity, 0)$ 上可积，则称 $h$ 关于 $nu$ 是 Choquet 可积的，并定义 $integral h dif nu = integral_0^infinity T_nu(h)(t) dif t + integral_(-infinity)^0 (T_nu(h)(t) - nu(Omega)) dif t$。]

#theorem[次可加性与控制收敛][设 $nu$ 单调且次模。若 $g, h$ 非负且 Choquet 可积，则 $g + h$ 亦可积且 $integral (g + h) dif nu <= integral g dif nu + integral h dif nu$。若 $nu$ 还次可加并自上连续，$h_n$ 逐点收敛于 $h$，且 $|h_n| <= g$，其中 $g$ Choquet 可积，则 $h$ 可积且 $integral h_n dif nu -> integral h dif nu$。]

#proof[对尾分布逐层使用次模性，把 $g + h$ 的上尾分布控制为 $g$ 与 $h$ 的上尾分布的平移之和；控制收敛则由单调逼近与嵌套示性函数之差的估计推出。]

次可加性对有下界及一般可积函数有相应变体，超模容量给出相反方向的不等式。取 $nu$ 为有限测度时，Choquet 可积性与 Bochner 可积性等价且两种积分相等；一般单调容量下还有非负性、正齐次性、平移公式，以及关于共轭容量与取负的对偶。次模性与次可加性都不可去：三点容量与 $bb(N)$ 上对有限集赋 $0$ 的容量给出反例。

正象限上的超球坐标由归纳方式给出：先取 $x_0 = r sin theta_0$，再以 $r cos theta_0$ 为新半径对余下的角参数化。

#theorem[正象限的超球坐标换元][映射 $(r, theta) |-> x$ 是 $(0, infinity) times (0, pi/2)^n$ 到 $(0, infinity)^(n+1)$ 的同胚，其坐标满足 $x_i = r sin theta_i product_(j < i) cos theta_j$（$i < n$）与 $x_n = r product_(j < n) cos theta_j$，Jacobi 密度为 $J_n(r, theta) = r^n product_(j < n) (cos theta_j)^(n - j - 1)$。因此对任意非负函数 $f$，
$ integral_((0, infinity)^(n+1)) f(x) dif x = integral_0^infinity integral_((0, pi/2)^n) f(x(r, theta)) J_n(r, theta) dif theta dif r $
并且对取值于任意实赋范空间的函数有同样的 Bochner 换元公式。]

平面积分几何中的若干核函数可以显式算出。主值反余切 $op("arccot")(u) = pi/2 - op("arctan")(u)$ 满足半角恒等式 $op("arccot")((2R + s)/sqrt(4R^2 - s^2)) = 1/2 op("arccos")(s/(2R))$（$0 < s < 2R$），由此得到圆盘弦长密度的三角闭式。方框上的对称距离积分与单点跨立积分分别为 $integral_(-L)^L integral_(-L)^L |t_1 - t_2| dif t_2 dif t_1 = 8/3 L^3$ 与 $2L(L^2 - s^2)$，半圆矩 $integral_0^R (R^2 - rho^2)^(3/2) dif rho = 3 pi/16 R^4$ 及其各阶变体同样有闭式。

最后考虑径向结构。设 $(X, mu)$ 为测度空间，$rho : X -> bb(R)$ 非负可测。所谓径向极分解，是指一族球面测度 $sigma_r$ 与 Jacobi 密度 $J(r, x)$，使 $integral_X g(rho(x)) psi(x) dif mu = integral_0^infinity g(r) (integral J(r, x) psi(x) dif sigma_r(x)) dif r$ 对非负的 $g, psi$ 成立；$W(r) = integral J(r, x) dif sigma_r(x)$ 称为径向权。由此定义径向 Hardy 算子 $H_rho f(x) = integral_(rho(z) <= rho(x)) f(z) dif mu$ 与其共轭 $H_rho^* f(x) = integral_(rho(x) < rho(z)) f(z) dif mu$。

#theorem[径向两权 Hardy 不等式][设 $(X, mu, rho)$ 具有径向极分解，$1 < p <= q < infinity$，$u, v$ 为权。若
$ B = sup_(R > 0) (integral_(rho > R) u dif mu)^(1/q) (integral_(rho <= R) v^(-1/(p-1)) dif mu)^(1 - 1/p) < infinity $
则 $H_rho : L^p(v) -> L^q(u)$ 有界；反之有界性蕴含 $B$ 有限，故 $B$ 是最佳常数。端点 $p = 1$、$1 <= q < infinity$ 的情形由含 $v^(-1)$ 本性上确界的常数刻画，共轭算子 $H_rho^*$ 有对应的充要条件。]

#proof[球面切片公式把积分化为关于半径的一维积分，再对半径的区间分解应用经典的 Bradley 两权 Hardy 定理；必要性由取半径区间的示性函数得到。]

典型的径向极分解包括：有限维实赋范空间上以任意点为中心的加性 Haar 测度的极分解；$bb(R)^d$ 上体积测度的极分解，其中取 $u(x) = norm(x)^(-(d+1))$、$v(x) = norm(x)^(-1/q)$ 时端点常数为 $op("vol")(S^(d-1))^(1/q)$，取 $p = q = 2$、$u(x) = norm(x)^(-(d+2))$、$v(x) = norm(x)^(d-2)$ 时 Bradley 常数为 $op("vol")(S^(d-1))/2$；齐次群上关于齐次拟范数的 Haar 测度的极分解，例如 Heisenberg 群上 Korányi 规范的径向权为 $r^3$ 乘以单位拟球面的测度；以及 Cartan–Hadamard 流形上黎曼体积测度关于基点的极分解，其径向权在常负曲率时具有显式表达式。
