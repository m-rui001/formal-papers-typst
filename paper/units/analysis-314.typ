== 热核、热多项式与粘性解

设 $E$ 为 $n$ 维实内积空间，记高斯热核为 $K_t(x) = (4 pi t)^(-n/2) exp(-norm(x)^2/(4t))$，其中 $t>0$。在二维情形，径向函数的积分化为 $integral_E g(norm(x)) dif x = 2 pi integral_0^infinity r g(r) dif r$；再作代换 $rho = r^2$，便得到高斯权与拉普拉斯权之间的转换
$ integral_E exp(-norm(x)^2/(4t)) h(norm(x)) dif x = pi integral_0^infinity exp(-rho/(4t)) h(sqrt(rho)) dif rho , $
且两种权下的可积性彼此等价。特别地，若 $E$ 的实维数为 $2$，$t>0$，$R>=0$，则中心开圆盘上的热核质量可以精确求出：
$ integral_(norm(x)<R) K_t(x) dif x = 1 - exp(-R^2/(4t)) . $

对非负可积函数 $u$，圆盘质量给出卷积 $K_t * u$ 的径向表示；把空间分成以 $x$ 为心、半径为 $R$ 的圆盘及其补集，可得两段估计：若 $norm(u)<=M_1$ 在该圆盘上成立，$norm(u)<=M_2$ 在其补集上成立，则
$ norm((K_t * u)(x)) <= (1 - exp(-R^2/(4t))) M_1 + exp(-R^2/(4t)) M_2 , $
非负情形还有由圆盘质量给出的下界，以及圆盘上取 $L^infinity$ 界、补集上取 $L^1$ 界的变体。热核本身的光滑化效应是精确的：
$ D K_t(x)(v) = -(2t)^(-1) K_t(x) chevron.l x, v chevron.r , quad norm(D K_t(x)) = (2t)^(-1) norm(x) K_t(x) , $
并且 $integral_E K_t(x)^q dif x = q^(-n/2) (4 pi t)^(-n(q-1)/2)$。由此得到尖锐的光滑化估计
$ norm(K_t * f)_infinity <= q^(-n/(2q)) (4 pi t)^(-n/(2p)) norm(f)_p , $
其中 $1<p<infinity$，$q$ 为共轭指数；$L^1$ 与 $L^infinity$ 的相应情形作为变体成立。径向递减的非负函数与热核卷积后仍径向递减，并在原点取得最大值。

#definition[Appell–Rosenbloom–Widder 热多项式][设 $a in bb(R)$。一维热生成函数为 $g(x,t,z;a) = exp(x z + t a^2 z^2)$，第 $n$ 个热多项式为
$ v_n(x,t;a) = sum_(m=0)^(floor(n/2)) frac(a^(2m) n!, m! (n-2m)!) x^(n-2m) t^m . $]

生成函数本身满足热方程，且 $sum_(n=0)^infinity v_n(x,t;a) z^n / n! = g(x,t,z;a)$。热多项式满足三项递推 $v_(n+2) = x v_(n+1) + 2(n+1) a^2 t v_n$、Appell 型求导关系 $partial_x v_(n+1) = (n+1) v_n$ 与 $partial_t v_(n+2) = a^2 (n+2)(n+1) v_n$，因而每个 $v_n$ 都是热方程 $partial_t v_n = a^2 partial_x^2 v_n$ 的解；此外还有 $v_2 = x^2 + 2 a^2 t$、标度恒等式 $v_n(x,t;a) = v_n(x, a^2 t; 1)$、空间奇偶性、第一象限上的非负性、模估计 $abs(v_n(x,t;a)) <= v_n(abs(x), abs(t); a)$，以及 $t<0$ 时与概率论 Hermite 多项式的对应。有限线性组合 $sum_(n=0)^N c_n v_n$ 在 $t=0$ 处退化为普通多项式 $sum_(n=0)^N c_n x^n$，并保持热方程与求导的线性性。

#theorem[热多项式级数的光滑性与唯一性][设 $a != 0$，$t_0>0$，系数满足 $abs(b_n) <= C (e/(2 n a^2 t_0))^(n/2)$（$n>=1$）。则 $U(x,t) = sum_(n=0)^infinity b_n v_n(x,t;a)$ 在带域 $bb(R) times (-t_0, t_0)$ 上处处收敛，各阶空间导数可逐项求导，且在每个紧子矩形上一致收敛；因此 $U$ 在该带域上光滑并满足 $partial_t U = a^2 partial_x^2 U$。若两个这样的级数在 $t=0$ 的某个非退化区间上取值相同，则其系数逐项相同。]

#proof[正射线上的柯西估计 $v_n(abs(x),abs(t);a) z^n / n! <= exp(abs(x) z + abs(t) a^2 z^2)$ 与阶乘上界 $n! <= e n (n/e)^n$ 给出可求和的定量控制子，由 Weierstrass 判别法得到紧集上各阶导数的一致收敛；唯一性则由 $t=0$ 处退化为幂级数及解析函数的恒等性得到。]

接着考虑双线性算子。沿方向 $v$ 的直线导数记作 $D_v$；在开集上对 $C^k$ 函数，方向表的任意置换不改变迭代方向导数，且它与 $k$ 阶 Fréchet 导数在相应方向上的取值一致，坐标方向的情形以及与坐标导数的相容性一并成立。

#definition[有限阶 Hirota 双线性算子][设 $L = (v_1, dots, v_k)$ 为实赋范空间中的方向表。归纳地令 $D_emptyset(f dot g)(p) = f(p) g(p)$，并令
$ D_(v, L)(f dot g)(p) = D_L((D_v f) dot g)(p) - D_L(f dot (D_v g))(p) . $]

该算子可展开为对方向表的所有子表求和，低阶情形给出熟知的显式公式；在适当的光滑性假设下，它关于两个变元是双线性的、平移等变的，并满足交换奇偶律 $D_L(g dot f) = (-1)^(|L|) D_L(f dot g)$，故奇数阶时 $D_L(xi dot xi)$ 恒为零。它也可表示为平移切片上的混合坐标导数，从而在 $C^(|L|)$ 假设下与方向表的排列无关。对仿射指数函数有
$ D_L(e^(ell_1 + c_1) dot e^(ell_2 + c_2))(p) = product_(v in L) (ell_1(v) - ell_2(v)) e^(ell_1(p) + c_1 + ell_2(p) + c_2) . $
在正性区域上，二阶对数恒等式为 $D_(u,v)(xi dot xi)(p) / (2 xi(p)^2) = D_(u,v)(log xi)(p)$，四阶情形则多出 Bell 型修正项 $6 D_(u,u)(log xi)(p) D_(u,v)(log xi)(p)$，五阶的势函数约化及其坐标特例同样成立。

空间均匀 Boltzmann 方程的弱形式建立在速度空间 $bb(R)^3$ 上：取多项式权 $w_p(v) = (1 + norm(v)^2)^(p/2)$ 得到加权空间 $L^1_p$，并定义动能 $E(f) = integral norm(v)^2 f(v) dif v$ 与熵泛函 $H(f) = integral f(v) log f(v) dif v$。碰撞核取因子化形式 $B_(gamma, b)(r,u) = r^gamma b(u)$，并区分带截断的硬势类、非截断硬势类与一致强制类；碰撞后速度在球面表示下为 $v' = (v + v_*) / 2 + norm(v - v_*) / 2 sigma$，$v'_* = (v + v_*) / 2 - norm(v - v_*) / 2 sigma$。弱解由对有界 $C^1$ 试验函数的球面配对定义，并附带能量守恒、熵单调性以及在 $C([0,infinity); L^1_2)$ 或 $L^infinity([0,infinity); L^1_q)$ 中的解类。

三维向量场的分解基于库仑势 $G_3 * f (x) = integral_(bb(R)^3) f(y) / (4 pi norm(x-y)) dif y$。它具有平移不变性，并给出带无穷远衰减的 Poisson 方程解的唯一性；调和的 $L^q$ 场（$1<=q<infinity$）恒为零。

#theorem[三维 Helmholtz–Hodge 分解与 Biot–Savart 还原][设 $F$ 为紧支的 $C^2$ 向量场，令 $Phi = G_3 * op("div") F$，$A = G_3 * op("curl") F$，则 $F = -nabla Phi + op("curl") A$；正号公式 $F = nabla Phi + op("curl") A$ 成立当且仅当 $op("div") F$ 恒为零。若 $F$ 无散，则 Biot–Savart 算子 $cal(B)(F) = op("curl")(G_3 * F)$ 满足 $cal(B)(op("curl") F) = F$，更一般地对任意 $k$ 有 $cal(B)^k (op("curl")^k F) = F$。]

最后考虑一阶 Hamilton–Jacobi 方程的粘性解。记 $L$ 为 Hamilton 量 $H$ 的 Legendre–Fenchel 共轭，定义演化算子 $Q_t G(x) = inf_y (G(y) + t L((x-y)/t))$（$t>0$），并令 $Q_0 G = G$。

#theorem[演化型 Hopf–Lax 半群][设 $E$ 为有限维实内积空间，$H$ 连续、凸且超线性，$G$ 为 Lipschitz 常数是 $M$ 的初值。则对 $s,h>=0$ 有动态规划原理 $Q_(s+h) G = Q_h (Q_s G)$；每个 $Q_t G$ 仍以 $M$ 为 Lipschitz 常数；存在只依赖于 $M$ 与 $L$ 的常数 $C_0$ 使 $abs(Q_t G(x) - G(x)) <= C_0 t$ 且 $abs(Q_(t+h) G(x) - Q_t G(x)) <= C_0 h$。此外 $u(t,x) = Q_t G(x)$ 是初值问题 $partial_t u + H(nabla_x u) = 0$、$u(0, dot) = G$ 的粘性解。]

一维热方程的解在空间变量上总是实解析的：开柱体上连续的粘性解以及经典解，在每个固定时刻都关于空间变量实解析。设 $s$ 在 $[0,T]$ 上连续且严格为正，考察移动区域 $lr(\{ (x,t) | 0<t<T, 0<x<s(t) \})$。若热方程的解在该区域上连续到闭区域，并在侧边界上连同法向导数同时消失，则解恒为零；把这一结论用于两个解之差即得唯一性。侧边界上的法向条件不可省略，否则反例存在。
