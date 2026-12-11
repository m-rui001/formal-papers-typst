== 等温管流、各向同性 Landau 方程、周期 Burgers 方程与 Kimura 扩散

#emph[等温可压缩管流。] 直径为 $D$ 的圆管截面积为 $pi D^2 / 4$，质量通量为 $phi = rho v pi D^2 / 4$。摩擦项中的带符号平方映射 $x |-> x abs(x)$ 严格单调，其奇逆与它构成 $bb(R)$ 上的保序同构。等温状态方程 $p = a^2 rho$（$a$ 为声速）是 $bb(R)$ 上的线性同构。以参考密度 $p_0 / a^2$、参考通量 $p_0 / a$、参考时间 $ell / a$ 作声学无量纲化，带量纲的方程组
$ partial_t rho + partial_x phi = 0, quad partial_x p = rho g_parallel - frac(lambda, 2 D) frac(phi abs(phi), rho), quad p = a^2 rho $
与无量纲形式以及平方密度 $rho^2$ 的形式三者互相等价。

#proposition[常数通量下的平方密度平衡][
设 $beta = - frac(2 ell g_parallel L, a^2)$ 为无量纲倾斜参数，$psi(beta) = frac(e^beta - 1, beta)$（约定 $psi(0) = 1$）为指数相对斜率；它严格为正、全局连续，并满足 $integral_0^L e^(beta x / L) dif x = L psi(beta)$。若 $x |-> rho(x)^2$ 在 $[0, L]$ 上满足平方密度动量方程且通量为常数 $phi_p$，则
$ e^beta rho_j^2 - rho_i^2 = - frac(lambda ell L, D) psi(beta) phi_p abs(phi_p) $
一般通量剖面的情形是带权积分恒等式；$N$ 段均匀倾斜管串联时，节点平方密度降只依赖总长 $N L_"seg"$ 与总倾斜参数 $N beta_"seg"$。水平极限 $beta -> 0$ 给出 $rho_j^2 - rho_i^2 = - frac(lambda ell L, D) phi_p abs(phi_p)$。若密度的时间导数是仿射剖面，则质量守恒由梯形公式精确给出：$L (dot(rho)_j + dot(rho)_i) = - 4 phi_-$，$phi_-$ 为出口与入口通量之半差。
]

#emph[各向同性 Landau 方程。] 记牛顿势卷积 $a_d[u] = G_d star u$，各向同性 Landau 算子为 $op("div")(a_d[u] nabla u - u nabla a_d[u])$。对 $C^2$ 的场，乘积法则给出 $op("div")(a nabla u - u nabla a) = a Delta u - u Delta a$；当 $- Delta a = u$ 时它化为展开式 $a Delta u + u^2$。径向非增性在全空间与去心空间上分别定义，在原点连续时二者一致。三维熵 $H[u] = integral u log u dif x$ 的耗散
$ D[u] = integral.double frac(u(x) u(y), 2 norm(x - y)) norm(frac(nabla u(x), u(x)) - frac(nabla u(y), u(y)))^2 dif x dif y $
的被积函数非负。

#theorem[全局光滑径向解的有界性][
设 $u$ 是三维各向同性 Landau 方程 $partial_t u = a_3[u] Delta u + u^2$ 的全局光滑非负径向解，初值为 $u_0$。则对每个 $t > 0$，$u(t, dot)$ 在 $bb(R)^3$ 上有界，并在每个紧时间区间 $[t_1, t_2] subset (0, infinity)$ 上一致有界。零质量的初值只给出一个时刻非零的解；严格正性所需的正质量假设不可去掉，而截断的径向弱 $L^7$ 剖面 $norm(x)^(-3/7)$ 无界、质量严格为正且二阶矩与熵有限。
]

#emph[周期强迫粘性 Burgers 方程。] 周期热核的 Cauchy 势有只依赖 $integral_0^1 g$ 的两侧严格正界，可与空间导数交换，故连续 $1$-周期初值在正时间被瞬间光滑化。设 $V$ 与 $g$ 连续且关于空间 $1$-周期，线性 Schrödinger–热方程 $partial_tau u = partial_(y y) u - V u$ 的全局温和解由积分方程
$ u(tau, y) = (G_tau star g)(y) - integral_0^tau (G_(tau - s) star (V(s) u(s)))(y) dif s $
（$tau >= 0$；$tau <= 0$ 时取 $u = g$）唯一确定，它联合连续、空间周期、对初值线性并满足半群重启律；$V$ 光滑时它在 $(0, infinity) times bb(R)$ 上联合光滑并满足经典方程，$abs(V) <= B$、$g >= 0$ 时有两侧 Feynman–Kac 正界。正函数锥上的 Hilbert 射影度量
$ d_H(f, g) = sup_(x, y in [0, 1]) log frac(f(x) g(y), g(x) f(y)) $
满足非负性、对称性、三角不等式与数乘不变性，$d_H(f, g) = 0$ 当且仅当 $f$ 是 $g$ 的正数倍；两侧正性界使正线性算子对它严格压缩。

#theorem[周期强迫粘性 Burgers 方程的全局适定性][
设 $epsilon > 0$，$F$ 为光滑 $bb(Z)^2$-周期势，$c in bb(R)$。方程
$ partial_t u - epsilon partial_(x x) u + u partial_x u = partial_x F(x, t) $
有唯一光滑 $bb(Z)^2$-周期古典解，其空间平均恒为 $c$。强迫只依赖空间时，$1$-周期稳态解有与粘性无关、只依赖势与 $c$ 的先验界。
]
#proof[在 Galilean 坐标 $(tau, y) = (epsilon t, x - c t)$ 下作 Cole–Hopf 变换 $u = - 2 epsilon partial_x log psi$，问题化为线性方程。周期传播算子保持连续性、周期性与线性，并满足两侧一致正界；Birkhoff 压缩定理给出唯一严格正的光滑 Floquet 势，由此得到存在性、光滑性与唯一性。]

#corollary[粘性正性的尖锐性][
零强迫时常数解唯一；零粘性与光滑势 $F_0(x) = frac(1, 2) cos^2 (2 pi x)$ 下则有两个不同的光滑 $1$-周期稳态解。先验界亦不能脱离平均：零强迫下平均为 $M + 1$ 的常数解即超出界 $M$。
]

#emph[Kimura 扩散。] 在 $[0, 1]$ 上取退化扩散系数 $a(x) = x(1 - x)$ 与漂移 $M(x)$：前向 Fokker–Planck 算子为 $cal(K) f = - partial_(x x)(a f) + partial_x (M f)$，后向 Kolmogorov 算子为 $cal(K)^* phi = a phi'' + M phi'$，概率流为 $cal(J) f = - partial_x (a f) + M f$。前向算子是流的导数，分布函数上的对应算子与流一致；零通量边界条件下有分部积分恒等式 $integral_0^1 (cal(K) f) phi dif x = integral_0^1 f (cal(K)^* phi) dif x$。对自然选择漂移 $M(x) = x(1 - x)(eta x + beta)$，固定概率有显式解
$ theta(x) = frac(integral_0^x e^(- frac(eta, 2) s^2 - beta s) dif s, integral_0^1 e^(- frac(eta, 2) s^2 - beta s) dif s) $
它光滑、严格递增、取值于 $[0, 1]$，是边值问题 $cal(K)^* theta = 0$、$theta(0) = 0$、$theta(1) = 1$ 的唯一解。

#lemma[加权 Sturm–Liouville 谱][
记 $U(x) = - frac(eta, 2) x^2 - beta x$，权 $w = e^(-U) / (x(1 - x))$。Dirichlet 型 $B(u, v) = integral_0^1 e^(-U) u' v' dif x$ 在 $H_0^1(0, 1)$ 上连续、对称、强制，嵌入 $H_0^1(0, 1) arrow.r.hook L^2((0, 1), w dif x)$ 紧。于是存在由 $B$ 对角化的标准正交基 $eta_j$ 与非减的正特征值 $0 < lambda_0 <= lambda_1 <= dots$，并有 $sum_j lambda_j^(-2) < infinity$ 与 $c sqrt(j + 1) <= lambda_j$。对偶模态 $alpha_j = w eta_j$ 经 $x(1 - x)$ 的 Hadamard 除法延拓后在 $[0, 1]$ 上光滑，满足 $cal(K)^* eta_j = - lambda_j eta_j$、$cal(K) alpha_j = lambda_j alpha_j$ 及 $abs(partial_x^k alpha_j(x)) <= C (1 + lambda_j)^(k + 2)$。
]

给定支集在 $[0, 1]$ 内的有限 Borel 测度 $f_0$，前向内部密度与后向半群由谱级数
$ r(t, x) = sum_j hat(f)_j e^(- lambda_j t) alpha_j(x), quad (P_t f)(x) = sum_j c_j(f) e^(- lambda_j t) eta_j(x) $
给出，其中 $hat(f)_j = integral eta_j dif f_0$，$c_j(f) = integral f alpha_j dif x$。二者关于时间与空间光滑直到端点，分别满足 $partial_t r + cal(K) r = 0$ 与 $partial_t P_t f = cal(K)^* P_t f$；对紧支光滑的 $f$，系数超多项式衰减，$P_t$ 满足极小值原理，对偶恒等式 $integral f r(t, dot) dif x = integral (P_t f) dif f_0$ 给出 $r >= 0$。

#theorem[测度值弱解的全局适定性][
对支集在 $[0, 1]$ 内的任意有限 Borel 测度 $f_0$ 与任意 $eta, beta in bb(R)$，Kimura 方程
$ partial_t f - partial_(x x)[x(1 - x) f] + partial_x [x(1 - x)(eta x + beta) f] = 0 $
在 $[0, infinity) times [0, 1]$ 上有测度值弱解，且几乎处处唯一。当 $t > 0$ 时它分解为内部密度与两个边界原子：$f(t) = r(t, x) dif x|_(0, 1) + a(t) delta_0 + b(t) delta_1$，原子权重非负并满足 $a'(t) = r(t, 0)$、$b'(t) = r(t, 1)$；$r$、$a$、$b$ 均以速率 $lambda_0 > 0$ 指数收敛到各自的极限。概率初值时总质量恒为 $1$；纯漂移时期望守恒，稳态恰为边界 Dirac 测度的凸组合；反号的后向算子会扭曲守恒的固定概率泛函。
]
#proof[由谱分解构造 $r$，再由边界通量的常微分方程定出 $a$、$b$，所得轨迹满足弱解的定义。唯一性来自多项式检验函数逼近、分离变量后模态常微分方程的唯一性与谱测度的确定性。]
