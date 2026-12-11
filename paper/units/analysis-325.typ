== 半线性热方程的抛物容量方法与过去历史空间

设 $E$ 为有限维实内积空间，记其维数为 $N$。考虑 $(0, infinity) times E$ 上的非齐次半线性热方程
$ partial_t u - Delta_x u = abs(u)^p + w(x) , $
其中 $p > 1$，$w in L^1_"loc"(E)$。抛物容量方法的基本思想是用精心选取的截断函数检验弱解，并把非线性项与导数项逐点化为只含截断函数的容量泛函，再通过伸缩使这些容量趋于零。

#definition[检验函数、弱解与容量泛函][
设 $phi : bb(R) times E -> bb(R)$ 连续、紧支于 $(0, infinity) times E$，并且对时间变量一次连续可微、对空间变量二次连续可微；这样的 $phi$ 称为抛物检验函数。称 $u in L^p_"loc"((0, infinity) times E)$ 为方程的整体弱解，若对每个抛物检验函数都成立由分部积分得到的积分恒等式。记 $p' = p/(p-1)$。对时间型函数 $eta$ 与空间型函数 $phi$ 令
$ I_0(eta) = integral_0^infinity eta(t) dif t , quad I_1(eta) = integral_0^infinity abs(eta'(t))^(p') eta(t)^(-(p' - 1)) dif t , $
$ K_0(phi) = integral_E phi(x) dif x , quad K_2(phi) = integral_E abs(Delta phi(x))^(p') phi(x)^(-(p' - 1)) dif x . $
对一般的抛物检验函数，用同样的逐点表达式在 $(0, infinity) times E$ 上积分，分别得到时间容量 $J_1$ 与空间容量 $J_2$。
]

#lemma[可分离的容量估计][
设 $u$ 为整体弱解，$eta$ 非负且一次连续可微，$phi$ 非负、紧支且二次连续可微，并满足 $I_0(eta) > 0$、$I_1(eta) < infinity$、$K_2(phi) < infinity$。则
$ integral_E w(x) phi(x) dif x <= J_1(eta times.o phi) + J_2(eta times.o phi) = I_1(eta) K_0(phi) + I_0(eta) K_2(phi) . $
]
#proof[
把 $eta times.o phi$ 作为检验函数代入弱解定义，对非线性项与两个导数项分别使用 Young 不等式。当容量有限时，时间导数与空间 Laplace 算子在 $phi = 0$ 的集合上几乎处处为零，逐点估计因此不产生奇性。两个乘积分解则由 Fubini 定理直接得到。
]

#theorem[正质量不存在性][
设 $w in L^1(E)$ 且 $integral_E w(x) dif x > 0$。若 $N <= 2$ 且 $p > 1$，或 $N >= 3$ 且 $1 < p <= N/(N-2)$，则方程在 $(0, infinity) times E$ 上没有整体弱解。特别地，对任意维数与任意 $p > 1$，常数正强迫 $w equiv c > 0$ 时都没有整体弱解。
]
#proof[
取支撑在 $(1, 2)$ 内的光滑非负时间截断，作幂次与伸缩 $eta_T(t) = eta(t/T)^k$，则 $I_0(eta_T)$ 与 $T$ 成正比，而当 $p' < k$ 时 $I_1(eta_T) = C_eta T^(1 - p')$。次临界情形取代数径向截断 $theta_R(x) = xi(norm(x)^2/R^2)^k$，其空间质量与空间容量分别按 $R^N$ 与 $R^(N - 2p')$ 伸缩；临界情形改用对数径向截断，其空间容量满足
$ K_2(overline(theta)_R) <= C_1 op("ln")(R)^(1 - p') + C_2 op("ln")(R)^(1 - 2p') . $
适当选取 $R$ 随 $T$ 增长，可使可分离容量估计右端的两项同时趋于零，于是 $integral_E w(x) theta_R(x) dif x <= 0$，与 $theta_R$ 在原点附近恒为 $1$ 及 $w$ 的正质量矛盾。
]

#remark[稳态桥与解的见证][
若 $v in C^2(E)$ 几乎处处满足 $-Delta v = abs(v)^p + w$，则 $u(t, x) = v(x)$ 是整体弱解；这是 Green 第二恒等式的直接推论。由此得到若干见证：零函数对应 $w equiv 0$；常数 $c^(1/p)$ 对应常值负强迫 $w equiv -c$；紧支光滑鼓包给出具有严格负总质量的紧支强迫的稳态解。反之，当 $N >= 3$ 且 $p > N/(N-2)$ 时，径向剖面 $(1 + norm(x)^2)^(-(N-2)/2)$ 的小倍数给出具有正总质量的强迫的正稳态整体弱解，说明阈值 $N/(N-2)$ 是尖锐的。此外，$w equiv 0$ 时常数 $1$ 不是解，而 $w >= 0$ 且不几乎处处为零时零函数不是解。
]

带记忆的粘弹性模型需要另一类加权函数空间。设 $H$ 为复 Hilbert 空间，$g$ 为指数记忆核：它在 $[0, infinity)$ 上连续且非负，在 $(0, infinity)$ 上可积且一次连续可微，其导数以某个 $kappa_1 > 0$ 为速率指数衰减。零核满足同一组条件，但此时所得空间退化为零空间，说明核的非平凡性是必要的。

#definition[加权过去历史空间][
在 $(0, infinity)$ 上赋予密度 $g$ 的测度，定义
$ L^2_g(bb(R)^+; H) = L^2((0, infinity), g(s) dif s; H) , quad lr(chevron.l eta, zeta chevron.r)_g = integral_0^infinity g(s) lr(chevron.l eta(s), zeta(s) chevron.r)_H dif s . $
常值嵌入 $v mapsto (s mapsto v)$ 与记忆积分算子 $eta mapsto integral_0^infinity g(s) eta(s) dif s$ 都是有界线性算子，二者的范数均不超过 $sqrt(integral_0^infinity g(s) dif s)$，并且互为伴随。
]

#theorem[过去历史原函数算子][
设 $g$ 为衰减率 $kappa_1 > 0$ 的指数记忆核。映射 $cal(P) zeta (s) = integral_0^s zeta(tau) dif tau$ 定义了 $L^2_g(bb(R)^+; H)$ 上的有界单射，满足 $norm(cal(P) zeta)_g <= (2/kappa_1) norm(zeta)_g$，其值域在该空间中稠密。进一步有能量恒等式
$ op("Re") lr(chevron.l zeta, cal(P) zeta chevron.r)_g = 1/2 integral_0^infinity (-g'(s)) norm(cal(P) zeta (s))^2 dif s , $
从而 $kappa_1/2 norm(cal(P) zeta)_g^2 <= op("Re") lr(chevron.l zeta, cal(P) zeta chevron.r)_g$。对常值历史还有边界配对恒等式
$ lr(chevron.l s mapsto v, zeta chevron.r)_g = integral_0^infinity (-g'(s)) lr(chevron.l v, cal(P) zeta (s) chevron.r)_H dif s , $
其绝对值不超过 $sqrt(g(0)) sqrt(integral_0^infinity (-g'(s)) norm(cal(P) zeta (s))^2 dif s) norm(v)_H$。
]
#proof[
在 $g(s) > 0$ 处 Lebesgue 测度关于加权测度绝对连续，故原函数几乎处处有定义，算子范数界由指数衰减与 Fubini 定理得到。稠密性通过用紧支历史逼近任意元素并对其求原函数得到。能量恒等式由分部积分以及支撑端点处的边界项消失得到，强制性则直接来自指数衰减条件；边界配对估计是同一恒等式与 Cauchy--Schwarz 不等式的推论。
]

与上述两个主题相关的还有两部分准备。其一是拟线性二阶抛物算子
$ F(x, t, z, p, R) = sum_(i, j) a_(i j)(x, t, z, p) R_(i j) + b(x, t, z, p) $
关于对称 Hessian 变量 $R$ 的凹性与凸性条件，它构成非线性抛物正则性与极大延拓的谓词基础。其二是在光滑有界区域上把内点处与展平边界处的参数拟解局部化，得到余项的显式分解以及 $C^(1/2, 1/4)$ 抛物 Hölder 空间中的交换子估计与系数冻结估计。
