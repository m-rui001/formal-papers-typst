== 抛物型、椭圆型与双曲型方程的若干分析工具

设 $E$ 为 $n$ 维实内积空间，赋以典范的 Lebesgue 测度。本节汇集热流、半空间椭圆问题、色散方程与若干非线性方程的分析工具。

#definition[高斯转移期望与球平均][
对 $T>0$ 与可积函数 $g: bb(R) -> bb(R)$，当 $t<T$ 时令
$ u(t,x) = integral_(bb(R)) g(z) p_(T-t)(x,z) dif z, quad p_v(x,z) = (2 pi v)^(-1/2) exp(-(z-x)^2/(2v)). $
对 $tau>0$ 与 $phi: E -> bb(R)$，球平均定义为 $A_tau phi(x) = (tau^n omega_n)^(-1) integral_(B(x,tau)) phi(y) dif y$，其中 $omega_n$ 为单位球体积。
]

#theorem[后向热方程][
设 $0<T$ 且 $g in L^1(cal(N)(0,T))$。则 $u$ 在 $(0,T) times bb(R)$ 上联合连续，关于 $t$ 一阶、关于 $x$ 二阶连续可微，并满足
$ partial_t u + frac(1,2) partial_(x x) u = 0. $
若 $g>0$，则 $u>0$；常值初值给出常值解，指数初值 $g(z)=exp(c z)$ 给出 $exp(c x + c^2 (T-t)/2)$。
]
#proof[
在任意紧盒上用带权核 $(1+abs(z-x)^4) p_(T-t)(x,z)$ 的一致控制，使被积函数及其导数可积，逐次在积分号下求导；再由控制收敛得到联合连续性。
]

#theorem[热流的稳定化][
设 $phi$ 可测且 $abs(phi)<=M$，记柯西热势为 $H_t phi(x) = integral_E phi(y) p_t(x-y) dif y$。则存在只依赖于 $E$ 的常数 $c$ 使 $abs(H_t phi(x)-H_t phi(0)) <= c M norm(x)/sqrt(t)$。若 $H_t phi(0) -> c_0$，则对每个 $x$ 有 $H_t phi(x) -> c_0$；零极限情形下相应的一致稳定化也成立。
]
#proof[
热势可经 Fubini 定理写成球平均关于半径的加权积分，差值估计由核的尺度不变性给出；逐点稳定化随即由原点处的极限推出，一致情形再用径向振荡不等式。
]

球平均对平移、取负与加常数具有协变性，并且是逐点 $L^infinity$ 压缩；连续函数的球平均在半径趋于零时收敛到函数值。对径向数据 $phi(y)=phi_0(norm(y))$，$H(tau)=A_tau phi(0)$ 满足 $H'(tau)=-(n/tau)H(tau)+(n/tau)phi_0(tau)$，反之可由 $H$ 重构 $phi_0$。

#lemma[半球上的 Green 恒等式与内部梯度估计][
设 $n>=2$，$nu$ 为单位向量，$B_R^+ = lr(\{ x in E | norm(x)<R and chevron.l x, nu chevron.r > 0 \})$。若 $u$ 在闭半空间上属于 $C^2$、$v$ 属于 $C^1$，则
$ integral_(B_R^+) lr((v Delta u + chevron.l nabla v, nabla u chevron.r)) dif x = integral_(partial B_R^+) v partial_nu u dif sigma, $
其中边界积分分为半球面与平盘两部分。又若 $u$ 在闭球上调和且 $abs(u)<=M$，则 $norm(D u(z_0)) <= C_n M/r$；对非负调和函数有相应改进。
]
#proof[
先由 $C^1$ 半空间延拓与径向截断得到半球上的散度定理，再取向量场 $v nabla u$；梯度估计由同心球上的平均值表示得到。
]

#theorem[半空间上的整体 Schauder 估计][
对 $0<alpha<1$，存在只依赖于 $m$ 与 $alpha$ 的常数 $C$，使上半空间上满足 $Delta u = f$ 且在边界超平面上为零的函数满足 $norm(u)_(C^(2,alpha)) <= C norm(f)_(C^(0,alpha))$；把 $Delta$ 换成常系数椭圆算子时结论相同。
]
#proof[
先由奇延拓与 $W^(2,2)$ 估计得到二阶导数的平均振荡衰减，再作 Campanato 迭代并用其 Hölder 刻画；常系数情形先作保持半空间的线性变换化为 Laplace 算子。边界数据则由连续迹、法向剖面与边界磨光提升到 $C^(2,alpha)$。
]

椭圆一侧的其余工具如下。弱调和的 $L^p$ 函数在 $1<p<infinity$ 时必为零；Helmholtz 方程 $(Delta+lambda)u=0$ 的 $C^2$ 解实解析，因而在预连通区域上唯一延拓，经维数提升与 Weyl 引理，结论对弱解及 Robin 边界 Cauchy 问题同样成立。球壳是光滑域并给出分离的 $C^(k,gamma)$ 边界分解。对跨分片 $C^(1,gamma)$ 界面的强 Legendre 椭圆散度型方程组，弱解具有分片 $C^(1,gamma')$ 正则性；换成秩一 Legendre–Hadamard 条件时结论在 $n=N=2$ 时失效。

#proposition[分数阶热主算子][
设 $0<s<1$。对缓慢增长的时空函数 $u$，
$ (partial_t - Delta)^s u(x,t) = c_(n,s) integral_(tau<t) integral_E lr((u(x,t)-u(y,tau))) K_s(t-tau,x-y) dif y dif tau, $
其中 $K_s(delta,z) = exp(-norm(z)^2/(4 delta)) delta^(-n/2-1-s)$，$c_(n,s) = ((4 pi)^(n/2) abs(Gamma(-s)))^(-1)$。该算子对平移、线性等距与抛物伸缩按 $2s$ 阶协变；若 $u$ 在过去达到整体最大值，则算子值非负，算子值为零时 $u$ 在过去为常数。若 $u$ 与其算子值均整体有界，则 $u$ 关于空间变量整体 $C^s$。
]
#proof[
核是热核与幂权的时间从属；主值收敛由局部抛物 Hölder 条件保证，最大值原理由被积函数的符号得到，Hölder 估计则由核的尺度结构给出。
]

流体部分给出无坐标的散度与对流算子。弱无散向量场与紧支光滑标量函数的梯度在 $L^2$ 中正交，对流三线性型关于后两个变量反对称，故自平流项消失；Serrin–Leray 相对能量的 Grönwall 估计给出弱解对强解的稳定性。线性化对流的散度在两者均无散时化为交叉梯度收缩的二倍，从而得到压力–Poisson 恒等式；三维齐次 Sobolev 空间 $dot(H)^1$ 嵌入 $L^6$ 并满足 Gagliardo–Nirenberg–Sobolev 不等式。

色散部分中，自由 Klein–Gordon 方程在频率空间分解为相位传播子 $exp(i t sqrt(m^2-Delta))$，构成 $L^2$ 上的强连续酉群；当 $omega_m^2 cal(F)u in L^2$ 时，其二阶时间导数在缓增分布意义下满足 $partial_t^2 u - Delta u + m^2 u = 0$。对对称双曲组 $A_0 partial_t U + A_1 partial_(x_1) U + B U = 0$，色散多项式是半空间常微分方程组矩阵的特征多项式，Hersh 根计数引理刻画有界模的指数衰减，Lopatinski 矩阵由替换第零行得到。

Hirota 双线性算子 $D_s^m D_t^n \{f dot g\}$ 由交错求和给出，满足分次交换对称性，奇数阶自双线性项消失，并可表示为 $f(s+y,t+z)g(s-y,t-z)$ 在原点的导数。取 $kappa = -2 partial_s^2 log F$，双线性方程 $(D_s^4 - D_s D_t)\{F dot F\}=0$ 推出 KdV 方程 $kappa_t - kappa_(s s s) + 6 kappa kappa_s = 0$，而 $tau = 1 + exp(k s + k^3 t + delta)$ 给出单孤子解。

约束非局部动力学 Hamilton–Jacobi 方程的粘性解由速度跳跃轨线上的作用量极小值给出，并在连续且二次有界的初值下唯一；零函数只满足次解条件，说明驻点极小约束不可去除。一维标量守恒律 $partial_t u + partial_x f(u)=0$ 在局部 Lipschitz 通量与有界初值下存在整体边界 Kružkov 熵解，并经变量加倍技巧得到几乎处处唯一性。混合型 Gellerstedt 算子 $-y^(m_1)u_(x x) - x^(m_2)u_(y y)$ 在非齐次伸缩下协变，并在 Jordan 域上满足 Pohožaev 恒等式。
