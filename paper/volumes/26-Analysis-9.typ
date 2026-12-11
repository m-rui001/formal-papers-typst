#import "/paper/lib/preamble.typ": *
#let unit-label = "分析学"
#set document(title: "分析学（9/10）——Analysis", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[分析学（9/10）]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Analysis]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[60 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 一阶椭圆微分算子与 Ornstein 非不等式

设 $E$、$V$、$W$ 为有限维实内积空间。一阶齐次常系数微分算子由其符号刻画：符号是一个连续线性映射 $A : E -> L(V, W)$，它对每个频率 $xi in E$ 给出一个线性映射 $A xi : V -> W$。取 $E$ 的一组标准正交基 $e_1, dots, e_m$，算子对光滑映射 $u : E -> V$ 的作用为
$ A(D)u(x) = sum_i A(e_i)(nabla u(x)(e_i)) $，
该表达式与正交基的选取无关。作用于平面波 $phi(lr(chevron.l xi, y chevron.r)) v$ 时，算子给出 $phi(lr(chevron.l xi, y chevron.r)) A xi v$，因此符号恰好记录了算子对各个频率的响应。

#definition[椭圆符号][称符号 $A$ 是椭圆的，如果对每个非零频率 $xi != 0$，线性映射 $A xi : V -> W$ 都是单射。]

在有限维情形，椭圆性有定量形式：存在 $c > 0$，使
$ norm(A xi v)^2 >= c norm(xi)^2 norm(v)^2 $
对一切 $xi in E$、$v in V$ 成立。记 $A xi$ 的伴随为 $(A xi)^* : W -> V$，则法符号 $(A xi)^* compose A xi$ 在 $xi != 0$ 时可逆，由此得到参数符号
$ M(xi) = lr((A xi)^* compose A xi)^(-1) compose (A xi)^* $，
并在 $xi = 0$ 处取零；$M$ 在原点之外光滑且负一次齐次。对每个 $v in E$，梯度恢复符号 $Sigma_v(xi) = lr(chevron.l xi, v chevron.r) M(xi)$ 在原点之外光滑且零次齐次，它把 $A(D)u$ 还原为 $nabla u$ 的各个分量。

#theorem[$L^p$ 椭圆 Korn 不等式][设 $A$ 为椭圆符号，$1 < p < infinity$。则存在只依赖于 $A$ 与 $p$ 的常数 $C$，使得对所有 $u in C_c^infinity(E; V)$，
$ norm(nabla u)_(L^p(E; V)) <= C norm(A(D)u)_(L^p(E; W)) $。
经磨光后，同一估计对 $C_c^1(Omega; V)$ 中的场也成立，且常数与开集 $Omega$ 无关。]
#proof[由强制性，法符号可逆，故梯度恢复符号把 $nabla u$ 表示为 $A(D)u$ 的零次齐次伪微分作用；该符号在原点之外光滑，由 Calderón–Zygmund 理论即得 $L^p$ 估计。$C^1$ 情形用磨光逼近得到。]

三个典型符号是：全梯度符号 $(xi, v) |-> (h |-> lr(chevron.l xi, h chevron.r) v)$，它在任何维数下都椭圆；对称梯度符号，它在每个维数都椭圆，并给出 $C_c^1(Omega; E)$ 上 $1 < p < infinity$ 的完整 Korn 不等式；无迹对称梯度符号，它在 $op("dim") E >= 2$ 时椭圆，而在一维时不是椭圆符号。当 $op("dim") E >= 2$ 时，全梯度符号不能经任何线性映射分解为对称梯度符号的复合；一维时二者重合，分解由恒等映射给出。

转到 $bb(R)^n$ 上 $k$ 阶齐次变系数线性微分算子。记 $k$ 阶多重指标集为 $lr(\{ alpha in bb(N)^n | abs(alpha) = sum_i alpha_i = k \})$，一阶多重指标与坐标方向一一对应。给定系数场 $A_alpha : bb(R)^n -> L(V, W)$，算子作用于光滑场 $phi$ 的方式为
$ A(D)phi(x) = sum_(abs(alpha) = k) A_alpha(x)(partial^alpha phi(x)) $。
对两个这样的算子 $A_1(D)$、$A_2(D)$，若存在 $c >= 0$ 使
$ norm(A_2(D)phi)_(L^1(bb(R)^n)) <= c norm(A_1(D)phi)_(L^1(bb(R)^n)) $
对所有光滑紧支测试场 $phi$ 成立，则称 $A_1(D)$ 全局 $L^1$ 控制 $A_2(D)$。若存在几乎处处强可测的算子场 $C : bb(R)^n -> L(W, X)$，使几乎处处有 $A_2(alpha, x) = C(x) compose A_1(alpha, x)$ 且 $norm(C(x)) <= c$，则称存在 $L^infinity$ 系数分解。系数分解是充分的：逐点代入并积分即可得到 $L^1$ 控制估计。对任意实赋范空间之间的一阶常系数符号，存在几乎处处的 $L^infinity$ 系数分解等价于存在一个常值连续线性算子 $C : W -> X$，使 $A_2 xi = C compose A_1 xi$ 对所有 $xi$ 成立。

#theorem[Kirchheim–Kristensen 分解定理][设 $V$、$W$、$X$ 为有限维实赋范空间，$A_1(D)$、$A_2(D)$ 为系数局部可积的 $k$ 阶齐次变系数线性微分算子。若 $A_1(D)$ 以常数 $c$ 全局 $L^1$ 控制 $A_2(D)$，则存在范数被 $c$ 控制的几乎处处 $L^infinity$ 系数分解。]
#proof[零阶常系数情形与一维对称梯度情形作为基础情形单独验证，一般情形通过局部化与极限过程归结于这些基础情形。]

对一阶常系数符号，该定理给出 $bb(R)^n$ 上的结论；借助开集重标度引理，结论可搬到任意非空开集 $Omega subset.eq bb(R)^n$ 上。

#corollary[对称梯度的 Ornstein 非不等式][设 $Omega subset.eq bb(R)^n$ 为非空开集。当 $n >= 2$ 时，不存在常数 $c$ 使
$ norm(nabla phi)_(L^1(Omega)) <= c norm(S(D)phi)_(L^1(Omega)) $
对所有光滑紧支场 $phi$ 成立，其中 $S$ 为对称梯度；对无迹对称梯度（取 Hilbert–Schmidt 范数），同样的结论在 $n >= 1$ 时成立。]

这些结论的维数条件是尖锐的：一维时对称梯度与全梯度相同，故分解与常数 $1$ 的 $L^1$ 估计均成立。零阶常系数情形中，$L^1$ 控制估计与 $L^infinity$ 系数分解等价。固定常数的蕴含则不成立：取 $ell_1^3$ 中零和超平面 $H$ 的等距嵌入与恒等算子，常数 $1$ 的 $L^1$ 控制估计成立，但 $ell_1^3$ 到 $H$ 的每个连续线性收缩的算子范数至少为 $4 / 3$，因而不存在范数不超过 $1$ 的 $L^infinity$ 系数分解。

== 巴拿赫代数值的 Wiener 级数与 Wiener 矩阵代数

设 $G$ 为加法群，$B$ 为复巴拿赫代数。离散空间 $ell^1(G, B)$ 由满足 $sum_(g in G) norm(x(g)) < infinity$ 的函数 $x : G -> B$ 组成，其范数为 $norm(x) = sum_(g in G) norm(x(g))$。对 $x, y in ell^1(G, B)$，级数

$ (x * y)(g) = sum_(h in G) x(h) y(g - h) $

绝对收敛，卷积满足结合律与分配律，并且 $norm(x * y) <= norm(x) norm(y)$。于是 $ell^1(G, B)$ 成为巴拿赫代数，单位元是点质量 $delta_0$；点质量满足 $delta_g * delta_h = delta_(g + h)$，而 $b delta_g$（$b in B$）给出代数中的一般点质量。当 $G = bb(Z)$、$B = bb(C)$ 时，这就是经典的 Wiener 代数。

#definition[标量作用与 Fourier 点值][设 $G = bb(Z)$。对 $phi in ell^1(bb(Z), bb(C))$ 与 $x in ell^1(bb(Z), B)$，公式

$ (phi * x)(n) = sum_(m in bb(Z)) phi(m) x(n - m) $

定义 $ell^1(bb(Z), B)$ 上的连续线性算子。对每个 $theta in bb(T)$，映射

$ x mapsto sum_(m in bb(Z)) e^(2 pi i m theta) x_m $

是从 $ell^1(bb(Z), B)$ 到 $B$ 的连续代数同态。]

点值同态把绝对收敛的 Fourier 级数送到 $B$ 中相应的值，这正是下文可逆性假设的含义。

为构造局部化子，在单位圆周 $bb(T)$ 上对 $0 < delta < 1/2$ 定义周期帐篷函数

$ w_delta(theta) = max(0, 1 - norm(theta) / delta) $，

其中 $norm(theta)$ 表示 $theta$ 到零点的圆周距离；梯形局部化子定义为 $t_delta = 2 w_(2 delta) - w_delta$（$0 < delta < 1/4$）。

#lemma[局部化子的 Wiener 范数][帐篷函数连续，其 Fourier 系数为

$ hat(w)_0 = delta, quad hat(w)_n = frac(sin(pi n delta)^2, delta (pi n)^2) quad (n != 0) $，

从而 $w_delta$ 的 Wiener 范数等于 $1$；梯形局部化子 $t_delta$ 的 Wiener 范数不超过 $3$。]

#proof[系数公式由分段积分直接得到，对非零系数求和即知范数为 $1$；梯形函数是两个帐篷函数的线性组合，故其范数不超过 $2 + 1$。]

#lemma[交换子差的衰减][对 $0 < delta < 1/4$、$m in bb(Z)$ 与 $theta_0 in bb(T)$，函数

$ theta mapsto t_delta(theta - theta_0) (e^(2 pi i m theta) - e^(2 pi i m theta_0)) $

的 Wiener 范数在 $delta -> 0^+$ 时趋于 $0$。在 $theta_0 = 0$ 处有定量估计：该范数不超过 $8 delta + C abs(m) sqrt(delta)$，其中 $C$ 为绝对常数。]

#proof[把函数平移到 $theta_0 = 0$ 的情形，展开为有限和后分部积分，并用 Bessel 不等式控制余下的平方可和部分，即得所述的界。]

此外，适当平移的 $M$ 个帐篷函数在 $M >= 5$ 时构成单位分解，这一有限分解是下面定理的局部化工具。

#theorem[Bochner–Phillips 定理][设 $a in ell^1(bb(Z), B)$，$F(theta) = sum_(m in bb(Z)) e^(2 pi i m theta) a_m$。若 $F(theta)$ 对每个 $theta in bb(T)$ 都是 $B$ 中的可逆元，则 $F$ 在 Wiener 代数 $A(bb(T), B)$ 中可逆，即 $F^(-1)$ 也具有绝对收敛的 Fourier 级数。]

#proof[用帐篷函数的单位分解把圆周分成有限段，在每一段上以某个中心点处 $F$ 的逆作为近似逆；由紧性只需有限多个中心，而交换子差的衰减说明局部化子与乘法的误差在 Wiener 范数下任意小，于是局部近似逆可以拼接成全局的近似逆，最后取极限并利用巴拿赫代数的完备性。]

最后考虑算子代数。记 $W(bb(Z))$ 为 Baskakov–Sjöstrand Wiener 矩阵代数。

#definition[Wiener 矩阵][双无限复矩阵 $A = (a_(i j))_(i, j in bb(Z))$ 称为 Wiener 矩阵，若存在非负可和序列 $d : bb(Z) -> bb(R)$，使得

$ abs(a_(i j)) <= d(i - j) $

对一切 $i, j in bb(Z)$ 成立。]

这样的矩阵通过 $(A u)_i = sum_j a_(i j) u_j$ 定义 $ell^2(bb(Z), bb(C))$ 上的有界算子，其算子范数由 $sum_k d(k)$ 控制；矩阵的乘积与共轭转置仍在代数之内。记 $S$ 为移位矩阵。

#theorem[逆闭性][若 Wiener 矩阵 $A$ 在 $ell^2(bb(Z), bb(C))$ 上诱导的有界算子可逆，则其逆算子仍由某个 Wiener 矩阵 $B$ 表示，且 $A B = B A = I$。此外，若有界序列 $x in ell^infinity(bb(Z))$ 满足 $A x = 0$，则 $x = 0$。]

#proof[把 $A$ 视为以可和的主对角序列为系数的 Wiener 级数，用帐篷函数的单位分解作局部化；在每一片上，相应符号在 $B$ 中可逆，由 Bochner–Phillips 定理得到局部逆，再粘合并取极限。证明中用到：复 Hilbert 空间上一致强制的有界算子必可逆。]

#example[三对角矩阵][矩阵 $4 I + S + S^(-1)$ 与 $2 I - S - S^(-1)$ 都是 Wiener 矩阵：前者的主对角元为 $4$、次对角元为 $1$，严格对角占优；后者是一维离散负 Laplace 算子，其主对角元为 $2$、次对角元为 $-1$。]

== 振荡积分的渐近与 Fox–Wright 特殊函数

#definition[振荡积分与非驻相算子][设 $E$ 为 $k$ 维实内积空间，$U subset E$ 为开集，$Phi : U -> bb(R)$ 为实相位函数，$a : E -> V$ 为取值于复向量空间 $V$ 的光滑紧支函数。振荡积分定义为
$ I_Phi(a) = integral_E e^(i Phi(y)) a(y) dif y. $
在 $nabla Phi != 0$ 的区域上令 $X_Phi = nabla Phi / norm(nabla Phi)^2$，并定义非驻相算子 $T_Phi u = op("div")(u X_Phi)$；反复分部积分就是把振幅换成 $T_Phi^m u$。]

若 $W subset U$ 上 $nabla Phi != 0$ 且 $norm(D^j Phi) <= B$（$1 <= j <= m+n+1$），则 $X_Phi$ 的 $i$ 阶导数由 $norm(nabla Phi)^(-1-i)$ 乘以只依赖 $i$ 与 $B$ 的常数控制，从而 $T_Phi^m u$ 的 $n$ 阶导数由 $rho^(-(m+n+1))$ 与 $u$ 的至多 $n$ 阶导数控制，其中 $rho(y) <= norm(nabla Phi(y))$。这些界只需有限阶正则性；配合 $k < 2M$ 时向量场 $X_Phi$ 的 $M$ 次外幂的积分估计，即可把逐点界积分成一致界。

#theorem[驻相上界与部分秩衰减][设 $phi in C^(k+2)(U)$，$p in U$，且 Hessian $D(nabla phi)(p)$ 的秩至少为 $k >= 1$。则存在 $k$ 维子空间 $W$、常数 $c_0 > 0$ 以及只依赖高阶导数界、$c_0$、邻域半径与振幅界的常数 $C$，使得对所有 $x = (x', x_N) in E times bb(R)$ 与支集在 $p$ 的固定邻域内的光滑振幅 $a$，
$ norm(integral_E e^(i (chevron.l x', y chevron.r + x_N phi(y))) a(y) dif y) <= C (1 + norm(x))^(-k/2). $
特别地，当 $D(nabla phi)(p)$ 非退化时取 $W = E$。]

#proof[在尺度 $delta = norm(x)^(-1/2)$ 处用光滑球截断把积分分为 $p$ 的邻域与其余部分。邻域内沿 $W$ 作二次型逼近并利用压缩 Hessian 的下界，其余部分用 $T_Phi$ 的迭代分部积分；线性倾斜下的梯度下界由三阶导数界在 $p$ 的邻域内保持。零相位 $phi = 0$ 不给出任何衰减，说明 Hessian 的非退化性不可省去，而 $phi(y) = norm(y)^2/2$ 上的非负紧支振幅说明界不空。]

Stein–Tomas 插值核所需的解析构件是竖直线上的 Gamma 界 $ norm(Gamma(1 + i s))^(-1) <= exp(pi abs(s) / 2) $ 与右半平面上的 Laplace–Gamma 恒等式 $ integral_0^infinity e^(-w u) u^(i s) dif u = Gamma(1 + i s) w^(-(1+i s)) $（$op("Re") w > 0$）。对可积核 $K$，卷积算子在 $L^2$ 上有界且 $norm(K *) <= integral norm(K)$；由 Plancherel 定理，更精确的界是 $norm(K *) <= sup_xi abs(hat(K)(xi))$，而 $L^1 -> L^infinity$ 的界由核的一致逐点界给出。

#theorem[Sokhotski–Plemelj 估计][设 $a : bb(R) -> bb(C)$ 满足 $norm(a(lambda + t) - a(lambda)) <= omega(abs(t))$，其中 $omega(t)/t$ 在 $(0, rho)$ 上可积。则对称 Cauchy 主值存在，且
$ norm(op("p.v.") integral_(lambda - rho)^(lambda + rho) a(tau)/(tau - lambda) dif tau) <= 2 integral_0^rho omega(t)/t dif t. $
对 $epsilon > 0$ 与 $s = 1$ 或 $s = -1$，正则化积分 $integral_(lambda - rho)^(lambda + rho) a(tau)/(tau - lambda - s epsilon i) dif tau$ 一致地由 $2 pi integral_0^rho omega(t)/t dif t$ 控制，并当 $epsilon -> 0^+$ 时收敛到该主值与 $s i pi a(lambda)$ 之和；对称实核 $a(tau)(tau - lambda)/((tau - lambda)^2 + epsilon^2)$ 的积分则收敛到主值本身。]

#proof[把 $a(tau)$ 写成 $a(lambda) + (a(tau) - a(lambda))$；常值部分的主值与正则化积分可以显式算出，差商 $(a(tau) - a(lambda))/(tau - lambda)$ 的可积性由 Dini 条件给出，误差界随即由三角不等式得到。Hölder 连续函数满足所需的模条件，从而得到纯 $O(epsilon^b)$ 的误差界；Heaviside 阶跃函数在原点既无对称主值，也不满足 Dini 条件。]

对支集在 $[-rho, rho]$ 内的 $C^1$ 振幅 $b$，振荡主值 $op("p.v.") integral b(u) e^(i lambda u)/u dif u$ 存在，且被 $2(pi + 5)$ 一致地控制，与 $lambda$ 和 $rho$ 无关。

#definition[Wright 函数与单通道 Fox 函数][对 $lambda > -1$ 与 $mu in bb(C)$，定义
$ W_(lambda, mu)(z) = sum_(n=0)^infinity z^n / (n! Gamma(lambda n + mu)), quad M_beta(z) = W_(-beta, 1-beta)(-z) quad (beta < 1). $
对实参数 $a_1, b_1$ 与 $0 < A_1 < B_1$，单通道 Fox 函数定义为 Mellin–Barnes 积分
$ H_(1,1)^(1,0)(x mid (a_1, A_1); (b_1, B_1)) = 1/(2 pi i) integral_(c - i infinity)^(c + i infinity) Gamma(b_1 + B_1 s)/Gamma(a_1 + A_1 s) x^(-s) dif s, quad c > -b_1/B_1. $]

当 $lambda > -1$ 时 $W_(lambda, mu)$ 是整函数，满足 $frac(upright("d"), upright("d") z) W_(lambda, mu)(z) = W_(lambda, lambda + mu)(z)$ 与三项递推 $lambda z W_(lambda, lambda + mu)(z) + (mu - 1) W_(lambda, mu)(z) = W_(lambda, mu - 1)(z)$；$M_(1/2)(z) = pi^(-1/2) e^(-z^2/4)$，$M_(1/3)(x) = 3^(2/3) op("Ai")(3^(-1/3) x)$，而 $lambda = -1$ 时级数可以发散。更一般的广义 Wright 超几何函数以 Gamma 乘积之比为系数；在平衡条件 $Delta = sum_j beta_j - sum_i alpha_i > -1$（$alpha_i >= 0$）下它是整函数，当 $Delta = -1$ 时收敛圆盘半径为 $rho = product_i alpha_i^(-alpha_i) product_j beta_j^(beta_j)$，在圆周上还需参数超出量满足 $op("Re") mu > 1/2$，而 $Delta < -1$ 时级数在每个 $z != 0$ 处发散。

#theorem[扇形解析性与留数级数][设 $0 < A_1 < B_1$。则 $H_(1,1)^(1,0)$ 在扇形 $abs(op("arg") z) < pi (B_1 - A_1)/2$ 内解析，在 $(0, infinity)$ 上实解析，其值与 $c$ 的选取无关；Mellin 变换在 $op("Re") z > -b_1/B_1$ 上收敛并等于 $Gamma(b_1 + B_1 z)/Gamma(a_1 + A_1 z)$。对 $x > 0$ 还有
$ H_(1,1)^(1,0)(x mid (a_1, A_1); (b_1, B_1)) = B_1^(-1) x^(b_1/B_1) W_(-A_1/B_1, a_1 - A_1 b_1/B_1)(-x^(1/B_1)). $]

#proof[Gamma 比在竖直线上按 $exp(-pi abs(t)(B_1 - A_1)/2)$ 衰减，故积分收敛并可在竖直带内移动围道；把围道推向左侧，对 $Gamma(b_1 + B_1 s)$ 的单极点取留数即得 Wright 级数。]

#corollary[闭式与 Meijer 函数约化][取 $B_1 = 1$，$b_1 = 0$，$a_1 = 1 - beta$，得 $H_(1,1)^(1,0)(x mid (1 - beta, beta); (0, 1)) = M_beta(x)$，特别地 $H_(1,1)^(1,0)(x mid (1/2, 1/2); (0, 1)) = pi^(-1/2) e^(-x^2/4)$。步长全为 1 的 Fox 函数就是 Meijer 函数，且
$ G_(1,1)^(1,1)(z mid 1 - A; 0) = Gamma(A)(1 + z)^(-A), quad G_(0,2)^(2,0)(z mid -; b_1, b_2) = 2 z^((b_1 + b_2)/2) K_(b_1 - b_2)(2 sqrt(z)). $]

Prudnikov 的 Mellin 卷积恒等式进一步把 $G_(1,3)^(3,1)$ 与 $G_(2,4)^(3,2)$ 写成 $G_(0,2)^(2,0)$ 与幂核 $(1 + gamma)^(-A)$ 的积分，由此得到严格正性、单调递减性、小变量极限以及形如 $Gamma(nu) Gamma(A - 1)/alpha$ 的全局上界。

在负斜率一侧，$q_alpha(x) = x^(-1/alpha) g_alpha(x^(-1/alpha))$（$0 < alpha < 1$）与幂拉伸 Beta 核 $b_(alpha, mu)(t) = (alpha Gamma(mu))^(-1)(1 - t^(1/alpha))^(mu - 1)$（$0 < t < 1$）的 Mellin 变换分别为 $Gamma(z)/Gamma(alpha z)$ 与 $Gamma(alpha z)/Gamma(alpha z + mu)$；二者的 Mellin 卷积在 $(0, infinity)$ 上连续且严格正，取 $mu = 1 - alpha$ 时积分为 1。其单侧 Laplace 变换给出 Mittag-Leffler 函数，Schneider 定理断言：当 $0 < alpha <= 1$ 且 $alpha <= beta$ 时，$E_(alpha, beta)(-s)$ 作为 $s > 0$ 的函数完全单调。该条件是精确的，因为 $E_(2,1)(-pi^2) = cos pi = -1 < 0$。

== 分数阶微积分的一般理论

设 $E$ 为实赋范空间，$Gamma$ 为 Euler Gamma 函数。经典的左端 Riemann–Liouville 积分把核 $(x - s)^(alpha - 1) / Gamma(alpha)$ 与函数作卷积；更一般的做法是把该核换成满足卷积恒等式的任意函数对。

#definition[Sonin 核偶][设 $L > 0$，$M$ 与 $K$ 属于加权空间 $C_(-1)(0, L]$，即存在 $p > -1$ 及 $[0, L]$ 上的连续函数 $m$ 使 $M(x) = x^p m(x)$。若对一切 $x in (0, L]$ 有
$ (M * K)(x) = integral_0^x M(x - tau) K(tau) dif tau = 1 $，
则称 $(M, K)$ 为 $(0, L]$ 上的 Sonin 核偶。]

由核 $M$ 定义的左、右一般分数阶积分为
$ (I_(a^+)^((M)) f)(x) = integral_a^x M(x - u) f(u) dif u ， (I_(b^-)^((M)) f)(x) = integral_x^b M(u - x) f(u) dif u $。
Riemann–Liouville 型导数由 $D_(a^+)^((K)) f = (I_(a^+)^((K)) f)'$ 给出，Caputo 型导数则把 $f'$ 放进积分号：$D_(a^+)^((K), *) f (x) = integral_a^x K(x - u) f'(u) dif u$。

#theorem[一般分数阶微积分的基本定理][设 $(M, K)$ 为 $(0, b - a]$ 上的 Sonin 核偶，$f in C_(-1)(a, b]$。则对 $x in (a, b)$ 有
$ (D_(a^+)^((K)) I_(a^+)^((M)) f)(x) = f(x) $，
而当 $f in C^1_(-1)(a, b]$ 时
$ (I_(a^+)^((M)) D_(a^+)^((K), *) f)(x) = f(x) - f(a) $。
右端算子满足相应的公式。]

#proof[在积分号下交换积分次序，卷积恒等式 $M * K = 1$ 使内层积分化为恒等算子；Caputo 型公式多出的项来自对 $f'$ 的分部积分。]

一般积分对核的卷积封闭：$I^((M_1)) I^((M_2)) = I^((M_1 * M_2))$，左右两端皆然。取幂函数核 $h_alpha (lambda x) = (lambda x)^(alpha - 1) / Gamma(alpha)$，则 $(h_alpha (lambda x), lambda h_(1 - alpha)(lambda x))$ 是核偶，由此回到经典的 Riemann–Liouville 积分；核偶在变换 $(M, K) arrow.r (lambda^(-1) K, lambda M)$ 下不变。

若把线性尺度换成严格递增的连续可微函数 $psi$，则左端 $psi$-Riemann–Liouville 积分为
$ (I_(a^+)^(alpha, psi) f)(x) = 1 / Gamma(alpha) integral_a^x (psi(x) - psi(t))^(alpha - 1) psi'(t) f(t) dif t $。

#theorem[尺度共轭与半群性质][设 $psi$ 在 $[a, b]$ 上连续可微且 $psi' > 0$。则对 $x in [a, b]$ 与 $F : bb(R) -> E$，
$ (I_(a^+)^(alpha, psi)(F compose psi))(x) = (I_(psi(a)^+)^alpha F)(psi(x)) $。
若 $E$ 为 Banach 空间且 $f$ 在 $[a, b]$ 上连续，则 $alpha, beta > 0$ 时
$ I_(a^+)^(alpha, psi) I_(a^+)^(beta, psi) f = I_(a^+)^(alpha + beta, psi) f $。]

#proof[作变量替换 $u = psi(t)$，积分化为以 $psi(a)$ 为锚点的经典积分；半群律随即由经典情形的 Beta 函数计算得到。]

相应的 Caputo 型 $psi$-导数把 $psi'^(-1) f'$ 放在积分号下，当 $0 < alpha < 1$ 时满足 Volterra 反演 $I_(a^+)^(alpha, psi) D_(a^+)^(alpha, psi, *) f = f - f(a)$，并可展开为带分数阶积分余项的 $psi$-Taylor 公式。若阶 $alpha(t, s)$ 依赖于两个变量，则积分核为 $(t - s)^(alpha(t, s) - 1) / Gamma(alpha(t, s))$；当 $alpha(t, dot)$ 在 $[a, t]$ 上连续且严格为正、$f$ 连续时积分存在，常阶情形退化为经典积分。

加权共形导数从另一角度推广一阶导数：
$ T_psi f (t) = lim_(epsilon -> 0) (f(t + epsilon psi(t)) - f(t)) / epsilon $。
当 $psi(t) != 0$ 时，它与经典可微性等价，且 $T_psi f (t) = psi(t) f'(t)$；若局部微分同胚 $phi$ 满足 $phi'(t) = psi(t)^(-1)$，则 $T_psi f = (f compose phi^(-1))' compose phi$，即共形导数只是时间重参数化后的普通导数，逐次迭代亦然，在端点处需改取右极限。

Prabhakar 核 $e_(rho, mu)^gamma (omega; x) = x^(mu - 1) E_(rho, mu)^gamma (omega x^rho)$ 给出另一族重要核；它在正参数下非负，在正半轴上光滑，并满足 $dif^n / dif x^n e_(rho, mu)^gamma = e_(rho, mu - n)^gamma$。

#theorem[Prabhakar 核的 Laplace 变换][设 $"Re"(rho) > 0$，$"Re"(mu) > 0$，$"Re"(s) > 0$ 且 $abs(omega s^(-rho)) < 1$，则
$ integral_0^infinity e^(- s x) e_(rho, mu)^gamma (omega; x) dif x = s^(-mu) (1 - omega s^(-rho))^(-gamma) $。]

#proof[将 Prabhakar 函数展开为幂级数，逐项积分并使用 $integral_0^infinity e^(- s x) x^(mu - 1) dif x = Gamma(mu) s^(-mu)$，再按几何级数求和。]

以它为核的积分算子 $E_(rho, mu, omega, a+)^gamma f (x) = integral_a^x e_(rho, mu)^gamma (omega; x - u) f(u) dif u$ 满足半群律 $E_(rho, mu, omega, a+)^gamma E_(rho, nu, omega, a+)^sigma = E_(rho, mu + nu, omega, a+)^(gamma + sigma)$，其导数算子在开区间上与它互为逆；在 $sigma = -gamma$ 时它退化为 Riemann–Liouville 积分。

在核中乘上阻尼因子 $e^(- rho (t - s))$ 即得缓变型积分 $I_(a^+)^(alpha, rho)$。

#proposition[指数规范的共轭][设 $rho in bb(R)$，$alpha > 0$。则
$ (I_(a^+)^(alpha, rho) v)(t) = e^(- rho t) (I_(a^+)^alpha w)(t) $，其中 $w(s) = e^(rho s) v(s)$；
且对 $C^1$ 函数，缓变型的 Caputo 型导数满足同样的共轭关系。]

#proof[被积函数中 $e^(- rho (t - s)) e^(rho s) = e^(- rho t)$ 可提出积分号，导数情形再对规范变换后的函数使用经典结论。]

由 Volterra 迭代得到的预解核给出缓变型分数阶 Gronwall 不等式，其 Mittag–Leffler 型的界要求 $rho >= 0$。

在全直线上，Weyl 积分 $D_+^nu f (x) = Gamma(-nu)^(-1) integral_0^infinity t^(-nu - 1) f(x - t) dif t$（$"Re"(nu) < 0$）给出复阶微分积分：$e^(c x)$ 是特征函数，Schwartz 函数上 Weyl 型与 Caputo 型导数重合，并满足半群律。

#theorem[Weyl 微分积分的 Fourier 乘子公式][设 $f in L^1(bb(R))$ 且 $D_+^nu f in L^1(bb(R))$。则对一切 $lambda != 0$，
$ hat(D_+^nu f)(lambda) = (i lambda)^nu hat(f)(lambda) $，
其中 $hat(f)(lambda) = integral_bb(R) e^(- i lambda x) f(x) dif x$。]

#proof[先在 Schwartz 空间上把 $D_+^nu$ 写成平移不变的卷积并计算核的 Fourier 变换，再以 $L^1$ 逼近推广到可积函数。]

在 $L^2$ 框架下，记 $H_alpha(0, T; E) = I_(0^+)^alpha (L^2(0, T; E))$，其逆算子记作 $partial_t^alpha$。当 $alpha > 1 / 2$ 时，$H_alpha$ 中的函数有连续代表且在 $0$ 处取零；$v in H_(1 + sigma)$ 当且仅当 $v'$ 属于 $H_sigma$。Mittag–Leffler 核 $t^(alpha - 1) E_(alpha, alpha)(- lambda t^alpha)$ 在 $(0, T)$ 上的 $L^1$ 范数关于 $lambda$ 与 $T$ 一致有界。此外，带权广义非奇异核算子可化为第二类 Volterra 方程，并在 $H^1(a, b)$ 上满足无边界项的分部积分公式。

== 频率包络：Sobolev 空间上的乘子、微分与 Hardy 代数

设 $E$ 为有限维实向量空间，赋以勒贝格测度，$F$ 为复 Hilbert 空间。对 $s in bb(R)$，记 $H^s(E, F)$ 为 $L^2(E, F)$ 中满足
$ (1 + norm(xi)^2)^(s/2) cal(F) u(xi) in L^2(E, F) $
的函数所成的空间，其范数即该加权函数的 $L^2$ 范数；这里 $cal(F) u$ 表示 $u$ 的 $L^2$ 傅里叶变换。当 $r >= s$ 时有自然包含 $H^r(E, F) arrow.r.hook H^s(E, F)$，它在傅里叶侧的作用是乘以 $(1 + norm(xi)^2)^((r - s)/2)$。权函数 $1 + norm(xi)^2$ 的幂次刻画了频率的大小：指数越大，对高频成分的惩罚越重。

#definition[傅里叶乘子与相位传播算子][
设 $m in L^infinity(E)$。符号为 $m$ 的傅里叶乘子是 $H^s(E, F)$ 上的有界线性算子 $T_m$，由等式
$ cal(F)(T_m u)(xi) = m(xi) cal(F) u(xi) $
几乎处处确定。若 $omega in C(E, bb(R))$ 且 $t in bb(R)$，则相位传播算子 $"exp"(i t omega(D))$ 是符号为 $e^(i t omega(xi))$ 的乘子，并且是酉算子。
]

乘子的全部信息都记录在符号之中：符号有界保证算子在每个 $H^s(E, F)$ 上有界。因此，频率侧的乘法、截断与相位旋转可以统一地搬到 Sobolev 空间上处理。微分同样如此，它在傅里叶侧表现为乘以线性函数，因而只损失一个阶。

#proposition[方向导数][
对每个 $v in E$，符号 $2 pi i lr(chevron.l xi, v chevron.r) (1 + norm(xi)^2)^(-1/2)$ 定义有界线性算子 $D_v : H^s(E, F) -> H^(s - 1)(E, F)$。当 $E = bb(R)$ 且 $v = 1$ 时，它就是一维微分 $partial_x$；当 $s > 3/2$ 时，该算子与经典微分相容。
]

一般方向上的导数与一维情形完全相同，只是把线性函数换成与该方向的内积。指数 $1/2$ 的衰减恰好补偿一次微分带来的频率增长，因此 $D_v$ 在 $H^s$ 上保持有界；高阶导数以及由它们生成的微分算子可以按同一方式逐次复合得到，其变体无需另行讨论。

#theorem[Sobolev 嵌入与对数凸性][
若 $"dim" E < 2 s$，则 $H^s(E, F)$ 连续嵌入 $L^infinity(E, F)$。又设 $r <= s$，$alpha in [0, 1]$，并令 $theta = (1 - alpha) r + alpha s$，则
$ norm(u)_(H^theta) <= norm(u)_(H^r)^(1 - alpha) norm(u)_(H^s)^alpha. $
]
#proof[嵌入由 $"dim" E < 2 s$ 时权函数 $(1 + norm(xi)^2)^(-s)$ 的可积性与 Cauchy–Schwarz 不等式得到；对数凸性则是对加权 $L^2$ 范数应用 Hölder 不等式的结果。]

实值性也可以在频率侧刻画，这使它与乘子理论自然地结合起来：函数取实值，当且仅当其傅里叶变换关于原点共轭对称。

#definition[实值元素][
称 $u in H^s(E)$ 为实值的，若其 $L^2$ 傅里叶变换几乎处处满足 $overline(cal(F) u(xi)) = cal(F) u(-xi)$。实值元素全体构成 $H^s(E)$ 的实向量子空间。
]

若乘子的符号满足 $overline(m(xi)) = m(-xi)$ 几乎处处，则 $T_m$ 保持实值性。特别地，色散关系 $omega$ 为奇函数时，相位传播算子保持实值性，因为此时符号 $e^(i t omega(xi))$ 本身关于原点共轭对称。

在一维情形，取符号函数为乘子即得 Hilbert 变换，并由此得到 Hardy 投影。

#definition[Hilbert 变换与 Hardy 投影][
$H^s(bb(R))$ 上的 Hilbert 变换 $cal(H)$ 是符号为 $-i op("sgn")(xi)$ 的傅里叶乘子。令
$ P_+ = (1/2)(I + i cal(H)), quad P_- = (1/2)(I - i cal(H)), $
分别称为正、负频率投影。由符号直接算出 $cal(H)^2 = -I$、$P_+ + P_- = I$ 与 $P_+ P_- = 0$，故二者是互补的投影。
]

#theorem[Hardy 代数与二次恒等式][
设 $s > 1/2$，则逐点乘法是 $H^s(bb(R))$ 上的连续双线性运算，且正频率部分在乘法下封闭：
$ P_-(P_+ u dot P_+ v) = 0. $
当 $s > 3/2$ 时，微分对乘法满足 Leibniz 法则。又设 $r > 1/2$ 且 $g in H^r(bb(R))$，则
$ g dot cal(H) g = (-i)(P_+ g)^2 + i (P_- g)^2, $
特别地 $P_+(g dot cal(H) g) = (-i)(P_+ g)^2$。
]
#proof[在傅里叶侧，$P_+$ 的符号是正半轴的示性函数，故正频率函数的乘积仍为正频率函数。二次恒等式由展开 $g = P_+ g + P_- g$ 得到：$cal(H)$ 在正、负频率上分别等于 $-i$ 与 $i$，而交叉项由乘法的交换律相消。
]

上述恒等式表明，Hilbert 变换与逐点乘法的组合在二次项上可以完全由正、负频率部分表出；这正是 Hardy 代数结构在 Sobolev 空间中的体现。

== Hilbert C\*-模上的可伴随算子、闭值域与分解

设 $A$ 为 C\*-代数，$E$、$F$ 为 $A$ 上的完备 Hilbert C\*-模，其取值于 $A$ 的内积记为 $chevron.l x, y chevron.r_A$。复线性映射 $T: E -> F$ 称为可伴随的，如果存在复线性映射 $T^*: F -> E$ 使
$ chevron.l T x, y chevron.r_A = chevron.l x, T^* y chevron.r_A quad (x in E, y in F) $。
此时 $T^*$ 唯一，称为 $T$ 的伴随。$E$ 上的可伴随自同态构成 C\*-代数，记作 $"End"_A(E)$；取 $A = bb(C)$ 即回到 Hilbert 空间上的有界算子。

#definition[谱序][在 $"End"_A(E)$ 中，$T >= 0$ 指存在 $S$ 使 $T = S^* S$，由此生成的偏序称为谱序。代数 $A$ 本身带有 C\*-代数的谱序。]

谱序可以完全由内积读出，因而序的论证可以逐点进行。

#proposition[序的内积判别][对 $S, T in "End"_A(E)$，有 $S <= T$ 当且仅当 $chevron.l x, S x chevron.r_A <= chevron.l x, T x chevron.r_A$ 对一切 $x in E$ 成立。特别地，$T >= 0$ 当且仅当每个 $chevron.l x, T x chevron.r_A$ 为正；标量界有同样的形式，$r <= T$ 当且仅当 $r chevron.l x, x chevron.r_A <= chevron.l x, T x chevron.r_A$ 对一切 $x$ 成立，上界 $T <= r$ 同理。两个可交换正算子的乘积仍为正；与 $C$、$C'$ 都可交换的算子也与 $(C C')^(1/2)$ 可交换，正可逆元与其平方根之积可逆。在 $A$ 中，共轭保持正性，且若 $0 <= u$、$0 <= v$、$0 <= mu$ 并对所有 $a in A$ 有 $norm(a u a^*) <= mu norm(a v a^*)$，则 $u <= mu v$。]

#proof[正向由正元的平方根表示与内积的 C\*-等式得到；反向对 $T - S$ 作连续函数演算。共轭情形先用平方根表示证明 $a u a^*$ 为正，再把范数控制化为序控制。]

对子集 $S subset E$，$S^perp$ 是与 $S$ 中每个向量都正交的向量所成的闭子模。子模 $M$ 称为正交可补的，如果每个 $x in E$ 都能写成 $x = m + n$，其中 $m in M$、$n in M^perp$。这一分解是下面判据的基础。

#theorem[Arambašić 满射性判据][设 $T: E -> F$ 可伴随。则 $T$ 满射当且仅当存在 $c > 0$ 使 $norm(T^* y) >= c norm(y)$ 对一切 $y in F$ 成立，也当且仅当存在 $m > 0$ 使 $chevron.l y, T T^* y chevron.r_A >= m chevron.l y, y chevron.r_A$ 对一切 $y$ 成立。把 $T$ 换成 $T^*$，得到 $T^*$ 满射与 $T$ 的双侧范数界、双侧内积界等价；自伴情形因此也由这两组双侧界刻画。]

#proof[满射时 $T^*$ 的下界由开映射定理给出；反之，$T^*$ 的下界迫使 $T$ 的值域闭且正交补为零。]

作为直接推论：若 $T$ 有下界，即存在 $c > 0$ 使 $norm(T x) >= c norm(x)$，则 $T^* T$ 在 $"End"_A(E)$ 中可逆，并且
$ norm((T^* T)^(-1))^(-1) <= T^* T <= norm(T)^2 $；
单射且值域闭时同样如此。$T$ 满射则 $T T^*$ 可逆。自同态 $U in "End"_A(E)$ 可逆当且仅当 $U$ 为双射；若 $U$ 与 $U^*$ 都单射且 $U$ 的值域闭，则 $U$ 可逆。值域稠密的可伴随映射，其伴随必为单射。

#theorem[闭值域与 Douglas 分解][设 $S: E -> F$ 可伴随且值域闭。则存在正交投影 $P in "End"_A(F)$，$P^2 = P = P^*$，使 $"ran" P = "ran" S$，并且 $"ran" S^*$ 在 $E$ 中闭且正交可补。对任意可伴随的 $T: G -> F$，以下条件等价：$"ran" T subset.eq "ran" S$；存在可伴随的 $D: G -> E$ 使 $T = S D$；存在 $lambda > 0$ 使 $T T^* <= lambda S S^*$；存在 $mu > 0$ 使 $norm(T^* y) <= mu norm(S^* y)$ 对一切 $y$ 成立。]

#proof[值域闭时 $S S^*$ 在 $"ran" S$ 上可逆，用连续函数演算构造支撑在该子模上的投影；分解先由算子控制构造压缩的 $D$，再验证它可伴随。]

#definition[ℓ² 直和与 L² 模][设 $I$ 为任意指标集。$ell^2(I, E)$ 由使 $i mapsto chevron.l x_i, x_i chevron.r_A$ 在 $A$ 中无条件可和的族 $(x_i)_(i in I)$ 组成，内积逐项相加，$chevron.l x, y chevron.r_A = sum_(i in I) chevron.l x_i, y_i chevron.r_A$；所得模完备，且每个元素按坐标展开为无条件收敛级数。对测度空间 $(Omega, mu)$，在平方可积函数空间上以内积 $integral chevron.l f(omega), g(omega) chevron.r_A dif mu(omega)$ 得到预 Hilbert C\*-模，其完备化记作 $L^2_A(Omega, E, mu)$；当 $A = bb(C)$ 时它与通常的 $L^2$ 空间等距同构。]

若可伴随算子族 $(R_i)_(i in I)$ 满足 Bessel 型条件 $sum_(i in I) chevron.l R_i x, R_i x chevron.r_A <= C chevron.l x, x chevron.r_A$，则分析算子 $R: E -> ell^2(I, F)$，$R x = (R_i x)_i$ 可伴随，其伴随与框架算子由无条件级数给出：
$ R^* y = sum_(i in I) R_i^* y_i, quad R^* R x = sum_(i in I) R_i^* R_i x $。
可测算子族在测度空间上有平行的叙述，把求和换成积分即可。

#example[判据的尖锐性][取 $A = bb(C)$，$E = bb(C)$，$F = bb(C)^2$。等距嵌入 $z mapsto (z, 0)$ 满足 $m = M = 1$ 的双侧范数界与内积界，却不满射；坐标投影 $(z_1, z_2) mapsto z_1$ 满射，却不满足任何下界。因此满射性不能只靠双侧界判定，必须区分 $T$ 与 $T^*$。在非标量的 $A$ 上，$L^2$ 模的范数可以严格小于 Bochner 意义下的 $L^2$ 范数。]

== Feichtinger 分割、融合框架与 Grassmannian 框架

设 $bb(K)$ 为实数域或复数域，$H$ 为 $bb(K)$ 上的内积空间。向量族 $(v_i)_(i in iota)$ 称为 Riesz 序列，若存在常数 $0 < A <= B$，使对任意有限支集的系数族 $(c_i)$ 有
$ A sum_i abs(c_i)^2 <= norm(sum_i c_i v_i)^2 <= B sum_i abs(c_i)^2 . $

#definition[有限个 Riesz 序列的并][称 $(v_i)_(i in iota)$ 可分解为有限个 Riesz 序列的并，若存在正整数 $N$ 以及指标集的两两不交的分割 $Q_1, dots, Q_N$，其并为 $iota$，并且每个限制族 $(v_i)_(i in Q_j)$ 都是 Riesz 序列。]

该性质在重新编号与线性等距同构下不变；正交归一族、Hilbert 基以及由非零向量组成的有限框架都是它的特例。核心结论是下述分割定理，它由有限子族的一致分割经紧性延拓得到。

#theorem[Feichtinger 分割定理][设 $H$ 为完备 Hilbert 空间，$(v_i)_(i in iota)$ 是非空指标集上的 $(A, B)$-Hilbert 框架，且 $inf_i norm(v_i) > 0$。则 $(v_i)$ 可分解为有限个 Riesz 序列的并，且各部分可取统一的 Riesz 界；特别地，紧框架与 Parseval 框架在同样条件下亦然。]

#proof[对每个有限子族先用混合特征多项式的实稳定性与交错族论证得到一致的有限染色，再以紧性抽取全局染色。]

一致正下界不可削弱：在 $ell^2(bb(N))$ 中，把零向量接在标准正交基之前所得的 Parseval 框架不是有限个 Riesz 序列的并；即使所有向量非零，也存在范数下确界为零的 $(1, 3)$-框架破坏结论。另一方向是定量的选择定理。

#theorem[稠密 Riesz 选择定理][存在绝对常数 $C > 0$，使对任意 $B$-Bessel 族、任意 $epsilon in (0, 1)$ 以及任意两两不交的有限块 $(J_j)$，只要每块满足 $C B / epsilon^4 <= abs(J_j)$，就可以从每块中选出一个向量，使所得子族构成 $(1 - epsilon, 1 + epsilon)$-Riesz 序列。]

#proof[先处理正交归一族与单块情形，再对一般 Bessel 族作块间正交化与扰动估计。]

块的互不相交性与界中出现的因子 $B$ 都是必要的。

融合框架用子空间代替向量。设 $(V_i)_(i in iota)$ 是 $H$ 的闭子空间族，$P_i$ 为到 $V_i$ 的正交投影，$(v_i)$ 为正权。

#definition[融合框架][若存在 $0 < A <= B$，使对一切 $f in H$ 有
$ A norm(f)^2 <= sum_i v_i^2 norm(P_i f)^2 <= B norm(f)^2 , $
则称 $(V_i, v_i)$ 为 $(A, B)$-融合框架；当 $A = B$ 时称为紧融合框架，当 $A = B = 1$ 时称为 Parseval 融合框架。]

若每个 $V_i$ 上给定局部框架 $(phi_(i, j))_j$，则整体族 $(v_i phi_(i, j))$ 的框架性与 $(V_i, v_i)$ 的融合框架性互相等价，并且界可以相乘，这是局部到整体定理。融合框架有自然的分析算子 $C_V$、综合算子 $D_V = C_V^*$ 与框架算子 $S_V = D_V C_V$。

#theorem[融合框架的算子刻画][设各权为正。则 $(V_i, v_i)$ 是融合框架当且仅当 $S_V$ 可逆；它是 $A$-紧融合框架当且仅当 $S_V = A "id"_H$。此时有重构公式
$ f = sum_i v_i^2 P_i S_V^(-1) f , $
且综合算子的 Moore–Penrose 伪逆为 $C_V S_V^(-1)$。]

#proof[由 $S_V$ 的自伴正性与框架不等式分别得到下界与可逆性；重构公式由综合算子的无条件收敛级数展开给出。]

在有限维情形，$(V_i, 1)$ 是融合框架当且仅当这些子空间张成全空间，其典范对偶仍为融合框架，紧融合框架与正交融合基都与自身典范对偶重合。相应的势为 $sum_(i, j) "Re" op("tr")(P_i P_j) = "Re" op("tr")(S_V^2)$，它非负且在酉等价下不变。

#theorem[融合框架势的极值刻画][有限维空间上的无权融合框架的势在给定维数与向量个数下有下界；取等当且仅当框架算子为恒等算子的倍数，即该融合框架是紧的。]

最后考虑单位范数框架。有限族 $(Phi_i)_(i in iota)$ 的相干度定义为 $mu(Phi) = max_(i != j) abs(lr(chevron.l Phi_i, Phi_j chevron.r))$，指标集至多一个元素时取为零。

#theorem[Welch 界及其等号情形][设 $E$ 为 $d$ 维内积空间，$m$ 为向量个数，$m >= 2$ 且 $d > 0$。则每个单位范数框架满足
$ sqrt(frac(m - d, d (m - 1))) <= mu(Phi) , $
且等号成立当且仅当 $(Phi_i)$ 是等角紧框架。]

#proof[把相干度与框架算子的 Hilbert–Schmidt 范数用 Gram 矩阵的迹表示，再作平方并估计偏差。]

紧框架在相干度上取到极小的称为 $1$-Grassmannian 框架；有限维空间中单位范数紧框架的集合是紧的，故当 $1 <= d <= m$ 时这类极小框架存在。调和框架给出显式例子：取实离散 Fourier 矩阵的 $d$ 个正交行的列，即得 $m$ 个向量的 $m/d$-紧单位范数框架。Naimark 补把紧框架与余维空间中的紧框架配对，并给出最优相干度的对偶关系 $mu_(m, m - d) = frac(d, m - d) mu_(m, d)$。平面情形有精确答案。

#corollary[平面线堆积][对 $m >= 2$，平面中 $m$ 个单位向量的最小相干度为 $cos(pi / m)$，由等角分布的调和框架取到。]

分割定理所用的混合特征多项式方法也适用于复 Hermitian 矩阵。对多项式逐系数取实部，可把复行列式多项式投到实系数多项式；若 $S$ 为 Hermitian 矩阵而各 $B_i$ 半正定，则移位的混合特征多项式在实数域上分裂且首项系数为正。由此得到两个结论：独立复秩一随机外积的特征多项式期望等于相应混合特征多项式，且交错族保证存在一个正概率的实现满足谱界；对各向同性的向量族，可把指标集分成 $r$ 份，使每份的外积和有谱界。特别地，对满足 $0 <= T <= 1$ 且对角元不超过 $alpha >= 1/2$ 的半正定矩阵，存在 $r$-染色使每个颜色对应的子矩阵仍被 $alpha$ 控制。

== 度量图上的 Sobolev 空间、Schrödinger 谱与长期行列式

设 $G$ 是度量多重图：它由顶点集 $V$、有界边集 $cal(E)_b$ 与射线集 $cal(R)$ 组成，每条有界边 $e$ 带有正长度 $ell_e$ 并连接两个端点，每条射线附着于一个顶点；$G$ 的点集由顶点以及各边与射线上的坐标参数构成，其上的距离由边长度诱导。顶点间的组合步行是沿边正向或反向的有限步，长度为所经边长之和；任意两点间的分段坐标步行由若干段边或射线上的坐标区间组成，长度为 $sum_i |t_i - s_i|$。若函数在每条边与射线上均为 $1$-Lipschitz，则沿任一从 $x$ 到 $y$、长度为 $L(gamma)$ 的分段步行 $gamma$ 有 $ |f(y) - f(x)| <= L(gamma) $。

#definition[可容许度量图][称 $G$ 可容许，若它是连通的（顶点集非空且任意两顶点可由组合步行连接）、局部有限（每个顶点只邻接有限条半边）、有界边与射线至多可数，且存在 $ell_0 > 0$ 使 $ell_e >= ell_0$ 对所有有界边成立。顶点集、有界边集与射线集均有限时，称 $G$ 为有限图。]

去掉全部射线得到的有界核与 $G$ 同为步行连通的。在半径 $R > 0$ 处截断每条射线，得到无射线的有限图 $Sigma_R$ 及其边界顶点 $xi_r(R)$；

以下设 $G$ 无射线且只有有限条有界边。

#definition[Sobolev 形式域][记 $L^2(Gamma) = plus.o.big_(e in cal(E)_b) L^2(0, ell_e)$，$cal(H)^1(Gamma) = plus.o.big_e H^1(0, ell_e)$。给定 Dirichlet 顶点集 $D subset V$，形式域 $cal(Q)_D(Gamma)$ 是 $cal(H)^1(Gamma)$ 的闭子空间，由在每个顶点处各邻接半边上的迹相等、且在 $D$ 中顶点处取零的元组成；$D = emptyset$ 时即得整体连续的 $H^1(Gamma)$。]

形式域中的元在每条边上有连续代表，并在顶点处有连续取值（孤立顶点处取零），相应的 $L^2$ 嵌入为单射。每条边上有 Morrey 型 $1/2$-Hölder 估计 $ |u(x) - u(y)| <= sqrt(|x - y|) norm(u'_e) $，并有定量插值不等式 $ norm(u)_infinity^2 <= eta norm(u')^2 + (max_e ell_e^(-1) + eta^(-1)) norm(u)^2 $。

#theorem[紧性][形式域到 $L^2(Gamma)$ 的自然嵌入是紧算子，其像在 $L^2(Gamma)$ 中稠密；$cal(Q)_D(Gamma)$ 中的有界列有弱收敛子列，且其连续代表在 $C(Gamma)$ 中一致收敛。]

#proof[由边上的插值不等式与 Arzelà–Ascoli 定理得到一致紧性，再与弱紧性合并即得。]

在形式域上取实位势 $q in L^2(Gamma)$ 与顶点 $delta$-耦合 $alpha : V -> bb(R)$，定义对称双线性型 $ frak(a)_q (u, w) = integral u' w' + integral q u w + sum_(v in.not D) alpha(v) u(v) w(v) $。令 $A_q = sum_(v in.not D) |alpha(v)| + sqrt(L) norm(q)$，其中 $L$ 为总长度，并令 $c(q) = A_q (max_e ell_e^(-1) + 2(A_q + 1)) + 1$，则移位型 $frak(a)_q + c lr(chevron.l u, w chevron.r)_(L^2)$ 在 $c >= c(q)$ 时以 $1/2$ 为强制常数。

#theorem[变分谱][当 $c >= c(q)$ 时，移位型给出紧的自伴预解式 $(cal(L)(q) + c)^(-1)$。由 Courant–Fischer 极小极大公式定义的特征值 $lambda_0(q) <= lambda_1(q) <= dots$ 单调不减并趋于 $+infinity$，$L^2(Gamma)$ 有由相应特征函数构成的标准正交基；复化之后实、复两种极小极大刻画一致。]

#proof[强制性与前述紧性使预解式成为紧自伴算子，再应用谱定理与极小极大原理。]

谱对数据单调：若 $frak(a)_(q_1) <= frak(a)_(q_2)$ 则 $lambda_k(q_1) <= lambda_k(q_2)$；常位势 $c$ 使每个特征值平移 $c$；若 $ |q_1 - q_2| <= M $ 几乎处处，则 $ |lambda_k(q_1) - lambda_k(q_2)| <= M $；位势弱收敛时固定指标的特征值收敛（计重数），强收敛时特征值映射连续。区间图上自由 Kirchhoff 型的基态特征值为零，在端点加 Dirichlet 条件后则严格为正。

设 $cal(D)_0(Gamma) subset plus.o.big_e H^2(0, ell_e)$ 为与 $q$ 无关的算子域。分部积分给出 $ frak(a)_q (U, w) = lr(chevron.l cal(L)(q) U, w chevron.r)_(L^2) $；形式域中的弱解唯一提升为算子域中的元，弱特征函数亦然。在度量树中，测地凸性与道路连通性等价，任意连续道路的像包含其端点的测地线段；非空紧连通子集有唯一最近点，任意两个不交的紧连通子集有唯一的桥。有限度量树上的长度测度有限，测地线段的测度等于两点距离，闭管状邻域测地凸，其长度随半径的增长是 Lipschitz 的，且每个中间长度都由某个闭连通子集取得。实树到任意 $p$-Banach 空间（$0 < p <= 1$）的 Lipschitz 扩张成立，并带有显式常数 $ (2727/400) 9^(1/p - 1) $。

截断图 $Sigma_R$ 上存在唯一的多尾 Dirichlet Green 函数 $G_R$，满足 $ Delta_(Sigma_R) G_R = nu_R - n_H delta_b $，其中 $nu_R = sum_r lambda_r(R) delta_(xi_r(R))$，且 $sum_r lambda_r(R) = n_H$。当 $R -> infinity$ 时 $lambda_r(R) = 1 + O(R^(-1))$，而 $G_R$ 在紧集上与 $R$ 相差一致有界。

#theorem[长期行列式的零点与重数][设 $G$ 连通、有限且非空，$S(z)$ 为单步键散射算子，$F(z) = op("det")(1 - S(z))$。则 $F$ 是整函数，在实轴之外无零点，满足变换 $z -> -z$ 下的函数方程与关于虚轴的 Schwarz 反射对称 $overline(F(z)) = F(-overline(z))$。在每个实波数 $k_0$ 处，$F$ 的解析消失阶等于 $1 - S(k_0)$ 的核的维数；特别地，$F$ 在零点的消失阶为 $1 + beta(G) = 2 - chi(G)$，在 $k_0 != 0$ 处则等于 Kirchhoff 特征值 $k_0^2$ 的几何重数，也等于变分特征频率序列中取到 $|k_0|$ 的指标个数。]

#proof[消失阶与散射核维数的相等由一阶导数的 Fredholm 型展开得到，重数与 Kirchhoff 谱的对应则由散射矩阵在实波数处的显式 Kirchhoff 公式给出。]

记 $Phi(z) = L + i F'(z)/F(z)$。它在 $F$ 的零点之外解析，在全平面亚纯，并满足奇反射对称；在上半平面有迹展开 $L + i sum_(m >= 0) op("tr")(D S(z)^(m+1))$ 及按周期轨道分组的展开。实零点按重数加权的 $1/(1+r^2)$ 可和，单位圆盘内的零点总数有统一的 Blaschke 上界，竖直线上的带状估计保证可选取使 $F$ 无零点的横坐标。

#theorem[Poisson 表示][对任意 $k_0 in bb(R)$ 与 $epsilon > 0$，$op("Re") Phi(k_0 + i epsilon)$ 等于按重数对 $F$ 的全部实零点求和的 Poisson 核的绝对收敛级数；令 $epsilon -> 0^+$，该表达式与任意 Schwartz 检验函数配对收敛到按重数计的迹。]

== 正规化算子与亚正规算子

设 $X$ 为复巴拿赫空间，$H$ 为复希尔伯特空间，$T$ 为其上的有界线性算子。闭子空间 $M subset H$ 称为约化 $T$，如果 $M$ 与它的正交补都对 $T$ 不变；此时 $norm(T) = max(norm(T|_M), norm(T|_M^perp))$，且 $T$ 正规当且仅当 $T|_M$ 与 $T|_M^perp$ 都正规。约化对幂封闭：若 $M$ 约化 $T$，则 $M$ 约化每个 $T^n$，并且 $T^n|_M = (T|_M)^n$；约化还具有传递性，即 $M$ 约化 $T$ 而 $N subset M$ 约化 $T|_M$ 时，$N$ 也约化 $T$。具有闭的非平凡约化子空间的算子称为可约的，否则称为不可约的。

#definition[正规化算子与亚正规算子][
算子 $T$ 称为正规化的，如果对每个整数 $k >= 1$ 都有 $norm(T^k) = norm(T)^k$；若 $T$ 在每个闭不变子空间上的限制都正规化，则称 $T$ 遗传正规化，若只要求闭约化子空间上的限制正规化，则称 $T$ 完全正规化。希尔伯特空间上的 $T$ 称为亚正规的，如果 $T T^* <= T^* T$；称为拟正规的，如果 $T$ 与 $T^* T$ 交换。
]

正规化算子的各次幂仍正规化，完全正规化算子在闭约化子空间上的限制的各次幂也正规化。亚正规算子满足 $norm(T^* x)^2 <= norm(T^2 x) norm(x)$；在复希尔伯特空间上，正规化可由数值半径达到算子范数等若干等价条件刻画。另有如下刚性：若 $N$ 正规、$U$ 为酉算子、$norm(X) <= 1$ 且 $X N = U X$，则 $N$ 为酉算子；可逆算子 $S$ 及其逆都是压缩时，$S$ 为酉算子。

#theorem[紧完全正规化算子的正规性][
复希尔伯特空间上每个紧的完全正规化算子都是正规的；维数不超过 $2$ 的复希尔伯特空间上的算子正规化当且仅当它正规。
]
#proof[紧情形由谱的离散性结合完全正规化在闭约化子空间上的限制性质得到；二维情形由直接的矩阵计算给出。]

设 $(Lambda, mu)$ 为测度空间。常纤维直积分 $integral_Lambda^plus.o H dif mu$ 即空间 $L^2(Lambda, mu; H)$。本性有界的算子场 $omega |-> T(omega)$ 诱导可分解算子 $integral_Lambda^plus.o T(omega) dif mu$；当各纤维为标量算子时得到可对角化算子。可分解算子的和、乘积、幂与伴随都是逐纤维的：在 $sigma$-有限测度空间上，其算子范数等于纤维范数的本性上确界，两个可分解算子相等当且仅当算子场几乎处处相等，它正规当且仅当几乎所有纤维正规，可对角化算子总是正规的。强可测算子场给出更一般的可分解算子，代数运算、范数、伴随与正规性的逐纤维刻画依然成立；算子范数可测的场必强可测，反之不然。

#theorem[Cho 定理][
设 $(Lambda, mu)$ 为 $sigma$-有限测度空间，$T$ 为本性有界的算子场。则可分解算子 $integral_Lambda^plus.o T(omega) dif mu$ 的数值半径等于纤维数值半径的本性上确界；限制到可测集 $E$ 所对应的支撑子空间上时，数值半径等于纤维数值半径在 $E$ 上的本性上确界。
]
#proof[数值半径由二次型刻画，逐纤维计算后取本性上确界即可；可测集对应的支撑子空间约化每个可分解算子，并与 $E$ 上的直积分等距同构。]

若可分解算子在每个可测集上的限制的数值半径都等于其范数，则几乎处处的纤维满足 $w(T(omega)) = norm(T(omega))$；强可测意义下的可分解算子若完全正规化，则几乎处处的纤维都正规化。

亚正规算子的谱具有精细结构。$T - mu 1$ 仍亚正规，$T$ 的每个特征空间都约化 $T$；紧的亚正规算子以及有限维复希尔伯特空间上的亚正规算子都是正规的，可逆亚正规算子的逆仍亚正规。极因子可补上核空间上的投影而延拓为等距算子，当 $T$ 与 $T^*$ 的核相同时该延拓为酉算子；若模长算子对应 $norm(T)$ 的特征空间 $M$ 有限维，则 $M$ 约化 $T$。点谱、残余谱与连续谱划分 $sigma(T)$，正规算子的残余谱为空；乘积的非零点谱与非零本质谱在交换因子次序时不变。

#theorem[Coburn–Weyl 定理][
设 $T$ 为复希尔伯特空间上的亚正规算子，$sigma_w(T)$ 为其 Weyl 谱，$pi_(00)(T)$ 为有限重孤立特征值之集。则 $sigma(T) without sigma_w(T) = pi_(00)(T)$；特别地，$sigma(T)$ 的每个孤立点都是特征值。
]
#proof[若 $mu$ 不是 $sigma(T)$ 的聚点，则 $T - mu 1$ 在其核的正交补上可逆；结合亚正规算子的 Fredholm 指标为零时核与伴随的核相同，即得所述刻画。]

#theorem[Putnam 不等式][
设 $T$ 为复希尔伯特空间上的亚正规算子，$m_2$ 为平面勒贝格测度。则 $pi norm(T^* T - T T^*) <= m_2(sigma(T))$。特别地，若 $sigma(T)$ 的平面测度为零，则 $T$ 正规。
]
#proof[用 Vitali 圆盘覆盖控制自换位子在谱的圆盘覆盖上的贡献，再以圆盘堆积的自换位子界合并各项；零面积情形下不等式迫使自换位子为零。]

由此，谱可数的亚正规算子必正规。

#example[二维见证][
在 $bb(C)^2$ 上取 $ell^2$ 范数。幂零移位 $S(z_1, z_2) = (z_2, 0)$ 的谱为 $lr(\{0\})$，它不正规、不亚正规，并违反 Putnam 不等式，说明亚正规假设不可略去。反射 $(z_1, z_2) |-> (z_1, -z_2)$ 的谱为 $lr(\{1, -1\})$，Weyl 谱为空。单侧移位在 $ell^2(bb(N))$ 上亚正规，谱为闭单位圆盘，且在 Putnam 不等式中取等。
]

== 弱\*下半连续的对偶重赋范与幂型弱\*渐近一致凸性

设 $X$ 为实 Banach 空间，$X^*$ 为其对偶，赋以弱\*拓扑 $sigma(X^*, X)$，并记 $B_(X^*)$ 为原对偶范数下的闭单位球。本节讨论 $X^*$ 上与原范数等价的范数，并要求其单位球在弱\*拓扑下封闭。这一要求看似只是拓扑条件，却恰好保证该范数是某个与 $X$ 线性同胚的 Banach 空间的对偶范数，因此构造这类范数的问题可以完全在 $X$ 上完成。

#definition[弱\*下半连续的对偶范数][设 $N$ 是 $X^*$ 上与原对偶范数等价的范数。称 $N$ 为弱\*下半连续的，若对每个 $t > 0$，集合 $lr(\{ x^* in X^* | N(x^*) <= t \})$ 都是弱\*闭集；等价地，$N$ 关于弱\*拓扑下半连续。由 Banach–Alaoglu 定理与双极定理，这又等价于存在 $X$ 上的一个等价范数，使 $N$ 恰为赋此范数后 $X$ 的对偶范数。]

#theorem[预对偶实现][设 $X$ 为实 Banach 空间。$X^*$ 上任一等价的弱\*下半连续对偶范数 $N$，都是某个实 Banach 空间 $Y$ 的典范对偶范数；这里 $Y$ 与 $X$ 线性同胚，即存在线性同构 $T : X -> Y$，使 $T$ 与 $T^(-1)$ 均连续。]

#proof[令 $B = lr(\{ x^* in X^* | N(x^*) <= 1 \})$。$B$ 是弱\*闭的绝对凸集，又因 $N$ 与原范数等价而含于 $B_(X^*)$ 的某个倍数之内，故由 Banach–Alaoglu 定理弱\*紧。由双极定理，$B$ 是其极集 $lr(\{ x in X | forall x^* in B, abs(lr(chevron.l x, x^* chevron.r)) <= 1 \})$ 的极集，而该极集是 $X$ 中闭的绝对凸吸收集，其 Minkowski 泛函给出 $X$ 上的一个等价范数。以此范数记 $Y$，则 $B$ 恰为 $Y$ 的对偶单位球，因而 $N$ 是 $Y$ 的对偶范数；完备性由范数的等价性保持。]

为使所构造的对偶范数具有良好的凸性，需要度量对偶单位球在弱\*拓扑下被削薄的速率，这正是 Szlenk 导集所刻画的对象。

#definition[Szlenk 导集与停止时间][设 $K subset X^*$ 为弱\*紧凸集，$epsilon > 0$。$K$ 的 $epsilon$-导集由 $K$ 中这样的点 $x^*$ 组成：$x^*$ 的每个弱\*邻域 $V$ 都满足 $"diam"(V inter K) > epsilon$。递归地令 $s_epsilon^0 (K) = K$，$s_epsilon^(n+1) (K) = s_epsilon (s_epsilon^n (K))$，并简记 $s_epsilon^n = s_epsilon^n (B_(X^*))$。尺度 $epsilon$ 处的停止时间定义为使 $s_epsilon^n = emptyset$ 成立的最小 $n$；若这样的 $n$ 不存在，则记为 $infinity$。]

#theorem[单尺度重赋范][设 $X$ 为实 Banach 空间，$n >= 1$，$epsilon in (0, 1]$。若 $s_epsilon^n = emptyset$，则 $X^*$ 上存在等价的弱\*下半连续对偶范数，使其对偶单位球的 Szlenk 导集在相应尺度下同样在有限步内变为空集。]

#proof[导集序列的有限步消失给出单位球的一个由弱\*闭凸集组成的有限分层。在每一层上用弱\*开切片作局部修正，并把各层修正量作和，得到一个弱\*闭绝对凸集；其 Minkowski 泛函即为所求范数。修正量的一致有界保证该范数与原范数等价，弱\*闭性则直接给出下半连续性。]

单尺度结果只处理一个固定尺度；要得到幂型估计，需把各二进尺度上的信息组合起来。

#theorem[二进尺度的组合][设存在 $M >= 2$，使得对每个 $k in bb(N)$，尺度 $2^(-(k+1))$ 处的停止时间有限且不超过 $M^(k+1)$。则 $X^*$ 上存在等价的弱\*下半连续对偶范数，其对偶单位球在各二进尺度处的停止时间仍具有幂型上界。]

#proof[对每个二进尺度应用单尺度重赋范，得到一族等价的弱\*下半连续对偶范数，再按适当权重把它们叠加为闭绝对凸集并取 Minkowski 泛函。凸组合保持弱\*下半连续性与范数的等价性，而权重的选取使各尺度上的导集估计同时成立，从而给出幂型停止时间。]

最后说明这类重赋范带来的凸性收益。称 $X^*$ 上的对偶范数具有弱\*一致 Kadec–Klee 性质，若对每个 $epsilon > 0$ 存在 $delta > 0$，使得单位球中任一弱\*收敛于 $x^*$ 且两两距离不小于 $epsilon$ 的序列 $(x_n^*)$ 都满足 $norm(x^*) <= 1 - delta$；若 $delta$ 可取为 $c epsilon^p$ 的形式（$c > 0$，$p >= 1$），则称该范数具有幂型 $p$ 的弱\*一致 Kadec–Klee 性质。弱\*渐近一致凸性则要求对偶单位球的弱\*闭凸子集在直径超过 $epsilon$ 时，能通过弱\*切片相对收缩一个只依赖于 $epsilon$ 的量；当该收缩量与 $epsilon^p$ 同阶时，称为幂型 $p$ 的弱\*渐近一致凸性。

#theorem[幂型弱\* UKK 推出幂型弱\*渐近一致凸性][设 $Y$ 为实 Banach 空间，$p >= 1$。若 $Y$ 的对偶范数具有幂型 $p$ 的弱\*一致 Kadec–Klee 性质，则该对偶范数是幂型 $p$ 弱\*渐近一致凸的。]

#proof[反设存在直径超过 $epsilon$ 而不能按所需量收缩的弱\*闭凸集，则可由它归纳地抽出一列相互分离的弱\*收敛序列，其极限的范数仍任意接近 1，这与幂型弱\*一致 Kadec–Klee 性质给出的收缩量矛盾；分离量的选取使指数 $p$ 得以保持。]

综合单尺度与二进组合两条定理可知：若原对偶单位球在各二进尺度上的停止时间被幂型界控制，则 $X$ 可等价重赋范，使其对偶范数弱\*下半连续，并保持同样形式的停止时间估计；再配合上面的幂型定理，即可在适当情形下得到幂型弱\*渐近一致凸的对偶范数。

== 变形指数函数、时序级数与周期 Green 算子

设 $p in bb(C)$ 且 $norm(p) <= 1$。Mahler 的变形指数函数由幂级数
$ f_p (z) = sum_(j=0)^infinity frac(p^(binom(j, 2)), j!) z^j $
定义。此时级数在全平面绝对收敛，$f_p$ 为整函数并关于 $(p, z)$ 联合连续；$f_0 (z) = 1 + z$，$f_1 (z) = e^z$，$f_(-1) (z) = cos z + sin z$。逐项求导给出延迟方程 $f_p' (z) = f_p (p z)$，更一般地
$ frac(d^n, dif t^n) f_a (b t) = a^(binom(n, 2)) b^n f_a (a^n b t) . $
其增长受 $norm(f_p (z)) <= e^(norm(z))$ 控制，增长阶不超过 $1$；当 $norm(p) < 1$ 时增长阶为零。

#theorem[延迟方程的全局唯一性][
设 $norm(p) <= 1$。整函数 $y$ 满足 $y' (z) = y(p z)$ 且 $y(0) = 1$ 当且仅当 $y = f_p$。
]
#proof[反复求导可知 $y$ 在原点的 $k$ 阶导数为 $p^(binom(k, 2))$，与 $f_p$ 的 Taylor 系数一致。]

$f_p$ 的有限逼近是二项变形多项式
$ F_(N, p) (X) = sum_(j=0)^N binom(N, j) p^(binom(j, 2)) X^j , $
它满足两尺度递推 $F_(N+1, p) (X) = F_(N, p) (X) + X F_(N, p) (p X)$。当 $0 < p < 1$ 时，对 $N$ 归纳可知 $F_(N, p)$ 有 $N$ 个单负实根 $r_0 > r_1 > dots > r_(N-1)$，相邻根严格分离：$r_(i+1) < r_i / p$。令 $c_(N, i) = -1 / (N r_i)$，则
$ F_(N, p) (z / N) = product_(i=0)^(N-1) (1 + c_(N, i) z) , quad sum_(i=0)^(N-1) c_(N, i) = 1 , quad c_(N, i+1) < p c_(N, i) . $

#theorem[Hadamard 乘积分解][
设 $0 < p < 1$。存在严格递减的正数序列 $(c_i)_(i in bb(N))$，满足 $c_(i+1) <= p c_i$、$sum_i c_i = 1$ 与 $sum_i c_i^2 = 1 - p$，使
$ f_p (z) = product_(i=0)^infinity (1 + c_i z) . $
于是 $f_p$ 的零点恰为负实数 $a_i = -1 / c_i$，且全为单根；最大倒数根满足 $c_0 >= 1 - p$。
]
#proof[由 $F_(N, p) (z / N) arrow.r f_p (z)$ 的局部一致收敛以及倒数根的几何衰减界，用序列紧性取极限即得。]

$f_p$ 的 $k$ 次 Taylor 截断 $f_(p, k) (X) = sum_(j=0)^k frac(p^(binom(j, 2)), j!) X^j$ 在 $0 < p <= 1/4$ 时满足严格 $4$-对数凹性，因而由 Kurtz 判据分裂为 $k$ 个单负实根；写成 $product_(i=0)^(k-1) (1 + c_i X)$ 时仍有 $c_0 >= 1 - p$。反之，若 $p > 1/2$ 且 $k >= 2$，则 $f_(p, k)$ 必有非实根。

#definition[Peano–Baker 级数][
设 $B$ 为含单位元的完备实 Banach 代数，$p : bb(R) -> B$ 在 $[0, b]$ 上有界且可积。令
$ E_p (t) = sum_(k=0)^infinity I_k (t) , $
其中 $I_0 = 1$，$I_k (t)$ 是乘积 $p(s_1) p(s_2) dots p(s_k)$ 在 $0 <= s_k <= dots <= s_1 <= t$ 上的逐次积分；以 $E_p^("op")$ 记乘法次序相反的级数。
]

#theorem[Volterra 方程与 Liouville–Jacobi 公式][
级数在 $[0, b]$ 上一致收敛，其和连续并满足 $E_p (t) = 1 + integral_0^t p(s) E_p (s) dif s$，该积分方程的连续解唯一。$E_p$ 几乎处处可微且 $E_p' (t) = p(t) E_p (t)$，$p$ 连续时逐点成立。若 $p$ 取值于矩阵代数，则
$ op("det") E_p (t) = exp lr(( integral_0^t op("tr") p(s) dif s )) . $
]

以 $-p$ 替换 $p$ 的级数与反向级数互为逆元；若 $p(t)$ 与 $integral_0^t p$ 交换，则 $E_p^("op") (t) = exp(integral_0^t p(s) dif s)$，而连续的不交换路径说明该等式一般不成立。由此得到非齐次线性方程 $U' = A(t) U + F(t)$、$U(0) = C$ 的常数变易解
$ U(t) = E_A (t) lr(( C + integral_0^t E_(-A) (s) F(s) dif s )) , $
它在 Carathéodory 意义下唯一，系数连续时为古典 $C^1$ 解；矩阵情形中，两侧 Sylvester 方程 $U' = A U + U B + P$ 由两个方向的级数组合求解，而严格下三角块路径的级数在第二项处截断，给出闭式解。

矩形矩阵 Riccati 方程 $W' + W P W + W B - A W - Q = 0$、$W(0) = W_0$ 通过 Radon 分块线性化求解。令 $cal(M)(t) = mat(delim: "(", A(t), Q(t); P(t), B(t))$，并写
$ mat(delim: "(", W_1(x); W_2(x)) = E_(cal(M)) (x) mat(delim: "(", W_0; 1) . $
则 $W_1 W_2^(-1)$ 是 Carathéodory 解；反之，该初值问题在 $[0, x_0]$ 上有解当且仅当 $W_2$ 在其上处处可逆，此时解唯一并等于 $W_1 W_2^(-1)$。对偶的线性化给出相容恒等式 $U_2 W_1 = U_1 W_2$ 与 $op("det") U_2 = exp(-integral_0^x (op("tr") A + op("tr") B)) op("det") W_2$。已知满足 $Y(0) = 0$ 的特解时，规范变换把方程化为齐次二次方程 $U' + U R U = 0$，其中 $R(t) = E^("op")_(-(B + P Y)) (t) P(t) E_(A - Y P) (t)$，解由 $W_0$ 与 $1 + integral_0^x R$ 构成的 Möbius 公式给出，其存在性等价于该分母的可逆性。标量与 $1 times 2$ 的例子表明解可在有限时刻爆破，而取 $Q = -1$ 的例子显示特解爆破时其他解仍可整体存在。

转向周期问题。记 $chevron.l f chevron.r_T = frac(1, T) integral_0^T f(t) dif t$。周期函数导数的平均为零；对凸函数 $g$ 有周期 Jensen 不等式 $g(chevron.l u chevron.r_T) <= chevron.l g(u(t)) chevron.r_T$，$g$ 严格凸且 $u$ 非常数时严格成立，并伴随相应的 Bregman 恒等式；单调函数的扩张割线斜率处处非负，局部 $C^3$ 函数的二次 Taylor 余项有双侧估计。对标量滤波方程 $z' = -a z + p$，当 $0 < T$、$0 < a$、$p$ 连续且 $T$-周期时，唯一的 $T$-周期响应为
$ z(t) = frac(1, 1 - e^(-a T)) integral_0^T e^(-a u) p(t - u) dif u , $
并满足 $chevron.l z chevron.r_T = a^(-1) chevron.l p chevron.r_T$；正弦输入被映为同频正弦，算子关于参数可微。条件 $a > 0$ 不可去：$a = 0$、$p equiv 1$ 时不存在 $2 pi$-周期解。

最后考虑二阶方程 $u'' + p u' + l u = h$，其中 $p, l, h$ 连续且 $omega$-周期。称算子在周期 $omega$ 处非共振，若伴随一阶系统的发展算子 $Psi$ 满足 $1 - Psi(omega)$ 可逆；这等价于齐次方程只有零的 $omega$-周期解。

#theorem[周期 Green 算子][
在非共振条件下，存在关于 $(t, s)$ 联合连续、关于 $t$ 以 $omega$ 为周期的核 $G(t, s)$，其时间导数在对角线上有单位跳跃 $partial_t G(t, t^+) - partial_t G(t, t^-) = 1$，使得
$ u(t) = integral_0^omega G(t, s) h(s) dif s $
是方程唯一的 $omega$-周期 $C^2$ 解。
]
#proof[把二阶方程写成伴随一阶系统，用预解式 $(1 - Psi(omega))^(-1)$ 修正自由传播子即得分段核。]

若 $G$ 在 $[0, omega]^2$ 上为正，则非负强迫被映入正锥，并得到逐点下界与 $C^1$ 稳定性估计。正性有两类充分条件：算子分解为 $(u' + a_1 u)' + a_2 (u' + a_1 u)$ 且 $integral_0^omega a_1 > 0$、$integral_0^omega a_2 > 0$；或 Chu–Fan–Torres 条件 $0 <= integral_0^omega l(t) w_p (t) w_(1, -p) (t) dif t$ 且 $lr(( integral_t^(t+omega) w_(-p) )) lr(( integral_t^(t+omega) l^+ w_p )) <= 4$，其中 $w_q (t) = exp(integral_0^t q)$，$w_(1, q) (t) = w_q (omega) integral_0^t w_q + integral_t^omega w_q$。

#example[无阻尼常系数情形][
对 $u'' + xi^2 u = h$（$xi > 0$），非共振等价于 $sin(xi omega / 2) != 0$，此时
$ G(t, s) = cases(frac(cos(xi (t - s - omega / 2)), 2 xi sin(xi omega / 2)) & "若" s <= t, frac(cos(xi (t - s + omega / 2)), 2 xi sin(xi omega / 2)) & "否则") . $
当 $0 < xi < pi / omega$ 时 $G$ 在 $[0, omega]^2$ 上严格为正；当 $xi = pi / omega$ 时仍非共振但 $G(0, 0) = 0$，故这一正性条件是尖锐的。
]

== Sturm–Liouville 方程的 Prüfer 相位、结点与谱

设 $a < b$，$q in L^1([a, b])$ 为实值可积函数，$lambda in bb(R)$。我们先在 Carathéodory 意义下理解正则方程

$ -y'' + q(x) y = lambda y, quad x in [a, b]. $

#definition[Carathéodory 解][设 $q in L^1([a, b])$。称函数对 $(y, y')$ 是方程在 $[a, b]$ 上的 Carathéodory 解，若 $y$ 与 $y'$ 在 $[a, b]$ 上连续，且对一切 $x in [a, b]$ 有

$ y(x) = y(a) + integral_a^x y'(t) dif t, quad y'(x) = y'(a) + integral_a^x (q(t) - lambda) y(t) dif t. $]

这个定义对限制到子区间、在公共端点处按 $C^1$ 条件拼接以及线性组合封闭，并且关于势与谱参数的同步平移 $(q, lambda) arrow.r (q + c, lambda + c)$ 以及反射 $x arrow.r a + b - x$ 保持不变。等价地，$y$ 在 $[a, b]$ 上绝对连续，而 $y'' = (q - lambda) y$ 几乎处处成立；若 $q$ 连续，则解自动属于 $C^2([a, b])$。阶梯势的例子表明，当 $q$ 仅为可积时 $C^2$ 正则性不可指望。

初值问题在 $[a, b]$ 上存在唯一解。记 $S$ 与 $C$ 为满足 $S(a) = 0$，$S'(a) = 1$ 以及 $C(a) = 1$，$C'(a) = 0$ 的两个解。任意解可写成 $y = y(a) C + y'(a) S$，且 Green–Lagrange 恒等式给出 Wronskian 恒为 $1$。特别地，非零解的每个零点都是简单的，而 $L^1$ 型的 Grönwall 估计给出解对势、谱参数与初值的定量连续依赖。

Prüfer 相位 $theta$ 是方程

$ theta'(t) = cos^2 theta(t) + (lambda - q(t)) sin^2 theta(t), quad theta(a) = 0 $

的 Carathéodory 解，相应的振幅为 $r(x) = exp(integral_a^x (1 - lambda + q(t)) sin theta(t) cos theta(t) dif t)$，于是 $S = r sin theta$。相位在每个使 $theta = k pi$ 的点处以方向导数 $1$ 横截穿过，故 $S$ 的零点恰为相位取 $k pi$ 之点，内零点只有有限多个；若 $theta(b) = m pi$，则内部零点恰有 $m - 1$ 个。

#lemma[Sturm–Prüfer 比较][若 $q_2 <= q_1$ 几乎处处成立且 $lambda_1 <= lambda_2$，则对一切 $x in [a, b]$ 有

$ theta(x; q_1, lambda_1) <= theta(x; q_2, lambda_2). $

若 $lambda_1 < lambda_2$，则对 $x in (a, b]$ 严格不等。]

#proof[相位方程的右端关于 $q$ 单调递减、关于 $lambda$ 单调递增，对相应的 Volterra 积分方程作 Grönwall 比较即得非严格不等式；严格性由相位在 $(a, b]$ 上的严格正性推出。]

终端相位还满足高能估计：当 $lambda > 0$ 时，

$ sqrt(lambda) (b - a) - frac(integral_a^b abs(q(t)) dif t, sqrt(lambda)) - pi <= theta(b; q, lambda), $

因而 $theta(b; q, lambda) -> +infinity$。

#theorem[Dirichlet 特征值与结点计数][设 $a < b$，$q in L^1([a, b])$。对每个整数 $m >= 1$，存在唯一的实数 $lambda_m = lambda_m(q; a, b)$ 使 $theta(b; q, lambda_m) = m pi$。它满足 $S(b; q, lambda_m) = 0$，且反之 $S(b; q, lambda) = 0$ 蕴含 $lambda$ 是某个 $lambda_m$。序列 $lambda_1 < lambda_2 < dots$ 严格递增，关于势单调不减，并满足平移律 $lambda_m(q + c) = lambda_m(q) + c$；对常势 $q = c$ 有 $lambda_m = c + (m pi / (b - a))^2$。归一化特征函数 $phi_m$ 在 $(a, b)$ 内恰有 $m - 1$ 个零点。]

#proof[终端相位关于 $lambda$ 连续且严格递增，并在 $lambda -> +infinity$ 时趋于无穷，由介值定理得存在唯一性。零点计数来自相位横截地穿过 $k pi$；单调性与平移律分别由比较引理与相位的平移不变性给出，其余性质由 Green–Lagrange 恒等式推出。]

更精确地，取 $phi_m$ 为 $L^2$ 归一化的 $S(dot.op; q, lambda_m)$，则 $phi_m(b) = 0$，$phi_m'(a) > 0$，且不同指标的特征函数互相正交。内部结点 $T_(i m)$ 是相位取 $i pi$ 的唯一内点，$1 <= i < m$；它们严格递增，$phi_m$ 的零点集恰为 $lr(\{ T_(1 m), dots, T_(m - 1, m) \})$，并且限制到左子区间时仍有 $lambda_i(q; a, T_(i m)) = lambda_m(q; a, b)$。结点对势的平移不变，而对常势有 $T_(i m) = a + (i / m) (b - a)$。

加权方程 $-(y')' + q y = lambda w y$ 的理论平行成立。设 $w, q in L^1([a, b])$ 且 $w$ 几乎处处有正下界，并取分离边界条件 $y(a) cos gamma + y'(a) sin gamma = 0$，$y(b) cos delta + y'(b) sin delta = 0$，其中 $gamma in (0, pi]$，$delta in [0, pi)$。

#theorem[分离边界条件的加权谱][在上述假设下，对每个 $n in bb(N)$ 存在唯一的 $lambda_n$ 使初值为 $theta(a) = pi - gamma$ 的加权 Prüfer 相位满足 $theta(b) = n pi + (pi - delta)$。相应特征函数在 $(a, b)$ 内恰有 $n$ 个零点，基态在 $(a, b)$ 上严格为正；特征值关于指标严格递增、关于势单调不减，并满足 $lambda_n(w, q + c w) = lambda_n(w, q) + c$。当 $w$ 为常数 $c_w$ 且 $(gamma, delta) = (pi, 0)$ 时，$lambda_n = lambda_(n + 1)(q) / c_w$。]

#proof[加权相位的比较定理与严格谱单调性给出存在唯一性；由相位横截穿过 $k pi$ 得到结点计数，由 Green–Lagrange 恒等式得到按权 $L^2$ 归一化的特征函数系的正交性。]

对第 $m$ 个 Dirichlet 模态与 $1 <= i < m$，令

$ a_(i m) = integral_(T_(i m))^b lr(( frac(phi_m(x), phi_m'(T_(i m))) ))^2 dif x, quad b_(i m) = integral_a^(T_(i m)) lr(( frac(phi_m(x), phi_m'(T_(i m))) ))^2 dif x, $

并定义阶梯因子 $H_(i m)$：在 $x <= T_(i m)$ 处取 $a_(i m)$，在 $x > T_(i m)$ 处取 $-b_(i m)$；再令 $K_(i m) = H_(i m) phi_m^2$。尽管 $H_(i m)$ 在结点处跳跃，核 $K_(i m)$ 仍属于 $C^1([a, b])$，因为 $phi_m(T_(i m)) = 0$；此外 $integral_a^b K_(i m)(x) dif x = 0$。

#theorem[特征值与结点的可微性][对每个 $1 <= p <= infinity$，泛函 $q arrow.r lambda_m(q; a, b)$ 与 $q arrow.r T_(i m)(q; a, b)$ 在 $L^p([a, b])$ 上连续可微且严格 Fréchet 可微，其导数分别由

$ D lambda_m (h) = integral_a^b phi_m(x)^2 h(x) dif x, quad D T_(i m) (h) = integral_a^b K_(i m)(x) h(x) dif x $

给出；两个导数均不为零。]

#proof[变分公式由 Green–Lagrange 恒等式分别在 $[a, b]$ 与 $[a, T_(i m)]$ 上对扰动势展开得到。核 $K_(i m)$ 的 $C^1$ 正则性及其有界性保证配对泛函连续，余项的一致估计给出严格 Fréchet 可微性。]

在 $1 < p$ 时还有更弱的连续性：若 $u_n$ 在 $L^p([a, b])$ 中弱收敛于 $u_0$ 且 $lambda_n -> lambda_0$，则初值解、基本解与 Prüfer 相位在 $[a, b]$ 上一致收敛，从而特征值、归一化特征函数与内部结点都收敛，特征值的水平集是弱序列闭的。结点泛函的取值充满 $(a, b)$：对任意目标点 $t in (a, b)$，存在本性有界势 $q$ 使 $lambda_m(q) = 0$ 且 $T_(i m)(q) = t$，在每个 $L^p$ 中亦然；但结点泛函关于势既不单调也不反单调。

最后给出基态的唯一性判据。

#theorem[Picone 恒等式与基态唯一性][设两组加权分离边界问题具有相同的边界角 $(gamma, delta)$，比较解 $u$ 在 $(a, b)$ 上不为零。则对任意解 $v$ 有

$ 0 <= integral_a^b lr(( (q_1 - lambda_1 w_1) - (q_2 - lambda_2 w_2) )) v(x)^2 dif x. $

若 $u$ 与 $v$ 在 $(a, b)$ 上均无零点且等号成立，则 $q_1 - lambda_1 w_1 = q_2 - lambda_2 w_2$ 几乎处处成立。特别地，若两势之差几乎处处保号，则它必几乎处处为零。]

#proof[在比较解不为零的闭子区间上展开加权的 Picone 恒等式，边界项由分离边界条件消去，积分即得所求不等式。等号迫使 Picone 表达式消失，由此推出两势几乎处处相等。]

作为特例，记 $lambda_0(q)$ 为零势对应的基态特征值，则对任意 $q in L^1([a, b])$ 有

$ op("ess inf") q <= lambda_0(q) - lambda_0(0) <= op("ess sup") q. $

== 可注入性、近似有限维性与算子代数的分类

设 $H$ 为复 Hilbert 空间，$M subset.eq cal(B)(H)$ 为 von Neumann 代数。

#definition[可注入性与近似有限维性][称 $M$ 是#emph[可注入的]，如果存在从 $cal(B)(H)$ 到 $M$ 的 $C^*$-条件期望；称 $M$ 是#emph[近似有限维的]，如果存在一列递增的有限维含单位 $*$-子代数，它们生成的 von Neumann 代数为 $M$。]

这两个性质都在空间酉共轭下不变。全代数 $cal(B)(H)$ 与标量代数总是可注入的，有限维 von Neumann 代数总是近似有限维的，$cal(B)(ell^2(bb(N)))$ 则同时具有两种性质。对角代数可注入且近似有限维，却不是因子。

对离散群 $G$，左正则酉算子 $lambda_g$ 在 $ell^2(G)$ 上生成群 von Neumann 代数 $L(G)$，其上有典范迹态 $tau_G(x) = chevron.l delta_1, x delta_1 chevron.r$。

#theorem[群 von Neumann 代数的可注入性障碍][若 $L(G)$ 可注入，则 $G$ 是顺从群。特别地，当 $alpha$ 至少含两个元素时，$L(bb(F)_alpha)$ 不可注入。]

#proof[把有界一致连续函数 $f$ 的对角乘法算子 $M_f$ 与条件期望给出的有限维逼近结合，利用 $lambda_g M_f lambda_g^* = M_(L_g f)$ 取弱算子极限，即得 $G$ 上的不变均值。]

若 $G$ 的每个非单位元的共轭类都无限，则 $L(G)$ 是因子。自由群 $bb(F)_2$ 的群 von Neumann 代数是作用在可分 Hilbert 空间上的无限维因子，有忠实迹态，却不可注入。

在 II₁ 型因子 $(M, D)$ 中，投影格与维数函数满足下述结论。

#theorem[维数函数的可数可加性与谱分解][对两两正交的投影列 $p_n$，有 $D("sup"_n p_n) = sum_n D(p_n)$。任一投影 $p$ 与 $r <= D(p)$ 都含有维数为 $r$ 的子投影，维数为 $1/N$ 的投影可扩充为 $N times N$ 矩阵单位系。若 $x in M_+$ 且 $x <= C 1$，令 $p_k = e_((k C / N, infinity))(x)$，则 $frac(C, N) sum_(k=1)^(N-1) p_k <= x <= frac(C, N) sum_(k=0)^(N-1) p_k$。对任意 $y in M$ 与 $t >= 0$，谱投影 $e_((t, infinity))(y^* y)$ 与 $e_((t, infinity))(y y^*)$ Murray–von Neumann 等价。]

#proof[谱夹逼由正算子的谱截断得到，维数可加性由投影的分割与单调性推出，极分解给出两个谱投影的等价。]

此外，$M$ 上存在唯一的正规忠实迹态，它在投影上与 $D$ 一致，唯一性由 Dixmier 的酉平均得到。有限维含单位 $*$-子代数具有 Artin–Wedderburn 矩阵单位系，且包含关系可以适配；由循环群 $bb(Z)/L bb(Z)$ 上的矩阵单位可构造离散 Fourier 投影，从而得到自伴族的等迹铺砌。可注入且带忠实正规迹态的 von Neumann 代数上存在超迹，并由此得到 Følner 正交归一族。

#theorem[可分可注入 II₁ 型因子的唯一性][可分可注入 II₁ 型因子在 $*$-同构意义下唯一。]

#proof[用矩阵单位的二进加细把有限维子代数穷竭改造成二进矩阵单位塔，Fourier 铺砌与超迹保证该塔在迹范数下稠密，其换位代数与整个因子的换位代数相同；再由迹态的唯一性推出同构。]

维数群一侧的分类由超自然数给出。记 $bb(Q)(s)$ 为既约分母整除 $s$ 的有理数构成的有序 Abel 群，以 $1$ 为序单位。

#theorem[Glimm 的超自然数分类][设 $s, t$ 为超自然数。则 $(bb(Q)(s), 1) tilde.eq (bb(Q)(t), 1)$ 当且仅当 $s = t$；存在把 $k$ 倍单位元送到 $m$ 倍单位元的有序群同构，当且仅当 $k s = m t$；存在不固定单位的有序群同构，当且仅当存在正整数 $k, m$ 使 $k s = m t$，等价地，$s$ 与 $t$ 的无限指数素数相同，且只在有限多个素数处指数不同。]

#proof[有序群同构由单位元的像唯一决定，即 $phi(x) = phi(1) x$，于是分类化为分母整除条件的算术比较，素数指数刻画由此得到。]

特别地，$bb(Q)(s)$ 加法循环当且仅当 $s$ 是自然数，而 $bb(Q)(2^infinity)$ 与 $bb(Q)(3^infinity)$ 不同构。Bratteli 图 $B$ 给出有序单纯形维数群 $G_B$；若 $B$ 幺元且本原，则 $G_B$ 的每个严格正元都是序单位，其上的正规化态与投影权重列一一对应。

在 $C^*$-代数一侧，对含单位的有序 $C^*$-代数 $A$，迹态空间 $T(A)$ 取弱 $*$ 拓扑，迹态与 $K_0(A)$ 的配对给出实值同态。Elliott 不变量由有序 $K_0$（含单位类）、$K_1$ 与 $T(A)$ 及其配对组成，$*$-同构诱导不变量的同构。矩阵代数的基例是 $"Ell"(M_k(bb(C))) tilde.eq "Ell"(M_m(bb(C)))$ 当且仅当 $k = m$；二进 UHF 代数的各阶段可分、单、核，且有唯一迹态。若干例子表明各项假设不可省：$bb(C)$ 与 $M_2(bb(C))$ 的 $K_0$ 相同却不同构，纯无限性不能省略，$bb(C) times bb(C)$ 可分且核却不单。

最后考虑中心分解。设 $N$ 为可分 Hilbert 空间上的 von Neumann 代数，带循环分离单位向量。取一列可数的中心投影与弱算子稠密子代数作骨架，在 Cantor 空间上构造支配它们的有限 Borel 测度；$N$ 的中心投影恰为可测集上的谱投影。由此得到纤维 von Neumann 代数，几乎处处的纤维是因子，且几乎处处近似有限维；纤维上的矩阵单位塔可以用 Borel 编码粘合成 $N$ 中的有限维子代数塔。

#theorem[Connes–Haagerup 定理][作用在可分 Hilbert 空间上的 von Neumann 代数可注入，当且仅当它近似有限维。]

#proof[可注入蕴含近似有限维：先用 Tomita–Haagerup 约化归到有循环分离单位向量的情形，再作上述中心分解；纤维代数几乎处处是可注入因子，因而几乎处处近似有限维，于是纤维上的矩阵单位塔可粘合成所需的有限维子代数塔。反向由 Haagerup 交叉积的逼近子代数给出。]

== 算子代数分类中的 Haagerup 约化与 K 理论指数

设 $N$ 是可分希尔伯特空间 $K$ 上的冯·诺依曼代数，$Omega in K$ 是循环且分离的单位向量，$(sigma_t)$ 是相应的模自同构群。令 $G = bb(Z)[1/2]$ 为二进有理数群，$K' = l^2(G, K)$，其上有平移酉算子 $lambda_h$。

#definition[二进交叉积][代数 $N$ 在 $K'$ 上按 $(pi(x) xi)(g) = U(-g) x U(g) xi(g)$ 作用，其中 $U(t)$ 是模酉群；如此生成的冯·诺依曼代数记为 $tilde(N)$。在 $K'$ 上令 $(tilde(J) xi)(g) = U(-g) J (xi(-g))$，并以 $tilde(H)$ 记相应的正模算子，支撑在 $0$ 处的向量 $tilde(Omega)$ 称为真空。]

模数据可以完全由有界算子给出。设 $K_r$ 是 $N$ 的自伴元作用于 $Omega$ 所张成的实子空间的闭包，$P$ 是到 $K_r$ 的实正交投影，$Q$ 是到 $i K_r$ 的实正交补的投影，后者恰为换位代数的实子空间。令 $H = 1 + P - Q$，$T = P + Q - 1$，$R = sqrt(H(2 - H))$，则 $T = J R$，而 $J$ 是反线性的对合酉算子。

#theorem[有界 Tomita 恒等式][若 $Omega$ 对 $N$ 循环，则换位实子空间与 $i K_r$ 实正交；对任意 $y in tilde(N)$ 有
$ sqrt(2 - tilde(H)) (y tilde(Omega)) = sqrt(tilde(H)) tilde(J) (y^* tilde(Omega)) $ 。]
#proof[实正交投影给出 $H$ 的谱分解。关键步骤是预解式引理：对自伴的 $y' in N'$ 与 $lambda > 0$，取 $x in N$ 使 $lambda chevron.l x Omega, b^* Omega chevron.r + lambda^(-1) chevron.l b Omega, x^* Omega chevron.r = chevron.l b Omega, y' Omega chevron.r$ 对一切 $b in N$ 成立，将其极化即得 $R J y' J R = lambda H x (2 - H) + lambda^(-1) (2 - H) x H$，再取平方根。]

Haagerup 的约化由一列扰动的酉群给出。取平移酉算子 $lambda(2^(-n))$ 的 Borel 分支对数 $b_n in (0, 2 pi]$，令 $a_n = 2^n b_n$，$h_n = e^(-a_n / 2)$，$V_n(t) = e^(-i t a_n) tilde(U)(t)$。

#theorem[Haagerup 约化定理][固定点代数 $M_n = lr(\{ y in tilde(N) | forall t in bb(R), V_n(t) y V_n(-t) = y \})$ 构成递增的塔。映射 $E_n(y) = 2^n integral_0^(2^(-n)) V_n(t) y V_n(-t) dif t$ 是到 $M_n$ 的保单位完全正条件期望，在正元上忠实，且 $E_n(pi(x))$ 依弱算子拓扑收敛于 $pi(x)$。归一化向量 $Omega_n = norm(h_n tilde(Omega))^(-1) h_n tilde(Omega)$ 给出的态 $tau_n(y) = norm(h_n tilde(Omega))^(-2) chevron.l h_n tilde(Omega), y h_n tilde(Omega) chevron.r$ 在 $M_n$ 上是忠实的迹，并且 $union.big_n M_n$ 在 $tilde(N)$ 中弱算子稠密。]
#proof[迹性来自对 $M_n$ 上 KMS 恒等式的整函数解析延拓；单调性来自分支对数的倍增关系，稠密性则由 $E_n$ 的收敛性与 $pi(N)$ 的稠密性得到。]

有序 $K_0$ 群是分类的主要不变量。对含对合的半环 $A$，以 $cal(V)(A)$ 记投影的稳定化幺半群，$K_0(A)$ 为它的 Grothendieck 群，正锥取 $cal(V)(A)$ 的像，并记 $u_A = [1_A]_0$。该构造对同态函子化，并满足 $K_0(A times B) tilde.eq K_0(A) times K_0(B)$。

#proposition[迹态配对][若 $tau$ 是 $A$ 上的迹态，则存在唯一的群同态 $K_0(tau) : K_0(A) -> bb(R)$ 使 $K_0(tau)([n, p]_0) = op("Re") sum_i tau(p_(i i))$；当 $tau$ 忠实，它在非零矩阵投影上严格为正。特别地，正锥为尖锥时 $u_A$ 是序单位，而承认忠实迹态的含单位 $C^*$ 代数稳定有限。]
#proof[矩阵迹在投影的稳定化幺半群上可加，故下降到 Grothendieck 群；严格正性由忠实性直接得到。]

对于有限维代数，$cal(V)(M_k(bb(C))) tilde.eq bb(N)$，故 $K_0(M_k(bb(C))) tilde.eq bb(Z)$ 且单位类送到 $k$。于是 $M_k(bb(C))$ 与 $M_m(bb(C))$ 酉同构当且仅当 $k = m$；多矩阵代数的有序 $K_0$ 为 $bb(Z)^m$，Bratteli 图给出的同态在其上正是矩阵乘法。

#theorem[指数同态的正合性][设 $0 -> I arrow.r.hook E arrow.r.twohead Q -> 0$ 为复 $C^*$ 代数的短正合列。存在典范的连接同态 $partial_1 : K_1(Q) -> K_0(I)$，满足 $op("ker") partial_1 = op("im") K_1(q)$ 与 $op("ker") K_0(j) = op("im") partial_1$；对约化群 $"NK"_1$ 与 $"NK"_0$ 同样成立。]
#proof[对酉矩阵 $u$ 取 $op("diag")(u, u^(-1))$ 的酉提升 $W$，则 $W op("diag")(1_n, 0_n) W^*$ 拉回为 $I^+1$ 中的投影，其类与标准投影之差即指数。该类与提升的选取无关，并对直和与同伦不变。]

#corollary[挂悬同构与 Toeplitz 扩张][锥与挂悬给出短正合列 $0 -> S A arrow.r.hook C A arrow.r.twohead A -> 0$，其连接同态是自然同构 $K_1(A) tilde.eq K_0(S A)$。对自同构 $alpha$，Toeplitz 代数 $cal(T)(A, alpha)$ 由 $A$ 与一个等距元 $V$ 泛生成，以紧稳定化理想为核、以 $A$ 关于 $bb(Z)$ 的交叉积为商；典范嵌入 $A arrow.r.hook cal(T)(A, alpha)$ 在 $"NK"_0$ 与 $"NK"_1$ 上诱导同构。]
#proof[挂悬情形用帐篷函数逼近证明 $S$ 保持满射性；Toeplitz 情形把符号映射与 Wold 分解结合，得到核等于理想像，再由三项 Cuntz 同伦推出同构。]

最后，纤维分解把交叉积、Haagerup 生成元与条件期望逐纤维地转移到可数骨架上。在冯·诺依曼代数一侧，可注入性等价于半离散性、换位代数的可注入性与 Schwartz 性质 P；可分可注入的 $"II"_1$ 型因子的任意非零角同构于自身，基本群为全体正实数，而自由群因子既不半离散也不具有 Schwartz 性质 P。核维数、迹拟对角性与极值迹边界的覆盖维数则给出 Toms–Winter 猜想所需的正则性表述。

== 稳定化投影幺半群、量子关联与非交换 K-理论

设 $A$ 为（不必含单位的）$*$-半环。称 $(n, p)$ 为矩阵投影，其中 $p in "M"_n(A)$ 是自伴幂等元。若存在矩形矩阵 $V$ 使 $V^* V = p$ 且 $V V^* = q$，则称 $(m, p)$ 与 $(n, q)$ 稳定等价。稳定等价是等价关系，并且它等价于：把两者补零到某个（等价地，每个）$N times N$ 矩阵后在 $"M"_N(A)$ 中 Murray–von Neumann 等价。

#definition[稳定化投影幺半群][
  稳定化投影幺半群 $cal(V)(A)$ 是矩阵投影按稳定等价取商所得的交换幺半群，其加法由正交分块直和 $(m, p) + (n, q) = (m + n, p plus.o q)$ 诱导，零元为 $(0, 0_0)$。
]

若 $p q = 0$，则 $[n, p + q] = [n, p] + [n, q]$；记 $u = [1, 1_A]$，则 $[n, I_n] = n dot u$。非含单位的 $*$-同态逐元作用诱导加法幺半群同态，$*$-同构诱导同构，并且 $cal(V)(A times B) tilde.eq cal(V)(A) times cal(V)(B)$；内酉共轭在 $cal(V)(A)$ 上作用平凡。交换情形下迹诱导同态 $op("tr") : cal(V)(R) -> R$。在偶整数环 $2 bb(Z)$ 上每个矩阵投影皆为零，故 $cal(V)(2 bb(Z))$ 退化为单点，而 $cal(V)(bb(C))$ 的单位类非零。

设 $X, Y$ 与 $A, B$ 分别为两方的输入集与输出集。关联表是函数 $p(a, b | x, y) in bb(R)$。给定复 Hilbert 空间上的两个完备投影值测度族 $E_(x, a)$、$F_(y, b)$ 与单位向量 $xi$，Born 法则 $p(a, b | x, y) = chevron.l xi, E_(x, a) F_(y, b) xi chevron.r$ 给出一个关联表。

#definition[量子关联集][
  $C_q$ 是由有限维张量积模型 $bb(C)^(d_A) times.o bb(C)^(d_B)$ 得到的关联表全体；$C_(q a)$ 是 $C_q$ 在乘积拓扑下的闭包；$C_(q c)$ 是由同一 Hilbert 空间上两族相互交换的测量算子实现的关联表全体。
]

这些关联表取值于 $[0, 1]$，对每个输入对求和为 $1$，并且无信号：$sum_b p(a, b | x, y)$ 与 $y$ 无关，$sum_a p(a, b | x, y)$ 与 $x$ 无关。恒有 $C_q subset C_(q c)$；$C_q$ 凸而 $C_(q a)$ 紧，故由 Hahn–Banach 定理，任何 $p^* in.not C_(q a)$ 可被实 Bell 泛函严格分离。

称含单位 $C^*$-代数 $D$ 具有 Lance 弱期望性质，若对每个忠实含单位 $*$-表示 $pi : D -> cal(B)(H)$，存在完全正收缩映射 $Phi : cal(B)(H) -> D$ 使 $Phi pi = id$。称 $A$ 具有 Kirchberg 的 QWEP 性质，若 $A$ 同构于某个具有弱期望性质的含单位 $C^*$-代数对闭理想之商；$bb(C)$ 具有这两种性质。

#theorem[Kirchberg 猜想蕴含 Tsirelson 问题][
  若每个可分含单位 $C^*$-代数都具有 QWEP 性质，则对一切有限输入、输出集有 $C_(q a)(X, Y, A, B) = C_(q c)(X, Y, A, B)$。
]
#proof[
  取 $p^* in C_(q c) without C_(q a)$，由 Bell 泛函分离得到严格违反的实泛函与交换算子模型。借 QWEP 把模型提升为某个具有弱期望性质的代数 $D$ 的商上的测量，在 $D$ 中把投影值测度提升为正算子值测度，再用弱期望性质压缩到换位代数中。弱算子拓扑下的紧性给出极小极大二分，有限维密度论证排除算子界分支，遂得到有限维张量模型，与分离矛盾。
]

对非含单位复 $C^*$-代数 $A$，记 $tilde(A)$ 为其单位化，$epsilon : tilde(A) -> bb(C)$ 为标量增广。

#definition[非含单位 K-理论][
  $K_0(A) = ker(K_0(tilde(A)) -> K_0(bb(C)))$，$K_1(A) = K_1(tilde(A))$，其中 $K_0$ 由矩阵投影的有序群给出，$K_1$ 由矩阵酉元的群给出。
]

两者均有函子性并对非含单位同伦不变，含单位时与通常的 $K_0$、$K_1$ 自然同构。每个 $K_0$ 元可写成 $[p]_0 - [s_r]_0$，其中 $p$ 的标量部分为 $op("diag")(1_r, 0_(N - r))$；$K_1$ 的每个元由标量部分为 $1$ 的矩阵酉元代表。对分裂短正合列 $0 -> I -> E -> Q -> 0$，两者均分裂正合；它们对正交 $*$-同态可加，对任意短正合列半正合，并满足 $K_i(A times B) tilde.eq K_i(A) times K_i(B)$。

设 $A$ 为含单位复 $C^*$-代数，$alpha in "Aut"(A)$。Toeplitz 代数 $cal(T)(A, alpha)$ 由 $A$ 的拷贝与等距元 $v$（满足 $v iota(a) = iota(alpha(a)) v$）普遍生成，并带有正合列 $0 -> cal(K)(A) -> cal(T)(A, alpha) -> A times.o_alpha bb(Z) -> 0$。

#theorem[Toeplitz 扩张的 K-理论等价][
  典范嵌入 $iota : A -> cal(T)(A, alpha)$ 在 $K_0$ 与 $K_1$ 上均诱导同构。
]
#proof[
  在 $cal(T)(A, alpha) times cal(T)(A, alpha)$ 中取闭子代数 $P = lr(\{ (x_1, x_2) | pi(x_1) = pi(x_2) \})$，得到由紧理想与交叉乘积控制的分裂短正合列。再用 Fock 表示把 $cal(T)(A, alpha)$ 嵌入更大的扩张代数，并以旋转等距元构造连接两个截面的同伦，使诱导映射在两个 K-群上可逆。
]

在 $ell^2(bb(N), H)$ 上，连续环 $f$ 给出 Toeplitz 算子 $T_f$，满足 $norm(T_p) <= norm(p)_infinity$ 与 $T_f T_g - T_(f g) in cal(K)$；核性对有限矩阵放大与 Toeplitz 代数封闭。

在标准形式方面，$"II"_1$ 型因子上的忠实迹态是向量泛函有限和的范数极限，其 GNS 表示给出循环分离向量，Tomita 有界换位定理断言 $cal(R)(N)' = cal(L)(N)$。

#theorem[单射性与近似有限维性][
  可分复 Hilbert 空间上的 von Neumann 代数是单射的，当且仅当它具有点强算子拓扑的酉收缩完全正矩阵近似性质。特别地，若它还具有忠实正规迹态，则它是近似有限维的。
]
#proof[
  迹态情形由 Popa 穷竭给出：有限集可在 $L^2$ 范数下由有限维矩阵子代数的直和逼近。一般情形按中心投影分解，在每个角上寻找有限迹态，再用 Zorn 引理穷竭。逆向由近似有限维性直接构造有限秩完全正逼近。
]

== 量子度量空间与算子空间的扩张

#definition[度量等价与拓扑等价][
  集合 X 上的两个伪度量 $d_1, d_2$ 称为拓扑等价，若它们在 X 上诱导同一拓扑；称为度量等价，若存在常数 $alpha, beta > 0$，使得对任意 $x, y in X$ 都有
  $ alpha d_1(x, y) <= d_2(x, y) <= beta d_1(x, y) $。
]

度量等价蕴含拓扑等价。若 $d_1, d_2$ 都是真正的度量，则度量等价又等价于比值 $d_2(x, y) / d_1(x, y)$ 在 $x != y$ 时被两个正数一致地控制。

现设 A 为含单位元的 C\*-代数，L 为 A 上允许取 $+infinity$ 的扩张 Lip 半范数。对两个状态 $phi, psi$，由 L 诱导的 Monge–Kantorovich 距离 $"mk"_L(phi, psi)$ 取值于扩充实数，在有限时由对 L 的单位球取上确界的实数公式给出。若使 L 有限的元素所成的子模在 A 中稠密，且 L 使 $(A, L)$ 成为紧量子度量空间，则 $"mk"_L$ 在状态空间上给出真正的度量，其诱导的拓扑恰为弱 $*$ 子空间拓扑。此外，只要 Monge–Kantorovich 拓扑与弱 $*$ 拓扑一致，由于状态空间是凸的（从而连通），该距离在所有状态对上自动有限。

#definition[L-半范数][
  A 上的扩张 Lip 半范数 L 称为 L-半范数，若其 Lipschitz 子模在 A 中稠密，$L(a) = 0$ 当且仅当 $a in bb(C) dot 1$，并且 L 使 $(A, L)$ 成为紧量子度量空间。
]

#theorem[Rieffel 有限维判据][
  设 A 为有限维含单位元的 C\*-代数。若扩张 Lip 半范数 L 的 Lipschitz 子模在 A 中稠密，且 $L(a) = 0$ 当且仅当 $a in bb(C) dot 1$，则 L 是 L-半范数。
]

#proof[
  有限维性使单位球面紧，核的标量性又保证 L 在商空间上分离点，于是由有限维情形的紧性论证得到紧量子度量条件。
]

设 $tau$ 为 A 上的正线性泛函。称 tau 是迹性的，若对任意 a, b 有 $tau(a b) = tau(b a)$；称 tau 是忠实的，若对非负元 a，$tau(a) = 0$ 蕴含 a = 0。忠实性等价于在非负元上不零化，且忠实正泛函在非零非负元上取严格正的实数。对迹性的 tau，其 GNS 空间上的右乘算子 $R_b$ 有界，范数不超过 $norm(b)$，并满足 $R_(b c) = R_c R_b$ 与 $R_b^* = R_(b^*)$；映射 $a mapsto a^*$ 延拓为 GNS 空间上的共轭线性等距对合。有限维时，C\*-范数还被 $L^2$ 型迹范数 $a mapsto sqrt(tau(a^* a))$ 的某个正倍数控制。

tau 的密度空间定义为
$ D_tau(A) = lr(\{ a in A | a >= 0 and tau(a) = 1 \}) $。
在非平凡情形下它非空且范数闭；若 A 有限维且 tau 忠实，则它在范数拓扑下紧。当 tau 迹性时，$a mapsto (b mapsto tau(a b))$ 把 $D_tau(A)$ 映入状态空间；tau 忠实时该嵌入单射，且从范数拓扑到弱 $*$ 拓扑连续。

在 C\*-代数中记模 $abs(a) = sqrt(a^* a)$。平方根在正锥上连续，故 $a mapsto abs(a)$ 在范数拓扑下连续；迹性给出 $tau(abs(a^*)) = tau(abs(a))$。对 x, y 记 Bures 保真度
$ F_tau(x, y) = "Re" tau(abs(sqrt(x) sqrt(y))) $，
它非负，tau 迹性时对称，并在正锥的乘积上联合连续；tau 忠实迹性时，它在密度空间上不超过 1。

#theorem[Bures 度量][
  设 tau 为忠实迹性正线性泛函。则 $d_B^tau(x, y) = sqrt(1 - F_tau(x, y))$ 是 $D_tau(A)$ 上的度量：它满足三角不等式，且 $d_B^tau(x, y) = 0$ 蕴含 x = y。
]

#proof[
  正定性由忠实性给出：保真度达到 1 时相应元素必须相等；三角不等式来自保真度的相应估计与正锥上平方根的连续性。
]

若 L 是 L-半范数，tau 忠实迹性，则由上述单射嵌入把 $"mk"_L$ 拉回到 $D_tau(A)$ 上，也得到密度空间上的真正度量，称为量子密度距离。

再设 E 为 $bb(K)$ 上的赋范空间，其中 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$。与 E 的范数相容的算子空间结构，即在每个矩阵空间 $M_(m, n)(E)$ 上给出的范数，按矩阵范数的大小构成有界并半格，因而有最小元与最大元。

#theorem[极小与极大量子化][
  记极小量子化为 $"MIN"(E)$，其 $(m, n)$ 矩阵范数为对偶空间单位球上的泛函的矩阵放大取上确界；极大量子化为 $"MAX"(E)$，其矩阵范数为对所有相容算子空间结构取上确界。则每个相容结构都被 $"MIN"(E)$ 控制并控制 $"MAX"(E)$，且有等距同构
  $ cal("CB")(X, "MIN"(E)) tilde.eq cal("B")(X, E) $ 与 $ cal("CB")("MAX"(E), Y) tilde.eq cal("B")(E, Y) $。
]

#proof[
  两个量子化分别是并半格中的最小元与最大元；泛性质则由矩阵放大范数的逐阶估计给出。
]

对 $bb(K)$ 上的内积空间 H，由等距嵌入 $h mapsto (c mapsto c h)$ 拉回得到的列 Hilbert 算子空间 $H_c$，其矩阵范数由 Hilbert–Schmidt 型公式给出；行 Hilbert 算子空间 $H_r$ 是 $H_c$ 的对偶侧版本。完全有界映射 $H_(1, c) -> H_(2, c)$ 与 $H_(1, r) -> H_(2, r)$ 分别等距同构于相应的有界线性映射。范数的分离是明显的：正交归一的 $(n, 1)$ 列在 $H_c$ 中范数为 $sqrt(n)$，在 $H_r$ 与 $"MIN"(H)$ 中为 1。因此当 $dim H >= 2$ 时 $"MIN"(H) < H_c$ 且 $H_c != H_r$；在 $ell^2(bb(N))$ 上，恒等映射 $"MIN"(ell^2) -> (ell^2)_c$ 不是完全有界的。

最后设 S 为 A 的子空间。若 $1 in S$ 且 S 对取伴随封闭，则称 S 为算子系统。线性映射 $phi : S -> cal("B")(H)$ 称为完全正的，若对每个 k，其 k 阶矩阵放大把 S 中元素组成的正矩阵仍映为正矩阵。

#theorem[Arveson 扩张定理][
  设 S 为含单位元 C\*-代数 A 的算子系统，H 为复 Hilbert 空间。则 S 上每个完全正线性映射都扩张为 A 上的完全正映射；特别地，S 上每个正线性泛函都扩张为 A 上的正连续线性泛函。沿单射含单位元 \*\*-同态 B -> A 的相应版本同样成立。
]

#proof[
  先由正泛函的 Krein 型扩张处理矩阵值情形，再通过有限维矩阵值扩张与块算子矩阵的正性刻画得到一般情形；沿单射 \*\*-同态的版本把 B 的像视为 A 的算子系统而化归。
]

== 单位圆盘上的 Zernike 多项式与球带超球多项式

设 $P_k^((alpha, beta))$ 为 Jacobi 多项式。对 $n, m in bb(N)$，若 $m <= n$ 且 $n - m$ 为偶数，则径向 Zernike 多项式为
$ R_n^m (X) = X^m P_((n - m) / 2)^((0, m)) (2 X^2 - 1) $，
其余情形约定 $R_n^m = 0$。它满足边界归一化 $R_n^m (1) = 1$，在 $m > 0$ 时于原点消失，次数恰为 $n$；例如 $R_0^0 = 1$，$R_4^0 (X) = 6 X^4 - 6 X^2 + 1$。在权 $rho$ 下，径向多项式在 $[0, 1]$ 上正交：对 $n != n'$ 有
$ integral_0^1 R_n^m (rho) R_(n')^m (rho) rho dif rho = 0 $，
而当指标有效时
$ integral_0^1 (R_n^m (rho))^2 rho dif rho = frac(1, 2 (n + 1)) $。

#definition[Zernike 模][对 $m in bb(Z)$，令角向模 $Theta_m (theta) = cos(abs(m) theta)$（$m >= 0$），$Theta_m (theta) = sin(abs(m) theta)$（$m < 0$），并令
$ c_(n,m) = cases(sqrt(n + 1) & m = 0, sqrt(2 (n + 1)) & m != 0) $。
称指标 $(n, m)$ 有效，若 $abs(m) <= n$ 且 $n - abs(m)$ 为偶数。有效指标处的极坐标模为
$ Z_n^m (rho, theta) = c_(n,m) R_n^(abs(m)) (rho) Theta_m (theta) $，
无效指标处取零。直角坐标模为 $Z_n^m (x) = Z_n^m (norm(x), op("arg")(x_0 + i x_1))$，它是 $x_0, x_1$ 的多项式并在全平面上连续；复模为
$ V_n^m (x) = sqrt(n + 1) R_n^m (norm(x)) e^(i m op("arg")(x_0 + i x_1)) $，$m in bb(N)$。]

#theorem[单位圆盘上的正交归一性][设 $B$ 为单位圆盘。角向模在 $[- pi, pi]$ 上两两正交，其平方范数在 $m = 0$ 时为 $2 pi$，其余情形为 $pi$。对有效指标 $(n, m)$ 与 $(n', m')$，
$ frac(1, pi) integral_B Z_n^m (x) Z_(n')^(m') (x) dif x = cases(1 & (n, m) = (n', m'), 0 & "否则") $，
$ frac(1, pi) integral_B V_n^m (x) overline(V_(n')^(m') (x)) dif x = cases(1 & (n, m) = (n', m'), 0 & "否则") $。
指标不同时的相应积分为零，这一结论对无效指标也无条件成立。]

#proof[在极坐标下积分分离为径向部分与角向部分，前者由 Jacobi 多项式的正交关系给出，后者由三角函数的正交性给出；无效指标的模恒为零，故无需附加条件。]

#corollary[波前展开的均值与均方误差][设 $S$ 为有限个有效指标，$W = sum_((n, m) in S) a_(n,m) Z_n^m$。若 $(n, m) != (0, 0)$，则 $integral_B Z_n^m (x) dif x = 0$；因此当 $(0, 0) in S$ 时归一化光瞳平均为 $a_(0,0)$，否则为零，并且
$ frac(1, pi) integral_B W (x)^2 dif x = sum_((n, m) in S) a_(n,m)^2 $。
特别地，对 $W = 3 Z_2^0 + 4 Z_4^0$，均值为零，均方误差为 $25$，均方根误差为 $5$；扣除活塞项后，误差方差等于非活塞系数平方和。]

径向多项式在 $[0, 1]$ 上一致有界：$abs(R_n^m (r)) <= 1$。于是在闭单位圆盘上有 $abs(Z_n^m (x)) <= c_(n,m)$，轴对称情形为 $sqrt(n + 1)$，复模以 $sqrt(n + 1)$ 为界。这些界是精确的：$R_2^0 (r) = 2 r^2 - 1$ 在 $r = 0$ 与 $r = 1$ 处取到 $1$，而在区间外的 $r = 2$ 处取值为 $7$。

#theorem[Zernike–Hankel 变换][设 $m <= n$ 且 $n - m$ 为偶数。对 $a > 0$，
$ integral_0^1 R_n^m (r) J_m (a r) r dif r = (-1)^((n - m) / 2) frac(J_(n + 1) (a), a) $，
其中 $J_k$ 为第一类 Bessel 函数。于是对非零频率 $xi$ 与偶数 $n$，
$ integral_B Z_n^0 (x) e^(- 2 pi i lr(chevron.l xi, x chevron.r)) dif x = (-1)^(n / 2) sqrt(n + 1) frac(J_(n + 1) (2 pi norm(xi)), norm(xi)) $，
一般复模的公式只多出相位因子 $(-i)^m (-1)^((n - m) / 2)$；在半径为 $R$ 的孔径上，$Z_n^0 (R^(-1) x)$ 的变换多出一个 $R$ 的因子。]

#proof[把二维积分写成极坐标并对角向变量使用 Bessel 函数的积分表示，即化为上述径向变换；后者由 Jacobi 多项式与 Bessel 函数之间的已知变换关系给出。]

作为推论，任意实模的二维 Fourier 变换的模被 $c_(n,m)$ 与 $abs(J_(n + 1) (2 pi norm(xi))) / norm(xi)$ 之积控制，另有一个只含阶乘的粗界；在有界频率球 $norm(xi) <= F$ 上，对任意指数 $p$ 存在常数 $C > 0$，使该积分的模被 $C n^(-p)$ 控制。

#theorem[完备性与 Parseval 恒等式][设 $mu = pi^(-1) dif x$ 为单位圆盘上的归一化概率测度。有效指标全体对应的 Zernike 模在 $L^2 (mu)$ 中构成标准正交基：若 $f in L^2 (mu)$ 与每个有效模正交，则 $f = 0$ 几乎处处；每个 $f$ 都等于
$ sum_((n, m)) lr(chevron.l Z_n^m, f chevron.r) Z_n^m $
的无条件 $L^2$ 收敛和，并且
$ sum_((n, m)) abs(lr(chevron.l Z_n^m, f chevron.r))^2 = norm(f)^2 $。
同一结论对限制在单位圆盘上的 Lebesgue 测度也成立。]

#proof[正交性来自极坐标分离；完备性归结为与全部 Zernike 模正交的函数必为零，这由径向 Jacobi 系与角向三角系的完备性得到，标准正交性与正交补为零合起来即给出 Hilbert 基。]

最后把这些构造放到高维球面上。记 Jacobi 权的概率归一化常数为
$ 2^(- (alpha + beta + 1)) frac(Gamma(alpha + beta + 2), Gamma(alpha + 1) Gamma(beta + 1)) $，
Gegenbauer 权的相应常数为 $frac(Gamma(lambda + 1), Gamma(1 / 2) Gamma(lambda + 1 / 2))$，并以 $h_n (alpha, beta)$ 记 Jacobi 多项式关于概率归一化权的平方 $L^2$ 范数。

#theorem[球带超球多项式与 Jacobi–Cesàro 核][令 $Z_0^b = 1$，且当 $n > 0$ 时
$ Z_n^b = frac(P_n^((b - 1 / 2, b - 1 / 2)) (1), h_n (b - 1 / 2, b - 1 / 2)) P_n^((b - 1 / 2, b - 1 / 2)) $。
则对 $b > 0$ 有 $Z_n^b = frac(n + b, b) C_n^b$，其中 $C_n^b$ 为 Gegenbauer 多项式；而 $Z_(n + 1)^0 = 2 T_(n + 1)$，其中 $T_k$ 为第一类 Chebyshev 多项式。当 $lambda >= 0$、$sigma > 0$ 时，$Z_m^lambda (t)$ 可写成 Jacobi–Gegenbauer 核的二重积分表示，该表示在 $sigma -> 0^+$ 时有奇性的边界极限。以 $h_k$ 归一化的 Jacobi Cesàro $(C, delta)$ 核在 $-1 < alpha$、$-1 < beta$ 时于零次非负，一次核在 $beta >= - 1 / 2$、$beta <= alpha$ 且 $alpha + beta + 2 <= delta$ 时在 $[-1, 1] times [-1, 1]$ 上非负；这两条界都是精确的。同一组多项式给出对一切维数 $d >= 2$ 统一的球面加法定理。]

#proof[前两条由 Jacobi 多项式与 Gegenbauer、Chebyshev 多项式之间的已知比例关系直接得到；二重积分表示由指标提升的递推关系逐次积分得到，非负性则由 Gasper 的核非负判别给出，其精确性由具体的反例取值验证。]

== 连续对偶 Hahn 测度与 Jacobi 多项式的渐近估计

设 $a, b > 0$，$c in bb(R)$。连续对偶 Hahn 正交测度由 $(0, infinity)$ 上的连续密度与至多有限个离散质量组成。

#definition[连续对偶 Hahn 权与正交泛函][
连续密度为
$ w_(a,b,c)(y) = norm(frac(Gamma(a + i y) Gamma(b + i y) Gamma(c + i y), Gamma(2 i y)))^2 . $
对满足 $c + j < 0$ 的自然数 $j$（共 $max(0, ceil(-c))$ 个），离散质量位于点 $i (c + j)$，其大小 $lambda_j (a, b, c)$ 由 $Gamma$ 函数与升阶 Pochhammer 符号给出，在 $j = 0$ 处化为
$ frac(Gamma(a - c) Gamma(b - c) Gamma(a + c) Gamma(b + c), Gamma(-2 c)) . $
于是对可积的检验函数 $f$，
$ Lambda_(a,b,c)(f) = frac(1, 2 pi) integral_0^infinity f(y) w_(a,b,c)(y) dif y + sum_(j < max(0, ceil(-c))) lambda_j (a,b,c) f(i (c + j)) . $
]

权函数非负，关于 $(a, b)$ 对称，并且是 $y$ 的偶函数；对任意自然数 $N$，函数 $(1 + abs(y))^N w_(a,b,c)(y)$ 在 $(0, infinity)$ 上可积。当 $c >= 0$ 时没有离散质量，泛函退化为连续积分。

#lemma[Barnes 核与参数平移][
令
$ K_(a,b,c)(z) = - frac(Gamma(a+z) Gamma(b+z) Gamma(c+z) Gamma(a+1-z) Gamma(b+1-z) Gamma(c+1-z) sin(2 pi z), pi) . $
则 $K_(a,b,c)(1 - z) = - K_(a,b,c)(z)$，且在虚轴上
$ K_(a,b,c)(i y) + K_(a,b,c)(- i y) = (c^2 + y^2 - (a + c)(b + c)) w_(a,b,c)(y) . $
若 $c > 0$，则把积分路径竖直平移可得
$ Lambda_(a,b,c+1)^("cont")(1) = (a + c)(b + c) Lambda_(a,b,c)^("cont")(1) , $
因而 $Lambda_(a,b,c+n)^("cont")(1) / (Gamma(a+c+n) Gamma(b+c+n))$ 与 $n$ 无关。
]

#theorem[总质量恒等式][
设 $a, b > 0$。若 $c > 0$，则连续部分满足
$ Lambda_(a,b,c)^("cont")(1) = Gamma(a + b) Gamma(a + c) Gamma(b + c) . $
若 $c in bb(R)$ 且 $a + c, b + c in.not bb(Z)_(<= 0)$，则整个泛函满足同一等式：
$ Lambda_(a,b,c)(1) = Gamma(a + b) Gamma(a + c) Gamma(b + c) . $
]

#proof[
平移递推表明商 $Lambda_(a,b,c)^("cont")(1) / (Gamma(a+c) Gamma(b+c))$ 与 $c$ 无关；令 $c$ 趋于正无穷并作代换 $y = sqrt(c) u$，由 Stirling 公式得极限 $Gamma(a + b)$。一般的 $c$ 则由 $c$ 方向的一步平移公式以及离散质量的移位公式
$ lambda_m (a,b,c+1) = - (m+1)(2c+m+1) lambda_(m+1)(a,b,c) $
归约到 $c > 0$ 的情形。
]

泛函在参数 $a$ 处的一步平移满足 $Lambda_(a,b,c)((a + i y)(a - i y) f) = Lambda_(a+1,b,c)(f)$。反复迭代即得 Pochhammer 矩的精确值
$ Lambda_(a,b,c)((a + i y)_k (a - i y)_k) = Gamma(a + b + k) Gamma(a + c + k) Gamma(b + c) , $
以及对 $(a, c)$ 同时平移的变体
$ Lambda_(a,b,c)((a+i y)_k (a-i y)_k (c+i y)_r (c-i y)_r) = Gamma(a+b+k) Gamma(a+c+k+r) Gamma(b+c+r) ; $
参数 $b$ 的情形由对称性得到。

以下转向 Jacobi 多项式。设 $-1 < alpha$，$-1 < beta$，并记 $P_n = P_n^((alpha,beta))$。

#definition[Sonin 能量与 Liouville 变换][
Sonin 能量为
$ E_n(x) = P_n(x)^2 + frac(1 - x^2, n (n + alpha + beta + 1)) (P_n'(x))^2 . $
令 $x = cos theta$，$theta in (0, pi)$，并置
$ u_n(theta) = sin(theta/2)^(alpha + 1/2) cos(theta/2)^(beta + 1/2) P_n(cos theta) , $
$ Q_n(theta) = lr((n + (alpha + beta + 1)/2))^2 + frac(1/4 - alpha^2, 4 sin(theta/2)^2) + frac(1/4 - beta^2, 4 cos(theta/2)^2) . $
则 $u_n'' + Q_n u_n = 0$，相应的 Liouville–Sonin 能量为
$ cal(E)_n(theta) = u_n(theta)^2 + frac((u_n'(theta))^2, Q_n(theta)) . $
]

正交化 Jacobi 多项式满足 Christoffel–Darboux 求和公式：令 $C$ 为三项递推中的中心系数，$a_n$ 为次对角系数，则
$ (X - C y) sum_(j < n) p_j(y) p_j(X) = a_n lr((p_(n-1)(y) p_n(X) - p_n(y) p_(n-1)(X))) . $
在第 $k$ 个 Gauss 节点 $y = x_(n,k)$ 处取值得 Nevai 恒等式
$ frac(1, p_(n-1)(x_(n,k))) = a_n lambda_(n,k) p_n'(x_(n,k)) , $
它把求积权与节点处的导数联系起来。递推系数 $a_n$ 有与 $n$ 无关的上下界，而端点处 $p_n(1)$ 与 $n^(alpha + 1/2)$ 同阶。所用的解析输入是 Gamma 函数之比的两侧估计：对任意实数 $r, s$，
$ frac(Gamma(t + r), Gamma(t + s)) asymp t^(r - s) quad (t -> infinity) , $
以及广义二项式系数 $binom(t + beta, t)$ 与 $t^beta$ 同阶的相应估计。

直接求导得
$ E_n'(x) = 2 frac((alpha + beta + 1) x - (beta - alpha), n (n + alpha + beta + 1)) (P_n'(x))^2 , $
故当 $alpha, beta > 0$ 时 $E_n$ 在 $x >= (beta - alpha)/(alpha + beta + 1)$ 上单调不减，从而 $abs(P_n(x)) <= P_n(1)$。若在区间 $[a, b] subset (0, pi)$ 上 $Q_n > 0$ 且 $integral_a^b abs(Q_n')/Q_n dif theta <= M$，则对任意 $theta_1, theta_2 in [a, b]$ 有 $e^(-M) cal(E)_n(theta_1) <= cal(E)_n(theta_2)$。

#theorem[Szegő 点态界][
设 $-1 < alpha$，$-1 < beta$。若 $-1 < alpha < -1/2$，则存在常数 $C$ 使对一切 $n >= 1$ 与 $x in [0, 1]$ 有 $abs(P_n(x)) <= C n^(-1/2)$。若 $alpha >= -1/2$，则存在 $c, C > 0$，使对一切 $n >= 1$ 与 $theta in [0, pi/2]$：当 $theta <= c/n$ 时 $abs(P_n(cos theta)) <= C n^alpha$，当 $theta > c/n$ 时由 $C n^(-1/2) theta^(-alpha - 1/2)$ 型的界控制。
]

#proof[
在 $[c/n, pi - c/n]$ 上 $Q_n$ 与 $n^2$ 同阶且 $integral abs(Q_n')/Q_n$ 一致有界，于是 Grönwall 估计与分部积分给出 $cal(E)_n = O(n^(-1))$，再由 $u_n^2 <= cal(E)_n$ 得到内点界；端点附近改用 Sonin 单调性与 $P_n(1)$ 的阶。左半区间上的对应结论以及导数界 $abs(P_n'(x)) <= C n^(alpha + 2)$ 由 $alpha$、$beta$ 互换的反射对称性得到。
]

#theorem[Gauss–Jacobi 求积权与零点间距][
设 $-1 < gamma$，$-1 < delta$，$x_(n,1) < dots < x_(n,n)$ 为 $P_n^((gamma,delta))$ 的零点，$lambda_(n,k)$ 为相应的 Gauss 求积权，$p_n$ 为标准正交化的 Jacobi 多项式。则
$ lambda_(n,k) = frac(2n + gamma + delta + 1, (1 - x_(n,k)^2) (p_n'(x_(n,k)))^2) , $
且存在与 $n$、$k$ 无关的常数 $0 < c <= C$，使
$ c frac((1 - x_(n,k))^(gamma + 1/2) (1 + x_(n,k))^(delta + 1/2), n) <= lambda_(n,k) <= C frac((1 - x_(n,k))^(gamma + 1/2) (1 + x_(n,k))^(delta + 1/2), n) . $
此外，对内点零点 $x_(n,k) <= t <= x_(n,k+1)$ 有
$ c frac(sqrt(1 - t^2), n) <= x_(n,k+1) - x_(n,k) <= C frac(sqrt(1 - t^2), n) , $
而 $1 - x_(n,n)$ 与 $n^(-2)$ 同阶。
]

#proof[
上界来自 Posse–Markov–Stieltjes 上下和不等式给出的局部积分包络以及端点处的直接积分比较；内点下界则由 Sonin–Gronwall 估计与零点间距界给出。
]

Gauss–Jacobi–Lobatto 节点与权有类似的结论：端点权分别与 $(n+1)^(-(2 beta + 2))$、$(n+1)^(-(2 alpha + 2))$ 同阶，内点权与相应权函数在节点处的值除以 $n$ 同阶。

与上述上界相配，在 $[c_0/n, pi - c_0/n]$ 上 Liouville 能量有 $Omega(n^(-1))$ 型的下界，从而每个长度 $1/n$ 的角度块 $[a, b] subset [c_0/n, pi/2]$ 上的平方积分有 $Omega(n^(-2))$ 型的下界。这两个方向合起来给出内点处 $Theta(n^(-1))$ 的估计；它的精确性可由偶数次超球多项式在 $x = 0$ 处的值
$ P_(2m)^((alpha,alpha))(0) = (-1)^m 4^(-m) binom(alpha + 2m, m) $
看出：当 $alpha < -1/2$ 时，$abs(P_n^((alpha,alpha))(0))$ 不是 $O(n^alpha)$。

在 Nevai 类中，三项递推系数收敛的正交多项式系的平方依测度弱收敛。具体到 Jacobi 情形，对 $[-1, 1]$ 上连续的函数 $f$，
$ integral_(-1)^1 (1 - x)^alpha (1 + x)^beta f(x) p_n(x)^2 dif x -> frac(1, pi) integral_(-1)^1 frac(f(x), sqrt(1 - x^2)) dif x , $
而经典 Jacobi 多项式的平方范数乘以 $n$ 趋于 $2^(alpha + beta)$。带权平方积分 $integral_0^1 (1 - x)^tau P_n(x)^2 dif x$ 的阶随 $tau + 1/2$ 与 $alpha$ 的大小关系分为三种：$n^(2(alpha - tau - 1))$、$n^(-1) op("log") n$ 与 $n^(-1)$。

最后，对 $alpha, beta > -1/2$ 且 $gamma > alpha - 1/2$，一维 Jacobi Cesàro 核满足
$ frac(1, n) integral_(-1)^1 abs(K_n^((alpha, beta; gamma))(1, u)) (1 - u)^(alpha - 1/2) (1 + u)^beta dif u <= C . $
其证明基于 $r$ 重 Abel 分部求和（它把参数 $alpha$ 提升为 $alpha + r$）以及高阶 Cesàro 核按低阶核的凸组合展开；由此还可得到该加权 $L^1$ 界关于 Cesàro 阶的单调性。

== Koornwinder 多项式、广义 Laguerre 多项式与 Jacobi 乘积公式

设 $P_n$ 为区间 $[-1, 1]$ 上次数为 $n$ 的经典 Legendre 多项式。与在右端点附加质点的 Legendre 权相联系的 Koornwinder 多项式由下式给出。

#definition[Koornwinder 多项式][
对每个 $n in bb(N)$，令
$ K_n(X) = -(1 + X) P_n'(X) + (n^2 + n + 1) P_n(X) in bb(Q)[X] , $
并把它沿 $bb(Q) arrow.r.hook bb(R)$ 嵌入实多项式环，仍记作 $K_n$。
]

其代数性质归结为下述 Legendre 展开。

#lemma[Legendre 展开与端点值][
对任意 $n >= 1$，
$ (1 + X) P_n'(X) = n P_n(X) + sum_(i=0)^(n-1) (2 i + 1) P_i(X) , $
从而
$ K_n(X) = (n^2 + 1) P_n(X) - sum_(i=0)^(n-1) (2 i + 1) P_i(X) . $
因此 $K_n$ 的次数为 $n$，首项系数为 $(n^2 + 1) binom(2 n, n) / 2^n > 0$，并且
$ K_n(1) = 1 , quad K_n(-1) = (n^2 + n + 1) (-1)^n . $
]
#proof[将 $(1 + X) P_n'(X)$ 按 Legendre 基展开并比较系数；端点值由 $P_n(1) = 1$、$P_n(-1) = (-1)^n$ 及上述展开直接读出。]

低次情形可由展开直接算出：$K_0 = 1$，$K_1(X) = 2 X - 1$，$K_2(X) = frac(15, 2) X^2 - 3 X - frac(7, 2)$。

求导展开由一个上三角方程组决定。设 $T = (t_(i j))_(0 <= i, j < n)$，其中 $t_(i j) = 0$ 当 $j < i$，$t_(i i) = i^2 + 1$，$t_(i j) = -(2 i + 1)$ 当 $j > i$；它把 $K_0, dots, K_(n-1)$ 的线性组合换成 Legendre 系数，且 $det T = product_(i=0)^(n-1) (i^2 + 1) > 0$，因而可逆。又由
$ P_m'(X) = sum_(i < m, m + i "为奇数") (2 i + 1) P_i(X) $
可得 $K_n'(X) = sum_(i=0)^(n-1) b_(n, i) P_i(X)$，其中当 $n + i$ 为奇数时 $b_(n, i) = frac(1, 2) (2 i + 1) (n^2 + n + i^2 + i + 2)$。

#theorem[Koornwinder 导数展开][
对任意 $n >= 1$，存在唯一系数向量 $a_n = (a_(n, 0), dots, a_(n, n-1))$ 使
$ K_n'(X) = sum_(k=0)^(n-1) a_(n, k) K_k(X) , $
它恰为上三角方程组 $T a_n = b_n$ 的解；逐点地，对每个实数 $s$ 有
$ (dif)/(dif s) K_n(s) = sum_(k=0)^(n-1) a_(n, k) K_k(s) . $
]
#proof[把 $K_n'$ 的 Legendre 展开与 $K_0, dots, K_(n-1)$ 的展开对照即得上三角方程组；$T$ 的对角元全为正，故解存在唯一。]

#theorem[Koornwinder 正交性与完备性][
在测度 $mu = frac(1, 2) upright("d")x|_([-1, 1]) + delta_1$ 下，
$ integral K_n(s) K_p(s) dif mu(s) = delta_(n, p) norm(K_n)^2 , quad norm(K_n)^2 = frac((n^2 + 1)((n + 1)^2 + 1), 2 n + 1) . $
归一化族 $lr(\{ K_n / norm(K_n) \}_(n in bb(N)))$ 构成 $L^2(mu)$ 的完备正交规范基；在区间上则成立拟正交关系
$ frac(1, 2) integral_(-1)^1 K_n(s) K_p(s) dif s = delta_(n, p) norm(K_n)^2 - 1 . $
]
#proof[区间部分由 Legendre 展开与端点值 $K_n(1) = 1$ 合并得到，完备性则由多项式稠密性推出。]

把 $L^2(mu)$ 分解为区间部分与端点值部分，得到增广乘积空间 $cal(E) = L^2([-1, 1)) times bb(R)$，其内积为 $frac(1, 2) integral_([-1, 1)) u_1(s) v_1(s) dif s + u_2 v_2$；这一分解是等距同构。向延迟区间 $[-tau, 0]$ 作伸缩 $K_n^tau(theta) = K_n(1 + 2 theta / tau)$（$tau > 0$），则 $K_n^tau(0) = 1$，导数展开变为
$ (dif)/(dif theta) K_n^tau(theta) = frac(2, tau) sum_(k=0)^(n-1) a_(n, k) K_k^tau(theta) , $
且增广向量 $cal(K)_n^tau$ 构成 $cal(H)_tau = L^2([-tau, 0)) times bb(R)$ 的完备正交基，范数与 $cal(K)_n$ 相同。

广义 Laguerre 多项式 $L_n^(alpha)$ 满足三项递推
$ (n + 2) L_(n + 2)^(alpha) = (2 n + alpha + 3 - X) L_(n + 1)^(alpha) - (n + alpha + 1) L_n^(alpha) $
与 Pascal 移位 $L_(n + 1)^(alpha) = L_(n + 1)^(alpha + 1) - L_n^(alpha + 1)$，其首项系数为 $(-1)^n / n!$，常数项为 $binom(alpha + n, n)$。当 $alpha > -1$ 时，它们在 $(0, infinity)$ 上关于权 $x^alpha e^(-x)$ 正交，平方范数为 $Gamma(alpha + n + 1) / n!$，故次数低于 $n$ 的多项式都与 $L_n^(alpha)$ 正交。

#proposition[Bailey 乘积恒等式][
设 $K$ 为特征零域。对任意 $n in bb(N)$，
$ L_n^(alpha)(x) L_n^(alpha)(y) = sum_(k=0)^n frac((n - k)!, n!) frac(binom(alpha + n, n - k), k!) (x y)^k L_(n - k)^(alpha + 2 k)(x + y) . $
当 $alpha > -1$ 时，它可改写为 Gamma 归一化形式。
]
#proof[对 $n$ 作归纳，并使用三项递推与 Pascal 移位整理系数。]

指数权下的 Rodrigues 型求导恒等式为
$ (dif^k)/(dif x^k) lr((x^alpha e^(-x) L_n^(alpha)(x))) = frac((n + k)!, n!) x^(alpha - k) e^(-x) L_(n + k)^(alpha - k)(x) , $
由此得到左侧 Riemann–Liouville 分数阶积分
$ I_(0^+)^mu (t^alpha L_n^(alpha))(x) = frac(Gamma(alpha + n + 1), Gamma(alpha + n + mu + 1)) x^(alpha + mu) L_n^(alpha + mu)(x) , $
其任意阶分数阶导数及右侧 Weyl 积分
$ integral_x^infinity frac((t - x)^(mu - 1), Gamma(mu)) e^(-t) L_n^(alpha)(t) dif t = e^(-x) L_n^(alpha - mu)(x) $
也都有同一类型的闭式。

令 $alpha -> infinity$、$z -> z_0$，则有向 Hermite 多项式的标度极限
$ (2 / alpha)^(n / 2) L_n^(alpha)(alpha + sqrt(2 alpha) z) -> ((-1)^n / n!) H_n(z_0) . $
Hermite 多项式的移位对的 Gaussian 积分亦可精确求出：
$ integral_(-infinity)^infinity e^(-s^2 - 2 i v s) H_n(u - s) H_n(u + s) dif s = (-1)^n 2^n n! sqrt(pi) e^(-v^2) L_n^(0)(2 (u^2 + v^2)) . $

Turán 多项式 $Delta_n^(alpha) = (L_n^(alpha))^2 - L_(n-1)^(alpha) L_(n+1)^(alpha)$ 有 Skovgaard 的平方和分解
$ Delta_n^(alpha) = sum_(k=0)^n frac(binom(alpha + n - 1, n - k), (n + 1) binom(n, k)) (L_k^(alpha - 1))^2 , $
故当 $alpha >= 0$ 时它处处非负；其原点归一化形式满足 Szegő 的 Turán 不等式，且在 $x != 0$ 处严格，在 $alpha = -5/2$ 时该结论失效。

在 Gamma 测度下，$Q_n(X) = (-1)^n L_n^(r-1)("rate" X) / sqrt(binom(n + r - 1, n))$ 构成 $L^2$ 的完备正交规范基，其复 Laplace 变换有显式闭式；同样地，Laguerre 函数 $sqrt(k! / Gamma(k + alpha + 1)) L_k^(alpha)(t) t^(alpha / 2) e^(-t / 2)$ 构成 $L^2((0, infinity))$ 的完备正交规范基。加权矩
$ integral_0^infinity e^(-z) z^(alpha + 1) (L_n^(alpha)(z))^2 dif z = (2 n + 1 + alpha) frac(Gamma(n + 1 + alpha), n!) $
以及相邻次与相离次情形均有精确值。径向函数 $psi_(beta, c, n)(r) = r^(beta + 1 / 2) e^(c r^2) L_n^(beta)(-2 c r^2)$ 满足二阶径向方程
$ psi'' = lr((4 c^2 r^2 + 4 c (2 n + beta + 1) + (beta^2 - 1 / 4) / r^2)) psi , $
而在 $beta = 3 / 2$ 时它在整个实轴上光滑并满足清除分母后的方程。

#theorem[Koornwinder 正 Jacobi 乘积公式][
设 $-1 / 2 < beta < alpha$，$n in bb(N)$，$x, y in [-1, 1]$，并令
$ z(x, y, r, psi) = frac((1 + x)(1 + y), 2) + r^2 frac((1 - x)(1 - y), 2) + r sqrt(1 - x^2) sqrt(1 - y^2) cos psi - 1 . $
则存在只依赖于 $alpha, beta$ 的常数 $C_(alpha, beta)$，使
$ frac(P_n^(alpha, beta)(x), P_n^(alpha, beta)(1)) frac(P_n^(alpha, beta)(y), P_n^(alpha, beta)(1)) = C_(alpha, beta) integral_0^1 integral_0^pi P_n^(alpha, beta)(z(x, y, r, psi)) (1 - r^2)^(alpha - beta - 1) r^(2 beta + 1) (sin psi)^(2 beta) dif psi dif r . $
]
#proof[构造双变量平均核并分部积分，径向与角向边界项均消失，再与 Jacobi 多项式的乘积公式比较常数。]

在 $-1 / 2 <= beta <= 0$ 时，相应地有一族支撑在 $[-1, 1]$ 上的概率测度 $mu_(beta, x, y)$，满足矩作用
$ integral P_j^(0, beta)(u) dif mu_(beta, x, y)(u) = P_j^(0, beta)(x) P_j^(0, beta)(y) , $
并关于权 $(1 + t)^beta$ 满足加权不变性。Jacobi 情形的 Liouville 正规形势
$ Phi(theta) = N^2 + frac(A, 4 sin^2(theta / 2)) + frac(B, 4 cos^2(theta / 2)) $
及其一、二阶导数恒等式，为相应的 Bernstein 型不等式提供了分析工具。

== 梯度依赖的 Monge–Ampère 方程的内正则性

设 $Omega subset bb(R)^n$ 为开集。对凸函数 $u : Omega -> bb(R)$，记 $M(u)$ 为其 Monge–Ampère 测度；当 $u$ 二阶可微时，$M(u) = op("det")(D^2 u) dif x$。本节研究右端为正的 Monge–Ampère 方程的内正则性：先在常右端情形建立 Pogorelov 与 Calabi 先验估计，再经 Caffarelli 的二进扰动得到二阶 Hölder 正则性，最后用 Schauder 型自举把解提升为光滑的。

#definition[局部 $C^(k,alpha)$ 凸解][
设 $k >= 2$，$0 < alpha <= 1$。称 $u$ 在 $Omega$ 上局部 $C^(k,alpha)$，若 $u in C^k(Omega)$ 且其 $k$ 阶导数在每个紧子集上满足 $alpha$-Hölder 条件；若 $D^2 u$ 处处正定，则称 $u$ 严格凸。
]

先看常右端情形。设 $U subset W subset bb(R)^n$ 为开集，$U$ 有界且 $overline(U) subset W$，光滑函数 $v$ 在 $W$ 上满足 $op("det")(D^2 v) = 1$，并在 $U$ 上为负、在 $partial U$ 上为零。

#theorem[常右端的 Pogorelov 内 $C^2$ 估计][
在上述假设下，$v$ 的二阶导数在 $U$ 内部被 $sup_U abs(v)$ 与到边界 $partial U$ 的距离控制；特别地，对每个紧子集 $K subset U$ 有只依赖于 $n$ 与 $K$ 的一致 $C^2$ 估计。
]

#proof[
对 $log op("det")(D^2 v)$ 沿任一方向求二阶导，并代入 $op("det")(D^2 v) = 1$ 化简，得到关于三阶导数的椭圆型不等式；再对截断函数加权的二阶导数平方应用极大值原理。
]

Calabi 的三阶估计是同一思想的延伸：存在一致常数 $rho_0 in (0, 1/4]$、$delta_0 > 0$ 与 $C_3 >= 0$，使单位球上满足常行列式方程的光滑凸解，只要其函数值与梯度满足由 $delta_0$ 给出的小性条件，就在半径 $rho_0$ 的同心球上满足 $norm(D^3 u) <= C_3$。这两条估计提供了扰动论证所需的光滑模型。

扰动论证还需要若干定量工具。二次缩放把解拉回单位球并保持方程的形式；有界二次多项式的系数估计与沿射线的三阶 Taylor 余项估计给出缩放解同二次逼近之间的定量比较。若两个连续非负密度在球上给出相同的测度，则它们在球心取值相同；而梯度的 $alpha$-Hölder 连续性，在二阶导数可微处可原样转移到二阶导数本身。

#proposition[光滑常行列式逼近][
设 $u_r$ 是单位球上的缩放解，满足 $(1 - eta) c <= op("det")(D^2 u_r) <= (1 + eta) c$，其中 $eta$ 充分小。则存在单位球上的光滑严格凸函数 $w$，满足 $op("det")(D^2 w) = c$，且 Aleksandrov 比较原理给出 $abs(w(y) - u_r(y))$ 被 $eta$ 与 $c$ 的负幂控制。
]

#proof[
先作二次缩放并对边值磨光，再用 Aleksandrov 极大值原理把 Dirichlet 问题化为常右端的严格凸解；所得解的光滑性与比较界由 Calabi 估计和常行列式 Dirichlet 解的连续性给出。
]

现在设 $u : bb(R)^n -> bb(R)$ 全局凸且 $C^1$，梯度全局 $L$-Lipschitz，即 $u in C^(1,1)$；右端 $f$ 局部 Lipschitz 且有正下界。

#theorem[内 $C^(2, 1/4)$ 正则性][
若 $M(u) = f dif x$，则 $u$ 在 $Omega$ 的紧子集上局部 $C^(2, 1/4)$，其 Hessian 正定，并且方程 $op("det")(D^2 u) = f$ 在每一点成立。
]

#proof[
二进缩放把局部问题化为常行列式情形，用上述光滑逼近与 Aleksandrov 比较逐次改进解与二次多项式之间的偏差；偏差按几何级数衰减，Campanato 迭代遂给出二阶导数的 $1/4$-Hölder 估计。严格凸性由二阶导数的正下界推出，方程逐点成立则由 $M(u)$ 与 $op("det")(D^2 u) dif x$ 作为测度相等得到。
]

作为定量副产物，若全局凸的 $C^(1,1)$ 函数 $u$ 的 Monge–Ampère 测度在某个凸区域上控制 $lambda_0 dif x$，则 $u$ 在该区域上满足定量的二次下界，其常数只依赖于 $n$、$L$、$lambda_0$ 与区域的几何量。

最后考虑右端依赖梯度的指数型方程。

#theorem[内 $C^infinity$ 自举][
设 $u$ 在 $Omega$ 上局部 $C^(2,alpha)$，$0 < alpha < 1$，$D^2 u$ 处处正定，并满足 $op("det")(D^2 u) = exp(g(x, nabla u))$，其中 $g$ 光滑。则 $u$ 在 $Omega$ 内局部 $C^infinity$。
]

#proof[
由 $u in C^(2,alpha)$ 知右端局部 $C^(1,alpha)$，常右端的 Schauder 型估计遂给出 $u in C^(3,alpha)$。局部 $C^(k,alpha)$ 映射与光滑标量函数复合仍局部 $C^(k,alpha)$，故右端的正则性随 $u$ 同步提高，逐阶归纳即得光滑性。
]

== 实双曲多项式与多面体 Banach 空间几何

设 $p in bb(R)[X]$。若 $p$ 在 $bb(R)$ 上完全分解为线性因子之积，则称 $p$ 为实双曲多项式，约定零多项式也是实双曲的；记 $cal(H)$ 为其全体。它与半平面稳定性精确对应：$p$ 实双曲，当且仅当 $p = 0$ 或其复化在上半平面内无零点。把 $cal(H)$ 映入自身的线性算子称为保双曲算子。

#theorem[实双曲多项式的封闭性][
  实双曲多项式的导数仍实双曲。对任意 $c in bb(R)$，算子 $p mapsto p + c p'$ 保持实双曲性；当 $alpha > 0$ 时，算子 $p mapsto X p - alpha p'$ 亦然。次数不超过 $d$ 的实双曲多项式之集对逐系数收敛封闭。
]

#proof[
  第一条是 Rolle 定理的推论；其余由实根的交错性与极限下的封闭性推出。
]

两个变元时，称 $P in bb(R)[z, w]$ 为二元实稳定多项式，如果 $z$ 与 $w$ 均属于开上半平面时 $P(z, w) != 0$；记 $cal(S)$ 为这类多项式在局部一致收敛下的闭包。

#theorem[对角线上的单调性][
  若 $F in cal(S)$，则 $y mapsto abs(F(i y, i y))$ 在 $y >= 0$ 上单调不减。此外，$(z, w) mapsto -(z + w) w e^(- z w)$ 属于 $cal(S)$。
]

#proof[
  沿对角线的零点分布及局部一致极限不产生新零点给出单调性；后一例是稳定多项式序列的局部一致极限。
]

设 $X$、$Y$ 为赋范空间，$T : X -> Y$ 为连续线性映射。单位球面上满足 $norm(T x) = norm(T)$ 的点构成 $T$ 的范数达到集；若 $T$ 是连续线性映射空间闭单位球的实极端点，则称 $T$ 为极端收缩。完备非平凡时，$T$ 总在闭单位球的极端点处达到范数。

#theorem[极端收缩的刻画][
  $T$ 是极端收缩，当且仅当 $norm(T) <= 1$，且任何分解 $T = (T_1 + T_2) / 2$（其中 $norm(T_1) <= 1$、$norm(T_2) <= 1$）都迫使 $T_1 = T_2 = T$。非平凡时每个极端收缩的范数恰为 $1$。
]

#theorem[极端收缩与等距][
  有限维实或复 Hilbert 空间上的连续线性映射是极端收缩，当且仅当它是等距。若 $X$ 为有限维多面体实 Banach 空间而 $T : X -> Y$ 是极端收缩，则闭单位球中使 $T$ 达到范数的极端点张成 $X$。
]

#proof[
  前者由单位球的严格凸性得到；后者借助 Hahn–Banach 分离，把张成不足化为保持范数的非平凡扰动。
]

Birkhoff–James 正交性从另一角度刻画这种几何。称 $y$ 与 $x$ 正交，如果对一切标量 $t$ 都有 $norm(x + t y) >= norm(x)$；这样的 $y$ 构成 $x$ 的右正交集，它含零向量、对数乘封闭，在线性等距下保持，并含有余维数为一的子空间。对有限指标集 $iota$，$ell_infinity^iota$ 闭单位球的极端点恰为各坐标模均为 $1$ 的点，$ell_1^iota$ 的极端点恰为支撑在单个坐标上的单位向量；二者的闭单位球都等于其极端点的实凸包。

以下设 $E$ 为有限维实赋范空间。紧凸多面体是非空、紧的有限个闭支撑半空间之交；Minkowski–Weyl 定理断言它恰好是非空凸多胞形。以 $"dim" Q$ 记仿射维数，维数为 $k$ 的非空面称为 $k$-面，余维数为一的面称为刻面，维数为一的面称为棱。每个点位于唯一一个面的相对内部，即包含它的最小面。

#theorem[面数与面多项式][
  对凸多胞形 $Q$，令 $f_k(Q)$ 为其 $k$-面的个数，$F_Q(t) = sum_(k=0)^("dim" Q) f_k(Q) t^k$。则 $F_Q(t) = sum_F t^("dim" F)$，其中 $F$ 遍历非空面；$f_0(Q)$ 等于极端点个数，且 $f_k(Q) >= binom("dim" Q + 1, k + 1)$。若 $Q$ 非空且 $o$ 不在其仿射包中，则以 $Q$ 为底、$o$ 为顶点的棱锥 $P$ 满足 $F_P(t) = 1 + (1 + t) F_Q(t)$。
]

#proof[
  取分离顶点 $v$ 的超平面与之相交，得含 $v$ 的 $k$-面与顶点图的 $(k-1)$-面的一一对应，对维数归纳即得下界；棱锥的面恰为底的面及这些面与顶点生成的棱锥。
]

非退化超矩形的面多项式为 $(2 + t)^n$。多面体剖分是对多胞形的有限分解，胞腔对非空面封闭且两两之交为公共面；顶维胞腔按公共刻面相邻所成的对偶图连通。多胞形的一维骨架以极端点为顶点、以棱为边，沿棱下降即可离开非极小顶点，故骨架连通；满维时顶点处的关联棱不共面。

回到多面体 Banach 空间 $X$ 的闭单位球 $B$。对偶闭单位球的极端点 $f$ 对应于范数暴露面 $lr(\{ x in B | f(x) = 1 \})$。

#theorem[多面体单位球的面结构][
  设 $X$ 为非平凡有限维多面体实 Banach 空间。则 $B$ 的刻面与对偶闭单位球的极端点一一对应，二者数目相等且均为偶数；$B$ 的每个极端点恰为 $"dim" X$ 个两两不同的刻面之交，且在它上面取值为 $1$ 的对偶极端点中有 $"dim" X$ 个线性无关。二维时刻面与棱重合，极端点、棱与刻面数目相同。
]

#proof[
  对应由范数暴露面的刻画给出，偶数性来自对径配对；关联性由面格的链条件得到，二维情形对顶点与刻面的关联作双重计数。
]

若单位球面上的点恰有一个赋范支撑泛函，则称其为光滑点。有限维时，对偶空间中的光滑点恰好是在原空间单位球面上唯一达到范数的单位泛函；多面体情形下，$x$ 是光滑点当且仅当它位于 $B$ 的某个刻面的相对内部。子空间对偶球的极端点可延拓为全空间对偶球的极端点。

== 核最大均值偏差、加权核岭回归与泛核

设 $X$ 为紧空间，$K : X times X -> bb(R)$ 为联合连续的正半定核，$cal(H)_K$ 为其再生核希尔伯特空间。概率测度 $mu$ 的核均值嵌入为 $Phi_K(mu) = integral K(x, dot.c) dif mu$。

#definition[核最大均值偏差][
  两个概率测度 $mu, nu$ 之间的核最大均值偏差定义为
  $ op("MMD")_K (mu, nu) = norm(Phi_K(mu) - Phi_K(nu))_(cal(H)_K) . $
]

其平方可写成能量型二重积分
$ op("MMD")_K (mu, nu)^2 = integral.double K(x, y) dif(mu - nu)(x) dif(mu - nu)(y) , $
并有变分表示：它等于 $abs(integral f dif mu - integral f dif nu)$ 在 $cal(H)_K$ 的单位球上对 $f$ 取的上确界。核均值嵌入以及 MMD 关于概率测度的弱收敛拓扑是联合连续的。

为把弱\*拓扑显式度量化，在紧度量空间上取 $C(X, bb(R))$ 中的稠密序列 $(g_n)$，令 $h_n = g_n / (1 + norm(g_n))$，并定义级数核
$ K_omega(x, y) = sum_(n = 0)^infinity 2^(-(n + 1)) h_n(x) h_n(y) . $

#theorem[弱\*拓扑的显式度量化][
  设 $X$ 为紧度量 Borel 空间。由 $K_omega$ 诱导的 MMD 分离概率测度，并且
  $ op("MMD")_(K_omega) (mu_n, mu) -> 0 $
  当且仅当 $(mu_n)$ 弱\*收敛于 $mu$。因此 $op("MMD")_(K_omega)$ 给出概率测度空间上的一个度量，其诱导的拓扑恰为弱\*拓扑。
]

#proof[
  平方 MMD 展开为系数平方的级数，稠密性保证该级数分离测度；而级数依上确界范数收敛给出与逐坐标收敛的等价性。
]

设 $K(x, x) <= B$ 对一切 $x$ 成立，$hat(mu)_M$ 为由 $M$ 个独立同分布样本构成的经验测度。经验偏差 $x |-> op("MMD")_K (mu, hat(mu)_M)$ 满足坐标有界差性质，其统一常数为 $2 sqrt(B) / M$。

#theorem[经验偏差的非渐近界][
  在上述假设下
  $ bb(E) op("MMD")_K (mu, hat(mu)_M) <= sqrt(B / M) , $
  并且同一有界差常数给出的 McDiarmid 不等式对经验 MMD 给出指数型集中界。
]

#proof[
  展开平方 MMD 后交叉项的期望为零，只剩下 $M^(-1)$ 量级的对角项；集中性则直接由有界差不等式得到。
]

下面转向取值于实希尔伯特空间 $V$ 的核希尔伯特空间 $cal(H)$。给定样本 $x_1, dots, x_n in X$、目标 $y_i in V$、非负权 $w_i$ 与 $lambda > 0$，加权经验求值算子 $S_(w, x)$ 把 $f$ 送到 $(sqrt(w_i) / sqrt(n) f(x_i))_i$，加权经验协方差算子为 $T_(w, x) = S_(w, x)^* S_(w, x)$，它是自伴正算子；令
$ b_(w, x, y) = n^(-1) sum_(i = 1)^n w_i K(x_i, dot.c) y_i , $
以及加权目标泛函
$ J_(w, x, y, lambda)(f) = n^(-1) sum_(i = 1)^n w_i norm(f(x_i) - y_i)^2 + lambda norm(f)^2 . $

#theorem[加权核岭估计][
  估计量 $hat(f) = (T_(w, x) + lambda 1)^(-1) b_(w, x, y)$ 是 $J_(w, x, y, lambda)$ 的唯一全局极小点，满足正规方程
  $ T_(w, x) hat(f) + lambda hat(f) = b_(w, x, y) , $
  且对任意参照元 $f$ 有
  $ lambda norm(hat(f))^2 <= lambda norm(f)^2 + n^(-1) sum_(i = 1)^n w_i norm(f(x_i) - y_i)^2 . $
]

#proof[
  目标泛函是严格凸的，其梯度为零的点即正规方程的解；由正性知 $T_(w, x) + lambda 1$ 可逆且逆的算子范数不超过 $lambda^(-1)$，代入极小点的变分不等式即得范数界。权全为 $1$ 时退回通常的核岭回归。
]

核的 Mercer 特征值序列 $mu = (mu_k)$ 刻画了上述估计的复杂度。对 $delta > 0$ 定义临界维数
$ d(delta) = min lr(\{ j >= 1 | mu_(j - 1) <= delta^2 \}) , $
并称 $mu$ 是 $c$-正则的，若对每个 $delta > 0$ 都有
$ sum_(k >= d(delta)) mu_k <= c d(delta) delta^2 . $

#theorem[谱复杂度界][
  若 $mu$ 是 $c$-正则的 Mercer 特征值序列，则对每个 $delta > 0$，
  $ sum_(k = 0)^infinity mu_k / (mu_k + delta^2) <= (1 + c) d(delta) , quad sum_(k = 0)^infinity min(delta^2, mu_k) <= (1 + c) d(delta) delta^2 . $
]

#proof[
  把级数按 $k < d(delta)$ 与 $k >= d(delta)$ 分开：前一段每项不超过 $1$，后一段由正则性控制。
]

有限秩序列与多项式衰减序列 $mu_k <= c_0 (k + 1)^(-2 alpha)$（$alpha > 1 / 2$）都给出 $d(delta)$ 的显式上界，从而也给出上述两式的显式界。此外，若 $theta$ 落在半径 $3 R$ 的 Mercer 椭球内且 $sum_k theta_k^2 <= r^2$，则加权平方比 $sum_k theta_k^2 / min(r^2, mu_k R^2)$ 被一个绝对常数控制，这给出椭球上的局部化原理。

最后讨论核的泛性。称紧空间上的联合连续正半定核是泛的，若其截面 $K(x, dot.c)$ 的线性张成在 $C(X, bb(R))$ 中稠密。泛性对可逆数倍、同胚拉回、紧 Hausdorff 空间上的张量积与逐坐标乘积以及与联合连续正半定核相加封闭，并可限制到闭子集；常数核在至少含两点的紧 Hausdorff 空间上不是泛的，这说明可加性中的正半定假设不可省略。实内积空间 $E$ 上的高斯核 $k_c(x, y) = exp(- c norm(x - y)^2)$ 在 $c >= 0$ 时正半定，在 $c > 0$ 时于 $E$ 的任意紧子集上泛。

在非紧情形宜把泛性加强为 $C_0$-版本：称 $k$ 为 $C_0$-核，若它联合连续、每个截面在无穷远处消失且对角有界；在此基础上若截面张成在 $C_0(X, bb(R))$ 中稠密，则称 $k$ 为 $C_0$-泛的。紧空间上 $C_0$-泛性与泛性一致。

#theorem[$L^1$ 零化子定理][
  设 $X$ 为局部紧正则空间，$mu$ 为其上的正则 Borel 测度，$k$ 为 $X$ 上的 $C_0$-泛核。若 $g in L^1(mu)$ 与每个截面 $k(x, dot.c)$ 正交，则 $g = 0$ 几乎处处。
]

#proof[
  由稠密性，$g$ 与整个 $C_0(X, bb(R))$ 正交；而局部紧空间上的符号 Jordan–Riesz 表示把每个连续线性泛函写成两个有限正则测度之差，于是 $g$ 只能几乎处处为零。
]

高斯核 $k_tau(x, y) = exp(- (tau / 2) norm(x - y)^2)$ 在 $tau > 0$ 时是有限维实内积空间的任意闭子集上的 $C_0$-泛核；同理，迹指数核 $exp(tau op("tr")(X^T Y))$ 在 $tau > 0$ 时是 $"SO"(N)$ 上的 $C_0$-泛核，因而也是泛核。常数核在 $bb(R)$ 上不是 $C_0$-核，在两点空间上不是 $C_0$-泛核，说明这些条件并非空泛。

== $q$-微积分与基本超几何级数

设 $R$ 为交换环，$q in R$。$q$-整数定义为 $[n]_q = 1 + q + ... + q^(n-1)$，$q$-阶乘为 $[n]_q! = product_(k=1)^n [k]_q$，有限 $q$-Pochhammer 记号为 $(a; q)_n = product_(k=0)^(n-1)(1 - a q^k)$；当 $norm(q) < 1$ 时其无穷乘积记作 $(a; q)_infinity$。在域中若 $q != 1$，则 $[n]_q = (1 - q^n)/(1 - q)$。在赋范域上，$norm(q) < 1$ 保证 $(q; q)_n != 0$，而在实数域上当 $q >= 0$、$n > 0$ 时 $[n]_q$ 与 $[n]_q!$ 均为严格正数。在任意交换环中恒有桥接恒等式 $(q; q)_n = (1 - q)^n [n]_q!$；若 $K$ 为域且 $q != 0$，则对 $n < k$ 有截断消失 $(q^(-n); q)_k = 0$。

Jackson $q$-导数是 $q$-微积分的基本算子，它以差商代替导数。

#definition[Jackson $q$-导数与 $q$-积分][设 $bb(K)$ 为赋范域，$f : bb(K) -> bb(K)$。当 $x != 0$ 时令
$ (D_q f)(x) = (f(x) - f(q x))/((1 - q) x) $，
并令 $(D_q f)(0) = f'(0)$；以 $D_(q^(-1))$ 记基取 $q^(-1)$ 的相应算子。若 $a != 0$，Jackson 定积分定义为
$ integral_0^a f(t) dif t = (1 - q) a sum_(n=0)^infinity q^n f(a q^n) $。]

在 $x != 0$、$q != 0$ 处有对偶关系 $(D_(q^(-1)) f)(x) = (D_q f)(x/q)$ 与交换律 $D_q D_(q^(-1)) f = q^(-1) D_(q^(-1)) D_q f$。若 $D_q F = f$ 在某集合上成立，则称 $F$ 为 $f$ 的不定 $q$-积分。对无穷 $q$-Pochhammer 乘积求导是线性的：例如当 $norm(q) < 1$ 时
$ D_q (t |-> (c t; q)_infinity)(x) = -c/(1 - q) (c q x; q)_infinity $。
微积分基本定理在此框架下仍然成立。

#theorem[$q$-微积分基本定理][设 $a != 0$，$q != 1$，且定义 $integral_0^a$ 的级数可和。则
$ D_q (integral_0^x f(t) dif t)(a) = f(a) $；
若此外 $f(a q^N) -> L$，则
$ integral_0^a (D_q f)(t) dif t = f(a) - L $。]

#proof[把 $q$-积分的级数代入 $q$-差商并逐项相消，得到有限和的望远镜恒等式；取极限即得第二式。端点情形 $a = 0$ 由 $f$ 在 $0$ 处的连续性或可微性单独处理。]

基本超几何级数 ${}_r phi_s$ 的第 $k$ 项由上下参数的 $q$-Pochhammer 乘积除以 $(q; q)_k$，再乘以 $(-1)^k q^(binom(k, 2))^(1 + s - r) z^k$ 给出。其收敛性由 $q$-二项式定理控制：若 $bb(K)$ 为完备赋范域、$norm(q) < 1$ 且 $norm(z) < 1$，则
$ sum_(k=0)^infinity (a; q)_k/(q; q)_k z^k = (a z; q)_infinity/(z; q)_infinity $。
当上参数为 $q^(-n)$ 时，级数终止为 $n$ 次多项式；圆盘条件 $norm(z) < 1$ 是尖锐的，$norm(z) >= 1$ 时级数的一般项不趋于零。

基本超几何级数的两个经典特例是 $q$-Airy 函数 $"Ai"_q(x) = {}_1 phi_1(0; -q; q, -x)$ 与 Ramanujan 整函数 $A_q(x) = {}_0 phi_1(-; 0; q, -q x)$。当 $norm(q) < 1$ 时二者的定义级数在每一点收敛并给出整函数，分别满足三项移位关系
$ "Ai"_q(q^2 x) + x "Ai"_q(q x) - "Ai"_q(x) = 0 $
与
$ A_q(x) - A_q(q x) = -q x A_q(q^2 x) $，
同时各自满足一个二阶 $q$-差分方程。Jackson 的三类 $q$-Bessel 函数则由带参数 $q^(nu + 1)$ 的超几何级数定义，其二阶 $q$-差分方程与权函数由 $q$-Pochhammer 无穷乘积给出。

$q$-二项式系数 $binom(n, r)_q$ 在非交换代数中有一类由二次换位关系支配的推广。设 $A$ 为结合 $R$-代数，$R S = q S R + h S^2$。Benaoum 的 $(q, h)$-二项式系数定义为
$ binom(n, r)_(q, h) = binom(n, r)_q product_(i=0)^(r-1)(1 + h [i]_q) $，
其齐次双参数版本为 $binom(n, r)_(q; a, b) = binom(n, r)_q product_(i=0)^(r-1)(a + b [i]_q)$。二者都满足变形的 Pascal 递推，并在 $h = 0$ 时退化为 Schützenberger 的 $q$-二项式系数、在 $q = 1$ 时退化为下降阶乘变形。

#theorem[Benaoum 非交换二项式定理][若 $R S = q S R + h S^2$，则对每个自然数 $n$ 成立
$ (R + S)^n = sum_(k=0)^n binom(n, n - k)_(q, h) S^(n - k) R^k $。]

#proof[先由换位关系归纳出右幂换位律 $R S^m = q^m S^m R + h [m]_q S^(m+1)$，再对 $n$ 归纳并用变形 Pascal 递推合并同类项。]

在多项式环 $R[X]$ 上，无因子 Chen–Liu 算子由 $X D_q p = p(X) - p(q X)$ 刻画，它满足非对称乘积法则与精确的迭代 $q$-Leibniz 公式；形式幂级数与标量函数上同样成立，并与 Jackson 导数相差因子 $1 - q$。$q$-Appell 多项式列由 $P_0 = 1$ 与 $D_q P_(n+1) = [n + 1]_q P_n$ 刻画，在每个正 $q$-整数均非零因子的环上由其在原点的取值唯一确定，并可写成 $sum_(k<=n) binom(n, k)_q a_k X^(n-k)$。系数序列在 $q$-二项式卷积下构成交换群，其群运算与 $q$-umbral 复合一致；相应的形式 $q$-指数生成级数在所有 $[n]_q!$ 可逆时把卷积映为乘积。

最后，当 $q$ 沿实轴趋于 $1$ 时，$q$-记号退化为经典对象：$[n]_q -> n$，$binom(n, k)_q -> binom(n, k)$，$(q; q)_n/(1 - q)^n -> n!$，$(q^a; q)_k/(1 - q)^k -> (a)_k$；在开单位圆盘内
$ (q^a t; q)_infinity/(t; q)_infinity -> (1 - t)^(-a) $，
而适当缩放的基本超几何级数则收敛到经典的广义超几何级数。

== 有限阶整函数、Bohr 半径与 $overline(partial)$-Neumann 算子的紧性

设 $d >= 1$。在 $bb(C)^d$ 上记欧氏范数 $|z| = sqrt(sum_j abs(z_j)^2)$，对整函数 $f : bb(C)^d -> bb(C)$ 记球面最大模 $M(f, r) = op("sup")_(abs(z) = r) abs(f(z))$。

#definition[增长阶][
  整函数 $f$ 的增长阶定义为
  $ rho(f) = op("limsup")_(r -> infinity) max(0, (log log max(1, M(f, r))) / log r). $
  若存在 $rho >= 0$ 使 $rho(f) <= rho$，则称 $f$ 为有限阶整函数。
]

增长阶恒非负，且 $rho(f) <= rho$ 等价于：对每个 $epsilon > 0$ 存在 $r_epsilon > 0$，使 $r >= r_epsilon$ 时 $M(f, r) <= exp(r^(rho + epsilon))$。一维时这与经典的阶定义一致。多元多项式的阶为 $0$；两个连续函数之积的阶不超过它们的公共上界，取负不改变阶。

记 $f_m$ 为 $f$ 在原点的 $m$ 次齐次 Taylor 多项式，求和取遍总次数为 $m$ 的多重指标 $alpha$：
$ f_m(z) = sum_alpha c_alpha(f) z^alpha. $
整函数按次数分组的全局展开 $f = sum_(m >= 0) f_m$ 无条件收敛且唯一，并且对单位球面上的 $theta$ 与 $r > 0$ 有 $abs(f_m(theta)) <= M(f, r) / r^m$。因此，$rho(f) <= rho$ 也可由 $f_m$ 在单位球面上的最大模随 $m$ 的指数衰减来刻画。

更一般地，设 $E$ 为复赋范空间。若对每个 $A' > A$ 都有 $f(z) = O(exp(norm(z)^(A')))$（当 $norm(z) -> infinity$），则称 $f$ 的阶不超过 $A$；这样的 $A$ 存在时称 $f$ 有限阶。该性质对常数函数、和、仿射代换、沿复仿射直线的限制以及坐标方向的偏导数封闭。在真赋范空间上，有限阶等价于存在 $A > 0$ 与 $C > 0$ 使 $norm(f(z)) <= C exp(norm(z)^A)$。

#theorem[零自由有限阶整函数的 Hadamard 分解][
  设 $f : bb(C)^d -> bb(C)$ 为无零点的有限阶整函数，则存在多元多项式 $P$ 使 $f(z) = exp(P(z))$。若整函数 $f$、$g$ 满足 $f(z) g(z) = 1$ 且 $f$ 有限阶，则 $f(z) = exp(P(z))$，$g(z) = exp(-P(z))$。
]
#proof[
  有限维复赋范空间上的无零点整函数有整体全纯对数 $G$。沿每条复仿射直线限制后，一维的 Hadamard 分解表明该限制是多项式，其次数由增长阶一致控制，故 $G$ 本身为多项式。
]

#proposition[指数多项式和的线性无关性][
  设指标集有限，$P_i$、$Q_i$ 为 $bb(C)^d$ 上的多项式，且当 $i != j$ 时 $P_i - P_j$ 非常数。若对一切 $z$ 有 $sum_i Q_i(z) exp(P_i(z)) = 0$，则每个 $Q_i = 0$。
]
#proof[
  先按 $P_i - P_j$ 为常数的关系分组，再沿一般位置的复直线限制并应用一维的 Borel 线性无关性；指数差为常数的各项合并后逐组处理。
]

同一论证给出差分与偏微分刚性。若 $c != 0$ 且 $P(z + m c) - P(z) = eta$，则 $P(z) = sum_j a_j z_j + Phi(z)$，其中 $Phi$ 是 $c$-周期多项式；若 $P(z + m c) + P(z) = eta$，则 $P$ 为常数。在二元情形，若 $k >= 1$ 且 $z_0$ 方向的 $k$ 阶偏导数满足 $(partial / partial z_0)^k exp(P) = C exp(P)$，则 $P(z) = a_0 z_0 + Q(z_1)$ 且 $a_0^k = C$。例：$exp(exp(z_0))$ 不是有限阶的，说明有限阶对一般复合不封闭；坐标函数 $z_1$ 有限阶但有零点，故分解定理中的无零点假设不可去。

设 $C_d = 1 / sqrt((d - 1)!)$。Bargmann–Fischer 估计断言，$m$ 次齐次多项式 $P$ 的 Fischer 范数满足 $norm(P)_F <= C_d sqrt((m + d - 1)!) M(P, 1)$；结合上面的阶刻画，对阶不超过 $rho$ 的整函数得到 $norm(f_m)_F$ 的 Stirling 型衰减界。常系数多项式微分算子 $Q(D) = sum_alpha c_alpha partial^alpha$ 保持整函数并与线性运算交换，它在齐次 Taylor 分量上的作用由 $partial^alpha f$ 的 Taylor 系数公式给出，乘以多项式时的卷积公式也成立。

下面转向 Bohr 半径。设 $Omega subset bb(C)^n$ 为开集。归一化 Carathéodory 类 $cal(B)(Omega)$ 由在 $Omega$ 上全纯、实部为正且 $f(0) = 1$ 的函数组成；其中等于多项式的函数构成 $cal(P)(Omega)$，形如 $1 + P_m$（$P_m$ 为 $m$ 次齐次）的函数构成 $cal(P)^m(Omega)$。这些类对保持原点的全纯拉回与实凸组合封闭。Minkowski 球 $B_(ell_q^n) = lr(\{ z : (sum_j abs(z_j)^q)^(1/q) < 1 \})$ 在 $1 <= q$ 时是开、完备的 Reinhardt 集并且对数凸，$q$ 增大时集合扩大，$q = infinity$ 时即单位多圆盘。

对 $p > 0$，把 $f$ 的 Taylor 系数按齐次次数分组并取 $p$ 次幂求和，得到 $p$ 幂 Bohr 和；$H^n_p(Omega)$ 是使所有 $f in cal(B)(Omega)$ 在 $rho Omega$ 上该和不超过 $1$ 的最大 $rho$。经典 Bohr 半径 $K^n(Omega)$、算术半径 $A_p(Omega)$ 与 Reinhardt 缩放泛函 $S(Omega_1, Omega_2) = inf lr(\{ t > 0 : Omega_1 subset t Omega_2 \})$ 满足 $S(B_(ell_q^n), B_(ell_1^n)) = n^(1 - 1/q)$、$S(B_(ell_infinity^n), B_(ell_1^n)) = n$ 以及 $A_p(t Omega) = t A_p(Omega)$。

#lemma[Carathéodory 切片估计][
  设 $Omega$ 为开完备 Reinhardt 集，$f in cal(B)(Omega)$，$m >= 1$，则对一切 $z in Omega$ 有 $abs(f_m(z)) < 2$，从而 $1 + f_m / 2 in cal(P)^m(Omega)$。若半径为 $R_j$ 的闭多圆盘包含于 $Omega$，则还有
  $ sum_(sum_j alpha_j = m) abs(c_alpha(f))^2 product_j R_j^(2 alpha_j) <= 4. $
]
#proof[
  沿 $z$ 方向的复直线作切片并应用一维的 Carathéodory 系数估计；Parseval 界则由在闭多圆盘上对第 $m$ 次齐次分量积分得到。
]

#theorem[幂次 Bohr 半径的精确值][
  对 $n >= 1$、$1 <= q <= infinity$ 与 $p >= 2$，
  $ H^n_p(B_(ell_q^n)) = ((2^p - 1) / (2^(p + 1) - 1))^(1 / p). $
  一维时，对一切 $p > 0$ 与 $q >= 1$ 同样成立；特别地 $K^1(bb(D)) = 1 / 3$。
]
#proof[
  上界由齐次 Carathéodory 函数给出，下界由切片估计与 Parseval 界对按次数分组的展开求和得到。
]

最后考虑 $overline(partial)$-Neumann 算子。设 $Omega subset bb(C)^n$ 为有界伪凸域，边界 $C^infinity$ 光滑。Diederich–Fornaess 定理保证 $Omega$ 上存在有界的 $C^2$ 多重次调和穷竭函数。若边界满足 Catlin–Sibony 性质 $(P_q)$（$1 <= q <= n$），则可构造取值于 $[0, B]$ 的全局 $C^2$ 权函数，其常数 $B$ 与辅助参数无关，而复合 Levi 曲率在 $(0, q + 1)$ 形式上由最小的 $q + 1$ 个特征值之和控制，并在紧集之外满足所需的正性条件。配合这类权，有两区域的加权 $L^2$ 可解性：给定紧集 $K subset Omega$ 与曲率在 $K$ 外充分正的权，$overline(partial)$-闭形式可在 $K$ 附近与整体分别求解，所得误差由紧集吸收。另一方面，光滑截断的 $(0, k + 1)$ 形式在弱 $overline(partial)$ 与平权 $overline(partial)^*$ 图域中有一致的 $L^2$ 平移模估计，从而控制磨光逼近的误差；内部 Rellich 紧性则说明，图范数有界的光滑截断形式族在 $Omega$ 内部全有界。

#theorem[Catlin–Fu–Straube 紧性定理][
  设 $Omega subset bb(C)^n$ 为有界伪凸域，边界 $C^infinity$ 光滑并满足 Catlin 性质 $(P_q)$，$1 <= q <= n$。则 $overline(partial)$-Neumann 算子 $N_q$ 是紧算子。
]
#proof[
  由性质 $(P_q)$ 构造有界 $C^2$ 权，加权可解性给出解的局部估计，误差由紧集控制；再由内部 Rellich 紧性与平移模的一致估计推出解算子把图范数有界集映为全有界集。
]

== 多重次调和函数与多圆盘上的有理内函数

设 $V$ 为复赋范空间，$U subset V$，并令 $overline(bb(R)) = bb(R) union \{ +infinity, -infinity \}$。

#definition[多重次调和函数][设 $u : V -> overline(bb(R))$。称 $u$ 在 $U$ 上多重次调和，若 $u$ 在 $U$ 上上半连续且不取值 $+infinity$，并且对任意 $z in U$、$v in V$，只要闭复仿射圆盘 $lr(\{ z + zeta v | norm(zeta) <= 1 \}) subset U$，就有 $u(z)$ 不超过它沿该圆盘边界的圆平均，即
$ u(z) <= (1 / (2 pi)) integral_0^(2 pi) u(z + e^(i theta) v) dif theta $。]

#theorem[圆平均刻画][设 $phi : V -> bb(R)$ 在 $U$ 上连续。则 $phi$ 在 $U$ 上多重次调和，当且仅当对任意 $z in U$、$v in V$ 及 $r > 0$，只要 $lr(\{ z + zeta v | norm(zeta) <= r \}) subset U$，便有
$ phi(z) <= (1 / (2 pi)) integral_0^(2 pi) phi(z + r e^(i theta) v) dif theta $。]

多重次调和性只依赖函数在 $U$ 上的取值，并对限制到子集封闭。常数函数、逐点和、非负数乘、逐点最大、递减序列的逐点下确界，以及与连续复线性映射和平移、与凸的单调不减函数的复合，都保持这一性质。全纯函数给出基本例子：若 $f$ 在开集 $U$ 上全纯，则 $log norm(f)$（在零点取 $-infinity$）与 $norm(f)^p$（$p > 0$）都在 $U$ 上多重次调和，其依据是 Jensen 公式。

#theorem[极大值原理][设 $U subset V$ 为连通开集，$u$ 在 $U$ 上多重次调和。若存在 $z_0 in U$ 使 $u(z) <= u(z_0)$ 对一切 $z in U$ 成立，则 $u$ 在 $U$ 上恒为 $u(z_0)$。又若 $K subset V$ 非空紧，$u$ 在 $K$ 上相对上半连续且在 $K$ 的内部多重次调和，则存在 $z_0 in partial K$ 使 $u(z) <= u(z_0)$ 对一切 $z in K$ 成立。]

#proof[在过 $z_0$ 的每个闭复仿射圆盘上应用圆平均不等式并迭代，即可把内部的最大值推到边界；紧的情形再由上半连续性排除内部最大点。]

特别地，全空间上有上界的多重次调和函数必为常数；闭单位圆盘上的平面 Hopf 引理给出边界附近的线性增长估计。多重次调和性还是局部性质。

在点 $z_0$ 处，$u$ 的 Lelong 数定义为
$ nu(u, z_0) = op("liminf")_(z -> z_0, z != z_0) u(z) / log norm(z - z_0) $，
它只依赖去心邻域上的取值，对逐点不等式反单调，对正数倍缩放齐次；局部有界的函数 Lelong 数为零，而 $z |-> log norm(z - z_0)$ 的 Lelong 数为 $1$。

#theorem[奇点可去性][设 $u$ 在去心圆盘 $lr(\{ z | norm(z - z_0) < R \}) without \{ z_0 \}$ 上多重次调和，且在该去心邻域上局部有上界，则 $u$ 可延拓为整个圆盘上的多重次调和函数。若 $u$ 为实值且沿去心邻域趋于有限极限 $L$，则令 $u(z_0) = L$ 即得圆盘上的连续多重次调和函数。]

#proof[局部上界使 Lelong 数为零，于是圆盘上的圆平均不等式在中心点也成立。]

严格多重次调和性要求 $phi$ 多重次调和、不恒为 $-infinity$，并且对任意紧支光滑函数 $theta$ 存在 $epsilon_0 > 0$，使 $phi + epsilon theta$ 对一切 $abs(epsilon) < epsilon_0$ 仍多重次调和；对 $C^2$ 函数，这等价于 Levi 形式正定。在非平凡复仿射圆盘上取常值的函数不可能严格多重次调和，而 $norm(z)^2$ 严格多重次调和。域的核心集由那些点组成：在这些点上，任何有上界并满足相应光滑性条件的多重次调和函数都不是严格多重次调和的。

在有限维情形，全纯映射的拉回保持多重次调和性，双全纯映射下则不变；有限多个连续多重次调和函数经凸的、逐坐标不减的函数复合后仍多重次调和，并可用光滑函数逼近。在复流形上，多重次调和性通过局部坐标定义，强极大值原理与紧连通流形上的 Liouville 定理仍然成立。

平面幂角核 $P_alpha(w) = norm(w)^alpha cos(alpha op("arg") w)$ 在 $alpha > 0$ 时全平面连续、在割平面上调和。当 $0 < alpha <= 1$ 时它在去心平面上次调和，故与全纯函数的复合仍次调和，由此得到乘积核 $(z, w) |-> P_alpha(z w)$ 在 $bb(C)^2$ 上多重次调和；$alpha = 3 slash 2$ 时这一结论失效。

Kiselman 的部分 Legendre 变换 $cal(L)_l u(z) = op("inf")_(tau != 0) lr(( u(z, tau) - l log norm(tau)^2 ))$ 关于斜率参数 $l$ 是凹的上半连续函数；在圆不变的情形它化为一维凹 Legendre 变换，后者满足 Fenchel–Young 不等式与 Fenchel–Moreau 双共轭定理。关于 $l$ 凹、关于底点上半连续且局部一致有界的一族函数，其在紧区间上的上确界包络仍上半连续。

现在转向多圆盘。对 $p in bb(C)[z_1, dots, z_d]$，反射多项式 $tilde(p)$ 把每个单项式的多重次数 $m$ 换成 $N - m$ 并取系数共轭，等价地 $tilde(p)(z) = z^N overline(p(1 / overline(z)))$。称 $p$ 在多圆盘上稳定，若它在开单位多圆盘 $bb(D)^d$ 上无零点；称 $p$ 无环面，若 $p$ 与 $tilde(p)$ 互素。稳定多项式在闭多圆盘上控制其反射。

#definition[多圆盘有理内函数][函数 $f$ 称为 $bb(D)^d$ 上的内函数，若 $f$ 全纯、$norm(f) <= 1$，且对几乎处处的 $zeta in bb(T)^d$，$f$ 沿径向趋于某个模为 $1$ 的值。若存在互素多项式 $P, Q$（$P != 0$）使 $P f = Q$ 在 $bb(D)^d$ 上成立，则称 $f$ 为有理内函数。]

#theorem[Rudin–Stout 定理][设 $P != 0$ 为稳定且无环面的多项式，$c$ 为模 $1$ 的常数，$alpha in bb(N)^d$。则
$ f(z) = c z^alpha tilde(P)(z) / P(z) $
是 $bb(D)^d$ 上的有理内函数；反之，每个有理内函数都可写成这种形式。]

#proof[若 $P$ 与 $Q$ 互素且 $P f = Q$ 在多圆盘上成立，则 Bézout–Hurwitz 零点分离表明 $P$ 在多圆盘上无零点，从而 $P$ 稳定；再由稳定多项式对反射的控制得到模不超过 $1$ 与径向边界值。]

在 $P(zeta) != 0$ 的边界点 $zeta in bb(T)^d$，第 $k$ 个坐标的 Carathéodory–Julia 权
$ omega_k(zeta) = alpha_k + op("deg")_k P - 2 op("Re") lr(( zeta_k partial_k P(zeta) / P(zeta) )) $
非负，并给出 $f$ 沿坐标切片与对角径向的导数极限。有理内函数的边界奇点集是闭的；对稳定无环面的 $P$，它恰为 $P$ 在 $bb(T)^d$ 上的零点。例如 $P = 2 - z_1 - z_2$ 的相应函数以 $lr((1, 1))$ 为唯一边界奇点。一维 Blaschke 因子 $(z - a) / (1 - overline(a) z)$（$norm(a) < 1$）是有理内函数，其权为 Poisson 核 $(1 - norm(a)^2) / norm(zeta - a)^2$。

== 法向迹为零的向量场空间 $H_0(op("div"); Omega)$

设 $E$ 为有限维实内积空间，$mu$ 为 $E$ 上的加性 Haar 测度，$Omega subset E$ 为开集。记 $L^2(Omega; E)$ 与 $L^2(Omega; bb(R))$ 为关于 $mu$ 在 $Omega$ 上的限制的平方可积函数空间，并令 $J = L^2(Omega; E) times L^2(Omega; bb(R))$ 为它们的乘积 Hilbert 空间，赋以欧氏乘积内积。对 $phi in W^(1,2)(Omega)$，以 $phi$ 表示其函数值，以 $nabla phi in L^2(Omega; E)$ 表示其梯度，二者均视为 $J$ 中相应分量空间里的元素。以下用 $chevron.l dot, dot chevron.r$ 表示相应 $L^2$ 空间的内积，它们都是 $Omega$ 上按 $mu$ 的积分。

#definition[Green 泛函与空间 $H_0(op("div"); Omega)$][对每个 $phi in W^(1,2)(Omega)$，定义 $J$ 上的线性泛函 $ell_phi$ 为 $ ell_phi (v, g) = chevron.l v, nabla phi chevron.r + chevron.l g, phi chevron.r, quad (v, g) in J, $ 其中两个内积分别取自 $L^2(Omega; E)$ 与 $L^2(Omega; bb(R))$；由 Cauchy–Schwarz 不等式，它是连续线性泛函，其范数不超过 $norm(nabla phi)_(L^2(Omega; E)) + norm(phi)_(L^2(Omega; bb(R)))$。定义 $ H_0(op("div"); Omega) = inter.big_(phi in W^(1,2)(Omega)) op("ker") ell_phi subset J. $ 这是 $J$ 中一族连续线性泛函的核的交，因而是闭子空间，关于诱导内积成为 Hilbert 空间。其元素写作 $u = (v, g)$，其中 $v in L^2(Omega; E)$ 称为向量场分量，$g in L^2(Omega; bb(R))$ 称为 $u$ 的弱散度，记作 $g = op("div") u$；取坐标的两个投影都是连续线性映射。反之，若 $v$ 与 $g$ 满足对一切 $phi in W^(1,2)(Omega)$ 都有 $ell_phi (v, g) = 0$，则 $(v, g)$ 确定该空间的一个元素。]

上述条件正是说向量场的弱法向迹对所有 $W^(1,2)(Omega)$ 检验函数为零，因此该空间是经典空间 $H_0(op("div"); Omega)$ 在一般开集上的定义，不要求 $Omega$ 有界或具有光滑边界。把向量场与候选散度一并放进乘积空间 $J$，使散度成为元素自身的一部分而不必预先由向量场决定；闭性则保证了极限过程下这一结构不被破坏，所得空间上的内积与范数也直接继承自 $J$。

#theorem[弱 Green 恒等式][对任意 $u = (v, g) in H_0(op("div"); Omega)$ 与任意 $phi in W^(1,2)(Omega)$，有 $ chevron.l v, nabla phi chevron.r + chevron.l g, phi chevron.r = 0. $ 等价地，$ integral_Omega (chevron.l v(x), nabla phi(x) chevron.r + g(x) phi(x)) dif mu(x) = 0. $]

#proof[按定义，$u$ 落在每个 $ell_phi$ 的核中，代入即得第一式；第二式由 $L^2$ 内积的积分表示给出。] 这表明 $u$ 的两个分量在每个检验函数处互相匹配：向量场与梯度的配对恰好抵消弱散度与函数值的配对。

#theorem[图内积与图范数][对 $u = (v, g)$ 与 $u' = (v', g')$，有 $ chevron.l u, u' chevron.r = chevron.l v, v' chevron.r + chevron.l g, g' chevron.r, $ 且右端可写成 $Omega$ 上的积分。特别地，$ norm(u)^2 = norm(v)_(L^2(Omega; E))^2 + norm(g)_(L^2(Omega; bb(R)))^2, $ 从而向量场分量与弱散度各自的 $L^2$ 范数都被图范数控制。]

这是乘积空间 $J$ 的内积限制到闭子空间上的结果，于是 $H_0(op("div"); Omega)$ 作为 $J$ 的闭子空间完备，其拓扑由两个分量的 $L^2$ 范数共同决定。

#proposition[向量场分量的单射性][若 $u = (v, g) in H_0(op("div"); Omega)$ 的向量场分量 $v = 0$，则 $g = 0$。因此两个元素相等当且仅当它们的向量场分量相等，弱散度由向量场唯一确定，映射 $u arrow.r v$ 是单射。]

#proof[由弱 Green 恒等式，$g$ 与所有 $phi in W^(1,2)(Omega)$ 在 $L^2(Omega; bb(R))$ 中正交，故 $g = 0$；对两个元素作差即得其余结论。弱散度对向量场的这种唯一性正是把散度并入元素定义的合理性所在。]

#example[光滑紧支向量场与非平凡性][设 $Phi in cal(D)(Omega; E)$ 为光滑紧支向量场。则 $Phi$ 连同其经典散度给出 $H_0(op("div"); Omega)$ 中的元素，其弱散度由经典散度的 $L^2$ 类表示；对应 $Phi arrow.r (Phi, op("div") Phi)$ 是线性映射，并且是单射。特别地，若 $E$ 非平凡且 $Omega$ 非空，则存在 $u in H_0(op("div"); Omega)$ 同时满足 $u != 0$ 与 $op("div") u != 0$，从而该 Hilbert 空间不为零。]

#remark[周期检验函数的拉回][设 $Omega subset bb(R)^d$ 有界。环面上的光滑周期标量检验函数可以沿周期映射拉回为 $W^(1,2)(Omega)$ 中的检验函数；把 Green 泛函作用于这样的检验函数时，向量场分量与拉回后的周期梯度配对，从而把环面上的周期结构代入弱 Green 恒等式，为在有界区域上使用周期检验函数提供了具体的检验函数来源。]

== 贝塞尔函数的相位界、六次径向积分与 Cantor 阶梯函数

设 $0 < beta < 1$，并记 $t = frac(1 - beta, 2)$。对 $x in [0, 1]$，以 $rho_k (x) in lr(\{0, 1\})$ 表示 $x$ 的第 $k$ 个二进数字，在 $x = 1$ 处约定其全为 $1$；于是 $x = sum_(k >= 1) rho_k (x) 2^(-k)$，且在 $[0, 1)$ 上有移位关系 $rho_(k+1) (x) = rho_k (lr(\{ 2 x \}))$。当 $abs(t) < 1$ 时令 $C_t (x) = sum_(k >= 1) rho_k (x) t^k$，其前 $P$ 项部分和记作 $C_(P, t) (x)$。级数满足 $C_t (x) = rho_1 (x) t + t C_t (lr(\{ 2 x \}))$，并且当 $0 < t < 1/2$ 时 $C_t$ 在 $[0, 1]$ 上严格递增。

由 $[0, 1]$ 出发，反复施加两个相似压缩 $S_0 (x) = t x$ 与 $S_1 (x) = t x + frac(1 + beta, 2)$，得到预近似 $K_n (beta)$，并令 $Omega_beta = inter.big_(n >= 0) K_n (beta)$。二进制序列 $s$ 的编码为 $pi_beta (s) = sum_(n >= 0) frac(1 + beta, 2) s_n t^n$。阶梯函数 $f_beta$ 定义为满足 $pi_beta (s) <= x$ 的序列 $s$ 所对应二进值 $sum_(n >= 0) s_n 2^(-(n+1))$ 的上确界。

#theorem[$beta$-Cantor 阶梯与分形维数][
设 $0 < beta < 1$，$t = frac(1 - beta, 2)$。集合 $Omega_beta$ 的 Lebesgue 测度为零；函数 $f_beta$ 在每个余隙上取常数二进值，在编码点 $pi_beta (s)$ 处取 $sum_(n >= 0) s_n 2^(-(n+1))$，并且对每个 $y in [0, 1]$ 有
$ f_beta lr(( frac(1 - t, t) C_t (y) )) = y . $
此外 $f_beta$ 在 $bb(R)$ 上几乎处处可微且导数为零。两分支相似系满足开集条件，其极限集恰为 $Omega_beta$，且 $Omega_beta$ 的 Hausdorff 维数与上、下盒计数维数均等于
$ frac(log 2, log (frac(2, 1 - beta))) . $
]
#proof[编码映射与二进展开一一对应，阶梯函数在余隙上为常数，故逆恒等式由两级展开的逐项比较得到；维数公式则由相似系的开集条件给出。]

记 $J_n$ 为整数阶第一类 Bessel 函数。Liouville 变换 $u (r) = sqrt(r) J_n (r)$ 把 Bessel 方程化为正规形 $u''(r) = -(1 - frac(n^2 - 1/4, r^2)) u (r)$。以 $t_n (z) = (1 - frac(n^2 - 1/4, z^2))^(1/4)$ 为振幅尺度，并取二阶权
$ P_n (z) = 1 + frac((n^2 - 1/4)(6 z^2 - n^2 + 1/4), 4 (z^2 - n^2 + 1/4)^3) $
以及辅助变量 $w_n (z) = t_n (z)^(-1) (P_n (z) u (z) + u'(z))$，则在 $z > sqrt(n^2 - 1/4)$ 上有 $(t_n u)' = t_n^2 w_n$ 与 $w_n' = -t_n^2 P_n (t_n u)$。

#theorem[Sonin–Pólya 能量不等式与 WKB 界][
设 $n >= 1$，$r > 0$ 且 $n^2 - 1/4 < r^2$，$u (r) = sqrt(r) J_n (r)$。则
$ lr((1 - frac(n^2 - 1/4, r^2))) u (r)^2 + u'(r)^2 <= frac(2, pi) , quad frac(2, pi) <= u (r)^2 + frac(u'(r)^2, 1 - frac(n^2 - 1/4, r^2)) , $
并且 $(t_n (r) u (r))^2 + frac(w_n (r)^2, P_n (r)) <= frac(2, pi)$，从而
$ J_n (r)^2 <= frac(2, pi) (r^2 - n^2 + 1/4)^(-1/2) . $
特别地，对任意自然数阶 $m$ 及 $r > m$ 有 $J_m (r)^2 <= frac(2, pi) (r^2 - m^2)^(-1/2)$；零阶情形对一切 $r > 0$ 有 $J_0 (r)^2 <= frac(2, pi r)$。
]
#proof[对正规形应用 Sonin–Pólya 的单调能量论证；转折点以上将方程改写为关于 $t_n u$ 与 $w_n$ 的一阶方程组，其 Lyapunov 能量沿 $z$ 单调，由此得到 WKB 界及其变体。]

#theorem[转折点衰减、一致振幅界与 Weber–Schafheitlin 积分][
设 $n >= 1$。则 $J_n$ 在 $(0, n]$ 上为正，且当 $0 < r <= n$ 时
$ J_n (r) <= J_n (n) exp lr(( -frac(2, 3 sqrt(n)) (n - r)^(3/2) )) . $
若 $p, q > 0$ 且 $p^2 + q^2 = 1$，则 $J_n (p n) <= J_n (n) ((p/(1+q)) e^q)^n$。当 $n >= 20$ 时对一切实数 $r$ 有 $abs(J_n (r)) <= 0.85 n^(-1/3)$，并且
$ integral_0^infinity frac(J_n (r)^2, r) dif r = frac(1, 2 n) . $
]
#proof[转折点以下对数导数满足 Riccati 下界 $sqrt(n^2 - r^2) <= r J_n'(r) / J_n (r)$，积分即得指数衰减与 Carlini–Meissel 型界；过渡层用 Poisson 积分表示，大参数处的界由渐近式给出；末式由递推关系与分部积分得到。]

对实阶 $nu >= 0$，Olver 转折点相位在振荡区 $x >= nu$ 上由 $theta_nu (x) = integral_nu^x frac(sqrt(s^2 - nu^2), s) dif s$ 给出，在 $x < nu$ 时取零。它在 $bb(R)$ 上连续，在 $[nu, infinity)$ 上严格递增，满足 $theta_nu (nu) = 0$、$theta_nu'(x) = frac(sqrt(x^2 - nu^2), x)$（$nu < x$）与 $theta_nu (x) <= (x^2 - nu^2)^(3/2) / (3 nu^2)$（$0 < nu <= x$），且 $theta_nu (x) - (x - nu pi / 2) -> 0$（$x -> infinity$）。以 $j_(nu, k)$ 记 $J_nu$ 的第 $k$ 个正零点，以 $j'_(nu, k)$（$k >= 1$）记 $J_nu'$ 的第 $k$ 个正零点。

#theorem[零点与驻点的相位界及计数][
设 $nu >= 0$。对每个 $k >= 1$ 有
$ (k - 1/4) pi < theta_nu (j_(nu, k)) , quad theta_nu (j'_(nu, k)) < cases((k - 3/4) pi & "若" nu > 0, (k + 1/4) pi & "若" nu = 0) , $
且两处的差在 $k -> infinity$ 时均趋于零。又 $nu < j'_(nu, k)$；当 $nu >= 1$ 时 $sqrt(nu^2 + nu^(4/3)) < j_(nu, 1)$；当 $nu > 1/2$ 时 $pi < j_(nu, k+1) - j_(nu, k)$ 且 $j_(nu, k) < (k + nu/2 - 1/4) pi$，而 $j_(nu, k) - (k + nu/2 - 1/4) pi -> 0$。若 $x_k$、$y_k$ 分别由 $theta_nu (x_k) = (k - 1/4) pi$ 与 $theta_nu (y_k) = (k - 3/4) pi$ 唯一确定，则 $x_k < j_(nu, k)$、$j'_(nu, k) < y_k$，且两个差均趋于零；不超过 $x$ 的 $x_k$ 的个数为 $floor(theta_nu (x) / pi + 1/4)$，正零点个数不超过该数，而不超过 $x$ 的 $y_k$ 的个数为 $floor(theta_nu (x) / pi + 3/4)$，驻点个数不少于该数。
]
#proof[相位函数的严格单调性给出比较序列的存在唯一性；相位缺陷的单调性把零点与驻点分别夹在比较序列两侧，极限常数由大参数渐近确定。半整数阶处的反例说明常数 $1/4$ 不可改进。]

以 $j_(nu, 1)$ 为锚点的 Dirichlet–Liouville–Olver Prüfer 相位 $Phi_nu$ 满足 $Phi_nu (j_(nu, k)) = (k - 1) pi$，其与 $theta_nu$ 之差严格递增并趋于 $-3 pi / 4$；以 $j'_(nu, 1)$ 为锚点的 Neumann 相位 $Psi_nu$ 满足 $Psi_nu (j'_(nu, k)) = (k - 1) pi$，其与 $theta_nu$ 之差严格递减并趋于 $-pi / 4$。

最后考虑六次径向积分。对整数阶 $n_1, dots, n_6$ 与 $a, b, c$ 令
$ I (n_1, dots, n_6) = integral_0^infinity product_(i=1)^6 J_(n_i) (r) r dif r , quad I (a, b, c) = integral_0^infinity J_a (r)^2 J_b (r)^2 J_c (r)^2 r dif r . $

#theorem[六次径向积分的不等式与恒等式][
上述积分均收敛，对角型积分严格为正，且
$ abs(I (n_1, dots, n_6)) <= sqrt(I (n_1, n_2, n_3)) sqrt(I (n_4, n_5, n_6)) , quad I (a, b, c) <= root(3, I (a, a, a) I (b, b, b) I (c, c, c)) . $
此外 $I (0, 0, 0) = 5 I (1, 0, 0)$，且对任意整数 $n$ 有 $I (n, n, n - 1) = I (n, n, n + 1)$。
]
#proof[前两式分别由 Cauchy–Schwarz 与三路 Hölder 不等式给出；后两式由 Bessel 方程的分部积分得到。]

#theorem[六次径向积分的显式界][
当 $n >= 20$ 时 $I (n, n, n) <= 0.29 n^(-2/3)$；当 $n >= 1$ 时 $I (n, 0, 0) <= frac(2, pi^2 n)$；当 $n >= 20$ 时
$ I (n, n, 0) <= frac(4, pi^3 n) log (1 + 4 n^(2/3)) + frac(1, 3 n) ; $
当 $n >= 8$ 且 $2 m <= n$、$2 k <= n$ 时 $I (n, m, k) <= frac(0.45, n)$。
]
#proof[对角型界结合转折点以下的幂积分估计、过渡层界与 WKB 方程组上的六次多项式 Virial 恒等式；其余情形把大阶与被分离的低阶因子分别用 WKB 界与 Sonin–Pólya 界控制。]

== 指数积分、Ferrers 函数与指数 Takagi 函数

记 $gamma$ 为 Euler–Mascheroni 常数，并令
$ S(x) = sum_(n=0)^infinity frac((-1)^n x^(n+1), (n+1)(n+1)!) $。
这一整函数是全部指数积分的共同核心。

#definition[实指数积分][
对 $x > 0$，指数积分为 $ E_1(x) = integral_x^infinity frac(e^(-t), t) dif t $；
对 $x != 0$，Cauchy 主值指数积分为 $ "Ei"(x) = gamma + log abs(x) + S(x) $（在 $x = 0$ 处补定义为 $0$）；
主值对数积分为 $ "li"(x) = "Ei"(log x) $（$x > 0$，$x != 1$）；
互补指数积分为 $ "Ein"(x) = -S(-x) = integral_0^x frac(1 - e^(-t), t) dif t $。
]

对 $x > 0$ 有 $ E_1(x) = -gamma - log x + "Ein"(x) $，$ E_1'(x) = -frac(e^(-x), x) $，并且 $ 0 < E_1(x) <= frac(e^(-x), x) $；函数 $"Ei"$ 在 $x != 0$ 处的导数为 $frac(e^x, x)$，且 $"Ei"(-x) = -E_1(x)$。函数 $"li"$ 的导数为 $frac(1, log x)$，故它在 $(1, infinity)$ 上严格递增、在 $(0, 1)$ 上严格递减，并满足 $ frac("li"(x) log x, x) -> 1 $（$x -> infinity$）。Ramanujan 的加速级数给出
$ "li"(x) = gamma + log(log x) + sqrt(x) sum_(n=0)^infinity frac((-1)^n (log x)^(n+1), (n+1)! 2^n) sum_(k=0)^floor(n/2) frac(1, 2k+1) quad (x > 1) $，
同一级数也给出 $S$ 在全实轴上的表示。Euler–Gompertz 常数 $ delta = e E_1(1) = integral_0^infinity frac(e^(-t), 1+t) dif t $ 满足 $0 < delta < 1$。主值对数积分在 $(0, 1) union (1, infinity)$ 上有唯一零点，即 Ramanujan–Soldner 常数 $mu approx 1.4513$，并且对 $x > 1$ 有 $ "li"(x) = integral_mu^x frac(dif u, log u) $。DeTemple 的中点估计给出，对 $k >= 1$ 有
$ frac(1, 24(k+1)^2) < H_k - log lr((k + frac(1, 2))) - gamma < frac(1, 24 k^2) $，
从而 $0.577215 < gamma < 0.577216$。

在复平面上取主值对数。割平面 $bb(C) without (-infinity, 0]$ 上的指数积分 $ E_1(z) = -gamma - log z + S(z) $ 全纯，导数为 $-frac(e^(-z), z)$，沿割线上缘有 $ E_1(-x) = -"Ei"(x) - i pi $（$x > 0$），而在右半平面上它等于 $integral_1^infinity t^(-1) e^(-z t) dif t$。更一般地，对 $nu in bb(C)$ 与 $z != 0$ 令 $ E_nu(z) = z^(nu-1) Gamma(1-nu, z) $；对实参数 $a > 0$ 与任意复阶 $z$，令 $ E_z(a) = integral_1^infinity t^(-z) e^(-a t) dif t $，其定义积分绝对收敛，并在 $z = 1$ 时回到 $E_1(a)$。

#theorem[复阶指数积分的递推与 Kummer 表示][
对一切 $nu in bb(C)$ 与 $z != 0$ 有
$ z E_nu(z) + nu E_(nu+1)(z) = e^(-z) $；
对 $a > 0$，函数 $z mapsto E_z(a)$ 为整函数，满足 $ z E_(z+1)(a) + a E_z(a) = e^(-a) $ 与 Schwarz 反射 $overline(E_z(a)) = E_(bar(z))(a)$；若 $z$ 不是正整数，则
$ E_z(a) = Gamma(1-z) a^(z-1) - frac(e^(-a), 1-z) M(1, 2-z, a) $。
]

#proof[
递推关系由定义积分的分部积分得到；Kummer 表示则把 $integral_1^infinity$ 拆成 $integral_0^infinity$ 与 $integral_0^1$ 两段，前者由 Gamma 函数的 Laplace 表示给出 $Gamma(1-z) a^(z-1)$，后者经变量替换后识别为合流超几何函数 $M(1, 2-z, a)$。关于阶的全纯性与反射对称性由被积函数对 $z$ 的全纯性及积分号下求导得到。
]

当 $op("Re") z >= 0$ 时有 $ abs(E_z(a)) <= frac(e^(-a), a) $，在竖直线 $z = sigma + i tau$ 上还有 $E_z(a) = O((1 + abs(tau))^(-1))$。不完全 Gamma 函数 $Gamma(a, x) = integral_x^infinity t^(a-1) e^(-t) dif t$ 关于形状参数可微，并且
$ frac(partial, partial a) Gamma(a, x)|_(a=s) - log x Gamma(s, x) = integral_x^infinity log frac(t, x) t^(s-1) e^(-t) dif t >= 0 $。
当 $s = j >= 1$ 为整数时，此余项恰为 $ G_j(x) - Gamma(j)(log x + gamma - H_(j-1)) $，其中 $ G_j(x) = sum_(i=0)^infinity frac((-1)^i x^(j+i), i! (j+i)^2) $；在 $0 <= x <= 1$ 上，截断 $n$ 项后的余项绝对值不超过 $frac(x^(j+n), n! (j+n)^2)$，而当 $x -> infinity$ 时该余项为 $O(x^(j-1) e^(-x))$。特别地，$ frac(partial, partial a) Gamma(a, x)|_(a=1) - log x Gamma(1, x) = E_1(x) $。这些函数同时给出 Laplace 变换的闭式，例如
$ integral_0^infinity frac(e^(-mu x), x + beta) dif x = e^(beta mu) E_1(beta mu) $，
$ integral_0^infinity log(a + b x) e^(-mu x) dif x = frac(log a + e^(a mu / b) E_1(a mu / b), mu) $
（$mu, beta, a, b > 0$）。

设割平面为 $bb(C) without [1, infinity)$。正则化 Gauss 超几何函数在单位圆盘内由幂级数定义，并唯一地解析延拓到整个割平面，记作 $F_("cut")$。当 $op("Re") b > 0$ 且 $op("Re")(c-b) > 0$ 时，延拓由 Euler 的 Beta 积分表示给出：
$ F_("cut")(a, b; c; z) = frac(1, Gamma(b) Gamma(c-b)) integral_0^1 t^(b-1) (1-t)^(c-b-1) (1 - t z)^(-a) dif t $。
它满足 Gauss 方程
$ z(1-z) f''(z) + (c - (a+b+1) z) f'(z) - a b f(z) = 0 $
以及导数递推 $ f'(z) = a b F_("cut")(a+1, b+1; c+1; z) $。在单位圆上，若 $abs(w) = 1$、$w != 1$ 且 $op("Re")(c-a-b) > -1$，其部分和收敛到 $F_("cut")(a, b; c; w)$；这一条件是精确的，在 $a = b = c = 1$、$w = -1$ 处部分和发散。

#definition[Ferrers 函数][
在双割平面 $bb(C) without ((-infinity, -1] union [1, infinity))$ 上，第一类 Ferrers 函数定义为
$ "P"_(nu)^(mu)(x) = lr((frac(1+x, 1-x)))^(mu/2) F_("cut")(nu+1, -nu; 1-mu; frac(1-x, 2)) $。
]

它关于 $x$ 解析，关于次数 $nu$ 为整函数，并满足连带 Legendre 方程
$ (1-x^2) frac(d^2, dif x^2) "P"_(nu)^(mu)(x) - 2x frac(d, dif x) "P"_(nu)^(mu)(x) + lr((nu(nu+1) - frac(mu^2, 1-x^2))) "P"_(nu)^(mu)(x) = 0 $；
在 $x = 0$ 处有 $ "P"_(nu)^(mu)(0) = frac(sqrt(pi) 2^mu, Gamma(frac(1-nu-mu, 2)) Gamma(frac(2+nu-mu, 2))) $，而 $mu = 0$ 时它退化为 Legendre 函数。Gauss 的第二求和定理给出 $ F_("cut")(a, 1-a; c; 1/2) = frac(sqrt(pi) 2^(1-c), Gamma(frac(c+a, 2)) Gamma(frac(c+1-a, 2))) $，Kummer 在 $z = -1$ 处的求和公式则把 $F_("cut")(a, b; 1+a-b; -1)$ 表示为三个 Gamma 值之商（$1 + a/2$ 不是非正整数时）。

最后设 $d_bb(Z)(x)$ 为 $x$ 到最近整数的距离。对 $abs(r) < 1$，
$ Psi_r(x) = sum_(n=0)^infinity r^n d_bb(Z)(2^n x) $
在 $bb(R)$ 上一致收敛，所得函数连续、以 $1$ 为周期且关于 $1/2$ 对称，满足自相似方程 $ Psi_r(x) = d_bb(Z)(x) + r Psi_r(2x) $，并且是该方程的唯一有界解。尾项有几何估计 $ abs(Psi_r(x) - sum_(n<N) r^n d_bb(Z)(2^n x)) <= frac(abs(r)^N, 2(1-abs(r))) $，在二进点处级数实际上是有限的；此外 $ integral_0^1 Psi_r(t) dif t = frac(1, 4(1-r)) $，而 $r = 1/4$ 时它在 $[0, 1]$ 上等于抛物线 $2x(1-x)$。取参数 $r = 2^(-q)$ 即得经典 Takagi 函数 $T_q$（相差因子 $2$），$r = 1/2$ 时为经典 Takagi 曲线。其正则性随参数分为两个区域：$abs(r) < 1/2$ 时 $Psi_r$ 全局 Lipschitz，Lipschitz 常数为 $(1 - 2abs(r))^(-1)$，图像映射为双 Lipschitz；$1/2 < r < 1$ 时它是 $alpha$-Hölder 连续的，其中 $alpha = -frac(log r, log 2)$。

#theorem[指数 Takagi 图像的盒维数][
设 $0 <= r < 1$，$G_r$ 为 $Psi_r$ 在 $[0, 1]$ 上的图像。则 $G_r$ 的上、下盒计数维数相等，且
$ dim_B G_r = cases(1 & "若" 0 <= r <= 1/2, 2 + frac(log r, log 2) & "若" 1/2 < r < 1) $。
又 $1 <= dim_H G_r <= dim_B G_r$，故 $0 <= r <= 1/2$ 时 $dim_H G_r = 1$。
]

#proof[
把 $Psi_r$ 的增量分解为前 $m$ 项的线性增量与尾项的振荡：前 $m$ 项的斜率由 $sum_(n<m) (2 abs(r))^n$ 控制，尾项由几何级数控制为 $abs(r)^m/(1-abs(r))$。当 $abs(r) < 1/2$ 时令 $m -> infinity$ 得全局 Lipschitz 性，图像的盒维数为 $1$；当 $1/2 < r < 1$ 时，尺度 $2^(-m)$ 上所需方格数与 $2^m (2r)^m$ 同阶，给出维数 $2 + log r / log 2$。临界情形 $r = 1/2$ 由二进中点处的二阶差分恒等式 $r^(m-1)/2$ 直接计数，仍得维数 $1$。
]

== Fox $H$ 函数与 Fourier--Bessel 模态

Mellin--Barnes 积分把 Gamma 商、广义幂级数与 Sturm--Liouville 谱问题统一在同一表示之下。设 $p,q,m,l$ 为自然数，$a_i,b_j in bb(C)$，$alpha_i,beta_j>0$。

#definition[Fox $H$ 函数][Mellin--Barnes 核为
$ Theta(s) = frac(product_(j<m) Gamma(b_j - beta_j s) product_(i<l) Gamma(1 - a_i + alpha_i s), product_(j>=m) Gamma(1 - b_j + beta_j s) product_(i>=l) Gamma(a_i - alpha_i s)) . $
使 $Gamma(1-a_i+alpha_i s)$（$i<l$）的极点与 $Gamma(b_j-beta_j s)$（$j<m$）的极点分开的实数 $c$ 构成开区间 $cal(I)$。对 $c in cal(I)$ 与 $z != 0$，
$ H_(p,q)^(m,l)[z] = frac(1, 2 pi) integral_(-infinity)^(infinity) Theta(c + i t) z^(c + i t) dif t $
称为 Fox $H$ 函数；$alpha_i=beta_j=1$ 时即 Meijer $G$ 函数。角衰减指标 $omega = sum_(i<l) alpha_i - sum_(i>=l) alpha_i + sum_(j<m) beta_j - sum_(j>=m) beta_j$ 决定其扇形定义域。]

核 $Theta$ 在带 $lr(\{ s | op("Re") s in cal(I) \})$ 上全纯；当 $abs(op("arg") z) < pi omega / 2$ 时，在 $cal(I)$ 的任一紧子区间上被积函数及其任意阶 $t$-矩都有竖直方向上一致的指数衰减。紧带内的一致 Stirling 估计给出绝对收敛，Cauchy 定理遂允许在 $cal(I)$ 内水平移动轮廓；取 $cal(I)$ 的一个构造性中点即得不依赖任何选取的函数。

#theorem[轮廓无关性与变换律][设 $cal(I)$ 非空且 $omega>0$。轮廓积分与 $c in cal(I)$ 的选取无关，且在 $z>0$ 上有倒数对偶
$ H_(p,q)^(m,l)[z | (a_i,alpha_i),(b_j,beta_j)] = H_(q,p)^(l,m)[z^(-1) | (1-b_j,beta_j),(1-a_i,alpha_i)] . $
以 $k>0$ 伸缩全部权重并把 $z$ 换成 $z^k$，函数值相差因子 $k$；乘以 $z^sigma$ 等价于把参数平移为 $(a_i + sigma alpha_i, alpha_i)$ 与 $(b_j + sigma beta_j, beta_j)$。在上排右端添 $(1,r)$、在下排分子块添 $(j/r,1)_(1<=j<=r)$，可作 Gauss 乘法阶数约化，此时极分隔带变为 $cal(I) inter (-infinity, 1/r)$。基本闭式为 $H_(0,1)^(1,0)[z | -;(b_0,1)] = z^(b_0) e^(-z)$，特别地 $G_(0,1)^(1,0)(x | 0) = e^(-x)$，而对 $0<c<a$ 有 $gamma(a,x) = G_(1,2)^(1,1)(x | 1; a, 0)$；若轮廓越过 $s=0$ 处的极点落到 $c<0$，积分给出上不完全 Gamma 函数的相反数。参数成共轭对时，函数在正半轴上取实值。]

这些化归的来源是 Gauss 乘法公式
$ product_(j=0)^(r-1) Gamma(z + j/r)^(-1) = (2 pi)^(-(r-1)/2) r^(r z - 1/2) Gamma(r z)^(-1) . $
在微分算子一侧，Euler 算子 $theta = z dif/(dif z)$ 的多项式算子按下降阶乘基 $tilde(P)(X) = sum_(k=0)^n a_k product_(j<k)(X-j)$ 展开时，等于 $sum_(k=0)^n a_k z^k dif^k f/(dif z^k)$；若 $tilde(P)$ 分解为 $a_"top" product_(i<n)(X-s_i)$，则该算子正是移位 Euler 算子链的复合。左侧 Riemann--Liouville 分数阶积分与导数在正伸缩 $c$ 下分别按 $c^(-beta)$ 与 $c^alpha$ 缩放。

#definition[Fox--Wright 级数][对参数对 $(a_i,alpha_i)$、$(b_j,beta_j)$，
$ {}_p Psi_q[(a_i,alpha_i);(b_j,beta_j) | z] = sum_(n=0)^(infinity) frac(product_i Gamma(a_i + alpha_i n), product_j Gamma(b_j + beta_j n)) frac(z^n, n!) . $
记收敛指标 $Delta = sum_j beta_j - sum_i alpha_i$，临界半径 $rho = product_i abs(alpha_i)^(-alpha_i) product_j abs(beta_j)^(beta_j)$。]

#theorem[收敛性与算子移位][若 $alpha_i,beta_j>0$，则 $Delta>-1$ 时 Fox--Wright 级数在 $bb(C)$ 上处处绝对收敛并给出整函数，实参数情形在 $bb(R)$ 上实解析且可逐项求导；$Delta=-1$ 时级数在 $abs(z)<rho$ 内绝对收敛并全纯，阈值 $Delta>=-1$ 是精确的。经典约化为 ${}_1 Psi_1[(1,1);(beta,alpha) | z] = E_(alpha,beta)(z)$ 与 ${}_0 Psi_1[-;(beta,alpha) | z] = W_(alpha,beta)(z)$。另一方面，若 $c != 0$ 且 $abs(op("arg") c) < pi omega / 2$，则 $z mapsto H_(p+1,q)^(m,0)[c z^(-alpha_p)]$ 在 $(0,infinity)$ 上光滑并可在轮廓积分号下逐阶求导，Euler 算子只把某个分子参数减少相应权重；取 $a_p=1$ 时，Riemann--Liouville 分数阶积分与任意阶导数同样只作参数移位。Fox--Wright 级数有平行结论：$t^w {}_p Psi_q[c t^sigma]$ 光滑，Euler 算子把参数移为 $(a_i+alpha_i,alpha_i)$、$(b_j+beta_j,beta_j)$，而 $t^(b_0-1) {}_(p+1) Psi_(q+1)[c t^(beta_0)]$ 的分数阶导数仍是同型级数。]
#proof[求导只把被积函数乘以 $s$ 的幂或 $z$ 的幂，而 $z^(-alpha_p s)$ 的伸缩吸收这些因子；分数阶算子在 Mellin 变换下化为 Gamma 因子，故亦只改变参数。]

广义不完全 Gamma 函数 $Gamma(a,x;phi) = frac(e^x, Gamma(phi)) integral_x^infinity t^(a+phi-2) e^(-t) dif t$（$x>0$）在 $phi=1$ 时回到 $e^x integral_x^infinity t^(a-1) e^(-t) dif t$。在 Gamma 商核上附加指数截断因子可得两类广义不完全 Fox $H$ 函数，其竖直轮廓积分分别给出 $integral_A^B e^(-lambda_1/z - lambda_2 z) dif z$ 的 Mellin--Barnes 表示，以及独立移位指数随机变量乘积的分布函数。

设 $nu>=0$，$J_nu$ 为第一类 Bessel 函数。Lommel 恒等式给出
$ (a^2-b^2) integral_0^R r J_nu(a r) J_nu(b r) dif r = R (a J_(nu+1)(a R) J_nu(b R) - b J_nu(a R) J_(nu+1)(b R)) , $
以及对角情形 $integral_0^a x J_nu(x)^2 dif x = frac(1,2)(a^2 (frac(dif, dif a) J_nu(a))^2 + (a^2-nu^2) J_nu(a)^2)$。

#definition[Fourier--Bessel 与 Dini--Bessel 模态][记 $j_(nu,k+1)$ 为 $J_nu$ 的第 $k+1$ 个正零点，$mu_(nu,k)$ 为其导数零点的第 $k$ 个非负者（$nu=0,k=0$ 时取 $mu_(0,0)=0$，对应常数模态）。归一化模态及其包络为
$ phi_(nu,k)(r) = frac(J_nu(j_(nu,k+1) r), sqrt(frac(1,2) J_(nu+1)(j_(nu,k+1))^2)), quad psi_(nu,k)(r) = sqrt(r) phi_(nu,k)(r), $
Dini--Bessel 模态以 $mu_(nu,k)$ 代替 $j_(nu,k+1)$ 并配以相应的范数常数。]

#theorem[模态展开][对每个实阶 $nu>=0$，$lr(\{ phi_(nu,k) \})_(k in bb(N))$ 是 $L^2((0,1), r dif r)$ 的 Hilbert 基，$lr(\{ psi_(nu,k) \})_(k in bb(N))$ 是 $L^2((0,1), dif r)$ 的 Hilbert 基，实标量与复标量皆然，并成立相应的 Parseval 恒等式；Dini--Bessel 族同样如此，但 $nu=0$ 时的常数模态不可缺少，略去它则正交补非零。半整数阶 $nu=1/2$ 给出正弦基 $psi_(1/2,k)(r) = sqrt(2) sin((k+1) pi r)$。]
#proof[完备性来自 Green 算子。核 $K_(nu,gamma)(r,s)$（$gamma=0$ 为 Dirichlet 情形，$gamma=nu^(-1)$ 为 Neumann 情形）在 $[0,1]^2$ 上连续且对称，诱导 $L^2((0,1), dif r)$ 上单射的紧自伴算子。由 $r=0$ 处的一阶奇异 Wronskian 恒等式与反向唯一性，其每个非零特征向量恰为 $c sqrt(r) J_nu(a r)$ 且特征值为正；结合正交性与紧自伴算子的谱定理即得张成性。]

作为 Rayleigh 商展开的推论，有 $sum_(k=0)^infinity frac(1, j_(nu,k+1)^2) = frac(1, 4 (nu+1))$；当 $nu>0$ 时，以 $j_(nu,k)^prime$ 记导数零点，则 $sum_(k=0)^infinity frac(1, (j_(nu,k)^prime)^2 ((j_(nu,k)^prime)^2 - nu^2)) = frac(1, 4 nu^2 (nu+1))$，取 $nu=1/2$ 得 Basel 和的缩放形式 $sum_(k=0)^infinity frac(1, ((k+1) pi)^2) = frac(1,6)$。

== Hermite 函数与 Hankel 函数的渐近分析

本节汇集两类经典特殊函数的精确公式与渐近结果。记 $H_n$ 为物理学家 Hermite 多项式，$J_n$、$Y_n$ 为整数阶 Bessel 函数与 Weber–Bessel 函数，$H_n^{(1)} = J_n + i Y_n$、$H_n^{(2)} = J_n - i Y_n$ 为柱 Hankel 函数，$K_nu$ 为 Macdonald 函数。

#definition[规范 Hermite 函数][
对 $n in bb(N)$ 与 $x in bb(R)$，令 $ h_n (x) = frac(H_n (x) e^(-x^2/2), sqrt(2^n n! sqrt(pi))) $。由 Rodrigues 恒等式 $H_n (x) = (-1)^n e^(x^2) frac(d^n, upright(d) x^n) e^(-x^2)$ 可得 $h_n$ 的 $n$ 阶导数表示。
]

#theorem[原点值与 Wallis 界][
奇数阶 Hermite 函数在原点消失，偶数阶有闭式
$ h_(2r)(0) = (-1)^r pi^(-1/4) sqrt(frac(binom(2r, r), 4^r)) $。
对 $r >= 1$ 成立
$ pi^(-1/2) (r + 1/2)^(-1/4) <= abs(h_(2r)(0)) <= pi^(-1/2) r^(-1/4) $，
而对一切 $r$ 有 $abs(h_(2r)(0)) <= pi^(-1/4) (2r+1)^(-1/4)$；$r = 1$ 时两侧均为严格不等式。
]
#proof[由 Rodrigues 公式在原点求值，并利用中心二项式系数与 Gamma 函数的倍乘公式；界由相邻阶 Gamma 函数比值的 Wallis 不等式得到。]

高斯矩可以精确求出：对 $alpha > -1$，函数 $abs(x)^alpha e^(-x^2/2) h_n (x)$ 可积，奇数阶的矩为零，偶数阶的矩由 Gamma 函数与升阶 Pochhammer 符号给出闭式。特别地，对任意 $d in bb(C)$ 与 $k in bb(N)$，
$ integral_(-infinity)^infinity e^(-x^2/2 + d x) h_k (x) dif x = frac(pi^(1/4) e^(d^2/4), sqrt(k!)) (frac(d, sqrt(2)))^k $。

#theorem[Muckenhoupt 转折点包络][
存在绝对常数 $C > 0$，使对一切 $k$ 与 $x$ 有
$ abs(h_k (x)) <= C ((2k+1)^(1/3) + abs(x^2 - (2k+1)))^(-1/4) $。
特别地 $abs(h_k (x)) <= C (k+1)^(-1/12)$；反之存在 $c > 0$，使每个 $k$ 都有一点满足 $abs(h_k (x)) >= c (k+1)^(-1/12)$，故上确界范数的阶 $k^(-1/12)$ 是精确的。
]
#proof[在转折点 $sqrt(2k+1)$ 附近使用 Airy 型渐近，在其外部使用 Sonin–Pólya 型单调性论证，两区域拼接给出一致包络；对 $x$ 取最大值得到上界，下界由转折点处的 Airy 渐近给出。]

#theorem[Airy 软边极限与体内渐近][
设 $tilde(h)_N$ 为以第 $N$ 阶转折点为原点、按 Airy 尺度重标度的 Hermite 函数，则在任意紧区间上 $tilde(h)_N$ 一致收敛到 Airy 函数 $"Ai"$。相应地，存在 $u_0 in (0, 1)$ 与 $c > 0$，使对充分大的 $k$ 及 $u in [-u_0, u_0]$ 有 $abs(h_k (x_k (u))) >= c k^(-1/12)$。另一方面，对任意 $B > 0$ 存在 $C > 0$，使当 $abs(x) <= B slash sqrt(k)$ 时
$ abs(h_k (x) - sqrt(frac(2, pi)) (2k)^(-1/4) cos(sqrt(2k) x - k pi slash 2)) <= C k^(-5/4) $。
]
#proof[软边极限由相移轮廓积分表示与 Airy 函数的轮廓积分表示比较得到，紧区间上的一致性来自被积函数的一致指数衰减；体内渐近由局部振荡积分展开得到。]

转折点 $2k+1$ 构成奇数网格：给定 $x$ 与 $m$，满足 $abs(x^2 - (2k+1)) < m$ 的指标至多 $m$ 个。由此对 $A > 0$、$q >= 0$ 有重排不等式 $sum_(k in S) (A + abs(x^2 - (2k+1)))^(-q) <= sum_(j < abs(S)) (A + j)^(-q)$，这正是包络求和时所需的稀疏性。

在 Hankel 一侧，实轴上的一般复阶函数与整数阶函数相一致；$H_0^{(1)}$ 在原点处对数发散，而 $r Y_0'(r) -> 2 slash pi$、$r (H_0^{(1)})'(r) -> 2 i slash pi$。

#theorem[Hankel 大自变量渐近][
对每个整数 $n$ 存在常数 $C > 0$，使当 $x >= 1$ 时
$ abs(Y_n (x) - sqrt(frac(2, pi x)) sin(x - n pi slash 2 - pi slash 4)) <= C x^(-3 slash 2) $，
$ norm(H_n^{(1)} (x) - sqrt(frac(2, pi x)) e^(i (x - n pi slash 2 - pi slash 4))) <= C x^(-3 slash 2) $。
]
#proof[由 Watson 振幅表示及其递推式逐阶展开，余项由振幅的 $x^(-1)$ 阶导数界控制。]

作为直接推论有 Sonin–Pólya 型衰减 $abs(Y_n (x)) <= C x^(-1/2)$ 与 $norm(H_n^{(1)} (x)) <= C x^(-1/2)$；对 $v(x) = sqrt(x) Y_0 (x)$ 还有精确的能量极限 $v(x)^2 + v'(x)^2 -> 2 slash pi$。此外 $abs(J_0 (x)) < 1$ 对一切非零 $x$ 成立。

#definition[出射 Helmholtz 基本解][
令 $ Phi_1 (x) = frac(i, 2) e^(i abs(x)) $，$ Phi_2 (x) = frac(i, 4) H_0^{(1)} (norm(x)) $，更一般地对 $k > 0$ 与 $xi in bb(R)^2$ 令 $ Phi_(k, xi) (x) = frac(i, 4) H_0^{(1)} (k norm(x - xi)) $。
]

#theorem[基本解方程][
在缓增分布意义下 $ (-Delta - 1) Phi_1 = delta_0 $、$ (-Delta - 1) Phi_2 = delta_0 $，且对 $k > 0$ 有 $ (-Delta - k^2) Phi_(k, xi) = delta_xi $。
]
#proof[一维情形由 $Phi_1$ 在原点处的导数跳跃直接得到；二维情形结合 $H_0^{(1)}$ 的小自变量对数奇性与分部积分，大自变量衰减保证积分收敛。]

沿负虚轴有 $K_0 (-i x) = frac(i pi, 2) H_0^{(1)} (x)$，故当 $x != xi$ 时 $Phi_(k, xi) (x) = frac(1, 2 pi) K_0 (-i k norm(x - xi))$，其中 $K_0$ 取割线平面上的解析延拓；右半平面上则有 $K_nu (z) = frac(pi i, 2) e^(i pi nu slash 2) H_nu^{(1)} (i z)$。两个相关的积分表示为
$ Y_0 (x) = -frac(2, pi) lim_(M -> infinity) integral_1^M frac(cos(x t), sqrt(t^2 - 1)) dif t $，
$ integral_0^infinity frac(s J_0 (s r), s^2 + kappa^2) dif s = K_0 (kappa r) $（$kappa, r > 0$）。

#proposition[Weyl 切片公式与卷积势][
令 $gamma(k_0, xi) = sqrt(k_0^2 - (2 pi xi)^2)$。若 $psi$ 的支集严格位于传播带 $abs(2 pi xi) < k_0$ 内且 $y != 0$，则
$ integral_x frac(i, 4) H_0^{(1)} (k_0 sqrt(x^2 + y^2)) hat(psi) (x) dif x = integral_xi psi (xi) frac(i e^(i gamma(k_0, xi) abs(y)), 2 gamma(k_0, xi)) dif xi $。
若 $h$ 为平面上的 Schwartz 函数，则卷积势 $V = h * Phi_2$ 处处二阶连续可微，满足 $(Delta + 1) V = -h$ 以及出射 Sommerfeld 条件 $sqrt(norm(x)) norm(partial_r V - i V) -> 0$。
]
#proof[切片公式对 $x$ 作一维 Fourier 变换并用一维基本解的因子分解得到；卷积势的方程由基本解方程与微分同卷积交换得到，Sommerfeld 条件由径向导数的渐近余项控制。]

#remark[振荡尾积分][
由径向恒等式 $frac(d, upright(d) r)(r J_1 (a r)) = a r J_0 (a r)$ 作分部积分，二维 Helmholtz 尾积分 $integral_2^infinity frac(r J_0 (a r), r^2 - 1) dif r$ 关于 $a > 0$ 一致为 $O(a^(-1/2))$；对数尾积分满足一致界 $abs(integral_2^infinity frac(J_0 (a r), r (op("log") r)^3) dif r) <= frac(1, 2 (op("log") 2)^2)$ 与 $abs(integral_2^infinity frac(sin(a r), r (op("log") r)^2) dif r) <= frac(1, op("log") 2)$。此外，若 $g$ 在 $[0, infinity)$ 上一阶连续可微、$g$ 与 $g'$ 可积且在无穷远处趋于零，则 $frac(N, op("log") N) integral_0^infinity g(r) J_1 (N r) dif r -> 0$。
]

== 坐标切片提升、傅里叶乘子与半空间算子

设 $d >= 1$。把 $bb(R)^d$ 的第 $j$ 个坐标与其余坐标分开，得到保测的线性同胚 $bb(R)^d tilde.eq bb(R) times bb(R)^(d-1)$。借助这一分解与 Fubini 定理，一维的结论可以沿任意坐标切片搬到 $bb(R)^d$ 上。特别地，一维的半直线族与齐次 Littlewood–Paley 估计给出任意有限个坐标半直线族的 $ell^2$ 值 $L^p(bb(R)^d; F)$ 界，其常数与坐标的选取无关；对 $m in L^infinity(bb(R); bb(C))$，提升符号 $tilde(m)_j (xi) = m(xi_j)$ 仍属于 $L^infinity(bb(R)^d; bb(C))$。

#theorem[张量积的傅里叶分解与切片乘子][设 $E$、$F$ 为有限维实内积空间。在 $E times F$ 上，$L^p$ 范数对张量积 $f_1 times.o f_2$ 是乘性的（$1 <= p < infinity$），并且在 $L^2$ 中有 $cal(F)(f_1 times.o f_2) = cal(F) f_1 times.o cal(F) f_2$。若 $m in L^infinity(F; bb(C))$，则提升符号 $tilde(m)(xi_1, xi_2) = m(xi_2)$ 给出 $L^2(E times F)$ 上的有界乘子，它在初等张量上逐因子作用；当 $1 <= p < infinity$ 且相应的 $L^p(F)$ 乘子估计成立时，它延拓为 $L^p(E times F)$ 上的有界算子。]

取 $F = bb(R)^2$，即得上半空间 $H = bb(R) times bb(R)^2$ 上的切向二维 Hessian 乘子 $xi = (xi_0, xi') |-> m_(v,w)(xi')$，它在 $1 < p < infinity$ 时是 $L^p(H)$ 上的有界算子。分数次积分一侧由一维高斯次级核逐坐标迭代得到：设 $beta in (0, 1)$，坐标乘积 Riesz 位势为
$ (I_beta^(times.o d) f)(x) = integral_(bb(R)^d) product_(j=0)^(d-1) abs(x_j - y_j)^(beta - 1) f(y) dif y ，$
其常数由一维估计中的 $c_beta = frac(pi^(-(1 - beta) / 2) Gamma((1 - beta) / 2), pi^(-beta / 2) Gamma(beta / 2))$ 给出。

#definition[空间微分算子与弱导数][对 $u : bb(R)^3 -> bb(C)^3$，记弱空间梯度为 $D u = (partial_(x_k) u_j)_(j, k)$，弱 Hessian 为 $D^2 u$；散度为 $op("div") u = sum_(k=0)^2 partial_(x_k) u_k$，向量 Laplace 算子为 $Delta u = (sum_(k=0)^2 partial_(x_k)^2 u_j)_j$。对 $w in bb(R)^3$，方向对流定义为 $((w dot nabla) u)_j = sum_(k=0)^2 w_k partial_(x_k) u_j$，旋转漂移定义为 $(T^("rot") u)(x) = e_1 times u(x) - ((e_1 times x) dot nabla) u(x)$。]

光滑紧支向量场的古典梯度与 Hessian 就是它的弱导数，并属于任意 $L^q$；紧支试验函数的空间偏导数在区域上的积分为零，而复值弱导数对实值试验函数满足分部积分恒等式。对 $chi in C_c^infinity(bb(R)^3; bb(R))$，旋度型隆起场 $nabla times (chi e_1) = (0, partial_3 chi, - partial_2 chi)$ 是光滑紧支的无散场。相应地定义一阶 Sobolev 范数 $norm(v)_(1,q;U) = norm(v)_(L^q(U)) + norm(D v)_(L^q(U))$，负阶范数 $norm(v)_(-1,q;U)$ 取共轭指数下的对偶半范数，并记零积分相容条件 $integral_U h dif x = 0$。

#definition[旋转 Oseen 预解空间][设 $Omega subset bb(R)^3$ 为开集。零 Dirichlet 迹是指 $v$ 在每个局部截断域上可由紧支光滑函数在 $W^(1,q)_("loc")(overline(Omega))$ 中逼近。对 $q in (1, 2)$ 与 $lambda, omega > 0$，齐次旋转 Oseen 预解速度空间由具有弱梯度与弱 Hessian、满足局部截断域上的漂移与频率估计、并具有零 Dirichlet 迹的向量场组成；压力空间（$q in (1, 3)$）由弱可微的 $p$ 组成，其范数为 $norm(nabla p)_(L^q(Omega)) + norm(p)_(L^(3q / (3 - q))(Omega))$。]

#theorem[分布解与通量消失][光滑紧支无散向量场与光滑紧支压力是相应旋转 Oseen 预解方程组的分布解；齐次 Dirichlet 的 Stokes 预解方程组同样在分布意义下理解。又若 $1 < q < infinity$，$v$ 具有零 Dirichlet 迹且 $op("div")(D v) = 0$ 几乎处处，则对每个 $phi in C_c^infinity(B(0, R); bb(R))$ 有
$ integral_(Omega_R) sum_(k=0)^2 v_k partial_k phi dif x = 0 ，$
即通量消失。]

这些条件的非退化性由反例保证：常向量场 $e_0$ 在单位球外不属于预解速度空间，零解也不是 $g equiv e_0$ 时方程组的分布解。证明的关键在于 $op("Re") chevron.l e_1 times v, v chevron.r = 0$ 的斜对称性，以及由 Hermite 型 Cauchy–Schwarz、Hölder 与 Young 不等式得到的局部能量估计；负阶范数的对偶配对有上界，并给出嵌入 $L^q(U)^3 arrow.r.hook W^(-1,q)(U)^3$。

在有界开集 $D subset bb(R)^3$ 上，零 Dirichlet 迹等价于 $C_c^infinity(D; bb(C)^3)$ 中的序列在 $H^1(D)$ 中逼近 $(v, D v)$，而后者恰好给出弱空间梯度；光滑径向截断函数的存在使这一逼近与区域无关地成立。

#theorem[一致的 Sobolev 嵌入与 Poincaré 不等式][存在与有界开集 $D subset bb(R)^3$ 无关的常数 $C > 0$，使每个零 Dirichlet 迹向量场 $(w, D w) in H_0^1(D; bb(C)^3)$ 满足 $norm(w)_(L^6(D)) <= C norm(D w)_(L^2(D))$；同一常数给出 $L^2(D)$ 中的 Poincaré 型估计。]

#proposition[半空间切片卷积的有界性][设 $E$ 为有限维实内积空间，$alpha > 0$。若对每个 $t > 0$ 有 $norm(K(t, dot.op))_(L^1(E)) <= C$，则算子
$ (T u)(y) = integral_E K(alpha y_1, z') u(alpha y_1, y' - z') dif z' quad (y_1 > 0) $
在 $L^p(bb(R) times E)$ 上有界（$1 <= p < infinity$）。]

二维 Poisson 核 $P_t(y') = (2 pi)^(-1) t (t^2 + norm(y')^2)^(-3 / 2)$ 可写成热核的积分表示，其切向傅里叶变换为 $cal(F)_2 P_t (xi') = e^(-2 pi t norm(xi'))$；它的三个一阶导数核的 $L^1$ 范数具有尺度不变性，于是上述命题给出半高度 Poisson 导数算子的 $L^p$ 有界性。切向傅里叶变换是 $L^2(H)$ 上的酉算子，并把三维傅里叶变换分解为法向一维与切向二维两部分；法向一侧用到 $e^(-a abs(t))$、$op("sgn")(t) e^(-a abs(t))$、$abs(t) e^(-a abs(t))$ 与 $t e^(-a abs(t))$ 的精确傅里叶变换。把这些估计拼合起来，即得 $1 < p < infinity$ 时上半空间 Stokes 方程的 $L^p(H)$ 有界解算子。

== 无界自伴算子的谱、函数演算与自伴扩张

设 $H$ 为复希尔伯特空间。$H$ 上的线性算子 $T$ 由定义域 $cal(D)(T)$ 及其上的作用给出，伴随记为 $T^dagger$，谱记为 $sigma(T)$。

#definition[点谱、连续谱与 Weyl 谱][设 $T$ 为 $H$ 上的线性算子。复数 $z$ 属于点谱 $sigma_p(T)$，若存在非零的 $x in cal(D)(T)$ 使 $T x = z x$；属于连续谱 $sigma_c(T)$，若 $z in sigma(T)$、$z in.not sigma_p(T)$ 且 $z I - T$ 的值域在 $H$ 中稠密；属于 Weyl 谱 $sigma_W(T)$，若存在标准正交序列 $(u_n) subset cal(D)(T)$ 使 $norm(T u_n - z u_n) -> 0$。三者在实轴上的截口称为实点谱、实连续谱与实 Weyl 谱。]

三者都含于 $sigma(T)$。对称算子的不同实特征值对应的特征向量两两正交，可分空间上其实点谱至多可数；自伴时 $sigma_c(T) = sigma(T) without sigma_p(T)$，有下界 $c$ 时实谱点都不小于 $c$。$ell^2(bb(N), bb(C))$ 上的对角算子 $x_n mapsto (n+1)^(-1) x_n$ 说明三者互不相同：$1$ 是孤立单特征值而不在 Weyl 谱中，$0$ 属于 Weyl 谱。

#theorem[实 Weyl 谱中的区间][设 $T$ 为可分希尔伯特空间上的自伴算子，$a < b$，且开区间 $(a, b)$ 含于实 Weyl 谱。则 $(a, b)$ 与实连续谱的交非空且不可数；若实连续谱有下界，则其下确界不超过 $a$。对下半有界的自伴算子，实 Weyl 谱的下确界同样不超过 $a$。]

#proof[实点谱至多可数，而自伴算子的实谱点若非特征值即为连续谱点，故区间中除可数多个点外都属于实连续谱；下确界的结论由区间左端可任意逼近得到。]

#theorem[无界谱定理][设 $A$ 为 $H$ 上的自伴算子。则存在 $bb(R)$ 上的投影值测度 $P_A$，使对每个非实数 $z$ 有 $ (z I - A)^(-1) = integral_(lambda in bb(R)) (z - lambda)^(-1) dif P_A(lambda) $。记对角测度为 $mu_x(E) = lr(chevron.l x, P_A(E) x chevron.r)$，则 $x in cal(D)(A)$ 当且仅当 $lambda mapsto lambda^2$ 关于 $mu_x$ 可积，此时 $ norm(A x)^2 = integral_(bb(R)) lambda^2 dif mu_x(lambda) $。]

#proof[取 Cayley 变换 $U = (A - i)(A + i)^(-1)$，把 $U$ 的谱测度沿逆 Cayley 映射推前到实轴上即得 $P_A$，再对有界函数演算的积分表示取截断极限。]

此外，$lambda in sigma(A)$ 当且仅当 $(lambda - i)/(lambda + i) in sigma(U)$，有界算子与 $A$ 交换当且仅当它与所有谱投影交换，而 $t mapsto integral e^(i t lambda) dif P_A(lambda)$ 是以 $i A$ 为生成元的强连续酉群；两个自伴算子强交换，当且仅当其 Cayley 变换、谱投影、酉群或非实预解式两两交换。

借助 $P_A$，对实 Borel 可测函数 $f$ 定义无界函数演算 $f(A)$：定义域由使 $f(lambda)^2$ 关于 $mu_x$ 可积的向量组成，其上取截断谱积分的强极限。$f(A)$ 自伴且 $norm(f(A) x)^2 = integral f(lambda)^2 dif mu_x$；恒等符号给出 $A$，几乎处处相等的符号给出同一算子，谱测度为 $P_A$ 沿 $f$ 的推前，故 $g(f(A)) = (g compose f)(A)$。

取 $f(lambda) = op("max")(lambda, 0)^p$ 得非负自伴算子 $B$ 的分数幂 $B^p$。它自伴非负，$B^1 = B$，$B^0 = I$；$p > 0$ 时 $(B^p)^q = B^(p q)$，$0 <= q <= p$ 时定义域递减。平方可迭代：$u in cal(D)(B^2)$ 当且仅当 $u$ 与 $B u$ 都在 $cal(D)(B)$ 中。若 $B$ 有正谱隙 $c$，则 $B^p$ 有谱隙 $c^p$，非正幂处处有定义，且 $norm(B^q x) <= c^(q-p) norm(B^p x)$。

#theorem[Lions 插值不等式][设 $B$ 为非负自伴算子，$alpha < beta < gamma$，$x in cal(D)(B^gamma)$。若 $B$ 有正谱隙，则 $ norm(B^beta x) <= norm(B^alpha x)^((gamma-beta)/(gamma-alpha)) norm(B^gamma x)^((beta-alpha)/(gamma-alpha)) $；没有谱隙时，同一不等式对 $0 <= alpha < beta < gamma$ 成立。]

#proof[把 $lambda^beta$ 写成 $lambda^alpha$ 与 $lambda^gamma$ 的几何插值，再对 $mu_x$ 应用 Hölder 不等式。]

$B$ 的支撑投影 $P_B((0, infinity))$ 是到 $op("ker")(B)^perp$ 上的正交投影。谱截断 $B_N = op("min")(B, N I)$ 是范数不超过 $N$ 的有界正自伴算子，关于 $N$ 单调，且 $N -> infinity$ 时 $(B_N)^p x -> B^p x$ 对每个 $x in cal(D)(B^p)$ 成立。加上有界自伴算子保持自伴性；若 $0 <= A$ 有界而 $S = B^alpha + A$，则 $norm(B^(alpha/2) h) <= norm(S^(1/2) h)$。

自伴扩张由 Cayley 变换刻画：若 $U$ 为酉算子且 $op("ker")(I - U) = 0$，则 $i (I + U)(I - U)^(-1)$ 自伴，且每个自伴算子都如此由其 Cayley 变换恢复；$T$ 被它扩张，当且仅当 $U(-i y - T y) = i y - T y$ 对所有 $y in cal(D)(T)$ 成立。正亏子空间非零的稠定算子若有自伴扩张，则有无穷多个。

#theorem[亏指数为 $(1,1)$ 时的自伴扩张][设 $T$ 为稠定闭对称算子，亏指数为 $(1,1)$，并取单位向量 $v_+ in K_+ (T)$、$v_- in K_- (T)$。对每个 $zeta in S^1$，$T^dagger$ 在 $cal(D)(T) + bb(C)(v_+ + zeta v_-)$ 上的限制是 $T$ 的自伴扩张；反之，$T$ 的每个自伴扩张都以这种方式由唯一的 $zeta$ 给出。]

#proof[由 von Neumann 分解，$cal(D)(T^dagger)$ 是 $cal(D)(T)$、$K_+ (T)$ 与 $K_- (T)$ 的直和；伴随域上的辛边界恒等式表明该限制对称当且仅当两个亏向量系数之比的模为 $1$，此时它已是自伴的。]

与自伴性相邻的是增生算子与扇形算子。$T$ 增生，指 $op("Re") lr(chevron.l x, T x chevron.r) >= 0$ 对所有 $x in cal(D)(T)$ 成立；以半角 $beta in (0, pi/2)$ 扇形，指 $op("cot")(beta) abs(op("Im") lr(chevron.l x, T x chevron.r)) <= op("Re") lr(chevron.l x, T x chevron.r)$。扇形算子增生且关于半角单调，增生而非扇形者称为极端增生；精确半角由比值 $abs(op("Im") lr(chevron.l x, T x chevron.r)) / op("Re") lr(chevron.l x, T x chevron.r)$ 的上确界的反正切给出。对稠定非负对称算子，Krein–von Neumann 扩张是预解式序极大且唯一的非负自伴扩张，它与预解式序极小的 Friedrichs 扩张重合。

强预解收敛在有界连续函数演算、截断分数幂的有界扰动及其平方根下保持；记 $U_i(t)$ 为 $T_i$ 的谱测度生成的酉群。

#theorem[紧集上的 Trotter–Kato 定理][设自伴算子族 $(T_i)$ 在某个公共预解点处强预解收敛于自伴算子 $T_0$。则对任意紧集 $K subset bb(R)$ 与紧集 $S subset H$，$norm(U_i(t) x - U_0(t) x)$ 在 $K times S$ 上一致趋于零；对 $[0, b]$ 上的连续强迫项，相应的推迟 Duhamel 卷积误差也在该区间上一致趋于零。]

#proof[定义域向量的轨道满足 $norm(U(t) u - U(s) u) <= abs(t-s) norm(T u)$，强预解收敛使定义域向量在有限时间内被一致逼近，再对紧集作有限覆盖。]

范数意义下的相应结论不成立：存在 $ell^2(bb(N), bb(C))$ 上的无界自伴算子列按范数预解收敛，而生成的酉群不按算子范数收敛。最后，若 $A$ 稠定对称、$A >= m I$ 且正亏指数不超过 $k$，则其任意自伴扩张在 $(-infinity, m)$ 上的谱投影值域维数至多 $k$，$m$ 以下没有非离散谱点。

== 单位圆盘上的单叶函数类与系数估计

记 $bb(D) = lr(\{ z in bb(C) | abs(z) < 1 \})$ 为开单位圆盘。全纯函数 $f$ 若满足 $f(0) = 0$ 与 $f'(0) = 1$，则称它属于归一化解析类 $cal(A)$；若 $f$ 还在 $bb(D)$ 上单射，则称它为归一化单叶函数，全体记作 $cal(S)$。把 $bb(D)$ 映入自身并保持原点的全纯映射称为 Schwarz 映射。若存在 Schwarz 映射 $omega$ 使 $f = g compose omega$ 在 $bb(D)$ 上成立，则称 $f$ 从属于 $g$，记作 $f prec g$。当 $g$ 单叶时，从属可由像集刻画：$f prec g$ 当且仅当 $f(0) = g(0)$ 且 $f(bb(D)) subset.eq g(bb(D))$；特别地，从属于归一化单叶函数的全纯函数恰为那些满足 $f(0) = 0$ 且像集含于 $g(bb(D))$ 的函数。

记 $cal(P)$ 为满足 $p(0) = 1$ 且 $op("Re") p(z) > 0$ 的全纯函数类。Noshiro–Warschawski 判别法断言：若 $U subset bb(C)$ 实凸且 $op("Re") f'(z) > 0$ 在 $U$ 上成立，则对 $U$ 中任意相异两点 $z_1, z_2$ 都有 $op("Re") frac(f(z_2) - f(z_1), z_2 - z_1) > 0$；特别地，导数属于 $cal(P)$ 的归一化解析函数必单叶。类 $cal(P)$ 由 Herglotz 变换刻画：每个 $p in cal(P)$ 都在 $bb(D)$ 上与某个概率测度 $mu$ 的变换重合，即
$ p(z) = integral_(abs(zeta) = 1) frac(1 + z overline(zeta), 1 - z overline(zeta)) dif mu(zeta) $，
其第 $n$ 个 Taylor 系数等于 $mu$ 的第 $n$ 个共轭三角矩的两倍。

#theorem[Fekete–Szegő 不等式][设 $p in cal(P)$，$nu in bb(C)$，则
$ abs(frac(p''(0), 2) - nu p'(0)^2) <= 2 op("max")(1, abs(2 nu - 1)) $。
等价的矩形式是：对单位圆周上任意概率测度 $mu$ 与 $gamma in bb(C)$，有
$ abs(m_2 - gamma m_1^2) <= op("max")(1, abs(gamma - 1)) $，
其中 $m_k$ 是 $mu$ 的第 $k$ 个共轭矩。两个界都是最佳的。]

#definition[典型实函数][设 $f$ 在 $bb(D)$ 上全纯。若 $f$ 在区间 $(-1, 1)$ 上取实值，且对每个非实点 $z in bb(D)$ 都有 $op("Im") f(z) dot.op op("Im") z > 0$，则称 $f$ 为典型实函数。]

典型实函数关于共轭对称：全纯且在 $(-1,1)$ 上取实值的函数必满足 $f(overline(z)) = overline(f(z))$，故典型实函数在原点的各阶导数皆为实数，而在 $(-1,1)$ 上取实值的复多项式具有实系数。典型实函数类对逐点加法与正实数数乘封闭；归一化单叶函数只要与共轭可交换，或在 $(-1,1)$ 上取实值，即为典型实函数。恒等映射是典型实的，非单叶的 $z + z^3$ 也是典型实的。把右半圆盘映入右半平面的奇全纯函数与典型实函数之间有等价刻画；连续到闭圆盘时，典型实函数在上半圆周上虚部非负。

对 $f in cal(A)$，把 $f(z)/z$ 在原点处按连续性补为 $1$。若 $f(z)/z$ 在 $bb(D)$ 上无零点且 $op("Re") frac(z f'(z), f(z)) > alpha$，则称 $f$ 为 $alpha$ 阶星形函数。给定 $Phi in cal(P)$，条件 $frac(z f'(z), f(z)) prec Phi$ 定义 Ma–Minda 星形类 $cal(S)^*(Phi)$，其中的函数都是 0 阶星形的，因而单叶且导数不为零；Koebe 函数属于由核 $(1 + z)/(1 - z)$ 决定的类。若把实部条件加强为辐角条件 $abs(op("arg")(1 + z f''(z)/f'(z))) < pi alpha$ 与 $abs(op("arg")(z f'(z)/f(z))) < pi alpha$，并要求相应的导数无零点，则得到 $alpha$ 阶强凸类 $cal(K)_alpha$ 与强星形类 $cal(S)^*_alpha$。当 $alpha = 1$ 时它们分别退化为凸函数类与 0 阶星形类；当 $alpha <= 1$ 时两类的元素都单叶，且像集分别为实凸集与关于原点的星形集。对 $0 < alpha <= 1$，两类由 Carathéodory 幂刻画：分别存在 $p in cal(P)$ 使 $1 + z f''(z)/f'(z) = p(z)^alpha$ 或 $z f'(z)/f(z) = p(z)^alpha$；反之每个 $p in cal(P)$ 都给出这样的解，其显式形式为 $f(z) = z op("exp")(integral_0^z frac(p(t)^alpha - 1, t) dif t)$，前几个 Taylor 系数可由 $p$ 的系数递推算出。

#theorem[强星形类的系数估计][设 $0 < alpha <= 1$，$f(z) = z + a_2 z^2 + a_3 z^3 + dots$ 属于 $cal(S)^*_alpha$。则 $abs(a_3 - a_2^2) <= alpha$，二阶对数 Hankel 行列式不超过 $alpha^2/4$，并且
$ abs(a_2 a_3 - a_4) <= cases(frac(2 alpha, 3) & "若" alpha <= alpha_0, frac(2 alpha (2 alpha + 1), 9) sqrt(frac(2(2 alpha + 1), (1 - alpha)(5 alpha + 2))) & "若" alpha_0 < alpha < frac(2 + sqrt(34), 10), frac(2 alpha (10 alpha^2 - 1), 9) & "若" frac(2 + sqrt(34), 10) <= alpha <= 1) $，
其中 $alpha_0 approx 0.559376$ 是 $16 alpha^3 + 69 alpha^2 - 15 alpha - 16 = 0$ 在 $(0, 1)$ 内的唯一根。三段界都是最佳的，极值函数分别由核 $(1 + z^3)/(1 - z^3)$、Chebyshev–Carathéodory 核与 $(1 + z)/(1 - z)$ 生成。]

#corollary[高阶系数][在同样的假设下，$abs(a_4)$ 的精确上界在 $alpha <= sqrt(2/17)$ 时为 $2 alpha/3$，否则为 $frac(2 alpha (1 + 17 alpha^2), 9)$。设 $alpha_1 approx 0.35016$ 与 $alpha_2 approx 0.44264$ 分别是 $228 alpha^4 - 194 alpha^3 + 2 alpha^2 + 39 alpha - 9 = 0$ 与 $76 alpha^3 - 60 alpha^2 + 32 alpha - 9 = 0$ 在 $(0, 1]$ 内的唯一根，则当 $0 < alpha <= alpha_1$ 时 $abs(a_5) <= alpha/2$，且该界由核 $(1 + z^4)/(1 - z^4)$ 生成的四重对称函数达到；当 $alpha_2 <= alpha <= 1$ 时 $abs(a_5)$ 的精确上界由非对称极值函数达到。]

Goodman 的一致凸类 $cal("UCV")$ 由条件 $abs(z f''(z)/f'(z)) < op("Re")(1 + z f''(z)/f'(z))$ 定义。Rønning 的 Alexander 型对偶表明，$f in cal("UCV")$ 当且仅当 $z f'(z)$ 是抛物星形函数；抛物星形函数是 $1/2$ 阶星形的，故一致凸函数是 $1/2$ 阶凸的，从而单叶，并且 $abs(a_2) <= 1/2$，抛物星形情形则为 $abs(a_2) <= 1$。相应的系数判别法为：若 $sum_(n >= 0) (n + 2)(2 n + 3) abs(a_(n + 2)) <= 1$，则 $f in cal("UCV")$；把权重换成 $2 n + 3$ 即得抛物星形的判别法。Singh 的 Bazilevič 子类 $cal(B)_1(theta.alt, rho)$ 要求存在 0 阶星形函数 $g$，使由 $z f'(z)/f(z)$、$f(z)/z$ 与 $f(z)/g(z)$ 的 $theta.alt$ 次幂组合成的函数属于 $rho$ 阶 Carathéodory 类；取 $g$ 为恒等映射得到 $cal(B)_2(theta.alt, rho)$，且 $cal(B)_2(theta.alt, rho) subset.eq cal(B)_1(theta.alt, rho)$。边界情形给出 $cal(B)_2(0, rho) = cal(S)^*(rho)$ 与 $cal(B)_2(1, 0) = cal(R)$，后者即 Noshiro–Warschawski 类。当 $theta.alt > 0$ 时，$cal(B)_1(theta.alt, 0)$ 中的函数都单叶，而主值幂的单值性给出二分：或者 $theta.alt$ 为正整数，或者 $f(z)/z$ 把 $bb(D)$ 映入一个割线平面。把星形与凸条件中的实部下界换成上界 $alpha$，得到上星形类 $cal(M)(alpha)$ 与上凸类 $cal(N)(alpha)$ 及其含参数 $lambda$ 的插值类，Alexander 对偶对这些类同样成立；当 $alpha <= 3/2$ 时 $cal(N)(alpha)$ 中的函数单叶，而 $cal(M)^*(1/10, 4/3)$ 与 $cal(N)(999/1000, 4/3)$ 含有非单叶函数，说明条件 $(2 alpha - 1)(1 + lambda) <= 2$ 是精确的。

在一般开集 $G subset bb(C)$ 上，若 $g$ 单叶且像集实凸，而 $op("Re")(f'(z)/g'(z)) > 0$，则 $f$ 是近凸的。取 $G = lr(\{ z | op("Re") z < 1 \})$ 与 $g(z) = -op("log")(1 - z)$，其像为水平带状域 $abs(op("Im") w) < pi/2$，便得到 Wirths 定理：若实数列 $a_n$ 完全单调且 $a_0 > 0$，则由 $a_n$ 构造的 Hausdorff 测度 $rho$ 所给出的函数 $f(z) = z integral_0^1 frac(dif rho(x), 1 - x z)$ 在半平面 $op("Re") z < 1$ 上全纯且单叶；条件 $a_0 > 0$ 不可去掉。圆周 $L^2$ 恒等式与面积公式 $integral_(abs(z) < r) abs(f'(z))^2 dif A = pi sum_(n >= 0) n abs(a_n)^2 r^(2 n)$ 把系数与积分量联系起来，Schwarz 映射的系数平方和不超过 $1$。对复合 $G compose omega$ 的三阶系数与对数系数 $gamma_1, gamma_2, gamma_3$ 有显式公式；若 $g$ 是 $f$ 在原点附近的全纯反函数，则其第五个系数为 $b_5 = 14 a_2^4 - 21 a_2^2 a_3 + 3 a_3^2 + 6 a_2 a_4 - a_5$。

#theorem[Littlewood 从属定理与 Bohr 现象][设 $f prec g$，$g$ 在 $bb(D)$ 上全纯，则对任意 $p >= 0$ 与 $0 <= r < 1$ 有
$ integral_0^(2 pi) abs(f(r e^(i theta)))^p dif theta <= integral_0^(2 pi) abs(g(r e^(i theta)))^p dif theta $；
若 $f$ 与 $g$ 都连续到闭圆盘，则该不等式在 $r = 1$ 时仍成立。取 $p = 2$ 得到系数平方和的加权比较，对非负递减的权则有 Goluzin 的加权从属不等式。特别地，若 $f$ 全纯且在 $bb(D)$ 上 $abs(f) <= 1$，则对 $0 <= r <= 1/3$ 有 $sum_(n >= 0) abs(a_n) r^n <= 1$，而半径 $1/3$ 是最佳的。]

== 非光滑积分泛函、历史依赖算子与液晶张量的熵势

设 $(alpha, mu)$ 为有限测度空间，$E$ 为有限维实赋范空间。称被积函数 $j : alpha times E -> bb(R)$ 满足线性增长的 Carathéodory 条件，如果对每个 $v in E$ 函数 $x |-> j(x, v)$ 可测，对几乎处处的 $x$ 函数 $v |-> j(x, v)$ 局部 Lipschitz，并且存在常数 $c >= 0$，使每个 $xi in partial j(x, v)$ 满足 $norm(xi) <= c (1 + norm(v))$。记 $j^0(x; v, w)$ 为 Clarke 方向导数。

#definition[积分泛函][ 对 $u in L^2(alpha; E)$ 定义
$ J(u) = integral_alpha j(x, u(x)) dif mu. $
若 $x |-> j(x, 0)$ 可积，则 $x |-> j(x, u(x))$ 对每个 $u$ 可积，因而 $J$ 是 $L^2(alpha; E)$ 上的实值泛函。 ]

#theorem[积分泛函的 Lipschitz 正则性][ 在上述条件下，对任意 $u, v in L^2(alpha; E)$ 有
$ abs(J(u) - J(v)) <= c (sqrt(mu(alpha)) + norm(u) + norm(v)) norm(u - v), $
特别地 $J$ 局部 Lipschitz；每个 $zeta in partial J(u)$ 满足
$ norm(zeta) <= c (sqrt(mu(alpha)) + norm(u)); $
并且
$ J^0(u; v) <= integral_alpha j^0(x, u(x); v(x)) dif mu. $
]

#proof[逐点用 Lebourg 中值定理把次梯度的线性增长转成界 $abs(f(v) - f(w)) <= c (1 + norm(v) + norm(w)) norm(v - w)$，Carathéodory 复合的可测性给出可积性，积分后即得整体估计；次梯度的范数界由逐点界积分得到，方向导数的上界是 Fatou 引理的应用。]

逐点的松弛单调性条件
$ j^0(x, s_1; s_2 - s_1) + j^0(x, s_2; s_1 - s_2) <= alpha_j norm(s_1 - s_2)^2 $
经积分后保持：若 $zeta_i in partial J(u_i)$，则 $chevron.l zeta_1 - zeta_2, u_1 - u_2 chevron.r >= - alpha_j norm(u_1 - u_2)^2$。在边界接触情形，$E = bb(R)^d$，被积函数沿单位法向 $nu$ 分解为法向分量 $v_nu = chevron.l v, nu chevron.r$ 与切向分量 $v_tau = v - v_nu nu$。若 $j(x, v) = j_nu(x, v_nu) + j_tau(x, v_tau)$，其中两部分各自满足上述条件，则 $j$ 仍满足线性增长（常数相加）与松弛单调性（常数取最大者），并且 $j^0(v; w) = j_nu^0(v_nu; w_nu) + j_tau^0(v_tau; w_tau)$，代入定理即得 $J^0(u; v) = integral_alpha j^0(x, u(x); v(x)) dif mu$。取 $alpha = [0, 1]$、$j(x, r) = abs(r)$ 得到非光滑的局部 Lipschitz 泛函，取 $j(x, r) = - r^2 \/ 2$ 得到非凸的松弛单调例子。

设 $X$ 为实 Banach 空间，$C([0, T], X)$ 为连续轨道空间。

#definition[历史依赖算子][ 算子 $S : C([0, T], X) -> C([0, T], X)$ 称为以常数 $L$ 历史依赖的，如果对任意 $u, v$ 与 $t in [0, T]$ 有
$ norm(S u(t) - S v(t)) <= L integral_0^t norm(u(s) - v(s)) dif s. $
]

具有连续且对状态 Lipschitz 的核的 Volterra 积分算子 $u |-> (t |-> integral_0^t K(t, s, u(s)) dif s)$ 是历史依赖的，而非平凡空间上的恒等算子不是。历史依赖算子在 $t = 0$ 处取相同的值。

#theorem[Banach–Bielecki 不动点与算子反演][ 设 $X$ 完备。若 $S$ 历史依赖，则 $S$ 在 $C([0, T], X)$ 中有唯一不动点，且该不动点对 $S$ 的扰动是 Grönwall 型稳定的。若 $X$ 为实 Hilbert 空间，$A in cal(L)(X)$ 满足 $chevron.l A u, u chevron.r >= m norm(u)^2$（$m > 0$），则 $A + S$ 在 $C([0, T], X)$ 上是同胚，其逆可写成 $A^(-1) + R$，其中 $R$ 是唯一的历史依赖算子。 ]

#proof[在 Bielecki 范数 $norm(u)_beta = sup_t e^(- beta t) norm(u(t))$ 下，$S$ 的 Lipschitz 常数为 $L \/ beta$，取 $beta > L$ 即得压缩映射；反演则是对 $A^(-1) (w - S u)$ 应用同一不动点定理。]

#theorem[历史依赖变分不等式][ 设 $K subset X$ 非空闭凸，$A$ 为 $m_A$-强单调且 $L_A$-Lipschitz 的算子，$j$ 凸下半连续，$S$ 历史依赖。对每个 $f in C([0, T], X)$ 存在唯一的 $u in C([0, T], X)$，使 $u(t) in K$ 且
$ chevron.l A u(t) + S u(t), v - u(t) chevron.r + j(v) - j(u(t)) >= chevron.l f(t), v - u(t) chevron.r $
对一切 $v in K$ 与 $t in [0, T]$ 成立；解对 $f$ 满足
$ norm(u_1 - u_2) <= m_A^(-1) e^((L_S \/ m_A) T) norm(f_1 - f_2). $
]

#proof[凸下半连续泛函在 Hilbert 空间上总有连续仿射下界，由此把第二类变分不等式化为强单调算子的方程；其解算子以 $m_A^(-1)$ 为 Lipschitz 常数，与历史依赖算子复合后在 Bielecki 范数下压缩，Grönwall 不等式给出所求估计。]

取 $C(t) = C_0 + g(t)$ 并以 $C_0$ 的示性函数代替 $j$，得到外法锥包含 $-u(t) in N_(C_0 + g(t))(A u(t) + S u(t))$ 的唯一解，且解对平移轨道 $g$ 满足同样的 Grönwall 型估计。若两个轨道问题 $cal(P), cal(Q) subset C([0, T], X)$ 满足 $u in cal(P) <=> (A + S) u in cal(Q)$，则上述同胚使它们互为对偶问题，因而可解性与唯一可解性互相等价。在几何一侧，有界开凸集（包括正交开盒与二维开矩形）都是有界 Lipschitz 域，其上的边界迹 $H^1(Omega; bb(R)^d) -> L^2(partial Omega; bb(R)^d)$ 是紧算子，法向迹与切向迹亦然，二者由勾股恒等式分解；对称且强制（常数 $m_cal(F)$）的线性弹性张量在夹持空间上诱导的算子以 $m_cal(F)$ 强单调。

在三维 $Q$ 张量空间 $cal(S)$ 上，令 $R(p) = p times.o p - I_3 \/ 3$，以 $sigma$ 记 $bb(S)^2$ 上总质量为 $4 pi$ 的 $O(3)$ 不变面积测度。配分函数 $Z(Lambda) = integral_(bb(S)^2) op("exp")(chevron.l Lambda, R(p) chevron.r) dif sigma(p)$ 的对数光滑，其梯度是一阶矩，Hessian 严格正定，故梯度给出 $cal(S)$ 到物理域 $cal(P)$（最小特征值大于 $-1 \/ 3$ 的张量）的双射。

#theorem[Ball–Majumdar 势的 Legendre–Fenchel 对偶][ 令
$ psi(Q) = op("inf")_(rho in cal(A)(Q)) integral_(bb(S)^2) rho op("log") rho dif sigma, $
其中 $cal(A)(Q)$ 是 $bb(S)^2$ 上非负可测且一阶矩为 $Q$ 的概率密度的全体。则 $psi$ 恰为 $Lambda |-> op("log") Z(Lambda)$ 的 Legendre–Fenchel 共轭；在 $cal(P)$ 上 $psi$ 光滑，且 $nabla psi(Q) = Lambda(Q)$，其中 $Lambda(Q)$ 是 $nabla op("log") Z$ 的唯一原像。 ]

#proof[Gibbs–Kullback–Leibler 恒等式把熵的极小化化为 Legendre 变换，梯度映射的严格单调性给出双射与光滑性。]

当 $Q$ 趋于 $cal(P)$ 的边界时 $psi(Q) -> +infinity$，其梯度按到边界距离的倒数爆破并带显式常数。光滑逼近由 Moreau–Yosida 正则化 $tilde(psi)_n(Q) = op("inf")_A lr(\{ (n + 1) norm(A - Q)^2 + psi(A) \})$（凸，梯度 $2(n + 1)$-Lipschitz）与径向磨光卷积并下移 $2^(-(n + 1))$ 得到：所得 $psi_n$ 光滑凸，在 $cal(P)$ 的每个紧子集上一致收敛到 $psi$，其梯度一致收敛到 $nabla psi$，并在紧集之外满足与 $n$ 无关的二次强制性。

== 投影格、权与型的结构

设 $M$ 为作用在复希尔伯特空间 $H$ 上的冯·诺依曼代数，$cal(P)(M)$ 为其中的投影之集。若闭子空间 $U subset H$ 的正交投影属于 $M$，则两个这样的子空间的交与闭和的正交投影仍在 $M$ 中，一族这样的子空间的交与闭线性张成的正交投影亦然。于是可在 $cal(P)(M)$ 内定义交、并以及对任意指标族的下确界与上确界，其中 $p and q$ 投影到两个闭值域的交，$or.big_i q_i$ 投影到各闭值域的闭和。这些运算满足 De Morgan 律 $1 - and.big_i q_i = or.big_i (1 - q_i)$，并且当 $p$ 与 $q$ 可交换时 $p and q = p q$。

#theorem[投影格与迹的模性][
设 $p, q in cal(P)(M)$。则 $p or q - q$ 与 $p - p and q$ 在 $M$ 中 Murray–von Neumann 等价。若 $tau$ 是 $M$ 上的迹状态，则
$ tau(p or q) + tau(p and q) = tau(p) + tau(q) $，
特别地 $tau(p or q) <= tau(p) + tau(q)$。
]
#proof[
交与并由闭子空间上的正交投影实现，平行四边形等价的构造给出两个差投影之间的部分等距；模性等式由迹在等价投影上的不变性得到。
]

对正元 $x in M_+$ 与实数 $lambda$，记 $e_([0, lambda])(x)$ 为 $x$ 的 Borel 谱测度给出的谱投影。与 $x$ 可交换的元必与它可交换，且两个互补谱投影交叉相乘为零。

#proposition[谱截断与迹的 Chebyshev 不等式][
设 $x in M_+$，$lambda > 0$，$E = e_([0, lambda])(x)$，$F = 1 - E$。则
$ E x E <= lambda E, quad lambda F <= F x F. $
若 $tau$ 是 $M$ 上的迹状态，则 $tau(F) <= tau(x) / lambda$。
]
#proof[
谱演算在 $E$ 上给出 $x <= lambda$，在 $F$ 上给出 $x >= lambda$；再用压缩不等式 $tau(E x E) <= tau(x)$ 即可。
]

#definition[权、次可加权与半有限迹][
设 $phi : M -> [0, infinity]$，在 $M_+$ 之外取值为 $infinity$。若 $phi(0) = 0$，且 $phi$ 单调、次可加并对非负实数正齐次，则称 $phi$ 为次可加权；把次可加换成可加则得到权。若权 $tau$ 满足 $tau(x^* x) = tau(x x^*)$，由 $tau(x^* x) = 0$ 可推出 $x = 0$，保持有向上确界，且每个非零正元都支配一个迹有限的非零正元，则称 $tau$ 为正规忠实半有限迹。
]

#theorem[Vigier 定理与单调网收敛][
设 $S subset M$ 是非空、向上有向且有上界的自伴元集合。则 $S$ 在 $M$ 中有最小上界 $x$，$x$ 仍为自伴元，并且 $S$ 沿其自然滤子强算子收敛且超弱收敛于 $x$。若 $phi$ 是超弱下半连续的次可加权，则它保持有向上确界，即
$ phi(x) = sup_(s in S) phi(s). $
]
#proof[
最小上界由自伴元格的上确界构造给出；对每个向量用上界控制差向量的范数即得强收敛，超弱收敛随之成立。下半连续性把上确界的极限与 $phi$ 的取值联系起来。
]

正规忠实半有限迹在任意两两正交的投影族上完全可加，在投影格上满足模性等式，并在投影中心的代数上给出 Murray–von Neumann 维数函数。迹有限的正元张成迹理想，其上的迹唯一地线性延拓。若 $tau(p) < infinity$，则 $p, q$ 可交换当且仅当 $tau(p q p)$ 等于 $p q p$ 的值域投影的迹。

中心 $Z(M)$ 是交换的，其上的矩阵行列式在酉共轭下不变。称 $M$ 有限，若其单位投影是 Murray–von Neumann 有限的；称 $M$ 为 $"I"_n$ 型，若单位元可分解为 $n$ 个两两正交、两两等价且交换的投影之和；称 $M$ 为 $"II"_1$ 型，若它非平凡、有限且不含非零交换投影。

#theorem[型的结构与矩阵单位][
若 $M$ 为 $"I"_n$ 型，则 $M$ 与 $n$ 阶矩阵代数 $M_n(Z(M))$ 伴随同构，因而是有限的，并具有正规忠实的中心值迹。若 $(M, tau)$ 是非平凡希尔伯特空间上的半有限因子，则 $M$ 或者可交换，或者含有某个 $n >= 2$ 的矩阵单位系；无原子时每个投影 $p$ 都可对分为两个正交等价的投影 $q_1 + q_2 = p$。
]
#proof[
取 $n$ 个两两正交且等价的投影并补全为矩阵单位系，压缩到第一个角代数即得与 $n$ 阶矩阵代数的同构；二分法由迹的取值在投影上连续地逼近一半得到。
]

$"II"_1$ 型代数的非零角代数仍为 $"II"_1$ 型，并含有相容的二进矩阵单位塔。在 $"I"$ 型半有限因子中，每个投影都是极小投影的正交族的上确界。每个冯·诺依曼代数都有实秩零。

设单位向量 $Omega in H$ 满足 $M Omega$ 在 $H$ 中稠密，且对每个 $x in M$ 有 $lr(chevron.l Omega, x Omega chevron.r) = lr(chevron.l Omega, x^* Omega chevron.r)$，则称 $Omega$ 为迹循环向量，它给出反酉的 Tomita 对合与右乘算子。

#theorem[迹循环向量与条件期望][
设 $(M, Omega)$ 具有迹循环向量，$N <= M$ 为冯·诺依曼子代数。则存在唯一的正规保迹条件期望 $E_N : M -> N$；它是保单位、保伴随、范数压缩的 $N$-双模映射，并在 $N$ 上为恒等。若 $H$ 可分且子代数 $N_k$ 按 Effros–Maréchal 拓扑收敛于 $N_0$，则对每个 $x in M$ 有 $E_(N_k)(x) -> E_(N_0)(x)$。
]
#proof[
把算子压缩到循环子空间 $L^2(N, Omega)$，它与所有右乘算子交换，故由右换位提升定理来自 $N$ 中范数不超过原算子的元；唯一性由在 $N$ 上为恒等及保迹性得到。
]

群冯·诺依曼代数 $L(G)$ 以 $delta_1$ 为迹循环向量，其向量迹与群迹一致；子群 $H$ 生成的 $L(H)$ 由 Fourier 系数在 $H$ 之外为零刻画。离散顺从群给出内射的 $L(G)$，可数无限 ICC 群给出具有性质 $Gamma$ 的 $"II"_1$ 型因子。非交换二维环面代数由 Weyl 酉元生成，在 $theta / (2 pi)$ 无理时是内射的 $"II"_1$ 型因子。任意 $"II"_1$ 型代数都含有 Weyl 换位的酉元对，故每个标量酉元可写成四个自伴酉元之积；而在非平凡有限维代数中，自伴酉元有限乘积的行列式只能是 $plus.minus 1$。

== 各向异性 Trudinger $G$-函数与 Orlicz–Sobolev 空间

设 $E$ 为实内积空间。本节的生成函数取如下形式。

#definition[Trudinger $G$-函数][
称 $phi : E -> bb(R) union {+infinity}$ 为扩值 Trudinger $G$-函数，若 $phi >= 0$，$phi(0) = 0$，$phi(-x) = phi(x)$，其上方图在 $E times bb(R)$ 中是凸集，当 $norm(x) -> infinity$ 时 $phi(x) -> +infinity$，并且 $phi$ 在以 $0$ 为心的某个闭球上有上界。处处取有限值的此类函数称为有限值 Trudinger $G$-函数，此时 $phi$ 在 $E$ 上凸且连续。其共轭（Legendre–Fenchel 互补函数）定义为
$ phi^star (y) = sup_(x in E) (lr(chevron.l x, y chevron.r) - phi(x)) $。
称 $phi$ 满足各向异性 $Delta_2$-条件，若存在 $C > 0$ 使 $phi(2x) <= C phi(x) + 1$ 对所有 $x in E$ 成立。
]

#lemma[基本性质][
设 $phi$ 为 Trudinger $G$-函数。则对 $a, b >= 0$ 有 $phi(a x) + phi(b x) <= phi((a + b) x)$；Fenchel–Young 不等式 $lr(chevron.l x, y chevron.r) <= phi(x) + phi^star(y)$ 成立；$y in partial phi(x)$ 当且仅当 $phi(x) + phi^star(y) = lr(chevron.l x, y chevron.r)$；存在 $C > 0$ 使 $C norm(x) <= phi(x) + 1$；若 $y in partial phi(x)$，则 $lr(chevron.l y, x chevron.r) <= phi(2x)$，而在可微情形有 $lr(chevron.l nabla phi(x), x chevron.r) >= 0$。
]

#proof[沿射线的超可加性是凸性与 $phi(0) = 0$ 的改写，Fenchel–Young 不等式与 Fenchel 等式由共轭的定义直接得到；强制性由 $phi$ 在原点附近有界与在无穷远发散推出；次梯度估计由 Fenchel 等式与沿射线的超可加性合并而得。]

#theorem[共轭的稳定性][
若 $E$ 完备且 $phi$ 为扩值 Trudinger $G$-函数，则 $(phi^star)^star = phi$，并且 $phi^star$ 仍是扩值 Trudinger $G$-函数。若 $E$ 有限维而 $phi$ 为有限值 $G$-函数，则 $phi^star$ 处处有限当且仅当 $phi$ 超线性，即 $norm(x) -> infinity$ 时 $phi(x) / norm(x) -> +infinity$；此时实值共轭仍为有限值 $G$-函数，实值双共轭公式成立。
]

#proof[双共轭公式即 Fenchel–Moreau 定理，其前提由强制性所保证的下半连续性给出；共轭的 $G$-函数性质由 Fenchel–Young 不等式与凸性逐条验证；有限维时的等价性是凸函数在无穷远处的增长与其共轭有限性之间的对偶。]

满足各向异性 $Delta_2$-条件的扩值 $G$-函数必处处有限，且该条件可以迭代：对任意 $c in bb(R)$ 存在 $K > 0$ 与 $M >= 0$ 使 $phi(c x) <= K phi(x) + M$。若有限值 $G$-函数 $phi$ 的扩值共轭满足 $Delta_2$-条件，则 $phi$ 超线性，实值共轭为有限值 $G$-函数并满足 $Delta_2$-条件。在有限维且 $phi$ 在 $0$ 之外严格为正时，各向异性 $Delta_2$-条件等价于经典的外 $Delta_2$-条件；这一附加假设不可省，$x |-> 100 (max(abs(x) - 1, 0))^2$ 满足外 $Delta_2$-条件却不满足各向异性 $Delta_2$-条件，因为它在 $[-1, 1]$ 上为零。径向例子来自 $N$-函数：若 $Phi$ 为 $bb(R)$ 上的 $N$-函数，则 $x |-> Phi(norm(x))$ 是有限值 Trudinger $G$-函数；特别地，$x |-> frac(1, 2) norm(x)^2$ 全局 Fréchet 可微，在共轭下自对偶，并以常数 $4$ 满足 $Delta_2$-条件。

#definition[各向异性 Orlicz 模与 Luxemburg 范数][
设 $(alpha, mu)$ 为测度空间，$u : alpha -> E$ 强可测。定义模 $rho_phi(u) = integral phi(u(x)) dif mu$ 与 Luxemburg 半范数
$ norm(u)_phi = inf lr(\{ r > 0 | rho_phi(u / r) <= 1 \}) $。
满足 $norm(u)_phi < infinity$ 的几乎处处等价类构成各向异性 Orlicz–Luxemburg 空间 $L^phi(alpha, mu; E)$。
]

#theorem[完备性与 Hölder 对偶][
$L^phi(alpha, mu; E)$ 在 $norm(dot)_phi$ 下是 Banach 空间，此结论不需要任何 $Delta_2$-条件。若 $phi^star$ 处处有限且其实值代表为有限值 $G$-函数，则对 $u in L^phi$ 与 $v in L^(phi^star)$，映射 $x |-> lr(chevron.l u(x), v(x) chevron.r)$ 可积，且
$ abs(integral lr(chevron.l u(x), v(x) chevron.r) dif mu) <= 2 norm(u)_phi norm(v)_(phi^star) $。
此外，$L^phi$ 中的元素在任何有限测度集上可积，其 $L^1$ 范数有只依赖于 $phi$ 的定量上界。
]

#proof[完备性由 Riesz–Fischer 型论证给出；Hölder 不等式由 Fenchel–Young 不等式与标准化估计 $rho_phi(u / norm(u)_phi) <= 1$ 积分得到；$L^1$ 嵌入则是强制性的直接后果。]

#theorem[Poincaré–Wirtinger 不等式][
设 $phi$ 为有限值 Trudinger $G$-函数，$T > 0$，$u$ 在 $[0, T]$ 上绝对连续且 $u' in L^phi((0, T); E)$。记 $overline(u) = frac(1, T) integral_0^T u(s) dif s$ 及 $tilde(u)(t) = u(t) - overline(u)$。则
$ integral_0^T phi(tilde(u)(t)) dif t <= integral_0^T phi(T u'(s)) dif s $；
并且存在只依赖于 $phi$ 的常数 $C_"PW" > 0$，使 $norm(tilde(u)(t)) <= C_"PW" max(T, 1) norm(u')_(phi, (0, T))$ 对所有 $t in [0, T]$ 成立。
]

#proof[把 $tilde(u)(t)$ 写成导数按非负核（总质量为 $1$）的加权平均，对凸函数应用 Jensen 不等式即得模不等式；一致 $L^infinity$ 估计由强制性与 $u'$ 的 Luxemburg 范数的定义推出。]

在有限维的 $E$ 上，连续且弱导数属于 $L^phi$ 的路径构成各向异性 Orlicz–Sobolev 空间 $W^(1, phi)([0, T], E)$，它是 Banach 空间并含有非零常值路径。周期条件 $u(0) = u(T)$ 给出闭子空间 $W_T^(1, phi)$；在零均值周期路径上，导数的 Luxemburg 范数与完整 Sobolev 范数等价。若 $phi$ 超线性，则范数有界的序列在 $[0, T]$ 上有一致收敛子列；当 $G$ 的共轭处处有限时，其实值共轭自动超线性，故这一紧性结论同样适用于共轭函数。

辛结构给出另一类例子。在 $E = bb(R)^(2n)$ 上令 $J(q, p) = (p, -q)$。若有限值 $G$-函数 $G$ 满足 $G^star(J u) = G(u)$，则称 $G$ 为辛的；若存在 $K > 0$ 与 $C >= 0$ 使 $G^star(J u) <= G(K u) + C$，则称 $G$ 为半辛的。辛 $G$-函数的共轭仍为辛 $G$-函数且处处有限。对正定矩阵 $A$，$G_A(x) = frac(1, 2) lr(chevron.l A x, x chevron.r)$ 是 $G$-函数且 $G_A^star = G_(A^(-1))$；它是辛的当且仅当 $A$ 属于辛群，特别地，$mat(delim: "(", C, 0; 0, C^(-1))$（$C$ 对称正定）给出辛 $G$-函数，可分离势 $(q, p) |-> phi(q) + phi^star(p)$ 在 $phi^star$ 处处有限时亦然。半辛条件严格弱于辛条件：$x |-> norm(x)^2$ 是半辛的却不是辛的。对半辛 $G$ 与 $T > 0$，$J$ 诱导连续嵌入 $L^G((0, T); bb(R)^(2n)) -> L^(G^star)((0, T); bb(R)^(2n))$，其算子范数不超过 $K (C T + 1)$；配合 $omega[u, v] = integral_0^T lr(chevron.l J v(t), u(t) chevron.r) dif t$，空间 $L^G$ 成为无限维辛 Banach 空间。对周期路径 $u$，二次型 $integral_0^T lr(chevron.l J u'(t), u(t) chevron.r) dif t$ 有只依赖于 $G$ 与 $T$ 的下界，其主导常数为 $frac(2 K, T)$。

最后考虑对偶。$L^phi$ 中有界可测元素的闭线性包记为 $E^phi$，其元素恰可用有界元素按范数逼近；在有限测度空间上，若 $phi$ 满足各向异性 $Delta_2$-条件，则 $E^phi$ 与整个 $L^phi$ 重合。若 $u$ 强可测且对所有 $psi in L^infinity(mu)$ 满足 $abs(integral lr(chevron.l u, psi chevron.r) dif mu) <= K norm(psi)_(L^phi)$，则 $u in L^(phi^star)$ 且 $norm(u)_(phi^star) <= K$。当 $E$ 有限维且 $T > 0$ 时，$E^phi(0, T)$ 可分；于是 $L^(phi^star)(0, T)$ 中任何有界列都有弱星收敛子列，其极限由对 $E^phi$ 上连续线性泛函的向量值测度 Radon–Nikodym 表示给出。周期 Sobolev 空间上的完整范数则等价于 $norm(overline(u)) + norm(u')_phi$。

== 弱平行四边形不等式、加权 Seidel 矩阵与 Rademacher 型

设 $X$ 为赋半范数的加法交换群。对 $1 < p$ 与 $C > 0$，称 $X$ 是常数为 $C$ 的下 $p$-弱平行四边形空间，若对任意 $x, y in X$ 都有
$ norm(x + y)^p + C norm(x - y)^p <= 2^(p-1) (norm(x)^p + norm(y)^p) $。
这一不等式与通常的弱平行四边形不等式方向相反：它对差项 $norm(x - y)$ 的 $p$ 次幂给出的是下界，因此特别适合控制非欧几里得几何中的抵消现象。常数 $C$ 越大，空间越接近 $p$-次幂平均意义下的欧几里得空间。内积空间是基本例子：任何可赋内积的赋范加法交换群都是常数为 $1$ 的下 $2$-弱平行四边形空间，因为平行四边形恒等式恰好给出等号。

序列空间提供了非内积的典型例子。记 $ell^p(ι, bb(K))$ 为指标集 $ι$ 上取值于实或复数域的 $p$-次可和序列空间，其范数由 $norm(x) = (sum_i abs(x_i)^p)^(1/p)$ 给出。

#theorem[Bynum–Drew 不等式][
设 $1 < p < 2$，$ι$ 为任意指标集，$bb(K)$ 为实或复数域。则对任意 $x, y in ell^p(ι, bb(K))$，
$ norm(x + y)^2 + (p - 1) norm(x - y)^2 <= 2 (norm(x)^2 + norm(y)^2) $。
特别地，$ell^p(ι, bb(K))$ 是常数为 $p - 1$ 的下 $2$-弱平行四边形空间。
]

#proof[
逐坐标应用实数或复数情形的二元不等式
$ abs(a + b)^2 + (p - 1) abs(a - b)^2 <= 2 (abs(a)^2 + abs(b)^2) $，
再对坐标求和即得。这可以看作平行四边形恒等式在 $ell^p$ 几何中的定量替代：当 $p$ 趋于 $2$ 时常数 $p - 1$ 趋于 $1$，空间在局部上越来越接近内积空间。
]

与上述几何条件密切相关的是 Rademacher 型的概念。设 $epsilon_1, dots, epsilon_n$ 为独立的 Rademacher 符号，即各以概率 $1/2$ 取值 $plus.minus 1$，$EE$ 表示对所有符号选择的期望。称 $X$ 具有常数为 $C$ 的 Rademacher $p$-型，若 $C > 0$ 且对任意 $n$ 与任意 $x_1, dots, x_n in X$，
$ (bb(E) norm(sum_(j=1)^n epsilon_j x_j)^p)^(1/p) <= C (sum_(j=1)^n norm(x_j)^p)^(1/p) $。
这一条件度量的是随机符号和的 $p$-次平均大小被各向量范数的 $p$-次和控制的程度：若把向量全部取为同一方向，符号抵消使和很小，故该不等式并不困难；困难在于向量彼此张开、几乎正交时和仍然不能过大。

所有可取的常数构成一个集合，其下确界记为 $T_p(X)$，称为 $X$ 的最佳 Rademacher $p$-型常数。若该集合非空且 $0 < p$，则 $T_p(X) >= 0$，并且 $T_p(X)$ 本身仍满足 $p$ 次幂形式的型不等式，即
$ bb(E) norm(sum_(j=1)^n epsilon_j x_j)^p <= T_p(X)^p sum_(j=1)^n norm(x_j)^p $。
在非平凡的赋范加法交换群中，只要存在型常数，就有 $T_p(X) >= 1$。取 $n = 2$ 并把 $epsilon_1 = 1$ 的情形单独写出，可得上 $p$-弱平行四边形不等式
$ norm(x_1 + x_2)^p + norm(x_1 - x_2)^p <= 2 T_p(X)^p (norm(x_1)^p + norm(x_2)^p) $，
从而型常数给出了上弱平行四边形性质的定量度量。内积空间具有常数为 $1$ 的 Rademacher $2$-型；更一般地，若实赋范空间 $X$ 满足 $1 <= p <= 2$ 时的型不等式（常数 $C$），则它具有常数 $K_p C$ 的 Rademacher $p$-型，其中 $K_p$ 是 Khintchine 不等式中的上常数。

#example[最佳常数的取值][
在实直线 $bb(R)$ 上，最佳 Rademacher $2$-型常数恰为 $1$。这说明内积空间给出的常数不能改进，同时也表明下界 $T_p(X) >= 1$ 是可以达到的。
]

上述局部几何与随机平均的思想，在有限维投影常数问题中以矩阵形式出现。设 $G = (V, E)$ 为简单图，$S(G)$ 为其 Seidel 矩阵，即对角元为 $0$、相邻顶点对取 $-1$、不相邻顶点对取 $1$ 的对称矩阵。给定顶点权 $w : V -> bb(R)$，定义加权 Seidel 矩阵
$ M(G, w) = op("diag")(w) (I + S(G)) op("diag")(w) $。
其矩阵元可以显式写出：对角元为 $w_i^2$；当 $i$ 与 $j$ 相邻时为 $-w_i w_j$，不相邻时为 $w_i w_j$。矩阵 $M(G, w)$ 仍为对称矩阵。

权向量称为可行的，若其各坐标非负且具有欧氏单位长度，即 $sum_i w_i^2 = 1$。标准基向量都是可行的；全体可行权向量构成紧集，因为它是有限维单位球面与闭象限的交。这一紧性使得以可行权为参数的最优化问题总能达到极值。

#definition[Gram 绝对和][
设 $U$ 为实矩阵，其第 $i$ 行记为 $x_i$。对非负权 $w$，定义
$ sigma(U, w) = sum_i sum_j w_i w_j abs(lr(chevron.l x_i, x_j chevron.r)) $，
其中 $lr(chevron.l x_i, x_j chevron.r) = sum_k U_(i k) U_(j k)$ 为两行的内积。
]

该量在 $U$ 换成 $-U$ 时不变，且对非负权恒为非负。它与加权 Seidel 矩阵的联系由下述迹公式给出。

#theorem[压缩矩阵的迹估计][
设 $G$ 为简单图，$w$ 为非负权，$U$ 为实矩阵。则
$ op("tr")(U^top M(G, w) U) <= sigma(U, w) $。
若邻接关系恰好由 $i != j$ 且 $lr(chevron.l x_i, x_j chevron.r) < 0$ 刻画，即 $G$ 是由 $U$ 的行内积符号决定的图，则上式取等号。
]

#proof[
展开 $op("tr")(U^top M(G, w) U)$，每一对指标 $i, j$ 的贡献是 $w_i w_j$ 与行内积的乘积，再乘以 $1 plus.minus 1$：相邻时为负号，不相邻时为正号。无论哪种情形，该贡献都不超过 $w_i w_j abs(lr(chevron.l x_i, x_j chevron.r))$，求和即得不等式。若图由内积为负的对偶关系确定，则每一项恰好等于相应的绝对值，故等号成立。
]

这一等号刻画是 Chalmers–Lewicki 与 Deręgowska–Lewandowska 关于投影常数特征化中的有限维组合步骤：它把对图的选择转化为对权与矩阵行的优化，而可行权集合的紧性保证相应极值存在。

== 椭圆一阶算子的 Smith 表示与算子 BV 空间

设 $E$、$V$、$W$ 为有限维实内积空间，$A : E -> "Hom"(V, W)$ 为常系数一阶齐次符号，即 $A$ 线性且对 $t > 0$ 有 $A(t xi) = t A(xi)$。取 $E$ 的标准正交基 $e_1, dots, e_d$，对光滑映射 $u : E -> V$ 记
$ A(D)u(x) = sum_(i=1)^d A(e_i) partial_i u(x) . $
若 $A$ 的复化在每个非零频率处非退化，则称 $A$ 为 $bb(C)$-椭圆的；若伴随符号的核在单位球面上张成 $W$，则称 $A$ 为取消的。

#definition[算子 BV 空间][设 $U subset E$ 为开集。令 $"BV"^A (U)$ 为所有 $u in L^1(U; V)$，使 $A(D)u$ 是取值于 $W$ 的有限 Radon 测度，并赋范数
$ norm(u)_("BV"^A (U)) = norm(u)_(L^1(U)) + abs(A(D)u)(U) . $
称 $u_n$ 严格收敛于 $u$，若 $u_n -> u$ 于 $L^1(U; V)$ 且 $abs(A(D)u_n)(U) -> abs(A(D)u)(U)$。]

记 $partial^alpha u$ 为沿标准正交基的迭代方向导数。在光滑函数上它们只依赖于多重指标各分量的重数，因而与求导次序无关，并且可与连续线性映射的后复合交换、在紧支光滑测试函数上分部积分、对仿射变换满足链式法则。

取 $psi in C_c^infinity(E)$，定义 Smith 径向平均算子
$ (S_psi f)(x) = integral_0^(1/2) integral_E psi(y) f((1 - t) x + t y) dif y dif t . $
它保持光滑性与紧支集，关于 $f$ 线性，在关于 $psi$ 的支集星形的开集上只依赖 $f$ 的限制，并在 $1 <= p < infinity$ 时于 $L^p(E)$ 上有界。

#lemma[Smith 平均算子的梯度估计][设 $d > 0$，$1 < p < infinity$，$U$ 为 $bb(R)^d$ 中关于某开球星形的有界开集，$psi$ 与 $f$ 光滑。则存在只依赖于 $d$、$p$、$psi$ 与 $U$ 的常数 $C$，使
$ norm(partial_i (S_psi f))_(L^p(U)) <= C norm(f)_(L^p(U)) , quad i = 1, dots, d . $]

#proof[方向导数的 $L^2(E)$ 估计由 Fourier–Plancherel 定理给出，所得核满足标准 Calderón–Zygmund 估计，故 $L^2$ 界延拓到 $1 < p < infinity$；星形性再把积分局部化到 $U$ 上。]

对 $bb(C)$-椭圆符号，Hilbert 零化定理给出齐次的代数微分分解：存在阶数 $L >= 1$ 与连续线性映射 $C_(alpha beta) : W -> V$，使 $u$ 的每个 $L$ 阶迭代坐标导数都是 $A(D)u$ 的低阶迭代导数的线性组合；零符号的反例说明这一分解并非对任意符号成立。把它与平均 Taylor 多项式结合：取归一化的光滑磨光核 $eta$，记 $T_eta^l u$ 为 $u$ 的 $l$ 阶平均 Taylor 多项式，它由 $u$ 的不超过 $l$ 阶导数的有限和构成，因而是 $L^1$ 上的有限秩算子；逐项分部积分后，余项只含 $A(D)u$。

#theorem[Smith 表示与星形域上的 Korn 估计][设 $A$ 为 $bb(R)^d$（$d > 0$）上的 $bb(C)$-椭圆一阶算子，$U$ 为关于某开球星形的有界开集，$eta$ 为光滑紧支的归一化磨光核，且 $U$ 关于 $eta$ 的支集星形。则对光滑 $u$ 与 $x in U$，
$ u(x) = T_eta^l u(x) + integral_U K_eta (x, z) A(D)u(z) dif z , $
其中 $K_eta$ 是由奇异分部积分定义的 Smith 核。此外对 $1 < p < infinity$ 有
$ norm(nabla u)_(L^p(U)) <= C (norm(A(D)u)_(L^p(U)) + norm(u)_(L^p(U))) , $
且该估计延拓为 $W^(A,p)(U)$ 到逐坐标 $W^(1,p)(U)$ 的连续嵌入。]

#proof[核在对角线外的联合光滑性与导数的奇异界由径向截断给出；截断核 $K_(eta,delta)$ 在 $delta != 0$ 时关于 $(x, z)$ 光滑，其伴随算子由 $L^1(U; V)$ 映入有界连续函数并且是紧算子，而 $K_eta - K_(eta,delta)$ 由与 $delta$ 无关的 Riesz 势估计控制。Taylor 积分余项、多项式链式法则与 Fubini 定理给出尾部项的 $L^p$ 梯度界，奇积分项的界则由上述 Calderón–Zygmund 估计得到。]

在星形域上，把函数沿朝球心的仿射收缩拉回，再用支集落在 $U$ 内的磨光核卷积，可得 $U$ 上的光滑函数，其 $A$-变差被原函数的变差一致控制，且当收缩系数趋于 $1$ 时在 $L^1(U)$ 中收敛；同一构造也给出 $W^(A,p)(U)$ 中由光滑紧支函数的逼近。

#theorem[严格光滑稠密性与紧嵌入][设 $A$ 为 $bb(C)$-椭圆一阶算子。其一，若 $Omega subset bb(R)^d$ 为有界 Lipschitz 域，则每个 $u in "BV"^A (Omega)$ 都是一列整体定义的光滑紧支函数的严格极限。其二，若 $U subset E$ 有界且关于某开球星形，则自然嵌入 $"BV"^A (U) arrow.r.hook L^1(U; V)$ 是紧算子。]

#proof[星形域上的结论由收缩磨光与有限秩 Taylor 部分、紧的截断 Smith 算子得到。对一般 Lipschitz 域，取由关于开球星形的有界子域组成的有限开覆盖，局部紧性经单位分解粘合为整体紧性。]

锥表示不等式连接了内部表示与边界行为：以 $x$ 为顶点、$v$ 为轴、高 $h$、张角比 $alpha$ 的截断开锥由形如 $x + t(y - x)$ 的点组成，其中 $0 < t <= 1$，$y$ 落在以 $x + h v$ 为心、半径 $alpha h$ 的球内；它是开集且不含顶点，由此得到逐点的 Smith 表示估计。

#theorem[边界迹定理][设 $A$ 为 $bb(C)$-椭圆一阶算子，$Omega subset bb(R)^d$ 为有界 Lipschitz 域。则存在连续线性算子
$ op("tr") : "BV"^A (Omega) -> L^1(partial Omega; V) , $
使它对光滑函数与古典的边界值一致，并且光滑函数的迹被其 $L^1$ 范数与全变差之和控制，常数只依赖于 $A$ 与 $Omega$。]

#proof[对光滑函数，把逐点的 Smith 锥表示不等式用于边界附近并积分，得到边界邻域上的定量估计；严格光滑稠密性使该估计沿逼近列传递到整个 $"BV"^A (Omega)$。]

最后考虑取消符号。设 $d >= 2$，$A$ 为 $E$ 上实椭圆且取消的齐次一阶符号。取单位向量 $nu$ 与 $w in ker(A(nu)^*)$，把 $E$ 分解为法向与切向超平面；切向卷积的导数衰减与超平面上的 Morrey 逼近给出沿取消方向的切片对偶估计，而取消性保证伴随符号的核沿单位球面张成 $W$，从而这些切片估计可以拼成整体估计。

#theorem[取消符号的 Sobolev 不等式][设 $E$ 的维数 $d >= 2$，$A$ 为实椭圆且取消的齐次一阶符号。则存在常数 $C > 0$，使对所有光滑紧支的 $u$ 与 $psi$，
$ norm(u)_(L^(d/(d-1))(E)) <= C norm(A(D)u)_(L^1(E)) , $
$ abs(integral_E lr(chevron.l u(x), psi(x) chevron.r) dif x) <= C norm(A(D)u)_(L^1(E)) norm(psi)_(L^d(E)) . $]

#proof[由 Mihlin 乘子的一致界构造截断的 Fourier 参数，得到对偶检验场的配对估计，再与切片估计结合；令截断尺度趋于零即得极限不等式。]

== 有限维 C⋆-代数的包含、遍历理论与极大张量幂

设 $A$ 为有限维含单位复 C⋆-代数。Wedderburn–Artin 定理给出等距 $*$-同构 $A tilde.eq plus.o.big_(i<l) M_(n_i)(bb(C))$，而 $A$ 的每个含单位 $*$-子代数自动范数闭，故有限维时代数包含与闭包含一致。

#theorem[理想的中心投影][$A$ 的每个双边理想 $J$ 由唯一的中心 $*$-投影 $p$ 生成：$x in J$ 当且仅当存在 $y in A$ 使 $x = p y$，等价于 $p x = x$。]

左理想与遗传子代数具有同样的投影刻画：每个左理想 $L$ 自动闭，并由唯一的 $*$-投影 $q$ 右生成，$x in L$ 当且仅当 $x = x q$；于是每个遗传 C⋆-子代数恰为唯一投影 $p$ 的角 $p A p$。对正泛函 $omega$，其左零理想 $N_omega = lr(\{ x : omega(x^* x) = 0 \})$ 是闭左理想，$p_omega = 1 - q_(N_omega)$ 是 $omega$ 的支撑投影：$omega(x p_omega) = omega(x)$，$omega(x^* x) = 0$ 当且仅当 $x p_omega = 0$，且 $omega$ 忠实当且仅当 $p_omega = 1$。正泛函满足 Cauchy–Schwarz 不等式 $norm(omega(y^* z))^2 <= op("Re") omega(y^* y) dot op("Re") omega(z^* z)$，而任何非平凡的有限维 $A$ 上都存在忠实态。

设 $B$ 为 $A$ 的含单位 $*$-子代数。条件期望是限制在 $B$ 上为恒等的酉完全正映射 $E : A -> B$。有限维时它总存在：对 $A$ 上任意忠实迹 $tau$，存在保 $tau$ 的条件期望；特别地总存在忠实的条件期望。忠实性有内在刻画：$E$ 忠实当且仅当对每个非零 $a$ 有 $0 < E(a^* a)$；在有限维情形，这又等价于 $E$ 具有有限右 Pimsner–Popa 拟基，而拟基存在时，Watatani 定理在相对换位子 $B' inter A subset.eq B$ 的条件下给出唯一性。

#definition[酉 Schwarz 映射][$bb(C)$-线性映射 $Phi : A -> A$ 称为酉 Schwarz 映射，若 $Phi(1) = 1$、保持正性，且对一切 $x$ 有 $Phi(x)^* Phi(x) <= Phi(x^* x)$。由 Kadison–Schwarz 不等式，酉完全正映射都是酉 Schwarz 映射。]

设 $Phi$ 保持忠实态 $phi$。在内积 $lr(chevron.l x, y chevron.r)_phi = phi(x^* y)$ 下 $Phi$ 是压缩，即 $phi(Phi(x)^* Phi(x)) <= phi(x^* x)$；其特征值都满足 $norm(mu) <= 1$，模为 $1$ 的特征值是半单的，并具有乘法刚性：若 $x in op("ker")(Phi - mu op("id"))$，则对一切 $y$ 有 $Phi(y x) = mu Phi(y) x$。不动点空间 $op("ker")(Phi - op("id"))$ 是含单位 $*$-子代数，而 Cesàro 平均 $frac(1, n) sum_(k=1)^n Phi^k(x)$ 依范数收敛到 $L^2(phi)$-正交投影。称 $Phi$ 遗传不可约，若 $Phi$-不变的遗传子代数只有 $0$ 与 $A$。此时 $Phi$-调和投影只有平凡者，$op("ker")(Phi - op("id")) = bb(C) 1$，对每个非零正元 $a$ 有 $sum_(k=1)^(op("dim") A) Phi^k(a)$ 可逆，且 $(op("id") + Phi)^(op("dim") A - 1)(a)$ 是单位；这些条件彼此等价。周边谱 $sigma(Phi) inter bb(T)$ 是 $bb(C)^times$ 的 $d$ 阶有限循环群，每个周边特征值有一维特征空间并由酉元张成。循环投影单位分解的周期整除 $d$，且周期 $d$ 的循环分割总存在。遍历二分断言：$Phi^k(x) -> phi(x) 1$ 对一切 $x$ 成立，当且仅当 $Phi$ 遗传不可约且 $sigma(Phi) inter bb(T) = lr(\{ 1 \})$。

#example[非交换信道][在 $M_2(bb(C))$ 上，交换退相干信道把 $T$ 送到 $lr(chevron.l e_1, T e_1 chevron.r) e_0 e_0^* + lr(chevron.l e_0, T e_0 chevron.r) e_1 e_1^*$，它以 $lr(\{ e_0 e_0^*, e_1 e_1^* \})$ 为周期 $2$ 的循环分割；严格退极化信道则把 $T$ 送到 $frac(1, 2) T + frac(1, 2) tau(T) 1$，其中 $tau$ 为归一化迹。]

转向张量幂。设 $D$ 为含单位复 C⋆-代数，$iota$ 为指标集。极大 C⋆-张量幂 $D^(times.o.big iota)$ 是由两两交换的 $D$ 的拷贝 $eta_i$ 生成的 C⋆-代数：到任意含单位 C⋆-代数 $E$ 的酉 $*$-同态，与两两交换的同态族 $iota -> op("Hom")(D, E)$ 一一对应。指标集的单射重排诱导等距同态，置换诱导自同构，并有典范同构 $D^(times.o.big (kappa times iota)) tilde.eq (D^(times.o.big iota))^(times.o.big kappa)$ 与 $D^(times.o.big (m k)) tilde.eq (D^(times.o.big m))^(times.o.big k)$。对态 $sigma in cal(K)(D)$，对称乘积态 $Pi_sigma^iota$ 满足 $Pi_sigma^iota(product_(i in s) eta_i(a_i)) = product_(i in s) sigma(a_i)$，因而在指标置换下不变。可数无穷情形 $D^(times.o.big infinity)$ 是有限幂沿前缀嵌入的 C⋆-归纳极限：这些嵌入在 $n >= 1$ 或 $D$ 非平凡时等距，其像的并范数稠密，且与相容的同态锥一一对应。对称态集合是弱 $*$ 紧凸集，而函数 $sigma mapsto Pi_sigma^infinity(x)$ 生成的 $*$-子代数在 $C(cal(K)(D), bb(C))$ 中依范数稠密。

#theorem[极大张量的量子 de Finetti 定理][每个置换对称态 $rho$ 都有 $cal(K)(D)$ 上唯一的正则 Borel 概率测度 $mu$，使 $rho(x) = integral_(cal(K)(D)) Pi_sigma^infinity(x) dif mu(sigma)$ 对一切 $x$ 成立；对称态集合的极值点恰为对称乘积态。]

最后考虑投影和代数。Kruglyak–Rabanovich–Samoilenko 递推由 $b_0 = 0$、$b_(l+1) = n d_l - b_l$、$d_0 = 1$、$d_(l+1) = (n-1) d_l - b_l$ 给出，并令 $x_l = b_l / d_l$；离散谱集为 $Lambda_3 = lr(\{ 3/2 \})$，而 $n >= 4$ 时 $Lambda_n = lr(\{ x_l : l in bb(N) \})$。$cal(P)_(n, x)$ 是由 $n$ 个两两正交的投影 $p_v$ 生成并满足 $sum_v p_v = x 1$ 的泛 C⋆-代数。反射函子把标量 $alpha > 1$ 的投影和族映为标量 $n - frac(alpha, alpha - 1)$ 的投影和族，其空间维数满足 $op("dim") cal(H)'' = (alpha - 1) op("dim") cal(H)'$；向上反射把 $y < n-1$ 映为 $1 + frac(1, n-1-y)$。两者往返酉等价，并与张量因子分解相容。

#corollary[投影和代数的分类][对 $n >= 3$ 与 $x in Lambda_n$，$cal(P)_(n, x)$ 等距 $*$-同构于某个 $M_(d_l)(bb(C))$，其不可约酉表示在酉等价下由标准模型唯一确定；例如 $cal(P)_(3, 3/2) tilde.eq M_2(bb(C))$，$cal(P)_(4, 4/3) tilde.eq M_3(bb(C))$。]

== 循环群上的离散 Cauchy 核与环形度量

设 $N >= 1$，记 $G = bb(Z) slash N bb(Z)$，并把 $u in G$ 的最小非负代表元记作 $overline(u)$。在 $G$ 上取离散拓扑与计数测度。$0$ 到 $u$ 的环形距离是 $op("min")(overline(u), N - overline(u))$，它给出 $G$ 上的实值距离
$ d(x, y) = op("min")(overline(x - y), N - overline(x - y)) $.

#definition[环形度量测度空间][距离 $d$ 满足三角不等式，故 $(G, d)$ 是度量空间（拟度量常数 $K = 1$）。配上计数测度后，它成为加倍的拟度量测度空间，加倍常数对每个 $N >= 1$ 都可一致地取为 $3$。]

加倍性来自计数测度：在环形度量下，球的大小只依赖于半径，而把半径加倍至多把一个球扩大为三个同样大的球，故常数 $3$ 对所有 $N$ 一致成立。这种空间是离散 Calderón–Zygmund 理论最自然的模型之一：平移不变性使卷积算子可以在 Fourier 侧逐频率地研究。

标准加法特征标 $"chi"(u) = op("exp")(2 pi i u / N)$ 把 $G$ 嵌入单位圆周，它与 $1$ 的偏差由环形距离精确控制。

#lemma[特征标的偏差][对每个 $u in G$ 有
$ norm(1 - "chi"(u)) = 2 op("sin")(frac(pi d(u, 0), N)) $,
从而
$ frac(4 d(u, 0), N) <= norm(1 - "chi"(u)) <= frac(2 pi d(u, 0), N) $.
此外对每个自然数 $k$ 有 $norm(1 - "chi"(k u)) <= k norm(1 - "chi"(u))$。]

#proof[第一个等式是弦长公式，上下界分别由 $op("sin") t >= 2 t slash pi$（$0 <= t <= pi slash 2$）与 $op("sin") t <= t$ 得到；最后一个不等式把 $1 - "chi"(k u)$ 分解为 $k$ 个因子 $1 - "chi"(u)$ 的伸缩和。]

上述偏差的平方倒数在远离原点的点上一致可和：若 $M >= 1$，则
$ sum_(d(u, 0) > M) d(u, 0)^(-2) <= 2 slash M $,
这是把满足 $d(u, 0) = j$ 的点成对计数后对 $j$ 作望远镜求和的结果。

#definition[离散 Cauchy 核][单极点核 $K : G -> bb(C)$ 在 $u = 0$ 处取 $0$，在 $u != 0$ 处取
$ K(u) = frac(1, N (1 - "chi"(u))) = frac(1, N (1 - op("exp")(2 pi i u slash N))) $.]

#theorem[Cauchy 核的谱][核 $K$ 自伴，即 $overline(K(-u)) = K(u)$。其离散 Fourier 变换可以精确算出：
$ cal(F) K (k) = frac(N - 1 - 2 overline(k), 2 N) $,
因而对所有 $k in G$ 都有 $norm(cal(F) K (k)) <= 1 slash 2$。]

#proof[自伴性由 $"chi"(-u) = overline("chi"(u))$ 得到。Fourier 系数的计算归结为有限几何级数求和：把 $1 slash (1 - "zeta")$ 写成 $(1 - overline("zeta")) slash norm(1 - "zeta")^2$，再与特征标的正交关系结合，即得所述公式；谱界则由 $0 <= overline(k) <= N - 1$ 推出。]

核 $K$ 在 $u = 0$ 处的奇性是人为截断的：当 $u$ 的代表元远小于 $N$ 时，由 $1 - op("exp")(2 pi i t) approx -2 pi i t$ 可见 $K(u)$ 与经典的核 $(2 pi i u)^(-1)$ 同阶，因此它是 Cauchy 核 $1 slash z$ 在循环群上的离散对应物。自伴性则说明它在对径方向上取值对称。

对标量核 $K$ 与取值于复向量空间 $E$ 的函数 $f$，定义循环卷积
$ (K * f)(x) = sum_(y in G) K(x - y) f(y) $.
卷积定理给出 $cal(F)(K * f)(k) = cal(F) K (k) cal(F) f (k)$。于是只要 $norm(cal(F) K (k)) <= C$ 对一切 $k$ 成立，Plancherel 等式就给出
$ sum_(x in G) norm((K * f)(x))^2 <= C^2 sum_(x in G) norm(f(x))^2 $.

#theorem[$L^2$ 有界性][设 $E$ 为复 Hilbert 空间，$f : G -> E$。则卷积算子 $T_K f = K * f$ 是 $ell^2(G; E)$ 上的连续线性算子，算子范数不超过 $1 slash 2$，其伴随是核 $u mapsto overline(K(-u))$ 的卷积算子。特别地，Cauchy 卷积算子 $C_N$ 自伴，且 $norm(C_N) <= 1 slash 2$。]

#proof[由卷积定理，$T_K$ 在 Fourier 侧是逐频率乘以 $cal(F) K (k)$，其范数即 $op("sup")_k norm(cal(F) K (k))$；伴随的核由 $overline(K(-u))$ 给出，自伴性则来自核 $K$ 本身的自伴性。]

#proposition[离散 Hörmander 条件][设 $r > 0$。若 $d(m, 0) < r$ 且 $d(u, 0) >= 2 r$，则逐点有
$ norm(K(u - m) - K(u)) <= frac(pi, 4) frac(d(m, 0), d(u, 0)^2) $,
并且
$ sum_(d(u, 0) >= 2 r) norm(K(u - m) - K(u)) <= pi slash 4 $.
常数 $pi slash 4$ 与 $N$ 及 $E$ 无关，因此算子值核 $(x, y) mapsto K(x - y) "id"_E$ 是指标 $alpha = 2$ 的离支撑 Calderón–Zygmund 核。]

#proof[把差写成 $frac("chi"(u - m) - "chi"(u), N (1 - "chi"(u - m)) (1 - "chi"(u)))$，再用特征标偏差的双边估计与环形距离的三角不等式；求和界则由上面的望远镜求和界给出。]

把核换成算子值函数 $K(x - y) "id"_E$，就得到取值于 $E$ 的函数上的卷积算子；上述逐点估计与求和估计对 $K$ 是标量的情形已经证明，因而对一切复 Hilbert 空间 $E$ 一致成立。指标 $alpha = 2$ 反映核在原点处按距离平方衰减，而常数不依赖于 $N$ 表明这一族算子在 $N -> infinity$ 时是一致有界的。

最后考虑频率区间上的投影。把低频部分与高频部分分开，是离散调和分析中的基本操作；在这里它可以由 Cauchy 卷积算子显式地表示出来。

#definition[频率区间投影][对 $0 <= a <= b < N$，令
$ P_(a, b) f = cal(F)^(-1)(k mapsto cases(cal(F) f (k) & "若" a <= overline(k) <= b, 0 & "否则")) $.]

#corollary[区间投影的恒等式][对 $0 <= a <= b < N$ 有
$ P_(a, b) f = frac(b - a + 1, N) f + M_a C_N M_(-a) f - M_(b + 1) C_N M_(-(b + 1)) f $,
其中 $M_a$ 是频率 $a$ 处的调制算子，$C_N$ 是 Cauchy 卷积算子。也就是说，区间投影是恒等算子的倍数与两个共轭形式的 Cauchy 卷积之差。]

== 尖锐 Hausdorff–Young 不等式、Hardy 不确定性原理与 Bessel–Hankel 变换

设 $E$ 为 $d$ 维实内积空间，赋以 Lebesgue 测度，$cal(F)$ 表示酉频率约定的 Fourier 变换。对 $1 <= p <= 2$，记 $q$ 为其共轭指数，$1/p + 1/q = 1$。Babenko–Beckner 常数由
$ A_p = lr(( frac(p^(1/p), q^(1/q)) ))^(1/2) quad (1 < p <= 2), quad A_1 = A_2 = 1 $
给出；它为正，满足 $A_p A_q = 1$，并且当 $1 < p < 2$ 时严格小于 $1$。

#theorem[Beckner 尖锐 Hausdorff–Young 不等式][
对任意 $f in L^p(E)$，有
$ norm(cal(F) f)_(L^q(E)) <= A_p^d norm(f)_(L^p(E)) , $
且 $cal(F)$ 作为 $L^p(E) -> L^q(E)$ 的算子范数恰为 $A_p^d$。
]

#proof[一维情形先在多项式乘以 Gauss 函数的测试函数上验证。Fourier 变换把 $m$ 次 Hermite–Gauss 函数映为自身的常数倍，于是问题化为高斯测度下的 Hermite 对偶不等式；离散一侧用 Rademacher 和与 Walsh 对称多项式，经 Krawtchouk 多项式在紧区间上一致收敛到 Hermite 多项式，再由 De Moivre–Laplace 极限定理过渡到高斯测度，最后由稠密性延拓到整个 $L^p(bb(R))$。高维情形按坐标分解并用张量积得到。]

等号由中心实 Gauss 函数取得：对任意 $a > 0$，$g_a (x) = e^(-a norm(x)^2)$ 使上述不等式取等。特别地，自对偶 Gauss 函数 $g(x) = e^(-pi norm(x)^2)$ 满足 $cal(F) g = g$ 与 $norm(g)_(L^r(E)) = r^(-d/(2r))$。反之，带相位的复 Gauss 函数 $e^(-(a + i beta) norm(x)^2)$（$beta != 0$，$1 <= p < 2$）严格次极值。

#theorem[Hardy 不确定性原理][
设 $a, b > 0$ 且 $a b >= pi^2$。若 $h : E -> bb(C)$ 满足
$ integral_E e^(2 a norm(x)^2) abs(h(x))^2 dif x < infinity, quad integral_E e^(2 b norm(xi)^2) abs(cal(F) h (xi))^2 dif xi < infinity, $
则 $h = 0$ 几乎处处。
]

阈值是尖锐的：$a b = pi^2$ 时 $e^(-a norm(x)^2)$ 给出非零的临界例子，而 $a b < pi^2$ 时存在连续的非零反例。$L^infinity$ 形式断言，若 $abs(h(x)) <= C e^(-a norm(x)^2)$ 且 $abs(cal(F) h (xi)) <= C e^(-b norm(xi)^2)$，则 $a b > pi^2$ 时 $h$ 几乎处处为零，临界等号情形仍由 Gauss 函数给出非零例子。

现在转向正象限上的 Bessel 几何。设 $alpha_j > -1$，Bessel 测度 $nu_alpha$ 由 $nu_alpha (dif x) = product_(j=1)^N x_j^(alpha_j) dif x_j$ 给出，支在 $(0, infinity)^N$ 上；一维时 $x^alpha dif x$ 的球体积有显式表达，并与 $r (y + r)^alpha$ 两侧可比，高维时与 $product_(j=1)^N r (y_j + r)^(alpha_j)$ 两侧可比。因此 $nu_alpha$ 是全局倍增测度，并满足齐次维数 $d(alpha) = sum_(j=1)^N max(1, alpha_j + 1)$ 的多项式倍增条件；该指数最优，任何更小的指数都不成立。其热核为各坐标一维核的乘积，一维核是
$ p_t (x, y) = frac(1, 2t) (x y)^(-(alpha-1)/2) I_((alpha-1)/2) lr((frac(x y, 2t))) e^(-(x^2+y^2)/(4t)) . $

#definition[Hankel 核][
一维酉 Hankel 核为 $tilde(phi)_alpha (z) = z^(-(alpha-1)/2) J_((alpha-1)/2) (z)$，在 $z = 0$ 处按连续性取值 $lr((2^((alpha-1)/2) Gamma((alpha+1)/2)))^(-1)$。高维核为各坐标核的乘积，相应的积分变换为 $(cal(H)_alpha f)(xi) = integral_0^infinity f(x) tilde(phi)_alpha (x xi) x^alpha dif x$。
]

未归一化的核与酉核相差因子 $2^((alpha-1)/2) Gamma((alpha+1)/2)$；在 $alpha = 0$ 时它等于 $sqrt(pi/2)$，相应的余弦变换把 $e^(-x^2/2)$ 的 $L^2$ 范数平方放大 $pi/2$ 倍，故这一归一化不可省略。

#theorem[Laguerre–Bessel 基与 Plancherel 定理][
设 $alpha > -1$。函数
$ ell_n^(alpha) (x) = sqrt(frac(2, Gamma((alpha+1)/2))) Q_n (x^2) e^(-x^2/2) $
构成 $L^2((0, infinity), nu_alpha)$ 的完备标准正交基，其中 $Q_n$ 为参数 $((alpha+1)/2, 1)$ 的标准正交 Laguerre 多项式；并且
$ integral_0^infinity ell_n^(alpha) (x) tilde(phi)_alpha (x xi) x^alpha dif x = (-1)^n ell_n^(alpha) (xi) . $
于是存在 $L^2$ 上的酉算子 $cal(H)_alpha$，以 $ell_n^(alpha)$ 为特征向量、特征值为 $(-1)^n$；它自伴、是对合并保持 $L^2$ 范数。乘积函数 $product_j ell_(n_j)^(alpha_j) (x_j)$ 给出高维结论，特征值为 $(-1)^(sum_j n_j)$。
]

#proof[代换 $u = x^2$ 把 Gamma 测度下的 Laguerre 基酉地搬运到 Bessel 测度，完备性随之转移；再把符号对角算子沿基延拓为 $L^2$ 上的酉算子。唯一性桥断言：至多指数增长的函数若与每个 $ell_n^(alpha)$ 的积分都同某个 $L^2$ 函数一致，则两者几乎处处相等，由此得到该算子与积分变换在 $L^1 inter L^2$ 上几乎处处一致。]

#theorem[Hankel 积分的逐点反演][
设 $0 <= alpha$，$f in L^1(nu_alpha) inter L^2(nu_alpha)$。则 $cal(H)_alpha f$ 在 $[0, infinity)$ 上连续，且 $cal(H)_alpha (cal(H)_alpha f) = f$ 几乎处处；若 $f$ 连续，则等式对每个 $x > 0$ 逐点成立。
]

对经典尺度 2 的变换 $tilde(cal(H))_nu g (k) = integral_0^infinity g(r) r^(nu+1) J_nu (2 k r) dif r$，当 $-1/2 <= nu$ 时有反演公式
$ 4 integral_0^infinity k tilde(cal(H))_nu g (k) J_nu (2 k r) dif k = g(r) r^nu . $
当 $-1/2 < nu$ 时，Sonine–Poisson–Abel 积分
$ integral_0^(r/pi) (1 - (pi xi / r)^2)^(nu - 1/2) cos(2 pi k xi) dif xi = frac(sqrt(pi) Gamma(nu + 1/2), 2 pi k^nu r^(nu-1)) J_nu (2 k r) $
给出从偶余弦变换恢复 $g(r)$ 的投影切片公式；端点 $nu = -1/2$ 时 Abel 核不可积。复参数的高斯 Hankel 积分
$ integral_0^infinity k^(nu+1) J_nu (r k) e^(-a k^2) dif k = frac(r^nu, (2 a)^(nu+1)) e^(-r^2/(4a)) $
在 $nu$ 的实部大于 $-1$ 且 $a$ 的实部为正时成立，它由 Poisson 积分表示及局部一致的多项式增长界保证可积；指数权重的相应公式及其变体同样成立，而实部等于 $-1$ 时公式失效。

== $Psi$-Hilfer 分数阶演算与缓变分数阶演算

设 $E$ 为实赋范空间，$a < b$。称 $Psi$ 为 $[a, b]$ 上的尺度函数，若 $Psi$ 在 $[a, b]$ 上属于 $C^1$、严格递增且 $Psi' > 0$。此时 $Psi$ 有 $C^1$ 逆 $Psi^{-1} : [Psi(a), Psi(b)] -> [a, b]$，它是把经典分数阶演算搬到一般尺度上的基本工具。

#definition[$Psi$-加权连续空间][
对 $gamma in bb(R)$，称 $h$ 属于 $C_(gamma; Psi)([a, b]; E)$，若存在 $[a, b]$ 上的连续函数 $g$，使得 $g(t) = (Psi(t) - Psi(a))^gamma h(t)$ 对一切 $t in (a, b]$ 成立。在该空间上取范数
$ norm(h)_(C_(gamma; Psi)[a, b]) = sup_(t in (a, b]) norm((Psi(t) - Psi(a))^gamma h(t)) . $
当 $E$ 为 Banach 空间时，这个空间是完备的。
]

对 $mu > 0$，左端 $Psi$-Riemann–Liouville 分数阶积分定义为
$ (I_(a^+)^(mu; Psi) h)(t) = frac(1, "Gamma"(mu)) integral_a^t (Psi(t) - Psi(eta))^(mu - 1) Psi'(eta) h(eta) dif eta , $
其中要求被积函数在 $(a, t)$ 上可积；并约定 $I_(a^+)^(0; Psi)$ 为恒等算子。

#theorem[$Psi$-Riemann–Liouville 积分的性质][
设 $E$ 为实 Banach 空间，$mu > 0$，$gamma < 1$。则 $I_(a^+)^(mu; Psi)$ 把 $C_(gamma; Psi)([a, b]; E)$ 映入自身，且
$ norm(I_(a^+)^(mu; Psi) h)_(C_(gamma; Psi)[a, b]) <= frac("Gamma"(1 - gamma), "Gamma"(1 - gamma + mu)) (Psi(b) - Psi(a))^mu norm(h)_(C_(gamma; Psi)[a, b]) . $
它还满足半群律 $I_(a^+)^(mu; Psi) I_(a^+)^(nu; Psi) = I_(a^+)^(mu + nu; Psi)$（$nu > 0$）；当 $gamma <= mu$ 时其值域落入 $C_(0; Psi)([a, b]; E)$，当 $gamma < mu$ 时 $I_(a^+)^(mu; Psi) h$ 在 $[a, b]$ 上连续。
]
#proof[
作变量替换 $s = Psi(eta)$，得到 $(I_(a^+)^(mu; Psi) h)(t) = (I_(Psi(a)^+)^mu (h compose Psi^(-1)))(Psi(t))$，于是各项结论化为经典 Riemann–Liouville 积分的相应结论；范数估计与半群律由经典的 Beta 函数计算给出。
]

设 $0 < mu < 1$，$0 <= nu <= 1$，并记 $rho = mu + nu(1 - mu)$。

#definition[$Psi$-Hilfer 分数阶导数][
令 $(cal(D)_Psi f)(t) = (Psi'(t))^(-1) f'(t)$。阶为 $mu$、型为 $nu$ 的左端 $Psi$-Hilfer 导数定义为
$ (D_(a^+)^(upright("H"); mu, nu; Psi) h)(t) = (I_(a^+)^(nu(1 - mu); Psi) (cal(D)_Psi (I_(a^+)^((1 - nu)(1 - mu); Psi) h)))(t) . $
]

相应的 Cauchy 问题要求在 $(a, b)$ 上导数等于 $f(t, y(t))$，并附带加权初值条件 $lim_(t -> a^+) (I_(a^+)^(1 - rho; Psi) y)(t) = y_a$；与之对应的 Volterra 方程为
$ y(t) = frac((Psi(t) - Psi(a))^(rho - 1), "Gamma"(rho)) y_a + (I_(a^+)^(mu; Psi) (t mapsto f(t, y(t))))(t), quad t in (a, b] . $
在加权 Hilfer 空间 $C_(1 - rho; Psi)^(mu, nu)([a, b]; E)$ 上，$I_(a^+)^(mu; Psi)$ 是该导数的左逆；对 $[a, b]$ 上的 $C^1$ 函数，它同时是右逆。

#theorem[Cauchy 问题与 Volterra 方程的等价性][
设 $y$ 属于加权 Hilfer 空间 $C_(1 - rho; Psi)^(mu, nu)([a, b]; E)$，函数 $t mapsto f(t, y(t))$ 属于 $C_(1 - rho; Psi)([a, b]; E)$，且 $I_(a^+)^(1 - rho; Psi) y$ 在 $(a, b)$ 上可微。则 $y$ 是上述 Cauchy 问题的解，当且仅当它满足上面的 Volterra 方程。
]
#proof[
对 $I_(a^+)^(1 - rho; Psi) y$ 求导，并利用 $rho = mu + nu(1 - mu)$ 把所得表达式写成初值项与 $I_(a^+)^(mu; Psi) f$ 之和；反向则由导数的定义与加权初值条件直接得到。
]

设 $Psi in C^n([a, b])$，$n >= 1$。记 $cal(D)_Psi^n$ 为 $cal(D)_Psi$ 的 $n$ 次迭代，并令 $D_(a^+)^(n, alpha; Psi) = cal(D)_Psi^n compose I_(a^+)^(n - alpha; Psi)$；一般阶 $nu > 0$ 的导数取 $n = floor(nu) + 1$。链式法则给出 $(cal(D)_Psi^n (g compose Psi))(t) = g^((n))(Psi(t))$，而变量替换把 $D_(a^+)^(n, alpha; Psi)$ 共轭到经典的高阶 Riemann–Liouville 导数。

#theorem[高阶导数的反演与核][
设 $n - 1 < alpha <= n$，$u$ 在 $[a, b]$ 上连续。则对 $t in (a, b)$ 有 $D_(a^+)^(n, alpha; Psi) (I_(a^+)^(alpha; Psi) u)(t) = u(t)$。方程 $D_(a^+)^(n, alpha; Psi) u = 0$ 在 $C_(n - alpha; Psi)([a, b]; E)$ 中的解恰为
$ u(t) = sum_(k=1)^n frac((Psi(t) - Psi(a))^(alpha - k), "Gamma"(alpha - k + 1)) v_k , quad v_k in E , $
而非齐次方程的解由同一组奇异核函数与 $I_(a^+)^(alpha; Psi) h$ 之和给出。
]
#proof[
前两条分别由经典 Riemann–Liouville 导数的反演公式，以及 $n$ 阶导数的核为次数小于 $n$ 的多项式这一事实经变量替换得到；非齐次情形再减去一个特解即可。
]

在右半直线上，阶为 $alpha > 0$ 的右侧广义积分由
$ (I_-^alpha f)(x) = frac(1, "Gamma"(alpha)) integral_x^infinity (t - x)^(alpha - 1) f(t) dif t $
给出，它与全直线上的左侧 Weyl 积分满足反射对偶 $(I_-^alpha (t mapsto f(-t)))(x) = (D_+^(-alpha) f)(-x)$。在 Banach 空间中，指数函数 $t mapsto e^(-c t) v$（$c > 0$）是这些算子的特征函数，例如 $(I_-^alpha (t mapsto e^(-c t) v))(x) = c^(-alpha) e^(-c x) v$；而非零常值函数不属于其可积性范围。缩放律表明：把 $f$ 换成 $t mapsto f(s t)$（$s > 0$）时，左侧积分与右侧广义积分都乘以 $s^(-alpha)$ 并把变元换成 $s x$，各阶导数则乘以相应的 $s^nu$ 或 $s^gamma$。

给定缓变参数 $lambda >= 0$，左端缓变积分定义为 $(I_(a^+)^(alpha, lambda) f)(x) = e^(-lambda x) (I_(a^+)^alpha (t mapsto e^(lambda t) f(t)))(x)$，右端积分、任意阶导数以及 Caputo 型导数按同样方式由指数函数共轭定义。

#theorem[缓变分数阶演算][
缓变算子与未缓变算子由指数共轭恒等式相联系。在 $[a, b]$ 上的连续函数类中，缓变积分满足半群律，且左侧反演对 $n - 1 < nu < n$ 的一切 $nu > 0$ 成立。在全直线上，当 $alpha > 0$、$lambda > 0$ 时，缓变 Weyl 积分在 $L^1(bb(R))$ 上是 Fourier 乘子算子，其乘子为 $(lambda + 2 pi upright("i") xi)^(-alpha)$；相应的缓变 Sobolev 范数与非齐次范数等价。
]
#proof[
指数共轭把缓变算子化归为未缓变算子，半群律与反演随之由经典结论得到；乘子公式由 $t^(alpha - 1) e^(-lambda t)$ 的积分算出，范数等价则是两个权函数相互控制的直接结果。
]

== 半 Fredholm 算子、Toeplitz 指标与单值延拓性质

设 $E$、$F$ 为赋范空间，$T colon E -> F$ 为连续线性算子。记 $alpha(T) = "dim" "ker" T$ 与 $beta(T) = "dim" (F / "ran" T)$，二者取值于 $bb(N) union {infinity}$，分别称为零化度与亏量。若 $T$ 的值域闭且核有限维，则称 $T$ 为上半 Fredholm 算子，记作 $T in Phi_+(E, F)$；若 $T$ 的值域闭且余维有限，记作 $T in tilde(Phi)_-(E, F)$。两个缺陷均有限时，$T$ 是 Fredholm 算子。

#definition[扩展指标][连续线性算子 $T colon E -> F$ 的扩展指标 $"ind"_("ext")(T)$ 定义如下：两个缺陷均有限时取整数指标 $alpha(T) - beta(T)$；核有限而 $beta(T) = infinity$ 时取 $-infinity$；核无限维而 $beta(T)$ 有限时取 $+infinity$；其余情形取 $0$。]

#theorem[伴随对偶与 Kato 稳定性][设 $E$、$F$ 为 Hilbert 空间。则 $T^* in Phi_+(F, E)$ 当且仅当 $T in Phi_-(E, F)$；若 $T$ 有闭值域，则 $"ind"_("ext")(T^*) = -"ind"_("ext")(T)$。此外存在 $epsilon > 0$，使满足 $norm(S - T) < epsilon$ 的任意 $S colon E -> F$ 仍具有闭的有限余维值域，且 $beta(S) <= beta(T)$、$"ind"_("ext")(S) = "ind"_("ext")(T)$。]

#proof[上半 Fredholm 性是范数开条件，核的维数在扰动下不会突然增大；亏量的单调性来自值域的包含关系，指标则由两侧缺陷的局部不变性得到。]

Peetre 判据给出了上半 Fredholm 性的先验估计形式：设 $E$ 为实或复 Banach 空间，$T colon E -> F$ 连续线性，$K colon E -> G$ 紧，若存在 $C > 0$ 使 $norm(x) <= C norm(T x) + norm(K x)$ 对一切 $x in E$ 成立，则 $T in Phi_+(E, F)$；该估计只需在稠密子集上验证，也可带两个紧误差算子与任意实系数。证明在于此估计表明 $T$ 模紧算子有下界，于是核有限维，且 $T$ 在商去核之后下有界，从而值域闭。

指标沿连续族不变：设 $X$ 为拓扑空间，$A colon X -> cal(L)(E, F)$ 连续，且每个 $A x$ 上半 Fredholm，则 $x |-> "ind"_("ext")(A x)$ 局部常值，因而在每个预连通子集上为常数。特别地，连续路径的两端有相同的扩展指标；若路径上某点是 Fredholm 算子，则另一端也是 Fredholm 算子且指标相同；若某点可逆，则另一端为指标 $0$ 的 Fredholm 算子。对闭的有限余维值域算子族以及 Hilbert 空间上的下半 Fredholm 算子族，结论同样成立。紧算子族的 Bochner 积分仍为紧算子。

若存在连续线性 $L colon F -> E$ 使 $L compose T = "id"_E$，则称 $T$ 左可逆，记作 $T in G_l(E, F)$；右可逆类似。可逆当且仅当同时左可逆与右可逆。在 Hilbert 空间上，左可逆等价于单射且值域闭，右可逆等价于满射，且 $T^* in G_l(F, E)$ 当且仅当 $T in G_r(E, F)$。上半 Fredholm 算子 $T$ 若满足 $"ind"_("ext")(T) <= 0$，则称为上半 Weyl 算子，这等价于 $alpha(T) <= beta(T)$。据此定义左谱 $sigma_l(T)$、上半 Fredholm 谱 $sigma_("SF"+)(T)$ 与上半 Weyl 谱 $sigma_("aw")(T)$，后两者分别由 $T - lambda I$ 不属于 $Phi_+(E, E)$、不属于上半 Weyl 算子来刻画。

若对每个闭的无限余维子空间 $N subset.eq F$ 都有 $"ran" T + N != F$，则称 $T colon E -> F$ 严格余奇异。严格余奇异性对取负、数乘与前复合封闭，零算子严格余奇异；Banach 空间上严格余奇异算子按算子范数构成闭集。若 $T$ 的 Banach 转置 $T'$ 严格奇异，则 $T$ 严格余奇异；特别地紧算子都是严格余奇异的，而 $l^1(bb(N))$ 上的恒等算子不是。转置还给出对偶：$T'$ 上半 Fredholm 当且仅当 $T$ 具有闭的有限余维值域，反之亦然；$T$ 是 Fredholm 算子当且仅当 $T'$ 是 Fredholm 算子，且当 $T$ 有闭值域时 $"ind"_("ext")(T') = -"ind"_("ext")(T)$。赋范空间称为超射影的，若每个闭的无限余维子空间都含于某个闭的无限余维子空间 $N$，而商空间 $X / N$ 仍含有闭的无限余维子空间；完备内积空间都是超射影的。

#theorem[Gohberg–Krein 指标公式][设 $a in C(bb(T), bb(C))$，$T_a$ 为 $H^2(bb(T))$ 上由连续符号 $a$ 诱导的 Toeplitz 算子。则 $T_a$ 是 Fredholm 算子当且仅当 $a$ 在 $bb(T)$ 上处处不为零；此时 $"ind"(T_a) = -"wind"(a)$，其中 $"wind"(a)$ 是 $a$ 绕 $0$ 的环绕数。]

#proof[符号映射 $a |-> T_a$ 在 Calkin 代数中诱导等距的星代数同态，其核由紧算子理想给出，故 Fredholm 性等价于 $a$ 的可逆性。又 $a$ 可整体分解为 $e_("wind"(a))$ 与一个连续指数之积，而单侧移位的指标为 $-1$。]

此外 $norm(T_a) = norm(a)_infinity$，连续符号由其 Toeplitz 算子唯一确定；半交换子 $T_a T_b - T_(a b)$ 总是紧的，而 $T_a$ 紧当且仅当 $a = 0$。本质谱满足 $sigma_("ess")(T_a) = a(bb(T))$，谱 $sigma(T_a)$ 是 $a(bb(T))$ 与 $bb(C) without a(bb(T))$ 中含 $0$ 的连通分支之并，Browder 谱与 $sigma(T_a)$ 重合。环绕数在连续符号的单位群上局部常值。例如 $e_1(t) = e^(2 pi i t)$ 给出指标 $-1$ 的 Fredholm 算子；$1 + e_1 / 2$ 给出指标 $0$ 的可逆算子；$1 - e_1$ 在 $0$ 处消失，其 Toeplitz 算子既非 Fredholm 也非紧。

设 $E$ 为复赋范空间，$T colon E -> E$。称 $T$ 在 $z_0 in bb(C)$ 处具有单值延拓性质，若存在 $r > 0$，使对任意开集 $V subset.eq B(z_0, r)$ 与任意 $E$-值解析函数 $f$，只要 $(T - mu I) f(mu) = 0$ 对一切 $mu in V$ 成立便有 $f = 0$；若该性质在每点成立，则称 $T$ 具有单值延拓性质。具有该性质的点构成开集，缺陷集是闭集并含于 Drazin 谱；若 $z_0$ 不是谱的聚点，或 $T - z_0 I$ 广义 Drazin 可逆，则 $T$ 在 $z_0$ 处具有该性质；该性质在拓扑线性共轭下保持。若 $T - z_0 I$ 的下降有限，则 $T$ 在 $z_0$ 处具有该性质当且仅当 $T - z_0 I$ 的上升有限。设 $E$ 为复 Banach 空间：若 $T - z_0 I$ 具有闭的有限余维值域且 $T$ 在 $z_0$ 处具有单值延拓性质，则 $"ind"_("ext")(T - z_0 I) <= 0$；若 $T - z_0 I$ 上半 Fredholm 且其转置 $T'$ 在 $z_0$ 处具有该性质，则 $"ind"_("ext")(T - z_0 I) >= 0$。

#theorem[Bottcher 的分裂定理][设 $A in C(bb(T), M_n(bb(C)))$ 可逆，$H_m(A)$ 为块 Toeplitz 算子 $T_A$ 的 $m$ 阶有限截断，并令 $K(A) = "dim" "ker" T_A + "dim" "ker" T_(tilde(A))$。则当 $r < K(A)$ 时，$H_m(A)$ 的第 $r$ 小奇异值趋于 $0$；当 $r >= K(A)$ 时，它趋于分裂算子 $T_A plus.o T_(tilde(A))$ 在 $H_n plus.o H_n$ 上的第 $r$ 小奇异值。]

#proof[将有限截断按两个边界分解为直和，再用奇异值的变分刻画比较两侧的子空间；核的维数给出恰好 $K(A)$ 个趋于零的模态，其余模态由分裂算子的下奇异值控制。]

== Gabor 分析：Wiener 融合空间、位移不变空间与多维框架

设 $d >= 1$，并令 $Q_n = n + [0, 1)^d$（$n in bb(Z)^d$）为 $bb(R)^d$ 按整数格点的单位立方体分割。

#definition[Wiener 融合空间][函数 $g in L^infinity(bb(R)^d)$ 称为属于 $W(L^infinity, ell^1)(bb(R)^d)$，若
$ sum_(n in bb(Z)^d) norm(g)_(L^infinity (Q_n)) < infinity. $
在一维情形记 $W_0 = C(bb(R)) inter W(L^infinity, ell^1)$。该空间对数乘、逐点加法、共轭、反射与正伸缩封闭，其元素均属于 $L^1(bb(R)^d)$；单位立方体的示性函数属于其中，而非零常数函数不属于。]

给定 $g : bb(R) -> bb(C)$ 与序列 $c : bb(Z) -> bb(C)$，定义合成级数
$ (c * g)(x) = sum_(n in bb(Z)) c_n g(x - n). $
对 $1 <= p <= infinity$，$V^p(g)$ 是所有形如 $c * g$ 且 $c in ell^p(bb(Z))$ 的函数所成的空间，$V^infinity(g)$ 相应地允许有界系数。

#theorem[整数位移的稳定性][设 $g in W_0$，$1 <= p <= infinity$。映射 $c mapsto c * g$ 是 $ell^p(bb(Z))$ 到 $L^p(bb(R))$ 的拓扑嵌入，当且仅当周期化 Fourier 变换 $(hat(g)(xi + n))_(n in bb(Z))$ 在 $[0, 1)$ 上每一点处都不恒为零。特别地，稳定性与指数无关：若它在某个 $p_0$ 处成立，则对所有 $p$ 成立；步长为 $b$ 的伸缩位移有相应的变体。]

#proof[把 $c * g$ 的 Fourier 变换写成 $hat(g)(xi) sum_n c_n e^(-2 pi i n xi)$，在每个单位区间上以 Wiener 类的 $ell^1$ 控制逐点估计，再对周期函数使用 $L^p$ 的周期 Parseval 论证；反向则取使周期化消失的频率附近的局部化序列。]

若 $g_1, g_2 in W(L^infinity, ell^1)$，则离散互相关序列
$ r mapsto integral_(bb(R)) overline(g_1(x + r)) g_2(x) dif x $
属于 $ell^1(bb(Z))$，并与平移后的 Fourier 变换的内积满足 Parseval–Fubini 型恒等式。借助多窗双正交对偶窗，系数可由积分 $c_m = integral f(x) h(x - m) dif x$ 恢复，此时对所有 $1 <= p <= infinity$ 同时有 $norm(c)_(ell^p) <= C norm(f)_(L^p)$，常数 $C$ 与 $p$ 无关。

对任意子集 $Lambda, Gamma subset bb(R)$，一般 Gabor 系统定义为
$ cal(G)(g, Lambda times Gamma) = lr(\{ M_gamma T_lambda g : (lambda, gamma) in Lambda times Gamma \}), $
其中 $T_lambda g(x) = g(x - lambda)$，$M_gamma g(x) = e^(2 pi i gamma x) g(x)$。框架性质在非零数乘、伸缩（时间集与频率集同时伸缩）、反射下保持；当 $g in L^1(bb(R)) inter L^2(bb(R))$ 时，Fourier 对偶表明 $cal(G)(g, Lambda, Gamma)$ 为框架当且仅当 $cal(G)(hat(g), Gamma, -Lambda)$ 为框架。格点情形 $alpha bb(Z) times beta bb(Z)$ 及其归一化都是这一概念的特例。窗 $g in W(L^infinity, ell^1)$ 在由有限多个整数陪集之并组成的时间集上总给出 Bessel 族。

#theorem[非格点框架的唯一性集][设 $g in W_0$ 生成 Gabor 框架 $cal(G)(g, Lambda times bb(Z))$。则对每个 $x_0 in bb(R)$，反射平移集 $-Lambda + x_0$ 是 $V^infinity(g)$ 的唯一性集：若有界序列 $c in ell^infinity(bb(Z))$ 满足
$ sum_(n in bb(Z)) c_n g(-lambda + x_0 - n) = 0 quad (lambda in Lambda), $
则 $c = 0$。]

#proof[在平移的基本域上作纤维化，把 Gabor 系数按调制指标求和，得到 Parseval 型恒等式；下框架界随即给出 $-Lambda + x_0$ 上以 $c$ 为系数的 $ell^2$ 采样不等式，迫使 $c$ 消失。]

Bessel 上界本身还限制时间集的疏密：若 $g$ 连续、非零且属于 $L^2(bb(R))$，而 $cal(G)(g, Lambda times bb(Z))$ 满足上界 $B$，则存在 $N$ 使 $op("card")(Lambda inter [y, y + 1]) <= N$ 对所有 $y in bb(R)$ 成立。例子方面，$1_([0, 1))$ 在 $bb(Z) times bb(Z)$ 上生成框架而在 $2 bb(Z) times bb(Z)$ 上不能；连续帐篷窗 $x mapsto max(0, 1 - 4 abs(x - 1/8))$ 在 $(1/4) bb(Z) times bb(Z)$ 上生成一般 Gabor 框架，其 $V^infinity$ 以每个 $-(1/4) bb(Z) + x_0$ 为唯一性集。

在 $bb(R)^d$ 上，平移 $T_t$ 与调制 $M_s$ 是 $L^2(bb(R)^d)$ 的酉算子，满足 Weyl 交换关系
$ T_t M_s = e^(-2 pi i lr(chevron.l s, t chevron.r)) M_s T_t, $
并在 Fourier 变换下互换角色；它们在 $0$ 处强连续。记 $cal(G)(g, T times S) = lr(\{ M_s T_t g : (t, s) in T times S \})$。

#theorem[多维标准正交基][设 $T, S subset bb(R)^d$。$cal(G)(g, T times S)$ 是 $L^2(bb(R)^d)$ 的标准正交基，当且仅当 $cal(G)(hat(g), S times (-T))$ 是标准正交基。此时 $norm(g)_(L^2) = 1$，$T$ 非空且一致离散，$S$ 可数，并且每个单位立方体中 $T$ 的点数有统一上界。]

单位立方体示性函数在 $T = S = bb(Z)^d$ 时给出标准正交基，在 $T = 2 bb(Z)^d$ 时不再成立。平面情形还有非周期的剪切平移集，它与 $bb(Z)^2$ 一起给出标准正交基，其周期向量张成的子空间是 $bb(R)^2$ 的真子空间。

短时 Fourier 变换 $V_g f(x, omega) = lr(chevron.l M_omega T_x g, f chevron.r)$ 在相空间上连续，并可写成 $V_g f(x, omega) = hat(f overline(T_x g))(omega)$；它满足相空间协变性与窗–信号交换的共轭关系。

#theorem[Moyal 恒等式与不可约性][对 $f_1, f_2, g_1, g_2 in L^2(bb(R)^d)$，
$ integral_(bb(R)^d times bb(R)^d) V_(g_1) f_1(z) overline(V_(g_2) f_2(z)) dif z = lr(chevron.l f_2, f_1 chevron.r) lr(chevron.l g_1, g_2 chevron.r). $
特别地 $norm(V_g f)_(L^2(bb(R)^d times bb(R)^d)) = norm(f) norm(g)$。此外，与所有对称时频位移 $rho(x, omega) = e^(-pi i lr(chevron.l x, omega chevron.r)) M_omega T_x$ 交换的有界线性算子必为恒等算子的数乘，酉算子情形下该数乘的模为 $1$。]

对每个辛矩阵 $S in "Sp"_(2d)(bb(R))$，存在酉算子 $U_S$，由伸缩、Fourier 变换与 chirp 乘法构造性地生成，使 $U_S rho(z) = rho(S z) U_S$ 对所有 $z in bb(R)^d times bb(R)^d$ 成立；这样的 $U_S$ 在相差模为 $1$ 的复常数意义下唯一，并满足射影同态律与射影求逆律。由此得到短时 Fourier 变换的辛协变公式
$ V_g f(S z) = e^(pi i (lr(chevron.l x, omega chevron.r) - lr(chevron.l (S z)_1, (S z)_2 chevron.r))) V_(U_S^(-1) g) (U_S^(-1) f)(z), $
以及 Gabor 框架的辛不变性：$cal(G)(g, cal(L))$ 是界为 $A, B$ 的框架当且仅当 $cal(G)(U_S g, S cal(L))$ 是。$U_S$ 为恒等算子的数乘当且仅当 $S = 1$。

#theorem[Walnut 多维 Gabor 框架定理][设 $g in W(L^infinity, ell^1)(bb(R)^d)$，$alpha > 0$。若存在 $a > 0$ 使
$ sum_(k in bb(Z)^d) norm(g(x - alpha k))^2 >= a $
对几乎处处的 $x in bb(R)^d$ 成立，则对每个 $beta > 0$，Gabor 系统 $cal(G)(g, alpha bb(Z)^d times beta bb(Z)^d)$ 是 $L^2(bb(R)^d)$ 的框架。]

#proof[先由 Wiener 条件得到沿任意格点的平移和的一致 $ell^1$ 控制，从而得到无条件 Bessel 上界；下界则由周期化平方窗的正下界经 Walnut 的求和与分解论证推出。]

下界假设不可去：$1_([0, 1)^d)$ 虽属于 Wiener 空间，但当 $alpha > 1$ 时，无论 $beta$ 如何选取都不生成框架。

== 矩阵分析工具与谱分割

设 $d$ 为有限指标集，本节矩阵均为 $d times d$ 的实矩阵或复矩阵，其上的序为 Loewner 序 $A <= B$。

#definition[伪逆、值域投影与外积和][
  矩阵 $A$ 的 Moore–Penrose 伪逆记作 $A^dagger$，$P_A = A A^dagger$ 是到 $A$ 的值域的正交投影。对有限向量族 $(v_i)_(i in I)$，外积和为 $S_v = sum_(i in I) v_i v_i^dagger$；对 $J subset.eq I$ 记 $S_(v,J) = sum_(i in J) v_i v_i^dagger$，并称 $v_i^dagger S_v^dagger v_i$ 为 $v_i$ 的杠杆分数。
]

伪逆关于实数是齐次的，值域投影在非零数乘下不变，$P_A$ 的迹等于 $A$ 的秩。外积和总是半正定的，关于指标集的包含单调，其值域恰为族中向量的线性张成；电阻网络的 Laplace 矩阵正是其活动边集上带电导权的外积和。

#lemma[Loewner 夹逼下的不变性][
  设 $A$、$B$ 厄米，$c A <= B <= C A$，其中 $0 < c <= C$。则 $A$ 与 $B$ 有相同的值域与相同的核，且 $P_A = P_B$；若 $A$、$B$ 半正定，则
  $ C^(-1) A^dagger <= B^dagger <= c^(-1) A^dagger. $
  特别地，若 $0 <= A <= B$ 且 $A$、$B$ 值域相同，则 $B^dagger <= A^dagger$。
]
#proof[
  夹逼的两端分别给出核的包含与值域的包含，反向包含由反向夹逼得到；伪逆在同值域的半正定矩阵上关于 Loewner 序反单调，分别与两端比较即得所述的界。
]

#theorem[杠杆分数恒等式][
  对任意有限向量族 $(v_i)_(i in I)$，
  $ sum_(i in I) v_i^dagger S_v^dagger v_i = op("rank")(S_v), quad 0 <= v_i^dagger S_v^dagger v_i <= 1, $
  且最后一个量等于 $0$ 当且仅当 $v_i = 0$。
]
#proof[
  左端是 $P_(S_v)$ 的迹；上界由 $v_i v_i^dagger <= S_v$ 以及广义 Schur 补的两个主元之间的对偶得到。
]

#theorem[Schatten–Hölder 不等式][
  设 $1 <= p, q, r$ 且 $1/p + 1/q = 1/r$，则 $norm(A B)_r <= norm(A)_p norm(B)_q$；当 $1/p + 1/q = 1$ 时还有 $abs(op("tr")(A B)) <= norm(A)_p norm(B)_q$。
]
#proof[
  由奇异值的乘积不等式与迹的 Hölder 不等式得到。
]

Schatten 范数的其余性质——与算子范数的两侧比较、合同界、指数加倍 $norm(A)_(2 r)^2 = norm(A^dagger A)_r$、关于 Loewner 序的单调性、关于指数的连续性以及与恒等矩阵的张量积缩放——都是它的直接推论。

#definition[广义 Schur 补与主主轴变换][
  对分块矩阵 $A = mat(delim: "(", A_(11), A_(12); A_(21), A_(22))$，其广义 Schur 补为 $A_(11) - A_(12) A_(22)^dagger A_(21)$，广义主主轴变换为
  $ mat(delim: "(", A_(11) - A_(12) A_(22)^dagger A_(21), A_(12) A_(22)^dagger; - A_(22)^dagger A_(21), A_(22)^dagger); $
  带符号的版本把左下块换成 $A_(22)^dagger A_(21)$、右下块换成 $-A_(22)^dagger$。
]

当 $A_(22)$ 与其伪逆可交换时，这一变换是 $A$ 的合同，并在二次型上等于先对第二块变量取极小所得的变分值，极小点集是一个仿射子空间。合同保持矩阵的虚部，因此虚部半正定的矩阵在变换下仍具有半正定的虚部。

#theorem[Albert 判据与主主轴变换的单调性][
  厄米分块矩阵 $A$ 半正定，当且仅当 $A_(22)$ 半正定、$op("ker") A_(22) subset.eq op("ker") A_(12)$、$op("ran") A_(21) subset.eq op("ran") A_(22)$ 且其广义 Schur 补半正定。对厄米矩阵 $A <= B$，以下条件等价：带符号主主轴变换满足 $op("PPT")(A) <= op("PPT")(B)$；$B_(22)^dagger <= A_(22)^dagger$；矩阵 $(1-t) A_(22) + t B_(22)$ 的秩在 $0 <= t <= 1$ 上恒定。
]
#proof[
  半正定判据是 Aitken 分块对角化的变分形式；单调性各条件的等价性来自伪逆差的 Schur 补恒等式，而秩条件刻画该伪逆差的符号。
]

双随机缩放提供了另一类工具。给定实方阵 $Y$，存在唯一的双随机矩阵 $S$ 形如 $S_(i j) = exp(Y_(i j) + alpha_i + beta_j)$，它是逐元素取指数后的矩阵在双随机矩阵多面体上的相对熵投影；$Y$ 上加行位势、列位势或常数不改变 $S$，$S$ 的元素严格为正，且 $S$ 关于 $Y$ 实解析。它在 $Y = 0$ 处的导数是双中心投影 $Pi Y Pi$，其中 $Pi$ 逐行逐列减去平均并加回全平均；逐行 softmax 再逐列 softmax 的一阶展开即由此得到。

谱分割的理论建立在混合特征多项式的实稳定性上。设 $S$ 厄米、$B_1, dots, B_m$ 半正定，则
$ mu_S[B_1, dots, B_m](x) = product_(i=1)^m (1 - partial_(z_i)) op("det")(x I - S + sum_i z_i B_i) |_(z=0) $
是首一实根多项式：行列式铅笔在上半平面的多圆盘上无零点，算子 $1 - partial_(z_i)$ 保持这一性质，再限制到实轴即可。实根多项式的凸组合若两两有公共交错子则仍为实根多项式，由此得到交错族的最大根不超过期望的最大根。

#theorem[谱分割定理][
  设 $B_i = sum_a p_i(a) v_(i,a) v_(i,a)^dagger$，其中 $p_i$ 为概率分布且 $sum_i B_i = I$。则存在一个正概率的选择 $a$ 使
  $ sum_i v_(i,a_i) v_(i,a_i)^dagger <= lambda_"max"(mu[B_1, dots, B_m]) I. $
  特别地，若 $sum_(i in I) v_i v_i^dagger = I$ 且 $norm(v_i)^2 <= alpha$，则对任意 $r >= 1$ 存在 $I$ 的两两不交分划 $T_1, dots, T_r$，使 $S_(v, T_j) <= (1/sqrt(r) + sqrt(alpha))^2 I$。
]
#proof[
  混合特征多项式是这些随机矩阵之和的特征多项式的期望，交错族的选择定理给出一个最大根不超过期望最大根的分支；各向同性情形再对行列式多项式沿坐标做保持实稳定性的移动，把最大根压到 $(1/sqrt(r) + sqrt(alpha))^2$ 以下。
]

作为特例，任意向量族都有二分，使两块的部分和外积和同时夹在 $(1/2 - 5 sqrt(alpha)) A$ 与 $(1/2 + 5 sqrt(alpha)) A$ 之间，其中 $A$ 为全族的外积和，$alpha$ 为最大杠杆分数；对电阻网络，这给出活动边的二分并保持 Laplace 矩阵的核。重复两块抽取可以对两个向量族同时保留谱下界，代价是样本量中的一个普适常数；$r >= 2$ 时标准正交基表明 $sqrt(alpha)$ 这一加性项不可去掉。

== 周期解的稳定性与延拓

设 $c>0$，$1<=k<=infinity$。记 $K(q)$ 为区间长度不超过 $2pi$ 时的一维最佳 Nagy–Talenti 常数：$q=infinity$ 时 $K(q)=frac(2,pi)$，$q<1$ 时 $K(q)=0$，$1<=q<infinity$ 时由伽马函数显式给出。

#definition[阻尼 Torres 稳定性集合][设 $m$ 为 $2pi$-周期函数。若 $m$ 在 $(0,2pi)$ 上几乎处处非负且在某个正测度集上严格为正，$m in L^k(0,2pi)$，并且 $norm(m)_(L^k(0,2pi)) < sigma(k,c)$，则称 $m in Omega_(k,c)$。阈值 $sigma(k,c)$ 在 $k=infinity$ 时等于 $frac(1+c^2,4)$，在 $k<=1$ 时等于 $max(frac(2,pi), c)$，其余情形为 $K(frac(2k,k-1))$。]

#theorem[Nagy–Talenti 不等式][设 $a<b$，$b-a<=2pi$，$1<=r<infinity$，$v$ 在 $[a,b]$ 上为 $C^1$ 且 $v(a)=v(b)=0$，则
$ K(r) (integral_a^b abs(v(t))^r dif t)^(2/r) <= integral_a^b abs(v'(t))^2 dif t. $]

取 $r=2$ 即得 Wirtinger 不等式 $frac(1,4) integral_a^b v^2 dif t <= integral_a^b (v')^2 dif t$；$r=infinity$ 时为逐点估计 $v(t)^2 <= frac(pi,2) integral_a^b (v')^2 dif t$，带阻尼的变体为 $c v(t)^2 <= integral_a^b ((v')^2 + frac(c^2,4) v^2) dif t$。若 $f in Omega_(k,c)$，而 $b$ 为连续 $2pi$-周期函数且几乎处处 $b<=f$，则存在连续严格正的 $2pi$-周期函数，在 $(0,2pi)$ 上几乎处处介于 $b$ 与 $f$ 之间。

#theorem[阻尼 Hill 方程的不共轭性与反极大值原理][设 $m in Omega_(k,c)$ 连续且处处严格为正，$q<=m$ 为连续 $2pi$-周期函数。则相应的阻尼 Dirichlet 二次型在任何长度不超过 $2pi$ 的区间上严格为正，方程 $u''+c u'+q u=0$ 在这样的区间上不共轭，其周期 $2pi$ 单值矩阵 $M$ 满足
$ abs(op("det") M)<1, quad 1+op("tr")M+op("det")M>0, quad 1-op("tr")M+op("det")M>0. $
此外，对任意连续 $2pi$-周期函数 $h$，方程 $u''+c u'+m u=h$ 有唯一的 $2pi$-周期解；当 $h$ 几乎处处非负且在正测度集上严格为正时，该解处处严格为正。]

#proof[把阻尼项作标准平移后，Dirichlet 二次型落入一维最佳 Sobolev 不等式的适用范围，严格正性随即给出不共轭性；单值矩阵的特征值条件由 $2 times 2$ 矩阵的 Schur–Cohn 判据读出。伴随方程的周期 Green 核处处严格为正，故反极大值原理成立。]

#theorem[平面 Schur–Cohn 二分][设 $M$ 为二阶实矩阵。若 $abs(op("det")M)<1$ 且 $abs(op("tr")M)<1+op("det")M$，则存在对称正定矩阵 $P$ 与 $theta in (0,1)$，使 $M$ 关于范数 $norm(v)_P=sqrt(lr(chevron.l v, P v chevron.r))$ 为严格压缩；若 $1+op("tr")M+op("det")M<0$ 或 $1-op("tr")M+op("det")M<0$，则 $M$ 有模大于 $1$ 的实特征值。]

记 $tau=op("tr")M$，$Delta=op("det")M$。显式矩阵 $tilde(P)=(1+Delta-tau^2(1-Delta))I+(1+Delta)M^T M-tau Delta(M^T+M)$ 满足离散 Lyapunov 恒等式 $tilde(P)-M^T tilde(P) M=(1-Delta)((1+Delta)^2-tau^2)I$，并在上述三角形内部对称正定。对赋范空间上的非自治方程 $x'(t)=f(t,x(t))$，可在 $[t_0,infinity)$ 上定义轨道稳定与局部渐近稳定；二者在线性同胚的共轭与时间平移下不变，并在自治情形下化为常值平衡点的通常定义。

#theorem[平面 Poincaré 轨道稳定性][设 $f(t,x)$ 关于 $t$ 以 $T$ 为周期并关于 $(t,x)$ 为 $C^1$，$x^*$ 为 $T$-周期解，其变分单值矩阵 $M$ 满足 $abs(op("det")M)<1$ 与 $abs(op("tr")M)<1+op("det")M$。则 $x^*$ 轨道渐近稳定；若 $1+op("tr")M+op("det")M<0$ 或 $1-op("tr")M+op("det")M<0$，则 $x^*$ 不稳定。]

#proof[在周期轨道附近作管状截断延拓，使流映射的整体导数等于变分单值矩阵；Schur–Cohn 二分给出 Poincaré 映射在适当范数下的压缩性或沿特征方向的增长，再由标准的轨道稳定性判据得出结论。]

实解析情形下，若 $op("det")(M_0-I)!=0$，隐函数定理给出从 $T$-周期解出发的实解析周期延拓分支，且 Schur–Cohn 稳定性沿该分支保持。旋转生成元 $lambda J$ 的周期 $2pi$ 单值矩阵为转角 $2pi lambda$ 的旋转矩阵，故非共振条件等价于 $lambda$ 不为整数。由此可得阻尼 Duffing 方程在边界条件与单侧斜率条件下的极小、极大周期解及其渐近稳定性，以及非自治扰动平面 Lyapunov 系统在 $2lambda$ 不为整数时的局部唯一解析周期分支和分支上的稳定性。对可公度周期快振荡扰动，近恒等变换 $z=y+u_k(t,y)$ 的校正项及其导数均有 $O(1/k)$ 的一致界，平均化后的周期解保持轨道渐近稳定。

#example[锐性见证][无阻尼方程 $u''+frac(1,4)u=0$ 的解 $u(t)=sin(t/2)$ 在相距 $2pi$ 的两点处为零，说明长度 $2pi$ 的界不可放宽。若快振荡频率与周期不可公度，例如 $omega_0=sqrt(2)$、$T=2pi$，则系统 $x'=(-x_1+cos(k sqrt(2) t), -x_2)$ 对任何 $k>=1$ 都没有 $2pi$-周期解。]

== 一阶算子的有界变差与算子 Sobolev 空间

设 $E$、$V$、$W$ 为有限维实内积空间，$Omega subset E$ 为开集，$mu$ 为 $E$ 上的测度，$A : E -> cal(L)(V, W)$ 为常系数一阶齐次符号，它把频率 $xi$ 送到线性映射 $A xi : V -> W$。记 $A^dagger$ 为形式伴随符号 $xi |-> (A xi)^*$。对局部可积的 $u : E -> V$，变差由光滑紧支测试场来定义。

#definition[$A$-全变差与 $"BV"^A$][
定义
$ |A u|(Omega) = op("sup")_phi integral_Omega chevron.l u(x), A^dagger(D) phi(x) chevron.r dif mu(x), $
其中上确界取遍 $cal(D)^1(Omega, W)$ 中处处满足 $norm(phi) <= 1$ 的测试场。若 $u in L^1(Omega; V)$ 且 $|A u|(Omega) < infinity$，则称 $u in "BV"^A(Omega)$，并赋予范数 $norm(u)_(L^1(Omega)) + |A u|(Omega)$。
]

若 $g in L^1_"loc"(Omega; W)$ 对每个测试场 $phi$ 满足
$ integral_Omega chevron.l u, A^dagger(D) phi chevron.r dif mu = - integral_Omega chevron.l g, phi chevron.r dif mu, $
则称 $g$ 为 $u$ 的弱 $A$-导数，记作 $A(D)u = g$。当 $mu$ 是加性 Haar 测度时，变差有显式公式 $|A u|(Omega) = integral_Omega norm(g) dif mu$，它与弱 Fréchet 导数的概念相容。

#lemma[下半连续性与核不变性][
若 $u_n -> u$ 在 $L^1_"loc"(Omega)$ 中收敛，则 $|A u|(Omega) <= op("liminf")_n |A u_n|(Omega)$。若 $P$ 是 $A(D)P = 0$ 的 $C^1$ 解，则对任意局部可积的 $u$ 有 $|A(u+P)|(Omega) = |A u|(Omega)$；特别地 $|A P|(Omega) = 0$。磨光不增加变差，全空间上的磨光按变差意义收敛。
]
#proof[下半连续性由测试场集合的固定性与积分的连续性直接得到；核不变性是 $A^dagger(D)$ 与 $A(D)$ 形式对偶的直接后果。]

#theorem[导数测度的存在性与全变差恒等式][
设 $u in "BV"^A(Omega)$。则存在取值于 $W$ 的有限变差向量测度 $m$，使
$ integral_Omega chevron.l u, A^dagger(D) phi chevron.r dif mu = - integral_Omega chevron.l phi, dif m chevron.r $
对每个测试场 $phi$ 成立，且这样的 $m$ 唯一。对任意开集 $U subset Omega$ 有 $abs(m)(U) = |A u|(U)$，因此 $m = 0$ 当且仅当 $|A u|(Omega) = 0$。
]
#proof[把 $phi |-> - integral chevron.l u, A^dagger(D) phi chevron.r dif mu$ 看作连续紧支函数空间上范数不超过 $|A u|(Omega)$ 的线性泛函，应用 Riesz–Markov–Kakutani 定理得到 $m$；唯一性来自测试场的稠密性，恒等式由用范数不超过一的测试场逼近开集的特征函数得到。]

#theorem[$\bb(C)$-椭圆性的刻画][
把 $A$ 复线性延拓到复化空间，得到复符号 $A_(bb(C))$。称 $A$ 为 $\bb(C)$-椭圆的，若对每个非零复频率 $xi$，映射 $A_(bb(C))(xi)$ 为单射。记 $N(A)$ 为 $A(D)$ 在全空间上的分布核，$P(A)$ 为满足 $A(D)P = 0$ 的多项式映射空间。则以下三条等价：$A$ 为 $\bb(C)$-椭圆的；$N(A)$ 有限维；存在与区域无关的次数上界 $l$，使 $N(A)$ 中每个分布在任意非空连通开集上都是次数不超过 $l$ 的多项式。特别地，$P(A)$ 与 $N(A)$ 在非空连通开集上线性同构。
]
#proof[若 $A$ 为 $\bb(C)$-椭圆的，则分布解的 Fourier 变换支集只能是原点，因而解为多项式，次数上界由符号在单位球面上的下界估计给出；反向由非零频率处的平面波与光滑截断构造出无限维核。]

满梯度符号在任意维数上都是 $\bb(C)$-椭圆的，无迹对称梯度符号在维数 $>= 3$ 时是 $\bb(C)$-椭圆的，而在维数 $2$ 时不是；二维 Cauchy–Riemann 型符号是实椭圆的，但既非 $\bb(C)$-椭圆也不消去。维数 $>= 2$ 时，$\bb(C)$-椭圆符号自动是消去符号。

#theorem[紧嵌入、迹与算子 Sobolev 空间][
设 $Omega subset bb(R)^d$ 为有界 Lipschitz 区域。
+ 若 $A$ 为 $\bb(C)$-椭圆的，则包含映射 $"BV"^A(Omega) arrow.r.hook L^1(Omega)$ 是紧算子。
+ 存在有界线性迹算子 $"BV"^A(Omega) -> L^1(partial Omega; V)$，它在连续函数上与边界值一致，并对严格收敛连续。对 $u in "BV"^A(Omega)$，零延拓满足
$ |A(1_Omega u)|(bb(R)^d) = |A u|(Omega) + integral_(partial Omega) norm(A[nu](tr u)) dif sigma. $
+ 对 $1 < p < infinity$ 有 $W^{A,p}(Omega) arrow.r.hook W^{1,p}(Omega)$，且 $W^{A,p}(Omega) arrow.r.hook L^p(Omega)$ 紧；$d = 1$ 时对任意椭圆符号结论同样成立。
]
#proof[紧性由全变差的一致有界、$L^1$ 弱紧性与 $\bb(C)$-椭圆性带来的磨光逼近得到；迹算子先在光滑函数上定义，再用严格稠密性延拓；Korn 型嵌入由坐标提升与 Rellich–Kondrachov 紧性给出。]

#remark[极限 Sobolev 不等式与尖锐性][
若 $A$ 实椭圆且消去、$d >= 2$，则对光滑紧支函数有 $norm(u)_(L^(d/(d-1))) <= C norm(A(D)u)_(L^1)$；对 $\bb(C)$-椭圆符号，该估计在任意 $d >= 1$ 上成立。椭圆性不可去：零符号虽消去却给不出任何此类界；消去性也不可去：二维 Cauchy–Riemann 符号实椭圆但不满足 $L^1$ 估计。
]

== Orlicz 空间、对偶与一维 Orlicz–Sobolev 空间

设 $(alpha, cal(A), mu)$ 为测度空间，$E$ 为实赋范空间，$Phi : bb(R) -> bb(R)$ 为实 $N$-函数，即凸、偶、在原点取零，并满足 $Phi(t)/t -> 0$（$t -> 0^+$）与 $Phi(t)/t -> infinity$（$t -> infinity$）。记 $Psi$ 为 $Phi$ 的余函数，则 Legendre–Fenchel 双共轭给出 $Psi$ 的余函数恰为 $Phi$。

#definition[Bochner–Orlicz 空间与 Morse–Transue 子空间][
Bochner–Orlicz 空间 $L^Phi(mu; E)$ 是 $alpha -> E$ 的 $mu$-几乎处处等价类中使 Luxemburg 范数
$ norm(f)_(L^Phi) = op("inf") lr(\{ lambda > 0 | integral_alpha Phi(norm(f)/lambda) dif mu <= 1 \}) $
有限者，它在数乘与加法下成为赋范向量空间。记 $E^Phi(mu)$ 为由有限测度可测集上的常值示性函数 $c 1_s$ 的线性张成在范数下取闭包得到的闭子空间。
]

空间 $L^Phi(mu; E)$ 无条件地完备：任何 Cauchy 列都收敛且极限仍在空间中，这里不需要 $"Delta"_2$ 条件。若 $mu$ 与 $E$ 可分，则 $E^Phi(mu)$ 可分。若 $Phi$ 满足全局 $"Delta"_2$ 条件且 $mu$ 为 $sigma$-有限，则 $E^Phi(mu) = L^Phi(mu)$，从而整个空间可分；反之在直线上的 Lebesgue 测度下常函数 $1$ 一般不属于 $L^Phi$，说明无 $"Delta"_2$ 时两者确有区别。

#theorem[Orlicz 对偶与弱\* 紧性][
配对 $chevron.l u, v chevron.r = integral chevron.l u(x), v(x) chevron.r dif mu$ 是连续双线性映射 $L^Phi(mu; E) times L^Psi(mu; E) -> bb(R)$，且在 $sigma$-有限测度空间上它限制到 $E^Psi(mu)$ 上是单射。进一步，$E^Psi(mu)$ 上每个连续线性泛函都由某个 $u in L^Phi(mu; E)$ 唯一表示，即 $(E^Psi(mu))^* tilde.equiv L^Phi(mu; E)$，此处不需要 $"Delta"_2$。$L^Phi(mu; E)$ 中任一范数有界序列都有弱\* 收敛子列；模 $integral Phi(norm(f_n)) dif mu$ 关于几乎处处收敛与弱\* 收敛均下半连续，Luxemburg 范数亦然。
]
#proof[表示定理由 Young 不等式给出范数控制，再以截断与可数可加性构造代表元；下半连续性由 Fatou 引理与对偶配对的逐点极限得到。]

#theorem[齐次 Orlicz–Sobolev 空间与 Donaldson–Trudinger 嵌入][
设 $E$ 为 $N$ 维实内积空间，$mu$ 为其上的加性 Haar 测度，$N >= 2$，且 $Phi$ 的增长介于指数 $ell$ 与 $m$ 之间（$1 <= ell <= m < N$）。令 $D^{1,Phi}(E)$ 为测试函数梯度在 $L^Phi(mu; E)$ 中的闭包。则存在只依赖 $E$ 与 $mu$ 的常数 $C$，使每个测试函数 $phi in cal(D)(E)$ 满足
$ integral_E Phi_*(abs(phi)/C) dif mu <= integral_E Phi(norm(nabla phi)) dif mu, $
其中 $Phi_*$ 为 $Phi$ 的 Sobolev 共轭函数；恒等映射 $phi |-> phi$ 延拓为连续线性嵌入 $D^{1,Phi}(E) arrow.r.hook L^{Phi_*}(mu)$，该嵌入是单射，且 $D^{1,Phi}(E)$ 的每个元素恰为其像的弱 Fréchet 梯度。
]
#proof[对测试函数用分层表示与 Young 不等式得到模估计，再由稠密性延拓到闭包；弱梯度的识别由测试函数上的分部积分与极限的唯一性得到。]

#theorem[一维区间上的 Orlicz–Sobolev 空间][
设 $a < b$。$W^{1,Phi}((a,b); E)$ 是 $L^Phi((a,b); E) times L^Phi((a,b); E)$ 中满足 $u$ 以 $u'$ 为弱导数的元素对 $(u,u')$ 构成的闭子空间，此结论不需要 $"Delta"_2$。每个元素有 $[a,b]$ 上的连续代表 $tilde(u)$，并有显式连续模：取 $omega(delta) = 2 / Psi^(-1)(delta^(-1))$，则
$ norm(tilde(u)(s) - tilde(u)(t)) <= omega(abs(s - t)) norm(u')_(L^Phi). $
特别地，当 $a < b$ 时 $norm(tilde(u))_sup$ 有显式上界。
]
#proof[闭性由弱导数定义的线性性与 Luxemburg 范数的完备性得到；连续代表由基本定理的积分表示给出，模估计来自 $integral_s^t u'$ 的模控制与 $Phi$ 的余函数。]

#theorem[紧区间与全直线上的紧性][
设 $(u_n,u_n')$ 在 $W^{1,Phi}((a,b); E)$ 中范数有界。则存在子列，使 $u_n$ 在 $[a,b]$ 上一致收敛、$u_n'$ 弱\* 收敛，并且极限仍属于 $W^{1,Phi}((a,b); E)$。在全直线上，若局部 $W^{1,Phi}$ 范数一致有界，则由对角线法得到同样的结论。弱\* 收敛可传递到可测子集，子集上的模下半连续性亦成立。
]
#proof[由显式连续模得到等度连续性，再结合范数有界与弱\* 序列紧性应用 Arzelà–Ascoli 定理；极限仍满足弱导数关系由弱\* 极限与测试函数的配对取极限得到。]

#remark[非空性与失效情形][
阶跃函数在 $(a,b)$ 上不弱可微，因此不属于 $W^{1,Phi}((a,b))$；非零常值函数满足局部 Orlicz–Sobolev 条件，时间平移、时间反射与在公共点处取值相同的两条曲线的拼接都保持这一条件。区间连续模在单位步长处严格为正。
]

== 径向 $p$-Laplace 演算、Schwarz 对称化与 Moser–Trudinger 不等式

设 $n >= 1$，$B_R = B(0,R) subset bb(R)^n$。径向函数 $x |-> g(norm(x))$ 在球上可积当且仅当 $r |-> r^(n-1) g(r)$ 在 $(0,R)$ 上可积，因而球与环域上的积分化为带权的一维积分；一般的可积函数按极坐标分解为单位球面上的积分与径向积分的累次积分。这一分解是本节所有径向构造的基础。

#definition[超临界球 Green 函数与截断对数函数][
设 $0 < n < p < infinity$，$R > 0$。径向轮廓 $g_(n,p,R)(r) = 1 - (r/R)^((p-n)/(p-1))$ 给出 $u_R in W_0^{1,p}(B_R)$，其 $p$-Dirichlet 能量为
$ cal(E)_(n,p,R) = n omega_n ((p-n)/(p-1))^(p-1) R^(n-p). $
当 $p = n$ 时，取 $0 < delta < R$，定义截断对数轮廓：$m_(delta,R)(r) = 1$ 若 $r <= delta$，$m_(delta,R)(r) = op("log")(R/r) / op("log")(R/delta)$ 若 $r > delta$；相应的 $u_(delta,R) in W_0^{1,n}(B_R)$。
]

径向构造的另一半是 $W_0^{1,p}(B_R)$ 中函数的通用生成法：若轮廓 $f$ 在 $[0,R]$ 上 Lipschitz 且在 $R$ 处取零，则 $x |-> f(norm(x))$ 给出 $W_0^{1,p}(B_R)$ 中的元素，其梯度几乎处处为 $f'(norm(x)) x / norm(x)$，能量精确地等于 $omega_(n-1) integral_0^R abs(f'(r))^p r^(n-1) dif r$；若轮廓仅在原点带奇性但在 $(0,R]$ 上连续、属于相应的一维加权 Sobolev 空间，同样的结论仍然成立。链式法则只在远离原点处使用，因此奇性不影响几乎处处的陈述。

#theorem[球 Green 函数的弱 Dirac 恒等式与尖锐逐点界][
对每个 $phi in C_c^infinity(B_R)$ 有
$ integral_(B_R) norm(nabla u_R)^(p-2) chevron.l nabla u_R, nabla phi chevron.r dif x = cal(E)_(n,p,R) phi(0). $
从而 $abs(phi(0)) <= cal(E)_(n,p,R)^(-1/p) norm(nabla phi)_(L^p(B_R))$，且该常数是尖锐的。临界情形下 $integral_(B_R) norm(nabla u_(delta,R))^n dif x = n omega_n (op("log")(R/delta))^(1-n)$。
]
#proof[在球面上直接计算通量 $norm(nabla u_R)^(p-2) nabla u_R$ 为常向量场，对 $B_R without B_epsilon$ 用散度定理再令 $epsilon -> 0$；逐点界由代入 $phi$ 并用 Hölder 不等式得到，尖锐性由 Green 函数本身达到。]

#theorem[Pólya–Szegő 不等式][
设 $E$ 为有限维实内积空间，$mu$ 为加性 Haar 测度，$1 < p < infinity$，$Omega subset E$ 为有界开集。对 $u in W_0^{1,p}(Omega)$，其 Schwarz 对称化 $u^*$ 属于 $W_0^{1,p}(Omega^*)$，其中 $Omega^*$ 是与 $Omega$ 等测度的球，并且
$ norm(nabla u^*)_(L^p(Omega^*)) <= norm(nabla u)_(L^p(Omega)). $
同时对每个 $q in [0,infinity]$ 有 $norm(u^*)_(L^q) = norm(u)_(L^q)$，对任意可测函数 $F$ 有 $integral_(Omega^*) F(abs(u^*)) dif mu = integral_Omega F(abs(u)) dif mu$。
]
#proof[先对非负 Lipschitz 紧支函数用 Riesz 重排不等式与差商得到梯度估计，再由稠密性延拓到 $W_0^{1,p}$；$L^q$ 范数与更一般积分的保持来自水平集测度的保持。]

#theorem[尖锐次临界 Moser–Trudinger 不等式][
设 $n >= 2$，$Omega subset bb(R)^n$ 为有界开集，$alpha_n = n (n omega_n)^(1/(n-1))$。若 $0 <= beta < alpha_n$ 且 $u in W_0^{1,n}(Omega)$ 满足 $norm(nabla u)_(L^n) <= 1$，则 $x |-> op("exp")(beta abs(u(x))^(n/(n-1)))$ 在 $Omega$ 上可积并有一致上界。特别地，$n = 2$ 时临界指数为 $4 pi$；若 $Phi$ 具有次临界指数增长，则相应的 $Phi(abs(u)^n)$ 亦可积，并可得到 Vitali 型的收敛定理。
]
#proof[将 $u$ 换成其 Schwarz 对称化，用 Pólya–Szegő 不等式化为径向函数；再把径向积分化为一维积分并用带权的 Hölder 估计，最后由 Fatou 引理得到次临界指数的结论。]

上述结果在最简单的情形中都可以直接验证。维数 $1$、$p = 2$、$R = 1$ 时，超临界 Green 函数退化为帐篷函数 $1 - abs(x)$，其 Dirichlet 能量恰为 $2$；维数 $2$ 的单位圆盘上取内半径 $delta = e^(-1)$，截断对数函数的能量等于 $2 pi$。这些例子说明常数中的体积因子 $omega_n$ 与对数因子不可略去，也说明 $p > n$ 时 Green 函数在原点处的 Dirac 型奇性是真实的。

#theorem[热核刻画与 $D_0^{1,2}$ 提升][
设 $K_s$ 为 Euclid 热核。对 $u in W^{1,2}(E)$ 有
$ frac(1, s) lr(( integral u^2 - chevron.l u, K_s * u chevron.r )) <= integral norm(D u)^2; $
反之，若 $v in L^2(E)$ 使该量对充分小的 $s$ 一致有界，则 $v$ 有 $L^2$ 弱梯度。当 $d > 2$ 时，若 $v in L^{2^*}(bb(R)^d)$ 有 $L^2$ 弱梯度，则它有唯一的提升 $V in D_0^{1,2}(bb(R)^d)$，且 $norm(V)^2 = integral norm(D)^2$；截断 $(f-epsilon)_+$ 平方可积、弱梯度能量不超过 $norm(f)^2$，并在 $L^{2^*}$ 中趋于 $f$。
]
#proof[上界由二次差恒等式与二阶矩公式得到；反向由有界泛函的弱紧性取出弱梯度；提升的存在性由 Sobolev 嵌入与范数下半连续性给出。]

== Bessel 函数的 Chebyshev 展开、Hankel 渐近与零点理论

记 $J_nu$ 为第一类 Bessel 函数，$j_(nu,k)$ 为其正零点，$j'_(n,k)$ 为 $J_n'$ 的正零点。本节汇集三类结果：Wimp 的 Chebyshev 展开、Hankel 渐近展开的定量余项，以及零点与 Hermite 基数插值。

#definition[Wimp 系数与 Hankel 部分和][
对 $m, ell in bb(N)$，令 $epsilon_ell = 1$（$ell = 0$）或 $epsilon_ell = 2$（$ell >= 1$）。Wimp 的偶数阶系数为 $a_(m,ell)(x) = epsilon_ell J_(m+ell)(x/2) J_(m-ell)(x/2)$，奇数阶系数为 $b_(m,ell)(x) = 2 J_(m+ell+1)(x/2) J_(m-ell)(x/2)$。对阶 $nu$ 与截断长度 $K$，Hankel 渐近部分和为 $S_K(nu,x) = sum_(k=0)^(K-1) i^k a_k(nu) x^(-k)$，余项为 $E_K(nu,x) = J_nu(x) - sqrt(2/(pi x)) op("Re")(e^(i chi(nu,x)) S_K(nu,x))$。
]

#theorem[Wimp 的 Chebyshev 展开][
对每个 $m in bb(N)$、$x in bb(R)$ 与 $y in [-1,1]$ 有
$ sum_(ell=0)^infinity a_(m,ell)(x) T_(2 ell)(y) = J_(2m)(x y), $
其中 $T_k$ 为第一类 Chebyshev 多项式，$T_k(y) = op("cos")(k op("arccos") y)$。级数绝对收敛，截断余项在 $[-1,1]$ 上有一致界。
]
#proof[由双线性 Jacobi–Anger 展开出发，取特殊角参数并用 $T_k$ 的三角参数化即可；余项界由 $abs(T_k) <= 1$ 与移位乘积尾的绝对可和性得到。]

#theorem[指数型整函数的 Bernstein 不等式][
设 $f$ 为整函数，满足 $norm(f(z)) <= M e^(abs(op("Im") z))$ 且在实轴上一致有界。则对每个实数 $x$ 有 $norm(f'(x)) <= op("sup")_(t in bb(R)) abs(f(t))$。特别地，对每个整数阶 $n$ 与 $x in bb(R)$ 有 $abs(J_n'(x)) <= op("sup")_y abs(J_n(y))$。
]
#proof[用 Riesz–Boas 插值公式把导数表示为实轴取值的平移组合，再估计系数；Bessel 函数的情形由其积分表示给出指数型界。]

#theorem[Hankel 余项的定量界][
对任意 $K in bb(N)$、$-1/2 < nu$ 与 $x > 0$，
$ abs(E_K(nu,x)) <= sqrt(2/(pi x)) lr(( abs(a_K(nu)) x^(-K) + abs(a_(K+1)(nu)) x^(-K-1) )). $
若 $-1/2 < nu <= m + 1/2$，则振幅满足 $norm(A_nu(x) - S_m(nu,x)) <= abs(a_m(nu)) x^(-m)$。半整数阶 $nu = m + 1/2$ 时，三角截断在 $m < 2M$ 时给出精确等式；而 $M = 1$ 的余项界在负半整数阶处不成立。
]
#proof[将 $J_nu$ 写成振幅与相位的乘积，用 $(1+i t)^alpha$ 的二项 Taylor 余项界控制竖直半轴上的积分，再取实部；一般 $K$ 项形式由 Sonin–Pólya 能量 $E_"SP"(nu,x)$ 的单调性与极限 $2/pi$ 得到。]

#theorem[Sonin–Pólya 能量的精确极限][
设 $E_"SP"(nu,x) = (1 - (nu^2 - 1/4)/x^2)(sqrt(x) J_nu(x))^2 + ((sqrt(t) J_nu)'(x))^2$。对 $nu >= 1/2$ 它在 $(0,infinity)$ 上单调，且对一切 $nu > -1/2$ 有 $E_"SP"(nu,x) -> 2/pi$（$x -> infinity$）。对整数阶 $n$ 特别有
$ (sqrt(x) J_n(x))^2 + ((sqrt(t) J_n)'(x))^2 -> 2/pi. $
]
#proof[由 Bessel 方程直接计算 $E_"SP"$ 的导数，其符号由 $nu$ 的范围决定；极限值由 Hankel 渐近的首项代入得到。]

#theorem[Siegel 界与转折点单调性][
设 $psi(p) = op("log") p + sqrt(1-p^2) - op("log")(1 + sqrt(1-p^2))$，$0 < p <= 1$。则 $psi$ 在 $(0,1]$ 上严格递增，$psi(1) = 0$，$psi(p) < 0$（$p < 1$），且 $psi'(p) = sqrt(1-p^2)/p$。对 $nu > 0$ 与 $p in (0,1)$ 有 $J_nu(nu p) < J_nu(nu) e^(nu psi(p))$；对非零整数 $k$ 与 $0 < x <= abs(k)$ 有 $abs(J_k(x)) <= e^(abs(k) psi(x/abs(k)))$。又 $sqrt(nu(nu+2)) < j_(nu,1)$，故 $J_nu$ 在 $[0,sqrt(nu(nu+2))]$ 上严格递增且为正。
]
#proof[用 Rayleigh–Kishore 控制：把归一化 Bessel 因子的对数导数展开，与平方根生成级数 $a - sqrt(a^2 - w)$ 的系数逐项比较，再对级数取指数。]

#theorem[导数零点、Lommel 恒等式与 Prüfer 相位界][
$k |-> j'_(n,k)$ 严格递增且趋于无穷，$J_n'$ 的正零点恰为这些点；对 $n >= 1$ 有 $n < j'_(n,k)$ 且 $j'_(n,1) < j_(n,1)$。Lommel 恒等式给出
$ integral_0^a x J_n(x)^2 dif x = frac(1,2) lr(( a^2 J_n'(a)^2 + (a^2 - n^2) J_n(a)^2 )), $
因此在临界点 $a$ 处 $integral_0^1 r J_n(a r)^2 dif r = frac(1,2)(1 - n^2/a^2) J_n(a)^2$。以 Olver 相位 $theta_n(x) = sqrt(x^2-n^2) - n op("arccos")(n/x)$（$x >= n$）表示，有 $theta_n(j'_(n,k)) < (k + 1/4) pi$，且差在 $k -> infinity$ 时趋于零。
]
#proof[Lommel 恒等式由 Bessel 方程乘以 $x J_n$ 后分部积分得到；相位界由 Prüfer 变换与一阶方程的积分比较给出，渐近精确性由相位积分的精确值 $integral_0^x theta(u,x) dif u = pi x^2 / 8$ 得到。]

关于 $J_1$ 的零点还有两条定量结论。其一，零点满足线性下界 $r pi <= j_(1,r)$，并且在每个正零点处 $J_0(j_(1,r))^2$ 与 $1/(4 j_(1,r))$ 可比较，因此权 $1/J_0(j_(1,r))^2$ 至多按 $4 j_(1,r)$ 增长。其二，在复平面上沿扩张的方形围道 $max(abs(op("Re") z), abs(op("Im") z)) = (N + 3/4) pi$（$N >= 2$），有
$ norm(J_1(z)) >= e^(abs(op("Im") z)) / (8 sqrt(pi norm(z))). $
这两条分别控制采样级数的系数增长与围道估计中的指数因子。

#theorem[Grozev–Rahman Hermite 基数插值][
设 $j_(1,r)$（$r >= 0$，$j_(1,0) = 0$）为 $J_1$ 的非负零点。存在偶整函数 $A_r$ 与 $B_r$，使 $A_r$ 在 $plus.minus j_(1,s)$ 处对函数值插值并在所有节点处导数为零，$B_r$ 在所有节点处取零值并对 $j_(1,r)$ 处的导数插值。若偶整函数 $F$ 的指数型不超过 $2$ 且在实轴上满足 $norm(F(t)) <= C abs(t)^(-3)$（$abs(t) >= 1$），则
$ F(z) = sum_(r=0)^infinity lr(( F(j_(1,r)) A_r(z) + F'(j_(1,r)) B_r(z) )) $
在每个 $z in bb(C)$ 处收敛并恒等于 $F$。进一步，$integral_0^infinity A_r(u) u dif u = 2 / J_0(j_(1,r))^2$，而 $integral_0^infinity B_r(u) u dif u = 0$，由此得到半直线上的 Plancherel 型采样恒等式。
]
#proof[在方形围道上用留数与沿实轴的三次衰减估计无穷级数的收敛，再由节点处的插值性质与整函数唯一性得到恒等式；半直线积分由 Hankel–Plancherel 恒等式逐项给出。]

== 边界法向、高斯–格林公式与 Stokes 流的边界积分表示

设 $Omega subset.eq bb(R)^d$（$d >= 2$）为区域，$partial Omega$ 为其边界，$dif sigma$ 表示边界上的 $(d-1)$ 维面积测度。

#definition[几何外法向][
  设 $x in bb(R)^d$。若单位向量 $nu$ 满足 $norm(nu) = 1$，存在 $epsilon > 0$ 使得对每个 $t in (0, epsilon)$ 都有 $x - t nu in Omega$ 与 $x + t nu in.not overline(Omega)$，并且 $nu$ 与 $Omega$ 在 $x$ 附近的局部形状相容，则称 $nu$ 为 $Omega$ 在 $x$ 处的几何外法向。
]

凡存在几何外法向的点必属于 $partial Omega$。若在每个边界点处几何外法向存在且唯一，便可定义典范的外法向场 $nu_Omega : bb(R)^d -> bb(R)^d$，它在 $partial Omega$ 上取该唯一法向，在其余点取 $0$。

#theorem[图卡中的法向公式与正则性][
  设 $Omega$ 为有界 $C^{k,gamma}$ 域，$k >= 1$。则在每个边界点处几何外法向存在且唯一，并且 $nu_Omega$ 在该点取此法向。若 $partial Omega$ 在一点附近由 $C^k$ 函数 $psi$ 的图像给出，则在该图卡内 $nu_Omega$ 由 $psi$ 的梯度与竖直单位向量按定向取号并归一化后显式写出；沿图卡参数化，法向场为 $C^{k-1}$ 类。
]
#proof[在图卡中把区域写成函数的图像，边界上的外法向只能是与切平面垂直且指向区域外的单位向量，故由梯度公式唯一确定。正则性由该公式与 $psi$ 的 $C^k$ 正则性直接得到；有界 $C^{k,gamma}$ 域的整体结论则由各点处的局部图卡拼接而成。]

正则水平集是这类图卡的典型来源。若 $phi$ 为 $C^1$ 函数且在其零点处梯度非零，则 $lr(\{ z | phi(z) < 0 \})$ 的闭包是 $lr(\{ z | phi(z) <= 0 \})$，其外法向为 $-nabla phi / norm(nabla phi)$；特别地，半径为 $R$ 的球的外法向是径向单位向量。借助隐函数定理，有界 $C^{k,0}$ 域的每个边界点都有与切平面对齐的 $C^k$ 边界图卡；当 $k = 2$ 时，沿法向的弦长与法向场还满足一致的二次估计与 Lipschitz 估计，这一估计是后文处理边界奇性的主要工具。

#theorem[高斯–格林散度定理][
  设 $Omega subset.eq bb(R)^d$ 为有界 $C^{k,gamma}$ 域，$k >= 1$，$gamma in [0, 1]$。若 $F in C^1(U, bb(R)^d)$，其中 $U$ 是 $overline(Omega)$ 的开邻域，则
  $ integral_Omega op("div") F dif x = integral_(partial Omega) chevron.l F(x), nu_Omega(x) chevron.r dif sigma(x). $
  同一等式对 $F in C^0(overline(Omega)) inter C^1(Omega)$ 且 $op("div") F in L^1(Omega)$ 的向量场也成立。
]
#proof[在局部图卡中把区域写成函数图像，沿竖直方向应用一维微积分基本定理，再用单位分解把各图卡拼接起来；图卡中的法向公式把边界项化为面积分。对仅在内部 $C^1$ 的情形，先截断再取 $L^1$ 极限。]

在这样的域上，$cal(H)^(d-1)$ 限制到 $partial Omega$ 是有限测度，因此连续向量场与法向的内积在边界上可积。将定理用于坐标向量场并作线性组合，即得逐坐标的分部积分公式：光滑函数 $u$ 的第 $j$ 个偏导在 $Omega$ 上可积时，其积分等于 $u$ 与 $nu_Omega$ 的第 $j$ 个分量在边界上的积分；标量与向量场的混合形式随之得到。

以下转入三维 Stokes 理论。三维基本 Stokeslet 的坐标矩阵为
$ G_(i j)(y, x) = frac(delta_(i j), norm(y - x)) + frac((y_i - x_i)(y_j - x_j), norm(y - x)^3), $
应力子张量为
$ T_(i j k)(y, x) = -6 frac((y_i - x_i)(y_j - x_j)(y_k - x_k), norm(y - x)^5). $
二者分别关于指标与空间变量具有对称性，而应力子关于 $x$ 与 $y$ 反对称。把应力子看作以 $x$ 为变量的列向量场 $T_(i j dot.c)(y, x)$，则它在极点 $y$ 之外光滑且无散。其球面通量可以精确求出：
$ integral_(partial B(y, R)) chevron.l T_(i j dot.c)(y, x), R^(-1)(x - y) chevron.r dif sigma(x) = 8 pi delta_(i j). $

#theorem[应力子高斯恒等式][
  设 $Omega subset.eq bb(R)^3$ 为有界 $C^{k,gamma}$ 域，$k >= 1$，$y in.not partial Omega$。则
  $ integral_(partial Omega) chevron.l T_(i j dot.c)(y, x), nu_Omega(x) chevron.r dif sigma(x) = c_Omega(y) delta_(i j), $
  其中 $y in Omega$ 时 $c_Omega(y) = 8 pi$，$y in.not overline(Omega)$ 时 $c_Omega(y) = 0$。若 $Omega$ 为有界 $C^{2,0}$ 域，则该等式对一切 $y in bb(R)^3$ 成立，边界点处取 $c_Omega(y) = 4 pi$。
]
#proof[挖去以 $y$ 为心的小球，对无散的列向量场应用高斯–格林公式，再令半径趋于零；小球面上的通量由上面的球面公式给出。边界点处的情形借助 $C^2$ 图卡中的法向弦估计控制奇性，并作核的相减。]

同一几何在毛细现象中表现为曲率与表面张力的组合。沿单位法向 $nu$ 的切向投影为 $P_nu w = w - chevron.l w, nu chevron.r nu$，曲面梯度为 $nabla_S gamma = P_nu(nabla gamma)$，算术平均曲率 $H$ 是 $D nu$ 限制到切平面 $nu^perp$ 上的迹的一半。毛细牵引跃变为
$ [f] = 2 gamma H nu - nabla_S gamma, $
其中两项正交，故 $norm([f])^2 = 4 gamma^2 H^2 + norm(nabla_S gamma)^2$；对半径 $R$ 的球面及外法向，有 $H = R^(-1)$。

#definition[Stokes 单层势与双层势][
  设 $Omega subset.eq bb(R)^3$ 为有界 $C^{2,0}$ 域，$f, q$ 为边界上的连续密度。定义
  $ (cal(S)_Omega[f](y))_i = frac(1, 8 pi) integral_(partial Omega) sum_j G_(i j)(y, x) f_j(x) dif sigma(x), $
  $ (cal(D)_Omega[q](y))_i = frac(1, 8 pi) integral_(partial Omega) sum_j chevron.l T_(i j dot.c)(y, x), nu_Omega(x) chevron.r q_j(x) dif sigma(x). $
]

牛顿流体的 Cauchy 应力张量为 $sigma_(i k)(u, p) = -p delta_(i k) + mu (partial_k u_i + partial_i u_k)$，它在 $u$ 为 $C^2$、$p$ 为 $C^1$ 时逐分量 $C^1$，相应的边界牵引 $sigma(u, p) nu_Omega$ 在 $partial Omega$ 上连续。对两个流 $(u, p)$ 与 $(v, q)$，Lorentz 互易通量场为
$ W_k = sum_j (sigma_(j k)(u, p) v_j - sigma_(j k)(v, q) u_j); $
若二者都是齐次 Stokes 方程的经典解且压力为 $C^1$，则 $op("div") W = 0$。

#theorem[内部 Somigliana 边界积分表示][
  设 $Omega subset.eq bb(R)^3$ 为有界 $C^{2,0}$ 域，$mu > 0$，$U$ 为 $overline(Omega)$ 的开邻域，$(u, p)$ 为 $U$ 上的经典齐次 Stokes 解且 $p$ 为 $C^1$。则对每个 $y in Omega$，
  $ mu^(-1) cal(S)_Omega[sigma(u, p) nu_Omega](y) + cal(D)_Omega[u](y) = frac(c_Omega(y), 8 pi) u(y), $
  其中 $c_Omega(y) = 8 pi$；在边界点 $y in partial Omega$ 处取 $c_Omega(y) = 4 pi$。
]
#proof[取以 $y$ 为心的基本 Stokeslet 的平移作为第二个流，用光滑径向截断在 $y$ 附近挖去小球，对 $W$ 应用高斯–格林公式。体积项由 Lorentz 互易恒等式消失，边界上的应力子积分由应力子高斯恒等式及其相减公式求出，小球面通量的极限给出右端。]

对 $Omega^c$ 上衰减的齐次 Stokes 流有相应的外部表示。把内部流与外部流拼接起来，即得跨 $partial Omega$ 的 Somigliana 跳跃恒等式及其在边界点上的特化；若内外两侧的黏度分别为 $mu_1, mu_0 > 0$ 且比值为 $lambda = mu_1 / mu_0$，则在界面匹配条件下得到两黏度界面边界积分方程。

== Tsirelson 空间的无条件基刚性

设 $bb(K)$ 为实数域或复数域，$e_n$ 为 Tsirelson 空间及其各变体的标准基。记 $cal(T)$ 为 Figiel–Johnson 构造的 Tsirelson 空间，$cal(T)^((p))$（$1 <= p < infinity$）为其 $p$-凸化，$cal(T)_*^((s))$（$1 < s <= infinity$）为对偶 Tsirelson 空间。

#definition[Tsirelson 范数与修正范数][
对实数列 $x = (x_n)_(n in bb(N))$，归纳定义
$ norm_T(x) = max lr(\{ norm(x)_infinity, thin frac(1, 2) sup_(E_1 < dots.c < E_k) sum_(i = 1)^k norm_T(P_(E_i) x) \}) , $
其中上确界取遍所有容许的有限区间族，即 $k <= min E_1$，$P_E$ 为限制到 $E$ 上的坐标投影；$cal(T)$ 是有限支撑序列赋以此范数后的完备化。若去掉区间族的有序性要求，只保留基数条件 $k <= min E_i$，便得到修正范数。逐步定义的透明归纳范数与上述不动点范数一致。
]

块操作下的单调性是整套论证的基础。

#proposition[块操作下的单调性][
把序列沿严格递增映射拉回（特别地，左移或抽取子列）不增加范数；坐标伸缩 $x mapsto (x_(m n))$ 满足相应的范数界；在任意位置插入或删去一个坐标不改变范数。由此，$norm_T$ 与 Casazza–Odell 的块分解刻画等价。
]

由这些估计得到 $cal(T)$ 的下 $4/3$ 估计：任意块序列的范数之和被其和的范数控制，且指数不能改进。其对偶陈述是有限维对偶范数的 $2$-凸性，而 $norm_T$ 本身是 $2$-凹的；整个论证只用有限维的初等方法，不依赖测度论或 Hahn–Banach 定理。对 Rademacher 符号取平均并比较二阶与四阶矩，即得平方函数估计。

#lemma[平方函数等价][
在 $cal(T)^((2))$ 中存在常数 $c_1, c_2 > 0$，使对任意有限支撑序列 $x = sum_i x_i e_i$，
$ c_1 norm(x) <= norm_T lr((sum_i abs(x_i)^2 e_i)^(1/2)) <= c_2 norm(x) . $
]

#proof[
由对偶范数的 $2$-凸性推出 $norm_T$ 的 $2$-凹性，再对符号取均匀平均，用二阶与四阶矩界把期望范数与平方函数范数互相控制。
]

作为后续估计的解析工具，还构造了解析小波三角多项式：它们在 $L^2(bb(T))$ 中严格标准正交并具有有限单项式展开，其正负两包分解以及导数加权的光滑对偶核满足关于尺度的一致衰减估计。

现在设 $u = (u_n)$ 是 $cal(T)^((2))$ 的规范化无条件基，$u_n^*$ 为其双正交泛函。定义双正交权矩阵
$ w_(n j) = norm(u_n(j)) norm(u_n^*(e_j)) , $
并令 $m(n)$ 为使前缀和 $sum_(j <= k) w_(n j)$ 首次达到 $1/2$ 的最小指标；这样的中位指标存在，它把每一行的质量分成大致相等的两半，并满足相应的计数界。递归取块端点
$ p_0 = 1, quad p_(r + 1) = max(2 p_r, m(pi^(-1)(p_r)) + 1) , $
则在每个间隙区间上，基的行为如同 $ell^1$ 的单位向量基，而小系数截断与原序列等价。

#theorem[置换唯一性][
$cal(T)^((2))$ 的每个规范化无条件 Schauder 基都与标准基置换等价：存在置换 $pi$，使 $(u_(pi(n)))_(n in bb(N))$ 与 $(e_n)$ 等价。
]

#proof[
把修正范数的最大分割引理用于相互重叠的块，得到该条件的遗传性；结合间隙区间上的 $ell^1$ 估计与中位截断等价，逐段比较基与其系数泛函，最后对块指标归纳得到所需的置换。
]

上述结论可置于更一般的刚性框架中。若序列与自身的每个严格递增子列都拟等价，则称其为子对称的。

#theorem[子对称性与自反对偶][
设 $X$ 为具有唯一规范化无条件基的 Banach 空间。则 $X$ 的每个规范化无条件基都是子对称的。若 $X$ 自反，则无条件基的双正交序列是强对偶 $X^*$ 的无条件基，两个无条件基等价当且仅当其对偶无条件基等价。特别地，$X$ 具有唯一规范化无条件基当且仅当 $X^*$ 具有；相应的拟无条件基唯一性性质也在 $X$ 与 $X^*$ 之间相互传递。
]

复化与取实部给出 $cal(T)^((p))$ 的复数版本与实数版本之间的等距嵌入与收缩算子，因此复数域上的置换唯一性以及相应的拟无条件基唯一性都下降到实数域。

#corollary[尖锐性][
对每个 $1 <= p < infinity$ 与 $bb(K) in \{ bb(R), bb(C) \}$，$cal(T)^((p))$ 不具有无置换的无条件基唯一性，即置换是严格必要的；$cal(T)$ 与对偶 Tsirelson 空间 $cal(T)_*^((s))$（$1 < s <= infinity$）同样如此。这些空间都不同构于 $ell^2(bb(N))$，对偶情形不同构于 $ell^1(bb(N))$，而标准基的任意置换与模一的对角伸缩仍给出规范化无条件基。
]

== 齐次 Neumann 预解式的边界局部二阶正则性

设 $Omega subset.eq bb(R)^d$（$d >= 1$）为有界 $C^(1,1)$ 区域，$lambda > 0$，$f in L^2(Omega)$。记 $u_1 in W^(1,2)(Omega)$ 为变分方程
$ integral_Omega lr(chevron.l nabla u_1, nabla phi chevron.r) dif x + lambda integral_Omega u_1 phi dif x = integral_Omega f phi dif x, quad phi in W^(1,2)(Omega) $
的唯一解，即齐次 Neumann 预解式的弱解。齐次 Neumann 条件是自然边值条件：它已经隐含在变分方程之中，所以把边界展平之后，在平直边界上不再有任何需要强加的约束。这是下面局部论证得以进行的关键，也是它与 Dirichlet 情形的主要差别。

#definition[边界展平图卡与拉回主部矩阵][
设 $x_0 in partial Omega$。一个以 $x_0$ 为中心的 $C^(1,1)$ 边界展平图卡由一对互逆的 $C^(1,1)$ 映射 $Psi$ 与 $Phi$ 组成：$Psi$ 把 $x_0$ 附近的一段边界送到超平面 $lr(\{ y in bb(R)^d | y_0 = 0 \})$，并把 $Omega$ 的相应部分送到上半空间中的一个切片。弱方程在展平坐标 $y$ 下的主部系数是矩阵值函数
$ A(y) = abs(op("det") D Psi (y)) thin D Phi (Psi(y)) D Phi (Psi(y))^T $。
]

在这样的图卡中，把 $u_1$ 拉回并乘以 Jacobi 行列式之后，原来的变分方程化为切片上的散度型方程，其主部系数恰为上述矩阵，低阶项只涉及拉回函数的梯度与函数本身，系数依赖于图卡的一阶与二阶导数。

#lemma[展平后方程的系数性质][
矩阵值函数 $A$ 在展平切片上一致椭圆，并且局部 Lipschitz 连续；相应地，拉回后的弱方程是上半空间切片上的一致椭圆散度型方程，在平直边界 $lr(\{ y_0 = 0 \})$ 上不带任何边界条件。
]

差商是局部二阶估计的主要工具。对平行于展平超平面的方向 $tau$ 与步长 $t != 0$，记 $D^t_tau v(y) = (v(y + t tau) - v(y)) / t$。由于切片在这类方向上对平移不变，切向差商可以无障碍地在切片内部作检验。

#lemma[半空间上的切向差商估计][
设 $v$ 属于上半空间切片上的 $W^(1,2)$，不假设任何零边值条件。则对每个平行于 $lr(\{ y_0 = 0 \})$ 的方向 $tau$，$D^t_tau v$ 在 $L^2$ 中关于小步长 $t$ 一致有界。
]
#proof[把 $v$ 关于超平面 $lr(\{ y_0 = 0 \})$ 作偶延拓。延拓函数在该超平面两侧具有相同的切向差商，于是问题归结为全空间上的内部差商估计，再用截断函数局部化。同一论证中反复用到的另一件工具是：支集含于某个闭集内的 $W^(1,2)$ 函数按零延拓后仍属于 $W^(1,2)$。]

#theorem[边界图卡上的局部二阶正则性][
设 $x_0 in partial Omega$，$lambda > 0$，$f in L^2(Omega)$。则存在 $x_0$ 的开邻域 $W$ 以及 $w in W^(2,2)(Omega inter W)$，使得 $w$ 的一阶部分等于 $u_1$ 在 $Omega inter W$ 上的限制。
]
#proof[在展平图卡中，以局部化的切向差商 $-D^(-t)_tau (psi^2 D^t_tau w)$ 作为检验函数代入拉回后的弱方程。系数的一致椭圆性与局部 Lipschitz 性使交换差商时产生的误差项可用一阶导数控制，而偶延拓给出的一致差商界把右端也压住，由此得到切向二阶导数的一致 $L^2$ 界。切向导数一旦被控制，法向二阶导数即可由方程本身解出，其余混合导数同理。最后借助 $C^(1,1)$ 变量替换在 $W^(2,2)$ 中的保持性回到原坐标。]

#remark[][法向二阶导数不能直接用差商处理：沿法向作差商会越出切片，而自然边值条件又不允许对解作零延拓，因此只能由方程本身把它恢复出来。展平后的方程在平直边界上不带边界条件这一事实，正是偶延拓得以使用的前提。]

== Zibulski–Zeevi 矩阵与有理密度 Gabor 标架

设 $g in L^2(bb(R), bb(C))$。其 Zak 变换定义为
$ (Z g)(t, x) = sum_(k in bb(Z)) g(t + k) e^(2 pi i k x) $，
在 $L^2$ 意义下收敛。取正整数 $p, q$，令时间步长为 $p / q$、频率步长为 $1$。Gabor 系统 $cal(G)(g, alpha, beta)$ 由平移与调制的全体 $e^(2 pi i beta n x) g(x - alpha m)$ 构成。

#definition[Zibulski–Zeevi 矩阵][
对 $(t, x) in bb(R)^2$，定义 $q times p$ 矩阵 $Z_g(t, x)$，其 $(s, r)$ 元为
$ (Z g)(t - (p / q) s, x + r / p) $，其中 $0 <= s < q$，$0 <= r < p$。
]

Zibulski–Zeevi 矩阵把无穷维的 Gabor 分析算子纤维化为有限维矩阵：分析算子的逐点能量可以用这些矩阵在各纤维上的作用表达。

#theorem[联合连续性与秩的平移不变性][
若 $g$ 连续且属于 Wiener 平移空间 $W(L^infinity, ell^1)$，则映射 $(t, x) |-> Z_g(t, x)$ 联合连续。将 $t$ 平移整数不改变 $Z_g(t, x)$ 的秩；将 $x$ 平移 $1 / p$ 使矩阵的列循环置换，因而同样保持秩。
]

#proof[
两条平移不变性直接来自 Zak 变换关于整数平移的准周期关系；连续性则由 $W(L^infinity, ell^1)$ 中窗口的级数一致收敛得到。
]

由此，只需在基本条带 $[0, 1) times [0, 1 / p)$ 上检查满秩。进一步，由联合连续性与紧性，满秩在闭矩形 $[0, 1] times [0, 1 / p]$ 上成立等价于在半开基本条带上成立。

#theorem[Zak 域纤维化与标架刻画][
设 $g$ 连续且属于 $W(L^infinity, ell^1)$，$p, q$ 为正整数。对任意 $f in L^2(bb(R), bb(C))$，以 $(p / q, 1)$ 为步长的 Gabor 分析能量的平方等于 $1 / p$ 乘以 $sum_s norm(Z_g(t - (p / q) s, x) c)^2$ 在基本条带上的积分，其中 $c$ 是由 $f$ 的 Zak 变换在各纤维上取值组成的向量。因此 $cal(G)(g, p / q, 1)$ 是 $L^2(bb(R))$ 的标架，当且仅当 $Z_g(t, x)$ 在基本条带上处处满秩。
]

#proof[
先对 $f$ 的 Zak 变换作有限分解，把求和按模 $q$、模 $p$ 归并为 $q$ 个纤维向量；此时分析能量化为矩阵 $Z_g$ 作用于这些向量的范数平方之积分。再由范数平方的一致上、下界与矩阵秩的连续性即得结论。
]

将 $x$ 作尺度变换即可得到一般有理密度情形：若 $alpha beta = p / q$，则 $cal(G)(g, alpha, beta)$ 为标架当且仅当经膨胀后的窗口 $y |-> g(y / beta)$ 所对应的矩阵在基本条带上处处满秩。特别地，若某点处 $Z_g(t, x)$ 的秩低于 $p$，则相应的 Gabor 系统不是标架。

#theorem[密度必要性与 $L^2$ 推广][
设 $g in L^2(bb(R), bb(C))$，$p, q$ 为正整数。则对任意 $A, B > 0$，$cal(G)(g, p / q, 1)$ 是 $(A, B)$-标架当且仅当矩阵 $Z_g(t, x)$ 的列向量族在基本条带上几乎处处满足相应的一致范数界；对 $B$-Bessel 性质有对应的单侧刻画。一般有理密度 $alpha beta = p / q$ 的情形由窗口的膨胀化归而来。若 $q < p$，即 $alpha beta > 1$，则无论窗口 $g$ 如何选取，$cal(G)(g, alpha, beta)$ 都不是标架。
]

#proof[
在 $L^2$ 情形，纤维化恒等式先对简单函数建立，再由稠密性延拓；Bessel 与标架界的精确值随同一分解传递。密度必要性则由满秩条件推出：$q times p$ 矩阵在 $q < p$ 时不可能满秩。
]

上述结论中的下界与上界都是精确的：分析算子的最佳标架界正是矩阵列向量族在基本条带上相应范数平方的本质上确界与本质下确界。因此，矩阵刻画不仅判定标架性质，还同时给出全部可用的界。

#example[Laplace 窗口][
取 $g(s) = e^(-abs(s))$。在密度 $2$ 与 $1$ 时，$cal(G)(g, 2, 1)$ 与 $cal(G)(g, 1, 1)$ 都不是标架，后者的原因是其 Zak 变换在 $(1 / 2, 1 / 2)$ 处取零；而在密度 $1 / 2$ 时，相应的 $2 times 1$ 矩阵处处满秩，故 $cal(G)(g, 1 / 2, 1)$ 是标架。
]

#example[非 Wiener 窗口][
令 $g$ 为区间 $[0, 1)$ 的特征函数的 Fourier 变换。则 $g in L^2(bb(R))$，但 $g$ 仅以 $O(1 / abs(x))$ 衰减，因而不属于 $W(L^infinity, ell^1)$。借助 Fourier 对偶，$cal(G)(g, 1, 1)$ 仍是标架；而由密度必要性，$cal(G)(g, 2, 1)$ 不是标架。
]

== 矩阵模、酉轨道平均与 Procrustes 问题

设 $bb(K)$ 为实数域或复数域，矩阵均为有限维，$A^H$ 表示共轭转置。等距矩阵指满足 $U^H U = 1$ 的矩阵，$cal(U)(n)$ 表示 $n$ 阶酉群。记 $norm(A)_(F)$ 为 Frobenius 范数，$norm(A)_(1)$ 为 Schatten $1$-范数，奇异值按降序排列。

#definition[右矩阵模][
对 $m times n$ 矩阵 $A$，定义其右模为
$ abs(A) = sqrt(A^H A) $，
其中平方根由正半定矩阵的连续函数演算给出。右模是正半定的 Hermitian 矩阵，满足 $abs(A)^2 = A^H A$；它对数乘正齐次，在左乘等距矩阵下不变，并逐点保持 Euclid 范数，即 $norm(abs(A) x) = norm(A x)$。因此 $A$ 与 $abs(A)$ 的奇异值完全相同。
]

#theorem[极分解与函数演算的交织][
若 $n <= m$，则 $m times n$ 矩阵 $A$ 可分解为 $A = U abs(A)$，其中 $U$ 为等距矩阵；$A$ 为方阵时可取 $U in cal(U)(n)$。同一 $U$ 还给出 Gram 共轭
$ A A^H = U (A^H A) U^H $。
若 $B$ 为 Hermitian 矩阵，$U$ 等距且 $f(0) = 0$，则 $f(U B U^H) = U f(B) U^H$，正半定矩阵的正实幂满足同样的交织关系。
]

#proof[
在 $abs(A)$ 的值域上令 $U(abs(A) x) = A x$；由 $norm(abs(A) x) = norm(A x)$ 知其良定义且为等距，延拓到全空间即得所需分解。函数演算的交织则由谱分解及 $f(0) = 0$ 时在核上的消失得到。
]

等距共轭保持迹、正实幂的迹与 Schatten 范数，块对角矩阵的正实幂与迹也逐块分解。分块正半定矩阵可分解为各对角块的等距嵌入之和。

#theorem[块等距分解与酉轨道平均][
设 $M = (B_(i j))$ 为分块正半定矩阵，则存在等距矩阵 $U_i$ 使
$ M = sum_(i=1)^r U_i B_(i i) U_i^H $。
对 $2 times 2$ 分块，存在酉矩阵 $U, V$ 使
$ M = U mat(A, 0; 0, 0) U^H + V mat(0, 0; 0, B) V^H $。
若 Hermitian 矩阵 $A$ 的特征值被 Hermitian 矩阵 $B$ 的特征值优超，则存在酉矩阵 $U_1, ..., U_n$ 使
$ A = (1/n) sum_(i=1)^n U_i B U_i^H $。
]

取 $r$ 次单位根 $omega = e^(2 pi upright("i") / r)$，并令酉矩阵 $Omega_j$ 在第 $k$ 块上乘以 $omega^(j k)$，则 $(1/r) sum_(j=0)^(r-1) Omega_j M Omega_j^H$ 恰为 $M$ 的块对角部分。特征值的逐项序可提升为酉轨道上的 Loewner 序：若 Hermitian 矩阵 $A, B$ 的特征值满足 $lambda_k(A) <= lambda_k(B)$，则存在酉矩阵 $U$ 使 $A <= U B U^H$；单调函数作用于特征值时保持或反转这一排序。

#theorem[酉轨道的凸凹不等式][
设 $X_1, ..., X_r$ 为正半定矩阵。若 $g$ 是 $[0, infinity)$ 上的凸函数，$g(0) <= 0$，且单调，则存在酉矩阵 $U_i$ 使
$ sum_(i=1)^r U_i g(X_i) U_i^H <= g(sum_(i=1)^r X_i) $。
若 $phi$ 是 $[0, infinity)$ 上的非负凹函数，则存在酉矩阵 $V_i$ 使
$ phi(sum_(i=1)^r X_i) <= sum_(i=1)^r V_i phi(X_i) V_i^H $，
其中 $phi(0) = 0$ 的情形可换成单调凹函数。
]

#theorem[迹幂不等式与 Weyl 加法界][
设 $A, B$ 为正半定矩阵，$0 < s <= 1$。则
$ (op("tr") A^s)^(1/s) + (op("tr") B^s)^(1/s) <= (op("tr") (A + B)^s)^(1/s) $，
而 $1 <= s$ 时不等号反向；此外 $A <= B$ 与 $0 < p$ 蕴含 $op("tr") A^p <= op("tr") B^p$。对任意矩阵 $A, B$ 与指标 $j, k$，
$ sigma_(j+k)(A + B) <= sigma_j(A) + sigma_k(B) $，
有限和的形式同样成立。
]

#theorem[酉 Procrustes 问题][
对 $m times k$ 矩阵 $A, B$，
$ min_(Omega in cal(U)(m)) norm(Omega A - B)_(F)^2 = norm(A)_(F)^2 + norm(B)_(F)^2 - 2 norm(B A^H)_(1) $。
若 $B A^H = U "diag"(sigma) V^H$ 是奇异值分解，则 $Omega = U V^H$ 取到该极小值；当 $B A^H$ 可逆时极小化子唯一。实矩阵情形在正交群上取极小。
]

#proof[
展开平方后交叉项为 $op("tr")((B A^H)^H Omega)$，由迹对偶不等式 $op("tr")(M^H Omega) <= norm(M)_(1)$ 及其等号条件即得结论。
]

上述极大化可延拓到收缩球：对满足 $norm(Omega) <= 1$ 的矩阵 $Omega$，有 $op("tr")(M^H Omega) <= norm(M)_(1)$，且该上界在收缩球上可以取到；可逆时取到上界的矩阵由极分解 $M = V abs(M)$ 唯一给出。右作用的 Procrustes 距离也有闭式：对 $m times r$ 矩阵 $W, V$，
$ min_(R in cal(U)(r)) norm(W - V R)_(F)^2 = norm(W)_(F)^2 + norm(V)_(F)^2 - 2 norm(V^H W)_(1) $，
且存在 $R$ 使 $R^H V^H W$ 为正半定并取到极小。由此可得 $W W^H - V V^H$ 对该距离平方的定量下界，其系数含最小奇异值 $sigma_(r-1)(V V^H)$ 与常数 $2 (sqrt(2) - 1)$。

各假设的尖锐性由低维例子给出：不定分块矩阵 $mat(1, 2; 2, 1)$ 的对角块为正却无等距分解，行数小于列数时等距极分解不存在，$s = 2$ 与 $s = 1/2$ 分别破坏两类迹幂不等式，秩一情形下 Procrustes 极小化子不唯一。

== 可分离 $C^2 plus.o C^3$ 超曲面的临界解耦

设 $eta : bb(R) -> bb(R)$ 为 $C^2$ 函数，满足 $eta(0) = eta'(0) = 0$，并存在常数 $0 < c <= M$ 使 $c <= eta''(t) <= M$ 对一切 $t in bb(R)$ 成立；这样的函数称为模型曲线。给定符号组 $sigma = (sigma_1, dots, sigma_k)$，其中 $sigma_j in lr(\{1, -1\})$，在 $bb(R)^(k+1)$ 上定义模型相位
$ phi(x_0, x') = eta(x_0) + frac(1, 2) sum_(j=1)^k sigma_j x_j^2 . $
其梯度为 $(eta'(x_0), sigma_1 x_1, dots, sigma_k x_k)$，图形的单位法向量为 $nu(x) = frac((nabla phi(x), -1), norm((nabla phi(x), -1)))$。由中值定理，$eta'$ 满足 $c abs(t - a) <= abs(eta'(t) - eta'(a)) <= M abs(t - a)$，二阶泰勒余项介于 $frac(c, 2)(t - a)^2$ 与 $frac(M, 2)(t - a)^2$ 之间。抛物缩放
$ u |-> frac(eta(a + s u) - eta(a) - eta'(a) s u, s^2) $
仍是参数为 $(M, c)$ 的模型曲线，故这一类在平移、缩放与频率仿射变换下封闭。

#definition[解耦界][ 设 $cal(T)$ 为 $[-2, 2]^(k+1)$ 中尺度为 $r$ 的部分立方体铺砌，即有限个两两内部不交的闭立方体。称 Schwartz 函数族 $(f_c)_(c in cal(T))$ 在指数 $p$ 下以常数 $D$ 满足解耦界，若每个 $f_c$ 的傅里叶支集含于 $phi$ 在 $c$ 处的竖直邻域（水平边长 $r$、竖直厚度 $delta$）中，且
$ norm(sum_(c in cal(T)) f_c)_(L^p(bb(R)^(k+2))) <= D lr(( sum_(c in cal(T)) norm(f_c)_(L^p(bb(R)^(k+2)))^p ))^(1 / p) . $ ]

解耦界对重新编号与丢弃零片不变，并且在多级细分下常数相乘；沿仿射子空间切片时傅里叶支集投影保持不变，从而一维平坦板条的解耦界可沿任意单位方向使用。

#theorem[横截多线性 Kakeya 不等式][ 设 $n = d + 2 >= 2$。对任意 $epsilon > 0$ 与横截度 $nu > 0$，存在常数 $C > 0$，使得 $bb(R)^n$ 中任意有限族单位半径无限长圆柱，只要其方向 $nu$-横截，则在尺度 $S >= 1$ 下的多线性 Kakeya 泛函被 $C S^epsilon$ 乘以各族 $L^2$ 范数之积控制。 ]

#proof[ 先证明 $n$ 维 Loomis–Whitney 不等式：各坐标删去投影的函数的几何平均的积分不超过各函数积分的几何平均。对方向固定的仿射柱体族，先由横截性把每个柱体嵌入一个坐标柱，再逐坐标应用该不等式并作尺度归纳。 ]

#definition[多项式加权平均][ 给定 $E > 0$、中心 $c$ 与尺度 $R > 0$，令 $w_E(x) = (1 + norm(x - c) / R)^(-E)$，并定义
$ lr(( R^(-n) integral_(bb(R)^n) norm(g(x))^r w_E(x) dif x ))^(1 / r) . $
当 $E > n$ 时，权重在平移整数格上的一致可和性给出与 $c, R, g$ 无关的界。 ]

#lemma[加权局部正交性][ 若在每个频率处，至多有 $M$ 个指标 $i in S$ 的傅里叶支集的 $frac(1, 2 R)$ 加厚包含该频率，则立方体 $Q(c, R)$ 上 $sum_(i in S) f_i$ 的 $L^2$ 能量被仅依赖于 $n, E$ 的常数乘以 $M$ 再乘以各 $f_i$ 的加权 $L^2$ 能量之和控制。 ]

在中间指数 $p_m = frac(2(k + 3), k + 2)$ 与临界指数 $p_c = frac(2(k + 3), k + 1)$ 之间，加权平均与全局多线性平均都具有常数为 $1$ 的对数凸性；配合双盒覆盖与局部常值性，得到单尺度多线性 Kakeya 的球膨胀，再经 $ell^2$ 化与多尺度塔式迭代升级为宽区域的球膨胀估计。

#theorem[宽窄二分与窄超平面解耦][ 给定有限个单位向量与 $K >= 1$，要么它们全部落在某个超平面的 $K^(-1)$ 邻域内，要么其中可选出 $n$ 个两两横截的向量。对模型相位 $phi$，若法向量全部落在单位超平面 $H$ 的法向量的 $C K^(-1)$ 邻域内，则尺度 $K^(-1)$ 的帽族在临界指数下满足解耦界。 ]

#proof[ 窄情形按 $H$ 在二次坐标上的投影分三类：投影可忽略时作尾部坐标的后向立方体细分；投影为符号对角映射的特征向量时沿首坐标作一维板条切片；一般情形沿零平面中的方向切片并作几何倍增。三种情形均归结为低维模型解耦与平坦板条解耦的复合。 ]

#theorem[模型超曲面的临界解耦][ 对每个 $k$，任意模型曲线 $eta$、任意符号组 $sigma$ 以及任意 $epsilon > 0$，存在 $C_epsilon > 0$，使得对一切 $0 < delta < 1$，模型超曲面 $phi$ 的 $delta$-帽族在临界指数 $p_c = frac(2(k + 3), k + 1)$ 下满足解耦界，其常数不超过 $C_epsilon delta^(-epsilon)$。 ]

#proof[ 对纤维维数 $k$ 归纳。每一尺度上用宽窄二分把帽族分为宽部分与窄部分：窄部分由窄超平面解耦处理，宽部分由多尺度球膨胀塔给出。多线性 Kakeya 不等式提供横截性输入，抛物缩放与网格嵌套保证各尺度间常数的精确传递，累乘后指数损失被 $delta^(-epsilon)$ 吸收。 ]

#corollary[可分离 $C^2 plus.o C^3$ 超曲面的解耦][ 设 $eta$ 为 $[-1, 1]$ 上非退化的 $C^2$ 曲线，$psi$ 为凸区域 $Omega subset bb(R)^k$ 上的 $C^3$ 函数，其 Hessian 在 $Omega$ 上与一个定号对角矩阵接近。则相位 $(t, x) |-> eta(t) + psi(x)$ 的图形满足临界指数 $p_c$ 下的解耦界，其常数形如 $C_epsilon K^(2(k + 1)) delta^(-epsilon)$，其中 $K$ 控制曲率下界与三阶导数。 ]

#proof[ 先用剪切变换与曲线延拓把 $eta$ 化为模型曲线，再在基点处对 $psi$ 的 Hessian 作谱对角化并作一次各向异性抛物缩放，使曲率归一；此后应用模型超曲面的临界解耦，误差由三阶泰勒余项控制。 ]

== 抛物 Aleksandrov–Bakelman–Pucci–Krylov–Tso 最大值原理

设 $n >= 1$，$c in bb(R)^n$，$R > 0$，$t_0 < t_1$，并记时空柱体 $Q = B(c, R) times (t_0, t_1) subset bb(R)^n times bb(R)$。设 $u : bb(R)^n times bb(R) -> bb(R)$。本节证明 $u$ 在 $Q$ 上的最大值可以由其正集的时空测度控制，方法是把古典的 Aleksandrov–Bakelman–Pucci 论证搬到接触集上的法映射上，并沿时间方向加入因果性。

#definition[抛物上接触集][点 $(y, s) in Q$ 称为 $u$ 在 $Q$ 上的抛物上接触点，若 $u(y, s) > 0$，并且存在空间斜率 $p in bb(R)^n$，使得对一切 $x in B(c, R)$ 与 $t in (s, t_1)$，都有
$ u(x, t) <= u(y, s) + chevron.l p, x - y chevron.r . $
全体这样的点记作 $A^+_u(Q)$。]

也就是说，$p$ 是空间截面 $x |-> u(x, s)$ 在 $y$ 处的支撑超平面的斜率，而这个超平面在柱体的整个将来时段上都位于 $u$ 的上方。这一因果条件使接触集只对将来的时间切片施加限制，从而把空间中的凸性论证与时间方向上的单调性结合起来。

#definition[Tso 法映射][以 $c$ 为中心定义 $N_u : Q -> bb(R)^n times bb(R)$，
$ N_u (y, s) = lr(( nabla_x u(y, s), u(y, s) - chevron.l nabla_x u(y, s), y - c chevron.r )) . $
其中 $nabla_x u$ 表示对空间变量的梯度。]

法映射把接触点 $(y, s)$ 送到支撑超平面在 $y$ 处的斜率以及该超平面在柱体轴心 $c$ 上方的高度，因此像点恰好刻画了接触超平面的位置。之所以取 $y - c$ 而不是 $y$，是为了使像集的测度与柱体的平移无关：平移只改变像集的平移部分，而不改变其测度。

#remark[与椭圆情形的差别][在椭圆情形中，接触集要求支撑超平面在整个区域上位于 $u$ 的上方，法像的维数与空间维数相同。这里接触条件只涉及 $t > s$ 的将来时段，法像多出的一个坐标记录的是支撑超平面在轴心上方的高度，它正是用来控制时间方向的。]

#lemma[接触集法像的测度估计][记 $lambda_(n+1)$ 为 $bb(R)^(n+1)$ 上的 Lebesgue 测度。存在仅依赖于 $n$ 的常数 $C_n$，使得
$ lambda_(n+1) lr(( N_u (A^+_u(Q)) )) <= C_n lambda_(n+1) lr(( lr(\{ (x, t) in Q | u(x, t) > 0 \}) )) . $]

#proof[按支撑斜率把接触集分解为法映射为单射的单调块，在每一块上应用面积公式，把像的测度化为对接触集的积分；因果支撑条件保证不同块贡献的像集几乎不重叠，而接触集本身包含于 $u$ 的正集，于是得到所述的界。]

#theorem[抛物 ABP–Krylov–Tso 最大值原理][设 $u$ 在 $Q$ 上满足通常的一致抛物结构条件，并在 $Q$ 的抛物边界上非正。则存在常数 $C$，仅依赖于 $n$、柱体 $Q$ 的几何以及算子系数的椭圆界与界常数，使得
$ op("sup")_Q u <= C ( lambda_(n+1) lr(( lr(\{ (x, t) in Q | u(x, t) > 0 \}) )) )^(1/(n+1)) . $]

#proof[记 $M = op("sup")_Q u$。在达到或逼近最大值的地方，接触集含有以 $M$ 为高的锥形区域，其法像的 $(n+1)$ 维测度有形如 $c_n M^(n+1)$ 的下界（相差柱体尺度的归一化因子）。另一方面，上引理给出该法像的测度被 $u$ 的正集测度控制。两者合并并取 $(n+1)$ 次根即得结论；抛物边界上的非正性保证接触点只能出现在柱体内部。]

#corollary[测度形式的强最大值原理][若 $u$ 的正集在 $Q$ 中测度为零，则 $u <= 0$ 于 $Q$。对 $-u$ 应用同一结论，得到相应的最小值原理。]

由此，正集很小的解不可能取得大的正值，这正是抛物方程弱解的唯一性与正则性论证中常用的工具。把柱体换成一般有界时空区域、或者把结论写成对 $|u|$ 的双侧估计时，只需对法映射的像集作相应的平移与伸缩，常数随之依赖于区域的直径与算子系数，而证明的结构不变。非齐次右端项的情形则通过把 $u$ 减去一个特解后归入上述情形。

== Banach 格上的算子与弱紧性类

设 $E$ 为实 Banach 格，记 $E^*$ 为其序对偶，$B_E$ 为闭单位球。对 $A subset E$，其#emph[实体包]为 $op("sol")(A) = lr(\{ y in E : exists x in A, abs(y) <= abs(x) \})$。序列 $(x_n)$ 称为#emph[不交的]，若对任意 $m != n$ 有 $abs(x_m) and abs(x_n) = 0$。

#definition[特殊子集类][
设 $A subset E$ 范数有界。$A$ 称为 #emph[limited 集]，若 $E^*$ 中每个弱\* 零序列在 $A$ 上一致收敛于零；称为 #emph[Dunford–Pettis 集]，若把弱\* 零序列换成弱零序列时同样成立。$A$ 称为 #emph[L-弱紧的]，若 $op("sol")(A)$ 中每个不交序列依范数收敛于零；称为 #emph[几乎序有界的]，若对每个 $epsilon > 0$ 存在 $u >= 0$ 使 $A subset [-u, u] + epsilon B_E$；称为 #emph[几乎 limited 的]，若 $E^*$ 中每个不交的弱\* 零序列在 $A$ 上一致收敛于零。
]

这些类对 ε-逼近封闭：若对每个 $epsilon > 0$，$A$ 都能被全有界集、相对范数紧集、相对弱紧集、limited 集、Dunford–Pettis 集、几乎序有界集或 L-弱紧集在 $epsilon$ 球内吸收，则 $A$ 本身属于相应的类；其中相对范数紧性、limited 与 Dunford–Pettis 三种情形需要空间完备。Aliprantis–Burkinshaw 的实体半范数逼近定理进一步给出，$A$ 为 L-弱紧集当且仅当对每个 $epsilon > 0$ 存在 $u in E^a$、$u >= 0$，使 $A subset [-u, u] + epsilon B_E$。这里 $E^a$ 是 $E$ 的#emph[序连续部分]，由使 $[0, abs(x)]$ 中每个不交序列依范数收敛于零的元素组成；它是实体子空间，本身是范数序连续的 Banach 格，每个 L-弱紧集都含于其中，且 $E^a = E$ 当且仅当 $E$ 的范数序连续。

#definition[算子类][
对连续线性算子 $T : X -> Y$，若 $T(B_X)$ 分别是 limited 集、几乎序有界集、L-弱紧集，则称 $T$ 为 limited 算子、半紧算子、L-弱紧算子；若 $T$ 把每个相对弱紧集或每个 limited 集映为 L-弱紧集，则分别称为几乎 L-弱紧算子与 limited L-弱紧算子。对 $T : E -> Y$，若它把每个序区间映为相对范数紧集、limited 集或相对弱紧集，则分别称为 AM-紧、序 limited 与序弱紧算子；若它把每个范数有界不交序列 $(x_n)$ 映为范数零列或弱零列，或对每个弱收敛序列 $(g_n) subset Y^*$ 有 $g_n (T x_n) -> 0$，则分别称为 M-弱紧、limited M-弱紧与几乎 M-弱紧算子；把输入换成不交的弱零列即得几乎 Dunford–Pettis 算子。算子族 $cal(F)$ 的相应性质由合并像 $union.big_(T in cal(F)) T(B_X)$ 定义。此外，$T : E -> F$ 称为#emph[序有界的]，若它把序区间映为序有界集；称为#emph[正则的]，若它是两个正算子之差。
]

#theorem[Meyer–Nieberg 对偶][
设 $X$ 为实赋范空间，$F$ 为实 Banach 格。则 $T : X -> F$ 为 L-弱紧算子当且仅当其伴随 $T^* : F^* -> X^*$ 为 M-弱紧算子。若 $F$ 的范数序连续，则 L-弱紧、半紧与几乎 limited 三类算子重合。
]

#proof[其基础是不交性对偶原理：对范数有界集 $A subset E$ 与 $B subset E^*$，$op("sol")(A)$ 中每个不交序列在 $B$ 上一致收敛于零，当且仅当 $op("sol")(B)$ 中每个不交序列在 $A$ 上一致收敛于零；取 $A = B_X$ 即可。]

由此可知 L-弱紧算子必弱紧，值域完备时的 M-弱紧算子也弱紧；而正算子之间的控制 $0 <= S <= T$ 保持 L-弱紧性、半紧性与序连续算子范数。

#theorem[Lozanovsky 定理][
设 $E$ 为实 Banach 格，$F$ 为范数序连续的实 Banach 格，$T : E -> F$ 正则。则 $T$ 有唯一的 Riesz–Kantorovich 模 $abs(T)$，且 $T$ 的算子范数序连续当且仅当 $T$ 同时为 L-弱紧与 M-弱紧算子。
]

#proof[范数序连续的 Banach 格在序区间上 Dedekind 完备，故 $abs(T) x$ 可由 $abs(y) <= x$ 时 $abs(T y)$ 的上确界构造。必要性来自不交序列上的估计，充分性则把 $T$ 分解为正负部后逐个逼近。]

若 $E$ 是 AL-空间，则由 Chen–Wickstead 定理，到 $F$ 的 L-弱紧算子必正则，其模保持算子范数并且仍为 L-弱紧。

#theorem[Dodds–Fremlin 刻画][
设 $E$ 为实 Banach 格，$Y$ 为实 Banach 空间。则 $T : E -> Y$ 序弱紧当且仅当对每个 $u >= 0$ 与 $[-u, u]$ 中每个不交序列 $(d_n)$ 有 $norm(T d_n) -> 0$。此时 $T$ 经过某个范数序连续的实 Banach 格分解。
]

#proof[必要性对 $T$ 与序区间典型嵌入的合成应用 Gantmacher 定理。充分性依赖 Bessaga–Pełczyński 的无 $c_0$ 准则：若值域不含 $c_0$ 的同构拷贝，则 $T$ 序弱紧；分解由 $c_0$ 上的级数算子构造。]

#corollary[Buhvalov 定理][
范数序连续的实 Banach 格具有 Gelfand–Phillips 性质，即其每个 limited 集相对范数紧。
]

#proof[此时主带投影是压缩的，而每个主带的对偶闭单位球弱\* 序列紧（可分情形由对偶球的弱\* 序列紧性，一般情形由 Amir–Lindenstrauss 引理），故各主带具有 Gelfand–Phillips 性质，再结合 Grothendieck 逼近引理。]

在范数序连续的 Banach 格中，几乎 limited、L-弱紧与几乎序有界三类集合重合，且 $E$ 具有性质 (d)：不交弱\* 零序列的模序列仍弱\* 零。对偶侧的判据是：$E^*$ 单调完备，故其范数序连续当且仅当它是 KB-空间，当且仅当 $E$ 中每个范数有界不交序列弱收敛于零。Elbour 定理指出，若 $E^*$ 的格运算弱\* 序列连续，则几乎 limited 集就是 limited 集。

这套理论在 $c_0$ 与 $ell^infinity$ 上分离得最清楚。Phillips 引理断言，若 $(f_n)$ 是 $ell^infinity$ 上的弱\* 零序列，则 $sum_k abs(f_n (e_k)) -> 0$；由此 $c_0$ 的单位球经自然嵌入在 $ell^infinity$ 中是 limited 集，该嵌入是 limited 算子。但在 $c_0$ 自身中，单位球不是几乎 limited 的，坐标泛函给出反例，故 $c_0$ 不具有对偶不交 Schur 性质，而 $ell^infinity$ 具有。Elbour–Afkir–Sabiri 判据则表明，若到非平凡空间 $Y$ 的每个紧算子 $T : E -> Y$ 都几乎 M-弱紧，则 $E^*$ 是 KB-空间。离散且范数序连续的 Banach 格的序区间相对范数紧；无穷维范数序连续的赋范 Riesz 空间含有由非负单位向量组成的不交序列，而序连续而非 KB 的 Banach 格含有 $c_0$ 的同构拷贝。

== 无界算子代数的一致拓扑与算子代数中的 M-理想

设 $cal(D)$ 为复内积空间。$cal(D)$ 上的一个 $O^*$-代数是指 $op("End")(cal(D))$ 的一个含单位元的 $bb(C)$-子代数 $cal(A)$，并且对每个 $a in cal(A)$，它含有唯一满足
$ chevron.l a phi thin psi chevron.r = chevron.l phi, a^* psi chevron.r quad (phi, psi in cal(D)) $
的元素 $a^*$，称为 $a$ 的形式伴随。形式伴随由内积唯一确定：两个元素若对一切 $phi, psi$ 给出相同的内积，则必相等；而 $a$ 自伴当且仅当 $chevron.l a phi thin phi chevron.r$ 对一切 $phi in cal(D)$ 为实数。

记 $cal(A)_h$ 为自伴元素所成的实子空间。集合
$ cal(A)_+ = lr(\{ a in cal(A)_h | chevron.l a phi thin phi chevron.r >= 0 "对一切" phi in cal(D) \}) $
是 $cal(A)_h$ 中的尖锥，称为 $cal(A)$ 的正锥，并且对每个 $a in cal(A)$ 都有 $a^* a in cal(A)_+$。

对每个 $a in cal(A)$，映射 $phi |-> norm(a phi)$ 是 $cal(D)$ 上的半范数，由这族半范数生成的拓扑称为图拓扑 $t_(cal(A))$。子集 $M subset cal(D)$ 在图拓扑中有界，当且仅当对每个 $a in cal(A)$，$phi |-> norm(a phi)$ 在 $M$ 上有界。对这样的 $M$ 令
$ p_M (a) = sup_(phi, psi in M) abs(chevron.l a phi thin psi chevron.r) ， $
则 $p_M$ 是 $cal(A)$ 上的半范数；由全体 $p_M$ 生成的拓扑称为一致拓扑 $tau_(cal(D))$。把双线性型换成二次型 $sup_(phi in M) abs(chevron.l a phi thin phi chevron.r)$ 得到同一拓扑，这由极化恒等式得到。

#theorem[正锥的正规性][
在 $cal(A)_h$ 上赋予一致拓扑的诱导拓扑，则正锥 $cal(A)_+$ 是半范数正规的；并且每个连续的实线性泛函 $L$ 都可写成 $L = L_1 - L_2$，其中 $L_1, L_2$ 连续且在 $cal(A)_+$ 上非负。
]

称 $cal(A)$ 可数对合生成，如果它由一个可数子集在对合运算与数乘下生成；此时其自伴部分由一个可数序列在 $bb(R)$ 上张成。对每个 $a in cal(A)$，记 $cal(A)_a$ 为由 $a$ 确定的有界型子空间。

#theorem[一致拓扑的刻画][
设 $cal(A)$ 为可数对合生成的 $O^*$-代数。则一致拓扑 $tau_(cal(D))$ 与 $cal(A)$ 上最细的局部凸向量空间拓扑相同，当且仅当对每个 $a in cal(A)$，子空间 $cal(A)_a$ 在 $bb(C)$ 上有限维。
]
#proof[必要性不需要可数生成：若一致拓扑已是最细的局部凸拓扑，则每个 $cal(A)_a$ 必为有限维。充分性则利用自伴部分的可数张成，由有界型子空间的有限性逐个控制一致半范数。]

#example[端例][
$bb(C)$ 上的全体线性自同态构成一个可数对合生成的 $O^*$-代数，其正锥含 $1$ 而不含 $-1$，并满足上述刻画。反之，在 $ell^2(bb(N))$ 上由坐标投影生成的可数对合生成 $O^*$-代数中，$cal(A)_1$ 是无限维的，故其一致拓扑严格粗于最细局部凸拓扑。
]

现在设 $C$ 为含单位元的复 $C^*$-代数，$A subset C$ 为含单位元的子代数。其双对偶 $A^(**)$ 上有两种 Arens 乘积。

#theorem[Arens 正则性与包络嵌入][
第一种与第二种 Arens 乘积在 $A^(**)$ 上相同。固定 $u in A^(**)$ 时，右乘 $v |-> u v$ 对右因子弱 $sigma(A^(**), A^*)$ 连续；若网 $(u_i)$ 在 $A^(**)$ 中弱星收敛，则对每个 $b in A$，$(u_i b)$ 弱星收敛。此外存在等距线性嵌入 $A^(**) arrow.r.hook C^(**)$，它与标准的双对偶包含相容，把 $A$ 的单位元送到 $C^(**)$ 的单位元，并把 Arens 乘积对应为包络 von Neumann 代数中的算子乘积。
]

#proposition[对偶 L-投影的中心幂等元实现][
设 $Q_0$ 为对偶空间 $A^*$ 上的 L-投影，则其对偶 $M$-投影在 $A^(**)$ 上的作用，恰为某个中心幂等元的左 Arens 乘法与右 Arens 乘法。
]

最后考虑 M-理想的刻画。

#theorem[Effros–Ruan 定理][
设 $J$ 为 $A$ 的不含单位元的子代数。则 $J$ 是 $A$ 的 M-理想，当且仅当 $J$ 是 $A$ 的范数闭双边理想并且具有压缩的双边近似单位。对 $bb(C)$-线性子空间 $J$ 也有同样的刻画。
]

#example[压缩性不可去][
$2 times 2$ 对角代数有真而非平凡的 M-理想。另一方面，含单位元的算子代数中的闭双边理想可以有界的双边近似单位却不是 M-理想，也可以有压缩的左近似单位而既无右近似单位也不是 M-理想。
]

== Mittag-Leffler 函数的大参数渐近与全局估计

设 $0 < alpha < 2$，$beta in bb(C)$。双参数 Mittag-Leffler 函数是分数阶微积分中最常出现的特殊函数之一，它在无穷远处的行为由一个指数主项与一串代数余项构成。以下固定 $z^(1/alpha)$ 的主值支，并记 $op("arg") z$ 为辐角；此时 $op("Re")(z^(1/alpha)) = norm(z)^(1/alpha) cos(op("arg") z / alpha)$，故当 $abs(op("arg") z) < pi alpha / 2$ 时指数主项沿正实轴方向增长。

#definition[Mittag-Leffler 函数][
对 $0 < alpha < 2$ 与 $beta in bb(C)$，定义
$ E_(alpha, beta)(z) = sum_(k=0)^infinity frac(z^k, Gamma(alpha k + beta)), quad z in bb(C), $
其中 $Gamma$ 为 Euler Gamma 函数。
]

指数主项为 $alpha^(-1) z^((1-beta)/alpha) exp(z^(1/alpha))$。只要辐角与扇形边界保持正距离，指数项与代数余项之间的分离在整个扇形内是一致的。

#theorem[正向扇形内的指数渐近][
设 $0 < alpha < 2$，$beta in bb(C)$。对任意满足 $0 < r < min(pi, pi alpha / 2)$ 的角 $r$，存在常数 $C > 0$，使得当 $abs(op("arg") z) <= pi alpha / 2 - r$ 且 $norm(z) >= 1$ 时，
$ norm(E_(alpha, beta)(z) - frac(1, alpha) z^((1-beta)/alpha) exp(z^(1/alpha))) <= C norm(z)^(-1). $
]

#proof[
把幂级数写成沿 Hankel 围道的积分表示，再将积分路径变形到鞍点两侧的下降路径。鞍点处的贡献给出指数主项，路径其余部分以及端点处的积分给出按 $z$ 的负幂衰减的余项；在扇形内这些贡献可被一致地控制。
]

代数余项按 $z$ 的负幂展开，其首项系数为 $Gamma(beta - alpha)^(-1)$。当 $beta = alpha$ 时这一项消失，余项从 $z^(-2)$ 阶开始，于是扇形估计可以改进为二次余项。角条件 $r > 0$ 是本质的：只有与扇形边界保持正距离，围道变形时经过的奇点才远离鞍点，估计中的常数才不会随辐角趋于边界而失控。反之，在指数因子衰减或振荡的其余方向上，函数不再由指数主项支配，而仅以代数速率增长或衰减，这正是下面全局估计中出现 $(1 + norm(z))^(-1)$ 型余项的原因。

#theorem[$E_(alpha, alpha)$ 的二次余项估计][
设 $0 < alpha < 1$。对任意满足 $0 < r < pi alpha / 2$ 的角 $r$，存在常数 $C > 0$，使得当 $abs(op("arg") z) <= pi alpha / 2 - r$ 且 $norm(z) >= 1$ 时，
$ norm(E_(alpha, alpha)(z) - frac(1, alpha) z^((1-alpha)/alpha) exp(z^(1/alpha))) <= C norm(z)^(-2). $
]

#proof[
沿用指数渐近的围道积分表示。此时代数展开的首项恒为零，余项的第一个非零项为 $z^(-2)$ 量级，因而在扇形内得到更强的余项界。
]

扇形估计只在辐角受限的区域内有效。将它与函数在其余方向上的代数估计拼接起来，可以得到在整个复平面上一致成立的上界。

#theorem[$E_(alpha, alpha)$ 的全局上界][
设 $0 < alpha < 1$。存在常数 $C > 0$，使得对一切 $z in bb(C)$ 都有
$ norm(E_(alpha, alpha)(z)) <= C lr(( norm(z)^((1-alpha)/alpha) exp(op("Re")(z^(1/alpha))) + (1 + norm(z))^(-1) )). $
]

#proof[
把复平面按辐角分成正向扇形与其余部分：前者应用二次余项估计并对指数因子取模，后者使用代数部分的上界；两种情形在单位圆盘内由函数的连续性合并为同一常数。
]

#remark[][
三个上界陈述中的常数 $C$ 均依赖于参数 $alpha$、$beta$ 以及所选角 $r$，但与 $z$ 无关。扇形估计给出的是主项加上绝对误差的精确渐近，全局上界则只控制函数的模：在指数因子衰减的方向上，上界中的第一项不再占主导，估计退化为代数型的界。
]

沿正实轴，指数因子恒为正且余项相对主项可忽略，于是扇形估计直接给出渐近等价。

#corollary[正实轴上的渐近等价][
设 $0 < alpha < 2$，$beta in bb(R)$。则
$ lim_(x -> +infinity) frac(E_(alpha, beta)(x), frac(1, alpha) x^((1-beta)/alpha) exp(x^(1/alpha))) = 1. $
特别地，当 $0 < alpha < 1$ 且 $beta = alpha$ 时，主项化为 $alpha^(-1) x^((1-alpha)/alpha) exp(x^(1/alpha))$，相应结论为其特例；此时也可直接由二次余项估计得到同一极限。实参数条件 $beta in bb(R)$ 保证 $x^((1-beta)/alpha)$ 在正实轴上取实值。
]

#proof[
固定一个容许角 $r$，正实轴整个落在正向扇形内。对 $z = x$ 应用扇形估计，用 $norm(x)^(-1)$ 除以主项的模；由于主项含有指数因子，该比值随 $x -> +infinity$ 趋于零。
]
#context metadata(counter(page).get().first()) <pages>
