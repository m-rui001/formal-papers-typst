#import "/paper/lib/preamble.typ": *
#let unit-label = "分析学"
#set document(title: "分析学（7/10）——Analysis", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[分析学（7/10）]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Analysis]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[60 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 时域外域散射、Stieltjes 积分与 Ruijsenaars–Macdonald 差分算子

设 $E$ 为有限维欧氏空间，$F = E times bb(R)$。开集 $Omega subset F$ 称为 $C^n$ 域，若每个边界点 $x_0 in partial Omega$ 附近存在仿射等距，把 $Omega$ 局部化为 $E$ 上某个函数的图像。当 $n >= 1$ 时每个 $C^n$ 域都是 Lipschitz 域，三维开球是 $C^infinity$ 域；有界 Lipschitz 域的边界具有严格为正且有限的二维 Hausdorff 测度，弱奇异核 $norm(x - y)^(-1)$ 在其上可积。

#definition[外域上的单层位势][
设 $D subset bb(R)^3$，波速 $c > 0$。Kirchhoff 推迟单层位势与出射 Helmholtz 单层位势分别定义为
$ (cal(S)_D g)(x, t) = integral_(partial D) frac(g(t - c^(-1) norm(x - y), y), 4 pi norm(x - y)) dif sigma(y) , quad (hat(S)_D phi)(x) = integral_(partial D) frac(e^(- i (xi / c) norm(x - y)), 4 pi norm(x - y)) phi(y) dif sigma(y) . $
]

以 $y_0$ 为中心的球面波 $f(t - c^(-1) norm(x - y_0)) / (4 pi norm(x - y_0))$ 是 $bb(R)^3 without {y_0}$ 上声波方程 $c^(-2) partial_(t t) u - Delta u = 0$ 的古典解。Helmholtz 核在对角线之外光滑，满足 $Delta v + (xi / c)^2 v = 0$ 与 Sommerfeld 出射条件 $norm(x) norm(partial_r v + i (xi / c) v) -> 0$；对可积密度，单层位势在 $overline(S)$ 之外继承这三条性质，对连续边界密度则在整个空间中连续。

#theorem[外域 Dirichlet 问题的单层表示][
设 $D subset bb(R)^3$ 为非空有界 Lipschitz 域，其外域 $(overline(D))^c$ 连通，$c > 0$。则：（1）若 $v$ 是 $(overline(D))^c$ 上 $Delta v + (xi / c)^2 v = 0$（$xi != 0$）的出射古典解，连续到边界且在 $partial D$ 上为零，则 $v = 0$；（2）每个因果的古典外域 Dirichlet 波解都可写成 $u = cal(S)_D g$，其中 $g$ 是 $partial D$ 上连续的因果密度，且这样的密度逐点唯一。
]

#proof[
球面上的能量通量恒为零，由此得到平方可积衰减；把解投影到各次球谐函数上，径向分量满足带离心项的二阶常微分方程，满足衰减条件的解只能为零。出射单层位势满足 Helmholtz 方程与 Sommerfeld 条件，故由（1）得到表示；时域情形经 Fourier 变换化归，并用到交换时间积分与曲面积分的 Fubini 恒等式。
]

设 $[a, b]$ 的分割 $Q$ 是 $P$ 的加细，若 $P$ 的每个节点都是 $Q$ 的节点；两个分割有公共加细，标记和则是在每个小区间中任取一点求和。

#definition[Riemann–Stieltjes 积分][
设 $a <= b$，$f$ 在 $[a, b]$ 上有界。若对每个 $epsilon > 0$ 存在分割 $P$，使对 $P$ 的任意加细 $Q$ 及任意标记点 $xi_k in [x_k, x_(k+1)]$，都有 $abs(sum_k f(xi_k) (g(x_(k+1)) - g(x_k)) - I) < epsilon$，则记 $integral_a^b f dif g = I$。
]

#theorem[Darboux 刻画][
若 $g$ 在 $[a, b]$ 上单调不减，则 $f$ 关于 $g$ 可积当且仅当上、下 Darboux–Stieltjes 积分相等，当且仅当对每个 $epsilon > 0$ 存在分割 $P$ 使 $U(P, f, g) - L(P, f, g) < epsilon$；此时积分值等于下积分。
]

#proof[加细时下和单调不减、上和单调不增，且任一下和不超过任一上和，故上下积分之差可由分割逼近；标记和夹在两者之间。]

连续函数关于单调不减的 $g$ 可积，积分对区间可加、对被积函数保序，并满足 $abs(integral_a^b f dif g) <= M (g(b) - g(a))$；半开区间示性函数的积分恰为 $g$ 在端点处的增量。常数函数 $1$ 不满足下文的加法方程，而 $z -> z^3$ 虽为奇函数且在原点消失，却同样不满足。

在平底 $y = -d$ 上方的二维定常旋转水波中，取以波速 $c$ 运动的参考系。相对流函数 $psi$ 给出速度场 $u = c + partial_y psi$、$v = - partial_x psi$，其涡度为 $- Delta psi$。若 $Delta psi = - gamma(psi)$，且 $psi$ 在自由面与平底上分别取常值，则可借助涡度原函数显式重构压强，并得到定常 Euler 方程的解；常涡度 Couette 流 $psi(x, y) = - y - y^2 / 2$ 是这一系统的显式解。

#theorem[毛细–重力波的色散极小值][
设重力 $g > 0$、水深 $d > 0$、表面张力系数 $sigma > 0$，色散关系为 $omega^2(k) = (g + sigma k^2) k "tanh"(k d)$。相速平方 $c^2(k) = omega^2(k) / k^2$ 在 $k = 0$ 处连续延拓为 $g d$，并在 $bb(R)$ 上达到严格为正的最小值。当 $sigma < g d^2 / 3$ 时极小点满足 $k^* > 0$；当 $sigma >= g d^2 / 3$ 时极小点恰为 $0$。
]

#proof[相速平方在零点与无穷远处分别收敛于 $g d$ 与 $+infinity$，故在短波区有强制性，从而取得正的最小值。临界值来自长波展开 $c^2(k) - g d = d (sigma - g d^2 / 3) k^2 + o(k^2)$，其余情形由 $tanh$ 的有理下界与对称性得到。]

#theorem[Hirota 方程的整函数解与 Ruijsenaars 交换性][
设 $f$ 为非零整函数，满足三项加法方程 $f(z + alpha) f(z - alpha) f(beta + gamma) f(beta - gamma) + f(z + beta) f(z - beta) f(gamma + alpha) f(gamma - alpha) + f(z + gamma) f(z - gamma) f(alpha + beta) f(alpha - beta) = 0$。则 $f(0) = 0$，$f$ 为奇函数且 $f'(0) != 0$，并且存在 $C, b != 0$ 与常数 $c$ 使 $f(z) = C e^(c z^2) theta(b z)$，其中 $theta$ 为奇 Riemann theta 函数。
]

#proof[在方程中取特殊的 $alpha, beta, gamma$ 即得 $f(0) = 0$ 与奇性；零点集成为加法子群，再由准周期性与零点计数确定 theta 函数，因子 $e^(c z^2)$ 与常数来自规范变换。]

由这一分类，Ruijsenaars 交换性恒等式先在 Jacobi 奇 theta 函数、正弦函数与恒等函数上分别证明，再推广到任意满足 Hirota 方程的整函数。同一框架还给出 Kajihara–Noumi 多重椭圆超几何级数的对偶变换，其串特殊化在 $a_i = - M_i delta$、$b_k = - N_k delta$ 时由终止和的归纳得到。Frobenius 的 Cauchy 型椭圆行列式求值、Desnanot–Jacobi 凝聚恒等式与移位 theta 阶乘是这些恒等式的行列式基础。

设 $M$ 为加法幺半群，作用于 $k$-代数 $R$。有限支撑的差分算子 $sum_m r_m T^m$ 构成一个 $k$-代数，并自然地作用在 $R$ 上；在由非零整函数确定的正则移位轨迹上，这一作用是忠实的。Macdonald 一侧，$q$-移位与清除 Vandermonde 因子的高阶算子在对称多项式上关于优势序是上三角的，其特征值能分离不同的 Young 图，故在一般参数下存在唯一的上三角单项式基。

== 振荡积分估计、Schauder 框架与扇形算子演算

#definition[振荡积分][设 $E$ 为复赋范空间，$phi : bb(R) -> bb(R)$ 为实值相位，$psi : bb(R) -> E$ 为振幅。称
$ I(xi) = integral_a^b e^(i xi phi(x)) psi(x) dif x $
为相位 $phi$、振幅 $psi$ 在区间 $[a, b]$ 上的振荡积分。]

相位非退化时，振荡积分随频率衰减，衰减阶由最低阶的非退化导数决定。

#theorem[Van der Corput 估计][设 $xi != 0$。若 $phi$ 在 $[a, b]$ 上二阶连续可微且 $abs(phi'(x)) >= m > 0$，则
$ norm(I(xi)) <= C m^(-1) abs(xi)^(-1) norm(psi)_infinity $；
若 $abs(phi''(x)) >= mu > 0$，则衰减阶为 $abs(xi)^(-1/2)$。一般地，若 $phi$ 为 $C^k$ 且第 $k$ 阶导数满足 $abs(phi^((k))(x)) >= mu$，则衰减阶为 $abs(xi)^(-1/k)$。]

#proof[一阶情形对相位作分部积分并利用 $abs(phi')$ 的下界；高阶情形反复分部积分，直至归结为二阶导数的情形。向量值振幅只需将纯相位积分的子区间估计与 $psi$ 的一阶导数控制结合起来。]

作为应用，一维频带化色散核
$ K(t, x) = integral_a^b e^(i (t omega(xi) + x xi)) psi(xi) dif xi $
在群速度导数一致非零时对 $x$ 一致地满足 $norm(K(t, x)) <= C abs(t)^(-1/2)$。平直相位 $phi = 0$ 时积分恒不衰减，说明曲率假设不可省。

#definition[Schauder 框架][设 $bb(K)$ 为非平凡赋范域，$E$ 为其上的赋范空间。对 $E$ 中的序列 $(a_n)$ 与连续对偶中的序列 $(b_n^*)$，令 $S_n x = sum_(k < n) b_k^*(x) a_k$。若对每个 $x in E$ 有 $S_n x -> x$，则称 $(a_n, b_n^*)$ 为 $E$ 的 Schauder 框架；若级数 $sum_n b_n^*(x) a_n$ 无条件收敛于 $x$，则称为无条件 Schauder 框架。]

#theorem[框架的基本性质][设 $E$ 完备，$(a_n, b_n^*)$ 为 Schauder 框架。则部分和算子范数一致有界，框架常数 $K = sup_n norm(S_n)$ 满足 $K >= 1$；框架向量的闭线性张成等于 $E$，从而 $E$ 可分。若部分和逐点收敛到连续线性同构 $S$，则 $(S^(-1) a_n, b_n^*)$ 以及把对偶序列与 $S^(-1)$ 复合所得的序列都是 Schauder 框架；在完备空间上，这一条件也等价于部分和逐点收敛到某个双射。]

#proof[一致有界性由 Banach–Steinhaus 定理给出；张成性由部分和的极限落在闭线性张成之中得到；同构搬运则是把 $S^(-1) S_n x -> x$ 改写为新的展开式。]

局部化核 $(1 + abs(x - y))^(-s)$ 的行和由常数 $C_s = 2 sum_(k >= 0) (k + 1)^(-s)$ 控制：该级数在 $s > 1$ 时收敛，在 $s <= 1$ 时发散；对 $delta$-分离集 $Q$，有 $sum_(n in Q, n != m) (1 + abs(n - m))^(-s) <= C_s / delta^s$。若一对 $(a_n, b_n^*)$ 满足 $abs(b_n^*(a_n)) >= c > 0$ 且 $abs(b_n^*(a_m)) <= A (1 + abs(n - m))^(-s)$，则称之内蕴局部化；此时它可分成有限多个对角占优子族，因此内蕴局部化的有界下界近似 Schauder 框架是近似 Riesz 序列，而一般框架则未必如此。按 $l^p$ 分析与合成算子的有界性与双射性，可依次定义 $p$-近似 Bessel 对、$p$-近似 Schauder 框架、$p$-近似 Riesz 基与 $p$-正交规范基。在 Hilbert 空间中，若无条件 Schauder 框架的两族向量范数都有正下界，则它们各自成为 Hilbert 框架。

#definition[扇形算子][设 $X$ 为复赋范空间，$A$ 为闭稠定线性算子。称 $A$ 为角 $omega in [0, pi)$ 的扇形算子，若其谱含于闭扇形 $overline(Sigma)_omega = lr(\{0\} union \{ z in bb(C) | abs(arg z) <= omega \})$，且对每个 $omega < theta < pi$，在闭扇形 $overline(Sigma)_theta$ 之外有 $norm(z R(z, A)) <= K_theta$。]

#theorem[遍历分解与对偶][设 $A$ 为复 Banach 空间 $X$ 上角 $omega$ 的扇形算子。则 $op("ker") A$ 与 $overline(op("ran") A)$ 的交为 $\{0\}$；若 $X$ 自反，则 $X = op("ker") A plus.o overline(op("ran") A)$，且 $A$ 单射当且仅当其值域稠密。在 Hilbert 空间中，伴随 $A^dagger$ 仍是同角的扇形算子；在自反 Banach 空间中，反双对偶伴随 $A^*$ 亦然。]

#proof[负实轴上的归一化预解式 $-t(-t - A)^(-1)$ 在 $t -> infinity$ 时强收敛于恒等算子，在 $t -> 0^+$ 时于 $overline(op("ran") A)$ 上强收敛于 $0$；自反性保证两个闭子空间之和为全空间。对偶的结论由预解式的伴随关系得到。]

记 $Sigma_theta$ 为开扇形，$H^infinity_0(Sigma_theta)$ 为其中在 $0$ 与 $infinity$ 两处以多项式速率衰减的全纯函数构成的理想。取 $omega < gamma < theta$，沿扇形边界 $Gamma_gamma$ 的 Dunford 积分
$ f(A) = (2 pi i)^(-1) integral_(Gamma_gamma) f(z) R(z, A) dif z $
与角度无关，并与限制到较窄扇形相容，满足乘法性 $(f g)(A) = f(A) g(A)$。把它扩张到含单位元的子代数 $H^infinity_0(Sigma_theta) plus.o "span" lr(\{1, R_(-1)\})$，扩张演算把预解式符号映为算子预解式；$A$ 具有有界 $H^infinity(Sigma_theta)$ 演算当且仅当该扩张演算连续。

#theorem[解析半群与扇形生成元][设 $S$ 为复 Banach 空间上的复线性 $C_0$-半群，$G$ 为其复生成元，$0 <= omega < pi/2$。则 $-G$ 为角 $omega$ 的扇形算子当且仅当 $S$ 有界且可延拓为开扇形 $Sigma_(pi/2 - omega)$ 上的有界全纯算子族；特别地，$S$ 为有界解析半群当且仅当 $-G$ 为某个角 $omega in (0, pi/2)$ 的扇形算子。]

#proof[扇形一侧由 Dunford–Hankel 轮廓积分构造 $e^(-z A)$：它在 $Sigma_(pi/2 - gamma)$ 上全纯，在较小扇形上一致有界，在 $0^+$ 处强连续，并满足生成元方程。反向则由解析延拓的 Cauchy 估计与半群律推出预解式的扇形界。]

沿轮廓积分求导可得热单项式演算恒等式 $G_k(z A) x = (-z)^k frac(d^k, d z^k)(e^(-z A) x)$，其中 $G_k(z) = z^k e^(-z)$；相应地，有界解析半群满足抛物光滑化估计 $t norm(G S(t)) <= M$。在迭代定义域空间 $D_k(G)$（赋以图范数 $sum_(j=0)^k norm(G^j x)$）中，轨道 $t |-> S(t) x$ 属于 $C^(k-j)([0, infinity), D_j(G))$。虚轴上的预解式界 $norm(omega R(i omega, G)) <= K$ 则给出有界解析性的判别；扩张符号在 $bb(C) union \{infinity\}$ 上的取值与无界 Fredholm 谱、扩张本质谱一起，统一了预解式的谱映射与 $infinity$ 处的性态。

== Bargmann–Fock 空间的采样与插值

设 $alpha > 0$。平面高斯测度 $mu_alpha$ 是 $bb(C)$ 上以 $(alpha / pi) e^(-alpha norm(z)^2)$ 为密度的概率测度。它对可积整函数满足平均值恒等式，而单项式矩为 $integral overline(z)^m z^n dif mu_alpha(z) = n! / alpha^n$（当 $m = n$），其余情形为零。

#definition[Bargmann–Fock 空间][
$cal(F)_alpha^2(bb(C))$ 是 $L^2(bb(C), mu_alpha)$ 中可由整函数代表的元素所成的复线性子空间，其内积与范数取自 $L^2$。
]

归一化单项式 $e_n(z) = sqrt(alpha^n / n!) z^n$ 构成 $cal(F)_alpha^2(bb(C))$ 的标准正交基，于是 $norm(f)^2 = sum_(n=0)^infinity norm(f^((n))(0))^2 / (alpha^n n!)$。再生核为 $K_z(zeta) = e^(alpha overline(z) zeta)$，其归一化记作 $tilde(k)_z$；点值估计 $norm(f(z)) <= e^(alpha / 2 norm(z)^2) norm(f)$ 是最佳的，因此空间中每个函数的增长阶不超过 $2$。

框架理论是采样与插值的算子语言。设 $H$ 为希尔伯特空间，$v = (v_i)_(i in I)$ 为 $H$ 中一族向量。若对每个 $x in H$ 有
$ A norm(x)^2 <= sum_(i in I) norm(lr(chevron.l v_i, x chevron.r))^2 <= B norm(x)^2 $
（$0 < A <= B$），则称 $v$ 为 $(A,B)$-框架；只要求上界时称为 $B$-Bessel 族；若改为对一切有限支撑系数 $c$ 比较 $norm(sum_i c_i v_i)^2$ 与 $sum_i norm(c_i)^2$，则称 $(A,B)$-Riesz 序列。Bessel 族给出有界分析算子 $T_v : H -> ell^2(I)$ 及其伴随（综合算子），框架算子 $S_v = T_v^* T_v$ 是拓扑线性同构，典则对偶族 $tilde(v)_i = S_v^(-1) v_i$ 给出无条件展开，且其系数在一切综合表示中 $ell^2$-范数最小。综合算子满射当且仅当该族是框架，而对一切 $ell^2$ 系数的级数无条件收敛当且仅当该族是 Bessel 族。两个框架的完备张量积仍是框架，反之亦然；Riesz 序列、紧框架与 Parseval 框架按乘积界封闭。这些性质在连续线性同构与指标重排下不变，综合算子有非平凡核的框架即为过完备框架。

#theorem[采样与插值的框架刻画][
设 $H$ 是集合 $X$ 上的标量再生核希尔伯特空间，再生核 $k_x$ 在 $Lambda subset X$ 上不取零，并记 $tilde(k)_x = k_x / norm(k_x)$。称 $Lambda$ 为 $(A,B)$-采样集，若对每个 $f in H$ 有
$ A norm(f)^2 <= sum_(x in Lambda) norm(f(x))^2 / norm(k_x)^2 <= B norm(f)^2 $；
称 $Lambda$ 为 $M$-插值集，若每个 $c in ell^2(Lambda)$ 都可由某个 $f in H$ 实现为 $f(x) / norm(k_x) = c_x$ 且 $norm(f) <= M norm(c)$。则 $Lambda$ 为 $(A,B)$-采样集当且仅当 $(tilde(k)_x)_(x in Lambda)$ 为 $(A,B)$-框架；若该族为 $B$-Bessel 族且 $M^(-2) <= B$，则 $Lambda$ 为 $M$-插值集当且仅当 $(tilde(k)_x)$ 为 $(M^(-2), B)$-Riesz 序列。
]
#proof[采样不等式正是归一化核的框架不等式；插值一侧是综合算子的满射性，而它对偶于矩映射 $c |-> (lr(chevron.l v_i, x chevron.r))_i$ 的满射性，其界由伴随的范数给出。]

#definition[平面 Beurling 密度][
对 $Lambda subset bb(C)$ 与 $r > 0$，分别以 $n_("min")(Lambda, r)$ 与 $n_("max")(Lambda, r)$ 记闭圆盘 $overline(B)(z, r)$ 与 $Lambda$ 相交点数的下确界与上确界，并定义
$ D^(-)(Lambda) = liminf_(r -> infinity) n_("min")(Lambda, r) / (pi r^2), quad D^(+)(Lambda) = limsup_(r -> infinity) n_("max")(Lambda, r) / (pi r^2) $。
]

两个密度在平移、有限增减与有界位移下不变，满足 $D^(-)(a Lambda) = norm(a)^(-2) D^(-)(Lambda)$，并对包含关系单调。若每个半径 $r$ 的闭圆盘至多含 $Lambda$ 的 $K$ 个点，则贪心着色把 $Lambda$ 分成 $K$ 个两两距离严格大于 $r$ 的子集；有限个一致离散集之并恰好是某个尺度上圆盘计数一致的集合。非退化格 $bb(Z) omega_1 + bb(Z) omega_2$ 一致离散且有有界圆盘计数，其下密度为 $norm(op("Im")(overline(omega_1) omega_2))^(-1)$，即余体积的倒数；高斯格 $a(bb(Z) + i bb(Z))$ 的分离常数为 $norm(a)$，覆盖半径不超过 $2 norm(a)$，密度为 $norm(a)^(-2)$。

#theorem[采样定理的必要性][
设 $Lambda subset bb(C)$ 是 $cal(F)_alpha^2(bb(C))$ 的 $(A,B)$-采样集。则 $Lambda$ 是有限个一致离散集之并，并且含有一致离散子集 $Lambda' subset Lambda$ 使 $alpha / pi < D^(-)(Lambda')$；特别地 $alpha / pi < D^(-)(Lambda)$。
]
#proof[采样集必有有界圆盘计数，并可稀疏化为仍为采样集的一致离散子集。零点密度估计表明，非零函数零点集的任一子集其下密度不超过 $alpha / pi$，故下密度严格超临界的集合是唯一性集。采样性关于权参数是开条件：把 $alpha$ 略增大后 $Lambda'$ 仍为采样集，结合唯一性即得严格不等式。]

#theorem[采样定理的充分性][
设 $Lambda subset bb(C)$ 有有界圆盘计数，并含有一致离散子集 $Lambda' subset Lambda$ 满足 $alpha / pi < D^(-)(Lambda')$，则 $Lambda$ 是 $cal(F)_alpha^2(bb(C))$ 的采样集。特别地，一致离散且 $alpha / pi < D^(-)(Lambda)$ 的集合，以及满足上述条件的有限个一致离散集之并，都是采样集。
]
#proof[取 $a > 0$ 使 $alpha / pi < (a^2)^(-1) < D^(-)(Lambda')$，由有界位移注入把方格 $a(bb(Z) + i bb(Z))$ 嵌入 $Lambda'$。构造截断的扰动 Weierstrass 生成函数：界内的方格零点换成扰动点，其余保留方格 sigma 函数的因子分解，高斯加权模的双侧对数估计给出与扰动和截断无关的常数。再用留数写出 Lagrange 插值系数并控制其 $ell^2$ 范数，即得归一化核族的框架不等式，最后由采样与框架的等价性得出结论。]

#corollary[格与临界密度][
对高斯格 $a(bb(Z) + i bb(Z))$，$norm(a)^2 < pi / alpha$ 时它是采样集，$pi / alpha < norm(a)^2$ 时它是插值集；一般格的情形由余体积条件给出。同时为采样集与插值集的集合满足 $D^(-)(Lambda) = D^(+)(Lambda) = alpha / pi$，而归一化核族成为 Riesz 基当且仅当这两种性质同时成立。对格而言，唯一性集条件等价于 $alpha / pi <= D^(-)(Lambda)$，即 $alpha$ 与余体积之积不超过 $pi$。
]

Fock–Carleson 测度的三种刻画（嵌入有界、Berezin 变换有界、任一固定半径上的圆盘质量一致有界）是上述框架语言在测度上的翻版，并给出归一化核族的 Bessel 性判别。插值集必一致离散：若 $Lambda$ 为 $M$-插值集，则相异两点满足 $norm(x - y) >= sqrt((1 / alpha) log(M^2 / (M^2 - 1)))$，特别地 $M > 1$。最后，酉的 Bargmann 变换把 $L^2(bb(R))$ 的重标 Hermite 函数送到上述单项式，并把平移与调制送到 Weyl 平移；Weyl 平移与伸缩分别给出采样集与插值集在平移下的不变性及在尺度变换下的协变性。空间对权参数单调，且逐点乘积满足 $cal(F)_alpha^2 dot cal(F)_beta^2 subset cal(F)_(alpha + beta)^2$。

== 强连续半群：构造、逼近、稳定性与遍历

设 $X$ 为赋范空间。一族有界线性算子 $(S(t))_(t >= 0)$ 称为 $X$ 上的强连续半群，若 $S(0) = "id"$，$S(s+t) = S(s) S(t)$，且对每个 $x in X$ 有 $S(t) x -> x$（$t -> 0^+$）。其无穷小生成元是线性算子 $A$，定义域由使 $t^(-1) (S(t) x - x)$ 在 $t -> 0^+$ 时有极限的 $x$ 组成。若存在 $M >= 1$ 与 $omega in bb(R)$ 使 $norm(S(t)) <= M e^(omega t)$，则称 $(omega, M)$ 为增长界。

#definition[预解式与 Yosida 逼近][对闭算子 $A$，记 $rho(A)$ 为使 $lambda "id" - A$ 为双射的 $lambda$ 全体，并令 $R(lambda, A) = (lambda "id" - A)^(-1)$。对 $mu > omega$ 置 $A_mu = mu (mu R(mu, A) - "id")$。]

半群的基本构造包括时间重标度、直积、不变子空间上的限制以及沿连续线性等价的相似搬运：它们分别把生成元变为 $c A$、按坐标作用、限制在闭不变子空间上，并保持增长界。对偶与伴随半群是另一类构造：在自反空间上，对偶半群仍为强连续半群；Hilbert 空间上由内积得到的伴随半群满足 $norm(S(t)^dagger) = norm(S(t))$，其生成元正是 $A$ 的伴随，预解式满足 $R(lambda, A^dagger) = R(overline(lambda), A)^dagger$，谱与预解集也相互对应。

#theorem[Yosida 逼近与 Trotter–Kato 定理][设 $S$ 的增长界为 $(omega, M)$。则对 $mu > max(omega, 0)$ 与 $t >= 0$ 有 $norm(e^(t A_mu)) <= M e^(t mu omega / (mu - omega))$；当 $mu -> +infinity$ 时 $A_mu x -> A x$（$x in D(A)$），且 $e^(t A_mu) x -> S(t) x$ 在每个紧时间区间上一致。若半群 $S$ 与族 $T_i$ 具有公共增长界，且在某个 $mu_0 > omega$ 处 $R(mu_0, A_(T_i)) x -> R(mu_0, A) x$，则 $T_i(t) x -> S(t) x$ 在紧时间区间上一致；反之，沿可数生成的滤子，点态收敛蕴含预解式收敛。]

闭凸集的不变性同样由预解式刻画：闭凸集 $C$ 在所有 $S(t)$ 下不变，当且仅当它在所有 $mu R(mu, A)$（$mu > max(omega, 0)$）下不变；闭凸锥情形可把 $mu R(mu, A)$ 换成 $R(mu, A)$。

#theorem[Duhamel 公式与非齐次问题][设 $A$ 生成 Banach 空间上的强连续半群，$f$ 在 $[0, infinity)$ 上连续。则 $u(t) = S(t) x + integral_0^t S(t - s) f(s) dif s$ 是 $u' = A u + f$、$u(0) = x$ 的唯一温和解；若 $x in D(A)$、$f(s) in D(A)$ 且 $s mapsto A f(s)$ 连续，则它是经典解。]

有界扰动 $B$ 的生成元是 $A + B$，增长界为 $(omega + M norm(B), M)$；若 $B$ 与每个 $S(t)$ 交换，则增长界改进为 $(omega + norm(B), M)$，且 $S(t)$ 可展开为 Dyson–Phillips 迭代积分级数，在算子范数下收敛并带阶乘余项估计。同类的变易常数公式给出抽象边界控制系统的 Fattorini 温和解与常定义域非自治发展族的 Kato 理论；后者的 Duhamel 解连续，并在生成元具有 Lipschitz 导数时具有经典正则性。

#theorem[稳定性的谱刻画][设 $S$ 为复 Hilbert 空间上一致有界的复线性强连续半群，生成元为 $A$。则 $S$ 一致指数稳定当且仅当 $i bb(R) subset rho(A)$ 且 $norm(R(i omega, A))$ 关于 $omega$ 一致有界；对任意 $alpha > 0$，$S$ 为 $alpha$ 阶多项式稳定当且仅当 $i bb(R) subset rho(A)$ 且 $norm(R(i omega, A)) = O((1 + abs(omega))^alpha)$。]

在 Banach 空间上，一致指数稳定等价于每个轨道的 $p$ 次幂范数在 $(0, infinity)$ 上可积（$1 <= p < infinity$）。若 $A$ 有紧预解式，则谱为纯点谱；若压缩半群满足 $sigma(A) inter i bb(R)$ 可数且 $A$ 没有纯虚特征值，则它强稳定。指数二分由与半群交换的幂等投影刻画，并在 Banach 空间上等价于时间一算子的谱不交单位圆。解析性方面，一致有界半群为有界解析半群当且仅当 $norm(A S(t)) <= C / t$（$t > 0$），此时 $-A$ 是某个角度的扇形算子。

#theorem[平均遍历定理][设 $S$ 是 Banach 空间上一致有界的强连续半群，$C(t) x = t^(-1) integral_0^t S(s) x dif s$。则 $C(t) x$ 收敛的 $x$ 构成闭子空间，它是不动点子空间与生成元值域闭包的直和；$C(t) x$ 收敛当且仅当 Abel 平均 $lambda R(lambda, A) x$ 收敛，且二者极限相同。]

Eberlein 的抽象形式把这一结论推广到有界交换凸算子半群：若轨道相对弱紧，则按左整除定序的网强收敛到一个幂等投影，其值域是公共不动点集。对具有相对紧轨道的强连续群，双侧 Cesàro 平均给出平均遍历投影，相应的 Bohr–Fourier 投影族给出可数谱支集与谱合成。

双连续半群理论把上述框架搬到 Saks 空间上：在混合拓扑中强连续且范数局部等度连续的半群具有双闭且双稠定的生成元，其预解式由 Laplace 积分给出，并满足相应的 Lumer–Phillips 型生成定理。一致有界的强连续余弦算子族通过 Weierstrass 公式 $W(t) x = integral K_t(s) C(s) x dif s$ 给出强连续半群，二者生成元相同。

#example[阻尼二阶方程][设 $j : V -> H$ 为单射连续线性映射，$L$ 为 $V$ 上的闭算子，$B$ 为 $H$ 上的有界算子，则 $u'' + L u + B u' = 0$ 化为能量空间上的二分量一阶系统，其生成元定义域为 $D(L) times "range"(j)$。]

== 强连续半群：生成、正则性与稳定性

设 $(E, tau)$ 为完备 Hausdorff 局部凸空间，其拓扑由连续半范数族 $Gamma$ 生成，$A$ 为定义域稠密的无界线性算子。称 $A$ 关于 $Gamma$ 耗散，若对任意 $lambda > 0$、$p in Gamma$ 与 $x in D(A)$ 都有 $lambda p(x) <= p(lambda x - A x)$。闭的耗散算子使 $lambda I - A$ 的值域闭，而稠定的耗散算子可闭；$mu I - A$ 的值域稠密当且仅当 $mu$ 不是对偶算子 $A'$ 的特征值。

#theorem[局部凸 Lumer–Phillips 定理][若稠定的 $A$ 关于 $Gamma$ 耗散，且存在 $lambda_0 > 0$ 使 $lambda_0 I - A$ 的值域在 $E$ 中稠密，则 $A$ 的闭包生成 $E$ 上一个局部等度连续的强连续半群；若 $A$ 已闭，则生成元就是 $A$ 本身。]
#proof[用 Yosida 逼近构造等度连续的近似半群并取极限；耗散性给出压缩估计，值域稠密保证预解式存在。]

同一框架还给出对偶与弱紧性假设下的生成判据，以及准等度连续半群的 Laplace 预解表示。在实 Hilbert 空间上，这一理论化为极大单调算子的生成定理：$A$ 极大单调当且仅当 $-A$ 极大耗散，此时 $-A$ 生成唯一的压缩半群，其轨道是 $u' = -A u$ 的温和解。对有界算子 $B$，其对数范数恰为一致连续半群 $t mapsto op("exp")(t B)$ 的最优拟压缩增长指数，在 Hilbert 空间上等于厄米部分实谱的上确界。

在复 Hilbert 空间上，沿虚轴的预解范数控制半群的衰减。设 $A$ 为无界复线性算子，若 $i bb(R) subset rho(A)$ 且虚轴上的预解范数有界，则定义 $A$ 的伪谱横坐标为 $Psi(A) = (op("sup")_(omega in bb(R)) norm(R(i omega, A)))^(-1)$，否则令 $Psi(A) = 0$。总有 $Psi(A) >= 0$，且无需任何假设即有强制性不等式 $Psi(A) norm(x) <= norm(i omega x - A x)$。

#theorem[定量衰减定理][设 $S$ 是复 Hilbert 空间上的复线性压缩半群，$A$ 为其生成元，则对一切 $t >= 0$ 有 $ norm(S(t)) <= op("exp")(-t Psi(A) + pi / 2) . $]
#proof[强制性不等式给出虚轴预解范数的一致上界，再由半群的反演公式沿虚轴积分并估计振荡积分。]

在 $bb(C)$ 上，$S_alpha(t) = op("exp")(-alpha t)$ 的伪谱横坐标恰为 $alpha$，且衰减率 $-Psi(A)$ 最优。更一般地，压缩半群一致指数稳定当且仅当其生成元满足虚轴上的一致强制性下界；对任意复线性半群，一致增长界等于生成元的伪谱界。

稳定性不必一致。多项式衰减的半群满足 $i bb(R) subset rho(A)$ 与 $norm(R(i omega, A)) <= K (1 + abs(omega))^(1/alpha)$；对数衰减则对应指数型预解界 $norm(R(i omega, A)) <= C op("exp")(c abs(omega)^(1/alpha))$，且此界在阶数上最优。反过来，一致有界的复线性半群只要 $i bb(R) subset rho(A)$ 就强稳定，矩形围道估计给出定量的 Korevaar–Newman 型界。左可逆性则等价于某个时刻 $t_0 > 0$ 上 $S(t_0)$ 有界下方，也等价于指数型下界 $c op("exp")(-alpha t) norm(x) <= norm(S(t) x)$；对一致指数稳定的半群，这又等价于轨道的一致 $L^2(0, infinity)$ 下界。

正则性方面，设 $delta > 0$。称 $S$ 属于 Gevrey 类 $delta$，若对一切 $t > 0$ 与 $n$ 有 $S(t) X subset D(A^n)$，且在每个紧子区间上 $norm(A^n S(t))$ 受 Gevrey 型阶乘幂估计控制。

#theorem[Gevrey 预解判据][设 $S$ 是复 Banach 空间上的复线性强连续半群，$A$ 为其生成元。若 $0 < mu < 1$，虚轴含于预解集，且 $abs(omega)^mu norm(R(i omega, A))$ 在 $abs(omega) -> infinity$ 时有界，则 $S$ 属于 Gevrey 类 $delta$，其中 $delta > 1/mu$ 任意。]
#proof[在抛物扇形区域中解析延拓预解式，沿分数次幂轮廓作 Hankel 型围道积分并同伦变形到虚轴，用多项式乘以伸长指数的衰减界控制尾部。]

该条件还等价于 $t mapsto S(t)$ 在算子范数下无穷次可微并满足相应的导数估计。有界生成元的半群属于一切 $delta >= 1$ 的 Gevrey 类，而 $L^1(0, infinity)$ 上的右移压缩半群不属于任何 Gevrey 类；在 $ell^2$ 上，特征值为 $-(n+1)^mu + i(n+1)$ 的对角压缩半群给出无穷维的非平凡例子。

扰动理论同样由预解式控制。若 $D(A) subset D(C)$ 且 $norm(C R(mu, A)) < 1$，则 $mu$ 属于 $A + C$ 的预解集，且 $R(mu, A + C) = R(mu, A)(I - C R(mu, A))^(-1)$；这一 Neumann 级数给出无界预解有界扰动下的生成定理。Yosida 距离 $d_Y(A, B) = op("limsup")_(mu -> infinity) mu^2 norm(R(mu, A) - R(mu, B))$ 满足三角不等式并控制两个半群算子范数之差；Kurtz 定理则断言快尺度预解式收敛蕴含快尺度半群的强收敛。

半线性方程 $u' = A u + F(u)$ 的整体温和解由截断与 Grönwall 估计得到：$F$ 全局 Lipschitz 时解唯一且连续依赖初值，并给出连续动力半流；$F$ 仅局部 Lipschitz 而截断轨道有一致先验界时仍有整体半流，Yosida 逼近在紧区间上一致收敛到温和解。在 Banach 格上，正半群、非负强迫与单调比较原理给出解的序比较，其核心是正部的 Lipschitz 界与积分型 Grönwall 不等式。非自治情形下，Kato 的常定义域双曲定理保证在生成元按 $L^1$ 强 Lipschitz 变化的条件下存在唯一的发展族。

最后考虑 Hilbert 空间上的有界算子 $B$。称 $B$ 半耗散，若其厄米部分 $B_H$ 满足 $B_H <= 0$，此时 $op("exp")(-t B)$ 构成压缩半群。以 $G_m = sum_(j=0)^m (B^*)^j B_H B^j$ 定义超强制性 Gram 算子，使 $G_m >= kappa I$ 成立的最小 $m$ 称为 $B$ 的超强制性指标。

#proposition[短时渐近与超强制性][若 $B$ 的超强制性指标 $m$ 有限，则存在 $c > 0$ 使 $ norm(op("exp")(-t B)) = 1 - c t^(2m+1) + o(t^(2m+1)) quad (t -> 0^+) . $ 反之，若 $-B$ 半耗散且存在 $a, c > 0$ 使 $norm(op("exp")(-t B)) = 1 - c t^a + o(t^a)$，则 $B$ 超强制且 $a = 2m+1$。]
#proof[把 $op("exp")(-t B)$ 的 Taylor 展开代入能量耗散恒等式，用 Gram 算子的强制性控制最低阶非零项。]

具体的例子还包括 $L^1(0, infinity)$ 上生成元为 $-phi'$ 的右移压缩半群，以及由有限维 $C^1$ 向量场的流构造的 Perron–Frobenius 转移算子半群；向量场完备时这些算子构成 $L^1$ 上的等距强连续群。

== 强连续半群的增长界、逼近与谱的稳定性

设 $X$ 为赋范空间，$S = (S(t))_(t >= 0)$ 为 $X$ 上的强连续半群，其无穷小生成元记为 $A$，定义域记为 $D(A)$。称实数 $omega$ 为 $S$ 的增长指数，如果存在 $M > 0$ 使 $norm(S(t)) <= M e^(omega t)$ 对一切 $t >= 0$ 成立。

#definition[增长横坐标与一致指数稳定性][
增长横坐标定义为
$ omega_0(S) = inf lr(\{ omega in bb(R) mid exists M > 0, forall t >= 0, norm(S(t)) <= M e^(omega t) \}) , $
其值取于扩充实数。若存在 $epsilon > 0$ 使 $-epsilon$ 为 $S$ 的增长指数，则称 $S$ 一致指数稳定。
]

增长横坐标在指数平移下减少相应的量，并在相似变换下保持不变；压缩半群满足 $omega_0(S) <= 0$，由有界算子生成的一致连续半群满足 $omega_0(S) <= norm(A)$，而在完备空间上总有 $omega_0(S) < infinity$。若 $S(t_0) = 0$ 在某个 $t_0 > 0$ 成立，则 $S$ 在 $[t_0, infinity)$ 上恒为零。

#theorem[一致指数稳定的刻画与谱界][
设 $X$ 为完备赋范空间。则以下四条等价：$S$ 一致指数稳定；$omega_0(S) < 0$；当 $t -> infinity$ 时 $norm(S(t)) -> 0$；存在 $t_0 > 0$ 使 $norm(S(t_0)) < 1$。若 $X$ 为复空间，则生成元的谱界满足
$ s(A) = sup lr(\{ op("Re") z mid z in sigma(A) \}) <= omega_0(S) . $
]

#proof[
单时刻的算子范数估计经半群律即延拓为全局增长界，故只需在某个 $t_0 > 0$ 处比较 $norm(S(t_0))$ 与 $1$；谱界不等式由预解式在右半平面上的 Laplace 表示得到。
]

给定增长指数 $omega$，Feller 范数 $norm(x)_F = sup_(t >= 0) e^(-omega t) norm(S(t) x)$ 是 $X$ 上的等价范数，在该范数下 $S$ 成为压缩半群。

#theorem[半群轨道的 Taylor 展开][
设 $X$ 为实 Banach 空间，$n in bb(N)$，$x in D(A^(n+1))$，$t >= 0$。则
$ S(t) x = sum_(k=0)^n frac(t^k, k!) A^k x + frac(1, n!) integral_0^t (t - s)^n S(s) A^(n+1) x dif s . $
特别地，若 $x in D(A^2)$ 且 $ell$ 为连续线性泛函，则存在 $tau in (0, t)$ 使
$ ell (S(t) x - x - t A x) = frac(t^2, 2) ell (S(tau) A^2 x) . $
]

展开式由对轨道函数在生成元的各次幂上求导并在 $[0, t]$ 上积分得到，后一公式则由积分中值定理推出。

设 $(ell_w)_(w in W)$ 是 $X$ 上的一族连续线性泛函。若由 $ell_w x >= 0$（对一切 $w$）可推出 $ell_w (T x) >= 0$（对一切 $w$），则称 $T$ 为正的；每个 $S(t)$ 均为正时称 $S$ 为正半群。设 $q : W -> bb(R)$，若对 $x in D(A)$ 且 $ell_w x >= 0$ 恒有 $q(z) ell_z x <= ell_z (A x)$，则称生成元被 $q$ 从下控制。此时对任意满足 $ell_w x >= 0$ 的 $x in X$ 及 $0 <= t_0 <= t_1$，有
$ e^((t_1 - t_0) q(z)) ell_z (S(t_0) x) <= ell_z (S(t_1) x) . $

这一比较还可提升到锥上确界延拓。设 $cal(S) subset W -> bb(R)$ 为锥，$cal(D)$ 为定义域，延拓值定义为 $sup lr(\{ cal(A) g (x) mid g in cal(D) inter cal(S), g <= f \})$，取于扩充实数；使该上确界对每个 $x$ 都有限的函数构成有效域。若 $cal(D) inter cal(S)$ 含有一切有界非负函数且含于有界函数类，则积分表示 $cal(A) g (x) = integral g dif mu$ 可延拓到有效域上的非负可测函数，且上述指数比较在延拓后仍成立。

作为具体的例子，取 $1 <= p < infinity$ 与 $g in bb(R)$。在 $L^p(bb(R))$ 上，右移 $S_0(t) f(x) = f(x - g t)$ 构成等距的强连续群，每个算子的范数恰为 $1$；当 $g != 0$ 时其生成元为 $-g f'$，定义域恰由局部绝对连续且导数属于 $L^p(bb(R))$ 的函数组成。对 $alpha > 0$，伸缩算子 $cal(H) f(x) = c f(alpha x)$ 在 $L^p(bb(R))$ 上的范数恰为 $abs(c) alpha^(-1/p)$，在有界一致连续函数空间 $C_"ub"(bb(R))$ 上范数恰为 $abs(c)$，而相应平移群的生成元定义域为 $C_"ub"^1(bb(R))$。在这两个空间上，非负函数构成闭凸锥，在 $(-infinity, 0]$ 上为零的函数构成闭子空间。

设 $X$ 为复 Hilbert 空间，$A$ 为无界自伴算子，$U(t) = e^(i t A)$。设观测算子 $C$ 在图 $cal(G)(A) subset X times X$ 上有界。称 $C$ 可容许，如果存在 $T_0 > 0$ 与 $K >= 0$ 使 $integral_0^(T_0) norm(C (U(t) x, A U(t) x))^2 dif t <= K^2 norm(x)^2$ 对一切 $x in D(A)$ 成立；此时观测轨道定义从 $X$ 到 $L^2(0, T_0; Y)$ 的有界算子；若某个时刻 $T > 0$ 有反向的下界，则称系统在该时刻精确可观。Hautus 预解式估计是指存在 $M, m > 0$ 使
$ norm(x)^2 <= M norm(A x - lambda x)^2 + m norm(C x)^2 $
对一切 $x in D(A)$ 与 $lambda in bb(R)$ 成立。例如在 $bb(C)^2$ 上取 $A = op("diag")(0, 1)$，观测 $C_0 x = x_1 + x_2$ 满足该估计，而 $C_1 x = x_1$ 因不可见的特征向量 $(0, 1)$ 而不满足，相应系统在 $T = 1$ 时也不精确可观。

#definition[变空间逼近序列][
设 $Z$ 为赋范空间，$Z_n$ 为一列赋范空间，$P_n : Z -> Z_n$ 与 $E_n : Z_n -> Z$ 为连续线性算子。称 $(Z_n, P_n, E_n)$ 为 $Z$ 的逼近序列，如果 $P_n E_n = "id"_(Z_n)$，对每个 $z in Z$ 有 $norm(P_n z) -> norm(z)$，且存在常数 $mu_p, mu_e > 0$ 使 $norm(P_n) <= mu_p$ 与 $norm(E_n) <= mu_e$ 成立。若 $norm(P_n x - x_n) -> 0$，则记为 $x_n -> x$。
]

#theorem[变空间 Trotter–Kato 定理][
设 $Z$ 为完备空间，$(Z_n, P_n, E_n)$ 为其逼近序列，$S_n$ 与 $S$ 分别为 $Z_n$ 与 $Z$ 上的强连续半群，并具有统一的增长界 $(omega, M)$。则以下两条等价：对每个 $t >= 0$ 与 $x_n -> x$ 有 $E_n S_n(t) x_n -> S(t) x$；存在 $mu_0 > omega$，使对每个 $x in Z$ 有 $E_n R(mu_0, A_n) P_n x -> R(mu_0, A) x$。
]

#proof[
充分性由预解式的 Laplace 表示与稠密性论证得到，必要性由生成元的预解式表示得到；若预解式收敛只在生成元定义域的一个核上验证，结论同样成立。
]

在逐点强收敛 $E_n B_n u -> B u$ 下有 $norm(B) <= mu_e op("limsup") norm(B_n)$，而定义域完备时 $B_n$ 的范数一致有界。增长界也沿逼近转移：若 $norm(S_n(t)) <= M_n e^(omega_n t)$ 且 $M_n -> M$、$omega_n -> omega$，则 $S$ 以 $omega$ 为增长指数，常数可取 $mu_p mu_e M$。在 $ell^2(bb(N))$ 上以截断空间 $bb(R)^n$ 逼近时，对角衰减半群 $e^(-t(k+1)) x_k$ 的截断满足核相容性；但仅有 $P_n E_n = "id"$ 与 $norm(P_n z) -> norm(z)$ 并不能保证 $E_n P_n z -> z$。结论还可限制在闭子空间 $Y <= X$ 上：预解式在 $Y$ 上沿任意滤子的收敛推出半群在 $Y$ 上逐点强收敛，而极限预解式的值域可刻画 $Y$。

#theorem[Vishik 谱持久性][
设 $(S_nu)_(nu >= 0)$ 是复 Banach 空间 $X$ 上的一族复线性强连续半群，具有统一增长界 $(omega, M)$，并在 $nu = 0$ 处强右连续，$C$ 为紧算子。若 $mu_0$ 是 $A_0 + C$ 的特征值，相应特征向量 $w_0 != 0$，则对每个 $delta > 0$ 与 $nu_0 > 0$，存在 $0 < nu <= nu_0$ 及 $A_nu + C$ 的特征对 $(z, w)$，使 $norm(z - mu_0) < delta$ 且 $op("Re") z > omega$。
]

#proof[
Birman–Schwinger 原理指出，对 $z in rho(A)$，$z$ 是 $A + C$ 的特征值当且仅当 $1$ 是 $R(z, A) C$ 的特征值。强右连续性结合 $C$ 的紧性给出 $R(z, A_nu) C$ 在右半平面紧集上按算子范数一致收敛，再由紧算子谱的稳定性得到结论。
]

特征向量非零这一条件不可省略：恒等半群配以 $C = 0$ 满足其余假设，却没有特征值。收缩半群的情形取 $omega = 0$ 与 $M = 1$。

== 增生算子、非线性发展方程与 Kato 双曲发展族

设 $E$ 为实赋范空间。对 $k, z in E$ 令 $q(t) = (norm(k + t z) - norm(k)) / t$。范数的凸性保证 $q$ 在 $(0, infinity)$ 上单调不减，因而右极限 $lim_(t -> 0^+) q(t)$ 存在并等于其下确界。在实内积空间中，括号化为 $lr(chevron.l z, k chevron.r)_+ = (z, k) / norm(k)$（$k != 0$），其中 $(z, k)$ 表示内积。

#definition[半内积括号与增生算子][
上、下半内积括号分别定义为
$ lr(chevron.l z, k chevron.r)_+ = op("inf")_(t > 0) q(t), quad lr(chevron.l z, k chevron.r)_- = - lr(chevron.l -z, k chevron.r)_+ . $
多值算子 $A$ 的图为 $lr(\{ (x, u) | u in A x \})$，有效定义域为 $D(A) = lr(\{ x | A x != emptyset \})$。称 $A$ 为增生的，若对任意 $u in A x$、$v in A y$ 与 $t > 0$ 有
$ norm(x - y) <= norm(x - y + t (u - v)) . $
若 $A$ 增生，且对每个 $t > 0$ 与每个 $z in E$，方程 $x + t u = z$（$u in A x$）有解，则称 $A$ 为 $m$-增生的。
]

#lemma[括号的性质与预解式][
括号关于 $(z, k)$ 联合上半连续，并满足径向平移恒等式
$ lr(chevron.l z + alpha k, k chevron.r)_+ = lr(chevron.l z, k chevron.r)_+ + alpha norm(k) . $
算子 $A$ 增生当且仅当 $lr(chevron.l u - v, x - y chevron.r)_+ >= 0$（$u in A x$，$v in A y$）。若 $A$ 是 $m$-增生的，则预解式 $J_t = (I + t A)^(-1)$ 对 $t > 0$ 是 $1$-Lipschitz 的，且 $A$ 的图在 $E times E$ 中是闭的。
]

#proof[前两条由凸函数的单调差商直接得到；第三条把增生不等式用于 $J_t z$ 与 $J_t w$ 的两个解对，闭图性则由括号的上半连续性与非负性的极限封闭性推出。]

在内积空间中，增生性等同于单调性 $lr(chevron.l u - v, x - y chevron.r) >= 0$。$m$-增生算子的典型例子是 $x mapsto x^3$ 与多值符号函数 $x mapsto op("sgn")(x)$，而 $x mapsto -x$ 不是增生的。

对于含有限个跳跃点的轨道，需要分片连续函数空间 $op("PC")([a, b]; X)$：其中的函数在 $[a, b] without J$ 上连续，在每个跳跃点左连续并有右极限。它关于一致范数成为 Banach 空间；每个分片连续函数在 $[a, b]$ 上一致有界，并在 $(a, b]$ 上 Bochner 可积。

为研究发展包含 $u'(t) + A u(t) in f(t)$，取 $[0, T]$ 的严格递增分割并构造隐式 Euler 链
$ (u_(i+1) - u_i) + h_i v_i = h_i f_i, quad v_i in A u_(i+1) . $
可积函数可由有界的全局 Lipschitz 函数在 $L^1$ 中任意逼近，避开零测集的采样引理保证采样 $epsilon$-离散化的存在。Kobayashi 双指标估计比较两条不同分割上的 Euler 链，是温和解理论的核心工具。

#definition[温和解][
设 $f$ 在 $[0, T]$ 上可积。称连续函数 $u : [0, T] -> E$ 为初值问题 $u' + A u in f$、$u(0) = u_0$ 的温和解，若对每个 $epsilon > 0$ 存在步长不超过 $epsilon$ 的采样离散化与隐式 Euler 链，其分片常值延拓在 $[0, T]$ 上一致逼近 $u$。
]

#theorem[Crandall–Liggett–Bénilan 生成定理][
设 $E$ 为实 Banach 空间，$A$ 为增生算子，并在对正数倍加法封闭的子集 $C$ 上满足值域条件；特别地，$m$-增生算子满足该条件。若 $f in L^1([0, T]; E)$ 几乎处处取值于 $C$ 且 $u_0 in C$，则初值问题存在唯一的温和解。把各区间 $[0, m + 1]$ 上的解拼接起来，即得 $[0, infinity)$ 上唯一的整体温和解。
]

#proof[由采样离散化与隐式 Euler 链的存在唯一性得到一族 $epsilon$-近似解，Kobayashi 双指标估计给出它们的一致 Cauchy 性，极限即为温和解；唯一性来自 Bénilan 积分压缩不等式 $norm(u(t_2) - v(t_2)) <= norm(u(t_1) - v(t_1)) + integral_(t_1)^(t_2) norm(f(tau) - g(tau)) dif tau$。]

温和解的取值落在 $D(A)$ 的闭包中，且解在每个子区间上的限制仍是温和解。强解是指取值于 $overline(D(A))$、连续且具有弱时间导数并几乎处处满足包含关系的解，古典解还要求在 $(0, T)$ 上连续可微。古典解必为强解，强解几乎处处可微且必为温和解；反之，若 $A$ 由闭集上的连续算子给出，则温和解满足 Bochner 积分方程，进而成为强解，当 $f$ 连续时成为古典解。

分数幂从另一方向刻画线性半群。设 $(S(t))_(t >= 0)$ 为复 Banach 空间 $X$ 上一致有界的复线性 $C_0$-半群，生成元为 $A$。若 $0 in rho(A)$，则对 $0 < theta < 1$ 有 Balakrishnan 负幂
$ (-A)^(-theta) = (sin(pi theta) / pi) integral_0^infinity s^(-theta) R(s, A) dif s , $
它满足矩不等式、互补合成律 $(-A)^(-theta) (-A)^(-(1 - theta)) = R(0, A)$ 与次单位合成律，并与预解式交换。若不假设 $0 in rho(A)$，则改用有界算子 $P = I - R(1, A)$，其分数幂由
$ P^theta = (sin(pi theta) / pi) integral_0^infinity s^(theta - 1) P R_P(s) dif s $
给出，其中 $R_P(s) = (s + 1)^(-1) I + (s + 1)^(-2) R(s / (s + 1), A)$；一般指数 $r >= 0$ 的 $P^r$ 由整数幂与分数部分复合而成，它与 $S(t)$ 及 $R(z, A)$ 交换，并满足矩插值不等式。

#theorem[Batty–Chill–Tomilov 多项式稳定性][
设 $S(t)$ 为复 Hilbert 空间 $H$ 上一致有界的复线性 $C_0$-半群，生成元为 $A$，虚轴除原点外属于预解集。若预解式在虚轴原点附近满足幂型增长条件，则半群作用于适当阶数的 Balakrishnan 负幂后按多项式速率衰减；对定义域中的向量同样如此。
]

#proof[把预解式在虚轴上的界与分数幂的矩插值不等式结合，先得到 $S(t) P^d (I - A)^(-d)$ 的一阶衰减，再用高阶矩插值导出一般速率。]

最后考虑 Kato 的双曲非自治构造。设 $A(t)$ 是实 Hilbert 空间 $H$ 上的闭算子族，其定义域恒等于固定闭算子 $A_0$ 的定义域，并生成满足 Kato 稳定性条件的 $C_0$-半群。在等距网格上取分片常值的步进，即得步进发展算子 $U_n(t, s)$。

#theorem[Kato 双曲发展族][
在上述条件下，步进发展算子 $U_n(t, s)$ 在演化单纯形 $lr(\{ (t, s) | 0 <= s <= t <= T \})$ 上对每个向量一致 Cauchy，其强极限 $W(t, s)$ 满足 $W(t, t) = I$、余循环恒等式 $W(t, s) W(s, r) = W(t, r)$、Kato 指数增长界与联合强连续性。
]

#proof[关键在于图空间：$lambda I - A(t)$ 是图空间到 $H$ 的同构，其逆在 $[0, T]$ 上一致有界且关于时间 Lipschitz 连续。离散扰动链由离散 Gronwall 不等式、Volterra 变易恒等式与一致 $L^1$ 强收敛引理控制，网格间的 Cauchy 差估计给出强极限。]

强极限还满足反向 Bochner 积分恒等式，由此得到图空间上的限制算子族与前向可微性；扰动算子 $B_0(t) = - B(t) (lambda I - A(t))^(-1)$ 在 $[0, T]$ 上强 Bochner 可积，使 Picard–Neumann 型的 Volterra 级数一致收敛。

== 加权历史空间、闭增生形式与半群稳定化

设 $H$ 为实 Hilbert 空间，$kappa : [0, infinity) -> (0, infinity)$ 为连续、可积、严格为正且单调不增的记忆核。加权历史空间 $L^2_kappa((0, infinity); H)$ 是关于测度 $kappa(s) dif s$ 的平方可积函数空间，内积为 $lr(chevron.l eta, xi chevron.r) = integral_0^infinity kappa(s) lr(chevron.l eta(s), xi(s) chevron.r) dif s$。常数嵌入与加权积分映射都是有界算子，指数 Volterra 算子 $V f(s) = integral_0^s e^(y - s) f(y) dif y$ 的范数不超过 $1$。

#definition[加权历史空间与历史移位算子][
设 $kappa$ 为上述记忆核。历史移位算子 $T$ 由 $T eta = - eta_s$ 给出，其定义域 $D(T)$ 由 $L^2_kappa((0, infinity); H)$ 中具有弱导数 $eta_s in L^2_kappa((0, infinity); H)$ 且在 $s = 0$ 处迹为零的元素组成，等价地，$eta(s) = integral_0^s eta_s(y) dif y$ 几乎处处成立。
]

若核还满足指数衰减条件，即存在 $delta > 0$ 使 $kappa'(s) <= - delta kappa(s)$（$s > 0$），则对 $eta in D(T)$ 有分部积分恒等式 $integral_0^infinity kappa(s) (T eta)(s) dif s = integral_0^infinity kappa'(s) eta(s) dif s$ 及相应的 Cauchy–Schwarz 型估计。

#proposition[移位算子的耗散性与预解式][
设核满足指数衰减条件。则对每个 $eta in D(T)$，
$ lr(chevron.l T eta, eta chevron.r) = frac(1, 2) integral_0^infinity kappa'(s) norm(eta(s))^2 dif s <= - frac(delta, 2) norm(eta)^2, $
特别地 $T$ 是耗散算子。对任意 $theta in H$ 与 $f in L^2_kappa((0, infinity); H)$，函数
$ eta(s) = (1 - e^(-s)) theta + integral_0^s e^(y - s) f(y) dif y $
属于 $D(T)$，并满足 $eta - T eta = theta + f$。
]

#proof[
耗散恒等式由弱导数的定义与 $s = 0$ 处迹为零对加权积分作分部积分得到；预解式则是沿特征线积分并利用边界迹条件直接解出。
]

边界迹条件不可省：对核 $kappa(s) = e^(-s)$，常值函数 $eta(s) = 1$ 属于 $L^2_kappa$ 却不属于 $D(T)$，而 $eta(s) = 1 - e^(-s)$ 属于 $D(T)$ 且 $lr(chevron.l T eta, eta chevron.r) = - 1/6 < 0$；频率 $omega != 0$ 的周期模态 $(i omega)^(-1)(1 - e^(- i omega s)) z$ 的实部与虚部同样落在 $D(T)$ 中。

设 $X$ 为实 Banach 空间，$S$ 为其上的强连续半群，$A$ 为生成元。半线性问题 $u'(t) = A u(t) + f(t, u(t))$，$u(0) = x$ 的温和解是指在 $[0, T]$ 上连续且满足 $u(t) = S(t) x + integral_0^t S(t - s) f(s, u(s)) dif s$ 的函数；把时间截断到 $[0, T]$ 即可把这样的解延拓为 $(0, infinity)$ 上的非齐次温和解。

#theorem[Carathéodory–Bielecki 适定性][
设 $X$ 为实 Banach 空间，$S$ 为强连续半群，$T >= 0$。若 $f : [0, T] times X -> X$ 满足 Carathéodory 条件，并且对每条连续轨道存在 $mu in L^1([0, T])$ 使
$ norm(f(s, x_1) - f(s, x_2)) <= mu(s) norm(x_1 - x_2), $
则对每个初值 $x in X$，上述半线性问题在 $[0, T]$ 上存在唯一温和解。
]

#proof[
对 $L^1$ 权作 Bielecki 变换把积分算子变成压缩映射，再用不动点定理得到存在唯一性；全局 Lipschitz 的自治情形是其特例。
]

Lipschitz 条件不可减弱：在 $X = bb(R)$、$A = 0$ 时，非线性项 $g(y) = 2 sqrt(max(y, 0))$ 初值为零时同时有 $u_1 = 0$ 与 $u_2(t) = t^2$ 两个温和解。若 $S$ 为实 Hilbert 空间上的压缩半群，Yosida 正则化给出的二次型能量估计还推出平移后的指数衰减界、耗散稳定性与唯一性及均匀逼近适定性。

复 Hilbert 空间上的闭增生形式是扇形算子与压缩半群的标准来源。

#definition[闭增生形式][
复 Hilbert 空间 $H$ 上的稠定半双线性形式 $a$ 称为闭增生形式，若对一切 $u in D(a)$ 有 $op("Re") a(u, u) >= 0$，且 $D(a)$ 关于形式范数 $norm(u)_a = sqrt(op("Re") a(u, u) + norm(u)^2)$ 完备。若存在 $delta > 0$ 使 $delta norm(u)^2 <= op("Re") a(u, u)$，则称 $a$ 是 $delta$-强制的。
]

形式范数由内积 $lr(chevron.l u, v chevron.r)_a = (a(v, u) + overline(a(u, v))) / 2 + lr(chevron.l u, v chevron.r)$ 诱导。取伴随形式与作非负平移都保持闭增生性，且平移量 $kappa > 0$ 时得到 $kappa$-强制形式。

#theorem[Kato 第一表示定理][
设 $a$ 为复 Hilbert 空间 $H$ 上的闭增生形式。则存在闭稠定算子 $L$，使得 $u in D(L)$ 当且仅当 $u in D(a)$ 且存在 $F in H$，使对一切 $v in D(a)$，$a(u, v)$ 由 $F$ 与 $v$ 的内积给出，此时 $L u = F$。算子 $-L$ 生成强连续压缩半群，其复生成元即 $-L$；$L$ 的伴随恰为伴随形式 $a^*(u, v) = overline(a(v, u))$ 所关联的算子。若 $a$ 是强制的，则 $L$ 是角度严格小于 $pi/2$ 的扇形算子，一般情形下 $L$ 是角度为 $pi/2$ 的扇形算子。
]

#proof[
闭性与稠密性由形式范数下的完备性与稠密性推出，m-耗散性来自正平移预解式的存在；扇形性则由 $L + lambda I$ 的数值域估计得到。
]

在 Hilbert 空间上，闭稠定算子 $A$ 满足 $A^(**) = A$ 与 $R(overline(z), A^*) = R(z, A)^*$，因而预解集关于共轭对称且预解式范数不变。复线性强连续半群的伴随半群仍为复线性，其生成元正是生成元的伴随。

#theorem[Prüss 增长横坐标定理][
设 $S$ 为复 Hilbert 空间 $H$ 上的复线性强连续半群，$A$ 为其生成元。若存在 $omega_0 in bb(R)$，使半平面 $lr(\{ z in bb(C) | omega_0 < op("Re") z \})$ 含于 $A$ 的预解集，且预解式在该半平面上一致有界，则对每个 $r > omega_0$ 存在 $M$ 使 $norm(S(t)) <= M e^(r t)$（$t >= 0$）。因此 $S$ 的增长横坐标等于使这一条件成立的 $omega$ 的下确界。
]

#proof[
先由平方预解式的 Laplace 表示与竖直线上的 Plancherel 估计得到预解式的 $L^2$ 界，再利用半平面上的解析性与一致有界性把该界转成半群的指数增长界。
]

可观测性理论在复 Hilbert 空间的状态空间 $X$ 与输出空间 $Y$ 上展开。观测算子 $C : D(A) -> Y$ 称为图有界的，若存在 $K >= 0$ 使 $norm(C x) <= K (norm(x) + norm(A x))$；图有界性保证轨道输出连续且局部可积，可容许性刻画输出的长时间平方可积性。Hautus 判别由 Lyapunov 不等式推出扰动半平面上的可观测性，并给出 Russell–Weiss 型频域判据。

#theorem[Slemrod–Komornik 快速指数稳定化][
设 $U(t)$ 为复 Hilbert 空间 $H$ 上的酉强连续群，$B : E -> H$ 为有界算子，并在 $[0, T]$ 上具有精确可观测性：存在 $delta > 0$ 使
$ delta^2 norm(phi)^2 <= integral_0^T norm(B^* U(- tau) phi)^2 dif tau. $
则对任意给定的 $lambda > 0$，加权 Gram 算子
$ D_(T, lambda) phi = integral_0^T e^(- 2 lambda tau) U(- tau) B B^* U(- tau)^* phi dif tau $
是可逆的有界算子，反馈 $K = - B^* D_(T, lambda)^(-1)$ 使闭环系统以速率 $lambda$ 指数稳定。
]

#proof[
可观测性给出 $D_(T, lambda)$ 的强制性，从而可逆；关键步骤是生成元与 $D_(T, lambda)^(-1)$ 的换位 Lyapunov 恒等式，由其平方型形式得到闭环能量的负定估计。
]

该构造可限制到 $U$ 不变的闭子空间上，从而在模去守恒模态后得到同样的快速稳定化；$bb(C)^2$ 上的相位旋转群 $U(t)(z_0, z_1) = (z_0, e^(i t) z_1)$ 即为一例。

== 半线性椭圆方程基态的对称性与唯一性

设 $N >= 1$，$p > 2$，并且当 $N >= 3$ 时 $p < 2N/(N-2)$；这样的 $(N, p)$ 称为能量次临界对。给定 $lambda > 0$，考虑全空间上的聚焦型方程
$ -Delta u + lambda u = abs(u)^(p-2) u, quad u in H^1(bb(R)^N). $
对应的能量泛函为 $E_(lambda, infinity)(u) = frac(1, 2) norm(nabla u)_(L^2)^2 + frac(lambda, 2) norm(u)_(L^2)^2 - frac(1, p) integral_(bb(R)^N) abs(u)^p dif x$，而 $E_infinity$ 是其中 $lambda = 0$ 的情形。

#definition[质量球面与极小能量][对 $rho > 0$，令 $S_rho = lr(\{ u in H^1(bb(R)^N) | norm(u)_(L^2) = rho \})$，并记 $I(rho) = inf_(u in S_rho) E_infinity(u)$。]

分析从全空间的 Sobolev 嵌入开始。用单位立方体覆盖 $bb(R)^N$ 并控制格点球的交叠，可得对每个 $2 <= q <= 2^*(N)$ 的嵌入 $H^1(bb(R)^N) arrow.r.hook L^q(bb(R)^N)$，一维时还有 $H^1(bb(R)) arrow.r.hook L^infinity(bb(R))$；在质量次临界范围 $2 < p < 2 + 4/N$ 内另有 Gagliardo–Nirenberg 型插值不等式。嵌入的定量形式给出 Lions 消失引理：若 $(v_n)$ 在 $H^1$ 中有界且 $sup_(y in bb(R)^N) integral_(B_1(y)) abs(v_n)^2 dif x -> 0$，则 $integral_(bb(R)^N) abs(v_n)^p dif x -> 0$。与之配套的工具有弱列紧性、局部 Rellich 紧性、几乎处处收敛的子列以及 Brezis–Lieb 分裂。

由此得到解的正则性：Moser 提升与 De Giorgi–Schauder 估计把每个弱解提升为 $C^2$ 经典代表元，它与原函数及其梯度几乎处处相等；非负非平凡解由强极小值原理严格为正，衰减解以任意速率 $c in (0, sqrt(lambda))$ 指数衰减。特别地，能量次临界解在全空间上本性有界。弱解还满足 Pohozaev 恒等式
$ frac(N - 2, 2) norm(nabla v)_(L^2)^2 + frac(N, 2) lambda norm(v)_(L^2)^2 = frac(N, p) integral_(bb(R)^N) abs(v)^p dif x, $
它由球上的径向散度定理与 Green 恒等式再令半径趋于无穷得到。

#theorem[移动平面与径向对称性][设 $g$ 是 $-Delta g + lambda g = abs(g)^(p-2) g$ 在 $bb(R)^N$ 上严格正且衰减的 $C^2$ 解。则 $g$ 有唯一的全局极大点 $y$，关于 $y$ 径向对称，并沿径向严格递减。]
#proof[沿任一方向移动超平面，利用极值原理与无穷远处的衰减排除临界位置；方向任意，故解关于某点径向对称，严格递减性由强极小值原理给出。]

精确的频率伸缩 $S_lambda u(x) = lambda^(1/(p - 2)) u(sqrt(lambda) x)$ 是 $lambda = 1$ 的解与任意 $lambda > 0$ 的解之间的双射，并保持 Nehari 流形的成员关系、能量与符号。

于是问题化为径向方程 $u'' + frac(N - 1, r) u' = u - u^(p - 1)$，$u(0) = alpha$，$u'(0) = 0$。统一的奇异径向求解器对所有维数给出整体解、唯一性、对初值的 Lipschitz 依赖以及线性化变分 $phi = partial_alpha u$。径向能量 $frac(1, 2) (u')^2 + frac(1, p) u^p - frac(1, 2) u^2$ 沿轨道单调，从而给出先验界。射击参数被分成三类：轨道在有限时间内穿过零的 $cal(N)$、保持正的同时转为上升的 $cal(P)$、以及始终正、严格递减并衰减的基态集 $cal(G)$；前两个集合是开集，$cal(G)$ 中的轨道指数衰减。

唯一性的关键是加权 Wronskian $W(f, g)(r) = r^(N - 1) (f'(r) g(r) - f(r) g'(r))$。在 $u >= 0$ 处有 $W(u, phi)'(r) = (p - 2) r^(N - 1) u(r)^(p - 1) phi(r)$，对辅助函数 $v_k = r u' + k u$ 也有相应的导数公式。取 $k_1 = -tau_1 u'(tau_1) / u(tau_1)$，其中 $tau_1$ 是 $phi$ 的第一个零点，可推出变分至多变号一次的基态参数在 $cal(G)$ 中是孤立的。

#theorem[径向基态的唯一性][设 $u_1, u_2$ 是 $-u'' - frac(N - 1, r) u' + u = u^(p - 1)$ 在 $[0, infinity)$ 上正、严格递减的 $C^2$ 径向解，且其线性化变分在 $(0, infinity)$ 上至多有一个零点。则 $u_1 = u_2$。]
#proof[单零点穿越集 $cal(N)_1$ 在穿越集 $cal(N)$ 中既开又闭，而每个这样的基态参数一侧邻域落入上升集、另一侧落入 $cal(N)_1$，故这样的参数至多一个。]

把移动平面、正则性与径向唯一性以及频率伸缩合起来，便得到：每个能量次临界对与每个 $lambda > 0$ 的正衰减解在平移意义下唯一。

另一方面，在质量次临界范围内，$E_infinity$ 在 $S_rho$ 上强制且有下界，$I(rho) < 0$，并满足严格的次可加性 $I(rho) < I(a) + I(b)$（其中 $a^2 + b^2 = rho^2$）以及精确的伸缩律 $I(sigma) = (sigma^2 / rho^2)^(1 + s) I(rho)$，其中 $s$ 只依赖于 $(N, p)$。因此下确界可达。极小元满足带正乘子 $lambda > 0$ 的 Euler–Lagrange 方程；取绝对值不增加 Dirichlet 能量与 $E_infinity$，故 $|u|$ 仍是同一频率下的极小元，结合正则性与强极小值原理可知极小元具有固定符号。

在正极小元处的第二变分不等式说：对每个与 $u$ 在 $L^2$ 中正交的紧支扰动 $psi$，有
$ norm(nabla psi)_(L^2)^2 + lambda norm(psi)_(L^2)^2 - (p - 1) integral_(bb(R)^N) g^(p - 2) psi^2 dif x >= 0. $
把紧支径向 Lipschitz 函数提升为全空间上的 Sobolev 函数并代入，可推出归一化频率下径向线性化变分至多有一个零点。

#theorem[质量球面基态的存在与轨道唯一性][对每个质量次临界对 $(N, p)$ 与 $rho > 0$，存在中心化的、正的、严格递减的 $C^2$ 径向极小元；任意质量球面极小元都由它经平移以及乘以模为 $1$ 的常数得到。]
#proof[存在性来自强制性与严格次可加性；极小元经伸缩归一后 Morse 指标为一，再由径向唯一性定理与移动平面对称性得到轨道唯一性。]

基态的精确渐近是 Yukawa 型的：在 $lambda = 1$ 时有 $u(r) e^r r^((N - 1) / 2) -> c_1 > 0$，导数有相应的公式；经频率伸缩即得任意 $lambda > 0$ 的情形。

#theorem[质量临界的最佳 Gagliardo–Nirenberg 不等式][对每个 $N >= 1$ 与实值 $u in H^1(bb(R)^N)$，有 $integral_(bb(R)^N) abs(u)^(2 + 4 / N) dif x <= C_N norm(nabla u)_(L^2)^2 norm(u)_(L^2)^(4 / N)$，其中 $C_N$ 是只依赖于 $N$ 的最佳常数，并由质量临界基态 $Q$ 取到等号；对复值函数同样成立。]

#example[一维显式解][当 $N = 1$ 时，$w(r) = (p / 2)^(1 / (p - 2)) (cosh(frac(p - 2, 2) r))^(-2 / (p - 2))$，且每个正的衰减 $C^2$ 解都是它的一个平移。]

== 外域上的聚焦薛定谔方程：临界指数、能量与基态

设 $N >= 1$，$Omega subset.eq bb(R)^N$ 为开集，$H_0^1(Omega) = W_0^(1,2)(Omega)$ 为齐次 Dirichlet Sobolev 空间。本节讨论该空间上的定常聚焦非线性薛定谔方程
$ -Delta u + lambda u + V(x) u = abs(u)^(p-2) u $
的变分结构，并给出全空间自治方程的径向正基态及其质量次临界重标度族。

#definition[区域类][开集 $Omega$ 称为外域，若其补集 $bb(R)^N without Omega$ 紧致；称为紧边界域，若其边界 $partial Omega$ 紧致。前者包含整个无穷远区域而只挖去一个紧集，后者只要求边界本身不伸向无穷远，两类区域是本节变分问题的基本舞台。]

#definition[临界指数][质量临界指数与 Sobolev 临界指数分别定义为
$ 2_c(N) = 2 + frac(4, N), quad 2^*(N) = frac(2 N, N - 2). $
当 $2 < p < 2_c(N)$ 时称 $p$ 为质量次临界指数，并定义标度指数
$ s(N, p) = frac(2, N) frac(p - 2, 2_c(N) - p). $
若 $p > 2$，并且在 $N >= 3$ 时还有 $p < 2^*(N)$，则称 $p$ 为能量次临界指数。]

指数 $2_c(N)$ 是使非线性项与 $L^2$ 质量在同一伸缩下同阶的临界幂，$2^*(N)$ 则是 $H^1(bb(R)^N)$ 嵌入 $L^q$ 的临界幂；后者只在 $N >= 3$ 时有意义，这正是能量次临界条件在低维不施加上界的原因。当 $2 < p < 2_c(N)$ 时，$s(N, p) > 0$，它记录了质量与非线性项在保质量伸缩下的相对变化率，后面的重标度族正以它为参数。

在 $H_0^1(Omega)$ 中，元素由其 $L^p$ 值分量唯一决定，因此值映射 $W_0^(1,p)(Omega) -> L^p(Omega)$ 是单射；将 $u in W_0^(1,p)(Omega)$ 零延拓到 $bb(R)^N$ 后，其值分量在 $Omega$ 上与 $u$ 一致而在 $bb(R)^N without Omega$ 上为零。图范数恒等式
$ norm(u)_(W_0^(1,2)(Omega))^2 = norm(u)_(L^2(Omega))^2 + norm(nabla u)_(L^2(Omega))^2 $
把函数值与弱梯度两部分联系在一起，而两个弱梯度的 $L^2$ 配对可按集合积分计算。这些性质连同零延拓算子的相应公式，使得 $H_0^1(Omega)$ 中的变分计算可以按集合积分进行。在全空间的情形，零延拓是恒等，故 $W_0^(1,2)(bb(R)^N) = H^1(bb(R)^N)$，两种写法可以互换。

#lemma[平移、伸缩与保质量伸缩][在全空间 $H^1(bb(R)^N)$ 上，$T_y u(x) = u(x - y)$ 给出线性等距同构；$D_t u(x) = u(t x)$（$t > 0$）给出连续线性同构，其逆为 $D_(t^(-1))$。对 $u in H^1(bb(R)^N)$ 令
$ u_t = t^(N / 2) D_t u, $
则 $u_t$ 与 $u$ 的 $L^2$ 范数相同，即该伸缩保持质量。]

#definition[能量泛函与弱解][对 $rho > 0$，质量球面为
$ S_rho(Omega) = lr(\{ u in H_0^1(Omega) | norm(u)_(L^2(Omega)) = rho \}). $
自治能量泛函为
$ E_infinity(u; Omega) = frac(1, 2) norm(nabla u)_(L^2(Omega))^2 - frac(1, p) integral_Omega abs(u(x))^p dif x, $
自治作用量为 $E_(lambda, infinity)(u; Omega) = E_infinity(u; Omega) + frac(lambda, 2) norm(u)_(L^2(Omega))^2$。带势情形在此基础上添加
$ frac(1, 2) integral_Omega V(x) u(x)^2 dif x, $
得到能量 $E(u)$ 与作用量 $E_lambda(u)$。称 $u in H_0^1(Omega)$ 为弱解，若对每个 $phi in H_0^1(Omega)$ 都有
$ integral_Omega (nabla u dot nabla phi + lambda u phi + V(x) u phi) dif x = integral_Omega abs(u)^(p-2) u phi dif x. $]

#lemma[Nehari 恒等式][设 $p > 2$，$u in H_0^1(Omega)$ 为弱解。则
$ norm(nabla u)_(L^2(Omega))^2 + lambda norm(u)_(L^2(Omega))^2 + integral_Omega V(x) u(x)^2 dif x = integral_Omega abs(u(x))^p dif x. $]
#proof[在弱形式中取试验函数 $phi = u$，整理即得。]

Nehari 流形 $cal(N)_lambda(Omega; V)$ 由非零的 $u in H_0^1(Omega)$ 组成，其中 $V u^2$ 与 $abs(u)^p$ 在 $Omega$ 上可积，并满足上述恒等式。它是作用量 $E_lambda$ 的自然约束：恒等式左端正是 $E_lambda$ 的二次部分，右端则是其非线性部分，因此流形上的点使这两部分相等。取 $V = 0$、$Omega = bb(R)^N$，弱解的定义即给出全空间自治方程 $-Delta u + lambda u = abs(u)^(p-2) u$ 的弱解，而 $H_0^1(bb(R)^N) = H^1(bb(R)^N)$。

最后考虑全空间上的自治方程。设 $w in H^1(bb(R)^N)$ 是 $-Delta w + lambda_infinity w = abs(w)^(p-2) w$ 在 $bb(R)^N$ 上的径向正解，$w_"rad"$ 为其径向剖面，$m$ 为其能量，$lambda_infinity$ 为其频率，$c_1$ 为其 Yukawa 前置系数；这样的五元组称为指数 $p$、质量 $rho$ 处的自治径向正基态构型。由于方程是平移不变的，基态可在任意平移下移动而不改变能量与质量，故只须固定一个径向代表；质量次临界条件则保证上述指数 $s(N, p)$ 为正，使重标度在质量增大的方向上不退化。记 $k rho^2$ 为新的质量参数，下面的重标度即由它给出。

#theorem[质量次临界重标度][设 $2 < p < 2_c(N)$，$k > 0$，并记 $s = s(N, p)$。定义
$ w_(k rho^2) = k^(s / (p - 2)) D_(k^(s / 2)) w, quad w_(k rho^2, "rad")(r) = k^(s / (p - 2)) w_"rad"(k^(s / 2) r), $
当 $k <= 0$ 时约定二者为零。则相应的能量、频率与前置系数为
$ m_(k rho^2) = k^(1 + s) m, quad lambda_(k rho^2) = k^s lambda_infinity, quad c_k = c_1 k^(s (1 / (p - 2) - (N - 1) / 4)). $]
#proof[前两式是幅值 $k^(s / (p - 2))$ 与伸缩 $D_(k^(s / 2))$ 复合的直接结果；后三式由 $D_t$ 下 $L^2$ 范数与梯度范数的缩放律、$s$ 的定义以及径向剖面的远场渐近代入算出。]

== 序列空间与无穷矩阵

设 $K$ 为实数域或复数域。记 $e=(1,1,dots)$ 为恒等于 $1$ 的序列，$e^{(k)}$ 为第 $k$ 个标准坐标向量，$x^{[n]}$ 为保留坐标 $k <= n$、其余置零的截断。

#definition[经典序列空间][对标量序列 $x=(x_k)_(k in bb(N))$，上确界范数定义为 $norm(x) = sup_k norm(x_k)$。收敛于 $0$ 的序列构成 $c_0$，收敛序列构成 $c$，有界序列构成 $ell_infinity$；满足 $sum_k norm(x_k)^p < infinity$ 的序列构成 $ell_p$，部分和收敛的序列构成 $"cs"$，有限支撑序列构成 $phi$。]

序列集 $X$ 的 $beta$-对偶 $X^beta$ 由所有使级数 $sum_k a_k x_k$ 对每个 $x in X$ 都收敛的序列 $a$ 组成。无穷矩阵 $A=(a_(n k))$ 定义变换 $ (A x)_n = lim_(N -> infinity) sum_(k=0)^N a_(n k) x_k $；若 $A$ 的每一行属于 $X^beta$ 且 $A$ 把 $X$ 映入 $Y$，则称 $A$ 属于矩阵类 $(X,Y)$。在 $n<k$ 时为零的矩阵称为下三角矩阵，对角元均非零的下三角矩阵称为三角矩阵。

#theorem[三角矩阵的唯一逆][设 $T$ 是 Hausdorff 拓扑除环上的三角矩阵。则存在唯一的矩阵 $S$ 在矩阵变换的意义下成为 $T$ 的双侧逆，且 $S$ 仍是三角矩阵。三角乘积保持下三角性与三角性，迭代矩阵域满足 $(X_T)_U = X_(T U)$。]

#proof[按行归纳并用前代法解出 $S$ 的第 $n$ 行，唯一性由对角元可逆得到。]

把 Banach 空间 $E$ 线性嵌入序列空间且使每个坐标映射连续，所得结构称为 BK-空间；若 $E$ 含有全部 $e^{(k)}$ 且每个元素都是其截断的范数极限，则称 $E$ 具有 AK 性质。$c_0$、$c$ 与 $ell_p$（$1 <= p <= infinity$）都是 BK-空间，其中 $c_0$ 与 $ell_p$（$1 <= p < infinity$）具有 AK 性质，而 $c$ 与 $ell_infinity$ 没有。由闭图定理，Banach BK-空间之间的矩阵类算子自动连续；三角矩阵域 $E_T$ 仍是 BK-空间并与 $E$ 等距同构，$E$ 的基经 $T^(-1)$ 搬运即得 $E_T$ 的基。

#theorem[经典矩阵类][设 $A$ 为无穷矩阵。$A in (c_0, c)$ 当且仅当其行的 $ell_1$-范数一致有界且每一列收敛；$A in (ell_infinity, c_0)$ 当且仅当每行绝对可和且行 $ell_1$-范数趋于 $0$；$A in (ell_1, ell_p)$（$1 <= p < infinity$）当且仅当每列属于 $ell_p$ 且列 $ell_p$-范数一致有界，此时算子范数等于列范数的上确界；$A in (ell_1, ell_infinity)$ 当且仅当其元素一致有界。此外 $c_0^beta = ell_infinity^beta = ell_1$，$"cs"^beta = "bv"$ 且 $"bv"^beta = "cs"$，而对共轭指数 $p,q$ 有 $(ell_q)^beta = ell_p$。]

#proof[各条均由 $beta$-对偶范数的计算与一致有界原理推出；例如 $(c_0,c)$ 的刻画只需对单位坐标向量与截断取极限。]

序列空间 $ell_p$ 构成一个尺度：当 $0 <= p <= q <= infinity$ 时有范数不超过 $1$ 的自然包含 $ell_p arrow.r.hook ell_q$，其值域在 $q < infinity$ 时稠密。幂度量 $cal(R)_p (u) = sum_i norm(u_i)^p$ 在 $0 <= p <= 1$ 时次可加，并满足插值不等式 $norm(u)_r^r <= cal(R)_p (u)^theta norm(u)_a^(a(1-theta))$，其中 $theta = (a-r)/(a-p)$。对 $0 < p < infinity$，逐坐标 Fatou 引理与 Radon–Riesz 性质成立：逐坐标收敛加上范数收敛即推出范数收敛。硬阈值算子保留 $norm(u_i) >= beta$ 的坐标，满足 Jackson 型估计 $norm(H_beta u - u)_tau^tau <= cal(R)_q (u) beta^(tau-q)$ 及其 Bernstein 型变体。对 $1 <= r < a < infinity$，自然包含 $ell_r arrow.r.hook ell_a$ 严格奇异；对 $1 < p < infinity$，$f$ 与 $g$ 在 $ell_p$ 中 Birkhoff–James 正交当且仅当 $sum_i norm(f_i)^(p-1) star(f_i) g_i = 0$。

#theorem[离散 Hardy 型不等式][设 $p > 1$。若非负序列 $a$ 满足 $sum_n a_n^p < infinity$，则其部分 Cesàro 平均的 $p$ 次幂可和。对满足 $A_0 = 0$ 的有限支撑序列 $A$，有 $ sum_n w_(n+1)(p) norm(A_(n+1))^p <= sum_n norm(A_(n+1) - A_n)^p $，其中 $w_n(p) = lr((1 - lr((frac(n-1, n)))^((p-1)/p)))^(p-1) - lr((lr((frac(n+1, n)))^((p-1)/p) - 1))^(p-1)$，且 $w_n(p) > ((p-1)/p)^p / n^p$。线性权 Copson 不等式在临界指数 $c = 3/2$ 处有逐点最优的改进权。]

#proof[第一式由望远镜求和与 Young、Hölder 不等式得到；加权形式是离散 Picone 不等式的逐项应用，而严格优于 Landau 常数由 $w_n(p)$ 的显式表达式直接比较得出。]

James 空间 $J_p$（$1 < p < infinity$）由趋于零且循环 $p$-变差有限的序列组成，范数取循环 $p$-变差的上确界。它是无穷维的拟自反空间，标准坐标向量构成单调基，右移为等距算子，左移与首坐标泛函给出同构 $J_p tilde.equiv J_p times K$，由此对每个整数 $k$ 都存在指标为 $k$ 的 Fredholm 算子。在树上定义的 James 树空间取两两不交的节点段上段和的 $ell_2$-范数的上确界；其二叉树特例可分而对偶不可分，故非自反，Girardi 定理断言其对偶渐近一致凸。

在 $ell_infinity$ 上，Phillips 引理断言：弱星收敛于零的连续线性泛函列，其在 $c_0$ 上的限制按 $ell_1$-范数趋于零；由此 $ell_infinity$ 是 Grothendieck 空间。收敛实序列空间 $c$ 按逐点序成为 Banach 格，其上确界范数是实心的抽象 $M$-范数，极限泛函保持二元上确界与模。Banach 极限存在，它在收敛序列上与通常极限一致；交错序列 $(1,0,1,0,dots)$ 一致几乎收敛于 $1/2$，每个 Banach 极限都取此值。最后，若 $bb(Z)^2$ 上的概率测度满足 $mu({(i,j)}) <= c lambda^(abs(i-j)) x_i y_j$，其中 $x,y$ 为非负单位向量且 $1 < p < 2$，则 $c >= 1/9$ 且该测度集中于某条对角线附近。

== 加权序列空间及其对偶

设 $\io t a$ 为指标集，$w : \io t a -> bb(R)$ 满足 $w_i > 0$，$X$ 为赋范加法交换群。对 $p in [0, infinity]$，加权序列空间 $ell^p_w(iota, X)$ 由所有使 $(w_i norm(f_i))_(i in iota) in ell^p$ 的族 $f : iota -> X$ 组成，范数即该加权范数列的 $ell^p$ 范数。构造时不要求 $X$ 上有实数数乘：先在每个坐标上把范数换成 $r norm(x)$（$r > 0$），再取依坐标的 $ell^p$ 空间。于是 $norm(f) = sup_i w_i norm(f_i)$（$p = infinity$），$norm(f) = sum_i w_i norm(f_i)$（$p = 1$），而对 $0 < p < infinity$ 有 $sum_i (w_i norm(f_i))^p = norm(f)^p$。逐坐标的加法、数乘与有限和按定义成立，坐标求值算子连续且范数不超过 $w_i^(-1)$。

#definition[加权零序列空间][对严格正权 $w$，$c_0(w, X)$ 是所有满足 $w_i norm(f_i) -> 0$（沿余有限滤子）的族 $f : iota -> X$ 构成的空间，范数为 $sup_i w_i norm(f_i)$。]

若两组权满足 $w_(1, i) <= C w_(2, i)$（$C >= 0$），则恒等映射给出连续线性包含 $ell^p_(w_2) -> ell^p_(w_1)$，其算子范数不超过 $C$。给定每个坐标上的闭子空间 $V_i$，逐坐标落在 $V_i$ 中的元素构成闭子空间，$X$ 完备时它也完备；支撑在集合 $S subset iota$ 内的元素同样构成闭子空间。$p != 0$ 时有逐坐标估计 $norm(f_i) <= norm(f) / w_i$。

$c_0(w, X)$ 等距嵌入 $ell^infinity_w(iota, X)$，单坐标向量 $e_i (x)$ 的范数恰为 $w_i norm(x)$，且每个元素有无条件坐标展开 $f = sum_i e_i (f_i)$。若 $X$ 非平凡，则坐标求值算子的范数恰为 $w_i^(-1)$。

#theorem[坐标伸缩等距同构][设 $1 <= p$，$X$ 为赋范空间。映射 $f mapsto (i mapsto w_i f_i)$ 是 $ell^p_w(iota, X)$ 到无加权 Bochner 空间 $ell^p(iota, X)$ 的线性等距同构。]

#proof[范数逐坐标相同，故该映射及其逆 $g mapsto (i mapsto w_i^(-1) g_i)$ 都保范且线性。]

由此，$p <= q$ 时有压缩的连续线性包含 $ell^p_w subset.eq ell^q_w$；$p != infinity$ 时有限支撑序列在 $ell^p_w$ 中稠密，$1 <= q <= p < infinity$ 时 $ell^q_w$ 在 $ell^p_w$ 中稠密。若 $p, q$ 为共轭指数且 $q != infinity$，则 Hölder 配对 $(a, x) mapsto sum_i a_i x_i$ 给出等距同构 $ell^p_(w^(-1))(iota, bb(K)) tilde.equiv (ell^q_w(iota, bb(K)))^*$，其 Bochner 形式把标量换成 $X^*$。特别地 $c_0(w, bb(K))^* tilde.equiv ell^1_(w^(-1))(iota, bb(K))$，且 $norm(Lambda) = sum_i w_i^(-1) norm(Lambda(e_i(1)))$。

对角共轭 $A mapsto (s_n A_(n k) / r_k)$ 把 $c_0(r) -> c_0(s)$ 的矩阵算子化为 $c_0 -> c_0$ 的矩阵算子。矩阵 $A$ 属于类 $(c_0(r), ell^infinity(s))$ 当且仅当加权行和 $sum_k s_n norm(A_(n k)) / r_k$ 对 $n$ 一致有界；它属于 $(c_0(r), c_0(s))$ 当且仅当还满足每列 $s_n norm(A_(n k)) -> 0$。相应算子的范数等于这些行和的上确界，其非紧性测度为行和的 $lim sup$，而算子紧当且仅当行和趋于零。

例如取权 $w_n = (n + 1)^(-1)$，则无界序列 $n mapsto sqrt(n + 1)$ 属于 $c_0(w, bb(C))$，却既不属于 $c_0$ 也不属于 $ell^infinity$，说明加权与不加权的零序列空间并不一致。

当 $X$ 是 $bb(K)$（$bb(R)$ 或 $bb(C)$）上的内积空间时，$ell^2_w(iota, X)$ 是内积空间，$chevron.l f, g chevron.r = sum_i w_i^2 chevron.l f_i, g_i chevron.r$，$X$ 完备时它是 Hilbert 空间。标量情形下 $u_i = w_i^(-1) e_i(1)$ 构成标准正交基，$f = sum_i (w_i f_i) u_i$ 无条件收敛。

#proposition[广义加权离散 Hardy 不等式][设 $lambda_n > 0$，$g_n > 0$（$n >= 1$），并令
$ w_n = 1/lambda_n + 1/lambda_(n+1) - g_(n-1)/(lambda_n g_n) - g_(n+1)/(lambda_(n+1) g_n) $。
则对所有紧支撑且 $A_0 = 0$ 的序列 $A$，有 $ sum_n w_(n+1) norm(A_(n+1))^2 <= sum_n norm(A_(n+1) - A_n)^2 / lambda_(n+1) $。]

#proof[在有限时域上把两边之差写成平方和加边界项；当 $A_N = 0$ 或 $g$ 单调时边界项非负，再令 $N -> infinity$。]

对幂权 $g_n = n^beta$，$0 < beta < 1$ 且 $lambda$ 不减时，$w_n$ 有严格二次下界 $beta(1-beta)/(2n^2) (1/lambda_n + 1/lambda_(n+1))$；其最优性由趋于常值的截断族给出。

#definition[实心、单调与完美序列空间][设 $bb(K)$ 为赋范域，$X subset.eq bb(N) -> bb(K)$。称 $X$ 实心，若 $x in X$ 且 $norm(a_k) <= 1$ 时 $(a_k x_k) in X$；称 $X$ 单调，若对任意 $s subset bb(N)$，$x$ 在 $s$ 上的坐标限制仍属于 $X$。其 $alpha$-对偶为 $X^alpha = lr(\{ a | forall x in X, (a_k x_k) in ell^1 \})$；若 $X^(alpha alpha) = X$，则称 $X$ 完美。]

每个 $alpha$-对偶都实心且完美，$X subset.eq X^(alpha alpha)$，且取 $alpha$-对偶反序；完美蕴含实心，实心蕴含单调（$norm(1) = 1$ 时）。$ell^infinity$ 实心，而收敛序列空间 $c$ 不单调。在乘子语言下 $X^alpha = M(X, ell^1)$、$X^gamma = M(X, "bs")$；差分矩阵与前缀和矩阵互为三角逆，$"bs"^gamma$ 恰为有界变差序列空间 $"bv"$，一般三角矩阵域的乘子对偶由共轭对角矩阵给出。

#theorem[双边加权移位的混合性][设 $E$ 为以 $(e_j)_(j in bb(Z))$ 为标准双边基的 Fréchet 序列空间，$B_w$ 为可逆的双边加权后向移位。则 $B_w$ 拓扑混合当且仅当对每个 $j in bb(Z)$，$B_w^n e_j -> 0$ 且 $(B_w^(-1))^n e_j -> 0$（$n -> infinity$）。]

#proof[必要性由混合性作用于单个基向量得到；充分性先用基的稠密性把收敛推广到任意向量，再作平移与有限线性组合。]

若上述收敛只沿某严格递增子列成立，则 $B_w$ 拓扑传递，$E$ 可分时 $B_w$ 超循环。应用于 $c_0(bb(Z), bb(K))$ 与 $ell^p(bb(Z), bb(K))$（$1 <= p < infinity$ 时可分）：权有界且远离零时 $B_w$ 可逆，且 $norm(B_w^n e_j) = product_(i=0)^(n-1) norm(w_(j - n + i + 1))$。

== 达成集、组合 Tsirelson 空间与双重序列

设 $u = (u_n)_(n in bb(N))$ 为实数列，记第 $n$ 项之后的严格尾项为 $r_n = sum_(k > n) u_k$。对每个只取 $0$、$1$ 两值的指标列 $epsilon = (epsilon_n)$，令 $Phi_u (epsilon) = sum_n epsilon_n u_n$。

#definition[达成集][序列 $u$ 的达成集（或子列和集）是 $A(u) = lr(\{ Phi_u (epsilon) | epsilon : bb(N) -> \{0, 1\} \})$。]

数列可和时，$Phi_u$ 关于指标列的乘积拓扑连续，故 $A(u)$ 紧；逐坐标取补把子列和关于中点 $(sum_n u_n)/2$ 反射，因而 $A(u)$ 关于该中点对称，沿任意双射重排也不改变 $A(u)$。对每个 $N$，$A(u)$ 是 $2^N$ 个尾列达成集 $A((u_(N+k))_k)$ 的平移之并，这一分解是后面全部论证的基础。正可和数列可经重排化为非增；若各项严格为正，则 $A(u)$ 没有孤立点。

#theorem[Kakeya–Hornich–Menon 分类][设 $u$ 为正、非增、可和数列。若对一切 $n$ 有 $u_n <= r_n$，则 $A(u) = [0, sum_n u_n]$；若该不等式最终成立，则 $A(u)$ 是有限个有界闭区间之并；若 $r_n < u_n$ 最终成立，则 $A(u)$ 同胚于三分 Cantor 集。]

#proof[间隙引理断言开区间 $(r_n, u_n)$ 与 $A(u)$ 不交。$u_n <= r_n$ 时逐项贪心选取子列和即可填满区间；该不等式最终成立时由平移分解得到有限个闭区间；反向不等式最终成立时 $A(u)$ 内部为空，而内部为空的正可和达成集是无孤立点的紧全不连通集。]

模型 M-Cantorval 由三分 Cantor 集并上偶数步挖去的全部中间三分之一开区间得到；它紧、内部非空、等于其内部的闭包，并有无穷多个连通分支。称 $S subset.eq bb(R)$ 为 M-Cantorval，若它与该模型同胚。Nymann–Sáenz 的内在刻画指出：非空紧集 $K$ 若等于其内部的闭包、内部非空，且 $K$ 中每一点附近都不含以该点为端点而整体落在 $K$ 中的单侧闭区间，则 $K$ 是 M-Cantorval，并有严格递增同胚把 $K$ 映到模型。

#theorem[Guthrie–Nymann–Sáenz 三分定理][对每个各项严格为正的可和数列 $u$，$A(u)$ 恰为下列三者之一：有限个有界闭区间之并、同胚于三分 Cantor 集、M-Cantorval。]

#proof[内部非空时各尾列达成集的内部也非空，由平移分解得 $A(u)$ 等于其内部的闭包，再引用内在刻画；内部为空时由无孤立点性落入 Cantor 型。]

特别地，若非增正可和数列不满足 Kakeya 条件，即 $u_n <= r_n$ 与 $r_n < u_n$ 都对无穷多个 $n$ 成立，则 $A(u)$ 同胚于 Cantor 集或为 M-Cantorval。

#definition[正则族与 Schreier 运算][正整数的有限子集族 $cal(F)$ 称为正则的，若它对取子集封闭、对逐坐标增大封闭，且其特征函数像在 $bb(N)_+ -> \{0, 1\}$ 的乘积拓扑中紧。$cal(F)$ 的 Schreier 后继由 $F = emptyset$ 以及 $F = S_1 union ... union S_d$ 给出，其中 $d >= 1$，各 $S_i$ 非空、属于 $cal(F)$、依次严格有序，且 $S_1$ 的最小元不小于 $d$。对族列 $(cal(G)_n)$，对角极限由 $F = emptyset$ 以及 $F in cal(G)_n$ 且 $F$ 的最小元不小于 $n$（对某个 $n$）给出。]

基数有界族 $cal(A)_n = lr(\{ F | abs(F) <= n \})$ 正则；第一 Schreier 族 $cal(S)_1$ 是 $cal(A)_1$ 的 Schreier 后继，它满足 $F in cal(S)_1$ 当且仅当 $F = emptyset$，或对每个 $a in F$ 有 $abs(F) <= a$。后继与对角极限都保持正则性。

基本序列系统给每个可数极限序数 $alpha < omega_1$ 指定一列严格递增的后继序数 $(alpha_n)_n$，其上确界为 $alpha$。超限递归给出高阶 Schreier 族：$cal(S)_0 = cal(A)_1$，$cal(S)_(beta+1)$ 为 $cal(S)_beta$ 的 Schreier 后继，$cal(S)_alpha$ 为 $(cal(S)_(alpha_n))_n$ 的对角极限。对任何这样的系统与 $alpha < omega_1$，$cal(S)_alpha$ 正则，包含所有单点，凡含 $1$ 的成员只有 $\{1\}$，并且沿任一严格递增子列存在唯一的极大初始段。还有一个嵌套的基本序列系统，使 $xi < eta < omega_1$ 时 $cal(S)_xi subset.eq cal(S)_(eta + k)$ 对某个自然数 $k$ 成立。

给定 $0 < theta <= 1$ 与族 $cal(F)$，组合 Tsirelson 空间 $T[theta, cal(F)]$ 是使隐式方程 $norm(x) = op("max")(op("sup")_n abs(x_n), op("sup")_E theta sum_(i=1)^d norm(E_i x))$ 成立的序列空间，其中上确界取遍所有 $cal(F)$-容许的块组 $E_1 < ... < E_d$，即各块非空且其最小元之集属于 $cal(F)$。当 $cal(S)_1 subset.eq cal(F)$ 时，标准单位向量构成无条件 Schauder 基。

#theorem[基的弱零性][设 $alpha < omega_1$，$0 < theta < 1$。则 $T[theta, cal(S)_alpha]$ 的标准单位向量基 $(e_n)_(n >= 1)$ 弱收敛于零；更一般地，对任何连续线性算子 $U$ 与连续线性泛函 $f$，有 $f(U e_n) -> 0$。]

#proof[先由 Fatou 型截断把向量逼近到有限区间，再用重复凸平均在严格递增子列上构造有限支撑概率测度，使最小元低于给定阈值的每个 Schreier 集所得权重任意小；与块下界结合即得所需的消失性。]

双重序列 $x(m, n)$ 沿乘积上射线滤子收敛到 $l$，称为 Pringsheim 收敛。在 Hausdorff 空间中极限唯一；沿两个严格递增子列取子列、取对角线以及和、差、积运算都保持收敛；若各列极限最终存在，则迭代极限等于 $l$。两个迭代极限相等并不蕴含 Pringsheim 收敛，例如 $x(m, n) = (m n)/(m^2 + n^2 + 1)$。

#definition[双重密度与统计收敛][对 $K subset.eq bb(N) times bb(N)$，令 $d_(m, n)(K) = abs(K inter ([1, m] times [1, n]))/(m n)$。若 $d_(m, n)(K)$ 按 Pringsheim 意义收敛到 $d$，则称 $K$ 有双重自然密度 $d$；上、下双重密度分别定义为 $d_(m, n)(K)$ 沿同一滤子的上、下极限。伪度量空间中的双重序列 $x$ 称为统计收敛到 $l$，若对每个 $epsilon > 0$，集合 $lr(\{ (m, n) | epsilon <= op("dist")(x(m, n), l) \})$ 的双重自然密度为 $0$。]

双重密度为 $0$ 的集合构成强可容许理想：它包含每一行与每一列，从而包含所有有限集与坐标有界的条带，而主对角线说明它严格大于余有限理想。双重密度满足补集公式、单调性、可加性与乘积公式，并存在没有双重密度的集合。统计收敛在度量空间中极限唯一，Pringsheim 收敛蕴含同极限的统计收敛，反之不成立。

== 差分算子、Kaluza 序列、树空间与缺项统计收敛

设 $G$ 为交换群。把双序列 $x:bb(N) times bb(N) -> G$ 沿两条坐标轴零延拓为 $tilde(x)$，定义二元差分
$ (Delta_(11)x)(m,n)=tilde(x)(m+1,n+1)-tilde(x)(m,n+1)-tilde(x)(m+1,n)+tilde(x)(m,n) $
以及矩形前缀和
$ (Sigma_(11)w)(m,n)=sum_(i=0)^m sum_(j=0)^n w(i,j). $
二者互为逆，因而都是单射，并给出双序列空间上的线性自同构。

若实双序列 $x$ 满足 $sum_p abs((Delta_(11)x)(p))<infinity$，称它具有绝对可和的有界变差；全体这样的 $x$ 构成空间 $"bv"_(11)$，其范数为 $norm(x)=sum_p abs((Delta_(11)x)(p))$。

#theorem[差分给出的等距同构][
$Delta_(11):"bv"_(11) -> ell^1(bb(N) times bb(N))$ 是满射线性等距同构，其逆为 $Sigma_(11)$。此外，每个 $x in "bv"_(11)$ 满足 $abs(x(p))<=norm(x)$，因而每个坐标泛函都是 1-Lipschitz 的。
]
两次伸缩求和给出 $Delta_(11)Sigma_(11)=id$ 与 $Sigma_(11)Delta_(11)=id$，等距性则由范数的定义直接得到。

常值双序列 $1$ 的范数为 $1$，而棋盘序列 $(m,n) |-> (-1)^(m+n)$ 不属于 $"bv"_(11)$。

设 $M>0$。实序列 $c$ 称为界为 $M$ 的 Kaluza 序列，如果 $c_0=1$，$c_n>0$，并且相邻比 $c_(n+1)/c_n$ 单调不减、以 $M$ 为上界。此时 $c_n<=M^n$，且
$ c_(n+1)^2<=c_n c_(n+2), $
即 $c$ 离散对数凸。递归定义更新系数
$ q_0=0, quad q_(n+1)=c_(n+1)-sum_(k=0)^n c_(n+1-k)q_k. $
它正是离散更新方程 $c_n=delta_(n,0)+sum_(k=0)^n c_(n-k)q_k$ 的唯一解，并且只要相邻比单调不减便有 $q_n>=0$。

#theorem[Kaluza 引理][
设 $c$ 为界为 $M$ 的 Kaluza 序列，$q$ 为其更新系数。则对 $abs(z)<1/M$，
$ sum_(n=0)^infinity c_n z^n = lr((1-sum_(n=0)^infinity q_n z^n)^(-1)), $
而且两级数均绝对收敛，$sum_(n=0)^infinity q_n abs(z)^n<1$。
]
#proof[
绝对收敛由 $c_n<=M^n$ 得到。把两个幂级数逐项相乘，更新方程使 $n>0$ 的系数全部消去；系数的非负性保证分母不为零。
]
几何序列 $n |-> r^n$（$0<r<=M$）与 $n |-> 1/(n+1)$ 都是 Kaluza 序列。

设 $cal(T)=2^{<omega}$ 为二进树，节点按前缀序比较。子集 $S$ 称为段，若其中任意两个节点可比且 $S$ 序凸；极大的段称为分支，恰由无穷二进制序列给出；序凸子集称为完备子树，向上锥 $lr(\{v | u<=v\})$ 及其补、与 $u$ 不可比的节点之集都是完备子树。树分割是 $cal(T)$ 的两两不交非空段族；全体树分割可嵌入为 $lr(\{0,1\})^(cal(T) times cal(T))$ 的闭子集，故为紧 Hausdorff 空间。对有限支撑函数 $f:cal(T)->bb(R)$，令
$ norm(f)^2=sup_P sum_(S in P) lr((sum_(u in S) f(u))^2), $
其中上确界取遍一切树分割 $P$。James 树空间 $"JT"$ 是该赋范空间的完备化。

#theorem[James 树空间的性质][
每个 $x in "JT"$ 的坐标满足 $abs(x(u))<=norm(x)$，并沿余有限滤子趋于零；其范数在某个树分割上达到。若 $x$ 支撑在完备子树 $K$ 中，则可在各段均含于 $K$ 的分割上达到。限制到完备子树的坐标投影是压缩线性映射，且 $ell^2$ 范数不超过 $"JT"$ 范数。
]
有限支撑情形由段和的平方和估计得到，再由稠密性传给完备化；范数的可达性来自分割空间的紧性与分割范数对分割的连续性。
经典段范数 James 空间实现为支撑在最左分支上的闭子空间，并与 $"JT"$ 的相应闭分支子模线性等距。

设 $X$ 为伪度量空间。缺项指标序列是严格递增的 $theta:bb(N)->bb(N)$，$theta_0=0$，其块长 $h_r=theta_r-theta_(r-1)$ 趋于无穷；第 $r$ 个缺项块为 $(theta_(r-1),theta_r]$，块比为 $q_r=theta_r/theta_(r-1)$（$r>=2$）。对 $beta in bb(R)$，$beta$ 阶统计收敛要求对每个 $epsilon>0$，区间 $[1,n]$ 中使 $op("dist")(x_k,a)>=epsilon$ 的指标数除以 $n^beta$ 趋于零；把区间换成缺项块得缺项统计收敛，把计数换成 $sum_k op("dist")(x_k,a)^p$ 得强 $p$-Cesàro 可和与强缺项可和。Nakano 模函数是 $[0,infinity)$ 上非负、仅在 $0$ 处为零、次可加、单调并在 $0$ 处右连续的函数；它满足 $abs(f(x)-f(y))<=f(abs(x-y))$，因而一致连续；恒等函数、$x |-> x^p$（$0<p<=1$）、$x/(1+x)$ 与截断函数 $min(x,1)$ 都是例子。把距离换成 $f(op("dist")(x_k,a))^(p_k)$，即得模意义下的强缺项可和。

#theorem[包含关系与比较判据][
设 $0<alpha<=beta<=gamma$，$p>0$。则强缺项可和关于阶单调，且 $N_theta^beta(p) subset S_theta^gamma$、$w_p^beta subset S^gamma$，极限保持。若 $liminf_r q_r>1$，则 $S^beta subset S_theta^beta$ 且 $w_p^beta subset N_theta^beta(p)$；若 $0<beta<=1$ 且 $limsup_r q_r<infinity$，则 $S_theta^beta subset S$。对二进序列 $theta_r=2^r$ 与 $0<beta<=1$，有 $S_(2^r)^beta=S^beta$ 与 $N_(2^r)^beta(p)=w_p^beta$。当 $0<beta<gamma<=1$ 时，在至少含两个点的度量空间中 $S_theta^beta$ 真包含于 $S_theta^gamma$；而当 $beta>1$ 时极限不再唯一。
]
块长趋于无穷使 $h_r^beta$ 控制异常指标的计数，强可和情形用逐项比较化为计数型估计；块比条件给出缺项块与整段之间的双向控制，严格性则由稀疏子列构造。

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$，$p:bb(N)->bb(R)$ 为正指数序列，并记 $M=max(1,sup_k p_k)$。Maddox 空间由 $ell_infinity(p)$、$c_0(p)$、$c(p)$ 与 $ell(p)$ 组成，它们分别要求 $norm(x_k)^(p_k)$ 有界、趋于零、存在 $l$ 使 $norm(x_k-l)^(p_k) -> 0$，以及 $sum_k norm(x_k)^(p_k)<infinity$。函数 $g:X->bb(R)$ 称为准范数，若它非负、$g(0)=0$、$g(-x)=g(x)$、次可加，且标量乘法关于它连续；再要求 $g(x)=0$ 蕴含 $x=0$ 时称为全准范数，它诱导平移不变度量 $op("dist")(x,y)=g(x-y)$。Maddox 泛函为
$ g_p(x)=sup_k norm(x_k)^(p_k/M). $
在半赋范加法群上，$0<r<=1$ 时 $x |-> norm(x)^r$ 次可加，故 $abs(x)^(1/2)$ 是 $bb(R)$ 上的全准范数，而 $abs(x)^2$ 不是。

#theorem[Maddox 泛函、对偶与矩阵刻画][
若 $p$ 有正上界，则 $g_p$ 在 $c_0(p)$ 上是全准范数；若还有 $inf_k p_k>0$，在 $c(p)$ 上亦然。$c_0(p)$ 是 $ell_infinity(p)$ 中的闭线性子空间，其坐标单位向量构成度量 Schauder 基。$ell_infinity(p)$ 的 $alpha$-对偶为
$ M_infinity(p)=lr(\{a | forall N>=2, sum_k norm(a_k) N^(1/p_k)<infinity\}), $
而 $c(p)$ 的 $alpha$-对偶为 $ell_1$，其 $beta$-对偶为 $M_0(p)$ 与条件收敛序列的交，其中 $M_0(p)$ 由存在 $B>1$ 使 $sum_k norm(a_k) B^(-1/p_k)<infinity$ 的序列组成。无穷矩阵变换把 $ell_infinity(p)$、$c_0(p)$、$c(p)$ 映入 $ell_infinity(q)$、$c_0(q)$、$c(q)$、$ell(q)$ 的 Grosse–Erdmann 型刻画，其统一形式为：每行以 $N^(1/p_k)$ 或 $N^(-1/p_k)$ 为权绝对可和，且相应的行和上确界一致有界（对 $c_0(p)$ 型源空间只需存在一个这样的 $N$）；以 $ell(q)$ 为目标时，还要求有限列集上的列和的 $q_n$ 次幂之和关于列集一致有界。
]
准范数的各条性质由指数的正规化与 $p_k>0$ 时幂函数的单调性得到；对偶刻画取坐标单位向量与块指示函数为试验序列，再交换求和次序。矩阵情形用有限截断与一致有界性逼近。

== 统计收敛、模函数与单边加权移位

设 $X$ 为半赋范交换群，$x = (x_k)_(k>=1)$ 为 $X$ 中的序列，$L in X$。

#definition[统计收敛与强 Cesàro 收敛][
若对每个 $epsilon > 0$ 有
$ frac(abs(lr(\{ k <= n | norm(x_k - L) > epsilon \})), n) -> 0 quad (n -> infinity), $
则称 $x$ 统计收敛于 $L$；若
$ frac(1, n) sum_(k=1)^n norm(x_k - L) -> 0, $
则称 $x$ 强 Cesàro 收敛于 $L$。分别以 $S(X)$ 与 $N(X)$ 记具有相应极限的序列全体。
]

普通收敛推出强 Cesàro 收敛，强 Cesàro 收敛又推出统计收敛，故 $N(X) subset.eq S(X)$；在赋范交换群中两种极限都唯一。统计收敛在密度为零的集合上任意改变序列的值时保持不变。称序列统计有界，若存在 $M > 0$ 使 $lr(\{ k | norm(x_k) > M \})$ 的渐近自然密度为零；这等价于它在某个密度为 $1$ 的集合上与一个有界序列重合，统计有界性对逐点加法与常数数乘封闭，而统计 Cauchy 序列必统计有界。

#theorem[Fast–Fridy 分解定理][
设 $X$ 为伪度量空间，$a in X$。序列 $x$ 统计收敛于 $a$，当且仅当存在普通收敛于 $a$ 的序列 $y$，使 $lr(\{ k | x_k = y_k \})$ 具有渐近自然密度 $1$；等价地，存在密度为 $1$ 的集合 $A subset bb(N)$，使 $x$ 沿 $A$ 普通收敛于 $a$。
]
#proof[
对 $epsilon = 2^(-m)$ 逐层取密度充分接近 $1$ 的好指标集并取对角交，得到密度为 $1$ 的集合，在其上偏差一致趋于零，再把该集合之外的值补成普通收敛序列。逆向由密度为 $1$ 的集合的有限交仍具有密度 $1$ 得出。
]

完备性也有相应刻画：伪度量空间完备，当且仅当每个统计 Cauchy 序列都统计收敛于其中一点。取在完全平方数处取值 $k$、其余处取 $0$ 的序列，可见统计收敛严格弱于普通收敛。

多维情形把计数换成盒子 $lr(\{1, dots, n\})^l$ 上的计数：$A subset bb(N)^l$ 具有 $l$ 维渐近自然密度 $d$，若 $abs(A inter lr(\{1, dots, n\})^l) / n^l -> d$。若只数严格递增的 $l$ 元组并以 $l! / n^l$ 归一化，则因 $l! binom(n, l) / n^l -> 1$，在置换不变的集合上两种密度一致；零基盒子与一基盒子的密度相差 $O(1/n)$，故极限相同。

设 $theta = (theta_r)_(r>=0)$ 满足 $theta_0 = 0$、严格递增且步长 $h_r = theta_(r+1) - theta_r -> infinity$，记块 $I_r = (theta_r, theta_(r+1)]$。把上述两个定义中的区间换成 $I_r$、把 $n$ 换成 $h_r$，得到沿 $theta$ 的强 lacunary Cesàro 收敛与 lacunary 统计收敛，相应的空间记为 $N_theta(X)$ 与 $S_theta(X)$，仍有 $N_theta(X) subset.eq S_theta(X)$。

#theorem[Freedman–Sember–Raphael 定理][
设 $X$ 为非平凡赋范交换群。则
$ N_theta(X) = N(X) <=> liminf_(r -> infinity) frac(theta_(r+1), theta_r) > 1 quad and quad limsup_(r -> infinity) frac(theta_(r+1), theta_r) < infinity. $
]
#proof[
两个方向的包含关系分别来自块平均与整段平均的比较：相邻比值的下极限大于 $1$ 时块平均控制整段平均，上极限有限时反之。逆命题取只在某些块上取非零值的尖峰序列，当相应的比值条件失效时它们给出反例。
]

#definition[模函数与相容性][
设 $f : [0, infinity) -> [0, infinity)$ 满足 $f(t) = 0 <=> t = 0$、$f(s + t) <= f(s) + f(t)$，并且 $f$ 单调递增、在 $0$ 处连续，则称 $f$ 为模函数；若更有 $f(t) -> infinity$（$t -> infinity$），则称其为无界模函数。记
$ phi_f(epsilon) = limsup_(n -> infinity) frac(f(n epsilon), f(n)); $
若 $phi_f(epsilon) -> 0$ 当 $epsilon -> 0^+$，则称 $f$ 相容。
]

模函数满足离散次线性 $f(m t) <= m f(t)$ 与差值估计 $abs(f(s) - f(t)) <= f(abs(s - t))$，因而一致连续；正数倍、逐点和以及复合仍是模函数，凹的严格递增函数在 $0$ 处右连续时也是模函数。把定义中的 $n$ 换成 $f(n)$、把偏差和或坏指标个数换成经 $f$ 作用的值，得到 $f$-强 Cesàro 收敛空间 $N^f(X)$ 与 $f$-统计收敛空间 $S^f(X)$；取 $f(t) = t$ 时二者分别回到 $N(X)$ 与 $S(X)$。

#theorem[模函数调制的收敛层级][
设 $f$ 为模函数，$X$ 为半赋范交换群。则 $N^f(X) subset.eq N(X)$，$N^f(X) subset.eq S^f(X)$，且 $S^f(X) subset.eq S(X)$。若 $X$ 为非平凡赋范交换群，则 $S^f(X) = S(X)$ 当且仅当 $f$ 相容，此时更有 $N^f(X) = N(X)$。
]
#proof[
前三个包含关系由模函数的单调性与次可加性对偏差和及坏指标个数的估计得到。相容性使 $f$ 在坏指标计数上可忽略，从而把经典收敛提升为 $f$-收敛；反之，取在适当稀疏的块上振荡的序列即可迫使 $phi_f$ 在 $0$ 附近不为零。
]

恒等函数与幂函数 $t^p$（$0 < p <= 1$）都是相容模函数；对数模函数 $t |-> ln(1 + t)$ 虽无界，却因 $phi_f(epsilon) = 1$ 而不相容；有界的 $t / (1 + t)$ 不相容，而 $t^p + ln(1 + t)$ 相容。无界模函数 $f$ 给出的理想 $cal(I)_f = lr(\{ A | d_f(A) = 0 \})$ 含有限集理想并含于密度零的理想，取恒等模函数时二者相等。

最后设数域 $bb(F)$ 取 $bb(R)$ 或 $bb(C)$。给定正权序列 $w = (w_n)$，在 $c_0(bb(N), bb(F))$ 与 $ell^p(bb(N), bb(F))$ 上定义单边加权后移位 $B_w$，$(B_w x)_n = w_(n+1) x_(n+1)$，并记权积 $W(i, j) = product_(r=0)^(j-1) w(i + r)$。当 $inf_n w_(n+1) > 0$ 时，$B_w$ 有连续右逆 $S_w$，其迭代的坐标由权积给出。

#theorem[单边加权移位的连续性与超循环性][
权序列有上界当且仅当 $B_w$ 在 $c_0$ 上连续，此时它在 $ell^p$ 上也连续；$B_w$ 满射当且仅当 $inf_n w_(n+1) > 0$。设 $1 <= p < infinity$，则 $B_w$ 强超循环当且仅当每个非零 $x$ 都存在严格递增的 $(n_k)$ 使 $norm(S_w^(n_k) x) -> 0$；$B_w$ 超混合当且仅当 $W(1, n + 1) -> infinity$ 且 $inf_q W(q_1 + 1, q_2 + 1) > 0$；拓扑混合蕴含 $W(1, n) -> infinity$。
]
#proof[
连续性由逐坐标估计与坐标泛函的范数得到，满射性归结为右逆的构造。超循环的刻画先用稠密性把一般向量约化为有限支撑向量，再用权积对 $S_w^n$ 作用在截断向量上的范数作一致估计。
]

常权 $w_n = 2$ 给出超混合并因而超循环的移位，而 $w_n = 1$ 给出满射但不强超循环的移位。

== 双全纯映射、刚性定理与不变度量

设 $E_1$、$E_2$ 为复赋范空间，$U subset E_1$ 与 $V subset E_2$ 为开集。若映射 $f : E_1 -> E_2$ 在 $U$ 上复可微，把 $U$ 双射到 $V$，并存在在 $V$ 上复可微的映射 $g$ 与之互为逆，则称 $f$ 是 $U$ 到 $V$ 的双全纯映射，并称 $U$ 与 $V$ 双全纯等价。把这样的映射连同源集与像集一起打包，得到开集之间的部分双全纯映射；它对恒等、取逆与复合封闭，连续复线性等价限制到开集上也给出这种映射，而互逆的两个映射在一点的导数拼成连续复线性同构。双全纯等价是等价关系，因而可以谈论双全纯不变量；最基本的一个是复维数：非空开集之间的双全纯映射保持所在空间的复维数。在有限维情形，坐标逐一作用的 Möbius 变换给出单位多圆盘的自同构，并可把其中任一点送到任一点。

#theorem[Cartan 唯一性与线性定理][设 $E$ 为复 Banach 空间，$Omega subset E$ 为有界连通开集，$p in Omega$。若 $f$ 在 $Omega$ 的每一点邻域上复解析，把 $Omega$ 映入自身，且 $f(p) = p$、$D f(p) = op("id")$，则 $f$ 在 $Omega$ 上是恒等映射。又设 $Omega_1 subset E_1$、$Omega_2 subset E_2$ 为圆型开集，$Omega_1$ 有界连通且含原点，则源集为 $Omega_1$、像集为 $Omega_2$ 且保持原点的部分双全纯映射必为某个连续复线性映射的制限。]

#proof[在 $p$ 处展开 $f$ 的幂级数并反复迭代 $f$；有界性迫使高阶项的系数同时受任意次幂的控制，从而全部为零。线性情形则把 $f$ 与圆型域上的旋转 $z |-> e^(i theta) z$ 复合，再用唯一性定理比较 $f$ 与它的线性部分。有限维时复可微自动给出解析性，故解析性假设可减弱为复可微。]

#corollary[Poincaré 定理][保持原点的单位球自同构是线性等距；一般地，圆型域上的双全纯映射由它在原点的一阶导数唯一确定。对欧氏单位球与单位多圆盘，$n <= 1$ 时二者双全纯等价，$n >= 2$ 时二者不双全纯等价。]

#proof[前两条由线性定理与唯一性定理直接得到；$n <= 1$ 时两种范数给出同一个单位球。其余维数的区分依赖于球与多圆盘在切方向上的度量差异，这里从略。]

#definition[无穷小 Kobayashi–Royden 度量][设 $E$ 为复赋范空间，$U subset E$，$z in U$，$v in E$。定义 $K_U (z, v)$ 为所有 $alpha > 0$ 的下确界，其中要求存在单位圆盘 $bb(D)$ 上的全纯映射 $g$，使 $g(0) = z$、$g'(0) = alpha^(-1) v$，并且 $g$ 把 $bb(D)$ 映入 $U$。]

#theorem[Kobayashi–Royden 度量的基本性质][度量非负，且 $K_U (z, 0) = 0$；扩大区域使它减小，全纯映射 $phi : U -> V$ 满足 $K_V (phi(z), D phi(z) v) <= K_U (z, v)$，因而双全纯映射保持它不变；此外 $K_U (z, c v) = norm(c) K_U (z, v)$，而全空间上的度量为零。若 $B(a, r)$ 是复内积空间中的球，则 $K_(B(a, r)) (z, v) <= r norm(v) / (r^2 - norm(z - a)^2)$；在平面单位圆盘上它等于庞加莱度量 $norm(v) / (1 - norm(z)^2)$。]

#proof[把容许圆盘与全纯映射复合即得收缩性，代入逆映射即得双全纯不变性，齐次性来自圆盘的伸缩。球上的估计先用显式构造的自同构把点送到球心，再在球心处使用柯西–施瓦茨不等式。]

#proposition[唯一性原理与 Hurwitz 零自由定理][设 $Omega$ 为复赋范空间中的开预连通集，$f_n$ 在 $Omega$ 上全纯并局部一致收敛于 $g$。若对无穷多个 $n$，$f_n$ 在 $Omega$ 上处处不等于 $v$，则 $g$ 或恒等于 $v$，或处处不等于 $v$；取 $v = 0$ 即得极限函数或恒为零、或无零点。]

#proof[沿过 $Omega$ 中一点的复直线切片，化归为一元 Hurwitz 定理；多项式的恒等定理则对各变量逐次使用一元情形。]

同一原理还有测度形式：$bb(C)^d$ 上的整函数若在 $bb(R)^d$ 的一个正 $d$ 维勒贝格测度子集上为零，则它恒为零；等价地，非零整函数的实零点集是零测集。

#theorem[Bergman 核的变换律][设 $phi$ 是开集 $U$ 到开集 $V$ 的双全纯映射，$K_U$、$K_V$ 为相应的再生 Bergman 核。则对任意 $z, w in U$，
$ K_U (z, w) = K_V (phi(z), phi(w)) op("det")(D phi(z)) overline(op("det")(D phi(w))) $。
保测的连续复线性等价保持 Bergman 核不变，从开集中去掉有限多个复坐标超平面也不改变它。]

#proof[在平方可积全纯函数空间中作变量替换，雅可比行列式给出权因子；超平面情形则利用零测集上的平方可积全纯函数可以延拓。]

== 多复变函数论中的若干专题

设 $E$、$F$ 为有限维复赋范空间，$D subset E$ 为开集。

#theorem[Radó 定理][若 $f : E -> F$ 在 $D$ 上连续，并在 $D without f^(-1)(lr(\{0\}))$ 上复可微，则 $f$ 在 $D$ 上处处复可微，因而全纯。]

#proof[零点集之外的微分信息通过局部估计传到零点：一元情形用积分表示，一般情形沿过零点的复直线切片并用有限维性拼接。]

若 $D$ 连通且 $f$ 在某个非空开子集上恒为零，则 $f$ 恒为零。连续性不可省去：在原点补零的 $z |-> z^(-1)$ 在非零点集上全纯却不连续。

设 $iota$ 为有限指标集。$bb(C)^iota$ 的子集称为 Reinhardt 集，若成员关系只依赖各坐标的模；称为完全 Reinhardt 集，若减小任一坐标的模仍留在集合中；称为对数凸的，若其对数轮廓 $cal(L)(S) = lr(\{ x in bb(R)^iota | (e^(x_i))_i in S \})$ 为凸集。

#definition[对数凸包][开集 $U$ 的开完全对数凸 Reinhardt 包是 $hat(U) = lr(\{ z | exists x in op("conv")(cal(L)(U)), forall i, norm(z_i) < e^(x_i) \})$。]

当 $U$ 开且为完全 Reinhardt 集时，$cal(L)(hat(U)) = op("conv")(cal(L)(U))$，且 $U subset W$ 当且仅当 $hat(U) subset W$，其中 $W$ 为完全 Reinhardt 且对数凸的集合。开单位球等于自身的对数凸包，而 Hartogs 的 L 形域 $lr(\{ z | norm(z_0) < R and norm(z_1) < r \}) union lr(\{ z | norm(z_0) < r and norm(z_1) < R \})$（$0 < r < R$）不是对数凸的。

紧集 $K subset X$ 称为 $X$ 的解析边界，若每个在 $X$ 的邻域上全纯的函数都在 $K$ 上达到它在 $X$ 上的最大模；$X$ 的 Shilov 边界是所有解析边界的交。当 $X$ 紧时，其 Shilov 边界仍是解析边界，并包含于每个解析边界，故全纯函数在 Shilov 边界上与在 $X$ 上的最大模相同。闭单位圆盘的 Shilov 边界是单位圆周，闭单位多圆盘的是单位多环面。

设 $B_n$ 与 $S_n$ 分别为 $bb(C)^n$ 的开单位球与单位球面。$B_n$ 上的归一化体积测度与 $S_n$ 上旋转不变的归一化面积测度都是概率测度，都在复线性等距下不变；球面矩可精确求出：$ integral_(S_n) norm(xi_0)^(2 k) dif sigma = k! (n-1)! / (k+n-1)! $。

对 $a in B_n$，球自同构 $phi_a$ 是对合且是 $B_n$ 的双全纯自映射，满足 $ 1 - norm(phi_a(z))^2 = (1 - norm(a)^2)(1 - norm(z)^2) / norm(1 - lr(chevron.l a, z chevron.r))^2 $；有限维时，$B_n$ 的全纯自同构都是酉变换与某个 $phi_a$ 的复合。全纯自映射压缩伪双曲距离 $norm(phi_w(z))$，固定原点时满足 $norm(psi(z)) <= norm(z)$，Hardy 均值 $r |-> integral_(S_n) norm(h(r xi))^p dif sigma$ 对 $p > 0$ 单调不减。

全纯函数 $f$ 的球面导数是 $norm(upright(D) f(z)) / (1 + norm(f(z))^2)$；当 $f$ 为 $C^2$ 时，它等于 $log(1 + norm(f)^2)$ 的 Levi 形式在单位切向量上取平方根后的上确界。设 $E$ 完备，$U subset E$ 开。全纯函数列称为 $U$ 上的正规族，若每个子列都含有局部一致收敛于全纯函数或局部一致趋于无穷的子列；由 Marty 判别法，当 $U$ 预连通时，函数列正规当且仅当其球面导数在每个紧子集上一致有界。

#theorem[Zalcman 引理][设 $f_k$ 在 $U$ 上全纯，$w_k -> zeta_0 in U$，且 $f_k$ 在 $w_k$ 处的球面导数趋于无穷。则存在子列、点 $zeta_k -> zeta_0$ 与半径 $rho_k -> 0$，使 $f_k(zeta_k + rho_k zeta)$ 局部一致收敛于一个非常值整函数。]

单位圆盘的 Bergman 核为 $ 1 / (pi (1 - z overline(w))^2) $，多圆盘的核是各坐标核的乘积，去掉若干坐标超平面后核不变。加权 Bergman 测度在 $beta -> -1^+$ 时弱收敛于球面测度，并对 $beta > -1$ 给出再生公式 $ h(z) = integral_(B_n) h(w) / (1 - lr(chevron.l w, z chevron.r))^(n+1+beta) dif v_beta (w) $。

设 $V$ 为有限维复内积空间。连续函数 $u$ 称为连续 $q$-次调和的，若它在每个 $q$ 维复仿射切片上的限制是次调和函数；对 $C^2$ 函数，这等价于 Levi 形式沿任意标准正交 $q$ 元组的特征值之和非负。

#theorem[性质 $(P_q)$][集合 $X subset V$ 满足 Catlin–Sibony 性质 $(P_q)$，若对每个 $M > 0$ 存在 $X$ 的开邻域 $U$ 与其上的 $C^2$ 函数 $phi$，使 $0 <= phi <= 1$ 且 $phi$ 的 Levi 形式在每点的最小 $q$ 个特征值之和至少为 $M$。]

任何欧氏球面都满足 $(P_q)$；若 $X$ 含有正半径的闭复仿射圆盘，则 $X$ 不满足 $(P_1)$，特别地双圆盘的边界不满足 $(P_1)$。

若 $F : bb(C)^d -> E$ 处处复可微，且在一个正外测度的实子集上几乎处处为零，则 $F$ 恒为零；这是因为限制到实子空间后 $F$ 是实解析函数，其实零点集要么为零测集，要么包含开集。因此非零的 $F$ 的实零点集 Lebesgue 测度为零，欧氏振荡特征函数在正测度集上线性无关。

在 $bb(C)$ 上，连续函数多从调和当且仅当它是次调和函数，对 $C^2$ 函数这又等价于 $Delta u >= 0$。由此得到沿 $C^2$ 边界的拼接判据：若 $f$ 在边界面两侧都多从调和、整体连续，且在边界上两个外法向导数之和不超过 $0$，则 $f$ 多从调和。可数族穿孔引理则给出整体多从调和的 $v$，它在圆盘外等于 $u$，在每个圆心处取 $-infinity$，并在缩小的圆盘内比 $u$ 的上确界低一个由 $Delta u$ 的下界与半径控制的量。

#theorem[Hörmander 型 $L^2$ 可解性][设 $D subset bb(C)^n$ 为有界伪凸开集。则对每个次数 $q$ 存在只依赖 $D$ 的常数 $C > 0$，使每个弱 $bar(partial)$-闭的 $L^2$ $(0, q+1)$-形式 $v$ 都有解 $u$，满足 $bar(partial) u = v$ 且 $norm(u) <= C norm(v)$。]

== 多复变量的延拓、凸性与不变几何

设 $E$ 为复 Banach 空间。在 $bb(C)^n$ 中记 $D(c, R) = product_(j < n) lr(\{ z_j in bb(C) : norm(z_j - c_j) < R_j \})$，并记 $T(c, R)$ 为各圆周 $norm(z_j - c_j) = R_j$ 的乘积，即特征边界。多圆盘上的 Shilov 最大模原理说：闭多圆盘上连续、在其内部按变量复可微的映射，其范数在闭多圆盘上的上确界等于在特征边界上的上确界。

#definition[Hartogs 图形][
设 $c_0 in bb(C)$，$0 <= r_0 < R_0$，$V, W subset bb(C)^n$。集合
$ (lr(\{ z_0 in bb(C) : r_0 < norm(z_0 - c_0) < R_0 \}) times V) union (lr(\{ z_0 in bb(C) : norm(z_0 - c_0) < R_0 \}) times W) $
称为 Hartogs 图形；$lr(\{ z_0 : norm(z_0 - c_0) < R_0 \}) times V$ 称为它的环境乘积。
]

当 $V, W$ 为开集时图形是开集；当 $V$ 连通且 $W subset V$ 非空时，图形与环境乘积都连通。

#theorem[Hartogs 延拓定理][
设 $V, W subset bb(C)^n$ 为开集，$W subset V$，$V$ 连通，$f : bb(C) times bb(C)^n -> E$ 在 Hartogs 图形上复可微。则存在环境乘积上唯一的全纯映射 $F$，在图形上与 $f$ 重合，并保持一致范数界。又设 $n >= 2$，$U$ 为包含 $D(c, R)$ 的开集，$K subset overline(D)(c, r)$ 闭，$0 <= r_j < R_j$，且 $D(c, R) without K$ 连通；则 $U without K$ 上的全纯映射唯一地全纯延拓到 $U$。
]
#proof[
延拓由 $f$ 沿一个坐标方向的 Cauchy 积分给出，积分圆周的半径取在两个给定半径之间并随点变化；所得映射在图形上与 $f$ 重合，再由唯一性定理扩展到整个环境乘积。标量情形下延拓不改变值域。
]

取 $K$ 为一点便得：维数至少为 2 时，全纯映射的孤立奇点可去，因而标量全纯函数的零点不能孤立。一维情形相反，$z arrow.r 1 slash z$ 在穿点单位圆盘上全纯，却不能连续延拓到原点。

#lemma[Abel 引理][
设 $c_alpha in E$（$alpha in bb(N)^n$）。若对一切 $alpha$ 有 $norm(w^alpha c_alpha) <= M$，且 $0 <= r_j < norm(w_j)$，则
$ sum_alpha r^alpha norm(c_alpha) <= M product_(j < n) lr(( 1 - frac(r_j, norm(w_j)) ))^(-1) $
且 $sum_alpha z^alpha c_alpha$ 在 $lr(\{ z : norm(z_j) <= r_j \})$ 上一致收敛。
]

单项式级数的收敛域是使 $sum_alpha norm(z^alpha c_alpha)$ 收敛之点集的内部，它等于有界项轨迹的内部；两者都是完全 Reinhardt 集，并且对数凸。级数和在该域上全纯。若 $U$ 是非空开完全 Reinhardt 域，则 $U$ 上的全纯映射有唯一的全局单项式展开，其系数由与半径无关的环面 Cauchy 积分给出，并满足 Cauchy 不等式；该级数全纯地延拓到 $U$ 的对数 Reinhardt 包，且延拓唯一。L 形 Hartogs 域是这一结论的特例。

设 $V$ 为复赋范空间，$Omega subset V$。紧集 $K subset Omega$ 的全纯包是
$ hat(K)_Omega = lr(\{ z in Omega : norm(f(z)) <= sup_(w in K) norm(f(w)) " 对每个 " f in cal(O)(Omega) \}) $
若每个紧集的全纯包仍紧，则称 $Omega$ 全纯凸。全纯包在 $Omega$ 中相对闭，关于 $K$ 单调且幂等，在连续 $bb(C)$-线性同构下不变，并含于 $Omega$ 与 $K$ 的实凸包闭包之交；全纯凸开集的交仍全纯凸，有限维空间中的实凸开集与多项式凸开集都是全纯凸的。

#theorem[Cartan–Thullen 准则][
设 $Omega subset bb(C)^n$ 开。则 $Omega$ 全纯凸当且仅当对每个紧集 $K subset Omega$ 有 $overline(hat(K)_Omega) subset Omega$。此时若对每个 $w in K$ 有 $overline(D)(w, R) subset Omega$（$R_j > 0$），则对任意 $z in hat(K)_Omega$ 与 $f in cal(O)(Omega)$，$f$ 在 $z$ 处的 Taylor 级数在 $D(z, R)$ 上绝对收敛并收敛到 $f$。
]
#proof[
在全纯包上对 $f$ 的各次幂作 Cauchy 估计，Taylor 系数被 $K$ 上 $f$ 的模一致控制，于是级数在同一个多圆盘邻域上收敛；反向则由这一族一致有界的全纯函数推出全纯包与边界保持正距离。
]

$bb(C)$ 的每个开集都全纯凸，这可由检验有理极点 $z arrow.r (z - p)^(-1)$ 得到；相反，$n >= 2$ 时穿点多圆盘与 L 形完全 Reinhardt 域都不是全纯凸的。

#definition[超凸性][
复赋范空间的开有界集 $Omega$ 称为超凸的，如果存在 $Omega$ 上恒负的、取扩充实数值的多重次调函数 $phi$，使每个 $c < 0$ 的水平集 $lr(\{ z in Omega : phi(z) < c \})$ 的闭包是 $Omega$ 的紧子集。
]

对数超凸指数 $alpha_l (Omega) in [0, infinity]$ 是所有可容许指数的上确界，其中 $alpha >= 0$ 可容许是指存在连续负的多重次调函数满足以 $alpha$ 为指数的边界距离估计。可容许指数向下封闭，指数在复仿射相似下不变；欧氏球的指数为 $infinity$ 且超凸，穿点球的指数为 0，而正的指数蕴含超凸性。连续多重次调函数具有局部刻画，因而可逐块粘合：负的分数次幂 $-(-phi)^theta$（$0 < theta <= 1$，此条件尖锐）与 $-log(-phi)$ 保持多重次调性，两域粘合与有限覆盖上的最大值拼接亦然，必要时用充分大的二次项补偿 Levi 形式。双全纯映射保持全纯包、全纯凸性与伪凸性；真开集 $Omega subset bb(C)^n$ 伪凸当且仅当 $z arrow.r -log op("dist")(z, bb(C)^n without Omega)$ 在 $Omega$ 上多重次调，球壳 $D(0, 2) without overline(D)(0, 1)$ 说明这一条件不可去掉。

最后考虑单位球 $lr(\{ z in bb(C)^n : norm(z) < 1 \})$ 上的 Bergman 度量
$ (n + 1) lr(( frac(op("Re") lr(chevron.l u, v chevron.r), 1 - norm(z)^2) + frac(op("Re") (lr(chevron.l u, z chevron.r) lr(chevron.l z, v chevron.r)), (1 - norm(z)^2)^2) )) $
它在 Möbius 自同构与酉变换下不变，并给出 Bergman 梯度、曲线长度与 Bergman 距离；距离有闭式表达。若 $C^1$ 实值函数的 Bergman 梯度范数处处不超过 $L >= 0$，则它关于 Bergman 距离是 $L$-Lipschitz 的。Möbius 对合 $phi_a$ 保持闭单位球与单位球面，任何球自同构都是酉变换与某个 $phi_a$ 的复合，其复 Jacobi 行列式满足
$ norm(op("det") D_Phi phi_a (z))^2 = lr(( frac(1 - norm(a)^2, norm(1 - lr(chevron.l a, z chevron.r))^2) ))^(n + 1) $
Poisson–Szegő 核 $P(z, w) = lr(( frac(1 - norm(z)^2, norm(1 - lr(chevron.l w, z chevron.r))^2) ))^n$ 是球面测度在 $phi_a$ 下的变换密度，并在球面概率测度下积分为 1。球冠的球面测度由正则化不完全 Beta 函数精确给出，平面情形化为反正弦律；特别地，当 $norm(u) = 1$、$0 <= r < 1$、$0 <= alpha < pi$ 时
$ 2 integral_(op("cap")(u, alpha)) P(r u, w) dif sigma(w) - 1 = frac(4, pi) op("arctan") lr(( frac(1 + r, 1 - r) tan frac(alpha, 2) )) - 1 $

== 环面紧化、球代数与单位球面上的复切几何

设 $N$ 为格，$V$ 为实向量空间。

#definition[管状指数映射与 Siegel 管状区域][设 $i : N arrow.r.hook V$ 为整格。管状指数映射 $tau : V times V -> bb(T)_N$ 把 $z = (x, y)$ 送到特征
$ tau(x, y)(m) = exp lr((2 pi upright("i") (chevron.l m, x chevron.r + upright("i") chevron.l m, y chevron.r))) $。
它是群同态，核为 $i(N) times lr(\{0\})$，从而把 $V times V$ 一致化为复环面。定义热带环面赋值 $v : bb(T)_N -> V$ 由
$ chevron.l m, v(t) chevron.r = - frac(log norm(t(m)), 2 pi) $，
并对 $S subset V$ 令 $cal(S)(S) = v^(-1)(S)$，称为 $S$ 上的 Siegel 管状区域。]

#theorem[Siegel 管状区域上的有界性][设 $sigma subset V$ 为尖锥，$y_0 in V$。整特征 $m in N$ 属于 $sigma$ 的对偶半群，当且仅当 $norm(t(m))$ 在 Siegel 管状区域 $cal(S)(y_0 + sigma)$ 上有上界。]

#proof[赋值把范数的对数化为线性函数，故范数有上界等价于 $chevron.l m, dot.op chevron.r$ 在平移尖锥上有下界，而这又等价于它在锥上非负。]

例如对二维整格与正象限锥，存在非零特征的范数在相应的 Siegel 管状区域上有界，故上述判据不是空泛的。

以下设 $E$ 为复赋范空间。

#definition[球代数、(Z)-集与 (PI)-集][球代数 $A(overline(B)_E(0, 1))$ 由在闭单位球上连续、在开单位球上全纯的函数组成。单位球面上的紧集 $K$ 称为 (Z)-集，若存在 $f in A(overline(B)_E(0, 1))$ 使其零点集恰为 $K$；称为 (PI)-集，若对 $K$ 上每个不恒为零的连续函数 $g$，存在 $f in A(overline(B)_E(0, 1))$ 满足 $f|_K = g$，且在闭单位球去掉 $K$ 上有 $norm(f(z)) < sup_(zeta in K) norm(g(zeta))$。]

#theorem[峰插值集的基本性质][每个 (PI)-集都是 (Z)-集；非空 (PI)-集有峰函数，它在 $K$ 上等于 $1$ 而在闭单位球的其余点上模严格小于 $1$；(PI)-集的紧子集仍是 (PI)-集；(Z)-集对有限并封闭。若单位球面紧，则球代数中在开球上无零点的函数，其边界零点集是 (Z)-集。]

#proof[取 $g equiv 1$ 的插值函数即得峰函数；遗传性由 Tietze 延拓与径向收缩得到；有限并取各零点函数的乘积。]

反之，非平凡复赋范空间的整个单位球面不是 (Z)-集；而复内积空间单位球面上的单点集是 (PI)-集。球面上的零点还具有几何刚性。

#theorem[边界零点处的复切性][设 $gamma : bb(R) -> E$ 在 $t_0$ 处实解析并在 $t_0$ 附近取值于单位球面，$f$ 在 $gamma(t_0)$ 处复解析、在开单位球上无零点且在 $gamma(t_0)$ 处取零。则 $gamma$ 在 $t_0$ 处复切，即 $chevron.l gamma(t_0), gamma'(t_0) chevron.r = 0$。对取值于单位球面的实解析映射有相应的逐点版本，多项式情形为其特例。]

#proof[把 $f$ 在该点的全纯展开限制到实解析参数化上，再利用球面约束的一阶信息，即可推出速度向量与该点复正交。]

#definition[复切曲线与复切映射][设 $E$ 为复内积空间。曲线 $gamma : bb(R) -> E$ 称为在 $I subset bb(R)$ 上复切，若对每个 $t in I$ 有 $chevron.l gamma(t), gamma'(t) chevron.r = 0$；映射 $Phi : F -> E$ 称为在 $Omega subset F$ 上复切，若对每个 $x in Omega$ 与每个方向 $h in F$ 有 $chevron.l Phi(x), D Phi(x)(h) chevron.r = 0$。]

#theorem[复切映射的维数界][设 $Omega subset bb(R)^m$ 为非空开集，$Phi : bb(R)^m -> bb(C)^n$ 为 $C^1$ 映射，在 $Omega$ 上复切且非奇异，并取值于单位球面。则 $m <= n - 1$。]

#proof[对任意 $u, v$，复内积 $chevron.l D Phi(x)u, D Phi(x)v chevron.r$ 的虚部为零，故切像为 $bb(C)^n$ 的全实子空间；它又与 $Phi(x)$ 复正交，而非奇异性保证其维数为 $m$。]

复切映射也可用曲线刻画：$C^1$ 映射在开集上复切，当且仅当它与每条取值于该开集的 $C^1$ 曲线的复合都是复切曲线；该性质在复线性等距下不变。

#example[][$bb(C)^2$ 的单位球面上，$t |-> (cos t, sin t)$ 是复切曲线，而 $t |-> (e^(upright("i") t), 0)$ 不是。]

#definition[各向异性距离与 Riesz 容量][在复内积空间上，各向异性距离定义为 $d(zeta, eta) = sqrt(norm(1 - (chevron.l zeta, eta chevron.r)))$。在 $bb(C)^n$ 中取核
$ k_(n, alpha)(t) = cases(t^(alpha - n) & "若" t > 0 and alpha < n, log(e / t) & "若" t > 0 and alpha >= n, infinity & "若" t <= 0) $，
对测度 $mu$ 定义能量 $I_(n, alpha)(mu) = integral.double k_(n, alpha)(norm(1 - (chevron.l zeta, eta chevron.r))) dif mu(zeta) dif mu(eta)$，并令 $"cap"_(n, alpha)(S)$ 为 $I_(n, alpha)(mu)^(-1)$ 的上确界，其中 $mu$ 取遍支集为 $S$ 的紧子集的概率测度。]

在单位球面上，$d$ 是真正的距离，它在复线性等距下不变，并满足 $norm(zeta - eta)^2 <= 2 norm(1 - (chevron.l zeta, eta chevron.r))$。

#theorem[Riesz 容量的正性判据][集合 $S$ 的 Riesz 容量严格为正，当且仅当存在支集在 $S$ 的紧子集上的概率测度具有有限能量；容量对集合单调，空集的容量为零。单位球面上点处的 Dirac 测度能量为无穷，故单点集容量为零；而当 $0 < alpha < 1$ 时，$bb(C)$ 中单位球面的容量严格为正。]

#proof[把 $(0, 1]$ 上的 Lebesgue 测度沿 $t |-> e^(upright("i") t)$ 推前到单位圆上，得到一个有限能量的概率测度。]

#definition[加权 Dirichlet 型空间][对多重指标 $k in bb(N)^n$ 令 $w_alpha(k) = (n + abs(k))^alpha frac((n - 1)! k!, (n - 1 + abs(k))!)$，其中 $abs(k) = sum_i k_i$，$k! = product_i k_i!$。加权 Dirichlet 型空间 $D_alpha(bb(B)_n)$ 是单位球 $bb(B)_n subset bb(C)^n$ 上满足 $sum_k w_alpha(k) abs(hat(f)(k))^2 < infinity$ 的全纯函数所成的 Hilbert 空间，其 Taylor 系数由 $hat(f)(k) = f_(ell^2)(k) / sqrt(w_alpha(k))$ 恢复。]

在该空间上进一步考虑坐标平移算子与多项式乘子算子的循环性，并利用再生核与边界测度得到相应的非循环判据。

== 多复变数的 Dolbeault 方程与 Levi 问题

设 $n >= 1$，$Omega subset bb(C)^n$ 为开集，$mu$ 为 $bb(C)^n$ 上的加性 Haar 测度。记 $z = (z_0, dots, z_(n-1))$，$overline(partial)_j = frac(partial, partial overline(z)_j)$。全纯函数即满足 $overline(partial)_j u = 0$（对一切 $j$）的 $C^1$ 函数。

#definition[Dolbeault 形式][
$(0, q)$-形式是按严格递增多重指标 $I = (i_1 < dots < i_q)$ 编号的系数族 $f_I colon D -> bb(C)$，$q = 0$ 时它就是一个函数。其外微分由
$ (overline(partial) f)_I = sum_(r=1)^q (-1)^(r-1) overline(partial)_(i_r) f_(I without i_r) $
给出。满足 $overline(partial) f = 0$ 的形式称为 $overline(partial)$-闭的，方程 $overline(partial) u = f$ 的解称为 $f$ 的原函数。
]

#definition[Levi 形式与复合曲率][
对实值 $C^2$ 函数 $phi$ 与点 $z$，复 Hessian 矩阵 $L_phi (z) = (frac(partial^2 phi, partial z_i partial overline(z)_j))$ 称为 $phi$ 的 Levi 矩阵；$phi$ 多重次调和当且仅当 $L_phi (z)$ 在每点半正定。由 $L_phi (z)$ 在多重指标上诱导的 $q$ 阶加性复合矩阵记作 $A_(phi, q)(z)$，并记 $Q_(phi, q)(f, z) = lr(chevron.l A_(phi, q)(z)^(-1) f(z), f(z) chevron.r)$。
]

权 $phi$ 称为 $q$-复合正定的，若 $A_(phi, q)(z)$ 正定；此时二次型 $Q_(phi, q)(f, z)$ 非负，且给 $phi$ 加上任意有限个 $C^2$ 多重次调和函数只会使它减小，这一比较不等式是先验估计的核心。

这些对象具有标准的代数性质：系数 $C^2$ 时恒有 $overline(partial)^2 = 0$；Levi 矩阵是 Hermite 的，其半正定性传递给每个复合矩阵 $A_(phi, q)$；对紧支集的 $C^2$ 函数 $F$ 与平坦权 $phi = 0$，有 $integral norm(partial_k F)^2 dif mu = integral norm(overline(partial)_k F)^2 dif mu$。

#lemma[截断的 Friedrichs–Hörmander 估计][
设 $D$ 为开集，$phi$ 为 $D$ 上的 $C^2$ 权，$g$ 为加权 $L^2(D)$ 中的 $(0, q+1)$-形式并在分布意义下满足 $overline(partial) g = beta$，其带权形式伴随方程也成立。若 $chi$ 是支集紧于 $D$ 的光滑截断函数，则对 $chi g$ 作收缩磨光后所得的加权 $L^2$ 估计中，曲率项恰为复合曲率积分 $integral_D Q_(phi, q+1)(g, z) e^(-phi) dif mu$，而换位子只贡献含 $nabla chi$ 的可积项。
]

#theorem[Hörmander 加权 $L^2$ 存在定理][
设 $Omega subset bb(C)^n$ 为伪凸开集，$phi$ 为 $Omega$ 上的 $C^2$ 多重次调和权，$f$ 为 $L^2(Omega, e^(-phi) dif mu)$ 中分布意义下 $overline(partial)$-闭的 $(0, 1)$-形式。则存在 $u in L^2(Omega, e^(-phi) dif mu)$，在分布意义下满足 $overline(partial) u = f$，且可要求 $u$ 与该空间中全体全纯函数正交；这样的解在几乎处处意义下唯一。若 $f$ 光滑，则 $u$ 也光滑。若 $Omega$ 含于半径为 $R$ 的球内，则范数估计的常数可取 $e R^2$。
]

#proof[
把 $phi$ 换成 $phi + rho$，其中 $rho$ 是由凸斜坡函数构造的非负权，它在穷竭函数的某个子水平集上恒为零。对 $f$ 乘以支集紧于 $Omega$ 的截断函数并作磨光，利用上一引理以及 $overline(partial)$-闭形式所成闭子空间上的正交投影与 Riesz 表示定理得到先验界，再令截断半径趋于无穷并取弱极限。光滑性由 $overline(partial)$ 的内部 $C^infinity$ 椭圆性得到。
]

#corollary[Levi 问题][
设 $Omega subset bb(C)^n$ 为开集。以下条件互相等价：$Omega$ 伪凸；$Omega$ 具有光滑严格多重次调和穷竭；$Omega$ 多重次调和凸；$Omega$ 全纯凸；$Omega$ 是全纯域。特别地，伪凸域上每个光滑 $overline(partial)$-闭的 $(0, 1)$-形式都有光滑原函数，第一 Cousin 问题（加性全纯 $1$-上链的分裂）在伪凸域上可解。
]

#proof[
伪凸性经径向磨光与凸斜坡构造给出光滑严格多重次调和穷竭，Hörmander 定理则给出 $overline(partial)$ 的可解性，二者合起来推出全纯凸性与全纯域；反向由 Cartan–Thullen 论证与边界 Levi 形式的正性得到。多圆盘与整个空间上的高次 $(0, q+1)$-形式亦整体可解。
]

在具有紧支集的情形，$overline(partial)$ 方程的可解性还带有一个整体障碍：若 $u$ 为紧支集 $C^1$ 映射而 $h$ 在其支集的邻域上全纯，则 $integral h overline(partial)_j u dif mu = 0$。在维数至少为二时，Ehrenpreis 的紧支集定理断言 $overline(partial)$-闭的紧支集 $(0,1)$-形式总有紧支集原函数，且切片 Cauchy 原函数与坐标的选取无关；而在一维时该结论失效。

#example[Hartogs 球壳与尖锐性][
设 $0 < r < R$，$z = (z_0, z_1)$，并令 $Omega = lr(\{ z in bb(C)^2 | r^2 < norm(z)^2 < R^2 \})$。此开集非空且连通，但每个在其上全纯的函数都唯一延拓到球 $norm(z) < R$，故它不是伪凸域。其上的 Bochner–Martinelli 形式
$ omega_0 = frac(overline(z)_1, norm(z)^4), quad omega_1 = - frac(overline(z)_0, norm(z)^4) $
光滑且 $overline(partial)$-闭，并对任意连续权具有有限的加权 $L^2$ 范数，却不存在分布意义下的原函数。另一方向，一维时紧支集 $C^1$ 解的存在要求全纯矩全部消失；对 Bargmann–Fock 权 $phi_kappa (z) = kappa norm(z)^2$，加权 $L^2$ 估计中的常数 $kappa^(-1)$ 是尖锐的，并由 $z mapsto overline(z)_(j_0)$ 达到。
]

== 解析芽、分布 $bar(partial)$ 方程与一维加权 $L^2$ 存在性

本节整理复分析中处理 $bar(partial)$ 方程所需的解析与泛函工具，并在一维情形给出带奇异次调和权的存在性定理。先从解析函数芽的代数结构开始。

#definition[解析芽的消失理想][设 $E$ 为有限维实赋范空间，$0 in E$，$G : E -> bb(R)$，$W subset.eq E$。记 $cal(I)_(G,W)$ 为在 $0$ 的某邻域内于 $lr(\{ x in E | G(x) = 0 \}) inter W$ 上恒为零的实解析芽所成的理想；复解析情形同理。]

#lemma[解析芽环的 Noether 性][在有限维赋范空间的任一点处，实解析芽环与复解析芽环均为 Noether 环。因此 $cal(I)_(G,W)$ 由有限多个芽生成，解析零点集的正则轨迹也可由有限多个芽分离出来。]

#proof[把芽展开为收敛幂级数后，升链条件归结为局部环的标准论证；有限生成性与正则轨迹的提取随即得到。]

与这一代数结构平行的是圆盘上解析多项式族的约化。设 $P$ 为圆盘 $abs(z) < rho$ 上的首一解析多项式族，次数 $d >= 1$，其系数是参数 $z$ 的全纯函数。

#lemma[平方无因子约化][在上述圆盘上存在首一解析因式 $Q$，使 $P$ 的无重因子部分恰由 $Q$ 给出，余下的因子由 $Q$ 与 $P$ 的最大公因式确定。由此得到整体 Weierstrass 多项式，并给出各 Puiseux 分支的参数化。]

#proof[在判别式的非零轨迹上纤维是无重根多项式；利用系数的解析性把这一分解延拓到整个圆盘。]

以下转入分析部分。设 $iota$ 为有限指标集，$Omega subset.eq bb(C)^iota$ 为开集，$mu$ 为其上的可加 Haar 测度。

#definition[分布 $bar(partial)$ 方程与指数加权测度][设 $u$ 与 $f = (f_j)_(j in iota)$ 在 $Omega$ 上局部可积。若对每个紧支光滑检验函数 $psi$ 与每个 $j$ 都有 $integral_Omega u bar(partial)_j psi dif mu = - integral_Omega f_j psi dif mu$，则称 $u$ 在分布意义下满足 $bar(partial) u = f$；对 $f$ 本身成立的相应恒等式称为 $bar(partial)$-闭性。给定实值函数 $phi$，称 $dif mu_phi (z) = e^(-phi(z)) dif mu(z)$ 为指数加权测度。]

#theorem[分布 $bar(partial)$ 方程的 Weyl 正则性][设 $u$ 在 $Omega$ 上局部可积且在分布意义下满足 $bar(partial) u = f$。则 $u$ 的正则性由 $f$ 决定：$f$ 的系数光滑时 $u$ 光滑，$f$ 的系数连续时 $u$ 连续。同一 $f$ 的两个解之差全纯，且方程与闭性在几乎处处修改及局部化下保持。]

#proof[对光滑右端先用磨光核作局部 $L^2$ 估计，再通过弱极限把结论传给一般情形；连续情形使用同一核的一致估计。]

奇异权的情形需要势论工具。设 $u$ 为 $bb(C)$ 上取值于扩充实数的多次调和函数，且不恒为 $-infinity$。它在紧集上可由单调下降的 Lipschitz 函数列逼近，这就给出了单调光滑化的前提。

#lemma[次调和函数的光滑径向磨光][对上述 $u$ 存在一族光滑函数 $U_epsilon$（$epsilon > 0$），随 $epsilon$ 单调下降并逐点收敛于 $u$；同时 $u$ 几乎处处有限且局部可积。]

#proof[先用 Baire 技巧在紧集上构造单调下降的 Lipschitz 逼近，再作径向磨光，并利用 Poisson 核控制积分。]

取极限还需要弱紧性：$L^2$ 中的有界列有弱收敛子列，对可数穷竭作对角抽取可得局部弱 $L^2$ 极限，而分布 $bar(partial)$ 方程在弱极限下保持；沿逼近权的加权 $L^2$ 下半连续性由 Egorov 定理给出。在相对紧开集上一致有界的全纯函数列可抽取紧集上一致收敛的子列，因此解的穷竭极限仍是解。伪凸开集上的光滑严格多次调和穷竭则由光滑凸过渡函数 $tau(t) = integral_0^t e^(-1/(s - 1/4)) dif s$ 构造，其中被积函数在 $s <= 1/4$ 处取零。

#theorem[Hörmander 一维加权 $L^2$ 存在性][设 $u$ 为 $bb(C)$ 上取值于扩充实数的多次调和函数，不恒为 $-infinity$，$g$ 满足 $integral_(bb(C)) abs(g)^2 e^(-u) dif V < infinity$。则存在局部可积函数 $alpha$，在分布意义下满足 $bar(partial) alpha = g$，且 $integral_(bb(C)) abs(alpha)^2 e^(-u) dif V$ 有限，其加权范数由 $g$ 的加权范数控制。]

#proof[先对光滑权用光滑磨光与弱 $L^2$ 紧性求解，再以单调光滑化逼近奇异权，并利用 Egorov 型下半连续性使加权可积性在极限中保持。]

一维的分布 Cauchy–Riemann 方程与 $bb(C)$ 上 $(0,1)$ 型方程的定义一致，并允许对右端作几乎处处替换。若 $g$ 光滑，则可取光滑解 $alpha$；实值次调和权是上述结论的特例。例如取 $u(z) = log norm(z)$（$u(0) = -infinity$）及支在圆环 $1 < norm(z) < 2$ 内的非零光滑紧支函数 $g$，定理仍给出 $g$ 的一个解，说明结论确实涵盖奇异权。

== 加权 $overline(partial)$ 算子的形式伴随、Hörmander 估计与 Friedrichs 逼近

设 $iota$ 为有限全序指标集，$bb(C)^iota$ 的坐标记为 $z = (z_j)_(j in iota)$，$dif mu$ 为其上的 Lebesgue 测度。给定实值权函数 $phi$，以 $L^2(e^(-phi) dif mu)$ 记关于测度 $e^(-phi(z)) dif mu(z)$ 平方可积的函数空间。当 $phi$ 连续时，连续紧支撑函数属于该空间，而其中的元素均局部可积，故可在其上取分布导数。

#definition[扭转 Wirtinger 导数与加权形式伴随][
设 $phi in C^2(bb(C)^iota, bb(R))$。对光滑函数 $w$ 与 $j in iota$，令
$ delta_j^phi w = frac(partial w, partial z_j) - frac(partial phi, partial z_j) w. $
对 $(0,1)$ 型形式 $f = (f_j)_(j in iota)$，令
$ theta.alt_phi^((1)) f = - sum_(j in iota) delta_j^phi f_j; $
一般地，对系数由有限子集 $K subset iota$ 标记的 $(0,q+1)$ 型形式，令
$ (theta.alt_phi f)_K = - sum_(j in.not K) (-1)^(m(j,K)) delta_j^phi f_(K union \{j\}), $
其中 $m(j,K)$ 为 $K$ 中小于 $j$ 的指标个数。
]

若 $phi$ 与 $w$ 在开集 $U$ 上为 $C^n$，且 $m + 1 <= n$，则 $delta_j^phi w$ 在 $U$ 上为 $C^m$。

#lemma[Levi 换位子与加权分部积分][
设 $phi$ 与 $w$ 在 $z$ 处二阶可微，则
$ e^(phi(z)) frac(partial, partial z_j)(e^(-phi) w)(z) = (delta_j^phi w)(z), $
且
$ lr([delta_j^phi, frac(partial, partial overline(z_k))]) w = cal(L)_phi(z)(e_k, e_j) w(z), $
其中 $cal(L)_phi$ 为 $phi$ 的 Levi 形式，$e_j$ 为第 $j$ 个坐标方向。若 $u$、$w$ 在开集 $U$ 上为 $C^1$ 且其中之一紧支撑于 $U$，则 $-delta_j^phi$ 是 $frac(partial, partial overline(z_j))$ 关于 $e^(-phi) dif mu$ 的伴随；因而 $theta.alt_phi^((1))$ 及其一般次数的变体是 $overline(partial)$ 的加权形式伴随。
]
#proof[前两式由 Leibniz 法则与二阶导数的对称性直接算出；伴随性则是对 $integral u overline(frac(partial w, partial overline(z_j))) e^(-phi) dif mu$ 分部积分，支撑条件使边界项消失。]

#theorem[Morrey–Kohn–Hörmander 恒等式与 Hörmander 加权估计][
设 $U subset bb(C)^iota$ 为开集，$phi$ 在 $U$ 上为 $C^2$，$f$ 为紧支撑于 $U$ 的 $C^2$ 的 $(0,q+1)$ 型形式。则 $overline(partial) f$ 与 $theta.alt_phi f$ 的加权 $L^2$ 范数平方之和可表示为 $sum_(j,K) integral abs(delta_j^phi f_K)^2 e^(-phi) dif mu$ 与一个由 Levi 形式给出的曲率项之和。若 Levi 形式满足下界
$ "Re" cal(L)_phi(z)(v,v) >= c(z) sum_(j in iota) abs(v_j)^2, quad z in U, $
其中 $c$ 在 $U$ 上连续，则 $integral_U c(z) norm(f(z))^2 e^(-phi(z)) dif mu(z)$ 被 $overline(partial) f$ 与 $theta.alt_phi f$ 的加权 $L^2$ 范数平方之和控制；$q = 0$ 即 $(0,1)$ 型形式的相应估计。
]
#proof[展开 $integral norm(theta.alt_phi f)^2 e^(-phi) dif mu$，用 Levi 换位子把交叉项改写为 Levi 形式与 $f$ 的配对，即得恒等式；舍去其中非负的平方项便得到估计。]

#example[Bargmann–Fock 权与平坦权][
权 $phi(z) = sum_(j in iota) abs(z_j)^2$ 在 $bb(C)^iota$ 上为 $C^2$ 且满足 $c = 1$ 的严格 Levi 下界，故上述估计非空。反之，当 $iota$ 非空时，平坦权 $phi = 0$ 不给出全局 $L^2$ 强制性：不存在常数 $c_0 > 0$，使 $c_0 sum_j integral norm(f_j)^2 dif mu$ 对所有紧支撑 $C^2$ 形式都被无权的 $(0,2)$ 旋度项与 $norm(theta.alt_0^((1)) f)^2$ 控制，这由伸缩 $z mapsto lambda z$ 时两端的缩放阶数不同可见。
]

设 $phi$ 连续，记 $cal(H)_phi$ 为 $L^2(e^(-phi) dif mu)$ 中在 $bb(C)^iota$ 上分布意义下 $overline(partial)$ 闭的 $(0,1)$ 型形式所成的子空间。它是闭的 Hilbert 子空间，其元素恰为与所有紧支撑光滑测试函数的配对恒为零者。紧支撑 $C^2$ 函数的 $overline(partial)$ 梯度属于 $cal(H)_phi$；在 $bb(C)^2$ 上 $cal(H)_phi$ 非平凡，并且存在不属于它的元素。

#theorem[Friedrichs 逼近与全局加权强制性][
设 $g in cal(H)_phi$ 的弱 $theta.alt_phi^((1))$ 散度为 $theta$，$chi$ 为光滑紧支撑实值截断函数。则 $chi g$ 的卷积磨光满足磨光后的 Hörmander 加权估计，其交换子项在磨光半径趋于零时消失。设 $c >= c_0 > 0$ 在 $bb(C)^iota$ 上成立，$psi$ 为紧支撑 $C^2$ 的 $(0,1)$ 型形式，$Psi$ 为 $psi$ 在 $cal(H)_phi$ 上的正交投影。则 $Psi$ 与 $psi$ 对任意 $f in cal(H)_phi$ 的配对相同，其弱 $theta.alt_phi^((1))$ 散度为 $theta.alt_phi^((1)) psi$，且 $integral c(z) norm(Psi(z))^2 e^(-phi(z)) dif mu(z)$ 被 $overline(partial) Psi$ 与 $theta.alt_phi^((1)) psi$ 的加权 $L^2$ 范数平方之和控制；特别地，$theta.alt_phi^((1)) psi$ 与 $cal(H)_phi$ 中元素配对时满足 Cauchy–Schwarz 对偶估计。
]
#proof[先对截断形式 $chi g$ 作卷积磨光，磨光核的一阶矩估计给出交换子的一致控制；令磨光半径趋于零，再令 $chi$ 沿径向趋于 $1$，由弱紧性得到全局估计。投影的配对与散度性质则由 $cal(H)_phi$ 的闭性及加权分部积分推出。]

#theorem[单位球的一致全纯支撑隆起][
设 $B subset bb(C)^(n+1)$ 为欧氏单位球，$p$ 为其边界点。则存在在 $p$ 处对 $B$ 作扇形与切缝锥形 bumping 得到的严格嵌套伪凸区域 $Omega_"half" subset Omega_"star"$，其配套的整全纯线性支撑函数为 $Phi(z) = chevron.l p, z - p chevron.r$，且相应的几何与解析数据可取得与 $p$ 无关的一致常数。
]
#proof[在 $p$ 处取以支撑超平面为底的切缝锥，并用 $Phi$ 的水平集作截断，即得嵌套的伪凸区域；支撑函数的线性性使所得估计对 $p$ 一致。]

== 符号变差、符号正则矩阵与奇异 Sturm–Liouville 问题

设 $bb(R)$ 为有序交换环，$x = (x_1, dots, x_n) in bb(R)^n$。

#definition[弱变号数与强变号数][删去 $x$ 的全部零分量后，相邻分量符号相反的次数称为弱变号数 $S^-(x)$。把每个零分量任意指定为正号或负号，得到 $x$ 的一个符号补全；强变号数 $S^+(x)$ 是所有符号补全的弱变号数的最大值，约定 $S^+(0) = n$。]

恒有 $S^-(x) <= S^+(x)$；没有零分量时两者相等，非零向量的强变号数不超过 $n-1$，零分量的个数不超过 $S^+(x)$。$S^-(x) = r$ 当且仅当存在 $r+1$ 个严格递增的指标，其上符号严格交替；强变号数有相应的弱交替子列刻画。沿严格递增子列取弱变号数不增，乘以非零标量保持不变；沿收敛序列，$S^-$ 下半连续而 $S^+$ 上半连续。最大符号补全的初号与末号由 $x$ 唯一确定。

把下标看成模 $n$ 的循环并首尾相接，取所有起点下弱变号数的最大值，得到循环弱变号数 $S_c^-(v)$，它恒为偶数；循环强变号数 $S_c^+(v)$ 同样由符号补全定义。循环前向差分 $(Delta_c v)_i = v_(i+1) - v_i$ 与循环移位、循环矩阵的乘法可交换。

#proposition[循环单峰性][向量 $v$ 循环单峰，即它的某个循环移位先不减后不增，当且仅当 $S_c^-(Delta_c v) <= 2$。此时 $S_c^-(v) <= 2$；若 $S_c^+(v) > 2$，则 $v$ 含有两个循环相邻的零分量。]

#definition[符号正则矩阵][设 $A$ 为 $m times n$ 矩阵，$epsilon_k in lr(\{ 1, -1 \})$。若对每个 $k >= 1$ 以及任意严格递增的行指标与列指标，相应的 $k$ 阶子式 $Delta$ 满足 $epsilon_k Delta >= 0$，则称 $A$ 关于符号模式 $epsilon$ 符号正则；全部换成严格不等式时称为严格符号正则。只要求 $1 <= k <= r$ 时称为 $r$ 阶符号正则。]

常值模式 $epsilon_k = 1$ 时，符号正则即全非负，严格符号正则即全正。符号正则性对两侧正对角缩放、末尾补零行与补零列封闭；行或列反序把模式变为 $(-1)^floor(k/2) epsilon_k$。由 Cauchy–Binet 公式，$r$ 阶符号正则矩阵的乘积仍是 $r$ 阶符号正则的，模式相乘；阶数不小于 $min(m, n)$ 时，$r$ 阶概念与无界概念一致。

#theorem[Karlin 连续子式判据][在严格全序的交换环上，矩阵严格符号正则当且仅当它的全部连续子式有一致的严格符号；对 $r$ 阶情形，只需考察阶数不超过 $r$ 的连续子式。]

#proof[必要性直接。充分性由 Desnanot–Jacobi 凝聚恒等式给出：反复用连续子式表示一般子式，即可把符号控制逐阶传递。]

实矩阵中，$r$ 阶严格符号正则矩阵在 $r$ 阶符号正则矩阵中按逐元素拓扑稠密，证明用全正的高斯核作保序平滑并作秩一修正；插入定理保证可在底行或右列添入一行（列）而保持任意给定的新阶符号。

#theorem[变差缩减定理][设 $A$ 为 $m times n$ 实矩阵，$x in bb(R)^n$ 非零且 $S^-(x) <= r - 1$。若 $A$ 是 $r$ 阶严格符号正则的，则 $A x != 0$ 且 $S^+(A x) <= r - 1$；若 $A$ 是 $r$ 阶符号正则的，则 $S^-(A x) <= r - 1$。弱变号数取等时，$A x$ 的初号与末号由 $x$ 的相应符号与符号模式确定。]

#proof[按 $x$ 的符号把指标分块，把 $A x$ 的分量写成子式与块向量的组合，再用子式符号的交替性排除更多的变号；严格情形改对符号补全论证。]

符号变差也控制积分。若 $f$ 与 $g$ 在 $(0, infinity)$ 上有相同的弱变号节点和相同的初号，则 $f g >= 0$ 几乎处处，可积时 $integral_0^infinity f(t) g(t) dif t >= 0$；严格变号且初号相反时积分为负；凸函数与幂多项式插值给出进一步的交叉积分不等式。此外，Ostrowski 型定理断言单调的中凸函数连续，单调的正值乘法中凸函数亦然；单点连续的正值乘法 Cauchy 函数必为幂函数。

设 $0 <= l$，$sigma in L^2(0, l)$ 为实值函数，位势 $q = sigma'$ 按分布理解，Savchuk–Shkalikov 拟导数为 $y^[1] = y' - sigma y$。

#definition[Carathéodory 解][复值函数对 $(y, y^[1])$ 称为方程 $-y'' + sigma' y = lambda y$ 在 $[0, l]$ 上的 Carathéodory 解，若二者都在 $[0, l]$ 上连续，且 $y(x) = y(0) + integral_0^x (sigma(t) y(t) + y^[1](t)) dif t$，且 $y^[1]$ 满足方程给出的相应积分关系。]

对任意初值存在唯一解，解空间由基本解 $C(x, lambda)$ 与 $S(x, lambda)$ 张成，二者初值分别为 $(1, 0)$ 与 $(0, 1)$，关于 $lambda$ 为整函数，修正 Wronskian 恒为 $1$。零位势时 $C(x, rho^2) = cos(rho x)$，$S(x, rho^2) = sin(rho x) / rho$。

#theorem[Dirichlet 谱与反问题][设 $l > 0$。函数 $lambda mapsto S(l, lambda)$ 的零点全为实数且都是单重的，它们构成严格递增的 Dirichlet 特征值序列 $nu_0 < nu_1 < dots$；范数常数 $beta_n = integral_0^l S(x, nu_n)^2 dif x$ 为正，并等于 $S$ 关于 $lambda$ 的导数在 $(l, nu_n)$ 处的值与 $S^[1](l, nu_n)$ 之积。若两个原函数的特征值序列、全部范数常数与区间积分都相同，则它们几乎处处相等。]

#proof[前两断言由 Lagrange 恒等式与 Wronskian 恒等式得到；唯一性部分先作零均值规范，再由谱数据确定相应的积分核。]

时间反演 $tilde(sigma)(t) = -sigma(l - t)$ 保持 Dirichlet 谱，并给出单谱等谱不唯一的例子；$sigma$ 与 $sigma + c$ 谱数据相同，故零均值规范必要。

对 $q in L^2(0, l)$，Goursat 核 $K(x, t)$ 在特征三角形 $0 <= x <= l$、$-x <= t <= x$ 上连续，在特征坐标 $u = (x + t) / 2$、$v = (x - t) / 2$ 下满足 Volterra 方程，且 $K(x, x) = (1/2) integral_0^x q(s) dif s$。变换算子

$ T[f](x) = f(x) + integral_(-x)^x K(x, t) f(t) dif t $

把二阶可微的 $f$ 变为方程 $(T f)'' - q T f = T[f'']$ 的解；于是 $T[cos(rho dot)]$ 与 $T[sin(rho dot) / rho]$ 给出 $y'' - (q - rho^2) y = 0$ 的基本解，并与原函数 $sigma(s) = integral_0^s q$ 的基本解一致。核的 Fourier–Legendre 矩给出这些解的 Bessel 函数级数表示。高能时 $rho S(x, rho^2) = sin(rho x) + o(e^(x abs(op("Im") rho)))$ 对 $x in [0, l]$ 一致，$C(l, rho^2) - cos(rho l)$ 有同型上界；沿负实轴趋于无穷时 $e^(-a y) y S(a, -y^2)$ 收敛。

== Bessel 势、圆周重排与 Sobolev 嵌入的紧性

设 $E$ 为 $d$ 维实内积空间。阶 $s>0$ 的 Bessel 势核 $G_s$ 是偶的、非负的 $L^1(E)$ 核，质量为 $1$，Fourier 变换为 $(1+norm(xi)^2)^(-s/2)$。它在原点之外严格为正，在无穷远处指数衰减；当 $0<s<d$ 时被 $norm(x)^(s-d)$ 上下控制，故 $G_s in L^r(E)$ 当且仅当 $r<d/(d-s)$，在临界指数处只属于弱 $L^(d/(d-s))$ 空间。四维时阶 $2$ 的移位核满足 $G_2^((lambda))(x) <= (4 pi^2 norm(x)^2)^(-1)$，其递减重排由 $s^(-1/2)$ 控制。

#theorem[Bessel 势的反演][设 $s>0$，$1<=q<infinity$，$g in L^q(E)$。则负阶 Bessel 势 $J^(-s)g$ 作为缓增分布等于卷积 $G_s star g$，且卷积算子是 $J^s$ 的右逆。特别地，当 $1<q<infinity$、$k>=1$ 时，$W^(k,q)(E)$ 中每个函数均可表为 $G_k star g$，$g in L^q(E)$。]

圆周上的对称递减重排 $f^*$ 先在基本域 $[-pi,pi]$ 上定义，再偶地、$2pi$-周期地延拓到 $bb(R)$。它是偶的、$2pi$-周期的，在 $[0,pi]$ 上单调不增，并保持连续性与 $L^2$ 范数。

#theorem[Baernstein–Taylor 不等式与分数阶 Pólya–Szegő 不等式][设 $f$ 为连续的 $2pi$-周期函数，$K$ 为连续、$2pi$-周期、偶且在 $[0,pi]$ 上单调不增的核。则
$ integral_(-pi)^pi integral_(-pi)^pi f(x)K(x-y)f(y) dif y dif x <= integral_(-pi)^pi integral_(-pi)^pi f^*(x)K(x-y)f^*(y) dif y dif x $。
此外，对 $0<alpha<=2$，重排不增大分数阶 Dirichlet 半范数 $sum_(n in bb(Z)) abs(n)^alpha abs(hat(f)_n)^2$。]

在圆周的周期 Sobolev 空间 $H^s(bb(T))$（$s>1/2$）中，实值、偶、奇函数分别由 Fourier 系数满足 $a_(-n)=overline(a_n)$、$a_(-n)=a_n$、$a_(-n)=-a_n$ 刻画；三者对求导、卷积与逐点乘法封闭，实值函数唯一分解为偶部与奇部，实偶函数对应余弦级数。对几乎处处取值于单位圆周且属于 VMO 的映射，可借小尺度球平均的径向投影定义绕数：它只依赖几乎处处等价类，对逐点乘法可加，并与连续映射的拓扑度一致。

#theorem[次临界 Rellich–Kondrachov 紧性][设 $Omega subset E$ 为有界开集，无需边界正则性，$1<=p<infinity$，$1<=q<infinity$，$p^(-1)<q^(-1)+d^(-1)$。则嵌入 $W_0^(1,p)(Omega) arrow.r.hook L^q(Omega)$ 是紧算子；而在临界指数 $p^(-1)=q^(-1)+d^(-1)$ 处，对任何非空开集该嵌入都不紧。]

分数阶情形中，设 $1<=p$，$0<s$，$s p<d$，$p_s^*=d p/(d-s p)$，则 $W^(s,p)(E) arrow.r.hook L^(p_s^*)(E)$ 连续，嵌入常数在 $p$ 的紧区间上一致，缩放论证表明这是唯一可用的指数。Ehrling–Lions 插值断言：对任意实赋范空间 $Z$ 与单射连续线性算子 $T:W_0^(1,p)(Omega) -> Z$，有 $norm(u)_(L^q)<=epsilon norm(u)_(W^(1,p))+C_epsilon norm(T u)_Z$。当 $d<l p$ 时，$C^l$ 函数在有界凸开集、紧凸体与闭立方体上满足逐点估计 $abs(u(x))^p<=C sum_(k=0)^l integral norm(D^k u)^p$；$l=0$ 或 $l p<d$ 时此类估计不成立。在截断柱体 $Omega times (-M,M)$ 上，$r>n+1$ 时 $W^(1,r)$ 到连续函数空间的嵌入是紧的，故弱收敛蕴含连续代表元的一致收敛，并可沿可数多个柱体作对角线抽取。

设 $V$ 为实 Banach 空间，$H$ 为完备实内积空间，$iota:V -> H$ 连续线性。Gelfand 演化空间由 $u in L^2((a,b);V)$ 且弱导数 $u' in L^2((a,b);V^*)$ 的轨道组成，枢轴映射把 $u$ 送到 $t |-> iota(u(t))$。对等分区间取分片常数的 Steklov 平均 $P_N$；当 $iota$ 紧时每个 $P_N$ 紧，且 $P_N$ 在算子范数下收敛到枢轴映射。

#theorem[Aubin–Lions–Simon 抛物紧性][若 $iota:V -> H$ 紧（不要求单射或稠密值域），则枢轴映射从 Gelfand 演化空间到 $L^2((a,b);H)$ 是紧算子。反之，取 $V=H=L^2(bb(R))$、$iota$ 为恒等映射时枢轴映射不紧，故紧性假设不可去。]

更一般地，设 $X_0 arrow.r.hook X_1 arrow.r.hook X_2$ 为实 Banach 空间的三重嵌入，$1<=p<infinity$，$1<q<=infinity$，且第一嵌入紧。若 $u_n$ 在 $L^p((a,b);X_0)$ 中有界、$u_n'$ 在 $L^q((a,b);X_2)$ 中有界，则 $u_n$ 在 $L^p((a,b);X_1)$ 中相对紧。典型例子是三维球上的 $H^1(B_R) arrow.r.hook L^2(B_R) arrow.r.hook (W_0^(1,r)(B_R))^*$，其中 $6/5<=r<infinity$。

因果指数卷积 $(K f)(s)=integral_(-infinity)^s e^(u-s)f(u) dif u$ 给出阻尼方程 $rho'+rho=f$ 的解。对连续有界的 $f$，它是唯一在 $(-infinity,0]$ 上有界的解；$K$ 在上确界范数下是压缩，并保持单调性与 $C^n$ 正则性。在 $L^2(bb(R))$ 上 $K$ 仍是压缩，且与 $H^1(bb(R))$ 中的算子 $(dif/(dif x)+1)^(-1)$ 一致；对 $g in L^1(bb(R))$ 有 $norm(K g)_(L^2)<=(1/sqrt(2)) integral abs(g)$。

一维 Sobolev 演算中，$W^(1,p)(a,b)$ 与 $W^(2,p)(a,b)$ 对逐点乘法封闭并满足弱 Leibniz 法则。复值情形有连续代表元、端点迹、Poincaré 与 Poincaré–Wirtinger 不等式、Rellich 紧性，以及由变分恒等式到 $H^2$ 正则性的提升。

#theorem[悬臂梁不等式][设 $u in H^2(a,b)$ 满足 $u(a)=u'(a)=0$。则 $u(x)=integral_a^x (x-s)u''(s) dif s$，且
$ integral_a^b (u')^2 dif x <= ((b-a)^2/2) integral_a^b (u'')^2 dif x , quad (u'(b))^2 <= (b-a) integral_a^b (u'')^2 dif x $，
两个常数均由二次函数取等。]

二阶导算子给出左端固定空间 $H^2_"cl"(a,b)$ 与 $L^2(a,b)$ 之间的拓扑同构，其逆为二重 Volterra 积分。四阶悬臂空间 $H^4_"cant"(a,b)=lr(\{u in H^4(a,b) | u(a)=u'(a)=u''(b)=u'''(b)=0\})$ 满足 $integral (D^4 u)v = integral (D^2 u)(D^2 v)$，其中 $v in H^2_"cl"(a,b)$，且在 $H^2_"cl"(a,b)$ 中稠密。设 $\si g m a$ 为 $(0,1)$ 上的退化权，加权空间 $H^2_"sigma"(0,1)$ 由 $u in H^1(0,1)$ 且 $sqrt(sigma)u'' in L^2(0,1)$ 的函数组成；在 $u(0)=0$ 的子空间上有 $norm(u)_(L^2)^2<=(1/2)norm(u')_(L^2)^2$。若弯矩 $M=sigma u''$ 属于 $H^1(0,1)$，则在强退化端点处 $M(0)=0$，并有相应的 Rellich 乘子恒等式。

#definition[Bessel 对][设 $R in [0,infinity]$。系数对 $(V,W)$ 称为 $(0,R)$ 上的 Bessel 对，如果 Sturm–Liouville 方程 $(V y')'+W y=0$ 在 $(0,R)$ 上有严格正的 $C^1$ 解 $f$。]

若 $(V,W)$ 为 Bessel 对，$g$ 为 $(0,R)$ 内紧支的 $C^1$ 函数，则
$ integral_0^R (V (g')^2-W g^2) dif r = integral_0^R V f^2 ((g/f)')^2 dif r $。
经典对 $(r^2,1/4)$ 以 $r^(-1/2)$ 为正解，而 $(1,1)$ 在 $(0,infinity)$ 上不是 Bessel 对。权的双曲转移 $r^m |-> sinh^m r$ 给出双曲空间径向的 Hardy–Rellich 恒等式，以及非径向角模态余项的非负判据。

边界带 $S_h(Omega)=lr(\{x in Omega | delta_Omega(x)<h\})$ 是开集，正则化边界距离 $tilde(delta)_(Omega,h)=h+delta_Omega$ 是 $1$-Lipschitz；$h<=D'-D$ 时 $S_(D+h)(Omega) subset S_(D')(Omega)$，$h<D'-D$ 时其闭包与 $Omega$ 的交亦包含于 $S_(D')(Omega)$。若 $abs(w)<=M$ 几乎处处，则 $abs(integral w f g)<=M norm(f)_(L^2)norm(g)_(L^2)$；以 $tilde(delta)^(-(1/2-epsilon))$ 为权，可将支集在边界带内的 $L^2$ 函数实现为对偶泛函，其范数被 $C_w M norm(v)_(L^2)$ 控制。在有界 Lipschitz 域上，$norm(u)_(L^2)<=C(norm(gamma u)_(L^2(partial Omega))+norm(nabla u)_(L^2))$，去掉迹项即失效；Lipschitz 域具有连续边界图卡。零迹复值空间 $H^2(Omega;bb(C)) inter H_0^1(Omega;bb(C))$ 上有 Green 恒等式 $integral overline(Phi) Delta Phi = - integral abs(nabla Phi)^2$。

三维球上有尺度不变的 $W^(1,1)(B_r) arrow.r.hook L^(3/2)(B_r)$ 与 $H^1(B_r) arrow.r.hook L^6(B_r)$，并有 $2<=q<=6$ 的 Gagliardo–Nirenberg 插值。在 $d$ 维非退化方体上，$W^(m,infinity)$ 球的元素满足 $abs(g(x))<=C norm(g)_(L^2)^(2m/(2m+d))$，指数是最优的。

== Sobolev 空间与 Hardy 型不等式

设权函数 $sigma : bb(R) -> bb(R)$ 在 $[0,1]$ 上连续、在 $(0,1]$ 上正且连续可微，并满足 $sigma(0) = 0$。其退化指数定义为 $ K_sigma = sup_(x in (0,1]) x abs(sigma'(x)) / sigma(x) $。

#definition[退化扩散权][称 $sigma$ 为 $(0,1)$ 上的退化权，若 $K_sigma < 2$。其中 $0 < K_sigma < 1$ 的情形称为弱退化，$1 <= K_sigma < 2$ 的情形称为强退化。]

#theorem[退化权的 Hardy 型可积性][若 $sigma$ 弱退化，则对一切 $x in [0,1]$ 有 $sigma(1) x^(K_sigma) <= sigma(x)$，因而 $1/sigma$ 在 $(0,1)$ 上可积。对任意退化权，$x/sigma(x)$ 在 $(0,1)$ 上可积，并且存在 $C > 0$ 与 $beta > 0$，使 $x integral_x^1 1/sigma(t) dif t <= C x^beta$ 对一切 $x in (0,1]$ 成立。]

#proof[由 $x abs(sigma'(x)) <= K_sigma sigma(x)$ 积分可得 $x |-> x^(K_sigma)/sigma(x)$ 的单调性与幂次下界；强退化时改用线性上界 $sigma(x) <= M x$。可积性则由与幂函数的比较得到。]

幂权 $sigma(x) = c x^alpha$（$c>0$）的退化指数恰为 $alpha$，故 $0<alpha<1$ 时弱退化、$1<=alpha<2$ 时强退化；$alpha=1$ 时 $1/sigma$ 不可积，说明弱退化中的条件不可放宽。对加权二阶空间 $H^2_sigma(0,1)$ 中的函数，一阶导数在 $(0,1]$ 上有局部绝对连续的连续代表元，右端点迹连续，且 $lim_(x -> 0^+) x (u'(x))^2 = 0$。

设 $a<b$，$f$ 在 $[a,b]$ 上绝对连续且导数平方可积。

#theorem[Dirichlet–Wirtinger 不等式][若 $f(a)=f(b)=0$，则
$ integral_a^b f(t)^2 dif t <= ((b-a)/pi)^2 integral_a^b f'(t)^2 dif t $
且常数最优，基模 $t |-> sin(pi (t-a)/(b-a))$ 使等号成立。]

若仅设 $abs(f(a)) <= M$、$abs(f(b)) <= M$，则有带端点项的修正 Poincaré 不等式，常数函数 $f equiv M$ 取等；完全去掉端点条件时，任何常数都不能控制 $integral f^2$。

半直线 $Omega = (0,infinity)$ 上，$H^1(Omega)$ 的元素有 $[0,infinity)$ 上的连续代表元，满足 $abs(u(b)-u(a)) <= sqrt(abs(b-a)) norm(nabla u)$，并在 $+infinity$ 处趋于零；逐点乘法使它成为 Banach 代数，且 $norm(u v) <= 2 norm(u) norm(v)$。对 $H^2(Omega)$ 中的函数成立分部积分与对称 Green 恒等式；算子 $I + dif/(dif t)$ 在 $H^1_0([0,infinity))$ 上是极大单调且满射的。

设 $E$ 为 $n$ 维实内积空间，$Omega subset E$ 为开集。

#definition[分数阶 Gagliardo–Sobolev 空间][对 $1<=p<infinity$ 与 $0<s<1$，$W^{s,p}(Omega)$ 是 $L^p(Omega)$ 中使
$ integral_Omega integral_Omega abs(u(x)-u(y))^p / norm(x-y)^(n+p s) dif x dif y < infinity $
的函数所成的空间，其范数由 $L^p$ 范数与该能量的 $1/p$ 次幂给出。$W_0^{s,p}(Omega)$ 由 $W^{s,p}(E)$ 中在 $Omega$ 外几乎处处为零的函数组成。]

#theorem[分数阶嵌入与紧性][若 $1<=p<infinity$、$0<s<1$，则 $W^{1,p}(E)$ 连续嵌入 $W^{s,p}(E)$，$W_0^{1,p}(Omega)$ 连续嵌入 $W_0^{s,p}(Omega)$。在有界 Lipschitz 区域上，当 $2s<n$ 时 $W^{s,2}(Omega)$ 连续嵌入 $L^(2n/(n-2s))(Omega)$，且对一切 $q < 2n/(n-2s)$ 该嵌入是紧的；在有界区域上，$W_0^{s,p}(Omega)$ 满足分数阶 Poincaré 不等式，并具有 Rellich–Kondrachov 紧性。]

#proof[把增量 $u(x+h)-u(x)$ 分解为经过半径为 $norm(h)$ 的球的平均，由 Gagliardo 能量得到 $integral abs(u(x+h)-u(x))^p dif x <= C norm(h)^(p s) lr([ u ])^p$。临界嵌入与紧性再由这一平移模估计、零延拓与对角抽取子列得到。]

向量场方面，设 $Omega subset bb(R)^d$ 为开集。$H("div"; Omega)$ 由满足如下条件的对 $(u,g) in L^2(Omega;bb(R)^d) times L^2(Omega)$ 组成：对一切 $phi in C_c^infinity(Omega)$ 有 $integral_Omega lr(chevron.l u, nabla phi chevron.r) dif x = - integral_Omega g phi dif x$；范数 $norm(u)^2+norm(g)^2$ 使之成为 Hilbert 空间。闭子空间 $H_0("div"; Omega)$ 由与一切 $v in W^{1,2}(Omega)$ 满足 $integral_Omega lr(chevron.l u, nabla v chevron.r) dif x + integral_Omega g v dif x = 0$ 的元素组成。在有界 Lipschitz 区域上成立带法向迹的 Sobolev Green 公式。弱散度几乎处处唯一，且当 $d>=1$、$Omega$ 非空有界时 $H_0("div"; Omega)$ 是 $H("div"; Omega)$ 的真子空间。

#theorem[$L^2$ 几何刚性][设 $n>=2$，$U subset bb(R)^n$ 为非空连通有界开 Lipschitz 区域。则存在 $C>0$，使对一切 $v in W^{1,2}(U;bb(R)^n)$ 存在 $R in "SO"(n)$ 满足
$ integral_U norm(nabla v(x) - R)^2 dif x <= C integral_U "dist"(nabla v(x), "SO"(n))^2 dif x $
常数 $C$ 对 $U$ 的平移与正相似变换不变；对有界开凸区域结论同样成立。]

#proof[先对仿射映射验证，再由连通区域上的刚性估计与尺度不变的覆盖论证过渡到一般 $W^{1,2}$ 映射。连通性不可去：两个不交球组成的不连通区域上不存在这样的常数。]

其余方向可概括如下。全空间 $H^1(E)$ 的 Fourier–Plancherel 理论给出 $integral norm(xi)^2 abs(hat(u)(xi))^2 dif xi = norm(nabla u)^2$ 及相应的 Parseval 恒等式；齐次二阶空间 $dot(H)^2(E)$ 在 $n>=5$ 时有临界 Sobolev 嵌入与带权 Rellich 不等式；在格点 $bb(Z)^3$ 上有离散的 Sobolev 与 Gagliardo–Nirenberg 不等式；De Giorgi 周长具有可数次可加性，并存在开稠密的球的可数并，其测度与周长有限而边界的测度无限；Helly–Aubin–Lions 型的 $L^2$ 紧性由紧算子的有限秩投影逼近与对角抽取得到；加权 Hardy 不等式则可由边界的 Hausdorff 含量判据推出。

== 一维 Sobolev 空间的嵌入、不等式与紧性

设 $a < b$。对 $1 <= p <= infinity$ 与 $k in bb(N)$，记 $W^{k,p}(a,b)$ 为 $L^p((a,b))$ 中各阶弱导数 $D^j u$（$0 <= j <= k$）仍属于 $L^p((a,b))$ 的函数所成的空间，其范数为

$ norm(u)_(W^{k,p}) = lr(( sum_(j=0)^k norm(D^j u)_(L^p)^p ))^(1/p) . $

当 $p = 2$ 时记作 $H^k(a,b)$；此时图范数由内积诱导，故它是 Hilbert 空间。记 $W^{1,p}_0(a,b)$ 为紧支光滑函数在 $W^{1,p}(a,b)$ 中的闭包。在一维它恰由两端迹为零的函数组成，其弱导数全体是 $L^p(a,b)$ 中积分为零的闭子空间 $D^{1,p}_0(a,b)$，而求导算子给出 $W^{1,p}_0(a,b)$ 与 $D^{1,p}_0(a,b)$ 之间的拓扑线性同构。零均值的 $L^2$ 函数与零均值的 $H^1$ 函数也分别构成闭子空间；复值与有限维向量值的情形按坐标定义，结论逐坐标成立。

#lemma[连续代表与逐点估计][设 $a < b$。每个 $u in H^1(a,b)$ 有唯一的连续代表，仍记为 $u$，它定义在 $[a,b]$ 上，且对每个 $t in [a,b]$，

$ abs(u(t)) <= sqrt(1 + 1/(b-a)) norm(u)_(H^1) . $

更一般地，$W^{k+1,p}(a,b)$ 的元素有 $C^k([a,b])$ 代表，其 $k$ 阶 Taylor 逼近的余项可写成 $k+1$ 阶弱导数与核 $(x-t)^k / k!$ 的积分。特别地，$H^2(a,b) subset C^1([a,b])$，$H^3(a,b) subset C^2([a,b])$。]
#proof[由绝对连续刻画与基本定理，在任意两点之间对增量使用 Cauchy–Schwarz 不等式，再对中心点取最优即得；高阶情形对各阶导数重复同一论证。]

#theorem[尖锐的 Wirtinger–Poincaré 不等式][设 $a < b$。若 $u in H^1(a,b)$ 且 $u(a) = u(b) = 0$，则

$ integral_a^b u(x)^2 dif x <= ((b-a)/pi)^2 integral_a^b u'(x)^2 dif x . $

若 $u in H^1(a,b)$ 满足 $integral_a^b u(x) dif x = (b-a) c$，则

$ integral_a^b (u(x) - c)^2 dif x <= ((b-a)/pi)^2 integral_a^b u'(x)^2 dif x . $

两式中的常数都不可改进：等号分别由第一 Dirichlet 模态 $sin(pi (x-a)/(b-a))$ 与零均值的余弦模态取得。]
#proof[将 $u$ 奇延拓到 $(2a-b,b)$ 上并应用半区间情形的 Wirtinger 不等式；零均值情形先减去平均值，再用余弦级数逐项比较。]

在 $W^{1,2}(a,b)$ 上分部积分无需光滑性假设：边界项由连续代表的迹给出，而在 $W^{1,2}_0(a,b)$ 上边界项自动消失。由此可得三次恒等式 $3 integral_a^b u^2 u' dif x = u(b)^3 - u(a)^3$ 及其带仿射权的变体。与分片仿射帽函数配对时，弱导数的积分精确地化为内部分点处的迹值；这类恒等式是有限元离散格式的基础。反过来，若 $w, g in L^2(a,b)$ 对一切紧支光滑检验函数满足 $integral_a^b w phi' dif x = - integral_a^b g phi dif x$，则 $w$ 必属于 $H^1(a,b)$ 且 $w' = g$；三阶的对应结论给出 $H^3(a,b)$ 的元素。

由此立得带显式常数的估计 $norm(u)_(L^2) <= (b-a) norm(u')_(L^2)$，而精确常数由算子 $-dif^2/(dif x^2)$ 的第一特征值 $(pi/(b-a))^2$ 给出。沿用同一思路可得区间上的 Gagliardo–Nirenberg 插值不等式，以及全直线上的高阶形式：对 $f in H^m(bb(R))$ 与 $1 <= k < m$，

$ norm(f^((k)))_(L^(2m/k)) <= C norm(f)_(L^infinity)^((m-k)/m) norm(f^((m)))_(L^2)^(k/m) , $

其中 $C$ 有显式表达式。

弱解的正则性也由上述估计给出：若 $u in H^1(a,b)$ 与 $g in L^2(a,b)$ 对一切 $v in H^1_0(a,b)$ 满足 $lr(chevron.l u', v chevron.r) = lr(chevron.l g, v chevron.r)$，则 $u$ 可提升为 $H^2(a,b)$ 中的元素且 $-u'' = g$；在零均值检验空间上，同一结论给出 Neumann 边值问题的正则性。

#proposition[覆盖数与紧性][存在只依赖区间的常数 $C > 0$，使 $H^1(0,1)$ 的单位球在 $L^2(0,1)$ 中的覆盖数满足

$ cal(N)(nu) <= 2^(C/nu) quad (nu > 0) . $

因此 $H^1(0,1)$ 的闭球在 $L^2(0,1)$ 中相对紧；对 $W^{1,2}((0,1); bb(R)^m)$ 的闭球，结论同样成立。]
#proof[把球按导数的 $L^2$ 范数与 Hölder 半范数分层，用二分节点上的分片线性函数构造有限网，再估计各层的个数。]

此外，由正弦模态的范数估计可知，嵌入 $W^{k,2}(0,1) arrow.r.hook L^2(0,1)$ 的第 $i$ 个逼近数有 $i^(-k)$ 量级的下界。

#corollary[负阶范数与测度收敛][设 $1 < q < infinity$。$L^2(a,b)$ 中的弱收敛蕴含负阶空间 $W^(-1,q)(a,b)$ 中的范数收敛；后者又蕴含平坦范数收敛与测度的弱星收敛。反之，平坦范数收敛加上全变差的一致有界蕴含弱星收敛，而弱星收敛蕴含全变差的下半连续。]
#proof[负阶范数对偶于 $W^{1,q'}_0(a,b)$ 的单位球。由 $H^1$ 球在 $L^2$ 中的紧性，原函数列在一致范数下收敛，于是 $L^2$ 中的弱收敛被映为负阶范数收敛。]

#remark[全直线与高维情形][在全直线上，$H^1(bb(R))$ 中的函数在无穷远处趋于零，并满足 $f(x)^2 <= 2 norm(f)_(L^2) norm(f')_(L^2)$。高维的对应结论包括有界 Lipschitz 区域上的临界 Sobolev 嵌入、$W^{1,2}_0(Omega)$ 上的 Hardy 不等式及其改进形式，以及 $n >= 3$ 时 Kelvin 变换在 $L^(2^*)(bb(R)^n)$ 与齐次空间 $D^(1,2)_0(bb(R)^n)$ 上给出的等距对合。]

== 整条直线、区间与周期盒上的 Sobolev 空间

设 $E$ 为有限维实内积空间，$Omega subset E$ 为开集。对 $1 <= p < infinity$，$W^(1,p)(Omega)$ 的元素由一个 $L^p$ 代表与一个弱梯度代表给出，高阶空间由迭代弱导数归纳定义。整条直线上的 $H^1(bb(R)) = W^(1,2)(bb(R))$ 有唯一的连续代表，记作 $tilde(u)$。

#theorem[整直线上的嵌入与 Agmon 不等式][
设 $u in H^1(bb(R))$。则对任意 $a < b$，
$ abs(tilde(u)(b) - tilde(u)(a)) <= sqrt(b - a) norm(u')_(L^2) $，
且对每个 $x in bb(R)$ 有尖锐的 Agmon 不等式
$ tilde(u)(x)^2 <= norm(u)_(L^2) norm(u')_(L^2) $，
于是 $ norm(tilde(u))_(L^infinity) <= frac(1, sqrt(2)) norm(u)_(H^1) $。
此外，当 $x -> plus.minus infinity$ 时 $tilde(u)(x) -> 0$。
]
#proof[基本定理 $tilde(u)(b) - tilde(u)(a) = integral_a^b u'(t) dif t$ 与 Cauchy–Schwarz 不等式给出两处界，$exp(-abs(x))$ 表明常数尖锐；衰减性由 $u, u' in L^2$ 得到。]

分部积分 $chevron.l u', v chevron.r = - chevron.l u, v' chevron.r$ 在 $H^1(bb(R))$ 上成立，$u in H^2(bb(R))$ 时有 $chevron.l u'', u chevron.r = - norm(u')_(L^2)^2$。把 $u mapsto -u''$ 看作 $L^2(bb(R))$ 上定义域为 $H^2(bb(R))$ 的无界算子，它是自伴、闭且非负的；对每个 $c > 0$，$u mapsto -u'' + c u$ 是 $H^2(bb(R))$ 到 $L^2(bb(R))$ 的同构，预解式范数不超过 $c^(-1)$。紧支势的乘法从 $H^1(bb(R))$ 到 $L^2(bb(R))$ 是紧算子。常系数算子 $u mapsto u'' - c u$ 在 $c > 0$ 时是同构，在 $c = 0$ 时不再满射；若有界连续势 $a$ 在正负无穷处趋于 $c > 0$，则 $u mapsto u'' - a u$ 是指标为零的 Fredholm 算子。

$H^1(bb(R))$ 是 Banach 代数：$norm(u v)_(H^1) <= sqrt(2) norm(u)_(H^1) norm(v)_(H^1)$。$W^(1,1)(bb(R))$ 中的函数有界连续，Young–Sobolev 卷积给出连续双线性算子 $W^(1,1)(bb(R)) times L^2(bb(R)) -> H^1(bb(R))$，范数不超过 $norm(K)_(W^(1,1)) norm(f)_(L^2)$。$H^2(bb(R))$ 上的拟线性散度算子 $u mapsto (u^2 u')'$ 光滑。

在有界区间 $(a, b)$ 上，$1 <= p < infinity$ 时值映射 $W^(1,p)(a,b) -> L^p(a,b)$ 是紧算子，遗忘最高阶弱导数的映射 $W^(k+1,p)(a,b) -> W^(k,p)(a,b)$ 亦然，并由此得到 Ehrling 型插值。$W^(2,p)(a,b)$ 的连续代表在 $(a,b)$ 上是 $C^1$ 的，但导数在内部点的跳跃会阻止一个连续函数属于 $W^(2,p)$。$W^(1,1)(a,b)$ 连续地嵌入有界变差函数空间。

#theorem[单端点 Wirtinger 不等式][
设 $a < b$，$u in H^1(a,b)$ 的连续代表满足 $u(a) = 0$。则
$ norm(u)_(L^2(a,b))^2 <= frac(4 (b-a)^2, pi^2) norm(u')_(L^2(a,b))^2 $，
常数是尖锐的，并由四分之一波 $phi(x) = sin(pi (x-a) / (2(b-a)))$ 达到。若去掉端点条件，常值函数使不等式失效。
]
#proof[由无奇点的 Riccati 型分部积分恒等式，选取使边界项消失的权函数即得不等式；等号情形由 $phi(a) = 0$ 与 $phi''$ 与 $phi$ 成比例验证。]

局部空间 $W^(k,p)_"loc"(U)$ 要求函数及其直到 $k$ 阶的弱导数在 $U$ 的每个紧子集上属于 $L^p$。局部绝对连续且导数局部可积的函数，其古典导数就是弱导数；$W^(1,p)_"loc"(bb(R))$ 中的连续函数局部绝对连续并满足基本定理。$W^(1,infinity)_"loc"$ 对乘积、取倒数、商与对数封闭。绝对值函数属于 $W^(1,infinity)_"loc"(bb(R))$ 但不属于 $W^(2,1)_"loc"(bb(R))$。

#theorem[叠加算子的链式法则][
设 $1 <= p < infinity$，$u_1, dots, u_r in W^(1,p)(Omega)$，$g : bb(R)^r -> bb(R)$ 为 $C^1$ 函数且导数一致有界。则 $x mapsto g(u_1(x), dots, u_r(x))$ 属于 $W^(1,p)(Omega)$，其弱梯度由逐点链式法则给出，并有一致的 $L^p$ 范数界。若 $g$ 只是局部 Lipschitz 的，只要 $u_1, dots, u_r$ 本质有界，同样的结论仍然成立。
]
#proof[先用导数有界情形的 Lipschitz 链式法则逼近，再取极限；局部 Lipschitz 情形在本质有界球上截断，并使用几乎处处的可微性。]

周期情形在边长为 $L$ 的 $d$ 维闭盒 $V_(d,L)$ 上展开。沿每个坐标方向平移 $L$ 不变的函数称为空间 $L$-周期的；减去空间平均即得零均值周期函数。$n$ 阶 Hilbert–Schmidt 能量 $H_(n,L)(u) = integral_(V_(d,L)) abs(nabla^n u)_("HS")^2$ 是周期 Sobolev 范数的齐次部分，并满足对数凸性 $H_(r,L)(u)^2 <= H_(r-1,L)(u) H_(r+1,L)(u)$。对零均值周期场有尖锐的 Poincaré–Wirtinger 不等式 $H_0(u) <= (2 pi)^(-2) H_1(u)$，高阶情形同理；在二维与三维中得到 $H^1$ 到 $L^6$ 的 Sobolev 嵌入，以及 Ladyzhenskaya 型、Agmon 型与 Gagliardo–Nirenberg 型插值；结合多指标 Leibniz 展开，后者给出温和的 Moser 型乘积、三次项与对流项估计。频率侧的格点计数与离散 Schur 判别法给出次临界乘积 $H^s times H^s -> H^(2s - d/2)$（$0 < s < d/2$）与超临界乘积 $H^s times H^r -> H^r$（$s > d/2$）。周期化的 Bessel 势核给出 Bessel–Sobolev 嵌入，Bony 仿积分解则给出周期 Kato–Ponce 不等式及其乘性变体。

#theorem[临界嵌入的失效][
在二维周期盒上存在光滑、零均值、无散的速度场族，使得其梯度的 $L^infinity$ 范数相对于二阶能量的平方根可以任意大。因此临界嵌入 $H^1(bb(T)^2) arrow.r.hook L^infinity(bb(T)^2)$ 即使限制在无散场上也不成立。
]
#proof[取有限三角流函数，叠加频率相近的模态；频率分离使 $L^infinity$ 范数增长，而正交性使二阶能量保持受控。]

各向异性环面 $bb(T)^d_L = product_i bb(R) / (L_i bb(Z))$ 上，周期梯度与周期散度由欧氏对应物下降得到。空间 $H("div")(bb(T)^d_L)$ 是 $L^2$ 向量场与 $L^2$ 标量场乘积中的闭子空间，由对光滑周期测试函数成立的弱 Green 恒等式定义；其元素由向量场分量唯一决定。

抛物情形考虑柱体 $Omega times (t_0, t_1)$ 上的能量空间 $V_2$，其范数为 $norm(u)_(L^(2,infinity)) + norm(D u)_(L^2)$。当几乎处处的切片属于 $W^(1,2)_0(Omega)$ 时，空间-时间 Gagliardo–Nirenberg 不等式给出 $norm(u)_(L^(q,r)) <= C_q norm(u)_(L^(2,infinity))^(1-alpha) norm(D u)_(L^(2, alpha r))^alpha$，并由此得到乘性型与加性型的抛物嵌入。

#theorem[抛物水平集估计][
设 $u$ 在柱体上具有有限 $V_2$ 范数，且截断 $u^k = max(u - k, 0)$ 满足 $V_2(u^k)^2 <= C norm(u^k)_(L^(q,r))^(2(1+kappa))$ 型估计。则 $u$ 本质有界，其本性上界由初值界、时间区间长度、$abs(Omega)$ 与常数 $C, kappa$ 的显式表达式控制；右端含两项时有相应的双项版本。
]
#proof[对截断函数应用 Chebyshev–Hölder 估计，得到水平集测度的递推不等式，再由 De Giorgi 迭代取极限。]

逐点 $L^p$-Picone 残差对 $1 < p$ 非负，且仅在 $X = -Y$ 时为零；结合散度分部积分恒等式，得到加权的 $L^2$、$L^p$ 与 $L^1$ 型 Hardy 不等式以及 CKN 不等式。在 $bb(R)^3$ 上，径向子空间由正交群平均逼近，Strauss 径向衰减引理给出它到 $L^p$（$2 < p < 6$）的紧嵌入。平面 KP-II 能量空间由紧支光滑势的三元组 $(partial_x g, partial_(x x) g, partial_y g)$ 的闭线性张成定义，Schwartz 势在其中稠密。超立方体上的张量积混合 $H^2$ 空间满足 Parseval 恒等式，并连续嵌入 $W^(1,infinity)$。

== 直线与全空间上的 Sobolev 理论

设 $1 <= p <= infinity$，记 $W^(1,p)(bb(R))$ 为整条实直线上的 Sobolev 空间：其元素是一个几乎处处定义的函数 $u$ 连同它的弱导数 $u'$，二者都属于 $L^p(bb(R))$。在每个有界区间上，$u$ 有绝对连续的代表元；把这些代表元沿越来越大的区间拼接起来，就得到整个直线上的规范代表元。

#definition[规范连续代表元][对每个 $u in W^(1,p)(bb(R))$，存在唯一的连续函数 $tilde(u) : bb(R) -> bb(R)$，它在每个闭区间 $[a, b]$ 上与 $u$ 的区间代表元逐点相同，因而与 $u$ 几乎处处相等；反之，任何与 $u$ 几乎处处相等的连续函数都与 $tilde(u)$ 逐点相同。]

#theorem[直线上的微积分基本定理][对任意 $a <= b$ 有
$ tilde(u)(b) - tilde(u)(a) = integral_a^b u'(t) dif t . $
若 $p = 1$，则 $tilde(u)(x) -> 0$ 当 $abs(x) -> infinity$，且
$ tilde(u)(x) = integral_(-infinity)^x u'(t) dif t , quad integral_bb(R) u' = 0 , quad abs(tilde(u)(x)) <= 1/2 integral_bb(R) abs(u'(t)) dif t . $]

#proof[在有界区间上对绝对连续代表元使用微积分基本定理，再令区间端点趋于无穷；左尾表示把积分常数确定为 0，而两端衰减说明弱导数的总积分为零。把积分拆成 $(minus infinity, x)$ 与 $(x, infinity)$ 两段并利用 $integral u' = 0$，即得系数 $1/2$。]

系数 $1/2$ 是最佳的：$x |-> exp(-abs(x))$ 在 $x = 0$ 处取等。反之，$x |-> (1 + x^2)^(-1/2)$ 虽光滑、在无穷远处消失且导数可积，却不对应 $W^(1,1)(bb(R))$ 的元素。构造方面，若 $f$ 连续且可积、$g$ 可积，并且对一切 $a <= b$ 有 $f(b) - f(a) = integral_a^b g$，则 $f$ 与 $g$ 确定 $W^(1,1)(bb(R))$ 的一个元素，其规范代表元正是 $f$。

当 $p = 2$ 时，$H^1(bb(R)) = W^(1,2)(bb(R))$ 是 Hilbert 空间，常系数一阶算子在其中有特别简单的结构。

#theorem[一阶常系数算子][映射 $u |-> u' + u$ 与 $u |-> u' - u$ 都是 $H^1(bb(R))$ 到 $L^2(bb(R))$ 的等距同构，即 $norm(u' + u)_(L^2) = norm(u)_(H^1) = norm(u' - u)_(L^2)$。]

#proof[分部积分给出 $lr(chevron.l u', u chevron.r) = 0$，故范数恒等式成立；解相应的一阶线性方程并利用 $H^1$ 中的衰减性，即得满射性。]

同样的分部积分在全直线上成立：若 $u w$ 在两端趋于零且 $u w'$、$u' w$ 可积，则 $integral_bb(R) u w' = - integral_bb(R) u' w$；二阶形式给出 $integral u w'' = - integral u' w' = integral u'' w$。取 $w = u$ 得 $integral u u'' = - integral (u')^2 <= 0$。对负部 $u^-$，若 $u^- u''$ 可积且 $u^- u' -> 0$，则 $integral_bb(R) u^- u'' >= 0$，其中边界衰减条件不可省。乘法也有界：$V in W^(1,infinity)(bb(R))$ 通过逐点乘法作用于 $H^1(bb(R))$，其算子范数不超过 $2 (norm(V)_(L^infinity) + norm(V')_(L^infinity))$。

转到 $bb(R)^N$。对 $v in H^1(bb(R)^N)$ 有嵌入 $H^1(bb(R)^N) arrow.r.hook L^q(bb(R)^N)$，其中 $2 <= q <= infinity$，$N = 2$ 时去掉 $infinity$，$N >= 3$ 时要求 $q <= 2N/(N-2)$。对检验函数成立分部积分 $integral v partial_i phi = - integral partial_i v phi$；取在 $norm(x) <= R$ 上等于 1、在 $norm(x) >= 2R$ 上为零的光滑径向截断，并注意其导数为 $O(1/R)$，即可由局部结果得到全空间的结论。

二阶情形中，弱 Laplace 算子 $Delta u = op("tr")(D^2 u)$ 是 $W^(2,2)$ 到 $L^2$ 的有界算子，并满足 $norm(D^2 u)_(L^2) <= norm(Delta u)_(L^2)$；在 Fourier 变换下它对应乘子 $-4 pi^2 norm(xi)^2$。

#theorem[二阶 Rellich 不等式][设 $E$ 为 $n$ 维实内积空间，$n >= 5$。则每个 $u in W^(2,2)(E)$ 满足
$ integral_E frac(u(x)^2, norm(x)^4) dif x <= frac(16, n^2 (n-4)^2) integral_E (Delta u(x))^2 dif x , $
并且 $W^(2,2)(E) arrow.r.hook L^(2n/(n-4))(E)$。]

#proof[先对光滑紧支函数作带权分部积分，得到带小参数的正则化不等式，再令参数趋于零；嵌入结论由同一估计与一阶嵌入得到。维数限制是尖锐的：$n = 4$ 时存在满足 $phi(0) = 1$ 的光滑紧支函数使左端发散。]

在临界指数一侧，记 $2^* = 2n/(n-2)$，其共轭指数为 $q = 2n/(n+2)$。

#theorem[Riesz 逆算子][设 $n >= 3$。则存在有界线性算子 $(-Delta)^(-1) : L^q(bb(R)^n) -> D_0^(1,2)(bb(R)^n)$，由
$ lr(chevron.l (-Delta)^(-1) f, v chevron.r) = integral_(bb(R)^n) f v dif x $
唯一确定，且 $norm((-Delta)^(-1) f)_(D_0^(1,2)) <= S_(n,2) norm(f)_(L^q)$，其中 $S_(n,2)$ 是最佳 Sobolev 常数。它保持正性：$f >= 0$ 蕴含 $(-Delta)^(-1) f >= 0$，而 $f != 0$ 时后者几乎处处严格为正。]

#proof[临界 Sobolev 不等式给出 $D_0^(1,2) arrow.r.hook L^(2^*)$，与 $L^q$ 对偶即得泛函的连续性，再用 Hilbert 空间中的 Riesz 表示定理。]

更一般的 Riesz 核 $norm(x-y)^(alpha-n)$ 与多项式权 $(1+norm(y))^(-gamma)$ 的卷积在 $alpha < gamma$ 时可积，并满足增长界 $(1+norm(x))^(alpha-gamma)$，临界情形 $gamma = n$ 需再乘以 $1 + log(1+norm(x))$；对自身满足这种加权估计的非负函数，再迭代一次即可消去对数因子。一维的加权 Hardy 不等式
$ integral_0^infinity x^(-r-1) (integral_0^x h(y) dif y)^p dif x <= (p/r)^p integral_0^infinity x^(p-r-1) h(x)^p dif x $
及其迭代形式，与 Hilbert 积分不等式，属于同一类积分估计。

区域方面，开集 $Omega$ 满足线段条件，是指每个边界点附近存在一个非零方向，使闭包沿该方向的小位移仍落在 $Omega$ 内；此时对 $1 <= p < infinity$，全空间光滑紧支函数在 $Omega$ 上的限制在 $W^(1,p)(Omega)$ 中稠密。对有界星形域，Poincaré–Wirtinger 不等式 $norm(u - overline(u))_(L^p(Omega)) <= C norm(nabla u)_(L^p(Omega))$ 对 $W^(1,p)(Omega)$ 成立，常数只依赖区域的几何；它对无界域或不连通的有界域不成立。在单位球面上，零均值函数满足最佳 Poincaré 不等式 $integral norm(nabla_T f)^2 >= (n-1) integral f^2$，等号由线性函数取得。

== 周期 Sobolev 空间与各向异性嵌入

设 $T>0$，$m$ 为非负整数，$C_T$ 为周期 $T$ 的圆周。周期 Sobolev 空间由 Fourier 系数刻画。

#definition[周期 Sobolev 空间][$H^m_T$ 是由实系数族 $(c_n)_(n in bb(Z))$ 构成的 Hilbert 空间，其内积为 $sum_(n in bb(Z)) w_n^2 c_n d_n$，其中 $w_n = sqrt(T sum_(j=0)^m frac(2 pi n, T)^(2 j))$。]

权 $w_n$ 与圆周 Sobolev 空间的标准权互相控制，两侧常数显式且只依赖于 $T$ 与 $m$；于是 $H^m_T$ 与实平方可和序列空间 $ell^2(bb(Z), bb(R))$ 等距同构。逐项求导把 $H^(m+1)_T$ 连续映到 $H^m_T$，$j$ 阶导数把第 $n$ 个系数乘以 $frac(2 pi i n, T)^j$；当 $m_1 <= m_2$ 时有范数不超过 $1$ 的连续嵌入，且 $H^(m_2)_T$ 在 $H^(m_1)_T$ 中稠密。

#theorem[物理空间表示][对 $u, v in H^m_T$，内积等于 $sum_(j=0)^m integral_(C_T) u^((j)) v^((j))$，范数平方等于 $sum_(j=0)^m norm(u^((j)))_(L^2(C_T))^2$；特别地 $H^0_T$ 与 $L^2(C_T)$ 等距同构。]

当 $m >= 1$ 时，$H^m_T$ 的元素有连续代表，其在 $bb(R)$ 上的提升当 $k+1 <= m$ 时是 $C^k$ 的；乘法是连续双线性映射并满足 Leibniz 法则，且可延拓为 $H^1_T times L^2 -> L^2$。空间均值 $u |-> c_0$ 是连续线性泛函，圆周上的平移与反射是等距同构。偶、奇与零均值子空间都是闭的，偶与奇互补；导数限制在这些子空间之间，并给出奇空间 $H^(m+1)_T$ 到零均值偶空间 $H^m_T$ 的拓扑同构，其逆为原函数。三角模态两两正交，并给出无条件收敛的实 Fourier 展开。

转向平面上的各向异性二阶空间。

#definition[各向异性空间][设 $q >= 1$。称 $u in W^((2,1))_q(bb(R)^2)$，若 $u$、$u_(x x)$、$u_y$ 均属于 $L^q(bb(R)^2)$，且 $u_(x x)$ 与 $u_y$ 分别是 $u$ 关于 $x$ 的二阶与关于 $y$ 的一阶弱导数。]

该条件对几乎处处相等、平移、数乘以及 $q >= 1$ 时的加减封闭，并包含导数可积的经典 $C^2$ 函数。关键估计由一维热核给出：把热核与 $(partial_y + partial_(x x))v$ 在矩形上卷积，再关于 $x$ 分部积分以消去 $v_x$，即得 $q > 3/2$ 时的逐点局部估计。

#theorem[各向异性 Morrey 嵌入][若 $q > 3/2$，则存在只依赖于 $q$ 的常数 $C>0$，使每个 $u in W^((2,1))_q(bb(R)^2)$ 有连续代表 $u^*$，属于 $C_0(bb(R)^2) inter L^infinity(bb(R)^2)$，并满足 $abs(u^*(z_0)) <= C (norm(u)_(L^q(B_2(z_0))) + norm(u_(x x))_(L^q(B_2(z_0))) + norm(u_y)_(L^q(B_2(z_0))))$。]

#proof[先对三元组作光滑化，把分布情形化归为 $C^2$ 函数并应用热核估计；所得界与光滑化参数无关，由此得到连续代表与一致的 $L^infinity$ 控制，卷积的平移不变性给出无穷远处的衰减。]

两个代表之差有全局 $L^infinity$ 估计，故该空间中的收敛蕴含代表的一致收敛以及在无穷远处的一致衰减。

再设 $E$ 为有限维实内积空间。对 $u in W^(1,infinity)(E)$，其精确代表 $u^*$ 全局 Lipschitz、几乎处处等于 $u$，并且几乎处处 Fréchet 可微，导数与弱梯度一致；若 $u$ 与弱梯度还可积，则 $u in W^(1,p)(E)$ 对一切 $1 <= p <= infinity$ 成立。沿方向 $xi$ 有单侧增量界 $u^*(x+t xi) - u^*(x) <= t op("ess sup")_y (chevron.l nabla u(y), xi chevron.r)_+$ 及其 $L^p$ 形式，由此得到 $0 < s < 1$ 时方向 $W^(s,1)$ 能量有限，以及 $s -> 1^-$ 时的方向 Bourgain–Brezis–Mironescu 收敛。Schwarz 对称化 $u^ast$ 径向对称、径向非增，Lipschitz 常数不超过 $u^*$ 的，$L^p$ 半范数不超过 $u$ 的，并在 $u >= 0$ 时与之相等；Brock–Solynin 定理保证 $u in L^1$ 时 $nabla u^ast in L^1$。保体积仿射映射 $x |-> phi x + b$ 保持 $W^(1,p)$、连续代表与径向轮廓，链式法则给出弱梯度为 $phi$ 的伴随作用于 $nabla u(phi x + b)$。

给定有界星体 $K$ 与 $0 < s < 1$，各向异性 $s$-Hölder 半范数定义为 $[f]_(s,K) = sup_(x != y) frac(abs(f(x)-f(y)), gamma_K(x-y)^s)$，其中 $gamma_K$ 是 $K$ 的度规函数；单侧版本只取正增量。

#theorem[各向异性 Pólya–Szegő 不等式][设 $K$ 为有界星体，$0 < s < 1$。对非负的 $u in W^(1,1)(E) inter W^(1,infinity)(E)$，同时作函数的 Schwarz 对称化与星体的对称化后，单侧及对称的各向异性 Hölder 半范数均不增；对 $1 < p < infinity$，相应的各向异性分数 Gagliardo 能量亦不增。]

#proof[对水平集应用各向异性 hinge 型 Riesz 重排不等式，再按 $L^p$ 层逐层积分；端点情形由沿方向的单侧增量界与 Bourgain–Brezis–Mironescu 型极限得到。当 $K$ 与保体积线性变换对齐时，相应仿射拉回取等号。]

对称化是幂等的；帐篷函数给出非平凡的 $W^(1,1) inter W^(1,infinity)$ 例子，其对称化回到自身，平移后的帐篷则给出非径向的例子。

最后设 $Omega subset bb(R)^N$ 为开集。开轴对齐盒 $Q(c,r) = product_i (c_i - r_i, c_i + r_i)$ 是凸的有界开集，测度为 $2^N product_i r_i$。给定指数向量 $bold(p)$ 且 $p_i >= 1$，空间 $W^(1,bold(p))(Omega)$ 由 $u in W^(1,1)(Omega)$ 且每个坐标弱导数 $partial_i u in L^(p_i)(Omega)$ 构成，加上零边值条件即得 $W^(1,bold(p))_0(Omega)$；二者是 $W^(1,1)(Omega)$ 的子模，与有界 $C^1$ 截断函数相乘保持其成员资格。

对 $N >= 2$ 的开立方体 $Q$，成立与尺度无关的相对等周不等式 $min(abs(A inter Q), abs(Q without A))^(1-1/N) <= C_"iso"(N) P(A, Q)$，其中 $P(A, Q)$ 为相对周长。由此得到 DiBenedetto 的加权 Poincaré 不等式：若 $Z$ 是 $u in W^(1,q)(Q)$ 的零点集，$1 <= q < infinity$，则 $abs(Z)^(1-1/N) norm(u)_(L^q(Q)) <= gamma(N) norm(nabla u)_(L^q(Q))$，常数只依赖于 $N$。零集为零测度时常函数给出反例，说明商形式必须附加非退化条件。迭代坐标极大算子由一维中心 Hardy–Littlewood 极大算子逐坐标复合而成，满足 $1 < p < infinity$ 的显式强型界；据此得到 Jessen–Marcinkiewicz–Zygmund 强微分定理：$L^p(bb(R)^N)$ 中函数几乎处处是强 Lebesgue 点，沿任意收缩开盒的平均趋于函数值。

#theorem[临界 Troisi 嵌入][设 $N >= 2$，$1 < p_i < infinity$，$sum_i p_i^(-1) = 1$，$E subset bb(R)^N$ 为任意有界开集。则对每个 $1 <= q < infinity$ 与 $u in W^(1,bold(p))_0(E)$，有 $u in L^q(E)$，且 $norm(u)_(L^q(E))$ 由各坐标弱导数的 $L^(p_i)(E)$ 范数控制，常数显式，只依赖于 $N$、指数与 $q$，不要求 $E$ 的边界正则性。]

#proof[反复应用多线性 Loomis–Whitney 不等式与各向异性嵌入，按指数序列 $R_k = 1 + k frac(N, N-1)$ 迭代提升可积性；临界条件保证每一步指数严格增长。]

该结果是最优的：在 $N=2$、$bold(p)=(2,2)$ 时，任何非空有界开集上都不存在与 $q$ 无关的嵌入常数；更强地，存在单个 $u_infinity in W^(1,(2,2))_0(E)$，其导数范数有限而 $norm(u_infinity)_(L^q(E)) -> infinity$。

== 圆上的 Sobolev 空间、周期 Hilbert 变换与离散格点算子

先交代离散一侧。设 $d$ 为正整数，以 $e_1, dots, e_d$ 记 $bb(Z)^d$ 的标准基。称格点 $x, y in bb(Z)^d$ 相邻，若 $sum_(i=1)^d abs(x_i - y_i) = 1$；这等价于存在 $i$ 使 $y = x + e_i$ 或 $y = x - e_i$。对格点上的函数 $u$ 与坐标 $i$，前向差分与后向差分分别为 $D_i^+ u(x) = u(x + e_i) - u(x)$ 与 $D_i^- u(x) = u(x) - u(x - e_i)$，而未归一化的离散 Laplace 算子
$ Delta u(x) = sum_(i=1)^d (u(x + e_i) + u(x - e_i)) - 2 d u(x) $
等于 $sum_(i=1)^d (D_i^+ u(x) - D_i^- u(x))$。

#definition[离散盒及其边界][设 $N$ 为自然数。盒的顶点集为 $B_N = lr(\{0, dots, N\}^d)$，内部为 $B_N^o = lr(\{1, dots, N - 1\}^d)$，边界顶点集为 $partial B_N = B_N without B_N^o$。边界上第 $i$ 个坐标等于 $0$ 或等于 $N$ 的顶点分别构成盒的两个面；两端点均落在 $partial B_N$ 的相邻格点对称为切向边，自 $partial B_N$ 指向 $B_N^o$ 的相邻格点对称为向内法向边。]

在有限集 $S$ 上，函数 $f$ 的离散 $L^p$ 范数定义为 $norm(f)_(L^p(S)) = (sum_(x in S) norm(f(x))^p)^(1/p)$（$p > 0$），$p = infinity$ 时取上确界。当 $p >= 1$ 时它满足 Minkowski 不等式，并与计数测度下的 $L^p$ 范数一致。

以下设 $T > 0$，$s in bb(R)$。周期为 $T$ 的圆 Sobolev 空间 $H^s$ 由 Fourier 系数 $a_n$ 构成，范数由 $norm(a)_(H^s)^2 = sum_(n in bb(Z)) (1 + abs(n))^(2 s) abs(a_n)^2$ 给出。实值情形取 $T = 2 pi$：系数满足共轭对称条件 $a_(-n) = overline(a_n)$ 的元素构成实 Sobolev 空间 $H^s(bb(R))$，它是 $H^s(bb(C))$ 的闭实子空间，而 $H^0(bb(R))$ 与圆上的实 $L^2$ 等距同构。

#proposition[实值圆 Sobolev 空间的基本性质][设 $r <= t <= s$。包含映射 $H^s(bb(R)) arrow.r.hook H^t(bb(R))$ 连续，当 $t < s$ 时它是紧算子（Rellich 定理）；对任意 $epsilon > 0$ 存在 $C >= 0$ 使 $norm(u)_(H^t) <= epsilon norm(u)_(H^s) + C norm(u)_(H^r)$（Ehrling 不等式）。当 $s > frac(1, 2)$ 时，$H^s(bb(R))$ 可连续嵌入圆上的连续实值函数空间，并在逐点乘法下成为 Banach 代数，且成立 Leibniz 法则 $(u v)' = u' v + u v'$。]
#proof[范数比较来自权重关于 $s$ 的单调性，紧性由一致有界的系数族的对角线抽取得到，乘法则归结为 Fourier 系数的离散卷积估计。]

微分算子把第 $n$ 个系数乘以 $i n$，给出连续映射 $H^t -> H^s$（$s + 1 <= t$），并关于包含映射是斜自伴的；反射与平移是等距同构，而平移后的包含映射在算子范数下是 $C^1$ 的，其导数 Lipschitz 连续，并带有二阶 Taylor 余项估计。符号满足共轭对称与权重增长条件的 Fourier 乘子给出 $H^t -> H^s$ 的连续算子。经典的 $C^1$ 周期函数若其导数属于 $H^s$（$s >= 0$），则可提升为 $H^(s+1)$ 的元素；连续函数或 Lipschitz 函数与 $H^theta$ 元素的乘积仍留在 $H^theta$ 中（$0 < theta < 1$）。

#lemma[余切核的恒等式与界][设 $n >= 1$ 且 $sin(frac(y, 2)) != 0$，则
$ sin(n y) cot(frac(y, 2)) = 1 + 2 sum_(k=1)^(n-1) cos(k y) + cos(n y) $。
对 $0 < abs(y) <= pi$ 有 Jordan 界 $abs(cot(frac(y, 2))) <= frac(pi, abs(y))$，因而对一切整数 $n$ 有 $abs(frac(e^(-i n y) - 1, tan(frac(y, 2)))) <= pi abs(n)$，并且
$ frac(1, 2 pi) integral_(-pi)^pi frac(e^(-i n y) - 1, tan(frac(y, 2))) dif y = -i op("sgn")(n) $。]
#proof[第一式是 $sin(n y) cot(frac(y, 2))$ 的三角展开；Jordan 界来自正弦在原点附近的估计，由此该核在 $[-pi, pi]$ 上可积，积分值由展开逐项算出。]

#theorem[周期 Hilbert 变换与分数阶 Laplace 算子][设 $T > 0$，$s in bb(R)$。令 $cal(H) = -i P_(n > 0) + i P_(n < 0)$，其中 $P_(n > 0)$、$P_(n < 0)$ 为正、负频率投影。则 $cal(H)$ 是 $H^s$ 上的压缩算子，$cal(H)^2 a = -a + a_0$，并且 $chevron.l cal(H) a, b chevron.r_(H^s) = - chevron.l a, cal(H) b chevron.r_(H^s)$。对 $0 < alpha$ 与 $s + alpha <= t$，周期分数阶 Laplace 算子 $Lambda_T^alpha : H^t -> H^s$ 把第 $n$ 个系数乘以 $frac(2 pi abs(n), T)^alpha$，满足 $norm(Lambda_T^alpha a)_(H^s) <= frac(2 pi, T)^alpha norm(a)_(H^t)$ 与 $Lambda_T^alpha Lambda_T^beta = Lambda_T^(alpha + beta)$；$alpha = 1$ 时它是 Hilbert 变换的导数，$alpha = 2$ 时它是二阶导数的相反数。若 $s > frac(1, 2)$ 且 $s + 1 <= t$，则 $(cal(H) u)' u'$ 分解为纯正频率部分与纯负频率部分之和，其零模恒为零。]
#proof[两个算子都是 Fourier 乘子，范数估计与半群律由系数逐项比较得到；二次型恒等式由正负频率的分离得到。]

当 $s > frac(1, 2)$ 时，连续代表在区间上满足 $integral_(-pi)^pi abs(u(x))^2 dif x = 2 pi sum_(n in bb(Z)) abs(u_n)^2$；若 $u$ 为奇函数，则正负频率配对成收敛的正弦级数，并有 $integral_(-pi)^pi abs(u(x))^2 dif x = 4 pi sum_(n >= 1) abs(u_n)^2$。

#theorem[余切主值表示][设 $s > frac(3, 2)$，$u in H^s$ 周期为 $2 pi$。则对每个 $x$，
$ frac(1, 2 pi) integral_(-pi)^pi frac(u(x - y) - u(x), tan(frac(y, 2))) dif y = (cal(H) u)(x) $，
等价地 $frac(1, 2 pi) integral_0^pi frac(u(x - y) - u(x + y), tan(frac(y, 2))) dif y = (cal(H) u)(x)$，并且挖去 $(-epsilon, epsilon)$ 的对称截断积分在 $epsilon -> 0^+$ 时逐点收敛到 $(cal(H) u)(x)$。]
#proof[在单个 Fourier 模上，积分由余切核的积分值给出乘子 $-i op("sgn")(n)$，与谱定义一致；一般情形由线性性与空间中的逼近得到。]

称 $a$ 为实型、奇型或偶型的，若其系数分别满足 $a_(-n) = overline(a_n)$、$a_(-n) = -a_n$ 或 $a_(-n) = a_n$。当 $s > frac(1, 2)$ 时，这些条件在连续代表上分别对应于虚部恒为零、关于 $x mapsto -x$ 为奇函数或偶函数，奇型元素由正弦级数 $sum_(n >= 0) 2 i a_n sin(n x)$ 表示。在三角模上，$cal(H) cos(n x) = sin(n x)$，$cal(H) sin(n x) = -cos(n x)$（$n > 0$），而 $Lambda_(2 pi)^alpha$ 把 $sin(n x)$ 与 $cos(n x)$ 分别映为 $n^alpha sin(n x)$ 与 $n^alpha cos(n x)$。主值表示的奇异核不可绝对可积：周期奇方波在 $x = 0$ 处的对称截断积分等于 $frac(2, pi) log(sin(frac(epsilon, 2)))$，当 $epsilon -> 0^+$ 时趋于 $-infinity$。

#theorem[Nemytskii 复合算子的正则性][设 $s > frac(1, 2)$，$g : bb(R) -> bb(R)$。若 $s >= 2$ 且 $g in C^(ceil(s) + 1)(bb(R), bb(R))$，则复合算子 $N_g : u mapsto g(u)$ 在 $H^s(bb(R))$ 上处处 Fréchet 可微，其导数为乘法算子 $v mapsto g'(u) v$，并成立链式法则 $(g(u))' = g'(u) u'$；若 $g in C^(ceil(s) + n)$，则 $N_g$ 是 $C^n$ 映射，特别地 $g$ 光滑时 $N_g$ 光滑。此外，$N_g$ 在闭球上有界且局部 Lipschitz 连续。]
#proof[逐点恒等式先在光滑函数上由 Leibniz 法则与链式法则得到，再借闭球上一致的范数估计过渡到一般元素；一阶导数的表达式由 Bochner 积分形式的微积分基本定理给出，高阶可微性由此归纳。]

== 复值 Sobolev 空间与 Bessel 位势范数

设 $E$ 为有限维实内积空间，$F$ 为复赋范空间，$d = op("dim")_bb(R) E$。对 $q >= 1$ 与 $beta in bb(R)$，记 $cal(R)_(q,beta)(f)$ 为所有这样的 $g in L^q(E; F)$：存在缓增分布 $u$，$f$ 是 $u$ 的一个代表，且 $J^beta u = g$。

#definition[Bessel 位势范数][$f$ 的 $beta$ 阶、$q$ 次 Bessel 位势范数定义为
$ norm_(H^(beta,q))(f) = op("inf")_(g in cal(R)_(q,beta)(f)) norm(g)_(L^q) . $
若 $Omega subset E$ 可测，则 $f$ 在 $Omega$ 上的相应半范数定义为 $norm_(H^(beta,q)_Omega)(f) = op("inf") norm_(H^(beta,q))(U)$，其中 $U$ 遍历所有在 $Omega$ 上与 $f$ 几乎处处相等的函数。]

当 $q < 1$ 时该范数恒为 $+infinity$；$beta = 0$ 时它退化为 $L^q$ 范数。它只依赖几乎处处等价类，关于复数乘正齐次，并在 $q >= 1$ 时满足三角不等式。区域半范数关于 $Omega$ 的包含单调，在 $Omega = E$ 时与整体范数一致，并由任一延拓的整体范数控制。若 $s > 0$ 且 $d(1 - 1/sigma) < s$，则 Bessel 核 $G_s$ 属于 $L^sigma(E)$，且对 $g in L^q(E; bb(C))$ 有 $J^(-s) g = G_s ast g$；这给出有限 Bessel 位势范数的核表示。

#theorem[Plancherel 等式与虚 Bessel 位势][若 $f$ 可积，则对任意 $beta in bb(R)$，
$ norm_(H^(beta,2))(f) = norm((1 + norm(xi)^2)^(beta/2) cal(F) f(xi))_(L^2_xi) . $
右端关于 $beta$ 单调且对数凸。又对 $sigma in bb(R)$，符号 $m_sigma(xi) = (1 + xi^2)^(-i sigma / 2)$ 处处模为 $1$，$J^(-i sigma)$ 是 $L^2(bb(R))$ 上的等距算子；对 $1 < q < infinity$ 存在只依赖 $q$ 的常数 $C_q$，使
$ norm(J^(-i sigma) f)_(L^q) <= C_q (1 + abs(sigma)) norm(f)_(L^q) . $]

#proof[前两条由 Fourier 变换的 Plancherel 定理与 Hölder 不等式直接得到；后一条对 $m_sigma$ 的各阶导数作一致估计，再应用 Mihlin–Hörmander 乘子定理。]

#theorem[Triebel–Rellich 紧嵌入][设 $Omega subset E$ 为有界可测集，$1 <= p, r < infinity$，$s > 0$ 且 $d(1/p - 1/r) < s$。若 $L^r(Omega; bb(C))$ 中的序列在 $H^(s,p)_Omega$ 半范数下一致有界，则它有在 $L^r(Omega; bb(C))$ 中收敛的子列；实值情形由复化得到。]

#proof[由核表示把各元素写成 $G_s ast g$，其中 $norm(g)_(L^p)$ 一致有界；Bessel 核的显式 $L^sigma$ 估计与平移在 $L^r$ 中的强连续性给出列紧性。]

#definition[复值 Sobolev 空间][设 $Omega subset E$ 为开集，$mu$ 为 $E$ 上的加性 Haar 测度。$W^(1,2)(Omega, mu; bb(C))$ 定义为实空间 $W^(1,2)(Omega, mu)$ 的 $L^2$-Hilbert 复化，其元素由实部与虚部唯一确定。在一维情形，对每个 $k$ 同样定义复 Hilbert 空间 $H^k(Omega; bb(C))$，并以 $H_0^1(a, b; bb(C))$、$H_0^2(a, b; bb(C))$ 记相应的零边值子空间。]

其范数平方分解为函数值与实部、虚部弱梯度的 $L^2$ 范数平方之和，值嵌入 $W^(1,2)(Omega, mu; bb(C)) arrow.r.hook L^2(Omega, mu; bb(C))$ 是单射；$W_0^(1,2)$ 是闭子空间并在 $L^2$ 中稠密，混合边界子空间 $H_(Gamma_0)^1$ 由光滑核函数张成后取闭包而得，并包含 $W_0^(1,2)$。弱梯度具有局部性：函数几乎处处为零处，其实部与虚部的弱梯度也几乎处处为零。局部零迹空间 $W_(0,"loc")^(1,p)(Omega)$ 要求在每个有界开子集上由零边值元代表，在有界开集上它与整体零迹空间一致，并对光滑微分同胚与线性等距的拉回稳定。

#theorem[复链式法则][设 $1 <= p < infinity$，$F : bb(C) -> bb(C)$ 全局 $C^1$ 且 Lipschitz，$F(0) = 0$。若 $u_1, u_2 in W^(1,p)(Omega, mu)$，则 $F(u_1 + i u_2)$ 的实部与虚部仍属于 $W^(1,p)$，其梯度由 $D F$ 沿 $1$ 与 $i$ 方向取实部后与 $nabla u_1$、$nabla u_2$ 线性组合给出。特别地，$W^(1,2)(Omega, mu; bb(C))$ 上把 $u$ 送到 $F compose u$ 的复合算子范数连续。]

#proof[以光滑函数逼近 $u_1, u_2$，对导数项应用推广的控制收敛定理，即得强 $L^2$ 收敛与梯度公式。]

取闭单位圆盘上的径向截断 $P(z) = (1 and abs(z)) op("sgn")(z)$。光滑 $U(1)$-等变逼近 $F_n(z) = z (1 + abs(z)^(2(n+1)))^(-1/(2(n+1)))$ 使 $F_n compose u$ 在 $W^(1,2)$ 中强收敛于 $P compose u$，故 $P$ 诱导 $W^(1,2)(Omega, mu; bb(C))$ 上的截断算子；它保持 $W_0^(1,2)$ 与混合边界子空间，并对任意实增生算子族满足截断不等式。在有界 Lipschitz 区域上，边界迹与复合交换，即 $op("tr")(F compose u) = F(op("tr") u)$ 与 $op("tr")(P compose u) = P(op("tr") u)$ 几乎处处成立。

#theorem[一维区间上的 Dirichlet 理论][设 $a < b$。每个 $u in W^(1,2)(a, b; bb(C))$ 在 $[a, b]$ 上有连续代表，其端点迹为零当且仅当 $u in W_0^(1,2)(a, b; bb(C))$；此时
$ norm(u)_(L^2) <= (b - a) norm(u')_(L^2) . $
此外，值嵌入 $W^(1,2)(a, b; bb(C)) arrow.r.hook L^2(a, b; bb(C))$ 是紧算子；对每个 $f in L^2(a, b; bb(C))$，存在 $u in H^2(a, b; bb(C)) inter H_0^1(a, b; bb(C))$ 使 $-u'' = f$。]

#proof[连续代表与端点迹由绝对连续表示和基本定理得到，Poincaré 不等式由 $u(t) = integral_a^t u'$ 推出；紧性利用有界区间上平移的强连续性；满射性先取变分恒等式的解，再用变分正则性桥把它提升到 $H^2$。]

高阶理论沿同一路线展开：$H^k(Omega; bb(C))$ 的范数平方分解为各阶弱导数的 $L^2$ 范数平方之和，在 $H_0^2(a, b; bb(C))$ 中有 $norm(w')_(L^2) <= (b - a) norm(w'')_(L^2)$ 与 $norm(w) <= sqrt(1 + (b - a)^2 + (b - a)^4) norm(w'')$，并成立分部积分 $lr(chevron.l w'', v chevron.r) = -lr(chevron.l w', v' chevron.r)$。铰支空间 $H^2(a, b; bb(C)) inter H_0^1(a, b; bb(C))$ 与固支空间 $H^4(a, b; bb(C)) inter H_0^2(a, b; bb(C))$ 都是闭的复 Hilbert 空间，后者在 $H_0^2$ 中稠密。实值方面，$w in W_0^(2,2)(a, b)$ 当且仅当 $w$ 与 $w'$ 的端点迹同时为零，且对每个 $f in L^2(a, b; bb(R))$ 存在 $w in W^(4,2)(a, b)$，其二阶投影属于 $W_0^(2,2)$ 且 $w'''' = f$。

== 凸域上的 Poincaré 不等式、Dirichlet 曲率空间与格点离散 Sobolev 理论

设 $E$ 为赋范空间，$mu$ 为其上的 Haar 测度，$V : E -> bb(R)$ 为势函数。

#definition[束缚势与加权 Sobolev 空间][称 $V$ 关于 $mu$ 是束缚的，若它强可测、几乎处处满足 $V >= a_0 > 0$，且 $integral_E V dif mu = infinity$。加权 Sobolev 空间 $H_V(E)$ 是 $W^(1,2)(E)$ 中使 $x mapsto V(x) u(x)^2$ 关于 $mu$ 可积的函数所成的子空间，其内积为
$ lr(chevron.l u, v chevron.r) = integral_E lr(chevron.l nabla u, nabla v chevron.r) dif mu + integral_E V u v dif mu. $]

空间 $H_V(E)$ 关于此内积完备，并连续嵌入 $W^(1,2)(E)$ 与 $L^2(E)$，光滑紧支测试函数都属于其中。若 $E$ 是 proper 空间，则连续、下有正界且沿余紧集趋于 $+infinity$ 的势都是束缚的，典型例子是 $V(x) = norm(x)^2 + a_0$。加权条件并非平凡：在 $bb(R)$ 上 $u(x) = exp(-x^2 slash 2)$ 属于 $W^(1,2)(bb(R))$，但对 $V(x) = exp(x^2) + 1$ 不属于 $H_V(bb(R))$。

下面转向凸域。设 $Omega subset bb(R)^d$ 为非空有界开凸集。

#theorem[Payne–Weinberger 不等式][若对所有 $x, y in Omega$ 有 $norm(x - y) <= D$，则对任意 $u in W^(1,2)(Omega)$，
$ integral_Omega (u(x) - bar(u))^2 dif x <= (D slash pi)^2 integral_Omega norm(nabla u(x))^2 dif x, quad bar(u) = frac(1, abs(Omega)) integral_Omega u dif x. $]

#proof[核心是一维情形：若 $w$ 是 $(a,b)$ 上正且有限的对数凹权，$g in C^1([a,b])$ 满足 $integral_a^b g w dif t = 0$，则 $integral_a^b g^2 w dif t <= ((b-a) slash pi)^2 integral_a^b (g'(t))^2 w dif t$。在凸域上，先用单位法向量落在某个坐标平面内的超平面把区域二分，使两半的投影面积相等且 $u - bar(u)$ 在每一半上积分为零；循环对所有坐标对作这样的分割，得到有限多个开凸胞腔，在每个胞腔上沿最宽方向应用一维不等式再求和。最后由内凸穷竭与稠密性过渡到 $W^(1,2)(Omega)$。]

一维不等式先对 $C^2$ 对数凹权 $w = exp compose phi$（$phi'' <= 0$）证明，再过渡到在 $(a,b)$ 上正且有限的一般对数凹权；高维情形的常数 $(D slash pi)^2$ 是最优的。

另一类结构来自区间上的曲率型 Sobolev 正则性。

#definition[齐次 Dirichlet 曲率空间][设 $a < b$。$W([a,b])$ 由 $[a,b]$ 上满足 $f(a) = f(b) = 0$ 的函数组成，其零延拓 $tilde(f)$ 满足：$tilde(f)$ 与它的一阶相对导数在 $[a,b]$ 上绝对连续，且二阶相对导数属于 $L^2([a,b])$。内积取
$ lr(chevron.l f, g chevron.r) = integral_a^b f''(t) g''(t) dif t. $]

相对导数在 $[a,b]$ 上满足微积分基本定理，并与通常导数几乎处处一致，故上述二阶导的写法不依赖于端点处的导数约定；$C^2$ 函数都满足这一正则性条件。

Green 二阶导核由 $K_(a,b)(y,z) = (a-y)(b-z) slash (b-a)$（当 $y <= z$）给出，并按对称性延拓；它在 $[a,b]^2$ 上连续、非正，且满足 $abs(K_(a,b)(y,z)) <= b - a$。

#theorem[Green 表示与二阶导等距][对任意 $f in W([a,b])$ 与 $y in [a,b]$，
$ f(y) = integral_a^b K_(a,b)(y,z) f''(z) dif z. $
映射 $f mapsto f''$ 是线性等距 $W([a,b]) arrow.l.r.double L^2([a,b])$，其逆把 $h in L^2([a,b])$ 送到 $y arrow.r.bar integral_a^b K_(a,b)(y,z) h(z) dif z$。因此 $W([a,b])$ 是再生核 Hilbert 空间，其再生核 $G_(a,b)(y,t)$ 是分片三次函数，对角线上 $G_(a,b)(y,y) = (y-a)^2 (b-y)^2 slash (3(b-a))$，并且逐点有 $abs(f(y)) <= (b-a)^(3 slash 2) norm(f)$。]

若 $w in L^1([a,b])$，则加权积分泛函 $I_w(f) = integral_a^b w(y) f(y) dif y$ 连续，其 Riesz 表示元由 $H_w(z) = integral_a^b K_(a,b)(y,z) w(y) dif y$ 经 Green 解算子给出；$H_w$ 在 $[a,b]$ 上连续且属于 $L^2([a,b])$。

最后考虑格点 $bb(Z)^N$。对 $1 <= p$，齐次离散 Sobolev 空间 $D^(1,p)(bb(Z)^N)$ 是有限支撑函数的前向差分在 $ell^p$ 中张成的闭子空间，其范数为 $norm(u) = lr((frac(1,2) sum_x sum_(y in N(x)) abs(u(y) - u(x))^p)^(1 slash p))$，其中 $N(x)$ 是 $x$ 的最近邻点集；当 $p > 1$ 时它自反。

#definition[离散 Schwarz 重排][取螺旋枚举 $sigma : bb(N) arrow.l.r.double bb(Z)$，其取值依次为 $0, 1, -1, 2, -2, dots$。称非负函数 $u$ 可重排，若对每个 $t > 0$ 超水平集 $lr(\{ x | u(x) > t \})$ 有限。对每个坐标 $i$，把 $u$ 限制在第 $i$ 条纤维上按螺旋秩作一维重排而保持其余坐标不变，再依次对 $i = 0, dots, N-1$ 复合，得到 $u^*$。]

重排保持每个正阈值超水平集的基数，因而对满足 $Phi(0) = 0$ 的 $Phi$ 有 $sum_x Phi(u^*(x)) = sum_x Phi(u(x))$；特别地它保持 $ell^q$ 范数与上确界，并与正部截断可交换。重排的不动点恰是沿每条坐标纤维按螺旋秩单调不增的函数；这类函数有盒型逐点衰减界，并在 $alpha > p > 0$ 时紧嵌入 $ell^alpha(bb(Z)^N)$。

#theorem[离散 Sobolev 嵌入与 Pólya–Szegő 不等式][设 $1 <= p < N$，$p^* = N p slash (N - p)$。则对有限支撑函数 $phi$，
$ norm(phi)_(ell^(p^*)) <= frac(p (N - 1), N - p) (2 N)^(-1 slash p) norm(nabla phi)_(ell^p), $
且 $D^(1,p)(bb(Z)^N)$ 连续嵌入 $ell^(p^*)(bb(Z)^N)$，进而嵌入 $ell^q(bb(Z)^N)$（$q >= p^*$）。若 $F$ 在 $[0, infinity)$ 上凸且单调、$F(0) = 0$，则对非负有限支撑函数 $u$，
$ sum_x sum_(y in N(x)) F(abs(u^*(y) - u^*(x))) <= sum_x sum_(y in N(x)) F(abs(u(y) - u(x))). $]

临界情形的最优常数 $S_p = inf norm(u)^p slash norm(u)_(ell^(p^*))^p$ 严格为正，并满足 $S_p norm(u)_(ell^(p^*))^p <= norm(u)^p$。Pólya–Szegő 不等式来自离散 Riesz 重排不等式，其核由 $(s,t) mapsto -F(abs(s-t))$ 的超模性给出。例如 $N = 1$、$F(s) = s^2$、$u = 1_(lr(\{0, 2\}))$ 时，$u^* = 1_(lr(\{0, 1\}))$，相邻点对上的能量和由 8 降为 4。

== 一阶 Sobolev 空间的对偶、偶实 Bessel 位势空间与微分形式

设 $E$ 为有限维实内积空间，$Omega subset.eq E$ 为开集，$mu$ 为 $E$ 上的 Haar 测度。对 $1 <= p < infinity$，以 $W^(1,p)(Omega, mu)$ 记 $L^p(Omega, mu)$ 中具有 $L^p$ 弱梯度的函数所成的空间，以 $W_0^(1,p)(Omega, mu)$ 记其中由 $C_c^infinity(Omega)$ 生成的闭子空间。把函数与其弱梯度并成一个取值于 $bb(R) times E$ 的 $1$-jet，得到线性等距嵌入 $J_p : W^(1,p)(Omega, mu) arrow.r.hook L^p(Omega, mu; bb(R) times E)$，其中 $bb(R) times E$ 取欧氏范数；限制在 $W_0^(1,p)$ 上的弱梯度投影是连续线性的。

#definition[散度型配对][
设 $q$ 为 $p$ 的共轭指数，$f_0 in L^q(Omega, mu)$，$F in L^q(Omega, mu; E)$。定义
$ cal(P)_(p,q)(f_0, F)(v) = integral_Omega f_0 v dif mu - integral_Omega lr(chevron.l F, nabla v chevron.r) dif mu $。
它把 $(f_0, F)$ 映为 $W_0^(1,p)(Omega, mu)$ 上的连续线性泛函，并满足
$ norm(cal(P)_(p,q)(f_0, F)) <= norm((f_0, F))_(L^q(Omega, mu; bb(R) times E)) $。
]

#theorem[一致凸性、自反性与可分性][
当 $1 < p < infinity$ 时，$W^(1,p)(Omega, mu)$ 与齐次梯度空间 $D_0^(1,p)(Omega, nu)$ 一致凸，因而自反；范数有界集弱紧，范数有界序列有弱收敛子列。当 $1 <= p < infinity$ 时两者均可分。
]
#proof[这些空间等距嵌入一致凸的 Bochner–Lebesgue 空间，或成为其闭子空间，故继承一致凸性；Milman–Pettis 定理给出自反性，可分性则由可分的 $L^p$ 空间得到。]

#theorem[散度表示定理][
设 $1 < p < infinity$，$Omega$ 为任意开集。则每个 $T in (W_0^(1,p)(Omega, mu))^*$ 都可写成 $T = cal(P)_(p,q)(f_0, F)$，其中 $(f_0, F) in L^q(Omega, mu) times L^q(Omega, mu; E)$，且 $norm(T)$ 等于 $(f_0, F)$ 在 $L^q(Omega, mu; bb(R) times E)$ 中的范数。若 $mu(Omega) < infinity$，则 $p = 1$、$q = infinity$ 时同样成立。
]
#proof[沿 $1$-jet 等距嵌入作保范的 Hahn–Banach 延拓，再用有限维 Hilbert 纤维上 Bochner $L^p$ 空间的对偶性。]

若 $W_0^(1,p)(Omega, mu)$ 满足 Poincaré 不等式 $norm(v)_(L^p) <= P norm(nabla v)_(L^p)$，则表示中可取 $f_0 = 0$；当 $Omega subset.eq bb(R)^(d+1)$ 含于板状区域时亦然。表示并不唯一：对 $psi in C_c^infinity(Omega)$ 与 $e in E$，对 $(partial_e psi, psi e)$ 属于 $cal(P)_(p,q)$ 的核。

#corollary[Helmholtz 与 Dirichlet 表示][
在 $H_0^1(Omega, mu) = W_0^(1,2)(Omega, mu)$ 上，双线性型
$ lr(chevron.l cal(L)_1 u, v chevron.r) = integral_Omega u v dif mu + integral_Omega lr(chevron.l nabla u, nabla v chevron.r) dif mu $
给出等距同构 $cal(L)_1 : H_0^1(Omega, mu) arrow.l.r.double (H_0^1(Omega, mu))^*$，代表 $-Delta + 1$。若 $Omega subset.eq bb(R)^(d+1)$ 含于板状区域 $lr(\{ x | a <= x_i <= b \})$，则由强制性
$ (1 + op("max")(b - a, 0)^2)^(-1) norm(u)_(H^1(Omega))^2 <= integral_Omega norm(nabla u)^2 dif x $
与 Lax–Milgram 定理，得到 Dirichlet Laplace 算子的连续线性同构 $cal(L)_0 : H_0^1(Omega) arrow.l.r.double (H_0^1(Omega))^*$。
]

以 $H^s(bb(R))$ 记实直线上的 Bessel 位势空间，加权 Fourier 变换给出复线性等距 $H^s(bb(R)) arrow.l.r.double L^2(bb(R); bb(C))$。加权 Fourier 变换几乎处处为实值且为偶函数的分布构成实闭子空间 $H_e^s(bb(R))$，称为偶实 Bessel 位势空间。由 $xi mapsto (op("Re") hat(u)(xi) + op("Re") hat(u)(-xi)) / 2$ 给出的正交投影 $P_e : H^s(bb(R)) -> H_e^s(bb(R))$ 的算子范数恰为 $1$。当 $s >= 0$ 时，$u in H^s(bb(R))$ 属于 $H_e^s(bb(R))$ 当且仅当它的 $L^2$ 代表几乎处处为实值偶函数。偶实 Schwartz 函数在 $H_e^s(bb(R))$ 中稠密，且对 $s_1 <= s_2$，嵌入 $H_e^(s_2)(bb(R)) arrow.r.hook H_e^(s_1)(bb(R))$ 的值域稠密。当 $s > 1/2$ 时，$H_e^s(bb(R))$ 连续嵌入 $C_0(bb(R), bb(R))$，其连续代表为偶函数并在无穷远处消失；当 $s > 1/2 + k$ 时该代表属于 $C^k$。

空间伸缩 $S_epsilon : phi(x) mapsto phi(epsilon x)$（$epsilon != 0$）给出 $H_e^s(bb(R))$ 的拓扑线性自同构。若符号 $m$ 为偶实函数且 $(1 + xi^2)^(-r/2) m(xi) in L^infinity(bb(R))$，则 Fourier 乘子 $m(D) : H_e^s(bb(R)) -> H_e^(s-r)(bb(R))$ 连续，范数不超过 $norm((1 + xi^2)^(-r/2) m(xi))_(L^infinity)$，且乘子的复合对应符号相乘。取符号 $(1 + 4 pi^2 xi^2)^(r/2)$，得到 Bessel 位势同构 $J^r : H_e^s(bb(R)) arrow.l.r.double H_e^(s-r)(bb(R))$，满足 $J^2 = 1 - partial_x^2$。又若 $r < s$，则乘以偶实 Schwartz 函数后再作包含 $H_e^s(bb(R)) arrow.r.hook H_e^r(bb(R))$ 是紧算子。在条件 $r <= a$、$r <= b$、$0 <= a + b$ 与 $1/2 < a + b - r$ 下，存在连续双线性乘积 $H_e^a(bb(R)) times H_e^b(bb(R)) -> H_e^r(bb(R))$，在偶实 Schwartz 函数上与逐点乘积一致，并满足相应的范数估计；它与伸缩及降低目标正则性相容。特别地，$s > 1/2$ 时 $H_e^s(bb(R))$ 成为交换 Banach 代数，其到 $C_0(bb(R), bb(R))$ 的嵌入保持乘法。

#theorem[KdV 孤波线性化算子的可逆性][
设 $q(x) = op("sech")^2 (x/2)$，$sigma_gamma = (3 / (2 gamma)) q$（$gamma != 0$），则 $sigma_gamma - sigma_gamma'' = gamma sigma_gamma^2$。对每个实数 $s$，$H_e^s(bb(R))$ 上的算子 $cal(L)_s = "id" - 3 J^(-2)(q dot.c)$ 是 Fredholm 算子，指标为 $0$ 且为单射，因而是拓扑线性自同构。
]
#proof[乘以 $3q$ 是从 $H_e^s(bb(R))$ 到 $H_e^(s-2)(bb(R))$ 的紧算子，故 $cal(L)_s$ 为 Fredholm 算子；配合指标为零与单射性即得可逆性。]

限制到偶函数是本质的：在整个 $H^s(bb(R))$ 上，奇函数 $-q'$ 属于相应线性化算子的核，故该算子不是单射。

设 $E$ 为 $n$ 维实内积空间。$k$-形式 $alpha$ 的逐点 Gram 范数在标准正交基下等于 $sqrt(sum_s alpha(b_(s_1), dots, b_(s_k))^2)$，求和取遍严格递增的 $k$-元组。内乘 $iota_u$ 是由内积泛函生成的 Koszul 微分，并满足正交分解恒等式 $norm(iota_u x)^2 + norm(u and x)^2 = norm(u)^2 norm(x)^2$，特别地 $norm(iota_u x) <= norm(u) norm(x)$。对开集 $U$，以 $L^p(U; and^k E)$ 记 $p$-可积的 $k$-形式；若 $omega$ 与 $eta$ 局部可积且与光滑紧支形式的配对恒等式成立，则称 $d omega = eta$ 在分布意义下成立。由此定义图范数 $norm(omega)_(W^(d,p)) = norm(omega)_(L^p) + norm(d omega)_(L^p)$ 以及闭形式与恰当形式构成的子空间；恰当形式必闭，且 $d(d theta) = 0$。借助 Borel 标准正交标架，这一理论搬到定向 Riemann 流形上。取径向光滑函数 $rho$，支于闭单位球且积分为 $1$，令 $rho_epsilon(x) = epsilon^(-n) rho(x / epsilon)$，并记 $J_epsilon omega$ 为 $omega$ 与 $rho_epsilon$ 的卷积。则 $J_epsilon omega$ 光滑，且与分布外微分交换：$d(J_epsilon omega) = J_epsilon(d omega)$；卷积在 $L^p$ 上收缩并在 $p < infinity$ 时逼近原函数，且保持 Lipschitz 常数。弱奇异核 $norm(x)^(1-n)$ 在球上可积，并满足 $integral_(norm(x) < r) norm(x)^(1-n) dif x = r dot.c 2 pi^(n/2) / Gamma(n/2)$。

最后，设 $H$ 为 Hilbert 空间，$(a, b)$ 为有界开区间。$v in L^2((a, b); H)$ 属于 $H^(1/2)(a, b; H)$ 是指 Slobodeckij 能量
$ E_(a,b)(v) = integral_a^b integral_a^b norm(v(t) - v(s))^2 / (t - s)^2 dif s dif t $
有限；左端 Hardy 能量为 $integral_a^b norm(v(t))^2 / (t - a) dif t$，两者之和给出 $H_(0,)^(1/2)(a, b; H)$ 的能量，右端版本由时间反演 $t mapsto a + b - t$ 得到。

#theorem[零延拓的精确恒等式][
设 $a < b$，$v$ 在 $(a, b)$ 上强可测，$E_a^- v$ 为 $v$ 在 $a$ 左侧取零的延拓。则
$ E_(-infinity, b)(E_a^- v) = E_(a, b)(v) + 2 integral_a^b norm(v(t))^2 / (t - a) dif t $，
即半直线上的 Slobodeckij 能量恰为区间上的 Slobodeckij 能量与两倍左端 Hardy 能量之和。
]

== 高阶 Gagliardo–Nirenberg 不等式、分数阶 Sobolev 空间与几何刚性

设 $E$ 为 $d$ 维实内积空间，赋以典范 Lebesgue 测度。对导数阶 $1 <= j < k$、插值权 $theta$ 与指标 $p, q, r$，称六元组 $(j, k, p, q, r, theta)$ 是可容许的，如果 $1 <= q$，$1 < p$，$1 <= r$，$j/k <= theta <= 1$，且标度恒等式
$ 1/p = j/d + theta (1/r - k/d) + (1 - theta)/q $
成立。它正是齐次伸缩律
$ norm(D^j (u(c dot.op x)))_(L^p) = c^(j - d/p) norm(D^j u)_(L^p) $
的指数平衡。端点组 $(1, 2, infinity, 2, infinity, (d+2)/(d+4))$ 在任何正维数下可容许，一致 Kolmogorov–Landau 端点 $theta = j/k$ 亦然；而临界指数 $r = d$ 不可能出现在可容许组中。

#theorem[显式梯度估计][
设 $u : E -> bb(R)$ 为二阶连续可微函数，$u in L^2(E)$，$D^2 u in L^infinity(E)$，并令 $theta = (d+2)/(d+4)$。则对每个 $x_0 in E$，
$ norm(nabla u(x_0)) <= C_d norm(D^2 u)_(L^infinity)^theta norm(u)_(L^2)^(1-theta), quad C_d = lr((256 4^d / abs(B(0, 1))))^(1/(d+4)) > 0, $
且同一常数给出梯度的一致 $L^infinity$ 估计。
]

#proof[
这是高阶 Gagliardo–Nirenberg 插值在端点 $(L^infinity, L^2, L^infinity)$ 的情形；权 $theta$ 由标度平衡唯一确定，常数的显式形式来自以单位球体积所作的归一化。
]

在 $d = 1$ 时，取由光滑截断函数 $chi$ 与正弦函数构成的重伸缩族 $x |-> chi(n x) sin(n x)$，可知当 $theta < 3/5$ 时相应的估计不能成立；即使限于支集落在固定紧区间 $[-2, 2]$ 内的光滑函数，未伸缩的振荡族 $x |-> chi(x) sin(n x)$ 在 $theta < 1/2$ 时也给出同样的反例。

#definition[分数阶空间 $H^s(Omega)$][
设 $Omega subset E$，$s in bb(R)$。$H^s(Omega) = W^{s,2}(Omega)$ 是 $L^2(Omega)$ 中使 Gagliardo 能量
$ integral.double_(Omega times Omega) (u(x) - u(y))^2 / norm(x - y)^(d + 2 s) dif x dif y $
有限的元素所成的实线性空间；相互作用权 $norm(x - y)^(-(d + 2 s))$ 在对角线之外处处有限。
]

借由差分图 $u |-> (u, (x, y) |-> u(x) - u(y))$ 嵌入 $L^2(Omega) times L^2(Omega times Omega)$（第二个因子带权的乘积测度），$H^s(Omega)$ 成为完备的实 Hilbert 空间，且到 $L^2(Omega)$ 的包含是压缩的。其范数与内积分别分解为 $L^2$ 部分与 Gagliardo 半范数部分：
$ norm(u)^2 = norm(u)_(L^2(Omega))^2 + [u]_(H^s(Omega))^2 . $
相应的对称双线性型由 Fubini 定理写成对 $x$ 与 $y$ 的累次积分，一维时核为 $abs(x - y)^(-(1 + 2s))$。在零测集上改变 $Omega$ 只给出满射线性等距；有限测度区域上的常数函数属于该空间；若 $f(0) = 0$ 且 $abs(f(a) - f(b)) <= L abs(a - b)$，则复合 $u |-> f compose u$ 保持 $H^s(Omega)$，特别地绝对值、正部与负部算子均在其中封闭。

设 $Omega$ 有界。其上的每个 $K$-Lipschitz 函数属于 $W^{s,p}(Omega)$，其中 $0 < p$，$s < 1$；全局 Lipschitz 函数在任意有界子集上亦然，无需对 $Omega$ 作可测性假设。反之，若 $s >= 1$ 且 $m != 0$，则仿射函数 $x |-> m x + c$ 在任何非空开区间上的二次 Gagliardo 能量为无穷，故条件 $s < 1$ 是尖锐的。有限性来自差商估计与核在 $s < 1$ 时的可积性，发散性由对角线附近的积分直接得到。

余下部分转向几何刚性。记 $op("dist")(A, "SO"(n))$ 为矩阵 $A$ 到特殊正交群的 Frobenius 距离。余子式映射 $A |-> op("cof") A$ 在每个闭球 $norm(A) <= M$ 上 Lipschitz，且 $norm(A - op("cof") A)$ 被 $op("dist")(A, "SO"(n))$ 线性控制；距离函数本身是 $1$-Lipschitz 的，$norm(A)^2$ 与 $n$ 的偏差亦由它控制。其线性化形式为
$ norm((H + H^T)/2) <= op("dist")(I + H, "SO"(n)) + 2 norm(H)^2 . $
此外，有限测度集上的每个 $L^2$ 矩阵场都有 $L^2$ 最近的常值旋转 $R_0 in "SO"(n)$，且 $integral (R_0^T F - I)$ 是对称矩阵。

#lemma[Piola 恒等式][
设 $v : bb(R)^n -> bb(R)^n$。若 $v$ 在点 $x$ 处二阶连续可微，则余子式矩阵的每一行在该点无散度；若 $v$ 在开集 $U$ 上二阶连续可微或局部 Lipschitz，则对每个检验函数 $phi$ 与每一行 $i$，
$ integral_U sum_j (op("cof") D v)_(i j) partial_j phi dif x = 0 . $
当 $U$ 有界时，该等式对任意 $w in W_0^{1,2}(U)$ 的弱梯度同样成立。
]

#proof[
逐点情形由余子式的置换展开与二阶导数的对称性相加消去得到；一般情形先用光滑函数逼近再取极限，最后以稠密性把检验函数推广到 $W_0^{1,2}(U)$。
]

正半径开球都是有界 Lipschitz 区域。其上对称应变恒为零的 $W^{1,2}$ 向量场几乎处处形如 $x |-> A x + b$，其中 $A$ 反对称；由此得到 Jacobian 的斜对称部分均值为零的向量场的 Korn 不等式，且不带 $L^2$ 低阶项。

#theorem[内部球上的 $L^2$ 几何刚性][
设 $n >= 2$。存在只依赖 $n$ 的常数 $C > 0$，使单位球上每个 $W^{1,2}$ 向量场 $(v, D v)$ 都有旋转 $R in "SO"(n)$，使 $D v - R$ 在同心小球 $B(0, 1/32)$ 上的 $L^2$ 偏差被 $C$ 乘以 $D v$ 到 $"SO"(n)$ 的 $L^2$ 距离所控制。经平移与伸缩，同一常数对任意球 $B(x_0, r)$ 成立。
]

#proof[
先对 $K$-Lipschitz 映射证明结论，此时常数依赖 $K$，大能量情形直接与恒等矩阵比较；弱调和向量场在更小的同心球上由 Killing 引理给出常值旋转；一般情形以 Lipschitz 截断逼近，截断误差由球上的 Korn 不等式吸收。
]

#theorem[有界连通 Lipschitz 区域上的全局刚性][
设 $n >= 2$，$U subset bb(R)^n$ 为有界连通的 Lipschitz 区域。若 $bb(R)^n$ 中的球具有尺度不变的内部 $L^2$ 几何刚性估计，则存在只依赖 $U$ 的常数 $C$，使 $U$ 上成立相应的全局 $L^2$ 几何刚性界。
]

#proof[
对 $U$ 作二进 Whitney 球覆盖，沿树结构对相邻层的旋转作加权 $L^2$ 望远镜估计，再用有限连通开覆盖上的重叠比较把局部估计拼接起来；重叠处两个旋转之差由各自到 $"SO"(n)$ 的偏差控制。
]

== 区域与半直线上的 Hardy 型不等式

设 $E$ 为 $n$ 维实内积空间，$Omega subset E$ 为开集，$x_0 in E$。以 $x_0$ 为极点的奇异径向向量场为 $norm(x - x_0)^(-beta) (x - x_0)$，其光滑正则化取为 $(norm(x - x_0)^2 + epsilon^2)^(-frac(beta, 2)) (x - x_0)$，$epsilon > 0$。

#definition[径向权与加权空间][
对 $epsilon > 0$，称 $w_(epsilon, beta)(x) = (norm(x - x_0)^2 + epsilon^2)^(-frac(beta, 2))$ 为正则化径向权。在开半直线 $(0, infinity)$ 上，对 $beta in bb(R)$ 记
$ norm(f)_(L_beta^2)^2 = integral_0^infinity norm(f(r))^2 r^beta dif r $，
并以 $chevron.l u, v chevron.r_(L_beta^2) = integral_0^infinity overline(u(r)) v(r) r^beta dif r$ 为相应内积。
]

正则化向量场的导数可显式算出，其散度等于
$ (n - beta) w_(epsilon, beta)(x) + beta epsilon^2 (norm(x - x_0)^2 + epsilon^2)^(-frac(beta, 2) - 1) $；
奇异向量场在 $x != x_0$ 处的散度为 $(n - beta) norm(x - x_0)^(-beta)$。结合紧支 $C^1$ 向量场的散度积分为零这一事实，即得下述不等式。

#theorem[多维 Hardy 不等式][
设 $1 <= p < infinity$，$p < n$。对任意 $u in C_c^1(E)$ 成立
$ norm(frac(u(x), norm(x - x_0)))_(L^p) <= frac(p, n - p) norm(D u)_(L^p) $。
同一不等式对 $u in W_0^(1,p)(Omega)$ 成立，对 $u in D_0^(1,p)(Omega)$ 在 Sobolev 共轭指数有限的次临界情形下亦成立；相应的除法映射是有界线性算子，算子范数不超过 $p slash (n - p)$。当 $p = 2$ 且 $n >= 3$ 时有精确的余项恒等式
$ integral_Omega norm(nabla u)^2 - frac((n - 2)^2, 4) integral_Omega frac(u^2, norm(x - x_0)^2) = integral_Omega norm(nabla u + frac(n - 2, 2) frac(u, norm(x - x_0)^2) (x - x_0))^2 $。
]

#proof[对正则化向量场应用散度定理，再令 $epsilon -> 0$ 得到奇异情形；光滑紧支函数的稠密性与范数的下半连续性给出向 Sobolev 空间的延拓。]

半直线上的论证使用一阶与二阶余项算子
$ f^*(r) = f'(r) + frac(beta - 3, 2 r) f(r) $，$ f^"♯"(r) = f''(r) + frac(beta - 2, r) f'(r) + frac((beta - 3)^2, 4 r^2) f(r) $。

#theorem[半直线上的加权 Hardy 与 Rellich 不等式][
设 $alpha, beta in bb(R)$。对 $f in C_c^1(0, infinity)$ 成立以 $f^*$ 为余项的一阶加权 Hardy 等式，并由此得到加权 Hardy 不等式；对 $f in C_c^2(0, infinity)$ 成立两个加权二阶分部积分恒等式，其中第二个要求 $beta - alpha - 2 != 0$。由它们得到常数为
$ bold(C)_(alpha, beta) = frac((beta - 3)(2 alpha - beta + 1), 4) $
的加权 Rellich 不等式。
]

这些恒等式都归结为 Hermite 极化恒等式及其等价形式：$norm(u)^2 = -c op("Re") chevron.l u, v chevron.r + a$ 当且仅当 $norm(u + frac(c, 2) v)^2 = a + frac(c^2, 4) norm(v)^2$。取 $alpha = beta = 0$ 回到经典的一维 Rellich 等式与不等式，取 $alpha = beta = Q - 1$ 得到径向约化形式。在有界区间 $(0, R)$ 上可进一步取迭代对数倒数权 $w_k(eta, r) = (product_(j = 1)^k log^((j))(eta / r))^(-1)$；当 $eta >= exp^((N))(0) R$ 时，其部分和 $S_N$ 满足 Riccati 型恒等式 $S_N' = (S_N^2 + Q_N) / (2 r)$，其中 $Q_N$ 为平方和，由此得到带一阶分解算子的加权对数 Hardy 余项等式。更一般地，在区间 $(a, b)$ 上，对 $1 < p <= q$ 与正权 $v, w$，存在常数 $C$ 使 $norm(phi)_(L^q(w)) <= C norm(phi')_(L^p(v))$ 对所有在 $a$ 处右迹为零的局部绝对连续函数 $phi$ 成立，当且仅当相应的 Muckenhoupt–Bradley–Opic–Kufner 上确界泛函有限。

回到区域情形。$H^1(Omega) = W^(1,2)(Omega)$ 是 Hilbert 空间，其范数平方为 $integral_Omega (u^2 + norm(nabla u)^2)$，$H_0^1(Omega)$ 是 $C_c^infinity(Omega)$ 的闭包。若 $F$ 为 $K$-Lipschitz 且 $F(0) = 0$，则 $F(u)$ 仍属于 $H^1(Omega)$，几乎处处有 $nabla F(u) = F'(u) nabla u$ 且 $norm(nabla F(u))_(L^2) <= K norm(nabla u)_(L^2)$；正部、绝对值与截断均保持 $H_0^1(Omega)$。当 $Omega$ 有界时，存在 $C > 0$ 使 $norm(u)_(L^2) <= C norm(nabla u)_(L^2)$ 对所有 $u in H_0^1(Omega)$ 成立。

#theorem[一维 Sobolev 空间的连续代表与尖锐 Poincaré 不等式][
设 $a < b$。每个 $u in H^1(a, b)$ 有唯一的连续代表 $tilde(u)$，满足 $tilde(u)(y) - tilde(u)(x) = integral_x^y u'(t) dif t$ 与 $abs(tilde(u)(y) - tilde(u)(x)) <= sqrt(abs(y - x)) norm(u')_(L^2)$；且 $u in H_0^1(a, b)$ 当且仅当 $tilde(u)$ 在两端点处为零。对 $u in H_0^1(a, b)$ 成立
$ integral_a^b u^2 dif t <= frac((b - a)^2, pi^2) integral_a^b (u')^2 dif t $，
该常数不可改进，等号由正弦模态 $t mapsto sin(frac(pi (t - a), b - a))$ 达到。
]

#proof[连续代表及其估计来自弱导数的积分表示与柯西–施瓦茨不等式；Poincaré 不等式及其尖锐性由正弦模态给出。]

二阶情形在半直线上同样有良好结构。设 $F$ 为实 Banach 空间，$W_("loc")^(2,1)((0, infinity); F)$ 由在每个 $(0, T)$ 上具有可积二阶弱导数的函数组成。其元素在 $[0, infinity)$ 上有 $C^1$ 代表与右迹 $u(0)$、$u'(0)$，并满足 $u(t) = u(0) + t u'(0) + integral_0^t (t - s) u''(s) dif s$。若 $u''$ 在 $(0, T)$ 上本性有界，则 $u in W^(2, infinity)((0, T); F)$；而 $t mapsto t^(frac(3, 2))$ 属于 $W_("loc")^(2,1)$ 却不属于 $W^(2, infinity)$，阶跃函数则因缺乏连续代表而被排除在外。

#definition[$H(div)$ 空间与法向迹][
设 $Omega subset bb(R)^d$ 为开集。$H(div; Omega)$ 是乘积空间 $L^2(Omega; bb(R)^d) times L^2(Omega)$ 中由恒等式 $chevron.l nabla phi, v chevron.r_(L^2) + chevron.l phi, g chevron.r_(L^2) = 0$（对一切 $phi in C_c^infinity(Omega)$）截出的闭子空间，其元素写作 $(v, op("div") v)$，范数为图范数 $norm(v)^2 = norm(v)_(L^2)^2 + norm(op("div") v)_(L^2)^2$。对 $z in H(div; Omega)$，法向迹泛函定义为 $w mapsto chevron.l v, nabla w chevron.r_(L^2) + chevron.l op("div") v, w chevron.r_(L^2)$，$w in W^(1,2)(Omega)$；其核是闭子空间 $H_0(div; Omega)$。
]

法向迹泛函的算子范数不超过 $1$，且在 $W_0^(1,2)(Omega)$ 上恒为零；在有界且具有局部有限周长的集合上，它与约化边界上的法向分量积分一致。$H_0^1(Omega; bb(R)^d)$ 中的向量场嵌入 $H_0(div; Omega)$，而球上的常向量场不属于 $H_0(div)$，这说明两种零边值条件并不相同。

#theorem[混合 Darcy 问题的适定性][
设 $Z_h subset H(div; Omega)$ 与 $Q_h subset L^2(Omega)$ 为闭子空间，满足 $op("div")(Z_h) subset Q_h$ 与 LBB inf–sup 条件，渗透率张量场 $K$ 一致对称正定，$0 < k_"min" <= k_"max"$。则由双线性型 $(z, tilde(z)) mapsto chevron.l K^(-1) z, tilde(z) chevron.r_(L^2)$ 与散度耦合 $(z, q) mapsto chevron.l op("div") z, q chevron.r_(L^2)$ 构成的混合变分问题有唯一解。若 $Z_h$ 有限维而 $Q_h$ 任意，则 inf–sup 条件可由值投影的单射性与单位球面的紧性推出。
]

#proof[对对称正定形式与散度耦合作 inf–sup 论证；有限维情形下由强制性及相应的 Schur 补论证得到唯一性。]

== 索伯列夫空间中的尖锐不等式与边界恒等式

设 $E$ 为 $n$ 维实内积空间，$Omega subset E$ 为开集。对 $1 <= p < infinity$，记 $W^(1,p)_0(Omega)$ 为 $C_c^infinity(Omega)$ 在 $W^(1,p)(Omega)$ 中的闭包。固定极点 $x_0 in Omega$，Hardy 算子把 $u$ 送到函数 $x mapsto u(x) / norm(x - x_0)$。

#definition[整数阶 Hilbert–Sobolev 空间][
对 $k in bb(N)$，$H^k(Omega)$ 是 $W^(k,2)(Omega)$ 配上弱迭代梯度的 Hilbert–Schmidt 范数所成的实 Hilbert 空间。第 $j+1$ 阶弱梯度取值于 $j$ 阶迭代梯度空间，后者由 $E$ 及其上的连续线性算子空间递归构成，内积由算子的 Hilbert–Schmidt 内积给出；$H^k(Omega)$ 与该嵌套空间线性等距同构。
]

降阶映射 $H^k(Omega) -> H^m(Omega)$（$m <= k$）以及到各阶梯度所在 $L^2$ 空间的投影都是连续线性的。设 $Omega subset bb(R)^d$ 为有界 Lipschitz 域，当 $d < 2k$ 时，$H^k(Omega)$ 到 $C_b(bar(Omega))$ 的二阶射流求值算子及其在 $bb(R)^d$ 上的零延拓都是紧算子。

#theorem[Hardy 不等式的尺度必要性与临界失效][
设 $2 <= n$，$1 <= p <= infinity$。若存在常数 $C$，使得对所有支集紧于 $E without \{0\}$ 的测试函数 $phi$ 都有
$ norm(phi(x) / norm(x)^alpha)_(L^p) <= C norm(D phi)_(L^p) $，
则必有 $alpha = 1$。又若 $phi in C_c^infinity(Omega)$ 且 $phi(x_0) != 0$，则
$ integral_Omega norm(phi(x) / norm(x - x_0))^n dif x = infinity $；
特别地，在临界指标 $p = n$ 处不存在有限的 Hardy 常数。
]
#proof[对 $phi$ 作伸缩 $phi_lambda (x) = lambda^((n-1)/p) phi(lambda x)$ 并令 $lambda -> infinity$，两侧的尺度平衡迫使 $alpha = 1$。在临界情形中，$phi$ 在 $x_0$ 附近不变为零，权 $norm(x - x_0)^(-n)$ 在该点的积分对数发散。]

#theorem[最佳 $L^2$ Hardy 常数不可达到][
设 $3 <= n$。对每个 $u in W^(1,2)_0(Omega)$ 都有
$ ((n - 2) / 2)^2 integral_Omega (u(x) / norm(x - x_0))^2 dif x <= integral_Omega norm(nabla u)^2 dif x $，
且等号成立当且仅当 $u = 0$。
]
#proof[等号要求 $u$ 在 $x_0$ 之外与 $norm(x - x_0)^(2 - n)$ 成比例，而该函数在极点处不属于 $W^(1,2)_0(Omega)$；先用截断逼近再取极限，即可排除非零等号情形。]

更一般地，当 $1 <= p < n$ 时，Hardy 算子在每个非零的 $u in W^(1,p)_0(Omega)$ 上严格为正，因而上述不等式对所有非零元素都严格成立。

设 $E$ 的维数 $m >= 2$，并记 $n = m + 1 >= 3$。在上半空间 $H_+ = lr(\{ (t, x') in bb(R) times E | t > 0 \})$ 上取
$ w(t, x') = integral_0^infinity tau^((m - 1)/2 - 1) ((t + tau)^2 + norm(x')^2)^(-(n - 2)/2) dif tau $。
它是 $H_+$ 内的正调和函数，并在边界上满足 $- partial_1 w(epsilon, x') / w(epsilon, x') -> c_n / norm(x')$（$x' != 0$），其中
$ c_n = 2 Gamma(n / 4)^2 / Gamma((n - 2)/4)^2 $。
该常数的计算归结为 Beta 积分 $ integral_0^infinity s^(a - 1) / (1 + s)^(a + b) dif s = Gamma(a) Gamma(b) / Gamma(a + b) $；例如 $c_4 = 2 / pi$。

#theorem[Kato 尖锐迹 Hardy 不等式][
设 $m >= 2$，$n = m + 1$。对每个 $u in W^(1,2)(H_+)$，其边界迹满足
$ c_n integral_E (op("Tr") u (x'))^2 / norm(x') dif x' <= integral_(H_+) norm(nabla u)^2 dif x $。
若 $phi : E -> bb(R)$ 是 $K$-Lipschitz 函数，则在图域 $lr(\{ (t, x') in bb(R) times E | t > phi(x') \})$ 上有
$ c_n / (1 + K)^2 integral_E (op("Tr") u (x'))^2 / norm(x') dif x' <= integral norm(nabla u)^2 dif x $。
]
#proof[把 $w$ 平移为 $w_epsilon (x) = w(x + (epsilon, 0))$，对 $phi / w_epsilon$ 代入 Picard 型恒等式，再令 $epsilon -> 0^+$，法向导数的边界极限给出常数 $c_n$。图域的情形由双 Lipschitz 变换拉回上半空间。]

Lipschitz 域具有良好的测度论正则性。有界 Lipschitz 域是正则开集，即等于其闭包的内部；两个几乎处处相等的有界 Lipschitz 域处处相等。每个有界 Lipschitz 域具有有限的 De Giorgi 周长与局部有限周长，其约化边界与拓扑边界在 $cal(H)^(d-1)$ 意义下几乎处处重合。开球是有界 Lipschitz 域，而去心单位球虽与单位球几乎处处相等，却不是正则开集，因而不属于此类。

#theorem[Lipschitz 域上的 Gauss–Green 公式][
设 $Omega subset bb(R)^d$ 为有界 Lipschitz 域，$U supset.eq bar(Omega)$ 为开集。若 $F in C^1(U; bb(R)^d)$，则
$ integral_Omega op("div") F dif x = integral_(partial^* Omega) lr(chevron.l F(y), nu_Omega (y) chevron.r) dif cal(H)^(d-1)(y) $，
其中 $nu_Omega$ 是外单位法向。对任意整体 $C^1$ 的向量场 $F$ 都有
$ abs(integral_Omega op("div") F dif x) <= integral_(partial Omega) norm(F(y)) dif cal(H)^(d-1)(y) $。
]
#proof[用 Lipschitz 图卡局部化，并对上图的散度不等式作光滑逼近；约化边界与拓扑边界的几乎处处重合使两种边界积分一致。球上的公式可由径向向量场的散度公式直接验证。]

该公式可推广到 Lipschitz 权与 $C^1$ 向量场的乘积 $psi W$，并给出梯度形式的分部积分；三维情形还给出旋度的分部积分。一维时，区间 $(a, b)$ 上的 Gauss–Green 公式退化为两个端点值之差。

#theorem[Sobolev 分部积分与迹的紧性][
设 $Omega subset bb(R)^d$ 为有界 Lipschitz 域。存在连续线性迹算子 $gamma_Omega : W^(1,2)(Omega) -> L^2(partial Omega, sigma_Omega)$，使对 $u, v in W^(1,2)(Omega)$ 与每个坐标方向 $j$ 有
$ integral_Omega u partial_j v dif x = - integral_Omega partial_j u v dif x + integral_(partial Omega) gamma_Omega u gamma_Omega v (nu_Omega)_j dif sigma_Omega $。
向量值迹算子与偏迹算子在 $H^1(Omega; bb(R)^d)$ 的任何闭子空间上都是紧的。
]
#proof[对光滑函数应用 Gauss–Green 公式，再用稠密性与迹算子的连续性取极限；向量值与对称张量形式由分量求和得到，紧性由边界图卡上的局部化与有界域上的紧嵌入给出。]

== 一维复值 Sobolev 空间、角频率 Fourier 分析与局部域加权空间

设 $Omega subset.eq bb(R)$ 为开集。记 $W^(k,2)(Omega)$ 为实值 Sobolev 空间。弱导数给出有界线性算子 $partial_x : W^(k+1,2)(Omega) -> W^(k,2)(Omega)$，其各阶迭代 $partial_x^j : W^(k,2)(Omega) -> L^2(Omega)$（$j <= k$）也都有界。

复值高阶一维 Sobolev 空间定义为 $H^k(Omega; bb(C)) = W^(k,2)(Omega) plus i W^(k,2)(Omega)$，即由实部与虚部给出的复 Hilbert 空间。其范数满足 $norm(u)^2 = sum_(j=0)^k norm(partial_x^j u)_(L^2)^2$，内积亦逐项分解；取值嵌入 $H^k(Omega; bb(C)) arrow.r.hook L^2(Omega; bb(C))$ 为有界单射，且 $H^0(Omega; bb(C))$ 与 $L^2(Omega; bb(C))$ 等距同构。

弱导数逐分量延拓为有界复线性算子 $D : H^(k+1)(Omega; bb(C)) -> H^k(Omega; bb(C))$，并由此得到各阶导数 $D^j : H^k(Omega; bb(C)) -> L^2(Omega; bb(C))$。降阶映射关于阶数具有函子性，限制映射也是连续的。

#theorem[有界区间上的紧性、连续代表与微积分基本定理][
设 $a < b$，$k >= 1$。则降阶算子与取值算子 $H^k((a,b); bb(C)) -> L^2((a,b); bb(C))$ 均为紧算子。每个 $f in H^k((a,b); bb(C))$ 有连续代表 $tilde(f) in C([a,b], bb(C))$；对 $j < k$，第 $j$ 阶导数的逐点求值是有界线性泛函，且当 $j + 1 <= k$ 时成立
$ (partial_x^j f)(y) - (partial_x^j f)(x) = integral_x^y (partial_x^(j+1) f)(s) dif s $，
并在区间内部具有经典导数。
]

#proof[紧性是一维 Rellich–Kondrachov 定理的结论。连续代表由一阶绝对连续代表逐阶复合得到，其余由绝对连续函数的性质推出。]

分部积分以半双线性形式成立：$lr(chevron.l D^(j_1+1) f, D^(j_2) g chevron.r)$ 等于边界项减去 $lr(chevron.l D^(j_1) f, D^(j_2+1) g chevron.r)$，另一位置对称。左、右原函数算子 $H^k -> H^(k+1)$ 均有界，全局 $C^k$ 函数自然嵌入 $H^k$。若 $f(a) = 0$，则 $norm(f)_(L^2)^2 <= ((b - a)^2)/2 norm(f')_(L^2)^2$；对 $H^2$ 中满足 $f(a) = f'(a) = 0$ 的函数，范数被二阶导数的 $L^2$ 范数控制。区间 $(0,1)$ 上的复值阶跃函数属于 $H^0$ 而不属于 $H^1$，斜坡函数属于 $H^1$ 而不属于 $H^2$，各阶严格区分。

#theorem[Gagliardo–Nirenberg 插值与最高阶导数范数等价][
设 $a < b$。存在仅依赖于区间的常数 $c > 0$，使每个 $f in H^1((a,b); bb(C))$ 满足 $norm(tilde(f))_infinity <= c norm(f)_(L^2)^(1/2) norm(f)_(H^1)^(1/2)$。更一般地，对 $0 <= j < k < m$，$H^m$ 中函数的中间阶范数被其低阶范数与高阶范数插值控制；并且存在 $c > 0$ 使 $norm(f)_(H^m) <= c (norm(f)_(L^2) + norm(partial_x^m f)_(L^2))$。在常数函数上检验可知这些常数是尖锐的。
]

#proof[一维 $H^1$ 函数绝对连续，由积分表示与 Cauchy–Schwarz 不等式即得上确界估计；高阶情形对各阶导数反复应用。范数等价由低阶项的紧性给出。]

插值结论对任意有界区间、半无限区间以及整条实轴都成立。

设 $E$ 为有限维实内积空间。未规范化角频率 Fourier 变换定义为 $hat(f)(tau) = integral_E e^(-i lr(chevron.l x, tau chevron.r)) f(x) dif x$。它在 Schwartz 空间上是连续线性同构，反演公式为 $(2 pi)^(-op("dim") E) integral_E e^(i lr(chevron.l x, tau chevron.r)) hat(f)(tau) dif tau = f(x)$；在 $L^2$ 上延拓为连续线性算子并满足 Plancherel 恒等式 $integral_E norm(hat(f)(tau))^2 dif tau = (2 pi)^(op("dim") E) integral_E norm(f(x))^2 dif x$。在 $(bb(R) without {0})^n$ 上，坐标反演保持测度 $abs(product_i xi_i)^(-1) dif xi$。

称局部可积函数 $f$ 在 $(x_0, xi_0)$ 处微局部 $H^s$，若对每个在 $x_0$ 附近恒为 $1$ 的实值光滑截断 $phi$，$lr(chevron.l tau chevron.r)^s hat(phi f)(tau)$ 在 $xi_0$ 的某个锥邻域上平方可积；这与分布意义下的微局部 Sobolev 定义等价。

#theorem[锥分离与微局部截断稳定性][
设 $Gamma_1, Gamma_2$ 为有限维实赋范空间中的开锥，且 $overline(Gamma_2 inter S) subset.eq Gamma_1$，$S$ 为单位球面。则存在 $c > 0$，使对一切 $tau in Gamma_2$ 与 $eta in.not Gamma_1$ 有 $c norm(tau) <= norm(tau - eta)$。若 $f in L^2(E)$ 的 Fourier 变换在 $Gamma_1$ 上几乎处处为零，则对任意实值检验函数 $phi$ 与任意 $s in bb(R)$，$phi f$ 在 $Gamma_2$ 的每个方向上微局部 $H^s$。
]

#proof[锥分离由紧集 $overline(Gamma_2 inter S)$ 与闭集 $S without Gamma_1$ 的正距离得到。截断稳定性把 $hat(phi f)$ 写成频域卷积，再用分离不等式把 $Gamma_2$ 上的贡献归入 $Gamma_1$ 之外。]

全局 $H^s$ 函数在每一点微局部 $H^s$，Schwartz 函数对任意阶皆然。

这一条件是尖锐的：$bb(R)^2$ 中闭单位方形 $[0,1]^2$ 的特征函数所诱导的正则分布，在角点 $x_0 = 0$、对角频率方向 $xi_0 = (1,1)$ 处不是微局部 $H^1$ 的。事实上，对截断后的特征函数分部积分，其 Fourier 变换含主项 $O(abs(xi_0 xi_1)^(-1))$，沿对角线它不是平方可积的。

设 $K$ 为非阿基米德局部域，$chi$ 为秩零加性特征，$mu$ 为 $K^n$ 上归一化的乘积 Haar 测度，$q$ 为剩余域的基数。超度量配对满足 $abs(x dot xi)_K <= norm(x)_(K^n) norm(xi)_(K^n)$。记 $lr(chevron.l xi chevron.r)_(K^n) = max(1, norm(xi)_(K^n))$，则 $lr(chevron.l xi chevron.r)^(-s)$ 可积当且仅当 $s > n$（$n >= 1$）。

#definition[局部域上的加权 Hilbert–Sobolev 空间][
对 $ell in bb(N)$，定义 $cal(H)_ell(K^n) = lr(\{ u in L^2(K^n) | lr(chevron.l xi chevron.r)^ell hat(u)(xi) in L^2(K^n) \})$，其范数由 $norm(u)_ell^2 = integral_(K^n) lr(chevron.l xi chevron.r)^ell abs(hat(u)(xi))^2 dif mu(xi)$ 给出。
]

加权测度 $lr(chevron.l xi chevron.r)^ell dif mu$ 是 $sigma$-有限的并关于 $ell$ 单调。Fourier 变换给出酉同构 $cal(H)_ell(K^n) tilde.eq L^2(K^n, lr(chevron.l xi chevron.r)^ell dif mu)$，特别地 $cal(H)_0(K^n) tilde.eq L^2(K^n)$；当 $ell <= m$ 时有压缩嵌入 $cal(H)_m(K^n) arrow.r.hook cal(H)_ell(K^n)$。

#theorem[连续嵌入与全局 Hölder 正则性][
若 $ell >= n + 1$，则 Fourier 反演给出连续线性嵌入 $cal(H)_ell(K^n) arrow.r.hook C_0(K^n, bb(C))$，其连续代表与原来的 $L^2$ 类几乎处处一致，且 $norm(tilde(u))_infinity <= C_(n,ell) norm(u)_ell$。若 $beta > 0$ 且 $ell > n + 2 beta$，则 $norm(tilde(u)(x) - tilde(u)(y)) <= 2 C_(n, ell - 2 beta) norm(u)_ell norm(x - y)^beta$。
]

#proof[常数 $C_(n,s)$ 满足 $C_(n,s)^2 = 1 + (1 - q^(-n))/(q^(s - n) - 1)$，即 $lr(chevron.l xi chevron.r)^(-s)$ 在 $s > n$ 时的积分。对 $hat(u)$ 用 Cauchy–Schwarz 不等式即得 $L^1$ 控制与上确界估计，Hölder 估计对差值应用带权 $L^1$ 估计。]

光滑空间 $cal(H)_infinity(K^n) = inter.big_(ell=0)^infinity cal(H)_ell(K^n)$ 以射影度量成为 Fréchet 空间，其中的收敛等价于在每个 $cal(H)_ell(K^n)$ 中收敛；局部 Schwartz–Bruhat 函数在其中稠密。其元素对任意 $beta > 0$ 全局 Hölder 连续，并对任意实指数 $t$ 满足 $lr(chevron.l xi chevron.r)^t hat(u)$ 可积。

Vladimirov–Taibleson 算子定义为 $D^alpha u(x) = c_(n,alpha) integral_(K^n) norm(x - y)_K^(-(n + alpha)) (u(x) - u(y)) dif mu(y)$，其中 $c_(n,alpha) = (q^alpha - 1)/(1 - q^(-alpha - n))$。设 $L/K$ 为 $n$ 次非分歧扩张，则经剩余类提升的积分坐标，$K^n$ 上的 $D^alpha$ 与 $L$ 上的内蕴算子 $D_L^(alpha/n)$ 一致；Kelvin 变换与 Riesz 位势互为反演，Vladimirov 算子在 Kelvin 变换下不变。

最后考虑分数阶 Musielak–Sobolev 嵌入所需的测度论估计，设 $Omega subset.eq bb(R)^(n+1)$ 为有界 Lipschitz 区域。

#proposition[逐点 Hedberg–Orlicz 估计][
存在 $c > 0$，使对每个球 $B$ 有 $abs(B inter Omega) >= c abs(B)$。在满足这一一致下密度条件的可测区域上，Gagliardo 切片在二进球截交上的平均被两点 $(A_1)$ 型模量估计及其 Hardy–Littlewood 最大函数逐点控制。
]

#proof[密度下界由 Lipschitz 区域中每个球包含一个内接锥得到。逐点估计由带因子 $1/2$ 的拟凸 Jensen 不等式给出对角线性控制，再对二进尺度求和。]

== 区间与周期区域上的 Sobolev 空间及最优 Poincaré 不等式

设 $a < b$，$1 <= p <= infinity$。记 $W^{n,p}(a,b)$ 为区间上的 Sobolev 空间，$W^{n,p}_0(a,b)$ 为其中零边值元素构成的闭子空间。一维的迭代梯度与实数等距等同，因而弱导数给出连续线性映射 $W^{k+1,p}(a,b) -> W^{k,p}(a,b)$，并保持零边值子空间；遗忘低阶项与取迭代弱导数的映射同样连续。若 $k < n$，则 $u in W^{n,p}(a,b)$ 的 $k$ 阶弱导数有 $[a,b]$ 上的连续代表，满足微积分基本定理，并在 $k + 1 < n$ 时经典可微；$u$ 自身的典型代表属于 $C^{n-1}$。反之，给定一串相邻互为弱导数的函数即可构造出具有这些导数的元素；若它们连续且在两端为零，则所得元素属于 $W^{n,p}_0(a,b)$，分片 $C^1$ 函数的粘合引理是这一构造的工具。反复分部积分还表明，$n$ 阶弱导数与次数小于 $n$ 的多项式正交。

#theorem[零边值 Poincaré 不等式][设 $1 <= p <= infinity$，$u in W^{n,p}_0(a,b)$，$u^{(n)}$ 为其 $n$ 阶弱导数。则

$ norm(u)_(W^{n,p}) <= (1 + b - a)^n norm(u^{(n)})_(L^p) $

特别地，$u^{(n)} = 0$ 蕴含 $u = 0$。]

#proof[对 $n = 1$，由微积分基本定理与端点为零得 $norm(v)_(L^p) <= (b - a) norm(v')_(L^p)$；逐阶迭代后用 $b - a <= 1 + b - a$ 合并各步常数。仿射换元下各阶导数代表的缩放公式给出同一结论的尺度不变形式。]

现设权函数 $w$ 在 $(a,b)$ 上正、有限且对数凹。此时 $log w$ 凹，$w$ 连续、有界、可积且积分严格为正，并被某个指数函数控制。对数凹性还给出区间在内点处分裂时的乘积估计，这是下述不等式的关键。

#theorem[对数凹权的最优加权 $L^1$ Poincaré 不等式][设 $w$ 在 $(a,b)$ 上正、有限且对数凹，$v in C^1([a,b])$ 满足 $integral_a^b v(t) w(t) dif t = 0$。则

$ integral_a^b abs(v(t)) w(t) dif t <= frac(b - a, 2) integral_a^b abs(v'(t)) w(t) dif t $

常数中的因子 $frac(1,2)$ 不可改进：在 $(-1,1)$ 上取权为 $1$ 即给出反例。]

#proof[用指数控制函数把权化为指数权，再在适当内点处分裂区间并应用分裂乘积估计；指数权给出近于等号的情形，从而说明常数的最优性。]

高维情形依赖平面二分定理：若 $D subset bb(R)^2$ 为非空有界凸开集，$F$ 在 $D$ 上可积且积分为零，则存在一条直线同时平分 $D$ 的面积与 $F$ 的积分；任意非空有界凸开集 $G$ 都含于宽度不超过 $sqrt(2 op("vol")(G))$ 的条带中。

#theorem[凸域上的最优加权 $L^1$ Poincaré 不等式][设 $E$ 为有限维实内积空间，$U subset E$ 为有界凸开集，$w$ 在 $U$ 上正、可测、有界且对数凹。若 $u in C^1(U)$ 关于权 $w$ 的加权平均为零，则

$ integral_U abs(u) w dif x <= frac(op("diam")(U), 2) integral_U norm(gradient u) w dif x $

]

#proof[对维数归纳。平面情形由面积与均值同时二分的定理给出；迭代 $k$ 次得到 $2^k$ 个面积相等且 $F$ 的积分仍为零的凸块，其直径由条带宽度估计控制而趋于零，在每块上用一维结论再合并。]

#definition[圆周上的实值 Bessel–Sobolev 空间][设 $T > 0$，$s in bb(R)$。空间 $H^s(bb(R) / T bb(Z); bb(R))$ 由满足 $c_(-n) = overline(c_n)$ 的 Fourier 系数序列 $c : bb(Z) -> bb(C)$ 构成，并赋以范数

$ norm(c)^2 = sum_(n in bb(Z)) (1 + (2 pi n / T)^2)^s abs(c_n)^2 $

]

这是实 Hilbert 尺度：$H^0$ 与 $L^2(bb(R) / T bb(Z); bb(R))$ 等距同构，$r <= s$ 时包含映射是压缩的，$k$ 阶微分把 $H^t$ 连续映到 $H^s$（$s + k <= t$）。当 $s > 1/2$ 时每个元素有连续代表，逐点乘法连续；截断投影强收敛到恒等，Bessel 乘子 $Lambda^sigma$ 在 $r + sigma = s$ 时给出等距同构。

#theorem[圆周上的乘积与交换子估计][设 $T > 0$，$r > 1/2$，$r <= t$。则存在常数 $C > 0$，使

$ norm(u v)_(H^t) <= C (norm(u)_(H^r) norm(v)_(H^t) + norm(u)_(H^t) norm(v)_(H^r)) $

若还有 $r + 1 <= t$，则对 $g in H^t$ 与 $h in H^(t-1)$ 有

$ norm([Lambda^t, g] h)_(H^0) <= C (norm(g)_(H^(r+1)) norm(h)_(H^(t-1)) + norm(g)_(H^t) norm(h)_(H^r)) $

]

#proof[把乘积写成离散 Fourier 卷积；由 $-r <= t <= r$ 得卷积的绝对可和性，再对权 $(1 + xi^2)^(t/2)$ 作 Peetre 型分解，把高频归入光滑性较高的一方。交换子估计由同一分解与 Leibniz 型恒等式得到，分数阶变体由 Bessel 乘子的复合推出。]

周期 Helmholtz 算子 $1 - a^2 partial_x^2 : H^(s+2) -> H^s$（$a != 0$）是连续线性等价，其逆由周期 Green 核的卷积给出：若 $tilde(x)$ 为 $x$ 在 $[0,T)$ 中的代表，则核为

$ g(x) = frac(cosh((tilde(x) - T / 2) / a), 2 a sinh(T / (2 a))) $

该核严格为正，故逆算子保持非负性，并在 $f$ 于某点为正时给出严格正的像，同时满足由 $L^1$ 积分或 $H^s$ 范数控制的逐点估计。高斯 Fourier 磨光子把 $H^t$ 连续映到任意 $H^q$，在 $q <= t$ 时为压缩并强收敛到恒等，且与微分及 Bessel 乘子交换；相应的 Friedrichs 交换子关于磨光参数一致有界，并给出输运算子的分部积分公式：当 $r > 3/2$，$u in H^r$，$v in H^1$ 时，

$ chevron.l u partial_x v, v chevron.r_(H^0) = - frac(1, 2 T) integral_0^T (partial_x u)(x) v(x)^2 dif x $

最后考虑 $d$ 维周期盒 $Omega = product_j (a_j, b_j)$，边长 $L_j = b_j - a_j$，频率向量 $xi(k) = (2 pi k_j / L_j)_j$。空间 $H^s(Omega)$ 由满足 $sum_k (1 + norm(xi(k))^2)^s abs(c_k)^2 < infinity$ 的系数序列构成；它与加权序列空间 $ell^2$ 等距同构，$H^0$ 与 $L^2(Omega)$ 等距同构，并满足 Parseval 恒等式。当 $s > d/2$ 时，系数绝对可和，级数逐点无条件收敛到一个连续函数并满足 $abs(u(x)) <= C_(s,L) norm(u)$，此时 $H^s$ 是 Banach 代数；当 $s > d/2 + m$ 时合成函数属于 $C^m$。实值子空间由共轭不变的元素组成，零均值元素与关于各坐标的奇偶子空间都是闭的。Fourier 乘子、偏导数、Laplacian 及其逆、Riesz 变换与 Leray 投影都是连续算子，并成立 Helmholtz–Hodge 分解。谱投影 $P_N$ 在每个 $H^s$ 中强收敛，且当 $r <= s$ 时

$ norm(u - P_N u)_(H^r) <= (L_max / pi)^(s - r) N^(-(s - r)) norm(u - P_N u)_(H^s) $

Hilbert 尺度上的算子插值给出精确界 $norm(T) <= M_0^(1 - theta) M_1^theta$。自由 Schrödinger 群 $e^(i t Delta)$ 酉且强连续，生成元为 $-i(-Delta)$；Duhamel 积分连续依赖于时间，解的每个 Fourier 系数满足相应的标量常微分方程。$s > d/2$ 时奇次幂非线性在 $H^s$ 与 $L^2$ 中局部 Lipschitz，Volterra–Grönwall 不等式给出先验估计。

#theorem[Rellich–Kondrachov 紧性][设 $r < s$。则包含映射 $H^s(Omega) -> H^r(Omega)$ 是紧算子；特别地，$H^s$ 中闭球的像在 $H^r$ 中相对紧。]

#proof[先作有限频率截断，此时值域有限维且像有界；当 $r < s$ 时高频尾部由 $H^s$ 范数控制而一致地小，再作对角线选取即得。]

== 周期 Sobolev 空间、分片链式法则与平面各向异性嵌入

设 $L > 0$。连续的 $L$-周期实函数可以提升为圆周 $bb(R) slash L bb(Z)$ 上的连续函数，并进而视为圆周上的 $L^2$ 函数；提升后的内积与范数平方分别等于 $integral_0^L f(x) g(x) dif x$ 与 $integral_0^L f(x)^2 dif x$。圆周上的实 $L^2$ 空间实线性等距地嵌入共轭对称的复 Fourier 系数空间，取实部的收缩是它的逆。

#definition[实周期 Sobolev 空间][设 $u$ 为圆周上的实 $L^2$ 函数，$hat(u)(n)$ 为其第 $n$ 个复 Fourier 系数。称 $u$ 属于 $H^m_"per"([0, L])$，若
$ sum_(n in bb(Z)) lr((frac(2 pi n, L)))^(2 m) abs(hat(u)(n))^2 < infinity $,
并赋予由该级数给出的 Hilbert 范数。]

对 $j <= m$，$j$ 阶周期分布导数是从 $H^m_"per"([0, L])$ 到圆周上 $L^2$ 的连续线性映射；阶数下降的包含 $H^(m_2)_"per" arrow.r.hook H^(m_1)_"per"$（$m_1 <= m_2$）连续，且 $H^0_"per"$ 与 $L^2$ 等距同构。

#theorem[周期嵌入、紧性与椭圆正则性][若 $m >= 1$，则 $H^m_"per"([0, L])$ 的每个元素有唯一的连续 $L$-周期代表。包含映射 $H^1_"per"([0, L]) arrow.r.hook C$ 与 $H^1_"per"([0, L]) arrow.r.hook L^2$ 都是紧算子；有界序列有子列在 $H^1_"per"$ 中弱收敛、在连续函数中一致收敛、在 $L^2$ 中强收敛。若连续周期函数 $Q$ 与 $f$ 给定，则 $-u'' + Q u = f$ 的每个弱解 $u in H^2_"per"([0, L])$ 有 $C^2$ 周期代表，逐点满足该方程。]

#proof[把函数展开成 Fourier 级数，连续代表与紧性由一维 Sobolev 嵌入和 Rellich–Kondrachov 定理给出；$H^2_"per"$ 中的弱解化为常微分方程的弱解，再由经典正则性得到 $C^2$ 代表。]

此外，取模 $u |-> abs(u)$ 是 $H^1_"per"$ 上的压缩，且不增大导数的 $L^2$ 范数；区间 $lr([a, b])$（$b - a <= L$）上两端为零的 $C^1$ 函数可以延拓为 $H^1_"per"$ 的元素。

再看有限维实赋范空间 $E$ 的开集 $Omega$ 上的 Lipschitz 映射。若 $u$ 的 Lipschitz 常数为 $K$，则它的 Fréchet 导数就是弱导数，且 $norm(D u(x)) <= K$。当 $Omega$ 有界时，$u$ 在每个 $W^(1,p)(Omega)$（$1 <= p <= infinity$）中有唯一的代表，其弱梯度几乎处处等于 $D u$ 的 Riesz 对偶，范数几乎处处不超过 $K$；欧氏空间值映射按坐标分解后，各分量满足同样结论。

#theorem[Murat–Trombetti 分片 $C^1$ 链式法则][设 $u : E -> F$ 在开集 $Omega$ 上 Lipschitz，$G$ 在 $u(Omega)$ 上 Lipschitz，且 $G$ 在 $P subset W$ 上与开集 $W$ 上的 $C^1$ 函数 $tilde(G)$ 一致。则复合 $G compose u$ 的弱导数在 $u^(-1)(P)$ 上几乎处处等于 $D tilde(G)(u(x)) compose D u(x)$。若 $(P_i)$ 是覆盖 $u(Omega)$ 的有限两两不交族，则梯度等于各片上公式之和；特别地 $norm(nabla (G compose u)) <= L_G K_u$ 几乎处处。]

#proof[在 $u^(-1)(P)$ 上用 Rademacher 定理与可微点处的经典链式法则，再用 Lipschitz 函数的弱导数刻画把逐点等式搬到 $W^(1,p)$ 中；有限分片情形把各片公式相加即可。]

取 $u(x) = x_0$、$G(t) = max(t, 0)$，得单位圆盘上铰链函数的梯度为 $1_(x_0 > 0) e_0$ 几乎处处；二维接缝映射 $x |-> (x_0, x_0 + max(x_1, 0))$ 与 $y |-> max(y_0, y_1)$ 的复合给出向量值见证。反之，$1_(x_0 >= 0)$ 在任何 $W^(1,p)$ 中都没有代表，$sqrt(abs(x_0))$ 既不属于 $W^(1,2)$ 也不属于 $W^(1,infinity)$。

在柱体 $(a, b) times Omega$ 上，若 $partial_t u = v$ 且 $nabla v_s = g_s$ 几乎处处，则 Fubini 型交换给出 $nabla u_t (x) = nabla u_a (x) + integral_a^t g(s, x) dif s$，且曲线 $t |-> u_t$ 在 $W^(1,infinity)(Omega)$ 中 Lipschitz；逐点可微加导数切片一致 Lipschitz 则给出 $C^1(lr([a, b]), C(X, F))$ 正则性。

现在转向平面。设 $cal(E)$ 为使 $u$、$u_x$、$D_x^(-1) u_y$ 均属于 $L^2(bb(R)^2)$ 的函数构成的 Hilbert 空间，并记齐次能量 $E_0(u) = norm(u_x)_2^2 + norm(D_x^(-1) u_y)_2^2$，则 $norm(u)^2 = norm(u)_2^2 + E_0(u)$。每个 $u in cal(E)$ 复化后属于 $H^(1/2)(bb(R)^2)$，其 Bessel 势范数不超过 $sqrt(2) norm(u)$。

#theorem[各向异性嵌入与 $L^q$ 估计][设 $D(xi) = 1 + (2 pi xi_0)^2 + (xi_1 / xi_0)^2$，并令 $m_0 = D^(-1)$、$m_1 = (-2 pi upright(i) xi_0)/D$、$m_2 = (xi_1 / xi_0)/D$。则 $m_0$ 对 $0 <= beta <= 2/3$ 满足 Lizorkin 符号界，因而对 $1 < r <= s$ 且 $1/r - 1/s <= 2/3$ 是有界 $(L^r, L^s)$ Fourier 乘子；特别地 $m_0, m_1, m_2$ 是有界 $(L^2, L^6)$ 乘子。于是 $cal(E)$ 连续嵌入每个 $L^q(bb(R)^2)$（$2 <= q <= 6$），并且存在 $S > 0$ 使 $norm(u)_(L^6) <= S sqrt(E_0(u))$。]

#proof[符号 $m_0$ 在 $xi_0 != 0$ 处光滑且一致有界，按各向异性伸缩分解区域后逐片估计即可得到 Lizorkin 界；乘子有界性给出 $L^6$ 嵌入，插值给出 $2 <= q <= 6$ 的全部指数，齐次情形由伸缩与极限取得。]

各向异性伸缩把 $u$ 变为 $e^t u(e^(2/3 t) x, e^(4/3 t) y)$，并使 $E_0$ 乘以 $e^(4/3 t)$；结合插值得到 Gagliardo–Nirenberg 型不等式，其指数为 $beta = 3/2 - 3/q$。分数阶 Lions 消失引理说明：在 $L^2$、$L^p$（$p > 2$）与 $H^s$（$s > 0$）中一致有界且局部 $L^2$ 质量一致消失的序列强收敛于零，而平移紧支光滑函数表明消失假设不可去。局部紧性给出 $cal(E)$ 中有界序列在有界可测集上 $L^r$ 强收敛的子列（$1 <= r < 4$）；若再 $L^6$ 有界，则可提升到 $1 <= r < 6$，并得到几乎处处收敛的对角子列。

设 $f$ 连续且 $abs(f(t)) <= C(abs(t)^(q-1) + abs(t)^(p-1))$，$2 < q <= p < 6$。则 $f(u) v$ 可积，泛函 $v |-> integral f(u) v$ 连续；右端 $g = (1 + lambda) u + f(u)$ 的低幅部分属于 $L^2$、高幅部分属于 $L^(6/5)$，弱解满足 $u = T_(m_0)(g_2) + T_(m_0)(g_"high")$ 几乎处处，进而自举得到 $u in W^((2,1))_2(bb(R)^2) inter C_0(bb(R)^2) inter L^infinity(bb(R)^2)$，并逐点满足 $-u_(x x) + D_x^(-2) u_(y y) - lambda u = f(u)$。

对 $c_1, c_2 in bb(R)$，令 $J(u) = 1/2 E_0(u) - integral (c_1/q abs(u)^q + c_2/p abs(u)^p)$。$J$ 在 $cal(E)$ 上 $C^1$ 且平移不变，逃逸平移下函数弱收敛于零；有界 Palais–Smale 序列模平移有 profile 分解，Brezis–Lieb 分裂给出能量与导数的分解。

#theorem[Pohozaev 恒等式与不存在性][设 $u$ 为 $-u_(x x) + D_x^(-2) u_(y y) - lambda u = f(u)$ 的弱解，其中 $f(t) = c abs(t)^(p-2) t$，$2 < p < 6$。则
$ frac(2, 3) E_0(u) = c frac(p - 2, p) integral_(bb(R)^2) abs(u)^p dif z $,
且 $(p - 6) E_0(u) = 3(p - 2) lambda norm(u)_2^2$。因此当 $c > 0$ 且 $lambda >= 0$ 时没有非平凡弱解，散焦情形 $c <= 0$ 亦然。]

#proof[对弱解作各向异性伸缩并在 $t = 0$ 处求导，得到作用量恒等式；与能量恒等式相减即得 Pohozaev 恒等式，幂次非线性时化为上述显式关系，符号相反的两边迫使 $u = 0$。]

== 模常数的 Sobolev 商空间与尖锐 Sobolev 不等式

设 $E$ 为有限维实内积空间，$Omega subset E$ 为开集，$mu$ 为 $E$ 上的加性 Haar 测度，$1 <= p <= infinity$，并设 $mu(Omega) < infinity$。记 $W^(1,p)(Omega, mu)$ 为 $Omega$ 上的一阶 Sobolev 空间，其元素 $u$ 带有弱梯度 $nabla u in L^p(Omega, mu; E)$。对 $u in W^(1,p)(Omega, mu)$ 记其域平均为 $m(u) = frac(1, mu(Omega)) integral_Omega u dif mu$。

#definition[零均值分解][设 $0 < mu(Omega) < infinity$。常值函数构成 $W^(1,p)(Omega, mu)$ 的闭子空间 $cal(C)$，它与闭子空间 $cal(Z) = lr(\{ u in W^(1,p)(Omega, mu) | m(u) = 0 \})$ 给出拓扑直和分解 $W^(1,p)(Omega, mu) = cal(C) plus.o cal(Z)$。弱梯度在商上下降为连续线性算子 $overline(nabla) : W^(1,p)(Omega, mu) slash cal(C) -> L^p(Omega, mu; E)$，其算子范数不超过 $1$，而商范数满足 $norm([u]) = inf_(c in bb(R)) norm(u - c)$。]

若 $Omega$ 预连通，则 $cal(C)$ 恰为弱梯度的核，从而 $overline(nabla)$ 为单射。取 $p = 2$ 时，$cal(Z)$ 是 $cal(C)$ 在 $H^1(Omega, mu)$ 中的正交补，向 $cal(C)$ 的正交投影就是取域平均，于是商范数有精确表达式 $norm([u]) = norm(u - m(u))$，并有相应的勾股分解。

#theorem[商 Poincaré 不等式][设 $Omega$ 预连通，$mu(Omega) < infinity$，且取值映射 $W^(1,p)(Omega, mu) -> L^p(Omega, mu)$ 为紧算子。则梯度算子的值域在 $L^p(Omega, mu; E)$ 中闭，并且存在 $c > 0$，使得对一切 $u in cal(Z)$ 有 $c norm(u) <= norm(nabla u)$，对一切商类 $q$ 有 $c norm(q) <= norm(overline(nabla) q)$。]

#proof[紧性保证梯度算子的值域闭；再对与 $ker nabla$ 不相交的闭子空间应用 Peetre 强制性引理，即得所需的 $c$。]

在有界 Lipschitz 域、有界开凸集以及开球上，取值映射由 Rellich–Kondrachov 定理是紧的；这种紧性在 Haar 测度之间以及沿仿射等距变换保持。因此零均值 Poincaré–Wirtinger 不等式 $norm(u - m(u))_(L^p) <= C norm(nabla u)_(L^p)$ 在这些区域上成立，且常数可以显式给出：凸域上可取 $frac(mu(B(0,1)) "diam"(Omega)^(n+1), mu(Omega))$，球 $B(c, R)$ 上可取 $2^(n+1) R$。零均值 Dirichlet 型在上述区域上强制，故 Neumann 问题 $-Delta u = T$ 在 $H^1(Omega, mu)$ 中可解当且仅当 $T(1) = 0$，并且在给定均值的条件下解唯一。三个假设都不可去：不连通的有界开集上强制性失效，整条直线上没有 Poincaré 不等式，而不去掉非零常数时球上也不可能有 $c norm(u) <= norm(nabla u)$。

以下设 $1 < p < n$，临界指数为 $p^* = frac(n p, n - p)$，它满足 $frac(1, p^*) + frac(1, n) = frac(1, p)$。

#definition[Talenti 极值函数与尖锐常数][径向函数 $w_(n,p)(r) = lr((1 + r^(p/(p-1)))^(-(n-p)/p))$ 乘以由 Beta 函数给出的归一化常数后记为 $U_(n,p)(y) = kappa_(n,p) w_(n,p)(norm(y))$；其平移伸缩族为 $U_(n,p; c, lambda, y_0)(y) = c lambda^(-(n-p)/p) U_(n,p)(lambda^(-1)(y - y_0))$。尖锐欧氏 $W^(1,p)$ Sobolev 常数为
$S_(n,p) = frac(p - 1, n - p) lr((frac(n - p, n(p - 1)))^(1/p)) lr((abs(S^(n-1)) frac(p - 1, p) op("B")(frac(n(p - 1), p), frac(n, p))))^(-1/n)$。]

当 $1 < p$ 时 $U_(n,p)$ 在全空间上属于 $C^1$，其导数有显式表达。当 $1 < p < n$ 时有归一化 $integral U_(n,p)^(p^*) = 1$ 与能量恒等式 $integral norm(nabla U_(n,p))^p = S_(n,p)^(-p)$，这两个量在泡族上关于伸缩不变；此外还有逐点梯度界 $norm(D U(y)) <= frac(n - p, p - 1) frac(U(y), norm(y - y_0))$。

#theorem[尖锐欧氏 Sobolev 不等式][设 $1 < p < n$。对一切 $u in D_0^(1,p)(bb(R)^n)$，有
$lr((integral_(bb(R)^n) abs(u)^(p^*) dif y)^((n - p)/n)) <= S_(n,p)^p integral_(bb(R)^n) norm(nabla u)^p dif y$。]

#proof[采用质量输运方法。先用 McCann 单调重排（不需有限二阶矩）把问题化为两个绝对连续概率测度之间的最优输运；再对凸势沿正交坐标作 Alexandrov 迹分部积分，并配合单调整合分部积分。Hessian 与恒等成比例的刚性以及光滑紧支逼近把等号情形归到 Talenti 泡，标定恒等式给出常数 $S_(n,p)$。]

常数 $S_(N,p)$ 关于 $p$ 在 $(1, N)$ 上连续，且当 $p -> 2^+$ 时 $S_(N,p)^(-p) -> S_(N,2)^(-2)$。对 $N >= 3$ 有精确求值
$S_(N,2)^(-2) = N(N - 2) pi lr((frac(Gamma(N/2), Gamma(N)))^(2/N))$，
特别地 $S_(3,2)^(-2) = 3 lr((pi/2)^(4/3))$，$S_(4,2)^(-2) = frac(8 pi, sqrt(6))$，并且有线性下界 $pi (N - 2) < S_(N,2)^(-2)$ 与 $2N - 1 < S_(N,2)^(-2)$。

对非负紧支的 $K$-Lipschitz 函数 $u$，其 Schwarz 对称递减重排 $u^*$ 保持紧支与各 $L^p$ 范数，径向截面仍是非增的 $K$-Lipschitz 函数。$W^(1,2)$ 的 Pólya–Szegő 不等式断言 $integral norm(nabla u^*)^2 <= integral norm(nabla u)^2$；结合极坐标积分公式与一维的 Bliss–Talenti 尖锐径向不等式，即得欧氏 $p = 2$ 情形的尖锐常数。

在闭黎曼流形 $(M, g)$ 上，$H^1(M)$ 的弱梯度范数、梯度能量测度以及乘以光滑函数的算子都有良好定义。Dirichlet 能量弱下半连续，有界序列有弱收敛子列，取值映射 $H^1(M) -> L^2(M)$ 是紧算子，而零 Dirichlet 能量意味着函数为常数。与光滑 Lipschitz 函数的复合、正负部以及 Moser 截断幂函数都落在 $H^1(M)$ 中，并满足相应的能量控制，例如 $D(u_+, u_+) + D(u_-, u_-) <= D(u, u)$。

最后设 $n > 2$，$p_n = frac(2n, n - 2)$，考虑单位圆球面 $S^n$。赤道立体投影的逆 $Phi : bb(R)^n -> S^n$ 把体积元拉回为 $lr((2/(1 + norm(y)^2))^n) dif y$，并把球面梯度共形地拉回。相应地，$H^1(S^d)$ 与齐次空间 $D_0^(1,2)(bb(R)^d)$ 之间有线性同构，能量恒等式为 $norm(Phi^* F)^2 = D(F, F) + frac(d(d - 2), 4) norm(F)_(L^2)^2$，而临界 $L^(p_d)$ 积分在拉回下不变。Aubin–Talenti 泡在 $D_0^(1,2)(bb(R)^d)$ 中满足弱方程 $lr(chevron.l f, U_(t,b) chevron.r) = frac(d(d - 2), 4) integral f U_(t,b)^(p_d - 1)$，其临界质量为 $abs(S^d)$。球谐分解则把 $H^1(S^d)$ 与 $L^2$ 的标准谱分解联系起来。

#theorem[球面上的尖锐 Sobolev 不等式][设 $n > 2$，$u$ 为 $S^n$ 上的 $C^1$ 函数。则
$frac(n(n - 2), 4) abs(S^n)^(2/n) lr((integral_(S^n) abs(u)^(p_n) dif V)^(2/p_n)) <= integral_(S^n) lr((norm(nabla u)^2 + frac(n(n - 2), 4) u^2)) dif V$。
对归一化概率测度 $mu$ 而言，等价地有 $lr((integral abs(u)^(p_n) dif mu)^(1/p_n))^2 <= integral u^2 dif mu + frac(4, n(n - 2)) integral norm(nabla u)^2 dif mu$；常值函数取等。]

#proof[把 $u$ 沿立体投影拉回并乘以标准泡，用截断函数逼近，再由 $bb(R)^n$ 上的尖锐不等式与共形能量恒等式取极限。]

同一条不等式对 $H^1(S^n)$ 中的函数也成立，此时 $H^1(S^n) subset L^(p_n)$，而临界范数在 $H^1(S^n)$ 上连续。

== 临界 Sobolev 不等式的尖锐稳定性

设 $1 < p < n$，$p^* = n p / (n - p)$ 为 Sobolev 共轭指数，$S_(n,p)$ 为 $bb(R)^n$ 上临界 Sobolev 不等式 $norm(u)_(L^(p^*)) <= S_(n,p) norm(nabla u)_(L^p)$ 的最佳常数，$D^{1,p}_0(bb(R)^n)$ 为光滑紧支函数按梯度 $L^p$ 范数完备化所得的齐次 Sobolev 空间。本节刻画该不等式在 Talenti 极值函数处的二阶稳定性：线性化算子在余切方向上具有严格谱隙，而这一谱隙由一维 Jacobi 权上的 Poincaré 不等式精确控制。

#definition[Jacobi 权与 Talenti 剖面][
对 $a > 0$、$b > 0$，称 $w_(a,b)(t) = t^(a-1)(1-t)^(b-1)$（$0 < t < 1$）为一维 Jacobi 权。Talenti 剖面指
$ V(y) = kappa_(n,p) lr((1 + norm(y)^(p/(p-1))))^(-(n-p)/p), $
其中 $kappa_(n,p) > 0$ 的选取使 $integral_(bb(R)^n) V^(p^*) = 1$，于是 $integral_(bb(R)^n) norm(nabla V)^p = S_(n,p)^(-p)$。其振幅模式 $V$、伸缩模式 $((n-p)/p) V + norm(y) V'(norm(y))$ 以及 $n$ 个平移模式 $-V'(norm(y)) y_i / norm(y)$ 张成 $(n+2)$ 维切空间。
]

#lemma[Jacobi 权上的 Poincaré 不等式与第二特征值谱隙][
设 $1 < a$、$1 < b$，则存在显式正数 $c_(a,b)$，使对 $(0,1)$ 上的 $C^1$ 函数 $G$，只要 $integral_0^1 w_(a,b) G^2 < infinity$、$integral_0^1 w_(a+1,b+1) G'^2 < infinity$ 且 $integral_0^1 w_(a,b) G = 0$，就有
$ c_(a,b) integral_0^1 w_(a,b) G^2 <= integral_0^1 w_(a+1,b+1) G'^2. $
若 $0 < a$、$0 < b$ 且 $G$ 还与 $a - (a+b) t$ 在 $L^2(w_(a,b))$ 中正交，则
$ (a + b + c_(a+1,b+1)) integral_0^1 w_(a,b) G^2 <= integral_0^1 w_(a+1,b+1) G'^2. $
]
#proof[在 $(0,1/2]$ 与 $[1/2,1)$ 上分别作加权 Hardy 估计，边界项由 $G$ 的加权可积性消去，两段相加即得第一式并给出只依赖 $a,b$ 的显式常数。第二式中常数与一次函数张成一阶特征空间，将其正交补代入第一式即得所需的严格间隙。]

径向化还需要球面工具。对 $d$ 次齐次多项式 $P$，球面切梯度为 $nabla_S P(u) = nabla P(u) - d P(u) u$（$u in S^(n-1)$），它恒切于球面；若 $P$、$Q$ 为 $d$ 次调和齐次多项式，则
$ integral_(S^(n-1)) chevron.l nabla_S P, nabla_S Q chevron.r = d(d+n-2) integral_(S^(n-1)) P Q, $
而不同次数的球谐函数的切梯度彼此 $L^2$ 正交。这些恒等式由球面 Green 公式与径向求导得到。

#proposition[$p$ 次幂的尖锐 Taylor 估计][
设 $E$ 为实内积空间，$1 < p$，$J_p(a) = norm(a)^(p-2) a$。当 $1 < p <= 2$ 时，对任意 $a,b in E$ 有
$ norm(a+b)^p <= norm(a)^p + p chevron.l J_p(a), b chevron.r + (3^p + p 2^(p-1)) norm(b)^p. $
当 $2 <= p$ 时有更精细的上界
$ norm(a+b)^p <= norm(a)^p + p chevron.l J_p(a), b chevron.r + p(p-1) 2^(p-3) (norm(a)^(p-2) norm(b)^2 + norm(b)^p), $
并且存在只依赖 $p$ 的 $c_p > 0$，使
$ norm(a)^p + p chevron.l J_p(a), b chevron.r + c_p (norm(a)^(p-2) norm(b)^2 + norm(b)^p) <= norm(a+b)^p. $
]
#proof[在 $a != 0$ 处作二阶展开，二次变分为 $Q_p(a,b) = (p/2) norm(a)^(p-2) (norm(b)^2 + (p-2) chevron.l a, b chevron.r^2 / norm(a)^2)$，它与 $norm(a)^(p-2) norm(b)^2$ 双向可比，正交方向与平行方向分别达到两个极端常数；余项用准三角幂不等式控制。]

#theorem[Talenti 剖面处线性化算子的严格谱隙][
设 $1 < p < n$，$e_r = y / norm(y)$，并记
$ Q(v) = integral_(bb(R)^n) abs(V'(norm(y)))^(p-2) (norm(nabla v)^2 + (p-2) chevron.l nabla v, e_r chevron.r^2) dif y, quad M(v) = S_(n,p)^(-p) integral_(bb(R)^n) V^(p^*-2) v^2 dif y. $
则存在显式常数 $Lambda_(n,p) > p^* - 1$，使对任意 $v in C_c^1(bb(R)^n)$，若 $Q(v) < infinity$ 且 $v$ 在 $L^2(V^(p^*-2))$ 中与上述 $(n+2)$ 个切模式正交，则
$ Lambda_(n,p) M(v) <= Q(v). $
当 $2 <= p < n$ 时不必另加 $Q(v)$ 有限的假设。等价地，$p$ 次幂的二阶变分满足
$ (p/2) Lambda_(n,p) M(v) <= integral_(bb(R)^n) Q_p(nabla V(y), nabla v(y)) dif y. $
]
#proof[将 $v$ 按球谐函数分解，$Q$ 与 $M$ 逐扇区对角化。$ell = 0$ 扇区经变量替换 $t = norm(y)^(p/(p-1)) / (1 + norm(y)^(p/(p-1)))$ 化为权为 $w_(a,b)$ 的 Jacobi 问题，其中 $a = n(p-1)/p + 1$、$b = n/p + 1$，正交条件恰好排除常数与一阶特征函数，故由第二特征值谱隙得到严格间隙；$ell = 1$ 扇区用以 $-V'$ 为基态的 Picone 分解处理；$ell >= 2$ 扇区由角向特征值与权比较直接得到。三个扇区取最小值即得结论。]

$V$ 可由光滑紧支函数在 $L^(p^*)$ 与梯度 $L^p$ 中同时逼近，因而确定 $D^{1,p}_0(bb(R)^n)$ 中的元素，并满足弱 Euler–Lagrange 恒等式：对任意 $v in D^{1,p}_0(bb(R)^n)$，
$ integral_(bb(R)^n) chevron.l J_p(nabla V), nabla v chevron.r dif y = S_(n,p)^(-p) integral_(bb(R)^n) V^(p^*-1) v dif y. $
在 $2n/(n+2) < p < n$ 的范围内，它与谱隙结合给出非线性余项估计：梯度 Taylor 余项逐点非负，其积分等于 $norm(V+v)^p - S_(n,p)^(-p) - p S_(n,p)^(-p) integral V^(p^*-1) v$，且有形如 $c norm(v)^(max(2,p))$ 的全局下界；临界 $L^(p^*)$ 范数下的 Taylor 上界可带任意小的系数 $epsilon$。于是，由 $V$ 经平移、伸缩与数乘得到的 $(n+2)$ 参数泡族在 $V$ 附近有局部正交投影，相应变分泛函在其中唯一地取到严格全局极小。

#corollary[线性化 Yamabe 算子的核][
设 $n >= 3$，$U$ 为 $p = 2$ 时的 Talenti 剖面。则 $phi in D^{1,2}_0(bb(R)^n)$ 满足
$ integral chevron.l nabla phi, nabla v chevron.r = (2^* - 1) S_(n,2)^(-2) integral U^(2^*-2) phi v quad (v in D^{1,2}_0(bb(R)^n)) $
当且仅当 $phi$ 属于由伸缩模式与 $n$ 个平移模式张成的 $(n+1)$ 维空间；这些模式非零，且在加权 $L^2(U^(2^*-2))$ 中两两正交。
]
#proof[对 $V$ 的参数求导即得各切模式满足线性化方程，正交性由奇偶性得到。反向包含由 $p = 2$ 时的谱隙给出：若 $phi$ 与切空间正交，则 $Q(phi) = (2^*-1) M(phi)$ 与 $Lambda_(n,2) M(phi) <= Q(phi)$ 迫使 $M(phi) = 0$。]

== 一阶 Sobolev 空间的格运算、迹算子与加权不等式

设 $E$ 为有限维实内积空间，$Omega subset E$ 为开集，$mu$ 为 $E$ 上的加法 Haar 测度。对 $1 <= p < infinity$，以 $W^(1,p)(Omega, mu)$ 记一阶弱 Sobolev 空间，其元素由函数值与弱梯度 $nabla u$ 几乎处处确定。以下格运算无需假设 $Omega$ 测度有限或边界正则。

#definition[格运算][对 $u, v in W^(1,p)(Omega, mu)$，逐点定义正部 $u^+ = max(u, 0)$、负部 $u^- = (-u)^+$、模 $abs(u) = u^+ + u^-$、逐点最大 $max(u, v) = v + (u - v)^+$ 以及逐点最小。这些运算都仍在 $W^(1,p)(Omega, mu)$ 中。]

#theorem[格运算的性质][取模保持 $W^(1,p)$ 范数，且 $norm(nabla abs(u)) = norm(nabla u)$ 几乎处处成立。对任意 $u, v$ 有能量恒等式
$ norm(max(u, v))^p + norm(min(u, v))^p = norm(u)^p + norm(v)^p. $
取正部、取负部、取模与取逐点最大均关于 $W^(1,p)$ 范数连续。]

#proof[把逐点公式代入弱导数的定义，并用截断函数逼近；几乎处处等式由阶梯函数逼近得到，范数连续性则由能量恒等式与紧性推出。]

截断是把格运算用于非线性复合的桥梁。设 $a <= 0 <= b$，令 $T_(a, b)(u) = min(max(u, a), b)$。更一般地，对以原点为锚的角样条
$ G(t) = G_0(t) + sum_i c_i max(t - a_i, 0) + sum_j d_j max(-t - b_j, 0), $
其中 $G_0$ 光滑、导数有界且 $G_0(0) = 0$，可以在 $W^(1,p)$ 中定义复合 $G(u)$。

#theorem[截断与角样条复合][几乎处处有 $nabla T_(a, b)(u) = nabla u$ 于 $lr(\{a < u < b\})$ 上，在其外为零；角样条复合的弱梯度由 $G'(u) nabla u$ 给出，并在水平集 $lr(\{u = a_i\})$ 上几乎处处为零。截断是 $W^(1,p)$ 范数收缩且连续，并且当 $k -> infinity$ 时 $T_(-k, k)(u) -> u$。这些运算都保持零边界子空间。]

#proof[对阶梯函数验证链式法则，再用格运算的连续性与稠密性取极限；$T_(-k, k)(u) -> u$ 由单调逼近与控制收敛得到。]

下面转向边界迹。设 $H$ 为半空间，$Omega subset bb(R)^m$ 为有界 Lipschitz 区域，$partial Omega$ 上赋曲面测度 $sigma$，以 $gamma u$ 记 $u$ 的边界迹。

#theorem[乘法迹不等式][设 $1 < p < infinity$。对半空间上的 $u in W^(1,p)(H)$，
$ norm(gamma u)_(L^p(partial H)) <= p^(1 / p) norm(u)_(L^p(H))^(1 - 1 / p) norm(nabla u)_(L^p(H))^(1 / p). $
对 $K$-Lipschitz 上图区域，常数换成 $(p (1 + K))^(1 / p)$；在有界 Lipschitz 区域上存在只依赖区域的常数 $C$ 使
$ norm(gamma u)_(L^p(partial Omega)) <= C norm(u)_(L^p(Omega))^(1 - 1 / p) norm(u)_(W^(1,p)(Omega))^(1 / p). $
]

#proof[先由带参数的加权 Young 迹不等式
$ norm(gamma u)_(L^p(partial H))^p <= epsilon^(-1) (p - 1) norm(u)_(L^p(H))^p + epsilon^(p - 1) norm(nabla u)_(L^p(H))^p $
出发，对 $epsilon$ 取最优值即得半空间情形；经局部坐标变换与单位分解搬到 Lipschitz 区域。]

#theorem[次临界迹算子的紧性][设 $1 < p < infinity$，$1 <= q < infinity$，且 $m / p < (m - 1) / q + 1$。则存在紧算子 $gamma_q : W^(1,p)(Omega) -> L^q(partial Omega, sigma)$，它与通常的 $L^p$ 迹在 $partial Omega$ 上几乎处处一致；若 $u$ 在 $overline(Omega)$ 上连续，则 $gamma_q u$ 等于 $u$ 在边界上的限制。]

#proof[乘法迹不等式先给出 $L^p$ 迹算子的紧性，再由 $L^p$ 插值与区域内部的 Rellich–Kondrachov 紧嵌入延拓到次临界指数 $q$。]

向量值情形按分量构造。设 $N in bb(N)$，以 $W^(1,p)(Omega; bb(R)^N)$ 记各分量 $W^(1,p)(Omega, mu)$ 的 $ell^2$ 乘积，以 $W_0^(1,p)(Omega; bb(R)^N)$ 记各分量都属于标量零边界空间的闭子空间；局部空间 $W_"loc"^(1,p)(Omega; bb(R)^N)$ 则由“在每个相对紧开子集上属于 $W^(1,p)$”刻画，光滑向量场均属于其中。

#theorem[向量值 Poincaré 不等式与自反性][设 $1 < p < infinity$。空间 $W^(1,p)(Omega; bb(R)^N)$ 自反，因而每个有界序列有弱收敛子列，且零边界的仿射 Dirichlet 子空间弱序列闭。若 $Omega subset B(c, R)$，则每个分量满足 $norm(u_alpha)_(L^p) <= 2 R norm(nabla u_alpha)_(L^p)$，从而 $norm(u) <= sqrt(N) (2 R + 1) norm(nabla u)$；对一般有界区域存在只依赖区域的常数 $C$ 使 $norm(u) <= C norm(nabla u)$ 对一切 $u in W_0^(1,p)(Omega; bb(R)^N)$ 成立。特别地，弱梯度为零的零边界函数恒为零。]

#proof[逐分量应用标量 Poincaré 不等式并对 $ell^2$ 乘积求和；自反性由 Milman–Pettis 定理给出。]

最后考虑带指数权的估计。对 $rho in bb(R)$，令
$ norm(f)_(rho) = sup_(t >= 0) e^(rho t) abs(f(t)), $
并称 $f$ 属于 $cal(E)_rho$，若 $t |-> e^(rho t) f(t)$ 属于 $W^(1, infinity)(0, infinity)$；整体线上的版本用权 $e^(rho abs(x))$。此类函数有连续代表，当 $rho > 0$ 时还属于 $L^1$ 与 $L^2$。

#theorem[Laplace 变换的衰减][设 $f in cal(E)_rho$，记 $hat(f)(z) = integral_0^infinity e^(-z t) f(t) dif t$。则 $hat(f)$ 在半平面 $lr(\{ z in bb(C) | -rho < "Re" z \})$ 上全纯，且
$ norm(hat(f)(z)) <= norm(f)_(rho) / ("Re" z + rho). $
若弱导数满足 $e^(rho t) abs(f'(t))$ 有界，则分部积分给出 $norm(hat(f)(z)) <= C / norm(z)$；其导数在任意严格较小的速率 $rho' < rho$ 下满足同型衰减。]

#proof[逐点加权估计保证积分在右半平面内闭一致收敛，从而可在积分号下求导；$1 / norm(z)$ 型估计由分部积分与权在严格小速率下的增长余量得到。]

自相关也保持这一结构：若 $0 < rho$ 且 $q in cal(E)_rho$，则对每个 $rho_1 < rho$，自相关 $t |-> integral q(x + t) q(x) dif x$ 属于半直线上的 $cal(E)_(rho_1)$，而临界速率 $rho_1 = rho$ 处有反例；例如 $x |-> e^(-abs(x))$ 属于 $cal(E)_1$，而常函数不属于半直线上的 $cal(E)_1$。

对有界区间 $[a, b]$ 上的 Borel 测度 $mu, nu$、权 $w$ 与 Young 函数 $Phi$，定义 Poincaré 核
$ K_x(y) = nu([a, x]) chi_([x, b])(y) - nu([x, b]) chi_([a, x])(y). $
当 $p = 1$ 时，加权 Orlicz–Poincaré 常数由 $K_x$ 的 Luxemburg 范数与 $w(x)$ 之比在 $(a, b)$ 上的上确界给出；当 $p > 1$ 时，由两侧 Muckenhoupt–Hardy 型积分给出充分性常数 $K_(p, Phi)$ 与必要性常数 $tilde(K)_(p, Phi)$。

#theorem[一维加权 Orlicz–Poincaré 不等式][设 $Phi$ 可逆且次乘性，$t |-> Phi(t^(1 / p))$ 在 $[0, infinity)$ 上凸，且 $K_(p, Phi) < infinity$。则对 $[a, b]$ 上每个 Lipschitz 函数 $f$，
$ norm(f - frac(1, nu([a, b])) integral_([a, b]) f dif nu)_(L^Phi(mu_(lr([a, b])))) <= K_(p, Phi) norm(f')_(L^p((a, b), w dif x)). $
反之，若该不等式以常数 $C$ 成立，则 $tilde(K)_(p, Phi) <= 2 C$，特别地 $tilde(K)_(p, Phi) < infinity$。]

#proof[充分性基于核的积分表示
$ f(y) - frac(1, nu([a, b])) integral_([a, b]) f dif nu = frac(1, nu([a, b])) integral_((a, b)) K_x(y) f'(x) dif x $
以及 $p = 1$ 时对核范数取上确界、$p > 1$ 时对两侧分别使用 Muckenhoupt–Hardy 不等式；必要性则用阶梯函数逼近核，并借助反射 $t |-> a + b - t$ 把右端估计化为左端估计。]

在次乘性假设下恒有 $tilde(K)_(p, Phi) <= K_(p, Phi)$，对幂型 Young 函数两者相等；该假设不可去掉，取 $Phi(t) = t^2 / 2$ 限制在 $[0, 1]$ 上时不等式反向。

== 带权 Sobolev 空间与开立方体上的加权 Poincaré–Sobolev 不等式

设 $E$ 为有限维实内积空间，$Omega subset E$ 为开集。给定可测函数 $w : E -> bb(R)$，以 $w$ 为密度定义测度 $w dif x$。由 Cauchy–Schwarz 不等式，$L^2(Omega, w dif x)$ 连续嵌入 $L^1_"loc"(Omega)$，故带权平方可积函数局部可积，弱导数的定义因而有意义。

#definition[带权与局部一阶 Sobolev 空间][
称 $u$ 属于 $H^1(Omega, w dif x)$，若 $u in L^2(Omega, w dif x)$ 且存在 $g in L^2(Omega, w dif x; E)$，使得对每个方向 $v in E$，函数 $lr(chevron.l g(x), v chevron.r)$ 是 $u$ 沿 $v$ 的分布导数。更一般地，$u in W^(1,p)_"loc"(Omega)$ 是指 $u in L^p_"loc"(Omega)$ 且其弱梯度 $g$ 属于 $L^p_"loc"(Omega; E)$；这样的 $g$ 几乎处处唯一，记作 $nabla u$。有限个点可以挖去而不影响局部理论：在奇点附近满足相应可积性的局部弱可微函数，其弱梯度可延拓到整个 $Omega$。空间 $H^1(Omega, w dif x)$ 是带权一阶 Sobolev 射流空间的闭子空间，因而是完备的 Hilbert 空间；当 $w = 1$ 时它与通常的 $H^1(Omega)$ 等距同构。
]

#lemma[截断、截割与地面态桥接][
设 $w$ 可测且几乎处处为正，并设 $a <= 0 <= b$。则映射 $u mapsto max(a, min(b, u(x)))$ 保持 $H^1(bb(R)^n, w dif x)$，其弱梯度在 $lr(\{ x | a < u(x) < b \})$ 上等于 $nabla u$，在此集之外为零。乘以值与梯度均有界的光滑截割函数同样保持该空间。因此有界紧支函数在 $H^1(bb(R)^n, w dif x)$ 中按范数稠密，并由此得到局部带权 Hardy 型可积性。此外存在以 $sqrt(w)$ 为权的地面态桥接，把全空间上的 $H^1(bb(R)^n, w dif x)$ 连续地送入通常的 $W^(1,2)(bb(R)^n)$。
]

#proposition[非倍增的 Besicovitch 弱型不等式][
设 $nu$ 为 $bb(R)^n$ 上的 Radon 测度，$M_nu$ 为相应的中心极大函数。则存在只依赖维数的常数 $C$，使得对任意 $lambda > 0$ 与 $f in L^1(nu)$ 有
$ nu(lr(\{ x | M_nu f(x) > lambda \})) <= frac(C, lambda) integral abs(f) dif nu . $
同一估计对限制在任意可测集上的局部化版本成立，全程不需要倍增性假设。相反，非中心极大函数在一般非倍增测度下不满足弱 $(1,1)$ 型估计。
]

以下记 $nu$ 为 Lebesgue 测度。对中心 $c$ 与半边长 $R > 0$，开立方体
$ Q(c, R) = lr(\{ x | forall i, abs(x_i - c_i) < R \}) $
是凸集，体积为 $(2R)^n$，并且
$ B(c, R) subset Q(c, R) subset B(c, sqrt(n) R), quad op("diam") Q(c, R) <= 2 sqrt(n) R . $
对 $r >= 1$，权的 Muckenhoupt 特征量统一记作 $lr([w])_(A_r)$：$r = 1$ 时取 $A_1$ 特征量，$r > 1$ 时取通常的 $A_r$ 特征量。以立方体或以球定义的两种特征量彼此可比，且沿坐标等同拉回权保持 $A_r$ 条件。其关键推论是开立方体上的带权—无权 Hölder 比较：若 $1 <= r <= p$ 且 $w in A_r(bb(R)^n)$，则对任意可测函数 $f$ 有
$ frac(1, nu(Q)) integral_Q abs(f) dif x <= lr([w])_(A_r)^(frac(1, p)) lr(( frac(1, w(Q)) integral_Q abs(f)^p w(x) dif x ))^(frac(1, p)) . $

#theorem[Sobolev 次表示][
设 $1 <= p < infinity$，$Omega subset bb(R)^n$ 为有界凸开集，$S subset Omega$ 可测且 $nu(S) > 0$，$u in W^(1,p)(Omega)$。则对几乎处处的 $x in Omega$ 有
$ abs(u(x) - frac(1, nu(S)) integral_S u(y) dif y) <= frac((op("diam") Omega)^n, n nu(S)) integral_Omega frac(abs(nabla u(y)), abs(x - y)^(n - 1)) dif y . $
在开立方体上，经尺度变换后右端化为半边长与 $nabla u$ 的平均之积，常数只依赖维数。
]

#proof[
先用局部测试函数逼近把表示式推广到一般的 $W^(1,p)$ 函数，再取凸集的穷竭以去掉边界的光滑性限制；立方体情形由尺度变换直接得到。
]

同一部分还给出 Lorentz 泛函的层蛋糕恒等式：对 $0 < p, q < infinity$ 与非负可测函数 $f$，
$ integral f(x)^q dif x = q integral_0^infinity t^(q - 1) nu(lr(\{ x | f(x) > t \})) dif t . $

#theorem[开立方体上的加权弱型 Riesz 位势不等式][
设 $n >= 1$，$0 < alpha < n$，$1 <= p < frac(n, alpha)$，$1 <= r <= p$，$frac(1, p) - frac(1, q_r) = frac(alpha, n r)$，$w in A_r(bb(R)^n)$，$Q = Q(c, R)$ 为开立方体，$mu_w$ 为 $w dif x$ 在 $Q$ 上的归一化概率测度。则存在只依赖 $n$、$alpha$、$p$、$r$ 与 $lr([w])_(A_r)$ 的常数 $C$，使得对一切 $t > 0$ 与 $u in L^p(Q, mu_w)$ 有
$ mu_w(lr(\{ x in Q | I_alpha u(x) > t \})) <= C lr(( frac(1, t) integral_Q abs(u(y)) dif mu_w(y) ))^(q_r) , $
其中 $I_alpha u(x) = integral_Q frac(abs(u(y)), abs(x - y)^(n - alpha)) dif mu_w(y)$。
]

#proof[
用 Besicovitch 覆盖把水平集分解为互不相交的立方体，在每个立方体上用次表示与带权—无权 Hölder 比较控制位势的局部贡献，再对水平集作层蛋糕分解合并各项。
]

上述弱型估计借助二进分层截断升级为强型估计。对 $0 <= a <= b$，水平层截断 $(u - a)^+ - (u - b)^+$ 属于 $W^(1,p)$ 并保持零迹；把它与正部分解及层蛋糕恒等式结合，得到开立方体上 Lorentz 空间 $L^(q,p)$ 与强 $L^q$ 的两种截断升级。

#theorem[开立方体上的加权 Poincaré–Sobolev 不等式][
设 $n >= 1$，$1 <= p < n$，$1 <= r <= p$，$frac(1, p) - frac(1, q_r) = frac(1, n r)$，$w in A_r(bb(R)^n)$，$Q = Q(c, R)$，$mu_w$ 为 $w dif x$ 在 $Q$ 上的归一化概率测度。则存在只依赖 $n$、$p$、$r$ 与 $lr([w])_(A_r)$ 的常数 $C$，使得对一切 $u in W^(1,p)(Q)$ 有
$ norm(u - u_Q)_(L^(q_r)(Q, mu_w)) <= C R norm(nabla u)_(L^p(Q, mu_w)), $
其中 $u_Q$ 是 $u$ 关于 $mu_w$ 的平均；同一估计对 Lorentz 范数 $L^(q_r, p)(Q, mu_w)$ 也成立。
]

#proof[
对截断后的函数应用弱型 Riesz 位势估计与截断升级，再令截断层趋于无穷并取极限。
]

估计中减去平均值是必要的：在 $Q(0,1)$ 上，常值函数 $u = 1$ 的弱梯度为零而 $L^q$ 范数为正，故不存在控制 $norm(u)_(L^q)$ 的同类不等式。反之，坐标投影 $u(x) = x_0$ 在 $Q(0,1)$ 上的 $L^q$ 振荡与 $L^p$ 梯度平均都严格为正，说明所得估计非空。

== Air 函数、Bessel 函数与超几何级数

Air 函数由微分方程 $w''(z) = z w(z)$ 刻画。记 $"Ai"$ 与 $"Bi"$ 为其第一、第二类标准解，二者在整个复平面上全纯并满足 Schwarz 反射原理，在实轴上取实值。

#theorem[Air 方程的解空间][在实轴上有 Wronskian 恒等式
$ "Ai"(x) "Bi"'(x) - "Ai"'(x) "Bi"(x) = pi^(-1) $。
于是 $"Ai"$ 与 $"Bi"$ 线性无关且没有公共零点；二次可微函数 $y : bb(R) -> bb(R)$ 满足 $y''(x) = x y(x)$，当且仅当存在唯一的一对实数 $c_1, c_2$ 使 $y = c_1 "Ai" + c_2 "Bi"$。]

#proof[由处处收敛的 Maclaurin 级数逐项微分得到微分方程；Wronskian 的常值性是二阶线性方程的 Abel–Liouville 恒等式，再代入 $"Ai"(0) = 3^(-2/3) / Gamma(2/3)$ 与 $"Ai"'(0) = -3^(-1/3) / Gamma(1/3)$ 定出常数。]

正半轴上 Air 函数由修正 Bessel 函数表示为 $"Ai"(x) = frac(1, pi) sqrt(x/3) K_(1/3)(frac(2, 3) x^(3/2))$（$x > 0$），负半轴上则由 $J_(-1/3)$ 与 $J_(1/3)$ 线性表出。由此可知 $"Ai"$ 在 $[0, infinity)$ 上严格正且严格递减，并且对任意 $gamma > 0$ 存在常数 $C$ 使 $abs("Ai"(t)) <= C e^(-gamma t)$（$t >= 0$）；负半轴上 $"Ai"$ 无限次变号，它与其导数的零点严格交错。积分方面，$"Ai"$ 在实轴上一致有界，
$ integral_(-infinity)^(infinity) "Ai"(x) dif x = 1 $，
且对 $s > 0$ 有 $ integral_(-infinity)^(infinity) e^(s x) "Ai"(x) dif x = e^(s^3/3) $。

#theorem[Bessel 函数的表示与恒等式][第一类 Bessel 函数 $J_nu$ 满足微分方程
$ z^2 J_nu''(z) + z J_nu'(z) + (z^2 - nu^2) J_nu(z) = 0 $；
整数阶时在实轴上有 Bessel 积分表示 $J_n(x) = frac(1, pi) integral_0^pi cos(x sin theta - n theta) dif theta$、Neumann 恒等式 $sum_(n in bb(Z)) J_n(x)^2 = 1$ 与 Jacobi–Anger 展开 $sum_(n in bb(Z)) J_n(z) e^(i n theta) = e^(i z sin theta)$；当 $nu > -1/2$、$x > 0$ 时还有 Poisson 积分表示与界 $abs(J_nu(x)) <= (x/2)^nu / Gamma(nu + 1)$。]

#proof[微分方程由幂级数逐项微分得到；生成函数 $exp(frac(z, 2)(t - t^(-1))) = sum_(n in bb(Z)) J_n(z) t^n$ 分别按 $t$ 与角度参数展开，即给出 Jacobi–Anger 展开与 Neumann 恒等式。]

渐近方面，存在常数 $C$ 使 $abs(J_nu(x)) <= C x^(-1/2)$（$x >= 1$），且 $x^(-nu) J_nu(x) -> (2^nu Gamma(nu + 1))^(-1)$（$x -> 0^+$）；修正 Bessel 函数满足 $e^z K_mu(z) -> 0$（$z -> infinity$）与 $K_0(z) + log(z/2) -> -gamma$（$z -> 0^+$）。在负半轴上，Air 函数有振荡渐近
$ abs("Ai"(-x) - pi^(-1/2) x^(-1/4) cos(frac(2, 3) x^(3/2) - frac(pi, 4))) <= C x^(-7/4) $（$x >= 1$）。
这些估计表明 $"Ai"$ 与其导数不可能同时为零。

各向同性随机场中出现的零阶 Bessel 相关核为 $K_(i j) = J_0(omega (t_i - t_j))$，其中 $omega$ 为频率参数。由 Jacobi–Anger 展开可知矩阵 $(K_(i j))$ 实对称、对角元恒为 $1$、元素绝对值不超过 $1$，并且半正定：它是函数 $theta mapsto e^(i omega t_i sin theta)$ 的 Gram 矩阵。两个时刻重合时该矩阵奇异，说明结论不能加强为正定。

二元超几何级数中，Appell 的 $F_2$ 由二重级数定义，在 $norm(x) + norm(y) < 1$ 上绝对收敛，并可逐次求和化为 Gauss 超几何函数；上参数为负整数时级数截断为有限和。

#theorem[Horn 收敛定理][若 $c_1, c_2 in.not -bb(N)$ 且 $sqrt(abs(xi_1)) + sqrt(abs(xi_2)) < 1$，则定义 $F_4(a_1, a_2; c_1, c_2; xi_1, xi_2)$ 的二重级数绝对收敛；反之，对 $xi_1, xi_2 >= 0$，若点严格位于闭区域 $sqrt(xi_1) + sqrt(xi_2) <= 1$ 之外，则该级数发散。]

#proof[收敛性由通项的 Gamma 商表示与二项型系数估计得到；发散性取参数全为 $1$ 的特例，由比值判别法给出。]

#theorem[Barnes 第一引理][设复数 $a, b, c, d$ 的实部均为正，则
$ integral_(-infinity)^(infinity) Gamma(a + i x) Gamma(b + i x) Gamma(c - i x) Gamma(d - i x) dif x = 2 pi frac(Gamma(a + c) Gamma(a + d) Gamma(b + c) Gamma(b + d), Gamma(a + b + c + d)) $。]

#proof[将四个 Gamma 因子写成 Mellin 积分并交换积分次序，对竖直方向应用 Mellin–Parseval 对偶，最后用 Euler 的第二类 Beta 积分求值。]

反正切的高阶导数是有理函数：存在次数为 $m - 1$ 的多项式 $P_m$，使 $frac(upright("d")^m, upright("d") t^m) op("arctan") t = frac(P_m(t), (1 + t^2)^m)$（$m >= 1$），并有界 $abs(frac(upright("d")^m, upright("d") t^m) op("arctan") t) <= frac((m - 1)!, (sqrt(1 + t^2))^m)$；对 $t mapsto (1 + t^2)^(-1)$ 的 $n$ 阶导数有统一界 $n!$，偶数阶时在原点取等。其积分函数 $"Ti"_2(x) = integral_0^x frac(op("arctan") t, t) dif t$ 为奇函数，满足 $"Ti"_2(1) = G_"Cat"$ 以及反演关系 $"Ti"_2(r) - "Ti"_2(r^(-1)) = frac(pi, 2) log r$（$r > 0$）。

BBP 型级数 $sum_(k >= 0) b^(-k) sum_(j = 1)^n frac(A_j, (k n + j)^d)$ 在 $abs(b) > 1$ 时绝对收敛，并对系数向量线性；取底数 $16$ 与适当系数即得 $pi$ 的 Bailey–Borwein–Plouffe 公式。

实 Barnes $G$ 函数满足 $G(z + 1) = Gamma(z) G(z)$ 与 $G(1) = 1$，在 $(0, infinity)$ 上为正，零点恰为非正整数，且 $G(n + 1) = product_(k = 0)^(n - 1) k!$；$log G(z + 1)$ 的渐近展开以 $zeta'(-1)$ 为常数项。特殊值如 $log frac(G(3/4), G(1/4)) = frac(3, 4) log Gamma(1/4) - frac(1, 4) log Gamma(3/4) + frac(G_"Cat", 2 pi)$，而 $log G(1/3)$ 可用 Gieseking 常数 $3 Lambda(pi/3)$ 表出。

反正弦平方在 $[-1, 1]$ 上有 Maclaurin 展开
$ op("arcsin")^2 x = sum_(n = 0)^(infinity) frac(2^(2 n + 1), (n + 1)^2 binom(2 n + 2, n + 1)) x^(2 n + 2) $，
其系数满足两项递推 $(2 n + 4)(2 n + 3) c_(n + 1) = 4 (n + 1)^2 c_n$；在 $x = 1/2$ 处取值给出 $sum_(n = 0)^(infinity) frac(1, (n + 1)^2 binom(2 n + 2, n + 1)) = pi^2 / 18$。反正切整数幂的 Milgram 级数为
$ op("arctan")^p x = frac(p!, 2^p) sum_(n = 0)^(infinity) frac((-1)^n t_n(p - 1), n + p / 2) x^(2 n + p) $（$abs(x) < 1$，$p >= 1$），
其中常数 $t_k(n)$ 由递推 $t_k(0) = 1$、$t_k(n + 1) = sum_(m = 0)^k frac(t_m(n), m + (n + 1)/2)$ 确定；该级数在端点 $x = plus.minus 1$ 仍收敛，在 $abs(x) > 1$ 发散。

设 $Q(n, x)$ 为整数形状参数 $n >= 1$ 的正则化上不完全 Gamma 函数，$eta_n = (n!)^(-1/n)$。

#theorem[Alzer 双侧不等式][对任意整数 $n >= 1$ 与 $x >= 0$，
$ 1 - (1 - e^(-x))^n <= Q(n, x) <= 1 - (1 - e^(-eta_n x))^n $。]

#proof[在 Poisson 上尾和上分别比较被求和的各项，用 $eta_n^n = (n!)^(-1)$ 与 $eta_n < 1$（$n >= 2$）控制指数因子的伸缩；$n = 1$ 时两端都等于 $e^(-x)$。]

下不完全 Gamma 函数的幂级数延拓为 $gamma(s, x) = x^s sum_(k = 0)^(infinity) frac((-x)^k, k! (s + k))$（$x > 0$，$s$ 避开非正整数），它满足递推 $gamma(s + 1, x) = s gamma(s, x) - x^s e^(-x)$、导数公式 $frac(upright("d"), upright("d") x) gamma(s, x) = x^(s - 1) e^(-x)$ 以及补余关系 $gamma(s, x) + Gamma(s, x) = Gamma(s)$。

截断的对称 Beta 核的 Fourier 变换由 Bessel 函数给出：当 $a, beta, lambda > 0$ 时，
$ integral_(-a)^a (a^2 - x^2)^(beta - 1) e^(i lambda x) dif x = sqrt(pi) Gamma(beta) (frac(2 a, lambda))^(beta - 1/2) J_(beta - 1/2)(a lambda) $。
反双曲函数中，$op("arcosh") x = log(x + sqrt(x^2 - 1))$ 是 $cosh$ 从 $[0, infinity)$ 到 $[1, infinity)$ 的保序同胚的逆，$op("arcoth") x = op("artanh") x^(-1)$（$abs(x) > 1$）；比值函数 $q(x) = x / op("arsinh") x$（在 $0$ 处取 $1$）为偶函数，在 $[0, infinity)$ 上连续且严格递增，并满足 $q(x) >= 1$。

== 特殊函数：贝塞尔函数、欧拉积分与多重对数

第一类贝塞尔函数 $J_nu$ 由整因子给出：$J_nu(r) = (r/2)^nu Phi_nu(r^2)$，其中 $Phi_nu$ 是由正则化超几何级数给出的实解析整函数。于是 $J_nu$ 在正半轴上光滑，$sqrt(r) J_nu(r)$ 满足 Liouville 标准形方程，并在每个长为 $sqrt(2) pi$ 的区间上由 Sturm–Picone 比较发生振荡。第二类贝塞尔函数 $Y_nu$ 在正半轴上同样光滑，与 $J_nu$ 满足 Lommel 关系 $J_nu(x) Y_(nu+1)(x) - J_(nu+1)(x) Y_nu(x) = -2/(pi x)$，且满足同一 Bessel 方程。记 $D$ 为对自变量的求导。

#definition[正零点与规范整因子][
对 $nu > -1$，把 $J_nu$ 的正零点递增排列为 $j_(nu,1) < j_(nu,2) < dots$。规范整函数 $F_nu(w) = "Gamma"(nu+1) Phi_nu(w)$ 满足 $F_nu(0) = 1$ 与
$ w D^2 F_nu(w) + (nu+1) D F_nu(w) + frac(1, 4) F_nu(w) = 0 $。
]

#theorem[零点的交错、界与渐近][
设 $nu > -1$。正零点皆为单零点，$j_(nu,m) -> infinity$，且相邻阶的零点严格交错：$j_(nu,m) < j_(nu+1,m) < j_(nu,m+1)$。记 $beta_(nu,m) = (m + nu/2 - 1/4) pi$，则存在 $C >= 0$ 使 $abs(j_(nu,m) - beta_(nu,m)) <= C/m$，特别地 $j_(nu,m)/(m pi) -> 1$ 且相邻零点间距趋于 $pi$。此外
$ sqrt((m - 1/4)^2 + nu^2) <= j_(nu,m), quad j_(nu,1)^2 < 2 (nu+1)(nu+3), quad j_(nu,m+1) - j_(nu,m) >= pi quad (nu >= 1/2) $。
]

#proof[
比较定理给出零点的存在性、间隔下界以及 $j_(nu,m) -> infinity$；升降阶递推给出交错；首零点的上界来自加权 Rayleigh 商与 Picone 微分不等式；渐近式由相位展开得到。
]

零点理论进一步给出精确的乘法结构。

#theorem[Hadamard 乘积与 Rayleigh 和][
设 $nu > -1$。$F_nu$ 的增长阶不超过 $1/2$，其零点恰为 $j_(nu,k+1)^2$（$k >= 0$）且全为单零点，并且
$ F_nu(w) = product_(k=0)^infinity lr(( 1 - frac(w, j_(nu,k+1)^2) )) $。
在零点之外 $frac(D F_nu, F_nu)(w) = - sum_(k=0)^infinity frac(1, j_(nu,k+1)^2 - w)$。若 $sigma_n(nu) = sum_(k=0)^infinity j_(nu,k+1)^(-2n)$，则 $sigma_1(nu) = frac(1, 4(nu+1))$，$sigma_2(nu) = frac(1, 16 (nu+1)^2 (nu+2))$，且对 $n >= 2$ 有
$ sigma_n(nu) = frac(1, n + nu) sum_(m=1)^(n-1) sigma_m(nu) sigma_(n-m)(nu) $。
]

#proof[
增长阶估计保证零点平方的倒数幂级数收敛，于是 Hadamard 因子分解给出零亏格乘积；对数求导后比较原点处的幂级数系数，即得各 Rayleigh 和及其递推。
]

令 $g_nu(t) = 2^(-nu) Phi_nu(t^2)$，它是 $bb(R)$ 上的光滑函数，在正半轴上等于 $t^(-nu) J_nu(t)$。分部积分给出径向能量恒等式
$ integral_0^s (D g_nu(t))^2 t^(2nu+1) dif t = integral_0^s J_nu(t)^2 t dif t - s J_nu(s) J_(nu+1)(s) $。
由于 $J_nu$ 在 $(0, j_(nu,1))$ 上为正而 $J_(nu+1)$ 在 $[0, j_(nu,1)]$ 上非负，得到 Filonov–Bessel 不等式 $integral_0^s (D g_nu(t))^2 t^(2nu+1) dif t <= integral_0^s J_nu(t)^2 t dif t$（$0 <= s <= j_(nu,1)$），并在 $s = j_(nu,1)$ 取等；越过首零点后该不等式失效。特别地 $2 < j_(0,1) < 5/2$，且 $j_(0,1)$ 是所有自然数阶正零点中的最小者。

#theorem[Watson 最速下降积分与 Kapteyn 界][
设 $0 < rho <= 1$，并令
$ Psi(theta.alt, rho) = log frac(theta.alt + sqrt(theta.alt^2 - rho^2 (sin theta.alt)^2), rho sin theta.alt) - frac(cos theta.alt, sin theta.alt) sqrt(theta.alt^2 - rho^2 (sin theta.alt)^2) $，
$ Psi_0(rho) = "arcosh"(rho^(-1)) - sqrt(1 - rho^2) $。
则对整数 $n >= 1$ 有
$ J_n(n rho) = frac(1, pi) integral_0^pi exp(-n Psi(theta.alt, rho)) dif theta.alt $；
对任意整数 $n != 0$ 与 $abs(x) <= abs(n)$ 有 $abs(J_n(x)) <= exp(-abs(n) Psi_0(abs(x)/abs(n)))$。
]

#proof[
指数 $Psi$ 关于 $theta.alt$ 严格递增、关于 $rho$ 严格递减，且当 $theta.alt -> 0^+$ 时趋于 $Psi_0(rho)$。把 $J_n$ 的积分表示写成鞍点形式即得第一式，再对被积函数逐点估计得到 Kapteyn 界。
]

于是 $J_n(n rho) < exp(-n Psi_0(rho))$，并且 $J_n(n rho) < 1/2$ 对 $n >= 1$、$0 < rho <= 1$ 一致成立；固定 $x$ 时 $abs(J_n(x)) -> 0$（$abs(n) -> infinity$）。此外，对 $mu >= -1/2$ 与 $x > 0$ 有 $abs(J_mu(x)) <= (x/2)^mu / "Gamma"(mu+1)$；存在绝对常数 $C$ 使 $abs(J_nu(x)) <= C nu^(-1/3)$（$nu >= 1$）以及 $abs(J_nu(x)) <= C (x^2 - nu^2)^(-1/4)$（$1 <= nu < x$）。Sonin–Pólya 型估计给出 $abs(Y_nu(x)) <= C x^(-1/2)$（$x >= 1$）与 $c x^(-1) <= J_nu(x)^2 + Y_nu(x)^2 <= C x^(-1)$。乘积与卷积方面有 Watson 乘积公式
$ J_alpha(z) J_beta(z) = frac(2, pi) integral_0^(pi/2) J_(alpha+beta)(2 z cos theta) cos((alpha - beta) theta) dif theta $
与 Kapteyn 卷积 $integral_0^t J_1(tau) sin(t - tau) dif tau = sin t - t J_0(t)$。线性相位圆积分给出 $frac(1, 2 pi) integral_(-pi)^pi exp(a cos x + b sin x) dif x = I_0(sqrt(a^2 + b^2))$；移位 Bessel–Fourier 级数绝对收敛，在 $xi = 0$ 时化为 Jacobi–Anger 恒等式 $sum_(n in bb(Z)) e^(i n alpha) i^(-abs(n)) J_(abs(n))(z) = exp(-i z cos alpha)$。

#theorem[Cauchy–Beta 积分与 Borwein 积分][
若 $op("Re")(s_1 + s_2) < -1$，则
$ integral_(-infinity)^infinity (1 + i t)^(s_1) (1 - i t)^(s_2) dif t = frac(pi 2^(s_1 + s_2 + 2) "Gamma"(-s_1 - s_2 - 1), "Gamma"(-s_1) "Gamma"(-s_2)) $。
对 $op("Re") a > -1$ 有
$ integral_(-pi/2)^(pi/2) (cos theta)^a e^(i b theta) dif theta = frac(pi 2^(-a) "Gamma"(a + 1), "Gamma"((a + b)/2 + 1) "Gamma"((a - b)/2 + 1)) $。
又设 $a_1, dots, a_n > 0$，对 $sigma in lr(\{ plus.minus 1 \})^n$ 记 $lambda_sigma = sum_(j=1)^n sigma_j a_j$、$epsilon_sigma = product_(j=1)^n sigma_j$，则
$ lim_(R -> infinity) integral_(-R)^R product_(j=1)^n "sinc"(a_j x) dif x = frac(pi, 2^(n-1) (n-1)! product_(j=1)^n a_j) sum_(lambda_sigma > 0) epsilon_sigma lambda_sigma^(n-1) $。
]

#proof[
Cauchy–Beta 积分由标准代换归结为 Beta 函数。Borwein 积分先把正弦乘积展开为带符号的指数和，再用半圆围道把留数集中到原点；低于 $n-1$ 次的带符号幂和因翻转任一坐标而消失。
]

相应的秩一 Cauchy–Beta 核 $c(z, nu) = frac(pi 2^(2 - 2z) "Gamma"(2z - 1), "Gamma"(z + nu) "Gamma"(z - nu))$ 在 $op("Re") z > 1/2$ 时具有全直线积分表示与 $(0, 1)$ 上的 Mellin–Chebyshev 表示，$nu = 0$ 时由 Legendre 倍元公式化为 $sqrt(pi) "Gamma"(z - 1/2)/"Gamma"(z)$。欧拉 Beta 函数则由无穷乘积给出：
$ B(x, y) = frac(x + y, x y) product_(k=1)^infinity frac(1 + (x + y)/k, (1 + x/k)(1 + y/k)) $，
其中参数不取非正整数且 $x + y != 0$；倍元公式与去点乘积是其特例。其参数导数由双伽马函数表示：$frac(partial, partial x) log B(x, y) = psi(x) - psi(x + y)$，$psi^((1))(x) > 1/x$，且 $psi(2x) = frac(1, 2) (psi(x) + psi(x + 1/2)) + log 2$。对数矩积分 $integral_0^1 t^(p-1) log(1 - t) dif t = -frac(psi(p + 1) + gamma, p)$ 及其二次、移位变体同样由 $psi$ 与 $psi^((1))$ 给出。

#corollary[多重对数、Clausen 函数与 Catalan 常数][
实权多对数在 $y < 1$ 时由 $op("Li")_s(y) = frac(y, "Gamma"(s)) integral_0^infinity frac(x^(s-1), e^x - y) dif x$ 给出，在 $(-1, 1)$ 上等于 Dirichlet 级数 $sum_(n=0)^infinity y^(n+1)/(n+1)^s$；当 $s > 1$ 时 $op("Li")_s(1) = zeta(s)$，且 $y D op("Li")_s(y) = op("Li")_(s-1)(y)$。多重 Clausen 函数按权的奇偶取 $op("Li")_s(e^(i theta))$ 的虚部或实部。二阶 Clausen 函数满足 $op("Cl")_2(pi/2) = G$，其中 $G = sum_(n=0)^infinity frac((-1)^n, (2n+1)^2)$，并且
$ sum_(j=0)^(m-1) op("Cl")_2(theta + frac(2 pi j, m)) = frac(1, m) op("Cl")_2(m theta) $。
]

Catalan 常数还满足 $psi^((1))(1/4) - psi^((1))(3/4) = 16 G$ 与 $integral_0^1 frac(- log x, x^2 + 1) dif x = integral_0^1 frac(arctan x, x) dif x = G$。其余专题沿同一精神展开：Chebyshev 多项式满足无除法导数递推 $n frac(d, dif x) T_(n+2) - (n+2) frac(d, dif x) T_n = 2 n (n+2) T_(n+1)$，单位圆盘上的 Herglotz–Schwarz 矩恒等式把边界数据 $T_k$ 映为 $i zeta^k$；规范中心二项式系数 $c_m = binom(2m, m)/4^m$ 严格递减，满足 Wallis 界 $frac(1, 2 sqrt(m)) <= c_m <= frac(1, sqrt(2m+1))$，而 $sum_(m=0)^infinity abs(binom(1/2, m)) = 2$；左 Caputo 分数阶导数在 $0 < alpha < 1$ 时满足 Alikhanov–Luchko 极值不等式，阶数趋于整数 $m$ 时收敛到 $m$ 阶导数；双合流 Heun 级数在 $alpha + n + 1 != 0$ 时为整函数并解
$ z D^2 H + (1 + alpha - beta z - 2 z^2) D H + lr(( (gamma - alpha - 2) z - frac(delta + (1 + alpha) beta, 2) )) H = 0 $，
在 $beta = delta = 0$ 时退化为 Kummer 函数；以 2 为底的迭代指数塔与其迭代对数在阈值之上互为反函数。

== 特殊函数选讲：连续性、渐近与椭圆函数

设 $f : bb(R) -> bb(R)$ 是 Thomae 函数：它在既约分数 $p/q$（$q>0$）处取 $f(p/q) = 1/q$，在无理点取 $0$。

#theorem[连续性与不可微性][函数 $f$ 满足 $0 <= f <= 1$；它在 $x$ 处连续当且仅当 $x$ 为无理数，并且它在 $bb(R)$ 上处处不可微。]

#proof[在无理点附近，分母不超过给定上界的有理数只有有限个，它们与该点的距离有正下界；在有理点，趋近它的无理数列使函数值恒为 $0$，而分母有界的既约分数却使函数值不趋于 $0$。不可微性则由有理点处无界的差商与无理点处的振动对比得到。]

与之相映的是 Weierstrass 余弦级数：对 $abs(a) < 1$ 与任意 $b$，
$ W_(a,b)(x) = sum_(n=0)^infinity a^n cos(b^n pi x) $
由 Weierstrass 判别法在 $bb(R)$ 上一致收敛，故处处连续且 $abs(W_(a,b)(x)) <= 1/(1-abs(a))$；若 $b$ 为奇自然数、$0<a<1$ 且 $a b > 1 + 3 pi / 2$，则它在每一点都不可微。

正弦与余弦的 Maclaurin 截断多项式给出交错界。例如当 $k$ 为偶数、$0 <= t$ 且 $t^2 <= (2k+2)(2k+3)$ 时，
$ sum_(i<k) (-1)^i t^(2i+1)/(2i+1)! <= sin t, $
奇数项截断给出反向的严格不等式，余弦的情形及其变体同理。正切的 Maclaurin 系数可写成
$ c_n = 2(2^(2n+2)-1)/pi^(2n+2) "zeta"(2n+2) = (-1)^n B_(2n+2) (16^(n+1)-4^(n+1))/(2n+2)!, $
它们恒为正并满足 $c_n <= 4/3 (2/pi)^(2n)$；正切级数的收敛半径恰为 $pi/2$，而余切与正弦平方倒数的有理部分在 $0<abs(x)<2pi$ 上有相应的 Bernoulli 展开。归一化的正切基数函数 $"tanc"(z) = tan z / z$ 在每个不含极点的分支区间上严格单调，并在每个非零分支上取遍全体实数，因而有连续的分支反函数。

另一类结果是带奇异性的积分。经典的 Dirichlet 积分给出
$ integral_0^infinity sin(k x)/k dif k = pi/2 op("sgn")(x), $
而绕 $k=K$（$K>0$）的 Cauchy 主值满足
$ op("pv") integral_0^infinity (k sin(k x))/(k^2-K^2) dif k = pi/2 cos(K x) op("sgn")(x), quad op("pv") integral_0^infinity cos(alpha k)/(k^2-K^2) dif k = -(pi sin(alpha K))/(2K) op("sgn")(alpha). $
证明的要点是把奇核的奇点 $k=K$ 平移到原点，使两支平移核在 $k=0$ 处的奇性相互抵消，从而归结为 Dirichlet 积分；偶次极点则没有主值。

对 $s, x in bb(R)$ 记上不完全 Gamma 函数为 $"Gamma"(s,x) = integral_(max(x,0))^infinity t^(s-1) e^(-t) dif t$，并在 $s>0$ 时令 $Q(s,x) = "Gamma"(s,x)/"Gamma"(s)$。

#theorem[互补关系、递推与导数][设 $s>0$，则对一切 $x in bb(R)$ 有 $gamma(s,x) + "Gamma"(s,x) = "Gamma"(s)$，从而 $P(s,x)+Q(s,x)=1$；当 $x>=0$ 时 $"Gamma"(s+1,x) = s "Gamma"(s,x) + x^s e^(-x)$。对任意实 $s$ 与 $x>0$，$x |-> "Gamma"(s,x)$ 可微，导数为 $-x^(s-1)e^(-x)$；且对 $c>0$、$a>=0$ 有 $integral_a^infinity t^(s-1)e^(-c t) dif t = c^(-s)"Gamma"(s, c a)$。]

#proof[对定义式分部积分即得递推与 Laplace 尾积分，导数公式由对积分下限求导得到。]

复 Gamma 函数在竖直线上的行为由精确恒等式 $abs(b) abs("Gamma"(b i))^2 = pi / sinh(pi abs(b))$（$b != 0$）控制；当 $abs(b) -> infinity$ 时，对每个实 $a$ 有
$ abs("Gamma"(a+b i)) / (sqrt(2 pi) abs(b)^(a-1/2) e^(-pi abs(b)/2)) -> 1, $
从而 Gamma 商满足 $abs("Gamma"(a_1+b i)/"Gamma"(a_2+b i)) / abs(b)^(a_1-a_2) -> 1$，并在任意紧竖直带上有统一的双边比较界。又当 $op("Re") a > 0$、$op("Re") b > 0$ 时，
$ integral_(-infinity)^infinity "Gamma"(a+x i)"Gamma"(b-x i) dif x = 2 pi "Gamma"(a+b)/2^(a+b). $
Watson 的 Gamma 比函数 $chi(p) = sqrt(pi) "Gamma"(p/2+1)/"Gamma"((p+1)/2)$ 在 $(-1,infinity)$ 上严格递增，并在 $p>0$ 时满足 $sqrt(pi/2 (p+1/2)) < chi(p) < sqrt(pi/2 (p+2/pi))$；结合 Euler 的三角 Beta 积分
$ integral_0^(pi/2) sin^alpha theta cos^beta theta dif theta = "Gamma"((alpha+1)/2)"Gamma"((beta+1)/2)/(2"Gamma"((alpha+beta+2)/2)) $
可得正弦幂积分的精确值 $q integral_0^(pi/2) sin^(q-1) alpha dif alpha = chi(q)$。

#definition[椭圆函数][设 $Lambda = bb(Z) omega_1 + bb(Z) omega_2$ 是复平面中的格。若 $f$ 在 $bb(C)$ 上亚纯且以 $Lambda$ 的每个元素为周期，则称 $f$ 为 $Lambda$-椭圆函数。]

#theorem[表示定理][整的椭圆函数必为常数。每个偶椭圆函数都是 $"wp"(z)$ 的有理函数，而任意椭圆函数可唯一地写成 $R_1("wp"(z)) + "wp"'(z) R_2("wp"(z))$，其中 $R_1, R_2$ 为有理函数。]

三个半周期 $omega_1/2$、$omega_2/2$、$(omega_1+omega_2)/2$ 是 $"wp"'$ 模格的全部零点，其像 $e_1,e_2,e_3$ 给出分解
$ 4X^3 - g_2 X - g_3 = 4(X-e_1)(X-e_2)(X-e_3), $
并满足 $e_1+e_2+e_3=0$ 与 $g_2^3-27g_3^2 = 16((e_1-e_2)(e_2-e_3)(e_3-e_1))^2$。在双纽线格 $bb(Z)+bb(Z)i$ 上有 $g_3=0$，其 $j$ 不变量为 $1728$。Weierstrass 的 $"sigma"$ 函数可写成半格上的标准乘积
$ "sigma"(z) = z product_(l in Lambda^+) (1 - z^2/l^2) exp(z^2/l^2) = z product_(l in Lambda without {0}) (1 - z/l) exp(z/l + z^2/(2l^2)); $
它是奇整函数，零点恰为格点，在格点之外满足 $"sigma"'(z) = "zeta"(z)"sigma"(z)$，沿格点平移时带有指数型拟周期性，并满足 Riemann 三项加法恒等式。相应地，$"zeta"$ 有加法定理与倍角公式，而 $"wp"$ 的差可用 $"sigma"$ 的商表示。

最后，零平衡的 Gauss 超几何函数在 $x -> 1^-$ 时以 $-log(1-x)$ 的速度发散，其余项为 $O((1-x)log(1-x))$。Whittaker 函数 $M_(kappa,mu)$ 与 $W_(kappa,mu)$ 满足 Whittaker 微分方程与 $W_(kappa,-mu)=W_(kappa,mu)$，且 $W_(kappa,mu)(x) ~ e^(-x/2)x^kappa$。Wright 函数 $W_(lambda,mu)(z)=sum_n z^n/(n!"Gamma"(lambda n+mu))$ 在 $op("Re") lambda > -1$ 时为整函数并满足 $W'_(lambda,mu) = W_(lambda,lambda+mu)$。Theodorsen 函数的值落在圆盘 $abs(C(s)-1/2)<1/2$ 内；当阶数之和为零且三个频率构成三角形时，三重 Bessel 积分可由三角形的角显式表出，例如 $integral_0^infinity r J_0(r)^3 dif r = 2/(pi sqrt(3))$。

== 复变特殊函数：主值反函数、多对数函数与不完全伽马函数

本节中 $bb(C)$ 上的对数与平方根均取主值，并记割线平面 $Omega = bb(C) without (-infinity, 0]$。

#definition[主值反双曲余弦与反正弦][
对满足 $z - 1 in Omega$ 的 $z$ 令
$ op("arcosh") z = op("Log") lr(( z + sqrt(z - 1) sqrt(z + 1) )) $
对任意 $w in bb(C)$ 令
$ op("arcsin") w = -i op("Log") lr(( i w + sqrt(1 - w^2) )) $
]

#theorem[右逆性质与取值范围][
对每个 $z in bb(C)$，$op("arcosh") z$ 的实部非负、虚部属于 $(-pi, pi]$，且 $op("cosh")(op("arcosh") z) = z$。在开单位圆盘 $norm(w) < 1$ 上，$op("sin")(op("arcsin") w) = w$，$op("arcsin")$ 为奇函数并与共轭交换，其导数为 $1 / sqrt(1 - w^2)$。
]

#proof[在支割线之外，两个平方根的辐角之和落在主值范围内，故对数的自变量不为零；把 $op("arcosh") z$ 代入双曲余弦的指数表达式并利用平方根的平方关系即可消去。对反正弦，先注意 $1 - w^2$ 的实部为正，再对数求导并与 $w = 0$ 处的值比较。]

在实轴上，$op("arcosh")$ 在 $(1, infinity)$ 上与实反双曲余弦一致，在 $(-1, 1)$ 上等于 $i op("arccos") x$；$op("arcsin")$ 在 $(-1, 1)$ 上与实反正弦一致，沿虚轴化为 $-i op("arsinh") t$。正切的主值反函数定义在双割线平面 $bb(C) without lr((i [1, infinity) union i (-infinity, -1]))$ 上，在其上全纯且导数为 $(1 + z^2)^(-1)$，并在支割线上失去奇性；它有积分表示 $op("arctan")(z / w) = w integral_0^1 z / (w^2 + (s z)^2) dif s$，其中 $abs(op("Im") z) < op("Re") w$。

#definition[多对数函数][
对 $s in bb(C)$ 与 $norm(w) < 1$ 令
$ op("Li")_s (w) = sum_(n=0)^infinity w^(n+1) / (n+1)^s $
主值二对数与三对数由其幂级数出发，经积分表示延拓到 $1 - z in Omega$。
]

#lemma[微分关系][
在 $1 - z in Omega$ 上 $z frac(upright("d"), upright("d") z) op("Li")_2 (z) = -op("Log")(1 - z)$，$z frac(upright("d"), upright("d") z) op("Li")_3 (z) = op("Li")_2 (z)$；在开单位圆盘上 $w frac(upright("d"), upright("d") w) op("Li")_s (w) = op("Li")_(s-1) (w)$。
]

#theorem[Euler 恒等式][
若 $-z in Omega$，则
$ op("Li")_2 (z) + op("Li")_2 (z^(-1)) = - pi^2 / 6 - 1/2 op("Log")(-z)^2 $
若 $z in Omega$ 且 $1 - z in Omega$，则
$ op("Li")_2 (z) + op("Li")_2 (1 - z) = pi^2 / 6 - op("Log") z op("Log")(1 - z) $
并且 $op("Li")_3 (z) - op("Li")_3 (z^(-1)) = - 1/6 op("Log")(-z)^3 - pi^2 / 6 op("Log")(-z)$。
]

#proof[各式两端在相应的单连通域上全纯，求导后由微分关系化为同一表达式，再在 $z = -1$ 或 $z = 1/2$ 处比较常数。]

实值的 Bloch–Wigner 函数 $D(z) = op("Im") op("Li")_2 (z) + op("arg")(1 - z) op("log") norm(z)$ 在整个 $bb(C)$ 上连续，并满足 $D(overline(z)) = -D(z)$、$D(z^(-1)) = -D(z)$ 与 $D(1 - z) = -D(z)$；$D(i)$ 等于 Catalan 常数。

#definition[复不完全伽马函数][
对 $z in Omega$ 令
$ Gamma(a, z) = integral_0^infinity (z + t)^(a - 1) e^(-(z + t)) dif t $
并记 $Q(a, z) = Gamma(a, z) / Gamma(a)$。
]

#theorem[递推、导数与 Tricomi 分解][
对任意 $a in bb(C)$ 与 $z in Omega$，有 $Gamma(a + 1, z) = a Gamma(a, z) + z^a e^(-z)$，$frac(upright("d"), upright("d") z) Gamma(a, z) = -z^(a - 1) e^(-z)$，以及 $Q(a, z) = 1 - z^a gamma^*(a, z)$。
]

#proof[导数公式由积分号下求导得到，递推由一次分部积分给出；Tricomi 分解把积分拆成 $(0, 1)$ 与 $(1, infinity)$ 两段，第二段经平移化为完全伽马函数。]

借助 Prym 分解，$Gamma(a, e^w)$ 可延拓为 $w$ 的整函数；沿对数曲面绕行一周时，它变为自身的 $e^(2 pi i a)$ 倍与 $Gamma(a)$ 的一个线性组合。在非负整数阶，$Gamma(n + 1, z)$ 化为指数函数的部分和 $n! e^(-z) sum_(k=0)^n z^k / k!$。

#corollary[余误差函数的估计][
若 $x > 0$ 且 $y in bb(R)$，则
$ norm(op("erfc")(x + i y)) < e^(y^2 - x^2) / (x sqrt(pi)) sqrt(1 + y^2 / x^2) $
]

#lemma[余切的高阶导数][
存在整系数多项式 $P_m$，使得 $P_0 (X) = X$、$P_(m+1) (X) = -(1 + X^2) P'_m (X)$，并且当 $op("sin") z != 0$ 时 $op("cot")^((m)) z = P_m (op("cot") z)$。对 $k >= 1$，$z mapsto pi op("cot")(pi z)$ 的 $k$ 阶导数在 $bb(C) without bb(Z)$ 上可展开为沿整数平移的绝对收敛部分分式级数。
]

#proof[递推由 $op("cot")' z = -(1 + op("cot")^2 z)$ 与链式法则逐次得到；部分分式展开则由对 $w$ 的对称部分和取极限并逐项求导得出。]

Lambert $W$ 函数的分支域 $D_z$ 覆盖整个 $bb(C)$，而 $w mapsto w e^w$ 在每个 $D_z$ 上单射，因此其逆 $W_z$ 在 $u != 0$ 时满足 $W_z (u) e^(W_z (u)) = u$，并在 $D_z$ 上反过来满足 $W_z (w e^w) = w$；于是方程 $w e^w = u$ 的全部复解由各分支参数化。Macdonald 函数 $K_nu$ 的 Schläfli 积分恰在 $op("Re") z > 0$ 时可积，并在该半平面上全纯，满足递推 $K_(nu+1) (z) - K_(nu-1) (z) = (2 nu / z) K_nu (z)$ 与连接公式 $2 op("sin")(pi nu) K_nu (z) = pi (I_(-nu) (z) - I_nu (z))$。复高斯矩 $G_n (a, kappa, gamma) = integral_bb(R) x^n e^(-a x^2 + kappa x + gamma) dif x$ 在 $op("Re") a > 0$ 时有闭式，并可写成复标度 Hermite 多项式在 $kappa / (2 sqrt(a))$ 处的取值乘以零阶矩。

其余函数族呈现同样的结构：$op("erfi")$ 与 $op("erfc")$ 是整函数并有高斯型积分表示；非谐 sinc 型无穷乘积在节点序列与整数的有界扰动下局部一致收敛为整函数，其零点恰为各节点；Coulson 积分给出 $integral_0^infinity op("Log")(1 + a^2 x^2) / x^2 dif x = pi abs(a)$，并可推广到有限乘积与逐点严格比较。合流超几何函数与合流 Heun 函数则由收敛的 Frobenius 幂级数定义，分别满足相邻关系与相应的二阶线性微分方程。

== 特殊函数的积分表示与渐近估计

对 $a, alpha, beta > 0$，函数 $x^beta op("exp")(-a x^alpha)$ 在 $[0, infinity)$ 上有唯一极大点，由此得到一类可反复使用的吸收不等式。

#theorem[指数多项式的最优界][
设 $a, alpha, beta > 0$。对一切 $x >= 0$，
$ x^beta op("exp")(-a x^alpha) <= lr(( beta / (a alpha upright("e")) ))^(beta / alpha) $，
等号当且仅当 $x = lr(( beta / (a alpha) ))^(1 / alpha)$。
]
#proof[对 $x > 0$ 取对数求导，驻点唯一且为极大点，而 $x = 0$ 处函数值为零。取 $beta = 1$、$alpha = 1$ 即得线性情形 $x op("exp")(-a x) <= 1/(a upright("e"))$。]

#definition[广义 Dawson 积分][
对 $lambda, p, x in bb(R)$，令
$ F(lambda, p, x) = op("exp")(-lambda x^p) integral_0^x op("exp")(lambda u^p) dif u $，
并称 $D(x) = F(1, 2, x)$ 为经典 Dawson 积分。
]

当 $lambda > 0$、$p > 0$、$x > 0$ 时 $F$ 取正值，并在 $(0, infinity)$ 上满足一阶线性方程 $F' = 1 - lambda p x^(p-1) F$；$D$ 为奇函数，$p = 1$ 时 $F$ 有初等闭式。

#theorem[广义 Dawson 积分的阈值渐近][
设 $lambda > 0$。若 $p > 1$，则
$ lim_(x -> infinity) x^(p - 1) F(lambda, p, x) = 1 / (lambda p) $，
从而 $F(lambda, p, x) -> 0$；若 $p = 1$，则 $F -> 1 / lambda$；若 $0 < p < 1$，则 $F -> infinity$。
]
#proof[将积分改写为 $x op("exp")(-lambda x^p) integral_0^1 op("exp")(lambda x^p v^p) dif v$，再对端点 $v = 1$ 附近的贡献作 Laplace 型展开；次临界情形由单调性比较得到。]

其离散类比 $S_n(lambda, p) = sum_(k=1)^n 1/k op("exp")(-lambda ((op("log")(n + 1))^p - (op("log")(k + 1))^p))$ 在 $lambda > 0$、$p > 0$ 时同样以 $p > 1$ 为趋于零的阈值。记 $K(z) = integral_0^1 op("exp")(-z(1 - u^2)) dif u$，则 $D(x) = x K(x^2)$，且对一切 $z in bb(R)$ 有
$ op("exp")(-z^2) <= K(z^2) <= 1 $ 及 $1/(2(1 + z^2)) <= K(z^2)$；复 Dawson 积分 $op("exp")(-z^2) sqrt(pi)/2 op("erfi")(z)$ 是整函数并满足同一微分方程。

记 $Gamma(a, x) = integral_x^infinity t^(a - 1) op("exp")(-t) dif t$ 为上不完全 Gamma 函数。

#theorem[对角不完全 Gamma 函数与 Ramanujan 函数的三项渐近][
当 $x -> infinity$ 时，
$ upright("e")^x x^(-x) Gamma(x + 1, x) = sqrt(pi x / 2) + 2/3 + sqrt(2 pi)/(24 sqrt(x)) + O(1/x) $。
若 $Q(n) = sum_(k=1)^n n!/(n^k (n - k)!)$，则 $Q(n) = upright("e")^n n^(-n) Gamma(n + 1, n) - 1$，因而
$ Q(n) = sqrt(pi n / 2) - 1/3 + sqrt(2 pi)/(24 sqrt(n)) + O(1/n) $。
]
#proof[由平移后的 Laplace 表示 $upright("e")^x x^(-x) Gamma(x + 1, x) = x integral_0^infinity (1 + u)^x op("exp")(-x u) dif u$ 在 $u = 0$ 附近展开被积函数，并估计 $u -> infinity$ 处的尾部；$Q$ 的表示由逐项积分得到。]

误差函数一侧，$op("erfc")(x) = 2/sqrt(pi) integral_x^infinity op("exp")(-t^2) dif t$ 在 $x > 0$ 处有任意阶的分部积分渐近展开，其 $M$ 项部分和的误差严格小于首个被略去项的模；而 $op("log")(op("erfc")(x)/2)$ 在 $bb(R)$ 上严格凹。

设 $psi = Gamma'/Gamma$ 为 digamma 函数。它在 $(0, infinity)$ 上凹，并满足严格半步不等式 $1/(2z) < psi(z + 1/2) - psi(z)$。

#theorem[Gauss 乘法公式][
设 $m$ 为正整数，$z in bb(C)$ 且 $m z in.not -bb(N)$，则
$ sum_(j=0)^(m-1) psi(z + j/m) = m (psi(m z) - op("log") m) $。
]
#proof[把 $psi(m z) - psi(z)$ 写成 $m$ 个步长为 $1/m$ 的差分之和，并与 $x -> infinity$ 时的渐近 $psi(x + s) - op("log") x -> 0$ 比较；$m = 2$ 即 Legendre 倍元公式。]

函数 $g(k) = op("log") k - psi(k)$ 在 $(0, infinity)$ 上严格递减并双射到 $(0, infinity)$，且 $1/k - op("log")(1 + 1/k) <= g(k) <= 1/k$；其逆给出 Gamma 族形状参数的极大似然估计。高阶反射公式
$ psi^{(m)}(x) + (-1)^(m + 1) psi^{(m)}(1 - x) = -pi^(m + 1) op("cot")^{(m)}(pi x) $
则把余切的各阶导数与多伽马函数联系起来，并给出 Bernoulli 数在有理点处的取值。

归一化 Fresnel 积分 $C(z), S(z)$ 在 $z -> infinity$ 时满足
$ abs(C(z) - 1/2 - op("sin")(pi z^2 / 2)/(pi z)) <= 2/(pi^2 z^3) $，
且 Cornu 螺线永不经过点 $(1/2, 1/2)$。相应地，尾积分 $integral_a^infinity op("exp")(i y^2) dif y$ 与 $-op("exp")(i a^2)/(2 i a)$ 之差的模不超过 $1/(2a^3)$，由此定义的过渡函数 $cal(F)(x) = 2 sqrt(x) abs(integral_(sqrt(x))^infinity op("exp")(i y^2) dif y)$ 在 $(0, infinity)$ 上为正并满足 $abs(cal(F)(x) - 1) <= 1/x$。

Fabius 函数由三条规律刻画：在 $(-infinity, 0]$ 上为零，在 $[0, 1]$ 上满足 $f(1 - x) = 1 - f(x)$，并在 $bb(R)$ 上满足时滞微分方程 $f'(x) = 2 f(2x)$。

#theorem[Fabius 函数的存在唯一性][
存在唯一的函数 $f : bb(R) -> bb(R)$ 满足上述三条规律；它是光滑的，在 $[0, 1]$ 上单调，并满足
$ f(x) = integral_0^(2x) f(u) dif u $。
]
#proof[在连续函数空间上取适当的压缩映射得到 $[0, 2]$ 上的光滑解，再由归一化的各阶导数逐级作二进延拓；唯一性由 $[0, 1]$ 上初值为零的解的逐步比较得到。]

由 Gamma 函数定义广义二项式系数 $binom(a, b)_Gamma = Gamma(a + 1)/(Gamma(b + 1) Gamma(a - b + 1))$ 与广义下降阶乘 $Gamma(t + 1)/Gamma(t + 1 - alpha)$，则前者在自然下标处退化为通常的二项式系数并满足 Pascal 恒等式，后者满足 $t^(-alpha) Gamma(t + 1)/Gamma(t + 1 - alpha) -> 1$（$t -> infinity$）。在分数阶一侧，任意阶的 Riemann–Liouville 导数由 $n$ 次普通求导作用于 $n - nu$ 阶积分给出，并满足幂函数求导法则；阶数 $alpha > 2$ 的分数二项式和的下界猜想目前仅在 $k = 1$ 时得到证明。

其余特殊函数亦由积分或级数表示刻画。Debye 函数 $cal(D)(w) = integral_0^w u/(op("exp")(u) - 1) dif u$ 在 $abs(w) < 2 pi$ 内有 Bernoulli 幂级数展开，并给出 $op("Li")_2(z) = cal(D)(-op("log")(1 - z))$；$(1, 1)$ 型 Fox–Wright 级数在 $beta - alpha > -1$ 时是整函数，临界情形失去绝对收敛；Fox $H$ 函数由 Mellin–Barnes 竖直围道定义，其最简特例为 $op("exp")(-z)$。三次根情形的椭圆积分可化为 Legendre 三类不完全椭圆积分，参数形式的第三类完全积分满足参数反射变换。Euler 树级数在 $abs(x) < upright("e")^(-1)$ 时求和为 $op("exp")(-alpha W(-x))$，并在端点 $x = upright("e")^(-1)$、$alpha >= 0$ 时求和为 $op("exp")(alpha)$。

== Gamma 函数、误差函数与 Bessel 函数的精细估计

设 $Gamma$ 与 $psi$ 分别为 Euler 的 Gamma 函数及其对数导数，$gamma(a,x)$ 为下不完全 Gamma 函数，$J_nu$、$I_nu$、$K_nu$ 为第一类与修正 Bessel 函数。沿整数位移的 Gamma 比值可写成有限乘积，并在 $sin(pi a) != 0$、$sin(pi b) != 0$ 时满足反射恒等式
$ Gamma(a-n)/Gamma(b-n) = (sin(pi b)/sin(pi a)) Gamma(1-b+n)/Gamma(1-a+n) $；
若 $a+n$、$b+n$ 对一切 $n in bb(N)$ 均不为零，则存在 $C>0$ 使 $norm(Gamma(a+n)/Gamma(b+n)) <= C (1+n)^(op("Re")(a-b))$。qKZ 差分核 $d Gamma(d-c)/Gamma(d+c+1)$ 满足单位位移递推与沿 $bb(Z)$ 的多项式界；由 $(1+abs(n))^(-1-delta)$（$delta>0$）的可和性，qKZ 型函数在多维整数格点上绝对可和。

#theorem[对数凸性与 Hölder 估计][设权 $w_i >= 0$ 且 $sum_i w_i = 1$，$x_i > 0$，则
$ Gamma(sum_i w_i x_i) <= product_i Gamma(x_i)^(w_i) $。
特别地，对共轭指数 $1/p+1/q=1$ 有 $Gamma(s/p+t/q) <= Gamma(s)^(1/p) Gamma(t)^(1/q)$，而对 $q >= 1$、$x > -1$ 有 $Gamma(x/q+1) <= Gamma(x+1)^(1/q)$，等号在 $q=1$ 或 $x=0$ 时成立。]
#proof[对 $log Gamma$ 应用凸函数的有限加权 Jensen 不等式再取指数；共轭情形取两点权 $1/p$、$1/q$，缩放情形再作变量替换。]

Gauss 乘积公式
$ product_(j=0)^(q-1) Gamma(s+j/q) = (2 pi)^((q-1)/2) q^(1/2-q s) Gamma(q s) $
及其三倍公式、中心对称乘积比 $product_(k=1)^q Gamma(k/q)^2/(Gamma((k-x)/q) Gamma((k+x)/q)) = sin(pi x)/(pi x)$，连同有理自变量的多阶乘表示 $Gamma(n+1/p) = Gamma(1/p) (p n-(p-1))!^((p))/p^n$，给出算术自变量上的闭式。竖直线上共轭乘积由双曲函数表出，例如
$ Gamma(1/2+i y) Gamma(1/2-i y) = pi/(cosh(pi y)) $，
$ Gamma(d+1+i y) Gamma(d+1-i y) = (pi y)/(sinh(pi y)) product_(k=1)^d (k^2+y^2) $。

Gauss 的 digamma 定理
$ psi(l/n) = -gamma - log n - (pi/2) cot(pi l/n) + sum_(nu=1)^(n-1) cos(2 pi nu l/n) log(2 sin(pi nu/n)) $
源自有限正弦乘积 $product_(nu=1)^(n-1) 2 sin(pi nu/n) = n$ 与单位圆上对数级数的边界收敛。在 $m>0$、$alpha+m-mu>0$、$alpha+m+mu>0$ 下，双曲正弦比 $e^(-alpha x) sinh(mu x)/sinh(m x)$ 在 $(0,infinity)$ 上可积，其 Laplace 积分由 digamma 值之差表出；余弦比的情形由四个 digamma 值表出，这些条件都是精确的。digamma 本身满足反射公式 $psi(1-x)=psi(x)+pi cot(pi x)$ 与倍元公式 $psi(2x)=(psi(x)+psi(x+1/2))/2+log 2$，三倍公式 $3 psi(3x)=psi(x)+psi(x+1/3)+psi(x+2/3)+3 log 3$ 及其高阶版本由 Gauss 乘积公式求导得到。

Euler 的 Beta 积分与负二项级数给出 Gauss 求和
$ sum_(m=0)^infinity (Gamma(a+m) Gamma(b+m))/(m! Gamma(c+m)) = (Gamma(a) Gamma(b) Gamma(c-a-b))/(Gamma(c-a) Gamma(c-b)) $
（$a,b>0$，$a+b<c$），以及交替的 Chu–Vandermonde 恒等式。记 $F(a,b;c;z)$ 为 Gauss 超几何级数，则终止级数满足 Pfaff 变换，而
$ F(a,b;(a+b+1)/2;1/2) = (Gamma((a+b+1)/2) Gamma(1/2))/(Gamma((a+1)/2) Gamma((b+1)/2)) $。

#theorem[Gamma 商的一致渐近][对 $R >= 0$、$n >= 8+6R^2+2R$ 及 $norm(a),norm(b) <= R$，有
$ norm(Gamma(n+a)/Gamma(n+b)/n^(a-b)-1) <= (16+12R^2+4R)/n $；
在扇形 $abs(op("arg") s) <= pi-delta$（$0<delta<pi$）上一致地有 $Gamma(s+alpha)/(Gamma(s) s^alpha) = 1+alpha(alpha-1)/(2s)+O(norm(s)^(-2))$。]
#proof[前一式由带显式余项的对数 Stirling 展开作差得到；后一式沿单位线段积分二阶 digamma 界，并利用线段保持在扇形内。]

于是 $n^w product_(i=0)^(n-1)(1-w/(i+z))$ 在紧集上一致地以 $O(1/n)$ 的速度收敛到 $Gamma(z)/Gamma(z-w)$。

#theorem[Neuman 双边不等式][对 $a>0$、$x >= 0$，
$ (x^a/a) e^(-a x/(a+1)) <= gamma(a,x) <= (x^a)/(a(a+1)) (1+a e^(-x)) $，
且 $x>0$ 时两端均为严格不等式；特别地 $lim_(x->0^+) gamma(a,x)/(x^a/a) = 1$。]

#definition[广义不完全 Gamma 函数][对 $a,b,c in bb(R)$ 令
$ Gamma(a;b;c) = integral_(max(b,0))^infinity t^(a-1) e^(-t-c/t) dif t $，
并对 $a>0$ 令 $Q(a;b;c) = Gamma(a;b;c)/Gamma(a)$。]

#theorem[Bessel K 表示与可积性][被积函数 $t^(a-1) e^(-t-c/t)$ 在 $(0,infinity)$ 上可积当且仅当 $c>0$，或 $c=0$ 且 $a>0$；此时 $Gamma(a;0;c) = 2 c^(a/2) K_a(2 sqrt(c))$，且 $Gamma(a;b;c)$ 对 $b$、$c$ 均单调不增。]
#proof[在 $b=0$ 处作代换 $t=sqrt(c) e^u$ 化为 $K_a$ 的积分表示；可积性由原点的幂次与无穷远处的指数衰减决定。]

缩放 Gaussian 矩为 $integral_(-infinity)^infinity e^(-n u^2) u^(2j) dif u = Gamma(j+1/2)/n^(j+1/2)$（$n>0$），奇数阶矩为零；尾部矩 $I_(j,delta)(n) = integral_delta^infinity e^(-n u^2) u^(2j) dif u$ 满足分部积分递推，并在 $j <= n$、$1/(2delta) <= n$ 时有 $I_(j,delta)(n) <= (j delta+1) e^(-n delta^2)$。倾斜 Gaussian 满足 $integral_(-infinity)^infinity e^(a x-c x^2) dif x = sqrt(pi/c) e^(a^2/(4c))$，误差函数的原函数为 $u op("erf") u + e^(-u^2)/sqrt(pi)$，由此得到对称误差函数比 $(op("erf")(u+v)+op("erf")(u-v))/(2 op("erf") u) <= 1$；倒二次核满足 $integral_0^infinity e^(-a^2 u^2-b^2/u^2) dif u = sqrt(pi)/(2a) e^(-2 a b)$。Gudermannian $op("gd")(psi) = op("arctan")(sinh psi)$ 是 $bb(R)$ 到 $(-pi/2,pi/2)$ 的保序同胚，其逆为 $op("arsinh")(tan phi)$。广义 $p$-三角函数由 $op("arcsin")_p (y) = integral_0^y (1-abs(s)^p)^(-1/p) dif s$ 与 $pi_p = 2 pi/(p sin(pi/p))$ 定义，满足 $abs(sin_p x)^p+abs(cos_p x)^p = 1$；幂势余弦是 $C_n''+n C_n^(2n-1)=0$ 的周期解，四分之一周期为 $B(1/(2n),1/2)/(2n)$。

Hadamard 分数阶积分 $integral_a^t (log(t/s))^(sigma-1)/(Gamma(sigma) s) f(s) dif s$ 经 $s=e^x$ 化为 Riemann–Liouville 分数阶积分，并满足分部积分公式；缩放谐振子 $-w''+kappa zeta^2 w = mu w$ 的归一化本征函数为 $w_n(zeta)=kappa^(1/8) h_n(kappa^(1/4) zeta)$，本征值为 $kappa^(1/2)(2n+1)$。沿正实轴旋转的 Bateman 积分给出 $integral_0^infinity t^(gamma-1) e^(-c t e^(i beta)) dif t = Gamma(gamma) c^(-gamma) e^(-i gamma beta)$，在 $-pi/2<beta<pi/2$、$op("Re") gamma>0$ 时成立，临界射线 $beta=pi/2$ 上需 $op("Re") gamma<1$。截断 Gamma-二项系数在整数参数处与通常的二项式系数一致，并在 $b>=1$ 时对 $a$ 凸。三变量 Gauss–Airy 积分有闭式 $e^(a(x+2a^2/3)) op("Ai")(x+a^2)$，且 $integral_(-infinity)^infinity e^(alpha t) op("Ai")(t) dif t = e^(alpha^3/3)$（$alpha>0$）。广义 Marcum Q 函数、Kummer 与 Humbert 级数的 Gamma 加权积分，以及 Böhmer 广义正弦积分的 Stieltjes 表示，给出相应的级数工具。

#theorem[Hankel 渐近的精确余项界][设 $-1/2<nu$，$nu-1/2 <= 2N$，$x>0$，$omega = x-nu pi/2-pi/4$。则
$ abs(J_nu(x)-sqrt(2/(pi x))(cos omega P_N(nu,x)-sin omega Q_N(nu,x))) <= sqrt(2/(pi x)) abs(a_(2N)(nu)) x^(-2N) $，
其中 $P_N$、$Q_N$ 为截断的偶次与奇次 Hankel 多项式，系数由 $a_0(nu)=1$、$a_(k+1)(nu)=a_k(nu)(4nu^2-(2k+1)^2)/(8(k+1))$ 递归给出。]
#proof[在 Watson 振幅积分中把二项式展开截断到 $2N$ 阶并估计余项，再取实部。]

由此 $J_nu(x)=O(x^(-1/2))$，半整数阶时渐近式精确。小自变量处 $J_nu(x)=(x/2)^nu/Gamma(nu+1)+O(x^(nu+2))$；加权平方 $r K_nu(c r)^2$ 在 $(0,infinity)$ 上可积当且仅当 $abs(nu)<1$，而 $I_nu$ 对任何阶都不可积。

== 双曲函数、椭圆积分与不完全伽马函数

双曲余切、正割与余割分别定义为 $\op("coth") x = cosh x / sinh x$、$\op("sech") x = (cosh x)^(-1)$ 与 $\op("csch") x = (sinh x)^(-1)$，并在分母为零处取零值。它们的奇偶性、毕达哥拉斯型恒等式 $\op("coth")^2 x - 1 = 1 / sinh^2 x$ 与 $1 - tanh^2 x = \op("sech")^2 x$，以及导数公式 $- 1 / sinh^2 x$、$- \op("sech") x tanh x$ 均按通常方式成立。正割还满足 $\op("sech")'' = \op("sech") - 2 \op("sech")^3$，因而 $u = 2 \op("sech")^2$ 是孤立子方程 $u''' + 6 u u' = 4 u'$ 的解。基数双曲正弦 $\op("sinhc") x = sinh x / x$（在原点取 $1$）是偶函数且不小于 $1$，其积分 $\op("Shi")(x) = integral_0^x \op("sinhc") t dif t$ 为奇函数，导数即 $\op("sinhc") x$，二者都有处处收敛的麦克劳林级数。

#definition[指数弦符号与正则化双曲符号][令 $psi_1(u) = (1 - e^(-2 u)) / u$（$u != 0$），$psi_1(0) = 2$；令 $psi_2(u) = u op("coth") u$（$u != 0$），$psi_2(0) = 1$。则 $psi_1(u) = 2 integral_0^1 e^(-2 a u) dif a$ 对一切实数 $u$ 成立，$psi_2$ 为偶函数。]

两个符号都在全实轴上实解析，并且 $psi_1(u) > 0$、$psi_2(u) >= 1$（$u != 0$ 时严格）；它们由恒等式 $psi_1(u) psi_2(u) = 1 + e^(-2 u)$ 相联系，且 $psi_2(u) - abs(u) > 0$ 在正半轴上趋于 $0$。复平面上 $z op("coth") z$ 在 $z = 0$ 处的奇点可去，但在 $plus.minus i pi$ 处有单极点，因此不存在在半径大于 $pi$ 的圆盘上收敛到它的幂级数。

#theorem[双曲函数与正切的部分分式展开][对 $x != 0$，
$ op("coth") x - 1 / x = sum_(n=0)^infinity (2 x) / (x^2 + (n + 1)^2 pi^2) $，$ op("csch") x - 1 / x = sum_(n=0)^infinity (2 x (-1)^(n+1)) / (x^2 + (n + 1)^2 pi^2) $；对 $cos x != 0$，
$ tan x = sum_(m=0)^infinity (8 x) / ((2 m + 1)^2 pi^2 - 4 x^2) $。正割的相应展开必须把相邻两项配对后才绝对收敛。]

#proof[由双曲正弦与余弦的无穷乘积比较极点与渐近行为即得；正割的通项不趋于零，故只能按配对次序求和。]

与这些核相关的定积分可精确求出：$a > 0$ 时 $integral_(-infinity)^infinity op("sech")(a x) dif x = pi / a$，$alpha in (-pi, pi)$ 时 $integral_(-infinity)^infinity (2 sin alpha) / (cosh (2 x) + cos alpha) dif x = 2 alpha$，相应的傅里叶变换由留数计算给出显式表达式，并带有指数衰减的有限截断尾界。

#theorem[参数形式完全椭圆积分与虚模数变换][对 $s < 1$ 与 $s <= 1$ 分别令
$ cal(K)(s) = integral_0^(pi / 2) (1 - s sin^2 theta)^(-1 / 2) dif theta $，$ cal(E)(s) = integral_0^(pi / 2) (1 - s sin^2 theta)^(1 / 2) dif theta $。则当 $s <= 0$ 时
$ cal(K)(s) = K(sqrt(-s) / sqrt(1 - s)) / sqrt(1 - s) $，$ cal(E)(s) = sqrt(1 - s) E(sqrt(-s) / sqrt(1 - s)) $。]

#proof[对第二类积分作代换，把虚模数 $i c$ 化为实模数 $c / sqrt(1 + c^2)$；第一类情形同理。]

在 $s in [0, 1)$ 上这两个积分与勒让德积分 $K(sqrt(s))$、$E(sqrt(s))$ 一致。$cal(K)$ 在 $(-infinity, 1)$ 上严格递增，$s < 0$ 时小于 $pi / 2$；二次与四次正弦矩可分别写成 $cal(K) - cal(E)$ 与 $cal(K)$、$cal(E)$ 的显式组合。对 $m < 1$，不完全积分 $F(phi | m)$ 关于振幅严格递增并给出实轴的序同构，其逆为振幅 $op("am")(u | m)$，由此得到雅可比函数 $op("sn") = sin op("am")$、$op("dn") = sqrt(1 - m op("sn")^2)$，满足 $op("sn")' = op("cn") op("dn")$、$op("dn")' = - m op("sn") op("cn")$；当 $m -> 1$ 时它们退化为 $tanh u$、$op("sech") u$。对称四次矩 $integral_0^1 t^m / sqrt(1 - t^2 + (gamma / 2)(1 - t^4)) dif t$ 在 $gamma > -1$ 时收敛，并可化为参数 $- gamma / (2 + gamma)$ 处的 $cal(K)$ 与 $cal(E)$ 的闭式；在临界值 $gamma = -1$ 处被积函数不可积。

不完全伽马函数对 $alpha > 0$、$x >= 0$ 有交错级数 $gamma(alpha, x) = sum_(j=0)^infinity (-1)^j x^(alpha + j) / (j! (alpha + j))$，以及双边界 $x^alpha / alpha - x^(alpha + 1) / (alpha + 1) <= gamma(alpha, x) <= x^alpha / alpha$；正则化函数 $P(alpha, x)$ 在 $x -> 0$ 时与 $x^alpha / Gamma(alpha + 1)$ 等价。上不完全伽马函数满足统一尾界 $Gamma(a, x) <= max(a, 1) x^(a - 1) e^(-x)$（$max(a, 1) <= x$），并由此控制伸展指数尾积分。复形状参数的情形满足互补关系 $gamma(s, x) + Gamma(s, x) = Gamma(s)$（$op("Re") s > 0$）、递推 $Gamma(s + 1, x) = s Gamma(s, x) + x^s e^(-x)$，整数阶时退化为有限和；不完全波赫默符号 $[c; x]_nu = Gamma(c + nu, x) / Gamma(c)$ 在 $nu$ 为自然数时与通常的上升阶乘分解。把伽马因子换成完全或不完全伽马函数，即得经典与不完全 Fox–Wright 函数，其收敛指标 $Delta = sum_j beta_j - sum_i alpha_i$ 大于 $-1$ 时为整函数。

#theorem[不完全伽马分位数的单调性][固定 $u in (0, 1)$，记 $x_s$ 为方程 $P(s, x_s) = u$ 的唯一解。则 $s |-> x_s$ 在 $(0, infinity)$ 上严格递增；对任意 $a > 0$，$s |-> P(s + a, x_s)$ 严格递增，而 $s |-> Q(s + a, x_s)$ 严格递减。]

#proof[由 $P$ 关于形状参数与自变量的严格单调性，比较 $P(s + a, x)$ 在阈值 $x_s$ 处两侧的取值即可。]

其余专题各自成类。Kaniadakis 变形给出 $exp_kappa(x) = exp(a r s i n h(kappa x) / kappa)$ 与 $ln_kappa(x) = (x^kappa - x^(-kappa)) / (2 kappa)$，在 $kappa -> 0$ 时回到通常的指数与对数，并诱导出相应的变形加法与变形积分。$k$-伽马函数 $Gamma_k(x) = k^(x / k - 1) Gamma(x / k)$ 满足 $Gamma_k(x + k) = x Gamma_k(x)$。一般 Heun 方程在 $z = 0$ 处的 Frobenius 级数在显式正半径内解析并满足该方程，沿负实轴可延拓为光滑解，且由一阶初值唯一确定。闭区间截断映射 $x |-> max(a, min(b, x))$ 单调、幂等且为 $1$-利普希茨映射。迭代对数及其乘积构成的比较核在充分大的半轴上光滑、严格递增且平方根倒数不可积。主值反正割在 $z = 1$ 处有平方根分支奇点，在 $abs(z - 1) < 1$ 上有半角反正切表示，并可展开为 Puiseux–Laurent 级数。各向同性谐振子的乘积厄米函数给出特征值 $omega (sum_mu nu_mu + D / 2)$。逆中心二项式级数满足 $sum_(n=1)^infinity u^n / (n^2 binom(2 n, n)) = theta^2 / 2$，其中 $u = 4 sin^2(theta / 2)$。

#proposition[双曲比核的正性阈值][设 $0 < alpha < 1$，$0 <= l_1 < l_2$，并令 $K_alpha$ 为 $sinh(l_1 s^alpha) / sinh(l_2 s^alpha)$ 的逆拉普拉斯核。则 $K_alpha$ 在实轴上处处非负当且仅当 $alpha <= 1 / 2$，且此时 $integral_0^infinity K_alpha(t) dif t = l_1 / l_2$。]

#proof[当 $alpha = 1 / 2$ 时该核是周期热核的空间导数，故非负；$alpha < 1 / 2$ 的情形由 Bochner 从属得到；$alpha > 1 / 2$ 时核在正半轴上取负值。]

== 变形指数函数、朗伯 W 函数与分数阶核

设 $kappa in bb(R)$ 为变形参数。

#definition[Kaniadakis 变形指数与变形对数][
  变形指数与变形对数分别定义为
  $
    "exp"_kappa (y) = cases(exp y & "若" kappa = 0, lr(( sqrt(1 + kappa^2 y^2) + kappa y ))^(1 / kappa) & "若" kappa != 0),
  $
  $
    "ln"_kappa (x) = cases(ln x & "若" kappa = 0, (x^kappa - x^(-kappa)) / (2 kappa) & "若" kappa != 0).
  $
]

#theorem[变形指数函数的解析性质][
  对每个 $kappa$，$"exp"_kappa$ 是 $bb(R)$ 到 $(0, infinity)$ 的严格递增光滑双射，逆映射为 $"ln"_kappa$，且
  $"exp"_kappa (0) = 1$，$"exp"_kappa (-y) = ("exp"_kappa (y))^(-1)$，$"exp"_kappa (-kappa) = "exp"_kappa$。其导数为
  $ (upright("d") / upright("d") y) "exp"_kappa (y) = "exp"_kappa (y) / sqrt(1 + kappa^2 y^2) $，
  并满足幂律 $"exp"_kappa (y)^r = "exp"_(kappa / r) (r y)$（$r != 0$）。
]

#proof[
  把根式写成 $sqrt(1 + kappa^2 y^2) + kappa y = exp(op("arsinh")(kappa y))$，两族函数即化为双曲函数与普通指数的复合；单调性、求导公式以及 $kappa -> 0$ 时退化为 $exp$ 与 $ln$ 的极限随之得到。
]

变形指数函数在 $0$ 处的 $n$ 阶导数等于 $product_(j=1)^(n-1) (1 - (2 j - n) kappa)$，相应的 Taylor 级数在 $(kappa y)^2 < 1$ 时收敛。对数一侧满足乘法型加法律与对称积分表示，但该加法律在负数处失效。

朗伯 W 函数来自方程 $w e^w = x$。

#definition[朗伯 W 函数的两个实分支][
  主分支 $W_0$ 是映射 $w mapsto w e^w$ 在 $w >= -1$ 上的反函数，定义域为 $x >= -e^(-1)$；下分支 $W_(-1)$ 是同一映射在 $w <= -1$ 上的反函数，定义域为 $-e^(-1) <= x < 0$。
]

#theorem[朗伯 W 方程的实根分类][
  当 $c < -e^(-1)$ 时方程 $w e^w = c$ 无实根；当 $c = -e^(-1)$ 时唯一实根为 $-1$；当 $-e^(-1) < c < 0$ 时恰有两个实根 $W_(-1)(c) < W_0(c)$；当 $c >= 0$ 时唯一实根为 $W_0(c)$。两分支在各自内部严格可微，且
  $ W_0'(x) = e^(-W_0(x)) / (1 + W_0(x)), quad W_(-1)'(x) = e^(-W_(-1)(x)) / (1 + W_(-1)(x)) $。
]

#proof[
  映射 $w mapsto w e^w$ 在 $w <= -1$ 上严格递减、在 $w >= -1$ 上严格递增，值域分别为 $-e^(-1) <= x < 0$ 与 $x >= -e^(-1)$；对恒等式 $W(x) e^(W(x)) = x$ 求导即得导数公式。
]

两分支的渐近行为分别为 $W_0 (x) = ln x - ln ln x + o(1)$（$x -> infinity$）与 $W_(-1)(x) = ln(-x) - ln(-ln(-x)) + o(1)$（$x -> 0^-$），并有 Hoorfar–Hassani 型精细上界。幂级数方面，Lagrange–Bürmann 公式给出
$ (-W_0(-x))^r = sum_(s=r)^infinity (r s^(s - r - 1) / (s - r)!) x^s $（$r >= 1$，$abs(x) < e^(-1)$），$r = 1$ 的情形即 Cayley 树函数。朗伯 W 还给出若干超越方程的显式解：$a x + b ln x = c$ 的正根、幂塔方程 $(x / c)^x = a$ 的解，以及单位对数平均在 $x >= 1$ 上的反函数 $-y W_(-1)(-e^(-1 / y) / y)$。

#definition[Kilbas–Saigo 三参数函数][
  令
  $ E_(alpha, m, l)(z) = sum_(k=0)^infinity c_k z^k, quad c_k = product_(j=0)^(k-1) frac("Gamma"(alpha (j m + l) + 1), "Gamma"(alpha (j m + l + 1) + 1)) $。
  当 $op("Re") alpha > 0$ 且 $op("Re")(alpha m) > 0$ 时，该级数在 $bb(C)$ 上处处绝对收敛并定义整函数。
]

#theorem[Kilbas–Saigo 函数的完全单调性与有理界][
  设 $0 < alpha < 1$，$m > 0$，$l >= m - 1 / alpha$。则 $t mapsto E_(alpha, m, l)(-t)$ 在 $t >= 0$ 上完全单调，特别地 $0 < E_(alpha, m, l)(-t) <= 1$；当 $l > m - 1 / alpha$ 时存在仅依赖于参数的常数 $C > 0$ 使
  $ 1 / (1 + C t) <= E_(alpha, m, l)(-t) $，而在 $l >= 2 m - 1 / alpha$ 时可取 $C = "Gamma"(1 + alpha (l - m)) / "Gamma"(1 + alpha (l - m + 1))$。
]

#proof[
  以 Beta 积分改写系数可得参数平移恒等式，从而把 $E_(alpha, m, l)(-t)$ 写成非负测度的 Laplace 变换；由 Bernstein 定理得完全单调性，在 $t = 0$ 取值得上界，截取平移级数的首项即得有理下界。
]

当 $m = 1$ 时系数发生相消，函数化为双参数 Mittag-Leffler 函数；相应的齐次核是分数阶微分方程的解，由此得到初值问题的唯一性。分数阶积分一侧，Katugampola 积分在 $rho = 0$ 时退化为 Riemann–Liouville 积分，并在 $nu > 1$ 时把有界函数映为 Lipschitz 连续函数。

正交多项式部分给出两类精确恒等式。首一伴随 Laguerre 多项式 $P_k^(alpha)$ 关于权 $x^alpha e^(-x)$ 正交，其平方范数为 $k! "Gamma"(alpha + k + 1)$，相应的 Laguerre–Selberg 积分把 Vandermonde 平方的积分化为 Gamma 函数乘积。移位 Legendre 多项式的幂矩为
$ integral_0^1 x^p P_n (2 x - 1) dif x = "Gamma"(p + 1)^2 / ("Gamma"(p - n + 1) "Gamma"(p + n + 2)) $，
其对数加权矩由调和数给出；由能量恒等式还可得 $abs(P_ell (t)) < 1$（$t in (-1, 1)$）以及临界级数 $sum_ell ell^(-4) (2 ell + 1) (1 - P_ell (cos theta))$ 与 $theta^2 abs(ln theta)$ 同阶。

对数积分部分包含若干经典公式。余弦的 Weierstrass 乘积给出 $-ln cos y$ 在 $abs(y) < pi / 2$ 上的 Bernoulli 系数幂级数及定量余项估计；广义对数正弦积分满足拟周期递推，基本对数正弦积分在 $pi$ 处的指数生成函数为 $pi "Gamma"(1 + lambda) / "Gamma"(1 + lambda / 2)^2$。对 $ln "Gamma"$ 有 Malmsten 积分公式与 Kummer 的 Fourier 正弦积分
$ integral_0^1 sin(2 pi p alpha) ln "Gamma"(alpha) dif alpha = (gamma + ln(2 pi p)) / (2 pi p) $。
Glaisher–Kinkelin 常数 $A = exp(1 / 12 - op("Re") zeta'(-1))$ 满足相应的函数方程，而 $ln "Gamma"$ 与 Bernoulli 多项式的矩积分由 $zeta'$ 在负偶数处的值给出。Kölbig 的四分点多伽马恒等式则把 $psi^((2q - 1))(1 / 4) - psi^((2q - 1))(3 / 4)$ 表为 Dirichlet beta 函数值。

其余几族函数各有明确的解析刻画。Lerch 超越函数在 $s > 0$ 时由 Laplace 型积分给出，并可经分部积分延拓到 $-1 < s <= 0$；移位对数比 $Phi(z) = ln(1 + 2z) / ln(1 + z)$ 在 $z > 0$ 上严格凸且满足 $1 < Phi(z) < 2$；对数日式括号权 $(r / 2) ln(1 + norm(v)^2)$ 的各阶偏导有与维数无关的一致界；零阶 Kelvin 函数满足耦合微分方程与 Wronskian 能量恒等式；Barnes $G$ 函数在割平面上的规范化全纯对数满足 $ln G(z + 1) = ln G(z) + ln "Gamma"(z)$ 与 Schwarz 反射原理。

== Mittag–Leffler 函数与相关特殊函数

三参数 Prabhakar 函数是 Mittag–Leffler 函数的自然推广，指数函数、双曲函数与三角函数都是它的特例。

#definition[Prabhakar 函数与 Mittag–Leffler 函数][
设 $alpha, beta, gamma in bb(C)$ 且 $"Re" alpha > 0$。定义
$ E_(alpha, beta)^gamma (z) = sum_(n=0)^infinity frac((gamma)_n, n! Gamma(alpha n + beta)) z^n , $
并记 $E_(alpha, beta) = E_(alpha, beta)^1$、$E_alpha = E_(alpha, 1)$。
]

该级数在 $bb(C)$ 上绝对收敛，故 $E_(alpha, beta)^gamma$ 是整函数；实参数时相应实函数在 $bb(R)$ 上光滑，且当 $alpha, beta, gamma > 0$ 时在 $[0, infinity)$ 上严格为正。逐项求导给出 $frac(d, d z) E_(alpha, beta)^gamma (z) = gamma E_(alpha, alpha + beta)^(gamma + 1) (z)$，参数平移给出 $z E_(alpha, alpha + beta)(z) = E_(alpha, beta)(z) - Gamma(beta)^(-1)$。例如 $E_(1,1)(z) = e^z$，$E_(2,1)(-z^2) = cos z$。

#theorem[完全单调性][
设 $alpha, beta > 0$。函数 $x arrow.r E_(alpha, beta)(-x)$ 在 $[0, infinity)$ 上完全单调，当且仅当 $alpha <= 1$ 且 $alpha <= beta$；特别地，$x arrow.r E_alpha(-x)$ 完全单调当且仅当 $alpha <= 1$。
]
#proof[
原点处的 $n$ 阶导数为 $n! / Gamma(alpha n + beta)$。充分性由负半轴上的正分支割线积分表示、Beta 积分卷积以及单边稳定从属密度的 Laplace 混合表示给出；必要性则由各阶导数的符号与 $Gamma$ 的倒数恰在非正整数处消失这一事实得到。
]

Laplace 变换把这类函数与分数阶预解式联系起来。

#theorem[Mittag–Leffler 核的 Laplace 变换][
设 $0 < alpha <= 2$，$c > 0$，$s > 0$，则
$ integral_0^infinity e^(-s t) t^(alpha - 1) E_(alpha, alpha)(-c t^alpha) dif t = frac(1, s^alpha + c) . $
当 $alpha > 2$ 时，同一公式对 $s > c^(1/alpha) cos(pi / alpha)$ 成立。
]
#proof[
先在 $c < s^alpha$ 时对幂级数逐项积分，再用 Hankel 围道展开与负半轴上的统一余项估计把等式延拓到整个收敛半平面。
]

分数阶微积分中，Mittag–Leffler 函数扮演本征函数的角色：阶为 $alpha$ 的 Caputo 导数满足 $D^alpha (s arrow.r E_alpha (w s^alpha))(t) = w E_alpha (w t^alpha)$，阶为 $2 alpha$ 的二阶公式在 $1 < alpha < 2$ 时同样成立。Riemann–Liouville 积分把幂核 $s^(q-1) E_(alpha, q)(w s^alpha)$ 仍映为同一族的幂核，参数 $q$ 换成 $p + q$；Abel 核与 Volterra 核的因果卷积满足 $k_(alpha, beta, lambda) * g_gamma = k_(alpha, beta + gamma, lambda)$。Marchaud 分部积分表示在 $C^1$ 函数或局部 Hölder 函数上与 Caputo 导数一致，并给出单调函数的符号原理。

#theorem[负半轴上的衰减与界][
设 $0 < alpha <= 1$，$beta >= alpha$。则 $x arrow.r E_(alpha, beta)(-x)$ 在 $[0, infinity)$ 上严格为正且单调递减，并且 $E_(alpha, beta)(-x) <= Gamma(beta)^(-1)$。对任意紧区间 $[alpha_0, alpha_1] subset (0, 1)$，存在常数 $C_1, C_2 > 0$，使
$ frac(C_1, Gamma(1 - alpha)(1 + x)) <= E_alpha (-x) <= frac(C_2, Gamma(1 - alpha)(1 + x)) $
对 $alpha in [alpha_0, alpha_1]$ 与 $x >= 0$ 一致成立。
]

沿负半轴还有精确的 $p$ 项移位恒等式，其系数为 $(-1)^(l+1) Gamma(beta - alpha l)^(-1) eta^(-l)$，余项在 $0 < alpha < 2$ 时有统一的界；Hankel 围道方法给出 $E_alpha(-x^alpha)$ 的任意阶渐近展开，实轴上的余弦积分表示则给出它在无穷远处的衰减。

#theorem[Mainardi 函数的矩与 Laplace 变换][
设 $0 < beta < 1$。Mainardi 函数 $M_beta$ 在 $(0, infinity)$ 上可积，总质量为 $1$；对 $r > -1$ 有
$ integral_0^infinity z^r M_beta(z) dif z = frac(Gamma(r + 1), Gamma(beta r + 1)) , $
且对 $s >= 0$ 有 $integral_0^infinity e^(-s z) M_beta(z) dif z = E_beta(-s)$。
]

#proposition[对数平均的积分表示与均值不等式][
设 $r, s > 0$。对数平均 $theta(r, s) = (r - s) / (log r - log s)$（$r != s$）可延拓为
$ theta(r, s) = integral_0^1 r^(1 - t) s^t dif t , $
并满足
$ min(r, s) <= theta(r, s) <= max(r, s), quad sqrt(r s) < theta(r, s) < frac(r + s, 2) quad (r != s) . $
]
#proof[
把 $theta$ 写成指数差商核 $phi(x) = (e^x - 1) / x$ 与 $log(s / r)$ 的复合，再对 $phi$ 的积分表示 $phi(x) = integral_0^1 e^(t x) dif t$ 应用 Jensen 不等式与积分的严格凸性即得。
]

#remark[相关函数族][
Matérn 相关函数 $cal(M)_nu (r) = frac(2^(1 - nu), Gamma(nu)) (sqrt(2 nu) abs(r))^nu K_nu (sqrt(2 nu) abs(r))$ 是高斯核关于逆 Gamma 混合密度的尺度混合，半整数 $nu$ 时有初等闭式，且 $nu -> infinity$ 时趋于 $e^(-r^2 / 2)$。一阶与广义 Marcum $Q$ 函数由非中心卡方分布的上尾概率定义，满足 Bessel 积分表示与指数界 $e^(-(a^2 + b^2) / 2) <= Q_1(a, b) <= e^(-(b - a)^2 / 2)$（$0 <= a <= b$）。Mehler 核生成 Ornstein–Uhlenbeck 半群并以 Hermite 多项式为本征函数，其谱迹为 $(1 - w)^(-1)$；Meijer $G$ 函数由 Mellin–Barnes 竖直围道积分定义，围道平移时的留数公式给出 $G_(0,1)^(1,0)(z) = e^(-z)$ 之类的化简。
]

上述级数定义可以直接搬到完备赋范代数上。

#proposition[赋范代数中的 Mittag–Leffler 级数][
设 $cal(A)$ 为完备实赋范代数，$A in cal(A)$，$alpha > 0$。级数
$ E_(alpha, beta)(A) = sum_(k=0)^infinity frac(1, Gamma(alpha k + beta)) A^k $
绝对收敛，映射 $A arrow.r E_(alpha, beta)(A)$ 连续，且 $A$ 与 $E_(alpha, beta)(A)$ 交换；特别地，对实方阵有 $E_(alpha, beta)(A^top) = E_(alpha, beta)(A)^top$。
]
#proof[
用 $Gamma$ 的 Stirling 型增长估计控制级数通项的范数，再用幂级数的标准论证得到连续性与自交换性；转置等变性由逐项取转置得到。
]

此外，本节还确定了 Lommel 函数 $s_(mu, nu)$ 所满足的非齐次 Bessel 型方程 $z^2 s'' + z s' + (z^2 - nu^2) s = z^(mu + 1)$、Mathieu 方程的整函数解及其 Schwarz 反射对称性、Machin 型反正切公式（如 $4 arctan(1/5) - arctan(1/239) = pi / 4$）与复指数判别法、Lotka–Volterra 积分方程亚单位根的 Lambert $W$ 表示及有理逼近链、Mehta 高斯 Vandermonde 积分的闭式，以及对数幂单项式在截断区间上的 Mellin 变换与对数 Laplace–Gamma 积分的闭式。

== 特殊函数的积分表示、单调性与渐近展开

形式幂级数 $"artanh"(T) = sum_(k>=0) frac(T^(2k+1), 2k+1)$ 满足 $(1-T^2) frac(dif, dif T) "artanh"(T) = 1$。由生成函数 $frac(1,2) exp(2 X "artanh"(T)) = sum_(n>=0) g_n(X) T^n$ 得到的 Mittag–Leffler 多项式满足 $g_n(-X)=(-1)^n g_n(X)$，且对 $n>=1$ 有 $g_n(0)=0$、$g_n(1)=1$；Bateman 归一化取 $M_n = 2 n! g_n$。

#definition[超几何型级数与 Mittag–Leffler 函数][
记 $(a)_n = product_(j=0)^(n-1) (a+j)$，并以 $frac(product_i (a_i)_k, product_j (b_j)_k) frac(z^k, k!)$ 为第 $k$ 项定义广义超几何级数。称
$ E_(alpha,beta)(z) = sum_(k>=0) frac(z^k, "Gamma"(alpha k+beta)) $
为双参数 Mittag–Leffler 函数，$E_alpha = E_(alpha,1)$；称
$ E_(alpha,beta)^gamma(z) = sum_(k>=0) frac((gamma)_k z^k, k! "Gamma"(alpha k+beta)) $
为 Prabhakar 函数；多对数函数为 $"Li"_s(z) = sum_(n>=1) frac(z^n, n^s)$。
]

对多指标 $a=(a_1,dots,a_n)$ 与 $z in bb(C)^n$，多变量 Mittag–Leffler 函数为
$ E_(a,b)(z) = sum_(k>=0) sum_(l in bb(N)^n, abs(l)=k) frac(k!, product_i l_i!) frac(product_i z_i^(l_i), "Gamma"(b + sum_i a_i l_i)) $。
它满足 $E_(a,b)(0)=1/"Gamma"(b)$，单变量时退化为 $E_(a_1,b)$，尾坐标为零时可删去该坐标，且 $E_((1,dots,1),1)(z)=exp(sum_i z_i)$。当 $a_i>0$ 时该级数在 $bb(R)^n$ 上绝对收敛并连续，在 $[0,infinity)^n$ 上严格为正。

#theorem[多变量 Mittag–Leffler 函数的单侧 Laplace 变换][
设 $a_i>0$、$b>0$、$s>0$ 且 $sum_i abs(c_i) s^(-a_i) < 1$。则核 $t |-> e^(-s t) t^(b-1) E_(a,b)(c_1 t^(a_1), dots, c_n t^(a_n))$ 在 $(0,infinity)$ 上可积，且
$ integral_0^infinity e^(-s t) t^(b-1) E_(a,b)(c_1 t^(a_1), dots, c_n t^(a_n)) dif t = frac(1, s^b - sum_i c_i s^(b-a_i)) $。
]

#proof[逐项积分，第 $l$ 项由 $integral_0^infinity e^(-s t) t^(beta-1) dif t = "Gamma"(beta) s^(-beta)$ 给出；条件 $sum_i abs(c_i) s^(-a_i)<1$ 保证绝对收敛，因而可交换求和与积分，余下的是多指标几何级数。该条件不可放宽：取 $a=(1,1)$、$b=1$、$c=(1,1)$、$s=1$ 时核不可积。]

单变量情形中 $alpha E_alpha'(x)=E_(alpha,alpha)(x)$，而 $frac(dif^n, dif x^n) E_(alpha,beta)^gamma(x) = (gamma)_n E_(alpha,beta+n alpha)^(gamma+n)(x)$。正半轴上还有 Stieltjes 型谱表示
$ E_(beta,1)(t^beta) = frac(1,beta) e^t - integral_0^infinity e^(-t r) K_beta(r) dif r $，
其中 $K_beta(r)=frac(sin(pi beta),pi) frac(r^(beta-1), r^(2 beta)-2 r^beta cos(pi beta)+1)$ 在 $0<beta<1$ 时非负可积。

#theorem[完全单调性与衰减估计][
若 $0<alpha<=1$，则 $x |-> E_alpha(-x)$ 在 $[0,infinity)$ 上完全单调。更一般地，若 $0<alpha<=1$、$gamma>0$ 且 $alpha gamma<=beta$，则 $x |-> E_(alpha,beta)^gamma(-x)$ 在 $[0,infinity)$ 上完全单调，并且
$ 0 < E_(alpha,beta)^gamma(-x) <= beta e (1+x)^(-gamma) $。
若 $0<alpha<2$ 且 $beta in bb(R)$，则存在 $C>0$ 使 $abs(E_(alpha,beta)(-xi)) <= C/(1+xi)$ 对一切 $xi>=0$ 成立。
]

#proof[完全单调性来自把函数写成某个正测度的 Laplace 变换，扇形衰减则由 Hankel 围道表示沿负实轴积分得到。条件 $alpha gamma<=beta$ 不可去：$E_(1,1)^2(-2)=-e^(-2)<0$；衰减界在 $alpha=2$ 处失效，因为 $E_(2,1)(-(2 pi n)^2)=1$。]

多伽马函数是双伽马函数的迭代导数 $psi^((m))(z)=frac(dif^m, dif z^m) psi(z)$，在 $bb(C) without (-bb(N))$ 上全纯，满足 Hurwitz 部分分式展开 $psi^((m))(z)=sum_(k>=0) frac((-1)^(m+1) m!, (z+k)^(m+1))$（$m>=1$）以及移位递推、倍元公式与三角伽马的 Euler 反射公式。Nörlund 反阶乘级数给出
$ psi(z+h)-psi(z) = sum_(n>=0) frac((-1)^n product_(j=0)^n (h-j), (n+1) product_(j=0)^n (z+j)) $，
在 $z in.not -bb(N)$ 且 $op("Re")(z+h)>0$ 时绝对收敛，逐项求导即得 $psi^((1))$ 与 $psi^((2))$ 的相应级数。

#lemma[Gamma 型积分与振荡积分][
若 $alpha>0$ 且 $op("Re") z>0$，则
$ integral_0^infinity e^(-z u) u^(alpha-1) dif u = "Gamma"(alpha) z^(-alpha) $。
若 $0<alpha<1$ 且 $R>0$，则
$ norm(integral_0^R e^(i u) u^(alpha-1) dif u - e^(i pi alpha/2) "Gamma"(alpha)) <= 2 R^(alpha-1) $。
]

#proof[第一式是半平面上的复 Laplace 变换。第二式把尾积分分部积分，被积函数导数的界给出 $2 R^(alpha-1)$，从而也得到 $R->infinity$ 时的极限。]

以单项式代换 $u=c t^N$ 化归，可得 $integral_0^epsilon e^(i c t^N) dif t = frac(1,N) c^(-1/N) "Gamma"(1/N) e^(i pi/(2N)) + O((c epsilon^N)^(1/N-1))$；取 $N=2$、$c=1$ 即得 Fresnel 积分的主项 $frac(sqrt(pi),2) e^(i pi/4)$。Weber 抛物柱函数
$ D_p(z) = frac(e^(-z^2/4), "Gamma"(-p)) integral_0^infinity t^(-p-1) e^(-z t - t^2/2) dif t $
在 $p<0$ 时严格为正并满足 $D_p''(z) + (p + 1/2 - z^2/4) D_p(z)=0$；$D_p(z)$ 与 $D_p(-z)$ 的 Wronskian 恒正，故二者张成解空间。周期柱面核的镜像和可求和为
$ sum_(n in bb(Z)) frac(1, r^2+(w-2 pi n R)^2) = frac(1, 2 R r) frac(sinh(r/R), cosh(r/R)-cos(w/R)) $，
其平方具有双边 Poisson–Fourier 展开。分数阶积分 $I_(a^+)^alpha f(x)=frac(1, "Gamma"(alpha)) integral_a^x (x-t)^(alpha-1) f(t) dif t$ 满足半群律，其与 Caputo 导数的关系由 $I^alpha ({}^C D^alpha f)(x)=f(x)-f(a)$ 给出。

#theorem[多对数函数的积分表示与奇点展开][
设 $op("Re") alpha>0$。积分
$ B_alpha(z) = frac(1, "Gamma"(alpha)) integral_0^infinity t^(alpha-1) frac(z, e^t - z) dif t $
在割平面 $bb(C) without [1,infinity)$ 上全纯，在单位圆盘上等于 $"Li"_alpha(z)$，并在 $op("Re") alpha>1$ 时于 $z=1$ 取值 $"zeta"(alpha)$。对正整数 $n$、$op("Re") mu<0$ 与 $norm(mu)<2 pi$，
$ "Li"_n(e^mu) = frac(mu^(n-1), (n-1)!) (H_(n-1) - log(-mu)) + sum_(k>=0, k != n-1) frac("zeta"(n-k), k!) mu^k $。
]

#proof[可积性由 $t->0$ 与 $t->infinity$ 处的幂级数估计给出，局部一致收敛保证全纯性；单位圆盘上逐项展开 $z/(e^t-z)$ 再积分。奇点展开由去掉极点项的正则化 zeta 幂级数逐项求导得到，该级数在 $norm(mu)<2 pi$ 内收敛。]

实变量情形中 $"Li"_s$ 在 $[0,1)$ 上严格递增，关于权重 $s$ 严格递减，并满足径向积分 $integral_0^z frac("Li"_s(t), t) dif t = "Li"_(s+1)(z)$；$s<=1$ 时 $z->1^-$ 发散，$s>1$ 时收敛到 $"zeta"(s)$，而 $s<1$ 时 $"Li"_s(z) tilde.eq "Gamma"(1-s)(-log z)^(s-1)$。

#remark[相关的核与恒等式][
Ornstein–Uhlenbeck 热核关于起点与终点对称，满足 Chapman–Kolmogorov 恒等式，并以精确的指数率压缩 $W_p$ 距离。实不变的 Weierstrass 函数在实轴上取实值并满足实加法定理。修正 Struve 函数在负半整数阶退化为修正 Bessel 函数 $L_(-n-1/2)(x)=I_(n+1/2)(x)$，且 $L_0(x)=frac(4,pi) sum_(k>=0) frac((-1)^k, 2k+1) I_(2k+1)(x)$。修正球 Bessel 函数满足 $integral_(-1)^1 e^(z x) P_n(x) dif x = 2 i_n^((1))(z)$。Riesz–Mellin 核常数给出 $integral_0^infinity frac(1-cos s, s^(1+alpha)) dif s = frac(1, 2 C_alpha)$，而 $sum_(m in bb(Z)) "sinc"(z+m pi)^2=1$。奇数二项式展开可化归为 Gauss 超几何级数，Racah 多项式则是二次格点上的终止超几何级数。
]

== 特殊函数：双曲正割、sinc、Stirling 渐近与共形积分

设 $s(x) = sin x / x$，$s(0) = 1$。对每个 $n >= 1$ 与 $m in bb(N)$，函数 $x |-> abs(x)^m (cosh x)^(-n)$ 在 $bb(R)$ 上可积，故带权矩与 Fourier 积分都有定义。分部积分给出 $integral_(bb(R)) tanh x (cosh x)^(-n) e^(i k x) dif x$ 与 $integral_(bb(R)) (cosh x)^(-n) e^(i k x) dif x$ 之间的递推式，由此可逐次求出各次幂的闭式。

#theorem[双曲正割幂的 Fourier 变换与导数的平方范数][
  对一切 $k in bb(R)$，
  $ integral_(bb(R)) (cosh x)^(-1) e^(i k x) dif x = pi / cosh(pi k / 2) $；
  当 $k != 0$ 时，
  $ integral_(bb(R)) (cosh x)^(-2) e^(i k x) dif x = pi k / sinh(pi k / 2) $。
  对每个整数 $n >= 1$，
  $ integral_(bb(R)) lr([ (dif^(n-1))/(dif t^(n-1)) (cosh t)^(-2) ]^2) dif t = (-1)^(n-1) 2^(2n+1) B_(2n) $，
  其中 $B_(2n)$ 为 Bernoulli 数。特别地，$integral_(bb(R)) (cosh t)^(-4) dif t = 4/3$，$integral_(bb(R)) x^2 (cosh x)^(-1) dif x = pi^3/4$。
]

#proof[前两个积分由留数计算得到；后一个等式把 $(cosh t)^(-2)$ 的 Fourier 变换在原点的各阶导数与 Bernoulli 数的 Euler 公式相比较。]

半直线上的余弦反演恢复函数本身：$integral_0^infinity cos(q x) / cosh(pi q / 2) dif q = (cosh x)^(-1)$。

函数 $s$ 在 $[-pi, pi]$ 上非负，在 $[0, pi]$ 上严格递减，其导数在 $(0, pi)$ 上等于 $(x cos x - sin x)/x^2$ 且严格为负。于是若 $0 <= delta <= pi/2$ 且 $abs(x) <= pi - 2 delta$，则 $s(pi - 2 delta) <= s(x)$；在 $[-pi, pi]$ 上还有 $s(u) <= exp(-u^2/6 - u^4/180)$，而在 $abs(u) >= pi$ 时 $abs(s(u)) <= 1/4$。

#theorem[sinc 的 $L^p$ 估计][
  对每个 $p >= 2$，
  $ integral_(bb(R)) abs(sin u / u)^p dif u <= pi sqrt(2/p) $，
  且 $integral_(bb(R)) (sin u / u)^2 dif u = pi$。当 $p = 1$ 时积分发散，并且存在 $p in (1, 2)$ 使反向不等式成立。
]

#proof[把积分按 $pi$ 的整数倍分块，用上述锥形下界与指数包络逐块估计，再与 $L^2$ 恒等式比较。]

Euler 的余切级数 $1/x - pi cos(pi x)/sin(pi x) = sum_(k=0)^infinity 2 zeta(2k+2) x^(2k+1)$（$0 < abs(x) < 1$）逐项积分后给出 $ -log(sin x / x) = sum_(k=0)^infinity frac(zeta(2k+2), k+1) (x/pi)^(2k+2) $（$abs(x) < pi$）；在 $x = pi$ 处该级数与调和级数比较而发散，故收敛域不能放宽。

#definition[Binet 核与 Binet 积分][
  设 $K(t) = frac(1/2 - 1/t + 1/(e^t - 1), t)$（在 $t = 0$ 处取值 $0$），并对 $w > 0$ 定义
  $ mu(w) = integral_0^infinity K(t) e^(-w t) dif t $。
]

在 $t > 0$ 上有部分分式展开 $K(t) = sum_(n=0)^infinity 2/(t^2 + (2 pi (n+1))^2)$，因而 $0 < K(t) < 1/12$；其偶 Bernoulli 截断余项严格变号，且绝对值小于首个略去项。

#theorem[Binet 第一公式与 Robbins 界][
  对 $w > 0$，
  $ log Gamma(w) = (w - 1/2) log w - w + log(2 pi)/2 + mu(w) $，且 $0 < mu(w) < 1/(12 w)$。
  若 $n >= 1$ 为整数，则 $n! = sqrt(2 pi n) (n/e)^n e^(mu(n))$，并且
  $ 1/(12 n + 1) < mu(n) < 1/(12 n) $，
  $ abs(e^(mu(n)) - (1 + 1/(12 n))) <= 1/(72 n^2) $。
]

#proof[将部分分式展开代入 Laplace 积分并利用余项的变号性即得第一式；整点处的界由函数方程 $mu(w) - mu(w+1) = (w + 1/2) log((w+1)/w) - 1$ 归纳得到。]

由此得到 Gamma 函数在正半轴上的连续 Stirling 界 $sqrt(2 pi) t^(t-1/2) e^(-t) < Gamma(t) < sqrt(2 pi) t^(t-1/2) e^(-t) e^(1/(12 t))$。在复平面的扇形 $abs(op("arg") s) <= pi - delta$ 内，$log Gamma(s)$ 与其 Bernoulli 截断之差被 $C_(N, delta) norm(s)^(-N)$ 控制，$N$ 任意；带位移的 Appell 型展开在紧位移集上一致，而以 $log u$ 表达的位移乘法近似在上半平面有 $O(norm(u)^(-1))$ 的误差。

在 $bb(R)^D$ 上，Euclid 反演 $I(x) = norm(x)^(-2) x$ 是对合，其变量替换的 Jacobi 因子为 $norm(z)^(-2D)$。因此两点 Riesz–Schwinger 卷积积分在 $0 < a_1, a_2 < D/2$ 且 $a_1 + a_2 > D/2$ 时可积并可精确求值，而三点星三角积分在 $0 < a_i < D/2$ 且 $sum_i a_i = D$ 时可积并取闭式；例如三维且 $a_1 = a_2 = a_3 = 1$ 时其值为 $pi sqrt(pi) / (norm(x_1 - x_2) norm(x_1 - x_3) norm(x_2 - x_3))$。

#theorem[Selberg 积分与 Dixon 交错积分][
  设 $M in bb(N)$，$a, b > 0$，$c >= 0$。Selberg 被积函数在 $[0, 1]^M$ 上可积，其积分可表为 Gamma 函数值的乘积；特别地
  $ integral_([0,1]^2) abs(x_1 - x_0)^2 dif x = 1/6 $。
  对严格递增的结点 $a_0 < ... < a_n$ 与正参数 $s_0, ..., s_n$，Dixon 交错积分在开箱 $product_(i=0)^(n-1) (a_i, a_(i+1))$ 上可积并可精确求值。
]

#proof[两种积分都借助 Lagrange 插值与 Cauchy 行列式构造的微分同胚，化归为 Gamma 与 Beta 积分的乘积。]

其余特殊函数的结果可概括如下。实 Rogers 双重对数满足 Euler 反射公式、Landen 变换与五项函数方程，并取到 $L(1/2) = pi^2/12$ 与 $L((sqrt(5)-1)/2) = pi^2/10$。Hurwitz–Lerch 超越函数在割平面 $bb(C) without [1, infinity)$ 上有幂级数与 Laplace–Mellin 积分表示，关于 $s$ 整纯，并满足 $q$ 重分配恒等式。Steen 的 Mellin–Barnes 函数在水平带内全纯，其 Mellin 变换为 Gamma 乘积。缩放 Wright 函数有 Hankel 围道表示、关于 $s$ 的任意阶指数衰减以及 Laplace 变换。缩放余误差函数 $E(x) = (2/sqrt(pi)) e^(x^2) integral_x^infinity e^(-t^2) dif t$ 满足 $E'(x) = 2x E(x) - 2/sqrt(pi)$，严格递减且严格凸，并有 Komatsu 的两侧代数界。Bessel 函数的 Schläfli 积分表示与 van der Corput 振荡积分估计、sinh 型窗函数的 Bessel Fourier 变换及其指数尾衰减、softmax 的 Jacobi 界与 $1/2$-Lipschitz 性、三次 Hermite 阶梯函数与缩放 softplus 的逼近界、logistic 函数的 $1/4$-Lipschitz 性、双指数平滑 Heaviside 与平滑取整近似的逐点收敛、双曲正弦积分的 Taylor 余项界，也都属于同一类精确估计。

== 完全椭圆积分、余弦积分、库仑波函数与复域 Gamma 函数族

对模 $abs(k) < 1$，Legendre 三角形式的完全椭圆积分定义为
$ K(k) = integral_0^(pi/2) frac(upright("d") theta, sqrt(1 - k^2 sin^2 theta)), quad E(k) = integral_0^(pi/2) sqrt(1 - k^2 sin^2 theta) upright("d") theta. $
被积函数在积分区间上具有正上下界，由此得到全部基本估计。

#theorem[完全椭圆积分的估计][
  对 $abs(k) < 1$ 有
  $ frac(pi, 2) <= K(k) <= frac(pi / 2, sqrt(1 - k^2)), quad frac(pi, 2) sqrt(1 - k^2) <= E(k) <= frac(pi, 2), quad E(k) <= K(k), $
  且 $K(k) > 0$。当 $k != 0$ 时上述不等式均严格。此外 $K$ 在 $(-1, 1)$ 上连续，并在半径 $c < 1$ 的对称闭区间上 Lipschitz 连续。
]

半整数阶环面 Legendre 函数 $frak(Q)_(n - 1/2)(chi)$ 在 $(1, infinity)$ 上可由 $K$ 与 $E$ 显式表出。

#theorem[零模与一阶模的求值][
  对 $chi > 1$ 令 $m = sqrt(frac(2, 1 + chi))$，则
  $ frak(Q)_(-1/2)(chi) = m K(m), quad frak(Q)_(1/2)(chi) = chi m K(m) - (1 + chi) m E(m). $
  特别地 $frac(upright("d"), upright("d") chi) frak(Q)_(-1/2)(chi) = - frac(m E(m), 2 (chi - 1)) < 0$，故 $frak(Q)_(-1/2)$ 在 $(1, infinity)$ 上严格递减。
]

修正余弦积分与余弦积分由
$ "Cin"(x) = sum_(n=0)^infinity frac((-1)^n x^(2(n+1)), 2(n+1)(2(n+1))!), quad "Ci"(x) = gamma + log abs(x) - "Cin"(x) $
给出，后一式对 $x != 0$ 成立而在 $x = 0$ 处取 $0$。级数对一切实数收敛，并可改写为双阶乘形式；它与积分表示
$ "Cin"(x) = integral_0^x frac(1 - cos t, t) upright("d") t $
一致。因此 $"Ci"'(x) = frac(cos x, x)$，$"Ci"$ 在正半轴上连续，在 $x -> 0^+$ 时趋于 $-infinity$，在 $x -> +infinity$ 时趋于 $0$，且
$ "Ci"(x) = lim_(R -> +infinity) lr(( - integral_x^R frac(cos u, u) upright("d") u )). $
其导数为 $"Cin"'(x) = frac(1 - cos x, x)$（在 $x = 0$ 处取 $0$）。反复分部积分给出渐近展开，例如 $abs("Ci"(x) - frac(sin x, x)) <= frac(2, x^2)$，八阶展开的余项满足 $abs(R_9(x)) <= frac(9!, x^9)$。

#theorem[正零点的分布与渐近][
  对每个 $k in bb(N)$，$"Ci"$ 在 $(k pi, k pi + pi/2)$ 内恰有一个零点 $c_k$，在后半周期上无零点；于是正零点恰为严格递增并趋于 $+infinity$ 的序列 $(c_k)_(k in bb(N))$，且 $c_k$ 与 $k pi$ 渐近等价。令 $t = k pi$，则 MacLeod 的七阶展开
  $ c_k = t + frac(1, t) - frac(16, 3 t^3) + frac(1673, 15 t^5) - frac(507746, 105 t^7) + cal(O)(t^(-9)) $
  成立。相邻零点之差不是常数，而沿 $x = k pi$ 有 $lim_(k -> infinity) ("Cin"(k pi) - log(k pi)) = gamma$。零点分布的证明依赖于半周期上的符号结构：$(-1)^k "Ci"$ 在 $(k pi, k pi + pi / 2]$ 上严格递增，且 $(-1)^(k+1) "Ci"(k pi) > 0$。
]

对 $L >= 0$、Sommerfeld 参数 $eta in bb(R)$ 及 $z > 0$，记库仑相位 $sigma_L(eta) = op("arg") Gamma(L + 1 + i eta)$。出射库仑波函数由 Laplace 积分给出：
$ u_L^+(eta, z) = frac(2^(L+1) e^(-i (sigma_L(eta) + L pi / 2)), norm(Gamma(L + 1 + i eta))) z^(L+1) e^(i z) integral_0^infinity e^(-2 z t) t^(L + i eta) (1 + i t)^(L - i eta) upright("d") t, $
入射波为其复共轭，而 $u_L^+ = e^(-i sigma_L(eta)) (G_L + i F_L)$ 给出正则与不规则库仑函数；零电荷情形有 $u_0^+(0, z) = e^(i z)$。

#theorem[库仑微分方程与大自变量渐近][
  $u_L^+(eta, z)$ 在正半轴上二阶可微，满足
  $ -frac(upright("d")^2, upright("d") z^2) u_L^+(eta, z) + lr((frac(2 eta, z) + frac(L(L+1), z^2) - 1)) u_L^+(eta, z) = 0. $
  当 $z -> +infinity$ 时
  $ u_L^+(eta, z) = e^(i (z - eta ln(2 z) - L pi / 2)) + cal(O)(z^(-1)), quad frac(upright("d"), upright("d") z) u_L^+(eta, z) = i u_L^+(eta, z) + cal(O)(z^(-1)), $
  特别地 $u_L^+$ 有界且最终不为零，其对数导数趋于 $i$。沿 $z = P R$ 的重标度以及半整数阶 Riccati–Hankel 函数 $h_(k+3/2)^+(z) = u_(k+3/2)^+(0, z)$ 有相应的方程与渐近式。
]

#theorem[双伽马差与 Euler Beta 函数的有理界][
  对 $a, b > 0$，
  $ psi(b) - psi(a) = sum_(k=0)^infinity frac(b - a, (a + k)(b + k)). $
  当 $x > 0$ 且 $0 < s < 1$ 时 $frac(1 - s, x + s) < psi(x + 1) - psi(x + s)$，当 $s > 1$ 时不等号反向；以部分和加尾项迭代可改进此界。对 $x, y in (0, 1]$，
  $ frac(x + y - x y, x y) <= B(x, y) <= frac(x + y, x y (1 + x y)), $
  且下界取等当且仅当 $x = 1$ 或 $y = 1$；在开正方形上另有 Alzer 的严格有理上界。
]

多伽马函数方面，$lim_(x -> 0^+) x^(m+1) psi^((m))(x) = (-1)^(m+1) m!$，而 Turán 比
$ R_n(x) = frac((psi^((n+1))(x))^2, psi^((n))(x) psi^((n+2))(x)) $
在正半轴上严格递减，值域恰为 $(frac(n, n+1), frac(n+1, n+2))$；其依据是权重之比严格递增时 Laplace 变换之比严格递增。Yang 的对数逼近
$ cal(L)(x, a) = frac(1, 90 a^2 + 2) log lr((x^2 + x + frac(3 a + 1, 3))) + frac(45 a^2, 90 a^2 + 2) log lr((x^2 + x + frac(15 a - 1, 45 a))) $
对 $x$ 的一阶与二阶导数皆为有理函数，且关于参数 $a$ 严格递减。临界参数满足
$ frac(1, 15) < frac(2, 5) < a_3 < a_2 < a_1 < frac(4, 5), quad a_1 = frac(40 + 3 sqrt(205), 105), $
并且对 $x > 0$ 有
$ cal(L)_x(x, a_1) < psi^((1))(x + 1) < cal(L)_x(x, a_2); $
两端都是最佳可能的：左端不等式对所有 $x > 0$ 成立当且仅当 $a_1 <= a$，右端不等式对所有 $x > 0$ 成立当且仅当 $a <= a_2$。

复域指数对是满足 $a - a' in bb(Z)$ 的 $(a, a') in bb(C)^2$，其加法构成群 $Lambda subset.eq bb(C)^2$。记实权 $floor(bold(a)) = frac(op("Re")(a + a'), 2)$，幂函数
$ z^bold(a) = abs(z)^((a + a') / 2) lr((z / norm(z)))^(a - a') $
在 $z = 0$ 处取 $0$。它对底数的乘除与指数的加法均为同态，模为 $norm(z)^(2 floor(bold(a)))$，在穿孔平面上连续且可测；固定底数时它关于指数的复参数是全纯的，而乘以非零复数时 Lebesgue 积分具有伸缩不变性。相应的 Gamma 函数 $Gamma^bb(C)(bold(a))$ 亚纯，在四个整数象限上分段由经典 Gamma 商定义，使可去的 $infinity / infinity$ 型奇点得以消除；它满足移位恒等式与反射恒等式，对共轭不变，并在 $0 < floor(bold(a)) < 1$ 时等于 Gaussian 正则化积分当阻尼趋于零时的极限。

#theorem[复域 Beta 函数与 Dirichlet 积分][
  令 $bold(a), bold(b)$ 为复域指数对。Beta 被积函数在 $bb(C)$ 上可积当且仅当 $0 < floor(bold(a))$、$0 < floor(bold(b))$ 且 $floor(bold(a) + bold(b)) < 1$，此时
  $ B^bb(C)(bold(a), bold(b)) = frac(1, pi) integral_(bb(C)) z^(bold(a) - bold(1)) (1 - z)^(bold(b) - bold(1)) upright("d") z = frac(Gamma^bb(C)(bold(a)) Gamma^bb(C)(bold(b)), Gamma^bb(C)(bold(a) + bold(b))). $
  一般地，$n$ 维 Dirichlet 被积函数可积当且仅当每个坐标权为正且总权小于 $1$，此时
  $ integral_(bb(C)^n) product_(j=1)^n t_j^(bold(a)_j - bold(1)) lr((1 - sum_(j=1)^n t_j))^(bold(a)_(n+1) - bold(1)) upright("d") t = pi^n frac(product_(j=1)^(n+1) Gamma^bb(C)(bold(a)_j), Gamma^bb(C)(sum_(j=1)^(n+1) bold(a)_j)). $
  两者都在共轭下不变，并满足平移与伸缩下的卷积恒等式；实权情形下取值为正实数，而非整数自旋的例子给出与经典 Gamma 商一致的具体数值。
]

#proof[
  可积性条件的充分性由各坐标超平面附近的幂函数模的估计给出，必要性则由被积函数在这些超平面上的爆破得到；Gamma 商求值先在 Gaussian 阻尼下计算多项式–Gaussian 型积分，再令阻尼趋于零。
]

== 离散 Bessel 函数、双伽马函数与椭圆特殊函数

设 $n,t in bb(N)$，$c in bb(C)$。离散 Bessel 函数由有限三项式和给出。

#definition[离散 Bessel 函数][当 $n <= t$ 时令
$ I_n^c(t) = sum_(ell = 0)^floor((t-n)/2) frac(t!, ell! (t-2ell-n)! (n+ell)!) lr((c/2))^(2ell+n), quad J_n^c(t) = sum_(ell = 0)^floor((t-n)/2) (-1)^ell frac(t!, ell! (t-2ell-n)! (n+ell)!) lr((c/2))^(2ell+n), $
而当 $t < n$ 时二者均取 $0$。]

在光锥 $n <= t$ 之外两函数恒为零，而在对角线上 $I_n^c(n) = (c/2)^n$。参数反号给出 $I_n^{-c}(t) = (-1)^n I_n^c(t)$，Wick 旋转给出 $J_n^c(t) = (-i)^n I_n^{i c}(t)$，单位参数时有 $I_n^1(k) = 2^{-k} binom(2k, k-n)$（$n <= k$）。对实参数 $c >= 0$，$I_n^c(t)$ 非负，在光锥内且 $c > 0$ 时严格为正。

积分表示来自余弦幂的 Fourier 矩：
$ frac(1, 2pi) integral_{-pi}^{pi} (1 + alpha cos u)^k e^{i n u} dif u = I_n^alpha(k). $
由此得到整体包络估计 $norm(I_n^alpha(k)) <= (1 + norm(alpha))^k$ 与 $abs(J_n^c(t)) <= (sqrt(1+c^2))^t$。相邻阶与相邻时刻满足递推 $I_n^c(k+1) = I_n^c(k) + frac(c, 2)(I_{n-1}^c(k) + I_{n+1}^c(k))$（$n >= 1$）以及 $c(t+1)(J_{m-1}^c(t) + J_{m+1}^c(t)) = 2m J_m^c(t+1)$（$m >= 1$），由它们可推出四步差分约化与 $I$、$J$ 之间的连接恒等式。

#theorem[大时间平稳相位渐近][设 $c > 0$，并令 $theta = op("arccos")((1+c^2)^{-1/2}) in (0, pi/2)$。存在只依赖于 $c$ 的常数 $C > 0$，使得 $J_m^c(t)$ 与其平稳相位主项之差被 $C t^{-3/2} (1+c^2)^{t/2}$ 对 $m,t$ 一致控制。]

#proof[把 $J_m^c(t)$ 写成 $lr((1 + i c cos u))^t$ 的 Fourier 系数，在驻点 $u = plus.minus theta$ 附近用复高斯与四次相位逼近被积函数，在其外部用指数衰减估计控制余项。]

同一展开表明，四步差 $J_{2n}^c(t) - J_{2n+4}^c(t)$ 的主项相消，故在 $sqrt(t)(1+c^2)^{-t/2}$ 的归一化下当 $t -> infinity$ 时趋于 $0$。

#definition[Zamolodchikov 积分表示][设 $b > 0$，$Q = b + b^{-1}$。对 $0 < op("Re") z$ 令
$ op("log") Gamma_b(z) = integral_0^infinity frac(1, t) lr(( frac(e^{-z t} - e^{-Q t/2}, (1 - e^{-b t})(1 - e^{-t/b})) - frac(1, 2)(Q/2 - z)^2 e^{-t} + frac(z - Q/2, t) )) dif t. $
]

被积函数在 $(0, infinity)$ 上可积，故 $op("log") Gamma_b$ 在右半平面全纯，实参数时取实部即得实值版本。平移方程
$ op("log") Gamma_b(z) - op("log") Gamma_b(z+b) = log Gamma(b z) - frac(1, 2) log(2pi) + (1/2 - b z) log b $
给出 $Gamma_b(z) = Gamma_b(z+b) D_b(z)$，其中 $D_b(z) = (2pi)^{-1/2} Gamma(b z) b^{1/2 - b z}$。借此把 $Gamma_b$ 延拓为整个复平面上的亚纯函数，并有 $Gamma_{b^{-1}}(z) = Gamma_b(z)$，$Gamma_b(Q/2) = 1$，以及 $z Gamma_b(z) -> Gamma_b(Q)/(2pi)$（$z -> 0$）。

#theorem[双正弦函数与 Upsilon 函数][设 $b > 0$，$Q = b + b^{-1}$。令 $S_b(z) = Gamma_b(z) / Gamma_b(Q - z)$，$Upsilon_b(z) = (Gamma_b(z) Gamma_b(Q - z))^{-1}$。则 $Upsilon_b(Q - z) = Upsilon_b(z)$，$Upsilon_{b^{-1}}(z) = Upsilon_b(z)$，$Upsilon_b(Q/2) = 1$，且当 $b z in.not -bb(N)$ 时
$ Upsilon_b(z+b) = frac(Gamma(b z), Gamma(1 - b z)) b^{1 - 2 b z} Upsilon_b(z). $]

#proof[反射与对偶由 $Gamma_b$ 的对应恒等式直接得到；平移方程是把 $Gamma_b$ 的平移关系分别用于 $z$ 与 $Q - z$ 后相除。]

在带状域 $0 < op("Re") z < Q$ 内，$Upsilon_b(z)$ 等于其双曲正弦型被积函数之指数积分，并在实轴上严格为正；其零点落在格 $lr(\{-(m b + n b^{-1}) | m,n in bb(N)\})$ 上，而 $Upsilon_b'(0) = 2pi / Gamma_b(Q)^2$。当 $a/b$ 无理时，平移格 $lr(\{x_0 + m a - n b | m,n in bb(N)\})$ 在实轴上稠密；结合单调函数在稠密子集上与连续函数相等即处处相等这一延拓原理，可把许多等式从格点推广到整个区间。

#definition[修正 Jacobi theta 函数与椭圆阶乘][设 $norm(p) < 1$，令 $theta_p(a) = (a; p)_infinity (p/a; p)_infinity$。对 $k in bb(N)$ 定义 $(a; q, p)_k = product_(j=0)^(k-1) theta_p(a q^j)$。]

theta 函数满足反演 $theta_p(a^{-1}) = -a^{-1} theta_p(a)$、反射 $theta_p(p/a) = theta_p(a)$ 与整数平移律 $theta_p(p^k a) = (-1)^k p^{-k(k-1)/2} a^{-k} theta_p(a)$，其零点恰为 $p$ 的整数次幂，并满足 Weierstrass 三项加法公式。椭圆阶乘相应地满足加法律 $(a; q, p)_(m+n) = (a; q, p)_m (a q^m; q, p)_n$、反演律与精确的消失判据；$p = 0$ 时它退化为经典有限 $q$-Pochhammer 符号。借助未归一化的 Euler 裂项恒等式，可对 theta 商作统一的望远镜求和。

以此为基础，椭圆数 $[z]_{a,b;q,p}$ 与椭圆权 $W_{a,b;q,p}(k)$ 由 theta 乘积之比定义，满足基本加法递推与几何和 $sum_(k=0)^(n-1) W_{a,b;q,p}(k) = [n]_{a,b;q,p}$，并有二次差分关系。令 $p = 0$ 得 $a,b;q$-数，再令 $b -> 0$ 或 $a -> infinity$ 分别得到 $a;q$-数与 $(b;q)$-数，最终回到经典 $q$-数。

#theorem[椭圆函数的 theta 乘积刻画][设 $tau$ 满足 $op("Im") tau > 0$，$p = e^{2 pi i tau}$。复平面上以 $1$ 与 $tau$ 为周期的每个亚纯函数 $f$ 都可写成
$ f(x) = c frac(product_(i=1)^r theta_p(a_i e^{2 pi i x}), product_(i=1)^r theta_p(b_i e^{2 pi i x})), $
其中 $c in bb(C)$，$a_i, b_i != 0$ 且 $product_i a_i = product_i b_i$。]

#proof[取 $a_i$、$b_i$ 为 $f$ 的零点与极点在周期格下的代表，所得 theta 商与 $f$ 有相同的零点与极点；两者之商为双周期整函数，因而为常数。]

经 $x mapsto sigma x$ 换元即得一般加法格上的刻画，在乘法坐标 $q = e^{2 pi i sigma}$ 下则给出 Rosengren 的形式。

最后考虑 Legendre 曲线 $y^2 = x(x-1)(x-lambda)$。在割线平面 $bb(C) without [0, infinity)$ 上，第一类与第二类周期为
$ omega_1(lambda) = 2 integral_0^1 frac(dif t, sqrt(t(1-t)) sqrt(1 - t lambda)), quad Phi_1(lambda) = 2 lambda integral_0^1 frac(t dif t, sqrt(t(1-t)) sqrt(1 - t lambda)), $
而 $omega_2$、$Phi_2$ 由虚闭链上相应的积分给出。这些积分绝对可积，可逐项求导，并满足 Picard–Fuchs 方程。

#theorem[整体 Legendre 关系][在 $bb(C) without [0, infinity)$ 上恒有
$ omega_1(lambda) Phi_2(lambda) - omega_2(lambda) Phi_1(lambda) = 8 pi i. $]

#proof[Wronskian 沿 Picard–Fuchs 方程的演化表明该组合为常数；代入 $lambda = -1$ 处的精确值 $omega_1(-1) = Gamma(1/4) sqrt(pi) / Gamma(3/4)$ 与 $Phi_1(-1) = -4 Gamma(3/4) sqrt(pi) / Gamma(1/4)$ 即定出常数。]

周期之比由此给出线性无关判据。同一 Euler 方程技巧还给出 Clausen 平方公式：令 $H(z) = sum_(n=0)^infinity binom(2n, n)^3 (z/64)^n$，$theta = z dif/(dif z)$，则 $H$ 满足三阶正则奇点 Euler 方程
$ (1-z) theta^3 H = z lr((frac(3,2) theta^2 H + frac(3,4) theta H + frac(1,8) H)), $
并由二阶方程解的唯一性推出 $H(4x(1-x)) = lr([{}_2F_1(1/2, 1/2; 1; x)])^2$（$(1-sqrt(2))/2 < x < 1/2$）。于是 $H(4k^2(1-k^2)) = (2/pi)^2 K(k)^2$ 对 $k^2 < 1/2$ 成立，而当 $1/2 < k^2 < 1$ 时左端应换成互补模 $sqrt(1-k^2)$，这说明阈值是精确的。

完全椭圆积分还满足 2、3、5 阶模变换。2 阶情形体现为 Landen 变换，例如在奇异模 $k_2 = sqrt(2) - 1$ 处 $K(sqrt(1-k_2^2)) = sqrt(2) K(k_2)$；3 阶的 Jacobi 变换为
$ K lr((sqrt(frac(u(2+u)^3, (1+2u)^3)))) = (1+2u) K lr((sqrt(frac(u^3(2+u), 1+2u)))) quad (0 < u < 1), $
并有 $E$ 的对应形式；5 阶变换则在 $X_0(10)$ 上由有理根式参数给出。借助这些变换，$K(k) E(k)$ 在 $k_2$、$k_(15)$、$k_(5/3)$ 等奇异模处可化为 $K$ 的平方与 $pi$ 的闭式组合，并满足 Ramanujan–Guillera 型的乘子恒等式。

== Gamma 函数的无穷乘积、对数矩与广义三角函数

Euler 极限公式与反射公式给出 Gamma 函数的一族无穷乘积分解。设 $iota$ 为有限指标集，$u, v : iota -> bb(C)$ 满足 $sum_(i in iota) u_i = sum_(i in iota) v_i$，并设对一切 $i$ 与 $m in bb(N)$ 有 $u_i + m + 1 != 0$ 及 $v_i + m + 1 != 0$。

#theorem[平衡 Euler–Gamma 乘积][
  在上述条件下，
  $ product_(m = 0)^infinity (product_(i in iota) (1 + u_i / (m + 1))) / (product_(i in iota) (1 + v_i / (m + 1))) = (product_(i in iota) op("Gamma")(1 + v_i)) / (product_(i in iota) op("Gamma")(1 + u_i)) $
  且左端的无穷乘积无条件收敛。
]
#proof[对有限截断应用 Euler 极限公式的有限逼近恒等式；平衡条件使指数修正因子相消，而通项与 $1$ 的偏差为 $O(m^(-2))$，故乘积无条件收敛。]

取 $n >= 2$，并利用分解 $T^n + x^n = product_(j = 0)^(n - 1) (T - x zeta_j)$，其中 $zeta_j = exp(i pi (2 j + 1) / n)$ 是 $-1$ 的 $n$ 次根且 $sum_j zeta_j = 0$，便得到 Dieckmann 的 $n$ 次幂乘积恒等式：$product_(m = 0)^infinity (1 + (x / (m + 1 + b))^n)$ 等于由 $op("Gamma")(1 + b)^n$、$b^n + x^n$ 与各 $op("Gamma")(1 + b - x zeta_j)$ 组成的表达式。同理，当 $r^2 = a^2 - b$、$s^2 = a^2 - b + z$ 时，分母为 $m^2 + 2 a m + b$ 的二次倒数多项式乘积等于在 $1 + a plus.minus r$ 与 $1 + a plus.minus s$ 处的四个 $op("Gamma")$ 值之商。反射公式给出 $op("Gamma")(1/2 + z) op("Gamma")(1/2 - z) = pi / cos(pi z)$ 与 $op("Gamma")(1 + z) op("Gamma")(1 - z) = pi z / sin(pi z)$，其双曲形式为
$ sinh(pi z) / (pi z) = product_(m = 1)^infinity (1 + z^2 / m^2), quad cosh(pi z) = product_(k = 0)^infinity (1 + 4 z^2 / (2 k + 1)^2) $
及其奇分母与实变量变体；竖直方向上有 $norm(op("Gamma")(a + 1 + i x))^2 = op("Gamma")(a + 1)^2 product_(m = 0)^infinity (1 + x^2 / (m + 1 + a)^2)^(-1)$。

Gamma 函数的高阶导数可表示为积分的对数矩。

#theorem[高阶导数的对数矩表示][
  对每个 $m in bb(N)$ 与 $s > 0$，核 $t |-> t^(s - 1) (log t)^m e^(-t)$ 在 $(0, infinity)$ 上 Lebesgue 可积，且
  $ op("Gamma")^((m))(s) = integral_0^infinity t^(s - 1) (log t)^m e^(-t) dif t $
]
#proof[在积分号下对指数参数求导，并由对数幂核的可积性验证求导的合法性。]

记 $psi = op("Gamma")' / op("Gamma")$。在 $s = 1$ 处求值得到 $integral_0^infinity log t e^(-t) dif t = -gamma$、$integral_0^infinity (log t)^2 e^(-t) dif t = gamma^2 + pi^2 / 6$、$integral_0^infinity (log t)^3 e^(-t) dif t = -(gamma^3 + gamma pi^2 / 2 + 2 op("zeta")(3))$，以及 $psi^((2))(1) = -2 op("zeta")(3)$；前三阶导数分别由 $psi$、$psi^((1))$、$psi^((2))$ 组合而成。由此得到 Apéry 常数的界 $1 < op("zeta")(3) < 65 / 54$ 与 $6 op("zeta")(3) < pi^2$，其中有理上界由拆出前三项并用望远镜级数控制余项得到。

实 Gamma 函数在正半轴上有唯一临界点 $alpha$，它也是 $psi$ 的唯一正零点，满足 $1 < alpha < 2$，且 $psi(x) > 0$ 当且仅当 $x > alpha$。对复变量取开象限 $Q = lr(\{ z in bb(C) | alpha < op("Re") z and 0 < op("Im") z \})$，其上 $op("Gamma")$ 不取零值。Gauss 级数给出 $op("Re") psi(x + i y) - psi(x)$ 的正项级数表示，因而 $op("Re") psi(x + i y) >= psi(x)$，并在 $x >= alpha$、$y != 0$ 时严格为正；在上半平面还有 $op("Im") psi(x + i y) > 0$ 与 $op("Im") psi(x + i y) <= y / (x^2 + y^2) + (pi / 2 - op("arctan")(x / y))$，特别地 $op("Gamma")$ 在开右半平面内无零点。固定 $x > 0$ 时，$y |-> norm(op("Gamma")(x + i y))$ 在 $[0, infinity)$ 上严格递减；固定 $y != 0$ 时，$x |-> norm(op("Gamma")(x + i y))$ 在 $[alpha, infinity)$ 上严格递增。

#theorem[右半平面的 Stirling 界][
  设 $op("Re") z > 0$。则
  $ abs(log norm(op("Gamma")(z)) - ((op("Re") z - 1 / 2) log norm(z) - op("Im") z op("arg")(z) - op("Re") z + log(2 pi) / 2)) <= 2 / norm(z) $
  并且对任意 $d$ 有 $norm(op("Gamma")(x + i y)) y^d -> 0$（$y -> infinity$），对任意 $c$ 有 $norm(op("Gamma")(x + i y)) / e^(c x) -> infinity$（$x -> infinity$）。
]
#proof[由对数 Gamma 函数的积分表示得到余项估计，再分别令虚部或实部趋于无穷。]

下面转向两参数广义三角函数。

#definition[广义半周期与广义反正弦][
  设 $p, q > 0$。当 $1 < p$ 时令 $pi_(p,q) = 2 / q B(1 - 1 / p, 1 / q)$，当 $p <= 1$ 时令 $pi_(p,q) = infinity$；对 $y in bb(R)$ 定义
  $ op("arcsin")_(p,q)(y) = integral_0^y (1 - abs(s)^q)^(-1 / p) dif s $
]

当 $1 < p$ 时，$op("arcsin")_(p,q)$ 是 $[-1, 1]$ 到 $[-pi_(p,q) / 2, pi_(p,q) / 2]$ 的双射。广义正弦 $sin_(p,q)$ 是它在 $[-1, 1]$ 上逆函数的延拓（$1 < p$ 时按周期作三角波式延拓），广义余弦为 $cos_(p,q) = (sin_(p,q))'$，广义正切为两者之商，它在开半周期上连续、奇且严格递增。对偶参数 $r = p q / (p q + p - q)$ 满足 $1 / p + 1 / r = 1 + 1 / q$；以 $r$ 替换 $p$ 并把被积函数换成 $(1 + abs(s)^q)^(-1 / p)$，即得广义双曲正弦、反双曲正弦与双曲余弦，并在开对偶半周期上有 $cosh_(p,q)(x)^p - abs(sinh_(p,q)(x))^q = 1$。周期常数满足对偶恒等式 $q pi_(p,q) = p^* pi_(q^*, p^*)$（$p^* = p / (p - 1)$）与 Legendre 型恒等式 $pi_(2,q) = 2^(2 / q - 1) pi_(q^*, q)$。此外有反射恒等式，把 $sin_(p,q)$ 在 $z in [0, 2]$ 上的取值表示为参数对 $(q^*, p^*)$ 的广义余弦的幂，$cos_(p,q)$ 在 $[0, 1]$ 上同理，其证明归结为 Beta 函数的 Euler 反射公式。

#theorem[参数重标度的倍角公式][
  设 $1 < q$，且 $x in [0, pi_(q^*, q) / 4)$。则
  $ sin_(2,q)(2^(2 / q) x) = 2^(2 / q) sin_(q^*, q)(x) cos_(q^*, q)(x)^(q^* - 1), quad cos_(2,q)(2^(2 / q) x) = cos_(q^*, q)(x)^(q^*) - sin_(q^*, q)(x)^q $
  且 $sin_(q^*, q)(pi_(q^*, q) / 4)^q = 1 / 2$。
]
#proof[在四分之一周期上把两侧化为广义反正弦的积分表示，并利用 Beta 函数的加倍公式作变量替换。]

#example[Fermat 三次曲线的加法公式][
  取 $(p, q) = (3 / 2, 3)$，并令 $S(t) = sin_(3 / 2, 3)(t)$、$R(t) = cos_(3 / 2, 3)(t)^(1 / 2)$。则在 $[0, pi_(3 / 2, 3) / 2)$ 上有 $S(t)^3 + R(t)^3 = 1$ 与 $R' = -S^2$；由 $R$ 所满足的闭微分方程推出 Dixon 加法公式：当 $u != v$ 时，$S(u + v)$ 由 $S(u)$、$S(v)$、$R(u)$、$R(v)$ 的有理式给出，$u = v$ 时得到倍角公式。
]

同一方法给出参数 $(4 / 3, 4)$ 与 $(2, 4)$（Fagnano 双纽线正弦）的倍角公式，其中 $sin_(4 / 3, 4)(pi_(4 / 3, 4) / 4) = 2^(-1 / 4)$。借助共轭反射对称性把 $(3 / 2, 3)$ 的结果搬到 $(2, 3)$，即得三次情形在整个半周期上的加法与倍角公式。特殊化方面，$sin_(p,p)$ 退化为单参数广义正弦，$sin_(1,2) = tanh$，$sin_(2,2)$、$cos_(2,2)$、$tan_(2,2)$ 为通常的三角函数，而 $sinh_(1,2)(x) = tan x$、$cosh_(1,2)(x) = 1 / cos^2 x$。

== Hilfer 分数阶微积分与 Hölder 微分超越性

设 $E$ 为实赋范空间，$a < b$。对 $alpha > 0$，左端 Riemann–Liouville 分数阶积分由
$ (I_(a^+)^alpha f)(x) = frac(1, Gamma(alpha)) integral_a^x (x - t)^(alpha - 1) f(t) dif t, quad a <= x <= b $
给出。权空间在分数阶积分的算子理论中起基本作用。

#definition[幂权连续空间][
对 $mu in bb(R)$，$C_mu([a, b]; E)$ 由满足如下条件的函数 $f$ 组成：存在 $[a, b]$ 上的连续函数 $g$，使 $g(x) = (x - a)^mu f(x)$ 对一切 $x in (a, b]$ 成立。其范数为
$ norm(f)_(C_mu[a, b]) = sup_(x in (a, b]) norm((x - a)^mu f(x)). $
]

当 $E$ 完备时，$C_mu([a, b]; E)$ 关于此范数是 Banach 空间；当 $a < b$ 时，$f$ 在 $[a, b]$ 上连续当且仅当 $f in C_0([a, b]; E)$ 且 $lim_(x -> a^+) f(x) = f(a)$。相应地可定义加权 $C_mu^n$ 空间，其范数为各低阶导数的 $C_0$ 范数与最高阶导数的 $C_mu$ 范数之和。

#theorem[加权空间上的分数阶积分][
设 $E$ 为实 Banach 空间，$alpha > 0$，$mu < 1$。则 $I_(a^+)^alpha$ 把 $C_mu([a, b]; E)$ 映入自身，并且
$ norm(I_(a^+)^alpha f)_(C_mu[a, b]) <= frac(Gamma(1 - mu), Gamma(1 - mu + alpha)) (b - a)^alpha norm(f)_(C_mu[a, b]). $
此外，对 $alpha, beta > 0$ 有 $I_(a^+)^alpha I_(a^+)^beta f = I_(a^+)^(alpha + beta) f$；若 $mu <= alpha$，则 $I_(a^+)^alpha f$ 连续地延拓到 $[a, b]$；若 $0 < alpha < 1$，则 $I_(a^+)^alpha$ 在 $C_mu([a, b]; E)$ 上单射。
]

#proof[把 $I_(a^+)^alpha f$ 写成 Beta 核的积分，利用 $t |-> (t - a)^(mu - 1) (x - t)^(alpha - 1)$ 在 $[a, x]$ 上的可积性交换积分次序，即得范数估计与半群律。]

对 $0 < alpha < 1$，Caputo 导数为 ${}^C D_(a^+)^alpha f = I_(a^+)^(1 - alpha) f'$；对绝对连续函数有右逆关系 $I_(a^+)^alpha {}^C D_(a^+)^alpha f = f - f(a)$，而阶数降低时核的可积性单调变好。分数阶 L'Hôpital 法则断言：在适当的权空间条件下，两个函数的 Caputo 导数之比趋于 $L$，则函数本身之比也趋于 $L$。作为非线性比较的工具，Bihari 原函数 $B(r) = r_0 + integral_(r_0)^r omega(s) dif s$ 在 $(0, infinity)$ 上的反函数非负、在像集上严格单调，并在 $omega$ 线性增长时取遍 $[0, infinity)$。

#definition[Hilfer 分数阶导数][
对 $0 < alpha < 1$ 与 $0 <= beta <= 1$，令 $gamma(alpha, beta) = alpha + beta(1 - alpha)$，并定义
$ D_(a^+)^(alpha, beta) f = tilde(I)_(a^+)^(beta(1 - alpha)) frac(upright("d"), upright("d") x) tilde(I)_(a^+)^((1 - beta)(1 - alpha)) f, $
其中零阶的 $tilde(I)$ 取恒等算子。于是 $beta = 0$ 给出 Riemann–Liouville 导数，$beta = 1$ 给出 Caputo 导数。
]

记 $C_(1 - gamma)^(alpha, beta)([a, b]; E)$ 为使 $y$ 与 $D_(a^+)^(alpha, beta) y$ 同属 $C_(1 - gamma)([a, b]; E)$ 的函数类，它包含使 $y$ 与 $D_(a^+)^gamma y$ 属于该权空间的函数类。

#theorem[Hilfer 型初值问题与 Volterra 方程的等价性][
设 $0 < alpha < 1$，$0 <= beta <= 1$，且 $y$ 与 $t |-> f(t, y(t))$ 属于 $C_(1 - gamma)([a, b]; E)$。则 $y$ 在 $(a, b)$ 上满足 $D_(a^+)^(alpha, beta) y(x) = f(x, y(x))$ 且 $lim_(x -> a^+) (tilde(I)_(a^+)^(1 - gamma) y)(x) = y_a$，当且仅当
$ y(x) = frac((x - a)^(gamma - 1), Gamma(gamma)) y_a + (I_(a^+)^alpha (t |-> f(t, y(t))))(x), quad x in (a, b]. $
]

#proof[把定义中的复合积分展开，并使用恒等式 $1 - gamma = (1 - beta)(1 - alpha)$；反向则把 $tilde(I)_(a^+)^(1 - gamma)$ 作用于方程后求导，边界项由右极限条件确定。]

更一般地，设尺度函数 $psi in C^1([a, b])$ 满足 $psi'(t) > 0$；此时 $psi$ 严格递增且有连续反函数。相应地
$ (I_(a^+)^(mu; psi) f)(x) = frac(1, Gamma(mu)) integral_a^x psi'(t) (psi(x) - psi(t))^(mu - 1) f(t) dif t, $
而 $C_(gamma; psi)([a, b]; E)$ 以 $(psi(x) - psi(a))^gamma$ 为权。换元 $u = psi(t)$ 给出共轭关系
$ (I_(a^+)^(mu; psi) f)(x) = (I_(psi(a)^+)^mu (f compose psi^(-1)))(psi(x)), $
并把加权空间、范数、算子界与半群律逐一化归为线性尺度的情形；算子范数界中的 $(b - a)^mu$ 相应换成 $(psi(b) - psi(a))^mu$。Mittag–Leffler 函数满足 $c I_(a^+)^(mu; psi)(s |-> E_mu(c (psi(s) - psi(a))^mu))(x) = E_mu(c (psi(x) - psi(a))^mu) - 1$。

高阶情形取 $xi_n(mu, nu) = mu + nu(n - mu)$ 与尺度导数 $delta_psi f = psi'^(-1) f'$，并定义
$ cal(D)_(a^+)^(mu, nu; psi, n) f = tilde(I)_(a^+)^(nu(n - mu); psi) delta_psi^n tilde(I)_(a^+)^((1 - nu)(n - mu); psi) f. $
该导数湮灭全部奇异模态 $(psi(x) - psi(a))^(xi_n - k)$，$1 <= k <= n$。

#theorem[高阶 $psi$-Hilfer 分数阶微积分基本定理][
设 $n >= 1$，$n - 1 < mu < n$，$0 <= nu <= 1$，$xi = xi_n(mu, nu)$。若 $f$ 及其 $psi$-Hilfer 导数属于适当的 $psi$-加权空间，则
$ f(x) = sum_(k=1)^n c_k (psi(x) - psi(a))^(xi - k) + (I_(a^+)^(mu; psi) cal(D)_(a^+)^(mu, nu; psi, n) f)(x), $
其中系数 $c_k$ 由 $f$ 的分数阶积分在端点 $a$ 处的右极限唯一确定。
]

#proof[对 $tilde(I)_(a^+)^(n - xi; psi) f$ 逐阶应用加权一阶微积分基本定理，每一步产生一个奇异边界项，再用尺度导数与 $psi$-分数阶积分的共轭关系化归到线性尺度的情形。]

反向地，当 $nu = 0$ 且权指数小于 $1$ 时有 $cal(D)_(a^+)^(mu, 0; psi, n) I_(a^+)^(mu; psi) f = f$；对 $nu > 0$ 需附加边界消失条件，例如 $f in C^1([a, b]; E)$。取 $nu = 1$ 即得 $psi$-Caputo 的分数阶 Taylor 展开。

最后考虑复平面上的微分代数性。

#definition[微分代数函数][
设 $U subset bb(C)$。称 $f: bb(C) -> bb(C)$ 在 $U$ 上关于 $bb(C)(z)$ 微分代数，若存在 $n$ 与非零多项式 $P in bb(C)[X, Y_0, ..., Y_n]$，使
$ P(z, f(z), f'(z), ..., f^((n))(z)) = 0 quad (z in U); $
若对每个非零多项式都存在 $z in U$ 使该式不成立，则称 $f$ 在 $U$ 上微分超越。
]

微分代数性对取子集封闭，在开集上只依赖于函数在该集上的取值，并可等价地以多项式环或有理函数环为系数来刻画。形如 $frac(P(z), H(z)) e^(Q(z))$ 的函数在任意子集上微分代数。对连通开集上的全纯函数，与依赖于第二个变量的二元多项式复合以及取倒数都保持微分代数性与微分超越性，对数导数亦保持超越性。

#theorem[Hölder 定理][
digamma 函数 $Gamma'/Gamma$、Euler $Gamma$ 函数及其倒数在右半平面 $lr(\{ z in bb(C) | op("Re") z > 0 \})$ 上关于 $bb(C)(z)$ 微分超越；特别地，$Gamma$ 在整个复平面上微分超越。
]

#proof[反设右半平面上存在非零多项式关系；把全纯函数芽嵌入形式 Taylor 级数环，在其中沿 Gamma 函数的递推关系以及代数复合、求逆与对数导数的转移定理反复传递这一关系，最终得到一个非零多项式在该半平面上恒等于零的矛盾。]

== 超几何函数：级数、变换与求和

对 $a in bb(C)$ 与 $n in bb(N)$，记上升阶乘 $(a)_n = product_(k=0)^(n-1) (a+k)$，并约定 $(a)_0 = 1$。它满足分裂公式 $(a)_(m+n) = (a)_m (a+m)_n$、递推公式 $(a)_(n+1) = a (a+1)_n$ 与反射公式 $(1-a-n)_n = (-1)^n (a)_n$；在特征零的域中还有 $(-m)_k / k! = (-1)^k binom(m, k)$。以 $theta = z dif/(dif z)$ 记 Euler 微分算子，则多项式算子 $P(theta)$ 可逐项作用于幂级数：若 $g(z) = sum_(n>=0) c_n z^n$，则 $P(theta) g = sum_(n>=0) P(n) c_n z^n$，并且 $P(theta)(z^c g) = z^c P(theta+c) g$。

#definition[广义超几何级数][设 $p, q in bb(N)$，上参数 $a_1, dots, a_p$ 与下参数 $b_1, dots, b_q$ 为复数，且每个 $b_j$ 都不是非正整数。称
$ sum_(n=0)^infinity frac(product_(i=1)^p (a_i)_n, product_(j=1)^q (b_j)_n n!) z^n $
为广义超几何级数，记作 $""_p F_q (a_1, dots, a_p; b_1, dots, b_q; z)$。当 $p=2$、$q=1$ 时即 Gauss 超几何函数 $""_2 F_1$。]

收敛性由参数的个数决定：若 $p < q+1$，级数在整个复平面上收敛；若 $p = q+1$，收敛半径为 $1$，且当 $op("Re")(sum_j b_j - sum_i a_i) > 0$ 时在 $z=1$ 处绝对收敛；若 $p > q+1$ 且没有上参数是非正整数，则在任何 $z != 0$ 处发散。若某个上参数等于 $-m$，级数退化为次数不超过 $m$ 的多项式并且是整函数；上下参数相同且相应 Pochhammer 因子非零时可以约去。超几何级数满足微分方程 $product_(j=1)^q (theta+b_j-1) y = z product_(i=1)^p (theta+a_i) y$。在 $z=0$ 附近，相应于指数 $1-b_j$ 的局部解形如 $z^(1-b_j)$ 乘以一个参数平移后的超几何级数；当各指数两两之差都不是整数时这些局部解线性无关。相应的单值化特征多项式以 $exp(2 pi i a_i)$ 为根，两个这样的多项式互素当且仅当没有差 $a_i - b_j$ 是整数。

#theorem[Euler 积分表示与解析延拓][设 $op("Re") b > 0$ 且 $op("Re")(c-b) > 0$。则
$ F(a,b;c;z) = frac(Gamma(c), Gamma(b) Gamma(c-b)) integral_0^1 t^(b-1) (1-t)^(c-b-1) (1-z t)^(-a) dif t $
在割平面 $bb(C) without [1, infinity)$ 上全纯，在单位圆盘上与 $""_2 F_1$ 的幂级数一致；特别地，它在实轴上把 $""_2 F_1$ 延拓到 $x<1$，并满足求导公式 $dif/(dif x) _2 F_1 (a,b;c;x) = frac(a b, c) _2 F_1 (a+1,b+1;c+1;x)$。]

#proof[在 $|z|<1$ 上把 $(1-z t)^(-a)$ 展开成二项级数并逐项积分，利用 Beta 函数的递推 $B(b+n, c-b) = frac((b)_n, (c)_n) B(b,c-b)$ 即得幂级数。全纯性由被积函数对 $z$ 的局部一致可微性给出，恒等定理保证它与幂级数在整个割平面上相等。]

#theorem[Gauss 函数的变换与求和][设对一切 $n in bb(N)$ 有 $c+n != 0$。在 $|z|<1$ 上有 Euler 变换
$ ""_2 F_1 (a,b;c;z) = (1-z)^(c-a-b) _2 F_1 (c-a, c-b; c; z) $，
而当 $abs(z/(z-1)) < 1$ 时有 Pfaff 变换
$ ""_2 F_1 (a,b;c;z) = (1-z)^(-a) _2 F_1 (a, c-b; c; z/(z-1)) $。
若此外 $op("Re")(c-a-b) > 0$，则
$ ""_2 F_1 (a,b;c;1) = frac(Gamma(c) Gamma(c-a-b), Gamma(c-a) Gamma(c-b)) $。]

#proof[Euler 变换由积分表示中的变量替换得到，Pfaff 变换是 Euler 变换与上下参数对称性的组合。Gauss 求和是 Euler 积分在 $z=1$ 处的 Beta 积分值；条件 $op("Re")(c-a-b)>0$ 是精确的，在边界情形 $(a,b,c)=(1,1,2)$ 级数退化为调和级数而发散。在 $x in (0,1)$ 上，若 $c-a-b$ 不是整数，同一积分表示还给出 $""_2 F_1$ 在 $z=1$ 附近的两支局部解之间的连接公式。]

#definition[Appell 函数][设 $alpha, beta, beta', gamma in bb(C)$。Appell 第一函数为
$ F_1 (alpha; beta, beta'; gamma; x, y) = sum_(m,n>=0) frac((alpha)_(m+n) (beta)_m (beta')_n, (gamma)_(m+n) m! n!) x^m y^n $，
它在双单位圆盘 $abs(x)<1$、$abs(y)<1$ 上绝对收敛。Appell 第四函数为
$ F_4 (a,b; c_1,c_2; x,y) = sum_(m,n>=0) frac((a)_(m+n) (b)_(m+n), (c_1)_m (c_2)_n m! n!) x^m y^n $，
其绝对收敛域为 $sqrt(abs(x)) + sqrt(abs(y)) < 1$。两者都是 Kampé de Fériet 双变量级数的特例。]

#theorem[$F_1$ 的积分表示、约化与边界值][设 $0 < op("Re") alpha < op("Re") gamma$，且 $abs(x)<1$、$abs(y)<1$。则
$ F_1 (alpha; beta, beta'; gamma; x, y) = frac(Gamma(gamma), Gamma(alpha) Gamma(gamma-alpha)) integral_0^1 t^(alpha-1) (1-t)^(gamma-alpha-1) (1-x t)^(-beta) (1-y t)^(-beta') dif t $。
当 $y=0$ 时它化为 $""_2 F_1 (alpha, beta; gamma; x)$；沿对角线 $y=x$ 时化为 $""_2 F_1 (alpha, beta+beta'; gamma; x)$，特别地在 $gamma = beta+beta'$ 时等于 $(1-x)^(-alpha)$。若 $op("Re")(gamma-alpha-beta') > 0$，则
$ F_1 (alpha; beta, beta'; gamma; x, 1) = frac(Gamma(gamma) Gamma(gamma-alpha-beta'), Gamma(gamma-alpha) Gamma(gamma-beta')) _2 F_1 (alpha, beta; gamma-beta'; x) $。]

#proof[积分表示由二项级数展开后交换求和与积分得到，约化公式来自 Pochhammer 符号的分裂公式。边界值由控制收敛定理令 $y -> 1$ 得到，再在 $x=1$ 处使用 Gauss 求和即得 $F_1$ 在 $(1,1)$ 处的闭式。]

#theorem[经典求和公式][在特征零的域上，Pfaff–Saalschütz 公式给出
$ ""_3 F_2 (-n, A, B; E, 1+A+B-E-n; 1) = frac((E-A)_n (E-B)_n, (E)_n (E-A-B)_n) $。
若 $op("Re")(1+a-b-c-d) > 0$ 且下参数都不是非正整数，Dougall 的非终止 $""_5 F_4 (1)$ 求和把该级数表示为 $Gamma(1+a-b-c-d)$ 与若干 $Gamma$ 因子之比的闭式。设 $q != 0$，基本超几何级数的终止 q-Chu–Vandermonde 公式为
$ ""_2 phi_1 (q^(-m), a; c; q, q) = a^m frac((c/a; q)_m, (c; q)_m) $。]

#proof[Pfaff–Saalschütz 公式由相邻参数递推逐次降低上参数 $-n$ 并归纳得到。Dougall 公式先对 Gamma 正则化的级数作绝对收敛估计，再利用有界右半平面上的全纯函数唯一性定理取极限。q-Chu–Vandermonde 公式是对 $m$ 的归纳，其经典极限 $q -> 1^-$ 由 $frac((q^Y; q)_j, (1-q)^j) -> (Y)_j$ 给出。]

在上述框架之外，还有若干结构性结论。终止的 $""_2 F_1$ 可以去掉分母写成无奇点的多项式，在下参数取非正整数时仍然有定义，并可表示为两个二项级数乘积的系数。复 Gamma 配对 $frac(Gamma((n+i x)/2), Gamma(1+(n-i x)/2))$ 满足指标反号、变量反射与差分方程，其留数与 Stirling 型估计是 de Branges–Wilson 型积分求值的基础。合流超几何函数 $""_0 F_1$ 与 Bessel 函数、$""_1 F_1$ 与 Tricomi 函数 $U$ 分别满足相应的二阶微分方程，并具有大参数渐近 $z^a U(a,b,z) -> 1$。最后，Wendland 径向基函数所对应的 $""_1 F_2$ 级数可展开为 Bessel 函数平方的正系数级数，因而在整条实轴上非负。

== 广义超几何函数

记 $(a)_n = a (a+1) dots (a+n-1)$ 为升阶乘。设 $a_1, dots, a_p$ 与 $b_1, dots, b_q$ 为复数，且每个下参数都不是非正整数。

#definition[广义超几何级数][
${}_p F_q (a_1, dots, a_p; b_1, dots, b_q; z) = sum_(n=0)^infinity frac(product_i (a_i)_n, product_j (b_j)_n n!) z^n . $
当 $p <= q + 1$ 时，该级数在单位圆盘内收敛并定义全纯函数，其 $k$ 阶导数仍是参数各加 $k$ 的同类级数。若 $p = q + 1$ 且平衡余量 $sum_j b_j - sum_i a_i$ 的实部为正，则级数在 $z = 1$ 处绝对收敛，并等于沿半径趋于 $1$ 时的径向极限。]

高斯函数是这一族的核心。

#theorem[高斯函数的基本性质][设 $abs(z) < 1$，且 $c$ 不是非正整数。则 $y = {}_2 F_1 (a, b; c; z)$ 满足
$ z (1 - z) y'' + (c - (a + b + 1) z) y' - a b y = 0 , $
其导数为 $frac(a b, c) _2 F_1 (a + 1, b + 1; c + 1; z)$。当 $0 < a < c$ 时有 Euler 积分表示
${}_2 F_1 (a, b; c; z) = frac(Gamma(c), Gamma(a) Gamma(c - a)) integral_0^1 t^(a - 1) (1 - t)^(c - a - 1) (1 - z t)^(-b) dif t , $
并且有 Euler 变换 ${}_2 F_1 (a, b; c; z) = (1 - z)^(c - a - b) _2 F_1 (c - a, c - b; c; z)$。在 $z = 1$ 处，Chu–Vandermonde 求和给出 ${}_2 F_1 (-m, b; c; 1) = frac((c - b)_m, (c)_m)$。]

#proof[将级数代入方程并比较系数，即得微分方程与导数公式；积分表示由 Euler Beta 积分逐项积分得到，Euler 变换与求和公式则归结为升阶乘的二项恒等式。]

参数相差整数的函数由连续关系线性地联系起来，由此可得一阶导数的恒等式与双线性 Wronskian 恒等式。二次变换把 ${}_2 F_1 (a, b; 2 b; 4 r / (1 + r)^2)$ 化为自变量 $r^2$ 处的超几何函数，其收敛条件 $abs(4 r / (1 + r)^2) < 1$ 等价于 $-3 + 2 sqrt(2) < r < 1$，且这一条件不可改进。模变换给出特殊参数下的代数对应，例如对 $0 <= p < 1$，
${}_2 F_1 (1/2, 1/2; 1; frac(p (2 + p)^3, (1 + 2 p)^3)) = (1 + 2 p) _2 F_1 (1/2, 1/2; 1; frac(p^3 (2 + p), 1 + 2 p)) , $
二次、四次与六次的类似变换及其复数形式同样成立。

#theorem[合流函数的性质][设 $b$ 不是非正整数。则 $M(a, b, z) = {}_1 F_1 (a; b; z)$ 为整函数，满足 Kummer 方程 $z y'' + (b - z) y' - a y = 0$，并满足变换 $M(a, b, z) = e^z M(b - a, b, -z)$ 与 $M(b, b, z) = e^z$。当 $0 < a < b$ 时有 Euler 积分表示，且对一切实 $z$ 有 $M(a, b, z) > 0$；当 $u -> infinity$ 时，
$ u^a M(a, b, -u) -> frac(Gamma(b), Gamma(b - a)) , $
并存在常数 $c, C > 0$ 使 $c (1 + u)^(-a) <= M(a, b, -u) <= C (1 + u)^(-a)$ 对一切 $u >= 0$ 成立。]

微分方程与变换由级数直接验证；积分表示给出正性，负半轴上的渐近则由积分表示中的 Laplace 方法得到。

Kummer 函数关于参数也可逐项求导。设 $0 < a$，$0 < c_1 < c_2$，$x > 0$，则商 $u mapsto M(u, c_1, x) / M(u, c_2, x)$ 关于 $u$ 严格递增；类似地，固定 $0 < a_1 < a_2$ 时，商 $v mapsto M(a_1, v, x) / M(a_2, v, x)$ 关于 $v$ 严格递增。证明的关键是升阶乘的交叉比不等式：当 $0 <= u <= v$ 且 $m <= n$ 时，$(u)_n (v)_m <= (u)_m (v)_n$。Tricomi 函数 $U(a, b, x)$ 是方程的第二个解：当 $a > 0$，$x > 0$ 时 $U(a, b, x) > 0$，$U(a, a + 1, x) = x^(-a)$，其导数为 $-a U(a + 1, b + 1, x)$，并且 $x^a U(a, b, x) -> 1$。

#theorem[正零点的个数][设 $b > 0$。则 $z arrow.r.bar M(a, b, z)$ 的正零点皆为单根，其个数恰为 $ceil(-a)$。按大小排列的第 $m$ 个正零点 $z_m (a, b)$ 关于 $(a, b)$ 光滑，关于 $a$ 严格递增，第一个正零点关于 $b$ 严格递增；并且当 $a -> -(m - 1)^-$ 时 $z_m -> infinity$，当 $a -> - infinity$ 时 $z_m -> 0$。]

#proof[Kummer 方程可写成自伴形式 $(t^b e^(-t) y')' = a t^(b - 1) e^(-t) y$。由 Green 恒等式与 Sturm 振荡理论得到零点的存在性、计数与单性，参数方向的单调性则由零点处的参数 Wronskian 恒等式推出。]

取无上参数的情形得到超贝塞尔函数。归一化超贝塞尔函数 ${}_0 F_m (; sigma_1 + 1, dots, sigma_m + 1; -(x / (m + 1))^(m + 1))$ 是整函数，$m = 0$ 时退化为 $e^(-x)$，$m = 1$ 时化为第一类贝塞尔函数。记 $mu_k (sigma) = product_j (sigma_j + k)^(-1)$，$x_1$ 为其第一个正零点，则当 $sigma_j > -1$ 时
$ (m + 1) mu_1 (sigma)^(-1 / (m + 1)) < x_1 < (m + 1) (mu_1 (sigma) - mu_2 (sigma))^(-1 / (m + 1)) . $
当 $x -> infinity$ 时，其主项是幂函数、指数因子 $e^(x cos(pi / (m + 1)))$ 与一个余弦的乘积，余弦相位的常数项为 $-m / 2 - sum_j sigma_j$；这一展开也由 Mellin–Barnes 围道表示得到。

实参数的 ${}_1 F_2 (a; b_1, b_2; x)$ 在 $a >= 0$、$b_1, b_2 > 0$、$x >= 0$ 时为正，且关于 $x$ 严格递增；${}_2 F_2$ 有 Euler Beta 积分表示。更高阶的 ${}_1 F_2$ 与 ${}_2 F_2$ 具有类似的整性与渐近，例如 ${}_2 F_2 (a_1, a_2; b_1, b_2; z) tilde.eq frac(Gamma(b_1) Gamma(b_2), Gamma(a_1) Gamma(a_2)) z^(a_1 + a_2 - b_1 - b_2) e^z$。加权核 $g(x) = x^beta ({}_1 F_2 (1; (beta + 1)/2, (beta + 2)/2; k^2 x^2 / 4) - 1)$ 满足 $g'' = k^2 g + k^2 x^beta$，并在 $-1 < beta < 0$ 时有 Volterra 积分表示。多变量的 Humbert 函数 $Psi_2$、$Phi_1$、$Phi_3$ 与 Lauricella 函数 $Phi_2^((n))$、$Psi_2^((n))$、$F_D$ 在各自区域内绝对收敛，满足 Euler 型积分表示与合流极限。终止级数方面，Karlsson–Minton 求和、Slater 反演公式、Karp–Prilepkina 求和与 Liu 的 ${}_7 F_6$ 到 ${}_4 F_3$ 变换给出单位幅角处的精确值。
#context metadata(counter(page).get().first()) <pages>
