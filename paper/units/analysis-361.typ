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
