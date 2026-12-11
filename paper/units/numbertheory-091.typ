== 实解析 Eisenstein 级数、类不变量与 Atkin–Lehner 迹公式

设 $g in "GL"_2^(+)(bb(R))$ 通过分式线性变换作用于上半平面 $cal(H)$，记 $u = sqrt(op("det") g)$，并写 $g dot i = x + i y$，其中 $y > 0$。

#definition[二维 Iwasawa 分解][存在唯一的 $u > 0$、$x in bb(R)$、$y > 0$ 与 $theta in bb(R)$，使得
$ g = u dot mat(delim: "(", sqrt(y), x / sqrt(y); 0, 1 / sqrt(y)) dot mat(delim: "(", cos theta, -sin theta; sin theta, cos theta)) $，
其中 $u = sqrt(op("det") g)$，$x + i y = g dot i$，而旋转因子由 $g$ 的第二行 $(c, d)$ 给出为 $e^(i theta) = (d - i c) / sqrt(c^2 + d^2)$。]

对整数 $q$ 与复数 $s_1, s_2$，Montoro 的特征函数为 $f_(q, s_1, s_2)(g) = u^(s_1 + s_2) y^((s_1 - s_2 + 1) / 2) e^(i q theta)$。它关于左乘正抛物子群 $Gamma_(+)^infinity = chevron.l T chevron.r$ 的元素不变，因而下降为陪集空间 $Gamma_(+)^infinity without "SL"_2(bb(Z))$ 上的函数；求和即得实解析 Eisenstein 级数
$ E f_q(g, s_1, s_2) = sum_(gamma in Gamma_(+)^infinity without "SL"_2(bb(Z))) f_(q, s_1, s_2)(gamma g) $，
其 zeta 完备化为 $E^("♯") f_q = op("zeta")(s_1 - s_2 + 1) E f_q$，单变量截面为 $s |-> E f_q(g, s - 1/2, -s + 1/2)$。

对 $z = x + i y in cal(H)$，平面格 $Lambda_z = bb(Z) z + bb(Z) subset bb(C)$ 的余面积为 $y$，其对偶格为 $Lambda_z^star = (i / y) Lambda_z$。相应的矩阵 $u_z = y^(-1) mat(delim: "(", x^2 + y^2, x; x, 1)$ 对称正定、行列式为 $1$，并满足 $u_z^(-1) = J^T u_z J$，其中 $J = mat(delim: "(", 0, 1; -1, 0)$。在 $op("Re")(s) > 1$ 时，权 $0$ 的截面正是 $u_z$ 的 Epstein zeta 函数。调和 Gaussian theta 级数
$ Theta_(z, +)^(k)(t) = sum_(v in Lambda_z) overline(v)^(2k) "exp"(- pi t abs(v)^2 / y) $
及其以 $v^(2k)$ 代替 $overline(v)^(2k)$ 的变体满足自对偶反演 $Theta_(z, +)^(k)(1 / t) = t^(2k + 1) Theta_(z, +)^(k)(t)$；当 $k >= 1$ 时它们在 $(0, infinity)$ 上连续并在 $t -> infinity$ 时指数衰减，因而与自身组成权 $2k + 1$、根数 $1$ 的强函数方程对。

#theorem[实解析 Eisenstein 级数的解析延拓与函数方程][完备函数 $Lambda_q(g, s)$ 在 $q$ 为奇数时恒为零，在 $q = 0$ 时为 $u_(g dot i)$ 的完备 Epstein zeta 函数，其余情形由 $Gamma$ 因子与 $y$ 的幂给出。它在 $bb(C)$ 上亚纯并满足 $Lambda_q(g, s) = Lambda_q(g, 1 - s)$。相应的 $E^("♯")_("cont") f_q(g, s)$ 在 $q != 0$ 时为整函数；在 $q = 0$ 时于 $s = 1$ 有留数为 $pi$ 的单极点，于 $s = 0$ 取值 $-1$，并在负整数处有平凡零点。当 $q$ 为非零偶数时，平凡零点位于 $-n - abs(q) / 2$。延拓在其整个定义域上仍对左乘 $"SL"_2(bb(Z))$ 不变。]

#proof[权 $0$ 情形归结为 Epstein zeta 函数的延拓与函数方程；一般权由调和 theta 级数的 Poisson 反演给出。奇数权的消失与右旋转等变性来自特征函数中旋转因子的奇偶性。]

Jacobi 的 theta 常数给出椭圆模函数 $lambda(tau) = theta_2(0, e^(pi i tau))^4 / theta_3(0, e^(pi i tau))^4$，它在上半平面处处非零，并可写成水平 $2$ 的 Siegel 函数的四次幂之商。Klein 绝对不变量为 $J(tau) = 4 / 27 dot (1 - lambda(tau) + lambda(tau)^2)^3 / (lambda(tau)^2 (1 - lambda(tau))^2)$。沿虚轴 $tau = i sqrt(r)$，记奇异值 $lambda^*(r) = theta_2(0, e^(-pi sqrt(r)))^2 / theta_3(0, e^(-pi sqrt(r)))^2$，则 $lambda(i sqrt(r)) = lambda^*(r)^2$。Ramanujan 的类不变量 $G_r$ 及其伴侣 $g_r$ 由这些 theta 常数的无穷乘积给出。

#theorem[类不变量与奇异值][对任意 $r > 0$，有 $1728 J(tau) = j(tau)$，从而
$ j(i sqrt(r)) = 64 (4 G_r^24 - 1)^3 / G_r^24 $，且 $lambda^*(r) = sqrt(g_r^24 + 1) - g_r^12$。此外 $G_(1 / r) = G_r$，$g_(4 r) = 2^(1 / 4) g_r G_r$，$lambda^*(r / 4) = 2 sqrt(lambda^*(r)) / (1 + lambda^*(r))$，并且 $lambda^*(1) = 1 / sqrt(2)$、$G_1 = 1$。]

#proof[由 Jacobi 三重积公式与水平 $2$ 的 Siegel 函数的变换律，把 $j$ 表成 $lambda$ 的有理函数，再代入虚轴上的乘积表达式；各恒等式随之化为乘积的代数变形。]

转向模曲线。设 $N >= 1$，$X_0(N)$ 为 $Gamma_0(N)$ 作用于上半平面并添入尖点所得的紧化模曲线，$j_(Gamma_0(N)) : X_0(N) -> hat(bb(C))$ 为经由 $X(1) tilde.eq hat(bb(C))$ 的有限全纯覆盖。拉回给出函数域的嵌入 $bb(C)(j) arrow.r.hook cal(M)(X_0(N))$，Fricke 扭曲则给出模函数 $j_N = j compose W_N$。每点 $x in X_0(N)$ 的局部环给出一个代数位置，由此得到双射 $X_0(N) tilde.eq op("Place")(cal(M)(X_0(N)) / bb(C))$；函数域的代数亏格与曲面亏格一致并有闭公式，其典范 Weil 微分除子等同于 $j_(Gamma_0(N))^*(d t)$ 的除子。

#theorem[Riemann–Roch 同构][设 $k >= 1$。权 $2$ 的亚纯微分形式 $j'(tau) = (d j) / (d tau)$ 在上半平面全纯并满足权 $2$ 的变换律，其在 $tau in cal(H)$ 处的消失阶为 $op("ord")_tau (j') = abs(op("Stab")_("PSL"_2(bb(Z)))(tau)) - 1$，在尖点 $infinity$ 处 $q$ 展开的阶为 $-1$。令 $D_(2 k)$ 为由尖点与 $j'$ 的零点按 $k$ 加权所得的除子，则 $f |-> f / (j')^(k)$ 给出线性同构 $S_(2 k)(Gamma_0(N)) tilde.eq L(D_(2 k))$；$k = 1$ 时 $D_2$ 即典范除子。]

#proof[尖点处 $j'$ 的阶为 $-1$，而 $f$ 在尖点至少一阶消失，故 $f / (j')^(k)$ 落在 $L(D_(2 k))$ 中；反向由上半平面内 $j'$ 的零点阶与 $Gamma_0(N)$ 的椭圆点稳定子阶数相容得到。]

对 $D_(2 k)$ 的次数应用 Riemann–Roch 定理，即得 $dim_(bb(C)) S_(2 k)(Gamma_0(N))$ 的闭式维数公式；例如 $dim_(bb(C)) S_2(Gamma_0(11)) = 1$。

最后设 $N$ 无平方因子，$d parallel N$ 且 $d != 1$。行列式为 $d$、左下元为正的迹零 Atkin–Lehner 矩阵，与判别式 $-4 d$ 且满足 $N divides a$、$2 d divides b$ 的正定二元二次型一一对应；左陪集 $"SL"_2(bb(Z)) / Gamma_0(N)$ 又与各素因子 $p divides N$ 处的射影直线坐标组一一对应。因此这类矩阵的 $Gamma_0(N)$-共轭类有限，其 Hurwitz 和 $sum_M 2 / abs(op("Stab")_(Gamma_0(N))(M))$ 可由二次型枚举。每个这样的 $d$ 给出 $X_0(N)$ 上的 Atkin–Lehner 双全纯对合 $w_d$，它非平凡且不固定任何尖点；内部点被 $w_d$ 固定，当且仅当它由某个 Atkin–Lehner 矩阵的不动点代表。阶 $2$ 的椭圆点仅在 $d = 2$ 时被固定，且从不被迹零矩阵固定；阶 $3$ 的椭圆点恰在 $d = 3$ 时被固定，被迹零矩阵固定也当且仅当 $d = 3$。$w_d$ 的不动点集有限，其基数与带符号的不动点和由上述 Hurwitz 和与椭圆点计数给出。

#theorem[Atkin–Lehner 迹公式][设 $N >= 1$ 无平方因子，$d parallel N$，$d != 1$，$k >= 1$。归一化 Atkin–Lehner 算子 $W_d$ 在 $S_(2 k)(Gamma_0(N))$ 上的迹，等于 $w_d$ 在 $X_0(N)$ 上的带符号不动点之和，即由迹零 Atkin–Lehner 矩阵的 Hurwitz 和以及阶 $2$、阶 $3$ 椭圆点的贡献给出。]

#proof[经 Riemann–Roch 同构把尖点形式看作 $L(D_(2 k))$ 中的截面，在 $w_d$ 的不动点集上作 Lefschetz 型计算；不动点数据由二次型枚举与椭圆点分类给出。]
