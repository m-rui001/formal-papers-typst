== 傅里叶分析：主值奇异积分、环面乘子与格点谱分解

设 $E$ 为 $n$ 维实内积空间，$F$ 为复巴拿赫空间。方向 $v in E$ 上的 Riesz 变换是符号为 $xi mapsto -i lr(chevron.l xi, v chevron.r) / norm(xi)$ 的傅里叶乘子，其空间核 $K_v$ 关于 $y$ 奇、关于 $v$ 也奇，因而在每个环域上的积分为零。径向奇性 $norm(y)^(1-n)$ 在单位球上可积，衰减 $norm(y)^(-n)$ 在球外平方可积，故 $K_v$ 在单位球外属于 $L^2$。

#definition[截断与去奇异化的 Riesz 积分][对 $epsilon > 0$ 与 $x in E$，截断积分为
$ I_epsilon f (x) = integral_(lr(\{ y in E | norm(y) > epsilon \})) K_v (y) f (x - y) dif y $，
去奇异化积分为
$ I f (x) = integral_(norm(y) < 1) K_v (y) (f (x - y) - f (x)) dif y + integral_(norm(y) >= 1) K_v (y) f (x - y) dif y $。]

#theorem[Riesz 变换的主值表示][若 $f in L^2 (E, F)$ 在 $x$ 附近满足局部 Lipschitz 条件，则 $lim_(epsilon -> 0^+) I_epsilon f (x) = I f (x)$；若 $f$ 为 $C^1$ 函数，则主值在每一点存在。进一步，对满足 $f, hat(f) in L^1 (E, F) inter L^2 (E, F)$ 的 $C^1$ 函数，有
$ I f (x) = integral_E (-i lr(chevron.l xi, v chevron.r) / norm(xi)) hat(f) (xi) e^(2 pi i lr(chevron.l x, xi chevron.r)) dif xi $，
且 $L^2$ 意义下的 Riesz 变换与 $I f$ 几乎处处相等。]

#proof[核的奇性使环域上的积分为零，截断积分因而可拆成环域上的去奇异化积分与球外积分；局部 Lipschitz 条件保证前者在 $epsilon -> 0^+$ 时收敛。频率侧公式先在 Schwartz 类上由乘子公式得到，再经逼近推广。]

在负半直线上考虑 Robin 拉普拉斯算子，其边界条件为 $u'(0) + alpha u(0) = 0$。广义特征函数 $K_alpha (k, x) = k cos (k x) - alpha sin (k x)$ 满足 $partial_x K_alpha + alpha K_alpha = -(alpha^2 + k^2) sin (k x)$，由此给出变换 $cal(F)_alpha f (k) = integral_(-infinity)^0 f (x) K_alpha (k, x) dif x$ 的分部积分公式。当 $alpha > 0$ 时反演公式为
$ cal(F)_alpha^(-1) F (x) = integral_0^infinity 2 / (pi (alpha^2 + k^2)) F (k) K_alpha (k, x) dif k $，
并给出半直线上的谱展开；当 $alpha < 0$ 时谱中多出平方可积的束缚态 $phi_alpha (x) = e^(-alpha x)$，它与所有连续谱模态正交。

在 $d$ 维单位环面上，卷积的傅里叶系数逐点相乘，Parseval–Plancherel 恒等式成立。有界符号诱导 $L^2$ 乘子，其算子范数不超过符号的上确界，伴随对应共轭符号；偶的算子值符号诱导 $L^2 (bb(T)^d, E)$ 上的乘子。矩形部分和是投影算子，并依 Pringsheim 意义在 $L^2$ 中收敛。

#theorem[环面上的 de Leeuw 转移与 Mihlin–Hörmander 定理][设 $1 < p < infinity$，$d >= 1$ 且 $2 N > d$。若 $M$ 是 $bb(R)^d$ 上连续有界的符号并诱导有界的 $L^p (bb(R)^d)$ 乘子，则它在 $bb(T)^d$ 上诱导有界的 $L^p$ 乘子，算子范数不超过 $bb(R)^d$ 上的范数。若 $m$ 满足 $N$ 阶 Mihlin 条件（常数为 $A$），则存在只依赖 $d, N, p$ 的常数 $C$ 使相应乘子的 $L^p$ 算子范数不超过 $C A$。]

#proof[高斯窗特征 $x mapsto e^(2 pi i lr(chevron.l k, x chevron.r)) e^(-pi a norm(x)^2)$ 的傅里叶变换是 $a^(-d/2) e^(-(pi / a) norm(xi - k)^2)$，周期化的高斯和把 $bb(R)^d$ 上的配对逼近 $bb(T)^d$ 上的配对。先对有限三角多项式建立范数界，再用三角多项式在 $L^p (bb(T)^d)$ 中的稠密性取极限。]

同一方法给出 $bb(T)^d$ 上尖锐的二进 Littlewood–Paley 不等式。在圆周上，单调乘子满足 Stechkin 界，相移算子的 $L^p$ 范数一致有界，支集宽度为 $N$ 的频带函数的 $L^p$–$L^q$ 范数之比由 $(N + 1)^(1/p - 1/q)$ 控制。

平面 Bravais 格子由线性无关的 $a_1, a_2$ 生成，倒格基 $b_1, b_2$ 满足 $lr(chevron.l a_i, b_j chevron.r) = 2 pi delta_(i j)$。中心倒格原胞 $D^*$ 上的傅里叶系数与 $bb(T)^2$ 上的系数一致，并满足 Parseval 恒等式；倒格周期的 $C^2$ 调和函数必为常数。

#theorem[平面环面上的 Helmholtz–Hodge 分解][设 $F$ 为倒格周期的实解析向量场。则 $F$ 可唯一地（势函数相差常数）分解为 $F = -"grad" psi + "grad"^perp Phi + h$，其中 $psi$ 与 $Phi$ 分别为无旋势与无散势，$h$ 为常值调和部分。]

#proof[实解析周期函数的傅里叶系数按格点范数指数衰减，相应级数可逐项求导。按频率解耦地解出两个势；周期 Poisson 方程 $Delta f = g$ 可解当且仅当 $integral_(D^*) g = 0$，此时解在相差常数的意义下唯一。]

在 $L^2 (E; H)$ 上，平移 $tau_h$ 是强连续的酉算子，Plancherel 变换把它变为乘以调制符号 $xi mapsto e^(i lr(chevron.l h, xi chevron.r))$。于是有界算子平移不变当且仅当其 Plancherel 共轭与所有调制乘子交换，并进一步与所有 Schwartz 乘子交换；特别地每个有界 $L^2$ 傅里叶乘子都平移不变。

#theorem[带限函数的 Bernstein 不等式][设 $sigma >= 0$，$f$ 为连续的 $sigma$-带限函数。则 $f$ 属于 $C^n$，各阶导数仍为 $sigma$-带限，并满足 $norm(f^((n)))_(L^2) <= sigma^n norm(f)_(L^2)$。]

#proof[在频率侧求导对应乘以 $2 pi i xi$，带限性把积分限制在 $abs(xi) <= sigma$ 上，Plancherel 恒等式给出范数界；光滑性由频率积分的绝对收敛得到。]

负阶 Riesz 位势乘子 $(-Delta)^(alpha/2)$ 在频率侧是乘以 $norm(2 pi xi)^alpha$；在 Schwartz 函数与紧支光滑函数上，偶数阶情形等于迭代的负拉普拉斯 $(-1)^m Delta^m$。一维主值 Hilbert 变换是符号 $-i op("sgn")(xi)$ 的乘子，其导数等于一阶 Riesz 位势。

实直线上，$H^1 (bb(R))$ 中函数的逆傅里叶变换属于 $L^1$，且 $norm(cal(F)^(-1) f)_(L^1) <= 1 / sqrt(pi) (norm(f)_(L^2) + norm(f')_(L^2))$。单位帐篷函数是区间示性函数的自卷积，其傅里叶变换为 $op("sinc")(pi xi)^2$；由此光滑化的梯形窗，其傅里叶变换按 $abs(xi)^(-3)$ 衰减。

球面指数积分由 Bessel 函数给出：$integral_(S^(n-1)) e^(-i lr(chevron.l x, omega chevron.r)) dif sigma (omega) = (2 pi)^(n/2) norm(x)^(-nu) J_nu (norm(x))$，其中 $nu = (n - 2) / 2$。由此得到径向函数的 Fourier–Hankel 公式与逐点 Hankel 反演。单位球示性函数的傅里叶变换由一维径向余弦变换给出，其 $L^1$ 范数在半径 $R$ 的球上至少为 $c R^((n-1)/2)$；对至多有 $d$ 个零点的连续 $2 pi$-周期函数，可构造次数 $m$（$2 m <= d$）的三角多项式使其乘积处处非负。

在离散情形，矩形二维 DFT 满足 Parseval–Plancherel 恒等式；沿频率射线的投影把二维阵列约化为一维信号，其 DFT 恰为原阵列在射线上的 DFT 值。多层 Toeplitz 矩阵可零填充地嵌入循环矩阵（要求 $M_k >= 2 n_k - 1$），从而矩阵向量乘积由多轴 FFT 精确计算。

其余结果沿同一主线展开：随机傅里叶特征的 Gram 矩阵无偏地逼近高斯核矩阵，平面 Riesz 能量的 Mattila 傅里叶表示，以及圆盘上 Takenaka–Malmquist 系统的标准正交性。
