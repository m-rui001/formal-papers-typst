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
