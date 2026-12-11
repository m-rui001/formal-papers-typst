== 分数阶 Sobolev 空间的解析结构

设 $E$ 为有限维实内积空间，维数 $N >= 1$，赋 Lebesgue 测度，并以 $cal(F)$ 记 Fourier 变换。反复使用的分析工具是广义离散 Hölder 不等式：若 $t_1, t_2 >= 0$ 且 $t_1 + t_2 >= 1$，则对非负可和族有
$ sum_k x_k^(t_1) y_k^(t_2) <= (sum_k x_k)^(t_1) (sum_k y_k)^(t_2) $，
指数条件是尖锐的；与二进层集分解及带权积分 Hölder 不等式相结合，它给出分数阶嵌入所需的层集求和界。

#definition[分数阶 Sobolev 空间][设 $s > 0$。$H^s(E)$ 是由满足
$ integral_E (1 + norm(xi)^2)^s abs(cal(F) u (xi))^2 dif xi < infinity $
的 $u in L^2(E)$ 组成的 Hilbert 空间，其齐次半范数记为
$ [u]_s^2 = integral_E (2 pi norm(xi))^(2 s) abs(cal(F) u (xi))^2 dif xi $。]

尺度单调性给出连续嵌入 $H^s(E) arrow.r.hook H^r(E)$（$r <= s$），空间反射 $x mapsto -x$ 是等距自同构。当 $N < 2s$ 时，$H^s(E)$ 连续嵌入 $C_0(E)$，每个元素有唯一的连续代表，逐点求值是连续线性泛函。

#theorem[临界嵌入与局部紧性][设 $0 < s$，$2s < N$，并记 $p_s = 2N / (N - 2s)$。则存在常数 $C > 0$，使
$ norm(u)_(p_s) <= C (norm(u)_2^2 + [u]_s^2)^(1/2) $
对所有 $u in H^s(E)$ 成立，其中 $norm(f)_q$ 表示 $L^q(E)$ 范数；若 $2 <= q < p_s$，则 $H^s(E)$ 中的弱收敛列在任意球上按 $L^q$ 范数强收敛。]

#theorem[Fourier–Gagliardo 等价与收缩性质][设 $0 < s < 1$。存在常数 $c_(N,s) > 0$，使
$ [u]_s^2 = c_(N,s) integral_E integral_E frac(abs(u(x) - u(y))^2, norm(x - y)^(N + 2s)) dif x dif y $。
此外，逐点取绝对值以及与满足 $Phi(0) = 0$ 的 $K$-Lipschitz 函数 $Phi$ 复合都保持 $H^s(E)$，并有 $[Phi(u)]_s^2 <= K^2 [u]_s^2$。]

#theorem[Caffarelli–Silvestre 扩张等距][设 $0 < s < 1$。对 $u in H^s(E)$，令 $cal(E)_s u$ 为上半空间上满足 $-op("div")(y^(1 - 2s) nabla w) = 0$ 且在边界上迹为 $u$ 的 $s$-调和扩张。则
$ integral_0^infinity y^(1 - 2s) integral_E abs(nabla cal(E)_s u (x, y))^2 dif x dif y = k_s [u]_s^2 $，
其中 $k_s = 2^(1 - 2s) Gamma(1 - s) / Gamma(s) > 0$；当 $s = 1/2$ 时 $k_s = 1$。]

分数阶 Laplace 算子在光滑测试函数上由对称二阶差商积分逐点定义，在支集之外化为非奇异外部核积分。对加权尾空间中的函数 $g$，分布配对 $lr(chevron.l (-Delta)^s g, phi chevron.r) = integral_E g(x) (-Delta)^s phi(x) dif x$ 绝对可积；若 $g$ 在开集 $V$ 上几乎处处为零，则 $(-Delta)^s g$ 在 $V$ 上分布为零当且仅当外部核积分 $integral_(V^c) g(z) norm(x - z)^(-(N + 2s)) dif z$ 在 $V$ 上恒为零。区域几何则由边界距离 $d_Omega(x) = op("dist")(x, Omega^c)$ 描述：它是 $1$-Lipschitz 的，在开集内严格为正，内球条件、外球条件与二次障碍函数 $q_(c,R)(x) = op("max")(0, R^2 - norm(x - c)^2)$ 给出边界附近的定量控制；开球满足一致内球条件，而平面单位正方形在角点处不满足内球条件。

#theorem[唯一延拓原理][设 $0 < s < 1$，$V subset E$ 为非空开集。若 $u$ 属于某个 Bessel 势空间 $H^(r,p)(E)$，且 $u$ 与 $(-Delta)^s u$ 在 $V$ 上作为分布同时为零，则 $u$ 在 $E$ 上为零。]

对开集 $Omega$，零外延空间 $tilde(H)^s(Omega)$ 定义为支集紧含于 $Omega$ 的光滑函数在 $H^s(E)$ 中的闭包；相应的商空间给出外部迹空间与区域空间 $H^s(Omega)$、$H_0^s(Omega)$，其对偶是负阶空间 $H^(-s)(Omega)$。在有界区域上，限制的分数阶 Dirichlet 型是强制的，因此存在 $L^2(Omega)$ 的正交特征基，特征值非减并趋于无穷；Galerkin 投影强收敛，并满足由特征值给出的定量余项估计。二阶情形中，$u$ 属于 $H^2(E)$ 当且仅当它有 $L^2$ 弱 Laplace，而位移预解式 $(-Delta + c)^(-1)$ 是连续单射，算子范数不超过 $c^(-1)$。分数阶对数 Laplace 算子的符号 $m_s(xi) = norm(xi)^(2s) op("ln")(norm(xi)^2)$ 有整体下界，球上的积分可精确求出，由此得到 Berezin–Li–Yau 型下界与 Dirichlet 特征值的 Rayleigh–Ritz 变分界。对光滑有界区域，由外部区域上的测量反演外 Dirichlet 问题具有定量的对数稳定性，且这种对数型估计是尖锐的。

#theorem[谐振势下的基态][设 $0 < s <= 1$，$q > 2$ 满足 $(N - 2s) q < 2N$，且 $lambda < lambda_(1,s)$，其中 $lambda_(1,s) > 0$ 是 $(-Delta)^s + norm(x)^2$ 的谱底。记 $K(u) = [u]_s^2$，$P(u) = integral_E norm(x)^2 abs(u(x))^2 dif x$，$M(u) = integral_E abs(u(x))^2 dif x$。则方程
$ (-Delta)^s u + norm(x)^2 u - lambda u = abs(u)^(q - 2) u $
在 $H^s(E) inter L^2(E, norm(x)^2 dif x)$ 中存在非负基态 $u$，它满足 Pohožaev 恒等式
$ (N - 2s) K(u) + (N + 2) P(u) - lambda N M(u) = frac(2N, q) integral_E abs(u)^q dif x $，
且其线性化算子的 Morse 指数为 $1$。]

每个弱解都属于 $L^infinity(E)$ 并有连续代表；强极大值原理断言非零的非负弱解几乎处处严格为正。当参数 $lambda$ 趋于 $lambda_(1,s)$ 时，基态的质量与能量范数趋于零；在由 $(s, lambda)$ 构成的紧参数盒上，基态分支连续且在非退化时是 $C^1$ 的。沿该分支，若质量平方的导数为负，则聚焦分数阶非线性 Schrödinger 方程的基态是轨道稳定的；若该导数为正，则在能量空间局部 Cauchy 适定性的假设下基态是轨道不稳定的。
