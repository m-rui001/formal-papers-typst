== 常微分方程的存在性、比较原理与长期行为

设 $E$ 为实 Banach 空间。本节围绕自治方程 $Z'(t) = P(Z(t))$ 展开，并兼顾非自治、线性与分数阶情形。当右端只在解的轨迹上实解析时，局部理论可由优级数法直接建立。

#theorem[解析 Cauchy 定理][设 $P$ 在 $z_0$ 处实解析。则对任意 $t_0$，存在 $delta > 0$ 及定义在 $(t_0 - delta, t_0 + delta)$ 上的实解析曲线 $Z$，满足 $Z(t_0) = z_0$ 与 $Z' = P compose Z$；这样的解芽唯一。若解在紧区间 $[a, b]$ 上连续且满足方程，则它在 $(a, b)$ 上实解析，并可延拓为包含 $[a, b]$ 的开邻域上的实解析解。]

#proof[在 $z_0$ 的邻域内取收敛幂级数作为控制级数，构造优级数方程并由压缩映射原理求解；唯一性来自同一控制级数给出的差估计。紧区间上的结论由局部定理沿有限覆盖粘合得到。]

右端的解析性不可去掉：标量场 $P(z) = 2 sqrt(abs(z))$ 连续但非解析，零解与 $t mapsto (max(t, 0))^2$ 同为初值问题的解。在有限维空间上，解析向量场的流对初值与时间联合实解析；有界局部 Lipschitz 向场则生成整体流，满足加法法则、时间反演与联合连续性。右端仅连续时，Euler 折线与紧性给出标量情形的 Peano 存在定理；若时间可测、空间连续且被 $L^1$ 函数控制，则 Carathéodory 理论适用。

#theorem[Carathéodory–Peano 存在定理][设 $f(t, x)$ 关于 $t$ 可测，关于 $x$ 几乎处处连续，并被可积函数 $m$ 控制。则从任意初值出发存在连续曲线 $x$，使 $x(t) = x_0 + integral_(t_0)^t f(s, x(s)) dif s$。若进一步有几乎处处非负的可积权 $k$ 使 $norm(f(t, p) - f(t, q)) <= k(t) norm(p - q)$，则解唯一，且相邻解之差满足 $L^1$ 型 Grönwall 估计。]

#proof[存在性由 Nemytskii 算子的可积性与逐次逼近的紧性得到；唯一性对差函数应用积分 Grönwall 不等式。]

对于集合值右端，下半连续且取值非空紧有界时，即使速度集非凸，Bressan 定理仍保证有限维空间中的局部解存在。对标量非自治方程，上下栅栏围成的反漏斗给出解的存在性；当其宽度趋于零且右端关于状态单调不减时解唯一。平面自治场若经 Dulac 函数加权后散度定号，则由 Green 公式排除简单闭轨。

比较原理是非线性估计的核心。设 $omega$ 在 $[0, infinity)$ 上连续、单调不减，$omega(0) = 0$，且在正半轴上严格为正。

#definition[Osgood 模][若对每个 $delta > 0$ 都有 $integral_0^delta 1 / omega(r) dif r = infinity$，则称 $omega$ 为 Osgood 模。]

#theorem[比较原理][设 $u, alpha, beta$ 在 $[a, b]$ 上连续，$beta >= 0$，且 $u(t) <= alpha(t) + integral_a^t beta(s) u(s) dif s$。则 $u(t) <= alpha(t) + integral_a^t beta(s) alpha(s) op("exp")(integral_s^t beta) dif s$；当 $alpha$ 单调不减时，$u(t) <= alpha(t) op("exp")(integral_a^t beta)$。若 $u(t) <= c + integral_a^t beta(s) omega(u(s)) dif s$，则 $u$ 被 $Omega^(-1)(Omega(c) + integral_a^t beta)$ 控制，其中 $Omega(r) = integral_(r_0)^r 1/omega$。特别地，当 $omega$ 为 Osgood 模时，这样的 $u$ 恒为零。]

#proof[线性情形由积分因子得到；非线性情形对 $Omega(u)$ 应用线性估计。后一结论的证明与向量场满足 Osgood 型 Lipschitz 条件时的解唯一性相同。]

由此得到 Osgood 唯一性定理及其在区间、半直线与全直线上的变体；线性模 $r mapsto L r$ 满足条件，而 $r mapsto 2 sqrt(r)$ 不满足，并对应 Peano 分支反例。权函数只需可积时结论仍成立，凹模与可测函数的情形亦然。$L^1 + L^infinity$ 型导数条件则推出半直线上一致连续，从而由广义 Barbalat 引理得到可积解趋于零。

线性理论具有完整的常数变易表示。设 $A(t)$ 为局部可积的有界线性算子族。

#theorem[线性传播子与常数变易][存在传播子 $U(t, s)$，满足 $U(t, t) = 1$、$U(t, r) U(r, s) = U(t, s)$，并关于 $t$ 几乎处处满足 $partial_t U(t, s) = A(t) U(t, s)$。对 $y' = A(t) y + g(t)$、$y(t_0) = x_0$，其唯一整体解为 $y(t) = U(t, t_0) x_0 + integral_(t_0)^t U(t, s) g(s) dif s$。]

#proof[传播子由压缩映射逐段构造，反向传播子给出逆；常数变易公式对两类解的差应用 Grönwall 不等式即得等价性与唯一性。]

周期系数下，单值矩阵的特征值刻画 Floquet 乘子。二阶标量方程 $y'' = q y$ 的温和解由初值唯一确定，其 Wronskian 守恒；四阶双二次方程在 $b < 0$ 时分解为两个 Helmholtz 算子之积，解由双曲与三角四模态唯一表示。相应的高阶 Taylor 步由迭代 Lie 导数给出，并具有 $O(abs(h)^(k+1))$ 的余项估计。

长期行为由 Lyapunov 方法与平均法控制。径向无界的 Lyapunov 函数保证解的整体存在与有界性，严格耗散时得到 Barbashin–Krasovskii 全局渐近稳定性；其正向不变集由切锥的内向条件刻画。正定函数的正向漂移则给出 Chetaev 不稳定性。含小参数 $epsilon$ 的快变场在有限时间 $[0, epsilon^(-1)]$ 上与平均场之差为 $O(sqrt(epsilon))$，在 Hurwitz 平衡点附近则给出无限时间吸引。Caputo 分数阶方程等价于弱奇异 Volterra 方程，在全局 Lipschitz 漂移下整体唯一可解，其线性解由 Mittag–Leffler 函数表示，并满足比较原理与极值原理。沿 Filippov 解，局部 Lipschitz 函数的 Clarke Lie 导数给出非光滑链式法则。
