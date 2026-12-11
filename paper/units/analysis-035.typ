== 括号演算、框积分与 Brouwer 度

绝对括号 $chevron.l x chevron.r = 1 + abs(x)$ 满足 Peetre 型次乘性，并与欧氏括号相互控制：$sqrt(1 + x^2) <= chevron.l x chevron.r <= sqrt(2) sqrt(1 + x^2)$。对 $p > 1$ 与 $alpha in bb(R)$，函数 $x arrow.r chevron.l x - alpha chevron.r^(-p)$ 可积，积分恰为 $2/(p - 1)$。

#theorem[括号卷积不等式][设 $p, q > 0$，$p + q > 1$ 且 $max(p, q) != 1$。则存在只依赖于 $(p, q)$ 的常数 $c > 0$，使 $x arrow.r chevron.l x - alpha chevron.r^(-p)$ 与 $x arrow.r chevron.l x - beta chevron.r^(-q)$ 的卷积对所有 $alpha, beta in bb(R)$ 有关于 $abs(alpha - beta)$ 的一致衰减界。条件 $max(p, q) != 1$ 最优：$p = q = 1$ 时不存在这样的常数。]

#proof[按 $x$ 相对于 $alpha$ 与 $beta$ 的位置把卷积分成三段，各段用次乘性与负幂的可积性估计；临界情形由 $p = q = 1$ 的直接计算给出。]

对 $q > 1/2$ 及 $a_2 != 0$，函数 $x arrow.r chevron.l a_0 + a_1 x + a_2 x^2 chevron.r^(-q)$ 可积，其积分被只依赖于 $q$ 的常数乘以 $abs(a_2)^(-1/2)$ 控制，这一尺度最优。分数阶 Leibniz 型的括号分裂在 $0 <= s' - s <= 1$ 时常数可取 $1$，$s' - s > 1$ 时失效。

周期情形取 $bb(T)_L = bb(R) / (2 pi L bb(Z))$，频率格 $bb(Z)_L = L^(-1) bb(Z)$ 配归一化计数测度。空间 $H^s(bb(T)_L)$ 由满足 $sum_k chevron.l k / L chevron.r^(2s) abs(hat(f)(k))^2 < infinity$ 的系数序列构成，$s > 1/2$ 时权和在格上一致可和；三角多项式稠密，$t <= s$ 时有压缩包含。

取调制 $tau - alpha (k / L)^3$，Bourgain 空间 $X^(s, b)_(alpha, L)$ 以权 $chevron.l k / L chevron.r^s chevron.l tau - alpha (k / L)^3 chevron.r^b$ 定义为时空频率空间上的平方可积函数空间；$Y^s_(alpha, L)$ 是它取 $b = 1/2$ 时与 $ell^2_k L^1_tau$ 的交，$Z^s_(alpha, L)$ 及其变体取 $b = -1/2$。$Y^s_(alpha, L)$ 的元素可作时间切片，轨迹 $t arrow.r u(t) in H^s(bb(T)_L)$ 连续，且 $norm(u(t))_(H^s) <= (2 pi)^(-1) norm(u)_(Y^s_(alpha, L))$。

#theorem[周期 Airy 线性估计][存在与 $alpha, L, s$ 无关的常数 $C_1 > 0$，使对任意 $f in H^s(bb(T)_L)$ 有
$ norm(eta(t) S_(alpha, L)(t) f)_(Y^s_(alpha, L)) <= C_1 norm(f)_(H^s(bb(T)_L)) $，
其中 $S_(alpha, L)(t)$ 是由相位 $alpha (k / L)^3$ 生成的酉群，$eta$ 是支集含于 $(-2, 2)$、在 $[-1, 1]$ 上恒为 $1$ 的光滑时间截断。]

#proof[截断后的时空 Fourier 系数为 $hat(eta)(tau - alpha (k / L)^3) hat(f)(k)$，而 $hat(eta)$ 有二次衰减，代回 $Y^s_(alpha, L)$ 范数的定义即得。]

多维框积分的参数格包含 Riemann、McShane、Henstock–Kurzweil 与广义 Perron 四种积分。它们对连续线性映射具有函子性，乘积空间上的积分按分量刻画；完备空间中一致收敛且最终可积的函数族，其极限仍可积。

#theorem[McShane–Lebesgue 等价][设 $mu$ 是坐标空间 $bb(R)^iota$ 上的局部有限测度，$f$ 在闭框 $I$ 上 $mu$-几乎处处可测。则 $f$ 在 $I$ 上关于 $mu$ McShane 可积当且仅当它 Lebesgue 可积，此时两个积分相等。]

#proof[先对非负函数证明四种积分与 Lebesgue 积分一致，再作正负分解；向量值情形由范数的框可积性控制。]

几乎处处强可测且范数可积的 Banach 空间值函数 Bochner 可积，并在每种非 Riemann 积分下取同一积分值。Dirichlet 函数在 $(0, 1]$ 上 McShane 可积而 Riemann 不可积；$t^2 sin(t^(-2))$ 的导数 Henstock–Kurzweil 可积却不 McShane 可积。实值函数在紧框上 Riemann 可积当且仅当它有界且几乎处处连续。

框可加映射的框变差在有限分割上可加，Saks–Henstock 不等式控制预分割上误差的绝对和。一维定向原函数满足 Chasles 增量律，不假设绝对可积仍连续，并在被积函数的连续点可微；分部积分与乘子定理给出可积函数与 Lipschitz 函数之积的可积性。

设 $E$ 为有限维实赋范空间，$Omega subset E$ 开，$f : E arrow.r E$ 在 $Omega$ 上连续。整数 $"deg"(f, Omega, p)$ 是把 $E$ 线性同胚到欧氏空间后所得的同调局部度，它与定向的选取无关。

#theorem[度的基本性质][不满足定义条件或纤维不紧时度为零；$"deg"("id", Omega, p) = 1$ 当 $p in Omega$，否则为零；边界上避开 $p$ 的同伦不改变度；若在 $partial Omega$ 上 $norm(g(x) - f(x)) < norm(f(x) - p)$，则 $f$ 与 $g$ 的度相同；包含全部零点的小区域与原区域度相同；若解都满足 $norm(x) <= K$，则半径大于 $K$ 的球上度相同。度非零时方程 $f(x) = p$ 在 $Omega$ 中有解；若所有零点处的 Fréchet 导数可逆，则度为这些导数行列式符号之和。]

#proof[由同调局部度的切除、同伦与基本类前推性质导出；存在性结论是零度情形的逆否命题，行列式符号公式来自正则零点处局部度等于局部指数。]

#theorem[Borsuk 奇度定理][设 $Omega$ 是有限维实赋范空间中有界、开、关于原点对称且含原点的集合，$f$ 在 $overline(Omega)$ 上连续，并在 $partial Omega$ 上满足 $f(-x) = -f(x)$ 与 $f(x) != 0$。则 $"deg"(f, Omega, 0)$ 是奇数，特别地非零。]

#proof[先把边界上的奇映射延拓为整体连续的奇映射，在紧集上用光滑奇映射一致逼近，再以正则值扰动与同伦不变性把度化为对径映射的度。]

作为推论，若 $op("dim") F < op("dim") E$，则球面上的连续映射 $g : E arrow.r F$ 必在一对对径点上取值相同；对径映射的度为 $(-1)^(op("dim") E)$，而边界上的奇性不可省。

对泛函 $J : E arrow.r bb(R)$，临界群 $C_q(J, u_0; R) = H_q(J^a, J^a without {u_0}; R)$，其中 $a = J(u_0)$；任意邻域上的局部临界群由切除与全局临界群同构。严格局部极小点处零次临界群同构于系数对象而正次数临界群消失；赋范空间上的局部极小点若在去心邻域上导数不为零，则自动严格。

#theorem[Amann 梯度度定理][设 $H$ 是有限维实 Hilbert 空间，$J : H arrow.r bb(R)$ 为 $C^2$ 泛函，$Omega subset H$ 有界开，$u_0 in Omega$ 是 $J$ 的局部极小点，并且是 $overline(Omega)$ 中唯一的临界点。则 $"deg"(nabla J, Omega, 0) = 1$。]

#proof[沿负梯度流作形变，把水平集收缩到极小点，再结合切除与同伦不变性；极小点处的 Hessian 可以退化，故不能用行列式符号公式。]

同一结论经 Riesz 梯度算子搬到任意有限维实赋范空间；退化例子 $(x_0^4 + x_1^4)/4$ 的梯度在原点导数为零，单位球上的度仍为 $1$。度对乘积稳定，球面映射的齐次径向扩张的度等于该球面映射的度。
