== 投影、容量与限制投影

设 $E$ 为有限维实内积空间。秩 $k$ 的投影 Grassmann 流形 $op("Gr")_k(E)$ 由 $E$ 上自伴、幂等且迹为 $k$ 的连续线性自同态组成，它与 $E$ 的 $k$ 维线性子空间一一对应，是算子空间中的闭有界集，并且非空当且仅当 $k <= op("dim") E$；取正交补则把它送到余维数为 $k$ 的投影 Grassmann 流形。对自同态 $A$ 记平方 Hilbert–Schmidt 范数 $norm(A)_"HS"^2 = op("tr")(A^* A)$，它在任一标准正交基 $b_i$ 下等于 $sum_i norm(A b_i)^2$，并满足 $norm(A v)^2 <= norm(A)_"HS"^2 norm(v)^2$ 与 $norm(A)^2 <= norm(A)_"HS"^2$。

#theorem[倾斜–迹恒等式][设 $P, P_0 in op("Gr")_k(E)$，$P_0^perp$ 为 $P_0$ 的余投影，则
$ norm(P - P_0)_"HS"^2 = 2 (k - op("tr")(P P_0)) = 2 op("tr")(P P_0^perp) $，
且 $norm(P P_0^perp)_"HS"^2 = frac(1, 2) norm(P - P_0)_"HS"^2$。]

以 $op("Gr")_k(E)$ 为纤维便得到 Allard 的变分理论。

#definition[k-变分][设 $Omega subset E$ 为开集。$E times "End"(E)$ 上的测度 $V$ 称为 $Omega$ 上的 $k$-变分，若它支在 $Omega times op("Gr")_k(E)$ 上，并对任意紧集 $K subset Omega$ 有 $V(K times op("Gr")_k(E)) < infinity$。其空间权测度 $norm(V)$ 是向 $E$ 的投影，密度为 $Theta^k(norm(V), x) = op("liminf")_(r -> 0^+) norm(V)(B(x, r)) / (omega_k r^k)$，其中 $omega_k$ 为 $k$ 维单位球的体积。]

对 $X in C_c^1(Omega; E)$，一阶变分为 $delta V(X) = integral op("tr")(P D X(x)) dif V(x, P)$；若它对所有这样的 $X$ 恒为零，则称 $V$ 平稳。若 $V$ 是可数 $k$-可求长集上带可测重数的 Hausdorff 测度经 $x mapsto (x, Q(x))$ 的推前，则称 $V$ 可求长，重数几乎处处为整数时称为整变分。$k$ 维平面给出的平坦变分是平稳整变分，而集中在一点的变分既不可求长也不平稳。

#theorem[Allard 的 Caccioppoli 倾斜–高度不等式][设 $V$ 是 $Omega$ 上的平稳 $k$-变分，$P_0 in op("Gr")_k(E)$，且闭球 $overline(B(x_0, r))$ 含于 $Omega$。记
$ E_"tilt" = r^(-k) integral_(B(x_0, r) times op("Gr")_k(E)) norm(P - P_0)_"HS"^2 dif V $，
$ E_"height" = r^(-(k+2)) integral_(B(x_0, r) times op("Gr")_k(E)) norm(P_0^perp (x - x_0))^2 dif V $。
则存在只依赖于 $k$ 的常数 $C$，使半径 $r/2$ 处的倾斜超出量不超过 $C$ 倍的半径 $r$ 处的高度超出量；带截断的加权形式为 $integral eta^2 norm(P - P_0)_"HS"^2 dif V <= 8 integral norm(D eta)^2 norm(P_0^perp (x - x_0))^2 dif V$。]

称 $U subset X$ 纯 $k$-不可求长，若它与每个可数 $k$-可求长集的交都是 $cal(H)^k$-零测集；这等价于与每个从 $bb(R)^k$ 的子集出发的 Lipschitz 映射的像相交为零测。零测集、子集、可数并以及 $cal(H)^k$-几乎处处相等的集合都保持这一性质，双 Lipschitz 嵌入保持并反射它；$k = 0$ 时只有空集是纯不可求长的，而在 $n$ 维内积空间中纯 $n$-不可求长恰为体积零集。对偶地，若 Borel 测度 $mu$ 绝对连续于 $cal(H)^k$ 且支在某个可数 $k$-可求长集上，则称它可数 $k$-可求长；这一性质对数乘、限制与可数和封闭。

#theorem[Federer 分解][设 $X$ 为完备的扩张度量 Borel 空间，$cal(H)^k(E) < infinity$。则 $E$ 可写成不交并 $E = R union U$，其中 $R$ 可数 $k$-可求长而 $U$ 纯 $k$-不可求长；若 $E = R_1 union U_1 = R_2 union U_2$ 是两个这样的分解，则 $R_1$ 与 $R_2$ 的对称差是 $cal(H)^k$-零测集。]

Riesz 核 $K_beta(x, y) = d(x, y)^(-beta)$ 的能量 $I_beta(mu)$ 是关于 $mu$ 的二重积分；$E$ 上概率测度能量的下确界的倒数称为 $beta$-容量。$gamma$-Frostman 测度在 $0 <= beta < gamma$ 时具有一致有界的 $beta$-势与有限的 $beta$-能量，而有限 $s$-能量的非零测度给出 $s <= op("dim")_H$。当 $0 < s < op("dim") E$ 时，Plancherel 公式把能量写成 $I_s(mu) = c_(d, s) integral norm(hat(mu)(xi))^2 norm(xi)^(s - d) dif xi$，于是特征函数的幂律衰减 $norm(hat(mu)(xi)) <= C norm(xi)^(-beta/2)$ 给出维数下界 $min(d, beta)$。

#theorem[Frostman 定理][设 $E subset bb(R)^n$ 为解析集。则 $op("dim")_H E$ 等于所有使 $E$ 上存在有限 $s$-能量的非零有限 Borel 测度的 $s >= 0$ 的上确界，也等于使 Riesz $beta$-容量为正的 $beta >= 0$ 的上确界。]

自相似结构由指标集上的转移 $sigma$ 与子集族 $B$ 给出：若每个 $theta in S$ 是某条容许序列的嵌套交 $inter.big_k B(alpha_k)$ 的唯一点且直径趋于零，则称 $(sigma, B)$ 为 $S$ 的自相似覆盖，严格嵌套结构自动给出其嵌套极限集的自相似覆盖。带权形式在可数指标集上以 $sum_(beta in sigma(alpha)) r(beta)^s <= r(alpha)^s$ 一类条件给出 $op("dim")_H S <= s$，而严格嵌套结构配合最终进入的指标集给出正 Hausdorff 测度与反向不等式；$b$-进区间是典型例子，由此重新得到 $op("dim")_H [0, 1] = 1$。在有限离散字母表 $A$ 的序列空间上，加权首差距离 $d_r(x, y) = product_(i < n) r(x_i)$（$n$ 为首个不同位）是超度量并诱导乘积拓扑，词柱集恰为闭球；相应的 Frostman 型引理给出两个字母、均匀权 $1/2$ 时全空间的 Hausdorff 维数为 $1$。

#theorem[限制投影定理][设 $gamma(theta) = frac(1, sqrt(2)) (cos theta, sin theta, 1) in bb(R)^3$。对任意 Borel 集 $K subset bb(R)^3$，对 Lebesgue 几乎处处的 $theta$ 有
$ op("dim")_H pi_(gamma(theta))(K) = min (op("dim")_H K, 1) $。]

对任意方向 $v$，恒有 $op("dim")_H pi_v(s) <= min (op("dim")_H s, 1)$。上述定理的证明把 $bb(R)^3$ 中的板状 Schwartz 波包作二进 Littlewood–Paley 频率分解，经圆锥到抛物锥的线性变换得到频率不相交的波包族，再用 Frostman 二进覆盖与 Borel–Cantelli 引理把坏角集化为可数个覆盖集，其 Lebesgue 测度界由 $ell^2(L^6)$ 型解耦估计给出。$x$ 轴线段与平面大圆的例子说明“几乎处处”与非平面假设都不可减弱。

其余几何测度论工具在同样的框架下给出：有限测度的有界 Lipschitz 距离在紧空间上与弱收敛等价，并给出推前比较与 Dirac 测度之间的精确公式；开球 Ahlfors 正则性与闭球正则性等价，并给出不交球打包与 Vitali 覆盖的重数界；子空间球的体积为 $omega_k R^k$，其上 $ell^1$-范数的平均值控制中心的 $ell^2$-范数；Stiefel 流形上的均匀测度使各列具有亚高斯集中；矩形到矩形的质量转移原理与加权 Jarník–Besicovitch 指数给出矩形极限集的维数下界；Ważewski 的连续统参数化定理则把有限长度的预连通集与一维 Hausdorff 测度联系起来。
