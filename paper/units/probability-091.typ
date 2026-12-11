== 扩散作用量、准势与有限噪声惩罚

设 $b : bb(R)^d -> bb(R)^d$ 为漂移向量场，$sigma : bb(R)^d -> bb(R)^(d times d)$ 为扩散矩阵场。$b$ 在 $x$ 处的 Jacobi 矩阵之迹等于其散度 $op("div") b(x)$。若存在可微函数 $V$ 使 $b = -nabla V$，则称 $b$ 为梯度场；反之，若 $b$ 为 $C^1$ 且其导数在某点非自伴，则 $b$ 不是梯度场，平面情形的判据是 $partial_(x_2) b_1 != partial_(x_1) b_2$。这一障碍是后文区分梯度漂移与非梯度漂移的关键。

#definition[扩散协方差度量][
称 $Q(x) = sigma(x) sigma(x)^"T"$ 为扩散协方差矩阵，并定义逆协方差范数
$ norm(v)_(Q(x)) = sqrt(lr(chevron.l v, Q(x)^(-1) v chevron.r)) $。
矩阵 $Q(x)$ 正定当且仅当 $op("det") sigma(x) != 0$；在紧集上 $norm(v)_(Q(y))^2$ 与欧氏范数平方之间有一致双向估计；若 $J Q(x) J^"T" = 1$，则 $norm(v)_(Q(x)) = norm(J v)$。
]

对局部 Lipschitz 的 $b$，初值问题的解在 $[0, infinity)$ 上唯一；若存在紧的正向不变子水平集，则解整体存在。满足 $gamma(0) = x_0$、$gamma' = b(gamma)$ 且正向收敛于 $x_*$ 的初值点构成 $x_*$ 的吸引域。若 $b$ 为 $C^1$ 且吸引域是 $x_*$ 的邻域，则它是开集；严格 Lyapunov 函数的子水平集包含于吸引域。平面双曲鞍点 $A$ 的特征值之比 $mu(A) = abs(lambda_-(A)) / lambda_+(A)$ 在 $op("det") A < 0$ 时满足 $mu(A) < 1 <=> op("tr") A > 0$。

#definition[Freidlin–Wentzell 作用量与准势][
设 $T > 0$。对绝对连续路径 $phi : [0, T] -> bb(R)^d$ 及其 $L^2$ 弱导数 $u$，令
$ S_T[phi] = 1/2 integral_0^T norm(u(t) - b(phi(t)))_(Q(phi(t)))^2 dif t $，
并对所有可容许的弱导数取下确界，无可容许导数时取 $+infinity$。准势定义为
$ V_(x_R)(x_F) = inf_(T > 0, thin phi(0) = x_R, thin phi(T) = x_F) S_T[phi] $。
]

#theorem[作用量的结构性质][
在 $C^1$ 路径上，$S_T[phi]$ 由速度的经典积分公式给出，且 $S_T[phi] = 0$ 当且仅当 $phi' = b(phi)$，即 $phi$ 是 $b$ 的轨道。两条在衔接点位置相合的可容许路径，其作用量可加。沿 $C^1$ 微分同胚前推 $b$ 与 $Q$，作用量保持不变。当 $Q equiv 1$ 且 $b = -nabla V$ 时，
$ S_T[phi] = 1/2 integral_0^T norm(u(t) - nabla V(phi(t)))^2 dif t + 2 (V(phi(T)) - V(phi(0))) $。
]

#proof[
弱导数几乎处处唯一，故积分与所选见证无关；可加性由积分区间的可分性得到；协变性来自变量替换与 $Q$ 的前推关系；梯度分解由展开平方并对 $lr(chevron.l nabla V(phi), phi' chevron.r)$ 积分得到。
]

#theorem[准势的性质][
三角不等式 $V_(x_1)(x_3) <= V_(x_1)(x_2) + V_(x_2)(x_3)$ 成立；对固定的 $x_R$，函数 $y |-> V_(x_R)(y)$ 在紧凸集上 Lipschitz，从而局部 Lipschitz 且连续。吸引域中的点 $x$ 满足 $V_x(x_*) = 0$。若 $W$ 是 $x_R$ 附近 Hamilton–Jacobi 不等式的严格 $C^1$ 子解，则 $V_(x_R)(x) >= alpha min(W(x), r_0)$，且 $V_(x_R)(x) = 0$ 当且仅当 $x = x_R$；若 $x_L != x_R$ 是另一个吸引域为邻域的平衡点，则 $V_(x_R)(x_L) > 0$ 且 $x_L$ 是其局部极小点。当吸引域 $B(x_R)$ 开、含 $x_R$ 而不含 $x_L$ 时，越过边界的代价不超过 $V_(x_R)(x_L)$，而当 $partial B(x_R) subset overline(B(x_L))$ 时两者相等。
]

#proof[
三角不等式由路径拼接得到；Lipschitz 估计通过在紧凸集上平移路径终点并控制逆协方差范数得到；零代价由沿轨道的作用量为零并取极限得到；下界由沿路径积分耗散不等式得到。
]

有限噪声情形在作用量上附加散度惩罚。设噪声强度为 $sigma$，定义 Onsager–Machlup 作用量
$ tilde(S)_T^sigma[phi] = S_T[phi] + sigma^2/2 integral_0^T op("div") b(phi(t)) dif t $，
并在固定时域上对连接 $x_R$ 与 $x_F$ 的可容许路径取下确界，记作 $tilde(V)_(x_R, T)^sigma(x_F)$。

#proposition[小噪声极限与梯度分解][
当 $sigma -> 0$ 时，$tilde(S)_T^sigma[phi] -> S_T[phi]$；在 $sigma = 0$ 处对所有正时域取下确界即恢复准势 $V_(x_R)(x_F)$。散度惩罚沿拼接路径可加。若 $Q equiv 1$、$b = -nabla V$ 且 $V in C^1$，则 Onsager–Machlup 作用量可写成含 Laplace 算子 $Delta V$ 的 Dürr–Bach 分解，直接形式与时间反演形式等价。
]

#proof[
散度惩罚与 $sigma^2$ 成正比，故极限显然；恒等式 $op("div") (nabla V) = Delta V$ 与 $op("div") (-nabla V) = -Delta V$ 给出分解。
]

#theorem[有限噪声作用量的无界性][
设 $sigma != 0$，$b(x_*) = 0$ 且 $op("div") b(x_*) < 0$。则常值轨道上的作用量等于 $sigma^2/2 T op("div") b(x_*)$，对每个 $T > 0$ 为负，并在 $T -> infinity$ 时趋于 $-infinity$；于是对任意两端点与任意阈值，都存在 $T > 0$ 及连接两端的 $C^1$ 路径，其作用量低于该阈值。反之，若散度有下界 $-D_0$，则固定时域上的作用值集合有下界，并具有由 $D_0$ 给出的双侧估计；若 $W in C^1$ 满足耗散不等式，则有相应的强制性下界。
]

#proof[
常值轨道上速度为零，作用量只剩散度惩罚；沿该轨道延长时域即可使惩罚任意负。下界情形由散度下界直接控制惩罚项，强制性估计则来自对逆协方差范数配方并沿路径积分。
]

例如平面阻尼旋涡场 $b_(gamma, omega)(x_0, x_1) = (-gamma x_0 - omega x_1, omega x_0 - gamma x_1)$：当 $omega != 0$ 时它不是梯度场，散度恒为 $-2 gamma$；当 $gamma > 0$ 且 $sigma != 0$ 时，其无约束时域上的作用量下确界为 $-infinity$，而在每个固定时域 $T$ 上由 $-sigma^2 gamma T$ 控制下界。
