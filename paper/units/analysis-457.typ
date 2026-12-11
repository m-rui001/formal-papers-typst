== 变分分析的基本原理

设 $X$ 为实赋范空间，$Phi : X -> bb(R)$ 在开集 $D subset X$ 上局部 Lipschitz。

#definition[Clarke 广义梯度][$Phi$ 在点 $x$ 沿方向 $u$ 的广义方向导数是差商的上极限
$ Phi^0 (x; u) = limsup_(w -> x, t -> 0^+) frac(Phi(w + t u) - Phi(w), t) $;
广义梯度 $partial_C Phi(x)$ 是由所有满足 $zeta(u) <= Phi^0 (x; u)$（对一切 $u in X$）的连续线性泛函 $zeta$ 构成的集合。]

#theorem[Clarke 广义梯度的结构][若 $Phi$ 在开集 $D$ 上局部 Lipschitz，$x in D$，则 $partial_C Phi(x)$ 非空、闭、凸且有界，且
$ Phi^0 (x; u) = max lr(\{ zeta(u) | zeta in partial_C Phi(x) \}) $;
又若线段 $lr([x, y]) subset D$ 且 $x != y$，则存在 $tau in (0, 1)$ 与 $zeta in partial_C Phi(x + tau (y - x))$，使 $Phi(y) - Phi(x) = zeta(y - x)$。]

#proof[方向导数关于方向正齐次、次可加且连续，Hahn–Banach 定理给出支撑泛函；中值结论由沿线段的辅助函数与弱紧性得到。]

绝对值函数在 $0$ 处的广义梯度是 $[-1, 1]$，$C^1$ 函数的广义梯度退化为单点集；广义方向导数关于 $(x, u)$ 联合上半连续但一般不连续。对有限维纤维上的积分泛函 $J(y) = integral j(x, y(x)) dif mu$，有 Aubin–Clarke 不等式 $J^0 (y; z) <= integral (j_x)^0 (y(x); z(x)) dif mu$。

与逐点加法对偶的是下确界卷积 $inf_y (f(y) + g(x - y))$：它的严格上图是两个严格上图的 Minkowski 和，凸性随之保持；Fenchel 共轭把下确界卷积化为共轭的逐点相加，精确分解处次微分等于两个次微分的交。

#theorem[Moreau–Yosida 正则化][设 $H$ 为实 Hilbert 空间，$Phi : H -> overline(bb(R))$ 适当、下半连续且实上图凸，$tau > 0$。则每个 $x in H$ 有唯一的邻近点 $P_tau Phi(x)$，包络 $e_tau Phi$ 在 $H$ 上连续可微，梯度为 $tau^(-1) (x - P_tau Phi(x))$；并且
$ x = P_tau Phi(x) + tau P_(tau^(-1)) Phi^* (tau^(-1) x) $,
其中 $Phi^*$ 为 $Phi$ 的 Fenchel 共轭。]

#proof[平行四边形恒等式给出邻近点的存在唯一性与非扩张性，二次下界给出包络的光滑性；分解由共轭与次微分的对偶性得到。]

当 $tau -> 0^+$ 时，$e_tau Phi(x)$ 在有效域上单调下降到 $Phi(x)$，在其外趋于正无穷，同时 $P_tau Phi(x) -> x$。Brézis 链式法则断言：若曲线 $x$ 绝对连续且 $Phi(x(t))$ 有限，则复合函数绝对连续，且几乎处处有 $(dif Phi(x(t))) / (dif t) = lr(chevron.l x'(t), xi(t) chevron.r)$，其中 $xi(t) in partial Phi(x(t))$。

#theorem[Tonelli 直接方法][设 $E$ 为自反实赋范空间，$C subset E$ 非空且序列弱闭，$Phi$ 在 $C$ 上序列弱下半连续。若 $C$ 有界或 $Phi$ 在 $C$ 上范数强制，则 $Phi$ 在 $C$ 上达到下确界；若 $Phi$ 严格凸，则极小点唯一。]

#proof[取极小化序列，由强制性得有界，Eberlein–Šmulian 定理给出弱收敛子列，再由弱下半连续性取极限。]

凸且范数下半连续的泛函由 Mazur 定理自动序列弱下半连续，范数闭凸集序列弱闭；二次增长使极小化序列依范数收敛到唯一极小点。Ekeland 原理给出定量版本：完备度量空间中，$epsilon$-极小点附近存在严格极小点，距离不超过 $sqrt(epsilon)$；由此得到斜率趋于零的极小化序列，在光滑 Banach 空间上即 Palais–Smale 序列，而完备性恰是 Ekeland 原理、Caristi 不动点定理与 Takahashi 定理成立的充要条件。山路定理断言：若 $C^1$ 泛函在某球面上有严格障碍，则在山路水平上存在 Palais–Smale 序列，该水平满足 Palais–Smale 条件时被达到。

泛函列的稳定性由 Mosco 收敛刻画：它要求弱收敛序列满足下极限不等式，并存在依范数收敛的恢复序列；它蕴含范数 $Gamma$-收敛，有限维时二者等价。自反空间上一致强制的 Mosco 收敛泛函列的极小值收敛且极限达到下确界，Moreau–Yosida 包络逐点收敛、邻近点强收敛。Lions 集中紧性引理则把非负可积函数列按质量分为消失、紧性与二分三种情形。

#theorem[变分不等式的可解性][设 $V$ 为完备实内积空间，$K subset V$ 非空闭凸，$B$ 为 $V$ 上的强制连续双线性形式。则对每个连续线性泛函 $ell$，变分不等式 $u in K$，$ell(v - u) <= B(u, v - u)$（$v in K$）有唯一解；当 $B$ 对称时，这等价于在 $K$ 上极小化 Dirichlet 能量。]

更一般地，设 $A$ 为自反空间上取值于对偶的半连续单调算子；Browder–Minty 定理给出相应变分不等式的存在性，Minty 引理把解刻画为对一切 $v in K$ 有 $0 <= (A v - ell)(v - u)$，严格单调性给出唯一性，强制性与伪单调性给出满射性。

变分法从 Du Bois-Reymond 引理开始：Hilbert 空间中 $C^1$ 曲线的作用量对固定端点变分驻定，蕴含积分形式的 Euler–Lagrange 方程与自由端点的自然边界条件，联合凸性保证驻定性即全局极小。全导数给出零 Lagrange 量：一维时 $B(q, t) v + C(q, t)$ 为零 Lagrange 量当且仅当 $partial_2 B = partial_1 C$，高阶情形 Euler–Lagrange 算子零化一切全散度。Herglotz 作用量的一阶变分给出广义 Euler–Lagrange 方程，二阶变分经指数规范变换化为自伴 Jacobi 算子；Sturm–Liouville 二次型在第一共轭点之前正定，并给出 Wirtinger 不等式与 Rayleigh–Ritz 下界。自然力学 Lagrange 量的二次 Killing 张量与相容势函数给出守恒荷，取度量本身即得能量守恒。

函数空间上，Nemytskii 算子在 $L^(q_1) -> L^(q_2)$ 增长条件下范数连续，积分泛函、加权 $L^q$ 幂泛函与 $p$-Dirichlet 能量在 $1 < p < infinity$ 时连续 Fréchet 可微；闭非负对称二次型在稠密定义域上生成对称压缩半群。有限秩密度矩阵的 Hartree–Fock 能量有精确的二次展开，Müller–Hartree–Fock 交换能隙由动能与迹控制。

#theorem[原子能量的变分原理与半经典上界][对任意自旋重数 $q >= 1$ 与核电荷 $Z$，中性原子的量子基态能量不超过在全部容许单粒子密度矩阵上取的中性 Hartree–Fock 基态能量；对固定 $q$ 与任意 $epsilon > 0$，当 $Z$ 充分大时
$ E_"HF" (q, Z) <= (q/2)^(2/3) Z^(7/3) (e_"TF" + epsilon) $。]
