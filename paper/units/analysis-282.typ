== 模理论、非幺元 K 理论与类型分解

设 $M$ 为复 Hilbert 空间 $H$ 上的冯·诺依曼代数，$Omega$ 为 $M$ 的循环且分离向量。把 $H$ 看作实 Hilbert 空间，其内积取复内积的实部，并记 $K = overline(M_"sa" Omega)$ 与 $i K = overline(i M_"sa" Omega)$，并以 $P$、$Q$ 记到 $K$、$i K$ 的实正交投影。

#definition[模对象][
令 $R = P + Q$，$T = P - Q$。则 $R$ 是满足 $0 <= R <= 2$ 的复线性正算子，$T$ 是共轭线性的实自伴算子，其模为 $abs(T) = sqrt(R(2 - R))$。模共轭 $J$ 是 $T$ 的极因子，模酉群为 $U_t = ((2 - R) R^(-1))^(i t)$。
]

#theorem[Rieffel–van Daele 实正交对偶][
若 $Omega$ 对 $M$ 循环，则 $K$ 的实正交补是 $overline(i M'_"sa" Omega)$，而 $i K$ 的实正交补是 $overline(M'_"sa" Omega)$。
]
#proof[由 $M$ 与 $M'$ 的对称性及 $Omega$ 的分离性，实内积下的正交性化为算子乘积为零。]

Sakai 的根–尼科迪姆定理在参数 $1$ 处给出线性映射 $Phi : M' -> M$，它满足 $Phi(x') Omega = R(x' Omega)$，且满足对称双线性恒等式
$ chevron.l Omega, y x' Omega chevron.r = frac(1, 2) lr(( chevron.l Omega, Phi(x') y Omega chevron.r + chevron.l Omega, y Phi(x') Omega chevron.r )) $。
对 $x' in M'$ 令 $x = frac(1, 2) Phi(x')$，则有界的 Lyapunov 匹配恒等式
$ (2 - R) x R + R x (2 - R) = abs(T) (J x'^* J) abs(T) $。

一般地，设自伴算子 $R$ 满足 $0 <= R <= 2$ 且 $R$ 与 $2 - R$ 均单射。用连续谱截断与正则化对数作连续函数演算，得到 $E_epsilon(z) = exp(i z ell_epsilon(R))$；令 $epsilon -> 0$ 取强极限即得 $U_t$，它构成强连续的等距单参数群。权函数 $(2 cosh(pi t))^(-1)$ 的带状域 Cauchy 积分恒等式给出 $U_t$ 的积分表示。以该权为密度的弱算子积分 $I_1(A)$ 满足
$ (2 - R) I_1(A) R + R I_1(A) (2 - R) = sqrt(R(2 - R)) A sqrt(R(2 - R)) $，
而齐次方程只有零解，故 $I_1(A)$ 由此唯一确定。谱重标度 $R_lambda = frac(2 lambda R, (2 - R) + lambda R)$ 给出标度律 $U_t(R_lambda) = exp(- i t log lambda) U_t(R)$。特别地，对 $x' in M'$ 有 $I_1(J x'^* J) = frac(1, 2) Phi(x') in M$。

#theorem[Tomita–Takesaki 基本定理][
$J$ 是固定 $Omega$ 的反酉对合，且 $J M J = M'$；$U_t$ 是固定 $Omega$ 的强连续酉群，且对每个 $t in bb(R)$ 有 $U_t M U_(-t) = M$。
]
#proof[由 Lyapunov 匹配恒等式与弱模积分的成员性得 $J M' J subset M$；对 $M'$ 施行同一论证并取伴随得反向包含。模自同构群的情形由同一积分表示与唯一性得到。]

在 K 理论一侧，设 $A$ 为含单位元的复 $C^*$-代数。将各阶矩阵酉群按稳定同伦关系取商，即允许在左上角垫入单位块并要求所得矩阵与恒等矩阵位于同一路径连通分支，得到稳定的拓扑 $K_1$ 群 $K_1(A)$，其群结构由块对角直和给出。$*$-同态与 $*$-同构分别诱导群同态与群同构，；特别地 $K_1(bb(C)) = K_1(M_k(bb(C))) = 0$，且 $K_1(A times B) tilde.eq K_1(A) times K_1(B)$。对非幺元代数 $A$，取单位化 $A^(+1)$ 与标量增广，定义 $"NK"_0(A) = op("ker")(K_0(A^(+1)) -> K_0(bb(C)))$，$"NK"_1(A) = K_1(A^(+1))$；二者函子化并具有同伦不变性，在含单位元的情形分别与 $K_0$、$K_1$ 自然同构。每个 $"NK"_0$ 元素有形如 $[p] - ["diag"(1_n, 0_n)]$ 的规范代表，每个 $"NK"_1$ 元素可由标量部分为 $1$ 的矩阵酉代表；两个投影的 $K_0$ 类相等当且仅当垫入共同的单位块并补零后酉等价。稳定性方面，左上角嵌入 $A arrow.r.hook M_N^"nu"(A)$ 与紧稳定化 $A arrow.r.hook cal(K)_pi(A) subset cal(B)(ell^2(bb(N), H))$ 均在 $"NK"_0$ 与 $"NK"_1$ 上诱导双射，而由等距元给出的共轭 $b |-> S b S^*$ 诱导恒等。

#theorem[Bott 周期性与六项正合列][
对任意非幺元 $C^*$-代数 $A$ 有自然同构 $"NK"_0(A) tilde.eq "NK"_1(S A)$。对任意短正合列 $0 -> I -> A -> B -> 0$，指数连接同态 $op("exp") : "NK"_0(B) -> "NK"_1(I)$ 与指标同态给出完整的六项正合列，其中 $op("ker")(op("exp")) = op("im")("NK"_0(A -> B))$，$op("ker")("NK"_1(I -> A)) = op("im")(op("exp"))$；若两个连接同态均为双射，则中间代数的 $"NK"_0$ 与 $"NK"_1$ 均为零。对 $A$ 的 $*$-自同构 $alpha$，交叉积 $A times_alpha bb(Z)$ 的 Pimsner–Voiculescu 序列的边界映射由 $op("id") - K_*(alpha^(-1))$ 给出，且该序列对等变 $*$-同态自然。
]
#proof[周期同构由平凡 Toeplitz 扩张的指标映射与紧稳定化构造，正合性则由单位化与锥的构造逐项验证。Pimsner–Voiculescu 情形是把 Toeplitz 扩张的边界映射与 $op("id") - K_*(alpha^(-1))$ 认同，再由五引理得到等变不变性。]

在有限迹一侧，中心谱切片把恒等元分成 $K$ 个正交中心投影，使给定的中心正收缩在每片上的取值落在区间 $lr([j/K, (j + 1)/K])$；借助 Murray–von Neumann 比较作极分解补全，并以收缩的 Følner 族控制切片误差，可得弥散有限迹代数的单投影量子化引理。迹配对、Powers–Størmer 不等式与 Halmos 的 $2 times 2$ 酉膨胀为这些估计提供范数工具。

#proposition[Popa 代数穷竭定理][
设 $M$ 为可分的、弥散的、有限的、可注入的冯·诺依曼代数，$tau$ 为其上忠实的超弱–范数极限迹态。则对 $M$ 的任意有限子集与任意 $epsilon > 0$，存在有限维矩阵代数的直和 $product.co_(j) M_(c_j)(bb(C))$ 及其在 $M$ 中的酉共轭，使该有限子集在 $tau$ 诱导的 $L^2$ 范数下以 $epsilon$ 被逼近。
]
#proof[反复使用中心谱切片与单投影量子化，把有限多个元素逐步逼近到同一个矩阵直和子代数之中。]

类型分解方面，可分可注入的冯·诺依曼代数沿中心投影 $z$ 分裂为 AFD 的角 $M_z$ 与没有迹角的角 $M_(1 - z)$；可注入、投影中心或为因子且没有迹角的可分代数是 AFD 的。在可分的 II 型无限代数中，恒等投影是 Murray–von Neumann 无限的。限制到分离的闭不变子空间上是 $*$-同构。

#theorem[纯 III 型代数的投影结构][
设 $M$ 为可分、投影中心且没有迹角的冯·诺依曼代数。则 $M$ 没有非零交换投影，任意非零投影 $p$ 都与 $1$ Murray–von Neumann 等价，从而对任意 $N >= 1$ 存在 $N$ 个和为 $1$ 的等距元。若恒等投影有限，则由二进投影分割得到的归一化维数函数的值域为 $lr([0, 1])$，而没有迹角的因子不含非零有限投影。
]
#proof[无交换投影由迹角的定义排除；精确的对半分割给出二进投影族，取二进部分和的计数即得维数函数，其单调性来自 Murray–von Neumann 比较。]
