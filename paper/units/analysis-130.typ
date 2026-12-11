== Sidon 系、余弦谱空间与谱测度

#definition[$(q, C)$-Sidon 系][
设 $(Omega, mu)$ 为测度空间，$iota$ 为指标集，$q > 0$，$C >= 0$。可测函数族 $gamma_i : Omega -> bb(C)$ 称为 $(q, C)$-Sidon 系，若对任意有限集 $s subset iota$ 与任意标量族 $(a_i)_(i in s)$ 都有
$ (sum_(i in s) abs(a_i)^q)^(1/q) <= C op("ess sup")_omega abs(sum_(i in s) a_i gamma_i (omega)) $。
若存在 $C > 0$ 使之成立，则称其为 $ell_q$-Sidon 系；$q = 1$ 时简称为 Sidon 系。
]

这一条件对指数单调：$0 < q_1 <= q_2$ 时，$(q_1, C)$-Sidon 系必为 $(q_2, C)$-Sidon 系。它对取子族后的重编号、保测映射下的拉回、逐项乘以模一标量以及在零测集上的修改都封闭。单个 Rademacher 符号给出 $(1, 1)$-Sidon 系，而线性相关的常值函数对不构成任何 $ell_q$-Sidon 系。

#theorem[Blei 的 Rademacher 混沌不等式][
设 $d >= 1$。在符号立方体 $lr(\{ -1, 1 \})^bb(N)$ 上赋予乘积 Rademacher 概率测度，则 $d$ 阶经典 Rademacher 混沌
$ gamma_k (omega) = product_(i=1)^d omega(k_i), quad k_1 < dots.h < k_d $
构成 $ell_(2d/(d+1))$-Sidon 系，常数可取为
$ 2 (d!)^((d-1)/(2d)) 3^((d-1)/2) frac(d^d, d!) $。
]
#proof[
先在有限维符号立方体上建立凸角极值原理：齐次 $d$ 次多线性多项式若在所有符号角点上有界，则在整个 $[-1, 1]^N$ 上有界。随后作对称极化，用 Bonami 的 $L^4$–$L^2$ 切片估计控制每一层切片，再以 $d+1$ 项算术–几何平均合并各层，最后把实系数情形拆成复系数情形并过渡到无穷乘积。
]

同一不等式经保测的 $p$ 进评估映射搬到 $[0, 1)$ 上的 Walsh–Rademacher 混沌。更一般地，$p$ 进 Vilenkin 群 $bb(N) -> bb(Z)/p bb(Z)$ 上的 Haar 概率测度是各坐标均匀分布的无穷乘积，其连续特征标恰为按 Paley 编号的 Vilenkin–Crestenson 特征标；Riesz–Rademacher 乘积测度由单坐标密度的部分乘积在弱 $*$ 拓扑下取极限得到，其系数可逐坐标显式算出。

在单位立方体上取未归一化的多维余弦模态 $Phi_k (x) = product_(i=1)^d cos(pi k_i x_i)$，$k in bb(N)^d$。它们在 $bb(R)^d$ 上光滑，逐坐标偶且以 $2$ 为周期，在边界上满足齐次 Neumann 条件，并满足
$ Delta Phi_k = - pi^2 (sum_(i=1)^d k_i^2) Phi_k $
以及积化和差公式 $Phi_j Phi_k = 2^(-d) sum_sigma Phi_(m(sigma))$，其中 $m(sigma)_i$ 按符号模式取 $j_i + k_i$ 或 $abs(j_i - k_i)$。乘以归一化因子 $2^(op("card") lr(\{ i : k_i != 0 \})/2)$ 后，它们构成 $L^2((0,1)^d)$ 的标准正交 Hilbert 基，其线性张成在 $C([0,1]^d)$ 中依一致范数稠密。

以 $w_s(k) = 1 + pi^s (sum_i k_i)^s$ 为权的加权 $ell^1$ 序列空间称为谱 Barron 空间 $cal(B)^s([0,1]^d)$。其元素由绝对收敛的余弦级数 $u(x) = sum_k c_k Phi_k(x)$ 给出，在 $(0,1)^d$ 上有精确的反演公式
$ c_k = 2^(op("card") lr(\{ i : k_i != 0 \})) integral_((0,1)^d) u(x) Phi_k(x) dif x $，
并且连续地嵌入 $C([0,1]^d)$ 与 $L^2((0,1)^d)$。当 $s >= 1$ 时它还连续嵌入一阶 Sobolev 空间 $W^(1,2)$，可逐项求导，负 Laplace 算子把 $cal(B)^(s+2)$ 连续地映到 $cal(B)^s$；当 $s >= 0$ 时逐点乘法使其成为代数，且对 $0 <= s <= t$ 有连续稠密嵌入 $cal(B)^t arrow.r.hook cal(B)^s$。

对 $bb(R)^d$ 上的有限 Borel 测度 $mu$ 记 $hat(mu)(xi) = integral e^(-2 pi i chevron.l xi, x chevron.r) dif mu(x)$。它是连续函数，把卷积化为逐点乘积，并且唯一确定测度。若 $mu$ 为概率测度，$Lambda subset bb(R)^d$ 可数，而指数函数族 $lr(\{ e_lambda : lambda in Lambda \})$ 在 $L^2(mu)$ 中标准正交且张成稠密子空间，则称 $(mu, Lambda)$ 为谱对，此时称 $mu$ 为谱测度。

#theorem[Jorgensen–Pedersen 判据][
概率测度 $mu$ 与子集 $Lambda$ 构成谱对，当且仅当对每个 $xi in bb(R)^d$ 都有
$ sum_(lambda in Lambda) abs(hat(mu)(xi + lambda))^2 = 1 $。
]

特别地，谱对中的指数函数族自动一致离散，因而可数；谱在平移下不变，Dirac 测度与任意单点集构成谱对，而两点集 $lr(\{0, e_0\})$ 上的均匀测度以 $lr(\{0, e_0/2\})$ 为谱。

与谱性对偶的是平移铺砌。正有限测度的 Borel 集 $Omega$ 称为平移瓦，若存在可数集 $T$ 使其平移几乎处处互不相交且覆盖全空间；称为谱集，若 $Omega$ 上归一化的 Lebesgue 测度是谱测度。Fuglede 猜想断言这两者等价；半开单位立方体及其平移由 $bb(Z)^d$ 铺砌并以 $bb(Z)^d$ 为谱，而每个正维数中都存在既非谱集也不铺砌的集合。谱对在乘积下封闭。以局部有限测度代替计数测度即得弱铺砌：若几乎处处有 $mu lr(\{ y : x - y in Omega \}) = bb(1)_(Omega^c)(x)$，则称 $Omega$ 弱铺砌其补；有界谱集必弱铺砌其补，且有界 Borel 集 $E times F$ 弱铺砌其补当且仅当两个因子各自如此。

谱性还有算子论刻画。在 $L^2(Omega)$ 上，方向动量算子 $frac(1, 2 pi i) frac(partial, partial x_j)$ 以光滑紧支函数为核定义稠定对称算子；称 $Omega$ 具有动量延拓性质，若这些算子可延拓为两两强交换的自伴算子族 $H_j$。这样的延拓唯一地生成 $bb(R)^d$ 的强连续酉表示，局部平移引理把它在 $Omega$ 内部与通常的平移等同起来。在连通开集上，每个联合特征空间由单个指数函数张成，故联合特征值谱一致离散、闭且可数。

#theorem[Fuglede–Jorgensen–Pedersen 对应][
设 $Omega subset bb(R)^d$ 为连通开集且 $0 < op("vol")(Omega) < infinity$。则 $Omega$ 具有动量延拓性质当且仅当 $Omega$ 是谱集；此时 $Omega$ 的 Lebesgue 谱与动量延拓的联合特征值谱一一对应。
]
#proof[
正向由给定的 Lebesgue 谱在 $L^2(Omega)$ 上对坐标乘法算子作酉共轭得到交换自伴延拓，唯一性由指数函数张成稠密子空间保证。反向在连通性下用局部 Bochner 谱测度与 Fourier 变换的唯一性，把联合特征空间分解为两两正交的一维指数子空间。
]

作为弱铺砌与鸽巢原理的推论，弱铺砌其补的紧凸体必为凸多面体，紧凸谱集是中心对称的凸多面体，且其每个面也中心对称。谱测度的另一类工具是 Slepian 集中核
$ (2 pi)^(-d) integral_K e^(i chevron.l k, x - x' chevron.r) dif k $，
它在有限体积区域上具有共轭对称性、对角迹公式与正交直和分解，并在一维区间、二维圆盘、三维球与长方体上可化为显式表达式。
