== 向量测度的卷积、半变差与凸性定理

设 $(X, Sigma)$ 为可测空间，$E$ 为实赋范空间，$mu : Sigma -> E$ 为可数可加向量测度。其半变差由对偶公式给出：$norm(mu)_("sv")(s)$ 等于所有满足 $norm(ell) <= 1$ 的连续线性泛函 $ell in E^*$ 复合所得符号测度 $ell compose mu$ 在 $s$ 上全变差的上确界。半变差对数乘齐次，在可测集上限制时与限制测度相容，对 Dirac 向量测度取 $norm(v)$ 或 $0$；实值符号测度的半变差就是全变差；与连续线性映射复合至多把半变差乘以该映射的算子范数。

#theorem[Bartle–Dunford–Schwartz 夹逼与连续性][对任意子集 $s$ 有
$ sup_(t subset s, t in Sigma) norm(mu(t)) <= norm(mu)_("sv")(s) $；
若 $s$ 可测，则反向有 $norm(mu)_("sv")(s) <= 2 sup_(t subset s, t in Sigma) norm(mu(t))$。
此外 $norm(mu)_("sv")(s) = 0$ 当且仅当 $mu$ 在 $s$ 的每个可测子集上为零；对可数族有 $norm(mu)_("sv")(union_i A_i) <= sum_i norm(mu)_("sv")(A_i)$；若 $S_n$ 递减且交为空，则 $norm(mu)_("sv")(S_n) -> 0$。]

全变差有限的向量测度构成一个实子空间，当 $E$ 完备时它在全变差范数下完备；标量值向量测度总有界变差。取值于 $ell^2(bb(N))$ 的调和对角测度 $S |-> (1_S (k) / (k+1))_k$ 可数可加且半变差有限，但全变差为无穷，因而没有界变差。

每个向量测度都有控制测度：存在单位球中的泛函族 $(psi_m)$，使 $nu = sum_m 2^(-(m+1)) abs(psi_m compose mu)$ 是有限测度，并且 $nu(s) -> 0$ 蕴涵半变差趋于零。Pettis 等价把强零集绝对连续性、半变差零性、所有泛函复合的绝对连续性、范数意义下的 $epsilon$-$delta$ 连续性与半变差的 $epsilon$-$delta$ 连续性连成一条。

#theorem[Vitali–Hahn–Saks 定理][设 $nu$ 为任意非负测度，$(mu_n)$ 为 $E$ 值向量测度序列，若每个 $mu_n$ 对 $nu$ 绝对连续且 $(mu_n (S))$ 对每个可测集 $S$ 构成 Cauchy 列，则该列在 $nu$ 的 Fréchet–Nikodym 空间上一致连续。]

#proof[对有限测度 $nu$，可测集的对称差空间等距嵌入 $L^1(nu)$ 且像闭，故完备；逐点收敛的连续函数列在该空间上一致连续，再由 Baire 范畴定理得到。]

#definition[Radon–Nikodým 性质][赋范空间 $E$ 称为具有 Radon–Nikodým 性质，若对每个有限测度空间与每个对 $mu$ 绝对连续的有界变差 $E$ 值向量测度，都存在 Bochner 可积的密度。]

实直线、有限维实赋范空间以及每个自反空间都具有该性质；当 $E^*$ 具有该性质时，有限测度空间上的积分配对给出 $L^1(mu; E^*)$ 与 $L^infinity(mu; E)$ 之间的等距对偶。

#theorem[Lyapunov 凸性定理][设 $(nu_0, dots, nu_(d-1))$ 为有限个符号测度，其全变差均无原子，则向量测度 $S |-> (nu_i (S))_i$ 的值域是紧凸集；对任意 $theta in [0, 1]$，存在可测集 $E$ 使每个 $nu_i (E) = theta nu_i (alpha)$。]

#proof[把测度视为 $L^1(mu_0)^*$ 中的弱星紧凸集，用 Krein–Milman 定理取极端点，再用无原子性排除非平凡的极端点。]

Dirac 测度的值域为 ${0, 1}$，说明无原子性不可省；$sigma$-有限性也不可省。Uhl 的弱形式把这一结论推广到 Banach 空间值向量测度：若不定 Bochner 积分非原子，则其值域的闭包是范数紧凸集。

#theorem[Nikodym 收敛与一致有界][若 $(mu_n)$ 逐点 Cauchy，则对每个递减至空集的可测列 $S_n$ 有 $sup_n norm(mu_n)_(s v)(S_n) -> 0$；若 $(mu_n)$ 逐点收敛到 $mu_0$，则 $mu_0$ 可数可加。若向量测度族 $(mu_i)$ 逐点有界，则其半变差在 $i$ 与 $s$ 上一致有界。]

#proof[两个结论都通过在 Fréchet–Nikodym 空间上应用 Baire 范畴定理与一致有界原理得到。]

两个取值于非交换群或含零因子的赋范代数的向量测度可以作卷积，其定义是把乘积向量测度沿乘法或加法映射推前；这类卷积一般不交换，并可能出现非零测度卷积为零的情形。
