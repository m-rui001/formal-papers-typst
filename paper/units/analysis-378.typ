== 多复变量的延拓、凸性与不变几何

设 $E$ 为复 Banach 空间。在 $bb(C)^n$ 中记 $D(c, R) = product_(j < n) lr(\{ z_j in bb(C) : norm(z_j - c_j) < R_j \})$，并记 $T(c, R)$ 为各圆周 $norm(z_j - c_j) = R_j$ 的乘积，即特征边界。多圆盘上的 Shilov 最大模原理说：闭多圆盘上连续、在其内部按变量复可微的映射，其范数在闭多圆盘上的上确界等于在特征边界上的上确界。

#definition[Hartogs 图形][
设 $c_0 in bb(C)$，$0 <= r_0 < R_0$，$V, W subset bb(C)^n$。集合
$ (lr(\{ z_0 in bb(C) : r_0 < norm(z_0 - c_0) < R_0 \}) times V) union (lr(\{ z_0 in bb(C) : norm(z_0 - c_0) < R_0 \}) times W) $
称为 Hartogs 图形；$lr(\{ z_0 : norm(z_0 - c_0) < R_0 \}) times V$ 称为它的环境乘积。
]

当 $V, W$ 为开集时图形是开集；当 $V$ 连通且 $W subset V$ 非空时，图形与环境乘积都连通。

#theorem[Hartogs 延拓定理][
设 $V, W subset bb(C)^n$ 为开集，$W subset V$，$V$ 连通，$f : bb(C) times bb(C)^n -> E$ 在 Hartogs 图形上复可微。则存在环境乘积上唯一的全纯映射 $F$，在图形上与 $f$ 重合，并保持一致范数界。又设 $n >= 2$，$U$ 为包含 $D(c, R)$ 的开集，$K subset overline(D)(c, r)$ 闭，$0 <= r_j < R_j$，且 $D(c, R) without K$ 连通；则 $U without K$ 上的全纯映射唯一地全纯延拓到 $U$。
]
#proof[
延拓由 $f$ 沿一个坐标方向的 Cauchy 积分给出，积分圆周的半径取在两个给定半径之间并随点变化；所得映射在图形上与 $f$ 重合，再由唯一性定理扩展到整个环境乘积。标量情形下延拓不改变值域。
]

取 $K$ 为一点便得：维数至少为 2 时，全纯映射的孤立奇点可去，因而标量全纯函数的零点不能孤立。一维情形相反，$z arrow.r 1 slash z$ 在穿点单位圆盘上全纯，却不能连续延拓到原点。

#lemma[Abel 引理][
设 $c_alpha in E$（$alpha in bb(N)^n$）。若对一切 $alpha$ 有 $norm(w^alpha c_alpha) <= M$，且 $0 <= r_j < norm(w_j)$，则
$ sum_alpha r^alpha norm(c_alpha) <= M product_(j < n) lr(( 1 - frac(r_j, norm(w_j)) ))^(-1) $
且 $sum_alpha z^alpha c_alpha$ 在 $lr(\{ z : norm(z_j) <= r_j \})$ 上一致收敛。
]

单项式级数的收敛域是使 $sum_alpha norm(z^alpha c_alpha)$ 收敛之点集的内部，它等于有界项轨迹的内部；两者都是完全 Reinhardt 集，并且对数凸。级数和在该域上全纯。若 $U$ 是非空开完全 Reinhardt 域，则 $U$ 上的全纯映射有唯一的全局单项式展开，其系数由与半径无关的环面 Cauchy 积分给出，并满足 Cauchy 不等式；该级数全纯地延拓到 $U$ 的对数 Reinhardt 包，且延拓唯一。L 形 Hartogs 域是这一结论的特例。

设 $V$ 为复赋范空间，$Omega subset V$。紧集 $K subset Omega$ 的全纯包是
$ hat(K)_Omega = lr(\{ z in Omega : norm(f(z)) <= sup_(w in K) norm(f(w)) " 对每个 " f in cal(O)(Omega) \}) $
若每个紧集的全纯包仍紧，则称 $Omega$ 全纯凸。全纯包在 $Omega$ 中相对闭，关于 $K$ 单调且幂等，在连续 $bb(C)$-线性同构下不变，并含于 $Omega$ 与 $K$ 的实凸包闭包之交；全纯凸开集的交仍全纯凸，有限维空间中的实凸开集与多项式凸开集都是全纯凸的。

#theorem[Cartan–Thullen 准则][
设 $Omega subset bb(C)^n$ 开。则 $Omega$ 全纯凸当且仅当对每个紧集 $K subset Omega$ 有 $overline(hat(K)_Omega) subset Omega$。此时若对每个 $w in K$ 有 $overline(D)(w, R) subset Omega$（$R_j > 0$），则对任意 $z in hat(K)_Omega$ 与 $f in cal(O)(Omega)$，$f$ 在 $z$ 处的 Taylor 级数在 $D(z, R)$ 上绝对收敛并收敛到 $f$。
]
#proof[
在全纯包上对 $f$ 的各次幂作 Cauchy 估计，Taylor 系数被 $K$ 上 $f$ 的模一致控制，于是级数在同一个多圆盘邻域上收敛；反向则由这一族一致有界的全纯函数推出全纯包与边界保持正距离。
]

$bb(C)$ 的每个开集都全纯凸，这可由检验有理极点 $z arrow.r (z - p)^(-1)$ 得到；相反，$n >= 2$ 时穿点多圆盘与 L 形完全 Reinhardt 域都不是全纯凸的。

#definition[超凸性][
复赋范空间的开有界集 $Omega$ 称为超凸的，如果存在 $Omega$ 上恒负的、取扩充实数值的多重次调函数 $phi$，使每个 $c < 0$ 的水平集 $lr(\{ z in Omega : phi(z) < c \})$ 的闭包是 $Omega$ 的紧子集。
]

对数超凸指数 $alpha_l (Omega) in [0, infinity]$ 是所有可容许指数的上确界，其中 $alpha >= 0$ 可容许是指存在连续负的多重次调函数满足以 $alpha$ 为指数的边界距离估计。可容许指数向下封闭，指数在复仿射相似下不变；欧氏球的指数为 $infinity$ 且超凸，穿点球的指数为 0，而正的指数蕴含超凸性。连续多重次调函数具有局部刻画，因而可逐块粘合：负的分数次幂 $-(-phi)^theta$（$0 < theta <= 1$，此条件尖锐）与 $-log(-phi)$ 保持多重次调性，两域粘合与有限覆盖上的最大值拼接亦然，必要时用充分大的二次项补偿 Levi 形式。双全纯映射保持全纯包、全纯凸性与伪凸性；真开集 $Omega subset bb(C)^n$ 伪凸当且仅当 $z arrow.r -log op("dist")(z, bb(C)^n without Omega)$ 在 $Omega$ 上多重次调，球壳 $D(0, 2) without overline(D)(0, 1)$ 说明这一条件不可去掉。

最后考虑单位球 $lr(\{ z in bb(C)^n : norm(z) < 1 \})$ 上的 Bergman 度量
$ (n + 1) lr(( frac(op("Re") lr(chevron.l u, v chevron.r), 1 - norm(z)^2) + frac(op("Re") (lr(chevron.l u, z chevron.r) lr(chevron.l z, v chevron.r)), (1 - norm(z)^2)^2) )) $
它在 Möbius 自同构与酉变换下不变，并给出 Bergman 梯度、曲线长度与 Bergman 距离；距离有闭式表达。若 $C^1$ 实值函数的 Bergman 梯度范数处处不超过 $L >= 0$，则它关于 Bergman 距离是 $L$-Lipschitz 的。Möbius 对合 $phi_a$ 保持闭单位球与单位球面，任何球自同构都是酉变换与某个 $phi_a$ 的复合，其复 Jacobi 行列式满足
$ norm(op("det") D_Phi phi_a (z))^2 = lr(( frac(1 - norm(a)^2, norm(1 - lr(chevron.l a, z chevron.r))^2) ))^(n + 1) $
Poisson–Szegő 核 $P(z, w) = lr(( frac(1 - norm(z)^2, norm(1 - lr(chevron.l w, z chevron.r))^2) ))^n$ 是球面测度在 $phi_a$ 下的变换密度，并在球面概率测度下积分为 1。球冠的球面测度由正则化不完全 Beta 函数精确给出，平面情形化为反正弦律；特别地，当 $norm(u) = 1$、$0 <= r < 1$、$0 <= alpha < pi$ 时
$ 2 integral_(op("cap")(u, alpha)) P(r u, w) dif sigma(w) - 1 = frac(4, pi) op("arctan") lr(( frac(1 + r, 1 - r) tan frac(alpha, 2) )) - 1 $
