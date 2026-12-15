== 变分分析中的法锥、次微分与莫罗包络

本节在实赋范空间与内积空间中讨论局部一阶变分几何。设 $E$ 为实赋范空间，$E'$ 为其连续线性对偶。

#definition[正则法锥与正则次微分][
设 $S subset E$，$x in E$。当 $x in S$ 时，$S$ 在 $x$ 处的正则法锥为
$ N_S^F(x) = lr(\{ xi in E' | forall epsilon > 0,\ exists delta > 0,\ forall y in S,\ norm(y-x) < delta => xi(y-x) <= epsilon norm(y-x) \}) . $
当 $x in.not S$ 时令其为空。极限法锥 $N_S^L(x)$ 由序列 $u_n in S$、$xi_n in N_S^F(u_n)$ 在 $u_n -> x$、$xi_n -> xi$ 时的极限 $xi$ 组成。对 $f: E -> bb(R) union \{-infinity, +infinity\}$，当 $f(x)$ 有限时，正则次微分由满足 $f(y) >= f(x) + xi(y-x) - epsilon norm(y-x)$ 的 $xi$ 定义；否则为空。
]

#theorem[凸性与法正则性][
开集在每一点法正则。若 $S$ 凸且 $x in S$，则
$ N_S^F(x) = N_S^L(x) = lr(\{ xi in E' | forall y in S,\ xi(y-x) <= 0 \}) , $
故凸集处处法正则。
]

#proof[
将凸组合 $x + t(y-x)$ 代入正则条件并令 $t -> 0$，可知正则法锥包含于全局凸法锥，反向包含由凸性直接得到。对极限法锥，取 $u_n -> x$ 与 $xi_n in N_S^F(u_n)$，对固定 $y in S$ 有 $xi_n(y-u_n) <= 0$，令 $n -> infinity$ 即得全局不等式。开集情形由内点两侧扰动并令 $epsilon -> 0$ 得到。
]

平面中两坐标轴的并 $S = \{ (u,v) | u v = 0 \}$ 在原点的正则法锥为 $\{0\}$，极限法锥却由在 $e_0$ 或 $e_1$ 上为零的泛函组成，因此既非凸，也不等于正则法锥。

在内积空间中，Moreau–Yosida 包络与近端映射是凸正则化的基本工具：
$ M_tau f(x) = "inf"_(y in H) lr(( f(y) + frac(1, 2 tau) norm(x-y)^2 )), quad "prox"_(tau f)(x) = "argmin"_(y in H) lr(( f(y) + frac(1, 2 tau) norm(x-y)^2 )). $

#theorem[莫罗包络的演算][
设 $f$ 为真下半连续凸函数。对 $lambda, mu > 0$，
$ M_mu(M_lambda f) = M_(lambda+mu) f, quad "prox"_(mu M_lambda f)(x) = frac(lambda, lambda+mu) x + frac(mu, lambda+mu) "prox"_((lambda+mu) f)(x). $
在 $tau > 0$ 处，
$ frac(partial, partial tau) M_tau f(x) = -frac(1, 2) norm(tau^{-1}(x - "prox"_(tau f)(x)))^2. $
若 $f$ 为 $sigma$-强凸，则 $M_tau f$ 的强凸模为 $sigma/(1 + tau sigma)$，且包络强凸当且仅当 $f$ 强凸。对非凸实值函数 $G$，若 $p in "prox"_(tau G)(x)$，则 $tau^{-1}(x-p) in partial^F G(p)$。
]

#proof[
两个复合公式由平方项的代数配方直接合并参数得到；参数导数由包络定理结合近端点的一阶最优性条件给出。强凸模来自同一配方，非凸情形的包含式正是近端最优性条件。
]

在度量空间中，对 $S subset X$ 与 $x in X$，最近点集定义为
$ P_S(x) = lr(\{ y in S | norm(x-y) = "dist"(x,S) \}) . $
在实内积空间中，它是凸投影理论的核心对象。

#theorem[最近点投影][
设 $S$ 为实内积空间中的凸集。则 $y in P_S(x)$ 当且仅当 $y in S$ 且
$ chevron.l x-y, z-y chevron.r <= 0 quad forall z in S . $
因此最近点至多一个；若空间完备且 $S$ 非空闭凸，则该点唯一存在。进一步，在有限维实内积空间中，对任意 $S$ 与任意可加 Haar 测度 $mu$，使 $P_S(x)$ 含多于一点的集合为 $mu$-零测集。
]

#proof[
变分不等式由距离平方在 $y + t(z-y)$ 处的一阶变化得到；两个方向的变分不等式相加给出唯一性，存在性由闭凸投影定理给出。有限维结论由距离函数几乎处处可微，以及可微点处最近点至多一个这一判据得到。
]

有限个闭半空间之交称为凸多面体，有限个凸多面体之并称为多面体集。

#theorem[多面体一阶最优性][
在有限维实内积空间中，设凸多面体 $X$ 与有限线性不等式 $chevron.l c_i, x chevron.r <= d_i$ 定义可行集 $S$。若光滑函数 $F$ 在 $x_* in S$ 取局部极小，则存在 $lambda_i >= 0$ 与 $v in N_X(x_*)$，使
$ 0 = nabla F(x_*) + v + sum_(i in I) lambda_i c_i, quad lambda_i (chevron.l c_i, x_* chevron.r - d_i) = 0 . $
多面体凸函数在其有效域上为有限个仿射函数之最大值，并具有局部 Lipschitz 性与法锥包含稳定性。
]

#proof[
沿可行方向作一阶变分，可将局部极小条件化为活跃约束线性化锥上的非负性；有限维分离引理给出乘子，互补条件来自非活跃约束两侧均可扰动。多面体凸函数的表示定理则由有限维锥生成与法锥对应得到。
]

对移动集 $K(x) = c(x) + C$ 上的拟变分不等式，其解可由单一基集上的投影表示；当中心映射压缩且算子强单调并 Lipschitz 时，步长窗口给出唯一可解性。

在实 Banach 空间中，以解析 $epsilon.alt$-次微分的弱极限定义极限次微分 $partial^L$，并以尺度参数趋零时的弱极限定义奇异次微分。

#theorem[极限次微分与 KL 性质][
真下半连续凸函数的 $partial^L$ 与凸次微分、正则次微分一致；局部 Lipschitz 实值函数的奇异次微分只含零。对参数极小值 $v(x) = "inf"_z P(x,z)$，在适当水平有界条件下，
$ partial^L v(x) subset \{ xi | exists z,\ P(x,z) = v(x),\ (xi,0) in partial^L P(x,z) \} . $
有限点逐点极小保持 KL 指数；平方耦合扰动把指数转移到 $1/2$；高阶 Moreau 包络在阈值 $(p-1)/p$ 以上保持指数。任意几何 o-minimal 结构中的可定义函数均满足次微分 KL 性质。
]

#proof[
凸情形来自 $epsilon.alt$-次微分与法锥的对应及弱极限闭性；局部 Lipschitz 情形由尺度极限受 Lipschitz 常数控制。参数值公式是最优解处一阶条件的提升；KL 转移分别由活跃分支局部化、平方配方估计和 o-minimal 胞腔分解得到。
]
