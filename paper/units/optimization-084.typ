== 信赖域方法与支持向量机

#definition[序列聚点与收敛阶][
设 $X$ 为拓扑空间。称 $y in X$ 为序列 $x : bb(N) -> X$ 的聚点，若存在严格递增指标列 $k_j$ 使 $x_(k_j) -> y$；聚点全体记为 $"Cl"(x)$。在伪度量空间 $(X,d)$ 中，若存在 $0<r<1$ 使最终有
$ d(x_(l+1), x^*) <= r d(x_l, x^*) , $
则称 $x$ $Q$-线性收敛于 $x^*$；若上式中的 $r$ 可换为 $epsilon_l -> 0$，则称 $x$ $Q$-超线性收敛。
]

#theorem[Ostrowski 连通性定理][
设 $(X,d)$ 为度量空间，$x$ 最终位于紧集且 $d(x_(k+1), x_k) -> 0$。则 $"Cl"(x)$ 紧且连通；在固有度量空间中，有界性可代替最终紧性。若 $x^*$ 是 $"Cl"(x)$ 的孤立点，则 $"Cl"(x) = lr(\{x^*\})$ 且 $x_k -> x^*$。此外，$Q$-超线性蕴含对每个 $r in (0,1)$ 的 $Q$-线性，二次收敛与收敛性一起也蕴含 $Q$-超线性。
]

#definition[信赖域二次模型与一阶条件][
设 $E$ 为实内积空间，$H$ 为对称有界线性算子，$g in E$，$Delta > 0$，$I$ 为恒等算子。局部二次模型与信赖域为
$ m(d) = f + lr(chevron.l g, d chevron.r) + (1/2) * lr(chevron.l d, H d chevron.r), quad norm(d) <= Delta . $
若存在 $lambda >= 0$ 使
$ (H + lambda I)d = -g, quad lambda (Delta - norm(d)) = 0, quad forall v, 0 <= lr(chevron.l v, (H + lambda I)v chevron.r), $
则称 $d$（连同 $lambda$）满足 Moré--Sorensen 条件。
]

#theorem[Moré--Sorensen 最优性定理][
当 $H$ 对称时，$d$ 是 $m$ 在信赖域上的全局极小点，当且仅当存在 $lambda$ 满足上述条件。若 $H$ 正定，则极小点与乘子均唯一：内点情形 $lambda = 0$，边界情形由谱方程
$ sum_i (b_i^2) / (beta_i + lambda)^2 = Delta^2 $
确定，其中 $beta_i$ 为 $H$ 的特征值，$b_i$ 为 $g$ 在相应特征基下的坐标。对半正定或不定 $H$，保留移位矩阵的非负性即可得到同样的刻画。
]

进一步，令 $A$ 正定，$sigma > 0$，$p > 2$，考虑
$ J(x) = c^T x + (1/2) * x^T H x + (sigma / p) * norm(x)_A^p, quad norm(x)_A^2 = x^T A x . $
Hsia--Sheu--Yuan 判据把全局极小性化为一阶方程 $(H + sigma norm(x)_A^(p-2) A)x = -c$ 与移位矩阵的非负性，并给出相应的谱方程；所有极小点具有相同 $A$-范数，严格正定时唯一。Cauchy 点沿负梯度射线精确极小模型，Steihaug--Toint 截断共轭梯度则在凸闭信赖域上保持可行并单调降低模型。

约束最优性可由 Hilbert 投影表述。设 $Omega$ 为实 Hilbert 空间中的非空闭凸集，$x in Omega$，法锥与投影负梯度为
$ N_Omega(x) = lr(\{ v | forall y in Omega, lr(chevron.l v, y - x chevron.r) <= 0 \}), quad G_Omega(g,x) = P_(T_Omega(x))(-g), $
其中 $T_Omega(x)$ 为布利冈切锥。

#theorem[约束临界性与多面体面识别][
下列条件等价：存在 $alpha > 0$ 使投影映射满足 $P_Omega(x - alpha g) = x$；对一切 $y in Omega$ 有 $lr(chevron.l g, y - x chevron.r) >= 0$；$-g in N_Omega(x)$；$G_Omega(g,x) = 0$。若 $-g$ 属于 $N_Omega(x)$ 的相对内部，则 $x$ 为非退化临界点。在有限维中，对有限半空间表示的多面体，取等号的约束确定 $x$ 的积极面，其法锥是积极约束法向的非负锥；在非退化临界点附近，可行点与梯度的投影残差趋于零时，积极约束集和积极面的相对内部均被识别。沿投影射线，离开该面的正有界步长与留在该面上的步长分别给出面识别与面保持。
]

将聚点定理与上述临界性结合，可得信赖域类方法的全局收敛性：当目标为 $C^2$、Hessian 有界且模型梯度渐近精确时，充分下降迭代有聚点，且沿子列梯度趋于零，因而聚点为稳定点；惩罚逐次线性规划的聚点满足 $ell_1$ 惩罚的箱约束稳定性。二值信赖域把子问题化为按翻转增益排序的背包，并在半径小于 $1$ 时有限步终止。

支持向量机使用合页损失 $h(m) = max(0, 1-m)$，它是满足 $xi >= 0$ 且 $1-xi <= m$ 的最小松弛。对实内积特征空间中的样本 $(x_i,y_i)$，软间隔目标为
$ J_C(w,b) = (1/2) * norm(w)^2 + C sum_i max(0, 1 - y_i(lr(chevron.l w, x_i chevron.r) + b)) . $

#theorem[支持向量机的最优性][
若 $C >= 0$，则 $J_C$ 在 $H times bb(R)$ 上联合凸；$(w,b)$ 为无约束全局极小点，当且仅当与最小间隔松弛一起给出松弛原问题的全局极小。二次项的严格凸性保证所有最优解具有相同法向量 $w^*$。硬间隔条件 $y_i(lr(chevron.l w, x_i chevron.r) + b) >= 1$ 给出正确分类，且对不同标签样本有 $1/norm(w) <= (1/2) * norm(x_i - x_j)$。一对余多类目标按类分解，其最优法向量族同样唯一。
]
