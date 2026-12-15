== 一阶优化中的随机稀疏化、子空间投影与正则化

本节围绕一阶方法中的几个共同机制展开：坐标随机化、递推收缩、子空间投影、Tikhonov 正则化与近端加速。

#definition[坐标随机稀疏化][
设 $I$ 为有限指标集，$p=(p_i)_(i in I) in (0,1]^I$。令 $xi_i$ 为相互独立的两点随机变量，满足 $op("P")(xi_i=1)=p_i$，并记 $xi=(xi_i)$。对 $g in bb(R)^I$，定义
$ S_p(g)_i = frac(xi_i g_i, p_i) quad (i in I), $
并在 $g_i=0$ 处约定 $S_p(g)_i=0$。
]

由独立性，在 $p_i>0$ 对所有 $i in op("supp") g$ 成立时，$S_p(g)$ 是 $g$ 的无偏估计，且
$ bb(E) norm(S_p(g)-g)^2 = sum_(i in op("supp") g) g_i^2 (p_i^(-1)-1). $

#theorem[最优稀疏化概率][
给定 $g in bb(R)^I$ 与预算 $K>0$。若 $0<K<|op("supp") g|$，则存在唯一 $lambda>0$ 使
$ sum_i min(abs(g_i)/lambda,1)=K. $
令 $p_i^*=min(abs(g_i)/lambda,1)$；当 $K>=|op("supp") g|$ 时，令 $p_i^*=1$ 于支撑上、$0$ 于其余坐标。则 $p^*$ 在所有满足 $sum_i p_i<=K$ 的概率向量中最小化上述方差，并且
$ bb(E) op("card")(op("supp") S_(p^*)(g)) = min(K, |op("supp") g|). $
]
#proof[
方差作为 $sum_i g_i^2/p_i$ 的函数在可行域上是严格凸的。拉格朗日条件给出未饱和坐标满足 $p_i=lambda^(-1)abs(g_i)$，饱和坐标满足 $p_i=1$；预算约束取等即得所给分段形式。期望支撑基数则由 $sum_i p_i^*=min(K,|op("supp") g|)$ 直接得到。
]

#lemma[加权下降的次线性判据][
设 $u_t>=0$、$h_t>=0$，且 $sum_t h_t=infinity$。若尾部加权和 $sum_(t=N_0)^T h_t u_t$ 一致有界，则对任意 $epsilon>0$，$u_t<epsilon$ 出现无穷多次；若 $u_t$ 还有界，则 $u_t$ 的下极限为零。特别地，若
$ f_(t+1)-f_t <= -h_t(1-frac(c h_t,2))u_t+delta_t, $
其中 $f_t>=0$、$sum_(t<T)delta_t<=D$，且步长满足 $sum_t h_t=infinity$ 与 $sum_t h_t^2<infinity$，则 $u_t$ 的下极限为零。
]
#proof[
对下降不等式求和，左端望远镜相消，第一项被 $f_0+D$ 控制，而 $c h_t^2 u_t$ 的相应加权和被平方可和性控制，故 $sum h_t u_t$ 的尾部一致有界。应用第一部分即得结论。
]

#theorem[子空间 Galerkin 最优性][
设 $H$ 为实 Hilbert 空间，$A$ 为自伴正定有界算子，$c in H$。置 $r(x)=c-A x$ 及
$ Phi_(A,c)(x)=frac(1,2) chevron.l x, A x chevron.r - chevron.l x, c chevron.r. $
设 $P:S->H$ 为连续线性映射。对 $alpha in S$，以下三者等价：$alpha$ 使 $Phi_(A,c)(x+P alpha)$ 在 $S$ 上取全局极小值；$alpha$ 满足
$ P^dagger A P alpha = P^dagger r(x); $
更新后的残差 $r(x+P alpha)$ 正交于 $P$ 的像。不同解给出同一步 $P alpha$；若 $P$ 单射，则解唯一。任意解满足
$ Phi_(A,c)(x+P alpha)=Phi_(A,c)(x)-frac(1,2) chevron.l alpha, P^dagger A P alpha chevron.r. $
]
#proof[
将 $Phi_(A,c)$ 在仿射子空间 $x+P S$ 上作二次展开，其变分条件正是第二式；由 $A$ 的自伴性，第二式等价于残差正交条件。将驻点方程代回展开即得能量恒等式，正定性则保证 $P alpha$ 唯一。
]

#theorem[Tikhonov 正则化的选择极限][
设 $H$ 为完备实内积空间，$g$ 为可微凸泛函且全局极小点集非空。对 $epsilon>0$，泛函
$ g_epsilon(x)=g(x)+frac(epsilon,2) norm(x)^2 $
有唯一极小点 $x_epsilon$，满足 $nabla g(x_epsilon)+epsilon x_epsilon=0$。当 $epsilon->0^+$ 时，$x_epsilon$ 强收敛于 $g$ 的最小范数全局极小点；并且对任意全局极小点 $z$，
$ norm(x_epsilon)<=norm(z). $
]
#proof[
由凸性变分不等式及一阶条件得 $norm(x_epsilon)^2<=chevron.l x_epsilon,z chevron.r$，故一致性有界。任一弱极限点仍极小化 $g$，范数下界迫使其等于最小范数极小点；结合弱收敛与范数关系即得强收敛。
]

#theorem[强凸复合目标的加速近端梯度][
设 $0<mu<=L$，$G$ 为 $mu$-强凸且 $L$-光滑的实值函数，$psi:H->[-infinity,+infinity]$ 为真下半连续凸函数，并设 $F=G+psi$ 有极小点。令
$ beta=frac(sqrt(L)-sqrt(mu),sqrt(L)+sqrt(mu)), $
并按近端步 $x_(t+1)=op("argmin")_z \{ G(y_t)+chevron.l nabla G(y_t), z-y_t chevron.r + frac(L,2) norm(z-y_t)^2+psi(z) \}$ 及外推 $y_(t+1)=x_(t+1)+beta(x_(t+1)-x_t)$ 迭代。则存在常数 $C>0$ 使
$ F(x_t)-min F <= C(1-sqrt(mu/L))^t, $
且相应次梯度残差以同一几何速率趋于零。
]
#proof[
关键是构造由目标差值和外推点偏差组成的 Lyapunov 能量。近端最优性给出三点不等式，而动量参数的选择使能量每步按 $1-sqrt(mu/L)$ 收缩；利用 $psi$ 的凸性消去辅助项即得目标值与残差界。
]

上述投影与单调性演算也适用于闭球投影和平均投影：在真度量空间中，若拟 Fejér 序列的所有子列极限均落入目标集，则序列收敛；对有限族闭凸集，同时平均投影与循环顺序投影的扰动迭代均强收敛到其交集。
