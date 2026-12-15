== 二次二进制优化、拟微分与拟 Fejér 单调性

设 $I$ 为有限指标集，二进制向量 $x in \{0,1\}^I$ 上的 QUBO 目标为
$ Phi_(A,b,c)(x)=x^T A x+b^T x+c. $
使 $Phi$ 在所有二进制向量上取最小值的 $x$ 称为全局二进制极小元。仿射变换 $x=(1-z)/2$ 与 $z=1-2x$ 把二进制空间与伊辛自旋空间 $\{-1,1\}^I$ 对应起来。

#theorem[QUBO 归约与存在性][
任一有限维 QUBO 都有全局二进制极小元。对二进制变量，对称空心化并把对角吸收到线性项保持极小元；正数倍缩放亦然。正权松弛等式罚项为零当且仅当 $x_i-alpha_i+s_i=0$，对 $s>=0$ 取极小得到正违反量的平方下界；QUBO 加该罚项经上述变换展开为 $Z Z$、$Z$ 与 $Z^2$ 项，在自旋向量上 $z_i^2=1$，$Z^2$ 项并入常数。独热、半热、二分指派与一元松弛罚项的非负性及零点刻画相应可行性，固定总和时互补划分的激励与罚项保持极小元。二次多重线性式有非负余项的位形式表示，其自足赋值给出部分最优性，顶对偶界是二进制目标的下界。
]

#definition[量化子空间与松弛分裂][
设 $S$ 为实赋范空间中的码字集，标度量化集为 $cal(U)(S)=\{ alpha q | alpha in bb(R), q in S \}$。对有限维内积空间中非空有限 $S$，记 $Pi_S(w)$ 为到 $cal(U)(S)$ 的最近点。符号 $m$ 位码字是各坐标满足 $q_i in bb(Z)$、$abs(q_i)<=2^(m-1)$ 的向量；这些码字的标度量化集称为量化子空间。松弛变量分裂法的泛函与更新为
$ cal(L)_(lambda,beta)(w,u)=f(w)+lambda r(u)+(beta/2) norm(u-w)^2, quad w^+=w-eta(w-u). $
]

#theorem[投影最优性与分裂收缩][
对非空有限 $S$，$Pi_S(w)$ 属于 $cal(U)(S)$ 且使距离极小；沿射线 $bb(R)q$，最优系数为 $alpha^*(w,q)=chevron.l w,q chevron.r / norm(q)^2$，并满足勾股恒等式。当 $lambda=0$、$beta>=0$ 时，$u$-子问题在 $cal(U)(S)$ 上的极小解即最近点投影，而 $w$-子问题的梯度为 $nabla f(w)+beta(w-u)$。分裂步满足
$ norm(w^+-u)^2=norm(w-u)^2-eta(2-eta)norm(w-u)^2. $
因此 $0<=eta<=2$ 时残差非增，$0<eta<2$ 且 $w!=u$ 时严格下降。
]

#definition[拟微分与下平稳性][
设 $Omega$ 为实内积空间中的开集，$Psi:Omega->bb(R)$ 在 $X in Omega$ 局部 Lipschitz 且各方向右导数存在。若非空紧凸集 $U,V$ 满足
$ Psi'(X,g)=sup_(mu in U)chevron.l mu,g chevron.r + inf_(nu in V)chevron.l nu,g chevron.r $
对所有 $g$ 成立，则称 $[U,V]$ 为 $Psi$ 在 $X$ 的拟微分。若 $-V subset.eq U$，则称 $Psi$ 在 $X$ 为下平稳。
]

#theorem[拟微分演算与最优性][
对任一拟微分 $[U,V]$，$-V subset.eq U$ 当且仅当 $Psi'(X,g)>=0$ 对所有方向成立；该条件与拟微分的选取无关，且无约束或开域局部极小点必满足它。若 $not (-V subset.eq U)$，则存在下降方向。拟微分对加法、有限和、数乘、减法、有限逐点最大值与最小值、绝对值及紧参数包络封闭；光滑函数可取 $[\{ nabla Psi(X) \},\{0\}]$，紧参数包络的下平稳性等价于活跃梯度集合的凸包包含 $0$。
]

对 $C subset.eq E$，称 $x_k$ 关于 $C$ 拟 Fejér 单调，若对每个 $z in C$ 存在非负可和序列 $epsilon_k$ 使
$ norm(x_(k+1)-z)^2<=norm(x_k-z)^2+epsilon_k. $
其弱序列聚点集记为 $Omega((x_k))$。对集值映射 $F$ 及 $y_0 in F(x_0)$，若邻域内有
$ op("dist")(x,F^(-1)(y_0))<=kappa op("dist")(y_0,F x), $
则称 $F$ 在 $x_0$ 对 $y_0$ 以常数 $kappa$ 度量次正则，最小常数即次正则模。

#theorem[拟 Fejér 收敛与平均算子][
设 $E$ 为实 Hilbert 空间且 $C$ 非空。若 $x_k$ 关于 $C$ 拟 Fejér 单调，则 $x_k$ 有界且 $norm(x_k-z)$ 对每个 $z in C$ 收敛；它弱收敛于 $C$ 中一点当且仅当全部弱序列聚点属于 $C$。对闭仿射集 $C$，沿 Fejér 单调序列到 $C$ 的最近点投影恒定，若 $x_k arrow.r.squiggly x in C$，则 $x=Pi_C(x_0)$。$alpha$-平均算子的 Krasnoselskii–Mann 迭代在 $lambda_k in [0,1/alpha]$ 且 $sum_k lambda_k(1-alpha lambda_k)=infinity$ 时弱收敛；Hilbert 空间中闭凸集的最近点投影坚定非扩张，平均、拟非扩张及严格拟非扩张算子的复合、有限凸组合与可和凸组合保持相应的非扩张性与公共不动点结论。
]

度量次正则具有闭球刻画并对常数单调；次正则模为无穷当且仅当非次正则。零映射以模零次正则，而二次映射在原点非次正则。仿射最近点投影的刚性与尾部几何收缩相结合，给出 Fejér 单调序列的线性根速率。
