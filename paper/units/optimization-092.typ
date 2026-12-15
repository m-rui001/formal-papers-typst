== 线性系统的数据驱动控制、变分离散与零阶保持

本节讨论离散线性系统的轨迹数据表示、Hilbert 空间二次跟踪控制的变分离散，以及连续线性系统的零阶保持采样。

#definition[块 Hankel 矩阵与持续激励][
设 $bb(K)$ 为域，$p,L,j in bb(N)$，$z: bb(Z) -> bb(K)^p$。基指标为 $i$ 的深度 $L$、宽度 $j$ 的块 Hankel 矩阵 $H_L(z;i,j)$ 由
$ H_L(z;i,j)_((r,s),c)=z_(i+r+c)(s), quad 0<=r<L, quad 0<=c<j $
给出。对自然指标信号，先令所有负时刻取值 $0$，得到双边延拓。称该信号在时域 $T$ 上为 $L$ 阶持续激励，若
$ L<=T+1, quad op("rank") H_L(z;0,T+1-L)=p L. $
]

#theorem[Willems 基本引理][
设 $A in bb(K)^(n times n)$、$B in bb(K)^(n times m)$ 构成可控的离散线性系统，且 $(u,x)$ 满足 $x_(k+1)=A x_k+B u_k$。若输入 $u$ 至少在 $n+t$ 阶上持续激励，则其输入–状态块 Hankel 数据的像空间恰为所有长度为 $t$ 的输入–状态轨迹所成空间；等价地，相应数据矩阵取得最大秩。对行为可控的输入–输出系统，同样的结论由联合输入–输出块 Hankel 矩阵的秩刻画，并给出分划过去–未来轨迹的预测判据。由此，任意状态反馈增益都可由轨迹数据的线性组合实现；在实或复域上，系统矩阵还可借伪逆由数据唯一辨识。
]
对固定时域 $L$，当 $L$ 不小于系统滞后时，行为空间的维数等于输入作用维数加上最小阶，而自治行为的维数就是最小阶。因此上述包含关系成为等号当且仅当相应的 Hankel 矩阵具有最大秩。

#proof[
可控性使输入能够生成任意状态。持续激励保证输入 Hankel 矩阵行满秩，于是任一目标输入均可写成数据列的线性组合；逐时刻比较状态方程，同一组系数同时生成相应状态。输出由初始状态与输入唯一决定，故输入–输出及分划情形随之成立。
]

#definition[二次跟踪控制][
设 $U,Y$ 为实 Hilbert 空间，$S in cal(L)(U,Y)$，$y_0,y_d in Y$，$lambda>=0$。跟踪代价与约化代价定义为
$ J(y,u)=1/2 norm(y-y_d)^2 + lambda/2 norm(u)^2, quad J_r(u)=J(y_0+S u,u). $
其梯度为
$ nabla J_r(u)=S^*(y_0+S u-y_d)+lambda u. $
若 $U_"ad" subset U$ 为凸容许集，则一阶变分条件为
$ chevron.l nabla J_r(u), v-u chevron.r >=0 quad (v in U_"ad"). $
当 $lambda>0$ 时，最优解还满足投影不动点方程。
]

#theorem[存在唯一性与最优性][
若 $U_"ad"$ 非空闭凸且 $lambda>0$，则 $J_r$ 在 $U_"ad"$ 上有唯一极小元。更一般地，当 $lambda>=0$ 且 $U_"ad"$ 凸时，$u$ 为最优控制当且仅当上述变分不等式成立。此时 $u$ 由
$ u=P_(U_"ad")(u-lambda^(-1)nabla J_r(u))=P_(U_"ad")(-lambda^(-1)S^*(y_0+S u-y_d)) $
刻画，相应的状态–伴随最优性系统与原问题等价。
]

#proof[
将 $J_r(v)-J_r(u)$ 作二次展开：一次项给出变分不等式，二次项为 $frac(1,2) norm(S(v-u))^2+frac(lambda,2) norm(v-u)^2$。在凸情形下二次项非负，从而变分条件既必要又充分。严格正的正则项使约化泛函一致凸，闭凸集上的极小元因而存在且唯一。投影方程与变分不等式是 Hilbert 空间闭凸集投影的等价表述。
]

当控制受向量值 $L^2$ 箱约束时，乘子的投影可逐点化为区间投影，且该投影保持非扩张性，因此无限维变分不等式可化为几乎处处成立的逐点条件。

#theorem[Hinze 变分离散误差估计][
设 $u$ 与 $u_h$ 分别为连续问题及变分离散问题的唯一最优控制，$p_h$ 为离散伴随变量，并记
$ r_h=p_h-S^*(y_0+S u_h-y_d). $
则有核心余强制不等式
$ lambda norm(u-u_h)^2+norm(S(u-u_h))^2 <= chevron.l r_h, u-u_h chevron.r, $
从而
$ norm(u-u_h)<=lambda^(-1) norm(r_h), quad norm(S(u-u_h))<=frac(1,2sqrt(lambda)) norm(r_h). $
]

#proof[
将连续与离散变分不等式分别代入测试方向 $u_h$ 和 $u$ 后相加，一次项消去，余项即为 $chevron.l r_h,u-u_h chevron.r$；左端二阶项恰为 $lambda norm(u-u_h)^2+norm(S(u-u_h))^2$。分别比较该式的两项，或对相关二次式配方，即得控制误差与观测误差的界。
]

考虑连续系统 $x'(t)=A x(t)+B u(t)$，采样步长为 $h>0$。引入状态转移矩阵与保持输入矩阵
$ Phi(h)=upright("exp")(h A), quad B_d(h)=Phi(h) integral_0^h upright("exp")(-tau A) dif tau thin B = integral_0^h upright("exp")(tau A) dif tau thin B. $

#theorem[零阶保持的精确匹配][
设控制分段常值，在每个区间 $[t_k,t_(k+1)]$ 上取 $u_k$。连续状态方程的解在采样时刻满足精确递推
$ x_(k+1)=Phi(h)x_k+B_d(h)u_k. $
将全部状态与输入堆叠为 $bold(X),bold(U)$，则上述递推等价于线性方程 $F bold(X)=G bold(U)$。其状态尾块对应的矩阵 $F_t$ 单射，因此给定初值 $x_0$ 时解唯一，并由正规方程给出
$ bold(X)_t=(F_t^top F_t)^(-1)F_t^top(G bold(U)-F_1 x_0). $
对 $x'(t)=-a x(t)$（$a>0$），零阶保持的收缩因子 $upright("exp")(-a h)$ 对任意 $h>0$ 都严格小于 $1$，而大步长前向欧拉因子 $1-a h$ 可以失去稳定性。
]

#proof[
在相邻节点间控制为常数，对状态方程使用常数变易法即得 $Phi(h)$ 与 $B_d(h)$ 的表达式；逐区间迭代便得到堆叠系统。尾块 $F_t$ 沿状态递推呈单位下三角结构，方程 $F_t z=0$ 由下至上逐块迫使 $z=0$，故 $F_t$ 列满秩且 $F_t^top F_t$ 正定，正规方程给出唯一的状态尾块。标量情形则直接比较指数收缩因子与前向欧拉因子的模长。
]
