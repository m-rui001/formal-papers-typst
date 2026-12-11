== 常微分方程的渐近、稳定性与守恒结构

设 $kappa > 0$，$eta$ 在半直线 $[xi_0, infinity)$ 上连续且可积。振荡型方程 $W'' + kappa^2 W = eta W$ 的解可用一对缓变振幅表示。

#definition[缓变振幅][
方程 $W'' + kappa^2 W = eta W$ 的解的两个振幅定义为
$ a_1 (xi) = cos(kappa xi) W(xi) - kappa^(-1) sin(kappa xi) W'(xi) $
与
$ a_2 (xi) = sin(kappa xi) W(xi) + kappa^(-1) cos(kappa xi) W'(xi) $。
]

二者由 $W$ 与 $W'$ 精确重构，并满足恒等式 $norm(a_1 (xi))^2 + norm(a_2 (xi))^2 = norm(W(xi))^2 + kappa^(-2) norm(W'(xi))^2$。沿方程求导得 $a_1' = -kappa^(-1) sin(kappa xi) eta(xi) W(xi)$ 及其对称形式，右端可积；由 Grönwall 型估计，两个振幅一致有界并各有极限。

#theorem[振荡型 Liouville–Green 渐近][
设 $W$ 为 $W'' + kappa^2 W = eta W$ 在 $[xi_0, infinity)$ 上的解。则存在 $d_+, d_- in bb(C)$ 使
$ W(xi) - d_+ e^(i kappa xi) - d_- e^(-i kappa xi) -> 0 $ $(xi -> infinity)$。
实解相应地写成 $W(xi) = A sin(kappa xi - phi_0) + o(1)$。若两个振幅都趋于 $0$，或 $W(xi) -> 0$，则 $W$ 与 $W'$ 在 $[xi_0, infinity)$ 上恒为零。
]

#proof[
振幅的导数可积，故振幅收敛；代入重构公式即得渐近式。零振幅情形由上述平方和恒等式推出。
]

指数型方程 $W'' - kappa^2 W = eta W$ 用 Volterra 压缩映射构造衰退解与主导解，二者的 Wronskian 为 $2 kappa$；若 $e^(kappa xi) W(xi) -> 0$，则 $W$ 恒为零。沿幂坐标 $z$ 作规范变换 $W(xi) = (sqrt(z'(xi)))^(-1) w(z(xi))$，方程化为带势
$ psi = (z')^2 g(z) + 3 (z'')^2 slash (4 (z')^2) - z''' slash (2 z') $
的同型方程，该势在幂坐标下有显式表达。

标量线性方程的解集是齐次解空间的平移，二阶方程可由 Wronskian 作常数变易；常数系数与 Cauchy–Euler 方程按根的重数显式分类，仿射重标度把任意闭区间化为 $[-1, 1]$。

设 $v$ 为赋范空间上的向量场，其极大流定义域在时刻 $t$ 的切片记为 $D_t$。时刻 $t$ 的映射在 $D_t$ 上单射，带定义域保护的原像满足半群律；雅可比行列式严格为正，零测集的原像仍为零测集。

#theorem[Liouville 定理][
设 $E$ 为有限维实赋范空间，$v : E -> E$ 为 $C^1$ 向量场，$Phi$ 为其流。则 $det D Phi_t (x)$ 沿轨道的变化率由散度决定，即
$ d slash (d t) det D Phi_t (x) = op("tr")(D v(Phi_t (x))) det D Phi_t (x) $。
若 $v$ 无散，则 $det D Phi_t (x) = 1$，且每个时刻的映射保持任意加性 Haar 测度。
]

#proof[
对变分方程取迹并应用算子值 Liouville–Jacobi 公式；无散时行列式恒为 $1$，再由变量替换得测度守恒。
]

哈密顿向量场关于辛形式反对称因而无散，故自治与含时哈密顿流都保持相空间体积；径向膨胀流则因散度为正而不保体积。

对全局 Lipschitz 的非自治方程 $gamma' = F(t, gamma)$，解由积分方程唯一确定并满足群胚律；解之差有 Grönwall 型估计，解对初值任意阶光滑依赖。对连续向量场，极大延拓若有限，则轨道不能始终留在开区域内的紧集中；时间分片连续且状态局部 Lipschitz 的向量场，其 Carathéodory 解唯一。

比较原理是共同工具：标量方程在单侧 Lipschitz 条件下保持上下解的序，去掉该条件时 Peano 分支给出反例；带单调权的 Grönwall 不等式、logistic 方程的显式解与超线性零俘获是其变体。

#theorem[Nagumo 可行性定理][
设 $E$ 为闭球紧的实赋范空间，$S subset E$ 闭，$f : E -> E$ 全局 Lipschitz，且 $f(x)$ 对每个 $x in S$ 属于 $S$ 在 $x$ 处的 Bouligand 切锥。则从 $x_0 in S$ 出发的解对所有 $t >= 0$ 留在 $S$ 中。线性情形：闭凸集在 $t mapsto e^(t L)$ 下正不变、切锥条件 $L x in T_S x$、小步长后向 Euler 预解式保持该集，三者等价。
]

#proof[
切锥的差商刻画与标量 Dini 比较原理给出不变性；线性情形用预解式的 Laplace 表示与切锥的右极限刻画互推。
]

稳定性理论建立在谱信息与 Lyapunov 函数之上：对数范数给出线性 Carathéodory 方程解范数的双侧指数估计，Gershgorin 行和判据及其加权形式给出 Hurwitz 稳定的充分条件。

#theorem[平衡点的局部与一致渐近稳定性][
设 $f : E -> E$ 在平衡点 $x_0$ 处可微，导数 $A$ 为 Hurwitz 稳定，则从 $x_0$ 附近出发的解局部指数衰减；若 $A$ 有实部为正的特征值，则 $x_0$ 不稳定。非自治情形下，若 $f$ 联合连续且一致有界，Lyapunov 导数负半定并由一个在紧球壳上确实非零的辅助函数控制，则原点一致渐近稳定。
]

#proof[
稳定情形用 Lyapunov 二次型 $Q(u) = integral_0^infinity lr(chevron.l e^(s A) u, e^(s A) u chevron.r) dif s$ 的强制性与恒等式 $2 Q(u, A u) = -norm(u)^2$；不稳定情形用 Chetaev 移位二次型；一致渐近稳定性由辅助函数排除非零极限集。
]

非光滑情形以 Clarke 正则的 Lyapunov 函数给出 LaSalle 不变原理，并由上右 Dini 导数得到有限时间稳定判据。

矩阵 Riccati 方程与线性块方程的对应是另一条主线。

#theorem[矩阵 Radon 引理][
设系数块连续，$W$ 为 $m times n$ 矩阵值函数。则 $W$ 满足
$ W' = M_21 + M_22 W - W M_11 - W M_12 W $
当且仅当存在线性块系统 $Q' = M_11 Q + M_12 P$、$P' = M_21 Q + M_22 P$ 的解，使 $Q$ 可逆且 $W = P Q^(-1)$。
]

#proof[
对 $P Q^(-1)$ 求导并代入块方程即得正向结论，反向由线性系统的存在唯一性给出。解 $W = tan t$ 在 $pi slash 2$ 处爆破，说明 $Q$ 的可逆性不可去掉。
]

最后，化学与种群模型给出具体实例。质量作用网络的漂移可分解为 $F(x) = Y A(k) x^Y$，化学计量守恒律沿轨道保持，非负卦限前向不变。平面捕食-食饵系统以
$ H(x, y) = (x - bar(x) - bar(x) log(x slash bar(x))) + (y - bar(y) - bar(y) log(y slash bar(y))) $
为守恒量，其子水平集紧致，故正轨道整体存在且周期；广义系统在相互作用矩阵 Lyapunov 对角稳定时全局渐近稳定。单位区间上的四阶 Navier 边值问题具有非负 Green 函数与任意阶正则提升；Nikiforov–Uvarov 方法把广义超几何型方程化为标准型并给出量子化条件；分数阶线性系统的扇形稳定性在二阶情形有显式的临界阶判据。
