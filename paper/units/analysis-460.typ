== 黏性解的基本工具与比较原理

设 $E$ 为实内积空间。称连续算子 $F(x, r, p, X)$ 退化椭圆，如果它在对称算子变量上关于 Loewner 序反单调。

#definition[二阶半射][设 $Omega subset E$，$u : E -> bb(R)$，$x in Omega$。$u$ 在 $x$ 处相对于 $Omega$ 的上二阶半射 $J^{2,+}_Omega u(x)$ 由所有满足下述条件的对 $(p, X) in E times cal(L)(E)$ 组成：$X$ 对称，且对每个 $epsilon > 0$，在 $Omega$ 中 $x$ 的某邻域上有
$ u(y) <= u(x) + chevron.l p, y - x chevron.r + frac(1, 2) chevron.l X (y - x), y - x chevron.r + epsilon norm(y - x)^2 . $
其闭包由半射中的元素沿收敛的点列取极限得到；下二阶半射及其闭包由反向不等式定义。]

若 $phi$ 在 $x$ 处从上方切触 $u$ 且二阶连续可微，则 $(nabla phi(x), D^2 phi(x))$ 属于上二阶半射；严格切触要求在 $x$ 之外严格不等。

#theorem[黏性下解的等价刻画][设 $F$ 连续，$u$ 在 $Omega$ 上连续。则下列条件等价：
（1）对每个在 $x$ 处从上方切触 $u$ 的 $C^2$ 函数 $phi$，有 $F(x, u(x), nabla phi(x), D^2 phi(x)) <= 0$；
（2）同一不等式对严格从上方切触的 $C^infinity$ 函数成立；
（3）对每个 $(p, X) in J^{2,+}_Omega u(x)$ 有 $F(x, u(x), p, X) <= 0$；
（4）对每个 $(p, X) in overline(J)^{2,+}_Omega u(x)$ 有同一不等式。
对 $F >= 0$ 与下二阶半射的版本对偶成立。]
#proof[由光滑切触函数的二次近似得到（1）与（3）的等价；严格切触由减去小的严格凸二次项得到；闭包方向由连续性给出。]

Crandall–Lions 稳定性引理断言：若连续函数列 $u_k$ 局部一致收敛到 $u$，而 $phi$ 在 $x_0$ 处严格从上方切触 $u$，则对充分大的 $k$，$u_k$ 在 $x_0$ 附近被 $phi$ 的小扰动从上方切触；下方版本对偶。单调换元则说：若 $psi$ 二阶连续可微且导数为正，则 $psi(u)$ 的上二阶半射拉回后落在 $u$ 的上二阶半射中。

对有上界的 $u$ 与 $epsilon > 0$，二次上卷积
$ u^epsilon(x) = sup_(y in s) lr(( u(y) - frac(1, 2 epsilon) norm(x - y)^2 )) $
在距 $s$ 不超过 $R$ 的集合上是 $R / epsilon$-Lipschitz 的，加上 $frac(1, 2 epsilon) norm(x)^2$ 后凸；其半射可转移为 $u$ 在取到上确界的点处的半射，下卷积由取负对偶定义。Jensen 引理说：若 $u$ 加上 $frac(C, 2) norm(x)^2$ 后凸，则球内使某个线性扰动取得极大值的点集具有正测度。

#lemma[Crandall–Ishii 引理][设 $E$ 有限维，$Omega subset E$ 开，$u, v$ 在 $Omega$ 上连续，$epsilon, r > 0$。若 $(x_0, y_0)$ 是 $u(x) - v(y) - frac(1, 2 epsilon) norm(x - y)^2$ 在 $overline(B)(x_0, r) times overline(B)(y_0, r) subset Omega times Omega$ 上的极大点，则存在对称算子 $X, Y$，使
$ (epsilon^(-1) (x_0 - y_0), X) in overline(J)^{2,+}_Omega u(x_0) , quad (epsilon^(-1) (x_0 - y_0), Y) in overline(J)^{2,-}_Omega v(y_0) , $
并且 $X <= Y$，两者算子范数均不超过 $3 / epsilon$。以任意对称二次型耦合的版本，以及只假设 $u$ 上半连续、$v$ 下半连续的版本同样成立。]
#proof[先用四次项与线性项归一化，使 $(x_0, y_0)$ 成为严格极大点且一阶耦合消失；再对二次上卷积取极大点并应用二阶必要条件，最后令扰动参数趋于零。]

上述条件（1）定义的函数称为 $F(x, u, nabla u, D^2 u) = 0$ 的黏性下解，同时为下解与上解时称为黏性解。两个下解的逐点最大值仍为下解，一族上半连续下解的逐点上确界的上半连续包络仍为下解，上解对偶。结合稳定性与比较原理，Perron 方法给出解的存在性：取介于下解屏障与上解屏障之间的上半连续下解族，其逐点上确界的下半连续包络仍介于两屏障之间。

#theorem[比较原理][设 $Omega$ 为有限维欧氏空间中的有界开集，$F$ 为关于零阶变量单调的退化椭圆算子。若上半连续下解 $u$ 与下半连续上解 $v$ 在边界上满足 $u <= v$，则在 $Omega$ 上 $u <= v$。没有零阶项时改设 $u$ 为严格下解；在一般实 Hilbert 空间上，若 $v$ 是严格的古典上解，结论同样成立。]
#proof[若 $u - v$ 在内部取得正的最大值，则对 $u(x) - v(y) - frac(1, 2 epsilon) norm(x - y)^2$ 作变量加倍，在极大点处应用 Crandall–Ishii 引理，再由退化椭圆性令 $epsilon -> 0$ 得出矛盾。]

一阶理论平行地展开。称 $u$ 为 $F(x, u(x), nabla u(x)) = 0$ 的黏性下解，如果对每个在 $x_0$ 处从上方切触 $u$ 的 $C^1$ 检验函数 $phi$ 有 $F(x_0, u(x_0), nabla phi(x_0)) <= 0$，上解与解对偶定义；$C^1$ 函数是黏性解当且仅当它逐点满足方程。演化方程 $partial_t u + H(x, nabla_x u) = 0$ 用关于 $(t, x)$ 的 $C^1$ 检验函数定义黏性解，非自治与反向形式同样处理，反向问题经时间反演化为正向问题。障碍方程把方程与约束 $u >= g$ 合并为取小值的不等式，在动量线性增长时比较原理与唯一性成立。对不连续函数，用上、下半连续包络分别检验下解与上解条件。最优控制问题中，Bellman 哈密顿量 $H(x, p) = sup_(a in U) (- chevron.l p, f(x, a) chevron.r - L(x, a))$，动态规划的次优与超优条件分别给出下解与上解。

#theorem[有限传播锥比较][设 $F(t, x, r, p)$ 连续，$u$ 与 $v$ 是反向方程 $partial_t w + F(t, x, w, nabla_x w) = 0$ 在 $(t_0, T) times Omega$ 上的连续黏性解。若两者在终端锥底 $overline(B)(x_1, C (T - t_1) + rho)$ 上相同，则在 $(t_1, x_1)$ 处相同；特别地得到全局比较与唯一性，前向演化方程的结论由时间反演得到。]
#proof[以终端值为上界的锥函数作障碍，在其顶点附近作变量加倍论证，得到锥底上的比较，再沿特征速度传播到内部。]

#example[非光滑的黏性解][在实直线上，$u(x) = - norm(x)$ 是方程 $u + sqrt(norm(nabla u)^2 + 1) = - norm(x) + sqrt(2)$ 的黏性解，但不属于 $C^1$；锥函数 $q(x) = 1 - norm(x)$ 是单位球上程函方程 $norm(nabla q) - 1 = 0$ 的黏性解，而 $-q$ 不是上解。]

归一化 $p$-Laplace 射符号在 $q = 0$ 处用最小与最大特征值作上下半连续延拓；按非降序排列的特征值还给出截断 Laplace 算子。对 $infinity$-上调和函数，向下锥比较给出内部梯度界 $norm(nabla u(x_0)) <= u(x_0) / (r - norm(x_0 - c))$；连续函数的黏性凸性在开凸集上与凸性等价。
