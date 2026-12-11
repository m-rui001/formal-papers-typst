== 多元解析组合学

设 $B(z) = sum_n b_n z^n$ 是 $d$ 元形式幂级数，$n in bb(N)^d$ 为多重指标，$z^n = product_j z_j^(n_j)$。系数非负时，$B$ 在正象限上单调：若 $0 <= x_j <= y_j$ 且级数在 $y$ 处绝对收敛，则 $B(x) <= B(y)$；在闭多圆盘上有 $abs(B(z)) <= B(zeta)$，并且非零级数的配分函数严格为正。因此下述倾斜分布确为概率分布，其支撑恰为 $op("supp")(B)$，矩母函数满足
$ sum_n p_s(n) e^(lr(chevron.l n, t chevron.r)) = frac(B(e^(s+t)), B(e^s)) $，
取对数即得移位恒等式 $Lambda(s+t) - Lambda(s)$；对于多项式，这些和都化为有限和。

#definition[支撑、周期性与指数倾斜][
系数支撑是 $op("supp")(B) = lr(\{ n | b_n != 0 \})$，其差集在 $bb(R)^d$ 中张成的线性子空间的维数称为 $B$ 的支撑秩，等于 $d$ 时称 $B$ 具有满支撑秩。若存在方向向量 $p in bb(N)^d$（至少有一个坐标不被 $q$ 整除）与余数 $r in bb(N)$，使每个 $n in op("supp")(B)$ 都满足 $sum_j p_j n_j = r + q k$（$k in bb(N)$），则称 $B$ 是 $q$-周期的；对所有 $q >= 2$ 均不成立时称 $B$ 非周期。

对多半径 $zeta in [0, infinity)^d$，记闭多圆盘 $bar(D)(zeta) = lr(\{ z in bb(C)^d | abs(z_j) <= zeta_j \})$，其特征边界为环面 $T(zeta) = lr(\{ z in bb(C)^d | abs(z_j) = zeta_j \})$。若 $B$ 的系数非负且在多半径 $e^t$（逐坐标取指数）的闭多圆盘上绝对收敛，则指数倾斜分布与累量生成函数分别为
$ p_t(n) = frac(b_n e^(lr(chevron.l n, t chevron.r)), B(e^t)), quad Lambda(t) = log B(e^t) $。
]

#proposition[支撑秩与周期性的刻画][
设 $E subset bb(Z)^d$ 的实张成维数为 $k$，则其正交补 $lr(\{ x in bb(R)^d | forall v in E, sum_j v_j x_j = 0 \})$ 的维数为 $d - k$，并可取到 $d - k$ 个实线性无关的整向量。特别地，若 $B$ 的支撑秩为 $k$，则存在整向量 $p_i$ 与整数 $r_i$，使每个 $n in op("supp")(B)$ 满足 $sum_j p_(i j) n_j = r_i$；当 $p_(i j) != 0$ 时，第 $j$ 个坐标由其余坐标唯一确定。

若 $op("supp")(B)$ 含有一个平移的坐标标架 $lr(\{ m_0, m_0 + e_1, dots, m_0 + e_d \})$，则 $B$ 具有满支撑秩且非周期。在交换环上，一元级数是 $q$-周期的当且仅当 $B(z) = z^r C(z^q)$；多元情形则当且仅当存在权向量 $p$ 与二元级数 $E$，使 $B(z_1 y^(p_1), dots, z_d y^(p_d)) = y^r E(z, y^q)$。此外，$B(z) product_j (1 - z_j)^(-1)$ 中 $z^L$ 的系数等于 $sum_(l <= L) lr([ z^l ]) B(z)$。
]

记 $Psi_B$ 为使 $B$ 在 $e^t$ 的某个邻域内绝对收敛的 $t in bb(R)^d$ 所成的集合，它是开集。

#theorem[累量函数的严格凸性][
设 $B$ 是系数非负的非零 $d$ 元幂级数，则 $Lambda$ 在 $Psi_B$ 上 $C^infinity$，其梯度与二阶导数分别是倾斜分布的均值向量与协方差矩阵：
$ D Lambda(t)(u) = sum_j mu_j(t) u_j, quad u^T H(t) u = sum_n p_t(n) lr(chevron.l n - mu(t), u chevron.r)^2 $。
若 $B$ 具有满支撑秩，则 $H(t)$ 正定，$Lambda$ 严格凸，梯度映射单射；特别地，若 $op("grad") Lambda(tau) = mu$，则 $tau$ 是 $Lambda(t) - lr(chevron.l mu, t chevron.r)$ 的唯一严格全局极小点。
]
#proof[各阶矩的可和性由 $e^t$ 邻域内的绝对收敛给出，于是可以逐项求导；二次型恒等式就是方差非负性。该二次型为零当且仅当 $u$ 与差集支撑中的每个向量正交，满支撑秩迫使 $u = 0$，严格凸性、梯度单射与鞍点最优性随之而来。]

#theorem[多元水仙花唯一性][
设 $B$ 的系数非负，具有满支撑秩且非周期，并在多半径 $zeta > 0$ 的闭多圆盘上绝对收敛。则对每个 $z in bar(D)(zeta)$ 都有 $abs(B(z)) <= B(zeta)$，且等号成立当且仅当 $z = zeta$。若只要求在环面 $T(zeta)$ 上唯一达到最大模，则无需满支撑秩假设，此时结论与正多半径的选取无关。
]
#proof[多圆盘上的三角不等式表明，等号要求所有非零项 $b_n z^n$ 方向相同；满支撑秩把这些项的相位关系化为整向量关系，非周期性再排除剩余的相位，而周期性的二元分解给出反向的结论。]

#example[条件的必要性][
一元多项式 $1 + z_1^2$ 具有满支撑秩却是 $2$-周期的，它在 $-1$ 处同样达到最大模 $2$。二元多项式 $1 + z_1 z_2$ 非周期，但支撑秩小于 $2$，累量 Hessian 在原点退化，并在 $(i, -i)$ 处达到最大模 $2$。
]

鞍点处的二阶项由高斯积分给出。实对称正定矩阵 $H$ 的全空间高斯积分等于 $sqrt((2 pi)^d / op("det") H)$；对复对称矩阵只需其实部正定，此时积分等于 $(2 pi)^(d/2)$ 除以 $H$ 的特征值主平方根之积，该乘积的平方为 $op("det") H$，并在实部半正定的同伦上连续。鞍点处出现的正象限积分只涉及临界坐标集 $lr(\{ j | e^(tau_j) < 1 \})$，其二次型由 $H^(-1)$ 在该坐标集上的主子矩阵给出。对等相关矩阵 $H_d = frac(1, 6)(I_d + frac(1, 2) J_d)$，其逆为 $6(I_d - frac(1, d + 2) J_d)$，行列式为 $frac(d + 2, 2 dot 6^d)$，相应的正象限积分由 Ruben 恒等式化归为低维情形；带简单极点的 Fourier--Laplace 变换则把高斯矩化为 Wick 多项式。

系数本身可在环面上提取：若 $B$ 在 $bar(D)(zeta)$ 上绝对收敛，则
$ b_n = frac(1, (2 pi)^d zeta^n) integral_((-pi, pi)^d) B(zeta e^(i theta)) e^(- i lr(chevron.l n, theta chevron.r)) dif theta $。

#theorem[多元拉普拉斯方法][
设 $phi$ 在 $bb(R)^d$ 的原点附近 $C^3$，$phi(0) = 0$，$D phi(0) = 0$，$H = D^2 phi(0)$ 的实部正定，且 $phi(x) - frac(1, 2) x^T H x = O(norm(x)^3)$。则
$ integral_(bb(R)^d) e^(- n phi(x)) dif x = (2 pi)^(d / 2) (op("det") H)^(-1/2) n^(-d / 2) (1 + o(1)) $。
相位的常数项与任意内点临界点的情形由平移与提出 $e^(-n phi(0))$ 得到。若 $phi$ 在原点实解析，则只需 $H$ 非奇异，结论仍成立，其中平方根取特征值主平方根之积；所需的等高线变形由实坐标立方体上的全纯同伦与 Stokes 定理给出。
]
#proof[把积分限制在原点附近并作代换 $x = u / sqrt(n)$，三次余项贡献 $O(n^(-1/2))$，主项由上述高斯积分给出。一维基准 $lim_(n -> infinity) sqrt(n) integral_(-1)^1 e^(- n x^2 / 2) dif x = sqrt(2 pi)$ 说明了常数；相位在原点不为零时结论不成立。]
