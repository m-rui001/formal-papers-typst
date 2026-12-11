== 柱面算子与抛物型完全非线性方程的内正则性

设 $n > 0$，把 $bb(R)^n$ 分解为截面与轴向的乘积 $bb(R)^(n-1) times bb(R)$。对截面区域 $Omega subset bb(R)^(n-1)$，记 $D(Omega)$ 为以 $Omega$ 为截面、沿轴向无限延伸的柱体，$Gamma(Omega)$ 为其侧边界，$D_I(Omega)$ 为轴向坐标落在 $I subset bb(R)$ 内的截段。截面向量 $nu'$ 可提升为轴向分量为零的向量 $tilde(nu)$；若 $nu'$ 是 $Omega$ 在 $y_0 in partial Omega$ 处的内单位法向量，则 $tilde(nu)$ 是 $D(Omega)$ 在每个 $(y_0, s)$ 处的内单位法向量。开性与连通性从截面和轴向区间遗传给柱体，$D(Omega)$ 的拓扑边界恰为 $Gamma(Omega)$，其闭包是 $overline(Omega)$ 的柱面逆像。

#definition[柱面漂移算子与整柱解][设 $k$ 为 $bb(R)^n$ 上的向量场，$f : bb(R) -> bb(R)$，令 $L_k w = -Delta w + chevron.l k(x), nabla w chevron.r$。称 $u(t, x)$ 是方程 $partial_t u + L_k u = f(u)$ 在 $bb(R) times D(Omega)$ 上的古典整柱解，若它在 $bb(R) times overline(D(Omega))$ 上连续，关于 $t$ 可微、关于 $x$ 二阶连续可微，并在 $Gamma(Omega)$ 上满足齐次 Neumann 条件 $chevron.l nabla u, tilde(nu) chevron.r = 0$。]

设 $f in C^2([0, 1])$ 满足 $f(0) = f(1) = 0$，存在 $theta in (0, 1)$ 使 $f$ 在 $(0, theta)$ 上为负、在 $(theta, 1)$ 上为正，且两端导数为负，则称 $(f, theta)$ 为侵入型双稳非线性。若 $c > 0$ 且 $phi$ 满足 $phi''(z) - c phi'(z) + f(phi(z)) = 0$、$0 < phi < 1$、$phi' > 0$，则称 $(phi, c)$ 为正向侵入行波。由此可定义解在 $t -> -infinity$ 时从该波均匀辐射、在 $t -> +infinity$ 时以相移 $beta$ 均匀收敛，以及被两个平移波夹住的陷获条件；正向渐近相移由极限唯一确定。

#proposition[平面柱面波与轴向障碍][若漂移场 $k$ 在 $D(Omega)$ 上的轴向分量为零，则平面提升 $u(t, x) = phi(x_1 + c t)$ 是整柱解，它在 $t -> -infinity$ 时从 $(phi, c)$ 辐射，在 $t -> +infinity$ 时以零相移收敛。一维的 Fife–McLeod 上下障碍 $phi(x_1 + xi t) - q(t)$ 经同一提升给出柱面上的下解与上解；把轴向坐标不超过 $a$ 的定常解在右侧用 $1$ 延拓，得到 $a$-界面的容许定常上解，它在 $t -> -infinity$ 时渐近地控制任意正向侵入行波。]

下面转向抛物型完全非线性方程 $partial_t u = F(x, t, u, nabla u, D^2 u)$ 的内正则性。设 $0 < lambda_0 <= Lambda_0$，并称 $F$ 一致抛物，若对每个对称半正定矩阵 $N$ 有 $lambda_0 op("tr")(N) <= F(x, t, z, p, R + N) - F(x, t, z, p, R) <= Lambda_0 op("tr")(N)$。

#theorem[秩一锥分解][给定 $0 < lambda_1 <= Lambda_1$，存在有限个单位向量 $gamma_1, dots, gamma_N$ 及正数 $0 < delta_1 <= delta_2$，使得每个满足 $lambda_1 norm(xi)^2 <= chevron.l A xi, xi chevron.r <= Lambda_1 norm(xi)^2$ 的对称矩阵 $A$ 都可表示为秩一矩阵 $gamma_k gamma_k^T$ 的正系数组合，系数由 $A$ 的元素经一个与 $A$ 无关的线性映射给出，并带有由 $delta_1, delta_2$ 给出的一致定量控制。]

最大原理一侧的关键是抛物型 Aleksandrov–Bakelman–Pucci–Krylov–Tso 估计：设 $v$ 在 $overline(B)(x_0, R) times [t_1, t_2]$ 的邻域上二阶连续可微，在抛物边界上非正，在内部某点取正值，且漂移项的范数不超过阈值 $min(1/2, lambda_0/2)$，则 $sup v$ 被抛物型上接触集上方程右端的 $L^(n+1)$ 范数控制，常数只依赖 $n, lambda_0, Lambda_0$；上接触集由存在空间仿射函数在先前时刻从上方接触 $v$ 的点组成，且可测。取高斯型障碍 $h(x, t) = (t + tau_0)^(-p) exp(-q norm(x)^2/(t + tau_0))$，并作抛物型仿射重标 $(y, s) mapsto (x_0 + r y, a + r^2 s)$（其 Jacobi 行列式为 $r^(n+2)$），即可把上述原理化为单位柱上的测度估计：存在只依赖 $n, lambda_0, Lambda_0$ 的 $M > 1$ 与 $c_"vol" > 0$，只要解在某内点超过 $M$，其下方柱体中集合 $\{u <= 0\}$ 的测度就至少为 $c_"vol"$。

#theorem[抛物型弱 Harnack 不等式][设 $n >= 1$，$0 < lambda_0 <= Lambda_0$。存在 $p_0 in (0, 1/2]$ 与 $C_"wh" > 0$，只依赖 $n, lambda_0, Lambda_0$，使对任意 $r > 0$ 及向后抛物柱 $overline(B)(x_c, 10 sqrt(n) r) times [t_c - 8 h_0 r^2, t_c]$ 上的非负古典解 $u$，有
$ (integral.double_Phi u^(p_0) dif x dif t)^(1/p_0) <= C_"wh" inf_(overline(B)(x_c, r/4) times [t_c - 4 h_0 r^2, t_c]) u, $
其中 $Phi$ 是该柱内由抛物重标得到的下方平均柱，$h_0 = 8 n T_0$，$T_0 = 1/(8 n Lambda_0 + 4)$。]

#proof[把单位柱测度估计逐层地施加在抛物型二进盒上；盒的边长为 $2^k$、时间步长为 $h_0 4^k$，由嵌套性、互不相交性与极大元性质，每个与例外集交密度超过 $1 - mu$ 的盒子都把其时间平移父盒并入被控制的集合。再用墨迹覆盖引理把这些盒子的体积和控制在例外集体积的常数倍以内，即得平均柱上的积分下界。]

在二阶导数一侧，取 $N + 1$ 个 Evans–Krylov 函数：$-partial_t u$ 以及沿上述方向向量的二阶导数 $chevron.l D^2 u gamma_k, gamma_k chevron.r$。借助 2-jet 集的紧性及其定量加厚、矩阵对称化、关于 Hessian 的凹性，以及把方程对 $x$ 与 $t$ 求导后得到的线性化抛物不等式，可以证明这组函数在向后抛物柱上的局部振幅按固定比例 $theta in (0, 1)$ 收缩。

#theorem[Evans–Krylov 内正则性][设 $K subset U$ 紧，$Omega_"jet"$ 为开 2-jet 区域且其对称矩阵纤维为凸集，$F$ 在其上光滑、关于 Hessian 凹并一致抛物，$K_"jet" subset Omega_"jet"$ 紧。若光滑解的 2-jet 落在 $K_"jet"$ 中且满足一致的 $C^(2,1)$ 界，则存在 $beta in (0, 1)$，使 $u$ 在 $K times [t_0 + epsilon, T]$ 上有一致的抛物型 $C^(2,beta)$ 界，并进而有各阶时空导数的一致界；初值时刻 $t = 0$ 的情形同样成立。]

#proof[由局部振幅收缩的迭代得到 $C^(2,beta)$ 界，再以它为起点作抛物型 Schauder 自举，得到各阶导数的界。初值时刻的情形先用半空间的光滑延拓算子把解延拓到 $t < 0$，并在 $\{t = 0\}$ 上按各阶 jet 拼接；光滑演化方程保证该拼接是唯一的，于是正时刻的估计可以一致地搬到初值时刻。]

#corollary[无凹性的标量迹情形][若 $F$ 具有标量迹结构，即 $F(x, t, z, p, R) = Phi(x, t, z, p, sum_(i j) a_(i j)(x, p) R_(i j))$，其中系数光滑且对称，则无需任何 Hessian 凹性或凸性假设，上述 $C^(2,beta)$ 界与各阶导数界仍然成立：先用弱 Harnack 不等式得到 $partial_t u$ 的 $C^(0,beta_1)$ 估计，再把它反解为一致椭圆的标量方程。]
