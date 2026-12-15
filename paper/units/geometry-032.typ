== 双形式、活动标架与参数曲面

设 $R$ 为交换环，$V,W$ 为 $R$-模。对非负整数 $r,s$，称 $(Lambda^r V) times.o (Lambda^s W)$ 的元素为 $V$ 与 $W$ 之间的 $(r,s)$-双形式；当 $W=V$ 时，称为 $V$ 上的 $(r,s)$-双形式。两个双形式的第一、第二外幂因子分别作外积，得到双分次外积；交换两个因子给出转置。满足 $T=T^T$ 的 $(r,r)$-双形式称为曲率结构，它们对外积封闭。

#definition[双形式与转置][上述双分次外积、转置及曲率结构的概念构成双形式代数的基础；次数搬运、对偶配对与曲率结构的对称化均在此框架内进行。]

在有限维实内积空间上，外幂的标准内积使双形式可在有序向量组上取值，并可自然识别为取值于交替形式空间的交替形式；帕塞瓦尔恒等式及高阶外积的评价由此得到。取定 $V,W$ 的定向，记全 Hodge 星号为 $J$。

#theorem[Hodge 星号][若 $r_1+r_2=op("dim") V$、$s_1+s_2=op("dim") W$，则左、右及全 Hodge 星号给出双形式间的线性等距。左、右星号可交换，且
$ J^2 T = (-1)^(r_1 r_2 + s_1 s_2) T. $
它们由
$ chevron.l J T_1, T_2 chevron.r = op("vol")(T_1 and T_2), quad op("vol")(T_1 and J T_2) = chevron.l T_1, T_2 chevron.r $
刻画。偶中间次数时星号为对合，给出自对偶与反自对偶的正交分裂；在双形式上所得星号不依赖定向，并与转置相容，因而保持曲率结构。]

设 $I subset bb(R)$ 为非平凡区间。若光滑映射 $gamma,nu_1,nu_2:I -> bb(R)^3$ 满足 $nu_1,nu_2$ 单位正交且 $gamma'$ 与之均正交，令 $mu=nu_1 times nu_2$，则称 $(gamma,nu_1,nu_2)$ 为活动标架曲线。定义
$ ell = chevron.l nu_1', nu_2 chevron.r, quad m = chevron.l nu_1', mu chevron.r, quad n = chevron.l nu_2', mu chevron.r, quad alpha = chevron.l gamma', mu chevron.r. $
其标架方程恰为
$ nu_1' = ell nu_2 + m mu, quad nu_2' = -ell nu_1 + n mu, quad mu' = -m nu_1 - n nu_2, quad gamma' = alpha mu. $

#theorem[标架曲线的存在与合同唯一性][在非平凡区间上，给定光滑函数 $ell,m,n,alpha$ 及初始点、初始位置与初始正定向标准正交标架，存在唯一的活动标架曲线具有这些曲率与初值。两条活动标架曲线相差保持定向的欧氏刚体运动，当且仅当其四个曲率处处相等。球面勒让德曲线的相应结论以两个球面曲率及纯旋转形式成立。]

对非退化空间曲线，取主法向量与副法向量即得活动标架曲线，其四个曲率为
$ (norm(gamma') tau, -norm(gamma') kappa, 0, norm(gamma')). $
单位速度情形的经典 Frenet–Serret 基本定理是其特例。

#definition[参数曲面的基本形式][设 $sigma:bb(R)^2 -> bb(R)^3$ 在 $p$ 处二次可微，记 $partial_i sigma$ 为坐标切向量，$N$ 为单位法向量。定义
$ I_(i j) = chevron.l partial_i sigma, partial_j sigma chevron.r, quad II_(i j) = chevron.l partial_i partial_j sigma, N chevron.r, $
并令 $W = -I^(-1) II$、$K = op("det") W$、$H = -frac(1, 2) op("tr") W$。称 $I$、$II$ 为第一、第二基本形式矩阵，$W$ 为魏因加滕矩阵，$K,H$ 分别为高斯曲率与平均曲率。]

在正则点有 $K = frac(op("det") II, op("det") I)$，且 $H^2=K$ 恰刻画脐点；非脐点附近存在保持定向的光滑主方向坐标，两主曲率由 $H$ 与 $sqrt(H^2-K)$ 给出。第一基本形式确定 Christoffel 符号与曲面散度，魏因加滕公式和 Mainardi–Codazzi 方程给出第二基本形式的相容条件，Beltrami 微分参数及第二基本形式拉普拉斯均由此定义。面积元
$ norm(partial_0 sigma times partial_1 sigma) = sqrt(op("det") I) $
等于二维雅可比，故在可测参数集上，豪斯多夫测度、Bochner 积分与标量曲面积分均可拉回到参数域，且刚体运动保持面积元。

在开集 $U subset bb(R)^2$ 上，若实 $1$-形式对 $(omega_1,omega_2)$ 处处满足 $omega_1 and omega_2 != 0$，则称为余标架。另取连接形式 $omega_(12),omega_(13),omega_(23)$，它们描述适配正交活动标架的无穷小移动，并须满足曲面的六个 Cartan 结构方程（其中包含 Gauss 方程）。

#theorem[Bonnet 局部曲面定理][设 $U subset bb(R)^2$ 为开集，$omega_1,omega_2,omega_(12),omega_(13),omega_(23)$ 为 $C^1$ 的 $1$-形式。则每点存在一个邻域，使这五个形式由某 $C^2$ 浸入曲面及适配的正定向标准正交活动标架实现，当且仅当 $(omega_1,omega_2)$ 为余标架且五者满足 Cartan 结构方程。在连通开集上，这样的实现除相差保持定向的欧氏刚体运动外唯一。]

#proof[必要性来自对适配标架求导并按正交基比较系数；充分性将结构方程写成一阶 Pfaff 方程组，其相容性正是 Frobenius 可积条件，积分后得到局部正交标架与位置映射。唯一性归结为正交矩阵值初值问题的唯一性：两解的差积分后给出常刚体运动。]

例如平坦平面、抛物柱面与竖直圆柱给出显式模型；贝尔特拉米上半平面的五个余标架形式满足结构方程，因而局部实现为 $K=-1$ 的伪球面，而改动连接形式以破坏 Gauss 方程时则不存在局部实现。
