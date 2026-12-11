== 非线性抛物方程的正则性：局部化、障碍与梯度估计

时空点 $z=(x,t)$ 之间的距离须与抛物缩放相容。

#definition[抛物距离与抛物 Hölder 类][设 $z_i=(x_i,t_i)$，定义抛物距离 $d_p(z_1,z_2)=norm(x_1-x_2)+sqrt(abs(t_1-t_2))$。设 $0<beta<1$。称 $u$ 在时空子集 $S$ 上属于抛物 $C^{2,beta}$ 类并以 $C_2$ 为界，如果在每点 $z in S$ 处 $u$ 关于空间变量二阶可微、关于时间可微，且 $u$、$nabla u$、$D^2u$、$partial_t u$ 的绝对值及其关于 $d_p$ 的 Hölder 商均不超过 $C_2$。]

这类函数在 $S$ 的每一点处是联合 $C^1$ 的；常值函数（当界小于其绝对值时）与时间的有理数示性函数不属于该类。

称 $Omega subset bb(R)^n$ 为光滑有界区域，如果它开、有界，并且每个边界点都有邻域，其上存在光滑函数 $phi$，使 $Omega$ 局部位于 $lr(\{phi>0\})$ 一侧而 $nabla phi$ 在边界上不为零；开球、有界开区间以及闭包不交的两个区域的并都是例子。由隐函数定理，边界上每点都有内单位法向，由 $phi$ 的负梯度单位化给出，且在 $C^1$ 图卡上唯一。

#theorem[光滑区域上的 Green 恒等式][设 $Omega subset bb(R)^n$ 为光滑有界区域，$n>=2$。存在 $overline(Omega)$ 的开邻域上的 $C^2$ 函数 $rho$，使得 $rho>0$ 于 $Omega$，$rho=0$ 且 $norm(nabla rho)=1$ 于 $partial Omega$；于是 $nu=nabla rho$ 是内单位法向，边界面积测度有限，且在每个以边界点为心的开球上取正测度。对光滑向量场成立高斯–格林散度定理，对 $u in C^2(bb(R)^n)$、$v in C^1(bb(R)^n)$ 成立
$ integral_Omega (Delta u) v dif x = - integral_Omega chevron.l nabla u, nabla v chevron.r dif x - integral_(partial Omega) v chevron.l nabla u, nu chevron.r dif sigma $,
且边界项在 $chevron.l nabla u,nu chevron.r=0$ 时消失；反过来，若对所有紧支光滑试验函数 $v$ 恒有 $integral_Omega (Delta u) v dif x = - integral_Omega chevron.l nabla u, nabla v chevron.r dif x$，则 $chevron.l nabla u,nu chevron.r=0$ 于边界。]

#proof[局部定义函数给出边界图卡，单位分解把法向场粘成整体的 $rho$；散度定理在图卡坐标下把内部积分化为边界积分，弱形式的恒等式则借助以边界点为心的小球上的正测度把边界项逐点读出。]

同一套图卡把 $Omega$ 变成常数为 $1$ 的 Lipschitz 区域，给出有界线性延拓、次临界 Sobolev 嵌入与到边界上的有界迹算子；迹为零恰好刻画 $W_0^(1,2)(Omega)$，并由此得到 $H^1$ 版的 Green 恒等式、分部积分与 $epsilon$-迹不等式
$ integral_(partial Omega) ("Tr" u)^2 dif sigma <= epsilon integral_Omega norm(nabla u)^2 dif x + C integral_Omega u^2 dif x $。
跨超平面的 $C^K$ 粘合与半空间上的 Seeley 反射则给出保持各阶导数界的整体延拓。

#theorem[抛物弱 Harnack 不等式][设 $u>=0$ 是凸时空区域 $Omega times [-1,0]$ 上方程 $partial_t u - sum_(i,j) a_(i j) D^2_(i j) u >= -f_0$ 的 $C^2$ 上解，其中 $lambda norm(xi)^2 <= sum_(i,j) a_(i j) xi_i xi_j <= Lambda norm(xi)^2$。存在只依赖 $n$、$lambda$、$Lambda$ 的常数 $epsilon>0$ 与 $mu in (0,1)$，使得当 $f_0<=epsilon$，且 $u>=1$ 在较早时刻球柱 $B(c,rho) times (-1,-1/2)$ 中一个测度至少为 $mu$ 的子集上成立时，$u$ 在较晚时刻的闭柱上有一致正下界；单位柱与平坦半球的情形由缩放与坐标限制得到。]

#proof[先证点到测度引理：抛物仿射缩放把体积乘以 $r^(n+2)$，用光滑截断的高斯型障碍把抛物 ABP 估计应用于截断后的上解，把一点处的正性换成正测度集上的正性。再作测度增长：二进抛物方块按层堆叠，一维堆叠引理表明把每个半开区间向左延长其长度的 $gamma$ 倍后并集的测度至多乘以一个只依赖 $gamma$ 的因子，再配合墨迹引理迭代。]

#theorem[半线性热方程的自举正则性][设 $0<alpha<1$，$F:bb(R) -> bb(R)$ 为 $C^1$ 且 $F'$ 局部 $alpha$-Hölder，$u$ 是 $partial_t u = Delta u + F(u)$ 在 $(0,T) times bb(R)^N$ 上的经典解。若 $abs(u)<=M$ 于 $[t_a/2,t_b] times bb(R)^N$，其中 $0<t_a<=t_b<T$，则存在只依赖 $N$、$alpha$、$M$ 及 $F$ 在 $[-M,M]$ 上的界的常数 $B$，使 $u$、$nabla u$、$D^2u$、$partial_t u$ 及其抛物 Hölder 商在 $[t_a,t_b] times bb(R)^N$ 上都不超过 $B$。特别地，每个正时刻的空间切片是 $C^3$ 的，且 $partial_t nabla u = nabla partial_t u$。]

#proof[把解在 $t_1>0$ 处切开并写成精确的 Duhamel 表示，初值取切片 $u(t_1)$，右端取 $F(u)$；对热核求导后在较早的切片上取上确界，反复用 Young 不等式与迭代引理吸收低阶项。]

光滑的 $C^2$ 反应项与符号次二次幂 $s |-> s abs(s)^alpha$ 满足上述条件；同一框架还给出有界连续初值的短时经典解的存在性与闭子柱上的唯一性。

#theorem[拟线性抛物方程的梯度 Hölder 估计][设 $a_(i j)(x,u,nabla u)$ 与 $b(x,u,nabla u)$ 光滑，$a_(i j)$ 一致抛物，$F$ 有界，$u$ 是单位柱 $B_1 times [-1,0]$ 上方程 $partial_t u = sum_(i,j) a_(i j)(x,u,nabla u) D^2_(i j) u + b(x,u,nabla u) + F(x,t)$ 的光滑解。若 $u$、$nabla u$ 与 $F$ 有先验界，则存在只依赖 $n$、一致抛物常数与这些界的 $gamma in (0,1)$，使 $nabla_x u$ 满足抛物 $C^(0,gamma)$ 估计。]

#proof[对梯度作指数变换 $v = 1 - exp(K_0 (norm(nabla u - c)^2 - M_c))$；按 $a_(i j)$ 的正定性配方，可取定只依赖一致抛物常数与系数界的 $K_0$ 使 $v$ 满足上解型不等式。弱 Harnack 不等式于是给出斜率的测度控制，再经内部缩放与一维插值换成逐点 Hölder 界；论证不需要小振幅假设或有限 $epsilon$-网。]

#corollary[高阶估计与边界情形][在上述假设下，若 $0<r_1$ 且 $4r_1<r_2$，则解在半径 $r_1$ 的柱上有一致抛物 $C^(2,beta)$ 估计；对微分后的线性抛物方程迭代，可得任意阶时空导数在内部柱上的一致界。若解在半空间平坦边界 $lr(\{y_n=0\})$ 上连续且为零，则 $nabla_x u$ 直到边界满足抛物 $C^(0,beta)$ 估计；对光滑有界区域，先用边界展平化到半空间，再把各阶界搬回原坐标。]

#proof[冻结系数后应用一般半径的线性抛物 Schauder 估计；边界情形先由边界 Harnack 斜率估计控制法向斜率，再与内部估计拼接。]

上述步骤依赖共同的局部化工具：球与半球上的 $1$-Lipschitz 径向收缩、局部抛物插值不等式、抛物磨光核，以及保持范数可加的时间粘合。
