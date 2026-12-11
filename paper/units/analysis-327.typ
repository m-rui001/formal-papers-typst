== 周期哈密顿–雅可比方程、平面位势与拟线性发展方程

设 $d >= 1$。称 $u : bb(R)^d -> bb(R)$ 格周期，如果它对 $bb(Z)^d$ 的平移不变。基本立方体 $Q = [0,1)^d$ 上的积分与 $d$ 维环面上的 Haar 积分相等，$L^p$ 半范数亦然。

#definition[周期半凹函数][
称格周期函数 $u$ 是常数为 $C$ 的半凹函数，如果对任意 $x, y in bb(R)^d$ 都有
$ u(x+y) + u(x-y) - 2u(x) <= C norm(y)^2 $。
]

这一条件与插值形式 $t u(x_1) + (1-t) u(x_2) - t(1-t) C norm(x_1 - x_2)^2 <= u(t x_1 + (1-t) x_2)$ 等价，二者只相差一个因子 $2$。

#theorem[半凹函数的自动正则性][
连续的周期半凹函数自动是全局 Lipschitz 的，Lipschitz 常数可取 $sqrt(d) max(C,0)/2$；它的每个坐标偏导数在 $Q$ 的内部具有有界变差，全变差不超过 $2 d max(C,0)$。
]

#proof[先沿坐标方向对二阶差分作归纳，得到差商的一致界，再由周期性与紧性过渡到任意两点；变差估计则由分布导数的界求和得到。]

光滑磨光保持周期性与半凹性，其梯度在 $L^1(Q)$ 中收敛；分部积分与前向差商的 $L^1$ 梯度逼近同样成立。

设 $H : bb(R)^d -> bb(R)$ 连续，记 $H^*$ 为其 Legendre–Fenchel 共轭。若 $H$ 凸且在无穷远处强制，则 $H^*$ 满足线性下界 $R norm(q) - M <= H^*(q)$，对凸的有限值 $H$ 还有 $H^(**) = H$。给定初值 $g$ 与 $t > 0$，Hopf–Lax 算子定义为
$ S_t g (x) = inf_(H^*(q) < infinity) lr(( g(x - t q) + t H^*(q) )) $。

#theorem[周期粘性解的 Hopf–Lax 表示][
设 $H$ 凸，$g$ 为 Lipschitz 的格周期函数。则 $S_t g$ 是方程 $partial_t u + H(nabla u) = 0$ 的粘性解，它保持格周期性、Lipschitz 常数与周期半凹性，并满足动态规划律 $S_(t+s) g = S_t (S_s g)$。任何以 $g$ 为初值的连续周期粘性解都与 $S_t g$ 重合。
]

#proof[由 $H^*$ 的强制性与线性下界可知定义中的下确界在与 $x, t$ 无关的闭球上达到，由此验证动态规划律。唯一性来自 Crandall–Lions 比较原理。]

周期抛物方程方面，守恒型输运伴随方程在每个时空薄板上有唯一的周期经典解，并有一致的 $L^infinity$ 界、$L^2(Q)$ 能量恒等式与梯度耗散估计，正向与反向问题互为时间反演。

在平面位势论中，对 $f in L^p(B_1)$（$1 < p < infinity$），单位圆盘的 Green 势 $z mapsto integral_(B_1) G_D(z,w) f(w) dif w$ 在闭单位圆盘上连续；在闭圆盘上连续、在去心圆盘上调和且在圆周上为零的函数恒为零。平面流函数 $phi$ 通过 $u = (partial_1 phi, -partial_0 phi)$ 给出无散速度场，其涡度为 $-Delta phi$。

#theorem[二维涡度输运][
设 $(u,p)$ 是开集 $Omega subset bb(R)^2$ 上不可压 Navier–Stokes 方程的经典解，记 $omega = op("curl")_2 u$。则在相应的光滑性假设下
$ (partial_t + u dot nabla) omega = nu Delta omega $。
]

#proof[平面中标量旋度与梯度场相消，压力项在取旋度后消失；涡度拉伸项因二维性恒为零，剩下的只是对流项与粘性项的交换。]

非定常 Taylor–Green 涡给出显式的整体经典解，其涡度在原点处非零。三维中则存在无散而旋度处处非零的向量场，它不能由平面流函数的提升表示。

多原子动理学在相空间 $bb(R)^d times bb(R)^l$ 上进行，$l$ 是内能自由度数。双温度麦克斯韦分布为 $M(v, eta) = n G_(u, Lambda/m)(v) G_(0, Theta/m)(eta)$，其中 $G_(u,sigma)$ 是均值为 $u$、方差为 $sigma$ 的高斯密度，其质量、一阶矩与两个二阶矩分别为 $n$、$n u$ 与 $d n Lambda$、$l n Theta$。速度方向的线性 Fokker–Planck 算子为
$ cal(L)_v f = sigma sum_(i=1)^d partial_(v_i) lr(( (v_i - u_i) f + sigma partial_(v_i) f )) $，
它保持质量，内能方向有相应的算子与矩恒等式。

#theorem[熵耗散不等式][
设 $f$ 是满足相应正则性条件的正密度，$sigma > 0$。则
$ integral cal(L)_v f log f = d integral f - sigma I_v(f) <= sigma^(-1) integral norm(v - u')^2 f - d integral f $，
其中 $I_v(f) = integral sum_i (partial_(v_i) f)^2 / f$ 是速度 Fisher 信息；内能方向有同样的不等式及其变体。单组分情形下总耗散非正，取等号当且仅当 $f$ 是麦克斯韦分布且两个温度相等。
]

#proof[对 $f log f$ 作分部积分并配方即得第一行；再由平移的 Cramér–Rao 不等式得到耗散界。等号要求得分函数处处为零，而得分函数消失的密度只能是麦克斯韦分布。]

多调和算子方面，设 $n >= 3$ 为奇数且 $2m > n$，则 $(-Delta)^m$ 的基本解为 $K_(m,n)(x) = c_(m,n) norm(x)^(2m-n)$，其中
$ c_(m,n)^(-1) = (-1)^(m-1) lr(( product_(j=0)^(m-2) (2m - n - 2j)(2m - 2 - 2j) )) n (n-2) abs(B_1) $。
对任意 $C^(2m)$ 紧支检验函数 $phi$ 有 $ integral (-1)^m Delta^m phi(x) K_(m,n)(x) dif x = phi(0) $，相应的卷积势对带权可积源连续，并在分布意义下满足多调和方程。分布意义下 $m$ 次多调和且具有次数 $d$ 的多项式增长的连续函数必为次数不超过 $d$ 的多项式，证明基于 Pizzetti 球面平均恒等式与逐阶降阶论证。

最后考虑拟线性发展方程。设 $X, Y$ 为实 Hilbert 空间，$iota : Y -> X$ 为连续线性单射，$S : Y -> X$ 为拓扑线性同构，$A_Y(u)$ 为无界算子 $A(u)$ 在 $Y$ 中的部分。方程为
$ frac(d, dif t)(iota u)(t) + A(u(t)) u(t) = iota(f(u(t))), quad u(0) = u_0 $。
假设 (A1) 要求 $A(u)$ 在有界球上生成增长率一致的强连续半群；(A2) 要求 $iota y$ 属于 $A(u)$ 的定义域，且 $A_Y(u)$ 在球上 Lipschitz 地依赖于 $u$；(A3) 要求以 $S$ 共轭后只多出一个有界交换子；(A4) 要求 $f$ 在两个范数下局部 Lipschitz。

#theorem[拟线性发展方程的局部与最大适定性][
在 (A1)–(A4) 下，对每个 $u_0 in Y$ 存在最大存在时间 $T_"max" in (0, infinity]$ 与唯一的经典解 $u : [0, T_"max") -> Y$；若 $T_"max" < infinity$，则 $norm(u(t)) -> infinity$；解关于初值连续依赖。若解在每个有限时间区间上有一致先验界，则解整体存在。
]

#proof[冻结系数半群给出分段常值近似，Steklov 平均与冻结半群步链在 $X$ 与 $Y$ 上收敛为非自治线性发展族，Duhamel 恒等式把它化为 Volterra 不动点方程，由此得到局部存在性与稳定性；解的拼接与唯一性给出最大流。]

条件 (A4) 不可省去：一维例子 $f(u) = 2 sqrt(abs(u))$ 满足其余假设，却同时有 $u = 0$ 与 $u = t^2$ 两个解。
