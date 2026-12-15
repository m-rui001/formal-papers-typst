== 非线性方程、数值微分与最优恢复

#definition[残量 Armijo 条件][
设 $E$ 为实赋范空间，$F:E -> E$。若 $omega>0$ 且
$ norm(F(x + omega d)) < (1 - alpha omega) norm(F(x)), $
则称步长 $omega$ 在 $x$ 沿方向 $d$ 满足残量 Armijo 条件。有限维情形中记 $norm(r)_2$ 为欧氏范数；相对、绝对与发散判据分别由 $norm(F(x))_2 < epsilon_r norm(F(x_0))_2$、$norm(F(x))_infinity < epsilon_a$ 与 $epsilon_d < norm(F(x))_2$ 给出。
]

#theorem[非精确 Newton 的 Armijo 下降][
设 $F$ 在 $x$ 处可微，导数为 $J$，且 $F(x) != 0$。若非精确 Newton 方向 $d$ 满足 $norm(J d + F(x)) <= eta norm(F(x))$ 且 $alpha + eta < 1$，则所有充分小的 $omega>0$ 均满足残量 Armijo 条件；对任意 $0<gamma<1$，某一步长 $gamma^m$ 被接受。对精确 Newton 方向 $J d = -F(x)$，条件简化为 $alpha<1$。若 $J$ 在半径 $norm(d)$ 的闭球上 $L$-Lipschitz，则
$ norm(F(x + omega d) - F(x) - omega J d) <= (L/2) norm(d)^2 omega^2, $
且当 $L norm(d)^2 omega < 2(1-alpha) norm(F(x))$ 时该步被接受；在简单根附近由此得到统一的单位步长接受域。根处不存在可接受步长，且 $alpha omega >= 1$ 时条件也不可能成立。
]

#proof[
将一阶展开写成 $F(x + omega d) = (1 - omega) F(x) + omega (J d + F(x)) + o(omega)$。由非精确条件，
$ norm(F(x + omega d)) <= (1 - omega + omega eta) norm(F(x)) + o(omega), $
而 $alpha + eta < 1$，故充分小的 $omega$ 使右端小于 $(1 - alpha omega) norm(F(x))$。取 $gamma^m -> 0$ 即得几何回溯的存在性。Lipschitz 情形用带积分余项的泰勒公式控制 $o(omega)$，直接得到二阶余项界与接受判据。
]

为同时取得一阶与高阶导数，使用向量对偶数。其元素为 $(a,w) in bb(R) times bb(R)^rho$，乘法为 $(a,w)(b,v)=(a b, a v + b w)$。对光滑映射 $f:bb(R)^sigma -> bb(R)^iota$、点 $x$ 与切矩阵 $D$，前向模式返回 $(f(x), J_f(x)D)$；该规则与复合相容。反向伴随 $(x,y) -> J_f(x)^T y$ 的前向-反向导数收缩加权 Hessian，令伴随切向量为零即得 Hessian–向量积。若 $f$ 在简单根 $r$ 附近 $C^4$，其局部逆 $g$ 在 $0$ 处满足
$ g'(0) = (f'(r))^(-1), quad g''(0) = -f''(r)/(f'(r))^3, $
三、四阶导数由同一链式法则给出。另一方面，令 $h=b-a$、$theta=(X-a)/h$，匹配两端函数值与一阶导数的三次 Hermite 多项式为
$ p(X) = (1+2 theta)(theta-1)^2 y_0 + theta(theta-1)^2 h y_0^{(1)} + theta^2(3-2 theta) y_1 + theta^2(theta-1) h y_1^{(1)}. $
若 $g$ 为 $C^4$ 函数，则 Hermite–Genocchi 余项为四阶差商乘 $(z-y_0)^2(z-y_1)^2$，从而
$ abs(g(z)-p(z)) <= (M_4/24) abs(z-y_0)^2 abs(z-y_1)^2, $
其中 $M_4$ 为四阶导数上界。

#theorem[迭代法的收敛与延拓][
设 $F(x)=A(x)x-b(x)$，$G(x)=A(x)^(-1)b(x)$。若 $G$ 在不变凸集上为 $K<1$ 的压缩，则 Picard 迭代及其松弛 $G_omega(x)=(1-omega)x+omega G(x)$（$0<omega<=1$）几何收敛到唯一解；先作若干步 Picard 再切换 Newton 的混合格式保持全局收敛，并在进入简单根的二次收敛域后按 Newton 界收敛。若 $F(x_s)=0$，$J$ 为 $L$-Lipschitz 且 $norm((J(x))^(-1)) <= M$，则当 $norm(x^0 - x_s) < 2/(M L)$ 时，Newton 迭代保持在该闭球中并满足
$ norm(x^(k+1) - x_s) <= (M L/2) norm(x^k - x_s)^2. $
Davidenko 恒等式 $D_x H(x,t) v + D_t H(x,t)=0$ 决定同伦零曲线的速度；当 $D_x H$ 可逆时它唯一确定延拓速度，局部解支在全局非奇异条件下拼接为唯一连续解支。仿射子空间上的非精确 Newton 与自适应强迫 $eta_k = op("min")(eta_0, nu norm(F(x^k)))$ 保持局部二次收敛与残量下降；GMRES 迭代保持在相应不变子空间中。一维中点平均迭代与标量 Newton 迭代在给定导数条件下全局单调收敛。
]

在最优恢复中，设 $V$ 为实 Hilbert 空间，$A subset.eq V$ 非空有界。令 $R_A(v)$ 为 $norm(u-v)$ 在 $u in A$ 上的上确界，$op("rad")(A)$ 为 $R_A(v)$ 在 $v in V$ 上的下确界，达到下确界者为 $A$ 的 Chebyshev 中心。又设观察映射 $cal(I):V -> Y$、目标映射 $cal(S):V -> Z$，其中 $Z$ 为度量空间，$W$ 为凸、平衡、吸收集。对观察值 $z$，记纤维为 $W$ 中满足 $cal(I)(u)=z$ 的元素，目标值集为其 $cal(S)$-像；信息半径是这些目标值集的 Chebyshev 半径在 $z in cal(I)(W)$ 上的上确界。恢复算子 $cal(R):Y -> Z$ 的最坏误差是 $d(cal(S)(u), cal(R)(cal(I)(u)))$ 在 $u in W$ 上的上确界，内禀误差则是其对所有 $cal(R)$ 的下确界。

#theorem[Chebyshev 中心与最优恢复对偶][
在实 Hilbert 空间中，每个非空有界集有唯一 Chebyshev 中心；若该集闭凸，则中心属于它。对任意观察与目标映射及容许集 $W$，内禀恢复误差等于信息半径，因此逐纤维选取 Chebyshev 中心给出最优恢复算子。目标为实值时，纤维中点算子无条件最优。若观察与目标均为线性且 $W$ 非空、凸、对称，则 Micchelli–Rivlin 恒等式成立：信息直径等于 $W$ 与观察核交集中目标范数上确界的两倍；目标为实线性泛函时，信息半径等于该核上的目标绝对值上确界。Chebyshev 中心恢复在任意有界模型类上达到最优最坏误差，且该误差介于零空间切片直径的一半与直径之间。连续函数空间上的 $L^2$ 熵球与 Lipschitz 类均为容许集，并由该框架给出有限正信息半径。
]

#proof[
唯一性来自 $R_A$ 的平行四边形不等式：
$ R_A((v+w)/2)^2 + norm(v-w)^2/4 <= (R_A(v)^2 + R_A(w)^2)/2, $
故两个极小点重合；闭凸成员性由将点投影到该闭凸集得到。任一恢复算子的误差按信息纤维分解为各目标值集 Chebyshev 离心率的上确界，逐纤维取下确界即得 Golomb–Weinberger 对偶。纤维中点给出实值情形的最优性。线性情形中，同一纤维内两点之差落在 $W$ 与观察核的交集中，目标值集的直径等于目标范数最大值之两倍；半径等于半直径即得 Micchelli–Rivlin 恒等式。
]

最后，两步超二次误差递推 $abs(e_(n+2)) <= C (abs(e_n) abs(e_(n+1)))^2$ 的临界阶是 $p^2=2p+2$ 的正根 $p=1+sqrt(3)$。当最大初始误差小于 $C^(-1/3)$ 时误差趋于零；若相邻乘积比趋于 $L>0$，则对数比趋于 $1+sqrt(3)$，相邻比趋于 $L^(1/sqrt(3))$。此小性条件不可去掉：常值序列 $e_n=1$ 满足 $C=1$ 的递推却不趋于零。
