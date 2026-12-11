== Frostman 测度、管状几何、Furstenberg 集与超可微函数类

设 $X$ 为扩张伪度量可测空间，$mu$ 为 $X$ 上的测度。

#definition[Frostman 测度][设 $s in bb(R)$，$C, r_0 in [0, infinity]$。若 $r_0 > 0$，$C < infinity$，且对任意 $x in X$ 与 $r <= r_0$ 都有
$ mu(overline(B)(x, r)) <= C r^s $，
则称 $mu$ 为 $(s, C, r_0)$-Frostman 测度。]

零测度是 Frostman 测度；把常数 $C$ 放大、把截断半径 $r_0$ 缩小、把测度限制到子集或乘以有限正常数，都保持这一性质。若集合 $A$ 的直径不超过 $r_0$，则 $mu(A) <= C ("diam" A)^s$；在每个尺度 $delta <= r_0$ 上，$mu(F)$ 被 $F$ 的 $delta$-外部覆盖数乘以 $C delta^s$ 所控制。

#theorem[质量分布原理][设 $X$ 为 Borel 扩张度量空间，$mu$ 为 $(s, C, r_0)$-Frostman 测度且 $C != 0$。则对任意 $F subset X$ 有
$ mu(F) <= C cal(H)^s (F) $。
若 $X$ 的拓扑第二可数，则该结论对任意 $(s, C, r_0)$-Frostman 测度成立，无需 $C != 0$。]

#proof[对 $F$ 的任意 $delta$-覆盖应用闭球上的质量界与测度的可数次可加性，再令 $delta -> 0$。]

特别地，若 $mu(F) > 0$，则 $cal(H)^s(F) > 0$，从而 $s <= "dim"_H F$；若还有 $0 < mu(F) < infinity$ 且 $F$ 的 Riesz $s$-能量有限，则同样得到 $cal(H)^s(F) > 0$。限制于 $[0, 1]$ 的 Lebesgue 测度是 $(1, 2, 1)$-Frostman 测度，而单点质量测度对任何常数 $C, r_0$ 都不是 $(1, C, r_0)$-Frostman 测度。

下面转向实内积空间 $E$。对方向 $v$ 与点 $x$，记正交拒绝为 $x - lr(chevron.l x, v chevron.r) v$；过 $p$、方向为 $v$ 的仿射直线是 $p + bb(R) v$，其闭 $delta$-管是这条直线的闭 $delta$-邻域。对单位向量 $v_1, v_2$，射影正弦
$ sigma(v_1, v_2) = sqrt(max(0, 1 - lr(chevron.l v_1, v_2 chevron.r)^2)) $
是单位球面上的伪度量，并与弦距离双侧可比：
$ sigma(v_1, v_2) <= min(norm(v_1 - v_2), norm(v_1 + v_2)) <= sqrt(2) sigma(v_1, v_2) $。
当 $v$ 为单位向量时，$x$ 属于闭 $delta$-管当且仅当 $norm(x - p - lr(chevron.l x - p, v chevron.r) v) <= delta$。横截投影不等式表明
$ sigma(v_1, v_2)^2 norm(w)^2 <= 2 (norm(P_(v_1) w)^2 + norm(P_(v_2) w)^2) $，
其中 $P_v$ 为沿 $v$ 的正交拒绝；由此得到两个闭 $delta$-管交集的尖锐横截界，其交集的直径由 $delta / sigma(v_1, v_2)$ 控制，而同一条管内两点的弦方向与管方向的夹角由 $delta$ 与弦长之比控制。设 $E$ 有限维，维数为 $n$。余维一的球冠装填界断言：球冠 $S(0, 1) inter overline(B)(u, r)$（$0 <= r <= 1 / 2$）中任意 $delta$-分离的有限集，其基数被 $(r / delta)^(n - 1)$ 的常数倍控制；射影形式对 $lr(\{ v in S(0, 1) | sigma(u, v) <= sigma_0 \})$ 给出同样的界。

#definition[Furstenberg 集与 bush 集][设 $s, t in [0, infinity]$。若存在非空方向集 $Omega subset S(0, 1)$，使 $"dim"_H Omega >= t$，且对每个 $v in Omega$ 存在 $p in E$ 使
$ "dim"_H (F inter (p + bb(R) v)) >= s $，
则称 $F subset E$ 为 $(s, t)$-Furstenberg 集。若对所有方向可取同一个 $p = z$，则称 $F$ 为以 $z$ 为中心的 bush $(s, t)$-Furstenberg 集。]

#theorem[bush 维数下界][设 $F subset E$ 为以 $z$ 为中心的 bush $(s, t)$-Furstenberg 集，且 $s > 0$。则
$ max(s, t) <= "dim"_H F $。]

#proof[直线段的维数为 $1$，故 $s <= "dim"_H F$。对方向集，先用管状邻域与球冠装填界控制各方向上的质量，再由质量分布原理得到 $t <= "dim"_H F$。]

这两类集合对参数 $s, t$ 反向单调、对集合包含单调，并在平移、非零伸缩与线性等距同构下不变。仿射直线的 Hausdorff 维数为 $1$；单条直线是 $(1, 0)$-Furstenberg 集，但当 $s > 0$ 且 $t > 0$ 时不是 $(s, t)$-Furstenberg 集。非平凡的有限维空间中球面的维数为 $n - 1$，单点 $lr(\{ z \})$ 是以 $z$ 为中心的 bush $(0, n - 1)$ 集，说明上述下界在 $s = 0$ 处仍然尖锐；闭单位球是 $(1, n - 1)$-Furstenberg 集。平面中的闭单位圆盘是 bush $(1, 1)$ 集。

#definition[权序列与相伴函数][权序列是满足 $M_0 = 1$、单调且对数凸的序列 $M : bb(N) -> bb(R)$，即对 $k >= 1$ 有 $M_k^2 <= M_(k - 1) M_(k + 1)$。记 $mu_k = M_k / M_(k - 1)$，并定义
$ h_M(t) = inf_(k >= 0) t^k M_k, quad omega_M(T) = sup_(k >= 0) "log" (T^k / M_k), quad Lambda_M(T) = "log" omega_M(T) $，
以及计数函数 $N_M(T)$，即集合 $lr(\{ k >= 1 | mu_k <= T \})$ 的基数。]

常用的附加条件有：微分稳定性 $M_(k + 1) <= D^(k + 1) M_k$；准解析条件 $sum_k M_k / ((k + 1) M_(k + 1)) = infinity$；真性 $M_k^(1 / k) -> infinity$；以及适度增长与两个权序列的指数等价。对不必归一化的正对数凸真权序列，Mandelbrojt–Komatsu 表示给出
$ omega_M(t) = integral_0^t N_M(u) / u dif u $，
反之 $M_j$ 可由 $M_0$ 与 $t^j / exp(omega_M(t))$ 的上确界恢复。尺度增长条件 $(G_beta)$ 是指存在 $R > 1$ 与 $c > 0$，使 $Lambda_M(T) - Lambda_M(T / R) >= c T^beta$ 对充分大的 $T$ 成立。对数权 $M_k = ("log" (k + e))^(a k)$ 在 $a > 0$ 时是满足适度增长与微分稳定性的真权序列，在 $0 <= a <= 1$ 时准解析，并满足 $(G_(1 / a))$；特别地，$0 < a <= 1$ 时满足一切 $beta < 1$ 的 $(G_beta)$。

给定开集 $U subset bb(R)^d$，Denjoy–Carleman 类 $C^M(U)$ 由在每个紧子集上一致成立的估计
$ abs(partial^alpha f(x)) <= A B^(abs(alpha)) abs(alpha)! M_(abs(alpha)) $
定义；Roumieu 类 $E_M(U)$ 去掉阶乘因子，Beurling 类 $E_((M))(U)$ 则要求相应估计对每个 $h > 0$ 成立。实解析函数属于任意 $C^M(U)$，而乘以阶乘的权 $k! M_k$ 总是真权序列，它给出无阶乘界与 $C^M$ 界之间的转换。

#theorem[求导封闭性][设 $U subset bb(R)^d$ 为非空开集，$d >= 1$。对数凸权序列 $M$ 的 Roumieu 类 $E_M(U)$ 对所有坐标偏导封闭，当且仅当 $M$ 满足微分稳定性条件；对真权序列，Beurling 类有同样的刻画。对由对数凸序列组成的权矩阵 $cal(M) = (M^(ell))_(ell > 0)$，封闭性等价于：每个 $ell_1 > 0$ 都存在 $ell_2 > 0$ 与 $D >= 1$，使 $M^(ell_1)_(k + 1) <= D^(k + 1) M^(ell_2)_k$。]

#proof[充分性由多重指标 Leibniz 法则与权不等式对阶数的归纳得到；必要性由指数函数在一点的导数估计反推权序列的商增长条件。]

Carleman 准解析性在一维上所需的调和分析工具如下。二次映射 $q(t) = t(1 - t)$ 把 $[0, 1]$ 映到 $[0, 1 / 4]$，并把在 $0$ 处无穷阶消失的函数变为在两个端点处都无穷阶消失且仍满足 $C^M$ 界的函数。Fourier–Laplace 变换
$ H(z) = integral_0^1 h(t) e^(- i z t) dif t $
对连续的 $h$ 是整函数；若 $h$ 在两端点为零且不恒为零，则存在 $n in bb(Z)$ 使 $H(2 pi n) != 0$。若 $h$ 在两端无穷阶消失且 $abs(h^((k))) <= A B^k k! M_k$，则对下半平面中非零的 $z$ 有 $abs(H(z)) <= A exp(- omega_N(norm(z)) + C norm(z))$，其中 $N_k = k! M_k$。
