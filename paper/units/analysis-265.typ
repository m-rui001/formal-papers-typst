== 常微分方程：存在唯一性、周期解与稳定性

本节讨论非自治与参数化常微分方程的存在唯一性、周期解的构造以及平衡点的稳定性。设 $E$ 为实赋范空间，向量场 $g : bb(R) times E -> E$ 的解指连续曲线 $z$ 满足 $z'(t) = g(t, z(t))$。

#definition[单侧 Lipschitz 条件][设 $E$ 为实内积空间，$s subset E$，$L in bb(R)$。映射 $g : E -> E$ 称为在 $s$ 上以常数 $L$ 单侧 Lipschitz，如果对任意 $x, y in s$ 都有
$ lr(chevron.l g(x) - g(y), x - y chevron.r) <= L norm(x - y)^2. $
$L = 0$ 时称为耗散。该条件只控制内积而不控制范数，因而比双侧 Lipschitz 条件弱得多。]

#theorem[线性增长下的整体存在唯一性][设 $E$ 为完备的实内积空间，$g$ 在 $[a, b] times E$ 上联合连续，满足线性增长条件 $norm(g(t, x)) <= K (1 + norm(x))$，并且对每个紧集 $U subset E$ 存在常数 $H$，使 $g(t, thin dot)$ 在 $U$ 上对 $t in [a, b]$ 一致地单侧 Lipschitz。则对每个 $xi in E$，初值问题 $z'(t) = g(t, z(t))$、$z(a) = xi$ 在 $[a, b]$ 上存在唯一解，并且解连续依赖于初值。]

#proof[线性增长给出先验估计 $norm(z(t)) <= (norm(xi) + K (b - a)) e^(K (b - a))$，它把 Cauchy–Peano 局部解逐步延拓到整个区间；唯一性由单侧 Lipschitz 条件下的能量估计给出，无需双侧 Lipschitz 假设。]

场 $g(x) = - norm(x)^2 x$ 在任意实内积空间上耗散，但只要 $E$ 非平凡便对任何常数都不全局 Lipschitz；反之，$x' = 3 |x|^(2/3)$ 满足线性增长却不满足任何单侧 Lipschitz 条件，其初值问题不唯一。这说明两个假设各自都不可去。

#theorem[参数线性系统的基本矩阵][设 $M(t, mu)$ 是 $n times n$ 复矩阵族，关于时间与有限维实参数 $mu$ 联合实解析。则初值问题 $partial_t Phi(t, mu) = M(t, mu) Phi(t, mu)$、$Phi(t_0, mu) = 1$ 在任意凸时间区间上存在唯一解，且 $Phi$ 可逆并关于 $(t, mu)$ 联合实解析；初值问题 $partial_t v(t, mu) = M(t, mu) v(t, mu)$ 的解亦然。若生成元与初值都以 $a$ 为参数周期，则解与基本矩阵都以 $a$ 为周期。]

#proof[对每个参数逐点构造解，再由解析向量场的参数依赖性得到联合解析性；周期性直接由唯一性得到。]

两个生成元 $p$、$q$ 的传播子之差满足精确的 Duhamel 扰动恒等式，传播子关于参数的导数由同一积分核给出，因而传播子与左 Dyson 级数对参数均为 $C^1$。矩阵求逆映射在可逆矩阵 $A$ 处的导数为 $H mapsto - A^(-1) H A^(-1)$，并在一般线性群上任意阶光滑。

#theorem[有限时间周期平均][设 $E$ 为实赋范空间，$f(t, tau, x)$ 关于 $tau$ 以 $T > 0$ 为周期，在开集 $Omega subset E$ 上对 $x$ 一致 $L$-Lipschitz，并记周期平均场为 $overline(f)(t, x) = (1/T) integral_0^T f(t, tau, x) dif tau$。则对任意 $epsilon > 0$，振荡方程 $x'(s) = f(s, s/epsilon, x(s))$ 的解与平均方程 $y'(s) = overline(f)(s, y(s))$ 的解在任意紧时间区间上相差 $O(epsilon)$，常数只依赖于 $f$ 的界与区间长度。]

#proof[两条解之差满足 Grönwall 型积分不等式，其中零平均振荡积分关于相位周期且范数不超过 $M T / 2$，故误差为 $O(epsilon)$。]

例如 $x' = -x + cos(t/epsilon)$ 的解与平均解 $e^(-t)$ 在紧区间上一致相差 $C epsilon$；而 $x' = 1 + cos(t/epsilon)$ 的平均非零，其解不趋于零流，说明零平均条件不可省。对周期阻尼线性方程 $y' + 2 a sin^2(omega t) y = e^(eta t) q(t)$，非共振条件 $a + eta != 0$ 给出 Floquet 型分解，共振时分解不成立。周期受迫的 Bernoulli–logistic 方程 $v' = v (a - b v)$ 则有唯一的正周期解，并吸引所有正解。

#theorem[闭球上的周期轨道][设 $E$ 为有限维实内积空间，$f(t, x)$ 关于 $t$ 以 $omega > 0$ 为周期、联合连续并在 $x$ 上一致 $L$-Lipschitz。则周期为 $omega$ 的 Poincaré 返回映射是 $E$ 上 $e^(L omega)$-Lipschitz 的连续映射；若它把某个闭球映入自身，则该闭球内存在 $omega$-周期解。特别地，闭球边界上的向量场指向内部时这一条件成立。]

#proof[返回映射由唯一解定义，其 Lipschitz 界由 Grönwall 不等式给出；闭球是紧凸集，Brouwer 不动点定理给出不动点，再由周期粘合定理把一个周期上的解延拓为整体周期解。]

#theorem[平面间接 Lyapunov 定理][设 $f : bb(R)^2 -> bb(R)^2$ 在平衡点 $x_0$ 处可微，导数为矩阵 $M$。若 $op("tr") M < 0$ 且 $op("det") M > 0$，则 $x_0$ 局部渐近稳定；若 $f$ 在 $x_0$ 附近局部 Lipschitz 且 $op("det") M < 0$，则 $x_0$ 不稳定。前一情形按 $op("tr") M^2$ 与 $4 op("det") M$ 的大小关系分为稳定焦点、稳定结点与退化结点。]

#proof[令 $Q = (op("det") M) 1 + (M - (op("tr") M) 1)^T (M - (op("tr") M) 1)$，则 $Q M + M^T Q = 2 op("tr") M op("det") M 1$，由此得到线性化系统的二次 Lyapunov 函数与显式衰减率，再由局部线性化比较推出非线性结论；负行列式情形由线性化的鞍点结构给出。]

稳定性的定义可限制在任意开区域上，并在连续线性等价下保持；稳定吸引域在 $C^1$ 场下是开集且正不变。平面系统若有一条 $C^1$ 周期轨道围成 Jordan 曲线，其内部正不变，外部轨道不能进入，极限环所围的吸引域由 Lyapunov 函数精确刻画。轨道尾闭包紧时，$omega$-极限集非空、连通并吸引整条轨道，而仅有界性时该结论不成立。

其余方向各有相应结论：二至四阶 Painlevé 方程的 $C^2$ 解在非奇异处自动光滑；线性 Pfaffian 系统的可积性等价于零曲率条件，在单连通区域上给出整体实解析解与矩形和乐交换律；正算子 Riccati 方程有整体正自伴解，反单调正算子族强收敛；Petrovitsch 平方根比较、Osgood 模与平衡点不可达性、分片 $C^1$ 粘合与两区 Melnikov 分岔、可观测性与 Luenberger 观测器、Novikov–Yakovenko 超平面交点界等，则给出各自的判据与尖锐反例。
