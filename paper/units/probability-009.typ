== 指数泛函、移动边界与 Azéma–Yor 停时

设 $B = (B_t)_(t >= 0)$ 是概率空间 $(Omega, cal(F), bb(P))$ 上的标准布朗运动，$mu in bb(R)$ 为漂移参数。Yor 的指数泛函是如下路径泛函。

#definition[指数泛函][
令
$ A_t^((mu)) = integral_0^t e^(2 (B_s + mu s)) dif s, quad t >= 0. $
若样本路径连续，则 $t |-> A_t^((mu))$ 连续、严格递增，在 $t > 0$ 时严格为正，并且一阶连续可微，其导数为 $e^(2 (B_t + mu t))$。路径意义下有双侧极值界
$ t e^(2 op("min")_(0 <= s <= t) (B_s + mu s)) <= A_t^((mu)) <= t e^(2 op("max")_(0 <= s <= t) (B_s + mu s)). $
对任意 $c != 0$，过程 $u |-> c B_(u / c^2)$ 仍是布朗运动，并且
$ integral_0^t e^(2 (c B_s + nu s)) dif s = c^(-2) tilde(A)_(c^2 t), $
其中 $tilde(A)$ 是漂移为 $nu / c^2$、由 $u |-> c B_(u / c^2)$ 生成的指数泛函。
]

指数泛函的矩可以显式求出，并且对一切实指数都有限。

#theorem[指数泛函的矩][
对每个 $mu in bb(R)$ 与 $t >= 0$，$A_t^((mu))$ 可积，且
$ bb(E)[A_t^((mu))] = cases((e^((2 mu + 2) t) - 1) / (2 mu + 2) & "若" mu != -1, t & "若" mu = -1). $
零漂移时
$ bb(E)[(A_t^((0)))^2] = (e^(8 t) - 4 e^(2 t) + 3) / 24, quad op("Var")(A_t^((0))) = (e^(8 t) - 6 e^(4 t) + 8 e^(2 t) - 3) / 24. $
对每个 $t > 0$ 与每个实指数 $p$（包括 $p < 0$），$bb(E)[(A_t^((mu)))^p]$ 有限且严格为正；这些矩只依赖于 $(mu, p, t)$，与布朗运动所在的概率空间无关。特别地，正矩随时间指数增长，$sqrt(t) bb(E)[(A_t^((0)))^2] -> infinity$（$t -> infinity$）。

对 $m > 0$ 记 $M_m(t) = bb(E)[(A_t^((mu)))^(-m)]$。则 $M_m$ 在 $(0, infinity)$ 上连续、单调不增且任意阶连续可微，并满足微分递推
$ frac(dif M_m, dif t)(t) = -m M_(m+1)(t) + 2 m (m - mu) M_m(t), quad M_m(t) <= t^(-m) e^((2 m abs(mu) + 2 m^2) t). $
]
#proof[一阶矩由布朗运动的指数矩逐点积分得到，其余各阶矩的公式与有限性由同一方法结合路径极值界得到。]

下面转向一维布朗运动相对于连续移动边界的首达问题。

#definition[移动边界的首达时与杀死转移密度][
设 $F : bb(R) -> bb(R)$ 连续，$x_0 < F(0)$。一维布朗运动的热核为 $G(t,x) = (2 pi t)^(-1/2) e^(-x^2 / (2t))$（$t > 0$），它满足 $partial_t G = frac(1,2) partial_(x x) G$。定义首达时
$ tau_F = op("inf") lr(\{ t >= 0 : x_0 + B_t >= F(t) \}). $
它是停时且严格为正；在 $tau_F < infinity$ 上有 $x_0 + B_(tau_F) = F(tau_F)$，且对 $s <= tau_F$ 有 $x_0 + B_s <= F(s)$。以 $nu_F$ 记 $tau_F$ 在有限首达事件上的分布，杀死转移密度定义为
$ p(t,x) = G(t, x - x_0) - integral_0^t G(t - s, x - F(s)) dif nu_F(s). $
]

#theorem[杀死密度的热方程与唯一性][
对一切 $t > 0$ 与 $x in bb(R)$ 有 $0 <= p(t,x) <= G(t, x - x_0)$，且 $x_0 + B_t$ 在生存事件 $lr(\{ t < tau_F \})$ 上的分布以 $p(t, dot)$ 为密度，因此
$ bb(P)(t < tau_F) = integral_(-infinity)^(F(t)) p(t,x) dif x. $
当 $x > F(t)$ 时，外侧 Fortet 恒等式给出 $p(t,x) = 0$。在区域 $lr(\{ 0 < t, x < F(t) \})$ 上，$p$ 联合连续、关于 $x$ 二阶连续可微，并满足
$ partial_t p = frac(1,2) partial_(x x) p. $
当 $t -> 0$ 时，$abs(p(t,x) - G(t, x - x_0)) <= C t$ 关于 $x$ 一致成立；若 $F$ 在 $[0,T]$ 上 Lipschitz，则 $p(t,x) <= C (F(t) - x)$，故 $p$ 的零延拓直到移动边界联合连续。移动区域上的抛物极大值原理与比较原理给出初边值问题的唯一性，从而满足上述条件且沿边界消失的古典解恰为 $p$。此外，首达时在 $(0,T]$ 上的分布具有 Lebesgue 密度 $-frac(1,2) partial_x p(tau, F(tau))$，即
$ bb(P)(tau_F <= t) = -frac(1,2) integral_0^t partial_x p(tau, F(tau)) dif tau. $
常值边界 $F equiv 1$、$x_0 = 0$ 时，$p(t,x) = G(t,x) - G(t, 2 - x)$。
]
#proof[密度表示与非负性来自沿首达时的强 Markov 分解；热方程与边界行为由热核的导数估计和积分号下求导得到，唯一性则由移动区域上的极大值原理给出。]

Azéma–Yor 停时是用过程自身的运行最大值定义的停时，其终端分布可以精确求出。

#theorem[Azéma–Yor 停时的终端分布][
设 $x_0 > 0$，$alpha > 1$，$M_t = op("max")_(0 <= s <= t) (x_0 + B_s)$，并令
$ tau_alpha = op("inf") lr(\{ t >= 0 : M_t / alpha <= x_0 + B_t \}). $
则 $tau_alpha$ 是停时且几乎必然有限；在 $tau_alpha < infinity$ 上有 $M_(tau_alpha) = alpha (x_0 + B_(tau_alpha))$，且 $x_0 + B_(tau_alpha) >= x_0 / alpha$。若 $0 < x_0 < m$，以 $tau_m$ 记 $x_0 + B$ 首达水平 $m$ 的时刻，则
$ bb(P)(tau_m <= tau_alpha) = (x_0 / m)^(alpha / (alpha - 1)). $
特别地，$x_0 + B_(tau_alpha)$ 服从参数为 $x_0 / alpha$ 与 $alpha / (alpha - 1)$ 的 Pareto 分布，$M_(tau_alpha)$ 服从参数为 $x_0$ 与 $alpha / (alpha - 1)$ 的 Pareto 分布。
]
#proof[取 $r = alpha / (alpha - 1)$，函数 $H_r(x,y) = (1 - r) y^r + r y^(r - 1) x$ 满足 $H_r(x,x) = x^r$ 与 $H_r(x, alpha x) = 0$；将 $H_r$ 作用于停止过程 $(x_0 + B_(t and tau_alpha), M_(t and tau_alpha))$ 并取期望，即得所述分布。]

最后考虑标准单位时长布朗游程。布朗运动首达正水平 $z$ 的时刻具有 Lévy 密度 $z (2 pi t^3)^(-1/2) e^(-z^2 / (2t))$；三维 Bessel 过程的转移密度可由三维布朗运动在原点处的杀死密度得到，它在二进网格上作 Markov 望远镜式展开并由单调收敛取极限，同时给出受限布朗桥三元组的 Radon–Nikodym 导数。

#theorem[布朗游程的骨架分布][
记标准单位时长布朗游程为 $cal(E)$。对 $0 < u_1 < ... < u_k < 1$，游程在 $u_1, ..., u_k$ 处的取值与相邻区间上最小值的联合分布具有显式 Lebesgue 密度，它由多区间生存概率的精确公式给出。游程的样本路径几乎必然在每个紧内区间上严格为正。进一步，由均匀时刻把区间分成 $k$ 段所得的各段最小值所确定的笛卡尔二叉树，在具有 $k - 1$ 个内部节点的二叉树上均匀分布。
]
