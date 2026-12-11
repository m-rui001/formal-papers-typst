== 布朗随机积分、随机微分方程与鞅表示

先记两条轨道层面的工具。设 $f : bb(R)_(>= 0) -> bb(R)$ 左连续、右极限存在，$f(0) = 0$，且在每个紧区间上全变差有界。记 $V_f(t)$ 为 $[0, t]$ 上的全变差，则 $f$ 有 Jordan 分解，其正部为 $f^+(t) = frac(1, 2)(V_f(t) + f(t))$；从 $f^+$ 中扣除右跳的正部，余下部分是连续单调函数，给出连续的 Stieltjes 测度，负部同理。若 $f$ 由两个连续单调且振荡支集互不相交的调节元 $ell^+, ell^-$ 生成，则其全变差、正变差与连续正变差可以精确写出，初值之差是 $t = 0$ 处唯一的跳。

另一条是多项式逼近：$d$ 元 Landau 核卷积
$ L_(n, R) G (x) = integral G(y) product_(k = 1)^d c_n R^(-1) lr((1 - lr((frac(x_k - y_k, R)))^2))^n dif y $
在 $G$ 连续且紧支时是 $d$ 元多项式，可在积分号下求偏导，取适当尺度后在盒上一致收敛于 $G$。

以下设 $(Omega, cal(F), bb(P))$ 为概率空间，$(cal(F)_t)_(t >= 0)$ 为滤子，$W$ 为其上的连续布朗运动。

#definition[布朗 Itô 过程][设 $X_0 in L^2(bb(P))$ 且 $cal(F)_0$ 可测，$b$ 可积、$sigma$ 布朗可积且均可预测。若连续适应过程 $X$ 满足
$ X_t = X_0 + integral_0^t b_s dif s + integral_0^t sigma_s dif W_s $
对几乎所有轨道成立，则称 $X$ 为 $L^2$ 布朗 Itô 过程。由有限族独立布朗运动驱动的情形逐坐标定义，其积分为 $M_H(t) = sum_(i in iota) integral_0^t H_s^i dif B_s^i$。]

积分满足 Itô 等距 $bb(E)[I_H(t)^2] = bb(E)[integral_0^t H_s^2 dif s]$ 及其增量形式与条件形式；不同坐标的积分彼此正交，$M_H^2 - chevron.l M_H chevron.r$ 是鞅。Burkholder–Davis–Gundy 不等式在 $p = 1$ 时给出
$ bb(E)[op("sup")_(0 <= s <= T) abs(M_H(s))] <= 9 bb(E)[sqrt(chevron.l M_H chevron.r_T)] $；
对偶数阶矩，若 $abs(H_s) <= B_s$ 且 $B^2$ 在 $(0, t]$ 上可积，则 $norm(I_H(t))_(L^(2 k)) <= sqrt(k(2 k - 1)) norm(B)_(L^2((0, t])))$，取 $k = ceil(p / 2)$ 即得一般的 $L^p$ 矩界。局部可积情形同理。

#theorem[多维 Itô 公式][设 $X$ 为取值于 $bb(R)^d$ 的多维局部 Itô 过程，漂移为 $b_t$、扩散矩阵为 $sigma_t$，$U subset.eq bb(R)^d$ 为开集，且 $X$ 几乎必然始终取值于 $U$。则对 $U$ 上的 $C^2$ 函数 $F$，
$ dif F(X_t) = sum_i (partial_i F)(X_t) b_t^i dif t + frac(1, 2) sum_(i, j) (partial_i partial_j F)(X_t) sum_k sigma_t^(i k) sigma_t^(j k) dif t + sum_(i, k) (partial_i F)(X_t) sigma_t^(i k) dif W_t^k. $]

整体、停时与矩阵生成元形式都是它的变体；平面布朗运动的平方范数是带常数漂移 $2$ 的 Itô 过程。取 $F$ 为有界 $C^2$ 函数并对有界停时取期望，得到 Dynkin 公式
$ bb(E)[f(B_tau)] = bb(E)[f(B_0)] + bb(E)[integral_0^tau (L f)(B_s) dif s] $，
其中生成元为 $(L f)(x) = frac(1, 2) sum_(i, j) K_(i j) (partial_i partial_j f)(x)$，$K$ 为协方差矩阵。对两个 Itô 过程取乘积的期望则给出分部积分公式
$ bb(E)[X_t Y_t] = bb(E)[X_0 Y_0] + integral_0^t bb(E)[X_s b_s^Y + b_s^X Y_s + sigma_s^X sigma_s^Y] dif s $，
带确定性 $C^1$ 权重的版本与 Grönwall 型稳定性估计随之而来。

#theorem[全局 Lipschitz 随机微分方程的适定性][设漂移与扩散系数关于状态变量全局 Lipschitz 且一致有界，初值 $X_0 in L^2(bb(P))$ 且 $cal(F)_0$ 可测。则方程 $dif X_t = b(X_t) dif t + sigma(X_t) dif W_t$ 存在强解，且任意两个解在每个有限时段上不可区分。]
#proof[系数的 Carathéodory 可测性保证沿解的复合仍可预测，Picard 迭代在 $L^2$ 中压缩；两个解之差的二阶矩由 Itô 等距与 Lipschitz 条件控制，再由 Grönwall 不等式得到路径唯一性。]

带时滞的方程先把历史路径延拓到负时间：给定 $[-tau, 0]$ 上的连续历史 $xi$，把时间截断到该区间即可把轨道延拓到实轴，且连续性保持。沿可测的非负时滞函数回移所得的过程是强可预测的，其与连续函数的复合仍是局部布朗可积的，由此得到时滞方程的适定性。

#theorem[Girsanov 定理][设 $H$ 为局部布朗可积的可预测过程，$T > 0$，且随机指数 $Z_t = exp(integral_0^(min(t, T)) H_s dif W_s - frac(1, 2) integral_0^(min(t, T)) H_s^2 dif s)$ 是鞅。令 $dif bb(Q) = Z_T dif bb(P)$，则 $W^H_t = W_t - integral_0^(min(t, T)) H_s dif s$ 在 $bb(Q)$ 下是连续布朗运动。]
#proof[由指数鞅的均值恒等式知 $bb(Q)$ 是概率测度，再对 $W^H$ 的指数矩展开并用 Itô 公式验证其增量独立且方差等于时间长度；有界漂移与 Novikov 条件分别保证 $Z$ 是鞅。]

用与滤子独立的 $sigma$-代数扩大滤子后定理仍成立，且 $bb(Q)$ 与 $bb(P)$ 在 $cal(F)_0$ 上一致；独立性不可省去。指数上鞅不等式 $bb(E)[exp(lambda M_T - frac(lambda^2, 2) chevron.l M chevron.r_T)] <= 1$与复值指数鞅恒等式是同一主题的另一方面，由此可得连续时间局部鞅的中心极限定理。在连续路径 Wiener 空间上，带可预测 Cameron–Martin 漂移的平移测度与 Wiener 测度绝对连续，漂移范数几乎必然有界时互相绝对连续。

#theorem[布朗鞅表示定理][设 $cal(F)_T$ 含于 $W$ 的自然滤子的零扩充，$xi in L^2(bb(P))$ 且 $cal(F)_T$ 可测。则存在布朗可积过程 $Z$，在 $T$ 之后恒为零，使 $xi = bb(E)[xi] + integral_0^T Z_s dif W_s$ 几乎必然成立，且 $Z$ 在乘积测度意义下唯一。对有限族独立布朗运动以及取值于 $bb(R)^n$ 的鞅，有相应的向量值版本。]
#proof[先对终端变量作 $L^2$ 逼近得到表示，再由 Itô 等距推出唯一性与二阶矩恒等式。]

Hilbert 空间值的 Itô 积分由连续的 $L^2$ 鞅实现，它与任一向量的内积几乎必然等于标量 Itô 积分，多维表示定理由逐坐标的标量结果得到。滤子的条件不可省去：布朗滤子中添入独立的公平硬币投掷后，该变量无法表示为常数与 Itô 积分之和。

#theorem[耦合单调 FBSDE 的全局适定性][设正向方程的系数与反向方程的生成元关于状态变量 Lipschitz，并满足系数为 $beta_1$、强单调常数为 $beta_2 > 0$ 的单调条件。则任意有限时段 $[0, T]$ 上耦合的正倒向随机微分方程存在 $L^2$ 强解，且解在不可区分的意义下唯一。]
#proof[在 $alpha = 0$ 时方程化为仿射单调情形，其解已知。取 $delta <= frac(min(1, beta_2), 2(beta_1 + 1))$ 逐步延拓：迭代序列在能量范数下以 $frac(1, 4)$ 的速率一致压缩，残差在 $L^2$ 中趋于零；能量估计给出唯一性。]

强单调常数不能取零：$beta_2 = 0$ 时唯一性失效。
