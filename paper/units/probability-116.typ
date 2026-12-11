== 哈密顿蒙特卡洛、多层蒙特卡洛与耦合链无偏估计

设 $iota$ 为有限指标集，$M$ 为 $iota times iota$ 实矩阵，$U : ell^2(iota) -> bb(R)$ 为位势函数。二次型动能 $K_M(p) = frac(1, 2) lr(chevron.l p, M^(-1) p chevron.r)$ 与 $U$ 相加，得到相空间 $ell^2(iota) times ell^2(iota)$ 上的可分哈密顿量 $H_(M, U)(theta, p) = U(theta) + K_M(p)$。当 $M$ 对称时，$K_M$ 处处可微，梯度为 $nabla K_M(p) = M^(-1) p$。相空间曲线 $gamma$ 称为哈密顿轨道，若 $U$ 沿 $gamma$ 可微，且位置与动量分别按 $M^(-1) p$ 与 $-nabla U(theta)$ 演化。此时 $exp(-frac(abs(iota), 2) log(2 pi) - frac(1, 2) log op("det") M - K_M(p))$ 正是中心化多元高斯分布的密度。

#definition[蛙跳映射][设 $delta in bb(R)$，$g : ell^2(iota) -> ell^2(iota)$。动量翻转为 $R(theta, p) = (theta, -p)$，动量推进为 $K_tau(theta, p) = (theta, p - tau g(theta))$，位置漂移为 $D_delta(theta, p) = (theta + delta M^(-1) p, p)$。单步 Störmer–Verlet 映射为 $Phi_(delta, 1) = K_(delta / 2) compose D_delta compose K_(delta / 2)$，$L$ 步映射为 $Phi_(delta, L) = Phi_(delta, 1)^(compose L)$，再复合动量翻转得到 $T_(delta, L) = R compose Phi_(delta, L)$。]

#theorem[能量守恒与保测度性][设 $M$ 对称。沿任意哈密顿轨道 $gamma$，函数 $t |-> H_(M, U)(gamma(t))$ 的导数恒为零，因而 $H_(M, U)(gamma(t)) = H_(M, U)(gamma(s))$。此外，对任意 $L$ 与 $delta$，$T_(delta, L)$ 是对合；当 $g$ 可测时，$R$、$K_tau$、$D_delta$、$Phi_(delta, L)$ 与 $T_(delta, L)$ 均保持相空间上的乘积勒贝格测度。]

#proof[能量守恒由 $K_M$ 的梯度公式与链式法则给出。蛙跳映射是对称的三步复合，故与动量翻转复合后自逆。三个基本映射在每个坐标上只是平移或反射，因而保持乘积测度。]

以这类保持测度的对合作为确定性提议，即得到哈密顿蒙特卡洛核。更一般地，设 $T$ 为可测映射，$pi$ 为未归一化密度，$nu$ 为参考测度。对合 Metropolis 核从 $z$ 提议 $T(z)$，并按 $pi$ 在这两点取值之比接受。辅助变量边缘化则先抽取辅助变量，经联合核演化后投影到主坐标。

#theorem[可逆性与平稳性][若 $T$ 是保持 $nu$ 的对合，则对合 Metropolis 核关于以 $pi$ 为密度的测度 $nu$ 可逆，因而保持该测度不变。若辅助测度是概率测度，且联合核关于乘积测度可逆，则先抽取辅助变量、经联合核演化后丢弃辅助变量所得的边缘核在主空间上仍可逆且平稳。]

设 $(Omega, mu)$ 为概率空间，$lr((hat(Q)_ell)_(ell in bb(N)))$ 为逐层精细的近似，层间修正为 $Delta_0 hat(Q) = hat(Q)_0$ 及 $Delta_ell hat(Q) = hat(Q)_ell - hat(Q)_(ell - 1)$。给定各层样本数 $N_ell$ 与样本 $Y_(ell, n)$，多层估计量为 $hat(Q)^("ML")_(L, N) = sum_(ell = 0)^(L - 1) frac(1, N_ell) sum_(n = 0)^(N_ell - 1) Y_(ell, n)$。修正项逐点望远镜求和为 $hat(Q)_(L - 1)$，故当各层样本与修正项同分布时，估计量的期望与方差均按层分解。

#theorem[多层估计量的均方误差与复杂度][设各层样本两两独立且属于 $L^2(mu)$，第 $ell$ 层的方差为 $V_ell$、单样本代价为 $C_ell$。则均方误差等于偏差平方与总方差 $sum_(ell = 0)^(L - 1) V_ell / N_ell$ 之和。给定 $epsilon > 0$，取 $n_ell^* = frac(2, epsilon) sqrt(V_ell / C_ell) sum_(k = 0)^(L - 1) sqrt(V_k C_k)$ 时，总方差恰为 $epsilon / 2$，且在所有总方差不超过 $epsilon / 2$ 的分配中总代价最小；取上整后总方差仍不超过 $epsilon / 2$。若 $|B_ell| <= c_1 2^(-alpha ell)$、$V_ell <= c_2 2^(-beta ell)$、$C_ell <= c_3 2^(w ell)$，则达到均方误差小于 $epsilon^2$ 的总代价为 $O(epsilon^(-2))$（$w < beta$）、$O(epsilon^(-2) (log epsilon)^2)$（$w = beta$）或 $O(epsilon^(-(2 + (w - beta) / alpha)))$（$w > beta$）。]

对取值于实希尔伯特空间的随机元，偏差、均方误差与方差按范数定义，同样的偏差—方差分解、逐层望远镜求和与方差分解逐字成立；方差对保距线性映射不变，对独立项可加，在 $bb(R)$ 上则与通常的实值概念一致。

设 $X$、$Y$ 为取值于 $U$ 的两条离散时间过程，其相遇时刻为 $tau = inf lr(\{ n >= 1 | X_n = Y_n \})$。若两链一旦相遇便永远相等，则单时刻估计量 $phi(X_k) + sum_(n = k + 1)^(tau - 1) (phi(X_n) - phi(Y_n))$ 在相遇后截断与写成无穷级数两种方式下给出同一数值；时间平均估计量恰为单时刻估计量在窗口 $[k, m]$ 上的算术平均。

#theorem[耦合链与随机伸缩的无偏性][设耦合对忠实，相遇时刻具有几何尾 $mu(tau > n) <= C rho^n$（$rho < 1$），并满足滞后期望等式 $integral phi(Y_n) dif mu = integral phi(X_(n - 1)) dif mu$ 与遍历收敛 $integral phi(X_n) dif mu -> q$。则单时刻与时间平均估计量均属于 $L^2(mu)$、无偏，且二阶矩有显式上界。细层与粗层估计量之差的均方被与步长无关的常数乘以 $delta^2$ 控制。随机伸缩估计量 $hat(Theta) = xi_L / p_L$ 的期望为 $sum_k integral xi_(l_* + k) dif mu$，二阶矩为 $sum_k p_(l_* + k)^(-1) integral xi_(l_* + k)^2 dif mu$；取 $p_l = (1 - 2^(-r)) 2^(-r (l - l_*))$ 时，$0 < r < 2 beta$ 保证方差有限，$r > 1$ 保证期望代价有限。]

#proof[相遇后的忠实性使伸缩和成为有限和，期望逐项对换由几何尾保证；滞后期望等式使各修正项的期望相消，从而得到无偏性。二阶矩界由几何尾的显式求和给出。]

最后考虑精确的离散拒绝抽样。

#theorem[拒绝抽样的正确性与期望代价][设提议分布 $q$ 与目标分布 $nu$ 满足 $q(a) alpha(a) = c nu(a)$，其中 $c$ 为非零有限常数，$alpha(a)$ 为接受概率。每次抽取 $a tilde.op q$ 并以概率 $alpha(a)$ 接受、否则重试，则首次接受的输出恰服从 $nu$。若单轮状态分布为 $round$、失败概率为 $p < 1$、单轮代价为 $c(b)$，则停止执行迹的总期望代价为 $frac(sum_b round(b) c(b), 1 - p)$，期望轮数为 $(1 - p)^(-1)$。]

#proof[重试分布是把单轮试验条件化在成功事件上所得的分布，代入比例条件即得目标分布。代价恒等式是几何停止的 Wald 型恒等式，轮数期望由几何分布给出。]

接受概率可由精确的离散比较实现：取 $D$ 位 $B$ 进制数字 $d$，逐位抽取均匀数字与 $d$ 比较并提前终止。该过程接受的概率恰为 $sum_(k = 0)^(D - 1) d_k B^(-1 - k)$，期望抽取位数为截断几何级数 $sum_(k = 0)^(D - 1) B^(-k)$，当 $B >= 2$ 时不超过 $B / (B - 1)$，从而不超过 $2$。平面调和振子与有限状态空间上的具体实例表明上述条件均非空缺。
