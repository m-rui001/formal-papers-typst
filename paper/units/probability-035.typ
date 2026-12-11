== 随机控制：漂移加惩罚、动态规划与 HJB 验证

排队网络的约束控制可化为虚拟队列的稳定性问题。给定约束过程 $Y(t)$ 与初值 $Q_0$，虚拟队列由 $Q(0) = Q_0$ 与 $Q(t+1) = "max"(Q(t) + Y(t), 0)$ 递归给出。

#definition[漂移加惩罚界][一步二次漂移 $Delta(t) = Q(t+1)^2 - Q(t)^2$ 满足 $Delta(t) <= Y(t)^2 + 2 Q(t) Y(t)$；因此对惩罚权重 $V$ 与惩罚过程 $P(t)$，有 $ Delta(t)/2 + V P(t) <= Y(t)^2/2 + Q(t) Y(t) + V P(t) . $]

对 $t$ 求和后，约束增量的累积由 $Q(T) - Q_0$ 控制。若零初值虚拟队列满足 $Q(T)/T -> 0$，则 $Y$ 的任一时间平均极限不超过零。常值单位到达给出 $Q(T) = T$，因而不稳定；反之存在 $Y$ 使队列取严格正值而仍均值率稳定。在概率空间上，记 $Y_x$、$P_x$ 为策略 $x$ 诱导的增量与惩罚。

#theorem[漂移加惩罚最优性][设 $S(omega)$ 为样本点 $omega$ 处的可行集，$x^*(omega) in S(omega)$ 逐点极小化 $Q(t) Y(t) + V P(t)$。则对任意可积的可行策略 $x$，有 $ bb(E)[Delta(t)/2 + V P_x(t)] <= bb(E)[Y(t)^2/2] + bb(E)[Q(t) Y_x(t) + V P_x(t)] <= bb(E)[Y(t)^2/2] + bb(E)[Q(t) Y_(x^*)(t) + V P_(x^*)(t)] . $]

#proof[对逐点漂移界取期望，再以 $x^*$ 的逐点极小性比较右端的第二项。]

离散时间动态规划的分析框架由 Markov 期望算子给出：线性映射 $K$ 保序且保持常函数 $1$ 时称为 Markov 期望算子，确定性转移 $phi$ 与有限转移核 $kappa$ 分别给出 $(K_phi f)(x) = f(phi(x))$ 与 $(P_kappa f)(x) = integral f(y) dif kappa(x, dif y)$。对有界函数定义跨度半范数 $op("sp")(u) = "sup"_z u(z) - "inf"_z u(z)$；它次可加、平移不变，且仅对常函数取零。

#lemma[跨度半范数压缩][若状态–动作转移族 $eta(z, a)$ 在每个可行动作上都控制 $alpha nu$，其中 $alpha >= 0$ 而 $nu$ 为概率测度，则参考状态处的相对 Bellman 算子 $cal(T)_(z_0)$ 满足 $op("sp")(cal(T)_(z_0) f - cal(T)_(z_0) g) <= (1 - alpha) op("sp")(f - g)$。当 $alpha > 0$ 时，相对值迭代几何收敛，平均代价最优方程有可积解。]

#proof[两个概率测度都控制 $alpha nu$，故其差被质量不超过 $1 - alpha$ 的测度控制，积分的振荡随之缩小；取 $f - g$ 的上、下确界之差即得压缩。]

加权函数空间 $B_v(X) = lr(\{ f : X -> bb(R) | exists C >= 0, forall x, abs(f(x)) <= C v(x) \})$ 通过 $f |-> f/v$ 与 $ell^infinity(X)$ 等距同构。闭集上保持该集合的单调压缩算子有唯一不动点，并满足一侧比较：若 $F J <= J$，则不动点不超过 $J$。

在有限或可数状态空间、有限非空动作空间上，代价最小化的 Bellman 算子 $(B V)(s) = min_a lr(( c(s, a) + gamma sum_(s') P(s, a, s') V(s') ))$ 当 $0 <= gamma < 1$ 时在有界函数空间上是 $gamma$-压缩。

#theorem[折现最优性与策略最优性][设 $V^*$、$Q^*$ 为相应 Bellman 算子的不动点。则 $V^*(s) = min_a Q^*(s, a)$，$Q^*(s, a) = c(s, a) + gamma sum_(s') P(s, a, s') V^*(s')$；在每个状态取到极小的贪心规则 $pi^*$ 满足 $V^(pi^*) = V^*$，且 $V^*(s)$ 等于对所有随机因果策略的折现代价的下确界。]

#proof[压缩映射给出唯一不动点；对 $Q^*$ 的方程取关于 $a$ 的极小即得 $V^*$ 的 Bellman 方程，贪心规则的逐步比较给出 $V^(pi^*) = V^*$，对一般策略则由望远镜求和得到下界。]

记 $P^pi$ 为策略诱导的转移矩阵，则 $(I - gamma P^pi)^(-1) = sum_(t >= 0) gamma^t (P^pi)^t$，从而 $V^pi = (I - gamma P^pi)^(-1) c_pi$。以此为基础，线性规划原问题在 Bellman 次调和向量 $v$ 上极大化 $sum_s w(s) v(s)$，对偶问题在非负占用流 $mu$ 上极小化 $sum_(s, a) mu(s, a) c(s, a)$，二者均可达且取值相等；严格正权重下原问题的极大点唯一。若代价仿射地依赖于参数，则 $V^*$ 关于该参数凹，并可写成有限多个仿射函数的逐点极小。

平均代价情形考虑方程 $g + h(x) = "sup"_a Q_mu^h(x, a)$，其中 $Q_mu^h(x, a) = r(x, a) - mu c(x, a) + (K_a h)(x)$。

#proposition[平均代价与消失折现][策略 Poisson 方程给出恒等式 $sum_(t=0)^(N-1) (P_pi^t r_(mu, pi))(x) = N g + h(x) - (P_pi^N h)(x)$；若 $abs(h) <= B$，则前 $N$ 步平均增益与 $g$ 的差不超过 $2B/N$。在非空紧伪度量状态空间上，相对折现值函数等度连续，由 Arzelà–Ascoli 定理可取收敛子列，其极限给出平均代价最优方程的一个 Lipschitz 解。]

#proof[前一部分是 Poisson 方程的逐步求和；后一部分对下确界归一化的相对值函数应用相对 Bellman 恒等式与等度连续性，再取子列极限。]

连续时间部分设 $D$ 为欧氏空间中的区域，受控过程具有漂移 $b(x, a)$ 与扩散矩阵 $Phi(x, a)$。记 $(cal(L)_0^a Q)(x) = chevron.l b(x, a), nabla Q(x) chevron.r + op("tr")(Phi(x, a) Phi(x, a)^top nabla^2 Q(x))/2 - gamma Q(x)$，Hamiltonian 为 $H(x, a, Q) = f(x, a) + (cal(L)_0^a Q)(x)$，首出时为 $tau_D = inf lr(\{ t >= 0 | X_t in.not D \})$。二阶方向导数的迹等于沿弯曲探针的二阶导数之和，这给出算子的概率解释；在强负单调假设下，解在 $L^2$ 中几乎处处唯一。

#theorem[首出时 HJB 验证][设 $(Q, u)$ 满足 $Q = g$ 于 $partial D$、$H(x, a, Q) >= 0$ 于 $D$，且 $u(x)$ 使 $(cal(L)^u Q)(x) = 0$。则在停止 Itô–Dynkin 展开、出射横截条件与可积性假设下，$Q(x_0)$ 等于从 $x_0$ 出发的所有容许受控扩散的折现出射代价的下确界，并由 $(X^*, u^* compose X^*, tau_D)$ 取到。]

#proof[沿受控过程展开停止的折现值过程，取期望后漂移项由 HJB 方程控制，鞅项消失；再令 $t -> infinity$ 并用横截条件。]

对于由计数过程驱动的跳过程，Hamiltonian $H_mu(g, u) = u g - u^2/(2 mu)$ 在 $u >= 0$ 上的唯一极大点为 $u^* = mu "max"(g, 0)$，极大值为 $(mu/2) "max"(g, 0)^2$；路径上的跳积分满足补偿恒等式 $bb(E)[integral_(t < u <= T) H_u dif N_u] = bb(E)[integral_t^T H_u r_u dif u]$，由此得到有限时域的 HJB 验证不等式。有限燃料的奇异控制由适应、非负、递增且右连续的 $(xi^+, xi^-)$ 描述，状态为 $Y_t = x + W_t + xi^+_t - xi^-_t$，代价是折现的二次运行代价、终端代价与 Lebesgue–Stieltjes 燃料代价之和。

若把状态按映射 $psi$ 聚合，权重在每个纤维上非负且和为一，则当 $Q^*$ 在每个纤维内的变化不超过 $epsilon$ 时，$abs(hat(V)^*(psi(s)) - V^*(s)) <= epsilon/(1 - gamma)$，而提升的贪心策略的次优性不超过 $2 epsilon/(1 - gamma)^2$。分段线性插值在节点处精确并保持凹性，对 $L$-Lipschitz 函数的误差不超过两倍 Lipschitz 常数乘以网格宽度；参数化的逐点上确界保持凹性，这为折现值函数关于代价参数的凹性提供了另一条途径。
