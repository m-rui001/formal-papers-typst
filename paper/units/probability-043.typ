== 在线预测的遗憾界与极小极大理论

设 $E$ 为有限非空专家集，$ell_t : E -> bb(R)$ 为第 $t$ 轮的损失。预测者每轮给出 $E$ 上的概率分布 $p_t$，记
$ hat(L)_T = sum_(t < T) sum_(e in E) p_t(e) ell_t(e), quad L_T(e) = sum_(t < T) ell_t(e). $

#definition[外部遗憾][ 预测者在时域 $T$ 内的外部遗憾为 $R_T = hat(L)_T - min_(e in E) L_T(e)$。]

给定先验 $pi_0$ 与学习率 $eta > 0$，指数加权预测器在第 $t$ 轮取
$ p_t(e) = frac(pi_0(e) exp(-eta L_t(e)), sum_(e' in E) pi_0(e') exp(-eta L_t(e'))). $

#theorem[指数加权预测器的遗憾界][ 若 $t < T$ 时 $ell_t(e) in [a, b]$，则对支集含于 $pi_0$ 的任意比较分布 $q$，
$ hat(L)_T - sum_(t < T) sum_(e in E) q(e) ell_t(e) <= frac(D(q parallel pi_0), eta) + frac(eta T (b - a)^2, 8). $
特别地，均匀先验下取 $eta = sqrt(8 log |E| / (T (b - a)^2))$，得 $R_T <= (b - a) sqrt(T log |E| / 2)$。]

#proof[ 对势函数 $W_t = sum_e pi_0(e) exp(-eta L_t(e))$ 建立递推，用 Hoeffding 引理控制单步比值，再对 $t$ 求和并望远镜相消；取 $q$ 为单点分布即得外部遗憾界。]

学习率的其它取法给出不同的界。递减的 $eta_t = sqrt(log |E|) / (B sqrt(t + 1))$ 给出免时限的同阶界；取 $eta_t = min(1, sqrt(log |E| / (hat(L)_t + 1)))$ 的自适应形式给出一阶界 $R_T <= 2 sqrt(2 L_T^* log |E|) + 9 log |E|$，其中 $L_T^*$ 为最优专家的累积损失；若存在零损失专家，则界只依赖 $log |E|$。若在更新前先代入对下一轮损失的可预测猜测 $M_t$，则遗憾界中多出猜测误差的二次惩罚项，猜测完全准确时该项消失，此时界为 $epsilon^(-1) D(q parallel w_0)$；其基础是 Gibbs 更新的三点 KL 恒等式与离散 Pinsker 不等式。

AdaHedge 则完全免去学习率：记 $delta_t$ 为期望损失与混合损失之差（可混合性间隙），$Delta_T = sum_(t < T) delta_t$。

#theorem[AdaHedge 的免时限遗憾界][ 恒有 $R_T <= 2 Delta_T$；若 $ell_t(e) in [a, b]$，则 $Delta_T <= (b - a)(frac(1, 2) sqrt(T log |E|) + 1)$，故 $R_T <= (b - a)(sqrt(T log |E|) + 2)$，从而时均遗憾趋于零。]

#proof[ 由势函数关于尺度 $Delta$ 的单调性与 $1$-Lipschitz 性逐轮累加，再对 $2 Delta delta <= (b - a)^2 log |E| / 4$ 求和。]

下界方面，在两个专家上用 Rademacher 符号构造损失序列，可得任何因果预测者的最坏情形遗憾至少为 $c sqrt(T)$，其中 $c > 0$ 为绝对常数，故上述界在阶上不可改进。对二元序列的绝对损失预测，Cover 给出完整刻画：损失剖面可实现，当且仅当其二进补全的平均值恒为 $n / 2$ 且逐位差不超过 $1$；相应的极小极大遗憾为
$ V_n = frac(n, 2^n) binom(n - 1, floor(n / 2)), quad abs(V_n - sqrt(n / (2 pi))) <= 1 / 4, $
并且存在在每条序列上恰好达到 $V_n$ 的等化预测器。

将比较对象从固定专家放宽为固定变换 $phi : E -> E$，得到交换遗憾 $R_T^"swap" = max_phi (hat(L)_T - sum_(t < T) sum_(e in E) p_t(e) ell_t(phi(e)))$，它总不小于外部遗憾，并在时域拼接下次可加。广式博弈中因果全信息学习者的交换遗憾下界，则归约为一个关于 $[0, 1]$-值报酬序列的存在性假设。

可实现在线学习由组合维度刻画。概念类 $H$ 打散深度 $d$ 的错误树，是指每条根到叶路径上的查询与标号都被某个假设实现；Littlestone 维数 $op("Ldim")(H)$ 是此类深度的上确界。

#theorem[Littlestone 维数的最优性][ 若 $H$ 打散深度 $d$ 的错误树，则任何确定性在线分类器都存在可实现序列使其犯满 $d$ 个错误；反之，若 $H$ 不打散深度 $d + 1$ 的错误树，则标准最优算法在任意可实现序列上至多犯 $d$ 个错误。]

#proof[ 下界沿错误树逐步选择与算法预测相反的分支；上界对版本空间递归，并注意每犯一次错误，维数至少下降一。]

实值函数类有带阈值的加权版本：$alpha$-加权 Littlestone 维数满足 $2^d <= |F|$，经典错误树以零权嵌入后在 $alpha = 2$ 处与二进制情形完全对应，维数有界时还可用常数值的稠密子族逼近函数类。压缩方案给出另一种刻画：$d$-压缩方案由压缩映射与重构函数族组成，其存在性对子类封闭，而零压缩方案至少需要 $|cal(C)|$ 个重构函数。对实值函数类，$epsilon$-eluder 维数控制置信集宽度：平方误差置信集在 $u_t$ 处宽度超过 $epsilon$ 的轮数至多为 $(4 beta / epsilon^2 + 1) op("eluderDim")(F_0, epsilon)$，从而宽度的二进求和具有 $alpha T + O(beta / alpha) op("eluderDim")(F_0, alpha)$ 型的界。序列 Rademacher 复杂度 $frak(R)_T(ell)$ 则给出对抗性时变行动集上的上界：存在因果策略，其极小极大遗憾不超过 $2 frak(R)_T(ell)$。

其余框架包括：有限时域随机多臂老虎机中，共享策略下两个环境轨迹测度的相对熵等于各轮各臂相对熵的期望之和，并在有限行动集上化为拉臂次数的散度分解；独立采样下有界凸损失的在线遗憾经 Cesàro 平均转换为总体风险的超出量；睡眠专家问题经替代损失归约为非负象限上的无尺度 FTRL；在线线性回归的 Vovk–Azoury–Warmuth 预测器满足 $sum_(t < T) x_t^top V_(t + 1)^(-1) x_t <= log(op("det") V_T / op("det")(lambda I))$，由此给出对数型平方损失遗憾；一步极小极大对偶则由弱\*紧的 Radon 概率状态空间与 Sion 定理保证鞍点可达。
