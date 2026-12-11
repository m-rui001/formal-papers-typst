== 高斯平滑信道、倾斜后验与贝叶斯问题的适定性

设 $P_0$ 为 $bb(R)$ 上的 Borel 概率测度。把它送入方差为 $tau$ 的加性高斯噪声信道，观测的边缘分布具有密度 $q_tau$；同一信道在信噪比参数 $t = tau^(-1)$ 下又可写成对 $P_0$ 作二次倾斜所得的后验。两种描述之间的对偶是本节的主线。

#definition[平滑边缘密度、负熵与倾斜信道][
  对 $tau > 0$，令 $phi_tau(u) = (2 pi tau)^(-1/2) op("exp")(-u^2 / (2 tau))$，并定义
  $ q_tau(y) = integral_(bb(R)) phi_tau(y - x) dif P_0(x), quad E_(P_0)(tau) = integral_(bb(R)) q_tau(y) op("log") q_tau(y) dif y, quad J_(P_0)(tau) = integral_(bb(R)) (q_tau'(y))^2 / q_tau(y) dif y. $
  对 $t > 0$ 与 $b in bb(R)$，定义配分函数 $cal(Z)_(P_0)(t, b) = integral exp(b x - t x^2 / 2) dif P_0(x)$、倾斜后验 $dif Q_(P_0)(x; t, b) = cal(Z)_(P_0)(t, b)^(-1) exp(b x - t x^2 / 2) dif P_0(x)$ 及其均值 $f_(P_0)(t, b) = cal(Z)_(P_0)(t, b)^(-1) integral x exp(b x - t x^2 / 2) dif P_0(x)$，再令
  $ Psi_(P_0)(t) = integral cal(Z)_(P_0)(t, sqrt(t) xi) op("log") cal(Z)_(P_0)(t, sqrt(t) xi) dif cal(N)(0,1)(xi), quad Lambda_(P_0)(t) = integral cal(Z)_(P_0)(t, sqrt(t) xi) f_(P_0)(t, sqrt(t) xi)^2 dif cal(N)(0,1)(xi). $
]

对任意概率测度 $P_0$ 与 $tau > 0$，$q_tau$ 处处严格为正且积分为 $1$；无需任何矩假设，得分被核积分逐点控制，$y mapsto (q_tau'(y))^2 / q_tau(y)$ 属于 $"L"^1(bb(R))$。若二阶矩有限，则 $integral y^2 q_tau(y) dif y = integral x^2 dif P_0(x) + tau$，且在每个区间 $tau in [tau_1, tau_2]$ 上有一致的高斯下界与 $abs(op("log") q_tau(y) + 1) <= C (1 + y^2)$ 型的上界。$q_tau$ 关于 $tau$ 满足热方程 $partial_tau q_tau = 1/2 frac(partial^2 q_tau, partial y^2)$。倾斜一侧同样不需要矩假设：$x^k op("exp")(b x - t x^2 / 2)$ 对一切 $k$ 可积，$cal(Z)_(P_0)(t, b) > 0$，故 $Q_(P_0)(dot.c; t, b)$ 是概率测度。

#theorem[De Bruijn 恒等式][若 $P_0$ 的二阶矩有限，则对每个 $tau > 0$ 有 $E_(P_0)'(tau) = -1/2 J_(P_0)(tau)$。]
#proof[对 $tau$ 求导并代入热方程，再作两次分部积分；一致的二次增长界与二阶矩恒等式保证各项可积且边界项消失。]

#theorem[平滑—倾斜对偶与 Tweedie 公式][对任意概率测度 $P_0$、$tau > 0$ 与 $y in bb(R)$，
  $ q_tau(y) = phi_tau(y) cal(Z)_(P_0)(tau^(-1), y / tau), quad q_tau'(y) / q_tau(y) = (f_(P_0)(tau^(-1), y / tau) - y) / tau. $
  若二阶矩有限，则
  $ J_(P_0)(tau) = (Lambda_(P_0)(tau^(-1)) - integral x^2 dif P_0(x) + tau) / tau^2, $
  并且对 $t > 0$ 有 $Psi_(P_0)'(t) = 1/2 Lambda_(P_0)(t)$；此外 $Psi_(P_0)(t) >= 0$ 对一切 $t >= 0$ 成立。]
#proof[把 $phi_tau(y - x)$ 改写为 $phi_tau(y) op("exp")(x y / tau - x^2 / (2 tau))$ 即得分解；对 $y$ 求导并用 $f_(P_0)$ 的定义给出得分公式。将其代入 Fisher 信息，再利用高斯平均下的归一化恒等式 $integral cal(Z)_(P_0)(t, sqrt(t) xi) dif cal(N)(0,1)(xi) = 1$ 与自由能表示，即得 Fisher–重叠恒等式；对后者关于 $t$ 求导得到最后一式。]

对中心高斯先验 $P_0 = cal(N)(0, v)$，上述量都有闭式：$cal(Z)(t, b) = (1 + v t)^(-1/2) op("exp")(v b^2 / (2 (1 + v t)))$，倾斜后验为 $cal(N)(v b / (1 + v t), v / (1 + v t))$，$Lambda(t) = v^2 t / (1 + v t)$，$Psi(t) = (v t - op("log")(1 + v t)) / 2$，其右导数满足 $Psi'(t) = Lambda(t) / 2$。对一般的次高斯先验，$Lambda_(P_0)$ 在 $t = 0$ 处有右导数，并具有 $O(t^(3/2))$ 量级的定量小信噪比余项。

同一框架的有限维线性高斯版本是泛克里金。给定协方差矩阵 $Psi$（可加 nugget 正则项）、设计矩阵 $F$ 与观测 $y$，广义最小二乘趋势估计为 $hat(beta) = (F^T Psi^(-1) F)^(-1) F^T Psi^(-1) y$，对偶权重为 $hat(alpha) = Psi^(-1)(y - F hat(beta))$；对趋势向量 $f$ 与协方差向量 $psi$，最佳线性无偏预测的均值为 $hat(beta)^T f + hat(alpha)^T psi$，其方差由 $sigma^2 (psi_0 - psi^T Psi^(-1) psi + g^T (F^T Psi^(-1) F)^(-1) g)$ 给出，其中 $g = f - F^T Psi^(-1) psi$；把残差二次型代入似然即得剖面与集中对数似然目标。

#theorem[序贯后验的收敛与可识别性][设 $(Omega, cal(F), P)$ 为带离散时间滤流的概率空间，$A$ 为可测事件，$p_n$ 为条件概率 $P(A | cal(F)_n)$ 的一个版本。则 $(p_n)$ 是有界鞅，且 $p_n$ 几乎处处收敛于 $P(1_A | union.big_(n in bb(N)) cal(F)_n)$。若存在关于 $union.big_(n in bb(N)) cal(F)_n)$ 可测的 $g$ 使 $1_A = g$ 几乎处处成立，则 $p_n -> 1_A$ 几乎处处，并且对任意 $beta > 0$，停时 $tau_beta = op("inf") lr(\{ n >= 1 | op("min")(p_n, 1 - p_n) <= beta \})$ 几乎处处有限。]
#proof[有界鞅收敛定理给出第一部分；后一结论由条件期望的投影性质得到。条件独立同分布观测下，强大数定律给出分离的可观测量，从而验证可识别性。]

在两个条件独立同分布律的混合下，后验概率有显式的似然乘积公式，并满足一步贝叶斯递推。

在有限维欧氏空间中，设 $u^*$ 为目标随机向量，$(bar(u), bar(Sigma))$ 为预测子。称矩阵对 $(R, N)$ 为 $bar(Sigma)$ 的正交规范值域—零空间基，若 $R^T R = 1$、$N^T N = 1$、$R^T N = 0$ 且 $R R^T + N N^T = 1$；每个正半定矩阵都由谱分解得到这样的基。若对每个这样的基，$R^T (bar(u) - u^*)$ 服从协方差为 $R^T bar(Sigma) R$ 的中心高斯分布，且 $N^T (bar(u) - u^*) = 0$ 几乎处处成立，则称该预测子强校准。

#theorem[强校准的刻画与稳定性][设 $bar(Sigma)$ 正半定。$(bar(u), bar(Sigma))$ 强校准当且仅当 $bar(u) - u^*$ 服从协方差为 $bar(Sigma)$ 的中心高斯分布，且条件只需对任一固定的基验证。$bar(Sigma)$ 正定时，这等价于 $bar(Sigma)^(-1/2) (bar(u) - u^*)$ 服从标准多元正态分布。强校准关于 $u^*$ 与 $bar(u)$ 对称，并在仿射推前以及叠加独立中心高斯残差下保持；沿任一满足 $chevron.l w, bar(Sigma) w chevron.r > 0$ 的方向，标准化得分服从标准正态分布，其正态分布函数值在 $[0,1]$ 上均匀分布。]

二维的例子表明，奇异正半定协方差下强校准可以成立，而正定协方差下也可能失败。

#theorem[Stuart 适定性][设 $Z$、$Y$ 为赋范空间，$Phi : Z -> Y -> bb(R)$ 满足下界 $M - alpha norm(z)^2 <= Phi(z, y)$（当 $norm(y) < R$）、局部上界以及局部 Lipschitz 与连续性条件，$mu_0$ 为 $Z$ 上的概率先验，并存在 $c > 0$ 使 $integral op("exp")(c norm(z)^2) dif mu_0(z) < infinity$。则对每个 $y$，配分函数 $integral op("exp")(-Phi(z, y)) dif mu_0(z)$ 有限且严格为正，相应的 Gibbs 后验（其密度正比于 $op("exp")(-Phi(z, y))$）是概率测度；并且对每个 $r > 0$ 存在 $C > 0$，使当 $norm(y) < r$ 且 $norm(y') < r$ 时，海林格距离满足 $H(mu^y, mu^(y')) <= C norm(y - y')$。]
#proof[下界给出似然的二次指数控制，指数可积性给出配分函数的有限性；局部上界与 Lipschitz 条件给出它在有界数据球上的一致正下界以及后验对数据的局部 Lipschitz 性，再结合测度改变的标准估计得到稳定性。]

在第二可数的实 Banach 空间上，高斯先验与乘积高斯先验都满足上述指数可积性，故结论适用。二次失配势 $Phi(z, y) = (y - z)^2 / 2$ 在标准正态先验下满足全部条件；而 $Phi(z, y) = -2 abs(z)$ 虽满足正则条件，在标准拉普拉斯先验下似然却不可积，说明指数可积性不可省。
