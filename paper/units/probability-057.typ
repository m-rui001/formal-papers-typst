== Bell 分布、二项尾部、二元正态与 Benford 律

Bell 数 $B_n$ 计数 $n$ 元集合的划分，并以 Dobiński 级数与泊松律相连。

#theorem[Dobiński 公式][对每个 $n in bb(N)$，
  $ e^(-1) sum_(k=0)^infinity k^n / k! = B_n $，
  且 $ sum_(n=0)^infinity B_n / n! x^n = exp(exp x - 1) $。
  特别地，速率为 $1$ 的泊松分布的 $n$ 阶原点矩恰为 $B_n$。]

#proof[将 $exp(exp x - 1)$ 按 $exp x - 1$ 展开并比较系数即得；矩的断言由泊松律矩母函数的展开得到。]

#definition[Bell 分布][设 $theta >= 0$。$bb(N)$ 上的 Bell 分布指由质量函数
  $ p_theta (z) = theta^z exp(1 - exp theta) B_z / z! quad (z in bb(N)) $
  所确定的概率测度 $mu_theta$；$theta = 0$ 时它退化为 $0$ 处的点质量。]

幂级数求和给出 $ sum_z mu_theta (lr(\{z\})) s^z = exp(exp(s theta) - exp theta) $，故其矩母函数为 $ exp(exp(theta e^t) - exp theta) $，所有指数矩有限，均值与方差分别为 $ theta e^theta $ 与 $ theta (1 + theta) e^theta $；$theta > 0$ 时分布严格过离散，离散指数为 $1 + theta$。该分布是强度为 $e^theta - 1$ 的复合泊松律，其跳分布为零截断泊松律，因而无限可分。均值函数 $theta mapsto theta e^theta$ 是 $bb(R)_(>=0)$ 上的严格递增双射，故参数由均值唯一确定。质量函数满足单调似然比：当 $theta_1 <= theta_2$、$z_1 <= z_2$ 时
$ p_(theta_1)(z_2) p_(theta_2)(z_1) <= p_(theta_1)(z_1) p_(theta_2)(z_2) $，
因此上尾概率以及递增可积函数的期望都随参数不减。它与泊松族只在退化情形相交；当 $theta -> 0$ 时它与同参数泊松律 $pi_theta$ 的总变差距离不超过 $2 theta^2$，相应地，$mu_(lambda / n)$ 的 $n$ 次卷积幂依总变差收敛到 $pi_lambda$。

二项分布的尾部有精确的非渐近估计。

#theorem[二项分布的尾部估计][记 $X_(n,p)$ 为参数为 $n$、$p$ 的二项随机变量。
  其一，若整数 $1 <= r < k$，则 $ bb(P)(X_(k, r/k) > r) >= (r/(r+1))^(r+1) >= 1/4 $，且把 $(k, r/k)$ 换成 $(k+1, r/(k+1))$ 时上尾概率不减。
  其二，若 $1/n <= p < 1$，则 $ bb(P)(X_(n,p) > n p) >= 1/4 $；对称地，$ bb(P)(X_(n,1/2) >= n/2) >= 1/2 $。
  其三，若 $p <= 1/2$ 且 $t >= 0$，则 $ bb(P)(X_(n,p) <= n p - t) <= exp(- t^2 / (2 n p (1 - p))) $。]

#proof[下界先在固定均值下比较相邻质量比并对试验次数归纳，再用 $(r/(r+1))^(r+1)$ 对 $r$ 的单调性取统一常数；上界由相对熵的二次下界与 Chernoff 方法得到。]

常数 $1/4$ 在 $n = 2$、$p = 1/2$ 处取到，而条件 $p < 1$ 不可省去。

设 $|rho| < 1$。标准二元正态分布的密度为
$ phi_2 (x, y; rho) = (2 pi sqrt(1 - rho^2))^(-1) exp(- (x^2 - 2 rho x y + y^2) / (2 (1 - rho^2))) $，
其分布函数 $Phi_2 (x, y; rho)$ 可写成迭代积分
$ Phi_2 (x, y; rho) = integral_(-infinity)^x phi(u) Phi((y - rho u) / sqrt(1 - rho^2)) dif u $，
其中 $phi$、$Phi$ 为一元标准正态的密度与分布函数。相关矩阵 $mat(delim: "(", 1, rho; rho, 1)$ 半正定当且仅当 $|rho| <= 1$。在退化端点有 $Phi_2 (x, y; 1) = Phi(min(x, y))$ 与 $Phi_2 (x, y; -1) = max(Phi(x) + Phi(y) - 1, 0)$，且 $rho$ 自区间内部趋于端点时分布函数趋于这两个值。

#theorem[Plackett 恒等式与 Sheppard 公式][对任意 $x, y in bb(R)$ 与 $|rho| < 1$，
  $ partial_rho Phi_2 (x, y; rho) = phi_2 (x, y; rho) $。
  因此 $rho mapsto Phi_2 (x, y; rho)$ 在 $(-1, 1)$ 上严格递增、在 $[-1, 1]$ 上连续，并取遍两个 Fréchet–Hoeffding 界之间的每个值。特别地，$ Phi_2 (0, 0; rho) = 1/4 + arcsin(rho) / (2 pi) $ 对一切 $|rho| <= 1$ 成立。]

#proof[对迭代积分表示关于 $rho$ 求导并整理即得 Plackett 恒等式；将它自 $rho = 0$ 积分到端点便得到象限概率公式。]

多元正态向量的两个方差为正的坐标经标准化后服从某个 $rho$ 的标准二元正态分布，故上述结论直接给出其上象限概率。

泊松律可由一阶差分算子唯一刻画。对速率 $r$ 与函数 $f : bb(N) -> bb(R)$，令
$ (cal(D)_r f)(k) = r f(k+1) - k f(k) $。

#theorem[Chen–Stein 刻画与 Poisson 逼近][概率测度 $mu$ 是速率为 $r$ 的泊松律，当且仅当恒等函数在 $mu$ 下可积且
  $ integral cal(D)_r f dif mu = 0 $
  对所有有界 $f$ 成立。对任意 $A subset bb(N)$，方程 $cal(D)_r g = 1_A - pi_r (A)$ 有显式解 $g_(r, A)$，且当 $r > 0$ 时
  $ abs(g_(r,A)(k+1) - g_(r,A)(k)) <= (1 - e^(-r)) / r <= min(1, r^(-1)) $，
  $ abs(g_(r,A)(k)) <= min(1, 4 / sqrt(r)) $。]

#proof[必要性来自泊松律的生成函数恒等式；充分性取点指示函数逐步定出各点质量。显式解由 Green 分解给出，其差分界由对角跳跃量随 $k$ 递减得到。]

把这些估计代入差分恒等式，即得泊松–二项分布 $mu_p$ 与速率为 $r = sum_i p_i$ 的泊松律之间的 Barbour–Eagleson 总变差上界，以及局部相依情形下的 Arratia–Goldstein–Gordon 界和 Le Cam 定理的 Barbour–Hall 改进。反向地，Barbour–Hall 下界断言
$ (1/32) min(1, r^(-1)) sum_i p_i^2 <= d_"TV" (mu_p, pi_r) $；
而 Barbour–Holst–Janson 定理给出方差严格小于均值的随机变量与泊松律之间带对数因子的非零下界。

#definition[Benford 测度][设 $b > 1$。正数 $x$ 的 $b$ 进制尾数 $S_b (x)$ 是使 $x = S_b (x) b^k$、$S_b (x) in [1, b)$ 成立的唯一数。Benford 测度 $mu_b$ 是映射 $t mapsto b^t$ 把 $[0, 1)$ 上的勒贝格测度推前所得的概率测度，其密度为 $1 / (t log b)$。]

序列 $u_n$ 服从 $b$ 进制 Benford 律，当且仅当 $log_b u_n$ 模 $1$ 均匀分布；由 Weyl 判据，这又等价于对每个非零整数 $h$ 有 $ N^(-1) sum_(n=1)^N exp(2 pi i h log_b u_n) -> 0 $。特别地，几何级数 $c^n$ 是 Benford 的当且仅当 $log_b c$ 为无理数。对随机变量序列，强 Benford 收敛等价于 $log_b X_N$ 模 $1$ 均匀分布、尾数分布弱收敛到 $mu_b$，也等价于相应的 Fourier 判据；它对正数倍伸缩不变，并推出首位数字律，例如十进制下首位数字为 $d$ 的概率趋于 $log_10 ((d+1)/d)$。若 $X$ 几乎必然为正且其分布绝对连续，则 $X^n$ 几乎必然服从 Benford 律。

Fourier 分析还给出密度的一致界：若 $[0, 1)$ 上的概率密度被 $a$ 控制，则
$ abs(integral_0^1 p(x) exp(2 pi i h x) dif x) <= a / pi sin(pi / a) $，
并有平方根形式 $sqrt(1 - 1/a^2)$；尾数密度经 $u mapsto b^u log b f(b^u)$ 拉回后得到对应估计，单峰密度的周期化给出形如 $sqrt(1 - 1/(4(1+2d)^2))$ 的界。特别地，绝对连续概率测度的非零整数频率 Fourier 系数模严格小于 $1$，支撑在正半轴时 $abs(integral exp(2 pi i h log_b x) dif mu(x)) < 1$；而具有可数临界点的 $C^1$ 映射保持绝对连续性。

首位数字的离散分布为 $B_j = log_b (1 + 1/j)$，其部分和为 $log_b (n+1)$，十进制下严格递减。相对于它的平均绝对偏差满足
$ "MAD"(p) = 1/9 sum_(j=1)^9 abs(p_j - B_j) = 2/9 d_"TV"(p, B) $，
在单点质量处达到最大值 $2 (1 - B_9) / 9$，由此得到 Nigrini 的符合性阈值 $0.006$、$0.012$ 与 $0.015$。
