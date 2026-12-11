== 核最大均值偏差、加权核岭回归与泛核

设 $X$ 为紧空间，$K : X times X -> bb(R)$ 为联合连续的正半定核，$cal(H)_K$ 为其再生核希尔伯特空间。概率测度 $mu$ 的核均值嵌入为 $Phi_K(mu) = integral K(x, dot.c) dif mu$。

#definition[核最大均值偏差][
  两个概率测度 $mu, nu$ 之间的核最大均值偏差定义为
  $ op("MMD")_K (mu, nu) = norm(Phi_K(mu) - Phi_K(nu))_(cal(H)_K) . $
]

其平方可写成能量型二重积分
$ op("MMD")_K (mu, nu)^2 = integral.double K(x, y) dif(mu - nu)(x) dif(mu - nu)(y) , $
并有变分表示：它等于 $abs(integral f dif mu - integral f dif nu)$ 在 $cal(H)_K$ 的单位球上对 $f$ 取的上确界。核均值嵌入以及 MMD 关于概率测度的弱收敛拓扑是联合连续的。

为把弱\*拓扑显式度量化，在紧度量空间上取 $C(X, bb(R))$ 中的稠密序列 $(g_n)$，令 $h_n = g_n / (1 + norm(g_n))$，并定义级数核
$ K_omega(x, y) = sum_(n = 0)^infinity 2^(-(n + 1)) h_n(x) h_n(y) . $

#theorem[弱\*拓扑的显式度量化][
  设 $X$ 为紧度量 Borel 空间。由 $K_omega$ 诱导的 MMD 分离概率测度，并且
  $ op("MMD")_(K_omega) (mu_n, mu) -> 0 $
  当且仅当 $(mu_n)$ 弱\*收敛于 $mu$。因此 $op("MMD")_(K_omega)$ 给出概率测度空间上的一个度量，其诱导的拓扑恰为弱\*拓扑。
]

#proof[
  平方 MMD 展开为系数平方的级数，稠密性保证该级数分离测度；而级数依上确界范数收敛给出与逐坐标收敛的等价性。
]

设 $K(x, x) <= B$ 对一切 $x$ 成立，$hat(mu)_M$ 为由 $M$ 个独立同分布样本构成的经验测度。经验偏差 $x |-> op("MMD")_K (mu, hat(mu)_M)$ 满足坐标有界差性质，其统一常数为 $2 sqrt(B) / M$。

#theorem[经验偏差的非渐近界][
  在上述假设下
  $ bb(E) op("MMD")_K (mu, hat(mu)_M) <= sqrt(B / M) , $
  并且同一有界差常数给出的 McDiarmid 不等式对经验 MMD 给出指数型集中界。
]

#proof[
  展开平方 MMD 后交叉项的期望为零，只剩下 $M^(-1)$ 量级的对角项；集中性则直接由有界差不等式得到。
]

下面转向取值于实希尔伯特空间 $V$ 的核希尔伯特空间 $cal(H)$。给定样本 $x_1, dots, x_n in X$、目标 $y_i in V$、非负权 $w_i$ 与 $lambda > 0$，加权经验求值算子 $S_(w, x)$ 把 $f$ 送到 $(sqrt(w_i) / sqrt(n) f(x_i))_i$，加权经验协方差算子为 $T_(w, x) = S_(w, x)^* S_(w, x)$，它是自伴正算子；令
$ b_(w, x, y) = n^(-1) sum_(i = 1)^n w_i K(x_i, dot.c) y_i , $
以及加权目标泛函
$ J_(w, x, y, lambda)(f) = n^(-1) sum_(i = 1)^n w_i norm(f(x_i) - y_i)^2 + lambda norm(f)^2 . $

#theorem[加权核岭估计][
  估计量 $hat(f) = (T_(w, x) + lambda 1)^(-1) b_(w, x, y)$ 是 $J_(w, x, y, lambda)$ 的唯一全局极小点，满足正规方程
  $ T_(w, x) hat(f) + lambda hat(f) = b_(w, x, y) , $
  且对任意参照元 $f$ 有
  $ lambda norm(hat(f))^2 <= lambda norm(f)^2 + n^(-1) sum_(i = 1)^n w_i norm(f(x_i) - y_i)^2 . $
]

#proof[
  目标泛函是严格凸的，其梯度为零的点即正规方程的解；由正性知 $T_(w, x) + lambda 1$ 可逆且逆的算子范数不超过 $lambda^(-1)$，代入极小点的变分不等式即得范数界。权全为 $1$ 时退回通常的核岭回归。
]

核的 Mercer 特征值序列 $mu = (mu_k)$ 刻画了上述估计的复杂度。对 $delta > 0$ 定义临界维数
$ d(delta) = min lr(\{ j >= 1 | mu_(j - 1) <= delta^2 \}) , $
并称 $mu$ 是 $c$-正则的，若对每个 $delta > 0$ 都有
$ sum_(k >= d(delta)) mu_k <= c d(delta) delta^2 . $

#theorem[谱复杂度界][
  若 $mu$ 是 $c$-正则的 Mercer 特征值序列，则对每个 $delta > 0$，
  $ sum_(k = 0)^infinity mu_k / (mu_k + delta^2) <= (1 + c) d(delta) , quad sum_(k = 0)^infinity min(delta^2, mu_k) <= (1 + c) d(delta) delta^2 . $
]

#proof[
  把级数按 $k < d(delta)$ 与 $k >= d(delta)$ 分开：前一段每项不超过 $1$，后一段由正则性控制。
]

有限秩序列与多项式衰减序列 $mu_k <= c_0 (k + 1)^(-2 alpha)$（$alpha > 1 / 2$）都给出 $d(delta)$ 的显式上界，从而也给出上述两式的显式界。此外，若 $theta$ 落在半径 $3 R$ 的 Mercer 椭球内且 $sum_k theta_k^2 <= r^2$，则加权平方比 $sum_k theta_k^2 / min(r^2, mu_k R^2)$ 被一个绝对常数控制，这给出椭球上的局部化原理。

最后讨论核的泛性。称紧空间上的联合连续正半定核是泛的，若其截面 $K(x, dot.c)$ 的线性张成在 $C(X, bb(R))$ 中稠密。泛性对可逆数倍、同胚拉回、紧 Hausdorff 空间上的张量积与逐坐标乘积以及与联合连续正半定核相加封闭，并可限制到闭子集；常数核在至少含两点的紧 Hausdorff 空间上不是泛的，这说明可加性中的正半定假设不可省略。实内积空间 $E$ 上的高斯核 $k_c(x, y) = exp(- c norm(x - y)^2)$ 在 $c >= 0$ 时正半定，在 $c > 0$ 时于 $E$ 的任意紧子集上泛。

在非紧情形宜把泛性加强为 $C_0$-版本：称 $k$ 为 $C_0$-核，若它联合连续、每个截面在无穷远处消失且对角有界；在此基础上若截面张成在 $C_0(X, bb(R))$ 中稠密，则称 $k$ 为 $C_0$-泛的。紧空间上 $C_0$-泛性与泛性一致。

#theorem[$L^1$ 零化子定理][
  设 $X$ 为局部紧正则空间，$mu$ 为其上的正则 Borel 测度，$k$ 为 $X$ 上的 $C_0$-泛核。若 $g in L^1(mu)$ 与每个截面 $k(x, dot.c)$ 正交，则 $g = 0$ 几乎处处。
]

#proof[
  由稠密性，$g$ 与整个 $C_0(X, bb(R))$ 正交；而局部紧空间上的符号 Jordan–Riesz 表示把每个连续线性泛函写成两个有限正则测度之差，于是 $g$ 只能几乎处处为零。
]

高斯核 $k_tau(x, y) = exp(- (tau / 2) norm(x - y)^2)$ 在 $tau > 0$ 时是有限维实内积空间的任意闭子集上的 $C_0$-泛核；同理，迹指数核 $exp(tau op("tr")(X^T Y))$ 在 $tau > 0$ 时是 $"SO"(N)$ 上的 $C_0$-泛核，因而也是泛核。常数核在 $bb(R)$ 上不是 $C_0$-核，在两点空间上不是 $C_0$-泛核，说明这些条件并非空泛。
