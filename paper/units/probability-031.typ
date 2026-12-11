== 超几何分布、超图多项式与矩阵 Bernstein 型集中不等式

设 $0 < K <= N$，$n <= N$。从含有 $K$ 个标记元素的 $N$ 元总体中不放回地抽取 $n$ 个，记抽得的标记元素个数为 $X$，其均值为 $mu = K n / N$。超几何分布的中位数可以由均值精确控制。

#theorem[超几何中位数定理][
  设 $0 < N$，$K <= N$，$n <= N$，$m$ 为非负整数。若 $m N <= K n$，则
  $ "Pr"(m <= X) >= 1 / 2. $
]
#proof[
  每个超几何分布都可实现为某个泊松–二项分布，于是结论化为泊松–二项分布的中位数定理；后者由二项分布的中位数不等式，以及 Beta 分布的中位数不超过均值、不小于众数这两个不等式归纳得到。
]
条件 $m N <= K n$ 关于取整是尖锐的：$N = 5$、$K = 1$、$n = 2$、$m = 1$ 时该概率为 $2 / 5 < 1 / 2$。

#theorem[凸比较与超几何尾界][
  设 $E$ 为实向量空间，$S subset E$ 为凸集，$phi$ 为 $S$ 上的凸函数，$x_1, dots, x_N in S$。设 $pi$ 为 $lr(\{1, dots, N\})$ 上的均匀随机排列，$sigma_1, dots, sigma_n$ 为独立均匀的指标，则
  $ bb(E) phi(sum_(i=1)^n x_(pi(i))) <= bb(E) phi(sum_(i=1)^n x_(sigma_i)); $
  凹函数时不等号反向。特别地，对 $0 < M < N$、$p = M / N$、$0 < t$ 且 $p + t < 1$，
  $ "Pr"((p + t) n <= X) <= exp(- n D(p + t parallel p)), $
  其中 $D(q parallel p) = q log(q / p) + (1 - q) log((1 - q) / (1 - p))$；对一切 $t >= 0$ 还有次高斯界 $"Pr"((p + t) n <= X) <= exp(- 2 t^2 n)$。乘性 Chernoff 界及其变体给出 $delta in [0, 1]$ 时的上尾界 $exp(- mu delta^2 / 3)$ 与二次型下尾界。
]
#proof[
  固定其余指标，逐次把一个重复出现的指标换成未出现的指标，并用凸性把有放回抽样的项写成无放回抽样的项的凸组合；由此超几何分布的矩母函数被参数为 $n$、$p$ 的二项分布控制，再结合指数矩的 Markov 不等式与二元 Pinsker 不等式 $2 (q - p)^2 <= D(q parallel p)$ 即得。
]

#definition[多重超图多项式][
  设 $H$ 为顶点集 $V$ 上的有限多重超图，$w$ 为边权函数。定义
  $ f(x) = sum_(e in "E"(H)) w_e product_(v in e) x_v. $
  对顶点子集 $A$，部分多项式为 $f_A (x) = sum_(e supset.eq A) w_e product_(v in e without A) x_v$，它在参数为 $p$ 的独立 Bernoulli 采样下的期望为 $bb(E)_p [f_A] = sum_(e supset.eq A) w_e p^(abs(e without A))$。记 $mu_i = max_(abs(A) = i) bb(E)_p [f_A]$，$mu = max_(0 <= i <= abs(V)) mu_i$。
]

#theorem[超图多项式的集中不等式][
  对每个 $k$，存在只依赖 $k$ 的常数 $C, C' > 0$，使得对边大小不超过 $k$、权非负的多重超图 $H$ 与独立 Bernoulli 顶点采样，偏离量 $abs(f - bb(E) f)$ 的尾概率由 $mu$ 与各阶部分期望控制，其指数中 $lambda$ 的幂次为 $lambda^k$；把 $lambda^k$ 换成 $lambda^(k/2)$ 时结论不成立。
]
#proof[
  对 $L^q$ 矩作关于顶点的归纳，每一步用 Efron–Stein 不等式控制 $f$ 的正部增量，再由矩界与 Markov 不等式得到指数尾界。对均匀 $t$-子集采样，先用单调非负观测量对 Bernoulli 乘积期望之比不超过 $2$ 的比较把问题化回独立情形，并得到带 $(log n)^k$ 因子的上尾界；常数 $2$ 不能换成 $1$。
]

#theorem[矩阵 Bernstein 不等式][
  设 $Z_1, dots, Z_n$ 为独立、中心化、几乎必然对称的随机 $d times d$ 实矩阵，$norm(Z_i) <= b$，且 $V = sum_i bb(E) Z_i^2$ 半正定。则对 $s >= 0$，
  $ "Pr"(lambda_max(sum_i Z_i) >= s) <= d exp(- s^2 / (2 (norm(V) + b s / 3))), $
  两侧算子范数的界把 $d$ 换成 $2 d$。若以 $V$ 的内在维数 $op("tr")(V) / norm(V)$ 代替 $d$，则分别得到前置因子为 $2$ 与 $4$ 的无维数界。
]
#proof[
  由迭代的 Lieb 凹性，迹指数矩母函数被各因子矩母函数之积控制；再用 $op("tr")(exp(c V) - 1) <= (op("tr")(V) / norm(V)) (exp(c norm(V)) - 1)$ 与标量 Bernstein 矩母函数不等式，对参数优化后应用 Markov 不等式。
]

上述矩阵不等式有一系列变体。只假设单侧上界 $Z_i <= b$ 时结论仍成立，所得尾界只依赖 $b$、$norm(V)$ 与内在维数；对不放回抽样，借助迹指数矩母函数的 Hoeffding 型比较可得到同样的界。Oliveira 的形式允许矩阵不中心化，此时方差代理取 $sum_i bb(E) M_i^2$。对矩形矩阵，用 Girko 或 Jordan–Wielandt 的对称膨胀把算子范数化为最大特征值，前置因子为两个维数之和；对向量，膨胀平方的内在维数至多为 $2$，从而得到无维数的向量 Bernstein 界。借助有限维 Galerkin 压缩的范数逼近，结论可提升到可分实 Hilbert 空间上的自伴算子；通过实化可进一步处理复矩阵，并推出欧氏空间与 Hilbert 空间中样本协方差算子的集中不等式。若去掉有界性而只要求最大谱范数的 $psi_1$ 范数有限，则有带绝对常数的无界内在维数版本。对尾界作层蛋糕积分，还得到期望估计 $bb(E) norm(sum_i Z_i) <= sqrt(2 norm(V) log(2 d)) + b log(2 d) / 3$。

在 Lindeberg 型比较中，需要把示性函数光滑化。取五次 Hermite 阶梯函数 $q$，它在 $t <= 0$ 处为 $0$，在 $[0, 1]$ 上为 $10 t^3 - 15 t^4 + 6 t^5$，在 $t >= 1$ 处为 $1$。则 $q$ 二阶连续可微，$abs(q') <= 2$，$abs(q'') <= 6$，$q''$ 以 $60$ 为 Lipschitz 常数，三次 Taylor 余项不超过 $10 abs(h)^3$。对 $eta > 0$ 作缩放 $phi_(eta, t)(x) = q((t - x) / eta)$ 并取各坐标之积，可得偏导数界 $2 eta^(-1)$、$6 eta^(-2)$ 以及相应的多变量三次余项界。
