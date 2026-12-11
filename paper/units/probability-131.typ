== 高斯随机矩阵的范数、奇异值与谱积分

设 $G$ 为 $d times m$ 矩阵，其元素相互独立且均服从标准正态分布，称 $G$ 为标准高斯矩阵。给定实对称的 $k times k$ 矩阵 $A_1, dots, A_N$ 与独立的标准正态变量 $g_1, dots, g_N$，记 $S = sum_(i=1)^N g_i A_i$。对有限维实内积空间 $E$ 中的有界集 $U$，定义

#definition[高斯宽度][
  $ omega(U) = bb(E) lr([ sup_(u in U) chevron.l g, u chevron.r ]), $
  其中 $g$ 服从 $E$ 上的标准高斯分布，空集的高斯宽度取 $0$。
]

高斯宽度在取负、正数倍放大与包含关系下具有相应的对称性、齐次性与单调性，并可由 $sup_(u in U) norm(u)$ 与期望高斯范数的乘积控制。

比较原理是本节的基本工具。设 $X_(i j)$ 与 $Y_(i j)$ 是指标集 $I times J$ 上的中心化高斯族。

#theorem[Gordon 极小极大比较][
  若 $bb(E)[X_(i j)^2] = bb(E)[Y_(i j)^2]$，同一行内的增量满足
  $ bb(E)[(Y_(i j) - Y_(i j'))^2] <= bb(E)[(X_(i j) - X_(i j'))^2] $，
  而不同行之间相反，则
  $ bb(E)[inf_(i in I) sup_(j in J) X_(i j)] <= bb(E)[inf_(i in I) sup_(j in J) Y_(i j)] . $
]
#proof[用光滑函数逼近极小极大示性函数，在两族之间作插值并对插值参数求导；高斯分部积分把导数写成协方差之差，于是由假设得到单调性，再令光滑参数趋于零。]

尾概率形式、对单调函数的积分形式与指数矩形式均由此推出；只有一行或只有一列的特例给出 Slepian 引理，而等方差假设去掉后结论一般不成立。

以 $a_M = bb(E)[norm(h)]$ 记 $bb(R)^M$ 中标准高斯向量 $h$ 的期望范数，则 $a_M >= sqrt(M - 1/2)$。

#theorem[Gordon 逃出网格][
  设 $S$ 为 $bb(R)^n$ 中单位球面的非空子集，$G$ 为 $M times n$ 标准高斯矩阵，$t <= a_M - omega(S)$。则
  $ bb(P)(exists u in S, norm(G u) <= t) <= exp(-(a_M - omega(S) - t)^2 / 2) . $
]
#proof[先用 Gordon 比较把 $inf_(u in S) norm(G u)$ 的期望下界化为 $a_M - omega(S)$，再用高斯 Lipschitz 集中把期望界提升为尾概率界。]

特别地，当 $omega(S) <= a_M$ 时，$"ker" G^T$ 与 $S$ 相交的概率不超过 $exp(-(a_M - omega(S))^2 / 2)$。

#theorem[标准高斯矩阵的奇异值集中][
  设 $1 <= m <= d$，$G$ 为 $d times m$ 标准高斯矩阵，$t >= 0$。则
  $ bb(P)(sigma_"min"(G) < sqrt(d) - sqrt(m) - t " 或 " norm(G) > sqrt(d) + sqrt(m) + t) <= 2 exp(-t^2 / 2) . $
]
把 $G$ 换成 $G / sqrt(m)$ 即得尺度为 $sqrt(d / m) plus.minus 1$ 的相应界。借助单位球面上的 $1/4$-网与对称二次型的极化不等式，同样的方法给出高斯子空间嵌入：线性子空间中的所有向量同时保持平方范数的相对误差不超过 $epsilon$，其概率至少为 $1 - 2 exp(-c epsilon^2 d)$，$c$ 为绝对常数。特别地，列数不超过行数的标准高斯矩阵几乎必然列满秩。

#theorem[高斯矩阵级数的算子范数期望界][
  设 $A_1, dots, A_N$ 为 $k times k$ 实对称矩阵，$S = sum_(i=1)^N g_i A_i$，其中 $g_i$ 独立且服从标准正态分布。则
  $ bb(E)[norm(S)] <= 5 sqrt(norm(sum_(i=1)^N A_i^2)) sqrt(log (max 2 k)) . $
]
#proof[先用高斯分部积分展开偶数次迹矩，得到 $bb(E)[op("tr")(S^(2p))] <= (2p)^p k norm(sum_(i=1)^N A_i^2)^p$；再由 $norm(M)^(2p) <= op("tr")(M^(2p))$ 与 Chebyshev 不等式并优化 $p$。]

方差代理上的平方根不可省略，对数因子也必须修正为 $log(max 2 k)$，否则 $k = 1$ 时界退化为零。

对非齐次对称高斯矩阵 $X_(i j) = b_(i j) g_(i j)$，记 $sigma = max_i sqrt(sum_j b_(i j)^2)$，$sigma_* = max_(i j) abs(b_(i j))$。则 $bb(E)[norm(X)]$ 由 $sigma$ 与 $sigma_* sqrt(log k)$ 控制，且谱范数集中在其期望附近：
$ bb(P)(norm(X) >= bb(E)[norm(X)] + s) <= exp(-s^2 / (4 sigma_*^2)) . $
高斯正交系综的矩阵元素在对角上方差为 $2$、非对角上方差为 $1$，奇数次矩为零，并满足 $bb(E)[norm(W)^(2p)] <= (2 sqrt(M) + 4 sqrt(p))^(2p)$。对标准逆 Wishart 矩阵 $B$，当 $p + 3 < n$ 时有 $bb(E)[B_(i i)^2] = 1 / ((n - p - 1)(n - p - 3))$，不同对角元的协方差与迹的方差也有精确的有理表达式。

谱积分方面，Girko 厄米化把 $m times n$ 矩阵 $A$ 变为分块矩阵 $mat(delim: "(", 0, A; A^*, 0)$。它的特征值关于取负对称，偶次幂的迹为 $2 op("tr")((A A^*)^k)$，且当 $z$ 远离实轴时其 Stieltjes 变换满足 $m(z) = z m_(A^* A)(z^2)$；把经验谱测度沿 $x mapsto x^2$ 推前即得 Gram 矩阵的谱测度。对厄米矩阵，Weyl 积分公式把酉不变观测量在矩阵坐标下的积分化为特征值上的积分，其密度含 Vandermonde 平方 $product_(i<j) (lambda_i - lambda_j)^2$。Haar 分布的正交矩阵的一列，其平方元素服从参数全为 $1/2$ 的 Dirichlet 分布，酉矩阵的对应参数全为 $1$；正交共轭对角矩阵的前 $k$ 阶主子式的期望为 $e_k(d) / binom(n, k)$，其中 $e_k$ 为 $k$ 次初等对称和，Newton 不等式给出 $e_k / binom(n, k)$ 的对数凹性。作为 Dyson 常数项公式的推论，

#example[环面行列式积分][
  对单位圆上的归一化 Haar 测度，
  $ integral_(theta in bb(T)^M) product_(i<j) abs(e^(i theta_j) - e^(i theta_i))^(2k) dif theta = (M k)! / (k!)^M . $
]
