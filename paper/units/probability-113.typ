== 矩矩阵、指数型矩界与矩问题

设 $(Omega, P)$ 为概率空间，$bb(E)$ 表示期望。先固定二阶矩的矩阵记号：设 $X$ 与 $Y$ 分别为取值于 $bb(R)^d$ 与 $bb(R)^m$ 的平方可积随机向量。

#definition[二阶矩矩阵与互协方差矩阵][
  原始二阶矩矩阵由 $S(X)_(i j) = integral_Omega X_i X_j dif P$ 给出；$X$ 与 $Y$ 的互二阶矩矩阵为 $S(X, Y)_(i j) = integral_Omega X_i Y_j dif P$，互协方差矩阵为 $"Cov"(X, Y)_(i j) = "Cov"(X_i, Y_j)$。对子 $sigma$-代数 $cal(F)$，条件协方差矩阵逐点定义为
  $ "Cov"(X, Y | cal(F))_(i j) = bb(E)[(X_i - bb(E)[X_i | cal(F)])(Y_j - bb(E)[Y_j | cal(F)]) | cal(F)] $。
]

#theorem[平行轴公式与全协方差公式][
  对平方可积的 $X$ 与 $Y$，有
  $ S(X, Y) = "Cov"(X, Y) + bb(E)[X] bb(E)[Y]^T $。
  若 $cal(F)$ 为子 $sigma$-代数，则
  $ "Cov"(X) = bb(E)["Cov"(X | cal(F))] + "Cov"(bb(E)[X | cal(F)]) $，
  并且 $"Cov"(X) - "Cov"(bb(E)[X | cal(F)])$ 半正定。
]

#proof[把 $X$ 与 $Y$ 各自写成“均值加中心化”后展开积分即得第一式。第二式对条件协方差矩阵取期望，再用条件期望与零条件均值变量之间的正交性；最后的半正定性是前两项之差在 Loewner 序下的表达。]

二阶矩矩阵总是半正定的，互二阶矩矩阵服从矩阵型 Cauchy–Schwarz 不等式；这些性质在线性变换、直积与条件化下封闭。方差演算中还有两条常用结论：均方误差围绕任意确定性目标 $c$ 的偏差–方差分解，以及有限个平方可积变量之和的标准差次可加性；后者不需要独立性，并立即给出线性组合方差的统一上界。

指数型矩把二阶矩理论延伸到高阶。若 $bb(E)[exp(t X)] <= exp(c t^2 / 2)$ 对一切 $t$ 成立，则称 $X$ 为 $c$-次高斯变量。

#theorem[次高斯与次指数矩界][
  设 $X$ 为 $c$-次高斯随机变量，$c >= 0$。则对任意 $p > 0$，
  $ integral_Omega abs(X)^p dif P <= 2 (2 c)^(p / 2) Gamma(p / 2 + 1) $；
  特别地，对整数 $k >= 1$ 有 $ integral_Omega X^(2 k) dif P <= 2 (2 c)^k k! $。若 $X in L^(psi_1)$，则对 $m >= 1$，
  $ norm(X)_(L^m) <= 3 m norm(X)_(psi_1) $。
]

#proof[由矩母函数界得到次高斯尾部界，再作层蛋糕积分即得 Gamma 函数界；偶数阶情形把指数函数展开后逐项积分。$psi_1$ 的情形由 $bb(E)[exp(abs(X) / norm(X)_(psi_1))] <= 2$ 展开并估计阶乘得到。]

更一般的框架是 Kozachenko–Ostrovsky 的 $B(phi)$ 空间：设 $phi$ 为对称区间上的偶凸函数，$B(phi)$ 半范数是使 $bb(E)[exp(lambda X)] <= exp(phi(lambda tau))$ 对定义域内一切 $lambda$ 成立的最小 $tau$。取 $phi(lambda) = lambda^2 / 2$ 即回到次高斯情形。若 $x |-> phi(sqrt(x))$ 在非负定义域上凸，则独立和满足勾股不等式
$ norm(sum_(i in s) X_i)_(B(phi))^2 <= sum_(i in s) norm(X_i)_(B(phi))^2 $，
并且由共轭函数可得单侧 Chernoff 尾部界。

#theorem[Rosenthal 不等式][
  设 $(X_i)_(i in s)$ 是概率空间上相互独立、中心化且属于 $L^p$ 的有限族，$p >= 2$。则存在绝对常数 $K$ 使
  $ norm(sum_(i in s) X_i)_(L^p) <= K (p / log p) max(norm(sum_(i in s) X_i)_(L^2), (sum_(i in s) norm(X_i)_(L^p)^p)^(1 / p)) $。
  若各 $X_i$ 对称，则可取显式常数 $7.35$，同时有常数为 $1$ 的反向不等式。
]

#proof[当 $p = 2$ 时，由独立性与中心化得到勾股恒等式，此时常数恰为 $1$。一般情形把和按二阶项与 $p$ 阶项分解，分别控制两部分的 $L^p$ 范数，再优化截断水平；对称情形可利用符号不变性作更精细的估计。]

#theorem[Hamburger 矩问题的 Hankel 刻画][
  设 $s : bb(N) -> bb(R)$，$H_n(s) = (s_(i + j))_(i, j < n)$。则 $s$ 可由 $bb(R)$ 上的有限 Borel 测度表示，当且仅当下列二者之一成立：对一切 $n >= 1$ 有 $op("det") H_n(s) > 0$；或存在 $k$，使 $op("det") H_n(s) > 0$ 对 $1 <= n <= k$ 成立而对 $n > k$ 恒为零。第一种情形恰对应支撑无限的表示测度，第二种情形恰对应支撑含 $k$ 个点的表示测度，且此时表示测度唯一。
]

#proof[表示测度给出多项式空间上的 Gram 矩阵，故各阶主子式非负，其严格正性与支撑点的个数由该矩阵的秩刻画。反方向对每个有限阶使用截断矩定理与 Carathéodory–Tchakaloff 的有限支撑化，再取极限拼接。]

Stieltjes 侧有连分式刻画：$s$ 可由 $[0, infinity)$ 上的有限 Borel 测度表示，当且仅当其矩级数等于 $c$ 乘以一个系数非负的 S-连分式。记其系数为 $(alpha_k)$，Stieltjes 参数由 $c_0 = 1$、$c_(k+1) = (alpha_k c_k)^(-1)$ 递归给出；若 $sum_k c_k$ 发散则表示测度唯一；反之，矩问题不定时参数必可和，并且此时存在一个支撑在 $[xi, infinity)$（$xi > 0$）内的表示测度。

截断矩问题同样有完整的判别：阶 $n$ 的实数列可实现为某个概率测度的前 $n$ 阶矩，当且仅当它可扩张为使 $H_(floor(n / 2) + 2)$ 半正定的序列；在紧区间 $[a, b]$ 上，条件是矩矩阵 $M_d(mu; 1)$ 与局部化矩阵 $M_(d - 1)(mu; (X - a)(b - X))$ 同时半正定。另一个方向的唯一性由截断一阶矩给出：两个概率测度若在所有正测度的上射线上条件均值相同，则彼此相等，下射线与紧区间的情形类似。

#example[单位球面均匀测度的坐标矩][
  在 $bb(R)^d$ 的单位球面均匀测度 $sigma$ 下，
  $ integral u_i^2 dif sigma = 1 / d $，$ integral u_i^4 dif sigma = 3 / (d (d + 2)) $，
  不同坐标的混合四阶矩为 $ integral u_i^2 u_j^2 dif sigma = 1 / (d (d + 2)) $。若 $bb(R)^d$ 上的概率测度具有径向密度，则单位方向与范数平方相互独立，且方向服从球面均匀测度。
]

最后记录几处与矩有关的常用事实。矩母函数在任意非空开区间上有限且相等，即足以决定分布，这一结论不要求该区间含 $0$。对有限样本，Student 的 $t$ 统计量与自归一化和 $T$ 满足 Efron 恒等式
$ t = T sqrt((n - 1) / (n - T^2)) $，
其中 $n$ 为样本量；对单峰分布，Vysochanskij–Petunin 不等式给出偏离均值的概率界。总变差距离控制积分之差，因而也控制有界函数与可积函数之间的协方差；独立和的矩则另有 Rio 的鞅差分不等式与非线性 Marcinkiewicz–Zygmund 不等式。
