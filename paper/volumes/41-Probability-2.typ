#import "/paper/lib/preamble.typ": *
#let unit-label = "概率论"
#set document(title: "概率论（2/4）——Probability", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[概率论（2/4）]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Probability]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[60 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 若干分布族：Pearson IV、相位型、Poisson–二项极值、$k$ 阶 Poisson 与幂级数分布

半直线上的 Laplace–Stieltjes 变换是贯穿本节的工具。设 $mu$ 为 $bb(R)$ 上的 Borel 测度，记
$ L_mu(s) = integral_([0, infinity)) e^(-s t) dif mu(t), quad L_(mu, n)(s) = integral_([0, infinity)) t^n e^(-s t) dif mu(t). $
当 $mu$ 有限时，对 $s > 0$ 有 $t^n e^(-s t) <= n! (2 / s)^n$，故这些积分有限，$L_mu$ 在 $[0, infinity)$ 上连续并可逐阶求导：
$ (upright(d)^n) / (upright(d) s^n) L_mu(s) = (-1)^n L_(mu, n)(s). $
若 $mu$ 是支撑在 $[0, infinity)$ 上的概率测度且在正半轴上有正质量，则 $L_mu$ 严格递减，$L_mu(s) < 1$，且在 $0$ 处的右斜率为 $- integral t dif mu(t)$。Dirac 测度、指数分布、Erlang 分布与有限超指数混合的变换都有显式式，例如 $e^(-s a)$、$r / (s + r)$ 与 $(theta / (s + theta))^k$。

#theorem[Takács 特征根][设 $mu$ 为支撑在 $[0, infinity)$ 上的概率测度，恒等函数可积，$r > 0$。若 $r integral t dif mu(t) > 1$，则方程 $L_mu(r (1 - sigma)) = sigma$ 在 $(0, 1)$ 内有唯一解 $sigma^*$，迭代 $sigma_0 = 0$、$sigma_(k+1) = L_mu(r (1 - sigma_k))$ 严格递增并收敛于它；若 $r integral t dif mu(t) <= 1$，则该方程在 $(0, 1)$ 内无解。]

#proof[映射 $sigma |-> L_mu(r (1 - sigma))$ 递增，在 $0$ 处取值 $1$，在 $1$ 处取值 $L_mu(r) < 1$，由严格单调性得不动点的存在唯一；迭代的收敛性由归纳法给出，而阈值的尖锐性来自 $0^+$ 处的斜率。]

有限状态连续时间相位型分布由暂态集上的初始概率向量 $alpha$ 与次生成元 $T$ 给出：$T$ 是可逆的 Metzler 矩阵，各行和 $sum_j T_(i j) <= 0$，吸收率为 $t_0 (i) = - sum_j T_(i j)$。其生存函数与密度分别为
$ bar(F)(t) = sum_(i, j) alpha_i (e^(t T))_(i j), quad f(t) = sum_(i, j) alpha_i (e^(t T))_(i j) t_0 (j), $
二者确定 $bb(R)$ 上的概率测度，且吸收必然发生。矩阵的可逆性不可省：零矩阵是 Metzler 矩阵且行和非正，却不是次生成元。

#theorem[相位型律的变换][对 $s >= 0$ 有
$ L_mu(s) = sum_(i, j) alpha_i ((s I - T)^(-1))_(i j) t_0 (j), $
而对 $s > 0$ 与 $n in bb(N)$ 有
$ L_(mu, n)(s) = n! sum_(i, j) alpha_i ((s I - T)^(-(n + 1)))_(i j) t_0 (j). $]

#proof[把吸收态并入 $T$ 得到保守生成元，其指数的暂态块即 $e^(t T)$；对密度逐项积分并展开指数函数，再关于 $s$ 求导即得高阶公式。]

设 $a > 1 / 2$、$s in bb(R)$。常数 $c(a, s) = 4^(a - 1) abs("Gamma"(a - (s / 2) i))^2 / (pi "Gamma"(2 a - 1))$ 使核 $e^(s "arctan" x) / (1 + x^2)^a$ 在 $bb(R)$ 上积分为 $1$，于是 $p(x) = c(a, s) e^(s "arctan" x) / (1 + x^2)^a$ 是标准化 Pearson IV 分布的密度。

#theorem[Pearson IV 分布的矩与形状][当 $a > 1$ 时均值为 $s / (2 (a - 1))$，当 $a > 3 / 2$ 时方差为 $(s^2 + 4 (a - 1)^2) / (4 (a - 1)^2 (2 a - 3))$。记 $m = s / (2 a)$、$D = sqrt(1 + m^2)$，则密度在唯一众数 $m$ 处取全局最大，在 $[m - D, m + D]$ 上对数凹，在 $[m + D, infinity)$ 上对数凸。]

关于原点的反射把偏度参数 $s$ 变为 $-s$；当 $s = 0$ 时该分布是自由度 $2 a - 1$ 的 Student-$t$ 分布按 $1 / sqrt(2 a - 1)$ 缩放。经 $y = "arctan" x$ 变换后密度成为 $c(a, s) e^(s y) (cos y)^(2 (a - 1))$，支撑在 $[- pi / 2, pi / 2]$ 上；当 $a >= 1$ 时它对数凹，且方差有上下界。特别地，$a = 1$ 给出偏斜 Cauchy 分布，其分位函数有显式式，因而可由均匀随机数经正切函数精确模拟。

设 $n$ 次独立 Bernoulli 试验的成功概率为 $p_i$，总和 $S = sum_i p_i$。固定两个坐标而保持其和不变，下尾概率对这两个参数是双线性的，因此给定总和时极小化者必为两点型：除去若干个概率为 $1$ 的试验外，其余试验取同一概率。

#theorem[Hoeffding 的两点极小化定理][设阈值 $k < n$。若 $0 < S < k + 1$，则存在 $s <= n - k - 1$，使 $r = S / (n - s)$，且任意总和为 $S$ 的配置在 $k$ 处的下尾概率不小于二项律 $"Bin"(n - s, r)$ 的下尾概率；若 $S <= k$，则等概率配置 $r = S / n$ 即为极小化者。当 $k + 1 <= S <= n$ 时下尾概率可以为零。]

#proof[两点变分公式表明下尾概率在固定总和的线段上于端点取极小，故极小化者在每个内部坐标上取常值；剔除概率为 $1$ 的试验后即化为二项律，剩余情形由对称性得到。]

下界也可写成正则化不完全 Beta 函数 $1 - I_r (k + 1, n - k)$ 的形式，并且对每个容许的 $s$ 都能达到。界是尖锐的：$n = 2$、$k = 0$、$S = 1 / 2$ 时配置 $(0, 1 / 2)$ 给出 $1 / 2$，严格小于等概率情形；$n = 2$、$k = 1$、$S = 3 / 2$ 时 $"Bin"(2, 3 / 4)$ 给出 $7 / 16$，小于边界配置 $(1 / 2, 1)$ 的 $1 / 2$。

$k$ 阶 Poisson 律 $P_(k, r)$ 是强度为 $k r$、跳跃分布为 ${1, dots, k}$ 上均匀分布的复合 Poisson 律，等价于 $k$ 个独立 Poisson 随机变量按权重 $1, dots, k$ 求和的分布。当 $k = 0$ 或 $r = 0$ 时它退化为 $0$ 处的 Dirac 测度，$k = 1$ 时即通常的 Poisson 律，同阶卷积使强度相加。其概率母函数为 $exp(r sum_(j = 1)^k (t^j - 1))$，均值为 $k (k + 1) r / 2$，方差为 $k (k + 1) (2 k + 1) r / 6$；因此当 $k >= 2$ 且 $r > 0$ 时它严格过离散，从而与任何普通 Poisson 律都不同。

#theorem[$k$ 阶 Poisson 律的质量公式][对 $n >= 1$ 有
$ n P_(k, r)({n}) = r sum_(j = 1)^("min"(k, n)) j P_(k, r)({n - j}), quad P_(k, r)({0}) = e^(-k r). $
若令 $q_(k, 0) = 1$、$q_(k, n+1) = (X / (n + 1)) sum_(j = 1)^("min"(k, n+1)) j q_(k, n+1-j)$，则 $P_(k, r)({n}) = e^(-k r) q_(k, n)(r)$；这些多项式的系数非负、次数恰为 $n$，其显式式由 Kostadinova–Minkova 公式按长度 $k + 1$ 的块交错给出，$k = 2$ 时化为单重求和。]

#proof[递推来自对概率母函数逐项求导，多项式递推是它的缩放形式；块分解则由带权分拆的稳定化性质得到。]

累积质量 $r |-> P_(k, r)([0, nu])$ 对 $r$ 连续、严格递减并趋于 $0$，故存在唯一阈值 $lambda_(k, nu)$ 使其等于 $1 / 2$。下中位数不超过 $nu$ 当且仅当 $r <= lambda_(k, nu)$，阈值严格递增并趋于无穷，且 $lambda_(k, 0) = ("log" 2) / k$。众数则呈现非相邻跳变：对 $k = 2$，$r < sqrt(3) - 1$ 时唯一众数为 $0$，$r = sqrt(3) - 1$ 时众数集为 ${0, 2}$，其后直到 $r = 1$ 唯一众数为 $2$。

#definition[幂级数分布][设 $a_k >= 0$，$y > 0$，$w(y) = sum_(k = 0)^infinity a_k y^k$ 收敛且 $w(y) > 0$。则 $P_y ({k}) = a_k y^k / w(y)$ 定义 $bb(N)$ 上的概率测度，称为幂级数分布。]

其概率母函数为 $w(y z) / w(y)$，矩母函数为 $w(y e^z) / w(y)$，$m$ 阶原点矩为 $(sum_k k^m a_k y^k) / w(y)$，均值为 $mu(y) = y w'(y) / w(y)$，方差为 $y mu'(y)$。在非退化情形（至少两个系数严格为正）下方差严格为正且 $mu$ 严格递增，于是可将 $mu$ 反解为 $y = y(x)$，其导数为正。令方差函数为 $v(x) = y(x) / y'(x)$，则原点矩、中心矩与累积量满足微分递推 $alpha_(m+1) = x alpha_m + v alpha_m'$、$mu_(m+1) = m v mu_(m-1) + v mu_m'$ 与 $chi_(m+1) = v chi_m'$，概率母函数与矩母函数满足相应的偏微分方程。经典族分别给出 $v(x) = x (1 - x)$（Bernoulli）、$v(x) = x$（Poisson）与 $v(x) = x (1 + x)$（几何分布）。

== 标准正态、选择正态与对称化 Dirichlet 分布

记 $phi(x) = (2 pi)^(-1/2) e^(-x^2/2)$ 为标准正态密度，$Phi$ 为其分布函数，$bar(Phi) = 1 - Phi$ 为生存函数，$h = phi / bar(Phi)$ 为危险率。密度 $phi$ 为偶函数，在正半轴上严格递减；$Phi$ 严格递增，值域为 $(0, 1)$，满足 $Phi(-x) = 1 - Phi(x)$ 与 $Phi' = phi$。分位数函数 $Phi^(-1)$ 连续且可微，$(Phi^(-1))'(p) = 1 / phi(Phi^(-1)(p))$。危险率满足 $h' = h(h - x) > 0$、$h'' > 0$，且 $h(x) > x$，$h(x) < x + x^(-1)$（$x > 0$）。尾函数有双侧界：当 $x > 0$ 时
$ frac(x, x^2 + 1) phi(x) < bar(Phi)(x) < frac(phi(x), x) $
对 $x >= 0$ 还有更精细的 Komatsu 界
$ frac(2 phi(x), sqrt(x^2 + 4) + x) <= bar(Phi)(x) <= frac(2 phi(x), sqrt(x^2 + 2) + x) $
其中上界要求 $x >= 0$。

设 $W tilde.eq N(mu, sigma^2)$。校正正态分布是 $W$ 在映射 $x |-> max(x, 0)$ 下的像测度。

#theorem[校正正态的一阶矩][
若 $sigma > 0$，则
$ bb(E)[max(W, 0)] = sigma phi(mu / sigma) + mu Phi(mu / sigma) $
且 $max(W, 0)$ 的方差有闭式表达；当 $sigma = 0$ 时 $bb(E)[max(W, 0)] = max(mu, 0)$，上式在 $sigma -> 0^+$ 时收敛到该值。
]
#proof[以 $W = mu + sigma Z$ 化归为标准正态的截断矩，并对指数因子分部积分。]

多元高斯向量 $W tilde.eq N(mu, S)$ 的任意一对坐标的交叉矩 $bb(E)[max(W_i, 0) max(W_j, 0)]$ 及相应协方差也有闭式表达，退化情形另行处理。

设 $P$ 是 $(theta, z)$ 的联合分布，$cal(C)$ 为可测约束区域，选择分布 $[theta | z in cal(C)]$ 是给定 $z in cal(C)$ 时 $theta$ 的条件律。它在选择事件概率为零时为零测度，在 $cal(C)$ 为全空间时退化为边际分布。

#definition[选择正态分布][
设 $(z, theta)$ 在 $bb(R)^iota times bb(R)^kappa$ 上服从联合多元高斯分布，均值为 $(mu_z, mu_theta)$，协方差为分块矩阵
$ mat(delim: "(", S_z, S_(z theta); S_(z theta)^T, S_theta) $
则 $[theta | z in cal(C)]$ 称为选择正态分布，记作 $op("SLCT-N")(mu_z, mu_theta, S_z, S_theta, S_(z theta), cal(C))$。
]

当联合协方差半正定、$cal(C)$ 可测且高斯概率 $bar(Phi)_n(cal(C); mu_z, S_z) > 0$ 时，它是概率测度；若 $S_theta succ 0$，它有关于 Lebesgue 测度的密度。其矩母函数有闭式表达，且方向指数矩唯一决定该分布。它对线性变换、与独立高斯向量的相加以及线性高斯重加权封闭。

#theorem[选择正态的均值与协方差][
设联合协方差半正定，$S_z succ 0$，$bar(Phi)_n(cal(C); mu_z, S_z) > 0$。令 $V_0^*$ 为 $N_n(0, S_z)$ 截断到 $cal(C) - mu_z$ 的分布，则
$ bb(E)[theta | z in cal(C)] = mu_theta + S_(z theta)^T S_z^(-1) bb(E)[V_0^*] $
且
$ op("Var")(theta | z in cal(C)) = S_theta - S_(z theta)^T S_z^(-1) (S_z - op("Var")(V_0^*)) S_z^(-1) S_(z theta) $
]
#proof[对 $theta$ 关于 $z$ 作高斯回归分解，残差与 $z$ 独立；截断只作用于 $z$，故条件律可表示为截断高斯 $V_0^*$ 与独立残差之和，再计算一、二阶矩。]

有限支撑的符号分布是 $X$ 上系数属于交换环 $R$、总和为 $1$ 的权重函数，不要求非负。它对点质量、推前、Kleisli 复合与张量积封闭，构成交换仿射单子并包含通常的离散概率分布，但在每个非平凡环上都不是强仿射的。给定先验 $pi$ 与信道 $c$，贝叶斯逆由两种配对联合分布相等来刻画，并在边际 $m(y) = sum_x pi(x) c(x, y)$ 非零时由 $d(y)(x) = pi(x) c(x, y) / m(y)$ 给出。开标准单纯形上有与图卡无关的参考测度，总质量为 $(abs(iota) - 1)!^(-1)$，Dirichlet 测度关于它有密度，且
$ integral_(Delta^iota) product_i r_i^(k_i) dif r = (product_i k_i!) / (sum_i k_i + abs(iota) - 1)! $
关于它积分为 $1$ 的可积函数给出单纯形上的连续符号密度与相应符号测度。

#definition[对称化 Dirichlet 分布][
设 $iota$ 为有限指标集，$alpha : iota -> bb(R)$。取相互独立的 Rademacher 符号 $S_i$ 与 Dirichlet 向量 $(P_i)$，令 $U_i = S_i sqrt(P_i)$，其分布记为 $cal("SD")(alpha)$。又设 $R tilde.eq mu_R$ 与 $U$ 独立，则 $R U$ 的分布称为广义对称化 Dirichlet 分布，记为 $cal("GSD")(alpha, mu_R)$。
]

$cal("SD")(alpha)$ 是概率测度当且仅当 $iota$ 非空且所有 $alpha_i > 0$，否则为零测度；它几乎必然落在单位球面上，坐标平方恢复 Dirichlet 分布，且在逐坐标变号下不变。对 $cal("GSD")$，$norm(R U)^2$ 的分布即 $R^2$ 的分布；当 $mu_R$ 几乎必然非负时，$norm(R U)$ 恢复 $mu_R$；径向重加权对应于按 $x |-> g(norm(x))$ 重加权。删去任一坐标 $i_0$ 后，$cal("SD")(alpha)$ 在单位球内的图卡密度为
$ frac(Gamma(sum_i alpha_i), product_i Gamma(alpha_i)) (1 - sum_(j != i_0) u_j^2)^(alpha_(i_0) - 1) product_(j != i_0) abs(u_j)^(2 alpha_j - 1) $
而 $cal("GSD")(alpha, mu_R)$ 有密度 $g(norm(x)^2) product_i abs(x_i)^(2 alpha_i - 1)$ 当且仅当 $mu_R$ 有径向密度 $2 (product_i Gamma(alpha_i) / Gamma(sum_i alpha_i)) g(r^2) r^(2 sum_i alpha_i - 1)$。

#theorem[标准 Kotz I 型分布的分解][
设 $iota$ 非空且 $alpha_i > 0$。取径向律为 $sqrt(Gamma(sum_i alpha_i, 1/2))$ 的广义对称化 Dirichlet 分布称为标准 Kotz I 型分布；它等于形状为 $alpha_i$ 的独立对称根 Gamma 分布的乘积，各坐标平方服从 $Gamma(alpha_i, 1/2)$。特别地，$alpha equiv 1/2$ 时它是独立标准正态的乘积，而 $cal("SD")(1/2)$ 是单位球面上均匀测度的坐标像。
]
#proof[把 Dirichlet 向量表示为独立 Gamma 变量的归一化，则归一化向量与径向变量独立，各坐标化为独立的根 Gamma 变量。]

对称根 Gamma 分布是 $S sqrt(G)$ 的分布，其中 $S$ 为 Rademacher 符号，$G tilde.eq Gamma(a, 1/2)$，其密度为 $2^(-a) Gamma(a)^(-1) abs(x)^(2 a - 1) e^(-x^2/2)$，在 $a = 1/2$ 时即为标准正态。Dirichlet 向量的块限制分解为独立的 Beta 变量与余块向量；因此 $cal("GSD")(alpha, mu_R)$ 限制到 $I$ 仍为广义对称化 Dirichlet 分布，其径向律为 $R sqrt(B)$ 的分布，其中 $B tilde.eq Beta(sum_(i in I) alpha_i, sum_(i in.not I) alpha_i)$，且在 $mu_R$ 支撑于正半轴时有显式密度；单个坐标平方的边际为 $R^2 B$，$B tilde.eq Beta(alpha_(i_0), sum_(i != i_0) alpha_i)$。线性变换 $A^T X$ 的密度由变量替换给出，$alpha equiv 1/2$ 时退化为协方差 $A^T A$ 的中心高斯密度。

瑞利衰落部分在复数域上进行。中心各向同性的适当复高斯向量 $h tilde.eq cal("CN")(0, v I_N)$ 的范数平方服从 $op("Erlang")(N, v^(-1))$，标量情形的模平方服从指数分布，且该律在酉变换下不变。其中 $op("Erlang")(0, r)$ 为点质量，$op("Erlang")(n, r) = Gamma(n, r)$（$n >= 1$）；同速率的独立 Erlang 变量之和仍为 Erlang 变量，其分布函数为 $1 - e^(-psi y) sum_(m < n) (psi y)^m / m!$。

#theorem[最大比传输的 Householder 分解][
设 $h_1 tilde.eq cal("CN")(0, v_1 I_(n+1))$ 与 $h_2 tilde.eq cal("CN")(0, v_2 I_(n+1))$ 独立，$v_1, v_2 > 0$。令
$ Y = frac(abs(lr(chevron.l h_1, h_2 chevron.r))^2, norm(h_1)^2), quad R_perp = norm(h_2)^2 - Y, quad S_1 = norm(h_1)^2 $
则 $Y$、$R_perp$、$S_1$ 相互独立，且
$ Y tilde.eq op("Exp")(v_2^(-1)), quad R_perp tilde.eq op("Erlang")(n, v_2^(-1)), quad S_1 tilde.eq Gamma(n + 1, v_1^(-1)) $
]
#proof[取单位范数的最大比传输波束形成向量 $hat(h_1)$，并构造酉 Householder 矩阵把第一个标准基向量 $e_0$ 映为 $hat(h_1)$。由酉不变性，$h_2$ 在该基下的坐标仍为独立同分布的复高斯变量，故投影增益为一个坐标的模平方，正交余量为其余 $n$ 个坐标的模平方之和。]

Erlang 分布函数还给出阈值事件的闭式：指数变量与独立 Erlang 变量的阈值概率可写成有限和，而
$ integral_0^infinity (1 - e^(-psi_1 c y) sum_(m <= n) (psi_1 c y)^m / m!) psi_2 e^(-psi_2 y) dif y = (frac(psi_1 c, psi_1 c + psi_2))^(n + 1) $
而移位倒数情形的积分归结为修正 Bessel 函数：
$ integral_0^infinity t^(-n) e^(-(a t + b / t)) dif t = 2 (b / a)^((1 - n) / 2) K_(n - 1)(2 sqrt(a b)) $

== 均匀间距、单峰律与双侧指数族

设 $U_1, dots, U_n$ 是独立的标准均匀随机变量。把它们按大小排列并在两端补上 $0$ 与 $1$，得到 $0 = U_(0) <= U_(1) <= dots <= U_(n+1) = 1$；差 $D_i = U_(i+1) - U_(i)$（$0 <= i <= n$）称为均匀间距，其最小值与最大值分别记为 $D_min$ 与 $D_max$。仅由样本点本身构成的相邻间隔的最小值称为最小内间距，它不小于 $D_min$；两种最小间距在加入新的样本点时都不会增大。

#theorem[最小间距的生存律与最大间距的尾界][设 $n >= 1$ 且 $0 <= t <= 1/(n+1)$，则 $P(D_min >= t) = (1 - (n+1) t)^n$。对任意 $t > 0$，有 $P(D_max >= t) <= ceil(2/t) e^(- n t / 2)$。]
#proof[第一个等式来自把各点向左平移 $t$ 后，在长度为 $1 - (n+1) t$ 的区间内重新取 $n$ 个均匀点；尾界则把区间分成长度约为 $t/2$ 的小段，并对落入同一段的点对作并集估计。]

因此，对任意 $eta > 0$，$n^(2+eta) D_min$ 依概率趋于 $+infinity$，且对嵌套的独立均匀序列几乎必然发散；而对任意 $delta > 0$，$n^(1-delta) D_max$ 依概率趋于 $0$。上述结论可推广到密度被常数 $C$ 控制的分布：若 $X, Y$ 独立，则 $P(abs(X - Y) <= t) <= 2 C t$；对 $n$ 个独立样本，最小内间距不超过 $t$ 的概率至多为 $C n (n-1) t$，均匀间距的相应估计类似，故同样得到 $n^(2+eta)$ 倍的尺度发散。

#definition[单峰概率密度][设 $f : bb(R) -> bb(R)$，$m in bb(R)$。称 $f$ 是众数为 $m$ 的单峰概率密度，若 $f >= 0$，$f$ 关于勒贝格测度可积且 $integral f = 1$，并且 $f$ 在 $(-infinity, m]$ 上单调不减、在 $[m, infinity)$ 上单调不增。若此外 $m = 0$ 且 $f(-x) = f(x)$，则称 $f$ 为对称单峰概率密度。]

单峰密度的闭超水平集都是区间，故 $f$ 是 Borel 可测的；它以 $f(m)$ 为全局最大值且处处不超过 $f(m)$，$f(m) > 0$，并且平方可积。以单峰密度为密度的测度是无原子的概率测度。非退化仿射变换把众数为 $m$ 的单峰密度变为众数为 $a + b m$ 的单峰密度 $y |-> abs(b)^(-1) f((y - a)/b)$。指数密度、均匀密度与高斯密度都是单峰的，中心高斯密度还是对称单峰的；而两个等权高斯密度的凸混合不是任何众数下的单峰密度。

#theorem[Hodges–Lehmann 差单峰定理][设 $f$ 是单峰概率密度，令 $h(z) = integral f(x) f(x - z) dif x$。则 $h$ 是对称单峰概率密度，并且两个独立同分布样本之差以 $h$ 为密度。]
#proof[由平移代换得 $h(-z) = h(z)$，且 $h(0) = integral f(x)^2 dif x$；关键在于证明 $h$ 在 $[0, infinity)$ 上单调不增，这由 $f$ 在众数两侧的单调性对积分作分割比较得到。]

由于单峰测度无原子，事件 $lr(\{ p | p_1 < p_2 \})$ 的概率为 $1/2$；在此条件下，差在负半轴上的密度为 $2 h$，因而在 $(-infinity, 0)$ 上单调不减。作变换 $w = z^2/2$，对称单峰密度 $g$ 给出半平方差密度 $k(w) = 2 g(sqrt(2 w))/sqrt(2 w)$（$w > 0$），它在 $(0, infinity)$ 上单调不增且积分为 $1$。记 $nu$ 为相应概率测度，$Q$ 为其分位数函数，则对 $0 < p <= q < 1$ 有 $k(Q(q)) <= k(Q(p))$。

#theorem[Gauss 不等式][设 $mu$ 是关于 $0$ 对称单峰的概率测度，二阶矩有限，$t > 0$。则 $mu(lr(\{ x | abs(x) >= t \})) <= frac(4, 9 t^2) integral x^2 dif mu$，且 $mu(lr(\{ x | x >= t \})) <= frac(2, 9 t^2) integral x^2 dif mu$。]
#proof[证明归结为对称单峰密度在两侧单调性给出的重排估计；常数是最优的，在 $[-1, 1]$ 上的均匀分布与 $t = 2/3$ 处两侧不等式同时取等。]

关于 $0$ 对称单峰的测度类（单点质量也计入其中）对数乘与独立和封闭，故独立对称单峰变量的任意有限线性组合仍对称单峰。由此，对风险水平 $eta$ 可取安全因子 $sqrt(2/(9 eta))$，当 $eta < 7/9$ 时它严格小于 Cantelli 型的 $sqrt((1 - eta)/eta)$；若二阶矩不超过 $sigma^2$ 且 $c + sqrt(2/(9 eta)) sigma <= 0$，则 $mu(lr(\{ x | c + x <= 0 \})) >= 1 - eta$。这一保证可逐坐标推广到有限乘积空间上的线性泛函与二阶锥半空间约束。

#theorem[球面上的各向同性矩][设 $sigma_d$ 是 $bb(R)^d$ 中单位球面上的均匀概率测度，$d >= 1$。则 $integral theta_i^2 dif sigma_d = 1/d$，$integral theta_i^4 dif sigma_d = 3/(d(d+2))$，当 $i != j$ 时 $integral theta_i^2 theta_j^2 dif sigma_d = 1/(d(d+2))$；一般地 $integral theta_i theta_j theta_k theta_l dif sigma_d = (delta_(i j) delta_(k l) + delta_(i k) delta_(j l) + delta_(i l) delta_(j k))/(d(d+2))$。]
#proof[坐标反射使含奇数次幂的单项式积分为零；偶数阶矩由 Gamma 函数公式给出，其余各式由它与线性性推出。二次型平方积分与线性—三线性缩并积分也由同一四指标公式得到显式表达式。]

单位球面的面积测度总质量为 $2 pi^(d/2)/"Gamma"(d/2)$。借助比值极限 $"Gamma"(x + alpha)/("Gamma"(x) x^alpha) -> 1$，可得面积与球体积之比满足 $sqrt((d-1)/(2 pi))$ 的下界，并渐近于 $sqrt(d/(2 pi))$。

最后考虑双侧指数族。设 $E, E'$ 独立且服从速率为 $1$ 的指数分布，$a, b >= 0$，$a + b > 0$。随机变量 $X_(a,b) = a (E - 1) - b (E' - 1)$ 的密度为
$ g_(a,b)(x) = cases(frac(1, a+b) e^(-(x + a - b)/a) & "若" x >= b - a "且" a > 0, frac(1, a+b) e^((x + a - b)/b) & "若" x < b - a "且" b > 0, 0 & "否则") $
其均值为 $0$；当 $a = b > 0$ 时它是中心拉普拉斯分布，当 $b = 0$ 时它是平移的指数分布。记 $mu_t = E abs(X_(1,t)) = 2 e^(t-1)/(1+t)$（$t in [0,1]$），则 $bar(E)_t = X_(1,t)/mu_t$ 构成单位 $L_1$ 归一化族。其绝对值密度 $f_t$ 在 $[0, infinity)$ 上连续，且半直线上的矩恒等式 $integral_0^infinity f_t(x) x^p dif x = E abs(bar(E)_t)^p$ 对 $p > -1$ 成立。低阶矩有闭式，例如 $E X_(1,t)^2 = 1 + t^2$ 与 $E X_(1,t)^4 = 9 t^4 + 6 t^2 + 9$。对 $0 < t < 1$，$f_1 - f_t$ 与 $f_t - f_0$ 在 $(0, infinity)$ 上恰有三个严格变号，符号模式为 $(+, -, +, -)$。

记 $norm(bar(E)_t)_p = (E abs(bar(E)_t)^p)^(1/p)$（$p != 0$），$p = 0$ 时取 $exp(E log abs(bar(E)_t))$，并记参考常数 $c_p = "Gamma"(p+1)^(1/p)$，$c_0 = e^(-gamma)$，其中 $gamma$ 为欧拉常数。函数 $t |-> norm(bar(E)_t)_2$ 在 $[0, 1]$ 上严格递增，而 $t |-> norm(bar(E)_t)_3$ 在 $[0,1]$ 上单峰，在某个 $t_0 in (0, 1)$ 处取最小值。对 $-1 < p <= 1$ 有 $c_p <= norm(bar(E)_t)_p$；对 $1 < p <= 3$ 与 $t in [1/5, 1)$ 有 $norm(bar(E)_t)_p < norm(bar(E)_1)_p$。

#theorem[相变指数与超单位最优界][存在唯一的 $p_0 in (2.92, 3)$，使 $norm(bar(E)_1)_(p_0) = norm(bar(E)_0)_(p_0)$；当 $1 < p < p_0$ 时 $norm(bar(E)_0)_p < norm(bar(E)_1)_p$，当 $p > p_0$ 时不等号反向。并且对一切 $t in [0, 1]$ 有 $norm(bar(E)_t)_(p_0) <= norm(bar(E)_1)_(p_0)$；对 $p >= 1$ 与 $t in [0, 1]$ 有 $norm(bar(E)_t)_p <= max(c_p, norm(bar(E)_0)_p)$，其中 $1 <= p <= p_0$ 段由 $c_p$ 取得，$p >= p_0$ 段由 $norm(bar(E)_0)_p$ 取得。]
#proof[三次变号结构与半直线矩恒等式把比较化为单参数问题；$p_0$ 的存在唯一性来自 $norm(bar(E)_1)_p - norm(bar(E)_0)_p$ 在 $(1, infinity)$ 上恰变号一次，而 $f_1 - f_0$ 的三次变号给出过渡点处的全局上界。]

== 经验过程：集中不等式、覆盖数与一致极限定理

设 $(alpha, P)$ 为概率测度空间，$cal(F)$ 为 $alpha$ 上实值函数之类。

#definition[经验平均与归一化经验过程][
设 $kappa$ 为有限指标集，$n = abs(kappa)$，$x : kappa -> alpha$ 为样本。对可测函数 $f : alpha -> bb(R)$，定义
$ hat(P)_x f = n^(-1) sum_(i in kappa) f(x_i), quad bb(G)_x f = sqrt(n) (hat(P)_x f - integral f dif P) $.
对函数类 $cal(F)$，称
$ norm(hat(P)_x - P)_(cal(F)) = op("sup")_(f in cal(F)) abs(hat(P)_x f - integral f dif P) $
为 $cal(F)$ 上的经验上确界偏差。
]

若样本各分量两两独立且共同服从 $P$，则 $hat(P)_X f$ 无偏而 $bb(G)_X f$ 中心化，并且二阶矩可以精确计算：
$ op("Cov")(hat(P)_X f, hat(P)_X g) = op("Cov")_P(f, g) / n $，
$ op("Cov")(bb(G)_X f, bb(G)_X g) = op("Cov")_P(f, g) $，
$ op("Var")(bb(G)_X f) = op("Var")_P(f) $。

#theorem[经验偏差的集中不等式][
设改动样本的任一坐标使 $norm(hat(P)_x - P)_(cal(F))$ 的改变量至多为 $B / n$。若 $X_i$ 相互独立，则对一切 $lambda in bb(R)$，
$ bb(E) exp(lambda (norm(hat(P)_X - P)_(cal(F)) - bb(E) norm(hat(P)_X - P)_(cal(F)))) <= exp(lambda^2 B^2 / (8 n)) $，
从而对 $t >= 0$ 有
$ bb(P)(norm(hat(P)_X - P)_(cal(F)) - bb(E) norm(hat(P)_X - P)_(cal(F)) >= t) <= exp(- 2 n t^2 / B^2) $。
]
#proof[经验偏差关于每个坐标是 $B / n$-Lipschitz 的，对这一有界差分函数应用 McDiarmid 不等式。]

当 $cal(F)$ 中的函数一致有界，$abs(f) <= M$ 时可取 $B = 2 M$；两点 Rademacher 样本表明该阶不可改进。若函数类可数且 $abs(f_j) <= a$、$integral f_j dif P = 0$，记 $Z = op("sup")_j sum_i f_j(X_i)$ 与 $sigma^2 = op("sup")_j sum_i bb(E) f_j(X_i)^2$，则 Bousquet 不等式给出
$ bb(P)(Z >= bb(E) Z + sqrt(2 sigma^2 t) + frac(2, 3) a t) <= exp(-t) $；
其证明先建立有限乘积空间上的一步方差界，再对对数矩母函数作归纳，绝对值形式由指标集的对称化得到。在可积包络 $H$ 之下还有 Efron–Stein 型方差界 $op("Var")(Z) <= 2 n^(-1) integral H^2 dif P$ 与单侧对称化 $bb(E) op("sup")_(f in cal(F)) (hat(P)_X f - P f) <= 2 frak(R)_(n, P)(cal(F))$。若一致有界类具有多项式型经验 $L^2$ 覆盖数，则链式论证给出 $bb(E) Z$ 的 Giné–Guillou 型上界及其极大指数尾不等式。

#theorem[Dudley 熵积分界][
设 $(T, d)$ 为伪度量空间，$(X_t)_(t in T)$ 为可测过程，其增量满足次高斯条件
$ bb(E) exp(lambda (X_t - X_s)) <= exp(lambda^2 sigma^2 d(t, s)^2 / 2) $。
若有限集 $S subset T$ 的直径不超过 $D$，则存在绝对常数 $c$ 使
$ bb(E) op("sup")_(t in S) X_t <= bb(E) X_(t_0) + c sigma integral_0^D sqrt(log N(epsilon, S, d)) dif epsilon $。
]
#proof[在尺度 $D 2^(-k)$ 上取有限网并作二进链式分解，用次高斯性控制每一层的最大增量，再对尺度求和。]

归一化经验 Rademacher 过程关于经验 $L^2$ 伪度量具有次高斯增量，因而其复杂度由截断熵积分控制。若熵积分有限且过程 Doob 可分，则样本轨道几乎必然一致连续，上确界的尾、矩与中心化矩母函数均由熵积分、直径与增量尺度控制；熵积分有限还蕴含全有界性。经验 $L^2$ 覆盖数对平移、差与有界乘积封闭，Lipschitz 参数族的覆盖数由参数空间立方体的网格给出。

#theorem[括号熵与 Glivenko–Cantelli 定理][
设 $cal(F)$ 中每个函数 $P$-几乎处处可测，且对每个 $epsilon > 0$，括号数 $N_"[]"(epsilon, cal(F), L^1(P))$ 有限。则 $cal(F)$ 是 $P$-Glivenko–Cantelli 的，即
$ norm(hat(P)_(X, n) - P)_(cal(F)) -> 0 $ 几乎必然成立。
]
#proof[取有限 $epsilon$-括号覆盖，括号内的偏差由两端点控制：$abs(hat(P)_x f - P f) <= max(abs(hat(P)_x u - P u), abs(hat(P)_x l - P l)) + integral (u - l) dif P$，再对有限多个端点应用强大数定律。]

括号数对函数类单调、对 $epsilon$ 反单调。Lipschitz 参数族的括号数由参数空间的外部覆盖数控制；紧伪度量参数集上的 Carathéodory 族在可积控制包络下具有有限括号数，由此得到 Wald–Jennrich 型一致强大数定律。对关于 $x$ 凸的随机被积函数，凸性与紧集上的可积控制给出一致 Lipschitz 包络，故紧集上的像类括号数有限，凸一致大数定律成立，并可同时对所有紧集与变样本量取一致；去掉可积控制则结论失效。反之，无原子测度下有限子集示性函数类的括号数恒为无穷，因而不满足一致大数定律。

#theorem[闭球族的 VC 维数与覆盖界][
在欧氏空间 $bb(R)^d$ 中，正半径闭球之族的 VC 维数恰为 $d + 1$。对任意 Borel 概率测度 $Q$ 与 $epsilon in (0, 1]$，存在基数至多为 $C_d epsilon^(-2d)$ 的内部 $epsilon$-网，其中 $C_d$ 只依赖于 $d$。
]
#proof[上界由 Radon 的仿射分割定理给出：$d + 2$ 个点可分成两个非空部分且其凸包相交，闭球无法打散这样的点集；下界由原点与标准基构成的单纯形实现。覆盖界则由 Haussler 的 $L^1$ 填充引理与 VC 类的打包界得到。]

同一 Radon 论证给出开齐次半空间族的 VC 维数恰为 $d$；锚定盒族 $lr([0, x))$ 的 VC 维数也恰为 $d$，并由此得到不含 $sqrt(log d)$ 因子的 $O(sqrt(d N))$ 期望星偏差界。对一致有界的 VC 类，Pollard–Haussler 界给出与样本量无关的经验 $L^p$ 覆盖数的多项式界；有限维线性子空间的伪维数不超过其维数。实值类的尺度敏感复杂度由 $gamma$-fat-shattering 维数刻画：全变差不超过 $L$ 的函数类，其 $gamma$-fat-shattering 维数至多为 $1 + floor(L / (2 gamma))$，而 $[0, 1]$ 上的 $L$-Lipschitz 类恰好达到该值。

#theorem[多元经验过程的泛函中心极限定理][
设 $D$ 为 $[0, 1]^l$ 上的 Polish Davydov–Zitikis 空间，三角阵列的样本量 $k_n -> infinity$，各行分布函数 $J_n$ 在 $[0, 1]^l$ 上一致收敛于连续分布函数 $F_mu$。则归一化经验过程
$ V_(k_n)(omega, x) = sqrt(k_n) (H_(k_n)(omega, x) - J_n(x)) $
作为 $D$-值随机元依分布收敛于以 $F_mu$ 为中心的钉扎布朗桥。
]
#proof[先用逐行耦合把各行化归独立同分布情形；以张量帽基作多线性网格插值，用 Rosenthal 不等式控制 $(2l + 2)$ 阶矩增量，再由二进链式论证得到插值过程在连续函数空间中的紧性；有限维分布由多元经验中心极限定理给出，最后用度量 Slutsky 定理过渡到 $D$。]

网格插值的统一误差为 $k^(-1/(2l+2))$ 阶并依概率消失，上确界范数亦依分布收敛；若极限分布函数有跳跃，则结论失效。

== 次高斯链、度量熵与经验过程的集中不等式

设 $H$ 为实 Hilbert 空间，$P$ 为概率测度。随机元 $X$ 称为满足参数 $sigma$ 的次高斯双曲余弦条件，若对每个 $lambda >= 0$，$cosh(lambda norm(X))$ 可积且 $ bb(E) cosh(lambda norm(X)) <= exp(lambda^2 sigma^2 / 2) $。由于 $cosh$ 为偶函数，同一界对一切 $lambda in bb(R)$ 成立。范数几乎处处不超过 $M$ 的随机元满足参数 $M$ 的条件；若随机场的增量在参数集上为 $M$-Lipschitz 的，其增量亦满足该条件。对中心化实随机变量，这一条件与次高斯矩母函数条件等价。

#lemma[Pinelis 一步不等式][对任意 $x, z in H$ 与 $lambda >= 0$，$cosh(lambda norm(x + z))$ 不超过 $cosh(lambda norm(x)) cosh(lambda norm(z))$ 加上由泛函 $ell_(lambda, x)(z) = frac(sinh(lambda norm(x)), lambda norm(x)) lambda^2 chevron.l x, z chevron.r$ 给出的一阶修正项；结合 $e^b - b <= cosh(sqrt(3 / 2) b)$ 可得乘法形式。]

#theorem[Pinelis–Milz 和界][设 $xi_1, ..., xi_N$ 相互独立，$Phi_i$ 为取值于 $H$ 的中心化映射，且 $Phi_i(xi_i)$ 满足参数 $sigma_i$ 的次高斯双曲余弦条件。则 $sum_(i=1)^N Phi_i(xi_i)$ 满足参数为 $sigma_1, ..., sigma_N$ 的平方和的平方根的同一条件，经验平均 $N^(-1) sum_(i=1)^N Phi_i(xi_i)$ 满足相应的 $1/N$ 缩放。]
#proof[对每个 $i$ 将一步不等式作用于 $x = sum_(j < i) Phi_j(xi_j)$ 与 $z = Phi_i(xi_i)$ 并取条件期望；中心化使一阶项消失，余下部分由双曲余弦的乘法结构归纳闭合，可积性同时得到。]

若 $Z_1, ..., Z_N$ 独立、中心化且平方可积，则 $ bb(E) norm(sum_i Z_i)^2 = sum_i bb(E) norm(Z_i)^2 $，此即 Hilbert 空间的勾股恒等式；于是 $bb(E) norm(Z_i)^2 <= v$ 时 $ bb(E) norm(overline(Z)_N)^2 <= v / N $，这给出 Yurinsky 的 $L^2$ 样本均值界。

#theorem[度量熵链界][设 $C$ 为直径不超过 $D$ 的非空集，$x_0 in C$，$G$ 为取值于 Banach 空间的随机场，其增量满足参数 $sigma$ 的次高斯双曲余弦条件。若覆盖数在 $(0, D / 2]$ 上满足 $cal(N)(C, epsilon) <= 2^(c / epsilon)$，则
$ bb(E) sup_(x in C) norm(G(x)) <= bb(E) norm(G(x_0)) + K sigma integral_0^(D / 2) sqrt(log(2 cal(N)(C, epsilon))) dif epsilon $，
其中 $K$ 为普适常数；右端有限，且样本路径在 $C$ 上几乎必然有界。]
#proof[在逐级加密的覆盖网上沿三角不等式展开，每一层的增量由有限族的最大值期望界控制，再对二进尺度求和；覆盖数的指数增长保证熵积分有限。]

应用于独立观测 $Xi_1, ..., Xi_N$ 的经验平均 $hat(G)_N(x) = N^(-1) sum_(i=1)^N G(x, Xi_i)$，取 $H$ 为 Hilbert 空间并在 $x_0$ 处用 Yurinsky 界控制锚点，即得一致期望界；$sigma = 1$ 与直径恰为 $D$ 的情形给出相应的简化形式。

#theorem[Klein–Rio 与 Massart 型集中不等式][设 $X_1, ..., X_n$ 相互独立，$cal(F)$ 为可数非空的中心化可测函数类，$abs(f) <= a$，并令 $Z = sup_(f in cal(F)) sum_(i=1)^n f(X_i)$，$Z_"abs" = sup_(f in cal(F)) abs(sum_(i=1)^n f(X_i))$，$sigma^2 = sup_(f in cal(F)) sum_(i=1)^n bb(E) f(X_i)^2$。则对 $t >= 0$，
$ bb(P)(Z >= bb(E) Z + sqrt(2 sigma^2 t) + 3 a t) <= e^(-t) $，
而对 $eta > 0$，
$ bb(P)(Z_"abs" <= (1 - eta) bb(E) Z_"abs" - sqrt(10.8 sigma^2 t) - (2.5 + 43.2 / eta) a t) <= e^(-t) $。]
#proof[对单个 $f$ 展开指数矩母函数并用有界变量的 Bennett 型界，再对可数类取上确界；Einmahl–Li 形式把偏差项拆成次高斯部分与指数部分，Maximal Bernstein 与 Bousquet 不等式则给出有限时域上最大偏差的同类界。]

集合族 $cal(C)$ 的 VC 维数是被它打散的有限集的最大基数。函数类 $cal(F) subset.eq bb(R)^alpha$ 的伪维数定义为其严格上图 $S_f = lr(\{ (a, t) in alpha times bb(R) | t < f(a) \})$ 所成族的 VC 维数；伪打散与上图族的打散等价。

#theorem[典型类的维数][$bb(R)^d$ 中开或闭仿射半空间的 VC 维数为 $d + 1$，齐次开线性半空间的 VC 维数为 $d$，仿射线性函数类的伪维数为 $d + 1$；闭下正象限族的 VC 维数为 $d$；线性序上至多 $ell$ 个序连通集之并的族的 VC 维数至多 $2 ell$，且该界精确。]
#proof[上界由 Radon 定理给出：$d + 2$ 个点总有 Radon 分割，故不能被凸集且补集亦凸的族打散；下界由标准单纯形的顶点或初始 $2 ell$ 个点给出。]

伪维数不超过 $d$ 且一致有界于 $[-R, R]$ 的函数类，其 $L^1(nu)$ 覆盖数满足 Haussler 界 $ N(epsilon, cal(F), L^1(nu)) <= 2 (frac(4 e R, epsilon) log frac(4 e R, epsilon))^d $；VC 维数不超过 $d$ 的集合族，其经验 $L^2(hat(P)_x)$ 覆盖数由 Dudley–Pollard 界控制。代入截断的 Dudley 熵积分即得无对数因子的界：经验 Rademacher 复杂度与期望一致偏差均不超过 $C sqrt(d / n)$，$C$ 为普适常数。

其余结果沿同一框架展开。非独立同分布样本的 McDiarmid 界与 Gini–VC 对称化给出 $sqrt((d log(n + 1) + log 2) / n)$ 型期望偏差及高斯尾；可实现情形下 Blumer–Ehrenfeucht–Haussler–Warmuth 界给出分布自由的泛化界；星形包、局部化 Rademacher 复杂度与临界半径经二进剥离给出局部化集中不等式；坐标 Lipschitz 类、有界 Lipschitz 类与多面体决策损失类分别给出 $n^(-1/d)$、$n^(-1/2)$ 与 $sqrt(nu log(K + 1) / n)$ 型复杂度界；偏移平方损失的超额风险满足 Bernstein 自界方差不等式并由此得到集中。$L^2(mu)$ 括号数与 Gassiat 对数似然比不等式、Maurey 稀疏化、参数为 $n$ 的 Poisson 分布在众数处至少 $1 / (8 sqrt(n))$ 的质量下界，以及单位超立方体上由 $F_mu$ 钉住的高斯桥与 Davydov–Zitikis 空间中的多元经验过程，构成了相应的辅助工具与极限理论。

== 经验过程：一致收敛、复杂度与 VC 理论

设 $(Omega, cal(F), P)$ 为概率空间，$(X_i)_(i>=1)$ 为取值于可测空间 $E$ 的独立同分布随机元，$hat(P)_n = frac(1, n) sum_(i=1)^n delta_(X_i)$ 为经验测度。对函数类 $cal(F)$，偏差 $norm(hat(P)_n - P)_cal(F) = sup_(f in cal(F)) abs(frac(1, n) sum_(i=1)^n f(X_i) - bb(E) f(X_1))$ 度量经验测度对 $P$ 的一致逼近。

#definition[Carathéodory 被积函数][设 $Theta$ 为伪度量空间。称 $v : E times Theta -> bb(R)$ 为 Carathéodory 被积函数，若对每个 $theta in Theta$，映射 $x |-> v(x, theta)$ 可测，且对每个 $x in E$，映射 $theta |-> v(x, theta)$ 连续。在 $K subset Theta$ 上只需对 $theta in K$ 可测并在 $K$ 上连续。记 $Delta_K(x) = sup_(theta in K) abs(v(x, theta))$。]

当 $K$ 紧时，包络 $Delta_K$ 可测（取 $K$ 的可数稠密子集即可，无需 $Theta$ 可分），且 $theta |-> bb(E)[v(X_1, theta)]$ 在 $K$ 上连续。

#theorem[紧参数集上的一致强大数定律][设 $v$ 为 Carathéodory 被积函数，$K subset Theta$ 非空紧，并存在可积函数 $Delta$ 使 $abs(v(x, theta)) <= Delta(x)$ 对一切 $theta in K$ 成立。若 $(X_i)$ 两两独立同分布，则几乎必然有 $sup_(theta in K) abs(frac(1, n) sum_(i=1)^n v(X_i, theta) - bb(E)[v(X_1, theta)]) -> 0$。]

#proof[紧子空间可分，故可取可数稠密子集把上确界化为可数上确界；局部振动的期望沿半径趋于零由控制收敛得到，再结合独立和的强律与紧性拼合。]

紧性与可积包络均不可去：$v(x, theta) = theta / x$ 在 $[0, 1]$ 上是 Carathéodory 被积函数，但在 $(0, 1)$ 上均匀抽样时没有可积包络，经验均值在 $theta = 1$ 处发散；$v(u, theta) = theta u$ 在非紧的 $bb(R)$ 上局部可支配却不一致收敛。若 $Theta$ 局部紧且第二可数，则局部可支配性已足够，且存在单一零测集使上述收敛对一切紧子集同时成立。

Rademacher 复杂度是控制这类偏差的主要工具。设 $epsilon_1, dots, epsilon_n$ 为独立 Rademacher 符号，$x = (x_1, dots, x_n)$ 为样本，定义 $hat(frak(R))_x (cal(F)) = bb(E)_epsilon [ sup_(f in cal(F)) frac(1, n) sum_(i=1)^n epsilon_i f(x_i) ]$；在求和前取绝对值并对 $x$ 按乘积测度取期望，即得绝对值版本与总体版本。对可数有界类，对称化把总体偏差的期望控制为经验 Rademacher 复杂度期望的两倍；Ledoux–Talagrand 收缩原理断言若 $phi$ 为 $L$-Lipschitz 映射，则 $hat(frak(R))_x (phi compose cal(F)) <= L hat(frak(R))_x (cal(F))$，其向量值形式带有不可改进的 $sqrt(2)$ 因子；Massart 的有限类最大不等式给出 $bb(E)_epsilon [sup_(f in cal(F)) sum_i epsilon_i f(x_i)] <= r sqrt(2 log abs(cal(F)))$，其中 $r$ 为 $cal(F)$ 在 $bb(R)^n$ 中的欧氏半径；复杂度在有界类上对凸包不变。

#definition[VC 维数与增长函数][设 $cal(C) subset cal(P)(alpha)$。若对任意 $T subset S$ 存在 $C in cal(C)$ 使 $S inter C = T$，则称 $cal(C)$ 打散 $S$；若 $cal(C)$ 不打散任何含 $d+1$ 个点的有限集，则称其 VC 维数至多 $d$。对样本 $x = (x_1, dots, x_n)$，记迹 $cal(C) lr(|)_x = lr(\{ lr(\{ i | x_i in C \}) | C in cal(C) \})$，增长函数为 $Pi_cal(C)(n) = sup_x lr(|cal(C) lr(|)_x|)$。]

#theorem[VC 类的多项式复杂度][若 $cal(C)$ 的 VC 维数至多 $d$，则对每个 $n$ 有 $Pi_cal(C)(n) <= sum_(k=0)^d binom(n, k) <= (n+1)^d$。对 $1 <= q < infinity$，指示函数类在 $L^q(mu)$ 中的覆盖数至多为 $A_d epsilon^(-2 d)$，其中 $A_d$ 仅依赖于 $d$。于是对非空有限指标集 $kappa$ 有 $bb(E) lr([norm(hat(P)_X - P)_cal(C)]) <= 2 sqrt(frac(2 (d log (abs(kappa) + 1) + log 2), abs(kappa)))$，且存在仅依赖于 $d$ 的常数 $c_d$ 与通用常数 $c$，使当样本量 $k >= frac(1, epsilon^2)(c_d + c log frac(1, delta))$ 时，独立同分布样本以至少 $1 - delta$ 的概率成为 $cal(C)$ 的一致 $epsilon$-逼近。]

#proof[迹数由 Sauer–Shelah–Perles 归纳控制；对有限类应用 Massart 不等式并对可数类作截断；覆盖数的多项式界由随机化与打包论证得到，样本复杂度再由尾界积分推出。]

其直接推论是：可数可测且 VC 维数有限的集合族，其指示函数类是 Glivenko–Cantelli 类。相对 VC 偏差不等式给出更精细的尾界（阈值条件为 $n epsilon^2 >= 5$），并可经有理中心与有理半径的可数逼近提升到欧氏闭球族与同心闭球族，后者 VC 维数至多 $1$。

其他方向的结果可概括如下。Talagrand 的集中不等式比较弱方差与强方差，并在有限类上给出 Bennett 型上尾；Ledoux–Talagrand 的 $psi_alpha$ Orlicz 不等式控制独立和的最大部分和范数。二元链与线性序阈值类的经验 $L^2$ 覆盖数至多 $floor(1 / r^2) + 1$，其期望偏差为 $O(n^(-1/2))$，与维数无关；单位立方体上星偏差的期望为 $O_d(sqrt(N))$；当 $d < 2 s$ 时，多项式加权的 $C^s$ 类的经验上确界均方为 $O(n^(-1))$。一致括号数与内部覆盖数给出筛极值估计的 Bernstein–Bennett 尾界及 $O_P(r_n)$ 收敛速率。星形包络给出有限类与凸包的显式临界半径 $12 B sqrt(log (abs(cal(F)) + 2) / n)$ 与 $12 B sqrt((abs(s) + 1) / n)$。在算法稳定性方面，$gamma$-一致稳定蕴含期望泛化界，而以留一为中心的稳定性函数 $g_i$ 满足补集条件中心化，且 $abs("gen"(s) - frac(1, n) sum_(i=1)^n g_i(s)) <= 2 gamma$。环面上有界 Lipschitz 类则由 Fourier–Fejér 逼近给出 $L (1 + log N) / N$ 的一致误差及相应的 Rademacher 复杂度界。

== 可交换性、随机分割与预测律

设 $(Omega, mu)$ 为概率空间，$iota$ 为指标集。随机坐标族 $xi : Omega -> iota -> alpha$ 称为可交换的，若对每个置换 $sigma in "Perm"(iota)$，重排族 $(xi_(sigma(j)))_j$ 与 $(xi_j)_j$ 同分布。指标集为 $bb(N)$ 时，这等价于只在有限支撑置换下不变，也等价于每个有限前缀的联合律具有坐标置换对称性，或每个有限可测方柱事件的概率在重排下不变。可交换族中任意两个坐标同分布；相互独立且两两同分布的坐标族必可交换；混合独立同分布序列必可交换。对可数指标集，这一定义与有限块可交换性一致，并沿单射限制指标集保持。

#definition[可交换分割与 EPPF][$bb(N)$ 上的分割把各块按其最小元递增编号为 $B_0, B_1, dots$，其上取由“$i$ 与 $j$ 落在同一块”这一类重合事件生成的柱状 $sigma$-代数。随机分割称为可交换的，若其律在任意置换的拉回下不变；有限测度空间上，有限支撑置换不变即推出对全部置换不变。$n$ 个元素的分割按块大小给出整数分拆 $lambda = (1^(s_1) 2^(s_2) dots)$，块大小为 $lambda$ 的分割共有
$ C(lambda) = n! / (product_j (j!)^(s_j) s_j!) $
个；可交换概率测度 $mu$ 由
$ p(lambda) = mu({P : lambda(P) = lambda}) / C(lambda) $
唯一决定，反之任意函数 $p$ 也都按此式给出一个测度。]

#lemma[有限可交换过程的协方差界][设 $n >= 2$，$X_0, dots, X_(n-1)$ 是 $n$-可交换的实值过程，各坐标平方可积。则前 $n$ 项和的方差等于 $n op("Var")(X_0) + n (n - 1) op("cov")(X_0, X_1)$，从而
$ -op("Var")(X_0) / (n - 1) <= op("cov")(X_0, X_1) <= op("Var")(X_0) $，
左端取等当且仅当前 $n$ 项之和几乎处处为常数。若 $m$ 元前缀律是某个 $N$ 元对称律的边缘，则下界改进为 $-op("Var")(X_0) / (N - 1)$；若对任意大的 $N$ 均可如此扩张，则协方差非负。收缩序列以及无限可交换序列的非对角协方差同样非负。]

#proof[可交换性使各坐标方差相同、不同坐标对的协方差相同，展开前 $n$ 项和的平方即得恒等式；取等情形由方差为零刻画。扩张情形把前缀嵌入对称的 $N$ 元律后套用同一界，再令 $N$ 趋于无穷。]

#theorem[二元 de Finetti 表示与 Pólya 罐][设 $X$ 为可交换的 ${0, 1}$-值序列，$m_k$ 为前 $k$ 个坐标全为 $1$ 的概率。则存在 $[0, 1]$ 上唯一的概率测度 $nu$，使含 $k$ 个 $1$ 的长度为 $n$ 的字出现的概率为
$ integral_0^1 p^k (1 - p)^(n - k) dif nu(p) $；
等价地，$m_k$ 构成完全单调序列，反之任何这样的混合都给出可交换序列。取 $nu$ 为 $beta(a, b)$ 分布（$a, b > 0$）即得 Pólya 罐：在 $n$ 次观察中有 $k$ 次成功之后，下一次成功的条件概率为 $(a + k) / (a + b + n)$；$a = b = 1$ 时即 Laplace 继承法则。]

#proof[可交换性使单点质量只依赖字中 $1$ 的个数，故 $m_k$ 是 $[0, 1]$ 上某个测度的 Hausdorff 矩序列；Hausdorff 矩定理给出存在唯一性。Pólya 罐的筒形概率由上升阶乘写出，除以 $beta$ 积分后化为所述预测式。]

#theorem[Pitman–Yor 两参数过程][设参数满足 $0 <= alpha < 1$ 且 $theta > -alpha$，或 $alpha < 0$ 且 $theta = -m alpha$。令第 $n + 1$ 个顾客以 $(theta + k alpha) / (theta + n)$ 的概率开新桌、以 $(n_j - alpha) / (theta + n)$ 的概率入座已有的 $j$ 号桌，其中 $k$ 为已开桌数、$n_j$ 为该桌人数。由此逐步生成的 $bb(N)$ 的随机分割是可交换的，其 EPPF 为
$ p_(alpha, theta)(s_1, dots, s_k) = (product_(i=1)^(k-1) (theta + i alpha) product_j product_(r=0)^(s_j - 2) (1 - alpha + r)) / (product_(t=1)^(n-1) (theta + t)) $，
它非负且满足一步射影相容关系；在 $theta = -m alpha$ 时分割至多有 $m$ 个块。]

#proof[预测权重之和为 $1$，故逐步构造给出概率测度。把第 $n + 1$ 个元素并入已有块或开新块即得 EPPF 的相容递推，于是有限维分布只依赖块大小的多重集，即分割可交换。]

#corollary[对称化的后果][可交换向量的经验分布函数乘积与各坐标边缘分布乘积之差，受一个只依赖样本量与单调可测集族大小的确定性下降比值界控制。对有限指标集上的可交换族、实权 $c$ 与凸函数 $phi$，有
$ phi(bar(c) sum_i xi_i) <= (1 / n!) sum_(sigma in "Perm"(iota)) phi(sum_i c_i xi_(sigma(i))) $，
严格凸时等号刻画退化情形。平面旋转不变的乘积律 $P times P$ 必为中心高斯律，其方差可由 $P$ 的特征函数在 $1$ 处取值的实部读出。绝对连续的可交换向量几乎必然没有两个坐标相同，因为任一非零线性型取零的超平面是 Lebesgue 零测集。]

#remark[加权可交换与高元张量][在协变量漂移下，以非负权函数对可交换律作密度变形得到加权可交换族；其置换平均恒等式给出加权经验分位数的有限样本边缘覆盖下界。对联合可交换的 $d$ 元张量，关于角尾 $sigma$-代数的正则条件分布几乎必然仍联合可交换且联合游离，并继承零测集与对角消失性质。]

与可交换性平行的另一种重排问题是亚概率权重序列的递减重排。称 $alpha in cal(A)$，若 $alpha_i >= 0$ 且 $sum_i alpha_i <= 1$；其递减重排 $alpha^(arrow.b)$ 仍是非增的亚概率权重序列，非增序列经重排不变，而两个序列的递减重排相同当且仅当它们在正支撑上相差一个保值的置换。渐近自然密度 $delta(B) = lim_(n -> infinity) N_B(n) / n$ 是同一计数问题的离散原型：模 $m$ 的剩余类密度为 $1 / m$，而由二进区间 $union.big_m [2^(2m), 2^(2m+1))$ 构成的集合没有渐近密度。

== 扩展期望、对称截断与 Simons 边缘期望定理

设 $(Omega, P)$ 为测度空间，$W : Omega -> bb(R)$ 为实值随机变量。记 $W^+ = max(W, 0)$ 与 $W^- = max(-W, 0)$，并分别以 $integral W^+ dif P$、$integral W^- dif P$ 表示它们的非负 Lebesgue 积分，其值允许等于 $infinity$。

#definition[扩展期望][若 $integral W^+ dif P$ 与 $integral W^- dif P$ 中至少一个不等于 $infinity$，则称 $W$ 在 $P$ 下有定义的扩展期望，并令

$ bb(E)_P[W] = integral W^+ dif P - integral W^- dif P, $

其值属于 $[-infinity, infinity]$。]

这一条件只是为了排除 $infinity - infinity$ 型的不定式；用 $max(W(omega), 0)$ 与 $max(-W(omega), 0)$ 逐点表述，与上述定义完全等价。因此扩展期望无定义的唯一情形，是正部与负部的积分同时发散；只要其中一个有限，差在扩展实数中就有确定的值。

若 $W$ 是 Bochner 可积的，则它的扩展期望有定义，且等于其 Bochner 积分在扩展实数中的像。常值函数在任何测度空间上都有定义的扩展期望，其值为该常数乘以全空间的总测度；零函数的扩展期望为 $0$。取负保持有定义性，并有 $bb(E)_P[-W] = -bb(E)_P[W]$。有定义性与扩展期望在几乎处处相等下不变，因而同分布的随机变量同时有定义并取相同的值。在 Dirac 测度 $delta_a$ 下每个实值函数都有定义的扩展期望；当 $W$ 可测时 $bb(E)_(delta_a)[W] = W(a)$。若 $W$ 几乎处处非负，则其扩展期望有定义且等于 $integral W^+ dif P >= 0$；更一般地，几乎处处的不等式 $W_1 <= W_2$ 给出 $bb(E)_P[W_1] <= bb(E)_P[W_2]$。

为处理无界随机变量，引入对称截断：对 $c, w in bb(R)$ 令 $T_c(w) = max(-c, min(w, c))$。当 $c >= 0$ 时，$T_c$ 把实轴压到 $[-c, c]$，满足 $abs(T_c(w)) <= c$，在 $abs(w) <= c$ 上恒等，是奇函数，并且连续可测；$T_0 = 0$。在有限测度空间上，对几乎处处可测的 $X$ 与任意截断水平 $c$，截断后的 $omega mapsto T_c(X(omega))$ 是 Bochner 可积的；因此同分布的随机变量在每个截断水平上具有相同的截断积分。

#lemma[截断和的正部单调性][对任意 $x, y in bb(R)$，函数 $c mapsto max(T_c(x) + T_c(y), 0)$ 在 $[0, infinity)$ 上单调不减；一旦 $c >= max(abs(x), abs(y))$，它就等于 $max(x + y, 0)$，从而当 $c -> infinity$ 时逐点收敛到 $max(x + y, 0)$。负部的对应结论及其变体由 $T_c$ 的奇性得到。]

#theorem[Simons 双变量边缘期望定理][设 $(Omega_1, P_1)$ 与 $(Omega_2, P_2)$ 为有限测度空间，$X, Y : Omega_1 -> bb(R)$，$X', Y' : Omega_2 -> bb(R)$。假设 $X$ 与 $X'$ 同分布，$Y$ 与 $Y'$ 同分布，并且 $X + Y$ 与 $X' + Y'$ 的扩展期望都有定义。则

$ bb(E)_(P_1)[X + Y] = bb(E)_(P_2)[X' + Y']. $]

#proof[对每个自然数 $n$，边缘同分布使两组截断和的 Bochner 积分相等，由此得到正部与负部的交叉恒等式

$ integral (T_n(X) + T_n(Y))^+ dif P_1 + integral (T_n(X') + T_n(Y'))^- dif P_2 = integral (T_n(X') + T_n(Y'))^+ dif P_2 + integral (T_n(X) + T_n(Y))^- dif P_1. $

由截断和正部、负部的单调性，令 $n -> infinity$ 并用单调收敛定理取极限，得到去掉截断后的同一等式；两处扩展期望的有定义性保证该等式可改写为扩展实数中两个差相等。]

定理不要求 $(X, Y)$ 与 $(X', Y')$ 的联合分布相同，也不要求任何独立性；有限测度的条件仅用于保证各个截断函数可积。有定义性假设则不能去掉。

#remark[证明的要点][整个论证可以概括为：先在每个截断水平上把两组边缘同分布化为可积函数的积分相等，再借助截断和正部、负部的单调性把等式传递到极限。在有限测度空间上，截断函数有界，故可积性不成问题；真正的困难在于 $X + Y$ 本身可能不可积，而单调收敛恰好允许在不假定可积性的情况下取极限。]

#example[有定义性假设的尖锐性][在标准 Cauchy 概率空间 $(bb(R), mu)$ 上取 $X = Y = X' = upright("id")$，$Y'(x) = -x$。Cauchy 分布关于原点对称，故两对边缘均同分布。此时 $X' + Y' = 0$ 的扩展期望有定义且等于 $0$，而 $X + Y$ 的正部与负部积分都等于 $infinity$，其扩展期望无定义，按定义公式算出的值也与前者不同。恒等函数在标准 Cauchy 测度下不可积，其正部与负部又由对称性等值，故两者同时发散。]

== 极值分布的表示、吸引域与阈值理论

设 $X_1, dots, X_Q$ 是速率为 $r>0$ 的独立同分布指数随机变量，记其最大值为 $M_Q$。最大值的研究既可由间距表示精确计算，也可在样本量趋于无穷时归结为少数几种分布型。

#theorem[Rényi 表示与调和数期望][若 $gamma_1, dots, gamma_Q$ 独立同分布于单位速率指数分布，则 $M_Q$ 与 $r^(-1) sum_(j=1)^Q gamma_j\/j$ 同分布，从而
$ bb(E)[M_Q] = r^(-1) sum_(j=1)^Q 1\/j $.]
#proof[最大值的分布函数为 $(1-e^(-r t))^Q$；将独立指数间距按递减次序加权求和，可逐项计算其分布函数并得到同一表达式。期望由线性性化为调和数。]

记 $H_Q=sum_(j=1)^Q 1\/j$。由 $H_Q-log Q$ 趋于欧拉常数可知 $bb(E)[M_Q]$ 与 $r^(-1)(log Q+gamma)$ 等价；对每个有限的 $Q>=1$，后者严格小于前者。

非退化分布的右端点是其分布函数尚未达到 $1$ 的上确界。若两个概率律可由正仿射变换 $x mapsto b+a x$（$a>0$）互相得到，则称它们属于同一分布型。最大值吸引域要求存在正尺度序列 $a_n$ 与位置序列 $b_n$，使标准化后的 $n$ 次幂分布函数趋于给定极限；这一性质在正仿射变换下保持。

#theorem[Fisher–Tippett–Gnedenko 分类][非退化分布律是最大值稳定的，当且仅当它是某个分布的最大值吸引域中的极限；这又当且仅当它可写成广义极值分布，其分布函数在适当标准化后形如 $exp(-(1+xi x)^(-1\/xi))$，其中 $xi=0$ 时取指数型极限。参数由正尺度与位置唯一确定，而两个正尺度广义极值律同型当且仅当形状参数相同。]
#proof[幂极限与尾概率的泊松型等价给出稳定性；由收敛型定理，归一化后的极限只依赖正仿射型。对辅助函数方程作单调性分析，得到三类解。]

与块最大值方法相对应，阈值超出量是条件于 $X>u$ 的分布经平移 $x mapsto x-u$ 所得的测度。其分布函数等于原分布函数增量与尾概率之比，并满足嵌套阈值的复合恒等式。

#theorem[超阈值峰值定理][分布律属于形状参数为 $xi$ 的广义极值最大值吸引域，当且仅当适当缩放后的阈值超出量分布沿右端点左侧趋于形状参数为 $xi$、尺度为 $1$ 的广义帕累托律；逐点收敛、一致收敛与弱收敛三种表述等价。]
#proof[将最大值分布函数写成超出概率的乘积，再用幂极限与指数尾的等价关系；一致收敛由分布函数单调性及连续极限推出。]

重尾乘积由正则变换控制。若 $Z$ 的右尾指数为 $-alpha$，正负尾平衡常数为 $p$，且独立乘子 $Y$ 满足 $bb(E)[abs(Y)^gamma]<infinity$（$gamma>alpha$），则 $bb(P)(Y Z>x)$ 渐近等于 $bb(P)(Z>x)$ 乘以 $bb(E)[(Y^+)^alpha]+(1-p)p^(-1)bb(E)[(Y^-)^alpha]$；非负情形简化为 $bb(E)[Y^alpha]$。这一结论对规范化序列同样成立，并可由帕累托乘积具体实现。

长尾与次指数性刻画卷积尾的相加性。局部版本考察固定长度区间上的概率：若平移比在紧区间上一致趋于 $1$，且二重卷积与原测度之比趋于 $2$，则 $n$ 重卷积之比趋于 $n$。幂权条件与有限矩给出局部次指数性的充分判据；单位指数分布则不属于这些类别。

#proposition[极值指数与幻影分布函数][对具有共同边缘律的相依序列，若存在分布函数 $G$ 使前 $n$ 项最大值不超过 $u_n$ 的概率与 $G(u_n)^n$ 之差趋于零，则 $G$ 称为幻影分布函数。在边缘律具有适当正则性时，Leadbetter 极值指数 $theta$ 等价于 $G=bb(F)^theta$；幻影分布函数在严格尾等价意义下唯一。]
#proof[最大值概率的渐近因子分解给出充分性；反向则由沿右端点的幂极限及尾等价刻画恢复。独立序列的极值指数为 $1$，完全相依常值序列的极值指数为 $0$。]

高斯过程情形由 Pickands 窗口泛函描述短区间超出概率。平稳中心化高斯过程的协方差在原点附近满足 $1-abs(t)^alpha+o(abs(t)^alpha)$ 时，漂移分式布朗运动的上确界指数泛函给出 Pickands 常数；二进网格逼近与双重和上界将其推广到可变区间。协方差为 $exp(-abs(t))$ 的 Ornstein–Uhlenbeck 过程则具有双侧 Gumbel 型超出极限。

作为经验过程应用，令 $V_n=sup_(0<t<1) sqrt(n)abs(hat(F)_n(t)-t)\/sqrt(t(1-t))$，并取 $a_n=sqrt(2 log log n)$ 及 $b_n=2 log log n+(1\/2)log log log n-(1\/2)log pi$。边界极大不等式排除端点贡献，Brownian 桥与 Ornstein–Uhlenbeck 过程的变换及强耦合把问题化为高斯极限。

#corollary[Jaeschke 极限][对独立同分布的均匀随机变量，
$ bb(P)(a_n V_n-b_n<=x) -> exp(-2e^(-x)) $。
特别地，$V_n\/a_n$ 依概率趋于 $1$，而 $V_n$ 本身依概率发散。]
#proof[有限网格上的双侧比较给出泊松型超出概率，端点区域由极大不等式证明可忽略，再取连续时间极限。]

== 次序统计量间距与记录点过程

设 $X_1, X_2, dots$ 为独立同分布的实随机变量，共同分布记为 $mu$，分布函数记为 $F$。次序统计量间距刻画相邻次序统计量之差的联合行为，记录值过程则刻画样本逐个超越历史最大值的时刻与取值，二者分别由指数分布与右半平面上的泊松点过程给出精确描述。

#definition[次序统计量间距][
设 $x_1, dots, x_n in bb(R)$，其次序统计量记为 $x_((1)) <= dots <= x_((n))$，并约定 $x_((0)) = 0$。间距向量 $(D_1, dots, D_n)$ 由 $D_j = x_((j)) - x_((j-1))$ 给出。
]

#theorem[Rényi 指数间距定理][
若 $X_1, dots, X_n$ 相互独立且共同服从速率为 $r > 0$ 的指数分布，则 $D_1, dots, D_n$ 相互独立，且 $D_j$ 服从速率为 $r (n - j + 1)$ 的指数分布。
]
#proof[
将 $n$ 个独立指数变量按大小排序后，相邻间距的联合密度可分解为各间距密度的乘积，即得结论；等价地，间距映射把 $n$ 重指数乘积测度推前为各坐标速率为 $r (n-j+1)$ 的乘积测度。
]

指数分布的三阶中心绝对矩可以精确求出：若 $X$ 服从速率为 $r$ 的指数分布，则
$ bb(E) abs(X - 1/r)^3 = 2 e^(-1) (6 - e) / r^3 . $

对于一般连续分布，变换 $x |-> -log(1 - F(x))$ 把 $mu$ 推前为速率为 $1$ 的指数分布。对阈值 $q$（$F(q) < 1$），$mu$ 在 $(q, infinity)$ 上的条件分布的存活函数为 $(1 - F(x))/(1 - F(q))$（$x >= q$）；它保持分布函数的连续性，且在 $mu$ 无原子时仍无原子。将这一变换与次序统计量的排序相结合，即得上尾的分解。

#theorem[上尾次序统计量的条件分解][
设 $mu$ 无原子，$0 < k < n$，记 $Q = X_((n-k))$ 为前 $n$ 个样本中的第 $n-k$ 个次序统计量。则对满足 $F(q) < 1$ 的 $q$，在 $Q = q$ 的条件下，最大的 $k$ 个次序统计量与 $k$ 个独立同分布样本的次序统计量同分布，后者的共同分布为 $mu$ 在 $(q, infinity)$ 上的条件分布。特别地，超出量 $X_((n-k+i)) - q$（$1 <= i <= k$）的联合条件律只依赖 $q$。
]
#proof[
条件于 $Q = q$，恰有 $k$ 个样本落在 $q$ 之上，且它们相互独立同分布；由无原子性排除并列，排序即得结论。
]

#theorem[阈值存活水平的 Beta 律与 Smirnov 定理][
设 $F$ 连续，$0 < k < n$。则 $1 - F(X_((n-k)))$ 服从参数为 $(k+1, n-k)$ 的 Beta 分布，均值为 $(k+1)/(n+1)$，并有 Markov 型与 Chebyshev 型的定量尾界。若 $0 < k_m < n_m$，$k_m -> infinity$ 且 $k_m / n_m -> 0$，则经 $sqrt(k_m)$ 标准化的 $1 - F(X_((n_m - k_m)))$ 依分布收敛于标准正态分布，且
$ sqrt(k_m) lr(( 1/(-log(1 - F(X_((n_m - k_m))))) - 1/(-log(k_m / n_m)) )) -> 0 $
依概率成立。
]
#proof[
Beta 律由均匀次序统计量的经典表示得到。中心极限定理把 Beta 变量写成两个独立 Gamma 变量之比，对指数样本应用经典中心极限定理，再用 Slutsky 定理；最后的结论是 Smirnov 渐近式经 Delta 方法的推论。
]

#theorem[中心次序统计量的渐近正态性][
设 $0 < F(x_q) < 1$，$F$ 在 $x_q$ 处可微且导数 $f_q > 0$。若 $n_m -> infinity$ 且 $sqrt(n_m) (k_m / n_m - F(x_q)) -> 0$，则
$ sqrt(n_m) (X_((k_m)) - x_q) arrow.r.squiggly cal(N)(0, F(x_q)(1 - F(x_q)) / f_q^2) . $
]
#proof[
先用分位数函数在 $F(x_q)$ 处的微分（其导数为 $f_q^(-1)$）把问题化为均匀次序统计量的情形，再对 Beta 律应用联合 Gamma 中心极限定理。
]

现在转向记录值过程。对实序列 $Y_0, Y_1, dots$，若对一切 $m < j$ 有 $Y_m < Y_j$，则称 $j$ 为严格上记录时刻，记其指示量为 $I_j$，第 $k$ 个记录时刻为 $L_k$（$L_0 = 0$），相应的记录值为 $Y_(L_k)$。

#theorem[Rényi 记录定理][
若 $Y_0, Y_1, dots$ 独立同分布且共同分布无原子，则 $bb(P)(I_j = 1) = 1/(j+1)$，且 $I_0, I_1, dots$ 相互独立。因此记录数 $R_n = sum_(j<n) I_j$ 的概率母函数为
$ bb(E) s^(R_n) = product_(j=0)^(n-1) (1 + (s-1)/(j+1)) . $
]
#proof[
前 $j+1$ 个样本的最大值位置在无原子假设下等可能，故边缘概率为 $1/(j+1)$。独立性由排列的 Lehmer 码给出：各位置之前比自己小的元素个数相互独立，而记录指示量正是这些量的函数。前 $n$ 个指示量还与前 $n$ 个样本的次序统计量独立。
]

把记录过程放到连续时间中。右半平面 $(0, infinity) times bb(R)$ 上的点 $p = (t, z)$ 称为未被遮挡，若测度在严格更早且水平不低于 $z$ 的象限 $lr(\{ (s, w) : s < t, w >= z \})$ 上质量为零。把测度限制在未被遮挡的点上得到记录子测度，它在时间轴与值轴上的投影分别称为记录时刻测度与记录值测度。

#theorem[典型强度下的记录泊松定理][
设 $N$ 为 $(0, infinity) times bb(R)$ 上强度为 $dif t times e^(-z) dif z$ 的泊松随机测度。则其记录时刻测度是强度为 $dif t / t$ 的泊松随机测度，记录值测度是强度为 $e^(-z) dif z$ 的泊松随机测度；对 $0 < a <= b$，记录时刻测度在 $(a, b]$ 上的计数服从速率为 $log(b/a)$ 的泊松分布。
]
#proof[
先用 Slivnyak–Mecke 公式算出有限盒 $(0, s) times (a, b]$ 内记录数的概率母函数，对独立的指数时间跨度积分，再沿严格递增的格点向下归纳，得到记录值计数与首次超越时间的联合 Laplace–母函数；最后由有理区间柱集生成的 $pi$-系延拓到局部有限测度上。首次超越水平 $u$ 的时间服从速率为 $e^(-u)$ 的指数分布，这正是归纳中的单带步骤。
]

该结论对强度乘以正常数 $c$ 仍然成立，并且对随机乘子的 Cox 混合也成立；映射 $(t, z) |-> (e^(-z), -log t)$ 保持典型平面强度不变，因而在时间与值之间给出对偶。记录值个数超过 $n$ 的概率可写成 Gamma 分布的累积概率。盒局部化的记录投影在模糊收敛下连续，这使确定性逼近与泊松极限可以互换；反之，把时间限制在有限区间 $(0, T]$ 会破坏记录值测度的齐次泊松性质。

== 次指数密度与次指数分布

设 $f$ 是 $bb(R)$ 上关于 Lebesgue 测度的概率密度，即 Borel 可测、逐点非负、可积且积分等于 $1$。若 $f$ 在 $(-infinity, 0)$ 上恒为零，则称它为正半轴上的概率密度。以 $f$ 为密度的 Borel 测度记作 $mu_f$，其上尾概率为 $overline(F)_mu (x) = mu(lr((x, infinity)))$，对 $mu_f$ 它等于 $integral_x^infinity f(t) dif t$。两个概率密度的卷积 $(f star g)(x) = integral f(x - y) g(y) dif y$ 仍是概率密度，并且 $mu_f * mu_g = mu_(f star g)$；正半轴上的密度对卷积同样封闭。指数矩记作 $hat(f)(gamma) = integral e^(gamma x) f(x) dif x$。

#definition[尾类与次指数性][
设 $gamma >= 0$。非负 Borel 可测函数 $h$ 属于 $cal(L)_gamma$，若对每个 $y in bb(R)$，
$ frac(h(x - y), h(x)) -> e^(gamma y) quad (x -> infinity), $
且该收敛在每个半直线 $(-infinity, y']$ 上关于 $y$ 一致；$cal(L) = cal(L)_0$ 中的函数称为长尾函数。给定尺度函数 $alpha$，满足 $alpha(x) -> infinity$ 且最终 $alpha(x) < x / 2$，若
$ sup_(abs(y) <= alpha(x)) abs(frac(f(x - y), f(x)) - 1) -> 0, $
则称 $f$ 为 $alpha$-不敏感的。概率密度 $f$ 称为 $gamma$-次指数的，记作 $f in cal(S)_gamma$，若 $f in cal(L)_gamma$、$hat(f)(gamma) < infinity$ 且
$ frac((f star f)(x), 2 hat(f)(gamma) f(x)) -> 1; $
$cal(S) = cal(S)_0$。类似地，概率测度 $mu$ 称为 $gamma$-次指数的，若 $overline(F)_mu in cal(L)_gamma$、$integral e^(gamma x) dif mu < infinity$，且 $overline(F)_(mu * mu)(x)$ 与 $2 hat(mu)(gamma) overline(F)_mu (x)$ 之比趋于 $1$，其中 $hat(mu)(gamma)$ 为 $mu$ 的指数矩。
]

非负函数 $h$ 称为几乎递减的，记作 $h in cal(D)$，若存在 $x_0 > 0$ 与 $K > 0$，使 $x > x_0$、$y > 0$ 时 $h(x + y) <= K h(x)$。若 $h$ 非负，且存在 $x_0 > 0$ 使 $h$ 在 $[x_0, infinity)$ 上有界并严格为正，同时 $sup_(t >= x) h(t) / h(x) -> 1$ 且 $inf_(x_0 <= t <= x) h(t) / h(x) -> 1$，则称 $h$ 渐近于某个非增函数，记作 $h in cal(A)$。有 $cal(A) subset.eq cal(D)$，而在正半轴上单调递减的函数同时属于这两个类。正数倍与尾等价都保持上述各类的成员资格。

#theorem[长尾函数的结构][
若 $f in cal(L)$，则 $f(x - y) / f(x) -> 1$ 在每个紧区间 $[-M, M]$ 上关于 $y$ 一致，并且存在尺度函数 $alpha$ 使 $f$ 为 $alpha$-不敏感的；两个长尾函数总可取共同的尺度。此外，对任意 $delta > 0$，存在 $x_0$ 与 $C > 0$，使 $x >= x_0$、$u >= 0$ 时
$ C^(-1) e^(-delta u) f(x) <= f(x + u) <= C e^(delta u) f(x). $
特别地，$e^(-delta x) f(x) -> 0$；可积的长尾函数在正无穷处趋于零，长尾概率密度最终有界。
]

#proof[在半直线上一致的收敛可在每个紧区间上直接得到；不敏感尺度可分段构造，并在每一段上取足够大的常数。由于比值对平移量一致地趋于 $1$，把 $u$ 分成若干段累乘即得指数增长与衰减界，再取 $u = x$ 便得到慢于指数的衰减。]

#theorem[卷积的普适下界与封闭性][
设 $f, g in cal(L)$ 为概率密度，则对任意 $epsilon > 0$，当 $x$ 充分大时
$ 1 - epsilon <= frac((f star g)(x), f(x) + g(x)), $
且 $f star g in cal(L)$。更一般地，若非负可测函数 $f$ 为 $alpha$-不敏感，$g$ 为概率密度且卷积被积函数最终可积，则
$ frac(1, f(x)) integral_(-alpha(x))^(alpha(x)) f(x - y) g(y) dif y -> 1, $
从而 $liminf_(x -> infinity) frac((f star g)(x), f(x)) >= 1$。
]

#proof[由 $alpha$-不敏感性，$f(x - y)$ 在 $abs(y) <= alpha(x)$ 上与 $f(x)$ 一致，故中段积分渐近于 $f(x)$ 乘以 $g$ 的相应质量，而两端积分由可积性控制。把 $g$ 的积分区域分成中段与尾部即得两个下界，长尾性于是传给卷积。]

同样地，若 $f, g in cal(L)_gamma$ 是具有有限 $gamma$-指数矩的概率密度，则 $f star g in cal(L)_gamma$。

#theorem[指数倾斜与密度—测度等价][
设 $gamma >= 0$，$f$ 为概率密度且 $hat(f)(-gamma) < infinity$，令
$ f_gamma (x) = frac(e^(-gamma x) f(x), hat(f)(-gamma)) $
为 Esscher 指数倾斜。则 $f_gamma$ 是概率密度，$hat(f_gamma)(gamma) = hat(f)(-gamma)^(-1)$，并且
$ f_gamma in cal(L)_gamma arrow.l.r.double f in cal(L), quad f_gamma in cal(S)_gamma arrow.l.r.double f in cal(S). $
倾斜与卷积交换：$(f_gamma star g_gamma)(x) = (f star g)_gamma (x)$。若 $gamma > 0$、$f in cal(L)_gamma$ 且 $hat(f)(gamma) < infinity$，则
$ frac(overline(F)_(mu_f)(x), f(x)) -> frac(1, gamma), $
从而 $mu_f in cal(S)_gamma arrow.l.r.double f in cal(S)_gamma$。
]

#proof[倾斜只是乘以指数因子再归一化，故 $cal(L)$ 与 $cal(L)_gamma$ 的定义互相转化；在卷积式中把指数因子按 $x - y$ 与 $y$ 拆分即得交换性。当 $gamma > 0$ 时，由 $cal(L)_gamma$ 的比值渐近对尾积分作控制收敛，得到上尾概率与密度的比例常数 $1 / gamma$，两个次指数条件由此相互转化。]

#theorem[积分刻画与尾等价封闭][
设 $f in cal(L)$ 是 $alpha$-不敏感的概率密度。在正半轴上，$f in cal(S)$ 当且仅当
$ frac(1, f(x)) integral_(alpha(x))^(x - alpha(x)) f(x - y) f(y) dif y -> 0. $
在 $bb(R)$ 上，还须要求负尾一侧的归一化积分趋于零；若 $f in cal(D)$，这一条件自动成立。又设 $f in cal(S) inter cal(D)$ 为 $bb(R)$ 上的概率密度，$g$ 为概率密度且 $g(x) / f(x) -> c$，其中 $c in lr((0, infinity))$，则 $g in cal(S)$；在正半轴上无需 $cal(D)$ 假设。若 $h in cal(D)$ 在正半轴上等于 $c h^+$，其中 $h^+$ 是正半轴上的次指数密度，则 $h in cal(S)$。
]

#proof[把卷积积分按 $y$ 所在的区域分解，两端区域由可积性与几乎递减性控制，中段由假设消失，于是 $(f star f)(x)$ 渐近于 $2 f(x)$。尾等价情形只需把 $g$ 的卷积分解与 $f$ 的分解逐项比较，正半轴情形再用相应的三区域分解。]

正尺度伸缩 $x mapsto lambda^(-1) f(x / lambda)$（$lambda > 0$）保持概率密度性、长尾性与几乎递减性。

#example[Weibull 密度的次指数性][
形状 $k > 0$、尺度 $lambda > 0$ 的 Weibull 密度在正半轴上为
$ w_(k, lambda)(x) = frac(k, lambda) (x / lambda)^(k - 1) e^(-(x / lambda)^k), $
并在 $x <= 0$ 处取零。若 $0 < k < 1$，则 $w_(k, lambda) in cal(A) subset.eq cal(D)$，且 $w_(k, lambda) in cal(S)$，相应的 Weibull 分布为次指数测度。若 $k >= 1$，则 $w_(k, lambda) in.not cal(L)$，从而 $w_(k, lambda) in.not cal(S)$。因此 $w_(k, lambda) in cal(L)$ 当且仅当 $k < 1$。
]

作为对照，指数密度 $r e^(-r x)$（$r > 0$）属于 $cal(L)_r$ 但不属于 $cal(L)$，而 Pareto 密度属于 $cal(L) inter cal(A)$，因而也属于 $cal(D)$。

== 滤波：卡尔曼递推、集合方法与粒子系统

本节在离散时间框架下讨论状态估计。设状态空间为 $bb(R)^(n_x)$，观测空间为 $bb(R)^(n_z)$，$F_k$、$G_k$、$H_k$ 为给定的矩阵序列，过程噪声与观测噪声为二阶白噪声，其协方差分别为 $Theta_k$ 与 $R_k$，并设 $P_(0|0) = Pi_0$。

#definition[线性高斯状态空间模型与卡尔曼递推][
状态与观测满足 $x_(k+1) = F_k x_k + B_k u_k + G_k w_k$ 与 $z_k = H_k x_(k+1) + v_k$。一步预测协方差、新息协方差、增益与滤波协方差依次为
$ P_(k+1|k) = F_k P_(k|k) F_k^top + G_k Theta_k G_k^top, quad R_(e,k) = H_k P_(k+1|k) H_k^top + R_k, $
$ K_k = P_(k+1|k) H_k^top R_(e,k)^(-1), quad P_(k+1|k+1) = (I - K_k H_k) P_(k+1|k). $
状态估计由 $hat(x)_(k+1|k) = F_k hat(x)_(k|k) + B_k u_k$ 与 $hat(x)_(k+1|k+1) = hat(x)_(k+1|k) + K_k (z_k - H_k hat(x)_(k+1|k))$ 递推，新息为 $e_k = z_k - H_k hat(x)_(k+1|k)$。]

单步更新中的增益由后验误差二次型的极小化刻画。记 $R_e = H P H^top + R$，$K^* = P H^top R_e^(-1)$。

#theorem[后验协方差的等价形式][设 $P$ 半正定，$R$ 正定。则
$ (I - K^* H) P = (I - K^* H) P (I - K^* H)^top + K^* R (K^*)^top = (P^(-1) + H^top R^(-1) H)^(-1), $
且 $K^* = P^+ H^top R^(-1)$，其中 $P^+$ 为左端的后验协方差。]
#proof[对任意候选增益展开后验误差二次型并配方，即得最优增益与极小值；其余等式由矩阵求逆引理及恒等变形得到。]

在概率论层面，上述更新正是线性高斯观测的条件分布。若先验为 $u ~ cal(N)(m_0, C)$，观测为 $g = H u + epsilon$，噪声 $epsilon ~ cal(N)(0, R)$ 与 $u$ 独立，则给定 $g$ 的正则条件分布是高斯分布，均值为 $m_0 + K^*(g - H m_0)$，协方差为 $P^+$。先验密度与似然密度之积可分解为后验密度与仅依赖 $g$ 的新息余项二次型之积，并伴随行列式恒等式 $op("det") P^+ op("det") R_e = op("det") P op("det") R$。当 $R = 0$ 且 $H$ 可逆时后验退化为点质量；若 $H$ 秩亏而 $R = 0$，广义条件协方差仍半正定。

新息对数似然为 $ell(R_e, e) = -(1/2)(n_z log(2 pi) + log op("det") R_e + e^top R_e^(-1) e)$，$K$ 步似然为各步之和。在正交对角分解 $R_e = Q op("diag")(d) Q^top$ 下，二次型化为 $sum_i (Q^top e)_i^2 / d_i$，似然随之逐坐标分裂。若 $e$ 中心化且协方差恰为 $R_e$，则 $bb(E)[e^top R_e^(-1) e] = n_z$，对数似然的期望也随之确定。

#definition[一致完全可观测与一致完全可控][设 $L > 0$。称系统一致完全可观测，若存在 $0 < beta_1 <= beta_2$，使对一切 $M >= L$，有限时域信息矩阵满足 $beta_1 I <= cal(I)(M-L, M) <= beta_2 I$；一致完全可控则由可控性 Gramian $cal(C)(M-L, M)$ 与常数 $0 < gamma_1 <= gamma_2$ 以同样方式定义。]

#theorem[协方差的一致有界性与闭环稳定性][在一致完全可观测与一致完全可控的假设下，滤波协方差序列在 Loewner 序下被两个正数乘以单位阵一致夹住。进一步，若系统矩阵与噪声协方差一致有界，则闭环转移矩阵 $Psi_k = (I - K_k H_k) F_k$ 的乘积指数衰减，因而在输入与观测一致有界时，滤波状态估计一致有界。]
#proof[以 $V_k(x) = x^top P_(k|k)^(-1) x$ 为 Lyapunov 函数，由协方差的一致上下界得到长度为 $L$ 的窗口收缩，再迭代为指数衰减。]

这些假设不可省去：一维例子表明，仅有可观测性、可控性与有界观测而系统矩阵无一致界时，状态估计可以无界。

对非线性情形，无迹变换取 $2M+1$ 个对称 sigma 点 $m$ 与 $m plus.minus sqrt(M + lambda) L_(:i)$ 来传播均值与协方差。把 $x$ 映为 $B x + d$ 的仿射映射下，传播均值与协方差精确等于 $B m + d$ 与 $B P B^top$，且传播协方差恒对称；当中心权非负时它半正定。集合方法则以退火调度 $mu_tau(z) = L(z)^tau p_0(z)$ 逐步引入似然，并用集合平方根滤波更新粒子：在经验异常矩阵上取 $I_N + (1-alpha)/(N-1) Y^top R^(-1) Y$ 的对称平方根，所得分析集合的协方差满足退火的卡尔曼恒等式。有效样本量满足 $1 <= "ESS"(w) <= N$，且两端可达。

更一般的框架是 Feynman–Kac 半群：一步算子先以势 $G_t$ 作 Boltzmann–Gibbs 倾斜，再经 Markov 核推前；它满足半群律，并可分解为复合势的倾斜与归一化 Markov 核的复合。Dobrushin 系数给出振幅收缩，即振幅不超过该系数乘以原振幅。若 $m$ 步复合核满足一致混合条件 $M_(t, t+m)(x, A) >= epsilon M_(t, t+m)(y, A)$，且势满足一致比值条件，则非线性半群以指数速率遗忘初值。倾斜算子在 Hilbert 射影度量下等距，而射影混合核推前后的测度射影直径一致有界，故贝叶斯更新兼有收缩性。

#theorem[多层粒子系统的无偏性与均方误差][样本量 $N_p$ 可随层变化的交互粒子系统，其经验未归一化估计量 $gamma_ell^N(f)$ 满足 $bb(E)[gamma_ell^N(f)] = gamma_ell(f)$。在样本量非增且 $ell <= C_N N_ell$ 时，成立非渐近的均方误差界，其常数由一致混合参数与势的比值控制。]
#proof[将误差按层分解为正交鞅增量之和，对每个增量使用经验测度的正交方差界，再用离散 Grönwall 不等式控制二阶矩。]

隐式采样把标准高斯样本经可逆映射推前，重要性权重为 $exp(-Phi(xi)) abs(J(xi))$，自归一化比值与目标积分之比一致；逆分布函数重采样以概率 $w_i$ 选取第 $i$ 个粒子，故重采样经验平均无偏。连续时间情形由 Zakai 随机偏微分方程刻画：其弱解定义为对测试函数成立的随机积分方程，由 Wiener 积分与时间反转构造的 Feynman–Kac 泛函给出解并具有各阶 $L^q$ 可积性；零初值时两者一致。

== 滤流扩张与离散时间金融市场

设 $(Omega, cal(F), P)$ 为概率空间，滤流是一族单调递增的子 $sigma$-代数 $cal(F)_t$。两个滤流的并在时刻 $t$ 取 $cal(F)_t or cal(H)_t$，可测矩形 $A inter B$（其中 $A in cal(F)_t$，$B in cal(H)_t$）构成生成该并的 $pi$-系统；一族滤流的并逐点取上确界。称滤流对 $P$ 满足#emph[标准假设]，若它右连续且环境零完备，即每个环境可测的 $P$-零集都属于一切 $cal(F)_t$。相互独立性可由零均值判据得到：任意有限个中心化指示函数乘积的期望皆为零时，相应的 $sigma$-代数族相互独立。相互独立的右连续滤流之并仍满足标准假设。

#definition[浸入][设 $cal(F) <= cal(G)$ 为两个滤流。若每个 $cal(F)$-鞅同时是 $cal(G)$-鞅，则称 $cal(F)$ 浸入于 $cal(G)$。]

#theorem[Brémaud–Yor 刻画][设 $P$ 为有限测度。$cal(F)$ 浸入于 $cal(G)$ 当且仅当对一切 $s <= t$ 及每个可积的 $cal(F)_t$-可测随机变量 $f$，有 $bb(E)[f | cal(G)_s] = bb(E)[f | cal(F)_s]$ 几乎处处成立。]

#proof[必要性由鞅的条件期望刻画直接得到；充分性取 $f$ 为鞅在时刻 $t$ 的值，再用 $cal(F)_t$-可测性说明条件期望落在 $cal(F)_s$ 中。]

取非负随机时间 $tau$，其违约指示过程 $H_t = 1_(tau <= t)$ 的样本轨道单调、右连续且仅在 $t = tau$ 处有单位跳跃。记其自然滤流为 $cal(H)^tau$，则渐进扩张 $cal(G)_t = cal(F)_t or cal(H)^tau_t$ 是使 $tau$ 成为停时的最小滤流。若 $cal(F)$ 与 $cal(H)^tau$ 独立，则二者相互浸入，且各自的平方可积鞅在扩张滤流下强正交。条件生存过程 $S_t = P(tau > t | cal(F)_t)$ 是 Azéma 超鞅；若 $tau$ 具有条件违约密度 $p$，则它在 $(t, T]$ 上无原子，且 $p$ 与条件危险率几乎处处唯一。另一类扩张在乘积空间上进行：令乘积滤流在时刻 $t$ 取独立初始信息的 $sigma$-代数与 $cal(F)_t$ 的乘积，则布朗运动与 Itô 积分沿第二坐标提升后保持原有性质。

转向离散时间市场。设计价物价格过程为 $S_0$，风险资产价格过程为 $S_i$（$i in iota$）。组合在区间 $(k, k+1]$ 上持有计价物 $b_k$ 单位与风险资产 $theta_(i k)$ 单位。

#definition[自融资与等价鞅测度][称组合在期限 $N$ 上自融资，若每个再平衡时刻的购入成本等于上一期的清算收益。称策略 $theta$ 可预测，若每个 $theta_(i k)$ 对 $cal(F)_k$ 可测。概率测度 $Q$ 称为等价鞅测度，若它与 $P$ 相互绝对连续，且贴现价格 $S_(i k) / S_(0 k)$ 在 $Q$ 下构成鞅。]

当 $X$ 为 $Q$-鞅且 $theta$ 可预测时，多资产交易收益 $G_n(theta, X) = sum_(k<n) sum_i theta_(i k)(X_(i,k+1) - X_(i k))$ 仍是期望为零的 $Q$-鞅，故自融资组合的贴现财富等于初始贴现成本加上贴现收益。

#theorem[资产定价第一基本定理][若市场在期限 $N$ 上存在等价鞅测度，则不存在可预测的自融资套利；反之，在有限概率空间上且每个单点具有正概率时，无套利等价于存在等价鞅测度。]

#proof[正向由交易收益的零均值性推出。反向把可达贴现收益张成的子空间与非负象限分离，由 Stiemke 择一定理得到与该子空间正交的正权重，它给出所需的等价鞅测度。]

在无套利的有限市场中，完备性等价于等价鞅测度唯一；可复制权益的价格由等价鞅测度下的条件期望给出，因而满足一价定律。美式权益的价值由有限期限的 Snell 包络刻画；在计价物价格单调上升时，贴现美式看涨期权的价值等于欧式看涨期权的价值，提前行权并非最优。

在 $N$ 期二叉树模型中，第 $k$ 期的滤流由路径的前 $k$ 个坐标生成，无风险总收益为 $R$。

#theorem[CRR 模型][设 $0 < S_0$，$0 < d < u$，$R > 0$。该市场无套利当且仅当 $d < R < u$；此时以 $q^* = (R - d)/(u - d)$ 为参数的乘积 Bernoulli 测度是唯一的等价鞅测度，任意权益 $H$ 都可由显式的 delta 对冲组合复制，其初始价格为 $R^(-N)$ 乘以 $H$ 在该测度下的期望。]

#proof[对时间作逆向归纳，每个节点上由下一期的两个价值唯一确定股票与债券持仓，由此得到自融资的复制组合；无套利条件则由单期情形中概率的取值范围决定。]

单期对数最优组合考虑权重 $w$ 的总收益 $G(w) = sum_i w_i R_i$ 与期望对数增长率 $g(w) = bb(E)[log G(w)]$，其定义域是凸集而 $g$ 是凹函数。设资产收益几乎处处非负且比值可积，则 $w^*$ 对数最优当且仅当对每个资产有 $bb(E)[R_i / G(w^*)] <= 1$，且 $w^*_i > 0$ 的资产取等号；这由对数不等式给出的上界与 Kuhn–Tucker 条件得到。在对角的赛马市场中，按真实概率比例下注是最优且严格唯一的，其增长率的亏量恰为 Kullback–Leibler 散度；二元博弈的最优比例为 $f^* = (p b - (1 - p) a)/(a b)$。多期情形下，相对数最优组合的累积财富之比构成超鞅。

恒定函数做市商以不变量刻画两类资产的兑换，其水平曲线在正半轴上严格递减；严格凸性使离散卖出价低于左端点的边际价格、买入价高于右端点的边际价格，总滑点可分解为凸性冲击与比例手续费两部分。

== 自由卷积、布尔卷积与 q-高斯系综

设 $mu$ 为实直线上的 Borel 概率测度。它的 Cauchy 变换、倒数 Cauchy 变换与自能依次为 $ G_mu(z) = integral (z-x)^(-1) dif mu(x) $、$ F_mu(z) = G_mu(z)^(-1) $ 与 $ K_mu(z) = z - F_mu(z) $。对非零有限测度，$z in bb(C)^+$ 时 $op("Im") G_mu(z) < 0$；概率测度满足 Pick 不等式 $ op("Im") z <= op("Im") F_mu(z) $，等价地 $op("Im") K_mu(z) <= 0$。Cauchy 变换在仿射变换下协变，并满足反射对称 $G_mu(overline(z)) = overline(G_mu(z))$。

#theorem[][设 $F$ 在 $bb(C)^+$ 上全纯，对一切 $z in bb(C)^+$ 有 $op("Im") z <= op("Im") F(z)$，且当 $y -> +infinity$ 时 $F(i y)/(i y) -> 1$。则存在唯一的 Borel 概率测度 $mu$ 使 $F = F_mu$。]

#proof[条件把 $F$ 写成 Nevanlinna 表示，由表示的唯一性可读出测度；反向即 Pick 不等式与沿虚轴的渐近。]

两个概率测度的布尔卷积 $mu union.sq nu$ 由 $ F_(mu union.sq nu)(z) = F_mu(z) + F_nu(z) - z $ 唯一确定。它交换、结合，以 $delta_0$ 为单位元；$n$ 重幂满足 $mu^(union.sq (m+n)) = mu^(union.sq m) union.sq mu^(union.sq n)$，并对伸缩协变。

#theorem[Nevanlinna 表示][设 $F$ 为 $bb(C)^+$ 上虚部非负的全纯函数。则存在唯一的 $a in bb(R)$、$b >= 0$ 与 $bb(R)$ 上的有限 Borel 测度 $rho$，使 $ F(z) = a + b z + integral frac(1 + s z, s - z) dif rho(s) $，其中 $a = op("Re") F(i)$，且当 $y -> +infinity$ 时 $F(i y)/(i y) -> b$。]

特别地，概率测度 $nu$ 的 $F_nu$ 对应 $b = 1$ 与唯一的表示测度 $rho_nu$；$rho_nu = 0$ 当且仅当 $nu$ 为点质量，此时 $op("Im") F_nu(z) = op("Im") z$。任意有限 Borel 测度可分解为绝对连续部分、纯点部分与奇异连续部分之和；对几乎处处的 $x$，$ -op("Im") G_mu(x + i eta)/pi -> (dif mu)/(dif lambda)(x) $ 当 $eta -> 0^+$，而奇异部分支撑在虚部发散的点上。

固定 $alpha > 0$，考虑截断 Stolz 锥 $ Gamma_(alpha,beta) = lr(\{ z in bb(C) | beta < op("Im") z and abs(op("Re") z) < alpha op("Im") z \}) $。沿这样的锥有 $z G_nu(z) -> 1$ 与 $K_nu'(z) -> 0$；并且存在 $beta$ 使 $F_nu$ 在该锥上单叶，其右逆全纯。

#definition[Voiculescu 变换与自由 R-变换][$ phi_nu(z) = F_nu^(-1)(z) - z $，$ R_nu(z) = phi_nu(1/z) $。]

Voiculescu 变换在充分高的锥上全纯且 $op("Im") phi_nu(z) <= 0$，$phi_nu(z)/z -> 0$；概率测度由它在正虚轴一条射线上的取值唯一确定，并在弱收敛下逐点连续。点质量给出 $phi_(delta_a) = a$，平移按 $phi_(mu * delta_a) = phi_mu + a$ 作用，正伸缩有相应的伸缩律。

#theorem[Greenstein 解析延拓][设 $nu$ 为有限 Borel 测度，$a < b$。$G_nu$ 能从上半平面越过区间 $(a,b)$ 解析延拓，当且仅当 $nu$ 在 $(a,b)$ 上的限制具有非负的实解析密度。]

#proof[密度的实解析性给出它在共轭不变邻域上的全纯延拓，区间外的部分在以 $(a,b)$ 为直径的圆盘内解析，局部延拓再由同一性原理粘合。]

形式幂级数方面，设 $R$ 为交换环，$f$ 为线性系数可逆的一元形式幂级数。盒式 S 级数 $cal(S)_f$ 是把 $X cal(S)_f(X)$ 代入 $f - f(0)$ 恰得 $X$ 的唯一级数。借助非交叉分拆上的单点根级数 $E_(f,g)$，把 $E_(f,g)$ 代入 $f$ 或把 $E_(g,f)$ 代入 $g$ 都得到 $f$ 与 $g$ 的盒式卷积。

#theorem[盒式 S 级数的乘法性][设 $f,g$ 为常数项等于 $1$、线性系数可逆的形式幂级数。则 $f$ 与 $g$ 的盒式卷积的 S 级数等于 $cal(S)_f cal(S)_g$。]

Voiculescu 的形式 S 级数正是自由累积量级数的盒式 S 级数，故自由独立元满足 $S_(c_i c_j) = S_(c_i) S_(c_j)$；自由 Poisson 元的 S 级数为 $c^(-1)(r+X)^(-1)$。

最后转向 q-高斯系综。连续 q-Hermite 多项式由 $h_0 = 1$、$h_1 = 2X$ 及 $h_(n+2) = 2X h_(n+1) - (1-q^(n+1)) h_n$ 递归定义，并有三角展开 $ h_n(cos theta | q) = sum_(k=0)^n binom(n,k)_q e^(i(n-2k)theta) $。当 $abs(q) < 1$ 时，角密度 $ w_q(theta) = frac(1, 2pi) (q;q)_infinity abs((e^(2 i theta); q)_infinity)^2 $ 在 $(0,pi)$ 上为正，且 $ integral_0^pi h_n(cos theta | q) h_m(cos theta | q) w_q(theta) dif theta = delta_(n,m) (q;q)_n $。经 $theta arrow.r.bar 2 cos theta / sqrt(1-q)$ 推前得到单变量 q-高斯测度 $nu_q$；重标多项式 $H_n$ 在其下正交，平方范数为 $lr([n]_q)!$。二元测度 $mu_(q,rho)$ 由 Poisson 核给出，混合矩为 $delta_(n,m) rho^n lr([n]_q)!$，拓扑支撑是整个盒子。

设 $cal(H)$ 为实内积空间，$-1 <= q < 1$。q-变形 Fock 空间 $Gamma_q(cal(H))$ 是各阶张量幂的代数直和按 q-对称化内积完备化所得的 Hilbert 空间，其中 q-对称化算子为 $ P_q^((n)) = sum_(sigma in S_n) q^(iota(sigma)) U_sigma $，$iota(sigma)$ 是排列的反演数。产生算子与湮灭算子 $a_f^*$、$a_f$ 均有界，场算子 $X_f = a_f + a_f^*$ 自伴，满足 $ a_f a_g^* - q a_g^* a_f = chevron.l f, g chevron.r I $。真空期望 $bb(E)(T) = chevron.l Phi, T Phi chevron.r$ 是迹，且 $bb(E)(X_f X_g) = chevron.l f, g chevron.r$。Wick 算子满足 $Psi(f_1 times.o dots.h times.o f_n) Phi = f_1 times.o dots.h times.o f_n$；由张量反转得到的右场算子与左场算子交换，真空向量对 q-高斯代数分离，故 Wick 乘积由其在真空上的作用唯一确定。

#theorem[Wick–q-Hermite 识别][设 $-1 <= q < 1$，$f,g$ 为单位向量。则 $Psi(f^(times.o n)) = H_n(X_f | q)$，且 $ bb(E)(H_n(X_f | q) H_m(X_g | q)) = delta_(n,m) chevron.l f, g chevron.r^n lr([n]_q)! $。]

于是当 $abs(q) < 1$ 时，$X_f$ 在真空态下的分布为 $nu_q$，联合多项式矩由二元测度给出。对子空间 $K$，到由 $\{X_f | f in K\}$ 生成的子代数的非交换条件期望把 $Psi(g_1 times.o dots.h times.o g_m)$ 送到 $Psi(P_K g_1 times.o dots.h times.o P_K g_m)$，且这样的算子唯一。

== 泛函极限定理

设 $E$ 为波兰空间，$mu_n$ 与 $mu$ 为其上的 Borel 概率测度。称 $mu_n$ 弱收敛于 $mu$，若对每个有界连续函数 $f$ 有 $integral f dif mu_n -> integral f dif mu$。在可分的局部紧度量空间中，概率测度的弱收敛等价于对紧支撑连续函数的积分收敛；弱收敛总蕴含这种淡收敛，反之需加上紧性。

#theorem[连续映射与 Portmanteau 定理][设 $mu_n$ 弱收敛于 $mu$，$g$ 可测且在 $mu$-几乎处处连续，则推前测度 $g_* mu_n$ 弱收敛于 $g_* mu$。等价地，对每个开集 $U$，$mu_n(U)$ 的上极限不超过 $mu(U)$；对每个闭集 $F$，$mu_n(F)$ 的下极限不小于 $mu(F)$。]

紧性是泛函极限的核心。对连续路径 $gamma : T -> E$，记其一致连续模为 $omega(gamma, delta) = sup_(d(s,t) <= delta) d(gamma s, gamma t)$。当 $E$ 为完备度量空间而 $T$ 为紧区间时，Arzelà–Ascoli 判别法表明：$C(T, E)$ 上的测度族紧，当且仅当某个固定时刻的边缘分布族紧，且 $omega(gamma, delta)$ 的尾概率在 $delta -> 0$ 时一致趋于零；以矩条件控制增量则得到 Kolmogorov–Chentsov 判别法。由此得到路径空间上的 Prokhorov–Billingsley 准则：测度族紧，且在某个稠密时间集上的全部有限维边缘分布收敛，就推出弱收敛。在可分 Hilbert 空间中，Suquet–Bosq 判别法用正交投影的尾部二阶矩刻画紧性，而紧性加上全部一维投影的收敛即推出弱收敛。

极大不等式为部分和的紧性提供概率估计。

#lemma[Etemadi 极大不等式][设 $X_1, dots, X_m$ 相互独立，取值于第二可数的 Borel 半赋范交换群，记 $S_k = sum_(j < k) X_j$。则对任意 $alpha >= 0$，
$ P( max_(k <= m) norm(S_k) >= 3 alpha ) <= 3 max_(k <= m) P( norm(S_k) >= alpha ) . $
对具有独立增量、几乎处处右连续的过程，同样的结论对区间 $[0, T]$ 上的上确界成立。]

Ottaviani–Skorokhod 不等式给出双阈值形式：若对每个 $k <= m$，区间 $[k, m)$ 上的部分和范数均不超过 $beta$ 的概率有正下界 $c$，则最大部分和超过 $alpha + beta$ 的概率不超过 $c^(-1) P(norm(S_m) >= alpha)$。对独立同分布的平方可积随机元，$n^(-1/2) max_(k < n) norm(X_k)$ 依概率趋于零，即单个增量的贡献渐近可忽略。

#definition[折线游走][对实值序列 $(x_j)$ 与 $n >= 1$，令
$ L_n (x)(t) = sum_(j < floor(n t)) x_j + (n t - floor(n t)) x_(floor(n t)), quad t in [0, 1], $
并记 $W_n = n^(-1/2) L_n (X)$。]

以 $bb(W)_v$ 记 $C([0,1], bb(R))$ 上的中心 Wiener 测度，即全部有限维边缘分布均为协方差 $v min(s,t)$ 的中心正态分布的测度；这样的测度存在且唯一，$v = 0$ 时退化为零路径上的点质量。把可数多个单位区间上的独立副本按增量首尾相接，即得半直线 $[0, infinity)$ 上的标准布朗运动；反之，任意具有连续样本路径的预布朗运动限制到 $[0,1]$ 上的分布必为 $bb(W)_1$。

#theorem[Donsker 泛函中心极限定理][设 $(X_k)$ 独立同分布，$X_1 in L^2$，均值为零，方差为 $v$。则 $W_n$ 的分布律弱收敛于 $bb(W)_v$。更一般地，对满足 Lindeberg 条件的三角阵列，等步长折线路径的分布律也弱收敛于 $bb(W)_v$。]

#proof[有限维边缘分布的收敛由多元中心极限定理给出，路径族的紧性由极大不等式与折线路径的网格链式估计推出，再应用 Prokhorov–Billingsley 准则。]

#corollary[路径泛函的极限定理][在上述假设下，最大值、一致范数、振幅以及正占用时间等泛函作用在 $W_n$ 上的分布，分别弱收敛于相应泛函在 $bb(W)_v$ 下的分布。特别地，$integral_0^1 W_n (t) dif t$ 弱收敛于方差为 $v/3$ 的中心正态分布。]

#proof[前三种泛函连续，直接应用连续映射定理；正占用时间泛函仅在零点集具有零 Lebesgue 测度的路径处连续，而 Wiener 测度几乎处处的路径具有这一性质。]

#theorem[Skorokhod 表示定理][设 $mu_n$ 弱收敛于 $mu$。则在带 Lebesgue 测度的半开区间 $[0,1)$ 上存在可测映射 $Y_n, Y : [0,1) -> E$，使 $Y_n$ 与 $Y$ 的分布分别为 $mu_n$ 与 $mu$，且 $Y_n -> Y$ 几乎处处成立。]

#proof[在连续性集上逐层作二进量化，把每个测度编码为二进数字交错映射的逐段极限；弱收敛保证编码在几乎处处的数字上逐位稳定。]

在右连续左极限路径空间 $D([0, infinity), bb(R))$ 上赋予 Skorokhod $J_1$ 拓扑后，同样的不变原理仍然成立：独立同分布平方可积序列的中心化阶梯路径依分布收敛于布朗运动；单位速率的 Poisson 计数过程 $N$ 满足 $N(t) / t -> 1$ 几乎处处，且 $(N(a_n t) - a_n t) / sqrt(a_n)$ 依分布收敛于标准布朗运动。Meyer–Zheng 伪路径方法则把可测路径 $w$ 映为其图像上的概率测度（时间边缘为速率为 1 的指数分布），并给出由有限维收敛推出伪路径弱收敛的判别法。

== 伽马–贝塔稀疏化与仿射负二项链的平稳性

观测驱动的计数模型中，强度由形状过程给出，观测服从负二项分布。设 $0 < p < 1$，$0 < q < 1$，$lambda > 0$。率序列按 $beta_(t+1) = q beta_t + lambda$ 演化，极限为 $beta_infinity = lambda / (1 - q)$；形状过程满足仿射递推 $alpha_(t+1) = p q alpha_t + q (1 - p) beta_t + Y_(t+1)$，其中 $Y_(t+1)$ 在给定过去时服从由 $alpha_t$ 决定的负二项分布。分析从一条初等的压缩原理开始。

#lemma[收缩仿射递推][设 $0 <= rho < 1$。若 $v_(n+1) <= rho v_n + C$，则 $v_n <= max(v_0, C / (1 - rho))$；若 $v_(n+1) = rho v_n + c_n$ 且 $c_n -> c$，则 $v_n -> c / (1 - rho)$。]
#proof[迭代递推式得 $v_n <= rho^n v_0 + C sum_(i < n) rho^i$，取上界即得第一式。等式情形写成 $v_n = rho^n v_0 + sum_(i < n) rho^(n - 1 - i) c_i$，由 $c_i -> c$ 与几何级数求和得到第二式。]

特别地，$beta_t$ 恒落在由 $beta_0$ 与 $beta_infinity$ 确定的区间内，并在 $beta_0 > 0$、$lambda > 0$ 时严格为正。

为处理计数向量，使用复值母函数：对 $bb(N)^k$ 上的权重族 $p$ 与 $z in bb(C)^k$，令
$ G_k (p; z) = sum_(y in bb(N)^k) p (y) product_(j=1)^k z_j^(y_j) $。
该级数在闭单位多圆盘 $norm(z_j) <= 1$ 上绝对收敛，且 $norm(G_k (p; z)) <= sum_y p(y)$；在点质量上它退化为单项式，在 $(1, ..., 1)$ 处取总质量。真正有用的是：半径 $1/2$ 的环面已经足以决定分布。

#theorem[环面上的唯一性与收敛][设 $p_n$ 是 $bb(N)^k$ 上的一列概率质量函数，其复联合母函数在环面 $lr(\{ z in bb(C)^k | forall j, norm(z_j) = 1/2 \})$ 上逐点收敛。则每个坐标质量 $p_n (y)$ 构成柯西列，故 $p_n$ 逐点收敛；若再有一致的一阶矩界，则极限仍是概率质量函数，且收敛在全变差意义下成立。反之，环面上的复联合母函数唯一确定概率质量函数。]
#proof[环面上级数一致绝对收敛，用环面上的反演公式由母函数恢复系数即得逐点收敛；一致矩界保证极限质量可和，再由控制收敛得到全变差收敛。]

模型的概率基础是伽马分布与贝塔分布的乘积结构。为使恒等式能取到端点，把两者延拓到形状为零：$"Gamma"(a, r)$ 在 $a = 0$ 时取点质量 $delta_0$，否则为形状 $a$、率 $r$ 的伽马分布；$"Beta"(a, b)$ 在 $b = 0$ 时取 $delta_1$，在 $a = 0$ 时取 $delta_0$，否则为通常的贝塔分布。延拓后仍为概率测度，并保持矩的公式：伽马分布的均值为 $a / r$、二阶矩为 $a (a + 1) / r^2$，贝塔分布的均值为 $a / (a + b)$、方差为 $a b / ((a + b)^2 (a + b + 1))$；同率的伽马分布卷积使形状相加，左乘 $c > 0$ 使率变为 $r / c$。

#theorem[Lukacs 乘积恒等式][设 $a > 0$、$r > 0$、$q in (0, 1)$，且 $Theta$ 与 $B$ 独立，$Theta tilde.eq "Gamma"(a, r)$，$B tilde.eq "Beta"(q a, (1 - q) a)$。则 $Theta B tilde.eq "Gamma"(q a, r)$。该结论对延拓后的分布在 $a >= 0$、$q in [0, 1]$ 上依然成立。]
#proof[写出乘积密度并作代换 $x = theta b$，端点情形由点质量直接给出。]

由此得到乘性–加性的转移结构：取 $0 <= q^* <= q^(**) <= 1$ 且 $q^(**) > 0$，相应构造的马尔可夫核把 $"Gamma"(a, r)$ 推前为 $"Gamma"(q^* a + (q^(**) - q^*) r, q^(**) r)$。另一方面，以 $"Gamma"(a, r)$ 为先验、$Y | Theta = theta tilde.eq "Pois"(lambda theta)$ 为观测时，边际分布为 $"NB"(a, r / (r + lambda))$，后验为 $"Gamma"(a + k, r + lambda)$，二者由正则条件分布精确地互相还原。

链的关键在于条件 Laplace–PGF 的指数仿射结构。对 $beta > 0$ 与 $z in bb(C)$，令
$ Psi_(beta, z) (u) = p q (u + log (1 + lambda (1 - z e^(-u)) / (q beta))) $，
并令 $Phi_(beta, z) (u) = (1 - p) / p beta Psi_(beta, z) (u)$。映射 $Psi_(beta, z)$ 保持闭右半平面，在其上一致 Lipschitz，关于 $beta$ 的扰动有一致界；当 $beta_t -> beta_infinity$ 时，相应迭代最终一致收缩。沿率序列向后复合 $Psi$（最后一步代入 $u$）得到形状系数 $A_(t,k) (z)$，同时累加 $Phi$ 得到常数系数 $B_(t,k) (z, u)$；二者在闭单位多圆盘上一致有界，并随 $t$ 一致收敛。

#theorem[多步条件 Laplace–PGF 恒等式][设 $cal(F)_t$ 为过程生成的滤子。对任意 $k >= 1$、$norm(z_j) <= 1$ 与 $op("Re") u >= 0$，
$ bb(E) lr([ product_(j=1)^k z_j^(Y_(t+j)) e^(-u alpha_(t+k)) | cal(F)_t ]) = e^(- A_(t,k) (z) alpha_t - B_(t,k) (z, u)) $。]
#proof[一步情形由负二项分布的复母函数直接算出，形状更新中的确定性部分恰给出 $Phi$。对步数归纳并反复使用条件期望的塔性质，即得一般情形。]

令 $beta_t = beta_infinity$ 并取 $z = (1, ..., 1)$，上述系数给出平稳极限 $G_(infinity, k)$：它是 $A_(infinity, k)$ 在常值映射 $Psi_(beta_infinity, 1)$ 下的迭代轨道与 $Phi_(beta_infinity, 1)$ 的相应级数指数化后的结果。该函数在 $(1, ..., 1)$ 处取 $1$，在闭单位多圆盘上绝对值不超过 $1$，并且在变量前或后补 $1$ 时保持不变，分别对应边缘化与平移不变性。链本身可由 Ionescu–Tulcea 构造得到，其条件转移恰为上述负二项转移。

#theorem[平稳性与全变差收敛][设 $0 < p < 1$、$0 < q < 1$、$lambda > 0$。对每个 $k$ 存在 $(Y_(t+1), ..., Y_(t+k))$ 的唯一平稳联合分布，其联合母函数为 $G_(infinity, k)$，且这些分布关于投影相容。当 $t -> infinity$ 时，$k$ 步联合分布按全变差收敛到该平稳分布，无需对 $alpha_0$ 作任何矩假设；若 $alpha_0$ 可积，则 $bb(E)[alpha_t] -> lambda / (1 - q)$ 且 $bb(E)[Y_(t+1)] -> lambda$。对任意正概率事件 $A in cal(F)_t$，$Y_(t+h)$ 的条件分布按全变差收敛到一维平稳边缘分布，该分布在 $0$ 处的原子严格位于 $(0, 1)$ 内。]
#proof[多步条件 Laplace–PGF 恒等式与右半平面上的一致收缩使条件母函数对初值一致收敛到 $G_(infinity, k)$；再用复母函数在多圆盘上的决定性，由母函数收敛推出分布的全变差收敛。]

== 高斯测度的结构、比较与积分表示

设 $H$ 为实 Hilbert 空间，$E$ 为可分 Banach 空间，$j : H -> E$ 为连续线性单射且像稠密。对 $l in E^*$，复合 $l compose j$ 由 Riesz 表示定理对应唯一的 $h in H$，这给出连续线性映射 $E^* -> H$，其像在 $H$ 中稠密。

#definition[抽象 Wiener 空间][三元组 $(H, E, mu)$ 称为抽象 Wiener 空间，若 $j : H -> E$ 连续线性、单射且像稠密，$mu$ 是 $E$ 上中心化的高斯概率测度，并且每个 $l in E^*$ 拉回到 $H$ 后是方差为 $1$ 的高斯泛函。]

#theorem[Cameron–Martin–Segal 二分定理][对 $y in E$，记 $mu_y$ 为 $mu$ 经平移 $x |-> x + y$ 的像测度。则 $mu_y$ 关于 $mu$ 绝对连续当且仅当 $y in j(H)$，此时密度为 $x |-> exp(I(h)(x) - norm(h)^2 / 2)$，其中 $h$ 是 $y = j(h)$ 的原像，$I(h)$ 是 Paley–Wiener 积分；若 $y in.not j(H)$，则 $mu_y$ 与 $mu$ 互奇异。]

#proof[映射 $l |-> l$ 按稠密性延拓为等距同构 $I : H -> L^2(mu)$，这就是 Paley–Wiener 积分。平移公式先在有限维高斯空间上直接计算，再由 $L^2$ 逼近过渡到一般情形。]

经典的 Wiener 空间是这一框架的原型：$E$ 为 $[0,1]$ 上在 $0$ 处消失的连续路径空间，$mu$ 为标准 Wiener 测度，$H$ 为绝对连续且弱导数平方可积的路径空间，范数取导数的 $L^2$ 范数，嵌入把 $h$ 送到它在 $[0,t]$ 上的弱导数积分；该嵌入连续、单射且像稠密，逐段线性插值给出稠密性的具体逼近。端点求值在 Riesz 对偶下的像是恒等路径，其 Paley–Wiener 积分几乎处处等于端点求值。有限维内积空间配上标准高斯测度与恒等嵌入同样给出抽象 Wiener 空间。

对角协方差的适当复高斯向量由两倍维数的独立标准实高斯推前得到，其不同坐标相互独立，坐标模的一阶矩为 $sqrt(pi)/2$，两个不同坐标模的交叉矩为 $pi/4$，平方模可积。

#theorem[高斯 Poincaré 不等式][设 $z tilde.eq "CN"(0, v I)$，$f$ 为 $C^1$ 的复值函数且其坐标导数平方可积，则
$ bb(E) norm(f(z) - bb(E) f)^2 <= v sum_i bb(E) lr([ norm(partial_i f(z))^2 + norm(bar(partial_i) f(z))^2 ]) . $
其实值形式以及实标准乘积高斯下的对应变体同样成立。]

分部积分公式 $bb(E)[z_i f(z)] = v bb(E)[bar(partial_i) f(z)]$ 及其共轭变量形式是证明的关键。

比较不等式的共同工具是光滑高斯插值与二元正态的 Plackett 恒等式 $Phi_2(x, y; rho) - Phi(x) Phi(y) = integral_0^rho phi_2(x, y; t) dif t$，它给出二元上尾概率的显式界；多元 Stein 恒等式则把插值导数写成协方差之差。

#theorem[Slepian 比较不等式][设 $U$ 与 $V$ 为中心化高斯向量，各分量方差相等且对一切 $i, j$ 有 $"Cov"(U_i, U_j) <= "Cov"(V_i, V_j)$，则对任意阈值向量 $r$，
$ bb(P)(forall i, U_i <= r_i) <= bb(P)(forall i, V_i <= r_i) . $]

最大值形式、开象限形式、连续轨道过程上的上确界形式，以及列独立高斯阵列的行次序统计量形式，都由同一插值论证得到。Berman 正态比较不等式给出定量版本：联合象限概率之差被协方差之差的绝对值控制，协方差相同时两端同时为零，故界是尖锐的。

积分表示方面，标准高斯上尾函数满足 Craig 公式
$ Q(x) = 1/pi integral_0^infinity exp(-(x^2 / 2)(t^2 + 1)) / (t^2 + 1) dif t . $
Rayleigh 衰落情形的乘积积分由 Taricco–Biglieri 权重
$ B_G(delta) = 4^(-G) sum_(l=0)^(G-1) binom(G - 1 + l, l) (2/(1 + delta))^(G - l) $
控制：该权重非负、随 $delta$ 单调递减，并在 $delta = 0$ 与 $delta = 1$ 处有显式值；Alouini–Simon 积分 $1/pi integral_0^infinity ((t^2+1)(1+delta t^2)^G)^(-1) dif t$ 恰等于 $B_G(sqrt(delta))$，由此得到相应的乘积上界。指数倾斜与平移的高斯区间积分及其一阶、二阶变体都有用上尾函数或误差函数表示的闭式，半直线情形归结为 $integral_(-infinity)^a phi(x) dif x = Q(-a)$。高斯平滑的 ReLU 函数 $g(b) = bb(E) max(Z + b, 0)$ 具有闭式 $g(b) = phi(b) + b Phi(b)$，导数为 $Phi(b)$，并满足反射恒等式 $g(-b) = g(b) - b$；它光滑且严格递增，因而在正半轴上有严格递增的反函数，且比值 $g(b)/Phi(b)$ 严格递增。

在过程一侧，趋于零的凸序列给出半正定的平稳 Toeplitz 核，Mittal–Ylvisaker 凸截断保持这一性质，而满足 $r_0 = 1$ 且趋于零的平稳相关序列在正滞后处一致严格小于 $1$。

#theorem[高斯过程的连续修正与路径空间律][设 $X$ 为 $bb(R)^d$ 上中心化的高斯过程，其协方差核 $K$ 在每个紧立方体上满足 $K(u,u) + K(v,v) - 2 K(u,v) <= C norm(u - v)^alpha$，$alpha > 0$。则 $X$ 有连续修正，并且在 $C(bb(R)^d, bb(R))$ 上存在以 $K$ 为协方差的中心高斯 Borel 概率测度；线性增量情形即 $alpha = 1$。在局部紧第二可数空间 $T$ 上，$C(T, bb(R))$ 上由同一均值与协方差确定的两个高斯路径测度相等。]

偶数阶绝对增量矩由增量方差与双阶乘给出，这正是连续性判据的输入。沿保基点的连续映射作数乘拉回，路径测度仍由拉回后的均值与协方差唯一确定。此外，若紧伪度量空间上独立中心随机变量级数的部分和在连续函数空间中依概率收敛，则它几乎必然按一致范数收敛；对连续轨道的高斯过程及其 Karhunen–Loève 展开同样成立。

最后，$d$ 个最大坐标能量满足变分刻画 $"Top"_d(a) = max_(abs(S) = d) sum_(i in S) a_i = inf_(tau >= 0) (d tau + sum_i (a_i - tau)_+)$，并有层蛋糕表示 $integral_0^infinity min(d, N(t)) dif t$，其中 $N(t)$ 是超过 $t$ 的坐标个数。标准乘积高斯下加权平方和的期望为 $sum_i lambda_i$。Mallat–Zeitouni 猜想比较非增方差向量经正交变换前后的最大坐标能量期望，其重构误差形式与保留能量形式由正交变换保持范数而互相等价。

== 高斯测度的刻画、格点求和与白噪声模型

设 $E$ 为有限维实内积空间。对 $E$ 上的 Borel 概率测度 $mu$，记其特征函数为
$ hat(mu)(s) = integral_E e^(i lr(chevron.l s, x chevron.r)) dif mu(x) $。
拓扑实向量空间之间的连续加法同构自动是实线性的。

#definition[高斯测度][
  概率测度 $mu$ 称为高斯的，若存在 $x_0 in E$ 与半正定算子 $Q$，使得
  $ hat(mu)(s) = exp(i lr(chevron.l x_0, s chevron.r) - frac(1, 2) lr(chevron.l s, Q s chevron.r)) quad (s in E) $。
  在坐标空间上，这等价于 $mu$ 是均值为 $x_0$、协方差矩阵为 $Q$ 的多元高斯测度。
]

设 $alpha$ 为 $E$ 的连续加法自同构，且 $x arrow.r.bar x + alpha x$ 为双射；若 $hat(mu)$ 非负并满足由 $alpha$ 及其对偶自同构给出的 Heyde 方程，则称 $mu$ 满足非负 Heyde 条件。

#theorem[Feldman 非负 Heyde 定理][
  设 $E$ 为有限维实内积空间，$alpha$ 为 $E$ 的连续加法自同构，且 $x arrow.r.bar x + alpha x$ 为双射。若 $E$ 上的概率测度 $mu$ 满足非负 Heyde 条件，则 $mu$ 是对称高斯测度。
]
#proof[
  先把 $alpha$ 升级为实线性同构，并在原点的邻域上由 Heyde 方程得到局部平行四边形恒等式。连续非负函数若在某个球上满足平行四边形恒等式，则在该球上与一个二次型 $f$ 一致，于是在该邻域上 $hat(mu)(s) = exp(-f(s)/2)$。特征函数在原点邻域由二次型决定，故 $mu$ 为高斯测度；又 $hat(mu)$ 非负，故 $mu$ 对称。
]

双射性条件不可去：$alpha = -I$ 时仍有非高斯测度满足相应的 Heyde 恒等式。

#theorem[Lévy–Cramér 分解定理][
  设 $E$ 为第二可数的 Borel 实赋范空间，$mu_1, mu_2$ 为 $E$ 上的概率测度。若卷积 $mu_1 * mu_2$ 是高斯测度，则 $mu_1$ 与 $mu_2$ 都是高斯测度。
]
#proof[
  一维情形先证卷积因子的指数可积域为全直线，因而其复矩母函数是增长阶不超过 2 的整函数。恒等式 $M_1(z) M_2(z) = exp(m z + v z^2 / 2)$ 解析延拓到整个复平面，故 $M_1$ 处处无零点；零自由且阶不超过 2 的整函数迫使 $mu_1$ 为高斯测度。一般情形由拓扑实向量空间上的相应定理给出。
]

由此得到独立随机变量之和服从高斯分布则每个加项都服从高斯分布，以及有限个相互独立加项的版本。一维情形还给出卷积因子的次高斯尾界：若 $mu_1 * mu_2 = cal(N)(m, v)$ 且 $v > 0$，则 $mu_1 lr(\{ x : r <= abs(x - m_1) \}) <= 2 e^(-r^2 / (2 v))$。独立性不可去：在标准高斯空间上取 $X = bb(1)_([-1, 1])$ 与 $Y = bb(1)_(bb(R) without [-1, 1])$，则 $X + Y$ 服从标准高斯分布而 $X$ 与 $Y$ 都不是高斯的。

概率论 Hermite 多项式 $"He"_n$ 满足单项式展开、Feldheim 线性化
$ "He"_n "He"_m = sum_(j=0)^(op("min")(n, m)) binom(n, j) binom(m, j) j! "He"_(n+m-2j) $
以及 Taylor 平移等恒等式。Carlitz 双线性位移核 $Q_(m, k)(x, y; rho)$ 在 $|rho| < 1$ 上满足位移 Mehler 级数与对称性；当 $|rho| >= 1$ 时，相应的对角级数发散。

#proposition[平移各向异性高斯格点级数的上界][
  设 $A$ 为 $k times k$ 正定实矩阵，$t > 0$，$h > 0$，$theta in bb(R)^k$。则格点级数
  $ sum_(z in bb(Z)^k) exp(-t h^2 (z + theta)^top A (z + theta)) $
  不超过各向异性高斯积分 $frac((pi / t)^(k / 2), sqrt(op("det")(A)))$ 与 $h^(-k) exp(t h^2 op("tr")(A) / 12)$ 的乘积；当 $t h^2 op("tr")(A) <= 12$ 时，后一因子可换成 $1 + t op("tr")(A) h^2 / 6$。
]
#proof[
  把每个格点项与以该格点为中心、边长 $h$ 的立方体上的积分比较。二次型在中心立方体上的平均等于中心处的值加上 $h^2 op("tr")(A) / 12$，由指数函数的凸性即得修正因子。各向异性高斯积分由谱分解得到。
]

对独立 Rademacher 变量 $r_i$ 与 $bb(R)^k$ 中的向量 $z_i$，归一化 Rademacher 和的高斯二次核期望可由余弦乘积恒等式化为标准高斯向量二次型的期望，从而得到非渐近下界 $op("det")(I + 2 t T)^(-1 / 2)$，其中 $T = frac(1, n) sum_i z_i z_i^top$ 为经验 Gram 矩阵；在 $norm(z_i)^2 <= b$ 时，再由迹–行列式不等式得到只含 $b, t, k$ 的显式下界。

对有限族实数 $(x_j)_(j in iota)$，记使 $sum_(j in A) x_j$ 取最大值的 $k$ 元子集全体为 $cal(A)_k(x)$。随机打破平局是指先在 $cal(A)_k(x)$ 中均匀选取子集，再在其中均匀选取一个指标。当各族变量联合高斯且各分量方差为 1 时，用高斯残差投影与单调切片权重可写出所得替代量的 Lebesgue 密度分解，由此得到反集中界。

#corollary[高斯次序统计量的维数无关反集中][
  设 $(X_j)_(j in iota)$ 为有限族联合高斯随机变量，各分量方差为 1，相关结构任意（协方差可奇异）。则第 $k$ 大的分量满足 Lévy 型反集中界：存在只依赖于 $k$ 的常数 $C_k$，使该分量落入任一长为 $r$ 的区间的概率不超过 $C_k r$。
]
#proof[
  用残差投影把第 $k$ 大的分量表示为切片事件上的单调函数并分解其密度，再用 Mills 比的倒数界控制一维高斯尾部，即得与族的大小及相关结构无关的界。
]

最后考虑路径空间 $C([0, 1], bb(R))$ 上的高斯白噪声模型。对可积的回归函数 $f$，令 $I(f)(t) = integral_0^t f(s) dif s$，并令 $P_(sigma, f)$ 为 $sigma W + I(f)$ 的分布，其中 $W$ 为标准 Wiener 测度。则其增量 $gamma(t) - gamma(s)$ 服从均值为 $integral_s^t f$、方差为 $sigma^2 (t - s)$ 的高斯分布。记 Hellinger 亲和度为 $rho$；它对拉回的 σ-代数不变，对有限乘积测度具有乘法性，并沿生成 σ-代数的递增滤过收敛，一维高斯测度的亲和度为 $exp(-(m_1 - m_2)^2 / (8 v))$。

#theorem[Cameron–Martin–Hellinger 公式][
  设 $sigma != 0$，$f, g in L^2([0, 1])$。则
  $ rho(P_(sigma, f), P_(sigma, g)) = exp(-frac(1, 8 sigma^2) integral_0^1 (f(s) - g(s))^2 dif s) $，
  相应的平方 Hellinger 距离为 $1 - exp(-frac(1, 8 sigma^2) integral_0^1 (f(s) - g(s))^2 dif s)$。
]
#proof[
  二进增量映射把 $P_(sigma, f)$ 推前为有限乘积高斯测度，其亲和度由一维公式与乘积乘法性显式给出。由亲和度对拉回的不变性以及沿二进滤过的鞅收敛，取极限即得所述公式。
]

噪声为零且两条漂移路径不同时，相应两测度互相奇异。取 $sigma = 1 / sqrt(n)$ 即得样本量为 $n$ 的版本。

== 高斯卷积、热半群与高斯比较不等式

设 $phi : bb(R) -> bb(R)$ 为连续函数。若存在 $c > 0$ 与 $q >= 0$，使 $abs(phi(x)) <= c (1 + abs(x)^q)$ 对一切 $x in bb(R)$ 成立，则称 $phi$ 具有多项式增长。常数函数、单项式与有界函数均具有多项式增长，该性质对逐点加法、数乘、取负及与仿射映射的复合封闭；指数函数则不然。多项式增长保证 $phi$ 沿任意仿射平移对标准高斯测度可积，这是一切积分表达式的前提。

#definition[高斯卷积][
设 $Z$ 服从标准正态分布，$gamma$ 为 $bb(R)$ 上的标准高斯测度。对具有多项式增长的连续函数 $phi$，定义其高斯卷积（即概率论意义下的热半群）为
$ u(m, P) = bb(E)[phi(m + sqrt(P) Z)] = integral phi(m + sqrt(P) z) dif gamma(z). $
]

#theorem[热半群与热方程][
设 $phi$ 连续且具有多项式增长。则 $u$ 在 $bb(R) times (0, infinity)$ 上连续，关于 $m$ 二阶可微，并对 $P > 0$ 满足
$ partial_P u(m, P) = (1/2) partial_(m m) u(m, P), quad partial_m u(m, P) = P^(-1/2) bb(E)[Z phi(m + sqrt(P) Z)]. $
对 $0 <= eta <= P$，先以方差 $P - eta$ 卷积再以方差 $eta$ 卷积，与直接以方差 $P$ 卷积所得相同。当 $P -> 0$ 时，$u(dot, P)$ 在任意紧集上一致收敛到 $phi$。
]
#proof[在高斯测度下对 $z$ 分部积分，并利用标准正态分布的特征函数与各阶矩的显式表达式，即可得到两个导数公式与半群性质；一致收敛由多项式增长给出的局部一致控制推出。]

这一半群的多项式部分是 Rosenbloom–Widder 热多项式
$ h_n(m, P) = sum_(k=0)^(floor(n/2)) binom(n, 2k) (2k-1)!! m^(n-2k) P^k = bb(E)[(m + sqrt(P) Z)^n]. $
它们满足 $h_0 = 1$、$h_3 = m^3 + 3 m P$、$h_4 = m^4 + 6 m^2 P + 3 P^2$，并构成热方程的阶梯：$partial_m h_(n+1) = (n+1) h_n$，且 $partial_P h_n = (1/2) partial_(m m) h_n$ 在整个 $bb(R)^2$ 上成立。任一多项式的高斯卷积恰为相应系数下的热多项式线性组合，而族 $lr(\{ h_n \})$ 线性无关；阻尼余弦模态 $exp(-a^2 P / 2) cos(a m)$（$a != 0$）是热方程的解，却不在任何有限个热多项式的线性张成之内。

#theorem[高斯光滑与 Stein 公式][
设 $E$ 为 $d$ 维实内积空间，$gamma_E$ 为其标准高斯测度，$f : E -> bb(R)$ 为多项式增长的 Lebesgue 可测函数。对 $sigma > 0$ 令
$ f_sigma(x) = integral_E f(x + sigma z) dif gamma_E(z). $
则 $f_sigma$ 属于 $C^2$ 类，且
$ nabla f_sigma(x) = sigma^(-1) integral_E f(x + sigma z) z dif gamma_E(z), quad Delta f_sigma(x) = sigma^(-2) integral_E f(x + sigma z) (norm(z)^2 - d) dif gamma_E(z). $
Hessian 算子有同型的公式，其核为二阶 Stein 算子 $S_2(z) v = chevron.l z, v chevron.r z - v$。以对称差分 $f(x + sigma z) + f(x - sigma z) - 2 f(x)$ 替换 $f(x + sigma z)$ 得到对偶变量形式，它在仿射函数上逐点为零。
]
#proof[在高斯测度下分部积分，把导数从 $f$ 转移到高斯密度上；$S_2$ 的期望为零与 $norm(z)^2 - d$ 的期望为零给出二阶公式，对偶变量形式则由 $z$ 与 $-z$ 的对称性得到。]

#theorem[Anderson 不等式][
设 $mu$ 为有限维实内积空间 $E$ 上的中心化高斯测度，$K subset E$ 为可测、凸且关于原点对称的集合。则对任意 $y in E$ 有 $mu(y + K) <= mu(K)$。更一般地，对任意可测、偶且拟凹的函数 $f : E -> lr([0, infinity])$ 有
$ integral_E f(x + y) dif mu(x) <= integral_E f(x) dif mu(x). $
]
#proof[标准高斯测度满足权为 $1/2$ 的 Prékopa–Leindler 不等式，线性像与取负不变的测度保持该性质；对示性函数与拟凹函数作层蛋糕表示即得所需结论。]

#theorem[Slepian 与 Gordon 比较不等式][
设 $X = (X_i)$ 与 $Y = (Y_i)$ 为有限指标集上的中心化联合高斯随机向量，协方差矩阵可以奇异，且对一切 $i$ 有 $bb(E)[X_i^2] = bb(E)[Y_i^2]$，对一切 $i != j$ 有 $bb(E)[X_i X_j] <= bb(E)[Y_i Y_j]$。则对任意阈值向量 $t$ 有
$ bb(P)(forall i, X_i <= t_i) <= bb(P)(forall i, Y_i <= t_i), $
上正象限的形式由取负得到。从而 $sup_i Y_i$ 在一阶随机序下被 $sup_i X_i$ 支配，$bb(E)[sup_i Y_i] <= bb(E)[sup_i X_i]$，并且对任意 $c >= 0$ 与单调不减函数 $psi$ 有相应的比较 $bb(E)[exp(c sup_i psi(Y_i))] <= bb(E)[exp(c sup_i psi(X_i))]$。
]
#proof[以三角插值沿协方差矩阵的线段比较两个高斯测度，插值导数由高斯分部积分给出，其符号由协方差序与各坐标函数的单调性决定；正交象限情形与极大值分布的情形由同一插值取极限得到。]

同一插值方法还给出对称矩形的 Šidák–Khatri 不等式，即联合概率不小于各坐标一维概率之积。以光滑化的极小极大事件示性函数代替正交象限，得 Gordon 的极小极大比较：双线性核 $chevron.l y, G x chevron.r + psi(x, y)$ 的极小极大值与可分离辅助核的相应值在尾概率与期望两种形式下可比；在紧凸集上该辅助问题与原问题由极小极大定理等同，从而得到凸高斯极小极大定理，而非凸情形在 $1 times 1$ 时已有反例。

#theorem[高斯相关不等式][
设 $mu$ 为有限维实内积空间 $E$ 上的中心化高斯测度，协方差可以退化，$K$ 与 $L$ 为可测、凸且关于原点对称的集合。则
$ mu(K) mu(L) <= mu(K inter L). $
对任意有限族 $lr(\{ K_i \})$ 同样有 $product_(i in s) mu(K_i) <= mu(inter.big_(i in s) K_i)$。
]
#proof[先对坐标矩形证明：按块分解协方差矩阵并沿一维参数插值，插值导数化为非负象限上有限测度的 Laplace 变换之差，由多变量 Laplace 变换的唯一性及半正定矩阵行列式的正性知其非负；再由有限维空间上的逼近把矩形情形推到一般对称凸集。]

Tehranchi 的加强形式断言 $mu(K) mu(L) <= mu(K + L) mu(K inter L)$，它在零维与一维无条件成立，并因 $mu(K + L) <= 1$ 而推出上述不等式，一般维数仍未解决。围绕正则单纯形相关矩阵（对角元为 $1$、非对角元为 $-1/(n-1)$，$n >= 2$ 时奇异）还有一组球冠覆盖与球面随机序猜想：球冠覆盖猜想与单纯形球面序猜想等价，并蕴含单侧高斯极大值猜想；在 $n = 2$ 与 $n = 3$ 时它们连同刚性形式均已无条件成立，非正则三角形则给出分布函数与均值的严格分离。

== 高斯尾函数、Mills 比与高斯等周不等式

记标准正态密度为 $phi(x)=(2 pi)^(-1/2)e^(-x^2/2)$，分布函数为 $Phi$，标准高斯测度为 $gamma$。

#definition[高斯尾函数与 Mills 比][
标准高斯尾函数与 Mills 比分别定义为
$ Q(x)=(2 pi)^(-1/2) integral_x^infinity e^(-u^2/2) dif u, quad R(x)=Q(x)/phi(x). $
]

由积分表示可得 $Q(x)=1-Phi(x)=Phi(-x)$、$Q(-x)=1-Q(x)$ 与 $Q(0)=1/2$；$Q$ 处处可微，$Q'=-phi$，故严格递减且在 $+infinity$ 处趋于 $0$。Mills 比满足微分方程 $R'=x R-1$，因而严格递减，并且 $x R(x)->1$（$x->infinity$）。对 $log Q$ 求导并结合完全平方可知 $-1<(log Q)''(x)<0$，所以 $log Q$ 与 $log Phi$ 均严格凹。

#theorem[高斯尾的经典双侧界][
对一切实 $x$ 有
$ frac(2 phi(x), sqrt(x^2+4)+x)<Q(x), quad frac(x, x^2+1) phi(x)<Q(x), $
而对 $x>0$ 有 Gordon 界 $x Q(x)<phi(x)$ 与 Chernoff 界 $Q(x)<e^(-x^2/2)/2$。更精确地，对 $x>-1$ 有 Szarek–Werner 界
$ Q(x)<frac(4 phi(x), 3x+sqrt(x^2+8)), $
对 $x>=0$ 有 $Q(x)<=2 phi(x)/(x+sqrt(x^2+8/pi))$。此外，对一切 $x$ 有全局二次指数下界
$ frac(1,2)e^(-1/pi)e^(-x^2)<=Q(x). $
]

#proof[
将 $R$ 的微分方程沿 $[x,infinity)$ 积分并利用 $R$ 的单调性，即得 Gordon 上界与 Birnbaum、Gordon 的有理下界；Sampford 的二次不等式 $Q^2+x Q phi-phi^2>0$ 等价于 $(log Q)''>-1$，而 $log Q$ 的严格凹性由 $R$ 的单调性给出。Szarek–Werner 界与含 $8/pi$ 的界由同一微分方程的精细化比较得到，Chernoff 界与全局二次下界分别由 $Q(x)=P(Z>x)$ 的标准指数不等式与对数凹函数的切线估计得到；这些界在负半轴上均严格反向。
]

Craig 的三角积分表示给出另一条途径：对 $x>=0$，
$ Q(x)=frac(1,pi) integral_0^(pi/2) exp(-frac(x^2, 2 sin^2 theta)) dif theta, $
而 $x<0$ 时右端严格小于 $Q(x)$。将其代入指数分布的 Laplace 变换，得到 Rayleigh 型闭式：对 $r>0$、$c>=0$，
$ integral_0^infinity r e^(-r t) Q(sqrt(2 c t)) dif t = frac(1,2)(1-sqrt(frac(c, r+c))). $
同一方法给出两个尾函数乘积的精确双重积分，并由此得到加权和的线性组合公式；期望值随 $r$ 与 $c$ 严格递减。

在一维格点上，$x_0$ 处单峰的非负连续函数 $f$ 满足格点和与积分的双侧比较，误差不超过 $Delta f(x_0)$。把它用于高斯格点和并作坐标分解，得到 $d$ 维覆盖率上界 $Delta^d S(z)<=(1+sqrt(beta Delta^2/(2 pi)))^d$ 以及带内缩余量的下界。

#theorem[平方和的 Laurent–Massart 与 Ghosh 尾界][
设 $Z_1,dots,Z_d$ 独立同分布于标准正态分布，$x>=0$，则
$ P(sum_(i=1)^d Z_i^2>=d+2 sqrt(d x)+2x)<=e^(-x), quad P(sum_(i=1)^d Z_i^2<=d-2 sqrt(d x))<=e^(-x). $
对非负权的加权和有相应的上下尾界，其中偏差项由权平方和与最大权控制；对 $Psi(x)=x-1-log x$ 与 $x>=1$，还有
$ (chi_k^2)([k x,infinity))<=exp(-frac(k,2) Psi(x)). $
]

#proof[
由精确恒等式 $integral e^(t z^2) dif gamma(z)=1/sqrt(1-2t)$（$t<1/2$）出发，配合初等不等式 $-log(1-2t)/2-t<=t^2/(1-2t)$ 与 $t-t^2<=log(1+2t)/2$，再作 Chernoff 优化即可。
]

多元情形有三个支柱。其一是 Stein 恒等式：若 $X$ 为协方差 $S$ 半正定的中心化高斯向量，$f$ 为 $C^1$ 函数且导数可积，则 $E[X_i f(X)]=sum_k S_(i k) E[partial_k f(X)]$；由此经协方差插值得到 Slepian 型比较，并推出 Harper 的正态比较不等式。其二是光滑极大值：$F_tau(x)=tau^(-1) log sum_i exp(tau x_i)$ 与绝对值版本 $G_tau$ 以 $log abs(iota)/tau$ 的精度夹住极大值，$C^3$ 测试函数 $h_(tau,psi,z)$ 的各阶导数有显式 $ell^1$ 界；将其与高斯极大值的反集中不等式结合，可得协方差相差不超过 $Delta$、各方差有正下界 $c$ 的两个高斯分布下 $max_i abs(y_i)$ 的分布函数之差被一个只依赖 $c$ 的常数乘以 $Delta$ 与 $log abs(iota)$ 的显式函数控制。其三是 Savage 的多元 Mills 比。

#theorem[Savage 多元 Mills 比][
设 $iota$ 非空有限，$V$ 为对称正定协方差矩阵，$M=V^(-1)$，$a in bb(R)^iota$，$Delta_i=(M a)_i>0$。记 $F(a,V)=gamma(lr(\{x | forall i, x_i>a_i\}))$，$f_V$ 为相应密度，并令
$ cal(E)(a,M)=frac(1,2) sum_(i,j) frac(M_(i j)(1+delta_(i j)), Delta_i Delta_j). $
则
$ 1-cal(E)(a,M)<frac(F(a,V), f_V(a) product_i Delta_i^(-1))<1. $
]

#proof[
把上正象限概率写成平移后的积分表示 $F(a,V)=f_V(a) integral_(t>0) exp(-sum_i Delta_i t_i - t^T M t/2) dif t$，与 $product_i Delta_i^(-1)$ 比较并对指数项作一阶展开，二阶余项即 $cal(E)$。正漂移假设不可省略：一维 $a=-1$ 时上界右端为负。
]

关于高斯极大值，存在显式常数 $c_0>0$ 使 $c_0 sqrt(log abs(I))<=E[max_(i in I) g_i]$；更精确地，$(pi log 2)^(-1/2) sqrt(log abs(I))<=E[max_(i in I) g_i]<=sqrt(2 log abs(I))$，左端常数在 $abs(I)=2$ 时取等。Sudakov–Fernique 比较及其定量的协方差扰动界给出期望差的双侧估计，Vitale 指数不等式与 Borell–TIS 集中不等式则把次高斯尾部从有限指标集推广到几乎必然连续的高斯过程。

最后是等周理论。标准高斯等周轮廓函数定义为 $I(p)=phi(Phi^(-1)(p))$（$0<p<1$，其余处取 $0$）。它满足反射对称 $I(1-p)=I(p)$、微分恒等式 $I I''=-1$、全局凹性，以及
$ frac(1,2) m sqrt(log(1/m))<=I(p)<=2 sqrt(2) m sqrt(log(1/m)), quad m=min(p,1-p). $

#theorem[Borell–Sudakov–Tsirelson 高斯等周不等式][
设 $E$ 为有限维实内积空间，$K subset E$ 可测且 $0<gamma_E(K)<1$，$delta>=0$。记 $K_delta$ 为 $K$ 的闭 $delta$-邻域，则
$ gamma_E(K_delta)>=Phi(Phi^(-1)(gamma_E(K))+delta). $
特别地，若 $gamma_E(K)>=e^(-t^2)$，则 $gamma_E(K_(3t))>=1-e^(-t^2)$；等号由半空间取得。
]

#proof[
由轮廓函数的凹性与微分恒等式可得 Bobkov 两点不等式，并证明 $I$ 是满足该不等式的最大函数；将光滑化的 Bakry–Ledoux 泛函不等式先用于 $C^3$ 函数、再经距离函数的光滑逼近过渡到闭邻域，即得所求的轮廓不等式。
]

作为构造性偏差最小化的几何工具，还有 Šidák–Khatri 条带相关不等式：若 $K$ 为凸的原点对称集，则 $gamma_E(K inter lr(\{ abs(lr(chevron.l u, x chevron.r))<=lambda \}))>=gamma_E(K) gamma_1([-lambda,lambda])$；与之配套的结论包括多板多面体下界、$gamma_E(K)>=r$ 的对称凸体包含闭球 $overline(B)(0,r)$、子空间限制下测度的单调性以及单坐标缩放不等式。

== 生成函数与泛型链

设 $P in bb(R)[X]$ 且 $P(1) > 0$。定义多项式均值 $mu(P) = P'(1) / P(1)$ 与多项式方差 $sigma^2(P) = P''(1) / P(1) + mu(P) - mu(P)^2$。二者对乘法可加，即 $mu(P Q) = mu(P) + mu(Q)$、$sigma^2(P Q) = sigma^2(P) + sigma^2(Q)$，且 $mu$ 对非零数乘不变。对 $p in bb(R)$ 记 Bernoulli 因子 $F_p (X) = (1-p) + p X$；有限族 $(p_i)_(i in iota)$ 的 Poisson–binomial 律的概率生成函数正是 $product_(i in iota) F_(p_i)$ 的取值。

#theorem[Harper 分解][设 $P$ 在实数上完全分裂、系数非负且 $P(1) > 0$，其根按重数记为 $r_1, dots, r_m$。令 $p_i = (1 - r_i)^(-1)$，则 $P = P(1) product_(i=1)^m ((1-p_i) + p_i X)$，且 $mu(P) = sum_(i=1)^m p_i$；当 $P(1) = 1$ 时，$P$ 就是相应 Poisson–binomial 律的生成多项式。]

#proof[把 $P$ 写成 $c product_i (X - r_i)$ 并除以 $P(1) = c product_i (1 - r_i)$，每个因子化为 $(X - r_i)/(1 - r_i) = (1-p_i) + p_i X$；非负系数保证 $p_i$ 落在单位区间，均值公式由可加性给出。]

#theorem[Darroch 众数不等式][设 $0 <= p_i <= 1$，$m$ 为相应 Poisson–binomial 律的离散众数，即对一切 $k in bb(N)$ 有 $nu(lr(\{k\})) <= nu(lr(\{m\}))$。则 $abs(m - sum_(i in iota) p_i) < 1$。特别地，若均值 $sum_i p_i$ 为整数 $K$，则众数唯一且等于 $K$；二项分布是各参数相等的特例。]

#proof[先用互补对称性 $p_i mapsto 1 - p_i$ 以及剔除 $p_i in lr(\{0,1\})$ 的确定性试验，约化到 $0 < p_i < 1$；此时相邻项递推给出单点质量的对数凹性，与单侧上界 $m < sum_i p_i + 1$ 合并即得结论。]

对整数值随机变量 $X : Omega -> bb(Z)$，定义 Laurent 概率生成函数 $L_X (u) = integral_Omega u^(X(omega)) dif P$。它在 $u != 0$ 时把独立和与卷积变成乘法；取 $u = e^t$ 恢复矩母函数；若 $omega mapsto v^(X(omega))$ 在 $1$ 附近可积，则 $L_X$ 在 $1$ 处可微，导数为 $bb(E)[X]$。有限测度由其复值生成函数在单位圆上的取值唯一确定，也由实值函数在 $1$ 附近的芽确定。例如 Skellam 律的生成函数为 $exp(r_1 (u-1) + r_2 (u^(-1) - 1))$，故独立 Skellam 变量相加即速率相加。有限坐标集上，整数值随机向量 $X$ 的多元生成函数为 $integral_Omega product_(i in iota) u_i^(X_i (omega)) dif P$：在 $S$ 外令 $u_i = 1$ 得限制向量的生成函数，坐标独立时它分解为各坐标因子之积，沿 $u_i = w^(c_i)$ 求值恢复整数线性组合的一元生成函数，单位环面上的复值函数唯一确定有限测度。对取值于 $bb(N)^iota$ 的概率质量函数，多元生成函数 $G(x) = sum_(k in bb(N)^iota) p(k) product_i x_i^(k_i)$ 在 $abs(x_i) <= 1$ 时满足同样的边缘化与独立分解，其形式偏导级数给出坐标一阶矩。若有限测度的总质量最终有界，且其多元生成积分在 $(0, delta)^iota$ 上收敛，则相应概率测度沿任意滤子弱收敛，有下界的整数值格点亦然。

设实形式幂级数 $f = sum_n a_n X^n$ 在半径 $R > 0$ 的开圆盘内收敛，$a_n >= 0$，$a_0 > 0$，且某个正指标系数严格为正。对 $t in [0, R)$，指数倾斜给出 $bb(N)$ 上的质量 $a_n t^n / f(t)$。令 $phi(s) = log f(e^s)$，则 $phi'$ 与 $phi''$ 分别为倾斜分布的均值与方差，故均值严格递增，$t > 0$ 时方差严格为正。复值生成函数在闭单位圆盘上以总质量为界，并在开圆盘内严格收缩，只要正整数处有正质量；指数尾条件保证它在半径 $e^(beta^(-1))$ 的开圆盘上解析。单位立方体 $[0,1]^iota$ 上单调自映射的迭代收敛到最小不动点，它位于每个预不动点之下。

现在转向泛型链。设 $T$ 带距离或伪 $K$-拟度量 $d$。有限子集序列 $(S_n)$ 称为可容许的，若 $S_0$ 为单点、$S_n subset S_(n+1)$ 且 $abs(S_n) <= 2^(2^n)$。

#definition[泛型链泛函][对 $p > 0$，$gamma_p (T, d) = op("inf")_((S_n) "可容许") op("sup")_(t in T) sum_(n >= 0) 2^(n/p) op("inf")_(s in S_n) d(t, s)$。等价地可用嵌套分割序列定义 $gamma_alpha$，子集形式被分割形式控制，至多相差因子 $1 + 2^(1/p)$。]

该泛函对子集单调、对 Lipschitz 映射收缩、对距离正数倍齐次，并对距离之和次可加；有限集有 $gamma_1 (T,d) <= 4 D log abs(T)$，$D$ 为距离上界。

#theorem[Dudley 熵界][在伪 $K$-拟度量空间中，记 $N_0 = 1$、$N_(h+1) = 2^(2^(h+1))$，以 $e_n (T,d)$ 记内部覆盖熵数，则 $gamma_2 (T,d) <= (2 + 2 sqrt(2)) K sum_(h >= 0) 2^(h/2) e_(N_h) (T,d)$。一般 $gamma_alpha$ 也有二进熵界与连续 Dudley 积分界，反向不等式不成立。]

#proof[由各尺度的外部覆盖构造 Voronoi 细化的嵌套分割序列，使其第 $h+1$ 层胞腔的直径由 $e_(N_h)$ 控制，再逐项求和。]

高斯一侧的基本工具是 Cameron–Martin 平移恒等式，它给出对称可测集 $K$ 的位移下界 $gamma(y + K) >= e^(-norm(y)^2/2) gamma(K)$；对偶 Sudakov 界断言单位欧氏球中关于半范数 $p$ 的 $2 epsilon$-分离集满足 $abs(F) <= 2 exp(2 (bb(E)[p(g)] / epsilon)^2)$；Borell–TIS 给出有限高斯上确界的集中；Sudakov 下界为 $w(A) >= a sqrt(log abs(A)) / 200$，$a$ 为两两欧氏距离的下界。

#theorem[主化测度定理][设 $T subset bb(R)^d$ 有界，$d_mu (x,y) = sqrt(sum_i mu_i (x_i - y_i)^2)$，$g$ 为各坐标独立、方差为 $mu_i$ 的高斯向量。则存在绝对常数 $c_1, c_2 > 0$ 使 $c_1 gamma_2 (T, d_mu) <= bb(E)[op("sup")_(t in T) lr(chevron.l g, t chevron.r)] <= c_2 gamma_2 (T, d_mu)$，且 $gamma_2$ 在取凸包下不变。]

#proof[下界由对偶 Sudakov 装填界与增长条件构造的可容许分割序列得到，上界是泛型链上确界不等式用于标准高斯过程的结果；有限集情形用抽象分割定理，一般有界集另行过渡。]

#theorem[两距离 Bernstein 链式不等式][设 $(X_t)_(t in T)$ 为有限非空指标集上的过程，$d_1, d_2$ 为伪度量，并且只要 $r d_1 (s,t) <= u$ 与 $r d_2 (s,t)^2 <= u^2$ 成立，就有 $P(u <= abs(X_s - X_t)) <= 2 e^(-r)$。则对一切 $u > 0$，
$ P(128 (u^2 gamma_1 (T, d_1) + u gamma_2 (T, d_2)) < op("sup")_(s,t in T) abs(X_s - X_t)) <= 128 e^(-u^2) $，
且 $bb(E)[op("sup")_(s,t in T) abs(X_s - X_t)] <= 256 (gamma_1 (T, d_1) + gamma_2 (T, d_2))$。纯亚高斯增量尾对应 $d_1 = 0$。]

#proof[沿可容许序列把增量分解为链式和，逐层用 Bernstein 尾界并对各层的选择作并界，再对参数积分得到期望界。]

对有界矩阵集 $cal(A)$ 与标准高斯向量 $xi$，令 $Z = op("sup")_(A in cal(A)) abs(norm(A xi)_2^2 - norm(A)_F^2)$。有限矩阵集上有 $L^p$ 界 $(bb(E)[Z^p])^(1/p) <= 21000 E + 64 sqrt(p) V + 256 p U$，$p >= 1$，其中 $E, V, U$ 由算子范数距离与 Frobenius 范数距离的链式泛函及算子半径给出；由此得到尾界 $P(Z >= 252000 E + t) <= 2 exp(- op("min")(t^2 / V^2, t / U) / 5000000)$，实与真复情形均成立。若有界集 $T$ 满足逐点非负性 $op("sup")_(t in T) lr(chevron.l t, g chevron.r) >= 0$ 且其高斯期望严格为正，则 $T$ 可被至多 $L$ 个闭半空间覆盖，$L$ 为绝对常数，两个假设都不可去。均匀 $p$-凸性给出欧氏球上的 $ell_2$ 熵链式界，增长泛函方法把 $gamma_2$ 的上界归结为分离集族的增长条件。

== 图模型：条件独立、分离准则与精确推断

设 $V$ 为顶点集，$alpha_v$ 为 $v$ 的状态空间，$x = (x_v)_(v in V)$ 为配置。三元关系 $I(A,B,C)$ 表示给定 $C$ 时 $A$ 与 $B$ 独立；在概率测度 $mu$ 下它由子 $sigma$-代数条件期望的乘法性刻画，在标准 Borel 空间上与通常的条件独立一致。

#definition[图胚与分离][称 $I$ 为半图胚，若它满足平凡性、对称性、分解、弱并与收缩；再满足交公理时称为图胚。在无向图 $G$ 中，$C$ 分离 $A$ 与 $B$ 是指从 $A$ 到 $B$ 的每条路都经过 $C$。]

在有向图 $D$ 中，给定 $C$ 的活跃迹是骨架中的一条路，其端点与非对撞的内部顶点都不在 $C$ 中，而对撞顶点都是 $C$ 的后代；$A$ 与 $B$ 给定 $C$ d-分离，是指不存在连接二者的活跃迹。记 $"an"(S)$ 为祖先闭包，$D^m$ 为把每个顶点的父集连成团的道德图。

#theorem[祖先道德化][设 $D$ 为无环有向图。则 $A$ 与 $B$ 给定 $C$ d-分离，当且仅当 $C$ 在诱导子图 $D["an"(A union B union C)]$ 的道德图中分离 $A$ 与 $B$。]

活跃迹可以擦去回路，故只需考虑简单路；道德化把对撞顶点与其父顶点连边，活跃迹恰好对应道德图中的路。因此 d-分离构成组成图胚并满足弱传递性。沿拓扑序 $sigma$ 取递归基 $lr(\{ sigma_k \}, \{ sigma_i : i < k \} without "pa"(sigma_k), "pa"(sigma_k))$，则两两不交的 $(A,B,C)$ d-分离，当且仅当它可由递归基经半图胚公理推出，也当且仅当所有在递归基上为零的多拟阵秩函数在它上面取零条件互信息。任何未 d-分离的三元组都能由某个离散贝叶斯网络实现。

#theorem[无向 Markov 性质的等价][设 $V$ 有限，$I$ 为图胚，则 $I$ 关于 $G$ 的全局、局部与成对 Markov 性质彼此等价。]

全局推出局部、局部推出成对只用半图胚公理，反向反复用交公理把分离集收缩到邻居。严格正的离散分布自动满足交公理，故上述等价对它成立；非严格正的对角分布满足成对性质却破坏局部性质，正性不可省。Hammersley–Clifford 定理给出更强的刻画。

#theorem[Hammersley–Clifford][设 $p$ 为有限乘积空间上的严格正概率分布。则 $p$ 可按 $G$ 的团分解为正因子，当且仅当 $p$ 满足关于 $G$ 的全局 Markov 性质。]

证明时固定参考配置 $x_0$，令 $phi_C (x) = sum_(A subset.eq C) (-1)^(|C| - |A|) log p(x_A, x_(0, V without A))$；Möbius 反演给出 $log p(x) = sum_C phi_C (x)$，正性与成对 Markov 性质迫使非团上的 $phi_C$ 恒为零。无需正性，团分解总能推出全局 Markov 性质；四圈上的 Moussouris 分布虽有零点并满足全局性质，却无非负团分解。给定树分解，分解树中的分离集在 $G$ 中仍分离相应的包并，全局 Markov 分布于是按极大团边缘与分离集边缘之比分解；弦图与距离幂弦图都有这样的规范结树，四圈上的 Ising 分布表明弦性必要。

因子图是变量节点与因子节点间的二部图，局部正因子生成的 Gibbs 分布在素图上满足全局 Markov 性质。

#theorem[树上的精确消息传递][在树形因子图上，sum-product 消息从单位消息出发，至多 $lr(("diam" + 1)/2)$ 轮后稳定到子树消息，所得单点、边与簇信念等于精确边缘；在森林上，min-sum 信念等于最小能量边缘。]

消息递归沿去掉一条边后的子树归纳，恰好是子树上的求和或取极小；直径控制传播轮数，团簇情形再用运行交性质拼成整体边缘。两个算法在有圈图上都不再精确：三角形上的单位消息是不动点，边信念却不与精确边缘成比例。森林上的 min-sum 递归在唯一全局极小处严格取到最小。对二元校验因子，sum-product 消息差恰好满足双曲正切递归；Levi 图无四圈等价于任意两个因子至多共享一个变量。收敛性由 Hilbert 射影度量给出：严格正核的 Birkhoff 系数 $tau(K) < 1$，故 $d_H (K x, K y) <= tau(K) d_H (x, y)$；多输入情形取谱半径小于 $1$ 的非负矩阵 $B$，迭代收敛到不动点。

#theorem[高斯精度零][设 $X$ 服从协方差矩阵 $S$ 正定的多元高斯分布，$i != j$。则 $X_i$ 与 $X_j$ 在给定其余坐标时条件独立，当且仅当 $(S^(-1))_(i j) = 0$。]

密度配方后，$x_i x_j$ 的交叉项只来自精度矩阵，其系数为零当且仅当密度按其余坐标分离。边缘独立由协方差零元刻画：$X_i$ 与 $X_j$ 独立当且仅当 $S_(i j) = 0$。三点链上两端给定中点时条件独立却不边缘独立。非邻接对为零的正定精度矩阵成凸锥。

最后考虑忠实性。条件概率表的自由参数排成开单纯形的乘积，条件独立给出的偏差是参数的多项式；未 d-分离的三元组给出非零多项式，故不忠实的参数是 Lebesgue 零测集。两个无环有向图 Markov 等价，当且仅当骨架相同且非屏蔽对撞相同，也当且仅当可由有限次覆盖弧反转互相得到；等价类的公共部分即本质图，由模式图经 Meek 的前三条定向规则达到，并对第四条规则封闭。

== Haar 分解、Grothendieck 不等式与次椭圆扩散

设 $bb(F)$ 为 $bb(R)$ 或 $bb(C)$。对非零向量 $v in bb(F)^(m+1)$，Householder 反射 $H(v)$ 是把 $v$ 送到 $norm(v)_2 e_0$ 的酉矩阵；更一般地，$H_k(v) = "diag"(I_k, H(v[k:]))$ 固定前 $k$ 个坐标，只在后缀上作反射。逐坐标消零投影 $Z_k = I - e_k e_k^top$ 给出矩阵行、列替换的分解 $R_k(A, w) = e_k w^top + Z_k A$ 与 $C_k(A, u) = u e_k^top + A Z_k$，而块对角嵌入把 $U(n-r)$ 提升为 $U(n)$ 的子群。这些代数恒等式是下述 Haar 分解的基础。

#theorem[Stewart–Mezzadri 单步分解][
设 $mu_g$ 是 $bb(F)^(m+1)$ 上 $U(m+1)$-不变的概率测度，且 $mu_g(lr(\{ 0 \})) = 0$。则存在酉矩阵 $V in U(m+1)$，使映射
$ (g, Q) |-> V "blk"_1(Q) H(g) $
把 $mu_g times "Haar"(U(m))$ 推前为 $U(m+1)$ 上的 Haar 概率测度。
]

#proof[反射把 $g$ 的方向化为标准基向量，于是 $U(m+1)$ 的作用分解为正交补上的 $U(m)$ 作用与一个反射，再由 Haar 测度的右不变性及 $mu_g$ 的不变性即得结论。]

把同一构造限制在后缀上并配合块尾嵌入，可得第 $r$ 步的条件分解，其中右酉矩阵可以依赖于外加的随机元。与之相配，独立同分布的高斯矩阵在把某一行或某一列替换为独立的同分布行或列之后分布不变，实、复两种情形分别给出 Ginibre 系综的相应结论。

#definition[割值与半正定松弛值][
对实矩阵 $A = (A_(i j))$，令
$ "cut"(A) = sup_(x_i, y_j in lr(\{ plus.minus 1 \})) sum_i sum_j A_(i j) x_i y_j $，
$ "sdp"(A) = sup_(d, norm(u_i) = norm(v_j) = 1) sum_i sum_j A_(i j) lr(chevron.l u_i, v_j chevron.r) $，
其中第二个上确界取遍 $bb(R)^d$ 中的单位向量族。实 Grothendieck 常数定义为 $K_G = sup_n sup_("cut"(A) > 0) "sdp"(A) / "cut"(A)$。
]

由多线性性，$"cut"(A)$ 控制一切满足 $abs(x_i) <= 1$、$abs(y_j) <= 1$ 的双线性型，且 $1 <= K_G <= 8$。

#theorem[算子 Grothendieck 不等式][
设 $(Omega, mu)$ 为测度空间，$A : L^infinity(mu) -> L^1(mu)$ 为有界线性算子。令 $"cut"(A)$ 为 $integral (A f) g dif mu$ 对可测符号函数 $f, g$ 的上确界，$"sdp"(A)$ 为同一表达式对取值于某个实 Hilbert 空间单位球的可测映射按坐标展开后的上确界。则
$ "sdp"(A) <= K_G "cut"(A) $，
且常数是最优的。
]

#proof[先在有限计数空间上把矩阵不等式用于 Gram 矩阵的坐标展开，再用可测逼近过渡到一般测度空间；最优性由有限维矩阵情形取上确界得到。]

标准高斯空间 $L^2(gamma_n)$ 上的多重指标 Hermite 基给出正交分解：记 $cal(H)_k$ 为由总次数为 $k$ 的 Hermite 多项式张成的有限维子空间，$Pi_k$ 为到它的正交投影，则 $sum_k norm(Pi_k f)^2 = norm(f)^2$，且每个 $Pi_k$ 与正交矩阵的复合交换。对有界系数序列 $(c_k)$，算子 $A = sum_k c_k Pi_k$ 给出从 $L^infinity(gamma_n)$ 到 $L^1(gamma_n)$ 的 Hermite 投影博弈；其半正定松弛值可由谱范数控制，并在维数增大时收敛到由系数序列决定的极限。若函数只依赖第零个坐标，则其三阶 Hermite 投影的范数由一维高斯积分显式给出；特别地，支集落在条带 $abs(x_0) < C$（$C <= 1$）内的函数，其三阶投影的 $L^2$ 范数被该条带的一维高斯概率控制。

#definition[抛物型 Hörmander 条件][
设 $V_0$ 与 $(V_k)_(k in kappa)$ 是实赋范空间 $E$ 上的光滑向量场。归纳地令 $cal(B)_0 = lr(\{ V_k | k in kappa \})$，并由 $cal(B)_r$ 加上 $V_0$、$V_k$ 与其中元素的一次李括号生成 $cal(B)_(r+1)$。若对每个 $x in E$ 存在 $r in bb(N)$，使 $lr(\{ W(x) | W in cal(B)_r \})$ 张成 $E$，则称该向量场族满足抛物型 Hörmander 条件。
]

向量场沿方向的作用记作 $V F$，二阶 Stratonovich 生成元为 $L F = V_0 F + (1/2) sum_k V_k (V_k F)$，李括号满足 $[V, W] F = V(W F) - W(V F)$。Kolmogorov 的例子 $V_0(q, p) = (p, 0)$、$V_k = (0, 1)$ 满足上述条件。在有限维坐标空间 $bb(R)^iota$ 上，取两个不同坐标 $i_- != i_+$ 作为边界并分别接温度 $T_-, T_+ > 0$ 的 Ornstein–Uhlenbeck 热浴，体相由保守线性场与斜对称场给出，在 $i_+$ 处施加时变强迫，由此得到边界驱动的 Langevin–Hamiltonian 扩散。其生成元与二阶 Stratonovich 算子逐点一致，并把光滑且具有多项式增长的可观测量类映入自身。由两个边界基向量出发、经线性漂移矩阵的转置与噪声矩阵反复作用生成的可控子空间，在抛物型 Hörmander 条件下于 $abs(iota)$ 步内张成全空间。

#theorem[Malliavin Gram 矩阵的严格正定性][
考虑线性矩阵方程 $dif Phi_t = (M + (1/2) sum_k N_k^2) Phi_t dif t + sum_k N_k Phi_t dif W_t^((k))$，$Phi_0 = I$，并令 $Psi_t = Phi_t^(-1)$、$K_t = integral_0^t Psi_s Q Psi_s^top dif s$。若相应向量场族满足抛物型 Hörmander 条件，则对每个 $t > 0$，$K_t$ 几乎必然正定，其最小特征值的小球概率以超多项式速度衰减，从而 $K_t$ 的逆具有任意有限阶的负矩。
]

#proof[单步 Norris 估计给出可控词过程在嵌套中点区间上的定量小偏差界，沿可控词层级迭代得到固定方向的小球估计，再用单位球面上的有限网格把方向一致化。]

条件高斯律的均值为 $Phi_t (x + integral_0^t Psi_s b(s) dif s)$，协方差为 $Phi_t K_t Phi_t^top$，二者给出转移核的高斯密度。演化的密度关于空间与时间光滑，具有高斯下界与有限的 Fisher 信息，并满足生成元与其形式伴随的对偶 $integral (L_s F) rho_s = integral F (L_s^* rho_s)$。

#theorem[等温无强迫演化的 H 定理][
设 $T_- = T_+$ 且边界强迫恒为零。沿光滑 Fokker–Planck 密度演化 $(mu_t, f_t)$，相对熵 $H_(nu_(T_+))(f_t) = integral f_t log f_t dif nu_(T_+)$ 关于 $t$ 单调不增，并且
$ integral cal(Q) dif mu_t <= T_+ abs(iota) log 2 + 2 T_+ H_(nu_(T_+))(f_t) $。
]

#proof[把 Dynkin 恒等式与 Kipnis–Landim 变分不等式沿时间积分，并利用总耗散的非负性。]

平稳态给出生成元平稳测度；等温时恒等于一的密度是平衡态；两浴模型在恒定强迫 $tau_0$ 下的平稳态是偏移高斯乘积测度，其熵产生为 $2 tau_0^2 / T$。

最后，令 $a_alpha = (alpha integral_0^infinity (1 - cos x) x^(-(alpha + 1)) dif x)^(-1 / alpha)$。当 $0 < alpha < 2$ 时该积分收敛且严格为正，并可由分部积分化为振荡积分 $lim_(R -> infinity) integral_0^R x^(-alpha) sin x dif x$。结合对称的 log-Pareto 采样密度、满足 $bb(E)[abs("Re" g)^alpha] = 1$ 的各向同性复高斯，以及高斯、指数与 Bernoulli 部分和的几乎必然增长界和偶数矩估计，这些常数给出调和化 $alpha$-稳定 LePage 级数表示的构造要素。

== 最长递增子序列的渐近规律

设 $sigma in frak(S)_N$ 为 $N$ 元置换，记 $"LIS"(sigma)$ 与 $"LDS"(sigma)$ 分别为其最长递增子序列与最长递减子序列的长度。对任意两个下标 $i < j$，$sigma(i)$ 与 $sigma(j)$ 的关系非增即减，把全部下标按这两种关系归类便得到 Erdős–Szekeres 对偶不等式
$ N <= "LIS"(sigma) "LDS"(sigma). $
若 $ell_N$ 表示均匀随机置换的 $"LIS"$ 的期望，则由此有 $sqrt(N) <= ell_N$；直接枚举可得 $ell_2 = 3/2$。

平面上点的递增链是上述置换情形的几何版本。

#definition[平面递增链与测度最长递增链][平面上的有限点集 $S$ 称为严格递增链，如果其中任意两个不同的点 $p != q$ 都满足 $p_1 < q_1 and p_2 < q_2$，或者反向的两个严格不等式同时成立；$S$ 中最长严格递增链的基数记为 $"LIS"_("pt")(S)$。对点配置 $X_1, dots, X_N$，当各点的横坐标与纵坐标两两不同时，把各点按横坐标排序、再取其纵坐标的秩，所得置换的 $"LIS"$ 恰为 $"LIS"_("pt")(X_1, dots, X_N)$。

为处理随机点过程，再把这一长度定义在测度上。设 $mu$ 为 $bb(R)^2$ 上的测度，$a < b$，$c < d$。把半开矩形 $[a, b) times [c, d)$ 等分为 $2^m times 2^m$ 个半开小格，某个小格上 $mu$ 的质量至少为 $1$ 时赋权 $1$，否则赋权 $0$；记 $"LIS"_m (mu)$ 为该权网格上最长严格递增链的权，并令
$ "LIS"("meas")(mu) = sup_(m >= 0) "LIS"_m (mu). $
这一构造关于 $mu$ 单调且可测；对有限个 Dirac 质量之和，它与点集意义下的 $"LIS"_("pt")$ 完全一致。]

#lemma[Efron–Stein 方差界][设网格上的权由相互独立的 Bernoulli 随机变量给出，$L$ 为其最长严格递增链的权，则
$ "Var"(L) <= bb(E)[L]. $
对有限强度矩形上的 Poisson 随机测度 $N$，同样有 $"Var"("LIS"("meas")(N)) <= bb(E)["LIS"("meas")(N)]$。]

#proof[逐个重采样各格点的变量并应用 Efron–Stein 不等式。把单个格点的权改变至多 $1$，最长链的权至多改变 $1$，故各坐标的影响被 $1$ 控制，求和即得结论；测度情形由二进网格的 $L^2$ 逼近与单调收敛得到。]

齐次情形常经由 Poisson 化来研究。设 $Phi(T)$ 为强度 $T^2$ 的齐次 Poisson 点过程在单位正方形上的 $"LIS"("meas")$ 的期望。Burke 平稳性给出上界 $Phi(T) <= 2T$，而超可加性 $Phi(s) + Phi(t) <= Phi(s + t)$（$s, t >= 0$）由 Fekete 引理给出极限斜率 $c in [0, 2]$；结合上面的方差界与变分下界，可把这个斜率确定为 $2$。

#theorem[齐次 Poisson 情形的渐近常数][对强度 $T^2$ 的齐次 Poisson 点过程，有
$ Phi(T) / T -> 2 quad (T -> infinity). $
更一般地，在任意非退化矩形上，当强度趋于无穷时，$"LIS"("meas")$ 依概率集中在其期望的渐近值附近。]

#proof[上界即 Burke 平稳性给出的 $Phi(T) <= 2T$；下界由单调盒分割的变分逼近给出，方差界则把期望的收敛提升为依概率收敛。]

非齐次情形由一个变分常数刻画。

#theorem[Deuschel–Zeitouni 定理][设 $rho$ 为 $[0, 1]^2$ 上 $C^1$ 且有正下界的概率密度，$X_1, X_2, dots$ 独立同分布、密度为 $rho$。则
$ N^(-1/2) "LIS"_("pt")(X_1, dots, X_N) -> K_rho quad (N -> infinity) $
依概率收敛，其中
$ K_rho = sup_(phi in cal(A)) 2 integral_0^1 sqrt(rho(phi(t)) phi_1'(t) phi_2'(t)) dif t, $
$cal(A)$ 为连接 $(0, 0)$ 与 $(1, 1)$ 的坐标单调不减的 $C^1$ 路径全体。]

#proof[把点过程 Poisson 化后，变分泛函分别给出上下界：下界来自单调盒分割的 Riemann 逼近，上界来自量子化的切片链模板；Poisson 侧的 Chernoff 尾界与 thinning 耦合再把结论转回独立同分布情形。]

变分常数满足 $K_rho >= 2 sqrt(c)$，其中 $c$ 是 $rho$ 在 $[0,1]^2$ 上的正下界，因而严格为正；特别地 $K_1 = 2$。上确界也可在 Lipschitz 的坐标单调路径上取。取 $rho equiv 1$ 并把点按横坐标排序，即得均匀置换的对应结论。

#theorem[Vershik–Kerov–Logan–Shepp 定理][设 $sigma_N$ 为 $N$ 元均匀随机置换，$ell_N$ 为 $"LIS"(sigma_N)$ 的期望，则
$ ell_N / sqrt(N) -> 2, quad (ell_N - 2 sqrt(N)) / sqrt(N) -> 0. $
]

#proof[由 Deuschel–Zeitouni 定理与 $K_1 = 2$ 得 $N^(-1/2) "LIS"(sigma_N) -> 2$ 依概率；再由 Poisson 化与方差界给出的 $L^2$ 控制得到期望的渐近。]

#example[奇异情形][若把均匀分布换成支撑在对角线上的奇异测度 $u |-> (u, u)$ 所诱导的测度，则独立同分布的 $N$ 个点几乎必然排成一条长度为 $N$ 的递增链，故 $N^(-1/2) "LIS"_("pt")$ 不依概率收敛到任何有限常数；相应地零密度给出 $K_0 = 0$。这说明变分常数严格为正依赖于密度的正下界。]

== 独立性的精细结构与极限理论

在概率空间 $(Omega, mu)$ 上，称指标族 $(X_i)_(i in iota)$ 是 $K$ 元独立的，如果它在每个基数为 $K$ 的有限指标集上相互独立。相互独立等价于对一切 $K$ 的 $K$ 元独立，在概率空间上 $2$ 元独立就是两两独立。该性质对重排与可测后复合封闭，并向下单调。分层是严格的：$K$ 个独立 Rademacher 变量添上其乘积，是 $K$ 元独立的，却非 $K + 1$ 元独立。

#definition[k 元独立散列族][设 $beta$ 为有限可测空间。随机函数 $H : Omega -> (alpha -> beta)$ 称为 $k$ 元独立散列族，如果求值族 $(H(omega, x))_(x in alpha)$ 是 $k$ 元独立的，且每个 $H(dot, x)$ 在 $beta$ 上均匀分布。]

散列族对平衡后复合与丢弃辅助种子分量封闭。对至多 $k$ 个互异点 $x_1, dots, x_m$ 与子集 $A_j subset beta$，联合事件的概率恰为 $product_(j=1)^m abs(A_j) / abs(beta)$。有限集 $S$ 中被散列到 $y$ 的元素个数的期望为 $abs(S) / abs(beta)$。

#theorem[有限域上的显式构造][设 $K$ 为有限域，$k >= 1$。在 $k$ 个互异点上对次数小于 $k$ 的多项式求值是系数到取值的双射；取均匀随机系数并接上纤维大小恒为 $abs(K) / abs(beta)$ 的平衡投影，即得 $k$ 元独立散列族。特别地，存在从 $n$ 元集到 $bb(F)_(2^ell)$ 的 $k$ 元独立散列族，其种子取自二元域 $bb(F)_(2^r)$，$r = max(ell, ceil(log_2 n))$，种子数为 $2^(k r)$。]

#proof[多点求值是 Vandermonde 型线性同构，故均匀系数给出均匀取值；等纤维投影保持边缘均匀性。]

图 $G$ 的 $k$ 次距离幂以 $d_G (u, v) <= k$ 且 $u != v$ 为邻接。称 $G$ 是随机场 $X$ 的强依赖图，如果每个 $X_v$ 可测，且不相邻的两个有限指标块所生成的块 $sigma$ 代数相互独立；以距离幂替代 $G$ 即得 $k$ 独立。整数直线图上的 $m$ 块因子律是平稳且 $(m - 1)$ 独立的。

#theorem[局部有限强依赖图上的零一律][设 $G$ 局部有限，概率空间上的随机场 $X$ 以 $G$ 为强依赖图。则由全体 $X_v$ 生成的余有限尾 $sigma$ 代数中的事件，概率只能取 $0$ 或 $1$；对 $k$ 独立随机场同样成立。]

#proof[有限块的不相邻独立性沿余有限滤子提升到不相交的无限块，再用有限支撑的块逼近尾事件。]

沿两两不交的指标映射抽取的元组与互不重叠的连续窗口，仍构成独立同分布族，故正概率事件沿这样的窗口族几乎必然无穷多次出现。前缀滤子下，有限停时后的轨道仍是独立同分布序列。

#theorem[Lévy 与 Hoffmann–Jørgensen 极大不等式][设 $X_1, dots, X_n$ 为相互独立的随机向量，取值于第二可数的 Borel 半赋范加法群，记 $S_k = sum_(i<k) X_i$，$M = max_(k<=n) norm(S_k)$，$N = max_(i<n) norm(X_i)$。若各 $X_i$ 对称，则对 $t > 0$ 有
$ mu(lr(\{ M > t \})) <= 2 mu(lr(\{ norm(S_n) > t \})), quad mu(lr(\{ N > t \})) <= 2 mu(lr(\{ norm(S_n) > t \})) . $
一般情形下，对 $s, t > 0$ 有
$ mu(lr(\{ norm(S_n) > 2 t + s \})) <= mu(lr(\{ N > s \})) + 8 mu(lr(\{ norm(S_n) > t \}))^2 . $
]

#proof[对称情形用反射论证；一般情形将和式按最大模分解为中项与尾项，并用独立性控制中项。]

常数 $2$ 最优，对称性不可去，相应的 $L^q$ 矩形式由尾递推得到。若事件族两两拟独立，即 $mu(E_i inter E_j) <= C mu(E_i) mu(E_j)$，且测度级数发散，则 $C^(-1) <= mu(op("limsup") E_n)$，两两独立时即得第二 Borel–Cantelli 引理。

#theorem[独立和的极限定理][设 $(X_k)_(k in bb(N))$ 为相互独立的实随机变量。若它们同分布，则样本平均依概率收敛于 $m$ 当且仅当 $n mu(abs(X_0) > n) -> 0$ 且截断期望收敛于 $m$。若它们中心化、平方可积且 $sum_k op("Var")(X_k) / (k+1)^2 < infinity$，则几乎必然有 $n^(-1) sum_(k<n) X_k -> 0$。若它们同分布、中心化且有界，则几乎必然有 $op("limsup")_(n -> infinity) (sum_(k<n) X_k) / sqrt(2 n log log n) = sqrt(op("Var")(X_0))$。]

#proof[弱律由截断、Chebyshev 不等式与对称化给出，必要性用到 Ottaviani 极大不等式；强律由极大不等式与 Kronecker 引理得到；重对数律结合尾部估计与分块论证。]

四阶矩不等式给出 Hsu–Robbins 完全收敛：同分布平方可积时偏差概率级数可和，且该条件不可减弱。在 Banach 空间中，Rademacher 型 $p$ 的矩不等式给出 Woyczyński 强律，而 $B$ 凸性恰是二阶矩一致有界时强律成立的条件。

#theorem[正关联与负关联][设 $P$ 为概率测度。实值族称为正关联的，如果不相交有限块上的非降可测函数的协方差非负；此时方差超可加，且 Newman 的特征函数不等式给出
$ norm(phi_(sum_(j in s) X_j)(t) - product_(j in s) phi_(X_j)(t)) <= (1/2) sum_(j in s) sum_(h != j) abs(op("Cov")(X_j, X_h)) t^2 . $
预序空间上的族称为负关联的，如果不相交有限块上的非降可测函数的协方差非正；此时方差次可加，上、下正交事件的概率均不超过相应乘积。]

#proof[正关联情形由 Chebyshev 单调协方差不等式与逐坐标 Lipschitz 分解得到，再展开特征函数；负关联情形由对不相交块的归纳与条件化得到。]

相互独立的族既正关联也负关联，正关联族若两两不相关则必相互独立。多元超几何分布与多项分布的计数向量都是负关联的，故非负单调函数的乘积期望与和的矩母函数均不超过逐坐标乘积。

在单位区间上，整数倍伸缩保持均匀测度；第 $p$ 层二进胞腔指标与 $2^(-p)$ 周期函数独立，故粗尺度二进滤子与细尺度周期观测量独立。Kolmogorov–Smirnov 距离对卷积压缩，因而对独立和次可加。条件独立下，双线性映射与矩阵作用的条件期望可分解。

== 独立随机变量级数的收敛与无限卷积

设 $(Omega, cal(F), P)$ 为概率空间，$E$ 为有限维实内积空间（必要时取 $E = bb(R)^d$），$(X_k)_(k in bb(N))$ 为取值于 $E$ 的随机向量，其分布记为 $eta_k$，部分和记为 $S_n = sum_(k<n) X_k$。对 $epsilon > 0$ 与 $k in bb(N)$，严格预退出事件
$ lr({ omega in Omega | forall j <= k, norm(S_j(omega)) < epsilon }) $
记录部分和直至时刻 $k$ 始终留在半径 $epsilon$ 的球内，它与其非严格变体都关于 $k$ 递减。开球截断映射把球内的点保持不变、球外的点映为 $0$，闭球截断则把闭球外的全部质量移到原点。

#definition[无限卷积][
设 $(eta_k)_(k in bb(N))$ 为 $E$ 上的概率测度序列。其第 $n$ 个顺序卷积为 $eta_0 * ... * eta_(n-1)$，$n = 0$ 时取 $delta_0$。若该序列依弱拓扑收敛于概率测度 $mu$，则称 $mu$ 为 $(eta_k)$ 的无限卷积。若独立随机向量 $X_k$ 的分布为 $eta_k$，则 $S_n$ 的分布恰为第 $n$ 个顺序卷积，其特征函数为各 $eta_k$ 特征函数之积。弱拓扑为 Hausdorff 时极限唯一，沿连续线性映射推送保持这种收敛。
]

分部求和给出 Cesàro 平均 $A_L = frac(1, L) sum_(l=1)^L a_l$、Fejér 平均 $F_L = frac(1, L) sum_(l=1)^L frac(L - l, L) a_l$ 与 Riesz 平均之间的精确关系 $A_L - F_L = frac(1, 2) R_L$；于是在实半赋范空间中，收敛序列的 Cesàro 平均收敛到同一极限，而 Cesàro 平均、Riesz 平均与 Fejér 平均的收敛性彼此等价，极限只差常数因子。对任意复序列与任意移位参数 $L >= 1$，van der Corput 基本不等式用长度为 $L$ 的移位相关和与范数平方和控制部分和的模平方，不需要任何有界性假设。对单位模复数的部分积 $T_N$，Robbins 恒等式给出二阶矩的精确表达式，取期望后不需独立性即得
$ bb(E) abs(T_N)^2 = frac(1, N) + frac(2, N^2) sum_(n=1)^N sum_(k=1)^(n-1) op("Re") bb(E)[product_(j=k)^(n-1) W_j] $；
独立时右端由各 $abs(bb(E) W_j)$ 控制，若 $abs(bb(E) W_j) <= A < 1$，则 $bb(E) abs(T_N)^2 <= frac(1 + A, (1 - A) N)$。

#lemma[Kolmogorov 极大不等式][
设 $X_0, ..., X_(N-1)$ 相互独立、零均值且平方可积。则对任意 $epsilon > 0$，
$ P(op("max")_(k<N) norm(S_k) >= epsilon) <= frac(1, epsilon^2) sum_(k<N) bb(E) norm(X_k)^2 $。
同一结论对任意区间 $[n, n+M]$ 上的部分和成立，并可写成乘积形式与比值形式。
]
#proof[在首次越界时刻截断前缀，可使截断后的增量条件均值为零，于是各截断前缀在 $L^2$ 中两两正交；对范数平方积分并用 Markov 不等式即得。]

Ottaviani 极大不等式则不需要矩条件：只要各尾和满足 $P(norm(sum_(i=k)^(N-1) X_i) >= alpha) <= c$，最大部分和的尾概率就由 $c$ 与单个部分和的尾概率控制，其对称形式取 $beta = alpha$。

#theorem[Khinchin–Kolmogorov 单级数定理][
设 $(X_k)_(k in bb(N))$ 相互独立、零均值且平方可积。若 $sum_k bb(E) norm(X_k)^2 < infinity$，则部分和 $S_n$ 几乎必然收敛。反之，若 $(X_k)$ 几乎必然一致有界、中心化且部分和几乎必然收敛，则 $sum_k bb(E) norm(X_k)^2 < infinity$。
]
#proof[正向由极大不等式与 Borel–Cantelli 引理得到：尾部方差的可和性使 $P(op("max")_(n <= k <= m) norm(S_k - S_n) >= epsilon)$ 可和，故部分和几乎必然为 Cauchy 列。反向对停时前缀应用正交性，并结合有界性估计。]

#theorem[Kolmogorov 三级数定理][
设 $(X_k)$ 为 $bb(R)^d$ 上相互独立的随机向量，$B$ 为 $0$ 的任意有界 Borel 邻域，并令
$ tilde(X)_k = cases(X_k & "若" X_k in B, 0 & "否则") $。
则 $S_n$ 几乎必然收敛当且仅当以下三条同时成立：$sum_k P(X_k in.not B) < infinity$；$sum_k bb(E) tilde(X)_k$ 在 $bb(R)^d$ 中收敛；$sum_k op("Var")(tilde(X)_k) < infinity$。
]
#proof[充分性：越界事件只发生有限多次，故截断变量与原变量几乎处处相同，其中心化部分满足单级数定理的条件。必要性：取独立副本作对称化，由预退出事件与零一律推出越界概率可和，再用极大不等式及其逆估计得到截断均值级数收敛与截断方差可和。]

测度层面的对应结论是 Jessen–Wintner 定理。记测度均值 $bb(E)(eta) = integral x dif eta(x)$、方差 $V(eta) = integral norm(x - bb(E)(eta))^2 dif eta(x)$，在 Hilbert 空间上有 $V(eta) = integral norm(x)^2 dif eta(x) - norm(bb(E)(eta))^2$。对 $r > 0$ 令闭球截断 $eta_(k,r) = eta_k|_(overline(B)_r) + eta_k(overline(B)_r^c) delta_0$，其中 $overline(B)_r = lr({ x | norm(x) <= r })$。则 $(eta_k)$ 的无限卷积存在当且仅当 $sum_k eta_k(overline(B)_r^c) < infinity$、$sum_k bb(E)(eta_(k,r))$ 收敛且 $sum_k V(eta_(k,r)) < infinity$。结合 Lévy 等价定理——顺序卷积依弱拓扑收敛等价于任一具有分布 $eta_k$ 的独立序列的部分和几乎必然收敛——即得分布层面的完整判据。尾部分解 $mu = eta_0 * ... * eta_(k-1) * mu_"tail"$ 说明无限卷积由有限卷积与尾部卷积合成。

#corollary[Kolmogorov 方差判据强律][
设 $(X_k)_(k>=1)$ 相互独立且平方可积。若 $sum_(k>=1) op("Var")(X_k)/k^2 < infinity$，则
$ frac(1, n) sum_(l=1)^n (X_l - bb(E) X_l) -> 0 $
几乎必然。以单调递增的权重序列 $b_k$ 替代 $k$ 时有相应的加权形式。
]
#proof[令 $Y_k = X_k/k$，则 $sum_k bb(E) Y_k^2 < infinity$，由单级数定理知 $sum_k Y_k$ 几乎必然收敛，再用分部求和（Kronecker 引理）即得。]

上述判据是实质性的：在 Rademacher 乘积空间上取 $X_k(omega) = k omega_k$，得到独立、中心化、平方可积的序列，而相应的方差级数发散。同理，调和缩放的 Rademacher 部分和几乎必然收敛，未缩放者发散；几何点质量 $delta_(2^(-k) v)$ 的无限卷积为 $delta_(2 v)$，常值点质量 $delta_v$（$v != 0$）则不具有无限卷积。

最后考虑行内独立、跨行不作任何假设的三角阵列 $(X_(n,i))_(i<k_n)$ 及其行平均。若各行变量中心化且 $(2 + delta)$ 阶矩一致有界（$delta > 0$），则行平均几乎必然趋于 $0$；一致有界的情形由 Hoeffding 尾界给出同样的强律，行长的超对数增长 $k_n slash op("log") n -> infinity$ 或严格递增即足够。同一框架下，一维与多维的行经验分布函数一致收敛到行平均分布函数，其中一维情形通过分位数网格控制上确界。样本量条件是对数级的：取 $k_n = floor(op("log")_2 (n + 2)) + 1$ 与独立 Rademacher 变量，行平均几乎必然不收敛；而同一阵列取 $k_n = n + 1$ 时行平均几乎必然趋于 $0$。

== 相互作用粒子系统：激活随机游走与交换过程

设 $d >= 1$。概率测度若对 $bb(Z)^d$ 的位移不变，且每个位移不变的可测集只有零测或全测，则称为遍历。齐次独立同分布乘积测度总是位移不变的；当 $d != 0$ 时，遍历测度与这类乘积测度的乘积仍遍历。

激活随机游走在任意顶点集 $V$ 上演化。

#definition[局部状态与指令栈][
顶点处的局部状态或为空，或恰有一个睡眠粒子，或含 $n + 1$ 个活跃粒子。指令栈 $omega = (xi, g)$ 中，$xi_x (k)$ 是顶点 $x$ 第 $k$ 次移动的目标，$g_x (k)$ 是此前的睡眠数。
]

在 $x$ 处激发即执行一条指令：把一个活跃粒子移到邻点，或使 $x$ 处唯一的活跃粒子入睡；不同活跃顶点上的激发彼此可交换。固定有限体积 $Lambda$，其外的粒子被消灭；按顶点序列激发，若每次被激发的顶点都在 $Lambda$ 内且当时活跃，则称序列合法；结束时没有活跃粒子，则称它稳定。

#theorem[阿贝尔最小作用原理][
合法序列的激发计数逐点不超过任何稳定序列的激发计数，故任意两个稳定序列给出相同的计数与终止配置。稳定后 $Lambda$ 内睡眠粒子数至多为 $|Lambda|$，并与流出 $Lambda$ 的粒子数之和等于初始粒子总数。
]
#proof[激发不增加活跃粒子数，且不同活跃顶点上的激发可交换；删去合法序列中超出稳定序列的部分即可。]

栈空间上赋有典范乘积概率测度：移动目标在邻点集 $"adj"(x)$ 上均匀且独立同分布，睡眠次数服从成功概率 $1/(1 + max(lambda, 0))$ 的几何分布；它对各顶点独立地平移移动块不变，也对格点位移不变。

#theorem[有限体积的几乎必然稳定][
若 $Lambda$ 中每个顶点都能沿有向邻接链在有限步内到达 $Lambda$ 外，则从任意初始配置出发，系统几乎必然在 $Lambda$ 上稳定；格点方盒总满足这一逃逸条件。
]
#proof[由逃逸路径取一个在 $Lambda$ 内沿某方向严格下降的距离函数；每条有向边被取到无界多次，故活跃粒子以正概率沿该方向离开。]

无限体积的激发计数 $U(x)$ 是各有限方盒最小作用计数的上确界，移动计数 $M(x)$ 由它读出。若所有 $M(x)$ 都无穷，称系统持续活跃；若都有限，称它局部固定。每条最近邻边都被取到无界多次时二者必居其一。

#theorem[活性的零一律][
设初始分布 $nu$ 在 $bb(Z)^d$ 的位移下遍历，则在它与栈测度的乘积下，系统几乎必然持续活跃，或者几乎必然局部固定。
]
#proof[这两个事件都对对角位移不变且联合可测，由乘积遍历性只能取零或一。]

临界密度 $zeta_c (d, lambda)$ 是所有如下 $rho >= 0$ 的下确界：每个密度严格大于 $rho$ 的遍历初始分布都使系统几乎必然持续活跃。同步并行演化每轮让所有活跃顶点各激发一次；跟踪其中一个粒子，并用有限时域的对合把它实际走的步向与一列虚拟方向交换，可证该步向序列是独立均匀的简单随机游走。

#theorem[相变的锐性][
设 $lambda > 0$。存在唯一的实数 $zeta_c$，使密度小于 $zeta_c$ 的遍历初始分布几乎必然局部固定，密度大于 $zeta_c$ 的遍历初始分布几乎必然持续活跃；$d = 1, 2$ 时 $0 <= zeta_c <= 1$。
]
#proof[亚临界方向用同步演化与容量盈余的泊松比较，超临界方向用冻结演化与独立游走的二阶矩耦合。]

在立方体 $[1, L]^d$ 上，每步均匀选取一个顶点，加入一个活跃粒子并稳定化，所得睡眠配置构成有限状态马尔可夫链；各单点驱动算子两两可交换，从每点放一个粒子的稳定化分布是唯一平稳分布。其阈值密度 $rho_w (d, lambda)$ 满足 $zeta_c <= rho_w$（$d = 1, 2$）。

交换过程在有限顶点集 $V$ 上定义。置换 $pi$ 在 $ell^2 (V)$ 上按 $(U(pi) f)(x) = f(pi^(-1) x)$ 作用，在 $ell^2 (frak(S)_V)$ 上按左正则表示作用。对称化的置换拉普拉斯算子为 $ -I + frac(1, 2) U(pi) + frac(1, 2) U(pi^(-1)) $，对率函数加权求和得 $Delta_V (r)$ 及其置换空间上的对应算子；置换空间上的谱隙不超过顶点上的谱隙。

#theorem[章鱼不等式与 Aldous 谱隙猜想][
设 $q$ 为无序对上的非负对称率函数，则 $ gamma^"IP" (q) = gamma^"RW" (q) $。特别地，每个有限简单图的交换过程谱隙等于其随机游走谱隙，后者又等于图的代数连通度。
]
#proof[对任意正交置换表示，章鱼不等式给出以一个顶点为中心的平方和分解；对顶点数归纳，并利用 Kron 约化不减小随机游走谱隙。]

有限状态马尔可夫跳过程由生成元 $(L_q g)(x) = sum_y q(x, y)(g(y) - g(x))$ 描述。若参考分布族逐点可微且处处正，则相对熵 $H(t)$ 满足 $H'(t) <= A H(t) + B$，故 $H(t) <= (H(0) + B t) e^(A t)$。

离散散度流给出把 $delta_0$ 变为盒上均匀核 $p_ell$ 的显式构造。记 $g_d (ell)$ 在 $d = 2$ 时为 $1 + log max(1, ell)$，$d = 1$ 时为 $ell$，其余为 $1$，则存在只依赖 $d$ 的常数 $C_d$，使 $sum_(x in Lambda_ell) sum_k Psi_ell (x, x + e_k)^2 <= C_d g_d (ell)$。

== 各向同性稳定过程的热核与 Dirichlet 热核

设 $H$ 为实 Hilbert 空间，$(T_t)_(t>=0)$ 为其上的强连续对称压缩半群。令
$ cal(E)_T (u) = sup_(t>0) t^(-1) chevron.l u, u - T_t u chevron.r $
并记其定义域为型域；预解式定义为
$ R_lambda u = integral_0^infinity e^(-lambda s) T_s u dif s $，其中 $lambda>0$。
预解式的像落在型域内并满足变分恒等式，其各次幂由 Gamma 积分公式给出，由此得到指数有界半群的 Post–Widder 反演。配合单侧左 Dini 导数的常微分方程比较引理，这些结果为下文的大跳截断与有界扰动提供了分析基础。

#definition[稳定从属过程与各向同性稳定核][
设 $d>=1$，高斯热核为
$ p^"BM"(t,x,y) = (2 pi t)^(-d/2) e^(-norm(x-y)^2/(2t)) $。
对 $0<alpha<2$，单侧 $(alpha\/2)$-稳定从属过程在时刻 $t>0$ 的分布有连续密度 $eta_alpha(t,s)$，其 Laplace 变换为
$ integral_0^infinity e^(-u s) eta_alpha(t,s) dif s = e^(-t u^(alpha\/2)) $。
各向同性 $alpha$-稳定热核在 $alpha=2$ 时取 $p^"BM"(t,x,y)$，其余情形取
$ p(t,x,y) = integral_0^infinity p^"BM"(2s,x,y) eta_alpha(t,s) dif s $。
]

#theorem[Cauchy–Poisson 跳跃热核][
取 $alpha=1$，并记 $c_d = Gamma((d+1)\/2) / pi^((d+1)\/2)$。对任意 $t>0$ 与 $x in bb(R)^d$，
$ P_t^"C"(x) = c_d t / (t^2 + norm(x)^2)^((d+1)\/2) $。
该函数处处严格正且光滑，关于 $x$ 偶对称，在线性等距同构下不变，总质量为一，并满足一次自相似性 $ P_(c t)^"C"(c x) = c^(-d) P_t^"C"(x) $。
]
#proof[把高斯热核对尺度为 $t^2\/2$ 的单侧 $1\/2$-稳定密度作 Bochner 从属，被积函数可积，积分由 Gamma 函数算出。质量为一与自相似性既可由从属公式推出，也可直接积分验证，其余性质由显式表达立即可见。]

在 $d=1$ 时这就是 Lorentz 密度 $t/(pi(t^2+x^2))$，它与中心 Cauchy 分布的密度一致，并在 $bb(R)$ 上满足 Chapman–Kolmogorov 卷积律。在 $bb(R)$ 上，任意非零的指数倾斜都使指数加权积分发散，这反映了它的重尾。

#corollary[尖锐的跳跃热核估计][
对任意 $t>0$ 与 $x != 0$，
$ 2^(-(d+1)\/2) c_d min(t^(-d), t / norm(x)^(d+1)) <= P_t^"C"(x) <= c_d min(t^(-d), t / norm(x)^(d+1)) $。
]
#proof[上界由对角值 $P_t^"C"(0) = c_d t^(-d)$ 与远场估计 $P_t^"C"(x) <= c_d t / norm(x)^(d+1)$ 合并而成；下界来自 $t^2 + norm(x)^2$ 与 $max(t^2, norm(x)^2)$ 之间的常数倍比较。]

设 $J$ 为乘积空间上的对称跳测度，即在交换两个坐标下不变。相应的跳 Dirichlet 型为
$ cal(E)_J(u,v) = 1/2 integral (u(x)-u(y))(v(x)-v(y)) dif J(x,y) $。
它满足 Cauchy–Schwarz 不等式与 Beurling–Deny 压缩性质：若 $phi(0)=0$ 且 $phi$ 为 $1$-Lipschitz，则 $cal(E)_J(phi(u), phi(u)) <= cal(E)_J(u,u)$；对非负有界可测函数还成立 Stroock–Lévy 幂不等式。二者均可由可逆 Markov 核的 Green 恒等式与非局部 Leibniz 法则得到。

#definition[对称次 Markov 转移密度与被杀热核族][
设 $D subset bb(R)^d$ 可测。称 $p_D(t,x,y)$ 为 $D$ 上的对称次 Markov 转移密度，若它非负可测、关于 $(x,y)$ 对称、关于 $x$ 的积分不超过 $1$，并满足 Chapman–Kolmogorov 关系。相应的 Green 函数为
$ G_D(x,y) = integral_0^infinity p_D(t,x,y) dif t $，
生存概率为 $integral_D p_D(t,x,y) dif y$。若 $D_1 subset D_2$ 时恒有 $p_(D_1) <= p_(D_2)$，则称这族核关于区域单调。
]

#theorem[首出时与被杀 Dirichlet 热核][
设 $(X_t)$ 为各向同性 $alpha$-稳定过程，其中 $0<alpha<=2$，$D$ 为开集，首出时为 $tau_D = inf {s>=0 : X_s in.not D}$。则 $tau_D$ 是停时，且几乎必然等于路径首次命中 $D^c$ 的时刻；对 $t>0$ 与 $x,y in D$，
$ p_D(t,x,y) = p(t,x,y) - bb(E)_x ( p(t - tau_D, X_(tau_D), y) ) $，
其中期望在事件 $tau_D<t$ 上取，并且
$ bb(P)_x (tau_D > t) = integral_D p_D(t,x,y) dif y $。
被杀热核非负、不超过环境热核、关于区域单调，并且关于 $(t,x,y)$ 联合连续且对称。
]
#proof[过程在右连续滤子上具有 Markov 性质与强 Markov 性质，预解式则具有拟左连续性。首出时由紧闭包穷竭与有理时刻首出时逼近，代入强 Markov 性质后取极限即得 Dynkin–Hunt 型公式。对称性由二进离散骨架逼近得到，联合连续性来自环境核的强 Feller 性质与 $L^1$ 连续性。]

#proposition[区域几何与首出时的稳定性][
设 $D subset bb(R)^d$ 为具有参数 $(eta, r_0, Lambda_0)$ 的一致 $C^(1,eta)$ 开集。则 $D$ 的不同连通分支之间的距离至少为 $(2(1+Lambda_0))^(-1) r_0$，且每个连通分支本身也是一致 $C^(1,eta)$ 开集。开球与开凸集满足外 $pi\/3$-锥条件，满足一致锥条件的开集也满足外锥条件。
]
#proof[分支分离由边界处的局部图表示得到；锥条件取反射方向，凸集情形使用 Hahn–Banach 分离定理。]

若 $D_1 subset D_2$，则 $tau_(D_1) <= tau_(D_2)$ 几乎必然成立，$tau_(D inter G) = min(tau_D, tau_G)$，从 $D$ 外出发时 $tau_D=0$。由 $D$ 与 $D inter G$ 的交截估计可得首出时的 $L^q$ 扰动界
$ integral abs(tau_D - tau_G)^q dif bb(P)_x <= 2 max(A_D, A_G) $，$q>0$；于是在一致的 $L^1$ 收敛下，生存概率与首出时分布联合收敛。多时刻离散转移链积分关于区域单调且不超过 $1$，借由 Bochner 从属，高斯链积分之间的比较可以转移为稳定链积分之间的比较。布朗情形在球上有一致的首出时矩估计，其球外尾概率满足高斯型上界。

== 一维 Kac–Rice 公式与转移核的测度论基础

设 $Y$ 是开集 $U$ 上的中心化高斯过程，其协方差核 $r(s,t) = bb(E)[Y(s)Y(t)]$ 在 $U times U$ 上二阶连续可微，样本轨道在紧区间 $[a,b] subset.eq U$ 上连续可微。记 $r_(10) = partial_1 r$、$r_(01) = partial_2 r$、$r_(11) = partial_1 partial_2 r$。过程的一阶射丛 $t mapsto (Y(t), Y'(t))$ 仍构成中心化高斯向量，其协方差由下述矩阵给出。

#definition[一阶射丛协方差与一维 Kac–Rice 密度][
对 $s in [a,b]$ 令
$ Omega(s) = mat(delim: "(", r(s,s), r_(10)(s,s); r_(10)(s,s), r_(11)(s,s)) $
并记条件方差 $omega(s) = r_(11)(s,s) - r_(10)(s,s)^2 / r(s,s)$。零点处的一阶矩密度为
$ rho_1(s) = 1/(2 pi sqrt(op("det") Omega(s))) integral_(-infinity)^(infinity) abs(y) exp(- y^2/(2 omega(s))) dif y, $
当 $r(s,s) > 0$ 且 $op("det") Omega(s) > 0$ 时它化为 $rho_1(s) = sqrt(op("det") Omega(s)) / (pi r(s,s))$。对任意水平 $u$，上穿密度与总穿越密度分别为
$ rho_u^+(s) = integral_0^(infinity) y p_(Omega(s))(u,y) dif y, quad rho_u(s) = integral_(-infinity)^(infinity) abs(y) p_(Omega(s))(u,y) dif y, $
其中 $p_(Omega(s))$ 是协方差为 $Omega(s)$ 的二维中心高斯密度；下穿密度由 $u mapsto -u$ 的符号反转得到。
]

这些公式的证明依赖若干关于联合密度与转移核的测度论事实。若 $(X,Y)$ 具有联合勒贝格密度 $f$，则剪切成对 $(X, X+Y)$ 的密度为 $(x,s) mapsto f(x, s-x)$；当 $f$ 支在第一象限时，$X+Y$ 的密度为 $s mapsto integral_0^s f(x, s-x) dif x$。把 $f$ 按纤维归一化即得条件密度核 $kappa_g(u, dif v) = g(u,v) / integral g(u,t) dif t dif v$，它给出联合分布的分解 $P_((U,V)) = P_U times.o kappa_g$。在标准 Borel 空间上，有限测度的正则条件概率核存在；对完美概率测度，这一分解定理在可数生成的可测空间上无条件成立，并且具有图截面形式。条件期望在 Hilbert 空间中表现为正交投影：嵌套子 $sigma$-代数给出勾股恒等式，沿递增子 $sigma$-代数序列的单调 $L^2$ 收敛成立。

此外还需要：有限凸混合保持马尔可夫核与推前测度的相容性；马尔可夫转移密度诱导的积分算子保持 $L^1$ 质量，并在双随机情形下压缩 $L^infinity$ 与 $L^2$；由转移核生成的 $sigma$-代数是使一切 $x mapsto R(x,B)$ 可测的最粗 $sigma$-代数；两对随机元共享条件分布律，当且仅当存在共同的马尔可夫分解核，该关系对可测后处理与条件坐标上的倾斜保持不变；有限非空集合与非负矩阵（列随机矩阵）构成带复制、丢弃与均匀态的范畴，其态与有限概率分布一一对应。Chentsov 的噪声表示表明，任意二元概率测度都可以由其第一边缘与一个独立的均匀噪声经可测映射生成。

#lemma[水平穿越的 Bulinskaya 引理][
若 $Y$ 的样本轨道在 $[a,b]$ 上为 $C^1$，且各 $Y(t)$ 的方差在 $[a,b]$ 上有正下界，则几乎必然地 $Y$ 在 $[a,b]$ 上没有切触水平 $u$ 的点，即 $Y(t) = u$ 时必有 $Y'(t) != 0$。若进一步 $t mapsto (Y(t), Y'(t))$ 联合高斯且 $op("det") Omega(t)$ 有正下界，则同一结论对零点成立。
]
#proof[差商在 $L^2$ 中收敛到样本导数，故过程值与导数的有限族联合高斯；在可数网格上方差非退化保证几乎必然地不取水平 $u$，再对每个有理水平与每个二进网格取可数交。]

由这一引理，紧区间上无切触穿越的连续函数其水平集有限，第 $p$ 层二进网格上相邻格点的严格变号次数单调不减，并在网格避开该水平时最终等于水平集的基数。这为把穿越数写成可数极限提供了可测的离散逼近。

#theorem[一阶矩的 Kac–Rice 公式][
设 $Y$ 为中心化高斯过程，样本轨道在 $U supset.eq [a,b]$ 上连续可微，协方差核在 $U times U$ 上二阶连续可微，且在 $[a,b]$ 上 $op("det") Omega(s) > 0$。则严格上穿数 $N_u^+ = op("card") lr(\{ t in [a,b] | Y(t) = u and Y'(t) > 0 \})$ 可积，且
$ bb(E)[N_u^+] = integral_a^b rho_u^+(s) dif s. $
取 $u = 0$ 并去掉导数条件，即得零点个数 $N$ 的公式 $bb(E)[N] = integral_a^b rho_1(s) dif s$；下穿与总穿越的公式由符号反转与加性分解得到。
]
#proof[在第 $p$ 层二进网格上，穿越数是相邻格点严格变号的个数，由 Bulinskaya 引理它几乎必然收敛到 $N_u^+$；逐层取期望并用 Tonelli 定理，即得期望等于密度的积分。]

#theorem[二阶矩与方差公式][
在上述假设下，若再设 $Y$ 的样本轨道二阶连续可微，记 $rho_2(s,t)$ 为由四点射丛 $(Y(s),Y(t),Y'(s),Y'(t))$ 的 $4 times 4$ 协方差矩阵及其 Schur 补给出的二阶矩密度，它在对角线 $s = t$ 上取零。若 $rho_2$ 在 $[a,b]^2$ 上勒贝格可积，则 $N in L^2$，且
$ bb(E)[N(N-1)] = integral_a^b integral_a^b rho_2(s,t) dif t dif s, $
$ op("Var")[N] = integral_a^b integral_a^b (rho_2(s,t) - rho_1(s) rho_1(t)) dif t dif s. $
对任意水平 $u$，把 $rho_2$ 换成上穿或总穿越的二阶密度，同样的阶乘二阶矩与方差公式成立。
]
#proof[先对两个不相交的闭子区间证明乘积计数的期望等于密度的二重积分，再令子区间趋于整个区间；可积性由 Tonelli 定理给出。]

#corollary[Rice 上确界界][
设 $Z$ 为中心化、样本轨道连续、单位方差的高斯过程，协方差核在 $U supset.eq [a,b]$ 上二阶连续可微，且 $r_(11)(t,t) > 0$。则对任意 $u$，
$ bb(P)(op("sup")_(t in [a,b]) Z(t) > u) <= exp(-u^2/2) / (2 pi) integral_a^b sqrt(r_(11)(t,t)) dif t + (1 - Phi(u)), $
其中 $Phi$ 为标准正态分布函数；两侧情形由 $Z mapsto -Z$ 得到。
]
#proof[对每个 $t$，用二元高斯向量 $(Z(a), Z(t))$ 的象限概率界估计上穿概率，再对 $t$ 积分并与端点事件合并。]

上述定理均非空泛：平稳余弦过程 $Y(t) = xi_1 cos t + xi_2 sin t$ 与随机三次多项式分别满足一阶矩、二阶矩公式的全部假设。

== 大偏差原理

设 $X$ 为拓扑空间，其开集均可测，$(mu_i)$ 是沿滤子 $l$ 的一族测度，$(epsilon.alt_i)$ 是满足 $epsilon.alt_i -> 0$ 的正数列，称为速度。

#definition[大偏差原理][
设 $I : X -> [0, infinity]$ 下半连续。若对每个开集 $G$ 有
$ op("liminf")_i epsilon.alt_i op("log") mu_i (G) >= - op("inf")_(x in G) I(x) $
且对每个闭集 $F$ 有
$ op("limsup")_i epsilon.alt_i op("log") mu_i (F) <= - op("inf")_(x in F) I(x) $
则称 $(mu_i)$ 以速率 $I$ 满足大偏差原理。若上界只对紧集要求，则称满足弱大偏差原理；此时若 $I$ 的有限水平集皆紧，则称 $I$ 为好速率函数。
]

指数紧性要求对每个 $M > 0$ 存在紧集 $K$ 使
$ op("limsup")_i epsilon.alt_i op("log") mu_i (K^c) < - M $。
与之配合的是最大项原理，它使有限并与有限和的指数尺度由最大项决定。

#lemma[最大项原理][
设 $epsilon.alt_i -> 0$。对任意非空有限指标集 $s$ 及非负数族 $a_(k i)$，
$ op("limsup")_i epsilon.alt_i op("log") sum_(k in s) a_(k i) = op("sup")_(k in s) op("limsup")_i epsilon.alt_i op("log") a_(k i) $。
对测度的有限并 $union.big_(k in s) A_k$ 也有同样的等式，且不要求各集合可测。
]

若两族取值于伪度量空间的映射 $Y_i, Z_i$ 满足对每个 $delta > 0$ 都有
$ op("limsup")_i epsilon.alt_i op("log") bb(P)(d(Y_i, Z_i) > delta) = - infinity $，
则称它们指数等价；指数等价是自反、对称、传递的，并保持大偏差原理及其速率函数。

#theorem[指数紧性与速率的唯一性][
若 $(mu_i)$ 指数紧且满足以 $I$ 为速率的弱大偏差原理，则它满足完整的大偏差原理；在 Hausdorff 空间上，此时 $I$ 必为好速率函数。在正则空间上，沿非平凡滤子，大偏差原理的速率函数由逐点公式
$ I(x) = - op("inf")_(G in cal(N)(x)) op("liminf")_i epsilon.alt_i op("log") mu_i (G) $
唯一确定，其中 $cal(N)(x)$ 为 $x$ 的开邻域族；局部紧空间上的弱大偏差原理有同样的唯一性。
]

一维情形的主要速率函数是 Cramér 速率函数。设实值随机变量 $X$ 的累积量生成函数为 $Lambda(t) = op("log") bb(E)[e^(t X)]$，其定义域为使 $e^(t X)$ 可积的 $t$ 全体；令
$ I(x) = op("sup")_t (t x - Lambda(t)) $，
其中上确界取遍定义域。它下半连续且凸，在期望处取 $0$，并在期望右侧单调不减；若 $0$ 是定义域的内点，则它线性强制，因而是好速率函数，且仅在期望处取零。闭形式包括高斯分布的 $(x - m)^2 / (2 v)$、Bernoulli 分布的二元相对熵，以及自由度为 $k$ 的卡方分布的 $(x - k - k op("log")(x / k)) / 2$；Cauchy 分布的速率函数恒为零，故不是好速率函数。

#theorem[Cramér 定理][
设 $X_1, X_2, dots$ 独立同分布且 $0$ 属于 $e^(t X_1)$ 的可积域的内部，$S_n = X_1 + dots + X_n$。则 $S_n / n$ 的分布以速度 $n^(-1)$、速率
$ I(x) = op("sup")_t (t x - Lambda(t)) $
满足大偏差原理。特别地，对 $x < bb(E)[X_1]$ 有
$ op("lim")_(n -> infinity) n^(-1) op("log") bb(P)(S_n / n <= x) = - I(x) $。
]

#theorem[Gärtner–Ellis 定理][
设 $(mu_n)$ 是有限维欧氏空间上的概率测度，其尺度化的对数矩母函数的上极限在每个方向 $lambda$ 上不超过处处有限的 $Psi$。则 $(mu_n)$ 自动指数紧，且对每个闭集 $F$ 有
$ op("limsup")_n epsilon.alt_n op("log") mu_n (F) <= - op("inf")_(x in F) I(x) $，
其中
$ I(x) = op("sup")_lambda (lr(chevron.l lambda, x chevron.r) - Psi(lambda)) $。
一维时，若尺度化累积量生成函数逐点收敛于处处可微的 $Lambda$，则 $(mu_n)$ 以速率 $Lambda$ 的 Legendre 变换满足完整的大偏差原理。
]

概率测度的弱拓扑在 Polish Borel 空间上由有界 Lipschitz 距离 $d_("BL")$ 度量。相对熵 $D(nu parallel mu)$ 在该拓扑下下半连续且有限水平集紧。

#theorem[Sanov 定理][
设 $E$ 为 Polish Borel 空间，$mu$ 为其上的概率测度，$X_1, X_2, dots$ 独立同分布且共同分布为 $mu$。则经验测度
$ hat(mu)_n = n^(-1) sum_(i=1)^n delta_(X_i) $
在概率测度的弱拓扑下以速度 $n^(-1)$、速率 $I(nu) = D(nu parallel mu)$ 满足大偏差原理。有限字母表情形可由型方法给出精确的非渐近上下界。
]

Varadhan 积分引理表明：若 $(mu_i)$ 以速率 $I$ 满足大偏差原理，$phi$ 下半连续且其上尾指数积分可忽略，则
$ epsilon.alt_i op("log") integral e^(phi / epsilon.alt_i) dif mu_i -> op("sup")_x (phi(x) - I(x)) $；
有界连续函数自动满足尾条件，而尾条件本身不可省。与之对偶的 Dupuis–Ellis Laplace 原理断言，对有界连续函数 $F$，
$ - epsilon.alt_i op("log") integral e^(- F / epsilon.alt_i) dif mu_i -> op("inf")_x (F(x) + I(x)) $；
在 Borel 伪度量空间上，对好速率函数，大偏差原理与 Laplace 原理等价，且 Laplace 下界只需对有界 Lipschitz 函数验证。以连续势 $phi$ 作指数倾斜后，倾斜测度满足速率
$ I_phi(x) = I(x) - phi(x) + op("sup")_y (phi(y) - I(y)) $
的大偏差原理，在超线性指数矩条件下它仍为好速率函数。

Csiszár–Gibbs 勾股恒等式把相对熵与指数倾斜联系起来，并推出 Gibbs 条件化原理：经验测度在闭凸集上指数集中于相对熵的唯一极小点。对有限状态不可约 Markov 链，经验对测度的速率函数是它相对于自身首边缘与转移核的乘积测度的相对熵，对非移位不变的对测度取 $infinity$；它有 Fenchel–Legendre 变分表示，并以平稳对测度为唯一零点。在 $L^p$-Wasserstein 拓扑下，Sanov 定理成立当且仅当 $mu$ 具有所有尺度的 $p$-指数矩。

连续映射下的收缩原理、连续单射下的逆收缩原理以及指数好的逼近均成立。子列紧性与对角线抽取表明：若 $(mu_n)$ 指数紧，且每个满足大偏差原理的子列的速率函数都是 $I_0$，则整列以 $I_0$ 满足大偏差原理。

逃逸的 Dirac 质量 $delta_n$ 满足速率恒为 $infinity$ 的弱大偏差原理，但既不指数紧，也不满足任何速率函数的完整原理；交替的 $delta_0, delta_1$ 序列指数紧却不满足任何大偏差原理；常数的对称 Rademacher 测度说明 Gärtner–Ellis 定理中的可微性不可省。Petrov 的有界独立同分布和的指数尾界、Fan–Grama–Liu 的超鞅极大不等式以及条件 Hoeffding 引理，给出上述原理的非渐近定量版本。

== 扩散作用量、准势与有限噪声惩罚

设 $b : bb(R)^d -> bb(R)^d$ 为漂移向量场，$sigma : bb(R)^d -> bb(R)^(d times d)$ 为扩散矩阵场。$b$ 在 $x$ 处的 Jacobi 矩阵之迹等于其散度 $op("div") b(x)$。若存在可微函数 $V$ 使 $b = -nabla V$，则称 $b$ 为梯度场；反之，若 $b$ 为 $C^1$ 且其导数在某点非自伴，则 $b$ 不是梯度场，平面情形的判据是 $partial_(x_2) b_1 != partial_(x_1) b_2$。这一障碍是后文区分梯度漂移与非梯度漂移的关键。

#definition[扩散协方差度量][
称 $Q(x) = sigma(x) sigma(x)^"T"$ 为扩散协方差矩阵，并定义逆协方差范数
$ norm(v)_(Q(x)) = sqrt(lr(chevron.l v, Q(x)^(-1) v chevron.r)) $。
矩阵 $Q(x)$ 正定当且仅当 $op("det") sigma(x) != 0$；在紧集上 $norm(v)_(Q(y))^2$ 与欧氏范数平方之间有一致双向估计；若 $J Q(x) J^"T" = 1$，则 $norm(v)_(Q(x)) = norm(J v)$。
]

对局部 Lipschitz 的 $b$，初值问题的解在 $[0, infinity)$ 上唯一；若存在紧的正向不变子水平集，则解整体存在。满足 $gamma(0) = x_0$、$gamma' = b(gamma)$ 且正向收敛于 $x_*$ 的初值点构成 $x_*$ 的吸引域。若 $b$ 为 $C^1$ 且吸引域是 $x_*$ 的邻域，则它是开集；严格 Lyapunov 函数的子水平集包含于吸引域。平面双曲鞍点 $A$ 的特征值之比 $mu(A) = abs(lambda_-(A)) / lambda_+(A)$ 在 $op("det") A < 0$ 时满足 $mu(A) < 1 <=> op("tr") A > 0$。

#definition[Freidlin–Wentzell 作用量与准势][
设 $T > 0$。对绝对连续路径 $phi : [0, T] -> bb(R)^d$ 及其 $L^2$ 弱导数 $u$，令
$ S_T[phi] = 1/2 integral_0^T norm(u(t) - b(phi(t)))_(Q(phi(t)))^2 dif t $，
并对所有可容许的弱导数取下确界，无可容许导数时取 $+infinity$。准势定义为
$ V_(x_R)(x_F) = inf_(T > 0, thin phi(0) = x_R, thin phi(T) = x_F) S_T[phi] $。
]

#theorem[作用量的结构性质][
在 $C^1$ 路径上，$S_T[phi]$ 由速度的经典积分公式给出，且 $S_T[phi] = 0$ 当且仅当 $phi' = b(phi)$，即 $phi$ 是 $b$ 的轨道。两条在衔接点位置相合的可容许路径，其作用量可加。沿 $C^1$ 微分同胚前推 $b$ 与 $Q$，作用量保持不变。当 $Q equiv 1$ 且 $b = -nabla V$ 时，
$ S_T[phi] = 1/2 integral_0^T norm(u(t) - nabla V(phi(t)))^2 dif t + 2 (V(phi(T)) - V(phi(0))) $。
]

#proof[
弱导数几乎处处唯一，故积分与所选见证无关；可加性由积分区间的可分性得到；协变性来自变量替换与 $Q$ 的前推关系；梯度分解由展开平方并对 $lr(chevron.l nabla V(phi), phi' chevron.r)$ 积分得到。
]

#theorem[准势的性质][
三角不等式 $V_(x_1)(x_3) <= V_(x_1)(x_2) + V_(x_2)(x_3)$ 成立；对固定的 $x_R$，函数 $y |-> V_(x_R)(y)$ 在紧凸集上 Lipschitz，从而局部 Lipschitz 且连续。吸引域中的点 $x$ 满足 $V_x(x_*) = 0$。若 $W$ 是 $x_R$ 附近 Hamilton–Jacobi 不等式的严格 $C^1$ 子解，则 $V_(x_R)(x) >= alpha min(W(x), r_0)$，且 $V_(x_R)(x) = 0$ 当且仅当 $x = x_R$；若 $x_L != x_R$ 是另一个吸引域为邻域的平衡点，则 $V_(x_R)(x_L) > 0$ 且 $x_L$ 是其局部极小点。当吸引域 $B(x_R)$ 开、含 $x_R$ 而不含 $x_L$ 时，越过边界的代价不超过 $V_(x_R)(x_L)$，而当 $partial B(x_R) subset overline(B(x_L))$ 时两者相等。
]

#proof[
三角不等式由路径拼接得到；Lipschitz 估计通过在紧凸集上平移路径终点并控制逆协方差范数得到；零代价由沿轨道的作用量为零并取极限得到；下界由沿路径积分耗散不等式得到。
]

有限噪声情形在作用量上附加散度惩罚。设噪声强度为 $sigma$，定义 Onsager–Machlup 作用量
$ tilde(S)_T^sigma[phi] = S_T[phi] + sigma^2/2 integral_0^T op("div") b(phi(t)) dif t $，
并在固定时域上对连接 $x_R$ 与 $x_F$ 的可容许路径取下确界，记作 $tilde(V)_(x_R, T)^sigma(x_F)$。

#proposition[小噪声极限与梯度分解][
当 $sigma -> 0$ 时，$tilde(S)_T^sigma[phi] -> S_T[phi]$；在 $sigma = 0$ 处对所有正时域取下确界即恢复准势 $V_(x_R)(x_F)$。散度惩罚沿拼接路径可加。若 $Q equiv 1$、$b = -nabla V$ 且 $V in C^1$，则 Onsager–Machlup 作用量可写成含 Laplace 算子 $Delta V$ 的 Dürr–Bach 分解，直接形式与时间反演形式等价。
]

#proof[
散度惩罚与 $sigma^2$ 成正比，故极限显然；恒等式 $op("div") (nabla V) = Delta V$ 与 $op("div") (-nabla V) = -Delta V$ 给出分解。
]

#theorem[有限噪声作用量的无界性][
设 $sigma != 0$，$b(x_*) = 0$ 且 $op("div") b(x_*) < 0$。则常值轨道上的作用量等于 $sigma^2/2 T op("div") b(x_*)$，对每个 $T > 0$ 为负，并在 $T -> infinity$ 时趋于 $-infinity$；于是对任意两端点与任意阈值，都存在 $T > 0$ 及连接两端的 $C^1$ 路径，其作用量低于该阈值。反之，若散度有下界 $-D_0$，则固定时域上的作用值集合有下界，并具有由 $D_0$ 给出的双侧估计；若 $W in C^1$ 满足耗散不等式，则有相应的强制性下界。
]

#proof[
常值轨道上速度为零，作用量只剩散度惩罚；沿该轨道延长时域即可使惩罚任意负。下界情形由散度下界直接控制惩罚项，强制性估计则来自对逆协方差范数配方并沿路径积分。
]

例如平面阻尼旋涡场 $b_(gamma, omega)(x_0, x_1) = (-gamma x_0 - omega x_1, omega x_0 - gamma x_1)$：当 $omega != 0$ 时它不是梯度场，散度恒为 $-2 gamma$；当 $gamma > 0$ 且 $sigma != 0$ 时，其无约束时域上的作用量下确界为 $-infinity$，而在每个固定时域 $T$ 上由 $-sigma^2 gamma T$ 控制下界。

== Lévy 过程的基础理论

设 $E$ 为赋范空间。取值于 $E$ 的随机过程 $(X_t)_(t >= 0)$ 称为 Lévy 过程，若 $X_0 = 0$ 几乎处处，每个 $X_t$ 可测，增量相互独立，且 $X_t - X_s$ 的分布只依赖于 $t - s$。若其轨道右连续且有左极限，则称为 càdlàg Lévy 过程；这样的过程几乎必然在每个固定时刻连续。轨道在 $t$ 处的左极限记作 $X_(t-)$，跳跃大小为 $Delta X_t = X_t - X_(t-)$。

#definition[谱正过程与从属过程][
实值 càdlàg Lévy 过程称为谱正的，若其轨道没有负跳跃；称为从属过程，若其轨道在 $[0, infinity)$ 上单调不减。
]

测度 $nu$ 称为 $E$ 上的 Lévy 测度，若 $nu(\{0\}) = 0$ 且 $integral_E min(1, norm(x)^2) dif nu < infinity$；若还有 $integral_E min(1, norm(x)) dif nu < infinity$，则称其具有有限变差。Lévy 测度在任意正半径之外总质量有限，其和仍为 Lévy 测度。

Lévy 过程的边际分布构成卷积半群，即满足 $P_0 = delta_0$ 与 $P_(s+t) = P_s * P_t$ 的概率测度族。有限跳强度 $nu$ 给出复合 Poisson 半群，其特征函数为 $exp(t integral (e^(i lr(chevron.l z, u chevron.r)) - 1) dif nu(z))$，无穷小生成元为 $(L_nu f)(x) = integral (f(x + z) - f(x)) dif nu(z)$。

#theorem[Lévy–Khintchine 定理][
设 $b in bb(R)^d$，$Q$ 为半正定矩阵，$nu$ 为 $bb(R)^d$ 上的 Lévy 测度。则存在卷积半群 $(P_t^tau)_(t >= 0)$，使得
$ hat(P_t^tau)(u) = exp(t Psi_tau(u)) $
对一切 $t >= 0$ 与 $u in bb(R)^d$ 成立，其中
$ Psi_tau(u) = i lr(chevron.l b, u chevron.r) - frac(1, 2) lr(chevron.l u, Q u chevron.r) + integral (e^(i lr(chevron.l z, u chevron.r)) - 1 - frac(i lr(chevron.l z, u chevron.r), 1 + norm(z)^2)) dif nu(z) $.
反之，每个无穷可分概率测度都唯一地表示为某个三元组 $tau$ 的 $P_1^tau$，且其特征函数处处不为零。
]

#proof[存在性由补偿核对 $nu$ 的可积性与特征函数的连续性定理得到；唯一性则由特征指数在漂移、协方差与 Lévy 测度上的逐项可辨识性推出。]

对 càdlàg 轨道与阈值 $a > 0$，$(0, t]$ 内跳跃大小至少为 $a$ 的时刻只有有限多个，其跳跃之和记作 $X_t^((a))$，称为大跳部分，而 $X_t - X_t^((a))$ 称为小跳部分。

#proposition[大跳的复合 Poisson 律][
设 $X$ 为实值 càdlàg Lévy 过程，$nu$ 为其 Lévy 测度，$a > 0$。则对每个 $t >= 0$，大跳部分 $X_t^((a))$ 服从跳强度为 $nu$ 在 $[a, infinity)$ 上的限制的复合 Poisson 分布，并与小跳部分独立。
]

#theorem[时间反转对偶与 Spitzer 恒等式][
设 $X$ 为实值 càdlàg Lévy 过程，$t >= 0$，则 $sup_(0 <= s <= t) (X_t - X_s)$ 与 $sup_(0 <= s <= t) X_s$ 同分布。设 $(S_k)_(k >= 0)$ 为独立同分布增量随机游走的部分和，$M_n = max_(0 <= k <= n) S_k$，则 $bb(E)[M_n] = sum_(k=1)^n frac(1, k) bb(E)[max(0, S_k)]$；对 $n$ 作几何加权求和即得几何时间的相应恒等式。
]

#proof[第二个等式来自循环移位恒等式：把长度为 $n$ 的增量在 $n$ 个起点上循环移位并求和，恰得到最大增量的 $n$ 倍，再取期望即得所述公式。]

从属过程 $H$ 的 Laplace 指数形如 $f(lambda) = b lambda + integral_(0, infinity) (1 - e^(- lambda x)) dif nu(x)$，其中 $b >= 0$。其逆过程定义为 $L(t) = inf lr(\{ x >= 0 : H(x) >= t \})$，在 $H$ 严格递增时具有连续轨道，并关于时间与样本联合可测。

#theorem[逆从属过程的指数时间恒等式][
设 $H$ 为非平凡的 Bernstein 从属过程，Laplace 指数为 $f$，$tau$ 为与之独立的参数 $lambda > 0$ 的指数随机变量，则 $L(tau)$ 服从参数为 $f(lambda)$ 的指数分布。若再用独立的参数为 $a$ 的指数时间截断 $L$，则所得分布的参数为 $a + f(lambda)$。
]

Lévy 测度 $nu$ 的 Blumenthal–Getoor 指标定义为 $beta = inf lr(\{ p > 0 : integral_(0 < norm(x) < 1) norm(x)^p dif nu < infinity \})$。它总满足 $0 <= beta <= 2$，对有限变差测度与从属过程的 Lévy 测度有 $beta <= 1$；当 $p > beta$ 时小跳的 $p$ 阶矩可积。

无穷可分性在卷积与弱收敛下封闭，且在线性映射的推前下保持；每个卷积半群的边际分布都是无穷可分的。高斯分布与复合 Poisson 分布给出无穷可分的典型例子，而对称 Bernoulli 分布的特征函数会取到零，故不是无穷可分的。与之相关，支撑在非退化格点上的概率测度是拟无穷可分的，当且仅当其特征函数处处不为零；这一判据的必要性在去掉离散性假设后不再成立，指数分布即为反例。

在轨道空间方面，$[0, 1]$ 上的 càdlàg 函数空间配以由时间变换的对数斜率界定义的 Billingsley 度量是完备的，从而是 Polish 空间。由 càdlàg 轨道 $L$ 驱动的 Ornstein–Uhlenbeck 过程可逐轨道地写成 $Y_t = e^(- lambda t) Y_0 + L_t - lambda integral_0^t e^(- lambda (t - u)) L_u dif u$；其转移三元组的特征指数为 $integral_0^t Psi_tau(e^(- lambda s) u) dif s$，并满足 Chapman–Kolmogorov 关系。

== 泊松随机积分、Skorokhod 反射与尺度函数

设 $(L, cal(L))$ 为可测空间，$ell$ 为其上的测度。$L$ 上全体测度构成的空间带有由强度 $ell$ 决定的泊松律，其拉普拉斯泛函由指数公式给出。保持 $ell$ 的映射 $T : L -> L$ 诱导配置空间上的推移，它保持泊松律。强度有限时，空配置的概率为 $exp(-ell(L))$；强度为 $ell_1$ 与 $ell_2$ 的两个独立泊松律的叠加恰为强度 $ell_1 + ell_2$ 的泊松律。

#definition[泊松可积与泊松随机积分][可测函数 $f : L -> bb(R)$ 称为关于 $ell$ 泊松可积，若 $integral_L min(abs(f(x))^2, 1) dif ell(x) < infinity$。对 $sigma$-有限的 $ell$，泊松随机积分 $I_ell(f)$ 是配置空间上的可测函数，由小跳的补偿积分与大跳积分之和定义。]

#theorem[泊松积分的补偿表示与等变性][设 $ell$ 为有限测度，$f$ 关于 $ell$ 泊松可积。则对几乎处处的配置 $theta$，
$ I_ell(f)(theta) = integral f dif theta - integral_(lr(\{x | abs(f(x)) <= 1\})) f(x) dif ell(x) $；
特别地，对满足 $ell(A) < infinity$ 的可测集 $A$，有 $I_ell(bold(1)_A)(theta) = theta(A) - ell(A)$。若 $T$ 保持 $ell$，则 $x mapsto f(T(x))$ 的泊松积分等于 $I_ell(f)$ 与推移的复合。有限族泊松可积函数的线性组合的特征函数由 $ell$ 上的补偿指数积分给出。]

#proof[按跳幅大小分解配置后逐项计算即可得到补偿表示与示性函数公式；等变性由泊松律在保测推移下的不变性推出，指数公式则由泊松律的拉普拉斯泛函得到。]

#definition[Skorokhod 反射][设 $y : bb(R) -> bb(R)$，$z_0 >= 0$。调节过程与反射轨道分别定义为
$ I(t) = max(0, -(op("inf")_(s in [0, t]) y(s) + z_0)) $，$ Z(t) = z_0 + y(t) + I(t) $。]

对右连续有左极限的 $y$，若 $y(0) = 0$ 且 $z_0 >= 0$，则 $(Z, I)$ 是半直线上的 Skorokhod 问题的唯一解：$Z >= 0$，$I$ 单调右连续且 $I(0) = 0$，$Z = z_0 + y + I$，而 $I$ 只在 $Z = 0$ 处增长。映射 $(z_0, y) mapsto I$ 关于一致范数是 $1$-Lipschitz 的，而 $Z$ 关于初值与路径增量单调；若 $y$ 在 $t$ 处有右导数 $r$，则 $Z$ 在 $t$ 处的右导数为 $cases(r & "若" Z(t) > 0, max(r, 0) & "若" Z(t) = 0)$。反射轨道在正游程上与 $y$ 同步增长，在 $Z = 0$ 处只作必要的推动。以累积输入 $x$ 与单位释放速率驱动的存储量满足边界积分方程 $ z(t) = z_0 + (x(t) - t) + integral_0^t bold(1)_{z(s) = 0} dif s $，而调节过程的跳满足 $I(t) - I(t^-) = max((x(t) - x(t^-)) - Z(t^-), 0)$。

在闭区间 $[a, b]$ 上，双侧推移由显式公式给出
$ Xi(t) = max(min(max(x(0) - b, 0), op("inf")_(u in [0, t]) (x(u) - a)), op("sup")_(s in [0, t]) min(x(s) - b, op("inf")_(u in [s, t]) (x(u) - a))) $，
反射轨道为 $Gamma(t) = x(t) - Xi(t)$。

#theorem[双侧反射的稳定性与分解][设 $a < b$，$x$ 在 $[0, T]$ 上连续。则 $Gamma$ 取值于 $[a, b]$，$Xi$ 连续且有界变差；推移关于一致范数是 $1$-Lipschitz 的，反射是 $2$-Lipschitz 的，两者常数皆最优。将 $Xi$ 作 Jordan 分解得到连续单调的调节过程 $L, U$，满足 $U - L = Xi$ 与 $Gamma = x + L - U$，且 $(Gamma, L, U)$ 是双侧 Skorokhod 问题的唯一解。若驱动路径为 $z_0 + integral_0^t mu(s, Z(s)) dif s + x(t) - x(0)$，其中 $mu$ 连续且局部 Lipschitz，则相应的双侧反射常微分方程有唯一的连续解。]

#proof[显式公式给出因果性与稳定性估计，连续性由公式中的运行下确界得到；调节过程由全变差的 Jordan 分解构造，唯一性由 Tanaka 型论证给出，反射常微分方程的解则由 Bielecki 范数下的压缩映射得到。]

#definition[r-尺度函数][设 $psi : bb(R) -> bb(R)$，$r >= 0$，并记右逆 $Phi(r) = op("sup") lr(\{w >= 0 | psi(w) <= r\})$。函数 $W : bb(R) -> bb(R)$ 称为 $psi$ 在速率 $r$ 处的尺度函数，若 $W$ 在 $(-infinity, 0)$ 上为零、在 $[0, infinity)$ 上非负连续，且对一切 $w > Phi(r)$ 有 $integral_0^infinity e^(-w y) W(y) dif y = 1 / (psi(w) - r)$。]

#theorem[尺度函数的存在唯一性与流出公式][设 $L$ 为谱负 Lévy 过程，其 Laplace 指数 $psi$ 满足 $psi(0) = 0$ 且在 $+infinity$ 处发散。则对每个 $r > 0$ 存在唯一的 $r$-尺度函数 $W^{(r)}$，并且 $log W^{(r)}$ 在 $(0, infinity)$ 上为凹函数。记 $K^{(r)}(x) = 1 + r integral_0^x W^{(r)}(y) dif y$，则对 $0 <= x <= u$ 与 $u > 0$，
$ bb(E)_x[e^(-r tau_u^+)] = W^{(r)}(x) / W^{(r)}(u) $，$ bb(E)_x[e^(-r tau_0^-)] = K^{(r)}(x) - (r / Phi(r)) W^{(r)}(x) $；
对反射过程的首达时刻有 $bb(E)[e^(-r tau^("inv")(u))] = K^{(r)}(z) / K^{(r)}(u)$。]

#proof[存在性由首次流出概率的 Laplace 变换构造，唯一性由 Laplace 变换的唯一性得到；双侧流出公式由强 Markov 性与尺度函数的定义推出，反射公式则是更新方程的解。]

尺度函数理论建立在谱单侧过程的首次通过理论之上。若 $psi(theta) = q > 0$ 且 $a > 0$，则首次严格上穿时刻 $tau_a^+$ 可测，并且 $bb(E)[e^(-q tau_a^+)] = e^(-theta a)$；在独立的速率为 $q$ 的指数时刻，运行上确界的尾为 $e^(-theta a)$，其期望为 $1/theta$。右逆 $Phi$ 在 $[0, infinity)$ 上连续且严格递增，并在 $+infinity$ 处发散；尺度函数满足更新方程 $W^{(r)}(x) = W_0(x) + r integral_0^x W_0(y) W^{(r)}(x - y) dif y$，并在 $r arrow.b 0$ 时逐点收敛到 $0$-尺度函数 $W_0$。

参数化族给出具体的例子。Gamma 从属过程的 Lévy 密度为 $(a / x) e^(-x / b)$，其 Laplace 指数为 $a log(1 + b lambda)$；逆高斯从属过程的密度为 $(delta / sqrt(2 pi x^3)) e^(-gamma^2 x / 2)$，Laplace 指数为 $delta (sqrt(gamma^2 + 2 lambda) - gamma)$。谱正 $alpha$-稳定的 Lévy 测度为 $sigma x^(-(alpha + 1)) dif x$，其中 $0 < alpha < 2$；当 $alpha < 1$ 时它有限变差，当 $alpha >= 1$ 时无限变差。Tempered 稳定测度与 CGMY 测度的特征指数同样具有显式闭式。

== 对数 Sobolev 不等式与线性二次高斯控制

设 $(Omega, cal(F), P)$ 为概率空间。对几乎处处非负且 $g log g$ 可积的 $g$，记
$ "Ent"_P (g) = integral g log g dif P - (integral g dif P) log (integral g dif P) $.
它对几乎处处相等不变，在常数函数上为零，并关于非负数乘齐次；在乘积空间上满足次可加性
$ "Ent"_(mu times nu) (g) <= integral "Ent"_nu (g(x, dot.op)) dif mu + integral "Ent"_mu (g(dot.op, y)) dif nu $,
有限乘积情形由归纳得到。

#definition[对数 Sobolev 不等式][设 $E$ 为实赋范空间，$mu$ 为其上的概率测度。称 $mu$ 满足常数为 $C$ 的对数 Sobolev 不等式，若对每个光滑且处处为正的函数 $h$，
$ "Ent"_mu (h) <= (C / 2) integral norm(nabla h)^2 / h dif mu $.
所有有效非负常数的下确界称为 $mu$ 的最优对数 Sobolev 常数。]

泛函熵由一个逐点的 Bregman 缺陷控制，由此得到变分刻画与刚性。

#theorem[泛函熵的变分公式][令 $d_t (x) = x log x - x log t - x + t$。对概率测度 $mu$ 与上述 $g$，
$ "Ent"_mu (g) = inf_(t > 0) integral d_t (g) dif mu = integral d_(integral g dif mu) (g) dif mu $.
特别地 $0 <= "Ent"_mu (g)$，且等号成立当且仅当 $g$ 几乎处处等于其期望；当 $integral g dif mu = 1$ 时，$"Ent"_mu (g)$ 正是测度 $g dif mu$ 相对于 $mu$ 的相对熵。]
#proof[由逐点不等式 $d_t (x) >= 0$ 积分并取下确界，其中 $t = integral g dif mu$ 时取等；对偶地，$"Ent"_mu (g)$ 等于 $integral g u dif mu - (integral g dif mu) log integral exp(u) dif mu$ 关于有界可测 $u$ 的上确界。]

#theorem[高斯情形与张量化][设 $E$ 为有限维实内积空间，$gamma$ 为其上的标准高斯测度。则对光滑 $g$，
$ "Ent"_gamma (g^2) <= 2 integral norm(nabla g)^2 dif gamma $，
且常数 $1$ 最优；协方差为 $S$ 的多元高斯测度满足常数 $lambda_"max"(S)$。若可分 Hilbert 空间 $E_i$ 上的概率测度 $mu_i$ 都满足常数 $C$，则其有限 $ell^2$ 乘积测度也满足常数 $C$，且乘积的最优常数等于各因子最优常数的上确界。]
#proof[一维情形由旋转插值下泛函熵的精确耗散恒等式与 Fisher 信息界给出，再由梯度范数的勾股分解作有限维张量化；$g(x) = exp(x / 2)$ 给出取等。]

#theorem[其他模型与扰动][设 $E$ 为有限维实内积空间。若 $U$ 为 $lambda$-强凸势且 $lambda > 0$，则密度正比于 $exp(-U)$ 的 Gibbs 测度满足常数 $1 / lambda$；强凸性只在某个球外成立时，仍有某个有限常数。圆周 $bb(R) / T bb(Z)$ 上的归一化 Haar 概率测度满足
$ "Ent"(u^2) <= 10 T^2 integral (partial u)^2 $，
平坦环面与圆周的乘积上有相应的张量化形式。中心在原点、边长为 $2R$ 的半开立方体上的均匀测度满足常数 $2 R^2 / pi$，与维数无关；完全图 $K_q$（$q >= 3$）上的均匀测度满足最优常数 $(q - 2) / ((q - 1) log (q - 1))$；支撑在半径 $r$ 的闭球内的对数凹概率测度满足常数 $5 r^2$。若 $mu$ 满足常数 $C$ 的对数 Sobolev 不等式且势 $V$ 满足 $a <= V <= b$，则指数倾斜测度满足常数 $exp(b - a) C$。]

对数 Sobolev 不等式蕴含同常数的 Poincaré 不等式；而对标准高斯测度上的偶函数，Poincaré 常数可改进为 $1 / 2$。

#corollary[集中、运输熵与超压缩][若 $mu$ 满足常数 $C$ 的对数 Sobolev 不等式，则每个 $K$-Lipschitz 函数 $f$ 满足
$ integral exp(lambda (f - integral f dif mu)) dif mu <= exp(lambda^2 C K^2 / 2) $
与
$ mu (lr(\{ x | epsilon <= f(x) - integral f dif mu \})) <= exp(- epsilon^2 / (2 C K^2)) $；
对任意概率测度 $nu$ 有 $W_1 (nu, mu)^2 <= 2 C "KL"(nu, mu)$。沿高斯 Ornstein–Uhlenbeck 半群 $P_t$ 有 $norm(P_t f)_(L^q) <= norm(f)_(L^p)$，只要 $exp(2 t) >= (q - 1) / (p - 1)$。高斯情形下前两式的常数都是最优的。]
#proof[前两式由 Herbst 的微分不等式方法得到；运输熵不等式由 $T_1$ 的标准论证推出，超压缩则由 Gross 微分不等式与 Minkowski 张量化得到。]

#theorem[线性二次高斯控制与滤波][考虑离散时间系统 $x_(t+1) = A x_t + B u_t + xi_t$，$y_t = H x_t + omega_t$，过程噪声与观测噪声的协方差为 $Omega_xi$、$Omega_omega$。有限时域二次代价下的最优反馈由 Riccati 递推
$ P_t = Q + A^top P_(t+1) A - A^top P_(t+1) B (R + B^top P_(t+1) B)^(-1) B^top P_(t+1) A $
与增益 $L_t = (R + B^top P_(t+1) B)^(-1) B^top P_(t+1) A$ 给出，且每个 $P_t$ 对称半正定。一步预测误差协方差
$ cal(K)(P) = (A - K H) P (A - K H)^top + Omega_xi + K Omega_omega K^top $
在 Kalman 增益 $K^star = A P H^top (H P H^top + Omega_omega)^(-1)$ 处取得 Loewner 序下的最小值，并且它是唯一的迹极小元。]
#proof[分别由控制代价与预测误差协方差的配方恒等式得到；Loewner 最优性再用观测噪声的正定性与逆矩阵的反单调性。]

当噪声与状态或控制相乘时，控制 Hessian 增广为 $R + B^top Z^x B + sum_i C_i^top (Z^x + Z^e) C_i$，相应的代价与协方差递推仍保持对称半正定，并在乘性噪声消失时退化为通常的 LQR 与 Kalman 递推。时变情形下，一致完全可观测性与噪声协方差的一致有界保证误差协方差一致有界；若放弃观测矩阵的范数界，则有反例。连续时间部分，设 $W^k$ 为一族两两交叉正交的滤波布朗运动，仿射线性方程
$ dif X_t = (A(t) X_t + b_t) dif t + sum_k (C_k (t) X_t + sigma_(k,t)) dif W_t^k $
有整体强解：它由 Picard 迭代构造，迭代在每个紧区间上按运行上确界的 $L^2$ 范数收敛；解在不可区分意义下唯一，并满足 Grönwall 型稳定性界。其二阶矩矩阵 $U(t) = bb(E)[X_t X_t^top]$ 满足 Lyapunov–Itô 方程
$ U'(t) = A(t) U(t) + U(t) A(t)^top + sum_k C_k (t) U(t) C_k (t)^top $。
控制输入取自半直线上可预测过程构成的 $L^2$ 空间，该空间与逐步可测过程空间线性等距同构。

== 长程相关与 Malliavin 分析

设 $H$ 为实内积空间，$(Omega, P)$ 为概率空间。线性映射 $W : H -> (Omega -> bb(R))$ 若使每个 $W h$ 可测且服从均值为 $0$、方差为 $norm(h)^2$ 的正态分布，则称为 $H$ 上的等距正态过程。此时 $bb(E)[W h] = 0$，$bb(E)[W h_1 W h_2] = lr(chevron.l h_1, h_2 chevron.r)$，故 $W$ 给出 $H$ 到 $L^2(P)$ 的线性等距。Wick 指数 $cal(E)_h = exp(W h - frac(norm(h)^2, 2))$ 平方可积、期望为 $1$，且 $bb(E)[cal(E)_(h_1) cal(E)_(h_2)] = exp(lr(chevron.l h_1, h_2 chevron.r))$。

#definition[Hermite 系数与 Hermite 秩][记 $gamma$ 为标准正态测度，$H_q$ 为概率论者的 Hermite 多项式，$J_q(G) = integral G(x) H_q(x) dif gamma(x)$。若 $G in L^2(gamma)$，$m >= 1$，对 $1 <= q < m$ 有 $J_q(G) = 0$ 而 $J_m(G) != 0$，则称 $G$ 的 Hermite 秩为 $m$。若每个次水平集示性函数 $bb(1)_(G <= x)$ 的低于 $m$ 阶系数均为零，而某个阈值处 $m$ 阶系数非零，则称 $G$ 的示性 Hermite 秩为 $m$。]

#theorem[Mehler–Hermite 协方差展开][设 $(X, Y)$ 为零均值、单位方差、相关系数为 $rho$ 的联合正态对，$f, g in L^2(gamma)$。则 $bb(E)[f(X) g(Y)] = sum_(q >= 0) frac(J_q(f) J_q(g), q!) rho^q$，中心化形式只保留 $q >= 1$ 的项。特别地，对单位向量 $h_1, h_2$ 有 $bb(E)[H_m(W h_1) H_n(W h_2)] = cases(m! rho^m & "若" m = n, 0 & "否则")$，其中 $rho = lr(chevron.l h_1, h_2 chevron.r)$。若 $f$ 的系数在 $k$ 阶以下全为零，则协方差绝对值不超过 $abs(rho)^k$ 与尾部 Bessel 和之积。]

四变量情形按配对图展开：期望 $bb(E)[product_(i=1)^4 H_m(X_i)]$ 是对满足 $a + b + c = m$ 的三元组求和，权为 $(m!)^4 / ((a!)^2 (b!)^2 (c!)^2)$；减去两组不交配对之积恰去掉非连通图。三个二阶 Hermite 多项式之积的期望恰为 $8 R_(12) R_(23) R_(31)$，而倾斜指数矩满足 $bb(E)[product_i exp(t_i X_i - frac(t_i^2, 2))] = exp(sum_(i < j) t_i t_j R_(i j))$。

在乘积空间 $(bb(R)^iota, gamma^iota)$ 上，归一化多元 Hermite 多项式 $Psi_a (x) = product_i H_(a_i)(x_i) / sqrt(a_i!)$ 构成正交基。记 $cal(H)_n$ 为由 $abs(a) = n$ 的 $Psi_a$ 张成的第 $n$ 阶 Wiener–Itô 混沌子空间，$J_n$ 为到它的正交投影。

#theorem[Wiener–Itô 混沌分解][对每个 $F in L^2(gamma^iota)$，有 $F = sum_(n >= 0) J_n F$，$norm(F)^2 = sum_(n >= 0) norm(J_n F)^2$ 以及 $"Var"(F) = sum_(n >= 0) norm(J_(n+1) F)^2$；各阶混沌子空间两两正交，且 $J_m J_n = delta_(m n) J_n$。]

谱 Ornstein–Uhlenbeck 半群 $T_t$ 在 $Psi_a$ 上乘以 $exp(- abs(a) t)$，它是自伴压缩半群，并与 $J_n$ 交换；若 $J_0 F = 0$，则 $norm(T_t F)^2 <= exp(-2 t) norm(F)^2$。Dirichlet 能 $cal(E)(F) = sum_a abs(a) abs(hat(F)(a))^2 = sum_(n >= 1) n norm(J_n F)^2$。

#theorem[谱 Poincaré 不等式][若 $cal(E)(F) < infinity$，则 $"Var"(F) <= cal(E)(F)$，等号成立当且仅当对一切 $n >= 2$ 有 $J_n F = 0$。]

Nelson–Bonami 超压缩性给出：若 $Z in cal(H)_k$ 且 $p >= 2$，则 $norm(Z)_p <= (p - 1)^(k/2) norm(Z)_2$；对次数不超过 $q$ 的多元多项式与非齐次混沌元，常数换成 $(q + 1)(p - 1)^(q/2)$，Janson 矩不等式则给出 $norm(P)_p <= (p - 1)^(d/2) norm(P)_2$。

Malliavin 演算在有限坐标空间上展开：经典梯度 $(D F)_i = partial_i F$、Skorokhod 散度 $delta(u) = sum_i (x_i u_i - partial_i u_i)$、Ornstein–Uhlenbeck 算子 $L F = sum_i (partial_i^2 F - x_i partial_i F)$，以容许观测量为检验函数得到弱定义，弱导数与弱散度在 $L^2$ 中唯一。分部积分及其迭代形式 $integral H_alpha f dif gamma^iota = integral partial^alpha f dif gamma^iota$（要求各阶偏导具指数增长）给出 Hermite 多项式与偏导的对偶。乘积法则 $delta(F u) = F delta(u) - lr(chevron.l D F, u chevron.r)$、分解 $L = - delta D$、交换关系 $[partial_i, delta_j] = delta_(i j)$ 与 Meyer 等距恒等式成立；对导数有界的 $C^1$ 函数 $psi$ 有链式法则 $D psi(F) = psi'(F) D F$。

#proposition[Malliavin–Sobolev 空间的谱刻画][$F$ 属于 $bb(D)^(1,2)(gamma^iota)$ 当且仅当 $sum_a abs(a) abs(hat(F)(a))^2 < infinity$，此时 $sum_i norm(D_i F)_2^2 = sum_a abs(a) abs(hat(F)(a))^2$。]

设 $P_k$ 为对前 $k$ 个坐标取条件期望的投影，$Delta_k = P_(k+1) - P_k$。则 $F - bb(E)[F] = sum_k Delta_k F$，各增量两两正交；对无平方多重指标的 Hermite 组合，有精确的 Clark–Ocone 表示 $F = bb(E)[F] + sum_k (P_k partial_k F)(x) x_k$，并由此得到方差夹逼 $sum_k integral (P_k partial_k F)^2 dif gamma^d <= "Var"(F) <= sum_k integral (partial_k F)^2 dif gamma^d$。

记 $K = (-L)^(-1)$ 为谱伪逆，它在零阶混沌上为零、在 $n$ 阶混沌上乘以 $n^(-1)$，Malliavin–Stein 权为 $W_F = sum_i (D_i F)(D_i K F)$。它可积且 $integral W_F dif gamma^iota = "Var"(F)$，在 $n$ 阶混沌上化为 $frac(1, n) sum_i (D_i F)^2$。

#theorem[Nourdin–Peccati 正态逼近][设 $F in bb(D)^(1,2)(gamma^iota)$ 中心化，$psi in C^1(bb(R))$ 导数有界，则 $integral F psi(F) dif gamma^iota = integral psi'(F) W_F dif gamma^iota$。于是对 $1$-Lipschitz 的 $h$ 及标准正态变量 $Z$ 有 $abs(bb(E)[h(F)] - bb(E)[h(Z)]) <= sqrt(frac(2, pi)) integral abs(1 - W_F) dif gamma^iota$；取示性函数得 Kolmogorov 界 $sup_z abs(P(F <= z) - Phi(z)) <= integral abs(1 - W_F) dif gamma^iota$。]

#definition[长程相关协方差序列][实序列 $r$ 称为记忆指数 $D in (0, 1)$、缓变因子 $L$ 的长程相关协方差序列，若 $L$ 可测且缓变，并且 $r(k) / (k^(-D) L(k)) -> 1$（$k -> infinity$）。]

当 $1/2 < H < 1$ 时，分数高斯噪声增量的相关序列 $r(k) = frac((k + 1)^(2H) - 2 k^(2H) + abs(k - 1)^(2H), 2)$ 是记忆指数 $D = 2 - 2H$、缓变因子为常数 $H(2H - 1)$ 的长程相关序列。Karamata 幂和渐近给出 $sum_(k < n) k^(-alpha) L(k) tilde frac(n^(1 - alpha) L(n), 1 - alpha)$（$alpha < 1$），相应的 Toeplitz 双重和极限为 $2 / ((1 - alpha)(2 - alpha))$。

#theorem[Hermite 部分和的方差渐近][设 $(X_i)$ 为协方差序列 $r$ 的平稳中心化单位方差高斯序列，$m D < 1$。则 $bb(E)[(sum_(i < n) H_m(X_i))^2] = m! sum_(i, j < n) r(abs(i - j))^m$，且该量与 $n^(2 - m D) L(n)^m$ 之比趋于 $frac(2 m!, (1 - m D)(2 - m D))$。]

若 $r(k) > 0$ 对一切 $k$ 成立，则二阶 Hermite 部分和的三阶矩严格为正，故其分布不可能是正态的。块长 $l(n) -> infinity$ 且 $l(n) = O(n^(1 - epsilon))$ 时，跨块的四重图和以多项式速率衰减。

在 Bernoulli 空间 $Omega = lr(\{ -1, 1 \})^bb(N)$ 上取参数序列 $p_n in (0, 1)$ 所决定的乘积测度 $bb(P)_p$，标准化坐标 $Z_n$ 相互独立、零均值、单位二阶矩，而 Walsh 混沌单项式 $Z_sigma = product_(j in sigma) Z_j$（$sigma$ 取遍有限子集）构成 $L^2(bb(P)_p)$ 的正交基。消灭算子 $partial_k$ 与产生算子 $partial_k^*$ 满足 $partial_k^2 = 0$ 与 $partial_k partial_k^* + partial_k^* partial_k = 1$，不同时刻的算子彼此交换；移位 $S_k = partial_k^* + partial_k$ 是自伴对合，数算子 $N_k = partial_k^* partial_k$ 是投影。支撑在 $lr(\{ 0, dots, n \})$ 内的单项式张成维数为 $2^(n + 1)$ 的闭子空间，其正交投影强收敛于恒等。

有限样本的 Rademacher 对称化给出单调族的极大不等式：线性型的二阶矩恒等式与四阶矩界成立，配合单调二进链式法，得到与维数无关的 $L^2$、$L^1$ 上界，适用于移动块自助法的单调经验计数过程。

== Marcum Q 函数与 Markov 分枝过程

一阶 Marcum $Q$-函数是非中心卡方分布的上尾概率，它既刻画复高斯检测问题中的尾部概率，又为带移民的 Markov 分枝过程提供极限分布的解析工具。

#definition[一阶 Marcum $Q$-函数][
设 $X$ 服从自由度为 $2$、非中心参数为 $a^2$ 的非中心卡方分布。对 $b >= 0$ 令
$ Q_1(a, b) = bb(P)\{ X > b^2 \} = 1 - F_(chi^2_2 (a^2))(b^2), $
并约定 $b < 0$ 时 $Q_1(a, b) = 1$。
]

该函数在 $b >= 0$ 上等于非中心卡方测度在区间 $(b^2, infinity)$ 上的质量。其 Poisson–Erlang 级数对一切 $a in bb(R)$ 与 $b >= 0$ 收敛到 $Q_1(a, b)$；当 $a >= 0$ 时它还可写成在 $(b, infinity)$ 上以修正 Bessel 函数 $I_0$ 为核的 Rice 积分表示，并在 $a = 0$ 处退化为 Rayleigh 尾概率。

#theorem[Marcum $Q$-函数的性质][
函数 $Q_1$ 处处满足 $0 <= Q_1(a, b) <= 1$，且关于 $(a, b)$ 联合 Borel 可测。对固定的 $a$，映射 $b mapsto Q_1(a, b)$ 在 $bb(R)$ 上连续并在 $[0, infinity)$ 上严格递减；对固定的 $b > 0$，映射 $a mapsto Q_1(a, b)$ 在 $[0, infinity)$ 上严格递增。此外 $Q_1(a, 0) = 1$，$Q_1(0, b) = e^(-b^2 / 2)$，且当 $a > 0$、$b > 0$ 时有严格下界 $e^(-b^2 / 2) < Q_1(a, b)$。
]

#proof[
取值范围与联合可测性直接由尾概率表示得到；连续性与严格单调性由 Poisson–Erlang 级数或 Rice 积分表示中被积函数对参数的依赖推出；严格下界则由级数的首项与其余正项比较得到。
]

沿对角线有 Brychkov 恒等式：对一切 $a >= 0$，
$ Q_1(a, a) = (e^(-a^2) I_0(a^2) + 1) / 2, $
而 $a < 0$ 时 $Q_1(a, a) = 1$，可见条件 $a >= 0$ 是精确的。广义 Marcum $Q$-函数在一阶情形与 $Q_1$ 完全一致，故同一恒等式对其成立；把 $a = sqrt(2u)$ 代入并作代换 $t = s^2 / 2$，还得到对角值与修正 Bessel 尾积分之间的 Laplace–Bessel 恒等式。特别地，零非中心情形的中位数由 $Q_1(0, sqrt(2 op("ln") 2)) = 1 / 2$ 给出。

#proposition[复高斯坐标的尾概率][
设 $Z$ 是均值为 $m$、协方差为 $C$ 的真复高斯随机向量，且第 $i$ 个坐标的方差满足 $op("Re")(C_(i i)) > 0$。则对一切 $t >= 0$ 与 $T > 0$，模的上尾概率 $bb(P)\{ norm(Z_i) > t \}$ 与模平方的上尾概率 $bb(P)\{ norm(Z_i)^2 > T \}$ 都可用 $Q_1$ 表示；当 $m_i = 0$ 时二者退化为零非中心情形的指数尾概率。固定 $T > 0$ 时，模平方的上尾概率关于 $norm(m_i)$ 严格递增。
]

例如均值为 $(1 + i, 0)$、协方差为 $2 I_2$ 的二维真复高斯向量，其第一坐标模平方超过 $1$ 的概率等于 $Q_1(sqrt(2), 1)$，并严格大于相应的中心化 Rayleigh 尾概率。

下面转向分枝过程。固定分枝速率 $mu > 0$ 与 $bb(N)$ 上的后代分布 $nu$。

#definition[连续时间 Markov 分枝树][
设 $U$ 为有限自然数序列构成的顶点集。Ulam–Harris 树的样本空间为
$ Omega = (U -> bb(R)) times (U -> bb(N)), $
两个坐标分别给出各顶点的寿命与后代数，其上赋予乘积测度
$ bb(P)_(mu, nu) = lr(( times.o.big_(u in U) op("Exp")(mu) )) times.o lr(( times.o.big_(u in U) nu )) . $
对 $omega in Omega$ 与 $t in bb(R)$，记 $Z_(<= N)(t, omega)$ 为深度不超过 $N$ 的存活个体数，并令 $Z(t, omega) = sup_(N in bb(N)) Z_(<= N)(t, omega)$ 为 $t$ 时刻的群体大小。
]

#theorem[非爆破、一阶矩与生成函数][
设 $mu > 0$，后代分布 $nu$ 的均值 $m(nu) = sum_(k in bb(N)) k nu(k)$ 有限，并记 $f(s) = sum_(k in bb(N)) nu(k) s^k$。则对每个 $t >= 0$，$Z(t) < infinity$ 几乎必然成立，$Z(t)$ 可积，且
$ bb(E)_(mu, nu)[Z(t)] = e^((m(nu) - 1) mu t) . $
单祖先概率生成函数 $F(t; s) = bb(E)_(mu, nu)[s^(Z(t))]$ 满足更新方程
$ F(t; s) = e^(-mu t) s + integral_0^t mu e^(-mu (t - v)) f(F(v; s)) dif v , $
并且是 Kolmogorov 后向方程
$ (partial F)/(partial t) (t; s) = mu lr(( f(F(t; s)) - F(t; s) )) $
在 $[0, infinity)$ 上取值于 $[0, 1]$ 的唯一解。
]

#proof[
按根分解，一棵树由根的寿命、根的后代数以及各棵相互独立的子树组成。对深度截断的 $Z_(<= N)$ 归纳取期望，再用单调收敛令 $N -> infinity$，即得一阶矩公式与非爆破性。更新方程来自对根寿命作条件化；将其对 $t$ 求导得到后向方程，其解在 $[0, 1]$ 中的唯一性由 Grönwall 不等式给出。
]

生成函数还满足初值 $F(0; s) = s$、归一化 $F(t; 1) = 1$、对 $s in [0, 1)$ 的严格次归一性以及半群性质 $F(t_1 + t_2; s) = F(t_1; F(t_2; s))$，并关于 $t$ 与 $s$ 连续。在临界情形 $m(nu) = 1$ 且 $nu(1) < 1$ 时，$s < f(s)$ 对一切 $s in [0, 1)$ 成立，因而不变测度生成函数
$ U(s) = integral_0^s (f(u) - u)^(-1) dif u $
在 $[0, 1)$ 上连续可微，并满足线性化恒等式 $U(F(t; s)) = U(s) + mu t$。令 $V(x) = U(1 - x^(-1))$，$W = V^(-1)$，则
$ (1 - F(t; s))^(-1) = W(mu t + V((1 - s)^(-1))) , $
特别地 $(1 - F(t; 0))^(-1) = W(mu t)$。若 $f(s) = s + (1 - s)^(gamma + 1) L((1 - s)^(-1))$，其中 $gamma in (0, 1]$，$L$ 缓变且正，则 $V(x) = integral_1^x v^(gamma - 1) L(v)^(-1) dif v$ 在无穷远处以指数 $gamma$ 正则变化，而 $W(y) -> infinity$。

带非齐次 Poisson 移民的分枝过程由带标 Poisson 随机测度构造：每个移民点记录到达时刻、批量大小以及相互独立的后代树，其响应之和给出 $t$ 时刻的群体大小 $Y(t)$；即使批量分布的均值无穷，该过程仍几乎必然不爆破。记 $g$ 为批量分布的生成函数，$r$ 为到达强度，$q(u; s) = 1 - g(F(u; s))$，则 Sevastyanov–Yanev 恒等式给出
$ bb(E)[s^(Y(t))] = Phi(t; s) = exp lr(( - integral_0^t r(t - u) q(u; s) dif u )) , $
从而非灭绝概率为 $1 - Phi(t; 0)$，条件生成函数为 $1 - (1 - Phi(t; s)) / (1 - Phi(t; 0))$，归一化的 Laplace 变换则由 $s = e^(-lambda / a)$ 代入得到。

#theorem[Karamata 卷积渐近][
设 $r$ 在 $[0, infinity)$ 上 Borel 可测且局部可积，$q >= 0$ 非增，二者分别以指数 $-theta$ 与 $-eta$（$theta, eta > 0$）正则变化，并记 $R(t) = integral_0^t r(u) dif u$、$Q(t) = integral_0^t q(u) dif u$。则当 $t -> infinity$ 时
$ integral_0^t r(t - u) q(u) dif u tilde.eq cases(
  R(t) q(t) + Q(t) r(t) & "若" theta >= 1, eta >= 1,
  R(t) q(t) & "若" theta >= 1, 0 < eta < 1,
  Q(t) r(t) & "若" 0 < theta < 1, eta >= 1,
  t r(t) q(t) op("B")(1 - eta, 1 - theta) & "若" 0 < theta < 1, 0 < eta < 1
) . $
]

#proof[
把积分按 $u$ 与 $t - u$ 的相对大小分割，用 Potter 界控制正则变化函数在有界区间上的比值，再对每一段应用 Karamata 原函数定理；四个区域分别对应两个原函数中哪一个发散，或二者由 Beta 积分给出主部。
]

当 $theta + eta = 1$ 时，Euler 反射公式 $op("B")(1 - theta, theta) = pi / sin(pi theta)$ 把最后一个区域化为 $pi t r(t) q(t) / sin(pi theta)$。同一套论证还给出原函数渐近 $integral_0^t r(u) dif u tilde.eq t r(t) / (1 - theta)$（$theta < 1$），以及 $theta >= 1$ 时原函数的缓变性；正则变化函数在正指数下的复合仍正则变化，指数相乘。

由此得到临界与无限方差情形下的若干显式极限分布：幂型 Mittag–Leffler 分布，其 Laplace 变换为 $lambda mapsto 1 - lambda^alpha (1 + lambda^gamma)^(-alpha / gamma)$（$alpha, gamma in (0, 1]$）；其零膨胀混合 $w delta_0 + (1 - w) D(alpha, gamma)$；Beta 幂尺度混合；强度为 $K op("B")(1 - theta, 1 - alpha / gamma)$ 的零截断复合 Poisson 分布；以及 Laplace 变换为 $lambda mapsto e^(-lambda^alpha)$ 的单侧稳定分布。在齐次移民的临界情形还构造出平稳分布 $pi$，条件 Laplace 变换的收敛通过连续性定理转化为依分布收敛与分布函数的逐点收敛。

== 马尔可夫链的遍历性、集中与混合

设 $(E, cal(E))$ 为可测空间。$E$ 上的马尔可夫核 $kappa$ 是指一族概率测度 $kappa(x, dot.c)$，使 $x mapsto kappa(x, A)$ 对每个可测集 $A$ 可测。给定初始概率测度 $nu$，记 $bb(P)_nu$ 为轨道空间 $bb(N) -> E$ 上由 $nu$ 与 $kappa$ 确定的路径律。

#definition[不变测度与可逆性][概率测度 $pi$ 称为 $kappa$-不变的，若 $pi(A) = integral kappa(x, A) dif pi(x)$ 对一切可测集 $A$ 成立；若进一步 $pi(d x) kappa(x, d y) = pi(d y) kappa(y, d x)$，则称 $kappa$ 关于 $pi$ 可逆。]

漂移与小集条件是构造不变测度的标准途径。设非负函数 $V$ 满足 $kappa V (x) <= lambda V(x) + b$，其中 $0 <= lambda < 1$、$b >= 0$；又设集合 $C = \{x : V(x) <= K\}$ 是小集，即 $kappa$ 的某次幂在 $C$ 上被同一个概率测度以常数 $epsilon > 0$ 一致下界控制。则 $V$ 关于每一步转移律可积，并满足有限时域矩界 $kappa^n V (x) <= lambda^n V(x) + frac(b, 1 - lambda)$。

#theorem[漂移–小集几何遍历定理][在上述条件下，$kappa$ 有唯一的不变概率测度 $pi$，$V$ 关于 $pi$ 可积，且存在常数 $c > 0$ 与 $0 <= rho < 1$，使 $kappa^n(x, dot.c)$ 以 $V$-加权全变差范数几何收敛于 $pi$。]

#proof[小集条件给出 $kappa$ 的某次幂在 $C$ 上的一致 Doeblin 压缩，漂移不等式迭代后控制返回 $C$ 的时间；两者结合得到全变差意义下的柯西列，其极限即不变测度，唯一性由压缩性推出。]

把这一构造落实到密度上可得定量的多步收缩。若独立驱动输入或齐次马尔可夫驱动的每一步分布都被参考测度 $sigma$ 以常数 $alpha$ 密度控制，则沿迭代随机作用的 $n$ 步积分被 $alpha^n$ 控制；对 $L^2$ 矩应用 Cauchy–Schwarz 与 Jensen 不等式，可把它转化为幂次 $frac(1, 2 d)$ 型的收缩界。同一机制用于双边平稳的因果随机迭代过程 $X_(v+1) = Phi(X_v, xi_v)$：若某次迭代满足几何漂移与小集条件，则过去与未来之间的强混合系数以几何速率衰减。

#theorem[块移位 Chernoff 界][设 $g$ 只依赖于轨道的前 $m$ 个坐标且取值于 $[0, M]$，并存在 $C >= 0$ 使从任意初态出发的指数矩 $bb(E)_y[e^(t g)] <= C$。则对步长 $s >= m$ 与任意偏移，块和 $S_k = sum_(i < k) g(omega_(j + i s))$ 满足 $bb(P)_x(S_k >= a) <= C^k e^(- t a)$。对 $-t$ 的指数矩作同样假设即得下尾界。]

#proof[对 $e^(t S_k)$ 用 Markov 不等式，并按块依次条件化；每一步的条件期望由指数矩假设控制，归纳即得所需的界。]

其基础是取值于 $[0, c]$ 的随机变量的弦凸性估计 $e^(t x) <= 1 + x frac(e^(t c) - 1, c)$。同样的思路给出有限不可约链上边报酬的 Hoeffding 型不等式，以及多步 Doeblin 小化链的指数集中不等式。

在有限状态空间上，谱方法给出更精确的混合速率。固定不变概率测度 $pi$，记 $op("Var")_pi(f)$ 为 $f$ 的 $pi$-方差，$cal(E)_(kappa, pi)(f) = lr(chevron.l (I - P_kappa) f, f chevron.r)_pi$ 为 Dirichlet 能量，并定义瓶颈电导 $Phi_*$ 为所有满足 $0 < pi(A) <= frac(1, 2)$ 的集合上割流量与 $pi(A)$ 之比的下确界。

#theorem[离散 Cheeger 不等式][设 $kappa$ 关于 $pi$ 可逆，变分谱隙定义为 $gamma = inf frac(cal(E)_(kappa, pi)(f), op("Var")_pi(f))$，其中 $f$ 取遍方差为正的函数，则 $frac(1, 2) Phi_*^2 <= gamma <= 2 Phi_*$。]

#proof[上界由示性函数给出；下界则把 Dirichlet 能量按 $f$ 的水平集分层，用余面积式的估计把能量控制为 $sqrt(op("Var")_pi(f))$ 的倍数。]

由此得到惰性链的方差按 $(1 - frac(gamma, 2))^(2 n)$ 衰减以及相应的全变差混合界。反向地，瓶颈比给出混合时间下界 $frac(frac(1, 2) - epsilon, Phi(A)) <= t_"mix"(epsilon)$，而最大行间全变差距离满足次乘性 $overline(d)(s + t) <= overline(d)(s) overline(d)(t)$，故在混合时间的倍数步上几何衰减。

对聚合过程 $Y_n = f(Z_n)$，即使 $Z_n$ 是马尔可夫链，$Y_n$ 一般也不是，三点状态上的确定性链给出显式反例。若 $f$ 的每个纤维上的状态给出相同的一步转移分布，或对所有 $n$ 给出相同的 $n$ 步转移分布，则聚合过程仍是马尔可夫链，其转移核由纤维上的公共值给出。在有限链上，强可聚并性等价于存在商矩阵 $hat(M)$ 使交织恒等式 $M Phi_f = Phi_f hat(M)$ 成立；此时把平稳分布沿纤维求和即得商链的平稳分布。

任意有限行随机矩阵的 Cesàro 平均 $frac(1, T) sum_(t < T) P^t$ 逐项收敛到一个行随机幂等矩阵 $P^*$，满足 $P P^* = P^* P = P^*$，且 $P^*$ 把每个向量送到其唯一的调和分量；不可约时 $P^*$ 的各行相同，即唯一平稳分布，多链情形则依赖于初态，周期链的幂本身可以不收敛。

#example[典型链][图上的简单随机游走关于度数测度可逆，图同构与加法群上的平移保持其返回概率与访问次数的分布。反射生灭链的周期为 2，循环类即奇偶类，尺度函数给出双壁离出概率，而不变概率测度存在的充要条件是权重 $product_(j < x) frac(p_j, 1 - p_(j+1))$ 可和。Burnside 过程关于轨道加权均匀分布可逆；相邻换位洗牌的惰性链的松弛时间至多为 $C n^3 log n$；当反馈满足 $sum_k f(k)^(-1) < infinity$ 时，非线性球入箱过程几乎必然被唯一的箱子垄断。]

== 马尔可夫链的不变测度、遍历性与混合

设 $E$ 为可测空间，$kappa$ 为 $E$ 上的马尔可夫核，即每个状态 $x$ 对应概率测度 $kappa(x, dot)$。给定初始测度 $nu$ 与一列核 $(kappa_n)_n$，逐步延拓得到 $bb(N) -> E$ 上的路径测度：第 $0$ 个坐标的分布为 $nu$，前缀 $(x_0, dots, x_n)$ 与 $x_(n+1)$ 的联合分布由前缀分布经 $kappa_n$ 推进一步得到，第 $n+1$ 个边缘分布由第 $n$ 个边缘分布经 $kappa_n$ 推前得到。这样的路径测度唯一，核恒定时即化为齐次链的路径律。它对过去事件满足一步马尔可夫性，并可由独立噪声经可测映射逐步模拟得到。

#definition[不变测度与可逆性][测度 $pi$ 称为 $kappa$-不变的，若 $pi$ 经 $kappa$ 推前仍为 $pi$；若对任意可测集 $A, B$ 有
$ integral_A kappa(x, B) dif pi(x) = integral_B kappa(x, A) dif pi(x) $，
则称链关于 $pi$ 可逆。]

#theorem[Kolmogorov 环判据][设不可约可数状态链的转移概率满足：$kappa(x, y) > 0$ 蕴含 $kappa(y, x) > 0$。它存在严格正的 $sigma$-有限可逆测度，当且仅当任一闭合路径的正向转移概率乘积等于其反向乘积；此时由基点 $x_0$ 到 $y$ 的路径权之比给出的测度可逆，且它可和当且仅当存在可逆概率测度。]

惰化核 $kappa_alpha = alpha thin op("id") + (1 - alpha) kappa$ 保持不变性与可逆性，当 $alpha < 1$ 时反之亦然，并在 $alpha > 0$ 时使链非周期。

#theorem[Foster–Lyapunov 正则性][设 $A$ 有限非空，$V >= 0$ 可测，且在 $A$ 外有 $epsilon + kappa V(x) <= V(x)$，$epsilon > 0$。则自 $A$ 出发的首次回访平均时间不超过 $1 + kappa V(x)/epsilon$；若链不可约，则它正常返并存在唯一的不变概率测度。更一般地，若 $f + kappa V <= V + c$，则 $integral f dif pi <= integral c dif pi$。]

多步一致负漂移配合轻尾增量给出 $pi$ 下 $V$ 的指数矩与各阶多项式矩的显式界，并推出不可约非周期链的遍历性。Feller 核的 Cesàro 平均的弱聚点仍是不变概率测度；紧性不可省，实轴上的平移核没有不变概率测度。

一般状态空间上，Harris 常返性由正时刻访问集合的期望次数刻画。排除非平凡循环分解的非周期性，加上小集上的 Doeblin 小化，使链依全变差收敛到唯一的不变概率测度；若小集上首次返回时间的指数矩有限，则收敛是几何的。几何遍历性要求存在 $pi$-可积包络 $M$ 与 $rho < 1$ 使
$ norm(kappa^n(x, dot) - pi)_(upright("TV")) <= M(x) rho^n $，
其最优速率小于 $1$ 当且仅当链几何遍历。漂移条件与小集小化还给出加权振幅半范数的一步压缩 $norm(kappa phi)_(V, beta) <= rho thin norm(phi)_(V, beta)$，从而得到有界可测量的几何 $L^1(pi)$ 压缩。不可约的 Metropolis–Hastings 核在目标密度的正集上 Harris 常返；平稳链的坐标 $phi$-混合系数次可乘，并在几何遍历时几何衰减。

#theorem[有限链的几何混合][设 $P$ 为有限状态空间上的行随机矩阵，不可约且非周期，$pi$ 为其平稳分布。记 $delta(Q) = sum_(y in S) min_(x in S) Q(x, y)$，则存在 $k$ 使 $delta(P^k) > 0$，且对 $rho = (1 - delta(P^k)/2)^(1/k) in (0, 1)$ 及任意初始分布 $nu$ 有
$ norm(nu P^t - pi)_(upright("TV")) <= 2 rho^t $。]

对时间非齐次链，Dobrushin 系数 $delta(M) = sup_(x, y) norm(M(x, dot) - M(y, dot))_(upright("TV"))$ 次可乘并给出全变差压缩；一致的分块压缩保证每个时刻存在唯一的秩一极限分布 $pi_t$，且 $d(s, t) <= delta(P^(s, t)) <= 2 d(s, t)$。若 $kappa_n$ 以参数 $alpha_n$ 全局小化并保持 $pi_n$ 不变，则当 $sum alpha_n = infinity$ 且漂移与 $alpha_n$ 之比趋于零时，边缘分布与瞬时平衡分布的距离趋于零。有界能量 $0 <= g <= Delta$ 的 Gibbs 测度对逆温度满足 $norm(pi_(beta_1) - pi_(beta_2))_(upright("TV")) <= 2 abs(beta_2 - beta_1) Delta$。

#theorem[命中时间与混合时间][设 $P$ 不可约可逆，$pi$ 为其平稳分布，$"hit"_alpha(P)$ 为平稳测度至少为 $alpha$ 的目标集上最坏的平均命中时间。若最坏全变差距离 $d_P(t) <= alpha/2$，则 $"hit"_alpha(P) <= 2 max(t, 1)/alpha$；对惰化链，存在常数 $C$ 使 $t_("mix")(1/4) <= C thin "hit"_(1/4)(P)$，且不可约性与惰化均不可省。]

有限群 $G$ 上由 $nu$ 驱动的右不变随机游走以均匀分布为平稳分布；它遍历当且仅当 $nu$ 的支集生成 $G$ 且不包含于任何真正规子群的陪集。分离距离次可乘，路径 Poincaré 不等式进一步给出谱隙下界。有限群的传递作用配对称跳率给出连续时间链，其生成元自伴，半群 $P_t = exp(t L)$ 行随机；对两两正交的不变子空间分解，谱方法给出
$ 4 norm(P_t(x, dot) - pi)_("TV")^2 <= sum_i op("dim")(W_i) exp(-2 t lambda_i) $
并由此得到混合时间上界。惰化可逆链的非平凡特征值落在 $[0, 1]$ 内，并在 $ell^2(pi)$ 中满足二进极大不等式。

单点 Glauber 动力学在网格图的正常 $q$-着色上对称，均匀分布平稳；对 $3$-着色，混合时间关于网格规模是多项式的。有限链的平均命中时间由离散边值问题唯一刻画：在目标集上为零、在其外满足 $h = 1 + P h$。不可约链的基本矩阵 $Z = (I - P + Pi)^(-1)$ 与偏差矩阵 $D = Z - Pi$ 给出 Poisson 方程的解，$op("tr")(D)$ 是与起点无关的 Kemeny 常数。

若干具体模型的边缘计算呈现为矩阵乘积与流的守恒。隐马尔可夫模型的片段似然为 $pi^top product_(t < r) M(s_t) bold(1)$，其中 $M(y) = P thin op("Diag")(S(dot, y))$；指数型 Bayes 前向滤波的逐步证据之积等于轨道上的 Boltzmann 期望。Hamilton 滤波给出两状态高斯区制切换模型每步的后验概率，它随新息平方单调递增。有限有向无环图上的生成流网络在非源节点处守恒，故源点总流出等于各汇点奖励之和，前向策略访问汇点的概率与奖励成比例，并满足轨道平衡 $Z thin P_F(tau) = R(tau) thin P_B(tau)$。

== 马尔可夫链的常返性、势理论与混合

设 $S$ 为可测空间，$kappa$ 为 $S$ 上的马尔可夫核，$kappa^n$ 为 $n$ 步转移核。记 $T_x$ 为从 $x$ 出发首次返回 $x$ 的时刻，$m_x$ 为其期望返回时间。返回概率为 $1$ 且 $m_x < infinity$ 的状态称为正返的，返回概率为 $1$ 而 $m_x = infinity$ 的称为零返，其余称为瞬态。

#definition[游程占位测度][
测度 $gamma_x(A) = sum_(n < T_x) bb(P)_x (X_n in A)$ 称为 $x$ 处的游程占位测度；它对非负可测函数 $f$ 的积分等于返回之前 $sum_(n < T_x) f(X_n)$ 的期望。其总质量为 $m_x$；当 $x$ 正返时，$pi_x = m_x^(-1) gamma_x$ 是概率测度。
]

#theorem[常返性的三分与 Kac 公式][
每个状态恰为正返、零返、瞬态之一。对任意 $kappa$-不变测度 $mu$ 有最小支配 $mu(lr(\{x\})) gamma_x <= mu$；若 $x$ 常返，则 $gamma_x$ 本身 $kappa$-不变，且 $gamma_x(lr(\{y\})) > 0$ 当且仅当 $y$ 可由 $x$ 到达。若链不可约且存在不变概率测度 $pi$，则每个状态正返，$m_x = pi(lr(\{x\}))^(-1)$，且 $pi = pi_x$；特别地，不可约链至多有一个不变概率测度，而有限不可约链必有唯一的不变概率测度。
]
#proof[在返回时刻处把两段游程拼接即得 $gamma_x$ 的不变性，最小支配由对 $x$ 的首次进入分解得到；Kac 公式则是把 $pi$ 与 $gamma_x$ 在单点上的取值相比较。]

对非负可测函数 $u$ 记 $(P u)(x) = integral_S u(y) dif(kappa(x))$。满足 $P u = u$ 的函数称为调和的，满足 $P u <= u$ 的称为超调和的。令 $G f = sum_(n=0)^infinity P^n f$ 为 Green 位势，$c(u) = u - P u$ 为 Riesz 荷，$h(u) = inf_n P^n u$ 为调和尾。

#theorem[离散 Riesz 分解][
若 $u$ 非负可测且超调和，则 $u = G c(u) + h(u)$。若 $u$ 处处有限，且 $u = G f + h$ 中 $h$ 调和、$f$ 可测，则必有 $f = c(u)$ 与 $h = h(u)$。
]
#proof[将 $u - P^n u$ 沿 $n$ 求和并取单调极限，而 $P^n u$ 的递减极限 $h(u)$ 调和；唯一性由荷的非负性与调和尾的消失得到。]

命中概率 $p_A(x) = bb(P)_x (T_A < infinity)$ 是 $A$ 的外部 Dirichlet 问题的最小超调和解。沿正有限调和函数 $h$ 作 Doob 变换 $kappa^h(x, dif y) = h(x)^(-1) h(y) kappa(x, dif y)$，则 $u$ 对 $kappa^h$ 调和当且仅当 $h u$ 对 $kappa$ 调和，有限长轨迹的柱概率则被比值 $h(omega_N) / h(x_0)$ 倾斜。在可数空间上，$x_0$ 瞬态当且仅当存在在 $x_0$ 处的禁忌调和函数；不可约常返链上的非负超调和函数必为常数。无限状态空间上不可约双随机核的常返状态全是零返的，因为计数测度不变。

#theorem[Foster–Lyapunov 判据][
设链不可约且单点可测。(i) 若存在有限集 $A$ 与有限值非负函数 $h$，在 $A$ 外满足 $P h <= h$，且水平集 $lr(\{ x | h(x) <= M \})$ 皆有限，则每个状态常返；(ii) 若有界函数 $f$ 在 $A$ 外满足 $P f <= f$ 且在 $A$ 上严格小于 $f$，则链瞬态；(iii) 若 $V$ 非负、$A$ 有限非空，且在 $A$ 外有 $epsilon n(x) + (P^(n(x)) V)(x) <= V(x)$，其中 $epsilon > 0$、$n(x) >= 1$，则 $A$ 的平均返回时间有限，从而每个状态正返，并存在唯一的不变概率测度。
]
#proof[把 $A$ 外的过程与在 $A$ 上吸收的核比较，$h$ 给出超鞅，故以概率 $1$ 返回 $A$；正返情形反复迭代 $V$ 得到命中时刻的几何尾界。]

#theorem[Nummelin 分裂与再生分解][
设 $C$ 为小集，即对 $x in C$ 有 $kappa(x) >= delta nu$，$0 < delta <= 1$。在 $S times bb(B)$ 上进入 $C$ 时以概率 $delta$ 掷出记号并按 $nu$ 转移，否则按残差核转移，由此得到分裂链，其到 $S$ 的投影与原链的轨道律一致。若 $pi$ 不变，则记号为真的原子给出状态无关的再生：各再生时刻之后的块相互独立且同分布，平均再生时间等于 $(delta pi(C))^(-1)$，相应的游程测度等于该倍数乘以提升测度。
]
#proof[每次进入 $C$ 时独立掷币，掷出记号即从 $nu$ 重新开始；强马氏性给出再生块的独立同分布性，Kac 型公式由游程测度的平稳性得到。]

在可数生成的可测空间上，$pi$-不可约核总存在 $m$ 步小集。不可约链的谱半径 $rho = op("limsup")_n (kappa^n(x, lr(\{x\})))^(1/n)$ 与基点无关且属于 $(0, 1]$；非周期时该极限由超乘性 Fekete 引理得到，强非周期时还有比值极限 $kappa^(n+1)(x, lr(\{y\})) / kappa^n(x, lr(\{y\})) -> rho$。Nummelin–Orey 定理据此给出一般状态空间上的全变差收敛。

#theorem[有限链的谱隙与混合时间][
设 $P$ 为有限状态空间上的行随机矩阵，$pi$ 为其平稳分布。若 $P$ 对 $pi$ 可逆，则在零均值子空间上 $P$ 可对角化，$alpha P^t = pi + sum_j lambda_j^t (alpha dot psi_j) phi_j$。记 $lambda_* = max_j abs(lambda_j)$，$tau_"rel" = (1 - lambda_*)^(-1)$，则
$ d_"TV"((P^t)_x, pi) <= frac(1, 2) sqrt(frac(1 - pi(x), pi(x))) lambda_*^t $
且混合时间满足
$ (tau_"rel" - 1) log(frac(1, 2 epsilon)) <= t_"mix"(epsilon) <= tau_"rel" log(frac(1, epsilon pi_"min")) $
对不可逆链，由零均值 $ell^2(pi)$ 算子范数定义的奇异隙 $gamma in [0, 1]$ 及其伪谱隙给出同样的收缩与全变差界。
]
#proof[谱分解给出 $ell^2(pi)$ 中的收缩，再用 Cauchy–Schwarz 不等式转为全变差界；混合时间的上下界分别由点质量的测试函数与 $pi_"min"$ 得到。]

同一谱隙还控制可加泛函的偏差：可逆链有 Bernstein 型不等式与 $L^2$ 方差界，不可逆链借助伪谱隙与残差类子链得到相应界，有限链上另有 McDiarmid 型最大偏差界与乘法 Chernoff 界。有限可逆链的平稳分布可由有根内树权重之和显式写出，O'Cinneide 的相对扰动界表明两个不可约链的平稳分布之比不超过 $M^(2(|S| - 1))$。其余专题包括随机障碍函数给出的有限时域安全概率下界、由命中时间表示的泊松方程解、图上的 Ollivier–Ricci 曲率与 Wasserstein 收缩、随机阿贝尔 Cayley 图的谱隙下界，以及 Rost 的极限形状 $sqrt(x) + sqrt(y) = h$ 所围面积 $h^4 / 6$。

== 马尔可夫链的时间反转、遍历性与混合

设 $S$ 为可数可测空间，其单点集皆可测。给定 $S$ 上的转移核 $kappa$ 与测度 $pi$，可以在原子层面把转移概率反转。

#definition[时间反转核][
设 $kappa$ 为 $S$ 上的转移核，$pi$ 为 $S$ 上的测度。对满足 $0 < pi({x}) < infinity$ 的状态 $x$ 与可测集 $A$，令
$ kappa^{*,pi}(x, A) = pi({x})^{-1} sum_(y in A) pi({y}) kappa(y, {x}) $；
当 $pi({x}) = 0$ 或 $pi({x}) = infinity$ 时，令 $kappa^{*,pi}(x, dot) = delta_x$。
]

#theorem[时间反转的基本性质][
设 $pi$ 为 $sigma$-有限的 $kappa$-不变测度。则对一切 $x, y in S$ 有流量对偶
$ pi({x}) kappa^{*,pi}(x, {y}) = pi({y}) kappa(y, {x}) $；
$kappa^{*,pi}$ 仍是马尔可夫核，$pi$ 对它不变；若 $pi$ 在每个单点上的质量都为正，则反转是对合，即 $(kappa^{*,pi})^{*,pi} = kappa$。
]

#proof[对偶式在单点上由定义直接得到，对可数并求和即得 $pi$ 的不变性；马尔可夫性来自 $sum_y pi({y}) kappa(y, {x}) = pi({x})$，对合则是把流量对偶代入两次。]

称 $kappa$ 关于 $pi$ 可逆，若细致平衡 $pi({x}) kappa(x, {y}) = pi({y}) kappa(y, {x})$ 对一切 $x, y$ 成立。由流量对偶，这等价于在所有正质量状态上 $kappa^{*,pi}(x, dot) = kappa(x, dot)$。对有限时域，初值为 $pi$ 的链观测到 $(w_0, dots, w_N)$ 的概率，等于时间反转链观测到 $(w_N, dots, w_0)$ 的概率；把前缀律沿坐标反转推前，恰好得到时间反转链的前缀律。当 $pi$ 有限时，$kappa$ 可逆当且仅当这两条路径律相同。

一致可达性给出几乎必然的击中准则。设 $(K_n)_(n in bb(N))$ 为一族不必齐次的马尔可夫核。

#proposition[一致击中与转移的正性][
设 $A_2$ 为可测的 $K$-不变集，初始测度 $mu_0$ 满足 $mu_0(A_2^c) = 0$。若存在 $t^* > 0$ 与 $epsilon > 0$，使得从任意以 $A_2$ 中的状态结尾的有限历史出发，在 $t^*$ 步内击中 $A_1$ 的概率至少为 $epsilon$，则几乎每条轨道在某个时刻进入 $A_1$。
]

#proof[把多步转移质量写成沿有限路径的乘积下界，再用 $A_2$ 的不变性与初值的集中性归纳。]

特别地，若从 $A_2$ 中每个状态出发都有一条长度不超过 $t^*$、每步转移质量至少为 $delta > 0$ 的路径通向 $A_1$，则上述条件成立。在可数状态空间上，几乎每条轨道只走转移质量严格为正的一步；这些结论对任何与该轨道律同分布的随机过程同样成立。

最简单的例子是两状态链：从状态 $0$ 跳到 $1$ 的概率为 $alpha$，反向为 $beta$。当 $alpha + beta > 0$ 时，其平稳分布在状态 $1$ 上的质量为 $alpha/(alpha+beta)$，并满足细致平衡。$m$ 步转移概率有显式表达
$ P^m(1, 0) = frac(beta, alpha+beta) (1 - (1-alpha-beta)^m) $，$ P^m(0,1) = frac(alpha, alpha+beta)(1-(1-alpha-beta)^m) $，而两者进入状态 $1$ 的概率之差为 $(1-alpha-beta)^m$。

#theorem[有限单链的遍历定理][
设 $S$ 有限，$kappa$ 为 $S$ 上的马尔可夫核。称 $kappa$ 为单链，若它恰有一个闭的互通类。以下三条等价：$kappa$ 是单链；存在一个从每个状态都可到达的状态；存在唯一的 $kappa$-不变概率测度 $pi$。
]

#proof[有限空间上的互通关系把状态分成有限个互通类，每个类要么闭，要么可被别的类到达；闭类上的不变概率测度由类内不可约链的唯一性给出。]

此时对任意初始分布 $nu$，单点概率的 Cesàro 平均趋于 $pi$；若唯一的闭类非周期，则全变差距离 $d_"TV"(nu kappa^n, pi) -> 0$。对行随机矩阵有同样的刻画，并给出逐项的 Cesàro 收敛，极限矩阵的每一行都等于 $pi$；整体非周期时收敛逐项成立。

#theorem[混合距离的二进衰减][
设 $A$ 为行随机矩阵，$mu$ 为其平稳分布，记 $d(t) = max_x d_"TV"(A^t(x, dot), mu)$。则 $d$ 关于 $t$ 单调不增且次可乘。若存在 $t$ 使 $d(t) <= 1/4$，记 $t_"mix"$ 为首次使 $d$ 不超过 $1/4$ 的时刻，则对每个 $l in bb(N)$ 有
$ d(l t_"mix") <= 2^{-l} $。
]

#proof[次可乘性来自把 $A^(s+t)$ 分解为两步并对中间状态取上确界；块长取 $t_"mix"$ 时距离至多减半，迭代即得。]

取块长为 $K$ 的子采样轨道律 $mu_"sub"$，并与独立同分布的 $mu_"iid"$ 比较，则对任意可测事件 $E$ 有 $mu_"sub"(E) <= mu_"iid"(E) + (n-1) d(K)$，这由 Dobrushin 最大耦合给出。不可约且整体非周期的有限单链必在有限时间内达到 $d <= 1/4$，于是取块长为 $l t_"mix"$ 即可；周期链则是反例，交换矩阵的混合距离恒为 $1/2$。

对有限状态空间上的非负权 $pi$，定义加权范数 $norm(f)_(L^p(pi)) = (sum_x pi(x) abs(f(x))^p)^(1/p)$，$p = infinity$ 时取 $pi$-本质上的上确界。若 $P$ 行随机且以 $pi$ 为平稳分布，则对一切 $1 <= p <= infinity$ 有 $norm(P f)_(L^p(pi)) <= norm(f)_(L^p(pi))$，相应的算子范数等于 $1$。加权伴随把密度 $mu/pi$ 推成 $(mu P)/pi$，故中心化密度在 $L^p(pi)$ 中收缩。

Wilson 的单调大耦合给出一个多项式混合界。考虑 $1/2$-惰性的相邻换位洗牌，对排列 $sigma$ 定义阈值高度 $H_k(sigma, m)$ 为满足 $a < m$ 且 $sigma(a) <= k$ 的 $a$ 的个数，并赋权 $w(m) = m(n-m)$，势函数为各对 $(k, m)$ 上高度差按 $w(m)$ 的加权和。该耦合保持由高度给出的偏序，且一步期望满足
$ bb(E) Psi <= (1 - frac(4, n^2 (n-1))) Psi $。
从 $(sigma, 1)$ 出发 $t$ 步后，期望势不超过 $(1 - frac(4, n^2 (n-1)))^t n^5$。取 $t_0 = ceil(3 n^3 log n)$，任意两行之间的全变差距离至多为 $1/4$，故混合时间满足 $t_"mix"(1/4) <= 4 n^3 log n$。

#theorem[加权 Poisson 方程与中心极限定理][
设 $kappa$ 为状态空间 $E$ 上的马尔可夫核，$pi$ 为 $kappa$-不变概率测度，权函数 $W$ 满足 $W in L^2(pi)$，且链关于权 $1+W$ 全变差几何遍历。若 $abs(f(x)) <= M(1+W(x))$，则中心化 Neumann 级数
$ g = sum_(n >= 0) kappa^n (f - integral f dif pi) $
在 $L^2(pi)$ 中收敛，并满足离散 Poisson 方程 $g - kappa g = f - integral f dif pi$。
]

#proof[几何遍历给出 $norm(kappa^n (f - integral f dif pi))_(L^2(pi))$ 的可和衰减，于是级数在 $L^2(pi)$ 中收敛；逐项作用 $kappa$ 并作望远镜求和即得方程。]

此时 $abs(g(x)) <= C(1+W(x))$ 且 $integral g dif pi = 0$。增量 $g(X_(j+1)) - kappa g(X_j)$ 构成平方可积的鞅差阵列并满足 Lindeberg 条件，渐近方差为 $sigma^2 = bb(E)_pi [(g(X_1) - kappa g(X_0))^2]$。于是对任意初值，
$ frac(1, sqrt(n)) sum_(k=1)^n (f(X_k) - integral f dif pi) arrow.r.squiggly cal(N)(0, sigma^2) $。

== 马尔可夫链的遍历性、击中时间与罐过程

设 $S$ 为可数状态空间，其 sigma 代数使每个单点可测。实矩阵 $P = (P(u,v))_(u,v in S)$ 称为行随机的，若其元素非负、每行可和且行和为 $1$。行随机矩阵按行给出转移核 $kappa(u) = sum_v P(u,v) delta_v$，核则由单点质量 $P(u,v) = kappa(u) \{y\}$ 还原矩阵。在有限状态空间上，行随机矩阵、转移概率族与马尔可夫核之间存在典范双射；矩阵的 $n$ 次幂对应核的 $n$ 步迭代并满足 Chapman–Kolmogorov 方程，向量右乘矩阵对应测度沿核的推前。

#definition[吸收态与吸收链][ 设 $kappa$ 为 $S$ 上的转移核。若 $kappa(x) = delta_x$，称 $x$ 为吸收态；若对每个状态 $x$ 都存在吸收态 $y$，使 $x$ 可在有限步内以正概率到达 $y$，则称 $kappa$ 为吸收链；矩阵版本把后一条件写成 $(P^n)(x,y) > 0$。 ]

有限吸收核从任意初值出发都几乎必然在有限时间进入吸收态集合，平均吸收时间有限，吸收时间平方可积。设状态空间分裂为暂留部分与吸收部分，$Q$、$R$ 分别为暂留—暂留块与暂留—吸收块。

#theorem[吸收链的基本矩阵][ 设每个暂留状态都能到达吸收部分。则存在 $m > 0$ 与 $rho < 1$，使 $Q^m$ 的每行之和不超过 $rho$。于是 $1 - Q$ 可逆，基本矩阵 $N = (1 - Q)^(-1) = sum_(t >= 0) Q^t$ 逐元素成立，块矩阵的 $t$ 次幂收敛于把 $Q$ 换成零块、把 $R$ 换成 $N R$ 的块矩阵，且 $N R$ 的每行之和为 $1$。若 $tau$ 为首次吸收时间，则对暂留状态 $i$ 有
$ E_i[tau] = (N bold(1))_i, quad E_i[tau^2] = ((2 N - 1) N bold(1))_i. $
]

若转移矩阵不固定而取自一个集合 $cal(T)$，则可定义下转移算子 $underline(T) f (x) = inf_(T in cal(T)) sum_y T(x,y) f(y)$。当 $cal(T)$ 非空、紧且各行分别指定时，该算子在一致范数下非扩张，且下确界可由单个矩阵同时达到。若每个 $T in cal(T)$ 的目标集 $A$ 都可达，则平均击中时间由预解式 $(1 - T_(A^c))^(-1) bold(1)_(A^c)$ 给出，它同时是相应 Dirichlet–Poisson 方程的最小非负解，并随 $T$ 连续变化。

#theorem[Green 函数与 Martin 核][ 设 $P$ 为可数状态空间上的行随机矩阵，$G(u,v) = sum_(n >= 0) P^n(u,v)$ 为 Green 函数，$F(u,v)$ 为从 $u$ 出发击中 $v$ 的概率。若 $P$ 暂留，则
$ G(u,v) = F(u,v) G(v,v), quad G(u,v) = delta_(u,v) + sum_w P(u,w) G(w,v), quad F(u,w) F(w,v) <= F(u,v). $
固定根 $o$，Martin 核 $K(u,v) = frac(G(u,v), G(o,v))$ 关于 $v$ 一致有界，其上界为 $F(o,u)^(-1)$。若存在层级函数 $ell$，使每条正概率转移都严格提高层级，则 $P$ 暂留，每个状态至多被访问一次，$G(u,v) = F(u,v)$，且 $G(u,v)$ 化为 $n <= ell(v) - ell(u)$ 上的有限和。
]

#theorem[收缩加性噪声链的几何遍历性][ 设 $E$ 为完备可分度量空间，$Delta : E -> E$ 可测且为 $alpha$-Lipschitz 映射，$alpha < 1$，$nu$ 为噪声 $Z$ 的分布。则核 $kappa(x) = (Delta(x) + Z)_* nu$ 在 $p$ 阶 Wasserstein 距离下逐点 $alpha$-Lipschitz，$1 <= p < infinity$。若 $nu$ 具有有限 $p$ 阶矩，则 $kappa$ 有唯一平稳分布 $mu in cal(P)_p(E)$，且对任何具有有限 $p$ 阶矩的初值 $nu_0$，$nu_0 kappa^t$ 以速率 $alpha^t$ 几何收敛于 $mu$。对任意初值概率测度（无需矩条件），$nu_0 kappa^t$ 弱收敛于 $mu$；任何不变概率测度都等于 $mu$。
]

在可分实 Hilbert 空间上取 $p = 2$。平稳分布满足二阶矩平衡 $ integral norm(x)^2 dif mu = integral norm(Delta x)^2 dif mu + integral norm(z)^2 dif nu $；若噪声均值为零，则有下界 $ integral norm(z)^2 dif nu <= integral norm(x)^2 dif mu $；若还有 $Delta(0) = 0$，则上界为 $ integral norm(x)^2 dif mu <= (1 - alpha^2)^(-1) integral norm(z)^2 dif nu $。更一般地，若 $beta norm(x) <= norm(Delta x)$，下界改进为 $(1 - beta^2)^(-1) integral norm(z)^2 dif nu$。在 $2$ 阶 Wasserstein 收敛下，满足二次 Lipschitz 增长条件的可测泛函的期望随之收敛。

#theorem[亚稳态与击中时间 cut-off][ 设 $(kappa_N)$ 为一列齐次马尔可夫核，初态为 $x_0(N)$，目标集为 $T_N$，尺度为 $m_N$。若首次进入 $T_N$ 的时间除以 $m_N$ 后依分布收敛于标准指数分布，则称该列是亚稳的；若存在 $0 < c_1 < c_2$，使进入时间落在 $c_1 m_N$ 之前与 $c_2 m_N$ 之后的概率分别趋于 $0$ 与 $1$，则称其具有击中时间 cut-off。在概率空间上的真滤子下，这两种性质不能同时成立，也并非二者必居其一。
]

无需可逆性或平稳性：若在整数时域 $M$ 上有统一的返回或击中尾界，则进入时间的生存概率满足次乘性近似无记忆性 $G(s + M + u) <= G(s)(G(u) + r)$，由此推出亚稳性；若内部状态上的平均进入时间与尺度之比趋于零，这一条件即可验证。存在平均击中时间随 $N$ 增长的两状态亚稳链，也存在具有 cut-off 而平均击中时间发散的确定性链。

#theorem[平衡多色罐的强律与中心极限定理][ 设 $A$ 为有限颜色集上的平衡替换矩阵，行和为常数 $theta > 0$；$X_n$ 为第 $n$ 次抽取后的权重向量，$v_1$ 满足 $A^T v_1 = theta v_1$ 与 $sum_i v_1(i) = 1$。设 $A$ 在零和超平面 $H = lr(\{ u : sum_i u(i) = 0 \})$ 上诱导的算子的每个特征值 $z$ 满足 $op("Re") z < theta$。则几乎必然
$ n^(-1) X_n -> theta v_1, quad frac(X_n, sum_i X_n (i)) -> v_1. $
若进一步 $op("Re") z < theta / 2$（小指标情形），则
$ n^(-1/2) (X_n - n theta v_1) arrow.r.squiggly cal(N)(0, Sigma_infinity), $
其中渐近协方差 $Sigma_infinity$ 的行和与列和均为零、对称半正定，并且是方程
$ theta Sigma_infinity = A^T Sigma_infinity + Sigma_infinity A + theta M $
的唯一解，这里 $M = A^T (op("diag")(v_1) - v_1 v_1^T) A$ 是一步渐近条件协方差。
]

罐的总权重是确定性的：$sum_i X_n(i) = T_0 + n theta$。中心化状态 $U_n = X_n - (T_0 + n theta) v_1$ 满足随机逼近递推 $U_(n+1) = U_n + (T_0 + n theta)^(-1) A^T U_n + eta_n$，其中 $eta_n$ 是鞅差，其条件协方差为 $A^T (op("diag")(p_n) - p_n p_n^T) A$，$p_n$ 为当前抽取比例。离散转移乘积满足上循环恒等式，并在小指标条件下以低于平方根的多项式速度增长；连续时间的 Hurwitz Lyapunov 算子 $P_B = integral_0^infinity (e^(t B))^T e^(t B) dif t$ 在 $B$ 的特征值实部均为负时强制有界，并解相应的 Lyapunov 方程。谱隙条件不可去掉：对角 Pólya–Eggenberger 罐不满足 $op("Re") z < theta$，不同初值保持不同的渐近期望。

== 小步长马尔可夫链与谱隙 Bernstein 不等式

设 $E$ 为可分实希尔伯特空间，$I subset E$ 为非空闭凸集，$Pi_I$ 为到 $I$ 的最近点投影。对步长 $theta > 0$ 与 $E$ 上的转移核 $kappa$，记 $H_theta (x, y) = theta^(-1) (y - x)$，并对 $u in E$ 记 $P_u$ 为秩一算子 $z |-> chevron.l u, z chevron.r u$。

#definition[重标度矩][
称 $w (x, theta) = integral H_theta (x, y) dif kappa_x$ 为重标度漂移，$S (x, theta) = integral P_(H_theta (x, y)) dif kappa_x$ 为重标度二阶矩算子，$s (x, theta) = S (x, theta) - P_(w (x, theta))$ 为重标度协方差算子，$r (x, theta) = integral norm(H_theta (x, y))^3 dif kappa_x$ 为重标度三阶绝对矩。对从 $x$ 出发的齐次链 $(X_n)$，记 $mu_n (x) = bb(E)_x [X_n]$，$omega_n (x) = bb(E)_x [norm(X_n - mu_n (x))^2]$。
]

三阶矩控制其余各阶：若 $r (x, theta) <= R$，则 $norm(w (x, theta)) <= R^(1/3)$，二阶矩积分不超过 $R^(2/3)$，从而 $norm(s (x, theta)) <= 2 R^(2/3)$。方差还具有变分性质：对任意常向量 $c in E$ 有 $omega_n (x) <= bb(E)_x [norm(X_n - c)^2]$，并且常向量与重标度中心化增量的平方矩可作勾股型分解。

若向量场 $w$ 在 $I$ 上 Lipschitz，则场 $x |-> w (Pi_I (x))$ 在整个 $E$ 上以同一常数 Lipschitz，因而生成全局流 $phi (t, x)$。它满足半群律，在 $I$ 内满足 $partial_t phi (t, x) = w (phi (t, x))$，并有积分差公式 $phi (b, x) - phi (a, x) = integral_a^b w (Pi_I (phi (tau, x))) dif tau$；停留在 $I$ 内的积分曲线由它唯一确定。若对 $y in I$ 与小 $h > 0$ 有 $"dist" (y + h w (y), I) <= C_0 h^2$，则把区间 $[0, t]$ 等分为 $N$ 步并逐段比较欧拉步，可得 $I$ 在该流下正不变。

#theorem[一致可达与无穷多次访问][
设马尔可夫核 $kappa$ 保持可测集 $S_"sub"$，且存在 $n_0$ 与 $eta > 0$，使从 $S_"sub"$ 中任一点出发、$n_0$ 步内到达可测集 $U$ 的概率至少为 $eta$。则从 $x_0 in S_"sub"$ 出发的链几乎必然无穷多次访问 $U$。
]

#proof[
把时间轴分成长度为 $n_0$ 的块。由保持性，链几乎必然始终留在 $S_"sub"$ 中；于是在每个块的起点，条件概率至少为 $eta$ 的事件“该块内击中 $U$”构成一列下方有界的独立试验，结论由 Borel–Cantelli 型论证得到。
]

#theorem[小步长链的均值、方差与协方差逼近][
设转移核族 $kappa_theta$（$theta in J$）保持可测集 $I_theta subset I$，其重标度漂移一致逼近 $I$ 上的向量场 $w$，三阶矩在 $I_theta$ 上一致有界，且 $w$ 在 $I$ 上 Lipschitz。则存在常数 $C$，使对 $x in I_theta$ 一致地有 $omega_n (x) <= C theta$ 与 $norm(mu_n (x) - phi (n theta, x)) <= C theta$；当 $theta -> 0$ 且 $n theta -> T$ 时，$X_n$ 依概率一致收敛到 $phi (T, x)$。若重标度协方差算子还有 Lipschitz 的极限场 $s$，则 $s (x, theta)$ 在 $I$ 上局部一致地逼近 $s$。
]

#proof[
先由三阶矩界与勾股分解得到方差的 $O(theta)$ 估计，再用投影流的积分差公式把 $mu_n (x)$ 与格点上的欧拉逼近逐段比较。流的正不变性由离散链的不变集取极限得到，协方差算子的逼近则直接由局部一致收敛推出。
]

现转向一般可测空间 $(X, cal(B)_X)$ 上的离散时间链。设 $P$ 为转移核，$pi$ 为其不变概率测度。对实希尔伯特空间 $H$，核 $P$ 给出 $L^2 (pi; H)$ 上的马尔可夫算子 $P f (x) = integral f (y) dif P_x$；它是非扩张的，并与核的复合及迭代相容。记 $L_0^2 (pi; H) = lr(\{ f in L^2 (pi; H) | integral f dif pi = 0 \})$，并令 $rho$ 为 $P$ 在标量空间 $L_0^2 (pi)$ 上的算子范数。

#theorem[谱隙的向量值转移][
对任意非平凡的完备实希尔伯特空间 $H$，$P$ 在 $L_0^2 (pi; H)$ 上的算子范数恰等于 $rho$；一般地前者不超过后者。当 $rho < 1$ 时，$P$ 在 $L^2 (pi)$ 上的不动点恰为几乎处处常值函数，松弛时间为 $(1 - rho)^(-1)$。此外，$P$ 关于 $pi$ 时间可逆当且仅当它在 $L^2 (pi)$ 上自伴。
]

#proof[
取 $H$ 中一个单位向量，把标量函数嵌入 $L_0^2 (pi; H)$ 给出下界；反方向利用不变性把向量值函数沿 $H$ 的正交方向分解，逐坐标应用标量压缩性。不动点与可逆性的刻画由不变测度下的正交分解得到。
]

对加性泛函 $S_T = sum_(t=0)^(T-1) f_t (X_t)$，设每个 $f_t$ 在 $pi$ 下中心化且 $abs(f_t) <= c$，并记其方差代理为 $sigma_T^2$。令 $alpha_1 (eta) = (1 + eta) / (1 - eta)$，$alpha_2 (eta) = cases(1/3 & "若" eta = 0, 5/(1 - eta) & "否则")$。

#theorem[Jiang–Sun–Fan 型 Bernstein 不等式][
设 $rho < 1$。则对满足 $alpha_2 (rho) c s < 1$ 的 $s >= 0$ 有
$ bb(E)_pi [exp(s S_T)] <= exp(T alpha_1 (rho) sigma_T^2 s^2 / (2 (1 - alpha_2 (rho) c s))) $，
从而对 $delta in (0, 1)$，$S_T$ 超过 $sqrt(2 T alpha_1 (rho) sigma_T^2 log(1/delta)) + 2 alpha_2 (rho) c log(1/delta)$ 的概率不超过 $delta$。若初值分布 $nu$ 绝对连续于 $pi$，且对某个 $1 < p <= infinity$ 有 $norm(d nu / d pi)_(L^p (pi)) < infinity$，则同一结论带因子 $norm(d nu / d pi)_(L^p (pi))$ 与共轭指数成立；经 $t_0$ 步预热后，该因子换成预热后分布的相应范数，且不超过原值。
]

#proof[
把时间区间分成若干块，利用 $P$ 在 $L_0^2 (pi)$ 上以 $rho$ 压缩，把指数矩分解为块内条件期望之积；块内用有界性与中心化作二阶展开，块间累积由 $alpha_1$ 与 $alpha_2$ 控制。非平稳情形先以 Radon–Nikodym 导数的 $L^p$ 范数控制初值分布与 $pi$ 的偏差，再重复同一论证。
]

#example[非可逆与临界情形][
惰性的有向三圈链以均匀分布为平稳分布，从单点出发时它严格非时间可逆，但仍有 $rho < 1$。两点空间上的恒等核以均匀分布为平稳分布，此时 $rho = 1$，且对取值 $1$ 与 $-1$ 的中心化观测量，上述形式的指数矩界不再成立，说明 $rho < 1$ 的假设不可去除。
]

== 马尔可夫过程：跳过程、生成元与遍历性

设 $E$ 为拓扑空间，$C_b(E)$ 为 $E$ 上有界连续实函数全体。

#definition[分离族、收敛判定族与强分离族][
设 $cal(F) subset C_b(E)$。称 $cal(F)$ 分离概率测度，若 $integral_E f dif mu_1 = integral_E f dif mu_2$ 对所有 $f in cal(F)$ 成立即推出 $mu_1 = mu_2$；称其收敛判定，若这些积分的逐点收敛蕴含概率测度序列的弱收敛。当 $E$ 为伪度量空间时，称 $cal(F)$ 强分离点，若对任意 $x$ 与 $epsilon > 0$，存在有限集 $S_0 subset cal(F)$ 与 $delta > 0$，使以 $x$ 为心、$epsilon$ 为半径的开球外的每点 $y$ 满足 $abs(f(y) - f(x)) >= delta$。
]

#theorem[测度的分离与收敛判定][
设 $E$ 为波兰空间。若 $cal(F)$ 分离点且对逐点乘法封闭，则它分离概率测度；特别地，任何分离点的含单位元实子代数都分离概率测度。若 $E$ 为可分伪度量 Borel 空间，$cal(F)$ 强分离点且对逐点乘法封闭，则它收敛判定，且 Borel 代数由 $cal(F)$ 中函数的原像生成。
]

#proof[开集可由这些函数的原像生成，于是由单调类定理，$cal(F)$ 生成的代数足以决定概率测度；乘法封闭性给出逼近有界可测函数的函数列。]

$bb(R)$ 上的族 $lr(\{ op("arctan")^(n+1) | n in bb(N) \})$ 是可数的强分离族，而存在对乘法封闭、分离全部 Borel 概率测度却不收敛判定的族。

设 $S$ 为可数状态空间。

#definition[有界跳核与纯跳生成元][
设 $q : S times S -> bb(R)$ 满足 $q(x,y) >= 0$（$x != y$），$q(x,x) = 0$，且每行可和。若存在 $Lambda >= 0$ 使 $sum_y q(x,y) <= Lambda$ 对所有 $x$ 成立，则称 $q$ 为有界跳核，其生成元为 $ (L f)(x) = sum_y q(x,y) (f(y) - f(x)) $。概率质量函数 $pi$ 称为 $q$ 的平稳分布，若对每个 $y$ 成立全局平衡 $sum_(x != y) pi(x) q(x,y) = pi(y) sum_(x != y) q(y,x)$。
]

#theorem[漂移恒等式与 Foster–Lyapunov 定理][
设 $q$ 为有界跳核，$pi$ 为其平稳分布。若 $f$ 关于 $pi$ 可积，则 $L f$ 也关于 $pi$ 可积，且 $ sum_x pi(x) (L f)(x) = 0 $。设 $S$ 非空，出跳集合与入跳集合均局部有限。若存在有下界的函数 $U$，使 $L U$ 在某个有限集之外有一致负上界，则 $q$ 有平稳分布；若 $q$ 不可约，则平稳分布唯一且处处正。
]

#proof[负漂移保证过程返回某个有限集，返回时间估计给出不变概率测度；不可约性把不变测度的空间限制为一维；漂移恒等式由全局平衡与绝对可和性得到。]

若非负函数 $V$ 在 $lr(\{ V < b \})$ 之外有一致负漂移，且活跃转移满足 $abs(V(y) - V(x)) <= d$，则 $pi$ 具有指数矩。$bb(N)$ 上的生后复位核有平稳分布 $pi(n) = 2/((n+2)(n+3))$，但 $sum_n pi(n) n = infinity$ 且对每个 $theta > 0$ 有 $sum_n pi(n) e^(theta n) = infinity$，可见双侧跳跃界不可减弱为单侧。

一般的连续时间跳过程可由竞争指数钟实现。取标记空间 $iota$，样本空间为 $Omega = bb(N) -> iota -> bb(R)$，赋予各坐标独立、参数为 $1$ 的指数分布的乘积律。过程由速率 $r(s,i) >= 0$ 与跳后状态 $sigma(i,s)$ 给出：在状态 $s$，标记 $i$ 的钟读数为 $max(w_i, 0)/r(s,i)$，停留时间取其最小值，获胜标记取达到最小值者。由此得到嵌入状态序列、累计跳时刻、爆炸时间与右连续左极限的轨道。

#theorem[跳过程的马尔可夫性与非爆炸性][
在乘积钟测度下，嵌入状态序列服从由 $sigma$ 诱导的离散时间马尔可夫链。若存在 $K >= 1$ 与 $Lambda > 0$，使每个 $K$ 步的块中至少有一个步骤的获胜速率不低于 $Lambda$，则过程几乎必然不爆炸。对任意 $t_0 >= 0$，$t_0$ 之后的剩余竞争钟与 $t_0$ 之前的轨道独立，并驱动原过程在 $t_0$ 之后的轨道；于是转移核满足 Chapman–Kolmogorov 方程、构成连续时间马尔可夫半群，且转移概率关于时间右连续。
]

#proof[指数分布的无记忆性给出剩余钟与过去的独立性；块内有界速率使跳时刻趋于无穷；半群性质由钟序列的移位不变性得到。]

记 $r(u) = sum_i r(u,i)$。非爆炸跳过程的预解式 $R_lambda(u,y) = integral_0^infinity e^(-lambda t) P_t(u, \{ y \}) dif t$ 满足 $0 <= R_lambda(u,y) <= 1/lambda$ 与首步恒等式 $(lambda + r(u)) R_lambda(u,y) = bb(1)_(u = y) + sum_i r(u,i) R_lambda(sigma(i,u), y)$。可数状态 $Q$-矩阵的杀死、停止与时间反转变换，以及紧空间上 Feller 半群的有限维分布收敛判据，均属同一框架。

#theorem[连续时间混合时间与指数遍历][
设 $Q$ 为有限状态马尔可夫生成元，$pi$ 为平稳分布，令 $d(t) = sup_nu norm(nu e^(t Q) - pi)_"TV"$，上确界取遍概率分布 $nu$。则 $d$ 单调不增且连续，并等于对点质量初值取的最大值。混合时间 $t_"mix"(epsilon)$ 是使 $d(t) <= epsilon$ 成立的最小 $t >= 0$，且 $t_"mix"(epsilon) <= t <=> d(t) <= epsilon$。若 $Lambda$ 界住所有离去速率，则 $e^(-Lambda t) I <= e^(t Q)$ 逐元素成立，且 $norm(nu e^(t Q) - nu)_"TV" <= 1 - e^(-Lambda t)$；若一致化链 $P_Lambda$ 原始，则 $d(t) -> 0$，且对每个 $epsilon > 0$ 混合时间有限。
]

#proof[用 Poisson 一致化把 $e^(t Q)$ 写成 $P_Lambda$ 的幂的 Poisson 加权和，次随机分解给出全变差余项估计；原始链的离散混合时间有限，再由 Poisson 尾项的衰减得到结论。]

两状态翻转生成元在 $Lambda = 2$ 下的一致化链为常值矩阵 $1/2$，此时 $d(t) = e^(-2 t)/2$，$t_"mix"(epsilon) = -log(2 epsilon)/2$（$0 < epsilon <= 1/2$）。全局 Doeblin 小化给出全变差指数遍历，Krylov–Bogoliubov 定理由时间平均测度的胎紧性给出不变概率测度。有限状态不可约生成元的平稳分布由矩阵树公式给出，有向圈通量的样本轨道频率几乎必然收敛到代数圈通量；偏差矩阵是 $-Q$ 的群逆，给出 Poisson 方程与累积报酬的渐近偏差。离散时间差分生成元的平方场算子满足 $2 Gamma_kappa(f,g)(x) = integral (f(y) - f(x))(g(y) - g(x)) kappa(x, dif y)$，Diaconis–Fill 对偶给出 $Q(tau > t) = s(alpha P^t, pi)$。

== 马尔可夫过程：从生成元到路径空间

设 $S$ 为有限状态空间。元素非负且每行之和为 $1$ 的方阵称为行随机矩阵；满足 $P_0 = I$ 与 $P_(s+t) = P_s P_t$ 的行随机矩阵族称为矩阵转移半群。实方阵 $Q$ 称为马尔可夫生成元，若其非对角元非负且每行之和为零，并记 $q_i = sum_(j != i) Q_(i j)$ 为状态 $i$ 的离去率。给定 $Lambda > 0$，一致化链定义为 $P_Lambda = I + Lambda^(-1) Q$；当 $Lambda$ 控制全部离去率时它是行随机矩阵，而零行和条件与细致平衡在 $Q$ 与 $P_Lambda$ 之间等价。

#theorem[泊松一致化][设 $Q$ 为马尔可夫生成元，且 $Lambda >= op("max")_i q_i$。则对一切 $t >= 0$，
$ op("exp")(t Q) = sum_(n=0)^infinity op("exp")(-Lambda t) frac((Lambda t)^n, n!) P_Lambda^n , $
并且 $(op("exp")(t Q))_(t >= 0)$ 是行随机半群，在 $L^infinity$ 算子范数与全变差意义下均为收缩。]
#proof[把生成元写成 $Lambda(P_Lambda - I)$，将矩阵指数按幂级数展开并按 $P_Lambda$ 的幂次整理，即得泊松加权和；行随机性、收缩性与半群律 $op("exp")((s+t) Q) = op("exp")(s Q) op("exp")(t Q)$ 由同一展开逐项得到。]

设 $phi : S -> hat(S)$ 为满射。若同一纤维中的任意两个状态 $s_1, s_2$ 对每个 $y in hat(S)$ 都满足 $sum_(phi(t) = y) M_(s_1 t) = sum_(phi(t) = y) M_(s_2 t)$，则称 $M$ 关于 $phi$ 强可聚集。记 $Phi_phi$ 为 $phi$ 的确定性投影矩阵，$hat(M)$ 为相应的商矩阵。

#proposition[聚集与交织][$M$ 关于 $phi$ 强可聚集，当且仅当存在 $hat(M)$ 使 $M Phi_phi = Phi_phi hat(M)$；此时 $M^n Phi_phi = Phi_phi hat(M)^n$，对生成元有 $op("exp")(t Q) Phi_phi = Phi_phi op("exp")(t hat(Q))$。聚集保持行随机性与生成元性质，并与一致化及平稳分布的推前相容。]
#proof[纤维上的行和相等使 $Phi_phi$ 的列空间在 $M$ 下不变，选取右逆即得商矩阵；迭代与矩阵指数的连续性给出其余等式，行随机性与零行和条件按商矩阵的定义逐纤维求和得到。]

对可数状态空间上的 $Q$-矩阵，以右局部常值、在墓状态吸收的样本路径为轨道，记 $P_t^infinity(x, y)$ 为从 $x$ 出发在时刻 $t$ 位于 $y$ 的概率，$P_t(x, y)$ 为其取实值后的形式，$q_x$ 为总离去率。

#theorem[最小转移概率与后向方程][$P_t^infinity$ 是逐步向后 Volterra 迭代的上确界，并满足向后 Volterra 积分方程。它满足 Chapman–Kolmogorov 恒等式 $P_(s+t)(x, y) = sum_z P_s(x, z) P_t(z, y)$ 与 Lipschitz 界 $abs(P_s(x, y) - P_t(x, y)) <= q_x abs(s - t)$。对 $t > 0$，函数 $t |-> P_t(x, y)$ 可微并满足后向方程 $frac(d, dif t) P_t(x, y) = sum_z Q_(x z) P_t(z, y)$。]
#proof[对跳数作归纳，由跳时与保持时间的独立性得到迭代的 Volterra 表示；Chapman–Kolmogorov 恒等式由向后与向前两种迭代的交换性给出，再由全变差收缩导出 Lipschitz 界，最后对积分方程求导。]

若 $Lambda : hat(S) times S$ 是 $phi$ 的马尔可夫截面，即行随机且 $Lambda Phi_phi = I$，则交织条件 $Lambda P_t = Lambda P_t Phi_phi Lambda$ 使融合族 $Lambda P_t Phi_phi$ 仍为转移半群，并把 upstairs 柱矩阵夹成 downstairs 柱矩阵，从而给出投影过程的有限维分布恒等式。算子 $L_X$ 与 $L_Y$ 关于矩阵 $D$ 对偶，是指 $L_X D = D L_Y^upright(T)$；该条件等价于逐步期望对偶式，并对矩阵幂、与 $L_X$ 交换的算子以及 Hadamard 乘积封闭。在有限状态空间上，全变差距离、相对熵、卡方偏差、分离偏差与 $l^infinity$ 相对偏差之间存在系统比较，例如 $2 d_"TV"^2 <= D_"KL" <= d_(2, pi)^2$；有限时域马尔可夫轨道测度的相对熵满足逐步可加的链式法则。

#definition[泊松驱动的分段确定性过程][设 $E$ 为可测空间，$Phi : bb(R) -> E -> E$ 为确定性流，$psi : E -> M -> E$ 为跳后更新映射。取独立同分布的指数等待时间与独立标记，递归定义跳后状态 $Y_(k+1) = psi(Phi(tau_k, Y_k), m_k)$，并令 $X_t = Phi(t - T_(N_t), Y_(N_t))$，其中 $T_k$ 为累积跳时，$N_t$ 为 $[0, t]$ 内的跳数。]

#theorem[Dynkin 公式][设等待时间率为 $mu > 0$，$S$ 为正向不变集，$f$ 及其沿流的方向导数 $D f$ 在 $S$ 上有界可测。则
$ bb(E)[f(X_t)] = bb(E)[f(X_0)] + integral_0^t bb(E)[D f(X_s) + mu integral_M (f(psi(X_s, m)) - f(X_s)) dif nu(m)] dif s . $
因而 $t |-> bb(E)[f(X_t)]$ 在 $[0, infinity)$ 上可微并满足相应的微分方程；纯跳情形不需要状态空间上的拓扑与连续性假设。]
#proof[在第 $k$ 个跳时上对指数等待时间作补偿，得到补偿子恒等式，再对独立标记积分并按跳数求和；微分方程由积分公式与被积函数的连续性给出。]

在连续轨道空间 $C(bb(R)_(>= 0), S)$ 上，路径律族 $x |-> P_x$ 称为 Feller 的，若它是马尔可夫的，且对每个有界连续泛函 $F$，$x |-> integral F dif P_x$ 连续。Feller 路径律族在闭集的首中时处满足强马尔可夫积分分解，标准 Wiener 测度在独立前缀与增量的黏合下不变。时变有限状态过程的有限维柱测度族是相容的，由射影极限得到路径空间概率测度，其一维边缘由矩阵演化给出。

#theorem[对称半群、谱隙与遍历性][自伴马尔可夫 $L^2$ 半群保持非负性与质量，并在 $L^1$ 与 $L^2$ 上收缩。若对均值为零的 $f$ 有 $norm(P_t f) <= op("exp")(-lambda t) norm(f)$，则称 $lambda$ 为谱隙。谱隙为正的有限状态链无需可逆即依全变差指数混合，并由最坏情形相对变熵给出混合时间窗口界；具有全局 Lipschitz 漂移与强制条件的过阻尼 Langevin 扩散在二次或指数 Lyapunov 漂移下指数遍历，其 ULA 离散化的有限时间全变差误差有显式界。]

#remark[泊松连续化与局部 Poincaré 不等式][对马尔可夫核 $kappa$ 的速率 $1$ 泊松连续化半群 $cal(P)_t f = op("exp")(-t) sum_n frac(t^n, n!) kappa^n f$ 满足半群律，与差分生成元交换并满足 Kolmogorov 前向与后向微分公式；在非自治 Bakry–Émery 曲率条件下可得局部 Poincaré 不等式。]

== 马尔可夫过程的稳健控制、强平稳时与遍历性

设 $S$ 为有限状态空间。矩阵 $Q$ 称为马尔可夫生成元，若其行和为零且非对角元非负。取严格大于所有离去率的时钟率 $Lambda$ 作泊松均匀化，得到随机矩阵 $I + Lambda^(-1) Q$；把它与独立的指数间隔更新过程相乘，就得到右连续且有左极限的样本轨道，其转移半群恰为矩阵指数 $exp(t Q)$，并满足马尔可夫性与 Dynkin 鞅恒等式。有限状态空间上概率分布的集合是紧的；对行随机矩阵 $P$ 与 $0 <= gamma < 1$，矩阵 $I - gamma P$ 可逆并满足离散极值原理。

#definition[稳健马尔可夫决策过程][设 $A$ 为行动空间，$c : S -> bb(R)$ 为每步费用。对每对 $(s, a)$ 给定 $S$ 上概率分布的紧非空集合 $P(s, a)$ 作为不确定集；费用向量与这些不确定集构成一个 $(s, a)$-矩形稳健马尔可夫决策过程。稳健马尔可夫链是其只有单一行动的特殊情形。]

#theorem[稳健 Bellman 算子的收缩性][对 $0 <= gamma < 1$，稳健 Bellman 算子是 $gamma$-压缩映射；策略迭代产生的值函数序列单调不增，并以 $gamma^t$ 的速率几何收敛。]

#proof[压缩性来自逐点的最坏情形估计与 $I - gamma P$ 的逆正性；单调性与几何收敛则是压缩映射的标准推论。]

设 $(E, cal(E))$ 为可测空间，$mu$、$nu$ 为其上的测度，$rho$ 为 $mu$ 关于 $nu$ 的 Radon–Nikodym 导数。分离偏差定义为 $frak(s)(mu, nu) = "esssup"_nu (1 - rho)$，下标表示对 $nu$ 取本性上确界。

#lemma[分离偏差的基本性质][若 $mu$、$nu$ 为概率测度，则 $frak(s)(mu, nu) in [0, 1]$，且它为零当且仅当 $mu = nu$。对任意可测集 $C$ 有 $abs(mu(C) - nu(C)) <= frak(s)(mu, nu)$，并且分离偏差控制全变差距离。若 $mu >= (1 - s) nu$，则 $frak(s)(mu, nu) <= s$；不同点处的 Dirac 质量达到最大值 $1$。]

#proof[前两条由本性上确界的定义得到；事件上的界取指示函数即可，Dirac 情形直接计算。]

设 $X_t$ 是取值于 $E$ 的随机过程，$nu$ 为目标概率测度。若随机时刻 $tau$ 满足每个事件 $lr(\{ tau <= t \})$ 可测，且在该事件上 $X_t$ 与 $tau$ 独立并服从 $nu$，则称 $tau$ 为强平稳时；把 $tau <= t$ 换成 $tau < t$ 得到严格形式。若分离偏差恰好等于尾部概率，则称 $tau$ 为尖锐的。

#theorem[Diaconis–Fill 尾界][若 $tau$ 是强平稳时，则对每个时刻 $t$，$X_t$ 的分布 $P_t$ 满足
$ frak(s)(P_t, nu) <= P(tau > t). $
若在时刻 $t$ 存在 $nu$-正测度的单点 $y$，使得 $tau = t$ 时必有 $X_t = y$，则等号成立。]

#proof[在事件 $lr(\{ tau <= t \})$ 上条件分布已是 $nu$，故密度比在其上恒为 $1$；在补集上用 $1 - rho <= 1$ 估计本性上确界即得尾界，停时状态则给出反向不等式。]

对局部可积的时变生成元控制 $a(t)$，Carathéodory 解给出随机演化族 $P(s, t)$，$0 <= s <= t$。它满足前向与后向 Kolmogorov 积分方程 $P(s, t) = I + integral_s^t P(s, u) a(u) dif u$ 与 $P(s, T) = I + integral_s^T a(u) P(u, T) dif u$，满足半群律 $P(s, r) P(r, t) = P(s, t)$，且每个 $P(s, t)$ 都是行随机矩阵；常值生成元给出 $exp((t - s) Q)$。相应的概率流保持单纯形及其内部，并在 $L^1$ 意义下收缩。

遍历性由 Foster–Lyapunov 漂移条件给出。对非负可测权 $V$，加权全变差距离定义为 $rho_V(mu, nu) = sup lr(\{ abs(integral h dif mu - integral h dif nu) | abs(h) <= V \})$。

#theorem[漂移条件下的遍历性][设 $kappa$ 为马尔可夫核，$V >= 1$ 可测。若存在 $gamma in [0, 1)$ 与 $K >= 0$ 使 $integral V dif(kappa(x)) <= gamma V(x) + K$，并且在 $V$ 的某个子水平集上有小集 Doeblin 次小化，则 $kappa$ 有唯一的不变概率测度 $pi$，其 $V$-矩不超过 $K / (1 - gamma)$，且存在 $M > 0$、$r in (0, 1)$ 使 $rho_(1 + V)(kappa^n(x), pi) <= M r^n$。把几何漂移换成 $W - c_1 W^alpha + B_1$（$0 < alpha < 1$）的多项式漂移，则得到多项式阶的 $f$-变差收敛；连续时间半群有相应的版本。]

#proof[漂移条件把返回小集的时间控制为几何分布，次小化给出有限步内的耦合，于是得到指数收敛；多项式情形用凹的时移耦合代替几何估计。]

#corollary[可逆生成元的谱隙与混合界][设 $Q$ 关于严格正的概率分布 $pi$ 可逆，记 $P_t = exp(t Q)$，$cal(E)_(Q, pi)(f, g) = - lr(chevron.l f, Q g chevron.r)_pi$，并以 $gamma(Q, pi) = inf cal(E)_(Q, pi)(f, f) / "Var"_pi(f)$ 为变分谱隙。则 $gamma(Q, pi) "Var"_pi(f) <= cal(E)_(Q, pi)(f, f)$，逐点混合界 $abs(P_t (i, j) - pi_j) <= sqrt(pi_j / pi_i) exp(- gamma(Q, pi) t)$ 成立，且 $frac(1, 2) exp(- gamma(Q, pi) t) <= d(t)$。谱隙与均匀化的时钟率无关。]

其余方向可以概括如下。逆向对偶 $R W = Q^T R$ 把 $exp(t W)$ 下的测度演化化为 $exp(t Q)$ 的线性组合，并可经时间反转生成元与生成元 Hamiltonian $- W^T$ 重述；不可约生成元有唯一且严格正的平稳分布。二参数非齐次半群配上测度演化系统，在轨道合并的假设下由弱收敛唯一确定极限律。均匀化链为单链时，连续时间过程仍向唯一平稳分布收敛，可达闭集的首达时具有几何尾界与各阶多项式矩；可数状态空间上的 $M/M/1$ 生灭过程则由 Hajek–BGT 型漂移界给出平稳尾界与矩界。对称截断把 Bakry–Émery 局部 Poincaré 不等式推广到无界可观测量，由此得到 $L^2(pi)$ 谱隙收缩、varentropy 混合窗界与截断判据。乘积测度的随机窗口扰动满足 Miller–Peres 型全变差界，区分统计量则给出全变差下界。Orlicz 对偶范数、时变 Dirichlet 型与超 Poincaré 不等式给出 Wang 的超可压缩性积分判据以及能量子水平集的紧性判据。无迹卡尔曼滤波用 Cholesky 因子构造对称 sigma 点并精确匹配二阶矩，Joseph 型中心化残差分解保证后验协方差半正定。

== 马尔可夫型倒向随机微分方程：鞅方程、半线性偏微分方程与 Feynman–Kac 桥

设 $(Omega, (cal(F)_t)_(t >= 0), P)$ 为带滤子的测度空间，$T > 0$ 为终端时刻。给定终端变量 $xi$ 与驱动 $g(s, omega, y)$，倒向鞅方程刻画的是这样一对过程 $(Y, M)$：$Y$ 适应，$M$ 为初值为零的鞅，而下式对一切 $0 <= t <= T$ 成立。

#definition[倒向鞅方程][
  称 $(Y, M)$ 是终端条件为 $xi$、驱动为 $g$ 的倒向鞅方程在 $[0, T]$ 上的解，如果
  $ Y_t = xi + integral_t^T g(s, omega, Y_s) dif s - (M_T - M_t) $
  对一切 $0 <= t <= T$ 几乎处处成立。
]

与之相配的补偿过程为 $N_t^(g, Y) = Y_t + integral_0^t g(s, omega, Y_s) dif s$，方程等价于 $N_r^(g, Y) - N_t^(g, Y) = M_r - M_t$（$0 <= t <= r <= T$）。特别地 $Y_T = xi$ 几乎处处，并且对任意中间时刻 $r$，同一对 $(Y, M)$ 也是 $[0, r]$ 上以 $Y_r$ 为终端条件的解，这正是动态规划形式的来源。

#theorem[条件期望表示][
  设 $xi in L^1(P)$ 且滤子为 $sigma$-有限。则对每个 $t <= T$，
  $ Y_t = E_P lr([ xi + integral_t^T g(s, ., Y_s) dif s | cal(F)_t ]) $
  几乎处处成立。对 $cal(F)_t$-可测事件作集合积分并在有限测度空间上取期望，可得相应的无条件恒等式；驱动为零时，$Y$ 即 Doob 条件期望过程 $t mapsto E_P lr([ xi | cal(F)_("min"(t, T)) ])$。
]

线性贴现驱动 $g_"lin"(t, omega, y) = - r(t) y$ 给出债券计价物形式与指数贴现因子形式两种条件期望定价表示。若短率 $r$ 连续，则解可写成终端值经贴现后的条件期望。

#theorem[Grönwall 稳定性与唯一性][
  设 $(Y_1, M_1)$ 与 $(Y_2, M_2)$ 分别为 $(xi_1, g_1)$ 与 $(xi_2, g_2)$ 在有限测度空间上的解，且 $g_1$ 关于 $y$ 一致 Lipschitz。记驱动偏差的积分型 $L^1(P)$ 度量为
  $ D = integral_Omega integral_0^T abs(g_1(s, omega, Y_1(s)) - g_2(s, omega, Y_1(s))) dif s dif P . $
  则 $E_P abs(Y_1(t) - Y_2(t))$ 由 $E_P abs(xi_1 - xi_2)$ 与 $D$ 经 Grönwall 不等式控制。特别地，若 $xi_1 = xi_2$ 几乎处处且驱动相同，则 $Y_1 = Y_2$ 几乎处处，鞅增量也相同。
]

同样的论证给出几乎处处的单调比较原理：当终端值与驱动按逐点序关系比较时，相应解也按同一序关系比较。

半线性倒向抛物方程是上述方程的马尔可夫型偏微分方程对应物。设 $b$、$sigma$ 分别为时空漂移与波动率，记 $cal(Z)_sigma(u)(t, x) = sigma(t, x) u_x(t, x)$，即与波动率相乘的空间梯度。

#definition[半线性倒向抛物方程][
  对时空函数 $u$，令
  $ cal(R)_(b, sigma, g)(u)(t, x) = partial_t u(t, x) + b(t, x) u_x(t, x) + frac(sigma(t, x)^2, 2) u_(x x)(t, x) + g(t, x, u(t, x), cal(Z)_sigma(u)(t, x)) . $
  若 $u$ 在 $[0, T] times bb(R)$ 上连续，并在 $(0, T) times bb(R)$ 上关于 $x$ 二阶连续可微、关于 $t$ 可微，满足 $cal(R)_(b, sigma, g)(u) = 0$ 且 $u(T, .) = Phi$，则称 $u$ 为终端值 Cauchy 问题的经典解；把等号换成相应的不等号，即得经典下解与上解。$u$ 是经典解当且仅当它同时是下解与上解。
]

指数贴现规范变换 $u_rho(t, x) = "exp"(- rho (T - t)) u(t, x)$ 配合驱动 $g_rho(t, x, y, z) = "exp"(- rho (T - t)) g(t, x, "exp"(rho (T - t)) y, "exp"(rho (T - t)) z) - rho y$ 满足残差的协变性 $cal(R)_(b, sigma, g_rho)(u_rho)(t, x) = "exp"(- rho (T - t)) cal(R)_(b, sigma, g)(u)(t, x)$，因而保持经典解。

#theorem[整直线比较原理与唯一性][
  设 $abs(sigma(t, x)) <= M_sigma (1 + abs(x))$，$abs(b(t, x)) <= beta (1 + abs(x))$，且 $g_2$ 关于 $(y, z)$ 全局 Lipschitz。若 $u_1$ 是 $(b, sigma, g_1, Phi_1)$ 的经典下解，$u_2$ 是 $(b, sigma, g_2, Phi_2)$ 的经典上解，且 $Phi_1 <= Phi_2$、$g_1 <= g_2$，则 $u_1 <= u_2$ 于 $[0, T] times bb(R)$。特别地，在同一组线性增长与全局 Lipschitz 条件下，经典终端值解唯一。
]

对二次梯度驱动 $g_theta(t, x, y, z) = c(t, x) + frac(theta, 2) z^2$，Kobylanski 指数变换 $cal(E)_theta(u)(t, x) = "exp"(theta u(t, x))$ 及其逆 $cal(L)_theta(v)(t, x) = theta^(-1) log v(t, x)$ 把二次问题化为线性势驱动 $v mapsto theta c(t, x) v$ 的问题；对 $theta != 0$，经典终端值解在两种表述之间一一对应。常系数情形下的仿射行波
$ u(t, x) = gamma_0 + alpha x + (alpha b_0 + c_0 + frac(theta, 2) alpha^2 sigma_0^2) (T - t) $
是仿射终端收益的经典解。

偏微分方程与倒向鞅方程经由一维扩散连接。记时空 Itô 生成元 $cal(G)_(b, sigma)(u) = partial_t u + cal(A)_(b(t, .), sigma(t, .)) u(t, .)$，其 Dynkin 补偿过程为
$ u(t, X_t) - u(0, X_0) - integral_0^t cal(G)_(b, sigma)(u)(s, X_s) dif s . $

#theorem[非线性 Feynman–Kac 表示][
  设 $u$ 为 $(b, sigma, g, Phi)$ 的经典解，且上述 Dynkin 补偿过程沿 $X$ 为鞅。令
  $ Y^u_t = u("min"(t, T), X_("min"(t, T))) , quad Z^u_t = cal(Z)_sigma(u)("min"(t, T), X_("min"(t, T))) , $
  并令 $hat(g)_u(s, omega, y) = g(s, X_s(omega), y, Z^u_s(omega))$。则 $(Y^u, M)$ 是终端条件为 $Phi(X_T)$、驱动为 $hat(g)_u$ 的倒向鞅方程的解，且
  $ Y^u_t = E_P lr([ Phi(X_T) + integral_t^T g(s, X_s, Y^u_s, Z^u_s) dif s | cal(F)_t ]) $
  沿轨道几乎处处成立。反之，若残差 $cal(R)_(b, sigma, g)(u)$ 在 $[0, T) times bb(R)$ 上连续，并沿几乎所有轨道几乎处处为零，则 $u$ 是 $[0, T) times bb(R)$ 上的解。
]

时空生成元满足 carré du champ 恒等式 $cal(G)_(b, sigma)(u^2) - 2 u cal(G)_(b, sigma)(u) = cal(Z)_sigma(u)^2$，由此得到控制过程 $Z^u$ 的二阶矩差分能量恒等式及其二次变差与鞅增量正交的形式。

作为例子，取物理测度下的 Black–Scholes 对冲驱动
$ g_"BS"(t, s, y, z) = - r y - frac(mu - r, sigma_0) z . $
当 $sigma_0 != 0$ 时，相应的倒向鞅方程与半线性偏微分方程等价；对任意物理漂移 $mu$、$s > 0$、$K > 0$ 与 $t < T$，看涨期权价格是这一对冲方程在 $(t, s)$ 处的经典解。

== 鞅的极大不等式、矩估计与收敛

设 $(Omega, cal(F), P)$ 为概率空间，$(cal(F)_n)_(n in bb(N))$ 为其上的滤流，$E$ 为实巴拿赫空间。记 $cal(F)_infinity$ 为由全部 $cal(F)_n$ 生成的 $sigma$-代数。

#definition[鞅、下鞅与二次变差][
过程 $(X_n)$ 称为关于 $(cal(F)_n)$ 的 $E$-值鞅，若每个 $X_n$ 关于 $cal(F)_n$ 强可测且可积，并且 $E[X_(n+1) | cal(F)_n] = X_n$ 几乎必然成立；把等号分别换成 $>=$ 与 $<=$，便得到下鞅与上鞅。对实值过程记 $X_n^* = max_(k <= n) abs(X_k)$，并定义路径二次变差
$ [M]_n = sum_(k < n) (M_(k+1) - M_k)^2 $
与可预测二次变差
$ chevron.l M chevron.r_n = sum_(k < n) E[(M_(k+1) - M_k)^2 | cal(F)_k] . $
]

复合运算保持这些结构：巴拿赫值鞅与连续凸泛函的复合是下鞅，下鞅与不减凸函数的复合仍是下鞅，上鞅与不减凹函数的复合仍是上鞅，取正部、截断以及取 $p$ 次幂等变体同样封闭。借助由事件上的尾部估计过渡到 $L^p$ 范数估计的层蛋糕原理，可以得到 Doob 极大不等式。

#theorem[Doob 极大不等式][
设 $X$ 为有限测度空间上的 $E$-值鞅，$p > 1$。则
$ norm(max_(k <= n) norm(X_k))_p <= (p / (p - 1)) norm(norm(X_n))_p . $
若 $sup_n E norm(X_n) <= C$，则对每个 $epsilon > 0$ 另有弱 $L^1$ 型估计
$ epsilon P(exists n, norm(X_n) >= epsilon) <= C . $
]
#proof[先对非负下鞅用上穿不等式得到事件上的精细尾部界，再关于 $epsilon$ 作层蛋糕积分；巴拿赫值情形先取范数过程。]

对几乎必然右连续的非负下鞅，同一估计在连续时间成立：只需先在有限网格上使用离散情形，再借助可数稠密子集取上确界，$p = 2$ 时常数 $4$ 是最优的。对非负上鞅，Ville 极大不等式给出 $epsilon P(exists n, X_n >= epsilon) <= E[X_0]$，它对所有时刻同时有效。

#theorem[Lévy 向上收敛定理][
设 $f in L^p(P; E)$，$0 <= p < infinity$。则条件期望 $E[f | cal(F)_n]$ 在 $L^p(P; E)$ 中收敛于 $E[f | cal(F)_infinity]$。若 $f$ 可积，则该收敛还是几乎处处的；若 $f$ 关于 $cal(F)_infinity$ 强可测且可积，则极限就是 $f$ 本身。
]
#proof[先对有界函数在稠密子空间上验证，再分别用截断与 $L^p$ 逼近过渡到一般情形。]

同样，$L^p$ 有界的实值鞅几乎处处收敛，且当 $1 < p < infinity$ 时被其极限过程封闭，因而一致 $L^p$ 可积并在 $L^p$ 中收敛。若 $X in L^(2r)$，$Y in L^(2r)$，而 $B$ 为连续双线性映射，则条件协方差
$ E[B(X, Y) | cal(F)_n] - B(E[X | cal(F)_n], E[Y | cal(F)_n]) $
几乎处处并在 $L^r$ 中趋于零。连续时间方面，非负右连续上鞅几乎必然收敛；局部鞅减去从零出发的非减漂移后若仍非负，则它是上鞅，且漂移几乎必然有界，由此可得计数过程在每个有界区间上只有有限多个跳跃。

#theorem[Burkholder–Davis–Gundy 不等式][
设 $M$ 为实值鞅，$M_0 = 0$，$p >= 1$。则存在只依赖 $p$ 的常数 $C_p > 0$，使
$ E[(M_n^*)^p] <= C_p E[[M]_n^(p / 2)] , $
其中 $C_2 = 4$。若 $p >= 2$，则还有线性于 $p$ 的估计
$ norm(M_n^*)_p <= 8 p norm([M]_n^(p / 2))_p . $
]
#proof[把鞅差分解为小增量与大增量两部分，分别用 Doob 极大不等式与逐项的指数矩估计，再按 $p$ 的范围优化常数。]

在希尔伯特空间中，von Bahr–Esseen 不等式对 $1 <= p <= 2$ 给出 $E norm(sum_(k < n) X_k)^p <= 2^(2 - p) sum_(k < n) E norm(X_k)^p$，其中 $(X_k)$ 为鞅差序列；Biggins 的改进对 $1 < p <= 2$ 给出更精细的形式，指数上限 $p <= 2$ 是必要的。Cutkosky–Mehta 的带符号标量投影则把向量部分和的范数界为标量部分和的绝对值与平方和的平方根之和，并保持鞅差性质。

#theorem[Freedman 集中不等式][
设 $M$ 为概率空间上的平方可积上鞅，$M_0 = 0$，且 $M_(k+1) - M_k <= b$ 几乎必然成立。则对 $epsilon >= 0$ 与 $v > 0$ 有
$ P(exists n, M_n >= epsilon and chevron.l M chevron.r_n <= v) <= exp(- epsilon^2 / (2 (v + b epsilon / 3))) . $
若 $M$ 是增量双侧有界的鞅，则两侧尾概率不超过右端的两倍。
]
#proof[以 Bernstein–Freedman 累积函数 $psi_b(theta) = theta^2 / (2 (1 - theta b / 3))$ 构造指数上鞅，代入 Ville 不等式后优化 $theta$。]

同一类论证还有若干变体：可预测区间上的极大 Azuma–Hoeffding 不等式、Tropp 的矩阵 Freedman 不等式（尾部概率多出维数因子）、对增量不作一致有界假设的截断二次变差不等式、Fuk–Nagaev 不等式以及 Freedman 逆向下尾不等式。

#proposition[强数律与重对数律][
设 $M$ 为几乎必然连续的平方可积鞅，$M_0 = 0$，且其二阶矩至多线性增长。则 $M_t / t -> 0$ 几乎必然成立。特别地，Brown 运动以及被积函数平方可积且二阶矩线性增长的 Itô 积分满足同一结论。
]
#proof[对停止过程使用离散时间估计，再由连续性与 Borel–Cantelli 引理取极限。]

在离散时间，若平方可积鞅的步长相对于条件方差可预测地有界，则在可预测二次变差发散的样本上成立重对数律的上界，其常数只依赖步长界；在其余样本上轨道收敛，二者构成二分。带可预测乘子的希尔伯特空间鞅在条件二阶矩几乎必然有界时满足 $n^(-1) sum_(k <= n) Z_k X_k -> 0$，并且该收敛对紧参数空间中的参数一致。最后，若取值于复平面的鞅关于开区域中的变量全纯，则同心圆盘上的 Cauchy–Doob 极大不等式与二进振荡估计给出局部一致的多项式增长或局部一致收敛到随机全纯函数；平面化的 Kallenberg–Sztencel 约化则在保持范数过程联合分布的前提下把任意希尔伯特空间鞅化为平面鞅。

== 鞅的矩不等式、漂移估计与自归一化集中

设 $(Omega, cal(F), P)$ 为概率空间，$(cal(F)_n)_(n in bb(N))$ 为离散时间滤流。适应过程 $(X_n)$ 称为鞅差序列，若每个 $X_n$ 可积且 $bb(E)[X_n | cal(F)_(n-1)] = 0$ 几乎处处成立。

#definition[平方可积鞅与强正交][过程 $(M_n)$ 称为平方可积鞅，若它是鞅且每个 $M_n in L^2(P)$。两个平方可积鞅 $M, N$ 称为强正交，若 $M_n N_n - M_0 N_0$ 仍是鞅；使 $M_n N_n - A_n$ 成为鞅的强适应可积过程 $A$（在起点几乎处处为零）称为它们的协变差括号。平方可积鞅的二阶矩关于时间单调，强正交性与协变差括号为零等价。]

#lemma[von Bahr–Esseen 逐项不等式][对 $1 < p <= 2$ 与实数 $a, b$，
$ abs(a + b)^p <= abs(a)^p + p op("sgn")(a) abs(a)^(p-1) b + 2^(2-p) abs(b)^p . $
在实内积空间中，相应形式为
$ norm(a + b)^p <= norm(a)^p + p norm(a)^(p-2) lr(chevron.l a, b chevron.r) + 2 norm(b)^p . $
指数上界 $p <= 2$ 与常数 $2$ 都是最优的。]

#theorem[鞅差序列的 $L^p$ 矩不等式][设 $(X_n)$ 为实值鞅差序列，$1 < p <= 2$，则
$ integral abs(sum_(k<n) X_k)^p dif P <= 2^(2-p) sum_(k<n) integral abs(X_k)^p dif P . $
对取值于实内积空间的鞅差序列，常数换为 $2$，条件形式与带适应权的加权和满足同一估计，互相独立的中心化随机变量之和亦然。在希尔伯特空间中，只假设增量可积时，部分和的 $L^p$ 范数（$1 <= p <= 2$）由增量平方和的 $p/2$ 次幂控制，常数为 $2 sqrt(2)$。
#proof[对步数归纳，把逐项不等式用于 $S_(n+1) = S_n + X_(n+1)$ 并取条件期望；条件中心化使线性项消失，内积空间情形再用内积的双线性性。]]

#theorem[极大不等式][设 $mu$ 为有限测度，$(cal(G)_k)$ 为离散滤流。对 $p >= 1$ 与几乎处处非负的 $X_0, dots, X_(N-1)$，若其和的 $p$ 次幂可积，则
$ integral (sum_(k<N) bb(E)[X_k | cal(G)_k])^p dif mu <= C_p integral (sum_(k<N) X_k)^p dif mu , $
其中 $C_p$ 只依赖于 $p$。对 $r > 1$、$X in L^(2r)(mu; E)$ 与共轭指数的非负权 $h$，成立加权 Fefferman–Stein 极大不等式，其右端为 $X$ 的相应加权范数，常数只依赖于 $r$；对有限族 $(X_i)_(i in s)$ 有 $ell^2$ 值的版本。若 $M$ 为几乎处处连续的实值鞅且 $M_T in L^2$，则
$ integral (sup_(t_0 <= t <= T) abs(M_t))^2 dif P <= 4 integral M_T^2 dif P . $
#proof[前两式分别由对偶化与 Fefferman–Stein 的加权对偶方法得到；连续时间情形由二阶矩的时间单调性与离散逼近取极限。]]

#theorem[负漂移过程的矩界与指数矩界][设 $(X_n)$ 为非负适应过程，$p > 2$，$X_0 in L^p$，增量属于 $L^p$，且在 $\{ X_n > beta \}$ 上几乎处处有
$ bb(E)[X_(n+1) - X_n | cal(F)_n] <= -alpha , quad bb(E)[abs(X_(n+1) - X_n)^p | cal(F)_n] <= theta . $
则对每个 $0 < r < p - 1$，存在只依赖于这些参数的常数 $M$ 使 $sup_n integral X_n^r dif P <= M$；若初值几乎处处有界，常数还依赖于该界，而不加初值界时这样的统一常数不存在。若增量满足 $abs(Z_(j+1) - Z_j) <= c$ 且在 $\{ Z_j > lambda \}$ 上条件漂移不超过 $-beta$，则取 $eta = beta / (c^2 + c beta / 3)$、$rho = 1 - eta beta / 2$、$D = (e^(eta c) - rho) e^(eta lambda) / (1 - rho)$，有
$ integral e^(eta Z_k) dif P <= D + (integral e^(eta Z_(k_0)) dif P - D) rho^(k - k_0) . $
#proof[第一个结论由确定性的幂次增量估计（余项由增量绝对值的 $s$ 次幂控制）与负漂移条件递推得到。指数情形用 Bernstein 型估计 $e^u <= 1 + u + u^2 / (2 (1 - u/3))$ 控制一步条件指数矩，再沿滤流展开。]]

#theorem[混合方法与自归一化集中][设 $(M_n(theta))_(theta in Theta)$ 为非负上鞅族，$h$ 为参数空间上的概率测度，则混合过程 $overline(M)_n = integral M_n(theta) dif h(theta)$ 仍是非负上鞅，且 $integral overline(M)_0 dif P <= 1$。对过程 $(A_n), (B_n)$ 与 $L > 0$ 令
$ overline(M)_n = sqrt(L / (L + B_n^2)) e^(A_n^2 / (2 (L + B_n^2))) , $
则对任意 $0 < delta <= 1$，事件
$ \{ exists n, sqrt(2 (L + B_n^2) "log"((1/delta) sqrt((L + B_n^2) / L))) <= abs(A_n) \} $
的概率至多为 $delta$。向量值情形以正则化 Gram 矩阵过程 $V_n = V + sum_(s<n) X_s X_s^(upright("T"))$ 与噪声加权和构造 Laplace 混合过程，得到自归一化范数的时间一致界。
#proof[混合过程的上鞅性质由 Tonelli 定理与逐参数的条件期望不等式积分得到；尾界由混合过程的 Ville 型不等式与高斯混合的 Laplace 恒等式推出。]]

几乎必然收敛的工具是 Kronecker 引理与 Van Ryzin 引理：前者把加权部分和的收敛转成归一化部分和趋于零，后者在条件期望之和可和时给出非负可积序列几乎处处可和，两者结合得到带权鞅序列的几乎必然极限。条件 Hoeffding 引理给出有界增量的条件指数矩上界，由此得到多步条件 Azuma–Hoeffding 不等式、Shamir–Spencer 型的概率化版本，以及停时复值鞅差的次高斯集中；对条件中心化还有截断的 $L^2$ 不等式。

对非负平方可积上鞅，若增量有上界 $B$ 且在首达时之前条件方差不低于 $sigma^2$，则首达时满足 $P(N < tau) <= 4 k / (sigma sqrt(N))$，其中 $k$ 为初值，$N > 4 B^2 / (3 sigma^2)$。强正交性在 $L^2$ 收敛下封闭，向量随机积分保持强正交，因而互相强正交的驱动鞅族生成的稳定子空间满足勾股恒等式，且分块分解在几乎处处意义下唯一。以条件二阶矩为单位的噪声、矩阵值条件期望的提出性质，以及把正线性映射提升为可测状态场的分割方法，为上述估计提供技术支撑。各种假设的必要性都有有限概率空间上的实例：去掉条件中心化、条件次高斯性或指数上界 $p <= 2$，相应不等式均告失效。

== 鞅的停时、浓度不等式与半鞅分解

设 $(Omega, cal(F), P)$ 为概率空间，$(cal(F)_t)_(t in I)$ 为滤子。若滤子右连续，且每个 $P$-零集都属于 $cal(F)_0$，则称它满足#emph[通常条件]。在通常条件下，强可测性在 $P$-几乎处处相等下保持，右连续且与强可预测过程不可区分的过程仍强可预测。

#theorem[Doob 的 càdlàg 修正定理][设滤子满足通常条件且 $I = [0, 1]$。对任意可积随机变量 $xi$，过程 $t mapsto P[xi | cal(F)_t]$ 有 càdlàg 修正 $M$，它本身仍为关于 $(cal(F), P)$ 的鞅；若 $|xi| <= C$ 几乎处处，则可取 $|M_t| <= C$ 处处成立。]

#proof[在有理时刻上用有界停时的可选停时定理构造近似，再由右连续性与完备性取极限；一致有界的情形由条件期望的收缩性得到。]

停时可取值于 $bb(N) union {infinity}$。扩展停时值在 $tau < infinity$ 时取 $X_tau$，在 $tau = infinity$ 时取 $X$ 的极限过程 $X_infinity$；当 $tau$ 有界或几乎必然有限时，它与通常的停时取值一致。对可数线性序上的强适应过程，扩展停时值对停时 σ-代数强可测，且有限截断的停时值随截断水平趋于无穷而收敛到它。

#theorem[有界情形的可选停时定理][设 $X$ 为离散时间实值鞅，$tau$ 为停时。若 $tau$ 有界，或 $X$ 一致有界而 $tau$ 几乎必然有限，或增量一致有界且 $E tau < infinity$，则 $X_tau$ 可积，$E X_tau = E X_0$，并且对任意停时 $sigma <= tau$ 有 $E[X_tau | cal(F)_sigma] = X_sigma$ 几乎处处。]

在区间 $[0, 1]$ 上，有界 càdlàg 鞅停止后仍为有界 càdlàg 鞅，停止值等于 $P[N_1 | cal(F)_tau]$。

在有限测度空间上，实值离散时间鞅一致可积，当且仅当它被某个可积随机变量 $Z$ 封闭，即 $X_n = E[Z | cal(F)_n]$，也当且仅当它在 $L^1$ 中收敛。

#theorem[无界可选停时定理][设 $X$ 为有限测度空间上的实值一致可积鞅，$sigma <= tau$ 为任意停时，则扩展停时值可积且 $E[X_tau | cal(F)_sigma] = X_sigma$ 几乎处处；特别地 $E X_tau = E X_0 = E X_infinity$。对一致可积下鞅，条件期望关系变为 $E[Y_tau | cal(F)_sigma] >= Y_sigma$，因而期望沿停时单调。对取值于 Banach 空间、几乎必然收敛的闭鞅，取样公式同样成立。]

#proof[对有限截断应用有界情形，再令截断水平趋于无穷；一致可积性保证停止值族在 $L^1$ 中一致可积，极限与条件期望可以交换。下鞅情形把 $Y$ 分解为闭鞅与可预测非负增量之差。]

一致可积性不可省去：存在处处收敛到 $0$ 的非平凡鞅，其停止值不满足上述等式。

设 $Y_n + gamma n$ 为上鞅，$gamma > 0$，且在截断停时 $tau and n$ 处 $Y_(tau and n) >= 0$ 几乎处处，则 $E tau <= gamma^(-1) E Y_0$，$tau$ 几乎必然有限，且 $n P(tau > n) -> 0$；若 $Y_n + gamma n$ 是鞅且截断停止值的期望趋于 $0$，则不等式成为等式。有限个或可数个上鞅的逐点下确界仍为上鞅。

Pinelis 的方法从实内积空间 $H$ 中的确定性估计出发。记 $psi_R(lambda)$ 为 Freedman 累积量，它控制余项 $e^(lambda norm(d)) - 1 - lambda norm(d) <= psi_R(lambda) norm(d)^2$（$norm(d) <= R$，$lambda R < 3$）。利用双曲差商 $(op("sinh") u)/u$ 的性质可得一步估计 $op("cosh")(lambda norm(x + d)) <= op("cosh")(lambda norm(x)) + lambda^2 psi_R(lambda) norm(d)^2$。

#theorem[Pinelis–Bernstein 浓度不等式][设 $M$ 为概率空间上取值于完备实内积空间 $H$ 的鞅，$M_0 = 0$，增量满足 $norm(M_(k+1) - M_k) <= R$ 几乎处处，可预测二次变差满足 $(chevron.l M chevron.r)_T <= V$ 几乎处处。则对 $0 <= lambda$、$lambda R < 3$ 有 $E op("cosh")(lambda norm(M_T)) <= exp(psi_R(lambda) V)$，从而对任意 $epsilon >= 0$ 有 $P(norm(M_T) >= epsilon) <= 2 exp(- lambda epsilon + psi_R(lambda) V)$。若增量全局有界，则补偿双曲余弦过程是非负上鞅，由 Ville 极大不等式得到对所有时刻同时成立的最大值版本；对 $V$ 作事件分裂则得到局部化形式。]

#proof[在每一步用确定性估计作条件期望，归纳得补偿双曲余弦过程的非负上鞅性质；取期望并代入二次变差的上界，尾界由 Markov 不等式得到。]

设 $E$ 为实 Hilbert 空间，$M$ 为有限测度空间上取值于 $E$ 的离散时间鞅，$M_0 = 0$ 几乎处处，记 $M_N^* = max_(k <= N) norm(M_k)$，$[M]_N$ 为二次变差。

#theorem[Hilbert 空间中的双侧 BDG 不等式][对任意 $1 < p < infinity$ 存在只依赖于 $p$ 的常数 $0 < c_p <= C_p$，使 $c_p norm([M]_N^(1/2))_(L^p) <= norm(M_N^*)_(L^p) <= C_p norm([M]_N^(1/2))_(L^p)$。对独立零均值随机向量的部分和，同样的双侧估计成立。]

#proof[$p = 2$ 是勾股恒等式；$p > 2$ 时对 $[M]_N^(1/2)$ 作可预测的好 $lambda$ 变换，$1 < p < 2$ 时用对偶性；上界由 Doob 极大不等式与增量分解给出。]

常数可显式写出，且 $c_2 = 1$；$M_0 = 0$ 与鞅性均不可省略。

称 $X_t = X_0 + M_t + A_t$ 为 $[0, T]$ 上的#emph[规范特殊半鞅分解]，若 $X_0$ 关于 $cal(F)_0$ 强可测，$M$ 是从 $0$ 出发的局部鞅，$A$ 是可预测的有界变差过程；要求 $X_0$ 与各 $M_t$ 平方可积时称为 $L^2$-特殊分解。总变差过程对强适应过程保持强适应。

#theorem[Meyer 的可预测有界变差鞅消失定理][设 $M$ 是 $[0, T]$ 上强可预测、càdlàg、有界变差的鞅或局部鞅，其总变差可积，且 $M_0 = 0$ 几乎处处，则对每个 $t in [0, T]$ 有 $M_t = 0$ 几乎处处。由此，特殊半鞅的规范分解在几乎处处意义下唯一。]

#proof[对初等可预测集作 π-λ 归纳，证明 Doléans 符号泛函在可预测集上消失，从而 $M$ 几乎必然无跳跃且连续；连续有界变差鞅从零出发必恒为零，两个分解之差即属此情形。]

在 $L^2$ 情形下，Doob 极大不等式给出轨道上欧氏范数平方的上确界的可积性与显式期望界；沿半径递增的闭出球时，相应的局部化停时趋于无穷。

== 离散时间鞅变换的尖锐不等式与轨道式超对冲

设 $(Omega, cal(F), mu)$ 为测度空间，$cal(F)_bullet$ 为离散时间滤流，$E$ 为实 Hilbert 空间。过程 $X$ 的鞅变换与两种二次变差由下式给出。

#definition[鞅变换与二次变差][
对过程 $H$ 与 $X$，令
$ (H bullet X)_n = sum_(k=0)^(n-1) H_(k+1)(X_(k+1) - X_k) . $
其可选二次变差与可料二次变差分别为
$ [X]_n = sum_(k=0)^(n-1) norm(X_(k+1) - X_k)^2 , quad chevron.l X chevron.r_n = sum_(k=0)^(n-1) bb(E)[norm(X_(k+1) - X_k)^2 | cal(F)_k] . $
]

可料性是这一理论的关键。

#lemma[可料变换的保持性][
设 $X$ 为 $E$-值鞅，$H_(k+1)$ 关于 $cal(F)_k$ 可测且加权增量可积，则 $H bullet X$ 仍为鞅；若 $X$ 为实值次鞅而 $H$ 非负，则 $H bullet X$ 仍为次鞅。又对停时 $tau$，停时过程有表示 $X_n^tau = X_0 + (H^tau bullet X)_n$，其中 $H^tau$ 是 $tau$ 的可料示性过程。
]

#proof[对第 $n$ 个增量取条件期望并利用可料性即得；停时表示只是望远镜求和。]

在 Hilbert 空间中，平方可积鞅的不同增量彼此正交，$chevron.l X chevron.r$ 恰为过程 $(norm(X_n)^2)$ 的 Doob 可料部分，于是得到 $L^2$ Itô 等距
$ bb(E)[(H bullet X)_n^2] = bb(E)[sum_(k=0)^(n-1) H_(k+1)^2 norm(X_(k+1) - X_k)^2] . $

为得到尖锐常数，固定 $1 < p < infinity$，记 $p^* = op("max")(p, p/(p-1)) >= 2$ 与 $alpha_p = p (1 - (p^*)^(-1))^(p-1) > 0$。

#definition[Burkholder 的 Bellman 函数][
在 $bb(R)^2$ 上令
$ u_p(x, y) = alpha_p (abs(y) - (p^* - 1) abs(x)) (abs(x) + abs(y))^(p-1) , $
并以 $(A_p, B_p)$ 记它的显式超梯度。
]

#lemma[控制与锯齿凹性][
对一切 $x, y in bb(R)$ 有 $abs(y)^p - (p^* - 1)^p abs(x)^p <= u_p(x, y)$，且 $abs(u_p(x, y)) <= alpha_p (p^* - 1)(abs(x) + abs(y))^p$；若 $abs(e) <= abs(d)$，则
$ u_p(x + d, y + e) <= u_p(x, y) + A_p(x, y) d + B_p(x, y) e . $
函数 $u_p$、$A_p$、$B_p$ 都是 Borel 可测的。
]

#proof[按 $abs(y)$ 与 $(p^* - 1)abs(x)$ 的大小分情形作初等估计，零点处由齐次性得到。]

#theorem[尖锐的 Burkholder 变换不等式][
设 $X$ 为 $sigma$-有限滤流上的 $E$-值鞅，$H$ 可料且 $abs(H_(k+1)) <= 1$ 几乎处处，$X_n in L^p(mu; E)$。则
$ norm((H bullet X)_n)_(L^p) <= (p^* - 1) norm(X_n)_(L^p) , $
并且
$ "sup"_n norm((H bullet X)_n)_(L^p) <= (p^* - 1) "sup"_n norm(X_n)_(L^p) . $
]

#proof[把 Bellman 函数作用于 $(X_k, (H bullet X)_k)$，用锯齿凹性沿可料增量逐项展开后取条件期望并归纳；无限时域情形再对上确界取极限。]

取确定性乘子并作对偶可得平方函数估计：对 $p >= 2$ 与 $L^p$ 中的有限鞅差序列 $(d_k)_(k < N)$，
$ norm(sqrt(sum_(k < N) d_k^2))_(L^p) <= (p - 1) norm(sum_(k < N) d_k)_(L^p) <= (p - 1)^2 (p/2) norm(sqrt(sum_(k < N) d_k^2))_(L^p) , $
上界中的 $p/2$ 来自插值的 Khintchine 估计。把它与 Stein 的对偶 Doob 不等式及 $L^p$–$L^q$ 对偶结合，得到 Bourgain–Rosenthal–Schechtman 型估计：若 $g_k^2 <= bb(E)[d_k^2 | cal(G)_k]$ 几乎处处，其中 $cal(G)$ 为辅助滤流，则
$ norm(sum_(k < N) g_k)_(L^p) <= (p - 1)^2 (p/2)^(3/2) norm(sum_(k < N) d_k)_(L^p) , $
对 Doob 差与条件鞅投影也有相应的形式。常数不能换成 $1$：在四点均匀空间上取 $p = 4$ 时不等式严格失效；若去掉可料性，即使 $p = 2$ 也不成立。

轨道式方法完全不用概率测度。设 $cal(S)$ 为离散时间轨道空间，即满足 $T_0 = s_0$ 的轨道 $T : bb(N) -> bb(R)$ 的集合；节点 $(S, j)$ 处的条件轨道空间为
$ cal(S)_((S, j)) = lr(\{ T in cal(S) | T_i = S_i, i <= j \}) . $
按条件空间中第 $j$ 步增量 $Delta_j T = T_(j+1) - T_j$ 的符号，节点分为上升-下降节点、平台节点与套利节点，前两类合称无套利节点。函数在时刻 $n$ 非预期，是指它在每个条件轨道空间 $cal(S)_((S, n))$ 上为常数。组合 $(V, H)$ 的价值过程为
$ Pi_(j, n)^(V, H)(T) = V + sum_(i=j)^(n-1) H_i(T) Delta_i T . $
在扩充实数上采用上加法，约定 $infinity + (-infinity) = infinity$。条件外算子 $overline(I)_j f(S)$ 是使 $f$ 被一列非负条件组合的渐近下极限控制的最小初始资本，$overline(sigma)_j f(S)$ 是 $f$ 在节点 $(S, j)$ 处的超对冲外积分，并令 $underline(sigma)_j f = -overline(sigma)_j(-f)$。零性由外算子刻画：$overline(I)_j abs(f)(S) = 0$ 当且仅当 $f$ 在该节点条件几乎处处为零。条件连续性自下有四种等价刻画，其中之一是 $underline(sigma)_j f <= overline(sigma)_j f$ 对一切 $f$ 成立；在此条件下外积分对可积函数是线性的。序列 $(f_j)$ 称为轨道式超鞅，若它非预期且 $overline(sigma)_j f_(j+1) <= f_j$ 几乎处处；序列 $(overline(sigma)_j f)$ 总是一个轨道式超鞅。

#theorem[轨道式极大不等式与上穿不等式][
设 $H$ 非预期，且 $Pi_(0, n)^(V, H)(S) >= 0$ 对一切 $n$ 与 $S in cal(S)$ 成立。记
$ E_M = lr(\{ S in cal(S) | "sup"_n Pi_(0, n)^(V, H)(S) >= M \}) , $
则对 $M > 0$ 有 $overline(I)(1_(E_M)) <= V / M$；对 $0 <= a < b$，记 $U_infinity(a, b; S)$ 为轨道 $S$ 上穿区间 $lr([a, b])$ 的总次数，则
$ (b - a) overline(I)(U_infinity(a, b; dot)) <= op("min")(V, a) . $
于是使价值过程无上界的轨道以及上穿无穷多次的轨道都构成零集，而在零集之外价值过程收敛。
]

#proof[在价值过程首次越过 $M$ 时停止组合即得极大不等式；上穿不等式来自低买高卖策略与原组合的逐轨道财富比较，再取外算子；收敛性由上穿次数有限的轨道构成零集推出。]

轨道式 Doob 不等式的来源是路径上的恒等式。对非负实数列 $(s_i)$，由 Young–Doob 多项式 $(p - 1) - (p^2/(p - 1)) c + (p/(p - 1))^p c^p$ 的非负性可构造显式的非预期乘子 $lambda_p(x) = -(p^2/(p - 1)) x^(p-1)$，使 $(\op("max")_(i <= T) s_i)^p$ 被终端值 $s_T^p$ 与增量求和 $sum_(i < T) lambda_p(s_i)(s_(i+1) - s_i)$ 的线性组合逐轨道控制，且常数是尖锐的；$p = 1$ 时用乘子 $-op("log") x$，此时 $s_0 > 0$ 的假设不可放宽。证明用到运行最大值的分部求和恒等式。取期望即得离散时间 Doob 不等式的尖锐形式：设 $S$ 为次鞅，$S_0 >= 0$ 几乎处处，$1 < p < infinity$，则
$ psi_p(norm(S_0)_(L^p), norm(op("max")_(i <= T) S_i)_(L^p)) <= norm(S_T)_(L^p) , quad psi_p(c, x) = (p - 1)/p x + c^p/(p x^(p-1)) , $
其中 $psi_p(c, dot)$ 在 $lr([c, infinity))$ 上严格单调。由此可得常数 $p/(p - 1)$ 的经典极大不等式；在 $p = 2$ 时有更精细的
$ norm(op("max")_(i <= T) S_i)_(L^2) <= norm(S_T)_(L^2) + norm(S_T - S_0)_(L^2) , $
而 $p = 1$ 时需假设终端值 $L log L$ 可积。

与上述不等式相邻的另一个模型是有限整数区间上的随机沙堆。设 $a <= b$，配置 $eta$ 在每个格点 $v in lr([a, b])$ 上取整数值；若 $eta(v) >= 2$ 则称 $v$ 不稳定，若处处 $eta(v) <= 1$ 则称配置稳定。在不稳定格点 $v$ 处的一次倒塌以各 $1/3$ 的概率向左、向右或同时向两侧各送出一个粒子，相应的增量向量为 $delta_(v-1) - delta_v$、$delta_(v+1) - delta_v$ 与 $delta_(v+1) + delta_(v-1) - 2 delta_v$，这就给出了 $v$ 处的均匀倒塌分布。区间的平移给出 $lr([1, b - a + 1])$ 与 $lr([a, b])$ 之间的保序等价。

== 矩、累积量与矩问题

设 $(Omega, \mu)$ 为概率空间，$X, Y$ 为其上的实值随机变量，并记期望为 $bb(E)[f] = integral_Omega f dif mu$。

#definition[各类矩与累积量][ 原始矩 $m_n(X) = bb(E)[X^n]$，中心矩 $mu_n(X) = bb(E)[(X - m_1(X))^n]$，下降阶乘矩 $mu_((n))(X) = bb(E)[(X)_((n))]$，其中 $(x)_((n)) = x(x-1) dots.c (x-n+1)$。令指数可积域 $cal(D)_X = lr(\{ t in bb(R) | e^(t X) in L^1(\mu) \})$，在其上定义累积量母函数 $K_X(t) = log bb(E)[e^(t X)]$，并称 $kappa_n(X) = K_X^((n))(0)$ 为 $X$ 的 $n$ 阶累积量。 ]

三种矩之间由线性关系互相转换，系数是二项式系数与两类 Stirling 数。

#lemma[矩的转换公式][ 若 $X^k in L^1(\mu)$ 对所有 $k <= n$ 成立，则
$ mu_n(X) = sum_(k=0)^n binom(n, k) (-m_1(X))^(n-k) m_k(X) $，
$ m_n(X) = sum_(k=0)^n S(n, k) mu_((k))(X) $，
$ mu_((n))(X) = sum_(k=0)^n (-1)^(n-k) s(n, k) m_k(X) $，
其中 $S(n,k)$ 与 $s(n,k)$ 分别为第二类与带符号的第一类 Stirling 数。特别地 $"Var"(X) = m_2(X) - m_1(X)^2 = mu_((2))(X) + m_1(X) - m_1(X)^2$。 ]

#proof[ 前两式分别由 $(X - m_1)^n$ 的二项式展开与 $x^n = sum_k S(n,k) (x)_((k))$ 积分得到；第三式由下降阶乘多项式在单项式基下的展开给出。 ]

累积量把独立和的卷积变成加法，因而是研究矩的更自然的量。

#theorem[累积量的可加性与半不变性][ 设 $0$ 为 $cal(D)_X$ 的内点。则 $K_X$ 在 $cal(D)_X$ 的内部光滑，且矩母函数的 $n$ 阶导数在 $0$ 处等于 $m_n(X)$。若 $X$ 与 $Y$ 独立并各自满足同样的内点条件，则 $kappa_n(X+Y) = kappa_n(X) + kappa_n(Y)$。对任意 $a, c in bb(R)$，有 $kappa_n(a X) = a^n kappa_n(X)$，$kappa_1(X+c) = kappa_1(X) + c$，而当 $n >= 2$ 时 $kappa_n(X+c) = kappa_n(X)$。 ]

#proof[ 由 $K_(X+Y) = K_X + K_Y$、$K_(a X)(t) = K_X(a t)$ 与 $K_(X+c)(t) = K_X(t) + c t$ 逐阶求导即得；导数与矩的对应则由被积函数在指数可积域内部可微并可用控制收敛。 ]

累积量还可纯组合地刻画：若 $Pi_n$ 为 $n$ 元集合的划分格，则
$ kappa_n(X) = sum_(P in Pi_n) (-1)^(|P|-1) (|P|-1)! product_(I in P) m_(|I|)(X) $。
于是解析定义与组合定义一致，并且若所有奇数阶矩消失，则所有奇数阶累积量也消失。

设 $cal(G)$ 为子 $sigma$-代数，记条件期望 $bb(E)[X | cal(G)]$、条件方差 $"Var"[X | cal(G)]$ 与条件协方差 $"cov"[X, Y | cal(G)]$。

#theorem[全协方差公式与 $L^2$ 投影][ 对平方可积的 $X, Y$，几乎处处有
$ "cov"[X, Y | cal(G)] = bb(E)[X Y | cal(G)] - bb(E)[X | cal(G)] bb(E)[Y | cal(G)] $，
且 $bb(E)["cov"[X, Y | cal(G)]] + "cov"(bb(E)[X | cal(G)], bb(E)[Y | cal(G)]) = "cov"(X, Y)$。若 $cal(G)_1 subset.eq cal(G)_2$，则
$ bb(E)["Var"[X | cal(G)_2]] <= bb(E)["Var"[X | cal(G)_1]] <= "Var"(X) $，
并且对 $cal(G)$-可测的平方可积 $Z$ 有
$ bb(E)[(X - Z)^2 | cal(G)] = "Var"[X | cal(G)] + (bb(E)[X | cal(G)] - Z)^2 $。 ]

#proof[ 条件期望是 $L^2(\mu)$ 到 $cal(G)$-可测子空间上的正交投影；全协方差公式由塔性质对 $X Y$ 展开得到，单调性与勾股恒等式则是投影的标准性质。 ]

投影观点还给出条件 Cauchy–Schwarz 不等式，以及以有限个 $cal(G)$-可测函数作线性预测时的最小二乘解由 Gram 正规方程刻画的结论。

矩的另一用途是给出不依赖分布的偏差界。

#theorem[单侧偏差与反集中界][ 设 $X$ 平方可积且 $t > 0$，则
$ mu(lr(\{ omega | t <= X(omega) - bb(E)[X] \})) <= "Var"(X) / ("Var"(X) + t^2) $。
若 $Z >= 0$ 且 $Z in L^p(\mu)$，$p > 1$，$0 <= theta <= 1$，则
$ (1 - theta)^p bb(E)[Z]^p <= mu(lr(\{ omega | theta bb(E)[Z] < Z(omega) \}))^(p-1) bb(E)[Z^p] $。 ]

#proof[ 第一式是对 $X - bb(E)[X] + "Var"(X)/t$ 应用柯西–施瓦茨不等式；第二式对事件示性函数应用 Hölder 不等式。 ]

作为四阶矩的特例，若 $bb(E)[X] = 0$、$bb(E)[X^2] = 1$、$bb(E)[X^4] <= 2$，则
$ sqrt(3) - 3/2 <= mu(lr(\{ omega | 0 < X(omega) \})) $；再假设 $bb(E)[X^3] = 0$，则下界可改进为 $1/4$，并有 $1 / (2 bb(E)[X^4]) <= mu(lr(\{ omega | X(omega) < 0 \}))$。类似地，指数尾 $mu(lr(\{ t < X \})) <= K e^(-t/beta)$ 给出截断超额积分的层蛋糕估计，而对取值于 $[m, M]$、$[n, N]$ 的有界变量有 Grüss 型界
$ abs("cov"(f, g)) <= kappa (M - m)(N - n) $，其中测度敏感常数 $kappa <= 1/4$。

最后考虑矩序列的可实现性。

#theorem[Hamburger 矩问题][ 实数列 $(s_n)$ 是某个有限 Borel 测度的矩序列，当且仅当所有有限 Hankel 矩阵 $H_N = (s_(j+k))_(0 <= j, k < N)$ 半正定；它是某个概率测度的矩序列，当且仅当再要求 $s_0 = 1$。 ]

#proof[ 必要性来自 $sum_(j,k) c_j c_k s_(j+k) = integral (sum_j c_j x^j)^2 dif mu >= 0$；充分性利用非负一元多项式可写成两个平方之和，再由 Riesz 的正线性延拓定理构造测度。 ]

#theorem[Carleman 判据与矩方法][ 设 $\mu$ 的各阶矩有限。若 $sum_(n >= 1) (integral x^(2n) dif mu)^(-1/(2n)) = infinity$，则 $\mu$ 由其矩唯一确定。若概率测度列 $\mu_i$ 的各阶矩收敛于某个矩确定概率测度 $\mu$ 的各阶矩，则 $\mu_i$ 弱收敛于 $\mu$。 ]

#proof[ 矩确定性由 Hamburger 定理与 Carleman 的发散级数判据得到；弱收敛则先用矩的收敛控制尾部、抽出子列极限，再由矩确定性识别该极限。 ]

#example[典型分布][ 对高斯分布 $cal(N)(m, v)$，有 $kappa_1 = m$ 且 $n >= 3$ 时 $kappa_n = 0$，其累积量幂级数在整个复平面上收敛。对称 Rademacher 分布满足 $kappa_2 = 1$、$kappa_4 = -2$、$kappa_6 = 16$，其累积量幂级数的收敛半径恰为 $pi/2$。参数为 $r$ 的 Poisson 分布的下降阶乘矩为 $r^n$，原始矩由 Touchard 多项式给出，Fano 因子等于 $1$。 ]

== 矩、矩不等式与矩问题

设 $(Omega, P)$ 为概率空间。实值随机变量 $X$ 的 $n$ 阶中心矩为 $integral (X - integral X dif P)^n dif P$，方差即二阶中心矩。Pearson 峰度是四阶中心矩与方差平方之比，超额峰度为其减去 $3$。峰度在非退化仿射变换下不变，由 Cauchy–Schwarz 不等式不小于 $1$；高斯分布取到 $3$，对称 Rademacher 分布取到 $1$，自由度 $r > 4$ 的 $t$ 分布取到 $(3r - 6)/(r - 4)$。

#definition[累积量与指数 Orlicz 范数][
若矩母函数 $M(t) = integral e^(t X) dif P$ 在原点的邻域内有限，则 $K(t) = log M(t)$ 称为累积量生成函数，$K$ 在 $0$ 处的 $n$ 阶导数称为 $n$ 阶累积量。对 $alpha > 0$，指数 Orlicz 范数 $norm(X)_("psi"_alpha)$ 是使 $integral (e^((abs(X)/c)^alpha) - 1) dif P <= 1$ 成立的最小正数 $c$。
]

当 $alpha = 2$ 时，$norm(X)_("psi"_2) <= K$ 蕴含 $integral X^2 dif P <= (log 2) K^2$，而中心化的 $X$ 满足以 $2 K^2$ 为方差代理的次高斯矩母函数界。最优次高斯方差代理是合法参数的下确界，它总不小于方差，且在变量几乎必然取值于 $[a, b]$ 时不超过 $((b - a)/2)^2$。代理恰等于方差者称为严格次高斯，高斯分布与对称 Rademacher 分布属于此类，指数分布的最优代理则为无穷大。

#theorem[Hilbert 空间中的 Rosenthal 不等式][
设 $H$ 为实 Hilbert 空间，$(X_i)_(i in s)$ 为取值于 $H$ 的有限个相互独立、中心化的随机变量，且 $X_i in L^p(P)$，$p >= 2$。则 $norm(sum_(i in s) X_i)_p$ 不超过 $C_p$ 与 $norm((sum_(i in s) norm(X_i)^2)^(1/2))_p$ 及 $(sum_(i in s) norm(X_i)_p^p)^(1/p)$ 之和的乘积，其中 $C_p = sqrt(p (p - 1) 2^(p - 2))$，特别地 $C_2 = sqrt(2)$。
]
#proof[
独立性与中心化使不同分量的内积的期望为零，故平方范数的期望等于各分量平方范数期望之和，即 $L^2$ 勾股恒等式。对 $p$ 阶矩展开平方范数的幂并逐项使用 Hölder 不等式，再用独立性控制平方和的范数，即得所述常数。
]

对可数族，沿有限部分和的 $L^2$ 极限、$L^p$ 极限或几乎必然穷尽取极限，结论保持成立。Lowther 不等式给出另一种无维度控制的比较：若 $(X_i)_(i in s)$ 相互独立且对称，$f$ 在 $[0, infinity)$ 上非减、凹且 $f(0) = 0$，则 $integral f(sqrt(sum_i X_i^2)) dif P$ 不超过常数 $(1/sqrt(2) - 1/4)^(-1)$ 与 $integral f(abs(sum_i X_i)) dif P$ 之积；去掉独立性、对称性或凹性中任一条，结论都不再成立。

高斯族的矩由配对结构完全决定。中心化联合高斯族的乘积矩等于对指标集的一切配对求和的协方差乘积，这一 Isserlis–Wick 公式对高斯测度的连续线性泛函同样成立。对均值为 $m$、协方差为 $C$ 的真复高斯向量，$integral z_i overline(z_j) dif P = m_i overline(m_j) + C_(i j)$，中心化情形的四阶混合矩为 $C_(i j) C_(k l) + C_(i l) C_(k j)$。

#theorem[整数值随机变量的最小方差][
设 $X in L^2(P)$ 几乎必然取整数值，期望为 $rho$，并写 $rho = floor(rho) + theta$，$0 <= theta < 1$。则方差不小于 $theta (1 - theta)$，等号成立当且仅当 $X$ 的分布是以 $1 - theta$ 与 $theta$ 为质量分别置于 $floor(rho)$ 与 $floor(rho) + 1$ 的两点分布。
]

只需对每个整数 $k$ 验证 $theta (1 - theta) + (1 - 2 theta)(k - rho) <= (k - rho)^2$ 并取期望；等号情形要求质量只落在 $floor(rho)$ 与 $floor(rho) + 1$ 上。

矩问题的表示一侧由 Riesz–Haviland 定理刻画：闭集 $K subset bb(R)^d$ 上的线性泛函可由支集在 $K$ 内的测度表示，当且仅当它在 $K$ 上逐点非负的多项式锥上非负。该结论可推广到有限生成交换实代数的特征空间，且表示测度之集在弱拓扑下紧。

#theorem[Richter–Tchakaloff 定理][
设 $mu$ 为可测空间 $X$ 上的任意测度（不必有限或 $sigma$ 有限），$V$ 为由 $mu$ 可积函数组成的有限维实子空间。则存在至多 $op("dim") V$ 个点及正权重，使每个 $v in V$ 的积分等于这些点处取值的加权和；若 $mu$ 的支集在 $S$ 内，则这些点可取自 $S$。
]

把 $x$ 映到 $V$ 的一组基在 $x$ 处的取值所成的向量，其积分属于该向量场的凸包，再取凸组合的重心坐标即得结论。对有限个矩约束，Richter–Rogosinski 定理给出至多 $d + 1$ 个原子的精确匹配，Winkler 定理则断言矩等式约束集的中点极点具有至多 $m + 1$ 个点的支集。Stieltjes 矩序列的表示测度则满足 Markov–Stieltjes 交错不等式。

解析一侧由 Lukacs 定理刻画。若有限 Borel 测度的特征函数在 $(-r, r)$ 上与一个在原点开圆盘内复可微的函数重合，则先由 Fatou 引理得到二阶矩有限，归纳可得各阶矩有限与 $abs(u) < r$ 上的指数可积性；解析延拓给出 $f(z) = integral e^(upright("i") z x) dif nu$。若特征函数在原点邻域内与高斯分布的特征函数重合，则测度就是该高斯分布。

#theorem[Krein 矩不定性判别][
设 $mu$ 为 $bb(R)$ 上具有各阶有限矩的概率测度，且 $mu$ 控制一个密度 $h$ 处处严格为正的 Lebesgue 绝对连续测度，$h$ 满足 $integral abs(log h(x))/(1 + x^2) dif x < infinity$ 并具有 $e^(-sqrt(abs(x)))$ 型的次指数衰减。则 $mu$ 不是矩确定的。
]

证明构造上半平面的外函数，取其沿水平线的弱 $L^2$ 边界值，得到被 $h$ 控制、各阶矩皆为零的非零函数；密度为 $e^(-sqrt(abs(x)))/4$ 的测度是其实例，而单点测度说明严格正性条件不可去。半直线上的相应判别及多元的 Jacobi–Prestel、Nussbaum 定理给出同一主题的其他版本。

其余结果沿同一主题展开：均值—标准差风险泛函在 $alpha >= 0$ 时是凸的与次可加的，其对偶权重均值为 $1$、方差为 $alpha^2$；独立非负整数值对的联合概率母函数分解为边缘母函数之积；非负独立和的负阶矩由 Gamma–Laplace 表示给出，部分和的 Cesàro 均值趋于 $mu > 0$ 时，$n^alpha integral (sum_(k < n) Y_k)^(-alpha) dif P$ 趋于 $mu^(-alpha)$；多元累积量在指数可积域内部实解析。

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

== 矩变换、累积量与球面 Khinchin 型不等式

设 $mu$ 为 $bb(R)$ 上的概率测度。若 $log(1+abs(x))$ 关于 $mu$ 可积，则称 $mu$ 具有有限对数矩；这等价于 $log(1+x^2)$ 的可积性，并对仿射变换与对称截断封闭。对 $c>0$，记 $cal(M)_c mu$ 为以 $c mu$ 为基测度的 Dirichlet 过程的均值所服从的分布；它是概率测度，对仿射变换等变，固定点质量，并保持支撑的上端点。

#definition[广义 Stieltjes 变换与对数势][设 $tau$ 为 $bb(R)$ 上的测度，$c in bb(R)$，$z$ 取在上半平面。定义
$ S_c(tau)(z) = integral_(-infinity)^infinity (z-x)^(-c) dif tau(x), quad U_mu(z) = integral_(-infinity)^infinity log(z-x) dif mu(x). $]

两者都在上半平面全纯，可在积分号下求导。概率测度弱收敛时，$S_c$ 局部一致收敛，且 $(i y)^c S_c(tau)(i y) -> 1$（$y -> infinity$）。Geronimo–Hill 连续性定理说：若一列概率测度的广义 Stieltjes 变换局部一致收敛，且极限的对数导数可写成 $-c integral (z-x)^(-1) dif rho(x)$，则该列弱收敛；此时 $integral log(1+x^2) dif rho(x)$ 由对数导数唯一确定并有上界。

#theorem[Markov–Krein 关系][设 $c>0$，$mu$ 为具有有限对数矩的概率测度。则对上半平面中的 $z$，
$ S_c(cal(M)_c mu)(z) = exp(-c U_mu(z)), $
且左端不取零。]

有限 Borel 测度由任一正阶广义 Stieltjes 变换在上半平面的取值唯一确定，由此得到 $cal(M)_c$ 的单射性。反过来，若概率测度 $eta$ 的 $c$ 阶变换不为零，且其对数导数等于 $-c integral (z-x)^(-1) dif mu(x)$，则 $eta = cal(M)_c mu$。当 $mu$ 集中在 $[0,1]$ 上时，相应恒等式在去掉割线的复平面上成立；对称的两点分布不是 $cal(M)_1$ 的不动点。

设指标集 $iota$ 的基数为 $N$。总次数不超过 $m$ 的多重指标集的基数为 $binom(N+m, m)$；再限制非零坐标不超过 $S$ 个的维数分解情形，基数为 $sum_(s=0)^S binom(N, s) binom(m, s)$。按分级字典序可给出这些集合的规范枚举，相应单项式张成的子空间随次数增大而穷尽整个多项式环。

设 $(X_i)_(i in iota)$ 是概率空间上的实随机变量族。联合累积量由矩按集合分拆的反演定义，在几乎处处相等与测度推进下不变；它对每个坐标齐次且可加，各阶矩有限时完全多重线性，并对 2 阶以上的平移半不变。分离出含指定指标的块即得矩与对角累积量的递推；指数矩存在的邻域内，组合定义与由生成函数求导得到的累积量一致。

#theorem[累积量刻画高斯性][若实随机变量的各阶多项式矩都有限，且 3 阶以上的对角累积量全为零，则它服从高斯分布；反之亦然。对有限随机变量族与随机过程，同样的结论以联合累积量表述。]

高斯过程的三阶以上联合累积量恒为零，反方向借助高斯律的矩确定性证明。Banach 空间值随机变量若被分离点的连续线性泛函族映成高斯过程，则它本身是高斯随机元并具有各阶有限矩。Rademacher 分布的四阶累积量为 $-2$。

实随机变量的平方变异系数为 $"Var"(X) / (bb(E) X)^2$，它非负且对非零数乘不变。

#theorem[Bhatia–Davis 方差界][若概率空间上的随机变量几乎处处满足 $m <= X <= M$，则
$ "Var"(X) <= (M - bb(E) X)(bb(E) X - m), $
取等当且仅当 $X$ 几乎处处只取 $m, M$ 两值。]

由此得到 Popoviciu 界 $"Var"(X) <= (M-m)^2/4$，以及 $[0,1]$ 上的平方变异系数界 $(1-bb(E)P)/(bb(E)P)$。两点 Bernoulli 分布使这些界同时取等，而均匀分布的方差 $1/12$ 严格小于上界。

设 $E$ 为 $d$ 维实内积空间，$mu_(S(E))$ 为单位球面上的均匀测度。坐标边缘分布的密度为 $frac(Gamma(d/2), sqrt(pi) Gamma((d-1)/2)) (1-x^2)^((d-3)/2)$，故线性观测量均值为零，开半球质量为 $1/2$。分部积分把维数提升 2：若 $f in C^1([-1,1])$，则
$ integral_(S(E)) f(lr(chevron.l e, u chevron.r)) lr(chevron.l e, u chevron.r) dif mu_(S(E))(u) = 1/d integral_(S(E')) f'(lr(chevron.l e', w chevron.r)) dif mu_(S(E'))(w). $
平面情形由零阶 Bessel 函数刻画：$J_0(u) = 1/pi integral_0^pi cos(u cos theta) dif theta$，平面球面特征函数即 $J_0(u)$，各向同性球面高斯测度 $cal(N)(0, d^(-1) I_E)$ 的特征函数为 $exp(-u^2/(2d))$。进一步有 $integral_0^infinity (1-J_0(u)^2)/u^2 dif u = 4/pi$，以及 $0<=u<=12/5$ 上的 $J_0(u) <= exp(-u^2/4)$。Haagerup–Nazarov–Podkorytov 泛函 $Phi(s) = s integral_0^infinity (1-abs(J_0(u))^(frac(1, s^2)))/u^2 dif u$ 在 $0<s<=1/sqrt(2)$ 上满足 $Phi(s) >= sqrt(pi)/2$。

#proposition[球面平移矩的凹凸性][令 $g_(v,p,delta)(t) = integral_(S(E)) (norm(v + sqrt(t) u)^2 + delta)^(p/2) dif mu_(S(E))(u)$。当 $p>=2$、$d>=2$ 时，$t mapsto g_(v,p,delta)(t)$ 在 $[0,infinity)$ 上凸；当 $1<=q<=2$、$d>=3$ 时凹。]

#proof[对 $Psi_(p,delta)(x)=(norm(x)^2+delta)^(p/2)$ 计算 Laplace 与双调和算子，再用 Gauss–Green 散度定理作径向求导；双调和算子在 $p>=2$ 时逐点非负，在 $1<=q<=2$、$d>=3$ 时非正。]

正则化矩在 $delta -> 0^+$ 时逐点收敛到精确的球面平移矩。定量版本中，当 $2<=p<=4$ 时有 $g''_(v,p,delta)(u) >= beta_(p,d) (norm(v)^2 + delta + d/(d+4) u)^((p-4)/2)$，其中 $beta_(p,d)=p(p-2)(p+d-2)(p+d-4)/(4d(d+2))$。对 $q>=0$，积分 $integral_(S(E)) norm(v + sqrt(t) u)^q dif mu_(S(E))(u)$ 不小于 $norm(v)^q$，且对 $norm(v)$ 与 $t$ 双单调。

#theorem[球面–高斯比较][设 $d>=2$，$(X_i)$ 相互独立，每个 $X_i$ 服从单位球面均匀律或各向同性球面高斯律。则对 $p>=2$，把每个求和项换成独立的各向同性球面高斯向量后，和的 $L^p$ 范数不减。]

#proof[先用维数提升的分部积分比较球面与高斯两种分布的单步情形，再由独立性逐项替换。]

对 $1<=q<=2$、$d>=3$，反向替换使 $L^q$ 范数不减，由此得到常数 $77/100$ 的普适下 Khinchin 不等式及其纯球面版本。一维时两个等权的独立均匀向量退化为 Rademacher 情形，说明维数假设必要。另一条路线是系数向量的成对平均：保持平方和不变而把两个系数向中间挪动时，径向 $p$ 阶矩在 $p>=2$、$d>=2$ 时单调，故它是系数的 Schur 凹函数；$1<=q<=2$、$d>=3$ 时则为 Schur 凸函数。

== 蒙特卡洛估计与马尔可夫链抽样

设 $mu$ 为参考测度，$p$ 与 $q$ 是关于 $mu$ 的密度，分别给出目标分布与提议分布。重要性抽样从提议分布抽取样本，再用似然比加权以逼近目标积分。

#definition[重要性抽样估计量][
逐点估计量为 $hat(ell)(x) = f(x) p(x) / q(x)$；$N$ 样本的蒙特卡洛估计量为
$ hat(mu)_N = 1/N sum_(k=1)^N f(Z_k) p(Z_k) / q(Z_k) $。
]

#theorem[无偏性与方差阶][
设 $P = p dif mu$，$Q = q dif mu$，且 $f(x) p(x) != 0$ 蕴含 $q(x) > 0$（$mu$-几乎处处）。若 $Z_1, dots, Z_N$ 相互独立且服从 $Q$，则 $hat(mu)_N$ 是 $integral f dif P$ 的无偏估计，其方差为单样本估计量方差的 $1/N$；一般地，只要 $P$ 关于 $Q$ 绝对连续，就有换元公式 $integral f (dif P)/(dif Q) dif Q = integral f dif P$。
]

#proof[无偏性由 Radon–Nikodym 换元给出，方差阶由独立性和二阶矩恒等式 $integral (f p)^2 / q dif mu$ 给出。]

二阶矩恒等式配合 Cauchy–Schwarz 不等式给出下界 $integral (f p)^2 / q dif mu >= (integral f dif P)^2$，而取最优密度 $q^star = f p / Z_f$ 时估计量方差为零。相应地，最小化关于最优分布 $P^star$ 的 Kullback–Leibler 散度等价于最大化加权对数似然 $integral f p log q dif mu$，这正是交叉熵方法；有限样本下，分类情形的极大似然解是权重在各精英类别上的归一化比例，指数速率情形的解为 $sum_k w_k / sum_k w_k tau_k$，联合族与稀有事件条件情形类似。

样本平均近似考虑有限决策集上的经验最优化。

#theorem[样本平均近似][
设 $F : X times Xi -> RR$ 为场景成本，$D subset X$ 为非空有限决策集，$\xi_1, dots, \xi_N$ 独立同分布，经验目标为 $hat(v)_N(x) = 1/N sum_(i=1)^N F(x, xi_i)$，$hat(v)_N^star = min_(x in D) hat(v)_N(x)$。若各 $F(x, xi_i)$ 可积，则 $hat(v)_N(x)$ 逐点无偏且方差为 $sigma^2(x) / N$，最优值有向下的偏差 $bb(E) hat(v)_N^star <= min_(x in D) bb(E) F(x, xi)$；若方差一致有界，则 $hat(v)_N^star$ 依概率收敛到真最优值，在独立同分布乘积测度下该收敛几乎必然成立，且经验最优解集最终落入真最优解集。
]

#proof[逐点无偏性与方差来自独立性与二阶矩计算；向下偏差来自有限个随机变量最小值的期望不超过期望的最小值；收敛由逐点 Chebyshev 估计、最小值算子的 Lipschitz 稳定性与有限决策集上的 Borel–Cantelli 论证给出。]

对有限总体，在所有 $k$ 元子集上平均子样本均值恰等于总体均值，两阶段追索成本同样如此。在估计量改进方面，两个平方可积估计量的仿射组合仍无偏，其方差是权重的二次式，最优权重为 $("Var"(Y) - "Cov"(X, Y)) / "Var"(X - Y)$，相应的最小方差有显式表达式，经验代入形式给出同样的结论。

精确抽样部分基于接受–拒绝原理。若 $M > 0$ 且 $|D(x)| <= M$ 几乎处处，则从提议测度与 $cal(U)(0, M)$ 的乘积中抽取 $(x, r)$ 并接受 $r <= |D(x)|$ 的样本，其分布恰为 $|D|$ 关于提议测度的归一化密度测度，全局接受率为 $M^(-1) integral |D| dif nu$。对标准正态密度，$Z$ 层 Ziggurat 分割对每个 $Z >= 2$ 都存在，各层面积相等，逐层密度的逐点伸缩和等于 $e^(-x^2/2) / (2 A)$，故条件化后的单步输出精确服从标准正态分布；Marsaglia 尾部的接受概率为 $r e^(r^2/2) sqrt(2 pi) Q(r)$，其输出精确服从截断于 $(r, infinity)$ 的标准正态分布，附加独立公平符号即得对称尾部。

#definition[Metropolis–Hastings 转移核][
设 $Theta$ 为可测状态空间，$pi$ 为未归一化目标密度，$q(theta, theta')$ 为提议密度。接受概率为 $alpha(theta, theta') = min(1, (pi(theta') q(theta', theta)) / (pi(theta) q(theta, theta')))$，其中约定退化情形取 $1$；转移核由提议核与接受概率按接受–拒绝规则给出，即以概率 $alpha$ 接受提议，否则留在原状态。
]

#theorem[细致平衡与遍历性][
设参考测度 $nu$ 为 $sigma$-有限，$pi$ 与 $q$ 可测且 $q$ 关于 $nu$ 归一化。则上述转移核是马尔可夫核，关于 $nu$ 上密度为 $pi$ 的测度满足细致平衡，因而保持该测度及其归一化；若 $pi$ 与 $q$ 处处严格为正，则从任意初始分布出发，链的边缘分布依总变差收敛到归一化目标分布，对零均值观测量有等价的 $L^2$ 遍历性。
]

#proof[接受通量 $pi(theta) q(theta, theta') alpha(theta, theta')$ 关于交换 $theta$ 与 $theta'$ 对称，由此得细致平衡；遍历性由自伴压缩算子的谱论证以及正密度下转移律的绝对连续控制得到。]

这一框架涵盖多种变体：两阶段延迟接受先用便宜的替代密度筛选提议，第二阶段只涉及细密密度与替代密度的交叉比；预条件 Crank–Nicolson 提议在 $|beta| <= 1$ 时关于高斯先验可逆；以对称正定质量矩阵做单步蛙跳的哈密顿蒙特卡洛核恰等于预条件 MALA 核；分块 Metropolis-within-Gibbs 扫描与多块 pCN 扫描保持相应的 Gibbs 后验不变。对高斯随机游走，接受率等于 $2 Phi(-|a|/2)$，纵向二阶矩函数严格递减，故最优步长由唯一的临界点给出。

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

== 范数次高斯随机向量与最优停止

设 $(Omega, cal(F), P)$ 为概率空间，$E$ 为赋范加法交换群。范数次高斯性只通过范数刻画随机向量的尾部行为。

#definition[范数次高斯随机向量][
设 $sigma > 0$。称随机向量 $X : Omega -> E$ 在测度 $P$ 下以参数 $sigma$ 为范数次高斯的，如果函数 $omega mapsto op("exp")(norm(X omega)^2 / sigma^2)$ 关于 $P$ 可积，并且
$ integral op("exp")( norm(X omega)^2 / sigma^2 ) dif P <= op("exp")(1). $
]

由于被积函数处处不小于 $1$，支撑这种随机向量的测度必为有限测度。该性质在几乎处处相等以及分布相同（要求余定义域上范数可测）时保持不变；取负或增大参数均不破坏它，以非零实数 $c$ 伸缩则把参数变为 $abs(c) sigma$；零向量对任意正参数都满足，常值随机向量一般不满足。若 $X$ 以参数 $sigma$ 为范数次高斯，则 $norm(X)$ 与 $norm(X)^2$ 可积，几乎处处强可测时 $X in L^2(P)$，且对每个 $lambda <= 1/sigma$ 有
$ bb(E) lr([ norm(X)^2 op("exp")(lambda norm(X)) ]) <= 9 sigma^2. $
特别地，$norm(X)^2$ 具有指数尾：对每个 $t > 0$，
$ P lr(( norm(X)^2 >= t )) <= op("exp")(1) op("exp")(- t / sigma^2). $

#theorem[独立和的无维集中][
设 $H$ 为可分实 Hilbert 空间，$(X_i)_(i in s)$ 为非空有限族相互独立、几乎处处强可测、均值为零且以参数 $sigma$ 为范数次高斯的随机向量。则对每个 $0 <= lambda <= 1/sigma$，和 $sum_(i in s) X_i$ 的范数的指数矩有限，并且其超过 $t$ 的概率被与空间维数无关的量控制。经验平均的相应高概率偏差界在 $d$ 维欧氏空间中带有显式因子 $op("log")(2 d / delta)$。
]

#proof[
光滑指数势 $Phi_lambda(x) = op("exp")(sqrt(1 + lambda^2 norm(x)^2))$ 满足二阶 Taylor 型不等式；对单个零均值向量取期望得到单步界，再对独立族归纳，最后由 Markov 不等式并对 $lambda$ 作优化得到尾界。
]

均值零与相互独立两个假设都不可去：取常值随机变量虽相互独立且次高斯，但均值非零时任何形如 $sqrt(n^(-1) op("log")(2 / delta))$ 的偏差量级均告失效；取同一 Rademacher 变量的恒同拷贝则破坏相互独立性。

#theorem[Bruss 奇数定理][
设 $I_1, dots, I_n$ 为相互独立的示性随机变量，$p_j = P(I_j = 1) < 1$，并记奇数 $r_j = p_j / (1 - p_j)$。令 $s$ 为满足 $sum_(j >= l) r_j >= 1$ 的最大下标 $l$（若不存在则取 $s = 1$）。从时刻 $s$ 起在第一次出现 $I_j = 1$ 时停止（若始终不出现则在 $n$ 停止），所得规则在所有取值于 $1, dots, n$ 的停止时中使“停在最后一个 $1$ 上”的概率最大，其值为
$ (product_(j >= s) (1 - p_j)) sum_(j >= s) r_j. $
]

#proof[
由独立性可算出阈值规则的获胜概率；对任意可容许规则按时间向后归纳，比较“在该时刻停止”与“继续”的条件获胜概率，阈值 $s$ 正是两者相等的分界。
]

离散时间的一般框架由 Snell 包络给出。

#definition[有限时域 Snell 包络][
设 $(cal(F)_k)_(k <= N)$ 为离散时间滤子，$(Z_k)_(k <= N)$ 为适应且可积的实值收益过程。有限时域 Snell 包络 $U$ 由向后动态规划定义：
$ U_N = Z_N, quad U_k = op("max") lr(( Z_k, bb(E)[U_(k+1) | cal(F)_k] )) quad (k < N). $
]

#theorem[Snell 包络的最优性][
设 $n <= N$，并令 $tau_n^*$ 为 $[n, N]$ 中使 $U_k <= Z_k$ 成立的最小时刻。则 $tau_n^*$ 是取值于 $[n, N]$ 的停止时，且对任意此类停止时 $tau$ 有
$ bb(E)[Z_tau | cal(F)_n] <= U_n quad "a.e." $
而 $tau_n^*$ 使左端取到最大。此外 $U$ 是控制 $Z$ 的最小超鞅，并且 $bb(E)[Z_(tau_n^*)] = bb(E)[U_n]$。
]

#proof[
向后归纳给出 $U$ 的一步超鞅不等式以及它对 $Z$ 的控制；任何控制 $Z$ 的超鞅必在 $[0, N]$ 上几乎处处控制 $U$，于是可选抽样给出上界，而 $tau_n^*$ 恰好停在包络与收益相等的时刻。
]

#theorem[独立同分布先知不等式][
设 $X_0, dots, X_(n-1)$ 为非负、可积、相互独立且同分布的随机变量。则存在取值于 $0, dots, n-1$ 的停止时 $tau$，使
$ bb(E)[X_tau] >= frac(149, 200) bb(E) lr([ op("max")_(j < n) X_j ]). $
阈值可显式给出：由分布的分位数构成，其分位水平来自幂级联 $z_n = 1$ 与
$ z_(k-1) = op("max") lr(( 0, ( (n - 1) z_k^(n / (n - 1)) - 51 / 149 ) / n )) $
的相邻项之比。
]

#proof[
用层蛋糕表示把期望最大值写成 $integral_0^infinity (1 - F(t)^n) dif t$；幂级联的单层核不等式给出动态规划值的下界，分布无原子时由分位数阈值达到该下界，一般情形则借助 Snell 包络与首次最优停止时。
]

连续时间部分以带折扣的布朗运动最优停止为背景。Dayanik–Karatzas 的尺度变换取预解方程 $frac(1, 2) u'' - alpha u = 0$ 的基本解 $phi_alpha(x) = op("exp")(- sqrt(2 alpha) x)$ 与递增解 $psi_alpha$，其比 $F_alpha = psi_alpha / phi_alpha$ 是 $bb(R)$ 到 $(0, infinity)$ 的保序同构；在 $u(x) = phi_alpha(x) W(F_alpha(x))$ 之下，$W$ 为仿射函数当且仅当 $u$ 解预解方程，最优停止由收益函数在尺度坐标下的最大非正凸下函数刻画。对连续适应过程，单侧、两侧以及先上后下的两阶段命中时都是停止时并且几乎必然有限；对滤过的预布朗运动有 $bb(E)[op("exp")(- alpha tau_b)] = op("exp")(- (b - x) sqrt(2 alpha))$，下侧、两侧及带漂移情形的 Laplace 变换与临界指数可积性亦已给出。验证方向上，用紧支撑的 $C^2$ 多项式核 $K(t) = frac(35, 32) op("max")(1 - t^2, 0)^3$ 磨光分段 $C^2$ 的收益函数，结合二次运行成本势的分部积分鞅与连续时间可选抽样，得到只含凹折点的几何布朗运动折扣验证定理；去掉凹折点假设时该结论不再成立。

== 定向渗流、PAC–Bayes 泛化界与抛物型随机偏微分方程

本节讨论定向渗流、PAC–Bayes 泛化不等式与抛物型随机偏微分方程的分析基础。

#definition[定向渗流的格点与事件][设
$ cal(L) = lr(\{ (x, n) in bb(Z) times bb(N) | x + n in 2 bb(Z) \}) $
为旋转的偶时空格点，从 $(x, n)$ 到 $(x plus.minus 1, n + 1)$ 的一步称为定向步。给定开闭配置 $eta$，定向点路径是除起点外所经点均开的定向步序列，$z$ 的前向簇 $C(z)$ 由从 $z$ 可达的点组成。在参数为 $p$ 的齐次 Bernoulli 乘积测度下，记 $tilde(theta)(p)$ 为 $C(0, 0)$ 无限的概率，临界概率 $tilde(p)_c$ 为使 $tilde(theta)(p) = 0$ 的 $p$ 的上确界。对有限区域 $R$，竖直穿越事件 $cal(C)_v (R)$ 指存在落在 $R$ 内、自最下到最上时间层的定向点路径，水平穿越事件 $cal(C)_h^(plus.minus) (R)$ 类似定义。]

格点 $cal(L)$ 通过 $(a, b) mapsto (a - b, a + b)$ 与第一象限对应，两者的存活概率满足 $theta_(op)(p) = p tilde(theta)(p)$，故临界概率相同，且 $1/2 <= tilde(p)_c < 1$。穿越事件递增且在有限区域时柱可测，其概率在时空平移下不变，空间反射互换左右穿越。

#theorem[临界盒穿越与带缺陷的键渗流][存在 $epsilon in (0, 1/2]$，使得在临界参数 $tilde(p)_c$ 下，一族尺寸趋于无穷、底宽与高度成固定比例的平行四边形盒 $R$ 满足
$ bb(P)(cal(C)_v (R)) >= epsilon, quad bb(P)(cal(C)_h^(plus.minus) (R)) >= epsilon. $
逐点不小于临界参数的点密度剖面给出同样的下界。又存在 $c in (0, 1)$，使对 $p >= 1 - c$ 与 $theta in (0, c]$，在各时间层独立服从几何分布的缺陷环境 $zeta$ 下，从原点出发的定向键渗流以正的淬火概率存活。]

#proof[盒穿越下界由临界点处的重整化拼接得到，对偶性联系竖直与水平穿越。带缺陷的结论先在无缺陷环境中建立严格正的存活概率，再借助缺陷的独立性与几何尾的指数衰减把它吸收进 $p$ 接近 $1$ 的余量。]

两处条件都不可省：若 $p < 1/2$，则对任意缺陷环境淬火存活概率为零；若 $p$ 严格低于临界值，则 $n times 3n$ 盒的竖直穿越概率随 $n$ 衰减。

设 $cal(H)$ 为假设空间，带先验概率测度 $P$；损失 $L : cal(H) times alpha -> [0, 1]$ 联合可测，样本 $z_1, dots, z_N$ 独立同分布。Donsker–Varadhan 变分公式给出 $bb(E)_Q f <= op("KL")(Q, P) + log bb(E)_P exp(f)$，与损失的指数矩上界结合即得下述不等式。

#theorem[PAC–Bayes 泛化不等式][对任意 $lambda > 0$ 与 $delta in (0, 1]$，以至少 $1 - delta$ 的概率，对 $cal(H)$ 上一切概率测度 $Q$ 同时有
$ bb(E)_Q bb(E)_z [L(h, z)] <= 1/N sum_(i=1)^N bb(E)_Q [L(h, z_i)] + (op("KL")(Q, P) + log(1/delta))/(lambda N) + lambda/(8 N). $
其变体包括以相对熵 $op("kl")(hat(R), R)$ 控制泛化间隙的 Maurer 界（要求 $N >= 8$），以及用凸比较函数 $Phi_a (p) = -log(1 - p(1 - exp(-a)))/a$ 表述的 Catoni 界。]

#proof[先对固定后验用指数矩的 Markov 不等式与变分公式得到所述概率的界，再经外测度延拓使其对一切后验同时成立；Maurer 界与 Catoni 界分别来自二项相对熵的矩母函数上界与凸比较函数的 Galois 对应。]

Maurer 凸支配引理是共同工具：独立同分布、取值于 $[0, 1]$、均值为 $p$ 的 $X_1, dots, X_m$ 对 $[0, 1]^m$ 上的连续凸函数 $f$ 满足 $bb(E) f(X_1, dots, X_m) <= bb(E) f(B_1, dots, B_m)$，$B_i$ 为参数 $p$ 的 Bernoulli 变量；取 $f$ 为指数型相对熵函数得 $bb(E) exp(m op("kl")(bar(X) parallel p)) <= 2 sqrt(m)$，$m = 1$ 时等号成立。

#proposition[样本二次型的下尾集中][设 $X_1, dots, X_n$ 独立同分布，取值于 $bb(R)^d$，四阶矩有限，并且对一切方向满足 $bb(E) lr(chevron.l X_1, v chevron.r)^4 <= c (bb(E) lr(chevron.l X_1, v chevron.r)^2)^2$。则存在只依赖 $c$ 的常数 $C, k > 0$，使经验二次型低于其期望的 $1 - eta$ 倍的概率被 $C exp(-k eta^2 n)$ 控制，且对方向一致。半正定矩阵二次型与秩一外积的经验平均有依赖秩 $min(n, d)$ 的版本。]

#proof[对截断后的对称化方向平方用高斯 PAC–Bayes 变分界，再对截断阈值作层蛋糕积分；秩一情形先作到 $min(n, d)$ 维子空间的等距约化，再对 Rademacher 和应用尾界。]

指数阶最优：由两个尖峰向量支撑的分布说明下尾概率不能以更好的常数改进。

#definition[Dalang 谱条件][设 $mu$ 为 $s$-有限谱测度，$psi : E -> bb(R)$ 为非负可测的耗散符号。有限时域的抛物谱能量为
$ cal(D)_(mu, psi)(t) = integral_0^t integral_E exp(-2 psi(xi) r) dif mu(xi) dif r, $
预解谱积分为 $cal(R)_(mu, psi) = integral_E (1 + psi(xi))^(-1) dif mu(xi)$；称 $(mu, psi)$ 满足 Dalang 条件，若 $cal(R)_(mu, psi) < infinity$。]

该条件与 $cal(D)_(mu, psi)(t) < infinity$ 等价（$t > 0$）。对一维线性随机热方程，Green 函数的点态方差有精确值 $integral_0^t integral_(bb(R)) G_(t-r)(x - z)^2 dif z dif r = sqrt(t/(2 pi))$，空间增量能量满足一致界 $integral_0^t integral_(bb(R)) (G_(t-r)(x - z) - G_(t-r)(y - z))^2 dif z dif r <= 9/(4 sqrt(2 pi)) abs(x - y)$，时间增量能量有显式闭式；代入中心化高斯增量的 Kolmogorov 判据即得样本轨道的正则性。白噪声的维数二分性体现为 $d = 1$ 与 $d >= 2$ 的差别。

#theorem[弱奇异温和解与抛物 Anderson 间歇性][设 $E$ 为完备实赋范空间，$cal(M)$ 为 $C([0, T], E)$ 上奇异指数 $gamma in [0, 1)$、Lipschitz 常数为 $L$ 的弱奇异抛物 Volterra 型温和算子，即
$ norm(cal(M) u (t) - cal(M) v (t)) <= L integral_0^t (t - r)^(-gamma) norm(u(r) - v(r)) dif r. $
则 $cal(M)$ 有唯一不动点 $u^* in C([0, T], E)$。又设 $m$ 为更新方程 $m(t) = c + kappa integral_0^t m(r)/sqrt(8 pi (t - r)) dif r$（$c, kappa >= 0$，$t >= 0$）的非负连续解，则 $m(t) >= c exp(kappa^2 t/8)$，且对每个 $beta > kappa^2/8$ 有 $m(t) <= C_beta exp(beta t)$。]

#proof[Bielecki 指数重标度 $u mapsto e^(-beta t) u(t)$ 把温和算子变成压缩映射，压缩常数被 $L beta^(gamma - 1) Gamma(1 - gamma)$ 控制，取 $beta$ 充分大即得唯一不动点。间歇性下界由核恒等式 $integral_s^t (8 pi (t - r))^(-1/2) (8 pi (r - s))^(-1/2) dif r = 1/8$ 的两步 Volterra 迭代给出，上界由反向迭代得到。]

其余工具可概括如下。热核的 Laplace 演算给出逐点控制 $abs(Delta K_t (x)) <= C_d t^(-1) K_(2 t)(x)$、空间 Fourier 变换 $cal(F)(Delta K_t)(xi) = -4 pi^2 norm(xi)^2 exp(-4 pi^2 t norm(xi)^2)$，以及相应截断算子的 $L^2$ 范数不超过 $4$。Bessel 势核由热核从属公式定义，非负、偶且 $L^1$ 质量为 $1$，其卷积算子在每个 $L^p$ 上是压缩；实值 Bessel 势空间与 $L^2$ 等距同构，并在 $2 s > op("dim") E$ 时连续嵌入 $C_0(E)$。概率方面，柱状 Wiener 积分满足 Itô 等距，连续鞅的 Burkholder–Davis–Gundy 不等式与可选停止成立，Walsh 积分具有 $L^2$ 等距、矩估计与独立白噪声族的解耦引理。

== 布尔配置空间上的关联不等式与渗流相变

设 $I$ 为指标集，配置空间 $lr(\{0,1\})^I$ 赋予乘积 $sigma$-代数。给定参数组 $p = (p_i)_(i in I)$，Bernoulli 乘积测度 $bb(P)_p$ 使各坐标独立地以概率 $p_i$ 取值 $1$。事件称为递增的，如果它对坐标逐点增大封闭。对坐标 $i$，记 $sigma_i A$ 为把该坐标置为 $1$ 后属于 $A$、置为 $0$ 后不属于 $A$ 的配置所成的事件，其概率称为 $i$ 对 $A$ 的影响。乘积测度在任意指标集上满足有限修正零一律：对单坐标翻转不变的可测事件，概率只能是 $0$ 或 $1$。以保序耦合比较参数组可得随机单调性：若 $p <= q$，则递增可积函数在 $bb(P)_q$ 下的期望不小于在 $bb(P)_p$ 下的期望。

#definition[键渗流的簇与临界概率][设 $G = (V, E)$ 为简单图，$bb(P)_(G,p)$ 为 $E$ 上参数为 $p$ 的齐次 Bernoulli 乘积测度。开子图 $G_omega$ 的连通分支称为开簇，$C_omega(v)$ 表示含 $v$ 的开簇。定义两点连通函数 $tau_(G,p)(u,v) = bb(P)_(G,p)(u arrow.l.r.double v)$，易感度 $chi_(G,p)(v) = sum_(u in V) tau_(G,p)(v,u)$，局部渗流概率 $theta_G(p,v) = bb(P)_(G,p)(abs(C_omega(v)) = infinity)$，以及临界概率 $p_c(G,v) = sup lr(\{ q in [0,1] | theta_G(q,v) = 0 \})$。对顶点配置作同样的构造即得点渗流。]

#theorem[Harris–FKG 与 van den Berg–Kesten 不等式][设 $I$ 可数，$A, B$ 为可测递增事件。则
$ bb(P)_p(A) bb(P)_p(B) <= bb(P)_p(A inter B) $。
若以 $A op("disj") B$ 表示 $A$ 与 $B$ 各有一组互不相交的坐标充当证据这一事件，则在有限指标集上
$ bb(P)_p(A op("disj") B) <= bb(P)_p(A) bb(P)_p(B) $，
且同一不等式对任意有限族事件归纳成立。]
#proof[前一不等式先在有限指标集上对单调函数建立函数形式，再由单调极限推广到可数情形；后一不等式按证据的极小坐标集分解事件，并对固定的证据对条件化后使用乘积测度的独立性。]

#theorem[Margulis–Russo 公式][设 $I$ 有限，$A$ 为递增事件，$Phi_A$ 为其多重线性多项式延拓。则
$ frac(partial Phi_A, partial x_i)(p) = bb(P)_p(sigma_i A) $，
特别地在齐次参数下 $ frac(d, dif p) bb(P)_p(A) = sum_(i in I) bb(P)_p(sigma_i A) $。]
#proof[沿第 $i$ 个坐标方向求导时，$Phi_A$ 的导数恰为条件于其余坐标的示性函数之差；再利用关键集与单坐标事件的独立性即得结论。]

由总影响与方差的对数 Sobolev 不等式可得：在有限集上带传递群作用的不变递增事件，其概率在 $1/2$ 附近的窗口宽度至多为 $O(1/log_2 abs(I))$ 量级，即所谓锐阈值现象。

#theorem[相变二分与亚临界指数衰减][设 $G$ 为可数连通图。临界概率与顶点无关，并等于使 $theta_G(p) > 0$ 的参数之下确界；存在无穷开簇这一事件在有限邻域条件下的概率只能是 $0$ 或 $1$。若每个顶点的邻域大小不超过 $Delta >= 2$ 且 $(Delta - 1) p < 1$，则
$ tau_(G,p)(u,v) <= frac(Delta, Delta - 1) ((Delta - 1) p)^(op("dist")_G(u,v)) $，
从而易感度有限且 $theta_G(p,v) = 0$，故 $ frac(1, Delta - 1) <= p_c(G) $。]
#proof[Simon–Lieb 割不等式把两点连通性沿一个顶点割分解；局部有限性保证长度为 $n$ 的自回避路径至多 $Delta (Delta - 1)^(n-1)$ 条，每条路径全开的概率为 $p^n$，对 $n$ 求和即得。]

#theorem[平面双性与 Kesten 定理][对方格 $bb(Z)^2$ 有 $p_c(bb(Z)^2) = 1/2$；对 $d >= 2$ 有 $ frac(1, 2d - 1) <= p_c(bb(Z)^d) <= 1/2 $。当 $p in [1/2, 1]$ 时 $ theta_(bb(Z)^2)(p,x) >= 2p - 1 $。]
#proof[平面键对偶把参数 $p$ 的构型保测地映为参数 $1-p$ 的对偶构型，$n times (n-1)$ 矩形上的原对偶穿越互补性给出 $p = 1/2$ 处的穿越概率下界与临界单臂下界；把它与 Duminil-Copin–Tassion 锐度不等式结合，即得 $p > 1/2$ 时渗流概率的均值场下界。Peierls 围道计数给出另一条较粗的上界 $p_c(bb(Z)^2) <= 7/8$。]

上述框架还可容纳非独立情形：最大度不超过 $Delta$ 的图上条件 $G$-依赖的布尔场，在 $p < 1$ 时可被阈值 $((1 - max(p, 1/2))/2)^(Delta+1)$ 之上的 Bernoulli 乘积场随机控制。在局部有限、连通且拟传递的图上，锐度不等式给出亚临界的指数衰减与超临界的均值场下界；平移遍历性与三岔点计数表明 $bb(Z)^d$（$d >= 2$）上无穷开簇几乎必然唯一，超临界有限簇的体积具有一致的次 Weibull 尾界。随机图过程与键渗流之间存在精确的二项耦合，由此得到命中时的分离不等式与渗流匹配引理；而超临界随机子图中线性长圈的出现问题，仍以猜想的形式表述。

== 泊松点过程：配置空间、积分分部与行列式点过程

#definition[泊松随机测度][设 $(X, cal(X))$ 为可测空间，$Lambda$ 为其上的 $sigma$-有限测度。强度为 $Lambda$ 的泊松随机测度是取值于 $X$ 上测度的随机元 $N$，使得对每个满足 $Lambda(B) < infinity$ 的可测集 $B$，计数 $N(B)$ 服从参数为 $Lambda(B)$ 的泊松分布，且可数个互不相交可测集上的计数相互独立。]

当 $X$ 是恰当度量 Borel 空间时，局部有限的整数值简单配置组成配置空间，它本身是标准 Borel 空间，取窗、删点、插点与拼接均联合可测。把强度为 $z nu$ 的泊松律沿“测度变为配置”的映射推前，得到泊松配置测度；限制到有界 Borel 窗得到窗配置测度，它在有限个互不相交的窗上分解为乘积律。在欧氏空间中，半开立方体给出 $[-n, n]^d$ 的格点剖分；配置律的平移不变性等价于其计数测度律的平移不变性，因此强度为右不变无原子测度的泊松配置测度是平稳的，而有限强度的平稳配置律在任一可测集上的平均点数等于强度与该集体积之积。

#lemma[Slivnyak–Mecke 公式][设 $N$ 为强度 $Lambda$ 的泊松随机测度。若 $u : X times cal(M)(X) -> bb(R)$ 联合可测，且 $(x, omega) |-> u(x, N(omega) + delta_x)$ 关于 $Lambda times P$ 可积，则几乎必然有 $ integral u(x, N) dif N = integral u(x, N + delta_x) dif Lambda $；其 $m$ 元约化形式在配置空间上同样成立。]

对可测泛函 $F$ 记加一点差分 $D_x F(mu) = F(mu + delta_x) - F(mu)$，并定义补偿散度 $delta(u)(mu) = integral u(x, mu) dif mu - integral u(x, mu + delta_x) dif Lambda$。分部积分恒等式把 $F$ 与散度之积的期望化为差分与 $u$ 之积的期望，而散度的均值为零。由此得到泊松 $L^2$-Poincaré 不等式：若 $F(N) in L^2(P)$，则 $ op("Var")[F(N)] <= integral integral D_x F(N)^2 dif P dif Lambda $，且对线性泛函等号成立。若 $F(N)$ 几乎必然等于某散度，则它与方差为 $sigma^2$ 的中心高斯变量的 $1$-Wasserstein 距离不超过 $frac(sqrt(2), pi) slash sigma$ 乘以 $D_x F$ 的 $L^2$ 范数，常数是精确的。Harris–FKG 不等式断言 $L^2$ 中两个可测单调泛函的协方差非负。

#theorem[条件化定理][设 $B$ 可测且 $0 < Lambda(B) < infinity$。在事件 $N(B) = n$ 上，$N$ 限制到 $B$ 的条件律等于 $n$ 个独立同分布随机点的经验测度，这些点的共同分布为 $Lambda$ 在 $B$ 上的归一化。若 $Lambda$ 在 $B$ 上无原子，则该限制几乎必然是简单测度。]

#proof[将 $B$ 剖分为小可测集，写出计数向量的多项分布，再令剖分加细。]

特别地，$B$ 的可测子集上的计数在 $N(B) = n$ 条件下服从二项分布，对有限可测剖分则得到多项分布。对可测势 $g$ 作指数倾斜后，$N$ 仍是泊松随机测度，强度变为 $exp(-g) Lambda$；取 $g$ 为可测集 $A$ 的无穷示性函数即是在 $N(A) = 0$ 上条件化，强度变为 $Lambda$ 在 $A$ 的补集上的限制。Kingman 判据表明，可测函数 $f$ 几乎必然关于 $N$ 可积，当且仅当 $min(abs(f), 1)$ 关于 $Lambda$ 可积；在此条件下 Laplace–Fourier 泛函与特征泛函都有显式表达式，Campbell 一阶矩公式在紧区间与紧矩形上成立。

称随机测度 $M$ 在可测集 $B$ 处数刚性，若 $M(B)$ 几乎必然是 $M$ 在 $B$ 的补集上限制的可测函数。Ghosh–Peres 的线性统计量判据指出，若非负可测函数列沿 $M$ 逼近 $B$ 的示性函数，则 $M$ 在 $B$ 处数刚性；对实轴上几乎必然趋于正无穷的随机点列，其 Laplace 迹二阶矩有界且协方差趋于零时，$M$ 在所有有界可测集上数刚性，而方差趋于零的情形自动满足这些条件。随机平移的半格点是数刚性的，单位强度的泊松随机测度在 $[0, 1]$ 上则不是。

有限随机测度律在窗 $W$ 上的相对熵在窗扩大时单调不减，窗互不相交且相应限制在两个律下均独立时它可相加；沿窗列除以参考测度取上极限得到比相对熵，对重标度的泊松律有精确闭式。指数更新过程在计数等于 $k$ 的条件下，前 $k$ 个间隔时间在闭单纯形上均匀分布，该单纯形的体积为 $t^k slash k!$。矩阵指数表示 $(nu, G_0, G_1)$ 的 $k$ 重间隔联合密度为 $nu exp(G_0 t_1) G_1 dots.c exp(G_0 t_k) G_1 bold(1)$；$G_1$ 逐元非负且 $G_0$ 为 Metzler 矩阵时得到马尔可夫到达过程，所有联合密度非负时得到有理到达过程，前者总是后者。

最后考虑行列式点过程。局部连续、厄米、半正定且为压缩的核 $K$ 称为 Mercer 压缩核；它在 $L^2(mu; bb(C))$ 上诱导正压缩积分算子，对角线在 $mu$ 的支集上取非负实值，并满足逐点 Cauchy–Schwarz 不等式。若非负有界 Borel 权 $phi$ 满足 $integral phi(x) "Re" K(x, x) dif mu < infinity$，则夹心算子 $sqrt(phi) K sqrt(phi)$ 是迹类算子，其 Fredholm 行列式等于由核级数定义的 Plemelj–Fredholm 行列式。

#theorem[行列式点过程的存在唯一性][设 $(X, mu)$ 为恰当度量 Borel 测度空间，$K$ 为其上的 Mercer 压缩核。存在唯一的概率律集中在局部有限的简单整数值测度上，使得对每个有界支集上的非负有界 Borel 函数 $h$，其概率生成泛函的期望等于 $op("det")(1 - sqrt(h) K sqrt(h))$。]

#proof[用紧集列穷尽 $X$，在每个紧集上取有限秩 Mercer 逼近并构造相应的行列式点过程，再由局部有限测度的相对紧性与概率生成泛函的稠密性取极限。]
#context metadata(counter(page).get().first()) <pages>
