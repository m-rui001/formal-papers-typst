== 边界自由 Gamma 核、Fejér 谱估计与次序统计量 L 估计

设 $g_(a,b)(y) = y^(a-1) e^(-y/b) / (b^a Gamma(a))$（$y>0$）为形状参数 $a>0$、尺度参数 $b>0$ 的 Gamma 密度。其各阶矩是精确的：$integral y^n g_(a,b)(y) dif y = Gamma(a+n)/Gamma(a) b^n$，从而均值为 $a b$、方差为 $a b^2$、三阶中心矩为 $2 a b^3$。

#definition[Chen 核与 $L^p$ 归一化][对设计点 $x >= 0$ 与带宽 $h > 0$，令 $K(x,h,y) = g_(x/h+1,h)(y)$；对 $p>0$ 令 $B(p,x,h) = p^(-(p x/h+1)) h^(1-p) Gamma(p x/h+1) / Gamma(x/h+1)^p$。]

在边界 $x=0$ 处 $K(0,h,y) = h^(-1) e^(-y/h)$，故核不受支撑边界影响；其均值为 $x+h$，围绕 $x$ 的一阶与二阶中心矩分别为 $h$ 与 $(x+2h)h$。逐点恒等式 $K(x,h,y)^p = B(p,x,h) g_(p x/h+1,h/p)(y)$ 把核的 $p$ 次幂化归为另一个 Gamma 密度，于是对可积的 $g$ 有 $integral g(y) K(x,h,y)^p dif y = B(p,x,h) integral g(y) g_(p x/h+1,h/p)(y) dif y$。

#theorem[Gamma 核的内点渐近][设 $p>0$、$x>0$，则 $lim_(h -> 0^+) h^((p-1)/2) B(p,x,h) = p^(-1/2) (2 pi x)^((1-p)/2)$。又 $K(x,h,dot)$ 在 $y=x$ 处取最大值，且对任意 $x_0>0$、$h_0>0$ 存在 $C>0$，使 $K(x,h,y) <= C / sqrt(x h)$ 对一切 $x >= x_0$、$0<h<=h_0$ 成立。]

#proof[记 $S(z) = sqrt(2 pi) e^(-z) z^(z+1/2) / Gamma(z+1)$，则 $abs(log S(z)) <= 2/z$ 且 $S(z) -> 1$。将 $h^((p-1)/2) B(p,x,h)$ 写成若干 $S$ 因子之积即得极限；峰值处 $K(x,h,x) = S(x/h)/sqrt(2 pi x h)$，包络由 $S$ 的有界性得到。]

在加法单位圆 $bb(T) = bb(R)/bb(Z)$ 上，Bartlett 滞后权与 Fejér 核定义如下。

#definition[Bartlett 权与 Fejér 核][对 $N in bb(N)$，令 $w_N(k) = (1-abs(k)/N)_+$，$F_N(t) = N^(-1) abs(sum_(m=0)^(N-1) e_m(t))^2$。对有限指标集 $d$ 与带宽组 $N : d -> bb(N)$，在环面 $bb(T)^d$ 上令 $cal(w)_N(k) = product_(i in d) w_(N_i)(k_i)$，$cal(F)_N(x) = product_(i in d) F_(N_i)(x_i)$。]

$w_N$ 的支撑为 $abs(k)<N$，且 $N w_N(k)$ 恰是滞后为 $k$ 的有序指标对的数目。$F_N$ 的 Fourier 系数恰为 $w_N$，它是前 $N$ 个 Dirichlet 核的算术平均，并在 $sin(pi t) != 0$ 时有闭式 $F_N(t) = (sin(N pi t)/sin(pi t))^2 / N$；其总质量为 $1$，满足 Jordan 界 $F_N(x) <= (4 N norm(x)^2)^(-1)$，且 $integral F_N(x) norm(x)^alpha dif x <= (3-2alpha)/(2(1-alpha)) N^(-alpha)$（$0<alpha<1$）。多维情形逐坐标相乘：$cal(F)_N$ 的 Fourier 系数为 $cal(w)_N$，各坐标带宽为正时它给出概率测度，否则该测度为零。欧氏情形中，连续 Bartlett 窗 $w_T(xi) = (1-abs(xi)/T)_+$ 是中心方波的自卷积，其 Fourier 变换为 $T "sinc"^2(pi T x)$；张量积版本满足 Bochner 反演且表示测度唯一，而矩形方波本身不是正定的。

#theorem[Fejér–Cesàro 逼近与谱估计][设 $E$ 为实 Banach 空间，$f : bb(T)^d -> E$ 连续，各坐标带宽均为正。则卷积 $cal(F)_N * f$ 保持非负与上确界范数，并在各 $N_i -> infinity$ 时一致收敛于 $f$；若 $f$ 满足坐标方向的 $alpha$-Hölder 条件，则偏差由 $L$、$sum_(i in d) N_i^(-alpha)$ 与仅依赖于 $alpha$ 的常数控制。对协方差为 $gamma$ 的二阶平稳随机场，若 $gamma$ 由 Haar 可积的谱密度 $f$ 表示，则周期图的期望等于 $cal(F)_N * f$，因而一致渐近无偏。]

#proof[一维分数阶矩界逐坐标相乘给出 Hölder 偏差界；一致收敛由 $L^1$ 尾部集中与连续性得到；周期图的期望公式则由经验自协方差的 Bartlett 期望公式与卷积的 Fourier 乘子恒等式给出。]

高斯白噪声模型为 $lr(chevron.l Y, phi chevron.r) = lr(chevron.l f, phi chevron.r) + sigma integral_0^1 phi(t) dif W_t$，$phi in L^2[0,1]$。对 $L^2[0,1]$ 的任一 Hilbert 基 $(psi_k)$，坐标 $lr(chevron.l Y, psi_k chevron.r)$ 相互独立且服从 $N(lr(chevron.l f, psi_k chevron.r), sigma^2)$，并可由前 $K$ 个坐标在均方意义下逼近，截断误差的平方期望有精确表达式。一般地，$G = m + sum_k sqrt(lambda_k) Z_k psi_k$ 是可分 Hilbert 空间上的 Karhunen–Loève 级数，其坐标相互独立，$bb(E) norm(G-m)^2 = sum_k lambda_k$，线性泛函间的协方差由迹类 Mercer 算子给出。

#theorem[Sobolev 椭球的零一律][设 $Theta(beta,R) = lr(\{ g : sum_k lr(chevron.l psi_k, g chevron.r)^2 (k+1)^(2 beta) <= R^2 \})$。若 $sum_k (k+1)^(2 beta) lambda_k = infinity$，则中心化过程 $G$ 赋给每个有限半径的 $Theta(beta,R)$ 零测度；特别地，当 $lambda_k$ 与 $(k+1)^(-1-2alpha)$ 同阶且 $alpha <= beta$ 时此结论成立。]

#proof[若该级数发散，则几乎处处的样本的加权系数平方和超过任意 $R^2$；亚 Gamma 集中不等式则给出有限模截断的尾界。]

相应的极小极大调和和 $sum_k (k+1)^(-1-2alpha) / (1+M (k+1)^(-1-2alpha))$ 与 $M^(-(2alpha)/(1+2alpha))$ 同阶。

设 $mu$ 为 $bb(R)$ 上的概率测度，$F_mu^(-1)$ 为其分位数函数。$m$ 次独立抽样中第 $j$ 个次序统计量的期望为 $T_(j,m)(mu) = integral_0^1 F_mu^(-1)(u) dif B_(j,m-j+1)(u)$，其中 $B_(j,m-j+1)$ 为 Beta 分布。样本量为 $n$ 时，权 $omega_(j,m,n)(i) = I_(j,m-j+1)((i+1)/n) - I_(j,m-j+1)(i/n)$（$I$ 为正则化不完全 Beta 函数）非负且和为 $1$，而 $hat(T)_(j,m)(x) = sum_(i<n) x_((i)) omega_(j,m,n)(i)$ 等于 $T_(j,m)$ 作用于经验测度。该估计量对正仿射变换等变、关于样本置换不变，并满足 $hat(T)_(j,m)(-x) = -hat(T)_(m+1-j,m)(x)$ 与 $hat(T)_(j,m)(x) <= hat(T)_(j+1,m)(x)$；$m=1$ 时它退化为样本均值，对 $j$ 取平均亦得样本均值。均匀分布给出 $j/(m+1)$，指数分布给出调和和 $sum_(k=m-j+1)^m 1/k$，对数逻辑斯蒂分布给出 $j/(m-j)$。

#theorem[L 估计量的强数定律][设 $X_1, X_2, dots$ 独立同分布，公共律为 $mu$，$1 <= j <= m$。若 $mu$ 的右尾与左尾满足有限均值或分数阶矩条件（后者可由属于 Fréchet 最大或最小吸引域导出），则 $T_(j,m)(mu)$ 有定义，且 $hat(T)_(j,m)(X_1, dots, X_n) -> T_(j,m)(mu)$ 几乎必然成立。]

#proof[分位数函数关于 Beta 测度的可积性把问题化为经验测度向 $T_(j,m)$ 的收敛，重尾情形由左右尾的分数阶矩估计控制。]
