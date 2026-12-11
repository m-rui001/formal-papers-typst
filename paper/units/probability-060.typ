== 双曲正割、无限可分律、混合泊松与次序统计量

双曲正割分布是实直线上的概率测度，其 Lebesgue 密度为 $(pi op("cosh") x)^(-1)$。对自然数 $k$，把 $(0, 1)$ 映到正半轴的映射 $phi(z) = (1/2) op("log") lr(((1 + sqrt(1 - z^2)) / z))$ 给出 beta 分布的半直线像。

#theorem[半直线逆双曲正割的像密度][
设 $Z$ 服从 $op("Beta")(1/2, k + 1/2)$。则 $phi(Z)$ 在正半轴上有密度，其常数因子为 $2^(2k + 3/2) / (pi binom(2k, k))$，其余部分由 $op("cosh") x$、$op("cosh") 2x$ 与 $op("sinh") x$ 的幂次有理组合给出。
]

#proof[写出 $phi$ 的显式反函数并作变量替换。]

概率测度称为无限可分的，如果对每个正整数 $n$ 存在概率测度，其 $n$ 重卷积等于它。这一性质对卷积、卷积幂、可测加法幺半群同态的像、连续线性映射与连续仿射映射的像以及对称化封闭；点质量、复合泊松律、平移的复合泊松律与高斯测度都是无限可分的。

#theorem[零自由性与弱闭性][
设 $E$ 为有限维实内积空间。无限可分概率测度的特征函数在 $E$ 上处处不为零；并且无限可分概率测度族在弱收敛下封闭。
]

#proof[零自由性由卷积根的特征函数取对数并连续延拓得到；弱闭性利用卷积根在紧集上的一致估计。]

对称两点分布 $(1/2) delta_0 + (1/2) delta_1$ 的特征函数在 $pi$ 处为零，因而不无限可分。有限活动的带符号 Lévy–Khintchine 指数在原点无原子时表示唯一；若它给出无限可分律的特征函数，则跳跃测度必非负；一般的带符号表示可写成两个无限可分复合泊松特征函数之商。

零截断泊松律在率 $r > 0$ 时是泊松律在非零自然数上的条件化，在 $r = 0$ 时取 $delta_1$；其概率母函数 $(e^(r z) - 1)/(e^r - 1)$ 对 $r$ 连续。均值函数 $m(r) = r/(1 - e^(-r))$ 在非负半轴上连续、严格递增并趋于无穷，故在均值不小于 $1$ 处有唯一反函数，以均值参数化的二阶矩严格凸。以率参数上的混合测度 $rho$ 混合后，一阶矩与二阶矩为 $E m(Lambda)$ 与 $E[m(Lambda)(Lambda + 1)]$。

#theorem[混合零截断泊松的严格过离散][
设混合测度不是点质量，且 $m(Lambda) in L^2(rho)$。则混合零截断泊松律的方差严格大于具有相同均值的零截断泊松律的方差。
]

#proof[全方差公式把两者方差之差化为 $m(Lambda)$ 的方差；严格凸性表明同均值的零截断泊松律使二阶矩最小。]

零截断的混合泊松律构成混合零截断泊松类的真子类：$delta_1$ 属于后者而不属于前者，$delta_2$ 不属于后者；概率母函数在左半平面的解析延拓若沿实轴趋于负无穷，则该分布不是零截断混合泊松律。若复合泊松律的零截断跳跃律是混合零截断泊松律，则它本身是混合泊松律。

设 $R$ 为交换环，$P$ 为精度矩阵。令 $L_i(X) = sum_j P_(i j) X_j$，升算子为 $R_i(f) = L_i f - partial_i f$。

#definition[相关多元 Hermite 多项式][
设 $P$ 对称。对有限支撑的多元指标 $alpha$，令 $H_alpha(X; P) = (product_i R_i^(alpha_i))(1)$。
]

升算子两两交换当且仅当 $P$ 对称。$H_alpha$ 满足递推 $H_(alpha + e_i) = L_i H_alpha - partial_i H_alpha$ 与和指标公式 $H_(alpha + beta) = sum_(q <= alpha) (-1)^(|q|) binom(alpha, q) H_(alpha - q) partial^q H_beta$；当 $P$ 对称可逆时 $H_alpha$ 非零且总次数恰为 $|alpha|$。对角精度矩阵时多项式分解为单坐标因子之积。

记符号幂为 $abs(x)^a op("sgn") x$。单位球面上的有限测度若在对径映射下不变，称为对称谱测度，并定义谱尺度指数 $sigma_alpha^alpha(theta) = integral abs((chevron.l theta, s chevron.r))^alpha dif Gamma$。多元对称 $alpha$-稳定随机向量由谱测度刻画：每个一维投影都是中心对称的标量 $alpha$-稳定律，尺度为 $(sigma_alpha^alpha(u))^(1/alpha)$；投影的 $q$ 次绝对矩可积当且仅当谱尺度指数为零、$alpha = 2$ 或 $q < alpha$；$alpha > 1$ 时投影与欧氏范数均可积且投影均值为零。对实随机变量定义经验尺度幂 $sigma_Y^alpha = - op("log") op("Re") E e^(i Y)$ 与协变差 $[X, Y] = (E[X op("sgn") Y] sigma_Y^alpha) / E abs(Y)$。

#theorem[谱协变差与经验协变差的一致性][
设 $Z$ 为谱测度是 $Gamma$ 的多元对称 $alpha$-稳定随机向量，$1 < alpha <= 2$。则对任意方向 $u, v$，
$ [chevron.l u, Z chevron.r, chevron.l v, Z chevron.r] = integral chevron.l u, s chevron.r abs((chevron.l v, s chevron.r))^(alpha - 1) op("sgn") chevron.l v, s chevron.r dif Gamma $，
且协变差范数等于 $(sigma_alpha^alpha(u))^(1/alpha)$。
]

#proof[由特征函数关于方向参数的导数恒等式与分数矩表示得到。]

协变差对第一个变元线性，对第二个变元符号幂齐次，并满足 $abs([X, Y]) <= norm(X) norm(Y)^(alpha - 1)$。$alpha = 2$ 时两倍协变差等于协方差；$1 < alpha < 2$ 时两个投影独立当且仅当对 $Gamma$-几乎处处的 $s$ 有 $chevron.l u, s chevron.r chevron.l v, s chevron.r = 0$，此时存在协变差为零但不独立的二维例子。

$n$ 个独立同分布样本的第 $k$ 个次序统计量的密度为 $frac(n!, k! (n - 1 - k)!) F^k (1 - F)^(n - 1 - k) f$。

#theorem[Rényi–Sukhatme 表示与正协方差][
设 $r > 0$，$E_1, dots, E_n$ 独立且服从参数为 $r$ 的指数分布。则样本最大值与调和加权和 $sum_(j=0)^(n-1) E_(j+1)/(j+1)$ 同分布；并且任意两个次序统计量的协方差非负。
]

#proof[二者的分布函数都等于 $(1 - e^(-r x))^n$；协方差的非负性由次序统计量的坐标单调性与重排不等式得到。]

二元样本的最小值与最大值的协方差为 $(E abs(X_0 - X_1))^2 / 4$。排序不增大平方欧氏距离；$L^p$ 随机变量的分位数函数仍属于 $L^p$，单调平方可积函数可被单调有界 Lipschitz 函数在 $L^2$ 中逼近；两个独立样本的经验分位数内积的均方收敛到由分位数函数决定的极限，同分布时为 $(E X^2)^2$。
