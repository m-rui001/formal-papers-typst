== 最优传输中的度量结构、单调耦合与传输射线

度量测度空间之间的同构是一对互为逆的保测等距映射，可取逆、作复合与取恒等；$sqrt(d(x_1, x_2)^2 + d(y_1, y_2)^2)$ 型乘积构造对其是函子式的。

设 $X$ 为可测空间，$cal(G)$ 为一族实值测试函数。积分概率度量为
$ d_(cal(G))(mu, nu) = sup_(f in cal(G)) abs( integral f dif mu - integral f dif nu ) $，
只取对两测度均可积的 $f$。它对称并满足三角不等式。例子有 $1$-Lipschitz 函数类（在紧伪度量空间上给出 $1$-Wasserstein 距离）、全变差类、不超过前两者的 Dudley 有界 Lipschitz 类，以及再生核 Hilbert 空间的单位球。

设每个 $X_i$ 为有限线性序。乘积格上的函数 $f$ 次模，若对任意 $x, y$ 有
$ f(x and y) + f(x or y) <= f(x) + f(y) $，
其中 $x and y$ 与 $x or y$ 为逐坐标的最小值与最大值。

#lemma[乘积格上次模性的成对刻画][$f$ 次模，当且仅当固定除两个坐标以外的其余坐标后，所得的每个二元切片都次模；当每个 $X_i$ 是有限整数区间时，只需检验相邻坐标对。]
#proof[反向对 $x$ 与 $y$ 相差的坐标个数作归纳，每步把一个坐标换成公共值；正向是直接的特例。]

该刻画成对最优：$bb(R)^3$ 上的 $x -> x_1 x_3$ 对相邻坐标对满足次模不等式，却不是次模函数。离散度 $inf_(a in bb(R)) sum_i abs(y_i - a)$ 非负、在下中位数处达到且次模。

#theorem[单调多边缘耦合的唯一性与次模最优性][设 $mu_i$ 为 $X_i$ 上的概率质量函数，$F_i^-(a)$、$F_i(a)$ 分别为严格小于 $a$ 与不超过 $a$ 的累积质量，$I_i(a) = lr([F_i^-(a), F_i(a)))$。则存在唯一的单调多边缘耦合，其支集在乘积序中构成链，由各分位区间之交 $inter.big_i I_i(x_i)$ 的 Lebesgue 测度给出；它使每个次模代价在所有以 $mu_i$ 为边缘的耦合中总代价最小，反之这一极小性刻画次模代价。]
#proof[分位区间两两不交且铺满单位区间，故按其交的测度赋质量即得耦合，链性由区间的全序性保证；前缀公式 $pi(lr(\{ z | z <= x \})) = op("min")_i F_i(x_i)$ 使单调耦合由边缘唯一确定，次模不等式则给出最优性。]

设 $E$ 为赋范空间，$u$ 为 $1$-Lipschitz 势。相异点对 $(x, y)$ 饱和，若 $u(x) - u(y) = d(x, y)$；凸集 $Omega$ 中极大的饱和线段称为传输射线。

#lemma[饱和线段上的梯度][设 $u$ 在凸集 $Omega$ 上 $1$-Lipschitz，$(x, y)$ 为饱和点对。则 $u$ 在线段 $[x, y]$ 上仿射；在其内部且属于 $Omega$ 内部的点处可微，梯度为 $frac(x - y, norm(x - y))$。若可微点同时位于两条饱和线段上，则二者方向一致。]
#proof[沿饱和线段 $u$ 的增量等于弧长，故其上线性；梯度范数不超过 $1$ 而饱和方向的变化率已是 $1$，故梯度为该方向的单位向量。]

前向与后向射线长度都超过 $r$ 的可微点构成内部层；在紧凸集上梯度在该层上是 $4/r$-Lipschitz 的，射线长度上半连续且 Borel 可测，前向长度为零而后向长度为正的端点集是加性 Haar 零集。

半离散情形中，Laguerre 势 $u(x) = op("max")_i lr(chevron.l x, y_i chevron.r) + c_i$ 是凸的分片仿射函数，在闭幂胞 $P_i = lr(\{ x in E | chevron.l x, y_j chevron.r + c_j <= chevron.l x, y_i chevron.r + c_i \})$ 的内部梯度恒为 $y_i$，不同幂胞的交界面在 $y_i$ 两两不同时含于超平面。对正的连续次高斯密度 $f$，梯度映射把 $f dif x$ 推前为 $sum_i M_i delta_(y_i)$，$M_i$ 是 $P_i$ 的质量。

设 $phi$ 为非负半轴上的严格递增双射。称 $phi$ 属于 Matkowski–Minkowski 类，若共轭加法 $(u, v) -> phi(phi^(-1)(u) + phi^(-1)(v))$ 在非负象限上凹。此时对概率测度与非负可测函数 $f_0, f_1$ 有
$ phi^(-1)( integral phi(f_0 + f_1) dif mu ) <= phi^(-1)( integral phi(f_0) dif mu ) + phi^(-1)( integral phi(f_1) dif mu ) $，
二阶连续可微、二阶导数为正且两阶导数之比超可加者属于该类；恒等映射、$x -> x^p$（$p >= 1$）与 $x -> x^2/(x+1)$ 是例子，平方根不是。

在二次 Wasserstein 空间上，凸组合满足 $W_2((1 - t) mu + t nu, mu)^2 <= t W_2(nu, mu)^2$。泛函称为有线性导数，若沿凸混合线段其增量等于 $L$ 关于混合测度的积分；它对和、数乘与差封闭，并满足四点 Schwarz 对称性，与控制无关者可分解为 $l(x, v) + f(m, x)$。

#theorem[有限混合的可识别性][测度族 $cal(A)$ 可识别，若两个由其中两两不同的成分组成的正权重有限凸组合相等，则成分个数相同且成分与权重经指标双射对应。若 $cal(A)$ 中的测度可映为线性无关的实函数，使有限正权混合对应于加权和，则 $cal(A)$ 可识别；特别地，实内积空间上正半定协方差的多元高斯测度构成可识别混合族。]
#proof[把混合等式经该映射化为线性关系即得；高斯情形使用矩母函数 $integral op("exp")(chevron.l t, x chevron.r) dif N(m, S) = op("exp")(chevron.l t, m chevron.r + frac(1, 2) chevron.l t, S t chevron.r)$，不同参数的高斯测度的矩母函数线性无关。]

#definition[Wasserstein–Fisher–Rao 距离][设 $(N, d)$ 为伪度量空间，$delta > 0$。$mu$ 与 $nu$ 的半耦合是 $N times N$ 上的一对测度 $(gamma_0, gamma_1)$，其第一边缘为 $mu$、第二边缘为 $nu$。对控制测度 $gamma$ 令核 $k_delta(u, v) = op("cos")(op("min")(frac(d(u, v), 2 delta), pi))$ 及能量
$ cal(E)_delta(gamma_0, gamma_1) = 4 delta^2 lr(( gamma_0(N) + gamma_1(N) - 2 integral sqrt(frac(d gamma_0, d gamma)) sqrt(frac(d gamma_1, d gamma)) k_delta dif gamma )) $。
该能量与控制测度无关；$delta = 1/2$ 时它是点提升到度量锥后锥距离平方的积分。WFR 距离为 $d_delta(mu, nu) = sqrt(inf_(gamma_0, gamma_1) cal(E)_delta(gamma_0, gamma_1))$，取遍所有半耦合；到零测度的距离为 $2 abs(delta) sqrt(mu(N))$。]

#theorem[WFR 距离的三角不等式][设 $N$ 为第二可数的标准 Borel 伪度量空间，$delta > 0$。则对任意有限测度 $mu$、$nu$、$rho$ 有 $d_delta(mu, rho) <= d_delta(mu, nu) + d_delta(nu, rho)$。]
#proof[$delta = 1/2$ 时能量是度量锥上平方距离的积分，锥距离满足三角不等式；再由 Radon–Nikodym 导数几何平均在推前下的 Cauchy–Schwarz 不等式粘合两段半耦合，一般情形由尺度变换得到。]
