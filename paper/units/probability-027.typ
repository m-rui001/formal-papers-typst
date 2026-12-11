== 鞅差阵列与独立和的指数集中不等式

设 $(Omega, cal(F), P)$ 为概率空间，$(cal(F)_k)_(k in bb(N))$ 为递增的子 $sigma$-代数族。称 $(d_k)$ 为鞅差序列，若每个 $d_k$ 可积、关于 $cal(F)_k$ 可测且 $bb(E)[d_k | cal(F)_k] = 0$；称 $(xi_k)$ 为可预测权重，若每个 $xi_k$ 关于 $cal(F)_(k-1)$ 可测。记加权和 $S_(k,n) = sum_(j=k)^(n-1) xi_j d_j$。

设 $bb(E)[exp(epsilon abs(d_m)) | cal(F)_m] <= C$，$abs(xi_m) <= A_m$，$sum_(m=k)^(n-1) A_m <= gamma_1$，$A_m <= gamma_2 w$，并令
$ c = min(frac(epsilon^2, 4 C gamma_1 gamma_2), frac(epsilon, 4 gamma_2)) $。

#theorem[两段式指数鞅阵列不等式][
在上述条件下，对任意 $B in cal(F)_k$ 与 $delta > 0$，事件 $B inter lr(\{ omega : delta < abs(S_(k,n)(omega)) \})$ 的概率不超过 $P(B)$ 乘以两段式指数因子：在 $delta <= C gamma_1 / epsilon$ 的次高斯区域取 $c$ 中的二次项，一般情形取线性项。
]
#proof[对 $abs(r) <= epsilon$ 用 Taylor 余项界 $exp(r x) <= 1 + r x + frac(r^2, epsilon^2) exp(epsilon abs(x))$ 得到一步条件指数矩界，再对步数归纳并作 Markov 截断。]

相应的生存估计是：若 $B_0$ 为初始事件，$B_(j+1) = B_j inter E_j$，且 $P(B_j inter E_j^c) <= u_j P(B_j)$，其中 $u_j >= 0$、$sum_(j=0)^infinity u_j < infinity$，则 $P(B_0 inter inter.big_j E_j) >= (1 - sum_j u_j) P(B_0)$。

独立和的无维 Hilbert 空间情形由偶次幂双曲级数的二阶微分方程控制。设 $H$ 为实 Hilbert 空间。

#theorem[Pinelis 无维 Hoeffding 不等式][
设 $(X_i)_(i in s)$ 为相互独立、中心化、可积的 $H$-值随机向量，几乎处处 $norm(X_i) <= D_i$ 且 $sum_(i in s) D_i^2 > 0$。则对任意 $t >= 0$，
$ P lr(\{ omega : t < norm(sum_(i in s) X_i (omega)) \}) <= 2 exp(- frac(t^2, 2 sum_(i in s) D_i^2)) $。
]
#proof[对 $tau mapsto op("cosh")(c norm(u + tau v))$ 求二阶导得到单步确定性界，对零均值随机向量取期望得 $bb(E)[op("cosh")(c norm(u + X))] <= exp(c^2 D^2/2) op("cosh")(c norm(u))$，再对独立和归纳。]

Efron–Stein 型估计给出矩层面的界。设 $(alpha_i, mu_i)$ 为有限族概率测度，$f$ 为乘积空间上的可测函数，$x^(i,y)$ 表示把第 $i$ 个坐标换成 $y$，记
$ V_+(x) = sum_i integral (max(f(x) - f(x^(i,y)), 0))^2 dif mu_i(y) $，并令 $kappa = frac(exp(1/2), 2 (exp(1/2) - 1)) <= 2$。

#theorem[矩 Efron–Stein 不等式][
设 $q >= 2$，随机向量 $X$ 的各坐标独立，$f$ 可测且 $f(X) in L^q$，$h = max(f(X) - bb(E)[f(X)], 0)$。则
$ norm(h)_q <= sqrt(2 kappa q) norm(sqrt(V_+(X)))_q $。
若各坐标差有界 $abs(f(x) - f(x^(i,y))) <= c_i$，则 $norm(f(X) - bb(E)[f(X)])_q <= sqrt(2 kappa q) sqrt(sum_i c_i^2)$，即 McDiarmid 矩不等式，其中 $sqrt(q)$ 的因子不可去掉。
]
#proof[对幂熵建立两因子及有限乘积的张量化不等式，再沿 Efron–Stein 的归纳格式把熵增量控制为条件方差和 $V_+$。]

最后考虑由 Poincaré 不等式导出的集中性。设 $mu$ 满足常数为 $C$ 的 Poincaré 不等式。

#theorem[Poincaré 型次 gamma 集中][
设 $f$ 光滑且 $norm(f') <= K$。则 $f - integral f dif mu$ 具有参数为 $(C K^2, sqrt(C) K / 2)$ 的双侧次 gamma 矩母函数；特别地对 $t >= 0$，
$ mu lr(\{ x : t <= f(x) - integral f dif mu \}) <= exp(- frac(t^2, 2 C K^2 + sqrt(C) K t)) $。
Lipschitz 情形以及高斯、两点 Bernoulli 测度的特例由此得到。
]
#proof[由 Bobkov–Ledoux 的二进递推 $op("mgf")(t) <= (1 - C K^2 t^2/4)^(-1) op("mgf")(t/2)^2$ 迭代并用几何级数控制乘积。]

其余的独立和不等式可以概括如下。Kolmogorov 的下尾不等式给出反向的次高斯界，其指数由总方差 $sum_i bb(E)[xi_i^2]$ 控制。对 $m_0$-依赖的坐标族，按模 $m_0 + 1$ 的剩余类分成 $m_0 + 1$ 个独立子族，次高斯参数为 $c$ 时有 $P(abs(sum_q w_q X_q) >= t) <= 2 exp(- frac(t^2, 2 (m_0+1) c sum_q w_q^2))$。Einmahl–Mason 的首次越界分解给出独立、中心化、有界变量的极大部分和的两尾 Bernstein 界，离散时间鞅的 Bernstein 极大不等式则把方差换成可预测的方差包络。

取值于 $[0, 1]$ 的独立变量满足 $bb(E)[exp(t sum_i X_i)] <= exp(m (exp t - 1))$，其中 $m = sum_i bb(E)[X_i]$，从而上尾由 Bennett 率控制并松弛为 $exp(- m delta^2/(2 + 2 delta/3))$；同一组界对负相关的 $\{0, 1\}$ 值变量成立，均匀抽取固定大小子集所得的指示变量族即为其例。矩阵情形由 Lieb 凹性给出特征值上下尾的 Bennett 型与二次型界，以杠杆分数抽样的行子采样矩阵则给出夹在 $1 - epsilon$ 与 $1 + epsilon$ 之间的 Loewner 夹逼。Mendelson–Pajor 不等式控制独立同分布有界随机向量的经验协方差算子范数偏差。Molloy–Reed 版 Talagrand 不等式适用于具有坐标有界差且各阈值可由少数坐标认证的函数。不支撑在任何真仿射超平面上的独立同分布随机向量，其归一化和的小球概率至多为 $C n^(-1/2)$ 量级；Harper 的正态逼近给出复随机变量线性组合的实部最大值与高斯向量之间的定量距离。

在分布鲁棒框架下，固定均值 $mu$ 与平均绝对偏差 $d$ 的非负分布族非空当且仅当 $0 <= d < 2 mu$；对 $t > mu$，其上尾概率不超过 $d / (2 (t - mu))$，并由两点分布取到等号。条件化于 $(-infinity, t)$ 的截断使闭区间上尾概率单调下降，由此得到单侧 Cantelli 型集中界。

指数平方 Orlicz 条件 $bb(E)[exp(X^2)] <= 2$ 给出尖锐的次高斯方差代理 $log 2$，证明把偶次 Taylor 系数之差按相邻二次型拆分并逐项验证判别式非负。乘积 Laplace 测度上，修正对数 Sobolev 不等式的张量化给出 Ledoux 的两层指数集中。二项分布上尾的 Penrose 型界配合 $sum_n exp(- c n^delta) < infinity$ 给出 Borel–Cantelli 型的几乎必然标度结论。

Rademacher 对称化给出实内积空间中的正交恒等式与 $0 < p <= 2$ 时的 $ell_2 <= ell_p$ 比较，由此得到小批量样本均值的 $p$ 阶有界中心矩界 $bb(E) norm(frac(1,b) sum_(i < b) g(omega_i) - m) <= 2 sigma / b^(1 - 1/p)$。独立穿越时刻的加权嵌套指标部分和满足 $L^2$ 与 $L^4$ 极大不等式。KMT 型树耦合的第一阶段把均值零、方差一且具有指数矩的分布截断为有界核与高斯替换的混合。
