== 共识优化的基准、软最小与 Laplace 原理

先给出共识优化中常用的非凸基准。

#definition[基准函数与多峰包络][
一维 Rastrigin 坐标剖面为 $r(t)=t^2-10 cos(2 pi t)$，它在 $t=0$ 取得最小值 $-10$，光滑而非凸，并且在 $(1/2,3/2)$ 内存在次优局部极小点。其 $d$ 维归一化形式
$ R(x)=frac(1,d) sum_(i=1)^d r(x_i), quad x in bb(R)^d, d>=1 $
在原点取得唯一全局最小值 $-10$，同样光滑而非凸。Ackley 函数
$ A(x)=-20 exp(-0.2 sqrt(frac(sum_(i=1)^d x_i^2, d)))-exp(frac(sum_(i=1)^d cos(2 pi x_i), d))+20+e $
非负，在原点取全局最小值 $0$，连续但在原点不可微，且非凸。

若 $F:bb(R)^d-> bb(R)$ 为基准函数，$\{bar x_k\}_{k in I}$ 为有限中心集，则多峰最小包络定义为
$ F_M(x)=min_(k in I) F(x-bar x_k). $
当 $F$ 仅在原点取得唯一全局最小值时，$F_M$ 的全局极小点恰为这些中心。
]

在粒子系统中，Gibbs--Boltzmann 权重把低温极限转化为对极小值粒子的选择。

#definition[经验与平均场软最小点][
对 $N$ 个粒子 $x_1,dots.h,x_N$ 与逆温度 $beta$，置
$ w_k(beta)=frac(exp(-beta f(x_k)), sum_(j=1)^N exp(-beta f(x_j))), quad m_beta(x)=sum_(k=1)^N w_k(beta) x_k. $
它位于粒子凸包内；当所有粒子重合时保持不变，且当 $beta -> +infinity$ 时收敛到经验极小值粒子的均匀重心。对有限测度 $rho$，平均场版本为
$ m_beta(f,rho)=frac(integral exp(-beta f(x)) x dif rho, integral exp(-beta f(x)) dif rho). $
]

平均场软最小点在目标满足相应正则性条件、初始分布支撑于极小点附近且具有有限四阶矩时，随 $beta -> +infinity$ 集中于全局极小点。离散粒子层面的共识优化沿朝向该软最小点的漂移与依赖于状态的乘性噪声演化；显式 Euler--Maruyama 格式保持常配置与单粒子驻定，其有限步更新连续，且尾概率只由初始分布与高斯噪声的乘积律决定。结合离散、传播混沌与平均场优化三类误差的马尔可夫估计，可得到高概率收敛界。

对可测集 $S$、测度 $mu$ 与目标 $E$，引入局部 Gibbs 配分函数和局部化共识重心。

#definition[局部 Gibbs 配分与共识重心][
对浓度参数 $alpha$，定义
$ Z_alpha(mu,S,E)=integral_S exp(-alpha E(x)) dif mu, quad c_alpha(mu,S,E)=frac(1, Z_alpha(mu,S,E)) integral_S exp(-alpha E(x)) x dif mu. $
权重 $exp(-alpha E)$ 恒正；目标平移只把配分函数乘上 $exp(-alpha c)$，而 $c_alpha$ 保持不变。因此计算时可用对数配分函数稳定化。
]

#theorem[局部拉普拉斯原理][
设 $mu(S)<infinity$，$m<=E(x)$ 对所有 $x in S$ 成立，且每个下水平集 $lr(\{x in S | E(x)<m+epsilon\})$ 具有正 $mu$-测度。则
$ lim_(alpha -> infinity) -frac(1,alpha) log Z_alpha(mu,S,E)=m. $
若进一步 $S$ 有紧闭包且 $E$ 在 $S$ 上由唯一点 $x^star$ 取得最小值，在通常的正则性与正质量条件下，局部化共识重心 $c_alpha$ 收敛到 $x^star$。
]

#proof[
关键是把积分分成最小层附近与其余部分。由 $E>=m$ 得 $Z_alpha<=exp(-alpha m)mu(S)$；而在正测度下水平集上有 $E<m+epsilon$，故 $Z_alpha>=exp(-alpha(m+epsilon))mu(lr(\{E<m+epsilon\}))$。取负对数并除以 $alpha$，再令 $epsilon -> 0$，即得极限。重心情形中，远离极小点的质量同样按指数速度消失，剩余质量向唯一极小点集中，故加权平均收敛到 $x^star$。
]

最后考察用于衡量粒子云扩散的加权协方差。

#definition[加权经验协方差][
对有限族 $x_i$ 与权重 $w_i$，加权均值和居中协方差为
$ bar x_w=sum_i w_i x_i, quad Sigma_w=sum_i w_i (x_i-bar x_w)(x_i-bar x_w)^T. $
它总对称；若 $w_i>=0$，则半正定，且 $op("tr") Sigma_w=sum_i w_i norm(x_i-bar x_w)^2$。当 $sum_i w_i=1$ 时，对任意参考点 $c$ 有平行轴恒等式
$ norm(bar x_w-c)^2+op("tr") Sigma_w=sum_i w_i norm(x_i-c)^2. $
取 Gibbs--Boltzmann 权重即得经验协方差 $Sigma_beta$；其对称半正定平方根 $Sigma_beta^(1/2)$ 满足 $norm(Sigma_beta^(1/2))_F^2=op("tr") Sigma_beta$。
]

#theorem[Gibbs--Boltzmann 集中][
若所有粒子位于半径 $R$ 的闭球内，存在粒子目标值不高于 $q_0$，而位于半径 $r$ 球外的粒子目标值均不低于 $q_1$，且 $q_1>q_0$，则在逆温度 $beta>=0$ 下，落在球外的总权重以及 $norm(Sigma_beta^(1/2))_F^2$ 的超额部分均按 $exp(-beta(q_1-q_0))$ 指数衰减；经验软最小点的偏差也受同一尺度控制。
]

#proof[
将 softmax 权重逐项比较：球外权重与目标值不高于 $q_0$ 的粒子权重之比至多为常数乘 $exp(-beta(q_1-q_0))$。协方差平方根的范数用球内半径 $r$ 与球外半径 $R$ 的加权和估计，代入该指数界即得结论。
]
