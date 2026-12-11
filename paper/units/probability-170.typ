== 逐轨道随机积分、Itô 公式与时滞随机微分方程

设 $X$ 与 $Y$ 是有限区间上的实值轨道，$tau_0 < tau_1 < dots.c < tau_n$ 是其上的一个单调分割。对称协变差和与左端点 Riemann–Itô 和分别定义为
$ sum_(i<n) (X_(tau_(i+1)) - X_(tau_i))(Y_(tau_(i+1)) - Y_(tau_i)) $
与
$ sum_(i<n) g(tau_i)(X_(tau_(i+1)) - X_(tau_i)) $。
二者由离散的乘积伸缩恒等式与平方恒等式互相联系，沿二进一致分割取极限便得到逐轨道积分；其依据是紧区间上二阶 Taylor 余项的一致界与加权振荡和的消失。

#definition[逐轨道二次变差][设 $X$ 与 $V$ 在闭区间上连续，$V$ 为有界变差的累积函数。称 $X$ 沿一列网格趋于零的单调分割族具有逐轨道二次变差 $V$，若对每个连续检验函数 $h$，左加权平方增量和 $sum_i h(tau_i)(X_(tau_(i+1)) - X_(tau_i))^2$ 沿该族收敛到 Stieltjes 积分 $integral h(s) dif V(s)$。]

#theorem[Föllmer 逐轨道 Itô 公式][若 $X$ 沿上述分割族具有逐轨道二次变差 $V$，且 $f$ 二阶连续可微，则左端点和 $sum_i f'(X_(tau_i))(X_(tau_(i+1)) - X_(tau_i))$ 收敛到
$ f(X_b) - f(X_a) - (1/2) integral_a^b f''(X_s) dif V(s) $。]

#proof[将 $f$ 在 $X_(tau_i)$ 处展开到二阶，余项由紧区间上的一致界控制；二次项按定义收敛到 Stieltjes 积分，其余加权振荡和消失。]

连续有界变差轨道的二次变差为零，故有界变差扰动不改变逐轨道二次变差。对标准布朗运动，沿任意确定性网格族有子列几乎必然满足上述条件且 $V(s) = s$；相应的左端点和依概率收敛，预布朗运动情形则有均方精确收敛。

称 $X$ 为连续布朗 Itô 过程，若它适应、几乎必然连续、强可预测，且可写成 $X_t = X_0 + integral_0^t mu_s dif s + integral_0^t sigma_s dif W_s$。这类过程对常数过程、加法以及停时截断封闭。

#theorem[连续 Itô 过程的二阶公式][设 $X$ 为连续布朗 Itô 过程，其轨道几乎必然落在开集 $U$ 中，$F$ 在 $U$ 上二阶连续可微。则 $F(X_t)$ 仍为连续 Itô 过程，且
$ F(X_t) = F(X_0) + integral_0^t (F'(X_s) mu_s + (1/2) F''(X_s) sigma_s^2) dif s + integral_0^t F'(X_s) sigma_s dif W_s $。
对处处二阶连续可微的 $F$ 以及停时截断的过程，结论同样成立。]

#proof[先对扩散系数为有界简单过程的情形直接验证，再用局部化以及同时逼近函数及其一、二阶导数的 Bernstein 多项式逼近过渡到一般情形；多元情形先对多项式归纳，再用张量积逼近。]

对由有限族相互独立的滤子布朗运动驱动的过程，结论依旧成立，二阶项为各坐标扩散平方之和；多元情形写作 Hessian 的二次型，并有无坐标的欧氏表述。乘积公式、平方公式、指数时间乘子以及关于非正漂移的超鞅判据都随之得到。略去 Itô 修正项或混合偏导项会破坏结论，二维 Wiener 空间上的例子表明这些项均不可省。

#theorem[带跳的 Itô–Tanaka 公式][设 $Y$ 为连续布朗 Itô 过程，$xi$ 为适应的左连续局部有界变差过程且 $xi_0 = 0$，$S$ 为有限集，$w$ 一阶连续可微并在 $S$ 之外二阶连续可微。则 $w(Y_t + xi_t)$ 等于 $w(Y_0)$ 加上漂移积分、Itô 积分、二阶项以及沿 $xi$ 的跳跃修正之和；过程在有限集上的二次占有为零。]

#proof[用向后时间平均光滑化左连续轨道，并证明相应的 Riemann–Stieltjes 和收敛；对逐段二阶可微的 $w$ 作紧支集截断逼近，再取右极限以计入跳跃。]

由此得到折现的 Dynkin 型期望恒等式：在漂移与扩散于有限时域上一致有界时，
$ bb(E)[e^(-alpha T) Y_T] - bb(E)[Y_0] = bb(E)[integral_0^T e^(-alpha s)(mu_s - alpha Y_s) dif s] $，
几何布朗运动是漂移与扩散均正比于自身的 Itô 过程。

对相互独立的滤子布朗运动族 $(B^k)_(k in kappa)$ 与被积过程族 $H^k$，多维随机指数为
$ Z_t = product_k exp(integral_0^t H_s^k dif B_s^k - (1/2) sum_k integral_0^t (H_s^k)^2 dif s) $。
它严格为正、几乎必然连续，是局部鞅与非负超鞅；二次变差有界时它是平方可积鞅，且 $bb(E)[Z_T^p] <= exp(p(p-1)M/2)$。

#theorem[多维 Novikov 判据][若
$ bb(E)[exp((1/2) sum_k integral_0^T (H_s^k)^2 dif s)] < infinity $，
则 $bb(E)[Z_T] = 1$，停止在 $T$ 的过程 $t |-> Z_(t and T)$ 为真鞅且一致可积；若该条件对每个有限时域成立，则 $Z$ 为整体鞅。]

#proof[用能量击中时作局部化，再对缩放后的指数族作次临界估计并取极限。]

最后考虑欧氏空间中的时滞随机微分方程：初值历史 $xi$ 给在 $[-tau, 0]$ 上，方程为
$ X_t = xi(0) + integral_0^t b(X_s, X_(s - tau(s))) dif s + sum_k integral_0^t sigma_k(X_s, X_(s - tau(s))) dif B_s^k $，
其中 $tau$ 为非负可测时滞。全局 Lipschitz 条件是指
$ norm(b(x, y) - b(x', y')) <= L (norm(x - x') + norm(y - y')) $，扩散系数同理。

#theorem[时滞方程的适定性][若系数全局 Lipschitz 且一致有界，则对任意初值历史存在强连续解，且解路径唯一。若系数仅局部 Lipschitz 并满足 Khasminskii 线性增长条件
$ 2 chevron.l x, b(x, y) chevron.r + sum_k norm(sigma_k(x, y))^2 <= K (1 + norm(x)^2 + norm(y)^2) $，
则在平方可积的初值历史下仍有全局强解，并满足有限时域的均方矩界。]

#proof[用径向投影把系数截断到闭球上，在球内化为有界全局 Lipschitz 情形并以 Picard 迭代得到存在性；唯一性先在球退出时停止，用 Doob 均方极大不等式与 Grönwall 迭代，再令半径趋于无穷。]

滤波问题中，由观测过程驱动的带零阶势线性抛物型 Zakai 方程在任意有限时域上存在唯一弱解，并由其伴随 Itô 方程的解给出随机 Feynman–Kac 表示；解关于时空联合可测且满足 $L^q$ 矩估计。
