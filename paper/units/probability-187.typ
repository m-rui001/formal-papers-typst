== 形状参数不超过 1 时的稳定律吸引域

设 $mu$ 为实直线上的 Borel 概率测度。对 $R > 0$，记
$ m(mu, R) = integral_(abs(x) <= R) x dif mu(x) $
为其截断一阶矩；若恒等函数 $mu$-几乎处处非负，则 $m(mu,R) >= 0$。当 $alpha < 1$ 时，尺度化 $n^(-1/alpha)$ 已足以使部分和稳定，极限定理不需要定心；当 $alpha = 1$ 时，部分和的发散仅是对数级的，其主部恰由截断一阶矩给出，因此必须减去 $n m(mu,n)$ 才能得到非退化的极限。下面先描述这两种情形所涉及的稳定吸引子。

#definition[小形状稳定吸引子][
设 $alpha in (0,1)$，$c > 0$，$abs(beta) <= 1$。记 $s(alpha,c) > 0$ 为由
$ s(alpha,c)^alpha = c / (2 kappa_alpha) $
唯一确定的尺度参数，其中 $kappa_alpha$ 是形状参数为 $alpha$ 的标准稳定律的尾常数；记 $mu_(alpha,beta,c)$ 为形状参数 $alpha$、偏度 $beta$、尺度 $s(alpha,c)$ 的稳定概率测度，其位置参数取为零。
当 $alpha = 1$ 时，尺度为 $s(1,c) = c pi / 2$。此时稳定律采用 $S_0$ 参数化：给定 $S_1$ 位置参数 $l$，相应的 $S_0$ 位置参数为
$ l + (2/pi) beta s(1,c) log s(1,c) $，
并记所得稳定概率测度为 $mu_(1,beta,c,l)$。
]

#theorem[吸引子的性质][
对 $alpha in (0,1)$、$c > 0$ 与 $abs(beta) <= 1$，$mu_(alpha,beta,c)$ 是概率测度，其 $S_1$ 位置参数为零，特征函数由形状参数 $alpha$、偏度 $beta$ 与尺度 $s(alpha,c)$ 的稳定律特征函数显式给出。对 $c > 0$、$abs(beta) <= 1$ 与任意 $l$，$mu_(1,beta,c,l)$ 是概率测度，其 $S_1$ 位置参数恰为 $l$，特征函数由 $alpha = 1$ 的稳定律显式给出，其中含有对数项，这一对数项正是 $S_0$ 参数化与 $S_1$ 参数化相差一个对数位移的原因。
]

#lemma[截断一阶矩的增长与对数增量][
设 $y mu(lr(\{x | x >= y\}))$ 与 $y mu(lr(\{x | x <= -y\}))$ 在 $(0, infinity)$ 上有界。则存在 $M_0, K >= 0$，使得对一切 $R > 0$ 有
$ abs(m(mu,R)) <= M_0 + K op("max")(0, log R) $。
特别地，$m(mu,m)/m -> 0$ 且 $m(mu,m)^2/m -> 0$（$m -> infinity$）。若进一步 $y mu(lr(\{x | x >= y\})) -> c > 0$ 且 $y mu(lr(\{x | x <= -y\})) -> 0$，则对每个 $t != 0$，
$ m(mu, m/abs(t)) - m(mu,m) -> -c log abs(t) $。
]

#proof[
将积分按 $abs(x)$ 的二进制分层求和，每一层贡献一个几何级数，由此得到对数增长界；次线性衰减由对数增长界直接推出。对数增量只需比较两个截断区域上的积分，其差由尾部的正则变化性给出。
]

#theorem[形状参数小于 1 的广义中心极限定理][
设 $alpha in (0,1)$，$c > 0$，且 $mu$ 满足
$ y^alpha mu(lr(\{x | x >= y\})) -> c $，$ y^alpha mu(lr(\{x | x <= -y\})) -> 0 $。
则特征函数在零点有展开
$ (phi_mu(u) - 1)/abs(u)^alpha + s(alpha,c)^alpha (1 - i op("sgn")(u) tan(pi alpha/2)) -> 0 quad (u -> 0) $。
设 $X_k$ 独立同分布且服从 $mu$，则无需任何有限均值假设，
$ n^(-1/alpha) sum_(k<n) X_k $
弱收敛（等价地，依分布收敛）到 $mu_(alpha,1,c)$。左尾占优的情形由反射 $x |-> -x$ 得到，极限为 $mu_(alpha,-1,c)$。
]

#proof[
由单侧幂律尾部作 Abel 变换可得上述特征函数展开。尺度化后的部分和的特征函数是 $phi_mu(u n^(-1/alpha))^n$，展开式表明它趋于 $mu_(alpha,1,c)$ 的特征函数，再应用特征函数收敛定理即得结论。
]

#theorem[形状参数等于 1 的广义中心极限定理][
设 $c > 0$，$y mu(lr(\{x | x >= y\})) -> c$ 且 $y mu(lr(\{x | x <= -y\})) -> 0$，$X_k$ 独立同分布且服从 $mu$。则
$ n^(-1) (sum_(k<n) X_k - n m(mu,n)) $
弱收敛（等价地，依分布收敛）到 $mu_(1,1,c,c(1-gamma))$，其中 $gamma$ 为欧拉常数。若 $X_k$ 几乎处处非负，则改用 $integral op("min")(x,n) dif mu(x)$ 定心时结论仍成立，极限的位置参数相应平移 $-c$。
]

#proof[
截断一阶矩的对数增量给出小频率特征函数展开的主部，它与 $mu_(1,1,c,l)$ 的特征函数在零点附近一致；结合次线性衰减控制定心项的贡献，即得结论。
]

#example[Pareto 律的非空性见证][
对 $alpha > 0$，单位尺度 Pareto 律 $pi_alpha$ 满足 $y^alpha pi_alpha(lr(\{x | x >= y\})) = 1$（$y >= 1$），左尾为零，且恒等函数 $pi_alpha$-几乎处处非负。在 $alpha = 1$ 时有 $m(pi_1,R) = log R$（$R >= 1$）以及 $integral op("min")(x,R) dif pi_1(x) = log R + 1$。
因此，服从 $pi_alpha$ 的独立同分布随机变量在不作定心时经 $n^(-1/alpha)$ 尺度化弱收敛到 $mu_(alpha,1,1)$，尽管恒等函数不可积；在 $alpha = 1$ 时，
$ n^(-1)(sum_(k<n) X_k - n log n) -> mu_(1,1,1,1-gamma) $，
而 $ n^(-1) sum_(k<n) X_k - (log n + 1) -> mu_(1,1,1,-gamma) $。
]
