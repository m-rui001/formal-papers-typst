== 高斯二次型的谱矩与次高斯上尾

设 $A in bb(R)^(m times n)$，并记其 Gram 矩阵为 $Sigma = A^"T" A$。全文以 $norm(M)$ 表示矩阵的算子范数，以 $norm(x)_2$ 表示向量的欧氏范数。二次型 $norm(A x)_2^2 = chevron.l x, Sigma x chevron.r$ 的分布由 $Sigma$ 的谱完全决定。

#lemma[Gram 矩阵的谱矩][$Sigma$ 的全部特征值之和等于 $op("tr")(Sigma)$，特征值的上确界范数等于 $norm(Sigma)$。]

#proof[前一等式是迹的谱分解，后一等式由实对称矩阵的谱定理给出。]

因此，二次型的典型大小由迹控制，而单个方向上可能出现的最大涨落由算子范数控制；下面所有尾界都只用这两个量。

独立标准高斯变量的二次—线性型给出全部估计的原型。设 $z_1, dots, z_n$ 相互独立且均服从 $cal(N)(0, 1)$，$alpha_i >= 0$，$beta_i in bb(R)$。

#theorem[高斯二次—线性型的指数矩界][在上述记号下，对一切使指数矩有限的 $s >= 0$，
$ bb(E) exp(s sum_i (alpha_i z_i^2 + beta_i z_i)) $
不超过一个由 $alpha$、$beta$ 与 $s$ 显式给出的有限量；其对数即累积量生成函数，同样有显式上界。多维形式为：若 $z ~ cal(N)(0, I_n)$，$A in bb(R)^(m times n)$，$w in bb(R)^m$，且 $gamma >= 0$ 满足 $2 norm(A^"T" A) gamma < 1$，则
$ bb(E) exp(gamma (norm(A z)_2^2 + chevron.l w, A z chevron.r)) $
有由 $A$、$w$ 与 $gamma$ 显式给出的上界。]

#proof[逐坐标计算高斯积分并对线性项配方，再对权重求和；多维情形经 $Sigma$ 的谱分解归约为一维情形。]

对指数矩作 Markov 估计并优化参数，即得相应的上尾不等式。

#theorem[加权 $chi^2_1$ 与各向同性高斯二次型的上尾][设 $q_i$ 相互独立且服从 $chi^2_1$，$gamma_i >= 0$。则对任意 $t >= 0$，存在由权重向量显式给出的偏差量 $Delta(t)$，使
$ bb(P)[sum_i gamma_i q_i > sum_i gamma_i + Delta(t)] <= e^(-t). $
特别地，若 $X$ 是 $bb(R)^n$ 上中心各向同性的高斯随机向量，$Sigma = A^"T" A$，则对任意 $t >= 0$，
$ bb(P)[norm(A X)_2^2 > op("tr")(Sigma) + Delta(t)] <= e^(-t), $
其中 $Delta(t)$ 只通过 $op("tr")(Sigma)$ 与 $norm(Sigma)$ 依赖于 $A$，因而界与维数无关。]

#proof[前一断言由二次—线性型的指数矩界作 Markov 估计得到；后一断言把 $norm(A X)_2^2$ 按 $Sigma$ 的特征方向分解为独立的加权 $chi^2_1$ 之和。]

将高斯情形推广到矩母函数被高斯控制的随机向量。

#definition[次高斯随机向量][设 $X$ 是取值于 $bb(R)^n$ 的随机向量，$mu in bb(R)^n$，$sigma >= 0$。称 $X$ 具有以 $mu$ 为均值替代、参数为 $sigma$ 的次高斯矩母函数，若对一切 $alpha in bb(R)^n$，
$ bb(E) exp(chevron.l alpha, X - mu chevron.r) <= exp(frac(sigma^2 norm(alpha)_2^2, 2)). $
]

该条件等价于每个方向上的投影 $chevron.l alpha, X chevron.r$ 都是参数为 $sigma norm(alpha)_2$ 的一维次高斯随机变量。

#theorem[次高斯正半定二次型的上尾不等式][设 $X$ 具有参数为 $sigma$、均值替代为 $mu$ 的次高斯矩母函数，$Sigma = A^"T" A$。若 $eta >= 0$ 满足 $2 sigma^2 norm(Sigma) eta < 1$，则 $bb(E) exp(eta norm(A X)_2^2)$ 不超过以 $sigma^2 Sigma$ 为协方差的高斯向量的同一指数矩，并可化为只含 $Sigma$、$mu$、$sigma$ 与 $eta$ 的显式闭式。相应地，对任意 $t >= 0$，
$ bb(P)[norm(A X)_2^2 > op("tr")(Sigma) + Delta(t)] <= e^(-t), $
其中 $Delta(t)$ 由 $op("tr")(Sigma)$、$norm(Sigma)$、$sigma$ 与 $mu$ 显式给出，不依赖于维数。当 $mu = 0$ 且 $sigma = 1$ 时，此界恰为各向同性高斯情形的上尾界。]

#proof[将 $A X$ 沿 $Sigma$ 的特征方向分解，用方向次高斯性把每个坐标的二次指数矩与相应高斯坐标比较，再对 $eta$ 作 Markov 估计并优化参数。]

作为特例，若 $x_1, dots, x_n$ 相互独立、均值为零且几乎必然取值于 $[-1, 1]$（特别地，Rademacher 变量），则相应的二次型上尾界同样成立。

#example[正例与反例][二维各向同性高斯随机向量满足参数为 $1$、均值替代为 $0$ 的次高斯矩母函数条件，而具有单位尺度拉普拉斯分布的随机向量不满足任何有限参数的条件。在 $bb(R)^2$ 上取 $A = I_2$ 时，高斯二次型的上尾不等式在非平凡的偏差范围内成立。]
