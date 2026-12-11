== 局部布朗伊藤积分、多维 Girsanov 定理与多维伊藤公式

设 $(Omega, cal(F), P)$ 为概率空间，$cal(F) = (cal(F)_t)_(t >= 0)$ 为原始滤流，既不要求右连续，也不要求零集完备化，$W$ 为关于该滤流的滤波布朗运动。局部化的出发点只是平方能量沿样本路径的有限性。

#definition[局部布朗可积与局部伊藤积分][
称强可料过程 $H$ 局部布朗可积，若对 $P$-几乎处处的 $omega$，平方能量
$ integral_0^T H_s(omega)^2 dif s $
对每个 $T > 0$ 有限。此时存在强可料、样本路径 $P$-几乎必然连续的过程，它是关于 $(cal(F), P)$ 的局部鞅，并在每个停时截断处与平方可积的伊藤积分一致；这样的过程称为 $H$ 的局部伊藤积分，记作 $integral_0^t H_s dif W_s$。
]

局部布朗可积性对停时截断与作差封闭，乘以强可料的几乎必然连续过程也保持不变。构造的关键是能量击中局部化：对任意 $c > 0$ 存在停时 $sigma$，使停后的平方能量在每个有限时段上不超过 $c$，由此得到严格正的局部化序列。半直线上的累积积分与累积平方能量积分都保持强可料性，因而上述构造无需滤流的右连续性。

#lemma[停时相容性与路径局部性][
设 $H$ 局部布朗可积，$tau$ 为停时。则
$ integral_0^(t and tau) H_s dif W_s = lr(( integral_0^t H_s dif W_s ))_(t and tau) $
在 $P$-几乎必然意义下同时对所有 $t$ 成立；若沿某条样本路径 $H_s(omega) = 0$ 在 $(0, t]$ 上几乎处处成立，则积分在该时刻取零。积分对被积过程可加、对常数齐次，并在几乎处处相等的被积过程之间不变；把驱动布朗运动换成不可区分的滤波布朗运动也不改变积分。特别地，
$ integral_0^t W_s dif W_s = (W_t^2 - t) / 2 $。
]
#proof[在二进右连续停时逼近下，截断后的过程落入平方可积情形，结论由平方可积伊藤积分的相应恒等式沿局部化序列传递；路径局部性则由积分对被积过程几乎处处相等的不变性得到。]

现转向多维情形。设 $(B^k)_(k in kappa)$ 为有限族相互独立的滤波布朗运动，$sigma^k$ 局部布朗可积，记
$ M_t = sum_(k in kappa) integral_0^t sigma_s^k dif B_s^k $。
沿任意网格趋于零的分割序列，二次变差和依概率收敛到 $sum_k integral_0^t (sigma_s^k)^2 dif s$，而由不同坐标驱动的两个积分之间的协变差和依概率收敛到零；抽取子列后，可同时得到有限族连续半鞅的路径二次变差与交叉变差。这些事实是一切链式法则的输入。

#theorem[有限维 $C^2$ 伊藤公式][
设 $E$ 为有限维实赋范空间，$X$ 为 $E$-值连续布朗伊藤过程，
$ X_t = X_0 + sum_(k in kappa) integral_0^t sigma_s^k dif B_s^k + integral_0^t b_s dif s $，
其中 $sigma^k$ 局部布朗可积，$b$ 沿样本路径局部可积。设 $F : E -> bb(R)$ 二阶连续可微。则对每个 $T > 0$，$P$-几乎必然地对所有 $t <= T$ 有
$ F(X_t) = F(X_0) + sum_(k in kappa) integral_0^t D F(X_s)(sigma_s^k) dif B_s^k + integral_0^t lr(( D F(X_s)(b_s) + 1/2 sum_(k in kappa) D^2 F(X_s)(sigma_s^k, sigma_s^k) )) dif s $。
若 $F$ 只在开集 $U subset E$ 上二阶连续可微，而 $X$ 的样本路径几乎必然始终留在 $U$ 内，则同一恒等式在 $U$ 上成立。
]
#proof[在紧球上取二阶 Taylor 余项的一致估计，沿二进分割展开，并以依概率收敛的二次变差与交叉变差控制二阶项；被积过程中出现的 $X_s$ 以可料的左采样正则化代替，由此得到局部可积性并取极限。]

允许 $F$ 显含时间时，需要时空正则性：时间变量一次可微且时间导数与空间变量联合连续，空间变量二阶连续可微。

#theorem[时空 $C^(1,2)$ 伊藤公式][
在上述假设下，对所有 $t <= T$ 几乎必然有
$ F(t, X_t) = F(0, X_0) + integral_0^t frac(partial F, partial t)(s, X_s) dif s + sum_(k in kappa) integral_0^t D_x F(s, X_s)(sigma_s^k) dif B_s^k + integral_0^t lr(( D_x F(s, X_s)(b_s) + 1/2 sum_(k in kappa) D_x^2 F(s, X_s)(sigma_s^k, sigma_s^k) )) dif s $。
]
#proof[先对空间变量作 Taylor 展开，再把时间增量写成积分，余项由同一组二次变差估计控制。]

上述公式的确定性路径版本沿共同分割族成立，此时二次变差与交叉变差取路径意义下的值。由同一框架还得到乘积公式、单驱动下的相关二维公式（其交叉项为 $sigma^X sigma^Y dif s$，不可略去）、任意 $p > 0$ 的连续时间 Burkholder–Davis–Gundy 估计，以及多通道 Doléans–Dade 指数所满足的线性随机微分方程。

最后考虑测度变换。设 $A_t = sum_(k in kappa) integral_0^t (H_s^k)^2 dif s$ 为漂移族 $H = (H^k)_(k in kappa)$ 的累积二次变差。

#theorem[多维 Girsanov 定理][
设各 $H^k$ 局部布朗可积，且 $exp(A_T / 2)$ 在坐标 Wiener 测度 $bb(P)$ 下可积。则多维随机指数
$ cal(E)(H dot.op B)_t = product_(k in kappa) cal(E)(H^k dot.op B^k)_t $
在 $[0, T]$ 上是真鞅，在终端处取期望 $1$；由密度 $cal(E)(H dot.op B)_T$ 定义的测度 $bb(Q)$ 是概率测度。在 $bb(Q)$ 下，
$ W_t^(H, k) = B_t^k - integral_0^(t and T) H_s^k dif s $
构成相互独立的滤波布朗运动族，其联合增量的特征函数与独立性同 Wiener 测度下的情形一致，且沿坐标漂移路径的推前测度仍为 Wiener 测度。
]
#proof[先对有界漂移证明指数过程属于一切有限阶 $L^p$ 并由此得到真鞅性质；一般情形按比例缩放 $r H$、$r in (0, 1)$ 作子临界逼近，再由局部鞅的 Fatou 型引理取极限。]

#corollary[相对熵与 Pinsker 不等式][
若 $A_T$ 在 $bb(Q)$ 下可积，则 $bb(Q)$ 相对于 $bb(P)$ 的相对熵等于 $bb(E)_(bb(Q))[A_T] / 2$；并且对任意可测路径事件 $S$，
$ 4 (bb(Q)(S) - bb(P)(S))^2 <= bb(E)_(bb(Q))[A_T] $。
]

对确定性漂移，密度化为 Cameron–Martin 公式；常值漂移时相对熵即为 $T sum_k (c^k)^2 / 2$。
