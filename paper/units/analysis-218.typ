== 正算子极大不等式与均值不等式

设 $(X, mu)$ 为测度空间，记 $L^2 = L^2(X, mu)$。$L^2$ 上的有界线性算子 $T$ 称为保正的，若它保持几乎处处非负性；若对 $0 <= h <= 1$ 几乎处处恒有 $0 <= T h <= 1$，则称 $T$ 为次 Markov 的。保正性保持逐点控制：若 $0 <= H$ 且 $abs(h) <= H$ 几乎处处，则 $abs(T h) <= T H$ 几乎处处；保正的次 Markov 算子在单位球上是 $L^infinity$ 压缩。对自伴的保正算子，两个二次型之差可由 $integral abs(u - v) (T H) dif mu$ 控制。实数上的对称截断 $C_R(u) = op("max")(-R, op("min")(R, u))$ 是 $1$-Lipschitz 压缩，并在 $R > 0$ 时满足尾部估计 $abs(u - C_R(u))^p <= frac(abs(u)^(p + q), R^q)$，其中 $p > 0$，$q >= 0$。

#lemma[正算子的 Cauchy–Schwarz 不等式][设 $E$ 为内积空间，$(D_k)_(k in s)$ 为 $E$ 上一族正算子，且 $sum_(k in s) D_k <= 1$。则对任意向量族 $(h_k)_(k in s)$，
$ norm(sum_(k in s) D_k h_k)^2 <= sum_(k in s) lr(chevron.l D_k h_k, h_k chevron.r) $。
特别地，被 $1$ 控制的正算子是压缩。]

#proof[由 $D_k$ 诱导的半内积满足 Cauchy–Schwarz 不等式；展开左端后逐项应用，再用 $sum_(k in s) D_k <= 1$ 控制交叉项即得。]

#theorem[$L^2$ 极大不等式][设 $(T_n)_(n in bb(Z))$ 是 $L^2$ 上的一列保正算子，满足 $0 <= T_(n + 1) <= T_n <= 1$。则对任意整数 $a <= b$ 与任意 $h in L^2$，有限上确界仍属于 $L^2$，且
$ norm(sup_(a <= n <= b) abs(T_n h))_(L^2) <= 2 norm(h)_(L^2) $。
常数 $2$ 是最优的，并且同一结论对 $bb(Z)$ 上的上确界成立。]

#proof[把上确界对偶化：取逐点绝对值之和受控的符号函数族，把上确界的范数写成内积之和，再将 $T_n$ 拆成单调增量 $D_k = T_(k - 1) - T_k$ 的和，应用正算子的 Cauchy–Schwarz 不等式与保正性给出的逐点控制。]

同一论证还给出单调增量 $D_k$ 的能量估计；在附加一致 $L^infinity$ 算子界或次 Markov 假设时，也有相应的 $L^infinity$ 型版本。

#definition[广义均值][设 $s$ 为非空有限指标集，$x = (x_i)_(i in s)$ 为一组实数据，$w = (w_i)_(i in s)$ 为权。若 $f$ 在非负半轴上严格单调，则 Kolmogorov 的 $f$-均值为
$ M_f(x) = f^(-1)(frac(1, abs(s)) sum_(i in s) f(x_i)) $。
加权 Hölder 幂均值为 $ H_alpha(x) = (frac(sum_(i in s) w_i x_i^alpha, sum_(i in s) w_i))^(1 / alpha) $，并在 $alpha = 0$ 时取加权几何均值；加权 Lehmer 均值为 $ L_alpha(x) = frac(sum_(i in s) w_i x_i^alpha, sum_(i in s) w_i x_i^(alpha - 1)) $。
若 $r$ 取值于扩展实数，则 $r$ 阶幂均值在 $r = 0$ 时为几何均值，在 $r$ 趋于正无穷时为最大值，在 $r$ 趋于负无穷时为最小值，其余情形为通常的幂均值。
二元 Stolarsky 均值 $S_alpha(a, b)$ 由下列条件刻画：$S_0$ 为对数均值，$S_1$ 为指数均值 $I(a, b) = exp(frac(b log b - a log a, b - a) - 1)$，而当 $alpha != 0, 1$ 时 $S_alpha(a, b)^(alpha - 1) = frac(b^alpha - a^alpha, alpha (b - a))$；它在对角线上连续延拓为 $a$。]

#theorem[幂均值不等式][设 $a_1, dots, a_k > 0$，$r <= s$ 为两个扩展实数阶。则
$ M_r(a_1, dots, a_k) <= M_s(a_1, dots, a_k) $；
若 $r < s$，则等号成立当且仅当 $a_1 = dots = a_k$。对非负数据该不等式同样成立。]

#proof[实阶情形由 Jensen 不等式给出；$r = 0$ 与无穷阶的端点情形由 $M_r$ 关于 $r$ 的连续性及相应极限得到，等号情形则由严格凸性给出。]

幂均值对正数乘法齐次且满足倒数反转律；Kolmogorov 均值与加权 Hölder 均值均落在最小值与最大值之间。

#proposition[Lehmer 均值与 Hölder 均值的比较][设数据为正，权非负且总权为正。若 $alpha <= 1$，则 $L_alpha <= H_alpha$；若 $alpha >= 1$，则 $H_alpha <= L_alpha$。若数据非退化（至少两个取不同值的正权样本），则 $L_alpha$ 关于 $alpha$ 严格递增，且 $alpha != 1$ 时上述比较均严格。]

#proof[当 $alpha != 0, 1$ 时有桥恒等式 $L_alpha = frac(H_alpha^alpha, H_(alpha - 1)^(alpha - 1))$，把它与 $H_alpha$ 关于 $alpha$ 的单调性结合即得；严格性由对称化的双重求和恒等式给出。]

上述均值可纳入一个统一的模式。设 $I$ 为非空开区间，$f$ 在 $I$ 上连续且严格单调，权函数 $p_i$ 非负且总权为正，则广义 Bajraktarević 均值
$ B_f(x) = f^(-1)(frac(sum_i p_i(x_i) f(x_i), sum_i p_i(x_i))) $
是 $I$ 上的均值，并在对角线上取幂等值；取 $f$ 为恒等函数得算术均值，取 $f = log$ 得几何均值。若 $f$ 与诸权均为 $C^ell$ 类，$f$ 的导数不为零且诸权严格正，则 $B_f$ 在 $I^n$ 上亦为 $C^ell$ 类，沿对角线的一、二阶偏导数有显式公式。开区间上严格单调函数的反函数也属于同一类：一阶导数为原函数导数的倒数，二阶导数由原函数的一阶与二阶导数表示。

#proposition[Páles–Zakaria 局部比较判据][设 $I$ 为非空开区间，$M, N$ 为 $I$ 上的 $n$ 元均值，并设 $M$ 在对角线附近局部小于 $N$。若两者沿对角线可微，则它们的一阶偏导数在对角线上处处相同；若二阶可微，则 $D^2 N - D^2 M$ 在对角线上半正定。反之，若 $n >= 2$，$M, N$ 在每条对角线上为 $C^2$ 类，一阶偏导数相同且二阶导数之差半正定，则 $M$ 局部小于 $N$。]

#proof[沿坐标射线把 $M$ 与 $N$ 展开到二阶，局部优势迫使一阶项消失且二阶项之差半正定；充分性由 Taylor 余项的局部估计得到。对广义 Bajraktarević 均值，二阶导数之差的正定性可化为一个平方和型矩阵的正定性。]

与这些均值相配的是一批有限加权反向不等式。设权非负且和为 $1$，$0 < m <= a_i <= M$，则 Kantorovich 不等式给出
$ (sum_i w_i a_i)(sum_i w_i a_i^(-1)) <= frac((M + m)^2, 4 M m) $，
且等号由两点分布达到；对两列分别有界的序列有 Pólya–Szegő 与 Cassels 反向不等式，它们在正定矩阵上也有对应形式。若 $f$ 与 $g$ 同向单调，则 Chebyshev 重排不等式给出 $(sum_i w_i f_i)(sum_i w_i g_i) <= sum_i w_i f_i g_i$，反向单调时不等号反向。对有界随机变量，Bhatia–Davis 与 Popoviciu 不等式给出方差的上界，Grüss 不等式给出协方差的上界 $frac(1, 4)(M_f - m_f)(M_g - m_g)$，常数是最优的。此外，二进带覆盖引理保证每个不超过 $m$ 的正数落在某个二进带中，非负扩展实数上的离散 Hölder 与 Cauchy–Schwarz 不等式以及几何望远镜归纳为迭代与二进分解提供了工具；带参数的 Young 不等式与幂和的上下界也一并备好。
