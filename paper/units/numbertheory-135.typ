== 伪装距离与乘法函数的均值

设 $f, g : bb(N) -> bb(C)$ 为算术函数。对实数 $t$，阿基米德扭曲是 $n mapsto n^(i t)$；给定模 $q$ 的狄利克雷特征 $chi$，扭曲特征是 $n mapsto chi(n) n^(i t)$。两者在 $0$ 处取零，并且都是完全乘法函数。把特征由模 $d$ 提升到模 $q$（$d divides q$），或换成它的本原特征，在与 $q$ 互素的整数上不改变扭曲。

#definition[伪装距离][对 $y <= x$，令
$ bb(D)^2(f, g; y, x) = sum_(y < p <= x) frac(1 - op("Re")(f(p) overline(g(p))), p), quad bb(D)(f, g; y, x) = sqrt(bb(D)^2(f, g; y, x)). $
若级数 $sum_p frac(1 - op("Re")(f(p) overline(g(p))), p)$ 收敛，则称 $f$ 对 $g$ 是伪装的。]

平方距离关于区间的分割可加。若 $f$ 与 $g$ 在素数上模不超过 $1$，则 $f$ 对 $g$ 伪装当且仅当 $bb(D)^2(f, g; 0, x)$ 关于 $x$ 有界，此时尾段 $bb(D)(f, g; y, x)$ 在 $y -> infinity$ 时关于 $x$ 一致趋于 $0$；伪装关系在这一函数类中是传递的。距离对扭曲的层次变化也不敏感：改变特征的模至多使平方距离变动 $sum_(p divides q) 1/p$，换成原特征至多使其增大一倍。这一关系并非平凡：常值函数 $1$ 对自身伪装，却不对 $-1$ 伪装，因为 $sum_p 2/p = infinity$；若 $f$ 伪装于素数上模不超过 $1$ 的 $g$，则 $sum_(n >= 1) norm(f(n)) = infinity$。

#lemma[三角不等式][设 $f, g, h$ 在素数上模不超过 $1$，则对任意 $y <= x$ 有
$ bb(D)(f, h; y, x) <= bb(D)(f, g; y, x) + bb(D)(g, h; y, x). $
对逐点乘积也有 $bb(D)(f_1 f_2, g_1 g_2; y, x) <= bb(D)(f_1, g_1; y, x) + bb(D)(f_2, g_2; y, x)$，特别地 $bb(D)(1, g^k; y, x) <= k bb(D)(1, g; y, x)$。]

#proof[在单位圆盘上逐点验证 $sqrt(1 - op("Re")(u overline(w))) <= sqrt(1 - op("Re")(u overline(v))) + sqrt(1 - op("Re")(v overline(w)))$，再对素数求和；乘积情形用逐点不等式 $sqrt(1 - op("Re")(u v)) <= sqrt(1 - op("Re")(u)) + sqrt(1 - op("Re")(v))$。]

以上估计依赖若干无条件解析输入：Montgomery–Vaughan 的小弧指数和界、Hall–Tenenbaum 关于零均值周期有界变差函数的素数和估计、zeta 函数在 $1 <= sigma <= 2$ 上的次对数竖直界 $norm(zeta(sigma + i t)) <= C (log abs(t))^(4/5)$，以及完全乘法函数的双侧欧拉乘积桥，它把 $L(f, 1 + 1/log x + i t)$ 与截断素数和 $sum_(p <= x) op("Re")(f(p) p^(-i t))/p$ 相互控制。

#theorem[排斥性][存在绝对常数 $C > 0$。设 $R, B > 0$ 且 $a > 0$。若 $bb(D)(1, n^(i t); x) <= R$ 且 $abs(t) <= B x^a$，则当 $x$ 充分大时 $abs(t) <= C / log x$；在固定模 $Q$ 下，若 $bb(D)(1, chi(n) n^(i tau); x) <= R$ 且 $abs(tau) <= B x^a$，则当 $x$ 充分大时 $chi$ 是主特征且 $abs(tau) <= C / log x$。]

#proof[欧拉乘积给出平方距离的下界，小参数时又有二次上界 $bb(D)^2(1, n^(i tau); x) <= C (tau log x)^2$；与 $L$ 函数的竖直界及大参数时的定量排斥相结合，即得所述结论。]

两个本原特征扭曲之间的有界距离同样具有排斥性：模不超过 $M$、参数至多多项式增长的两个扭曲若距离一致有界，则它们在 $x$ 充分大时不能彼此不同。由此可以把沿尺度序列的逼近稳定下来。

#theorem[Klurman 收敛定理][设 $f$ 在素数上模不超过 $1$，$b >= 1$。若存在严格递增且趋于无穷的序列 $x_n >= 2$，满足 $x_(n+1) <= x_n^b$，以及本原特征 $chi_n$ 与实数 $t_n$，使 $bb(D)(f, chi_n(n) n^(i t_n); x_n)$ 关于 $n$ 有界，则存在本原特征 $chi$ 与实数 $t$，使 $f$ 对 $chi(n) n^(i t)$ 是伪装的。]

#proof[对相邻尺度反复使用排斥性：平方距离的区间可加性与尺度单调性保证第 $n$ 步的扭曲与第 $n+1$ 步的扭曲在公共区间上接近，于是模与参数最终稳定，极限扭曲给出所需的伪装关系。]

#remark[][去掉 $x_n -> infinity$ 的假设时结论失效，例如取 $x_n = 3 - 1/(n+2)$ 与一个完全乘法的幂指示函数。]

均值估计是上述理论的主要应用。映射 $t mapsto bb(D)^2(f, n^(i t); x)$ 连续，因而在紧区间上取到最小值。

#theorem[Halász–Montgomery–Tenenbaum 不等式][存在绝对常数 $C > 0$，使对每个在素数上模不超过 $1$ 的完全乘法函数 $f$、$x >= 3$ 与 $T >= 1$，记
$ M = inf_(abs(t) <= T) bb(D)^2(f, n^(i t); x), $
则 $frac(norm(sum_(n <= x) f(n)), x)$ 不超过 $C$ 乘以 $M$ 的一个显式函数，该函数在 $M -> infinity$ 时指数衰减。]

#proof[先用 Montgomery 的素数平均不等式把均值化为部分和的加权平均，再用 Fejér 平均的距离单调性把截断由 $x$ 换成 $e^V$，最后以 Mellin–Plancherel 恒等式和二进分解的 $L^2$ 估计控制尾项。]

同一框架还给出非负乘法函数的 Hall–Tenenbaum 上界、扭曲平均的比较以及距离关于尺度的单调性。对数加权的情形更为精确。

#corollary[对数均值的精确界][存在绝对常数 $C > 0$，使对每个在素数上模不超过 $1$ 的乘法函数 $f$ 与 $x >= 3$，
$ frac(1, log x) norm(sum_(n <= x) f(n)/n) <= C exp(- bb(D)^2(f, 1; x)/2). $
特别地，若 $bb(D)^2(f, 1; x) -> infinity$，则该对数均值趋于 $0$；常数 $C$ 不能取为 $1$，常值函数 $f equiv 1$ 即说明这一点。]
