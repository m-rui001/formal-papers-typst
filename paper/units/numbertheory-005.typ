== 解析数论中的基本估计与未决猜想

设 $Lambda(n)$ 为 von Mangoldt 函数，并记 $ psi(x) = sum_(n <= x) Lambda(n) $、$ theta(x) = sum_(p <= x) op("log") p $。二者只差素数幂的贡献，故 $theta(x) <= psi(x)$。二进区间上的估计来自中心二项式系数的素因子分解：$n < p <= 2n$ 时的素数都整除 $binom(2n, n)$。

#lemma[二进 Chebyshev 估计][设 $2 <= N <= N_1 <= N_2 <= 2N$，则 $ sum_(N_1 <= p <= N_2) op("log") p <= 2 N op("log") 2 $，从而该区间中的素数个数不超过 $ 2 N op("log") 2 / op("log") N $。]

把求和限制在模 $4$ 的剩余类上，得到 $psi_1(x)$ 与 $psi_3(x)$。Chebyshev 的 $30$-进阶梯核给出 $psi$ 的显式上下界，对非主特征 $chi_4$ 的扭转和作除数差分则给出 $ abs(psi_1(y) - psi_3(y)) <= psi(y/7) + psi(y/11) + 4 op("log") y $，由此推出

#theorem[Erdős 的模 $4$ Bertrand 定理][对每个 $n >= 7$，区间 $n < p <= 2n$ 中既有同余于 $1$ 模 $4$ 的素数，也有同余于 $3$ 模 $4$ 的素数。]

阈值不可改进：$6 < p <= 12$ 中没有同余于 $1$ 模 $4$ 的素数，$3 < p <= 6$ 中没有同余于 $3$ 模 $4$ 的素数。

对模 $q$ 的 Dirichlet 特征 $chi$，定义扭转和 $ psi(x, chi) = sum_(n <= x) Lambda(n) chi(n) $。特征正交性把算术级数上的 Chebyshev 和表示为这些扭转和的平均；把 $chi$ 换成它的本原导出特征，至多改变 $2 op("log") q op("log") x$。

#theorem[Pólya–Vinogradov 不等式][设 $d >= 2$，$chi$ 为模 $d$ 的本原特征，则对任意整数 $A < B$，有 $ abs(sum_(A < n <= B) chi(n)) <= C sqrt(d) op("log") d $，其中 $C$ 为绝对常数；对数加权的形式同样成立。]

Vaughan 恒等式把 $Lambda$ 分解为两类可估计的卷积。记 $M_V$、$F_U$ 为 $mu$、$Lambda$ 在 $n <= V$、$n <= U$ 处的截断，$R_V$、$G_U$ 为相应的余项，$ a_(U,V) = M_V * F_U $，$ b_V = bold(1) * R_V $。

#theorem[Vaughan 恒等式][对任意实数 $U, V$，有 $ Lambda = F_U - a_(U,V) * bold(1) + M_V * op("log") + b_V * G_U $，且 $abs(a_(U,V)(d)) <= op("log") d$，$abs(b_V(m)) <= tau(m)$。]

Selberg 的第二个 von Mangoldt 函数 $Lambda_2 = mu * op("log")^2$ 满足 $Lambda_2(n) = (Lambda * Lambda)(n) + Lambda(n) op("log") n$；配合 $Lambda(n)/n$ 的 Mertens 型估计可得

#theorem[Selberg 渐近公式][设 $theta.alt(n) = (Lambda * Lambda)(n) / op("log") n$，则 $ sum_(n <= x) Lambda_2(n) = 2 x op("log") x + cal(O)(x) $，$ sum_(n <= x) (Lambda(n) + theta.alt(n)) = 2 x + cal(O)(x / op("log") x) $。]

解析工具方面，设 $f$ 为 $delta$-分离的实数列，Hilbert 算子 $ (T u)_m = sum_n (f(m) - f(n))^(-1) u_n $ 满足 Montgomery–Vaughan 不等式 $ sum_m (T u)_m^2 <= (pi^2 / delta^2) sum_n u_n^2 $，复数情形与双线性形式同样成立。把 $q$ 次幂按多项式系数展开后，同一不等式给出指数多项式的 $2q$ 次矩估计，应用于素数对数的线性组合即得素数 Dirichlet 多项式的矩界。锯齿函数的 Vaaler 逼近 $ abs(psi^*_J(x) - tilde(B)_1(x)) <= sigma_J(x) $（其中 $sigma_J >= 0$）导出一维 Erdős–Turán 偏差不等式，其常数可取为 $3$；结合截断指数和与加权 Abel 求和，便得到 Vinogradov 的素数指数和估计以及次弧上的消去。

#remark[两个未决猜想][Artin 猜想断言：每个非平方的 $q >= 2$ 都使 $q$ 为模 $p$ 原根的素数 $p <= x$ 的个数与 $x / op("log") x$ 成正比。Hardy–Littlewood 猜想 F 断言：若 $a > 0$、$op("gcd")(a, b, c) = 1$、$a + b$ 与 $c$ 至少一个为奇数，且判别式 $b^2 - 4 a c$ 不是平方，则 $a m^2 + b m + c$ 取无穷多个素数值。]

两者的假设都不可删去：完全平方数至多在一个素数处成为原根，而 $m^2 - 1$ 只在 $m = 2$ 时取素数。

同类的无条件结论还有半窗 $(n \/ 2, n]$ 中的素数：不用素数定理，由中心二项式分解可得该区间内的素数个数随 $n$ 趋于无穷，且 $n >= 29$ 时至少有四个。短区间下界则对指数敏感：非正指数与大于 $1$ 的指数都使下界 $c x^theta / op("log") x$ 失效，而指数 $1$ 的情形由素数定理给出。

另一类工具涉及测度与偏差。在 $[2, infinity)$ 上赋予对数测度 $dif t / t$，则闭区间 $[a, b]$ 的测度为 $op("log")(b / a)$，每个单位对数块 $[e^a, e^(a+1))$ 的测度为 $1$，有限对数测度的集合对包含关系与有限并封闭。借助单位区间上的振荡积分界 $abs(integral_a^(a+1) e^(i gamma u) dif u) <= min(1, 2 / abs(gamma))$，Gallagher 的精化把显式公式中临界线零点之和的控制化为截断高度在每个对数块上为常数时的有限对数测度陈述。

最后，设 $f$ 最终可微、单调递增且为正，若对数增长指数 $eta(f) in (0, 1]$ 与 $eta(f')$ 都存在，则把 $floor(f(1)), floor(f(2)), dots$ 的 $g$ 进制数字依次拼接所得的实数在每个底数 $g >= 2$ 下都正规；恒等函数与平方根函数都是这样的例子。零点密度方面，Carlson–Ingham 估计 $ N(sigma, T) <= C T^((3 - 4 sigma + 2 sigma^2) / (2 - sigma)) (op("log") T)^B $ 表明临界线右侧不存在完全由零点组成的竖直等差数列；短区间方面，$x$ 充分大时 $x < p <= x + x^(21/40)$ 中必有素数。Epstein–Hurwitz zeta 函数则借助单侧高斯 theta 级数的反演公式延拓到半整数极点之外。
