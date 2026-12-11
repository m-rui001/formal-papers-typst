== 傅里叶分析：算子界、特殊核与正交展开

设 $E$ 为非平凡有限维实内积空间，$cal(S)(E)$ 为其上的 Schwartz 函数空间，$cal(F)$ 为傅里叶变换。对 $1 <= p <= 2$，以 $p'$ 记 $p$ 的共轭指数。

#theorem[傅里叶变换的 $L^p$ 延拓][设 $1 <= p <= 2$。傅里叶变换由 $cal(S)(E)$ 唯一地连续线性延拓为算子 $cal(F)_p : L^p(E) -> L^(p')(E)$，且 $norm(cal(F)_p) <= 1$。它在 $p = 2$ 时与酉的 $L^2$ 傅里叶变换几乎处处一致，在 $L^1(E) inter L^p(E)$ 上与经典傅里叶积分一致。]
#proof[由 $cal(S)(E)$ 在 $L^p(E)$ 中的稠密性以及 $p = 1$、$p = 2$ 两端的估计作插值；端点处的恒等由 Plancherel 定理给出。]

平移把 $cal(F)_p f$ 变为乘以 $xi |-> e^(2 pi i lr(chevron.l xi, h chevron.r))$ 的函数，差分 $x |-> f(x + h) - f(x)$ 则变为乘以 $e^(2 pi i lr(chevron.l xi, h chevron.r)) - 1$。更一般地，满足 Lizorkin 符号界的乘子在伸缩 $xi |-> c xi$ 下其常数按 $abs(c)^(- beta)$ 改变，因而可由 $cal(S)(E)$ 连续延拓为 $L^q(E) -> L^s(E)$ 的算子，范数不超过符号界常数。

#theorem[指数条件的必要性][若存在常数 $C$ 使 $norm(cal(F) phi)_(L^q) <= C norm(phi)_(L^p)$ 对一切 $phi in cal(S)(E)$ 成立，则 $p <= 2$ 且 $q = p'$。]
#proof[取复高斯 $phi_b (x) = e^(- b norm(x)^2)$，其中 $"Re" b > 0$，让 $b$ 分别趋于正实轴与虚轴并比较两端范数的增长阶即可。Plancherel 定理给出 $p = q = 2$、$C = 1$ 的情形，说明条件非空。]

一维上若干核的傅里叶变换可以精确求出，并由此得到正定性。

#proposition[指数核的反演表示与正定性][设 $a > 0$。对一切 $t in bb(R)$，
$ e^(- a abs(t)) = (a / pi) integral_(-infinity)^infinity e^(i x t) / (x^2 + a^2) dif x . $
因此对任意有限指标集、节点 $x_j in bb(R)$ 与复权 $c_j$，有
$ 0 <= sum_(i, j) overline(c_i) c_j e^(- a abs(x_j - x_i)) , $
实系数的情形是其特例。]
#proof[右端是洛伦兹核的傅里叶反演。代入二次型并交换积分次序后，被积函数成为 $abs(sum_j c_j e^(i x_j x))^2 / (x^2 + a^2)$，故二次型为实数且非负。]

同一类计算给出双曲正割与双曲 Poisson 核的变换：$integral_(-infinity)^infinity e^(- i omega x) / cosh(a x) dif x = pi / (a cosh(pi omega / (2 a)))$，而 $K_y (x) = sin y / (cosh x - cos y)$ 在 $0 < y < 2 pi$ 时满足 $integral_(-infinity)^infinity e^(i x omega) K_y (x) dif x = 2 pi sinh((pi - y) omega) / sinh(pi omega)$，在 $omega = 0$ 处取光滑极限 $2(pi - y)$。二者均由带状区域内的围道平移得到。二次相位的振荡积分则在反常意义下收敛。取 $0 < u < pi$，符号 $4 pi + 2 hat(K)_(2u)$ 严格为正，其倒数在 $L^1(bb(R))$ 中的原像给出卷积方程 $4 pi rho + 2 (K_(2u) * rho) = F$ 的唯一解。

设 $G$ 为有限加法阿贝尔群，$hat(G)$ 为其特征群。对 $f : G -> bb(C)$ 与 $chi in hat(G)$，令 $cal(F)_G f (chi) = sum_(x in G) chi(-x) f(x)$，并令 $(f * g)(x) = sum_(y in G) f(y) g(x - y)$。

#theorem[离散 Parseval 恒等式与支集不确定性][对 $f, g : G -> bb(C)$，
$ sum_(chi in hat(G)) overline(cal(F)_G f (chi)) cal(F)_G g (chi) = abs(G) sum_(x in G) overline(f(x)) g(x) , $
且 $cal(F)_G (f * g) = cal(F)_G f · cal(F)_G g$。若 $f$ 非零，则 $abs(G) <= abs("supp" f) · abs("supp" cal(F)_G f)$。此外，对子群 $H <= G$ 有 $cal(F)_G 1_H = abs(H) 1_(H^perp)$，从而 $abs(H) · abs(H^perp) = abs(G)$，其中 $H^perp = lr(\{ chi in hat(G) | chi|_H = 1 \})$。]
#proof[前两条由特征的正交关系与变量替换得到。支集不等式先对有限支撑函数证明，再取极限。]

区间上的正交系给出另一类精确恒等式。在 $(0, L)$ 上，正弦系 $sin((n pi / L)(L - x))$（$n >= 1$）在 $L^2(0, L)$ 中完备并满足 Parseval 恒等式，其系数还满足 $sum_n abs(c_n) / (n + 1) < infinity$。在有界区间 $(a, b)$ 上，归一化的 Neumann 余弦模态 $e_0 = (b - a)^(-1/2)$ 与 $e_n = sqrt(2 / (b - a)) cos(n pi (x - a) / (b - a))$ 构成 $L^2(a, b)$ 的 Hilbert 基；若 $u in H^2(a, b)$ 满足 $u'(a) = u'(b) = 0$，则 $sum_n lambda_n^4 abs(lr(chevron.l u, e_n chevron.r))^2 = integral_a^b (u''(x))^2 dif x$，其中 $lambda_n = n pi / (b - a)$。

#theorem[高阶周期 Wirtinger 不等式][设 $f : bb(R) -> V$ 在 $[a, b]$ 上绝对连续，$V$ 为有限维实内积空间，$f(a) = f(b)$，且 $f$ 与所有阶数低于 $N$ 的谐波正交。则 $integral_a^b norm(f)^2 dif x$ 被 $integral_a^b norm(f')^2 dif x$ 的常数倍控制，该常数最佳，等号当且仅当 $f$ 在 $[a, b]$ 上是纯 $N$ 次谐波。特别地，对 $2 pi$ 周期且零均值的 $C^1$ 实值函数，$integral_0^(2 pi) f(theta)^2 dif theta <= integral_0^(2 pi) f'(theta)^2 dif theta$；若还与一次谐波正交，则左端可乘以 $4$。]
#proof[在 $[a, b]$ 上展开为 Fourier 级数，对阶数低于 $N$ 的项用正交性，再逐项比较。]

圆周上的 Fejér 核 $F_N$ 满足 $abs(F_N (x)) <= N$ 与二次尾部界 $abs(F_N (t)) <= T^2 / (4 N t^2)$。Cesàro–Fejér 平均的极大算子对 $1 < p < infinity$ 是强 $(p, p)$ 型，常数与周期及函数无关；若 $2 N_s <= N_(s + 1)$，则稀疏平方函数满足 $sum_s integral abs(S_(N_s - 1) f - sigma_(N_s) f)^2 dif x <= (4 / 3) integral abs(f)^2 dif x$。非负三角多项式的 Fejér–Egerváry–Szász 系数界、Fejér 求积节点与权的离散正交关系，以及由小的低频指数和推出的等距稳定性，均由同一核的正性得到。

称整函数 $G : bb(C)^d -> bb(C)$ 具有指数型 $t$，若对每个 $epsilon > 0$ 存在 $C$ 使 $abs(G(x + i y)) <= C e^((t + epsilon) norm(y))$ 对一切 $x, y in bb(R)^d$ 成立。

#theorem[Paley–Wiener–Schwartz 刻画][设 $1 <= p <= infinity$，$t >= 0$，$f in L^p(bb(R)^d)$。则 $f$ 与某个指数型为 $t$ 的整函数几乎处处相等，当且仅当它的缓增分布傅里叶变换的支集含于半径 $t$ 的闭球。若指数型为 $0$ 且 $1 <= p < infinity$、$d >= 1$，则 $f = 0$；$p = infinity$ 时常数函数说明此结论失效。]
#proof[正向延拓由带状区域上的 Cauchy 估计得到；反向先在 $d = 1$、$p = 2$ 的情形借助 Paley–Wiener 乘子建立，再推广到一般指数。]

在整函数一侧，Ingham 无穷 sinc 乘积给出 Ingham–Beurling–Björck 定理：对任意带宽 $B > 0$ 与次指数阶 $0 < sigma < 1$，存在实轴上取实值的非零 $B$ 带限函数，其衰减快于 $e^(- abs(x)^sigma)$；临界阶 $sigma = 1$ 不可能。同一类乘子还给出热核指数族 $e^((n + 1)^2 pi^2 t)$（$n in bb(N)$）在 $L^2([0, t_2])$ 中的双正交族，其范数对每个 $epsilon > 0$ 满足次指数界。

其余方向的结果可概括如下。离散 Schur 判别法给出 Hilbert 矩阵不等式，其最佳常数为 $pi$，并推出符号满足 $abs(a_n) <= C / (n + 1)$ 的 Hankel 算子在 $L^2(bb(N))$ 上有界。Hadamard 稀疏序列的对称谱中，任一非零整数作为两个元素之差的表示重数有只依赖于间隙比 $q$ 的一致上界。$(2M + 1) Lambda$ 周期函数可分解为 $2M + 1$ 个 $Lambda$ 周期 Bloch 模态，分析与合成算子互为代数逆并满足 Parseval 型恒等式。平面上的角模态在傅里叶变换下由 $n$ 阶 Hankel 变换给出。圆周上带非负阻尼的半波算子 $abs(D) - sigma^2 + i sigma M_chi$ 在高频处一致可逆，并满足一致的 $L^2$ 预解式估计；无阻尼时结论失效。Hardy 空间上的复合算子满足 Littlewood 从属范数界，其 Berezin 变换具有显式公式 $(1 - abs(alpha)^2) / (1 - overline(alpha) phi(alpha))$。正频相对论演化满足 Hegerfeldt 瞬时扩散。取有限字母表值并满足双侧线性递推的序列，在足够长的区间上必为周期。
