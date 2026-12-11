== 增长阶、Hadamard 分解与半平面 Hardy 空间

亏格为 $p$ 的 Weierstrass 初等因子指 $E_p(z) = (1 - z) exp(z + frac(z^2, 2) + dots.c + frac(z^p, p))$，其中 $p = 0$ 时取 $E_0(z) = 1 - z$；它的对数导数是 $frac(z^p, z - 1)$。在 $norm(z) <= 1/4$ 上有 $exp(-8 norm(z)^(p+1)) <= norm(E_p(z))$，在全平面上有指数幂上界，并且复共轭与 $E_p$ 可交换。

#definition[规范除子与规范乘积][设 $D : bb(C) -> bb(N)$。若 $D(0) = 0$，且对每个 $R > 0$ 集合 $lr(\{ rho in bb(C) | D(rho) != 0 and norm(rho) <= R \})$ 有限，则称 $D$ 为规范除子。对非负整数 $p$ 与规范除子 $D$，定义亏格 $p$ 的规范乘积为 $ P_(p, D)(z) = product_(rho in "supp" D) E_p lr((frac(z, rho)))^(D(rho)) $。]

整函数 $f$ 的非零零点除子 $D_f$（在原点取零，其余点取 $f$ 的解析消失阶）总是规范除子。若 $D$ 满足 $sum_(rho) D(rho) norm(rho)^(-(p+1)) < infinity$，则 $P_(p, D)$ 是整函数，且它在每点的消失阶恰为 $D$ 在该点的值；若 $p <= r <= p + 1$ 且 $sum_(rho) D(rho) norm(rho)^(-r) < infinity$，则 $P_(p, D)$ 的增长阶不超过 $r$。Dupuy–Levin 的最小模定理给出规范乘积在适当圆周上的模的下界。

#theorem[Levin 最小模定理][设 $R > 0$，$f$ 在圆盘 $norm(z) <= 2 e R$ 上全纯，$f(0) = 1$，且在该圆盘上 $norm(f(z)) <= M$（$M >= 1$）。则对任意 $delta in (0, 1)$，存在半径 $r > (1 - delta) R$，使 $f$ 在圆周 $norm(z) = r$ 上的模有仅依赖于 $M$ 与 $delta$ 的正下界。]

#proof[把 $f$ 写成零点多项式与无零点因子的乘积。先取一个避开全部零点模长的圆周，使零点多项式在该圆周上有一致下界，这由有限乘积的径向下界保证；再用最大模原理估计无零点因子。整函数的情形是其特例。]

增长阶一侧的工具是 Hadamard 三线定理：若 $f$ 在竖直带 $a < op("Re") z < b$ 内全纯、在闭带上连续且有界，并令 $M(sigma) = sup_t norm(f(sigma + i t))$，则 $log M$ 是 $sigma$ 的凸函数，因而 $ log M((1 - theta) a + theta b) <= (1 - theta) log M(a) + theta log M(b) $。三圆定理给出同心圆最大模关于 $log r$ 的对数凸性。Phragmén–Lindelöf 原理把有界性假设放宽为亚临界双指数增长或多项式增长。指数函数 $z |-> exp(alpha z)$ 在三线不等式中取等号，$exp(exp(-i z))$ 在带 $(-pi/2, pi/2)$ 上表明双指数阈值是临界的，而 Laurent 单项式 $(z - c)^k$ 在三圆不等式中取等号。

记 $M_f(r) = sup_(norm(z) = r) norm(f(z))$。非恒定整函数满足 $M_f(r) -> infinity$，有限阶整函数的增长阶由 $ rho(f) = op("limsup")_(r -> infinity) frac(log log M_f(r), log r) $ 给出。

#theorem[Hadamard 分解定理][设 $f$ 为非零整函数，增长阶不超过 $rho >= 0$。则存在次数不超过 $floor(rho)$ 的复多项式 $P$，使 $ f(z) = z^m exp(P(z)) P_(floor(rho), D_f)(z) $，其中 $m$ 是 $f$ 在原点的消失阶，$D_f$ 是 $f$ 的非零零点除子。]

#proof[由 Borel–Carathéodory 定理与 Cauchy 估计，若 $exp(H)$ 的增长阶不超过 $rho$，则 $H$ 是次数不超过 $floor(rho)$ 的多项式。去掉原点的零点因子后所得整函数无零点，故为某个多项式的指数；零点的倒数幂可和性保证相应规范乘积为整函数且消失阶与 $f$ 一致。取商即得分解。]

分解中零点部分由 $D_f$ 唯一确定，而指数因子在相差整指数的意义下唯一；限制到多项式指数时分解唯一。增长阶为零的例子是多项式，增长阶为 $3$ 的无零点例子是 $exp(z^3)$。当增长阶不超过 $1$ 时，对数导数有部分分式展开：存在常数 $B$，使在 $f(s) != 0$ 处 $ frac(f'(s), f(s)) = B + frac(m(0), s) + sum_(rho != 0) m(rho) lr((frac(1, s - rho) + frac(1, rho))) $，求导后 $ (frac(f', f))'(s) = -frac(m(0), s^2) - sum_(rho != 0) frac(m(rho), (s - rho)^2) $，这里 $m(rho)$ 是零点重数。

现在转向右半平面 $bb(C)_+ = lr(\{ s | op("Re") s > 0 \})$。若 $F$ 在其上全纯，且竖直积分 $integral_(-infinity)^infinity norm(F(x + i omega))^2 dif omega$ 对 $x > 0$ 一致有界，则 $F$ 是某个唯一的 $sigma in L^2(0, infinity)$ 的单侧 Laplace 变换，从而给出 $L^2(0, infinity)$ 与 $H^2(bb(C)_+)$ 的等距同构；这一条件只依赖于 $F$ 在半平面内的取值，并对加法、数乘与有界全纯乘子封闭。每个 $F in H^2(bb(C)_+)$ 有典范延拓 $tilde(F)$，它在虚轴上几乎处处等于其边界 $L^2$ 类，并满足 $ norm(F)^2 = frac(1, 2 pi) integral_(-infinity)^infinity norm(tilde(F)(i omega))^2 dif omega $ 以及 Cauchy 再生公式 $ F(s) = frac(1, 2 pi) integral_(-infinity)^infinity frac(tilde(F)(i omega), s - i omega) dif omega $；Poisson 公式是其相应的实部表示。再生核 $k_w(s) = frac(1, s + overline(w))$ 满足 $norm(k_w)^2 = frac(1, 2 op("Re") w)$，其线性张成在 $H^2(bb(C)_+)$ 中稠密，而规范化再生核在 $op("Re") w -> 0$ 时弱收敛于零。

#definition[半平面 Carleson 测度][对 $t in bb(R)$ 与 $L > 0$ 令 $ Q_(t, L) = lr(\{ s in bb(C) | 0 <= op("Re") s <= 2 L and t - L <= op("Im") s <= t + L \}) $。若 Borel 测度 $mu$ 在闭右半平面之外为零，且对一切 $t$ 与 $L > 0$ 有 $mu(Q_(t, L)) <= 2 C L$，则称 $mu$ 为常数 $C$ 的半平面 Carleson 测度。]

#theorem[Carleson 嵌入定理][设 $mu$ 是支撑在闭右半平面上的 Borel 测度。则 $mu$ 是半平面 Carleson 测度，当且仅当存在常数 $K$，使对一切 $F in H^2(bb(C)_+)$ 有 $ integral_(bb(C)) norm(tilde(F)(s))^2 dif mu(s) <= K norm(F)^2 $。]

#proof[正向把测度分成虚轴上的边界部分与其余部分：前者被常数倍的弧长测度控制，后者按 Carleson 方块分解并用再生核估计。反向取规范化的再生核作试验函数，由它在方块上的积分下界推出方块测度的估计。]

若对每个 $epsilon > 0$ 存在 $r in (0, 1)$，使凡是中心 $L + i t$ 落在 $lr(\{ z in bb(C)_+ | op("Re") z < r or 1/r < norm(z) \})$ 中的方块都满足 $mu(Q_(t, L)) <= 2 epsilon L$，则称 $mu$ 为消失 Carleson 测度；这等价于对每个 $epsilon > 0$ 存在紧集 $K$，使 $mu(bb(C) without K) < epsilon$。消失测度都是 Carleson 测度。

#theorem[紧性刻画][半平面 Carleson 测度 $mu$ 的 Carleson 嵌入 $H^2(bb(C)_+) -> L^2(mu)$ 是紧算子，当且仅当 $mu$ 是消失 Carleson 测度。]

#proof[必要性利用规范化再生核在虚轴附近的弱消失性；充分性先在紧集上得到紧嵌入，再由紧集外的测度任意小控制尾项。]

虚轴上的弧长测度是 Carleson 测度但不是消失的，其嵌入有界而不紧；内点处的 Dirac 测度是消失的；面积测度限制在闭右半平面上不是 Carleson 测度，因为方块的面积 $4 L^2$ 随 $L$ 二次增长。最后，半平面 Blaschke 序列是满足 $sum_i frac(op("Re") z_i, 1 + norm(z_i)^2) < infinity$ 的点列，相应的规范 Blaschke 因子之积局部一致收敛，并在 $H^2(bb(C)_+)$ 中实现给定的零点；Smirnov 类 $N^+(bb(C)_+)$ 对代数运算与有界全纯乘子封闭，其中边界值属于 $L^2$ 的函数必属于 $H^2(bb(C)_+)$，并由此得到唯一性。
