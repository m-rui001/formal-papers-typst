== 次指数尾部、无放回抽样与球面上的集中

集中不等式的共同骨架是对矩母函数的控制。设 $(Omega, cal(F), P)$ 为概率空间，以 $bb(E)$ 与 $bb(P)$ 分别记其上的期望与概率。

#definition[次伽马矩母函数][ 随机变量 $X$ 称为具有参数 $(v, c)$ 的右尾次伽马矩母函数，若对每个满足 $t >= 0$ 与 $c t < 1$ 的 $t$，
  $ bb(E) e^(t X) <= exp( v t^2 / (2 (1 - c t)) ) ; $
  若 $X$ 与 $-X$ 同时满足此条件，则称 $X$ 具有双侧次伽马矩母函数。 ]

#theorem[次伽马尾界][ 设 $X$ 具有参数 $(v, c)$ 的右尾次伽马矩母函数，则对每个 $t >= 0$，
  $ bb(P) lr(\{ omega | t <= X(omega) \}) <= exp( - t^2 / (2 (v + c t)) ) ; $
  双侧情形下右端多出因子 $2$，并把 $X$ 换成 $abs(X)$。 ]
#proof[ 对矩母函数作 Chernoff 变换，取有理倾斜 $s = t / (v + c t)$ 即得有理 Bernstein 指数；取 Legendre–Fenchel 最优倾斜则得到精确界 $exp( - (v / c^2) h_1 (c t / v) )$，其中 $h_1 (u) = 1 + u - sqrt(1 + 2 u)$。 ]

参数 $(nu, alpha)$ 的次指数随机变量满足 $abs(t) < 1 / alpha$ 时 $bb(E) e^(t (X - bb(E) X)) <= exp( nu^2 t^2 / 2 )$，其尾部呈两段：$0 <= t <= nu^2 / alpha$ 时为 $exp( - t^2 / (2 nu^2) )$，$t >= nu^2 / alpha$ 时为 $exp( - t / (2 alpha) )$。这两类对独立和、中心化与数乘封闭，并可与次高斯类、单参数次指数类互相转换。次 Weibull 尾部 $bb(P)(abs(X) >= t) <= c_0 exp( - (t / K)^r )$ 经层蛋糕公式给出矩界 $bb(E) abs(X)^p <= c_0 K^p Gamma(p / r + 1)$，$r >= 1$ 时化为 $bb(E) abs(X)^m <= c_0 K^m m!$；代入矩条件即得独立中心化变量之和的 Bernstein 界 $bb(P)(abs(sum_i Y_i) >= t) <= 2 exp( - t^2 / (2 (V + M t)) )$，其中 $V = sum_i v_i$。反方向，Orlicz 条件 $bb(E) exp((X / sigma)^2) <= 2$ 对中心化变量推出方差代理为 $(log 2) sigma^2$ 的次高斯界，此常数由对称 Rademacher 变量取到。

#theorem[Serfling 不等式][ 设有限总体 $A$ 含 $N$ 个元素，权函数 $x : A -> bb(R)$ 满足 $a <= x_u <= b$，均值 $mu = N^(-1) sum_(u in A) x_u$。从所有 $s$ 元子集中均匀抽取 $Q$，则
  $ bb(E) exp( t (sum_(u in Q) x_u - s mu) ) <= exp( t^2 s (b - a)^2 (1 - (s - 1) / N) / 8 ) , $
  从而其尾界带有有限总体修正因子 $1 - (s - 1) / N$。 ]
#proof[ 关键是逐次抽样的鞅方差和满足 $(N - s)^2 sum_(j = N - s)^(N - 1) 1 / j^2 <= s (1 - (s - 1) / N)$。据此把条件矩母函数逐步相乘，再作 Chernoff 变换。 ]

特别地，$N$ 个元素中有 $K$ 个成功时，无放回抽 $s$ 个所得的成功数 $k$ 满足 $bb(P)(lambda sqrt(s) <= abs(k - s K / N)) <= 2 exp( - 2 lambda^2 / (1 - (s - 1) / N) )$。

#theorem[球面上的集中][ 设 $E$ 为 $d$ 维实内积空间，$sigma$ 为单位球面上的均匀概率测度。存在普适常数 $C > 0$，使对球面上每个 $L$-Lipschitz 函数 $f$、其中位数 $m$ 与每个 $r >= 0$，
  $ sigma lr(\{ u | r <= abs(f(u) - m) \}) <= 2 exp( - d r^2 / (C L^2) ) ; $
  以均值为中心的情形以及 $L^p$ 范数的相应转移同样成立。 ]
#proof[ 由高斯对数 Sobolev 不等式与球面测度的径向表示得到球面 Lévy 集中，再把中位数换成期望。 ]

线性投影是最简单的情形：$bb(E) e^(t chevron.l v, xi chevron.r) <= exp( t^2 norm(v)^2 / (2 d) )$。球面上另有几条定量结果：$n >= 12$ 时 $sigma lr(\{ u | t <= sqrt(n) norm(u)_infinity \}) <= 4 n exp( - t^2 / 4 )$，且 $n$ 个均匀向量的期望最大 $L_infinity^n$ 范数不超过 $5 sqrt(log n)$；Shamir 的四阶矩界给出 $sqrt(bb(E) (f - bb(E) f)^4) <= (sqrt(80) / 3) K^2 / d$；König–Kwapień 的尖锐 Khintchine 不等式断言 $n >= 2$、$p >= 2$ 时，独立均匀单位向量 $X_i$ 满足 $( bb(E) norm(sum_i alpha_i X_i)^p )^(1 / p) <= sqrt(2 / n) (Gamma((p + n) / 2) / Gamma(n / 2))^(1 / p) (sum_i alpha_i^2)^(1 / 2)$。

#theorem[特殊酉群上的集中][ 设 $m >= 1$，$mu$ 为 $"SU"(m)$ 上的 Haar 概率测度，$f$ 关于 Frobenius 范数为 $kappa$-Lipschitz。则存在仅依赖于 $m$ 的常数 $C_m > 0$，使
  $ mu lr(\{ U | t <= abs(f(U) - bb(E) f) \}) <= 2 exp( - t^2 / (C_m kappa^2) ) . $ ]
#proof[ 在 $frak("su")(m)$ 上取 Frobenius 标准正交基 $E_a$，由 Killing 形式恒等式 $sum_a norm(lr([E_a, Y]))_F^2 = 2 m norm(Y)_F^2$ 得到 Bakry–Émery 曲率维数不等式 $Gamma_2 (f) >= (m / 2) Gamma(f, f)$，再由熵方法过渡到对数 Sobolev 不等式与集中不等式。 ]

同一套几何还给出指数映射 $exp : frak("su")(m) -> "SU"(m)$ 的满射性。Rademacher 和的向量值情形由熵方法给出：Herbst 论证把二次指数熵不等式变成次高斯尾界，于是对有界线性算子 $T$，范数 $norm(T epsilon)$ 围绕其均值的偏差以 $exp( - c t^2 / norm(T)^2 )$ 的形式衰减；秩一矩阵的 Rademacher 和由矩阵 Bernstein 界与 Rudelson 的层蛋糕期望界控制。Eaton 的优超比较与 Pinelis 的凸序比较给出：若 $f$ 为偶函数、二阶连续可微且 $f''$ 凸，则 $bb(E) f(sum_i a_i xi_i) <= bb(E) f( sqrt(sum_i a_i^2) Z )$，其中 $xi_i$ 为独立 Rademacher 变量，$Z$ 为标准高斯变量。

#theorem[停时序贯 Chernoff 界][ 设 $(cal(H)_j)$ 为单调滤流，$J_j$ 为取值于单位区间的适应随机变量，$A_0 supset.eq A_1 supset.eq ...$ 为可预测的嵌套事件列。若在 $A_j$ 上几乎处处有 $p <= bb(E)(J_j | cal(H)_j)$，则对 $epsilon >= 0$，
  $ bb(P)(A_n inter \{ omega | sum_(j < n) J_j (omega) <= (p - epsilon) n \}) <= exp( - n epsilon^2 / (2 p) ) ; $
  上尾方向以 $bb(E)(J_j | cal(H)_j) <= p$ 为条件给出 $exp( - n epsilon^2 / (2 p + 2 epsilon / 3) )$。 ]
#proof[ 对每一步用单位区间上变量的弦界控制条件矩母函数，沿嵌套事件逐步相乘，再用 Bennett 速率及其有理下界。 ]

嵌套性与可预测性都不可去。沿同一思路，独立部分和的极大不等式与 Prohorov 的二进剥离引理给出带负线性漂移的上确界尾界。对独立同参数的双侧次伽马序列，重对数律的上界成立：几乎处处 $abs(sum_(j < n) X_j) = O(sqrt(n log log n))$，并推出强大数定律；同一结论对中心化多元高斯向量的对称二次型与经验协方差分量成立。

分层多类成对风险估计量是 McDiarmid 型界的直接应用：各层独立抽取 $m$ 个样本，跨层与层内成对均值的经验估计量无偏，其有界差分给出双侧指数尾界与高概率置信界，配合覆盖数即得有限类与一致收敛的 PAC 泛化界。在连续均匀分布的两层样本上，偏差以至少 $1 / 10$ 的概率超过 $1 / sqrt(48 m)$，而无容量限制的 Borel 可测类上确界偏差以概率 $1$ 至少为 $1$，说明容量条件不可去。其余工具沿同一脉络展开：自界函数的 McDiarmid–Reed 下尾 Bernstein 界、样本标准差的指数与分位数集中、凸欧氏 Lipschitz 函数在对数维依赖下的集中，以及概率阶 $O_(bb(P))$ 与 $Omega_(bb(P))$ 的乘法形式及其在和、积与数乘下的封闭性。岭杠杆分数给出矩阵 Chernoff 型的子空间嵌入：按杠杆分数抽样约 $(op("statDim") + 1) log(2 d / delta) / epsilon^2$ 行，即以高概率得到脊 Gram 矩阵在 $(1 - epsilon)$ 与 $(1 + epsilon)$ 之间的 Loewner 近似。
