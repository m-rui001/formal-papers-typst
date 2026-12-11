== 仿射递推与仿射期限结构

设 $iota$ 为非空有限指标集，$bb(R)^iota$ 赋欧氏范数。随机向量 $V$ 称为尾指数为 $alpha$ 的多元正则变化向量，是指 $alpha > 0$，径向尾部 $x arrow.r.bar mu({ omega | x < norm(V(omega)) })$ 以指数 $-alpha$ 正则变化，并且存在单位球面 $bb(S)^iota$ 上的概率测度 $P_Theta$，使对每个有界连续检验函数 $f$ 有 $integral f(V / norm(V)) dif mu -> integral f dif P_Theta$。零向量不满足此条件，而沿标准坐标方向嵌入的 $"Pareto"(1, alpha)$ 标量满足它。

#definition[矩阵乘积与因果仿射递推][
对双侧矩阵序列 $(M_t)_(t in bb(Z))$，记前向乘积 $M_1 M_2 ... M_k$ 与自时刻 $t$ 出发、长度为 $k$ 的后向乘积 $M_t M_(t-1) ... M_(t-k+1)$。给定向量序列 $(Q_t)$，令
$ S_t = sum_(k=0)^infinity M_t M_(t-1) ... M_(t-k+1) Q_(t-k). $
若右端在 $t-1$ 处可和，则 $S_t = M_t S_(t-1) + Q_t$。以 $op("truncLog")_L (x) = max(log x, -L)$（$x > 0$）记下截断对数，随机矩阵序列称为具有负的上 Lyapunov 指数，是指存在 $k >= 1$ 与 $L >= 0$ 使
$ integral op("truncLog")_L (norm(M_1 ... M_k)) dif mu < 0. $
]

对独立同分布的随机矩阵，以 $nu_n$ 记其 $n$ 重有序乘积的分布，并定义谱矩半径 $kappa_nu (s) = inf_(n >= 1) lr(( integral norm(A)^s dif nu_n (A) ))^(1/n)$；它与独立同分布前向乘积的相应量一致。标量情形 $M_t = c I_iota$ 给出了精确判别：$abs(c) < 1$ 时上述条件成立，$abs(c) >= 1$ 时不成立。

设 $mu$ 与 $m$ 是 $bb(R)$ 上的 Borel 测度。$mu$ 是谱正 Lévy 测度，当且仅当 $mu((-infinity, 0]) = 0$ 且 $integral_(0, infinity) min(1, y^2) dif mu(y) < infinity$；$m$ 是从属过程的 Lévy 测度，当且仅当 $m((-infinity, 0]) = 0$ 且 $integral_(0, infinity) min(1, y) dif m(y) < infinity$。

#definition[CBI 参数与特征机制][
容许的保守 CBI 参数是五元组 $(c, beta, tilde(b), m, mu)$，其中 $c >= 0$，$tilde(b) >= 0$，而 $mu$ 与 $m$ 分别是集中在 $(0, infinity)$ 上的谱正 Lévy 测度与从属 Lévy 测度。分支机制与移民机制定义为
$ cal(R)_P (lambda) = -c lambda^2 + beta lambda + integral_(0, infinity) lr(( 1 - e^(-lambda y) - lambda min(1, y) )) dif mu(y), $
$ cal(F)_P (lambda) = tilde(b) lambda + integral_(0, infinity) lr(( 1 - e^(-lambda y) )) dif m(y). $
相应的无穷小生成元 $cal(A)_P$ 作用于 $C^2$ 函数 $f$ 的表达式为
$ c x f''(x) + (beta x + tilde(b)) f'(x) + integral_(0, infinity) lr(( f(x+y) - f(x) )) dif m(y) + x integral_(0, infinity) lr(( f(x+y) - f(x) - y f'(x) bold(1)_(y <= 1) )) dif mu(y). $
]

特例包括零参数、确定性仿射参数 $(0, a, b, 0, 0)$（$b >= 0$）以及 CIR 扩散参数 $(c, a, b, 0, 0)$。两个机制都在 $[0, infinity)$ 上连续，并且 $cal(R)_P (lambda) <= beta lambda + mu((1, infinity))$。

#theorem[指数特征函数与参数可识别性][
对 $lambda > 0$ 与检验函数 $e_lambda (x) = e^(-lambda x)$，有
$ (cal(A)_P e_lambda)(x) = -lr(( cal(R)_P (lambda) x + cal(F)_P (lambda) )) e^(-lambda x). $
若两个容许参数组的分支机制与移民机制在 $(0, infinity)$ 上相等，则两组参数完全相同；生成元在检验域 $cal(E) union C_c^2 (bb(R))$ 上相等亦然，其中 $cal(E)$ 是衰减指数函数的线性张成。此外，若 $cal(F)_P (lambda_0) > 0$ 对某个 $lambda_0 > 0$ 成立，则 $cal(F)_P (lambda) > 0$ 对所有 $lambda > 0$ 成立。
]
#proof[指数函数的特征作用由生成元的定义逐项计算得到。唯一性所依据的事实是：集中在 $(0, infinity)$ 上的 Borel 测度由其指数加权积分 $integral e^(-n y) w(y) dif nu(y)$（$n in bb(N)$，$w$ 为正连续权）唯一确定；将此事实分别用于两个机制，即可逐项恢复五个参数。]

#theorem[保守性准则与广义 Riccati 方程的全局适定性][
容许参数组 $P$ 称为满足 Kawazu–Watanabe 保守性准则，是指对每个 $epsilon > 0$ 有
$ integral_0^epsilon lr(( max(0, cal(R)_P (y)) ))^(-1) dif y = infinity. $
若 $integral_(1, infinity) y dif mu(y) < infinity$，则该准则成立；反之，存在重尾分支测度 $mu(dif z) = z^(-3/2) bold(1)_((1, infinity))(z) dif z$ 使之不成立。对任意容许参数组、$kappa >= 0$ 与 $lambda >= 0$，只要 $kappa > 0$、$lambda > 0$ 或 $P$ 保守三者之一成立，广义 Riccati 方程 $B' = kappa + cal(R)_P (B)$、$B(0) = lambda$ 就有非负的整体前向 $C^1$ 解。特别地，$B' = 1 + cal(R)_P (B)$、$B(0) = 0$ 与 $A(v) = integral_0^v cal(F)_P (B(u)) dif u$ 无条件地给出唯一的 $C^1$ 非负债券定价指数。
]
#proof[以常数变易的 Picard 迭代在局部区间上构造解，再由 Grönwall 稳定性与保守性准则逐段延拓。]

保守参数组给出齐次 Riccati 流 $psi(t, lambda)$ 与 $phi(t, lambda) = integral_0^t cal(F)_P (psi(s, lambda)) dif s$，其中 $lambda arrow.r.bar psi(t, lambda)$ 是 Bernstein 函数。相应的贴现债券累积量指数 $Phi(t, lambda)$、$Psi(t, lambda)$ 满足指数仿射表示
$ bb(E)_x lr([ e^(-integral_0^t R_s dif s - lambda R_t) ]) = e^(-Phi(t, lambda) - x Psi(t, lambda)) $
以及半流方程 $Phi(s + t, lambda) = Phi(s, lambda) + Phi(t, Psi(s, lambda))$、$Psi(s + t, lambda) = Psi(t, Psi(s, lambda))$；它们在 $(0, infinity)$ 上解析，在 $[0, infinity)$ 上连续，并在 $t -> 0$ 时分别趋于 $0$ 与 $lambda$。

#theorem[平稳极限律][
设 $P$ 为保守参数组，$psi$ 为齐次方程 $psi' = cal(R)_P (psi)$ 的非负整体解。若 $cal(R)_P (lambda) < 0$ 对所有 $lambda > 0$ 成立，则自 $0$ 出发的解恒为零，而自 $u > 0$ 出发的解严格递减并保持正值，且有换元公式
$ integral_0^T cal(F)_P (psi(s)) dif s = integral_(psi(T))^u frac(cal(F)_P (lambda), -cal(R)_P (lambda)) dif lambda. $
保守 CBI 族的边际律收敛到某概率测度 $nu_infinity$ 的充分必要条件由 Keller–Ressel 与 Mijatović 的定理给出，极限分布的 Laplace 变换由上述 Riccati 流的长期行为显式确定。
]
#proof[次临界情形下 $psi$ 单调下降，换元公式把时间积分化为关于 $lambda$ 的积分；令 $T -> infinity$ 并使用单调收敛，即得平稳 Laplace 变换及其与收敛条件的等价性。]

#theorem[仿射债券市场的刻画与保守 CBI 过程的实现][
设 $((cal(F)_t), P, R)$ 是非负 càdlàg Markov 族，在 $t = 0^+$ 随机连续并满足 Feller 正则性。则它生成仿射债券市场，当且仅当它是某组容许参数 $P$ 的保守 CBI 族；此时贴现零息债券过程 $hat(P)^(A, B)(t, T) = e^(-integral_0^t R_s dif s - A(T - t) - B(T - t) R_t)$ 在每个 $P_x$ 下都是真鞅，参数组由该族唯一确定，且同参数的任意两个保守 CBI 族具有相同的边际律。反方向上，每个保守参数组都给出 Laplace 变换为 $e^(-phi(t, lambda) - x psi(t, lambda))$ 的 Markov 转移核，并通过 Kolmogorov 扩张与 Skorokhod 修正得到路径空间上的保守 CBI 过程。
]
#proof[充分性由条件贴现 Laplace 推移与指数检验函数的鞅问题结合 Feynman–Kac 公式给出；必要性则从债券的无穷小累积量机制出发，利用负二阶前向差分的完全单调性与 Hausdorff–Bernstein–Widder 定理恢复 Lévy–Khintchine 表示，从而得到唯一的容许参数组。实现部分先构造有限维链分布，再取射影极限，并借助有理上穿次数的 Doob 不等式得到 càdlàg 修正。]

上述条件都是锐利的：确定性轨线 $r_(a, b)(t, x) = e^(a t) x + b integral_0^t e^(a u) dif u$ 在 $b < 0$ 时自 $0$ 出发即取负值，故 $tilde(b) >= 0$ 不可放宽；满足 $R' = -R^2$ 的确定性非负 Markov 族不生成仿射债券市场，故漂移的仿射性不可省略；常值零过程不满足无穷远处的 Feller 衰减条件。
