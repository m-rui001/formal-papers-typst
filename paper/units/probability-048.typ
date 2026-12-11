== 连续 Itô 过程与 Feller 分支扩散

设 $(Omega, cal(F), P)$ 为概率空间，$(cal(F)_t)_(t >= 0)$ 为其滤流，$W$ 为关于该滤流几乎必然连续的前布朗运动。对实值过程 $X$ 与有限时域 $T$，记

$ X^*_T (omega) = sup_(p, q in bb(N), p/(q+1) <= T) abs(X_(p/(q+1))(omega)), $

即沿 $[0, T]$ 中的非负有理时刻取值所得的运行上确界；它逐点控制每个时刻的取值，并且关于 $omega$ 可测。

#definition[连续 $L^2$ Itô 过程][称过程 $X$ 关于 $(cal(F), W, P)$ 为连续 $L^2$ Itô 过程，若它连续且强可预测，并存在漂移系数 $mu$ 与扩散系数 $sigma$，使对几乎处处的轨道有

$ X_t = X_0 + integral_0^t mu_u dif u + integral_0^t sigma_u dif W_u, $

其中随机积分按 $L^2$ Itô 积分理解。]

每个这样的过程在任意时刻的取值属于 $L^2(P)$，并且对每个有限时域 $T >= 0$ 有 $(X^*_T)^2 in L^1(P)$。过程类对线性运算封闭：同一布朗运动驱动的两个过程之差仍是过程，其系数相应相减；加上确定性线性漂移 $c t$ 使漂移系数平移 $c$ 而扩散系数不变，且这一操作给出过程类上的等价关系。特别地，确定性仿射轨道 $X_t = x + c t$ 是漂移为 $c$、扩散为零的过程；而恒为零的过程在 $c > 0$ 时不是漂移为 $c$、扩散为零的过程。

#theorem[空间与时空 Itô 公式][设 $X$ 为漂移 $mu$、扩散 $sigma$ 的连续 $L^2$ Itô 过程。若 $f in C^2(bb(R))$ 的一阶与二阶导数有界且 $f''$ 一致连续，则在任意可测集 $A$ 上有集合积分形式的 Itô 公式

$ f(X_t) = f(X_0) + integral_0^t (f'(X_u) mu_u + 1/2 f''(X_u) sigma_u^2) dif u + integral_0^t f'(X_u) sigma_u dif W_u. $

对 $[s, t] times bb(R)$ 上满足二阶时间与三阶空间 Taylor 余项一致有界条件的有界连续检验函数 $(F, F_t, F_x, F_(x x))$，相应的时空 Itô 公式同样成立。取 $A = Omega$ 即得各自的期望形式。]

#proof[将检验函数沿过程作 Taylor 展开，余项由导数的有界性与一致连续性控制，再对 Itô 积分取极限即得；时空情形需同时展开时间与空间两个变量。]

#theorem[全局 Lipschitz 方程的适定性][设一维漂移与扩散系数满足全局 Lipschitz 条件，因而满足线性增长条件。则相应的 Itô 随机微分方程存在连续 $L^2$ 强解；解在有限时域上的运行上确界满足由 Gronwall 不等式给出的线性增长 $L^2$ 估计，且估计常数不依赖于 Lipschitz 常数；解唯一。]

#proof[以逐步逼近构造解，Lipschitz 条件给出二阶矩的 Gronwall 估计，同一估计也给出两个解之差的消失。]

#definition[Feller 分支与平方 Bessel 方程][设 $a, b, c in bb(R)$。称 $X$ 为系数 $(a, b, c)$ 的 Feller 分支方程（亦即 CIR 或平方 Bessel 型方程）的连续 $L^2$ Itô 解，若它是漂移为 $b X_t + c$、扩散为 $sqrt(2 a max(X_t, 0))$ 的连续 $L^2$ Itô 过程，即

$ dif X_t = (b X_t + c) dif t + sqrt(2 a max(X_t, 0)) dif W_t. $]

以下设 $b = 0$，$a >= 0$，$c >= 0$。令

$ psi_a(h, lambda) = lambda/(1 + a lambda h), quad Phi_(a, c)(h, lambda) = cases(e^(- c lambda h) & "若" a = 0, (1 + a lambda h)^(-c/a) & "若" a != 0), $

并对固定的 $t$ 置

$ F(r, x) = Phi_(a, c)(t - r, lambda) e^(- psi_a(t - r, lambda) x). $

#theorem[Laplace 检验函数与后向 Kolmogorov 方程][对 $a >= 0$，$c >= 0$，$lambda >= 0$ 与 $r <= t$，函数 $F$ 满足

$ partial_r F + c partial_x F + a x partial_(x x) F = 0, $

并且在 $r <= t$、$x >= 0$ 上有 $abs(F) <= 1$ 与 $abs(partial_r F) <= (a + c) lambda$；此外它满足时间上一致二阶、空间上一致二阶与三阶的 Taylor 余项估计。]

#proof[将 $psi_a$ 与 $Phi_(a, c)$ 的显式表达式代入并逐项求导即得方程；一致余项估计由各阶导数的显式表达式及其有界性推出。]

几乎必然连续的实值过程可典范地实现为 Skorokhod 路径空间中的连续路径：在某个可测集上它等于连续路径的嵌入，在其外取零值；逐点求值由示性函数给出，且当各坐标可测时该实现严格可测。于是过程的律成为路径空间上的概率测度。

#theorem[Feller 指数鞅恒等式与律唯一性][设 $a >= 0$，$c >= 0$，$X$ 为非负连续 $L^2$ Itô 解

$ dif X_t = c dif t + sqrt(2 a X_t^+) dif W_t. $

则过程 $F(u, X_u)$ 是指数鞅：对任意 $s <= u$、$lambda > 0$ 与 $A in cal(F)_s$ 有集合积分形式的 Laplace 鞅恒等式，对任意有限过去网格 $t_1, dots, t_r <= s <= u$ 有有限维指数鞅恒等式。因此，若两个这样的解均自 $0$ 出发，则它们在路径空间上的律相同。]

#proof[将上一条定理代入时空 Itô 公式，随机积分项消失而得鞅恒等式；有限维情形取乘积后，利用非负象限上 Laplace 变换对概率测度的唯一性，即得路径律的唯一性。]

最后，恒为零的过程在 $a = c = 0$ 时是退化的解并满足上述恒等式，而在 $a = 0$、$c > 0$ 时不满足，说明条件是精确的。
