== 马尔可夫型倒向随机微分方程：鞅方程、半线性偏微分方程与 Feynman–Kac 桥

设 $(Omega, (cal(F)_t)_(t >= 0), P)$ 为带滤子的测度空间，$T > 0$ 为终端时刻。给定终端变量 $xi$ 与驱动 $g(s, omega, y)$，倒向鞅方程刻画的是这样一对过程 $(Y, M)$：$Y$ 适应，$M$ 为初值为零的鞅，而下式对一切 $0 <= t <= T$ 成立。

#definition[倒向鞅方程][
  称 $(Y, M)$ 是终端条件为 $xi$、驱动为 $g$ 的倒向鞅方程在 $[0, T]$ 上的解，如果
  $ Y_t = xi + integral_t^T g(s, omega, Y_s) dif s - (M_T - M_t) $
  对一切 $0 <= t <= T$ 几乎处处成立。
]

与之相配的补偿过程为 $N_t^(g, Y) = Y_t + integral_0^t g(s, omega, Y_s) dif s$，方程等价于 $N_r^(g, Y) - N_t^(g, Y) = M_r - M_t$（$0 <= t <= r <= T$）。特别地 $Y_T = xi$ 几乎处处，并且对任意中间时刻 $r$，同一对 $(Y, M)$ 也是 $[0, r]$ 上以 $Y_r$ 为终端条件的解，这正是动态规划形式的来源。

#theorem[条件期望表示][
  设 $xi in L^1(P)$ 且滤子为 $sigma$-有限。则对每个 $t <= T$，
  $ Y_t = E_P lr([ xi + integral_t^T g(s, ., Y_s) dif s | cal(F)_t ]) $
  几乎处处成立。对 $cal(F)_t$-可测事件作集合积分并在有限测度空间上取期望，可得相应的无条件恒等式；驱动为零时，$Y$ 即 Doob 条件期望过程 $t mapsto E_P lr([ xi | cal(F)_("min"(t, T)) ])$。
]

线性贴现驱动 $g_"lin"(t, omega, y) = - r(t) y$ 给出债券计价物形式与指数贴现因子形式两种条件期望定价表示。若短率 $r$ 连续，则解可写成终端值经贴现后的条件期望。

#theorem[Grönwall 稳定性与唯一性][
  设 $(Y_1, M_1)$ 与 $(Y_2, M_2)$ 分别为 $(xi_1, g_1)$ 与 $(xi_2, g_2)$ 在有限测度空间上的解，且 $g_1$ 关于 $y$ 一致 Lipschitz。记驱动偏差的积分型 $L^1(P)$ 度量为
  $ D = integral_Omega integral_0^T abs(g_1(s, omega, Y_1(s)) - g_2(s, omega, Y_1(s))) dif s dif P . $
  则 $E_P abs(Y_1(t) - Y_2(t))$ 由 $E_P abs(xi_1 - xi_2)$ 与 $D$ 经 Grönwall 不等式控制。特别地，若 $xi_1 = xi_2$ 几乎处处且驱动相同，则 $Y_1 = Y_2$ 几乎处处，鞅增量也相同。
]

同样的论证给出几乎处处的单调比较原理：当终端值与驱动按逐点序关系比较时，相应解也按同一序关系比较。

半线性倒向抛物方程是上述方程的马尔可夫型偏微分方程对应物。设 $b$、$sigma$ 分别为时空漂移与波动率，记 $cal(Z)_sigma(u)(t, x) = sigma(t, x) u_x(t, x)$，即与波动率相乘的空间梯度。

#definition[半线性倒向抛物方程][
  对时空函数 $u$，令
  $ cal(R)_(b, sigma, g)(u)(t, x) = partial_t u(t, x) + b(t, x) u_x(t, x) + frac(sigma(t, x)^2, 2) u_(x x)(t, x) + g(t, x, u(t, x), cal(Z)_sigma(u)(t, x)) . $
  若 $u$ 在 $[0, T] times bb(R)$ 上连续，并在 $(0, T) times bb(R)$ 上关于 $x$ 二阶连续可微、关于 $t$ 可微，满足 $cal(R)_(b, sigma, g)(u) = 0$ 且 $u(T, .) = Phi$，则称 $u$ 为终端值 Cauchy 问题的经典解；把等号换成相应的不等号，即得经典下解与上解。$u$ 是经典解当且仅当它同时是下解与上解。
]

指数贴现规范变换 $u_rho(t, x) = "exp"(- rho (T - t)) u(t, x)$ 配合驱动 $g_rho(t, x, y, z) = "exp"(- rho (T - t)) g(t, x, "exp"(rho (T - t)) y, "exp"(rho (T - t)) z) - rho y$ 满足残差的协变性 $cal(R)_(b, sigma, g_rho)(u_rho)(t, x) = "exp"(- rho (T - t)) cal(R)_(b, sigma, g)(u)(t, x)$，因而保持经典解。

#theorem[整直线比较原理与唯一性][
  设 $abs(sigma(t, x)) <= M_sigma (1 + abs(x))$，$abs(b(t, x)) <= beta (1 + abs(x))$，且 $g_2$ 关于 $(y, z)$ 全局 Lipschitz。若 $u_1$ 是 $(b, sigma, g_1, Phi_1)$ 的经典下解，$u_2$ 是 $(b, sigma, g_2, Phi_2)$ 的经典上解，且 $Phi_1 <= Phi_2$、$g_1 <= g_2$，则 $u_1 <= u_2$ 于 $[0, T] times bb(R)$。特别地，在同一组线性增长与全局 Lipschitz 条件下，经典终端值解唯一。
]

对二次梯度驱动 $g_theta(t, x, y, z) = c(t, x) + frac(theta, 2) z^2$，Kobylanski 指数变换 $cal(E)_theta(u)(t, x) = "exp"(theta u(t, x))$ 及其逆 $cal(L)_theta(v)(t, x) = theta^(-1) log v(t, x)$ 把二次问题化为线性势驱动 $v mapsto theta c(t, x) v$ 的问题；对 $theta != 0$，经典终端值解在两种表述之间一一对应。常系数情形下的仿射行波
$ u(t, x) = gamma_0 + alpha x + (alpha b_0 + c_0 + frac(theta, 2) alpha^2 sigma_0^2) (T - t) $
是仿射终端收益的经典解。

偏微分方程与倒向鞅方程经由一维扩散连接。记时空 Itô 生成元 $cal(G)_(b, sigma)(u) = partial_t u + cal(A)_(b(t, .), sigma(t, .)) u(t, .)$，其 Dynkin 补偿过程为
$ u(t, X_t) - u(0, X_0) - integral_0^t cal(G)_(b, sigma)(u)(s, X_s) dif s . $

#theorem[非线性 Feynman–Kac 表示][
  设 $u$ 为 $(b, sigma, g, Phi)$ 的经典解，且上述 Dynkin 补偿过程沿 $X$ 为鞅。令
  $ Y^u_t = u("min"(t, T), X_("min"(t, T))) , quad Z^u_t = cal(Z)_sigma(u)("min"(t, T), X_("min"(t, T))) , $
  并令 $hat(g)_u(s, omega, y) = g(s, X_s(omega), y, Z^u_s(omega))$。则 $(Y^u, M)$ 是终端条件为 $Phi(X_T)$、驱动为 $hat(g)_u$ 的倒向鞅方程的解，且
  $ Y^u_t = E_P lr([ Phi(X_T) + integral_t^T g(s, X_s, Y^u_s, Z^u_s) dif s | cal(F)_t ]) $
  沿轨道几乎处处成立。反之，若残差 $cal(R)_(b, sigma, g)(u)$ 在 $[0, T) times bb(R)$ 上连续，并沿几乎所有轨道几乎处处为零，则 $u$ 是 $[0, T) times bb(R)$ 上的解。
]

时空生成元满足 carré du champ 恒等式 $cal(G)_(b, sigma)(u^2) - 2 u cal(G)_(b, sigma)(u) = cal(Z)_sigma(u)^2$，由此得到控制过程 $Z^u$ 的二阶矩差分能量恒等式及其二次变差与鞅增量正交的形式。

作为例子，取物理测度下的 Black–Scholes 对冲驱动
$ g_"BS"(t, s, y, z) = - r y - frac(mu - r, sigma_0) z . $
当 $sigma_0 != 0$ 时，相应的倒向鞅方程与半线性偏微分方程等价；对任意物理漂移 $mu$、$s > 0$、$K > 0$ 与 $t < T$，看涨期权价格是这一对冲方程在 $(t, s)$ 处的经典解。
