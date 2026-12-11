== 变形指数函数、时序级数与周期 Green 算子

设 $p in bb(C)$ 且 $norm(p) <= 1$。Mahler 的变形指数函数由幂级数
$ f_p (z) = sum_(j=0)^infinity frac(p^(binom(j, 2)), j!) z^j $
定义。此时级数在全平面绝对收敛，$f_p$ 为整函数并关于 $(p, z)$ 联合连续；$f_0 (z) = 1 + z$，$f_1 (z) = e^z$，$f_(-1) (z) = cos z + sin z$。逐项求导给出延迟方程 $f_p' (z) = f_p (p z)$，更一般地
$ frac(d^n, dif t^n) f_a (b t) = a^(binom(n, 2)) b^n f_a (a^n b t) . $
其增长受 $norm(f_p (z)) <= e^(norm(z))$ 控制，增长阶不超过 $1$；当 $norm(p) < 1$ 时增长阶为零。

#theorem[延迟方程的全局唯一性][
设 $norm(p) <= 1$。整函数 $y$ 满足 $y' (z) = y(p z)$ 且 $y(0) = 1$ 当且仅当 $y = f_p$。
]
#proof[反复求导可知 $y$ 在原点的 $k$ 阶导数为 $p^(binom(k, 2))$，与 $f_p$ 的 Taylor 系数一致。]

$f_p$ 的有限逼近是二项变形多项式
$ F_(N, p) (X) = sum_(j=0)^N binom(N, j) p^(binom(j, 2)) X^j , $
它满足两尺度递推 $F_(N+1, p) (X) = F_(N, p) (X) + X F_(N, p) (p X)$。当 $0 < p < 1$ 时，对 $N$ 归纳可知 $F_(N, p)$ 有 $N$ 个单负实根 $r_0 > r_1 > dots > r_(N-1)$，相邻根严格分离：$r_(i+1) < r_i / p$。令 $c_(N, i) = -1 / (N r_i)$，则
$ F_(N, p) (z / N) = product_(i=0)^(N-1) (1 + c_(N, i) z) , quad sum_(i=0)^(N-1) c_(N, i) = 1 , quad c_(N, i+1) < p c_(N, i) . $

#theorem[Hadamard 乘积分解][
设 $0 < p < 1$。存在严格递减的正数序列 $(c_i)_(i in bb(N))$，满足 $c_(i+1) <= p c_i$、$sum_i c_i = 1$ 与 $sum_i c_i^2 = 1 - p$，使
$ f_p (z) = product_(i=0)^infinity (1 + c_i z) . $
于是 $f_p$ 的零点恰为负实数 $a_i = -1 / c_i$，且全为单根；最大倒数根满足 $c_0 >= 1 - p$。
]
#proof[由 $F_(N, p) (z / N) arrow.r f_p (z)$ 的局部一致收敛以及倒数根的几何衰减界，用序列紧性取极限即得。]

$f_p$ 的 $k$ 次 Taylor 截断 $f_(p, k) (X) = sum_(j=0)^k frac(p^(binom(j, 2)), j!) X^j$ 在 $0 < p <= 1/4$ 时满足严格 $4$-对数凹性，因而由 Kurtz 判据分裂为 $k$ 个单负实根；写成 $product_(i=0)^(k-1) (1 + c_i X)$ 时仍有 $c_0 >= 1 - p$。反之，若 $p > 1/2$ 且 $k >= 2$，则 $f_(p, k)$ 必有非实根。

#definition[Peano–Baker 级数][
设 $B$ 为含单位元的完备实 Banach 代数，$p : bb(R) -> B$ 在 $[0, b]$ 上有界且可积。令
$ E_p (t) = sum_(k=0)^infinity I_k (t) , $
其中 $I_0 = 1$，$I_k (t)$ 是乘积 $p(s_1) p(s_2) dots p(s_k)$ 在 $0 <= s_k <= dots <= s_1 <= t$ 上的逐次积分；以 $E_p^("op")$ 记乘法次序相反的级数。
]

#theorem[Volterra 方程与 Liouville–Jacobi 公式][
级数在 $[0, b]$ 上一致收敛，其和连续并满足 $E_p (t) = 1 + integral_0^t p(s) E_p (s) dif s$，该积分方程的连续解唯一。$E_p$ 几乎处处可微且 $E_p' (t) = p(t) E_p (t)$，$p$ 连续时逐点成立。若 $p$ 取值于矩阵代数，则
$ op("det") E_p (t) = exp lr(( integral_0^t op("tr") p(s) dif s )) . $
]

以 $-p$ 替换 $p$ 的级数与反向级数互为逆元；若 $p(t)$ 与 $integral_0^t p$ 交换，则 $E_p^("op") (t) = exp(integral_0^t p(s) dif s)$，而连续的不交换路径说明该等式一般不成立。由此得到非齐次线性方程 $U' = A(t) U + F(t)$、$U(0) = C$ 的常数变易解
$ U(t) = E_A (t) lr(( C + integral_0^t E_(-A) (s) F(s) dif s )) , $
它在 Carathéodory 意义下唯一，系数连续时为古典 $C^1$ 解；矩阵情形中，两侧 Sylvester 方程 $U' = A U + U B + P$ 由两个方向的级数组合求解，而严格下三角块路径的级数在第二项处截断，给出闭式解。

矩形矩阵 Riccati 方程 $W' + W P W + W B - A W - Q = 0$、$W(0) = W_0$ 通过 Radon 分块线性化求解。令 $cal(M)(t) = mat(delim: "(", A(t), Q(t); P(t), B(t))$，并写
$ mat(delim: "(", W_1(x); W_2(x)) = E_(cal(M)) (x) mat(delim: "(", W_0; 1) . $
则 $W_1 W_2^(-1)$ 是 Carathéodory 解；反之，该初值问题在 $[0, x_0]$ 上有解当且仅当 $W_2$ 在其上处处可逆，此时解唯一并等于 $W_1 W_2^(-1)$。对偶的线性化给出相容恒等式 $U_2 W_1 = U_1 W_2$ 与 $op("det") U_2 = exp(-integral_0^x (op("tr") A + op("tr") B)) op("det") W_2$。已知满足 $Y(0) = 0$ 的特解时，规范变换把方程化为齐次二次方程 $U' + U R U = 0$，其中 $R(t) = E^("op")_(-(B + P Y)) (t) P(t) E_(A - Y P) (t)$，解由 $W_0$ 与 $1 + integral_0^x R$ 构成的 Möbius 公式给出，其存在性等价于该分母的可逆性。标量与 $1 times 2$ 的例子表明解可在有限时刻爆破，而取 $Q = -1$ 的例子显示特解爆破时其他解仍可整体存在。

转向周期问题。记 $chevron.l f chevron.r_T = frac(1, T) integral_0^T f(t) dif t$。周期函数导数的平均为零；对凸函数 $g$ 有周期 Jensen 不等式 $g(chevron.l u chevron.r_T) <= chevron.l g(u(t)) chevron.r_T$，$g$ 严格凸且 $u$ 非常数时严格成立，并伴随相应的 Bregman 恒等式；单调函数的扩张割线斜率处处非负，局部 $C^3$ 函数的二次 Taylor 余项有双侧估计。对标量滤波方程 $z' = -a z + p$，当 $0 < T$、$0 < a$、$p$ 连续且 $T$-周期时，唯一的 $T$-周期响应为
$ z(t) = frac(1, 1 - e^(-a T)) integral_0^T e^(-a u) p(t - u) dif u , $
并满足 $chevron.l z chevron.r_T = a^(-1) chevron.l p chevron.r_T$；正弦输入被映为同频正弦，算子关于参数可微。条件 $a > 0$ 不可去：$a = 0$、$p equiv 1$ 时不存在 $2 pi$-周期解。

最后考虑二阶方程 $u'' + p u' + l u = h$，其中 $p, l, h$ 连续且 $omega$-周期。称算子在周期 $omega$ 处非共振，若伴随一阶系统的发展算子 $Psi$ 满足 $1 - Psi(omega)$ 可逆；这等价于齐次方程只有零的 $omega$-周期解。

#theorem[周期 Green 算子][
在非共振条件下，存在关于 $(t, s)$ 联合连续、关于 $t$ 以 $omega$ 为周期的核 $G(t, s)$，其时间导数在对角线上有单位跳跃 $partial_t G(t, t^+) - partial_t G(t, t^-) = 1$，使得
$ u(t) = integral_0^omega G(t, s) h(s) dif s $
是方程唯一的 $omega$-周期 $C^2$ 解。
]
#proof[把二阶方程写成伴随一阶系统，用预解式 $(1 - Psi(omega))^(-1)$ 修正自由传播子即得分段核。]

若 $G$ 在 $[0, omega]^2$ 上为正，则非负强迫被映入正锥，并得到逐点下界与 $C^1$ 稳定性估计。正性有两类充分条件：算子分解为 $(u' + a_1 u)' + a_2 (u' + a_1 u)$ 且 $integral_0^omega a_1 > 0$、$integral_0^omega a_2 > 0$；或 Chu–Fan–Torres 条件 $0 <= integral_0^omega l(t) w_p (t) w_(1, -p) (t) dif t$ 且 $lr(( integral_t^(t+omega) w_(-p) )) lr(( integral_t^(t+omega) l^+ w_p )) <= 4$，其中 $w_q (t) = exp(integral_0^t q)$，$w_(1, q) (t) = w_q (omega) integral_0^t w_q + integral_t^omega w_q$。

#example[无阻尼常系数情形][
对 $u'' + xi^2 u = h$（$xi > 0$），非共振等价于 $sin(xi omega / 2) != 0$，此时
$ G(t, s) = cases(frac(cos(xi (t - s - omega / 2)), 2 xi sin(xi omega / 2)) & "若" s <= t, frac(cos(xi (t - s + omega / 2)), 2 xi sin(xi omega / 2)) & "否则") . $
当 $0 < xi < pi / omega$ 时 $G$ 在 $[0, omega]^2$ 上严格为正；当 $xi = pi / omega$ 时仍非共振但 $G(0, 0) = 0$，故这一正性条件是尖锐的。
]
