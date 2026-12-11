== 共振振子、黎曼收缩与一维谱边值问题

设 $f, g : bb(R) -> bb(R)$ 连续，$e$ 是以 $2 pi$ 为周期的连续函数，$n >= 1$ 为整数。考虑受迫共振 Liénard 方程
$ x'' + f(x) x' + g(x) + n^2 x = e(t) . $
记 $F(x) = integral_0^x f(z) dif z$，并定义第 $n$ 阶 Fourier 系数与振幅
$ a_n = integral_0^(2 pi) e(t) cos(n t) dif t , quad b_n = integral_0^(2 pi) e(t) sin(n t) dif t , quad A_n = sqrt(a_n^2 + b_n^2) . $

#definition[共振 Liénard 振子][
若 $x$ 在 $bb(R)$ 上二阶连续可微且逐点满足上述方程，则称 $x$ 为整体经典解；若它还以 $2 pi$ 为周期，则称为周期解。取 $delta in [0, 2 pi)$ 使 $a_n cos(n t) + b_n sin(n t) = A_n cos(n t - delta)$。沿解定义 Liénard 能量与相位对齐的 Lyapunov 泛函
$ E(x, v) = frac(n^2 x^2 + (v + F(x))^2, 2) , quad V(x, v) = (v + F(x)) cos delta - n x sin delta . $
]

#theorem[共振发散][
设 $F$ 与 $g$ 有界，且
$ 2 n (op("sup") F - op("inf") F) + 2 (op("sup") g - op("inf") g) <= A_n . $
则方程的每个整体经典解满足 $x(t)^2 + x'(t)^2 -> infinity$，当 $t -> plus.minus infinity$。
]

#proof[
在一个周期上对 $V$ 分部积分，周期解的边界项恒等相消；利用 $integral_0^(2 pi) abs(cos(n t - delta)) dif t = 4$ 以及在余弦正、负位集上的严格积分分裂估计，可得 $V$ 沿解严格增加。再由离散发散引理得到周期点处 $x(2 pi k)^2 + x'(2 pi k)^2 -> infinity$，最后借助能量与相空间的双侧 Grönwall 估计过渡到连续时间。
]

线性部分可在圆周上显式求逆：当 $a > 0$ 时，$u' + a u = h$ 的周期解为
$ u(t) = frac(1, 1 - e^(-2 pi a)) integral_0^(2 pi) e^(-a s) h(t - s) dif s , $
且 $norm(u)_infinity <= norm(h)_infinity / a$；对位移频率 $omega_n = sqrt(n^2 + 1/2)$，$u'' + omega_n^2 u = h$ 的周期解由核 $cos(omega_n (pi - s))$ 的卷积给出，此处 $omega_n^2$ 不是整数，故 $sin(omega_n pi) != 0$。

#proposition[共振补的一致先验界][
设 $P_n$ 是到 $n$ 阶谐波平面 $lr([cos(n t), sin(n t)])$ 的 $L^2$ 正交投影，$Q_n x = x - P_n x$。若 $0 <= mu <= 1/2$，$x$ 是 $x'' + (n^2 + mu) x = h$ 的 $2 pi$-周期二阶连续可微解，且 $abs(h) <= M$，则 $abs(Q_n x (t)) <= (1 + 2 pi) M$。阻尼形式 $x'' + c x' + n^2 x = p' + q$ 有相应的界，只依赖于 $norm(p)_infinity$ 与 $norm(q)_infinity$。
]

#proof[
投影保持周期性并消去第 $plus.minus n$ 阶系数，其余频率的系数不变；结合 Parseval 恒等式与一维周期 Sobolev 嵌入
$ abs(u(t)) <= sqrt(frac(1, 2 pi) integral_0^(2 pi) u^2 dif t) + 2 pi sqrt(frac(1, 2 pi) integral_0^(2 pi) (u')^2 dif t) $
即得所述界。
]

一致有界且导数一致有界的周期函数族在圆周上相对紧，这给出有界解列的紧性判据。

#definition[黎曼收缩度量][
设 $M(x)$ 是对称矩阵场，存在 $a > 0$ 使 $a norm(v)^2 <= chevron.l v, M(x) v chevron.r$ 对一切 $x, v$ 成立。若向量场 $f$ 一阶连续可微，且其黎曼收缩算子
$ C(x) = J_f(x)^T M(x) + M(x) J_f(x) + (D_(f(x)) M)(x) $
满足 $C(x) <= -beta M(x)$，其中 $beta > 0$，则称 $f$ 以速率 $beta$ 关于 $M$ 收缩。
]

欧氏对数范数 $mu_2(A) = op("sup")_(norm(x) = 1) chevron.l x, A x chevron.r$ 等于对称部分的最大特征值，并对 Loewner 序单调。收缩性在连续线性等价下不变；若含参向量场关于同一度量一致收缩，则原点全局指数稳定，且受迫系统对每个容许周期输入存在唯一周期解，轨道指数收敛于它。恒等度量下 $f(x) = -x$ 以速率 $2$ 收缩，而 $f(x) = x$ 不可能关于任何度量场收缩。

再设 $a < b$，$p$ 在 $[a, b]$ 上一阶连续可微，$r, w$ 连续，且 $p > 0$、$w > 0$。考虑正则双边 Robin 问题
$ (p u')' + (r - lambda w) u = 0 , quad p(a) u'(a) + kappa_a u(a) = 0 , quad p(b) u'(b) - kappa_b u(b) = 0 , $
其 Rayleigh 分子为
$ cal(N)(v) = kappa_a v(a)^2 + kappa_b v(b)^2 + integral_a^b lr(( r v^2 - p (v')^2 )) dif x . $

#theorem[主特征对][
在上述正则条件下，存在唯一的实数 $lambda_0$ 与在 $[a, b]$ 上严格正的二阶连续可微函数 $phi_0$，满足边值问题及归一化 $integral_a^b w phi_0^2 dif x = 1$。它满足 $lambda_0 = cal(N)(phi_0)$，且对任意一阶连续可微的 $v$ 有
$ cal(N)(v) <= lambda_0 integral_a^b w v^2 dif x . $
此外，每个非平凡特征对 $(lambda, u)$ 满足 $lambda <= lambda_0$；若 $u$ 在 $(a, b)$ 上为正，则 $lambda = lambda_0$，归一化后 $u = phi_0$。
]

#proof[
存在性由 Prüfer 相位打靶给出：线性传播子生成相位函数，其单调性给出唯一的打靶值，并由此得到严格正的主特征函数。Rayleigh 恒等式来自对 $u$ 乘以方程后分部积分并代入边界条件；Picone 缺陷恒等式把 $lambda_0 integral w v^2 - cal(N)(v)$ 写成 $p$ 乘以某个平方的非负积分，从而给出变分极大性与谱极大性；正特征函数的唯一性则由 Lagrange–Wronskian 正交关系推出。
]

主特征值对系数 $p, r, w$、边界参数 $kappa_a, kappa_b$ 与端点 $a, b$ 的同时变化联合连续，主特征函数及其导数在移动区间上一致收敛；进一步，$lambda_0$ 关于端点与参数联合一阶连续可微，端点与参数导数由 Kong–Zettl 与 Hellmann–Feynman 公式给出。常系数 Neumann 问题给出 $lambda_0 = c$ 与常值特征函数；区间 $[-1, 1]$ 上取 $kappa_a = kappa_b = tanh 1$ 时，$lambda_0 = 1$ 而 $phi_0 = cosh$。当 $a -> b$ 且 $kappa_a + kappa_b > 0$ 时 $lambda_0$ 可发散，故条件 $a < b$ 不可省去。

最后设势 $Q : bb(R) -> bb(C)$ 满足 $(1 + abs(x)) Q(x)$ 在 $bb(R)$ 上可积。称 $y$ 为 $-y'' + Q y = rho^2 y$ 的 Carathéodory 解，若 $y$ 可微、$y'$ 连续且
$ y'(b) - y'(a) = integral_a^b (Q(t) - rho^2) y(t) dif t . $
这类解对线性组合、取负、共轭与空间反射封闭；其 Wronskian 恒为常数，并由此得到初值问题的唯一性。

#theorem[Jost 解][
设 $rho in bb(C)$ 且 $op("Im") rho >= 0$。存在右 Levin 变换核 $A^+(x, t)$，$x <= t$，使得
$ f^+(x, rho) = e^(i rho x) + integral_x^infinity A^+(x, t) e^(i rho t) dif t $
是方程的 Carathéodory 解，且当 $x -> infinity$ 时 $f^+(x, rho) e^(-i rho x) -> 1$、$(f^+)'(x, rho) e^(-i rho x) -> i rho$。左 Jost 解由对势 $Q(-x)$ 作反射得到。凡满足同一渐近条件的解必等于 $f^+$。
]

#proof[
变换核由特征 Goursat–Volterra 级数构造，满足相应的积分方程，且对角值为 $A^+(x, x) = frac(1, 2) integral_x^infinity Q(s) dif s$；边界射线上的绝对连续性使得可以微分积分表示并验证方程。唯一性由 Wronskian 的恒定性与 $x -> infinity$ 时的极限条件得到。零势时 $f^+ = e^(i rho x)$；而 $e^(i rho x) + e^(-i rho x)$ 虽是自由解却不满足右 Jost 条件，说明该渐近条件是本质的。
]
