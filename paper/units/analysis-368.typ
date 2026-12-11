== 加权历史空间、闭增生形式与半群稳定化

设 $H$ 为实 Hilbert 空间，$kappa : [0, infinity) -> (0, infinity)$ 为连续、可积、严格为正且单调不增的记忆核。加权历史空间 $L^2_kappa((0, infinity); H)$ 是关于测度 $kappa(s) dif s$ 的平方可积函数空间，内积为 $lr(chevron.l eta, xi chevron.r) = integral_0^infinity kappa(s) lr(chevron.l eta(s), xi(s) chevron.r) dif s$。常数嵌入与加权积分映射都是有界算子，指数 Volterra 算子 $V f(s) = integral_0^s e^(y - s) f(y) dif y$ 的范数不超过 $1$。

#definition[加权历史空间与历史移位算子][
设 $kappa$ 为上述记忆核。历史移位算子 $T$ 由 $T eta = - eta_s$ 给出，其定义域 $D(T)$ 由 $L^2_kappa((0, infinity); H)$ 中具有弱导数 $eta_s in L^2_kappa((0, infinity); H)$ 且在 $s = 0$ 处迹为零的元素组成，等价地，$eta(s) = integral_0^s eta_s(y) dif y$ 几乎处处成立。
]

若核还满足指数衰减条件，即存在 $delta > 0$ 使 $kappa'(s) <= - delta kappa(s)$（$s > 0$），则对 $eta in D(T)$ 有分部积分恒等式 $integral_0^infinity kappa(s) (T eta)(s) dif s = integral_0^infinity kappa'(s) eta(s) dif s$ 及相应的 Cauchy–Schwarz 型估计。

#proposition[移位算子的耗散性与预解式][
设核满足指数衰减条件。则对每个 $eta in D(T)$，
$ lr(chevron.l T eta, eta chevron.r) = frac(1, 2) integral_0^infinity kappa'(s) norm(eta(s))^2 dif s <= - frac(delta, 2) norm(eta)^2, $
特别地 $T$ 是耗散算子。对任意 $theta in H$ 与 $f in L^2_kappa((0, infinity); H)$，函数
$ eta(s) = (1 - e^(-s)) theta + integral_0^s e^(y - s) f(y) dif y $
属于 $D(T)$，并满足 $eta - T eta = theta + f$。
]

#proof[
耗散恒等式由弱导数的定义与 $s = 0$ 处迹为零对加权积分作分部积分得到；预解式则是沿特征线积分并利用边界迹条件直接解出。
]

边界迹条件不可省：对核 $kappa(s) = e^(-s)$，常值函数 $eta(s) = 1$ 属于 $L^2_kappa$ 却不属于 $D(T)$，而 $eta(s) = 1 - e^(-s)$ 属于 $D(T)$ 且 $lr(chevron.l T eta, eta chevron.r) = - 1/6 < 0$；频率 $omega != 0$ 的周期模态 $(i omega)^(-1)(1 - e^(- i omega s)) z$ 的实部与虚部同样落在 $D(T)$ 中。

设 $X$ 为实 Banach 空间，$S$ 为其上的强连续半群，$A$ 为生成元。半线性问题 $u'(t) = A u(t) + f(t, u(t))$，$u(0) = x$ 的温和解是指在 $[0, T]$ 上连续且满足 $u(t) = S(t) x + integral_0^t S(t - s) f(s, u(s)) dif s$ 的函数；把时间截断到 $[0, T]$ 即可把这样的解延拓为 $(0, infinity)$ 上的非齐次温和解。

#theorem[Carathéodory–Bielecki 适定性][
设 $X$ 为实 Banach 空间，$S$ 为强连续半群，$T >= 0$。若 $f : [0, T] times X -> X$ 满足 Carathéodory 条件，并且对每条连续轨道存在 $mu in L^1([0, T])$ 使
$ norm(f(s, x_1) - f(s, x_2)) <= mu(s) norm(x_1 - x_2), $
则对每个初值 $x in X$，上述半线性问题在 $[0, T]$ 上存在唯一温和解。
]

#proof[
对 $L^1$ 权作 Bielecki 变换把积分算子变成压缩映射，再用不动点定理得到存在唯一性；全局 Lipschitz 的自治情形是其特例。
]

Lipschitz 条件不可减弱：在 $X = bb(R)$、$A = 0$ 时，非线性项 $g(y) = 2 sqrt(max(y, 0))$ 初值为零时同时有 $u_1 = 0$ 与 $u_2(t) = t^2$ 两个温和解。若 $S$ 为实 Hilbert 空间上的压缩半群，Yosida 正则化给出的二次型能量估计还推出平移后的指数衰减界、耗散稳定性与唯一性及均匀逼近适定性。

复 Hilbert 空间上的闭增生形式是扇形算子与压缩半群的标准来源。

#definition[闭增生形式][
复 Hilbert 空间 $H$ 上的稠定半双线性形式 $a$ 称为闭增生形式，若对一切 $u in D(a)$ 有 $op("Re") a(u, u) >= 0$，且 $D(a)$ 关于形式范数 $norm(u)_a = sqrt(op("Re") a(u, u) + norm(u)^2)$ 完备。若存在 $delta > 0$ 使 $delta norm(u)^2 <= op("Re") a(u, u)$，则称 $a$ 是 $delta$-强制的。
]

形式范数由内积 $lr(chevron.l u, v chevron.r)_a = (a(v, u) + overline(a(u, v))) / 2 + lr(chevron.l u, v chevron.r)$ 诱导。取伴随形式与作非负平移都保持闭增生性，且平移量 $kappa > 0$ 时得到 $kappa$-强制形式。

#theorem[Kato 第一表示定理][
设 $a$ 为复 Hilbert 空间 $H$ 上的闭增生形式。则存在闭稠定算子 $L$，使得 $u in D(L)$ 当且仅当 $u in D(a)$ 且存在 $F in H$，使对一切 $v in D(a)$，$a(u, v)$ 由 $F$ 与 $v$ 的内积给出，此时 $L u = F$。算子 $-L$ 生成强连续压缩半群，其复生成元即 $-L$；$L$ 的伴随恰为伴随形式 $a^*(u, v) = overline(a(v, u))$ 所关联的算子。若 $a$ 是强制的，则 $L$ 是角度严格小于 $pi/2$ 的扇形算子，一般情形下 $L$ 是角度为 $pi/2$ 的扇形算子。
]

#proof[
闭性与稠密性由形式范数下的完备性与稠密性推出，m-耗散性来自正平移预解式的存在；扇形性则由 $L + lambda I$ 的数值域估计得到。
]

在 Hilbert 空间上，闭稠定算子 $A$ 满足 $A^(**) = A$ 与 $R(overline(z), A^*) = R(z, A)^*$，因而预解集关于共轭对称且预解式范数不变。复线性强连续半群的伴随半群仍为复线性，其生成元正是生成元的伴随。

#theorem[Prüss 增长横坐标定理][
设 $S$ 为复 Hilbert 空间 $H$ 上的复线性强连续半群，$A$ 为其生成元。若存在 $omega_0 in bb(R)$，使半平面 $lr(\{ z in bb(C) | omega_0 < op("Re") z \})$ 含于 $A$ 的预解集，且预解式在该半平面上一致有界，则对每个 $r > omega_0$ 存在 $M$ 使 $norm(S(t)) <= M e^(r t)$（$t >= 0$）。因此 $S$ 的增长横坐标等于使这一条件成立的 $omega$ 的下确界。
]

#proof[
先由平方预解式的 Laplace 表示与竖直线上的 Plancherel 估计得到预解式的 $L^2$ 界，再利用半平面上的解析性与一致有界性把该界转成半群的指数增长界。
]

可观测性理论在复 Hilbert 空间的状态空间 $X$ 与输出空间 $Y$ 上展开。观测算子 $C : D(A) -> Y$ 称为图有界的，若存在 $K >= 0$ 使 $norm(C x) <= K (norm(x) + norm(A x))$；图有界性保证轨道输出连续且局部可积，可容许性刻画输出的长时间平方可积性。Hautus 判别由 Lyapunov 不等式推出扰动半平面上的可观测性，并给出 Russell–Weiss 型频域判据。

#theorem[Slemrod–Komornik 快速指数稳定化][
设 $U(t)$ 为复 Hilbert 空间 $H$ 上的酉强连续群，$B : E -> H$ 为有界算子，并在 $[0, T]$ 上具有精确可观测性：存在 $delta > 0$ 使
$ delta^2 norm(phi)^2 <= integral_0^T norm(B^* U(- tau) phi)^2 dif tau. $
则对任意给定的 $lambda > 0$，加权 Gram 算子
$ D_(T, lambda) phi = integral_0^T e^(- 2 lambda tau) U(- tau) B B^* U(- tau)^* phi dif tau $
是可逆的有界算子，反馈 $K = - B^* D_(T, lambda)^(-1)$ 使闭环系统以速率 $lambda$ 指数稳定。
]

#proof[
可观测性给出 $D_(T, lambda)$ 的强制性，从而可逆；关键步骤是生成元与 $D_(T, lambda)^(-1)$ 的换位 Lyapunov 恒等式，由其平方型形式得到闭环能量的负定估计。
]

该构造可限制到 $U$ 不变的闭子空间上，从而在模去守恒模态后得到同样的快速稳定化；$bb(C)^2$ 上的相位旋转群 $U(t)(z_0, z_1) = (z_0, e^(i t) z_1)$ 即为一例。
