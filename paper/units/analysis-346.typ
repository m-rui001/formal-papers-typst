== 稳定序列核与广义表示定理

设 $K : bb(N) times bb(N) -> bb(R)$ 为实序列核。称 $K$ 为 Mercer 序列核，如果它不恒为零，且矩阵 $(K(s,t))_(s,t in bb(N))$ 半正定。此时核自动对称，对角元非负，满足 Cauchy–Schwarz 不等式 $(K(s,t))^2 <= K(s,s) K(t,t)$，并且至少有一个对角元严格为正。对 $t in bb(N)$，记核截面为 $k_t (s) = K(t,s)$。

#definition[序列再生核 Hilbert 空间][设 $H$ 是由 $bb(N) -> bb(R)$ 上函数构成的实 Hilbert 空间。若对每个 $t in bb(N)$ 存在 $k_t in H$，使 $lr(chevron.l g, k_t chevron.r) = g(t)$ 对所有 $g in H$ 成立，并且 $lr(chevron.l k_s, k_t chevron.r) = K(s,t)$，则称 $H$ 是 $K$ 的序列再生核 Hilbert 空间。]

这样的空间在等距意义下唯一：每个半正定序列核都由其算子值核生成一个典范空间，任一以 $K$ 为再生核的 $H$ 都与它线性等距同构，且该同构保持逐点取值。核截面的线性张成在 $H$ 中稠密，逐点取值满足 $abs(g(t)) <= norm(g) sqrt(K(t,t))$。

#definition[稳定核][称 $K$ 是稳定的，如果对每个有界序列 $u$，各行级数 $sum_s u(s) K(t,s)$ 绝对收敛，并且 $t |-> abs(sum_s u(s) K(t,s))$ 可和；换言之，与 $K$ 相关的级数算子把 $ell^infinity$ 映入 $ell^1$。]

一个常用的充分条件是 Schur 型行和条件：若每个核截面绝对可和，且行范数 $t |-> sum_s abs(K(t,s))$ 可和，则 $K$ 稳定。

#theorem[Chen 稳定性刻画][设 $K$ 是 Mercer 序列核，$H$ 是 $K$ 的任一序列再生核 Hilbert 空间。则 $H$ 中每个函数都属于 $ell^1(bb(N), bb(R))$，当且仅当 $K$ 稳定。]

#proof[稳定时，级数算子给出 $H$ 到 $ell^1$ 的连续线性嵌入，其坐标取值与逐点取值一致，故 $H$ 中函数均可和；反之，若 $H$ 中函数均可和，则以有界序列与核截面构造检验函数，再生性质迫使各行级数绝对可和。]

现转向正则化优化问题。设 $H$ 为实内积空间，$w_1, dots, w_n in H$，$e$ 为 $bb(R)^n$ 上的扩展实值经验损失，$kappa$ 为扩展实值正则项，$C subset.eq bb(R)^n$。考虑目标函数 $J(u) = e(lr(chevron.l u, w_1 chevron.r), dots, lr(chevron.l u, w_n chevron.r)) + kappa(norm(u))$ 在可行集 $lr(\{ u in H | (lr(chevron.l u, w_i chevron.r))_(i=1)^n in C \})$ 上的极小化，并记 $W = op("span")_bb(R) lr(\{ w_1, dots, w_n \})$。

#theorem[广义表示定理][设 $kappa$ 在 $[0, infinity)$ 上单调不减，$u_0$ 是 $J$ 在上述可行集上的全局极小点。则 $u_0$ 在 $W$ 上的正交投影仍属于可行集，且仍是全局极小点。特别地，若 $kappa$ 在 $[0, infinity)$ 上严格递增，且 $e$ 在 $u_0$ 处取有限值，则 $u_0 in W$。]

#proof[正交投影保持各内积 $lr(chevron.l u_0, w_i chevron.r)$，故可行性与经验损失不变，而范数不增，由 $kappa$ 的单调性得 $J(P u_0) <= J(u_0)$。若 $u_0 in.not W$，则范数严格下降，严格单调性与 $e$ 在 $u_0$ 处的有限性给出 $J(P u_0) < J(u_0)$，与极小性矛盾。]

若 $e$ 与 $kappa$ 只取实值，则同一论证给出相应结论：$kappa$ 单调不减时极小点可取在 $W$ 中，严格递增时每个极小点都在 $W$ 中。把值域换成 $bb(R) union lr(\{ infinity \})$ 时，只需排除在 $u_0$ 处取 $+ infinity$ 的情形。

#example[平面上的例子][在 $bb(R)^2$ 中取 $w_1 = (1, 0)$，$e(x) = (x_1 - 3)^2$，$kappa(r) = r^2$，则唯一全局极小点为 $(3/2, 0)$，它落在 $w_1$ 张成的直线上。若改取 $kappa(r) = (r-1)^2$，它在 $[0, infinity)$ 上不再单调，此时 $(0,1)$ 使目标值为 $0$，是全局极小点，却不在该直线上；这说明单调性不可省去。另一方面，对严格递增的 $kappa(r) = r$ 与恒取底元的 $e$，$(0,1)$ 仍是全局极小点而不在该直线上，可见损失的有限性同样必要。]

最后给出线性系统辨识中常用的三类指数衰减核。对 $0 <= beta <= 1$ 与 $gamma in bb(R)$，令 $K_"TC"(s,t) = beta^(max(s,t))$，$K_"DC"(s,t) = beta^((s+t)/2) gamma^(abs(s-t))$，$K_"SS"(s,t) = frac(beta^(s+t+max(s,t)), 2) - frac(beta^(3 max(s,t)), 6)$。TC 核在 $0 <= beta <= 1$ 时是 Mercer 序列核，在 $beta < 1$ 时稳定；DC 核在 $0 <= beta < 1$ 且 $abs(gamma) <= 1$ 时稳定；SS 核对称并满足同类的逐项几何界。这些条件是精确的：$beta = 1$ 时 TC 核不稳定，有界常值序列即可见证；$beta = 1/2$、$gamma = 2$ 时 DC 核在 $(0,1)$ 处违反 $2 times 2$ Cauchy–Schwarz 不等式，故 $abs(gamma) <= 1$ 不可放宽。作为对照，恒等核 $K(s,t) = delta_(s t)$ 是 Mercer 序列核，却不是稳定核。
