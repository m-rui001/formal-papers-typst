== 准周期、规范化 zeta 函数与对模参数的微分

设 $tau$ 属于上半平面 $cal(H)$，并记 $Lambda_tau = bb(Z) tau + bb(Z)$ 为规范化的周期格。对一般周期格 $L$，Weierstrass zeta 函数 $zeta_L$ 在平移一个格点 $omega in L$ 时只改变一个与 $z$ 无关的常数，这个常数记作 $eta_L(omega)$，即 $zeta_L(z + omega) = zeta_L(z) + eta_L(omega)$。取 $omega = 1$，便得到与模参数相伴的准周期 $eta_1(tau) = eta_(Lambda_tau)(1)$。把 $zeta_(Lambda_tau)$ 中与 $z$ 成正比的线性部分扣除并适当归一化，就得到沿周期 $1$ 真正周期的函数。

#definition[规范化的拟周期函数][
对 $z in.not Lambda_tau$，令
$ zeta_1(tau, z) = (-2 pi upright("i"))^(-1) lr(( zeta_(Lambda_tau)(z) - eta_1(tau) z )) $
]

由定义立刻得到，$zeta_1(tau, dot)$ 关于 $z$ 是奇函数，在原点取值为零，并且满足 $zeta_1(tau, z + 1) = zeta_1(tau, z)$ 与 $zeta_1(tau, z + tau) = zeta_1(tau, z) + 1$：它沿周期 $1$ 是周期的，沿周期 $tau$ 则只改变 $1$。在格点之外，它关于 $z$ 全纯，其导数为
$ zeta_1'(tau, z) = (2 pi upright("i"))^(-1) lr(( cal(P)_(Lambda_tau)(z) + eta_1(tau) )) $
其中 $cal(P)_L$ 是 Weierstrass 椭圆函数。

#lemma[准周期的显式公式][
设 $E_2$ 是权 $2$ 的 Eisenstein 级数，则
$ eta_1(tau) = -frac((2 pi upright("i"))^2, 12) E_2(tau) $
特别地，$eta_1$ 是上半平面上的全纯函数。
]
#proof[把拟周期按格点逐行求和，化为余切函数的部分分式展开，再与 $E_2$ 的 Fourier 展开比较；全纯性由该级数在紧集上的一致收敛得到。]

在原点附近，Weierstrass 椭圆函数及其导数有只含偶次幂的 Laurent 展开，其系数由格 Eisenstein 级数给出。

#theorem[Laurent 展开与余项估计][
设 $L$ 是周期格，$r > 0$ 使得圆盘 $abs(z) < r$ 不含 $L$ 的非零点。则在 $abs(z) < r$ 上
$ cal(P)_L(z) - frac(1, z^2) = sum_(n=0)^infinity (2n+3) G_(2n+4)(L) z^(2n+2) $
其中 $G_k(L)$ 是格 Eisenstein 级数；逐项求导即得 $cal(P)'_L$ 的相应展开。又对任意 $r_0 < r$，存在常数 $C$，使得当 $abs(z) <= r_0$ 时
$ abs(zeta_L(z) - frac(1, z)) <= C abs(z)^3 $
$zeta_1(tau, dot)$ 在 $z = 0$ 附近有同样形状的展开与余项估计。此外，在格点之外有
$ cal(P)''_L(z) = 6 cal(P)_L(z)^2 - frac(g_2(L), 2) $
]
#proof[将 $cal(P)_L$ 的部分分式展开按 $abs(omega)$ 的负幂逐项展开，并利用绝对收敛交换求和次序；余项估计由圆盘内非零格点的最小模控制。]

#remark[极点的形状][
展开表明 $cal(P)_L$ 在原点只有主部为 $frac(1, z^2)$ 的二阶极点，而 $zeta_L$ 在原点只有留数为 $1$ 的一阶极点；余项估计说明，在略小的闭圆盘上，$zeta_L(z) - frac(1, z)$ 被 $abs(z)^3$ 的常数倍控制，因此奇点在局部完全由主部决定。
]

以下用点表示关于模参数 $tau$ 的复导数，并始终把 $z$ 看作固定参数。格 Eisenstein 级数 $G_n(tau) = G_n(Lambda_tau)$ 在 $n >= 3$ 时是 $tau$ 的全纯函数，其导数可由定义级数逐项求导得到；当 $n$ 为奇数时 $dot(G)_n = 0$。不变量 $g_2(tau)$、$g_3(tau)$，准周期 $eta_1(tau)$，以及 $z$ 固定时的 $cal(P)_(Lambda_tau)(z)$ 与 $zeta_1(tau, z)$，在格点之外同样关于 $tau$ 复可微。把这些导数用 $E_2$、$E_4$、$E_6$ 表示，就得到 Ramanujan 型的微分公式；其中 $dot(g)_2$ 也可以写成 $E_4$ 的规范化导数。

#theorem[关于模参数的 Ramanujan 公式][
在上半平面上有
$ dot(g)_2(tau) = 2 pi upright("i") thin frac(4 pi^4, 9) lr(( E_2(tau) E_4(tau) - E_6(tau) )) $
$ dot(g)_3(tau) = 2 pi upright("i") thin frac(4 pi^6, 27) lr(( E_2(tau) E_6(tau) - E_4(tau)^2 )) $
$ dot(eta)_1(tau) = 2 pi upright("i") thin frac(-(2 pi upright("i"))^2, 144) lr(( E_2(tau)^2 - E_4(tau) )) $
]
#proof[将 $g_2$、$g_3$ 与 $eta_1$ 分别用 Eisenstein 级数表示，再代入 $E_2$、$E_4$、$E_6$ 之间的 Ramanujan 微分关系整理即得。]

关于 $tau$ 求导之后，所得函数在 $z$ 方向仍保留周期与奇偶结构，但由于格本身随 $tau$ 变化，平移公式中出现了新的修正项。

#proposition[对模参数求导后的平移公式][
集合 $Omega = lr(\{ (z, tau) in bb(C) times cal(H) | z in.not Lambda_tau \})$ 是 $bb(C) times bb(C)$ 中的开集，映射 $(z, tau) mapsto cal(P)_(Lambda_tau)(z)$ 与 $(z, tau) mapsto zeta_1(tau, z)$ 在其上全纯。固定 $tau$，则
$ dot(cal(P))(z + 1, tau) = dot(cal(P))(z, tau) $，$ dot(cal(P))(z + tau, tau) = dot(cal(P))(z, tau) - cal(P)'_(Lambda_tau)(z) $
$ dot(zeta)_1(tau, z + tau) - dot(zeta)_1(tau, z) = -zeta_1'(tau, z) $
并且
$ frac(partial, partial z) dot(zeta)_1(tau, z) = (2 pi upright("i"))^(-1) lr(( dot(cal(P))(z, tau) + dot(eta)_1(tau) )) $
此外，$dot(cal(P))(dot, tau)$ 关于 $z$ 是偶函数，$dot(zeta)_1(tau, dot)$ 是奇函数，二者在 $z = 0$ 处都为零，并且 $lim_(z -> 0) dot(zeta)_1(tau, z) = 0$。
]
#proof[对关于 $z$ 的平移公式与求导公式再关于 $tau$ 求导，并注意平移量 $tau$ 本身依赖于 $tau$；联合全纯性由格点在局部的一致分离得到。]

因此，$zeta_1$ 不仅在 $z$ 方向具有干净的周期与拟周期行为，而且在模参数方向可微，其导数仍由 Weierstrass 椭圆函数与 Ramanujan 公式控制。
