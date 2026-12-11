== 黎曼 zeta 函数的 Mellin 恒等式与比值猜想

设 $zeta(s)$ 为黎曼 zeta 函数，并记 $zeta_1(s) = (s - 1) zeta(s)$。它在 $s = 1$ 处的奇点可去，延拓后是整函数，且 $zeta_1(1) = 1$。本节先收集 $zeta_1$ 的 Mellin 变换与 Dirichlet 级数恒等式，再叙述左半平面上的零点与增长估计，最后给出 Conrey 与 Snaith 的二比二 zeta 比值猜想。

#lemma[Mellin 变换与分部积分][
设 $X_1 > 1$。若 $g : bb(R) -> bb(R)$ 在 $(1, X_1]$ 上有界可测，则
$ s mapsto integral_1^{X_1} g(t) t^{-s} dif t $
是整函数；若 $g$ 在 $(X_1, infinity)$ 上有界可测，则在 $"Re" s > 1$ 处可以在积分号下求导。又当 $"Re" s > 1$ 时，
$ (s - 1) integral_{X_1}^{infinity} log(log t) t^{-s} dif t = X_1^{1-s} log(log X_1) + integral_{X_1}^{infinity} (log t)^{-1} t^{-s} dif t. $
此外，若 $X_1 >= 10$ 且在 $(X_1, infinity)$ 上有 $abs(h(t)) <= B / log t$，则
$ lim_(sigma -> 1^+) (sigma - 1) integral_{X_1}^{infinity} h(t) t^{-sigma} dif t = 0. $
]

#proof[
在有限区间上，被积函数对 $s$ 是整函数，且对 $s$ 的局部变化一致有界，故求导可与积分交换；在无穷区间上，$t^{-"Re" s} (log t)^k$ 的可积性给出同样的结论。分部积分后的边界项在无穷远处消失，而衰减式的证明把积分拆成 $log t$ 的若干个倍区间，在每个区间上用 $abs(h(t)) <= B / log t$ 估计，再令 $sigma -> 1$。
]

#theorem[Dirichlet 级数与对数导数][
记 $L(s)$ 为以主特征的对数 Euler 系数为系数的 Dirichlet 级数，$Lambda(t)$ 为 von Mangoldt 函数的对数部分和，$psi(t)$ 为 Chebyshev 函数。则当 $"Re" s > 1$ 时，
$ L(s) = (s - 1) integral_1^{infinity} Lambda(t) t^{-s} dif t, quad L'(s) = - frac(1, s - 1) + frac(zeta_1'(s), zeta_1(s)), $
并且
$ integral_1^{infinity} (psi(t) - t) t^{-(s+1)} dif t = - frac(1, s) lr(( frac(zeta_1'(s), zeta_1(s)) + 1 )). $
]

#proof[
把 Dirichlet 级数逐项积分并与 $Lambda(t)$ 的定义比较，即得第一式。对它求导并与 $zeta_1$ 的对数导数相减，余下的部分正是第三式中的积分。
]

上述恒等式之后还要用到两个一般事实。其一，若开轴平行矩形 $R$ 上的两个函数在 $R$ 上导数相同，并在某点 $z_0 in R$ 取值相同，则它们在 $R$ 上处处相等。其二是一个局部奇点矛盾：若整函数 $f$ 在非零点 $rho_0$ 处有零点而在其附近不恒为零，则把 $f$、$f'$、$f''$ 与辅助函数 $J$ 所满足的恒等式在 $rho_0$ 附近展开为幂级数，会得到奇点与整性的矛盾。此外，对任意 $b > 0$ 存在 $epsilon > 0$，使 $zeta_1$ 在
$ lr(\{ s in bb(C) | b < "Re" s < 2, abs("Im" s) < epsilon \}) $
内没有零点；这是 $[b, 2]$ 上紧性的直接推论。矩形唯一性用来把不同区域上分别得到的表达式拼接起来，局部奇点矛盾则保证所构造的辅助函数不会在非零点处产生新的奇性，二者合起来是研究 $zeta_1$ 的标准工具。

#theorem[左半平面的零点与增长][
在左半平面 $"Re" s <= 0$ 上，$zeta(s)$ 的零点恰为负偶数处的平凡零点。函数在 $s = 1$ 处有单极点，对数导数在每个零点与极点处的留数等于相应的阶数。进一步，在半整数竖直线上且远离实轴处有
$ - frac(zeta'(s), zeta(s)) = O(log(norm(s) + 4)). $
]

#proof[
前半部分由函数方程与 gamma 因子在负整数处的行为得到，非平凡零点因此只能落在临界带内。对数导数的估计则把 $zeta$ 的函数方程与 Euler 乘积给出的右半平面估计搬到左半平面，再用半整数这一条件避开零点。
]

#definition[比值 Euler 乘积][
对复数 $alpha, beta, gamma, delta$ 与素数 $p$，令
$ A_p(alpha, beta, gamma, delta) = frac((1 - p^{-1-gamma-delta})(1 - p^{-1-beta-gamma} - p^{-1-alpha-delta} + p^{-1-gamma-delta}), (1 - p^{-1-beta-gamma})(1 - p^{-1-alpha-delta})), $
并定义
$ cal(A)(alpha, beta, gamma, delta) = product_(p) A_p(alpha, beta, gamma, delta). $
在对角情形 $beta = delta = b$、$gamma = a$ 下，只要 $"Re"(1 + alpha + b) > 0$ 且 $"Re"(1 + a + b) > 0$，每个局部因子都等于 $1$。
]

#definition[显式主因子][
令 $eta(s) = frac(s - 1, zeta_1(s))$，它是 $1 / zeta(s)$ 越过 $s = 1$ 的单极点后的解析延拓。显式主因子定义为
$ cal(Y)(alpha, beta, gamma, delta) = zeta(1 + alpha + beta) zeta(1 + gamma + delta) eta(1 + alpha + delta) eta(1 + beta + gamma) cal(A)(alpha, beta, gamma, delta), $
其中 $1 + alpha + delta = 1$ 或 $1 + beta + gamma = 1$ 处的可去奇点按解析延拓取值。
]

#remark[受限一致二比二比值猜想][
对实数 $t$ 令
$ W(t) = frac(zeta(1/2 + alpha + i t) zeta(1/2 + beta - i t), zeta(1/2 + gamma + i t) zeta(1/2 + delta - i t)). $
Conrey 与 Snaith 的猜想（带实参数 $theta, nu$ 的受限一致形式）断言：对任意 $epsilon > 0$，存在常数 $C > 0$ 与 $U_0 >= 1$，使得当 $U >= U_0$ 且 $alpha, beta, gamma, delta$ 的实部都落在 $lr([3/64, 5/64])$ 内时，$W$ 在 $lr([-U, U])$ 上的积分由显式主因子 $cal(Y)(alpha, beta, gamma, delta)$ 乘以相应的模型积分给出，误差由 $U$ 的幂次控制，且常数对参数一致。该猜想至今未被证明。
]
