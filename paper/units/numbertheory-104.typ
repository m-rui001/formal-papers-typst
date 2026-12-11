== $p$-进提升、多项式赋值序列与 Gross–Koblitz 公式

设 $p$ 为素数，$l >= 1$，$G = (G_0, dots, G_(m-1))$ 是 $n$ 个变量的整系数多项式组，$y in bb(Z)^n$ 满足 $G_i(y) equiv 0 (mod p^l)$。记 $J(G, y)$ 为模 $p$ 的雅可比矩阵，其 $(i, j)$ 元是 $frac(partial G_i, partial X_j)$ 在 $y$ 处的值模 $p$。提升集 $cal(L)_(l,k)$ 由所有 $z in (bb(Z)/p^k bb(Z))^n$ 组成，使得对每个 $i$ 都有 $G_i(y + p^l z) equiv 0 (mod p^(l+k))$；其定义与 $z$ 的代表元的选取无关。

#theorem[多元 Hensel 提升的计数][若 $J(G, y)$ 的秩为 $m$，则 $cal(L)_(l,k)$ 恰有 $p^(k(n-m))$ 个元素；一般地，其元素个数不超过 $p^(k n)$。]

#proof[将 $G_i(y + p^l z)$ 模 $p^(2l)$ 作一阶多元 Taylor 展开，得到 $G_i(y) + p^l sum_j partial_j G_i(y) z_j$，故每一步提升等价于在 $bb(F)_p$ 上解线性方程组 $J(G, y) z = c$。行满秩时该方程组恰有 $p^(n-m)$ 个解，逐层提升 $k$ 次即得结论。]

扩张赋值 $v_p$ 在 $bb(Q)$ 上取值于 $bb(Z) union lr(\{ infinity \})$，它在 $0$ 处取 $infinity$，在非零有理数处与通常的 $p$-进赋值一致，并把乘法变为加法：$v_p(q_1 q_2) = v_p(q_1) + v_p(q_2)$，$v_p(q^k) = k v_p(q)$。对 $P in bb(Z)[X]$ 考虑赋值序列 $a(n) = v_p(P(n))$。合同式 Hensel 引理断言：若 $v_p(P(x_0)) >= N > 2 v_p(P'(x_0))$，则 $P$ 在 $bb(Z)_p$ 中有唯一根 $xi$，且 $v_p(xi - x_0) >= N - v_p(P'(x_0))$。

#theorem[赋值序列的周期性二分][设 $P in bb(Z)[X]$ 非零。序列 $n |-> v_p(P(n))$ 周期当且仅当 $P$ 在 $bb(Z)_p$ 中没有根，此时它的最小正周期是 $p$ 的幂；若 $P$ 不可约，则该序列或者周期，或者无界。]

若 $P$ 在 $bb(Z)_p$ 中有根，则取自然数逼近该根可使 $v_p(P(n))$ 任意大，故序列不周期；反之，无根时 $v_p(P(x))$ 在紧集 $bb(Z)_p$ 上一致有界，而界 $B$ 蕴含序列以 $p^(B+1)$ 为周期，因为 $P(n)$ 模 $p^(B+1)$ 只依赖于 $n$ 模 $p^(B+1)$。例如 $X^2 + 1$ 的 $2$-进赋值序列的最小周期为 $2$，而 $X^2 - 17$ 的赋值序列无界，因为 $17$ 在 $bb(Z)_2$ 中是平方；一般地，整数 $a$ 是 $bb(Z)_2$ 中某个单位的平方当且仅当 $a equiv 1 (mod 8)$，其余剩余类给出的多项式在 $bb(Z)_2$ 中无根。

在模 $p^r$ 的层面，$x in bb(Z)/p^r bb(Z)$ 的截断赋值在 $x = 0$ 时取 $r$，否则取其代表的 $p$-进赋值，向量的赋值取两个坐标的最小值。于是每个 $bold(x) in (bb(Z)/p^r bb(Z))^2$ 有唯一的原始分解 $bold(x) = p^(v_(bold(x))) tilde(bold(x))$，其中 $tilde(bold(x))$ 至少有一个坐标不被 $p$ 整除。记 $norm(bold(x)) = x_0^2 + x_1^2$，并令 $C_(j,r)$ 为范数等于 $j$ 的向量之集。群 $"SO"_2(bb(Z)/p^r bb(Z))$ 是交换群，它与单位圆 $C_(1,r)$ 之间有典范双射；对奇素数 $p$ 与 $s <= r$，约化同态 $rho_(r,s)$ 满射，其核的阶为 $p^(r-s)$。

#theorem[轨道的分类与基数][设 $p equiv 3 (mod 4)$，$r >= 1$。则 $"SO"_2(bb(Z)/p^r bb(Z))$ 的阶为 $p^(r-1)(p+1)$。对非零的 $bold(x)$，记 $v = v_(bold(x))$，则 $bold(x)$ 的轨道等于缩放圆 $p^v C_(norm(tilde(bold(x))), r-v)$，其基数为 $p^(r-v-1)(p+1)$，而其稳定子的阶为 $p^v$。]

证明由缩放等变性 $g dot (p^v u) = p^v (rho_(r, r-v)(g) dot u)$ 与轨道–稳定子恒等式得到；对任意奇素数，只要 $norm(tilde(bold(x)))$ 是单位，同样的轨道刻画仍然成立。

对轨道 $O_(bold(m))$，定义差能量 $E_r(bold(m), bold(z))$ 为满足 $bold(x) - bold(x') = bold(z)$ 的有序对 $(bold(x), bold(x')) in O_(bold(m))^2$ 的个数。它满足缩放等变性 $E_r(p^v bold(u), p^v bold(z)) = E_(r-v)(bold(u), bold(z))$，并在 $bold(z)$ 不落在缩放子格时为零。当 $norm(tilde(bold(m)))$ 为单位时有一致界 $E_r(bold(m), bold(z)) <= 2 p^(r - v_(bold(m)) - 1)$。在轨道上取归一化测度 $upright("d") sigma_(V_(bold(m)))$，并定义曲面扩张算子
$ cal(E)_(bold(m)) f (bold(y)) = abs(O_(bold(m)))^(-1) sum_(bold(x) in O_(bold(m))) f(bold(x)) psi(lr(chevron.l bold(x), bold(y) chevron.r)) $。
把上述能量界代入四阶矩恒等式，即得 $L^2$–$L^4$ 扩张估计；对 $p equiv 3 (mod 4)$ 与非各向同性轨道分别有相应的显式形式。

最后转向 Gauss 和的计算。Teichmüller 提升给出乘法特征 $omega_p$，它把非零剩余类送到 $bb(Z)_p$ 中唯一的 $(p-1)$ 次单位根，并在 $0$ 处取零；Morita 的 $p$-进 Gamma 函数 $Gamma_p$ 满足 Gauss–Morita 乘法公式，其特例给出六次与三次恒等式 $Gamma_p(1/6) Gamma_p(5/6) = (3/p) Gamma_p(1/3) Gamma_p(2/3)$。在 $bb(C)_p$ 中取本原 $p$ 次单位根 $zeta$，Dwork 一致化子 $pi$ 是满足 $pi^(p-1) + p = 0$ 与 $norm(pi - (zeta - 1)) <= norm(zeta - 1)^2$ 的唯一元素，其范数为 $norm(pi) = p^(-1/(p-1))$，且 $pi in bb(Q)_p(zeta)$。分裂级数 $theta_pi (X) = exp(pi (X - X^p))$ 的系数满足 $norm(c_n) <= p^(-((p-1)/p^2) n)$，因而过收敛，并在 Teichmüller 根上取值为 $theta_pi (omega_p(x)) = zeta^x$；Artin–Hasse 指数 $E_p(X) = exp(sum_(k >= 0) X^(p^k)/p^k)$ 则满足 $E_p(X)^p = E_p(X^p) exp(p X)$，且其系数均为 $p$-整的。

#theorem[Gross–Koblitz 公式][设 $zeta in bb(C)_p$ 为本原 $p$ 次单位根，$psi_zeta$ 为对应的加法特征，$pi$ 为其 Dwork 一致化子。对 $0 <= j <= p-2$，
$ g(omega_p^(-j), psi_zeta) = - pi^j Gamma_p(j/(p-1)) $；
对任意整数 $j$，右端的 $j/(p-1)$ 换成它的小数部分，指数换成 $(p-1)$ 乘以该小数部分。]

#proof[以系数 $(-pi)^(-m) (alpha)_m$ 构造移位线性泛函 $Lambda_alpha$。在 $alpha = j/(p-1)$ 处逐项相消得到 Gauss 和，在负整数处由 $Gamma_p$ 给出，并在 $bb(Z)_p$ 上作 $p$-进插值。]
