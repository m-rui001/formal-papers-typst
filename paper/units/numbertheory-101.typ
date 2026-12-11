== 指数形式、域指数与 Cohen–Lenstra 测度

设 $p$ 为素数。$bb(Z)_p$ 作为紧致加法群带有归一化的 Haar 概率测度；取 $n^2$ 个独立副本之积便得到 $M_n(bb(Z)_p)$ 上的 Haar 概率测度，逐项模 $p^m$ 约化把它推前为 $M_n(bb(Z) slash p^m bb(Z))$ 上的均匀分布，对矩阵的 $k$ 元组亦然。对矩阵 $A$ 记其列张成的子模为 $op("colSpan")(A) <= bb(Z)_p^n$。有限指数的子模都是秩 $n$ 的自由 $bb(Z)_p$-模；指数为 $p^m$ 的子模 $L$ 可由满足 $E E' = E' E = p^m I_n$ 的矩阵对刻画，其中 $E$ 的列恰好张成 $L$。对 $k$ 个矩阵，其部分乘积的余核在余核中给出一条上升子群旗。

#theorem[固定格的列张成概率][设 $L <= bb(Z)_p^n$ 的指数为 $p^m$。在 $M_n(bb(Z)_p)$ 的 Haar 概率测度下，事件 $op("colSpan")(B) = L$ 的概率可精确计算，它由模 $p^(m+1)$ 约化下该事件的原像计数给出。]

#proof[列张成等于 $L$ 等价于 $B$ 落入 $L$ 的基矩阵的左乘轨道；对模 $p^(m+1)$ 的均匀分布作陪集计数，再取极限。]

有限交换 $p$-群按分拆分类：每个阶为 $p^n$ 的有限交换 $p$-群同构于唯一分拆 $lambda tack.r n$ 所对应的群，其 Ulm 不变量就是各部件的重数。自同构群满足普遍下界 $(p-1) abs(A) <= p abs(op("Aut")(A))$，即 $abs(op("Aut")(A)) >= (1 - 1/p) abs(A)$，等号在 $p = 2$、$A = bb(Z) slash 2 bb(Z)$ 时取到。记 $eta_infinity(p) = product_(k >= 1) (1 - p^(-k))$，它收敛且为正数；有限交换群 $A$ 的 Cohen–Lenstra 权重为 $w_p(A) = eta_infinity(p) slash abs(op("Aut")(A))$，它同构不变，且对任意实数 $s > 0$，$sum_(A) abs(op("Aut")(A))^(-s)$ 收敛。

#theorem[Hall 恒等式][对每个素数 $p$，$sum_([A]) 1 slash abs(op("Aut")(A)) = eta_infinity(p)^(-1)$，其中求和遍历有限交换 $p$-群的同构类代表。于是 $sum_([A]) w_p(A) = 1$，即 $w_p$ 是同构类集合上的概率分布，且在每个同构类上取正值。]

#proof[记 $c(N, p^n)$ 为 $bb(Z)^N$ 中指数为 $p^n$ 的子群个数，则有递推 $c(N+1, p^n) = sum_(a=0)^n p^(n-a) c(N, p^(n-a))$，从而 $sum_n c(N, p^n) p^(-N n) = product_(k=1)^N (1 - p^(-k))^(-1)$。另一方面，商同构于 $A$ 的子群个数乘以 $abs(op("Aut")(A))$ 等于满同态 $bb(Z)^N arrow.r.twohead A$ 的个数，而满同态密度随 $N$ 趋于 $1$；令 $N$ 趋于无穷即得所求。]

现设 $O$ 为交换环，带有秩 $n$ 的 $bb(Z)$-基 $b = (b_0, dots, b_(n-1))$。对坐标向量 $x in bb(Z)^n$ 令 $alpha = sum_i x_i b_i$。

#definition[指数形式][$I_b(x) = det_b (1, alpha, alpha^2, dots, alpha^(n-1)) in bb(Z)$，即幂组在基 $b$ 下的坐标矩阵的行列式。]

把 $x$ 换成变量便得到多元多项式 $I_b(X) in bb(Z)[X_0, dots, X_(n-1)]$，其齐次次数为 $n(n-1)/2$，当 $b_0 = 1$ 时与第零个坐标无关；坐标向量乘以 $t$ 时指数形式乘以 $t^(n(n-1)/2)$。于是 $op("disc")(1, alpha, dots, alpha^(n-1)) = I_b(x)^2 op("disc")(b)$。对数域 $K$ 的整基 $omega$ 与复嵌入 $sigma$，Kronecker–Hensel 基本形式为 $L^(sigma)(X) = sum_i sigma(omega_i) X_i$，其基本判别式 $product_(i<j) (L^(e_i)(X) - L^(e_j)(X))^2$ 由 Hensel 恒等式与指数形式多项式相联系；若 $theta$ 为整本原元，则相应的指数形式恰为 $theta$ 的指数 $[cal(O)_K : bb(Z)[theta]]$。三次情形下 $I_b$ 由结构常数给出显式的齐次三次式。

#theorem[Hensel 判别式–指数恒等式][设 $K$ 为数域，$alpha_1, dots, alpha_n in cal(O)_K$ 线性无关，$M$ 为它们张成的 $bb(Z)$-子模，则 $op("disc")(alpha_1, dots, alpha_n) = [cal(O)_K : M]^2 d_K$。]

#proof[判别式等于嵌入矩阵行列式的平方；把整基与 $alpha_i$ 互相表示，过渡矩阵行列式的平方即为指数的平方。]

每个数域都有整本原元。

#definition[域指数][$i(K) = gcd lr(\{ [cal(O)_K : bb(Z)[theta]] | theta in cal(O)_K, K = bb(Q)(theta) \})$。]

$i(K)$ 是正整数，整除每个整本原元的指数；$d divides i(K)$ 当且仅当 $d$ 整除所有整本原元的指数。对每个素数 $p$，存在整本原元，其指数的 $p$-进赋值恰为 $i(K)$ 的 $p$-进赋值。

#theorem[Hensel 公指数因子判别准则][有理素数 $p$ 不整除 $i(K)$，当且仅当对每个正整数 $d$，$cal(O)_K$ 中位于 $p$ 之上且剩余次数为 $d$ 的素理想个数不超过 $bb(F)_p$ 上次数为 $d$ 的首一不可约多项式的个数。]

交换环 $O$ 称为单生成的，若存在 $alpha$ 使 $O = bb(Z)[alpha]$；这样的 $alpha$ 称为单生成元，按 $alpha tilde plus.minus alpha + c$（$c in bb(Z)$）分成等价类，其等价类称为 $O$ 的单生成化。数域 $K$ 单生成当且仅当 $cal(O)_K$ 作为环单生成，此时 $1, xi, dots, xi^(n-1)$ 构成幂整基，$xi$ 的最小多项式的判别式等于该整环的判别式。

对 Shanks 最简三次多项式 $f_n(X) = X^3 - (n-1) X^2 - (n+2) X - 1$，$n >= 2$，它不可约并有三个实根 $r_2 < r_1 < r_0$，其中 $r_0 in (n + 1/n, n + 2/n)$，$r_1 = -1/(r_0+1)$，$r_2 = -(r_0+1)/r_0$；三个根的绝对对数 Weil 高度均为 $h(r_i) = (log(r_0+1))/3 < log n$。证明只需注意变换 $t mapsto -1/(t+1)$ 循环置换三根，并由模 $2$ 无整根得到不可约性。

最后设 $f(x) = x^4 + a_1 x^3 + a_2 x^2 + a_3 x + a_4$，$alpha$ 为其根，$delta = X alpha + Y alpha^2 + Z alpha^3$。把 $(1, delta, delta^2, delta^3)$ 用 $(1, alpha, alpha^2, alpha^3)$ 表示的过渡矩阵的行列式分解为二元三次预解式 $F(U, V)$ 在两个三元二次型 $Q_1, Q_2$ 处的值；当 $f(x) = x^4 - s$ 时它等于 $(X^2 - s Z^2)((X^2 - s Z^2)^2 + 4 s (Y^2 - X Z)^2)$。设 $m < 0$ 无平方因子且模 $4$ 不同余于 $1$。Gaál 的猜想断言：$bb(Q)(m^(1/8))$ 的每个幂整基生成元都与 $alpha = m^(1/8)$ 等价，仅在 $m = -1$ 时还需容许 $alpha^5, alpha^3, alpha^7$。
