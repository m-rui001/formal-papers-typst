== 整系数多项式、周期序列与部分 zeta 函数

设 $b > 1$ 为整数。以 $-b$ 为基，每个整数都有唯一的规范展开 $z = sum_(j=0)^(ell-1) u_j (-b)^j$，其中数字 $u_j in lr(\{0, dots, b-1\})$，且 $ell = 1$ 或最高位 $u_(ell-1) != 0$；称 $ell$ 为负基长度。存在性来自以 $-b$ 作带余除法并对商迭代，唯一性由最高位数字归纳得到。长度带有明显的算术含义：$z != 0$ 时长度为奇数当且仅当 $z >= 0$；长度为 $2k+1$ 的整数恰好充满区间 $lr([(b^(2k)+b)/(b+1), (b^(2k+2)-1)/(b+1)])$；它在非负整数上递增，在负整数上递减，且每个正整数都出现为某个整数的长度。两数之和的长度不超过两者长度的最大者或恰为其加 $2$，两个非零整数之积的长度与长度之和相差 $lr(\{-3,-1,1\})$ 中之一。

首一整系数多项式若其全部复根都在闭单位圆盘内，称为 Kronecker 多项式。

#theorem[Kronecker 定理][Kronecker 多项式的非零复根都是单位根，因而每个 Kronecker 多项式在 $bb(Z)[X]$ 中分解为 $X^r product_(d in S) Phi_d(X)^(b(d))$，其中 $S$ 为有限正整数集，$b(d) >= 1$。]

#proof[根是代数整数且其共轭的绝对值均不超过 $1$；若某个根不是单位根，则其各次幂给出无穷多个共轭数，与共轭个数有限矛盾。]

此类多项式对乘积、幂与首一因子封闭。常数项非零时，首一多项式 $K$ 是 Kronecker 多项式当且仅当存在 $t > 1$、$s >= 1$ 使 $K$ 整除 $(X^t - 1)^s$；此时它还整除某个系数属于 $lr(\{-1,0,1\})$、常数项非零的首一多项式 $product_s (X^(N_s) - 1)$，而常数项为零的多项式不能整除任何这样的多项式。系数属于 $lr(\{0,1\})$ 且常数项为 $1$ 的多项式称为 Newman 多项式，其根都落在开环 $phi^(-1) < abs(alpha) < phi$ 内（$phi$ 为黄金比），且 $X - 1$ 不整除任何 Newman 多项式。在整数基 $b >= 2$ 处，若 $a, c in bb(Z)[X]$ 的系数同属一个长度为 $b$ 的连续整数区间且 $a(b) = c(b)$，则 $a = c$；区间宽度放宽到 $b + 1$ 时不再成立。

记 $N(f, r)$ 为 $f(x) equiv 0 mod r$ 在 $bb(Z)/r bb(Z)$ 中的解数。它对互素模数相乘，在平移 $X mapsto X + c$ 下不变，且 $N(f, r) <= r$；$p$ 为素数且 $f not equiv 0 mod p$ 时有 Lagrange 界 $N(f, p) <= op("deg") f$。按模 $p^k$ 的根纤维分解可得 $N(f, p^e) <= p^(e-k) N(f, p^k)$。Thue 引理断言：$m >= 2$ 且 $op("gcd")(a, m) = 1$ 时存在整数 $x, y$ 满足 $1 <= abs(x) <= sqrt(m)$、$1 <= abs(y) < sqrt(m)$ 与 $a x equiv y mod m$。对有限变量集 $sigma$ 上的多项式组 $F$，令 $phi_F(n)$ 计数 $x in (bb(Z)/n bb(Z))^sigma$，使 $F$ 中至少有一个多项式在 $x$ 处模 $n$ 的每个素因子均不为零；它是乘法函数，且 $phi_F(p^r) = p^((r-1) abs(sigma)) (p^(abs(sigma)) - N_F(p))$，从而有欧拉乘积 $phi_F(n) = n^(abs(sigma)) product_(p divides n) (1 - N_F(p)/p^(abs(sigma)))$。要求每个 $f(x)$ 都与 $n$ 互素的强形式可由容斥得到，两者对 $F = lr(\{X\})$ 都退化为欧拉函数。

#theorem[素数幂模的根数界][设 $f in bb(Z)[X]$ 的次数为 $D >= 1$，$p$ 为素数且 $f not equiv 0 mod p$。则对一切 $e >= 0$，
$ N(f, p^e) <= D p^(floor(((D-1) e)/D)) . $
此界精确：$f = X^D$ 时取等号；若 $D = 2$ 且 $p$ 不整除判别式，则 $N(f, p^e) <= 2$。]

#proof[对模 $p^k$ 的每个根，用 $f(x_0 + p^k X)$ 的 $p$-进赋值控制其纤维中的根数，再对 $e$ 归纳；单根情形即 Hensel 提升。]

设 $D, N in bb(Z)$。广义 Pell 方程 $X^2 - D Y^2 = N$ 的解是 $bb(Z)[sqrt(D)]$ 中范数为 $N$ 的元素，范数为 $1$ 的解构成的群通过乘法作用于解集，沿轨道的坐标满足二阶递推并由 Chebyshev 多项式 $T_n$、$U_(n-1)$ 表出。若 $D = c^2 D'$，则 $X^2 - c^2 D' Y^2 = N$ 与 $X^2 - D' Y'^2 = N$ 的解一一对应。方程 $x^2 - D y^2 = 1$ 的解不会两个坐标同为偶数；$D$ 为奇数时 $x$ 为奇数当且仅当 $y$ 为偶数，两个坐标皆奇则 $8 divides D$；正解若满足 $a_x < 2D + 1$ 即为基本解。若 $D$ 非平方且 $a_x > 1$，则每个解轨道含有满足 $a_y abs(s_x) <= (a_x - 1) s_y$ 的代表，由 Stolt–Nagell–Robertson 估计其坐标有界，故解集在 $a$ 的整数次幂作用下只有有限多个轨道。

记 $F_n$、$L_n$ 为斐波那契数与卢卡斯数，$pi(d)$、$pi_L(d)$ 为其模 $d$ 的最小正周期。则 $pi_L(d) divides pi(d)$，$5 divides.not d$ 时二者相等，$d = 5$ 时分别为 $20$ 与 $4$；周期对模数有整除单调性，且 $pi(F_(2j)) = 4j$（$j >= 2$）。记 $z(d)$ 为使 $d divides F_n$ 的最小正整数 $n$，则 $d divides F_n$ 当且仅当 $z(d) divides n$，并且 $pi(d)/z(d) in lr(\{1,2,4\})$，等于 $4$ 当且仅当 $z(d)$ 为奇数。更一般地，对 $W_0 = 0$、$W_1 = 1$、$W_(n+2) = a W_(n+1) + b W_n$ 及与 $b$ 互素的模数 $m$，记 $alpha$ 为使 $m divides W_n$ 的最小正指标，$omega$ 为 $W_(alpha+1)$ 模 $m$ 的剩余类，则周期为 $alpha beta$，其中 $beta$ 是 $omega$ 的乘法阶，只可能取 $r$ 或 $2r$，$r$ 为 $(-b)^alpha$ 模 $m$ 的阶；$b = 1$ 时 $beta divides 4$。

数域 $K$ 的理想类 $A$ 的部分 Dedekind zeta 函数 $zeta_K(s, A)$ 在 $bb(C) without lr(\{1\})$ 上全纯，在 $op("Re")(s) > 1$ 时等于类 $A$ 中整理想的范数级数，并按未分歧特征展开为 $zeta_K(s, A) = 1/abs("Cl"(cal(O)_K)) sum_chi chi(A)^(-1) L(s, chi)$；对所有理想类求和恢复 $zeta_K(s)$，二次域中还有 $zeta_K(s, A^(-1)) = zeta_K(s, A)$。实二次域在 $s = -1$ 处的值由 Lang 公式给出，特别地属于 $bb(Q)$；若判别式为 $D = 4d$，Siegel–Zagier 公式给出 $zeta_K(-1) = 1/60 sum_(abs(ell) < sqrt(d)) sigma_1(d - ell^2)$。

记 $M(alpha)$ 为代数数 $alpha$ 的 Mahler 测度。

#theorem[Voutier 下界][设 $alpha$ 是次数 $d >= 2$ 的代数数且不是单位根，则 $op("log") M(alpha) > 2/(op("log")(3d))^3$。]

#proof[若 $alpha$ 的极小多项式不是首一且常数项绝对值为 $1$，则 $M(alpha) >= 2$，而 $d >= 2$ 时右端小于 $op("log") 2$。非互反的代数单位由 Blaschke 乘积给出 $32/25 < M(alpha)$。互反情形先用素数幂降次化归，再按次数分别处理：低次用 Newton 幂和恒等式与 Chebyshev 多项式，高次用合流 Vandermonde 行列式的 Hadamard 估计，其中 Rodrigues 多项式控制列向量的平方和，素数幂之和由 Chebyshev 的 30 恒等式估计。]

于是次数不超过 $n$ 的代数整数若不是单位根，必有共轭数 $beta$ 满足 $abs(beta) > 1 + 1/(30 n^2 op("log")(6n))$；又若 $P = P_0 + X^r P_1$ 的两段在 Weil 高度上相差足够大，则 $P(alpha) != 0$。
