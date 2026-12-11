== 截断五边形级数、theta 函数与多重和恒等式

#definition[记号][设 $R$ 为交换环。对 $t, q in R$ 与 $n in bb(N)$ 记 $(t; q)_n = product_(i=0)^(n-1) (1 - t q^i)$；在 $norm(q) < 1$ 的完备赋范域中再记 $(t; q)_infinity = product_(i=0)^infinity (1 - t q^i)$。对 $w != 0$ 定义乘法 Jacobi theta 函数 $theta_q(w) = (w; q)_infinity (q w^(-1); q)_infinity$，并简记 $[a; q]_infinity = theta_q(a)$。高斯 $q$-二项式系数 $binom(n, k)_q$ 对整数 $n, k$ 约定为：$n < 0$ 或 $n < k$ 时取零，其余情形取通常的 $q$-二项式系数。]

乘法 theta 函数满足反演 $theta_q(w^(-1)) = -w^(-1) theta_q(w)$ 与反射 $theta_q(q / w) = theta_q(w)$，并对任意 $k in bb(Z)$ 满足拟周期性 $theta_q(q^k w) = (-1)^k q^(-k(k-1)/2) w^(-k) theta_q(w)$；当 $norm(q) < 1$ 时其零点恰为 $q$ 的整数次幂。基的分解 $theta_q(w) = theta_(q^2)(w) theta_(q^2)(q w)$ 与变元平方恒等式 $theta_(q^2)(w^2) = theta_q(w) theta_q(-w)$ 给出各种奇偶剖分。

#theorem[Jacobi 三重积][设 $norm(q) < 1$ 且 $z != 0$，则
$ (q; q)_infinity theta_q(z) = sum_(n in bb(Z)) (-1)^n q^(n(n-1)/2) z^n . $
等价地，对 $norm(a b) < 1$ 与 $a, b != 0$，Ramanujan 的一般 theta 函数
$ f(a, b) = sum_(k in bb(Z)) a^(k(k+1)/2) b^(k(k-1)/2) $
等于 $(-a; a b)_infinity (-b; a b)_infinity (a b; a b)_infinity$。]

#proof[前一等式中取基 $a b$、变元 $z = -a$ 即得后一形式；双边级数在 $norm(a b) < 1$ 时绝对收敛，故逐项整理合法。]

theta 函数还满足加法公式 $f(a, a b^2) f(b, a^2 b) = f(a, b) psi(a b)$。在 $x = -1$ 处对 Watson 五重积求导，得到 $frac(dif, dif x) lr(|_(x = -1)) cal(Q)(x; q) = (q; q)_infinity^3 (q; q^2)_infinity^2$，其 theta 形式为
$ sum_(k in bb(Z)) (6 k + 1) q^(k(3 k + 1)/2) = phi(-q)^2 (q; q)_infinity 。 $

取 $phi(q) = f(q, q)$、$psi(q) = f(q, q^3)$，便得到 Gauss 恒等式 $(q; q)_infinity psi(q) = (q^2; q^2)_infinity^2$ 与五次恒等式 $phi(q) (q; q)_infinity^2 (q^4; q^4)_infinity^2 = (q^2; q^2)_infinity^5$。在形式 Laurent 级数中，Watson 五重积恒等式
$ (q; q)_infinity [-z; q]_infinity (q z^2; q^2)_infinity (q z^(-2); q^2)_infinity = sum_(n in bb(Z)) (-1)^n q^(n(3n-1)/2) (z^(3n) + z^(1 - 3n)) $
对任意交换环成立；同一框架还给出 Schröter 公式、Weierstrass 三项恒等式与 Warnaar 的四参数 theta 恒等式。设 $0 < norm(q) < 1$、$omega != 0$、$N >= 1$，若全纯函数 $f: bb(C)^times -> bb(C)$ 不恒为零且满足 $f(x) = omega (-x)^N f(q x)$，则它可分解为 $f(x) = Theta_0 product_(i=1)^N theta_q(x / z_i)$，其中 $Theta_0 != 0$、$z_i != 0$；当各 $z_i$ 的 $q$-轨道互不相交时，相应零点都是单零点。

#definition[广义截断五边形级数][设 $K$ 为域，$r, j in bb(N)$，$t, q in K$。定义截断多项式
$ P_r(t, q; j) = 1 - t q^((r+1) j) sum_(s=0)^(r-1) q^((j+1) s) (t q^(r j); q)_s ， $
并在 $(q; q)_j != 0$ 时定义
$ T_r(t, q; j) = (-1)^j q^((2 r + 1) binom(j, 2) + r j) t^j frac((t; q)_(r j), (q; q)_j) P_r(t, q; j) 。 $]

截断多项式满足 $P_0(t, q; j) = 1$ 与 $P_r(t, q; 0) = (t; q)_r$，其结构由多基分解 $product_(i=0)^(r-1) (t q^i; q^r)_j = (t; q)_(r j)$ 支配。在 $r = 1$ 时有 Kolitsch–Yao 型桥接：若对所有 $j < k$ 有 $(q; q)_j != 0$，则
$ (t; q)_k sum_(j=0)^(k-1) frac((-1)^j q^(k j + binom(j, 2)) t^j, (q; q)_j) = sum_(j=0)^(k-1) T_1(t, q; j) 。 $
尾级数 $U_r(t, q; k) = sum_(j=0)^infinity q^(k j) (t; q)_(r k + j)$ 在 $k >= 1$、$norm(q) < 1$ 时绝对收敛，并满足耦合递推
$ (1 - q^k) U_r(t, q; k) + t q^(2 r k + r + k) U_r(t, q; k + 1) = (t; q)_(r k) P_r(t, q; k) 。 $

#theorem[广义截断五边形定理][设 $r >= 1$、$norm(q) < 1$，$t$ 任意。则级数 $sum_(j=0)^infinity T_r(t, q; j)$ 绝对收敛，且
$ sum_(j=0)^infinity T_r(t, q; j) = (t; q)_infinity 。 $
若此外 $k >= 1$ 且 $norm(t q^(r k)) < 1$，则有限截断公式
$ frac(sum_(j=0)^(k-1) T_r(t, q; j), (t; q)_infinity) = 1 + (-1)^(k-1) sum_(n=0)^infinity R_(r, k)(t, q; n) $
成立，其中 $R_(r, k)(t, q; 0) = 0$，而对 $n >= 1$，
$ R_(r, k)(t, q; n) = frac(q^(binom(k, 2) + r k n) t^n, (q; q)_n) binom(n - 1, k - 1)_q 。 $]

#proof[余项级数与尾级数 $U_r(t, q; k)$ 满足乘积公式，结合两族尾级数的耦合递推即得有限形式；再令 $k -> infinity$，由控制收敛得到极限等式。条件 $norm(t q^(r k)) < 1$ 不可省去：在 $r = 2$、$k = 1$、$q = 1/2$、$t = (1/2)^(-5/2)$ 时余项级数发散。]

#theorem[Warnaar 多重和变换][设 $norm(q) < 1$ 且 $q != 0$，整数 $a_0 >= a_1 >= dots >= a_k$ 与整数 $b$ 满足 $a_k + b >= 0$。则对 $m in bb(N)^(k+1)$ 求和的左端多重和等于 $(q; q)_infinity^(-1)$ 乘以右端多重和：左端一般项含因子 $q^(sum_i m_i (m_i - a_i))$ 与 $(q; q)_(m_0)^(-1)$，右端一般项由 $q$-二项式系数给出，最后一个上指标为 $max(a_k + b, 0)$，且只有有限多个非零项。]

#proof[先在域上对有限截断证明单变量的代数变换，再利用 $norm(q) < 1$ 时 $1 - q^(n+1)$ 非零以及 $q$-二项式系数的一致有界性取极限。]

#corollary[$A_2$ 型 Andrews–Gordon 恒等式][对任意 $k >= 1$ 与 $norm(q) < 1$（包括 $q = 0$），模数为 $3 k + 4$ 的正号 $A_2$ 型 Andrews–Gordon 多重和恒等式成立；对 $k >= 2$，模数为 $3 k + 8$ 的负号恒等式成立。负号情形的基例为：对任意 $s, n in bb(N)$ 与 $norm(q) < 1$，
$ (q; q)_infinity sum_(m=0)^infinity frac(q^(m^2 + m n + n^2 + s m), (q; q)_m (q; q)_(m + n + s)) = q^(n^2) 。 $]

整数指标的 $q$-二项式系数满足反射对称 $binom(n, n - k)_q = binom(n, k)_q$、递推 $binom(n + 1, k)_q = q^(max(k, 0)) binom(n, k)_q + binom(n, k - 1)_q$ 及其对偶形式，并在 $norm(q) < 1$ 时有极限 $lim_(L -> infinity) binom(L, j)_q = (q; q)_j^(-1)$ 与 $lim_(L -> infinity) binom(2 L + a, L - j)_q = (q; q)_infinity^(-1)$。

记 $E(X) = (X; X)_infinity$、$E_k = E(X^k)$。则在任意交换环上有 $phi(-X) = phi(X^4) - 2 X psi(X^8)$、$phi(X)^2 = phi(X^2)^2 + 4 X psi(X^4)^2$，以及 Hirschhorn 的剖分
$ E_3 E_1^(-1) = E_4 E_6 E_16 E_24^2 (E_2^2 E_8 E_12 E_48)^(-1) + X E_6 E_8^2 E_48 (E_2^2 E_16 E_24)^(-1) ， $
而 $E^(-2)$、$E^(-8)$、$E_3^3 E_1^(-1)$ 与 $E_1 (E_3^3)^(-1)$ 的剖分形式相同。设 $p$ 为素数、$j >= 1$、$m != 0$，并记 $P_m(X) = P(X^m)$，其中 $P$ 为五边形级数，则在模 $p^j$ 的形式幂级数环中有 $P_m^(p^j k) = P_(p m)^(p^(j-1) k)$；模 $4$ 时等式 $P^4 = P_4$ 不成立，说明指数不能随意降低。

Winquist 恒等式把四重 theta 乘积除以 $(q; q)_infinity^2$ 后表示为四个 $chevron.l a^3; q^3 chevron.r_infinity$ 型乘积的交错和，并满足反对称性 $W(b, a; q) = -(b / a) W(a, b; q)$；其形式 Laurent 级数在代入 $q$ 后绝对收敛到上述解析乘积。同一形式框架下的弱 Bailey 引理给出 Durfee 平方恒等式 $E(X) sum_(n=0)^infinity frac(X^(n^2), (X; X)_n^2) = 1$。最后，对 $s in bb(N)$ 与 $norm(q) < 1$ 有 Lambert 级数恒等式
$ sum_(k >= 1) frac(k^s q^k, 1 - q^k) = sum_(n >= 1) sigma_s(n) q^n ， $
以及带交错号与只取奇数指标的变体。

#example[具体取值][在 $bb(C)$ 上取 $q = 1/2$、$a = 1$、$j = 1$，则 $lim_(L -> infinity) binom(2 L + 1, L - 1)_(1/2) = (1/2; 1/2)_infinity^(-1) != 0$；而 $binom(4, 2)_2 = 35$。]
