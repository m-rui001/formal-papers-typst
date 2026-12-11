== 临界值、三次根、对偶 Bernstein 基与乘子不等式

设 $f$ 是拓扑空间上的实值函数。称 $a$ 是 $f$ 的严格局部极小点，若在 $a$ 的某个去心邻域上恒有 $f(a) < f(x)$；严格局部极大点类似。记 $cal(A) q$ 为实多项式 $q$ 锚定在原点的形式原函数，即 $cal(A)(sum a_n X^n) = sum frac(a_n, n+1) X^(n+1)$。它满足微积分基本定理，并且当 $q != 0$ 时其次数为 $op("deg") q + 1$。

#definition[结点导数多项式与临界增量][
给定结点组 $y = (y_0, ..., y_(M-1)) in bb(R)^M$，令
$ D_y (X) = (M+1) product_(k=0)^(M-1) (X - y_k), quad L_(y,j)(X) = (M+1) product_(k != j) (X - y_k), quad P_y = cal(A)(D_y). $
当结点互异时，$L_(y,j)$ 张成次数不超过 $M-1$ 的实多项式空间，且 $D_y = sum_j L_(y,j)$。记 $cal(C)_m$ 为由各分量严格为正且严格递增的 $u in bb(R)^m$ 构成的开集；在 $u$ 之前添上 $0$ 得结点组 $tilde(u)$，临界增量映射 $Phi_m$ 的第 $i$ 个分量为
$ (-1)^(m-i) (P_(tilde(u))(tilde(u)_(i+1)) - P_(tilde(u))(tilde(u)_(i))). $
]

#theorem[结点多项式的极值与临界增量映射][
以 $(y,x)$ 为变量的函数 $P_y(x)$ 在 $bb(R)^M times bb(R)$ 上光滑，其沿 $(v, upright("d")x)$ 的方向导数为
$ D_y(x) upright("d")x - sum_j v_j cal(A)(L_(y,j))(x). $
若 $y$ 严格递增，则 $D_y$ 在每个 $(y_i, y_(i+1))$ 上符号严格交错，每个结点都是 $P_y$ 的严格局部极值点，函数 $(-1)^(m-i) P_y$ 在 $[y_i, y_(i+1)]$ 上严格单调，且 $P_y(t) -> +infinity$ 当 $t -> +infinity$。此外 $Phi_m$ 光滑，且在 $cal(C)_m$ 上各分量严格为正。
]
#proof[符号交错性来自 $D_y$ 在相邻结点之间恰有一个单根，结点两侧的变号给出严格局部极值与逐段单调性。方向导数由对各 $y_j$ 求导并应用乘积法则得到，光滑性则由多项式函数的光滑复合推出。]

实三次多项式 $P(X) = a X^3 + b X^2 + c X + d$ 的两个协变式为
$ Delta_0 = b^2 - 3 a c, quad Delta_1 = 2 b^3 - 9 a b c + 27 a^2 d, $
它们满足恒等式 $27 a^2 op("disc")(P) = 4 Delta_0^3 - Delta_1^2$；当 $a != 0$ 且判别式为正时 $Delta_0 > 0$。令
$ rho = frac(-Delta_1, 2 (sqrt(Delta_0))^3), quad theta = frac(op("arccos") rho, 3) in [0, pi/3], $
并定义
$ w_1 = frac(-b + 2 sqrt(Delta_0) cos(theta + 2 pi / 3), 3 a), quad w_2 = frac(-b + 2 sqrt(Delta_0) cos(theta + 4 pi / 3), 3 a), quad w_3 = frac(-b + 2 sqrt(Delta_0) cos theta, 3 a). $

#theorem[三次多项式的有序实根][
设 $a > 0$，$op("disc")(P) >= 0$ 且 $Delta_0 > 0$。则 $rho in [-1,1]$，$w_1 <= w_2 <= w_3$，并且
$ P(X) = a (X - w_1)(X - w_2)(X - w_3). $
三根两两不同当且仅当判别式为正；判别式为零时恰有一对重根，当 $Delta_1 > 0$ 时为 $w_2 = w_3$，其余情形由对称性得到。若判别式为正，则 $P(z) < 0$ 当且仅当 $z < w_1$ 或 $z in (w_2, w_3)$，而 $P(z) > 0$ 当且仅当 $z in (w_1, w_2)$ 或 $z > w_3$。此外，$w_1$ 在系数连续且 $a > 0$、$Delta_0 > 0$ 的任意子集上连续。
]

根的次序来自 $theta in [0, pi/3]$ 时三个余弦值的次序，分解式则由和为零、两两乘积之和为 $-3/4$、积为 $frac(1,4) cos(3 theta)$ 这三条三角恒等式给出。

在 $[0,1]$ 上，$L$ 次 Bernstein 多项式 $B_(L,i)(X) = binom(L,i) X^i (1-X)^(L-i)$ 的 Gram 矩阵是 Hilbert 矩阵在 Bernstein 基下的像，而单项式 Gram 矩阵的 $(a,b)$ 元为 $integral_0^1 x^(a+b) dif x = frac(1, a+b+1)$；以各 $B_(L,i)$ 的单项式系数为行的上三角换基矩阵可逆。Jüttler 的正交原子为
$ p_(L,k)(X) = sum_(j=k)^L (-1)^j binom(L+k+1, L-j) binom(L-k, L-j) X^j (1-X)^(L-j), $
它等于 $(-1)^L X^k$ 乘以参数为 $(2k+2, 1, L-k)$ 的平移 Jacobi 多项式。反复分部积分给出原子两两正交且 $norm(p_(L,k))_2^2 = frac(1, 2k+1)$；以 $A$ 记把 Bernstein 基变为原子的矩阵、$G$ 记其 Gram 矩阵，则 $A G A^"T" = op("diag")(frac(1, 2k+1))_k$。存在显式系数 $C_(L,ell,j)$，使 $D_(L,j) = sum_(ell=0)^L C_(L,ell,j) B_(L,ell)$ 与 Bernstein 基在 $L^2([0,1])$ 上严格双正交，且这样的 $D_(L,j)$ 在次数不超过 $L$ 的多项式中唯一；此外 $integral_0^1 D_(L,j)(x) dif x = 1$，$sum_(j=0)^L D_(L,j) = L + 1$，跨次数配对也有显式闭式。

若 $p = sum_(k=0)^n p_k X^k in bb(C)[X]$ 满足 $abs(p_k) = 1$，称 $p$ 为 $n$ 次 Kahane 多项式，其全体记为 $cal(K)_n$；系数取 $plus.minus 1$ 的实多项式构成 $cal(L)_n subset cal(K)_n$。Parseval 恒等式给出 $frac(1, 2 pi) integral_0^(2 pi) abs(p(e^(i t)))^2 dif t = n + 1$，从而 $sqrt(n+1) <= op("max")_(abs(z)=1) abs(p(z))$，且单位圆上的最小模不超过 $sqrt(n+1)$；当 $n >= 1$ 时，不存在在单位圆上恒取模 $sqrt(n+1)$ 的 Kahane 多项式。Euler 导数 $D = X frac(upright("d"), upright("d") X)$ 满足 $(D^m p)_k = k^m p_k$，故 $norm(D^m p)_2^2 = sum_(k=0)^n k^(2m)$，而离散 Riemann 和 $frac(1, n^r (n+1)) sum_(k=0)^n k^r$ 趋于 $frac(1, r+1)$。若 $(P_n)$ 是 $cal(K)_n$ 中的超平坦序列，即 $abs(P_n(z))$ 在单位圆上一致趋于其最大模，则 Erdélyi 的 Bernstein 因子渐近给出 $lim_(n -> infinity) frac(norm(P_n')_(bb(T)), n norm(P_n)_(bb(T))) = 1$，对每个 $q > 0$ 的单位圆 $L^q$ 范数以及各阶导数的相应比值同样如此。系数单模性不可省：$R_n = 1 + sqrt(n+1) X^(floor(n/2)) + X^n$ 仍超平坦，而 $D_n = sum_(k=0)^n X^k$ 不超平坦，且 $frac(norm(D_n')_(bb(T)), n norm(D_n)_(bb(T))) = frac(1,2)$。与之相关，若整函数 $g$ 满足 $g(0) = 1$、在实轴上模为 $1$、在上半平面模不超过 $1$ 且为指数型，则 $g(z) = op("exp")(i c z)$，其中 $c in [0,1]$ 唯一。

对 $p in bb(C)[X]$ 与 $0 <= q < infinity$，单位圆 Hardy 平均范数在 $q > 0$ 时为 $norm(p)_(H^q(bb(T))) = (frac(1, 2 pi) integral_0^(2 pi) abs(p(e^(i theta)))^q dif theta)^(1/q)$，在 $q = 0$ 时取 Mahler 测度 $M(p)$；它非负，$M(p) <= norm(p)_(H^q(bb(T)))$，随 $q$ 单调不减，在 $q = 0$ 处右连续，且为零当且仅当 $p = 0$。Arestov 的 $n$ 次乘子算子为 $M_gamma (sum a_k X^k) = sum_(k=0)^n gamma_k a_k X^k$，其边界范数常数为 $norm(gamma)_n = op("max")(abs(gamma_0), abs(gamma_n))$。称 $gamma$ 是容许的，若它恒为零，或 $M_gamma$ 保持根落在闭单位圆内，或保持根落在闭单位圆外；这一性质在共轭倒数反射下不变。

#theorem[Arestov 不等式][
设 $gamma$ 为容许的 $n$ 次乘子，$p$ 为次数不超过 $n$ 的复多项式。则
$ M(M_gamma p) <= norm(gamma)_n M(p), $
并且对每个 $q > 0$ 有 $norm(M_gamma p)_(L^q(bb(T))) <= norm(gamma)_n norm(p)_(L^q(bb(T)))$；结合 $q -> 0^+$ 时的右连续性，同一估计对整个 Hardy 尺度 $0 <= q < infinity$ 成立。
]
#proof[对任意凸的非减函数 $psi$，先用 Jensen–Fubini 截断恒等式把 $op("log") abs(M_gamma p)$ 的积分化为平移多项式的 Mahler 测度，再用二进分段线性凸函数逼近 $psi$ 并由单调收敛取极限，即得一般的凸单调积分不等式。取 $psi(t) = op("exp")(q t)$ 得 $L^q$ 情形，令 $q -> 0^+$ 得 $q = 0$ 的情形。]

取 $gamma_k = k$：由 Gauss–Lucas 定理它是容许的，且在次数不超过 $n$ 的多项式上 $M_gamma p = X p'$，故对一切 $q >= 0$ 有 $norm(p')_(H^q(bb(T))) <= n norm(p)_(H^q(bb(T)))$。更一般地，Rahman 算子的单项式乘子 $mu_k = c_0 + frac(c_1 n, 2) k + frac(c_2 (n/2)^2, 2) k(k-1)$ 也是容许的，其边界常数等于特征多项式在 $n/2$ 处的模，因而同样满足上述收缩估计。反之，非容许的乘子可以使该估计严格失效。
