== 连续对偶 Hahn 测度与 Jacobi 多项式的渐近估计

设 $a, b > 0$，$c in bb(R)$。连续对偶 Hahn 正交测度由 $(0, infinity)$ 上的连续密度与至多有限个离散质量组成。

#definition[连续对偶 Hahn 权与正交泛函][
连续密度为
$ w_(a,b,c)(y) = norm(frac(Gamma(a + i y) Gamma(b + i y) Gamma(c + i y), Gamma(2 i y)))^2 . $
对满足 $c + j < 0$ 的自然数 $j$（共 $max(0, ceil(-c))$ 个），离散质量位于点 $i (c + j)$，其大小 $lambda_j (a, b, c)$ 由 $Gamma$ 函数与升阶 Pochhammer 符号给出，在 $j = 0$ 处化为
$ frac(Gamma(a - c) Gamma(b - c) Gamma(a + c) Gamma(b + c), Gamma(-2 c)) . $
于是对可积的检验函数 $f$，
$ Lambda_(a,b,c)(f) = frac(1, 2 pi) integral_0^infinity f(y) w_(a,b,c)(y) dif y + sum_(j < max(0, ceil(-c))) lambda_j (a,b,c) f(i (c + j)) . $
]

权函数非负，关于 $(a, b)$ 对称，并且是 $y$ 的偶函数；对任意自然数 $N$，函数 $(1 + abs(y))^N w_(a,b,c)(y)$ 在 $(0, infinity)$ 上可积。当 $c >= 0$ 时没有离散质量，泛函退化为连续积分。

#lemma[Barnes 核与参数平移][
令
$ K_(a,b,c)(z) = - frac(Gamma(a+z) Gamma(b+z) Gamma(c+z) Gamma(a+1-z) Gamma(b+1-z) Gamma(c+1-z) sin(2 pi z), pi) . $
则 $K_(a,b,c)(1 - z) = - K_(a,b,c)(z)$，且在虚轴上
$ K_(a,b,c)(i y) + K_(a,b,c)(- i y) = (c^2 + y^2 - (a + c)(b + c)) w_(a,b,c)(y) . $
若 $c > 0$，则把积分路径竖直平移可得
$ Lambda_(a,b,c+1)^("cont")(1) = (a + c)(b + c) Lambda_(a,b,c)^("cont")(1) , $
因而 $Lambda_(a,b,c+n)^("cont")(1) / (Gamma(a+c+n) Gamma(b+c+n))$ 与 $n$ 无关。
]

#theorem[总质量恒等式][
设 $a, b > 0$。若 $c > 0$，则连续部分满足
$ Lambda_(a,b,c)^("cont")(1) = Gamma(a + b) Gamma(a + c) Gamma(b + c) . $
若 $c in bb(R)$ 且 $a + c, b + c in.not bb(Z)_(<= 0)$，则整个泛函满足同一等式：
$ Lambda_(a,b,c)(1) = Gamma(a + b) Gamma(a + c) Gamma(b + c) . $
]

#proof[
平移递推表明商 $Lambda_(a,b,c)^("cont")(1) / (Gamma(a+c) Gamma(b+c))$ 与 $c$ 无关；令 $c$ 趋于正无穷并作代换 $y = sqrt(c) u$，由 Stirling 公式得极限 $Gamma(a + b)$。一般的 $c$ 则由 $c$ 方向的一步平移公式以及离散质量的移位公式
$ lambda_m (a,b,c+1) = - (m+1)(2c+m+1) lambda_(m+1)(a,b,c) $
归约到 $c > 0$ 的情形。
]

泛函在参数 $a$ 处的一步平移满足 $Lambda_(a,b,c)((a + i y)(a - i y) f) = Lambda_(a+1,b,c)(f)$。反复迭代即得 Pochhammer 矩的精确值
$ Lambda_(a,b,c)((a + i y)_k (a - i y)_k) = Gamma(a + b + k) Gamma(a + c + k) Gamma(b + c) , $
以及对 $(a, c)$ 同时平移的变体
$ Lambda_(a,b,c)((a+i y)_k (a-i y)_k (c+i y)_r (c-i y)_r) = Gamma(a+b+k) Gamma(a+c+k+r) Gamma(b+c+r) ; $
参数 $b$ 的情形由对称性得到。

以下转向 Jacobi 多项式。设 $-1 < alpha$，$-1 < beta$，并记 $P_n = P_n^((alpha,beta))$。

#definition[Sonin 能量与 Liouville 变换][
Sonin 能量为
$ E_n(x) = P_n(x)^2 + frac(1 - x^2, n (n + alpha + beta + 1)) (P_n'(x))^2 . $
令 $x = cos theta$，$theta in (0, pi)$，并置
$ u_n(theta) = sin(theta/2)^(alpha + 1/2) cos(theta/2)^(beta + 1/2) P_n(cos theta) , $
$ Q_n(theta) = lr((n + (alpha + beta + 1)/2))^2 + frac(1/4 - alpha^2, 4 sin(theta/2)^2) + frac(1/4 - beta^2, 4 cos(theta/2)^2) . $
则 $u_n'' + Q_n u_n = 0$，相应的 Liouville–Sonin 能量为
$ cal(E)_n(theta) = u_n(theta)^2 + frac((u_n'(theta))^2, Q_n(theta)) . $
]

正交化 Jacobi 多项式满足 Christoffel–Darboux 求和公式：令 $C$ 为三项递推中的中心系数，$a_n$ 为次对角系数，则
$ (X - C y) sum_(j < n) p_j(y) p_j(X) = a_n lr((p_(n-1)(y) p_n(X) - p_n(y) p_(n-1)(X))) . $
在第 $k$ 个 Gauss 节点 $y = x_(n,k)$ 处取值得 Nevai 恒等式
$ frac(1, p_(n-1)(x_(n,k))) = a_n lambda_(n,k) p_n'(x_(n,k)) , $
它把求积权与节点处的导数联系起来。递推系数 $a_n$ 有与 $n$ 无关的上下界，而端点处 $p_n(1)$ 与 $n^(alpha + 1/2)$ 同阶。所用的解析输入是 Gamma 函数之比的两侧估计：对任意实数 $r, s$，
$ frac(Gamma(t + r), Gamma(t + s)) asymp t^(r - s) quad (t -> infinity) , $
以及广义二项式系数 $binom(t + beta, t)$ 与 $t^beta$ 同阶的相应估计。

直接求导得
$ E_n'(x) = 2 frac((alpha + beta + 1) x - (beta - alpha), n (n + alpha + beta + 1)) (P_n'(x))^2 , $
故当 $alpha, beta > 0$ 时 $E_n$ 在 $x >= (beta - alpha)/(alpha + beta + 1)$ 上单调不减，从而 $abs(P_n(x)) <= P_n(1)$。若在区间 $[a, b] subset (0, pi)$ 上 $Q_n > 0$ 且 $integral_a^b abs(Q_n')/Q_n dif theta <= M$，则对任意 $theta_1, theta_2 in [a, b]$ 有 $e^(-M) cal(E)_n(theta_1) <= cal(E)_n(theta_2)$。

#theorem[Szegő 点态界][
设 $-1 < alpha$，$-1 < beta$。若 $-1 < alpha < -1/2$，则存在常数 $C$ 使对一切 $n >= 1$ 与 $x in [0, 1]$ 有 $abs(P_n(x)) <= C n^(-1/2)$。若 $alpha >= -1/2$，则存在 $c, C > 0$，使对一切 $n >= 1$ 与 $theta in [0, pi/2]$：当 $theta <= c/n$ 时 $abs(P_n(cos theta)) <= C n^alpha$，当 $theta > c/n$ 时由 $C n^(-1/2) theta^(-alpha - 1/2)$ 型的界控制。
]

#proof[
在 $[c/n, pi - c/n]$ 上 $Q_n$ 与 $n^2$ 同阶且 $integral abs(Q_n')/Q_n$ 一致有界，于是 Grönwall 估计与分部积分给出 $cal(E)_n = O(n^(-1))$，再由 $u_n^2 <= cal(E)_n$ 得到内点界；端点附近改用 Sonin 单调性与 $P_n(1)$ 的阶。左半区间上的对应结论以及导数界 $abs(P_n'(x)) <= C n^(alpha + 2)$ 由 $alpha$、$beta$ 互换的反射对称性得到。
]

#theorem[Gauss–Jacobi 求积权与零点间距][
设 $-1 < gamma$，$-1 < delta$，$x_(n,1) < dots < x_(n,n)$ 为 $P_n^((gamma,delta))$ 的零点，$lambda_(n,k)$ 为相应的 Gauss 求积权，$p_n$ 为标准正交化的 Jacobi 多项式。则
$ lambda_(n,k) = frac(2n + gamma + delta + 1, (1 - x_(n,k)^2) (p_n'(x_(n,k)))^2) , $
且存在与 $n$、$k$ 无关的常数 $0 < c <= C$，使
$ c frac((1 - x_(n,k))^(gamma + 1/2) (1 + x_(n,k))^(delta + 1/2), n) <= lambda_(n,k) <= C frac((1 - x_(n,k))^(gamma + 1/2) (1 + x_(n,k))^(delta + 1/2), n) . $
此外，对内点零点 $x_(n,k) <= t <= x_(n,k+1)$ 有
$ c frac(sqrt(1 - t^2), n) <= x_(n,k+1) - x_(n,k) <= C frac(sqrt(1 - t^2), n) , $
而 $1 - x_(n,n)$ 与 $n^(-2)$ 同阶。
]

#proof[
上界来自 Posse–Markov–Stieltjes 上下和不等式给出的局部积分包络以及端点处的直接积分比较；内点下界则由 Sonin–Gronwall 估计与零点间距界给出。
]

Gauss–Jacobi–Lobatto 节点与权有类似的结论：端点权分别与 $(n+1)^(-(2 beta + 2))$、$(n+1)^(-(2 alpha + 2))$ 同阶，内点权与相应权函数在节点处的值除以 $n$ 同阶。

与上述上界相配，在 $[c_0/n, pi - c_0/n]$ 上 Liouville 能量有 $Omega(n^(-1))$ 型的下界，从而每个长度 $1/n$ 的角度块 $[a, b] subset [c_0/n, pi/2]$ 上的平方积分有 $Omega(n^(-2))$ 型的下界。这两个方向合起来给出内点处 $Theta(n^(-1))$ 的估计；它的精确性可由偶数次超球多项式在 $x = 0$ 处的值
$ P_(2m)^((alpha,alpha))(0) = (-1)^m 4^(-m) binom(alpha + 2m, m) $
看出：当 $alpha < -1/2$ 时，$abs(P_n^((alpha,alpha))(0))$ 不是 $O(n^alpha)$。

在 Nevai 类中，三项递推系数收敛的正交多项式系的平方依测度弱收敛。具体到 Jacobi 情形，对 $[-1, 1]$ 上连续的函数 $f$，
$ integral_(-1)^1 (1 - x)^alpha (1 + x)^beta f(x) p_n(x)^2 dif x -> frac(1, pi) integral_(-1)^1 frac(f(x), sqrt(1 - x^2)) dif x , $
而经典 Jacobi 多项式的平方范数乘以 $n$ 趋于 $2^(alpha + beta)$。带权平方积分 $integral_0^1 (1 - x)^tau P_n(x)^2 dif x$ 的阶随 $tau + 1/2$ 与 $alpha$ 的大小关系分为三种：$n^(2(alpha - tau - 1))$、$n^(-1) op("log") n$ 与 $n^(-1)$。

最后，对 $alpha, beta > -1/2$ 且 $gamma > alpha - 1/2$，一维 Jacobi Cesàro 核满足
$ frac(1, n) integral_(-1)^1 abs(K_n^((alpha, beta; gamma))(1, u)) (1 - u)^(alpha - 1/2) (1 + u)^beta dif u <= C . $
其证明基于 $r$ 重 Abel 分部求和（它把参数 $alpha$ 提升为 $alpha + r$）以及高阶 Cesàro 核按低阶核的凸组合展开；由此还可得到该加权 $L^1$ 界关于 Cesàro 阶的单调性。
