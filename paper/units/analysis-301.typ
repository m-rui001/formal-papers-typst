== 半经典正交多项式、Wilson 多项式与圆盘多项式

设 $s subset bb(R)$，$w : bb(R) -> bb(R)$ 为权函数，记 $h_n = integral_s P_n(x)^2 w(x) dif x$，并以 $p_1(n)$ 表示 $P_n$ 中 $X^(n-1)$ 的系数。权函数的外势为 $v(x) = -log w(x)$。若各单项式与权的乘积在 $s$ 上可积，且非零多项式的平方积分严格为正，则对单项式基施行 Gram-Schmidt 正交化即得到首一正交多项式组；同一 $s$ 与 $w$ 的首一正交多项式组唯一。

#definition[首一正交多项式组与 Pearson 方程][
若 $P_n$ 是首一 $n$ 次多项式，且对一切 $m, n$ 有
$ integral_s P_m(x) P_n(x) w(x) dif x = h_n delta_(m n), $
则称序列 $P_n$ 为 $s$ 上关于 $w$ 的首一正交多项式组。若 $sigma w$ 在每点 $x in s$ 可微且
$ (sigma w)'(x) = tau(x) w(x), $
则称 $w$ 在 $s$ 上满足系数为 $sigma, tau$ 的 Pearson 方程。
]

#theorem[三项递推与 Christoffel-Darboux 恒等式][
令 $alpha_n = h_n^(-1) integral_s x P_n(x)^2 w(x) dif x$，$beta_n = h_n / h_(n-1)$（$n >= 1$），并令 $beta_0 = 0$。则
$ x P_n(x) = P_(n+1)(x) + alpha_n P_n(x) + beta_n P_(n-1)(x), quad sum_(j=0)^(n-1) alpha_j = -p_1(n). $
再生核 $K_n(z, y) = sum_(j=0)^(n-1) P_j(z) P_j(y) / h_j$ 满足
$ (z - y) K_(n+1)(z, y) = frac(P_(n+1)(z) P_n(y) - P_n(z) P_(n+1)(y), h_n). $
]

#proof[将 $x P_n$ 按正交基展开，由它与次数低于 $n-1$ 的多项式正交得到三项递推，系数由内积算出；比较首一多项式的次首项系数即得望远镜式。把递推式乘以 $P_j(y)/h_j$ 后求和并裂项相消，即得核恒等式。]

半经典权函数的微分结构由阶梯算子刻画。设 $v'$ 为势的导数，$K(z, y)$ 为差商核，并设加权分部积分的边界项在区域 $D$ 上消失。令
$ A_n(z) = frac(integral_s K(z, y) P_n(y)^2 w(y) dif y, h_n), quad B_n(z) = frac(integral_s K(z, y) P_n(y) P_(n-1)(y) w(y) dif y, h_(n-1)). $

#theorem[阶梯算子方程与相容条件][
在上述假设下，对一切 $n$ 与 $z in D$ 有
$ P_n'(z) + B_n(z) P_n(z) = beta_n A_n(z) P_(n-1)(z), $
$ P_(n-1)'(z) - (B_n(z) + v'(z)) P_(n-1)(z) = -A_(n-1)(z) P_n(z), $
并且
$ B_(n+1)(z) + B_n(z) = (z - alpha_n) A_n(z) - v'(z), $
$ 1 + (z - alpha_n)(B_(n+1)(z) - B_n(z)) = beta_(n+1) A_(n+1)(z) - beta_n A_(n-1)(z). $
]

#proof[对 $P_n'(z)$ 与权函数的乘积作加权分部积分，把导数移到权上，再用差商核的定义与三项递推，即得升降两个阶梯算子方程；将递推代入后相加、相减，得到两条相容条件及其对 $n$ 求和的形式。]

#proposition[参数微分公式][
设权函数族 $w(t, x)$ 在 $t_0$ 处有关于参数的导数 $w'(x)$，并设矩的可积性与正定性在 $t_0$ 附近成立。则 $P_n$ 的各系数在 $t_0$ 可微，其导数多项式的次数小于 $n$，且
$ h_n'(t_0) = integral_s P_n(x; t_0)^2 w'(x) dif x, $
$ p_1(n)'(t_0) = -frac(integral_s P_n(x; t_0) P_(n-1)(x; t_0) w'(x) dif x, h_(n-1)(t_0)), $
$ alpha_n'(t_0) = p_1(n)'(t_0) - p_1(n+1)'(t_0). $
]

由平方范数的导数还可得 $beta_n$ 的对数导数等于 $h_n'/h_n$ 与 $h_(n-1)'/h_(n-1)$ 之差。将首一多项式除以 $sqrt(h_n)$ 即得首项系数为正的标准正交组；乘法算子在其下的矩阵 $X_P$ 对称三对角，次对角元严格为正，多项式的函数演算 $q(X_P)$ 与有限截断一致。若把测度改为 $w dif mu$，则由旧正交组到新正交组的连接矩阵 $R$ 上三角且对角元严格为正，逐元满足 Cholesky 恒等式；特别当 $w = s$ 为多项式时 $R^T R = s(X_P)$，且 $R$ 的带宽由 $s$ 的次数控制。当 $w = s^2$ 时相应的正交因子 $Q$ 满足 $Q R = s(X_P)$ 与 $Q^T Q = I$，在无原子情形下还有 $Q Q^T = I$。两种分解分别给出 Jacobi 矩阵的相似变换 $X_Q = R X_P R^(-1)$ 与 $X_Q = Q^T X_P Q$。

#theorem[Wilson 权与 Wilson 积分][
设 $a, b, c, d > 0$，权函数为
$ w(x; a, b, c, d) = frac(1, 2 pi) abs(frac(Gamma(a + i x) Gamma(b + i x) Gamma(c + i x) Gamma(d + i x), Gamma(2 i x)))^2. $
则 $w$ 在 $bb(R)$ 上非负、连续且为偶函数，在 $x != 0$ 处严格为正，相应的偶测度具有正的指数矩，并且
$ integral_0^infinity w(x; a, b, c, d) dif x = frac(Gamma(a + b) Gamma(a + c) Gamma(a + d) Gamma(b + c) Gamma(b + d) Gamma(c + d), Gamma(a + b + c + d)). $
]

#proof[利用 $1/Gamma(2 i x) = 2 i x / Gamma(1 + 2 i x)$ 消去原点处的表观奇性，再对 Gamma 函数的倒数沿竖直线应用 Stirling 型估计得到可积性与指数矩；积分值由竖直线积分与解析延拓算出。]

在变量 $Y = x^2$ 中，归一化 Wilson 多项式由终止的 $4 F_3(1)$ 级数给出，它们在 $(0, infinity)$ 上关于该权正交，平方范数有 Gamma 函数表示，并满足系数为参数有理函数的三项递推；参数平移 $a -> a + k$ 使权函数乘以 $product_(m < k) (x^2 + (a + m)^2)$。

圆盘多项式是这一框架在二维的情形。设 $-1 < gamma$，$dif mu_gamma(z) = (1 - norm(z)^2)^gamma dif x dif y$ 为开单位圆盘 $bb(D)$ 上的加权面积测度。

#theorem[圆盘多项式的正交性与完备性][
对一切双次数 $m, n, m', n'$ 有
$ integral_bb(D) cal(Z)_(m,n)^gamma(z) overline(cal(Z)_(m',n')^gamma(z)) dif mu_gamma(z) = delta_(m m') delta_(n n') frac(pi, gamma + m + n + 1) m! n! frac(((gamma + 1)_(m+n))^2, (gamma + 1)_m (gamma + 1)_n). $
进一步，正交化后的全体圆盘多项式构成 $L^2(bb(D), mu_gamma)$ 的完备标准正交基，而 $m + n <= d$ 的部分与混合单项式 $overline(z)^a z^b$（$a + b <= d$）张成同一空间。
]

#proof[在极坐标下，角向部分由 $e^(i (n - m) theta)$ 的正交性给出，径向部分化为 Jacobi 多项式的正交性；完备性则由混合单项式的稠密性与次数滤过的恒等推出。]

当 $m <= n$ 时，圆盘多项式有处处无奇点的 Jacobi 多项式表示，Wünsche 的归一化使其在单位圆周上取值为 $1$，并有终止的 $2 F_1$ 表示；$gamma = 0$ 时它退化为经典光学径向 Zernike 多项式。它还满足 Wirtinger 型的 Rodrigues 公式
$ cal(Z)_(m,n)^gamma(z) = (-1)^(m+n) (1 - norm(z)^2)^(-gamma) partial_z^m partial_(overline(z))^n (1 - norm(z)^2)^(gamma + m + n), $
以及抛物型缩放极限 $rho^(-(m+n)) cal(Z)_(m,n)^(rho^2)(z/rho) -> H_(m,n)(z)$，$rho -> infinity$，收敛在紧集上一致。径向多项式本身满足分解 $R_n^(abs(m))(X) = X^(abs(m)) P_n^(abs(m))(X^2)$、边界归一化 $R_n^(abs(m))(1) = 1$、Kintner 三项递推与 Chebyshev 第二类多项式的积分公式。

作为半经典情形的具体例子，区间 $(0,1)$ 上的权 $x^a (1-x)^b (t-x)^c$（$1 < t$，$a, b > -1$）给出标准正交多项式组及其 Jacobi 矩阵；由三个因子各自取舍得到的八个微分算子矩阵都只有两条非零对角线，并满足斜自伴的对偶关系，$c = 0$ 时它们退化为经典 Jacobi 多项式及其导数公式。在 $d$ 维单位球上，径向 Jacobi 型权 $(1 - norm(x)^2)^(mu - 1/2)$ 乘以归一化常数后成为概率测度（$mu > -1/2$）；恰为 $n$ 次的正交多项式空间的维数是 $binom(n + d - 1, n)$，次数不超过 $n$ 的多项式空间分解为各次正交空间的直和，其中每个多项式满足中心奇偶性 $p(-x) = (-1)^n p(x)$。
