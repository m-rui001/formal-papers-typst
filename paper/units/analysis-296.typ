== 正交多项式：形式矩泛函、三项递推与经典族

设 $R$ 为交换环。$R[X]$ 上的 $R$-线性泛函 $cal(L)$ 由其矩 $mu_n = cal(L)(X^n)$ 唯一确定，称为形式矩泛函。

#definition[准定性与形式正交族][记 $cal(H)_n = lr((cal(L)(X^(i+j)))_(0 <= i, j < n))$ 为 $cal(L)$ 的 $n$ 阶 Hankel 矩阵。若对每个 $n$ 都有 $op("det") cal(H)_n != 0$，则称 $cal(L)$ 准定。称多项式序列 $(P_n)_(n >= 0)$ 为 $cal(L)$ 的形式正交族，若每个 $P_n$ 非零且次数恰为 $n$，对一切 $i != j$ 有 $cal(L)(P_i P_j) = 0$，并且 $cal(L)(P_i^2) != 0$。]

#lemma[Gram–Hankel 分解][设 $(P_i)_(i < n)$ 是长度为 $n$ 的形式正交前缀，$c_i$ 为 $P_i$ 的首项系数，则
$ (product_(i < n) c_i)^2 op("det") cal(H)_n = product_(i < n) cal(L)(P_i^2). $
特别地，在整环上，任何形式正交族都迫使 $cal(L)$ 准定。]

#proof[以 $P_i$ 的系数为元素的下三角矩阵把单项式基换成 $(P_i)$，于是 $cal(H)_n$ 合同于以 $cal(L)(P_i^2)$ 为对角元的对角矩阵，取行列式即得等式。]

首一三项递推 $P_0 = 1$、$P_1 = X - alpha_0$、$P_(n+2) = (X - alpha_(n+1)) P_(n+1) - beta_(n+1) P_n$ 在任意非平凡交换环上给出 $R[X]$ 的一组基；相应的 Favard 泛函满足 $cal(L)(P_m P_n) = 0$（$m != n$）与 $cal(L)(P_n^2) = product_(k < n) beta_(k+1)$。

#theorem[Favard 定理][设 $alpha, beta : bb(N) -> bb(R)$，且对一切 $k$ 有 $beta_(k+1) > 0$。则存在 $bb(R)$ 上的概率测度，其各阶矩有限，使上述首一多项式序列在 $L^2$ 中两两正交；此外 $P_n$ 恰有 $n$ 个互异实零点，相邻次数的零点严格交错。]

#proof[递推给出平方范数 $h_n = product_(k < n) beta_(k+1) > 0$，Favard 泛函在非零平方上严格为正，故矩序列的 Hankel 矩阵正定，由矩问题的解得到表示测度。零点结论由 $cal(L)(P_n q) = 0$（$op("deg") q < n$）与符号变化计数推出；取 $beta_1 < 0$ 时 $P_2 = X^2 + 1$ 无实零点，说明正性不可去。]

对偶结构同样可以纯代数地建立。首一逐次升次序列有唯一的对偶泛函序列 $(u_n)$，使 $u_n(P_m) = delta_(n m)$；若 $cal(L)(P_n) = 0$ 对一切 $n >= m$ 成立，则 $cal(L) = sum_(nu < m) cal(L)(P_nu) u_nu$。给定 $d$ 个泛函 $U_0, dots, U_(d-1)$，称 $(P_n)$ 为 $d$-正交的，若 $U_r(P_m P_n) = 0$ 对 $d n + r < m$ 成立而 $U_r(P_(d n + r) P_n) != 0$；这等价于把 $P_m P_n$ 换成 $X^m P_n$。系数提取泛函是单项式基的对偶序列，而 $P_(n+1) = X P_n - P_(n-d)$ 给出非平凡的 $d$-正交例子。

经典族是这些结构的具体化。物理学家 Hermite 多项式满足 $H_(n+2) = 2 X H_(n+1) - 2(n+1) H_n$、降阶公式 $H'_(n+1) = 2(n+1) H_n$、微分方程 $H''_n - 2 X H'_n + 2n H_n = 0$ 与奇偶性 $H_n(-X) = (-1)^n H_n(X)$，并有展开 $H_n(x) = sum_m (-1)^m frac(n!, m! (n - 2m)!) (2x)^(n-2m)$；其零点关于原点对称并随次数严格交错。Gegenbauer 多项式由 $(n+2) C_(n+2)^lambda = 2(n+1+lambda) X C_(n+1)^lambda - (n+2 lambda) C_n^lambda$ 定义，满足 $(1 - X^2) P'' - (2 lambda + 1) X P' + n(n + 2 lambda) P = 0$ 与导数移位 $(C_(n+1)^lambda)' = 2 lambda C_n^(lambda+1)$，在权 $(1 - t^2)^(lambda - 1/2)$ 下正交。广义 Laguerre 多项式 $L_n^(alpha) = sum_(k=0)^n (-1)^k binom(alpha + n, n - k) frac(X^k, k!)$ 满足 $X P'' + (alpha + 1 - X) P' + n P = 0$，当 $-1 < alpha$ 时有 $n$ 个互异正零点；它还具有 Bateman 生成函数与 Bessel 型的 Hankel–Laplace 积分表示。引入 Dunkl 算子 $T_mu p = p' + mu frac(p(X) - p(-X), X)$，它在偶多项式上退化为求导并交换奇偶部分；广义 Hermite 多项式满足 $T_mu H_(n+1)^mu = 2(n+1) H_n^mu$ 与 $(T_mu^2 - 2 X T_mu) H_n^mu = -2 gamma_n H_n^mu$，并在权 $abs(x)^(2 mu) e^(-x^2)$ 下正交。

#corollary[一致衰减界][设 $0 < lambda$，则存在只依赖于 $lambda$ 的常数 $C_lambda > 0$，使对一切 $n$ 与 $theta in [0, pi]$ 有
$ (sin theta)^lambda abs(frac(C_n^lambda (cos theta), C_n^lambda (1))) <= C_lambda (n + lambda)^(-lambda). $
]

这由生成函数 $sum_k C_k^lambda(x) t^k = (1 - 2 x t + t^2)^(-lambda)$ 与 Laplace 积分表示推出；参数 $1/2 < lambda$ 时还可得到加法定理与乘积公式，而 $lambda = 1$ 化为第二类 Chebyshev 多项式的情形。

离散方面，Hahn 多项式在格点 ${0, dots, N}$ 上关于权 $frac((xi + 1)_x, x!) frac((eta + 1)_(N-x), (N-x)!)$ 正交，并满足差分形式的 Rodrigues 公式与 Christoffel 变换；Krawtchouk、对偶 Hahn 与 Racah 多项式则满足相应的二阶差分方程与对偶三项递推。以 $N$ 次正交多项式的零点为节点的高斯求积对次数低于 $2N$ 的多项式精确，Christoffel 数严格为正。实多项式的非负 Chebyshev 锥对加法、非负数乘与乘法封闭，离散正交多项式在其中的正性由 Cohn–Kumar 锥定理与 Christoffel 核的下降归纳给出。

#proposition[Gasper 正性定理][设 $-1/2 <= beta$、$beta <= alpha$ 且 $alpha + beta + 2 <= delta$，则 Jacobi 多项式展开的 $(C, delta)$ 阶 Cesàro 核在 $[-1, 1] times [-1, 1]$ 上处处非负；临界端点 $beta = -1/2$ 的情形化归为一个端点多项式的非负性。]

#proof[端点处的 Christoffel–Darboux 闭式给出核在 $t = 1$ 处按 $(1+s)/2$ 的幂展开，临界阶由 Beta 积分提升为一般参数，再由 Koornwinder 的正乘积表示与关于阶数的单调性推广到整个参数锥。]
