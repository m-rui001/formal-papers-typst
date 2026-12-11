== 模常数的 Sobolev 商空间与尖锐 Sobolev 不等式

设 $E$ 为有限维实内积空间，$Omega subset E$ 为开集，$mu$ 为 $E$ 上的加性 Haar 测度，$1 <= p <= infinity$，并设 $mu(Omega) < infinity$。记 $W^(1,p)(Omega, mu)$ 为 $Omega$ 上的一阶 Sobolev 空间，其元素 $u$ 带有弱梯度 $nabla u in L^p(Omega, mu; E)$。对 $u in W^(1,p)(Omega, mu)$ 记其域平均为 $m(u) = frac(1, mu(Omega)) integral_Omega u dif mu$。

#definition[零均值分解][设 $0 < mu(Omega) < infinity$。常值函数构成 $W^(1,p)(Omega, mu)$ 的闭子空间 $cal(C)$，它与闭子空间 $cal(Z) = lr(\{ u in W^(1,p)(Omega, mu) | m(u) = 0 \})$ 给出拓扑直和分解 $W^(1,p)(Omega, mu) = cal(C) plus.o cal(Z)$。弱梯度在商上下降为连续线性算子 $overline(nabla) : W^(1,p)(Omega, mu) slash cal(C) -> L^p(Omega, mu; E)$，其算子范数不超过 $1$，而商范数满足 $norm([u]) = inf_(c in bb(R)) norm(u - c)$。]

若 $Omega$ 预连通，则 $cal(C)$ 恰为弱梯度的核，从而 $overline(nabla)$ 为单射。取 $p = 2$ 时，$cal(Z)$ 是 $cal(C)$ 在 $H^1(Omega, mu)$ 中的正交补，向 $cal(C)$ 的正交投影就是取域平均，于是商范数有精确表达式 $norm([u]) = norm(u - m(u))$，并有相应的勾股分解。

#theorem[商 Poincaré 不等式][设 $Omega$ 预连通，$mu(Omega) < infinity$，且取值映射 $W^(1,p)(Omega, mu) -> L^p(Omega, mu)$ 为紧算子。则梯度算子的值域在 $L^p(Omega, mu; E)$ 中闭，并且存在 $c > 0$，使得对一切 $u in cal(Z)$ 有 $c norm(u) <= norm(nabla u)$，对一切商类 $q$ 有 $c norm(q) <= norm(overline(nabla) q)$。]

#proof[紧性保证梯度算子的值域闭；再对与 $ker nabla$ 不相交的闭子空间应用 Peetre 强制性引理，即得所需的 $c$。]

在有界 Lipschitz 域、有界开凸集以及开球上，取值映射由 Rellich–Kondrachov 定理是紧的；这种紧性在 Haar 测度之间以及沿仿射等距变换保持。因此零均值 Poincaré–Wirtinger 不等式 $norm(u - m(u))_(L^p) <= C norm(nabla u)_(L^p)$ 在这些区域上成立，且常数可以显式给出：凸域上可取 $frac(mu(B(0,1)) "diam"(Omega)^(n+1), mu(Omega))$，球 $B(c, R)$ 上可取 $2^(n+1) R$。零均值 Dirichlet 型在上述区域上强制，故 Neumann 问题 $-Delta u = T$ 在 $H^1(Omega, mu)$ 中可解当且仅当 $T(1) = 0$，并且在给定均值的条件下解唯一。三个假设都不可去：不连通的有界开集上强制性失效，整条直线上没有 Poincaré 不等式，而不去掉非零常数时球上也不可能有 $c norm(u) <= norm(nabla u)$。

以下设 $1 < p < n$，临界指数为 $p^* = frac(n p, n - p)$，它满足 $frac(1, p^*) + frac(1, n) = frac(1, p)$。

#definition[Talenti 极值函数与尖锐常数][径向函数 $w_(n,p)(r) = lr((1 + r^(p/(p-1)))^(-(n-p)/p))$ 乘以由 Beta 函数给出的归一化常数后记为 $U_(n,p)(y) = kappa_(n,p) w_(n,p)(norm(y))$；其平移伸缩族为 $U_(n,p; c, lambda, y_0)(y) = c lambda^(-(n-p)/p) U_(n,p)(lambda^(-1)(y - y_0))$。尖锐欧氏 $W^(1,p)$ Sobolev 常数为
$S_(n,p) = frac(p - 1, n - p) lr((frac(n - p, n(p - 1)))^(1/p)) lr((abs(S^(n-1)) frac(p - 1, p) op("B")(frac(n(p - 1), p), frac(n, p))))^(-1/n)$。]

当 $1 < p$ 时 $U_(n,p)$ 在全空间上属于 $C^1$，其导数有显式表达。当 $1 < p < n$ 时有归一化 $integral U_(n,p)^(p^*) = 1$ 与能量恒等式 $integral norm(nabla U_(n,p))^p = S_(n,p)^(-p)$，这两个量在泡族上关于伸缩不变；此外还有逐点梯度界 $norm(D U(y)) <= frac(n - p, p - 1) frac(U(y), norm(y - y_0))$。

#theorem[尖锐欧氏 Sobolev 不等式][设 $1 < p < n$。对一切 $u in D_0^(1,p)(bb(R)^n)$，有
$lr((integral_(bb(R)^n) abs(u)^(p^*) dif y)^((n - p)/n)) <= S_(n,p)^p integral_(bb(R)^n) norm(nabla u)^p dif y$。]

#proof[采用质量输运方法。先用 McCann 单调重排（不需有限二阶矩）把问题化为两个绝对连续概率测度之间的最优输运；再对凸势沿正交坐标作 Alexandrov 迹分部积分，并配合单调整合分部积分。Hessian 与恒等成比例的刚性以及光滑紧支逼近把等号情形归到 Talenti 泡，标定恒等式给出常数 $S_(n,p)$。]

常数 $S_(N,p)$ 关于 $p$ 在 $(1, N)$ 上连续，且当 $p -> 2^+$ 时 $S_(N,p)^(-p) -> S_(N,2)^(-2)$。对 $N >= 3$ 有精确求值
$S_(N,2)^(-2) = N(N - 2) pi lr((frac(Gamma(N/2), Gamma(N)))^(2/N))$，
特别地 $S_(3,2)^(-2) = 3 lr((pi/2)^(4/3))$，$S_(4,2)^(-2) = frac(8 pi, sqrt(6))$，并且有线性下界 $pi (N - 2) < S_(N,2)^(-2)$ 与 $2N - 1 < S_(N,2)^(-2)$。

对非负紧支的 $K$-Lipschitz 函数 $u$，其 Schwarz 对称递减重排 $u^*$ 保持紧支与各 $L^p$ 范数，径向截面仍是非增的 $K$-Lipschitz 函数。$W^(1,2)$ 的 Pólya–Szegő 不等式断言 $integral norm(nabla u^*)^2 <= integral norm(nabla u)^2$；结合极坐标积分公式与一维的 Bliss–Talenti 尖锐径向不等式，即得欧氏 $p = 2$ 情形的尖锐常数。

在闭黎曼流形 $(M, g)$ 上，$H^1(M)$ 的弱梯度范数、梯度能量测度以及乘以光滑函数的算子都有良好定义。Dirichlet 能量弱下半连续，有界序列有弱收敛子列，取值映射 $H^1(M) -> L^2(M)$ 是紧算子，而零 Dirichlet 能量意味着函数为常数。与光滑 Lipschitz 函数的复合、正负部以及 Moser 截断幂函数都落在 $H^1(M)$ 中，并满足相应的能量控制，例如 $D(u_+, u_+) + D(u_-, u_-) <= D(u, u)$。

最后设 $n > 2$，$p_n = frac(2n, n - 2)$，考虑单位圆球面 $S^n$。赤道立体投影的逆 $Phi : bb(R)^n -> S^n$ 把体积元拉回为 $lr((2/(1 + norm(y)^2))^n) dif y$，并把球面梯度共形地拉回。相应地，$H^1(S^d)$ 与齐次空间 $D_0^(1,2)(bb(R)^d)$ 之间有线性同构，能量恒等式为 $norm(Phi^* F)^2 = D(F, F) + frac(d(d - 2), 4) norm(F)_(L^2)^2$，而临界 $L^(p_d)$ 积分在拉回下不变。Aubin–Talenti 泡在 $D_0^(1,2)(bb(R)^d)$ 中满足弱方程 $lr(chevron.l f, U_(t,b) chevron.r) = frac(d(d - 2), 4) integral f U_(t,b)^(p_d - 1)$，其临界质量为 $abs(S^d)$。球谐分解则把 $H^1(S^d)$ 与 $L^2$ 的标准谱分解联系起来。

#theorem[球面上的尖锐 Sobolev 不等式][设 $n > 2$，$u$ 为 $S^n$ 上的 $C^1$ 函数。则
$frac(n(n - 2), 4) abs(S^n)^(2/n) lr((integral_(S^n) abs(u)^(p_n) dif V)^(2/p_n)) <= integral_(S^n) lr((norm(nabla u)^2 + frac(n(n - 2), 4) u^2)) dif V$。
对归一化概率测度 $mu$ 而言，等价地有 $lr((integral abs(u)^(p_n) dif mu)^(1/p_n))^2 <= integral u^2 dif mu + frac(4, n(n - 2)) integral norm(nabla u)^2 dif mu$；常值函数取等。]

#proof[把 $u$ 沿立体投影拉回并乘以标准泡，用截断函数逼近，再由 $bb(R)^n$ 上的尖锐不等式与共形能量恒等式取极限。]

同一条不等式对 $H^1(S^n)$ 中的函数也成立，此时 $H^1(S^n) subset L^(p_n)$，而临界范数在 $H^1(S^n)$ 上连续。
