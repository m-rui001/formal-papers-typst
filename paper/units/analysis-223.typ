== 模空间、平面 Mumford–Shah 泛函与 Musielak–Sobolev 空间

模空间理论以一个不必齐次、也不必凸的广义“长度”为出发点，支配着 Orlicz 型积分空间与自由不连续变分问题。

#definition[函数模与模向量空间][
设 $bb(K)$ 为实数域或复数域，$Y$ 为 $bb(K)$ 上的向量空间。映射 $rho : Y -> [0, infinity]$ 称为函数模，如果 $rho(u) = 0$ 当且仅当 $u = 0$，并且对满足 $norm(alpha) = 1$ 的标量 $alpha$ 有 $rho(alpha u) = rho(u)$。若对 $a, b >= 0$、$a + b = 1$ 恒有
$ rho(a u + b v) <= a rho(u) + b rho(v) , $
则称 $rho$ 为凸模。模向量空间定义为
$ Y_rho = lr(\{ u in Y | lim_(t -> 0) rho(t u) = 0 \}) , $
它是 $Y$ 的向量子空间。称 $u_n$ 模收敛于 $u$，若 $rho(u_n - u) -> 0$；若 $rho(u_n - u_m) -> 0$，则称其为模 Cauchy 序列。若 $Y_rho$ 中每个模 Cauchy 序列都模收敛于其中元素，则称模空间完备。若模收敛蕴含 $rho(u) <= lim inf_n rho(u_n)$，则称 $rho$ 具有 Fatou 性质；若存在 $tau > 0$ 使 $rho(2 u) <= tau rho(u)$，则称其满足 $Delta_2$ 条件。
]

径向单调性与次凸组合不等式 $rho(a u + b v) <= rho(u) + rho(v)$（$a + b <= 1$）对任意函数模成立，凸性给出带系数的加强形式及有限凸组合的 Jensen 不等式。在 $Delta_2$ 条件下，$rho$ 在 $Y_rho$ 上有限，模收敛对加法与标量乘法封闭，且模收敛序列必为模 Cauchy 序列。若凸模满足 $rho(k u) <= tau rho(u)$ 且 $k > 1$，则 $Y_rho$ 含有非零元时 $k <= tau$，故 $Delta_2$ 常数至少为 $2$。

#theorem[拟压缩不动点定理][
设 $C subset.eq Y_rho$ 为对 $T$ 不变的模完备子集。设 $0 <= K < 1$，且对任意 $x, y in C$，
$ rho(T x - T y) <= K max lr(\{ rho(x - y), rho(x - T x), rho(y - T y), rho(x - T y), rho(y - T x) \}) . $
若 $rho$ 具有 Fatou 性质，且 $x$ 的轨道直径有限，则 $T^n x$ 模收敛于唯一的 $omega in C$，$T omega = omega$，且 $rho(T^n x - omega) <= K^n sup_(m, n) rho(T^n x - T^m x)$。
]
#proof[
拟压缩条件使尾部轨道直径 $d_k = sup_(m, n >= k) rho(T^n x - T^m x)$ 满足 $d_(k+1) <= K d_k$，故轨道为模 Cauchy 序列。完备性给出极限 $omega$，Fatou 性质使 $rho(omega - T omega) = 0$；唯一性同理。严格压缩的情形是特例。
]

由模构造范数的方式是 Luxemburg 规范。

#proposition[Luxemburg 规范][
对凸模 $rho$ 令
$ norm(u)_(rho) = inf lr(\{ r > 0 | rho(u / r) <= 1 \}) . $
则该规范在 $Y_rho$ 上非负、仅在零元处为零、绝对齐次并满足三角不等式，故 $k = 1$ 时给出 $Y_rho$ 上的范数；当 $0 < k <= 1$ 时，$norm(u)_(rho)^k$ 给出 $k$ 次齐次的 $F$-范数。若再加上 $Delta_2$ 条件，则该度量下的收敛与模收敛一致，且模空间的完备性保证相应度量空间的完备性。
]
#proof[
齐次性由规范的定义直接得到；三角不等式来自凸模的次可加性以及 $rho(u/r) <= 1$、$rho(v/s) <= 1$ 所给出的 $rho((u+v)/(r+s)) <= 1$。$k < 1$ 时由凹性把范数的三角不等式转化为 $F$-范数的次可加性。
]

典型模说明了各假设的独立性。范数幂模 $rho_p(u) = norm(u)^p$（$p >= 1$）是凸的，模空间是整个空间，模收敛等同于范数收敛，$Delta_2$ 常数为 $2^p$；$p > 1$ 时它不满足一次正齐次性。指数 Orlicz 序列模 $sum_n (e^(abs(u_n)) - 1)$ 具有 Fatou 性质，其模空间恰为绝对可和序列。变指数序列模 $sum_n abs(u_n)^(n+1)$ 同样具有 Fatou 性质并完备，却对任何 $k > 1$ 都不满足 $Delta_k$ 条件。实直线上的跳跃模在 $abs(u) < 1$ 时取 $abs(u)$、否则取 $2 abs(u)$：它完备且满足 $Delta_2$，却不凸且无 Fatou 性质。以二进集 ${0} union lr(\{ 2^(-n) | n in bb(N) \})$ 上的映射 $0 mapsto 1$、$x mapsto x/2$ 为例，该映射满足定理中除 Fatou 性质外的全部假设，却没有不动点。

平面自由不连续问题以能量给出另一类模结构。

#definition[平面 Mumford–Shah 能量][
设 $u : bb(C) -> bb(R)$ 具有弱梯度。对 $O subset.eq bb(C)$ 与闭集 $K$，定义
$ E(u, K; O) = integral_(O without K) norm(D u)^2 dif x + cal(H)^1 (K inter O) , $
其中 $cal(H)^1$ 为一维 Hausdorff 测度。称 $(u, K)$ 可容许，若 $K$ 闭、$u in W^(1,2)_("loc")(bb(C) without K)$，且 $E(u, K; B) < infinity$ 对每个有界开集 $B$ 成立。若它在每个有界开集上相对于在紧集外与之相同的可容许对使能量最小，则称为绝对整体极小元。
]

爆破重标 $u_r(z) = r^(-1/2) u(p + r z)$ 使弱 Dirichlet 能量按 $r^(-1)$ 缩放。若连通集 $S$ 含 $x$ 及距 $x$ 至少 $delta$ 的点，则 $cal(H)^1 (S inter B(x, delta)) >= delta$；Jordan 曲线的内部是开集。

#theorem[Dirichlet 型问题的截断与比较][
设 $B subset.eq bb(C)$ 为开集，$g$ 为外部边值，$(u, K)$ 为相应 Dirichlet 问题在 $B$ 上的可容许对。若 $M >= 0$ 且在 $B$ 外有 $abs(g) <= M$，则把 $u$ 截断到 $[-M, M]$ 不增加弱 Dirichlet 能量与 Mumford–Shah 能量，并保持可容许性与极小性。圆周 $partial B(c, r)$ 的一维 Hausdorff 测度为 $2 pi r$，而对任意 $C^1$ 边值，以圆周为裂缝集的容许对都不是圆盘上的极小元。
]
#proof[
截断函数的弱梯度几乎处处为原梯度乘以区间示性函数，故能量不增。局部间隙打开比较给出严格更小的能量，从而排除圆周作为极小裂缝集。
]

最后考虑带空间依赖的 Orlicz 结构。设 $(X, Sigma, mu)$ 为测度空间，$Phi(x, dot)$ 为可测的 $N$-函数族。Musielak 模为 $rho_Phi(f) = integral Phi(x, norm(f(x))) dif mu$，Luxemburg 范数取使 $integral Phi(x, norm(f(x))/r) dif mu <= 1$ 的最小 $r > 0$。有限范数的几乎处处相等类构成完备赋范空间 $L^Phi(mu; E)$，且在一致伸缩界下范数收敛与模收敛等价。若 $tilde(Phi)$ 为互补函数，则 $integral norm(u(x)) norm(v(x)) dif mu <= 2 norm(u)_(L^Phi) norm(v)_(L^(tilde(Phi)))$；连续线性泛函由关于互补空间的积分配对表示，由此得到反射性与弱序列紧性。

#theorem[分数阶 Musielak–Sobolev 嵌入][
设 $Omega subset.eq bb(R)^(n+1)$ 为有界 Lipschitz 区域，$0 < s < 1$，$G(x, y, dot)$ 为两点 $N$-函数族，$W^(s, G)(Omega)$ 为由对角模与两点 Gagliardo 模
$ integral.double_(Omega times Omega) G lr((x, y, frac(abs(u(x) - u(y)), norm(x - y)^s))) frac(dif x dif y, norm(x - y)^(n+1)) $
定义的分数阶 Musielak–Sobolev 空间。记 $hat(G)_x$ 为 $G(x, x, dot)$，$hat(G)_x^*$ 为其分数阶 Sobolev 共轭。则在标准增长与一致伸缩假设下，存在连续线性嵌入 $W^(s, G)(Omega) arrow.r.hook L^(hat(G)_x^*)(Omega)$；若 $A$ 本质慢于 $hat(G)_x^*$，则 $W^(s, G)(Omega) arrow.r.hook L^A(Omega)$ 为紧嵌入。
]
#proof[
在立方体格剖分上把两点积分分为对角线附近与远场两部分：远场由 $L^1$ 预紧性控制，对角线附近由共轭函数的积分估计控制。慢增长条件把临界嵌入与 $L^1$ 预紧性复合，即得紧性。
]

限制到子区域是连续线性的，模与范数可在格立方体上可数分解；紧支 Lipschitz 函数与光滑函数属于该空间，联合模积分可微，其导数具有 $(S_+)$ 单调性。
