== Crouzeix–Palencia 定理与秩一 Cowen–Douglas 曲率

设 $Omega subset bb(C)$ 为非空有界开凸域，其边界由逆时针的单位速率 $C^2$ 映射 $sigma : bb(R) -> bb(C)$ 以周期 $L$ 参数化。圆盘是这类域的例子；更一般地，任意非空紧凸集 $K$ 与其开邻域 $U$ 之间都夹着一个这样的光滑凸域，其边界可由光滑极坐标规范显式构造，即取一个光滑 $2p+4$ 次齐次凸函数的负幂作为极半径。记 $cal(A)(Omega)$ 为在 $Omega$ 内全纯、在 $overline(Omega)$ 上连续的函数代数，$W(A)$ 为算子 $A$ 的数值域。

#definition[切半平面与双层位势核][
对边界点 $sigma$ 及其单位法向 $nu$，内切半平面为
$ Pi_sigma = lr(\{ z in bb(C) | "Re"(nu overline(sigma - z)) > 0 \}) $，
实双层位势核为
$ mu(sigma, z) = frac(1, pi) frac("Re"(nu overline(sigma - z)), abs(sigma - z)^2) $。
]

点 $z$ 属于 $Omega$，当且仅当它落在所有切半平面 $Pi_(sigma(s))$ 之中。

#lemma[双层位势的质量恒等式][
对每个 $z in Omega$ 有 $integral_0^L mu(sigma(s), z) dif s = 2$；对每个边界点 $sigma_0 in partial Omega$ 有 $integral_0^L mu(sigma(s), sigma_0) dif s = 1$，并且核在边界上关于两个变量一致有界。
]

对算子 $A$ 相应地定义算子值核
$ mu(sigma, A) = frac(1, 2 pi) (nu (sigma - A)^(-1) + overline(nu) ((sigma - A)^(-1))^*) $。
若 $overline(W(A)) subset Pi_sigma$，则它是正自伴算子，从而在 $overline(W(A)) subset Omega$ 时有 $integral_0^L mu(sigma(s), A) dif s = 2 I$。边界 Cauchy 变换
$ C(phi, z) = frac(1, 2 pi i) integral_0^L phi(sigma(s)) frac(sigma'(s), sigma(s) - z) dif s $
给出 $cal(A)(Omega)$ 中函数 $f$ 的共轭延拓 $g$：它连续到 $overline(Omega)$，满足 $g(partial Omega) subset op("conv")(overline(f(partial Omega)))$ 与 $norm(g)_infinity <= norm(f)_infinity$。于是对称化估计成立：$norm(f(A) + g(A)^*) <= 2 norm(f)_infinity$。

#theorem[Crouzeix–Palencia 定理][
设 $A$ 为复 Hilbert 空间上的有界算子，$Omega$ 为光滑有界凸域且 $overline(W(A)) subset Omega$。则对每个 $f in cal(A)(Omega)$，
$ norm(f(A)) <= (1 + sqrt(2)) op("sup")_(z in overline(Omega)) abs(f(z)) $。
]

#proof[把 $f(A)$ 写成算子双层位势的边界积分，由其正性与质量恒等式把积分化为正算子值测度；再结合共轭延拓的范数压缩与上述对称化估计，经 Cauchy–Schwarz 不等式得到常数 $1 + sqrt(2)$。]

#corollary[][
对任意有界算子 $A$、任意包含 $overline(W(A))$ 的开邻域 $U$ 以及 $U$ 上的全纯函数 $f$，都有
$ norm(f(A)) <= (1 + sqrt(2)) op("sup")_(z in U) abs(f(z)) $；
特别地，对每个多项式 $p$ 有 $norm(p(A)) <= (1 + sqrt(2)) op("sup")_(z in W(A)) abs(p(z))$。最优常数 $Q$ 满足 $2 <= Q <= 1 + sqrt(2)$。
]

对于矩阵，可以把常数精确化。称紧集 $K$ 是 $n$ 阶矩阵 $A$ 的 $C$-谱集，若 $sigma(A) subset K$ 且对每个在 $K$ 的某邻域上全纯的 $f$ 有 $norm(f(A)) <= C norm(f)_K$；当 $K$ 等于其填充包时，只需对多项式验证。所有这样的 $C$ 的下确界记作 $cal(M)_K(A)$。

#proposition[最优谱常数][
若这样的 $C$ 存在，则 $cal(M)_K(A) >= 1$ 且下确界可以取到；对可逆矩阵 $S$ 有
$ cal(M)_K (S^(-1) A S) <= norm(S) norm(S^(-1)) cal(M)_K (A) $。
任何包含 $sigma(A)$ 的有界开集 $D$ 的闭包都是某个 $C$ 的 $C$-谱集；若 $D$ 有界凸，则 $cal(M)_(overline(D))(A)$ 等于 $norm(f(A))$ 在 $cal(A)(D)$ 中满足 $norm(f)_infinity <= 1$ 的函数上的上确界。
]

若 $cal(M)_(overline(D))(A) > 1$，则存在 $f in cal(A)(D)$ 与正交单位向量 $x, y$，使它们见证该最优常数；二阶幂零矩阵 $2 E_(0,1)$ 在闭单位圆盘上的最优谱常数恰为 $2$。

Crouzeix 猜想断言常数 $2$ 可以取代上面的 $1 + sqrt(2)$。它对正规算子、自伴算子与正规矩阵成立；但 $A = 2 E_(0,1)$ 与 $p(z) = z$ 给出 $norm(p(A)) = 2$ 而 $op("sup")_(z in W(A)) abs(p(z)) = 1$，故任何 $C < 2$ 都不成立。把数值域换成谱则不存在有限常数（取 $E_(0,1)$）；限制到实标量同样失败，二阶实反对称矩阵的数值域为 $\{0\}$ 而范数为 $1$。

最后考虑 Cowen–Douglas 类。设 $Omega subset bb(C)$ 开，$n >= 1$；算子 $T$ 属于 $B_n(Omega)$ 当且仅当 $T - z$ 的核在 $Omega$ 上维数恒为 $n$、这些核的张成在空间中稠密、且 $T - z$ 在 $Omega$ 上满射。非空开集上 $B_0(Omega)$ 为空。若 $gamma$ 是 $T$ 在开集上的全纯特征截面，即 $gamma(omega) != 0$ 张成 $op("ker")(T - omega)$，则秩一曲率定义为
$ cal(K)_T(omega) = -"Re"(partial_omega partial_(overline(omega)) op("log") norm(gamma(omega))^2) $，
它与截面的选取无关，并可写成
$ cal(K)_T(omega) = - frac(norm(gamma(omega))^2 norm(gamma'(omega))^2 - abs(lr(chevron.l gamma(omega), gamma'(omega) chevron.r))^2, norm(gamma(omega))^4) <= 0 $。

#theorem[秩一 Cowen–Douglas 分类][
设 $Omega subset bb(C)$ 为连通开集，$T_1, T_2 in B_1(Omega)$ 是完备复 Hilbert 空间上的算子。则 $T_1$ 与 $T_2$ 酉等价，当且仅当 $cal(K)_(T_1) = cal(K)_(T_2)$。
]

#proof[等范数的全纯映射的 Gram 形式由极化恒等式确定；曲率相等给出局部全纯截面的调和规范对齐，据此在局部特征截面上构造等距，再用连通域上局部特征截面的稠密性延拓到全空间。]

后移位在开单位圆盘上属于 $B_1$，其曲率为 $cal(K)(omega) = - (1 - abs(omega)^2)^(-2)$；对满足 $norm(c) >= 1$ 的标量 $c$，$c$ 倍后移位的曲率为 $- norm(c)^2 / (norm(c)^2 - abs(omega)^2)^2$。于是模为 $1$ 的倍数与后移位酉等价，模大于 $1$ 的倍数则与之不等价；前移位不属于 $B_1$。
