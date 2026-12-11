== 临界 Sobolev 不等式的尖锐稳定性

设 $1 < p < n$，$p^* = n p / (n - p)$ 为 Sobolev 共轭指数，$S_(n,p)$ 为 $bb(R)^n$ 上临界 Sobolev 不等式 $norm(u)_(L^(p^*)) <= S_(n,p) norm(nabla u)_(L^p)$ 的最佳常数，$D^{1,p}_0(bb(R)^n)$ 为光滑紧支函数按梯度 $L^p$ 范数完备化所得的齐次 Sobolev 空间。本节刻画该不等式在 Talenti 极值函数处的二阶稳定性：线性化算子在余切方向上具有严格谱隙，而这一谱隙由一维 Jacobi 权上的 Poincaré 不等式精确控制。

#definition[Jacobi 权与 Talenti 剖面][
对 $a > 0$、$b > 0$，称 $w_(a,b)(t) = t^(a-1)(1-t)^(b-1)$（$0 < t < 1$）为一维 Jacobi 权。Talenti 剖面指
$ V(y) = kappa_(n,p) lr((1 + norm(y)^(p/(p-1))))^(-(n-p)/p), $
其中 $kappa_(n,p) > 0$ 的选取使 $integral_(bb(R)^n) V^(p^*) = 1$，于是 $integral_(bb(R)^n) norm(nabla V)^p = S_(n,p)^(-p)$。其振幅模式 $V$、伸缩模式 $((n-p)/p) V + norm(y) V'(norm(y))$ 以及 $n$ 个平移模式 $-V'(norm(y)) y_i / norm(y)$ 张成 $(n+2)$ 维切空间。
]

#lemma[Jacobi 权上的 Poincaré 不等式与第二特征值谱隙][
设 $1 < a$、$1 < b$，则存在显式正数 $c_(a,b)$，使对 $(0,1)$ 上的 $C^1$ 函数 $G$，只要 $integral_0^1 w_(a,b) G^2 < infinity$、$integral_0^1 w_(a+1,b+1) G'^2 < infinity$ 且 $integral_0^1 w_(a,b) G = 0$，就有
$ c_(a,b) integral_0^1 w_(a,b) G^2 <= integral_0^1 w_(a+1,b+1) G'^2. $
若 $0 < a$、$0 < b$ 且 $G$ 还与 $a - (a+b) t$ 在 $L^2(w_(a,b))$ 中正交，则
$ (a + b + c_(a+1,b+1)) integral_0^1 w_(a,b) G^2 <= integral_0^1 w_(a+1,b+1) G'^2. $
]
#proof[在 $(0,1/2]$ 与 $[1/2,1)$ 上分别作加权 Hardy 估计，边界项由 $G$ 的加权可积性消去，两段相加即得第一式并给出只依赖 $a,b$ 的显式常数。第二式中常数与一次函数张成一阶特征空间，将其正交补代入第一式即得所需的严格间隙。]

径向化还需要球面工具。对 $d$ 次齐次多项式 $P$，球面切梯度为 $nabla_S P(u) = nabla P(u) - d P(u) u$（$u in S^(n-1)$），它恒切于球面；若 $P$、$Q$ 为 $d$ 次调和齐次多项式，则
$ integral_(S^(n-1)) chevron.l nabla_S P, nabla_S Q chevron.r = d(d+n-2) integral_(S^(n-1)) P Q, $
而不同次数的球谐函数的切梯度彼此 $L^2$ 正交。这些恒等式由球面 Green 公式与径向求导得到。

#proposition[$p$ 次幂的尖锐 Taylor 估计][
设 $E$ 为实内积空间，$1 < p$，$J_p(a) = norm(a)^(p-2) a$。当 $1 < p <= 2$ 时，对任意 $a,b in E$ 有
$ norm(a+b)^p <= norm(a)^p + p chevron.l J_p(a), b chevron.r + (3^p + p 2^(p-1)) norm(b)^p. $
当 $2 <= p$ 时有更精细的上界
$ norm(a+b)^p <= norm(a)^p + p chevron.l J_p(a), b chevron.r + p(p-1) 2^(p-3) (norm(a)^(p-2) norm(b)^2 + norm(b)^p), $
并且存在只依赖 $p$ 的 $c_p > 0$，使
$ norm(a)^p + p chevron.l J_p(a), b chevron.r + c_p (norm(a)^(p-2) norm(b)^2 + norm(b)^p) <= norm(a+b)^p. $
]
#proof[在 $a != 0$ 处作二阶展开，二次变分为 $Q_p(a,b) = (p/2) norm(a)^(p-2) (norm(b)^2 + (p-2) chevron.l a, b chevron.r^2 / norm(a)^2)$，它与 $norm(a)^(p-2) norm(b)^2$ 双向可比，正交方向与平行方向分别达到两个极端常数；余项用准三角幂不等式控制。]

#theorem[Talenti 剖面处线性化算子的严格谱隙][
设 $1 < p < n$，$e_r = y / norm(y)$，并记
$ Q(v) = integral_(bb(R)^n) abs(V'(norm(y)))^(p-2) (norm(nabla v)^2 + (p-2) chevron.l nabla v, e_r chevron.r^2) dif y, quad M(v) = S_(n,p)^(-p) integral_(bb(R)^n) V^(p^*-2) v^2 dif y. $
则存在显式常数 $Lambda_(n,p) > p^* - 1$，使对任意 $v in C_c^1(bb(R)^n)$，若 $Q(v) < infinity$ 且 $v$ 在 $L^2(V^(p^*-2))$ 中与上述 $(n+2)$ 个切模式正交，则
$ Lambda_(n,p) M(v) <= Q(v). $
当 $2 <= p < n$ 时不必另加 $Q(v)$ 有限的假设。等价地，$p$ 次幂的二阶变分满足
$ (p/2) Lambda_(n,p) M(v) <= integral_(bb(R)^n) Q_p(nabla V(y), nabla v(y)) dif y. $
]
#proof[将 $v$ 按球谐函数分解，$Q$ 与 $M$ 逐扇区对角化。$ell = 0$ 扇区经变量替换 $t = norm(y)^(p/(p-1)) / (1 + norm(y)^(p/(p-1)))$ 化为权为 $w_(a,b)$ 的 Jacobi 问题，其中 $a = n(p-1)/p + 1$、$b = n/p + 1$，正交条件恰好排除常数与一阶特征函数，故由第二特征值谱隙得到严格间隙；$ell = 1$ 扇区用以 $-V'$ 为基态的 Picone 分解处理；$ell >= 2$ 扇区由角向特征值与权比较直接得到。三个扇区取最小值即得结论。]

$V$ 可由光滑紧支函数在 $L^(p^*)$ 与梯度 $L^p$ 中同时逼近，因而确定 $D^{1,p}_0(bb(R)^n)$ 中的元素，并满足弱 Euler–Lagrange 恒等式：对任意 $v in D^{1,p}_0(bb(R)^n)$，
$ integral_(bb(R)^n) chevron.l J_p(nabla V), nabla v chevron.r dif y = S_(n,p)^(-p) integral_(bb(R)^n) V^(p^*-1) v dif y. $
在 $2n/(n+2) < p < n$ 的范围内，它与谱隙结合给出非线性余项估计：梯度 Taylor 余项逐点非负，其积分等于 $norm(V+v)^p - S_(n,p)^(-p) - p S_(n,p)^(-p) integral V^(p^*-1) v$，且有形如 $c norm(v)^(max(2,p))$ 的全局下界；临界 $L^(p^*)$ 范数下的 Taylor 上界可带任意小的系数 $epsilon$。于是，由 $V$ 经平移、伸缩与数乘得到的 $(n+2)$ 参数泡族在 $V$ 附近有局部正交投影，相应变分泛函在其中唯一地取到严格全局极小。

#corollary[线性化 Yamabe 算子的核][
设 $n >= 3$，$U$ 为 $p = 2$ 时的 Talenti 剖面。则 $phi in D^{1,2}_0(bb(R)^n)$ 满足
$ integral chevron.l nabla phi, nabla v chevron.r = (2^* - 1) S_(n,2)^(-2) integral U^(2^*-2) phi v quad (v in D^{1,2}_0(bb(R)^n)) $
当且仅当 $phi$ 属于由伸缩模式与 $n$ 个平移模式张成的 $(n+1)$ 维空间；这些模式非零，且在加权 $L^2(U^(2^*-2))$ 中两两正交。
]
#proof[对 $V$ 的参数求导即得各切模式满足线性化方程，正交性由奇偶性得到。反向包含由 $p = 2$ 时的谱隙给出：若 $phi$ 与切空间正交，则 $Q(phi) = (2^*-1) M(phi)$ 与 $Lambda_(n,2) M(phi) <= Q(phi)$ 迫使 $M(phi) = 0$。]
