== 缺陷算子、乘法算子的谱与磁薛定谔二次型

设 $H$ 为实或复希尔伯特空间，$T$ 为其上的有界线性算子，$T^*$ 为伴随算子。对自然数 $m$，$T$ 的 $m$ 阶 Agler–Stankus 遗传缺陷算子为
$ B_m(T) = sum_(k=0)^m (-1)^(m-k) binom(m, k) (T^*)^k T^k . $
它总是自伴的，并满足递推式 $B_(m+1)(T) = T^* B_m(T) T - B_m(T)$；特别地 $B_0(T) = 1$，$B_1(T) = T^* T - 1$。

#definition[$m$-等距算子][称 $T$ 为 $m$-等距算子，若 $B_m(T) = 0$；称 $T$ 为拟 $m$-等距算子，若 $T^* B_m(T) T = 0$。]

#theorem[$m$-等距算子的结构][若 $T$ 为 $m$-等距算子，则 $T$ 为单射，并且对每个 $n >= m$，$T$ 也是 $n$-等距算子；$m$-等距算子都是拟 $m$-等距算子，而拟 $m$-等距算子同样沿 $m$ 单调。$1$-等距算子恰为等距算子，拟 $1$-等距算子恰为满足 $(T^*)^2 T^2 = T^* T$ 的算子，后者等价于对所有 $x in H$ 有 $norm(T^2 x) = norm(T x)$。若 $m >= 1$，则 $T$ 为 $m$-等距算子当且仅当对每个 $x in H$，数列 $k |-> norm(T^k x)^2$ 与一个实系数多项式处处相等。特别地，$2$-等距算子满足
$ norm(T^k x)^2 = norm(x)^2 + k (norm(T x)^2 - norm(x)^2) , $
因而 $norm(x) <= norm(T x)$。]
#proof[这些结论来自缺陷算子的 Pascal 递推及其在向量上的二次型展开；沿 $k$ 作差分即得多项式刻画，$2$ 阶情形可直接对 $k$ 归纳。]

在 $L^2(bb(N), bb(C))$ 上由 $(D f)_(n+1) = sqrt((n+2)/(n+1)) f_n$ 定义的 Dirichlet 单侧移位是 $2$-等距但非等距；零扩张到它与 $bb(C)$ 的正交直和上即得拟 $2$-等距、但非任何 $m$-等距的算子。

设 $(alpha, mu)$ 为测度空间，$f : alpha -> beta$ 取值于拓扑空间。$f$ 关于 $mu$ 的本质值域由所有这样的 $y in beta$ 组成：$y$ 的每个邻域 $U$ 的原像 $f^(-1)(U)$ 测度非零。它是闭集，在几乎处处相等下不变，并随测度的绝对连续性单调；若 $beta$ 第二可数，则本质值域含于闭集 $s$ 当且仅当 $f(x) in s$ 几乎处处成立。

#theorem[乘法算子的谱][设 $(alpha, mu)$ 为 sigma-有限测度空间，$a in L^infinity(alpha, mu; bb(C))$。则 $a$ 在 $L^infinity(alpha, mu; bb(C))$ 中的谱等于其本质值域；$L^2(alpha, mu; bb(C))$ 上由 $a$ 定义的乘法算子 $M_a$ 的谱也等于这一本质值域。特别地，对任意闭集 $s subset.eq bb(C)$，有 $sigma(M_a) subset.eq s$ 当且仅当 $a(x) in s$ 几乎处处成立。]

设 $R$ 为交换环，$N$ 为自然数，记 $R[X_0, dots, X_(N-1)]$ 为 $N$ 元多项式环。坐标 $q$-位移 $T_(q,i)$ 是把 $X_i$ 送到 $q X_i$、其余变元不动的 $R$-代数自同态，$q$ 可逆时它是自同构。记 Vandermonde 乘积 $Delta_N(X) = product_(k=0)^(N-1) product_(l=k+1)^(N-1) (X_k - X_l)$。把 Macdonald 第一有理 $q$-差分算子乘以 $Delta_N(X)$ 清去分母，得到 $R$-线性算子 $tilde(D)_N^1(q, t)$。在域上，对坐标两两不同的点求值后再除以非零的 $Delta_N(X)$，即还原为该有理差分算子。

#theorem[清分母 Macdonald 算子的本征函数][对任意交换环 $R$ 与任意参数 $q, t in R$：当 $r <= N$ 时，初等对称多项式 $e_r$ 是 $tilde(D)_N^1(q, t)$ 的本征函数；当 $t = 1$ 时，单项式对称多项式 $m_mu$ 是其本征函数；当 $t = q$ 时，Schur 多项式 $s_mu$ 是其本征函数，此时第 $i$ 个权恰为 $T_(q,i)(Delta_N(X))$。在 $t = 1$ 处有 $tilde(D)_N^1(q, 1)(f) = Delta_N(X) sum_(i=0)^(N-1) T_(q,i)(f)$；$q = 0$ 时位移变为抹去第 $i$ 个变元，由此得到初等对称多项式的消去恒等式。]

在赋范域 $K$ 上，当 $norm(q) < 1$ 时可定义无穷 $q$-Pochhammer 符号 $(a;q)_infinity = (1-a) product_(n=1)^infinity (1 - q^n a)$；有限符号 $(a;q)_m$ 收敛于它，并满足移位分解与范数界。Macdonald 权因子为 $Delta_(q,t)(w) = (w;q)_infinity/(t w;q)_infinity$，在 $t = q^(k+1)$ 处化为 $(w;q)_(k+1)$，在 $t = q$ 处化为 $1 - w$。

设 $sigma$ 为有限字母表，$N$ 为其元素个数，$bb(T)^sigma$ 为单位环面。环面求值把 $X_i$ 送到第 $i$ 个坐标的特征标；多元 Fourier 特征标关于 Haar 概率测度正交归一，故多项式的环面求值是单射并满足 Parseval 恒等式。

#definition[Macdonald 环面内积][对 $f, g in bb(C)[X_sigma]$，令
$ chevron.l f, g chevron.r_(q,t) = 1/N! integral_(bb(T)^sigma) f(z) overline(g(z)) Delta_(q,t)(z) dif z , $
其中 $Delta_(q,t)(z) = product_(i != j) Delta_(q,t)(z_i z_j^(-1))$ 为环面权；令权恒为 $1$ 即得常数项配对。]

#theorem[正定性与特殊化][当 $q, t$ 为实数且 $abs(q), abs(t) < 1$ 时，上述内积共轭对称且严格正定，环面权在环面上连续并取实非负值。在 $t = q$、$abs(q) < 1$ 时，环面权化为 Weyl 根乘积 $product_(i != j)(1 - z_i z_j^(-1))$，Schur 多项式关于该内积正交归一，不同次数者正交。首一 Macdonald 多项式由占优序下的单位三角展开与对严格被占优形状的正交性刻画，实参数下唯一；Schur、单项式对称与初等对称多项式分别给出 $t = q$、$t = 1$ 与最小形状 $(1^n)$ 处的特例。]

两个变元的情形可以显式写出：对 $b <= a$，令
$ P_((a,b))(X_0, X_1; q, t) = (X_0 X_1)^b sum_(r=0)^(a-b) c_(a-b,r)(q,t) X_0^(a-b-r) X_1^r , $
其中系数 $c_(d,r)$ 是 $q$-Pochhammer 符号之比。在分母非零时它对称、齐次、占优三角，并满足
$ tilde(D)_2^1(q,t) P_((a,b)) = (q^a t + q^b)(X_0 - X_1) P_((a,b)) . $
在 $t = 1$、$t = q$、$q = 0$ 处分别化为 $m_((a,b))$、$s_((a,b))$ 与 $(1-t) s_((a,b)) + t m_((a,b))$，且有主求值公式 $(t;q)_(a-b) P_((a,b))(1, t; q, t) = t^b (t^2;q)_(a-b)$。

设 $E$ 为有限维实内积空间，$mu$ 为其上的 Haar 测度，$Omega$ 为开集。复 Sobolev 空间 $W^(1,2)(Omega; bb(C))$ 实现为实部与虚部组成的 $L^2$ 对，其 $L^2$ 嵌入单射且压缩。给定向量势 $A : E -> E$，磁梯度为 $(nabla - i A) u$，磁能量为
$ E_A(u) = integral_Omega norm((nabla - i A) u)^2 dif mu , $
相应的半双线性形式为 $integral_Omega chevron.l (nabla - i A) u, (nabla - i A) v chevron.r dif mu$。若 $norm(A) <= M$，则该形式有界，且 Gårding 不等式 $1/2 norm(u)^2 <= E_A(u) + (1/2 + M^2) norm(u)_(L^2)^2$ 成立。

在平面横向规范中，对连续磁场 $B$ 有 $A(x) = (integral_0^1 B(tau x) tau dif tau) (-x_1, x_0)$，总磁通 $Phi_B = (2 pi)^(-1) integral_(bb(R)^2) B dif x$。该规范忠实：横向势为零则 $B$ 恒为零，渐近通量的角平均等于总磁通。角向算子 $i partial_theta + alpha_infinity(theta)$ 的特征函数
$ phi_m(theta) = (2 pi)^(-1/2) exp(-i((m + Phi_B) theta - integral_0^theta alpha_infinity(tau) dif tau)) $
构成 $L^2(0, 2 pi)$ 的完备正交归一基；总磁通到整数格点的距离控制相应的一维 Poincaré–Wirtinger 不等式。

#theorem[抗磁不等式与谐振子基态][对任意这样的 $A$，几乎处处有 $norm(nabla abs(u))^2 <= norm((nabla - i A) u)^2$，积分后得 $integral norm(nabla abs(u))^2 dif mu <= E_A(u)$；若 $A$ 连续有界且径向正交 $chevron.l x, A(x) chevron.r = 0$，而 $abs(u)$ 几乎处处等于严格正的 $C^1$ 函数，则等号迫使 $u$ 分解出常值相位。在平面 $E = bb(R)^2$ 上，带权空间 $W^(1,2)(bb(R)^2; bb(C)) inter L^2(bb(R)^2, norm(x)^2 dif x; bb(C))$ 到 $L^2$ 的嵌入是紧的；谐振子能量
$ E_("HO")(v) = integral_(bb(R)^2) (norm(nabla v)^2 + 1/16 norm(y)^2 abs(v)^2) dif y $
满足 $1/2 norm(v)_(L^2)^2 <= E_("HO")(v)$，等号成立当且仅当 $v$ 为高斯基态 $exp(-norm(y)^2/8)$ 的复数倍；相应的 Kato 型算子自伴，变分基态能量为 $1/2$。]
#proof[逐点不等式由对 $u$ 的实部与虚部作 Cauchy–Schwarz 估计得到，平方和的分解给出等号情形。谐振子的下界来自配方恒等式 $E_("HO")(v) - 1/2 norm(v)_(L^2)^2 = integral (norm(nabla op("Re") v + 1/4 op("Re") v y)^2 + norm(nabla op("Im") v + 1/4 op("Im") v y)^2) dif y$。]
