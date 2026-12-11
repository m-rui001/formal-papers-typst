== Banach 代数的指数、对数与乘积公式

设 $A$ 为完备赋范代数，数域取 $bb(R)$ 或 $bb(C)$。指数由幂级数 $exp a = sum_(n=0)^infinity a^n / n!$ 给出，它在整个 $A$ 上绝对收敛；射线 $s mapsto exp (s a)$ 在每点 $t$ 处的导数为 $exp (t a) a = a exp (t a)$，在 $s = 0$ 处的初速度为 $a$。对数则只在单位元附近有定义。

#definition[对数与 Mittag–Leffler 级数][
当 $norm(1 - f) < 1$ 时，令
$ log f = - sum_(j=0)^infinity (1 - f)^(j+1) / (j+1) $。
对 $alpha > 0$ 与 $beta in bb(R)$，Mittag–Leffler 级数定义为
$ E_(alpha, beta) (x) = sum_(n=0)^infinity x^n / Gamma(alpha n + beta) $。
]

#proposition[开单位球上的反演][
在完备赋范代数中，若 $norm(1 - f) < 1$，则 $log f$ 的级数绝对收敛，且 $exp (log f) = f$。
]
#proof[由 $norm((1 - f)^n) <= norm(1 - f)^n$ 得到绝对收敛；把 $log f$ 代入指数级数，按形式的幂级数复合逐项比较即得。]

Mittag–Leffler 级数在 $alpha > 0$ 时同样绝对收敛，且 $E_(1,1)$ 化为指数。它与连续代数同态相容，在共轭 $x mapsto u x u^(-1)$ 下等变，对可对角化的矩阵可逐特征值计算。

#theorem[指数像的谱判据][
设 $A$ 为复 Banach 代数。若 $0$ 不属于 $a$ 的谱的填充包（谱与其补集的有界分支之并），则存在 $b in A$ 使 $a = exp b$；特别地，谱有限的可逆元与可逆复方阵都是指数。
设 $R$ 为实 Banach 代数，记 $sigma_(bb(R))(x)$ 为使
$ x^2 - 2 "Re"(z) dot.c x + norm(z)^2 dot.c 1 $
不可逆的复数 $z$ 所成的实对称谱。若 $sigma_(bb(R))(x)$ 不含非正实数，则 $x$ 是指数；若 $0$ 不属于 $sigma_(bb(R))(x)$ 的填充包，则 $x^2$ 是指数。
]
#proof[在由 $a$ 生成的闭交换子代数中比较谱的连通分支，或沿谱的补集中的路径延拓单位元所在的分支；实情形先对 $x^2$ 应用同一论证，再由平方根的谱映射还原。]

在交换的情形，指数像的结构更完整：复交换完备赋范代数中指数的像是开集；实交换 Banach 代数中，可逆元群的单位元连通分支恰为指数像。实数域上的分离现象是本质的：$bb(R)$ 中 $-1$ 没有指数，而 $1 = (-1)^2$ 有。

#theorem[乘积公式][
设 $A$ 为完备实赋范代数，$a_1, dots, a_m in A$，$t in bb(R)$。则
$ lr(( exp(t a_1 / r) exp(t a_2 / r) dots.c exp(t a_m / r) )^r) -> exp (t sum_(j=1)^m a_j) quad (r -> infinity) $。
对称的分裂
$ lr(( exp(t a / (2 r)) exp(t b / r) exp(t a / (2 r)) )^r) -> exp (t (a + b)) $
是它的变体。
]
#proof[令 $f(s)$ 为上述有序乘积，则 $f(0) = 1$ 且 $f$ 在 $0$ 处的导数为 $sum_j a_j$；应用切于恒等的幂极限 $(f(t / r))^r -> exp (t f'(0))$ 即得。]

#lemma[Hadamard 引理][
记 $"ad"_a (b) = a b - b a$。则对任意 $b$ 与 $t in bb(R)$，
$ exp (t "ad"_a) b = exp (t a) b exp (- t a) $。
若 $a b - b a = mu b$，则 $exp (t "ad"_a) b = exp (t mu) b$，从而
$ exp a exp (c b) = exp (exp mu dot.c c dot.c b) exp a $。
]
#proof[两端作为 $t$ 的函数满足同一微分方程且在 $t = 0$ 处取值相同；特征值情形则由 $n$ 重交换子等于 $mu^n b$ 求和得到。]

#theorem[交换路径与中心交换子][
若连续路径 $p : bb(R) -> A$ 逐点交换，则它的 Dyson 级数坍缩为
$ exp (integral_0^t p(s) dif s) $。
若 $x y - y x$ 与 $x$、$y$ 都交换，则
$ exp x exp y = exp y exp x exp (x y - y x) $；
特别地，当 $x y - y x = c dot.c 1$ 时，
$ exp (x + y) = exp x exp y exp (- (x y - y x) / 2) $。
]
#proof[逐点交换时 Dyson 级数的第 $n$ 项就是 $(n!)^(-1) (integral_0^t p(s) dif s)^n$；中心交换子情形下 Zassenhaus 修正项的生成元化为常数 $-(x y - y x) / 2$，Suzuki 的时间有序积分形式给出同一分解。]

除逐点公式外，代数内部的乘法结构也限制指数像与可逆性。设 $M$ 为乘法幺半群，不要求交换、消去或可逆，记 $ell^1(M, bb(K))$ 为其上的卷积代数，坐标乘法为 $(a * b)(m) = sum_(u v = m) a(u) b(v)$。点质量满足 $delta_u delta_v = delta_(u v)$，范数次乘，而有限支撑元在其中稠密，因此代数幺半群代数以稠密像嵌入其中。

#theorem[Wiener 型可逆性定理][
设 $W = ell^1(bb(N), bb(C))$，$S = delta_1$ 为前移。则 $W$ 的特征标空间与闭单位圆盘同胚：特征标由 $S$ 的像决定，并以 $a mapsto sum_(k=0)^infinity a(k) z^k$ 的形式作用；$a$ 在 $W$ 中可逆当且仅当其生成函数在闭单位圆盘上处处非零。
更一般地，设 $w$ 为 $bb(Z)^d$ 上满足 GRS 条件的权，$B$ 为复 Banach 代数。对 $ell_w^1(bb(Z)^d; B)$ 中的元 $a$，可逆当且仅当每个环面点 $xi in bb(R)^d$ 处的 Fourier 取值 $sum_k exp (i chevron.l k, xi chevron.r) a(k)$ 在 $B$ 中可逆。
]
#proof[在 $W$ 中，$S$ 的任意特征值落在闭单位圆盘内，而圆盘内的求值是收缩同态，于是特征标空间由 $S$ 的像参数化；加权情形先在标量代数上用 GRS 条件把特征标分类为环面取值，再对每个取值处的可逆性作谱计算。]

指数与可逆性之外，交换 Banach 代数的边界理论由函数代数体现。设 $X$ 为紧 Hausdorff 空间，$A subset.eq C(X, bb(C))$ 为分离点的含单位元闭子代数；若其范数等于上确界范数，则称 $A$ 为均匀代数。点 $x in X$ 称为强边界点，如果对它的每个邻域 $U$ 与每个 $epsilon > 0$，存在 $f in A$ 使 $f(x) = 1$、$norm(f) = 1$ 且在 $U$ 之外有 $norm(f) <= epsilon$；而 Choquet 边界由求值泛函为对偶单位球端点的点组成。对均匀代数，这两种边界重合，Shilov 边界（所有闭边界的交）等于 Choquet 边界的闭包，无限维均匀代数的 Shilov 边界必为无限集；逐点峰值函数的存在性由乘法型的 Bishop 引理保证。

最后，完备性对幂零结构有刚性作用。特征为零的完备赋范代数若每个元素均幂零，则由 Baire 纲论证先得到一致的幂零指数，再经 Nagata–Higman 定理推出整体幂零，即存在 $N$ 使任意 $N$ 重乘积为零；严格上三角矩阵的直和说明完备性不可省去。另一方面，完备赋范环若可逆元群依范数稠密，则它直接有限；区间上连续复函数代数 $C([a, b], bb(C))$ 属于这种情形，其拓扑稳定秩为一，而 $ell^2(bb(N))$ 上有界算子代数则因单侧移位而不满足直接有限性。
