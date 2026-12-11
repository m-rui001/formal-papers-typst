== 喷射代数、Milnor 代数与球面旗簇

设 $k$ 为交换环，$A$、$R$ 为交换 $k$-代数。

#definition[Hasse–Schmidt 导子][给定 $k$-代数同态 $phi : A -> R$，一个 $m$ 阶 Hasse–Schmidt 导子是一族 $k$-线性映射 $D^((i)) : A -> R$（$0 <= i <= m$），满足 $D^((0)) = phi$、$D^((i))(1) = 0$（$i >= 1$），以及
$ D^((n))(a b) = sum_(i=0)^n binom(n, i) D^((i))(a) D^((n-i))(b) quad (0 <= n <= m). $
在以 $a^((i))$（$a in A$，$0 <= i <= m$）为生成元的多项式代数中模去上述关系生成的理想，得到泛 $m$ 阶 Hasse–Schmidt 代数 $"HS"^m_(A/k)$。]

截断代数 $R[t]/(t^(m+1))$ 的元素唯一地写成 $sum_(i=0)^m r_i t^i$，它是单位当且仅当 $r_0$ 在 $R$ 中为单位；单步截断 $tau_m : R[t]/(t^(m+1)) -> R[t]/(t^m)$ 的核由 $t^m$ 的倍数组成，故作为 $R$-模同构于 $R$。

#theorem[泛性质][对任意交换 $k$-代数 $R$，有自然双射
$ op("Hom")_k("HS"^m_(A/k), R) tilde.eq "HS"^m_k(A, R) tilde.eq op("Hom")_k(A, R[t]/(t^(m+1))). $
令阶数趋于无穷，得到泛形式弧代数 $"HS"^infinity_(A/k)$，它以同样方式分类无穷阶 Hasse–Schmidt 导子，并与 $op("Hom")_k(A, R lr([\[t\]]))$ 自然双射。若 $B$ 是 $A$ 关于 $s$ 的局部化，则 $"HS"^m_(B/k)$ 是 $"HS"^m_(A/k)$ 关于 $s^((0))$ 的局部化。]

#proof[把 $a$ 送到 $sum_i D^((i))(a) t^i$ 即给出后一个双射；泛代数由生成元与关系构造，其上的提升由关系的定义唯一确定。局部化相容性由生成元与关系在局部化下的稳定性得到。]

对多项式代数有 $"HS"^m_(k[x_j]/k) tilde.eq k[y_(j,i) : 0 <= i <= m]$，$"HS"^infinity_(k[x_j]/k) tilde.eq k[y_(j,i) : i in bb(N)]$，后者在 $k$ 为整环时仍是整环。$"HS"^infinity_(A/k)$ 上带有由形式 Taylor 平移给出的规范高阶导子 $bar(partial)^((i))$，它满足 $bar(partial)^((0)) = id$ 与迭代性；商代数 $A/I$ 的泛弧代数由 $I$ 中元素的高阶导子呈现。若 $H$ 为交换 $k$-双代数，则 $"HS"^infinity_(H/k)$ 仍为交换 Hopf 代数。

对 $k$-概形 $X$，预层 $U |-> "HS"^m_(Gamma(X, U)/k)$ 沿仿射开集粘合为整体 $m$ 阶喷射概形 $cal(L)_m(X)$，其 $R$-值点即 $op("Spec")(R[t]/(t^(m+1))) -> X$ 的 $k$-态射；形式弧概形 $cal(L)_infinity(X)$ 同理。二者之间有截断态射 $cal(L)_(m') -> cal(L)_m$ 与投影 $cal(L)_infinity -> cal(L)_m$。若 $A = k[x_1, ..., x_N]/(f_1, ..., f_c)$ 且 $c <= N$，则 $"HS"^m_(A/k)$ 的每个极大理想的高度至少为 $(m+1)(N-c)$；当维数达到此下界时，$op("Spec")("HS"^m_(A/k))$ 是纯维的。

#definition[Milnor 代数与 Tjurina 代数][设 $partial = (partial_i)_(i in sigma)$ 为 $A$ 上的一族 $k$-导子，$f in A$。Jacobian 理想为 $J(f) = (partial_i f : i in sigma)$，Milnor 代数为 $M(f) = A/J(f)$，Tjurina 代数为 $T(f) = A/((f) + J(f))$；二者作为 $k$-模的长度分别称为 Milnor 数 $mu(f)$ 与 Tjurina 数 $tau(f)$，取值于 $bb(N) union {infinity}$。]

#theorem[Euler 关系与有限性判别][自然满射 $M(f) arrow.r.twohead T(f)$ 给出 $tau(f) <= mu(f)$。若存在 $c_i in A$ 与单位 $u in A^times$ 使 $sum_i c_i partial_i f = u f$，则该满射是同构；特别地，对权为 $w$、次数为 $d$ 的加权齐次多项式，当 $d$ 在 $k$ 中可逆时 $M(f) tilde.eq T(f)$。若 $(A, frak(m))$ 是域 $k$ 上的诺特局部代数且 $op("dim")_k (A/frak(m)) < infinity$，则 $mu(f) < infinity$ 当且仅当存在 $N >= 1$ 使 $frak(m)^N subset J(f)$；在 $J(f) subset frak(m)$ 时，这又等价于 $sqrt(J(f)) = frak(m)$。]

#proof[满射性来自 $(f) subset (f) + J(f)$，而 Euler 关系表明 $f$ 已属于 $J(f)$，故两理想相等。有限性判别是 Nakayama 引理的标准应用。]

#theorem[Brieskorn–Pham 公式与 Sebastiani–Thom 分解][设 $k$ 为域，各 $a_i$ 在 $k$ 中非零。则 $sum_i x_i^(a_i)$ 的 Milnor 代数以 $lr(\{ x_1^(m_1) ... x_n^(m_n) : 0 <= m_i <= a_i - 2 \})$ 为基，从而
$ mu(sum_i x_i^(a_i)) = product_i (a_i - 1), $
对多项式环与形式幂级数环均成立。对变量不相交的多项式 $f(x)$、$g(y)$，把 $[u] times [v]$ 送到 $[u v]$ 的映射给出 $M(f) times.o_k M(g) tilde.eq M(f + g)$，因而 $mu(f+g) = mu(f) mu(g)$；在形式幂级数情形，只要两个 Milnor 数都有限，同样的同构与乘法公式成立。]

#proof[各偏导数为 $a_i x_i^(a_i-1)$，故模去 Jacobian 理想后每个 $x_i$ 的指数不超过 $a_i-2$，而这些单项式类线性无关。Sebastiani–Thom 映射由张量积的泛性质给出，其双射性在有限维情形由维数比较得到。]

多项式 Milnor 代数可按权分次，分次块由权为给定值的单项式类张成，权全为正时各分次块有限维，Brieskorn–Pham 情形有精确的计数公式。若代数同态把 $f$ 的各偏导数送入 $g$ 的 Jacobian 理想，则诱导 $M(f) -> M(g)$，并可限制到分次块上，其核与像的维数满足秩–零化度关系。保持 $f$ 不变的对角缩放诱导 $M(f)$ 的自同构并保持每个分次块，后者按特征值分解为直和。以 $A_k$ 奇点 $y^2 - x^(k+1)$ 为例，它是权 $(2, k+1)$、次数 $2(k+1)$ 的加权齐次多项式；当 $2$ 与 $k+1$ 在 $K$ 中非零时 $J = (x^k, y)$，故 $M(A_k) tilde.eq T(A_k)$，二者均以 $lr(\{ [x^i] : i < k \})$ 为基，于是 $mu = tau = op("dim")_K T^1 = k$，且二阶余切模消失。记 $delta(A_k) = floor((k+1)/2)$，分支数 $r(A_k)$ 在 $k$ 为偶数时取 $1$、奇数时取 $2$，则 $mu + r = 2 delta + 1$。

设 $t$ 为有效的 Dynkin 型，$D$ 为分裂半单 Chevalley 数据，$K$ 为特征零的代数闭域。标准抛物子群 $P_J(K)$ 由 Borel 子群与 $J$ 中的负单根子群生成；旗空间 $G_D(K)/P_J(K)$ 赋予由矩阵元组的仿射 Zariski 拓扑诱导的商拓扑，对角左平移是同胚，各投影均为开映射。$G_(D,K)$ 的坐标 Hopf 代数是 $cal(O)("GL"_d)$ 模去单根子群与权环面的坐标态射的公共核，其 $K$-点即 $G_D(K)$，并由正、负单根子群生成。

#theorem[切代数与球面双旗判别][设 $rho_K : frak(g)_K -> frak("gl")_d(K)$ 为由 $D$ 的格表示给出的忠实矩阵表示。则 $op("Lie")(G_(D,K)) = rho_K(frak(g)_K)$，$op("Lie")(P_(D,J,K)) = rho_K(frak(p)_(J,K))$，且 $G_D(K)$ 的伴随作用的像等于由单根指数生成的内自同构群。进一步，$G_D(K)$ 在 $(G_D(K)/P_J(K))^n$ 上一般地 $n$-重传递，当且仅当存在 $g_1, ..., g_n in G_D(K)$，使线性映射 $frak(g)_K times frak(p)_(J,K)^n -> frak(g)_K^n$ 满射，其中 $(X, Y_1, ..., Y_n)$ 被送到 $(X + op("Ad")(g_1) Y_1, ..., X + op("Ad")(g_n) Y_n)$。又 $B(K)$ 在双旗空间 $(G_D(K)/P_J(K))^2$ 上有稠密开轨道，当且仅当存在 $phi_1, phi_2 in op("Int")(frak(g)_K)$ 使 $phi_1(frak(p)_J) + phi_2(frak(p)_J) = frak(g)_K$ 且 $frak(b) + (phi_1(frak(p)_J) inter phi_2(frak(p)_J)) = frak(g)_K$。]

#proof[切代数的识别通过把 $G_(D,K)$ 的定义理想等同于生成元的公共核并对余切空间线性化得到。一般 $n$-重传递的判别来自交换 Hopf 代数的 Kähler 微分的自由性，以及有限型连通 Hopf 代数之间的单射在一般点处的光滑性与局部平坦性。双旗情形则归结为轨道维数与上述线性满射条件的比较。]

该满射条件给出维数界：$n$ 乘以不属于 $frak(p)_J$ 的根的数目不超过 $op("rank") t + abs(Phi)$；当 $n <= 2$ 时它总成立，且在图表对称下不变。Popov 的极大抛物子表在 $n = 3$ 时与球面极大抛物子的 Littelmann–Stembridge 列表完全重合，两个表在 Dynkin 图的对合下不变。对图对合 $theta$，Richardson–Springer 步保持 $theta$-扭对合，其秩满足 $ell_theta^("RS")(w) <= ell(w) <= 2 ell_theta^("RS")(w)$。
