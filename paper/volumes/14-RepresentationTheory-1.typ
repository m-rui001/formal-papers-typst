#import "/paper/lib/preamble.typ": *
#let unit-label = "表示论"
#set document(title: "表示论——Representation Theory", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[表示论]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Representation Theory]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[28 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 本章范围

本章按依赖顺序叙述 484 个模块的内容，分为 28 节，涵盖 Symmetric、Symmetric Group、表示、箭图、Brauer块、Nichols Algebra、Nichols Algebra Classification、代数群、Lie、Burnside环、晶体、Nilpotent Orbit、Brauer配置、特征标、SU(2)、紧致，等 57 个方向。各节先给出定义，再给出主要结果。

#remark[规模][Symmetric 33 个模块；Symmetric Group 28 个模块；表示 24 个模块；箭图 23 个模块；Brauer块 19 个模块；Nichols Algebra 17 个模块；Nichols Algebra Classification 17 个模块；代数群 16 个模块；Lie 15 个模块；Burnside环 13 个模块；晶体 13 个模块；Nilpotent Orbit 12 个模块；Brauer配置 11 个模块；特征标 11 个模块；SU(2) 11 个模块；紧致 10 个模块。]
#pagebreak()
== 代数表示：Burnside 稠密性、Schur 分裂与迹刚性

设 $k$ 为域，$A$ 为含幺结合 $k$-代数。$A$ 在 $k$-向量空间 $V$ 上的作用给出 $k$-代数同态 $rho : A -> op("End")_k(V)$；若它满射，则 $V$ 是单 $A$-模，因为任一非零向量可被适当的线性变换送到任意向量。

#definition[Schur 分裂][设 $V$ 为单 $A$-模。若典范标量同态 $k -> op("End")_A(V)$ 满射，即每个 $A$-线性自同态都是某个标量的数乘，则称 $V$ 在 $k$ 上 Schur 分裂。]

非平凡模上的标量同态总是单射，所以 Schur 分裂等价于 $k tilde.eq op("End")_A(V)$。此时中心元 $z in Z(A)$ 以唯一标量作用，得到分裂中心特征 $omega_V : Z(A) -> k$。分裂性沿同构、限制与扭曲保持；交换代数上的 Schur 分裂模自动是一维的。代数闭域上的有限维单模自动 Schur 分裂；一般地，它 Schur 分裂当且仅当在每个域扩张上仍为单模。若 $V$ 有限维且 Schur 分裂，则 $V times.o_k W$ 为单模当且仅当 $W$ 为单模。

#theorem[Burnside 稠密性][设 $k$ 为代数闭域，$V$ 为非零有限维 $k$-向量空间并带有相容的左 $A$-作用。则 $V$ 是单 $A$-模当且仅当 $rho : A -> op("End")_k(V)$ 满射；特别地，$A$ 在 $V$ 上的像等于整个 $op("End")_k(V)$。]

#proof[取非零向量 $v$，由不可约性得 $S v = V$；再对维数归纳，借特征向量与投影把 $V$ 分解为不变直和，逐步得到全部线性变换。]

若 $V$ 还忠实，则 $rho$ 是 $k$-代数同构，于是 $A$ 是单环且 $op("dim")_k A = (op("dim")_k V)^2$。对任意有限维 $k$-代数与有限维单模 $V$，有 $(op("dim")_k V)^2 <= op("dim")_k A$，等号成立当且仅当 $V$ 忠实。等价地，$S subset.eq op("End")_k(V)$ 等于整个自同态代数，当且仅当 $V$ 没有非平凡的 $S$-不变子空间。代数闭性不可省：$bb(C)$ 作为 $bb(R)$-代数在自身上的作用给出忠实单模，但 $bb(C) -> op("End")_(bb(R))(bb(C))$ 不是满射。有限维性也可由中心有限性推出。

#theorem[Kaplansky 中心有限性][设 $k$ 为代数闭域，$C$ 为有限生成的交换 $k$-代数，$A$ 为 $C$-代数且 $C$ 映入 $Z(A)$，并设 $A$ 作为 $C$-模有限生成。则每个单 $A$-模在 $k$ 上有限维，其自同态除环亦然；若 $A$ 在 $C$ 上自由，则单模维数的平方不超过 $A$ 作为 $C$-模的秩。]

#proof[单模由一个元素生成，而 $A$ 在 $C$ 上有限，故它作为 $C$-模有限生成。$C$ 在自同态除环中的像是有理函数域的子环，由 Zariski 引理该分式域在 $k$ 上有限；自由秩情形再作平方维数估计。]

该界精确：$M_2(k[X])$ 在其中心 $k[X]$ 上自由、秩为 $4$，在 $k$ 上却无穷维，而单模 $k^2$ 达到界。

对偶与扭曲给出两种自然的变换。$A$-模 $V$ 的对偶 $V^* = op("Hom")_k(V, k)$ 是 $A^("op")$-模，$A$-线性映射诱导转置；当 $V$ 对 $k$ 自反时，求值映射给出 $A$-线性同构 $V tilde.eq V^(**)$ 以及代数同构 $op("End")_A(V)^("op") tilde.eq op("End")_(A^("op"))(V^*)$。在域上，对偶保持短正合列、单性、Schur 分裂与中心特征；$V$ 有限维时，零化子给出子模格的反序同构。沿满同态把 $B$-模限制为 $A$-模时，子模格、线性映射空间与自同态代数都相应同构，单性与分裂性保持。自同构 $phi$ 的扭曲模与复合及逆相容，内自同构的扭曲由乘以共轭元的逆解开，故扭曲只依赖 $phi$ 在 $op("Out")_k(A)$ 中的类，中心特征沿 $phi$ 拉回。

对有限自由 $k$-模 $M$，左乘算子的迹给出表示迹 $tau_M : A -> k$。它满足循环性 $tau_M(a b) = tau_M(b a)$，因而降到换位子张成的商上；它在短正合列上可加，在外张量积上相乘，并沿模同构、内扭曲与对偶保持不变。若 $S_1, dots, S_n$ 两两不同构且均为有限维 Schur 分裂单模，则乘积作用 $A -> product_i op("End")_k(S_i)$ 满射。

#theorem[Brauer–Nesbitt 定理][设 $k$ 为任意域，$V$ 与 $W$ 为有限维 Schur 分裂单 $A$-模，则 $V tilde.eq_A W$ 当且仅当 $tau_V = tau_W$。若 $k$ 为特征零的代数闭域，则对任意有限维 $A$-模，表示迹相等当且仅当两者的 Jordan–Hölder 重数处处相同；对半单模，这又等价于同构。]

#proof[由乘积作用的满射性得到各 $tau_(S_i)$ 的线性无关性，再沿合成列把迹展开为单因子的重数之和；单因子由迹唯一确定，这一步在任意特征下都成立。]

正特征下迹不能区分重数：$k^p$ 的表示迹恒为零；但在 $bb(F)_p$ 上，二维模仍可由迹与行列式判定同构。

最后考虑对称代数。称线性泛函 $tau : A -> R$ 为对称化迹，若 $tau(a b) = tau(b a)$ 且乘法配对 $(x, y) |-> tau(x y)$ 完美；在域上这与对称 Frobenius 泛函一致。给定有限 $R$-基 $b$，完美性等价于 Gram 行列式可逆，此时有唯一对偶基 $b^∨$。任意两个对称化迹相差唯一的中心可逆元 $u$，即 $tau'(x) = tau(u x)$；Higman 理想由 $a |-> sum_i b_i^∨ a b_i$ 的像给出，与基和迹无关。

#theorem[Schur 元素与投射性][设 $(A, tau)$ 为域 $K$ 上有限维的对称代数，$b$ 为一组基，$V$ 为有限维 Schur 分裂单 $A$-模。令 $z_V = sum_i tau_V(b_i) b_i^∨$。则 $z_V$ 是中心元且与基的选取无关，并且存在唯一标量 $c_V in K$ 使 $z_V$ 在 $V$ 上按 $c_V$ 作用；$V$ 在 $A$ 上投射当且仅当 $c_V != 0$。]

#proof[由对偶基的完备性得 $tau(z_V x) = tau_V(x)$，故 $z_V$ 属于中心并在 $V$ 上按其中心特征取值；投射性由 $c_V$ 的可逆性与 $c_V^(-1) z_V$ 所给出的中心幂等元刻画。]

在 $K$ 上半单时每个 $c_V$ 都非零，于是 $c_V^(-1) z_V$ 是块幂等元；当这样的单模取遍全部单左理想时，它们给出 $A$ 的全部块幂等元与中心的一组基。$M_2(bb(Q))$ 取矩阵迹时 $c_V = 1$，而对偶数代数上的 Higman 理想是中心的真理想。

== 仿射代数群的结构与有理坐标

设 $C$ 为代数闭域，$H$ 为有限型交换 Hopf 代数，代表一个仿射代数群 $G = "Spec" H$。余特征标 $l : H arrow.r C[T, T^(-1)]$ 给出 $H$ 的一个 $bb(Z)$-分次，并据此得到三个 Hopf 理想：负部 $U^-$、零部 $Z_0$（即动态 Levi 子群）与正部 $U^+$。乘法映射在坐标代数上是代数同态
$ H arrow.r U^- times.o_(C) (Z_0 times.o_(C) U^+) $，称为动态大胞腔乘法余态射；它与余单位相容。三个因子在 "Lie"(H) 中对应的 Lie 子代数恰好是 $l$ 的负、零、正伴随权空间，因而两两无交，维数相加。

#theorem[动态大胞腔的双有理性][
设 $C$ 的特征为零且 $H$ 连通。则乘法余态射在单位元处的余切映射满射，它本身单射，因而诱导函数域的同构
$ "Frac"(H) tilde.eq "Frac"(U^- times.o_(C) (Z_0 times.o_(C) U^+)) $。
]
#proof[
余切满射由余单位分解给出。右端是有限型整环且与左端维数相同；由 Nakayama 引理与 Krull 高度定理，满射迫使核为零。
]

特征零时连通 $H$ 是整环，故可谈分式域。三个因子中，幺幂群可线性化：连通幺幂群 $U$ 作为仿射概形同构于 $bb(A)^d$，$d = dim_C "Lie"(U)$，且该同构把原点处的取值送到余单位；连通可解群的函数域则由局部切片论证是超越次数为 $dim_C "Lie"(B)$ 的纯超越扩张，关键在于特征零整环上非零局部幂零导子 $D$ 满足 $"Frac"(A) tilde.eq "Frac"(ker D [X])$。拼合这三者即得下述主定理。

#theorem[连通仿射代数群的双有理有理性与有理坐标卡][
设 $C$ 为特征零的代数闭域，$G = "Spec" H$ 连通，$d = dim_C "Lie"(H)$。则
$ "Frac"(H) tilde.eq "Frac"(C[T_0, dots, T_(d-1)]) $。
并且由任一这样的分式域同构出发，可收缩并平移到单位元附近，得到主有理坐标卡：存在 $f in H$ 使 $epsilon(f)$ 为单位，且 $ H_f tilde.eq C[T_0, dots, T_(d-1)]_q $，其中 $q(0)$ 为单位。
]
#proof[
用大胞腔双有理性把问题化为两个幺幂因子与一个连通可解因子，再分别用指数坐标与切片论证。分式域同构只能在有限个局部化上实现，取一个在单位元处非零的分母即得主坐标卡。
]

把多项式坐标的偏导 $partial / partial T_j |_0$ 沿坐标卡拉回，得到 $H$ 的取值于余单位代数的 $C$-导数；它们线性无关，维数相符时构成余切空间的一组基。若 Hopf 理想 $I$ 的商连通且这些导数都在 $I$ 上消失，则 $I$ 的余法空间为零，从而 $I = 0$。于是每个特征零的连通仿射代数群在单位元处都有稠密有理坐标卡；$"GL"_n$ 是显式例子，而光滑不连通的 $mu_2$ 没有这样的坐标卡，说明连通性不可省去。

设 $k$ 为任意特征的代数闭域。半单有理点生成的循环子群的 Zariski 闭包是对角化群，其定义理想即该循环子群的消失理想；结合忠实平坦的群同态在有理点上满射，可作归纳。

#theorem[半单元落在环面中][
设 $G$ 为 $k$ 上光滑连通的有限型仿射代数群，$x$ 为其半单有理点。则 $x$ 属于 $G$ 的某个闭环面子群；若 $G$ 可解，则该环面可取为 $G$ 的闭子群。
]

光滑群除以光滑正规闭子群在 Lie 代数上诱导满射，由此得到秩零与 Cartan 子群的判别。

#theorem[可解性判别][
设 $G$ 为 $k$ 上光滑连通仿射代数群。若 $G$ 没有非平凡的闭环面子群，则 $G$ 可解。又若 $T$ 为光滑仿射代数群的极大环面，则其中心化子的单位连通分支可解，且可取极大环面使该分支含于某个 Borel 子群。特征零时，若 $G$ 含有中心的极大环面，则 "Lie"(G) 可解，$G$ 连通时 $G$ 本身几何可解；反之 $"SL"_2$ 的 Lie 代数不可解，尽管它含有正则余特征标，其连通动态 Levi 子群几何可解。
]
#proof[
前两部分由半单元的环面覆盖与光滑商在 Lie 代数上满射归纳得到。中心极大环面情形的关键工具是 Weyl 比：它对 $frak("sl")_2$ 的标准模 $V(m)$ 对角作用，特征值为 $c^(m - 2 i)$，并对 $frak("sl")_2$ 三元组是乘法的；此时根空间退化。
]

最后考虑齐性空间。设 $B$ 为 Borel 子群，由 Hopf 理想 $B$ 刻画，$T = D(X)$ 为对角化子群且 $k[X]$ 整。

#theorem[Borel 覆盖与 $G \/ B$ 的射影实现][
共轭作用 $G times B arrow.r G$ 是支配的；若 $B$ 为包含 $T$ 的中心化子的单位连通分支的 Borel 子群，则乘法 $G times B arrow.r G$ 在有理点上满射。此外存在有限维 $H$-余模 $N$ 与幺模向量 $u in N$，使 $u$ 的射影轨道在射影空间中闭，且其有理点集与 $G \/ B$ 的有理点一一对应。
]
#proof[
支配性来自 $T$ 的中心化子落入 $B$。射影实现取 $B$ 的余模定义理想的无穷小构造，幺模性保证轨道闭。
]

$p$ 阶无穷小群是本节的典型例子。设 $R$ 为特征 $p$ 的交换环，高阶 Frobenius 核 $alpha_(p^r)$ 的坐标代数为 $R[x] \/ (x^(p^r))$，由迭代 Frobenius $x arrow.r x^(p^r)$ 给出。

#example[无穷小群与 Artin–Schreier 群][
Artin–Schreier 映射 $x arrow.r x^p - x$ 的核是常值循环群，并且
$ cal(O)(bb(G)_a) \/ (x^p - x) tilde.eq cal(O)((bb(Z) \/ p bb(Z))_R) $。
与之相对，$alpha_p$ 的坐标代数自对偶，而 $alpha_p$、$mu_p$ 与 $(bb(Z) \/ p bb(Z))_R$ 两两不同构；只在特征 $2$ 时才有 $cal(O)(alpha_2) tilde.eq cal(O)(mu_2)$ 作为 $R$-代数同构。
]
#proof[
前者由 Lagrange 幂等元分解给出。$alpha_p$ 的自对偶性来自截断多项式基上的分次幂卷积公式 $y^k(x^m) = delta_(k m) k!$，且 $p$ 次卷积幂为零。对 $mu_p$ 的非同构则用单子代数中原始元必为零。
]

== Artin 代数上的 Auslander–Reiten 理论、辫群表示与 Brauer 块

设 $R$ 为交换 Artin 环，$E$ 为 $R$ 模其剩余域的内射包络，$A$ 为 Artin $R$-代数，并记 $D_R (M) = op("Hom")_R (M, E)$。对有限射影左 $A$-模之间的线性映射 $f : P_1 -> P_0$，令 $op("Tr")(f)$ 为 $op("Hom")_A (f, A)$ 的余核，置 $T(f) = D_R op("Tr")(f)$。当 $P$ 有限射影而 $N$ 为任意 $A$-模时，由对偶基求值得到 $R$-线性同构 $op("Hom")_A (N, D_R op("Hom")_A (P, A)) tilde.equiv D_R op("Hom")_A (P, N)$，它给出 $T(f)$ 的函子式定义以及稳定范畴中的 Auslander–Reiten 对偶。

#theorem[几乎分裂序列的存在性][设 $M$ 为有限生成、不可分解且非射影的左 $A$-模。则存在几乎分裂序列 $0 -> T -> E -> M -> 0$，其中左端项 $T$ 是 $M$ 的 Auslander–Reiten 平移，并且 $T$ 本身不可分解。]

#proof[对 $M$ 的极小有限射影表示作 Matlis 对偶，得到自同态环为局部环的模 $T$。在稳定自同态环上取在恒等元上非零且零化根之像的线性泛函，它对应的扩张即为所求，并在等价的意义下唯一。]

在有限生成模的范畴中，以射影覆盖的核定义一阶合冲 $Omega M$ 并迭代为 $Omega^n M$；合冲在同构意义下由模决定，并与有限直和相容。右 Noetherian 环上有限生成右模 $M$ 的去环水平是使 $Omega^n [M]$ 成为某个 $Omega^(n+1) [N]$ 在稳定模范畴中的收缩的最小 $n$，不存在时取 $infinity$；它为零当且仅当 $[M]$ 是某个一阶合冲的收缩，它在稳定同构下不变，而环的去环水平是各有限生成单模去环水平的上确界。

#definition[Igusa–Todorov 代数][有限生成模 $V$ 称为 $n$-Igusa–Todorov 见证，若对每个有限生成模 $Y$ 存在短正合列 $0 -> V_1 -> V_0 -> Omega^n Y -> 0$，其中 $V_1, V_0$ 均属于 $V$ 的加性闭包。若存在这样的 $n$ 与 $V$，则称 $A$ 为 Igusa–Todorov 代数。]

Auslander–Reiten 猜想断言：若有限生成模 $M$ 对一切 $i > 0$ 满足 $"Ext"_A^i (M, M plus.o A) = 0$，则 $M$ 射影；它等价于每个有限生成的自正交生成元均射影。当 $A$ 自内射时，该猜想又等价于 Tachikawa 第二猜想，即每个有限生成自正交模均射影；半单环满足后者。

设 $R$ 为交换环。$n$ 股辫群的 Lawrence–Krammer–Bigelow 模以严格有序的辫对 $(j, k)$（$0 <= j < k < n$）为基，共 $binom(n, 2)$ 个；基本算子 $K_i (q, t)$ 在基向量上的作用按 $(j, k)$ 相对于相邻辫对 $(i, i+1)$ 的七种位置逐项给出。

#theorem[辫关系与三次分解][对任意交换环 $R$ 及 $q, t in R$，当 $abs(i - j) >= 2$ 时 $K_i$ 与 $K_j$ 交换，相邻的 $K_i$ 与 $K_(i+1)$ 满足辫关系 $K_i K_(i+1) K_i = K_(i+1) K_i K_(i+1)$，并且 $(K_i - 1) (K_i + q) (K_i - t q^2) = 0$。若 $q, t$ 为单位，则 $K_i$ 可逆，其逆由上述三次多项式显式给出，于是 $sigma_i |-> K_i$ 延拓为群同态 $B_n -> op("GL")(R^(binom(n, 2)))$。]

#proof[对每个基向量按相对位置作穷尽分类并逐案验证。展开三次分解即得多项式恒等式 $K_i^3 - (1 - q + t q^2) K_i^2 + (-q + t q^2 (1 - q)) K_i + t q^3 = 0$，可逆性随之而来。]

对 $m = n - 1$，Squier 的三对角矩阵 $H_m (t)$ 以 $t + 1$ 为对角元、$-1$ 为上对角元、$-t$ 为下对角元，其根是约化 Burau 表示的不变子空间。

#theorem[Squier 配对与 Formanek 判据][在任意交换环上有 $op("det") H_m (t) = sum_(k=0)^m t^k$，故 $H_m (t)$ 可逆当且仅当该和为单位元；又 $H_m (t)^T = t H_m (t^(-1))$，且对每个辫子 $b$ 有 $bar(beta)_(n, t)^T H_(n-1) (t) bar(beta)_(n, t^(-1)) = H_(n-1) (t)$。设 $K$ 为域、$t in K^times$、$n >= 3$，则约化 Burau 模在 $K[B_n]$ 上是单模，当且仅当 $sum_(j=0)^(n-1) t^j != 0$。]

#proof[行列式由二阶递推归纳得到，半双线性不变性只需对生成元验证；不可约性由根子空间与辫群不动子空间相等推出。]

转到模表示。特征零的域上，有限阶自同态的迹等于空间维数当且仅当它是恒等，故挠元属于表示的核当且仅当其特征标取值与单位元处相同。若正规子群 $N$ 的指数 $[G : N]$ 在特征 $p$ 的域 $F$ 中可逆，则 $J(F[G])$ 由 $J(F[N])$ 的像生成，且 $F[G]$-射影覆盖限制为 $F[N]$-射影覆盖。以 $(F[G])_Q^G$ 记中心相对迹，块幂等元 $b$ 的亏群是使 $b in (F[G])_D^G$ 成立的极小子群 $D$；这样的 $D$ 必为 $p$-群，在 $G$-共轭下唯一，并在域扩张下保持不变。Brauer 同态把 $z = sum_g a_g g$ 映为 $sum_(g in C_G(Q)) a_g g$。块 $b$ 的模块核是块中各单模表示核的交，而常块核由提升后的块幂等元的左乘稳定子给出；前者包含后者，商的 $p$-核由 Brauer 的块核商定理刻画，整体模核为 $O_p (G)$，主块的模核为 $O_(p', p) (G)$。

#theorem[Brauer 第三主定理][设 $F$ 为特征 $p$ 的域，$G$ 为有限群，$Q$ 为 $G$ 的 $p$-子群。则 Brauer 同态把 $F[G]$ 的主块幂等元（即增广取值为 $1$ 的唯一块幂等元）映为 $F[C_G(Q)]$ 的主块幂等元。特别地，主块的亏群恰为 $G$ 的 Sylow $p$-子群。]

#theorem[Brauer 树代数的导出分类][设 $K$ 为任意域。具有相同树与例外重数的 Brauer 树代数彼此导出 Morita 等价。]

#proof[叶滑动给出二项倾斜复形 $T$，其自同态代数同构于滑动后 Brauer 树对应的 Brauer 树代数，因而给出导出 Morita 等价；结合星形树的标准形与对树距离的归纳即得结论。]

== Brauer 构形代数

设 $H$ 为有限非空集合，其元素称为角。

#definition[Brauer 构形][
一个带状角表示的 Brauer 构形是四元组 $Gamma = (H, sigma, psi, frak(m))$，其中 $sigma$ 是 $H$ 上的置换，$psi$ 是 $H$ 上的等价关系，$frak(m)$ 是 $sigma$-轨道集合上的正整数值函数，并且每个 $psi$-等价类至少含有两个角。$sigma$ 的轨道称为顶点，其集合记为 $Gamma_0$；$psi$ 的等价类称为多边形，其集合记为 $Gamma_1$。
]

记 $s(h)$ 为角 $h$ 所在的顶点，$[h]$ 为其所在的多边形。顶点 $w$ 的价 $op("val")(w)$ 是任一角在 $sigma$ 下的最小周期，$frak(m)(w)$ 是它的重数，而 $ell(h) = frak(m)(s(h)) op("val")(s(h))$ 称为角 $h$ 的特殊圈长。若 $frak(m)(w) op("val")(w) = 1$，称顶点 $w$ 截断；$op("val")(w) = 1$ 时称为外顶点。多边形 $U$ 在顶点 $w$ 处的出现数定义为 $op("occ")(w, U) = op("card") (s^(-1)(w) inter U)$。若每个多边形都含有顶点非截断的角，称 $Gamma$ 非退化；非退化且每个多边形恰含两个角的构形称为 Brauer 图。

把一个顶点的角按所在多边形分组，即得 $op("val")(w) = op("card") s^(-1)(w) = sum_(U in Gamma_1) op("occ")(w, U)$，从而
$ sum_(w in Gamma_0) op("val")(w) = sum_(U in Gamma_1) op("card") U = op("card") H. $
此外 $op("occ")(w, U) <= op("val")(w)$，并且
$ op("card") U <= sum_(w in Gamma_0) frak(m)(w) op("occ")(w, U)^2. $
特别地，Brauer 图满足 $op("card") H = 2 op("card") Gamma_1$。反过来，给定 $H$ 上无不动点的对合 $tau$ 与无不动点的置换 $sigma$，以 $tau$ 的轨道为多边形，便得到一个 Brauer 图。

#definition[修剪箭图与构形代数][
修剪箭图 $Q_Gamma$ 以多边形为顶点；对每个顶点非截断的角 $h$ 有一条箭 $alpha_h : [h] -> [sigma(h)]$。记 $C(h, m)$ 为沿 $sigma$-轨道依次经过 $m$ 条箭的有向路，$C_h = C(h, ell(h))$。生成关系由三类元素组成：同一多边形上两个特殊圈之差 $C_h - C_(h')$、$alpha_h C_h$，以及一切不沿同一轨道相继的两条可复合箭之积 $beta alpha$。由它们生成的双边理想记为 $I_Gamma$，商代数 $Lambda_Gamma(k) = k Q_Gamma / I_Gamma$ 称为修剪 Brauer 构形代数。
]

#theorem[标准形基与维数][
设 $Gamma$ 非退化，$k$ 为交换环。则 $I_Gamma$ 是可容许理想，且 $Lambda_Gamma(k)$ 是自由 $k$-模，以各多边形的幂等元 $overline(e)_U$、各多边形选定的特殊圈 $overline(C)_U$ 以及所有真轨道段 $overline(C(h, m))$（$1 <= m < ell(h)$）为基。特别地，当 $k$ 非平凡时
$ op("dim")_k Lambda_Gamma(k) = 2 op("card") Gamma_1 + sum_(w in Gamma_0) op("val")(w) (frak(m)(w) op("val")(w) - 1), $
而对 Brauer 图，右端等于 $sum_(w in Gamma_0) frak(m)(w) op("val")(w)^2$。若 $k$ 是域，则 $Lambda_Gamma(k)$ 是 basic 代数，且 $Lambda_Gamma(k) / J(Lambda_Gamma(k)) approx k^(Gamma_1)$。
]

#proof[
箭图中的每条有向路或者是长度为 $0$ 的驻留路，或者等于某个轨道段 $C(h, m)$，或者含有第三类关系作为子路，因此模去 $I_Gamma$ 后只剩所列代表元。轨道步由其起点与步数唯一确定，由此得到的坐标函数给出这些代表元的线性无关性与张成性。
]

若对所有角都保留箭 $alpha_h : [h] -> [sigma(h)]$，则得到未修剪箭图 $tilde(Q)_Gamma$ 与未修剪代数 $tilde(Lambda)_Gamma(k)$，其关系由同一多边形上特殊圈之差以及不是任何特殊圈之子路的长度为 $2$ 的零关系生成。只要某个多边形同时含有截断顶点与非截断顶点处的角，未修剪理想就不是可容许的；但对非退化构形，删去截断箭并不改变代数本身。

#theorem[Gabriel 表示同构][
设 $Gamma$ 为有限角集上的非退化 Brauer 构形，$k$ 为交换环。则子箭图包含诱导出 $k$-代数同构 $Lambda_Gamma(k) approx_k tilde(Lambda)_Gamma(k)$。若 $Gamma$ 只有一个多边形且所有角都截断，则未修剪代数同构于对偶数代数 $k[epsilon] / (epsilon^2)$。
]

#proof[
两个方向的同态分别由箭的对应给出；利用标准形基逐项比较，可验证它们互为逆映射。后一断言只需把唯一的箭送到 $epsilon$。
]

#theorem[对称 Frobenius 结构][
设 $Gamma$ 非退化，$k$ 为交换环。则存在线性泛函 $phi_Gamma$，使 $Lambda_Gamma(k)$ 成为对称 Frobenius 代数：对任意基指标 $beta, beta'$ 有 $phi_Gamma(b_(beta') b_beta) = delta_(beta', beta^*)$，其中 $beta^*$ 是把驻留幂等元与特殊圈互换、把轨道段反向的对合。于是 $Lambda_Gamma(k) approx_k op("Hom")_k (Lambda_Gamma(k), k)$。当 $k$ 为域时，Nakayama 自同构为恒等，$Lambda_Gamma(k)$ 是拟 Frobenius 环，并且 $Gamma$ 连通当且仅当 $Lambda_Gamma(k)$ 没有非平凡的中心幂等元。
]

#proof[
取 $phi_Gamma$ 为对各多边形的特殊圈坐标函数求和所得的泛函。由标准形乘法表，两个基元之积只有在对偶指标配对时才在特殊圈上留下非零坐标，于是配对公式成立；对称性与非退化性随即由基展开得到。
]

#proposition[主投射模与 Cartan 不变量][
设 $Gamma$ 非退化，$K$ 为域，记 $P(U) = Lambda_Gamma(K) overline(e)_U$。则 $P(U)$ 是不可分解投射模，其根是唯一的极大子模，其基座由 $overline(C)_U$ 生成且一维。若 $U != W$，则
$ op("dim")_K op("Hom")(P(U), P(W)) = sum_(w in Gamma_0) frak(m)(w) op("occ")(w, U) op("occ")(w, W), $
而
$ op("dim")_K op("End")(P(U)) = 2 - op("card") U + sum_(w in Gamma_0) frak(m)(w) op("occ")(w, U)^2. $
]

Brauer 树是每个多边形都是边、且底层简单图为树的 Brauer 构形。此时 $op("card") Gamma_0 = op("card") Gamma_1 + 1$，而例外重数 $1 + sum_(w in Gamma_0) (frak(m)(w) - 1)$ 等于 $1$ 当且仅当构形无重数。$e$ 条边的线性路给出 $A$ 型路图，其修剪代数与未修剪代数都同构于相应的 zigzag 代数。

#theorem[Rickard 导等价定理][
设 $K$ 为域。两个具有相同边数与相同例外重数的非退化 Brauer 树，其修剪 Brauer 构形代数是导 Morita 等价的。特别地，无重数的 Brauer 树的未修剪代数导 Morita 等价于 $A$ 型 zigzag 代数。反之，边数不同的两条线性路，或例外重数分别为 $1$ 与 $2$ 的两个单边 Brauer 树，其未修剪代数不导 Morita 等价。
]

#proof[
单边无重数的情形由未修剪代数同构于对偶数代数得到，线性路的情形由它与 $A$ 型 zigzag 代数的同构得到。边数不同的两条线性路，其未修剪代数的中心维数分别为 $e_1 + 1$ 与 $e_2 + 1$，这一不变量排除了导 Morita 等价。
]

== Burnside 环、双集与 Green 双集函子

设 $T$、$S$ 为群。集合 $U$ 称为 $(T, S)$-双集，如果它带有相互交换的左 $T$-作用与右 $S$-作用；等价地，$U$ 是左 $T times S$-集合，其中 $(t, s) dot u = t dot u dot s^(-1)$。把左右作用对调即得对偶双集，它是一个 $(S, T)$-双集。若 $t dot u = u$ 蕴含 $t = 1$，称 $U$ 左自由；右自由类似，两者兼得时称 $U$ 双自由。若 $U$ 非空且作用传递，则称 $U$ 传递。对右 $S$-集合 $U$ 与左 $S$-集合 $V$，商去关系 $(u, v) tilde (u dot s, s^(-1) dot v)$ 得到融合积 $U times_S V$，其构造结合。

#definition[标准传递双集][设 $P <= S$ 为子群，$phi : P -> T$ 为群同态。在 $T times S$ 上令 $(t, s) tilde (t phi(u), u^(-1) s)$（$u in P$），所得商集记作 $T times_((P, phi)) S$。它是一个传递双自由 $(T, S)$-双集，其任一点的稳定子是扭曲对角子群
$ Delta(P, phi) = lr(\{ (phi(u), u) | u in P \}) <= T times S, $
并且 $P tilde.eq Delta(P, phi)$。]

#theorem[Bouc 的分类定理][每个传递双自由 $(T, S)$-双集 $U$ 在取定基点 $u_0 in U$ 后同构于某个 $T times_((P, phi)) S$：这里 $P <= S$ 是 $u_0$ 的稳定子在 $S$ 上的投影，$phi : P -> T$ 由 $u_0 dot s = phi(s) dot u_0$ 唯一确定，且必为单射。两个标准传递双集作为双集同构，当且仅当它们的扭曲对角子群在 $T times S$ 中共轭。]

#proof[左自由性使 $phi$ 良定，映射 $[t, s] mapsto t dot u_0 dot s$ 给出所需的双集同构；反向取点稳定子即恢复 $P$ 与 $phi$。若 $(a, b)$ 把 $Delta(P, phi)$ 共轭到 $Delta(Q, psi)$，则 $[t, s] mapsto [t a, b s]$ 是双集同构。]

现在固定一个群 $G$。子群按共轭分类所得的集合记作 $Phi(G)$，其元素称为轨道型；$H$ 的 Weyl 群为 $W(H) = N_G(H) slash H$，而 $Phi_0(G)$ 是 Weyl 群有限的轨道型所成的子集。对 $G$-集合 $X$，记 $X^L$ 为 $L$-不动点集，$X_H$ 为稳定子恰为 $H$ 的点集；平移给出 $X_H$ 与 $X_(g H g^(-1))$ 的双射，且 $W(H) tilde.eq (G slash H)_H$。数 $Phi_H(X) = |X^H|$ 称为 Burnside 标记，它对等变同构、不相交并、乘积及子群共轭均相容。

对子群 $L, H <= G$，令 $n(L, H)$ 为共轭类 $(H)$ 中包含 $L$ 的子群个数。按稳定子分解 $(G slash H)^L$，得到 $|(G slash H)^L| = n(L, H) |W(H)|$。若 $n_((M))(X)$ 是 $X$ 中型为 $(M)$ 的轨道数，则
$ |X^L| = sum_((M) in Phi(G)) n_((M))(X) n(L, M) |W(M)|. $

#definition[Burnside 模][$A(G)$ 是以轨道型为基的有限支撑形式 $bb(Z)$-线性组合，其元素写作 $a = sum_o c_o dot o$；支撑在 $Phi_0(G)$ 中的元素构成一个子模。]

标记同态 $Phi_L : A(G) -> bb(Z)$ 由 $Phi_L(a) = sum_((K)) c_((K)) n(L, K) |W(K)|$ 给出。

#theorem[标记的三角性与单射性][在子群包含给出的偏序下，$Phi_L(a)$ 等于对角项 $c_((L)) |W(L)|$ 与严格高于 $(L)$ 的诸项之和。因此当 $G$ 有限时，$a$ 的系数可由诸 $Phi_L(a)$ 自上而下递推唯一确定；总标记同态 $Phi : A(G) -> product_(o in Phi(G)) bb(Z)$ 是单射，其像恰由满足 Burnside 标记同余式的函数组成。]

#proof[将 $a$ 按轨道型展开，并对每个轨道使用 $|(G slash K)^L| = n(L, K) |W(K)|$；对严格高于 $(L)$ 的轨道型作归纳即可读出系数。以标记函数作同样的递推即给出逆构造。]

当 $G$ 有限时，直积使 $A(G)$ 成为交换环，单位元为 $(G)$：有限 $G$-集合 $X$ 的类满足 $[X] dot [Y] = [X times Y]$，故 $(H) dot (K) = [(G slash H) times (G slash K)]$。结构常数服从同样的下行递推；特别地 $(H)^2 = |W(H)| dot (H) + c$，其中 $c$ 支撑在严格低于 $(H)$ 的轨道型上。每个 $Phi_L$ 都是环同态。平凡子群处标记同态的核是增广理想 $I(G)$，对非平凡有限群非零；$I(G)$-进完备化 $overline(A(G))_(I(G)) = lim_n A(G) slash I(G)^n$ 由相容序列实现，典范映射的核是 $inter.big_n I(G)^n$。

对有限群 $H, G$，双集 Grothendieck 群为 $B(H, G) = A(H times G)$，其双线性复合由融合积给出。群同态 $alpha : K -> G$ 给出左右两种同态双集，由此得到限制、诱导、膨胀、收缩与同构五种初等双集。

#theorem[Bouc 的分解引理][设 $L <= H times G$，令 $D$ 与 $B$ 分别为 $L$ 在两个坐标上的投影，$C$、$A$ 分别为相应的 Goursat 核，$f : B slash A tilde.eq D slash C$ 为诱导同构。则在 $B(H, G)$ 中
$ (L) = op("Ind")_D^H circle.small op("Inf")_(D slash C)^D circle.small op("Iso")(f) circle.small op("Def")_(B slash A)^B circle.small op("Res")_B^G. $]

#proof[对子直积 $L$ 应用 Goursat 引理，再逐轨道比较五种初等双集的复合与 $(L)$。]

设 $A$ 为群。$A$-子特征（单项式对）是一个子群 $H <= G$ 连同同态 $phi : H -> A$；$G$ 以共轭作用于其上，其稳定子记作 $N_G(H, phi)$，图子群为 $Gamma_phi(H) = lr(\{ (h, phi(h)) | h in H \}) <= G times A$。$A$-纤维化 $G$-集合是具有有限多个 $(G times A)$-轨道且 $A$-纤维自由的作用。每个点 $x$ 给出点子群 $H_x = lr(\{ g in G | exists a in A, (g, a) dot x = x \})$ 与唯一的同态 $phi_x : H_x -> A$，并给出子特征，其共轭轨道只依赖于 $x$ 的轨道。以子特征共轭轨道为基、系数在 $R$ 中的有限支撑组合构成纤维化 Burnside 代数 $B_R^A(G)$，基元记作 $[H, phi]_G$；纤维化 $G$-集合的类以各型轨道数为系数，不相交并对应加法，两个基元的乘积由双陪集公式给出：对双陪集代表元 $g$ 求和，各项是 $phi$ 与 $psi$ 的共轭限制在 $H inter g K g^(-1)$ 上所得子特征的轨道。

最后设 $R$ 为交换环。双集函子为每个有限群 $G$ 指派 $R$-模 $F(G)$，并为每个双集类 $u in B(H, G)$ 指派 $R$-线性映射 $F(u) : F(G) -> F(H)$，与复合及恒等相容；初等双集给出相应的限制、诱导、膨胀、收缩与同构映射。Green 双集函子是带有外积 $F(G) times F(H) -> F(G times H)$ 的双集函子，该外积结合、含单位并与双集作用相容。Romero 的内蕴刻画则要求每个 $F(G)$ 自带相容的 $R$-代数结构，使乘法沿右同态双集相容、Frobenius 互反沿左同态双集成立。

#theorem[两种刻画的等价][Bouc 的 Green 双集函子与 Romero 的 Green 双集函子相互对应：两个方向的构造互为逆，并保持态射、外积与单位。]

#proof[外积可由内部乘法与对角同态恢复，Frobenius 互反与乘法相容性在两种表述间互相翻译，逐项验证即得互逆性。]

对在同构、子群、正规商与直积下封闭的群类，上述构造可限制到该类。作为对照，$bb(Z)[p^(-1)]$ 可数而 $p$-进整数环不可数，故可数阿贝尔群扩张的商群不同构于可数个 $bb(Z)_p$ 的直和。

== 特征标、特征标表与群上的傅里叶分析

设 $k$ 为域，$G$ 为群，$rho$ 为 $G$ 在 $k$-向量空间 $V$ 上的线性表示。$rho$ 的迹特征标是类函数 $chi_rho(g) = op("tr")(rho(g))$。

#theorem[特征标的可加性][
设 $0 -> U -> V -> W -> 0$ 为 $k$-线性表示的短正合列，且 $V$ 有限维，则 $chi_V = chi_U + chi_W$。
]
#proof[
取一组使 $U$ 成为 $V$ 的子空间的基，则每个 $rho(g)$ 的矩阵为分块上三角阵，其迹为两块对角阵的迹之和。
]

用于不变子表示与商表示，即得有限不变滤链上特征标等于各层商特征标之和，子商表示的特征标等于两者之差。有限群左正则表示的特征标在单位元处取 $abs(G)$、其余处取 $0$，故在代数闭域上 $chi_"reg" = sum_i d_i chi_i$，$d_i = chi_i(1)$。

#definition[行列式特征标][
设 $R$ 为交换环，$rho$ 为群 $G$ 在 $R$-模 $M$ 上的线性表示。$rho$ 的行列式特征标是群同态 $op("det")_rho : G -> R^times$，$g |-> op("det")(rho(g))$；由它得到的秩一表示称为行列式线表示。
]

行列式特征标对同构不变，沿群同态拉回，平凡表示上恒为 $1$。在有限自由模上它沿短正合列相乘，对对偶表示取逆，对张量积与特征标扭曲有相应的幂公式；最高次外幂表示与行列式线表示同构，二维表示的行列式可由迹特征标经二次 Adams 迹公式表出。交换子群总含于行列式特征标的核，故完备群的表示行列式恒平凡；左正则表示的行列式特征标是左乘置换的符号特征标。

表示 $rho$ 的标量作用中心是子群 $Z(rho) = lr(\{ g in G | exists c in k^times, forall v in V, rho(g) v = c v \})$。表示核含于 $Z(rho)$，$Z(rho)$ 与 $G$ 的换位子落在表示核中，故忠实表示的 $Z(rho)$ 含于群中心。域上 $Z(rho)$ 中元素的作用标量唯一，$Z(rho)$ 对核作商后嵌入 $k^times$，代数闭域上有限维不可约表示满足 Schur 包含 $Z(G) subset.eq Z(rho)$。有限阶元 $g$ 属于 $Z(rho)$ 当且仅当 $norm(chi_rho(g)) = norm(chi_rho(1))$，故扭群上特征标相同的两个复表示有相同的标量作用中心。

#theorem[Schur 指数整除定理与 Itô 定理][
设 $k$ 为特征零的代数闭域，$G$ 为有限群，$W$ 为 $G$ 的有限维不可约 $k$-表示。则 $op("dim")_k W$ 整除 $lr([G : Z(W)])$，特别地整除 $lr([G : Z(G)])$。若 $A$ 是 $G$ 的交换正规子群，则 $op("dim")_k W$ 整除 $lr([G : A])$。
]
#proof[
$Z(W)$ 以标量作用给出其一维特征标，其核为表示核；由此把 $W$ 看作射影表示，再用射影表示的 Schur 指数论证得到第一个整除性。Itô 的结论则把 $A$ 的作用分解为一维特征标，并对 $G$ 作用于这些特征标的方式作 Clifford 理论。
]

设 $G$ 有限，记 $G'$ 为换位子群。$k$-值类函数在卷积 $(f star g)(x) = sum_(y in G) f(y) g(y^(-1) x)$ 下成为交换 $k$-代数，与群代数中心 $Z(k[G])$ 典范同构。不可约特征标满足 $chi_rho star chi_sigma = frac(abs(G), chi_rho(1)) chi_rho$（当 $rho tilde.eq sigma$，否则为 $0$），故归一化后给出两两正交的幂等元，其和为卷积单位元。线性特征标 $G -> k^times$ 恰对应特征标表中次数为一的行，也即 $G$ 的阿贝尔化的特征群；故次数一的行数等于 $lr([G : G'])$，$G$ 交换当且仅当所有行的次数均为一，$G$ 完备当且仅当只有一行次数为一。

#theorem[群中心与中心化子的特征标表刻画][
设 $G$ 为有限群，$chi_1, dots, chi_r$ 为其复不可约特征标。对每个 $g in G$ 有 $sum_i norm(chi_i(g))^2 = abs(C_G(g))$；因此 $g in Z(G)$ 当且仅当该和等于 $abs(G)$，也当且仅当对每个 $i$ 都有 $norm(chi_i(g)) = chi_i(1)$。
]
#proof[
第一式是特征标表的列正交关系；第二式用到 $abs(C_G(g)) = abs(G)$ 当且仅当 $g in Z(G)$；最后一式由 $norm(chi_i(g)) <= chi_i(1)$ 及柯西–施瓦茨不等式推出。
]

行、列正交关系给出特征标表矩阵 $X$ 的逆，其 $(C, j)$ 元为 $frac(abs(C), abs(G)) chi_j(C^(-1))$；于是 $X$ 可逆，行列式平方是 $bb(Z) dot 1_k$ 中的元素。于是共轭类数 $r$ 的界 $4 r <= abs(G) + 3 lr([G : G'])$，等号成立当且仅当所有不可约特征标的次数为 $1$ 或 $2$；换元概率不超过 $frac(1, 4)(1 + 3 / abs(G'))$，非交换时 $8 r <= 5 abs(G)$。

若某个不可约特征标在 $x$ 处取零，称 $x$ 为消失元。Burnside 定理说次数大于一的不可约复特征标必在某处消失。Grüniger 准则则把非消失元刻画为其共轭类和为群代数中的单位。元素 $x$ 称为有理元，若它与每个 $x^i$（$i$ 与 $x$ 的阶互素）共轭；$x$ 有理当且仅当所有不可约特征标在 $x$ 处取有理值。

#theorem[Thompson 正规 $p$-补定理][
设 $G$ 为有限群，$p$ 为素数。若 $p$ 整除 $G$ 的每个非线性复不可约特征标的次数，则 $G$ 有正规 $p$-补群。
]
#proof[
对 $abs(G)$ 作归纳，考察不可约特征标在极小正规子群上的限制；$p$-群情形由中心列与不可约表示的幂零结构处理，其余情形归结为商群的归纳假设。
]

#theorem[随机游走算子的谱与 Peter–Weyl 块对角化][
设 $G$ 为有限群，$lr(\{rho_i\})$ 为两两不等价的复不可约表示的完备族，$d_i = op("dim") rho_i$。对 $f : G -> bb(C)$，令 $P_f(s, t) = f(t s^(-1))$，$hat(f)(rho) = sum_(s in G) f(s) rho(s)$。则 $P_f$ 的特征多项式为 $product_i op("det")(X - hat(f)(rho_i))^(d_i)$，特征值恰为各 $hat(f)(rho_i)$ 的特征值。若 $f$ 共轭不变，则 $hat(f)(rho_i) = lambda_i "id"$，$lambda_i = d_i^(-1) sum_s f(s) chi_i(s)$，而 $P_f$ 可酉对角化，$lambda_i$ 的重数为 $d_i^2$。
]
#proof[
Peter–Weyl 同构把群代数分解为各 $op("End")(V_i)$ 的直积，左乘算子在其中成为块对角算子；取定各 $V_i$ 的基便得可逆换基矩阵把 $P_f$ 化为各块 $I_(d_i) times.o hat(f)(rho_i)$ 的直和，酉情形由矩阵系数的 Schur 正交关系给出。
]

傅里叶变换把卷积变为算子乘积，满足反演公式与 Plancherel 恒等式。对有限子群 $H$，平均算子 $tau_H(rho) = abs(H)^(-1) sum_(h in H) rho(h)$ 是到 $H$-不变子空间的正交投影。

== 经典群与紧群上的特征标

设 $n$ 为正整数，$T_n$ 为 $"GL"_n(bb(C))$ 的对角环面。整向量 $lambda=(lambda_1, dots, lambda_n)$ 称为主导权，若 $lambda_1 >= dots >= lambda_n$，其全体记作 $X^+(T_n)$。有限维复表示称为有理表示，若它在对角环面上分解为权空间的直和，且每个矩阵元是环面坐标的有理函数；有理表示的对偶与直积仍是有理表示。

#definition[有理 Weyl 模][对每个主导权 $lambda in X^+(T_n)$，记 $V_lambda$ 为以 $lambda$ 为最高权的不可约有理表示，即有理 Weyl 模，并记 $chi_lambda$ 为其特征标、$d(lambda)=op("dim") V_lambda$ 为其维数。当 $lambda$ 的各分量均非负时，$chi_lambda$ 是多项式，它在矩阵 $A$ 上的取值由 Schur 多项式 $s_lambda$ 作用于 $A$ 的特征根给出。]

这一求值对相似变换不变且连续。迹可按 Schur 多项式展开：$ op("tr")(A^m) = sum_(lambda tack.r m) chi^lambda((m)) s_lambda(A) $，而 $ (op("tr") Y)^m = sum_(mu tack.r m) op("dim") S^mu s_mu(Y) $。更一般地，对任意交换环 $R$ 与 $f_1,dots,f_n in R[X]$，行列式 $op("det")(f_i(X_j))$ 被阶梯交替式 $product_(i<j)(X_i-X_j)$ 整除，其商是对称多项式，并与基变换相容。

#theorem[Weyl 特征标公式][设 $K$ 为特征零域，$t=(t_1,dots,t_n) in (K^times)^n$，并令 $Delta(t)=product_(i<j)(t_i-t_j)$。则
$ chi_lambda("diag" t) Delta(t) = op("det")(t_j^(lambda_i+n-1-i)) $
当各 $t_i$ 两两不同时，$chi_lambda("diag" t)=op("det")(t_j^(lambda_i+n-1-i))/Delta(t)$；在单位元处 $chi_lambda(1)=d(lambda)$。]

#proof[将 $V_lambda$ 的特征标按权展开并对 Weyl 群取交错和，所得反对称式由权平移 $rho=(n-1,dots,0)$ 后的单项式给出；两端与 Vandermonde 行列式相除即得所述恒等式。]

令 $lambda^*=(-lambda_n,dots,-lambda_1)$。这是 $X^+(T_n)$ 上的对合，Gelfand–Tsetlin 图样上逐行倒序并取负的相应变换，给出顶权为 $lambda$ 与顶权为 $lambda^*$ 的图样之间的双射。

#theorem[逆变对偶][对每个主导权 $lambda$，$V_(lambda^*)$ 与 $V_lambda$ 的线性对偶等价。特别地，$chi_(lambda^*)(U)=chi_lambda(U^(-1))$，$d(lambda^*)=d(lambda)$。对任意有理表示 $rho$，其对偶的权空间满足 $op("dim") W_nu(rho^*)=op("dim") W_(-nu)(rho)$。]

标准表示的对偶是 $V_((0,dots,0,-1))$，并同构于 $op("det")^(-1) times.o Lambda^n bb(C)^n$。对 $n>=2$，$bb(C)^n times.o (bb(C)^n)^*$ 分解为平凡表示与伴随表示 $"ad"$ 的直和，后者是权 $theta_n=(1,0,dots,0,-1)$ 的 Weyl 模，维数为 $n^2-1$。

#theorem[有理 Pieri 规则][在 $U(n)$ 上，对 $r>0$ 有
$ op("tr")(U^r) chi_lambda(U) = sum_mu (-1)^(h(mu/lambda)) chi_mu(U) $
其中 $mu$ 遍历 $lambda$ 上大小为 $r$ 的边界带，$h$ 为其高度，即所占行数减一。取 $r=1$ 得 $op("tr")(U) chi_lambda=sum_mu chi_mu$，$mu$ 遍历覆盖 $lambda$ 的主导权；对偶形式以 $op("tr")(U^(-1))$ 换成被 $lambda$ 覆盖的权。相应的分支维数恒等式为 $n d(lambda)=sum_mu d(mu)$。]

多项式情形中，$bb(S)^nu times.o "Sym"^r bb(C)^n$ 分解为 $bb(S)^lambda$ 的直和，$lambda$ 遍历使 $lambda/nu$ 为水平 $r$-条带者；外幂的对应规则用竖直条带。两种情形均无重数，即同变映射空间的维数只取 $0$ 或 $1$。

对 Young 图 $alpha,beta$，复合权 $[alpha,beta]_n$ 的第 $i$ 个分量为 $alpha_i-beta_(n-1-i)$。Koike 定理给出 $chi_([alpha,beta]_n)$ 的带符号 Schur 展开，系数为 $(-1)^p$ 乘以两组 Schur 系数。Magee 定理则断言：固定 $alpha,beta$ 时，$d([alpha,beta]_n)$ 是 $n$ 的多项式，次数为 $|alpha|+|beta|$，首项系数为 $f^alpha f^beta/(|alpha|! |beta|!)$。

设 $G$ 为紧拓扑群，Haar 概率测度记作 $dif g$。连续函数 $f$ 是类函数，若 $f(h g h^(-1))=f(g)$。中心 Reynolds 平均 $f mapsto integral_G f(h g h^(-1)) dif h$ 的不动点恰为类函数。$C(G,bb(C))$ 上的连续卷积是 Banach $ast$-代数，其中心恰为连续类函数；不可约特征标满足 $chi_pi * chi_pi=d_pi^(-1) chi_pi$，不等价不可约表示的矩阵系数在卷积下正交。

#theorem[特征标正交与融合重数][设 $V_i$ 遍历不可约酉表示的一族代表元，令 $N_(i j)^k=op("dim") "Hom"_G(V_k, V_i times.o V_j)$。则
$ N_(i j)^k = integral_G overline(chi_k(g)) chi_i(g) chi_j(g) dif g = chevron.l chi_k, chi_i chi_j chevron.r $
且 $chi_i chi_j = sum_k N_(i j)^k chi_k$ 为有限和，$sum_k N_(i j)^k d_k=d_i d_j$，并满足结合律 $sum_k N_(i j)^k N_(k r)^s = sum_k N_(i k)^s N_(j r)^k$。]

此外，对不可约酉表示有换位子积分 $integral_G integral_G chi_pi(x [y,z]) dif y dif z = d_pi^(-2) chi_pi(x)$，其 $g$ 重迭代形式由同一计算给出。

#theorem[Weyl 积分公式][对 $U(n)$ 上任意连续类函数 $f$，
$ integral_(U(n)) f(U) dif U = 1/(n!) integral_((0,2pi]^n) f("diag"(e^(i theta_1),dots,e^(i theta_n))) |Delta(e^(i theta))|^2 dif theta/(2pi)^n $
该公式对取非负广义实值的连续类函数以及单调收敛、控制收敛的极限过程仍然成立。]

特别地，$integral_(U(n)) chi_lambda(U) dif U=delta_(lambda,0)$，且 $integral_(U(n)) chi_lambda(U^(-1)) chi_mu(U) dif U=delta_(lambda,mu)$。有理 Weyl 特征标的线性张成在 $C(U(n),bb(C))$ 中的一致闭包恰为全体连续类函数。乘法映射 $bb(T) times "SU"(n) -> U(n)$ 是保测满射，故 $U(n)$ 上的积分分解为圆周与 $"SU"(n)$ 上的迭代积分；限制到 $"SU"(n)$ 保持不可约性，权的常数平移不改变所得表示，其特征标满足 Schur 正交关系。Schur 多项式的 Haar 平均满足 $integral_(U(n)) s_lambda(U A U^* B) dif U = s_lambda(A) s_lambda(B)/s_lambda(I_n)$。

#theorem[Bochner–Godement 对偶][设 $phi in C(G,bb(C))$。则 $phi$ 为正型函数，当且仅当其算子值 Fourier 系数族 $hat(phi)(pi)=integral_G phi(g) pi(g)^* dif g$ 是 Bochner 可迹求和的正算子族；此时 $phi$ 由这些系数经 Bochner 综合在 $C(G,bb(C))$ 中一致重构。]

忠实有限维酉表示 $pi$ 的混合张量幂 $pi^(times.o p) times.o overline(pi)^(times.o q)$ 的矩阵系数生成的 $ast$-子代数在 $C(G,bb(C))$ 中一致稠密，且每个不可约表示都嵌入某个纯张量幂。紧 Hausdorff 群可交换，当且仅当其不可约酉表示全是一维，此时 Pontryagin 对偶与不可约表示的等价类典范等同。对闭子群 $K$，(G,K) 是紧 Gelfand 对当且仅当每个不可约表示的 $K$-不变子空间维数至多为一；对角子群给出非平凡的正例。最后，紧群在 Hilbert 空间上的强连续表示可由正算子平方根 $lr((integral_G pi(g)^* pi(g) dif g))^(1/2)$ 共轭为酉表示。

== 连续酉表示与晶体：特征标、Peter–Weyl 理论与 Demazure 算子

设 $G$ 为拓扑群。$G$ 在希尔伯特空间 $H$ 上的酉表示 $pi$ 称为强连续的，若 $(g, v) mapsto pi(g) v$ 在 $G times H$ 上联合连续；称为拓扑不可约，若 $H != 0$ 且每个闭不变子空间只能是 $0$ 或 $H$；强连续性等价于各轨道映射连续。有限维豪斯多夫拓扑向量空间的每个子空间皆闭，故拓扑不可约与代数不可约重合；$ell^2(bb(Z))$ 上由康托尔坐标变号与整数平移构成的置换表示则给出拓扑不可约但非代数不可约的例子。$bb(C)^d$ 上的范数连续酉表示与连续同态 $G -> U_d(bb(C))$ 互相诱导，构成一一对应，圆群与实数乘法群的一维表示是其特例。

#definition[][特征标、迹距离与联合忠实族]

设 $pi$ 为 $G$ 在有限维内积空间 $V$ 上的酉表示，$chi_pi(g) = op("tr")(pi(g))$。称 $chi_pi$ 忠实，若 $chi_pi(g) = chi_pi(1)$ 蕴含 $g = 1$。对紧群 $G$ 的不可约连续酉表示的有限族 $Delta = (Delta_1, dots, Delta_k)$，称其联合忠实，若 $inter.big_(m=1)^k op("ker") Delta_m = {1}$；定义
$ d_Delta(g)^2 = sum_(m=1)^k lr((op("dim") Delta_m - "Re" chi_(Delta_m)(g))) , quad d_Delta(x, y) = d_Delta(x^(-1) y) . $

#theorem[][Hilbert–Schmidt 位移恒等式与特征标忠实性]

设 $(e_i)$ 为 $V$ 的标准正交基，则
$ sum_i norm(pi(g) e_i - e_i)^2 = 2 lr((op("dim") V - "Re" chi_pi(g))) . $
于是 $g$ 作用为恒等当且仅当 $chi_pi(g) = chi_pi(1)$，且 $pi$ 为单射当且仅当其特征标忠实。

#proof[展开位移平方并对标准正交基求和，交叉项化为 $op("tr")(pi(g))$ 的实部。]

#theorem[][算子值 Fourier 分析与 $L^2$ 乘子]

设 $G$ 为紧群，$mu$ 为归一化 Haar 测度，$(Delta_i)_(i in I)$ 为不可约连续酉表示的代表族。对 $f in L^2(G)$ 令 $hat(f)(i) = integral_G f(x) Delta_i(x)^* dif mu(x)$，则 Plancherel 恒等式
$ sum_(i in I) op("dim") Delta_i norm(hat(f)(i))_"HS"^2 = norm(f)_2^2 $
及其极化形式成立；有限支撑的 Fourier 合成与取系数正交并给出逐点反演，系数全为零则 $f$ 在 $L^p$ 中为零。一族符号 $(sigma_i)$ 定义 $L^2$ 乘子当且仅当 $sup_(i in I) norm(sigma_i) < infinity$，此时存在唯一的连续线性算子 $T$ 使 $hat(T f)(i) = sigma_i hat(f)(i)$，且 $norm(T) = sup_(i in I) norm(sigma_i)$；乘子与左平移交换。

#proof[正交关系与 Peter–Weyl 基给出 Plancherel 恒等式。]

#theorem[][紧李群上的光滑性、迹度量与体积估计]

设 $G$ 为紧豪斯多夫光滑李群，建模于 $n$ 维实赋范空间 $E$，$kappa$ 为单位元处的局部坐标。则 $G$ 无小子群，每个范数连续的有限维复表示光滑，且存在不可约酉表示的有限联合忠实族 $Delta$。此时 $d_Delta$ 诱导与原拓扑一致的度量，$v mapsto d_Delta(kappa(v))$ 与 $norm(v)$ 局部双 Lipschitz，平方迹距离的一阶导数为零而 Hessian 严格正定，故
$ c_1 r^n <= mu(lr({ g | d_Delta(g) < r })) <= c_2 r^n , $
即 $(G, d_Delta, mu)$ 为 Ahlfors 正则的倍增度量测度空间。对连续、非负定且局部 Ahlfors 正则的规范 $rho$，可构造积分为 $1$ 的径向光滑磨光子 $phi_r$；它在 $rho$ 对称时满足 $phi_r(g^(-1)) = phi_r(g)$，共轭不变时为类函数，卷积可交换，且 $norm(phi_r)_infinity asymp r^(-1)$、$norm(phi_r)_2 asymp r^(-1/2)$。

#proof[无小子群由局部平方映射在 $0$ 处的导数为倍增得到，可微性来自 Cartan 卷积磨光，联合忠实族与局部双 Lipschitz 性由 $d_Delta$ 的二阶展开给出。]

#theorem[][非阿基米德群上的光滑向量与可容许性]

设 $G$ 为局部紧非阿基米德群，$pi$ 为 $G$ 在 $H$ 上的强连续酉表示。则光滑向量稠密。对紧开子群 $K$，平均算子 $P_K$ 是到 $H^K$ 的幂等投影，压缩算子 $P_K pi(f) P_K$ 给出 Hecke 算子。$pi$ 拓扑不可约当且仅当这些 Hecke 算子没有非平凡闭不变子空间；$pi$ 可容许当且仅当每个 $H^K$ 有限维，此时拓扑不可约蕴含光滑表示代数不可约；$pi$ 可容许又当且仅当每个积分算子 $pi(f)$ 为紧算子。

#proof[光滑向量由紧开子群平均逼近，不可约性判据来自 $K$-不变向量与双陪集指示函数生成的 Hecke 代数。]

在晶体一侧，设 $P$ 为有限约化根数据，$b$ 为其基。正常晶体由载体 $B$、权、升降算子 $tilde(e)_i, tilde(f)_i$ 及 $epsilon_i, phi_i$ 组成并满足串公理。$i$-最高元 $u$ 的 $i$-串纤维与 $lr({0, dots, phi_i(u)})$ 一一对应。沿字反复取串头得到串坐标，权的平衡公式把它们与单根的线性组合联系起来。字晶体 $B^*$ 的定长限制满足 $op("ch")(B^k) = op("ch")(B)^k$，最高权字的前缀仍为最高权。在 Lakshmibai–Seshadri 路径上，Littelmann 算子保持路径，直路径是唯一最高权元，晶体图连通。在 $op("GL")_(n+1)$ 上，有界半标准 Young 表在读字下嵌入字晶体并与 Robinson–Schensted 行插入相容，其特征标重数即 Kostka 数。串锥是路径串坐标生成的凸锥的闭包，与上三角余根半空间相交得串多面体，令尾部坐标为零得 Demazure 串多面体；相似变换把串坐标对角伸缩并把串锥映入另一串锥，辛情形则由 Cleusters–Fourier–Lerner 字与单模仿射等价给出。

#theorem[][Demazure 串性质、Demazure 算子与 Weyl 特征公式]

设 $c$ 为根数据 $P$（基 $b$）上的有限正常晶体。对简单根 $i$ 与 $S subset B$，$S$ 满足 Demazure $i$-串性质（对升算子封闭，且在升算子有定义时对降算子封闭）当且仅当对每个 $i$-最高元 $u$，$S$ 与 $u$ 的串纤维的交为空、仅含 $u$、或为该串的初始段。此时沿 $i$-串向下饱和使形式特征标变为整 Demazure 算子 $D_i$ 作用的结果，逐字迭代即
$ op("ch")(frak(F)_omega(S_0)) = D_(i_1) dots D_(i_r) op("ch")(S_0) . $
若 $B$ 由最高元 $h$ 沿最长元的约化字饱和生成，则 $op("ch")(B) = D_(i_1) dots D_(i_r) e^(op("wt") h)$；对 LS 路径晶体，乘以 Weyl 分母后得到带点作用的交错 Weyl 轨道和。

#proof[单串恒等式把一条 $i$-串上的权单项式之和写成 $D_i e^(op("wt") u)$，串性质使饱和逐纤维分解为单串情形，再对字归纳。]

== 有限群表示的 Grothendieck 群、Brauer 分解与 Garsia–Haiman 模

设 $k$ 为域，$G$ 为有限群，记 $cal(R)_k(G)$ 为 $G$ 的有限维 $k$-表示所成的阿贝尔范畴。若底环是交换 Artin 环，则对象的自同态环半完备，不可分解对象恰是自同态环为局部环者，任意两个不可分解直和分解在同构意义下唯一，即范畴是 Krull–Schmidt 的。群代数 $k[G]$ 关于取系数和的线性泛函是对称 Frobenius 代数，其 Nakayama 自同构为恒等。

#proposition[表示范畴的结构][
对任意域 $k$ 与有限群 $G$，$cal(R)_k(G)$ 有足够多投射对象，投射对象与内射对象重合，其标准阿贝尔正合结构是 Frobenius 的，相应的投射稳定范畴带 Happel 的三角结构。若 $|G|$ 在 $k$ 中非零，则由 Maschke 定理，$cal(R)_k(G)$ 有限半单，稳定范畴退化为零范畴；若 $|G|$ 在 $k$ 中为零，则 $cal(R)_k(G)$ 不是有限半单范畴。
]

当 $k$ 代数闭且 $|G| != 0$ 时，单对象的同构类与 $G$ 的共轭类一一对应，各单对象维数的平方和为 $|G|$。此时 $cal(R)_k(G)$ 是融合范畴，其 Frobenius–Perron 维数就是向量空间维数，Frobenius–Perron 全局维数为 $|G|$；在 $bb(C)$ 上，标准球结构是伪酉的。

记 $K_0("proj" k[G])$ 为有限生成投射 $k[G]$-模的 Grothendieck 群，$G_0(k[G])$ 为有限生成 $k[G]$-模的精确 Grothendieck 群。Cartan 映射 $c : K_0("proj" k[G]) -> G_0(k[G])$ 把投射模的类送到它作为 $k[G]$-模的类。借助对角张量积，$G_0(k[G])$ 作用在 $K_0("proj" k[G])$ 上，而 $c$ 是 $G_0(k[G])$-线性的，其像称为 Cartan 理想。

#theorem[Cartan 映射的零化与单射性][
设 $k$ 为任意特征的域，$G$ 为有限群。则 $c$ 是单射，且对每个 $x in G_0(k[G])$ 有 $|G| dot x in c(K_0("proj" k[G]))$；特别地 $G_0(k[G])$ 的单位元被 $|G|$ 零化。当 $|G|$ 在 $k$ 中可逆时，$c$ 是双射。若 $Q$ 是特征 $p$ 的域上的非平凡交换 $p$-群，则 Cartan 理想由 $|Q|$ 生成，特别地不含单位元，$c$ 不是满射。
]

设 $(K, R, k)$ 为模系统：$R$ 是离散赋值环，$K$ 是其分式域，$R -> k$ 满且核为极大理想。每个有限维 $K$-表示都含有 $G$-稳定的满 $R$-格，而泛纤维同构的两个格给出相同的模约化类，这就是 Brauer–Nesbitt 的格不变性。由此得到 Brauer 分解同态 $d : G_0(K[G]) -> G_0(k[G])$，它保持维数，与限制和诱导交换，并保持置换模的类。取定普通单模 $V_r$ 与模单模 $S_i$，分解矩阵 $D$ 的 $(r, i)$ 元是 $S_i$ 在 $V_r$ 的格约化中的 Jordan–Hölder 重数，因而非负。

#theorem[Brauer 分解与 Cartan 分解][
若 $R$ 对其极大理想完备且特征为零，则模约化给出 $K_0("proj" R[G]) tilde.equiv K_0("proj" k[G])$，其逆与 $K$ 上的标量扩张复合得到 Brauer 提升 $e : K_0("proj" k[G]) -> G_0(K[G])$，并有 $d compose e = c_k$。记 $E$ 为提升矩阵、$C$ 为 Cartan 矩阵，则 $C = D^T E$；重数互反写作 $Delta_K E = D Delta_k$，对称化形式为 $Delta_k C = E^T Delta_K E$，其中 $Delta_K$ 与 $Delta_k$ 是以单模自同态代数的维数为对角元的对角矩阵。因此 $Delta_k C$ 对称且正定，$det C > 0$；若所有单模都是绝对单的，则 $C = D^T D$。
]

#example[二进的 $C_2$ 模系统][
对 $(bb(Q)_2, bb(Z)_2, bb(F)_2)$ 与 $C_2$，平凡与符号两个 $bb(Q)_2[C_2]$-不可约模都约化为平凡的 $bb(F)_2[C_2]$-模，故 $D = mat(delim: "(", 1, 1)$，$C = D^T D = mat(delim: "(", 2)$，$det C = 2$，而 $e([bb(F)_2[C_2]]) = [bb(Q)_(2, "triv")] + [bb(Q)_(2, "sgn")]$。
]

#definition[Garsia–Haiman 模][
设 $mu$ 为 Young 图，其格子为 $(r_1, c_1), dots, (r_n, c_n)$，$n = abs(mu)$。在 $bb(Q)[X, Y]$ 中令 $Delta_mu = det(x_i^(r_j) y_i^(c_j))_(i, j)$，并定义零化理想 $frak(I)_mu = lr(\{ f | f(partial_X, partial_Y) Delta_mu = 0 \})$、商模 $cal(H)_mu = bb(Q)[X, Y] / frak(I)_mu$ 以及调和导数空间 $D_mu = lr(\{ f(partial_X, partial_Y) Delta_mu | f in bb(Q)[X, Y] \})$。映射 $f + frak(I)_mu mapsto f(partial_X, partial_Y) Delta_mu$ 给出 $cal(H)_mu$ 与 $D_mu$ 的 $bb(Q)$-线性同构；$cal(H)_mu$ 带对角 $frak(S)_n$-作用与 $(X, Y)$-双分次。
]

#theorem[Haiman 的双分次 Frobenius 级数定理][
对每个 Young 图 $mu$，$cal(H)_mu$ 的双分次 Frobenius 级数等于 Haglund 的组合变换 Macdonald 多项式 $tilde(H)_mu(Z; q, t) = sum_sigma q^("inv"(sigma)) t^("maj"(sigma)) product_(u in mu) z_(sigma(u))$，其中求和遍历 $mu$ 的填充，逆序统计量与主指标统计量分别由 Haglund 的攻击逆序对与下降集给出。因此变换 Macdonald 多项式的 Schur 展开系数非负，并且 $dim_bb(Q) cal(H)_mu = n!$，$cal(H)_mu$ 作为 $frak(S)_n$-表示同构于左正则表示，其特征在非单位元处为零。
]

作为特例，删去一个可移角所得 Young 图的调和导数空间维数为 $n!$，这正是 Bergeron–Garsia 关于 $k$ 个可移角的交空间维数 $n! / k$ 猜想在 $k = 1$ 时的情形。

在 Coxeter 系 $(W, S)$ 中，对字 $omega = (s_(i_1), dots, s_(i_r))$ 与子表达式 $sigma$，逐位判断所选字母是否为相应后缀部分积的左降，得到四种步型 $U_1, U_0, D_1, D_0$；各步缺陷 $delta_k in lr(\{ -1, 0, 1 \})$ 之和 $d(omega, sigma)$ 给出缺陷 Laurent 多项式 $Delta_(omega, x)(v) = sum_(pi(omega, sigma) = x) v^(d(omega, sigma))$。在以 $v^(-1) - v$ 为参数的 Iwahori–Hecke 代数中，令 $underline(H)_s = H_s + v$ 并取乘积 $underline(H)_omega = underline(H)_(s_(i_1)) dots.c underline(H)_(s_(i_r))$，即得 Bott–Samelson 元。Bruhat 偏序局部有限，Bruhat $R$-多项式 $R_(x, y)$ 由 $overline(H_y)$ 在标准基下的系数给出，而 Kazhdan–Lusztig 多项式 $P_(x, w)$ 是带符号核 $(-1)^(ell(y) - ell(x)) R_(x, y)$ 在关联代数中的左 Kazhdan–Lusztig 元。

对每个 Cartan–Killing 型，根的个数等于秩与 Coxeter 数之积。坏素数即 Springer–Steinberg 挠素数：$A_n$ 没有，$B_n, C_n, D_n$ 为 $2$，$E_6, E_7, F_4, G_2$ 为 $2, 3$，$E_8$ 为 $2, 3, 5$；素数 $p$ 是好特征当且仅当它超过相应的数值界。Juteau–Mautner–Williamson 的奇偶倾斜界依次为 $1$（$A_n$）、$2$（$B_n, D_n$）、$n$（$C_n$）、$3$（$E_6, F_4, G_2$）、$19$（$E_7$）与 $31$（$E_8$），对有限族则取上确界。

最后转向 Galois 变形。设 $R$ 为 $k$-代数，$I$ 为理想，Mazur 的约化切空间是 $I / I^2$ 的 $k$-线性对偶。若 $f : S -> R$ 是满的 $k$-代数同态且 $f^(-1)(J) = I$，则 $I / I^2 -> J / J^2$ 满，其对偶拉回为单射，像恰为该核的零化子；维数公式为 $dim_k (I / I^2) = dim_k (J / J^2)^(*) + dim_k ker(I / I^2 -> J / J^2)$。由 $2 times 2$ 辛矩阵恒等式 $M^T J_2 M = (det M) J_2$，奇极化 Euler 特征恒等式化为 $h^1 = h^2 + d dot m (m + 1) / 2$，右端的增量即极化切空间的过剩维数。在模性提升中，Hasse–Weil 迹集 $cal(A)(N_q, t) = lr(\{ a in bb(Z) | abs(a) <= 2 N_q, a^2 <= 4 N_q, t divides N_q + 1 - a \})$ 给出单素数处的新形式消去判据，而 Hecke 等变的 Jacquet–Langlands 嵌入把四元数形式空间同构到 Hilbert 模形式的新形式子空间。

== 霍尔代数、箭图表示与赫克代数

设 $cal(F)$ 为多项式玻色福克空间，即有限支撑的多重指标 $alpha : bb(N) -> bb(N)$ 上的 $bb(Q)$-值函数所成的向量空间。对每个模 $m in bb(N)$，定义线性算子
$ (partial_m f)(alpha) = (alpha_m + 1) f(alpha + e_m) $
与
$ (xi_m f)(alpha) = f(alpha - e_m) quad (alpha_m > 0) $，
其中 $e_m$ 为第 $m$ 个标准基多重指标。赋予多重指标加权次数 $"wt"(alpha) = sum_i i alpha_i$；称 $cal(F)$ 的自同态 $T$ 的次数移动为 $delta in bb(Z)$，若 $(T f)(alpha)$ 只依赖于 $f$ 在满足 $"wt"(beta) + delta = "wt"(alpha)$ 的 $beta$ 处的值。

#definition[除幂指数与正规序顶点模][
设 $A$ 为含幺结合 $bb(Q)$-代数，$X = (X_m)_(m >= 1)$ 为 $A$ 中的序列。递归定义除幂指数系数
$ E_0(X) = 1, quad E_d(X) = frac(1, d) sum_(m=1)^d X_m E_(d-m)(X) quad (d >= 1) $。
给定 $cal(F)$ 的两个算子序列 $E^+, E^-$ 与整数 $k$，正规序顶点模定义为截断和
$ V_k(E^+, E^-) = sum_(d >= k) E_d^+ E_(d-k)^- $，
其中只保留 $d <= "wt"(alpha)$ 的项。
]

#theorem[Weyl–Heisenberg 关系与玻色交换恒等式][
降算子两两交换，且对任意 $m, m' in bb(N)$ 有
$ [partial_m, xi_(m')] = cases("id" & "若" m = m', 0 & "否则") $。
若 $X, Y$ 为 $A$ 中两两交换的序列，则
$ E_n(X + Y) = sum_(u=0)^n E_u(X) E_(n-u)(Y) $；
若 $Y$ 两两交换且 $[Y_m, X_j] = delta_(j m) m gamma_m$，则
$ E_e(Y) E_d(X) = sum_(r=0)^d bold(1)_(r <= e) E_r(gamma) E_(d-r)(X) E_(e-r)(Y) $。
若 $y$ 的次数移动为 $+m$、与所有 $E_d^+$ 交换，且当 $m <= e$ 时 $[E_e^-, y] = s E_(e-m)^-$（否则为 $0$），则
$ [V_k(E^+, E^-), y] = s V_(k+m)(E^+, E^-) $。
]
#proof[交换恒等式由对次数的归纳得到，顶点模的换位关系则由截断和逐项重排得到。]

箭图一侧，设 $k$ 为环，$Q$ 为有限箭图，$W = (W_i)_(i in Q)$ 为顶点处的框模。$Q$ 的带框（并带余框）表示由一个 $Q$-表示 $V$ 与框映射 $W_i -> V_i$、$V_i -> W_i$ 组成；把 $Q$ 换成加倍箭图 $overline(Q)$（每条箭 $e : a -> b$ 添一条反向箭 $e^* : b -> a$）即得 Nakajima 的加倍带框表示。记 $v_i = dim_k V_i$、$w_i = dim_k W_i$，配对 $v dot w = sum_i v_i w_i$，并记 $n_(a b)$ 为从 $a$ 到 $b$ 的箭数。

#theorem[Nakajima 箭图簇的期望维数][
设 $q_Q$ 为 $Q$ 的 Tits 二次型，$(dot, dot)_Q$ 为其极化形式。则
$ q_Q(v) = dim op("GL")(v) - dim op("Rep")(Q, v) $，
其中 $dim op("GL")(v) = sum_i v_i^2$，$dim op("Rep")(Q, v) = sum_(a, b in Q) n_(a b) v_a v_b$。因此余切加倍带框表示空间 $bold(M)(v, w)$ 的复维数为 $2 (dim op("Rep")(Q, v) + v dot w)$，而箭图簇 $frak(M)_theta (v, w)$ 的期望复维数为
$ 2 op("def")_Q(v, w) = 2 (v dot w - q_Q(v)) = dim bold(M)(v, w) - 2 dim op("GL")(v) = 2 (v dot w) - (v, v)_Q $，
其期望实维数为 $4 op("def")_Q(v, w)$。
]
#proof[前两个等式是辛约化的维数计算，最后一个等式用极化形式展开 $q_Q(v)$。]

加倍箭图的表示空间维数是原箭图的两倍；反转全部箭保持表示空间维数、Tits 型与缺陷不变。缺陷对框维数是线性的，$op("def")_Q(v, w_1 + w_2) = op("def")_Q(v, w_1) + v dot w_2$，而对规范维数有二次展开 $op("def")_Q(v_1 + v_2, w) = op("def")_Q(v_1, w) + op("def")_Q(v_2, w) - (v_1, v_2)_Q$。

#definition[赫克代数族][
设 $M$ 为指标集 $B$ 上的 Coxeter 矩阵，$R$ 为交换半环。Iwahori–Hecke 代数 $cal(H)_R(M, c)$ 由 $T_i$ 生成，满足 $T_i^2 = c T_i + 1$ 与 $M$ 的齐次辫关系；双参数赫克代数 $cal(H)_(mu, nu)(M, R)$ 由 $u_i$ 生成，满足 $u_i^2 = mu u_i + nu$ 与辫关系；零赫克代数 $cal(H)_0(M, R)$ 由幂等元 $pi_i$ 生成，满足 $pi_i^2 = pi_i$ 与辫关系。型 $"GL"_n$ 的有限赫克代数（$t$-约定，$t in R^times$）由 $T_0, dots, T_(n-2)$ 生成，满足 $T_i^2 = (t - 1) T_i + t$、相邻辫关系与远距交换关系；其仿射扩张再添两两交换的可逆 Laurent 生成元 $X_0^(plus.minus 1), dots, X_(n-1)^(plus.minus 1)$ 及交叉关系。
]

#theorem[基定理][
设 $(W, S)$ 为 $M$ 的 Coxeter 系统。对 $w in W$ 取任一约化字 $s_(i_1) dots s_(i_l)$，令 $T_w = T_(i_1) dots T_(i_l)$，双参数与零赫克情形分别记作 $u_w$ 与 $pi_w$。则 $\{T_w : w in W\}$、$\{u_w : w in W\}$、$\{pi_w : w in W\}$ 分别是相应代数的自由 $R$-基，且 $pi_u pi_v = pi_(u star v)$，其中 $u star v$ 为 Demazure 乘积。型 $"GL"_n$ 的有限赫克代数的秩为 $n!$，而其仿射扩张以
$ { X^mu T_w : mu in bb(Z)^n, w in S_n } $
为自由 $R$-基。
]
#proof[约化字上乘积的良定义性来自辫关系；张成性由对长度的归纳给出，线性无关性则由在群代数 $R[W]$ 上的左乘作用读出。]

参数退化把各族代数联系起来：$(mu, nu) = (0, 1)$ 时得到群代数 $R[W]$，$nu = 1$ 时得到 Iwahori–Hecke 代数，$(mu, nu) = (1, 0)$ 时得到零赫克代数；型 $A$ 且 $t = q^2$ 时与标准型 $A$ 赫克代数同构。在有限赫克代数中，抛物子代数 $H_J$ 以 $\{T_w : w in W_J\}$ 为基，整个代数是 $H_J$ 上的自由右模，其基由极小左陪集代表索引；元素 $(T_(w^(-1)))^(-1)$ 关于 Bruhat 序是三角的。

在 Laurent 多项式代数 $R[bb(Z)^n]$ 上，$s_i$ 交换第 $i$ 与第 $i+1$ 个指数坐标，$alpha_i$ 为第 $i$ 个单根，无除法的 Lusztig 除差算子 $Delta_i$ 由
$ (1 - X^(alpha_i)) Delta_i(f) = f - s_i(f) $
刻画。它满足扭曲 Leibniz 法则 $Delta_i(f g) = Delta_i(f) g + s_i(f) Delta_i(g)$ 与辫关系，并且
$ T_i f - s_i(f) T_i = (t - 1) Delta_i(f) $。
于是仿射赫克代数是有限赫克代数上的自由右模，基为 $\{X^mu : mu in bb(Z)^n\}$。多项式一侧，相邻交换除差算子 $partial_r$ 满足 $(X_r - X_(r+1)) partial_r(f) = f - s_r(f)$ 与型 $A$ 的全部辫关系，故 $partial_w$ 良定义；$partial_u partial_v$ 在长度可加时为 $partial_(u v)$，在长度不增时为 $0$。以阶梯单项式 $delta_n = product_i X_i^(n-1-i)$ 定义的 Schubert–Demazure 多项式 $frak(S)_w = partial_(w^(-1) w_0)(delta_n)$ 满足：当 $ell(w) <= ell(u)$ 时，$partial_u(frak(S)_w)$ 在 $u = w$ 时等于 $1$，否则为 $0$。

#theorem[Bernstein 中心与 Satake 同构][
设 $cal(H)$ 为型 $"GL"_n$ 的仿射赫克代数，$bold(1)_0 = sum_(w in S_n) T_w$。则 $f |-> f bold(1)_0$ 给出线性同构 $R[bb(Z)^n] tilde.eq cal(H) bold(1)_0$，其中心由对称 Laurent 多项式给出：
$ Z(cal(H)) tilde.eq R[bb(Z)^n]^(S_n) $。
若 Poincaré 多项式 $P_(S_n)(t)$ 在 $R$ 中可逆，则球面赫克代数 $bold(1)_0 cal(H) bold(1)_0$ 与 $R[bb(Z)^n]^(S_n)$ 作为 $R$-代数同构。
]
#proof[投影 $X^mu T_w |-> t^(ell(w)) X^mu$ 把 $cal(H) bold(1)_0$ 映到 Laurent 多项式上，中心刻画则由 PBW 基与 Lusztig 换位关系推出。]

球面侧的基元由 Hall–Littlewood 多项式给出：对反序权 $mu$，有 $P_(W_mu)(t) P_mu(X; t) bold(1)_0 = bold(1)_0 X^mu bold(1)_0$，其中 $P_(W_mu)$ 是 $mu$ 的稳定子抛物子群的 Poincaré 多项式；$P_mu(X; t)$ 是对称 Laurent 多项式，当 $mu$ 的分量均为非负整数时与标准 Hall–Littlewood 多项式一致。关于 Poincaré 多项式本身，$S_n$ 的是量子阶乘 $product_(k<n) [k+1]_q$，秩二的二面体 Coxeter 群（参数 $m$）的是 $(1 + q)[m]_q$；在特征零整环上，$S_n$ 的 Poincaré 多项式的每个根都是某个 $k <= n$ 的非平凡 $k$ 次单位根，型 $B_2$ 时恰好是四次单位根。

零赫克一侧，互补基 $hat(pi)_w$ 与负基 $bar(pi)_w = (-1)^(ell(w)) hat(pi)_w$ 同 Demazure 基一样是自由基。对有限 Coxeter 系统，右下降类 $D_R^(-1)(I)$ 恰为左弱序区间 $[alpha_I, beta_I]_L$，其中 $alpha_I = w_(0, I)$、$beta_I = w_0 w_(0, I^c)$；Norton 元 $eta_w = pi_w hat(pi)_(w_(0, J_w))$（$J_w$ 为 $w$ 的右下降集的补集）关于 Demazure 基是长度幺三角的，因而构成一组自由基。由 $eta_(alpha_I)$ 生成的左理想以 $D_R^(-1)(I)$ 为基的指标集，并且零赫克代数分解为这些左理想的直和，相应地存在完备正交幂等元。在型 $A$ 中下降类与 $n$ 的合成一一对应，故共有 $2^(n-1)$ 个。零赫克幺半群本身是 $J$-平凡的，其右弱序等同于 Demazure 整除关系。

== 同调方法、诱导表示与不变形式

设 $G$ 为群，$k$ 为交换环。

#definition[周期性投射分解][设 $A$ 为整系数 $G$-表示。长度 $n >= 1$ 的周期性投射分解是正合列 $ 0 -> A -> P_(n-1) -> ... -> P_0 -> A -> 0 $，其中每个 $P_i$ 是 $bb(Z)[G]$-投射模。]

投射表示的 Tate 上同调在所有次数上为零，故沿投射链作维数转移，长度 $n$ 的链 $ 0 -> A -> P_(n-1) -> ... -> P_0 -> B -> 0 $ 给出 $hat(H)^k(G,B) tilde.equiv hat(H)^(k+n)(G,A)$。取 $A=B=bb(Z)$ 得 $n$-周期性 $hat(H)^(k+n)(G;bb(Z)) tilde.equiv hat(H)^k(G;bb(Z))$，于是 $hat(H)^n tilde.equiv bb(Z)/abs(G)bb(Z)$，$n >= 2$ 时 $H_(n-1)(G;bb(Z)) tilde.equiv bb(Z)/abs(G)bb(Z)$。

#theorem[周期为二的循环性][若有限群 $G$ 的整系数 Tate 上同调以 $2$ 为周期，或存在正合列 $ 0 -> bb(Z) -> P_1 -> P_0 -> bb(Z) -> 0 $，其中 $P_0,P_1$ 是 $bb(Z)[G]$-投射模，则 $G$ 是循环群。]

#proof[取 $n=2$。由维数转移，$G$ 的阿贝尔化作为加法群同构于 $bb(Z)/abs(G)bb(Z)$；它是阶为 $abs(G)$ 的循环群，故 $G$ 是循环群。]

设 $H$ 为 $G$ 的有限指数子群。相对迹 $"Tr"_H^G$ 把 $H$-等变态射 $phi$ 映为 $ sum_t N(t) phi (M(t)^(-1) m) $，其中 $t$ 遍历左陪集的代表元；它与代表元无关并满足塔递推。称 $M$ 相对 $H$-投射，若余单位 $"Ind"_H^G "Res"_H^G M -> M$ 有 $G$-等变截面。

#theorem[Higman 判据][对任意子群 $H <= G$，$M$ 相对 $H$-投射，当且仅当 $M$ 是某个 $"Ind"_H^G A$ 的收缩，当且仅当相对于 $H$ 可提升的 $G$-态射 $M -> Y$ 必在 $G$ 中可提升。$H$ 有限指数时还可添上迹恒等式：存在 $H$-等变自同态 $phi$ 使 $"Tr"_H^G phi = id_M$。]

#proof[前两条由伴随性互相转换；有限指数时相对迹给出分裂算子。]

相对投射性对收缩与直和封闭。

#theorem[Mackey 双陪集公式][设 $H <= G$ 有限指数，$K <= G$。对每个 $(K,H)$-双陪集取代表元 $s$，记 $K_s = s^(-1) H s inter K$。则 $ "Res"_K^G "Cor"_H^G = sum_s "Cor"_(K_s)^K c_s^* $，其中 $c_s^*$ 是沿共轭 $y |-> s^(-1) y s$ 的限制；同调方面有相应的转移公式。]

#proof[由系数的双陪集分解与上同调函子的函子性得到，和式与代表元无关。]

若 $xi in H^n(H, "Res"_H^G A)$ 在每个共轭子群 $H inter s H s^(-1)$ 上与自身的限制一致，则称 $xi$ 为 $G$-稳定的。限制总落在稳定类上，且 $"Res"_H^G "Cor"_H^G xi = [G:H] xi$。若 $[G:P]$ 与素数 $p$ 互素，限制给出 $H^n(G,A)$ 的 $p$-幂挠部分到 $H^n(P, "Res"_P^G A)$ 中稳定类的同构。

称 $G$ 的 $k$-上同调维数不超过 $n$，若对一切 $G$-表示 $A$ 与 $m > n$ 有 $H^m(G,A)=0$；这样的 $n$ 的下确界记作 $"cd"_k(G)$，它对群同构不变并对子群单调。若 $abs(G)$ 在 $k$ 中可逆则 $"cd"_k(G)=0$；若素数 $p$ 整除 $abs(G)$ 且 $p$ 在 $k$ 中为零，则 $"cd"_k(G)=infinity$，故非平凡有限群的整上同调维数为无穷。

诱导与对偶、线性特征扭曲可交换：诱导表示的对偶同构于对偶表示的上诱导；有限指数时诱导与对偶可交换，故自对偶表示的诱导仍自对偶。诱导还满足塔递推，且 $"ker"("Ind"_H^G rho) = "Core"_G("ker" rho)$。

设 $k$ 为域。有限维表示 $W$ 称为由 $H$ 诱导，若 $H$ 有限指数且 $W tilde.equiv "Ind"_H^G A$；$H$ 为真子群时称 $W$ 非本原，不可约而非本原者称为本原，由一维特征诱导者称为单项表示。每个不可约有限维表示都单项的群称为 $M$-群，此性质对同构不变并传递到商群；特征零的代数闭域上有限幂零群都是 $M$-群。有限单群 $G$ 的不可约表示 $W$ 在 $(dim_k W)! < abs(G)$ 时本原。不可约表示称为拟本原，若它限制到每个正规子群都是某个不可约表示的直和；特征零代数闭域上本原表示必拟本原。

有限维表示称为多重自由，若每个不可约表示到它的态射空间维数至多一。子群 $H$ 称为 Gelfand 子群，若 $"Ind"_H^G 1$ 多重自由；诱导每个不可约表示都多重自由的子群称为强 Gelfand 子群。

设 $N$ 正规于 $G$，$k$ 为代数闭域。若 $A$ 是 $N$ 的不可约表示，其惯性群对 $N$ 的商为有限循环群，则 $A$ 可延拓到惯性群，因为有限循环群上的规范化因子集在代数闭域上上同调类为零。

#theorem[Gallagher 对应][设 $N$ 正规于 $G$，$A$ 为 $N$ 的不可约表示并延拓为 $G$ 的表示 $B$。则 $G$ 的不可约表示 $W$ 位于 $A$ 之上，当且仅当存在 $G/N$ 的不可约表示 $U$ 使 $ W tilde.equiv B times.o "Infl"_N^G U $，且 $U$ 由 $W$ 唯一确定。]

#proof[延拓把位于 $A$ 之上的表示的分类化为商群表示的分类；不可约性与唯一性由 Schur 引理给出。]

当 $[G:N]=2$ 且 $2$ 在 $k$ 中非零时，$A$ 的惯性群或为全群，此时 $A$ 有两个非同构的延拓；或为 $N$，此时 $"Ind"_N^G A$ 不可约且是位于 $A$ 之上的唯一不可约表示。

最后考虑不变形式。设 $rho,sigma$ 是幺半群 $G$ 分别在 $V,W$ 上的表示，$k$ 为交换半环。双线性配对 $B$ 称为 $(rho,sigma)$-不变的，若对一切 $g,v,w$ 有 $B(rho(g)v, sigma(g)w) = B(v,w)$。不变配对构成子模，并等同于内部 Hom 表示的不变元。

#theorem[不变配对的 Schur 正交性][设 $rho,sigma$ 不可约且 $W$ 有限维。若 $rho$ 不同构于 $sigma$ 的对偶，则每个 $(rho,sigma)$-不变配对为零；否则任一非零不变配对都是完美配对，给出 $rho$ 与 $sigma$ 的对偶的等价，并迫使 $V$ 有限维。]

#proof[配对的左右根都是子表示，非零配对在不可约性下根为零，故非退化；再用 Schur 引理即得两个方向。]

半双线性形式有平行的理论：共轭转置翻转交换变元，根与正交补是子表示，代数闭域上有限维不可约表示的不变半双线性形式空间维数至多一；复表示带非零不变半双线性形式当且仅当带非零不变 Hermitian 形式，而各向异性不变 Hermitian 形式推出半单性，由此得有限群有限维复表示的半单性。

== 不变量、局部因子与李代数表示

设实矩阵 $X$ 为 $m$ 行 $d$ 列。记 Gram 元 $g_(i j)(X)=sum_a X_(a i)X_(a j)$，并以 $J$ 表示标准辛矩阵；辛 Gram 元为 $s_(i j)(X)=sum_(a,b)J_(a b)X_(a i)X_(b j)$，其对角元为零。特殊正交群还须加入由列指标集选出的 $m$ 阶行列式 $Delta_f(X)$。

#definition[第一基本定理的生成元][由全体 $g_(i j)$ 生成的实多项式子代数称为正交 Gram 代数；由全体 $s_(i j)$ 生成的子代数称为辛 Gram 代数；由 $g_(i j)$ 与 $Delta_f$ 共同生成的子代数称为特殊正交不变量代数。相应的多线性生成元由成对内积、辛配对以及一个行列式与其余变量完全配对的乘积组成。]

#theorem[正交、特殊正交与辛群的第一基本定理][多项式函数在相应群左乘 $X$ 的作用下不变，当且仅当它是上述生成元的多项式。因而 $op("O")(m,bb(R))$ 的不变量恰由 Gram 元生成，$op("SO")(m,bb(R))$ 的不变量恰由 Gram 元和 $m$ 阶子式生成，而 $op("Sp")(2m,bb(R))$ 的不变量恰由辛 Gram 元生成。]

#proof[逐次利用相应群中的反射与基本变换消去非标准项，剩余表达式由配对或子式重组；函数形式随即由多项式函数与代数形式的对应得到。]

多线性版本给出同样图景：偶数次正交不变形式恰为完全内积配对的线性组合，奇数次形式必为零；辛情形换成完全辛配对。特殊正交情形还允许行列式配对，但当次数小于 $m$ 或 $m,d$ 奇偶性不同，自动提升为全正交不变；$2$ 阶与 $3$ 阶行列式说明该条件不可删去。

现设 $R$ 为交换环。一个幂零 Hecke 型的 Demazure 算子由环对合 $s$ 与加法自同态 $D$ 组成，满足 $D(1)=0$、$D^2=0$、$D(f g)=f D(g)+s(f) D(g)$ 的 Leibniz 规则及 $D(s(f))=-D(f)$。记 $R^s$ 为 $s$ 的不动子环。

#lemma[秩二 Frobenius 分解][若存在 $Lambda in R$ 使 $D(Lambda)=1$，则映射 $(a,b) arrow.r.bar a+b Lambda$ 给出 $R^s$ 线性同构 $R^s times R^s arrow.l.r.double R$。特别地，$R$ 是 $R^s$ 上秩为 $2$ 的自由模，以 $1,Lambda$ 为基。]

#proof[核不变性给出 $ker D subset R^s$；再由 $D(Lambda)=1$ 与差积 Leibniz 恒等式验证分解的存在唯一性，全程不依赖特征。]

在非阿基米德局部域 $F$ 上，以 $v$ 为归一化赋值、$q$ 为剩余域基数。归一化 Haar 测度满足 $mu(cal(O)_F)=1$，赋值球及其边界层的测度分别为 $q^(-n)$ 与 $(1-q^(-1))q^(-n)$。加法特征导数满足 $c(psi_a)=c(psi)-v(a)$；乘性特征的导数由单位群滤链定义。

#proposition[局部 Tate 因子][对非分歧乘性特征 $chi$，局部因子为 $L_F(s,chi)=(1-chi(pi)q^(-s))^(-1)$；对分歧特征则取 $1$。有限群 Gauss 和、epsilon 因子与 gamma 因子由相应导数层的单位群商上的求和构造，并满足局部函数方程以及加法特征缩放下的变换律。]

#theorem[包络代数与根向量的结构定理][特征零域上有限维李代数 $L$ 的包络代数是剩余有限维的：每个非零元都可由某个有限维表示分离。进一步，设 $L$ 具有非退化 Killing 型且 $H$ 为分裂 Cartan 子代数，则不可约 $L$-模有限维，当且仅当每个根向量在其上局部幂零；每个根向量在不可约模上或单射，或局部幂零。]

#proof[Harish-Chandra 的分离论证把逐点分离加强为有限维子空间的同时分离。根向量情形先证明某非零向量被幂零化即推出局部幂零，再以最高权理论完成判别。]

在 $op("sl")_2(bb(Q))$ 上，标准二维模的所有根向量均局部幂零，而非支配最高权模 $L(-1)$ 无限维，故含单射根向量；多项式仿射半直积李代数则给出无限维分离失败的反例。若阿贝尔子代数 $H$ 的基在模 $M$ 上表现为多项式变量乘法，则 $M$ 同构于 $U(H)$，是秩一自由模。

仿射 Kac–Moody 部分把有限权格、根格与长根格嵌入仿射权空间，并由此定义 theta 函数、Weyl–Kac 交错和与弦函数。辛李代数 $op("sp")_(2n)$ 作用于标准模的外幂，并产生降二阶的辛收缩 $theta_j$。若 $Omega=sum_i e_i and e_(i+n)$，Lefschetz 算子为 $L(x)=Omega and x$，则
$Theta(L^s x)=s(n-d-s+1)L^(s-1)x+L^s Theta(x)$。
收缩在 $2<=j<=n+1$ 时满射，核的维数为 $binom(2n,j)-binom(2n,j-2)$；最高权向量 $e_0 and dots and e_(k-1)$ 生成不可约核，故全部基本表示由这些收缩核实现。

最后，在特征 $p$ 的限制李代数中，$p$ 次映射由 Jacobson 交换子多项式刻画。Frobenius 位移 $zeta(x)=iota(x)^p-iota(x^[p])$ 位于包络代数中心，由 $zeta(x)-chi(x)^p$ 生成的理想给出商 $u_chi(L)$；它具有 $p$ 幂次有界单项式基，有限自由时秩为 $p^(op("dim") L)$，并满足限制 Ado 定理。限制上同调由普通上链与 Frobenius 半线性伴随项组成，给出六项正合列。

#theorem[限制二上同调与中心扩张][限制二上链由一对 $(phi,omega)$ 组成，其中 $phi$ 是普通二上链，$omega$ 记录 $p$ 次映射的兼容偏差。限制微分满足 $d_*^2 circle.stroked d_*^1=0$；若 $z=(phi,omega)$ 为限制二闭上链，则 $L plus.o R$ 上存在以 $R$ 为中心、且中心上的 $p$ 次映射为零的限制扩张。两个这样的上链给出同构的限制扩张，当且仅当它们代表同一限制二上同调类。]

#proof[Jacobson 恒等式展开为括号字的交错和，由此得到伴随映射的兼容性及复形恒等式；截面变换正好给出上同调类的等价。]

== 线性群的不变子空间与模表示论中的相对迹构造

设 $K$ 为交换半环，$V$ 为 $K$-模，$G$ 为 $"GL"_K(V)$ 的子群。子模 $W <= V$ 称为 $G$-不变的，如果对一切 $g in G$ 与 $w in W$ 都有 $g w in W$。

#definition[不可约线性群][若 $V != 0$，且 $V$ 的 $G$-不变子模只有 $0$ 与 $V$，则称 $G$ 在 $V$ 上不可约。]

线性自同构通过 $W mapsto g W$ 作用于子模格，得到群同态 $"GL"_K(V) -> "Perm"("Sub"_K(V))$，称为共线同态；它在 $G$ 上限制的像称为 $G$ 的共线群。当 $K$ 为域时，线性自同构保持每条一维直线 $K dot a$（$a != 0$）当且仅当它是数量自同构 $c dot "id"_V$（$c in K^times$），故共线同态的核正是数量自同构群。限制到 $G$ 取核即得 $G$ 的数量子群，由第一同构定理，$G$ 模其数量子群同构于共线群，特别地 $|G| = |G_"coll"| dot |G_"scal"|$。

#theorem[Schur 引理][设 $K$ 为代数闭域，$V$ 为有限维 $K$-向量空间，$G$ 不可约地作用于 $V$。若 $z in "GL"_K(V)$ 与每个 $g in G$ 可交换，则 $z$ 是数量自同构。]

#proof[$z$ 的每个特征子空间都是 $G$-不变的，由不可约性 $z$ 只有一个特征值 $mu$，故 $z = mu dot "id"_V$。]

设 $R$ 为指数特征为 $p$ 的交换环。逐元素取 $p^n$ 次幂给出 $"GL"_iota(R)$ 的群自同态 $sigma_n$，与表示 $rho$ 复合便得到 $rho$ 的 Frobenius 扭曲。在素特征 $p$ 的代数闭域 $k$ 上，$sigma_n$ 的不动点子群同构于 $"GL"_iota(bb(F)_(p^n))$，因而是有限群。

#theorem[Lang–Steinberg][设 $k$ 为素特征 $p$ 的代数闭域，$n > 0$。对任意 $A in "GL"_iota(k)$，存在 $B$ 使 $ B^(-1) sigma_n(B) = A $。]

#proof[映射 $B mapsto B^(-1) sigma_n(B)$ 是 $sigma_n$ 的换位子映射；对有限的不动点子群作标准的 Lang 论证即得满射性。]

在 $K^d$ 的坐标模型上可以逐项刻画经典子群：特殊线性群、双线性型与二次型的等距群、特征 $2$ 下非退化二次型的 Dickson 核群（其元素都保持该二次型），以及由全删置换模得到的对称群与交错群的像。交错非退化双线性型的等距群中的元素行列式均为 $1$；$bb(F)_2$ 上极化形式非退化的有限维二次型恰为正型或负型之一。以换位、单项矩阵、不可分系与张量分解保持性为谓词，可统一叙述这些子群的不可约性判别。在 $"GL"_2(K)$ 中，下三角矩阵构成与上三角 Borel 子群共轭的子群，二者由 Weyl 元共轭同构；其 Levi 投影取两个对角元，核为下幂幺根基。

转向模表示论。设 $G$ 为群，$R$ 为交换环，$M$ 为 $R[G]$-模。对有限子群 $P$ 与 $Q <= P$，相对迹 $op("Tr")_Q^P : M^Q -> M^P$ 是对 $P$ 模 $Q$ 的代表元求和。

#definition[Brauer 商][称 $ M(P) = M^P / sum_(Q < P) op("im")(op("Tr")_Q^P) $ 为 $M$ 在 $P$ 处的 Brauer 商。]

#theorem[Brauer 置换同构][设 $X$ 为有限 $G$-集，$P$ 为有限 $p$-子群，且 $p$ 在 $R$ 中为零。则限制到 $X^P$ 的映射在 Brauer 商上诱导线性同构 $ (X^P -> R) tilde.equiv (X -> R)(P) $。]

#proof[对每个非不动点的 $P$-轨道取相对迹，可将限制映射核中的元素分解为这些轨道上的相对迹之和；而 $p$ 整除每个真子群 $Q < P$ 的指数，故当 $p$ 在 $R$ 中为零时这些相对迹在 $X^P$ 上消失。]

法化子 $N_G(P)$ 作用于 $M^P$ 与 $M(P)$，并下降为 Weyl 群 $N_G(P) / P$ 的作用；共轭给出与 Weyl 作用相容的同构 $c_(g,P) : M(P) tilde.equiv M(g P g^(-1))$。迹饱和的 $P$-不动子模，即满足 $M_(<P)^P <= U <= M^P$ 的 $U$，与 $M(P)$ 的子模一一对应，且 $U$ 在法化子下不变当且仅当对应子模在 Weyl 群下不变。等变线性映射诱导 Brauer 商上的映射，等变收缩与幂等元都被保持，等变幂等元把 $M(P)$ 分解为两个 Weyl 不变子模的直和。

称不可分解的 $M$ 相对 $P$-射影，如果它是 $op("Ind")_P^G$ 的直和项；$M$ 的 Green 顶点是使 $M$ 相对射影的极小子群。

#theorem[Green 对应][设 $k$ 为域，$N_G(Q) <= N$。若 $U$ 是 $G$ 的有限维表示，顶点为 $Q$，则 $op("Res")_N^G U$ 分解为 $N$ 的一个顶点为 $Q$ 的表示 $W$ 与余项 $Y$ 的直和，且 $U$ 是 $op("Ind")_N^G W$ 的直和项；反之，从这样的 $W$ 出发，$op("Ind")_N^G W$ 分解为 $U$ 与余项 $X$ 的直和。]

#proof[比较 $N$ 与 $G$ 上的相对迹理想，用 Rosenberg 引理与 Mackey 公式控制余项的顶点，即得两向分解及 $W$ 的唯一性。]

若 $k$ 为 Henselian 局部环，则有限维表示 $M$ 不可分解当且仅当其自同态环为局部环，此时稳定自同态环也是局部的。Green 顶点在 $G$-共轭下唯一；若 $p$ 不整除 $op("dim")_k M$，则该顶点是 Sylow $p$-子群。Green 源，即作为 $op("Ind")_P^G V$ 的直和项出现且不可分解的 $P$-表示 $V$，总存在，并在 $N_G(P)$-共轭下唯一；Higman 迹消失定理断言 $p$ 整除 $[G : H]$ 时相对迹理想中每个自同态的线性迹为零。

若 $M$ 是某个有限置换模的 $G$-等变线性收缩，则称 $M$ 为 $p$-置换模；这一类对等变收缩、子群限制、二元直积与对角张量积封闭。子模相对迹满足传递性，在 $K$-不动点上等于 $[K : H]$ 倍，并满足 Mackey 包含。在特征 $p$ 下模换位子理想有 $(a + b)^p equiv a^p + b^p$，由此定义的 $p$-换位子根在核幂零的满代数同态下保持不变，并给出单模计数定理与射影覆盖的张量分解。算术方面，完美域上的 Witt 向量环是特征零的完备离散赋值环，沿它提升射影模便得到 Brauer 的亏格零判别。几何 Satake 一侧所需的同调工具是有理局部环上的链复形、无符号映射锥与反复锥，以及由此得到的 $"Ext"$ 维数移动；在素特征的局部环中，$F$-有理性的参数理想刻画等价于每个参数生成理想紧闭，从而推出环是约化整环且整闭。

== 对角型 Nichols 代数的结构与反射

#definition[辫状向量空间][设 $K$ 为交换环，$V$ 为 $K$-模。$V$ 上的辫状结构是 $V times.o V$ 的一个 $K$-线性自同构 $c$，满足 Yang–Baxter 方程
$ (c times.o id)(id times.o c)(c times.o id) = (id times.o c)(c times.o id)(id times.o c). $
线性映射 $f : V -> W$ 称为辫状的，若 $c_W (f times.o f) = (f times.o f) c_V$。]

取基 $x_i$（$i in I$）。若 $c(x_i times.o x_j) = q_(i j)(x_j times.o x_i)$，则称辫状关于该基是对角的，$q = (q_(i j))$ 称为对角辫状矩阵，并称 $q_(i j) q_(j i)$ 为互辫状标量。两个对角辫状矩阵 $q, q'$ 称为扭曲等价，若对所有指标有 $q_(i i) = q'_(i i)$ 与 $q_(i j) q_(j i) = q'_(i j) q'_(j i)$。在线性有序的指标集上，每个扭曲等价类有唯一的上三角规范代表，即对 $i < j$ 取 $q_(i j) = 1$。当标量取自交换群时，$q$ 与 $q'$ 扭曲等价当且仅当存在反对称扭曲 $tau$（$tau_(i i) = 1$，$tau_(i j) tau_(j i) = 1$）使 $q'_(i j) = tau_(i j) q_(i j)$，且这样的 $tau$ 唯一。广义 Dynkin 图以 $I$ 为顶点，$i != j$ 相邻当且仅当 $q_(i j) q_(j i) != 1$。

记 $T = K chevron.l x_i | i in I chevron.r$ 为自由结合代数。

#lemma[辫状斜导子][对每个 $k in I$，存在唯一的 $K$-线性映射 $partial_k : T -> T$ 满足 $partial_k (x_a) = delta_(k a)$ 与辫状 Leibniz 法则
$ partial_k (u v) = partial_k (u) v + sigma_k (u) partial_k (v), quad sigma_k (x_a) = q_(k a) x_a. $
在字上它是删去一个 $x_k$ 并乘以前缀辫状积的求和，特别地 $partial_i (x_i^n) = [n]_(q_(i i)) x_i^(n-1)$。对字 $w = k_1 ... k_m$ 令 $partial_w = partial_(k_1) ... partial_(k_m)$，则 $partial_(v w) = partial_v partial_w$，且 $partial_w$ 把 $n$ 次齐次部分映入 $n - m$ 次齐次部分，在 $n < m$ 时为零。]

#proof[在生成元上取定 $partial_k (x_a) = delta_(k a)$，再由 Leibniz 法则递推即可；唯一性来自 $T$ 由生成元生成。字上的公式与 $q$-整数公式由归纳法得出。]

#definition[Nichols 代数][设 $epsilon : T -> K$ 为余单位。Woronowicz–Kharchenko 根定义为
$ cal(I)(q) = lr(\{ u in T | epsilon (partial_w u) = 0 "对所有字" w \}). $
它是 $T$ 的齐次双边理想，且与次数不超过 $1$ 的部分不相交。商代数 $cal(B)(q) = T / cal(I)(q)$ 称为 $q$ 的 Nichols 代数。]

$cal(B)(q)$ 继承 $bb(N)$-分次，其中 $cal(B)^0(q) tilde.eq K$，$cal(B)^1(q) tilde.eq T^1$，次数 $1$ 的生成元线性无关。根是极大的：任何含于 $ker epsilon$ 且在所有 $partial_k$ 下不变的子模都含于 $cal(I)(q)$。任何零化 $cal(I)(q)$ 的代数同态 $T -> A$ 唯一地下降为 $cal(B)(q) -> A$，而 $epsilon$ 下降为 $cal(B)(q)$ 的余单位。此外，$x_i^n in cal(I)(q)$ 当且仅当 $q$-阶乘 $[n]_(q_(i i))!$ 在 $K$ 中为零，所有 $partial_k$ 的核的交恰为 $cal(B)^0(q)$。

辫状伴随算子 $op("ad")_c (x_i)(u) = x_i u - sigma_i (u) x_i$ 给出根向量 $y_(i j)^((m)) = op("ad")_c (x_i)^m (x_j)$。置
$ gamma_(i j)^((m)) = [m+1]_(q_(i i)) (1 - q_(i i)^m q_(i j) q_(j i)), quad Gamma_(i j)^((m)) = product_(s=0)^m gamma_(i j)^((s)). $

#theorem[量子 Serre 判据][设 $i != j$。则 $y_(i j)^((m+1)) in cal(I)(q)$ 当且仅当 $Gamma_(i j)^((m)) = 0$；等价地，$y_(i j)^((m+1))$ 在 $cal(B)(q)$ 中为零当且仅当 $Gamma_(i j)^((m)) = 0$。]

#proof[对 $k != i$ 有 $partial_k (y_(i j)^((m))) = 0$，而 $partial_i (y_(i j)^((m+1))) = gamma_(i j)^((m)) y_(i j)^((m))$。故除字 $j i^(m+1)$ 外，$epsilon partial_w$ 的值都为零，而该字给出 $Gamma_(i j)^((m))$。]

若某个 $gamma_(i j)^((m))$ 为零，称 $q$ 在 $j$ 处沿 $i$ 可容许，并以 $m_(i j)$ 记使 $gamma_(i j)^((m)) = 0$ 的最小 $m$。辫状 Cartan 整数定义为 $c_(i j)(q) = 2$（$i = j$）与 $c_(i j)(q) = -m_(i j)$（$i != j$）。在整环上，$m_(i j) + 1$ 是使 $y_(i j)^((s))$ 在 $cal(B)(q)$ 中消失的最小 $s$。

#theorem[秩一分类][设 $K$ 为域，$I$ 为单点集，$v = q_(i i)$。以 $N(v) in bb(N) union lr(\{ infinity \})$ 记使 $[n]_v = 0$ 的最小 $n >= 2$。若 $N(v) = infinity$，则 $cal(B)(q) tilde.eq K[X]$ 且无限维；若 $N(v) = n < infinity$，则 $cal(B)(q) tilde.eq K[X] / (X^n)$，以 $1, x, ..., x^(n-1)$ 为基，维数为 $n$。]

#proof[单生成元自由代数同构于多项式代数，在整环上 $[m]_v! = 0$ 当且仅当 $n <= m$，故根恰为主理想 $(X^n)$ 或为零。]

特别地，$v = -1$ 给出 $K[X]/(X^2)$，特征 $p$ 下 $v = 1$ 给出 $K[X]/(X^p)$，而 $v$ 为 $m$ 次本原单位根时 $N(v) = m$。秩一时 $cal(B)(q)$ 有限维当且仅当 $N(v) < infinity$，且维数等于 $N(v)$。

为描述反射，需要 Cartan 概形。整数方阵 $A$ 称为广义 Cartan 矩阵，若 $A_(i i) = 2$，$i != j$ 时 $A_(i j) <= 0$，且 $A_(i j) = 0 <=> A_(j i) = 0$。Cartan 概形由室型、每个室上的广义 Cartan 矩阵以及对合的对象反射 $r_i$ 组成，并要求简单反射与室矩阵相容。其 Weyl 群胚由简单反射 $s_i^a : a -> r_i (a)$ 生成，后者是 $bb(Z)^I$ 的线性自同构；所有室共用一个矩阵的常值概形，其顶点群就是经典的 Weyl 群。广义 Weyl 根族是各室的子集族 $Delta^a subset bb(Z)^I$，不含零、对取负封闭、每个根非负或非正，并且沿简单反射相容。Heckenberger 反射由
$ cal(R)_i^((c))(q)_(j k) = q_(j k) q_(i i)^(c_j c_k) q_(i k)^(-c_j) q_(j i)^(-c_k) $
给出；它是对合的，并保持扭曲等价。

#theorem[反射定理][设 $K$ 为域，$q$ 取值于 $K^times$，$i in I$，并设 $q$ 在每个 $j$ 处沿 $i$ 可容许。令 $A_i$ 为右斜导子 $partial_i^R$ 的核，则 $A_i$ 上的截断斜多项式 Ore 扩张带有一个到反射后 Nichols 代数 $cal(B)(cal(R)_i(q))$ 的满代数同态。特别地，若 $cal(B)(q)$ 有限维，则沿任意反射字迭代所得的 Nichols 代数仍有限维。]

#proof[反射后辫状矩阵的斜导子在 Ore 扩张上实现为分次交换子与辫状差算子，于是自由代数到 Ore 扩张的生成元同态零化反射后的根，从而下降为所求满射；有限维性沿满射与截断扩张传递。]

若 $q_(i j) q_(j i) = q_(i i)^(A_(i j))$ 对所有 $i, j$ 成立，称 $q$ 为标准 Drinfeld–Jimbo 型；此时沿 $A$ 的第 $i$ 行反射所得矩阵与 $q$ 扭曲等价，沿任意反射字亦然。秩二时，辫状交换关系 $x_i x_j = q_(i j) x_j x_i$ 在 $cal(B)(q)$ 中成立当且仅当 $i, j$ 在广义 Dynkin 图中不相邻。Heckenberger 的 $12$ 次单位根秩二例给出五个两两扭曲不等价的室，其辫状 Cartan 矩阵正是相应的五室非 Cartan 概形的室矩阵；该概形的正根族在每个室恰有五个正根，例如 $Delta^0_+ = lr(\{ (1,0), (0,1), (1,1), (2,1), (3,1) \})$。

最后，一般辫状向量空间的 Nichols 代数在取定对角基时与 $cal(B)(q)$ 自然同构，有限维性也随之等价。特征零时，若非零向量 $v$ 满足 $c(v times.o v) = v times.o v$，则其 Nichols 代数无限维；秩二仿射型 $A_1^((1))$，即 $q_(00) = q_(11)$、$q_(00)^2 != 1$ 且 $q_(00)^2 q_(01) q_(10) = 1$ 时，同样无限维。

== 经典幂零轨道的分拆、Springer 对偶与符号

设 $mu$ 为 $n$ 的分拆，$mu^t$ 为其共轭分拆。若每个偶数部件出现偶数次，称 $mu$ 为正交分拆；若每个奇数部件出现偶数次，称 $mu$ 为辛分拆。这两类分拆记作 $cal(P)_1(n)$ 与 $cal(P)_(-1)(n)$，刻画 $frak("so")_N$ 与 $frak("sp")_N$ 的幂零轨道。记 $mu succ.eq nu$ 表示 $mu$ 支配 $nu$。

#definition[特殊分拆与坍缩][
若 $n$ 为奇数且 $mu, mu^t in cal(P)_1(n)$，称 $mu$ 为 $B$ 型特殊分拆；若 $n$ 为偶数且 $mu, mu^t in cal(P)_(-1)(n)$，称 $mu$ 为 $C$ 型特殊分拆。$B$ 型特殊分拆有配对判别法：$mu in cal(P)_1(n)$，且降序部件自下标 $1$ 起每相邻两项奇偶性相同。记 $mu_B$、$mu_C$ 分别为被 $mu$ 支配的 $cal(P)_1(n)$、$cal(P)_(-1)(n)$ 中最大的分拆，称为 $B$ 坍缩与 $C$ 坍缩。
]

#theorem[坍缩的支配极大性][
对任意分拆 $mu$ 有 $mu succ.eq mu_B$；若 $nu in cal(P)_1(n)$ 且 $mu succ.eq nu$，则 $mu_B succ.eq nu$。故 $mu_B$ 是被 $mu$ 支配的 $cal(P)_1(n)$ 中最大的元素，且 $mu_B = mu$ 当且仅当 $mu in cal(P)_1(n)$，$(mu_B)_B = mu_B$；$C$ 坍缩同理。
]
#proof[反复对降序部件表作最小修正，使重数不合要求的部件变为偶数重；每步只在一处把部件增减 $1$，不破坏支配关系，由归纳得极大性，唯一性与幂等性随之。]

设 $a_("even")$、$a_("odd")$ 分别为 $mu$ 的互异偶部件数与互异奇部件数。在 $C$ 型中，$cal(A)(cal(O)) = pi_1(cal(O))$ 是秩为 $a_("even")$ 的初等 $2$-群，伴随分支群 $A(cal(O))$ 是它模去由 $-I$ 生成的中心核的商，秩为 $a_("even")$ 或 $a_("even") - 1$；在 $B$ 型中二者相同，为偶权向量子群，秩为 $a_("odd") - 1$。Lusztig 典范商的秩 $q_B(nu)$、$q_C(mu)$ 由 Sommers–Wong 配对剥离给出：反复删去降序部件表中与当前奇偶性相同的相等部件对，残表长度的一半即所求秩；它可化为闭式的区间公式。

#theorem[Springer 对偶][
记 $mu^+$ 为把 $mu$ 的最大部件加 $1$ 所得的分拆，$nu^-$ 为把 $nu$ 的最小正部件减 $1$（变为 $0$ 时删去）所得的分拆。则 $S(mu) = (mu^+)_B$ 与 $S^(-1)(nu) = (nu^-)_C$ 互为逆映射，给出双射
$ cal(P)_(-1)^("sp")(2n) tilde.equiv cal(P)_1^("sp")(2n+1). $
两个方向都有逐项的闭式公式：把降序部件表补成适当长度后，每一项只由它自身及相邻项是否相等决定。
]
#proof[逐项公式给出 $S$ 与 $S^(-1)$ 的显式表达式；直接比较可知二者互逆，并且保持两类特殊分拆的条件。]

若分拆的相邻部件之差不超过 $1$，且没有奇部件（$B$ 型）或偶部件（$C$ 型）恰好出现两次，则称它为刚性分拆；$D$ 型刚性分拆是偶数个部件的无间隙正交分拆。
#proposition[典范商在 Springer 对偶下的不变性][
Springer 对偶保持刚性，并限制为刚性特殊分拆之间的双射；典范商的秩在 Springer 对偶下不变，即对 $C$ 型特殊分拆 $mu$ 有 $q_B(S(mu)) = q_C(mu)$。若 $mu$ 为 $C$ 型刚性特殊分拆，则 $q_C(mu) = a_("even")(mu)$，且 $pi_1(cal(O)) = A(cal(O)) = overline(A)(cal(O))$；正秩的 $B$ 型刚性特殊轨道同样如此。
]
#proof[逐项比较闭式公式可知 $S$ 把 $C$ 型刚性条件换成 $B$ 型刚性条件；秩的不变性由奇前缀位移引理与配对剥离的对应得到。]

若 $mu' in cal(P)(2n)$ 的前 $2k$ 个部件全为奇数而其余全为偶数，称它为分界下标 $2k$ 处的 $C$ 型预坍缩极化分拆；把第 $2k$ 项加 $1$ 得到的 $mu'^(L)$ 是分界下标 $2k+1$ 处的 $B$ 型预坍缩极化分拆。$cal(P)_1(2n+1)$ 与 $cal(P)_(-1)(2n)$ 中有类似分界结构的分拆称为 Richardson 分拆，它们都是特殊分拆。

#theorem[Richardson 极化与次数跷跷板][
每个 $C$ 型或 $B$ 型 Richardson 分拆都是某个预坍缩极化分拆的 $C$ 坍缩或 $B$ 坍缩。设 $mu'$ 为分界下标 $2k$ 处的 $C$ 型预坍缩极化分拆，则 $S((mu')_C) = (mu'^(L))_B$，故 Springer 对偶限制为两类 Richardson 分拆之间的双射。记 $I_1(mu')$、$I_0(mu'^(L))$ 为两侧坍缩中严格递减的奇部件对所对应的下标集，则
$ q_C((mu')_C) = |I_1(mu')| + |I_0(mu'^(L))|, quad 2^(|I_1(mu')|) 2^(|I_0(mu'^(L))|) = 2^(q_C((mu')_C)) = 2^(q_B((mu'^(L))_B)). $
]
#proof[坍缩在极化分拆上有显式公式：每个严格递减的奇部件对 $(mu'_(2j), mu'_(2j+1))$ 变为 $(mu'_(2j) - 1, mu'_(2j+1) + 1)$，其余各项不变；与 Springer 对偶的逐项公式比较即得相容性，秩的分裂随之给出。]

此外，若 $C$ 型特殊分拆满足 $q_C(mu) = 0$，则 $mu$ 必为 Richardson 分拆；对预坍缩极化分拆，Sommers 核总包含于相应的 Hesselink 极化稳定子。轨道的复维数可由分拆及其共轭的部件平方和算出。

最后转入符号。记 $L(j)$ 为 $mu$ 中不小于 $j$ 的部件个数，即 Young 图第 $j-1$ 列的长度，$L(j) - L(j+1)$ 等于部件 $j$ 的重数。取长度 $r$ 的降序部件表 $l$，令 $b_k = l_k + r - 1 - k$，把其中的奇数项与偶数项分别取出、各除以 $2$ 并作下标修正后递增排成两行，得到经典符号的 $alpha$ 行与 $beta$ 行；$B$ 型符号两行长度为 $(L(1)+1)/2$ 与 $(L(1)-1)/2$，$C$ 型两行等长。

#theorem[符号的逐列公式与刚性不等式][
符号可逐列相加：第 $i$ 列按 $L(i)$ 的奇偶性与类型偏移贡献一个靠右的 $1$ 块，$m$ 不小于最大部件时对 $1 <= i <= m$ 求和即得整个符号。经分部求和，它化为只含配对矩形宽度 $W(k) = floor(L(k-1)/2) - floor(L(k+1)/2)$ 与奇偶余量 $Delta(k) = L(k) mod 2$ 的闭式构件公式。无间隙的正交分拆 $nu$ 满足 $alpha_(i+1) <= beta_i$，$D$ 型正交分拆满足 $beta_(i+1) <= alpha_i$，$L(j)$ 恒为奇数的辛分拆满足 $beta_i <= alpha_i$。
]
#proof[逐列公式由位移序列的前缀奇偶计数不变量推出；对闭式公式作 Abel 分部求和即得二者一致，不等式则是各构件非负的结果。]

在部件表上加方块有相应的符号规则：给一个部件加 $2$、给一对相等的部件各加 $1$、钩形 $2 dot 1^(2m)$ 以及矩形 $(2m)^(2r)$，分别转化为在 $alpha$ 行或 $beta$ 行靠右的若干位置上增加 $1$ 或 $r$。

== 正自伴 Hopf 代数与正定函数

Zelevinsky 的正自伴 Hopf 代数把带正锥的分级整环、Mackey 理论与对称函数联系在一起。设 $P$ 为这样的代数：它由有限分级基集 $Omega_n$（$n >= 0$）、$Omega_0$ 中唯一的单位元、非负的乘法结构常数以及与之相容的余乘法组成。记 $cal(A)(P) = plus.big_(n >= 0) bb(Z) Omega_n$，并以 $e_omega$ 记 $union.big_n Omega_n$ 中的基元；元素 $x = sum_omega x_omega e_omega$ 称为正的，若所有系数 $x_omega >= 0$。

#definition[标准内积与伴随][基元 $e_omega$ 构成 $cal(A)(P)$ 的标准正交基，相应的对称正定双线性型记作 $lr(chevron.l x, y chevron.r)$。对每个 $y in cal(A)(P)$，伴随算子 $op("adj")(y)$ 由恒等式 $lr(chevron.l op("adj")(y)(x), z chevron.r) = lr(chevron.l x, y z chevron.r)$ 唯一确定。]

次数至少为 $1$ 且没有非平凡乘法分解的基元称为本原元；对本原元 $rho$，$op("adj")(e_rho)$ 是 $cal(A)(P)$ 上的导子。若 $S$ 是本原元集合的子集，称基元 $omega$ 支撑在 $S$ 上，若对每个 $rho in.not S$ 都有 $op("adj")(e_rho)(e_omega) = 0$。支撑不相交的元素具有张量型行为：若 $alpha$ 支撑在 $S$ 上而 $y$ 支撑在与 $S$ 不交的 $T$ 上，则 $op("adj")(e_alpha)(x y) = op("adj")(e_alpha)(x) y$，相应的内积亦逐因子分解；特别地，对本原元集合的任一划分，每个基元都可唯一地写成支撑分别落在两侧的基元之积。

固定一个本原元 $rho$，记 $m = deg rho$。纯 $rho$ 基元的次数都是 $m$ 的倍数，并且 $e_rho^2 = e_alpha + e_beta$ 可分裂为两个不同的纯 $rho$ 基元。选定一个有序分裂 $(alpha, beta)$ 即给出定向，由此得到两族生成元：初等生成元 $e_k(rho)$ 被 $op("adj")(e_beta)$ 零化，完全生成元 $h_k(rho)$ 被 $op("adj")(e_alpha)$ 零化，二者由这些零化条件唯一确定，并满足 $sum_(i=0)^n (-1)^i e_i(rho) h_(n-i)(rho) = delta_(n, 0)$ 与除幂移位 $op("adj")(e_a(rho))(e_c(rho)) = e_(c-a)(rho)$（$a <= c$）。把 Jacobi–Trudi 行列式 $J_D(f) = det(f(D_i - i + j))$ 作用于序列 $h(rho)$，便得到 Schur 元 $w_(rho, D)$。

#theorem[Schur 元的正交归一性与 Pieri 规则][Schur 元满足 $lr(chevron.l w_(rho, D_1), w_(rho, D_2) chevron.r) = delta_(D_1, D_2)$，且每个 $w_(rho, D)$ 都是某个纯 $rho$ 基元 $e_(omega_(rho, D))$，因而落在正锥中。乘法与伴随由 Pieri 规则给出：
$ e_rho w_(rho, D) = sum_(D' in cal(O)(D)) w_(rho, D'), quad op("adj")(e_rho)(w_(rho, D)) = sum_(D' in cal(I)(D)) w_(rho, D'), $
其中 $cal(O)(D)$ 与 $cal(I)(D)$ 分别是在 $D$ 的外角格处加一格、在内角格处减一格所得的 Young 图全体。此外 $op("adj")(h_k(rho))(w_(rho, D)) = 0$ 当且仅当 $D_0 < k$，而当 $k = D_0$ 时结果恰为删去顶行所得的 Schur 元。]

#proof[分裂的唯一性给出生成元链的存在唯一性；转置 Young 图使初等生成元与完全生成元互换，这一对偶性连同 Cauchy–Vandermonde 恒等式给出 Schur 元的正交归一性。Pieri 规则由 $e_rho$ 的乘法展开与伴随的移位公式逐项比较得到，行长判据则是 $op("adj")(h_k(rho))$ 在生成元上移位作用的直接推论。]

#theorem[全局张量积结构定理][对每个本原元固定一个有序分裂。参数是给本原元赋 Young 图且仅对有限多个本原元取非空图的函数 $lambda$，其次数为 $deg lambda = sum_(rho in "supp" lambda) deg rho |lambda(rho)|$。映射 $lambda |-> product_(rho in "supp" lambda) w_(rho, lambda(rho))$ 给出次数为 $n$ 的参数与 $Omega_n$ 之间的双射。]

#proof[把本原元集合逐次划分，由不相交支撑的张量分解定理将任一基元分解为纯本原元因子之积，再对每个因子应用单本原元的 Schur 基双射即可；唯一性来自支撑分解的唯一性。]

#corollary[有限一般线性群的 Zelevinsky 分类][设 $bb(F)_q$ 为有限域，$K$ 为特征零的代数闭域。抛物诱导重数使 $plus.big_(n >= 0) bb(Z) "Irr"_K("GL"_n(bb(F)_q))$ 成为正自伴 Hopf 代数，并且次数为 $n$ 的 Young 图参数与 $"GL"_n(bb(F)_q)$ 的不可约类一一对应。平凡表示类在次数 $1$ 时是本原元；在该本原元处取标准定向后，第 $k$ 个完全生成元正是次数 $k$ 的平凡表示类，而 $op("adj")(h_k)$ 零化参数 $lambda$ 当且仅当 $lambda$ 在该本原元处的 Young 图顶行长度小于 $k$，这等价于左半单位抛物子群的不变量判据。]

#proof[二块抛物子群的双陪集由标准坐标子空间的交维数分类，由此得到 Mackey–Hopf 相容恒等式；Harish-Chandra 伴随性给出内积与伴随算子，结构定理遂给出所需的分类双射。]

现在转向群上的正型函数。设 $Gamma$ 为群。函数 $phi : Gamma -> bb(C)$ 称为正型的，若对任意 $n$、$g_1, dots, g_n in Gamma$ 与 $c_1, dots, c_n in bb(C)$ 都有
$ sum_(i, j) c_i overline(c_j) phi(g_j^(-1) g_i) >= 0. $
若 $phi - psi$ 为正型，则称 $psi$ 被 $phi$ 支配。

#theorem[正型函数的刻画][对群 $Gamma$ 上的函数 $phi : Gamma -> bb(C)$，下列条件等价：$phi$ 为正型；对任意有限指标族，Toeplitz–Gram 矩阵 $lr((phi(g_i^(-1) g_j)))$ 半正定；存在复 Hilbert 空间 $H$ 上的酉表示 $pi$ 与循环向量 $xi$，使 $phi(gamma) = lr(chevron.l xi, pi(gamma) xi chevron.r)$；$phi$ 在群 $*$-代数 $bb(C)[Gamma]$ 上的线性延拓是正泛函。]

#proof[前两条等价性是 Gram 矩阵展开的定义；由正半定核的构造得到循环酉表示及其逆命题；把群代数元素写成 $a = sum_gamma c_gamma delta_gamma$ 后直接计算，即得正泛函与正型函数的对应。]

正型函数满足 Hermite 对称性 $phi(gamma^(-1)) = overline(phi(gamma))$ 与 $abs(phi(gamma)) <= "Re" phi(1)$；Gram 矩阵的半正定性还给出 Krein 增量不等式与 Bessel 型正交消失律。逐点乘积保持正型，从子群按零延拓亦然。支配关系是偏序：若 $psi$ 与 $phi$ 互相支配，则 $phi = psi$。

#definition[$G$-不变迹与特征标][设群 $G$ 通过群自同构作用于群 $Gamma$。满足 $phi(1) = 1$ 的 $G$-不变正型函数称为 $G$-不变迹，其全体记作 $"Tr"(Gamma, G)$；该集合的实极端点称为 $G$-不变特征标，记作 $"Char"(Gamma, G)$。取 $G$ 为共轭作用，便得到群迹 $"Tr"(Gamma)$ 与 Thoma 特征标 $"Char"(Gamma)$。]

$"Tr"(Gamma, G)$ 对实凸组合封闭，而 $phi in "Char"(Gamma, G)$ 当且仅当 $phi in "Tr"(Gamma, G)$ 且每个被 $phi$ 支配的 $G$-不变迹都是 $phi$ 的实数倍。每个取值于 $bb(Z)^times$ 的群同态都给出 Thoma 特征标。在群代数一侧，$phi$ 的线性延拓是态当且仅当 $phi$ 是归一化的正型函数，是迹态当且仅当 $phi in "Tr"(Gamma)$；于是迹态集合与 $"Tr"(Gamma)$ 自然双射，并诱导极端迹态与 $"Char"(Gamma)$ 的双射。

== 射影表示、量子群与箭图

设 $k$ 为交换环，$G$ 为群。归一化因子组是满足 $alpha(1,g) = alpha(g,1) = 1$ 与 $alpha(g,h) alpha(g h,l) = alpha(g,h l) alpha(h,l)$ 的映射 $alpha : G times G -> k^times$。

#definition[射影表示与扭群代数][
$G$ 在 $k$-模 $V$ 上的 $alpha$-射影表示是线性自同构族 $(rho_g)_(g in G)$，使 $rho_g rho_h = alpha(g,h) rho_(g h)$。扭群代数 $k_alpha lr([G])$ 是以 $e_g$ 为基、乘法为 $e_g e_h = alpha(g,h) e_(g h)$ 的结合代数；$rho$ 使 $V$ 成为左 $k_alpha lr([G])$-模，其子模恰是 $rho$-不变子空间。
]

线性映射 $f : V_1 -> V_2$ 满足 $f rho_1(g) = rho_2(g) f$ 时称为两个射影表示的交织映射。射影等价允许两边相差归一化标量：存在线性同构 $e$ 与归一化 $c : G -> k^times$，使 $e rho_1(g) = c(g) rho_2(g) e$；射影等价的表示在 Schur 乘子中同类，不可约性也互相传递。不可约性即不变子空间只有 $0$ 与 $V$，等价于 $V$ 是单 $k_alpha lr([G])$-模。

#lemma[射影 Schur 引理][
不可约射影表示之间的非零交织映射是同构，其自同构环为除环；若 $k$ 为代数闭域且表示有限维，则交织自同构只有标量。
]

#proof[核与像仍是不变子空间，故非零交织映射既单又满；代数闭域情形再用有限维除代数只有 $k$。]

令 $kappa_alpha(x,g) = alpha(x,g) alpha(x g, x^(-1)) alpha(x, x^(-1))^(-1)$，则 $e_x e_g e_x^(-1) = kappa_alpha(x,g) e_(x g x^(-1))$。若凡与 $g$ 交换的 $x$ 都满足 $alpha(x,g) = alpha(g,x)$，称 $g$ 为 $alpha$-正则元；共轭类的所有代表元都正则时称该共轭类正则。

#theorem[扭群代数中心的基][
设 $G$ 有限，$k$ 为整环。对每个 $alpha$-正则共轭类取代表元 $g$，则扭共轭类和 $sum_x e_x e_g e_x^(-1)$（$x$ 遍历 $G$ 对 $g$ 的中心化子的左陪集）构成中心 $Z(k_alpha lr([G]))$ 的一组 $k$-基，从而中心的秩等于 $alpha$-正则共轭类的个数。
]

#proof[和式在左陪集上为常数，故落在中心；把中心元按基元展开并比较各共轭类上的系数，即得结论。]

若 $|G|$ 在 $k$ 中可逆，Reynolds 平均 $f mapsto |G|^(-1) sum_g rho_g f rho_g^(-1)$ 保持交织性，并给出互补投影。

#theorem[扭 Maschke 定理][
设 $G$ 有限，$k$ 为域且 $|G|$ 在 $k$ 中非零。则射影表示的每个不变子空间都有不变直和补，$V$ 是半单 $k_alpha lr([G])$-模，且 $k_alpha lr([G])$ 是半单环。
]

#proof[对投影到不变子空间的线性映射作 Reynolds 平均，得到与 $rho$ 交织的幂等映射，其核即所求的补。]

特征 $2$ 中 $bb(F)_2^2$ 上的上三角剪切说明该条件不可去：不变直线没有不变补，相应的扭群代数也不是半单环。

当 $G$ 为阿贝尔群时，$omega_alpha(x,y) = alpha(x,y) alpha(y,x)^(-1)$ 是反对称双特征，其根 $R_alpha = lr(\{ g | omega_alpha(x,g) = 1 \})$ 恰由 $alpha$-正则元组成；$k_alpha lr([G])$ 交换当且仅当 $R_alpha = G$，而 $R_alpha = bot$ 时它是单环。设 $k$ 为代数闭域、$G$ 有限阿贝尔，则有限维不可约射影表示满足 $(dim_k V)^2 = lr([G : R_alpha])$，对子群的限制按 $R_alpha$ 的陪集作 Clifford 分解；有限循环群上 Schur 乘子为零。一般子群的情形由诱导表示与共轭表示处理，Frobenius 互反律与 Mackey 判别法刻画其不可约性。

量子群部分取 $q in bb(C)^times$。$U_q(frak("sl")_2)$ 的 Lusztig 辫自同构 $T_q$ 由 $E mapsto -F K$、$F mapsto -K^(-1) E$、$K mapsto K^(-1)$ 给出，并固定量子 Casimir 元；阶梯模 $L_m^epsilon$ 上相应的反射算子满足 $T_(m,epsilon)(x v) = T_q(x) T_(m,epsilon)(v)$。取 $s^2 = q$，截断的拟 $R$-矩阵与 Cartan 权配对算子复合得到泛 $R$-矩阵，再与换位复合得到辫同构 $c_(m,n)(s)$。

#theorem[辫关系与缎带平衡][
设 $q$ 为一般量子参数，$s^2 = q$。辫同构满足三重张量积上的 Yang–Baxter 关系；在 Clebsch–Gordan 分解的第 $j$ 个直和项上，双辫复合为标量 $s^(k(k+2) - m(m+2) - n(n+2))$，其中 $k = m + n - 2j$，从而缎带扭曲 $theta_m(s) = s^(m(m+2))$ 满足 $(theta_m times.o theta_n) c_(n,m) c_(m,n) = theta_k$。基本表示上 $hat(R)_1 = s c_(1,1)(s)$ 满足 $(hat(R)_1 - q)(hat(R)_1 + q^(-1)) = 0$。
]

箭图部分设 $Q$ 为箭图。完备路径代数是全体有向路上的系数函数，乘法为后因子在前的卷积，路径代数是其中有限支撑的部分。箭头理想 $frak(m)$ 的幂给出 $frak(m)$-进赋值与非阿基米德 Hausdorff 拓扑，$1 + frak(m)$ 中元素皆可逆。势是支撑在正长度有向圈上的级数，对箭头 $a$ 的循环导数 $partial_a$ 连续且在循环等价下不变；完备 Jacobian 代数是 $hat(k Q)$ 模去由所有 $partial_a W$ 生成的理想之闭包。

固定顶点模 $V = (V_i)$ 后，箭图表示等同于仿射表示空间 $op("Rep")_k(Q,V) = product_(i,j) product_(a : i -> j) op("Hom")_k(V_i, V_j)$ 的点，顶点规范群的轨道对应同构类。轨道切映射 $tau_x$ 的核是 $op("End")_Q(M_x)$，它满射当且仅当 $M_x$ 的自扩张均分裂；有限维时 $dim_k op("im") tau_x = sum_i d_i^2 - dim_k op("End")_Q(M_x)$。闭路迹在规范作用下不变。零锥由正长度闭路均取幂零算子的表示组成，有限维幂零表示的箭头 socle 非零。任意定向的 $A_(N+1)$ 型箭图无圈且 Tits 型正定，其非负整数根恰为闭区间的特征向量，故不可约表示都是区间表示。砖表示即自同构环为除环的非零表示，单表示与稳定表示都是砖。

#theorem[单表示的维数向量][
设 $k$ 为代数闭域，$Q$ 为有限箭图。维数向量 $d$ 是某个有限维单表示的维数向量，当且仅当其支撑非空且强连通，并在每个顶点满足两个 Euler 不等式；支撑为有向圈时 $d$ 在其上恒为 $1$，无圈顶点上的一维单点情形除外。
]

#proof[必要性由单表示的子表示与 Euler 配对得到；充分性先用 Burnside 稠密性把路径算子张成整个自同态代数，再经箭头收缩与单位递减变形归纳构造。]

计数多项式 $n_d(X)$ 给出有限域上幂零表示的个数，幂零表示叠的体积满足 Euler 扭曲反演恒等式 $sum_(e <= d) op("vol")(underline(C)_(d-e)) q^(-lr(chevron.l d - e, e chevron.r)) / (q)_e = delta_(d,0)$。辅助箭图把长度不超过 $d$ 的路展开为分层无圈箭图，循环 McKay 箭图强连通当且仅当权值生成 $bb(Z) slash n bb(Z)$。

== 光滑可容许表示、Satake 同构与超特征标理论

设 $G$ 为拓扑群，$k$ 为域，$rho$ 为 $G$ 在 $k$-向量空间 $V$ 上的表示。向量 $v$ 称为光滑的，若存在开子群 $U$ 逐点固定 $v$；全体光滑向量构成子表示。

#definition[光滑表示与可容许表示][
若 $V$ 的每个向量都是光滑的，则称 $rho$ 为光滑表示。若 $rho$ 光滑，且对每个紧开子群 $K$ 不变子空间 $V^K$ 都是有限维的，则称 $rho$ 可容许。
]

在局部紧非阿基米德群中，光滑向量恰为被某个紧开子群固定的向量。光滑性与可容许性在表示等价下不变。设 $k$ 的特征为零。对光滑表示与紧开子群 $K$，存在典范的 $K$-等变幂等平均算子 $e_K$，其像为 $V^K$，核为 $K$-余不变核。

#theorem[可容许性的稳定性][
设 $k$ 的特征为零。在光滑表示的短正合列 $0 -> V_1 -> V_2 -> V_3 -> 0$ 中，$V_2$ 可容许当且仅当 $V_1$ 与 $V_3$ 都可容许。光滑表示 $rho$ 的光滑对偶可容许当且仅当 $rho$ 可容许；在局部紧非阿基米德群上，$rho$ 可容许当且仅当典范求值映射 $V -> (V^*)^("sm")^("sm")$ 为双射。
]
#proof[
平均算子给出 $K$-不变向量的正合列；把光滑泛函限制到 $V^K$，则给出 $(V^K)^*$ 与对偶表示的 $K$-不变空间的同构。
]

转向约化群。紧开子群 $K$ 与其共轭的交具有有限指数，故双陪集 $K g K$ 生成的球面 Hecke 代数 $bb(T)_K$ 是含单位的结合 $R$-代数。给定 Iwasawa 分解 $G = B K$ 与在 $B inter K$ 上平凡的同态 $omega : B -> Lambda$，映射 $b x K |-> omega(b)$ 定义陪集空间上的 Iwasawa 余权。

#theorem[Satake 同构][
设 $W$ 为作用在余权格 $Lambda$ 上的 Weyl 群，$delta : Lambda -> R^times$ 为扭曲。则扭曲的 Iwasawa–Satake 变换 $bb(T)_K -> R[Lambda]$ 的像落在 Weyl 不变子代数 $R[Lambda]^W$ 中。若每个 $W$-轨道恰含一个支配权，且该变换关于支配权是三角的，则它给出 $R$-代数同构 $bb(T)_K tilde.equiv R[Lambda]^W$。
]
#proof[
把 $K g K$ 写成有限个右陪集的无交并，变换在其上的值由余权显式给出，首项对应支配权，其余项对应较小的权，故三角性给出单射。轨道和 $m_nu = sum_(mu in W dot nu) e^mu$ 构成 $R[Lambda]^W$ 的自由基，系数比较即得满射。
]

有限群的情形由若干工具支配。$m$ 阶循环群的群代数在含有 $m$ 次本原单位根的域上，经离散 Fourier 变换同构于函数代数 $bb(Z)/m bb(Z) -> k$，任意表示随之分解为生成元各特征空间之积，不可约表示均为一维。特征为零时，限制到有限指数子群保持并反映半单性，证明依赖陪集平均；不可约表示的等变自同态构成除环，代数闭域上的有限维不可约表示其等变自同态皆为标量；代数闭域上两个同维不可约矩阵表示必互相共轭。Scott 的不动点余维数不等式断言：若 $t_0 ... t_(s-1) = 1$ 生成 $G$，则 $sum_j op("codim") V^(t_j) >= op("codim") V^G + op("codim") (V^*)^G$。直和的不变空间逐分量分解；有限群酉表示的全群平均是不变子空间上的正交投影，经验平均与它的算子范数差不超过 $1$。

最后考虑有限群的超特征标理论。记 $"Irr"(G)$ 为复不可约特征标集，对 $X subset "Irr"(G)$ 令 $sigma_X = sum_(chi in X) chi(1) chi$。

#definition[超特征标理论][
超特征标理论由 $G$ 的一个划分（超类）与 $"Irr"(G)$ 的一个划分（超特征标块）组成，两者块数相同，且每个 $sigma_X$ 在每个超类上取常值。
]

#theorem[超特征标表的正交关系][
记 $norm(X)^2 = sum_(chi in X) chi(1)^2$。则
$ 1/abs(G) sum_K abs(K) sigma_X(K) overline(sigma_Y(K)) = delta_(X, Y) norm(X)^2, quad sum_X sigma_X(K) overline(sigma_X(L)) / norm(X)^2 = delta_(K, L) abs(G)/abs(K). $
特别地，超特征标线性无关并构成超类函数空间的基，经重标度后的超特征标表是酉矩阵。
]
#proof[
把不可约特征标的正交关系按块求和：不同的块不相交，故交叉项消失。列正交关系则由行正交关系与方阵的酉性得到。
]

超类与超特征标块互相决定：一个划分是某理论的超类划分当且仅当其子集和的张成是群代数的中心子代数。自同构群的子群 $H$ 同时作用于共轭类与不可约特征标，由 Brauer 置换引理两者的 $H$-轨道数相同，由此得到自同构轨道理论，其超类乘法矩阵被超特征标表同时对角化。限制、压缩与直积都是函子性的，直积的超特征标表是相应矩阵的 Kronecker 积。循环群上还有对合的 Fourier 对偶 $cal(T) |-> cal(T)^*$，它交换超类与超特征标块。

#theorem[有限循环群超特征标理论的分类][
设 $G$ 为非平凡有限循环群，$cal(T)$ 为其超特征标理论，且不同于最粗的理论。则 $cal(T)$ 是自同构轨道理论、非平凡直积理论或非平凡 $Delta$-乘积之一。
]
#proof[
对 $abs(G)$ 作强归纳。Fourier 对偶使三种构造互相封闭；关键步骤是排除素数幂层的内部间隙，证明极小超正规子群具有素数阶，再由 Hall 补准则得到 $Delta$-分解。
]

素数阶与素数幂情形分别由 Schur 与 Pöschel 定理给出。循环性不可去：$bb(Z)/4 bb(Z) times bb(Z)/4 bb(Z)$ 上的 Wielandt 棋盘理论不属于上述三类。

== 表示环的 λ-结构、有序着色注入范畴与 "SU"(2) 的表示论

#definition[预 λ-环与 Adams 运算][
设 $R$ 为交换环，并带有一族运算 $lambda^n : R -> R$（$n in bb(N)$），使得全 λ-级数
$ lambda_t(x) = sum_(n=0)^infinity lambda^n(x) t^n in R[[t]] $
满足 $lambda^0(x) = 1$、$lambda^1(x) = x$，且 $x |-> lambda_t(x)$ 是加法群同态 $(R,+) -> R[[t]]^times$。置
$ tilde(lambda)_t(x) = sum_(n=0)^infinity (-1)^n lambda^n(x) t^n $，
并令
$ Psi_t(x) = -t frac(dif, dif t) tilde(lambda)_t(x) dot tilde(lambda)_t(x)^(-1) $。
$Psi_t(x)$ 的第 $n$ 个系数称为第 $n$ 个 Adams 运算，记作 $psi^n(x)$。
]

记 $c_k(x) = (-1)^k lambda^k(x)$。Newton 递推
$ sum_(j=0)^(r-1) c_(r-1-j)(x) psi^(j+1)(x) = -r c_r(x) quad (r >= 1) $
逐次确定各个 $psi^n$；特别地，若 $lambda^k(x) = 0$ 对一切 $k >= 2$ 成立，则 $psi^n(x) = x^n$。与所有 $lambda^n$ 交换的环同态也与所有 $psi^n$ 交换。若还有 $psi^n(1) = 1$、$psi^n(x y) = psi^n(x) psi^n(y)$ 与 $psi^m(psi^n(x)) = psi^(m n)(x)$，则称 $R$ 为 Adams λ-环，此时每个 $psi^n$（$n >= 1$）是环自同态。这两条性质相互独立：在 $bb(Z)$ 上取 $lambda_t(m) = (1 + t + t^2)^m$，则 $psi^2(1) = -1$。

设 $k$ 为域，$G$ 为群或幺半群，$R_k(G)$ 为有限维表示的 Grothendieck 环。

#theorem[表示环上的 Adams 特征公式][
外幂在 $R_k(G)$ 上给出唯一的预 λ-环结构 $lambda^n([V]) = [Lambda^n V]$，并满足 Whitney 和公式
$ [Lambda^n (V plus W)] = sum_(i+j=n) [Lambda^i V] [Lambda^j W] $。
对任意 $n >= 1$ 有 $ chi(psi^n(x))(g) = chi(x)(g^n) $。若 $G$ 有限且 $k$ 的特征为零，则 $R_k(G)$ 是 Adams λ-环，并且
$ psi^(|G|)(x) = epsilon(x) dot 1 $，$ psi^(|G|+1)(x) = x $，
其中 $epsilon : R_k(G) -> bb(Z)$ 是取维数的环同态。
]

增广理想 $I_k(G) = ker epsilon$ 是素理想，$R_k(G) slash I_k(G) tilde.eq bb(Z)$，且有加法分裂 $R_k(G) tilde.eq bb(Z) times I_k(G)$。对偶给出环自同构 $[V] |-> [V^∨]$，标量扩张给出环同态 $R_k(G) -> R_(k')(G)$，它在 $G$ 有限且 $k$ 特征为零时是单射。对有限群，特征配对满足 $chevron.l x dot z, y chevron.r = chevron.l x, y dot z^* chevron.r$ 与 Frobenius 互反律；在特征为零时配对非退化且各向同性，范数为 $1$ 的元素即简单表示的类。Artin 定理断言 $|G| dot x$ 属于循环子群诱导理想，而 Brauer 定理断言在特征为零的代数闭域上初等子群诱导理想就是整个环；$V_4$ 的例子说明前者中的系数不能改为 $1$。

#definition[$"FI"_(d,o)$ 范畴][
固定 $d >= 1$。骨架范畴 $"FI"_(d,o)$ 的对象为有限序数 $[n]$，态射 $[m] -> [n]$ 是单射，并把余集分成 $d$ 个颜色类，每个颜色类上带一个线性序。拓扑 $"FI"_(d,o)$-空间是它到拓扑空间的共变函子。
]

自同态 $"Hom"([n],[n])$ 与对称群 $frak(S)_n$ 自然同构；当 $m <= n$ 时，态射等同于一个置换与一个 $n - m$ 的弱 $d$-分拆，故
$ abs("Hom"([m],[n])) = n! binom(n-m+d-1, d-1) $，
而 $n < m$ 时态射集为空。每个态射唯一地分解为一个置换与若干标准一步插入的复合，单增态射给出轨道代表。

#theorem[自由模的秩与两步正合性][
设 $R$ 为交换环。可表自由 $"FI"_(d,o)$-模 $M(n)_m = R["Hom"([n],[m])]$ 的秩为
$ op("rank")_R M(n)_m = m! binom(m-n+d-1, d-1) quad (n <= m) $。
由 $"FB"$-模诱导的自由模函子是限制到置换的遗忘函子的左伴随。在自由模上，一步插入映射的核恰由两个位置、两种颜色的两步插入关系生成。
]

拓扑 $"FI"_(d,o)$-空间的奇异同调给出 $"FI"_(d,o)$-模。在 Noetherian 环上，有限表示的模的表示在如下意义下与选取无关：若 $W'$ 有限生成且自由模 $M(W') arrow.r.twohead U$ 逐次数满，则其核也有限生成。若插入映射在相应商上的核在所有充分大的次数上消失，则表示的核在有界次数内生成；反之，若这些核在任意大的次数上非零，则 $U$ 不可能是有限表示的。

设 $chi_d$ 为 $"SU"(2)$ 在 $"Sym"^d(bb(C)^2)$ 上的特征标。每个 $chi_d$ 取实值且自伴，并且 $chi_d(g) = U_d(tr(g)/2)$，其中 $U_d$ 是第二类 Chebyshev 多项式。族 $(chi_d)_(d in bb(N))$ 在连续函数空间中线性无关，多项式求值给出 $*$-子代数同构 $bb(C)[X] tilde.eq cal(R)_"cl"("SU"(2))$。

#theorem[Clebsch–Gordan 分解与选择定则][
对任意 $m, n in bb(N)$ 有
$ chi_m dot chi_n = sum_(k=0)^(min(m,n)) chi_(m+n-2k) $。
Haar 积分 $integral_("SU"(2)) chi_a chi_b overline(chi_c) dif mu$ 在 $(a,b,c)$ 满足三角不等式且 $a+b+c$ 为偶数时等于 $1$，否则等于 $0$；去掉共轭的对称形式同样成立。有限维连续表示由其特征标唯一确定。
]

$d$ 次对称幂的 Frobenius–Schur 指标是 $(-1)^d$；一般地，有限维连续不可约表示的指标为 $(-1)^(dim V - 1)$，故只有实型与辛型，没有复型。不变双线性型空间恒为一维，$d$ 偶时对称，$d$ 奇时交错。归一化矩阵系数给出 $L^2("SU"(2))$ 的 Peter–Weyl 基，而 $(chi_d)$ 是类函数空间的一组 Hilbert 基。迹映射把 Haar 测度变为半圆密度：
$ integral_("SU"(2)) F(Re tr g) dif mu(g) = frac(1, 2 pi) integral_(-2)^2 F(t) sqrt(4 - t^2) dif t $。
第二类 Chebyshev 多项式关于该密度正交归一。进一步有
$ (tr g)^n = sum_(k=0)^(floor(n/2)) b(n,k) chi_(n-2k)(g) $，
其中 $b(n,k) = binom(n,k) - binom(n,k-1)$ 是选票重数，这一分解在表示层面同样成立；偶数阶迹矩是 Catalan 数，奇数阶迹矩为零。

在复内积空间上，Hermitian $frak("sl")_2$ 表示的 Casimir 算子自伴且半正定，并与 $S_z$ 交换；联合特征空间两两正交且张成全空间，阶梯算子给出相邻扇区之间的归一化等距同构。双玻色子实现 $K_+ = a b^dagger$、$K_- = a^dagger b$、$K_3 = (1/2)(b^dagger b - a^dagger a)$ 满足 $[K_+, K_-] = 2 K_3$，其 Casimir 取值 $(n/2)(n/2+1)$，相应的自旋相干态均为单位向量。$"SU"(2)$ 的每个元素都可写成 $"ZXZ"$、$"XZX"$、$"ZYZ"$ 或 $"XYX"$ 型欧拉分解，四因子 $"XZXZ"$ 分解以及任意 $N >= 2$ 层交替 $"XZ"$ 乘积亦然。共轭作用给出二叶覆叠 $"SU"(2) -> "SO"(3)$，其核为 $plus.minus 1$；$"Sym"^d$ 的核在 $d$ 奇时平凡，在 $d$ 为正偶数时恰为该核，因而降到 $"SO"(3)$ 的 $2 ell + 1$ 维球表示不可约、互不同构，并穷尽 $"SO"(3)$ 的有限维连续不可约表示。有限子群按 Klein 的 ADE 分类，即循环群、二面体群以及四面体、八面体、二十面体群的二叶覆叠，其 McKay 箭图对应扩张 Dynkin 图 $tilde(A)_(q-1)$、$tilde(D)_(q+2)$、$tilde(E)_6$、$tilde(E)_7$ 与 $tilde(E)_8$。

== Schur 超代数与倾斜突变

设 $alpha$ 为有限线性有序指标集，带奇偶标记 $p : alpha -> bb(Z)/2bb(Z)$，$R$ 为交换环，$r in bb(N)$。记 $Sigma_r$ 为 $r$ 个字母的对称群，$alpha^r$ 的元素称为多重指标。

#definition[钩权与权空间截断][
序列 $w : bb(N) -> bb(N)$ 称为分拆序列，若它反单调且最终为零；分拆序列称为 $(m mid n)$-钩权，若 $w(m) <= n$；若它含有 $m times n$ 矩形，即对一切 $i < m$ 有 $n <= w(i)$，则称为矩形钩权。对反单调序列，矩形包含性等价于 $1 <= m => n <= w(m-1)$。在权格 $bb(Z)^(m+n)$ 上，Berezinian 权为 $beta_(m,n) = (1^m mid (-1)^n)$，奇根和权为 $2 rho_1 = (n^m mid (-m)^n)$，二者的坐标和分别为 $m-n$ 与 $0$；相应的平移为 $w |-> w + k beta_(m,n)$ 与 $w |-> w + k 2 rho_1$。权 $mu$ 称为多项式的，若它逐点非负。给定 $R$-模 $M$ 的权空间族 $(W_mu)$ 与权上的谓词 $P$，令 $P$-截断为 $tau_P(W) = sum_(P(mu)) W_mu$，多项式截断为 $tau_(>= 0)(W)$。沿 $delta$ 平移权空间族后再截断，等于对原族沿谓词 $mu |-> P(mu + delta)$ 截断。
]

若 $w$ 含有 $m times n$ 矩形，则当 $k <= n$ 时 $w - k beta_(m,n)$ 是多项式权，$w - 2 rho_1$ 也是多项式权。若权空间族张成 $M$，且每个非零权空间都被某个多项式权逐点控制，则 $tau_(>= 0)(W) = M$。

#definition[Schur 超代数][
双多重指标 $(i, j) in alpha^r times alpha^r$ 称为无奇平方，若不存在 $a != b$ 使 $i(a) = i(b)$、$j(a) = j(b)$ 且 $|i(a)| + |j(a)| = 1$。$Sigma_r$ 同时重排两个指标的坐标，无奇平方的轨道全体记作 $cal(O)_("osf")(alpha, r)$。$r$ 次矩阵超余代数 $A(alpha, r)_R$ 是以 $cal(O)_("osf")$ 为基的自由 $R$-模，余单位在对角轨道上取 $1$；它按轨道奇偶性分解为偶部与奇部的直和，余单位在奇部上为零。其卷积对偶 $S(alpha, r)_R = op("Hom")_R (A(alpha, r)_R, R)$ 称为 $r$ 次 Schur 超代数。
]

对多重指标 $j$ 与 $pi in Sigma_r$，令 $s(j, pi)$ 为满足 $a < b$、$pi(b) < pi(a)$ 且 $j(pi(a))$、$j(pi(b))$ 均为奇的位置对的个数，并置 $epsilon(j, pi) = (-1)^(s(j, pi))$。于是 $epsilon(j, sigma tau) = epsilon(j, sigma) epsilon(j compose sigma, tau)$，即 $epsilon$ 是对称群上的 $1$-上闭链；全偶时它恒为 $1$，全奇时它退化为符号特征，支撑在偶位置上的置换也给出符号 $1$。以将 $(i, j)$ 排成字典序的稳定排序置换 $tau_(i,j)$ 定义正规序定向符号 $eta(i, j) = epsilon((i, j), tau_(i,j))$ 及带符号坐标单项式 $chi_(i,j) = eta(i,j) bar(chi)_(i,j)$。余乘 $Delta$ 由 Koszul 辫符号 $zeta(i, k, j) in lr(\{ plus.minus 1 \})$ 给出，它使 $A(alpha, r)_R$ 成为余结合且带余单位的余代数，并保持 $bb(Z)/2bb(Z)$ 分次。

#theorem[卷积乘法][
对 $phi, psi in S(alpha, r)_R$，
$ (phi * psi)(chi_(i,j)) = sum_k zeta(i, k, j) phi(chi_(i,k)) psi(chi_(k,j)) $
卷积单位在带符号单项式上取 Kronecker 值，且乘法保持分次。相应地，对偶基元素 $xi_(i,j)$ 的乘积按无奇平方轨道的代表元展开，其结构常数由定向符号与 Koszul 配对符号给出。
]

#theorem[张量空间表示与 Schur–Sergeev 对偶][
设 $V = R^alpha$，$V^(times.o r)$ 为 $r$ 重张量幂，$v_i$ 为其标准基。带符号矩阵单位 $e_(i,j) in op("End")_R (V^(times.o r))$ 满足 $e_(i,j) e_(k,l) = delta_(j,k) alpha(epsilon_i + epsilon_j, epsilon_k + epsilon_l) e_(i,l)$，其中 $alpha(epsilon, delta) = product_(a < b) (-1)^(epsilon_b delta_a)$。于是有代数同态 $rho_r : S(alpha, r)_R -> op("End")_R (V^(times.o r))$，它把 $xi_(i,j)$ 送到与 $(i,j)$ 同轨道的矩阵单位按定向符号的线性组合；该表示是忠实的。若 $2$ 在 $R$ 中可逆，则 $rho_r$ 的像恰为带符号置换算子所生成子代数的中心化子；若 $r <= |alpha|$，则 $R[Sigma_r]^op$ 在 $V^(times.o r)$ 上的带符号表示是单射，其像为中心化子 $rho_r(S(alpha, r)_R)$。
]

#definition[加性闭包、预倾斜与极小逼近][
设 $cal(C)$ 为带 $bb(Z)$-平移的预加性范畴，具有有限双积。对象 $Q$ 的加性闭包 $"Add"(Q)$ 是包含 $Q$ 且对有限双积与同构封闭的最小全子范畴，它对生成元单调，并沿全忠实加性函子保持与反映。对象 $T$ 称为预倾斜的，若对一切 $n > 0$ 有 $op("Hom")(T, T[n]) = 0$；称为倾斜的，若它预倾斜且为经典三角生成元。二者沿与平移交换的全忠实函子保持与反映；若存在线性对偶 $op("Hom")(U,V) tilde.eq op("Hom")(V,U)^*$，则按反方向态射消失定义的预倾斜与倾斜概念与上述定义重合。态射 $f$ 称为左极小的，若满足 $g f = f$ 的自态射 $g$ 必为同构；右极小同理。给定对象性质 $cal(P)$，左极小 $cal(P)$-逼近在所逼近对象之下唯一到典范同构，右极小逼近在对偶方向上唯一。
]

由 Fitting 引理，在幂等完备的 $R$-线性范畴中（$R$ 为交换 Artin 环），若 $op("End")(X)$ 有限生成，则 $X$ 不可分解当且仅当 $op("End")(X)$ 是局部环。在同伦范畴 $K(cal(C))$ 中，集中在 $-1$、$0$ 次的二项复形 $P_1 -> P_0$ 同构于对应态射的映射锥，其平移态射群为
$ op("Hom")(P, Q[-1]) tilde.eq lr(\{ u : P_0 -> Q_1 | d_P u = 0, u d_Q = 0 \}) $
与
$ op("Hom")(P, Q[1]) tilde.eq (P_1 -> Q_0) slash lr(\{ f_1 d_Q + d_P f_0 \}) $
而当 $n >= 2$ 时消失。因此二项复形预倾斜当且仅当其到自身的一次平移的态射全为零。

#theorem[Aihara–Iyama 倾斜突变][
设 $cal(C)$ 为具有限双积的预三角范畴，$X plus.o Q$ 预倾斜，$Q' in "Add"(Q)$，而 $X -> Q'$ 是左极小 $"Add"(Q)$-逼近。则 $X -> Q' -> Y -> X[1]$ 的第三项 $Y$ 仍预倾斜；若 $X in.not "Add"(Q)$，则 $Y in.not "Add"(Q)$，特别地 $Y$ 非零；若 $cal(C)$ 为三角范畴且 $X plus.o Q$ 倾斜，则 $Y$ 亦倾斜。对偶地，由右极小逼近 $Q' -> X$ 得到的右突变 $Y'$ 满足相应的结论，且当 $op("End")(X)$ 为局部环时 $op("End")(Y')$ 也是局部环。取 $f : P_0 -> Q'$ 为左极小 $"Add"(Q)$-逼近，则二项复形 $[P_1 -> P_0]$ 与 $Q[0]$ 的双积在 $K(cal(C))$ 中预倾斜，而前者本身不属于 $"Add"(Q[0])$。
]

最后，有界同伦范畴 $K^b(cal(C))$ 是代数三角范畴：其逐项分裂的正合结构是 Frobenius 的，投射-内射对象恰为可缩复形，由此得到 Frobenius 增强与八面体公理。代数性沿三角等价与同构封闭的三角全子范畴遗传，因而 $K^b("proj"-A)$ 与 $K^b("Add"(M))$ 都是代数三角范畴。

== 对称群的表示：Specht 模、Garnir 呈现与 Plancherel 测度

设 $n$ 为自然数，$S_n$ 为 $n$ 个字母上的对称群。对分拆 $lambda tack.r n$，记 $D(lambda)$ 为其 Young 图，$lambda^t$ 为共轭分拆，$f^lambda$ 为形状 $D(lambda)$ 的标准 Young 表个数，$chi^lambda$ 为 Specht 特征标。把 $1, dots, n$ 填入 $D(lambda)$ 的格子得到 $lambda$-表，各列自上而下递增的表称为列严格表。设 $R$ 为交换环，以全体 $lambda$-表为基的自由 $R$-模模去关系 $[t] + [(x y) t]$（$x != y$ 位于 $t$ 的同一列）所得的商模 $M^lambda_R$ 称为列牌空间，其元素 $[t]$ 称为列牌，$S_n$ 以重标号作用于其上。列牌空间由列严格表自由生成：$[t] mapsto op("sgn")(sigma_t) t$ 是线性同构，其中 $sigma_t$ 把 $t$ 的各列排成递增，故在域上其维数等于列严格表的个数。

#definition[Garnir 关系][记 $lambda_c$ 为第 $c$ 列的长度。给定相邻两列 $c, c+1$ 与 $1 <= k <= lambda_(c+1)$，Fulton 的 Garnir 元为
$ g^t_(c,k) = [t] - sum_(I) [sigma_I t], $
其中 $I$ 取遍第 $c$ 列中 $k$ 个格子的集合，$sigma_I$ 交换 $I$ 与第 $c+1$ 列最上面的 $k$ 个格子并保持竖直次序。由所有 Garnir 元生成的子模记为 $G^lambda_R$，只由 $k = 1$ 的 Garnir 元生成的子模记为 $G^(lambda, "min")_R$；二者都是 $S_n$-子表示。]

#theorem[Garnir 呈现][设 $k$ 为特征零的域，$Psi : M^lambda_k arrow.r.twohead S^lambda_k$ 为把列牌 $[t]$ 送到多牌 $e_t$ 的典范满射。则
$ ker Psi = G^(lambda, "min")_k = G^lambda_k, quad M^lambda_k / G^lambda_k tilde.eq S^lambda_k. $]

#proof[列置换把 $[t]$ 变为带符号的同一列牌，故 Garnir 元属于 $Psi$ 的核。反过来对 $k$ 归纳，把 $k$ 个格子的交换拆成极小交换的组合，即得每个 Garnir 元属于 $G^(lambda, "min")_k$，而核中任意关系由列关系与 Garnir 元生成。]

在特征为零或 $d < op("char")(F)$ 的域 $F$ 上，$d!$ 可逆，群代数 $F[S_d]$ 半单。

#theorem[Specht 块中心幂等元][对每个 $lambda tack.r d$，令
$ e_lambda = f^lambda / d! sum_(sigma in S_d) chi^lambda(sigma) sigma in F[S_d]. $
则 $e_lambda in Z(F[S_d])$，$e_lambda^2 = e_lambda$，当 $lambda != mu$ 时 $e_lambda e_mu = 0$，且 $sum_(lambda tack.r d) e_lambda = 1$。它在 $S^lambda$ 上作用为恒等，在其余 Specht 模上为零。]

#proof[展开乘积并用不可约特征标的正交关系，即得幂等性与正交性，完备性则由特征标表的完备性给出。由此推出 Specht 模在 $F$ 上不可约且自同态空间一维，不同分拆给出互不等价的表示，每个不可约表示恰为某个 Specht 模。]

对任意表示 $rho$，$rho(e_lambda)$ 的像 $V_lambda$ 是 $lambda$-同型分量，$V$ 分解为各 $V_lambda$ 的直和，且 $dim_F V_lambda = m_lambda dim_F S^lambda$，其中 $m_lambda = dim_F op("Hom")_(F[S_d])(S^lambda, V)$ 是重数。正则表示中 $S^lambda$ 的重数为 $f^lambda$，其同型分量维数为 $(f^lambda)^2$；对子群 $H <= S_d$，$S^lambda$ 的不变空间维数等于它在置换表示 $F[S_d / H]$ 中的重数。

#theorem[分支、Pieri 与 Littlewood–Richardson 规则][记 $iota_n : S_n arrow.r.hook S_(n+1)$ 为固定末点的嵌入。对 $lambda tack.r n+1$，
$ chi^lambda(iota_n(sigma)) = sum_(mu tack.r n, mu subset.eq lambda) chi^mu(sigma), $
即限制到 $S_n$ 后 $S^lambda$ 是各 $S^mu$（$mu subset.eq lambda$）的无重数直和；对偶地，$S^mu$ 沿 $iota_n(S_n)$ 的诱导是各 $S^lambda$（$mu subset.eq lambda$，$lambda tack.r n+1$）的无重数直和。若 $lambda tack.r a$，$mu tack.r b$，则 $S^lambda$ 与 $S^mu$ 的外张量诱导的特征标为 $sum_(nu tack.r a+b) c^nu_(lambda mu) chi^nu$；当 $mu = (b)$ 时只有使 $D(nu) without D(lambda)$ 为水平条带的 $nu$ 出现。]

#proof[第一式由 $S_n$ 上特征标的正交关系计算重数得到，第二式是其 Frobenius 互反对偶。外诱导乘积在 Frobenius 特征映射下对应于 Schur 函数的乘积，故由 Littlewood–Richardson 规则与 Pieri 规则给出末一断言。]

作为组合推论，Young 格是微分偏序集：$mu, nu tack.r m+1$ 的共同上覆盖数比共同下覆盖数多 1，并且 $f^lambda = sum_(c in cal(C)(lambda)) f^(lambda without c)$，$(n+1) f^mu = sum_(c in cal(A)(mu)) f^(mu union c)$，其中 $cal(C)$ 与 $cal(A)$ 分别为可去角格与可添格。

#theorem[全正交性与交错群上的限制][复 Specht 表示可在实数域上实现，故每个 $chi^lambda$ 的 Frobenius–Schur 指标为 1，$S_n$ 全正交；等价地，满足 $sigma^2 = 1$ 的置换个数等于 $sum_(lambda tack.r n) f^lambda$。限制 $S^lambda$ 到交错群 $A_n$ 不可约，当且仅当 $lambda != lambda^t$ 或 $n <= 1$；若 $lambda = lambda^t$ 且 $n >= 2$，则该限制分裂为两个互不同构的不可约模，且 $f^lambda$ 为偶数。]

#proof[有理 Specht 模给出实形式，Frobenius–Schur 判据于是给出指标为 1；对合计数由特征标展开 $sum_lambda f^lambda chi^lambda(sigma)$ 等于满足 $tau^2 = sigma$ 的置换个数这一事实取 $sigma = 1$ 得到。限制情形用符号特征扭曲把 $S^lambda$ 变为 $S^(lambda^t)$，再由 Clifford 理论判断分裂。]

模表示方面，若域的特征不整除 $|alpha|$ 且 $|alpha| >= 4$，则交错群 $A_alpha$ 在 $F[alpha]$ 中的增广子表示不可约，维数为 $|alpha| - 1$。

Jucys–Murphy 元 $J_k = sum_(i < k) (i k)$ 满足 $J_(k+1) s_k = s_k J_k + 1$，其对称多项式位于群代数中心。在 Young 正交实现中，$J_k$ 在标准表 $T$ 对应的基向量上按数 $k$ 所在格子的内容 $c(T^(-1)(k))$ 作用，从而给出 Gelfand–Tsetlin 标准正交特征基；全对换之和 $sum_k J_k$ 在 $S^lambda$ 上按总内容 $kappa(lambda)$ 作用。

#corollary[钩形表示、Stanley 生成函数与 Plancherel 测度][对钩形分拆有 $dim S^((n-k, 1^k)) = binom(n-1, k)$ 与 $chi^((n-k, 1^k))((n)) = (-1)^k$，非钩形分拆在 $n$-轮换上取零；对任意交换环、$rho tack.r n$，
$ (1 - X) sum_(s=0)^(n-1) chi^((n-s, 1^s))(rho) (-X)^s = product_(q in rho) (1 - X^q), $
故标准表示的外幂满足 $and.big^k S^((n-1, 1)) tilde.eq S^((n-k, 1^k))$。又 $sum_(lambda tack.r n) (f^lambda)^2 = n!$，于是权 $mu_("Pl")(lambda) = (f^lambda)^2 / n!$ 给出 Young 图上的概率测度，而 RSK 把 $S_n$ 上的均匀分布推前为该测度。]

#proof[钩形维数是钩长公式的特例，生成函数由 Murnaghan–Nakayama 规则逐个轮换剥离得到，外幂的断言则是它的特征标推论。平方和恒等式来自群代数的半单分解；RSK 中形状为 $lambda$ 的置换恰有 $(f^lambda)^2$ 个。]

== 对称群的整系数 Specht 模、模情形与特征标估计

设 $R$ 为交换环，$mu tack.r n$，以 $D(mu)$ 记其 Young 图，$m_i(mu)$ 记 $D(mu)$ 中长度为 $i$ 的行的条数；这些重数完全确定 Young 图。置换模 $M_R^mu$ 是以 $mu$-tabloid 为基的自由 $R$-模，$frak(S)_n$ 以标准方式作用。对 $mu$-形的 Young 表 $t$，令 $C(t)$ 为保持 $t$ 的各列的置换群，并置
$ e_t = sum_(sigma in C(t)) op("sgn")(sigma) sigma dot lr(\{ t \}) . $
Specht 模 $S_R^mu$ 是由全体 $e_t$ 张成的 $R[frak(S)_n]$-子模。

#definition[标准 tabloid][] 若 $t$ 的各行自左向右递增、各列自上向下递增，则称 $e_t$ 为标准 tabloid；记 $f^mu$ 为 $mu$-形标准 Young 表的个数。

#theorem[整系数整理与标准基][] 对任意交换环 $R$，Garnir 关系及其无除法的改写给出直化算法：每个 tabloid 都是标准 tabloid 的 $R$-线性组合，而标准 tabloid 在 $R$ 上线性无关。因此它们构成 $S_R^mu$ 的 $R$-基；在满足强秩条件的环上，$S_R^mu$ 的秩为 $f^mu$。若 $R -> S$ 是环同态，则有典范的 $frak(S)_n$-等变同构 $S times.o_R S_R^mu tilde.eq S_S^mu$，它把 $1 times.o e_t$ 送到 $e_t$。

#proof[Garnir 关系的整系数形式断言：当 $X$ 的标签全落在长度不超过 $r$ 的列中且 $r < abs(X)$ 时，反对称化算子零化 $e_t$。反复使用该关系即可把任意 tabloid 直化，而 James 的引理 $b_t dot v = lr(chevron.l e_t, v chevron.r) dot e_t$ 给出线性无关性。]

#theorem[James 子模定理][] 设 $k$ 为任意特征的域。在 $M_k^mu$ 上有 $frak(S)_n$-不变的 对称双线性型，使得对每个 $t$ 成立上述 James 引理。则 $M_k^mu$ 的每个子表示 $U$ 或者包含 $S_k^mu$，或者含于 $S_k^mu$ 的正交补。特别地，$S_k^mu$ 的每个真子表示都含于根 $op("rad")(S_k^mu) = S_k^mu inter (S_k^mu)^perp$；当该根不等于 $S_k^mu$ 时，它是唯一的极大子表示，商 $D^mu = S_k^mu / op("rad")(S_k^mu)$ 是单模。特征零时 $S_k^mu$ 本身是单模。

#proof[若 $lambda$ 不支配 $mu$，则支配引理说明 $b_t$ 零化整个 $M_R^mu$。把 $U$ 中元素按标准 tabloid 展开，取其最低的非零项即可判断 $U$ 落在哪一侧。]

#theorem[模情形的单模分类][] 设 $k$ 为特征 $p$ 的域，$p$ 为素数。若 $mu$ 是 $p$-核，则 $S_k^mu$ 是单且投射的 $k[frak(S)_n]$-模。一般地，$k[frak(S)_n]$ 的单模同构类由 $p$-正则分拆（即每个部件重数小于 $p$ 的分拆）标记，Glaisher 的 $p$-进双射把 $p$-正则分拆对应到不含被 $p$ 整除的部件的分拆；相应的重数为一的结论亦成立。

#proof[取剩余域为 $k$ 的离散赋值环 $R$。若有限生成自由 $R[frak(S)_n]$-格 $L$ 的一般纤维同构于 $S_K^mu$，则 $L / frak(m)_R L$ 与 $k times.o_R L$ 同构；$p$-核的钩长乘积不被 $p$ 整除，故约化模单且投射，而 Brauer–Nesbitt 的格不变性说明合成因子重数与格的选取无关。]

对类函数 $chi$ 与方阵 $A in M_n(R)$，定义 $chi$-immanant
$ "Imm"_chi(A) = sum_(sigma in frak(S)_n) chi(sigma) product_(i=1)^n A_(sigma(i), i) ; $
它对 $chi$ 是 $R$-线性的、$n$ 次齐次的，转置把 $chi$ 换成 $sigma mapsto chi(sigma^(-1))$，而当 $chi$ 共轭不变时它对行列的同时置换不变。取 $chi = chi^mu$ 得 Specht immanant：$mu = (n)$ 时是积和式，$mu = (1^n)$ 时是行列式。取钩形分拆得第 $k$ 个钩 immanant $"Imm"_k$，Merris–Watkins 递推把 $"Imm"_k(B) + "Imm"_(k-1)(B)$ 写成对 $(k-1)$ 阶主子阵的积和式与行列式之积的交错和。

在任意交换 $bb(Q)$-代数 $K$ 上，$z_mu = frac(f^mu, n!) sum_(sigma in frak(S)_n) chi^mu(sigma) sigma$ 是 $K[frak(S)_n]$ 的中心幂等元，满足 $z_mu z_nu = delta_(mu, nu) z_mu$ 与 $sum_(mu tack.r n) z_mu = 1$，并在 $S^nu$ 上按 $delta_(mu, nu)$ 作用。取 $N = (r-1)(c-1)+1$，则每个 $mu tack.r N$ 的首列长度不小于 $r$ 或首行长度不小于 $c$，于是 $1$ 被分解为两个相应的中心幂等元之和。

以 Young 图为基的有限支集函数 $P = sum_rho P_rho e_rho$ 称为特征多项式，它在置换 $sigma$ 处的取值由循环型 Young 图给出。Macdonald 的转移系数 $F^lambda_rho$ 在 $abs(rho) > abs(lambda)$ 时为零，于是 $P_lambda = sum_(abs(rho) <= abs(lambda)) F^lambda_rho e_rho$ 的加权次数恰为 $abs(lambda)$；相应的单变量维数多项式 $g_lambda(X) = sum_b F^lambda_((1^b)) binom(X, b)$ 的次数恰为 $abs(lambda)$，首项系数为 $f^lambda / abs(lambda)!$。

群代数中 $J_k = sum_(i < k) (i thin k)$ 两两交换。令 $T_n = sum_(u < v) (u thin v)$，则 $T_n$ 在 $S^lambda$ 上按总含量 $c(lambda) = sum_((i, j) in D(lambda)) (j - i)$ 数量作用，Frobenius 的换位公式为 $frac(chi^lambda((u thin v)), f^lambda) = frac(c(lambda), binom(n, 2))$。

#theorem[Roichman 特征标比值界][] 记 $tilde(chi)^mu(sigma) = chi^mu(sigma) / chi^mu(1)$。存在与 $n$ 无关的常数 $c > 0$ 与 $q in (0,1)$，使得对一切 $n >= 5$、$mu tack.r n$ 与 $sigma in frak(S)_n$，$abs(tilde(chi)^mu(sigma))$ 有一个随 $sigma$ 的支撑大小指数衰减的上界。

#proof[把 $sigma$ 的非平凡循环长度排成序列，对 $mu$ 的大小作强归纳。Murnaghan–Nakayama 规则把 $abs(chi^mu(sigma))$ 控制在迭代 rim-hook 权重之下；主体区域用角概率的矩形上界与双角单调性得到单步衰减，边缘区域用 abacus 的分裂不等式，有限范围则直接验证。]

结合 Giambelli 行列式与钩特征标的 1-盒、2-盒 Murnaghan–Nakayama 分支，Larsen–Shalev 的错排界断言：对任意 $epsilon > 0$，存在 $N$ 使 $n >= N$ 时对一切 $mu tack.r n$ 与错排 $sigma$ 有 $abs(chi^mu(sigma)) <= chi^mu(1)^(1/2 + epsilon)$。

#theorem[Plethysm 的 Schur 展开与 Hermite 互反][] 对任意交换半环上的有限字母表，
$ h_d[h_k] = sum_(lambda tack.r d k) p_lambda^(d, k) s_lambda , $
其中 $p_lambda^(d, k)$ 是 $op("Sym")^d(op("Sym")^k(bb(C)^n))$ 中 Weyl 模 $bb(S)^lambda(bb(C)^n)$ 的重数，当 $n$ 不小于 $lambda$ 的行数时与 $n$ 无关。若 $mu$ 至多两行，则 $p_mu^(d, k) = p_mu^(k, d)$，且 $p_mu^(a, b) = g_((b^a), (b^a), mu)$。

#proof[在 $bb(Z)$ 上把 $h_d[h_k]$ 乘以交错式 $a_delta$，用 Jacobi 双交错式提取系数即得整数系数 $p_lambda^(d, k)$；它与重数的等同来自对角环面特征与完全可约性。两行情形由盒图的双射与 Cayley–Sylvester 公式给出，Hermite 互反则是两变量恒等式 $h_d[h_k](X_0, X_1) = h_k[h_d](X_0, X_1)$ 的表示论形式。]

以 $p_r(a, b)$ 记含于 $a times b$ 矩形中的 $r$ 个方格的 Young 图个数，Vallejo–Macdonald 公式给出 $g_((b^a), (b^a), (a b - r, r)) = p_r(a, b) - p_(r-1)(a, b)$，而 Sylvester 的单峰性断言当 $2 r <= a b$ 时 $p_(r-1)(a, b) <= p_r(a, b)$。若 $mu$ 的各部件互异，则对角收缩 $S^mu times.o S^mu -> M^mu$ 在 $bb(Q)$ 上满射并可等变分裂，因而当 $nu$ 支配 $mu$ 时 $g_(mu, mu, nu) > 0$。

最后看几个具体情形。全删置换模 $V_m(K) = U_m(K) / (U_m(K) inter D_m(K))$ 在 $m >= 3$ 时对任意域 $K$ 不可约；当 $m >= 5$ 时，$rho(sigma) - upright("id")$ 的秩为 $1$ 当且仅当 $sigma$ 是换位。$frak(S)_3$ 的中心幂等元有显式公式 $z_((3)) = frac(1, 6) sum_sigma sigma$、$z_((1,1,1)) = frac(1, 6) sum_sigma op("sgn")(sigma) sigma$ 与 $z_((2,1)) = 1 - frac(1, 3)(1 + c + c^(-1))$，故特征零的表示分解为平凡、符号与标准等型分量之直和。随机换位游走的 Diaconis–Shahshahani 上界由 Plancherel 界的中心形式与 Fourier 乘子 $theta(lambda) = frac(n + 2 c(lambda), n^2)$ 的谱隙估计给出；而 $n = 4$ 时 $mu = (2, 2)$ 在双换位处取到比值 $1$，说明 Roichman 界中的 $n >= 5$ 不能减弱。

== 张量表示与 $tau$-倾斜理论

设 $R$ 为交换环，$G$ 为幺半群；$G$ 在 $R$-模 $M$ 上的线性表示是一个幺半群同态 $rho : G -> op("End")_R (M)$。若 $rho$、$sigma$ 分别是 $G$、$H$ 在 $M$、$N$ 上的表示，则它们的外张量积是 $G times H$ 在 $M times.o_R N$ 上的表示，由 $(g, h) dot (m times.o n) = rho(g)(m) times.o sigma(h)(n)$ 给出；沿乘积同态拉回仍得外张量积，沿对角同态拉回则得同一群上的张量积。对表示族 $(rho_i)_(i in iota)$，指标外张量积是直积 $product_(i in iota) G_i$ 在诸 $M_i$ 的指标张量积上的表示；沿对角同态拉回即得指标张量积，各因子相同时即得张量幂。这些构造对同构、重排指标及因子合并都给出典范的等变同构，并构成函子。

#definition[对称与反对称张量][设 $rho$ 是 $G$ 在 $M$ 上的表示。翻转 $m times.o m' mapsto m' times.o m$ 是张量平方上的等变对合，其 $+1$ 特征子模与 $-1$ 特征子模分别给出对称子表示与反对称子表示。]

当 $2$ 在 $R$ 中可逆时，二者互补，张量平方等变地分解为对称平方与外平方的直和；$2 = 0$ 时二者重合。特征 $2$ 时这一分解失效：二元群在 $bb(F)_2^2$ 上交换坐标的表示，其张量平方的不变子空间维数为 $2$，对称平方与外平方之直和的不变子空间维数为 $3$；二者维数与特征标相同，却不等价。

表示半单当且仅当它在 $op("End")_k (M)$ 中的像代数半单；该判据沿域扩张下降，并在底域完美时上升。

#theorem[Chevalley 张量积定理][设 $k$ 为特征零的域，$G$ 为群。有限维半单表示的有限指标张量积仍半单；特别地，半单表示的张量幂与不可约表示的外幂均半单。]
#proof[代数闭域上，表示的代数包络给出 $G$ 在一般线性群中的 Zariski 闭包，特征零时相应的有限型仿射代数群线性约化，故其有限维表示完全可约；再由半单性沿域扩张的升降化归到代数闭域。]

该假设不可去：$bb(F)_2$ 上三元对称群的二维不可约标准表示的张量平方并不半单。

#lemma[特征标的乘积公式][设 $k$ 为域。指标张量积在 $g$ 处的特征标是各因子在 $g$ 处特征标之积，外张量积的特征标是 $rho$、$sigma$ 分别在 $g$、$h$ 处特征标之积；$d$ 次张量幂的维数是原表示维数的 $d$ 次幂。]

置换 wreath 积的张量表示与有限指数子群的张量诱导表示，其特征标都按循环分解为乘积：遍取生成元的各轨道，把 $rho$ 的特征标取在沿轨道绕行一周所得的循环字上。单位元处，后者为维数的指数次幂。

投射性同样沿张量积封闭：群代数投射表示与任意表示的张量积仍投射；相对投射性亦然，分别对 $H$、$K$ 相对投射的两个因子之积同时对二者相对投射。模 $2$ 时二元群的正则表示与平凡表示之积相对投射，平凡表示的张量平方却不是。

以下设 $Lambda$ 为域 $k$ 上的有限维代数，$tau$ 为 Auslander–Reiten 平移，并讨论有限维左 $Lambda$-模。记 $|M|$ 为 $M$ 的不可分解直和项的同构类个数；每个不可分解模在其中重数至多为一时，称 $M$ 为基本的。$op("Fac")(M)$ 指 $M$ 的有限直和的有限维商模所成的类；挠类称为函子有限的，若它等于某个 $op("Fac")(M)$。非零模称为砖块，若其每个非零自同态都是同构，此时自同态环是除环；单模都是砖块。称 $M$ 为 $tau$-刚性的，若 $op("Hom")_Lambda (M, tau M) = 0$。若 $P$ 投射、$M$ 是 $tau$-刚性的且 $op("Hom")_Lambda (P, M) = 0$，则称 $(M, P)$ 为 $tau$-刚性对；当 $|M| + |P| = |Lambda|$ 时称为 $tau$-倾斜对，两个分量都基本时称为基本 $tau$-倾斜对；记 $X^perp$、${}^perp X$ 为与 $X$ 正交的两类有限维模。

#theorem[Adachi–Iyama–Reiten 双射][基本 $tau$-倾斜对的同构类与函子有限挠类一一对应，对应为 $(M, P) mapsto op("Fac")(M)$；其中的 Ext-投射对象恰为 $M$ 的不可分解直和项的有限直和。]
#proof[满射性由不可分解投射模的极小左逼近给出，并在忠实商代数 $Lambda slash op("ann")_Lambda (U)$ 上控制余核个数。单射性来自 $tau$-刚性对各不可分解直和项的 $delta$-向量的 $bb(Z)$-线性无关性，由此也得到 $|M| + |P| <= |Lambda|$ 以及基本 $tau$-倾斜对中投射部分的唯一性。]

#corollary[区间定理][对 $tau$-刚性对 $(U, Q)$，${}^perp (tau U) inter Q^perp$ 是函子有限挠类。对基本 $tau$-刚性对 $(U, Q)$ 与基本 $tau$-倾斜对 $(M, P)$，有 $op("Fac")(U) subset.eq op("Fac")(M) subset.eq {}^perp (tau U) inter Q^perp$ 当且仅当 $(U, Q)$ 是 $(M, P)$ 的直和对；特别地 $op("Fac")(M) = {}^perp (tau M) inter P^perp$。]

#theorem[砖块–$tau$-刚性对应与 $tau$-倾斜有限性][对有限维不可分解 $tau$-刚性模 $N$，根商 $N slash op("rad")_(op("End")(N)) N$ 是唯一生成 $op("Fac")(N)$ 的砖块，且每个左有限砖块都这样得到。于是三条等价：$Lambda$ 是 $tau$-倾斜有限的；砖块的同构类只有有限多个；有限维挠类只有有限多个。]

$bb(Q)$ 上的对偶数代数是 $tau$-倾斜有限的；Kronecker 代数有无穷多互不同构的砖块，故不是。

最后，$tau$-倾斜对的挠类可由 $delta$-向量刻画：设 $S_1, dots, S_n$ 为全部单模，$delta$ 为基本 $tau$-倾斜对中 $M$ 的 $delta$-向量，则 $op("Fac")(M)$ 恰由这样的模 $N$ 组成，其每个有限维商 $X$ 都使 $delta$ 与 $X$ 的维数向量按权配对非负；权取各单模自同态代数的维数，代数闭域上均为 $1$。

== 倾斜对象、挠类有限性与对称群上的单调游走

#definition[Ext-正交类、生成类与倾斜对象][
设 $cal(C)$ 为阿贝尔范畴，$cal(P)$ 为其对象性质，$n$ 为自然数。$cal(P)$ 的 $n$ 次右 $"Ext"$-正交类 $cal(P)^(perp_n)$ 由所有满足以下条件的对象 $Y$ 组成：对每个满足 $cal(P)$ 的对象 $X$ 都有 $"Ext"^n(X,Y)=0$。要求该式对一切正次数同时成立，得到正次数右正交类 $cal(P)^(perp_(>0))$。左正交类以及单对象类 $T^(perp_n)$、$T^(perp_(>0))$ 的定义对称。

对象 $T$ 称为自正交的，若对一切 $k>=1$ 有 $"Ext"^k(T,T)=0$。若 $T$ 的投射维数不超过 $d$ 且自正交，则称 $T$ 为部分 $d$-倾斜对象；若此外每个投射对象都属于 $T$ 的加法闭包的长度 $d$ 有限余解包络，则称 $T$ 为 $d$-倾斜对象。把投射换成单射、有限余解换成有限解，即得部分 $d$-余倾斜对象与 $d$-余倾斜对象。

称 $M$ 由 $T$ 生成，若对每个非零态射 $g:M->Y$ 都存在 $f:T->M$ 使 $f$ 与 $g$ 的复合非零；若 $M$ 是某个 $T^(plus.o m)$ 的满射像，则称 $M$ 有限 $T$-生成。
]

零次时 $"Ext"$-正交类与 $"Hom"$-正交类重合。右正交类在加法闭包下不变；若 $cal(P)$ 中对象的投射维数有统一上界 $d$，则 $cal(P)^(perp_k)$（$k>=d$）对商对象封闭，对偶的左正交类对子对象封闭，正次数右正交类沿短正合列还对余核封闭。有限余解包络具有长度单调性、与有限解的对偶性，并被保持零态射的正合函子保持；能由单射对象给出长度 $n$ 余解的对象，其单射维数不超过 $n$。自正交性、部分倾斜性与倾斜性对同构、收缩和直和封闭，并可由二元双积刻画；零次时部分倾斜对象恰为投射对象，零次倾斜对象恰为生成全部投射对象的投射对象。这些性质在范畴等价下保持并反射。$M$ 由 $T$ 生成当且仅当典范求值态射 $product.co_(f:T->M) T->M$ 为满态射。

在定向 $A_2$ 箭图的表示范畴中，$S_1 plus.o S_2$ 的投射维数不超过 $1$ 但不自正交，而 $P_1 plus.o S_1$ 给出正的见证；域 $k$ 上有限维 $k$-模范畴中，$k$ 是 $0$-倾斜对象，零对象则对任何 $d$ 都不是 $d$-倾斜对象。

#theorem[Virasoro 代数及其中心][
设 $K$ 为特征零的域。Virasoro 代数 $op("Vir")(K)$ 以 $c$ 与 $lr(\{ l_i | i in bb(Z) \})$ 为基，满足
$ [l_i,l_j]=(j-i)l_(i+j)+delta_(i,-j)frac(i^3-i,12)c. $
则 $c$ 是中心元，且 $op("Vir")(K)$ 的中心是由 $c$ 张成的一维子空间。
]
#proof[括号关系由 Jacobi 恒等式的模型拉回得到。设 $x=a c+sum_i b_i l_i$ 与所有 $l_j$ 交换，把 $[x,l_j]$ 按基展开并比较 $l_(i+j)$ 的系数，可得全部 $b_i=0$。]

以下设 $k$ 为域，$Lambda$ 为 $k$-代数。同构封闭的 $Lambda$-左模类称为 Dickson 挠类，若它对商、扩张与小余积封闭；这样的类自动对滤过余极限封闭。$op("mod")(Lambda)$ 中的挠对若两方都由有限维模组成，则称为有限维挠对。

#theorem[Crawley–Boevey 定理][
设 $Lambda$ 为有限维 $k$-代数，$(cal(U),cal(V))$ 为 $op("mod")(Lambda)$ 中的有限维挠对，$overline(cal(U))$、$overline(cal(V))$ 为其滤过余极限闭包。则 $overline(cal(U))$ 等于由 $cal(U)$ 生成的模类，也等于 $cal(U)$ 的双重 $"Hom"$-正交；$ (overline(cal(U)),overline(cal(V))) $ 是全部左 $Lambda$-模范畴中的 Dickson 挠对，且与有限维模取交后恢复 $(cal(U),cal(V))$。
]
#proof[有限维代数上每个模是其有限维子模的滤过余极限，从有限维模到滤过余极限的态射可分解到某个阶段；由此得到两个刻画，再由 $"Hom"$-零化验证挠对条件。]

有限维模 $M$ 称为 $tau$-刚性的，若 $"Hom"_Lambda(M,tau M)=0$。Auslander–Smalø 准则断言：$"Hom"_Lambda(N,tau M)=0$ 当且仅当每个短正合列 $0->Y->E->M->0$（$Y$ 是 $N$ 的商之商）都分裂；于是 $tau$-刚性模生成的 $op("Fac")(M)$ 是有限维挠类。

#theorem[Smalø 对偶与挠类有限性][
设 $Lambda$ 为有限维 $k$-代数，$cal(W)=op("Fac")(M)$ 为有限生成的有限维挠类。则 $cal(W)$ 的无挠类在 $k$-线性对偶下仍是由某个模生成的挠类；并且 $op("mod")(Lambda)$ 中有限维挠类只有有限多个，当且仅当每个有限维挠类都由某个有限维模生成。
]
#proof[对 $Lambda$ 的不可分解投射直和项逐一取极小左 $cal(W)$-逼近，其逼近与余核都是 $"Ext"$-投射的；对偶后取砖的根滤过，由根理想的幂零性得到有限性。]

设 $S_d$ 为对称群，$cal(T)_d$ 为全部换位组成的共轭类，$Gamma_d$ 为相应的 Cayley 图。对换位 $tau$，令 $eta(tau)$ 为被 $tau$ 移动的最大符号，由此得到边的标号 $eta(rho,sigma)=eta(rho^(-1)sigma)$。边标号弱递增的游走称为单调游走，记 $m^r(rho,sigma)$ 为从 $rho$ 到 $sigma$ 的 $r$ 步单调游走数，并令
$ M(sigma;x)=sum_(r>=0)m^r(1,sigma)x^r. $
图 $Gamma_d$ 是 $binom(d,2)$-正则且连通的，其距离为 $d-op("orb")(rho^(-1)sigma)$。

#theorem[Jucys–Murphy 展开与循环型不变性][
设 $R$ 为交换半环，$J_1,dots,J_d$ 为 $R[S_d]$ 中的 Jucys–Murphy 元。则完全齐次对称多项式 $h_r$ 在这些元上的取值是中心元，并且
$ op("ev")_J(h_r)=sum_(sigma in S_d)m^r(1,sigma)sigma. $
特别地，$m^r(1,sigma)$ 在共轭下不变，只依赖于 $sigma$ 的循环型，故对 $d$ 的分拆 $alpha$ 可记作 $m^r(alpha)$；又 $sum_(sigma in S_d)m^r(1,sigma)=h_r(0,1,dots,d-1)$。
]
#proof[由 $J_k$ 之间的交换关系与辫子关系 $s_k J_k=J_(k+1)s_k-1$ 作归纳，把 $h_r(J_1,dots,J_d)$ 展开成换位词，其系数正是边标号不减的词数。]

#theorem[Catalan 首项与 Matsumoto–Novak 公式][
设 $alpha$ 为 $d$ 的分拆，$ell(alpha)$ 为其部分数。则 $m^r(alpha)=0$，除非 $r>=d-ell(alpha)$ 且 $r-d+ell(alpha)$ 为偶数。令 $m_k(alpha)=m^(d-ell(alpha)+2k)(alpha)$，则
$ m_0(alpha)=product_(p in alpha)op("Cat")_(p-1). $
若 $abs(x)(d-1)<1$，则
$ M_alpha(x)=sum_(r>=0)m^r(alpha)x^r=sum_(lambda)frac(chi_alpha^lambda,product_(c in lambda)op("hook")(c)(1-op("cont")(c)x)), $
其中 $lambda$ 遍历 $d$ 的分拆，$chi_alpha^lambda$ 为相应的不可约特征标值，$op("hook")(c)$ 与 $op("cont")(c)$ 分别为杨图 $lambda$ 的格子 $c$ 的钩长与内容。
]

在 $abs(x)(d-1)<1$ 上，$M_alpha(x)$ 绝对收敛且连续，$x>0$ 时严格为正，且 $sum_(r>=0)m^r(alpha)abs(x)^r<=product_(k=0)^(d-1)(1-k abs(x))^(-1)$。
最后一步的连接—切割递推给出关于 $lr(\{M_alpha(x)\}_alpha)$ 的线性方程组，其系数矩阵严格对角占优，因而在 $ell^infinity$ 中有唯一解。

== 光滑表示、紧诱导与 Hecke 代数

设 $G$ 为拓扑群，$k$ 为交换环。$G$ 在 $k$-模 $V$ 上的线性表示称为#emph[光滑]的，如果每个向量 $v$ 的稳定子群 $lr(\{ g in G | rho(g) v = v \})$ 是 $G$ 的开子群；当 $k$ 为域时，光滑表示称为#emph[可容许]的，如果对每个紧开子群 $K$ 不变子空间 $V^K$ 都有限维。光滑性对子表示、商表示、有限直积与同构封闭，故光滑表示构成 $G$ 的表示范畴的一个 Abel 子范畴，$G$ 的中心通过 $z |-> rho(z)$ 作用在这个范畴上。

#definition[光滑诱导与紧光滑诱导][
设 $H$ 为 $G$ 的子群，$sigma$ 为 $H$ 在 $W$ 上的表示。令 $"Ind"_H^G(sigma)$ 的底模为所有满足 $ f(h g) = sigma(h) f(g) $ （$h in H$，$g in G$）且右光滑的函数 $f : G -> W$ 构成的 $k$-子模，这里右光滑是指对每个 $g$ 存在单位元的开邻域 $U$，使 $f(g u) = f(g)$ 对一切 $u in U$ 成立；$G$ 以右平移作用：$ (x dot f)(g) = f(g x) $。其中支集包含于 $H C$（$C$ 为 $G$ 的紧子集）的函数构成子表示 $"c-Ind"_H^G(sigma)$，并有自然的 $G$-等变包含 $"c-Ind"_H^G(sigma) arrow.r.hook "Ind"_H^G(sigma)$。
]

两种诱导对 $H$-等变线性映射都是函子性的，所得的 $G$-表示总是光滑的。若 $G = H C$ 对某个紧子集 $C$ 成立，则上述包含是同构；特别地，当 $G$ 紧或 $H$ 为有限指数子群时，两种诱导重合。若 $U$ 是开子群而 $sigma$ 光滑，则 $"c-Ind"_U^G(sigma)$ 中的函数恰好是支集落在有限多个右陪集上的左 $U$-等变函数，因而可以沿任意右陪集截面分解为有限多个零延拓函数的右平移之和。

#theorem[Frobenius 互反][
设 $H$ 为 $G$ 的子群，$sigma$ 为 $H$ 的表示。若 $rho$ 是光滑的 $G$-表示，则在单位元处取值给出同构 $ op("Hom")_G(rho, "Ind"_H^G(sigma)) tilde.eq op("Hom")_H(rho|_H, sigma) $。若 $U$ 是 $G$ 的开子群而 $sigma$ 是光滑的 $U$-表示，则对任意 $G$-表示 $rho$ 有 $ op("Hom")_G("c-Ind"_U^G(sigma), rho) tilde.eq op("Hom")_U(sigma, rho|_U) $。
]

#proof[
右互反的逆映射把 $H$-等变映射 $phi$ 送到 $g |-> phi(rho(g) w)$，左互反的逆映射则把 $psi$ 送到 $f |-> sum_(g in U without G) rho(g) psi(f(g))$，其中 $f$ 按右陪集分解为有限和。光滑性与等变性由构造直接验证。
]

设 $K$ 为 $G$ 的紧开子群。左陪集空间上的置换表示 $k[G without K]$ 是光滑的，其单位陪集的特征向量生成整个模，并且 $K$ 固定该向量。$G$ 交换化 $K$ 的作用使双陪集空间 $K without G without K$ 上的自由 $k$-模 $cal(H)_K$ 成为带单位元的结合卷积代数，它从右作用于 $k[G without K]$，与左平移作用交换。因此 $cal(H)_K$ 作用于 $op("Hom")_G(k[G without K], V)$，并经由在单位陪集上取值给出 $cal(H)_K$-线性同构 $ op("Hom")_G(k[G without K], V) tilde.eq V^K $；同时右卷积给出代数同构 $cal(H)_K^"op" tilde.eq op("End")_G(k[G without K])$。取不变量函子因而对 $G$-等变映射与等变同构都是 $cal(H)_K$-线性的。

#theorem[球面 Hecke 等价][
设 $k$ 为特征零的域，$K$ 为 $G$ 的紧开子群，$rho$ 为光滑不可约表示且 $V^K != 0$。则 $V^K$ 是单左 $cal(H)_K$-模；对两个这样的表示 $rho_1$、$rho_2$，有 $ rho_1 tilde.eq rho_2 <=> V_1^K tilde.eq V_2^K $；每个单左 $cal(H)_K$-模都同构于某个光滑不可约表示的 $K$-不变空间。若此外 $k$ 代数闭且 $cal(H)_K$ 交换并有限生成，则对每个光滑不可约表示都有 $dim_k V^K <= 1$。
]

#proof[
关键在于平均桥：双陪集基元 $[K g K]$ 作用在 $v in V^K$ 上等于 $rho(g) v$ 在紧开子群 $K$ 上的归一化平均乘以一个只依赖于 $g$ 的非零有理数，故可逆地恢复 $rho(g) v$。由此得到不变空间的单性与等价判别；满性通过取 $cal(H)_K$ 的极大左理想并在 $k[G without K]$ 中取相应的极大子表示来构造。重数一由交换性给出。
]

当 $V$ 带离散拓扑时，$rho$ 光滑当且仅当作用映射 $G times V -> V$ 联合连续，所以光滑表示范畴等价于带连续作用的离散 $G$-模范畴。光滑性对二元乘积与外直和按因子逐项成立，可容许性对二元乘积亦然。用核为开子群的特征 $chi : G -> k^times$ 扭曲表示不改变光滑子模，因而保持光滑性，并在 $k$ 为 Noetherian 环时保持可容许性；其光滑对偶同构于 $chi^(-1)$ 扭曲的对偶。

#theorem[紧群上的光滑表示][
设 $K$ 为紧拓扑群，$k$ 为域。则 $K$ 的每个光滑不可约表示都是有限维的，其核包含一个有限指数的开正规子群；若 $k$ 的特征为零，则每个光滑表示都是半单的，并且每个子表示都有 $K$-不变补空间。
]

#proof[
光滑性给出固定循环子表示中一切元素的开正规子群，紧性使该子群有有限指数，故循环子表示由有限多个轨道生成。特征零时在紧群上取不变平均，用它构造子表示的投影算子。
]

最后，光滑表示 $rho$ 可容许当且仅当对每个紧开子群 $K$ 与 $K$ 的每个光滑不可约表示 $tau$，空间 $op("Hom")_K(tau, rho|_K)$ 有限维。

#proposition[中心元与扩张群的零化][
在光滑表示的 Abel 范畴中，设 $0 = V_0 subset.eq ... subset.eq V_n = M$ 与 $0 = W_0 subset.eq ... subset.eq W_m = N$ 为子表示过滤，中心元 $z$ 在 $V_(i+1) / V_i$ 上作用为标量 $lambda_i$，在 $W_(j+1) / W_j$ 上作用为标量 $mu_j$。则 $product_(i, j) (mu_j - lambda_i)$ 零化每个 $"Ext"^k(M, N)$；特别地，若每个 $mu_j - lambda_i$ 都是 $k$ 中的单位，则 $"Ext"^k(M, N) = 0$。
]

#proof[
对短正合列逐步应用 $z$ 在两端的作用为标量时的零化 $ (b - a) dot alpha = 0 $，再对两个过滤作归纳。同一论证的线性版本说明：若每个 $x_i$ 零化 $op("Hom")(V_(i+1) / V_i, W / W')$，则 $product_i x_i$ 把任何把 $V_0$ 送入 $W'$ 的等变映射改进为取值于 $W'$ 的等变映射，这便是沿过滤清除分母的原理。
]

== 花环积的共轭类、不可约表示与 Murnaghan–Nakayama 规则

设 $G$ 为群，$n$ 为自然数，$I_n = \{1, dots, n\}$。置换花环积 $W_n (G)$ 是底群 $G^(I_n)$ 与对称群 $frak(S)_n$ 按坐标重排作用构成的半直积，其元素记作 $pi = (f, sigma)$，其中 $f : I_n -> G$ 为底群分量，$sigma in frak(S)_n$ 为顶置换。$sigma$ 把 $I_n$ 分成轨道；取 $i in I_n$，设其轨道长为 $m_i$，则 $pi$ 在 $i$ 处有有序循环字

$ w_i (pi) = f(sigma^(m_i - 1)(i)) dots f(sigma(i)) f(i) in G $。

同一轨道上各点的循环字在 $G$ 中彼此共轭，因而每个轨道带有 $G$ 的一个共轭类作为颜色。用元素共轭 $pi$ 时，顶置换换成 $sigma$ 的共轭，循环字换成 $G$ 中的共轭元。把 $I_n$ 切成连续区组并在每个区组上作一个轮换，即得到一个有序循环分解，每个元素都有这样的分解。

#definition[有色循环型][设 $pi = (f, sigma) in W_n (G)$。对 $G$ 的每个共轭类 $gamma$，令 $kappa_pi (gamma)$ 为一个杨图，其各行长度（计重数）恰为那些循环字共轭类等于 $gamma$ 的 $sigma$-轨道的长度。称族 $(kappa_pi (gamma))_gamma$ 为 $pi$ 的有色循环型。]

#theorem[花环积的共轭分类][设 $G$ 为有限群。两个元素 $pi_1, pi_2 in W_n (G)$ 共轭，当且仅当它们的有色循环型相同。又对任意满足 $sum_gamma abs(kappa (gamma)) = n$ 的杨图族 $(kappa (gamma))_gamma$，存在 $pi in W_n (G)$ 以它为有色循环型。因此 $W_n (G)$ 的共轭类与总权为 $n$ 的杨图族一一对应。]

#proof[共轭作用逐轨道把循环字变成它的共轭元并置换各轨道，故有色循环型不变。反之，在每个轨道上选定代表点，用指定共轭类中的元素作循环字，沿轨道依次填充底群分量，即得具有给定有色循环型的元素；两个同型元素之间的共轭也可逐轨道构造。]

#example[超八面体群][取 $G = frak(S)_2$。则 $cal(B)_n = W_n (frak(S)_2)$ 是 $n$ 个坐标的带符号置换群，阶为 $2^n n!$。纯变号组成正规子群 $lr((bb(Z)/2 bb(Z)))^n$，无符号置换组成子群 $frak(S)_n$，忘掉符号给出满同态 $cal(B)_n arrow.r.twohead frak(S)_n$；$cal(B)_n$ 还忠实地置换作用在 $I_n times \{0, 1\}$ 上，逐个保持二元纤维。当 $a + b = n$ 时，块嵌入 $cal(B)_a times cal(B)_b arrow.r.hook cal(B)_n$ 的像的指数为 $binom(n, a)$，且 $cal(B)_n$ 等于该块子群与 $frak(S)_n$ 的乘积。]

超八面体群上另有变号特征标 $(f, sigma) |-> product_(i in I_n) op("sgn")(f(i))$；底群上在前 $a$ 个坐标平凡、在后 $b$ 个坐标取符号的一族分拆特征标满足正交关系。

设 $G$ 有限，$E_1, dots, E_r$ 是 $G$ 的复表示，$bold(lambda) = (lambda^(1), dots, lambda^(r))$ 为 $r$-分拆，记 $n_j = abs(lambda^(j))$，$n = sum_j n_j$。把 $I_n$ 切成相继的区组 $B_j$，$abs(B_j) = n_j$；逐区组稳定的置换组成 Young 子群，它在 $W_n (G)$ 中的原像 $H_bold(lambda)$ 是 Young 抛物子群，并同构于诸 $W_(n_j) (G)$ 的直积。

#definition[Specht–Kerber 表示][对 $G$ 的表示 $E$ 与杨图 $mu$，令 $E times.o S^mu$ 为 $E^(times.o abs(mu))$（按 $W_(abs(mu)) (G)$ 的自然作用延拓）同 $S^mu$（经 $W_(abs(mu)) (G) arrow.r.twohead frak(S)_(abs(mu))$ 拉回）的张量积。定义

$ W^bold(lambda) = op("Ind")_(H_bold(lambda))^(W_n (G)) lr(( (E_1 times.o S^(lambda^(1))) times.o dots times.o (E_r times.o S^(lambda^(r))) )) $。

其维数为 $ dim_(bb(C)) W^bold(lambda) = frac(n!, product_j n_j!) product_j (dim_(bb(C)) E_j)^(n_j) dim_(bb(C)) S^(lambda^(j)) $。]

抛物子群上表示的特征标分解为 Specht 侧因子与底群侧因子的乘积；底群侧因子是各轨道上 $E_j$ 的特征值在循环字处的乘积。底群上不同颜色指派对应的乘积特征标彼此正交，对底群分量取平均即得循环字轨道平均公式。

#theorem[不可约复表示的分类][设 $G$ 有限，$E_1, dots, E_r$ 是 $G$ 的全体两两非同构的不可约复表示，$r$ 等于 $G$ 的共轭类数。则 $W_n (G)$ 的不可约复表示同构类与权为 $n$ 的 $r$-分拆一一对应，对应由 $bold(lambda)$ 给出 $W^bold(lambda)$；特别地每个 $W^bold(lambda)$ 不可约，两个这样的表示同构当且仅当指标分拆相同。]

#proof[由底群等型正交关系与抛物子群特征标的因子分解可得各 $W^bold(lambda)$ 的特征标两两标准正交，故它们不可约且互不同构。又 $W_n (G)$ 的共轭类与权为 $n$ 的 $r$-分拆一一对应，个数与不可约表示的个数相同，从而上述构造已经穷尽全部不可约表示。]

$r$-部带状表是形状从空 $r$-分拆逐步增加到 $bold(lambda)$ 的一串链，其中每一步只在某一个部件上添加一个带状钩。记第 $i$ 步所改动的部件为 $f_bold(T)(i)$，所加带状钩的长度与高度分别为 $ell_bold(T)(i)$ 与 $op("ht")_bold(T)(i)$。固定步指标后，$r$-部带状表分解为各部件上普通带状表的乘积；再固定各步长度，分解仍成立，这正是下面求和公式的组合基础。

#theorem[花环积的 Murnaghan–Nakayama 规则][设 $G$ 有限，$E_1, dots, E_r$ 为 $G$ 的不可约复表示，$bold(lambda)$ 为权 $n$ 的 $r$-分拆。取 $pi in W_n (G)$ 的一个有序循环分解，其各轨道长度依次为 $mu_1, dots, mu_t$，第 $i$ 个轨道循环字的共轭类记为 $gamma_i$。则

$ chi_(W^bold(lambda)) (pi) = sum_bold(T) (-1)^(sum_(i=1)^t op("ht")_bold(T)(i)) product_(i=1)^t chi_(E_(f_bold(T)(i)))(gamma_i) $，

其中求和遍历形状为 $bold(lambda)$、长度为 $t$ 且第 $i$ 步所加带状钩的长度恰为 $mu_i$ 的 $r$-部带状表 $bold(T)$。]

#proof[把带符号的带状表加权和按步指标与步长作纤维分解，化为各部件上的普通 Murnaghan–Nakayama 求和与底群特征值之积；对底群分量逐轨道求和即得所述公式。]

若 $pi$ 是无符号置换，颜色全为平凡类，规则退化为对称群的 Murnaghan–Nakayama 规则；去掉一个长度为 $m$、颜色为 $gamma$ 的循环，相当于把某个部件换成去掉一个长度 $m$ 的带状钩所得的子图，并乘以 $(-1)^(op("ht")) chi_(E_j)(gamma)$ 后求和，这就是单循环递归。若 $G$ 交换，循环字等于轨道上底分量的乘积，规则化为关于线性特征标的显式公式；取 $G = bb(Z)/r bb(Z)$ 并用 $r$ 个特征标 $psi_k (z) = e^(2 pi upright("i") k z slash r)$，即得循环底群情形的 Murnaghan–Nakayama 规则。

== 两行 Specht 模：标准基、Specht 级数与合成因子

设 $R$ 为交换环，$m$ 为正整数，$Sigma_m$ 为 $m$ 个字母上的对称群。对 $2 i <= m$，两行分拆 $(m - i, i)$ 的 Young 图恰有 $m$ 个格子，第一行与第二行分别长 $m - i$ 与 $i$，前 $i$ 列的列长为 $2$，其后各列的列长为 $1$。形状为 $(m - i, i)$ 的 tabloid 由第二行的 $i$ 个字母决定，因此与 $m$ 个字母集合中的 $i$ 元子集一一对应，而且这个对应与 $Sigma_m$ 的作用相容。

#definition[两行 Young 置换模与前缀多表子][
设 $2 i <= m$。以 $M^{(m - i, i)}$ 记 $R$ 上由形状 $(m - i, i)$ 的 tabloid 张成的置换模。则 $M^{(m - i, i)}$ 与 $R$ 上 $i$ 元子集构成的置换表示自然同构，故当 $R$ 非平凡时 $op("dim")_R M^{(m - i, i)} = binom(m, i)$。对形状为 $mu$ 的 tableau $t$ 与 $j in bb(N)$，令 $C_t^j$ 为保持 $t$ 的前 $j$ 列各列、且固定其余字母的置换所成的子群，并置 $b_t^j = sum_(q in C_t^j) op("sgn")(q) q$。称 $e_t^j = b_t^j dot t$ 为 $j$-多表子，以 $S^{(mu, j)}$ 记 $M^mu$ 中由全体 $j$-多表子张成的子表示。当 $mu$ 只有两行时，$b_t^(j + 1) = (1 - (t(0, j) t(1, j))) b_t^j$，因而 $b_t^j$ 是这些两两交换的因子的乘积。
]

两行形状的特殊之处在于其 Garnir 关系只涉及三个元素，因而可以在任意交换环上直接验证，无需除法。

#theorem[两行情形的标准基][
设 $mu$ 为两行 Young 图，$R$ 为任意交换环。形状为 $mu$ 的标准多表子在 $R$ 上线性无关，并且每个多表子都是标准多表子的 $R$-线性组合。因此标准多表子构成 Specht 子表示 $S^mu$ 的一组 $R$-基。形状 $(m - j, j)$ 的标准 Young 表的个数为
$ f^{(m - j, j)} = binom(m, j) - binom(m, j - 1) quad (j = 0 "时第二项取" 0) $
特别地，对任意域 $F$，$op("dim")_F S^{(m - j, j)} = f^{(m - j, j)}$。
]

#proof[
关键步骤是三元素 Garnir 关系：若 $a$ 与 $b$ 同列而 $c$ 在另一列，则 $e_t$ 等于把 $a$、$b$ 分别与 $c$ 交换所得的两个多表子之差。反复用这一关系作直化，即可把任意多表子化为标准多表子的线性组合；线性无关性则由对形状的行归纳得到。
]

对 $j <= k$，有下降包含映射 $psi_(k, j) : M^{(m - k, k)} -> M^{(m - j, j)}$，它把一个 $k$ 元子集对应的 tabloid 送到其所有 $j$ 元子集对应的 tabloid 之和；方向相反的上升包含映射 $psi_(j, k)^(arrow.t)$ 同样由对子集求和给出。把一个 $(m - k, k)$-tableau 截断到前 $j$ 列，即得一个 $(m - j, j)$-tableau，且每个 $(m - j, j)$-tableau 都如此产生。

#theorem[两行置换模的 Specht 级数][
设 $F$ 为域，$j < k$ 且 $2 k <= m$。在 $M^{(m - k, k)}$ 中有滤链
$ M^{(m - k, k)} = S^{(m - k, 0)} supset.eq S^{(m - k, 1)} supset.eq dots.c supset.eq S^{(m - k, k)} $
其中末项即 Specht 模 $S^{(m - k, k)}$。映射 $psi_(k, j)$ 把 $j$-多表子送到截断所得的完整多表子，并把 $(j + 1)$-多表子送到零；因此它把 $S^{(m - k, j)}$ 满射地映到 $S^{(m - j, j)}$，其核与 $S^{(m - k, j)}$ 的交恰为 $S^{(m - k, j + 1)}$。于是 $psi_(k, j)$ 诱导同构 $S^{(m - k, j) / S^{(m - k, j + 1)} tilde.equiv S^{(m - j, j)}$，从而上述滤链是 Specht 级数，并且
$ op("dim")_F S^{(m - k, j)} = sum_(r = j)^k (binom(m, r) - binom(m, r - 1)) $
]

#remark[伴随性与正交补][
在 tabloid 的双线性形式下，$psi_(k, j)$ 与 $psi_(j, k)^(arrow.t)$ 互为伴随。利用这一点可以显式写出 $(S^{(m - 2, 2)})^perp$（区分 $2$ 在 $F$ 中为零与不为零两种情形），并由此刻画 $S^{(m - 2, 2)}$ 在包含映射之下的核。
]

令 $bold(1)$ 为所有 tabloid 之和，它张成 $M^{(m - k, k)}$ 中的一维不变子表示 $chevron.l bold(1) chevron.r$。对最小的非平凡形状，这一向量已足以完全决定子模结构。

#theorem[置换模 $M^{(m - 1, 1)}$ 的子模结构][
设 $F$ 为域，$m >= 3$。则 $bold(1) in S^{(m - 1, 1)}$ 当且仅当 $m$ 在 $F$ 中为零；并且每个子表示或包含于 $chevron.l bold(1) chevron.r$，或包含 $S^{(m - 1, 1)}$。若 $m$ 在 $F$ 中非零，则 $S^{(m - 1, 1)}$ 不可约，且 $M^{(m - 1, 1)}$ 是 $chevron.l bold(1) chevron.r$ 与 $S^{(m - 1, 1)}$ 的直和。若 $m$ 在 $F$ 中为零，则 $M^{(m - 1, 1)}$ 是单链的，其唯一的合成列为
$ 0 < chevron.l bold(1) chevron.r < S^{(m - 1, 1)} < M^{(m - 1, 1)} $
且 $D^{(m - 1, 1)} = S^{(m - 1, 1)} / chevron.l bold(1) chevron.r$ 不可约，维数为 $m - 2$。
]

#theorem[James 子模定理与两行单首][
设 $F$ 为域，$2 i < m$。由 James 子模定理，两行 Specht 模 $S^{(m - i, i)}$ 的根为 $S^{(m - i, i)} inter (S^{(m - i, i)})^perp$，因而 $S^{(m - i, i)}$ 有唯一单首 $D^{(m - i, i)}$。这些单模两两不同构，并且 $D^{(m)} tilde.equiv S^{(m)}$。两行情形下各 Specht 模的 Jordan–Hölder 重数由 James 的定理给出；对 $i <= 2$，$S^{(m - 2, 2)}$ 的根可显式确定（同样区分 $2$ 在 $F$ 中为零与不为零），其合成因子也随之明确。
]

== 广义 Dynkin 图、算术根系与 Nichols 代数的 PBW 基

设 $K$ 为域，$I$ 为指标集。对角辫子矩阵 $q = (q_(i j))_(i,j in I)$ 的元素都是 $K$ 中的单位。广义 Dynkin 图只保留 $q$ 的对称部分而忘掉反对称部分，故同一张图代表一整类彼此相差扭转的辫子。

#definition[广义 Dynkin 图][设 $G$ 为交换群。$I$ 上的一个广义 Dynkin 图 $D$ 由顶点标量 $d_i in G$ 与边标量 $m_(i j) in G$（$i != j$）组成，满足 $m_(i j) = m_(j i)$ 且 $m_(i i) = 1$。对角辫子矩阵 $q$ 给出 $d_i = q_(i i)$ 与 $m_(i j) = q_(i j) q_(j i)$；两个辫子矩阵给出同一张图，当且仅当它们扭转等价。]

顶点的标量用扩充乘法阶度量：$u$ 的扩充乘法阶在 $u$ 为有限阶时等于其阶，否则为 $infinity$。它等于 $1$ 当且仅当 $u = 1$，而交换环中的单位 $u$ 的扩充乘法阶为 $n$ 当且仅当 $u$ 是本原 $n$ 次单位根。若 $x$ 是本原 $m$ 次单位根，则 $x^k$ 是本原 $m / op("gcd")(m, k)$ 次单位根；在 $2 != 0$ 的整环中，$-x$ 的阶由 $d$ 的奇偶性显式给出。

去掉边标量为 $1$ 的边得到 $D$ 的底图，$D$ 连通指底图连通。图的同构是保持两类标量的顶点双射；沿嵌入可取诱导子图，删去顶点与同构相容。线性序的指标集上，每张图有唯一的上三角规范实现。Heckenberger 的单链是 $n$ 个顶点的链：相异顶点相邻当且仅当它们相差 $1$，且每个顶点处的顶点标量与相邻边标量满足一个局部代数条件。在二元情形，标号链恰好是连通图，单链谓词在图同构下不变，并可由顶点标量与边标量的显式等式完全刻画。

反复作 Lusztig–Heckenberger 反射得到 $q$ 的 Weyl 群胚的各个室；单根沿反射字的拉回组成 $q$ 的实根系。

#definition[算术辫子与算术图][对角辫子 $q$ 称为算术的，如果每个反射室在所有顶点对处都可容许、每个反射室的对角元都不等于 $1$，并且实根系有限。广义 Dynkin 图称为算术的，如果它可由某个算术辫子实现。]

#theorem[算术性的结构][反射保持扭转等价，因而算术性在扭转等价与图同构下不变，并沿任意反射字保持。算术图的任一诱导子图仍算术；特别地，算术图的顶点标量都不等于 $1$，秩一的图算术当且仅当其唯一顶点标量不等于 $1$。特征零时，若 $q$ 的 Nichols 代数在 $K$ 上有限维，则 $q$ 算术。]

#proof[反射把可容许性与对角元非 $1$ 的条件逐室传递，有限性则由实根系在反射下的不变性得到；诱导子图相当于限制反射字的取值范围。有限维 Nichols 代数的根系有限，故满足上述三条条件。]

与算术性相对的是拟仿射性：秩至少为二的连通图称为拟仿射的，如果它本身不算术，而删去任一顶点所得的子图都算术。拟仿射性在图同构下不变，其顶点标量也不等于 $1$。秩三的连通图在同构下恰为两边链或三边圈。在特征零时，秩三的拟仿射图正是那些非算术的、由秩二分类表中的图粘合而成的链或圈。

#theorem[Kharchenko–Heckenberger PBW 基定理][设 $K$ 为特征零的域，$I$ 有限，$q$ 为对角辫子。则 $q$ 的 Nichols 代数以多齐次辫子 Lie 生成元 $(g_j)_(j in J)$ 的有序幂积为基，指数取遍所有有限支撑的非负整数重数；生成元集合 $J$ 由 $q$ 的实根系给出。]

#proof[Kharchenko 的量子 PBW 定理给出这些有序单项式的线性无关性，Heckenberger 与 Angiono 的根系精细化说明重数恰好取遍实根上的非负整数。]

同一基定理还给出有限维判别：特征零时，若 $q$ 算术且反射对角元都是有限阶，则其辫子 Lie 代数有限维；秩一的情形无需额外假设。

#theorem[Heckenberger 秩二分类定理][设 $K$ 为特征零的域。$K$ 的单位群上两个顶点的连通广义 Dynkin 图是算术的，当且仅当它属于 Heckenberger 的秩二分类表。]

#proof[充分性由表中每一行的有限室轨道验证给出；必要性对局部 Cartan 整数作收缩，反射加上交换顶点把连通算术图化归为三种紧构型之一，再逐一排除表外的参数。]

对有限阶参数，上述验证可归约为单位根上的符号计算：把顶点标量与边标量写成 $-1$ 与本原 $M$ 次单位根的幂的乘积，等于 $1$ 的判断即化为指数模 $M$ 的算术。另一条途径是双特征标格：若 $q$ 由阿贝尔群上的乘法双特征标与整线性无关的基元给出，且反射封闭族含于有限集，则 $q$ 算术。

#corollary[经典族的算术性][特征零时，Heckenberger 秩二与秩三分类表中的每个图，以及 $A$、$B$、$C$、$D$ 各经典族在任意秩下的图，都是算术的；特别地，$q != 1$ 时的每个单链都算术，而二元的不连通图 $[d_0] quad [d_1]$ 算术当且仅当 $d_0 != 1$ 且 $d_1 != 1$。各经典族图的连通诱导子图恰好是经典类型 1–7，且其顶点标量都不等于 $1$。]
#context metadata(counter(page).get().first()) <pages>
