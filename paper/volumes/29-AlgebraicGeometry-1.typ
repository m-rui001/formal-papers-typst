#import "/paper/lib/preamble.typ": *
#let unit-label = "代数几何"
#set document(title: "代数几何——Algebraic Geometry", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[代数几何]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Algebraic Geometry]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[38 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 本章范围

本章按依赖顺序叙述 615 个模块的内容，分为 38 节，涵盖 Lang Weil Hypersurface、阿贝尔簇、奇点解消、代数簇、Elliptic Curve、射影空间、Toric、Spherical Flag Variety、仿射曲面纤维化、Nori 连通性–Lefschetz 定理、反常层、实数、Singularity、Topological Line Arrangements、Flag Varieties、Line Bundle，等 93 个方向。各节先给出定义，再给出主要结果。

#remark[规模][Lang Weil Hypersurface 39 个模块；阿贝尔簇 34 个模块；奇点解消 31 个模块；代数簇 27 个模块；Elliptic Curve 22 个模块；射影空间 22 个模块；Toric 22 个模块；Spherical Flag Variety 21 个模块；仿射曲面纤维化 15 个模块；Nori 连通性–Lefschetz 定理 15 个模块；反常层 15 个模块；实数 14 个模块；Singularity 14 个模块；Topological Line Arrangements 14 个模块；Flag Varieties 11 个模块；Line Bundle 10 个模块。]
#pagebreak()
== 阿贝尔簇切空间上的微分与自同态表示

设 $K$ 为任意域，$A$ 为 $K$ 上的阿贝尔簇。记 $T_0 A$ 与 $T_0^* A$ 分别为 $A$ 在单位点处的切空间与余切空间，它们是有限维 $K$-线性空间并且互为对偶。本节说明阿贝尔簇的同态如何在单位点处诱导线性映射，以及由此得到的自同态环与自同构群在切空间上的表示。

#definition[单位点处的微分][
设 $f : A -> B$ 为阿贝尔簇之间的同态。则 $f$ 的底层概形态射保持零截面，把 $A$ 的单位点送到 $B$ 的单位点，从而诱导出余切空间之间的 $K$-线性映射 $T_0^* B -> T_0^* A$。它的对偶 $T_0 f : T_0 A -> T_0 B$ 称为 $f$ 在单位点处的切微分。
]

切微分是函子性的：恒等同态的切微分是恒等映射，$T_0 (g circle.small f) = T_0 g circle.small T_0 f$，而零同态的切微分为零。切微分与余切微分互为对偶，因此两者之一确定另一个，并且上述性质也可以在余切一侧表述。下面的命题说明它与乘积及群运算相容。

#proposition[乘积与群乘法的切微分][
对任意阿贝尔簇 $A$、$B$，有典范的 $K$-线性同构 $T_0 (A times B) tilde.eq T_0 A times T_0 B$。设 $m_B : B times B -> B$ 为群乘法态射，并取同态 $f, g : A -> B$。则 $T_0 m_B$ 是两个投影的切微分之和，并且 $T_0 (f + g) = T_0 f + T_0 g$。
]

#proof[
乘积的切空间由各因子的切空间张成，典范同构由两个投影的切微分给出。群乘法在单位点处的一阶展开为 $m(x, y) = x + y$，其一次项恰为两个投影之和；把这一观察与微分对复合的函子性以及第一因子嵌入 $(1_A, 1)$ 的切微分结合起来，即得所述等式。可加性则是把 $f + g$ 写成 $m_B$ 与 $(f, g)$ 的复合。
]

由此，阿贝尔簇的自同态环可以线性地作用在切空间上。

#theorem[自同态环在切空间上的表示][
对任意阿贝尔簇 $A$，映射 $x |-> T_0 x$ 是含幺环同态 $op("End")(A) -> op("End")_K (T_0 A)$。
]

#proof[
复合与恒等由函子性给出，而和由上命题中的可加性给出，故 $T_0$ 保持环运算与单位元。
]

特别地，数乘自同态 $[n]_A$ 在切空间上的作用是标量乘法 $n in K$，因此中心反演 $[-1]_A$ 在 $T_0 A$ 上作用为 $- op("id")_(T_0 A)$。同理，自同构群 $"Aut"(A)$ 通过切微分线性地作用在 $T_0 A$ 上，这给出一个群表示；把这一表示与对称代数函子以及齐次分量结合起来，便得到自同构群在切空间的对称幂上的表示。

#corollary[反演在二次对称幂上的作用][
在任意域 $K$ 上，中心反演 $[-1]_A$ 属于 $"Aut"(A)$ 在 $op("Sym")^2 (T_0 A)$ 上所诱导表示的核。
]

#proof[
反演在切空间上作用为 $-1$，故它在对称代数的二次齐次部分上作用为 $(-1)^2 = 1$。
]

若 $op("char") K != 2$ 且 $dim_K T_0 A >= 1$，则 $- op("id")_(T_0 A)$ 与恒等映射不同，因而 $[-1]_A$ 是与恒等自同态不同的自同态，相应的自同构也是非平凡的。这一条件在最简单的情形中自动满足：椭圆曲线对应的阿贝尔簇的切空间是一维的。由于 $T_0$ 与取切空间的运算都可以逐点进行，上述各条陈述对直积、因子分解以及同构都相容，并且在换成同源的其他表述时保持不变。

#example[椭圆曲线上的反演][
设 $E$ 为由 $K$ 上椭圆魏尔斯特拉斯曲线所对应的阿贝尔簇。则 $dim_K T_0 E = 1$；若 $op("char") K != 2$，则由一维性可知 $-1 != 1$ 在 $T_0 E$ 上成立，因而 $E$ 的中心反演自同构是非平凡的。
]

== 阿贝尔簇的同源、挠点与有理点

设 $K$ 为域，$A$、$B$ 为 $K$ 上的阿贝尔簇。对同态 $f : A -> B$，记 $op("ker") f$ 为其概形论核，$A[n] = op("ker") [n]_A$ 为 $n$-挠群概形。二者的点函子与核一致：$Z -> op("ker") f$ 相当于 $Z -> A$ 复合 $f$ 为零，而 $A[n]$ 的 $Z$-值点即 $Z -> A$ 的 $n$-挠子群。挠群概形的构造与任意域扩张可交换；若 $m$ 与 $n$ 互素，群乘法给出 $A[m] times A[n] tilde.eq A[m n]$。对素数 $p$，点群上的 Tate 模 $T_p(A, Z)$ 是 $A(Z)[p^k]$ 的逆极限，同态 $f$ 函子式地诱导其上的 $bb(Z)_p$-线性映射。

#definition[同源与同源范畴][
称同态 $f : A -> B$ 为同源，若其底层概形态射是有限满射；同源的次数是核群概形在 $"Spec" K$ 的闭点处的常值秩，并由此得到分解对偶 $B -> A$。把同态群 $op("Hom")(A, B)$ 与 $bb(Q)$ 作张量积，得有理同态空间 $op("RatHom")(A, B)$ 与自同态 $bb(Q)$-代数 $op("RatEnd")(A)$。以阿贝尔簇为对象、有理同态为态射的范畴称为同源范畴。
]

在同源范畴中，同源恰为同构：任一有理同态都可写成以正整数为分母的整同态，而整同态 $f$ 在 $op("RatHom")(A, B)$ 中为零当且仅当存在正整数 $n$ 使 $[n]_B$ 与 $f$ 的复合为零。反之，若 $f$ 在同源范畴中为同构，清分母并除去挠偏差可得 $g : B -> A$ 与正整数 $N$，使两个复合都等于乘以 $N$。在特征零时，同源还诱导自同态 $bb(Q)$-代数之间的同构与切空间之间的 $K$-线性同构。

#lemma[同源的判别与微分判据][
同态 $f : A -> B$ 是同源，当且仅当其底层概形态射有限且 $op("dim") A = op("dim") B$；也当且仅当 $op("ker") f$ 在 $"Spec" K$ 上局部拟有限（或有限）且 $op("dim") A = op("dim") B$。同源的底层态射是平坦的。若 $op("dim") A = op("dim") B$，则 $f$ 非分歧当且仅当其切映射单射，此时 $f$ 是平展同源；对同源而言，$f$ 平展当且仅当 $op("ker") f$ 在 $"Spec" K$ 上平展。
]

特别地，特征零时一切同源都是平展的；当 $n$ 在 $K$ 中非零时，$[n]_A$ 与 $A[n]$ 都是平展的；若特征 $p$ 整除 $n$ 且 $op("dim") A != 0$，则 $[n]_A$ 的切映射为零，既非分歧也不平展。在任意域上，只要 $A$ 带有满足立方恒等式的丰沛线丛，乘以非零整数 $n$ 就是同源。

曲线情形是立方定理的起点：设 $Omega$ 为代数闭域，$C$ 为带点 $c_0$ 的光滑完备连通曲线，$Y$、$Z$ 为光滑完备几何整的 $Omega$-概形，则 $C times Y times Z$ 上在 $lr(\{c_0\}) times Y times Z$、$C times lr(\{y_0\}) times Z$、$C times Y times lr(\{z_0\})$ 上平凡的线丛必平凡。由此得到任意域上阿贝尔簇的立方定理：$A times A times A$ 上在三个二重乘积上平凡的线丛必平凡。所用工具是 Picard 群在域扩张下的单射性，以及把阿贝尔簇切成经过有理点的光滑完备曲线的泛切片。设 $L$ 为数域，$X -> Y$ 为射影 $L$-概形之间的有限平展覆叠，则存在由有限个有限位组成的集合 $S$，使得 $v in.not S$ 时，覆叠在每个 $L$-有理点上方的纤维在 $v$ 处局部无分歧。

#theorem[Mordell–Weil 定理][
设 $K$ 为数域，$A$ 为 $K$ 上的阿贝尔簇，则 $A(K)$ 是有限生成阿贝尔群，因而 $A(K) tilde.eq bb(Z)^r times A(K)_("tors")$，其中 $r$ 为 Mordell–Weil 秩，挠子群有限。
]
#proof[
在射影嵌入的阿贝尔簇上取满足立方恒等式的很丰沛对称线丛，结合上述局部无分歧性与有限约化，得到有限扩张 $L / K$ 使 $A_L(L) / [2]_A (A_L(L))$ 有限；再以高度下降并沿基变换回拉有限生成性即得。
]

数域条件不可去：$bb(Q)$ 上椭圆曲线在 $overline(bb(Q))$ 上的点群含无限挠点，$bb(Q)$ 的乘法群与加法群也都不是有限生成的。Mordell–Weil 秩在同构下不变，在有限域上恒为零，在有理点群有限生成的同源阿贝尔簇之间相等。

#theorem[Mazur 有理挠定理][
设 $E$ 为 $bb(Q)$ 上的椭圆曲线，则 $E(bb(Q))_("tors")$ 同构于下列十五个群之一：$bb(Z) / n bb(Z)$，其中 $n in lr(\{1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12\})$；或 $bb(Z) / 2 bb(Z) times bb(Z) / (2 m) bb(Z)$，其中 $m in lr(\{1, 2, 3, 4\})$。
]

#corollary[挠群的界及其尖锐性][
上述任一群至多有 $16$ 个元素，每个元素的阶不超过 $12$，且 $2520$ 零化其全部元素；对奇素数 $p$ 其 $p$-挠子群循环，而 $p >= 11$ 时平凡。这些限制是尖锐的：$bb(F)_11$ 上 $Y^2 = X^3 + X + 5$ 的挠群有 $11$ 个元素，二维阿贝尔簇 $E times E$（$E$ 为曲线 $Y^2 + Y = X^3 - X^2$）的有理挠群为 $bb(Z) / 5 bb(Z) times bb(Z) / 5 bb(Z)$。
]

#proposition[Frobenius 自同态与 Weil 数][
设 $k$ 为 $q$ 元有限域，$A$ 为 $k$ 上的阿贝尔簇。$q$ 次幂 Frobenius 给出自同态 $pi_A$，它位于 $op("End")(A)$ 的中心并与所有同态交换；它在 $op("RatEnd")(A)$ 中的最小多项式在同源下不变。对椭圆曲线，Hasse 界保证其根为 Weil $q$-数。
]

正特征中，$alpha_(p, K)$ 是坐标环为 $K[t] / (t^p)$ 的 Frobenius 核群概形，其群概形自同态环同构于 $K$，而它在既约基上的有理点平凡。Oort 的 $a$-数与几何 $p$-秩分别为 $a(A) = op("dim")_K op("Hom")(alpha_(p, K), A)$ 与 $f(A) = op("dim")_(bb(F)_p) A(overline(K))[p]$。若 $J$ 是完美域上光滑完备几何整曲线 $C$ 的 Albanese 簇，$cal(C)$ 为 Cartier 算子，则 $a(J) = g - op("rank")(cal(C))$，$f(J) = op("rank")(cal(C)^g)$，特别地 $a(J) + f(J) <= g$。闭子概形中由闭浸入同态的核给出阿贝尔子簇，其有理点平移给出陪集；不含正维阿贝尔子簇平移的闭子概形称为无陪集。

== 复环面、极化与线丛的 Picard 演算

复环面是阿贝尔簇的解析模型。设 $V$ 为有限维复赋范向量空间，$Lambda subset V$ 为满秩离散的 $bb(Z)$-子模。

#definition[复环面与同态][商群 $X = V / Lambda$ 称为复环面，其复维数记为 $dim X = dim_(bb(C)) V$，投射记为 $pi_X : V -> X$。两个复环面之间的同态是全纯群同态 $f : X -> Y$；这样的 $f$ 由满足 $A(Lambda_X) subset Lambda_Y$ 的复线性映射 $A : V_X -> V_Y$ 唯一决定。]

把 $f$ 送到 $A$ 的对应给出加法群同构
$ "Hom"(X, Y) tilde.eq lr(\{ A : V_X -> V_Y mid A(Lambda_X) subset Lambda_Y \}) $,
而 $A$ 在格子上的限制给出整表示 $"Hom"(X, Y) -> "Hom"_(bb(Z))(Lambda_X, Lambda_Y)$。由整表示将同态群嵌入两个秩分别为 $2 dim X$ 与 $2 dim Y$ 的自由模的直和，得到 Shimizu 的秩界
$ op("rank")_(bb(Z)) "Hom"(X, Y) <= 2 dim X dim Y, quad op("rank")_(bb(Z)) "End"(X) <= 2 (dim X)^2. $
满射且核有限的同态称为同源，其次数是核的阶，对偶同源由 $deg(f) A^(-1)$ 给出，同源性对直积与幂封闭。复子空间 $W subset V_X$ 在 $W inter Lambda_X$ 于实数上张成 $W$ 时定义复子环面 $W / (W inter Lambda_X)$，同态的核与像都是复子环面。没有非零真复子环面的正维复环面称为单的，此时有理自同态代数 $"End"_(bb(Q))(X)$ 是除环。维数为一的复环面是椭圆曲线，其自同态秩等于 $2$ 时称有复乘。

取复基与格子的整基后，每个复环面都有规范化周期矩阵 $tau in M_g(bb(C))$，即 $op("det")(op("Im") tau) != 0$，于是 $X tilde.eq bb(C)^g / (tau bb(Z)^g + bb(Z)^g)$，同态在周期坐标下由复矩阵与整矩阵的一组方程刻画。对偶环面由反线性对偶空间模去对偶格得到，其周期矩阵是 $tau$ 的转置。椭圆曲线有复乘当且仅当 $bb(Q)(tau)$ 是 $bb(Q)$ 的二次扩张。借助 Borevich–Shafarevich 关于二次扩张上满秩格的直和分解，可以确定取到 Shimizu 界的环面：正维复环面 $X$ 满足 $op("rank")_(bb(Z)) "End"(X) = 2 (dim X)^2$，当且仅当它与某个有复乘椭圆曲线的 $dim X$ 次幂同源，也当且仅当它同构于 $dim X$ 个两两同源的有复乘椭圆曲线之积；该性质在同源下不变。例如高斯椭圆曲线 $bb(C) / (bb(Z) i + bb(Z))$ 的平方有自同态秩 $8 = 2 dot 2^2$，而 $tau = root(3, 2) i$ 时相应平方的自同态秩只有 $4$。

#definition[Néron–Severi 群与极化][复向量空间上的 Hermite 形式是对第一变元复线性且满足 $H(w, v) = overline(H(v, w))$ 的映射。Appell–Humbert 群 $"NS"(X)$ 是满足 $op("Im") H(Lambda_X, Lambda_X) subset bb(Z)$ 的 Hermite 形式构成的 $bb(Z)$-模，其秩 $rho(X)$ 称为 Picard 数。$"NS"(X)$ 中的正定形式称为 $X$ 的极化，可极化的复环面即复阿贝尔簇。]

总有 $rho(X) <= (dim X)^2$，同源的复环面 Picard 数相同，取到上界者必可极化，椭圆曲线的 Picard 数为 $1$。极化在 $"End"_(bb(Q))(X)$ 上给出 Rosati 对合，并把有理 Néron–Severi 空间同构于对合对称的有理自同态，故 $rho(X)$ 等于对称有理自同态的维数，且
$ rho(X_1 times X_2) = rho(X_1) + rho(X_2) + op("rank")_(bb(Z)) "Hom"(X_1, X_2). $

#theorem[Poincaré 完全可约性][设 $X$ 可极化。对每个复子环面 $W$ 存在补子环面 $W'$，使加法同态 $W times W' -> X$ 是同源。特别地，$X$ 与有限直积 $product_(i) B_i^(k_i)$ 同源，其中各 $B_i$ 可极化且单，$k_i >= 1$。]

#proof[取极化 $H$，则 $W$ 的 $H$-正交补仍是复子环面且二者之积与 $X$ 同源，再对维数归纳，并用单因子的 Schur 引理。]

#theorem[幂的 Picard 数与 Hulek–Laface 界][设 $A$ 可极化，$k in bb(N)$，则
$ rho(A^k) = k rho(A) + binom(k, 2) op("rank")_(bb(Z)) "End"(A). $
若 $A$ 单，则 $op("rank")_(bb(Z)) "End"(A) <= 2 dim A$ 且 $2 rho(A) <= 3 dim A$，从而 $2 rho(A^k) <= dim A dot k (2k + 1)$。]

#proof[借助 Rosati 同构把 Néron–Severi 群化为对称自同态，再按直和分解计算同态群的秩；单性使自同态代数成为除环，对一个非零周期向量求值即得秩界。]

于是无复乘椭圆曲线的 $k$ 次幂有 Picard 数 $k(k+1)/2$，有复乘时则为 $k^2$；两两不同源的单因子直积的 Picard 数可加。

#definition[换位子与立方恒等式][设 $A$ 为域 $K$ 上的阿贝尔簇，$L in "Pic"(A)$。对同态 $f, g : B -> A$ 令 $Lambda_L(f, g) = (f + g)^* L times (f^* L)^(-1) times (g^* L)^(-1)$。若 $m_A^* L = p_1^* L times p_2^* L$，称 $L$ 本原；若 $[-1]_A^* L = L$，称 $L$ 对称。三重积上的泛三次缺陷为零时，称 $L$ 满足立方恒等式。]

#theorem[二次拉回公式][若 $L$ 满足立方恒等式，则对每个整数 $n$ 有
$ [n]_A^* L = L^(n(n+1)/2) times ([-1]_A^* L)^(n(n-1)/2). $
特别地，$L$ 对称时 $[n]_A^* L = L^(n^2)$。一般地，$L$ 的偶部 $L times [-1]_A^* L$ 仍满足立方恒等式，奇部 $L times ([-1]_A^* L)^(-1)$ 是本原的，而 $L^2$ 是二者之积。]

#proof[立方恒等式等价于换位子对两个变元都可乘；取 $[m]_A$ 与 $[n]_A$ 得 $Lambda_L([m]_A, [n]_A) = (L times [-1]_A^* L)^(m n)$，再对 $n$ 归纳并分离偶部与奇部。]

零截面的拉回总是平凡的，本原类满足 $[n]_A^* L = L^n$ 且是反对称的。丰沛线丛类的 Segre 盒积在仿射基上仍丰沛；阿贝尔簇的底层概形拟仿射当且仅当其维数为零，此时也恰是平凡类丰沛的情形。正维阿贝尔簇上的丰沛类非挠且不可能本原，而 Weierstrass 椭圆曲线上的 $cal(O)(1)$ 给出一个丰沛类。

== 环面、相对仿射空间与局部幂零导子

设 $k$ 为域，$G$ 为 $k$ 上的有限型仿射群概形。群概形的交换性与其坐标 Hopf 代数的余交换性等价，这使环面的各种刻画可以完全在概形一侧表述。

#definition[乘法型与环面][若 $G$ 的几何点在每个有限维表示中的作用都是半单的，则称 $G$ 为乘法型的；若 $G$ 乘法型、几何连通且几何约化，则称 $G$ 为环面。若 $G$ 的每个有限维表示都是完全可约的，则称 $G$ 线性约化。]

#theorem[环面刻画][设 $G$ 为域 $k$ 上的有限型仿射群概形。则 $G$ 为环面当且仅当它乘法型、几何连通且几何约化。若 $G$ 光滑且几何连通，则 $G$ 为环面当且仅当 $G$ 交换且其几何点半单。任何乘法型群概形都是线性约化的，因而环面在任意特征的域上均线性约化。]

#proof[乘法型群概形的坐标代数在几何基变换后由特征标分解，故每个有限维表示的子表示都有补；连通性与约化性则保证特征群无挠且无幂零部分。光滑情形下几何约化自动成立，于是只需比较交换性与半单性。]

#corollary[约化—半单—单连通—伴随的分离][对任意域 $k$ 与 $n in bb(N)$，$"SL"_(n,k)$ 是半单群概形，当 $n <= 1$ 时还是单连通的；$"PGL"_(n,k)$ 是伴随半单群概形。在 $bb(Q)$ 上这三类互不重合：$bb(G)_m$ 约化而非半单，$"SL"_2$ 半单而非伴随（$-I_2$ 是非平凡的中心点），$"PGL"_2$ 伴随而非单连通（中心同源 $"SL"_2 -> "PGL"_2$ 的核含有 $-I_2$）。]

接着考虑相对情形。

#definition[相对仿射空间][设 $S$ 为概形，$I$ 为指标型。相对仿射空间 $bb(A)(I; S)$ 是结构态射 $bb(A)(I; S) -> S$ 下的 $S$-概形，满足：对任意 $S$-概形 $T$，$S$-态射 $T -> bb(A)(I; S)$ 与二元组 $(f, v)$ 一一对应，其中 $f : T -> S$，$v : I -> Gamma(T, cal(O)_T)$。指标之间的双射诱导典范同构；当 $I$ 为空型时 $bb(A)(I; S) ≅ S$。]

#theorem[纤维积与截面拉直][对任意概形 $S$ 与指标型 $n, m$，有典范同构 $bb(A)(n union.sq m; S) ≅ bb(A)(n; S) times_S bb(A)(m; S)$ 以及 $bb(A)(m; bb(A)(n; S)) ≅ bb(A)(n union.sq m; S)$。设 $A$ 为交换环，$sigma : iota -> A$，截面图理想 $I_sigma = lr((X_j - sigma_j)_(j in iota))$ 满足 $A[X_iota] slash I_sigma ≅ A$，且自同构 $X_j mapsto X_j - sigma_j$ 把 $I_sigma$ 化为齐次变量理想。几何上，$sigma$ 给出闭浸入截面图，而相应的纤维平移把它拉直为相对零截面。]

#proof[前两个同构由坐标函数的泛性质逐坐标验证。求值同态的核恰由 $X_j - sigma_j$ 生成，故商代数同构于 $A$；平移自同构与其逆互为合成，截面图在拉直后落到零截面。]

#theorem[局部幂零导子的平面正规形][设 $k$ 为特征零域，$D$ 为 $k[X_0, X_1]$ 上的局部幂零导子。则存在自同构把 $D$ 变为 $P(X_1) frac(partial, partial X_0)$，其中 $P$ 为一元多项式；特别地，$op("ker")(D)$ 由单个坐标生成，且 $D$ 可驯三角化。所用的切片定理断言：若局部幂零导子 $D$ 有切片 $s$（即 $D s = 1$），则 $A ≅ op("ker")(D)[T]$。]

#proof[平面自同构群是仿射子群与 Jonquières 子群沿其交的融合自由积。交替约化字给出次数的指数增长，故每个自同构或共轭到两个子群之一，或其正幂的次数无界；再对导子作核的坐标化即得正规形。]

在下降问题上，设 $K$ 为特征零域。若对某个域扩张 $L slash K$ 有 $L times_K B ≅ L[X_0, X_1]$，则 $B ≅ K[X_0, X_1]$：先由有限 Galois 扩张情形把连续的 Galois 作用搬到多项式代数上，再用有限生成子扩张把结论散布到任意扩张。一维的相应结论同样成立。

== 代数闭链、解析化、极小模型与 Arakelov 除子

设 $R$ 为交换半环，$X$ 为概形，以 $Z(X; R)$ 记系数在 $R$ 中的代数闭链群。沿开浸入 $j : U arrow.r.hook X$ 的限制 $j^* : Z(X; R) -> Z(U; R)$ 逐点定义；当 $U$ 拟紧时有零延拓 $j_! : Z(U; R) -> Z(X; R)$。若 $j$ 是局部 Noetherian 整概形之间的支配开浸入，则 $j^*$ 与取非零有理函数的主闭链可交换。

#definition[纤维重数与平坦拉回][设 $X$ 为局部 Noetherian 概形，$f : X -> Y$ 为态射，$x in X$。以 $frak(m)_(f(x)) cal(O)_(X,x)$ 记 $cal(O)_(Y, f(x))$ 的极大理想在 $cal(O)_(X,x)$ 中生成的理想。在纤维 $f^(-1)(f(x))$ 的不可约分支的生成点 $x$ 处，纤维重数 $m_f(x)$ 定义为商模 $cal(O)_(X,x) without frak(m)_(f(x)) cal(O)_(X,x)$ 的长度；在其余点处取 $0$。若 $f$ 平坦，则拉回 $f^* : Z(Y; R) -> Z(X; R)$ 逐点以 $m_f(x)$ 为权；若 $f$ 是域 $k$ 上局部有限型概形之间纯相对维数 $d$ 的平坦态射，则它限制为分次映射 $Z_m(Y) -> Z_(m+d)(X)$。]

#theorem[有限平坦态射的度数公式][设 $f : X -> Y$ 为有限平坦态射。则对每个 $y in Y$，
$ sum_(x in f^(-1)(y)) m_f(x) lr([ kappa(x) : kappa(y) ]) = "deg"_y f $，
右端为 $f$ 在 $y$ 处的纤维秩。特别地，若 $f$ 在 $k$ 上秩恒为 $r$，则闭链沿 $f$ 拉回再推前，其度数变为原来的 $r$ 倍。]

例如 $pi : "Spec" (k[epsilon] without (epsilon^2)) -> "Spec" k$ 是分歧的二重点投影。又如对 $"Spec" k[X] -> "Spec" k$，生成点 $(0)$ 的纤维重数为 $1$，闭点 $(X)$ 的纤维重数为 $0$。

#definition[解析化][设 $K$ 为交换环，$X$ 为 $"Spec" K$ 上的概形。$X$ 的 $K$-值点空间 $X^("an")_K$ 是结构态射 $X -> "Spec" K$ 的截面 $"Spec" K -> X$ 所成的集合。局部截面 $s in Gamma(X, U)$ 在满足 $p^(-1)(U) = "Spec" K$ 的点 $p$ 处取值于 $K$。若 $K$ 是拓扑环，则由集合 $lr(\{ p | p^(-1)(U) = "Spec" K, s(p) in W \})$（其中 $U$ 为 Zariski 开集，$W subset K$ 为开集）生成的拓扑称为解析拓扑。]

解析化对态射是函子式的：同构给出同胚，开浸入给出开嵌入。$"Spec" K$ 自身的解析化只有一个点；若 $K$ 代数闭且 $X$ 在 $K$ 上局部有限型，则 $K$-值点与 $X$ 的闭点一一对应。对仿射概形 $X$，整体截面的取值给出 $X^("an")_K$ 与 $K$-代数同态 $cal(O)_X (X) -> K$ 的一一对应；对 $K$-代数 $A$，$"Spec" A$ 的 $K$-值点即 $K$-代数同态 $A -> K$，而仿射空间 $bb(A)^n_K$ 的 $K$-值点即 $K^n$ 中的坐标组。

#theorem[解析化的拓扑性质][设 $K$ 为 $T_1$ 拓扑域，环运算连续且非零元取逆连续。则闭浸入诱导解析化之间的闭拓扑嵌入；$"Spec" K$ 上的纤维积与解析化可交换，相差一个典范同胚；分离的 $"Spec" K$-概形的解析化是 Hausdorff 空间。若 $K$ 的闭球是紧的（如 $bb(C)$），则射影 $K$-概形的解析化是紧 Hausdorff 空间。]

#proof[闭浸入的解析化像由底层 Zariski 点落在其像中的 $K$-值点刻画，纤维积的 $K$-值点即相容的点对，分离性由相对对角线是闭浸入得到；射影情形则用标准仿射图覆盖并利用闭球的紧性。]

具体地，$bb(P)^n_K = "Proj" K[Z_0, dots, Z_n]$ 的 $n+1$ 个标准开集 $D_+(Z_i)$ 同构于 $bb(A)^n_K$，它们的解析像覆盖 $bb(P)^(n, "an")_K$；在 $bb(C)$ 上后者同胚于复射影空间。齐次理想给出的 $"Proj"$ 是 $bb(P)^n_K$ 的闭子概形。双原点直线不是分离的，它在非平凡赋范域上的解析化不是 Hausdorff 的。

在解析极小模型一侧，设 $Delta$ 为 $bb(R)$-Weil 除子。逐系数地取下整、上整与小数部分得到 $floor(Delta)$、$ceil(Delta)$ 与 $lr(\{ Delta \})$；dlt 截断为 $Delta^(lt.eq 1) = sum_x op("min")(Delta(x), 1) lr([x])$，超出部分为 $Delta - Delta^(lt.eq 1)$。赋值 $e$ 的对数差异为 $a(e; X, Delta) = 1 + a_0(e) - op("mult")_e (Delta)$。要求它对中心与给定开集相交的赋值非负，便得到区域对数典范条件；把非负改为严格为正得到 klt 条件，再对例外赋值加强即得 plt 条件，结合简单正规交叉轨迹即得 dlt 条件。

#theorem[带缩放的极小模型程序][沿极小模型程序的每一步，要么是除数收缩，使相对 Picard 数减 $1$；要么是小翻转，保持相对 Picard 数不变。因此前 $N$ 步中除数收缩的次数加上第 $N$ 步的相对 Picard 数等于初始的相对 Picard 数，特别地除数收缩至多发生初始 Picard 数次。沿无限序列，存在 $i_0$，使第 $i_0$ 步之后全为小翻转且相对 Picard 数稳定。缩放阈值逐级不增，并收敛于 $lr([0, 1])$ 中的极限。]

#proof[每一步使相对 Picard 数减 $1$ 或不变，故计数恒等式由归纳得到；自然数上的非增序列最终稳定，于是得到小翻转的尾部。缩放阈值是使 $D_i + mu H_i$ 保持 nef 的非负参数 $mu$ 的下确界，因而单调不增且有下界。]

极值射线由支撑泛函刻画：非零向量 $v$ 生成极值射线，当且仅当 $v = x + y$、$x, y$ 属于锥时 $x$ 与 $y$ 都与 $v$ 共线。极值收缩给出正合列 $0 -> W -> V -> bb(R) -> 0$，从而 $dim W + 1 = dim V$；小翻转保持维数，并使翻转曲线上的配对变号。对数差异沿各步不减，故不可能循环。复流形可视为 $"Spec" bb(C)$ 上的局部环空间，此嵌入对全纯映射是全忠实的；$bb(C)^n$ 与开多圆盘是 Stein 流形，而 $bb(C)^2 without lr(\{0\})$ 不是。

#definition[Arakelov 除子][设 $K$ 为数域，$cal(O)_K$ 为其整数环。$overline("Spec" cal(O)_K)$ 上的 Arakelov 除子是二元组 $D = (D_"fin", D_infinity)$，其中 $D_"fin"$ 是高度一素理想上的有限支撑整系数形式组合，$D_infinity$ 是阿基米德位上的实值函数。其加法群典范同构于 $cal(O)_K$ 上有限 Weil 除子群与阿基米德位上实函数空间的直积；$D$ 有效当且仅当 $0 <= D$。]

除子 $D$ 决定可逆分式理想 $cal(O)_K (D) = product_frak(p) frak(p)^(-D_"fin"(frak(p)))$ 与逐位的阿基米德度量 $norm(f)_(D, w) = abs(f)_w exp(-D_infinity(w))$。整体截面 $H^0_"Ar" (D) = lr(\{ f in cal(O)_K (D) | forall w, norm(f)_(D, w) <= 1 \})$ 是有限集，因为它的 Minkowski 像落在离散理想格与有界球的交中。Arakelov 度是加法同态
$ "deg"_"Ar" (D) = sum_frak(p) D_"fin" (frak(p)) log N(frak(p)) + sum_w n_w D_infinity (w) $，
而 $frak(N)(D) = exp("deg"_"Ar" (D))$ 满足恒等式 $N(cal(O)_K (D)) frak(N)(D) = exp(sum_w n_w D_infinity (w))$。

== 爆破、Berkovich 谱与双有理形变的判别

设 $X$ 为概形，$cal(I) subset cal(O)_X$ 为拟凝聚理想层。

#definition[沿理想层的爆破][态射 $pi : B -> X$ 称为沿 $cal(I)$ 的爆破，若拉回理想层在 $B$ 上定义有效 Cartier 除子，并且对每个使 $cal(I)$ 的拉回为有效 Cartier 除子的态射 $f : T -> X$，存在唯一的态射 $T -> B$ 与 $pi$ 复合为 $f$。]

相对 $"Proj"$ 构造 $op("Bl")_cal(I) X -> X$ 满足这一泛性质，而满足泛性质的态射与它在 $X$ 上典范同构。恒等态射是爆破当且仅当 $cal(I)$ 本身定义有效 Cartier 除子，沿零理想层的爆破只能是空概形。爆破在平坦基变换与开限制下稳定；$cal(I)$ 有限型时爆破是射影的，其支集的补拓扑稠密时爆破是双有理的；约化性与整性在爆破下保持。

#theorem[爆破中心的替换][设 $cal(I), cal(J)$ 为 $X$ 上的拟凝聚理想层，$d != 0$。则沿 $cal(I)^d$ 的爆破与沿 $cal(I)$ 的爆破在 $X$ 上典范同构；若 $cal(D)$ 定义有效 Cartier 除子，则沿 $cal(D) cal(I)$ 的爆破与沿 $cal(I)$ 的爆破典范同构；若 $pi_1 : B_1 -> X$ 是沿 $cal(I)$ 的爆破而 $pi_2 : B_2 -> B_1$ 是沿 $cal(J)$ 的全变换的爆破，则 $pi_2 compose pi_1$ 是沿 $cal(I) cal(J)$ 的爆破。三者都归结为有效 Cartier 理想层的乘法消去：乘积定义有效 Cartier 除子当且仅当每个因子都如此，非零幂 $cal(I)^d$ 定义有效 Cartier 除子当且仅当 $cal(I)$ 如此，而有效 Cartier 除子沿任意爆破的拉回仍定义有效 Cartier 除子。]

中心处的射影法锥 $op("Proj")(op("gr")_cal(I) R)$ 等同于爆破的例外子概形，也是爆破与闭嵌入 $op("Spec")(R slash cal(I)) -> op("Spec") R$ 的纤维积。理想为线性型时，法锥为 $op("Proj")(op("Sym")_(R slash cal(I))((R slash cal(I)) times_R cal(I)))$。作为例子，$bb(A)^(n+1)_R$ 沿原点的爆破由 $n+1$ 张多项式坐标卡覆盖，第 $i$ 张卡上的结构态射由代换 $X_k |-> X_i X_k$（$k != i$）给出，并带有到处有定义的径向投影到 $bb(P)^n_R$。例外纤维是 $bb(P)^n_R$。$n = 0$ 时爆破是同构且平坦；$n > 0$ 且 $R$ 非平凡时，它既非平坦也非同构。

概形态射 $f : X -> Y$ 称为双有理的，若存在拓扑稠密的开子概形 $U subset Y$ 使限制 $f^(-1)(U) -> U$ 为同构。令 $U_"iso"(f)$ 为使限制为同构的最大开子概形，$"Exc"(f) = X without f^(-1)(U_"iso"(f))$ 为例外轨迹。$f$ 双有理当且仅当 $U_"iso"(f)$ 在 $Y$ 中稠密且其原像在 $X$ 中稠密；$f$ 是修改当且仅当它适当且双有理。双有理态射的复合仍双有理，并在函数域之间诱导同构。对满射 $f$，$"Exc"(f) = emptyset$ 也刻画同构。

#theorem[Zariski 推前定理][设 $mu : Y -> X$ 为整概形 $Y$ 到正规整概形 $X$ 的适当双有理态射，则结构层伴随 $cal(O)_X -> mu_* cal(O)_Y$ 为同构，因而对每个开集 $U subset X$，截面环的拉回 $Gamma(X, U) -> Gamma(Y, mu^(-1)(U))$ 为同构。]

#proof[由适当性的赋值判别与 Krull 的交等式得到：正规整环等于其局部化环在函数域的全部赋值环中的交。]

收缩态射（代数纤维空间）是适当的层收缩态射，在拓扑空间上满射，结构层伴随为同构，且关于复合封闭。由不可约概形出发、非同构的收缩态射，若双有理或严格降低拓扑 Krull 维数，则必为除子收缩、小收缩或纤维型收缩之一。

#definition[Berkovich 乘性半范数][设 $R$ 为含单位环。函数 $v : R -> bb(R)$ 称为 Berkovich 乘性半范数，若 $v(0) = 0$、$v(1) = 1$、$v >= 0$、$v(-x) = v(x)$、$v(x + y) <= max(v(x), v(y))$ 且 $v(x y) = v(x) v(y)$。]

在交换环上，支集 $lr(\{ x in R | v(x) = 0 \})$ 是素理想。半范数全体按逐点序成偏序集，并带乘积空间诱导的拓扑；它是其中的闭嵌入，故为 Hausdorff 空间。支撑投影到素谱连续且满射，并由商环上的平凡半范数给出截面。对半赋范环 $A$，有界 Berkovich 谱 $cal(M)(A)$ 由满足 $v(a) <= norm(a)$ 的半范数组成。

#theorem[Berkovich 紧性定理][对每个半赋范环 $A$，有界 Berkovich 谱 $cal(M)(A)$ 是紧的；这由有界性给出的逐坐标紧区间、乘积的紧性与半范数公理的逐点封闭性得到。]

最后是 $p$-去奇异化所需的局部工具。设 $P$ 为域 $k$ 上 $r$ 个变量的形式幂级数环，$frak(m)$ 为其极大理想，它由变量生成；$f in frak(m)^n$ 当且仅当总次数小于 $n$ 的系数全为零，且 $P$ 是 $frak(m)$-进完备的。理想 $I$ 的初理想是由 $I inter frak(m)^d$ 中元素的 $d$ 次齐次部分生成的齐次理想；$P slash (I + frak(m)^n)$ 是有限维的，其维数只依赖初理想。

每个理想 $I$ 有有限标准基 $f_1, dots, f_m$，其初形式生成 $I$ 的初理想；若 $f'_j$ 在初次数之上扰动 $f_j$ 且扰动后的关系仍满足相应的权次条件，则 $f'_1, dots, f'_m$ 仍生成 $I$。这是 Hironaka–Artin 的平坦性判别，可在每个有限阶的 Artin 商上比较标准基所张成的子空间得到。

与之配合的是分离超越基与 Jacobian 判据。称域扩张 $K subset Omega$ 具有可分极小关系，若每个总次数极小的非零多项式关系至少有一个非零偏导数；特征零时总成立，特征 $p$ 时由 $p$ 次幂保持线性无关性保证。在此条件下，若 $g_1, dots, g_h in K[W_0, dots, W_(M-1)]$ 在 $w in Omega^M$ 处消失且关于某组变量的 $h times h$ Jacobian 子式非零，则 $w$ 的坐标中含有分离超越基。Cauchy–Binet 公式给出子式理想的包含关系；域上 $h times r$ 矩阵的全体 $h$ 阶子式为零时，其行线性相关。设 $R$ 为 Noetherian 整环，$S$ 为整环，$phi : R -> S$ 为单射，则上述 Jacobian 子式在 $w$ 处非零时，可在 $R$ 中反演一个非零元使之成为单位。

== Bridgeland 稳定性条件与五次 Calabi–Yau 流形的镜像对称

中心荷取值于复平面，而半稳定相位须从圆周提升到实轴，因此保持定向的实线性自同构对稳定性条件的作用经过 $"GL"^+(2, bb(R))$ 的泛覆盖群。设 $g = (T_g, psi_g)$，其中 $T_g$ 是 $bb(C)$ 的实线性自同构，$psi_g : bb(R) -> bb(R)$ 严格递增且满足 $psi_g(phi + 1) = psi_g(phi) + 1$。旋转的提升把 $z$ 变为 $c e^(pi theta upright(i)) z$ 并把相位平移 $theta$；中心覆盖变换在相位上平移 $2k$；$B$ 场剪切提升保持全部整数相位不变。

#definition[覆盖群对切片与预稳定性条件的作用][对切片 $P$ 与相位 $phi$，令 $(g dot P)_phi = P_(psi_(g^(-1))(phi))$；对预稳定性条件 $sigma = (Z, P)$，令 $g dot sigma = (T_g compose Z, g dot P)$。右作用定义为 $sigma dot g = g^(-1) dot sigma$。]

每个元素给出圆周上一个保定向的一阶提升，由此得到泛覆盖群到提升群的同态，其核恰为正数倍伸缩。Poincaré 平移数 $tau(g)$ 是该群上的齐次拟同态，缺陷不超过 $1$：它在旋转上等于 $theta$，在中心覆盖变换上等于 $2k$，在剪切上等于 $0$，而两个共轭的剪切之积已使其偏离同态。

#theorem[最大 Harder–Narasimhan 相位的渐近增长][对切片 $P$ 与非零对象 $E$，沿左作用有 $lim_(n -> infinity) phi_("max")(g^n dot P, E) / n = tau(g)$，沿右作用则有 $lim_(n -> infinity) phi_("max")(sigma dot g^n, E) / n = -tau(g)$。]

#proof[把最大相位写成提升作用下的上确界，再用平移数的齐次性与 $n$ 步迭代的有界误差。]

GIT 半稳定性的线性代数基础是：$s$ 阶复合矩阵与 Plücker 向量满足 Cauchy–Binet 公式；有限有理点集的有理凸包中有到原点的唯一最近点，原点不在其中时可取整系数分离泛函；任意两个旗存在公共的适配基。配合赋值环上的 Cartan 分解，即得块状一般线性群的多项式表示的 Hilbert–Mumford 判别准则。局部形变理论中则用到形式幂级数环对 $t^(n+1)$ 的商所构成的 Artin 塔，以及正则序列的 Koszul 关系。

镜像对称一侧从单变量形式幂级数上的 Euler 对数导数 $theta(f) = X f'$ 开始。设 $a_n = frac((5n)!, (n!)^5)$，则 $a_n (n!)^5 = (5n)!$，并满足整数递推 $(n+1)^4 a_(n+1) = 5(5n+1)(5n+2)(5n+3)(5n+4) a_n$。基本全纯周期为 $phi.alt_0(X) = sum_(n >= 0) a_n X^n$，其常数项为 $1$。记 $Q(T) = 5(5T+1)(5T+2)(5T+3)(5T+4)$，四阶 Picard–Fuchs 算子为 $cal(L) = theta^4 - X Q(theta)$，它零化 $phi.alt_0$。

#theorem[全纯 Picard–Fuchs 解空间的一维性][设 $A$ 为交换 $bb(Q)$-代数。则 $cal(L) f = 0$ 当且仅当 $f = f(0) phi.alt_0$。]

#proof[比较 $X^n$ 的系数，得到由常数项唯一确定各系数的递推。]

对数周期的正则化尾部为 $g_1(X) = sum_(n >= 1) b_n X^n$，其中 $b_n = 5 a_n sum_(k = n+1)^(5n) 1/k$，它满足非齐次方程 $cal(L)(g_1) = -4 theta^3(phi.alt_0) + X Q'(theta)(phi.alt_0)$。令 $q(X) = X op("exp")(g_1 / phi.alt_0)$，则 $theta(q) = (1 + theta(g_1 / phi.alt_0)) q$，且 $q(X) = X + 770 X^2 + 1014275 X^3 + dots.h$。

B 模型 Yukawa 耦合为 $Y_B = 5 / ((1 - 3125 X) phi.alt_0^2 (1 + theta(g_1 / phi.alt_0))^3)$。代入 $q$ 的反演 $X = q - 770 q^2 + dots.h$ 并除以 $d^3$，得到五次三维流形的亏格零 Gromov–Witten 不变量 $N_d$；再作 Möbius 反演 $n_d = sum_(k divides d) frac(mu(k), k^3) N_(d/k)$，得到整数的曲线计数。

#theorem[五次三维流形上的直线与二次曲线][一般五次三维流形上直线的数目为 $n_1 = 2875$，二次曲线的数目为 $n_2 = 609250$。]

#proof[由镜像 Yukawa 耦合的前几项系数作 Möbius 反演。]

严格 Calabi–Yau 三维流形的 Hodge 菱形只依赖 $h^(1,1)$ 与 $h^(2,1)$，并满足共轭对称、Serre 对偶以及交换两个参数的镜像旋转；五次三维流形取参数 $(1, 101)$，其镜像取 $(101, 1)$。Wall 的交叉形式要求三线性形式全对称、$2 divides C(x,x,y) - C(x,y,y)$ 且 $12 divides 2 C(x,x,x) + c_2(x)$，于是除子类 $x$ 的有理数 $frac(2 C(x,x,x) + c_2(x), 12)$ 恰为整数；五次三维流形对应 $C(x,y,z) = 5 x y z$ 与 $c_2(x) = 50 x$。

凸几何方面，对实内积空间中的子集定义 Batyrev 单侧下极集 $P^circle = lr(\{ y | forall x in P, -1 <= lr(chevron.l x, y chevron.r) \})$。晶格多胞体 $P$ 称为自反的，若 $0$ 位于其内部且 $P^circle$ 仍是晶格多胞体。

#proposition[自反多胞体的对偶][自反多胞体的极集仍自反，且 $(P^circle)^circle = P$；其内部恰含一个晶格点，即原点。超立方体与交叉多胞体互为极集，射影 Fermat 单纯形与镜像单纯形亦然。]

#proof[前两条由 Hilbert 双极定理与闭凸集上的对合性得到；具体多胞体的极集计算归结为对顶点的检验。]

单值化方面，$op("sp")(4)$ 中的幂零元只有四类：零、秩 $1$ 与秩 $2$ 的平方零元，以及极大幺幂单值对数。后者的 Green–Griffiths–Kerr 标准形 $N(a,b,e,f)$ 给出以权重 $3$ 为中心的单值权重滤过，而保持该滤过的整系数辛矩阵唯一分解为分级符号矩阵与 $op("exp")(N(p,q,r,s))$ 之积。局部模型上，仿射 Fermat 五次超曲面 $1 + sum_(j=0)^3 Y_j^5 = 0$ 在 $5$ 为单位时是相对维数 $3$ 的光滑态射。

== 紧化、平面曲线的交数与 D 模

#definition[可紧化态射][概形态射 $f : X -> S$ 称为可紧化的，如果存在概形 $Y$、拟紧开浸入 $j : X arrow.r.hook Y$ 与固有态射 $p : Y -> S$，使 $f$ 为二者的复合。等价地，可以要求 $j$ 的概形论像在 $Y$ 中稠密。]

可紧化态射必为分离、拟紧且局部有限型，并沿拟紧浸入与不交并封闭。与固有态射作后复合给出紧化之间的全忠实函子，沿分离态射则可作右消去。

#theorem[射影紧化的存在][设 $S$ 为仿射概形，$X$ 为拟仿射概形，$f : X -> S$ 局部有限型。则 $f$ 可紧化，且稠密紧化的环境概形可取为 $S$ 上的射影概形。]

#proof[先把 $X$ 以拟紧开浸入嵌入某个有限生成 $Gamma(S, cal(O)_S)$-子代数 $A subset.eq Gamma(X, cal(O)_X)$ 的谱，再取该仿射概形在射影空间中的概形论闭包。]

有限型假设不可省：无限维仿射空间与双原点直线到 $"Spec" K$ 的态射都不可紧化。

预 $0$-超覆盖是 $S$ 上一族带指标的态射。称 $cal(U)$ 加细 $cal(V)$，如果存在指标映射 $s$ 与相容的态射 $U_i -> V_(s(i))$；加细在基变换下保持。称 $cal(U)$ 分裂，如果某个 $U_i -> S$ 有右逆。对分裂族，任意预层都无条件满足分离条件，并可沿兼容族唯一粘合。

设 $k$ 为域。$k$ 上正则固有曲线 $X$ 的函数域是单变量函数域，其余维数一的点与 $k(X)$ 的正规化位一一对应，Weil 因子与函数域因子一致，类群也相应同构。对占优 $k$-态射 $f : X -> Y$，其次数为扩张 $k(X) / k(Y)$ 的次数；次数在复合下相乘，$f$ 为同构当且仅当次数为一，且 $f$ 固有。因子与类群的拉回由函数域的余范数给出，并把 $k$-相对次数乘以 $"deg" f$。

#theorem[Riemann–Hurwitz 公式与 Hurwitz 界][设 $k$ 为精确常数域，$f : X -> Y$ 为 $k$ 上正则固有曲线的可分占优态射，$R_f$ 为由微商理想给出的分歧因子。则 $2 g(X) - 2 = "deg"(f) (2 g(Y) - 2) + "deg"_k R_f$。若 $k$ 特征为零且 $g(X) >= 2$，则 $X$ 的自同构群的任意有限子群 $G$ 满足 $|G| <= 84 (g(X) - 1)$。]

#proof[将 $R_f$ 沿 $k(X)$ 的位展开，并比较 $X$ 与 $Y$ 上典范因子的次数；对有限群作用，再对商曲线应用同一公式并估计分歧项。]

由此得到属的单调性 $g(Y) <= g(X)$；$g(X) = 0$ 且 $R_f = 0$ 时 $f$ 为同构；亏格一曲线之间的可分态射无分歧。Klein 四次曲线的有限自同构子群的阶不超过 $168$。

#definition[局部交数][设 $K$ 为域，$p$ 为仿射平面 $bb(A)^2_K$ 的 $K$-点，$f, g in K[x, y]$。定义 $I(p; f, g) = "dim"_K (cal(O)_(bb(A)^2_K, p) / (f, g))$，即局部交代数作为 $K$-向量空间的维数。]

当 $f$ 与 $g$ 互素时该商有限维；交数对称，在坐标平移、理想剪除与非零数乘下不变，对乘积可加。若 $f, g$ 都在 $p$ 处消失且 Jacobi 行列式非零，则 $I(p; f, g) = 1$。对 $bb(P)^2_K$ 上的齐次多项式与射影点 $P$，在含 $P$ 的标准仿射图上对去齐次化的多项式取局部交数即得射影局部交数；它与图的选取无关，并在 $op("GL")_3 (K)$ 的线性变换下不变。

#theorem[平面 Bézout 定理][设 $K$ 为代数闭域，$F, G in K[X_0, X_1, X_2]$ 为互素齐次多项式，次数分别为 $d, e$。则 $sum_P I_P (F, G) = d e$，求和遍历二者的公共射影零点。]

#proof[先用仿射中国剩余定理把局部交代数分解为各公共零点处的贡献，再用分次 Koszul 复形计算齐次坐标环商的维数。]

射影空间 $bb(P)^N_K$ 的整闭子概形同构于 $"Proj"(K[X_0, dots.h, X_N] / P)$，其中 $P$ 为齐次素理想；扭曲层 $cal(O)(m)$ 可逆，其类为 $cal(O)(1)$ 的 $m$ 次幂。相对外微分形式层 $Omega^b_(X/R)$ 在仿射开上等同于 Kähler 微分的外幂，光滑相对维数为 $d$ 时对 $b > d$ 消失。

在特征零域 $K$ 上，若非代数闭的代数扩张 $L$ 满足 $K$ 上每条几何整的正则固有曲线都有 $L$-有理点，则对首一于 $X_0$ 且偏导数非零的绝对不可约超曲面，可经 Eisenstein Kummer 曲线覆盖与多元 Bertini 提升得到 $L$-点。

设 $k$ 为交换环，$sigma$ 为指标集，$A$ 为由 $x_i, partial_i$ 生成并满足 $[partial_i, x_j] = delta_(i j)$ 的 Weyl 代数。其 Bernstein 滤过 $cal(B)_m$ 由满足 $abs(alpha) + abs(beta) <= m$ 的正规序单项式 $x^alpha partial^beta$ 张成，是穷竭的环滤过；若 $u in cal(B)_p$、$v in cal(B)_q$，则 $[u, v] in cal(B)_(p + q - 2)$。特征零时 $op("gr") cal(B) A$ 同构于多项式环，故 $A$ 为整环；当 $sigma$ 有限时 $op("gr") cal(B) A$ 的 Krull 维数为 $2 abs(sigma)$。

对滤过代数 $A$ 的模滤过 $Gamma$，若 $Gamma$ 穷竭且 $op("gr") Gamma M$ 在 $op("gr") F A$ 上有限生成，则称 $Gamma$ 为好滤过。模 $M$ 上存在好滤过当且仅当 $M$ 有限生成；任意两个好滤过有界等价。对几乎交换滤过代数，$op("gr") F A$ 中零化子理想的根 $J(M)$ 与好滤过的选取无关。

#theorem[Bernstein 不等式][设 $K$ 为特征零域，$Gamma$ 为左 $A$-模 $M$ 上的 Bernstein 模滤过，各步有限维且 $Gamma_0 != 0$。若存在 $C, k_0$ 使 $"dim"_K Gamma_k <= C (k + 1)^d$ 对一切 $k >= k_0$ 成立，则 $C >= 1$ 且 $abs(sigma) <= d$。若 $Gamma$ 有 Hilbert–Bernstein 多项式 $chi$，则 $abs(sigma) <= "deg" chi <= 2 abs(sigma)$。]

#proof[Joseph 引理给出单射 $cal(B)_k -> op("Hom")_K (Gamma_k, Gamma_(2 k))$，再用 $cal(B)_k$ 的维数 $binom(2 abs(sigma) + k, 2 abs(sigma))$ 的多项式增长下界。]

若穷竭的 Bernstein 模滤过各步有限维且满足 $"dim"_K Gamma_k <= C (k + 1)^(abs(sigma))$，则称 $M$ 为全纯模。全纯模是 Noetherian 且有限生成的，其子模仍全纯，全纯性在短正合列的三项之间相互等价。严格滤过的短正合列上 Bernstein 重数可加；重数在有界等价的滤过之间不变，并为正整数。多项式环 $K[x_i]$ 以总次数滤过是全纯的单 $A$-模，$A$ 自身作为左模则不是全纯的。特征零假设不可去：在正特征 $p$ 下，截断多项式代数 $bb(F)_p [X] / (X^p)$ 上的常值满滤过使 Bernstein 不等式失效。

== 导出范畴、相对微分与除子

设 $cal(A)$ 为阿贝尔范畴。对象性质 $P$ 称为弱 Serre 类，如果它对同构封闭、包含零对象，并对核、余核与扩张封闭；此时满足 $P$ 的对象构成阿贝尔全子范畴。

#definition[上同调子范畴][设 $P$ 为弱 Serre 类。$D(cal(A))$ 中所有上同调对象都满足 $P$ 的复形构成子范畴 $cal(D)_P(cal(A))$，它与有界下、有界上、有界导出范畴的交分别记作 $cal(D)_P^+$、$cal(D)_P^-$、$cal(D)_P^b$。]

成员性对平移不变，典范截断保持它，且 $E[m]$ 属于 $cal(D)_P$ 当且仅当 $E$ 满足 $P$，故 $cal(D)_P$ 是严格满三角子范畴并继承典范 $t$-结构。

#theorem[上同调子范畴的心][$P$ 的全子范畴与 $cal(D)_P(cal(A))$ 上诱导的 $t$-结构的心加法等价。]

#proof[诱导的心的对象，恰是同时位于 $cal(D)^(<= 0)$ 与 $cal(D)^(>= 0)$ 且零次上同调满足 $P$ 的复形；把 $E$ 送到集中在零次的复形给出两个方向的函子。]

对任意概形 $X$，拟凝聚层在短正合列中封闭，因而构成弱 Serre 类，这里不需要 Noether 或准紧假设。相应的导出子范畴及其有界变体在 Zariski 开覆盖下是局部的；拟凝聚层范畴自身是阿贝尔范畴，而仿射情形给出它与环上模的导出范畴之间的三角等价。不过拟凝聚层一般不是 Serre 类：取局部整环 $R$ 与非零非单位元 $omega$，零延拓函子关于主开集 $D(omega)$ 的余单位是单射，其源却不是拟凝聚层。

#theorem[完美性与奇异范畴的消失][设 $cal(A)$ 为有足够多投射对象、且每个对象的投射维数有限的阿贝尔范畴。则 $D^b(cal(A))$ 的每个对象都是完美的，奇异范畴 $D_"sg"(cal(A)) = D^b(cal(A)) \/ "Perf"(cal(A))$ 的每个态射空间都只含零元。特别地，若 $A$ 为整体维数有限的左 Noether 环，则有限生成 $A$-模的有界导出范畴与完美复形范畴相同。]

#proof[对象在 Verdier 商函子下消失，当且仅当它属于完美对象生成的厚子范畴；有界投射分解即给出所需的完美性。]

反之，对偶数环 $k[epsilon]$，短正合列 $0 -> k -> k[epsilon] -> k -> 0$ 在奇异范畴中给出同构 $Q(k[0]) tilde.eq Q(k[0])[1]$，迭代得到以 $2$ 为周期的平移同构；剩余模不是完美对象，故 $Q(k[0])$ 非零且自同态空间非平凡。

#definition[相对微分层][设 $f : X -> S$ 为概形态射。$cal(O)_X$-模 $cal(Omega)_(X\/S)$ 连同 $S$-导数 $d : cal(O)_X -> cal(Omega)_(X\/S)$ 称为 $f$ 的相对 Kähler 微分层，如果对任意 $cal(O)_X$-模 $M$，模同态 $cal(Omega)_(X\/S) -> M$ 与 $S$-导数 $cal(O)_X -> M$ 一一对应。]

它由预层上的泛导数层化得到，与开浸入的限制相容，在仿射情形化为代数的 Kähler 微分，茎由局部环的 Kähler 微分给出。开浸入的相对微分为零；对任意态射它是拟凝聚的，局部有限型时有限型，光滑时有限局部自由，光滑且相对维数为 $n$ 时秩为 $n$。

#theorem[下余切函子与 Tjurina 代数][设 $A -> B -> C$ 为交换环的塔，$M$ 为 $C$-模。则六项序列 $0 -> T^0(C\/B, M) -> T^0(C\/A, M) -> T^0(B\/A, M) -> T^1(C\/B, M) -> T^1(C\/A, M) -> T^1(B\/A, M)$ 正合，其中 $T^0(B\/A, M) = "Der"_A(B, M)$，$T^1(B\/A, M)$ 是 $A$-扩张类群。若 $B = k[X_i : i in sigma]\/(f)$ 且 $f$ 为非零因子，则 $T^1(B\/k, B)$ 与 Tjurina 代数 $B\/(partial f \/ partial X_i)$ 同构，相应展示模型的 $T^2$ 为零。]

#proof[连接同态由扩张的拉回与拼接给出。超曲面情形中 $T^1$ 的类由关系 $f$ 的导数刻画，故等同于 Jacobi 理想生成的商。]

设 $X$ 为局部 Noether 正规整概形。Krull 的高度一交定理说，Noether 整闭环等于它在各高度一素理想处局部化的交。由此得到 Hartogs 原理：在非空开集 $U$ 上，若有理函数在每个余维数一点处阶数非负，则它在 $U$ 上正则；若有理单位在这些点处阶数为零，则它来自 $Gamma(X, U)^times$。

#theorem[Weil–Cartier 比较][设 $X$ 为 Noether 正规整概形。局部主 Weil 除子与 Cartier 除子一一对应，在此对应下 $cal(O)_X(D) tilde.eq cal(O)_X(D_"Weil")$，有效性与各点处的阶互相保持，故 $"CaCl"(X) arrow.r.hook "Cl"(X)$ 为单射。若 $X$ 局部阶乘，则 $"Cl"(X) tilde.eq "CaCl"(X) tilde.eq "Pic"(X)$。]

#proof[正规性保证余维数一的茎是离散赋值环，于是局部方程与局部阶互相决定，粘合的唯一性即 Hartogs 型论证。]

开子概形 $U subset X$ 上的限制 $"Div"(X) arrow.r.twohead "Div"(U)$ 是分裂满射，其核由 $U$ 外的素除子生成，Nagata 的局部化序列因而给出满射 $"Cl"(X) arrow.r.twohead "Cl"(U)$。沿整概形之间的支配态射，局部有理方程的拉回唯一地粘成 Cartier 除子，并诱导类群与 Picard 群上的同态。取有理或实系数时，Weil 除子有保序嵌入 $"Div" subset "Div"_bb(Q) subset "Div"_bb(R)$，逐系数的下取整与分数部分满足 $ceil(-D) = -floor(D)$ 与 $floor(D) + {D} = D$。

设 $b : L times M -> bb(Z)$ 为加法交换群之间的双线性配对。数值商的有理与实标量扩张维数相同，由 $M$ 的子集生成的 Mori 锥与对偶的 nef 锥互为对偶锥；Kleiman–Snapper 多项式沿射线满足 $lim_(m -> infinity) P(m v) \/ m^d = P_d(v)$，故当 $P_d(v) > 0$ 时最终为正。

概形态射 $c : X -> Y$ 称为收缩，如果它是拓扑商映射且每个开集上的截面环映射为同构，等价地 $cal(O)_Y -> c_* cal(O)_X$ 为同构。收缩是范畴商：态射 $Y -> Z$ 与在 $c$ 的纤维上取常值的态射 $X -> Z$ 一一对应，且这一条件可在代数闭域的几何点上检验。射影直线到 $"Spec" R$ 的投影在非平凡环上是收缩却不是单射。

最后，正规簇的每个非正则点余维数至少为 $2$。光滑态射 $f : X -> S$ 沿可逆层 $L$ 的一阶 jet 层 $J^1_(X\/S)(L)$ 是秩为相对维数加 $1$ 的有限局部自由层。

== 平面分拆的 MacMahon 级数、Du Val 奇点与椭圆曲线的算术

三维 Young 图是 $bb(N)^3$ 中按坐标逐点偏序向下闭的有限子集，平面分拆是 $bb(N)^2$ 上有限支撑、对两个变量均弱递减的函数，二者由列高互相确定。沿反对角线切片，平面分拆恰对应有限支撑的交错 Young 图链，且切片保体积；盒 $a times b times c$ 中的平面分拆又与矩形半标准 Young 表一一对应。记 Young 图 $nu$ 的 Maya 珠集为 $S(nu) = lr(\{ nu_j - j - 1 | j in bb(N) \})$，则行交错等价于各列长度之差至多为 $1$，而格与边序列的钩反转之间有自然双射。

对任意交换环 $R$，记 $M_R(X) = product_(m >= 1) (1 - X^m)^(-m)$，称为 MacMahon 级数。

#theorem[MacMahon 定理][体积为 $n$ 的平面分拆个数等于 $M_R(X)$ 的第 $n$ 项系数；盒中平面分拆的个数满足
$ |"PP"(a, b, c)| product_(i < a) product_(j < b) product_(k < c) (i + j + k + 1) = product_(i < a) product_(j < b) product_(k < c) (i + j + k + 2). $]

对角切片把计数化为交错链的计数，盒的情形再化为半标准表；有限截断的系数逐项相同，故取极限即得定理中的等式。

在 $bb(Q)$-代数 $A$ 上，plethystic 指数 $"PExp"$ 与 plethystic 对数 $"PLog"$ 互为逆，给出零常数项级数加法群与主单位乘法群之间的同构；并且 $"PExp"(sum_(m >= 1) m X^m) = M_A(X)$，$M_A(X)$ 的对数的 $X^n$ 项系数为 $frac(1, n) sum_(d divides n) d^2$。在多元形式幂级数环的分式域中，当 $q$ 的常数项为零时，无穷乘积 $(a, q)_infinity = product_(k >= 0) (1 - a q^k)$ 逐系数稳定，并满足 $(a, q)_infinity = (1 - a)(a q, q)_infinity$ 以及 MacMahon 位移方程 $bold(M)(x, q) = bold(M)(x q^(-1), q) (x, q)_infinity$。渐近于三条给定腿的立体分拆由其额外格点唯一确定，其重整化盒计数给出非零的轨形 Donaldson–Thomas 顶点，并具有循环 $C_3$ 对称性。

每个仿射单线 Dynkin 型 $Gamma$ 带有 Coxeter 数 $h(Gamma)$，即 $A_n$ 取 $n + 1$，$D_n$ 取 $2n - 2$，$E_6, E_7, E_8$ 分别取 $12, 18, 30$，并附有 Du Val 多项式 $f_Gamma in R[X_0, X_1, X_2]$ 与权向量 $(w_0, w_1, w_2)$。有限型 Cartan 矩阵都有显式的有理逆，极小节点处的一列乘以公分母后是正整数且有界，$E_8$ 的逆甚至为整值矩阵；对角元为 $-2$、非对角元非负的对称整数矩阵若不是整体负定的，则存在非负的 nef 权。

#theorem[Du Val 奇点的拟齐次性][对每个有效类型，$f_Gamma$ 关于 $(w_0, w_1, w_2)$ 加权齐次，加权次数为 $d(Gamma)$，且
$ frac(w_0 + w_1 + w_2, d(Gamma)) = 1 + frac(1, h(Gamma)), quad frac(w_1 + w_2, d(Gamma)) = frac(1, 2) + frac(1, h(Gamma)). $
在特征零的整环上，原点是 $f_Gamma$ 与其全部一阶形式偏导数的唯一公共零点。]

设 $X$ 为任意概形。有效 Cartier 除子即局部由正则元生成的理想层，它们在理想层乘法下构成可消去的交换幺半群，单位元是空除子。以 $(J : I)$ 记理想层 $J$ 对有效 Cartier 除子 $I$ 的商理想层，则 $I K subset.eq J$ 当且仅当 $K subset.eq (J : I)$，且 $(I K : I) = K$；若 $J subset.eq I$ 且二者均为有效 Cartier 除子，则 $(J : I)$ 仍是有效 Cartier 除子，其线丛类为 $[J] dot [I]^(-1)$。

#proposition[除子线丛与线性系统][有效 Cartier 除子 $D$ 给出可逆层 $cal(O)_X(D)$，其 Picard 类为 $[I]^(-1)$，并带有正则的典范全局截面 $s_D$；$s_D$ 的零点理想层恰为 $I$，其非消失轨迹为 $X without "supp"(D)$。同一可逆层 $L$ 的两个正则全局截面截出同一除子，当且仅当它们相差唯一的全局单位；于是 $L$ 的正则全局截面模全局单位的轨道，与 Picard 类等于 $[L]$ 的有效 Cartier 除子一一对应。]

Hesse 三次曲线束 $U^3 + V^3 + W^3 = 3 mu U V W$ 在 $3$ 与 $mu^3 - 1$ 均为单位时是椭圆曲线；其九个基点拐点在 $3 != 0$ 时两两不同，$j$ 不变量为 $frac(27 mu^3 (mu^3 + 8)^3, (mu^3 - 1)^3)$，并经线性坐标变换同构于相应的 Weierstrass 模型。

#theorem[有限域上的精确 $2$-下降][设 $F$ 为奇特征有限域，$W : y^2 = f(x)$，$k$ 为 $f$ 的首一不可约因子个数。则平方类群的阶为 $2^k$，范数核的阶为 $2^(k - 1)$，而下降映射 $W(F) -> W.M$ 的像恰为整个范数核。]

三次扩张的范数在标量上给出右逆，故范数满射，计数即得前两式；精确性则由对每个范数平凡的平方类显式构造原像得到。

对数域 $K$ 上的椭圆曲线，成立 $2^(op("rank") W(K)) op("card") W(K)[2] op("card") "Sha"(W/K)[2] = op("card") "Sel"_2(W/K)$；特别地，当 $2$-Selmer 群的阶等于 $2$-挠子群的阶时秩为零。在良奇素点处，局部下降像由 Henselian 平方提升刻画。常数 $j$ 曲线 $y^2 = x^3 + A x$ 与 $y^2 = x^3 + B$ 的保基点自同构群分别是四次与六次单位根群，并分别带有 $bb(Z)[i]$ 与 $bb(Z)[omega]$ 的作用，故其有理点群的秩为偶数。

#theorem[二次扭曲的迹与点数][设 $F$ 为有限域，$L$ 为 $F$ 的可分二次扩张。则 $W^L$ 的 Frobenius 迹为 $-a_q(W)$，其射影点数为 $q + 1 + a_q(W)$，第 $n$ 个幂迹为 $(-1)^n$ 乘以原来的幂迹；相应 zeta 函数的分子由 $1 - a_q X + q X^2$ 变为 $1 + a_q X + q X^2$。]

#proof[Frobenius 特征值在二次扩张上取共轭，故扭曲使迹变号，点数与 zeta 函数随之改变。]

$bb(Q)$ 上的半稳定 Szpiro 猜想断言 $|Delta_(min)(E)| <= C N_E^(6 + epsilon)$，其中 $N_E = op("rad")(|Delta_(min)(E)|)$；将其分别施于 Frey 曲线及其 $2$-同源商的极小模型，即得 $3/2$ 与 $6/5$ 指数的界。素数级模曲线 $X_1(p)$ 的尖点除子类群由素数级 Siegel 单位生成，其阶由 Takagi 尖点类数公式给出。

== 旗流形、Schubert 演算与计数几何

设 $K$ 为除环，$V$ 为其上 $n$ 维左向量空间。$V$ 中的一条完全旗是子空间链
$F_0 subset.eq F_1 subset.eq dots.c subset.eq F_n$，满足 $F_0 = 0$、$F_n = V$ 且 $dim_K F_i = i$；只取定若干维数 $d_1 <= dots.c <= d_r$ 的子空间链称为部分旗。

#definition[旗流形][
记 $"Fl"_n(V)$ 为完全旗的集合，$"Fl"(d; V)$ 为维数型为 $d$ 的部分旗的集合。线性同构诱导旗集合之间的双射，单调的指标映射诱导遗忘映射 $"Fl"_n(V) -> "Fl"(d; V)$。标准基给出标准旗 $F^"std"$，它在 $"GL"_n(K)$ 中的稳定子恰为上三角 Borel 子群 $B_n(K)$，于是有等变双射 $"GL"_n(K) / B_n(K) tilde.eq "Fl"_n(K^n)$。当 $dim_K V = 2$ 时，取 $F_1$ 给出 $"Fl"_2(V) tilde.eq P(V)$。]

旗流形最基本的分层是 Bruhat 分解。

#theorem[Bruhat 分解与仿射铺砌][
设 $K$ 为域。对 $w in S_n$，令 $C_w$ 为 $B_n(K) w B_n(K)$ 在 $"Fl"_n(K^n)$ 中的像，则
$ "Fl"_n(K^n) = union.sq.big_(w in S_n) C_w $，
每个 $C_w$ 由 $w^(-1)$ 的逆序位置上的自由坐标参数化，因而同胚于 $K^(ell(w))$。在由 $"GL"_n(K)$ 上仿射 Zariski 拓扑余诱导的旗拓扑下，$C_w$ 局部闭，Schubert 簇 $X_w = union.big_(u <= w) C_u$ 闭，相交维数条件 $r <= dim_K (F_p inter W)$ 定义的轨迹也闭。以相反的标准旗 $E'$ 定义 $X^u = X_(w_0 u)(E')$，则 Richardson 簇 $X_w^u = X_w inter X^u$ 非空当且仅当 $w <= u$。相反 Borel 图卡 $M_w(x) = P_w L_w(x)$ 把坐标空间 $K^(cal(P)_w)$ 同胚地映到开图卡 $cal(N)_w$，故 Bruhat 分解给出一条仿射铺砌。]

对任意 Tits 系统 $(G, B, T, S)$ 与 $J subset S$，抛物 Schubert 胞腔 $C_w^(P_J)$ 是 $B w B$ 在 $G / P_J$ 中的像，两个胞腔相等当且仅当代表元相差 $W_J$ 中的元素，故 $G / P_J = union.sq.big_(w in W^J) C_w^(P_J)$。沿单反射词 $omega = (s_1, dots, s_m)$ 作秩一抛物子群的乘积，有 $P_(s_1) dots.c P_(s_m) B = union.big_(v) B v B$，其中 $v$ 遍历 $omega$ 的子词乘积；投影到 $G / P_J$ 即得 Bott–Samelson 胞腔的不交并。

在 Grassmann 簇上，Schubert 胞腔由 $k times m$ 矩形内的 Young 图 $lambda in cal(B)(k, m)$ 标记。$cal(B)(k,m)$ 与 $k$ 元子集之间有双射 $lambda |-> lr(\{ m + i - lambda_i : 0 <= i < k \})$，故其个数为 $binom(k+m, k)$；补形 $square_(k,m) / lambda$ 上恰有一个 Littlewood–Richardson 填表。给定 $V$ 的有序基 $b$，既约阶梯形坐标给出开胞腔 $Omega_lambda(b)$，它同胚于 $K^(k m - |lambda|)$，这些胞腔两两不交并覆盖 $k$ 维子空间的全体。带符号的 Plücker 变量 $p_sigma$ 在矩阵的子式上取到相应行列式，故所有二次 Plücker 多项式在子式上恒为零；在 $D_+(p_(J_0))$ 上，去齐次化的 Plücker 坐标环同构于自由多项式环。对子空间 $W subset K^n$，$dim W = r+1$，在 $W$ 上恒为零的 $d$ 次齐次型构成 $I_d(W)$，其维数恰为 $binom(n-1+d, d) - binom(d+r, r)$，与基的选取无关。

#theorem[Schubert 环][
设 $R$ 为交换环，$Lambda_k(R)$ 为 $k$ 个变量的对称多项式环。商环
$ cal(S)_(k,m)(R) = Lambda_k(R) / lr(chevron.l h_d : d > m chevron.r) $
是以 Schubert 类 $sigma_lambda$（$lambda in cal(B)(k,m)$）为自由基的 $R$-模，秩为 $binom(k+m,k)$，并有 Borel 表示。乘积由 Giambelli 公式
$ sigma_lambda = det(sigma_(lambda_i - i + j))_(0 <= i,j < k) $、
Pieri 规则与 Littlewood–Richardson 公式
$ sigma_lambda sigma_mu = sum_(nu in cal(B)(k,m)) abs("LR"(lambda, nu, mu)) sigma_nu $
给出；取 $square_(k,m)$ 的坐标作次数泛函，则 $op("deg")_(k,m)(sigma_lambda sigma_(mu^∨)) = delta_(lambda,mu)$。

等变情形中，双 Schubert 多项式由 $frak(S)_w(x; -t) = partial_(w^(-1) w_0) Delta_n$ 定义，它在环面不动点 $v$ 处的取值即等变类 $X_w^T$ 在 $v$ 处的取值。若 $w$ 不小于等于 $v$，则该取值为零；对角限制是 $w$ 的逆序集上相应权之差的乘积，因而非零。]

#theorem[计数公式][
$sigma_1$ 的 $k m$ 次幂在 Schubert 基下展开为 $sum_(nu in cal(B)(k,m), |nu| = k m) f^nu sigma_nu$，故 Plücker 度 $op("deg")_(k,m)(sigma_1^(k m))$ 等于矩形 $square_(k,m)$ 的标准 Young 填表数；特别地，$"Gr"(2, m+2)$ 的 Plücker 度是第 $m$ 个 Catalan 数。记 $gamma_(m,d)$ 为 $P^(m+1)$ 中 $d$ 次超曲面上直线族的类，则 $op("deg")_(2,m)(gamma_(m,d)) = 0$，除非 $2m = d+1$，并且 $op("deg")_(2,1)(gamma_(1,1)) = 1$、$op("deg")_(2,2)(gamma_(2,3)) = 27$、$op("deg")_(2,3)(gamma_(3,5)) = 2875$。在 $"Gr"(2, m+2)$ 上还有两行 Giambelli 公式 $sigma_(a,b) = sigma_a sigma_b - sigma_(a+1) sigma_(b-1)$、等式 $op("deg")_(2,m)(sigma_1^(2(m-r)) sigma_(1,1)^r) = C_(m-r)$，以及把 $sigma_1^(2k) sigma_2^(m-k)$ 的次数写成 Catalan 数交错二项式和的 Oliveira 公式。]

#theorem[Ax–Grothendieck 定理][
设 $R$ 为 Noetherian Jacobson 环，其极大理想均有有限剩余域，$X$ 为 $R$ 上有限型的概形。若 $R$-态射 $f : X -> X$ 在闭点上单射，则 $f$ 在全部点上满射，并在闭点上为双射。特别地，这对 $R = bb(Z)$ 成立。]

#remark[其他构造][
在 $P^(binom(n,2)-1)$ 中，秩不超过 $2r$ 的斜对称矩阵的退化轨迹余维数为 $binom(n-2r,2)$，其次数为
$ frac(product_(i=0)^(k-2) binom(n+i, k-1-i), product_(i=0)^(k-2) binom(2i+2, i+1)) $，
其中 $k = n-2r$；它也等于阶梯形 Young 图 $delta_(k-1)$ 的有界半标准填表数除以 $2^(binom(k,2))$。Hessenberg 簇 $"Hess"(A,h)$ 在旗 Zariski 拓扑下闭，并有 $U(n) / T^n$ 中的紧模型；对单射的实谱 $Lambda$，轨道空间 $"Hess"_h(Lambda) / T^n$ 与阶梯形矩阵空间 $M_h(Lambda) / T^n$ 同胚。在无限域上，$"GL"_n(K)$、上三角群与每个秩一极小抛物子群都是 Zariski 不可约的。稳定映射的预期虚拟维数为 $(1-g)(d-3) + c + n$，无标记情形对一切 $g$ 与次数恒为零当且仅当 $d = 3$ 且 $r = 0$；沿双图的两种粘合维数各亏缺 $d-1$，遗忘一个标记点则维数减 $1$。有理函数域有极化 $K(X) = K_+ plus.o K_-$，其中 $K_+$ 为 Laurent 多项式；$q |-> q^m$ 诱导形式幂级数与 Laurent 级数的自同构，主部消去恒等式的常数项为 $(m-1)/(2m)$ 及其变体。]

== 特殊酉群的 Weyl 室、乘法 Horn 问题与几何局部性质

设 $n$ 为自然数，$"SU"(n)$ 为 $n$ 阶特殊酉群。

#definition[基本 Weyl 室][
基本 Weyl 室 $Delta(n) subset.eq bb(R)^n$ 由满足下列条件的实 $n$ 元组 $alpha$ 组成：$alpha$ 关于下标单调不增；对任意 $i, j$ 有 $alpha_i - alpha_j <= 1$；且 $sum_i alpha_i = 0$。
]

$Delta(n)$ 是凸的紧集，其中每个坐标满足 $abs(alpha_i) <= (n-1)/n < 1$，而对任意下标子集 $I$ 有 $n sum_(k in I) alpha_k <= abs(I)(n - abs(I))$。对迹为零的 $alpha$，令
$ D(alpha) = "diag"(e^(2 pi i alpha_0), dots, e^(2 pi i alpha_(n-1))) in "SU"(n). $
当 $n = 2$ 时，$theta mapsto (theta/(2 pi), -theta/(2 pi))$ 给出 $[0, pi]$ 与 $Delta(2)$ 之间的同胚。对偶向量 $alpha^*_i = -alpha_(n-1-i)$ 仍属于 $Delta(n)$，且 $D(alpha)$ 的逆与 $D(alpha^*)$ 共轭。

#theorem[共轭分类][
每个 $A in "SU"(n)$ 都与某个 $D(alpha)$（$alpha in Delta(n)$）在 $"SU"(n)$ 中共轭，且这样的 $alpha$ 唯一。因此 $Delta(n)$ 与 $"SU"(n)$ 的共轭类集合之间有典范双射。
]
#proof[
酉矩阵可酉对角化；调整各特征值的整数相位并重新排列，即得单调不增、迹为零的 $alpha$，而对这样的 $alpha$，两两坐标差不超过 $1$ 等价于 $alpha_0 - alpha_(n-1) <= 1$。唯一性来自 $e^(2 pi i t) = 1$ 仅当 $t in bb(Z)$，以及 $Delta(n)$ 内坐标差的界。
]

设 $R$ 为交换环。Siebert–Tian 小量子 Schubert 环 $cal(Q)cal(S)_(k,m)(R)$ 是 $k$ 个变量的对称多项式环 $Lambda_k(R[q])$ 对理想
$ (h_d : m < d < k+m) + (h_(k+m) - (-1)^(k-1) q) $
的商，Schubert 类 $sigma^q_mu$ 是 Schur 函数的像。当 $k, m > 0$ 时有 Wronski 周期性 $sigma^q_(k+m+d) = (-1)^(k-1) q sigma^q_d$（$d >= -(k-1)$）及其迭代形式，量子 Giambelli 公式把 $sigma^q_mu$ 写成特殊类的行列式。令 $q = 0$ 的经典特化是满射，其核是由 $q$ 生成的主理想，故商环同构于经典 Schubert 环；$sigma^q_lambda$（$lambda$ 取遍 $k times m$ 矩形内的图形）构成自由 $R[q]$-模基，秩为 $binom(k+m, k)$。

$"Gr"(r, n)$ 上的亏格零 Gromov–Witten 不变量 $lr(chevron.l sigma_(I_0), dots, sigma_(I_(s-1)) chevron.r)_d$ 是量子 Schubert 基下展开式的 $q^d$ 系数，它关于插入对称，且除非 $sum_j abs(lambda(I_j)) = r(n-r) + n d$ 否则为零。对 $alpha in (bb(R)^n)^s$，量子 Horn 条件是：对所有 $0 < r < n$、所有次数 $d$ 与所有 $r$ 元子集族 $(I_j)$，只要相应的不变量等于 $1$，就有由各 $alpha_j$ 在 $I_j$ 上的坐标之和给出的一个线性不等式。由余维数选择规则，这些不等式中只需检查 $d <= s r (n-r)$ 的有限多个次数。乘法 Horn 轨迹 $cal(H)(n,s) subset.eq Delta(n)^s$ 由可实现性刻画：存在 $A_0, dots, A_(s-1) in "SU"(n)$，每个 $A_j$ 属于 $alpha_j$ 对应的共轭类，且 $A_0 A_1 dots A_(s-1) = 1$。它是含零元组的紧集。

#theorem[乘法 Horn 定理][
假设 Agnihotri–Woodward 乘法 Horn 性质成立，则 $alpha in cal(H)(n,s)$ 当且仅当 $alpha$ 满足量子 Horn 条件；特别地，$cal(H)(n,s)$ 是凸集。
]

当 $n <= 1$、$s = 0$ 或 $s = 1$ 时该性质无条件成立；秩 $2$ 的中心三元组表明正次数的量子不等式不可省略。

设 $lr(chevron.l thin, thin chevron.r) : M times Lambda -> k$ 为取值于全序交换环的权配对。对非空有限支集 $S subset.eq M$，Hilbert–Mumford 极小权为 $mu(S, lambda) = min_(m in S) lr(chevron.l m, lambda chevron.r)$；$S$ 称为配对半稳定的，若对所有 $lambda$ 有 $mu(S, lambda) <= 0$，稳定、严格半稳定与不稳定的变体照此给出。Mumford 极大权在每个凸子集上是凸函数。若非负权 $w$ 在 $S$ 上满足 $sum_m w(m) lr(chevron.l m, lambda chevron.r) = 0$（对所有 $lambda$）且 $sum_m w(m) > 0$，则 $S$ 半稳定；处处严格为正的权与相应的严格条件给出稳定性。对 $"SL"_2$ 的对角一参数子群，权配对为 $lr(chevron.l j, r chevron.r)_d = (d - 2j) r$，$d$ 次二元形式的单项式支集半稳定当且仅当它含有下标 $j_-, j_+$ 使 $2 j_- <= d <= 2 j_+$；例如 $X_0^2 + X_1^2$ 稳定，$X_0 X_1$ 严格半稳定，$X_0^2$ 不稳定。

设 $k$ 为交换环，$A$ 为交换 $k$-代数，$Omega_(A slash k)$ 为 Kähler 微分模。存在唯一的 $k$-线性外微分 $d : Omega_(A slash k) -> and.big^2_A Omega_(A slash k)$，满足 $d(a omega) = (upright(d) a) and omega + a thin d omega$。对导子 $v, w$ 的双向量收缩满足 Cartan–Palais 对偶
$ lr(chevron.l d omega, v and w chevron.r) = v(lr(chevron.l omega, w chevron.r)) - w(lr(chevron.l omega, v chevron.r)) - lr(chevron.l omega, [v, w] chevron.r). $
若 $F$ 是导子模的 $A$-子模，则被 $F$ 中每个导子零化的 $1$-形式构成余法向子模 $N_F^*$，由它生成的二次外理想被 $F$ 中任意两个导子的收缩零化。

设 $R$ 为交换环。交换 $R$-代数 $A$ 称为几何连通的（相应地几何不可约、几何约化），若对 $R$ 上每个域 $K$，$K times.o_R A$ 的素谱连通（相应地不可约、约化）。这些代数条件与相应概形态射的几何性质等价，并对局部化与多项式扩张封闭；几何连通性对张量积与单射同态下降。

#theorem[几何性质的域扩张判据][
设 $k$ 为域，$f : X -> "Spec" k$ 为概形态射。在适当的无有限性或约化假设下：$f$ 几何连通，当且仅当在 $k^("alg")$、$k^("sep")$ 或某个可分闭扩张 $Omega$ 上基变换后连通；几何不可约有同样的三种判据；$f$ 几何约化，当且仅当在 $k^("alg")$、某个代数闭扩张 $Omega$、$k$ 的完美闭包或每个有限纯不可分扩张上基变换后约化；几何整可由 $k^("alg")$ 上的整性或 $k^("sep")$ 上的不可约性与约化性刻画。特别地，完美域上几何约化等价于约化，代数闭域上几何整等价于整。
]

纯不可分扩张诱导的谱态射是泛同胚，故基变换保持连通分支与不可约分支。在域上，几何约化（相应地几何连通、几何整）概形与约化（连通、整）概形的纤维积仍是约化（连通、整）的，无需 Noetherian 或有限性假设。

环的性质 $Q$ 称为仿射局部的，若它对同构封闭、对主局部化保持，并沿生成单位理想的有限集的主开覆盖下降；主局部化闭包算子是到仿射局部性质的幂等左伴随。

#theorem[仿射交流定理][
环的仿射局部性质与概形的 Zariski 局部性质之间有保序同构：正向把 $Q$ 送到“$X$ 的每个仿射开子概形的坐标代数满足 $Q$”，反向把 $P$ 送到 $R mapsto P("Spec" R)$。
]

若 $L$ 对同构封闭，则“$R$ 在每个素理想处的局部化满足 $L$”是仿射局部的，而“$X$ 的每个茎满足 $L$”是 Zariski 局部的，二者经上述对应互为对应。由此得到约化、局部 Noetherian、局部 Artin、正规、正则与 Cohen–Macaulay 概形分别对应约化环、Noetherian 环、Artin 环、正规环、正则环与 Cohen–Macaulay 环。

== 格拉斯曼概形与群概形

设 $R$ 为交换环，$M$ 为 $R$-模，$k$ 为自然数。采用商的约定，秩 $k$ 的格拉斯曼函子把 $R$-代数 $A$ 送到 $A times.o_R M$ 的秩 $k$ 局部自由商所成的集合；用标准仿射坐标图把它粘合起来，便得到 $R$ 上的格拉斯曼概形。

#definition[格拉斯曼概形][设 $R$ 为交换环，$M$ 为 $R$-模，$k in bb(N)$。$"Spec" R$ 上的概形 $G(k, M)$ 表示这样的函子：把 $R$-代数 $A$ 送到 $A times.o_R M$ 的子模 $N$ 所成的集合，其中商模 $(A times.o_R M) slash N$ 有限投射，并且在每个素理想处的茎秩都等于 $k$。]

坐标图由 $M$ 中的 $k$ 元组给出，其坐标代数由该元组生成的行列式关系决定。

#lemma[坐标图的结构][对每个 $x = (x_1, dots, x_k) in M^k$ 有一个开浸入的坐标图 $U_x arrow.r.hook G(k, M)$。若 $x$ 的两个分量相等，即 $x$ 不是单射，则 $U_x$ 为空。若 $M$ 有由 $n$ 个元素组成的基，且 $x$ 取自其中 $k$ 个基向量，则 $U_x$ 是 $"Spec" R$ 上的相对仿射空间，坐标环是 $k(n-k)$ 元多项式环。]

#theorem[光滑性与整性][设 $M$ 有由 $n$ 个元素组成的有限基，且 $k <= n$。则结构态射 $G(k, M) -> "Spec" R$ 光滑，相对维数为 $k(n-k)$；当 $R$ 为整环时，$G(k, M)$ 是整概形。每个点都落在某个坐标图 $U_x$ 之中。]

#proof[由基的情形把各坐标图写成相对仿射空间。光滑性于是局部地由仿射空间的光滑性得到；整性则由各坐标环是整环且两两交叠非空推出。]

函子性同样是直接的。线性同构 $M arrow.l.r.double M'$ 诱导概形同构 $G(k, M) arrow.l.r.double G(k, M')$。对满的线性映射 $f : M arrow.r.twohead M'$，把 $N'$ 送到 $f^(-1)(N')$ 的拉回给出闭浸入 $G(k, M') arrow.r.hook G(k, M)$，其核理想层由 $op("ker") f$ 的消失轨迹给出；特别地，$G(k, M')$ 典范地等同于 $G(k, M)$ 中由 $op("ker") f$ 切出的闭子概形，而 $G(k, M slash K)$ 也是如此。基变换亦相容：对任意 $R$-代数 $S$，$G(k, S times.o_R M)$ 典范同构于 $G(k, M)$ 与 $"Spec" S$ 在 $"Spec" R$ 上的纤维积。

#theorem[秩一与极端秩][对任意交换环 $R$ 与 $R$-模 $M$，有典范同构 $G(1, M) arrow.l.r.double "Proj" op("Sym")_R M$，它由坐标图与一次齐次元素处的零次局部化的等同粘合而成。此外 $G(0, M)$ 恒同构于 $"Spec" R$；若 $M$ 有限投射且茎秩恒为 $n$，则 $G(n, M)$ 也同构于 $"Spec" R$。]

#theorem[格拉斯曼对偶][设 $M$ 为有限生成投射 $R$-模，在每个素理想处的茎秩均为 $n$，且 $k <= n$。把 $N$ 送到限制在 $N$ 上为零的线性泛函所成的子模，给出 $G(k, M)$ 与 $G(n - k, M^*)$ 之间的典范同构。特别地，$G(n - 1, M)$ 典范同构于 $"Proj" op("Sym")_R M^*$。]

#proof[点态的对偶由把 $A times.o_R M^*$ 限制到 $N$ 上得到，其核的茎秩为 $n-k$。两个方向的复合由有限投射模的双对偶求值等同给出，并由此粘合成概形同构。]

现在转向群概形。设 $S$ 为概形，$G$ 为 $S$ 上的群概形。闭子群概形在概形论的交下构成交半格；当 $G$ 在 $S$ 上分离时，它还有最小元。开子群概形同样构成交半格，并且沿任意同态的拉回保持二元交。

#theorem[开子群概形判别][设 $j : H arrow.r.hook G$ 是 $S$ 上的开浸入。若单位的像、限制后的乘法的像与限制后的取逆的像都落在 $H$ 中，则 $H$ 上存在唯一的、与 $j$ 相容的群概形结构。交换群概形的开子群概形仍是交换的。]

#theorem[域上的开子群概形][设 $K$ 为域。若群概形同态 $j : H -> G$ 的底层态射是开浸入，则它自动是闭浸入，其像既开又闭。因此在域上，开子群概形可以自然地看作闭子群概形，并且这一对应保持交与拉回。]

#theorem[恒等分支][设 $K$ 为域，$G$ 为 $"Spec" K$ 上局部连通的群概形。包含单位元的连通分支是 $G$ 的既开又闭的子群概形，记作 $G^0$。它是 $G$ 的最小开子群概形，并且任何来自连通群概形的同态都唯一地穿过 $G^0$。此外 $G^0$ 是正规子群概形，其结构态射几何连通；$G^0 = G$ 当且仅当 $G$ 连通。]

#proof[局部有限型概形在局部诺特底上是局部连通的，故连通分支是开集。乘法与取逆把含单位的连通分支仍映入其中，由开子群概形判别即得群结构。几何连通性来自带 $K$-有理截面的连通概形是几何连通的这一事实。]

最后考虑有限局部自由交换仿射群概形。设 $R$ 为交换环，这类群概形在 $"Spec" R$ 上构成具有零对象的范畴，其中所有态射自动有限且局部有限呈示。

#theorem[Cartier 对偶的正合性][设 $f : G -> H$ 是 $"Spec" R$ 上有限局部自由交换仿射群概形的平坦满同态。则 $f$ 是其 Cartier 对偶的核包含的余核，而 $f$ 的 Cartier 对偶是闭浸入；一般地，平坦同态的核的对偶是余核。于是对每个点 $x$ 有秩公式 $op("rank")_x G^D = op("rank")_x H^D dot op("rank")_x (op("ker") f)^D$。]

分离性可以用右除态射刻画：相对对角线是单位截面沿右除态射的拉回。对局部有限型的群概形同态，非分歧性在平移下齐次。平坦且局部有限呈示的群概形是 étale 的，当且仅当其单位截面是开浸入；于是域上 $G^0$ 平凡当且仅当 $G$ 是 étale 的。例如 $bb(Q)$ 上二次单位根群概形不连通，其恒等分支平凡，而乘法群概形的恒等分支就是它自身。

== 希尔伯特函数的 Macaulay 界、仿射希尔伯特概形与周期域

设 $K$ 为域，$S = K[X_0, dots, X_n]$，对 $S$ 的齐次理想 $I$ 记 $H(S/I, d)$ 为 $S_d / I_d$ 的 $K$-维数。组合的核心是自然数的二项式展开：每个 $c$ 唯一地写成 $c = sum_(i=0)^(d-1) binom(a_i, i+1)$，其中 $a_0 < a_1 < dots < a_(d-1)$。由此定义上增长算子 $c^(chevron.l d chevron.r) = sum_(i=0)^(d-1) binom(a_i + 1, i+2)$ 与下阴影算子 $partial_d (c) = sum_(a_i >= i+1) binom(a_i, i)$；二者都单调，并满足 $binom(m, d)^(chevron.l d chevron.r) = binom(m+1, d+1)$ 及相应的 Pascal 型分解。同一展开给出 Green 的下算子 $c_(chevron.l d chevron.r) = sum_(i=0)^(d-1) binom(a_i - 1, i+1)$ 及其对偶版本。对 $d$-均匀集合族，Kruskal–Katona 定理断言其下阴影至少含 $partial_d$ 个元素，并由反字典序初始段取到等号；Gotzmann 的持续性恒等式则说明，由非增正整数序列给出的 Hilbert 多项式在相邻次数上的取值恰由上增长算子联系。

#theorem[Macaulay 界][
  设 $I$ 为 $S$ 的齐次理想，$d >= 1$，则
  $ H(S/I, d+1) <= H(S/I, d)^(chevron.l d chevron.r). $
  对每个 $c <= binom(n+d, d)$，存在齐次单项式理想 $I$ 使 $H(S/I, d) = c$ 且等号成立。
]

#proof[
  对 $I_d$ 的指数向量集合作两个超平面的坐标压缩，每一步保持基数而不减小向下扩张的基数，反复压缩后得到字典序初始段；而初始段的向下扩张仍是下一次数的初始段，其基数由 Pascal 型分解逐步算出。
]

#theorem[Green 超平面限制定理][
  设 $K$ 的特征为零，$n >= 1$，$d >= 1$，$W subset.eq S_d$ 为子空间。则存在非零多项式 $P in S$，使对每个满足 $P(a) != 0$ 的非零 $a in K^(n+1)$，$W$ 限制到超平面 $sum_i a_i X_i = 0$ 上的像的余维数不超过 $c_(chevron.l d chevron.r)$，其中 $c$ 是 $W$ 在 $S_d$ 中的余维数。
]

证明的思路是取升次反字典序的泛初始理想，它在特征零时强稳定；对强稳定指数集有组合的 Green 界，再由伴随矩阵给出的 Zariski 开特化把这一界拉回一般超平面。对偶下算子给出限制像维数的下界，相应的方向集合是稠密的；去掉一般性条件或取 $d = 0$ 时结论失效。

设 $R$ 为交换环，$S$ 为 $R$-代数。对 $R$-代数 $A$，记 $A$ 与 $S$ 在 $R$ 上的张量积为 $T$。Grassmannian $G_R(k, S)$ 的 $A$-点 $N$ 是 $T$ 的 $A$-子模，使商为秩 $k$ 的有限生成射影模。定义 $N$ 的理想乘法律位 $L(N)$ 为所有 $1 times 1$ 子式理想的和，乘子取遍 $1 times s$，$s in S$。则 $N$ 是某个理想的底层子模，当且仅当 $L(N) = bot$，也当且仅当它对所有左乘 $1 times s$ 封闭；律位与任意基变换交换，并在 $S$ 有限型时有限生成。

#theorem[仿射希尔伯特概形][
  存在闭浸入 $"Hilb"^k_(S/R) arrow.r.hook G_R(k, S)$，其 $A$-点自然同构于 $T$ 中满足如下条件的理想 $I$：$T / I$ 是有限生成射影 $A$-模，且在每个素理想处秩为 $k$。该概形对 $S$ 无条件分离；当 $S$ 作为 $R$-模有限生成时它是固有的。
]

这是把律位在 Grassmannian 的仿射开上粘成理想层得到的。在极端秩处，$"Hilb"^0_(S/R) tilde.eq "Spec" R$，而 $"Hilb"^1_(S/R) tilde.eq "Spec" S$，其 $A$-点即 $R$-代数同态 $S -> A$；但闭浸入一般并不满，例如 $bb(Z)[X]$ 中由取一次项系数的映射之核给出的秩 1 点不在律位上。

设 $I$ 为有限指标集。Siegel 上半空间 $frak(S)_I$ 由虚部逐项正定的复对称 $I times I$ 矩阵 $tau$ 组成。它对锥组合、实对称平移与实合同封闭，其中每个 $tau$ 都可逆，且 Weyl 反演 $tau mapsto -tau^(-1)$ 是对合。

#theorem[Siegel 上半空间与权一周期域][
  $frak(S)_I$ 与标准权一周期域典范等价。矩阵 $tau$ 给出 $bb(Z)^I plus bb(Z)^I$ 上的有效纯权一 Hodge 结构，其 $F^1$ 为 $lr(\{ (tau v, v) | v in bb(C)^I \})$，并被标准辛 Riemann 形式极化；反之，周期域的点 $D$ 给出归一化 Riemann 周期矩阵 $tau(D) in frak(S)_I$。
]

一般地，设 $V$ 带纯 Hodge 结构与极化 $P$。极化形式的无穷小等距构成复 Lie 代数 $frak(g)_bb(C)$，它是权零内部 Hom 结构的纯子结构，并按双次数 $(r, -r)$ 直和分解。Griffiths 水平切空间 $frak(g)^(-1, 1)$ 同构于 $frak(g)_bb(C) inter F^(-1)$ 模去 $frak(g)_bb(C) inter F^0$ 的商；算术等距群作用于周期域，任一点的稳定子有限。

#theorem[水平交换子刚性][
  对任意水平无穷小等距 $xi$，若 $[xi, overline(xi)] = 0$ 则 $xi = 0$。此外，若 $u$ 位于使 $F^(p+1) = 0$ 的 Hodge 分量 $V^(p, -p)$ 中，则 $h_P([xi, overline(xi)] u, u) <= 0$。
]

关键恒等式把 $h_P([xi, overline(xi)] u, u)$ 写成 $h_P(overline(xi) u, overline(xi) u) - h_P(xi u, xi u)$，而水平元与 Weil 算子反交换，于是正定性与顶步分量上滤波的消失给出结论。水平且两两交换的子空间称为无穷小 Hodge 结构变分，权一标准结构上由一个水平元张成的一维子空间是非平凡的例子。

$I$ 上的半整数 theta 特征是模 2 的向量对 $(a, b)$，其奇偶性为 $e(a, b) = sum_i a_i b_i$；当 $g = abs(I) >= 1$ 时偶特征有 $2^(2g-1) + 2^(g-1)$ 个，比奇特征多 $2^g$ 个。Siegel 实坐标 $y_1 = (op("Im") tau)^(-1) y$、$x_1 = x - (op("Re") tau) y_1$ 满足 $x + i y = x_1 + tau y_1$。Moret–Bailly 权因子 $(op("det") op("Im") tau)^(1/4) op("exp")(-pi y^t (op("Im") tau)^(-1) y)$ 恒为正，在基点处化为标准高斯；它在 $y = 0$ 处对所有偶特征的平方之积等于 $(op("det") op("Im") tau)^(N/2)$，$N$ 为偶特征的个数。

== 理想层与 K3 曲面

设 $X$ 为概形，$cal(I)$ 为 $X$ 上的拟凝聚理想层，$V(cal(I))$ 为它割出的闭子概形，$cal(I)(U)$ 为它在仿射开集 $U$ 上对应的理想。把 $cal(I)$ 看作 $cal(O)_X$-模，称它是有限型的，如果它在局部由有限多个截面生成。

#theorem[有限型理想层的刻画][把 $cal(I)$ 看作 $cal(O)_X$-模是有限型的，当且仅当闭浸入 $V(cal(I)) arrow.r.hook X$ 局部有限表示，也当且仅当对每个仿射开集 $U$ 理想 $cal(I)(U)$ 有限生成；后一条件只需在一族仿射开覆盖上验证。]

#proof[三个条件都是局部性质，在仿射开集上归结为环中有限生成理想与有限表示代数之间的对应，再沿覆盖黏合。]

有限型理想层对和、有限乘积与自然幂封闭，沿任意概形态射的拉回仍为有限型；由整体截面的有限生成理想生成的理想层以及有效 Cartier 除子的理想层都是有限型的，局部 Noether 概形上的拟凝聚理想层亦然。有限型条件与幂等条件 $cal(I) * cal(I) = cal(I)$ 合起来恰好刻画既开又闭的子概形：闭浸入 $V(cal(I)) arrow.r.hook X$ 是开浸入，当且仅当 $cal(I)$ 有限型且幂等。此外，若 $cal(I)$ 有限型，则开补 $X without "Supp"(cal(I))$ 的典范浸入是拟紧的。例如在 $"Spec" bb(Q)[X_n | n in bb(N)]$ 上，由全部变元生成的理想层不是有限型的，其开补也不是拟紧的；而在 $"Spec"(product_(n in bb(N)) bb(F)_2)$ 上，有限支撑序列生成的理想层是幂等的却不是有限型的，因而它割出的闭子概形不是开子概形。

理想层的格运算与闭子概形的几何运算相对应：$V(cal(I) inter cal(J))$ 是 $V(cal(I))$ 与 $V(cal(J))$ 的概形论并，$V(cal(I) union.sq.big cal(J))$ 是它们的纤维积，而 $V(cal(I))$ 为空当且仅当 $cal(I) = cal(O)_X$。

#theorem[余素理想层与不交并][若 $cal(I) union.sq.big cal(J) = top$，则 $cal(I)$ 与 $cal(J)$ 的支撑不交，且 $cal(I) * cal(J) = cal(I) inter cal(J)$；此时自然态射 $V(cal(I)) union.sq.big V(cal(J)) -> V(cal(I) inter cal(J))$ 是同构。特别地，若 $cal(A)$ 与 $cal(B)$ 在格中互补，则 $V(cal(A))$ 与 $V(cal(B))$ 是 $X$ 的一对互补的既开又闭子概形，且 $V(cal(A)) union.sq.big V(cal(B)) tilde.eq X$。]

#proof[支撑不交时两个理想在每点处生成单位理想，由此 $cal(I) * cal(J) = cal(I) inter cal(J)$；相应的闭子概形互不相交，纤维积与余积的泛性质给出所述同构。]

对任意理想层 $cal(I)$，$V(sqrt(cal(I)))$ 是约化的，典范态射 $V(sqrt(cal(I))) -> V(cal(I))$ 是概形的增厚，其核理想层是 $V(cal(I))$ 的幂零根；每个约化概形到 $V(cal(I))$ 的态射唯一地穿过它。例如在 $"Spec" bb(Q)[X]$ 上，$V(X) -> V(X^2)$ 是一阶增厚而不是同构。

#definition[商理想层与饱和][对拟凝聚理想层 $cal(I), cal(J)$，商理想层 $(cal(I) : cal(J))$ 是满足 $cal(K) * cal(J) subset.eq cal(I)$ 的最大拟凝聚理想层 $cal(K)$。零理想层对 $cal(I)$ 的商称为 $cal(I)$ 的零化子；$(cal(I) : cal(J)^infinity) = union.big_(n in bb(N)) (cal(I) : cal(J)^n)$ 称为 $cal(I)$ 关于 $cal(J)$ 的饱和。]

按截面逐点取商理想一般不与基本开集上的局部化交换，因此上述商理想层须借助拟凝聚理想层的核反射子来定义；当 $cal(J)$ 为有限型时，它在每个仿射开集上就等于截面理想的商。商运算在第一个变元中保持任意交，在第二个变元中把任意并变为交，并满足 $(cal(I) : cal(J)_1 cal(J)_2) = ((cal(I) : cal(J)_1) : cal(J)_2)$。

#theorem[剩余交与饱和闭包][设 $cal(D)$ 为有效 Cartier 除子的理想层。则对任意理想层 $cal(I)$ 有 $cal(I) inter cal(D) = cal(D) * (cal(I) : cal(D))$，且 $cal(I) subset.eq cal(D)$ 当且仅当 $cal(I) = cal(D) * (cal(I) : cal(D))$。若 $cal(J)$ 为有限型，则关于 $cal(J)$ 的饱和是幂等的，开补浸入 $X without "Supp"(cal(J)) arrow.r.hook X$ 的核理想层等于 $(0 : cal(J)^infinity)$，而把 $cal(I)$ 限制到该开补再推前即得到 $cal(I)$ 的饱和。]

#proof[第一部分在仿射局部上归结为有效 Cartier 除子的局部主方程所给出的理想分解；饱和的幂等性与闭包描述则由有限型时商运算与局部化相交换得到。]

例如在 $"Spec" bb(Z)$ 上有严格链 $(12) < ((12) : (2)) = (6) < ((12) : (2)^infinity) = (3) < top$。

设 $X$ 为射影 K3 曲面，其 Néron–Severi 格 $N = "NS"(X)$ 带有符号为 $(1, rho(X) - 1)$ 的对称相交配对 $B$。取次数为 $2d$ 的极化类 $h$，即 $B(h,h) = 2d > 0$；自交数为 $-2$ 的类称为节点类，对应光滑有理曲线。典范类平凡，故除子类 $D$ 的算术亏格为 $p_a(D) = 1 + B(D,D) / 2$。

#theorem[Hodge 指数不等式][设 $B$ 为对称双线性形式，$h$ 满足 $B(h,h) > 0$，且 $B$ 在 $h^perp = lr(\{x | B(h,x) = 0\})$ 上负定。则对任意 $x$ 有 $B(h,h) B(x,x) <= B(h,x)^2$，等号成立当且仅当 $B(h,h) x = B(h,x) h$。]

#proof[令 $pi_h(x) = B(h,h) x - B(h,x) h$，则 $pi_h(x) in h^perp$ 且 $B(pi_h(x), pi_h(x)) = B(h,h) lr((B(h,h) B(x,x) - B(h,x)^2))$；负定性给出不等式，等号情形即 $pi_h(x) = 0$。]

特别地，与 $h$ 正交且自交数非负的类必为零，正锥中与 $h$ 配对为正的两个类彼此配对为正。对节点类 $delta$，反射 $s_delta(x) = x + B(x, delta) delta$ 是保距自同构，保持节点类不变，在有限自由模上其行列式为 $-1$。由伴随公式，$p_a(D_1 + D_2) = p_a(D_1) + p_a(D_2) + B(D_1, D_2) - 1$；若线性系中的曲线有 $delta$ 个普通二重点，其 Severi 亏格为 $p_a(D) - delta$，于是亏格非负当且仅当 $delta <= p_a(D)$，亏格为零当且仅当 $delta = p_a(D)$。秩二模型 $B_d((a,b),(a,b)) = 2d a^2 - 2b^2$ 给出了具体例子：$h = (1,0)$ 是次数 $2d$ 的极化类，$(0,1)$ 是节点类。

Beauville–Voisin 重言环把 K3 曲面的周环压缩为分次代数 $"BV"(B)$，其元素形如 $(r, D, s)$，分别处在 $0$、$1$、$2$ 次；点类为 $c_X = (0,0,1)$，$c_2(T_X) = 24 c_X$。乘积由 $B$ 决定，它交换当且仅当 $B$ 对称；由二次数分量给出的迹配对非退化当且仅当 $B$ 非退化。取 Todd 类 $"td"_X = 1 + 2c_X$ 与 Mukai 向量 $v$，Mukai 的欧拉配对 $chi(x,y) = integral_X (x^* y "td"_X)$（$x^*$ 为 $x$ 的对偶）满足
$ chi(x,y) = -(B(v(x)_1, v(y)_1) - v(x)_0 v(y)_2 - v(x)_2 v(y)_0) $.

#theorem[Yau–Zaslow 递推][设 $sigma_1(k) = sum_(d divides k) d$，并令 $N_c(n)$ 为形式幂级数 $product_(m >= 1) (1 - q^m)^(-c)$ 中 $q^n$ 的系数。则对每个 $n$ 有 $(n+1) N_c(n+1) = c sum_(k=1)^(n+1) sigma_1(k) N_c(n+1-k)$。当 $c > 0$ 时所有 $N_c(n)$ 严格为正；取 K3 曲面的 $c = 24$ 所得序列严格递增，且 $N_(24)(0) = 1$，$N_(24)(1) = 24$，$N_(24)(3) = 3200$，$N_(24)(4) = 25650$。]

#proof[对生成函数取对数导数并比较 $q^n$ 的系数即得递推；正性与严格递增由递推归纳得到。]

== 仿射超曲面的 Lang–Weil 估计与点计数

设 $F$ 为有限域，$q = abs(F)$，$sigma$ 为有限指标集。对 $f in F[X_sigma]$，记
$ N_F(f) = lr(\{ x in F^sigma | f(x) = 0 \}) $
为其有理零点数。一般地，若 $R$ 为交换环，则 $f$ 切出的仿射超曲面为 $V(f) = "Spec"(R[X_sigma]/(f))$，其 $S$-值点与满足 $f(x) = 0$ 的 $x in S^sigma$ 一一对应。

#definition[绝对不可约性][设 $k$ 为域。多项式 $f in k[X_sigma]$ 称为绝对不可约，若它沿代数闭包 $overline(k)$ 的纯量扩张仍不可约；这等价于对每个域扩张 $L/k$，$f$ 在 $L[X_sigma]$ 中不可约。]

绝对不可约性在乘以非零标量、变量重命名、平移以及可逆线性变换下保持；齐次多项式的绝对不可约性等价于其去齐次化的绝对不可约性。至少含三个变量的正次数齐次多项式，若其几何锥在原点之外非奇异，则绝对不可约；对角型 $sum_i c_i X_i^d$ 在系数均非零且 $d$ 在 $k$ 中非零时满足这一条件。有限域上存在不可约却不绝对不可约的二次齐次多项式，故不可约性本身不足以替代这一条件。

#theorem[几何整性判据][设 $f in k[X_sigma]$ 非零。则结构态射 $V(f) -> "Spec" k$ 为几何整的，当且仅当 $f$ 绝对不可约。射影情形亦然：绝对不可约的齐次多项式所定义的射影超曲面在 $k$ 上几何整。]

在有限域上，$N_F(f)$ 在变量重命名、系数沿域同构搬运以及可逆线性坐标变换下不变；总次数为 $1$ 的多项式恰有 $q^(abs(sigma) - 1)$ 个有理零点。

#theorem[Cafure–Matera 点计数定理][设 $abs(sigma) = n >= 2$，$f in F[X_sigma]$ 绝对不可约，总次数 $delta >= 2$。则
$ abs(N_F(f) - q^(n - 1)) <= (delta - 1)(delta - 2) q^(n - 3/2) + 5 delta^(13/3) q^(n - 2) . $]

#proof[将超曲面限制到一般的二维仿射平面，借有效 Bertini 判据保证切片不可约，再以 Hensel 提升与平面曲线的 Aubry–Perret 界控制各纤维的点数。]

函数域的 Hasse–Weil 定理 $abs(N_1(F/k) - (q + 1)) <= 2 g sqrt(q)$ 是平面曲线界的来源：把平面曲线嵌入其射影闭包，并用赋值中心把光滑点与次数为 $1$ 的位对应起来。

#corollary[Lang–Weil 估计与下界][对每个次数 $delta$ 存在只依赖于 $delta$ 的常数 $C(delta)$，使绝对不可约的 $f in F[X_sigma]$ 满足
$ abs(N_F(f) - q^(n - 1)) <= C(delta) q^(n - 3/2) . $
若 $delta >= 4$ 且 $q > delta^6$，则 $q^(n - 1) <= 4 N_F(f)$；若 $delta >= 3$、$n >= 2$ 且 $q > delta^6$，则 $f$ 至少有两个有理零点，齐次时因而有非零有理零点。]

二维时估计可精细化：几何不可约的二元多项式满足 Aubry–Perret 界
$ abs(N_F(f) - q) <= (delta - 1)(delta - 2) sqrt(q) + delta - 1 $，
而这一误差被二维的 Cafure–Matera 误差项控制。可约曲线按其在代数闭包上不可约因子的重数得到相应的上界；缺少几何不可约性时此类估计失效，例如 $X_0 (X_0 - 1) = 0$ 有 $2 q$ 个零点。

#theorem[Bombieri–Chalk–Smith 指数和界][设 $p$ 为素数，$f in (bb(Z)/p bb(Z))[X_0, X_1]$ 的总次数为 $d >= 1$，$b = (b_1, b_2) != (0, 0)$，且 $f$ 在代数闭包上没有形如 $b_1 X_0 + b_2 X_1 + c$ 的线性因子。则
$ norm(sum_(f(x) = 0) psi_p (b_1 x_0 + b_2 x_1)) <= 2 d^2 sqrt(p) . $]

#proof[把仿射平面曲线与其函数域模型相联系，并在该模型上应用 Bombieri–Chalk–Smith 的指数和估计。]

几何不可约且 $d >= 2$ 的情形自动满足无平行线性因子的假设。由此可得零点集在两个有限等差数列之积 $I_1 times I_2$ 上的偏差界；同一方法还给出有理函数 $A(y)/B(y)$ 的完整指数和的平方根消去界。假设不可去掉：平行直线 $X_0 = 0$ 在频率 $(1, 0)$ 下的指数和等于 $p$。

#example[对角超曲面与 Hermitian 曲线][设 $c_i != 0$，$d >= 1$。有限域上射影维数为 $n >= 2$ 的对角超曲面 $sum_i c_i X_i^d = 0$ 的有理点数不超过 $(d - 1)^n q^((n - 1)/2)$，$n = 2$ 时为 $(d - 1)(d - 2) sqrt(q)$。若 $E/K$ 为有限域的二次扩张，则 Hermitian 曲线 $X_0^(q + 1) + X_1^(q + 1) + X_2^(q + 1) = 0$（$q = abs(K)$）绝对不可约，并在 Hasse–Weil 界中取等号。又若 $(d - 1)^(2 n) <= q^(n - 1)$，则上述射影对角超曲面有非零有理点。]

对角超曲面的点数可由 Jacobi 和精确表出，上述界即由此得到。此外，对环境维数、方程个数与次数界固定的一族方程，存在只依赖于它们的常数 $C$，使任意有限域上其公共零点数或不超过 $C$，或有线性于 $q$ 的下界。

== 射影超曲面：零点集、图卡分层与 Schwartz–Zippel 界

设 $R$ 为交换环，$L$ 为 $R$ 上的域，$sigma$ 为有限指标集。

#definition[射影零点集][
  对多项式 $F in R[X_alpha : alpha in sigma]$，其射影零点集 $V_P(F)(L)$ 是射影空间 $bb(P)_L(L^sigma)$ 中满足下述条件的点 $x$：对 $x$ 的任一非零代表元 $v in L^sigma$，都有 $F(v) = 0$。对子集 $S subset R[X_alpha : alpha in sigma]$，令 $V_P(S)(L) = inter.big_(F in S) V_P(F)(L)$。
]

当 $F$ 是 $d$ 次齐次多项式时，上述条件与代表元的选取无关：$x in V_P(F)(L)$ 当且仅当 $F$ 在 $x$ 的某个（等价地，任意一个）非零代表元上取零。两个齐次多项式之积的射影零点集是各自零点集的并。可逆矩阵 $M in "GL"_sigma(R)$ 给出的线性变量替换也不改变射影零点集：$F(M X)$ 与 $F$ 的射影零点集之间有典范双射。

#lemma[仿射锥与射影零点集][
  设 $F$ 为 $d$ 次齐次多项式。$F$ 在 $L^sigma without \{0\}$ 中的零点与 $V_P(F)(L) times L^times$ 典范一一对应；若 $d > 0$，则 $F$ 的全部零点分解为原点与上述集合的不交并。特别地，当 $L$ 为有限域时，
  $ abs(lr(\{ v in L^sigma : F(v) = 0 \})) = 1 + (q - 1) abs(V_P(F)(L)) $，
  其中 $q = abs(L)$。
]

对指标 $i$，令 $rho_i : R[X_0, dots, X_n] -> R[Y_0, dots, Y_(n-1)]$ 为令 $X_i$ 取零、其余变量依次对应到 $Y_0, dots, Y_(n-1)$ 的 $R$-代数同态。它保持任意次数的齐次性，并且 $rho_i F = 0$ 当且仅当 $X_i divides F$。

#theorem[图卡–超平面分层][
  设 $F in R[X_0, dots, X_n]$ 为 $d$ 次齐次多项式，$i$ 为任一指标。则 $V_P(F)(L)$ 分成不交的两部分：第 $i$ 张仿射图卡上 $L^n$ 中去齐次化多项式 $F_i$（即在 $F$ 中令 $X_i = 1$）的零点集，以及超平面 $X_i = 0$ 上的射影零点集 $V_P(rho_i F)(L)$。当 $L$ 为有限域时，$abs(V_P(F)(L))$ 等于这两部分基数之和。
]

#proof[取代表元并按第 $i$ 个坐标是否为零分类。坐标非零时除以该坐标得到图卡中的点，坐标为零时得到 $rho_i F$ 的射影零点；两种情形互不相交且穷尽所有点。]

#definition[射影超曲面概形][
  设 $R$ 为交换环，$G in R[X_0, dots, X_n]$ 为 $d$ 次齐次多项式。$G$ 生成的主理想 $(G)$ 是齐次理想，其商分次环的 Proj 记作 $cal(H)(G)$，称为 $G$ 定义的射影超曲面；它是 $"Spec" R$ 上的固有概形。
]

标准开集 $D_+(overline(X)_i)$ 覆盖 $cal(H)(G)$，且 $cal(H)(G)$ 在 $D_+(overline(X)_i)$ 上的截面环典范同构于 $R[Y_0, dots, Y_(n-1)]$ 模去 $(G_i)$，其中 $G_i$ 为令 $X_i = 1$ 得到的去齐次化多项式，这与前述图卡描述一致。若 $v in L^(n+1)$ 是 $G$ 的非零零点，则代入 $v$ 诱导出 $R[X_0, dots, X_n]$ 模 $(G)$ 到 $L$ 的 $R$-代数同态，从而给出 $cal(H)(G)$ 的一个 $L$-有理点。此构造在数乘下不变，并给出 $cal(H)(G)$ 的 $L$-有理点与 $V_P(G)(L)$ 之间的典范双射。

#theorem[Schwartz–Zippel 界][
  设 $L$ 为有限整环，$sigma$ 为有限指标集，$q = abs(L)$。则对任意非零多项式 $f in L[X_alpha : alpha in sigma]$，
  $ abs(lr(\{ v in L^sigma : f(v) = 0 \})) <= op("deg")(f) q^(abs(sigma) - 1) $。
  若 $L$ 为有限域，$F in L[X_0, dots, X_n]$ 为 $d$ 次非零齐次多项式，则
  $ abs(V_P(F)(L)) <= d sum_(j=0)^(n-1) q^j $。
  对 $R$ 上的 $d$ 次齐次多项式 $G$，若其在 $L[X_0, dots, X_n]$ 中的像非零，则 $cal(H)(G)$ 的 $L$-有理点数也满足同一上界。
]

#proof[仿射界由对变量个数的归纳得到：固定除一个变量以外的所有变量后，所得一元多项式至多有次数个根。射影界结合仿射界与图卡分层推出；概形层面的结论由有理点与射影零点集的对应得到。]

#example[界的达到与空零点集][
  在任意有限域 $L$ 上，当 $n >= 1$ 时，坐标超平面 $X_0$ 的射影零点集恰有 $sum_(j=0)^(n-1) q^j$ 个点，故 $d = 1$ 时上界取等。对有限子集 $S subset L$，二元形式 $product_(c in S) (X_1 - c X_0)$ 是 $abs(S)$ 次齐次多项式，它在射影直线上恰有 $abs(S)$ 个零点，再次取等。反之，在 $bb(F)_2$ 上，非零二次齐次多项式 $X_0^2 + X_0 X_1 + X_1^2$ 没有射影零点。
]

== 相交形式、凝聚层与模曲线

设 $iota$ 为指标集，$R$ 为严格全序交换环。对矩阵 $A = (A_(i j))_(i, j in iota)$，以 $e_i$ 记第 $i$ 个标准基向量。

#definition[相交配对与负定性][
有限支撑向量 $x = (x_i)$、$y = (y_i)$ 的相交配对为
$ lr(chevron.l x, y chevron.r)_A = sum_(i in op("supp")(x)) sum_(j in op("supp")(y)) x_i A_(i j) y_j. $
若 $i != j$ 时 $A_(i j) >= 0$，称 $A$ 非对角非负；若 $A$ 在子集 $S$ 上对称，且对每个支撑落在 $S$ 内的非零 $x$ 有 $lr(chevron.l x, x chevron.r)_A < 0$，称 $A$ 在 $S$ 上负定。若 $i, j in S$ 可由 $S$ 中一串两两相交（$A_(u v) > 0$）的指标相连，称 $i$ 与 $j$ 在 $S$ 中相交连通。
]

#theorem[负性引理][
设 $A$ 非对角非负且在 $S$ 上负定。若 $D$ 在 $S$ 外非负，而对每个 $i in S$ 有 $lr(chevron.l D, e_i chevron.r)_A <= 0$，则 $D_i <= 0$ 对所有 $i in S$ 成立。对偶地，若 $D$ 在 $S$ 外非正，且对每个满足 $D_i > 0$ 的 $i in S$ 有 $lr(chevron.l D, e_i chevron.r)_A >= 0$，则 $D$ 处处非正。
]
#proof[
把 $D$ 拆成支撑不交的正部与负部。非对角非负性使两部之间的交叉配对非负，而负部支撑在 $S$ 内且与每个 $e_i$ 的配对非正，故负部的自配对非正；$S$ 上的负定性迫使负部为零。对偶情形取相反的不等式同理。
]

零值沿正相交传播：$D$ 非负且与每个 $e_k$（$k in S$）的配对非正时，$D_i = 0$ 蕴涵与 $i$ 相交连通的每个 $j$ 亦有 $D_j = 0$；若 $S$ 两两相交连通，则 $D$ 在 $S$ 上或全为零，或处处为正。在全序域上且指标集有限时，全局负定的 $A$ 可逆，其逆矩阵元素非正，而相交连通的两指标对应的元素严格为负。爆破射影平面的双曲矩阵 $mat(delim: "(", 1, 0; 0, -1)$ 说明负定性假设不可省去。

#definition[凝聚层][
设 $X$ 为概形。$cal(O)_X$-模 $M$ 称为凝聚的，若 $M$ 为有限型，且对每个开浸入 $j : U arrow.r.hook X$ 与每个有限指标集 $I$，从有限自由模 $cal(O)_U^I$ 到 $M|_U$ 的任意态射的核仍为有限型。结构层凝聚的概形称为 Oka 凝聚概形。
]

#theorem[凝聚层的仿射刻画][
$X$ 上的 $cal(O)_X$-模 $M$ 凝聚，当且仅当 $M$ 拟凝聚，且对每个仿射开集 $U subset X$，截面模 $Gamma(M, U)$ 是 $Gamma(X, U)$ 上的凝聚模。特别地，在 $"Spec" R$ 上，相伴层 $tilde(M)$ 凝聚当且仅当 $M$ 是凝聚 $R$-模。
]
#proof[
凝聚性是 Zariski 局部的，可在一族仿射开集上逐个验证；在仿射情形它归结为环模的凝聚性。
]

凝聚层对同构、有限直和、张量积与内 Hom 封闭，并构成弱 Serre 类，故凝聚层范畴是 Abel 范畴，并给出相应的导出子范畴。局部 Noetherian 概形是 Oka 凝聚的，此时凝聚恰好等价于拟凝聚且有限型；Oka 凝聚概形上的拉回与沿有限态射的直接像保持凝聚性。Oka 凝聚性严格弱于局部 Noetherian 性：无限元多项式环的谱是 Oka 凝聚的却非局部 Noetherian。

设 $x in X$，以 $cal(O)_(X, x)$ 与 $kappa(x)$ 记茎环与剩余域。对态射 $phi : M -> N$，记 $phi_x$ 为茎上的线性映射，并定义点 $x$ 处的剩余纤维 $M(x)$ 为 $M_x$ 沿 $cal(O)_(X, x) -> kappa(x)$ 的基变换（即 $kappa(x)$ 与 $M_x$ 的张量积），以及诱导的 $kappa(x)$-线性映射 $phi(x)$。

#theorem[Nakayama 茎纤维判别][
设 $M$ 为拟凝聚有限型 $cal(O)_X$-模。则 $M(x) = 0$、$M_x = 0$ 以及 $M$ 在 $x$ 的某个开邻域上为零三者等价；零轨迹是开集，支撑是闭集。若 $M$、$N$ 拟凝聚且 $N$ 有限型，则 $phi(x)$ 满射、$phi_x$ 满射以及 $phi$ 在 $x$ 的某个开邻域上为满态射三者等价。
]
#proof[
茎环是局部环，对有限生成模应用 Nakayama 引理即得纤维与茎的等价；有限生成性把茎上的消失与满射延拓到某个开邻域。
]

若有限个截面的剩余类张成纤维 $N(x)$，它们便在 $x$ 的邻域上生成 $N$。

对数几何一侧，素幺半群理想是交换幺半群中吸收乘法、不含单位元并满足素性条件的子集。Kato 谱是素幺半群理想之集，以面局部化开集 $D(m) = lr(\{ frak(p) | m in.not frak(p) \})$ 为拓扑基。给定整体预对数图 $M -> Gamma(X, cal(O)_X)$，有连续的特征映射 $X -> op("Spec")_"Kato"(M)$；对幺半群代数 $R[P]$ 的谱，该映射是满射。空心对数幺半群 $bb(N)^r times R^times$ 携带 Kato 对数结构，其特征映射是常值。

最后考虑同余子群塔 $Gamma(N) subset.eq Gamma_1(N) subset.eq Gamma_0(N) <= op("SL")_2(bb(Z))$，前两个包含正规。Dedekind 函数 $psi(N)$ 定义为 $Gamma_0(N)$ 的指数，它在互素整数上乘性，且 $psi(p^k) = p^(k-1)(p+1)$。模 $N$ 约化给出 $Gamma_0(N) / Gamma_1(N) tilde.equiv (bb(Z) / N bb(Z))^times$ 与 $Gamma_1(N) / Gamma(N) tilde.equiv bb(Z) / N bb(Z)$，故相对指数分别为 $phi(N)$ 与 $N$，$Gamma_1(N)$ 的指数为 $phi(N) psi(N)$，而 $|op("SL")_2(bb(Z) / N bb(Z))| = N phi(N) psi(N)$。这些指数即紧化模曲线间覆盖的解析次数，在 $N >= 3$ 时含 $Gamma_1(N)$ 的覆盖需再除以二。

#theorem[模曲线的亏格公式][
设 $H$ 为 $op("SL")_2(bb(Z))$ 的有限指数子群，$X(H)$ 为其紧化模曲线。以 $epsilon_2(H)$、$epsilon_3(H)$ 记有效稳定子阶为 $2$、$3$ 的椭圆点轨道数，以 $epsilon_infinity(H)$ 记尖点轨道数。则
$ 12 (g(X(H)) - 1) = [op("SL")_2(bb(Z)) : plus.minus H] - 3 epsilon_2(H) - 4 epsilon_3(H) - 6 epsilon_infinity(H). $
]
#proof[
用 Morse 理论把作用的基本域切成有限个胞腔，Euler 示性数由各类轨道计数给出；再由 $chi = 2 - b_1$ 与 $b_1 = 2g$ 换算。
]

亏格对子群包含单调。由此得到 $X_1(N)$（$N >= 5$）的公式 $24(g_1(N) - 1) = phi(N) psi(N) - 6 sum_(d divides N) phi(d) phi(N / d)$，素数 $p >= 5$ 时 $24 g_1(p) = (p-5)(p-7)$；$X(N)$ 在 $N >= 3$ 时满足 $24(g(N) - 1) = (N-6) phi(N) psi(N)$；而 $g_0(p) = 0$ 恰在 $p in lr(\{ 2, 3, 5, 7, 13 \})$ 时成立。$Gamma_1(N)$ 在 $gamma infinity$ 处的尖点宽度为 $N / op("gcd")(N, abs(gamma_(1 0)))$。在 $N = 3$ 时，$X_1(3)$ 亏格为零，恰有两个尖点与唯一的三阶椭圆点，覆盖 $X_1(3) -> X(1)$ 在两尖点处的分歧指数为 $1$ 与 $3$，故由 Riemann–Hurwitz 公式 $X_1(3) tilde.equiv hat(bb(C))$。

尖点群是零次尖点除子模去模单位的主除子所得的群，它典范地单射到 $op("Pic")^0(X(H))$。若模单位的尖点阶矩阵 $M$ 非退化，则尖点群的阶整除 $abs(op("det") M)$。Takagi–Yu 公式断言，对素数 $p >= 5$，
$ abs(cal(C)(Gamma_1(p))) = lr(( p product_(chi) frac(1, 4) B_(2, chi) ))^2, $
其中乘积遍历模 $p$ 的非平凡偶 Dirichlet 特征；特别地该尖点群有限。在 $p = 3$ 时尖点群平凡而公式右端等于 $9$，说明 $p >= 5$ 的假设是精确的。

== 模域、非交换上同调与射影构造

设 $L/K$ 为域扩张，$Gamma$ 为 $L$ 的 $K$-自同构群，它作用在一族 $L$ 上对象的同构类之集 $M$ 上。

#definition[模域][对 $c in M$，记 $Gamma_c$ 为 $c$ 的稳定子群，$c$ 相对于 $K$ 的模域 $M_(L/K)(c)$ 是 $Gamma_c$ 逐点固定的元所成的中间域。称中间域 $E$ 稳定 $c$，若每个逐点固定 $E$ 的自同构都固定 $c$。]

#theorem[模域的基本性质][稳定子与模域对共轭等变。等变映射 $pi : M_1 -> M_2$ 给出 $Gamma_c subset.eq Gamma_(pi c)$ 与 $M_(L/K)(pi c) subset.eq M_(L/K)(c)$；若 $pi$ 在 $c$ 的轨道上单射，则两式均取等。若 $L/E$ 为伽罗瓦扩张且 $E$ 稳定 $c$，则模域含于 $E$。当 $L/K$ 有限伽罗瓦时，中间域含模域当且仅当它稳定 $c$，且 $ [M_(L/K)(c) : K] = [Gamma : Gamma_c] = |Gamma dot c| $。]

#proof[由稳定子群的定义与伽罗瓦对应即得。]

设群 $G$ 作用于群 $A$，$A$ 不必交换。映射 $f : G -> A$ 的缺陷 $delta_f(sigma, tau) = f(sigma)(sigma dot f(tau)) f(sigma tau)^(-1)$ 处处为零，当且仅当 $f$ 是非交换 1-上闭链；它们模 $a^(-1) f(sigma)(sigma dot a)$ 取商得 $H^1(G, A)$。

#theorem[Giraud–Dèbes–Douai 恒等式][以 $f$-扭作用 $tilde(sigma)_f (x) = f(sigma)(sigma dot x) f(sigma)^(-1)$ 扭转后，对任意 $sigma, tau, rho in G$ 有
$ tilde(sigma)_f (delta_f(tau, rho)) delta_f(sigma, tau rho) = delta_f(sigma, tau) delta_f(sigma tau, rho). $
若 $A$ 平凡，则每个 1-上链的缺陷恒为零，$H^1(G, A)$ 只含一点；若 $A$ 交换，则上式退化为通常的 2-上闭链条件，且 $f$ 乘以 1-上链时缺陷乘以该上链的 2-上边缘。]

#proof[把 $f$ 看作 $G$ 在 $A ⋊ G$ 中的截面的乘法缺陷，展开结合律即得。]

在 $bb(Q)(i)$ 上，$i$ 的模域是整个域，$1$ 的模域是 $bb(Q)$；与无点二次曲面 $X^2+Y^2+Z^2=0$ 相应的 2-上闭链不是 2-上边缘，因为范数恒非负。

取整 de Rham 周期环 $B_"dR"^+$ 的一致化子 $xi$，便有相容的同构 $B_"dR"^+ tilde.eq C^sharp[[xi]]$ 与 $B_"dR" tilde.eq C^sharp((xi))$。对交换环 $R$，代数圈群是 $"GL"_n(R((t)))$，弧子群是 $"GL"_n(R[[t]])$ 的像，二者的商即代数仿射 Grassmannian。

#proposition[直到倾斜的图卡][相容的同构把 $"GL"_n(i_"dR")$ 的像送到弧子群，从而给出圈群商 $"GL"_n(B_"dR") slash op("im")("GL"_n(i_"dR"))$ 与代数仿射 Grassmannian 的典范双射，并对应由相互缠绕的自同态诱导的不动点轨迹。]

#proof[在上述同构下 $i_"dR"$ 就是自然嵌入，故两边的像重合。]

形式 Laurent 图卡对每个交换环 $C^sharp$ 都相容。权 10 的水平 1 模形式空间秩为 1，由 $E_4 E_6 = E_10$ 张成，其 $q$-展开对 $n>0$ 的系数为 $-264 sigma_9(n)$。对整 Gram 矩阵 $G$、整数 $h$ 与向量 $d$，加边 Noether–Lefschetz 判别式为
$ Delta_G(h, d) = (-1)^(|iota|) det mat(delim: "(", G, d; d^T, 2h-2), $
它等于 $(-1)^(|iota|-1) d^T op("adj")(G) d - (2h-2) Delta(G)$。判别群上的对偶 Weil 算子在平凡判别群上为恒等，而条件 $8 divides "sig"$ 是尖锐的。

次数 $r$ 的齐次 Veronese 向量为 $(u^r, u^(r-1)v, dots, v^r)$，$2 times 2$ 矩阵在其上的对称幂作用给出 $(r+1) times (r+1)$ 矩阵，它在无限域上可乘并保持非奇异性。齐次二次型在 $2r+1$ 个互异仿射采样点上为零，当且仅当它在整条 Veronese 曲线上为零。

#theorem[Lagrange 参数化][设 $e$ 可逆、权重 $alpha_m$ 非零、节点 $a_m$ 两两互异。以第 $m$ 行为 $product_(l != m)(u - a_l v)$ 的系数构成 Lagrange 基矩阵 $L(a)$，则 $e op("diag")(alpha) L(a)$ 非奇异，它参数化一条在 $(a_m,1)$ 处取 $e$ 的第 $m$ 列的次数 $r$ 有理正规曲线；过处于一般线性位置的 $r+2$ 个点的此类参数化唯一。]

#proof[节点互异保证 $L(a)$ 可逆；在 $(a_m,1)$ 处求值时只有第 $m$ 个基多项式非零。]

两个次数 $D$ 的二元齐次型的 Sylvester 行列式非零蕴含二者在 $K^2$ 中无公共非零零点，代数闭域上反之亦然。其依据是：无限域上有限个真子空间不能覆盖全空间，故矩阵的秩下半连续，避开有限个根即可使核的维数不增。

对概形 $S$ 上的拟凝聚模 $E$，相对射影丛 $bb(P)_S(E) = "Proj"_S("Sym"_(cal(O)_S)(E))$ 带结构态射与各次扭转层，沿模的满射反向函子化，在仿射基 $"Spec" R$ 上典范同构于 $"Proj"("Sym"_R M)$。称 $f : X -> S$ 射影，若存在有限型拟凝聚模 $E$ 与闭浸入 $X arrow.r.hook bb(P)_S(E)$；此时 $f$ 固有且拟射影。

对可复合的 $f : X -> Y$ 与 $g : Y -> Z$，相对图 $Gamma_(f/Z) : X -> X times_Z Y$ 是由两个投影唯一确定的拉回提升。它是分裂单射且总是浸入；$g$ 分离时为闭浸入，因而固有；$g$ 非分歧时为开浸入。拟射影态射可分解为稠密开浸入与射影态射的复合，故可紧化；沿有限型拟凝聚理想层的爆破是射影的。

#theorem[特征零中的单射支配态射][设 $K$ 为特征零的代数闭域，$f : X -> Y$ 为代数簇之间的支配 $K$-态射，且在闭点上单射。则存在 $Y$ 的稠密开子概形 $U$，使 $f$ 限制为同构 $f^(-1)(U) -> U$。]

#proof[由 Chevalley 定理得到稠密开集上的逆；特征零排除纯不可分扩张，故该逆为概形态射。]

去掉原点的仿射直线开浸入是这种态射，但整体不是同构；特征 2 时相对 Frobenius $t |-> t^2$ 支配且在闭点上单射，却在任何稠密开子概形上都不是同构。

亏格零的带标点模空间 $M_(0,I)(K)$ 是 $bb(P)^1(K)$ 上两两互异的 $I$-标点构形按 $"PGL"_2(K)$ 的对角作用取商。取三个互异标点并规范化为 $(0,1,infinity)$，得到图卡双射
$ M_(0,I)(K) arrow.l.r.double { x : I without {i_0,i_1,i_2} -> K | x "单射且取值均不属于" {0,1} }. $
遗忘映射在此图卡下就是坐标限制，重指标化给出双射，域同态诱导单射的基域变换。四点情形由交比给出 $K without {0,1}$，三点情形空间只有一个点；穿孔构形空间是判别多项式 $product_j X_j (X_j-1) product_(i<j)(X_i-X_j)$ 的非零轨迹，故为 $K^J$ 中的 Zariski 开集。

== 动机、对数结构与 Newton–Okounkov 理论

设 $F$ 为域，$A$ 为 $F$-代数。线性泛函 $tau : A -> F$ 称为迹性的，若 $tau(a b) = tau(b a)$ 对一切 $a, b in A$ 成立。

#definition[迹根式][迹性泛函 $tau$ 的迹根式是双边理想 $op("rad")(tau) = lr(\{ a in A | forall b in A, tau(a b) = 0 \})$。]

设 $K$ 为 $F$ 的扩域，$sigma_i : A -> op("End")_K(V_i)$ 是 $A$ 在有限维 $K$-向量空间 $V_i$ 上的一族 $F$-代数表示，$w_i in K$ 为权。若 $tau(a) = sum_i w_i op("tr")(sigma_i(a))$ 对一切 $a$ 成立，则称 $tau$ 可由带权分次迹实现。

#theorem[Jannsen 代数引理][若 $tau$ 可由带权分次迹实现，则商环 $A slash op("rad")(tau)$ 是 $F$ 上的半单环，其维数不超过 $sum_i (op("dim")_K V_i)^2$；特别地，该商中没有非零幂零元。]

#proof[各表示核的交落在迹根式中，而位移 Vandermonde 幂和的消去表明商的元素可由有限多个二次型坐标控制，由此得到维数界。商的幂零元之迹为零，故其幂零左理想与 Jacobson 根消失，再由 Artin–Wedderburn 分解得到半单性。]

特征零的 Dubnov–Ivanov–Nagata–Higman 定理断言：若 $bb(Q)$-代数 $R$ 的双边理想 $J$ 满足 $x^n = 0$ 对一切 $x in J$ 成立，则任意 $2^n - 1$ 个 $J$ 中元素之积为零；模幂零双边理想的幂等元可由三次 Newton–Hensel 迭代提升。

#theorem[范畴半单性判据][设 $cal(C)$ 是具有有限双积的幂等完备预加性范畴。则 $cal(C)$ 的每个自同态环都半单，当且仅当 $cal(C)$ 可赋予阿贝尔范畴结构且是有限半单的；其 Karoubi 包络保持这一性质。]

其机制是 von Neumann 正则性：半单环中每个 $a$ 都有内逆 $b$ 使 $a b a = a$；此时单态射皆分裂，核由幂等元 $op("id") - f g$ 的分裂得到，从而得到阿贝尔结构。

在球面刚性幺半范畴 $cal(C)$ 中，态射 $f : X -> Y$ 称为数值可略的，若对一切 $g : Y -> X$ 有 $op("tr")(f g) = 0$。全体数值可略态射构成张量理想 $cal(N)$。若单位对象的自同态环是单环，则任何真张量理想都包含于 $cal(N)$，即 $cal(N)$ 是张量理想格中的余原子。若该环同构于域 $F$，则数值商范畴的 Karoubi 包络是有限半单阿贝尔范畴，这正是纯数值动机的 Jannsen 半单性定理。

#definition[对数结构][设 $M$ 为交换幺半群。幺半群同态 $alpha : M -> R$ 称为 Kato 对数结构，若 $R$ 的每个可逆元都在 $alpha$ 的像中，且 $alpha$ 在被映为可逆元的元素上单射。]

加法交换幺半群 $P$ 称为尖的，若其唯一可逆元是 $0$；整的，若可消去；饱和的，若整且在其 Grothendieck 群中的像对除法封闭。有限生成的整幺半群是 fine 的，有限生成的饱和幺半群是 fs 的。把可逆元模去所得的商 $bar(P)$ 是尖的。同态称为局部的，若它反映可逆元。

预对数结构 $alpha$ 的 Kato 对数化 $M^a$ 是 $M times R^times$ 模去适当同余的商，它自带对数结构并满足到任意对数结构的泛性质。若图表是 neat 的，则其定义域是尖的，且同构于对数化的特征幺半群。相对代数正规交叉对的图表给出边界预对数结构 $bb(N)^r -> R$，$m |-> product_i x_i^(m_i)$。模型图表的边界图表是 neat 的，特征幺半群为 $bb(N)^r$；沿该生成元局部化到开内部后，特征幺半群退化为平凡。

设 $S$ 为概形。把基概形送到 $1$、空概形送到 $0$、对同构不变并满足闭开分解 $mu(X) = mu(Z) + mu(U)$ 的映射称为动机不变量，Grothendieck 环 $K_0("Var"_S)$ 是由这些关系生成的环。

#theorem[Grothendieck 环的泛性质][对任意交换环 $R$，环同态 $K_0("Var"_S) -> R$ 与取值于 $R$ 的动机不变量一一对应。]

记 $bb(L)_S = [bb(A)_S^1]$。闭开分解给出 $[bb(G)_(m, A)] = bb(L)_("Spec" A) - 1$。对 $bb(L)_S$ 局部化得 $M_S$。若 $k$ 有到有限域 $L$ 的 $k$-代数同态，则 $L$-有理点计数 $X |-> abs(X(L))$ 是动机不变量，给出 $K_0("Var"_("Spec" k)) -> bb(Z)$，并唯一扩张为 $M_("Spec" k) -> bb(Q)$。于是 $K_0("Var"_(bb(Z)))$ 非平凡，且 $bb(L)$ 的各次幂两两不同。

设 $k$ 为除环，$E$ 为 $k$-向量空间，$Gamma$ 为线性序交换群。线性赋值是映射 $v : E -> Gamma union \{ infinity \}$，满足 $v(0) = infinity$、$v(x + y) >= min(v(x), v(y))$，且 $v(x) = infinity$ 蕴含 $x = 0$。$gamma$ 处的叶空间是 $E_(>= gamma)$ 模 $E_(> gamma)$ 的商。基 $b$ 称为适配的，若 $gamma <= v(x)$ 当且仅当对 $x$ 的展开支撑中的每个 $i$ 都有 $gamma <= v(b_i)$；等价地每个 $E_(>= gamma)$ 由满足 $gamma <= v(b_i)$ 的基向量张成。若各叶空间维数至多一且 $E$ 有限维，则取值集合的基数等于 $op("dim")_k E$。代数赋值还要求 $v(1) = 0$ 与 $v(x y) = v(x) + v(y)$，此时 $A$ 是整环。

#definition[Newton–Okounkov 体][设 $S subset M times bb(N)$ 为分次子幺半群，$iota : M -> E$ 为到实向量空间的加法同态。$m$ 次层是 $S_m = lr(\{ x in M | (x, m) in S \})$，重标层是 $m^(-1) iota(S_m)$。$S$ 沿 $iota$ 的 Newton–Okounkov 体 $Delta(S)$ 是所有正次数重标层的凸包之闭包。]

#theorem[渐近体积定理][设 $S subset bb(Z)^d times bb(N)$，其重标点集有界，且 $S$ 生成整个群 $bb(Z)^d times bb(Z)$。则 $frac(abs(S_m), m^d) -> op("vol")(Delta(S))$。若 $v$ 的叶空间维数至多一而 $W$ 是分次线性系，则 $abs(Gamma_v(W)_m) = op("dim")_k W_m$，从而 $frac(op("dim")_k W_m, m^d) -> op("vol")(Delta_v(W))$。]

#proof[叶空间至多一维给出精确的 Hilbert 实现，故格点计数等于维数；上界由凸包体积给出，下界由有界性与超加性给出。]

重标点集对有理凸组合封闭，故 $Delta(S)$ 等于它的闭包，也等于 Okounkov 锥闭包的高度一截面。有限生成且零次基平凡的分次半群给出多面体体；四分之一圆盘半群的体是闭的单位四分之一圆盘，有无穷多个极点，故该半群不是有限生成的。锥的纤维切片体积是对数凹的，由此得到 Newton–Okounkov 体体积对半群和以及线性系乘积包含关系的超加性。

== 非阿基米德 Monge–Ampère 变分原理与分层 Lefschetz 理论

设 $R$ 为交换环，$E$ 与 $F$ 为 $R$-模，$B : E^(n+1) -> R$ 为对称的 $(n+1)$ 重线性配对，$iota : F -> E$ 为线性嵌入。将 $iota f$ 视为竖直方向的类，对 $L_1, dots, L_n in E$ 令 $"MA"_(B, iota)(L_1, dots, L_n)(f) = B(iota f, L_1, dots, L_n)$。固定基类 $L_0$ 并记 $L_phi = L_0 + iota phi$，则 $f |-> B(iota f, L_phi, dots, L_phi)$ 是 $phi$ 的纯 Monge–Ampère 算子。布尔立方体极化公式表明，当 $R$ 为 $bb(Q)$-代数时，对角算子 $x |-> B(x, dots, x)$ 决定整个混合算子。把两个竖直类放入配对得到竖直 Dirichlet 形式 $cal(D)(f, g) = -B(iota f, iota g, D_1, dots, D_m)$；在线性有序域上它若半正定，则满足 $cal(D)(f, g)^2 <= cal(D)(f, f) cal(D)(g, g)$。

#definition[Monge–Ampère 能量与 Aubin–Mabuchi 泛函][设 $R = bb(R)$。令
$ cal(E)(phi) = frac(1, n+1) sum_(j=0)^n B(iota phi, L_phi, dots, L_phi, L_0, dots, L_0), $
其中后 $n$ 个槽位恰有 $j$ 个取 $L_phi$；并令
$ I(phi, psi) = "MA"(psi)(phi - psi) - "MA"(phi)(phi - psi), quad J(psi, phi) = I(phi, psi) - (cal(E)(phi) - cal(E)(psi)). $
称 $C subset.eq F$ 竖直半正定，若把 $L_(phi_1), dots, L_(phi_n)$（$phi_i in C$）的任一槽位换成任意竖直类时配对仍非负。]

#theorem[变分原理][在凸的竖直半正定集 $C$ 上，能量 $cal(E)$ 是凹函数，且对 $phi, psi in C$ 有
$ frac(1, n+1) I(phi, psi) <= J(psi, phi) <= frac(n, n+1) I(phi, psi). $
若 $F$ 本身竖直半正定，则对线性泛函 $nu : F -> bb(R)$，方程 $"MA"(phi) = nu$ 等价于 $phi$ 使 $cal(E) - nu$ 取最大值。]
#proof[先由齐次恒等式 $(n+1) cal(E)(phi) = B(L_phi, dots, L_phi) - B(L_0, dots, L_0)$ 与余圈公式 $cal(E)(phi) - cal(E)(psi) = cal(E)_(L_psi)(phi - psi)$ 算出沿 $phi + t v$ 的方向导数，再对 $t$ 积分得到两侧估计。$n >= 1$ 时 Aubin–Mabuchi 能量为零推出 $phi$ 唯一，即 Calabi 唯一性。]

在拓扑一侧，设 $E$ 为 $n$ 维实赋范空间。紧集 $K subset.eq E$ 有基本类 $[K] in H_n(E, E without K; bb(Q))$，它沿开嵌入的切除同构拉回，并对包含关系相容。$bb(Q)$-系数下相对 Kronecker 映射是双射，因此开嵌入于 $E$ 的空间在高于 $n$ 的次数上紧支上同调与奇异同调皆为零。

#theorem[开集上的 Poincaré 对偶][设 $j : X arrow.r.hook E$ 为开嵌入，$p + q = n$。以基本类作帽积再对紧集 $K subset.eq X$ 取直极限，得到的映射 $H_c^p(X; bb(Q)) -> H_q(X; bb(Q))$ 是同构，并且对开嵌入的零延拓自然。]
#proof[当像为凸集时，由相对 Kronecker 映射与上述消灭即得。一般开集取凸开覆盖，用紧支上同调的 Mayer–Vietoris 长正合列和邻域上同调的五引理粘合。]

把 $E$ 紧化为球面 $S(E) = lr(\{ (v, t) in E times bb(R) | norm(v)^2 + t^2 = 1 \})$，其上 $infinity = (0, 1)$ 是无穷远点，$Z subset.eq E$ 的单点紧化记作 $overline(Z)$。对开集 $U subset.eq E$，当 $p + 2 <= n$ 时邻域上同调 $cal(H)^p(S(E); overline(U^c), {infinity})$ 与 $H_c^(p+1)(U; bb(Q))$ 同构，这就是 Alexander 对偶；它把相对同调的消灭翻译成邻域上同调的消灭。

#theorem[光滑避让与相对同调消灭][若闭集 $Z subset.eq E$ 可被可数多个 $bb(R)^m$ 的子集在可微映射下的像覆盖，则当 $m + q < n$ 时，对任意开集 $O subset.eq E$ 与任意系数环 $R$ 有 $H_q(O, O without Z; R) = 0$；当 $m + 2 <= n$ 时 $E without Z$ 道路连通。]
#proof[这样的像的 Lebesgue 测度为零，故一般位置的锥可以避开 $Z$。先对凸开集证明，再对有限个凸开集之并用 Mayer–Vietoris 序列，最后过渡到任意开集。]

#proposition[紧半代数集的三角剖分][紧半代数集 $S subset.eq bb(R)^n$ 连同有限多个闭半代数子集 $T_j$ 有有限单纯三角剖分，使每个 $T_j$ 恰为某个子复形的实现。特别地，复射影空间连同有限多个射影代数零点集可以同时三角剖分。]
#proof[对环境维数归纳。取适应的柱状代数分解，用拟单项线性切变使多项式首项非退化，再逐胞腔提升底部的三角剖分：截面胞腔用闭单纯形上的径向锥映射，扇形胞腔用两条连续根函数之间的夹带上的锥映射，并沿边界子复形作单锥粘接。]

最后，Lefschetz 型结论由两条性质刻画。设 $N$、$d$ 为自然数。真映射 $j : X -> Y$ 满足补 Lefschetz 性质，若 $k + 1 < N$ 时 $j^* : H_c^k(Y; bb(Z)) -> H_c^k(X; bb(Z))$ 为双射；连续映射 $f : X -> Y$ 满足截面维数 $d$ 的截面 Lefschetz 性质，若 $d <= N$ 且 $k < d$ 时 $f_* : H_k(X; bb(Z)) -> H_k(Y; bb(Z))$ 为双射。

#theorem[Lefschetz 性质的后果与中维尖锐性][若 $j$ 满足补 Lefschetz 性质且 $H_c^k(Y; bb(Z)) = 0$（$k + 1 < N$），则 $H_c^k(X; bb(Z)) = 0$。若 $f$ 满足截面 Lefschetz 性质，则 $k < d$ 时 $op("ker")(f_*) = 0$，$2r < d$ 时偶次同调类由其像决定，相应拓扑对的相对同调在 $k < d$ 时为零。对闭浸入 $i : T arrow.r.hook Y$，解析化给出正合列
$ H_(k+1)(Y^("an"), T^("an"); bb(Z)) -> H_k(T^("an"); bb(Z)) -> H_k(Y^("an"); bb(Z)), $
故当前一个相对同调为零时，$H_k(T^("an"); bb(Z))$ 的任一基的像线性无关。]
#proof[前三条由长正合列与双射性直接读出；相对丰沛性在爆破与射影丛上的统一扭转保证解析化保持所需的分离性。光滑二次曲面 $bb(C)bb(P)^1 times bb(C)bb(P)^1 arrow.r.hook bb(C)bb(P)^3$ 同时满足两种性质，但二次同调的推前为 $(a, b) |-> a + b$ 而非单射，说明中维情形不能改进。]

== 开浸入、主开集与正规化

设 $X$ 为概形，$j : U arrow.r.hook X$ 为开浸入。开子概形原样继承底空间的几何性质。

#lemma[开子概形的不可约性与双理性][
设 $X$ 为不可约概形，$j : U arrow.r.hook X$ 为非空开浸入。则 $U$ 不可约，且 $j$ 是双有理态射。若 $X$ 是不可约 $S$-概形，则 $U$ 与 $X$ 在 $S$ 上双有理。
]
#proof[非空开子集仍不可约，并且含有 $X$ 的泛点，故两者的函数域相同。]

几何约化性在任意开浸入下稳定，并且是源上的 Zariski 局部性质；几何整性沿开浸入继承，只要所得的复合态射满射；域上的非空开子概形保持几何不可约性。Noether 概形的开子概形仍是 Noether 概形，有限型态射限制到开子概形后仍拟紧。

#definition[主开集与局部化][
设 $R$ 为交换环，$f in R$，$S$ 为 $R$ 关于 $f$ 的局部化。则 $"Spec" S arrow.r.hook "Spec" R$ 是开浸入，其像恰为基本开集 $D(f)$，并有典范同构 $D(f) tilde.eq "Spec" S$ 与截面环同构 $"Gamma"("Spec" R, D(f)) tilde.eq S$。
]

这些同构是函子性的。若 $D(h) subset.eq D(f)$，而 $S$、$P$ 分别为关于 $f$、$h$ 的局部化，则存在唯一的 $R$-代数同态 $S -> P$，它诱导的 $"Spec" P arrow.r.hook "Spec" S$ 的像为 $D(h_S)$，其中 $h_S$ 是 $h$ 在 $S$ 中的像。特别地，当 $D(h) = D(f) inter D(g)$ 时，
$ "Spec" P tilde.eq "Spec" S times_("Spec" R) "Spec" S' $，
其中 $S'$ 是关于 $g$ 的局部化，两个投影的像分别是相应的基本开集。

与主开集互补的是主闭浸入 $"Spec" (R/(f)) arrow.r.hook "Spec" R$：两者的像构成 $"Spec" R$ 的一个划分，其纤维积为空。开浸入是闭浸入当且仅当其像为闭集；商态射 $"Spec" (R/I) arrow.r.hook "Spec" R$ 是开浸入当且仅当 $I$ 由幂等元生成，此时谱分解为两个既开又闭的子概形的不交并。整环上非零非单位的 $f$ 给出的主闭浸入不是开浸入。

相对正规化是拟紧拟分离态射 $f : X -> Y$ 的分解 $X arrow.r Y^(nu, f) arrow.r Y$。它对交换方块函子，并具有幂等性；沿整态射的塔不改变它；在 $Y = "Spec" R$ 时，$Y^(nu, f)$ 是某个整闭包子环的谱。

#theorem[绝对正规化的泛性质][
设 $X$ 为整概形，$k(X)$ 为其函数域，$nu_X : X^nu arrow.r X$ 为 $X$ 在 $k(X)$ 中的正规化。则 $X^nu$ 是正规概形；对任意正规整概形 $Z$ 与占优态射 $f : Z -> X$，存在唯一的占优态射 $g : Z -> X^nu$，使 $g$ 与 $nu_X$ 的复合等于 $f$。此外，$nu_X$ 限制到开子概形 $W$ 上是同构当且仅当 $W$ 是正规概形；特别地，$nu_X$ 是同构当且仅当 $X$ 正规。
]
#proof[整性给出提升的唯一性，正规性给出提升的存在性；一切归结为仿射开集上整闭包的泛性质。]

局部环是整闭整环的点构成正规轨迹。它在一般化下封闭，因而非正规轨迹在特化下封闭；对约化概形，正规轨迹稠密，正则轨迹含于其中。概形称为 Nagata 概形，如果它的每个仿射开子概形的截面环都是伪几何环。

#corollary[正规轨迹的开性][
约化 Nagata 概形的正规轨迹是 Zariski 开且稠密的，由它截出的开子概形是正规概形。整 Nagata 概形的绝对正规化是有限态射；若其 Krull 维数不超过 $1$，则正规化是正则概形。
]

最后考虑环群上的旗空间。设 $R$ 为交换环，$m$ 为有限指标集，$L"GL"_m(R)$ 为代数环群。在 $t = 0$ 处取值给出群同态 $"GL"_m(R[[t]]) -> "GL"_m(R)$，其核是 pro-幺幂子群 $cal(K)^+_m(R)$。

#definition[抛物旗空间][
对子群 $H <= "GL"_m(R)$，令 $cal(P)_H(R)$ 为 $H$ 在 $t = 0$ 处取值的原像在 $L"GL"_m(R)$ 中的像。商 $frac(L"GL"_m(R), cal(P)_H(R))$ 称为抛物旗空间；它典范地投射到代数 Grassmann 簇，其在单位元处的纤维等同于 $frac("GL"_m(R), H)$。取 $H$ 为上三角子群即得 Iwahori 子群 $cal(I)_m(R)$ 与仿射旗空间。
]

#theorem[Bruhat 唯一性][
设 $R$ 为非平凡交换环，$n >= 1$。把周期为 $n$ 的扩张仿射对称群单项式地嵌入 $L"GL"_n(R)$，记 $w$ 对应的矩阵为 $w_"mat"$。若 $b in cal(I)_n(R)$ 满足 $b^top w_"mat" b = w'_"mat"$，则 $w = w'$；相反 Iwahori 子群的相应陈述及其变体同样成立。
]
#proof[把等式按 $t$ 的各次幂展开，比较首末非零项即可逐步确定置换部分与平移部分。]

射影一侧的配套结果给出 $"Proj"$ 的 $k$-有理点与 $"Spec" k$-截面的对应、齐次完全交在标准仿射图卡上的维数与正则性判别、理想的齐次化、有限域上的点计数以及仿射 Bézout 界。

== 有限域上 zeta 函数的有理性与 Deligne 纯性

设 $k$ 为有限域，$q = |k|$，$X$ 为 $k$ 上分离、拟紧、局部有限型的概形。闭点 $x in X$ 的留数次数为 $[kappa(x) : k]$，它沿 $k$-态射满足乘性塔律，并且局部有限型概形的闭点留数次数至少为 $1$。记 $N_m$ 为 $X$ 在 $q^m$ 次扩张上的有理点数。

#definition[Hasse–Weil zeta 级数][
$ Z(X/k, T) = op("exp")(sum_(m >= 1) N_m T^m / m) $
]

有理性由 Dwork 的 $p$-进方法证明。设 $p$ 为素数，$bb(C)_p$ 为 $p$-进复数域，其整数环的留数域特征为 $p$ 且代数闭。多项式 $X^(p^r) - X$ 的根组成子域 $bb(F)_(p^r)$，其中每个元素 $y$ 有唯一的 Teichmüller 提升 $tau(y)$：它被 $p^r$ 次幂固定，约化为 $y$，并与乘法及 Frobenius 幂相容。取 $pi in bb(C)_p$ 使 $pi^(p-1) = -p$，则 $norm(pi) = p^(-1/(p-1)) < 1$。Artin–Hasse 指数级数 $E_p(X) = op("exp")(sum_(j >= 0) X^(p^j) / p^j)$ 的系数全为 $p$-进整数。分裂函数 $theta(X) = op("exp")(pi (X - X^p))$ 及其层级乘积 $theta_a(X) = product_(i < a) theta(X^(p^i))$ 在半径 $p^((p-1)/(p p^a)) > 1$ 的圆盘上超收敛，因而在闭单位圆盘上可以求值；$zeta_p = theta(1)$ 是本原 $p$ 次单位根，并且对 $y in bb(F)_(p^(a m))$，$q = p^a$，有 $product_(j < m) theta_a(tau(y)^(q^j)) = zeta_p^(op("Tr")(y))$。由此得到有限域上的非平凡加性特征，它在 $bb(F)_(p^r)$ 上与求和正交。

Dwork 算子矩阵由 $A_(u v) = F(q u - v)$（当 $v <= q u$）给出。若 $A$ 满足双侧超度量衰减 $norm(A_(i j)) <= sigma^(w_i - w'_j)$，其中 $0 < sigma < 1$ 且 $w_i - w'_i -> infinity$，则闭途径迹 $t_k = op("Tr")(A^(k+1))$ 无条件收敛，Fredholm 行列式 $op("det")(1 - T A) = op("exp")(- sum_(k >= 1) t_k T^k / k)$ 是常数项为 $1$ 的整幂级数。

#lemma[Borel–Dwork 判别法][
设 $f = sum_(n >= 0) a_n X^n$ 为整系数形式幂级数，$a_0 = 1$。若存在 $B >= 1$ 使 $abs(a_n) <= B^n$，且在 $bb(C)_p$ 上存在整幂级数 $g, h$，$g(0) = 1$，使 $g f = h$，则存在 $P, Q in bb(Z)[X]$，$P(0) = Q(0) = 1$，使 $Q f = P$。
]

其算术核心是 Kronecker 的 Hankel 行列式判别法：若一个幂级数的 Hankel 行列式最终全为零，则它是有理的；以及 Fatou 引理，它把有理关系 $q_0 f = p_0$（$p_0, q_0 in bb(Q)[X]$）提升为常数项归一化的整系数表示。整有理性对乘法、有限乘积及除法封闭。

#theorem[Dwork–Grothendieck 有理性][
对有限域 $k$ 上任意分离、拟紧、局部有限型的概形 $X$，存在 $P, Q in bb(Z)[T]$，$P(0) = Q(0) = 1$，使 $Q(T) Z(X/k, T) = P(T)$。
]

#proof[把一般概形依次归约到环面超曲面的情形。环面情形由 Dwork 的迹公式把点计数写成核算子的迹，Fredholm 行列式给出 zeta 函数为两个整幂级数之商，再由 Borel–Dwork 判别法得到有理性与整系数性。]

另一条道路是 $ell$-进上同调。记 $X_(overline(k))$ 为几何基变换，$H^n (X_(overline(k)), overline(bb(Q))_ell)$ 为代数闭系数上同调，$"Frob"_q$ 为其上的几何 Frobenius 自同态。上同调带有典范的 $bb(Z)_ell$-模结构，零次上同调等同于取值于 $bb(Z)_ell$ 的连续函数，沿概形态射的拉回是反变的并与复合相容；系数扩张到 $bb(Q)_ell$ 与 $overline(bb(Q))_ell$ 后这些性质仍然成立。

#definition[逐点纯性][
设 $E$ 为域，$iota : E -> bb(C)$ 为嵌入，$F$ 为 $E$-线性自同态。称 $F$ 在参数 $(q, d)$ 处逐点纯于权 $w$，若它的每个特征值 $alpha in E$ 满足 $abs(iota(alpha)) = q^(d w / 2)$；把等号换成 $abs(iota(alpha)) <= q^(d w / 2)$，即得“权不超过 $w$”。
]

逐点纯性在 $q > 1$、$d >= 1$ 时权是唯一的；Tate 扭转使权移动 $2 r$，取幂与取对偶分别保持与反转权，短正合列中两端与中间项的纯性互相等价，而权严格不同的两个对象之间与 Frobenius 相容的线性映射必为零。

#theorem[Deligne 的 Weil 猜想][
设 $X$ 为有限域 $k$ 上光滑、正常的 $d$ 维概形。则 $Z(X/k, T) = product_(i = 0)^(2 d) P_i(T)^((-1)^(i+1))$，其中 $P_i in bb(Z)[T]$，$P_i(0) = 1$，且在 $bb(C)$ 上 $P_i(T) = product_(z in alpha_i) (1 - z T)$，$abs(z) = q^(i / 2)$；Betti 数满足对称性 $b_i = b_(2 d - i)$，迹公式为 $N_m = sum_(i = 0)^(2 d) (-1)^i op("Tr")("Frob"_q^m | H^i)$。
]

#proof[紧支上同调的 Weil II 权界定理给出：正常概形的 $H_c^n$ 权不超过 $n$，光滑概形的权不低于 $n$；光滑正常时两者合一，故 $H^n$ 纯于权 $n$。再由 Frobenius 等变的 Poincaré 对偶与 Grothendieck–Lefschetz 迹公式得到上述分解与对称性。]

#corollary[假设的必要性][
去掉正常性或光滑性，结论都会失效：穿孔仿射直线 $bb(G)_(m,k)$ 与仿射直线 $bb(A)^1_k$ 光滑但非正常，结节三次曲线 $V_+(X_1^2 X_2 + X_0 X_1 X_2 - X_0^3) subset bb(P)^2_k$ 正常但奇异，三者在 $d = 1$ 时均不满足上述结论。
]

作为对照，空概形、$"Spec" k$ 与射影空间 $bb(P)^n_k$ 满足全部结论；例如 $(product_(i = 0)^n (1 - q^i T)) Z(bb(P)^n_k / k, T) = 1$。一般地，光滑正常概形的点计数满足 $N_m <= sum_i b_i q^(m i / 2)$。

== 皮卡群、δ-环与射影丛的数值几何

设 $R$ 为交换环。伴随拟凝聚层函子 $M mapsto tilde(M)$ 把可逆 $R$-模与 $"Spec" R$ 上的可逆层一一对应，拟逆为整体截面函子。

#theorem[仿射皮卡同构][映射 $[M] mapsto [tilde(M)]$ 给出群同构 $"Pic"(R) tilde.equiv "Pic"("Spec" R)$，其逆为 $[cal(L)] mapsto [Gamma("Spec" R, cal(L))]$；该同构与基变换相容：沿 $"Spec" S -> "Spec" R$ 的拉回对应于标量扩张 $S times.o_R -$。]

#proof[可逆性在局部化与取整体截面下保持，余单位 $tilde(Gamma("Spec" R, cal(L))) tilde.equiv cal(L)$ 为同构。]

设 $X$ 为概形，$cal(L)$ 为 $X$ 上的可逆层。开集 $U$ 上的截面 $s$ 称为在 $U$ 上处处非零，如果其非零轨迹 $X_s$ 等于 $U$。处处非零的整体截面与同构 $cal(O)_X tilde.equiv cal(L)$ 一一对应，故 $[cal(L)]$ 在 $"Pic"(X)$ 中平凡当且仅当 $cal(L)$ 有处处非零的整体截面。非零轨迹沿态射的拉回是原像，张量截面的非零轨迹是两者之交；于是 $X mapsto "Pic"(X)$ 是反变函子。若仿射概形的整体函数环是局部环、半局部环或具有可正规化最大公因子的整环，则其皮卡群平凡；$"Pic"("Spec" bb(Z))$ 平凡，而 $bb(Z)[sqrt(-5)]$ 中可逆的非主理想 $(2, 1 + sqrt(-5))$ 给出非平凡类，整环 $R$ 的类群即 $"Pic"("Spec" R)$。

#definition[丰沛类][设 $X$ 为概形。称 $a in "Pic"(X)$ 是丰沛的，如果 $X$ 拟紧，且可被形如 $X_s$ 的仿射开集覆盖，其中 $s$ 是某个类为 $a^n$（$n > 0$）的可逆层的整体截面。]

丰沛类对正幂与张量积封闭，与整体生成的可逆层类相乘仍丰沛，沿仿射态射以及自拟紧概形的开浸入的拉回仍丰沛。若 $a$ 丰沛，则 $X$ 拟分离，形如 $X_s$ 的仿射开集构成拓扑基，且类为 $a^n dot [cal(F)]$ 的代表在 $n$ 充分大时整体生成。域 $K$ 上的射影直线 $bb(P)_K^1$ 不是拟仿射的，因为其整体正则函数只有常数；$cal(O)(d)$ 丰沛当且仅当 $d > 0$。

若 $pi : P -> B$ 有截面 $sigma : B -> P$，则 $pi^* : "Pic"(B) -> "Pic"(P)$ 单射且 $sigma^* pi^* = id$；分解经过皮卡群平凡的概形的态射，其迭代拉回平凡。乘积直纹概形 $bb(F)_(0,R) = bb(P)_R^1 times_("Spec" R) bb(P)_R^1$ 的第一投影有对角截面及由 $bb(P)_R^1$ 的截面诱导的水平截面；原点截面 $[1 : 0]$ 与无穷远截面 $[0 : 1]$ 的像不相交，故相应直纹纤维不相交。当 $"Pic"("Spec" R)$ 平凡时，外皮卡乘积 $"Pic"(bb(P)_R^1) times "Pic"(bb(P)_R^1) -> "Pic"(bb(F)_(0,R))$ 单射。

在数值方面，设 $b : L times M -> P$ 为双线性配对，其左根记为 $op("rad")(b)$。若 $L$ 上的双线性型在任一变量落入左根时取零，则唯一下降到左数值商上；特别地，对称非退化型 $B$ 的自配对在商上与 $B$ 等距同构。满足 $B(xi, xi) = d$、$B(xi, F) = 1$、$B(F, F) = 0$ 的 $(xi, F)$ 称为次数 $d$ 的相对超平面—纤维对，其正交补与 $R times R$ 的直和给出 $M$ 的正交直和分解；在 Leray–Hirsch 情形，这给出 $M_B times R tilde.equiv M$。

秩二直纹数值模 $R times R$ 中取 $C_0 = (1, 0)$、$F = (0, 1)$、$C_+ = C_0 + e F$，交形式为 $I_e((a_1, b_1), (a_2, b_2)) = -e a_1 a_2 + a_1 b_2 + b_1 a_2$。纤维平移 $(a, b) mapsto (a, b + c a)$ 在 $m - n = 2c$ 时给出等距同构，故整数情形中 $I_n$ 与 $I_m$ 等距同构当且仅当 $n - m$ 为偶数。$bb(P)^1(k) times bb(P)^1(k)$ 中的竖直直纹纤维与 $bb(P)^1(k)$ 自然双射。

设 $N$ 是 $R$-模 $V$ 的幂零自同态，$w in bb(Z)$。以核—像公式定义
$ M_k(N, w) = union.big_(p - q <= k - w) lr((op("ker") N^(p + 1) inter op("im") N^q)) ， $
其中 $p, q$ 遍历自然数。

#theorem[单值化权滤过][若 $N$ 幂零，则上述滤过递增、分离、穷尽，满足 $N(M_k) subset M_(k - 2)$，且对每个 $r in bb(N)$，$N^r$ 诱导 Hard Lefschetz 同构 $op("Gr")_(w + r)^M V tilde.equiv op("Gr")_(w - r)^M V$。反之，任何以 $w$ 为中心并满足这些条件的滤过都等于它。]

#proof[核—像公式对任意环成立；Jordan 链基给出分次上的线性等价，链长有界时即得全部公理，再与任一满足公理的滤过逐项比较得到唯一性。]

该滤过与平坦代数的基变换相容。若 $N$ 是非退化型 $B$ 的无穷小等距，则 $k + l < 2w$ 时 $M_k$ 与 $M_l$ 正交，且 $M_k^perp = M_(2w - 1 - k)$。设 $Q$ 对该滤过权正交，即 $k + l < 2w$ 时 $Q(W_k, W_l) = 0$，且 $N$ 是 $Q$ 的无穷小等距，则 $Q_r([x], [y]) = Q(x, N^r y)$ 定义 $op("Gr")_(w + r)$ 上的扭曲分次 Weil 型：其权对称符号由 $(-1)^w$ 变为 $(-1)^(w + r)$，不同的 Lefschetz 本原幂彼此正交，自反非退化时 $Q_r$ 非退化。

固定素数 $p$。$delta$-环是带有 $p$-导子 $delta : A -> A$ 的交换环，使得 $phi(x) = x^p + p delta(x)$ 是环自同态；$delta$ 与 $phi$ 交换，在 $p$-无挠环上 $delta$-结构由 $phi$ 唯一确定。元素 $d$ 称为特出的，若 $delta(d)$ 是单位；在 $(p, d)$ 含于 Jacobson 根时，$d$ 特出当且仅当 $p in (d, phi(d))$。Joyal 的截面定理断言，$delta$-环结构与第一坐标投射的环截面 $A -> W_2(A)$ 一一对应。

#theorem[余自由 $delta$-环][对任意 $delta$-环 $A$ 与交换环 $R$，与第零坐标投射复合给出自然双射 $"Hom"_delta(A, W(R)) tilde.equiv "Hom"("ring")(A, R)$；对应于 $f$ 的 $delta$-提升的第 $n$ 个 ghost 坐标为 $f(phi^[n] a)$，而 Witt 向量对环同态的函子性是 $delta$-同态。]

Witt 向量满足 $F([r]) = [r]^p$、$V(x) V(y) = V(p x y)$ 与 $(V u)^p = p^(p - 1) V(u^p)$；当 $(p)$ 含于 Jacobson 根或 $p$ 幂零时，Witt 向量是单位当且仅当第零坐标是单位。$W(R)$ 上的 $delta$-结构满足 $F(x) = x^p + p delta(x)$，$delta(x)$ 的第零坐标为 $x_1$。

广义 Cartier 除子是 $W(R)$ 上的可逆模连同到 $W(R)$ 的线性映射，其商环由像生成的理想给出；基变换由标量扩张给出，并在同构与商环上函子化。若对每个 $x$ 有 $(D(x))_0$ 在 $R$ 中幂零，且 $(D(x))_1$ 生成整个 $R$，则称 $D$ 为 Cartier–Witt 除子。

#theorem[Bhatt–Lurie $p$-幂零定理][若 $p$ 在 $R$ 中幂零，则对每个 Cartier–Witt 除子 $D$，$p$ 在商环 $W(R) slash D$ 中幂零。]

若对所有 $x$ 有 $(D(x))_0 = 0$，则称 $D$ 位于 Hodge–Tate 轨迹；此时第零坐标诱导满射 $W(R) slash D arrow.r.twohead R$。特征 $p$ 的完美环上，由 $p$ 生成的 de Rham 除子的商环同构于 $R$，自同构群同构于 Frobenius 不变的单位群。

最后，设 $G$ 为拓扑群，$Gamma$ 为其子群。若 $Gamma$ 离散且 $G slash Gamma$ 紧，则称 $Gamma$ 为余紧格；若 $Gamma$ 离散、可数并具有余体积正且有限的基本域，则称 $Gamma$ 为测度格。两者在共轭下不变。$bb(Z)$ 是 $bb(R)$ 的余紧格，Lebesgue 余体积为 $1$；$n bb(Z)$（$n != 0$）亦然，而 $lr(\{ 0 \})$ 两者皆非。

== 射影空间的嵌入与割线几何

设 $R$ 为交换环，$iota$ 为指标集。坐标射影空间是分次多项式环的射影谱，自带到 $R$ 的谱的结构态射。

#definition[坐标射影空间][
  令 $bb(P)(iota; R) = "Proj" R[X_i | i in iota]$。当 $iota$ 非空时，沿结构态射的拉回给出整体正则函数环的同构 $R tilde.eq Γ(bb(P)(iota; R), cal(O))$，并且该空间非空当且仅当 $iota$ 非空而 $R$ 非平凡。
]

标准仿射开 $D_(+)(X_i)$ 是局部化环 $R[X_j]_(X_i)$ 的谱；这一模型与对称代数模型以及通常的 $n$ 次射影空间典范同构。坐标超平面 $V_(+)(X_i)$ 是闭浸入，且拉回扭曲层 $cal(O)(m)$ 保持不变。

对指标集 $sigma, tau$，两个坐标射影空间在 $R$ 上的纤维积典范同构于 Segre 子代数的射影谱，其到 $bb(P)(sigma times tau; R)$ 的态射是闭浸入，像集是全体二次式 $W_(i_1 j_1) W_(i_2 j_2) - W_(i_1 j_2) W_(i_2 j_1)$ 的射影零点集；标准开 $D_(+)(W_(i j))$ 的原像恰为两个因子的标准开之积。特别地，$bb(P)^1_R times bb(P)^1_R$ 的像是 $bb(P)^3_R$ 中的光滑二次曲面，而当 $sigma$ 只有一个元素时该嵌入是同构。Veronese 子代数不改变射影谱，由此得到闭浸入 $nu_(n,d): bb(P)^n_R arrow.r.hook bb(P)^(M-1)_R$，其中 $M = binom(n+d, n)$；$d = 1$ 时它是同构，$d = 2, n = 1$ 时像为扭结二次曲线。

设 $K$ 为域，$X subset bb(P)(V)$。其仿射锥 $C(X)$ 由零向量与 $X$ 的所有非零代表组成，$X$ 的射影维数是锥的坐标环的 Krull 维数减一。$k$ 阶割线轨迹是至多 $k$ 个点的射影张成之并，其 Zariski 闭包记为 $sigma_k(X)$，其仿射锥由 $C(X)$ 中向量的 $k$ 重和组成。仿射 Krull 维数在 Zariski 闭包与可逆线性坐标变换下不变，对并取最大，在多项式映射与线性映射下不增，并对乘积与 Minkowski 和有加性上界。两个子集 $A, B$ 的仿射 join 是所有 $s a + t b$ 的 Zariski 闭包，割线锥是所有 $t(a - b)$ 组成的数乘不变锥；二者的维数分别不超过 $op("dim") A + op("dim") B + 2$ 与 $op("dim") A + op("dim") B + 1$，当 $A, B$ 为数乘不变锥时两个界都改进为 $op("dim") A + op("dim") B$。

#theorem[Terracini 引理][
  设 $K$ 为特征零的域，$X subset bb(P)(iota -> K)$ 带有稠密的多项式参数化。则 $sigma_k(X)$ 的射影维数等于 $k$ 个参数化切空间之并的维数的最大者减一。因此，若 $d = op("dim") X$ 而 $N = |iota| - 1$，则 $op("dim") sigma_k(X) <= min(k d + k - 1, N)$；若这些切空间线性无关，或它们的和充满环境空间，则取等。
]

线性投影由线性映射 $G: V -> W$ 给出，其定义域由代表直线与 $ker G$ 不交的点组成。

#lemma[割线回避准则][
  定义域中的两点有相同的像，当且仅当它们的射影 join 与投影中心相交。因此，投影在子集 $X$ 上单射，当且仅当 $X$ 的割线集与 $ker G$ 的射影化不相交。
]

#proposition[有理正规曲线的行列式刻画][
  对任意域 $K$ 与 $d >= 1$，$nu_d: bb(P)^1(K) -> bb(P)^d(K)$ 的像恰为全体 Hankel 二次式 $X_i X_(j+1) - X_(i+1) X_j$（$0 <= i < j <= d-1$）的射影零点集。特别地，$d = 3$ 时扭结三次曲线由三个二次式截出。
]

曲线上任意至多 $d + 1$ 个互异点的代表线性无关，故任意真射影子空间至多与它交于 $d$ 点；当 $d >= 3$ 时，由四个互异点确定的两条割线互不相交；投影中心避开割线集时，投影限制在曲线上是单射。

设变量按有限指标集 $kappa$ 分组，第 $l$ 组有 $r_l$ 个变量。对多重次数矩阵 $d_(j l)$，令 $B(r, d)$ 为 Chow 多项式 $product_j (sum_l d_(j l) Y_l)$ 中 $product_l Y_l^(r_l)$ 的系数。

#theorem[多齐次 Bézout 定理][
  设 $K = bb(C)$，$F$ 为方程数等于 $sum_l r_l$ 的方形多项式组，其第 $j$ 个方程在第 $l$ 组中的次数不超过 $d_(j l)$。则 $F$ 的孤立零点集有限，且其基数不超过 $B(r, d)$。该界对多重次数单调，并且关于变量与方程的重排不变。
]

零点在标准仿射图表中 Jacobian 满射这一正则性条件与图表的选取无关。正则方形系统在系数空间中稠密，任意两个正则系统可由两段折线相连；每个正则方形系统的零点个数恰为 $B(r, d)$，显式的 Vandermonde 起始系统即达到该界。孤立零点处形式 Jacobian 行列式不恒为零，且孤立零点在充分小的光滑扰动下仍留在任意给定的隔离球内。

#lemma[光滑性的判别][
  设 $K$ 为域，$f$ 为 $d$ 次齐次多项式，且 $d$ 在 $K$ 中非零。则 $V_(+)(f)$ 光滑，当且仅当在每个非零零点 $v$ 处存在 $i$ 使 $frac(partial f, partial X_i)(v) != 0$。
]

于是 Fermat 超曲面光滑，Fermat 锥 $g + X_n^d$ 光滑当且仅当 $g$ 光滑，不相交变量之和 $g_1 + g_2$ 光滑当且仅当两者都光滑。非奇异射影超曲面是相对维数 $n$ 的光滑概形，其局部环正则；$bb(P)^4$ 中的正次数非奇异超曲面是光滑射影三重簇，而 $bb(P)^1$ 上光滑的二元 $d$ 次型恰有 $d$ 个零点。对不相交变量之和定义的超曲面，Katsura–Shioda 有理映射在余维数 2 的不定中心处爆破后解消为到该超曲面的满射。

其余结构可概括如下。代数闭域上，多射影闭集沿任意因子子集的投影仍是闭集。有限点集 $Z$ 对 $d$ 次齐次式给出独立条件，当且仅当 $op("dim")_K [I(Z)]_d = binom(n+d, n) - |Z|$；至多 $d+1$ 个点的任意有限点集总给出独立条件。线丛类相对 $R$ 非常 ample，是指它可沿某个浸入自射影谱拉回 $cal(O)(1)$；概形在 $R$ 上射影，当且仅当它正常且携带这样的类。

== 射影谱上的有理点与实代数几何的若干定理

#definition[相对赋值点与有理点][
设 $f : X -> S$ 与 $g : T -> S$ 为概形态射。$f$ 在 $g$ 上的相对 $T$-赋值点，是指复合后等于 $g$ 的态射 $x : T -> X$。当 $S = "Spec" k$ 而 $L$ 是 $k$ 上的域时，$X$ 的 $L$-有理点是指复合后等于 $"Spec" k -> "Spec" L$ 的态射 $"Spec" L -> X$。
]

赋值点在 $X$ 方向协变、在 $T$ 方向逆变，$S$-同构与基变换都给出典范双射，纤维积的赋值点化为两个因子的赋值点之积。对仿射 $k$-概形 $"Spec" A$，$L$-有理点与 $k$-代数同态 $A -> L$ 一一对应；一般地，有理点按点 $p in X$ 分解为剩余域 $k(p)$ 到 $L$ 的同态的不交并。沿预浸入推前时，其像恰由落在该浸入的像中的有理点组成。

Grothendieck 射影谱 $"Proj"("Sym"_R M)$ 对任意 $R$-模 $M$ 都是 $R$-概形，不假设 $M$ 自由或有限生成。

#theorem[射影谱的有理点][
设 $R$ 为交换环，$M$ 为 $R$-模，$L$ 为 $R$ 上的域。则 $"Proj"("Sym"_R M)$ 的 $L$-有理点与 $"Hom"_R(M, L)$ 的射影化典范双射。特别地，$bb(P)^1_R$ 的 $L$-有理点与 $L$ 添上无穷远点一一对应。
]

非零的 $R$-线性映射 $v : M -> L$ 给出整体齐次坐标，由此决定一个态射 $"Spec" L -> "Proj"("Sym"_R M)$；乘以非零标量不改变所得的点，故该构造下降到射影化，反方向由有理点在各仿射图上的坐标读出。

设 $R$ 为赋值环，$K$ 为其分式域。若 $f : X -> "Spec" R$ 满足赋值判别准则（特别地，若 $f$ 固有），则限制到一般纤维给出 $R$-截面与 $X(K)$ 的点之间的双射。特别地，$bb(P)^1_R$ 的 $R$-截面与 $K$ 添上无穷远点一一对应。取 $R = bb(Z)_((2))$ 可见 $bb(P)^1_R$ 的每个 $bb(Q)$-点唯一延拓为截面，而仿射直线上的同一限制映射只是单射。

#theorem[射影零点定理][
设 $A$ 为 $bb(N)$-分次交换环，不假设诺特性或有限生成，$I$ 为齐次理想，$A_(+)$ 为无关理想。则 $I$ 的射影零点集的消失理想等于 $I$ 的根理想的无关饱和；该零点集为空当且仅当 $A_(+)$ 含于 $I$ 的根理想。
]

饱和齐次理想恰为等于其无关商理想、或等于其无关饱和的理想。由此得到 Zariski 闭子集与根的饱和齐次理想之间的反序同构，不可约闭子集对应素理想，射影谱为准 sober 空间。保次同态 $f : A -> B$ 在开集 $"Proj" B without V(f(A_(+)) B)$ 上诱导部分射影态射，当 $B_(+)$ 含于 $f(A_(+))$ 的根理想时是整体态射；若 $f$ 在所有次数不小于某个 $d_0$ 上满射，则该态射为闭浸入，若为双射则为同构。特别地，$A$ 的 $d_0$-截断分次子环与 $A$ 的射影谱典范同构。

称域 $L$ 为伪代数闭的，如果 $L$ 上每个几何整的代数簇都有 $L$-有理点。

#theorem[Fried–Jarden 曲线判别准则][
设 $K$ 为特征零的域，$L$ 为 $K$ 的代数扩张。则 $L$ 伪代数闭当且仅当 $K$ 上每条几何整的正则固有曲线都具有 $L$-有理点。
]

代数闭域都是伪代数闭的，而有限域与有序域不是。在伪代数闭扩张上，$L$-有理点在几何整簇中 Zariski 稠密，绝对不可约多项式必有 $L$-零点。准则中“代数扩张”不可省：$bb(C)(t)$ 不是伪代数闭域，尽管 $bb(C)$ 上每条几何整正则固有曲线在 $bb(C)(t)$ 中都有点。

#theorem[锥形 Carathéodory 定理][
设 $V$ 为有限维实向量空间，$S subset V$。则 $S$ 的锥包中的每个元素都是 $S$ 中至多 $op("dim") V$ 个线性无关元素的正线性组合。
]

证明对表示中所用元素的个数作归纳：若这些元素线性相关，则它们之间的一个线性关系允许消去其中一个系数而保持和与非负性，直到剩下的元素线性无关。

应用于二次齐次映射：若 $Phi : V -> W$ 连续、满足 $Phi(t v) = t^2 Phi(v)$，且 $Phi(v) = 0$ 蕴含 $v = 0$，并设其像生成显著尖锥，则其像的锥包恰为 $op("dim") W$ 项和集，且 $k$ 项和集为闭集。有限维空间中闭尖锥等于其双对偶，显著闭尖锥与只交于零的线性子空间可被线性泛函严格分离。分次子模滤过上的非负截面锥与平方和锥对分次乘积封闭，有限维时平方和锥满足项数界，并在适当假设下是闭的且满足双极对偶。

#theorem[两方程的等式簇可描绘性][
设 $f, g in bb(R)[x_0, dots, x_(d-1), y_0, y_1]$，$S subset bb(R)^d$ 为单连通的 $dim$ 维实解析子流形。若 $(f, g)$ 关于纤维变量的次数恒定且非零，其纤维既约因子在 $S$ 上两两互素，并存在非零的广义判别式 $D$ 在 $S$ 上阶不变，则 $(f, g)$ 在 $S$ 上解析簇可描绘：实纤维零点集被有限个实解析截面覆盖，且各截面上的符号不变。
]

#proof[
在判别式阶不变的点上，正则零点处的实解析分支可沿 $S$ 延拓，而孤立复公共零点处的交数重数局部守恒，排除了分支的合并与消失；再由 $S$ 的单连通性用覆盖空间把局部结论整体化。局部解析阶、Rückert 解析零点定理以及 Weierstrass 结式阶与交数重数之间的桥为上述步骤提供工具。
]

离散赋值环上，非退化方阵的余核的长度等于其行列式的加性赋值，首一多项式的结式亦然。

== 实矩阵群的 Zariski 闭包与正则轨迹

设 $N$ 为正整数，$M_N$ 为 $N$ 阶实矩阵空间。将 $M_N$ 与坐标函数空间 $bb(N) times bb(N) -> bb(R)$ 线性等同后，$M_N$ 继承 $N^2$ 维仿射空间的 Zariski 拓扑。

#definition[多项式矩阵映射][设 $m, n$ 为正整数。映射 $f : M_m -> M_n$ 称为多项式矩阵映射，如果每个 $f(A)_(i j)$ 都是 $A$ 的元素的多项式。]

对集合 $S subset M_N$，令 $I(S)$ 为在 $S$ 上处处为零的坐标多项式所成的理想，其零点集 $overline(S)$ 称为 $S$ 的 Zariski 闭包，满足 $overline(S) = S$ 的集合称为 Zariski 闭集。坐标多项式环是 Noetherian 环，故 Zariski 闭集的降链稳定。若 $Gamma$ 是 $"GL"_N(bb(R))$ 的子群，则其底层矩阵集合的 Zariski 闭包与 $"GL"_N(bb(R))$ 的交给出一个子群，记作 $overline(Gamma)$。

#definition[Zariski 连通与多项式同态][非空集合 $S subset M_N$ 称为 Zariski 连通的，如果不存在 Zariski 闭集 $U, V$ 使得 $S subset U union V$、$S inter U$ 与 $S inter V$ 不交，而 $S$ 既不包含于 $U$ 也不包含于 $V$。群同态 $rho : G -> "GL"_r(bb(R))$ 称为多项式的，如果它由某个多项式矩阵映射 $M_N -> M_r$ 限制得到。]

#theorem[有限指数子群的闭包][设 $overline(Gamma)$ 是 Zariski 连通的。则 $Gamma$ 的每个有限指数子群与 $Gamma$ 有相同的 Zariski 闭包；特别地，$overline(Gamma)$ 的 Zariski 闭的有限指数子群只能是它自身，且非平凡的 $Gamma$ 是无限群。]

#proof[有限指数子群给出闭包在闭集下的有限分解，由连通性可知该子群在 $overline(Gamma)$ 中仍稠密。]

#definition[无紧因子与不可约作用][子群 $G$ 称为没有紧代数因子，如果每个多项式同态 $rho : G -> "GL"_r(bb(R))$ 只要像有界就必平凡；这里有界性按元素绝对值、算子范数或 Frobenius 范数给出，三者等价。$G$ 在 $bb(R)^N$ 上的作用称为不可约的，如果 $G$-不变线性子空间只有 $0$ 与 $bb(R)^N$；若每个有限指数子群的作用都不可约，则称 $G$ 强不可约。]

#lemma[稠密子群性质的传递][若 $G$ 没有紧代数因子，且 $Gamma subset G subset overline(Gamma)$，则 $Gamma$ 在多项式同态 $rho$ 下的像的 Zariski 闭包也没有紧代数因子。]

线性子空间的稳定子群总是 Zariski 闭的。若 $overline(Gamma)$ 是 Zariski 连通的且在 $bb(R)^N$ 上不可约，则 $Gamma$ 强不可约。直和情形：若 $H$ 与 $K$ 分别在 $V$ 与 $W$ 上不可约、$dim W > 1$，而 $G$ 包含块对角群 $H times K$ 且不保持 $V times 0$ 与 $0 times W$，则 $G$ 在 $V times W$ 上不可约。

#example[特殊线性群][对 $d >= 1$，"SL"(d, bb(R)) 是 Zariski 闭群，在 $bb(R)^d$ 上不可约，也没有紧代数因子；"SL"(d, bb(Z)) 由单位初等变换有限生成，并在 "SL"(d, bb(R)) 中 Zariski 稠密，因而 "SL"(d, bb(R)) 强不可约。对 $d >= 2$，它在无迹矩阵空间上的伴随共轭表示以及在对称矩阵空间上的合同表示都是不可约的。]

以下设 $R$ 为交换环，记 $op("Reg")(R)$ 为素谱中使局部化 $R_p$ 为正则局部环的素理想 $p$ 所成的集合。

#lemma[环上正则轨迹的基本性质][$op("Reg")(R)$ 对一般化稳定，等价地，其补集即奇异轨迹对特化稳定。若 $S = M^(-1) R$，则 $op("Reg")(R)$ 在 $op("Spec") R -> op("Spec") S$ 下的原像恰为 $op("Reg")(S)$；若 $R_f$ 正则，则主开集 $D(f) subset op("Reg")(R)$，Noetherian 情形下反之亦然。每个极大理想处局部化都正则，当且仅当 $op("Reg")(R)$ 为整个素谱，此时 $R$ 是既约环。]

#definition[概形的正则轨迹][设 $X$ 为概形。$op("Reg")(X)$ 是所有使茎 $cal(O)_(X,x)$ 为正则局部环的点 $x$ 组成的集合。]

在仿射概形上这与环论的正则轨迹一致；它对开浸入与同构在拉回下不变，并可沿开覆盖逐片判定。

#theorem[沿态射的行为][设 $f : X -> Y$ 为态射。若 $f$ 平坦，则 $f(op("Reg")(X)) subset op("Reg")(Y)$，故平坦满射下降“处处正则”这一性质。若 $f$ 平展，则 $f^(-1)(op("Reg")(Y)) = op("Reg")(X)$；若 $f$ 局部有限呈示，则在相对光滑轨迹上，点属于 $op("Reg")(X)$ 当且仅当其像属于 $op("Reg")(Y)$。]

#proof[局部环沿平坦与平展扩张上推或拉回正则性；相对光滑轨迹上的情形归结为剩余域的形式光滑性。]

一般地，正则轨迹未必是开集。称 $R$ 满足 $J_0$，若 $op("Reg")(R)$ 含非空开集；满足 $J_1$，若 $op("Reg")(R)$ 是开集；满足 $J_2$，若每个有限型 $R$-代数都满足 $J_1$。正则环与 Artin 环满足 $J_1$；非平凡的既约 $J_1$ 环满足 $J_0$；$J_2$ 对有限型代数、商、多项式环与局部化封闭；完美域及其本质有限型代数满足 $J_2$；$J_1$ 是 Zariski 局部的。概形称为 $J_2$ 概形，若每个仿射开子概形的截面环都是 $J_2$ 环；此时正则轨迹是开集，此性质对开覆盖局部、对有限型态射稳定。

#example[正则轨迹不是开集的情形][取最终为有理数的对偶数环元素序列所成的子环，它的正则轨迹不是开集，故不满足 $J_1$。对偶数环 $k[epsilon]/(epsilon^2)$ 的正则轨迹为空，它满足 $J_1$ 却不满足 $J_0$。]

#theorem[完美域上的光滑轨迹与一般正则性][设 $k$ 为完美域，$A$ 为本质有限型 $k$-代数，则 $A$ 相对于 $k$ 的光滑轨迹与 $op("Reg")(A)$ 相同；特别地，有限型 $k$-代数的正则轨迹是开集。对任意既约环 $R$，极小素理想处的局部化是域，故极小素理想都是正则点，$op("Reg")(R)$ 在素谱中稠密；既约概形亦然。若 $X$ 为局部 Noetherian 正规概形，则特化余高度不超过 $1$ 的点都是正则点。]

#proof[完美域上形式光滑性与正则性由剩余域的分离性相互转化；既约情形只需考察极小素理想处的零维局部环；正规概形则由主理想定理控制余维数不超过 $1$ 的点。]

== 奇点消解与 Néron–Popescu 一般去奇异化

#definition[光滑分解性质][设 $A$ 为交换环，$R$ 为 $A$-代数。称 $R$ 在 $A$ 上具有光滑分解性质，如果对任意有限呈示的 $A$-代数 $B$ 与 $A$-代数同态 $phi : B -> R$，存在光滑的 $A$-代数 $C$ 及同态 $B -> C$、$C -> R$，其复合等于 $phi$。]

该性质对光滑代数、代数等价、局部化与有向并封闭，并具有传递性；若 $A -> R$ 平坦而 $I subset A$ 为有限生成的幂零理想，则模 $I$ 的光滑分解可提升到 $A$。把有限呈示的代数写成 $A[X_1, ..., X_n]/(f_1, ..., f_m)$，若 Elkik 雅可比理想在 $R$ 中的像生成单位理想，则到 $R$ 的同态经过光滑的 $A$-代数分解。

正特征的情形依赖 $p$-基与幂级数。设 $K$ 为特征 $p$ 的域，以 $K^p(S)$ 记由 $K^p$ 与 $S subset K$ 生成的子域；称 $S$ 在 $K$ 中 $p$-独立，如果对每个 $x in S$ 都有 $x in.not K^p(S without \{x\})$。$p$-独立集对子集封闭并满足交换引理，故可扩充为与给定集合生成同一子域的极大者；有限 $p$-独立集上的 $p$-单项式在 $K^p$ 上线性无关，此结论及其幂级数形式是主要的计算工具。另一组工具是 Kunz 定理与 Radu–André 定理的逆命题（Frobenius 自同态或相对 Frobenius 平坦则环正则或同态正则），以及完备化的几何正则性与幂级数环的 Cohen 结构定理。借助这些可构造由正则局部 $k$-代数组成的 Cauchy 塔，其相邻阶段的误差落在 $frak(m)_R^(p^(n+1))$ 中，余极限 $A_infinity -> R$ 的相对 Frobenius 平坦；按 $p$-基的秩与维数的比较分两种情形，分别由余切独立性与塔的余极限处理。

约化基底上的局部-整体与完备化约化把上述分析组装起来：若 $A$ 约化、$R$ 为 Noether 环，且对每个真理想 $J$ 都有素理想 $q supset.eq J$ 使 $R_q$ 在 $A$ 上具有光滑分解性质，则 $R$ 本身具有。

#theorem[Néron–Popescu 一般去奇异化][设 $A -> R$ 为 Noether 环之间的正则同态。则 $R$ 可表为光滑有限型 $A$-代数的小滤过余极限。]

#proof[先由 Mac Lane 定理处理域的几何正则扩张，再作维数归纳：特征零的步骤由参数映射 $k[X] -> R$ 的素纤维正则且维数不增给出，特征 $p$ 的步骤由 $p$-基分解与 Cauchy 塔给出。一般基底的情形由分式域上的延拓与外层 Noether 归纳约化到域。有限呈示的代数已在余极限的某一阶段定义，故两种表述等价。]

作为推论，正则同态具有光滑分解性质；完美域上的正则 Noether 代数以及结构同态正则的半局部、局部 Noether 代数，分别具有半局部与局部的光滑局部化呈示。平坦性不可省：$bb(Z) -> bb(Z)/(2)$ 不平坦，因而没有这样的呈示。

在几何一侧，优良环提供了消解的舞台。称交换环为优良环，如果它 Noether、泛悬链、是 G-环且满足 J-2；该性质对同构、局部化、有限直积封闭且是 Zariski 局部的。概形称为优良的，如果其每个仿射开子概形的截面环都是优良环。

#definition[消解与强消解][设 $X$ 为概形。$X$ 的消解是源为正则概形的固有双有理态射 $f : Y -> X$；称为强消解，如果 $f$ 在 $X$ 的正则轨迹上限制为同构。]

消解与强消解对与修改的复合、对开子概形的限制封闭；若 $X$ 的正则轨迹是开集，强消解的例外轨迹落在其补集上，而有消解的概形其正则轨迹稠密。曲线情形是初等的：维数不超过 $1$ 的局部 Noether 整概形有消解当且仅当规范化态射有限，此时规范化为强消解，且任何消解典范地同构于规范化。

高维情形借助爆破。给定拟凝聚理想层 $I$ 与重数 $mu$，称 $(I, mu)$ 为标记理想，其奇异轨迹为使局部消失阶至少为 $mu$ 的点集；沿中心 $C$ 的爆破给出全变换、受控变换与严格变换，受控变换在 $I subset.eq C^mu$ 时是有效 Cartier 除子。$I$ 的主化是使 $I$ 的拉回成为有效 Cartier 除子的消解；对数消解还要求该拉回的根为域 $K$ 上的正规交叉除子。正规交叉除子在局部由坐标超平面的乘积给出，故为有效 Cartier、约化且所在概形光滑。

#theorem[特征零的强对数消解][设 $k$ 为特征零的域，$X$ 为 $k$ 上有限型的约化分离概形，$I$ 为 $X$ 上支集无处稠密的拟凝聚理想层。则存在 $k$-态射 $f : Y -> X$，它主化 $I$，使 $Y$ 光滑于 $k$ 且 $I$ 的拉回的根为 $Y$ 上的简单正规交叉除子，并在 $X$ 的正则轨迹上为同构。]

#proof[以标记理想与许可中心的爆破序列归纳地降低局部消失阶，并保持简单正规交叉边界；强消解与对数主化分别作为特例与嵌入形式得到，两个理想层的情形由乘积中心的共同主化推出。]

于是特征零域上有限型的约化分离概形都有强消解，整概形的情形还可要求源为整的且函数域不变。

#example[$A_(n-1)$ 双点][设 $(R, (pi))$ 为离散赋值环，$X_n = "Spec" (R[x, y]/(x y - pi^n))$。当 $n >= 2$ 时 $X_n$ 的非正则轨迹恰为原点；迭代 $floor(n / 2)$ 次原点爆破即得强消解。]

== 群概形作用、组合概形与奇点不变量

设 $C$ 为笛卡尔幺半范畴，$G$ 为群对象，$X$ 为其作用对象。作用图沿对角态射的拉回给出 $X$ 上的泛惯量对象，其在点 $x$ 处的纤维同构于稳定子群；右除差态射 $(x, y) mapsto x y^(-1)$ 给出 $G times G$ 的剪切自同构，并把对角与单位截面互化为笛卡尔方块，故两态射的等化子等同于沿差态射拉回单位截面。

作用称为自由的，若作用图是单态射。

#theorem[自由作用与固有作用的判别][自由作用等价于各试验对象上 $T$-点的消去律，也等价于 $T$-点的各向同性群平凡，且沿等变态射拉回保持。若 $G -> S$ 分离则作用分离；若 $G -> S$ 仿射而 $X -> S$ 分离，则作用图仿射；若 $G -> S$ 固有而 $X -> S$ 分离，则作用固有，此时各稳定子群固有，闭浸入点的轨道为闭集。]

群概形的分离性可由单位截面读出：对基变换稳定的态射性质满足于相对对角，当且仅当满足于单位截面 $S -> G$。于是群概形分离当且仅当单位截面是闭浸入，也当且仅当其像为闭集；拟分离对应单位截面拟紧，非分歧对应单位截面为开浸入。域上的群概形总是分离且拟分离；局部有限型且几何约化的群概形在域上光滑且正则，连通时为整概形。

对实辛矩阵 $g = mat(delim: "(", A, B; C, D)$ 与 Siegel 上半空间中的 $tau$，分式线性变换 $g dot tau = (A tau + B)(C tau + D)^(-1)$ 保持上半空间，因子 $J(g, tau) = C tau + D$ 可逆并满足上闭链律。该作用传递，$i$ 乘单位矩阵的稳定子同构于酉群；整辛群同构于 Riemann 形式 $Q_I$ 的等距群，周期映射使两边的稳定子对应，故整辛稳定子有限。

#theorem[代数横截性][设 $K$ 为特征零的代数闭域，带参数的多项式方程组 $Phi$ 在 $D(g) inter V(Phi)$ 上雅可比光滑。则存在非零的基参数多项式 $h$，使凡 $h(a) != 0$ 的特化，其竖直雅可比矩阵在相应纤维上处处满秩。]

证明依赖特征零的导子延拓引理：$K$-导子先延拓到分式域，再沿有限生成的域扩张延拓。超定系统在一般参数下纤维为空，有限多个系统可由同一个 $h$ 处理。秩为 $rho$ 的矩阵分层由 $(a - rho)(b - rho)$ 个加边子式方程给出，其光滑性来自关于补元的偏导计算。

#theorem[Kunz 判别][设 $K$ 为完美域，$f$ 在素理想 $p$ 处局部生成理想 $J$。则局部商环是正则局部环当且仅当雅可比矩阵在剩余域上的秩等于 $J$ 局部化后的高度；剩余域在 $K$ 上的超越次数等于变量个数减去该秩。完美性不可去。]

可逆多项式 $W_A = sum_i product_j X_j^(A_(i j))$ 由非负整数指数方阵 $A$ 给出。伴随矩阵给出欧拉型恒等式，$op("det")(A) W_A$ 属于雅可比理想；$op("det")(A)$ 为单位时 Milnor 代数与 Tjurina 代数同构。非奇异时权重为 $q_A = A_bb(Q)^(-1) bold(1)$，权重为正时 $W_A$ 关于清除分母所得的互素整数权重加权齐次。中心荷 $hat(c)(A) = sum_j (1 - 2 (q_A)_j)$ 在转置与块对角下不变。对称群 $G_A = bb(Z)^iota / A bb(Z)^iota$ 的阶为 $abs(op("det") A)$，Krawitz 配对给出 $G_(A^T) tilde.eq "Hom"(G_A, bb(Q) / bb(Z))$。

链块与环块是 Kreuzer–Skarke 分类的原子块：$op("det") C(a) = product_i a_i >= 2^n$，$op("det") L(a) = product_i a_i + (-1)^(n-1) >= 2^n - 1$；当 $a_i >= 2$ 时二者权重为正且原点临界点孤立。它们的 Milnor 代数有单项式基，环块的维数为 $product_i a_i$，并满足 Poincaré 对偶 $op("dim")_K M_m = op("dim")_K M_(n D - 2 sum_i w_i - m)$。

#proposition[加权齐次非退化性][在特征零的代数闭域上，设每个变量权重都小于次数 $d$。若 $f$ 在原点非退化，则其单项式支集满足条件 $"C1"$；反之，若次数为 $d$ 的指数集满足 $"C1"$，则可选取系数使所得多项式在原点非退化。]

设 $R$ 为交换环，$F$ 为顶点集上的向下封闭面族。坐标子空间概形是 $"Spec"(R[X_i] / chevron.l X_i : i in.not S chevron.r)$，同构于 $"Spec" R[X_S]$；Stanley–Reisner 概形 $X_F$ 是面环的谱，顶点有限时为各面坐标子空间的并。面的包含给出闭浸入，并运算给出基变换下的纤维积；$R$ 约化时这些概形约化。

#theorem[不可约分支与维数][设 $R$ 为整环且顶点集有限。$F$ 的极大面与面理想的极小素理想、以及 $X_F$ 的不可约分支之间有典范双射；$X_F$ 为整概形当且仅当 $F$ 只有一个极大面。其 Krull 维数等于 $op("sup")_(S in F) (op("dim") R + abs(S))$，在域上即 $op("sup")_(S in F) abs(S)$；纯维数 $d$ 当且仅当每个极大面恰有 $d$ 个顶点。]

最后设 $S subset bb(N)$ 为数值半群，$c(S)$ 与 $delta(S)$ 分别为其导子与亏格。Greuel 不等式给出 $c(S) <= 2 delta(S)$，$S$ 对称当且仅当等号成立。极小生成元集有限并生成 $S$，其个数不超过重数。半群代数 $k[S] subset k[X]$ 中 $X$ 整于 $k[S]$，故正规化态射 $"Spec" k[X] -> C_S$ 整且满射，并在 $n >= c(S)$ 的主开集上为同构；原点局部环的整闭包是 $k[X]$ 在原点处的局部化，且为有限模。

#theorem[单项式曲线的几乎 Gorenstein 性][对任意域 $k$ 与数值半群 $S$，$C_S$ 在原点处的局部环几乎 Gorenstein 当且仅当 $S$ 几乎对称；同样的判别对由 $S$ 的生成元给出的环面曲线原点成立。]

例如 $C_(chevron.l 3, 5, 7 chevron.r)$ 在原点为型 2 且几乎 Gorenstein，而 $C_(chevron.l 3, 7, 8 chevron.r)$ 同样为型 2 却不是；半三次尖点 $C_(chevron.l 2, 3 chevron.r)$ 的原点不是正则局部环。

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

== 稳定性条件、斜率滤过与曲面的格论不变量

稳定性理论以半闭上半平面中的实相位取代有理斜率：复数 $z$ 的相位为 $phi(z) = op("arg")(z) / pi$，Mumford 中心荷为 $Z(r,d) = -d + i r$。

#definition[切片与相位][设 $cal(C)$ 为预三角范畴。切片是对每个实数 $phi$ 指派一个对同构封闭且含零对象的性质 $cal(P)(phi)$，并与平移相容。每个非零对象 $E$ 都有 Harder–Narasimhan 塔，由此读出最大相位 $phi^+(E)$ 与最小相位 $phi^-(E)$；两个切片之间的距离是这两组相位之差的上确界。]

长度为 $1$ 的半开区间给出有界 $t$-结构的心，反之有界 $t$-结构典范地诱导一个切片。

在模格上，斜率由秩与次数交叉相乘得到。设 $L$ 为有界格，$"rk" : L -> bb(N)$ 为模秩，即在底元取零、严格单调并满足模等式；$"deg" : L -> G$ 为取值于线性有序交换环的凹次数。斜率行列式为 $Delta(x,y) = "deg" x * "rk" y - "deg" y * "rk" x$，相对情形以差值代替；区间 $[a,b]$ 称为斜率半稳定的，若对每个 $a <= x <= b$ 有 $Delta_("rel")(a,x; a,b) <= 0$。

跷跷板恒等式与模钻石不等式 $Delta_("rel")(x and y, x; y, x or y) <= 0$ 是全部论证的基础。

#theorem[模格上的 Harder–Narasimhan 滤过][在上述假设下，存在唯一的严格递增链 $bot = f_0 < f_1 < dots < f_n = top$，使每个相邻区间斜率半稳定且相对斜率严格递减。该滤过满足 Shatz 的支撑线不等式；在秩相等的条件下，次数相等恰好刻画链上的顶点。在斜率半稳定的格上，等斜率子格中的任意两个合成列 Jordan–Hölder 等价。]

#proof[取斜率最大的极大不稳定化元素，由模性可证其存在且唯一，归纳地除去它即得滤过。支撑线不等式与顶点唯一性来自凹性。]

阿贝尔范畴上的秩—次数对给出 Rudakov 斜率半稳定性：斜率不等的半稳定对象之间的态射为零，斜率相等时稳定对象的非零态射是同构，故其自同态环是除环。对箭图表示，子表示格逐顶点地是模格，总维数与 King 配对充当秩与次数；余特征标滤过的配对非负当且仅当表示 $theta$-半稳定。

几何不变量理论中，正次数齐次不变量的非零轨迹之并是射影半稳定轨迹。数值判别由权多面体给出：有限集 $S$ 在对偶求值下半稳定，当且仅当 $0 in op("conv")(S)$；环面情形下半不变单项式的存在性、权多面体的成员性与余特征标不等式三者等价。

在 $bb(P)^2$ 中吹起 $r$ 个一般位置的点，得到格 $bb(I)_(1,r)$，其上有 Lorentz 型双线性型 $B_r((d_1,a_1),(d_2,a_2)) = d_1 d_2 - sum_i a_1(i) a_2(i)$ 与典范类 $K_r = (-3, bold(1))$。该型非退化且幺模，$K_r$ 是特征向量。$(-1)$-类满足 $B_r(v,v) = B_r(K_r,v) = -1$，本原 $(-2)$-根与 $K_r$ 正交且自交为 $-2$；三点 Cremona 反射保型且固定 $K_r$。

当 $0 <= r <= 8$ 时，$(-1)$-类与本原 $(-2)$-根都是有限集，并可由有限个显式族穷尽：前者的个数依次为 $0,1,3,6,10,16,27,56,240$，后者依次为 $0,0,2,8,20,40,72,126,240$；次数界来自 Lagrange–Cauchy–Schwarz 恒等式，其余向量由 $K_r^perp$ 上的负定性排除。$r=6$ 时，$27$ 条线的交图是 $10$-正则的 Schläfli 图；$r=9$ 时 Eichler 族 $w_m = E_(9,0) + m(E_(9,0) - E_(9,8)) - (m^2+m) K_9$ 给出无穷多个 $(-1)$-类。

$r=6$ 时，两两正交的六个 $(-1)$-类（斜六元组 $a$）唯一确定平面类 $H_a$，满足 $3 H_a = -K_6 + sum_i a_i$，以及 $E_6$ 根 $r_a = 2 H_a - sum_i a_i$；补六元组 $b_i = a_i + r_a$ 是与 $a$ 构成 Schläfli double-six 的唯一选择，取补是对合。无序的 double-six 恰有 $36$ 个；二次 Cremona 变换与 Gale 对偶相容。

Zariski 分解的代数核心是 Stieltjes 矩阵，即对称、非对角元非正且正定的矩阵；其逆逐元非负、对角元严格为正，且乘以向量保序。设 $B$ 为对称双线性型，$C$ 为素曲线族，即不同曲线配对非负。负 Gram 矩阵为 Stieltjes 矩阵的有限指标集称为例外的，其曲线向量线性无关。

#theorem[Zariski 分解的存在唯一性][设 $D = P + N$，其中 $N = sum_omega w(omega) C_omega$ 的系数非负、支集例外，$P$ 对 $C$ 是 nef 的，且与支集中的每条曲线正交。则 $B(P,N) = 0$，$B(D,D) = B(P,P) + B(N,N)$，并且分解与系数函数由 $D$ 唯一确定；若 $D$ 与例外集 $S$ 中每条曲线配对非正且由逆矩阵给出的 $P_S(D)$ 是 nef 的，则分解可由 Stieltjes 求逆显式构造。]

#proof[正交性来自 $P$ 与支集曲线的配对，体积等式由 $B(P,N) = 0$ 展开得到；唯一性由 Stieltjes 矩阵乘法的保序性推出。]

多项式 Weierstrass 铅笔是 $R[X]$ 上的 Weierstrass 曲线，其仿射模型与射影模型对特化和基变换都是笛卡尔拉回。若系数满足次数界 $"deg" a_i <= i m$，则 $c_4$ 按权 $4m$ 齐次变换，并得到以射影直线为参数空间的图卡模型；域 $F$ 上的一般纤维是椭圆曲线当且仅当判别式非零。

#theorem[Shestakov–Umirbaev 野性判别][设 $F$ 为特征零域，$e$ 为 $F[X_0, X_1, X_2]$ 的 $F$-代数自同构，且固定至少一个坐标变量。若三个像的总次数之和大于 $3$，而其最高次齐次部分不两两代数无关，或其中之一属于另外两个生成的子代数，则 $e$ 不是驯自同构。]

#proof[对初等自同构可直接验证其最高次齐次部分落在其余两个生成的子代数中，仿射自同构同理，再对驯自同构群的生成元归纳。]

恒等自同构说明次数之和为 $3$ 的界是精确的，初等自同构 $X_0 |-> X_0 + X_1^2 + X_2^2$ 说明包含性假设不可省略。

== Theta 特征、拓扑直线配置与加权三维簇

设 $g$ 为非负整数，记 $V_g = bb(F)_2^g times bb(F)_2^g$，其元素写成 $(a, b)$。$V_g$ 上的标准辛配对为
$ e_2((a_1, b_1), (a_2, b_2)) = sum_(i=1)^g (a_1(i) b_2(i) + b_1(i) a_2(i)) $。

#definition[Theta 特征与 Arf 不变量][对 $c = (a, b) in V_g$，定义其 Arf 不变量为 $"Arf"(c) = sum_(i=1)^g a_i b_i in bb(F)_2$。映射 $q : V_g -> bb(F)_2$ 称为 $e_2$ 的二次加细，若对一切 $u, v in V_g$ 有 $q(u + v) = q(u) + q(v) + e_2(u, v)$。每个 $c in V_g$ 给出二次加细 $q_c(v) = "Arf"(v) + e_2(c, v)$；$"Arf"(c) = 0$ 的特征称为偶特征。]

亏格 $g = 3$ 时共有 64 个 theta 特征，其中偶特征 36 个、奇特征 28 个；偶特征可由平移后的基奇偶性唯一确定。Walsh 特征 $chi(a, b) = (-1)^(sum_i a_i b_i)$ 在 $bb(F)_2^g times bb(F)_2^g$ 上给出 Walsh–Hadamard 反演：连续两次带符号的变换复合后等于乘以 $2^g$。把它作用于 2 阶挠点上的 Weil 截面即得 Schrödinger 基，theta 群在其上作用为带符号的置换。

解析方面，设 $Omega$ 为 Siegel 上半空间中的周期矩阵。经典 Riemann theta 级数
$ theta(z, Omega) = sum_(n in bb(Z)^g) "exp"(pi i n^T Omega n + 2 pi i n^T z) $
绝对收敛并满足基本拟周期律；带特征的 theta 函数由 theta 值乘以指数因子得到，具有相应的级数展开、拟周期变换律与整数特征平移律。由 $N$ 阶挠特征构造的 Weil 函数在整个周期格上周期，并满足乘法上闭链恒等式，其常数由解析 Weil 配对给出。

#theorem[Koizumi–Riemann 倍加恒等式][对 $a, b in bb(F)_2^g$ 及其半整数代表 $a/2, b/2 in bb(C)^g$，平方 $theta[a/2, b/2](z, Omega)^2$ 是同一组半整数特征的 theta 函数在 $(2 z, 2 Omega)$ 处的线性组合，系数为 Walsh 符号。在 $2$ 可逆的交换环上，正向与逆向的 Koizumi 加法恒等式互相等价。
#proof[把 theta 级数按 $bb(Z)^g$ 模 $2 bb(Z)^g$ 分组，展开平方后用 Walsh 特征的正交性合并同类项；逆向恒等式由同一变换取逆得到。]]

现在转向射影平面中的直线配置。

#definition[伪直线与直线配置][设 $X$ 为拓扑空间。子集 $L subset.eq X$ 称为伪直线，若 $L$ 同胚于单位圆周且其补集连通。子集族 $cal(A)$ 称为拓扑直线配置，若每个成员都是伪直线，且任意两个不同成员恰交于一点。若 $X$ 同胚于 $bb(R)P^2$，且每对成员在其唯一交点处横截相交，则称 $cal(A)$ 为交叉伪直线配置。]

去掉拓扑条件便得到纯关联的组合理论：子集族 $cal(A)$ 称为关联直线配置，若任意两个不同成员恰有一个公共点。至少属于两个成员的点构成顶点集 $V(cal(A))$；过点 $p$ 的成员数 $r(p)$ 称为其重数，重数等于 $k$ 的顶点数记作 $t_k$；全体成员共点的族称为束。实射影平面中由对偶点的正交直线构成的族总是拓扑直线配置。

#theorem[对偶 De Bruijn–Erdős 定理][设 $cal(A)$ 为有限关联直线配置，$|cal(A)| >= 2$ 且不是束。则 $|cal(A)| <= |V(cal(A))|$，且等号成立当且仅当任意两个不同顶点恰好同在 $cal(A)$ 的一条直线上。
#proof[对顶点按重数分层计数有序对，得二项式恒等式 $binom(|cal(A)|, 2) = sum_(p in V(cal(A))) binom(r(p), 2)$；再沿每条直线累加 $r(p) - 1$，并对直线数作归纳。]]

拓扑直线配置在 $bb(R)P^2$ 上诱导无边界的多边形分解，其顶点、边、面分别对应配置的顶点、开边与补集分支。对闭多边形曲面模型作顶点的度与面的边数的加权计数，得到 Melchior 加权的 Euler–Cauchy 恒等式；代入射影胞腔分解中边数、角数与顶点重数的关系，即得 Melchior 不等式
$ 3 + sum_(k >= 4) (k - 3) t_k(cal(A)) <= t_2(cal(A)) $
与区域计数公式 $ |R(cal(A))| = 1 + sum_(p in V(cal(A))) (r(p) - 1) $。特别地每个这样的配置都有普通点；等号 $t_2 = 3$ 成立当且仅当每个顶点的重数至多为 3 且每个面都是三角形。秩 3 的手性图经无环重定向后可排序成射影布线图，而每张布线图都实现为实射影平面中的交叉伪直线配置，由此得到秩 3 的拓扑表示定理：每个底集有限的简单可定向秩 3 拟阵都同构于某个有限非束交叉伪直线配置的关联结构，且拟阵的独立超平面正是配置的普通点。

#theorem[Csima–Sawyer 界][设 $cal(A)$ 为有限非束交叉伪直线配置，且不与 7 条直线的 Kelly–Moser 配置组合同构。则 $6 |cal(A)| <= 13 t_2(cal(A))$。若 $|cal(A)| >= 8$，则无需排除 Kelly–Moser 配置。]

Kelly–Moser 配置有 7 条直线、9 个顶点而只有 3 个普通点，说明排除它是必要的；三条坐标直线构成的三角形配置则是上述结果的最小实例。

最后考虑加权射影空间中的三维簇。设 $K$ 为域，$bb(P)_K(w_0, dots, w_4)$ 为权 $w_i >= 1$ 的加权射影空间，$X_d$ 为其中次数为 $d$ 的加权超曲面。加权齐次单项式的个数可由动态规划递归计数。称 $X_d$ 良构，若任意四个权的最大公因数为 1 且任意三个权的最大公因数整除 $d$；称它在坐标顶点处拟光滑，若每个权 $w_i$ 或整除 $d$，或存在 $j != i$ 使 $w_j <= d$ 且 $w_i divides (d - w_j)$。

#theorem[典范加权超曲面的体积下界][设 $X_d subset bb(P)_K(w_0, dots, w_4)$ 为良构且顶点拟光滑的典范加权超曲面三维簇，即 $k_X = 1$。若 $p_g(X_d) >= 4$，则 $K_(X_d)^3 >= 2$。
#proof[对权与次数作分类枚举，用良构性与顶点拟光滑性排除低体积情形，并结合 Noether 型的体积不等式。]]

下界是最佳的：$X_(10) subset bb(P)(1, 1, 1, 1, 5)$ 达到 $K^3 = 2$；而 $X_(12) subset bb(P)(1, 1, 1, 1, 7)$ 虽良构却在顶点处不拟光滑，其 $K^3 = 12/7 < 2$，说明拟光滑性不可省去。相关的工具是有限阶元的谱投影：设 $g$ 为 $K$-代数中满足 $g^e = 1$ 的元，$K$ 的特征不整除 $e$ 且 $X^e - 1$ 完全分裂，则 $e^(-1) sum_(k=0)^(e-1) zeta^(-k) g^k$ 是 $g$ 的特征投影。

== 扇与格点多面体的环面几何

设 $N$ 为自由阿贝尔群，$i : N -> V$ 是它在实向量空间 $V$ 中的实现，使 $i(N)$ 为满秩格，并记 $M = "Hom"(N, bb(Z))$。尖凸锥 $sigma subset V$ 的对偶半群是
$ S_sigma = lr(\{ m in M | forall x in sigma, chevron.l m, x chevron.r >= 0 \}) $，
相应的仿射环面图为 $U_sigma = "Spec" bb(C)[S_sigma]$。

#definition[轨道理想][设 $tau$ 是 $sigma$ 的面。在 $tau$ 上恒为零的特征组成饱和子幺半群 $S_sigma inter tau^perp subset S_sigma$。令 $I_(sigma, tau)$ 为由指数不属于 $S_sigma inter tau^perp$ 的全部单项式生成的理想，则限制系数给出
$ bb(C)[S_sigma] slash I_(sigma, tau) tilde.eq bb(C)[S_sigma inter tau^perp] $。]

于是 $"Spec" bb(C)[S_sigma inter tau^perp] arrow.r.hook U_sigma$ 是闭浸入，它刻画 $tau$ 对应的轨道闭包；在无零因子的非平凡交换环上，$I_(sigma, tau)$ 是素理想。锥越大，正交半群越小，所以 $tau mapsto S_sigma inter tau^perp$ 反转包含关系。当 $sigma$ 为格有理锥时，它给出 $sigma$ 的面格与 $S_sigma$ 的饱和子幺半群格之间的反序同构，其逆由饱和子幺半群的公共零点集给出，证明依赖 Gordan 引理与面的局部化。若 $N_sigma$ 是 $sigma$ 在 $N$ 中生成的饱和子格，则它的秩等于 $sigma$ 的实线性张成的维数，而商格 $N slash N_sigma$ 的秩就是相应闭轨道环面的维数。

现设 $Sigma$ 是 $N$ 中的有限扇。每条射线 $rho in Sigma(1)$ 有唯一的本原格生成元 $u_rho$，并对应环面不变素除子 $D_rho$；特征 $m in M$ 给出主除子 $sum_rho chevron.l m, u_rho chevron.r D_rho$。

#theorem[环面除子类群][记 $"Cl"(Sigma)$ 为不变 Weil 除子模去主除子所得的群。若 $Sigma$ 的射线生成 $V$，则
$ "dim"_(bb(Q)) (bb(Q) times.o_"Z" "Cl"(Sigma)) + "rk" N = abs(Sigma(1)) $。
若这些射线生成整个 $N$，则 $"Cl"(Sigma)$ 是自由阿贝尔群，其秩为 $abs(Sigma(1)) - "rk" N$。]

例如 $bb(P)^1$ 的类群由次数同构于 $bb(Z)$；由 $lr((2, -1), (0, 1))$ 生成的奇异扇的类群则是 $bb(Z) slash 2 bb(Z)$。

Cox 齐次坐标环 $bb(C)[x_rho : rho in Sigma(1)]$ 按 $"Cl"(Sigma)$ 分次。锥 $sigma$ 的余集单项式 $hat(x)_sigma = product_(rho in.not sigma(1)) x_rho$ 生成无关理想 $B(Sigma)$；把 $x_rho$ 送到 $chi^(u_rho)$ 的环同态使 $B(Sigma)$ 的元素成为可逆元，其零次子代数同构于 $bb(C)[S_sigma]$。不变 Cartier 除子由整支撑函数刻画，即在每个锥上与某个整特征的实扩张重合的函数。支撑函数模去整体线性特征得到 Picard 群 $"Pic"(Sigma)$，它典范地映入 $"Cl"(Sigma)$；扇正则时此映射是同构，扇单纯时每个除子类有正整数倍落在其像中。$bb(P)^1$ 上的整支撑函数上凸当且仅当其次数非负，严格上凸当且仅当次数为正。

#theorem[环面概形的性质][扇 $Sigma$ 的环面概形 $X_Sigma$ 是正规概形，其结构态射 $X_Sigma -> "Spec" bb(C)$ 分离；当 $Sigma$ 正则时该态射光滑，当 $Sigma$ 完备时它是固有的。]

#proof[对偶半群是饱和的，故其半群代数是正规整环；两个仿射图的交由 $S_(sigma inter tau) = S_sigma + S_tau$ 描述，重叠处的乘法映射因此是满射。固有性由赋值判别法得到：特征在某个锥上非负便给出唯一的延拓。]

#theorem[星形细分的差异公式][设 $Sigma$ 正则，$sigma in Sigma$ 非零，记 $Sigma'$ 为沿 $sigma$ 的星形细分，新增射线 $rho_sigma$ 由 $sigma$ 的本原重心向量 $u_sigma = sum_(rho in sigma(1)) u_rho$ 生成。若 $K_Sigma = - sum_rho D_rho$ 是典范除子，则
$ K_(Sigma') - pi_sigma^* (K_Sigma) = (abs(sigma(1)) - 1) D_(rho_sigma) $。
特别地，该细分不改变典范除子当且仅当 $sigma$ 本身是一条射线。]

把平面 $bb(A)^2$ 沿正象限锥细分即得原点处的吹起，其差异为 $D_(rho_sigma)$。

#theorem[Cox 几何商][设 $Sigma$ 的射线生成 $V$。群 $"Hom"("Cl"(Sigma), bb(C)^times)$ 对角作用于 $bb(C)^(Sigma(1)) without V(B(Sigma))$，其轨道空间到 $X_Sigma$ 的复点集的映射是满的，并且是双射当且仅当 $Sigma$ 为单纯扇。]

#proof[在每个基本图上，零次局部化的商给出相应的仿射图；非单纯锥带有非平凡的稳定子，使轨道空间中出现多余的点。]

设 $P subset bb(R)^2$ 是内部非空的格点多边形，$L = P inter bb(Z)^2$，$Sigma_P$ 为其内法向扇。对 $c in bb(C)^L$ 令 $f_c = sum_(m in L) c(m) chi^m in bb(C)[bb(Z)^2]$，它在 $X_(Sigma_P)$ 中定义一条闭子概形。

#theorem[平面格点多边形的 Baker–Khovanskii–Bertini 定理][存在一个非零齐次多项式 $Delta$，使得当 $Delta(c) != 0$ 时，$f_c$ 不可约，其零点集的闭包是 $X_(Sigma_P)$ 中的光滑射影曲线，并且这条曲线的亏格等于 $P$ 的内部格点数。]

#proof[不可约性来自支撑和的包含关系与严格的和集基数界；光滑性由各边初始多项式的非退化性得到；亏格则通过典范微分的零点与极点计数算出。]

多边形内部为空时该结论不再成立。

== 经典代数簇的 Zariski 几何与热带化

设 $K$ 为任意域，$sigma$ 为坐标指标类型，点空间 $sigma -> K$ 上的经典仿射 Zariski 拓扑以多项式理想的零点集为闭集。

#definition[经典仿射 Zariski 拓扑][对 $K[X_sigma]$ 的每个理想 $I$，记 $V(I) = lr(\{ x in sigma -> K | forall p in I, p(x) = 0 \})$。经典仿射 Zariski 拓扑以诸 $V(I)$ 为闭集。]

零点集与理想运算相容：$V(I + J) = V(I) inter V(J)$，$V(I inter J) = V(I) union V(J)$，闭包对有限并分配，单点集皆闭。无限域上只有零多项式在全空间上恒为零，故消失理想为零的集合恰为 Zariski 稠密集。若 $K$ 是 $T_1$ 完美拓扑域，乘积拓扑下内部非空的子集是 Zariski 稠密的。

#theorem[不可约性与素理想][对任意域 $K$ 与任意指标类型 $sigma$，子集 $S subset sigma -> K$ 不可约当且仅当其消失理想为素理想。]

#proof[闭集与理想的对应把闭集的并、交分别翻译成理想的交、和，不可约性恰对应素性。]

不可约分支是含于 $S$ 的极大不可约子集。坐标数有限时该拓扑是 Noetherian 的，Krull 维数不超过 $abs(sigma)$，无限域上恰为 $abs(sigma)$。多项式曲线除有限多个参数外落在 $S$ 中时，其在任意参数值处的取值属于 $S$ 的闭包；闭集在上三角 Borel 子群下稳定时，其 $op("GL")_2(K)$-饱和仍为闭集。

#theorem[复数域上的两种闭包][设 $sigma$ 有限。对 $sigma -> bb(C)$ 的每个 Zariski 可构造子集 $E$，欧氏闭包等于 Zariski 闭包；特别地，$E$ 为 Zariski 闭集当且仅当它为欧氏闭集。]

#proof[关键是不可约闭簇的每个非空 Zariski 开子集在其中欧氏稠密，再把可构造集分解为有限多个局部闭集。]

非零复多项式的零点集测度为零且内部为空，其补集开、稠密并道路连通。实数域上结论失效：去点的实结点三次曲线欧氏闭却非 Zariski 闭。

#definition[域上的代数簇][设 $K$ 为域，$X$ 为 $K$-概形。若 $X$ 整且结构态射 $X -> "Spec" K$ 分离、局部有限型、拟紧，则称 $X$ 为 $K$ 上的代数簇；再要求 $X$ 仿射、结构态射正常、结构态射光滑，分别得到仿射簇、正常簇与光滑簇。]

代数维数是函数域在 $K$ 上的超越次数。$"Spec" A$ 是仿射簇当且仅当 $A$ 是有限生成的整 $K$-代数；簇是 Noetherian、Jacobson、绝对分离的概形，开子概形与整闭子概形仍是簇，光滑簇是正则概形。几何整性等价于函数域是 Weil 正则扩张，$K$ 完美时等价于 $K$ 在函数域中整闭；标量扩张与纤维积保持几何整性。泛闭的连通既约 $K$-概形到拟仿射概形的态射必为常值，故正维数的整局部有限型 $K$-概形不可能既正常又拟仿射。

#theorem[多项式像的维数与纤维][设 $K$ 为无限域，$sigma$、$tau$ 有限，$P$ 为多项式映射，$h != 0$。则不可约集在 $P$ 下的像及其闭包的维数不超过 $abs(sigma)$；若 $D(h)$ 上每个非空纤维维数至少为 $c$，则像的维数不超过 $abs(sigma) - c$；若 $K$ 代数闭且可构造集 $Z$ 的纤维皆有限，则像与 $Z$ 维数相同。]

#proof[上界来自坐标环的 Krull 维数，纤维下界经 Noether 正规化化为整扩张的秩的估计，有限纤维情形再用闭点与坐标环维数的对应。]

特征零下，基本开集 $D(h)$ 的像 Zariski 稠密当且仅当其中某点处 Jacobi 矩阵满射。$d$ 维不可约闭簇总有到 $K^d$ 的支配坐标投影，其一般纤维次数等于函数域扩张的次数。维数更低的多项式参数化必满足非零多项式关系。射影情形与仿射平行：闭集即射影闭包的不动点，非空子集不可约当且仅当其射影消失理想为素理想，代数闭域上的射影消失理想等于生成理想的根理想。

#definition[仿射扩张热带化][设 $S$ 为交换加法幺半群。其仿射扩张热带化为 $"Hom"_"Mon"(S, bb(R) union lr(\{ infinity \}))$，赋以逐坐标的赋值拓扑。]

负指数与负对数给出非负实数对偶序与扩张实直线之间的同胚，故扩张实直线局部紧。抽象热带曲线是有限连通度量多重图加上有限条无界射线；为每条射线添一个无穷远点得端紧化，它是 Hausdorff、连通的，有限点稠密。热带有理函数是逐段整仿射函数，外加常值 $-infinity$，可连续延拓到端紧化并构成半域，且由有限多个函数生成。Payne 的桥接给出 Berkovich 谱到自由坐标热带化的射影极限的闭嵌入。

#theorem[bend 轨迹的双达值刻画][设 $cal(F)$ 为单项式代数 $O[S]$ 的子集，$x : S -> bb(R) union lr(\{ infinity \})$ 为幺半群同态。则 $x$ 属于 $cal(F)$ 的 bend 轨迹，当且仅当对每个 $f in cal(F)$，其所有项在 $x$ 处取值均为 $infinity$，或 $f$ 的热带极小值至少达到两次。]

#proof[删去一项不改变下确界当且仅当下确界由另一项同样达到，或所有项均为顶元；对生成关系取商即得。]

实扩张 bend 轨迹是闭集，非阿基米德半赋值与 Berkovich 半范数的热带化均落在其中，经典热带超曲面是其特例。

== 函数域的 zeta 函数、Stepanov–Bombieri 界与光滑二次曲线

设 $k$ 为有限域，$q = abs(k)$，$F / k$ 为以 $k$ 为精确常数域的代数函数域，亏格为 $g$。记 $N_n$ 为 $F$ 中次数为 $n$ 的素除子的个数。

#definition[zeta 级数与 $L$-多项式][
  形式 zeta 级数定义为
  $ Z_F(t) = op("exp") lr(( sum_(n >= 1) N_n t^n / n )) , $
  并令 $L_F(t) = (1 - t)(1 - q t) Z_F(t)$，则 $L_F(t)$ 是 $bb(Q)[t]$ 中的多项式。记 $delta(F / k)$ 为 $F / k$ 的除子的最小正次数。
]

#theorem[F. K. Schmidt 定理][
  以有限域为精确常数域的代数函数域 $F / k$ 必有次数为 $1$ 的除子，即 $delta(F / k) = 1$。
]
#proof[
  对每个 $n$，次数为 $n$ 的常扩张 $F dot k'$ 的有理位恰由 $F$ 中次数整除 $n$ 的素除子给出，故
  $ N_1(F dot k' / k') = sum_(op("deg") P divides n) op("deg") P . $
  将这一分裂公式代入截断 Euler 乘积，并用形式 Euler 算子 $theta(f) = T f'(T)$ 比较系数，可得对所有充分大的 $n$ 同时成立的整除性约束，而这样的约束只有 $delta = 1$ 才能满足。
]

#lemma[幂和判据][
  设 $beta_1, dots, beta_r in bb(C)$，且 $C > 0$，$R > 0$。若对所有充分大的 $m$ 都有
  $ abs( sum_(i) beta_i^m ) <= C R^m , $
  则对每个 $i$ 都有 $abs(beta_i) <= R$。
]
#proof[
  取模长最大的一组 $beta_i$，记其模为 $rho$。由抽屉原理可选取 $m$ 使这些项的相位彼此接近，于是它们之和的模以 $rho^m$ 为量级，其余各项的贡献严格更小；若 $rho > R$，当 $m$ 充分大时便与假设矛盾。
]

#theorem[Hasse–Weil 归约][
  设 $s > 0$。若对所有充分大的 $m$，每个次数为 $s m$ 的常扩张 $F' = F dot k'$ 的有理位个数都满足误差为 $q^(s m / 2)$ 阶的双边渐近估计，且误差常数与 $m$ 无关，则 $L_F$ 的每个根的模长都不超过 $sqrt(q)$。
]
#proof[
  常扩张上的有理位个数由 $L_F$ 的根的幂和给出，因此沿算术级数 $s m$ 的上述估计正是幂和判据的假设；于是根的模长被 $sqrt(q)$ 控制，Hasse–Weil 界由此归约为常扩张上的计数估计。
]

#theorem[Stepanov–Bombieri 上界][
  设 $K$ 为代数闭域，$q = q_0^2 = p^(2 e)$，且 $q_0 > g^2 + 3 g + 1$。设 $psi : E tilde.eq E$ 是 $K$ 上的 $q$ 次幂 Frobenius $c arrow.r c^q$ 在函数域 $E / K$ 上的提升。则 $E / K$ 中被 $psi$ 固定的位的个数 $N$ 满足
  $ abs(N - (q + 1)) <= c_g sqrt(q) , $
  其中 $c_g$ 只依赖于亏格 $g$。
]
#proof[
  构造在所有不动位上消失且零点重数足够高的辅助函数，统计其零点与极点的次数并与 Riemann–Roch 定理比较，即得不动位个数的上界；条件 $q_0 > g^2 + 3 g + 1$ 保证所需的函数空间非空。
]

要把这个上界搬到 $F / k$ 上，需要两件事。其一，设 $F' = F dot K$ 为到代数闭扩张的基变换，若 $psi$ 逐点固定 $F$ 且在常数域上为 Frobenius，则 $F$ 的有理位与 $F'$ 中被 $psi$ 固定的位一一对应。其二，在代数闭常数域上的有限 Galois 扩张 $E / L$ 中，固定一个未分歧底位之上的位的自同构必为恒等。此外，几何约化且常数域精确的函数域，其同次数的常扩张具有相同的有理位个数。

#example[光滑射影二次曲线的精确点数][
  设 $bb(F)_q$ 为 $q$ 元有限域，齐次二次多项式 $Q in bb(F)_q[X_0, X_1, X_2]$ 的几何锥除原点外非奇异。则 $Q$ 绝对不可约，且 $bb(P)^2(bb(F)_q)$ 中 $Q$ 的零点恰有 $q + 1$ 个。
]
#proof[
  在任何特征（包括特征 $2$）下都有极形式恒等式
  $ Q(s v_0 + t w) = s^2 Q(v_0) + s t B_(v_0)(w) + t^2 Q(w) , $
  它给出从光滑有理点出发的球极投影，把曲线与过该点的直线束等同，从而与 $bb(P)^1(bb(F)_q)$ 一一对应；而 Chevalley–Warning 定理保证三元齐次二次型在有限域上有非平凡零点。
]

作为对照，奇异的情形给出不同的数目：分裂节二次曲线 $X_0 X_1 = 0$ 有 $2 q + 1$ 个有理点，重直线 $X_0^2 = 0$ 有 $q + 1$ 个，而当 $T^2 + u T + w$ 不可约时，共轭直线型的 $X_0^2 + u X_0 X_1 + w X_1^2 = 0$ 只有两条共轭直线的交点这一个有理点。

最后，超积与切片给出高维 Lang–Weil 估计所需的模型。有限域的超积是完美域；一列次数一致有界的多项式可逐项取系数超积而得到超积域上的多项式，且绝对不可约的超积多项式最终绝对不可约。对完美域 $K$ 上正维数的素消失理想，用消分母的有理代换可得到与之双有理等价的超曲面参数化，并在支撑最终稳定时与超积多项式的构造相容。零点集的 Schwartz–Zippel 型计数、单项式剪切与多元判别式则保证能选取平面切片，使所得曲线的各阶矩满足所需的一致估计。

== 线丛、线性系与射影态射

设 $R$ 为交换环，$X$ 为 $R$-概形，$cal(L)$ 为 $X$ 上的可逆 $cal(O)_X$-模。对全局截面 $s in "Gamma"(X, cal(L))$，记 $X_s$ 为其非消失轨迹。若 $R$-线性映射 $v : M -> "Gamma"(X, cal(L))$ 满足诸开集 $X_(v(m))$ 覆盖 $X$，则称 $v$ 无基点；这等价于每个点都落在某个 $X_(v(m))$ 中。取 $M = R^(n+1)$ 时，这又等价于给出一族生成截面 $s_0, dots, s_n$。无基点性沿任意 $R$-态射的拉回保持，并推出 $cal(L)$ 整体生成；两个在所有 $v(m)$ 上取值相同的 $cal(O)_X$-模同态必相等，故与 $v$ 相容的同构若存在则唯一。

#definition[生成对与生成类][生成对是二元组 $(cal(L), v)$，其中 $v$ 无基点。两个生成对 $(cal(L)_1, v_1)$ 与 $(cal(L)_2, v_2)$ 等价，指存在同构 $phi : cal(L)_1 tilde.eq cal(L)_2$，使 $phi(v_1(m)) = v_2(m)$ 对一切 $m in M$ 成立。等价类称为生成类。]

在 $X_(v(m))$ 上，截面比 $v(m') / v(m)$ 给出对称代数零次齐次局部化到正则函数环的同态，由此得到到 $D_+(iota(m))$ 的局部图册态射。

#theorem[射影谱的泛性质][设 $M$ 为任意 $R$-模，不假设自由或有限生成。则 $R$-态射 $X -> "Proj"("Sym"_R M)$ 与 $X$ 上的生成类一一对应。对应由拉回泛对 $(cal(O)(1), alpha_M)$ 给出，其中 $alpha_M(m) = iota(m) / 1$；反向地，拉回 $cal(O)(1)$ 得到的同构把 $alpha_M(m)$ 送到 $v(m)$。]

#proof[在每个 $X_(v(m))$ 上用截面比构造图册态射，并验证它们在两两交叠处一致，再沿覆盖粘合；反向构造则是把泛对沿给定态射拉回。粘合所得态射拉回 $cal(O)(1)$ 时与 $cal(L)$ 同构，两个方向互逆。]

取 $M = R^(n+1)$ 即得射影空间的版本：坐标截面 $Z_0, dots, Z_n$ 生成 $cal(O)_(bb(P)^n_R)(1)$，而 $R$-态射 $X -> bb(P)^n_R$ 与生成截面组 $(cal(L); s_0, dots, s_n)$ 的等价类一一对应。若齐次多项式映射的拉回基点理想层是有效 Cartier 除子 $J$，除去其典则截面可把整体生成的线丛改写为 $cal(K)$ 与 $cal(O)(J)$ 的张量积，所得截面比与局部坐标相容。

#definition[$R$-很充足][称 $cal(L)$ 对 $R$ 很充足，如果存在 $n >= 0$ 与 $R$-浸入 $i : X arrow.r.hook bb(P)^n_R$，使 $cal(L) tilde.eq i^* cal(O)_(bb(P)^n_R)(1)$。]

#theorem[坐标判别与保持性][$cal(L)$ 对 $R$ 很充足，当且仅当存在生成截面组 $s_0, dots, s_n$，使诱导的态射 $X -> bb(P)^n_R$ 是浸入；若 $X$ 对 $R$ 恰当，则浸入自动为闭浸入。很充足推出整体生成，并对同构、张量积、正整数次幂以及基环变换封闭。Segre 态射 $bb(P)^n_R times bb(P)^m_R -> bb(P)^(n m + n + m)_R$ 是闭浸入。在 $bb(P)^1_K$ 上，$lr([cal(O)(d)])$ 很充足当且仅当 $d >= 1$。]

#proof[若有浸入，则拉回坐标截面给出所需的生成组；反向用射影空间的泛性质得到态射，并验证其为浸入。张量积情形由 Segre 嵌入与图嵌入合成得到。]

#theorem[Serre–Grothendieck 定理][设 $X$ 为 $R$-概形，$a in "Pic"(X)$。若 $X$ 局部有限型且 $a$ 充足，则存在 $N >= 1$，使 $a^n$ 对所有 $n >= N$ 都对 $R$ 很充足。反之，在拟紧且局部有限型的 $R$-概形上，$a$ 充足当且仅当它的某个正幂很充足。]

#proof[拟紧情形下整体生成的可逆层可取有限生成截面族；很充足类与整体生成层的乘积仍很充足，对有限开覆盖逐个提升幂次后取公共倍数。反向则由很充足推出充足。]

于是携带充足类的局部有限型 $R$-概形是拟射影的；若它对 $R$ 恰当，则结构态射是射影的。

线性系是射影空间中 $d$ 次超曲面的向量子空间。$n+1$ 个变量的 $d$ 次齐次多项式空间维数为 $binom(n+d, n)$；若两个子空间的维数之和严格大于环境空间的维数，则它们交于非零向量，射影化后即得射影线性系的相交定理。给定域扩张 $E / K$ 与点 $P in bb(P)^n(E)$，在该点消失的 $d$ 次形式至多给出 $lr([E : K])$ 个线性条件。若 $W$ 的每个成员都被某个非单位的非零多项式整除，则 $op("dim")_K W <= binom(n+d-1, n)$，由 $X_0$ 的倍数组成的线性系恰达到此界；在无限域上，无公共非单位因子的线性系总含有与其余成员互素的非零成员。

#theorem[可约线性系的 Bertini 定理][设 $K$ 为代数闭域，$n >= 2$，$d >= 2$。若 $d$ 次齐次式构成的线性系 $W$ 满足 $op("dim")_K W > binom(n+d-1, n)$，则 $W$ 含有不可约成员。更精确地，若 $W$ 无固定分支而所有成员均可约，则 $op("dim")_K W <= d+1$；当特征 $p$ 整除 $d$ 时，还须容许所有偏导数全为零的子空间，其维数为 $binom(n + d / p, n)$。]

#proof[特征不整除 $d$ 时，偏导数全为零的齐次式只有零，故可取到非零偏导数；对由两个互素成员张成的铅笔应用复合铅笔的 Lüroth 分解，再用素因子回避推出维数界。特征 $p$ 整除 $d$ 时，偏导数全为零的成员恰为 $p$ 次幂，构成额外的分支。二元形式空间表明界 $d+1$ 是精确的。]

这里用到了单变量情形的 Lüroth 定理：无限域 $F$ 上，纯超越次数为一的中间域可由一个元素生成。Noether 特殊化则断言，若 $d >= 2$ 且 $f + c g$ 对无穷多个 $c in F$ 可约，则 $f + T g$ 在 $F(T)$ 的代数闭包上可约。

最后，设 $sigma$、$tau$ 有限非空，Segre 子代数的 Krull 维数与增广理想的高度都等于 $abs(sigma) + abs(tau) - 1$；因此在代数闭域上，少于该数目的正次齐次式在 Segre 锥上必有非平凡的公共零点。

== 切锥、正则中心的爆破与爆破塔的射影性

设 $R$ 为交换环，$I$ 为 $R$ 的理想。记 $R[I t]$ 为 $I$ 的 Rees 代数，$R[I t, t^(-1)]$ 为扩张 Rees 代数，并令 $"gr"_I(R) = plus.big_(n >= 0) I^n / I^(n+1)$ 为伴随分次环。

#definition[仿射法锥与 Zariski 切锥][
  仿射法锥是概形 $C_I(R) = "Spec" "gr"_I(R)$。若 $(R, frak(m))$ 为局部环，其 Zariski 切锥定义为 $"TC"(R) = "Spec" "gr"_frak(m)(R)$。
]

法锥正是 Rees 代数的特殊纤维：商代数 $R[I t] / I R[I t]$ 与 $R[I t, t^(-1)] / (t^(-1))$ 都典范地同构于 $"gr"_I(R)$，因而它们的谱都同构于 $C_I(R)$。以下设 $(R, frak(m))$ 为正则局部环，维数为 $d$，并固定一组正则参数 $x_0, dots, x_(d-1)$。

#theorem[正则参数的商与多项式切锥][
  对 $r <= d$，令 $I = (x_0, dots, x_(r-1))$。则 $R / I$ 仍是正则局部环，且 $op("dim")(R / I) = d - r$；反之，$R / I$ 为正则局部环当且仅当 $I$ 由某组正则参数的一部分生成。此时有典范同构
  $ (R / I)[X_0, dots, X_(r-1)] tilde.eq "gr"_I(R), quad (R / frak(m))[X_0, dots, X_(d-1)] tilde.eq "gr"_frak(m)(R). $
  特别地，$"TC"(R) tilde.eq bb(A)^d_(R / frak(m))$，即切锥同构于剩余域上的 $d$ 维仿射空间。
]

#proof[
  第一个同构把 $X_j$ 送到 $x_j$ 在 $I / I^2$ 中的类；正则参数构成正则序列，故这些类生成相应分次环且无关系。取 $r = d$ 即得关于切锥的第二个同构，维数公式与商环正则性的刻画同样来自正则序列的性质。
]

#lemma[伴随分次环的整性与赋值次数][
  正则局部环的 $"gr"_frak(m)(R)$ 是整环。以 $op("ord")_frak(m)(a)$ 记非零元 $a$ 所属于的最小幂 $frak(m)^n$，则
  $ op("ord")_frak(m)(a b) = op("ord")_frak(m)(a) + op("ord")_frak(m)(b). $
  对理想 $J$ 与 $k != 0$ 也有 $op("ord")_frak(m)(J^k) = k op("ord")_frak(m)(J)$，而 $J^0$ 的次数为 $0$。
]

#proof[
  由上一条定理，$"gr"_frak(m)(R)$ 是剩余域上的多项式环，故为整环；非零初始形式相乘仍非零，次数的可加性由此读出。
]

仍设 $I = (x_0, dots, x_(r-1))$，并记 $B = R[I / x_(i_0)]$ 为以 $x_(i_0)$ 为中心的仿射爆破图。它带有典范的 $R / I$-代数结构，其生成元可约化为 $I$ 中不含 $x_(i_0)$ 的那些生成元；例外除子的商由多项式环给出：
$ (R / I)[U_j : j != i_0] tilde.eq B / (x_(i_0) B). $

#theorem[正则中心的爆破][
  上述每个仿射爆破图 $R[I / x_(i_0)]$ 都是正则环。更一般地，若 $X$ 与闭子概形 $V(cal(I))$ 都是正则概形，则爆破 $op("Bl")_cal(I)(X)$ 仍是正则概形；若 $X$ 正则且 $X without V(cal(I))$ 稠密，则爆破态射是修改，并且沿补集稠密的正则闭子概形作爆破可把理想层主化。
]

#proof[
  在各坐标图上对参数的个数作归纳，并反复使用上面的多项式表示，可知每个坐标图都是正则环；正则性是局部性质，故整体爆破正则。修改与主化则由爆破在稠密开子集上是同构得到。
]

#example[爆破并非同构，正则性不可去][
  在 $bb(A)^2_bb(Q)$ 中沿原点 $(X_0, X_1)$ 作爆破，所得态射不是概形同构。另一方面，平方零扩张 $bb(Q)[epsilon.alt] / (epsilon.alt^2)$ 是非正则的 Artin 局部环，其最大理想满足 $epsilon.alt^2 = 0$，由单个元素生成的理想之乘积的次数可加性在其中失效，说明正则局部环的假设不可省略。
]

#theorem[爆破与爆破塔的射影性][
  设 $R$ 为诺特环。标准射影空间 $"Proj" R[T_0, dots, T_n] -> "Spec" R$ 沿任意态射的基变换在底概形上射影。若 $f : Y -> X$ 是 $"Spec" R$-态射，$Y -> "Spec" R$ 射影而 $X -> "Spec" R$ 分离，则 $f$ 射影。若 $X$ 在 $"Spec" R$ 上射影，$cal(I)$ 为 $X$ 上任意拟凝聚理想层，则 $op("Bl")_cal(I)(X)$ 在 $"Spec" R$ 上射影。进而，若 $Y -> X$ 是 $n$ 步爆破塔且 $X$ 在 $"Spec" R$ 上射影，则 $Y$ 在 $"Spec" R$ 上射影，且 $Y -> X$ 本身是射影态射。
]

#proof[
  射影性对基变换封闭；射影态射与分离态射复合时得到射影消去。单步爆破是相对射影的，爆破塔由单步爆破复合而成，结论逐层传递。
]

== 韦伊除子的分歧拉回与正则概形的类群

设 $X$ 为整概形，记 $X^((1))$ 为其余维一的点所成的集合。韦伊除子是 $X^((1))$ 上的整系数形式有限和 $D = sum_(x in X^((1))) "ord"_x(D) [x]$，其中 $[x]$ 是闭子集 $overline(\{x\})$ 给出的素除子，$"ord"_x$ 是有理函数在 $x$ 处的阶；除子的大小按系数逐点比较。沿态射搬运余维一的点时，必须计入纤维方向的局部重数。

#definition[余维一纤维与分歧指数][
  设 $f : X -> Y$ 为整概形之间的态射，$y in Y^((1))$。$f$ 在 $y$ 上方的余维一纤维是
  $ f_((1))^(-1)(y) = lr(\{ x in X^((1)) | f(x) = y \}) $。
  对 $x in X^((1))$，$f$ 在 $x$ 处的分歧指数定义为模长
  $ e_x(f) = "length"_(cal(O)_(X,x)) ( cal(O)_(X,x) / frak(m)_(f(x)) cal(O)_(X,x) ) $，
  其中 $frak(m)_(f(x))$ 是 $f(x)$ 处的极大理想。
]

#lemma[余维一纤维的有限性][
  诺特整概形 $X$ 的每个真闭子集只含有限多个余维一的点。因此，若 $f : X -> Y$ 是整概形之间的支配态射且 $X$ 诺特，则对每个 $y in Y^((1))$，纤维 $f_((1))^(-1)(y)$ 有限。
]
#proof[
  纤维中的点都落在 $f^(-1)(overline(\{y\}))$ 内；支配性保证这是 $X$ 的真闭子集，由前一断言即得有限性。
]

#definition[分歧拉回与留数加权前推][
  设 $f : X -> Y$ 是整概形之间的支配态射，$X$ 诺特。$f$ 的分歧拉回是 $bb(Z)$-线性映射
  $ f^* : "WDiv"(Y) -> "WDiv"(X), quad f^* [y] = sum_(x in f_((1))^(-1)(y)) e_x(f) [x] $，
  于是 $f^* D$ 在 $x$ 处的系数是 $e_x(f) "ord"_(f(x))(D)$。反过来，若 $f$ 把余维一的点送到余维一的点，则令
  $ f_* [x] = [K(x) : K(f(x))] [f(x)] $，并线性延拓为 $f_* : "WDiv"(X) -> "WDiv"(Y)$，其中 $K(x)$ 是 $x$ 处的剩余域。
]

两者的系数均非负，故都保持除子的序；恒等态射给出恒等映射，推出满足复合函子性 $(g compose f)_* = g_* compose f_*$。沿开浸入，拉回就是限制到开子概形，且所有分歧指数等于一。纤维的重数在纤维的特化极大点处与上述局部分歧指数一致。

#theorem[平坦态射下的拉回][
  设 $f : X -> Y$ 是局部诺特概形之间的平坦态射，$Y$ 整。则每个 $x in X^((1))$ 的像或是 $Y$ 的通点，或是余维一的点。若 $X$ 局部诺特、正规、整，$Y$ 约化且 $f$ 支配，则当 $f(x) in Y^((1))$ 时有 $e_x(f) > 0$。特别地，对诺特整概形之间可复合的平坦态射有 $(g compose f)^* = f^* compose g^*$；若 $X$、$Y$ 正规，则对每个 $g in K(Y)^times$ 有 $f^* "div"(g) = "div"(f^sharp(g))$，从而 $f^*$ 诱导类群同态 $f^* : "Cl"(Y) -> "Cl"(X)$，并与 Cartier 除子的拉回相容。
]
#proof[
  平坦性给出下降性质，故 $f(x)$ 的余维不超过一；正性来自局部离散赋值环的扩张中极大理想的非零幂。函子性以及与主除子的相容性在素除子上逐点验证，再由线性性推出。
]

整概形之间的平坦态射总是支配的，所以上述拉回总在分歧拉回适用的范围内。设 $X$ 为正则概形，由 Auslander–Buchsbaum 定理，每个局部环 $cal(O)_(X,x)$ 都是唯一分解整环，因而每个韦伊除子都是局部主的。

#theorem[正则概形上的除子与类群][
  设 $X$ 为诺特正则整概形。则 Cartier 除子群与韦伊除子群同构，并且
  $ "Cl"(X) tilde.equiv "CaCl"(X) tilde.equiv "Pic"(X) $。
  若 $X$ 是局部诺特正规概形，则余维不超过一的点都是正则点，正则轨迹 $X_"reg"$ 是包含全部余维一点的非空开集，且
  $ "Cl"(X) tilde.equiv "Pic"(X_"reg") $。
]
#proof[
  局部环的唯一分解性使每个余维一的点处的局部环成为离散赋值环，局部主性给出前两个同构，最后一个由 Cartier 除子类群与 Picard 群的通常对应得到；正则轨迹上的情形只需把类群限制到该开集。
]

在仿射情形，$"Spec" R$ 的余维一的点与 $R$ 的高度一素理想一一对应。对诺特整环中的非零元 $r$，它在余维一点 $z$ 处的阶为零当且仅当 $r in.not z$；高度一素理想是主理想当且仅当相应的素除子是主除子。特别地，主理想环的谱是正则概形。

#theorem[Klein–Nagata 判别法][
  诺特整环 $R$ 是唯一分解整环，当且仅当 $R$ 整闭且 $"Cl"("Spec" R)$ 平凡。
]
#proof[
  唯一分解性使每个高度一素理想成为主理想；反之，由整闭性把韦伊除子写成素除子的和，类群平凡使每个素除子成为主除子，从而每个高度一素理想是主理想。
]

#example[仿射二次锥][
  设 $K$ 为特征不为 $2$ 的域，$R = K[X_0, X_1, X_2]/(X_0 X_1 - X_2^2)$，$X = "Spec" R$。对应 $x_0 = U^2$、$x_1 = V^2$、$x_2 = U V$ 的代入给出 $R$ 到 $K[U, V]$ 的嵌入，故 $X$ 是二维诺特正规整概形。理想 $frak(p) = (x_0, x_2)$ 的高度为一，给出一条母线。计算得主除子 $"div"(x_0) = 2 [frak(p)]$，而 $frak(p)$ 不是主理想，因此 $[frak(p)]$ 不是局部主除子，局部主除子子群严格小于整个韦伊除子群，并且
  $ "Cl"(X) tilde.equiv bb(Z) / 2 bb(Z) $，该同构把 $[frak(p)]$ 送到 $1$。
]
#context metadata(counter(page).get().first()) <pages>
