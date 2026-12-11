== 赋范空间的几何、对偶与算子结构

设 $E$ 为实赋范空间。范数在非零向量 $x$ 处称为 Gâteaux 可微，若对每个方向 $h$，差商 $(norm(x + t h) - norm(x)) / t$ 当 $t -> 0$ 时有极限；称为 Fréchet 可微，若该极限由一个连续线性泛函给出。光滑性可用支撑泛函刻画：范数在 $x$ 处 Gâteaux 可微，当且仅当在 $x$ 处取值为 $norm(x)$ 的单位范数连续线性泛函唯一；Fréchet 可微则等价于对称差商 $(norm(x + h) + norm(x - h) - 2 norm(x)) / norm(h)$ 随 $h -> 0$ 趋于零。

#definition[$p$-对偶映射与局部一致凸性][
对 $p > 1$ 与 $x in E$，$p$-对偶集合定义为
$ J_p(x) = lr(\{ f in E^* | f(x) = norm(x) norm(f) and norm(f) = norm(x)^(p-1) \}) $。
范数光滑当且仅当每个 $J_p(x)$ 为单点，此时其唯一元素记作 $j_p(x)$。空间称为局部一致凸，若对单位向量 $x$ 与任意 $epsilon > 0$，存在 $delta > 0$，使闭单位球中满足 $norm(x - y) >= epsilon$ 的 $y$ 都有 $norm(x + y) <= 2 - delta$。
]

在光滑空间中，$j_p$ 由范数拓扑到弱星拓扑连续，$norm(x)^p / p$ 的方向导数为 $j_p(x)(h)$，严格凸性等价于 $p$-对偶映射严格单调。相应的 $p$-Bregman 距离
$ D_p(x, y) = norm(x)^p / p - norm(y)^p / p - j_p(y)(x - y) $
非负、连续，关于左变量凸且可微，并满足三点恒等式；在局部一致凸的光滑空间中，$D_p(u_n, x) -> 0$ 与 $u_n -> x$ 等价。其水平集有界且星形，内积空间中化为 $norm(x - y)^2 / 2$，$p$-凸性则由下界 $C norm(x - y)^p / p <= D_p(x, y)$ 刻画。

凸性之间存在层级：一致凸蕴含完全 $k$-旋转（$k >= 2$），后者又蕴含严格凸；完全 $k$-旋转对 $k$ 单调，并对子空间与线性等距封闭。

#theorem[Fan–Glicksberg 定理][
设 $E$ 为实 Banach 空间，$k >= 1$。若 $E$ 完全 $k$-旋转，即闭单位球中任何满足 $norm(sum_(i=1)^k x_(n i)) -> k$ 的序列 $x_n$ 都依范数收敛，则 $E$ 自反。
]
#proof[完全 $k$-旋转使单位球中的任意序列可抽出范数收敛的子列，从而单位球弱序列紧；再由 Eberlein–Šmulian 定理得到自反性。]

范数弱序列下半连续；实直线局部一致凸且具有 Kadec–Klee 性质（弱收敛加范数收敛蕴涵范数收敛），$l^1$ 因 Schur 性质也具有该性质，却不是局部一致凸的。

Birkhoff–James 正交 $x perp_B y$ 意为对一切实数 $t$ 有 $norm(x) <= norm(x + t y)$。光滑空间中它由 Lumer 半内积刻画。

#theorem[Blanco–Turnšek–Wójcik 定理][
设 $X, Y$ 为 $bb(R)$ 或 $bb(C)$ 上的赋范空间，$V : X -> Y$ 为非零的线性或共轭线性映射。若 $V$ 保持 Birkhoff–James 正交，则 $V$ 单射，且是某个线性等距的标量倍。
]

有限维实 $l^p$ 空间（$1 < p < infinity$）的范数光滑，正交性可由坐标显式判别。若单位球面上任意 $u, v$ 满足 $(u + v) perp_B (u - v)$，则范数满足平行四边形恒等式，从而 $E$ 是内积空间，其逆亦然；此时 Birkhoff–Thales 圆恰是以中点为心的球面。

Maligranda 的 $p$-角距离 $alpha_p[x, y] = norm(norm(x)^(p-1) x - norm(y)^(p-1) y)$ 统一了 Clarkson 角距离（$p = 0$）与范数度量（$p = 1$），幂径向映射满足 $norm(phi_p(x)) = norm(x)^p$、正齐次性与乘法复合律。$p > 1$ 时有 $alpha_p[x, y] <= p max(norm(x), norm(y))^(p-1) norm(x - y)$；$0 < p < 1$ 时 Byström 的最佳估计为 $alpha_p[x, y] <= 2^(1-p) norm(x - y)^p$，等号在 $y = -x$ 时成立。

下面转向算子。

#theorem[Hilding–Casazza–Christensen 扰动定理][
设 $E$ 为 $bb(R)$ 或 $bb(C)$ 上的 Banach 空间，$T : E -> E$ 线性且不必预先连续。若存在 $alpha < 1$ 与 $0 <= beta < 1$，使对一切 $x$ 有
$ norm(T x - x) <= alpha norm(x) + beta norm(T x) $，
则 $T$ 是连续线性同构，并且
$ (1 - alpha) / (1 + beta) norm(x) <= norm(T x) $，$ norm(T^(-1)) <= (1 + beta) / (1 - alpha) $。
]
#proof[假设直接给出逐点上下界，故 $T$ 连续且有界下方；单射与闭值域合起来给出满射性，逆算子的范数估计随即由同一不等式对换 $x$ 与 $T x$ 得到。]

有界下方与单射且值域闭等价。常数在二维欧氏空间上同时最佳，在 $(alpha, beta) = (1, 0)$ 处结论失效。压缩投影 $P$ 的值域等于其不动点集；实赋范空间中，$P$ 与 $op("id") - P$ 皆压缩且 $norm(2 P - op("id")) <= 1$，当且仅当 $P$ 是某个保范线性对合 $U$ 的半和。实内积空间中的压缩投影自动正交。

#theorem[Banach–Saks 定理][
实 Hilbert 空间具有一致 Banach–Saks 性质；一致凸空间以及对偶一致凸的 Banach 空间具有 Banach–Saks 性质；对 $1 < p < infinity$，空间 $L^p(mu)$ 亦然。
]
#proof[前两者分别由 Hilbert 空间中 Gram 矩阵的估计与一致凸性给出的平均值增量论证得到；对偶一致凸的情形经由对偶映射在闭球上的一致连续性化为同一论证。]

#theorem[Mazur 基本序列定理][
每个无限维实 Banach 空间含有闭子空间，其上存在归一化 Schauder 基，且坐标泛函的范数一致有界；特别地，每个无限维实 Banach 空间含有归一化基本序列。
]
#proof[用 Riesz 引理逐次选取与已张成的有限维子空间几乎正交的单位向量，并保持坐标泛函范数的几何控制，再取一个保证部分和投影一致有界的子列。]

部分和投影一致有界时，沿自由滤子的基自动成为 Schauder 基，坐标泛函在解析滤子下自动连续。含无条件基且具有 Schur 性质的空间是 $l^1$-饱和的。

#lemma[Bourgain 引理][
非平凡实赋范空间的闭单位球中，任何非空相对弱开集都含有单位球的有限个切片的一个凸组合。
]

最后是对偶与等距。Banach–Alaoglu 定理给出 $E$ 到 $C(B_(E^*), bb(R))$ 的线性等距嵌入；紧算子空间等距嵌入到 $B_(X^(**)) times B_(Y^*)$ 上的连续函数空间，Ruess–Stegall 定理刻画其对偶单位球的端点。有限维 $l^2$ 乘积的对偶是各因子对偶的 $l^2$ 乘积；当 $F$ 有限维时，$E^*$ 与 $F^*$ 的完备射影张量积线性等距同构于完备内射张量积 $E ⊗ F$ 的对偶。实 Banach 空间的基数等于其拓扑密度的 $aleph_0$ 次幂；满射的 $d$-等距在一致距离 $2 d$ 之内贴近某个满射线性等距。
