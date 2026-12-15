== 凸几何中的星体、支撑函数与组合定理

设 $E$ 为实赋范空间。径向函数描述集合沿射线的延展，是研究星形体的基本工具。

#definition[星体][
设 $E$ 为实赋范空间。非空紧集 $L subset.eq E$ 称为星体，若它关于原点星形、$0 in op("int") L$，且径向函数
$ rho_L(u)=sup lr(\{ c >= 0 | c u in L \}) $
在单位球面 $S_E$ 上连续。
]

星体的单位球面径向函数唯一决定它；由 $u$ 到 $rho_L(u)u$ 的径向映射给出边界参数化，并把闭单位球径向同胚到 $L$。星体对交与线性等距像封闭，闭球是基本例子。

对非空紧凸体 $K$，定义支撑函数 $h_K(f)=sup_(x in K) f(x)$、支撑面 $F(K,f)=lr(\{ x in K | f(x)=h_K(f) \})$ 与方向宽度 $w_K(f)=h_K(f)+h_K(-f)$。支撑函数在 Minkowski 和下可加，支撑面是暴露面；在 Hausdorff 局部凸空间中，$K subset.eq L$ 当且仅当对所有 $f$ 有 $h_K(f)<=h_L(f)$。

#theorem[Rådström 等距嵌入][
设 $V$ 为实赋范空间，闭有界凸集族配 Hausdorff 距离。将 $A$ 送到 $h_A$ 在对偶闭单位球 $B_(V^*)$ 上的限制，得到到有界连续函数空间的等距嵌入，且
$ op("dist")(A,B)=sup_(norm(f)<=1) abs(h_A(f)-h_B(f)). $
若 $V$ 非平凡，也可限制到对偶单位球面。
]

#proof[
关键是用分离定理把 Hausdorff 距离转化为支撑函数差。若 $op("dist")(A,B)>lambda$，可取 $a in A$ 远离 $B$，并找到单位泛函 $f$ 使 $f(a)-h_B(f)>lambda$，于是支撑函数差超过 $lambda$；反向不等式由定义直接得到。包含关系的刻画由同一分离论证给出，从而 Minkowski 消去成立。
]

投影面积是支撑函数与体积之间的桥梁。对有限维实内积空间 $E$ 中内点非空的凸体 $K$，令
$ op("proj")_K(u)=norm(u) op("vol")_(d-1)(P_(u^perp)K), $
其中 $P_(u^perp)$ 是到 $u^perp$ 的正交投影。

#theorem[投影面积与 Cauchy 公式][
设 $K$ 为 $d$ 维实内积空间中内点非空的凸体。则 $op("proj")_K$ 连续、次可加，水平集 $lr(\{ u in E | op("proj")_K(u)<=1 \})$ 是凸体；并且
$ lim_(t -> 0^+) frac(op("vol")(K inter (t u + K)) - op("vol") K, t) = - op("proj")_K(u). $
该水平集称为 $K$ 的极投影体。
]

#proof[
由 Fubini 公式，沿 $u$ 平移时自重叠体积减少的速率等于边界在 $u^perp$ 上投影的面积；作一阶展开并除以 $t$，取右极限即得公式。正齐次性由定义得到，次可加性与水平集凸性由正交投影下的体积估计推出。
]

组合凸性给出另一类主定理。彩色 Carathéodory 定理与 colorful Helly 定理是归纳工具；中心点定理保证任一有限点族存在一点，使每个过该点的闭半空间至少包含总数的 $1/(d+1)$。

#theorem[Tverberg 划分定理][
设 $E$ 为 $d$ 维实向量空间，$r>=1$。任意不少于 $(r-1)(d+1)+1$ 个点可按 $r$ 个非空部分划分，使各部分的凸包有公共交点。
]

#proof[
先取极小反例并删去线性相关点。用彩色 Carathéodory 定理从公共交点提取极小彩虹单形，沿其面移动可分离出一个保持交非空的 $r-1$ 划分；再对维数与点数归纳，把分离出的部分与余下部分合并即得结论。
]

带状多面体由向量组 $z_1,dots.h,z_m$ 生成：
$ cal(Z)=lr(\{ sum_(j=1)^m c_j z_j | 0<=c_j<=1 \}). $

#theorem[带状多面体体积公式][
在 $bb(R)^n$ 中，
$ op("vol")_n(cal(Z))=sum_e abs(det(z_(e(1)),...,z_(e(n)))), $
其中 $e$ 取遍从 $\{1,dots.h,n\}$ 到 $\{1,dots.h,m\}$ 的保序单射。特别地，$m<n$ 时体积为零，$m=n$ 时化为平行多面体体积。
]

该公式由逐次加入线段时体积增量为各 $n$ 阶子式绝对值之和归纳得到。多面体的极面格反同构还给出正则多面体的极性对偶。

最后，Steiner 点给出凸体族的自然选择。对凸体 $K$，令 $sigma_K(y)=sup_(x in K) chevron.l y, x chevron.r$，并定义
$ op("St")(K)=frac(1,op("vol")(B(0,1))) integral_(B(0,1)) ∇ sigma_K(y) dif y. $

#theorem[Steiner 点的 Lipschitz 选择][
设 $E$ 为 $d$ 维实内积空间。对凸体 $K$，有 $op("St")(K) in K$，且 $K$ 到 $op("St")(K)$ 在 Hausdorff 距离下是 $d$-Lipschitz。因此若 $F$ 是从某空间到凸体族的 $L$-Lipschitz 映射，则 $x$ 到 $op("St")(F(x))$ 是 $d L$-Lipschitz 选择，并落在 $F(x)$ 中。
]

Steiner 点还满足 Minkowski 可加性、平移等变性、非负缩放等变性，并在中心对称时消失。记 $A^*$ 为含原点凸体 $A$ 的极体，$b(A^*)$ 为其重心，则对 $F_A(v)=abs((v+A)^*)$，Santaló 第一变分公式为
$ D F_A(0)(w)=-(d+1)abs(A^*) chevron.l b(A^*), w chevron.r, $
它直接来自射影极变换的雅可比 $(1+chevron.l v,z chevron.r)^(-(d+1))$。此外，体积与直径的定量 Helly 定理、弱 $epsilon$-网、单纯形覆盖数估计、Tsintsifas 扇区比不等式，以及有理多面体的 Kuhn 三角剖分与三角棱柱的四面体剖分，把上述凸性工具推进到具有显式界或有限剖分的定量形式。
