== 核空间、Köthe 序列空间与局部凸归纳极限

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$。指标集 $J$ 上的 Köthe 矩阵是一族实数 $A = (a_(j k))_(j in J, k in bb(N))$，其元素非负，对每个 $j$ 关于 $k$ 单调不减，并且对每个 $j$ 存在 $k$ 使 $a_(j k) > 0$。指数 $p$ 取自 $lr(\{0\}) union [1, infinity)$。

#definition[Köthe 序列空间][Köthe 序列空间 $lambda_p(A, J)$ 是所有标量族 $x = (x_j)_(j in J)$ 构成的空间，使得 $p = 0$ 时对每个 $k$ 有 $norm(x_j) a_(j k) -> 0$（沿余有限滤子），$p >= 1$ 时对每个 $k$ 级数 $sum_j (norm(x_j) a_(j k))^p$ 收敛。其第 $k$ 个半范数是 $sup_j norm(x_j) a_(j k)$（$p = 0$）或 $lr((sum_j (norm(x_j) a_(j k))^p)^(1/p))$（$p >= 1$）。]

#theorem[Köthe 空间的结构][半范数族 $norm(dot.c)_(A, k)$ 关于 $k$ 单调不减且向上有向，给出 $lambda_p(A, J)$ 的局部凸拓扑。坐标泛函 $x mapsto x_j$ 连续，坐标向量 $e_j$ 满足 $norm(e_j)_(A, k) = a_(j k)$，且每个元素按坐标无条件收敛地展开为 $x = sum_(j in J) x_j e_j$。常值矩阵给出 $lambda_0(A, J) tilde.eq c_0(J)$ 与 $lambda_p(A, J) tilde.eq ell^p(J)$；$J = bb(Z)$ 或 $bb(N)$ 时单位向量族是规范基。]

对双侧权 $w = (w_j)_(j in bb(Z))$，后向移位 $B_w x_j = w_(j+1) x_(j+1)$ 是连续算子，当且仅当对每个 $k$ 存在 $m$，使 $a_(j+1, m) = 0$ 时必有 $a_(j k) = 0$，且比值 $a_(j k) norm(w_(j+1)) / a_(j+1, m)$ 关于 $j$ 一致有界（约定 $0 / 0 = 1$）。前向移位及其可逆性由对称条件刻画，此时 $F_w^(-1) = B_(w')$，$w'_j = w_(j-1)^(-1)$；单侧情形类似。

#theorem[可数局部凸归纳极限][设 $T_n : E_n -> E_(n+1)$ 是局部凸空间之间的连续线性映射。则存在局部凸空间 $L$ 及相容的连续线性映射 $iota_n : E_n -> L$，使线性映射 $g : L -> G$ 连续当且仅当每个 $g compose iota_n$ 连续，并且每个 $x in L$ 来自某个阶段。若每个 $T_n$ 是拓扑嵌入，则 $iota_n$ 也是拓扑嵌入，Hausdorff 性自动成立；若 $T_n$ 是闭嵌入，则 $L$ 的每个 von Neumann 有界集都是某个阶段中有界集的像。]

沿拓扑嵌入的连续半范数可延拓到环境空间，完全空间到 Hausdorff 空间的拓扑线性嵌入必为闭嵌入。在局部凸空间中，集合 von Neumann 有界当且仅当它在每个连续半范数下有界；准完备空间中预紧集的闭绝对凸包紧，而无穷维 Fréchet 空间的弱星对偶准完备却不完备。

称局部凸空间 $E$ 为核空间，若每个连续半范数 $p$ 都被某个连续半范数 $q >= p$ 控制，使由 $q$ 诱导的局部链接映射绝对 $2$-可和。

#theorem[核空间的刻画][对 Hausdorff 的多赋范空间 $E$，以下条件等价：$E$ 为核空间；每个连续半范数被某个连续 Hilbert 半范数控制，而后者的链接映射绝对 $2$-可和；比较映射 $E times.o.big_pi ell^1 -> E times.o.big_epsilon ell^1$ 是同胚。核空间中的恒等算子可在每个紧集上由有限秩算子一致逼近；值域为 Banach 空间的连续线性算子为核算子，当且仅当它可写成 $T x = sum_n a_n f_n(x) y_n$，其中 $(a_n) in ell^1$，而 $(f_n)$ 与 $(y_n)$ 是零序列。相反，$ell^2 times.o.big_pi ell^1 -> ell^2 times.o.big_epsilon ell^1$ 不是同胚。]

核性对任意直积、分离一致完备化以及射影与单射张量积封闭，完备的多赋范核空间是 Montel 空间。

#corollary[核 Fréchet 空间与核定理][核 Fréchet 空间 $E$ 的强对偶 $E'$ 仍为核空间，且 $E$ 与其强双对偶拓扑线性同构。若 $E$ 为核 Fréchet 空间、$F$ 为 Fréchet 空间，则 $E' times.o.big_pi F tilde.eq op("Hom")(E, F)$，而连续线性算子 $E -> F'$ 与 $E times.o.big_pi F$ 上的连续线性泛函一一对应。特别地，$cal(S)(bb(R)^m) -> cal(S)'(bb(R)^n)$ 的连续线性算子与 $cal(S)'(bb(R)^(m+n))$ 的元素一一对应。]

#theorem[向量值全纯函数][设 $E$ 为准完备 Hausdorff 局部凸复空间，$Omega subset bb(C)$ 为开集。取值于 $E$ 的函数在 $Omega$ 上弱全纯（即与每个连续线性泛函复合后全纯）当且仅当它在 $Omega$ 上全纯；此时它连续、任意阶可微，连续线性泛函与各阶导数可交换，且在圆盘上其 Taylor 级数在紧子集上一致收敛。闭区间上连续函数的弱 Riemann 积分存在且唯一，并由连续半范数给出估计。]

一般拓扑向量空间中，方向导数与 Gâteaux 导数的存在性远弱于连续性：平面上抛物线的特征函数在原点沿每个方向的导数为零，却在该点不连续。弱星代数对偶中的可微性可由逐点求值刻画，在有限维定义域上它与标量可微性等价。
