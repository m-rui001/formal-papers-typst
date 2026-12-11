== 分圆 $q$-同余与艾森斯坦整数

设 $R$ 为交换环，以 $X$ 记不定元。为了在分圆多项式模下讨论 $q$-二项式系数，先固定有理函数层面的同余概念。

#definition[有理 $q$-同余][设 $P in R[X]$，$f, g in R(X)$。称 $f$ 在 $P$ 处是局部的，如果 $f = frac(A_1, A_2)$，其中 $A_1, A_2 in R[X]$，$A_2 != 0$ 且 $A_2$ 与 $P$ 互素。若 $f - g$ 是 $P$-局部的，并且可以写成 $frac(A_1, A_2)$ 使 $P divides A_1$，则称 $f$ 与 $g$ 模 $P$ 同余。]

在 $R = bb(Z)$ 的情形，这一概念与分圆多项式 $Phi_n(X)$ 配合良好。对 $n > 0$，有 $Phi_n(X) divides 1 - X^m$ 当且仅当 $n divides m$；因此模 $Phi_n(X)$ 时指数可按 $n$ 约化，即对任意 $z, m in bb(Z)$ 有 $X^(z + m n) equiv X^z$。又当 $k < n$ 时，$q$-Pochhammer 多项式 $(X; X)_k in bb(Z)[X]$ 与 $Phi_n(X)$ 互素，于是 $q$-二项式系数 $binom(n, k)_X$ 作为 $bb(Z)(X)$ 中的元素在模 $Phi_n(X)$ 下有良好定义。与不可约多项式相关的互素性判别、$bb(Z)[X]$ 上模 $Phi_n(X)^2$ 的两种二阶截断，以及 Tauraso 的反射整除性，都是这一框架的直接应用。计算中反复使用特征自由的 $q$-Chu–Vandermonde 恒等式
$ binom(m + n, k)_q = sum_(j = 0)^k q^((m - j)(k - j)) binom(m, j)_q binom(n, k - j)_q $
与 Schur 的有限五边形多项式恒等式。

#theorem[$q$-Lucas 同余与 Straub 超同余][对任意 $n > 0$ 与 $a, b in bb(N)$，有
$ binom(a n, b n)_X equiv binom(a, b) quad ("mod" Phi_n(X)) $
并且 Straub 的 $q$-Wolstenholme–Ljunggren 超同余把这一同余提升到模 $Phi_n(X)^3$，其右端由 $binom(a, b)$ 加上关于 $X^n - 1$ 的显式修正项给出。]

#proof[把 $binom(a n, b n)_X$ 按 $q$-Chu–Vandermonde 恒等式展开，再用指数模 $Phi_n(X)$ 的约化以及 $(X; X)_k$ 与 $Phi_n(X)$ 的互素性，可得模 $Phi_n(X)$ 的 $q$-Lucas 同余。保留展开到 $X^n - 1$ 的三阶项并利用分圆根和的递推，即得模 $Phi_n(X)^3$ 的修正项。]

#corollary[中心特化与经典同余][对任意 $n > 0$，
$ binom(2 n, n)_X equiv 1 + X^(n^2) - frac(n^2 - 1, 12) (X^n - 1)^2 quad ("mod" Phi_n(X)^3) $
且模 $Phi_n(X)^2$ 有 $binom(2 n, n)_X equiv 2 - n (1 - X^n)$。]

特别地，对任意奇素数 $p$ 有 Andrews 的 $q$-Babbage 同余 $[p]_X^2 divides binom(2 p - 1, p - 1)_X - X^(p(p - 1)/2)$。在 $X = 1$ 处特化，$bb(Z)(X)$ 上的有理同余化为有理数模 $M$ 的同余，由此得到经典的 Ljunggren–Wolstenholme 定理：对素数 $p >= 5$ 与任意 $a, b in bb(N)$，有 $p^3 divides binom(a p, b p) - binom(a, b)$；以及 Babbage 同余 $p^2 divides binom(2 p - 1, p - 1) - 1$。这些界是精确的：在 $(n, a, b) = (2, 3, 1)$ 处，模 $Phi_2(X)^3$ 的同余不再成立于模 $Phi_2(X)^4$；而在 $p = 3$ 处 $3^3$ 不整除 $binom(6, 3) - binom(2, 1)$。

另一半内容是艾森斯坦整数环 $bb(Z)[omega]$ 的算术与几何，其中 $omega = -frac(1, 2) + frac(sqrt(3), 2) i$ 满足 $omega^2 + omega + 1 = 0$。代数范数 $N(z) = z overline(z)$ 把 $bb(Z)[omega]$ 映入 $bb(N)$，且没有任何元素的范数模 $3$ 同余于 $2$。格的几何由面积刻画：两个艾森斯坦整数在 $bb(C)$ 中张成的平行四边形的定向面积等于 $frac(sqrt(3), 2)$ 乘以相应的 $2 times 2$ 行列式，因而顶点全部落在格中的多边形，其定向面积必属于 $frac(sqrt(3), 4) bb(Z)$。借助把 $bb(Z)[omega]$ 与另一种生成元表述等同的显式 $bb(Z)$-代数同构，可以构造逐次取最近整数的欧几里得除法。

#theorem[艾森斯坦整数的算术][环 $bb(Z)[omega]$ 是范数欧几里得整环，因而是唯一分解整环。其单位群为 $lr(\{ 1, -1, omega, -omega, 1 + omega, -(1 + omega) \})$，且 $z$ 是单位当且仅当 $N(z) = 1$。有理素数 $p$ 的分裂行为如下：$3 = (1 - omega)(1 - overline(omega))$ 分歧；$p equiv 1 ("mod" 3)$ 时存在素元 $pi in bb(Z)[omega]$ 使 $N(pi) = p$；$p equiv 2 ("mod" 3)$ 时 $p$ 在 $bb(Z)[omega]$ 中仍不可约，并且对非零的 $z$，$N(z)$ 的 $p$-进赋值恒为偶数。]

#proof[范数欧几里得性来自把商取为最近格点后余项范数的严格下降。单位由范数为 $1$ 的元素给出，而范数为有理素数的元素必为素元；结合范数模 $3$ 的限制与素元分解，即得分歧、惰性与分裂三种情形。]

#definition[艾森斯坦格多边形与可实现三角形][平面多边形称为艾森斯坦格多边形，如果它的每个顶点在上述嵌入下都属于 $bb(Z)[omega]$。非退化三角形称为艾森斯坦可实现的，如果存在一个仿射等距等价把它映入 $bb(C)$，使三个顶点都落在 $bb(Z)[omega]$ 中；这等价于存在一个把三个顶点送入该格的等距映射。]

#theorem[等周格多边形与 Aebi–Cairns 可实现性定理][若一个简单艾森斯坦格多边形的周长等于它所围区域的面积，则每条边长都是 $sqrt(3)$ 的正整数倍。又非退化欧氏三角形可等距嵌入 $bb(Z)[omega] subset bb(C)$ 且三个顶点都在格中，当且仅当它三边长的平方都是整数并且面积属于 $frac(sqrt(3), 4) bb(Z)$。]

#proof[前一结论把周长与面积都用格向量展开，所得等式迫使每条边长的平方为 $3$ 的整数倍。后一结论中必要性来自格中距离平方的整性与面积属于 $frac(sqrt(3), 4) bb(Z)$；充分性则通过构造格中的三个顶点并用等距映射把它们与原三角形对齐。]

#example[可实现性的正反例][顶点对应于 $0, 1, 1 + omega$ 的单位正三角形是艾森斯坦可实现的。相反，边长为 $3, 4, 5$ 的直角三角形虽然三边长的平方都是整数，却不可实现，因为它的面积 $6$ 不属于 $frac(sqrt(3), 4) bb(Z)$。]
