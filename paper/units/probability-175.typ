== 随机几何中的泊松过程与几何图

设 $G$ 为颗粒映射，把芽点 $x in X$ 送到 $Y$ 的子集 $G(x)$。检验集 $K$ 的命中轨迹为 $H_G(K) = lr(\{ x in X | G(x) inter K != emptyset \})$。由测度 $mu$ 的拓扑支集生成的芽粒并集是 $union.big_(x in op("supp")(mu)) G(x)$，$K$ 击中它当且仅当支集与 $H_G(K)$ 相交；在遗传 Lindelöf 空间中，开命中轨迹与支集相交又等价于它具有正测度。

#definition[Choquet 容量][随机集 $Xi$ 的 Choquet 容量泛函在 $K$ 处取 $P(\{ omega | Xi(omega) inter K != emptyset \})$，即 $K$ 被击中的概率。]

#theorem[Matheron–Poisson 容量公式][设 $N$ 为强度 $Lambda$ 的泊松随机测度，$Xi(omega) = union.big_(x in op("supp")(N(omega))) G(x)$。若 $H_G(K)$ 是可测开集，则 $T_Xi(K) = 1 - exp(-Lambda(H_G(K)))$。该公式在可测开集构成的遗传 Lindelöf 空间上无条件成立；在标准 Borel 空间上只需实现几乎必然外正则、$sigma$-有限且取整数值；强度在紧集上有限的局部紧 Polish 空间亦然。]

#proof[泊松随机测度在给定可测集上无点的概率是 $exp(-Lambda(H_G(K)))$，而 $K$ 未被击中恰好意味着 $H_G(K)$ 中没有芽点。平稳模型中，闭球的命中轨迹体积等于 Minkowski 平行集的体积，代入即得体积分数。]

特别地，颗粒为紧集 $K_0$、速率为 $lambda$ 的平稳布尔模型中，任一点的覆盖率是 $1 - exp(-lambda op("vol")(K_0))$，窗口 $W$ 中被覆盖体积的期望是该体积分数乘以 $op("vol")(W)$。

点配置 $omega$ 的乘积泛函 $Phi_u(omega) = product_(x in op("supp")(omega)) u(x)$ 在空配置上取 $1$，插入新点时分离出因子 $u(x)$；当 $u <= 1$ 时它关于 $u$ 单调，并可写成指数与积分的复合。

#theorem[生成泛函与散粒噪声的 Laplace 变换][设 $N$ 为强度 $Lambda$ 的泊松随机测度。若 $0 <= u <= 1$，则 $Phi_u(N)$ 的期望为 $exp(integral (u - 1) dif Lambda)$；对散粒噪声场 $S_h(y) = integral h(x, y) dif N(x)$ 与 $s >= 0$，$exp(-s S_h(y))$ 的期望是 $exp(-integral (1 - exp(-s h(x, y))) dif Lambda(x))$，均值为 $integral h(x, y) dif Lambda(x)$；若两个切片属于 $L^1 inter L^2$，则协方差为 $integral h(x, y_1) h(x, y_2) dif Lambda(x)$。]

#proof[各式都是泊松指数泛函的特例，取 $f = op("log") u$ 或 $f(x) = -s h(x, y)$ 即得；均值与协方差由 Campbell 公式给出。倒数型生成泛函在 $integral (u^(-1) - 1) dif Lambda$ 发散时取无穷。]

核标记把强度 $Lambda$ 与马尔可夫核 $kappa$ 合成为乘积强度：标记泊松随机测度投影到 $X$ 仍是强度 $Lambda$ 的泊松随机测度；在右平移不变的 $s$-有限强度与概率测度 $nu$ 下，沿 $p arrow.r p_1 + p_2$ 的位移不改变分布；限制在两两不交可测族上的部分投影后相互独立，由此得到独立染色与稀疏化。多时隙标记的簇散粒噪声满足 Campbell 一阶矩与 Laplace 泛函的分解。Palm 演算给出约化 Slivnyak–Mecke 恒等式 $integral integral g(x, N - delta_x) dif N dif P = integral integral g(x, N) dif P dif Lambda$，Slivnyak 刻画则断言随机测度为泊松当且仅当它几乎必然取整数值且 Palm 核为原分布加 Dirac 质量。

伪度量空间中，站点集 $S$ 内 $x$ 的闭 Voronoi 胞腔是 $V_S(x) = lr(\{ y | forall z in S, d(y, x) <= d(y, z) \})$；$y in V_S(x)$ 当且仅当开球 $B(y, d(y, x))$ 不含 $S$ 的点。$S$ 非空有限，或 $X$ 正常且 $S$ 非空闭时，这些胞腔覆盖 $X$；相异两点构成 Delaunay 对，当且仅当存在到二者等距的 $c$ 使 $B(c, d(c, x))$ 不含 $S$ 的点。在实内积空间中，胞腔是 $x$ 对各站点平分半空间之交，因而是凸集。平面泊松直线过程用法向式 $ell(phi, p) = lr(\{ (x, y) | x sin phi + y cos phi = p \})$ 参数化，强度为 $F(phi) dif phi dif p$；倾角 $alpha$、长 $h$ 的线段被方向 $phi in (alpha, pi)$ 的直线击中的强度宽度是 $h sin(phi - alpha) / sin alpha$。

#theorem[圆盘内的点距分布][设 $x$ 在半径 $R$ 的圆盘上均匀分布。则 $norm(x - c)^2 / R^2$ 服从 $[0, 1]$ 上的均匀分布，即 $norm(x - c)$ 在 $(0, R)$ 上的密度为 $2 r / R^2$；$K$ 个独立点到圆心距离的第 $k$ 个顺序统计量的密度为 $frac(K!, k! (K - 1 - k)!) (2 r / R^2) (r^2 / R^2)^k (1 - r^2 / R^2)^(K - 1 - k)$；两个独立均匀点的距离 $r in (0, 2 R)$ 的密度为 $frac(4 r, pi R^2) (arccos(r / (2 R)) - (r / (2 R)) sqrt(1 - r^2 / (4 R^2)))$。]

密度由极坐标面积元与弦长几何给出，到圆盘外定点的距离密度则由余弦定理给出。

几何图由嵌入 $Psi$ 与阈值 $r > 0$ 决定：相异顶点相邻当且仅当 $d(Psi(u), Psi(v)) <= r$；长为 $k$ 的途径两端距离不超过 $k r$，故图距离有度量下界。星图 $K_(1,6)$ 不是单位圆盘图。若采样测度绝对连续于 Haar 测度，则独立样本的两两距离几乎必然互异。

#theorem[随机几何图的度分布][设 $V$ 有限，$n = |V|$，顶点位置按概率测度 $nu$ 独立同分布。给定一个顶点的位置 $x$，其余顶点中与它相邻的个数服从参数为 $n - 1$ 与 $a(x, ell) = nu(overline(B)(x, ell))$ 的二项分布；度的期望为 $(n - 1) p(ell)$，期望边数为 $binom(n, 2) p(ell)$，其中 $p(ell) = integral a(x, ell) dif nu(x)$。若 $nu$ 是 $[-1/2, 1/2]^2$ 上的均匀测度，则 $1/6 p(ell) <= a(x, ell) <= 6 p(ell)$，且当 $0 <= ell <= 1/2$ 时 $(1 - 2 ell)^2 pi ell^2 <= p(ell) <= (1 - ell / 6) pi ell^2$。]

条件于一个顶点的位置后，其余顶点独立地落入闭球，命中计数即二项分布；$p(ell)$ 的界由圆盘面积的内外估计积分得到，最小度的集中由 Chernoff 界与联合界给出。

随机连接模型把阈值换为连接函数 $g$：给定顶点位置，相异顶点以概率 $g(d(x_u, x_v))$ 独立相邻，无条件律是位置分布与该条件核的复合，边际边概率为平均边概率 $integral g(d(x, y)) dif (nu times nu)(x, y)$。若两样本距离的分布有密度 $f$ 且支在 $[0, D]$，则它化为 $integral_0^D f(r) g(r) dif r$；$[0, 1]$ 上两均匀点的距离密度是 $2 (1 - r)$，阈值为 $1/2$ 时得 $3/4$。非齐次独立边模型在常数边概率下退化为二项随机图，在距离阈值的指示函数下退化为几何图上的 Dirac 质量。最后，$k$-簇子图是所在连通分支基数至少为 $k$ 的顶点诱导的子图，它连通当且仅当原图恰有一个这样的分支；环面上强度为 $n$ 的泊松随机几何图的 $k$-簇子图的连通性被表述为一个阈值猜想，阈值由 $n op("vol")(B_d) r_n^d$ 与满足 $w_n -> infinity$、$w_n / op("log") op("log") n -> 0$ 的序列的比较给出。
