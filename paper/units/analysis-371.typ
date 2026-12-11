== 序列空间与无穷矩阵

设 $K$ 为实数域或复数域。记 $e=(1,1,dots)$ 为恒等于 $1$ 的序列，$e^{(k)}$ 为第 $k$ 个标准坐标向量，$x^{[n]}$ 为保留坐标 $k <= n$、其余置零的截断。

#definition[经典序列空间][对标量序列 $x=(x_k)_(k in bb(N))$，上确界范数定义为 $norm(x) = sup_k norm(x_k)$。收敛于 $0$ 的序列构成 $c_0$，收敛序列构成 $c$，有界序列构成 $ell_infinity$；满足 $sum_k norm(x_k)^p < infinity$ 的序列构成 $ell_p$，部分和收敛的序列构成 $"cs"$，有限支撑序列构成 $phi$。]

序列集 $X$ 的 $beta$-对偶 $X^beta$ 由所有使级数 $sum_k a_k x_k$ 对每个 $x in X$ 都收敛的序列 $a$ 组成。无穷矩阵 $A=(a_(n k))$ 定义变换 $ (A x)_n = lim_(N -> infinity) sum_(k=0)^N a_(n k) x_k $；若 $A$ 的每一行属于 $X^beta$ 且 $A$ 把 $X$ 映入 $Y$，则称 $A$ 属于矩阵类 $(X,Y)$。在 $n<k$ 时为零的矩阵称为下三角矩阵，对角元均非零的下三角矩阵称为三角矩阵。

#theorem[三角矩阵的唯一逆][设 $T$ 是 Hausdorff 拓扑除环上的三角矩阵。则存在唯一的矩阵 $S$ 在矩阵变换的意义下成为 $T$ 的双侧逆，且 $S$ 仍是三角矩阵。三角乘积保持下三角性与三角性，迭代矩阵域满足 $(X_T)_U = X_(T U)$。]

#proof[按行归纳并用前代法解出 $S$ 的第 $n$ 行，唯一性由对角元可逆得到。]

把 Banach 空间 $E$ 线性嵌入序列空间且使每个坐标映射连续，所得结构称为 BK-空间；若 $E$ 含有全部 $e^{(k)}$ 且每个元素都是其截断的范数极限，则称 $E$ 具有 AK 性质。$c_0$、$c$ 与 $ell_p$（$1 <= p <= infinity$）都是 BK-空间，其中 $c_0$ 与 $ell_p$（$1 <= p < infinity$）具有 AK 性质，而 $c$ 与 $ell_infinity$ 没有。由闭图定理，Banach BK-空间之间的矩阵类算子自动连续；三角矩阵域 $E_T$ 仍是 BK-空间并与 $E$ 等距同构，$E$ 的基经 $T^(-1)$ 搬运即得 $E_T$ 的基。

#theorem[经典矩阵类][设 $A$ 为无穷矩阵。$A in (c_0, c)$ 当且仅当其行的 $ell_1$-范数一致有界且每一列收敛；$A in (ell_infinity, c_0)$ 当且仅当每行绝对可和且行 $ell_1$-范数趋于 $0$；$A in (ell_1, ell_p)$（$1 <= p < infinity$）当且仅当每列属于 $ell_p$ 且列 $ell_p$-范数一致有界，此时算子范数等于列范数的上确界；$A in (ell_1, ell_infinity)$ 当且仅当其元素一致有界。此外 $c_0^beta = ell_infinity^beta = ell_1$，$"cs"^beta = "bv"$ 且 $"bv"^beta = "cs"$，而对共轭指数 $p,q$ 有 $(ell_q)^beta = ell_p$。]

#proof[各条均由 $beta$-对偶范数的计算与一致有界原理推出；例如 $(c_0,c)$ 的刻画只需对单位坐标向量与截断取极限。]

序列空间 $ell_p$ 构成一个尺度：当 $0 <= p <= q <= infinity$ 时有范数不超过 $1$ 的自然包含 $ell_p arrow.r.hook ell_q$，其值域在 $q < infinity$ 时稠密。幂度量 $cal(R)_p (u) = sum_i norm(u_i)^p$ 在 $0 <= p <= 1$ 时次可加，并满足插值不等式 $norm(u)_r^r <= cal(R)_p (u)^theta norm(u)_a^(a(1-theta))$，其中 $theta = (a-r)/(a-p)$。对 $0 < p < infinity$，逐坐标 Fatou 引理与 Radon–Riesz 性质成立：逐坐标收敛加上范数收敛即推出范数收敛。硬阈值算子保留 $norm(u_i) >= beta$ 的坐标，满足 Jackson 型估计 $norm(H_beta u - u)_tau^tau <= cal(R)_q (u) beta^(tau-q)$ 及其 Bernstein 型变体。对 $1 <= r < a < infinity$，自然包含 $ell_r arrow.r.hook ell_a$ 严格奇异；对 $1 < p < infinity$，$f$ 与 $g$ 在 $ell_p$ 中 Birkhoff–James 正交当且仅当 $sum_i norm(f_i)^(p-1) star(f_i) g_i = 0$。

#theorem[离散 Hardy 型不等式][设 $p > 1$。若非负序列 $a$ 满足 $sum_n a_n^p < infinity$，则其部分 Cesàro 平均的 $p$ 次幂可和。对满足 $A_0 = 0$ 的有限支撑序列 $A$，有 $ sum_n w_(n+1)(p) norm(A_(n+1))^p <= sum_n norm(A_(n+1) - A_n)^p $，其中 $w_n(p) = lr((1 - lr((frac(n-1, n)))^((p-1)/p)))^(p-1) - lr((lr((frac(n+1, n)))^((p-1)/p) - 1))^(p-1)$，且 $w_n(p) > ((p-1)/p)^p / n^p$。线性权 Copson 不等式在临界指数 $c = 3/2$ 处有逐点最优的改进权。]

#proof[第一式由望远镜求和与 Young、Hölder 不等式得到；加权形式是离散 Picone 不等式的逐项应用，而严格优于 Landau 常数由 $w_n(p)$ 的显式表达式直接比较得出。]

James 空间 $J_p$（$1 < p < infinity$）由趋于零且循环 $p$-变差有限的序列组成，范数取循环 $p$-变差的上确界。它是无穷维的拟自反空间，标准坐标向量构成单调基，右移为等距算子，左移与首坐标泛函给出同构 $J_p tilde.equiv J_p times K$，由此对每个整数 $k$ 都存在指标为 $k$ 的 Fredholm 算子。在树上定义的 James 树空间取两两不交的节点段上段和的 $ell_2$-范数的上确界；其二叉树特例可分而对偶不可分，故非自反，Girardi 定理断言其对偶渐近一致凸。

在 $ell_infinity$ 上，Phillips 引理断言：弱星收敛于零的连续线性泛函列，其在 $c_0$ 上的限制按 $ell_1$-范数趋于零；由此 $ell_infinity$ 是 Grothendieck 空间。收敛实序列空间 $c$ 按逐点序成为 Banach 格，其上确界范数是实心的抽象 $M$-范数，极限泛函保持二元上确界与模。Banach 极限存在，它在收敛序列上与通常极限一致；交错序列 $(1,0,1,0,dots)$ 一致几乎收敛于 $1/2$，每个 Banach 极限都取此值。最后，若 $bb(Z)^2$ 上的概率测度满足 $mu({(i,j)}) <= c lambda^(abs(i-j)) x_i y_j$，其中 $x,y$ 为非负单位向量且 $1 < p < 2$，则 $c >= 1/9$ 且该测度集中于某条对角线附近。
