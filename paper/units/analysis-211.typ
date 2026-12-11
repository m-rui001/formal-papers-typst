== 矩阵分解、范数与谱扰动

设 $K$ 为 $bb(R)$ 或 $bb(C)$，本节矩阵均定义在有限指标集上。

#definition[奇异值分解与伪逆][矩阵 $W in M_(m times n)(K)$ 的有序酉奇异值分解是 $W = U Sigma V^H$，其中 $U$、$V$ 为酉矩阵，$Sigma$ 为矩形对角矩阵，对角元为非负递减的奇异值 $sigma_1 >= dots >= sigma_(min(m,n))$。相应的伪逆为 $W^dagger = V Sigma^dagger U^H$，$Sigma^dagger$ 把非零奇异值换成倒数。]

#theorem[分解的存在性与唯一性][每个有限矩阵都有有序酉奇异值分解，奇异值向量唯一，正奇异值的个数等于 $W$ 的秩。列数不超过行数的实矩阵有正交薄奇异值分解，从而有右极分解 $M = W H$：$W$ 列正交，$H = (M^T M)^(1/2)$ 半正定且由 $M$ 唯一确定，列满秩时 $W = M H^(-1)$ 也唯一。四元数方阵也可写成 $A = U D V$，$U$、$V$ 为四元数酉矩阵，$D$ 为非负递减对角阵。]

证明是对 Gram 矩阵 $W^H W$ 作谱分解并归一化各列；极分解由平方根给出，四元数情形经 $2 times 2$ 复块表示化归复情形。

范数估计以 Rayleigh 商夹逼为基础：实对称 $B$ 满足 $lambda_("min")(B) norm(x)^2 <= chevron.l x, B x chevron.r <= lambda_("max")(B) norm(x)^2$；$B$ 半正定时 $lambda_("min")(B) norm(x) <= norm(B x) <= lambda_("max")(B) norm(x)$，且 $lambda_("max")(B) <= op("tr")(B)$。$M^T M$ 半正定，故 $norm(M x)$ 夹在 $sqrt(lambda_("min")(M^T M)) norm(x)$ 与 $sqrt(lambda_("max")(M^T M)) norm(x)$ 之间。岭正则预解式 $(A^T A + 1)^(-1)$ 的谱范数不超过 $1$、迹不超过阶数，更一般的正定正则化形式有相应的范数界与迹界。

#proposition[秩一平方的 Frobenius 距离][设 $iota$ 为含 $n$ 个元素的非空有限指标集，$x, y in bb(R)^iota$，$R = x y^T$。则
$ norm(1 - R^2)_F^2 = n - 2 chevron.l x, y chevron.r^2 + chevron.l x, y chevron.r^2 norm(x)^2 norm(y)^2 >= n - 1, $
等号当且仅当 $x$ 为 $y$ 的标量倍且 $norm(x) norm(y) = 1$；故全局最小值为 $n - 1$。]

#proof[代入 $R^2 = chevron.l x, y chevron.r x y^T$ 并按元素展开平方和；下界来自一个非负代数分解，等号条件即柯西–施瓦茨不等式的等号情形。]

#theorem[加性秩一扰动的交错与单调性][设 $lambda_1 > dots > lambda_n$，$b in bb(R)^n$ 各分量非零，$alpha > 0$。则 $op("diag")(lambda) + alpha b b^T$ 的特征值 $mu_1, dots, mu_n$ 唯一地满足
$ mu_1 > lambda_1 > mu_2 > dots > mu_n > lambda_n, $
且 $mu_j$ 是方程 $alpha sum_k b_k^2 / (x - lambda_k) = 1$ 在第 $j$ 个间隙中的唯一根。固定 $j$ 时 $alpha |-> mu_j$ 严格递增；对应于 $mu_j$ 的归一化特征向量正比于 $b_k / (mu_j - lambda_k)$，不同根的特征向量两两正交。]

#proof[行列式恒等式 $op("det")(op("diag")(lambda) + alpha b b^T - x I) = product_k (lambda_k - x) lr((1 - alpha sum_k b_k^2 / (x - lambda_k)))$ 把问题化为有理函数在各间隙上的严格单调性。]

单点对角扰动有平行的预解式刻画：若 $B + t E_(x x)$ 有特征值 $z$ 的单位特征向量且其 $x$ 分量非零，则 $B - z I$ 可逆时 $t = -1 / ((B - z I)^(-1))_(x x)$，$B - z I$ 奇异时 $t$ 仍由同一条件唯一确定。

#theorem[实矩阵的块三角化][每个实方阵 $M$ 都正交相似于实准上三角矩阵：对角块为 $1 times 1$ 与 $2 times 2$，每个 $2 times 2$ 块的特征多项式在 $bb(R)$ 上不可约。若只要求可逆相似，则可化为实共形块 Schur 形，对角块为实数或 $mat(delim: "(", a, -b; b, a)$（$b > 0$），且对任意 $epsilon > 0$ 可用正对角相似把严格块下三角部分的 Frobenius 范数压到 $epsilon$ 以下。]

这是沿实特征根或不可约二次因子取一维、二维不变子空间并逐块压缩的结果。由此得到实矩阵指数的判据：没有非正实特征根的方阵是某个实矩阵的指数，行列式为正的方阵恰为两个实矩阵指数之积，行列式为负时再左乘一个单坐标反射，可逆矩阵的连通分支由行列式的符号决定。又 $A^k -> 0$ 当且仅当谱半径小于 $1$，此时对任意更大的 $r$ 存在正定 $P$ 使 $norm(A x)_P <= r norm(x)_P$；对有限矩阵族，联合谱半径小于 $r < 1$ 时 Rota–Strang 适配范数使每个生成元成为压缩，相应的仿射迭代函数系统双曲。

#theorem[矩阵符号函数的旋转积分表示][设 $N in M_m(bb(C))$ 的谱与虚轴不交。令
$ S(N) = frac(1, pi) integral_0^pi (cos theta I + i sin theta N)^(-1) (cos theta N + i sin theta I) dif theta. $
则 $S(N)$ 可逆、$S(N)^2 = I$ 且与 $N$ 交换；$N$ 的特征值全在开右半平面时 $S(N) = I$。若 $N V = V E$ 且 $V$ 的列作用单射，则 $S(N) V = V$ 当且仅当 $E$ 的特征值全在开右半平面。]

#proof[谱条件保证被积矩阵对一切角度可逆；预解式的交织恒等式把积分沿 $V$ 化为对 $E$ 的同类积分，右半平面情形逐元求值。]

以递减奇异值定义 $norm(A)_p = (sum_i sigma_i(A)^p)^(1/p)$（$p > 0$）：它控制算子范数并在 $p -> infinity$ 时收敛于算子范数；当 $1/r = 1/p + 1/q$ 时 $norm(A B)_r <= norm(A)_p norm(B)_q$。Hermitian 矩阵指数满足 $norm(exp(t H))_(1/t) = (op("tr")(exp H))^t$，结合交错乘积的 Hölder 界给出 $X |-> op("tr")(exp X)$ 各阶导数的范数界。变分一侧，多维复二次分式变换在 $B$ 正定时以 $chi = B^(-1) a$ 为唯一最大点，最大值为 $"Re" chevron.l a, B^(-1) a chevron.r$，对偶的 MMSE 二次型唯一极小并由 Sherman–Morrison 恒等式给出 MMSE–SINR 关系；Hermitian 矩阵上 $log det$ 的一阶切线不等式取等当且仅当两矩阵相等，$A |-> -log det A$ 在正定矩阵上严格凸，相对对数行列式在正定矩阵上凸。

交错与泛型性方面，分块压缩的特征值与原矩阵交错，紧交错迫使分块为等距分块。Hermitian 矩阵的相邻首主子矩阵满足单步 Cauchy 交错，谱不相交即推出全部首主子矩阵特征值单重；由此得到 Deift 定理：首正则对称矩阵构成开集，在含有正则矩阵的对称子空间中稠密且补集为零测集。压缩感知一侧，$k$-限制等距常数是使 $(1 - delta) norm(x)^2 <= norm(G x)^2 <= (1 + delta) norm(x)^2$ 对一切 $k$-稀疏 $x$ 成立的最小的 $delta$；它可达并随 $k$ 单调，小于 $1$ 时 $k$ 小于 $G$ 的 spark。秩限制版本对秩不超过 $r$ 的矩阵给出等距常数，其小于 $1$ 保证低秩矩阵上的单射性与双线性极化界。
