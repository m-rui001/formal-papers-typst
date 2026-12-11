== 随机矩阵：分布、行列式恒等式与范数估计

#definition[复高斯矩阵系综][设 $Sigma$ 为 $K times K$ 半正定复矩阵，$m$ 为 $M times K$ 复矩阵。称随机矩阵 $X$ 服从复矩阵正态分布 $op("CN")(m, I_M times.o Sigma)$，若其共轭行相互独立，且第 $r$ 个共轭行服从均值 $overline(m)_r$、协方差 $Sigma$ 的正常复高斯分布；$m = 0$、$Sigma = 1$ 时称为标准复高斯矩阵。实高斯矩阵系综则由各元素独立同分布于标准正态分布的矩阵给出。]

标准复高斯矩阵在左乘酉矩阵、右乘等距矩阵、转置与按行分块下保持不变；右乘矩阵 $R$ 把协方差 $Sigma$ 变为 $R^* Sigma R$，向量化把它送到协方差为 $I_M times.o Sigma$ 的复高斯向量，正交投影的像相互独立。这些性质及其对实高斯矩阵的对应版本是下面矩计算的出发点。

#lemma[复高斯的四阶矩与二次型][设 $z$ 服从协方差为 $C$ 的中心化正常复高斯分布。则
$ bb(E)[overline(z)_a z_b overline(z)_c z_d] = C_(b a) C_(d c) + C_(d a) C_(b c), quad bb(E)[z_a z_b z_c z_d] = 0, $
奇数个共轭的混合四阶矩同样为零；对任意矩阵 $A$，
$ bb(E)[z^* A z] = op("tr")(C A), quad bb(E)[abs(z^* A z)^2] = op("tr")(C A C A^*) + abs(op("tr")(C A))^2. $]

#proof[先对实高斯线性泛函证明四点 Isserlis–Wick 恒等式，再把复坐标写成实部与虚部的实线性组合；二次型的公式由四阶恒等式对 $A$ 的元素求和得到。]

#theorem[Andréief 恒等式与圆 Morris 积分][设 $mu$ 为 $sigma$-有限测度，函数 $f_1, dots, f_N$ 与 $g_1, dots, g_N$ 使下式两端可积。则
$ 1/(N!) integral product_(i=1)^N dif mu(x_i) det[f_j(x_i)] det[g_j(x_i)] = det lr([ integral f_i g_j dif mu ]). $
取 $mu$ 为圆周上的归一化均匀测度，$f_j(x) = e^{i j x}$，$g_j(x) = e^{-i j x}$，并提出行权 $w(x_i)$，由单位圆上的 Vandermonde 恒等式得到圆 Morris 积分（$gamma = 1$）
$ 1/(N!) integral product_(i=1)^N dif mu(x_i) product_i w(x_i) product_(i<j) abs(e^{i x_i} - e^{i x_j})^2 = det lr([ integral w(t) e^{i (j-k) t} dif mu(t) ]). $]

#proof[把两个行列式按置换展开，交换积分与求和，再用乘积测度的积分公式归并；Vandermonde 恒等式由 $abs(e^{i x_i} - e^{i x_j}) = abs(1 - e^{i(x_j - x_i)})$ 展开得到。]

Keating–Snaith 环面积分是上式在 $ell = 0$ 时的特例。代数方面，$N times N$ 多项式矩阵 $Q^{(N)}(A, B)$ 的行列式有闭式 $det Q^{(N)}(A, B) = product_(j<N) j! product_(t<j) (A + B - 1 + t)$，它对任意交换环与任意 $A, B$ 成立。令 $f_i = g_i = phi_i$ 则得到投影型行列式点过程，其密度为 $1/(N!) (det[phi_i(x_j)])^2$，$r$ 点相关函数由核 $K(s, t) = sum_i phi_i(s) phi_i(t)$ 的 $r$ 阶行列式给出。特别地，$bb(E)[sum_i f(x_i)] = integral f(t) K(t, t) dif mu(t)$；乘法算子 $g$ 在基 $phi_i$ 下的压缩矩阵的特征多项式有只含 $k <= N$ 各项的 Fredholm 展开。

#theorem[对称随机矩阵的算子范数界][设 $X$ 为 $n times n$ 实对称随机矩阵，其无序对元素相互独立、分布对称，且绝对值几乎必然不超过 $K$、方差不超过 $sigma^2$。则对 $n >= 2$，
$ bb(E) norm(X) <= 4 sigma + 32 K sqrt(log n). $
此外对 $0 < epsilon <= 1/2$ 与 $t >= 0$ 有指数尾界，其指数尺度由 $128 (1 + epsilon)^2 \/ log(1 + epsilon)$ 控制。]

#proof[用迹方法：$norm(A)^(2k) <= op("tr")(A^(2k))$，而后者等于闭游走之和。对称矩阵的展开按无序边的重数分组，独立性使期望分解为各边矩的乘积。长度 $2k$、恰经过 $v$ 个顶点的闭偶游走不超过 $n^v 4^(2k) v^(2(k+1-v))$ 个，由此得到偶阶迹矩界，取 $k$ 约为 $log n$ 即得结论。]

零对角、上三角元素独立且有界的对称矩阵可以省去对称化，得到不带额外 $sqrt(log n)$ 因子的多项式尾界；矩形独立中心化有界矩阵有 Achlioptas–McSherry 型中位数界与尾界，并可用于无偏 Poisson 稀疏化的误差估计。矩形 Gram 矩阵迹的高阶枚举则需要二分图闭游走的奇偶性计数。两个常用的比较工具是 Sudakov–Fernique 不等式：若对每对 $i, j$ 有 $sum_a (A_(i a) - A_(j a))^2 <= sum_b (B_(i b) - B_(j b))^2$，则 $bb(E) sup_i sum_a A_(i a) g_a <= bb(E) sup_i sum_b B_(i b) h_b$；以及 Gordon–Chevet 界 $bb(E) norm(S G T) <= norm(S) sqrt(op("tr")(T^* T)) + sqrt(op("tr")(S^* S)) norm(T)$。复高斯乘积系综还满足分部积分与 Poincaré 不等式，Lipschitz 观测量满足次高斯集中。

#theorem[复 Wishart 的 Bartlett 分解与最小特征值尾界][设 $G$ 为 $k times nu$ 标准复高斯矩阵，$k <= nu$。则 $G G^*$ 服从自由度为 $nu$ 的非奇异复 Wishart 分布，其 Cholesky 坐标相互独立：对角元服从根 Gamma 分布，严格下三角元为标准复高斯。若 $nu = k + p$，$p >= 1$，则
$ bb(E)[(G G^*)^(-1)] = 1/(nu - k) I_k, quad bb(P)(lambda_("min")(G G^*) < epsilon) <= lr(( e^2 (k+p)/(p+1)^2 epsilon ))^(p+1), $
并且 $bb(E) norm(G^+)_F^2 = k/p$，$bb(E) norm(G^+)^2 <= e^2 (k+p)/(p(p+1))$。]

#proof[用复 Householder–球极投影图卡对立体角纤维积分，其 Jacobian 为 $abs(op("det")(B - lambda I_m))^2 (1 + sum_j norm(y_j)^2)^(-(m+1))$；再对 Cholesky 坐标用 Stirling 公式与算术—几何平均不等式。]

#proposition[确定性等价的不动点][设 $R_1, dots, R_K$ 与 $S$ 为 $M times M$ 半正定复矩阵，$sigma^2 > 0$，并令
$ T(e) = lr(( 1/M sum_i 1/(1 + e_i) R_i + S + sigma^2 I ))^(-1). $
则映射 $e_i |-> 1/M op("tr")(R_i T(e))$ 有唯一的非负不动点 $e^*$，且 $norm(T(e)) <= sigma^(-2)$；若非负向量 $e$ 满足残差 $norm(e - F(e))_infinity <= epsilon < 1$，且 $e, e^* <= B$，则 $abs(e_i - e_i^*) <= epsilon/(1-epsilon) (1+B)$。]

样本协方差预解式依概率收敛到 $T(e^*)$ 的相应迹，这由复高斯二次型的四阶矩集中与 Borel–Cantelli 引理给出。与之平行，变形 Marchenko–Pastur 测度由主方程 $m(z) = m_B (z - gamma integral u/(1 + u m(z)) dif A(u))$ 在上半平面的唯一解刻画，$gamma = 0$ 时它退化为 $B$；边界 Stieltjes 反演给出 $-i y m_mu(a + i y) -> mu({a})$。在高斯 $beta$ 系综中，密度 $exp(-N beta/4 sum_k x_k^2) product_(i<j) abs(x_i - x_j)^beta$ 在整体平移下满足精确的恒等式，由此得到 Wegner 型估计 $bb(E)[N(I)] <= e^(beta/4) N abs(I) bb(E)[N([a - 1/N, b + 1/N])]$。对扰动广义高斯矩阵，其最大特征值经适当归一化后依分布收敛到软边 $"TW"_2$ 律，且收敛对确定性扰动一致。
