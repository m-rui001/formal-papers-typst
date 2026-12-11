== 交换置换组、组合分解与生成函数

#definition[交换置换组与联合轨道][设 $alpha$ 为有限集，$ell$ 为自然数。$alpha$ 上置换的 $ell$-元组 $(sigma_1, dots, sigma_ell)$ 称为#emph[交换的]，如果任意两个分量可交换。由这些置换生成的子群在 $alpha$ 上的轨道称为该元组的#emph[联合轨道]。记 $C_ell (n, k)$ 为 $n$ 元集合上恰有 $k$ 个联合轨道的交换 $ell$-元组的个数。]

按联合轨道给出的集合分拆把 $n$ 元集合分开，便有
$ C_ell (n, k) = sum_P product_(B in P) C_ell (abs(B), 1) $，
其中求和遍历 $n$ 元集合的 $k$ 块分拆。传递情形有因子分解公式
$ C_ell (m, 1) = (m - 1)! sum_(delta_1 dots delta_ell = m) product_(j=1)^ell delta_j^(ell - j) $，
特别地 $C_1 (m, 1) = (m - 1)!$。例如三元集合上的交换置换对共 $18$ 个，其中 $8$ 个传递。

#theorem[生成函数][设 $ell >= 1$ 且 $abs(z) < 1$。存在只依赖于 $ell$ 的内级数 $L_ell (z)$，使
$ sum_(n >= 0) sum_(k=0)^n C_ell (n, k) z^k x^n / n! = exp(x L_ell (z)) $。
取 $x = 1$ 即得全部交换 $ell$-元组的指数生成函数 $exp(L_ell (z))$。]

#proof[对每个 $n$ 用集合分拆分解把联合轨道计数化为传递情形的乘积，再对 $k$ 求和；传递情形的因子分解公式给出内级数的系数，指数结构来自指数函数的幂级数展开。]

整数 $n$ 的合成按精细化排序构成有限布尔代数：最小元是全由 $1$ 组成的合成，最大元是单块合成，内部边界点集给出与 $n-1$ 元集合的幂集格的对偶保序同构，块倒序是保序自同构，而精细化使块数严格增加。长为 $k$ 的 $n$ 的合成共有 $binom(n-1, k-1)$ 个。不含部分 $1$ 的合成数 $C(n)$ 满足 $C(n+2) = C(n+1) + C(n)$，且 $C(n+1)$ 等于第 $n$ 个 Fibonacci 数；递推由按首块是否等于 $2$ 分类的双射给出。把 $s$ 分成 $n$ 个非负部分的弱合成共有 $binom(s+n-1, s)$ 个，并与高为 $n-1$ 的矩形 Young 图一一对应；在此对应下，一维 Earth Mover 距离等于两个 Young 图的对称差的格数。满足 $sum_i i x_i equiv 0 mod n$ 的 $n$ 的 $n$ 部分弱合成数 $F(n)$ 满足
$ n F(n) = sum_(d divides n) binom(2d-1, d) phi(n / d) $。
Solomon 下降代数以合成指标的元素为基，其乘积由 Mackey 型公式给出。

#theorem[Eulerian 数与上升数][Eulerian 数 $A(n, k)$ 由 $A(0, 0) = 1$、$A(n+1, 0) = 1$ 与
$ A(n+1, k+1) = (k+2) A(n, k+1) + (n-k) A(n, k) $
递归定义。则对 $n > 0$，$A(n, k)$ 等于 $n$ 元排列中恰有 $k$ 个上升的排列数，并且 $sum_(k < n) A(n, k) = n!$。]

#proof[递推按插入最大元的位置分类：插入 $n+1$ 时若不产生新上升有 $k+2$ 个位置，若恰好产生一个上升则贡献第二项。行和恒等式即把全部排列按上升数分类计数。]

Delannoy 数 $D(a, b) = sum_(k <= min(a, b)) 2^k binom(a, k) binom(b, k)$ 计数从原点到 $(b, a)$ 的东、北、东北三种步的格路，满足 $D(a+1, b+1) = D(a+1, b) + D(a, b+1) + D(a, b)$；Delannoy 多项式 $d_n (X) = sum_i D(n-i, i) X^i$ 首一，并满足 $d_(n+2) = (X+1) d_(n+1) + X d_n$。半长为 $n$ 的 Dyck 字中恰有 $k$ 个峰的个数是 Narayana 数，峰集在拼接、嵌套与反射下有显式规则；对称 Dyck 字与同长度的 Dyck 前缀一一对应。

指数 Bell 多项式满足 $exp(E_x (X)) = sum_(n >= 0) B_n (x) X^n / n!$，其中 $E_x (X) = sum_(n >= 1) x_n X^n / n!$，而 $B_n (x) = sum_k B_(n, k) (x)$，$B_(n, k)$ 只依赖于 $x_1, dots, x_(n-k+1)$。取 $x_n = x$ 得 Touchard 多项式 $T_n (x)$，其系数是第二类 Stirling 数，并满足 $T_(n+1) = X (T_n + T_n')$。Fubini 多项式 $F_n (y) = sum_k k! S(n, k) y^k$ 的指数生成函数是 $(1 - y (e^X - 1))^(-1)$。以退化下降阶乘 $(x)_(n, lambda) = product_(k < n) (x - k lambda)$ 代替 $x^n$，得到退化 Stirling 数、退化 Bell 多项式与退化 Fubini 多项式，其生成函数由退化指数 $e_lambda^x (X) = sum_k (x)_(k, lambda) X^k / k!$ 给出；形式对数满足 $lambda L_lambda (X) = log(1 + lambda X)$ 与 $e_lambda^x = exp(x L_lambda)$，当 $lambda -> 0$ 时回到经典情形。对称群 $frak(S)_k$ 的 Pólya 圈指标多项式 $Z_k (x)$ 满足
$ sum_(k >= 0) Z_k (x) X^k = exp(sum_(k >= 1) x_k X^k / k) $，
且 $Z_k (x) = (1/k!) B_k (((j-1)! x_j)_(j >= 1))$。

#theorem[Dobiński 公式][对任意 $n$ 与 $z in bb(C)$，
$ T_n (z) = e^(-z) sum_(k >= 0) (z^k / k!) k^n $；
特别地 Bell 数满足 $op("Bell")_n = e^(-1) sum_(k >= 0) k^n / k!$。]

符号反转对合给出有限带权符号和的消去。Garsia–Milne 原理进一步把两个对合拼成一个：设 $E$ 有限，$psi$ 是 $E$ 上的对合，$theta$ 在 $D^c$ 上对合且保持 $D^c$，二者分别在 $D$ 上与 $D^c$ 上反转符号。沿 $psi$、$theta$ 交替行走直到 $psi$ 的像落回 $D$，所得映射是 $E$ 的对合，它在 $D$ 上无不动点并反转符号，且保持 $psi$ 与 $theta$ 所保持的权重。

#theorem[截面定理][设 $L$ 为有界局部有限格，$mu$ 为其 Möbius 函数，$X$ 为 $L$ 的有限下张成截面。则 $mu(bot, top)$ 等于对 $X$ 的所有上确界为 $top$ 的子集 $s$ 求和所得的交错和 $sum_s (-1)^(abs(s))$。取 $X$ 为全体原子即得原子截面公式；若所有原子的上确界严格小于 $top$，则 $mu(bot, top) = 0$。]

#theorem[Dyson 常数项定理][设 $R$ 为交换环，$a_1, dots, a_M$ 为自然数。Laurent 多项式 $product_(i != j) (1 - x_i / x_j)^(a_i)$ 的常数项等于 $(sum_i a_i)! / product_i a_i!$。]

#proof[沿用 Good 的递推：分离一个变量并对严格正的指数向量归纳，递推系数由非零互异点处的 Lagrange 插值恒等式给出；指数为零的变量可直接删去。]

Andrews 的 $k$-着色广义 Frobenius 分拆的生成函数等于双边级数 $J(z, q)^k$ 关于 $z$ 的常数项；单色情形即普通分拆数 $p(n)$，九色情形可化为三次 theta 函数的显式公式。D'Arcais 多项式 $P_n (X)$ 由 $P_0 = 1$ 与 $n P_n = X sum_(k=1)^n sigma_1 (k) P_(n-k)$ 递推定义，次数为 $n$、首项系数为 $1 / n!$、系数非负，且 $P_n (k)$ 是 $k$-着色分拆数，$P_n (1) = p(n)$。
