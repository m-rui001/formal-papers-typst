== 常数项恒等式、Mahonian 数与非交叉分拆的枚举

多项式系数有三种形式。对重数 $k = (k_i)$ 与上标 $r$，亏损多项式系数是 $binom(r, k_1, dots, k_s, r - sum_i k_i)$：当 $sum_i k_i <= r$ 时它等于 $binom(r, sum_i k_i) binom(sum_i k_i, k_1, dots, k_s)$，否则为零，并对重数指标的重排不变。若 $S$ 是自然数的多重集，带指标的多项式系数 $binom(m, S)$ 在 $S$ 的元素之和为 $m$ 时取 $S$ 的多项式系数，否则为零。有限多重集 $s$ 的重数多重集给出 $binom(abs(s), "Mult"(s))$，它等于 $s$ 的不同排列数，且等于 $1$ 当且仅当 $s$ 的元素全相同。三项式系数 $binom(n, alpha, beta, n - alpha - beta) = binom(n, alpha) binom(n - alpha, beta)$ 是特例，并在 $alpha + beta <= n$ 时关于三个下参数对称；三角形三元组（各分量不超过另两者之和且和为偶数）给出相应的对称系数。亏损展开式与带指标展开式给出 $(c + sum_i x_i)^r$ 与 $(sum_i x_i)^m$ 的展开，结合即得多项式型 Chu--Vandermonde 卷积 $binom(m_1 + m_2, r) = sum_k binom(m_1, k) binom(m_2, r - k)$。元组 $v$ 的置换轨道大小正是其重数多重集的多项式系数。

#proposition[多项式系数的熵界][设 $s$ 为有限集，$a_i >= 0$ 且 $sum_(i in s) a_i = n$。Csiszár--Shields 夹逼给出
$ exp(sum_(i in s) a_i log(n / a_i)) / (n + 1)^(abs(s)) <= binom(n, (a_i)_(i in s)) <= exp(sum_(i in s) a_i log(n / a_i)) , $
其中 $a_i = 0$ 的项按零计。若 $p$ 是 $s$ 上的概率权重，则 $binom(n, (a_i)_(i in s)) product_(i in s) p_i^(a_i) <= exp(- n D(a / n parallel p))$，$D$ 为相对熵。]

二项分布的点质量有一致上界 $binom(n, m) q^m (1 - q)^(n - m) <= 400 / sqrt(n q (1 - q))$，偏离概率满足 Bernstein 型估计 $bb(P)(abs(X - p n) >= delta) <= 2 exp(- delta^2 / (2 (n p (1 - p) + delta / 3)))$ 及其变体。

常数项恒等式的载体是多元 Laurent 多项式。设 $R$ 为交换环，多元 Laurent 多项式是有限支撑整数指数向量的代数，其元素记为 $f = sum_m c_m x^m$；常数项 $op("CT")(f) = c_0$ 是零指数处的系数，$x_i^k$ 对任意整数 $k$ 均可逆。对数偏导 $D_i = x_i partial / (partial x_i)$ 满足 Leibniz 法则与幂法则。若 $f$ 的指数均非负而 $g$ 的总次数为零，则 $op("CT")(f g) = op("CT")(f) op("CT")(g)$；常数项在变量重排与系数环同态下不变。

#theorem[Dyson 常数项恒等式][对任意 $n$ 与非负整数 $a_0, dots, a_(n-1)$，
$ op("CT") product_(j=0)^(n-1) product_(k != j) (1 - x_j x_k^(-1))^(a_j) = binom(sum_(j=0)^(n-1) a_j, a_0, dots, a_(n-1)) . $]

#proof[这是 Good 的短证明。对 $sum_j a_j$ 归纳：所有 $a_j$ 为正时，Laurent 多项式满足递推 $D(a) = sum_i D(a - e_i)$，取常数项后与多项式系数的 Pascal 递推一致；若某个 $a_k = 0$，先对 $x_k$ 取常数项即归结为少一个变量的情形。]

#theorem[Morris 常数项恒等式][对任意 $n, alpha, beta, gamma in bb(N)$，
$ op("CT") product_(i=0)^(n-1) (1 - x_i)^alpha (1 - x_i^(-1))^beta product_(j != i) (1 - x_i x_j^(-1))^gamma = product_(j=0)^(n-1) frac(((j + 1) gamma)!, gamma!) frac((alpha + beta + j gamma)!, (alpha + j gamma)! (beta + j gamma)!) . $]

#proof[按 Aomoto 的方法，把多项式改写成含偶次幂 Vandermonde 因子 $product_(i < j) (x_i - x_j)^(2 gamma)$ 与负幂单项式的平移形式，再对 $alpha$、$beta$ 逐步降低以计算常数项。$beta = 0$ 时它退化为 Dyson 恒等式。]

转向置换的统计量。置换 $sigma in frak(S)_n$ 的逆序数 $op("inv")(sigma)$ 是满足 $i < j$ 而 $sigma(j) < sigma(i)$ 的位置对数目，取值于 $0$ 到 $binom(n, 2)$，并在取逆下不变。Carlitz 插入给出双射 $bb(N)_(n+1) times frak(S)_n tilde.equiv frak(S)_(n+1)$：把最大值插入位置 $p$ 使主指标增加一个严格小于 $n + 1$ 的增量，且该增量对 $p$ 是双射。

#theorem[MacMahon 等分布定理][对任意交换半环中的 $q$，
$ sum_(sigma in frak(S)_n) q^(op("maj")(sigma)) = sum_(sigma in frak(S)_n) q^(op("inv")(sigma)) = product_(d=1)^n sum_(j=0)^(d-1) q^j . $
特别地，逆序数为 $k$ 的置换个数等于主指标为 $k$ 的置换个数。]

#proof[对 $n$ 归纳。由 Carlitz 插入双射与增量的双射性，主指标的生成函数每步乘上 $1 + q + dots + q^n$；逆序数一侧由同样的插入递推得到。]

记 $i(n, k)$ 为逆序数为 $k$ 的置换个数（Mahonian 数）。它以 $q$ 阶乘为生成多项式，具有回文对称 $i(n, binom(n, 2) - k) = i(n, k)$，行和为 $n!$，并满足 $i(n + 1, k) = sum_(0 <= j <= min(n, k)) i(n, k - j)$；全部置换的逆序数之和为 $n! binom(n, 2) / 2$。

棋盘是 $bb(N) times bb(N)$ 的有限子集。非攻击车布局要求任意两格不同行不同列；若 $i_1 < i_2$ 且 $j_1 < j_2$，则称这两格构成嵌套对。非嵌套车布局是非攻击且不含嵌套对的子集，等价于按行递增时列指标严格递减。非嵌套车多项式 $M_B(t) = sum_rho t^(abs(rho))$ 的 $t^k$ 系数是 $k$ 车非嵌套布局数。转置、平移与半周旋转保持 $M_B$；若 $B_1$ 的每个格子行号都更小而列号都更大，则 $M_(B_1 union B_2) = M_(B_1) M_(B_2)$；按是否在指定格子放车分类得单格删除递推。

#theorem[阶梯形棋盘的列删除递推][记 $delta_(n+1)$ 为 $n + 1$ 阶阶梯形，$mu_(n, i)$ 为其前 $i$ 行的截断，则
$ M_(delta_(n+1))(t) = (1 + t) M_(delta_n)(t) + t sum_(i=0)^(n-1) M_(mu_(n, i))(t) . $]

#proof[删去第 $0$ 列：不用该列的布局与 $delta_n$ 的布局一一对应；在该列放一车的布局按该车所在的行 $i$ 分类，删去该行与其左侧格子后得到 $mu_(n, i)$ 上的布局。]

最后考虑非交叉分拆。幂级数环上以 $1 + X$ 为单位元的装箱卷积，其可逆性恰由常数项与一次项系数是否可逆刻画；Zeta 级数 $sum_(n >= 0) X^n$ 的装箱逆是带符号的 Catalan Möbius 级数。Fuss--Catalan 数 $C_n^((k)) = frac(1, k n + 1) binom((k + 1) n, n)$ 的生成级数 $F_k$ 满足 $F_k = 1 + X F_k^(k+1)$ 与代入恒等式 $F_k(X F_(k+1)(X)) = F_(k+1)(X)$，而 Zeta 级数的第 $k + 1$ 个装箱幂正是 $F_k$。

#theorem[非交叉分拆多链的 Fuss--Catalan 计数][设 $s$ 是线性序中含 $n$ 个元素的有限集，则其非交叉分拆格中含 $k + 1$ 个分拆的多链个数为 $C_n^((k))$。]

#proof[对多链取极大元作分解：一条含 $k + 1$ 个分拆的链等同于一个分拆 $pi$ 连同其每个块上的一条含 $k$ 个分拆的链，由此得到与装箱幂相同的递归，从而归结为 Fuss--Catalan 级数的泛函方程。]

非交叉分拆的块按严格嵌套排序，每个内块有唯一的直接前驱，故全体块构成森林；删去单点块得约化分拆。给定权函数 $gamma$，树体积为 $V_gamma (P) = product_(B in P) gamma(abs(T_P(B)))$，$T_P(B)$ 是 $B$ 及其内部所有块组成的子树，至多含一个块时因子取 $1$。矩序列 $g_0 = 1$、$g_(n+1) = sum_(k=0)^n gamma(k + 1) g_k g_(n-k)$ 给出 $2n$ 个元素上非交叉配对分拆的体积和；带内单点块的分拆类给出 bm-Poisson 极限矩 $m_s(lambda) = sum_P lambda^(s(P)) V_gamma(tilde(P))$。多重指标 $nu in bb(N)^n$ 的次数、等权与多重阶乘分别为 $abs(nu) = sum_i nu_i$、$norm(nu) = sum_i (i + 1) nu_i$ 与 $nu! = product_i nu_i!$，分级字典序是严格全序；Faà di Bruno 分块分解的填充形式与活跃重数表一一对应。
