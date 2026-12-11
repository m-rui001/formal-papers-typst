== 平面分拆的 MacMahon 级数、Du Val 奇点与椭圆曲线的算术

三维 Young 图是 $bb(N)^3$ 中按坐标逐点偏序向下闭的有限子集，平面分拆是 $bb(N)^2$ 上有限支撑、对两个变量均弱递减的函数，二者由列高互相确定。沿反对角线切片，平面分拆恰对应有限支撑的交错 Young 图链，且切片保体积；盒 $a times b times c$ 中的平面分拆又与矩形半标准 Young 表一一对应。记 Young 图 $nu$ 的 Maya 珠集为 $S(nu) = lr(\{ nu_j - j - 1 | j in bb(N) \})$，则行交错等价于各列长度之差至多为 $1$，而格与边序列的钩反转之间有自然双射。

对任意交换环 $R$，记 $M_R(X) = product_(m >= 1) (1 - X^m)^(-m)$，称为 MacMahon 级数。

#theorem[MacMahon 定理][体积为 $n$ 的平面分拆个数等于 $M_R(X)$ 的第 $n$ 项系数；盒中平面分拆的个数满足
$ |"PP"(a, b, c)| product_(i < a) product_(j < b) product_(k < c) (i + j + k + 1) = product_(i < a) product_(j < b) product_(k < c) (i + j + k + 2). $]

对角切片把计数化为交错链的计数，盒的情形再化为半标准表；有限截断的系数逐项相同，故取极限即得定理中的等式。

在 $bb(Q)$-代数 $A$ 上，plethystic 指数 $"PExp"$ 与 plethystic 对数 $"PLog"$ 互为逆，给出零常数项级数加法群与主单位乘法群之间的同构；并且 $"PExp"(sum_(m >= 1) m X^m) = M_A(X)$，$M_A(X)$ 的对数的 $X^n$ 项系数为 $frac(1, n) sum_(d divides n) d^2$。在多元形式幂级数环的分式域中，当 $q$ 的常数项为零时，无穷乘积 $(a, q)_infinity = product_(k >= 0) (1 - a q^k)$ 逐系数稳定，并满足 $(a, q)_infinity = (1 - a)(a q, q)_infinity$ 以及 MacMahon 位移方程 $bold(M)(x, q) = bold(M)(x q^(-1), q) (x, q)_infinity$。渐近于三条给定腿的立体分拆由其额外格点唯一确定，其重整化盒计数给出非零的轨形 Donaldson–Thomas 顶点，并具有循环 $C_3$ 对称性。

每个仿射单线 Dynkin 型 $Gamma$ 带有 Coxeter 数 $h(Gamma)$，即 $A_n$ 取 $n + 1$，$D_n$ 取 $2n - 2$，$E_6, E_7, E_8$ 分别取 $12, 18, 30$，并附有 Du Val 多项式 $f_Gamma in R[X_0, X_1, X_2]$ 与权向量 $(w_0, w_1, w_2)$。有限型 Cartan 矩阵都有显式的有理逆，极小节点处的一列乘以公分母后是正整数且有界，$E_8$ 的逆甚至为整值矩阵；对角元为 $-2$、非对角元非负的对称整数矩阵若不是整体负定的，则存在非负的 nef 权。

#theorem[Du Val 奇点的拟齐次性][对每个有效类型，$f_Gamma$ 关于 $(w_0, w_1, w_2)$ 加权齐次，加权次数为 $d(Gamma)$，且
$ frac(w_0 + w_1 + w_2, d(Gamma)) = 1 + frac(1, h(Gamma)), quad frac(w_1 + w_2, d(Gamma)) = frac(1, 2) + frac(1, h(Gamma)). $
在特征零的整环上，原点是 $f_Gamma$ 与其全部一阶形式偏导数的唯一公共零点。]

设 $X$ 为任意概形。有效 Cartier 除子即局部由正则元生成的理想层，它们在理想层乘法下构成可消去的交换幺半群，单位元是空除子。以 $(J : I)$ 记理想层 $J$ 对有效 Cartier 除子 $I$ 的商理想层，则 $I K subset.eq J$ 当且仅当 $K subset.eq (J : I)$，且 $(I K : I) = K$；若 $J subset.eq I$ 且二者均为有效 Cartier 除子，则 $(J : I)$ 仍是有效 Cartier 除子，其线丛类为 $[J] dot [I]^(-1)$。

#proposition[除子线丛与线性系统][有效 Cartier 除子 $D$ 给出可逆层 $cal(O)_X(D)$，其 Picard 类为 $[I]^(-1)$，并带有正则的典范全局截面 $s_D$；$s_D$ 的零点理想层恰为 $I$，其非消失轨迹为 $X without "supp"(D)$。同一可逆层 $L$ 的两个正则全局截面截出同一除子，当且仅当它们相差唯一的全局单位；于是 $L$ 的正则全局截面模全局单位的轨道，与 Picard 类等于 $[L]$ 的有效 Cartier 除子一一对应。]

Hesse 三次曲线束 $U^3 + V^3 + W^3 = 3 mu U V W$ 在 $3$ 与 $mu^3 - 1$ 均为单位时是椭圆曲线；其九个基点拐点在 $3 != 0$ 时两两不同，$j$ 不变量为 $frac(27 mu^3 (mu^3 + 8)^3, (mu^3 - 1)^3)$，并经线性坐标变换同构于相应的 Weierstrass 模型。

#theorem[有限域上的精确 $2$-下降][设 $F$ 为奇特征有限域，$W : y^2 = f(x)$，$k$ 为 $f$ 的首一不可约因子个数。则平方类群的阶为 $2^k$，范数核的阶为 $2^(k - 1)$，而下降映射 $W(F) -> W.M$ 的像恰为整个范数核。]

三次扩张的范数在标量上给出右逆，故范数满射，计数即得前两式；精确性则由对每个范数平凡的平方类显式构造原像得到。

对数域 $K$ 上的椭圆曲线，成立 $2^(op("rank") W(K)) op("card") W(K)[2] op("card") "Sha"(W/K)[2] = op("card") "Sel"_2(W/K)$；特别地，当 $2$-Selmer 群的阶等于 $2$-挠子群的阶时秩为零。在良奇素点处，局部下降像由 Henselian 平方提升刻画。常数 $j$ 曲线 $y^2 = x^3 + A x$ 与 $y^2 = x^3 + B$ 的保基点自同构群分别是四次与六次单位根群，并分别带有 $bb(Z)[i]$ 与 $bb(Z)[omega]$ 的作用，故其有理点群的秩为偶数。

#theorem[二次扭曲的迹与点数][设 $F$ 为有限域，$L$ 为 $F$ 的可分二次扩张。则 $W^L$ 的 Frobenius 迹为 $-a_q(W)$，其射影点数为 $q + 1 + a_q(W)$，第 $n$ 个幂迹为 $(-1)^n$ 乘以原来的幂迹；相应 zeta 函数的分子由 $1 - a_q X + q X^2$ 变为 $1 + a_q X + q X^2$。]

#proof[Frobenius 特征值在二次扩张上取共轭，故扭曲使迹变号，点数与 zeta 函数随之改变。]

$bb(Q)$ 上的半稳定 Szpiro 猜想断言 $|Delta_(min)(E)| <= C N_E^(6 + epsilon)$，其中 $N_E = op("rad")(|Delta_(min)(E)|)$；将其分别施于 Frey 曲线及其 $2$-同源商的极小模型，即得 $3/2$ 与 $6/5$ 指数的界。素数级模曲线 $X_1(p)$ 的尖点除子类群由素数级 Siegel 单位生成，其阶由 Takagi 尖点类数公式给出。
