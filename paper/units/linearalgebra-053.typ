== 张量积：可分解性、对偶收缩与张量分解

设 $R$ 为交换环。称 $z in M times.o N$ 可分解，若存在 $m$、$n$ 使 $z=m times.o n$。

#definition[可分解张量、交替子模与切片子模][
$W times.o W$ 中由全体 $x times.o y-y times.o x$ 张成的子模记作 $cal(A)(W)$；当 $2$ 在 $R$ 中可逆时，它恰是反对称张量构成的子模。给定 $phi:P->M times.o V$ 与 $m_0 in M$，切片子模是
$ lr(\{v in V | m_0 times.o v in "im" phi\}) subset.eq V. $
]

#theorem[二维秩二分与辛对偶][
设 $K$ 为域，$V_0$、$V_1$ 为二维 $K$-向量空间，$chi in V_0 times.o V_1$ 非零。由交换同构与 $chi$ 诱导的收缩 $c_chi:V_1->V_0^*$ 是单射，当且仅当 $chi$ 不可分解；此时它必为双射。再取 $V_0$ 的有序基 $b_0$ 及其对偶基，辛对偶等价 $V_0 tilde.eq V_0^*$ 把 $b_0 0$ 送到 $b_0^* 1$、把 $b_0 1$ 送到 $-b_0^* 0$，与 $c_chi$ 复合即得 $V_0 tilde.eq V_1$。
]
#proof[按两组基把 $chi$ 写成 $2 times 2$ 系数矩阵，可分解性等价于该矩阵秩为 $1$，而 $c_chi$ 的核正是其零化方向；两侧维数相同，故单射即双射。交替子模的断言由 $2$ 的可逆性得到。]

沿双线性配对 $"ev":Omega->T->R$ 有收缩 $(N times.o Omega)->(T->N)$，把 $n times.o omega$ 送到 $X|->"ev"(omega,X) n$；给定 $phi:U->W times.o V$，纤维收缩 $U times.o V^*->W$ 对 $phi(u)$ 的右因子求值。$V$ 有限投射时它给出线性等价 $(U->W times.o V) tilde.eq (U times.o V^*->W)$；$S$、$W$、$T$ 皆有限投射时，对偶转置给出 $(S times.o W->T) tilde.eq (T^*->S^* times.o W^*)$ 及其四因子变体。域上，子空间张量积的成员关系可由四向的收缩零化条件刻画；非零 $m_0$ 的切片子模与相应子空间张量积典范同构。

#theorem[子空间张量积与张量幂][
设 $K$ 为域，$X subset.eq V$、$Y subset.eq W$ 为子空间。由包含诱导的 $X times.o Y->V times.o W$ 是到其像的线性等价，故子空间张量积的维数是两侧维数之积，并且
$ (A inter B) times.o (C inter D)=(A times.o C) inter (B times.o D). $
在 $n$ 次齐次张量幂中，由各因子落在 $W$ 中的纯张量张成的子模记作 $W^{times.o n}$。它对包含单调，并与任意指标族的交可交换。设 $J$ 有限，$n$ 不小于 $abs(J)$；若 $X^{times.o n}$ 含于诸 $U_j^{times.o n}$ 之和，则 $X=bot$ 或存在 $j$ 使 $X subset.eq U_j$。
]
#proof[单射性来自域上模的平坦性，纯张量生成随即给出交的等式与维数公式。幂的情形用归纳法逐因子分解；和的包含关系由取补空间并比较直和分解得到。]

#definition[坐标张量、模式展开与 Einstein 乘积][
设 $n_0,dots,n_(d-1)$ 为各模式维数，坐标张量是 $d$ 重指标格点 $[n_0] times dots times [n_(d-1)]$ 上的函数，秩一外积为 $theta |-> product_k u_k(theta_k)$。模式展开把指标格点按某个分拆分成行、列两组指标而得到矩阵；按列主序向量化则把 $d$ 阶张量等同于长度 $product_k n_k$ 的向量。Einstein 乘积 $X star_K Y$ 把 $X$ 的末尾 $K$ 块与 $Y$ 的起始 $K$ 块逐指标求和，转置交换这两块，单位张量在块对角线上取 $1$。
]

其余构造皆由此生成：有限支撑函数上的外张量积把两个基乘法表相乘，从而把乘法搬到张量积上；代数的坐标乘法正是由基乘法表给出的双线性映射，二次商代数 $R[X]/(X^2-q)$ 的幂基结构常数即为 $e_0 e_i=e_i$、$e_1^2=q e_0$。对每模式取矩阵 $U_k$ 的同时多线性收缩等于逐模式乘积的复合，并在模式展开下分解为 $U_k$ 乘以展开矩阵再乘以其余模式的 Kronecker 积之转置；各 $U_k$ 列正交时它保持 Frobenius 范数。加权重叠迹范数 $sum_k alpha_k norm(A_(lr([k])))_*$ 凸且绝对齐次，并控制 Frobenius 范数。第三模式 Fourier 变换把循环 $t$-乘积对角化，由此得到的 $t$-Gamma 拟范数在 $gamma->0$ 时收敛到各 Fourier 切片秩的平均，在 $gamma->infinity$ 时收敛到核范数与切片数之商；相应的标量近端迭代单调收敛到其不动点。

#theorem[截断 HOSVD、TT-SVD 与张量 SVD][
设 $A$ 为实 $d$ 阶坐标张量，目标多线性秩为 $r$。取各模式展开的前 $r_k$ 个左奇异向量为列正交因子，所得截断 HOSVD 满足
$ norm(A-"HOSVD"_r(A))^2 <= sum_k sum_(j>=r_k) sigma_j(A_(lr([k])))^2, $
且对任何模式秩均不超过 $r$ 的 $B$ 有 $norm(A-"HOSVD"_r(A))<=sqrt(d) norm(A-B)$。逐次截断的 TT-SVD 满足同一 $sqrt(d)$ 准最优界，其误差平方恰为各步截断残差平方之和，并在 $A$ 的 TT 秩已不超过 $r$ 时精确复原。在 Einstein 乘积下，每个实张量有分解 $X=U star_K S star_K V^top$，其中 $U$、$V$ 正交而 $S$ 为矩形对角，其秩 $k$ 截断是 Frobenius 范数下的最佳秩 $k$ 逼近。
]
#proof[模式展开上的正交投影给出精确的残差平方公式，逐模式相加并估计交叉项即得准最优界；TT 情形逐步正交分解，每步由矩阵的 Eckart–Young 定理控制。Einstein 乘积下的分解把张量按列主序展平后直接引用矩阵 SVD；循环 $t$-乘积的情形先作第三模式离散 Fourier 变换，再逐切片分解。]

#corollary[移位 W 态的 CP 秩][
设 $K$ 为域。移位 W 态在 Hamming 权为 $0$ 的指标上取值 $c$、权为 $1$ 的指标上取值 $1$、其余取 $0$。当 $d>0$ 时其 CP 秩恰为 $d$；阶为 $0$ 且 $c!=0$ 时秩为 $1$。
]
#proof[权为 $1$ 的 $d$ 个基外积给出长度 $d$ 的分解。下界用代入法：逐个模式代入适当切片，使每个秩一项至少贡献一个线性无关的方向。]

最后考虑偏迹。若 $N$ 有限投射，则有坐标无关的右偏迹 $"Tr"_N:"End"(M times.o N)->"End"(M)$，由 $f times.o g|->"Tr"_N(g) f$ 刻画，并满足迹对偶
$ "Tr"_M(S compose "Tr"_N(W))="Tr"_(M times.o N)((S times.o "id"_N) compose W). $
在 Hilbert 空间上，借助部分 ket 与部分 bra 的伴随对，它写成对标准正交基的求和，保持对称性、正性与全迹，并把二分密度算子送到约化密度算子。约化态相同的两个纯化在纯化因子上酉等价；两量子位 Bell 态对右量子位取偏迹得到 $1/2$ 倍恒等算子。
