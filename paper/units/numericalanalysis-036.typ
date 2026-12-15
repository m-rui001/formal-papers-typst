== 结构化矩阵、分层张量分解与迭代最小二乘

设 $s$ 为实数列，则 $m times n$ 汉克尔矩阵由 $H_(i j)=s_(i+j)$ 给出；等价地，其元素只依赖于指标和 $i+j$。给定节点 $x_l$ 与权重 $w_l$，加权范德蒙德矩阵 $V_(l j)=sqrt(w_l)x_l^j$ 的 Gram 矩阵 $V^T V$ 是汉克尔矩阵。

#theorem[汉克尔矩阵的求积分解][设 $H$ 为 $n times n$ 实对称正定汉克尔矩阵。则存在互异实数 $x_0, ..., x_(n-1)$ 与正权重 $w_0, ..., w_(n-1)$，使
$ H = X^T op("diag")(w) X, quad X_(l j)=x_l^j . $
此外存在由非负节点生成的两个加权范德蒙德 Gram 矩阵 $H_1,H_2$，使
$ H=H_1+D H_2 D, quad D=op("diag")((-1)^j). $
若 $0 <= A <= B$ 为半正定矩阵，则其最大奇异值满足 $sigma_1(A) <= sigma_1(B)$。]

#proof[将正定汉克尔二次型限制在次数小于 $n$ 的多项式空间上并作 Gram–Schmidt 正交化，所得正交多项式的零点互异且权重为正，其矩阵形式即第一式。Loewner 单调性由 Rayleigh 商关于半正定序的单调性得到；第二式则由按节点正负分组并以交错符号矩阵共轭得到。]

有限模式集 $iota$ 上的一棵维数树是包含根 $iota$、由非空子集构成的有限层叠族；它至多有 $2 abs(iota)-1$ 个节点，且可递归取中点得到平衡二叉树。张量 $Psi$ 关于节点 $t$ 的矩阵化记为 $cal(M)_t(Psi)$，其第 $alpha$ 个奇异值称为分层奇异值，矩阵化秩 $r_t(Psi)$ 称为分层秩；所有非根节点秩不超过 $r$ 的张量组成定秩类 $cal(H)_r$。自底向上逐节点作秩 $r$ 截断得到 HSVD 截断 $Pi_r$。在模式维数不超过 $D$、秩不超过 $R$ 时，二叉树的参数个数由 $abs(iota)(D R+R^3)$ 控制。

#theorem[分层奇异值截断][对任意张量 $Psi$，自底向上的秩 $r$ 截断 $Pi_r(Psi)$ 属于 $cal(H)_r$，且其平方误差满足
$ norm(Psi-Pi_r(Psi))_2^2 <= sum_(t != iota) sum_(alpha >= r) sigma_alpha^((t))(Psi)^2, $
其中 $sigma_alpha^((t))(Psi)$ 为节点 $t$ 处的分层奇异值。若各非根节点有一致的指数衰减 $sigma_alpha^((t))(Psi) <= C_1 e^(-c(alpha+1))$，则
$ norm(Psi-Pi_r(Psi))_2 <= C_2 e^(-c r) $
对某常数 $C_2>0$ 成立。]

该估计来自矩阵化的范数保持性质与 SVD 截断的勾股恒等式；指数衰减时，被舍弃奇异值的平方和由几何级数控制。

对非零行向量 $a$，单行 Kaczmarz 步是在超平面 $a dot x=b$ 上的正交投影，而松弛步以参数 $alpha in [0,1]$ 在旧点与投影之间作凸组合。沿指标列表依次施加所得映射具有仿射形式 $T_R v+v_R$，其中 $v_R$ 落在这些行张成的子空间 $U_R$ 中，$T_R$ 保持 $U_R$、在正交补 $U_R^perp$ 上恒等且整体非扩张。对行子集 $S$，定义概率加权的归一化行 Gram 矩阵
$ G_S = sum_(l in S) frac(w_l, norm(a_l)^2) a_l a_l^T . $

#theorem[Kaczmarz 序列的收缩性][若 $x^*$ 是单行方程的解，则对任意 $alpha in [0,1]$ 有
$ norm(v^+-x^*)^2 + norm(v^+-v)^2 <= norm(v-x^*)^2 . $
若 $S$ 中各行非零、在采样概率下具有正概率且共同张成全空间，则 $G_S$ 正定，随机 Kaczmarz 更新以只依赖于 $G_S$ 的正收缩因子收敛。对任意非零行矩阵，存在一致常数 $c_r in (0,1)$、$B_r >= 0$ 与 $B_max >= 0$，使任意有限更新序列在相应 $r$ 维坐标子空间上以 $c_r$ 收缩，并满足
$ norm(v^+-v) <= B_r, quad norm(T_R v+v_R) <= norm(v)+B_max . $
]

上述界由正交投影的勾股恒等式、行空间不变性以及加权 Gram 矩阵的正定性推出；某行为零时 Gram 矩阵退化，说明非零行条件不可去掉。

对 $m times n$ 矩阵定义矩形条件数 $kappa_2(A)=norm(A) norm(A^+)$。若 $A=Q R$ 为薄 QR 分解，$Q$ 的列标准正交且 $R$ 可逆，则 $A^+=R^(-1)Q^H$、$norm(A)=norm(R)$ 且 $kappa_2(A)=kappa_2(R)$；满列秩时又有 $kappa_2(A)=frac(norm(A), sigma_("min")(A))$。扰动 QR 分解的 Gram 矩阵满足合同关系 $tilde(R)^T tilde(R)=R^T(I+Delta)R$，其中 $Delta=(Q^T E R^(-1))^T+Q^T E R^(-1)+(E R^(-1))^T(E R^(-1))$，由此可估计半正规方程迭代矩阵；在 $epsilon kappa_2(A)<1$ 下得到 Wedin 型最小二乘前向误差界。

#theorem[最小二乘的扰动与鞍点表述][设 $A$ 满列秩。则 $A^+$ 在 $norm(A^+) norm(Delta A)<1$ 下稳定，且 $norm((A+Delta A)^+) <= frac(norm(A^+), 1-norm(A^+)norm(Delta A))$。Björck 增广鞍点矩阵
$ mat(delim: "(", alpha I_m, A; A^T, 0) $
与正规方程等价；当 $alpha != 0$ 且 $A$ 满列秩时，它有显式分块逆，并可由完全 QR 分解化为块 $L D L^T$ 分解。若左右扰动不超过 $epsilon norm(A)$ 且 $(sqrt(2)+1) epsilon kappa_2(A)<1$，则鞍点解的扰动和伪逆界由 $frac(kappa_2(A), sqrt(1-beta))$ 控制，其中 $beta=(sqrt(2)+1) epsilon kappa_2(A)$。]

证明工具是伪逆的扰动恒等式、QR 分解以及鞍点矩阵的分块消去。对 $H_(n,d)=op("diag")(I_n,-I_d)$ 与正定矩阵 $A$，考虑广义束 $(A,H_(n,d))$；它的广义特征值可定义为 $A^(1\/2)H_(n,d)A^(1\/2)$ 按降序排列的特征值。

#theorem[不定束与双曲分解][设 $A$ 为 $n+d$ 阶实对称正半定矩阵。则 $(A,H_(n,d))$ 的前 $n$ 个广义特征值非负、后 $d$ 个非正；当 $A$ 正定时分别严格为正和负，且存在可逆矩阵将 $A$ 与 $H_(n,d)$ 同时合同对角化。对任意满足 $X^T H_(n,d)X=-I_d$ 的 $X$，有变分不等式
$ op("tr")(X^T A X) >= -sum_(j=0)^(d-1) lambda_(n+j), $
等号由对应的广义特征向量矩阵取得。这样的 $X$ 恰可写为双曲余弦–正弦形式，其中参数满足 $c_j^2-s_j^2=1$。此外，对称正定矩阵 $M$ 满足 Kantorovich 不等式
$ (x^T M x)(x^T M^(-1)x) <= frac((lambda_("max")+lambda_("min"))^2, 4 lambda_("max") lambda_("min")) norm(x)^4 . $
]

同时合同对角化来自正定平方根变换，迹不等式由负定子空间上的 Ky Fan 原理得到；双曲 CS 分解则对相应双曲 Gram 矩阵作奇异值分解。
