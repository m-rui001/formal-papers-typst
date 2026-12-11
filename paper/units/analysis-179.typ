== 算子–向量对应、约化密度矩阵与 Schmidt 分解

设 $H_1, K_1, H_2, K_2$ 为有限维复内积空间。四重张量积的中间两个因子可以典范地交换，得到线性等距同构
$ (H_1 times.o K_1) times.o (H_2 times.o K_2) tilde.eq (H_1 times.o H_2) times.o (K_1 times.o K_2) $
它把 $((h_1 times.o k_1) times.o (h_2 times.o k_2))$ 送到 $(h_1 times.o h_2) times.o (k_1 times.o k_2)$，并且对四个线性映射的四重张量积是自然的，对线性等距同构同样成立。取标准正交基后，$bb(C)^(d_1) times.o bb(C)^(d_2)$ 与 $bb(C)^(d_1 d_2)$ 之间有典范的线性等距同构，它把标准基向量的纯张量送到坐标单位向量。借助这一等同，双分量的向量可以写成矩阵，而矩阵又可以重新展开成标准基下的纯张量之和；下面反复使用的正是这一来回翻译。

#definition[算子–向量对应][
对 $d_A, d_B in bb(N)$，定义线性等距同构
$ Phi : op("Mat")_(d_A, d_B)(bb(C)) -> bb(C)^(d_A) times.o bb(C)^(d_B), quad Phi(M) = sum_i sum_j M_(i j) e_i times.o f_j $
其中 $lr((e_i))$ 与 $lr((f_j))$ 分别是两侧的标准正交基。
]

这一对应把矩阵的 Hilbert–Schmidt 内积变成张量积空间的内积，即
$ lr(chevron.l Phi(X), Phi(Y) chevron.r) = op("tr")(X^H Y) $
其逆把纯张量 $xi times.o eta$ 送到外积矩阵 $xi eta^T$，并满足交织关系
$ (X times.o Y) Phi(D) = Phi(X D Y^T) $
对单元素矩阵的取值公式以及连续线性映射的版本都是这些等式的直接改写。

$d$ 维最大纠缠态定义为
$ Omega_d = 1/sqrt(d) sum_i e_i times.o e_i in bb(C)^d times.o bb(C)^d $
当 $d > 0$ 时它是单位向量，且 $Phi^(-1)(Omega_d) = d^(-1/2) 1$；对任意矩阵 $X, Y$ 有
$ lr(chevron.l Omega_d, (X times.o Y) Omega_d chevron.r) = 1/d op("tr")(X Y^T) $

#definition[约化密度矩阵][
设 $psi in bb(C)^(d_A) times.o bb(C)^(d_B)$，并记 $D = Phi^(-1)(psi)$。定义 $psi$ 的左、右约化密度矩阵为
$ rho_A(psi) = D D^H, quad rho_B(psi) = D^T overline(D) $
其中上划线表示逐元素取复共轭。
]

两个约化密度矩阵都是半正定的，且 $op("tr")(rho_A(psi)) = norm(psi)^2$。它们刻画了只在一侧施加算子时的内积：
$ op("tr")(X_1^H X_2 rho_A(psi)) = lr(chevron.l (X_1 times.o 1) psi, (X_2 times.o 1) psi chevron.r) $
右约化密度矩阵满足关于 $Y_1, Y_2$ 的对称公式。特别地，$rho_A(Omega_d) = 1/d$。

取 $X_1 = X_2$ 即得二次型恒等式 $op("Re") op("tr")(X^H X rho_A(psi)) = norm((X times.o 1) psi)^2$，右约化密度矩阵同理。因此约化密度矩阵完整地记录了半范数 $X mapsto norm((X times.o 1) psi)$ 的取值，反之 Schmidt 分解中的正系数就是它的非零特征值的平方根。这两组事实分别是下面唯一性命题与满秩刻画的来源。

#theorem[Schmidt 分解][
设 $psi in bb(C)^(d_A) times.o bb(C)^(d_B)$。存在 $r <= op("min")(d_A, d_B)$、标准正交族 $xi_1, dots, xi_r in bb(C)^(d_A)$ 与 $eta_1, dots, eta_r in bb(C)^(d_B)$，以及严格正实数 $sigma_1, dots, sigma_r$，使得
$ psi = sum_(i=1)^r sigma_i xi_i times.o eta_i $
]
#proof[对矩阵 $D = Phi^(-1)(psi)$ 作奇异值分解，再把左右奇异向量分别看成 $bb(C)^(d_A)$ 与 $bb(C)^(d_B)$ 中的向量，即得所求分解。]

#proposition[Schmidt 系数的唯一性][
若 $psi$ 有两个这样的分解，则两组正系数作为多重集相同；特别地，项数 $r$ 只依赖于 $psi$，称为 $psi$ 的 Schmidt 秩。
]
#proof[正系数是 $D D^H$ 的正特征值的平方根，而 $D D^H$ 只依赖于 $psi$，故系数的多重集不变，两个分解之间至多相差指标的一个置换。]

称 $D = Phi^(-1)(psi)$ 的列空间为 $psi$ 的左 Schmidt 支集，右 Schmidt 支集由对称方式定义；零向量的支集是 $bot$。当 $d_A = d_B = d$ 时，称 $psi$ 具有满 Schmidt 秩，如果 $op("rank")(D) = d$。

向量 $v in bb(C)^(d_A)$ 属于左 Schmidt 支集，当且仅当存在 $w in bb(C)^(d_B)$ 使 $v = D w$；右支集有相应的刻画。若 $psi = sum_i sigma_i xi_i times.o eta_i$ 是 Schmidt 分解，则两个支集分别由 $xi_1, dots, xi_r$ 与 $eta_1, dots, eta_r$ 张成，而 $rho_A(psi)$ 与 $rho_B(psi)$ 的非零特征值都是 $sigma_1^2, dots, sigma_r^2$。

#theorem[满 Schmidt 秩的刻画][
设 $d_A = d_B = d$，$D = Phi^(-1)(psi)$。则 $psi$ 具有满 Schmidt 秩，当且仅当下列等价条件之一成立：$D$ 可逆；$rho_A(psi)$ 与 $rho_B(psi)$ 均可逆；两个状态半范数 $X mapsto norm((X times.o 1) psi)$ 与 $Y mapsto norm((1 times.o Y) psi)$ 都是定号的；左、右 Schmidt 支集均为全空间。
]
#proof[秩为 $d$ 等价于 $D$ 可逆，也等价于 $D D^H$ 与 $D^T overline(D)$ 可逆。半范数的定号性与支集等于全空间分别由这些矩阵的核为零推出。]

#example[最大纠缠态][
对每个 $d$ 维情形，$Omega_d$ 都具有满 Schmidt 秩。二维的最大纠缠态 $Omega_2$ 是纠缠的：它不等于任何形如 $xi times.o eta$ 的初等张量。
]

#proof[在 $Phi^(-1)(Omega_d) = d^(-1/2) 1$ 中单位矩阵的秩为 $d$，故 $Omega_d$ 具有满 Schmidt 秩，其 Schmidt 系数全为 $d^(-1/2)$。若 $Omega_2 = xi times.o eta$，则对应的矩阵 $d^(-1/2) 1$ 的秩为 $1$，与秩为 $2$ 矛盾。]

约化密度矩阵与 Schmidt 分解是同一组数据的两种呈现：前者给出 $X mapsto norm((X times.o 1) psi)$ 这一半范数的全部二次型取值，后者把这组取值拆成互相正交的项。满 Schmidt 秩正是这种拆分不出现零项、因而两侧支集都填满全空间的情形。
