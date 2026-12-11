== 厄米矩阵的谱分解、Hadamard 乘积与扰动

设 $K$ 为 $bb(R)$ 或 $bb(C)$。设 $A$ 是有限维厄米矩阵，其特征值全为实数。把互异特征值之集记为 $Lambda(A)$；取 $A$ 的特征向量标准正交基 $(v_i)$，对每个实数 $mu$ 令
$ P_mu = sum_(lambda_i = mu) v_i v_i^* $，
即到 $mu$-特征空间的正交投影。这些投影厄米、幂等、半正定，属于不同特征值的投影乘积为零；当 $mu in.not Lambda(A)$ 时 $P_mu = 0$。

#theorem[谱分解][
$ sum_(mu in Lambda(A)) P_mu = I $，$ A = sum_(mu in Lambda(A)) mu P_mu $，并且对任意 $c in K$ 有
$ exp(c A) = sum_(mu in Lambda(A)) e^(c mu) P_mu $。
]

#proof[在特征向量基下 $A$ 与各 $P_mu$ 同时对角化，逐个基向量验证即可。]

更一般地，设 $f$ 为整函数，$A$ 为复方阵，定义 $ f(A) = sum_(m >= 0) f^((m))(0) / m! A^m $。该级数绝对收敛，演算对加法、数乘与乘法封闭，并与转置、酉共轭及分块对角相容；恒等函数给出 $A$，指数函数给出矩阵指数。

#theorem[整函数演算的谱映射][
若 $lambda$ 是 $A$ 的特征值，则 $f(lambda)$ 是 $f(A)$ 的特征值，重数按像计算；对整函数 $f, g$，复合函数 $z mapsto f(g(z))$ 在 $A$ 处的演算等于 $f(g(A))$。
]

在 $r$ 阶上 Jordan 块上，演算的第 $(i, j)$ 元当 $i <= j$ 时等于 $f^((j - i))(lambda) / (j - i)!$，对角线以下为零。指数还可由乘积公式得到：在 $K$ 上的 Banach 代数中，若 $m_i -> infinity$ 且 $m_i z_i -> t$，则 $(1 + z_i a)^(m_i) -> exp(t a)$；特别地 $(1 + a / n)^n -> exp(a)$，矩阵情形按逐元拓扑成立。

对实对称半正定矩阵 $A$ 与实数 $s$，以连续函数演算定义 $A^s$，并约定 $0^s = 0$。于是 $A^0$ 是到 $A$ 的值域的正交投影，$A^s A^t = A^(s + t)$，核与秩都不变。若 $P$ 为对称幂等元且 $A P = 0$，则 $A^s = (A + P)^s - P$；这一恒等式把半正定情形化为正定情形，从而映射 $A mapsto A^s$ 在正定锥上任意阶光滑。

Hadamard 乘积 $A dot.o B$ 是逐元乘积。取对角选择矩阵 $J_m$，有等距压缩
$ A dot.o B = J_m^* (A times.o B) J_n $，其中 $times.o$ 为 Kronecker 乘积。由此得到谱范数次乘性 $norm(A dot.o B) <= norm(A) norm(B)$，以及更精确的行列范数界 $norm(A dot.o B) <= r_max (A) c_max (B)$。

#proposition[Hadamard 乘积的范数与行列式][
设 $A, B in M_(n times n)(K)$。若 $P >= 0$，则
$ norm(P dot.o B) <= (max_i op("Re") P_(i i)) norm(B) $。
若 $A, B >= 0$，则
$ op("det")(A) product_i B_(i i) <= op("det")(A dot.o B) $，
$ op("det")(A) op("det")(B) <= op("det")(A dot.o B) $；
特别地 $op("det")(A) <= product_i A_(i i)$。
]

分块正半定矩阵满足 Fischer 不等式 $op("det")(M) <= op("det")(M_(1 1)) op("det")(M_(2 2))$；对任意分划 $f$ 有 $op("det")(A) <= product_k op("det")(A[f^(-1)(k)])$，单点分划即还原 Hadamard 不等式。若厄米矩阵 $A, B$ 的特征值按递减次序排列为 $alpha_i, beta_i$，且最小特征值之和非负，则 Fiedler 上界给出 $op("det")(A + B) <= product_i (alpha_i + beta_(n - 1 - i))$，复情形取实部。

迹不等式方面，厄米矩阵满足 Golden–Thompson 不等式 $op("Re") op("tr") e^(A + B) <= op("Re") op("tr")(e^A e^B)$，$A, B$ 交换时取等。Lieb 幂凹性断言：当 $0 < s < 1$ 时，$(X, Y) mapsto op("Re") op("tr")(K^* X^s K Y^(1 - s))$ 在正定矩阵对上联合凹；由此推出 Epstein 凹性，即 $X mapsto op("Re") op("tr")((K^* X^s K)^(1 / s))$ 在正定锥上为凹函数。

对数值半径 $w(X) = sup_(norm(x) = 1) abs(lr(chevron.l x, X x chevron.r))$，有 $w(X^2) <= w(X)^2$ 与 $w(X Y) <= 4 w(X) w(Y)$，交换时常数降为 $2$，左因子正规时降为 $1$；逐元情形有 $w(X dot.o Y) <= 2 w(X) w(Y)$，而当 $A >= 0$ 且 $op("Re") A_(i i) <= c$ 时 $w(A dot.o B) <= c w(B)$。常数 $4$ 与 $2$ 由二阶幂零移位矩阵取到。

Schur 乘子范数 $norm(A)_m$ 是算子 $B mapsto norm(A dot.o B)$ 的范数。定义分解范数 $gamma_2 (A)$ 为 $r_max (X) c_max (Y)$ 对一切分解 $X Y = A$ 的下确界。

#theorem[Grothendieck 分解恒等式][
对任意有限矩阵 $A$ 有 $norm(A)_m = gamma_2 (A)$；等价地，$gamma_2 (A) <= c$ 当且仅当存在半正定矩阵 $D_1, D_2$ 使分块矩阵 $mat(delim: "(", D_1, A; A^*, D_2)$ 半正定。
]

#proof[上界由分解 $A = X Y$ 逐元写出 $A dot.o B$ 的分解得到；下界取紧性保证的平衡分解，再由内积表示构造相应的 Schur 乘子。]

若 $A$ 的秩不超过 $k$ 且各元绝对值不超过 $M$，则 $gamma_2 (A) <= sqrt(k) M$，因而 $norm(A dot.o B) <= sqrt(k) M norm(B)$；全一矩阵与二阶 Hadamard 矩阵说明该界不可改进。

设 $t mapsto A(t)$ 为光滑厄米矩阵族，$(lambda(t), u(t))$ 为归一化特征对。

#theorem[Hadamard 变分公式][
$ lambda'(t_0) = lr(chevron.l u(t_0), A'(t_0) u(t_0) chevron.r) $；
对线性扰动 $A(t) = A_0 + t V$，若 $lambda(t_0)$ 为单特征值，$b_j$ 为 $A(t_0)$ 的特征基、特征值为 $mu_j$，则
$ lambda''(t_0) = 2 sum_(j != i) abs(lr(chevron.l b_j, V b_i chevron.r))^2 / (mu_i - mu_j) $。
]

#proof[对特征方程求导并与特征向量作内积，一阶导给出前式；将正交的特征向量导数公式代入二阶导即得后式。]

特征值对矩阵连续：若 $A_k -> A$ 逐元收敛，则特征值多重集最终可与 $A$ 的特征值一一对应，使对应特征值之差小于任意给定的 $epsilon$；单特征值矩阵构成开集，实矩阵的实特征值个数在该集合上局部不变。Gershgorin 圆盘给出谱半径上界 $hat(rho)(A) = min (max_i sum_j abs(A_(i j)), max_j sum_i abs(A_(i j)))$，每个特征值 $mu$ 满足 $abs(mu) <= hat(rho)(A)$；对厄米矩阵还有 $norm(A) <= max_i (abs(A_(i i)) + sum_(j != i) abs(A_(i j)))$。若 $A - I$ 厄米且各行圆盘半径不超过 $r < 1$，则 $A$ 可逆，$norm(A^(-1)) <= (1 - r)^(-1)$，条件数不超过 $(1 + r) / (1 - r)$。

最后考虑带参数矩阵的拓扑不变量。对环面上光滑且有能隙的厄米 Bloch 哈密顿量 $H(p)$，Matsubara Green 函数为 $G(omega, p) = (i omega I - H(p))^(-1)$，令 $X_0 = i G$，$X_a = - G frac(partial H, partial p_a)$。

#theorem[Green 函数拓扑不变量][
$ N_3 [H] = 1 / (6 (2 pi)^2) integral sum_(sigma in S_3) op("sgn")(sigma) op("tr")(X_(sigma(0)) X_(sigma(1)) X_(sigma(2))) dif omega dif p_1 dif p_2 $
在光滑且有能隙的形变下不变。
]

#proof[被积函数在频率与动量上可积；对一条形变道路求导时，各项由循环迹的反对称性相消。]

该不变量对常酉共轭与指标重排不变，对分块直和可加，常值哈密顿量取零；两带 Pauli 模型下它化为绕数，Wilson–Dirac 模型在质量 $m = 1$ 时取值 $1$。

其余结构可概括如下。特殊酉群中每个元素都是某个无迹反厄米矩阵的指数，故 $op("SU")(N)$ 道路连通；酉矩阵的换位子满足 $norm(A B A^(-1) B^(-1) - I) <= sqrt(2) norm(A - I) norm(B - I)$。一般线性群的一步稳定化 $op("GL")_n (K) -> op("GL")_(n + 1) (K)$ 是闭嵌入，其像具有同伦扩张性质。对称矩阵束在正定度量 $B$ 下有 $B$-标准正交广义特征基，使 $A = B V op("diag")(d) V^T B$，并给出位移逆 $(A + c B)^(-1)$ 的谱公式与相应的斜投影。Paige–Saunders 广义奇异值分解同时对角化共享列维数的两个实矩阵。Grassmann 投影差的弦距离满足 $norm(X X^T - Y Y^T)_F^2 = 2 abs(p) - 2 norm(X^T Y)_F^2$，正定矩阵上的 Förstner–Moonen 距离在合同变换下不变，而二阶矩阵的数值域宽度恰等于其内切圆直径。
