== 矩阵分析专题：块奇异值、块圆盘与各向同性矩阵函数

设 $E$ 为有限维复内积空间。记 $sigma_0(M) >= sigma_1(M) >= dots$ 为算子 $M$ 的奇异值，$K_k(M) = sum_(j<k) sigma_j(M)$ 为第 $k$ 个 Ky Fan 和，$prec_w$ 表示弱优超。若实对称矩阵 $A = U "diag"(d) U^T$，而 $f$ 是坐标置换等变的元组映射，则定义谱提升 $Phi_f(A) = U "diag"(f(d)) U^T$；它与特征基的选取无关，并给出正交等变的矩阵映射。对分块矩阵 $A$，以 $A_(i j)$ 记其第 $(i,j)$ 块，并记最小模 $m(M) = norm(M^(-1))^(-1)$，它等于 $M$ 的最小奇异值。

#theorem[Ando 弱优超不等式][设 $S_1, dots, S_m$ 为正算子，$alpha_1, dots, alpha_m$ 为复标量。则
$ sigma(sum_l alpha_l S_l) prec_w sigma(sum_l abs(alpha_l) S_l) $，
特别地 $K_k(sum_l alpha_l S_l) <= K_k(sum_l abs(alpha_l) S_l)$。若这些正算子两两交换，则逐点有 $sigma_j(sum_l alpha_l S_l) <= sigma_j(sum_l abs(alpha_l) S_l)$。]

#proof[借助 Hermitian 膨胀把复组合化为自伴情形，再对 Ky Fan 和使用凸性；交换情形由联合谱分解逐点比较得到。]

逐点控制一般不成立：取 $S = mat(delim: "(", 1, 0; 0, 0)$ 与 $T = mat(delim: "(", 1, 1; 1, 1)$，则 $sigma_1(S+T) < sigma_1(S+i T)$，而最大奇异值与迹范数的不等式仍然成立。

#theorem[块奇异值不等式][设分块矩阵 $M = mat(delim: "(", A, C^*; C, B)$ 半正定。则对每个 $j$，
$ sigma_j(C) <= sigma_j(A plus.o B) $，且
$ 2 sigma_j(C) <= sigma_j(M) <= 2 sigma_j(A plus.o B) $；
Ky Fan 和与酉不变半范数有相应的形式。若 $X$ 自伴且 $-Y <= X <= Y$，则 $sigma_j(X) <= sigma_(floor(j/2))(Y)$。]

#proof[用 $J$-共轭把分块正性化为 Hermitian 膨胀与分块对角矩阵之间的 Loewner 链，再比较奇异值；Hermitian 膨胀使每个奇异值重复两次，由此得到指标的折半。]

转向谱的定位。令 $R_i(A) = sum_(j != i) norm(A_(i j))$，$delta_i(A) = m(A_(i i)) - R_i(A)$。

#theorem[Feingold–Varga 块圆盘定理][设 $G_i(A) = lr(\{ mu | m(A_(i i) - mu I) <= R_i(A) \})$。则 $A$ 的每个特征值都属于 $union.big_i G_i(A)$；当 $A_(i i)$ 为 Hermitian 时，$G_i(A)$ 是以 $A_(i i)$ 的特征值为圆心的闭圆盘之并。若 $delta = inf_i delta_i(A) > 0$，则 $A$ 可逆且 $norm(A^(-1)) <= delta^(-1)$；若列向余量 $delta_c$ 也为正，则 $norm(A^(-1)) <= (delta delta_c)^(-1/2)$。]

#proof[最小模的强制性给出分块向量在混合范数下的估计，对特征向量取范数最大的块即得圆盘包含；可逆性与逆的范数界由同一估计的 Neumann 级数论证得到。]

对带状块 Toeplitz 矩阵，相应的界与矩阵的阶无关。

设 $b$ 为 $[-pi, pi]^2$ 上的连续符号，$T_(N_1, N_2)(b)$ 为由 $b$ 的 Fourier 系数生成的二维块 Toeplitz–Toeplitz 块矩阵。实值符号给出实对称矩阵，可分离符号的矩阵分解为两个一维 Toeplitz 矩阵的 Kronecker 积。

#theorem[符号矩阵的二次型与谱包络][对任意向量 $w$，令 $P_w(theta_1, theta_2) = sum_j w_j e^(i(j_1 theta_1 + j_2 theta_2))$。则
$ w^* T_(N_1, N_2)(b) w = (4 pi^2)^(-1) integral_(-pi)^pi integral_(-pi)^pi b(theta_1, theta_2) abs(P_w(theta_1, theta_2))^2 dif theta_2 dif theta_1 $。
特别地，若实符号满足 $c <= f <= C$，则 $c <= lambda_"min"$ 且 $lambda_"max" <= C$；若 $f >= 0$，则矩阵半正定，若 $f$ 至少在一点严格为正，则矩阵正定。]

#proof[把二次型展开并交换求和与积分，再用 Parseval 恒等式；谱包络由 Rayleigh 商与符号的逐点比较得到。]

例如符号 $2 - cos theta_1 - cos theta_2$ 生成正定的离散 Laplace 矩阵。

设 $M$ 为复矩阵，$phi$ 在 $M$ 的谱的某开邻域上全纯。由 Riesz–Dunford 积分定义的 $phi(M)$ 与邻域的选取无关，在多项式上与代入一致，并满足谱映射定理、复合定理与相似等变性。

#theorem[主平方根][设 $A$ 的谱位于去掉负实轴的平面上。则 $A^(1/2)$ 是唯一满足 $X^2 = A$ 且特征值均在开右半平面的平方根；若 $norm(Y) < 1$，则
$ (1 - Y)^(1/2) = sum_(j >= 0) binom(1/2, j) (-Y)^j $，
并且 $norm((1-Y)^(1/2)) <= 2 - sqrt(1 - norm(Y))$，$sqrt(norm(A)) <= norm(A^(1/2))$。]

#proof[唯一性由全纯函数演算的谱映射定理得到；级数展开来自标量二项级数在单位圆盘上的一致收敛，范数界由系数绝对值之和给出。]

最后考虑各向同性矩阵函数。

#theorem[各向同性矩阵函数的表示与单调性][设 $Phi$ 是定义在谱落入 $S subset bb(R)$ 的实对称矩阵上的正交等变映射。则存在置换等变的元组映射 $f$ 使 $Phi = Phi_f$；若 $Phi$ 仅特殊正交等变而维数不低于 $3$，结论仍成立。三维时 $Phi(A) = gamma_0 I + gamma_1 A + gamma_2 A^2$，系数是三个主不变量的函数。若 $S$ 开且凸、$f$ 在 $S^n$ 上为 $C^1$，则 $Phi_f$ 在相应谱域上为 $C^1$，其 Fréchet 导数由 Daleckii–Krein 差商公式给出；$Phi_f$ 矩阵单调当且仅当 $f$ 向量单调，强单调亦然。]

#proof[同轴性表明等变映射把对角矩阵映为对角矩阵，置换等变性给出谱提升表示；导数公式由差商矩阵的对称化得到，单调性的等价性即 Birkhoff 论证。]

维数 $2$ 时该表示失效：存在保持对称性的特殊正交等变映射不把对角矩阵映为对角矩阵。类似地，归一化正半定核的样本 Gram 矩阵半正定，其归一化核矩阵的迹为 $1$；对数 Vendi 得分等于经验核协方差矩阵的 von Neumann 熵，取值介于 $1$ 与样本量之间。
