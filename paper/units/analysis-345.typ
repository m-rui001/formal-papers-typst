== 正定核与再生核希尔伯特空间

设 $X$ 为集合，$K : X times X -> bb(C)$ 为函数。若对任意 $x_1, dots, x_n in X$ 与 $c_1, dots, c_n in bb(C)$ 都有 $sum_(i, j) c_i overline(c_j) K(x_i, x_j) >= 0$，则称 $K$ 为半正定核；若点两两不同且系数不全为零时该式严格为正，则称 $K$ 严格正定。设 $G$ 为交换群，称 $F : G -> bb(C)$ 差正定，如果 $(x, y) mapsto F(x - y)$ 半正定。半正定性有等价的实现刻画：$K$ 半正定，当且仅当存在内积空间 $H$ 与特征映射 $Phi : X -> H$ 使 $K(x, y) = chevron.l Phi(x), Phi(y) chevron.r$，也当且仅当 $K$ 是某个再生核希尔伯特空间的再生核。逐项取共轭、取实部以及沿非平凡滤子的逐点极限都保持半正定性。

#theorem[解析闭包][设 $K$ 半正定，$a_n >= 0$，且级数在每一点收敛，则 $S(x, y) = sum_(n >= 0) a_n K(x, y)^n$ 半正定。特别地，逐项取指数所得的核、$op("Re") K(x, x) < 1$ 时的预解核 $(1 - K(x, y))^(-1)$，以及差正定函数 $F$ 给出的 $x mapsto e^(t (F(x) - F(0)))$（$t >= 0$），均保持相应的正定性。]
#proof[对每个有限构型，$K$ 的逐项幂由 Hadamard 积的半正定性得到，非负系数的和与逐点极限亦保持半正定。]

在内积空间 $E$ 的单位球上，Drury--Arveson 核 $(x, y) mapsto (1 - chevron.l x, y chevron.r)^(-1)$ 半正定。系数非负这一条件不可削弱：$bb(R)$ 上的核 $(x, y) mapsto cos(x y)$ 不是半正定的。

#theorem[Aronszajn 成员与包含定理][设 $H$ 为再生核希尔伯特空间，再生核为 $K$。对 $c >= 0$ 与函数 $g : X -> bb(C)$，存在 $f in H$ 表示 $g$ 且 $norm(f) <= c$，当且仅当核 $c^2 K - G$ 半正定，其中 $G(x, y) = g(x) overline(g(y))$。对同一集合上的两个再生核希尔伯特空间，存在保持逐点取值且 $norm(T) <= c$ 的连续线性映射 $T : H_1 -> H_2$，当且仅当 $c^2 K_2 - K_1$ 半正定。]
#proof[取核向量 $k_x$ 并把 $g(x)$ 写成 $f$ 与 $k_x$ 的内积，判别即化为差核的半正定性；包含情形把 $H_1$ 嵌入由 $K_2$ 生成的商空间，再定出算子范数。]

由成员判别可得范数的变分公式：$norm(f)$ 是使 $c^2 K - G_f$ 半正定的最小 $c$。沿映射 $phi : Y -> X$ 的拉回空间是 $H$ 模去沿 $phi$ 消失的函数所成闭子空间，其再生核为 $K(phi(y_1), phi(y_2))$，限制空间是其特例，二者的范数都是延拓范数的下确界。若惩罚项 $Omega$ 在 $[0, infinity)$ 上单调不减，把 $f$ 正交投影到样本核向量张成的子空间不会增大 $L((f(x_i))) + Omega(norm(f))$；若 $Omega$ 严格递增，则每个全局极小点都落在该有限维子空间内，加性模型有逐坐标的版本。

再生核希尔伯特空间对和、乘子与张量积封闭：乘子空间的再生核是 $alpha(x) overline(alpha(y)) K(x, y)$，张量积空间的再生核是 $K_1(x_1, y_1) K_2(x_2, y_2)$，谱幂空间的再生核是 $sum_i mu_i^beta e_i(x) e_i(y)$，其范数都有相应的变分公式。Hadamard 积关于 Loewner 序单调，因此非负权的核叠加保持半正定，且逐项的 Loewner 比较可传递到叠加核上。

#theorem[Mercer 展开][设 $X$ 为紧度量空间，$mu$ 为有限的开正 Borel 测度，$K in C(X times X, bb(R))$ 为连续半正定核。则存在非负、递减、可和的序列 $(lambda_k)$ 与 $L^2(mu)$ 中的标准正交连续函数列 $(e_k)$，使 $K(x, y) = sum_(k >= 0) lambda_k e_k(x) e_k(y)$ 在 $X times X$ 上一致收敛，且 $sum_k lambda_k = integral_X K(x, x) dif mu(x)$。]
#proof[积分算子 $T_K$ 是正的迹类算子，取其正特征值与相应的连续特征函数；有限部分和的余核仍半正定，由此得到逐点 Bessel 界，再由 Dini 定理得一致收敛，迹恒等式来自对角线的积分。]

若把 $(lambda_k)$ 换成任意使迹饱和的连续正交特征族，则它与标准展开在重数意义下重合。在紧交换群上，实特征函数（自共轭特征以及共轭对的实部与虚部）给出 $L^2$ 的实标准正交基，平移不变核在这组基下对角化；紧区间与欧氏长方体是上述定理的特例。

#theorem[Schoenberg 定理][函数 $psi : G -> bb(C)$ 负定，当且仅当 $psi(0) >= 0$ 且对一切 $t >= 0$ 函数 $x mapsto e^(- t psi(x))$ 差正定。]
#proof[正向由核 $e^(- t psi(x - y))$ 的半正定性取 $t -> 0$ 的差商得到，反向则对 $t$ 作非负叠加。]

负定函数诱导半正定核 $(x, y) mapsto psi(x) + overline(psi(y)) - psi(x - y)$，并满足 Schilling 不等式 $norm(psi(x) + psi(y) - psi(x + y)) <= 2 sqrt(op("Re") psi(x)) sqrt(op("Re") psi(y))$。在单位球面上，$f(chevron.l xi, eta chevron.r)$ 半正定当且仅当 $f$ 的 Fourier--Gegenbauer 系数全非负，严格正定的情形由正系数无穷多及奇偶性条件刻画。平方距离指数核 $e^(- c norm(x - y)^2)$（$c > 0$）在任意实内积空间上严格正定，故任意有限个两两不同节点上的插值问题有唯一解。

应用方面，核均值嵌入给出最大均值偏差 $op("MMD")(P, Q) = norm(mu_P - mu_Q)$，并有 $abs(integral f dif P - integral f dif Q) <= norm(f) op("MMD")(P, Q)$；核称为特征的，如果它把零质量的有限符号测度映为非零元，在有限维平移不变情形这等价于谱测度有满支撑。正则化算子 $(T + lambda I)^(-1)$ 关于 $T$ 反向单调，核岭回归的解对样本扰动稳定；有效维数在有限维时等于 $op("tr")(T (T + lambda I)^(-1))$。核的 $L^2$ 包含算子及其伴随给出正的 Hilbert--Schmidt 紧积分算子；若再生核连续、对角一致有界且核截面在无穷远处消失，则再生核希尔伯特空间连续嵌入 $C_0(X)$。一维交核 $xi - abs(f(x) - f(y))$ 在 $xi$ 不小于 $f$ 值域半宽时半正定，其阈值是精确的。
