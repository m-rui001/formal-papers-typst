== 广义 Wigner 矩阵的边缘局部律与上边缘夹逼

设 $(alpha_p)_(p in iota)$ 为一族可测空间，$(nu_p)_(p in iota)$ 为其上的概率测度族，$nu = product_(p in iota) nu_p$ 为乘积测度，$E$ 为实 Banach 空间。边缘分析从对部分坐标作条件积分的算子开始。

#definition[切片条件期望][对有限集 $S subset.eq iota$ 与函数 $f : product_p alpha_p -> E$，令
  $ E_S f (g) = integral f(g_1, g_2) dif (product_(p in S) nu_p)(g_1) , $
  其中 $g_1$、$g_2$ 分别是 $g$ 在 $S$ 上与 $S$ 外的坐标。该算子保持强可测性、非负性与线性性，满足塔性质
  $ integral E_S f (g) dif nu(g) = integral f(g) dif nu(g) $
  以及逐点范数界 $norm(E_S f (g)) <= E_S (norm(f))(g)$。若有限个可积因子 $u_1, ..., u_k$ 的坐标支撑两两不交，则其乘积可积，且
  $ integral u_1 ... u_k dif nu = product_(j=1)^k integral u_j dif nu . $]

#lemma[矩插值][设非负随机变量 $Z$ 满足 $Z <= B$ 几乎处处，并且
  $ integral Z^2 dif nu <= C r^2 , quad integral Z^4 dif nu <= C r^4 , quad C >= 1 , quad r, B >= 0 . $
  则对每个 $m in bb(N)$，
  $ integral Z^m dif nu <= C r^(op("min")(m, 4)) B^(m - op("min")(m, 4)) . $]

#proof[当 $m <= 4$ 时由四阶矩与 Hölder 不等式插值；当 $m >= 4$ 时由 $Z^m = Z^4 Z^(m-4) <= Z^4 B^(m-4)$ 直接得到。]

#proposition[二次型大偏差不等式][设 $x_a$ 为 $nu$ 下相互独立的实或复随机变量，其至多 $4q$ 阶矩由常数 $B$ 控制。对任意系数 $A_(a b)$ 与 $d_a$，
  $ integral norm(sum_(a != b) A_(a b) x_a x_b)^(2q) dif nu <= C_q (sum_(a != b) norm(A_(a b))^2)^q , $
  $ integral norm(sum_a d_a (x_a^2 - integral x_a^2 dif nu_a))^(2q) dif nu <= C'_q (sum_a norm(d_a)^2)^q , $
  其中常数只依赖 $q$ 与 $B$。同一方法还给出重标度后单行线性型 $sum_(k != i) b_k y_k$ 以及 Schur 二次涨落
  $ sum_(k, l != i) R_(k l) y_k y_l - N^(-1) sum_(k != i) R_(k k) $
  的同型 $2q$ 阶矩界。]

#proof[用恒等式
  $ 1_(a != b) = (4 / 2^(abs(iota))) sum_(S subset iota) 1_(a in S and b in.not S) $
  把非对角指标解耦成条件独立的两组坐标之和，对二进偶数阶 $2^r$ 的矩应用线性 Rosenthal 不等式并归纳，其余阶数由矩插值补足。再结合 Markov 不等式即得粗糙算子范数界 $nu(norm(H) > N) <= mu(2q) / N^q$。]

系综一侧先作分块稀疏截断：对角坐标的阈值为 $N^(-1/3 - delta)$，非对角坐标的阈值为 $N^(-1/6 - delta)$，其中 $delta = op("min")(epsilon, 1) / 64$。边缘 Green 函数的比较则基于 Taylor 型 Lindeberg 演算：平滑截断的边缘计数在初等 Hermite 扰动下的四阶与五阶展开给出一维比较界，三阶项用删去两个顶点的主子矩阵的 Schur 补恒等式解耦。坐标逐个替换时，乘积测度的单坐标与双坐标更新公式把这些界沿混合坐标族传递，从而把具有 $4 + epsilon$ 阶矩的广义 Wigner 系综与截断高斯模型比较，并保持沿整条路径一致的逐元素局部律尾界。

#theorem[边缘局部半圆律][设 $H$ 为满足标准矩条件的广义 Wigner 矩阵，$G(z) = (H - z I)^(-1)$，其中 $I$ 为单位矩阵；设
  $ M_B (z) = (B - (z + m_"sc"(z)) I)^(-1) $
  为由半圆 Stieltjes 变换 $m_"sc"$ 决定的确定性块对角预解式。对任意 $0 < gamma < 1$、$delta > 0$ 与 $D > 0$，存在 $N_0$，使得当 $N >= N_0$ 时，以至少 $1 - N^(-D)$ 的概率，对所有满足 $3/2 <= "Re" z$、$N^(-1+gamma) <= "Im" z <= 2$ 的 $z$ 及所有 $i, j$，
  $ norm(G_(i j)(z) - M_(i j)(z)) <= N^(-1/2 + delta) . $]

#proof[这是确定性的三区自举。远端区域由算子范数与 Frobenius 范数的粗糙界给出先验；中间区域用块 Schur 补的残差界与逐点条件大偏差界自改进；近端区域借助 Dobrushin 稳定性控制中心化对角涨落。沿步长为 $h$ 的下降网格 $op("max")(a, b - k h)$ 归纳后，用
  $ norm(m_"sc"(z_1) - m_"sc"(z_2)) <= norm(z_1 - z_2) / "Im" z_1 $
  把结论延拓到整个区域；随机部分来自支撑事件、行平方和事件与逐点大偏差事件的并界。]

#theorem[涨落平均][设 $Q$ 为固定的光滑函数，$T$ 为块顶点集，$Psi$ 为控制参数。则存在常数 $C_"good"$、$C_"bad"$，使得
  $ integral norm(N^(-1) sum_(i in.not T) Q_i ((G_(i i))^(-1)))^(2p) dif nu <= C_"good" Psi^(4p) + C_"bad" nu(Omega^c) . $]

#proof[沿逐顶点条件期望把 $(G_(i i))^(-1)$ 写成 Schur 公式并展开为因子树。若某个叶因子与一个孤立顶点独立，则该叶的积分为零；其余叶由截断边重数指数控制，再配合像集大小为 $s$ 的元组个数不超过 $M^M N^s$ 的计数即可。]

#theorem[上边缘的两侧 Poisson 夹逼][取支集在 $(1/3, 2/3)$ 内的光滑凸起函数，构造从 $1$ 过渡到 $0$ 的单调截断 $chi_r$ 以及乘积观测量 $product_(r < k) chi_r (v_r)$。对 Hermite 矩阵 $A$ 定义 Poisson 平滑计数
  $ N_eta (a, b) = pi^(-1) integral_a^b op("Im") op("Tr") (A - (y + i eta) I)^(-1) dif y , $
  它有精确的反正切表达式。对标准实对称 Wigner 系综、任意 $k$、阈值元组与衰减指数 $D$，存在一致的 $N_0$ 与常数 $C$，使得当 $N >= N_0$ 时，以至少 $1 - N^(-D)$ 的概率，前 $k$ 个最大特征值的位置被 $N_eta$ 的上、下两侧估计同时控制。]

#proof[先排除大实部：若某特征值 $lambda_i >= 4$，则
  $ 1 / (N eta) <= op("Im") (N^(-1) op("Tr") (H - (lambda_i + i eta) I)^(-1)) , $
  这与局部律给出的上界矛盾，因此在 $lambda_i < 4$ 的区域上工作。把光滑可观测量展开为预解式积分，用高斯比较与涨落平均控制其期望和方差，最后由 Markov 不等式与并界得到两侧夹逼。]
