== 紧算子与自伴算子的谱理论

设 $E$ 为复 Banach 空间，$T$ 为 $E$ 上的有界线性算子。对 $mu in bb(C)$，令 $N_k(mu) = ker((mu 1 - T)^k)$，称为 $T$ 在 $mu$ 处的第 $k$ 个迭代核。若有最小指标 $alpha$ 使 $N_alpha(mu) = N_(alpha+1)(mu)$，则称 $alpha$ 为升程，$N_alpha(mu)$ 为极大广义特征空间，其维数称为 $mu$ 的代数重数。若 $C$ 是复平面上不经过 $T$ 的谱的有限条闭曲线之并，则
$ P_C = (2 pi i)^(-1) integral.cont_(C) (z 1 - T)^(-1) dif z $
称为 $T$ 关于 $C$ 的 Riesz 投影。

#lemma[紧算子的 Riesz 投影][设 $T$ 为紧算子，$mu != 0$ 为其谱点，$C$ 为孤立 $mu$ 的谱圈。则 $P_C$ 的值域等于 $N_alpha(mu)$，其秩等于 $mu$ 的代数重数；$T$ 的 Banach 转置在 $mu$ 处有相同的升程与代数重数。]
#proof[紧算子的非零谱点都是孤立特征值，故迭代核在有限步内稳定；把预解式在 $C$ 内展开成 Laurent 级数，可见 $P_C$ 的值域恰由各阶广义特征向量张成。对偶结论由转置与原算子的迭代核之间的同构得到。]

紧自伴算子的谱分解是这一理论的核心。若 $T$ 为实 Hilbert 空间 $V$ 上紧、单射、非负且自伴的算子，则存在由 $T$ 的特征向量组成的正交归一 Hilbert 基 $(b_i)$，相应特征值 $lambda_i > 0$ 并趋于零。

#theorem[谱分解与 Parseval 恒等式][对每个 $u in V$，
$ u = sum_i lr(chevron.l u, b_i chevron.r) b_i, quad norm(T u)^2 = sum_i lambda_i^2 lr(chevron.l u, b_i chevron.r)^2. $
若 $A$ 是正定自伴的无界算子且有紧逆，则其特征值可排成严格递增并趋于 $+infinity$ 的序列 $(lambda_n)$，相应的正交谱投影 $P_n$ 两两正交，级数 $sum_n P_n x$ 无条件收敛于 $x$，且 $x in op("dom")(A)$ 当且仅当 $sum_n lambda_n^2 norm(P_n x)^2 < infinity$。]
#proof[由紧自伴算子的谱定理得到按特征空间分解的正交基；无界情形对紧逆算子作谱分解再取倒数。Parseval 恒等式与定义域的刻画由正交投影的勾股公式直接推出。]

以上述特征值为权可以定义与基无关的分数谱尺度 $V_T^s$：$u in V_T^s$ 当且仅当 $sum_i lambda_i^(-s) norm(P_i u)^2 < infinity$，其范数取该平方和的平方根；$V_T^1$ 恰为 $T$ 的正平方根的值域，$V_T^2$ 恰为 $T$ 的值域。若权函数有正下界，则相应的分数 Hilbert 尺度在 $p >= 0$ 时完备，并且随 $p$ 单调。

#definition[集体紧][设 $cal(F)$ 是 $E$ 到 $F$ 的一族有界线性算子。若并集 $union.big_(T in cal(F)) T(B)$ 全有界，其中 $B$ 为闭单位球，则称 $cal(F)$ 为集体紧的。]

#theorem[集体紧逼近的谱稳定性][设 $A_n$ 强收敛于 $A_0$，且 $lr(\{ A_n : n in bb(N) \}) union lr(\{ A_0 \})$ 集体紧。则对 $A_0$ 的预解集中的任一紧集 $K$，存在 $M > 0$，使得最终有 $K$ 包含于每个 $A_n$ 的预解集并且 $norm((z 1 - A_n)^(-1)) <= M$，预解式在 $K$ 上按强拓扑一致收敛。若开集 $U$ 包含 $sigma(A_0)$，则最终 $sigma(A_n) subset U$；沿任一谱圈 $C$，Riesz 投影强收敛，其值域维数最终不变，孤立非零谱点的代数重数守恒。]
#proof[集体紧性给出范数的一致有界性与乘积收敛，再由预解恒等式得到一致的预解式估计。谱的上半连续性与投影的收敛由 Riesz 积分在 $C$ 上一致收敛得到。]

#corollary[算子范数扰动的定量谱稳定性][若 $norm(A_n - A_0) -> 0$ 且 $A_0$ 紧，则 $sigma(A_n)$ 关于 Hausdorff 距离收敛于 $sigma(A_0)$，Gelfand 谱半径连续；若 $mu != 0$ 在 $A_0$ 处的升程为 $p$，则 $A_n$ 有谱点以 $O(norm(A_n - A_0)^(1/p))$ 的速率趋于 $mu$。对自伴算子还有 $d_H(sigma(S), sigma(T)) <= norm(S - T)$。]

#example[有限截面与 $ell^2$ 上的例子][在 $ell^2(bb(N))$ 上取 $T = 1 + op("diag")((n+1)^(-1))$。则 $T - 1$ 紧，$T$ 与每个有限截面 $T_n$ 都可逆且逆范数不超过 $1$，补角扩张 $(1 - P_n) + P_n T P_n$ 按算子范数收敛于 $T$。反之取 $T = 2 1$，则 $T - 1$ 不紧，截断误差恒不小于 $1$。]

其余方向可以概括如下。Courant–Fischer 变分特征值在二次型同时缩放、平移与相对扰动下分别按比例缩放、平移并连续；在对角基上它等于各 Rayleigh 商的最大值，加权 Ky Fan 原理则给出前若干个特征值的加权和对谱能量的极小刻画。有界开区域上 Dirichlet Laplace 算子的变分特征值与 $n^(2/d)$ 同阶。紧预解算子的有界自伴扰动族具有 Phillips 谱流，它与分割及截断的选取无关。此外，Banach 转置给出稠值域与剩余谱的对偶刻画，Gudder 逻辑序在正交投影上与 Loewner 序一致，Volterra 算子拟幂零而其代数核非平凡，谱位于右半平面的元素所生成的 Euler 乘积则按幂律衰减。
