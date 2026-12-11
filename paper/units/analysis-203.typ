== 矩阵分解、微扰与稳定性

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$，把矩阵等同于欧氏空间（取标准内积）上的线性映射，记 $A^*$ 为共轭转置，$norm(A)$ 与 $norm(A)_F$ 分别为欧氏算子范数与 Frobenius 范数。矩阵乘法对应线性映射的复合；关于标准内积，$A^*$ 是 $A$ 的伴随，实矩阵时转置即伴随。Gram 矩阵的二次型满足 $lr(chevron.l x, L^* L x chevron.r) = norm(L x)^2$，并有 $norm(L^* L) = norm(L)^2$；于是 Gram 矩阵相同的两个矩阵在每一点处的作用范数相同。矩阵求逆在可逆点处 Fréchet 可微，导数为 $H mapsto - A^(-1) H A^(-1)$。

#theorem[半正定 Cholesky 分解][设 $M$ 为 $n$ 阶半正定矩阵。则存在上三角矩阵 $R$ 与下三角矩阵 $L$，二者对角元均非负，使
$ M = R^* R = L^* L ; $
实矩阵情形写作 $M = L^T L$。反之，具有这种分解的矩阵必半正定。]

#proof[沿有限线性序对 $M$ 的列向量作标准化的 Gram–Schmidt 展开，线性相关时余项为零向量，故展开在有限步内终止并给出三角因子。]

因子 $L$ 与 $M$ 同秩，$norm(L)^2 = norm(M)$，且 $det M = (product_i L_(i i))^2$。分解 $M mapsto L$ 在正定点处严格 Fréchet 可微：设 $L$ 为 $M$ 的下三角因子，则方向 $H$ 上的导数是满足 $L Y^T + Y L^T = H$ 的唯一下三角矩阵 $Y$，它由保留严格下三角部分并把对角元减半的算子显式解出。线段 $M + t (hat(M) - M)$ 在 $epsilon < 1$ 时全程正定，沿该线段对导数积分并用算子范数与 Frobenius 范数的混合次乘性估计上述 Sylvester 方程的解，即得下面的界。

#theorem[Cholesky 分解的前向扰动界][设 $M$ 正定，$hat(M)$ 实对称，令 $epsilon = norm(M^(-1)) norm(M - hat(M))_F$。若 $epsilon < 1$，则 $hat(M)$ 正定，且相应的下三角因子 $L, hat(L)$ 满足
$ norm(L - hat(L))_F <= frac(1, sqrt(2)) frac(sqrt(1 + epsilon), 1 - epsilon) norm(L) epsilon . $
特别地，当 $epsilon <= 1/5$ 时有线性界 $norm(L - hat(L))_F <= norm(L) epsilon$，且首项常数 $1/sqrt(2)$ 渐近最优。]


复合对称矩阵是对角元恒为 $a$、非对角元恒为 $b$ 的方阵 $A_(a,b) = (a - b) 1 + b J$。

#proposition[复合对称矩阵的行列式与投影][设指标集有限，基数 $d >= 2$。则 $det A_(a,b) = (a - b)^(d-1) (a + (d - 1) b)$；实矩阵 $A_(a,b)$ 正定当且仅当 $a - b > 0$ 且 $a + (d - 1) b > 0$。任意实矩阵 $B$ 在 Frobenius 范数下到复合对称矩阵的最近点存在且唯一，由对角元取平均、非对角元取平均给出；$B$ 正定时该投影仍正定。]


简并微扰理论处理 $F_0$ 的重特征值 $f_0$。记 $P$ 为到 $f_0$-特征子空间的投影，$Q = 1 - P$；约化预解式 $G$ 由 $G P = P G = 0$ 与 $G (f_0 1 - F_0) = Q$ 刻画，它若存在则唯一，并对可逆的合同变换等变。

#theorem[二阶简并微扰][设 $F_epsilon = F_0 + epsilon F_1 + epsilon^2 F_2$，$P F_0 = f_0 P$，并设 $F_epsilon v = f v$，其中 $P v_0 = v_0$，$P v_1 = 0$，$v = v_0 + epsilon v_1 + epsilon^2 v_2 + O(epsilon^3)$，$f = f_0 + epsilon f_1 + epsilon^2 f_2 + O(epsilon^3)$。则
$ P F_1 P v_0 = f_1 v_0 , quad P (F_1 G F_1 + F_2) P v_0 = f_2 v_0 , $
且 $v_1 = G (F_1 - f_1 1) v_0$。反之，满足这两个约化特征方程的 $v_0$ 可提升为 $O(epsilon^3)$ 近似特征向量。]

#proof[把特征方程分别投影到 $P$ 与 $Q$；用 $G$ 从 $Q$-方程解出 $Q v$ 并代回，得到精确的 Schur–Feshbach 主方程，再按 $epsilon$ 的幂比较系数。]

连续 Lyapunov 方程 $S X + X S = C$ 的可解性由系数矩阵的谱决定。在特征基下 $S X + X S$ 的特征值为 $lambda_i + lambda_j$，故当 $S$ 正定时该算子是线性同胚，方程对每个 $C$ 有唯一解 $X(S, C)$，且 $C$ 为 Hermitian 时解亦为 Hermitian。映射 $(S, C) mapsto X(S, C)$ 在正定点处实解析，其导数把 $(d S, d C)$ 送到 $S_0 Y + Y S_0 = "dC" - "dS" X_0 - X_0 "dS"$ 的唯一解，其中 $X_0 = X(S_0, C_0)$。若 $A$ 为 Hurwitz 稳定矩阵，则 $X mapsto A^T X + X A$ 可逆，$X A + A^T X = C$ 的唯一解由无穷可控 Gramian 表示。

实矩阵的奇异值分解与对称矩阵的子空间扰动是同一谱理论的两面。

#theorem[奇异值分解与 Davis–Kahan 定理][每个实矩阵都有有序正交奇异值分解 $A = U Sigma V^T$，其正奇异值的个数等于秩，首奇异值等于 $norm(A)$；奇异值关于 $norm(A - B)$ 是 1-Lipschitz 的。设 $S, tilde(S)$ 为实对称矩阵，$V$ 的列是 $S$ 的属于特征值区间 $[r, s]$ 的特征向量，$tilde(V)$ 为 $tilde(S)$ 的同维数标准正交列向量。若 $S$ 的其余特征值与 $[r, s]$ 相距至少 $delta > 0$，则
$ norm(sin Theta) <= frac(2 norm(S - tilde(S)), delta) , $
其中 $Theta$ 为两组列向量之间的典型角矩阵；单个特征向量时存在符号 $sigma in {1, -1}$，使相应向量之差的范数不超过 $2^(3/2) norm(S - tilde(S)) / delta$。]

#proof[由 Sylvester 区间界把残差 $S tilde(V) - tilde(V) tilde(Lambda)$ 分解到 $V$ 与其正交补，再用典型角与投影的谱范数恒等式；奇异值部分由极小极大原理得到。]

其余结构可概括如下。合同变换保持 Hermitian 矩阵的惯性指数，Ostrowski 定理把 $S B S^*$ 的各阶特征值夹在 $S$ 的极端奇异值的平方之间；同时合同对角化可把一对正定矩阵化为单位阵与对角阵。行列式在半正定锥上超模：若 $Q <= P$ 且 $B$ 半正定，则 $det P + det (Q + B) <= det (P + B) + det Q$，由此得到 Lin 的四矩阵不等式；$M mapsto log op("Re") det M$ 在复正定矩阵上是凹的且 Loewner 单调，其导数为 $H mapsto op("Re") op("tr")(M^(-1) H)$。行循环矩阵被离散 Fourier 酉矩阵对角化，正半定循环矩阵的平方根仍是循环矩阵，Toeplitz 与循环矩阵的对数行列式之差由带宽与符号上下界控制。存在正对角矩阵 $D$ 使 $-(A^T D + D A)$ 正定的矩阵是 Hurwitz 稳定的。密度矩阵集合是紧凸集，其极点恰为秩一投影。若 $m times n$ 矩阵满足阶 $2k$、常数 $delta < 1$ 的限制等距性质，则 $m >= 2 c_delta k log(n / (2k))$，其中 $c_delta = 0.18 / log(sqrt((1 + delta) / (1 - delta)) + 1)$。
