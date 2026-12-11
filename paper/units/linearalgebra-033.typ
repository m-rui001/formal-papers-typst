== 矩阵分解、偏转置与拉普拉斯谱理论

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$。对 $m times n$ 矩阵 $A$，以
$ sigma_0(A) >= sigma_1(A) >= dots.c >= sigma_(min(m,n)-1)(A) $
表示按非增次序排列的奇异值。存在酉矩阵 $U,V$，使 $A=U D V^H$，其中 $D$ 为以这些奇异值为对角元的矩形对角矩阵；有序奇异值由分解唯一确定。最大奇异值、奇异值之和及
$ (sum_k sigma_k(A)^p)^(1/p) $
分别定义谱范数、迹范数和 Schatten $p$-范数，$p=2$ 时即为 Frobenius 范数。保留前 $r$ 个奇异值的截断分解记作 $A_r$。

#theorem[奇异值扰动与最佳低秩逼近][
若相关指标有定义，则 Weyl 与 Ky Fan 不等式分别给出
$ sigma_(i+j)(A+B) <= sigma_i(A)+sigma_j(B) $，$ sigma_(i+j)(A B) <= sigma_i(A)sigma_j(B) $。
此外，
$ abs(sigma_k(A)-sigma_k(B)) <= norm(A-B)_("op") $，
$ sum_k (sigma_k(A)-sigma_k(B))^2 <= norm(A-B)_F^2 $，
且
$ abs(op("tr")(A^H B)) <= sum_k sigma_k(A)sigma_k(B) $。
在秩不超过 $r$ 的矩阵中，$A_r$ 同时使谱范数误差和平方 Frobenius 误差达到最小；前者的最小值为首个被舍弃的奇异值，后者的最小值为被舍弃奇异值的平方和。
]
#proof[
Courant–Fischer 极小极大刻画给出 Weyl、Ky Fan 及 Lipschitz 型估计，酉不变性与迹对偶性给出 von Neumann 和 Mirsky 不等式。截断分解与尾部奇异值所张成的空间正交，因而直接给出两种范数下的最佳逼近。
]

对子空间 $U,V$，以 $norm(P_U(1-P_V))_("op")$ 定义其 $sin Theta$ 距离；Sylvester 谱间隙估计结合 Hermitian 扩张给出 Davis–Kahan 与 Wedin 型子空间扰动界。

在阵列模型中，中心化均匀线阵的导向向量为
$ a_N(u)_n=N^(-1/2)e^(i pi (n-(N-1)/2)u) $。
几何多径矩阵写成
$ H=sum_k g_k a_(N_r)(u_(r,k))a_(N_t)(u_(t,k))^H $，
而单条路径可由增益的实部、虚部及两个有效角 $psi_r,psi_t$ 表示，其中空间坐标满足 $u=sin psi$。方向网格上的原子 $D_(i j)$ 给出匹配滤波证据
$ C_(i j)=op("tr")(D_(i j)^H H) $；接收、发射导数字典和一维匹配滤波足迹分别由逐项求导与相应内积得到。

设 $E,A$ 为 $n$ 阶矩阵，$B,C$ 为输入、输出矩阵，并定义传递函数
$ H(s)=C(s E-A)^(-1)B $。若
$ S^H E T=I $，$ S^H A T=op("diag")(Lambda) $，
则称 $(E,A)$ 被 $S,T$ 双正交对角化。

#theorem[矩阵束的极点—留数展开][
令 $c_k$ 为 $C T$ 的第 $k$ 列，$r_k$ 为 $S^H B$ 的第 $k$ 行。只要 $s$ 避开所有 $Lambda_k$，便有
$ H(s)=sum_k (s-Lambda_k)^(-1)c_k r_k $，
其中 $c_k r_k$ 表示秩一外积。若仿射束满足
$ S^H A_2T=I $，$ S^H A_1T=op("diag")(-Lambda) $，
则 $C(A_1+p A_2)^(-1)B$ 具有同一展开，极点仍为 $Lambda_k$。
]
#proof[
双正交关系把 $s E-A$ 化为 $T^(-1)(s I-op("diag")(Lambda))S^H$，故其逆可逐项分解。仿射情形只需将 $s I-op("diag")(Lambda)$ 换成 $p I-op("diag")(Lambda)$。
]

在正则点有
$ H'(s)=-C(s E-A)^(-1)E(s E-A)^(-1)B $。
低秩参数化 $A+p U V$ 满足
$ (A+p U V)^(-1)=A^(-1)-A^(-1)U(I+p V A^(-1)U)^(-1)V A^(-1) $；
若 $V A^(-1)U$ 可对角化为非零特征值 $d_i$，则相应传递函数具有常数直通项和极点 $-(d_i)^(-1)$。双正交分解下，Hurwitz、Schur 与余 Schur 稳定性分别等价于 $op("Re")(Lambda_k)<0$、$norm(Lambda_k)<1$ 与 $norm(Lambda_k)>1$；Hurwitz 束构成开集，并满足闭右半平面上的统一预解式衰减界。

对二分矩阵 $A$，左偏转置由
$ (A^tau)_(p,q)=A_((q_1,p_2),(p_1,q_2)) $
定义，右偏转置则逐块转置；二者均为对合线性等价。若 $A$ 与 $A^tau$ 均半正定，则称 $A$ 具有正偏转置。二分实排矩阵的秩称为二分 Schmidt 秩，它在右偏转置及可逆局部变换下保持不变。

对线性映射 $Phi:M_n(K) arrow.r M_k(K)$，$m$ 重块放大保持半正定性称为 $m$-正性，对所有 $m$ 成立时称为完全正性；对偏转置后的块放大作同样定义得到余正性。令 $J(Phi)$ 为 $Phi$ 作用于未归一化最大纠缠矩阵所得的 Choi 矩阵，则 Choi 判据断言：$Phi$ 完全正当且仅当 $J(Phi)$ 半正定；$Phi$ 完全 PPT 当且仅当 $J(Phi)$ 具有正偏转置。映射 $X arrow.r X+op("tr")(X)I$ 完全 PPT，而 $X arrow.r op("tr")(X)I-X$ 完全余正定、$1$-正但非 $2$-正。PPT 矩阵还满足右偏迹的秩不超过原矩阵的秩。最大纠缠矩阵本身半正定，但其偏转置不正，故半正定性不能推出正偏转置。

实方阵 $L$ 称为拉普拉斯矩阵，是指其非对角元非正且每行之和为零；相应有向图在 $L_(i j)<0$ 时含有弧 $i arrow.r j$。复方阵 $A$ 的幂收敛，当且仅当其特征值均位于闭单位圆、单位圆上的特征值只能是 $1$，并且
$ op("rank")((I-A)^2)=op("rank")(I-A) $；此时
$ A^infinity=I-(I-A)(I-A)^\# $。

#theorem[拉普拉斯谱、零空间与扇形定理][
设 $L$ 为 $n$ 阶实拉普拉斯矩阵，$Gamma$ 为其有向图。则存在 $alpha>0$ 及对角元严格为正的行随机矩阵 $P$，使 $L=alpha(I-P)$；$L$ 是奇异 $M$-矩阵，非零特征值的实部严格为正，且
$ op("rank")(L^2)=op("rank")(L) $，故零特征值半单。右核向量在每个汇强连通分量上常值，限制到这些分量给出
$ op("ker")L tilde.eq bb(R)^S $，其中 $S$ 为汇强连通分量集合。若 $d(Gamma)$ 表示入森林维数，则
$ op("dim")op("ker")L=d(Gamma) $，$ op("rank")(L)=n-d(Gamma) $，且零的代数重数也是 $d(Gamma)$。当 $n>=2$ 时，每个特征值 $mu$ 满足
$ abs(op("Im")(mu))sin(pi/n) <= op("Re")(mu)cos(pi/n) $，
等价地，$abs(op("arg")(mu))<=pi/2-pi/n$。
]
#proof[
分解 $L=alpha(I-P)$ 将问题化为行随机矩阵；正对角排除非平凡的单位圆特征值，而秩恒等式给出指标一，从而得到半单性。图上的离散极大值原理给出汇分量同构，森林展开给出入森林维数。扇形估计选取围绕原点的极小凸包多边形；在余弦非负且角度和为 $k d e l t a$ 时，切线不等式
$ cos x <= cos delta-sin delta(x-delta) $
及乘积界
$ product_r cos x_r <= (cos delta)^k $
给出所需估计，等号刚性迫使各角度均为 $delta$。行随机版本由 $L=alpha(I-P)$ 得到。
]

作为推论，实 $M$-矩阵的特征值实部非负，并满足同一辐角界；块不可约拉普拉斯矩阵中的等号情形由上述乘积刚性归结为正多边形构型。
