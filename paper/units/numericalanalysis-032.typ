== 矩阵结构、预条件与低秩逼近

设 $bb(F)$ 为 $bb(R)$ 或 $bb(C)$。Householder 反射与 Givens 旋转给出满 QR 与薄 QR 分解、正对角薄 QR 的唯一性，以及酉上 Hessenberg 化和 Hermite 三对角化；相应的 LQ 分解、单位下三角分解与转置 LU 分解可由原地置换和两次三角扫描完成。Toeplitz 矩阵的逆保持中心对称，并可由第一列与最后一列的逆像经两个三角 Toeplitz 因子之差表示。Hankel 矩阵按列向量化后构成 $2n-1$ 维子空间，其结构矩阵 $S$ 满足 $S^T S$ 为反对角重数构成的对角阵，因而在实情形正定。

若按图 $G$ 的顶点集 $I_u$ 标定矩阵行列，且当 $d_G(u,v)>B$ 时 $i in I_u$、$j in I_v$ 的 $A_(i j)=0$，则称 $A$ 具有 $G$-带宽 $B$。对具有此类带宽的非奇异实矩阵 $X$，若
$ sigma_min norm(v) <= norm(X v) <= sigma_max norm(v), quad 0<sigma_min<=sigma_max, $
则图距离为 $d$ 的逆元满足
$ abs((X^(-1))_(j i)) <= frac(sigma_max, sigma_min^2) q^d, $
其中 $q in (0,1)$ 只依赖 $B$ 与 $frac(sigma_max,sigma_min)$，子块的 $ell^2$ 范数亦按同一几何因子衰减。若有序块划分的截断非对角块秩不超过 $alpha,beta$，则称矩阵为块 $(alpha,beta)$-半可分；此条件在求逆下保持，并可用生成元以 $O((alpha+beta+1)N)$ 的算术量完成两遍乘向量。多级 $cal(H)^2$ 矩阵 $D+U S V$ 的向下扫描精确计算稠密乘向量，Petrov–Galerkin 粗化保留结构；当 $U^T U=1$、$V V^T=1$ 时，粗算子直接吸收远场 $S$。

对正定权 $B,A$，定义能量算子范数
$ norm(M)_(B -> A) = norm(A^(1/2) M B^(-1/2))_2, $
它等于能量比 $frac(norm(M v)_A, norm(v)_B)$ 的上确界，具有跨中间度量的次乘性，且对 $A$-自伴矩阵等于谱半径。Hermite 矩阵的谱隙 $delta_i(mu)=min_(j != i) abs(mu-lambda_j)$ 控制近似特征向量：若 $theta$ 为 $v$ 与第 $i$ 个特征向量的夹角，则
$ delta_i(mu) norm(v) sin theta <= norm((T-mu I) v). $
由此得到不同特征对的近似特征向量自动正交，以及相对谱隙版本。

#theorem[虚拟空间引理][
设 $a$ 为实 Hilbert 空间 $H$ 上对称强制双线性形式，$b$ 为辅助空间 $H_D$ 上对称正定形式，$A,B$ 分别为它们的 Riesz 算子，$R:H_D -> H$ 有界，且 $T=R B^(-1) R^* A$。若存在 $c_T,c_R>=0$ 使
$ a(R u_D,R u_D) <= c_R b(u_D,u_D) $
对一切 $u_D$ 成立，且每个 $u in H$ 有分解 $u=R u_D$ 满足 $c_T b(u_D,u_D) <= a(u,u)$，则
$ c_T a(u,u) <= a(T u,u) <= c_R a(u,u). $
]

#proof[
令 $w=B^(-1)R^*A u$，则 $a(T u,u)=b(w,w)$。由连续性及 Cauchy–Schwarz 得
$a(T u,u) <= c_R a(u,u)$；再由稳定分解，
$a(u,u)=b(w,u_D) <= sqrt(b(w,w)b(u_D,u_D))$，两边平方即得下界。两边夹逼还表明广义特征值落在 $[c_T,c_R]$，对称化预条件算子的谱条件数不超过 $frac(c_R,c_T)$。
]

求解算法方面，Kaczmarz 步是到超平面 $a^T z=b$ 的欧氏正交投影；加权步与块步分别给出 $W^(-1)$ 度量下的正交投影，伪逆版本在相应 Gram 矩阵奇异时仍满足相容约束。Landweber 阻尼步
$ f -> (1-beta epsilon) f + beta T^H(g-T f) $
的不动点满足 $(T^H T+epsilon I)f=T^H g$，且当 $beta(norm(T^H T)+epsilon)<2$ 时由任意初值全局收敛到 Tikhonov 解。不完全 Cholesky 在包含对角的三角模式 $S$ 上寻找正对角下三角 $L$，使 $(L L^T)_(i j)=A_(i j)$ 于 $S$ 上成立；解若存在则唯一，存在性等价于递归无失效主元，并可由足够大的对角移位保证。对带状分裂 $A=T_m-E_m-F_m$，严格行对角占优使广义 Jacobi 与 $0<omega<=1$ 的广义 SOR 谱半径小于 $1$；若 $A$ 与 $T_m$ 均正定，则 $omega in (0,2)$ 时广义超松弛收敛。

#theorem[截断奇异值与 CUR 最优性][
设 $A$ 的奇异值为 $sigma_1>=sigma_2>=dots$。对任意秩不超过 $k$ 的 $B$，
$ norm(A-B)_F^2 >= sum_(j>k) sigma_j(A)^2, $
截断奇异值 $A_k$ 达到等号，且 $norm(A-A_k)_2=sigma_(k+1)$。又对任意列因子 $C$ 与行因子 $R$，中间矩阵 $U^(*)=C^(+) A R^(+)$ 使 $C U R$ 在 Frobenius 范数下最优；同时残差谱范数不超过分别用 $C$、$R$ 正交投影所得残差谱范数之和。
]

#proof[
奇异值分解把 $A$ 对角化，删去后 $n-k$ 个奇异方向即得下界及等号。对 CUR，正规方程 $C^H(A-C U R)R^H=0$ 恰好给出 $U=C^(+)A R^(+)$，余项按两个子空间正交分解便得到 Pythagorean 恒等式。谱界由三角不等式和正交投影不增谱范数推出。
]

插值分解选取骨架列 $J$ 与系数 $C$，使 $A approx A_J C$、$C$ 在 $J$ 上限制为单位阵且系数有界；给定骨架时 Moore–Penrose 最小二乘给出最佳系数。离散经验插值以最小指标确定性选主元，对列的非零缩放及换基不变，其投影的谱范数等于选择矩阵转置与正交基乘积之逆的谱范数，从而与 CUR 合并为可计算的谱误差界。广义 Nyström 近似 $(A X)(Y^H A X)^(+) (Y^H A)$ 在核矩阵与 $A$ 同秩时精确恢复 $A$。随机草图中，$A Omega$ 以概率一保持不超过原矩阵秩的注入性；$k+p$ 列 Gaussian 投影的余项平方 Frobenius 期望不超过 $(1+frac(k,p-1))$ 倍尾部能量，并有相应尾概率界。实对称矩阵的高斯迹估计以概率至少 $1-2e^(-u)$ 满足
$ abs(op("tr")_m(A)-op("tr")(A)) <= 2 norm(A)_F sqrt(frac(u,m))+2 norm(A)_2 frac(u,m), $
半正定情形还有相对误差界。最后，矩阵指数余项 $e^S-sum_(i<N)frac(S^i,i!)$ 的加权 Gram 尾和正半定，其截断误差由 $frac(e^(2 norm(S)) norm(S)^(2N),(N!)^2)$ 控制。
