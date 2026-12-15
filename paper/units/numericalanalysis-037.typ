== 矩阵补全、投影约化与最小二乘后向误差

设 $I$ 为指标集，$cal(V)$ 为答案集。确定性自适应查询树或终止并输出，或询问指标 $i in I$，按答案 $v in cal(V)$ 进入相应子树。

#definition[自适应查询树][沿输入 $x:I -> cal(V)$ 执行时记录查询次数与已观察指标集。两个输入若在已观察指标上相同，则输出、观察集与查询次数均相同；观察指标数不超过查询次数。树可依次复合、沿指标映射拉回、按固定指标列非自适应查询，亦可顺序执行有限状态转移；累计查询数由各步预算之和控制。]

#theorem[顺序乘积测度与停止界][设独立坐标样本顺序驱动状态 $S_0, dots, S_N$。若非负势函数 $Phi$ 满足每步条件期望不增，则 $bb(E) Phi(S_N) <= Phi(S_0)$。若失败吸收，且每一步每个存活状态的失败概率不超过 $p_j$，则终止失败概率不超过 $sum_(j=0)^(N-1) p_j$；秩预算停止界是其特例。]

设 $U$ 为欧氏空间 $bb(R)^I$ 的 $r$ 维子空间，$n=|I|$，$P_U$ 为其正交投影。定义子空间相干性
$ mu(U)=frac(n,r) op("max")_i norm(P_U e_i)_2^2, $
并在 $U=0$ 时约定 $mu(U)=0$。

#theorem[子空间相干性与列主元 QR][迹恒等式 $sum_i norm(P_U e_i)_2^2=r$ 给出 $1<=mu(U)<=n/r$，且单位向量 $y in U$ 满足 $abs(y_i)^2<=mu(U)r/n$。若 $Q$ 列正交，其杠杆分等于投影范数平方。Khatri–Rao 乘积在一整环上：若 $A$ 每列非零且 $B$ 单射，则乘积单射；若 $A,B$ 均单射，则乘积单射。每一步选取剩余列范数最大的贪心列主元 QR 给出 $M Pi=Q R$，其中 $R$ 为上梯形并按列范数递减，可选取前 $p$ 行保持列满秩。]

对有限矩阵令 $norm(A)_1=op("max")_j sum_i abs(a_(i j))$。它与向量的一范数相配，满足次乘性、幂界 $norm(A^k)_1<=norm(A)_1^k$ 与作用界，并给出范数环与范数代数结构；于是矩阵指数满足 $norm(op("exp") A)_1<=op("exp") norm(A)_1$，且当 $norm(A-I)_1<1$ 时矩阵对数级数绝对收敛。分块行或分块列的谱算子范数不超过各块谱范数平方和的开方。

设 $P(lambda)=sum_(k=0)^d lambda^k P_k$ 为 $d$ 次矩阵多项式，$(op("rev")P)_k=P_(d-k)$。若 $d n$ 阶线性束经单模多项式矩阵左右等价于 $op("diag")(P(lambda),I,dots,I)$，则称其为线性化；当反向束同时线性化 $op("rev")P$ 时称强线性化。

#theorem[强线性化与友矩阵稳定性][第一 Frobenius 友矩阵束对任意 $d>=1$ 的矩阵多项式都是强线性化，其核向量由多项式在相应点的取值与幂次块刻画。标量友矩阵的特征多项式为相应伴随多项式，故谱位于开单位圆盘时其幂按几何速度衰减且算子范数可和。对 $lambda^m-sum c_k lambda^k$（$c_k>=0$），所有复根位于开圆盘当且仅当 $1-sum c_k>0$；和等于 $1$ 时根在闭圆盘。四块友矩阵在 $abs(zeta)<=1$ 且标量伴随多项式谱位于开圆盘时幂有界；若 $sum d_k=1$ 且 $sum b_k!=0$，则出现线性增长。]

设 $V$ 为列满秩复框架，$S_V=V^H V$，$H_V=V^H H V$，$P_V=V S_V^(-1)V^H$，$Q_V=I-P_V$，$G=S_V^(-1)H_V$。对约化状态 $c$ 与候选速度 $u$，令 $cal(R)(u,c)=norm(V u + i H V c)_2^2$。

#theorem[McLachlan 变分原理][残差有正交分解
$ cal(R)(u,c)=norm(Q_V H V c)_2^2+norm(V(u+i G c))_2^2. $
因此 $u=-i G c$ 是唯一全局极小元；全局极小、投影法方程、Galerkin 方程与约化方程 $i S_V c'=H_V c$ 四者等价。若 $H$ 为 Hermite 矩阵，则沿该方程 Gram 型 $c^H S_V c$ 守恒；在 $H$-不变子空间上约化流精确。]

对满足 $i Psi_m'=P_V H Psi_m$、$Psi_m(0)=P_V Psi_0$ 的轨迹，有后验误差界
$ norm(op("exp")(-i t H)Psi_0-Psi_m(t))_2 <= norm(Q_V Psi_0)_2 + integral_0^t norm(Q_V H Psi_m(s))_2 dif s. $
此外，正定 $S$ 的传播子范数受 $sqrt(kappa_2(S))$ 控制；当 $norm(S^(-1) Delta S)<1$ 时左预条件 Neumann 界给出扰动稳定性；谱截断 $lambda |-> op("max")(lambda,tau)$ 可使逆范数不超过 $tau^(-1)$。

设 $A in bb(R)^(m times n)$，$B,X$ 维数相配，$R=B-A X$，$theta>0$，$tau=theta^(-1)$。相容扰动矩阵由 $R$ 乘以分块矩阵 $mat(delim: "[", X; -tau I)$ 的 Moore–Penrose 广义逆给出，它使满足 $(A+E)X=B+tau F$ 的扰动范数最小。最小二乘后向误差 $eta_theta$ 定义为满足正规方程 $(A+E)^T(A+E)X=(A+E)^T(B+F)$ 的扰动 $(E,F)$ 之 Frobenius 范数下确界，$theta=infinity$ 时令 $F=0$。记二元后向误差
$ mu(A,R)=sqrt(op("inf")_Y norm(Y Y^dagger A)_F^2+norm((I-Y Y^dagger)R)_F^2), $
并令 $nu(A,r)$ 为 Rayleigh 商上确界
$ nu(A,r)=op("sup")_(norm(p)_2=1) frac(abs(p^T A^T r),sqrt(norm(A p)_2^2+norm(r)_2^2)), $
多右端项时在右端正交基下取平方和。

#theorem[最小二乘后向误差的谱刻画与估计][当 $0<theta<infinity$ 时 $eta_theta=mu(A,R_tau)$；$theta=infinity$ 时以相应一致扰动矩阵替换，在值域条件或 $X$ 列满秩下同样成立。二元后向误差满足
$ mu(A,R)^2=norm(R)_F^2+sum_i op("min")(lambda_i(A A^T-R R^T),0), $
并由 $A A^T-R R^T$ 的负特征空间正交投影达到；且 $mu(A,R)=mu(R,A)$，$mu(A,R)<=norm(R)_F$，并在补零行与列满秩增广下连续。Karlson–Waldén 估计满足 $nu(A,R)<=mu(A,R)<=sqrt(2) nu(A,R)$，单右端项同理。]

若 $S$ 是 $A$ 的 $eta$ 子空间嵌入，即 $0<=eta<1$ 且 $(1-eta)norm(A p)_2<=norm(S A p)_2<=(1+eta)norm(A p)_2$，则草图估计 $nu_S$ 满足
$ frac(nu(A,r),1+eta)<=nu_S(A,r)<=frac(nu(A,r),1-eta). $
