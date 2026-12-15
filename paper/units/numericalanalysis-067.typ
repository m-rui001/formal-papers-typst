== 多变量下集插值、Leja 序列与弱 Marcinkiewicz–Zygmund 不等式

#definition[下集网格插值][设 $A subset bb(N)^d$ 为有限下集，即 $nu in A$ 且 $mu <= nu$ 逐坐标时必有 $mu in A$。给定坐标节点 $p_i(k)$，记 $P_A = lr(\{ (p_i(nu_i))_(i=1)^d | nu in A \})$，并令 $Pi_A$ 为指数多重集均在 $A$ 中的多项式空间。记 $J(a)$ 为矩形盒上的张量积插值，并定义
$ c_A(nu) = sum_(epsilon in lr(\{0,1\})^d) (-1)^(|epsilon|_1) 1_A(nu + epsilon). $]

#theorem[下集插值的组合表示与拟最优性][设各坐标节点两两不同。对任意 $f$，存在唯一的 $I_A f in Pi_A$ 在 $P_A$ 上等于 $f$，且
$ I_A = sum_(nu in A) c_A(nu) J(nu + 1). $
在立方体 $[-1,1]^d$ 上，令 $Lambda(P_A)=norm(I_A)_infinity$，则
$ Lambda(P_A) <= sum_(nu in A) abs(c_A(nu)) product_i L_i(nu_i + 1), $
其中 $L_i(a)$ 是第 $i$ 个坐标前 $a$ 个节点的一维前缀 Lebesgue 常数；对矩形盒等号成立为乘积。若 $E_A(f)$ 为 $Pi_A$ 中的最佳一致逼近误差，则
$ norm(f - I_A f)_infinity <= (1 + Lambda(P_A)) E_A(f). $]

#proof[关键是按逐坐标极大元作容斥。下集可分解为极大矩形盒的阶梯并，故 $I_A$ 可写成这些盒的交上的包含排除和；展开即得 $c_A$ 的表达式。矩形盒算子的范数按张量积分解为各一维 Lebesgue 常数的乘积，求和便给出组合界。唯一性来自盒插值在张量 Lagrange 基下的三角结构，而 Lebesgue 不等式由 $I_A$ 保持 $Pi_A$ 得到。]

下面讨论边界消失的多项式基。设 $a<b$，令 $beta_(a,b)(x)=(x-a)(b-x)$，并取
$ B_(j,m)^([a,b])(x)=beta_(a,b)(x) b_(m,j) lr((x-a)/(b-a)), quad 0 <= j <= m, $
其中 $b_(m,j)$ 是标准 Bernstein 基。这些函数在两端为零、在开区间严格为正，在 $a$ 处有 $j+1$ 重零点；它们的张成恰是次数不超过 $m+2$ 且在 $a,b$ 为零的多项式空间，维数为 $m+1$。记其质量矩阵与刚度矩阵为 $C,S$。

#theorem[修正 Bernstein 的变分性质][当 $a<b$ 时，$C$ 正定且可逆，并满足离散 Poincaré 不等式
$ v^T C v <= frac((b-a)^2, 4) v^T S v quad (v in bb(R)^(m+1)). $
因此 $alpha S + beta C$ 在 $alpha>0$ 且 $beta> -4 alpha/(b-a)^2$ 时正定。对 $u=theta_0+sum_(j=0)^m c_j B_(j,m)$，将 $-u''$ 对 $B_i$ 作检验时边界项消失，所得刚度项正是 $(S c)_i$，与平移 $theta_0$ 无关；故边界平移的 $L^2(a,b)$ Galerkin 投影由 $C c=r$ 唯一确定，并满足正交性与勾股恒等式。]

在复单位圆盘上，称满足 $z_0=1$ 且每步使 $product_(k<n) abs(z-z_k)$ 在闭单位圆盘上取最大值的序列为圆盘 Leja 序列。

#theorem[Leja 序列的二进制结构与 Joukowsky 转移][Leja 序列的节点多项式按二进制位分解为 $product_k (X^(2^k)-c_k)$，其中 $abs(c_k)=1$ 并满足进位关系；其前 $2^r$ 项恰为 $2^r$ 次单位根，后半块与前半块按共轭径向配对。对含 $1$ 与 $-1$ 的实节点集 $P subset [-1,1]$，其单位圆原像 $Z$ 满足 $|Z|=2|P|-2$，且 $P$ 上的实 Lebesgue 函数由 $Z$ 的圆盘 Lebesgue 常数控制。单位根节点的 Lebesgue 常数还满足 $U_(2^r) <= 4(r+1)$ 与 $U_(M N) <= U_M U_N$。]

最后转向弱 Marcinkiewicz–Zygmund 估计。设 $mu$ 为有限测度，$Phi={phi_j}$ 为 $L^2(mu)$ 正交规范族；对一个求积规则 $(w,x)$，记 Gram 矩阵
$ G = lr((sum_l w_l phi_j(x_l) phi_k(x_l)))_(j,k), $
并设其有序特征值为 $lambda_1 <= ... <= lambda_n$，令
$ eta^*(Phi) = max(abs(1-lambda_1), abs(1-lambda_n)). $

#theorem[弱 MZ 常数的谱刻画][在 $op("span") Phi$ 上，求积规则满足弱 MZ 界 $(A,B)$ 当且仅当 $A <= lambda_1$ 且 $lambda_n <= B$；满足相对误差常数 $eta$ 当且仅当 $eta^*(Phi) <= eta$。此外 $eta^*(Phi)$ 等于 $I-G$ 的欧氏算子范数，故正定性、欧氏条件数及这些最优常数在正交换基、正缩放推前与可逆仿射变换下不变；在 $Pi_n(bb(R)^d)$ 上还有完整的仿射与基不变性。若矩内积逐项趋于 $delta_(j k)$，则 $G -> I$、$eta^* -> 0$、条件数趋于 $1$；均匀分布与 Halton 序列给出相应的 QMC 稳定性。另一方面，实轴上的非负 $k$ 点规则在 $k <= n$ 时必有 $lambda_1=0$ 且 $eta^* >= 1$；$k$ 点高斯规则在 $n=k$ 时对角谱为 $(0,1,...,1)$，达到 $eta^*=1$，张量积情形只要某坐标 $k_r <= n$ 便出现同一屏障。]

利用上述谱刻画，离散最小二乘投影的 $L^2(mu)$ 误差可由 $sqrt(B/A)$ 或 $sqrt((1+eta)/(1-eta))$ 控制，精确性放松的超插值以及紧空间上的最佳一致逼近也纳入同一框架。
