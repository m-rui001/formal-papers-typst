== 矩阵铅笔、扰动理论与伪逆

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$，$n$ 为有限指标集；矩阵均为 $n times n$ 矩阵，$A^H$ 表示共轭转置，$norm(dot)$ 与 $norm(dot)_F$ 分别为欧氏算子范数与 Frobenius 范数，$rho$ 为谱半径。

#definition[粒子-空穴矩阵][对 $A,B$，令 $H(A,B)=mat(delim: "(", A, B; overline(B), overline(A))$，$Sigma=mat(delim: "(", 1, 0; 0, -1)$，其中 $overline(B)$ 为逐元素共轭。$H(A,B)$ 为厄米矩阵当且仅当 $A$ 厄米且 $B$ 对称。]

#definition[谱正部分与谱伪行列式][对厄米矩阵 $A$，令 $A_+=f_+(A)$，其中 $f_+(t)=max(t,0)$；并令 $op("det")^*(A)$ 为 $A$ 的非零特征值（计重数）之积，空积取 $1$。]

#theorem[Casida 约化与伪酉对角化][设 $A,B$ 为实对称矩阵，$S=frac(1,sqrt(2))mat(delim: "(", 1, 1; 1, -1)$。则 $S^top H(A,B)S=mat(delim: "(", A+B, 0; 0, A-B)$，故 $H(A,B)$ 正定当且仅当 $A+B$ 与 $A-B$ 均正定。此时存在 $X,Y$ 与严格正的 $omega_1,dots,omega_n$，使配对矩阵 $U=mat(delim: "(", X, Y; Y, X)$ 在 $Sigma$-正交意义下将 $H(A,B)$ 对角化；铅笔 $H(A,B)-z Sigma$ 在 $z != plus.minus omega_i$ 时可逆，其预解式经 $U$ 分解。]

#proof[第一式由分块乘法直接得到；其余由正定矩阵的谱定理与 Sylvester 惯性定理推出。]

#theorem[铅笔正性的谱半径判据][设 $A$ 正定、$B$ 半正定。则 $A-B$ 半正定当且仅当 $rho(A^{-1}B)<=1$，$A-B$ 正定当且仅当 $rho(A^{-1}B)<1$；两者分别等价于 $norm(A^{-1/2}B A^{-1/2})<=1$ 与 $<1$。若只设 $B$ 厄米，则 $A-B$ 与 $A+B$ 同时半正定当且仅当 $rho(A^{-1}B)<=1$。]

#proof[令 $K=A^{-1/2}B A^{-1/2}$，则 $A-B=A^{1/2} (1-K)A^{1/2}$，而 $A^{-1}B$ 与 $K$ 相似；厄米矩阵 $1-K$ 半正定当且仅当 $K$ 的特征值均不超过 $1$。]

更一般地，对可逆 $S$ 与厄米 $A$，$S^H A S$ 的第 $i$ 个特征值形如 $theta lambda_i(A)$，其中 $lambda_"min"(S S^H)<=theta<=lambda_"max"(S S^H)$；特征值非正时两端互换。由此得到对称化铅笔 $Q^{-1/2}P Q^{-1/2}$ 在 $0<=P<=Q$ 时特征值落在 $[0,1]$ 内等变体。对实对称铅笔 $(A,B)$，若 $B$ 正定，则广义 Rayleigh 商 $frac(v^top A v, v^top B v)$ 的下确界可达，称为最小广义特征值，并对合同变换不变。

#theorem[特征值与极因子的扰动界][设 $A=V D V^{-1}$，$D$ 为对角矩阵。则 $A+E$ 的每个特征值 $mu$ 满足 $min_i abs(mu-d_i)<=norm(V)norm(V^{-1})norm(E)$。若 $A$ 可逆，则使 $A+E$ 奇异的秩一扰动的最小算子范数恰为 $norm(A^{-1})^{-1}$。设 $B_i=U_i H_i$ 为列酉的极分解，$H_i$ 半正定，则 $norm(U_1-U_2)<=frac(2, sigma_"min"(B_1)+sigma_"min"(B_2)) norm(B_1-B_2)$。]

#proof[前两式由 $V^{-1}(A+E)V=D+V^{-1}E V$ 与秩一扰动的显式构造得到；末式由缺陷 $U_2^H U_1-1$ 所满足的 Sylvester 方程及正定部分的强制性得到。]

厄米铅笔 $H_0+t F$ 的排序特征值关于 $t$ 以 $norm(F)$ 为常数 Lipschitz 连续；单特征值处可微，导数为 $chevron.l u, F u chevron.r$，其中 $u$ 为单位特征向量，重特征值处有无条件的右 Dini 斜率界与积分型变分界。残差方法给出 Krylov–Bogoliubov–Weinstein 界与 Kato–Temple 不等式。对伪逆 $A^dagger$ 有 Wedin 型界 $norm(B^dagger-A^dagger)<=(norm(B^dagger)norm(A^dagger)+norm(B^dagger)^2+norm(A^dagger)^2)norm(B-A)$，且伪逆在秩不变时连续。

#theorem[半正定投影与伪行列式不等式][对厄米 $A$ 与半正定 $B$，有 $norm(A-A_+)_F<=norm(A-B)_F$，等号仅当 $B=A_+$；映射 $A mapsto A_+$ 非扩张，且 $norm(A_+-B_+)_F^2<=chevron.l A-B, A_+-B_+ chevron.r$。若 $A,B$ 半正定、像空间相同且秩为 $r>=1$，则 $op("det")^*(A+B)^(1/r)>=op("det")^*(A)^(1/r)+op("det")^*(B)^(1/r)$。]

#proof[正、负谱部分在 Frobenius 内积下正交，故 $norm(A-B)_F^2>=norm(A-A_+)_F^2+norm(A_+-B)_F^2$；伪行列式的结论由限制到共同像空间上的合同分解得到。]

其余方向可概括如下。厄米矩阵伪逆的迹等于非零特征值倒数之和；伪逆序 $D^dagger<=C^dagger$（$C<=D$ 厄米）当且仅当两者核相同且负惯性相同，半正定时只需核相同。两个半正定矩阵可同时合同对角化为非负对角矩阵。复矩阵族的同时酉相似由星字迹的等式刻画，次数不超过 $2n^2$ 的字即足够。对 $1<=p$，$p$-数值半径满足 $frac(1,2)norm(A)_p<=omega_p(A)<=norm(A)_p$，且等于 $sup_(alpha^2+beta^2=1)norm(alpha op("Re")A+beta op("Im")A)_p$；$q$-数值域是紧凸集。Stiefel 矩阵对的主角度满足 Mirsky 扰动不等式与 CS 分解。半正定乘积 $A B$ 与对称化 $A^{1/2}B A^{1/2}$ 同谱且特征值非负，并满足 Fiedler 行列式不等式与 Lidskii–Wang–Zhang 乘积界。分块拼接的参数导数满足乘积、求逆与幂的 Leibniz 法则，并给出指数矩阵导数的 Laplace 变换恒等式。
