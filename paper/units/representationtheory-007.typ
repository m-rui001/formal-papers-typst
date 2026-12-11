== 经典群与紧群上的特征标

设 $n$ 为正整数，$T_n$ 为 $"GL"_n(bb(C))$ 的对角环面。整向量 $lambda=(lambda_1, dots, lambda_n)$ 称为主导权，若 $lambda_1 >= dots >= lambda_n$，其全体记作 $X^+(T_n)$。有限维复表示称为有理表示，若它在对角环面上分解为权空间的直和，且每个矩阵元是环面坐标的有理函数；有理表示的对偶与直积仍是有理表示。

#definition[有理 Weyl 模][对每个主导权 $lambda in X^+(T_n)$，记 $V_lambda$ 为以 $lambda$ 为最高权的不可约有理表示，即有理 Weyl 模，并记 $chi_lambda$ 为其特征标、$d(lambda)=op("dim") V_lambda$ 为其维数。当 $lambda$ 的各分量均非负时，$chi_lambda$ 是多项式，它在矩阵 $A$ 上的取值由 Schur 多项式 $s_lambda$ 作用于 $A$ 的特征根给出。]

这一求值对相似变换不变且连续。迹可按 Schur 多项式展开：$ op("tr")(A^m) = sum_(lambda tack.r m) chi^lambda((m)) s_lambda(A) $，而 $ (op("tr") Y)^m = sum_(mu tack.r m) op("dim") S^mu s_mu(Y) $。更一般地，对任意交换环 $R$ 与 $f_1,dots,f_n in R[X]$，行列式 $op("det")(f_i(X_j))$ 被阶梯交替式 $product_(i<j)(X_i-X_j)$ 整除，其商是对称多项式，并与基变换相容。

#theorem[Weyl 特征标公式][设 $K$ 为特征零域，$t=(t_1,dots,t_n) in (K^times)^n$，并令 $Delta(t)=product_(i<j)(t_i-t_j)$。则
$ chi_lambda("diag" t) Delta(t) = op("det")(t_j^(lambda_i+n-1-i)) $
当各 $t_i$ 两两不同时，$chi_lambda("diag" t)=op("det")(t_j^(lambda_i+n-1-i))/Delta(t)$；在单位元处 $chi_lambda(1)=d(lambda)$。]

#proof[将 $V_lambda$ 的特征标按权展开并对 Weyl 群取交错和，所得反对称式由权平移 $rho=(n-1,dots,0)$ 后的单项式给出；两端与 Vandermonde 行列式相除即得所述恒等式。]

令 $lambda^*=(-lambda_n,dots,-lambda_1)$。这是 $X^+(T_n)$ 上的对合，Gelfand–Tsetlin 图样上逐行倒序并取负的相应变换，给出顶权为 $lambda$ 与顶权为 $lambda^*$ 的图样之间的双射。

#theorem[逆变对偶][对每个主导权 $lambda$，$V_(lambda^*)$ 与 $V_lambda$ 的线性对偶等价。特别地，$chi_(lambda^*)(U)=chi_lambda(U^(-1))$，$d(lambda^*)=d(lambda)$。对任意有理表示 $rho$，其对偶的权空间满足 $op("dim") W_nu(rho^*)=op("dim") W_(-nu)(rho)$。]

标准表示的对偶是 $V_((0,dots,0,-1))$，并同构于 $op("det")^(-1) times.o Lambda^n bb(C)^n$。对 $n>=2$，$bb(C)^n times.o (bb(C)^n)^*$ 分解为平凡表示与伴随表示 $"ad"$ 的直和，后者是权 $theta_n=(1,0,dots,0,-1)$ 的 Weyl 模，维数为 $n^2-1$。

#theorem[有理 Pieri 规则][在 $U(n)$ 上，对 $r>0$ 有
$ op("tr")(U^r) chi_lambda(U) = sum_mu (-1)^(h(mu/lambda)) chi_mu(U) $
其中 $mu$ 遍历 $lambda$ 上大小为 $r$ 的边界带，$h$ 为其高度，即所占行数减一。取 $r=1$ 得 $op("tr")(U) chi_lambda=sum_mu chi_mu$，$mu$ 遍历覆盖 $lambda$ 的主导权；对偶形式以 $op("tr")(U^(-1))$ 换成被 $lambda$ 覆盖的权。相应的分支维数恒等式为 $n d(lambda)=sum_mu d(mu)$。]

多项式情形中，$bb(S)^nu times.o "Sym"^r bb(C)^n$ 分解为 $bb(S)^lambda$ 的直和，$lambda$ 遍历使 $lambda/nu$ 为水平 $r$-条带者；外幂的对应规则用竖直条带。两种情形均无重数，即同变映射空间的维数只取 $0$ 或 $1$。

对 Young 图 $alpha,beta$，复合权 $[alpha,beta]_n$ 的第 $i$ 个分量为 $alpha_i-beta_(n-1-i)$。Koike 定理给出 $chi_([alpha,beta]_n)$ 的带符号 Schur 展开，系数为 $(-1)^p$ 乘以两组 Schur 系数。Magee 定理则断言：固定 $alpha,beta$ 时，$d([alpha,beta]_n)$ 是 $n$ 的多项式，次数为 $|alpha|+|beta|$，首项系数为 $f^alpha f^beta/(|alpha|! |beta|!)$。

设 $G$ 为紧拓扑群，Haar 概率测度记作 $dif g$。连续函数 $f$ 是类函数，若 $f(h g h^(-1))=f(g)$。中心 Reynolds 平均 $f mapsto integral_G f(h g h^(-1)) dif h$ 的不动点恰为类函数。$C(G,bb(C))$ 上的连续卷积是 Banach $ast$-代数，其中心恰为连续类函数；不可约特征标满足 $chi_pi * chi_pi=d_pi^(-1) chi_pi$，不等价不可约表示的矩阵系数在卷积下正交。

#theorem[特征标正交与融合重数][设 $V_i$ 遍历不可约酉表示的一族代表元，令 $N_(i j)^k=op("dim") "Hom"_G(V_k, V_i times.o V_j)$。则
$ N_(i j)^k = integral_G overline(chi_k(g)) chi_i(g) chi_j(g) dif g = chevron.l chi_k, chi_i chi_j chevron.r $
且 $chi_i chi_j = sum_k N_(i j)^k chi_k$ 为有限和，$sum_k N_(i j)^k d_k=d_i d_j$，并满足结合律 $sum_k N_(i j)^k N_(k r)^s = sum_k N_(i k)^s N_(j r)^k$。]

此外，对不可约酉表示有换位子积分 $integral_G integral_G chi_pi(x [y,z]) dif y dif z = d_pi^(-2) chi_pi(x)$，其 $g$ 重迭代形式由同一计算给出。

#theorem[Weyl 积分公式][对 $U(n)$ 上任意连续类函数 $f$，
$ integral_(U(n)) f(U) dif U = 1/(n!) integral_((0,2pi]^n) f("diag"(e^(i theta_1),dots,e^(i theta_n))) |Delta(e^(i theta))|^2 dif theta/(2pi)^n $
该公式对取非负广义实值的连续类函数以及单调收敛、控制收敛的极限过程仍然成立。]

特别地，$integral_(U(n)) chi_lambda(U) dif U=delta_(lambda,0)$，且 $integral_(U(n)) chi_lambda(U^(-1)) chi_mu(U) dif U=delta_(lambda,mu)$。有理 Weyl 特征标的线性张成在 $C(U(n),bb(C))$ 中的一致闭包恰为全体连续类函数。乘法映射 $bb(T) times "SU"(n) -> U(n)$ 是保测满射，故 $U(n)$ 上的积分分解为圆周与 $"SU"(n)$ 上的迭代积分；限制到 $"SU"(n)$ 保持不可约性，权的常数平移不改变所得表示，其特征标满足 Schur 正交关系。Schur 多项式的 Haar 平均满足 $integral_(U(n)) s_lambda(U A U^* B) dif U = s_lambda(A) s_lambda(B)/s_lambda(I_n)$。

#theorem[Bochner–Godement 对偶][设 $phi in C(G,bb(C))$。则 $phi$ 为正型函数，当且仅当其算子值 Fourier 系数族 $hat(phi)(pi)=integral_G phi(g) pi(g)^* dif g$ 是 Bochner 可迹求和的正算子族；此时 $phi$ 由这些系数经 Bochner 综合在 $C(G,bb(C))$ 中一致重构。]

忠实有限维酉表示 $pi$ 的混合张量幂 $pi^(times.o p) times.o overline(pi)^(times.o q)$ 的矩阵系数生成的 $ast$-子代数在 $C(G,bb(C))$ 中一致稠密，且每个不可约表示都嵌入某个纯张量幂。紧 Hausdorff 群可交换，当且仅当其不可约酉表示全是一维，此时 Pontryagin 对偶与不可约表示的等价类典范等同。对闭子群 $K$，(G,K) 是紧 Gelfand 对当且仅当每个不可约表示的 $K$-不变子空间维数至多为一；对角子群给出非平凡的正例。最后，紧群在 Hilbert 空间上的强连续表示可由正算子平方根 $lr((integral_G pi(g)^* pi(g) dif g))^(1/2)$ 共轭为酉表示。
