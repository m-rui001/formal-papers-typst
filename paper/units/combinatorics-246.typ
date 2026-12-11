== 多元首一多项式、Schur Q 代数与第七变分

设 $R$ 为交换环，$phi = (phi_k)_(k>=0)$ 是 $R[X]$ 中的一列多项式。记 $beta_j (mu)$ 为 Young 图 $mu$ 的第 $j$ 个 beta 数，$s_mu$ 为 Schur 多项式。

#definition[多元首一多项式][对行数不超过 $n$ 的 Young 图 $mu$，定义
$ Phi_mu (x_0, dots, x_(n-1)) = sum_(nu subset mu) det lr(( [X^(beta_k (nu))] phi_(beta_j (mu)) )_(0<=j,k<n)) s_nu (x_0, dots, x_(n-1)), $
其中 $[X^m] f$ 表示 $f$ 中 $X^m$ 的系数。]

$Phi_mu$ 总是对称多项式；$mu$ 的行数超过 $n$ 时它为零，空图给出 $1$。取 $phi_k = X^k$ 即回到 Schur 多项式本身；若每个 $phi_k$ 首一且次数为 $k$，则 $Phi_mu$ 的 $|mu|$ 次齐次分量仍是 $s_mu$，而它在 Schur 基下形状 $mu$ 处的坐标为 $1$。系数环同态与这一构造交换。

#theorem[Jacobi 双交错恒等式][若 $deg phi_k <= k$ 且 $mu$ 的行数不超过 $n$，则
$ Phi_mu (x_0, dots, x_(n-1)) det lr(( x_i^(n-1-j) )_(i,j<n)) = det lr(( phi_(beta_j (mu)) (x_i) )_(i,j<n)). $
该等式在任意交换 $R$-代数中代入求值后仍成立。]

#proof[把右端行列式按 $x_i$ 的幂次展开，再与 $Phi_mu$ 的定义式逐项比较系数。]

若 $phi_m = sum_(r<=m) T_(m r) psi_r$，则 $Phi_mu$ 按 $Psi_nu$ 展开的系数由转移矩阵的相应子式给出；当 $T$ 为下三角矩阵时，系数就是 $det lr(( T_(beta_j (mu), beta_k (nu)) )_(j,k))$。把全部变量取成同一个 $X$ 时有合流特化
$ (product_(j<p) j!) Phi_mu (X, dots, X) = det lr(( (upright("d")/(upright("d") X))^j phi_(beta_(p-1-k) (mu)) (X) )_(j,k<p)), $
其特例 $phi_k = X^k$ 正是 Schur 多项式的合流特化。首一多项式列还满足广义对偶 Cauchy 恒等式
$ product_(i<p) product_(j<N) (t_i - x_j) = sum_(mu subset N times p) (-1)^(|tilde(mu)|) Phi_mu (t_0, dots, t_(p-1)) Phi_(tilde(mu)) (x_0, dots, x_(N-1)), $
其中 $tilde(mu)$ 是 $mu$ 在 $N times p$ 矩形中的补图，求和遍历矩形内的所有 Young 图。

取 $K$ 为特征为零的域。三族经典首一多项式是缩放概率论 Hermite 多项式 $tilde(H)_n^(N)$、缩放广义 Laguerre 多项式 $tilde(L)_n^(N,gamma) = ((-1)^n n!)/((2N)^n) L_n^(gamma)(2 N X)$，以及区间 $[0,1]$ 上权函数 $x^(gamma_1)(1-x)^(gamma_2)$ 的首一平移 Jacobi 多项式；它们的系数都有闭式，并可把 $X^m$ 精确展开。代入 $Phi_mu$ 即得多元 Hermite、Laguerre 与 Jacobi 多项式。转移系数由平移内容积 $C_mu (n) = product_(c in mu) (n + op("cont")(c))$ 与平移 Gamma 积 $G_mu (n,gamma) = product_(j<n) Gamma(mu_j + n - 1 - j + gamma + 1)$ 控制。

#theorem[经典多元多项式的转移公式][Schur 多项式按多元 Hermite 多项式展开为
$ s_mu = sum_(nu subset mu) Psi_(mu,nu)^(H)(n) H_nu^(N), $
其中系数由 $C_mu (n) "/" C_nu (n)$ 与 Hermite 转移行列式给出；Laguerre 与 Jacobi 情形分别把 $H_nu$ 换成 $L_nu$、$J_nu$，系数换成由平移 Gamma 积之比与相应转移行列式给出的 $Psi^(L)$、$Psi^(J)$。反向展开 $H_mu^(N) = sum_(nu subset mu) Upsilon_(mu,nu)^(H)(n) s_nu$ 及其变体同样成立。]

#proof[在一般基变换公式中代入这三族多项式的单项式展开，并利用它们的系数闭式计算转移行列式。]

在底层形状 $nu = emptyset$ 处，Hermite 转移行列式当 $|mu| = 2k$ 时等于 $chi^mu (2^k) "/" k!$，当 $|mu|$ 为奇数时为零；Laguerre 转移行列式当 $mu tack.r m$ 时等于 $op("dim") V_mu "/" m!$，这正是 Frobenius 钩长维数公式在 beta 数下的写法。

#definition[Schur Q 代数][设 $Lambda_R$ 为 $R$ 上的对称函数环。Euler 形式为 $chi_n = sum_(r+s=n) (-1)^r h_r h_s$，Euler 理想 $I_R$ 由偶数 Euler 形式 $chi_(2m)$（$m>=1$）生成。定义 $Omega_R = Lambda_R "/" I_R$，并记 $q_n$ 为 $h_n$ 在商中的像。]

把余积、对合 $omega$ 与乘法依次复合，得到 $Lambda_R$ 的 Hopf 自同态 $Theta$。它满足 $Theta (h_n) = sum_(r+s=n) e_r h_s = Theta (e_n)$ 与 $Theta (p_k) = (1+(-1)^(k-1)) p_k$，是零次分次映射，并与 $omega$ 交换；它在斜 Schur 函数上的作用可由余积公式写出。每个 Euler 形式都在 $Theta$ 的核中，故 $Theta$ 下降为 $Omega_R -> Lambda_R$ 的代数同态。在 $Omega_R$ 中有 Euler 关系 $sum_(r+s=n) (-1)^r q_r q_s = 0$（$n>=1$）与平方关系 $q_m^2 = (-1)^(m+1) lr((2 q_(2m) + sum_(r=1)^(m-1) 2 (-1)^r q_r q_(2m-r)))$（$m>=1$），且 $q_n$ 与 $e_n$ 的像相同。这些结论对任意交换环成立，无须除以 $2$。

组合方面的基础如下。斜图可直接看作 $bb(N) times bb(N)$ 中对乘积序凸的有限格点集，由外包图与内图唯一确定；严格分拆即部件严格递减的强组合，其支配序由前缀和刻画，把 $x <= y$ 换成 $y+d, x-d$（$0<d<x$）会使排序后的分拆严格上升。带状图是非空、连通且不含 $2 times 2$ 方块的斜图，它与强组合一一对应，由此定义的强组合复合运算满足结合律，并与图上的块拼接相容。

#definition[第七变分的 Schur 元素][设 $F = bb(F)_q$ 为有限域，$A$ 为交换 $F$-代数。令 $A_alpha (x_0, dots, x_(n-1)) = det lr(( x_i^(q^(alpha_j)) )_(i,j<n))$，$delta_n = (n-1, n-2, dots, 0)$。当 $lambda$ 的行数不超过 $n$ 时，$A_(delta_n)$ 整除 $A_(lambda + delta_n)$，定义 $S_lambda$ 为其商。对有限维 $F$-子空间 $V subset A$，令 $S_lambda (V)$ 为 $S_lambda$ 在 $V$ 的任一基上的取值。]

阶梯交错式 $A_(delta_n)$ 是 $F[X_0, dots, X_(n-1)]$ 中 Moore 型线性形式乘积：任何在所有 $F$-线性相关的代入下都消失的多项式都被它整除，而它本身整除任意 $q$-交错式。又 $S_emptyset = 1$，行数超过 $n$ 时 $S_lambda = 0$，且 $S_lambda$ 在 $op("GL")_n (F)$ 的线性变换下不变；$S_lambda (V)$ 与基的选取无关，并在限制于 $V$ 上单射的 $F$-代数同态下具有函子性。

对有限维 $F$-子空间 $U subset A$，子空间多项式 $f_U (t) = product_(u in U) (t+u)$ 是首一的，其求值 $a mapsto f_U (a)$ 是 $F$-线性映射；记它在子空间 $V$ 上的像为内部商 $V "/" U$。若 $A$ 为整环，则 $f_U (a) = 0$ 当且仅当 $a in U$，于是内部商与通常的商空间线性同构，$dim_F (V "/" U) = dim_F V - dim_F U$，且 $f_V (t) = f_(V "/" U) (f_U (t))$。此外 $f_U (t) = sum_(i=0)^(dim_F U) (-1)^i E_i (U) t^(q^(dim_F U - i))$，非零向量之积满足 $pi (U) = product_(u in U without {0}) u = (-1)^(dim_F U) E_(dim_F U) (U)$。

#theorem[第七变分中的 Jacobi–Trudi 恒等式][设 $A$ 的 Frobenius 自同态 $phi : a mapsto a^q$ 为双射，$V subset A$ 为有限维 $F$-子空间，并记 $H_r (V) = S_((r)) (V)$、$E_r (V) = S_((1^r)) (V)$。若 $lambda$ 的行数不超过 $dim_F V$，则
$ S_lambda (V) = det lr(( phi^(-j) (H_(lambda_i - i + j) (V)) )_(i,j)) = det lr(( phi^j (E_(lambda'_i - i + j) (V)) )_(i,j)). $
对斜形状相应地有 $S_(lambda "/" mu) (V) = det lr(( phi^(j - mu'_j) (E_(lambda'_i - mu'_j - i + j) (V)) )_(i,j))$。]

#proof[把 $H_r (V)$ 乘以阶梯交错式，得到把一列指数换成 $q^r$ 幂的交错式，再用上单位三角矩阵 $H(V)$ 与 $E(V)$ 互逆作 Cramer 展开。]

当 $U subset V$、$A$ 为整环且 Frobenius 双射时，令 $d = dim_F (V "/" U)$，则有斜加法公式
$ S_(lambda "/" mu) (V) = sum_nu S_(nu "/" mu) (V "/" U) phi^d (S_(lambda "/" nu) (U)), $
其中求和只有有限多项非零。若 $U$ 为一维，则 $H_r (U) = (-1)^r product_(s<r) phi^s (pi (U))$，而 $S_(lambda "/" mu) (U)$ 在 $lambda$ 与 $mu$ 交错时由 $pi (U)$ 的幂给出，否则为零。

Frobenius 的可逆性可由完美闭包实现。设 $bb(N)[1/q] subset bb(Q)$ 为由 $1/q^j$（$j in bb(N)$）生成的加法子幺半群，其元素恰为 $i/q^j$ 的形式；以它为指数集的 $n$ 元 $q$-局部多项式代数是 $n$ 元多项式环的 Frobenius 可逆化，把所有指数乘以 $q$ 的 Frobenius 映射是其 $F$-代数自同构。一般地，对交换 $F$-代数 $A$ 取常值直系 $a mapsto a^(q^(n-m))$ 的余极限，其 Frobenius 自同态恒为双射；若 $A$ 约化，特别地若 $A$ 为整环，则自然映射 $A -> A$ 的余极限完美化是单射，而整环的完美化仍为整环。
