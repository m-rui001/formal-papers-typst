== 分布的支集、点支集结构与球面多层分布

设 $E$ 为有限维实赋范空间，$F$ 为实赋范空间，$Omega subset E$ 为开集。支集紧的 $C^infinity$ 映射 $Omega -> F$ 构成检验函数空间 $cal(D)(Omega, F)$，其上的连续线性泛函称为 $F$ 值分布；整体空间上的速降函数空间 $cal(S)(E, F)$ 的对偶称为缓增分布。缓增分布到分布的典范嵌入连续且单射。对 $a in E$，Dirac 分布 $delta_a$ 由 $lr(chevron.l delta_a, phi chevron.r) = phi(a)$ 定义。分布 $T$ 的支集 $op("supp") T$ 是使 $T$ 在其补集上恒为零的最小闭集；缓增分布的支集与它作为分布的支集相同。$Omega$ 上的光滑映射空间按各阶导数在紧集上的上确界半范数成为局部凸空间，限制、方向导数与拉回都是连续线性算子。

光滑函数与检验函数及分布的乘法对加法、数乘与复合封闭，并与连续线性映射的复合可交换。方向导数 $partial_v$ 满足 Leibniz 法则。

#lemma[分布的 Leibniz 法则][设 $g in C^infinity(Omega, bb(R))$，$v in E$，$T in cal(D)'(Omega, F)$。则 $ partial_v (g T) = (partial_v g) T + g (partial_v T) $，并且对每个 $k in bb(N)$，$partial_v^k (g T)$ 按二项式系数展开为 $partial_v^(k-j) g$ 与 $partial_v^j T$ 之积之和。]

#proof[先在检验函数上验证一阶公式，再对 $k$ 归纳；分布情形由对偶性得到。]

取 $T = delta_a$ 得乘子求值律 $g delta_a = g(a) delta_a$ 与 $g partial_v delta_a = g(a) partial_v delta_a - (partial_v g)(a) delta_a$；特别地，在 $a$ 处为零的光滑函数零化 $delta_a$。在直线上有完整公式
$ (x - a)^m partial^k delta_a = cases((-1)^m frac(k!, (k - m)!) partial^(k - m) delta_a & "若" m <= k, 0 & "若" k < m) $。
有限多个 Dirac 分布线性无关，其有限组合的支集恰为系数非零之点。Dirac 分布的 Fourier 变换是缓增平面波 $xi mapsto e^(-2 pi i lr(chevron.l xi, x chevron.r))$，其逆变换回到 $delta_x$。若 $cal(F) u$ 的支集含于 $K$ 且速降符号 $sigma$ 在 $K$ 的邻域上等于 $1$，则以 $sigma$ 为符号的 Fourier 乘子保持 $u$ 不变。

#theorem[点支集分布的结构定理][设 $Omega subset bb(R)$ 为开集，$a in Omega$，$T in cal(D)'(Omega, F)$ 的支集含于 $lr(\{a\})$。则存在 $N in bb(N)$ 与 $c_0, dots, c_N in F$，使 $T = sum_(k=0)^N c_k delta_a^((k))$，且系数由 $c_k = (-1)^k lr(chevron.l T, tau_k chevron.r)$ 唯一确定，其中 $tau_k$ 是在 $a$ 附近等于 $1$ 的截断函数乘以 $frac((x - a)^k, k!)$。]

#proof[若检验函数在 $a$ 处直到 $N$ 阶的导数全为零，则射影消失原理给出它被 $T$ 零化；把检验函数分解为 Taylor 射影与余项，再用 Dirac 导数与归一化 Taylor 基的双正交性读出系数。]

在 $bb(R)^d$ 上，相应结论对多重指标导数 $partial^alpha delta_a$ 成立：它们线性无关、支集为 $lr(\{a\})$，且支集含于一点的缓增分布恰为其有限线性组合；一维缓增情形还等价于分布对原点处平坦的速降函数取零。

#theorem[开集乘积上的核定理][设 $Omega_1 subset E_1$、$Omega_2 subset E_2$ 为开集，$B$ 为 $cal(D)(Omega_1, bb(R))$ 与 $cal(D)(Omega_2, bb(R))$ 上的双线性泛函，且在每对紧集上受有限阶半范数控制。则存在唯一的 $K in cal(D)'(Omega_1 times Omega_2, bb(R))$，使对一切检验函数 $phi$、$psi$ 有 $lr(chevron.l K, phi (x) psi (y) chevron.r) = B(phi, psi)$。]

#proof[存在性由局部半范数界经紧集局部化得到；唯一性来自可分检验函数决定乘积空间上的分布。]

局部可积核的情形由累次积分表出，两个这样的核给出同一分布当且仅当几乎处处相等；$L^2(bb(R))$ 对角配对的核非零且支集含于对角线。

记 $cal(Z)(E)$ 为所有多项式矩为零的速降函数空间，$Psi(E)$ 为在原点处各阶导数全为零的速降函数空间，Fourier 变换给出二者的拓扑线性同构，它们的对偶分别记作 $cal(Z)'(E)$ 与 $Psi'(E)$。限制映射 $cal(S)'(E, bb(C)) -> Psi'(E)$ 是满射，其核恰为支集含于原点的缓增分布；故两个支集均避开原点的缓增分布只要在 $Psi(E)$ 上相同便相等，对 $cal(Z)'$ 的相应陈述经 Fourier 变换表述。乘以 $log(norm(xi)^2)$ 是 $Psi(E)$ 上的连续线性算子，对偶地给出 $cal(Z)'$ 上的对数 Laplace 算子。更一般地，若 $P$ 在原点之外光滑，且各阶导数在无穷远处受多项式控制、在原点附近受负幂控制，则乘以 $P$ 是 $Psi(E)$ 上的连续算子，并通过 Fourier 共轭给出 $cal(Z)'$ 上的伪微分算子；常数、缓增函数、齐次幂、对数符号与径向 Bernstein 函数都满足这一条件，而 $e^(norm(xi)^2)$ 不满足。

#definition[球面上的单层与多层分布][设 $E$ 为实内积空间，$S = lr(\{ xi in E | norm(xi) = 1 \})$。若存在球面上的分布 $U$，使 $lr(chevron.l T, phi chevron.r) = lr(chevron.l U, op("res")_S phi chevron.r)$ 对一切速降函数 $phi$ 成立，则称缓增分布 $T$ 为单层分布。记 $cal(R)$ 为分布意义下的径向导数；若存在单层分布 $U_0, dots, U_N$ 使 $T = sum_(k=0)^N cal(R)^k U_k$，则称 $T$ 为阶至多 $N$ 的多层分布。]

#theorem[球面支集分布的多层刻画][设缓增分布 $T$ 的支集含于单位球面 $S$。则存在 $N$ 使 $T$ 为阶至多 $N$ 的多层分布。并且，$T$ 为阶至多 $N$ 的多层分布，当且仅当乘以 $norm(xi)^2 - 1$ 的 $N+1$ 次幂后为零；特别地，单层分布恰为被 $norm(xi)^2 - 1$ 零化的缓增分布。]

#proof[环形截断函数的伸缩引理给出 $T$ 的有限阶射影消失性；径向 Taylor 射影延拓把检验函数分解为球面射影部分与被零化的余项，系数的唯一性由径向与球面乘积的唯一性得到。]

在频率一侧，$T$ 的 Fourier 变换为阶至多 $N$ 的多层分布，当且仅当 $(op("id") + Delta)^(N+1) T = 0$。

#example[收缩管平均与 Heaviside 分布][设 $U subset E$ 为开集，$F in C^1(U)$ 的梯度在 $U$ 上处处非零，$phi$ 为支集含于 $U$ 的连续函数，并记 $T_epsilon = lr(\{ x in U | abs(F(x)) < epsilon \})$。则当 $epsilon -> 0^+$ 时，
$ frac(1, 2 epsilon) integral_(T_epsilon) phi(x) dif x -> integral_(U inter F^(-1)(lr(\{0\}))) frac(phi(x), norm(nabla F(x))) dif mu_(n-1)(x) $，
这一极限由余面积公式的精确分解与纤维积分在零附近的连续性得到。若梯度在零点消失，如 $F(x) = x^2$，该平均发散。在 $bb(R)$ 上，Heaviside 分布 $lr(chevron.l H, phi chevron.r) = integral_0^infinity phi(t) dif t$ 满足 $H' = delta_0$。]
