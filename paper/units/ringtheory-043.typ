== 多元形式幂级数的演算与反演

设 $R$ 为交换环，$sigma$ 为指标集。记 $S=R[[X_sigma]]$；级数由有限支撑多重指标 $d:sigma -> bb(N)$ 上的系数 $[X^d]f$ 决定，乘法为
$ [X^d](f g)=sum_(e<=d)[X^e]f thin [X^(d-e)]g. $
其中 $e<=d$ 按坐标理解，总次数记为 $abs(d)=sum_i d_i$。记常数项为 $epsilon(f)$，变量生成的理想为 $frak(m)$。

#definition[基本运算][
若 $b:sigma -> R[[X_tau]]$ 的各常数项为零，则代入 $b^*:R[[X_sigma]] -> R[[X_tau]]$ 良定，形式复合逐分量由代入定义。系数取值于 $R$-模 $M$ 的级数构成 $S$-模；线性与双线性映射按系数提升，标量级数按反斜对角卷积作用。给定 $T:M -> N[[X_sigma]]$，其级数线性延拓由单项式作用唯一确定；二元坐标代入与变量重命名一致。称 $F$ 为有理级数，如果存在 $P,Q in R[X_sigma]$，使 $Q(0)$ 为单位且 $Q F=P$。
]

有理级数包含多项式，并对加法、数乘、自然幂、可逆元的逆、有限纤维的变量重命名及对角特化封闭；非零多重指标 $a$ 的射线几何级数 $sum_(n>=0)X^(n a)$ 也是有理的。

常数项映射还控制根理想：即使系数环不交换，Jacobson 根仍是其下 Jacobson 根的原像。有限生成理想 $I$ 的扩张满足 $S/(I S) tilde.eq (R/I)[[X_sigma]]$。在交换 Noetherian 环上，级数幂零当且仅当每个系数幂零，幂零根由系数环的幂零根扩张得到。坐标变量均为非零因子；有限变量且 $R$ 为 Noetherian 环时，$S$ 在多项式环上平坦，但在非平凡且变量非空时不忠实平坦。域扩张保持有限变量级数环的平坦性，域上级数环对其极大理想完备；在非平凡系数环且变量无限时，增广理想不有限生成，级数环也非 Noetherian。Noetherian 环上的任意直积平坦，且从直积与张量积到张量积直积的标准映射单射；逐次数有限支撑子模也具有相应的单射性。

#lemma[导数的坐标确定性][
设 $sigma$ 有限，$M$ 为 $frak(m)$-进 Hausdorff 的 $S$-模。则
$ f in frak(m)^n <=> [X^d]f=0 quad (abs(d)<n). $
每个 $R$-导数 $D:S -> M$ 都满足
$ D(f)=sum_i partial_i f thin D(X_i). $
特别地，偏导数 $partial_i$ 构成所有 $R$-导数组成的 $S$-模的一组基。
]
#proof[以总次数截断把级数逼近为多项式；余项属于 $frak(m)^n$，Leibniz 理想幂界给出相应差项属于 $frak(m)^n M$，Hausdorff 性使其消失。]

#theorem[形式 Poincaré 引理][
设 $R$ 为交换 $bb(Q)$-代数，$sigma$ 有限。形式 $1$-形式 $g=(g_i)$ 闭合，即 $partial_j g_i=partial_i g_j$，当且仅当它是形式梯度，也当且仅当它具有唯一无常数项势函数。该势函数为
$ Pi(g)=sum_(abs(d)>0)frac(1,abs(d))sum_(i in "supp"(d))[X^(d-e_i)]g_i thin X^d, $
并满足 $E(Pi(g))=sum_i X_i g_i$。
]
#proof[直接比较系数，并利用闭合条件交换两个偏导数。欧拉导数按总次数作用于各系数，故给出所列恒等式；无常数项条件保证唯一性。]

欧拉导数满足 $E=sum_i X_i partial_i$。在无加法挠的交换环上，$E(f)=p f$ 当且仅当 $f$ 是总次数为 $p$ 的齐次级数。

在交换 $bb(Q)$-代数 $A$ 上，对 $epsilon(f)=0$ 及 $epsilon(u)=1$ 分别有
$ "Exp"(f)=sum_(n>=0)frac(f^n,n!), quad "Log"(u)=sum_(n>=1)(-1)^(n+1)frac((u-1)^n,n). $
二者给出增广理想加法群与主单位群之间的互逆同构。若 $R$ 是交换二项环且 $A$ 为 $R$-代数，则在 $epsilon(f)$ 幂零时可定义
$ "Bin"(r,f)=sum_(n>=0)binom(r,n)f^n. $
它满足指数加法律、自然性及整数幂刻画，并在 $bb(Q)$-代数上与指数—对数定义一致。离散系数环上的可和性由逐系数有限支撑刻画，并由此得到重级数的 Fubini 交换准则。

#theorem[形式反函数与隐函数定理][
设 $sigma$ 有限，$f:sigma -> S$ 的各分量常数项为零，并令
$ J(f)_(i j)=epsilon(partial_j f_i). $
则 $op("det") J(f)$ 为单位、$f$ 有右复合逆、$f$ 有唯一双侧复合逆，以及代入 $f^*$ 为 $R$-代数自同构，这四条等价。若 $sigma,tau$ 有限，$F:tau -> R[[X_sigma,Y_tau]]$ 无常数项，且竖直 Jacobian $J_Y(F)$ 的行列式为单位，则存在唯一无常数项的 $g:tau -> R[[X_sigma]]$ 使 $F_k(X,g(X))=0$；其 Jacobian 为 $J(g)=-J_Y(F)^(-1)J_X(F)$。
]
#proof[以 $J(f)^(-1)$ 作线性预复合使一次项成为恒等，再按总次数逐阶解出高次项。隐函数情形对坐标族 $(X,F)$ 应用同一反演。]

#theorem[仿射线性 Lagrange 反演][
设 $U in M_m(S)$、$v in S^m$ 的所有常数项均为零，并令 $y=(I-U)^(-1)v$。在以 $z_1,dots,z_m$ 为 Laurent 变量的级数中置
$ rho_i(z)=z_i^(-1)(sum_j U_(i j)(z)z_j+v_i(z)). $
则对每个多重指标 $a$ 及每个 $i$，
$ [x^a]y_i=[z^0]z_i^(-1)z^a op("det")(I-U(z))product_(j=1)^m(1-rho_j(z))^(-1). $
]
#proof[各行对应的常系数微分算子彼此交换且保持多项式乘法。将其作用于普适仿射线性恒等式并取 Laurent 常数项，即得归一化行列式公式。]

#corollary[坐标自同构与射流群][
形式坐标自同构按复合构成群 $cal(A)_sigma(R)$，Jacobian 给出到 $"GL"_sigma(R)$ 的群同态并有线性截面。令 $K_k$ 为总次数不超过 $k$ 的截断等于恒等族的自同构，并置 $G_k=cal(A)_sigma(R)/K_k$。则 $G_1 tilde.eq "GL"_sigma(R)$，每个 $G_k$ 可由 Jacobian 可逆的次数不超过 $k$ 的多项式族唯一表示，且这些群的射影极限恢复 $cal(A)_sigma(R)$。此外
$ [K_a,K_b] subset K_(a+b). $
若 $1<=m<=k<=2m$，则 $G_(k,m)=K_m/K_k$ 交换，并同构于次数从 $m+1$ 到 $k$ 的齐次多项式组直和上的乘法群；当 $sigma$ 至少含两个元素且 $R$ 非平凡时，$G_(3,1)$ 不交换。
]
#proof[截断复合公式给出正规子群滤过及换位子估计。在 $2m$ 阶以内乘法线性化，从而得到相对核的直和分解；两个二次剪切在 $(3,1)$ 阶给出反例。]

例如，在 $bb(Q)[[X_0,X_1]]$ 中，$"Bin"(frac(1,2),X_0+X_1)$ 的平方为 $1+X_0+X_1$，但它不是多项式。又令
$ A=bb(Q)[t_n:n in bb(N)]/(t_n^2:n in bb(N)). $
则 $A[[X]]$ 中的级数 $sum_(n>=0)t_n X^(2^n)$ 的每个系数均平方为零，但该级数本身不幂零。
