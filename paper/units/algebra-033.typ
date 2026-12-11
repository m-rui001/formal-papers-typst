== Frobenius 李代数、振子代数与李代数同调

设 $R$ 为交换环，$L$ 为 $R$-李代数。对 $F in L^*$，其 Kirillov 形式为 $B_F(x,y)=F(lr([x,y]))$。若线性映射 $x -> B_F(x,-)$ 为双射，则称 $F$ 为 Frobenius 泛函；存在此类泛函的李代数称为 Frobenius 李代数。若 $L$ 是域 $K$ 上的有限维李代数，定义 $i(F)=op("dim")_K op("ker")(B_F)$ 及 $i(L)=min_F i(F)$。当 $B_F$ 可逆时，满足 $B_F(h_F,x)=F(x)$ 的元素 $h_F$ 称为主元。子代数 $frak(f)$ 称为饱和的，若其正规化子仍为 $frak(f)$。

再设 $I$ 为有限集。多变量 Heisenberg 代数是 $frak(h)_I(R)=R^I times R^I times R$，其括号为
$ lr([(e,f,c),(e',f',c')])=(0,0,sum_(i in I)(e_i f'_i-e'_i f_i)) $。
令 $frak(t)_I(R)=R^I$ 为交换李代数，并令 $D_h(e,f,c)=(-h e,h f,0)$；沿此作用作半直和得到振子代数。其标准生成元满足
$ lr([E_i,F_j])=delta_(i j)C，quad lr([E_i,H_j])=delta_(i j)E_i，quad lr([F_i,H_j])=-delta_(i j)F_i $，
其余关系由反对称性、中心性及同类生成元交换得到。矩阵模型以单点、$I$、单点为行列指标，只在首行、末列和右上角取非零值；当 $I$ 有 $n$ 个元素时，其标准基给出秩 $2n+1$，单变量情形同构于严格上三角的 $3 times 3$ 矩阵。振子代数的秩为 $3|I|+1$。在非平凡环且 $I$ 非空时，Heisenberg 代数非交换且二步幂零，振子代数三步可解但非幂零，并且没有中心根基。这些生成元及关系还给出到任意李代数的唯一同态。

令 $U_N=(0,infinity)^N$，并令 $cal(A)_N$ 为 $U_N$ 上复值光滑函数组成、在 $U_N$ 外恒为零的代数。

#theorem[Weyl–Euler 正规序][
设 $A$ 为结合环，定义 $P_m(D)=product_(k=0)^(m-1)(D-k)$。若 $F E=C D$、$D E=E(D-1)$ 且 $C F=F C$，则
$ F^m E^m=C^m P_m(D) $。
特别地，$(F E)^2-F^2E^2=C^2D=C(F E)$。在 $cal(A)_N$ 上取 $E_j=c partial_(t_j)$、$F_j=t_j$、$H_j=t_j partial_(t_j)+upright("i")lambda_j op("id")$ 及 $C=c op("id")$，其中 $t_j$ 表示坐标乘法算子，则
$ lr([E_i,F_j])=delta_(i j)C，quad lr([E_i,H_j])=delta_(i j)E_i，quad lr([F_i,H_j])=-delta_(i j)F_i $
且 $F_j E_j=C(H_j-upright("i")lambda_j op("id"))$。对 $mu_j in bb(N)$，有
$ (product_(j=0)^(N-1)F_j^(mu_j))(product_(j=0)^(N-1)E_j^(mu_j))=C^(sum_(j=0)^(N-1)mu_j)product_(j=0)^(N-1)P_(mu_j)(H_j-upright("i")lambda_j op("id")) $。
]

#proof[
移位公式 $D E^m=E^m(D-m)$ 由归纳得到，逐次移位便给出正规序公式。微分算子情形则由 Leibniz 法则及混合偏导的对称性得到。
]

例如 $psi(t)=op("exp")(-sum_j t_j)$ 是非零元并满足 $E_i psi=(-c)psi$；当 $c!=0$ 时，$(F_i E_i)^2$ 与 $F_i^2E_i^2$ 是不同的算子。

#definition[Chevalley–Eilenberg 复形与相对乘子][
李代数 $L$ 的链复形为 $C_n(L)=Lambda_R^n L$，微分满足 $partial_0=0$ 及
$ partial_(n+1)(x and w)=op("ad")_x w-x and partial_n w $。
其同调记为 $H_n(L)$，并令 $M(L)=H_2(L)$。对理想 $N$，令
$ K_n(L,N)=op("ker")(Lambda_R^n L -> Lambda_R^n(L/N)) $，
微分由 $partial$ 限制而得；其同调记为 $H_n(L,N)$，$M(L,N)=H_2(L,N)$。相对外积定义为 $L and N=K_2(L,N)/partial_3(K_3(L,N))$。对两个理想 $I,J$，再令 $K_n(L,I,J)=K_n(L,I) inter K_n(L,J)$，并定义 $M(L,I,J)=H_2(K_*(L,I,J))$。
]

以下设 $k$ 为域。称 $L$ 可容许，若存在有限维李代数 $E$ 使 $L$ 同构于 $E/Z(E)$。其外中心 $Z^*(L)$ 由所有被每个交替二闭上链湮灭的中心元组成。

#theorem[相对同调、中心扩张与可实现性][
自然同构给出 $H_0(L) tilde.eq R$、$H_1(L) tilde.eq L/lr([L,L])$；交换时 $M(L) tilde.eq Lambda_R^2 L$。对理想 $N$，有 $H_0(L,N)=0$、$H_1(L,N) tilde.eq N/lr([L,N])$，且典范映射 $L and N arrow.r.twohead lr([L,N])$ 的核为 $M(L,N)$。相对链复形给出正合列
$ H_3(L) -> H_3(L/N) -> M(L,N) -> H_2(L) -> H_2(L/N) -> H_1(L,N) -> H_1(L) -> H_1(L/N) -> 0 $。
对两个理想，短正合列 $0 -> K_*(L,I,J) -> K_*(L,J) -> K_*(L/I,(I+J)/I) -> 0$ 给出相应的八项正合列；在域上，$H_1(L,I,J) tilde.eq (I inter J)/(lr([L,I inter J])+lr([I,J]))$。此外，
$ M(H times K) tilde.eq M(H) times M(K) times ((H/lr([H,H])) times.o (K/lr([K,K]))) $。
若 $N$ 有李子代数补，则 $M(L) tilde.eq M(L,N) times M(L/N)$；若理想 $I,J$ 互补，则
$ M(L,J) tilde.eq M(L,I,J) times M(J)，quad M(L,I,J) tilde.eq (I/lr([I,I])) times.o (J/lr([J,J])) $。
若 $n=op("dim")_k L$，则 $op("dim")_k M(L)<=n(n-1)/2$，等号成立当且仅当 $L$ 交换。

外中心是中心理想，并包含于每个中心扩张 $q:E arrow.r.twohead L$ 的 $q(Z(E))$ 中。有限维时，$L/Z^*(L)$ 可容许，且 $Z^*(L)$ 是使商可容许的最小中心理想；故 $L$ 可容许当且仅当 $Z^*(L)=0$。对中心理想 $Z$，有正合列
$ Z times.o (L/lr([L,L])) -> M(L) -> M(L/Z) -> Z -> L/lr([L,L]) -> (L/Z)/lr([L/Z,L/Z]) -> 0 $，
且 $M(L) -> M(L/Z)$ 为单射当且仅当 $Z subset.eq Z^*(L)$。有限维时还有
$ op("dim")_k op("ker")(M(L) -> M(L/Z)) <= op("dim")_k M(Z)+op("dim")_k(L/(lr([L,L])+Z)) op("dim")_k Z $。
]

#proof[
低次同调由链复形直接计算；相对短正合列及其连接同态给出两条长正合列。补空间上的截面使链复形逐次分裂，而外平方的生成元分解给出 Künneth 同构。中心序列来自同一短正合列，中心扩张上的上链解释给出外中心的刻画，维数界则由张量项的秩估计得到。
]

三维 Heisenberg 代数的 $M(L)$ 维数为 $2$；相对于其中心的对乘子维数也为 $2$。由 $X,Z$ 与 $Y,Z$ 分别张成的两个非分裂理想所成的三元组，其三重乘子维数仍为 $2$。

#theorem[Frobenius 谱、变形与刚性][
在有限维情形，$op("dim")_K L-i(F)$ 恒为偶数，故 Frobenius 李代数必为偶数维；逆 Kirillov 映射给出常 CYBE 的 $r$-矩阵及一个左对称的对偶乘法。若主元的特征空间之和为 $L$，则 $B_F$ 给出 $f_mu tilde.eq f_(1-mu)^*$，零特征空间及正、负特征空间分别构成子代数。对饱和 Frobenius 子代数 $frak(f) subset.eq op("sl")_n(K)$，主元在 $frak(f)$ 上伴随半单，伴随特征值均为有理数；在 $bb(C)$ 上，其特征多项式与 Frobenius 泛函的选取无关，并在饱和 Frobenius 子代数的连续族中保持不变。

若 $mu_t$ 是多项式括号族，则存在满足 $P(0)=1$ 的非零 Darboux Gram 行列式多项式，使得在 $P(t)!=0$ 处指数不增，且 Frobenius 性质保持；多参数情形给出相应的 Zariski 开集结论。对有限秩自由李代数的形式幂级数变形，变形后的代数是 Frobenius 的当且仅当原代数是 Frobenius 的；Laurent 级数基变换仍保持该性质。在完备赋范域上，指数上半连续，Frobenius 轨迹是开集。若 $H^2(L,L)=0$，则每个对偶数一阶变形及形式幂级数变形均同构于未变形代数。
]

#proof[
偶数性来自交替形式的满秩子空间具有偶数维，Jacobi 恒等式给出常 CYBE。特征值相加性及 $B_F$ 的不变性给出特征空间的对偶；饱和性用于排除非零的伴随幂零主元。变形结论归结为 Gram 行列式非零时秩不下降，形式情形则由“单位行列式”判据得到。刚性结论将二闭上链依次写成上边缘，并递归构造形式自同构的逆。
]

仿射直线是 Frobenius 且无穷小刚性的；非平凡交换李代数、非平凡 Killing 李代数及 $op("sl")_2(K)$ 均不是 Frobenius 的。二维交换李代数不是无穷小刚性的，而 $op("sl")_4(K)$ 中的六维饱和 Frobenius 子代数可具有伴随特征值 $1/3$，说明有理谱不必为整数谱。
