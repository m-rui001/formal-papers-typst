== 有限群表示的 Grothendieck 群、Brauer 分解与 Garsia–Haiman 模

设 $k$ 为域，$G$ 为有限群，记 $cal(R)_k(G)$ 为 $G$ 的有限维 $k$-表示所成的阿贝尔范畴。若底环是交换 Artin 环，则对象的自同态环半完备，不可分解对象恰是自同态环为局部环者，任意两个不可分解直和分解在同构意义下唯一，即范畴是 Krull–Schmidt 的。群代数 $k[G]$ 关于取系数和的线性泛函是对称 Frobenius 代数，其 Nakayama 自同构为恒等。

#proposition[表示范畴的结构][
对任意域 $k$ 与有限群 $G$，$cal(R)_k(G)$ 有足够多投射对象，投射对象与内射对象重合，其标准阿贝尔正合结构是 Frobenius 的，相应的投射稳定范畴带 Happel 的三角结构。若 $|G|$ 在 $k$ 中非零，则由 Maschke 定理，$cal(R)_k(G)$ 有限半单，稳定范畴退化为零范畴；若 $|G|$ 在 $k$ 中为零，则 $cal(R)_k(G)$ 不是有限半单范畴。
]

当 $k$ 代数闭且 $|G| != 0$ 时，单对象的同构类与 $G$ 的共轭类一一对应，各单对象维数的平方和为 $|G|$。此时 $cal(R)_k(G)$ 是融合范畴，其 Frobenius–Perron 维数就是向量空间维数，Frobenius–Perron 全局维数为 $|G|$；在 $bb(C)$ 上，标准球结构是伪酉的。

记 $K_0("proj" k[G])$ 为有限生成投射 $k[G]$-模的 Grothendieck 群，$G_0(k[G])$ 为有限生成 $k[G]$-模的精确 Grothendieck 群。Cartan 映射 $c : K_0("proj" k[G]) -> G_0(k[G])$ 把投射模的类送到它作为 $k[G]$-模的类。借助对角张量积，$G_0(k[G])$ 作用在 $K_0("proj" k[G])$ 上，而 $c$ 是 $G_0(k[G])$-线性的，其像称为 Cartan 理想。

#theorem[Cartan 映射的零化与单射性][
设 $k$ 为任意特征的域，$G$ 为有限群。则 $c$ 是单射，且对每个 $x in G_0(k[G])$ 有 $|G| dot x in c(K_0("proj" k[G]))$；特别地 $G_0(k[G])$ 的单位元被 $|G|$ 零化。当 $|G|$ 在 $k$ 中可逆时，$c$ 是双射。若 $Q$ 是特征 $p$ 的域上的非平凡交换 $p$-群，则 Cartan 理想由 $|Q|$ 生成，特别地不含单位元，$c$ 不是满射。
]

设 $(K, R, k)$ 为模系统：$R$ 是离散赋值环，$K$ 是其分式域，$R -> k$ 满且核为极大理想。每个有限维 $K$-表示都含有 $G$-稳定的满 $R$-格，而泛纤维同构的两个格给出相同的模约化类，这就是 Brauer–Nesbitt 的格不变性。由此得到 Brauer 分解同态 $d : G_0(K[G]) -> G_0(k[G])$，它保持维数，与限制和诱导交换，并保持置换模的类。取定普通单模 $V_r$ 与模单模 $S_i$，分解矩阵 $D$ 的 $(r, i)$ 元是 $S_i$ 在 $V_r$ 的格约化中的 Jordan–Hölder 重数，因而非负。

#theorem[Brauer 分解与 Cartan 分解][
若 $R$ 对其极大理想完备且特征为零，则模约化给出 $K_0("proj" R[G]) tilde.equiv K_0("proj" k[G])$，其逆与 $K$ 上的标量扩张复合得到 Brauer 提升 $e : K_0("proj" k[G]) -> G_0(K[G])$，并有 $d compose e = c_k$。记 $E$ 为提升矩阵、$C$ 为 Cartan 矩阵，则 $C = D^T E$；重数互反写作 $Delta_K E = D Delta_k$，对称化形式为 $Delta_k C = E^T Delta_K E$，其中 $Delta_K$ 与 $Delta_k$ 是以单模自同态代数的维数为对角元的对角矩阵。因此 $Delta_k C$ 对称且正定，$det C > 0$；若所有单模都是绝对单的，则 $C = D^T D$。
]

#example[二进的 $C_2$ 模系统][
对 $(bb(Q)_2, bb(Z)_2, bb(F)_2)$ 与 $C_2$，平凡与符号两个 $bb(Q)_2[C_2]$-不可约模都约化为平凡的 $bb(F)_2[C_2]$-模，故 $D = mat(delim: "(", 1, 1)$，$C = D^T D = mat(delim: "(", 2)$，$det C = 2$，而 $e([bb(F)_2[C_2]]) = [bb(Q)_(2, "triv")] + [bb(Q)_(2, "sgn")]$。
]

#definition[Garsia–Haiman 模][
设 $mu$ 为 Young 图，其格子为 $(r_1, c_1), dots, (r_n, c_n)$，$n = abs(mu)$。在 $bb(Q)[X, Y]$ 中令 $Delta_mu = det(x_i^(r_j) y_i^(c_j))_(i, j)$，并定义零化理想 $frak(I)_mu = lr(\{ f | f(partial_X, partial_Y) Delta_mu = 0 \})$、商模 $cal(H)_mu = bb(Q)[X, Y] / frak(I)_mu$ 以及调和导数空间 $D_mu = lr(\{ f(partial_X, partial_Y) Delta_mu | f in bb(Q)[X, Y] \})$。映射 $f + frak(I)_mu mapsto f(partial_X, partial_Y) Delta_mu$ 给出 $cal(H)_mu$ 与 $D_mu$ 的 $bb(Q)$-线性同构；$cal(H)_mu$ 带对角 $frak(S)_n$-作用与 $(X, Y)$-双分次。
]

#theorem[Haiman 的双分次 Frobenius 级数定理][
对每个 Young 图 $mu$，$cal(H)_mu$ 的双分次 Frobenius 级数等于 Haglund 的组合变换 Macdonald 多项式 $tilde(H)_mu(Z; q, t) = sum_sigma q^("inv"(sigma)) t^("maj"(sigma)) product_(u in mu) z_(sigma(u))$，其中求和遍历 $mu$ 的填充，逆序统计量与主指标统计量分别由 Haglund 的攻击逆序对与下降集给出。因此变换 Macdonald 多项式的 Schur 展开系数非负，并且 $dim_bb(Q) cal(H)_mu = n!$，$cal(H)_mu$ 作为 $frak(S)_n$-表示同构于左正则表示，其特征在非单位元处为零。
]

作为特例，删去一个可移角所得 Young 图的调和导数空间维数为 $n!$，这正是 Bergeron–Garsia 关于 $k$ 个可移角的交空间维数 $n! / k$ 猜想在 $k = 1$ 时的情形。

在 Coxeter 系 $(W, S)$ 中，对字 $omega = (s_(i_1), dots, s_(i_r))$ 与子表达式 $sigma$，逐位判断所选字母是否为相应后缀部分积的左降，得到四种步型 $U_1, U_0, D_1, D_0$；各步缺陷 $delta_k in lr(\{ -1, 0, 1 \})$ 之和 $d(omega, sigma)$ 给出缺陷 Laurent 多项式 $Delta_(omega, x)(v) = sum_(pi(omega, sigma) = x) v^(d(omega, sigma))$。在以 $v^(-1) - v$ 为参数的 Iwahori–Hecke 代数中，令 $underline(H)_s = H_s + v$ 并取乘积 $underline(H)_omega = underline(H)_(s_(i_1)) dots.c underline(H)_(s_(i_r))$，即得 Bott–Samelson 元。Bruhat 偏序局部有限，Bruhat $R$-多项式 $R_(x, y)$ 由 $overline(H_y)$ 在标准基下的系数给出，而 Kazhdan–Lusztig 多项式 $P_(x, w)$ 是带符号核 $(-1)^(ell(y) - ell(x)) R_(x, y)$ 在关联代数中的左 Kazhdan–Lusztig 元。

对每个 Cartan–Killing 型，根的个数等于秩与 Coxeter 数之积。坏素数即 Springer–Steinberg 挠素数：$A_n$ 没有，$B_n, C_n, D_n$ 为 $2$，$E_6, E_7, F_4, G_2$ 为 $2, 3$，$E_8$ 为 $2, 3, 5$；素数 $p$ 是好特征当且仅当它超过相应的数值界。Juteau–Mautner–Williamson 的奇偶倾斜界依次为 $1$（$A_n$）、$2$（$B_n, D_n$）、$n$（$C_n$）、$3$（$E_6, F_4, G_2$）、$19$（$E_7$）与 $31$（$E_8$），对有限族则取上确界。

最后转向 Galois 变形。设 $R$ 为 $k$-代数，$I$ 为理想，Mazur 的约化切空间是 $I / I^2$ 的 $k$-线性对偶。若 $f : S -> R$ 是满的 $k$-代数同态且 $f^(-1)(J) = I$，则 $I / I^2 -> J / J^2$ 满，其对偶拉回为单射，像恰为该核的零化子；维数公式为 $dim_k (I / I^2) = dim_k (J / J^2)^(*) + dim_k ker(I / I^2 -> J / J^2)$。由 $2 times 2$ 辛矩阵恒等式 $M^T J_2 M = (det M) J_2$，奇极化 Euler 特征恒等式化为 $h^1 = h^2 + d dot m (m + 1) / 2$，右端的增量即极化切空间的过剩维数。在模性提升中，Hasse–Weil 迹集 $cal(A)(N_q, t) = lr(\{ a in bb(Z) | abs(a) <= 2 N_q, a^2 <= 4 N_q, t divides N_q + 1 - a \})$ 给出单素数处的新形式消去判据，而 Hecke 等变的 Jacquet–Langlands 嵌入把四元数形式空间同构到 Hilbert 模形式的新形式子空间。
