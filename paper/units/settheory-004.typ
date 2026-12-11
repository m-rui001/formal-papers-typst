== 累积层级、反射与组合集合论

#definition[层级、编码、坍缩与模型结构][
将基数与其初始序数等同。对序数 $alpha$ 递归定义 $V_0=emptyset$、$V_(alpha+1)=cal(P)(V_alpha)$，极限处 $V_lambda=union.big_(beta<lambda)V_beta$；令 $t_0=0$、$t_(k+1)=2^(t_k)$，Ackermann 编码由强递归定义为 $op("ack")(m)=\{op("ack")(n) | n<m,\ op("bit")(m,n)=1\}$，其中 $op("bit")(m,n)$ 是 $m$ 的二进制展开第 $n$ 位。再令 $U_0(x)=x$、$U_(n+1)(x)=union.big U_n(x)$、$op("tc")(x)=union.big_(n<omega)U_n(x)$，并对基数 $kappa$ 定义 $H_kappa=\{x | op("card")(op("tc")(x))<kappa\}$。

称二元关系 $r$ 外延，如果 $forall a,b,\ (forall c,\ r(c,a)<=>r(c,b))=>a=b$。若 $r$ 良基且每个前驱类都是集合，其 Mostowski 坍缩由 $pi_r(a)=\{pi_r(b) | r(b,a)\}$ 定义，载体为集合 $A$ 时令 $M_r=\{pi_r(a) | a in A\}$。设 $(cal(U),in)$ 为满足 $"ZF"^-$ 的环境，以内部 von Neumann 序数为指标定义 $R(alpha,A)=op("tc")(A) union union.big_(beta in alpha)cal(P)(R(beta,A))$ 与 $op("WF")(A)=union.big_(alpha in op("Ord"))R(alpha,A)$。类或集合继承成员关系诱导的结构，若该结构对所有一阶公式保持真值，便称为初等子模型。Grothendieck 宇宙是传递集，并对无序对、幂集以及以自身成员为指标的并封闭。

设 $alpha$ 为无限集合。自由理想 $cal(I)subset cal(P)(alpha)$ 对二元并及子集封闭，包含所有有限集而不含 $alpha$；其正部为 $cal(I)^+=\{A subset alpha | A in.not cal(I)\}$。经典方形原理 $op("Sq")_lambda$ 要求对每个极限序数 $alpha<lambda^+$ 指定序型不超过 $lambda$ 的闭无界集 $C_alpha subset alpha$，并在极限点 $beta$ 处满足 $C_beta=C_alpha inter beta$；参数化原理 $op("Sq")_lambda(chi)$ 只考虑满足 $chi<=op("cf")(alpha)$ 的极限序数。弱 Mahlo 基数是不可数正则基数且其下的正则初始序数构成平稳集，Mahlo 基数还要求为强极限基数。
]

#theorem[累积层级、坍缩与相对构造][
对每个有限 $k$，$op("ack")$ 将满足 $n<t_k$ 的自然数双射到 $V_k$，成员关系由 $op("ack")(n) in op("ack")(m)<=>op("bit")(m,n)=1$ 刻画，按位或与按位与分别对应并与交，且 $op("ack")(bb(N))=V_omega=H_(aleph_0)$。每个 $H_kappa$ 都是传递集，序数秩为 $kappa$，并对分离、任意并和差封闭；无限基数情形还对无序对及笛卡尔积封闭。无限基数时幂集封闭当且仅当 $kappa$ 是强极限基数，$H_kappa$-指标并封闭当且仅当 $kappa$ 正则，而且 $op("card")(H_kappa)=op("sup")_(mu<kappa)2^mu$。又有 $H_kappa=V_kappa<=>forall alpha<kappa,\ op("preBeth")(alpha)<kappa$，故强不可达基数给出 $H_kappa=V_kappa$。

坍缩 $pi_r$ 单射当且仅当 $r$ 外延，此时它给出 $r$ 与 $M_r$ 上成员关系的同构并满足递归方程的唯一性；传递集之间的成员关系同构只能是恒等映射。相对层级满足 $R(0,A)=op("tc")(A)$、$R(alpha+1,A)=cal(P)(R(alpha,A))$ 及非零极限处的 $R(lambda,A)=union.big_(beta<lambda)R(beta,A)$。类 $op("WF")(A)$ 是包含 $A$ 的传递 $"ZF"^-$ 模型；环境满足选择公理时它也满足选择公理。
]

#theorem[反射、宇宙与初等模型][
基本集合关系与运算以及传递性、序数性在传递类与整个宇宙之间具有 $Delta_0$ 绝对性。任给可数集合 $S$，存在基数为 $aleph_0$ 的传递集 $M$ 及初等嵌入，其像包含 $S$。若 $Theta$ 为正则基数且 $aleph_0<=mu<Theta$，每个基数不超过 $mu$ 的种子都可扩充为基数恰为 $mu$ 的 $H_Theta$ 的初等子模型；包含给定可数种子的可数初等子模型构成闭无界族。

Grothendieck 宇宙恰为 $emptyset$、$V_omega$，或强不可达基数 $kappa$ 对应的 $V_kappa$；“每个集合属于某个宇宙”等价于强不可达基数无界。每个极限序数 $alpha>omega$ 的 $V_alpha$ 满足 $"ZC"$，而强不可达阶段及提升所得宇宙满足完整 $"ZFC"$。
]

#theorem[自由理想与方形原理][
非空自由理想族的交仍为自由理想。自由理想极大当且仅当每个集合或其补集属于该理想，极大自由理想的对偶滤子是超滤子。Sierpiński 定理断言自由理想具有 Cantor 空间 Baire 性质当且仅当其特征像为贫集，因此极大自由理想不具有 Baire 性质。

$op("Sq")_lambda$ 等价于在所有小于 $lambda^+$ 的极限序数上存在相干闭无界序列；参数化原理随 $chi$ 增大而减弱，当 $chi<=aleph_0$ 时与经典方形原理等价。$op("Sq")_(aleph_0)$ 与 $op("Sq")_lambda(lambda)$ 均在 $"ZFC"$ 中成立，而在 $V=L$ 下所有经典及参数化方形原理均成立。弱 Mahlo 基数必为极限基数，Mahlo 基数必为强不可达基数。Devlin 判据断言：若 $op("Sq")_kappa$ 在环境中失败，则 $kappa^+$ 在 $L$ 中是 Mahlo 基数。
]

#proof[
对二进制位、有限层级和迭代并作归纳，可得到 Ackermann 编码、传递闭包及 $H_kappa$ 的基数与闭包性质；Mostowski 坍缩的结论来自良基递归唯一性，传递集的刚性由对秩归纳得到，相对层级及其模型性质则由递归方程和内部集合运算的封闭性验证。反射结论由 Skolem 壳的闭无界性得到，初等模型由向下 Löwenheim–Skolem 定理和坍缩构造给出，宇宙分类则先证明宇宙等于其秩对应的累积阶段。理想部分使用 Zorn 引理、逐坐标翻转的拓扑零一法则及无界块长构造；方形原理的正面情形由适当余终数的闭无界集给出，Devlin 判据则将有界相干系统与 $L$ 的精细结构结合。
]

#corollary[典型阶段与边界][
对有限基数 $n$，$H_n=V_n$ 当且仅当 $n<=3$；例如 $V_3 in V_4$ 但 $V_3 in.not H_4$。阶段 $V_omega=H_(aleph_0)$ 可数且缺少无穷集，$V_(omega+omega)$ 是满足 $"ZC"$ 而不满足 $"ZFC"$ 的典型模型。
]
