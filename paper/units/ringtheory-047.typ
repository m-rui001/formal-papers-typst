== 非交换 Ore 局部化与 Goldie 商环

设 $R$ 为结合幺环，$S$ 为其乘法子幺半群，并记 $R^0$ 为双边非零因子组成的子幺半群。
#definition[左分母集与 Ore 局部化][称 $S$ 正则，若 $S subset.eq R^0$；称其满足左 Ore 条件，若对任意 $a in R$、$s in S$，存在 $a' in R$、$s' in S$ 使 $s' a=a' s$。令 $T_l(S)=lr(\{r in R | exists s in S, s r=0\})$，$T_r(S)=lr(\{r in R | exists s in S, r s=0\})$。若 $0 in.not S$、$S$ 满足左 Ore 条件且 $T_r(S) subset.eq T_l(S)$，则称 $S$ 为左分母集；其左 Ore 局部化记为 $R[S^(-1)]$。]

典范同态 $iota:R -> R[S^(-1)]$ 的核恰为双边理想 $T_l(S)$，故它在 $T_l(S)=lr(\{0\})$ 时为单射；正则左 Ore 子幺半群总满足此条件。任何把 $S$ 映为可逆元的环同态均唯一延拓到局部化。有限分式族可清去公共左分母；正则左 Ore 局部化保持整环性和左 Noetherian 性，右 Ore 条件成立时亦为右局部化。

对左 $R$-模 $M$，若子模 $E$ 与每个非零子模都有非零交，则称 $E$ 本质。
#definition[Goldie 维数与 Goldie 环][模 $M$ 的 Goldie 一致维数 $op("udim")_R(M)$ 是使 $M$ 含有 $n$ 个上确界独立（每个成员与其余成员之和交为零）的非零子模的 $n$ 的上确界。非零模称为一致模，若其每个非零子模均本质；这等价于任意两个非零子模相交。没有无限独立子模族时称 $M$ 具有有限 Goldie 维数。环 $R$ 称为左 Goldie 环，若 $R$ 作为左模具有有限 Goldie 维数且左零化子理想满足升链条件。元素 $m$ 的左零化子若在左正则模中本质，则 $m$ 属于奇异子模 $Z(M)$；$Z(M)=bot$ 时称 $M$ 非奇异。]

一致维数等于一当且仅当模为一致模，有限直和与有限直积的维数可加，Noetherian 模具有有限 Goldie 维数。对整环，左 Ore 条件等价于左正则模一致；特别地，左 Noetherian 整环是左 Ore 整环。半素环若满足左零化子升链条件，则它左非奇异。

#lemma[正则元引理][半素左 Goldie 环的左理想是本质的，当且仅当它含有正则元。]
#proof[双重零化子的反序对应与半素性排除非零奇异理想。有限 Goldie 维数保证单射自同态的像本质；对乘法自同态应用此事实即得正则元。]

#theorem[Goldie 第一、第二定理][若 $R$ 为半素左 Goldie 环，则 $R^0$ 满足左 Ore 条件，经典左商环 $Q(R)=R[(R^0)^(-1)]$ 是半单阿廷环；反之，在 $R^0$ 处具有半单左 Ore 局部化的环必为半素左 Goldie 环。若 $R$ 为素左 Goldie 环，则 $Q(R)$ 是单阿廷环，且 $Q(R) tilde.eq M_n(D)$，其中 $n>=1$，$D$ 为除环；反之，在 $R^0$ 处具有单阿廷左 Ore 局部化的环是素左 Goldie 环。]
#proof[正则元定理给出 $R^0$ 的 Ore 性质；有限维数和零化子条件推出半单性。素情形再由 Wedderburn–Artin 分解；逆向由无挠局部化恢复半素性与 Goldie 条件。]

对任意子集 $T$，普遍局部化 $R chevron.l T^(-1) chevron.r$ 是自由环对双边逆关系取商所得的环，具有使 $T$ 中元素皆可逆的泛性质；记 $S_l(R)$ 为所有正则左 Ore 子幺半群的上确界，并令 $Q_l(R)=R[S_l(R)^(-1)]$。
#theorem[泛局部化与最大商环][若 $S$ 为左分母集，则 $R chevron.l S^(-1) chevron.r tilde.eq R[S^(-1)]$，且普遍局部化映射的核为 $T_l(S)$。若 $S$ 为不含零且同时满足左右 Ore 条件的子幺半群，令 $frak(a)_S=lr(\{r in R | exists s,t in S, s r t=0\})$，则 $S$ 在 $R/frak(a)_S$ 中的像为正则双侧分母集，且普遍局部化典范同构于该商环的 Ore 局部化，故 $S$ 可局部化。当 $R$ 非平凡时，$S_l(R)$ 是最大的正则左分母集；$Q_l(Q_l(R)) tilde.eq Q_l(R)$，且 $q in Q_l(R)$ 可逆当且仅当 $q=t/s$，其中 $s,t in S_l(R)$。此外，$Q_l(R)$ 半单当且仅当 $R^0$ 满足左 Ore 条件且 $Q(R)$ 半单；若 $R^0$ 满足左 Ore 条件，则 $Q_l(R) tilde.eq Q(R)$。]
#proof[自由环商给出泛性质，Ore 等价关系识别两类分式，核由挠理想计算。最大集的极大性来自乘积和 Ore 方程的封闭性，泛性质给出幂等性及单位刻画。]

局部化还与理想扩张和商相容：局部化中的左理想先收缩再扩张即复原。正规元 $z$ 满足 $z R=R z$；不含零的正规元子幺半群是双侧 Ore 集。素环中，高度一素双边理想是非零且其下仅有零素理想的素理想；若由一族正规元生成的左局部化为单环，则它们由该族中的元素生成。中心正则分母集下，分式位于中心当且仅当分子位于中心；$R[X]$ 对 $X$ 的幂局部化即得 Laurent 多项式环。中心变量多项式环保持左 Ore 整环性；自伴分母集延拓星运算，中心且 $H$-不变的分母集延拓 Hopf 模代数作用。在右 Noetherian 的 Ore 整环中，每个 $q in Q(R)$ 的导子右理想 $I_R(q)=lr(\{r in R | q iota(r) in iota(R)\})$ 非零；左右遗传且左右 Noetherian 的素整环中，非零右理想的商模为阿廷模。

若加法映射 $delta$ 满足 $delta(r s)=sigma(r)delta(s)+delta(r)s$，则称其为 $sigma$-导数。
#corollary[斜多项式与斜分式域][标准斜多项式扩张满足关系 $x iota(r)=iota(sigma(r))x+iota(delta(r))$，以单项式幂为自由左模基，并对满足同一换位关系的元素具有泛性质。若 $delta=0$、$sigma$ 满射且 $R$ 左 Noetherian，则 $R[X;sigma]$ 左 Noetherian。若 $R$ 为左右 Noetherian 整环且 $theta$ 为自同构，则 $R[X;theta]$ 为左右 Ore 整环，其左右斜分式域典范同构。对除环 $D$，$D[X;theta]$ 与 $D(X;theta)$ 嵌入斜 Laurent 级数环；负幂项消失且常数项非零的因果级数，其逆仍为因果级数。]
#proof[基与泛性质由单项式系数的唯一展开得到；Noetherian 性由斜次数滤过和 Hilbert 基论证推出。分式域结论结合斜 Hilbert 基定理与 Goldie 左右 Ore 定理，级数嵌入则由局部化的泛性质得到。]
