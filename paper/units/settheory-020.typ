== 决定性、构造宇宙与 Jensen 精细结构

设 $A$ 为非空离散字母表，$A^+$ 表示非空有限词全体。

#definition[Banach–Mazur 星游戏][两名局中人轮流选择 $A^+$ 中的词，并将所选词依次连接成序列 $x in A^(bb(N))$。在星游戏 $G^(\*\*)(A,B)$ 中，局中人 I 以 $x in B$ 获胜。对有限词 $u$，局部化游戏把结局集换成由 $u$ 前置所得到的集合，记为 $B_u$。]

#theorem[Banach–Mazur 定理与翻转障碍][局中人 II 在 $G^(\*\*)(A,B)$ 中有必胜策略，当且仅当 $B$ 是贫集；局中人 I 有必胜策略，当且仅当存在非空有限词 $u$，使词柱 $C_u$ 与 $B$ 的差为贫集。若对每个 $u$，游戏 $G^(\*\*)(A,B_u)$ 均决定，则 $B$ 具有 Baire 性质；开集和闭集的所有局部化游戏均在 ZFC 中决定。反之，若 $E subset.eq 2^(bb(N))$ 对每个坐标翻转都满足
$ z^((n)) in E arrow.l.r.double z in.not E, $
则 $E$ 不具有 Baire 性质，因而至少一个局部化星游戏不可决定。这样的 $E$ 在 ZFC 中存在。]

#proof[把必胜策略表示为修剪树，并将失败分支分解为可数个无处稠密集，可得到贫集与策略之间的对应；反向构造则逐段选择词使结局避开给定贫集。局部化后应用词柱的 Baire 范畴论证即得判别准则。对于翻转集，有限坐标翻转的轨道在 Cantor 空间中稠密，逐次翻转会迫使 $E$ 及其补集在同一词柱中同时余贫；再从每个有限翻转轨道选取代表即可构造所需集合。]

#definition[修剪树与覆盖][修剪树 $T$ 的每个节点都有合法延伸，其主体 $[T]$ 由所有无限分支组成；树内开、闭集分别由主体上的相对拓扑定义。$T_1$ 对 $T_0$ 的一个 $k$-覆盖是保持合法着法的逐字母投影，它在长度不超过 $2k$ 的节点上为双射，并带有相互一致的着法提升。恒等覆盖、覆盖对深度的单调性以及覆盖的复合均成立；一列 $(k+n)$-覆盖还可取修剪逆极限。]

覆盖将决定性向前推送。对解析集，可取树 $T$ 使其纤维树 $T_x$ 的良基性刻画其补集。

#theorem[Martin 决定性定理][每个修剪树上的树内开集均决定。任意树内闭集都可经某个 $k$-覆盖拉回为既开又闭集；更一般地，Baire 空间中任意 Borel 集沿树连续映射的逆像都具有这种解缠性质。因此每个 Borel 集在 ZFC 中决定。若存在可测基数，则每个解析集也决定。]

#proof[闭解缠树利用单调集合算子的最小不动点，把闭结局的成员关系转化为有限阶段可见的信息，从而得到闭集的开闭拉回。可数并由 $(k+n)$-覆盖的逆极限处理，再作 Borel 归纳即可覆盖全部 Borel 集；结合修剪树上的开集决定性及覆盖转移便得 Borel 决定性。解析情形先用 Kleene–Brouwer 顺序线性化纤维树，再把良基性展开成带序数见证的闭游戏；可测基数给出正规超滤子及 Rowbottom 不可辨元，使闭游戏中的策略能转移回原游戏。]

#definition[Jensen 层级与精细结构][令 $op("rud")$ 表示由十七个二元基运算生成的传递初等闭包，这些运算包括配对、并、差、笛卡尔积、定义域、值域、逆转、投影、关系复合与像。Jensen 层级由
$ J_0=emptyset, quad J_(alpha+1)=op("rud")(J_alpha union lr(\{J_alpha\})), quad J_lambda=union.big_(beta<lambda)J_beta $
递归定义。同步构造的 $S_nu$ 层级带有典范严格良序 $<_nu$，并满足 $S_(omega dot alpha)=J_alpha$。Lévy 层级以 $Delta_0$ 公式为底层，交替添加无界量词；带结构中参数的 $Sigma_n$、$Pi_n$ 可定义性给出 $Sigma_n$-投射 $rho_n(M)$，即最小的 $rho<=op("rank")(M)$，使某个 $Sigma_n(M)$ 可定义的 $A subset.eq rho$ 不属于 $M$；若不存在则取 $op("rank")(M)$。带谓词的严格 $Sigma_1(A)$-Skolem 闭包及其逐次约化塔构成后续精细结构分析的基本工具。]

这些基运算、一步闭包、典范顺序延拓、$S$ 序列以及公式和有限赋值的 Gödel 编码均可用 $Delta_0$ 公式组合，其真值在传递类中绝对。特别地，每个内模型都包含所有 Jensen 层 $J_alpha$。Gödel 层级则由 $L_(alpha+1)=op("Def")(L_alpha)$ 及极限处取并定义。

非平凡初等自嵌入 $L arrow.r L$ 的存在记作 $0^\#$ 存在；它等价于存在具有临界点的此类嵌入，也等价于临界点至少为 $omega_1^L$。另一方面，$op("Diamond")_kappa(S)$ 以一个在 $S$ 上平稳地猜中所有 $X subset.eq kappa$ 的序列为定义，并蕴含 $2^(<kappa)=kappa$；特别地，$op("Diamond")_(omega_1)(omega_1)$ 蕴含连续统假设。

对基数 $kappa$，$op("Box")_kappa$ 断言对每个极限序数 $alpha in (kappa,kappa^+)$，存在闭无界集 $C_alpha subset.eq alpha$，使 $op("otp")(C_alpha)<=kappa$，且若 $beta$ 是 $C_alpha$ 的极限点，则 $C_beta=C_alpha inter beta$。

#theorem[Jensen 精细结构与构造宇宙][各层 $J_alpha$ 传递、单调且在 $alpha>0$ 时对初等运算封闭；并且 $J_1=V_omega=L_omega$、$op("rank")(J_alpha)=omega dot alpha$，而 $abs(J_alpha)=op("max")(aleph_0,abs(alpha))$。有界公式的反射层构成闭无界类，$J$ 是 ZF 的内模型。若 $M$ 传递且 $pi:(M,in) arrow.r (J_alpha,in)$ 为 $Sigma_1$-初等嵌入，则存在唯一的 $beta<=alpha$ 使 $M=J_beta$；典范 Skolem 包的 Mostowski 坍缩也落在某个 Jensen 层中。对每个 $n>=1$，标准参数 $p_n(J_alpha)$ 是字典序最小的严格递减序数表，其 $Sigma_n$-Skolem 包覆盖 $J_alpha$。Gödel 与 Jensen 的构造宇宙满足 $L=J$；无参数 $Sigma_1$ 公式定义 $L$ 上的典范全局良序，故 $L$ 是 ZFC 的内模型并满足 GCH。若 $V=L$，则对每个基数 $kappa$ 均有 $op("Box")_kappa$。]

#proof[基运算的 $Delta_0$ 编码给出 $S$ 层级的递归证书，并证明其阶段、顺序及累积序列属于相应 Jensen 层；公式与真值的集合论编码则保证可定义幂集和所有构造层均包含于任意内模型，由此得到 $L=J$。以典范顺序选取最小见证可定义全局良序并验证选择公理；Skolem 包坍缩、凝聚以及 Cantor 对角论证共同给出 GCH。对于方块原理，先取奇异化层并沿约化塔确定 $Sigma_1(A)$-奇异化指标，再用严格 Skolem 包、向上延拓和凝聚按投射与极限性质分三种情形构造闭无界集。乘法不可分解序数及 Cantor 正规形保证所得序列最终相容且序型小于 $alpha$，纯序数约化遂将其组装为 $op("Box")_kappa$。]
