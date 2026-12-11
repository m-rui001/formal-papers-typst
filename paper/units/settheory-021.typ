== 投射决定性、构造宇宙与 Jensen 精细结构

设 $omega^omega$ 为 Baire 空间；对支付集 $A subset.eq omega^omega$，两位玩家轮流选取自然数，所得序列决定胜负，若某位玩家有必胜策略，则称 $A$ 是决定的。

#definition[投射集合与点类决定性][在拓扑空间 $X$ 中，若存在 $n >= 1$ 使 $A in bold(Sigma)^1_n(X)$，则称 $A$ 为投射集。点类 $Gamma$ 的决定性是指每个属于 $Gamma$ 的 Baire 支付集都是决定的；投射决定性要求所有投射支付集均被决定。]

#theorem[Suslin 定理与展开完美集定理][在波兰空间 $X$ 上，$A$ 为 Borel 集当且仅当 $A in bold(Delta)^1_1(X)$。对每个 $k$，$bold(Pi)^1_k$-决定性等价于 $bold(Sigma)^1_k$-决定性。若点类 $Gamma$ 对连续原像及与闭集的交封闭，且其中所有集合均被决定，则每个 $A in Gamma$ 至多可数，或存在嵌入 $2^omega arrow.r.hook A$；后一情形的基数等于连续统。特别地，投射决定性推出投射集的完美集二分，开集也满足该二分。]

#proof[Suslin 部分把 Borel 运算编码为解析集及其补集之间的运算。反向的完美集论证把分离问题写成闭解缠博弈，并把解缠树上的必胜策略经投影推送回原树。点类的封闭性随即给出投射情形，开集情形则由开 Boolean 组合的决定性得到。]

#definition[可测基数、Woodin 基数与构造层级][不可数基数 $kappa$ 称为可测的，如果其上存在 $kappa$-完备的非主超滤子。序数 $delta$ 称为 Woodin 的，如果对每个 $f:delta -> delta$，存在 $kappa < delta$ 使 $f$ 在 $kappa$ 下封闭，并存在临界点为 $kappa$ 的初等嵌入 $j:V -> M$ 及序数 $eta$，使 $j(f)(kappa)=eta$ 且 $V_eta subset M$。构造实数层级由 $L_0(bb(R))=omega union lr(\{c(x) | x in omega^omega\})$、$L_(alpha+1)(bb(R))="Def"(L_alpha(bb(R)))$ 及极限层取并定义，其并记为 $L(bb(R))$；相对构造层级满足 $L_0[A]=emptyset$、$L_(alpha+1)[A]="Def"_A(L_alpha[A])$，极限层取并，其中 $"Def"_A(x)$ 是由带一元谓词 $A$ 的公式在 $(x,in,A inter x)$ 中定义的子集所成集合。称 $x^\#$ 存在，如果存在非平凡的初等自嵌入 $j:(L[x],in,x) arrow.r.hook (L[x],in,x)$，其临界点 $kappa$ 固定所有 $xi<kappa$ 而 $kappa in j(kappa)$。]

记 $J_alpha$ 为 Jensen 精细结构层级。

#theorem[大基数、内模型与精细结构的主要性质][每个可测基数都是正则的强极限基数，因而强不可达，并且严格大于所有 $aleph_n$ 及 $aleph_omega$；每个 Woodin 基数都是正则的强极限基数和强不可达基数，其下方有共尾多个可测基数，并且它恰为这些可测基数的上确界，故 $aleph_omega$ 及后继基数既不可测，也不是 Woodin 基数。对任意类 $A$，$L[A]$ 是连续累积的层级，对基本集合运算封闭并满足相对化概括，因而是 ZF 的真类内模型，$L(bb(R))$ 亦然；实数 $x$ 的编码属于 $L[x]$，且已在第 $omega+1$ 层出现；$L(bb(R))$ 内的相对化决定性等价于所有编码属于 $L(bb(R))$ 的 Baire 支付集均被决定。若 $alpha>0$ 且 $n>=1$，则 $Sigma_n$-收集原则把逐点存在的见证收集为 $J_alpha$ 中的一个界集；若该原则失败，则存在固定有限参数，使 $J_alpha$ 上每个一阶公式都等价于一个 $Sigma_n$ 公式；两种情形均给出 $Sigma_n$ 均匀化，即 $J_alpha$ 上每个 $Sigma_n$ 二元关系都有 $Sigma_n$ 可定义的均匀化函数。]

#proof[正则性和强极限性由超滤子的完备性及其超滤幂得到；Woodin 情形则对每个函数选取相应的闭包序数和嵌入，再由这些嵌入的临界点构造其下方的可测基数。连续性、基本运算封闭及反射原理给出相对化概括，从而建立内模型性质；实数、支付集和策略的规范编码直接给出层级归属及相对化决定性的等价。收集原则失败时，失败集合提供共尾的阶段族，使所有公式坍缩到 $Sigma_n$；成立时前束化把见证压缩为单个存在量词，再按 Jensen 阶段取极小见证即得均匀化。]
