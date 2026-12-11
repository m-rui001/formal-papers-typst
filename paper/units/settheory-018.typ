== 可能余终数理论与覆盖定理

#definition[Shelah 钻石序列][
设 $kappa,lambda$ 为基数。称序列 $cal(C)=chevron.l cal(C)_gamma colon gamma<lambda chevron.r$ 为 $(kappa,lambda)$ 处的 Shelah 钻石，如果每个 $cal(C)_gamma$ 的基数小于 $lambda$，且其中每个 $A$ 都是 $gamma$ 的子集并满足 $abs(A)<kappa$。对每个 club $C subset lambda$，存在 $alpha in C$ 满足 $op("cf")(alpha)=kappa$，以及 $alpha$ 中的相对 club $D subset C inter alpha$，使得 $op("otp")(D)=kappa$，并且对每个 $xi<alpha$，存在 $gamma<alpha$ 使 $D inter xi in cal(C)_gamma$。
]

#theorem[钻石序列的存在性][
若 $kappa,lambda$ 均为正则基数，且 $kappa^{++}<lambda$，则存在 $(kappa,lambda)$ 处的 Shelah 钻石。特别地，$(aleph_0,aleph_3)$ 处存在这样的序列。
]
#proof[
由正则基数上的 club 猜测定理取得相应的猜测序列，再在每个阶段收集阶型为 $kappa$ 的相对 club 的有界初段。条件 $kappa^{++}<lambda$ 保证各阶段所得集合族的基数仍小于 $lambda$。
]

#definition[PCF 的基本对象][
设 $iota$ 为指标集，$a=chevron.l a_i colon i in iota chevron.r$ 为正则基数族，并记 $P_a=product_(i in iota) a_i$。超滤子 $U$ 的对偶理想为 $I_U=lr(\{B subset iota | iota without B in U\})$；反过来，每个极大理想也唯一确定一个超滤子。模 $U$ 的真余终数记作 $op("tcf")(P_a/I_U)$，并定义
$ op("pcf")(a)=lr(\{mu | exists U, op("tcf")(P_a/I_U)=mu\}) $，
以及
$ op("pcf")(a|B)=lr(\{mu | exists U, B in U and op("tcf")(P_a/I_U)=mu\}) $。
若对每个 $i$ 都有 $abs(iota)<a_i$，则称 $a$ 为渐进正则族。

严格与弱 PCF 理想分别定义为
$ J_(<lambda)[a]=lr(\{B subset iota | forall mu in op("pcf")(a|B), mu<lambda\}) $，
$ J_(<=lambda)[a]=lr(\{B subset iota | forall mu in op("pcf")(a|B), mu<=lambda\}) $。
对理想 $J$，令 $f=_J g$ 表示其不一致点集属于 $J$，并令 $f<_J g$ 表示 $lr(\{i | not(f_i<g_i)\}) in J$。函数 $g$ 是序列 $chevron.l f_alpha colon alpha<delta chevron.r$ 的模 $J$ 精确上界，是指每个 $f_alpha<_J g$，且每个 $h<_J g$ 都对某个 $alpha$ 满足 $h<_J f_alpha$。类似地，$lambda$-尺度是在指定集合上模 $J$ 严格递增且余终的序列。若 $J_(<=lambda)[a]$ 等于由 $J_(<lambda)[a]$ 与主理想 $chevron.l B chevron.r$ 生成的理想，则称 $B$ 是 $lambda$ 在 $a$ 上的 PCF 生成元。

此外，称 $eta$ 具有参数为 $(mu,theta)$ 的覆盖族，是指存在子集族 $cal(F)$，其基数至多为 $mu$，每个成员的大小小于 $eta$，且每个大小至多为 $theta$ 的子集都包含于某个成员中。正则指标指代表某个不可数正则基数的序数指标；集合 $A$ 上的回归支配族是至多 $mu$ 个回归函数组成的族，使每个可数集 $S subset A$ 上的回归函数都被其中某个函数在 $S$ 的正则指标上最终严格支配。可数子集偏序集记作 $[lambda]^(<=omega)$，按包含关系排序。
]

#theorem[精确上界、生成元与尺度][
对任意正则基数族 $a$ 和超滤子 $U$，模 $U$ 的真余终数存在且唯一。对真理想 $J$ 和正则基数 $lambda$，$op("tcf")(P_a/J)=lambda$ 当且仅当存在长度为 $lambda$ 的模 $J$ 严格递增序列，以坐标函数 $i mapsto a_i$ 为精确上界。

若 $lambda$ 正则、每个 $a_i$ 非零，且 $g$ 是严格递增 $lambda$-序列模 $J_(<lambda)[a]$ 的精确上界并逐点不超过 $a$，则等值集 $B=lr(\{i in iota | g_i=a_i\})$ 属于 $J_(<=lambda)[a]$；若此外 $B in.not J_(<lambda)[a]$，则 $lambda$ 是 $op("pcf")(a|B)$ 的最大元。若存在集合族 $B_mu$，使每个真余终数为 $mu$ 的超滤子都含有 $B_mu$，则有限多个这样的集合覆盖 $iota$。结合各 PCF 值的生成元与超滤子紧致性，可得最大 PCF 值的存在准则。

现设 $a$ 为渐进正则族，则每个 $mu in op("pcf")(a)$ 都满足 $abs(iota)<mu$，且 $J_(<=lambda)[a]=J_(<lambda^+)[a]$。若每个 $a_i$ 还大于 $op("max")lr(\{aleph_0,abs(iota)^+\})$，由尺度递归定义的严格、弱尺度理想分别与上述两个 PCF 理想重合；仅在渐进条件下，相应的严格与弱有界性仍成立。每个 $lambda in op("pcf")(a)$ 都有生成元，每个属于弱理想但不属于严格理想的集合上都有 $lambda$-尺度。非空渐进正则族的 $op("pcf")(a)$ 有最大元，并且
$ op("cof")(P_a)=op("max")op("pcf")(a) $；
在最大元处还可取一个模严格理想、同时逐点余终的尺度。每个 $S subset iota$ 都由有限多个属于 $op("pcf")(a|S)$ 的生成元覆盖。
]
#proof[
尺度理想由超限递归构造。钻石序列使任意长度 $lambda$ 的序列能逐点抬高为模 $J_(<lambda)[a]$ 严格递增并服从猜测的序列，其水平集随后稳定。按指标基数的一次、二次和三次后继划分坐标：大坐标使用钻石序列，小坐标使用尺度递归及 club 上逐坐标最小上确界。所得生成元配合超滤子紧致性给出有限覆盖与最大元，而逐点余终尺度给出乘积的余终数。
]

例如，可数族 $a_n=aleph_(n+1)$ 是渐进正则族；它的每个 PCF 值都有生成元，且其乘积余终数等于最大 PCF 值，无须对 $2^(aleph_0)$ 作额外限制。

#theorem[传递性、局部化与平滑生成元][
设 $a$ 为渐进正则族。若 $b=chevron.l b_j colon j in kappa chevron.r$ 满足每个 $b_j in op("pcf")(a)$，且对所有 $i$ 有 $abs(kappa)<a_i$，则 $op("pcf")(b) subset op("pcf")(a)$。

更一般地，设 $b$ 是取值于 $op("pcf")(a)$ 的单射族，并在每个弱不可达基数之下有界。给定 $a$ 的生成元序列 $B_rho$，定义
$ b^*_rho=lr(\{j in kappa | b_j in op("pcf")(a|B_rho)\}) $。
对 $kappa$ 上的每个超滤子 $U$，有
$ op("tcf")(product_(j in kappa)b_j/I_U)=op("min")lr(\{rho in op("pcf")(a) | b^*_rho in U\}) $。
因此 $op("pcf")(b) subset op("pcf")(a)$，且 $b^*_lambda$ 是 $lambda$ 在 $b$ 上的生成元。每个 $lambda in op("pcf")(b)$ 还可在某个 $c subset kappa$ 上见证，其中 $abs(c)<=abs(iota)$。

若 $a$ 本身为单射渐进正则族，则存在平滑生成元序列 $B_x$：每个 $B_x$ 是 $a_x$ 的生成元，且 $y in B_x$ 蕴含 $B_y subset B_x$。最后，不存在长度 $abs(iota)^+$ 的序列 $chevron.l lambda_xi colon xi<abs(iota)^+ chevron.r$，其每项属于 $op("pcf")(a)$，并使每个初始段族的全部 PCF 值都小于对应的 $lambda_xi$。
]
#proof[
一般传递性由超滤子的 Fubini 复合及 Tukey—Galois 比较得到，拉回公式随即给出生成元。平滑性沿指标基数的二次后继长度链，对特征函数生成元取传递闭包；局部化则把该拉回构造与跳跃界结合。
]

#theorem[强假设下的界与覆盖][
以下假设 Shelah 强假设。若 $a$ 是由不可数正则基数组成的可数族，或是由大于 $aleph_1$ 的正则基数组成且严格递增的 $aleph_1$-序列，并且各项均不超过 $tau$，则每个 $mu in op("pcf")(a)$ 都满足 $mu<=tau^+$，从而 $op("cof")(P_a)<=tau^+$。更一般地，若区间 $(theta,mu]$ 中的正则基数至多有 $theta$ 个，则以这些正则基数为坐标的族的 PCF 值均不超过 $mu^+$，其乘积余终数也不超过 $mu^+$。

若奇异基数 $eta$ 满足 $op("cf")(eta)=aleph_1$，并已具备 $eta$ 以下的可数覆盖归纳假设，则
$ op("cov")(eta,eta,aleph_2,2)<=eta^+ $，
且存在长度 $eta^+$、模有界理想严格递增的回归支配尺度，支配定义在至多 $aleph_1$ 个正则基数上的每个回归函数。

最终，对每个基数 $tau$ 都有
$ op("cof")([tau]^(<=omega),subset.eq)<=tau^+ $。
非平凡情形是 $tau$ 不可数且 $op("cf")(tau)=aleph_0$；结论也包括满足 $tau=aleph_tau$ 的不动点。
]
#proof[
在可数余终数阶段，假定以下各层已有覆盖界，以有限个 Skolem 运算把可数子集偏序集的余终数归约为回归支配族。若这样的支配族不存在，则一个 $aleph_1$-阶段闭包递归产生可数的极限基数指标集，其成员余终数大于 $aleph_1$，且任意截去初始段后仍无相应支配族。对可数多个余终数为 $aleph_1$ 的奇异基数选取尾段并合并支配族，再用特征函数生成元排除上述障碍。正则区间界与非不动点归纳处理其余阶段，而超限归纳最终跨越所有 $aleph$-不动点。
]
