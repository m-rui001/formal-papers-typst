== 恰当强迫、可数支撑迭代与反射原理

#definition[恰当强迫与可数支撑迭代][
设 $P$ 为强迫预序，约定 $q <= p$ 表示 $q$ 强化 $p$。若每个 $r <= q$ 都与 $S$ 中某条件相容，则称 $S subset.eq P$ 在 $q$ 下预稠密；给定 $M subset.eq P$ 和稠密下集 $D$，若 $D inter M$ 在 $q$ 下预稠密，称 $q$ 为 $(M,D)$-泛型，主条件则同时对一族稠密下集泛型。称 $P$ 恰当，如果对每个稠密下集族 $(D_i)_(i in I)$，在指标集与 $P$ 的不交并的可数子集空间中存在俱乐部，使每个 $Z$ 和每个 $p in Z inter P$ 都有 $q <= p$，且 $q$ 对所有 $i in Z inter I$ 均为 $(Z inter P,D_i)$-泛型。

在 Shelah 博弈中，第一位玩家依次给出稠密下集 $D_n$，第二位玩家在第 $n$ 步为每个 $k <= n$ 选取可数集 $B_(n,k) subset.eq D_k$；从 $p$ 获胜，是指每局都有 $q <= p$ 使 $union.big_(n >= k) B_(n,k)$ 对每个 $k$ 在 $q$ 下预稠密。

一个可数支撑迭代为每个 $a < alpha$ 指定一个 $P_(<a)$-名称 $Q_a$，$P_(<b)$ 与 $P_(<=b)$ 分别表示开、闭初始段，$P_alpha$ 的条件具有可数支撑。阶段反链混合保证沿极大反链的局部兼容选择可以混合；若 $P_(<a)$ 强迫 $Q_a$ 恰当，则称第 $a$ 阶段恰当。
]

称 $S subset.eq [X]^(<= omega)$ 驻留，如果它与每个俱乐部相交；正则开映射把预稠密性化为布尔序：$S$ 在 $q$ 下预稠密，当且仅当 $op("ro")(q) <= union.big_(s in S) op("ro")(s)$。

#theorem[恰当性的刻画与可数支撑迭代][
对强迫预序 $P$，以下条件等价：$P$ 恰当；第二位玩家在 Shelah 博弈中从每个条件出发都有必胜策略；对每个集合 $X$，$P$ 保持 $[X]^(<= omega)$ 的所有驻留子集相对于 $op("RO")(P)$-俱乐部的驻留性。满足可数链条件或 $omega$-闭的强迫均恰当；恰当性沿完全嵌入向下传递，并在稠密嵌入与分离化商下保持不变；恰当强迫具有可数覆盖性质，因而不坍缩 $aleph_1$，而对不可数 $X$，$op("Col")(omega,X)$ 不恰当。

设迭代系统 $I$ 满足阶段反链混合，且每个阶段 $a$ 都在 $P_(<a)$ 上恰当，则每个开初始段、闭初始段以及全迭代 $P_alpha$ 都恰当，因而该迭代保持 $[X]^(<= omega)$ 的所有驻留子集并且不坍缩 $aleph_1$。若 $P$ 恰当，且纤维族满足反链混合与纤维恰当性，则二步强迫 $P * Q$ 恰当。
]
#proof[
主条件俱乐部可改写为博弈中的可数响应，正则开代数则把预稠密性、俱乐部闭包和驻留性统一为布尔陈述；可数链条件与 $omega$-闭性直接给出相应策略，嵌入和商构造传递这些策略。对指标作归纳：后继阶段把已有主条件与阶段主条件合并，极限阶段利用可数支撑和主条件俱乐部完成混合；二步强迫稠密嵌入相应的二阶段可数支撑迭代，故继承恰当性。
]

一个 $omega_1$-序数名称是下闭集族 $(A_xi)_(xi < omega_1)$，且 $union.big_xi A_xi$ 稠密。称 $P$ 半恰当，如果对每个由这类名称组成的族 $(A_i)_(i in I)$，存在相应可数子集空间中的俱乐部，使得对其中 $Z$ 和 $p in Z inter P$，有 $q <= p$ 满足：对每个 $i in Z inter I$，存在 $xi in Z inter omega_1$ 使 $A_i(xi)$ 在 $q$ 下预稠密。令 $"PFA"(kappa)$ 表示每个非空恰当强迫及至多 $kappa$ 个稠密子集都有滤子与之相交；以半恰当强迫替换恰当强迫得到 $"SPFA"(kappa)$，以保持 $omega_1$ 驻留集的强迫替换则得到 $"MM"(kappa)$，在 $aleph_1$ 处分别简记为 $"PFA"$、$"SPFA"$ 和 $"MM"$。相对嵌入 $iota:omega_1 arrow.r.hook X$，称 $S subset.eq [X]^(<= omega)$ 投影驻留，如果对每个驻留集 $T subset.eq omega_1$，集合 $lr(\{x in S | exists delta in T,\ iota^(-1)[x]=delta\})$ 驻留。记 $E_omega^theta$ 为 $theta$ 中可数上确界序数组成的集合。

#theorem[强迫公理、反射与基数算术][
有蕴含链 $P$ 恰当 $arrow.r.double.long$ $P$ 半恰当 $arrow.r.double.long$ $P$ 保持 $omega_1$ 的驻留子集，并有 $"MM"(kappa) arrow.r.double.long "SPFA"(kappa) arrow.r.double.long "PFA"(kappa) arrow.r.double.long "MA"(kappa)$，其中最后一项只量化满足可数链条件的强迫。在 ZFC 中，$"PFA"(kappa)$ 对 $kappa <= aleph_0$ 成立，而 $"PFA"(2^(aleph_0))$ 与 $"PFA"(aleph_2)$ 均不成立，故它可能的基数恰为不超过 $aleph_0$ 的基数或 $aleph_1$。在 $"SPFA"$ 下，弱反射原理成立：对每个驻留族 $S subset.eq [X]^(<= omega)$ 和嵌入 $omega_1 arrow.r.hook X$，存在包含该嵌入像且大小至多 $aleph_1$ 的 $W subset.eq X$，使 $S inter [W]^(<= omega)$ 在 $[W]^(<= omega)$ 中驻留；进一步，每个保持 $omega_1$ 驻留集的强迫都是半恰当的，故 $"SPFA" arrow.r.double.long "MM"$。

对每个正则不可数 $theta$，$E_omega^theta$ 可分裂为 $theta$ 个两两不交的驻留集，由 $"MM"$ 可得强反射原理：每个投影驻留族含有覆盖 $iota$ 的像的连续单调 $omega_1$-链；最终 $"MM"$ 蕴含每个正则 $lambda >= aleph_2$ 都满足 $lambda^(aleph_0)=lambda$，在 $"PFA"$ 下，$2^(aleph_0)=aleph_2$，故连续统假设不成立，$"Diamond"_(omega_1)$ 也被否定。

若每个正则基数 $lambda >= aleph_2$ 都满足 $lambda^(aleph_0)=lambda$，则全局奇异基数假设成立：对奇异基数 $mu$，
$ cases(
mu^(aleph_0) <= mu^+ & "若" op("cf")(mu)=aleph_0 "且" 2^(aleph_0)<mu,
mu^theta=mu^+ & "若" theta=op("cf")(mu)>aleph_0 "且" 2^theta<mu
) $
特别地，$"MM"$ 蕴含这一假设。
]
#proof[
公理层级来自相应强迫类别的包含关系；弱反射强迫由反射族的连续可数链组成，可数项包证明其半恰当性；若保持驻留集的强迫不半恰当，则压下反例并应用弱反射，再以连续 $omega_1$-滤链得到矛盾；Solovay 分裂与强反射强迫把函数编码为序数，从而给出 $lambda^(aleph_0)$ 到 $lambda union lambda$ 的注入；连续统下界来自 $"PFA"$，上界则由映射反射强迫把每个实数注入 $omega_2 times omega_2$，两个反证分别使用对角化与 $omega$-闭坍缩强迫。当 $op("cf")(mu)=aleph_0$ 时对正则的 $mu^+$ 应用假设即可，当余不可数时对 $mu$ 以下基数归纳并利用压下引理给出的几乎不交函数界。
]
