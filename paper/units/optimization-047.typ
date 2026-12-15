== 博弈论中的均衡、合作配置与变分方法

#definition[策略式博弈与纳什均衡][
设 $iota$ 为参与人集，$S_i$ 为参与人 $i$ 的可行策略集，$u_i : product_(j in iota) S_j -> RR$。对组合 $x$，若 $x_i in S_i$ 且对任意 $y in S_i$ 有
$ u_i(x) >= u_i(x_(i y)), $
则称 $x_i$ 为对 $x$ 的约束最优反应，其中 $x_(i y)$ 表示把第 $i$ 个分量改为 $y$。若所有分量都是最优反应，则 $x$ 为约束纯纳什均衡。给定 $epsilon >= 0$，若 $x$ 可行且每个单边偏离 $y in S_i$ 都满足
$ u_i(x_(i y)) <= u_i(x) + epsilon, $
则称 $x$ 为约束 $epsilon$-纳什均衡；将 $S_i$ 换为整个策略空间即得无约束版本。
]

#theorem[遗憾刻画与均衡性质][
对可行组合 $x$，定义单边遗憾与总遗憾
$ R_i(x) = sup_(y in S_i) (u_i(x_(i y)) - u_i(x)), quad R(x) = sup_(y in product_(j in iota) S_j) sum_(i in iota) (u_i(x_(i y_i)) - u_i(x)). $
当各 $S_i$ 非空且各单边支付截口有上界时，
$ R(x) = sum_(i in iota) R_i(x); $
因此 $x$ 为约束纳什均衡当且仅当 $R(x) = 0$，而 $x$ 为约束 $epsilon$-纳什均衡当且仅当每个 $R_i(x) <= epsilon$。此外，当各 $S_i$ 紧致且各 $u_i$ 联合连续时，约束纯纳什均衡集紧致，总遗憾函数联合连续。
]

#proof[
若 $x$ 为约束纳什均衡，则任意单边偏离都不改善支付；反之，这一不等式正说明每个 $x_i$ 都是最优反应。各 $S_i$ 非空时，乘积集上的上确界可逐分量分离，故总遗憾等于各单边遗憾之和；于是 $R(x)=0$ 与每个 $R_i(x)=0$ 等价，$epsilon$ 情形则逐项平移。紧致性由联合连续的最高值对应的闭图性质得到。
]

严格占优策略不会成为任何约束最优反应，故不会出现在纳什均衡中。混合策略的严格占优可由纯对手截口上的期望支付刻画，并在可测、可积条件下等价于对独立乘积混合对手的占优；有限博弈中，未被混合策略严格占优的策略总存在。记 $A_i$ 为有限行动集，联合分布 $mu$ 称为粗糙相关均衡，若对任意 $i$ 与固定行动 $b in A_i$，
$ sum_(a in product_(j in iota) A_j) mu(a) u_i(a) >= sum_(a in product_(j in iota) A_j) mu(a) u_i(a_(i b)), $
其中 $a_(i b)$ 表示把第 $i$ 个行动改为 $b$ 的组合。每个 Aumann 相关均衡都是粗相关均衡，乘积分布情形恰为混合纳什均衡；有限博弈的粗相关均衡集合非空、紧致且凸。每人至多两个行动时二者重合，而每参与人三个行动的两参与人博弈已有严格分离。反复删去严格占优纯策略时，紧致连续博弈的极大迭代约化存在且唯一，这是 Dufwenberg–Stegemann 定理；Harsanyi 泛型有限性则说明，除去 Haar 零测的支付集合，有限博弈的混合纳什均衡只有有限多个。

#definition[合作博弈与核心][
设 $iota$ 有限，$v: cal(P)(iota) -> RR$ 满足 $v(emptyset)=0$，称为可转移效用合作博弈。若对任意 $S,T subset.eq iota$，
$ v(S) + v(T) <= v(S union T) + v(S inter T), $
则称 $v$ 为超模（凸）博弈。分配 $x: iota -> RR$ 属于核心，若
$ sum_(i in iota) x_i = v(iota), quad sum_(i in S) x_i >= v(S) quad (forall S subset.eq iota). $
]

#theorem[核心与 Shapley 值][
规范化的超模合作博弈必有非空核心。更精确地，对任意参与人排序 $sigma$，令 $P_i(sigma)$ 为排在 $i$ 之前的参与人集，则边际向量
$ x_i(sigma) = v(P_i(sigma) union \{i\}) - v(P_i(sigma)) $
属于核心（Shapley–Ichiishi 定理）。有限合作博弈的核心是紧凸多面体；对超模博弈，其极点正是上述边际向量。Shapley 值
$ phi_i(v) = sum_(S subset.eq iota, i in.not S) frac(|S|! (|iota| - |S| - 1)!, |iota|!) (v(S union \{i\}) - v(S)) $
是唯一满足对称性、有效性、哑参与人零分配与线性性的分配规则。
]

其证明以排序边际的望远镜求和与超模性比较任意联盟；Shapley 值的唯一性则由四条公理在边际贡献上逐项比较得到。策略最优反应对应与参数最大值对应的闭图性质由 Berge 引理保证；在有限维实赋范空间中，非空紧凸集上的闭图凸值自对应有不动点（Kakutani）。这一观点与变分不等式理论相衔接：设 $K$ 为实内积空间 $E$ 的非空闭凸子集，$G:E -> E$，若 $x in K$ 且
$ lr(chevron.l G x, y - x chevron.r) >= 0 quad (forall y in K), $
则称 $x$ 为变分不等式 $"VI"(K,G)$ 的解；若 $lr(chevron.l G y, y - x chevron.r) >= 0$ 对所有 $y in K$ 成立，则称为 Minty 解。记
$ alpha(x) = sup_(y in K) lr(chevron.l G x, x - y chevron.r), quad beta(x) = sup_(y in K) lr(chevron.l G y, x - y chevron.r) $
为 Stampacchia 与 Minty 间隙。

#theorem[强单调变分不等式的存在唯一性与收敛率][
设 $K$ 是有限维实内积空间中的非空闭凸集，$G$ 在 $K$ 上连续且 $alpha$-强单调。则 $"VI"(K,G)$ 有唯一解；在完备实内积空间上，强单调且 Lipschitz 的算子给出双射，其逆算子具 Lipschitz 界，结合闭凸约束可得逆变分不等式的存在唯一性。若仅有强制性，Hartman–Stampacchia 定理仍给出解的存在性。对 Korpelevich 型外梯度，Nemirovski 遍历平均使 Minty 间隙以 $O(1/N)$ 衰减，Stampacchia 间隙以 $O(1/sqrt(N))$ 衰减。
]

其过程是先用强单调性估计两个解之差，再将强制性用于有限维紧球；遍历收敛率则来自外梯度平均的 Minty 估计及 Minty–Stampacchia 间隙转移。这些工具支撑若干专题：贝叶斯说服中的信号核使后验分布满足贝叶斯合理性，期望后验值由目标函数的单纯形凸包络界住；对称第一价格拍卖的连续与离散出价均衡由经典出价策略刻画；不可分物品分配中的 EF1 与极大极小份额、拥堵博弈的势函数、有限群体演化的固定概率，以及异质先验下的后验重加权，均可由上述均衡、势函数与变分原理统一处理。
