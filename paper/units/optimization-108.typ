== 多目标线性规划的正标量化与参考点目标规划

设 $U$ 为决策空间，$S subset U$ 为可行集，$I$ 为有限非空指标集，目标映射记为 $J: U -> I -> bb(R)$，并简记 $J_i(u)=J(u)_i$。

#definition[Pareto 效率与适当有效性][
若对所有 $i in I$ 有 $J_i(v)<J_i(u)$，则称 $v$ 强优于 $u$。若不存在强优于 $u$ 的可行点，则称 $u$ 为弱 Pareto 有效；若不存在可行点 $v$ 满足对所有 $i$ 有 $J_i(v)<=J_i(u)$ 且至少一个不等号严格，则称 $u$ 为 Pareto 有效。称有效点 $u^*$ 为 Geoffrion 适当有效，若存在 $M>0$，使得只要 $J_i(v)<J_i(u^*)$，就存在 $j in I$ 满足
$ J_j(u^*) < J_j(v), quad frac(J_j(v)-J_j(u^*), J_i(u^*)-J_i(v)) <= M . $
最大化情形的不等号反向；等价地，将其对 $-J$ 定义。
]

#theorem[加权和标量化与 Evans–Steuer 定理][
对非负权向量 $w$，若极大化线性加权目标 $sum_i w_i J_i$ 的可行点 $u^*$ 唯一，且存在 $i$ 使 $w_i>0$，则 $u^*$ 为 Pareto 最大化有效；当所有权都严格为正时，无需唯一性。设 $K$ 为线性序域，$C$ 为线性目标映射，$P=lr(\{ x | A x <= b \})$。则 $x^* in P$ 关于线性目标为 Pareto 有效，当且仅当存在分量全正的权向量 $lambda$，使 $x^*$ 在 $P$ 上极小化 $lambda^T C x$。此结论可推广到混合不等式与等式约束的多面体以及标准概率单纯形，最大化情形由次线性目标取反得到。在实半空间多面体上，线性目标的 Pareto 有效与 Geoffrion 适当有效一致。多面体性不可删去：闭单位圆盘上的有效点 $(-1,0)$ 可对某个线性目标有效，却不能由全正权向量正标量化。
]

#proof[
加权和为正时，任何 Pareto 改进都会使加权值严格下降，故其极小点必有效。对 Evans–Steuer 定理，关键是利用多面体可行方向锥的有限生成结构，把 $x^*$ 的不可改进性转化为目标空间中的分离关系，从而得到分量全正的线性泛函；混合约束与单纯形只改变方向锥的生成元。反过来，全正权下的极小性直接排除 Pareto 改进。圆盘例子说明这一分离步骤在一般凸集上失效。
]

#definition[成就标量化与参考点目标规划][
给定权向量 $w$ 与参考点 $g$，定义成就标量化及增广参考点目标规划为
$ A_(w,g)(J,u) = op("max")_(i in I) w_i (J_i(u)-g_i), $
$ R_(w,g,epsilon)(J,u) = A_(w,g)(J,u) + epsilon sum_(i in I) w_i (J_i(u)-g_i) . $
最大化情形相应定义为
$ A_(w,g)^+(J,u) = op("max")_(i in I) w_i (g_i-J_i(u)), quad R_(w,g,epsilon)^+(J,u) = A_(w,g)^+(J,u) + epsilon sum_(i in I) w_i (g_i-J_i(u)) . $
当权非负时，二者关于目标映射单调；若权非负且不全为零，并且 $epsilon>0$，则强支配使增广目标严格下降。
]

#theorem[参考点标量化的效率刻画][
设 $w_i>=0$。若所有 $w_i>0$，则 $A_(w,g)$ 的可行极小点是弱 Pareto 有效；若极小点唯一且权非负，则它是 Pareto 有效的。若所有 $w_i>0$ 且 $epsilon>0$，则 $R_(w,g,epsilon)$ 的可行极小点必为 Geoffrion 适当有效，且无需 $S$ 凸或对 $g$ 加限制；同一极小点也是 Benson 适当有效的。对任意固定正权 $w$，$u^*$ 弱 Pareto 有效当且仅当 $u^* in S$ 且 $u^*$ 在 $S$ 上极小化 $A_(w,J(u^*))(J,dot)$。若对所有 $i$ 有 $g_i<J_i(u^*)$，令 $w_i=(J_i(u^*)-g_i)^(-1)$，则每个弱有效点 $u^*$ 都极小化 $A_(w,g)$。

引入辅助变量 $delta:I -> bb(R)$ 与 $phi in bb(R)$，称三元组 $(u,delta,phi)$ 可行，若
$ u in S, quad J_i(u)-delta_i=g_i, quad w_i delta_i <= phi quad (forall i in I), $
并令 $Phi_(w,epsilon)=phi+epsilon sum_i w_i delta_i$。则可行三元组极小化 $Phi_(w,epsilon)$，当且仅当 $u$ 极小化 $R_(w,g,epsilon)$、$delta_i=J_i(u)-g_i$ 且 $phi=op("max")_i w_i delta_i$。最大化情形通过 $-J$ 得到，但其线性约束必须写成 $J_i(u)+delta_i=g_i$；若反置为 $J_i(u)-delta_i=g_i$，即使在区间 $[0,1]$、$J(t)=(t,2t)$、$w=(1,1)$、$g=(1,2)$ 的简单情形下也会破坏等价性。
]

#proof[
若 $u$ 不是弱有效点，则存在所有坐标都严格更小的可行点，使 $A_(w,g)$ 严格下降，故正权下的极小点弱有效。对 $R$，若极小点不是 Geoffrion 适当有效，则可取一列可行点，使其一坐标的改进与另一坐标的恶化之比无界；取其中充分大者，最大偏差项与增广和同时下降，矛盾。将参考点取为 $J(u^*)$ 时，$A$ 在 $u^*$ 处为零；若某可行点使其为负，则所有坐标严格改进，这正是弱有效性的精确表述。最后，在极小化中约束 $w_i delta_i<=phi$ 迫使 $phi$ 等于最大加权偏差，消去 $phi$ 与 $delta$ 即得上境图等价。
]

最后考虑情景版。设 $Omega$ 非空，$F:U -> Omega -> I -> bb(R)$，将其展开为定义在 $Omega times I$ 上的目标映射。把上述最大化参考点结论应用于该映射，可知在全正权且 $epsilon>0$ 时，$R^+$ 的可行极小点逐情景为最大 Pareto 有效。给定候选族 $C subset (Omega -> I -> bb(R))$ 与目标 $z in bb(R)^I$，记
$ T(C,z)=lr(\{ omega in Omega | exists y in C, z <= y(omega) \}) . $
其基数表示实现目标 $z$ 的情景数。所有至少在一个情景中可实现的目标构成最佳实现区域；由同一候选 $y in C$ 在所有情景中保证实现的目标构成最坏实现区域，等价于要求 $z$ 不超过 $y$ 的逐坐标情景下确界。由于 $Omega$ 非空，最坏实现区域包含于最佳实现区域。
