== 组合优化的多面体、子模性与对偶

设 $G=(V,E)$ 为有限无环多重图，记 $delta(v)$ 为与顶点 $v$ 相接的边，$E(S)$ 为两端均在 $S$ 内的边。称 $x in bb(R)^E$ 属于匹配多面体，若 $x>=0$，每个顶点的度和不超过 $1$，且每个奇基数顶点集 $S$ 满足 $sum_(e in E(S)) x_e <= (abs(S)-1)/2$。

#theorem[Edmonds 匹配多面体定理][上述多面体等于 $G$ 的全部匹配示性向量的凸包；当 $G$ 为简单图时，其极点恰为匹配示性向量。]

若集函数满足 $f(A)+f(B) >= f(A union B)+f(A inter B)$，则称其为次模函数。

#definition[子模基多面体][设 $f:2^E -> bb(R)$ 次模，记 $x(S)=sum_(e in S) x_e$，定义其基多面体为 $ B(f) = lr(\{ x in bb(R)^E | forall S subset.eq E, x(S) <= f(S), x(E)=f(E) \}) . $]

#theorem[基多面体的整性][若 $f$ 为整数值次模函数，则 $B(f)$ 的每个极点都是整数向量；因此 $B(f)$ 等于其整数点的凸包，且任一线性目标在非空 $B(f)$ 上的最大值可由整数极点取得。]

拟阵秩函数的基多面体正是拟阵基多面体，其零一向量恰为基的示性向量；属于该多面体的任一有理点，可写成不超过 $abs(E)+1$ 个基示性向量的严格正有理凸组合。最小费用指派则由约化费用势与互补松弛条件刻画。

对规范化的次模函数 $f$，其 Lovász 延拓有支撑函数表示 $L_f(x)=max_(s in B(f)) sum_e x_e s_e$，其次微分恰为达到该最大值的面，且 Lipschitz 常数受 $3 sup_S abs(f(S))$ 控制。又对 $f:2^E -> bb(R)$ 与 $x in lr([0,1])^E$，多线性延拓为 $ F_f(x) = sum_(S subset.eq E) f(S) product_(i in S) x_i product_(j in E without S) (1-x_j) . $ 函数 $f$ 次模当且仅当 $F_f$ 在单位立方体上连续 DR-次模；此时有 $L_f(x)<=F_f(x)$。

#theorem[Pipage 舍入][若 $f$ 次模，$x in lr([0,1])^E$，且 $sum_e x_e = r in bb(N)$，则存在 $S subset.eq E$ 使 $abs(S)=r$ 且 $f(S)>=F_f(x)$。]

#theorem[连续贪心逼近][对规范化的单调次模函数与可行集族 $cal(I)$，在相应凸包多面体上沿梯度的线性最大化方向积分，所得轨迹满足 $F_f(x(1)) >= (1 - 1/e) max_(S in cal(I)) f(S)$；在基数型可行族中再经 Pipage 舍入即得带同一比值的整解。]

现考虑有限无向多商品网络。若存在非负分数流使每条边总负载不超过 $u_e$，则称需求向量 $d$ 可在容量 $u$ 下动态路由；对需求集 $D$，记 $cal(U)(D)$ 为对所有 $d in D$ 均可行的容量向量集合。任意顶点割两侧被分离商品的需求量之和不超过跨割边的容量之和。若 $D$ 是有限点集的凸包，则动态、静态和限制路径三种容量集都是矩阵多面体。

对正容量向量 $c$，定义最小拥塞与线性预留成本分别为 $ beta(U,c) = inf { beta >= 0 | exists u in U, forall e, u_e <= c_e beta } , $ $ rho_lambda(U) = inf_(u in U) sum_e lambda_e u_e . $

#theorem[强拉格朗日对偶][设 $E$ 非空，$U subset.eq bb(R)_+^E$ 是非空矩阵多面体，$c>0$，并令 $Delta_c = lr(\{ lambda >= 0 | sum_e lambda_e c_e = 1 \})$。则 $beta(U,c)$ 与 $rho_lambda(U)$ 均在各自可行域上达到，且 $ beta(U,c) = max_(lambda in Delta_c) rho_lambda(U) . $]

给定线性费用的 $alpha$-近似预言机，拉格朗日对偶的椭球二分给出 $(1+epsilon)alpha$ 近似；对动态线性费用实例，对偶化静态路由线性规划的多项式时间算法给出 $144 log max(2,abs(V))$ 的近似保证。

在线原始–对偶轨迹 $(P_n,D_n)$ 若满足 $P_0=0$ 与 $(D_(n+1)-D_n)/alpha <= P_(n+1)-P_n$，则望远镜求和给出 $D_N-D_0 <= alpha P_N$；若再有 $"OPT" <= D_N$ 且 $D_0 <= "OPT"/2$，便得 $"OPT" <= 2 alpha P_N$。接受步与拒绝步的线性分配–支付不等式逐项保证该条件；指数标价 $p(y)=(L/6)(6U/L)^(y/"cap")$ 的微分分配–支付条件恰等价于 $log(6U/L)<=alpha$。

比较静态由交叉差的反单调性控制：若 $t_1<t_2$ 且 $x_1<=x_2$ 时 $F(t_2,x_2)-F(t_1,x_2)<=F(t_2,x_1)-F(t_1,x_1)$，则严格情形下第一参数的最大极小点不超过第二参数的最小极小点，弱情形下最小极小点随参数单调不减。非负对称度量空间中的最近邻巡回满足 $c(T) <= lr((1/2)ceil(log_2 m)+1/2) c(T^*)$；若所有 $1$-树的修改费用至少为 $L$，则任一连通二正则生成子图 $H$ 满足 $sum_(e in H)c_e >= L-2 sum_v pi_v$。
