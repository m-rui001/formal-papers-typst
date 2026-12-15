== 混合系统与 Preisach 迟滞模型

#definition[混合时间域与事件调度][
$E subset.eq bb(R) times bb(N)$ 称为混合时间域，若连续时间坐标非负、随跳跃指标不减，且每个有限截断由非降跳跃时刻拼接；若 $E$ 在连续时间或跳跃次数上无界，则称完备。事件调度是满足 $tau_0=0$ 的非降序列 $tau$，它诱导时间域 $union.big_(j in bb(N)) [tau_j,tau_(j+1)] times \{j\}$。若 $\{tau_j\}$ 有上界，则称 Zeno，并记累积时间 $tau_infinity=op("sup")_j tau_j$。若 $tau_(j+1)-tau_j>=tau_d>0$，称为一致驻留时间 $tau_d$；若 $(j-i)<=N_0+(tau_j-tau_i)/tau_a$（$i<=j$），称为平均驻留时间 $(tau_a,N_0)$。Zeno 二分法表明调度为 Zeno 当且仅当 $tau_j$ 不趋于 $+infinity$；平均驻留时间下区间 $[s,t]$ 的跳跃数不超过 $(N_0+1)+(t-s)/tau_a$。
]

#definition[混合包含与混合解][
设 $X$ 为拓扑空间。定义域为混合时间域且各层限制 $t |-> phi(t,j)$ 连续的映射称为混合弧。混合包含 $cal H=(C,F,D,G)$ 由流集 $C$、跳集 $D$ 及非空集合值流映射 $F$、跳映射 $G$ 组成。若混合弧在流层内部满足 $phi(t,j) in C$、$phi'(t,j) in F(phi(t,j))$，并在跳跃处满足 $phi(t,j) in D$、$phi(t,j+1) in G(phi(t,j))$，则称其为混合解；定义域完备时称完备解。子集 $K$ 前向不变，指从 $K$ 内初值出发的每个解始终留在 $K$ 内。
]

#definition[混合基本条件][
若 $x_n -> x$、$y_n in M(x_n)$、$y_n -> y$ 蕴含 $y in M(x)$，称集合值映射 $M$ 在 $x$ 处外半连续；若某邻域上取值之并有界，称局部有界。若 $C,D$ 闭，$F$ 在 $C$ 上、$G$ 在 $D$ 上外半连续且局部有界，并满足相应非空性，则混合包含满足混合基本条件。该条件对直积与连续线性同构保持；将流集、跳集按距离 $rho$ 加厚并对映射值取相应凸包闭包所得的 $rho$-放大，仍包含原系统的全部混合解。
]

例如，在重力加速度 $gamma$、恢复系数 $0<e<1$ 的非弹性弹球系统中，碰撞时刻组成累积时间为 $2v_0/(gamma(1-e))$ 的 Zeno 调度，闭式轨迹是完备混合解，碰撞后速度 $v_0e^j$ 趋于 $0$。

#theorem[混合 Lyapunov 比较界][
设 $E$ 为混合时间域，$(E,phi)$ 为混合解，$(0,0) in E$，$V$ 沿解非负。若 $V$ 在每个流层上连续可微且沿流满足
$ V'(phi(t,j)) <= -r_c V(phi(t,j)) $,
在每个跳跃处满足
$ V(phi(t,j+1)) <= mu V(phi(t,j)) $,
其中 $r_c in bb(R)$、$mu>=0$，则对所有 $(t,j) in E$ 有
$ V(phi(t,j)) <= mu^j e^{-r_c t} V(phi(0,0)) $.
]

#proof[
关键是把流上的指数衰减与跳跃处的乘性因子分开。固定 $j$，对 $e^{r_c t}V(phi(t,j))$ 求导，由微分不等式知它在同一流层上不增，故 $V(phi(b,j))<=e^{-r_c(b-a)}V(phi(a,j))$。再按混合时间域的拼接顺序对跳跃次数归纳，每跳一次至多乘入因子 $mu$；流段总长度就是端点的连续时间 $t$，即得所证界。
]

若调度具有平均驻留时间 $(tau_a,N_0)$，且 $mu>=1$、$ln mu<r_c tau_a$，则比较界与跳跃数估计给出
$ V(phi(t,j)) <= mu^{N_0} e^{-(r_c - ln mu / tau_a)t} V(phi(0,0)) $,
净衰减率 $r_c-ln mu/tau_a$ 为正。若还有 $c_1 norm{x}^p <= V(x) <= c_2 norm{x}^p$，便得到状态范数的指数衰减；结合类 $cal{"KL"}$ 刻画与窗口 Lyapunov 判据，可得一致全局预渐近稳定性。有限模态多重 Lyapunov 函数也给出相应的统一指数界。

Preisach 阈值三角形 $cal T=lr(\{ (alpha,beta) in bb(R)^2 | 0<=beta<=alpha<=1 \})$ 的面积为 $1/2$。分辨率 $L$ 的均匀网格 $G_L=\{i/L | 0<=i<=L\}$ 有 $L+1$ 个点，三角形内共有 $L(L+1)/2$ 个网格单元。阈值对 $(alpha,beta)$ 的延迟继电器在输入 $u>alpha$ 时取 $1$，在 $u<beta$ 时取 $0$，在 $beta<=u<=alpha$ 时保持原状态。非空输入词 $w$ 从初态 $0$ 依次驱动继电器，得到激活指示 $chi_w$；连续 Preisach 算子为
$ cal P_mu(w)=integral.double_(cal(T)) chi_w(alpha,beta) mu(alpha,beta) thin dif alpha thin dif beta $.
对 $mu in L^2(cal(T))$，它关于 $mu$ 线性，并在权几乎处处非负时取非负值，且满足 $abs(cal P_mu(w))<=1/sqrt(2) norm(mu)_(L^2(cal(T)))$；重复最后输入不改变其值。

#definition[交错极值栈][
设 $alpha$ 为线性序。非空对序列 $Pi=[(M_1,m_1),...,(M_k,m_k)]$ 称为交错极值栈，若 $M_1>dots.c>M_k>=m_k>dots.c>m_1$（$k=1$ 时为 $M_1>=m_1$）。记深度 $|Pi|=k$，当前水平为 $m_k$。输入 $x$ 时，更新 $delta(Pi,x)$ 删除被新极值覆盖的层并更新栈顶，使新当前水平等于 $x$，操作数为 $1+$ 删除层数；若 $x$ 等于原当前水平，则栈不变且代价为 $1$，重复同一输入也不再改变栈。沿非空词迭代得到终栈 $Pi(w)$，其当前水平等于末输入。势能估计 $|delta(Pi,x)|+c(Pi,x)<=|Pi|+2$ 给出总操作数 $<=2|w|-1$；交错链含 $2k-1$ 个不同元素，故有限阈值集上深度还受基数及网格分辨率限制。
]

对栈 $Pi$，令阶梯激活区域 $A(Pi)subset cal T$ 由满足某个 $i$ 有 $m_(i-1)<beta<=m_i$（$m_0=-infinity$）且 $alpha<M_i$ 的点组成，并记 $F_mu(Pi)=integral_(A(Pi)) mu$。

#theorem[Mayergoyz 擦除定理][
对任意非空输入词 $w$ 和任意 $(alpha,beta)in cal T$，继电器在输入 $w$ 后处于激活状态当且仅当 $(alpha,beta)in A(Pi(w))$。因此
$ cal P_mu(w)=integral_(A(Pi(w))) mu(alpha,beta) thin dif alpha thin dif beta =F_mu(Pi(w)) $.
同一逐点一致与因子分解也适用于有限时域输入轨迹和网格词。
]

#proof[
对输入词长度归纳。加入新样本 $x$ 时，继电器只在 $x$ 越过阈值 $alpha$ 或 $beta$ 时翻转，而栈恰在越过栈顶阈值时弹出被覆盖的层；弹出后暴露的下一对阈值正是剩余激活条带的边界。因此两个激活阈值集按相同规则增删，归纳假设给出逐点一致。对三角形积分即得算子分解；轨迹与网格情形是同一论证的特例。
]

由擦除定理，连续 Preisach 算子完全通过极值栈分解。进一步，两个取值于 $[0,1]$ 的栈若诱导相同阶梯区域则相等；栈由其成对成员集合唯一决定，且每个栈都有规范交错词 $w(Pi)$ 使 $Pi(w(Pi))=Pi$，故终栈映射满射。
