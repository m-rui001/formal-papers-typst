== 调度优化中的区间约束与缩放相对图

设任务 $i$ 在时刻 $s_i$ 开始、持续 $p_i$，执行区间为半开区间 $I_i=[s_i,s_i+p_i)$。时刻 $t$ 的活跃任务由 $s_i<=t<s_i+p_i$ 刻画，累积负载即其个数；$p_i<=0$ 时 $I_i$ 为空，$p_i>0$ 时 $s_i in I_i$。对有限任务集 $A$ 与容量 $c in bb(N)$，若每一时刻的活跃任务数不超过 $c$，称排程 $(s,p)$ 满足容量 $c$。

#theorem[一维半开区间 Helly 定理][有限非空族 $\{I_i\}_{i in Q}$ 有公共点，当且仅当任意 $i,j in Q$ 满足 $s_i<s_j+p_j$；此时最大开始时刻属于所有 $I_i$。若所有 $p_i>0$，只需对不同的 $i,j$ 检验。]
#proof[取 $t_0=max_(i in Q)s_i$。由 $s_i<=t_0$ 及对所有 $i,j$ 的 $s_i<s_j+p_j$ 可得 $t_0<s_i+p_i$，故 $t_0 in I_i$；反之公共点直接给出上述端点不等式。]

容量约束有组合刻画：$c>0$ 时，满足容量 $c$ 当且仅当每个 $c+1$ 元子集含两个区间不交的任务，也等价于可分配到 $c$ 条互不重叠的并行槽。若任务均在 $[a,b]$ 内且总加工量为 $P$，则 $P<=c(b-a)$，故完工期 $M$ 满足 $P/c<=M$。

并行机排程中，每台机器的空闲时间为完工期减去该机加工总量。均匀机的负荷为 $sum_(phi(j)=i)p_j/v_i$，最优完工期夹在总工作量下界与加 $p_max/v_min$ 的贪心上界之间；同速同长时取整给出精确值。加权完工时间由条件 $w_j p_h<=w_h p_j$ 的加权最短加工时间序刻画，平方和分解给出并行机下界。共同交期的提前工作量等于各机负荷截断之和，总量不超过 $min(sum p_j, m d)$。固定顺序路线由前推、后推收紧时间窗，等待向量与开始时间向量仿射等价，前缀有界等待的最小化由贪心填充与 Abel 求和弱对偶求解；等长批处理由最早期限优先分配与到达时刻网格离散化，阈值退化排程可左移，其判定实例有多项式时间编码。

#theorem[预占调度的整数化与 EDF 判据][设释放时刻与加工量为整数。对分量非降的完工目标，任一可行预占排程可化为在每个单位区间 $[m,m+1)$ 上活跃任务恒定的排程；目标严格递增时，最优排程不含相互穿插的两个任务。另设期限 $D_j<=H$ 与禁用槽集 $B$，存在避开 $B$ 的按期排程，当且仅当在线最早期限优先算法成功，且它等价于按期限顺序分配最早空槽。]

#definition[缩放相对图][设 $H$ 为实内积空间，$A:H->2^H$ 为集值算子。对 $u in A(x)$、$v in A(y)$、$x!=y$，令 $phi$ 为 $u-v$ 与 $x-y$ 的夹角，并令
$ z = frac(norm(u-v), norm(x-y)) e^(i phi) quad "或" quad frac(norm(u-v), norm(x-y)) e^(-i phi) . $
这些点连同（当 $A$ 非单值时）无穷远点组成 $A$ 的缩放相对图 $cal(G)(A)$，其有限部分记作 $cal(G)_f(A)$。平移、实伸缩、关系取逆与预解式分别诱导图的平移、伸缩、取逆及变换 $z |-> (1+alpha z)^(-1)$。]

称算子类 $cal(A)$ 为图满的，若 $A in cal(A)$ 当且仅当 $cal(G)(A) subset.eq union.big_(B in cal(A)) cal(G)(B)$。若有限图对每个 $z$ 含有连接 $z$ 与共轭 $z$ 的实线段，或含有连接二者的左、右圆弧，分别称类具有弦性质或弧性质。若类由非负齐次函数 $h$ 的不等式
$ h(norm(u-v)^2, norm(x-y)^2, chevron.l u-v, x-y chevron.r)<=0 $
刻画，则该类必为图满的。

#theorem[算子类的精确图][记 $cal(L)_L$、$cal(N)_theta$、$cal(M)$、$cal(M)_mu$、$cal(C)_beta$ 分别为集值 $L$-Lipschitz、$theta$-平均、单调、$mu$-强单调与 $beta$-余强制类。它们均为图满的，且
$ cal(G)(cal(L)_L)=\{w in bb(C)|abs(w)<=L\},quad cal(G)(cal(N)_theta)=\{w in bb(C)|abs(w-(1-theta))<=theta\}, $
$ cal(G)(cal(M))=\{w in bb(C)|0<=op("Re") w\} union \{infinity\},quad cal(G)(cal(M)_mu)=\{w in bb(C)|mu<=op("Re") w\} union \{infinity\}, $
$ cal(G)(cal(C)_beta)=\{w in bb(C)|abs(w-(2beta)^(-1))<=(2beta)^(-1)\}. $]

对真凸下半连续函数，Baillon–Haddad 定理把 $L$-强光滑与 $L^(-1)$-余强制对应，Moreau 恒等式把预解类化为 $1$-光滑梯度类，Rockafellar–Brezis 积分给出
$ partial cal(F)_(mu,L)=partial cal(F)_(mu,infinity) inter partial cal(F)_(0,L) . $
这些次微分类的图仍为半平面或圆盘，但类本身并非图满的；单调、Lipschitz、平均与余强制类具有右弧性质，取负得到左弧性质。

#theorem[和与复合的图公式][设 $cal(A),cal(B)$ 为有限部分非空的图满类。若至少一类具有弦性质，则
$ cal(G)_f(cal(A)+cal(B))=cal(G)_f(cal(A))+cal(G)_f(cal(B)); $
若至少一类具有弧性质，则
$ cal(G)_f(cal(A) compose cal(B))=cal(G)_f(cal(A)) cal(G)_f(cal(B)). $
特别地，两个 $(1/2)$-平均类复合的有限图为心脏线 $\{z in bb(C)|2 abs(z)^2<=abs(z)+op("Re") z\}$，且该复合类严格含于 $2/3$-平均类。]
