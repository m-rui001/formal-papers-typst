== 最优搜索与在线凸优化

#definition[搜索问题与计划类][设 $(X, mu)$ 为测度空间，$s subset X$ 为可能性区域。目标密度 $pi$ 在 $s$ 上非负、在 $s$ 外为零且 $integral_s pi dif mu = 1$；努力分配 $f$ 在 $s$ 上非负可积且在外为零，其成本为 $integral_s f dif mu$。检测函数 $d$ 满足 $0 <= d(x,y) <= 1$ 且 $d(x,0)=0$，边际效力记为 $d_x'(y)$。若 $d$ 关于努力连续可微且 $d_x'$ 连续、严格正并严格递减，则称其为正则检测函数。主观检测概率为 $P(f)=integral_s d(x,f(x)) pi(x) dif mu$。累计搜索计划 $phi$ 在每时刻给出分配并对时间非降；若其成本恒等于预算 $E(t)$，则 $phi in Phi(E)$。若 $phi_* in Phi(E)$ 且每个时刻的检测概率都不小于同预算类中任何计划，则称 $phi_*$ 一致最优。]

正则检测函数严格递增，且对不同的 $y,y_0 >= 0$ 有
$ d(x,y)-d(x,y_0) < d_x'(y_0)(y-y_0). $
其边际效力严格递减并趋于 $0$；$d(x,y)=1-exp(-w(x)y)$（$w(x)>0$）是典型例子。

记 $q_x(y)=pi(x)d_x'(y)$，$Lambda_0 = op("ess sup")_(x in s) q_x(0)$，并令
$ q_x^(-1)(lambda) = op("sup") lr(\{ y >= 0 | q_x(y) >= lambda \}), quad Q(lambda)=integral_s q_x^(-1)(lambda) dif mu. $
Stone 水填充计划为
$ phi_*(x,t)=q_x^(-1)(Q^(-1)(E(t))). $

#theorem[水填充最优性][设 $pi$ 为目标密度、$d$ 在 $s$ 上正则、$E$ 非负且单调。则 $phi_* in Phi(E)$；对任意努力分配 $f$ 与任意 $t$，当 $integral_s f dif mu <= E(t)$ 时有 $integral_s d(x,f(x))pi(x) dif mu <= integral_s d(x,phi_*(x,t))pi(x) dif mu$。因此 $phi_*$ 在 $Phi(E)$ 中一致最优，且在忽略零测集的意义下唯一。]

#proof[关键是按边际回报阈值分配努力：拉格朗日乘子表明，在总量约束下每一点的边际回报应相等。对固定 $x$，$q_x(y) >= lambda$ 等价于 $y <= q_x^(-1)(lambda)$，故 $Q$ 是预算与阈值之间的严格递减连续函数。反解 $lambda=Q^(-1)(E(t))$ 使预算恰好用尽；检测函数的严格凹性保证阈值分配最大化积分，任意非阈值分配的损失可写成正值积分。]

当 $mu(s) in (0, infinity)$、$pi(x)=1/mu(s)$ 且检测同质 $d(x,y)=d_0(y)$ 时，水填充计划化为均匀分配 $phi_*(x,t)=E(t)/mu(s)$，检测概率为 $d_0(E(t)/mu(s))$。对 Koopman 指数 $d_0(y)=1-exp(-w y)$，此值为 $1-exp(-w E(t)/mu(s))$。若 $E(t)->infinity$ 且对几乎处处的正密度点有 $d(x,y)->1$，则水填充计划的检测概率趋于 $1$。在离散计数测度或欧氏空间 Lebesgue 测度下，若 $d_x$ 连续凹且非降（欧氏情形右连续单调并满足切片可测），Arkin–Stone 紧性论证保证一致最优动态计划存在。

#definition[虚拟队列近端步][设 $E$ 为实内积空间，$X subset E$ 为凸集，$g_k:X->bb(R)$ 为凸函数，$q_k>=0$，$alpha,beta>=0$，$s,u in E$。定义
$ Phi(x)=alpha chevron.l s,x chevron.r + alpha beta sum_k q_k max(g_k(x),0)+norm(x-u)^2. $
若 $Phi$ 在 $X$ 上取得唯一极小点 $w$，称 $w$ 为虚拟队列近端步；在非空紧凸集上，当各 $g_k$ 连续凸时该极小点存在唯一。]

#theorem[可行一步不等式][设 $w$ 为虚拟队列近端步，$0<alpha$，$norm(s)<=G$。对任意满足 $g_k(y)<=0$（所有 $k$）的 $y in X$，有
$ chevron.l s, u-y chevron.r <= frac(G^2 alpha,2)+frac(norm(y-u)^2-norm(y-w)^2,alpha). $ ]

#proof[由 $w$ 的极小性，将 $Phi(y)-Phi(w)$ 展开并用各 $g_k$ 的凸性估计惩罚项，得到含非负惩罚的二次不等式。条件 $g_k(y)<=0$ 使惩罚项消失；对 $2 alpha chevron.l s, w-u chevron.r$ 配方并结合 $norm(s)<=G$，即得所述形式。]

#theorem[在线凸优化的遗憾界][设 $X$ 为直径 $D$ 的凸集，梯度范数不超过 $G$。投影在线梯度下降取步长 $eta=D/(G sqrt(T))$ 时，静态遗憾不超过 $O(D G sqrt(T))$；对 $m$-强凸正则 $psi$ 和 $L$-Lipschitz 损失，FTRL 取步长 $alpha sqrt(m)/(L sqrt(t+1))$ 给出 $O(sqrt(T))$ 遗憾。尺度自由 FTRL 对任意满足 $norm(u)<=D$ 的 $u$ 有梯度自适应界
$ sum_t chevron.l v_t, z_t-u chevron.r <= frac(7,2) D sqrt(sum_t norm(v_t)^2), $
乘以指数权重并重标度梯度即得折扣遗憾的同类界。多专家虚拟队列方法以对数专家先验和路径长度 $P_x=sum_t norm(y_(t+1)-y_t)$ 给出动态遗憾界：其界由 $sqrt(T)$ 项与对数路径因子 $log(1+P_x/D)$ 组成，且常数可取为与 $T,m$ 无关。]

#proof[投影在线梯度下降用投影非扩张与配平方：一步给出到比较点距离平方的收缩，累加后优化步长。FTRL 用强凸正则的二次增长控制每步稳定性，再对 Lipschitz 损失求和。虚拟队列一步不等式把约束违反转为非负惩罚，与专家权重的指数更新相消，从而留下对数路径因子。]

相应下界由一维 Rademacher 和给出：在非空紧致域 $X$ 上，任意因果在线线性算法的期望遗憾至少为 $L op("diam")(X) sqrt(2T)/4$。因此上述 $O(sqrt(T))$ 界在阶上最优。

多智能体共识的平方分散度在对称正半定双随机混合下按第二大特征值收缩；离散选择、在线二分匹配与 MetaGrad 的专家网格为上述在线界提供离散可测性和自适应实现。
