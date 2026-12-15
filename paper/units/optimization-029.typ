== 有限维凸优化中的聚合、包络与极值结构

设 $x$ 为实向量，以 $x_j$ 表示其坐标的非降重排。若权重 $lambda$ 满足 $lambda_j>=0$、$sum_j lambda_j=1$ 且非增，则
$ O_lambda(x)=sum_j lambda_j x_j $
称为排序加权平均；均匀权、最小值权、$k$-平均权以及 Gini 权与调和权均为其特例。

#theorem[排序加权平均的刻画][对非增单纯形权重 $lambda$，$O_lambda$ 对称、连续且凹，并满足
$ O_lambda(x)=min_sigma sum_j lambda_j x_(sigma(j)) $
及 $min_j x_j<= O_lambda(x)<= max_j x_j$。]

称 $L:[0,1]-> bb(R)$ 为洛伦兹曲线，若 $L(0)=0$、$L(1)=1$、$L$ 单调非降且 $0<= L(p)<= p$；若还凸，则称凸洛伦兹曲线，并定义
$ G(L)=2 integral_0^1 (p-L(p)) dif p . $
对非负元组 $(x_0,dots.h,x_(m-1))$，以 $x_j$ 表示其非降重排，在累计份额节点作分片线性插值得 $L_x$；再令
$ W_m(x)=frac(1,m) sum_(j=0)^(m-1) (2m-1-2j)x_j, quad G_m(x)=1-frac(W_m(x),sum_i x_i). $

#theorem[洛伦兹积分的离散化][当 $m>0$ 且总和为正时，
$ G(L_x)=G_m(x)=frac(sum_i sum_j abs(x_i-x_j),2m sum_i x_i), $
且 $0<= G_m(x)<= 1-1/m$，等号分别对应完全平等与单点集中。$G_m$ 是 Schur 凸的，从较大分量向较小分量的充分小转移严格减小它；$W_m$ 则有相反的 Schur 单调性与严格增益。]

给定矩形 $[x_L,x_U]times[y_L,y_U]$，令
$ m_-(x,y)=max(y_L x+x_L y-x_L y_L, y_U x+x_U y-x_U y_U), $
$ m_+(x,y)=min(y_U x+x_L y-x_L y_U, y_L x+x_U y-x_U y_L). $
满足盒约束及 $m_-<= w<= m_+$ 的三元组构成麦考密克多面体。

#theorem[麦考密克凸包定理][当矩形非空时，受限双线性图
$ lr(\{ (x,y,x y) | x in [x_L,x_U], y in [y_L,y_U] \}) $
的凸包等于上述多面体；包络有效，边界取等，且下包络误差与包络总宽度分别不超过 $(x_U-x_L)(y_U-y_L) \/ 4$ 与 $(x_U-x_L)(y_U-y_L) \/ 2$，最坏值在中点达到。]

对二元变量 $z$，Glover 四不等式恰刻画 $w=z y$，分数松弛则有间隙；对称区间可分解为两个非正部分之差。中心为 $a$、半宽为 $r$ 的对称超盒上，仿射函数的最大值为 $c_0+sum_i c_i a_i+sum_i r_i abs(c_i)$。在 $[0,1]times[-K,K]$ 上，透视恢复 $y=w/x$（$x=0$ 时取 $0$）表明：当 $K>=0$ 时，存在 $y$ 满足单位对称麦考密克包络当且仅当 $-K x<= w<= K x$，向量情形逐坐标成立。平方特例由切线与割线给出，端点取等。

对有限指标集 $V$，$bb R_+^V$ 中紧凸、下闭且含坐标严格正点的集合 $C$ 称为凸角；其反阻断体为
$ C^* = lr(\{ y in bb(R)_+^V | sum_i x_i y_i <= 1 quad forall x in C \}) , $
支撑函数为 $sigma_C(w)=sup_(x in C)sum_i w_i x_i$。

#theorem[熵分裂定理][对任意凸角 $C$ 与 $V$ 上的概率分布 $p$，存在 $x in C$、$y in C^*$ 使 $x_i y_i=p_i$；若 $p$ 坐标严格正，则 $x,y$ 也可取坐标严格正。若 $K$ 为对角缩放不变的闭凸半正定矩阵锥，则其锥角满足相应的迹一支撑函数恒等式，并给出矩阵提升的熵分裂。]

设 $A$ 为开区间，$phi$ 在 $A$ 上凸且可微，令 $U=\{phi'(a) divides a in A\}$。在相应结构假设下，$phi'$ 严格递增连续并诱导 $A$ 与 $U$ 的同胚；凸共轭在 $u=phi'(a)$ 处取 $u a-phi(a)$，Bregman 散度
$ D_phi(x,y)=phi(x)-phi(y)-phi'(y)(x-y) $
非负，严格凸时非对角严格正。

对参数化扩展实函数 $f$，若其真且有下界，定义近极小集
$ Omega_f(epsilon)=lr(\{ x | f(x)<= inf_y f(y)+epsilon \}) . $
若 $x_0$ 使每条极小化序列都收敛于它，则称 $x_0$ 为强极小点。

#theorem[强极小的直径刻画][在完备度量空间中，下半连续、真且有下界的 $f$ 存在强极小点，当且仅当对每个 $delta>0$ 存在 $epsilon>0$，使 $Omega_f(epsilon)$ 的扩展直径小于 $delta$；等价地，$epsilon->0^+$ 时该直径趋于 $0$。]

一致有界加性扰动保持真性与有下界，连续实函数保持下半连续性；一致 epi 连续参数族与扰动空间由平移不变度量、锥运算及有界一致连续函数空间中的连续性刻画，弱扰动空间在加法群上与其等价。

设 $H$ 为实 Hilbert 空间，$cal(F)_(mu,L)(H)$ 表示真、下半连续、$mu$-强凸且次梯度 $L$-Lipschitz（$L$ 可为无穷）的扩展函数类。

#theorem[强凸插值定理][当 $0<= mu<L$ 时，有限数据 $\{(x_i,g_i,f_i)\}$ 可由某 $phi in cal(F)_(mu,L)$ 插值，当且仅当它满足泰勒–亨德里克斯–格利纳二次不等式；$L=infinity$ 时化为
$ frac(mu,2) norm(x_i-x_j)^2 <= f_i-f_j-chevron.l g_j, x_i-x_j chevron.r . $
若进一步要求 $phi$ 在 $x^*$ 达全局极小且以 $g$ 为其在 $x$ 处的次梯度，则对有限 $L_0$，充要条件是 $g$ 落在以 $((L_0+mu)\/2)(x-x^*)$ 为中心、$((L_0-mu)\/2)norm(x-x^*)$ 为半径的闭球内；和函数的全局极小由 Moreau–Rockafellar 条件刻画。]

在组合投票模型中，投票样式将有限候选人集分成非空选区并设票数上限；无超投票对取子集封闭，诚实计票等于选中该候选人的票数。非恒等候选置换产生错配计票机，恒等置换还原诚实计票；小例子可检测出交换偏差。
