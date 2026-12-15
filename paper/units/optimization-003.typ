== Big-$M$ 线性化与混合整数建模

在混合整数线性规划中，常以取值于 $\{0,1\}$ 的指示变量刻画逻辑分支，并用有限常数 $M$ 将非活动分支松弛为线性不等式。令 $I_(a,b)(t)$ 为 $a<=t<b$ 时等于 $1$、否则等于 $0$ 的区间指示函数。

#definition[区间指示的 Big-$M$ 系统][
设 $epsilon>0$，$alpha,beta,gamma in {0,1}$。称 $(alpha,beta,gamma)$ 满足区间指示系统，若
$ t-a+epsilon <= M_1 alpha, quad a-t <= M_2(1-alpha), $
$ b-t <= M_3 beta, quad t-b+epsilon <= M_4(1-beta), $
且
$ alpha+beta-1 <= gamma <= op("min")(alpha,beta), quad 0<=gamma<=1. $
前两式分别编码 $a<=t$ 与 $t<b$，最后一式为合取 $gamma=alpha beta$ 的 Fortet 线性化。
]

#theorem[区间指示的精确性][
二元三元组满足 Fortet 不等式当且仅当 $gamma=alpha beta$。当 $0<epsilon$ 且 $alpha,beta,gamma$ 为二元时，上述系统必然给出 $gamma=I_(a,b)(t)$；若 $t$ 与端点 $a,b$ 均 $epsilon$-分离且各 $M_i$ 不小于相应端点差，则可行解存在且唯一，并且 $gamma=I_(a,b)(t)$。
]

若 $a-epsilon<t<a$，系统对任意 $M_1,M_2$ 均不可行；而 $epsilon=0$、$t=a$ 时在 $M_1,M_2>=0$ 下 $alpha=0,1$ 均可接受。给定含端点的盒界，取 $M_1>=t_H-a_L+epsilon$、$M_2>=a_H-t_L$、$M_3>=b_H-t_L$、$M_4>=t_H-b_L+epsilon$ 即可保证各点态不等式成立。对两个区间 $[e_L,e_H]$ 与 $[a,b)$，条件 $e_L<b_H$ 且 $a_L<=e_H$ 刻画可能相交，$a_H<=e_L$ 且 $e_H<b_L$ 刻画必然包含。

#definition[连续–二元乘积的包络][
设 $delta in {0,1}$。二元盒 McCormick 包络由
$ L delta <= w <= U delta, quad u-U(1-delta) <= w <= u-L(1-delta) $
给出。其非负 Glover 形式为
$ 0<=w<=u, quad w<=M delta, quad u-M(1-delta)<=w; $
将 $delta$ 换为 $1-delta$ 即得互补乘积 $u(1-delta)$ 的线性化。
]

#theorem[乘积线性化的精确性与凸包][
当 $delta$ 为二元量时，盒包络成立当且仅当 $w=u delta$，并使 $u in [L,U]$ 成为必要条件；Glover 形式类似地要求 $0<=u<=M$，且存在唯一 $w$。当 $delta in [0,1]$ 时，McCormick 可行集恰为凸包
$ (1-delta)(u_0,0,0)+delta(u_1,1,u_1), quad u_0,u_1 in [L,U], quad delta in [0,1]. $
Glover 形式是其 $L=0,U=M$ 的特例，但允许如 $(M/2,1/2,0)$ 这样的分数松弛点；而在二元点处总有 $w=u delta$。
]

对条件开关 $z$，系统
$ l z+(1-z)x_F <= x <= u z+(1-z)x_F $
在 $z=0$ 时强制 $x=x_F$，在 $z=1$ 时强制 $x in [l,u]$；对称情形 $l=-M,u=M$ 即 $z=1$ 时 $abs(x)<=M$。其连续松弛是凸的，并且恰为固定点 $(x_F,0)$ 与整个活动盒之并的凸包；耦合两个状态的系统具有相同刻画。若活动盒非退化，则在 $z=1/2$ 处可出现严格位于固定点和活动盒之外的内点。

对区间重叠，长度与分数分别取
$ L_o(a,b,c,d)=op("max")(0, op("min")(b,d)-op("max")(a,c)), quad rho=(L_o(a,b,c,d))/(b-a). $
在单调剖分 $B$ 上，关于二元格指示 $phi$、端点残量 $r$ 和分数 $rho$ 的 Big-$M$ 系统与 $sum rho=1$ 在覆盖区间且 $M$ 足够大时恰识别各格的精确重叠分数；构造取活动格起点 $op("max")(a,B_f)$ 即可证明完备性。

对相邻支集插值，有如下离散选择模型。

#definition[相邻支集 SOS2 权重][
设 $lambda_0,dots.h,lambda_(m+1)>=0$ 且 $sum_(d=0)^(m+1)lambda_d=1$。若存在 $k in \{0,dots.h,m\}$，使所有 $d!=k,k+1$ 的 $lambda_d$ 均为零，则称 $lambda$ 为相邻支集 SOS2 权重。
]

#theorem[SOS2 的代数等价与参数化][
一个权重向量属于相邻支集 SOS2 集合，当且仅当存在二元段选择器 $z$ 满足 Beale–Tomlin 线性系统。选定活动段 $k$ 后，唯一有
$ lambda=(1-t)e_k+t e_(k+1), quad z=e_k, quad 0<=t<=1. $
故该集合既紧致，又可用连续参数 $t$ 与离散段指标 $k$ 完全参数化；任意线性插值 $sum_d lambda_d y_d$ 落在相应两锚点所成线段上，因而落在锚点的凸包内。
]

有限极小化问题则使用 SOS1 选择器 $alpha_k in {0,1}$、$sum_k alpha_k=1$。若 $0<=f_k(x)<=u_k$，嵌套问题 $min_x min_k f_k(x)$ 等价于 $min_(x,alpha)sum_k alpha_k f_k(x)$，再借 McCormick 变量 $beta_k$ 写成 $min sum_k beta_k$，且任一最优解均满足 $beta_k=alpha_k f_k(x)$。对多个选项 $K$，将不交 Big-$M$ 上界合并为
$ v <= sum_(i in K) w_i y_i + M(1-sum_(i in K)y_i). $
当 $w_i<=M$ 时，合并式在二元选择器上与逐项版本等价；当 $abs(K)>=2$ 且 $w_i<M$ 时，其连续松弛严格更紧，下界形式亦然。

多重选择分拆以门变量 $u$、选择器 $z_i$ 和分拆变量 $w_i$ 满足 $sum_i z_i=u$、$sum_i w_i=x$，并以 $z_i$ 缩放各分支盒及透视化多面体约束 $A_i w_i+z_i c_i<=0$。当 $u=0$ 时全部变量坍缩为零；当 $u=1$ 时恰有一个分支激活，投影得到各分支多面体之并。透视化不可省略：若各分支均排除原点且分支数至少为二，非透视化约束甚至对 $u=0$ 和 $u=1$ 都不可行。一维情形正是相邻断点间的割线插值；类似地，门控等式
$ (z-1)M<=f-y<=(1-z)M, quad 0<=y<=z M $
在 $z=1$ 时给出 $y=f$ 且 $0<=f<=M$，在 $z=0$ 时给出 $y=0$ 且 $abs(f)<=M$。非降二元链则把 $2^m$ 个对称状态压缩到 $m+1$ 个代表元。

最后，标量互补约束 $u,v>=0$、$u v=0$ 的 Fortuny–Amat–McCarl 系统为
$ 0<=u, quad 0<=v, quad u<=M_1 b, quad v<=M_2(1-b), quad b in {0,1}. $
任一满足系统的二元 $b$ 均强制 $u v=0$；当 $M_1,M_2>=0$ 时，存在这样的 $b$ 当且仅当 $0<=u<=M_1$、$0<=v<=M_2$ 且 $u v=0$，规范选择是 $u=0$ 时取 $b=0$、否则取 $b=1$。原点处 $b=0,1$ 均可，而 $0<u+v$ 时解唯一。若将 $b$ 松弛到 $[0,1]$，则只有 $u v<=M_1M_2/4$，且该界在 $b=1/2$ 时可达；反之 $M_1<u$ 会切掉合法的互补点。按坐标施加同一系统即得非线性与线性互补问题的 Big-$M$ 表述，对线性互补问题还可由 $M_1$ 自动给出松弛上界，并得到箱约束乘子间的团不等式 $b_L+b_H<=1$。
