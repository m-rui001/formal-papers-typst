#import "/paper/lib/preamble.typ": *
#let unit-label = "最优化"
#set document(title: "最优化（1/2）——Optimization", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[最优化（1/2）]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Optimization]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[60 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 本章范围

本章按依赖顺序叙述 1848 个模块的内容，分为 110 节，涵盖 First Order、控制、变分分析、圆锥曲线、组合、Integer Programming、Game Theory、非线性规划、Monotone Operator、凸分析、Sum Of Squares、Linear Programming、Multiobjective、Minimax、非凸、互补性，等 89 个方向。各节先给出定义，再给出主要结果。

#remark[规模][First Order 242 个模块；控制 202 个模块；变分分析 190 个模块；圆锥曲线 104 个模块；组合 98 个模块；Integer Programming 83 个模块；Game Theory 76 个模块；非线性规划 75 个模块；Monotone Operator 63 个模块；凸分析 42 个模块；Sum Of Squares 41 个模块；Linear Programming 39 个模块；Multiobjective 37 个模块；Minimax 25 个模块；非凸 24 个模块；互补性 23 个模块。]
#pagebreak()
== 优化中的变分刻画与结构性质

设 $I$ 为有限指标集，$alpha >= 0$。$alpha$-公平效用 $psi_alpha$ 在 $t>0$ 上取
$ psi_alpha(t) = cases(op("log") t & alpha = 1, t^(1-alpha)/(1-alpha) & alpha != 1), $
并按 $t=0$ 时 $alpha<1$ 取 $0$、其余情形取 $-infinity$ 延拓到实轴；相应可分离目标为 $Psi_alpha(x)=sum_(k in I)psi_alpha(x_k)$。其导数为 $psi_alpha'(t)=t^(-alpha)$，延拓后上半连续。

#theorem[α-公平最优性的变分刻画][设 $S subset.eq bb(R)_(>= 0)^I$ 为凸集，$x^* in S$，且 $alpha=0$ 或所有 $x_k^*>0$。则 $x^*$ 在 $S$ 上最大化 $Psi_alpha$ 当且仅当
$ sum_(k in I) frac(x_k - x_k^*, (x_k^*)^alpha) <= 0, quad forall x in S. $
若 $alpha>0$ 且 $S$ 含有严格正点，则每个最大点都严格正；只要最大点存在，它便唯一。]

#proof[关键在切线上界：对 $u,v>0$ 有 $psi_alpha(v)-psi_alpha(u) <= (v-u)/u^alpha$，边界情形由延拓保持。最大性给出沿线段 $x^*+t(x-x^*)$ 的右导数非正，令 $t -> 0^+$ 即得必要条件；反之，将该不等式求和并逐坐标应用切线上界即得充分性。当 $alpha>0$ 时 $psi_alpha$ 在正半轴严格凹；将含零坐标的候选点与严格正可行点作凸组合会严格提高目标，故最大点必为正点，随后严格凹性给出唯一性。]

闭超矩形 $B=product_(i=1)^n[l_i,u_i]$ 凸且闭，直径为 $norm(u-l)_2$；沿最长边二等分所得两个闭子盒覆盖 $B$，且严格缩小平方直径。若固定其余坐标后，$g$ 的每个坐标切片都在对应区间上凹，则称 $g$ 在 $B$ 上边凹。凹函数、仿射函数及非负线性组合均为边凹，但 $x_1x_2$ 在 $[-1,1]^2$ 上边凹而不凹。两个非空紧实区间的 Hausdorff 距离等于其对应端点距离的最大值。

#theorem[Tardella 顶点极小定理][设 $g$ 在闭超矩形 $B$ 上边凹，无需连续。则对每个 $y in B$，存在顶点 $v$ 使 $g(v)<=g(y)$；因此 $g$ 在 $B$ 上的下确界等于它在全部角点上的有限最小值。]

对正权重 $w_k$、正增益 $g_k$ 与预算 $P>0$，水位 $lambda>0$ 唯一满足 $sum_(k in I)op("max")(0,w_k/lambda-1/g_k)=P$。

#proposition[可分离资源分配的水位解与 KKT 刻画][由上式定义的 $p_k=op("max")(0,w_k/lambda-1/g_k)$ 是在 $sum_(k in I)p_k<=P$、$p_k>=0$ 下 $sum_(k in I)w_k op("log")(1+g_k p_k)$ 的唯一全局最大点。对 $sum_(k in I)b_k x_k$ 在 $sum_(k in I)a_k x_k^2<=P$、$x_k>=0$ 下的问题，唯一最大点为 $x_k^*=b_k/(2 nu a_k)$，其中 $nu=frac(sqrt(sum_(k in I)frac(b_k^2,a_k)), 2 sqrt(P))$。更一般地，在非负约束与 $sum_(k in I)phi.alt_k(y_k)<=P$ 下最大化 $sum y_k$ 时，可微严格凸代价的 KKT 条件既必要又充分，并给出唯一解。]

设 $E$ 为实内积空间，$K:E->2^E$，$F:E->E$。称 $x$ 解拟变分不等式 $Q V I(K,F)$，若 $x in K(x)$ 且 $lr(chevron.l F(x), y-x chevron.r)>=0$ 对所有 $y in K(x)$ 成立。常值 $K$ 时它退化为 $V I(C,F)$；当各 $K(x)$ 非空闭凸时，解又等价于隐式投影不动点 $x=P_(K(x))(x-lambda F(x))$。

#theorem[Noor–Oettli 与 Nesterov–Scrimali 唯一可解性][设 $H$ 为实 Hilbert 空间，$F$ 为 $L$-Lipschitz 且 $rho$-强单调，$0<rho<=L$，每个 $K(x)$ 非空闭凸，且投影映射 $z |-> P_(K(x))(z)$ 关于 $x$ 一致 $l$-Lipschitz。记 $gamma=L/rho$ 与
$ theta(gamma)=frac(1, gamma(gamma+sqrt(gamma^2-1)))=1-sqrt(1-1/gamma^2). $
若 $l<theta(gamma)$，则 $Q V I(K,F)$ 有唯一解；进一步，将条件放宽为 $l L<rho$ 时，对每个 $x$ 解 $V I(K(x),F)$ 所得映射的压缩比为 $(L/rho)l$，其唯一不动点即唯一解。]

标量状态触发约束 $q<0=>c=0$ 等价于存在 $sigma>=0$ 使 $0<=q+sigma$ 且 $sigma c=0$，也等价于 $-op("min")(0,q)c=0$；双向互补 $q<0<=>c=0$ 是其严格加强。对有限指标集 $I,J$，合取型 $(forall i in I, q_i<0)=>(forall j in J,c_j=0)$ 可用二值变量 $zeta_i$ 与大 $M$ 线性化：
$ -zeta_i M <= q_i <= (1-zeta_i)M, quad -(1-product_(i in I)zeta_i)M <= c_j <= (1-product_(i in I)zeta_i)M. $
当 $M$ 任意时该条件充分；若 $abs(q_i),abs(c_j)<=M$，则它与原约束等价。其光滑逼近取
$ R_kappa(q)=product_(i in I)(1+e^(kappa q_i))^(-1), quad C_kappa(q)=product_(i in I)lr((1/2)(1-op("tanh")(kappa q_i)))=R_(2kappa)(q). $
当 $kappa -> +infinity$ 时，$R_kappa(q)$ 在所有 $q_i<0$ 时趋于 $1$，若某个 $q_i>0$ 则趋于 $0$；若所有 $q_i<=0$ 且恰有 $r$ 个零坐标，则趋于 $2^(-r)$。

设 $E$ 为实内积空间。若对所有 $x,y in K$，$lr(chevron.l g(x), y-x chevron.r)>=0=>f(x)<=f(y)$，则称 $(f,g)$ 在 $K$ 上伪凸；$K=E$ 时为全局伪凸。可微凸函数的梯度场给出伪凸对；对处处可微 $f$，全局伪凸等价于其梯度 $g$ 全局伪单调（Karamardian）。此外，伪凸对的驻点 $g(x^*)=0$ 是全局最小点。

#theorem[锚定 Baillon–Haddad 不等式][设 $f$ 的 Fréchet 梯度 $g$ 为 $L$-Lipschitz，$0<L$，$(f,g)$ 在 $E$ 上全局伪凸，且 $g(x^*)=0$。则对所有 $x in E$，
$ norm(g(x))^2 <= L lr(chevron.l g(x), x-x^* chevron.r). $]

例如 $f_0(x)=1-e^(-norm(x)^2/2)$ 的梯度 $g_0(x)=e^(-norm(x)^2/2)x$ 是 $1$-Lipschitz 且全局伪单调，故 $f_0$ 全局伪凸；在非平凡空间中 $f_0$ 并不凸，说明伪凸严格宽于凸性。相反，$-norm(x)^2/2$ 不全局伪凸。

== 增广拉格朗日、仿射约束优化与 Benders 分解

本节讨论线性耦合约束下的三类工具：分布式共识的交替方向乘子法、增广拉格朗日及其加速原始--对偶算法，以及两阶段规划的 Benders 割平面。以下指标集均有限。

#definition[共识状态与加权鞍点][
设 $J,D$ 为有限集，状态 $y=(u,v,lambda)$ 由局部变量 $u=(u_j)_(j in J)$、公共变量 $v$ 和乘子 $lambda=(lambda_j)$ 组成。共识可行条件为 $u_j=v$，目标函数为
$ phi(u,v)=sum_(j in J) f_j(u_j)+g(v). $
定义变分算子与加权半范数
$ F(u,v,lambda)=(-lambda, sum_j lambda_j, (u_j-v)_j), quad norm(y)_T^2=sum_(j,d) w_(j,d) v_d^2+sum_(j,d) lambda_(j,d)^2 / w_(j,d), $
其中 $w_(j,d)>0$。若 $y^*$ 可行，且其拉格朗日函数关于原始变量取极小、关于乘子取极大，则称 $y^*$ 为鞍点最优。]

#theorem[共识 ADMM 的变分不等式与遍历速率][
若 $y^*$ 鞍点最优，则 $v^*$ 全局极小化 $v |-> sum_j f_j(v)+g(v)$，且对所有状态 $y$ 有
$ phi(u,v)-phi(u^*,v^*)+chevron.l y-y^*,F(y)chevron.r >= 0. $
在正权重 $w$ 下，令 $hat(lambda)_j^+=lambda_j+w_j(v-u_j^+)$、$tilde(y)^+=(u^+,v^+,hat(lambda)^+)$，一步更新对所有测试状态 $z$ 满足
$ phi(u^+,v^+)-phi(u,v)+chevron.l tilde(y)^+-z,F(tilde(y)^+)chevron.r <= frac(1,2)(norm(z-y)_T^2-norm(z-y^+)_T^2). $
连续两步的交叉项非正，从而相对任意鞍点 $y^*$ 有 Fejér 界
$ norm(y^+-y)_T^2 <= norm(y^*-y)_T^2-norm(y^*-y^+)_T^2. $
时变权重满足 $w^((k)) <= (1+c_(k+1)) w^((k-1))$ 及其逆权重同类增长且 $sum c_k<infinity$ 时，加权距离一致有界，步长增量的加权平方可和且趋于零；Cesàro 平均 $bar(y)^i=i^(-1) sum_(k=0)^(i-1) tilde(y)^(k+1)$ 的变分不等式误差为 $O(1/i)$，常权重时上界化为 $frac(norm(y^*-y^0)_T^2,2i)$。]
#proof[
将增广拉格朗日配方，局部与全局一阶最优性分别给出变分不等式；相加并用 $hat(lambda)^+$ 替换乘子即得一步不等式。交叉项由 $g$ 的次微分单调性相消，求和得 Fejér 界；对时变权重先从乘积界控制范数，再对 $i$ 项平均即得 $O(1/i)$。]

#definition[增广拉格朗日与松弛化][
对箱约束区间，截断 $p="clamp"_(l,b)(x)$ 是满足 $p in lr(\{ q | l <= q <= b \})$ 且 $0 <= chevron.l p-x,q-p chevron.r$ 对所有可行 $q$ 成立的唯一投影。双侧约束 $u in u_min <= u <= u_max$、$c(u) in s_min <= s <= s_max$ 可改写为松弛等式 $(u,s)$ 满足 $c(u)=s$ 且 $s$ 落在相应箱中；两种可行集的投影相同，全局极小性等价，$c$ 连续时局部极小性也等价。
定义松弛显式增广拉格朗日
$ L_rho(u,s;y)=f(u)+chevron.l y,c(u)-s chevron.r+frac(rho,2)norm(c(u)-s)^2. $
当 $rho>0$ 时关于 $s$ 的极小点唯一，为 $s^*(u)="clamp"_(s_min,s_max)(c(u)+rho^(-1)y)$，消去后记 $L_rho^"elim"(u)=L_rho(u,s^*(u);y)$。内层屏障子问题使用箱对数屏障 $B_mu(w)=-mu sum_i (log(w_i-w_i^-)+log(w_i^+-w_i))$ 及两侧对偶乘子；KKT 消元给出 Schur 补系统，可用 Cholesky 分解求解。
对线性等式约束 $A x=b$（$E,F$ 为 Hilbert 空间，$A:E->F$ 连续线性，$b in F$，$f$ 凸），记
$ L(x,lambda)=f(x)+chevron.l lambda,A x-b chevron.r, quad L_rho(x,lambda)=L(x,lambda)+frac(rho,2)norm(A x-b)^2. $]

#theorem[增广拉格朗日的精确性与二阶结构][
若 $(x^*,lambda^*)$ 是 $L_rho$ 的鞍点，则 $A x^*=b$，且 $-A^*lambda^*$ 属于 $f$ 在 $x^*$ 的次微分；可微时即 $nabla f(x^*)+A^*lambda^*=0$。当 $rho>0$ 时，$x$ 全局极小化 $x |-> L_rho(x,lambda^*)$ 当且仅当 $x$ 是原约束问题的全局极小点。加入 $frac(epsilon,2)norm(x)^2$（$epsilon>0$）使目标 $epsilon$-强凸，故有唯一极小点；有限维中它随 $epsilon "downarrow" 0$ 选取最小范数约束解。
对松弛形式，在 $(u,s)$ 处精确二阶导数为
$ mat(delim: "(", H_L+rho J_c^T J_c, -rho J_c^T; -rho J_c, rho I), quad H_L=H_f+sum_k (y_k+rho(c_k(u)-s_k))H_(c_k), $
其中 $J_c=D c(u)$。显式 $L_rho$ 在光滑 $f,c$ 下光滑，而 $L_rho^"elim"$ 一般仅一阶可微而非二阶可微。上述块矩阵的 $(u,u)$ 块含约束曲率，高斯--牛顿近似把 $H_L$ 换成 $H_f$，其二次型为 $delta u^T H_f delta u+rho norm(J_c delta u-delta s)^2$；二者对仿射约束恒同，在 $c(u)=s$ 且 $y=0$ 时对任意非线性 $c$ 也重合。]

#proposition[仿射约束的加速原始--对偶与对偶快速梯度][
设 $F$ 为 $mu$-强凸且 $L$-光滑，$A:X->Y$ 为线性算子，$mu_A,L_A$ 为相应的强凸、光滑参数。加速原始--对偶梯度法维护状态 $(x^k,y^k,y^(k-1),x_f^k,y_f^k)$，以 $x_g^k=tau_x x^k+(1-tau_x)x_f^k$、$y_m^k=y^k+theta(y^k-y^(k-1))$、$y_g^k=tau_y y^k+(1-tau_y)y_f^k$ 作插值与动量外推，再作原始、对偶梯度步。取标准参数使 $theta in [1/2,1)$，在鞍点处由距离项与 Bregman 项组成的 Lyapunov 势 $V$ 满足
$ V_(k+1)<=theta V_k, quad V_k<=theta^k V_0; $
于是 $N$ 步原始精度、线性可行性和次优性均按几何速率下降，达到 $epsilon$ 精度只需 $N$ 与 $log(epsilon^(-1))/(1-theta)$ 同阶。
在对偶空间，Fenchel 共轭 $F^*(q)=op("sup")_x(chevron.l q,x chevron.r-F(x))$ 使 $Phi(y)=F^*(A^T y)$ 具有 $frac(L_A,mu)$-光滑梯度，并在适当闭子空间上 $frac(mu_A,L)$-强凸。常动量快速梯度法 $w^k=y^k+beta(y^k-y^(k-1))$、$y^(k+1)=w^k-eta nabla Phi(w^k)$ 几何收敛；原始恢复 $x^k=x^*(A^T y^k)$ 与相应对偶迭代精确交织。等距参数化保持强凸与光滑常数，非等距缩放则可能破坏它们。]

#theorem[Benders 分解、整数割与有限终止][
设 $C subset X times Y$ 凸，$f$ 凸且在非空纤维上下有界，则 $v(x)=op("inf"){f(x,y):(x,y) in C}$ 在投影上凸。若每个 $h_k$ 满足 $h_k(x)<=v(x)$ 于主问题域 $P$，则约束 $h_k(x)<=alpha$ 的松弛主问题以 $c(x)+alpha$ 的最优值为原问题下界；增加割不降低下界，若某个割在极小点取等则下界精确。
对二进制向量 $w,w_0$，置 $d_H(w_0,w)=sum_(i: w_0(i)=1)(1-w_i)+sum_(i: w_0(i)=0)w_i$。则 $1<=d_H(w_0,w)$ 当且仅当 $w!=w_0$；Laporte--Louveaux 割 $w |-> Phi_0-(Phi_0-L)d_H(w_0,w)$ 在 $Phi>=L$ 时有效，而用 $sum_(i: w_0(i)=0)w_i$ 定义的下排除割在 $L<=Phi_0$ 时支配它，并对反单调 recourse 有效。更一般地，Magnanti--Wong 型加强拉格朗日割 $y |-> eta+chevron.l pi,y chevron.r$ 在相应线性规划对偶可行时支配核心点割，多场景非负加权后仍成立。
多面体对偶由有限顶点生成元与 Farkas 衰退锥的有限射线生成元作 Minkowski--Weyl 分解，从而给出有限池 Farkas 可行性证书与不可行证书；据此，多场景线性规划 Benders 迭代在每步加入违反的射线割或顶点割时有限终止，并在单调风险聚合下收敛到全局最优。多面体上线性目标的可达性、紧集与闭约束交的可达性保证主问题极小点存在。]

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

== 双层优化的解集、流对偶与梯度理论

#definition[双层规划与可解集][
设上下层决策空间为 $U,L$，上下层目标为 $F,f$，不等式约束为 $G_p,g_q$。记
$ Phi = lr(\{ (x,y) in U times L | forall p, G_p(x,y) <= 0 and forall q, g_q(x,y) <= 0 \}), $
$ Omega(x) = lr(\{ y in L | forall q, g_q(x,y) <= 0 \}), quad Psi(x) = lr(\{ y in Omega(x) | forall z in Omega(x), f(x,y) <= f(x,z) \}). $
诱导区域为 $I = lr(\{ (x,y) in Phi | y in Psi(x) \})$，其上的 $F$ 极小点称为乐观解；若把 $y$ 限制为 $F(x,y)$ 在 $Psi(x)$ 上的最大点，则得悲观可解集。
]

#theorem[乐观与悲观解的存在性][
若 $F,f,G_p$ 连续、各 $g_q$ 连续可微且 $Phi$ 紧，$I$ 非空，并在每个 $y in Omega(x)$ 处满足下层 MFCQ，则 $I$ 紧且乐观解存在。若上层约束不依赖下层变量，反应映射在可行投影上下半连续，$Phi$ 紧且相应可行集非空，则悲观值函数下半连续，悲观解存在。
]

简单双层规划中，下层最优集可由参考解 $x_0$ 写成次水平集 $lr(\{ x in C | g(x) <= g(x_0) \})$；紧性与连续性保证上层解存在，严格凸性保证唯一，而次水平限制下的近似极小点随阈值趋于下层最优值收敛到精确解。多目标情形以 Pareto 反应集代替 $Psi$，正权重加权和给出内逼近；以优化为基础的分解则在适当映射与约束条件下，将单层问题的全局最优与双层规划的乐观最优相互等价。

#definition[分层图上的单位流][
设 $G$ 为带根 $r$ 与汇 $s$ 的分层有向无环多重图，弧 $a=(u,v)$ 赋予长度 $ell_a$。非负弧流 $w$ 若其净流量只在 $s$ 等于 $1$、只在 $r$ 等于 $-1$，其余顶点为 $0$，则称为单位流。记 $sigma_u$ 为 $r$ 到 $u$ 的最长路长，$tau_u$ 为 $u$ 到 $s$ 的最长路长，$mu_a$ 为经过 $a$ 的 $r$–$s$ 路最大长度，无路时取 $0$。
]

#theorem[路径分解与最长路对偶][
每个单位流都是若干 $r$–$s$ 路径指示向量的严格正凸组合。若 $s$ 自 $r$ 可达，则 $sum_a ell_a w_a$ 在全部单位流上的上确界等于 $sigma_s$；并且对任一位于某条 $r$–$s$ 路上的弧 $a=(u,v)$，有 $mu_a = sigma_u + tau_v + ell_a$。
]
#proof[
沿分层由源向汇分解正流，可把总流量 $1$ 分配到有限条无环 $r$–$s$ 路上，从而得到凸组合。任一这样的路长不超过 $sigma_s$，故线性目标不超过 $sigma_s$；最长路的指示向量本身是单位流，给出反向不等式。弧等式则在 $a$ 前接最长前段、后接最长后段即得。
]

对凸可微的参数下层规划，设可行集为 $Omega(x)$，响应集为 $S(x)$，最优值为 $phi(x)$。其拉格朗日量为
$ L(x,y,u,v) = Q(y) + sum_j u_j G_j(y) + sum_i v_i H_i(x,y), $
对偶值 $d^*(x) = op("sup")_(u >= 0, v) op("inf")_y L(x,y,u,v)$，对偶间隙 $tau(x) = phi(x) - d^*(x)$。若存在 $u >= 0,v$ 使 $Q(y) <= op("inf")_z L(x,z,u,v) + epsilon$，称 $(x,y)$ 具有 $epsilon$-松弛对偶提升。

#theorem[对偶间隙与松弛提升][
若每个可行 $x$ 的响应集非空，则精确对偶可行点与双层可行点重合，当且仅当每个可行 $x$ 都具零对偶间隙。对 $y in S(x)$，$epsilon$-松弛对偶提升存在当且仅当 $epsilon >= tau(x)$；在临界值处，当且仅当对偶上确界可达。
]

同样的阈值现象对 Wolfe 与 Mond–Weir 型松弛成立，强对偶点的响应对可提升到所有这些放宽。诱导区域还可用值函数条件 $f(x,y) <= phi(x)$ 无条件刻画，并在相应有界情形转成实值条件；下层凸性、可微性与 MFCQ 下可由 KKT 系统单层化，线性情形则由对偶可行性与零间隙单层化。

若干辅助结果支撑上述框架。二元域下图的凸包与二元向量柱面相交恰恢复原下图，故线性割的有效性可在凸包上检验。双变量 $(rho_1,rho_2)$-弱凸性对模数单调、可加与切片封闭，且凸 Lipschitz 函数的乘积 $x P(y)$ 在 $L_P^2 <= rho_1 rho_2$ 时为该弱凸，覆盖坐标 $ell_1$ 与组 $ell_(2,1)$ 正则。局部一致水平有界性保证有限维纤维极小可达与有界，Tikhonov 二次项保持此性质；Savard–Gauvin 辅助问题把 KKT 路径切向可行性化为严格下降方向；参数 Moreau 包络给出近端解的 Lipschitz 性、弱凸性、精确梯度与复合误差界。

最后设 $g(x,dot.op)$ 在实 Hilbert 空间 $F$ 上为 $C^2$ 且 $mu_g$-强凸，$y^*(x)$ 为其唯一极小点。记混合偏导算子 $nabla^2_(x y) g$ 与 $nabla^2_(y y) g$，替代超梯度
$ h_f(x,y) = nabla_x f(x,y) - nabla^2_(x y) g(x,y) [nabla^2_(y y) g(x,y)]^(-1) nabla_y f(x,y) $
满足隐式梯度定理：约化目标 $Phi(x)=f(x,y^*(x))$ 的 Fréchet 梯度等于 $h_f(x,y^*(x))$，且 $y^*$ 与 $nabla Phi$ 的 Lipschitz 常数分别由 $C_(g x y)/mu_g$ 和相应联合常数乘以 $1+C_(g x y)/mu_g$ 控制。用截断 Neumann 级数逼近逆 Hessian 所得随机估计，其期望与 $h_f$ 的偏差不超过 $(C_(g x y) C_(f y)/mu_g)(1-mu_g/L_g)^K$，并具有显式的均方与期望范数光滑界。

== 箱投影、块坐标下降与支路潮流

设 $iota$ 有限，$l,u:iota-> overline{bb(R)}$。记
$
Omega(l,u)=lr(\{x in bb(R)^iota divides l_i<= x_i<= u_i\ forall i\}).
$
若 $l_i<= u_i$、$l_i!=+infinity$、$u_i!=-infinity$，称其为非退化扩展箱；若更有 $l_i<u_i$，则称严格扩展箱。令 $P_(a,b)(t)$ 为 $t$ 在区间 $\{s:a<= s<= b\}$ 上的截断，端点无穷时按自然约定，例如
$
P_(a,b)(t)=cases(
 t & a=-infinity and b=+infinity,
 min(t,b) & a=-infinity,
 max(t,a) & b=+infinity,
 max(a,min(t,b)) & "其他").
$

#definition[扩展箱投影][
逐坐标作用得到的映射
$
(Pi_(l,u)x)_i=P_(l_i,u_i)(x_i)
$
称为到扩展箱 $Omega(l,u)$ 的欧氏投影。该箱非空当且仅当上述非退化条件成立，且总为凸闭集。
]

#theorem[箱投影的变分性质][
设 $Pi=Pi_(l,u)$ 为任一非退化扩展箱的投影。则 $Pi$ 的值域含于 $Omega(l,u)$，在 $Omega(l,u)$ 上为恒等映射并且幂等；对任意 $x$ 与 $y in Omega(l,u)$，有变分不等式
$
lr(chevron.l x-Pi x, y-Pi x chevron.r)<= 0.
$
此外
$
norm(Pi x-Pi y)^2<= lr(chevron.l x-y, Pi x-Pi y chevron.r),
$
故 $Pi$ 为 $1$-Lipschitz。它在严格扩展箱的内部光滑且导子为恒等，而在任一有效有限边界坐标处不可微。对 $max(t,0)$ 的光滑化可得到投影的 $C^1$ 近似，其一致误差与光滑参数同阶。
]

现考虑箱约束加权对数水填充。对有限指标集 $I$、权重与增益 $w_k,g_k>0$、上界 $u_k>=0$ 及水位 $lambda>0$，置
$
p_k(lambda)=min\{u_k,max\{0,w_k/lambda-1/g_k\}\},wide
S(lambda)=sum_(k in I)p_k(lambda).
$

#theorem[水填充与单纯形投影][
若 $0<P<sum_(k in I)u_k$，则存在正水位 $lambda$ 使 $S(lambda)=P$，且 $p(lambda)$ 是函数
$
p|-> sum_(k in I)w_k\,op("ln")(1+g_k p_k)
$
在箱约束与预算约束下的全局最优解；若 $P>= sum u_k$，则上界向量唯一最优。任意两个给出同一总分配的正水位诱导相同的坐标分配，且当至少一个坐标严格位于 $(0,u_k)$ 内时水位唯一。另一方面，对任意实向量 $d$ 与 $gamma>0$，存在唯一 $eta$ 使
$
s_j=max\{-d_j/(2 gamma)+eta,0\},wide sum_j s_j=1,
$
此 $s$ 是 $sum_j(d_j p_j+gamma p_j^2)$ 在概率单纯形上的唯一极小点。
]

前者由 $S(lambda)$ 的连续单调性与介值定理得到，后者是凸二次规划的拉格朗日乘子条件。其有界箱特例的极端点正是基数等于预算的 $0$-$1$ 向量，顶点数为相应二项式系数；加权 $ell^1$ 基追踪在非负权重下必达到，并满足无条件的 KKT 强对偶，加权 Lasso 则具有与任一相容向量比较的加权 $ell^1$ 界并由强制性达到极小。对无条件凸泛函 $Phi$ 与箱残量 $R(z)=z-Pi(z)$，松弛满足
$
inf_(y in Omega(l,u))Phi(z-y)=Phi(R(z)),
$
而广义松弛投影由法向修正与近端映射相加给出。

#theorem[循环块坐标下降的极限最优性][
设 $E_i$ 为有限维实赋范空间，$X_i$ 为闭集，定义
$
Phi(z)=f(z)+sum_i g_i(z_i)
$
于乘积 $product_i X_i$ 上，并按坐标块循环极小化得到有界序列 $x^k$。若某收敛子列的极限 $x^*$ 处各块极小点唯一，则 $x^*$ 可行、有限值且为逐块极小点；进一步，当 $f$ 为 $C^1$ 且各 $g_i$ 不取值 $-infinity$ 时，
$
0 in partial_L lr(Phi+delta_{product_i X_i})(x^*).
$
在 $x^*$ 处具有唯一块极小点的任一聚点均满足同一条件；只有两个坐标块时不需要唯一性。纯光滑情形化为相应负块微分属于极限法锥。
]

证明要点是目标值沿迭代单调不增，结合有界性与下半连续性，在每个坐标块上取极限极小化不等式，再由极限次微分的和规则得到包含关系。

下面转向支路潮流。设 $s,t:E-> V$，$P_e,Q_e$ 为有功、无功支路功率，$l_e>=0$ 为电流模平方，$v_i>=0$ 为电压模平方。节点净支路流为
$
F_i=sum_(t(e)=i)(P_e-r_e l_e)-sum_(s(e)=i)P_e.
$
基本方程包括欧姆电压降
$
v_(t(e))=v_(s(e))-2(r_e P_e+x_e Q_e)+(r_e^2+x_e^2)l_e,
$
节点功率守恒、$l_e>=0$、电压箱约束及热容量约束 $P_e^2+Q_e^2<= s_e^2$。精确交流关系为 $P_e^2+Q_e^2=v_(s(e))l_e$，其二阶锥松弛把它改为 $P_e^2+Q_e^2<= v_(s(e))l_e$。

#theorem[径向树上的闭式解与锥松弛][
设 $T$ 为以参考节点为根的径向树，$A$ 为非参考节点的线—节点关联矩阵，$D$ 为后代矩阵。则
$
A D^T=-1,wide A^(-1)=-D^T,
$
从而消去支路功率后有 $P=-D(p-r l)$。在无损线性化模型中，支路流等于对应子树的负荷和，节点电压降由 $2D^T"diag"(r)D$ 给出；当 $r_e>=0$ 时该矩阵半正定。二阶锥可行集在 $(P,Q,v,l)$ 上联合凸，而精确交流支路集非凸；对单支路，$r!=0$ 时精确可行集是椭圆，非空当且仅当 $4p_"out"r<= v_"in"$，最小电流为
$
frac(v_"in"-2p_"out"r-sqrt(v_"in"^2-4v_"in"p_"out"r),2r^2),
$
相应无功控制唯一达到最小损耗。正电压的径向解还可实现为复相量，并给出由基尔霍夫电流定律导出的支路电流上界。
]

#proof[
按树自叶向根归纳即可证明关联与后代矩阵的对偶关系：$(A D^T)_(m n)$ 统计从支路 $m$ 的送端到 $n$ 的路径，树结构使该和除对角项外成对抵消。于是 $A$ 可逆且逆为 $-D^T$；将节点平衡代入欧姆方程便得到消元形式及线性化闭式。单支路部分只需对二次型配方，判别式负性给出椭圆，椭圆上电流的最小值由左端点给出。最后以复相量满足同一模平方关系即可完成实现。
]

== 机会约束、分布鲁棒优化与低秩重构

#definition[机会约束的可行性][
设决策空间为 $X$，随机向量为 $xi$，约束函数为 $g_1,dots.h,g_m$。联合满足事件为
$ cal(S)(x)=\{xi | g_j(x,xi)≤0,quad forall j\} $。
给定概率测度 $P$ 与风险水平 $epsilon$，称 $x$ 满足单联合机会约束，若
$ P(cal(S)(x))≥1-epsilon $。
若此式对模糊集 $cal(P)$ 中所有 $P$ 成立，则为分布鲁棒可行；以经验测度替代 $P$ 并以样本满足率检验，则为样本可行。目标值不超过 $f$ 时，相应称为水平 $f$ 可行。
]
场景方法把独立样本上的概率要求转化为有限个凸约束。若样本问题及其所有单约束移除问题的极小点唯一，则支撑约束数受决策维数 $d$ 的 Radon 界控制。

#theorem[场景方法与矩形箱的覆盖率界][
在上述凸场景规划中，样本外违反概率超过 $epsilon$ 的尾部概率不超过二项尾
$ B(d-1,N,epsilon)=sum_(i=0)^(d-1) binom(N,i)epsilon^i(1-epsilon)^(N-i) $。
该二项尾及其 Beta 密度给出 Alamo 样本量界。对独立 $p$ 维有界随机向量，样本矩形箱以至少 $1-beta$ 置信度具有 $1-eta$ 的质量，所需样本量可取
$ N ≥ ceil(1/eta * e/(e-1) * (2p-1+ln(1/beta))) $。
若约束在箱上对随机向量凸，则只需验证 $2^p$ 个顶点。对高斯线性半空间，标准分位数条件等价于椭球稳健约束；条件于箱事件时，椭球—箱证书给出相应的条件概率下界。
]
分布鲁棒版本则以模糊集代替固定分布，并用相对变差距离和修剪分布统一描述。

#definition[Wasserstein 模糊球、相对变差距离与修剪][
设 $hat P$ 为名义分布，$S$ 为支撑集。半径 $rho$ 的 $r$-Wasserstein 模糊球由满足 $P(S^c)=0$ 且 $W_r(P,hat P)≤rho$ 的概率测度组成；取经验测度即得经验球。相对变差距离定义为
$ "rvd"(P,hat P)=inf\{alpha≥0 : P(E)≤alpha hat P(E),quad forall E\} $，
其中 $E$ 遍历可测集；半径为 $M$ 的 RVD 球由 $"rvd"(P,hat P)≤M$ 定义。对样本 $xi_1,dots.h,xi_N$ 与 $0<alpha≤1$，满足 $0≤b_i≤(N alpha)^{-1}$、$sum b_i=1$ 的权重给出修剪分布 $B=sum b_i delta_{xi_i}$，这些分布构成经验 $(1-alpha)$-修剪集。扰动风险水平是使名义事件概率不超过 $alpha$ 推出所有模糊分布下事件概率不超过 $epsilon$ 的最大水平；在非原子标准 Borel 情形，RVD 球的最优水平为 $epsilon/M$。
]
在 $1$-Wasserstein 球上，最坏情形可完全显式化，并与有限线性规划对偶相合。

#theorem[1-Wasserstein 最坏情形与有限线性规划对偶][
设 $E$ 为有限维赋范空间，$S$ 为开安全集。经验 $1$-Wasserstein 球上 $P(S^c)$ 的最大值由显式离散分布达到：按距离 $d_i="dist"(xi_i,S^c)$ 排序，以预算 $theta N$ 贪心填充前缀，并在至多一个分界坐标上取分数质量，所得最优值有解析表达式。故分布鲁棒机会约束等价于确定性约束。对安全半空间 $S=\{xi:phi.alt(xi)≥b\}$，所需距离为
$ max(b-phi.alt(xi_i),0)/norm(phi.alt) $，
并可用二进制变量与足够大的常数线性化。对修剪 $1$-Wasserstein 模糊集上的分段仿射期望，最坏值等于一个有限线性规划的对偶值，强对偶且达到；最坏 CVaR 亦有同样的极小极大交换与有限线性规划证书，从而给出分布鲁棒联合机会约束的充分条件。
]
另一条主线是半定规划的低秩因子化及其二阶临界点。

#theorem[半定规划的因子化与泛型全局最优性][
考虑 $n$ 维等式约束半定规划
$ min\{ "tr"(C X) : X∈cal(S)_+^n,quad "tr"(A_k X)=b_k,quad k=1, ..., m\} $。
其秩 $p$ 因子化以 $Y∈bb(R)^(n times p)$ 为变量，满足 $"tr"(A_k Y Y^T)=b_k$，目标为 $f_C(Y)="tr"(Y^T C Y)$。若约束梯度 $A_k Y$ 线性无关，称 $Y$ 正则；此时切空间与法空间正交分解，Riemannian 梯度为
$ "grad" f_C(Y)=2S(Y)Y $，
其中 $S(Y)=C-sum_k mu_k A_k$ 为对偶松弛。半定规划可行集紧致非空时，极端点秩满足 Barvinok–Pataki 界 $r(r+1)/2≤m$，故当 $p(p+1)/2>m$ 时，因子化与半定规划的全局极小值一致。进一步，在流形正则且 $m<p(p+1)/2$ 时，对几乎处处的对称代价矩阵，每个一阶临界点列秩亏；于是每个二阶临界点是全局最优，随机对称扰动下亦然。
]
最后，基数约束也可借助互补变量连续化。

#proposition[基数约束的连续重构][
设 $Omega subset.eq bb(R)^n$，$alpha∈bb(N)$。基数约束问题为
$ min\{ f(x): x∈Omega,quad norm(x)_0≤alpha\} $。
定义互补集 $\{(x,y):x_i y_i=0,quad forall i\}$ 与辅助集合
$ cal(Y)_alpha=\{ y∈[0,1]^n : sum_(i=1)^n y_i≥n-alpha\} $，
其连续松弛为
$ cal(R)_alpha=\{(x,y)∈Omega times cal(Y)_alpha:x_i y_i=0,quad forall i\} $。
对任一可行 $x$，令 $y_i=1$（若 $x_i=0$）且 $y_i=0$（否则），得到松弛可行对；反之，任一松弛可行对的投影 $x$ 满足 $norm(x)_0≤alpha$。并且 $(x,y)$ 为松弛的全局极小点当且仅当 $x$ 为原问题的全局极小点。当 $alpha≤n$ 时，若 $(x,y)$ 为局部极小点，则 $norm(x)_0=alpha$ 当且仅当 $y$ 是使 $(x,y)$ 局部极小的唯一辅助向量；若 $norm(x)_0<α$，则存在另一辅助向量给出同样的局部极小值。
]

== 组合优化中的多面体、次模性与贪心逼近

先考察二分分配问题。设 $N,K,C$ 为非负整数，定义容量约束次随机分配多面体
$ cal(P)_(N,K,C) = lr(\{ w : [N]times[K] -> bb(R) | 0 <= w_(n k) <= 1, sum_(n=1)^N w_(n k) <= 1, sum_(k=1)^K w_(n k) <= C \}) $
并令 $cal(B)_(N,K,C)$ 为其中取值于 $lr(\{0,1\})$ 的矩阵之集，称为二值分配集。二值分配自然是二分匹配；每行恰有一个 $1$ 时对应单射分配。

#theorem[分配多面体的整性][
对任意 $N,K,C$，$cal(P)_(N,K,C)$ 等于 $cal(B)_(N,K,C)$ 的实凸包，且其极点恰为二值分配。因此对任意实权重 $c_(n k)$，线性目标 $sum_(n,k) w_(n k) c_(n k)$ 的最大值可在某个二值分配处取得。
]

#proof[
关键是极点的支撑结构。若极点矩阵的支撑含偶圈，沿圈交错加减小量可保持所有行、列约束，得到两个不同可行点的中点，矛盾；故支撑为二分森林。若某列未满或某行未达容量，可沿森林调整而增加一个正元，仍非极点。于是所有正元必为 $1$，行列和条件遂化为二值分配。线性目标在有界闭多面体上取最大，故在极点处取最大。
]

矩形匹配的对偶由势函数刻画。设 $I,J$ 有限且 $|I| <= |J|$，权重为 $w : I times J -> bb(R)$。称 $(u,v)$ 可行，若 $v_j >= 0$ 且 $w_(i j) <= u_i + v_j$ 对所有 $i,j$ 成立。

#theorem[匈牙利强对偶][
在上述条件下，存在单射 $sigma : I arrow.r.hook J$ 及可行势 $(u,v)$，使
$ sum_(i in I) w_(i, sigma(i)) = sum_(i in I) u_i + sum_(j in J) v_j . $
若所有 $w_(i j) >= 0$，还可要求 $u_i >= 0$。互补松弛给出被选边与势的紧性条件。
]

转向集合函数。设 $E$ 有限，$f:2^E -> bb(R)$ 满足 $f(emptyset)=0$。若
$ f(S)+f(T) >= f(S inter T)+f(S union T) $
对所有 $S,T subset.eq E$ 成立，称 $f$ 为次模函数。对 $z:E->bb(R)$，取按 $z$ 非增排列的枚举 $sigma$，并记 $n=|E|$、$P_i=\{sigma(1),...,sigma(i)\}$、$P_0=emptyset$。定义其洛瓦兹扩张
$ hat(f)(z) = sum_(i=1)^n z_(sigma(i)) (f(P_i)-f(P_(i-1))) . $
该值与排列的选取无关。

#theorem[洛瓦兹次模凸性定理][
对满足 $f(emptyset)=0$ 的 $f:2^E -> bb(R)$，$f$ 次模当且仅当 $hat(f)$ 在 $bb(R)^E$ 上凸。此时 $hat(f)(z)$ 等于所有枚举所给贪心向量之线性形式 $sum_e z_e g_e^sigma$ 的最大值，且每个 $g^sigma$ 位于 $f$ 的基多面体中并在相应线性目标上最优。
]

#proof[
必要性由凸性给出次可加性，再取 $0,1$ 指示向量得到次模不等式；充分性沿非增排列把 $z$ 写成层饼积分的极限，每层对应一个前缀集，次模性给出边际递减，故扩张为支撑函数，从而是凸的。
]

#theorem[次模最大化的近似保证][
设 $f:2^E -> bb(R)$ 单调次模且 $f(emptyset)=0$。对 $O subset.eq E$、$|O| <= r$，基数约束贪心输出 $S_r$ 满足
$ f(S_r) >= (1 - exp(-1)) f(O) . $
若以 $T$ 步离散连续贪心得到分数向量再作管道舍入，则同一近似保证仍成立，误差为 $O(r^2 M/T)$，其中 $M$ 为单点值上界。对非单调非负次模函数，局部搜索在 $|E|=d$ 的地面集上以阈值 $1+epsilon/d^2$ 运行，输出 $S$ 满足
$ op("max")(f(S), f(E without S)) >= (1/3 - epsilon/d) f(C) $
对任意 $C subset.eq E$；当 $f$ 关于补集对称时，系数可改进为 $1/2 - epsilon/d$。
]

#proof[
单调贪心每一步的边际至少为剩余最优增量的 $1/r$，归纳得 $f(O)-f(S_i) <= (1-1/r)^i f(O)$，取 $i=r$ 并用 $(1-1/r)^r <= exp(-1)$。连续贪心把同样的微分不等式用于 $T$ 步欧拉离散，离散误差累计为 $O(r^2 M/T)$；局部搜索的界来自把任一 $C$ 分成与 $S$ 的交、差及补集三部分，并利用单元素增删的近似局部最优性。
]

例如，当 $N=K=2,C=1$ 时，全为 $1/2$ 的矩阵属于 $cal(P)_(2,2,1)$ 但不属于 $cal(B)_(2,2,1)$，它是两个二值分配的中点，故二值集真包含于该多面体。同一多面体与次模工具还给出分数背包的密度贪心最优性、区间数据最小最大后悔的中点二倍近似、最大生成树的割环瓶颈刻画、非负权最短路、集合覆盖的对数贪心界与装箱的连续下界；法向切割压缩保持可提取件的重数，从而保持最优利润。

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

== 组合优化的离散凸性、贪心与对偶

#definition[次模函数与多拟阵][
设 $E$ 为有限集，$f: 2^E -> RR$。对 $e in E$ 与 $S subset.eq E$，记边际收益
$ Delta_e f(S)=f(S union lr(\{e\}))-f(S). $
若 $S subset.eq T$ 且 $e in.not T$ 时 $Delta_e f(T) <= Delta_e f(S)$，则称 $f$ 次模；若它还满足 $f(emptyset)=0$ 且单调，则称为多拟阵秩函数。
]

对满足 $sum_(e in S)x_e <= f(S)$ 的向量 $x$，使等号成立的 $S$ 称为紧集。次模性使两个紧集的并、交仍为紧集，并给出紧集族的格结构；这是多拟阵、基多面体与交并消去技术的基础。

另一类离散凸性来自可分函数。设 $c_i: NN -> RR$，第 $r+1$ 个单位的边际成本为 $d_i(r)=c_i(r+1)-c_i(r)$。若每条 $d_i$ 单调不减，则从零分配起每次把一单位加到 $d_i(n_i)$ 最小的坐标，所得序列称为贪心前缀链，记其第 $q$ 项为 $g(q)=(g_i(q))$。

#theorem[可分凸分配][
若各坐标边际成本单调不减，则 $g(q)$ 在所有总量恰为 $q$ 的整数分配中最小化 $sum_i c_i(n_i)$。更一般地，对任意基数函数 $phi.alt: NN -> RR$ 和任意分配 $n$，令 $q=sum_i n_i$，则
$ sum_i c_i(g_i(q)) + phi(q) <= sum_i c_i(n_i) + phi(q). $
因此，含总量上界和基数条件的优化可化为沿这条链选择满足条件的下标。
]

#proof[
关键是对已用边际作交换：若某个较大的已用增量存在，而当前可用的最小增量未被采用，把一个单位从前者移到后者不会增大成本。由于各坐标内的增量单调，已用增量必为各序列的前缀，故重复交换即得到贪心前缀链。
]

#theorem[次模贪心近似][
设 $f$ 归一、单调且次模，$Q$ 为候选集，$k >= 1$。每次加入 $Q$ 中当前边际收益最大的元素，经 $k$ 步得到 $S_k$，则对任意 $S subset.eq Q$ 且 $abs(S) <= k$，
$ f(S_k) >= (1 - (1 - 1/k)^k) f(S) >= (1 - e^(-1)) f(S). $
对于达到阈值 $Gamma$ 的次模覆盖问题，在截断函数 $S |-> min(f(S), Gamma)$ 上使用按成本加权的同类贪心，所得成本至多为最优成本的对数倍，对数中的比值为最大与最小正单点增益之比。
]

#proof[
每次贪心选择至少得到最优集剩余差额的 $1/k$，故剩余差额按因子 $1-1/k$ 递减；迭代即得有限步界。截断保持单调性与次模性，从而把覆盖目标化归为同一次模最大化框架。
]

#definition[全单调矩阵][
设行、列均线性有序。矩阵 $M$ 称为 Monge 矩阵，若 $r_1 <= r_2$ 且 $c_1 <= c_2$ 时
$ M_(r_1 c_1)+M_(r_2 c_2) <= M_(r_1 c_2)+M_(r_2 c_1). $
若 $r_1<r_2$、$c_1<c_2$ 且 $M_(r_2 c_1) <= M_(r_2 c_2)$ 蕴含 $M_(r_1 c_1) <= M_(r_1 c_2)$，则称 $M$ 对最左行极小全单调。
]

#theorem[全单调行极值][
有序可消交换加法幺半群上的 Monge 矩阵对最左行极小全单调。对任意 $m times n$ 全单调矩阵，线性时间行极值算法仅用 $O(m+n)$ 次元素读取即可给出每行的唯一最左极小列。给定前一行值 $v_k$，若 $w$ 满足四角不等式
$ w(a,c)+w(b,d) <= w(a,d)+w(b,c) quad (a<=b<=c<=d), $
则转移矩阵 $M_(j k)=v_k+w(k,j)$（$k<=j$，其余为 $+infinity$）全单调，故一维四角动态规划可用一次线性扫描完成。
]

#proof[
列约简时，若某列在后一行已不优于前一保留列，全单调性保证它不可能成为该行及更后行的最左极小，因而可以删除。每列至多进出栈一次，最终列数不超过行数；递归求出偶数行极小后，行极小的单调性把每个奇数行的候选限制在相邻两个偶数行极小之间，故总比较次数为线性。
]

设顶点势 $pi: V -> K$，称其可行，若对每条弧 $u -> v$ 有 $pi_v-pi_u <= c_(u v)$；相应约化权为 $c_(u v)+pi_u-pi_v$。

#theorem[势函数与最短路对偶][
设有限有向图的弧权取值于线性有序阿贝尔群。可行势存在当且仅当每个有向闭路的总权非负。此时从 $s$ 到 $v$ 的最短游走达到下确界，且可由至多 $abs(V)-1$ 条弧实现；至多 $abs(V)-1$ 轮松弛递推随后稳定。若存在 $s$–$t$ 路径 $P$ 满足 $c(P)=pi_t-pi_s$，则 $P$ 最短，同时 $pi$ 最大化 $pi'_t-pi'_s$，这正是带互补松弛的最短路强对偶。
]

#proof[
若 $pi$ 可行，沿闭路求和便得闭路权非负。反之，加入零权超源点，取各顶点最短路权为势，三角不等式给出可行性。闭路非负使最短游走可删去重复顶点，故长度有界，松弛递推稳定；可行势给所有 $s$–$t$ 路径下界，而取等号的路径同时达到原始上界。
]

在图上，这些工具给出若干对应结论：最小生成树的全局最优等价于基本圈极大性与基本割极小性，排序选边的贪心过程产生最优森林；非负成本下，斯坦纳树的无向多商品流描述与原整数问题同值，负成本时该等价失效；旅行商多面体由子回路消去与梳不等式给出有效松弛，而路线反转、换点、2-opt 与段交换在保持客户多重集的同时实施局部改进，其中对称权重下全程反转不改变成本，而 2-opt 可严格降低成本。有限度量还可期望 $O("log" n)$ 失真地嵌入分层树，变量邻域下降则在有限目标像上终止于邻域局部极小，并由对偶下界给出相对间隙。

== 组合优化中的装箱、选址、布局与离散势函数

设容量为 $L$。列表装箱将项长 $(a_i)$ 分入非空箱 $B_1,dots.h,B_m$，每箱和不超过 $L$，各箱拼成原列表的排列；可行时最小箱数记 $m_L(a)$。多重装箱以需求 $q_t$、长度 $ell_t$ 描述：每个非零箱型 $b$ 满足 $sum_t ell_t b_t <= L$，逐类型累计为 $q_t$，最小箱数记 $m_L(ell,q)$。置换不改变可行性，增容不增最小箱数。

#theorem[装箱的体积界与紧性][若实例可行，则
$ ceil(sum_i a_i / L) <= m_L(a), quad sum_i a_i <= m_L(a) L, $
且最小箱数可达到。多重情形同样满足
$ ceil(sum_t ell_t q_t / L) <= m_L(ell,q), quad sum_t ell_t q_t <= m_L(ell,q) L . $
若需求仅在类型 $t_0$ 且 $0 < ell_(t_0) <= L$，则
$ m_L(ell,q) = ceil(q_(t_0) / floor(L / ell_(t_0))) . $
界未必紧：$L=3$、$(2,2,2)$ 的最小箱数为 $3$ 而界为 $2$；$L=6$、$(3,4,4)$ 亦然。]

#proof[对可行装箱逐箱求和得总体积不等式，故箱数至少为 $ceil(sum_i a_i / L)$。若每项均不超过容量，把各项单独装箱便给出可行方案，故最小值存在；多重情形对逐类型求和应用同一论证。需求集中于单类型时，每箱至多容纳 $floor(L / ell_(t_0))$ 件，按此容量装满并在末箱放入余数即达该界。]

实内积空间中，点 $x$ 到线段 $[a,b]$ 的最近点由截断参数
$ t = max(0, min(1, lr(chevron.l x-a, b-a chevron.r) / norm(b-a)^2)) $
给出，即 $a + t(b-a)$；它由变分不等式刻画、唯一，且到线段的距离为 $1$-Lipschitz。设车辆 $k$ 的候选请求集 $L_k$ 由取送距离均小于其半径 $rho_k$ 定义；令 $C_k = L_k without union.big_(j != k) L_j$，并令 $M$ 为属于至少两个 $L_k$ 的请求集。则各 $C_k$ 两两不交且与 $M$ 不交，并且
$ abs(union.big_(k) L_k) = sum_k abs(C_k) + abs(M) . $
请求 $r$ 属于 $C_k$ 当且仅当它仅属于 $L_k$，故上式按所属候选数分类即得。

令 $I,J$ 为有限需求点与候选设施，$p$ 元设施集 $S subset.eq J$ 的服务半径为
$ rho_d(S) = max_(i in I) min_(j in S) d_(i j), quad r_p = min_(abs(S)=p) rho_d(S) . $
则 $rho_d(S) <= r$ 等价于每个需求点在半径 $r$ 内有开放设施；扩大 $S$ 或增大 $p$ 均不增半径，且最优值必为某个 $d_(i j)$。指派 $(x,y,z)$、投影割 $(y,z)$ 与距离层公式均精确。对 $y$ 的支撑 $S$，割
$ Gamma_i(j;y) = d_(i j) - sum_(d_(i j') < d_(i j)) (d_(i j) - d_(i j')) y_(j') $
满足 $Gamma_i(j;y) <= z$（遍及 $i,j$）当且仅当 $rho_d(S) <= z$。

#theorem[离散中心的临界分离][若 $y >= 0$ 且 $sum_j y_j >= 1$，则存在 $j$ 使 $y_j > 0$ 且 $j$ 最大化 $Gamma_i(j;y)$。按 $d_(i j)$ 递增排列设施后，累计 $y$ 首次达到 $1$ 处的临界设施可取为此 $j$，故投影割可精确分离。三类公式的最优值均为 $r_p$。]

对 $n$ 个设施，布局为置换 $pi$。设 $B_pi(u,v)$ 为布局中位于 $u,v$ 之间的设施集，中心距与目标为
$ d^pi_(u v) = (ell_u + ell_v)/2 + sum_(k in B_pi(u,v)) ell_k, quad O(pi) = sum_(u < v) w_(u v) d^pi_(u v) . $
反转布局保持此距离与 $O(pi)$，有限性保证最优可达；整数 $ell,w$ 时 $2 O(pi)$ 为整数。令 $x_(i k j)=1$ 表示 $k$ 严格介于 $i,j$，则中心距线性分解为固定半长项与 $x$ 的线性项，此即 Amaral 公式。

#theorem[单行布局的精确性][二进制数组满足 Amaral 三元约束与三角形约束，当且仅当它是某布局的介于性指示；该布局除左右反向外唯一。因此该混合整数公式的最优值等于 $O(pi)$ 的全局最小值。]

对移动 $pi -> pi'$，增量 $G=O(pi')-O(pi)$ 可加，且严格改善当且仅当 $G<0$；故严格下降搜索在少于 $n!$ 步内到达不动点。退火接受概率满足 $exp(-delta/T) <= 1$（$delta >= 0, T > 0$）。几何降温 $T_k = T_0 beta^k$ 当 $0<beta<1$ 时趋于 $0$，且 $T_k <= T_("min")$ 当且仅当
$ k >= ceil((log T_("min") - log T_0) / log beta) . $

在加权有向多重图上，启发式 $h$ 对目标 $t$ 可采纳若 $h(t)=0$ 且 $h(u) <= d(u,t)$；相容若 $h(t)=0$ 且每边 $e$ 上 $h(u) <= c(e) + h(v)$。相容性沿路径传播，在有限图上推出可采纳；逐边增权保持二者，非负权时零启发式相容。出边封闭子集上的最短路与原图一致；商图上的相容启发式经投影提升仍相容且可采纳。汇点集（无出边）删除后补集内距离不变；到汇点的最短路化为进入该汇点的最后一边与补集距离的有限下确界。

#theorem[启发式搜索的收敛][A 星搜索以 $g(v)+h(v)$ 为键，取开集最小者并松弛。若 $h$ 可采纳且目标以最小键取出，则其 $g$ 值为最短路；若 $h$ 相容且边权非负，则标号不变量逐步保持，至多 $abs(V)$ 步后在可达部分得到最短路并终止。]

对交换群值集函数 $F$，令
$ C_F(S) = sum_(T subset.eq S) (-1)^(abs(S)-abs(T)) F(T), quad P_p(F,U) = sum_(S subset.eq U, abs(S) <= p) C_F(S) . $

#theorem[布尔格反演与精确截断][Möbius 反演给出 $sum_(S subset.eq U) C_F(S)=F(U)$，非空和为 $F(U)-F(emptyset)$。若 $F(T)=sum_(a in A, op("supp")(a) subset.eq T) c_a$，且各支撑含于 $U$、阶数至多 $p$，则 $P_p(F,U)$ 等于全和；去掉空支撑项时减去 $c_(emptyset)$。当 $abs(U)<=p$ 时 $P_p(F,U)=F(U)$。同一反演表明，伪布尔系数与其在超立方体上的求值一一对应，且在任意交换环上单射。]

伪布尔多项式 $f(x)=sum_alpha f_alpha product_(i in op("supp")(alpha)) x_i$ 的二元非负性等价于在整个盒子 $[0,1]^I$ 上非负。二元非负多项式组成闭多面体锥 $D$，而
$ min_(x in lr(\{0,1\})^I) f(x) $
是使 $f - c in D$ 的最大 $c$，故锥对偶无间隙。

对 $lr(\{0,1\})^I$ 上函数，令
$ Delta_(i j) f(x) = f(x or e_i or e_j) + f(x) - f(x or e_i) - f(x or e_j) . $
在有序交换环上，子模性等价于所有 $Delta_(i j) f <= 0$；仿射（次数至多 $1$）等价于模性。所有非线性系数非正推出子模，非负推出超模；次数至多 $2$ 时子模反等价于非线性系数非正，而次数 $3$ 已有反例。对归一化超模集函数，Lovász 延拓是凹包络，等于所有贪心线性上估计的逐点最小值；若 $f=f_1+f_2$，其中 $f_1$ 的非线性系数非正、$f_2$ 的非线性系数非负且 $f_2(0)=0$，则二元非负性与锥对偶可归约为对每个排序 $pi$ 检验 $f_1 + L_pi(f_2)$。

== 互补问题、矩阵类与松弛方法

设 $I$ 为有限指标集。对映射 $f: bb(R)^I -> bb(R)^I$，向量 $x$ 称为非线性互补问题 $"NCP"(f)$ 的解，若 $x$ 与 $f(x)$ 均非负且逐坐标乘积为零。若 $f(x)=M x+q$，则得到线性互补问题 $"LCP"(M,q)$。

#definition[互补问题][
称 $x$ 解 $"NCP"(f)$，若对一切 $i in I$，
$ x_i >= 0, quad (f(x))_i >= 0, quad x_i (f(x))_i = 0. $
当 $f(x)=M x+q$ 时记作 $"LCP"(M,q)$ 的解。对任意正向量步长 $eta$，这等价于投影不动点方程 $max(x_i - eta_i (f(x))_i,0)=x_i$，也等价于非负正交锥上的 Stampacchia 变分不等式解。
]

若实方阵 $M$ 的所有非空主子式为正，称其为 $P$-矩阵；若对每个 $q$，$"LCP"(M,q)$ 可解，称其为 $Q$-矩阵；若齐次问题 $"LCP"(M,0)$ 只有零解，称其为 $R_0$-矩阵。又若 $x^T M x >= 0$ 对所有 $x$ 成立，称 $M$ 为单调矩阵。

#theorem[矩阵类与可解性][
有限实方阵 $M$ 为 $P$-矩阵，当且仅当对每个 $q$，$"LCP"(M,q)$ 有唯一解。若 $M$ 为 $R_0$-矩阵，则每个 $"LCP"(M,q)$ 的解集有界；若 $M$ 为单调矩阵，则解集为凸集，任意两解满足交叉互补，且在严格可行时解集非空紧、加权中心路径唯一。$Q_0$-性等价于可解锥为凸锥，$Q$-性等价于相应互补锥覆盖全空间；列适当性等价于所有右端下的 $w$-唯一可解性。
]

#proof[
$P$-矩阵情形，利用两解支撑集上的符号关系与主子式条件即可推出差向量为零；反向则由 Fiedler–Pták 的符号保持定理，将非正的主子式转化为某右端的非唯一解。
]

水平线性互补问题同时涉及多个矩阵。对有限方阵族 $C_0,dots.h,C_k$，逐列从某个 $C_i$ 中选取一列所拼成的方阵称为列代表矩阵。

#definition[列代表与 $W$-性质][
若每个列代表矩阵的行列式都严格非零且同号，称矩阵族具有列 $W$-性质；若允许零值且至少一个代表行列式为正，相应非负变体称为列 $W_0$-性质。列 $N D$-$W$-性质等价于每个列代表矩阵非奇异。对两个方阵 $W_0,W_1$ 的列混合选择，同样定义 $W$-性质。
]

#theorem[扩展水平互补的唯一可解与有限性][
矩阵族 $C$ 具有列 $W$-性质，当且仅当对每个右端 $q$ 和每个正阈值组 $d$，扩展水平互补问题 $"EHLCP"(C,d,q)$ 有唯一解；列 $N D$-$W$-性质等价于对一切 $q,d>0$ 其解集有限。此外，列 $W$-性质恰分解为列 $W_0$-性质与列 $N D$-$W$-性质，且二矩阵情形的 $W$-性质等价于相应水平问题在全部列凸组合下非奇异。
]

为度量互补违例，可用 Fischer–Burmeister 函数 $phi(a,b)=sqrt(a^2+b^2)-(a+b)$，其零点恰为非负且乘积为零的向量对；自然残量则由逐坐标最小值 $min(x_i,(f(x))_i)$ 给出。

#theorem[残差与全局误差界][
上述两类残差平方和等于零，当且仅当 $x$ 为 $"NCP"(f)$ 的解。对 $R_0$-矩阵 $M$，只要 $"LCP"(M,q)$ 的解集 $S$ 非空，就存在 $C>0$ 使对一切 $x$，
$ "dist"(x,S) <= C norm(min(x, M x+q)). $
若 $M$ 逐项非负且对角元严格为正，则该界可不带额外可行性条件。$P$-矩阵还有强制常数 $beta(M)>0$，任一解 $z$ 满足 $norm(z) <= beta(M)^(-1) norm((-q)_+)$。
]

类似地，张量互补问题以 $A x^(m-1)+q$ 代替线性项；若 $A$ 为 $P$-张量，则对每个 $q$ 解集非空且紧，若为 $R_0$-张量则解集有界，且 $P$-张量情形具有由带符号幂残量控制的全局误差界。

最后，对含平衡约束的优化问题，正线性独立是描述约束规范的基本工具。Scholtes 全局松弛在 $tau_k -> 0^+$ 时，其精确或满足 $epsilon_k=O(tau_k^2)$ 的近似 KKT 点之聚点，在 MPEC-MFCQ 下为稳定点；对仿射情形则无需额外约束规范。

#theorem[Scholtes 松弛收敛][
设 $tau_k -> 0^+$，且 $epsilon_k=O(tau_k^2)$。若 $P$ 的 Scholtes 松弛 KKT 点列收敛到 $x$，且 $x$ 处满足 MPEC-MFCQ，则 $x$ 为 Clarke 稳定点。对仿射的平衡约束规划，相应精确 KKT 点列的聚点仍是稳定点，且不再要求约束规范。
]

== 压缩算子、随机量化与块光滑性

设 $Delta>0$。标量均匀中点量化定义为
$ q_Delta(x)=Delta floor(x/Delta),wide q_Delta^"vec"(x)_i=q_Delta(x_i). $
它固定每个网格点 $m Delta$，在 $0<Delta$ 时满足 $0<= x-q_Delta(x)<Delta$，故标量误差小于 $Delta$，而 $d$ 维欧氏误差不超过 $sqrt d\,Delta$。共识扰动下，若各坐标扰动不超过 $Delta$，平均误差界为 $2 sqrt d\,Delta$，此界在二维渐近紧；半格点 $(Delta/2,dots.h,Delta/2)$ 给出精确的 $sqrt d\,Delta/2$ 余差。

#definition[压缩算子的误差类型][
设 $H$ 为实希尔伯特空间，$C:Xi times H-> H$。若 $u|-> C(dot.op,u)$ 平方可积且
$ integral C(xi,u)\,dif mu(xi)=u,wide integral norm(C(xi,u)-u)^2\,dif mu(xi)<=alpha norm(u)^2, $
则称 $C$ 为无偏 $alpha$-压缩器；若将后一不等式换为 $integral norm(C(xi,u)-u)^2\,dif mu(xi)<=(1-alpha)norm(u)^2$，则称随机 $alpha$-收缩器。去掉测度与期望即得确定性 $alpha$-收缩器。若 $0<=Delta$ 且相应误差平方逐点或期望不超过 $Delta^2$，称为 $Delta$-绝对压缩器；若 $0<=q<1$ 且逐点有 $norm(C u-u)^2<=q^2 norm(u)^2$，称为 $q$-偏差压缩器。
]

#definition[坐标稀疏化][
设坐标集共有 $d$ 个元素。按 $abs(u_j)$ 递减排序，同值以较小指标优先，保留前 $min(K,d)$ 个坐标所得集合记为 $S_K(u)$，定义 Top-$K$ 算子
$ (C_K^"Top" u)_j=cases(u_j & j in S_K(u), 0 & "否则"). $
另一方面，均匀选取 $k$ 元子集 $S$，定义 Rand-$K$ 算子
$ (C_k^"rd"(S,u))_j=cases(frac(d,k)u_j & j in S, 0 & "否则"). $
]

对 $[0,1]^d$ 上的均匀随机向量 $xi$，令
$ (Q_s(xi,v))_i=frac(norm(v),s) upright("sgn")(v_i) floor(frac(s abs(v_i),norm(v))+xi_i),wide Q_s(xi,0)=0, $
并记 $kappa_(d,s)=1+min(d/s^2,sqrt d/s)$；乘以 $kappa_(d,s)^(-1)$ 即得保收缩的随机量化算子。

#theorem[稀疏与随机量化的精确率][
设 $1<=K<=d$。Top-$K$ 算子满足
$ norm(C_K^"Top" u-u)^2<=(1-K/d)norm(u)^2, $
且在等模向量上取等号。对 $1<=k<=d$，Rand-$K$ 算子是无偏的，精确误差方差为
$ integral norm(C_k^"rd"(S,u)-u)^2\,dif mu_k(S)=(d/k-1)norm(u)^2, $
其参数 $d/k-1$ 尖锐；记压缩比 $delta=k/d$，则 $delta(d/k-1)=1-delta$。当 $s>0$ 时，未缩放算子 $Q_s$ 无偏，方差参数为 $min(d/s^2,sqrt d/s)$，缩放后算子是参数为 $kappa_(d,s)^(-1)$ 的随机收缩器。
]

#proof[
Top-$K$ 情形由保留项与舍去项正交及毕达哥拉斯恒等式得到；将模排序为 $a_1>=dots.c>=a_d$，由 $K sum_(j>K)a_j^2<=(d-K)sum_(j<=K)a_j^2$ 即得所需收缩率。Rand-$K$ 中每个坐标以概率 $k/d$ 入选，两两交叉项在均匀子集平均下消失，故得精确方差。随机量化则由独立均匀抖动的条件平均等于原坐标，并用取整误差至多为一估计方差。
]

$q$-偏差压缩器恰为确定性 $(1-q^2)$-收缩器。Top-$K$ 的偏差参数为 $sqrt(1-K/d)$，并满足保留能量下界 $frac(K,d)norm(x)^2<=norm(C_K^"Top" x)^2$。分组符号压缩在每个分组内以平均绝对值乘坐标符号替换各坐标；若各组大小不超过 $D$，其误差平方不超过 $(1-1/D)norm(x)^2$。先作 Top-$r$ 再作分组符号所得重符号压缩，其两级残差正交，误差平方不超过 $(1-r/(d D))norm(x)^2$；相应参数均尖锐。绝对压缩器对有限平均、乘积测度提升与 $n$ 个独立客户端的平均封闭，后者的期望平方误差仍以 $Delta^2$ 为界。Rademacher 抖动 $u|-> u plus.minus e$ 的精确误差期望为 $norm(e)^2$，阈值 $norm(e)$ 尖锐；相应地，确定性收缩器若在原点不为零便不可能存在，随机收缩器则必在原点几乎处处消失。

设坐标集有限，$x=(x_i)$ 属于 $ell^2$ 积希尔伯特空间。若 $L_i>=0$，$f$ 有 Fréchet 导数 $g$，且
$ f(x+s)<=f(x)+lr(chevron.l g(x),s chevron.r)+frac(1,2)sum_i L_i norm(s_i)^2, $
则称 $f$ 为逐层 $L$-光滑。

#theorem[逐层光滑的块下降][
记 $g_i=g(x)_i$，对任意估计 $hat u$ 及步长 $gamma_i>0$，块更新 $x_i^+=x_i-gamma_i hat u_i$ 满足
$ f(x^+)<=f(x)+sum_i lr(-gamma_i lr(chevron.l g_i,hat u_i chevron.r)+frac(L_i gamma_i^2,2)norm(hat u_i)^2 lr). $
若 $hat u=g$ 且 $L_i gamma_i<=1$，则
$ f(x^+)<=f(x)-sum_i frac(gamma_i,2)norm(g_i)^2. $
全局光滑是 $L_i equiv L$ 的特例，可分离目标逐块光滑；加权二次势给出各向异性实例，若某权常数小于单位二次势的对应光滑常数，则逐层光滑性失效。
]

设 $0<ell$。若 $norm(T x-T y)^2<=ell lr(chevron.l T x-T y,x-y chevron.r)$，称 $T$ 为 $ell$-余强制。有限和平均保持余强制性与强单调性，且在非平凡空间中二者常数满足 $mu<=ell$。全空间变分不等式等价于算子方程 $F(z)=0$。对 $g(x,y)$，鞍点梯度算子为 $(g_x,-g_y)$；在凸凹情形，全局鞍点等价于该算子为零，也等价于相应变分不等式。

#theorem[双线性鞍点的余强制性][
设 $A$ 为连续线性算子，
$ g(x,y)=lr(chevron.l x,A y chevron.r)+lr(chevron.l a,x chevron.r)+lr(chevron.l b,y chevron.r)+frac(lambda,2)norm(x)^2-frac(lambda,2)norm(y)^2, $
并令 $F(x,y)=(A y+a+lambda x,-A^*x-b+lambda y)$。则
$ lr(chevron.l F z_1-F z_2,z_1-z_2 chevron.r)=lambda norm(z_1-z_2)^2, $
$ norm(F z_1-F z_2)^2<=(lambda^2+norm(A)^2)norm(z_1-z_2)^2. $
故 $F$ 为 $sqrt(lambda^2+norm(A)^2)$-Lipschitz；当 $lambda>0$ 时它还是 $(lambda+norm(A)^2/lambda)$-余强制，且 $lambda>=0$ 时全局鞍点等价于 $F=0$。当 $lambda=0$ 时，旋转型算子表明单调且 Lipschitz 不足以保证任意小余强制或强单调；矩阵情形由左乘 $M$ 及其转置给出，常数相同。
]

== 锥规划的对偶、投影与锥结构

#definition[锥线性规划][
设 $X,Y$ 为实 Hilbert 空间，$K subset X$ 为真闭凸锥，其内对偶锥为
$ K^* = lr(\{ y in X | lr(chevron.l y, x chevron.r) >= 0,\ forall x in K \}) $。
对连续线性算子 $A: X -> Y$ 及 $b in Y$、$c in X$，定义原始与对偶可行集
$ cal(P) = lr(\{ x in K | A x = b \}), quad cal(D) = lr(\{ y in Y | c - A^* y in K^* \}) $，
并令 $p = inf_(x in cal(P)) lr(chevron.l c, x chevron.r)$、$d = sup_(y in cal(D)) lr(chevron.l b, y chevron.r)$。若存在 $x in op("int") K$ 使 $A x=b$，称原始 Slater 条件成立；若存在 $y$ 使 $c-A^*y in op("int") K^*$，称对偶 Slater 条件成立。
]

#theorem[强对偶、KKT 条件与 Farkas 择一][
恒有弱对偶 $d <= p$。若对偶 Slater 条件成立，则在任意完备实 Hilbert 空间中 $d=p$。当 $Y$ 有限维时，原始 Slater 条件本身已推出 $d=p$，无需假设 $A$ 满射。此外，$x$ 与 $y$ 分别为原始、对偶最优且零间隙成立，当且仅当 $x in cal(P)$、$y in cal(D)$ 且
$ lr(chevron.l x, c - A^* y chevron.r) = 0 $。
在相同 Hilbert 空间设定下，若存在 $y_0$ 使 $A^* y_0 in op("int") K^*$，则 Farkas 择一为：$cal(P)$ 非空当且仅当对所有满足 $A^* y in K^*$ 的 $y$，都有 $lr(chevron.l b, y chevron.r) >= 0$。半正定锥自对偶时，上述互补松弛化为矩阵乘积为零；Hermitian 半正定锥情形亦然。
]

在矩阵空间中，余正锥与完全正锥互为内对偶，而双非负锥 $bb(S)_+^n inter bb(R)_+^(n times n)$ 的对偶是 $bb(S)_+^n + bb(R)_+^(n times n)$。指数锥提供另一类非自对偶的典型例子。

#proposition[指数锥及其对偶][
三维原始指数锥为
$ K_"exp" = lr(\{ (x,y,z) | (0 < y and y exp(x/y) <= z) or (x <= 0 and y=0 and 0 <= z) \}) $，
其对偶锥为
$ K_"exp"^* = lr(\{ (u,v,w) | (u<0 and 0<=w and -u exp(v/u-1)<=w) or (u=0 and 0<=v and 0<=w) \}) $。
该锥是闭、尖、实心的正则锥，但不自对偶，且对偶运算在 $K_"exp"$ 与 $K_"exp"^*$ 之间互逆。其内部分别由严格不等式刻画；此外，指数锥的图上表示给出对数-和-指数函数的有限锥约束刻画。
]

对于闭凸锥，法锥、极锥与度量投影满足清晰的互补关系，并可用于锥约束最佳逼近的对偶化。

#theorem[法锥、Moreau 分解与锥约束最佳逼近][
设 $K$ 为非空闭凸锥。则 $y in N_K(z)$ 当且仅当 $z in K$、$y in K^circle.small$ 且 $lr(chevron.l y, z chevron.r)=0$；等价地，$y in N_K(z)$ 当且仅当对所有 $alpha>0$ 都有 $z=op("proj")_K(z+alpha y)$。同时成立 Moreau 分解
$ w = op("proj")_K w + op("proj")_{K^circle.small} w $。
对最佳逼近问题
$ min_(x in K, A x = b) 1/2 norm(x-Z)^2 $，
定义对偶函数 $phi(xi) = 1/2 norm(op("proj")_K(A^* xi + Z))^2 - lr(chevron.l b, xi chevron.r)$。它凸且关于 $xi$ 的梯度为 $A op("proj")_K(A^* xi + Z) - b$，其光滑常数为 $norm(A)^2$。当 $A$ 满射、原始 Slater 条件成立且 $Y$ 有限维时，$phi$ 的每个下水平集均紧，故其达到最小值并产生满足互补松弛的原始—对偶最优三元组，且强对偶成立。
]

#proposition[无 Slater 条件时的尖锐现象][
Slater 条件并非纯技术假设。第二阶锥在连续线性映射下的像可以不是闭集，其边界点可落在闭包中而不属于像。在三维半正定锥上，原始与对偶问题均可达到有限最优值而仍有严格正的间隙；具体例子中原始值为 $1$、对偶值为 $0$。反过来，仅有原始 Slater 条件与零间隙并不能保证原始下确界可达：存在对偶 Slater 条件失效而原始下确界不可达的实例。
]

这些闭性与强制性的论证也适用于硬间隔优化：在有限维实内积空间中，闭约束集上的连续线性强制目标在可行时必达到最优，凸约束配内积范数时最优解唯一；有界秩矩阵集为闭集，故上述结论覆盖非凸秩约束情形。随机超平面舍入则由高斯角恒等式推出常数 $alpha_"GW"$，从而给出半定松弛的期望割值下界以及一般二次目标在单位列条件下的相应保证。

== 锥对偶、多面体分解与半正定松弛

#definition[正规锥与对偶锥][
设 $E$ 为实内积空间，$K subset E$ 为闭凸锥。其内积对偶锥与极锥分别为
$ K^* = lr(\{ y in E | forall x in K, 0 <= lr(chevron.l x, y chevron.r) \}), quad K^circle.small = lr(\{ y in E | forall x in K, lr(chevron.l x, y chevron.r) <= 0 \}) . $
若 $K inter (-K) = \{0\}$，称 $K$ 为尖锥；若 $op("int") K != emptyset$，称其为实心锥；二者兼具时称为正规锥。满足 $f(x)>0$ 对所有非零 $x in K$ 成立的泛函组成严格对偶锥 $K^{*s}$。
]

对锥约束规划 $op("inf") \{ F(tau) | tau in C, G(tau) in -P \}$，其中 $P$ 为闭凸锥，像空间集合为
$ cal(E)_* = lr(\{ (F(tau)-F^*+r, G(tau)+p) | tau in C, r >= 0, p in P \}) . $
它的分离性质控制拉格朗日对偶的间隙。

#theorem[像空间强对偶][
设在实局部凸空间 $Y$ 中 $C$ 非空，且上述像空间集合满足适当的闭性与分离条件，则锥约束规划的原问题与拉格朗日对偶具有相同最优值，并在有限值情形给出乘子。对乘积锥 $K_1 times bb(R)_+^m$，若存在 $x_1 in op("int") K_1$ 与 $x_2 in bb(R)_+^m$ 使 $A(x_1,x_2)=b$，且对偶可行，则在完备 Hilbert 空间中强对偶成立且有限最优值可达。对 $bb(R)_+^m times S_+^n$ 上的有限维锥规划，只要求半正定块存在严格可行点，也可得到零对偶间隙。
]

多面体是由有限个线性不等式切出的集合：
$ P = lr(\{ x | ell_i(x) <= b_i, i=1,...,m \}) . $
在有限维情形，它同时具有内描述与外描述。

#theorem[多面体分解][
在有限维实向量空间中，多面体 $P$ 等于有限点集的凸包与有限射线锥包的 Minkowski 和；反之，这样的和也是多面体。若 $H$ 为实 Hilbert 空间，由连续线性泛函定义的多面体具有正交分解
$ P = V^perp + op("conv")(y) + op("cone")(z) , $
其中 $V$ 是法泛函张成的闭子空间，$y,z$ 为有限族。Banach 情形由闭核的有限维补空间得到同样结论；由旋转二阶锥和第二阶锥在线性原像下的凸性，可得相应的二阶锥表示。
]

#theorem[Moreau 分解与严格对偶][
设 $K$ 为完备实内积空间中的闭凸锥，$P_K$ 为到 $K$ 的度量投影。每个向量 $z$ 唯一分解为 $z = P_K z + P_(K^circle.small) z$，且两个分量正交；同时 $norm(P_K z) <= norm(z)$，并且到 $K$ 的距离等于 $lr(chevron.l u, w chevron.r)$ 在 $K^circle.small$ 的单位球上的上确界。在反射实赋范空间中，若强对偶锥 $K^*$ 有非空范数内部，则
$ op("int") K^* = K^{*s} . $
]

#theorem[二次 S-程序与不确定性引理][
在 Loewner 序下，若存在非负乘子 $tau_i$ 使 $M_0 - sum_i tau_i M_i <= 0$，则每个满足 $x^top M_i x <= 0$ 对所有 $i$ 成立的向量 $x$ 都满足 $x^top M_0 x <= 0$。若有线性等式约束 $Psi x = 0$，取零空间矩阵 $Psi_perp$ 作合同，可把条件归约为 $Psi_perp^top M Psi_perp <= 0$。相应的矩阵 Finsler 引理在严格 Slater 条件下给出带正乘子的 Loewner 不等式；块 Schur 补则把 $mat(delim: "(", P, Y; Y^top, S) >= 0$（$P$ 正定）化为 $S - Y^top P^(-1) Y >= 0$。Petersen 不确定性引理断言：若 $Y + gamma H H^top + gamma^(-1) E^top E <= 0$ 且 $gamma>0$，则对每个满足 $F^top F <= 1$ 的 $F$，有 $Y + H F E + (H F E)^top <= 0$。
]

另一类半正定松弛来自多项式。若对每个方向 $x$，一元多项式 $p(s x)$（视 $s$ 为变量）全实分裂且 $p(0)>0$，则称 $p$ 为实零多项式；它的闭刚性凸集由 $p(s x) != 0$ 对所有 $s in [0,1)$ 刻画，并包含于由 Schweighofer 对数线性泛函构造的线性矩阵铅笔所定义的谱面体中。

#theorem[非负最小二乘][
设 $A in bb(R)^(m times n)$，$b in bb(R)^m$，$f(x) = 1/2 norm(A x - b)^2$，约束为 $x in bb(R)_+^n$。可行点 $x$ 全局最优当且仅当存在 $nu$ 使 $x in bb(R)_+^n$、$nu = A x - b$、$A^top nu >= 0$ 且 $x_j (A^top nu)_j = 0$ 对所有 $j$ 成立；此时相应的对偶向量也是全局对偶最优。MRNSD 方向为 $s = -op("diag")(x) nabla f(x)$。只要 $x in bb(R)_+^n$ 且 $s != 0$，就有 $norm(A s)^2 > 0$，无需 $A$ 满列秩。沿保持非负的可行射线作精确线搜索得到唯一步长；单步更新与整个迭代轨迹都保持非负、保持零坐标为 $0$，并使目标函数单调下降。
]

== 锥优化的对偶、几何与内点方法

设 $V,W$ 为有限维实内积空间。对闭凸锥 $K subset V$，其对偶锥为
$ K^* = lr(\{ y in V | forall x in K, 0 <= lr(chevron.l y, x chevron.r) \}). $
线性锥规划的原问题是在 $x in K$、$A x=b$ 下极小化 $chevron.l c,x chevron.r$，对偶问题是在 $c-A^* y in K^*$ 下极大化 $chevron.l b,y chevron.r$。

#definition[锥规划对偶][称 $K$ 为闭凸锥，若它闭、凸、含 $0$ 且对非负伸缩封闭；其闭性保证对偶锥和双极定理适用。原问题与对偶问题的可行值分别由上述锥和伴随算子刻画。]

#theorem[锥强对偶][若原问题可行且有有限下界，并存在 $x_0 in op("int") K$ 使 $A x_0=b$，则对偶上确界在某 $y^*$ 处达到并与原值相等；若原问题有有限下确界且存在 $y_0$ 使 $c-A^* y_0 in op("int") K^*$，则原下确界在某 $x^* in K$ 处达到。]

#proof[关键是考察由右端项 $b$ 决定的最优值函数。弱对偶给出一个方向；若有严格间隙，则由有限维分离定理可分离其延拓图，所得支撑超平面的法向量恰满足对偶约束，而 Slater 点保证分离发生在有限处。另一情形完全对称。]

#definition[标准自协调函数][设 $s subset bb(R)$ 为开集，$f : s -> bb(R)$ 三次连续可微且凸。若
$ (f'''(t))^2 <= 4 (f''(t))^3 quad (t in s), $
则称 $f$ 在 $s$ 上标准自协调；等价地，$|f'''(t)| <= 2 (f''(t))^(3/2)$。基本辅助函数为
$ omega(t)=t-op("log")(1+t), quad omega_*(t)=-t-op("log")(1-t). $]

#theorem[阻尼牛顿下降][设 $f$ 在开集 $s$ 上标准自协调，$[0,b] subset s$，$f''(0)>0$ 且 $b sqrt(f''(0))<1$。则 $f''(t)>0$，且
$ f''(t) <= frac(f''(0), (1-t sqrt(f''(0)))^2), quad
f(t) <= f(0)+t f'(0)+omega_*(t sqrt(f''(0))). $
若 $f'(0)<0$，令 $lambda=-f'(0)\/sqrt(f''(0))$、$alpha=-f'(0)\/((1+lambda)f''(0))$，则在 $[0,alpha] subset s$ 时
$ omega(lambda) <= f(0)-f(alpha). $]

#proof[令 $y(t)=sqrt(f''(t))$。自协调不等式给出 $|y'(t)|<=y(t)^2$，故 $(1\/y)' >= -1$，积分可得 $y$ 的上述上界。再对 $f''$ 积分两次并整理为 $omega_*$ 的形式，便得到二次指数上界；在相应步长处，函数值的下降由 $omega(lambda)$ 控制。若 $f$ 在左边界点发散，则该下降估计无需预先假定区间包含关系。]

上述对偶理论在自对偶锥上最为完整。洛伦兹二阶锥 $\{ (t,x) | norm(x) <= t \}$ 与正半定锥均在完备实 Hilbert 空间上自对偶。费耶尔定理断言实对称矩阵 $A$ 半正定当且仅当对所有半正定 $B$ 有 $op("tr")(A B)>=0$；莫罗–埃卡特–扬投影把 $A$ 映到其正谱部分 $A_+$，二阶锥投影则由乔丹谱值 $t plus.minus norm(x)$ 的截断给出。固定迹的 Hermitian 正半定锥之投影是谱注水公式。闭凸锥单位球截面的支撑函数在极锥外等于该点到锥的投影范数，其最优方向由投影给出。对多面体与二阶锥混合规划，精细 Slater 条件只要求非多面体块严格可行，仍可得到强对偶和精确阈值证书。

内点法由对数障碍连接。障碍 $-nu op("log") det X$ 与 $-sum_i nu op("log") x_i$ 满足精确变分对偶，等式在 $X=nu Z^{-1}$ 处达到；Nesterov–Todd 缩放 $W=Z^{-1} \# X$ 满足 $W Z W=X$，其对称平方因子给出相应的等距传递恒等式。线性矩阵不等式定义的谱面体在严格可行时，其线性支撑函数的半正定对偶无间隙；迹约束 Hermitian 正半定锥的投影由对偶水位唯一决定。

非凸与离散情形仍由锥对偶统摄。两个实对称二次型的联合值域凸（Dines 定理），在 Slater 严格可行条件下得到 Yakubovich $cal{S}$-引理；不确定线性矩阵不等式的全局最坏情形半正定性等价于存在乘子的分块 LMI，且在非退化条件下该等价为充要。二次损失的最坏情形条件风险价值在二阶矩模糊集下满足半正定强对偶。锥混合整数规划的次可加对偶在连续松弛对偶可行时无间隙。概率单纯形上的线性规划呈无条件强对偶，离散 Kantorovich 球的最坏期望有一维对偶约化；交替最佳响应序列在渐近正则条件下收敛到鞍点。双二次矩–平方和松弛具有弱对偶、正定情形下的强对偶与最优可达性，而 Choi 型全局非负双二次型说明间隙确会出现；有限生成锥的 Carathéodory 约化则保证非负最小二乘存在支集至多为 $m$ 的最优解。

== 锥几何中的紧性、对偶与投影

设 $X$ 为拓扑加法群，$C,A subset.eq X$。称 $A$ 关于 $C$ 锥紧，若对任意开集族 $cal(U)$，由 $A subset.eq union.big_(U in cal(U)) (U+C)$ 可推出存在有限子族 $cal(F) subset.eq cal(U)$ 使 $A subset.eq union.big_(U in cal(F)) (U+C)$。当 $X$ 有减法时，称 $A$ 序列锥紧，是指 $A$ 中每个序列 $(a_n)$ 都有取值于 $C$ 的序列 $(c_n)$ 及严格递增的 $phi$，使 $(a_(phi(k))-c_(phi(k)))$ 收敛于 $A$ 中一点；若无需取子列，即存在 $c_n in C$、$x in A$ 使 $a_n-c_n=x$ 对一切 $n$ 成立，则称驻定锥紧。

#theorem[锥紧性的判别][
空集、单点及有限集均锥紧，有限并保持锥紧；连续加法同态把关于 $C$ 的锥紧集映为关于其像的锥紧集。在拓扑群中紧集均锥紧，而关于 $\{0\}$ 的锥紧性就是通常紧性。在半赋范阿贝尔群中，若 $0 in C$、$C$ 对加法封闭且 $A$ 可分，则 $A$ 锥紧当且仅当它序列锥紧。又若 $0 in C$，$A$ 锥紧且连续加法泛函 $phi$ 在 $C$ 上非负，则 $phi(A)$ 下有界。驻定锥紧总推出序列锥紧。
]
#proof[
充分方向直接由有限子覆盖的定义得到；可分化简了有限交叠的序列论证。若序列锥紧失败，则可提取可数点列并构造一个没有有限锥加厚子覆盖的开覆盖。下方有界性则由无界值序列应用序列紧性，再利用 $phi$ 在 $C$ 上非负导出矛盾。
]

对可微映射的锥凸性，下降条件用锥序表示，得到 $C$-拟凸与 $C$-伪凸，且锥伪凸性推出锥拟凸性；拟凸性还给出沿下降方向的方向导数非正。在闭显著真锥上总存在对其每个非零锥点严格为负的泛函；在有限维空间中，若连续线性映射在闭真锥上核平凡，则其像仍是闭显著真锥。可行点 $g(x)$ 处的活跃极锥由内对偶锥中与 $g(x)$ 正交的元素组成。

对有限维实赋范空间 $X$ 上的半范数 $rho$，置
$ rho^*(b)=sup_(rho(z)<=1) b(z) . $
当 $rho$ 正定时，$rho^*$ 是通常意义下的对偶范数，其范数方向集刻画了支撑泛函达到极值的单位向量。

#theorem[有限维对偶范数][
设 $rho$ 是有限维实赋范空间上的正定半范数。则存在 $m,M>0$ 使 $m norm(x)<=rho(x)<=M norm(x)$，故 $rho$ 连续且各闭球紧。对偶范数满足 $b(x)<=rho^*(b)rho(x)$，并且它在球面 $rho(z)=r$ 上的最小值等于 $-r rho^*(b)$ 且可达到；在非平凡空间上范数方向集紧且非空。若 $H$ 正定并令 $rho_H(x)=sqrt(x^T H x)$，则 $rho_H^*(b)=sqrt(b^T H^(-1)b)$。
]
#proof[
紧球上线性泛函达到最大绝对值，这给出范数方向的存在性、可达性及上述不等式；有限维范数等价给出上下界。椭球情形作变量替换 $x=H^(-1/2)u$，即可化归欧氏对偶。
]

记 $"Sym"_n (bb(R))$ 为带迹内积的实对称矩阵空间，并令
$ "DD"_n = \{ X in "Sym"_n (bb(R)) | forall i, X_(i i) >= sum_(j != i) abs(X_(i j)) \} . $

#theorem[对角占优锥的对偶][
锥 $"DD"_n$ 包含于半正定锥。其内对偶恰由 $Y_(i i)>=0$ 与 $2 abs(Y_(i j))<=Y_(i i)+Y_(j j)$ 刻画；再取内对偶恢复 $"DD"_n$。在完备实内积空间中，到真锥 $K$ 的距离函数 $z -> norm(z-Pi_K z)$ 是凸的，且保锥的满射线性等距与投影 $Pi_K$ 可交换；连续凸函数在分离局部凸空间紧集上的最大值必在极点处取得。
]
#proof[
按绝对值的符号展开，任一对称对角占优矩阵都可分解为对角半正定项与符号二点向量外积之和。对这些生成元逐一取迹内积，即得所述两个对偶不等式；反向分解给出双对偶恒等式。
]

记下支撑函数 $h_X(c)=inf_(x in X) lr(chevron.l x-c? n o) $ 修正为 $h_X(c)=inf_(x in X) lr(chevron.l x, c chevron.r)$。当 $X$ 非空紧凸时，沿着射线的投影点能够渐近地实现下支撑值与上支撑值。

#theorem[锥投影的渐近与多面体精确性][
设 $X$ 为实内积空间中的非空紧凸集，$P_tau$ 为 $x_0-tau c$ 到 $X$ 的投影，则
$ lr(chevron.l P_tau, c chevron.r) -> h_X(c) quad (tau -> infinity) . $
以 $x_0+tau c$ 代替时，极限为上支撑值；对紧凸上图的投影，第二坐标趋于目标函数的下确界。若 $P$ 是有限约束多面体且 $x^*$ 是线性泛函的唯一极小点，则存在有限阈值 $tau_0$，使 $tau>=tau_0$ 后的投影及其齐次化锥投影稳定并恢复 $x^*$；一般闭凸集不具此有限阈值性质。
]
#proof[
一阶最优性条件给出投影点与 $h_X(c)$ 之内积差为 $O(1/tau)$，从而得到下支撑极限；上图为含有垂直方向的凸集，同样论证作用于第二坐标即可。多面体仅有有限个面，而离开唯一极小点的方向距离随 $tau$ 线性增长，故阈值后不再换面；齐次化把该投影化为锥上的最小范数问题，平移右端项后即恢复原线性规划的最优解。
]

若 $X in "Sym"_d (bb(R))$ 半正定且所有对角元为 $1$，则称 $X$ 属于 $d$ 阶相关矩阵椭球体 $E_d$。若凸法锥有非空内点，称 $X$ 为 $E_d$ 的几何顶点；若 $X$ 是极点且其内蕴法锥张成一维，则称其为正则极点。

#theorem[相关矩阵椭球体的顶点][
$X$ 是 $E_d$ 的几何顶点，当且仅当存在 $s in \{-1,1\}^d$ 使 $X=s s^T$；等价地，$X$ 是秩一相关矩阵，或其全部元素均为 $1$ 或 $-1$。其法锥由核上的半正定外积分解及对角校正刻画。$X$ 是正则极点当且仅当它是极点且核维数为 $1$；因此 $d>=3$ 时几何顶点均非正则极点。另一方面，三阶对角为 $1$、非对角为 $-1/2$ 的相关矩阵是正则极点。
]
#proof[
由半正定对偶与核外积分解可把支撑最大化条件化成正交性条件，秩一情形立即给出所有符号外积。核维数为一意味着内蕴法锥只张成一维，恰对应正则性；三阶等对角矩阵的核由 $(1,1,1)$ 张成，故其满足该判别。
]

设 $f,g$ 是由 $n times n$ 实对称矩阵 $P,Q$ 及线性项、常数项给出的两个实非齐次二次型。它们的联合数值域是集合
$ \{ (f(x),g(x)) | x in bb(R)^n \} . $

#theorem[联合数值域凸性][
若 $P,Q$ 线性无关，则无论线性项与常数项如何选取，$f,g$ 的联合数值域都是凸集。线性无关条件不可去：取 $f(x)=x_0+x_1$、$g(x)=2x_0^2-x_1^2$，其联合数值域非凸。
]
#proof[
先用仿射变量替换及二次型的可逆线性组合，把问题归约到平面两矩阵情形；再按二次束行列式恒不为正、某处为零或恒正的三种情形，在正交合同下化为标准形逐一验证。线性相关反例说明必要性。
]

最后，在稀疏矩问题中，取有限集族 $Delta_1,dots.h,Delta_m$ 覆盖指标集；若每个 $Delta_i$ 与之前各集的交总包含于某个 $Delta_j$（$j<i$），则称其满足运行交性质。支撑落于某个 $Delta_i$ 中的多重指标张成相关稀疏多项式空间，其上由稀疏矩向量定义截断线性泛函。限制到任一 $Delta_i$ 即得相应稠密截断泛函，其矩矩阵为全局矩矩阵的主子矩阵，秩随包含关系单调增加；三元环覆盖则说明运行交性质并非自动成立。

== 三相潮流、标准二次优化与对称锥 ADMM

#definition[三相支路潮流与运行界][设 $G,B in bb(R)^(3 times 3)$ 分别为三相支路的电导矩阵与电纳矩阵，支路导纳矩阵定义为 $Y=G+i B$。对首末端电压 $u_i,u_j in bb(C)^3$，支路电流与第 $p$ 相从 $i$ 流向 $j$ 的复功率分别为
$ I_(i j)=Y(u_i-u_j), quad s_p=(u_i)_p overline(I_(i j,p)). $
取实部、虚部分别得到三相有功与无功潮流的直角坐标展开。若三相电压上下限均为非负数，则电压约束用每个相位的平方模长夹在上下限平方之间表示；若支路潮流的有功、无功分量与热额定值分别为 $P,Q,S_"max"$，则热稳定约束用 $P^2+Q^2<=S_"max"^2$ 表示。]

#theorem[功率恒等式与运行界的等价形式][总三相复损耗等于电压降与共轭支路电流的内积。当电纳矩阵对称，即 $B^T=B$ 时，记 $a=op("Re")(u_i-u_j)$、$b=op("Im")(u_i-u_j)$，则总三相有功损耗等于 $a^T G a+b^T G b$；特别地，若 $G$ 半正定，则支路有功损耗非负。对非负电压限值，逐相平方模长不等式等价于逐相模长不等式；对非负热额定值，$P^2+Q^2<=S_"max"^2$ 等价于 $sqrt(P^2+Q^2)<=S_"max"$，也等价于相应复功率的模长不超过额定值。两类约束均随上下限或额定值的放宽而单调减弱。]

下面将平衡约束下的二次型限制在概率单纯形上，由此得到标准二次优化问题。

#definition[标准二次优化与协正性][设 $I$ 为有限指标集，标准概率单纯形为
$ Delta_I = lr(\{ x in bb(R)^I | x>=0, thin sum_(i in I) x_i=1 \}). $
对实方阵 $Q in bb(R)^(I times I)$，定义其标准二次优化值
$ q^*(Q)=op("inf")_(x in Delta_I) x^T Q x. $
若对一切逐元非负的 $x!=0$ 均有 $x^T Q x>0$，则称 $Q$ 严格协正；将严格不等式改为非严格不等式，便得到协正性的定义。]

#theorem[标准二次优化值与协正性判据][当 $I$ 非空时，$Delta_I$ 非空、凸且紧，$q^*(Q)$ 在单纯形上达到最小值，且 $r<=q^*(Q)$ 当且仅当对一切 $x in Delta_I$ 有 $r<=x^T Q x$。对角元给出 $q^*(Q)<=Q_(i i)$；若 $-Q$ 半正定，则 $q^*(Q)$ 恰等于最小对角元。单纯形上欧氏范数平方不小于 $abs(I)^(-1)$，因而每点均非零。二次加线性型可由添加 $c 1^T+1c^T$ 齐次化，所得矩阵保持对称，并在超平面 $sum_i x_i=1$ 上恢复原二次加线性函数。矩阵 $Q$ 协正当且仅当 $q^*(Q)>=0$，故逐元非负矩阵均协正；逐元严格正矩阵与正定矩阵均严格协正，严格协正蕴含协正。正对角合同保持并反映协正性与严格协正性；用逐元非负矩阵作合同保持协正性，若该矩阵无零列则也保持严格协正性。]

#definition[对称两步锥 ADMM][设 $X,Y$ 为实希尔伯特空间，$K subset X$ 为正常闭凸锥，$A:X->Y$ 为连续线性算子。对偶锥规划写为
$ op("min")_(y in Y, thin S in X) lr(\{ delta_K^*(-S) - chevron.l b,y chevron.r | A^* y+S=c \}), $
其中 $delta_K^*(-S)$ 是对偶支撑共轭项，其值由极锥的示性函数给出。称三元组 $(x,y,S)$ 满足锥 KKT 条件，若 $x in K$、$A x=b$、$S in K^*$、$A^* y+S=c$ 且 $chevron.l x,S chevron.r=0$。给定 $sigma>=0$，增广拉格朗日函数为
$ cal(L)_sigma(y,S;x)=delta_K^*(-S)-chevron.l b,y chevron.r +chevron.l x,A^* y+S-c chevron.r+frac(sigma,2) norm(A^* y+S-c)^2. $
当 $A$ 满射时 $A A^*$ 可逆。记 $P_K$ 为到 $K$ 的正交投影，$P=A^*(A A^*)^{-1}A$ 为到 $A^*$ 值域的正交投影。对称两步更新先计算
$ hat(y)=(A A^*)^{-1} lr(sigma^{-1} b - A lr(sigma^{-1} x+S-c)), quad hat(x)=P_K lr(x+sigma(A^* hat(y)-c)), $
$ S^+=sigma^{-1} lr(hat(x)-x-sigma(A^* hat(y)-c)), $
再用 $S^+$ 对称地更新
$ y^+=(A A^*)^{-1} lr(sigma^{-1} b - A lr(sigma^{-1} x+S^+-c)), quad x^+=x+gamma sigma(S^++A^* y^+-c). $]

#theorem[鞍点等价、李雅普诺夫收缩与全局收敛][当 $sigma>=0$ 时，$(x,y,S)$ 是增广拉格朗日函数的鞍点当且仅当它满足锥 KKT 条件；一次完整迭代的不动点也恰为锥 KKT 三元组。设 $(bar(x),bar(y),bar(S))$ 为 KKT 解，$P$ 为到 $A^*$ 值域的正交投影，定义
$ Phi(x,S)=(gamma sigma)^{-1} norm(x-bar(x))^2+sigma norm(P(S-bar(S)))^2. $
对 $sigma>0$ 与 $0<gamma<2$，一步迭代满足精确的能量恒等式及下降不等式，故沿迭代序列 $Phi$ 单调不增。由此得到对偶残差平方与投影 $S$ 差平方的部分和有界及可和性，进而 $S^k+A^* y^k-c->0$；乘子步、$S$ 步以及辅助变量均渐近正则，Moreau 投影与原变量之差以及锥可行性误差也趋于零。迭代序列在 $X times Y times X$ 中一致有界，每个聚点均为 KKT 三元组；而且只要一个子列收敛，全序列便收敛到同一极限。因此在有限维空间中总能得到全局收敛；若 Slater 条件成立，则在一般情形下也能保证全局收敛。二维非负象限中的例子表明：取 $gamma=7/4$（位于 $(1+sqrt(5))/2$ 与 $2$ 之间）仍产生非平凡的收敛轨道，而 $gamma=2$ 时即使 Slater 条件成立也可出现周期振荡，故上限 $2$ 不可改进。]

== 共识优化的基准、软最小与 Laplace 原理

先给出共识优化中常用的非凸基准。

#definition[基准函数与多峰包络][
一维 Rastrigin 坐标剖面为 $r(t)=t^2-10 cos(2 pi t)$，它在 $t=0$ 取得最小值 $-10$，光滑而非凸，并且在 $(1/2,3/2)$ 内存在次优局部极小点。其 $d$ 维归一化形式
$ R(x)=frac(1,d) sum_(i=1)^d r(x_i), quad x in bb(R)^d, d>=1 $
在原点取得唯一全局最小值 $-10$，同样光滑而非凸。Ackley 函数
$ A(x)=-20 exp(-0.2 sqrt(frac(sum_(i=1)^d x_i^2, d)))-exp(frac(sum_(i=1)^d cos(2 pi x_i), d))+20+e $
非负，在原点取全局最小值 $0$，连续但在原点不可微，且非凸。

若 $F:bb(R)^d-> bb(R)$ 为基准函数，$\{bar x_k\}_{k in I}$ 为有限中心集，则多峰最小包络定义为
$ F_M(x)=min_(k in I) F(x-bar x_k). $
当 $F$ 仅在原点取得唯一全局最小值时，$F_M$ 的全局极小点恰为这些中心。
]

在粒子系统中，Gibbs--Boltzmann 权重把低温极限转化为对极小值粒子的选择。

#definition[经验与平均场软最小点][
对 $N$ 个粒子 $x_1,dots.h,x_N$ 与逆温度 $beta$，置
$ w_k(beta)=frac(exp(-beta f(x_k)), sum_(j=1)^N exp(-beta f(x_j))), quad m_beta(x)=sum_(k=1)^N w_k(beta) x_k. $
它位于粒子凸包内；当所有粒子重合时保持不变，且当 $beta -> +infinity$ 时收敛到经验极小值粒子的均匀重心。对有限测度 $rho$，平均场版本为
$ m_beta(f,rho)=frac(integral exp(-beta f(x)) x dif rho, integral exp(-beta f(x)) dif rho). $
]

平均场软最小点在目标满足相应正则性条件、初始分布支撑于极小点附近且具有有限四阶矩时，随 $beta -> +infinity$ 集中于全局极小点。离散粒子层面的共识优化沿朝向该软最小点的漂移与依赖于状态的乘性噪声演化；显式 Euler--Maruyama 格式保持常配置与单粒子驻定，其有限步更新连续，且尾概率只由初始分布与高斯噪声的乘积律决定。结合离散、传播混沌与平均场优化三类误差的马尔可夫估计，可得到高概率收敛界。

对可测集 $S$、测度 $mu$ 与目标 $E$，引入局部 Gibbs 配分函数和局部化共识重心。

#definition[局部 Gibbs 配分与共识重心][
对浓度参数 $alpha$，定义
$ Z_alpha(mu,S,E)=integral_S exp(-alpha E(x)) dif mu, quad c_alpha(mu,S,E)=frac(1, Z_alpha(mu,S,E)) integral_S exp(-alpha E(x)) x dif mu. $
权重 $exp(-alpha E)$ 恒正；目标平移只把配分函数乘上 $exp(-alpha c)$，而 $c_alpha$ 保持不变。因此计算时可用对数配分函数稳定化。
]

#theorem[局部拉普拉斯原理][
设 $mu(S)<infinity$，$m<=E(x)$ 对所有 $x in S$ 成立，且每个下水平集 $lr(\{x in S | E(x)<m+epsilon\})$ 具有正 $mu$-测度。则
$ lim_(alpha -> infinity) -frac(1,alpha) log Z_alpha(mu,S,E)=m. $
若进一步 $S$ 有紧闭包且 $E$ 在 $S$ 上由唯一点 $x^star$ 取得最小值，在通常的正则性与正质量条件下，局部化共识重心 $c_alpha$ 收敛到 $x^star$。
]

#proof[
关键是把积分分成最小层附近与其余部分。由 $E>=m$ 得 $Z_alpha<=exp(-alpha m)mu(S)$；而在正测度下水平集上有 $E<m+epsilon$，故 $Z_alpha>=exp(-alpha(m+epsilon))mu(lr(\{E<m+epsilon\}))$。取负对数并除以 $alpha$，再令 $epsilon -> 0$，即得极限。重心情形中，远离极小点的质量同样按指数速度消失，剩余质量向唯一极小点集中，故加权平均收敛到 $x^star$。
]

最后考察用于衡量粒子云扩散的加权协方差。

#definition[加权经验协方差][
对有限族 $x_i$ 与权重 $w_i$，加权均值和居中协方差为
$ bar x_w=sum_i w_i x_i, quad Sigma_w=sum_i w_i (x_i-bar x_w)(x_i-bar x_w)^T. $
它总对称；若 $w_i>=0$，则半正定，且 $op("tr") Sigma_w=sum_i w_i norm(x_i-bar x_w)^2$。当 $sum_i w_i=1$ 时，对任意参考点 $c$ 有平行轴恒等式
$ norm(bar x_w-c)^2+op("tr") Sigma_w=sum_i w_i norm(x_i-c)^2. $
取 Gibbs--Boltzmann 权重即得经验协方差 $Sigma_beta$；其对称半正定平方根 $Sigma_beta^(1/2)$ 满足 $norm(Sigma_beta^(1/2))_F^2=op("tr") Sigma_beta$。
]

#theorem[Gibbs--Boltzmann 集中][
若所有粒子位于半径 $R$ 的闭球内，存在粒子目标值不高于 $q_0$，而位于半径 $r$ 球外的粒子目标值均不低于 $q_1$，且 $q_1>q_0$，则在逆温度 $beta>=0$ 下，落在球外的总权重以及 $norm(Sigma_beta^(1/2))_F^2$ 的超额部分均按 $exp(-beta(q_1-q_0))$ 指数衰减；经验软最小点的偏差也受同一尺度控制。
]

#proof[
将 softmax 权重逐项比较：球外权重与目标值不高于 $q_0$ 的粒子权重之比至多为常数乘 $exp(-beta(q_1-q_0))$。协方差平方根的范数用球内半径 $r$ 与球外半径 $R$ 的加权和估计，代入该指数界即得结论。
]

== 最优控制中的变分条件、可达性与值函数

#definition[Bolza 问题与条件 (S)][
设状态空间 $E$ 与控制空间 $F$ 为实赋范空间，控制约束 $U subset F$，终端约束 $S subset E$。对 $y in W^(1,1)([t,T];E)$ 和可测控制 $u$，令
$ J_t(y,u) = integral_t^T Lambda(s,y(s),u(s)) dif s + g(y(T)) . $
若 $y(t)=x$、$y(T) in S$、$u(s) in U$ 且 $y'(s)=b(y(s))u(s)$ 几乎处处成立，则称 $(y,u)$ 可行；在可行对中极小化 $J_t$ 者称为全局最优对，若只要求在所有充分接近的可行对中极小则称为弱最优对。若存在时间权重 $gamma$ 与常数，使 $Lambda$ 沿时间变量的增量受权重函数、控制增长项与下界项控制，则称 Cesari–Clarke 条件 (S) 成立。沿控制射线 $r -> Lambda(s,y,r u)$ 在 $r=1$ 处的次微分称为径向斜率次微分，它与透视变量 $mu=1/r$ 下的次微分在平移意义下等价。
]

#theorem[时间变分不等式][
设 $(y_*,u_*)$ 为满足条件 (S) 的弱最优对。若两个互不相交的正测度 Borel 集上分别具有一致的严格径向斜率水平，则所产生的分离量不能超过条件 (S) 权重在相应区间上的积分。
]
#proof[
对两个集合分别作双向 Lipschitz 时间变分，并将条件 (S) 的界代入弱最优性；任何超过权重积分的分离都会使一方的变分严格降低成本，故只能有上述不等式。
]

对集合 $S$ 上的测度 $nu$，称 $u$ 盒可行若其在 $S$ 上可测且几乎处处取值于 $[0,u_M]$。设对偶乘子 $phi$ 在 $S$ 上可积，并考虑变分不等式
$ integral_(x in S) phi(x)(v(x)-u(x)) dif nu <= 0 , $
其中 $v$ 遍取盒可行函数。

#theorem[盒约束开关条件][
设 $0<u_M$，$S$ 可测，$u$ 盒可行且 $phi$ 在 $S$ 上可积。则上述积分变分不等式等价于几乎处处成立的三个条件
$ u(x)=0 => phi(x)<=0, quad 0<u(x)<u_M => phi(x)=0, quad u(x)=u_M => 0<=phi(x). $
此外 $phi(x)<0$ 强制 $u(x)=0$，$phi(x)>0$ 强制 $u(x)=u_M$；在 $sigma$-有限且局部可积的情形结论仍然成立。
]
#proof[
充分性将积分按控制取内点或上下端点分成三部分并逐项估计；必要性则在端点或内部作单侧盒内扰动，再令扰动区域收缩到相应水平集。
]

受控常微分方程方面，满足 Carathéodory–Lipschitz 条件且速度集凸的时变场给出双边受控流，具有半群性、时间反演、Grönwall 估计与轨迹拼接；Filippov 可测选择及轨迹紧性进一步保证 Mayer 最优控制存在、可达集紧或闭。微分平坦性由 Faà di Bruno 喷流公式和雅可比影响有向图刻画，输入—输出路径覆盖的缺失与喷流维数不等式给出结构障碍。

若 $h: E -> bb(R)$，记安全集 $S_h = lr(\{ x in E | 0 <= h(x) \})$。当 $0$ 是 $h$ 的正则值时，控制障碍条件要求存在类 $cal(K)$ 函数 $alpha$，使安全集上每点都有输入 $u$ 满足
$ D h(x)(f(x,u)) - norm(nabla h(x)) overline(d) >= -alpha(h(x)) . $

#theorem[控制障碍函数的正反刻画][
若 $h$ 为 $C^1$、$0$ 为其正则值且上述障碍条件成立，则闭环轨线使 $S_h$ 前向不变并给出局部安全。反之，紧安全集上的局部安全连续闭环必可由某个控制障碍函数认证；对一般闭安全集，扩张控制障碍函数给出同样结论。最小范数安全滤波器是障碍约束半空间的唯一正交投影。
]
#proof[
直接结论由 $h$ 沿轨道的链式法则与类 $cal(K)$ 比较原理得到；逆向结论在边界附近以到边界的距离或剩余安全时间构造障碍，紧性提供一致裕量。
]

令 $v(t,x)=inf_u g(phi(T;t,x,u))$ 为 Mayer 值函数，并令相应 Mayer 哈密顿量为控制速度与余态极化项的上确界；它满足 Bellman 动态规划原理。

#theorem[值函数的黏性刻画][
在有限维实 Hilbert 空间、非空紧控制集与正则受控场下，连续黏性下解与上解的比较原理无需全局增长假设即成立。因此以连续终端代价为边界的后向 Hamilton–Jacobi–Bellman 黏性解唯一，Mayer 值函数正是该解；其固定水平的下水平集恰为相应目标的后向可达集。若速度集凸，则最优控制存在。
]
#proof[
比较证明在差值取得正极大处使用 Crandall–Lions 测试函数，并由哈密顿量的上确界结构抵消控制项；动态规划原理给出值函数的下、上黏性不等式，结合可达集刻画得到唯一性。
]

其余结论沿两条主线展开。计算方面，盒约束线性最大化由逐分量符号控制达到精确对偶 $L^1$ 值，且权重几乎处处非零时除整体符号外唯一；凸盒二次规划有投影解与强凸间隙，线性二次零和博弈的鞍点由 Riccati 反馈给出。系统方面，平衡截断由修正 Lyapunov 方程与 Hankel 奇异值刻画并保持稳定性，仿射参数线性变系统的最小实现等价于可达且可观测，Kalman 约化存在且唯一到同构；圆判据给出 Lur’e 系统的增量指数稳定、周期牵制与输入到状态稳定。离散直接转录则由分段常值控制的精确 Riemann 积分、分段线性 Euler 桥及单调代价变换保持最优性。

== 最优控制中的 Bellman 原理、几何不变性与耗散性 ==

设状态空间 $S$ 与动作空间 $A$ 有限，转移概率为 $P$，报酬为 $r$，折扣因子 $lambda in [0,1)$。对平稳确定性策略 $d$，其折扣值函数为 $v_d(s)=sum_(t >= 0) lambda^t E[r(X_t,d(X_t))]$。引入状态作用值 $Q_v(s,a)$，并定义策略评估算子与最优算子
$ T_d v(s)=Q_v(s,d(s)), quad T^(*)v(s)=max_(a in A(s))Q_v(s,a) . $
称 $d(s)$ 为 $v$ 的贪心动作，若它达到上述最大值。

#theorem[折扣 Bellman 最优性][
当 $lambda<1$ 时，$T_d$ 与 $T^(*)$ 在一致范数下均为 $lambda$-压缩且单调，故 $v_d$ 是 $T_d$ 的唯一不动点。策略 $d^(*)$ 最优当且仅当 $v_(d^(*))$ 满足 $T^(*)v_(d^(*))=v_(d^(*))$，等价于每个状态下 $d^(*)(s)$ 都是 $v_(d^(*))$ 的贪心动作。进一步，如果 $v$ 满足 $T^(*)v=v$，则 $d$ 最优当且仅当它在每点贪心，此时 $v_d=v$。当 $lambda=1$ 时结论失效，单状态系统可有多个不动点。
]

#proof[
压缩性来自 $abs(max_a Q_v(s,a)-max_a Q_(v')(s,a)) <= lambda norm(v-v')_infinity$，由压缩映射原理得到唯一不动点 $v^*$。对任一策略，$T_d v^* <= T^(*) v^*=v^*$，迭代并利用折扣收敛得 $v_d <= v^*$。由于动作集有限，逐点取贪心动作得到策略 $d^*$，于是 $T_(d^*)v^*=v^*$，唯一性给出 $v_(d^*)=v^*$。反向命题同样由 Bellman 方程的比较得到；验证原理只是重复这一比较。
]

非折扣情形以非负阶段代价的扩展实数值函数 $J(x)=op("inf")_u sum_(t >= 0)c(x_t,u_t)$ 表述，Bellman 方程
$ J(x)=op("inf")_(u in U)(c(x,u)+J(f(x,u))) $
在无附加条件下成立。若 $c$ 正定且存在非负 Bellman 函数及其贪心策略，则望远镜求和说明闭环阶段代价可和、趋于零，$J$ 是离散控制 Lyapunov 函数；在径向分离条件下闭环全局渐近稳定。首次命中值函数由目标子水平集上的有限时域代价下确界给出，并由外 Bellman 不等式保证有限时间进入，再与局部 Lyapunov 控制拼接得到全局稳定。

转向线性系统的几何控制。设 $A:V -> V$、$B:U -> V$、$C:V -> Y$ 定义在域 $k$ 上。子空间 $W$ 称为控制不变，若 $A(W) subset.eq W+op("im")B$；称为条件不变，若 $A(W inter ker C) subset.eq W$。这两类子空间分别对和与交封闭。

#theorem[几何不变性与解耦][
设 $V$ 有限维。$W$ 为 $(A,B)$-控制不变当且仅当存在状态反馈 $F:V -> U$ 使 $(A+B F)W subset.eq W$；$W$ 为 $(C,A)$-条件不变当且仅当存在输出注入 $H:Y -> V$ 使 $(A+H C)W subset.eq W$。在相应相容条件下，存在输出反馈 $G:Y -> U$ 使 $(A-B G C)W subset.eq W$，当且仅当 $W$ 同时满足这两种不变性；由此得到状态反馈与输出反馈的扰动解耦判据。对实矩阵，$T M^r D=0$ 对所有 $r >= 0$ 成立，当且仅当 $T exp(t M)D=0$ 对所有实数 $t$ 成立。
]

平方多输入多输出系统的行相对度、耦合矩阵及正则相对度刻画了输入输出解耦；状态反馈保持行相对度与耦合矩阵，坐标变换保持相对度。由 Markov 参数构成的斜下三角块 Hankel 矩阵之秩给出一系列可逆性指标；在无限域上，系统可逆当且仅当第 $n$ 个指标等于输入维数。输出变换使正则相对度存在，当且仅当相应块列简化行阶梯形的秩条件成立；可逆系统恰可通过输出注入和输出变换化为 Morse 标准形。模态分解中，参与因子 $p_(k i)=V_(k i)W_(k i)$ 按模态列和为 $1$，并在对角缩放与输出注入下具有相应不变性；PBH 判据则将不可观特征方向等同于同时满足 $A v=s v$ 与 $C v=0$ 的非零向量。辨识方面，阶数为 $L$ 的块 Hankel 矩阵满行秩刻画 $L$ 阶持续激励，样本长度须满足 $(m+1)L <= T+1$；连续时间持续激励则保证带遗忘因子的信息矩阵一致正定并向上下二次有界。

离散 Bolza 问题的 Hamilton 函数为 $H(t,x,u,p)=L(t,x,u)+p(f(t,x,u))$，伴随变量满足 $p_t=L_x(t)+p_(t+1) "comp" f_x(t)$。望远镜恒等式给出单步控制灵敏度，进而得到无约束 Pontryagin 驻点条件及终端不等式约束下的 KKT 条件；失去凸性或约束规范时，必要条件并不充分。相应 Mayer 值函数由终端可达集上的终端代价下确界定义，服从最优性原理并沿最优轨线恒定，具有局部与全局空间 Lipschitz 正则性；自由端点正则极值原理与 Clarke–Vinter 广义梯度灵敏度把最优协态同值函数的次微分联系起来，值函数可微时二者重合。对于带状态约束的不连续 Bolza 问题，Du Bois–Reymond–Erdmann 条件在 Cesari–Clarke 时间 Lipschitz 条件下成立；在闭凸有界控制集和适当下半连续性、增长条件下，Filippov–Cesari 定理保证最优控制存在。

连续时间 HJB 理论采用 Hamiltonian
$ H(t,x,p)=op("sup")_(u in Omega) lr(-p dot f(t,x,u)-L(t,x,u)) . $
若函数 $Phi$ 满足 $-partial_t Phi+H(t,x,gradient Phi)=0$ 且终端条件 $Phi(T,dot.c)=G$，则称其为经典 HJB 解。

#theorem[HJB 验证与最优反馈][
设 $Phi$ 是区间 $[t_0,T]$ 上的经典 $C^1$ HJB 解。沿任一分段容许轨线 $(z,u)$，Bolza 代价至少为 $Phi(t_0,z(t_0))$；若 $u$ 逐点最大化 HJB Hamiltonian，并且终端条件匹配，则等号成立，该反馈过程实现全局最优值。该结论在任意中间时刻对状态重新初始化后仍成立。加入 HJB 残差、终端值与终端梯度罚项后，非负权重下惩罚目标控制无惩罚代价，且经典解及其最优反馈使所有罚项消失；对初始状态的分布，最优性等价于几乎处处可达最优值。
]

#proof[
令 $p=gradient Phi$。HJB 方程与链式法则给出
$ upright(d)/(upright(d)s) Phi(s,z(s)) = H(s,z,p)+p dot f(s,z,u) >= -L(s,z,u) . $
沿 $[t_0,T]$ 积分，并利用终端条件，即得代价下界。若控制处处达到上确界，上式每一步均为等式，从而得到精确最优值。把 $t_0$ 替换为任意中间时刻即可得到动态规划与冲击后重初始化的结论。
]

在线性二次与频率域方面，开锥分离与 Schur 补给出连续时间严格 Kalman–Yakubovich–Popov 判据：若 $A$ 为 Hurwitz 矩阵、$k>0$，且频率响应满足 $Re W(j omega)<k^(-1)$ 对所有 $omega$ 成立，则存在对称正定矩阵 $P$ 及 $epsilon>0$ 满足相应的二次耗散不等式；离散热力学对应物把 Schur 稳定条件、频率域 Hermitian 不等式与严格线性矩阵不等式等价起来。协方差形式中，Schur 补等价于正定块条件，Scherer–Gahinet–Chilali 合同变换将闭环协方差不等式化为变量线性的形式，观测器误差协方差不等式则同时保证误差矩阵 Schur 稳定。频率响应的连续性、高频衰减与一致严格裕量进一步说明稳定性和 Nyquist 裕量在扰动下保持。

最后，离散 Kalman 新息协方差、滤波增益与后验协方差满足标准递推，其一步传播与 LQR Riccati 递推互为转置对偶。当噪声协方差半正定、量测噪声正定时，在可检测与可镇定条件下稳定解唯一，并满足 Riccati 耗散下界。高斯情形下，期望二次代价分解为与策略无关的标称 Riccati 代价、不可约估计误差项以及非负的策略相关项；因此以 LQR 反馈增益和正交 Kalman 估计合成的线性因果输出反馈策略，在所有可测因果输出反馈策略中全局最优。

== 离散时间控制中的集合运算、滚动与稳定判据

设 $E$ 为加法群或实赋范空间，$B_R(a)$ 表示以 $a$ 为中心、半径 $R$ 的闭球。管状模型预测控制中的安全约束可写成集合的平移包含，其基本运算如下。

#definition[庞特里亚金差][
对 $X,Y subset.eq E$，定义
$ X ⊖ Y := lr(\{ x in E | forall y in Y, x + y in X \}) . $
它是所有满足 $x+Y subset.eq X$ 的点 $x$ 的集合。特别地，$X⊖\{0\}=X$；若 $0 in Y$，则 $X⊖Y subset.eq X$。
]

#theorem[伴随与闭球计算][
对任意 $Z subset.eq E$，有伴随关系
$ Z subset.eq X ⊖ Y <=> Z + Y subset.eq X . $
因而 $X⊖Y$ 是满足 $Z+Y subset.eq X$ 的最大集合，且 $(X⊖Y)+Y subset.eq X$。在实赋范空间中，若 $0<= r<= R$，则
$ B_R(a) ⊖ B_r(0) = B_(R-r)(a) ; $
若 $R<r$ 且空间非平凡，则左端为空集。
]

#proof[
伴随关系只是交换量词：$x in X⊖Y$ 当且仅当对所有 $y in Y$ 有 $x+y in X$。闭球情形中，$x in B_R(a)⊖B_r(0)$ 当且仅当 $B_r(x) subset.eq B_R(a)$，由三角不等式这等价于 $norm(x-a)+r<= R$。当 $R<r$，沿由 $a$ 指向 $x$ 的方向平移小球即可使其越出大球，故无点满足包含关系。
]

控制系统的滚动映射把输入序列变为状态序列。对一般非线性系统，令 $x_0$ 给定并按 $x_(k+1)=f_k(x_k,u_k)$ 递推；每一步的状态只依赖更早时刻的层映射与输入，这就是严格因果性。线性时变情形下，有限时域二次成本具有完全平方分解。

#theorem[时变二次调节的最优反馈][
考虑 $x_(k+1)=A_k x_k+B_k u_k$ 与有限时域成本
$ J_H = sum_(k=0)^(H-1) lr( x_k^T Q_k x_k + u_k^T R_k u_k ) + x_H^T Q_f x_H . $
设 $R_k$ 正定、$Q_k$ 与 $Q_f$ 半正定。令 $P_H=Q_f$，并向后递推
$ P_k = Q_k + A_k^T P_(k+1) A_k - A_k^T P_(k+1) B_k ( R_k + B_k^T P_(k+1) B_k )^(-1) B_k^T P_(k+1) A_k . $
则 $K_k=(R_k+B_k^T P_(k+1)B_k)^(-1)B_k^T P_(k+1)A_k$，反馈 $u_k=-K_k x_k$ 唯一地使 $J_H$ 全局最小，且最小值为 $x_0^T P_0x_0$。
]

#proof[
对有限时域作向后平方完成：将 $J_H$ 减去 $x_0^T P_0x_0$，配方得到 $sum_k (u_k+K_k x_k)^T(R_k+B_k^T P_(k+1)B_k)(u_k+K_k x_k)$。各权重正定或半正定，故该和为零当且仅当每一步取 $u_k=-K_k x_k$。由于控制项权重正定，极小点唯一。
]

观测反馈下，滚动由因果策略生成。设 $H$ 为输入到状态的堆叠脉冲矩阵，$C_"batch"$ 为观测堆叠矩阵。块下三角矩阵 $K$ 通过
$ tilde(K) = K (I + C_"batch" H K)^(-1) $
给出因果输出反馈，反之由 $tilde(K)$ 恢复 $K=(I-tilde(K)C_"batch"H)^(-1)tilde(K)$。于是块下三角矩阵与线性因果输出反馈策略一一对应，这就是有限时域中的纯化输出参数化。同一参数化也给出递归最小二乘的完全平方结构。

#theorem[纯化输出代价的凸性][
在零均值、互不相关且二阶矩有限的初始状态与扰动下，协方差为 $S_x,S_v,S_w$，纯化输出策略的期望二次代价为
$ J(K,S_x,S_v,S_w) = op("tr")(P_x(K)S_x) + op("tr")(P_v(K)S_v) + op("tr")(P_w(K)S_w) . $
这里 $P_x,P_v,P_w$ 是由系统矩阵与 $K$ 确定的二次代价矩阵。若 $R_t$ 与 $S_w$ 有一致正定下界，则 $J$ 关于 $K$ 强凸；关于 $(S_x,S_v,S_w)$ 线性。其内层包络 $inf_(K in cal(X))J(K,sigma)$ 在凸协方差域上可微，且梯度局部 Lipschitz。
]

#proof[
批量闭环公式把期望代价化为协方差的迹配对；零均值消去一次交叉项。$K$ 的二次项系数包含 $R_t$ 与 $S_w$ 的正定部分，故得到强凸性；关于协方差三元组的线性性直接来自迹的线性。包络的结论由唯一极小点及 Danskin 公式给出，强凸性保证极小点对参数局部 Lipschitz 依赖。
]

当模式在每一步切换时，滚动映射成为切换系统。设可达图的节点为模式子集，边按模式标号，$P_a$ 为节点 $a$ 上的对称矩阵，$K_a$ 为相应反馈增益。

#theorem[切换 Bellman 证书][
若对所有边，矩阵
$ gamma P_a - (A_i+B_i K_a)^T P_b (A_i+B_i K_a) $
半正定，则沿任一模式序列有 $x_k^T P_(a_k) x_k <= gamma^k x_0^T P_(a_0)x_0$。当 $0<= gamma<1$ 且所有 $P_a$ 正定时，闭环系统全局指数稳定到原点。若阶段权重 $Q$ 与 $R$ 半正定，且相应的残差
$ P_a-Q-K_a^T R K_a-(A_i+B_i K_a)^T P_b(A_i+B_i K_a) $
也半正定，则同一二次型给出无穷时域调节代价的有限上界。
]

#proof[
沿一条边，用 $x_(k+1)=A_i x_k+B_i u_k$ 和 $u_k=-K_a x_k$，稳定不等式直接给出 $x_(k+1)^T P_b x_(k+1)<= gamma x_k^T P_a x_k$。对边归纳即得衰减估计；当 $gamma<1$ 且 $P_a$ 一致正定时，便得到指数收敛。调节代价上界则由残差半正定逐边累加并将非负项舍弃。
]

最后回到线性系统本身的谱判据。

#theorem[PBH 稳定判据][
实矩阵对 $(A,B)$ 可镇定，当且仅当对每个满足 $abs(mu)>=1$ 的复数 $mu$，铅笔 $lr([A - mu I, B])$ 满行秩；等价地，不存在对应这种特征值的非零左特征向量落在 $B^T$ 的核中。对偶地，$(A,C)$ 可检测当且仅当观测铅笔
$ mat(delim: "(", A - mu I; C) $
对同样的 $mu$ 满列秩，或不存在相应的不稳定右特征向量落在 $C$ 的核中。更一般地，对 $alpha>0$，$alpha$-圆盘可镇定当且仅当缩放对 $(alpha^(-1)A, alpha^(-1)B)$ Schur 可镇定，或把阈值改为 $abs(mu)>=alpha$ 而保留相应秩条件。
]

#proof[
满秩条件等价于：$A$ 的每个模不小于 $1$ 的特征值都没有落在 $B^T$ 的核中的左特征向量。若存在这样的向量，则对任意反馈 $K$ 都有 $v^T(A+B K)=v^T A=mu v^T$，该不稳定模态无法移动。反之，若所有不稳定模态均可控，用可控子空间分解即可构造反馈使剩余部分 Schur 稳定；观测情形由转置得到，圆盘情形由缩放矩阵得到。
]

例如在二维欧氏空间中 $B_2(0)⊖B_1(0)=B_1(0)$，而 $B_1(0)⊖B_2(0)=emptyset$，正好体现半径差公式的两种情形。持续激励与投影动力系统的不变性分析也遵循同一“伴随与单调”思路。

== 双线性控制、控制 Lyapunov 函数与线性系统能控性

#definition[双线性控制系统][
设 $G$ 为有限维光滑实 Lie 群，$frak(g)$ 为其 Lie 代数，$B_0,B_i in frak(g)$。分片常值控制下的双线性系统为
$ X'(t) = lr((B_0 + sum_i u_i(t) B_i)) X(t), quad X(0)=x_0. $
记 $cal(L)(B_0,B)$ 为由 $B_0,B_i$ 生成的 Lie 子代数，$cal(A)(x_0,T)$ 为时刻 $T$ 的可达集，$cal(A)(x_0)=union.big_(T>=0)cal(A)(x_0,T)$。若 $cal(A)(x_0)$ 内部非空，则称系统自 $x_0$ 可达；若 $cal(A)(x_0)=G$，则称自 $x_0$ 能控；对一切 $x_0$ 成立时分别称为全局可达与全局能控。
]

由左不变性，全局可达性与全局能控性分别等价于在单位元处成立；自任一点能控迫使 $G$ 连通。无漂移时，$cal(A)(e)$ 是子群，故连通群上的可达性自动蕴含能控性。

#theorem[Lie 代数秩条件][
对任意 $x_0 in G$，系统自 $x_0$ 可达、全局可达与 $cal(L)(B_0,B)=frak(g)$ 相互等价；当 $B_0=0$ 时，再附加 $G$ 连通，便等价于自 $x_0$ 能控或全局能控。
]

#proof[
可达点均落在有限词映射 $Psi_(k,x_0)(W)=op("exp")(W_0) dots.h op("exp")(W_(k-1)) x_0$（$W_j in cal(L)$）的可数个像中；若 $cal(L)!= frak(g)$，各 $Psi_(k,x_0)$ 的微分处处不满射，其像为贫集，故并集无内点。反之，$cal(L)=frak(g)$ 时，由流与交换子可生成单位元邻域内的控制，再经左平移得到各点可达；无漂移时流可反向，可达集成为开子群，连通性遂给出能控性。
]

控制 Lyapunov 函数理论中，设 $E$ 为实 Hilbert 空间，候选 $V$ 连续可微、正定且径向无界。若存在正定 $sigma$ 使
$ inf_(u in U) lr(chevron.l nabla V(x), f(x)+g(x)u chevron.r) <= -sigma(x), quad x != 0, $
则称 $V$ 为控制 Lyapunov 函数。令
$ Delta(x,u)=lr(chevron.l nabla V(x), f(x)+g(x)u chevron.r)+sigma(x), $
可行输入为半空间 $Delta(x,u)<=0$；在 Hilbert 输入空间中，其点态最小范数元是 $0$ 在该半空间上的正交投影：$a<=0$ 时取 $0$，否则取 $-(a\/norm(b)^2)b$，其中 $a=Delta(x,0)$，而 $b$ 满足 $chevron.l b,u chevron.r=chevron.l nabla V(x),g(x)u chevron.r$。若 $nabla V$ 在非零子水平集上不为零，则 $W^c=\{x divides V(x)<=c\}$ 等于其内部之闭包；在紧正则子水平集上，连续函数的平方积分为零即恒为零。

有限时域仿射 LQR 取 $x_(t+1)=A_t x_t+B_t u_t$，其即时与终端代价为
$ ell_t(x,u)=q_t^T x+r_t^T u+1/2 x^T Q_t x+u^T M_t x+1/2 u^T R_t u, quad ell_T(x)=q_T^T x+1/2 x^T Q_T x. $

#theorem[仿射 LQR 最优反馈][
设 $Q_t,R_t,Q_T$ 对称，$R_t$ 正定，$Q_T$ 半正定，且每步 $mat(delim: "[", Q_t, M_t^T; M_t, R_t)$ 半正定。以 $V_T=Q_T,v_T=q_T$ 逆向令
$ Q_(u u,t)=R_t+B_t^T V_(t+1) B_t, quad Q_(u x,t)=M_t+B_t^T V_(t+1) A_t, $
$ V_t=Q_t+A_t^T V_(t+1) A_t-Q_(u x,t)^T Q_(u u,t)^(-1) Q_(u x,t), $
$ v_t=q_t+A_t^T v_(t+1)-Q_(u x,t)^T Q_(u u,t)^(-1)(r_t+B_t^T v_(t+1)). $
则 $Q_(u u,t)$ 正定、$V_t$ 半正定，唯一全局最优控制为
$ u_t^*=-k_t-K_t x_t, quad k_t=Q_(u u,t)^(-1)(r_t+B_t^T v_(t+1)), quad K_t=Q_(u u,t)^(-1) Q_(u x,t). $
]

#proof[
逆向归纳：将下一时刻的二次值函数代入即时代价，关于 $u$ 的二次项正是 $Q_(u u,t)$，配方即得上述递推。联合凸性保证 $Q_(u u,t)$ 正定且配方余项非负，故等号只在给出的反馈处成立，从而得到全局最优性与唯一性。
]

对离散线性系统 $x_(k+1)=A x_k+B u_k$、$y_k=C x_k$，令
$ cal(R)_N(A,B)=sum_(k=0)^(N-1) op("im")(A^k B), quad cal(U)_N(A,C)=inter.big_(k=0)^(N-1) op("ker")(C A^k), $
并令 $N-> infinity$ 得 Kalman 可达与不可观子模。Cayley–Hamilton 定理给出 $n$ 步截断：$cal(R)_n=cal(R)$、$cal(U)_n=cal(U)$。

#theorem[Kalman–Gram 判据与最小能量转向][
在实数域上记
$ W_c(A,B,N)=sum_(k=0)^(N-1)(A^k B)(A^k B)^T, quad W_o(A,C,N)=sum_(k=0)^(N-1)(C A^k)^T(C A^k). $
二者半正定，且 $op("im") W_c=cal(R)_N(A,B)$；故 $n$ 步 $W_c$ 正定等价于能控，$W_o$ 正定等价于能观，也等价于可达矩阵满行秩。若 $u^*(k)=B^T(A^T)^(n-1-k)eta$，则其强制响应为 $W_c(A,B,n)eta$；当 $W_c eta=x_f-A^n x_0$ 时，它把 $x_0$ 转到 $x_f$，并在所有可行控制中唯一地使能量 $sum_k norm{u_k}^2$ 最小；当 $W_c$ 正定时最小能量为 $(x_f-A^n x_0)^T W_c^(-1)(x_f-A^n x_0)$。离散时变系统以传播矩阵与变常数公式替代；连续定常、加权与时变系统由 Duhamel 传播子 $Phi_A(t,s)$ 的 Gram 积分给出相同判据与最小能量公式。
]

例如二维双积分器在 $[0,t]$ 上单位权连续 Gram 矩阵为
$ W(t)=mat(delim: "(", t^3\/3, t^2\/2; t^2\/2, t), quad W(t)^(-1)=mat(delim: "(", 12\/t^3, -6\/t^2; -6\/t^2, 4\/t), $
它在 $t>0$ 时正定。

带未知输入的离散系统 $y_k=C x_k+D d_k$ 中，Hautus 强可检测定理把有限阶 Schur 稳定强估计器的存在性、强可检测性以及秩匹配和最小相位条件联系起来：秩匹配条件为
$ op("rank") mat(delim: "[", C B, D; D, 0)=op("rank") D+op("rank") mat(delim: "[", B; D), $
而 Rosenbrock 矩阵 $M(z)=mat(delim: "[", z I_n-A, -B; C, D)$ 对所有 $|z|>=1$ 满足
$ op("rank") M(z)=n+op("rank") mat(delim: "[", B; D). $

无未知输入时，PBH 谱条件刻画能控与能观；能控性对 $A|-> A+B K$ 不变，能观性对 $A|-> A+L C$ 不变。单输入且 $(A,b)$ 能控时，Ackermann 反馈使闭环特征多项式等于任意首一 $n$ 次多项式 $p$，并随参数连续变化；最小多输入多输出实系统则可由 Davison–Wang 定理选取静态输出反馈使闭环特征值互异，并约化为单输入单输出情形。

最后，有向图支撑系统的结构能观性由结构满秩、生成入森林与汇强连通分支刻画；Lin 型条件保证非奇异可观测实现，Kronecker 积型系统给出传感器网络上的复合判据。

== 离散时间系统的稳定性、协方差转向与输入状态稳定性

#definition[离散线性系统与 Stein 算子][
设 $x_(k+1)=A x_k+B u_k$，$y_k=C x_k$，其中 $A,B,C$ 为实矩阵。若 $A^k -> 0$ 按元素成立，称 $A$ 为 Schur 稳定；若存在增益使相应闭环矩阵 Schur 稳定，称 $(A,B)$ 可镇定；若存在输出注入使 $A-L C$ Schur 稳定，称 $(A,C)$ 可检测。定义 Stein 算子
$ cal(L)_A(P)=P-A^T P A . $
复 Hermitian 情形以共轭转置 $A^H$ 代替 $A^T$。
]

#theorem[Stein–Lyapunov 判据][
对实矩阵 $A$，以下等价：$A$ Schur 稳定；$A$ 的所有复特征值模小于 $1$；对每个正定 $Q$，方程 $cal(L)_A(P)=Q$ 有唯一解。此时
$ P=sum_(k=0)^infinity (A^T)^k Q A^k $
无条件收敛；当 $Q$ 半正定时，$P-Q$ 与 $P$ 均半正定，且 $P$ 保持对称。
]
#proof[将级数代入方程并逐项相消，或沿迭代 $x_(k+1)=A x_k$ 对二次型作望远镜求和，即得方程与收敛性；谱刻画由 Jordan 标准形得到。]

在无限维 Hilbert 空间上，若 $L$ 的 Gelfand 半径小于 $1$，则 Stein 算子 $X-L^H X L$ 的 Neumann 逆有界，并有由稳定性常数给出的平方界；正乘积预解式也满足相应收缩估计。Barraud 谱可解性判据表明，只要 $A$ 的任意两个复特征值满足 $mu_1 mu_2 != 1$，Stein 算子仍是线性同构。可检测性的 Popov–Belevitch–Hautus 判据等价于：不存在模不小于 $1$ 的非零特征向量落在 $op("ker") C$ 中。慢时变系统的小平均扰动指数稳定性则由 Kreisselmeier 块乘积界刻画。

对协方差 $C$、控制噪声协方差 $C_u$ 与反馈增益 $K$，一步协方差传播和阶段代价为
$ C' = (A+B K) C (A+B K)^T + B C_u B^T, quad j(v,K,C,C_u) = norm(v)^2 + op("tr")(K C K^T) + op("tr") C_u . $

#theorem[协方差转向的 LMI 重参数化][
设 $C,C_u$ 半正定，令 $S=K C$，$Y=K C K^T+C_u$。则
$ mat(delim: "[", Y, S; S^T, C) $
半正定，且
$ C'=A C A^T+B S A^T+A S^T B^T+B Y B^T, $
同时 $norm(v)^2+op("tr") Y=j(v,K,C,C_u)$。反之，若该分块矩阵半正定，记 $C^+$ 为 Moore–Penrose 伪逆，则 $K=S C^+$、$C_u=Y-S C^+ S^T$ 给出半正定的 $C_u$，满足 $K C=S$，并精确恢复上述传播式。于是目标协方差与阶段代价的反馈可实现性等价于该半正定可行性，奇异协方差亦由伪逆统一处理。
]
#proof[正向直接由块因式分解
$ mat(delim: "[", Y, S; S^T, C)=mat(delim: "[", 1, K; 0, 1) mat(delim: "[", C_u, 0; 0, C) mat(delim: "[", 1, K; 0, 1)^T $
得到；反向由广义 Schur 补得到 $C_u$ 半正定，并利用核包含关系推出 $S C^+ C=S$，代回即得精确恢复。]

同一协方差锥上，Bures 保真度具有块半正定变分表示并联合凹；Gaussian Wasserstein 距离平方关于均值与协方差联合凸。Kullback–Leibler 协方差正则化 $op("tr")(W S)-op("log") op("det") S$ 严格凸，在 $S=W^(-1)$ 取唯一极小值 $n+op("log") op("det") W$，且下水平集紧。

对 Schur 稳定系统，传递函数 $G(z)=C(z 1-A)^(-1)B$ 的平方 $cal H_2$ 范数为
$ cal(H)_2^2=frac(1, 2 pi) integral_0^(2 pi) op("tr")(G(e^(i theta))^H G(e^(i theta))) dif theta . $
对权重 $Q,R$，称 $(P,K)$ 可行若 $P-1$ 与 $P-(A+B K)P(A+B K)^T-1$ 均半正定，代价为 $J(P,K)=op("tr") lr((Q+K^T R K)P)$。

#theorem[离散 $cal H_2$ 范数与 LQR 半定规划][
当 $A$ Schur 稳定时，$cal(H)_2^2$ 等于 Markov 参数平方和 $sum_(k=0)^infinity norm(C A^k B)_F^2$，也等于 $op("tr")(C^T C cal(S)_(A^T)(B B^T))$，其中 $cal(S)$ 为 Stein 级数。LQR 可行集非空当且仅当 $(A,B)$ 可镇定；任一可行对的闭环均 Schur 稳定，且 $P$ 在 Loewner 序下控制闭环可控 Gramian。若离散代数 Riccati 方程的稳定化解 $X$ 存在，则 $J(P,K)>=op("tr") X$，等号恰给出最优反馈及相应闭环 Gramian；该增益同时极小化闭环 $cal(H)_2$ 范数。
]

输出消失状态轨迹的能量比定义输出-输出增益；KYP 块矩阵的半正定解正是其弱对偶上界。Moore–Penrose 零空间投影则给出 Frobenius 最小二乘与最小范数右逆的勾股分解，并在满秩时给出伪逆谱范数与最小奇异值的对偶关系。

对 $x_(t+1)=f(x_t,d_t)$，称系统关于零为输入状态稳定（ISS），若存在 $cal(K)cal(L)$ 类函数 $beta$ 与 $cal(K)$ 类函数 $gamma$ 使
$ norm(x_t) <= beta(norm(x_0),t)+gamma(op("sup")_(s<t) norm(d_s)) . $
右端再添常数 $c>=0$ 时称为输入状态实际稳定（ISpS）。

#theorem[离散 ISS 与 ISpS 的 Lyapunov 判据][
若存在函数 $V$ 及 $alpha_1,alpha_2,alpha_3 in cal(K)_infinity$、$sigma in cal(K)$ 使
$ alpha_1(norm x) <= V(x) <= alpha_2(norm x), quad V(f(x,d))-V(x) <= -alpha_3(norm x)+sigma(norm d), $
则系统 ISS。区域 ISpS 版本在紧不变域上以有界 Lyapunov 函数、局部上界与一步耗散给出带常数 $c$ 的轨迹界；当 $c=0$ 时化为区域 ISS。两个 ISS 子系统的级联仍为 ISS，而扰动前缀上确界给出统一的比较函数估计。
]

== 离散时间控制、优化与参数化集成可达性

本节讨论离散时间非线性控制系统
$ x^+ = f(x,u), quad x in bb(R)^n, quad u in bb(R)^m . $
在开集 $U subset bb(R)^n times bb(R)^m$ 上，光滑秩 $d$ 分布由 $d$ 个逐点线性无关的光滑向量场张成；若向量场在状态转移 $f$ 下可投影到状态空间中的光滑向量场，则称其关于 $f$ 可投影。由分布 $E$ 中最大的可投影子分布与推前分布交替得到的嵌套序列 $(E_k,D_k,Delta_k)$ 及其秩 $d_k$，构成前向平坦性检验的几何数据。有限维多指标移位喷流空间及其一步前移、时间切片映射，为局部平坦表示提供坐标。

#definition[离散差分平坦性][
设光滑系统在 $(x_0,u_0)$ 附近有局部微分同胚扩张。若存在有限移位阶 $Q_1,Q_2,R_1,R_2$ 与互逆的光滑映射，使状态和输入可由平坦输出的有限次移位表示，且平坦输出由轨迹的有限次移位给出，则称系统在该点差分平坦；当 $Q_1=R_1=0$ 时称为前向平坦。平坦表示迫使 $(x_0,u_0)$ 为平衡点，且每个平坦输出分量必须含至少一次移位。
]

#theorem[离散平坦性的几何判据][
在平衡点邻域内，若算法序列及 $op("ker") d f_p inter E_k(p)$ 常秩且秩序列最终稳定，则前向平坦性推出几何秩条件；反之，几何秩条件连同状态型平坦输出 $y=phi(x)$ 的存在性推出前向平坦。因而两者合起来给出常秩情形下的充要判据。该序列中 $E_k$ 与推前分布均嵌套，秩单调不减并受 $n+m$ 约束；纯延迟系统 $x^+=u$ 在任意平衡点满足判据并在两步内稳定。
]
#proof[
必要性来自平坦表示所给出的可投影方向逐层属于算法序列；充分性则把常秩条件与状态型输出结合，沿序列恢复坐标与输入。嵌套性与秩界由每一步取子分布或推前直接得到。
]

#proposition[储能调度的紧性与最优性][
设设备参数有效，状态有界、充放电功率受限且满足正效率与互补约束。对有限时域 $T$，从给定初态出发的可行调度集紧致，收益
$ J_T(x) = sum_(t=0)^(T-1) "dt" thin "price"_t (p_t^- - p_t^+) $
在可行集上达到最大；固定终端状态且可行集非空时亦然。调度在匹配结点状态下的拼接保持可行且目标可加，任意无限可行调度的截断仍可行。若价格序列绝对可和，则无限级数目标对每个无限可行调度收敛，并在乘积拓扑的紧可行集上连续，故存在最优无限调度。
]
#proof[
可行集由线性状态方程、箱约束和互补条件给出，因而是闭且有界的；目标函数连续，由极值定理取得最大值。无限情形利用截断可行集的紧性与绝对可和性所得的一致收敛。
]

离散两时间尺度迭代以慢步长 $gamma$ 更新慢变量、以映射 $h$ 更新快变量。若慢子系统具有二次 Lyapunov 证书，快边界层在准稳态流形附近也具有二次证书，且相关向量场 Lipschitz，则存在阈值，使小步长时复合二次型沿联合迭代按几何速率衰减；对 Schur 稳定的快线性部分，离散 Lyapunov 方程给出所需快证书。

#theorem[固定时间微分不等式比较][
设 $v>=0$ 连续，且当 $v(t)>R$ 时右导数满足
$ v'(t) <= -k_1 v(t)^gamma - k_2 v(t)^beta + delta, quad k_1,k_2>0, quad 0<gamma<1<beta . $
取 $0<theta<1$，令
$ R = upright("min") lr((delta/(k_1 theta))^(1/gamma), (delta/(k_2 theta))^(1/beta)), quad
T_* = 1/(k_1(1-theta)(1-gamma)) + 1/(k_2(1-theta)(beta-1)) . $
则 $v$ 全局有界，且存在 $0<=T<=T_*$ 使 $t>=T$ 后 $v(t)<=R$。当 $delta=0$ 时，$v$ 在由 $k_1,k_2,gamma,beta$ 决定的统一时间后精确为零。若一族正定函数 $V_delta$ 被同一类 $cal(K)_infinity$ 函数夹住并满足上述不等式，则对应轨迹族实际固定时间稳定；缺少径向无界或一致递减时结论失效。
]
#proof[
在 $v>R$ 上，扰动 $delta$ 的一部分被 $-k_1 theta v^gamma - k_2 theta v^beta$ 吸收，分段积分给出 $v$ 的下降与时间界；$delta=0$ 时直接分离变量。对 $V_delta$ 应用同一比较即可得到稳定判据。
]

#theorem[半拉格朗日动态规划与树剪枝][
设有限控制集，时间格为 $t_k=t_0+k "dt"$。定义一步 Bellman 算子
$ (cal(B)_k V)(x) = upright("min")_(a in A) lr( "dt" L(x,a,t_k) + e^(-lambda "dt") V(x+"dt" f(x,a,t_k)) ). $
从终端 $g$ 向后递推所得 $V_0(x)$ 恰好是离散 Bolza 成本
$ sum_(k=0)^(n_t-1) e^(-lambda k "dt") "dt" L(x_k,a_k,t_k) + e^(-lambda n_t "dt") g(x_(n_t)) $
在控制序列上的最小值。连续时间 Bolza 值函数满足 Bellman 动态规划原理，并在所设正则性下关于状态 Lipschitz、关于时间一致连续。显式欧拉 $M$ 叉树上的递推与上述半拉格朗日递推一致。对树作几何 $epsilon_T$ 剪枝后，误差受阈值累计项与一阶离散化项控制：取 $epsilon_T<=c "dt"^2$ 得 $O("dt")$ 误差，而 $epsilon_T=c "dt"$ 在 Lipschitz 例子中可产生非零常数误差。
]
#proof[
Bellman 递推按时间反向归纳，每一步在有限控制集上取最小值。树剪枝中保留节点构成网，父节点的后继可用保留代表替代，误差沿层累加并由格朗沃尔型估计放大，从而得到所述误差阶与阈值二分。
]

最后考察参数化线性系统
$ dot x = A(theta)x + B(theta)u . $
设参数空间 $P$ 紧且 $(A,B)$ 连续。对每个连续目标 $f:P->bb(k)^n$ 及 $epsilon>0$，若存在与 $theta$ 无关的离散控制序列、连续输入或多项式输入，使所有参数轨迹在指定时刻一致逼近 $f$，分别称离散、连续或多项式均匀集成可达；连续情形可固定正时域 $T$。

#theorem[一致集成可达性的等价与充分条件][
设 $P$ 紧且 $(A,B)$ 连续。则离散均匀、多项式、连续均匀以及每个固定正时域上的连续均匀集成可达四者等价。四者均推出每个参数处的 Kalman 可控性；对单输入系统，不同参数的复化谱必须不交。对紧实区间或平面 Jordan 弧上的连续族，若还满足点态可控性、谱分离、特征多项式可分性以及 Hermite 指标条件，则四种一致可达性均成立；实系统可先复化验证再下降到实系数。上三角剪切族给出非平凡正例，受控谐振子族说明点态可控不足以保证一致可达；在无限紧参数空间上，谱分离条件排除单输入精确多项式集成可达。
]
#proof[
离散与多项式由时间反转系数互相实现；连续输入由分段常值或光滑紧支撑多项式控制逼近，紧性使逼近一致。必要条件来自 Kalman 可达子空间与谱分离，充分条件则结合 Hermite 指标、块三角化与 Mergelyan 型单块逼近。
]

== 无源性、多项式控制与预测控制的稳定性理论

考虑连续时间系统
$ x'(t)=f(x(t),u(t)), quad y(t)=h(x(t),u(t)), $
及其平衡点 $(x^*,u^*,y^*)$。局部输入严格无源性与有界实性都可由局部耗散存储刻画。

#definition[局部耗散存储][
称系统在平衡点附近具有指数 $eta$ 的局部输入严格无源性，若存在开邻域与 $C^1$ 存储函数 $V$，使该邻域内任意前向轨迹满足
$ frac(dif, dif t) V(x(t)) <= u(t)y(t)-eta abs(u(t))^2. $
称其具有增益 $K>0$ 的局部有界实存储，若存在同类函数 $W$ 满足
$ frac(dif, dif t) W(x(t)) <= K^2 abs(u(t))^2-abs(y(t))^2. $
]

对仿射线性系统 $x'=A x+B u$、$y=C x+d u$，取对称矩阵 $M$ 与二次存储 $(x-x^*)^T M(x-x^*)$。令
$ cal(K)(M;Q,S,R)=mat(delim: "[", A^T M+M A-R C^T C, M B-(S+R d)C^T; B^T M-(S+R d)C, -(Q+2S d+R d^2)). $

#theorem[线性 KYP 判据及无源阈值][
上述矩阵半负定等价于沿系统成立的相应供给不等式。取 $(Q,S,R)=(-eta,1/2,0)$ 得指数 $eta$ 的输入严格无源性；取 $(K^2,0,-1)$ 得有界实性。由于在 $(x,u)=(0,1)$ 上该二次型等于 $eta-d$，故必有 $eta<=d$；临界情形 $eta=d$ 还需满足平衡条件 $M B=frac(1,2) C$，正定性与相对阶条件进一步给出不可达的临界情形。
]

无源性在积分器增广与串联下具有稳定性。对任意 $upsilon>0$，平行积分器增广 $z'=upsilon^(-1)(u-u_r)$、$y_a=y+z$ 配以存储 $V+frac(upsilon,2)(z-z^*)^2$，保持原指数 $eta$。若前馈级联的输出为 $h(x,phi(u))+beta u+c$，且原系统具有增益 $K$ 的有界实存储，则对任意实增益 $gamma$，只要 $0<eta<=beta-gamma K$ 且 $eta<beta$，存储 $W/(2(beta-eta))$ 即给出指数 $eta$ 的局部输入严格无源性；当 $gamma=0$ 时严格界 $eta<beta$ 不可放宽。

#theorem[积分器增广与前馈级联][
平行积分器增广在任意正参数 $upsilon$ 下保持局部输入严格无源存储及其指数，从而保持局部输入严格无源性。前馈级联在 $gamma K<beta$ 时可由 $W/(2gamma K)$ 见证指数 $beta-gamma K$ 的无源性；允许 $gamma=0$ 的一般形式由 $W/(2(beta-eta))$ 见证，并在 $gamma=0$ 处呈现严格边界。
]

在混合 $cal(H)_2/cal(H)_infinity$ 综合中，对称矩阵与上三角坐标之间的半向量化构成线性同构，复制与消去算子互为左逆，并有 Kronecker 恒等式
$ upright("vec")(X Y Z)=(Z^T times.o X) upright("vec")(Y). $
据此，闭环 Lyapunov 方程化为线性方程 $Upsilon(K,L)h(P)=-h(S)$。当 $A-B_1K+B_2L$ 为 Hurwitz 矩阵且回归算子满足恒等式时，$Upsilon(K,L)$ 可逆，从而给出唯一对称解及其显式表达式。

#theorem[Hermann–Krener 观测性][
设 $M subset.eq bb(R)^n$ 为开集，$f$ 光滑且完备，读出为 $y=C x$。将直至 $n-1$ 阶的迭代 Lie 导数 $L_f^r(C x)_j$ 及其梯度组成非线性可观测矩阵。若该矩阵在 $x_0$ 处秩为 $n$，则系统在 $x_0$ 局部弱可观测；满秩点集为开集，且系统在开稠密子集上局部弱可观测当且仅当满秩点集在 $M$ 中开稠密。对线性系统 $f(x)=A x$，此矩阵与 Kalman 可观测矩阵一致，故退化为经典的秩判据。
]

#theorem[Jurdjevic–Kupka 多项式可控性][
考虑 $x'=P_(cal(A))(x)+B u$，其中 $P_(cal(A))(x)=cal(A)(x,dots,x)$ 是由 $d+1$ 阶输入对称张量生成: 的 $d$ 次齐次多项式漂移。由 $op("im") B$ 生成并对多重线性收缩 $(v_1,dots,v_d)mapsto cal(A)(v_1,dots,v_d)$ 封闭的最小线性子空间记为 $W_infinity$，则有限步 $n-1$ 已稳定。当 $d$ 为奇数时，系统强可控当且仅当 $W_infinity=bb(R)^n$，等价于第 $n-1$ 步可达子空间为全空间；偶次情形存在反例，表明奇偶假设不可删去。
]

#theorem[模型预测控制的集合稳定性][
设 $x_(k+1)=g(x_k)$，$D$ 正不变，$d_S(x)=inf_(s in S)norm(x-s)$。若集合 Lyapunov 函数 $V$ 满足
$ alpha_1(d_S(x))<=V(x)<=alpha_2(d_S(x)), quad V(g x)-V(x)<=-alpha_3(d_S(x)), $
其中 $alpha_1,alpha_2 in cal(K)_infinity$、$alpha_3 in cal(K)$，则 $S$ 在 $D$ 上渐近稳定。由望远镜求和得
$ sum_(k=0)^(T-1)ell(g^k x_0)<=V(x_0)-V(g^T x_0)<=V(x_0) $
（$V,ell>=0$ 时），从而无限时域阶段代价可和且不超过 $V(x_0)$。在终端控制不变集、终端耗散条件及状态约束下，预测控制可行域递归正不变；任一滚动时域最优反馈使最优值函数满足一步耗散不等式，因而可行域上的闭环系统渐近稳定。
]

== 正系统的实现与 Riccati 方程

考虑有限维离散时间因果单输入单输出系统
$ x_(t+1)=A x_t+b u_t, quad y_t=c^T x_t+d u_t, $
其冲激响应满足 $g_0=d$、$g_(t+1)=c^T A^t b$。

#definition[正实现与正性][
若 $A,b,c,d$ 逐项非负，称该状态空间表示为正实现；等价地，从任意非负初态和非负输入出发，状态与输出始终非负。若冲激响应 $g$ 属于 $ell^1(bb(N))$ 且可由某个有限维正实现产生，则称 $g$ 内部正；若对任意有界因果非负输入，零初态输出始终非负，则称 $g$ 外部正。
]

#theorem[正性的 Hankel 判据][
外部正性等价于 $g_t>=0$ 对一切 $t$ 成立。内部正性蕴含外部正性，但反向不成立：对无理数 $omega$ 与 $0<rho<1$，响应 $g_t=rho^t(1+cos(2 pi omega t))$ 外部正、可和且 Hankel 秩有限，却不内部正。序列的 Hankel 矩阵 $(g_(i+j))_(i,j in bb(N))$ 秩有限，当且仅当其生成函数 $Phi_g(X)=sum_(t>=0)g_t X^t$ 有理，也当且仅当它可由有限维线性系统实现；内部正序列必有有限 Hankel 秩。有限冲激响应序列恰在极小实现的状态矩阵幂零时出现。若非负响应分解为严格正的简单主模态与更快衰减余项，则存在正实现；重主极点及等模极点族有相应判据。
]

对 Hermitian 块矩阵
$ B(P,Q,R)=mat(delim: "(", P, Q; Q^*, R), quad cal(E)_(P,Q,R)(u,v)= "Re"(u^* P u+2u^* Q v+v^* R v), $
置 Dirichlet–Neumann Schur 补 $Lambda=P-Q R^(-1)Q^*$。

#theorem[Schur 补与 Riccati 倍化][
当 $R$ 正定时，配方法给出
$ cal(E)_(P,Q,R)(u,v)=cal(E)_(Lambda,0,0)(u,u)+(v+R^(-1)Q^*u)^* R (v+R^(-1)Q^*u). $
因此 $cal(E)_(Lambda,0,0)(u,u)$ 对 $v$ 给出下界，且等号唯一地在 $v=-R^(-1)Q^*u$ 处取得。两层滑块以界面向量 $w$ 堆叠后，对 $w$ 取极小得到胶合块，迭代此运算得到 $2^k$ 层滑块。记其 Schur 补为 $Lambda_k$，则按 Loewner 序有
$ 0<=Lambda_k<=Lambda_(k+1)<=P, $
且 $Lambda_k$ 逐元收敛到唯一极限。若 $P,R$ 正定而原滑块块矩阵半正定，则胶合保持半正定，并使上下主块正定；中性模态不影响该结论。
]

对 $R$ 正定，置 $S(P)=R+B^T P B$、$K(P)=S(P)^(-1)B^T P A$，定义
$ cal(T)_(A,B,Q,R)(P)=Q+A^T P A-A^T P B S(P)^(-1)B^T P A. $
若 $P$ 半正定、$P=cal(T)(P)$ 且 $A-B K(P)$ 的谱半径小于一，则称 $P$ 为稳定化离散代数 Riccati 解。

#theorem[有限与无限时域 LQR][
对 $R$ 正定与 $P$ 半正定，单步配方法为
$ x^T Q x+u^T R u+(A x+B u)^T P(A x+B u)=x^T cal(T)(P)x+(u+K(P)x)^T S(P)(u+K(P)x), $
由此反向迭代给出有限时域唯一最优反馈，并使时变及带状态–输入交叉项的情形同样可解。若 $(A,b)$ 能稳且 $(A,C)$ 能检，取 $Q=C^T C$，则存在唯一稳定化 Riccati 解；从零初值出发的反向迭代按 Loewner 序单调收敛到该解，从任意半正定初值出发则按 Frobenius 范数全局指数收敛，最优反馈增益也随之收敛。能控、能观分别推出能稳、能检，因而也是充分条件。
]

连续情形以
$ cal(R)_(A,B,Q,R)(P)=A^T P+P A-P B R^(-1)B^T P+Q $
表示 Riccati 残差，连续有限时域矩阵微分 Riccati 方程同样由配方法给出全局最优反馈及其唯一性。

#theorem[连续代数 Riccati 方程][
当 $R$ 正定且 $(A,B)$ 连续能稳、$(A,C)$ 连续能检时，方程 $cal(R)(P)=0$ 存在唯一稳定化半正定解；若 $Q$ 正定，则该解正定。Kleinman 迭代从任一使 $A-B K_0$ 稳定的增益出发，以相应 Lyapunov 方程的解 $P_k$ 和 $K_(k+1)=R^(-1)B^T P_k$ 递推，所得 $P_k$ 按 Loewner 序单调下降并收敛到稳定化解。带交叉项 $S$ 的方程经移位 $A-B R^(-1)S$ 与 $Q-S^T R^(-1)S$ 化为标准方程；其线性矩阵不等式
$ mat(delim: "(", P A+A^T P+Q, P B+S^T; B^T P+S, R) >= 0 $
与 Riccati 残差半正定等价，而稳定化解在所有可行对称矩阵中唯一地极大化迹。
]

最后，称分块矩阵 $M$ 关于有向图 $D$ 为 $b$-带，若距离大于 $b$ 的块均为零；称其具有空间指数衰减，若各块的范数受 $C rho^("dist")$ 控制。矩阵乘法使带宽相加，闭球体积至多按 $(Delta+1)^r$ 增长；由 Neumann 级数可知，图分块带正定矩阵的逆及其正规方程表示均具有与网络规模无关的指数衰减。

#theorem[图分块带与空间指数衰减][
设 $D$ 为有界出度对称有向图，局部块维数与 Riccati 数据一致有界，则离散代数 Riccati 方程的稳定化解及相应最优反馈增益均具有空间指数衰减，且衰减率与振幅可在网络规模之外统一选取。该结论同样适用于带状矩阵的收敛幂级数、其逆以及由正规方程得到的广义逆。
]

== 半线性控制、集值不变性与稳态预测控制

设 $X,U$ 为实 Banach 空间，$S$ 为强连续半群，$B in cal(L)(U,X)$，$f$ 在 $[0,T]$ 上 Carathéodory 可测且关于状态 Lipschitz、一致有界。系统 $x'=A x+B u+f(t,x,u)$，$x(0)=x_0$ 的温和解满足
$ x(t)=S(t)x_0+integral_0^t S(t-s)(B u(s)+f(s,x(s),u(s))) dif s. $
给定有界 $L:X -> H$，称系统 $L$-部分精确可控，若对任意 $x_0,h$ 存在 $u in L^2(0,T;U)$ 和温和解使 $L x(T)=h$。

#theorem[温和解与 Gramian 可控性][
在所述条件下，Bielecki 加权压缩原理给出 $[0,T]$ 上温和解的存在唯一，且与线性温和解之差满足 $norm(x(t)-y(t)) <= M_T c t$；子区间上的解可沿拼接控制粘合。对线性系统，令
$ Q(t)=integral_0^t S(s)B B^* S^*(s) dif s, quad Q_L(t)=L Q(t)L^*. $
则线性 $L$-部分精确可控当且仅当可达映射满射，也当且仅当 $Q_L(T)$ 强制；此时
$ u(s)=B^* S^*(T-s)L^* Q_L(T)^(-1)(h-L S(T)x_0) $
给出最小能量转向。精确可控性推出满射 $L$ 的部分精确可控性，反之不真。
]

记 $"Tan"_S(x)$ 为闭集 $S$ 在 $x$ 的 Bouligand 切锥。若向量场 $f$ 在开集 $U$ 上局部 Lipschitz，且 $f(x) in "Tan"_S(x)$ 对所有 $x in S inter U$ 成立，则从 $S inter U$ 出发的轨线离开 $U$ 前不能离开 $S$。

#theorem[局部 Lipschitz 生存性与障碍不变性][
上述切向条件给出闭集的局部 Lipschitz 生存性；全空间情形即经典的 Nagumo 判据，邻域受限情形则由轨线在离开邻域前不能离开闭集得到。对连续空间–时间障碍 $Psi$，只要在 $t < b$ 的零边界点满足零化障碍条件，集合 $lr(\{p | p_2 in [a,b] and 0 <= Psi(p)\})$ 在 $[a,b]$ 上正不变；超水平集在简单零点的切锥包含所有导数非负的方向。
]

记 $B(0,r)$ 为以 $0$ 为中心、半径 $r$ 的开球，并记 Pontryagin 差为 $op("PD")(X,Y)=lr(\{x | x+Y subset.eq X\})$。

#theorem[Pontryagin 差的收紧与箱公式][
若 $S$ 凸且 $0 in "int" S$，则对任意 $epsilon in (0,1)$ 存在 $r>0$ 使 $(1-epsilon)S subset.eq op("PD")(S,B(0,r))$；若 $B(0,delta) subset.eq S$，可取 $r=epsilon * delta$。在线序加法交换群中，$op("PD")([a,b],[c,d])=[a-c,b-d]$（$c <= d$），笛卡尔箱的差逐坐标计算；$X$ 有界且 $Y$ 非空时 $op("PD")(X,Y)$ 有界。非对称 $Y$ 时，$op("PD")(X,Y)$ 与 $lr(\{x | forall y in Y, x-y in X\})$ 未必相同。
]

#proof[
写 $z=(1-epsilon)s$，$s in S$。若 $norm(v) < epsilon * delta$，则 $v / epsilon in B(0,delta) subset.eq S$，由凸性 $z+v=(1-epsilon)s+epsilon * (v / epsilon) in S$。故 $z+B(0,epsilon * delta) subset.eq S$，即 $z in op("PD")(S,B(0,epsilon * delta))$。一般内点情形取使 $B(0,delta) subset.eq S$ 的 $delta>0$ 即可。
]

有向图 $D$ 的支撑矩阵类记作 $Q(D;K)$，$B_L$ 为有限领导集 $L$ 的坐标输入矩阵，$d_("gen")(D,L;K)$ 为泛型可控秩，$R_("fix")(D,L;K)$ 为所有最大秩实现的可控子空间之交。

#theorem[结构化可控性的泛型秩与固定节点][
当 $K$ 为无限域时，有限族输入矩阵可同时由一个 $A in Q(D;K)$ 达到各自泛型秩。顶点 $k$ 为固定节点，即其坐标向量属于 $R_("fix")(D,L;K)$，当且仅当把 $k$ 加入领导集不提高 $d_("gen")(D,L;K)$。不可达顶点绝不固定，而每个领导顶点总是固定。
]

对离散未知输入系统 $x_(k+1)=A x_k+B d_k+G w_k$，$y_k=C x_k+D d_k+v_k$，Gillijns–De Moor 滤波器的代数无偏条件为 $F D=I$、$L D=0$。此时一步预测误差满足 $e_(k+1)=A_c e_k+G w_k-K_o v_k$，其中 $K_o=A L+B F$，$A_c=A-K_o C$，与未知输入无关；在平稳零均值噪声下，解耦创新 $cal(Y)_k=L tilde(y)_k$ 的同刻与滞后协方差分别为 $(L C)P(L C)^T+L R L^T$ 与 $(L C)A_c^j P(L C)^T-(L C)A_c^(j-1)K_o R L^T$。强可检测性及观测器存在性由 PBH 判据和 Rosenbrock 系统矩阵的秩条件刻画。

考虑稳态跟踪装置 $(A,B,C,M,L,W)$，设 $N>0$、$A M+B W=M$、$C M=L$ 且权重满足相应正性条件。终端反馈为 $kappa(x,theta)=W theta+K(x-M theta)$，其中 $K=-(Q_u+B^T Q_N B)^(-1) B^T Q_N A$，闭环矩阵 $A_c=A+B K$，终端集为 $Omega_(omega^*)=lr(\{(x,theta) | hat(u)(omega | x,theta) in U, 0 <= omega <= omega^*\})$。

#theorem[稳态 MPC 的递归可行性与跟踪稳定性][
在适定条件下，$U$ 凸或闭时 $Omega_(omega^*)$ 相应凸或闭；当 $W=0$、$A M=M$、$A_c$ Schur 稳定、$(A_c,K)$ 可观测、$U$ 有界且 $0 in "int" U$ 时，Gilbert–Tan 有限决定性给出相邻终端集最终相等，故 $Omega_(omega^*)$ 正不变。若终端律把终端集映入 $U$ 且该集正不变，则一步移位保持可行性并使 Bellman 代价按阶段二次代价递减。若 $L$ 单射、$U$ 与终端集闭且存在可行对，则全局极小解存在；进一步在 $Q_x$ 正定、$W=0$ 及目标可达等条件下，闭环渐近跟踪稳态目标。
]

== 凸优化的对偶、误差界与正则化

设 $E$ 为实赋范空间，$S$ 为凸集。若 $f:S -> bb(R)$ 在 $x in S$ 处可微且凸，则对每个 $y in S$ 有
$ f(y) >= f(x) + f'(x)(y - x) . $
在实内积空间中，一阶切线因此给出全局仿射下界；凹函数的上境图 $lr(\{ (u,x) | x in S\, u <= f(x) \})$ 为凸集。指数、反正切与范数距离的切线均可写成此类下界，而速率饱和函数 $u |-> 1 - (1+u)^(-1)$ 的严格凹性给出另一典型情形。交替两块上升产生单调目标值序列，有上界时收敛到极限。对坐标函数 $f:(iota -> bb(R)) -> bb(R)$，其坐标 Hessian 矩阵由二阶偏导构成，并给出二阶判据。

#definition[支撑约束][设 $X$ 为定义域，$C_i$ 为约束集，$s$ 为有限指标集，记 $F_s$ 为同时属于 $X$ 与所有 $C_i$（$i in s$）的可行集。给定目标 $J$，称 $k in s$ 为支撑约束，若存在 $F_s$ 上的极小解 $x^*$，使得去掉 $k$ 后的最优目标值严格小于 $J(x^*)$。]

#theorem[支撑约束维数界][若 $X$ 与各 $C_i$ 凸，则 $F_s$ 为凸集。若约束 $C_k = lr(\{ x | f(x) <= 0 \})$ 中 $f$ 凸且 $k$ 为支撑约束，则任一可行极小解处均有 $f = 0$。在有限维实空间中，当目标与约束集凸时，支撑约束的个数不超过空间维数；对 $bb(R)^n$ 即不超过 $n$。]

#proof[逐个删去支撑约束可得目标值严格下降的极小解链。若支撑约束超过空间维数，则由有限维凸组合可把其中一段压缩为不超过维数的子链而不损失严格下降性，于是多余约束不再支撑最优解，矛盾。删去一个支撑约束后，若严格可行点仍满足其余约束，则 $f$ 在该点严格为负，与极小解的连续性及严格改进相冲突。]

#theorem[Hoffman 误差界][设 $P = lr(\{ x | chevron.l a_i, x chevron.r <= b_i \})$ 非空，则存在仅依赖于 $a_i$ 的常数 $kappa$，使对任意 $x$ 有
$ op("dist")(x, P) <= kappa max_i lr((chevron.l a_i, x chevron.r - b_i)_+) . $
对多面体的仿射切片亦有同类估计；常数可由 Hoffman 满射行子集上的单位向量模量精确给出。该估计推出线性系统在矩阵或右端扰动下的全局误差界，以及投影梯度法残差的线性控制。]

多面体假设不能去掉：平面闭单位圆盘在切点处不存在统一的全局线性误差界。对盒上双线性项 $w = x y$，McCormick 凸下包络与凹上包络分别为两个仿射函数的最大值与最小值，
$ m(x,y) = max(y_L x + x_L y - x_L y_L, y_U x + x_U y - x_U y_U), $
$ M(x,y) = min(y_L x + x_U y - x_U y_L, y_U x + x_L y - x_L y_U), $
且 $m <= x y <= M$；相应松弛多面体正是盒上四个角点图的凸包。

#theorem[凸对偶与 KKT 条件][设 $f,g$ 为真凸函数，$A$ 为连续线性映射。Fenchel–Rockafellar 对偶对主问题 $inf_x (f(x) + g(A x))$ 满足弱对偶；若满足连续性条件或有限维相对内点条件，则强对偶成立、对偶解可达，并有多值链式法则
$ partial(f + g(A dot.op))(x) = partial f(x) + A^* partial g(A x) . $
对凸域上的不等式组 $g_i(x) <= 0$，Slater 条件要求存在严格可行点。此时任一可行极小解均存在非负乘子，满足鞍点、互补条件与 KKT 条件，且主对偶值相等；相应的凹最大化表述亦有弱对偶、对偶可达与强对偶。]

#theorem[Frobenius 正则化与球约束][设 $lambda > 0$，则目标 $X |-> norm(A X - W)_F^2 + lambda norm(X)_F^2$ 的唯一极小解为
$ X_lambda = (A^H A + lambda I)^(-1) A^H W . $
$norm(X_lambda)_F^2$ 随 $lambda$ 严格递减（当 $A^H W != 0$），并在 $lambda -> 0^+$ 时趋于 $norm(A^+ W)_F^2$。在球约束 $norm(X)_F^2 <= P$ 下，若 $norm(A^+ W)_F^2 <= P$，则 $A^+ W$ 为松弛解；否则存在唯一 $lambda > 0$ 使 $norm(X_lambda)_F^2 = P$，且 $X_lambda$ 为全局极小解。右乘情形由共轭转置对偶得到。]

在一般范数下，$sigma$-强凸与 $L$-光滑分别由二次下界及 Bregman 散度上界刻画；Fenchel 共轭互换强凸与光滑，并给出 Bregman 散度对偶、一般范数余强制性和自适应步长的伸缩求和界。对强凸包络 $phi(x) = inf_y psi(x,y)$，极小解关于参数 Lipschitz 稳定，Danskin 定理给出值函数的梯度；在部分导数一致强制可逆时，隐函数微分给出双水平超梯度 $g_x - K^* H^(-1) g_y$。加权范数的 Cauchy–Schwarz 不等式、椭球包含与局部反演估计共同给出定量定位。

最后，$epsilon$-不敏感损失 $ell_epsilon(u) = max(0, abs(u) - epsilon)$ 凸且 $1$-Lipschitz。$epsilon$-支持向量回归等价于带松弛变量的凸二次规划；其对偶是盒约束与零和超平面上的紧多面体二次规划，样本 Gram 矩阵半正定保证对偶目标凸。对偶可行解给出弱对偶，零间隙等价于 KKT 条件，任一 KKT 元组分别全局最优地主极小与对偶极大。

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

== 凸优化中的拟凸分析、多面体结构与正则化

#definition[拟凸函数与凸次水平表示][
设 $D$ 为实向量空间中的凸集。实值函数 $f$ 在 $D$ 上拟凸，是指每个下水平集 $lr(\{ x in D | f(x) <= alpha \})$ 为凸集；若 $-f$ 拟凸，则称 $f$ 拟凹，二者兼备称拟线性。若对任意不同 $x,y in D$ 及 $a,b>0$、$a+b=1$，有 $f(a x + b y) < max(f(x), f(y))$，则称 $f$ 严格拟凸。对 $Phi : E -> bb(R)$，若一族 $(phi_z)_(z in bb(R))$ 在 $D$ 上逐点凸且满足
$ phi_z(x) <= 0 <==> Phi(x) <= z, $
则称其为 $Phi$ 在 $D$ 上的凸次水平表示。
]

#theorem[拟凸演算、二分与参数稳定性][
拟凸性在取负号时转为拟凹性，并在平移、正数倍乘和逐点上确界下保持；若 $A |-> F(A,t)$ 对每个 $t in K$ 拟线性，则一致 Chebyshev 偏差 $A |-> sup_(t in K) abs(F(A,t)-f(t))$ 拟凸。若 $Phi$ 有凸次水平表示且可行域 $Omega$ 凸，则 $lr(\{ x in Omega | Phi(x) <= z \})$ 凸。设 $P(z) <==> exists x in Omega, Phi(x) <= z$，$l_0 <= inf_(Omega) Phi$ 且 $P(u_0)$ 成立；中点二分所得区间满足
$ u_k - l_k = (u_0 - l_0) / 2^k, quad l_k <= inf_(Omega) Phi <= u_k, $
故对任意 $epsilon>0$ 在有限步有 $u_k - inf_(Omega) Phi < epsilon$。此外，严格拟凸函数的极小集至多含一点；在有限维空间中，若 $g$ 联合连续且关于 $x$ 拟凸，则参数极小点对应 $t |-> op("argmin")_(x in K) g(x,t)$ 上半连续，且在严格拟凸时为单值连续。
]

#proof[
可行性条件把二分化为下水平集的非空性检验；每步只保留包含 $inf_Omega Phi$ 的半区间，故宽度按二分之一缩小。严格拟凸性排除多个极小点，收敛极小点列的极限给出上半连续性，并在唯一性下给出连续性。
]

#definition[半空间多面体与激活码][
设 $g_m(x)=w_m dot x + b_m$，$m in I$。半空间多面体 $P=\{x | g_m(x)<=0,\ m in I\}$ 的极大仿射约束行决定其仿射包和维数；线性映射的像仍是有限半空间多面体。对二元码 $c in \{0,1\}^I$，置
$ P_c = lr(\{ x | forall m in I, (c_m=0 => g_m(x)<=0) and (c_m=1 => g_m(x)>=0) \}). $
全体 $P_c$ 为凸多面体并覆盖空间；翻转一位而两个多面体均非空时称两码相邻。对多层 ReLU 网络，逐层前缀码定义层级局部多面体，最终层每个局部多面体上网络映射与一仿射映射重合。
]

#theorem[局部多面体遍历、透视割与稀疏回归][
在凸集 $B$ 内，任意两个其多面体与 $B$ 相交的激活码可由有限次逐位翻转相连，故从初点出发、仅翻转预筛超平面的广度优先遍历访问全部与 $B$ 相交的局部多面体。对满足 $z in \{0,1\}$、$z=0 => x=0$、$z=1 => x in C$ 的半连续凸约束，McCormick 包络对乘积 $z u$ 给出精确松弛；透视割
$ g'(bar x)(x) + (g(bar x) - g'(bar x)(bar x)) z <= 0 $
有效，且当 $g(0)<=0$ 时，全部透视割的外逼近与半连续可行域一致。多面体约束下的最小二乘解可落在活跃面上，并使维数减去像空间秩那么多的独立约束同时取等号。
]

#proof[
沿连接两点的线段考察首先跨越的超平面，可得仍与凸集 $B$ 相交的相邻码。透视割的正当性来自凸函数在 $bar x$ 处的一阶下界；稀疏性则在活跃面上用约束矩阵的独立行选取得到。
]

#definition[Tikhonov 正则化与矩阵岭回归][
设 $Phi,Psi : S -> bb(R)$，置 $J_lambda(z)=Phi(z)+lambda Psi(z)$、$F(lambda)=inf_(z in S) J_lambda(z)$。若 $z in S$ 极小化 $J_lambda$、$Psi(z)>0$ 且 $gamma lambda Psi(z)=Phi(z)$，称 $(z,lambda)$ 为平衡解。对有限维实矩阵，置
$ J_d(W) = 1/2 norm(W X - Y)_F^2 + 1/2 sum_j d_j norm(W_(:,j))_2^2, quad A_d = X X^T + op("diag")(d). $
]

#theorem[平衡原理与岭回归最优性][
$F$ 为 $lambda$ 的凹函数，且当 $Phi,Psi>=0$ 时非减；平衡解满足 $F(lambda)=(1+gamma)lambda Psi(z)$。平衡比率诱导的固定点映射在夹逼区间上保序并保持区间不变，其迭代序列单调收敛，极限或聚点在紧下水平集条件下给出平衡解；若夹逼区间内平衡参数至多一个，则该参数存在且迭代全局单调收敛。矩阵岭回归中 $J_d$ 无穷次可微，其 Fréchet 导数由 $(W X-Y)X^T+W op("diag")(d)$ 表示，且当 $W^* A_d=Y X^T$ 时
$ J_d(W)-J_d(W^*) = 1/2 norm((W-W^*)X)_F^2 + 1/2 sum_j d_j norm((W-W^*)_(:,j))_2^2. $
因此 $d_j>=0$ 时伪逆估计 $W_d^+=Y X^T A_d^+$ 总是全局极小；若 $A_d$ 正定，则闭式解唯一，而严格正则化保证正定性。
]

#proof[
$F$ 是仿射函数族的下确界，故凹；把极小点代入 $J_lambda$ 得次梯度不等式，从而得到平衡比率与迭代的保序性。岭回归恒等式由平方项展开并用正规方程消去一次项得到，非负权重使剩余二次项非负，伪逆情形由正交分解实现同样的消去。
]

在可分离资源分配中，盒投影 $c_(a,b)(x)=max(a,min(b,x))$ 与反边际效用复合后，唯一极大化 $u(x)-p x$ 于 $[a,b]$；坐标乘积盒上的分配由各坐标夹紧给出。两阈值成本 $T(z)=p_H z$（$z>=0$）或 $p_L z$（$z<0$）在 $p_L<=p_H$ 时凸且连续，市场出清对偶价由连续反单调总需求的介值性得到。

单隐层神经微分方程向量场 $x |-> A sigma(W x + theta)$ 在 $sigma$ 连续时连续，在 $sigma$ 为 $K$-Lipschitz 时具有显式全局 Lipschitz 常数。分片常数控制保持这种空间 Lipschitz 性，并在有界时间与有界球上一致有界。

最后，在任意实内积空间中，数据 $(x_i,g_i,f_i)$ 为 $L$-光滑凸可插值，当且仅当对一切 $i,j$ 有
$ f_j + chevron.l g_j, x_i - x_j chevron.r + 1/(2L) norm(g_i - g_j)^2 <= f_i. $
对 $0<=mu<L$，强凸情形仅在左端加入 $mu/2 norm(x_i-x_j)^2$，并将二次项分母换为 $2(L-mu)$、向量换为 $(g_i-g_j)-mu(x_i-x_j)$。这些条件等价于二次平移后的相应条件，也可化为半正定 Gram 矩阵的存在性。

== 二次凸包络与盒提升多面体表示

设 $a <= b$。区间 $[a,b]$ 上二次函数 $x^2$ 的凸包络是抛物线弧与端点弦之间的带状区域，其代数刻画如下。

#definition[二次凸包络][
对实数 $x,w$，规定
$ E_(a,b)(x,w) <=> x^2 <= w and w <= (a+b)x - a b . $
称
$ cal(R)_(a,b) = lr(\{(x,w) in bb(R)^2 | a <= x <= b and E_(a,b)(x,w)\}) $
为二次凸包络区域。
]

#theorem[二次图的凸包][
设 $a<b$。则
$ op("conv") lr(\{(x,x^2) | a <= x <= b\}) = cal(R)_(a,b). $
特别地，该区域是凸集；$a=b$ 时结论显然。
]

#proof[
关键是逐点考察曲线与端点弦之间的竖直纤维。区域 $w>=x^2$ 是凸函数的上图，$w<=(a+b)x-a b$ 是仿射半空间，连同板带 $a<=x<=b$ 的交仍为凸集，且包含整段抛物线弧，故抛物线弧的凸包落在区域中。反之，对 $a<x<b$，点 $(x,(a+b)x-a b)$ 是两端点 $(a,a^2)$、$(b,b^2)$ 的凸组合；它与 $(x,x^2)$ 的连线恰好填满该竖直纤维。因此区域内每一点都在抛物线弧的凸包中，两个集合相等。
]

#proposition[端点值界][
设 $a<=b$，$x in [a,b]$ 且 $E_(a,b)(x,w)$。则
$ 0 <= w <= op("max")(a^2,b^2). $
若 $0<=a$，则 $a^2<=w<=b^2$；若 $b<=0$，则 $b^2<=w<=a^2$。因此当区间不跨过原点时，$op("min")(a^2,b^2)<=w$。
]

设 $V$ 为实向量空间，$I$ 为有限集，$(v_i)_(i in I)$ 为 $V$ 中给定向量族。

#definition[有限族凸表示][
若存在实数 $lambda_i>=0$ 使
$ sum_(i in I) lambda_i = 1, quad sum_(i in I) lambda_i v_i = x, $
则称 $x$ 可由该族作出凸表示。
]

这种表示恰是 $x in op("conv") lr(\{v_i | i in I\})$ 的显式形式。每个 $v_k$ 由 $k$ 处的单位权重表示，所有可表示点构成凸集；若取端点族 $u(0)=a$、$u(1)=b$，可表示点集正是 $[a,b]$。

#theorem[盒提升的因子化表示][
设 $a_1<b_1$，$a_2<b_2$，并给定有限族 $p_r=(c_r,s_r)$，$r in I$。令
$ u_1(0)=a_1, quad u_1(1)=b_1, quad u_2(0)=a_2, quad u_2(1)=b_2, $
对 $(i,j,r) in lr(\{0,1\})^2 times I$ 置
$ v_(i j r)=(u_1(i),u_2(j),c_r,s_r,u_1(i)u_2(j)c_r,u_1(i)u_2(j)s_r). $
若 $x_1 in [a_1,b_1]$、$x_2 in [a_2,b_2]$ 且 $(c,s) in op("conv") lr(\{p_r | r in I\})$，则
$ (x_1,x_2,c,s,x_1 x_2 c,x_1 x_2 s) in op("conv") lr(\{v_(i j r)\}), $
且对应权重可分解为 $lambda_(i j r)=w_1(i)w_2(j)alpha_r$。类似地，对三个区间取八个顶点
$ z_(i j k)=(u_1(i),u_2(j),u_3(k),u_1(i)u_2(j)u_3(k)), $
则任一 $(x_1,x_2,x_3,x_1x_2x_3)$ 属于这八个顶点的凸包，其权重同样因子化；相应提升集均为有限生成凸多面体。
]

#proof[
只需说明乘积权重保持各坐标。取 $w_1,w_2$ 分别表示 $x_1,x_2$ 的端点权重，取 $alpha$ 表示 $(c,s)$ 的权重，并令 $lambda_(i j r)=w_1(i)w_2(j)alpha_r$。该权重非负且和为 $1$；例如第五坐标的和为
$ lr(sum_i w_1(i)u_1(i)) lr(sum_j w_2(j)u_2(j)) lr(sum_r alpha_r c_r)=x_1x_2c, $
其余坐标同理。三线性情形将三个端点权重相乘即可。
]

若把 $alpha$ 换成另一组概率权重 $beta$，则 $mu_(i j r)=w_1(i)w_2(j)alpha_r$ 与 $gamma_(i j r)=w_1(i)w_2(j)beta_r$ 对 $r$ 求和后都等于 $w_1(i)w_2(j)$，故边际关联差恒为零；$I$ 含两个元素时即得八顶点情形。

#example[跨零区间的失效][
当 $a<0<b$ 时，$(0,0)$ 满足 $E_(a,b)(0,0)$，因为 $0 <= -a b$；但 $op("min")(a^2,b^2)>0$。故端点下界中“区间不跨过原点”的条件不可去掉，取 $[-1,1]$ 即为具体反例。
]

== 随机坐标下降、交叉熵与分层决策图

本节将离散优化的决策图表示与连续优化的随机块坐标下降置于同一框架。前者把可行域编码为分层网络流，后者利用正交块分解把高维问题拆成坐标块。

#definition[分层决策图与精确表示][
设标签集为 $L$。深度为 $n$ 的分层多值决策图由层 $0,dots,n$ 上的有限节点集及相邻层间的有向弧组成，具有唯一起点与终点；每条弧带标签 $l(a)$ 与可加权重 $w(a)$。从起点到终点的路径依次读出标签，满长路径给出赋值 $x in L^n$，其权为沿路弧权之和。记所有满长路径赋值之集为 $cal(S)(D)$。若每条起终路径均给出可行点且其权等于目标值，则称 $D$ 为受限表示；若每个可行点都由一条同权路径实现，则称松弛表示；两者兼备时为精确表示。二元情形下每条弧的标签视为 $0$ 或 $1$，于是 $cal(S)(D) subset.eq \{0,1\}^n$。
]

#theorem[最短路界与多面体投影][
设 $D$ 满长，$z(D)$ 为从起点到终点的最小路径权。若 $D$ 受限表示 $(X,f)$，则
$ z(D) >= min_(x in X) f(x); $
若 $D$ 为松弛表示，则不等号反向；精确表示时取等号。更一般地，$z(D) <= T$ 当且仅当存在权不超过 $T$ 的起终路径。对任意分层二元决策图，其单位网络流多面体在决策变量上的坐标投影恰为 $op("conv") cal(S)(D)$；因而受限、松弛与精确表示分别给出相应凸包的包含、反包含与相等。
]

自底向上的层约简保持所编码的解集且不增加各层宽度；自顶向下编译则按可达状态集构造精确图，若按完成松弛或完成限制的方式合并状态，便分别得到松弛或限制图。对宽度限制的分层图，丢弃或合并超出宽度的状态仍可保持相应包含关系。对容量决策图，兼容路径诱导单位网络流，弱对偶成立；按路径不相交分块聚合及强制弧下界提升可得到逐级增强的三层割，并在非负第一阶段变量上保持有效。

交叉熵方法采用乘积伯努利分布。对参数 $v in [0,1]^I$ 与样本 $x in \{0,1\}^I$，
$ p_v(x) = product_(j in I) v_j^(x_j) (1-v_j)^(1-x_j), $
其总和为 $1$，第 $j$ 个边际为 $v_j$。给定精英样本及权重，加权对数似然在内点 $(0,1)^I$ 上有唯一极大值，即坐标加权经验均值；在边界上亦有相应极大性。平滑更新
$ v' = alpha v^e + (1-alpha)v $
于 $0 <= alpha <= 1$ 时保持单位盒。当 $0 <= alpha < 1$ 且初始向量严格位于盒内时，更新不会变成二值向量；若精英均值固定为二值向量 $z$，则上确界距离以 $(1-alpha)^n$ 几何衰减，故对任意 $epsilon > 0$，当 $alpha in (0,1]$ 时有限步后进入 $z$ 的 $epsilon$ 邻域。

#definition[正交块族与块光滑性][
设 $E$ 与各 $B_i$ 为实 Hilbert 空间，有限族连续线性映射 $U_i: B_i -> E$ 称为正交块族，若
$ U_i^* U_i = upright("id")_(B_i), quad sum_i U_i U_i^* = upright("id")_E. $
于是 $x = sum_i U_i U_i^* x$，不同块相互正交，且内积与范数平方均按块分解。对可微函数 $f: E -> bb(R)$，记其梯度映射为 $g$。若对每个 $i$ 存在 $L_i >= 0$，使对任意 $x$ 与 $h in B_i$ 有
$ norm(U_i^* (g(x + U_i h) - g(x))) <= L_i norm(h), $
则称 $f$ 具块 Lipschitz 光滑常数 $L_i$。
]

#theorem[块下降引理][
若 $f$ 沿正交块族 $U_i$ 具有块光滑常数 $L_i$，则对任意 $x$、$i$ 及 $h in B_i$，
$ f(x + U_i h) <= f(x) + lr(chevron.l U_i^* g(x), h chevron.r) + frac(L_i, 2) norm(h)^2. $
全局 $L$ 光滑函数沿任一正交块族可取全部 $L_i=L$，与有界线性映射的伴随复合仍保持块光滑性。该估计把高维下降化为逐块的一维二次模型，是坐标下降的基本工具。
]

#theorem[平坦性与二次增长][
设 $f$ 有 $L$ 光滑梯度，$f_*$ 为其全局下界。若 $f$ 满足 Polyak–Łojasiewicz 条件，即存在 $mu>0$ 使
$ norm(g(x))^2 >= mu (f(x) - f_*) quad (forall x), $
则无需凸性亦有二次增长型距离界；凸情形可直接由最小值集上的投影得到该界。反过来，若 $f$ 凸且以模 $mu$ 满足二次增长，则它以模 $mu\/4$ 满足上述平坦性条件。该结论不依赖有限维性。
]

#theorem[随机块坐标下降与加速重启][
在正交块族与块光滑条件下，按
$ p_i = L_i^alpha / sum_j L_j^alpha $
抽取块，并在所选块上作 $L_i^(-1)$ 缩放的梯度步。凸情形的最优值间隙按 $O(1/k)$ 衰减，平坦条件下则线性收敛。均匀采样的加速格式引入 Tseng 动量，在凸情形达到 $O(1/k^2)$。若外层采用单调重启，即仅当候选点目标值不增时接受，则迭代保持单调，并在平坦或二次增长条件下获得线性收敛。当 $alpha=0$ 时抽样退化为均匀分布，而 $alpha=1$ 对应按块光滑常数加权。
]

== 离散分配、动态规划、分布鲁棒风险与反馈线性化

先看有限集上的离散分配。设指标集 $iota$ 有限，容量 $M_i in bb N$，预算 $K in bb N$，可行整数箱为
$ cal(F)(M,K) = lr(\{ y in bb Z^iota | 0 <= y_i <= M_i,\ sum_(i in iota) y_i = K \}). $
对 $y'in bb R^iota$，令 $s=K-sum_i floor(y'_i)$，将分数部分最大的 $s$ 个坐标上取整、其余下取整，所得舍入在 $L^q$（$q>=1$）与 $L^infinity$ 下均最优。指派指示矩阵与指派一一对应；可行集有限故最小值可达；带兜底目标的三目标容量由三条 Hall 不等式刻画。

动态时间规整路径从 $(0,0)$ 到 $(m,n)$，每步为 $(1,1),(1,0),(0,1)$，长度介于 $op("max")(m,n)+1$ 与 $m+n+1$ 之间。局部成本为 $c$ 时，Bellman 前缀递推
$ D(i,j) = c(x_i, y_j) + op("min")(D(i-1,j), D(i,j-1), D(i-1,j-1)) $
连同标准边界给出所有合法路径的最小成本，按最后一步分类即可证明。

一般的离散折现模型取状态转移 $f:S times U -> S$、阶段成本 $c:S times U -> bb R$ 和折现 $beta$。值函数为 $V(x)=op("inf")_u sum_(n=0)^infinity beta^n c(x_n,u_n)$，Bellman 算子是
$ (T V)(x)=op("inf")_(u in U) lr( c(x,u)+beta V(f(x,u)) ). $
#theorem[离散 Bellman 方程][
设 $0<= beta<1$，$U$ 非空，且 $c$ 一致有界。则 $T$ 在 $S->bb R$ 的有界函数空间上以 $beta$ 为压缩模，具有唯一不动点 $V^*$；该不动点正是折现值函数，满足离散 Bellman 方程，且值迭代以 $beta^m$ 几何收敛。
]
#proof[
有界性说明 $T$ 映入有界函数空间。对任意有界 $V,W$，逐点取差值并用下确界的 Lipschitz 性得 $norm("TV"-T W)_infinity<= beta norm(V-W)_infinity$。压缩映射定理给唯一不动点；一步分解说明不动点等于下确界值函数。
]

连续时间折现模型由 $x'=F(t,x,u)$ 与 $integral_0^infinity e^(-lambda t) C(t,x,u) dif t$ 给出。若值函数可微，则满足经典 HJB 方程
$ lambda V(x_0)+op("sup")_(u in U) lr( -chevron.l D V(x_0), F(t,x_0,u) chevron.r - C(t,x_0,u) ) = 0. $
非自治情形经时间增广化为自治方程，并得到演化 HJB 方程；反馈验证定理说明满足相应不等式且取等号的轨迹达到值函数。无折现最短路径则经 Kruzhkov 变换 $K(V)=e^{-V}$ 转为乘法动态规划，其逆为 $K^{-1}(v)=-op("log") v$。
#theorem[Kruzhkov 最短路径等价][
设 $U$ 非空、$h>0$。对目标集 $Omega_T$ 与时变安全集 $Omega_S(k)$，按步长 $h$ 计的最短到达成本记为 $R(k,x)$。则 Kruzhkov 动态规划算子在 $ell^infinity(bb N times S)$ 上有唯一不动点 $V_K$，满足 $V_K(k,x)=e^{-R(k,x)}$。从目标示性函数出发的迭代单调上升，并以 $e^{-h m}$ 几何逼近 $V_K$。
]
#proof[
变换把一步 Bellman 方程 $R=h+op("inf")_u R(k+1,f(x,u))$ 化为 $V_K=op("sup")_u e^{-h} V_K(k+1,f(x,u))$，在目标集上边界值为 $1$，故压缩模为 $e^{-h}$。边界条件与迭代单调性给出结论。
]
当转移由单位球速度控制时，$op("sup")_(norm(u)=1)(-chevron.l g,u chevron.r-1)=norm(g)-1$，于是零折现演化方程化为 $-V_t+norm(D_x V)=1$。

分布鲁棒风险以平移的 Rockafellar–Uryasev 目标
$ op("CVaR")_(epsilon.alt)(P,Q;t)=epsilon.alt^(-1) integral op("max")(Q(omega)+t,0) dif P(omega)-t $
为基本对象；对 $t$ 取下确界给出期望短缺。可行性是指 $Q$ 可积且存在 $t$ 使上式不大于零，它推出 Nemirovski–Shapiro 保守界 $1-epsilon.alt<= P(lr(\{ omega | Q(omega)<=0 \}))$。对紧多面体支撑上的线性损失，在半径 $r$ 的经验 1-Wasserstein 球上，阈值可与最坏情形一致交换，并由 Kantorovich 对偶乘子表示。
#theorem[紧多面体最坏 CVaR 对偶][
设支撑 $S$ 是紧多面体，$r>=0$，$epsilon.alt in (0,1)$。线性损失 $a dot zeta+b$ 在经验 1-Wasserstein 球上的最坏 $op("CVaR")_(epsilon.alt)$ 约束可行，当且仅当存在阈值 $t$ 与 Kantorovich 对偶乘子，使相应的平移 Rockafellar–Uryasev 目标在 $S$ 上满足对偶上界。
]
#proof[
紧性使极大极小可以交换。Kantorovich–Rubinstein 对偶把球上输运约束化为 Lipschitz 函数约束；对多面体上的分段仿射包络应用 Sion–Farkas 分离，得到阈值与乘子的联合不等式。反向代入球上每个测度即得原约束。
]
二次型损失则压缩到协方差。Gelbrich 球由半正定矩阵 $Sigma$ 与 $W_2^2(N(0,S),N(0,Sigma))<= rho^2$ 定义；Bures–Frobenius 不等式给出
$ W_2^2(N(0,S_1),N(0,S_2))<= norm(S_1^(1/2)-S_2^(1/2))_F^2. $
在均值–协方差歧义集上，二次期望的最坏值等于协方差迹的最大值，并有半正定强对偶。

最后是控制仿射系统的反馈线性化。设 $x'=f(x)+g(x)u$，输出 $y=h(x)$。Lie 导数为 $L_V phi(x)=D phi(x)[V(x)]$。若存在 $r>0$ 使 $L_g L_f^k h=0$（$k<r-1$）而 $L_g L_f^(r-1)h != 0$，则称 $r$ 为相对度。令 $z_i=L_f^i h$，反馈
$ u=(L_g L_f^(r-1)h)^(-1)(-L_f^r h+nu) $
把最后一个法坐标的导数化为 $nu$，前 $r-1$ 个给出积分链。多输入情形用解耦矩阵 $A_(i j)=L_(g_j)L_f^(r_i-1)h_i$；当 $A$ 可逆时，$u=A^(-1)(-b+v)$，$b_i=L_f^(r_i)h_i$，实现输入输出解耦。
#theorem[反馈线性化正规形][
设系统在开集 $U$ 上具有相对度 $r$，或在多输入情形具有可逆解耦矩阵的向量相对度 $(r_i)$。则在每点附近存在 Byrnes–Isidori 坐标 $(eta,z)$，使外坐标在反馈线性化输入下成为积分链，内部坐标满足 $eta'=q(eta,z)$；当 $r=op("dim") E$ 时，$z=(L_f^i h)_(i<r)$ 本身给出局部微分同胚，实现全状态反馈线性化。若零动力学 $eta'=q(eta,0)$ 在原点的线性化矩阵 Hurwitz，则原点局部指数稳定。对 Brunovsky 链，状态反馈与观测器的特征多项式可任意配置，因而可极点配置并镇定，块三角分离原理给出观测器反馈的稳定性。
]
#proof[
沿轨迹对 $y=h(x)$ 反复求导，$L_g L_f^k h$ 控制第 $k+1$ 阶导数；相对度条件使前 $r-1$ 阶与控制无关，而 $L_g L_f^(r-1)h$ 可逆，故所给反馈消去漂移项并留下 $nu$。多输入情形由可逆解耦矩阵解出各输入。补全内部坐标用微分同胚定理；零动力学稳定性由 Hurwitz 线性化与 Lyapunov 方程得到。Brunovsky 链的特征多项式公式直接给出极点配置。
]
四维平方根执行器系统的相对度为 $3$，其内部坐标与零动力学可直接写出，验证了上述补全。

== 一阶优化：光滑性、近端与块坐标

#definition[广义光滑性][
设 $E$ 为实希尔伯特空间，$f:E -> bb(R)$。若 $f$ 凸且 Fréchet 可微，并存在非负非减模 $ell$，使得对任意 $x,y$ 有
$ norm(op("grad") f(x) - op("grad") f(y)) <= ell(M_(x,y)) norm(x-y), $
其中 $M_(x,y)$ 是连接 $x,y$ 的线段上 $norm(op("grad") f)$ 的上确界，则称 $f$ 为广义 $ell$-光滑；取 $ell(s)=L_0+L_1 s$ 得 $(L_0,L_1)$-光滑，取 $ell equiv L$ 得 $L$-光滑。
]

对有限和 $F=n^(-1) sum_(i=1)^n f_i$，若各 $f_i$ 可微且
$ n^(-1) sum_(i=1)^n norm(op("grad") f_i(x)-op("grad") f_i(y))^2 <= L^2 norm(x-y)^2, $
则称该族为 $L$-平均光滑；它弱于逐分量 $L$-光滑，却足以控制随机方差。

#theorem[下降界][
设 $f$ 为 $L$-光滑，则对任意 $x,y$，
$ f(y) <= f(x) + lr(chevron.l op("grad") f(x), y-x chevron.r) + frac(L,2) norm(y-x)^2. $
若 $f$ 为 $(L_0,L_1)$-光滑且 $L_0,L_1>0$，则
$ f(z)-f(y)-lr(chevron.l op("grad") f(y), z-y chevron.r) <= frac(L_0+L_1 norm(op("grad") f(y)), L_1^2) (exp(L_1 norm(z-y))-1-L_1 norm(z-y)). $
沿安全步长 $y^+=y-frac(1,4(L_0+L_1 norm(op("grad") f(y)))) op("grad") f(y)$，目标值严格下降。
]

#proof[
沿连接 $x,y$ 的线段对 $t$ 从 $0$ 到 $1$ 积分，并用梯度的 Lipschitz 性即得第一式。第二式沿线段积分，结合 $(L_0,L_1)$-光滑模的 Grönwall 估计；安全步长代入二次下界即可。
]

给定在 $y$ 处可微的凸函数 $Phi$、对偶向量 $v$、权重 $alpha>0$ 与锚点 $y$，令
$ D_Phi(x,y)=Phi(x)-Phi(y)-lr(chevron.l Phi'(y), x-y chevron.r), quad T(x)=v(x)+alpha D_Phi(x,y). $

#theorem[Bregman 三点不等式][
若 $Phi$ 为可微凸函数，$x_+$ 在凸集 $X$ 上最小化 $T$，则对任意 $x in X$ 有
$ v(x_+ - x) <= alpha (D_Phi(x,y) - D_Phi(x,x_+) - D_Phi(x_+,y)). $
若 $Phi$ 强凸且 $alpha>0$，极小点唯一，近端算子关于 $(v,y)$ 连续且 Lipschitz 稳定。
]

其证明由极小点的变分不等式与 Bregman 散度的三点恒等式重排得到。设 $F$ 定义在有限乘积 $product_(i=1)^k C_i$ 上。固定其余块时若 $x_i$ 最小化 $F$，称 $x$ 在第 $i$ 块极小；逐块循环更新称为循环块坐标下降，极大情形类似。

#theorem[块坐标收敛][
若各 $C_i$ 为非空紧凸集，$F$ 凸且 Fréchet 可微，则循环块坐标下降序列的任意聚点是全局极小点。对非凸块上升，若 $F$ 在乘积集上连续，且聚点 $x^*$ 处前 $k-1$ 个块有唯一块极大点，则 $x^*$ 是坐标极大点。
]

复合目标 $F=f+psi$ 中 $f$ 为 $L$-光滑时，加速近端迭代为
$ x_(k+1)=op("prox")_(gamma psi)(y_k-gamma op("grad") f(y_k)), quad y_(k+1)=x_(k+1)+frac(t_k-1,t_(k+1))(x_(k+1)-x_k), $
其中 $t_0=1$，$t_k>=1$，$t_(k+1)^2-t_(k+1)<=t_k^2$。

#theorem[加速近端速率][
对任意 $z$ 属于 $psi$ 的有限定义域以及 $k>=1$，有
$ F(x_k)-F(z) <= frac(2 norm(x_0-z)^2, gamma (k+1)^2). $
若 $x^*$ 为极小点，则还有
$ F(x_k)-F(x^*) <= frac(norm(x_0-x^*)^2, 2 gamma t_(k-1)^2). $
取 $t_k=(k+a)/a$ 且 $a>=2$ 时，后者化为 $a^2 norm(x_0-x^*)^2/(2 gamma (k+a)^2)$。
]

对有限和 $F=n^(-1) sum_(i=1)^n f_i$，在 $L$-平均光滑且 $F(x_0)-f_"min"<=Delta$ 时，SPIDER 以批量与轮长 $ceil(sqrt(n))$、步长 $(2L)^(-1)$ 递归估计梯度，并存在输出 $hat x$ 使
$ bb(E) norm(op("grad") F(hat x))^2 <= epsilon.alt^2, $
且分量梯度查询总数不超过 $9 n + frac(20 sqrt(n) L Delta, epsilon.alt^2)$。

这些界彼此衔接。Adam 在可容许参数 $alpha>0$、$beta_1,beta_2 in[0,1)$、$epsilon.alt>0$ 下用偏差修正矩 $hat m_t=m_t/(1-beta_1^t)$、$hat v_t=v_t/(1-beta_2^t)$ 更新，满足 $abs(Delta theta_t)<=alpha abs(hat m_t)/epsilon.alt$；当 $beta_1=beta_2$ 时 $(hat m_t)^2<=hat v_t$，故单步位移小于 $alpha$。自适应幂步长 $eta_t=min(M^(-1),M^(-(1-alpha))(sum_(i=0)^t a_i)^(-alpha))$ 的加权和由分数幂累积和与 Young 不等式控制。有限记忆 Broyden 两环递归精确等于 Broyden 矩阵乘积；BFGS 势 $op("tr")B-log op("det")B>=n$ 的单调性给全局收敛，Dennis–Moré 条件给超线性收敛；Barzilai–Borwein 长短步长满足谱括号 $1/L<=alpha_s<=alpha_l<=1/mu$，在 $L<2mu$ 时给出 Q-线性收敛。KL 框架下两步下降序列的平方步长可和，连续聚点满足极限次微分包含 $0$；几乎平均算子与度量次正则残差给出 R-线性收敛；强凸两块交替最小化则以几何速率收敛。例如对 $f(x)=frac(1,2) norm(x)^2$，下降界取等且 $L=1$。

== 一阶优化：条件梯度、光滑下降与分裂算法

一阶优化的共同结构是用线性化或次梯度给出下降证书，并由步长、曲率或光滑性控制收敛。设 $C$ 为实向量空间中的凸集，$f$ 在 $C$ 上可微，$D f(x)$ 表示其导数。

#definition[条件梯度间隙][
在 $x in C$ 处的 Frank–Wolfe 间隙为 $g_(f,C)(x)=op("sup")_(s in C) D f(x)(x-s)$。若存在 $K>=0$，使得对一切 $x,s in C$ 与 $eta in [0,1]$ 有
$ f(x+eta(s-x)) <= f(x)+eta D f(x)(s-x)+frac(K,2) eta^2, $
则称 $K$ 为 $C$ 上的 Jaggi 曲率常数。
]

若 $D f(x)$ 支撑 $f$，则间隙给出次优性证书：$f(x)-f(z)<=g_(f,C)(x)$ 对所有 $z in C$；零间隙恰好等价于变分不等式 $0<=D f(x)(z-x)$。对复合目标 $f+g$，把 $g$ 的共轭并入同一上确界，得到复合 Wolfe 间隙，其零值等价于 $-D f(x) in partial g(x)$，从而在 $f$ 凸时刻画全局最优。

#theorem[条件梯度收敛率][
设 $f$ 在凸集 $C$ 上凸且具有 Jaggi 曲率常数 $K$，取 $eta_k=frac(2,k+2)$。若 $x_(k+1)=(1-eta_k)x_k+eta_k s_k$，其中 $s_k in C$ 是线性极小化问题的 $delta$-近似解，则对所有 $z in C$ 和 $k>=0$，
$ f(x_k)-f(z) <= frac(2 K (1+delta), k+2). $
]

#proof[
关键是把曲率条件沿线段用于 $x_k$ 与 $s_k$，并用近似线性极小化控制 $D f(x_k)(x_k-s_k)$。由凸性，$f(x_k)-f(z)<=D f(x_k)(x_k-z)$；代入 $eta_k=frac(2,k+2)$ 得到间隙递推并解出，即得所示 $O(1/k)$ 界。
]

在实内积空间上，凸性的一阶形式是 $f(y)>=f(x)+chevron.l nabla f(x),y-x chevron.r$；强凸性加强为二次项。若 $f$ 凸且梯度 $M$-Lipschitz，则 Baillon–Haddad 不等式
$ norm(nabla f(y)-nabla f(x))^2 <= M chevron.l nabla f(y)-nabla f(x),y-x chevron.r $
给出余强制性。光滑凸函数的显式梯度下降 $x_(k+1)=x_k-h nabla f(x_k)$ 在 $0<h L<=1$ 时具有 $O(1/k)$ 次线性率；强凸情形另有 $m norm(x-x^*)<=norm(nabla f(x))$。这一图景还延伸到离散 Łojasiewicz 率：若误差序列满足相应下降与次梯度条件，则按指数 $theta in [0,1)$ 分为有限终止、$R$-线性与多项式尾界，其中 $theta=0$、$theta=1/2$、$theta=3/4$ 分别给出三类典型行为。连续时间对应物是 Opial 弱收敛原理：当 $norm(x_t-z)$ 对每个 $z in S$ 收敛且所有弱聚点属于 $S$ 时，弱极限存在且属于 $S$。

闭凸集上的度量投影 $P_C$ 由变分不等式 $chevron.l x-P_C x,y-P_C x chevron.r <=0$ 刻画，并满足勾股下降式。对两个非空闭凸集 $A,B$，Douglas–Rachford 算子由反射 $R_C=2P_C-op("id")$ 定义为 $T_(A,B)(u)=frac(1,2)(R_B R_A u+u)$；Dykstra 交替投影则直接强收敛到交集的最近点投影。

#theorem[Douglas–Rachford 收敛][
设 $A,B$ 为实 Hilbert 空间中的非空闭凸集，$A inter B != emptyset$。则 $T_(A,B)$ 为 firm nonexpansive，任意初值的 Douglas–Rachford 迭代弱收敛到不动点，其 $A$-投影趋于 $A inter B$ 中的点；在有限维空间中收敛为强收敛。
]

#proof[
关键是 $T_(A,B)$ 的 firm nonexpansiveness 与 $P_A$ 的变分不等式。迭代的 Fejér 单调性给出有界性，渐近正则性使相邻差趋于零；再由 Browder 半闭性得到弱聚点是不动点，最后用 Opial 原理得到唯一弱极限。有限维中闭球紧性把弱收敛提升为强收敛。
]

对单调变分不等式，Korpelevich 外梯度用半步 $overline(x)_k=P_K(x_k-gamma F x_k)$ 与全步 $x_(k+1)=P_K(x_k-gamma F overline(x)_k)$；在 $gamma L<=1$ 下迭代 Fejér 单调，遍历平均的 Minty 间隙为 $O(1/N)$。

对适当下半连续凸函数 $G$ 与可微凸函数 $H$，在基点 $y$ 的凸主化为
$ M_y(x)=G(x)-lr(H(y)+chevron.l nabla H(y),x-y chevron.r). $
点 $x$ 称为 $G-H$ 的 DC 临界点，若 $partial G(x) inter partial H(x) != emptyset$；当 $H$ 在 $x$ 可微时等价于 $nabla H(x) in partial G(x)$。

#theorem[DC 聚点临界性][
若 $z_(k+1)$ 全局极小化 $M_(z_k)$，则 $G(z_k)-H(z_k)$ 单调不增。若轨道留在紧集内，则每个聚点都是 $G-H$ 的 DC 临界点。
]

其证明只用凸主化的单调性与 Bregman 余项的渐近消失；紧性保证可取聚点，次微分的闭性给出相交条件。其余定量结果把同一证书用于几何加权卷积递推、延迟线性最大递推、幂律下降、衰减步长、分布式共识梯度、随机期望光滑下降、裁剪梯度与有限差分估计，分别给出几何、次线性或多项式收敛界；曲率积分与双侧曲率界则把局部二次控制统一为切线误差和插值条件。

== 一阶优化中的投影、近端与收敛机制

本节在实希尔伯特空间 $H$ 中整理一阶优化所依赖的几何与动力学工具。

#definition[Gram 矩阵与合成映射][
设 $psi_1$ 至 $psi_d$ 为 $H$ 中向量，$w in H$。定义 Gram 矩阵 $G_(i j)=lr(chevron.l psi_i, psi_j chevron.r)$、右端向量 $b_i=lr(chevron.l psi_i, w chevron.r)$ 及合成映射 $S(c)=sum_(i=1)^d c_i psi_i$，并记 $U=op("span")\{psi_1,dots.c,psi_d\}$；$G^+$ 表示 $G$ 的 Moore–Penrose 伪逆。
]

#theorem[最小二乘投影][
$c$ 使 $norm(w-S(c))$ 极小当且仅当 $G c=b$。其最小范数解唯一，等于 $G^+b$，且 $S(G^+b)$ 是 $w$ 在 $U$ 上的正交投影 $Pi_U w$。对任意 $c$，
$ norm(w-S(c))^2=norm(w-Pi_U w)^2+norm(Pi_U w-S(c))^2 . $
此外，若 $ell$ 为线性泛函，则以 $G^+$ 作用于 $(ell(psi_i))$ 所得系数合成出 $ell$ 在 $U$ 上的 Riesz 表示。
]

#proof[
将 $w$ 分解为 $Pi_U w$ 与其正交补分量，平方展开时交叉项消失，故极小化等价于使 $S(c)$ 逼近 $Pi_U w$。正规方程给出 $G c=b$，而伪逆的极小范数性质确定唯一解 $G^+b$。
]

若将平方距离限制在闭凸集 $C$ 上并对 $psi$ 加罚，则得到约束近端点：$z^+$ 是 $psi(z)+frac(1,2 gamma)norm(z-y)^2$ 在 $C$ 上的极小点；取 $y=0$ 且 $gamma=frac(1,rho)$ 时称为 Tikhonov 点。

#theorem[近端刻画与加速率][
当 $psi$ 在 $C$ 上凸且 $gamma>0$ 时，$z^+$ 唯一，并等价于
$ psi(z)-psi(z^+)>=frac(1,gamma)lr(chevron.l y-z^+, z-z^+ chevron.r), quad forall z in C . $
在有限维闭凸情形，当 $rho -> 0^+$ 时，Tikhonov 点收敛到原极小值集内欧氏范数最小者。对 Güler 加速近端法，若步长 $gamma_j>0$，权重满足
$ frac(theta_(k+1)^2,gamma_(k+1))<=lr(1-theta_(k+1))frac(theta_k^2,gamma_k), $
则
$ psi(z_k)-psi_*<=frac(2 norm(z_0-z_*)^2,lr(sum_(j=0)^(k-1) sqrt(gamma_j))^2) . $
]

#theorem[分裂与多块收敛][
对约束 $A y+B z=c$ 下极小化 $f(y)+g(z)$ 的两块 ADMM，在 $0<tau<frac(1+sqrt(5),2)$ 时，只要存在 KKT 点，原对偶残差趋于零；在有限维、适当下半连续凸的 $f,g$ 及单射 $A,B$ 下全序列收敛。对 $C$ 块强凸问题，若 $2<=C$ 且
$ lr(C-2)rho norm(A_c)^2<=2 mu_c quad (c=0,dots.c,C-1), $
则 Han–Yuan Lyapunov 势单调下降并给出收敛；经典条件 $3(C-1)rho norm(A_c)^2<2 mu_c$ 是其严格变体。
]

为处理非二次增长，取连续非降且正的模 $ell$，令 $q_ell(a,s)=integral_0^s frac(1,ell(a+v)) dif v$，其反函数记作 $q_ell^(-1)$。

#theorem[广义光滑下降][
若 $f$ 为 $C^2$ 且 $norm(op("Hess") f(x))<=ell(norm(nabla f(x)))$，则
$ norm(nabla f(y)-nabla f(x))<=q_ell^(-1)(norm(nabla f(x)),norm(y-x)) . $
若单位方向 $d$ 满足 $b=lr(chevron.l nabla f(x),d chevron.r)>=0$，取 $eta=q_ell(norm(nabla f(x)),b)$，则
$ f(x-eta d)<=f(x)-integral_0^b frac(b-s,ell(norm(nabla f(x))+s)) dif s . $
]

由此得到小、大梯度两段分裂的显式速率；对带加性误差 $e_t$ 的梯度下降，若 $norm(e_t)<=C$，则 $T$ 步平均平方梯度不超过 $frac(2L(f(x_0)-f_*),T)+C^2$。

#theorem[重球法与惯性流][
对 $m$-强凸、$M$-光滑势函数，步长 $t$ 的梯度步收缩因子为 $max(abs(1-t m),abs(1-t M))$，在 $t=frac(2,m+M)$ 达到最优 $frac(M-m,M+m)$。离散重球法在 $mu I<=A<=L I$ 的二次问题上取最优参数时，谱收缩率可任意接近 $frac(sqrt(L)-sqrt(mu),sqrt(L)+sqrt(mu))$。连续重球流
$ lambda w''(t)+w'(t)+nabla F(w(t))=0 $
的机械能 $E(t)=F(w(t))+frac(lambda,2) norm(w'(t))^2$ 满足 $E'(t)=-norm(w'(t))^2$；在有限维中，有界轨道且 $F$ 实解析时，轨道收敛到驻点。
]

这些投影、近端、分裂与能量估计也解释了图上拉普拉斯算子、$ell_1$ 与块 $ell_(2,1)$ 软阈值、Frank–Wolfe 消失步长和 Halpern 残差界的共同结构。

== 一阶优化的步长、邻近分裂与随机收敛

本节讨论实希尔伯特空间 $H$ 上一阶极小化的步长控制、邻近分裂、拟牛顿与随机扰动。下文设 $f : H -> bb(R)$ 可微，$g = nabla f$；若 $g$ 为 $L$-Lipschitz，则称 $(f,g)$ 为 $L$-光滑。

#definition[Polyak–Łojasiewicz 条件][
设 $S subset H$，$f^* in bb(R)$。若存在 $mu>0$ 使
$ f^* <= f(x), quad 2 mu (f(x)-f^*) <= norm(g(x))^2 quad (x in S), $
则称 $(f,g)$ 在 $S$ 上满足常数 $mu$ 的 Polyak–Łojasiewicz 条件；当 $S=H$ 时称为全局条件。
]

#theorem[Polyak 递减增益递推][
设 $v_k>=0$，$alpha_k in (0,1]$，$epsilon_k>=0$，且
$ v_(k+1) <= (1-alpha_k)v_k + epsilon_k quad (k>=k_0). $
若 $sum_(k>=k_0) alpha_k = infinity$ 且 $epsilon_k/alpha_k -> 0$，则 $v_k -> 0$。
]
#proof[
将递推展开，$v_n$ 受初始项的连乘与加权和 $sum_j epsilon.alt_j product_(i>j)(1-alpha_i)$ 控制。由于 $sum alpha_i$ 发散，每个固定尾部的连乘趋于零；再把 $epsilon.alt_j<= delta alpha_j$ 的尾段与有限头段分开，便得极限为零。
]
取 $alpha_k=c(k+1)^(-p)$、$epsilon.alt_k=C(k+1)^(-q)$（$0<=p<=1$，$p<q$，$0<c<=1$，$C>=0$），即得幂律情形的 $v_k -> 0$。

对取扩展实值的真下半连续函数 $psi : H -> overline(bb(R))$，记 $op("prox")_(theta psi)(z)$ 为实现 $psi(u)+frac(1,2theta)norm(u-z)^2$ 极小化的点，并记一步更新为 $tilde x = op("prox")_(theta psi)(x-theta g(x))$。

#theorem[邻近梯度的收敛][
设 $f$ 为凸 $L$-光滑函数，$psi$ 为真下半连续凸函数，$theta in (0,1/L]$，并置 $F=f+psi$。则对任意 $z in op("dom") psi$ 及 $k>=1$，
$ F(x_k)-F(z) <= frac(norm(x_0-z)^2, 2 theta k). $
若 $f$ 还是 $mu$-强凸且 $theta mu<=1$，则迭代向极小点 $x^*$ 线性收敛：
$ norm(x_k-x^*)^2 <= (1-theta mu)^k norm(x_0-x^*)^2. $
若去掉 $f$ 与 $psi$ 的凸性而仅设 $f$ 为 $L$-光滑、$psi$ 真下半连续且有下界，则在 $theta L<1$ 时，限制次梯度残差的最小值趋于零，并在 $O(epsilon.alt^(-2))$ 步内得到 $epsilon.alt$-稳定点。
]
#proof[
凸情形由邻近梯度的三点不等式导出 $2 theta(F(x_(k+1))-F(z))<=norm(x_k-z)^2-norm(x_(k+1)-z)^2$，对 $k$ 求和即得次线性界；强凸性再补上 $mu$ 项，使误差按几何级数收缩。非凸情形由光滑函数的二次上界和邻近下降得到平方步长可和，从而最小限制次梯度残差为 $O(k^(-1/2))$。
]

投影次梯度、二块 ADMM 与算子耦合鞍点利用同一势能机制：闭凸集上的投影次梯度具有 $O(1/sqrt(N))$ 的最佳迭代与遍历界；二块 ADMM 的李雅普诺夫势单调不增并在适当条件下全局收敛；$(x,y)$ 为算子耦合鞍点等价于 $-K^*y in partial G(x)$ 与 $K x in partial F^*(y)$ 同时成立。

#theorem[二循环递推与紧致表示][
在有限维欧氏空间给定历史对 $(s_i,y_i)$ 与正定矩阵 $H_0$。L-BFGS 二循环递推输出等于从 $H_0$ 依次作逆 BFGS 更新所得矩阵作用于 $q$ 的结果，记所得矩阵为 $H$；若所有 $lr(chevron.l y_i,s_i chevron.r)>0$，则 $H$ 正定，且对 $g!=0$，方向 $d=-H g$ 满足 $lr(chevron.l g,d chevron.r)<0$。递归原始 Hessian 近似与其逆 BFGS 近似互逆，并具有紧致表示 $sigma_0 I-U M^(-1)U^T$。
]
#proof[
后向递推记录的 $alpha_i$ 与前向递推逐次消去秩一项，所得等式恰等于按时间折叠的逆 BFGS 更新；正曲率保证每个秩一更新保持正定。紧致表示由矩阵逆引理整理 $M$ 的块结构得到。
]

#theorem[局部 PL 下的随机梯度下降][
设 $F=sum_(i=1)^N f_i$ 在闭球 $B_R(x_0)$ 上满足 $mu$-PL 条件，各 $f_i>=0$ 且为 $beta$-光滑，且 $mu<=N beta$。记 $g_i=nabla f_i$，取步长 $0<eta<=mu/(N^2 beta^2)$，并对独立均匀的随机指标 $omega_k$ 令
$ x_(k+1)=x_k-eta g_(omega_k)(x_k). $
只要轨迹停留在 $B_R(x_0)$ 内，截断势能的条件期望按固定比例下降；若
$ frac(2N sqrt(2 beta sum_i f_i(x_0)), mu alpha) <= R, quad 0<alpha<=1, $
则对每个步数 $n$，轨迹在 $n$ 步内始终留在球内的概率至少 $1-alpha$。
]
#proof[
在未离开球的截断事件上，局部 PL 把势能下降与全梯度平方联系起来，而各 $f_i$ 的非负 $beta$-光滑性给出自界估计，故每步条件期望按固定比例下降。归纳并使用马尔可夫不等式，同时由半径条件控制越界概率，即得结论。
]

#example[二次势上的 Polyak 步长][
在非平凡实希尔伯特空间取 $f(x)=norm(x)^2$、$f^*=0$，则梯度为 $2x$，Polyak 一步迭代把 $x$ 送到 $(1-gamma/2)x$。因此 $gamma=2$ 时一步到达极小点，$gamma=1$ 时按因子 $1/2$ 几何收缩；而 $gamma>4$ 时与极小点的距离反而增大。
]

== 一阶优化中的二次模型、局部光滑与半光滑方法

本节在实希尔伯特空间 $H$ 上考察若干一阶优化结构。中心二次函数
$ Q_(a,b,z_0)(z) = a + frac(b, 2) norm(z - z_0)^2 $
是二次下界聚合与步长分析的基本单元。当 $b >= 0$ 时其最小值由中心取得，曲率为正时极小点唯一。

#theorem[二次完成与聚合][
设 $b != 0$。倾斜二次
$ T(z) = c + lr(chevron.l d, z chevron.r) + frac(b, 2) norm(z - hat(x))^2 $
可完成平方为
$ T(z) = Q_(a', b, z')(z), quad a' = c + lr(chevron.l d, hat(x) chevron.r) - frac(norm(d)^2, 2 b), quad z' = hat(x) - b^(-1) d. $
当 $b > 0$ 时，$z'$ 是唯一全局极小点，最小值为 $a'$。此外，对任意 $b_1 + b_2 != 0$，
$ Q_(a_1,b_1,z_1)(z) + Q_(a_2,b_2,z_2)(z) = Q_(a_(12), b_1 + b_2, z_(12))(z), $
其中
$ z_(12) = frac(b_1 z_1 + b_2 z_2, b_1 + b_2), quad a_(12) = a_1 + a_2 + frac(b_1 b_2, 2(b_1 + b_2)) norm(z_1 - z_2)^2. $
当 $b_1 + b_2 > 0$ 时，极小点即为加权平均 $z_(12)$，下确界为 $a_(12)$。这一恒等式把多个二次下界压缩为单一模型。
]

下面转向非凸函数的局部二阶控制。

#definition[局部光滑][
设 $E$ 为实希尔伯特空间，$f : E -> bb(R)$。若 $L_0, L_1 >= 0$，$f$ 处处 Fréchet 可微，且对任意 $x, y in E$，条件 $L_1 norm(x - y) <= 1$ 蕴含
$ norm(∇ f(x) - ∇ f(y)) <= (L_0 + L_1 norm(∇ f(x))) norm(x - y), $
则称 $f$ 局部 $(L_0, L_1)$-光滑。
]

#theorem[局部二次界][
若 $f$ 局部 $(L_0, L_1)$-光滑，且 $L_1 norm(y - x) <= 1$，则
$ abs(f(y) - f(x) - lr(chevron.l ∇ f(x), y - x chevron.r)) <= frac(L_0 + L_1 norm(∇ f(x)), 2) norm(y - x)^2. $
特别地，
$ f(y) <= f(x) + lr(chevron.l ∇ f(x), y - x chevron.r) + frac(L_0 + L_1 norm(∇ f(x)), 2) norm(y - x)^2. $
因此梯度方向在信任区域内给出局部充分下降。
]

#proof[
关键想法是沿连接 $x$ 与 $y$ 的线段积分一阶余项。由定义，当 $0 <= t <= 1$ 时，$t norm(y - x) <= norm(y - x)$ 蕴含的梯度差界控制被积函数，且该界至多为 $(L_0 + L_1 norm(∇ f(x))) norm(y - x)$。对 $0 <= t <= 1$ 积分即得绝对值界，去掉绝对值便得到下降不等式。
]

迭代分析常使用带可和扰动的单调性。若实数列满足 $alpha_(k+1) <= alpha_k + eta_k$，其中 $eta_k >= 0$ 且 $sum_(k=0)^infinity eta_k < infinity$，则有限水平望远镜给出
$ alpha_k <= alpha_l + sum_(j=l)^(k-1) eta_j quad (l <= k). $

#theorem[准 Fejér 收敛][
若上述序列 $alpha$ 有下界，则 $alpha_k$ 收敛到有限极限。证明由有限水平界取上极限，再利用扰动尾部趋于零完成。
]

最后考察半光滑方程。对映射 $F : E -> E$，设 $cal(M)(x)$ 是一族紧致且关于 $x$ 上半连续的连续线性算子。若 $F$ 局部 Lipschitz、具有右方向导数，并且当 $h -> 0$ 时对每个 $M in cal(M)(x + h)$，余项
$ F(x + h) - F(x) - M h $
为 $o(norm(h))$，则称 $F$ 在 $x$ 处相对于 $cal(M)$ 半光滑；若该余项为 $O(norm(h)^2)$，则称为强半光滑。

#theorem[半光滑牛顿收敛][
设 $F$ 在根 $x^*$ 处关于 $cal(M)$ 强半光滑，且 $cal(M)(x^*)$ 中每个算子均可逆。则从充分接近 $x^*$ 的初值出发，选取 $V_k in cal(M)(x_k)$ 的未阻尼半光滑牛顿迭代
$ x_(k+1) = x_k - V_k^(-1) F(x_k) $
局部 $Q$-二次收敛到 $x^*$。若仅假设半光滑，则相应收敛为 $Q$-超线性；当 $F$ 在 $x^*$ 处二次连续可微时，取 $V_k = D F(x_k)$ 即得经典牛顿法的二次收敛。
]

其余结构沿同一主线展开。拟牛顿方法中，BFGS 更新保持对称性、满足割线方程并在正定初值下保持正定，Powell 阻尼给出方向曲率下界；有限记忆两循环递归与折叠的保护更新等价，梯度范数保护则保证严格下降及子水平紧致下的全局收敛。相对 Bregman 散度 $D_g^(lambda)(x, y) = D_g(x, y) + frac(lambda, 2) norm(x - y)^2$ 对凸势且 $lambda >= 0$ 非负，对光滑势具有二次上下界；四次核 $phi(x)=frac(1,4) norm(x)^4 + frac(1,2) norm(x)^2$ 使四次函数成为 $4$-相对光滑。标准单纯形、箱、球与一范数球的投影可由闭凸分片仿射片描述，其广义 Jacobian 给出强半光滑性。Silver 步长、二次 Lyapunov 对角化以及量化共识的有限时间终止，分别从步长选择、二阶递推和网络一致性方面提供定量结论。

== 一阶优化中的随机稀疏化、子空间投影与正则化

本节围绕一阶方法中的几个共同机制展开：坐标随机化、递推收缩、子空间投影、Tikhonov 正则化与近端加速。

#definition[坐标随机稀疏化][
设 $I$ 为有限指标集，$p=(p_i)_(i in I) in (0,1]^I$。令 $xi_i$ 为相互独立的两点随机变量，满足 $op("P")(xi_i=1)=p_i$，并记 $xi=(xi_i)$。对 $g in bb(R)^I$，定义
$ S_p(g)_i = frac(xi_i g_i, p_i) quad (i in I), $
并在 $g_i=0$ 处约定 $S_p(g)_i=0$。
]

由独立性，在 $p_i>0$ 对所有 $i in op("supp") g$ 成立时，$S_p(g)$ 是 $g$ 的无偏估计，且
$ bb(E) norm(S_p(g)-g)^2 = sum_(i in op("supp") g) g_i^2 (p_i^(-1)-1). $

#theorem[最优稀疏化概率][
给定 $g in bb(R)^I$ 与预算 $K>0$。若 $0<K<|op("supp") g|$，则存在唯一 $lambda>0$ 使
$ sum_i min(abs(g_i)/lambda,1)=K. $
令 $p_i^*=min(abs(g_i)/lambda,1)$；当 $K>=|op("supp") g|$ 时，令 $p_i^*=1$ 于支撑上、$0$ 于其余坐标。则 $p^*$ 在所有满足 $sum_i p_i<=K$ 的概率向量中最小化上述方差，并且
$ bb(E) op("card")(op("supp") S_(p^*)(g)) = min(K, |op("supp") g|). $
]
#proof[
方差作为 $sum_i g_i^2/p_i$ 的函数在可行域上是严格凸的。拉格朗日条件给出未饱和坐标满足 $p_i=lambda^(-1)abs(g_i)$，饱和坐标满足 $p_i=1$；预算约束取等即得所给分段形式。期望支撑基数则由 $sum_i p_i^*=min(K,|op("supp") g|)$ 直接得到。
]

#lemma[加权下降的次线性判据][
设 $u_t>=0$、$h_t>=0$，且 $sum_t h_t=infinity$。若尾部加权和 $sum_(t=N_0)^T h_t u_t$ 一致有界，则对任意 $epsilon>0$，$u_t<epsilon$ 出现无穷多次；若 $u_t$ 还有界，则 $u_t$ 的下极限为零。特别地，若
$ f_(t+1)-f_t <= -h_t(1-frac(c h_t,2))u_t+delta_t, $
其中 $f_t>=0$、$sum_(t<T)delta_t<=D$，且步长满足 $sum_t h_t=infinity$ 与 $sum_t h_t^2<infinity$，则 $u_t$ 的下极限为零。
]
#proof[
对下降不等式求和，左端望远镜相消，第一项被 $f_0+D$ 控制，而 $c h_t^2 u_t$ 的相应加权和被平方可和性控制，故 $sum h_t u_t$ 的尾部一致有界。应用第一部分即得结论。
]

#theorem[子空间 Galerkin 最优性][
设 $H$ 为实 Hilbert 空间，$A$ 为自伴正定有界算子，$c in H$。置 $r(x)=c-A x$ 及
$ Phi_(A,c)(x)=frac(1,2) chevron.l x, A x chevron.r - chevron.l x, c chevron.r. $
设 $P:S->H$ 为连续线性映射。对 $alpha in S$，以下三者等价：$alpha$ 使 $Phi_(A,c)(x+P alpha)$ 在 $S$ 上取全局极小值；$alpha$ 满足
$ P^dagger A P alpha = P^dagger r(x); $
更新后的残差 $r(x+P alpha)$ 正交于 $P$ 的像。不同解给出同一步 $P alpha$；若 $P$ 单射，则解唯一。任意解满足
$ Phi_(A,c)(x+P alpha)=Phi_(A,c)(x)-frac(1,2) chevron.l alpha, P^dagger A P alpha chevron.r. $
]
#proof[
将 $Phi_(A,c)$ 在仿射子空间 $x+P S$ 上作二次展开，其变分条件正是第二式；由 $A$ 的自伴性，第二式等价于残差正交条件。将驻点方程代回展开即得能量恒等式，正定性则保证 $P alpha$ 唯一。
]

#theorem[Tikhonov 正则化的选择极限][
设 $H$ 为完备实内积空间，$g$ 为可微凸泛函且全局极小点集非空。对 $epsilon>0$，泛函
$ g_epsilon(x)=g(x)+frac(epsilon,2) norm(x)^2 $
有唯一极小点 $x_epsilon$，满足 $nabla g(x_epsilon)+epsilon x_epsilon=0$。当 $epsilon->0^+$ 时，$x_epsilon$ 强收敛于 $g$ 的最小范数全局极小点；并且对任意全局极小点 $z$，
$ norm(x_epsilon)<=norm(z). $
]
#proof[
由凸性变分不等式及一阶条件得 $norm(x_epsilon)^2<=chevron.l x_epsilon,z chevron.r$，故一致性有界。任一弱极限点仍极小化 $g$，范数下界迫使其等于最小范数极小点；结合弱收敛与范数关系即得强收敛。
]

#theorem[强凸复合目标的加速近端梯度][
设 $0<mu<=L$，$G$ 为 $mu$-强凸且 $L$-光滑的实值函数，$psi:H->[-infinity,+infinity]$ 为真下半连续凸函数，并设 $F=G+psi$ 有极小点。令
$ beta=frac(sqrt(L)-sqrt(mu),sqrt(L)+sqrt(mu)), $
并按近端步 $x_(t+1)=op("argmin")_z \{ G(y_t)+chevron.l nabla G(y_t), z-y_t chevron.r + frac(L,2) norm(z-y_t)^2+psi(z) \}$ 及外推 $y_(t+1)=x_(t+1)+beta(x_(t+1)-x_t)$ 迭代。则存在常数 $C>0$ 使
$ F(x_t)-min F <= C(1-sqrt(mu/L))^t, $
且相应次梯度残差以同一几何速率趋于零。
]
#proof[
关键是构造由目标差值和外推点偏差组成的 Lyapunov 能量。近端最优性给出三点不等式，而动量参数的选择使能量每步按 $1-sqrt(mu/L)$ 收缩；利用 $psi$ 的凸性消去辅助项即得目标值与残差界。
]

上述投影与单调性演算也适用于闭球投影和平均投影：在真度量空间中，若拟 Fejér 序列的所有子列极限均落入目标集，则序列收敛；对有限族闭凸集，同时平均投影与循环顺序投影的扰动迭代均强收敛到其交集。

== Wolfe 线搜索、Zoutendijk 定理与零链下界

设 $phi: bb(R) -> bb(R)$ 在必要点处可导。对步长 $alpha>0$，称其满足参数 $c_1$ 的 Armijo 充分下降条件，若
$ phi(alpha) <= phi(0) + c_1 alpha phi'(0). $
弱 Wolfe 条件要求 Armijo 条件及
$ c_2 phi'(0) <= phi'(alpha); $
强 Wolfe 条件则将曲率不等式换成
$ abs(phi'(alpha)) <= c_2 abs(phi'(0)). $

#definition[Armijo 与 Wolfe 条件][
以上三组条件分别刻画标量线搜索中的充分下降、弱曲率控制与强曲率控制。
]

#theorem[线段与射线上的步长存在性][
设 $phi$ 在 $[0,b]$ 连续，在 $0$ 与 $(0,b)$ 可导，且 $phi'(0)<0$。若 $0<=c_1<1$、$c_1<=c_2$，并存在交叉点使
$ phi(0)+c_1 b phi'(0) <= phi(b), $
则在 $(0,b)$ 内存在强 Wolfe 步长；当 $c_1<c_2$ 时两个不等式可同时严格成立。若将区间换为 $[0,infinity)$，只需再设 $phi$ 有下界且 $0<c_1<1$，便有 $alpha>0$ 满足强 Wolfe 条件；当 $c_2>0$ 时允许 $c_1=0$。弱 Wolfe 步长的存在性随之成立。
]

#proof[
关键是考察曲线 $t -> phi(t)$ 与下降直线 $t -> phi(0)+c_1 t phi'(0)$ 的首次交叉位置。连续性保证该位置满足 Armijo 条件，而首次交叉的极小性与 $phi'(0)<0$ 给出曲率的一侧控制。对首次交叉前的线段应用中值定理，得到导数的另一侧界，从而得到强 Wolfe 条件。参数严格时等号情形与首次性矛盾；无界情形则由下有界性保证交叉集合非空。弱 Wolfe 条件只需保留其中一侧估计。
]

上述常数界是尖锐的：对 $phi(t)=t^2-2t$，当 $c_1>c_2$ 或 $c_1>=1$ 时可能不存在所需步长；而 $phi(t)=t^2$ 表明非下降方向无法产生 Armijo 步长。将标量结论用于方向射线 $t -> f(x+t p)$，即可得到实赋范空间上可导目标的同型存在性结论。

记初始下水平集 $S=\{x | f(x)<=f(x_0)\}$。若凸域 $Omega$ 上 $f$ 的梯度为 $L$-Lipschitz，则对任意 $x,y in Omega$，
$ f(y)-f(x) <= lr(chevron.l nabla f(x), y-x chevron.r) + frac(L,2) norm(y-x)^2. $
这是沿线段积分梯度差得到的下降引理；相应地也有双侧二次 Taylor 估计。

#theorem[下降引理][
设 $Omega$ 为实 Hilbert 空间中的凸集，$f$ 在 $Omega$ 上 Fréchet 可导且梯度为 $L$-Lipschitz。则上面的二次上界对所有 $x,y in Omega$ 成立。
]

#theorem[Zoutendijk 定理][
设 $x_(n+1)=x_n+alpha_n d_n$ 是沿下降方向的迭代，满足 Armijo 条件与参数 $0<delta<=sigma<1$ 的弱 Wolfe 条件；设每步在连接 $x_n$ 与 $x_(n+1)$ 的线段上梯度为 $L$-Lipschitz，且 $f(x_n)$ 沿轨迹有下界。则
$ sum_(n=0)^infinity frac(lr(chevron.l nabla f(x_n), d_n chevron.r)^2, norm(d_n)^2) < infinity, $
故其通项趋于 $0$。
]

#proof[
由 Armijo 条件、弱 Wolfe 曲率条件与下降引理合并可得单步估计
$ frac(delta (1-sigma),L) frac(lr(chevron.l nabla f(x_n),d_n chevron.r)^2, norm(d_n)^2) <= f(x_n)-f(x_(n+1)). $
对 $n$ 求和并望远镜消去，即得部分和有界，从而得到所需级数收敛。若采用强 Wolfe 条件并保证迭代留在某个初始下水平集内，下界条件可由该集合上的几何估计自动提供；在有限维空间中，连续函数的子水平集有界时自动有下界。
]

在 $d$ 维欧氏空间中，定义向量 $y$ 的坐标进度
$ "prog"_alpha(y) = max(lr(\{0\} union \{i | abs(y_i)>alpha\})), $
即最后一个绝对值超过 $alpha$ 的坐标编号，无此坐标时取 $0$。它关于阈值 $alpha$ 单调不增，且不超过空间维数。实内积空间上的软径向压缩
$ rho_R(x)=lr((1+frac(norm(x)^2,R^2))^(-1/2)) x $
光滑映入半径 $R$ 的开球，并满足 $norm(D rho_R(x))<=1$ 与 $norm(D^2 rho_R(x))<=3/R$。

#definition[概率零链][
设 $Z$ 为概率空间，$g: bb(R)^T times Z -> bb(R)^T$ 可测。若对每个查询点 $x$，随机试验 $z$ 使输出坐标进度至多比 $x$ 前进一位的失败概率不超过 $theta$，则称 $g$ 为概率 $theta$ 零链。沿有限步查询展开该映射仍可测；独立进展事件计数结合指数矩尾界，可把随机查询轨迹与确定性模拟轨迹耦合起来。
]

#theorem[光滑零链硬函数][
取光滑截断 $Psi(t)=exp(1-(2t-1)^(-2))$（$t>1/2$ 时）并在 $t<=1/2$ 时取 $0$，以及高斯型函数
$ Phi(t)=sqrt(e) lr((sqrt(frac(pi,2)) + integral_0^t exp(-tau^2/2) dif tau)). $
由相邻坐标耦合构造的 $d$ 维硬函数 $H_d$ 具有 $152$-Lipschitz 梯度，并满足一步零链传播
$ "prog"_0(nabla H_d(x)) <= "prog"_(1/2)(x)+1. $
若 $"prog"_1(x)<d$，则 $norm(nabla H_d(x))>=1$；其坐标梯度界为 $23$。对 $L>=0$、$lambda>0$，伸缩函数
$ H_(d,L,lambda)(x)=frac(L lambda^2,152) H_d(lambda^(-1) x) $
具有 $L$-Lipschitz 梯度。
]

#proof[
逐坐标求导，利用 $Psi$ 与 $Phi$ 的导数界估计二阶导数，即得 $152$-光滑性。函数只把当前进度之后的下一坐标引入梯度，故一次查询至多推进一位；而在最终坐标未出现时，由截断函数的支集与导数下界可得梯度范数至少为 $1$。伸缩变换按二阶导数的齐次性给出所需的 $L$-光滑界。
]

== 块坐标极小化与 Bregman 镜像方法

#definition[约束交替极小化][
设 $L:E_1 times E_2 -> bb(R)$，$X subset.eq E_1$、$Y subset.eq E_2$ 为非空约束集。给定 $x_0 in X$、$y_0 in Y$，若对每个 $n >= 0$ 都有
$ L(x_(n+1), y_n) = min_(x in X) L(x, y_n), quad L(x_(n+1), y_(n+1)) = min_(y in Y) L(x_(n+1), y). $
则称 $(x_n,y_n)$ 为约束两块交替极小化序列；当 $X=E_1$、$Y=E_2$ 时即经典交替极小化。按坐标依次更新的 $K$ 块版本称为循环非线性 Gauss--Seidel 序列。若各步只要求目标不增并最终按上述方式逐坐标更新，则称最终单调交替凸搜索序列；若一点对每个坐标分别取极小，则称它为部分最优。
]

#theorem[块坐标极小化的聚点定理][
设目标联合连续、下水平集紧且各坐标极小元唯一。则任意交替极小化序列有收敛子列，且每个聚点 $bar(p)$ 对两个坐标分别取全局极小。对闭约束集上的两块或 $K$ 块循环 Gauss--Seidel 序列，每次扫描使目标不增；可行集紧且目标连续时必有聚点，在适当唯一性条件下，聚点对各块取全局极小。若约束集闭凸且目标在聚点可微，则
$ D L(bar(p))(p - bar(p)) >= 0, quad forall p in X times Y; $
无约束时化为 $nabla L(bar(p)) = 0$。对于最终单调交替凸搜索，紧性与连续性保证每个聚点处的目标值等于迭代值的极限；若各聚点处的部分极小元唯一，则相邻步差趋于零并保持部分最优性。双凸且可微时，内点部分最优与驻点等价；在相应唯一性和可微性假设下，即使不假设双凸性，内点聚点仍为驻点。
]

#definition[Bregman 强凸与次梯度散度][
设 $X$ 为 Banach 空间，$R:X -> bb(R) union \{+infinity\}$ 不取 $-infinity$。若 $R$ 在有效域上满足
$ R(t x + (1 - t) y) + mu t (1 - t) norm(x-y)^2 <= t R(x) + (1 - t) R(y), $
其中 $x,y in op("dom") R$、$0 <= t <= 1$，则称 $R$ 为 $mu$-强凸。其共轭与次梯度 Bregman 散度定义为
$ R^*(xi) = sup_(x in X) (xi(x) - R(x)), quad D_R^xi (y, x) = R(y) - R(x) - xi(y-x), $
后者用于 $xi in partial R(x)$；当 $xi = nabla R(x)$ 时记作 $D_R(y,x)$。
]

#theorem[Banach 强凸对偶与共轭正则性][
设 $R$ 为适当下半连续的 $mu$-强凸泛函，$mu > 0$。则 $R$ 在任何与有效域相交的闭凸集上有唯一极小元；对每个 $xi in X^*$，倾斜泛函 $x |-> R(x) - xi(x)$ 有唯一极小元 $x_xi$，且 $xi in partial R(x_xi)$、$R^*(xi) = xi(x_xi) - R(x_xi)$。映射 $xi |-> x_xi$ 满足
$ norm(x_(xi_1) - x_(xi_2)) <= frac(1, 2 mu) norm(xi_1 - xi_2)_(X^*), $
并且 $R^*$ 在 $X^*$ 上处处 Fréchet 可微，$D R^*(xi) h = h(x_xi)$，同时有二次夹逼
$ 0 <= R^*(xi+h) - R^*(xi) - h(x_xi) <= frac(norm(h)_(X^*)^2, 2 mu). $
]

在有限维空间中，超强制的 Legendre 核之共轭仍为全局 $C^1$ 的 Legendre 函数；其梯度在有效域内部给出互逆的镜像映射，并使右 Bregman 下水平集紧。相应 Bregman 近端映射存在唯一且随参数连续。若以 $p>1$ 的幂次增长刻画 $p$-凸势，则分段 $p$-凸性与次梯度 Bregman $p$-增长定量等价；在完备 Hilbert 空间上，共轭处处有限，其梯度为 $1/(p-1)$-Hölder 连续。

#definition[相对光滑与对称散度][
设 $E$ 为实 Hilbert 空间，$f$ 与 $omega$ 是集合 $C subset.eq E$ 上可微的实值势函数。若对 $x,y in C$ 有
$ f(x) <= f(y) + lr(chevron.l nabla f(y), x-y chevron.r) + L D_omega(x,y), $
则称 $f$ 关于 $omega$ 为 $L$-相对光滑；当 $C$ 凸且两者处处可微时，这等价于 $L omega - f$ 在 $C$ 上凸。类似地，以 $mu D_omega(x,y) <= D_f(x,y)$ 定义相对强凸。两类估计经共轭给出对偶 Bregman 光滑不等式和镜像步的增益界。此外，对称系数 $inf D_omega(x,y) / D_omega(y,x)$ 在 Legendre 共轭下不变；Bregman 方差分解表明，当势函数凸时经验均值最小化平均 Bregman 散度。对 $C^2$ 势函数，Hessian 的一致上下界还给出 Bregman 二次夹逼与局部梯度 Lipschitz 性。
]

#proposition[满行秩仿射投影][
设 $G in bb(R)^(kappa times iota)$ 且 $G^T$ 单射，$eta in bb(R)^kappa$。则
$ P_(G,eta)(y) = y - G^T lr(G G^T)^(-1) (G y - eta) $
是仿射子空间 $lr(\{ z | G z = eta \})$ 上的正交投影：它满足 $G P=eta$、幂等性与勾股恒等式，并且非扩张；其 Fréchet 导数恒为 $I - G^T lr(G G^T)^(-1) G$。它也是使 $1/2 norm(y - z)^2$ 极小的唯一可行点，并唯一对应于 KKT 条件
$ y^* - y + G^T nu = 0, quad G y^* = eta. $
若线性约束写成 $A x=b$ 与 $C x+s=d$，则松弛增广块矩阵
$ mat(delim: "(", A, 0; C, I) $
的转置单射当且仅当 $A^T$ 单射，与 $C$ 是否降秩无关。故它把等式约束与松弛后的不等式约束统一为同一可微投影；当隐层激活可微时，多层感知机的欧氏实现关于参数与输入联合 Fréchet 可微。例如两行相同的相容方程使 $G^T$ 不单射，上述公式在原点处便不返回可行点，这说明满行秩假设不可省略。
]

== 一阶优化中的几何、误差与稳定性

设 $iota$ 为有限指标集，$e$ 为全一向量。单位单纯形及其平移缩放给出如下凸多面体。

#definition[单位单纯形与单纯球][
单位单纯形与以 $x$ 为中心、$d$ 为半径参数的单纯球分别为
$
Delta_iota = lr(\{ lambda in bb(R)^iota | forall i, 0 <= lambda_i and sum_i lambda_i = 1 \}),
$
$
Delta(x,d) = lr(\{ (x - d e) + abs(iota) d lambda | lambda in Delta_iota \}).
$
]

当 $d >= 0$ 时，$Delta(x,d)$ 可刻画为坐标和与 $x$ 相同且每个坐标不小于 $x_i-d$ 的向量全体；$Delta(x,0)=\{x\}$，且球随 $d$ 单调增大。两个非空单纯球的交仍为单纯球，单位单纯形与单纯球的交也有闭式表达；维数至少为二时，非负单纯球的中心和半径唯一确定。

#theorem[单纯球上的线性极小化][
设 $c_(i_0)=min_i c_i$。则顶点 $y_0=(x-d e)+abs(iota)d e_(i_0)$ 在 $Delta(x,d)$ 上极小化 $y |-> chevron.l c, y chevron.r$，且
$
min_(y in Delta(x,d)) chevron.l c, y chevron.r
= chevron.l c, x-d e chevron.r + abs(iota)d c_(i_0).
$
]
#proof[
线性泛函在凸多面体上的极小值只需在顶点比较。各顶点为 $(x-d e)+abs(iota)d e_i$，其值相差一个常数加上 $abs(iota)d c_i$，故最小坐标对应的顶点最优，代入即得最优值。
]

设 $A$ 对称正定。若非零方向族满足 $p_i^T A p_j=0$（$i!=j$），则称其为 $A$-共轭方向族。共轭方向法利用一维精确线搜索，沿共轭方向依次下降。

#theorem[共轭梯度法的有限终止][
设 $A$ 对称正定，维数为 $n$。从 $x_0$ 与 $r_0=A x_0-b$、$p_0=-r_0$ 出发，令
$
alpha_k=frac(norm(r_k)^2,p_k^T A p_k), quad
beta_k=frac(norm(r_(k+1))^2,norm(r_k)^2),
$
$
x_(k+1)=x_k+alpha_k p_k, quad
r_(k+1)=r_k+alpha_k A p_k, quad
p_(k+1)=-r_(k+1)+beta_k p_k.
$
只要 $r_k != 0$，方向非零且相互 $A$-共轭；至多 $n$ 步必有 $r_n=0$，从而 $x_n=A^(-1)b$。
]
#proof[
由 $r_k$ 与前 $k$ 个搜索方向正交以及 $p_k$ 的更新式，可归纳证明新方向与此前方向 $A$-共轭。正定性保证 $p_k^T A p_k>0$，故迭代不中断。若 $r_n$ 非零，则前 $n$ 个方向张成全空间而 $r_n$ 同时与它们正交，矛盾。
]

同一代数框架可推广为同时 $(M,N)$-共轭方向族，即不同方向同时关于 $M$ 与 $N$ 正交。当 $M$ 正定而 $N$ 对称时，存在可逆矩阵 $W$ 使
$
W^T M W=I, quad W^T N W=upright("diag")(mu_1,...,mu_n).
$
等价地，存在 $M$-标准正交且同时共轭的方向族；结论对矩阵束 $a M+b N$ 以及正则化增广 Gram 矩阵同样成立。

转向非精确梯度。设 $f$ 具有 $L$-二次光滑性，即 $f$ 可微且
$
f(y) <= f(x)+chevron.l g(x), y-x chevron.r + frac(L,2) norm(x-y)^2.
$
若梯度估计 $hat(g)$ 满足复合误差
$
norm(hat(g)(x)-g(x)) <= alpha norm(g(x))+delta,
quad 0<=alpha<1, quad delta>=0,
$
则非精确下降仍可定量控制。

#theorem[非精确梯度下降][
对任意 $h>=0$，
$
f(y-h hat(g)(y)) <= f(y)
- h lr(( frac(1-alpha,4(1+alpha)^2)-frac(L h,2) ))
norm(hat(g)(y))^2 + frac(h delta^2,1-alpha).
$
]
#proof[
在二次光滑上界中取 $x=y-h hat(g)(y)$。将误差分解为绝对部分与相对部分，并用正定内积的 Young 不等式，可得
$
chevron.l g(y), hat(g)(y) chevron.r
>= frac(1-alpha,4(1+alpha)^2) norm(hat(g)(y))^2 - frac(delta^2,1-alpha).
$
代入并整理即得所示不等式。取充分小的 $h>0$，二次项系数为正，函数值严格下降。
]

高斯平滑把非光滑目标替换为可微代理。对有限维实内积空间 $E$ 上的标准高斯向量 $epsilon$，定义
$
S_sigma h(mu)=integral_E h(mu+sigma epsilon) dif gamma(epsilon).
$

#theorem[高斯光滑的微分与偏差][
对 $sigma>0$ 与有界博雷尔函数 $h$，$S_sigma h$ 弗雷歇可微，且
$
nabla S_sigma h(mu)
= frac(1,sigma) integral_E h(mu+sigma epsilon) epsilon dif gamma(epsilon).
$
若 $h$ 有 $L$-Lipschitz 梯度 $g$，记 $d=dim E$，则 $nabla S_sigma h=S_sigma g$，且
$
norm(S_sigma g(mu)-g(mu))
<= frac(sigma L,2)(d+3)sqrt(d+3).
$
]
#proof[
对高斯测度分部积分，其得分函数为 $-epsilon$，边界项因 $h$ 有界而消失，便得到梯度公式。若 $h$ 有 Lipschitz 梯度，则平滑梯度等于 $S_sigma g$；再用二阶余项和标准高斯三阶矩估计即得偏差界。
]

两点差分 $((f(x+mu u)-f(x))/mu)u$ 的期望等于 $S_mu g(x)$；对称中心差分对映射的雅可比亦无偏，并有 $abs(mu)L sqrt(d)$ 型偏差界。结构化稀疏方面，坐标分块给出块 $l_(2,1)$ 范数和有序加权 $l_1$ 罚；按幅值降序、指标升序选取前 $K$ 项得到硬阈值 $cal(H)_K$。它是 $K$-稀疏向量中的最佳欧氏逼近，且对任意 $K$-稀疏 $x$ 与任意 $z$ 满足
$
norm(x-cal(H)_K(z)) <= phi norm(x-z), quad phi=frac(1+sqrt(5),2),
$
该常数在二维达到。

概率投影由 Kullback–Leibler 散度支配。对 $x in bb(R)_+^iota$ 与 $y in bb(R)_(++)^iota$，令
$
"KL"(x|y)=sum_i lr(( x_i log frac(x_i,y_i)-x_i+y_i )),
$
并约定 $0 log 0=0$。在仿射切片 $A z=b$ 的非负部分上极小化 $z |-> "KL"(z|x)$ 的正点称为投影。

#theorem[投影的勾股恒等式][
设 $x>0$。正点 $y$ 是 $x$ 到 $bb(R)_+^iota inter \{z | A z=b\}$ 的投影，当且仅当 $A y=b$ 且存在 $lambda$ 使
$
log frac(y_i,x_i)=sum_mu A_(mu i) lambda_mu
$
对所有 $i$ 成立。此时对任意满足 $z>=0$、$A z=b$ 的 $z$，有
$
"KL"(z|x)="KL"(z|y)+"KL"(y|x).
$
]
#proof[
三点恒等式给出
$
"KL"(z|x)="KL"(z|y)+"KL"(y|x)+sum_i (z_i-y_i)log frac(y_i,x_i).
$
由 $log(y_i/x_i)=(A^T lambda)_i$ 及 $A(z-y)=0$，末项为零，于是得到勾股恒等式。反之，由非负性与同一恒等式可知该条件是极小性的刻画。
]

最后，随机优化的泛化分析由留一法对称化展开：当损失关于参数 $L$-Lipschitz 时，期望泛化误差的绝对值不超过 $L$ 倍平均留一参数敏感性；有界损失情形结合事件分裂可得相应界。对 $beta$-光滑势函数，梯度步 $T_alpha(w)=w-alpha nabla f(w)$ 满足
$
norm(T_alpha(w)-T_alpha(w')) <= (1+alpha beta) norm(w-w'),
$
而凸性且 $alpha beta <= 2$ 时该步非扩张。稳定递推的展开、调和乘积界与命中重数恒等式共同给出步长阈值、预热时间分割以及有放回采样的平均命中估计。

== 一阶优化算法与二元优化

设 $E$ 为实赋范空间，$Q subset.eq E$ 为凸集。若 $f:Q -> bb(R)$ 凸且其导数 $f'$ 在 $Q$ 上 $L$-Lipschitz，则对任意 $x,y in Q$，
$ f(y) <= f(x) + f'(x) * (y-x) + frac(L, 2) * norm(y-x)^2. $
若对任意 $y,z in Q$ 有 $abs((g - f'(x))(y-z)) <= δ$，称 $g$ 为 $x$ 处的 $δ$-近似梯度。又若连续强凸函数 $d:Q -> bb(R)$ 在 $x_0 in Q$ 取最小值 $0$，则称 $d$ 为参数 $σ>0$ 的近端函数，并有
$ d(x) >= frac(σ, 2) * norm(x - x_0)^2. $

#definition[基本条件][
上述凸性、$L$-Lipschitz 梯度、$δ$-近似梯度与 $σ$-强凸近端函数，是以下近端模型与下降估计的基本假设。
]

记 $psi_(L,x,g)(y) = g(y-x) + frac(L, 2) * norm(y-x)^2$。若 $y in Q$ 在 $Q$ 上最小化该模型，则称 $y$ 为一个近似近端步。

#theorem[近似近端下降界][
若 $Q$ 非空紧，则 $psi_(L,x,g)$ 在 $Q$ 上有最小点。若 $y$ 是最小点，$x in Q$，且 $g$ 为 $x$ 处的 $δ$-近似梯度，则对任意 $z in Q$，
$ f(y) <= f(x) + psi_(L,x,g)(z) + δ, quad f(y) <= f(z) + frac(L, 2) * norm(z-x)^2 + 2 * δ. $
]

#proof[
由光滑下降不等式，把 $f'(x) * (y-x)$ 换成 $g(y-x)$ 只产生 $δ$ 的误差，再利用 $y$ 对二次模型的最小性即得第一式；对 $z$ 的光滑下降不等式与近似条件合并得第二式。存在性由紧集上连续函数的最小值定理给出。
]

离散高阶调优通过 $w = theta - frac(γ * β, N) * g(theta)$、$theta^+ = w - β * (w - ν)$ 与 $ν^+ = ν - frac(γ, N) * g(theta^+)$ 更新状态，投影变体保持在凸约束集内，临界点处 $(theta, theta)$ 为不动点。各向同性自适应矩估计的标量二阶矩始终非负，偏差校正后的分母严格为正，首步位移不超过步长。三区间阻尼记忆核的正部积分给出连续因果矩表示。

设 $V$ 有限。对系数 $c_S in R$ 定义伪布尔多项式
$ p_c(x) = sum_(S subset.eq V) c_S * product_(v in S) x_v, quad x in lr(\{0,1\})^V. $
称其可由二次无约束二元优化表示，若存在矩阵 $A$、向量 $b$ 与常数 $c_0$，使 $p_c(x) = sum_(u,v) A_(u v) * x_u * x_v + sum_v b_v * x_v + c_0$ 在全部二元向量上成立。

#theorem[多线性表示与二次表达障碍][
任意 $f:R^V -> R$ 在二元超立方体上有唯一多线性表示，其系数由布尔格反演给出。系数族 $c$ 可无辅助变量地二次表示，当且仅当所有满足 $abs(S)>2$ 的 $c_S$ 均为零。交替三立方泛函在任一二次多项式上恒为零，故三次项构成表达障碍。对三次交互 $α * x_u * x_v * x_t$，引入二元辅助变量 $w$ 及罚项 $x_u * x_v - 2 * x_u * w - 2 * x_v * w + 3 * w$，当 $abs(α) < M$ 时，加入 $M$ 倍罚项后的全局二元极小点恰满足 $w = x_u * x_v$，且保持原问题的全局最小值。
]

#proof[
唯一性由布尔格反演与二元向量上的幂等性 $x_v^k=x_v$ 得到；三次项不可二次化由交替三立方泛函的消失性推出。罚项在二元点上的取值为 $0,1,3$，仅当 $w=x_u * x_v$ 时为零，故 $abs(α)<M$ 使罚项主导约束偏离。
]

在实内积空间 $H$ 上，对 $lr(chevron.l s, y chevron.r) != 0$ 定义
$ V_(s,y)(v) = v - frac(lr(chevron.l s, v chevron.r), lr(chevron.l s, y chevron.r)) * y, quad V_(s,y)^*(w) = w - frac(lr(chevron.l y, w chevron.r), lr(chevron.l s, y chevron.r)) * s, $
并令 $A^+(v) = V_(s,y)^*(A(V_(s,y)(v))) + frac(lr(chevron.l s, v chevron.r), lr(chevron.l s, y chevron.r)) * s$。按最新曲率对递推即得有限记忆拟牛顿算子。

#theorem[有限记忆拟牛顿算子][
若 $lr(chevron.l s, y chevron.r) != 0$，则 $A^+(y) = s$；若 $A$ 对称严格正定且 $lr(chevron.l s, y chevron.r) > 0$，则 $A^+$ 仍对称严格正定。该递推算子的作用可由双循环递推精确计算；正曲率历史保持对称正定性、逆割线方程与容量上界 $μ$。在 $bb(R)^n$ 上经单位曲率归一化后，双循环每次至多作 $4 * μ * n$ 次标量乘法。
]

#proof[
$V_(s,y)(y)=0$ 直接给出逆割线方程；平方型分解
$ lr(chevron.l A^+(v), v chevron.r) = lr(chevron.l A(V_(s,y)(v)), V_(s,y)(v) chevron.r) + frac(lr(chevron.l s, v chevron.r)^2, lr(chevron.l s, y chevron.r)) $
给出正定性遗传。双循环只是按历史逆序展开该递推并回代，逐对计数即得复杂度。
]

记 $W_k = op("max")_(0 <= j <= op("min")(k,M)) f(x_(k-j))$。非单调 Armijo 条件为
$ f(x_k + α * d_k) <= W_k + γ * α * lr(chevron.l g_k, d_k chevron.r) + η_k, quad α > 0. $
对闭凸集 $U$ 上的光滑函数 $ell$ 与梯度 $g$，令投影梯度步 $T_γ(u) = Pi_U(u - γ * g(u))$、残差 $R_γ(u) = γ^(-1) * (u - T_γ(u))$ 以及约束前向--后向包络
$ phi_γ(u) = op("inf")_(v in U) lr(( ell(u) + chevron.l g(u), v-u chevron.r + frac(1, 2 * γ) * norm(v-u)^2 )). $

#theorem[非单调下降与近端平均收敛][
在 $f$ 连续可微、初始下水平集有界且 $sum_k η_k < infinity$ 时，非单调回溯必终止，$W_k$ 单调收敛并存在子列使 $norm(g_k) -> 0$。若 $ell$ 的梯度 $L$-Lipschitz 且 $γ * L < 1$，则
$ phi_γ(u) = ell(u) - frac(γ, 2) * norm(g(u))^2 + frac(1, 2 * γ) * op("dist")(u - γ * g(u), U)^2, $
沿 $T_γ$ 一步下降至少 $frac(γ * (1 - γ * L), 2) * norm(R_γ(u))^2$。以 $T_γ(u)$ 与快速步 $u+d$ 的凸组合作二进回溯，所得近端平均牛顿型迭代使包络单调、残差平方可和且所有聚点为驻点；未知 Lipschitz 常数时的二进倍增估计最终稳定。
]

#proof[
非单调条件把相邻窗口最大值之差与步长下降量相减，求和即得 $W_k$ 收敛与残差平方可和；包络的配平方公式说明其极小点正是投影梯度步，故每次接受步贡献可求和下降。聚点处残差为零，由临界点与变分不等式的等价性即得驻定性；自适应倍增估计与真实 Lipschitz 常数的比较给出一致上界。
]

若以单侧 $(ν,M)$-Hölder 条件
$ (f'(x)-f'(y))(x-y) <= M * N(x-y)^(1+ν) $
代替双侧 Lipschitz 条件，离散梯度下降仍有单步下降恒等式、总变差估计与相应收敛判据。

最后，对实矩阵 $A:bb(R)^n -> bb(R)^m$ 及 $s in bb(N)$，定义精确受限等距常数
$ δ_s(A) = op("inf") lr(\{ δ >= 0 | (1-δ) * norm(v)_2^2 <= norm(A * v)_2^2 <= (1+δ) * norm(v)_2^2 and abs(op("supp")(v)) <= s \}). $

#theorem[受限等距与阈值误差][
$δ_s(A)$ 是非负可达的最小受限等距常数，随 $s$ 单调，且当 $s=0$ 或 $A$ 的列正交时为零。若 $abs(Ω union op("supp")(v)) <= t$，则
$ norm(((I - A^T * A) * v)_Ω)_2 <= δ_t(A) * norm(v)_2; $
若 $abs(Ω) <= t$，则 $norm((A^T * u)_Ω)_2 <= sqrt(1+δ_t(A)) * norm(u)_2$。若 $A$ 满足阶数 $k$ 与 $2 * k$、常数小于 $1$ 的受限等距条件，则硬阈值满足黄金比不等式，最优 $k$-阈值、超单纯形松弛及支撑受限最小二乘均给出常数误差界。对增广矩阵 $lr([I_m | m^(-1/2) * bold(1)_m])$，有 $δ_2(A) = m^(-1/2)$。
]

#proof[
对每个至多 $s$ 元支撑的 Gram 矩阵取最大特征偏差，有限支撑与球面紧性给出下确界可达及单调性；支撑并集估计来自 $(I-A^T * A) * v$ 的坐标限制，阈值误差由支撑内、支撑外两项分解并用受限等距控制。增广矩阵的匹配下界由向量 $e_0-e_m$ 给出。
]

== 一阶邻近方法、分裂算法与混合模型

设 $H$ 为实 Hilbert 空间。取值于 $bb(R) union {infinity}$ 的函数称为真闭凸的，如果它不恒取 $infinity$、定义域非空且下半连续。

#definition[邻近算子与 Moreau 包络][
设 $f:H -> bb(R) union {infinity}$ 为真闭凸函数。对 $lambda > 0$，定义
$ "prox"_(lambda f)(x) = op("argmin")_z lr( f(z) + 1/(2 lambda) norm(z - x)^2 ), quad e_lambda f(x) = min_z lr( f(z) + 1/(2 lambda) norm(z - x)^2 ). $
前者称为 $f$ 的邻近算子，后者称为 Moreau 包络。
]

#theorem[邻近算子的基本性质][
对任意 $x in H$，上述极小化存在唯一全局极小元，且
$ p = "prox"_(lambda f)(x) quad <==> quad lambda^(-1) (x - p) in ∂ f(p). $
邻近算子为坚定非扩张的，从而为 $1$-Lipschitz 且 $1/2$-平均；其不动点恰为 $f$ 的全局极小点。Moreau 分解与包络恒等式为
$ x = "prox"_(lambda f)(x) + lambda dot "prox"_(lambda^(-1) f^*)(lambda^(-1) bullet x), $
$ e_lambda f(x) + e_(lambda^(-1)) f^*(lambda^(-1) bullet x) = norm(x)^2/(2 lambda). $
进一步，$e_lambda f$ 连续可微，梯度为 $lambda^(-1)(x - "prox"_(lambda f)x)$，且该梯度为 $lambda^(-1)$-Lipschitz。对 $ell_1$ 范数，邻近算子化为逐坐标软阈值；对闭凸集的示性函数，它化为最近点投影，包络等于到该集合距离平方除以 $2 lambda$。
]

流形上的一阶下降由度量决定。设 $f:M -> N$ 为光滑流形间的浸入，$F=bar(F) compose f$，并在 $M$ 上取拉回度量 $g_M=f^*g_N$。沿负 Riemann 梯度的单位约束最速下降方向为 $-\|upright{"grad"}_{g_M}F(x)\|^{-1}upright{"grad"}_{g_M}F(x)$，其共轭条件为 Riesz 对偶。若 $f$ 在 $x$ 处微分单射，则
$ d f_x lr( "grad"_(g_M) F(x) ) = P_("im" d f_x) lr( "grad"_(g_N) bar(F)(f(x)) ), $
其中 $P_("im" d f_x)$ 是到切像的正交投影；若 $d f_x$ 满射，则恢复环境负梯度。坐标情形下，雅可比 $J$ 与正定环境度量 $G_Y$ 给出拉回矩阵 $J^T G_Y J$；秩亏时取法方程
$ J^T G_Y J dot d x = -J^T g $
的最小范数解，其推前仍为相应 $G_Y$-正交投影。对 Hessian 的正则化 $H+epsilon I$，只要 $epsilon$ 大于负的最小特征值，所得矩阵即为正定。

设 $f,g$ 为真闭凸函数，步长 $t>0$。Douglas–Rachford 算子与 Davis–Yin 算子分别定义如下：
$ T_("DRS") z = z + "prox"_(t g)(2 "prox"_(t f) z - z) - "prox"_(t f) z, $
$ T_("DYS") z = z - "prox"_(t f) z + "prox"_(t g)(2 "prox"_(t f) z - z - t "grad" h("prox"_(t f) z)). $
对线性算子 $K$，分别以 $M(x,y)=(tau^(-1) x - K^† y, -K x + sigma^(-1)y)$ 及相应预解式定义 Condat–Vũ 型原始–对偶迭代。

#theorem[分裂算子的平均性与收敛性][
若 $f,g$ 真闭凸，则 $T_("DRS")$ 坚定非扩张且为 $1/2$-平均；其不动点 $z$ 的影子点 $p="prox"_(t f)z$ 全局极小化 $f+g$。若 $h$ 为凸函数且其梯度 $L$-Lipschitz、$0<t<2/L$，则 $T_("DYS")$ 为 $2/(4-t L)$-平均，且其不动点的影子点全局极小化 $f+g+h$。对 Condat–Vũ 迭代，在 $L/2<s:=sigma^(-1)-tau\|K\|^2$ 时，其关于度量 $M$ 为 $2s/(4s-L)$-平均，并满足向任意不动点的单步 Fejér 下降与 $O((k+1)^(-1/2))$ 残差衰减；有限维下任一有不动点的轨道强收敛到鞍点。带可和扰动的 Krasnoselskii–Mann 迭代在 Hilbert 空间中弱收敛，在有限维空间中强收敛，误差可和的假设不可任意减弱。
]

对两分块问题 $min f(x)+g(y)$，约束为 $A x+B y=c$，其增广拉格朗日量为
$ cal(L)_beta (x,y;z) = f(x)+g(y) - lr(chevron.l z, A x+B y-c chevron.r) + beta/2 norm(A x+B y-c)^2. $
半邻近算法在 $x$、$y$ 子问题中分别加二次项 $1/2 lr(chevron.l x-x^-, S(x-x^-) chevron.r)$、$1/2 lr(chevron.l y-y^-, T(y-y^-) chevron.r)$，再以 $z^+ = z-tau beta(A x^+ + B y^+ - c)$ 更新乘子。

#theorem[半邻近 ADMM 的全局收敛][
KKT 条件为 $A x^*+B y^*=c$、$A^† z^* in ∂ f(x^*)$、$B^† z^* in ∂ g(y^*)$。在适当闭凸性下，一步算法的不动点恰为 KKT 三元组。若 $S,T$ 半正定、$0<tau<(1+sqrt(5))/2$ 且存在 KKT 点，则相应 Lyapunov 能量沿迭代单调下降，相邻增量与原始残差趋零，迭代全局收敛到 KKT 点。此界是尖锐的：$tau$ 超过黄金分割比，或 $S$ 失去半正定性而仅保持 $S+beta A^† A$ 正定，均可能出现不收敛。
]

对凸 $M$-Lipschitz 函数 $F$ 的邻近束法，使用凸模型 $F_k <= F$、近端步
$ z_(k+1) in op("argmin")_v lr( F_k(v) + 1/(2t) norm(v-y_k)^2 ) $
以及充分下降条件；近似次微分和规则和复合线性化模型的单预解式归约给出所需变分工具。

#theorem[邻近束法的全局复杂度][
若凸 $M$-Lipschitz 函数 $F$ 在非空集合 $C$ 上达到最小值 $F^*$，且 $D$ 控制初始中心到 $C$ 的距离，则任意一般邻近束序列满足 $F(y_k) "downarrow" F^*$；对任意 $epsilon>0$，存在 $k=O(M^2 D^4/(beta(1-beta)t epsilon^3))$ 使 $F(y_k)-F^* <= epsilon$。对小容差 $t epsilon <= D^2$，可得显式的 $O(epsilon^(-3))$ 非渐近界；固定问题参数时，这给出统一的 $C epsilon^(-3)$ 型上界。
]

最后考虑有限类型 $iota$ 上的概率单纯形与加权混合似然
$ L(p)=sum_i w_i log lr( sum_j K_(i j) p_j ). $
在有效正响应区域上 $L$ 为凹函数。定义坐标乘子
$ psi_j(p)=lr( sum_i w_i )^(-1) sum_i w_i frac(K_(i j), sum_k K_(i k) p_k). $
第一阶 KKT 条件为 $psi_j(p)<=1$ 且 $p_j>0 => psi_j(p)=1$；欧拉恒等式 $sum_j p_j psi_j(p)=1$ 表明该条件与单纯形变分不等式及全局极大性等价。

#theorem[混合似然的全局极大与乘法迭代][
似然的上水平集紧致，故 KKT 极大点存在；若线性响应 $p|->(sum_j K_(i j)p_j)_i$ 在零和子空间上按权 $w$ 单射，则极大点唯一。乘法更新 $p_j^+=p_j psi_j(p)$ 保持单纯形及有效正响应区域，并在非不动点严格增大 $L$；定量 Pinsker 步长估计给出其增量的平方下界，在加权单射下迭代从任意有效正初值全局收敛到唯一 KKT 点。纯乘法迭代可能困于边界零点，而交替使用逃离边界的投影上升步与乘法步，可从任意边界面全局收敛。极小例子显示这些阈值不能再改进：$tau=(1+sqrt(5))/2$ 处半邻近 ADMM 可失败，Condat–Vũ 的步长阈值及单纯形边界陷阱均实际出现。
]

== 一阶优化中的球面平滑、加权投影与零链

设 $H$ 为实希尔伯特空间。对 $L >= 0$，若 $f : H -> bb(R)$ 处处 Fréchet 可微且
$ norm(nabla f(x)-nabla f(y)) <= L norm(x-y), quad x,y in H, $
则称 $f$ 为 $L$-梯度光滑。对 $mu != 0$ 与方向 $u$，定义对称两点差分
$ D_mu f(x;u) = frac(f(x+mu u)-f(x-mu u), 2mu), $
并令
$ f_mu(x) = integral_(B_1) f(x+mu v) dif v $
为球面平滑，其中积分关于单位闭球上的均匀概率测度，且 $mu=0$ 时 $f_0=f$。

#theorem[球面平滑的偏差与矩][
若 $f$ 为 $L$-梯度光滑，则 $f$ 满足二次 Taylor 界
$ abs(lr((f(y)-f(x)-chevron.l nabla f(x), y-x chevron.r))) <= frac(L,2) norm(y-x)^2, $
以及下降引理
$ f(y) <= f(x)+chevron.l nabla f(x), y-x chevron.r + frac(L,2) norm(y-x)^2. $
若 $f_* <= f$ 处处成立，则 $norm(nabla f(x))^2 <= 2L(f(x)-f_*)$。对 $mu >= 0$，$f_mu$ 仍为 $L$-梯度光滑，且
$ abs(lr((f_mu(x)-f(x)))) <= frac(L,2) mu^2, quad norm(nabla f_mu(x)-nabla f(x)) <= L mu. $
两点差分满足
$ abs(lr((D_mu f(x;u)-chevron.l nabla f(x), u chevron.r))) <= frac(L,2) abs(mu) norm(u)^2. $
在 $d$ 维空间，球面测度有各向同性二阶矩
$ integral_(S^(d-1)) lr((chevron.l z,u chevron.r))^2 dif u = frac(norm(z)^2,d), $
且单点球面梯度恒等式将 $nabla f_mu(x)$ 表为球面上 $f(x+mu u)$ 的加权方向平均。
]
#proof[
二次 Taylor 界由沿线段积分一阶余项得到，下降引理随之而来；在极小点比较即得自界梯度不等式。对 $f_mu$ 在积分号下求导并利用单位球上的散度定理，得到单点球面梯度恒等式与偏差估计；各向同性二阶矩由旋转不变性推出。两点差分的估计由 $f(x+mu v)$ 在 $v$ 与 $-v$ 处相加后一次项相消得到。
]

在欧氏空间 $bb(R)^d$ 上，对称矩阵 $A$ 给出加权内积 $chevron.l x,y chevron.r_A = chevron.l x, A y chevron.r$ 与加权平方范数 $norm(x)_A^2 = chevron.l x,A x chevron.r$。当 $A$ 正定且 $C$ 非空闭凸时，记 $Pi_C^A(u)$ 为函数 $x -> norm(u-x)_A^2$ 在 $C$ 上的唯一极小点；半正定情形以 Tikhonov 极限
$ Pi_C^A(u) = lim_(n -> infinity) Pi_C^(A+(n+1)^(-1) I)(u) $
规定。在 $H$ 中，对 $u in H$ 与 $alpha,xi in bb(R)$，令
$ cal(H)_(u,alpha) = lr(\{ x in H | lr((chevron.l u,x chevron.r)) = alpha \}), quad cal(S)_(u,alpha,xi) = lr(\{ x in H | abs(lr((chevron.l u,x chevron.r - alpha))) <= xi \}). $
前者称为超平面，后者称为闭条纹；记 $Pi_S$ 为到 $cal(S)_(u,alpha,xi)$ 的度量投影。有限条纹交取相应投影，非负象限上的投影为逐坐标取正部。

#theorem[投影的变分刻画][
正定情形下，$w=Pi_C^A(u)$ 当且仅当 $w in C$ 且
$ chevron.l u-w, y-w chevron.r_A <= 0, quad y in C, $
并且满足加权 Pythagoras 不等式
$ norm(Pi_C^A(u)-y)_A^2 + norm(u-Pi_C^A(u))_A^2 <= norm(u-y)_A^2. $
对 $y in C$，预条件步 $x^+ = Pi_C^A(x-alpha A^(-1) g)$ 满足相应的一步内积估计。半正定情形由上述极限给出，保持固定可行点与加权极小性。当 $u != 0$ 且 $xi >= 0$ 时，条纹投影满足同样的变分不等式与 Pythagoras 不等式；其中 $t^+$ 表示 $t$ 的正部，并有闭式公式
$ Pi_S(x) = x - frac(lr((chevron.l u,x chevron.r - alpha - xi))^+ - lr((alpha - xi - chevron.l u,x chevron.r))^+, norm(u)^2) u, $
以及
$ norm(Pi_S(x)-x) = frac(lr((abs(lr((chevron.l u,x chevron.r - alpha))) - xi))^+, norm(u)). $
有限条纹交的投影仍满足该不等式；若交非空，则投影差属于各条纹法向量张成的有限维子空间。非负象限投影与逐坐标正部一致。
]
#proof[
通过 $A$ 的对称平方根将加权几何化为标准欧氏几何，变分不等式与 Pythagoras 不等式随即成立；令正则化参数趋于零，由唯一性与连续性得到半正定情形。条纹投影沿法向量作一维截断，即得正部公式与距离公式；有限交的法锥包含于法向量张成的子空间，故投影差落在该子空间内。
]

对 $x in bb(R)^T$ 与 $alpha >= 0$，令坐标进度 $op("prog")_alpha(x)$ 为最大下标 $i$ 使 $abs(x_i) > alpha$，无此坐标时取 $0$。若映射 $G$ 满足
$ op("prog")_0(G x) <= op("prog")_0(x)+1, $
则称其为零链；随机情形按给定测度以概率 $p$ 满足同样条件时称为概率 $p$ 零链。取
$ Psi(t) = cases(0 & t <= 1/2, exp(1-(2t-1)^(-2)) & t > 1/2), quad Phi'(t)=exp((1-t^2)/2), $
并定义非凸链目标
$ F_T(x) = sum_(i=1)^T lr((Psi(-x_(i-1)) Phi(-x_i) - Psi(x_(i-1)) Phi(x_i))), quad x_0=1. $
其初值间隙为 $12$，梯度 Lipschitz 常数为 $152$，坐标梯度上界为 $23$。取 $[1/4,1/2]$ 上的积分凸起光滑截断 $Gamma$，其一阶导数介于 $0$ 与 $6$ 之间，二阶导数绝对值不超过 $128$。令
$ S_i(x) = sqrt(sum_(j >= i) Gamma(abs(x_j))^2), quad Theta_i(x)=Gamma(1-S_i(x)), $
并令 $h_T(x)$ 的第 $i$ 个坐标为 $nabla_i F_T(x) Theta_i(x)$。对 Bernoulli 变量 $z$（参数 $p$），令
$ g_T(x,z) = nabla F_T(x) + (z/p - 1) h_T(x), quad 0 < p <= 1. $
又记 $kappa_d$ 为单位球面上单个坐标的绝对一阶矩，并定义比较预言机
$ C_delta(x,u) = frac(d, delta) op("sgn")(f_1(x+delta u)-f_2(x)) u. $

#theorem[零链困难实例与比较预言机][
$F_T$ 具有显式梯度与 Hessian 行表示，并满足确定性与概率零链条件。上述截断可取为积分凸起截断，其平滑估计 $g_T$ 对每个 $x$ 平方可积，并在 $p>0$ 时是概率 $p$ 零链，具有方差常数 $23$ 与均方光滑常数 $328$。对各维数，$kappa_d <= 1$，且当 $d>0$ 时
$ frac(1,d) <= kappa_d <= 1, quad integral_(S^(d-1)) abs(lr((chevron.l z,u chevron.r))) dif u = kappa_d norm(z). $
当 $u$ 在单位球面上时，$norm(C_delta(x,u)) = frac(d, abs(delta))$；若 $f_1$ 为 $L$-梯度光滑，则 $C_delta$ 与 $nabla f_1$ 的内积期望有由 $L$、$delta$ 及梯度失配控制的下界，从而给出沿随机方向的期望下降对齐。此外，一致 Hessian 有界时，期望的梯度与函数值积分可交换。
]
#proof[
链环函数在 $1/2$ 两侧光滑拼接，其导数界给出梯度 Lipschitz 与坐标梯度估计；截断门只在越过当前坐标进度时激活，故一次迭代至多推进一个坐标。Bernoulli 因子的均值为零，直接展开二阶矩即得方差与均方光滑常数。比较预言机的符号项投射到随机单位方向；由旋转不变性，线性观测量的绝对一阶矩只依赖 $kappa_d$，再结合梯度 Lipschitz 估计即得期望下降对齐。一致 Hessian 界下的积分交换由控制收敛与梯度期望的可测性得到。
]

== 分式规划的参数化残差、对偶变换与割平面

设 $S$ 为可行集，$f,g:S->bb(R)$ 且 $g>0$。定义比值 $R(x)=f(x)/g(x)$，参数残差与值函数
$ F(q,x)=f(x)-q g(x), quad Phi(q)=op("sup")_(x in S) F(q,x). $
对有限指标集 $I$ 及正分母 $g_i$，令
$ phi(x)=op("min")_(i in I) frac(f_i(x),g_i(x)), quad r(lambda,x)=op("min")_(i in I) lr(f_i(x)-lambda g_i(x)), quad Psi(lambda)=op("sup")_(x in S) r(lambda,x). $
这些对象把单比值与多比值分式规划统一起来。

#theorem[Dinkelbach 最优性与收敛][
若 $x_"opt" in S$ 最大化 $R$ 且 $q_"opt"=R(x_"opt")$，则 $Phi(q_"opt")=F(q_"opt",x_"opt")=0$；反之，$x_"opt"$ 最大化 $R$ 当且仅当它最大化 $F(q_"opt",x)$。广义情形有 $x_"opt"$ 最大化 $phi$ 当且仅当 $Psi(phi(x_"opt"))=0$。若 $0<m<=g_i<=M$（$i in I$），则 $Psi$ 严格反单调且利普希茨常数为 $M$；取 $x_(k+1)$ 最大化 $r(lambda_k,x)$ 并令 $lambda_(k+1)=phi(x_(k+1))$，则
$ 0 <= lambda_"opt" - lambda_(k+1) <= lr(1 - frac(m,M)) thin (lambda_"opt" - lambda_k), $
从而 $lambda_k -> lambda_"opt"$。单比值情形相应有
$ 0 <= q_"opt" - q_k <= lr(1 - frac(g(x_"opt"),M))^k thin (q_"opt" - q_0). $
]

#proof[
将比较 $R(x)>=q$ 改写为 $F(q,x)>=0$，即得最优性判据。迭代中，$x_(k+1)$ 使 $F(q_k,x)$ 取最大，故 $F(q_k,x_(k+1))>=F(q_k,x_k)$，除以 $g(x_(k+1))$ 得 $q_(k+1)>=q_k$。再用 $g(x_"opt")<=M$ 估计残差，即得几何误差界。
]

#theorem[二次变换与对数对偶][
对 $a>=0$、$b>0$，二次变换
$ Q_(a,b)(y)=2 y sqrt(a)-b y^2 = frac(a,b)-b lr(y-frac(sqrt(a),b))^2 <= frac(a,b) $
在 $y=sqrt(a)/b$ 处唯一取等。复形式 $2 op("Re") lr(overline(beta) a)-B norm(beta)^2$ 在 $beta=a/B$ 处达到 $norm(a)^2/B$。因此有限个正分母比值之和可由辅助变量解耦，联合极大化与原比值极大化等价。对数形式
$ Lambda(a,b,gamma)=op("log") lr(1+gamma)-gamma+frac((1+gamma)a,a+b) <= op("log") lr(1+frac(a,b)) $
对 $gamma>-1$ 成立，并在 $gamma=a/b$ 处取等；与二次变换复合即得对数比值和的联合代理。沿块坐标更新辅助变量时目标单调不减，任意聚点满足比值条件与一阶驻点条件。
]

#theorem[Charnes–Cooper 变换][
设 $c,d:E->bb(R)$ 线性，目标为 $R(x)=(c(x)+alpha)/(d(x)+beta)$，可行集由 $x in K$、$A_i(x)<=b_i$ 及 $d(x)+beta>0$ 给出。映射
$ T(x)=lr((frac(x,d(x)+beta), frac(1,d(x)+beta))) $
与把 $(y,t)$ 送到 $y/t$ 的逆映射，在前述可行集与区域 $y in K$、$t>0$、$A_i(y)<=t b_i$、$d(y)+beta t=1$ 之间建立双射，并把原目标化为线性函数 $c(y)+alpha t$。若 $K$ 对正数乘法封闭，两者最优值相等。允许 $t>=0$ 即得齐次化可行集；其闭包由 $t=0$ 的射线控制，在凸性与闭性假设下保持下确界。
]

#theorem[双曲割平面与旋转二阶锥][
对 $a,b in bb(R)$ 及 $zeta,beta>=0$、$zeta beta>=1$，有
$ a b <= frac(1,2) lr(zeta a^2+beta b^2). $
当 $a,b>0$ 时，等号仅在 $(zeta,beta)=(b/a,a/b)$ 取得。该上界经交替极小化给出比值和目标值的单调下降；若一步无严格下降，则各分量的乘积与更新乘子均不变。以正参考点 $(zeta_0,beta_0)$ 生成的割
$ H(zeta,beta)=2-beta sqrt(frac(zeta_0,beta_0))-zeta sqrt(frac(beta_0,zeta_0)) $
在 $zeta,beta>=0$ 且 $zeta beta>=1$ 上非正，等号仅在径向投影 $(zeta_0,beta_0)/sqrt(zeta_0 beta_0)$ 处成立。不断加入被违反的割得到凸外逼近，其全体正参考割的交恰为 $lr(\{ zeta>=0 and beta>=0 | zeta beta>=1 \})$。该区域与 $u^2<=t$ 均可由旋转二阶锥表示；有限维 Lorentz 锥由 $sqrt(sum_j x_j^2)<=x_0$ 刻画。
]

#example[单变量商、混合生产率与广义瑞利商][
在 $x>=0$ 上取非负凹函数 $f$ 与正仿射函数 $a x+b$（$a,b>0$），则 $f/(a x+b)$ 拟凹。若 $f'$ 严格反单调且端点导数符号相反，则唯一驻点为全局最优；在闭区间上最优解是驻点向该区间的投影，导数符号二分法每步将包围区间长度减半。对反单调边际权重，离散混合生产率的最优前缀由交叉条件刻画；连续版本由驻点方程
$ f(p)=frac(integral_0^p f(x) dif x + W, p+m) $
给出，严格反单调时唯一。

有限维复空间中的广义瑞利商亦有闭式解：若 $A$ 自伴正定、$w=A^(-1)zeta$，则
$ frac(abs(B(g))^2, C(g)) <= op("Re") B(w), $
其中 $B(g)=chevron.l g, zeta chevron.r$、$C(g)=chevron.l g, A g chevron.r$，等号在单位方向 $w/norm(w)$ 处取得。把 $A$ 视为干扰加噪声协方差与其秩一扰动之和，应用 Sherman–Morrison 公式可知整体协方差方程的解与该解成比例，归一化后给出同一单位波束形成器。
]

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

== 机制设计、均衡与合作博弈

设玩家集为 $I$，结果集为 $A$，参与者 $i$ 的估值为 $v_i:A -> bb(R)$，报告为 $b_i$。

#definition[拟线性机制与 VCG][
直接机制由配置规则 $f:A^I -> A$ 与支付规则 $p_i:A^I -> bb(R)$ 组成，参与者 $i$ 的拟线性效用为
$ u_i(b)=v_i(f(b))-p_i(b). $
若在估值域 $product_(i in I)V_i$ 上，对任意报告 $b$ 与任意 $b'_i in V_i$ 均有 $u_i(v_i,b_(-i)) >= u_i(b'_i,b_(-i))$，则称机制策略相容。若 $f$ 最大化功利福利 $sum_i b_i(a)$，且
$ p_i(b)=h_i(b_(-i))-sum_(j != i)b_j(f(b)), $
其中 $h_i$ 不依赖 $b_i$，则称其为 VCG 机制；取 $h_i(b_(-i))=max_(a in A)sum_(j != i)b_j(a)$ 得到 Clarke 枢纽支付。
]

#theorem[Groves–Clarke 定理][
任一 VCG 机制在其估值域上策略相容；在全体估值上，福利最大化配置配合 Clarke 支付策略相容，且 Clarke 支付恒非负。若所有可行估值逐点非负，则 Clarke 机制满足事后个人理性。非负性条件不可去掉；当 $abs(I) >= 2$、$abs(A) >= 2$ 时，福利最大化配置配合零支付不再策略相容。
]

#proof[
关键是 $h_i$ 只依赖对手报告，比较真实报告与谎报时它相消。若真实报告得到 $a$，谎报得到 $a'$，则策略相容等价于
$ v_i(a)+sum_(j != i)b_j(a) >= v_i(a')+sum_(j != i)b_j(a'), $
这正是 $a$ 在真实报告下最大化社会福利。非负性由 $f(b)$ 是枢纽最大值中的可选结果得到；个人理性则由福利最大化与 $v_i >= 0$ 推出。
]

单物品密封拍卖是其特例：最高报价者获胜并按第二高报价支付，真实出价弱占优；Clarke 支付在嵌入的单物品报价上化为第二价格。若支付恒为零，则至少两名竞拍者时最高报价拍卖不策略相容。

对两侧严格偏好的一对一匹配，若双方都比现有配对更偏好彼此，则称该对阻断；无阻断对的匹配称为稳定匹配。不完全或带并列偏好时相应的弱阻断概念导致超稳定匹配。

#theorem[Gale–Shapley 稳定性与乡村医院][
有限严格偏好匹配市场总有稳定匹配。用户提议的延迟接受给出稳定且对用户最优的匹配，另一侧提议给出对称的臂最优匹配。所有稳定匹配中被匹配的用户集合相同；当 $abs(U) <= abs(A)$ 时每位用户均被匹配。超稳定匹配恰为所有相容严格化下稳定匹配的交集。
]

在实内积空间中，对非空完备凸集 $K$，投影 $P_K(z)$ 由 $p in K$ 及 $chevron.l z-p, y-p chevron.r <= 0$ 对一切 $y in K$ 成立唯一刻画。称 $x in K$ 解 $ "VI"(K,G)$，若 $chevron.l G x, y-x chevron.r >= 0$ 对一切 $y in K$ 成立。

#theorem[变分不等式与纳什均衡的存在性][
有限维中，若 $K$ 非空紧凸且 $G$ 连续，则 $"VI"(K,G)$ 有解；若 $K$ 完备凸且 $G$ 强单调并 Lipschitz，则解唯一。严格单调性保证至多一解，紧性给出解集紧。有限玩家的紧凸策略集上，收益对自身策略连续且拟凹时存在纯纳什均衡；有限博弈的混合延拓存在混合纳什均衡，任一混合方案是混合纳什均衡当且仅当没有有利的纯策略偏离。任一混合纳什的乘积分布都是相关均衡，有限博弈必有相关均衡。
]

若参数算子一致 $alpha$-强单调，则参数解 $y^*(x)$ 满足 Dafermos 估计
$ norm(y^*(x)-y^*(x')) <= norm(G_x(y^*(x'))-G_(x')(y^*(x')))/alpha, $
故参数依赖 Lipschitz 时解亦 Lipschitz。超模博弈中的单边报酬递增与子格约束给出最优反应的单调性；紧方盒上存在最小与最大纯纳什均衡，从底角作最优反应迭代可单调收敛。存在势函数且单边收益差等于势差时，势的全局最大者为纯纳什均衡，有限改进路径必终止。

设 $n=abs(I)$，合作博弈 $v$ 定义在有限联盟上。玩家 $i$ 的 Shapley 值为
$ phi_i(v)=sum_(S subset.eq I without \{i\}) (abs(S)!(n-abs(S)-1)!/n!)(v(S union \{i\})-v(S)). $
它等于所有到达次序下边际贡献的均匀平均。

#theorem[Shapley 公理与核心][
上述 Shapley 值由效率、对称性、零玩家性与可加性唯一刻画。若 $v$ 标准化且超模，则 $phi(v)$ 属于其核心；此包含关系对一般超可加博弈不成立：三人手套博弈的核心非空，而其 Shapley 值 $(2/3,1/6,1/6)$ 落在核心之外。
]

简单博弈的 Shapley–Shubik 指数即其获胜特征函数的 Shapley 值，也等于随机到达次序中成为关键玩家的概率；最小获胜联盟、对偶与 Isbell 可欲序给出 Public Good、Deegan–Packel 等权力指数。成本博弈沿某排序的前缀边际成本不降时称为排列凸，其边际成本向量属于成本核心；根植最小成本生成树博弈满足此条件，故核心非空。

在人口博弈中，复制子场 $p_i(f_i(p)-sum_j p_j f_j(p))$ 保持单纯形上的总质量守恒；对称零纳什均衡必为静止点，内点静止点亦为纳什均衡，投影动态同样满足纳什静止性。有限种群的 Fermi 过程中，严格风险占优在种群足够大时提高固定概率。正则化矩阵博弈在强凸罚下具有唯一鞍点，其极小极大值可微；熵罚在单纯形上关于 $l^1$ 范数一强凸。光滑零和博弈则通过块 Jacobian 的负半定性给出局部纳什均衡的二阶条件。

== 康多塞域、演化动力学与图形博弈

固定备选集 $alpha$。严格线性序对反序、限制、删除和双射搬运封闭；有限时与枚举 $"Fin" n tilde.eq alpha$ 一一对应，总数为 $abs(alpha)!$。

#definition[康多塞域][
对三元组 $lr(\{a,b,c\})$ 与序族 $D$，若存在 $x$ 和名次 $k$，使 $D$ 中每个序里 $x$ 都不居第 $k$ 位，则称 $D$ 满足关于 $(x,k)$ 的 never 条件；若每个不同三元组都至少满足一个 never 条件，称 $D$ 满足值限制。有限奇数选民集上的剖面取值于 $D$；若过半选民在各自序中把 $x$ 排在 $y$ 前，则称 $x$ 严格多数优于 $y$。若此关系对所有奇数选民剖面都传递，则称 $D$ 为康多塞域。
]

#theorem[Sen值限制定理][
$D$ 是康多塞域，当且仅当每个不同三元组都满足至少一个 never 条件。
]

#proof[
关键想法是把传递性的失效化为三元多数循环。逐一检查三元组上的六种严格序，恰有四种避免循环，而它们都等价于阻止某元素占据某个固定名次。多数循环必含三元循环，故条件充分且必要。
]

于是三元集上的每个 never 域有四个序且为康多塞域，任意康多塞域限制到三元至多得到四个序；康多塞域对子集限制与单点删除封闭。

#definition[风险支配与固定概率][
设 $A$ 为对称两人矩阵。称 $s_1$ 风险支配 $s_2$，若
$ A_(s_1 s_1)+A_(s_1 s_2)>A_(s_2 s_1)+A_(s_2 s_2) . $
令 $p_beta(u,v)=(1+exp(-beta(v-u)))^(-1)$ 为 Fermi 模仿概率。规模 $N$ 的充分混合种群含 $k$ 个 $s_A$ 个体时，其期望支付为
$ Pi_A(k)=frac((k-1)A_(A A)+(N-k)A_(A B),N-1) . $
记 $rho_(s_B,s_A)$ 为单个 $s_A$ 突变者在 $s_B$ 居民中最终固定的概率。
]

Fermi 概率满足互补对称与中性值 $1/2$；风险支配非对称、非自反，由严格支配推出，并在正仿射变换 $A_(i j) mapsto c A_(i j)+d$（$c>0$）下不变。

#theorem[固定概率比较][
对 $2<=N$ 与 $0<beta$，有 $rho_(s_B,s_A)>rho_(s_A,s_B)$ 当且仅当
$ (N-2)A_(A A)+N A_(A B)>N A_(B A)+(N-2)A_(B B) . $
特别地，若 $s_A$ 风险支配 $s_B$，则充分大 $N$ 时成立；中性选择 $beta=0$ 时 $rho_(s_B,s_A)=1/N$。
]

#proof[
固定概率的相邻比公式把比较化为指数和。取对数后，主项正是两行支付和之差，余项随 $N$ 为高阶小量。中性时每一步无偏，直接给出 $1/N$。
]

模仿动力学中，每个个体均匀选取不同伙伴，以概率 $rho$ 见好就学，以 $rho eta$ 均匀探索，否则保持，所有个体同步更新。该核在 $rho>0,eta>0$ 时一步全支撑且多步遍历；$eta=0$ 时单态吸收，正噪声可逃逸单态；正仿射支付变换不改变该核。

博弈形式是映射 $g: product_(i in iota) X_i -> Omega$。给定偏好，任何单方偏离都不能改善的策略剖面称为偏好纳什均衡；对每个实支付都有纯纳什均衡则称纳什可解。合并结果保持纳什均衡与纳什可解性；有限结果时，严格线性偏好下的可解性等价于实支付可解性。两人形式称为紧的，若对每个 $A subset.eq Omega$，要么玩家1能强制结果落入 $A$，要么玩家2能强制结果不落入 $A$。

确定性图形博弈由位置有向图、玩家集、初始位置及控制者划分给出；有限时路径最终进入唯一非瞬态强连通分量，由此得到正常形，其结果为这些分量。两人时对任意结果集，一方能强制进入而另一方强制避开。

#theorem[紧性与Gurvich等价][
有限非空两人博弈形式的紧性、纯零和鞍点可解性与纳什可解性三者等价。有限两人确定性图形博弈的正常形是紧的，故纳什可解并存在纯平稳纳什；玩家数至多二的有限图形博弈也有纳什可解的正常形。
]

#proof[
用指示支付可由鞍点解推出紧性，逆向则在有限空间中以分离论证构造反例。图形博弈的紧性来自位置决定性，再套用等价性。
]

复制子–突变子动力学取联合概率单纯形 $Delta=product_i Delta(A_i)$，记全坐标严格正的状态集为 $Delta_+$。给定突变率 $M_i$、目标分布 $c_i$ 和适应度 $f_(i h)(x)=U_i(x_(-i),e_h)$，向量场为
$ x'_(i h)=x_(i h)(f_(i h)(x)-sum_k x_(i k)f_(i k)(x))+M_i(c_(i h)-x_(i h)) . $
平衡是 $Delta$ 中使右端为零的状态。$f$ 连续、有界且 Lipschitz；正仿射支付变换及对手支付平移不改变该场。标准 Lipschitz 流理论给出全局流、正向不变与内点保持；当所有 $M_i>0$ 且 $c in Delta_+$ 时轨线立即进入 $Delta_+$。连续支付下平衡存在；零突变的内点平衡恰为混合纳什。

两人博弈称为平移零和，若 $u_0+u_1$ 可写为仅依赖对手策略的两函数之和。相对熵为
$ D_"KL"(x^(*),x)=sum_(i,h) x^(*)_(i h) log frac(x^(*)_(i h),x_(i h)) . $

#theorem[相对熵耗散与突变极限][
在两人平移零和博弈中，若所有 $M_i>0$ 且 $c in Delta_+$，则平衡唯一、位于内点并全局渐近稳定；沿内点轨线相对熵严格耗散且指数收缩。若唯一混合纳什 $sigma$ 为内点，则 $M -> 0$ 时平衡趋于 $sigma$；每个局部吸引突变极限都是混合纳什。
]

#proof[
对相对熵求导，并用平移零和消去一阶交叉项，得到非正耗散率。正突变使远离内点时耗散一致为负，结合 Lipschitz 流便得指数收缩与全局吸引。极限情形下突变项消失，平衡条件退化为纳什条件。
]

== 分离–偏差模型与归一化投影聚合距离

#definition[相容分离间隙][
设 $V$ 为非空有限集，$G$ 为加法群。称映射 $p:V times V-> G$ 相容，若
$ p_(i j)+p_(j k)=p_(i k) quad (forall i,j,k in V). $
对部分实赋值 $a:V-> bb(R) union \{bot\}$，记已赋值集 $D(a)=lr(\{i in V | a_i != bot\})$，并定义其蕴含分离间隙
$ Delta_(i j)(a)=cases(a_i-a_j & i,j in D(a), 0 & "否则"). $
]

#theorem[相容间隙的势表示][
$p$ 相容当且仅当存在势向量 $omega:V-> G$，使 $p_(i j)=omega_i-omega_j$ 对所有 $i,j$ 成立。
]
#proof[
若 $p$ 具有势表示，则相容性由三项相消直接得到。反之，固定 $r in V$，置 $omega_i=p_(i r)$。相容式先给出 $p_(r r)=0$ 及 $p_(r j)=-p_(j r)$，于是
$ p_(i j)=p_(i r)+p_(r j)=omega_i-omega_j. $
]

下面把多组不完整赋值上的分离惩罚与单项偏差惩罚合并为一个目标函数。

#definition[分离–偏差目标][
设 $K$ 为有限指标集，$a_k:V-> bb(R) union \{bot\}$ 为部分实赋值，$f_(k i j)$ 与 $g_(k i)$ 分别为分离惩罚函数和单项偏差惩罚函数。对完整评分 $x:V-> bb(R)$，将
$ sum_(k in K)sum_(i,j in V) f_(k i j)(x_i-x_j-Delta_(i j)(a_k)) $
与各对象上相应的 $g_(k i)$ 单项偏差项相加，所得函数称为分离–偏差目标，记作 $F_(f,g,a)(x)$。
]

现在定义只依赖共同已赋值对象的归一化投影距离。它们把成对间隙或成对序关系投影到共同定义域上，再用共同对象数给出的常数归一化。

#definition[归一化投影距离][
对部分实赋值 $a_1,a_2$，令 $S=D(a_1) inter D(a_2)$，$m=|S|$，并置
$ c_R(m)=cases(0 & m<=1 or R<=0, (4R ceil(m/2) floor(m/2))^(-1) & "否则"). $
归一化投影成对间隙距离为
$ d_("CK")^R(a_1,a_2)=c_R(m)sum_(i,j in S)abs(Delta_(i j)(a_1)-Delta_(i j)(a_2)). $
对线性序中的部分排名 $b:V-> alpha union \{bot\}$，令 $s_b(i,j) in \{-1,0,1\}$ 在 $b_i<b_j$、$b_i>b_j$ 及其他情形分别取 $-1,1,0$。在共同排名集 $T$、$n=|T|$ 上定义归一化投影符号距离
$ d_("KS")(b_1,b_2)=cases(frac(1,2(n^2-n))sum_(i,j in T)abs(s_(b_1)(i,j)-s_(b_2)(i,j)) & n>1, 0 & n<=1). $
最后，对每个符号 $s in \{-1,0,1\}$，置其分段线性凸化核为
$ h_s(z)=cases(max(0,(z+1)/2) & s=-1, abs(z)/2 & s=0, max((1-z)/2,0) & s=1). $
]

#theorem[分离–偏差模型的凸性与嵌入][
若所有分离惩罚 $f_(k i j)$ 和单项偏差惩罚 $g_(k i)$ 在 $bb(R)$ 上凸，则 $F_(f,g,a)$ 在 $bb(R)^V$ 上凸。将完整评分 $x$ 视为处处有定义的赋值，则
$ sum_(k in K)d_("CK")^R(a_k,x)=sum_(k in K)c_R(|D(a_k)|)sum_(i,j in D(a_k))abs(x_i-x_j-Delta_(i j)(a_k)). $
故该共识目标正是以相应绝对值函数为分离惩罚、零偏差惩罚的分离–偏差目标，因而凸。对序数情形，每个 $h_s$ 均凸，在 $z in \{-1,0,1\}$ 上等于 $frac(1,2)abs(z-s)$，并在所有整数 $z$ 上给出非连续惩罚 $frac(1,2)abs(op("sgn")(z)-s)$ 的凸上界。
]
#proof[
第一句由仿射变换与凸函数的复合再求和得到。嵌入等式只需代入 $Delta_(i j)(x)=x_i-x_j$。函数 $h_s$ 的三个分段都是一次函数的最大值，故凸；逐一检查 $-1,0,1$ 即得等值，而整数区间的线性插值给出所述上界。
]

#theorem[归一化、零值与尖锐性][
若 $a_1,a_2$ 在共同定义域上的取值均属于 $[l,u]$，且 $u-l<=R$、$R>0$，则 $d_("CK")^R(a_1,a_2)<=1$；当 $m>=2$ 时，$d_("CK")^R(a_1,a_2)=0$ 当且仅当二者在该共同定义域上诱导相同的成对间隙。对任意部分排名恒有 $d_("KS")(b_1,b_2)<=1$；当 $n>=2$ 时，$d_("KS")(b_1,b_2)=0$ 当且仅当二者诱导相同的成对符号。界 $1$ 可以达到：四对象上两个相反的极端赋值可使 $d_("CK")^2=1$，三对象上两个严格相反的完全排名可使 $d_("KS")=1$。
]
#proof[
序数界来自每个符号差不超过 $2$，而总共有 $n(n-1)$ 个有序对。基数情形可按评分水平将对象分成两组；由传递性，总差最大时两组各取一个极端值，每组规模为 $ceil.l m/2 ceil.r$ 与 $floor.l m/2 floor.r$，每个跨组有序对的间隙差至多为 $2R$，故总和不超过 $4R ceil.l m/2 ceil.r floor.l m/2 floor.r$。零值判据由正分母及各项非负立刻得到。相反极值配置使每个跨组项同时取等，因而达到 $1$。
]

特别地，若第一排名只对两个不同对象 $u,v$ 赋值且 $r_1<r_2$，而第二排名为完全排名，则距离依第二排名在 $u,v$ 上同序、并列、逆序而分别等于 $0$、$1/2$、$1$。

== 几何规划、全局优化与割平面

设 $iota$ 为有限指标集，记
$ bb(R)^(iota)_(>0)=lr(\{x=(x_i) | x_i > 0\}). $
对 $c>0$、$a in bb(R)^(iota)$ 与 $x in bb(R)^(iota)_(>0)$，定义广义单项式
$ m_(c,a)(x)=c product_(i in iota) x_i^(a_i), $
并约定 $a^T y=sum_(i in iota) a_i y_i$。

#definition[几何规划函数类][
在 $bb(R)^(iota)_(>0)$ 上，若函数在该区域与某个广义单项式相同，则称为广义单项式；若它等于有限个系数非负的广义单项式之和，则称为正项式；若项集非空且各系数均为正，则称为严格正项式；若允许实系数，则称为符号式。于是广义单项式构成严格正项式的子类，严格正项式构成正项式的子类，正项式又构成符号式的子类。正项式取非负值，严格正项式处处取正值；非零正项式必在正象限处处严格为正。每个符号式可写成两个正项式之差。
]

记逐坐标指数映射 $y |-> (e^(y_i))$，并对正值函数 $f$ 记 $tilde f(y)=op("log") f(e^y)$。

#theorem[对数变换与凸化][
有
$ m_(c,a)(e^y)=e^(op("log") c + a^T y), $
故正项式 $p(e^y)=sum_k e^(b_k+a_k^T y)$ 的对数变换是 log-sum-exp 型凸函数，其各子水平集均为凸集。对于标准几何规划
$ min p_0(x), quad m_i(x)=1, quad p_j(x) <= 1, quad x>0, $
当每个正项式不等式的项集非空时，对数坐标下的可行集为凸集，且 $x=e^y$ 为原问题最优解当且仅当 $y$ 为相应凸化问题的最优解。
]

#theorem[单项式凝聚][
设 $mu_1, dots, mu_q$ 为广义单项式，$x^0 in bb(R)^(iota)_(>0)$，令
$ w_k = frac(mu_k (x^0), sum_l mu_l (x^0)), quad hat(mu)(x)=product_k lr((frac(mu_k (x), w_k)))^(w_k). $
由加权算术--几何平均不等式，
$ hat(mu)(x) <= sum_k mu_k (x), $
且 $x=x^0$ 时取等号；同时 $hat(mu)$ 仍为广义单项式。因此，当分子非负时，约束 $op("num")(x) / hat(mu)(x) <= 1$ 蕴含原约束 $op("num")(x) / sum_k mu_k (x) <= 1$，并在锚点 $x^0$ 处与原约束等价。逐次以当前可行点作锚求解凝聚子问题，所得迭代保持原问题可行性，目标值单调不增；若目标在可行集上下方有界，则其值收敛。
]

#theorem[正项式的强制性与唯一极小点][
设 $p$ 为正项式，置 $F(y)=p(e^y)$。则 $F$ 在 $bb(R)^(iota)$ 上为凸函数；它是严格凸的当且仅当各指数向量张成 $bb(R)^(iota)$。它沿无穷远趋于无穷，当且仅当 $0$ 位于这些指数向量的凸包内部，等价于极锥
$ lr(\{z in bb(R)^(iota) | z^T a_k <= 0 quad forall k\}) $
仅为 $\{0\}$。若该条件成立，则 $F$ 有唯一全局极小点，从而 $p$ 在正象限上有唯一极小点。两个条件互不蕴含，例如 $x_0+x_1$ 在指数坐标中严格凸但不强制，而 $x_0+x_0^(-1)$ 可取到极小但不严格凸。
]

在非凸全局优化中，差分分组利用二阶混合差分识别变量依赖：若两个扰动分别支集于互不相交的变量块，则混合差分为零；其非零性排除可分性并迫使某些块相交，从而可以递归分组。对数差分以同样方式检测乘法分解。空间分支定界按最长边二分超矩形；在 $D$ 维情形，每经过 $D$ 步最大边长至少减半一次，故任意无穷分支的直径趋于零。保存最优个体的遗传算法使种群最优目标值逐代不增，在可行目标值小于 $1$ 且目标值非负的分离条件下，一旦某代出现可行个体，其后胜出个体保持可行；粒子群算法的全局最优目标值序列同样单调不增。

设 $P$ 为线性规划松弛区域，$J$ 标记整数坐标。若不等式 $alpha^T x <= beta$ 对所有满足整数性条件的 $P$ 中点成立，而在 $P$ 的某点被严格违反，则称为经典割平面；若加入该不等式不改变混合整数最优值，则称为保值割。

#definition[分裂割与折取割][
取支集含于 $J$ 的整向量 $pi$ 及整数 $pi_0$。整数点必满足 $pi^T x <= pi_0$ 或 $pi^T x >= pi_0+1$；若割平面在这两个半空间上均有效，并在开带 $pi_0 < pi^T x < pi_0+1$ 内某点被违反，则称为分裂割。以覆盖整数点的多面体析取并集为基础得到的割称为析取割。割平面 $alpha^T x <= beta$ 在 $x$ 处的欧氏有效量为 $(alpha^T x-beta) / norm(alpha)$，其绝对值等于 $x$ 到相应分割超平面的距离。
]

#theorem[Gomory 割与割平面层级][
设等式 $a^T x=b$ 在松弛区域上有效，且 $f=op("fract") b in (0,1)$。记 $f_i=op("fract")(a_i)$，并定义
$ alpha_i = cases(
 f_i / f & "若" i in J and f_i <= f,
 (1-f_i) / (1-f) & "若" i in J and f_i > f,
 a_i / f & "若" i in.not J and a_i >= 0,
 -a_i / (1-f) & "若" i in.not J and a_i < 0
). $
则每个满足 $x>=0$ 及 $x_i in bb(Z)$（$i in J$）的解都满足
$ sum_i alpha_i x_i >= 1. $
在标准形混合整数规划中，对单纯形表的分数基本行应用此式即得 Gomory 混合整数割。在 $x>=0$ 上其系数不超过弱 Gomory 系数，故该割支配弱 Gomory 割；在单纯形基本解处其欧氏有效量也不小于弱割，严格性由非基整数变量的小数余项是否落在相应区间之外判定。割类之间有如下真包含关系：由基本可行解生成的 Gomory 割类真包含于分裂交割类，分裂交割类包含于分裂割类；分裂割类真包含于多面体交割类，后者包含于一般交割类；一般交割类又真包含于析取割类。严格性可由显式的标准形混合整数实例验证。
]

== 高阶泰勒方法与输入凸神经网络

#definition[高阶泰勒模型][
设 $E$ 为实内积空间，$g:E->bb(R)$。以 $D^i g(x)[h]$ 记沿 $h$ 的 $i$ 阶方向导数，定义 $p$ 阶泰勒多项式与归一化 Peano 余项：
$ Phi_g^p(x;z)=g(z)+sum_(i=1)^p 1/(i!) D^i g(z)[x-z], quad R_g^p(x;z)=cases(0 & x=z, (g(x)-Phi_g^p(x;z))/norm(x-z)^p & x != z). $
给定 $M>=0$，正则化模型为
$ hat Phi_(g,M)^p(x;z)=Phi_g^p(x;z)+(p M)/((p+1)!) norm(x-z)^(p+1), $
其极小点满足一阶条件
$ nabla_x Phi_g^p(x;z)+M/((p-1)!) norm(x-z)^(p-1)(x-z)=0. $
若 $g in C^p$、凸，且 $D^p g$ 在 $norm(h)<=1$ 上为 $L_p$-Lipschitz，则称 $g$ 为 $(p,L_p)$ 高阶光滑凸函数。
]

#theorem[高阶极化与泰勒误差][
若对称连续 $p$ 重线性形式 $L$ 满足 $abs(L(h,dots,h))<=M norm(h)^p$，则其算子范数由 $M$ 控制；故 $C^p$ 函数的 $p$ 阶方向 Lipschitz 性与 $D^p g$ 的算子范数 Lipschitz 性等价。又 $D^i g(z)$ 对参数置换对称，且对 $(p,L_p)$ 高阶光滑凸函数有
$ norm(D^2 g(y)-D^2 Phi_g^p(y;z)) <= L_p/(p-1)! norm(y-z)^(p-1). $
沿线段 $[x,x+s]$ 的平均 $(p+1)$ 阶导数满足割线恒等式并给出二阶余项界；用任意 $p$ 阶张量替换精确导数所得不精确模型仍光滑，其下降估计与加权幂和一并导出最小范数复杂度界。此外，加 $c norm(x)^2$ 的二次扰动保持上述高阶光滑凸性。
]

#proof[
极化公式由多重线性形式的对角值恢复全部取值，从而把方向估计提升为算子范数估计。对 $t -> D^p g(x+t s)$ 在 $[0,1]$ 上积分，直接得到割线恒等式和余项界。正则化模型的一阶条件代入下降不等式，再对加权幂和作望远镜求和并取最小项，即得复杂度结论；二次扰动只改变常数。
]

对向量 $x$ 置 $"prog"_alpha(x)=max\{i+1 | alpha<abs(x_i)\}$（空集时取 $0$），并对张量、高阶导数及预言机输出取支撑指标的并得相应进展量。取
$ Psi(t)=cases(0 & t<=1/2, exp(1-1/(2t-1)^2) & t>1/2), quad Phi(t)=sqrt(e) integral_(-infinity)^t exp(-s^2/2) dif s. $

#theorem[零链与概率进展界][
由 $Psi,Phi$ 构造的 $F_T$ 为 $C^infinity$ 零链函数，满足 $F_T(0)-F_T(x)<=12T$，$abs(partial_k F_T(x))<=23$，且当 $"prog"_1(x)<T$ 时 $norm(nabla F_T(x))>=1$（$T>=2$ 时严格）。又有
$ "prog"(D^r F_T(x)) <= "prog"_(1/2)(x)+1, $
其各阶 Lipschitz 常数与维数无关。随机 $q$ 阶预言机若以至少 $1-rho$ 的概率不越过当前进展，则零顺应算法的进展过程 $P_t$ 满足
$ mu lr(\{ omega | exists i<=t, T<=P_i(omega) \}) <= exp(-T+2 rho t). $
故当 $2 rho t<=T-log(1/delta)$ 时，以至少 $1-delta$ 的概率所有 $i<=t$ 均满足 $"prog"_0(x_i)<T$。
]

#proof[
进展每步至多增加 $1$，且条件平均增量不超过 $rho$；指数上鞅估计给出首式。零顺应性使进展只在预言机首次触及新坐标时增长，故其条件概率受 $rho$ 控制；代入估计并对所有迭代取并即得同时高概率结论。
]

令 $T[W](u_1,dots,u_p)=T(W u_1,dots,W u_p)$，并称 $norm(T[W])$ 为加权算子范数；排列平均定义对称化。高阶割线更新 $T_+$ 是满足割线条件 $T_+$ 左缩并 $s$ 等于 $tilde T$ 左缩并 $s$ 的加权正交投影。

#theorem[加权张量与割线更新][
若 $W$ 正定，则
$ lambda_"min"(W)^p norm(T) <= norm(T[W]) <= lambda_"max"(W)^p norm(T); $
对称化在算子范数下非扩张并给出最佳对称逼近。高阶更新保持对称性、关于 $s$ 的非零缩放不变，满足割线方程且不增加加权范数；在加权 Frobenius 范数下满足勾股恒等式，并是唯一最小改变量解。$p=2$ 时化为 Powell–Symmetric–Broyden 更新。
]

#definition[输入凸网络][
深度为 $k+2$ 的全输入凸网络由
$ h^((1))=sigma(S^((1))x+b^((1))), quad h^((l+2))=sigma(W^((l+2))h^((l+1))+S^((l+2))x+b^((l+2))) $
递推，输出为 $y=W^((L))h^((L-1))+S^((L))x+b^((L))$。层间及输出权非负称为权重非负，$S$ 非负称为输入权重非负，略去后层 $S$ 称为无跳跃。部分输入凸网络另设不加凸性约束的辅助流 $v$，经逐坐标乘积门控（门控型）或加性耦合（加性型）接入凸流 $h$；固定辅助输入后约化为同宽度的全输入凸网络。
]

#theorem[凸性、上图松弛与光滑界][
若 $sigma$ 凸且非减，层间及输出权非负，则所有输出坐标关于 $x$ 凸；输入权重也非负时网络逐坐标单调，且与逐坐标凸编码的复合保持凸性。ReLU 是特例：约束 $h-s=a$、$h<=U z$、$s<=-L(1-z)$、$z in \{0,1\}$ 在 $L<=a<=U$ 时精确编码 $h=max(a,0)$，逐层拼接即得混合整数重构。非负象限投影为 ReLU 截断，并具勾股最优性。
非负权重网络的上图不等式 $h^((1))>=S^((1))x+b^((1))$、$h^((l+2))>=W^((l+2))h^((l+1))+S^((l+2))x+b^((l+2))$、$h>=0$ 构成上图支配；与任意解析项及有限个加权代理组合时，下确界等于精确前向目标，严格正权下最优解处松弛紧，凸非减输出激活亦保持此性质。门控型固定辅助输入时关于 $x$ 凸，加性型可嵌入门控型。
Softplus 网络为 $C^infinity$，其 Jacobi 与 Hessian 谱界按
$ J_1=norm(S^((1))), quad J_(l+1)=norm(W^((l+2)))J_l+norm(S^((l+2))), $
$ H_1=J_1^2/4, quad H_(l+1)=J_(l+1)^2/4+norm(W^((l+2)))H_l $
递推；单输出网络的全局梯度 Lipschitz 常数为 $norm(w_L) H_l ast$，其中 $1/4$ 的曲率常数尖锐。
]

== 整数规划的几何、对偶与整性

#definition[整数包与有理多面体][
设 $n$ 为有限指标集，把 $bb(Z)^n$ 逐坐标嵌入 $bb(R)^n$。对 $I subset.eq n$，令
$ "Mix"_I = lr(\{ x in bb(R)^n | forall i in I,\ x_i in bb(Z) \}). $
对 $P subset.eq bb(R)^n$，其整数包及关于 $I$ 的混合整数包为
$ P_I = "conv" (P inter bb(Z)^n), quad P^I = "conv" (P inter "Mix"_I). $
由矩阵 $A$ 与向量 $b$ 给出的半空间多面体记作 $P(A,b)=\{x | A x <= b\}$；当 $A,b$ 可取有限有理数据时，$P$ 称为有理多面体。半空间多面体的极点可由其活跃行向量组的零核判定，非空半空间多面体的回收锥则是相应的齐次锥。
]

#theorem[线性不等式择一定理][
设 $K$ 为线性有序域。若 $A x <= b$ 可行，则 $c^T x <= delta$ 在整个可行集上成立，当且仅当存在 $y >= 0$ 使
$ A^T y = c, quad b^T y <= delta. $
齐次情形断言 $c$ 属于 $A$ 的行向量非负锥，等价于 $A x <= 0 => c^T x <= 0$。Gordan 择一定理给出：或者存在 $x$ 使 $A x < 0$，或者存在非零 $y >= 0$ 使 $A^T y = 0$。Motzkin 择一定理将严格不等式与非严格不等式并置，并给出相应的非负乘子证书；其非负变量、含等式组以及反证形式均由 Fourier–Motzkin 消元推出。
]

切割平面通过有效不等式逼近整数包。对 $P subset.eq bb(R)^n$，其初等 Chvátal–Gomory 闭包定义为
$ P' = lr(\{ x in P | forall c in bb(Z)^n, forall beta in bb(R), (forall y in P,\ c^T y <= beta) => c^T x <= floor(beta) \}), $
逐次迭代记作 $P^{(t)}$。

#theorem[切削闭包与 Chvátal 秩][
Chvátal–Gomory 闭包与半空间系统给出的乘子闭包一致；它保持格点集不变，且当 $P$ 为凸集时，$P_I subset.eq P' subset.eq P$。Schrijver 多面体性定理指出：有理多面体的初等闭包及任意次迭代仍为有理多面体。每个非整数极点都被某个分数乘子割严格分离。对任意有界有理多面体 $P$，存在有限 $T$ 使
$ P^{(T)} = P_I, $
此即 Chvátal 有限秩定理；使等式成立的最小 $T$ 称为 Chvátal 秩。
]

#proposition[混合整数舍入与析取包][
对非负的单行混合整数系统，按变量的整数或连续类型对系数作取整与小数部分缩放，所得混合整数舍入不等式在右端小数部分非零时对所有可行点有效，并包含该单行系统的混合整数包；作变量补变换后得到补混合整数舍入不等式。又设 $P_0,P_1$ 为凸集，则
$ "conv"((P_0 times \{0\}) union (P_1 times \{1\})) = \{ (x,t) | 0 <= t <= 1,\ x = (1-t)x_0+t x_1,\ x_0 in P_0,\ x_1 in P_1 \}. $
当 $P_0,P_1$ 为具有平凡回收锥的非空半空间多面体时，其透视扩展式恰好描述上述析取包。
]

#theorem[全幺模性与整性][
整数矩阵全幺模当且仅当每个有限列子集都有公平双着色，亦等价于每个有限行子集有公平双着色（Ghouila–Houri）。Heller–Tompkins 符号二分判据、行连续一矩阵以及可选坐标差矩阵均给出全幺模性；有向弧关联矩阵亦然。于是有限区间矩阵多面体、整数界差约束多面体、运输多面体以及二部图匹配多面体的整数包等于其自身，相关线性规划具有整数极点；在整数权下，二部匹配的对偶最优势可取整数，得到加权 König–Egerváry 定理。图论中的奇圈矩阵则给出非全幺模的反例。
]

此外，$Delta$-正则矩阵的极点落在缩放格 $frac{1}{Delta}bb(Z)^n$ 中，且二模顶点锥的整数包极点由相邻顶点连线刻画；三模例子说明该界的尖锐性。

#theorem[Graver 增广与分支割][
对整数矩阵 $A$，其 Graver 基由核中按符号相容偏序极小的非零整数向量组成；核中每个向量都可有限地共形分解为 Graver 基元素之和，分解项数由核维数或变量数线性界控制。对盒约束整数系统，Graver 基及其盒截断是任意可分凸目标的最优性测试集；沿共形方向逐步取最优步长的增广算法必在有限步到达整体最优解。另一方面，在有限指标集下，任何保持格点集且把有理多面体映为有理多面体的割算子，与分数坐标分支结合，构成有限分支割树；其节点数不超过 $2 product_(i in n) (u_i - l_i + 1) - 1$，并精确判定整数可行性、返回线性目标的最优整数点。
]

混合整数线性可表示集对与有理半空间相交、有限交及直积封闭，任一非空这样的集合都有统一的有限线性达到集，而有界者可表为有限多个多面体之并。矩形网格上的多线性插值具有逐轴乘积权重，其边际多面体包络在二维单元上与 McCormick 包络一致。

== 整数规划中的多面体结构与松弛方法

连续松弛对任意时求解质量的度量可由原间隙给出。

#definition[原间隙与积分][
设 $u$ 为参考最优值，$v$ 为当前可行值，定义
$ gamma(u,v) = cases(
  0 & u = v = 0,
  1 & u v < 0,
  abs(u - v) / upright("max")(abs(u), abs(v)) & "其余".
) $
对求解轨迹，若在时刻 $t$ 尚未找到可行解，令 $p(t)=1$，否则令 $p(t)=gamma(u,v(t))$；原积分定义为 $P(T)=integral_0^T p(t) dif t$。
]

#theorem[原积分的单调性与离散计算][
原间隙取值于 $[0,1]$，且 $gamma(u,v)=0$ 当且仅当 $u=v$；当 $u <= v_1 <= v_2$ 时，$gamma(u,v_1) <= gamma(u,v_2)$。若最佳可行值随时间单调下降并在 $0=t_0 <= dots <= t_I=T$ 之间分段常值，则
$ P(T) = sum_(i=1)^I p(t_(i-1)) (t_i - t_(i-1)), $
并且 $0 <= P(T) <= T$。类似地，在有限基准集上，若一求解器逐点原间隙不大另一者，则其平均原积分亦不大。
]

对 $A x <= b$，在 $v$ 处由活跃约束切出的锥为
$ C_v = lr(\{ x | forall i, (A v)_i = b_i => (A x)_i <= b_i \}). $
称整数矩阵 $A$ 全幺模，若每个满秩方子阵的行列式绝对值为 $1$。称不含所有行、列和均为 $2$ 的子方阵的 $0$-$1$ 矩阵为全平衡矩阵，它等价于经行列置换后无 $Gamma$ 形子阵。Stiemke 择一表明 $A^T y = 0$ 有严格正解当且仅当不存在满足 $A z >= 0$ 且 $A z != 0$ 的 $z$。

#theorem[多面体极点的整性][
若 $v$ 是 $A x <= b$ 的极点，则 $C_v$ 的唯一极点是 $v$。对全幺模整数矩阵 $A$ 与整数 $b$，$P = lr(\{ x | A x <= b \})$ 的每个极点都是整数；当 $P$ 有界时，$P$ 等于其整点凸包。若每列的非零元按一个固定行分割分入两部分后每部分至多一个，则相应矩阵全幺模，因而有界情形下线性目标在整数点达到。对全平衡 $0$-$1$ 矩阵，集合分划多面体的极点为整数点，列非零时其整点凸包精确。
]

称 $x in [0,1]^A$ 为多重选择向量，若 $sum_a x_a = 1$；取 $0$-$1$ 值者为二值多重选择向量。对这样的 $x,y$，称 $V in [0,1]^(A times B)$ 与 $(x,y)$ 一阶重整化耦合，若
$ sum_b V_(a b) = x_a, quad sum_a V_(a b) = y_b. $

#theorem[重整化精确性与二次二值优化][
若 $x$ 为二值多重选择向量且 $V$ 与 $(x,y)$ 耦合，则 $V_(a b)=x_a y_b$；$y$ 为二值时同理。因此二值情形的双线性目标在线性化后保持不变。对一般 $x,y$，行、列松弛分别极小化后取半和，其和不超过所有耦合矩阵的目标值。二次二值目标经 $z_i=(sigma_i+1)/2$ 与 Ising 模型完全等价且耦合图不变；其对角哈密顿量的基态能量等于经典最小值，基态的非零支集只含全局极小点。
]

对有限支撑机会约束，记至多 $p$ 个场景被违背的样本平均可行域为 $S_p$；每个方向上场景极小值的分位给出半空间割，所有此类割的交称为分位闭包。

#theorem[分位闭包的极限][
分位闭包的有限轮等于最小场景部分覆盖下的合取凸包，且从正轮起逐轮缩小。若初始集紧且凸，则迭代列豪斯多夫收敛到 $S_p$ 的凸包；凸性条件不可省。
]

设 $P$ 为有限维实赋范空间中的凸多面体，满足 $l(x) <= beta$ 的全部连续线性不等式组成有效割集，其正包络为有效割锥。

#theorem[有效割锥与面表示][
非空 $P$ 有有限不可约仿射包表示与面表示时，有效割锥有由面不等式与仿射包等式给出的有限生成表示。每个面生成元均不可省，非零非平凡极射线恰为面生成元的正倍数并对应 $P$ 的面；在严格正超平面归一化下，切片中的非零极点生成这些极射线。
]

实系数情形，每个非空半空间多面体都有有限仿射 Minkowski–Weyl 分解；存在统一有限点集使所有下有界线性目标在其上达到。有限并多面体对交、积与线性像封闭，混合二值线性规划的投影仍为有限并多面体。约化费用固定、SOS2 重心权唯一性、分裂析取分支树的凸性鸽巢下界、对称检测图合并及正规化 Hilbert 基高度均可纳入这一框架；特别地，若各叶至多含一个给定混合整数可行点，分支树叶数至少为该点集大小，节点数至少为其两倍减一。

== 整数规划中的平衡矩阵、割平面与双线性离散化

设 $A$ 为有限行、有限列的 $0$-$1$ 矩阵。若不存在奇数阶 $k>=3$ 的方子矩阵，使其由单射行列选取得到，并在循环编号下满足 $A_(f(i),g(j))=1$ 当且仅当 $j=i$ 或 $j=i+1$（下标模 $k$），则称 $A$ 为#emph[平衡矩阵]；等价地，整数矩阵 $A$ 平衡当且仅当它为 $0$-$1$ 矩阵且不含行和、列和全等于 $2$ 的奇数阶方子矩阵。平衡性对取子矩阵、转置和列复制保持不变。

#theorem[平衡矩阵的染色定理][若 $A$ 的列数有限，则存在列的二染色，使每个行和至少为 $2$ 的行同时接收两种颜色；更一般地，对任意整数 $k>0$，存在 $k$-染色，使每一行接收到 $op("min")(k,"wt"(i))$ 种不同颜色，其中 $"wt"(i)$ 为第 $i$ 行的行和。]

#theorem[平衡矩阵的整数对偶][设 $A$ 无全零行且行、列均有限。集合打包多面体 $\{x in [0,1]^n | A x <= 1\}$ 的每个极点均为整数点，故它与自身整数包络重合。进一步，存在行打包 $S$ 与列覆盖 $T$，使 $|S|$ 最大、$|T|$ 最小且二者相等；对称方阵时结论同样成立。]

对整数 $z$，记 $lambda(z)$ 为二进制长度：$lambda(0)=0$，而 $z!=0$ 时 $2^{lambda(z)-1}<=abs(z)<2^{lambda(z)}$。再记 $tau_l(z)$ 为保留 $abs(z)$ 的最高 $l$ 位并恢复原符号所得的整数；当 $lambda(z)>=l$ 时，它是对应二的幂网格上的向下取整倍数。

#theorem[有符号二进位截断][设 $l>=1$。则 $tau_l$ 保持符号与二进制长度，是幂等且单调的，并满足吸收律 $tau_{l_1}(tau_{l_2}(z))=tau_{l_1}(z)$（$l_1<=l_2$）。对 $z!=0$，有
$ abs(tau_l(z)-z) < frac(1, 2^(l-1)+1) abs(z). $
常数 $2^(-(l-1))$ 的指数可任意逼近而不可改进。]

对闭矩形 $[alpha_x,beta_x] times [alpha_y,beta_y]$，称三元组 $(x,y,z)$ 满足盒麦考密克包络，若
$ op("max")(alpha_y x + alpha_x y - alpha_x alpha_y, beta_y x + beta_x y - beta_x beta_y) <= z <= op("min")(beta_y x + alpha_x y - beta_y alpha_x, alpha_y x + beta_x y - alpha_y beta_x). $

#theorem[盒包络的精确性与误差][真实乘积 $z=x y$ 在矩形上满足上述包络；在四条边上包络强制 $z=x y$，而在非退化矩形内部可严格松弛。对任意包络可行点，
$ abs(z-x y) <= frac((beta_x-alpha_x)(beta_y-alpha_y), 4), $
且该界在矩形中点取到。当一因子限制在 $[0,1]$ 并取 $0$-$1$ 值时，包络精确等价于 $z=x y$。]

连续-二元系统是此包络的特例；提高上界、按分量求和以及联合容量约束给出相应收紧，但线性松弛仍可能与整数乘积严格分离。将单位区间作 $n$ 位二进位展开或以 SOS1 选择器表示，可把乘积写成加权辅助变量的线性组合，并用逐位麦考密克约束精确重构；位权及 $1\/psi_m$ 给出条件上界收紧。

对 0-1 背包，Bellman 递推为
$ D(0,j)=0, quad D(i+1,j)=cases(op("max")(D(i,j),D(i,j-w_i)+v_i) & "若" w_i<=j, D(i,j) & "否则"). $
它对任意实数价值成立，无需非负性假设；回溯子集达到递推值并证明全局最优性，计算量为 $O(n c)$。

在 Kelley 割平面法中，基域 $K$ 上约束 $g_i(x)<=0$ 的精确可行集记作 $X$。一个割族 $c_i(z,x)$ 若在 $K$ 上满足 $c_i(z,x)<=g_i(x)$，且在基点 $z$ 取等号，则称有效。给定割心集合 $F$，外逼近集为
$ R(F)=lr(\{x in K | c_i(z,x)<=0 forall z in F, forall i\}). $
Kelley 步在 $R(F_k)$ 上极小化 $f$ 得 $x_k$，再令 $F_(k+1)=F_k union \{x_k\}$。

#theorem[Kelley 割平面的收敛性][设 $K$ 紧、$f$ 连续、$X$ 非空，且有效割族关于 $(z,x)$ 联合连续。则任一 Kelley 序列满足：任一子列极限属于 $X$ 并全局极小化 $f$，且 $f(x_k)->inf_(x in X) f(x)$。若某步 $x_k in F_k$，则该步终止于精确最优解；同时最大约束违反量趋于零。]

#proof[记 $F_k$ 为第 $k$ 步割心集合，$R_k=R(F_k)$。有效割给出 $X subset.eq R_k$，故 $f(x_k)$ 单调不减且 $f(x_k)<=inf_(x in X) f(x)$。由紧性取子列 $x_(k_j)->x^*$，对 $j<l$ 有 $c_i(x_(k_j),x_(k_l))<=0$；令 $j,l->infinity$ 并用联合连续性及割在基点取等号，得 $g_i(x^*)<=0$，故 $x^* in X$。于是 $f(x_(k_j))->f(x^*)>=inf_(x in X) f(x)$，与单调上界夹逼得 $f(x_k)->inf_(x in X) f(x)$；约束违反量趋于零亦由同一紧性论证得到。若 $x_k in F_k$，在基点取等号立刻给出 $x_k in X$，而外逼近集上的极小性遂成为全局极小性。]

纯整数割生成函数则统一研究仿射格 $b+bb(Z)^n$ 及截断仿射格 $b+bb(Z)_+^n$ 上的有效割。

最后，箱约束等式整数规划形如 $A x=b$、$l<=x<=u$、$x in bb(Z)^d$；以 $(m,d,M)$ 为参数，其中 $M$ 为 $A$ 中最大绝对值。实松弛为多面体 $A x=b$、$l<=x<=u$，可行性等价于其整数点非空。利用 $(k+1)$ 进位编码枚举 $(k+1)^k$ 个元组编码，行列式展开为码项之和，数字提取与行列式计算为多项式时间。由此，按 $(m,d,M)$ 参数化，该可行性判定问题是固定参数可跟踪的；每个固定切片 $m=m_0,d=d_0,M=M_0$ 均可在确定性多项式时间内判定。

== 混合整数优化中的结构、线性化与割平面

#definition[SOS2 权重与断点图][设 $I = \{0,1,dots,T\}$，并给定断点 $(d_i,y_i)$。称权重 $w:I -> bb(R)$ 满足二型特殊有序集条件，若任意两个不同的正分量只出现在相邻指标上，即 $w_i>0$、$w_j>0$、$i!=j$ 蕴含 $abs(i-j)=1$。令 $p(w)=(sum_(i in I)d_i w_i, sum_(i in I)y_i w_i)$；断点图 $G(d,y)$ 是各相邻断点所成线段之并，$T=0$ 时取单点 $(d_0,y_0)$。]

#theorem[SOS2 与分段线性图][若 $w_i>=0$ 且 $sum_i w_i=1$，则 $p(w) in G(d,y)$ 当且仅当 $w$ 满足二型特殊有序集条件。进一步，若 $d_0<dots<d_T$，则图中点的第一坐标唯一决定第二坐标。]

#proof[非负且和为 $1$ 的二型特殊有序权重，其正支撑至多为某个相邻对，故 $p(w)$ 是相应线段上的凸组合。反过来，图上的点由某条线段的两个端点凸组合表示，其权重支撑在相邻指标上。严格递增的第一坐标在各线段上单调，且线段只在公共端点相交，因而避免多值性。]

对区间支撑，当 $L<=m<=U$ 时，支撑于 $[L,U]$ 的二型特殊有序权重可等价地归入重叠区间 $[L,m]$ 或 $[m,U]$；若改成不交的 $[m+1,U]$，跨过分界点的凸组合便无法归入。把横坐标截断到 $[d_L,d_U]$，再在定位段上取重心权重，可保持非负性、单位分解与二型特殊有序性，并准确恢复截断后的横坐标；严格递增时该修复对已有二型特殊有序点是幂等的。

矩阵的行和与总和、逐项比以及二元向量和矩阵构成另一组基础工具：Hadamard 乘积的总和等于 $op("tr")(A^T B)$，非负向量的逐项比保持非负，二元集合有限而单位盒为凸集，故非空二元可行域上的实值目标可达最大，且松弛最优解一旦二元便给出原问题的精确性证书。在离散开停机模型中，状态 $u$、启动 $v$、停机 $w$ 满足 $u_(t+1)-u_t=v_(t+1)-w_(t+1)$、$v_0=w_0=0$ 及 $v_t+w_t<=1$；二元轨迹的启动与停机由 $u$ 唯一决定。长度为 $m$ 的回看窗内启动数不超过当前状态时，每次启动后状态至少保持 $m$ 期，停机情形对称，故启动后的累计运行时长至少为 $min\{\,m,T-t_0\,\}$；相关一致转移与最小开停机可行集均为凸集。

称 $R(u,v,s,l)=\{(x,y) | u<=x<u+s, v<=y<v+l\}$ 为半开矩形。其不相交恰由两个坐标轴之一的投影分离刻画。设二元指标 $σ_(i j),ψ_(i j)$，并对 $i!=j$ 要求
$ 0 <= u_j-u_i-s_i-(σ_(i j)-1)T, quad 0 <= v_j-v_i-l_i-(ψ_(i j)-1)L, quad 1 <= σ_(i j)+σ_(j i)+ψ_(i j)+ψ_(j i). $
#theorem[矩形装填的大 $M$ 刻画][上述系统总是给出坐标分离，因而保证矩形不相交，无需尺寸或容器符号假设。当各矩形满足 $0<=u_i$、$u_i+s_i<=T$、$0<=v_i$、$v_i+l_i<=L$ 且尺寸非负时，存在二元指标等价于逐对坐标分离；尺寸严格为正时，又等价于 $R(u_i,v_i,s_i,l_i)$ 两两不相交。]

对连续量 $s$ 与二元量 $w$，乘积线性化由
$ L w<=g<=U w, quad s-U(1-w)<=g<=s-L(1-w) $
给出；在 $[0,M]$ 上即非负 Glover 形式 $s-(1-w)M<=g<=s$、$g<=M w$、$0<=g$。
#theorem[乘积线性化的凸包][令 $w$ 放宽到 $[0,1]$，上述不等式所截集合正是 $\{(s,w,s w):L<=s<=U,\ w in\{0,1\}\}$ 的凸包；在 $[0,M]$ 上非负 Glover 系统给出同一凸包的等价描述。当 $w$ 二元时，$g=s w$ 且 $s in[L,U]$ 是精确刻画。]
当 $M>0$ 时，连续松弛含有 $w in(0,1)$ 而 $g!=s w$ 的分数点；增大 $M$ 会严格扩大松弛。若一串二元权重之和为 $1$，则恰有一个活动指标，并且非负 Glover 乘积之和分别坍缩为原标量及其速率加权值。

对 $P=\{x>=0 | A x<=b\}$，若线性不等式 $sum_j g_j x_j<=h$ 对集合 $S$ 有效且在给定点严格违背，便称为割。二侧分裂析取 $sum_j π_j x_j<=η$ 或 $>=η+1$ 的有效性保证 $op? $ 略去记号，其次凸包包含 $upright{"conv"}(S)$。由乘子表示的分裂割锥对分裂包给出有效不等式；归一化后割生成程序的可行集为凸集，未归一化时正违背会导致分离目标无上界，而消去割系数可取逐坐标最小与右端最大。标量帐篷函数 $f_t(α)=min\{α-floor(α), t/(1-t)(1-α+floor(α))\}$ 是次可加的；相应的 $Φ_(w,t)$ 全局次可加，并在负象限非正，从而给出纯整数问题的有效不等式。阈值 $t^*=\{-sum_i b_i w_i\}$ 支配其余阈值，并可实现为平凡归一化的分裂割。

最后考察半连续变量 $y in D_(s,u)=\{0\} union \{y | s<=y, y<=u\}$，其中 $s>0$，$u$ 可为无穷大。
#theorem[半连续变量的表示界限][有界半连续域 $D_(s,U)$ 可由一个二元变量和 $s z<=y<=U z$ 经线性投影表示。无界域 $D_(s,+infinity)$ 对任意 $s>0$ 都不存在有限多个线性不等式、有限个连续辅助变量与有限个二元变量构成的混合二元线性表示。其提升集 $\{(0,0)\} union \{(y,1):s<=y, y<=u\}$ 在有界时的凸包为 $0<=z<=1$、$s z<=y<=U z$，无界时凸包缺少正纵轴且不闭。]

具体而言，有界 $[s,U]$ 的 Big-$M$ 模型 $z in\{0,1\}$、$y<=M z$、$s z<=y<=u$ 在 $u<=M$ 时精确；指示约束模型则对有限与无穷上界都精确。Big-$M$ 的线性松弛强制 $z>=y/M$，大常数导致容差现象；指示模型的松弛却允许 $z=0$ 时任意非负 $y$，因而严格弱于 Big-$M$ 松弛并产生目标间隙。

== 内点法、区间收缩与无格凸集

本节讨论凸优化的三类互补工具：对数域内点法、区间收缩与约束传播，以及无格凸集与交割。

对参数 $epsilon.alt$ 与阈值 $l$，二次延拓对数障碍把经典对数障碍在阈值以下延拓为二次函数：

#definition[二次延拓对数障碍][
$ phi_(epsilon,l)(h) = cases(
  -epsilon op("ln") h & l < h,
  -epsilon op("ln") l + epsilon / 2 lr(( (h - 2 l) / l )^2 - 1) & h <= l
) $
其中 $epsilon$ 为障碍参数，$l$ 为切换阈值。
]

当 $epsilon >= 0$ 且 $l > 0$ 时，该函数在 $h=l$ 处函数值与一阶导数均拼接连续，因而全局 $C^1$、凸且非增；二阶导数分段有界，故一阶导数具有全局利普希茨常数。多约束情形取各约束障碍的最大值，因障碍非增，这等价于在最小约束值处取值；最大值对连续约束保持连续，对凹约束保持凸性。

对数域内点法以对角缩放 $Phi(gamma)=op("diag")(e^(2 gamma_i))$ 和法矩阵 $G(gamma)=A^T Phi(gamma) A+H$ 描述中心路径。在参数 $eta>0$ 下，中心路径方程是
$ sqrt(eta) A^T e^gamma = H z+c, quad sqrt(eta) e^(-gamma) = A z+b. $
线性化该方程组所得牛顿方向具有闭式表达，并给出下述保证。

#theorem[对数域牛顿步与弱对偶界][
设 $H$ 半正定且 $A^T A+H$ 正定。对每个 $eta>0$ 和 $gamma$，线性化中心路径方程有唯一解 $(d,z)$，其分量由 $G(gamma)$ 的逆显式给出。若 $norm(d)_infinity <= 1$，则相应的原始点、松弛变量与对偶乘子满足原始—对偶可行性及 $ell_1$ 互补恒等式；从而当 $z'$ 为任一原始可行点时，$z$ 的原始目标值与最优值之差由对应的对偶间隙给出上界。
]

标准型二次规划 $min\{c^T x + 1/2 x^T Q x : A x=b,\ x>=0\}$ 具有同样的对偶结构：若 $Q$ 半正定，$x$ 原始可行且 $(x',y,s)$ 对偶可行，则弱对偶成立。其原始—对偶牛顿系统的未约化形式等价于增广 KKT 系统，也等价于正规方程系统；当 $Q$ 半正定、$A$ 满行秩且 $x,s$ 严格正时，增广矩阵可逆，牛顿步存在唯一。互补度量 $(x^T s)/n$、中心路径邻域以及到非负象限边界的最大步长，为步长选择与迭代复杂度提供统一语言。

区间部分以闭区间盒为对象。若把区间盒视为其对应点集，则收缩器刻画了在不丢失目标集交点的前提下对盒的紧缩。

#definition[区间收缩器][
设 $S$ 为目标集，$C$ 将区间盒映为区间盒。若对每个盒 $B$ 有 $C(B) subset.eq B$，且 $(B ∩ S) subset.eq C(B)$，则称 $C$ 为 $S$ 的 Chabert--Jaulin 收缩器。
]

收缩器对复合、逐点交和乘积提升封闭，且目标集变小时保持收缩性。有限点集 $F$ 的箱包收缩器 $B ↦ op("boxHull")(F ∩ B)$ 在全体 $F$ 的收缩器中逐点最优。区间加法、乘法、平方、立方的正向包围，以及相应的反向投影，给出基本算术约束的原子收缩器。

#theorem[前向—后向传播与有限终止][
对算术表达式树先自下而上计算区间包，再自顶向下作反向投影，所得 HC4Revise 算子分别是等式、上界不等式和双边不等式约束的收缩器，且对重复出现的变量仍保持可靠性。若一族收缩器分别在指定变量范围内局部作用，则唤醒集迭代从有限盒族中任意盒出发，其势函数严格下降：每一步要么收缩当前盒，要么将相应约束移出唤醒集；因此算法在有限步后终止于一个同时固定所有约束算子的盒，该盒包含初始盒与各目标集的交。
]

在有限维空间 $bb(R)^n$ 中，称集合 $K$ 为 $S$-无格的，若其拓扑内部与 $S$ 不交；若它在所有具有该性质的凸集中按包含极大，则称为最大 $S$-无格凸集。有限维实赋范空间中这类集合必为闭集。对格 $S=b+bb(Z)^n$，Lovász 给出了多面体刻画。

#theorem[Lovász 多面体刻画][
满维集合 $K subset.eq bb(R)^n$ 是最大 $(b+bb(Z)^n)$-无格凸集，当且仅当 $K$ 是有限个半空间交成的 $(b+bb(Z)^n)$-无格凸多面体，且每个面在其相对内部含有 $b+bb(Z)^n$ 的点。此时 $K$ 的线性空间由整数向量张成，因而也是有理子空间；其衰退锥等于该线性空间，而正交切片 $K ∩ L(K)^perp$ 是紧凸多面体。
]

最后，交割把无格凸集的分离性质转化为线性割。沿射线 $bar x+eta r$ 离开集合 $B$ 的边界步长定义为
$ tau(B,bar x,r) = op("sup") \{ eta >= 0 | bar x + eta r in B \} in [0, infinity]. $
当步长为有限值时记 $rho(B,bar x,r)=tau^{-1}$，否则记 $rho=0$。对半空间 $B=\{x | f(x)<=b\}$ 及严格内点 $bar x$，有闭式
$ rho(B,bar x,r) = max \{0, f(r)/(b-f(bar x))\}. $

#theorem[Balas 交割][
设 $B$ 为闭凸 $S$-无格集且 $bar x in op("int") B$。对任意有限射线族 $(r_j)$ 与非负系数 $(s_j)$，若 $bar x+sum_j s_j r_j in S$，则
$ sum_j s_j rho(B,bar x,r_j) >= 1. $
等价地，若点 $x$ 具有非负射线表示 $x=bar x+sum_j phi_j(x) r_j$ 且 $phi_j(bar x)=0$，则不等式 $sum_j phi_j(x)rho(B,bar x,r_j)>=1$ 对所有 $x in P ∩ S$ 成立，并在 $bar x$ 处严格违反。半空间情形可直接用上述逆步长公式特化；若去掉 $B$ 的凸性或 $S$-无格性，该交割不等式可能失效。
]

== 线性规划：对偶、算法与多面体几何

设 $K$ 为线性有序域。线性规划的标准形式及其对偶是整个理论的基本对象。

#definition[标准形式与对偶][
设 $A in K^(m times n)$、$b in K^m$、$c in K^n$。原问题为
$ op("min") lr(\{ c^T x | A x = b, x >= 0 \}) $
其对偶为
$ op("max") lr(\{ b^T y | A^T y <= c \}) $
并记对偶松弛 $s = c - A^T y >= 0$。混合等式与不等式约束、自由变量情形可通过加入松弛变量或分块化为同型。
]

#theorem[线性规划对偶][
对任意原可行 $x$ 与对偶可行 $y$，有 $b^T y <= c^T x$，且
$ c^T x - b^T y = (c - A^T y)^T x = s^T x. $
零间隙成立当且仅当 $s_j x_j = 0$ 对所有 $j$ 成立。若原问题可行且目标有下界，则存在原最优 $x^*$ 与对偶可行 $y^*$ 使 $c^T x^* = b^T y^*$；对偶可行且目标有上界时同理。
]

证明的关键是上述恒等式：非负项 $s_j x_j$ 之和为零即给出互补松弛，而弱对偶由 $s>=0$、$x>=0$ 立即得到。强对偶可由 Motzkin 择一定理构造分离向量，或对基本可行解作有限归纳得到；混合等式与不等式情形有完全平行的表述。

#theorem[极点与基本可行解][
对标准形式可行多面体 $P = lr(\{ x in K^n | A x = b, x >= 0 \})$，$x$ 是极点当且仅当 $x$ 可行且支撑列 $lr(\{ A_j | x_j != 0 \})$ 线性无关。因此，当 $m,n$ 有限时任一极点至多有 $m$ 个非零坐标，基本解只有有限多个；有界非空多面体等于其极点的凸包。
]

于是线性目标若在非空多面体上有界，就可在极点达到；对无直线多面体，这一结论不依赖于有界性。对右端扰动，Hoffman 误差界给出
$ op("dist")(x, P) <= C sum_i op("dist")(x, H_i), $
其中常数 $C$ 只依赖约束法向量；这同时推出右端参数变化下最优值的 Lipschitz 型稳定性。

算法上，椭球法把可行域包含在一个椭球中，并用分离信息逐步压缩。

#theorem[椭球法][
在有理数据下，存在精确有理数算法，在输入位长的多项式时间内判定线性不等式系统可行性、求可行点并求线性目标最小值。算法维护中心与正定形状矩阵，用分离预言机在中心处要么接受，要么得到严格分离超平面，再作中心切更新；有限精度参数控制舍入误差，使包含关系保持且体积按固定比例缩小。
]

内点法从严格内点出发，用对数障碍逼近最优面。

#theorem[对数障碍与中心路径][
设 $A in bb(R)^(m times n)$ 列满秩，且严格原可行与严格对偶可行。对数障碍
$ Phi(x) = -sum_i op("log") lr( b_i - (A x)_i ) $
在严格内点集上严格凸，其唯一极小点满足 $sum_i frac(A_i, b_i-(A x)_i)=0$。标准形式的中心路径由
$ A x = b, quad A^T y + s = c, quad x>0, quad s>0, quad x_j s_j = mu $
刻画，其间隙为 $c^T x - b^T y = n mu$。当 $mu$ 从正侧趋于零时，中心路径目标值趋于最优值；若对偶最优唯一，则乘子也收敛到该最优。
]

列生成把这套对偶理论用于列数巨大的主问题。

#theorem[列生成定价][
考虑有限列池 $Q$ 的主问题：$z_q >=0$、$sum_q z_q=1$、$sum_q z_q r_q <= b$，目标为 $sum_q z_q v_q$，约化成本为
$ rho_q = v_q - lambda^T r_q - mu. $
有限列池且主问题可行时强对偶成立。若受限主问题在列集 $S$ 上最优并给出 $lambda>=0$ 与 $mu$，且所有 $q$ 满足 $rho_q <= 0$，则它是全局最优；若存在 $rho_q>0$，加入该列严格改进受限主问题，故延迟列生成在有限步终止。
]

这些工具还给出若干专门理论：稳健线性规划把不确定约束写成矩阵多面体上的全称条件，其强对偶与标量、矩阵值情形一致；扰动半径的稳健可行性在紧凸不确定集包含原点内点时，等于 Minkowski 规范函数在下图集上的下确界。另一方面，在适当阈值下，精确凸正则化保持原多面体程序的最优解；稀疏行聚合则通过代理行 $A^T lambda$ 与加权一范数目标把行选择化为线性规划。简单例子如区间 $[0,1]$ 的解析中心为 $1/2$；重复不等式 $x <= 1$ 后变为 $1/3$，说明解析中心依赖不等式的表示方式。

== 度量正则性、极小极大对偶与矩阵恢复

本节以集值映射的正则性为线索，讨论极小极大对偶、矩模糊集、低秩矩阵恢复及一阶鞍点算法。

#definition[强度量次正则性][
设 $Phi$ 为伪度量空间 $Y$ 到 $Z$ 的集值映射，$(hat y,hat z)in Y times Z$，$theta>0$。若 $hat z in Phi(hat y)$，且存在 $a,b,kappa>0$，使得对任意 $z in Phi(y)$，当 $d_Y(y,hat y)<= a$、$d_Z(z,hat z)<= b$ 时恒有
$ d_Y(y, hat(y)) <= κ d_Z(z, hat(z))^θ, $
则称 $Phi$ 在 $(hat y,hat z)$ 处具有指数 $theta$ 的 Hölder 强度量次正则性；$theta=1$ 时为强度量次正则性。
]
该性质随指数减小而保持，在图收缩与定义域等距拉回下不变，并蕴含参考解为解集的孤立点；幂映射 $x^k$ 给出指数 $1/k$ 的尖锐例。

对集值映射 $F:X -> 2^Y$ 与模长 $gamma$，以半径 $t$ 的域球像覆盖 $V$ 中半径 $r t$ 的目标球定义 $gamma$-线性开性，以 $F^(-1)(y)$ 到 $x$ 的距离对 $F(x)$ 到 $y$ 的距离的控制定义 $gamma$-度量正则性。若 $F$ 为伪度量空间间的集值映射，则这两种性质等价，相应模数互为倒数；约定零乘无穷时为 $1$ 时二者之积为 $1$。次横截性以两集合距离之和控制交点的距离，多面体情形由 Hoffman 误差界得到全局界。单向 Hausdorff 超量满足三角不等式、锥吸收与球增厚加性，并用于包含问题的全局误差界和参数连续选择。

#theorem[Ky Fan 与 Sion 极小极大对偶][
设 $X$ 非空，$Y$ 非空且紧。Ky Fan 凸似–凹似条件不要求策略集有线性结构；在拓扑向量空间或测地空间中，若 $X$ 凸（可非紧）、$Y$ 紧凸，$f:X times Y -> bb(R)$ 对 $x$ 拟凸、对 $y$ 拟凹且相应半连续，并满足必要的有界性条件，则
$ sup_(y in Y) inf_(x in X) f(x, y) = inf_(x in X) sup_(y in Y) f(x, y), $
且紧侧外极值可达，鞍点使两侧值重合。
]
对概率测度模糊集，Shapiro–Kleywegt 定理在弱紧性下给出同类等式，必要时取测度的有限凸包；Portmanteau 定理保证有界上半连续函数的期望上半连续。

#theorem[均值矩模糊集的强对偶][
设指标集 $I$ 有限，$cal(M)(S,bar d)$ 为支撑于 $S$、坐标均值为 $bar d$ 的概率测度集。若 $S=B(bar d,r)=lr(\{ xi | abs(xi_i-bar d_i) <= r_i \})$（$r>=0$），$phi.alt$ 在 $S$ 上有上界且对所有 $P in cal(M)(S,bar d)$ 可积，则
$ sup_(P in cal(M)(S, bar(d))) integral phi dif P = inf_γ lr(sum_i bar(d)_i γ_i + sup_(xi in S) lr(phi(xi)-sum_i xi_i γ_i)), $
且右端最小值可达到。若 $phi.alt$ 关于第 $i$ 坐标的 Lipschitz 常数不超过 $K$，则极小乘子可取在 $[-K,K]^I$ 内。
]
均值在支撑边界时强对偶仍可成立，而原问题或对偶问题未必达到；退化坐标 $r_i=0$ 不影响一般结论。

低秩矩阵恢复由核范数松弛描述。给定观测集 $Omega$，与 $M$ 在 $Omega$ 上一致且使核范数最小的矩阵称为核范数完成极小元。紧正奇异值分解确定极部分等距 $U V^T$ 的唯一性；子空间相干性及其联合形式控制恢复所需的采样，非相干秩一矩阵则表明相干性假设不可省略。

#theorem[核范数完成的严格对偶证书][
设 $M=U op("diag")(σ)V^T$ 为紧正奇异值分解。若存在与 $U,V$ 正交的 $W$，满足 $norm{W}<1$，且 $U V^T+W$ 支撑于 $Omega$，并采样映射在 $Omega$ 上单射，则 $M$ 是核范数完成问题的唯一极小元。
]
更一般地，支撑于 $Omega$ 的核范数次梯度即构成最优性的对偶证书。

对实矩阵 $A$ 的薄奇异值分解 $U op("diag")(σ)V^T$ 及标量函数 $phi.alt$，广义奇异值阈值算子为 $T_p(A)=U op("diag")(p)V^T$。

#theorem[广义奇异值阈值][
若 $p_i>=0$、$p$ 非增，且每个 $p_i$ 最小化标量问题
$ min_(y>=0) lr(λ phi(y) + frac((σ_i-y)^2, 2)), $
则 $T_p(A)$ 全局最小化
$ X |-> λ sum_i phi(σ_i(X)) + frac(1,2) norm(X-A)_F^2. $
]
#proof[由 Frobenius 范数的奇异值分解表示，谱项与距离项在奇异值同序对齐时达到最小；von Neumann 迹不等式把问题化为各奇异值的独立标量最小化。由于 $p$ 非增且与 $σ$ 同序，标量极小条件即给出全局最优。取 $phi.alt(y)=y$ 便得到核范数的软阈值公式。]

最后，光滑下降引理给出精确与非精确梯度步的下降估计，沿迭代求和得到梯度平方的望远镜界。强凹函数由二次增长与变分不等式获得唯一极大点和参数稳定性；强凸–强凹鞍点目标使鞍点梯度算子强单调且余强制。满足 Polyak–Łojasiewicz 条件时，极小点存在、二次增长成立，参数最大值包络具有 Danskin 型可微性。对单调 Lipschitz 变分不等式，Korpelevich 投影外梯度法与 Popov 投影乐观梯度法在适当步长下均满足遍历残差 $O(1/T)$，对解集 Fejér 单调，步长平方可和且有限维末项收敛。

== 无模型控制、单调方程与矩对偶

#definition[超局部模型与滑动窗口估计][
设 $alpha != 0$。若 $y'=F+alpha u$ 在一区间上成立，称 $y$ 为一阶超局部解；二阶模型为 $y'=v$、$v'=F+alpha u$。记 $e=y-y_r$，一阶与二阶智能控制律取
$ u_("iP")(t)=-frac(hat(F)(t)-y_r'(t)+K_P e(t), alpha), quad
  u_("iPD")(t)=-frac(K_P e(t)+K_D e'(t)+hat(F)(t), alpha). $
对一阶模型，核 $w_tau(s)=frac(6 s (tau-s), tau^3)$ 在窗口 $lr([t-tau,t])$ 上给出代数余项估计；箱形平均记为 $cal(B)_tau g(t)=frac(1,tau) integral_(t-tau)^t g(s) dif s$。二阶模型以四次核 $frac(30 (T-s)^2 s^2, T^5)$ 作相应滑动平均。
]

#theorem[闭环误差与低通估计][
沿一阶模型，跟踪误差满足 $e'=F-hat(F)-K_P e$。当 $hat(F)=F$ 时，解为
$ e(t)=e(t_0) op("exp")(-K_P(t-t_0)), $
非零初值渐近消失当且仅当 $K_P>0$；有界扰动下误差满足指数输入状态估计。二阶模型在 $hat(F)=F$ 时的闭方程为 $e''=-K_D e'-K_P e$，其渐近稳定当且仅当 $K_D>0$ 且 $K_P>0$，能量
$ V(e,e')=frac(1,2)lr(e'+frac(K_D,2)e)^2+frac(1,2)lr(K_P+frac(K_D^2,4))e^2 $
沿解满足 $V'=-frac(K_D,2)lr((e')^2+K_P e^2)$，从而指数衰减。滑动窗口估计经分部积分等于核与余项的平均，因而精确恢复常余项，并具有单位 $L^infinity$ 增益、$frac(L tau,2)$ 的 Lipschitz 误差界及高频正弦衰减；箱形平均和二阶核具有同类性质。
]

#proof[
将控制律代入模型即得误差方程；一阶用积分因子求解，二阶由 Routh–Hurwitz 判据并配方构造能量函数。估计量经分部积分消去状态与控制项，常余项由核的零矩恢复，一阶矩给出 Lipschitz 界，卷积形式给出低通增益与正弦衰减。
]

对连续线性算子 $A$，记 $nu(A)=inf_(norm(v)=1)norm(A v)$。若存在 $theta,delta>0$ 使当 $op("dist")(x,Z)<delta$ 时 $theta op("dist")(x,Z)<=norm(E x)$，则称 $E$ 关于 $Z$ 满足局部误差界。称 $F$ 为 $(L_0,L_1)$-Lipschitz，若任意线段上 $norm(F u)$ 有上界，记其上确界为 $M_(x,y)$，且
$ norm(F x-F y)<=(L_0+L_1 M_(x,y))norm(x-y). $
对 $z,v$，令 $H(z,v)=lr(\{ y | lr(chevron.l y-z, v chevron.r)<=0 \})$ 及
$ P(z,v)x=x-frac(lr(chevron.l x-z, v chevron.r), norm(v)^2)v. $
关于集合 $Z$ 的 Fejér 单调序列指 $norm(x_(n+1)-z)<=norm(x_n-z)$ 对所有 $n$ 与 $z in Z$ 成立。

#theorem[误差界、投影收敛与耗散比较][
设 $E$ 在 $x_0$ 的 Fréchet 导数为 $J$ 且 $E(x_0)=0$。若 $nu(J)>0$，则 $E$ 在 $x_0$ 附近满足局部误差界且零点是局部唯一的；有限维非平凡空间中 $nu(J)>0$ 等价于 $J$ 单射。若 $norm(D F(x))<=L_0+L_1 norm(F x)$ 且 $L_1>=0$，则 $F$ 为 $(L_0,L_1)$-Lipschitz，并有指数增量界
$ norm(F x-F y)<=(L_0+L_1 norm(F x))op("exp")(L_1 norm(x-y))norm(x-y). $
连续单调算子的零点集为凸集并满足 Minty 刻画。对 $z$ 及 $y in H(z,F z)$，当 $lr(chevron.l x-z, F z chevron.r)>0$ 时，
$ norm(P(z,F z)x-y)^2<=norm(x-y)^2-frac(lr(chevron.l x-z, F z chevron.r)^2, norm(F z)^2). $
若关于零点集的 Fejér 单调序列满足 $norm(F x_n)->0$，则在真赋范空间中它收敛到某个零点；Hilbert 空间中由绝对连续曲线的 Bochner 积分刻画与 Opial 引理得到相应连续时间唯一性。又耗散不等式 $h'+epsilon h<=epsilon g$ 在 $integral_(t_0)^infinity epsilon(t) dif t = infinity$ 时推出 $op("limsup") h<=op("limsup") g$。
]

证明要点：局部误差界由 Fréchet 余项被线性下界的一半吸收得到；Lipschitz 判据沿线段积分并使用 Grönwall 增长界；投影不等式由勾股恒等式展开，Fejér 单调性把距离下降的耗散项变为可和序列，Opial 引理再锁定极限点；耗散比较由积分因子直接积分微分不等式。

#definition[矩模糊集与极端分布][
对支撑集 $S$、矩函数 $g_i$ 和上界 $c_i$，矩模糊集为
$ cal(M)(S,g,c)=lr(\{ mu | mu(S^c)=0, quad integral g_i dif mu <= c_i \}), $
其中 $mu$ 遍历 $S$ 上的概率测度，且各不等式对所有指标 $i$ 成立；若所有不等式严格，称 $mu$ 为 Slater 点。在 $lr([a,b])$ 上固定均值 $m$ 与平均绝对偏差 $sigma$ 所得子集记作 $cal(M)_(a,b)(m,sigma)$；当 $a<m<b$ 时，其候选极值测度支撑于 $lr(\{a,m,b\})$，权重为
$ p_a=frac(sigma,2(m-a)), quad p_b=frac(sigma,2(b-m)), quad p_m=1-p_a-p_b. $
此外，以正定矩阵 $hat(S)$ 为中心、半径 $epsilon$ 的 Gelbrich 协方差球用于最坏线性协方差问题。
]

#theorem[矩对偶、极端分布与离散比较][
对偶目标为 $D(psi)=sum_i psi_i c_i+sup_(xi in S)(f(xi)-sum_i psi_i g_i(xi))$。对任意可行 $mu$ 与非负 $psi$ 有弱对偶 $integral f dif mu<=D(psi)$；若指标有限且存在 Slater 点，$f$ 在可行集上可积且有界期望，则强对偶成立且对偶可达。在强制参考矩与尾支配下，矩模糊集弱紧且上确界达到。任一可行测度可不减小 $f$ 的期望地换为至多 $abs(I)+1$ 个原子的可行分布；紧度量空间上的等式矩集由 Bauer 最大原理及 Douglas–Karr 极值点定理得到极值分布与稀疏支撑表示。平均绝对偏差情形在 $sigma>=0$ 且 $p_a+p_b<=1$ 时非空，且任一凹函数的期望下确界由上述三点测度达到。Gelbrich 协方差球上的最坏线性期望满足精确半定强对偶。离散方面，若 $a_(k+1)<=a_k-gamma_k a_k^4$ 且 $gamma_k$ 最终有正下界，则 $a_k=O(k^(-1/2))$；非增可平方和序列满足 $k a_k^2->0$，前缀平方和一致有界给出最佳迭代 $O(k^(-1/2))$、达到精度 $epsilon$ 需 $O(epsilon^(-2))$ 步，而几何 $R$ 线性衰减需 $O(op("log")(epsilon^(-1)))$ 步。Polyak 幂律递推在临界情形给出 $O(frac(op("log") k,k))$ 型界，在次临界情形给出 $O((k+b)^(-c))$ 界；Suzuki 序列引理的两个边界条件均不可去，Chambolle–Dossal 型加权平均在相应可和条件下迫使极限为零。
]

以上结论的证明思路是：弱对偶由逐点不等式积分；强对偶由矩锥分离和 Slater 内点；有限支撑化来自凸包重心及等式单纯形的迭代；极值点由支撑点扰动与 Bauer 原理刻画；离散界则用比较递推、望远镜求和及加权极限。
#context metadata(counter(page).get().first()) <pages>
