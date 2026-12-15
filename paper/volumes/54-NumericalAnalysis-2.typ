#import "/paper/lib/preamble.typ": *
#let unit-label = "数值分析"
#set document(title: "数值分析（2/2）——Numerical Analysis", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[数值分析（2/2）]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Numerical Analysis]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[19 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 时间积分格式的阶、稳定性与保结构构造

设 $E$ 为实 Banach 空间，考虑方程 $y'=f(y)$ 与线性隐式微分代数方程 $M y'=F(y,t)$。单步法由步映射 $Phi_h$ 给出，其局部截断误差为 $Phi_h(y)-phi_h(y)$，其中 $phi_h$ 为精确流。

#definition[Butcher 表与阶段方程][
设 $A=(a_(i j)) in bb(R)^(s times s)$、$b,c in bb(R)^s$。称 $(A,b,c)$ 为 $s$ 级 Butcher 表；若 $c_i=sum_j a_(i j)$ 则称节点相容，若 $i<=j$ 时 $a_(i j)=0$ 则称显式。对 $f:E->E$，阶段向量 $Y=(Y_i)$ 与步输出由
$ Y_i=y_0+h sum_(j=1)^s a_(i j)f(Y_j), quad y_1=y_0+h sum_(i=1)^s b_i f(Y_i) $
给出；非自治情形在 $f$ 的时间变量中代入 $t+h c_i$。
]

#theorem[收缩阶段的唯一性与扰动界][
若 $f$ 为 $L$-Lipschitz，$0<=theta<1$ 且
$ |h| norm(A)_infinity L<=theta, quad norm(A)_infinity=max_i sum_j |a_(i j)|, $
则阶段算子在上确界范数下为 $theta$-压缩，阶段解与单步输出唯一存在。若阶段方程余项不超过 $Delta$、输出余项不超过 $Delta_"out"$，则
$ norm(Y-Y^*)<=frac(Delta,1-theta), quad norm(y_1-y_1^*)<=|h|norm(b)_1 L frac(Delta,1-theta)+Delta_"out". $
变步长情形由离散 Grönwall 估计给出全局误差界。
]

#proof[
阶段差的上确界估计给出压缩率 $|h| norm(A)_infinity L$，固定点定理遂给存在唯一。余项估计把差代入方程并应用压缩率，输出界由三角不等式得到；变步长界是离散 Grönwall 迭代的直接结果。
]

在具体计算中，归一化 Taylor 系数 $u_k=frac(1,k!)u^((k))(t_0)$ 的乘积服从 Cauchy 卷积；Moore 微分卷积递推把 $(u v)'$ 型方程化为系数递推。

对线性隐式 DAE，Rosenbrock–Wanner 表由严格下三角的 $alpha$、下三角且常对角 $gamma_0!=0$ 的 $gamma$ 以及 $b,hat(b)$ 构成，阶段增量 $k_i$ 由含 $M-(gamma_(i i)d t)J_y$ 的次序线性方程确定，主更新与嵌入更新分别为 $y+sum_i b_i k_i$ 与 $y+sum_i hat(b)_i k_i$。

#theorem[Rosenbrock–Wanner 的线性不变量保持][
设 $J_y,J_t$ 为 $F$ 在 $(y,t)$ 的精确偏导数。若连续线性泛函 $phi.alt$ 在包含 $(y,t)$ 及各阶段点的开集上湮灭 $F$，则任一阶段解 $k$ 满足 $phi.alt(M k_i)=0$，从而
$ phi.alt(M(y+sum_i b_i k_i))=phi.alt(M y), quad phi.alt(M(y+sum_i hat(b)_i k_i))=phi.alt(M y). $
]

#proof[
在开集上对 $phi.alt(F(dot.op,dot.op))=0$ 分别关于状态与时间求导，得 $phi.alt circle.small J_y=0$、$phi.alt(J_t)=0$。将阶段方程与 $phi.alt$ 配对，用严格下三角递推消去已知阶段项，即得 $phi.alt(M k_i)=0$；再对 $b$、$hat(b)$ 加权求和即得两式。
]

Pryce 符号矩阵以 $-infinity$ 表示变量缺失；可行偏移对满足 $c_i>=0$ 与 $S_(i j)<=d_j-c_i$，结构值与偏移和满足弱对偶，紧性在最高值横截上取等，归一化保持可行与紧性。

#theorem[分裂、对称与外推][
在 $P times Q$ 上，漂移剪切 $D_h(p,q)=(p,q+h a(p))$ 与踢动剪切 $K_h(p,q)=(p+h b(q),q)$ 的有限交替复合称为分裂步。权重表回文时格式时间可逆；当 $P=Q=E$ 且赋予
$ omega((p,q),(p',q'))=lr(chevron.l p,q' chevron.r)-lr(chevron.l p',q chevron.r), $
若 $a,b$ 的 Fréchet 导数对称，则每个剪切辛，任意复合及子步拼接亦辛。对光滑时间对称单步法，局部阶 $2n+1$ 自动提升为 $2n+2$；Yoshida–Suzuki 对称组合可再升偶数阶。Richardson 外推
$ R_p(f_h,f_(h/2))=frac(2^p f_(h/2)-f_h,2^p-1) $
消去 $h^p$ 首项，用于 Strang 分裂得到四阶全局收敛。三算子 Trotter、Strang、Yoshida 的局部误差分别为 $O(|h|^2)$、$O(|h|^3)$、$O(|h|^5)$，并在斜伴随生成元下保持酉性。
]

#proof[
相邻漂移或踢动剪切按同一向量场合并，故反向权重恰为逆；导数对称使每个剪切保持辛形式，复合遂辛。回文对称性迫使奇次截断项消失；Yoshida–Suzuki 权重的回文性、和为一及奇次矩消失条件逐级消去偶数阶项。Richardson 组合直接代换展开式即消去 $h^p$ 项。
]

#theorem[强稳定保持与 theta 能量恒等式][
若凸泛函 $J$ 被前向 Euler 步 $E_tau(u)=u+tau L u$ 对所有 $0<=tau<=tau_"FE"$ 保持不增，则 Shu–Osher 凸组合阶段递推在相应有效 Euler 步长条件下保持 $J$ 不增；最优三阶三级格式的全部阶段均满足此性质。对 $theta$-权平均 $v_theta=frac(1+theta,2)b+frac(1-theta,2)a$，有
$ lr(chevron.l b-a,v_theta chevron.r)=frac(1,2)(norm(b)^2-norm(a)^2)+frac(theta,2)norm(b-a)^2. $
故 $theta>=0$ 时数值耗散非负并给出望远镜能量不等式；$theta$-权平均对 $C^2$ 函数的二阶截断界为 $frac(1-theta^2,8)M_2 d t^2$。
]

#proof[
Shu–Osher 每一级写成已有阶段的凸组合以及相应前向 Euler 步；凸性使 $J$ 不增。能量式由内积展开，望远镜求和消去端点项；$theta>=0$ 时剩余耗散项非负。
]

离散变分力学取两点离散拉格朗日量 $L_d$，作用量 $S_d=sum_j L_d(q_j,q_(j+1))$；固定端点变分下 $delta S_d=0$ 等价于离散 Euler–Lagrange 方程与动量匹配，三点内阶段作用量也有相同结论。对于平面隐式线性辛对，非奇异 $A,B$ 满足 $op("det") A=op("det") B$ 时 $A^(-1)B$ 保持标准辛形式；一般情形，若 $D Phi$ 满足 $A D Phi=B$ 且 $op("det") A=op("det") B!=0$，则 $D Phi$ 辛。映射的 Jacobi 行列式恒为一等价于体积保持，向量场 Jacobi 迹为零等价于无散度。

在刚性与隐式格式方面，节点相容、权非零的对角隐式辛表必满足 $a_(i j)=b_j$（$j<i$）与 $a_(i i)=b_i/2$，其阶段方程等价于若干隐式中点步的复合。SDIRK 格式要求全部对角元相同；Nørsett 二级三阶表与 Crouzeix 三级四阶表代数稳定且 $A$-稳定，但不 $L$-稳定。Gauss–Radau 配置表具有 $C(M+1)$ 阶段阶与刚性精确性。Prothero–Robinson 的 $S$-稳定性由精确缺陷分解控制，强 $S$-稳定性由刚性精确表保证，而 Alexander 三级三阶 SDIRK 表是唯一 $A$-稳定的常对角三级三阶格式。

== 指数积分与变步长 $L_2$-$1_sigma$ Caputo 离散

#definition[温和解与指数积分][
设 $X$ 为实 Banach 空间，$S(t)$ 为强连续半群。置
$ phi_0(h A)=S(h), quad phi_(k+1)(h A)v = integral_0^1 frac(theta^k, k!) S lr((1 - theta) h) v dif theta . $
给定 $g$ 与初值 $u_0$，在 $[0,T]$ 上满足
$ u(t)=S(t)u_0 + integral_0^t S(t-s) g(s,u(s)) dif s $
的连续曲线称为相应半线性方程的温和解。指数 Euler 一步为
$ S(h)u + h phi_1(h A) g(t,u). $
二阶两阶段指数 Runge–Kutta 格式取内部系数与权
$ a_(21)=c_2 phi_1(c_2 h A), quad b_2=c_2^(-1) phi_2(h A), quad b_1=phi_1(h A)-b_2, $
其中 $c_2 != 0$，于是 $b_1+b_2=phi_1(h A)$ 且 $c_2 b_2=phi_2(h A)$。
]

在 Banach 代数中置
$ phi_j(a)=sum_(k=0)^infinity frac(a^k, (k+j)!). $
则 $phi_0(a)="exp"(a)$，且有无需可逆性的递推
$ a phi_(j+1)(a)=phi_j(a)-frac(1, j!). $
该级数绝对收敛，并有积分表示
$ phi_(j+1)(a)=integral_0^1 frac(theta^j, j!) "exp"((1-theta)a) dif theta , $
它与有界生成元的半群 $phi$-算子一致；此表示还给出 $I-"exp"(i t A)$ 的精确逆及 Neumann 级数。若 $norm(S(t))<=M_A e^(omega t)$，则对 $h>=0$ 有一致估计
$ norm(phi_k(h A))<=frac(M_A, k!) e^(max(omega,0)h) $
及生成元递推 $h A phi_(k+1)(h A)v=phi_k(h A)v-frac(1,k!)v$。

#theorem[增广指数与多项式强制][
设 $A$ 属于完备赋范实代数。将 $A$ 嵌入 $(p+1) times (p+1)$ 分块矩阵，使其 $(0,0)$ 块为 $A$、超对角块为 $I$、其余为零。则该矩阵指数之第 $(0,c)$ 块等于 $phi_c(A)$；把 $A$ 换为 $Delta t A$ 后，该块等于 $(Delta t)^c phi_c(Delta t A)$。因此块向量作用精确给出多项式强制下的 Duhamel 解，指数 Adams–Bashforth 与 Cox–Matthews 四阶格式在多项式强制上精确，且当线性项为零时后者退化为经典四阶 Runge–Kutta 格式。相应地，
$ y(t)=sum_(l=0)^p t^l phi_l(t A)v_l $
解 $y'=A y+sum_(j=0)^(p-1) frac(t^j,j!)v_(j+1)$，而将其从 $t$ 推到 $t+tau$ 只需一次 $phi_p(tau A)$ 计算。
]

#proof[
把 $phi_k$ 的级数代入分块矩阵幂，超对角移位只允许有限次跳跃，取指数即得第 $(0,c)$ 块。缩放与块向量乘法把多项式强制积分化为这些块之和；子步进公式则由 $y(t+tau)$ 的平移展开得到。
]

对变步长指数 Adams–Moulton 格式，矩 $M_m(tau,L)=m! tau phi_(m+1)(tau L)$ 严格正且随 $m$ 递减，由此得到低阶闭式权。对强迫线性方程，左端点与中点 $phi_1$ 变量步格式分别在适当正则下达到一阶与二阶全局收敛。

#theorem[指数平均向量场格式][
设 $M$ 为实对称矩阵，$J$ 为满足 $x^T J x<=0$ 对一切 $x$ 成立的实方阵，并令
$ Phi(t,y)="exp"(t J M)y + t phi_1(t J M) J g. $
则 $Phi$ 满足 $partial_t Phi=J(M Phi+g)$。当 $J^T=-J$ 时能量
$ E(z)=frac(1,2)z^T M z+g^T z $
守恒；当 $x^T J x<=0$ 且 $t>=0$ 时能量耗散。若 $bar(nabla)U$ 为对称两点离散梯度，则一步格式
$ y_1="exp"(h J M)y_0 + h phi_1(h J M) J bar(nabla)U(y_0,y_1) $
具有时间反演对称性，并相应精确守恒或耗散 $U$。
]

#proof[
关键是指数反射恒等式 $"exp"(s J M) phi_1(-s J M)=phi_1(s J M)$ 与对称矩阵的指数合同关系；它把一步增量化为二次型。离散梯度条件 $(y_1-y_0)^T bar(nabla)U(y_0,y_1)=U(y_1)-U(y_0)$ 消去仿射项，交换端点即得反演对称。
]

#definition[非一致 Caputo 离散][
设 $0<alpha<1$，$sigma=alpha/2$，时间网格严格递增，记 $tau_k=t_k-t_(k-1)$、$r_k=tau_k/tau_(k-1)$。在偏移点
$ t_(n-sigma)=(1-alpha/2)t_n+(alpha/2)t_(n-1) $
处，以 $omega_(1-alpha)(x)=x^(-alpha)\/Gamma(1-alpha)$ 为权，在相邻单元上作线性与中点二次插值，所得系数组合记为 $B_(n-k)^((n))$。定义非一致 $L_2$-$1_sigma$ Caputo 离散
$ tilde(D)_tau^alpha w^n=sum_(k=1)^n B_(n-k)^((n)) (w_k-w_(k-1)). $
]

#theorem[卷积核的正性与单调性][
对任意严格递增网格与 $1<=k<=n$，有 $B_(n-k)^((n))>0$，且对角线满足
$ B_0^((n))>frac(4,11 Gamma(2-alpha)) tau_n^(-alpha), quad B_0^((n))>=frac(4,11) a_0^((n)). $
若 $r_k>=4/7$（$2<=k<=n$），则对角占优
$ frac(1-alpha,1-alpha/2) B_0^((n))-B_1^((n))>0. $
若改用统一阈值 $r_*=frac(4036,10000)$，则对所有 $2<=k<=n$ 有严格单调性
$ B_(n-k+1)^((n))<B_(n-k)^((n)). $
]

#proof[
线性系数是正核在单元上的积分，二次修正由中点矩的单调性控制为正；相邻单元比较化为步长比条件。统一阈值支配各阶三次临界根，从而在所有 $alpha in (0,1)$ 上给出单调性与对角分离。
]

引入修正能量核 $C_(n-k)^((n))$，并以相邻差与尾和平方构造离散历史能量 $cal(G)[w^n]$。

#theorem[离散能量耗散][
当 $r_k>=4036\/10000$ 时，$cal(G)[w^n]>=0$，相邻层修正核反单调，且
$ cal(G)[w^n]+sum_(k=1)^n frac(alpha,2-alpha) a_0^((k)) (w_k-w_(k-1))^2
 <= sum_(k=1)^n (w_k-w_(k-1)) (tilde(D)_tau^alpha w)^k . $
同一条件下卷积核半正定：
$ 0<=sum_(k=1)^n v_k sum_(j=1)^k B_(k-j)^((k)) v_j. $
]

#proof[
修正核严格正且随历史指标递减，故历史能量是尾和平方的非负组合，并具层间反单调性。将一步二次耗散不等式求和并用求和分部，即得所示能量不等式；半正定性由同一单调性得到。
]

== 时间积分的稳定性阈值、误差展开与高阶格式

考察标量谐振子经多阶段分裂或力梯度积分所得传递矩阵。对阶段参数 $(a,b,c)$，令
$ A(a)=mat(delim: "(", 1, a X; 0, 1), quad B(b,c)=mat(delim: "(", 1, 0; -b X+2 c X^3, 1). $
阶段表 $((a_j,b_j,c_j))_(j=1)^s$ 的复合矩阵记为
$ K(X)=B(b_s,c_s)A(a_s) dots B(b_1,c_1)A(a_1), $
代入 $X=z$ 得 $K(z)$，并记半迹 $p(X)=frac(1,2)(K_(0 0)(X)+K_(1 1)(X))$。称 $K(z)$ 幂有界，若 $op("sup")_n norm(K(z)^n)<infinity$；其线性稳定阈值与多项式稳定界分别定义为
$ z_* = op("sup") lr(\{ z_0 >= 0 | forall z in [0,z_0), op("sup")_n norm(K(z)^n)<infinity \}), quad z^* = op("sup") lr(\{ z_0 >= 0 | forall z in [0,z_0), abs(p(z))<=1 \}). $
当阶段表关于力或位置对称时，$K$ 的两个对角元均为 $p$，且 $p(-X)=p(X)$、$deg p<=4(s-1)$；若一阶相容，则 $p(z)=1-z^2/2+O(z^4)$。

#theorem[幂有界性与线性稳定阈值][设 $A in "SL"_2(bb(R))$，则 $A$ 幂有界当且仅当 $abs(op("tr") A/2)<1$ 或 $A=plus.minus I_2$；等价地，$A$ 实相似于转角为 $op("arccos")(op("tr") A/2)$ 的旋转矩阵，或可在 $bb(C)$ 上对角化且特征值模为 $1$。对自伴阶段表恒有 $z_* <= z^*$：若 $p(z)^2-1$ 在 $(0,z^*)$ 内的每个偶重零点 $z$ 均满足 $K_(0 1)(z)=K_(1 0)(z)=0$，则 $z_*=z^*$；否则 $z_*$ 等于 $(0,z^*)$ 内使非对角元不全为零的偶重零点所成集合的下确界。]

#proof[由 $op("det") A=1$，特征多项式为 $lambda^2-op("tr")A lambda+1$。特征值不在单位圆上时出现模大于 $1$ 的根，幂必无界；模均为 $1$ 时，互异根可对角化而一致有界，二重根仅在 $A=plus.minus I_2$ 时仍可幂有界。对传递矩阵，$op("det") K=1$，故当 $p(z)=plus.minus 1$ 时特征值重合；若非对角元全消，$K(z)=plus.minus I$，可越过，否则出现非平凡幂零部，首次这样的偶重零点决定阈值。]

例如，两阶段 Strang 表 $[(0,1/2,0),(1,1/2,0)]$ 有 $z_*=2$；双 Strang 表在 $2 sqrt(2)$ 出现非对角元消失的良性偶重零点；而力梯度表 $[(0,-1/2,0),(1/2,2,1/8),(1/2,-1/2,0)]$ 在 $z=2$ 有缺陷偶重零点，故
$ z_*=2<sqrt(2+2sqrt(5))=z^*. $

一般线性方法以 $r$ 阶传播矩阵 $B$ 和增量映射 $Phi$ 描述：一步将阶段向量 $Y$ 变为
$ Y^+ = (B times.o I_E)Y+h Phi(t,Y,h), quad ((B times.o I_E)Y)_i=sum_j B_(i j)Y_j. $
其阶段空间上算子的范数不超过 $norm(B)_infinity$。称方法严格稳定，若 $norm(B^n)_infinity$ 一致有界，且 $1$ 是特征多项式的单根、其余特征值均在开单位圆内。

#theorem[严格稳定格式的全局误差展开][在实 Banach 空间上，设该 $r$ 阶段方法严格稳定，局部缺陷为 $O(h^(p+1))$，起始程序具有相应光滑展开并满足消失条件。则在足够小步长上存在形如
$ Y^([n])-hat(Y)(t_n,h)=sum_(q=0)^(L-1) h^q e_q(t_n)+O(h^L) $
的轨道展开，其中 $e_q$ 为光滑函数；任一阶段分量也有同类展开。降低起始阶时可相应截断。]

该结论的要点是把阶段误差拆为 $1$ 特征方向与其余方向：存在谱投影 $P$ 和群逆 $S$，使互补幂 $(I-P)B^n$ 指数衰减，边界层递推因而可解。局部缺陷的步长射流消失、紧管上的光滑延拓以及离散 Grönwall 估计给出统一轨道界。严格性亦不可削弱：$B="diag"(1,-1)$ 虽幂有界，却有单位圆上的寄生振荡与光滑起始不相容，故光滑全局展开失效。

两导数 Hermite--Birkhoff 表由节点 $c$ 与权重 $B^((1)),B^((2))$ 构成；行求积阶 $q$ 指对次数小于 $q$ 的多项式精确。其两点 Hermite--Taylor 更新为
$ cal(H)_(d t)(u_0,g_0,h_0,g_1,h_1)=u_0+frac(d t,2)(g_0+g_1)+frac(d t^2,12)(h_0-h_1). $
对光滑曲线 $y$，缺陷满足
$ y(t_0+d t)-cal(H)_(d t)(dots)=(d t^5,24) integral_0^1 s^2(1-s)^2 y^((5))(t_0+s d t) dif s, $
故当 $norm(y^((5)))<=M_5$ 时其范数不超过 $M_5 abs(d t)^5 slash 720$。预测与校正阶段方程均归为不动点形式
$ w=b+(alpha_1 d t)R_1(w)-frac(alpha_2 d t^2,2)R_2(w), $
其压缩常数为 $κ=abs(alpha_1 d t)L_1+abs(alpha_2 d t^2 slash 2)L_2$。

#theorem[HBPC 的收缩可解性与收敛阶][设表 $T$ 的行求积阶为 $q>=1$，$R_1,R_2$ 的 Lipschitz 常数分别为 $L_1,L_2$，且
$ norm(B^((1)))_infinity abs(d t)L_1+norm(B^((2)))_infinity d t^2 L_2<1. $
则极限阶段系统有唯一解；四点预测各阶段误差为 $O(abs(d t)^5)$，每经一次校正，误差乘以因子 $β abs(d t)$。于是作 $k$ 次校正所得局部截断误差为 $O(abs(d t)^("min"(4+k,q)+1))$；在一致收缩步长界和足够光滑性下，沿 Lipschitz 向量场解流的全局误差为 $O(d t^("min"(4+k,q)))$。]

指数 Rosenbrock 方法用整个 $φ$ 函数级数吸收线性刚性部。称有限和 $w(Z)=sum_m α_m φ_(k_m)(γ_m Z)$ 为 $φ$ 权，且 $w(0)=sum_m α_m slash k_m!$。对 $u'=F(u)$，令 $J_n=F'(u_n)$、$N_n(v)=F(v)-F(u_n)-J_n(v-u_n)$。显式 $s$ 阶段表 $(c,a,b)$ 的内部阶段、阶段缺陷和一步更新由
$ D_(n,i)=N_n(U_(n,i))-N_n(u_n), quad U_(n,i)=u_n+c_i h φ_1(c_i h J_n)F(u_n)+h sum_(j<i) a_(i j)(h J_n)D_(n,j), $
$ u_(n+1)=u_n+h φ_1(h J_n)F(u_n)+h sum_i b_i(h J_n)D_(n,i) $
给出；仿射方程因 $D_(n,i)=0$ 而一步精确。刚性阶条件要求在全 Banach 代数中成立
$ sum_i c_i^m b_i(Z)=m! φ_(m+1)(Z), $
而弱条件仅保留 $Z=0$ 的标量矩并加入阶段补偿。强条件推出弱条件，但逆命题不真：两阶段四阶格式满足弱四阶而不满足强四阶，三阶段五阶格式满足弱五阶而不满足强五阶，某平行四阶格式甚至不满足弱五阶。

#theorem[三阶段弱刚性五阶格式的收敛][考虑节点 $c=(0,1/2,9/10)$ 的三阶段弱五阶表。设 $F$ 在所考察解邻域内足够光滑，且 $norm(exp(s J_n))<=M e^(ω s)$。引入 $φ$ 权移位 $w^("shift")$，它把 $φ$ 阶提高 $1$ 并保持参数尺度，且满足
$ w(Z)-w(0)=Z w^("shift")(Z). $
弱三、四阶条件在该分解下化为对任意 Banach 代数元素成立的恒等式，包括非交换的阶段补偿。于是局部误差不超过 $C h^6$；结合一步稳定性与离散 Grönwall 估计，在紧区间上全局误差不超过 $C' h^5$，常数只依赖 $M,ω$、区间长度与有限阶导数界，而不依赖 $norm(J_n)$。]

#proof[把 $N_n$ 沿精确解作 Duhamel 展开，并按 $h$ 的幂整理内部阶段。强一、二阶条件消去纯节点项，移位分解配合弱三、四条件消去其余共振项；第四条件的非交换版本保证无需假设 $J_n$ 与缺陷交换。余项由 Taylor--Peano 积分控制，再用一步稳定性作离散 Grönwall 估计即得全局五阶。两个不交换的实 $2 times 2$ 矩阵表明该阶段补偿并非空泛。]

== 线性多步法与 Parareal 时间并行迭代

#definition[线性多步格式与稳定性概念][
设 $k >= 1$，$alpha = (alpha_0, dots, alpha_k)$、$beta = (beta_0, dots, beta_k)$ 为实向量。称
$ sum_(j=0)^k alpha_j y(t + j h) = h sum_(j=0)^k beta_j y'(t + j h) $
为 $k$ 步线性多步格式，其生成多项式为 $rho(zeta) = sum_j alpha_j zeta^j$ 与 $sigma(zeta) = sum_j beta_j zeta^j$。若 $alpha_k = 1$ 则称规范化，若 $beta_k = 0$ 则称显式。定义截断缺陷
$ cal(L)_cal(M)(y,y';t,h) = sum_(j=0)^k (alpha_j y(t + j h) - h beta_j y'(t + j h)), $
并令 $C_0(cal(M)) = sum_j alpha_j$，而对 $q >= 1$，
$ C_q(cal(M)) = frac(1,(q+1)!) sum_(j=0)^k j^(q+1) alpha_j - frac(1,q!) sum_(j=0)^k j^q beta_j. $
若 $C_0 = C_1 = 0$ 则称相容；若 $C_q = 0$ 对所有 $0 <= q <= p$ 成立，则称至少 $p$ 阶相容。记 $C_rho$ 为相应的 Frobenius 伴随矩阵，若存在 $K >= 1$ 使 $norm(C_rho^n)_infinity <= K$ 对所有 $n$ 成立，则称格式零稳定。再令 $pi_(cal(M))(zeta;q) = rho(zeta) - q sigma(zeta)$；若 $alpha_k - q beta_k != 0$ 且 $pi_(cal(M))(zeta;q)$ 的全部复根满足 $|zeta| < 1$，则称 $q$ 属于绝对稳定区域 $cal(S)(cal(M))$。若开左半平面 $lr(\{ q in bb(C) | op("Re") q < 0 \})$ 含于其中，则称格式为多步 $A$ 稳定。
]

由 Taylor 展开直接得到 $C_0(cal(M)) = rho(1)$ 与 $C_1(cal(M)) = rho'(1) - sigma(1)$，故相容等价于 $rho(1) = 0$ 且 $rho'(1) = sigma(1)$。更一般地，至少 $p$ 阶相容当且仅当对每个次数不超过 $p$ 的实多项式 $P$ 都有 $cal(L)_cal(M)(P,P';0,1) = 0$；当 $y in C^(p+1)$ 时，积分余项还给出缺陷由 $h^(p+1)$ 与 $max norm(y^((p+1)))$ 控制的估计。

#theorem[零稳定性与多步收敛][
设 $k >= 1$ 且格式规范化。格式零稳定当且仅当 $rho$ 满足 Dahlquist 根条件：$rho$ 的全部复根位于闭单位圆盘内，且落在单位圆上的根都是单根。若 $f$ 为 $L$-Lipschitz，且 $|h| thin |beta_k| L < 1$，则隐式步存在唯一解；若 $norm(C_rho^n)_infinity <= K$ 且局部截断缺陷不超过 $C h^(p+1)$，则当 $K h |beta_k| L <= 1/2$ 时整体误差为 $O(h^p)$。在常系数复标量方程 $y' = mu$ 上，规范化格式收敛当且仅当它既零稳定又相容。
]

#proof[
关键是把多步递推写成伴随矩阵的迭代，并将局部缺陷求和后用离散 Grönwall 引理吸收来自隐式项的 Lipschitz 贡献。常系数标量方程的收敛性同样归结为伴随矩阵幂的一致有界性与生成多项式在原点的展开条件。
]

#proposition[Dahlquist $G$ 稳定性与稳定域][
在实内积空间上，对元组 $v = (v_0, dots, v_(k-1))$ 令
$ norm(v)_G^2 = sum_(i,j) G_(i j) chevron.l v_i, v_j chevron.r . $
若互素的实多项式 $alpha, mu$ 次数不超过 $k$、最大次数为 $k$，且在 $|zeta| > 1$ 上 $op("Re")(alpha(zeta)/mu(zeta)) > 0$，则 Dahlquist $G$ 稳定性定理断言存在实对称正定矩阵 $G$，使上述二次型给出格式的耗散稳定性估计；其正性可由 Fejér–Riesz 谱分解得到。另一方面，多步 $A$ 稳定等价于左半平面包含于绝对稳定区域；隐式梯形法的绝对稳定区域恰为开左半平面，而 Leap-Frog 方法的绝对稳定区域为空。若 $pi_(cal(M))(zeta;q)$ 在 $|zeta| >= 1$ 有根，则 $q$ 不在绝对稳定区域内；若 $q$ 属于其闭包且有这样的根，则 $q$ 位于稳定域边界。
]

Schur 多项式、满足 Dahlquist 根条件的多项式与 von Neumann 多项式之间形成严格包含链；对实二次多项式 $X^2 - 2 b X + c$，Schur 判据为 $|c| < 1$、$|b| < (1+c)/2$，闭圆盘情形只需将这些严格不等号改为非严格不等号。Adams 方法的 $rho_k(zeta) = zeta^k - zeta^(k - 1)$ 总满足根条件，零稳定性常数可取 $1$；显式 Adams–Bashforth 方法相容当且仅当导数权重之和为 $1$。反向差分公式中，$upright("BDF1")$、$upright("BDF2")$ 为 $A$ 稳定，$upright("BDF3")$ 非 $A$ 稳定，而 $upright("BDF7")$ 因相应多项式存在单位圆外根而零不稳定。

#proposition[变步长 BDF2 与离散正交卷积][
设步长 $tau_k > 0$，$r_k = tau_k / tau_(k-1)$（$k >= 2$）。变步长 $upright("BDF2")$ 的核满足
$ b_0^((n)) = frac(1 + 2 r_n, tau_n (1 + r_n)), quad b_1^((n)) = - frac(r_n^2, tau_n (1 + r_n)), $
其余核为零，并定义后向差分算子
$ D_2 w^n = sum_(k=1)^n b_(n - k)^((n)) (w^k - w^(k - 1)). $
令 $rho_k = r_k / (1 + 2 r_k)$，离散正交卷积核为
$ theta_j^((n)) = cases(tau_n (1 - rho_(n - j)) product_(i = n - j + 1)^n rho_i & "若" j < n, 0 & "若" j >= n). $
则左右正交关系成立：
$ sum_(m=k)^n theta_(n-m)^((n)) b_(m-k)^((m)) = sum_(m=k)^n b_(n-m)^((n)) theta_(m-k)^((m)) = delta_(n k), $
并且 $sum_(m=1)^n theta_(n-m)^((n)) D_2 w^m = w^n - w^(n - 1)$。这些核严格为正，行和为 $tau_n$；当各相邻步长比不超过 $4.8645$ 时，$upright("BDF2")$ 核矩阵与离散正交卷积核矩阵均半正定。另在最大步长 $tau_"max"$ 下，Peano 核截断误差满足 $|u'(t_n) - D_2 u^n| <= frac(1,3) tau_n tau_"max" M_3$。
]

对时间并行迭代，令非负参数 $a,b,gamma,delta$ 给出
$ e_(0,k) = 0, quad e_(n+1,0) = gamma + b e_(n,0), quad e_(n+1,k+1) = a e_(n,k) + b e_(n,k+1) + delta . $
该离散递推具有非负性与比较原理。其生成函数的关键恒等式是
$ (1 - x)^(-(k+1)) = sum_(j >= 0) binom(k + j, j) x^j, $
在 $b zeta < 1$ 及 $a zeta / (1 - b zeta) < 1$ 下，可得二项式型上界。

#theorem[Parareal 误差界与多级收敛][
设 $a,b,gamma,delta >= 0$，则由上述递推定义的误差由显式的二项式加缺陷上界控制。对两层 Parareal，若细求解器具有统一误差，则误差由细求解器缺陷、初值滚动误差及二项式迭代项共同估计；当细求解器为精确传播时，在固定时间区间上误差随迭代次数 $k$ 超线性下降，主阶由 $(a / Delta T)^k$ 刻画。对多级 Parareal，在每次加密因子 $N$、各层固定迭代次数且粗步长按 $Delta T_j = N^j Delta T_0$ 选取时，误差关于层数一致有界；若粗求解器本身精确，则在迭代次数不少于相应块长时有限步终止。
]

#proof[
关键是把误差递推按迭代次数求和，并用负二项级数展开生成函数；非负系数使逐项比较成为可能，从而得到二项式型误差界。对两层格式，固定时间区间上的块长有限，二项式系数与幂次比值的组合给出随 $k$ 的超线性衰减，而细求解器误差作为附加缺陷项出现。多级情形先逐层代入递推，再对各层的误差传播乘积使用几何级数估计，即得关于层数一致的界。
]

== 时间积分的算子分裂与 Runge--Kutta 方法

设 $H$ 与有限族实 Hilbert 空间 $(H_alpha)_(alpha in I)$ 完备，$cal(H)$ 为它们的 $ell^2$ 直和，记 $p=abs(I)$。连续线性算子族 $R_alpha:H -> H_alpha$ 若满足
$ sum_(alpha in I) R_alpha^* R_alpha = 1, $
则称为紧算子标架；其综合算子为
$ S_R(v) = sum_(alpha in I) R_alpha^* v_alpha . $

#definition[块算子][
对 $A in cal(L)(H)$，定义提升块算子 $L_A = S_R^* A S_R$，以及逐分量作用的对角块算子
$ (D_A v)_alpha = R_alpha A R_alpha^* v_alpha . $
再将 $T_A^-$ 定义为对角块为 $1/2 R_alpha A R_alpha^*$、严格下三角块为 $R_alpha A R_beta^*$（$beta<alpha$）的下三角算子，类似地定义严格上三角的 $T_A^+$。
]

#theorem[块分裂的对角优势][
设 $R$ 为紧算子标架。则 $S_R S_R^*=1$，故 $S_R^*$ 为等距，且 $S_R$ 单射当且仅当 $S_R^*S_R=1$。当 $A$ 对称时，$L_A,D_A$ 均对称；若 $0<=A$，则有尖锐估计
$ chevron.l L_A v, v chevron.r <= p chevron.l D_A v, v chevron.r , quad 1/p L_A <= D_A . $
若 $A$ 对称，则 $T_A^-+T_A^+=L_A$、$(T_A^-)^*=T_A^+$，且
$ 2 chevron.l T_A^- v, v chevron.r = chevron.l L_A v, v chevron.r , $
从而 $T_A^-T_A^+$ 半正定。此外，严格正或强制的 $A$ 所诱导的 $L_A$ 保持同样性质，当且仅当 $S_R$ 单射。
]

#proof[
由紧标架恒等式直接得 $S_R S_R^*=1$；于是 $S_R^*$ 保持内积，且 $S_R$ 单射等价于 $S_R^*S_R=1$。将 $L_A$ 的二次型写成 $chevron.l A S_R v,S_R v chevron.r$，并把 $S_R v$ 拆成 $sum_alpha R_alpha^*v_alpha$，利用 $0<=A$ 的 Cauchy--Schwarz 不等式即得对角优势。三角恒等式来自矩阵元分解；对称性给出 $T_A^+=(T_A^-)^*$，故 $T_A^-T_A^+=T_A^-(T_A^-)^*$ 半正定且二次型为一半。最后，严格正性与强制性经 $S_R$ 拉回，单射性决定拉回后是否有非零核。
]

令 $A,D$ 为 $cal(H)$ 上的算子，$tau != 0$。两层 Samarskii 规范步为
$ (1+tau D) ((y_1-y_0)/tau) + A ((y_1+y_0)/2) = phi . $
取 $D=(sigma-1/2)A$ 即得 $sigma$ 加权步。对角分裂对应
$ D=sigma D_A - 1/2 L_A , $
而交替三角因式分解步
$ (1+tau/2 T_A^-)(1+tau/2 T_A^+) ((w_1-w_0)/tau)+L_A w_0=phi $
对应规范正则子 $D=tau/4 T_A^-T_A^+$。三层格式以 $(w_2-w_0)/(2 tau)$ 及对称权 $sigma,1-2 sigma,sigma$ 写成相应形式，其对角分裂阈值由 $p/2$ 降为 $p/4$。

#theorem[分裂格式的能量稳定性][
若 $A$ 对称、$D>=0$、$tau>0$，两层规范步满足单步及逐步求和的能量估计；$sigma$ 加权步在 $0<=A$、$sigma>=1/2$ 时同样稳定。对角分裂在 $0<=A$、$sigma>=p/2$、$tau>0$ 时能量稳定，且当 $0<=sigma$ 时每步唯一可解。交替三角步在 $A$ 对称、$0<=A$、$tau>0$ 时无需稳定参数而能量稳定且唯一可解；三层对角分裂的能量稳定条件为 $sigma>=p/4$。在 $p$ 个一维块上取 $A=1$ 和常系数紧标架，可构造大 $tau$ 失稳步，说明阈值 $p/2$ 与 $p/4$ 均不可降低。
]

#proof[
将规范步与中点平均作内积并移项，可得能量恒等式；正则项 $D$ 非负时该项可消去，逐步相加即得累积估计。对角分裂的正则子由尖锐对角优势保证非负；三角分裂则利用 $T_A^-+T_A^+=L_A$ 及二次型减半关系，将正则子化为半正定乘积。解的唯一性来自正定块 $1+sigma c D_A$ 或三角因子的可逆性。最后的失稳例子由常标架下的标量特征方向直接计算得到。
]

对于 Runge--Kutta 方法，设 $Phi(h)$ 为一步映射，局部 $p$ 阶是指 $Phi(h)-u(t_0+h)=O(h^(p+1))$（$h->0^+$）。节点相容表中，经典二至四阶代数条件分别蕴含解析局部二至四阶，经典四阶表给出标准四级格式；一阶相容表作用于 Lipschitz 向量场时显式步无需步长限制即全局收敛，误差为 $O(h)$。嵌入松弛格式由共享阶段矩阵、若干权组和搜索方向 $d_i=sum_j b_j^i f(t_0+h c_j,Y_j)$ 构成，更新为 $y+h sum_i gamma_i d_i$；它保持被向量场消去的仿射不变量，在权和为一时，时空仿射不变量保持当且仅当时间平移参数等于 $sum_i gamma_i$。辛伴随表的矩阵元取 $b_j-b_j a_(j i)/b_i$，总节点相容；节点相容、正权且辛的经典四阶表自动满足最优控制问题的四阶条件。分区块表在共享节点与权时，其三阶 P 级数条件等价于各分量经典三阶，但四阶条件会出现耦合分离。

#theorem[线性与非线性稳定性判别][
显式 $s$ 级表的稳定多项式次数至多为 $s$；若其总权非零，则绝对稳定域有界，因此不可能 A 稳定，而显式表绝不可能 L 稳定。代数稳定蕴含对任意非自治耗散系统的 BN 稳定，辛表在相应无穷小条件下保持对称二次不变量。Kraaijevanger 绝对单调性迫使阶段矩阵与权逐项非负，并给出显式表所有活跃阶段必须正权的必要条件。隐式梯形、Radau IIA 与 Gauss--Legendre 表分别给出 $(1,1)$、$(1,2)$、$(2,2)$ Padé 稳定函数，依次为 A 稳定或 L 稳定。
]

== 双导数龙格--库塔、变步长 BDF2 与约束两步分裂

#definition[双导数 Runge--Kutta 表][
设 $E$ 为 Banach 空间。一个 $s$ 级双导数 Runge--Kutta 表由两个 $s times s$ 矩阵 $A^{(1)},A^{(2)}$、权向量 $b^{(1)},b^{(2)}$ 及节点 $c$ 组成。称其节点相容，若 $c_i = sum_(j=1)^s a_(i j)^((1))$；显式指两矩阵均严格下三角；显式零阶段指 $c_0=0$ 且首行为零；全局刚性精确指权向量等于末行。对 $1 <= m <= p$（$m=1$ 时略去二阶项），若
$ sum_(j=1)^s b_j^((1)) c_j^(m-1) + (m-1) sum_(j=1)^s b_j^((2)) c_j^(m-2) = frac(1,m), $
则称表具有 $p$ 阶求积；将 $b$ 换为任一矩阵行并把右端换为 $c_i^m/m$，即得 $p$ 阶阶段阶。
]

两类阶数对 $p$ 向下单调，且阶段阶至少 $1$ 等价于节点相容。若表全局刚性精确且末节点为 $1$，则阶段阶 $p$ 推出求积阶 $p$。二者还可等价地表述为：将多项式 $q$ 与其导数 $q'$ 配对，分别在 $[0,1]$ 和各 $[0,c_i]$ 上精确积分；此刻画对 Banach 值被积函数仍成立。

#theorem[阶段方程的可解性][
设 $f,g$ 关于阶段变量分别以 $L_1,L_2$ Lipschitz 连续，$r_1,r_2$ 为相应矩阵各行绝对值和的最大值。若 $theta in [0,1)$ 且
$ abs(h) r_1 L_1 + abs(h)^2 r_2 L_2 <= theta, $
则阶段不动点映射在最大范数下为 $theta$ 压缩，故阶段方程存在唯一解。该解关于初值 Lipschitz 连续，常数为 $(1-theta)^(-1)$，由此定义的一步映射也具有相应的 Lipschitz 稳定性。
]

#proof[
对同一初值的两个阶段向量逐分量估计，$f,g$ 的 Lipschitz 条件与行和界直接给出差的上界不超过上述系数乘以两向量的最大范数，因而映射为压缩映射。压缩映射原理给出存在唯一性；比较两个初值对应的固定点，得到所述 Lipschitz 常数。读出映射的稳定性由同样的紧估计立即得到。
]

对两两不同的节点 $c_1,dots.h,c_s$，令 $lambda_j$ 为 Lagrange 基函数，并置
$ h_j^((2))=(x-c_j) lambda_j^2, quad h_j^((1))=(1-2 lambda_j'(c_j)(x-c_j)) lambda_j^2. $
它们分别满足节点值与一阶导数的 Kronecker 条件。由节点值和导数重构的次数小于 $2s$ 的多项式，其误差在节点处有二重零点，故被 $product_(i=1)^s (x-c_i)^2$ 整除，从而该插值多项式唯一且对同次数多项式精确再现。

#theorem[Hermite--Birkhoff 配置表][
在相异节点上取 $a_(i j)^((nu)) = integral_0^(c_i) h_j^((nu))(t) dif t$，并令 $b_j^((nu))=a_(s j)^((nu))$，得到 $s$ 级 Hermite--Birkhoff 配置表。它恰有最大阶段阶 $2s$，并同时具有 $2s$ 阶求积；在给定节点上，同时达到这两个最大阶的表是唯一的。节点为 $0$ 时相应行为零，节点为 $1$ 时相应行等于权，故等距配置表具有显式零阶段与全局刚性精确性。
]

当节点均位于 $[0,1]$ 时，一般 $p$ 阶求积或阶段阶规则的 Banach 值误差由 Taylor 余项控制为 $O(abs(h)^(p+1))$，只需相应阶导数有界。二节点等距表恰为四阶 Lobatto 表，但它不满足五阶求积条件，说明最大阶上界是尖锐的。

对步长比 $rho >= 0$，变步长 BDF2 的权为
$ alpha_0(rho)=frac(1+2rho,1+rho), quad alpha_1(rho)=-(1+rho), quad alpha_2(rho)=frac(rho^2,1+rho). $
定义外推 $cal(E)_rho(u_c,u_p)=(1+rho)u_c-rho u_p$ 及差商算子
$ cal(D)_(h,rho)=h^(-1) (alpha_0 u_n + alpha_1 u_c + alpha_2 u_p). $
三项权之和为零；外推对仿射曲线精确，差商对所有二次多项式精确。若 $u$ 三次连续可微、$norm(u''') <= M_3$ 且 $rho >= rho_0>0$，则局部截断误差满足
$ norm(cal(D)_(h,rho)-u') <= frac(1+rho_0^(-1),6) M_3 h^2. $

#theorem[BDF2 的零稳定阈值][
令 $theta(rho)=rho^2/(1+2rho)$。它在 $[0,infinity)$ 上严格递增，并在 $rho^*=1+sqrt(2)$ 处等于 $1$，因此 $theta(rho)<1$ 当且仅当 $rho<rho^*$。当 $rho>rho^*$ 时，齐次 BDF2 递推从 $y_0=0$、$y_1>0$ 出发的解严格增长且无界；例如 $rho=5/2$ 已给出不稳定例子。故 $1+sqrt(2)$ 是精确的零稳定阈值。
]

考虑约束哈密顿系统 $dot q=M^(-1)p$、$dot p=-nabla V(q)+g'(q)$ 的伴随乘子，以及位置约束 $g(q)=0$ 和速度约束 $g'(q)M^(-1)p=0$。广义 RATTLE 半步依次作势能踢、质量逆漂移和第二次势能踢，并在两侧用约束导数乘子校正，使终点满足两项约束；标准 RATTLE 对应权 $(h/2,h,h/2)$。约束切向量由 $g'(q) delta q=0$ 刻画；若映射的导数将切向量送到切向量并保持标准辛形式，则称其为约束辛的。

#theorem[广义 RATTLE 的辛性与时间反演][
若 $g$ 在 $q$ 处二阶连续可微，则约束乘子项的导数对称。由此，广义 RATTLE 半步的任一局部可微分支都是约束辛的；两个相容分支的复合仍约束辛，故整个约束两步分裂步保持辛形式。步长变号并将乘子逆序变号可实现时间反演，配合速度翻转也有相应反演。当 $b=1/4$ 时，两步分裂恰为步长 $h/2$ 的两次标准 RATTLE 步。
]

速度投影在相应复合算子可逆时存在且唯一，标量约束下乘子有闭式公式。无约束时，该格式退化为通常的对称两步分裂；单位圆约束的摆模型给出非退化的辛性见证，而质量逆不对称时辛性会被破坏。

== 多变量下集插值、Leja 序列与弱 Marcinkiewicz–Zygmund 不等式

#definition[下集网格插值][设 $A subset bb(N)^d$ 为有限下集，即 $nu in A$ 且 $mu <= nu$ 逐坐标时必有 $mu in A$。给定坐标节点 $p_i(k)$，记 $P_A = lr(\{ (p_i(nu_i))_(i=1)^d | nu in A \})$，并令 $Pi_A$ 为指数多重集均在 $A$ 中的多项式空间。记 $J(a)$ 为矩形盒上的张量积插值，并定义
$ c_A(nu) = sum_(epsilon in lr(\{0,1\})^d) (-1)^(|epsilon|_1) 1_A(nu + epsilon). $]

#theorem[下集插值的组合表示与拟最优性][设各坐标节点两两不同。对任意 $f$，存在唯一的 $I_A f in Pi_A$ 在 $P_A$ 上等于 $f$，且
$ I_A = sum_(nu in A) c_A(nu) J(nu + 1). $
在立方体 $[-1,1]^d$ 上，令 $Lambda(P_A)=norm(I_A)_infinity$，则
$ Lambda(P_A) <= sum_(nu in A) abs(c_A(nu)) product_i L_i(nu_i + 1), $
其中 $L_i(a)$ 是第 $i$ 个坐标前 $a$ 个节点的一维前缀 Lebesgue 常数；对矩形盒等号成立为乘积。若 $E_A(f)$ 为 $Pi_A$ 中的最佳一致逼近误差，则
$ norm(f - I_A f)_infinity <= (1 + Lambda(P_A)) E_A(f). $]

#proof[关键是按逐坐标极大元作容斥。下集可分解为极大矩形盒的阶梯并，故 $I_A$ 可写成这些盒的交上的包含排除和；展开即得 $c_A$ 的表达式。矩形盒算子的范数按张量积分解为各一维 Lebesgue 常数的乘积，求和便给出组合界。唯一性来自盒插值在张量 Lagrange 基下的三角结构，而 Lebesgue 不等式由 $I_A$ 保持 $Pi_A$ 得到。]

下面讨论边界消失的多项式基。设 $a<b$，令 $beta_(a,b)(x)=(x-a)(b-x)$，并取
$ B_(j,m)^([a,b])(x)=beta_(a,b)(x) b_(m,j) lr((x-a)/(b-a)), quad 0 <= j <= m, $
其中 $b_(m,j)$ 是标准 Bernstein 基。这些函数在两端为零、在开区间严格为正，在 $a$ 处有 $j+1$ 重零点；它们的张成恰是次数不超过 $m+2$ 且在 $a,b$ 为零的多项式空间，维数为 $m+1$。记其质量矩阵与刚度矩阵为 $C,S$。

#theorem[修正 Bernstein 的变分性质][当 $a<b$ 时，$C$ 正定且可逆，并满足离散 Poincaré 不等式
$ v^T C v <= frac((b-a)^2, 4) v^T S v quad (v in bb(R)^(m+1)). $
因此 $alpha S + beta C$ 在 $alpha>0$ 且 $beta> -4 alpha/(b-a)^2$ 时正定。对 $u=theta_0+sum_(j=0)^m c_j B_(j,m)$，将 $-u''$ 对 $B_i$ 作检验时边界项消失，所得刚度项正是 $(S c)_i$，与平移 $theta_0$ 无关；故边界平移的 $L^2(a,b)$ Galerkin 投影由 $C c=r$ 唯一确定，并满足正交性与勾股恒等式。]

在复单位圆盘上，称满足 $z_0=1$ 且每步使 $product_(k<n) abs(z-z_k)$ 在闭单位圆盘上取最大值的序列为圆盘 Leja 序列。

#theorem[Leja 序列的二进制结构与 Joukowsky 转移][Leja 序列的节点多项式按二进制位分解为 $product_k (X^(2^k)-c_k)$，其中 $abs(c_k)=1$ 并满足进位关系；其前 $2^r$ 项恰为 $2^r$ 次单位根，后半块与前半块按共轭径向配对。对含 $1$ 与 $-1$ 的实节点集 $P subset [-1,1]$，其单位圆原像 $Z$ 满足 $|Z|=2|P|-2$，且 $P$ 上的实 Lebesgue 函数由 $Z$ 的圆盘 Lebesgue 常数控制。单位根节点的 Lebesgue 常数还满足 $U_(2^r) <= 4(r+1)$ 与 $U_(M N) <= U_M U_N$。]

最后转向弱 Marcinkiewicz–Zygmund 估计。设 $mu$ 为有限测度，$Phi={phi_j}$ 为 $L^2(mu)$ 正交规范族；对一个求积规则 $(w,x)$，记 Gram 矩阵
$ G = lr((sum_l w_l phi_j(x_l) phi_k(x_l)))_(j,k), $
并设其有序特征值为 $lambda_1 <= ... <= lambda_n$，令
$ eta^*(Phi) = max(abs(1-lambda_1), abs(1-lambda_n)). $

#theorem[弱 MZ 常数的谱刻画][在 $op("span") Phi$ 上，求积规则满足弱 MZ 界 $(A,B)$ 当且仅当 $A <= lambda_1$ 且 $lambda_n <= B$；满足相对误差常数 $eta$ 当且仅当 $eta^*(Phi) <= eta$。此外 $eta^*(Phi)$ 等于 $I-G$ 的欧氏算子范数，故正定性、欧氏条件数及这些最优常数在正交换基、正缩放推前与可逆仿射变换下不变；在 $Pi_n(bb(R)^d)$ 上还有完整的仿射与基不变性。若矩内积逐项趋于 $delta_(j k)$，则 $G -> I$、$eta^* -> 0$、条件数趋于 $1$；均匀分布与 Halton 序列给出相应的 QMC 稳定性。另一方面，实轴上的非负 $k$ 点规则在 $k <= n$ 时必有 $lambda_1=0$ 且 $eta^* >= 1$；$k$ 点高斯规则在 $n=k$ 时对角谱为 $(0,1,...,1)$，达到 $eta^*=1$，张量积情形只要某坐标 $k_r <= n$ 便出现同一屏障。]

利用上述谱刻画，离散最小二乘投影的 $L^2(mu)$ 误差可由 $sqrt(B/A)$ 或 $sqrt((1+eta)/(1-eta))$ 控制，精确性放松的超插值以及紧空间上的最佳一致逼近也纳入同一框架。

== 多调和样条、散点插值与多项式网格

设 $d >= 1$，多指标 $alpha in bb(N)^d$ 对应单项式 $x^alpha = product_(j=0)^(d-1) x_j^(alpha_j)$。总次数不超过 $m$ 的多项式函数构成空间 $Pi_m(bb(R)^d)$，其维数为 $binom(d + m, m)$。这类多项式空间对仿射变换、代换以及有限并保持不变。

#definition[多调和核][
当 $ell >= 1$ 时定义径向轮廓
$ phi_ell(r) = cases(r^ell & "若" ell "为奇数", r^ell log r & "若" ell "为偶数") $
及核 $Phi_ell(x, y) = phi_ell(norm(x - y))$，并记 $tilde(Phi)_ell$ 为适当符号归一化后的核。另记 $K_t(x, y) = exp(-t norm(x - y)^2)$ 为高斯核。
]

高斯核对任意 $t > 0$ 都是严格正定的。对多调和核，当 $m >= floor(ell / 2)$ 时，符号归一化核在总次数不超过 $m$ 的多项式上是严格条件正定的；若权系数消去这些多项式，则相应的二次型为零只能说明权系数全为零。

#theorem[鞍点系统的可逆性与插值][
设节点 $x_i$ 互异，记 $A = (Phi_ell(x_i, x_j))$，$P = (x_i^alpha)$，并令
$ M = mat(delim: "(", A, P; P^T, 0). $
对 $ell >= 1$ 与 $m >= floor(ell / 2)$，矩阵 $M$ 可逆当且仅当节点族对 $Pi_m(bb(R)^d)$ 是唯一可解的，即 $P^T c = 0$ 且 $P a = 0$ 分别迫使 $c = 0$、$a = 0$。若 $M$ 可逆，取 $(c, a)$ 满足 $M(c, a)^T = (f(x_i), 0)^T$，则
$ s_f(z) = sum_i c_i Phi_ell(z, x_i) + sum_(|alpha| <= m) a_alpha z^alpha $
在节点处精确插值 $f$，其径向系数消去全部次数不超过 $m$ 的多项式矩，并且精确再现 $Pi_m(bb(R)^d)$ 中的多项式。特别地，$s_f$ 连续，且在节点之外任意阶光滑，并具有刚体运动不变性。
]

#proof[
关键是条件正定性与唯一可解性。若 $M(c, a) = 0$，则 $A c + P a = 0$ 且 $P^T c = 0$；用 $c^T$ 左乘第一式，条件正定性迫使 $c = 0$，再由 $P a = 0$ 与唯一可解性得 $a = 0$。反之，非唯一可解性直接给出非零的 $(0, a)$ 零向量。节点数少于 $binom(d + m, m)$ 时必不可逆，这也给出基数障碍。
]

相应的基数函数 $psi_i$ 满足 $psi_i(x_j) = delta_(i j)$、单位分解和多项式再现，并可用 Schur 补 $P^T A^(-1) P$ 显式表示。据此，多调和 RBF-FD 拉普拉斯权满足 $w_i = Delta psi_i(z_0)$，对三次核的插值和次数不超过 $m$ 的多项式均精确；还成立 $h^(-2)$ 尺度律、刚体运动不变性以及全局误差方程 $A e_"op" = e_"sol"$。

#theorem[多调和 Kansa 配置][
当 $ell >= 3$ 时，$z |> phi_ell(norm(z - y))$ 在任意实内积空间上全局为 $C^2$；作为配置中心 $A$ 的函数，核在 $A != y$ 处实解析，而在中心 $y$ 处非解析。对法向导数及椭圆算子作用也有同样的孤立非解析性。因此，当配置节点互异时，相应内部、Dirichlet 与 Neumann 函数泛函线性无关。进一步，若 $d >= 2$，$ell >= 3$，中心按关于 Haar 测度绝对连续的概率律独立随机选取，且内部节点处的主矩阵椭圆，则 Kansa 配置矩阵以概率 $1$ 可逆，从而相应线性系统几乎必然唯一可解。
]

经典 Shepard 权由距离幂 $norm(x - x_i)^(-mu)$ 归一化得到，并在节点处延拓为 $delta_(i j)$，故插值算子满足节点插值、单位分解与常值再现；其正则阶为 $ceil(mu) - 1$，Franke--Nielson 与多节点变体具有相应性质。

#theorem[散点局部多项式插值][
在有界区域上，分离半径不超过填充半径，而半径为 $R$ 的球内节点数受 $(1 + R / q_X)^s$ 控制。若局部模板的节点数等于 $binom(s + m, m)$，缩放 Vandermonde 矩阵的最小奇异值不小于 $sigma_0 > 0$，则模板对次数不超过 $m$ 的多项式唯一可解，局部插值的 Lebesgue 常数不超过
$ sqrt(binom(s + m, m)) dot B / sigma_0, $
其中 $B$ 是基函数在相应球上的统一上界。若被插值函数在包含相应球的邻域内属于 $C^(m+1)$，则插值误差可由 $(m+1)$ 阶导数上界与 $h^(m+1)$ 控制。
]

#definition[多项式范数集与容许网格][
设 $K subset bb(R)^d$ 紧致。有限集 $X subset K$ 称为次数 $n$、常数 $c$ 的多项式范数集，如果对每个次数不超过 $n$ 的多项式 $p$ 都有
$ sup_(x in K) |p(x)| <= c sup_(x in X) |p(x)|. $
若存在序列 $X_n subset K$ 与常数 $C, alpha$，使得每个 $X_n$ 都是 $c$-范数集且 $|X_n| <= C n^alpha$，则称 $X_n$ 为容许多项式网格。若采样投影的 Lebesgue 常数为 $L$，而 $A$ 为相应离散范数，则 $A <= L <= c A$，因而可由网格范数对 $L$ 作双侧估计。
]

#theorem[Chebyshev 乘积与次周期三角网格][
记 $chi_m = sec(pi / (2 m))$。当 $m >= 2$ 时，$chi_m > 1$ 且 $chi_m -> 1$；一阶 Chebyshev 零点集与 Chebyshev--Lobatto 点集都是相应阶数的角网格。若 $S$ 是阶数 $m n$ 的角网格，则乘积网格 $S^d$ 是单位立方体上次数 $n$、常数 $chi_m$ 的多项式范数集；取 Chebyshev 零点网格即可得到单位立方体上的容许多项式网格。对长度不超过 $2 pi$ 的区间 $[a, b]$，由 Videnskii 次周期三角微分不等式可得相应的三角多项式网格范数估计。
]

== 区间算术与区间分析

#definition[实闭区间][设 $a,b in bb(R)$ 且 $a <= b$，记 $I=[a,b]$。称 $x$ 属于 $I$ 当且仅当 $a <= x <= b$。其中点为 $m(I)=frac(a+b,2)$，半径为 $r(I)=frac(b-a,2)$，宽度为 $b-a$；于是 $x in I <=> abs(x-m(I)) <= r(I)$，且任一非负半径 $r$ 与中心 $m$ 确定区间 $[m-r,m+r]$。]

区间的加法、减法与数乘按 Minkowski 和理解，乘法由四个端点乘积的最小值与最大值给出；平方在 $0 in I$ 时保留 $0$，倒数仅在 $0 in.not I$ 时有定义，非负区间可精确开方。区间扩张序等价于外层区间的两端分别包住内层区间的两端。

广义 Hukuhara 差由端点差的范围给出：
$ I minus.o_{"gH"} J = [min (a-c, b-d), max (a-c, b-d)] $
其中 $I=[a,b]$、$J=[c,d]$。相应的弱 $L U$ 序为 $a<=c$ 且 $b<=d$；区间范数取 $max(abs(a),abs(b))$。以区间范数定义 $g H$ 连续性与 Lipschitz 连续性，并以前向差商极限定义 $g H$ 方向导数与梯度。

#theorem[广义 Hukuhara 凸分析][设 $E$ 为有限维实赋范空间，$F:E -> bb(R)$ 的取值改为扩展闭区间，并在有效域外记为 $+infinity$。若 $F$ 凸，则它在有效域内部的每个紧子集上 $g H$-Lipschitz；对有效域内部任一点及任一有效方向，前向 $g H$ 导数存在并受割线上界控制。边界点可以失效：$F(t)=[-sqrt(t),-sqrt(t)]$ 在 $t=0$ 沿正方向不存在有限前向 $g H$ 导数。]

逐坐标取闭区间得到 $bb(R)^d$ 中的轴对齐闭盒 $B=product_i [a_i,b_i]$。连续函数在紧盒上的像是紧连通集，因而其精确值域为闭区间 $[min f,max f]$；例如 $x^2$ 在单位区间上的值域为 $[0,1]$，而 $x+y^2$ 在单位正方形上为 $[-1,2]$，相应上确界范数为 $2$。仿射函数在盒上的最大值在角点取得：
$ max_(x in B) (sum_i v_i x_i + c) = sum_i (max(v_i,0) b_i + min(v_i,0) a_i) + c . $
同时二分所有坐标所得子盒覆盖原盒，并使各坐标半径减半；这给出分支定界包络的可靠性。双线性项的 McCormick 包络及一维凸、凹和双段 $S$ 形函数的线性松弛亦由此类角点界与仿射代入得到。

Horner 递推在任意交换半环中精确等于单项式和；若每步加乘均保持包含关系，则区间 Horner 值包含多项式真值，且次数 $n$ 只需 $2n$ 次算术运算。该结论适用于实区间、有理区间与复矩形或圆盘区间；在模为 $1$ 的点圆盘上输入不放大半径，一般情形则得到 $R^n$ 型的半径增长界。

复数区间有矩形型 $[a,b] times [c,d]$ 与圆盘型 $\{z in bb(C) | abs(z-m)<=r\}$。加法、取负与共轭逐分量或保中心进行，矩形乘法按实虚部的笛卡尔公式传播；圆盘乘法的半径按 $r_1 abs(m_2)+r_2 abs(m_1)+r_1r_2$ 传播。圆盘与矩形可通过取实虚部区间或外接圆相互包络转换。

模糊数由截集端点函数 $L,U:[0,1] -> bb(R)$ 描述，其 $alpha$ 截集为 $[L(alpha),U(alpha)]$，水平隶属函数为
$ h_a(alpha,mu)=L(alpha)+(U(alpha)-L(alpha)) mu . $
粒度度量为 $d_"gr"(a,b)=sup_((alpha,mu) in [0,1]^2) abs(h_a(alpha,mu)-h_b(alpha,mu))$，它等于端点上确界公式中的最大值，并给出度量、平移不变性与非负齐次性。粒度连续性按 $d_"gr"$ 定义；粒度可微性要求水平隶属函数的差商在单位方上一致收敛。粒度积分对各截集端点分别积分，故与水平隶属函数可交换；若两函数逐点距离不超过 $M$，则其积分距离不超过 $M(b-a)$。逐点水平隶属函数可微并不保证粒度可微。

实区间矩阵 $A$ 由下界矩阵 $A_-$ 与上界矩阵 $A_+$ 逐项给出，其中点矩阵与半径矩阵分别为 $A_m=(A_-+A_+)/2$、$A_r=(A_+-A_-)/2$。修正中点分裂 $tilde(A)_m$ 在对角线取 $(A_-)_(i i)$、非对角线取 $(A_m)_(i j)$，修正半径 $tilde(A)_r$ 在对角线取 $0$、非对角线取 $(A_r)_(i j)$。

#theorem[对称区间矩阵的谱下界][设 $A=[A_-,A_+]$ 为实对称区间矩阵，$S in A$ 对称，$lambda_1$ 表示最小特征值，$rho$ 表示实谱半径。记
$ gamma(A)=min_i lr((A_-)_(i i)-sum_(j != i) max(abs((A_-)_(i j)),abs((A_+)_(i j)))) . $
则对任意对称位移矩阵 $E$ 有
$ gamma(A)<=lambda_1(S), quad lambda_1(tilde(A)_m+E)-rho(tilde(A)_r+abs(E))<=lambda_1(S), $
以及 Mori--Kokame 下界
$ lambda_1(A_-)-rho(A_+-A_-)<=lambda_1(S) . $
特别地，分别取 $E=0$、对角半径矩阵或 $A_r$ 均得可直接计算的下界；这些下界若为正，便是相应区间矩阵全体对称成员正定的判据。]

#proof[第一个不等式由 Gershgorin 圆盘定理结合区间端点界得到：对最大模特征向量的某一行取绝对值，立即得行下界。第二个不等式将区间矩阵写成修正中点加修正半径的扰动，利用实谱半径对逐项非负矩阵的单调性及扰动界。最后一个不等式只比较下界矩阵与其对称偏差；三种判据的正定性均由最小特征值为正直接推出。]

#theorem[区间 Gauss--Seidel 与区间 M-矩阵][考虑含参数线性组 $M x=b$，其中 $M in A$、$b in [b_-,b_+]$。设 $N_- >=0$ 且 $rho(N_+)<1$，并设 $b_- >=0$。则方程 $(1-N)x=b$ 的解集有精确包络盒
$ H_i=lr([((1-N_-)^(-1) b_-)_i, ((1-N_+)^(-1) b_+)_i]) . $
从任一包含解集的初始盒出发，逐坐标取正对角元并用总化交截进行区间 Gauss--Seidel 扫描，其下端点单调不减而收敛到 $H^-$，上端点单调不增而收敛到 $H^+$。]

#proof[由 Perron--Frobenius 理论，$rho(N_+)<1$ 蕴含 $1-N_+$ 及其下界逆均为非负矩阵；逆矩阵对 $N$ 逐项单调，故非负右端给出上下两个极值解，恰达到上述端点。Gauss--Seidel 更新映射保持区间序，且正对角消元使每次扫描收紧包络；在区间 M-矩阵条件下，上下端点的单调迭代分别夹逼两个精确端点。]

== 数值线性代数中的算子、预条件与随机化方法

本节讨论有限维数值线性代数的若干主线：矩阵值算子的变分理论、低秩更新与投影、区域分解与多重网格，以及随机化方法。统一使用 Frobenius 内积 $lr(chevron.l X,Y chevron.r)_F = op("tr")(X^T Y)$ 与 Euclidean 谱范数。

#definition[多项 Sylvester 算子][
设 $A_i in M_(m m)(bb(R))$，$B_i in M_(n n)(bb(R))$。定义
$ cal(L)(X) = sum_i A_i X B_i, quad X in M_(m n)(bb(R)). $
其向量化由 Kronecker 矩阵 $K = sum_i B_i^T ⊗ A_i$ 表示：
$ op("vec")(cal(L)(X)) = K op("vec")(X). $
在 Frobenius 内积下，伴随算子为 $cal(L)^T(X)=sum_i A_i^T X B_i^T$；若所有 $A_i,B_i$ 对称，则 $cal(L)$ 自伴且 $K$ 对称。相应的二次能量泛函是
$ q_(cal(L),C)(X) = 1/2 lr(chevron.l X, cal(L) X chevron.r)_F - lr(chevron.l X, C chevron.r)_F. $
]

#theorem[Fredholm 择一与变分刻画][
有限矩阵算子 $cal(L)$ 满足通常的 Fredholm 五等价。若 $cal(L)$ 自伴且严格正，即 $X != 0$ 时 $lr(chevron.l X, cal(L)X chevron.r)_F > 0$，则 $K$ 正定，方程 $cal(L)(X)=C$ 对每个 $C$ 唯一可解。若所有 $A_i,B_i$ 对称半正定且至少一对正定，则严格正性成立。对任意子空间 $W$，在仿射子空间 $X+W$ 上极小化 $q_(cal(L),C)$、Galerkin 正交条件 $lr(chevron.l C-cal(L)Z, w chevron.r)_F=0$（$w in W$）、以及极小化能量范数和能量二次型三者等价，并满足勾股能量恒等式。
]

#proof[
严格正性推出 $cal(L)$ 单射，有限维线性算子单射即满射，故唯一可解。若 $cal(L)$ 还保持对称性，则由 $C=C^T$ 得 $cal(L)(X-X^T)=0$，单射性给出 $X=X^T$。变分部分只需把 $q_(cal(L),C)(Z)$ 在 $X+W$ 上展开，剩余项正是能量二次型与正交残差之和。
]

#theorem[低秩更新与 Woodbury 公式][
设 $D in M_(n n)(bb(R))$、$C in M_(k k)(bb(R))$ 均正定，$V in M_(n k)(bb(R))$。则 $D+V C^{-1}V^T$ 正定，且
$ (D+V C^{-1}V^T)^{-1} = D^{-1} - D^{-1}V (C+V^T D^{-1}V)^{-1} V^T D^{-1}. $
取 $C=1$ 得单位容量版本。若 $P=D+VV^T$，$H=P+R$ 且 $R$ 半正定，则 $P^{-1/2}H P^{-1/2}=1+P^{-1/2}R P^{-1/2}$ 不小于 $1$，其谱条件数由低秩项和残差控制。对任意矩阵 $A$，正交范围投影为 $P_A=AA^+$；有 $P_(A B) <= P_A$（Loewner 序），且当 $B$ 满行秩时 $P_(A B)=P_A$。
]

#proof[
正定性来自 $x^T(D+V C^{-1}V^T)x=x^T D x+(V^T x)^T C^{-1}(V^T x)$。逆公式可直接相乘验证，关键是合并 $C^{-1}$ 与 $C+V^T D^{-1}V$ 两项；取 $C=1$ 即得简化形式。
]

#theorem[数值秩与最优低秩逼近][
矩阵 $A$ 的数值 $ε$-秩定义为
$ op("rank")_ε(A) = inf lr(\{ k in bb(N) | exists Q, op("rank")(Q) <= k, norm(A-Q) <= ε \}). $
当 $ε >= 0$ 时，Mirsky–Eckart–Young 定理表明它恰为 $A$ 的奇异值中严格大于 $ε$ 的个数；$ε=0$ 时等于代数秩，并随 $ε$ 单调不增。对双边低秩族 $Z B Z^H$，Frobenius 最优核为
$ B_("opt") = (Z^H Z)^+ (Z^H P Z) (Z^H Z)^+, $
对应近似为 $P_Z P P_Z$，其中 $P_Z=ZZ^+$；残差 $P-Z B_("opt")Z^H$ 与所有 $Z B Z^H$ Frobenius 正交，从而有勾股恒等式并达到全局最优。
]

#theorem[Schwarz 预条件与多重网格收缩][
受限加性 Schwarz 预条件取
$ B^{-1} = sum_s R_s^T D_s A_s^{-1} R_s. $
若权重满足离散单位分解 $sum_s R_s^T D_s R_s=1$，则在单位局部算子、对角解耦及非重叠分块等情形预条件精确；右预条件 GMRES 的最小化量仍是未预条件真残差 $norm(f-A u)_2$。两网格粗网格校正为 $C=P(P^H A P)^{-1}P^H$，误差传播 $E_c=1-P(P^H A P)^{-1}P^H A$ 消去粗空间、为幂等投影，并使 $A$-能量满足勾股分解与不增性。加入 $ν$ 步前后平滑得到 $E_("TG")(ν)=S_("post")^ν E_c S_("pre")^ν$；当 $A$ 对称且前后平滑满足 $A$-伴随关系时它 $A$-自伴并给出能量收缩。几何粗化下总自由度不超过 $C_m/(C_m-1)n_0$，故 V-循环工作量为 $O(n_0)$。最优 AMG 中，归一化铅笔 $M^{-1/2}A M^{-1/2}$ 的广义特征值控制两网格因子，最优插值取前若干个广义特征向量。
]

#theorem[随机化范围查找、杠杆得分与 Kaczmarz][
设 $Ω$ 为 $n times (k+p)$ 标准高斯矩阵，$P_(A Ω)$ 为 $A Ω$ 列空间的正交投影。Halko–Martinsson–Tropp 范围查找的 Frobenius 误差以最优秩 $k$ 截断误差的倍数控制，失败概率不超过 $t^{-p}+e^{-s^2}$。杠杆得分 $ℓ_i(A)="Re"((A(A^H A)^+ A^H)_(i i))$ 满足 $0<=ℓ_i<=1$ 且 $sum_i ℓ_i=op("rank")(A)$；按 $ℓ_i/op("rank")(A)$ 抽行得到的草图最小二乘具有 Frobenius 近似保证。随机 Kaczmarz 按行范数平方概率选行，在相容系统中期望平方误差按因子 $1-σ_("min")(A)^2/norm(A)_F^2$ 收缩；含噪情形有有限时域误差界，平均块版本在块谱范数控制下同样收敛。
]

== Krylov 子空间与迭代约化

#definition[Krylov 子空间与残差多项式][
设 $R$ 为交换环，$M$ 为 $R$-模，$f in "End"_R(M)$，$v in M$。对 $k >= 0$，令
$ cal(K)_k(f,v)=op("span")_R \{v, f v, dots, f^(k-1) v\}, quad cal(K)(f,v)=union.big_(k>=0) cal(K)_k(f,v). $
当 $R=K$ 为域且 $M$ 有限维时，记 $d(f,v)=op("dim")_K cal(K)(f,v)$。子空间满足 $cal(K)_(k+1)=cal(K)_k$ 当且仅当 $f(cal(K)_k) subset.eq cal(K)_k$；一经相等，所有更高阶均相同。另定义单位常数项残差多项式集
$ cal(P)_k^((1))(R)=\{p in R[X] | op("deg") p <= k,\ p(0)=1\} =\{1-X q | op("deg") q < k\}. $
]

#theorem[Arnoldi 分解与 Krylov 精确性][
设 $K$ 为域，$A$ 为 $n$ 阶方阵。$k$ 步 Arnoldi 分解指
$ A Q = Q H + h q_("next") e_(k-1)^*, quad Q^* Q=I_k, quad Q^* q_("next")=0, quad norm(q_("next")) in \{0,1\}, $
其中 $H$ 为上 Hessenberg 矩阵。此时 $Q^* A Q=H$；若 $h=0$，则 $A Q=Q H$，且对任意多项式 $p$ 有 $p(A)Q=Q p(H)$。若 $op("deg") p<k$，则
$ p(A)(Q e_0)=Q(p(H)e_0), quad Q^* p(A)(Q e_0)=p(H)e_0. $
修正 Gram--Schmidt 过程在非中断条件 $op("dim")_K cal(K)_j(A,v)=j$ 下构造出这样的分解，并使前 $j$ 个向量正交归一且张成 $cal(K)_j(A,v)$；其子对角元满足
$ cal(K)_(j+1)=cal(K)_j arrow.l.r.double h_(j,j-1)=0 arrow.l.r.double A Q_j=Q_j H_j. $
非约化上 Hessenberg 矩阵的任一非零特征向量的末坐标为非零。
]
#proof[
关键是用修正 Gram--Schmidt 逐列正交化 $A q_r$：与已有基向量的内积给出 $H$ 的第 $r$ 列，剩余向量范数给出次对角元。正交性直接给出 Galerkin 压缩 $Q^*A Q=H$，再对 $j$ 归纳得到单项式与多项式精确性。剩余向量为零等价于当前 Krylov 子空间在 $A$ 下不变，故出现上述中断判据。
]

#theorem[Krylov 方法的变分最优性][
在有限维内积空间中，GMRES 迭代 $x_k in x_0+cal(K)_k(A,b-A x_0)$ 是残差范数 $norm(b-A x)_2$ 在该仿射 Krylov 空间上的极小元，等价于在 $cal(P)_k^((1))$ 中极小化残差多项式；它至多经维数步终止。若 $A$ 为 Hermitian 正定矩阵，共轭梯度迭代唯一极小化 $A$-能量误差，残差多项式刻画给出 Chebyshev 型收敛界及 Greenbaum 相对误差界，并在至多维数步内终止。共轭残差法与 MINRES 在对称情形分别给出残差最小化表述；MINRES 对对称不定算子有两区间 Chebyshev 界；LSQR 是正规方程上的共轭梯度法。
]
#proof[
GMRES 的最优性来自正交投影：仿射 Krylov 空间残差为 $p(A)r_0$，故极小化即在单位常数项多项式中选最小者。共轭梯度法用 $A$-内积的 Galerkin 正交性，使误差与搜索子空间 $A$-正交；残差多项式则把误差写成多项式作用并化为 Chebyshev 极小化问题。有限终止由 Krylov 子空间的维数界直接得到。
]

#theorem[Lanczos 与 Golub--Kahan 约化][
若 $A$ 为 Hermitian 矩阵，其 Arnoldi 压缩矩阵 $T_k$ 为三对角矩阵，三项递推为
$ A q_r=beta_(r-1)q_(r-1)+alpha_r q_r+beta_r q_(r+1), $
并有无条件矩阵关系 $A Q_k=Q_k T_k+beta_(k-1)q_k e_(k-1)^*$。无需非中断或 Hermitian 假设，任意多项式 $p$ 若 $op("deg") p<k$，满足
$ p(A)v=norm(v) Q_k(p(T_k)e_0). $
在 Hermitian 非中断情形，三对角 Lanczos 与修正 Gram--Schmidt Arnoldi 一致，Ritz 值满足 Kaniel--Paige--Saad 的 Chebyshev 收敛界。对矩形矩阵，Golub--Kahan 下双对角化给出双对角压缩及左右 Krylov 子空间，Craig 法与 LSQR 分别以 Petrov--Galerkin 和正规方程极小化解释；分块、全局及度量版本保持相应的块双对角、Frobenius 正交与 $K$-正交 Lanczos 关系。
]
#proof[
三对角性来自 $A=A^*$ 及 Arnoldi 压缩的 Hermitian 性；将 $A q_r$ 与 $q_i$ 作内积，只有 $i=r-1,r,r+1$ 可能非零。无条件精确性只需沿三项递推展开 $A^j v$，无需正交归一假设。Ritz 收敛界通过 Hermite 插值多项式在谱区间上的 Chebyshev 估计得到。
]

#theorem[预条件、灵活与不精确 Krylov 方法][
对称预条件矩阵 $B^(frac(-1, 2)) A B^(frac(-1, 2))$ 保持正定性并与 $B^(-1) A$ 相似，Kantorovich 不等式用谱条件数控制二次型与其逆二次型的乘积。对灵活共轭梯度法，在截断窗口嵌套和相对预条件误差假设下，Notay 收敛定理给出由 $B^(frac(-1, 2)) A B^(frac(-1, 2))$ 的条件数及失真因子控制的能量误差收缩。FGMRES 以逐列变预条件基 $Z$ 构造灵活 Arnoldi 分解 $A Z=V H$，其迭代等价于 $H$ 上的最小二乘问题，且残差随内迭代及重启单调不增。对不精确 Arnoldi 分解 $A V_([m])+F=V H$，真残差可由估计残差与扰动列范数之和界定；Krylov 子空间上的 $phi$ 函数可用增广 Hessenberg 矩阵同时求值，秩一校正给出误差估计。
]

== 前馈神经网络的表示、逼近与复杂度

本节研究实欧氏空间上的前馈人工神经网络，主线为块并行与等深组合、参数微积分与反向传播、紧集逼近及参数复杂度。

#definition[仿射层与前馈网络][
设 $m,n in bb(N)$。仿射层 $L=(W,b)$ 由 $W in bb(R)^(n times m)$、$b in bb(R)^n$ 给出，作用为 $L(x)=W x+b$。给定激活函数 $a: bb(R)->bb(R)$，逐坐标应用并把有限多个维数相容的仿射层串联，得到前馈网络及其实现与维数元组。将输入、输出和偏置按块拼接，把权重排为块对角矩阵，称为同步并行；二元并行对应两块。
]

#theorem[并行与等深组合][
同步并行在拼接输入上逐块独立作用。对同深度、同端点维数的网络 $Phi_0,dots.c,Phi_(n-1)$，将分块复制、同步并行与分块求和复合，得到实现逐点相加的网络
$ Phi(x)=sum_(k=0)^(n-1) Phi_k(x), $
且参数计数随块数平方增长。在 ReLU 激活下，一维两点恒等网络经并行与迭代复合，给出任意维数、任意深度的恒等网络，其参数由维数二次控制。
]
#proof[
块对角矩阵与拼接向量的乘积逐块分离，故并行性成立。等深和按复制、分块作用、求和展开即得结论；恒等网络每一维只需两个 ReLU 节点，故迭代提升深度不改变实现。
]

#theorem[参数空间与反向传播][
每个仿射层的参数空间就是欧氏空间上的矩阵—向量对，Hadamard 逐项乘法与求值映射均连续；$C^k$ 激活使每层及整个网络的实现为 $C^k$。将链中全部权重和偏置展平成参数向量 $theta$，记输出端预激活为 $z^[L](x;theta)$。激活逐层可微时，输入雅可比 $J_x$ 与参数雅可比 $J_theta$ 存在，对输出余切 $delta$ 有
$ delta_x=(J_x)^T delta, quad nabla_theta=(J_theta)^T delta. $
若损失 $ell$ 可微，则参数全梯度为 $(J_theta)^T nabla ell$；对单隐层 sigmoid 网络，沿 Levenberg--Marquardt 阻尼方向可在非驻点处降低平方损失。
]
#proof[
仿射层对参数和输入的偏导分别为输入重复块与单位阵、以及权重。逐层应用链式法则，使余切乘转置权重并加入当前层参数块的贡献，恰为反向递推；合并各层即得两个转置公式与损失梯度。
]

#theorem[定量复杂度与稀疏逼近][
固定维数元组、参数总数至多 $S$、深度至多 $L$ 的 ReLU 标量网络类只有有限多个阈值模式，其伪维数由 $S,L$ 显式控制。稀疏 Freudenthal--Kuhn 帽函数给出盒上的单位分解，相应显式网络的隐宽不超过维数两倍，稀疏参数为维数平方量级。若 $sigma_p(x)=max(x,0)^p$ 且 $p>=m+1$，则稀疏掩码 $sigma_p$ 网络能在盒上以 $O(N^{-m})$ 的误差逼近 Sobolev 球 $W_M^{m,infinity}$，并保持与网格参数无关的一致 Sobolev 界。
]
#proof[
阈值模式由有限多个多项式不等式划分；逐层计数符号模式并相乘，得到伪维数界。帽函数由有限次 ReLU 运算表示；高阶情形先以 Taylor 多项式和基数 $B$ 样条作准插值，再用整流幂精确实现乘法，从而得到误差阶与导数界。
]

#theorem[紧集万能逼近][
设 $sigma: bb(R)->bb(R)$ 连续且不是多项式函数。则任意紧集上的连续标量函数以及向量值映射，都可由单隐层 $sigma$ 网络一致逼近。若 $sigma$ 单调，且两端极限为 $a<b$，即使 $sigma$ 不连续，单隐层网络仍在紧集上一致稠密。光滑非多项式激活及 $tanh$ 深度二网络还能在所有阶导数上逼近。相反，多项式激活不能逼近所有连续函数；恒等激活只产生仿射函数，二次激活不能一致逼近三次函数。
]
#proof[
平移伸缩激活可形成局部峰或单调阶梯，再以紧集上的单位分解拼接。非多项式性保证某一阶差商极限产生局部基，单调压缩情形则可用有限阶梯逼近。$C^k$ 情形先光滑化目标，再对各阶偏导同时使用局部构造；多项式复合仍是多项式，由次数或导数障碍得到反例。
]

同一表示语言也描述序列、图与残差结构。长短期记忆网络的门控更新使隐藏坐标恒在 $(-1,1)$，展开与双向拼接保持光滑性，反向丢弃保持期望无偏。消息传递网络逐轮邻域聚合，其区分能力不超过同轮颜色细化，而在有限属性图族上可达同等能力；可转向层以正交表示和等变双线性收缩实现旋转等变。残差跳跃保持宽度与光滑性，与边界处消失的光滑因子作 Hadamard 乘积后满足齐次 Sobolev 边界条件。

#example[离散误差与物理约束损失][
有限网格上，平均绝对误差不超过均方根误差，后者不超过最大绝对误差；误差剖面 $(0,2)$ 使两级不等式均严格，即 $1<sqrt(2)<2$。物理约束损失为方程、边界和观测残差平方均值的加权和，各项非负；取样集非空且权重为正时，总损失为零等价于方程、边界条件与观测同时满足，精确解因而是全局极小值。空取样集时约定相应损失为零，此退化情形不能作为判别方程成立的依据。
]

== 前馈神经网络的逼近、剪枝与辛结构

前馈网络是若干仿射映射与逐点激活 $sigma$ 的交替复合。给定紧集 $K$ 与连续映射 $f$，若网络实现函数 $Phi_sigma$ 满足 $norm(Phi_sigma(x)-f(x))<epsilon.alt$ 对所有 $x in K$，则称其以精度 $epsilon.alt$ 一致逼近 $f$。

对阈值 $epsilon.alt$ 与激活 $sigma$，令
$ sigma_epsilon(x)=cases(0 & x <= epsilon, sigma(x) & x > epsilon). $
取 $sigma(x)$ 为 $x$ 与 $0$ 的较大者，便得阈值整流线性单元。有限向量的零坐标数与非零坐标数分别称零计数与活跃计数，零计数与坐标总数之比为零稀疏度。剪枝层对每个预激活按相应阈值作硬阈值化，其活跃乘法数只计权重与输入同时非零的乘积。

#theorem[剪枝的误差与复杂度][
若 $sigma$ 单调且在 $(-infinity, epsilon]$ 上非负，则 $abs(sigma_epsilon(x)-sigma(x)) <= sigma(epsilon)$ 对所有 $x$ 成立；对整流线性单元此界可取等号。多层整流网络中，若各阈值不超过 $epsilon.alt$，则逐层误差由与 $epsilon.alt$ 成正比的因子控制；故任给 $delta>0$，存在 $epsilon.alt_0>0$，使阈值不超过 $epsilon.alt_0$ 的剪枝网络仍以 $delta$ 逼近原网络。阈值增大使零计数不减；跨过非零预激活时零计数严格增加。活跃乘法数与被跳过乘积数之和不超过稠密权重总数，某正宽度层有输入被剪为零时活跃乘法数严格减少。
]

#theorem[紧集上的通用逼近][
设 $K subset bb(R)^k$ 紧，$f:K -> bb(R)^D$ 连续。若激活 $sigma$ 连续且非全局仿射，则对任意 $epsilon.alt>0$，存在深度 $2$、输入输出维数为 $k,D$ 的前馈网络以 $epsilon.alt$ 一致逼近 $f$；整流线性单元、$"tanh"$ 及非仿射多项式均为特例。非仿射条件必要，因为仿射激活只产生仿射函数。含隐藏层的 $"tanh"$ 网络在整个定义域上一致有界，故紧性不能一般省略：在全空间上，坐标投影与二次函数都会给出固定精度的反例。
]

#proof[
关键是利用激活的差商生成非恒定的单变量脊函数，再由紧集上的 Stone–Weierstrass 定理得到稠密性；非多项式和非常值多项式激活分别保证坐标方向上的非常数性。沿各坐标组合一维逼近即得标量情形，再逐坐标处理向量输出；紧性给出统一误差，而全局有界性对应非紧反例。
]

#proposition[光滑激活的定量逼近与稀疏参数][
对 $[-1,1]$ 上任意多项式 $P$，存在隐藏宽度至多 $"deg" P+1$ 的 $"tanh"$ 网络以任意精度逼近 $P$，参数数随次数线性增长；逼近 $e^(-a t)$ 与 $"sin"(omega x)$ 的参数数随 $"ln"(1/delta)$ 线性增长。Sigmoid 函数的 $n$ 阶导数由次数 $n+1$、首项系数 $(-1)^n n!$ 的多项式表示，前向差分误差由步长和高阶导数界控制。另有宽度 $3$、深度 $2$ 的 $"tanh"$ 网络以 $13$ 个参数（至多 $11$ 个非零）任意逼近 $[-1,1]^2$ 上的乘法；非零参数计数在并行化下可加，在标量乘法与稀疏扇出复合下不增，稀疏读出与等深求和至多增加一个或隐藏宽度同阶的项。
]

网格工具如下：一维阶梯网络在长度至多 $K delta$ 的区间并集之外给出网格取整，$z$ 维离散网络在体积至多 $z K delta$ 的例外集外给出单元编号与局部偏移；深度 $5$ 的查表网络以 $W^2$ 量级的参数在整数指标上精确实现任意有界 $W times W$ 表。

#theorem[立方体上的全局逼近][
设 $z >= 1$、$s >= 0$、$0 < alpha <= 1$、$B_0 > 0$。若 $f$ 在 $[0,1]^z$ 上连续且绝对值不超过 $B_0$，在 $(0,1)^z$ 上 $s$ 次可微，且直到 $s$ 阶的导数满足指数 $alpha$ 的 Hölder 条件，则对任意 $epsilon.alt>0$，存在适当深度的整流网络 $Phi$，使 $norm(Phi(x)-f(x))<epsilon.alt$ 对所有 $x in [0,1]^z$ 成立。包含边界的 Taylor 余项估计、平移网格上的局部逼近与中位数聚合消除了上述例外集。
]

#theorem[梯度辛网络][
给定 $sigma$、矩阵 $K$ 和向量 $a,b$，令
$ hat(sigma)_(K,a,b)(x)=K^T v, quad v_i=a_i sigma((K x+b)_i). $
若 $sigma$ 可微，则这是势函数 $sum_i a_i F((K x+b)_i)$（$F'=sigma$）的梯度，其导数 $K^T op("diag")(a_i sigma'((K x+b)_i)) K$ 自伴。把 $(x,p)$ 送到 $(x,p+hat(sigma)(x))$ 的上剪切及其反演、送到 $(x+hat(sigma)(p),p)$ 的下剪切均为辛映射；上剪切辛的充要条件是导数处处自伴，非对称线性替代会破坏辛性。交替复合所得网络及显式逆是双射、连续、可微的全局辛同胚；$sigma$ 光滑时任意阶光滑。取 $sigma$ 为 $"tanh"$ 时，网络与逆均为光滑辛映射，且哈密顿方程在变换下保持形式。
]

== Transformer 的解析性质与逼近能力

对 $q,k in bb(R)^(d_k)$，定义伸缩点积相似度
$
s(q,k) = frac(sum_(j=1)^(d_k) q_j k_j, sqrt(d_k)).
$
给定查询序列 $Q_i$、键序列 $K_j$、值序列 $V_j$ 以及每行允许的键指标集 $A_i subset.eq lr(\{1, dots, n\})$，掩码注意力权重和输出分别为
$
alpha_(i j) = cases(0 & "若" j in.not A_i, frac(e^(s(Q_i, K_j)), sum_(r in A_i) e^(s(Q_i, K_r))) & "若" j in A_i),
$
$
Y_i = sum_(j in A_i) alpha_(i j) V_j.
$

#definition[掩码缩放点积注意力][
上述 $s$ 称为查询与键的伸缩点积相似度；$alpha_(i j)$ 称为逐行掩码 softmax 权重，$Y_i$ 称为第 $i$ 个查询的注意力输出。若取
$
A_i = lr(\{ j | 1 <= j <= i \}),
$
则称其为因果掩码；若每行允许全部键，则称为完全掩码。
]

#theorem[注意力的凸性、有界性与因果不变性][
若 $A_i$ 非空，则权重非负且在 $A_i$ 上总和为 $1$，故 $Y_i$ 位于允许值向量的凸包中。特别地，若所有 $j in A_i$ 都满足 $norm(V_j) <= M$，则 $norm(Y_i) <= M$。当 $A_i$ 非空时，$Y_i$ 关于 $(Q,K,V)$ 联合 $C^r$ 光滑。在因果掩码下，第 $i$ 行只依赖 $Q_i$ 以及指标 $j <= i$ 的 $K_j,V_j$；经仿射查询、键、值投影及拼接所得的多头注意力仍保持此因果不变性。
]

#proof[
权重非负且总和为 $1$，故输出是允许值向量的凸组合，欧氏范数界随即由凸性得到。另一方面，权重只经由 $s(Q_i,K_j)$ 依赖 $Q_i$ 与 $j in A_i$ 的 $K_j$，而输出只使用这些 $V_j$，因此因果掩码直接给出逐行不变性。光滑性来自指数函数、有限和商及复合运算的光滑性。多头投影、拼接与再次仿射组合不改变上述依赖关系。
]

#definition[层归一化与残差连接][
设 $d >= 1$、$x in bb(R)^d$，定义坐标均值与方差
$
mu(x) = frac(1,d) sum_(r=1)^d x_r, quad nu(x) = frac(1,d) sum_(r=1)^d (x_r - mu(x))^2.
$
对 $epsilon > 0$ 及增益、偏移 $gamma,beta in bb(R)^d$，正则化层归一化为
$
N_(epsilon,gamma,beta)(x)_r = gamma_r frac(x_r - mu(x), sqrt(nu(x) + epsilon)) + beta_r.
$
对子层映射 $S$，Post-LN 与 Pre-LN 残差分别定义为 $N_(epsilon,gamma,beta)(x + S(x))$ 与 $x + S(N_(epsilon,gamma,beta)(x))$；作用于令牌序列时逐行进行。
]

编码器层由多头自注意力与逐位置 ReLU 前馈子层经两个 Post-LN 残差连接组成，解码器层再插入以编码器输出为键值的交叉注意力。有限堆叠及完整的编码器-解码器映射在激活函数光滑、$epsilon>0$ 时关于输入联合 $C^r$ 光滑；因果掩码保证第 $i$ 个目标输出不受未来目标令牌扰动的影响。对线性输出逐坐标施加逻辑斯蒂函数后，每个输出坐标严格位于 $(0,1)$。若改用 Pre-LN，并通过交叉注意力注入条件序列，则加入逐层条件扰动与输出残差控制后仍保持光滑性；零控制退化为无控制映射，而对潜在序列施加共同特征平移会使输出产生相应的平移。

宽度为 $4$ 的残差 ReLU 前馈模块把 $x$ 映为 $x+F(x)$，其中 $F$ 是两层坐标局部网络。通过只让隐藏层读取一个或两个坐标、只写入一个坐标，可以精确实现截断、阈值平移、区间压平、局部点移动、帐篷尖峰与紧支撑截断开关。将这些模块串联即可完成逐坐标网格量化：坏过渡带的勒贝格测度不超过 $(K+1)eta$，处于好箱内的坐标输出相应箱号，越界坐标输出统一哨兵；随后把各坐标箱号按基数 $K$ 打包为一个标签，并在任一坐标越界时把令牌送入固定越界值。同一套构造还给出全局越界广播、上下文尖峰与均匀均值注意力、标签的上下文哈希以及逐令牌值查找；哈希将标签分离到互不相交的区间并与越界值严格隔开，且只确定到令牌置换，值查找对好令牌精确、对越界令牌输出零。

#proposition[注意力的稳定性][
有限指标集上的 softmax 在欧氏范数下为 $1$-Lipschitz，在从最大值范数到坐标绝对值之和范数的意义下为 $2$-Lipschitz。矩阵逐行 softmax 的每个元素位于 $[0,1]$，在 Frobenius 范数下为 $1$-Lipschitz，且其范数不超过 $sqrt{abs(I)}$。单头矩阵注意力
$
A(X) = sigma(op("rowSoftmax")(X W_"qk" X^T) X W_v) W_c
$
的 Frobenius 扰动由 $norm(X)_"op"$ 的多项式及三个权矩阵的扰动控制；当 $sigma$ 为 $L_sigma$-Lipschitz 且 $sigma(0)=0$ 时，整体映射为 Lipschitz 映射。
]

#theorem[序列转序列 Transformer 的通用逼近性][
设 $p >= 1$ 为有限实数。每个无层归一化的残差 Transformer 块由多头自注意力与逐位置 ReLU 前馈子层组成，每个块及其任意有限堆叠都关于令牌置换等变且连续。对任意 $m,d$，若 $f: bb(R)^(m times d) -> bb(R)^(m times d)$ 连续、紧支撑且置换等变，则对任意 $epsilon>0$，存在由这类块组成的有限堆叠，使其与 $f$ 的 $L^p$ 积分距离小于 $epsilon$；结论同时包含 $m=0$ 与 $d=0$ 的退化情形。反之，存在连续紧支撑但非置换等变的双令牌单特征基准函数，任何置换等变映射对它的 $L^p$ 距离都有正下界。因此去掉置换等变性后，紧支撑 Transformer 堆叠不再具有通用逼近性。
]

== 双线性有限元与协调单纯形网格

设 $T$ 为平面三角形，$lambda_0,lambda_1,lambda_2$ 为其重心坐标，$abs(T)$ 为面积。重心坐标的 Beta 积分公式为

$ integral_T lambda_0^(mu_0) lambda_1^(mu_1) lambda_2^(mu_2) dif x = frac(2 abs(T) thin mu_0! mu_1! mu_2!, (mu_0 + mu_1 + mu_2 + 2)!). $

特别地，三次气泡 $b_T = lambda_0 lambda_1 lambda_2$ 满足 $integral_T 60 b_T = abs(T)$，且 $abs(T)^(-1) integral_T b_T lambda_i lambda_j$ 在对角线上为 $1/420$，非对角线上为 $1/630$。这些恒等式为三角形上的局部质量与气泡函数提供精确积分。

#definition[均匀双线性有限元矩阵][设一维均匀网格步长为 $h$，$G_m$ 与 $T_m$ 分别记其 $P_1$ 质量三对角矩阵和离散拉普拉斯三对角矩阵。二维 $Q_1$ 双线性质量矩阵与刚度矩阵定义为
$ M_(m,h) = M_(m,h)^((1)) times.o M_(m,h)^((1)), quad K_(m,h) = K_(m,h)^((1)) times.o M_(m,h)^((1)) + M_(m,h)^((1)) times.o K_(m,h)^((1)), $
其中 $M_(m,h)^((1)) = (h/6) G_m$，$K_(m,h)^((1)) = h^(-1) T_m$。五点差分 Dirichlet 拉普拉斯为
$ Delta_(m,h) = h^(-2) (T_m times.o I_m + I_m times.o T_m). $
]

#theorem[离散正弦变换对角化][定义 $S_m$ 的元素为 $sqrt(2/(m+1)) sin((i+1)(j+1) pi/(m+1))$。则 $S_m^2 = I_m$，且
$ S_m T_m S_m = upright("diag")(lambda_0, dots, lambda_(m-1)), quad lambda_k = 2 - 2 cos(frac(pi(k+1), m+1)). $
张量积 $S_m times.o S_m$ 同时对角化 $M_(m,h)$、$K_(m,h)$ 与 $Delta_(m,h)$；复提升还对角化任意复铅笔 $mu M_(m,h) + tau K_(m,h)$。因此 $M_(m,h)$ 对称正定并满足 $kappa_2(M_(m,h)) <= 9$；它和一维质量矩阵的条件数均与网格尺度无关。两点、五点及九点模板分别给出稀疏界
$ norm(T_m)_0 <= 3m, quad norm(Delta_(m,h))_0 <= 5m^2, quad norm(M_(m,h))_0 <= 9m^2. $
]

#definition[协调单纯形网格与拉格朗日空间][设 $Omega subset bb(R)^d$ 为开集，$cal(T)$ 是有限个非退化 $d$-单纯形。若这些单纯形的内部两两不交、并为 $Omega$（差零测集），任意交为公共面，且内切半径与直径之比以及各单元直径之比分别受常数 $sigma,Q$ 控制，则称其为 $(sigma,Q)$ 协调、形状正则且拟一致的网格。次数 $k >= 1$ 的协调标量拉格朗日空间由在每个单元上为次数不超过 $k$ 的多项式、跨公共面连续且离开 $overline(Omega)$ 为零的函数组成；向量空间按分量定义。其上有分片梯度 $nabla_h$ 与分片散度 $op("div")_h$。]

#proposition[单纯形迹与多项式逆不等式][对 $sigma$-形状正则单纯形 $T$，其第 $i$ 面 $F_i$ 上的高 $a_(T,i)$ 满足
$ a_(T,i) thin H^(d-1)(F_i) = d thin abs(T). $
存在有界线性 $H^1(T) -> L^2(F_i)$ 迹算子，它在光滑函数上为通常的限制，且在 $H_0^1(T)$ 上为零；相邻单元在公共内面上的迹一致。由此得到高度加权的迹估计、经 $sigma$ 形状正则性缩放后的 $H^1$ 迹估计，以及对所有次数不超过 $k$ 的多项式成立的 $L^2$--$H^1$ 逆不等式。在协调网格上，边界 curl 配对还满足与网格尺寸无关的离散迹估计。]

#theorem[弱形式的无条件估计与可解性][在协调网格上，对零边界向量场有
$ norm(op("div")_h u)_(L^2(Omega)) <= norm(nabla_h u)_(L^2(Omega)). $
Temam 反对称形式的边界通量恒等式表明齐次边界下自配对为零；当边界外流非负时相关能量项非负。连通区域上压力梯度半范数的核恰为常数，故在零均值空间中严格正定。由有限维 Lax--Milgram 定理，右端消去常数的零均值压力 Poisson 方程以及满足正反应与出流条件的齐次 Dirichlet 辅助对流--扩散步骤均有唯一解。]

#theorem[全局插值误差与尖锐性][设 $Omega$ 为凸平面区域，网格为 $(sigma,Q)$ 协调，$k >= 1$。对 $u in W^(k+1,2)(Omega) inter H_0^1(Omega)$（无边界条件时要求凸性），次数 $k$ 的协调拉格朗日节点插值 $I_h^k u$ 满足
$ norm(u - I_h^k u)_(L^2(Omega)) <= C h^(k+1) norm(u)_(W^(k+1,2)(Omega)), quad norm(u - I_h^k u)_(H^1(Omega)) <= C h^k norm(u)_(W^(k+1,2)(Omega)), $
其中 $h$ 为最大单元直径，$C$ 只依赖 $sigma,Q,k$ 和区域。对 $(0,1)^2$ 上的 $N times N$ 均匀三角剖分，这给出 $O(N^(-(k+1)))$ 的 $L^2$ 误差界。次数条件 $k >= 1$ 是最优的：二维 $H^1$ 不存在连续点值估计，而次数 $k+1$ 的多项式可在全部 $k$ 次主格点上消失，故不能被次数 $k$ 插值精确表示。$P_1$ 节点插值还满足离散最大值原理与一致 Lipschitz 稳定性。]

== Krylov 子空间方法：重启、加权与谱终止

#definition[Krylov 子空间][[
设 $A in M_(I times I)(bb(K))$，$b,x_0 in bb(K)^I$，$r_0=b-A x_0$。记
$ cal(K)_k(A,v)=op("span") lr(\{v, A v, ..., A^(k-1) v\}) $
并记 $cal(K)_A(v)=union.big_(k>=0) cal(K)_k(A,v)$，分解指数 $m(A,v)=op("dim") cal(K)_A(v)$。标准 GMRES 的第 $k$ 步在 $x_0+cal(K)_k(A,r_0)$ 中最小化 $norm(b-A x)$。
]]

GMRES 及其重启变体都围绕同一仿射 Krylov 空间上的最小残差条件展开。

#theorem[重启 GMRES][[
定义 $m$ 步重启 GMRES：每完成 $m$ 步便以当前迭代为初值重新启动。第一次重启前它与完整 GMRES 一致；每个周期内是相应子问题的 GMRES。任一满足相同极小残差条件的序列有相同残差范数。若完整 GMRES 有统一因子 $rho$，则重启序列按周期以 $rho$ 给出几何界，逐步也有相应界，且 $m>=1$ 时残差范数不增。若 $A$ 可逆且 $op("deg") μ_A <= k$，则第 $k$ 步残差为零；又因 $op("deg") μ_A <= op("rank")(A-I)+1$，低秩扰动 $A-I$ 在 $op("rank")(A-I)+1$ 步内精确终止。若
$ nu norm(v)^2 <= "Re" lr(chevron.l v, A v chevron.r)_bb(C) $
对某个 $nu>0$ 成立，Elman 收缩给出因子 $sqrt(1-nu^2/norm(A)^2)$；实矩阵的对称部分 $H=(A+A^T)/2$ 正定时，由 Rayleigh 下界得到相应界。若 $norm(A-I)<=delta<1$，则因子为 $2sqrt(delta)/(1+delta)<1$。
]]

当残差度量改为由正定矩阵诱导的内积，并允许变预条件时，得到如下更一般的框架。

#theorem[加权与预条件最小残差][[
对 $M>0$，定义 $M$-内积 $lr(chevron.l u, v chevron.r)_M=lr(chevron.l u, M v chevron.r)$。加权 GMRES 的第 $k$ 步迭代在 $x_0+cal(K)_k(A,b-A x_0)$ 中最小化 $norm(b-A x)_M$，其残差满足 Galerkin 正交性
$ lr(chevron.l y, b-A x_k chevron.r)_M=0 $
对一切 $y in A cal(K)_k(A,r_0)$ 成立，且残差范数随 $k$ 单调不增。记 $m=op("dim") cal(K)_A(b)$，则存在 $M$-正交嵌套残差基 $w_0,...,w_(m-1)$，并有尾和公式
$ norm(b-A x_k)_M^2 = sum_(j=op("min")(k,m))^(m-1) abs(lr(chevron.l w_j, b chevron.r)_M)^2 . $
在预条件 GCR 分解 $A Z=C Γ$（$C^T C=I_m$，$Γ$ 上三角且对角为正）下，经济迭代 $u_m=u_0+Z Γ^(-1) C^T r_0$ 是 $u_0+op("range")(Z)$ 中的最小残差解，且 $C^T(b-A u_m)=0$；其残差消失当且仅当 $r_0 in op("range")(A Z)$。
]]

最小残差框架在奇异二次型和最小二乘中表现为可解性二分与伪逆终止。

#theorem[奇异二次型、LSQR 与谱终止][[
设 $H=H^T>=0$，$C(y)=g^T y+1/2 y^T H y$。若 $g in op("range")(H)$，则 $C$ 有全局极小值，极小点集为 $y_*+op("ker")(H)$；CG 从零开始保持在 $op("range")(H)$ 内，并在至多 $op("rank")(H)$ 步达到零残差，此时给出最小欧氏范数极小点。若 $g in.not op("range")(H)$，存在 $d in op("ker")(H)$ 使 $g^T d<0$，故 $C$ 无下界，CG 在至多 $op("rank")(H)$ 步出现 $p_k^T H p_k=0$ 的崩溃。对算子 $T:X->Y$ 与 $b in Y$，Golub–Kahan 双对角化产生的投影最小二乘近似与 Paige–Saunders LSQR 迭代一致，并在终止步等于 $T$ 的 Moore–Penrose 伪逆作用于 $b$ 的解。]

谱方面，Hermitian 矩阵的极小多项式次数等于不同特征值个数；对实对称 $A$，分解指数 $m(A,v)$ 等于 $v$ 的活跃特征值个数，且 Krylov Gram 矩阵
$ G_k(A,v)_(i j)=lr(chevron.l A^i v, A^j v chevron.r) $
正定当且仅当 $k<=m(A,v)$。因此 CG 在至多不同特征值个数步精确终止；若 $p(A)v=0$ 且 $p(0)!=0$，则至多 $op("deg") p$ 步终止。对 $P>0$，左预条件 $P^(-1)A$ 与分裂预条件 $P^(-1/2) A P^(-1/2)$ 相似，故有相同特征多项式与谱；PCG 等价于最小化 $A$-能量误差，并在 $P^(-1)A$ 的极小多项式次数步或 $P^(-1/2) A P^(-1/2)$ 的不同特征值个数步终止。若 $op("rank")(A-P)+1<=k$，则 PCG 第 $k$ 步精确。
]

对称情形下，三项递推与平移 Krylov 子空间给出更结构化的描述。

#theorem[对称 Lanczos 与范围限制][[
对称矩阵 $A$ 的 Lanczos 三项递推生成 Krylov 正交基 $V_k$，满足 $A V_k=V_(k+1) T_k$，其中 $T_k$ 为矩形三对角矩阵。Lanczos 阶 $ell$ 是最小使 $beta_ell=0$ 的正整数；在阶以下 $V_k$ 有正交列且 $op("range")(V_k)=cal(K)_k(A,b)$，在阶 $ell$ 有 $A V_ell=V_ell T_ell$ 且 $cal(K)_ell(A,b)=cal(K)_A(b)$。Choi–Paige–Saunders 判据说明 $T_ell$ 可逆当且仅当 $b in op("range")(A)$。]

对一般自同态 $f$，平移 Krylov 子空间满足
$ f^ell(cal(K)_m(f,v)) = cal(K)_m(f, f^ell(v)) subset.eq cal(K)_(m+ell)(f,v) . $
矩形 Arnoldi 与双 Lanczos 分解可限制到前缀，并可用逐次薄 QR 平移；由此范围限制 GMRES 与 QMR 的残差范数分别约化为上梯形最小二乘问题。TSVD 的平方误差分解为反演噪声与截断偏差，Morozov 偏差原则则控制精确数据残差。
]

== 张量列车表示、极小秩与截断

设 $d,n in bb(N)$，并记 $[n]=lr(\{1,...,n\})$。一个 $d$ 阶实张量是映射 $X:[n]^d -> bb(R)$。把前 $k$ 个坐标与后 $d-k$ 个坐标分别分组，得到第 $k$ 个展开矩阵；张量列车用一串核心的缩并表示这种逐模分解。

#definition[张量列车][
设 $r_0=r_d=1$，$r_1,...,r_(d-1) in bb(N)$。若存在核心
$ C_k in bb(R)^(r_k times n times r_(k+1)) $
使得
$ X(i)=sum_(alpha_1,...,alpha_(d-1)) product_(k=0)^(d-1) C_k(alpha_k,i_k,alpha_(k+1)), $
其中 $alpha_0=alpha_d=1$，则称 $X$ 具有键维 $r=(r_0,...,r_d)$ 的张量列车表示。固定物理指标所得切片记作 $C_(k,s)$，它是 $r_k times r_(k+1)$ 矩阵。对 $0<=k<=d$，第 $k$ 展开 $X^((k))$ 的行、列分别由前缀与后缀多指标索引。
]

把前 $k$ 个核心缩并所得矩阵记为 $A_k$。固定物理指标时，各 $A_k$ 由 Kronecker 积递推，最终的 $A_d$ 只有一列，它与张量求值一致。若非末端核心的切片满足某种标准正交性，便得到正交分解。

#theorem[正交 TT-SVD 分解与截断][
若对所有 $k<d$ 有
$ sum_(s=1)^n C_(k,s)^T C_(k,s)=I, $
则各前缀矩阵 $A_k$ 均具有标准正交列。记 $Pi_k=A_k A_k^T$ 为前缀投影，$Q_k$ 为相应的一步 Kronecker 投影，则对任意张量 $Y$ 和 $m<d$，
$ norm(Pi_m Y^((m))-Y^((m)))_F^2 = sum_(k<m) norm(Pi_(k+1) Y^((k+1))-Q_k Y^((k+1)))_F^2. $
从第一个核心起依次对当前展开作奇异值分解，并在给定键维 $s_k$ 处截断，可构造左正交张量列车 $T_s$。当原第 $k$ 展开的秩不超过 $s_k$ 时 $T_s=X$；一般情形误差由各展开的奇异值尾项控制，并满足带 $sqrt(d-1)$ 因子的欧氏拟最优界。以容差 $epsilon$ 自适应选秩时，
$ norm(X-T_epsilon)_F<=epsilon, $
且各键维同时达到逐键最优。
]

#proof[
关键在于非末端核心左标准正交使每个前缀矩阵也保持列标准正交，从而 $Pi_k$ 是真正的正交投影。每一步的投影余项落在相互正交的子空间中，逐层展开即得勾股恒等式。截断时只保留当前展开的前若干个奇异方向，其平方误差就是相应的奇异值尾项；汇总后应用平方和不等式便得到 $sqrt(d-1)$ 因子。
]

若张量位于加性量子数扇区，可在每一步限制到扇区相容的键空间，所得截断仍保持该扇区并满足同类误差界。另一方面，对长度为 $m$ 的典范多线性分解，随机键嵌入结合上述逐次截断，可在逐元素误差 $epsilon$ 下压缩为键维
$ ceil(frac(c_d,epsilon^2) ln(2 e product_(p=0)^(d-1) n_p)) $
的张量列车，其中 $c_d$ 是仅依赖阶数的显式常数；即使精确张量列车秩很大，仍可能存在严格低秩的逐元素逼近。

当各模式长度不同且系数取任意域时，展开秩刻画了精确的低秩几何。设
$ X: product_(q=0)^(d-1)[n_q] -> K,$
并令 $rho_k=op("rank") X^((k))$。

#theorem[精确 TT 秩与极小分解][
设 $K$ 为域且 $X$ 非零。则 $rho_0=rho_d=1$，存在键维为 $rho$ 的张量列车表示，并且 $rho$ 在一切可行键维中逐点最小：若另一表示的键维为 $r$，则 $rho_k<=r_k$ 对所有 $k$ 成立。因而精确 TT 秩剖面唯一；非零外积的精确秩各分量均为 $1$，而零张量不属于任何固定秩流形。反之，满足边界秩为 $1$ 且各展开秩等于给定剖面的非零张量组成相应的固定秩流形。
]

下面转向函数型表示。设 $Omega_p$ 为函数空间，$Phi_(p,s):Omega_p -> bb(R)$ 为单变量基。给定系数核心 $H$，令
$ G_p(x_p)=sum_s Phi_(p,s)(x_p) C_(p,s), $
并按顺序相乘 $G_0(x_0),G_1(x_1)$ 直至 $G_(d-1)(x_(d-1))$，得到函数型张量列车 $f(x)$。

#theorem[函数型张量列车的求值与梯度][
标量 $f(x)$ 等于系数张量按基函数张量积展开后的和。记第 $k$ 键处的前缀行向量为 $psi_k^(-)$，后缀列向量为 $psi_k^(+)$，则
$ f(x)=sum_alpha psi_k^(-)(alpha) psi_k^(+)(alpha). $
若每个基函数在 $x_k$ 可微，令
$ D_k(x_k)=sum_s Phi'_(k,s)(x_k) C_(k,s), $
则
$ partial_k f(x)=psi_k^(-) D_k(x_k) psi_(k+1)^(+). $
各分量恰为坐标偏导，从而在标准欧氏坐标下给出 $f$ 的梯度；基函数为 $C^m$ 时 $f$ 亦然。在模式大小均为 $m$、键维不超过 $r$ 时，双向扫描计算全部偏导只需 $(3d-2)m r^2$ 次核心缩并，较朴素方法在高维时严格更省。若每个单变量基为 $H^2([a,b])$ 标准正交，则混合 Sobolev 范数的平方等于系数平方和，并由此得到一致函数值、偏导与梯度估计。
]

对经验风险加上核心 Frobenius 正则项后，固定其余核心时目标对当前核心为二次型；当正则参数为正，该子问题有全局极小，任意交替最小二乘扫描均使风险单调不增。由前后缀核心累乘得到左右块矩阵 $L,R$；矩阵积算子作用于张量列车时键维逐点相乘，同位置复合使键维相乘，而空间拼接只沿单位接口秩粘合。当 $L^T L=I$ 且 $R R^T=I$ 时，混合标准形 $L C R$ 的 Frobenius 范数与 Schmidt 奇异值集合均与 $C$ 相同。

最后考虑离散乘积状态空间上的草图估计。以键草图形成总体键矩与核心片矩，并用奇异值分解投影的 Moore–Penrose 规范重构张量列车，有如下恢复定理。

#theorem[张量列车草图的恢复与稳定性][
当各内点键矩满秩并取精确秩剖面时，由键矩与核心片矩重构的张量列车恰好恢复原张量。对任意非零张量，都可选取取值于 $lr(\{0,1\})$ 的满秩揭示坐标草图。以样本平均替换总体矩所得估计量满足概率一致恢复；其误差常数与维数无关，所需样本量由显式的 Bernstein 型界给出。
]

例如，二维相关分布具有精确秩 $(1,2,1)$ 并可被上述草图恢复，而破坏内点满秩条件会使恢复失效；三维单激发态虽位于固定量子数扇区，却可有较大的最大键维，保扇区截断能在保持扇区的同时严格压缩它。

== 平面共形三角剖分的边几何与顶点星法向

#definition[平面三角形的边几何][
设 $T$ 是以 $p_0,p_1,p_2 in bb(R)^2$ 为顶点的非退化仿射三角形，$lambda_i$ 为相应重心坐标，$L_T$ 为由其边向量组成的线性映射。定义面积与各顶点对边的长度
$ A(T)=1/2 abs(op("det") L_T), quad l_i = norm(p_(i+1)-p_(i+2)), $
其中下标按模 $3$ 理解。令
$ N_i(T)=-abs(op("det") L_T) nabla lambda_i, quad nu_i(T)=l_i^(-1)N_i(T). $
向量 $N_i(T)$ 与顶点 $i$ 的对边垂直，指向 $T$ 外侧，且长度恰为 $l_i$；故 $nu_i(T)$ 是该对边的单位外法向。将 $nu_i(T)$ 逆时针旋转 $90 degree$，得到沿对边的边界切向量。对无序边 $e$，若它是顶点 $i$ 的对边，则记 $N(T,e)=N_i(T)$，否则令其为零；同理以 $N(T,v)$ 表示顶点 $v$ 所对边的缩放外法向。上述面积、对边长度与单位外法向满足仿射散度恒等式。
]

#definition[共形剖分与内顶点][
设 $cal(T)$ 是平面上一族有限的非退化三角形。称 $cal(T)$ 为共形三角剖分，如果任意两张不同三角形的交为空集、公共顶点或整条公共边。对无序边 $e$，以 $cal(I)(e)$ 表示以 $e$ 为边的三角形所成集合；若其中恰有两个元素，则称 $e$ 为内边。若顶点 $v$ 属于某张三角形，且所有经过 $v$ 的剖分边都是内边，则称 $v$ 为内顶点。此时称所有含 $v$ 的三角形组成 $v$ 的顶点星，记作 $cal(I)(v)$。
]

#theorem[共形边关联与法向抵消][
在共形三角剖分中，一条边至多与两张三角形相接。若两张不同三角形 $T_1,T_2$ 共享边 $e$，则它们位于该边所在直线的两侧，且
$ N(T_1,e)+N(T_2,e)=0. $
因此二者在 $e$ 上的单位外法向互为相反数。
]

#proof[
关键在于平面分隔性：若三张三角形共享 $e$，则至少两张位于同一侧，从而内部相交，违背共形性。共享 $e$ 的两张三角形分居两侧时，各自的外法向都垂直于 $e$，方向相反，而二者模长均等于 $e$ 的长度，故其和为零。
]

#theorem[顶点星的法向闭合与张成][
设 $v$ 为共形三角剖分的内顶点。则顶点星上的缩放对边法向满足闭合关系
$ sum_(T in cal(I)(v)) N(T,v)=0, $
并且这些向量张成 $bb(R)^2$：若一个向量与所有 $N(T,v)$ 正交，则它必为零。将该旋转 $90 degree$ 后，相应的对边切向量也同样张成 $bb(R)^2$。
]

#proof[
围绕 $v$ 的顶点星之外边界恰由各三角形不经过 $v$ 的对边组成。这些边首尾相接构成闭合多边形，各边的法向是由边向量旋转 $90 degree$ 并保持长度所得，故闭合多边形的边向量和为零推出法向和为零。若所有法向共线，则边界多边形的各边只能沿同一方向延伸，不能围成含有 $v$ 的二维邻域；故其中至少两条法向不共线，从而张成整个平面。旋转是可逆线性变换，故切向量的张成性等价。
]

#corollary[加权格拉姆型的正定性][
对内顶点 $v$、任意严格正的权重 $w_T>0$ 及任意非零向量 $x in bb(R)^2$，有
$ Q_(v,w)(x)=sum_(T in cal(I)(v)) w_T chevron.l x, N(T,v) chevron.r^2 >0. $
]

#proof[
由法向张成性，至少有一个 $T in cal(I)(v)$ 使内积 $chevron.l x, N(T,v) chevron.r$ 非零；其余各项非负且权重严格正，故总和严格为正。
]

#example[单位正方形的四三角形十字剖分][
设 $q=(1/2,1/2)$，用正方形的两条对角线把 $[0,1]^2$ 分成以 $q$ 为唯一内顶点的四张三角形，得到共形三角剖分。此时 $q$ 的顶点星满足上述法向闭合关系；半对角线边 $lr(\{ (0,0),q \})$ 是内边，而底边 $lr(\{ (0,0),(1,0) \})$ 是边界边。角点 $(0,0)$ 不是内顶点，且此处法向闭合失效，缩放对边法向之和为 $(1,1)$；这些法向均沿 $(1,1)$ 方向，故非零向量 $(1,-1)$ 与它们全部正交，表明边界顶点处张成性也可失效。
]

== 置乱数字网、Walsh 分析与随机化求积

#definition[初等区间与数字网][设 $b>=2$，$s,m in bb(N)$。对精度向量 $d in bb(N)^s$ 及整数向量 $a$（$0<=a_j<b^(d_j)$），定义 $b$ 进制初等区间
$ E_(d,a) = product_(j=1)^s [a_j/b^(d_j), (a_j+1)/b^(d_j)). $
称 $[0,1)^s$ 中的 $b^m$ 点集 $P$ 为 $(t,m,s)$-网，如果每个满足 $sum_(j=1)^s d_j = m-t$ 的初等区间 $E_(d,a)$ 恰含 $b^t$ 个 $P$ 中的点。]

这些区间具有相容性：若 $d_j<=d'_j$ 且 $a'_j=b^(d'_j-d_j)a_j$，则 $E_(d',a') subset.eq E_(d,a)$；同一精度向量下的不同区间互不相交，而给定 $d$ 的全部区间构成 $[0,1)^s$ 的一个分割。由此，$(t,m,s)$-网的较粗区间（$sum d_j<=m-t$）恰含 $b^(m-sum d_j)$ 个点，较细区间则至多含 $b^t$ 个点。若以 $xi_r(i)$ 表示 $i$ 的第 $r$ 个 $b$ 进制数字，并令
$ Phi_(b,m)(i)=sum_(r=0)^(m-1) xi_r(i)/b^(r+1), $
则一维 van der Corput 点集与二维 Hammersley 点集 $(i/b^m,Phi_(b,m)(i))$ 分别给出 $(0,m,1)$-网与 $(0,m,2)$-网。

#definition[Owen 嵌套均匀置乱][对坐标 $j$、深度 $a$ 及前缀 $v in \{0,...,b-1\}^a$，记节点 $(j,a,v)$，并在每个节点独立赋予一个 $\{0,...,b-1\}$ 上的均匀随机置换。给定 $x=(x_1,...,x_s) in [0,1)^s$，设 $xi_(j,a)$ 为其坐标 $j$ 的第 $a$ 个 $b$ 进制数字；置乱规则是把 $xi_(j,a)$ 替换为节点 $(j,a,(xi_(j,0),...,xi_(j,a-1)))$ 处置换的像，再由新数字展开得到 $Y_omega(x)$。所有节点置换上的乘积概率测度称为 Owen 置乱测度。]

#theorem[单点均匀性][设 $b>1$。对任意 $x in [0,1)^s$，在 Owen 置乱测度下，映射 $omega |-> Y_omega(x)$ 的推前测度等于 $[0,1]^s$ 上的 Lebesgue 测度；因而该映射保测，并且几乎必然 $Y_omega(x)$ 落在 $[0,1)^s$ 中，其数字与逐位置乱所得数字一致。]

#proof[关键想法是逐层条件化。给定前若干位数字后，下一位置换仍均匀且独立，故各坐标的置乱数字序列构成独立的均匀 $b$ 进制数字序列；由此每个小方柱的概率等于其体积，推前测度即 Lebesgue 测度。出现全为 $b-1$ 的无穷尾的概率为零。]

记 $w_(b,k_j)$ 为 $b$ 进制第 $k_j$ 个 Walsh 函数，并令 $w_k(x)=product_j w_(b,k_j)(x_j)$。定义一维置乱核
$ kappa_(b,ell)(x,y) = cases(
1 & ell = 0,
1 & ell > 0 "且前" ell "位数字相同",
-1/(b-1) & ell > 0 "且前" ell - 1 "位相同而第" ell "位不同",
0 & "其他情形"
). $

#proposition[两 Walsh 协方差][设 $b>1$，$x,y in [0,1)^s$，$k,k' in bb(N)^s$。在 Owen 置乱测度下，
$ bb(E)[w_k(Y_omega(x)) overline(w_(k')(Y_omega(y)))] = cases(
0 & k != k',
product_(j=1)^s kappa_(b,k_j)(x_j,y_j) & k = k'.
) $]

对点集 $P=(P_1,...,P_(b^m))$ 与精度向量 $ell in bb(N)^s$，定义 Owen 增益系数
$ Gamma_ell(P)=1/b^(2m) sum_(i_1=1)^(b^m) sum_(i_2=1)^(b^m) product_(j=1)^s kappa_(b,ell_j)(P_(i_1,j),P_(i_2,j)). $

#theorem[增益系数界][设 $P$ 为 $b>1$ 进制的 $(t,m,s)$-网。则对任意 $ell$，$Gamma_ell(P)>=0$；若 $ell != 0$ 且 $sum_(j=1)^s ell_j <= m-t$，则 $Gamma_ell(P)=0$；并且对任意 $ell != 0$，
$ Gamma_ell(P) <= ((b+1)/(b-1))^s b^t/b^m. $
当 $b>=2$ 时，右端可放宽为 $3^s b^t/b^m$。]

对 $f in L^2([0,1]^s)$，记其 Walsh 系数为
$ hat(f)(k)=integral_([0,1]^s) f(x) overline(w_k(x)) dif x. $
$b$ 进制 Walsh 函数族构成 $L^2([0,1]^s,bb(C))$ 的 Hilbert 基，故有 Parseval 恒等式 $sum_k abs(hat(f)(k))^2 = integral_([0,1]^s) abs(f(x))^2 dif x$；对实值 $f$，除去 $k=0$ 后的和等于 $integral f^2-(integral f)^2$。按各坐标的 $b$ 进制数字长度分组，令 $K_ell$ 为满足 $ell_j=0 => k_j=0$、$ell_j>0 => b^(ell_j-1)<=k_j<b^(ell_j)$ 的频率集合，并令
$ sigma_ell^2(f)=sum_(k in K_ell) abs(hat(f)(k))^2. $
给定 $P$，置乱求积估计为
$ I_omega=1/b^m sum_(i=1)^(b^m) f(Y_omega(P_i)). $

#theorem[置乱网的方差][设 $b>1$，$P$ 为 $(t,m,s)$-网，$f in L^2([0,1]^s)$。则 $I_omega$ 无偏，且
$ op("Var")(I_omega)=sum_(ell != 0) Gamma_ell(P) sigma_ell^2(f) <= ((b+1)/(b-1))^s b^t/b^m op("Var")(f), $
其中和式按任意次序收敛。]

#proof[单点均匀性给出无偏性。将 $f$ 按 Walsh 基展开并代入二阶矩，不同频率的交叉项由 Walsh 协方差消失；同频项按频率壳层分组求和即得 $sum Gamma_ell(P) sigma_ell^2(f)$。最后逐项应用增益系数界，便得到关于 $op("Var")(f)$ 的估计。]
#context metadata(counter(page).get().first()) <pages>
