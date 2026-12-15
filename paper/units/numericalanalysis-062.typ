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
