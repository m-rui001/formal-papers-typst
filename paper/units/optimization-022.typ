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
