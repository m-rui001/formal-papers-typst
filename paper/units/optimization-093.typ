== 最优控制的最大值原理与逆最优性

本节在实 Hilbert 空间上讨论连续时间最优控制。设控制约束 $Omega$ 为闭凸集，受控系统为
$ dot(x)(t)=f(t,x(t),u(t)), $
成本泛函为
$ J(x,u)=integral_a^b L(t,x(t),u(t)) dif t+Phi(x(b)). $
分段容许过程指 $x(a)=x_0$、$x$ 连续、$u$ 取值于 $Omega$，且相应的积分方程成立。

#definition[Pontryagin 函数][
对状态 $x$、协态 $p$ 与控制 $u$，定义
$ H(t,x,p,u)=L(t,x,u)+lr(chevron.l p, f(t,x,u) chevron.r). $
]

在分段光滑情形，沿候选轨道引入后向伴随轨道，即可把状态变分消去并化为控制变分。

#theorem[Mangasarian–Pontryagin 充分性][
设 $(x_*,u_*)$ 为分段容许过程，并设 $p$ 为沿该过程的后向伴随解。若 $u_*(t)$ 逐点使 $H(t,x_*(t),p(t),dot.op)$ 在 $Omega$ 上取最小值，且终端横截条件由适当闭凸锥的法锥与 $Phi$ 的次微分表述，则 $J(x_*,u_*)<= J(x,u)$ 对所有满足同一端点约束的分段容许过程成立。自由右端点对应 $p(b)in partial Phi(x_*(b))$；固定右端点则无须终端条件。
]

充分性只给出验证准则；必要条件来自针状变分。为处理非线性，在控制空间上赋予完备的 Ekeland 度量，即两个控制之差的本质测度；在长度为 $epsilon$ 的区间上替换控制值所得的针状变分满足距离不超过 $epsilon$。对具有有界向量场与有界状态雅可比的 $C^1$ 正则场，受控轨道关于初值与控制联合 Lipschitz，从而可在几乎处处时刻计算其一阶变分。

#theorem[针状变分与最大值原理][
设受控向量场正则，$(x_*,u_*)$ 为局部最优过程，$p$ 为其后向伴随轨道。则对几乎处处的 $tau$ 以及所有 $v in Omega$，一阶针状变分的灵敏度满足
$ lr(chevron.l p(tau), f(x_*(tau),v)-f(x_*(tau),u_*(tau)) chevron.r)
 +L(tau,x_*(tau),v)-L(tau,x_*(tau),u_*(tau)) >= 0. $
配合终端极限法锥横截条件，即得固定时域与自由时域的非线性 Pontryagin 最大值原理。
]

其几何核心是 Boltyanski 近似锥：若可达集在一点可由有限维凸锥的线性像一阶逼近，则非光滑凸目标的次微分与相应锥可被超平面分离，由此得到抽象最大值原理。

转到离散时间。对系统 $x_(k+1)=A_k x_k+B_k u_k$ 与参考轨 $x_k^g$，令
$ J_N(x_0,u)=sum_(k=0)^(N-1) lr((x_k-x_k^g)^T Q_k (x_k-x_k^g)+u_k^T R_k u_k r)
 +(x_N-x_N^g)^T Q_N (x_N-x_N^g). $
当 $Q_k$ 半正定、$R_k$ 正定时，可作后向 Riccati 递推。

#theorem[有限时域 LQT 完成平方][
令 $P_N=Q_N$，$S_k=R_k+B_k^T P_(k+1)B_k$，$K_k=S_k^(-1)B_k^T P_(k+1)A_k$，
$ P_k=Q_k+A_k^T P_(k+1)A_k-A_k^T P_(k+1)B_k K_k, $
并由后向递推确定协态 $q_k$ 与常数偏移 $c_k$。则对任意控制序列，
$ J_N(x_0,u)=x_0^T P_0x_0-2q_0^T x_0+c_0
 +sum_(k=0)^(N-1)(u_k+K_k x_k-k_k^"ff")^T S_k(u_k+K_k x_k-k_k^"ff"), $
其中 $k_k^"ff"=S_k^(-1)B_k^T q_(k+1)$。因此最优控制唯一地由
$ u_k^"*"=-K_k x_k^"*"+k_k^"ff" $
给出，其成本为 $x_0^T P_0x_0-2q_0^T x_0+c_0$。
]

该二次结构还表明，从任意名义控制出发的一次全步长微分动态规划迭代恰给出上述最优控制。正定离散代数 Riccati 方程在可镇定与可观条件下有唯一正定稳定解，其闭环节满足 Lyapunov 恒等与 Schur 稳定。

逆最优性从另一角度使用平方完成。对控制 Lyapunov 函数 $V$，若 $dot V=phi(u)+beta(u)v+v^3$，则 Cardano 三次根给出一个候选反馈；对二次耗散 $dot V=phi(u)+beta(u)v-v^2$，则出现两个互为对偶的候选反馈。

#theorem[逆最优性与最小模切换][
设 $m>=2$，$V$ 为径向无界的控制 Lyapunov 函数。对 Cardano 型耗散，令
$ q_c=|phi|+frac(2sqrt(3),9)abs(beta)^(3/2)+alpha(V), $
以该量的三次根构造反馈 $kappa_c^"*"$。则任意渐近稳定轨迹的成本满足 $J_c(u,v)>= 2m V(u(0))$，且反馈 $v=kappa_c^"*"$ 取等。对二次耗散，两个候选反馈 $kappa_q^"*"$ 与 $beta-kappa_q^"*"$ 给出同一最小值；取其绝对值较小者为 $kappa_s^"*"$。此时
$ J_q(u,v)=2m V(u(0)) $
当且仅当 $v(t)in \{kappa_q^"*"(u(t)), beta(u(t))-kappa_q^"*"(u(t))\}$ 几乎处处成立。
]

连续时间 LQG 闭环经坐标变换 $(x,hat(x)) -> (x,x-hat(x))$ 化为块三角矩阵，故其特征多项式等于控制器闭环与观测器闭环特征多项式之积；因而闭环稳定当且仅当二者均稳定。

#theorem[Doyle–Stein 分解与渐近环路恢复][
对连续时间系统 $(A,B,C)$，记传递矩阵
$ G(s)=C(s I-A)^(-1)B, $
观测器补偿器
$ K_"obs"(s)=K_"fb"(s I-A+B K_"fb"+H C)^(-1)H, $
以及 Doyle–Stein 滤波增益 $M_H(s)=H(I+C(s I-A)^(-1)H)^(-1)$。Doyle–Stein 恒等式把观测器回路表示为该滤波增益与开环回路的乘积。当输入维数非零且 $G(s)$ 可逆时，不存在有限 $H$ 使 $M_H(s)=B G(s)^(-1)$。反之，若 $q^(-1)H_q -> B N$ 且 $N$ 可逆，则在所有非极点与非传输零点处有 $M_(H_q)(s)->B G(s)^(-1)N$，实现渐近环路恢复。相应高增益滤波方程
$ A Psi_q+Psi_q A^T+V_(10)+q^2 B V B^T-Psi_q C^T V_2^(-1) C Psi_q=0 $
在标准正定与可检测条件下有唯一正定稳定解，且 $(q^2)^(-1)H_q V_2H_q^T -> B V B^T$。
]
