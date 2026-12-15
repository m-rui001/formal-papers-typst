== 等时平均、Kuramoto 同步与平面极限环

设 $E$ 为实 Banach 空间，$T>0$，$x_0$ 是方程 $x'=F_0(t,x)$ 的 $T$-周期参考解，$A(t)=D_x F_0(t,x_0(t))$。沿 $x_0$ 的变分传播子 $cal(M)(t)$ 满足 $cal(M)'=A(t)cal(M)$ 与 $cal(M)(0)=I$。

#definition[等时变分传播子与 Malkin 映射][
记 $cal(D)=I-cal(M)(T)^(-1)$ 为单值缺陷。受扰场取双侧 $C^2$ 形式
$ F(t,x,epsilon)=F_0(t,x)+epsilon F_1(t,x)+epsilon^2 F_2(t,x,abs(epsilon)), $
其中二次余项经对称延拓。全维 Malkin 映射定义为
$ cal(F)(z)=integral_0^T cal(M)_z(t)^(-1) F_1(t,x_0(z,t)) dif t. $
当 $E=E_1 times E_2$ 时，记 $Delta:E_2 -> E_2$ 为 $cal(D)$ 的右下块，并相应取 $cal(F)$ 的第一分量。
]

#theorem[Malkin 等时平均分岔][
设未扰动方程有以 $T$ 为公共周期的等时解族 $x_0(z,t)$，且扰动在 $epsilon=0$ 两侧为 $C^2$。若单值缺陷的上右块消失而右下块 $Delta$ 可逆，则 $cal(F)$ 的零点给出受扰系统 $T$-周期轨道的分岔；非退化零点附近存在唯一的周期解族。自治情形中，时间平移使切向变分退化，而等时性把这种退化化为速度方向的一阶零化。
]

#proof[
把闭轨条件写成返回映射的不动点方程 $P(z,epsilon)=z$。单位区间上的 Volterra–Picard 算子 $I-K_A$ 由变常数公式可逆，对 $C^2$ 残差应用隐函数定理得到 $P$ 与局部参数流。再对沿 $epsilon=0$ 消失的余项使用 Hadamard 除斜率积分
$ G(p,epsilon)=integral_0^1 partial_epsilon R(p,tau epsilon) dif tau, $
即可把零点方程降为一阶；其投影正是 $cal(F)=0$。
]

离散返回映射一侧，严格 Lyapunov 增量 $V(y)<V(P(y))$ 排除非平凡周期迭代；正定的双线性 Lyapunov 增量使该估计在双曲不动点附近成立，从而给出局部周期点孤立。

连续 Kuramoto 平均场模型中，设自然频率密度 $g$ 连续，耦合 $K>0$，锁相幅 $r>=0$。锁相条件 $omega=K r sin theta$ 在 $abs(omega)<=K r$ 时于 $[-pi/2,pi/2]$ 有唯一稳定支，代入序参量得
$ r=Psi(g,K,r)=K r integral_(-pi/2)^(pi/2) cos^2 theta g(K r sin theta) dif theta. $
令 $Phi=Psi/r$。

#theorem[连续 Kuramoto 临界耦合][
设 $g$ 连续且 $g(0)!=0$，则 $Phi(g,K,0)=pi/2 K g(0)$，临界耦合为 $K_c(g)=2/(pi g(0))$：$Phi>1$ 时零序参量失稳，$Phi<1$ 时稳定，而 $Phi=1$ 当且仅当 $K=K_c$；若非零锁相解趋于零，其极限必满足 $Phi=1$。对 $[-w_(max),w_(max)]$ 上的均匀密度，$K_c=4w_(max)/pi$，且在部分锁相区 $0<=K r<=w_(max)$ 有 $Phi(g,K,r)=pi K/(4w_(max))$。截断高斯密度在中心取值更高，故临界耦合严格低于均匀密度。
]

#proof[
对自洽积分作换元 $omega=K r sin theta$ 得 $Psi$ 的表达式；在 $r=0$ 处用 $integral_(-pi/2)^(pi/2) cos^2 theta dif theta=pi/2$，临界方程化为 $Phi=1$。均匀情形中乘积 $K r sin theta$ 不越出支撑，密度为常数，积分给出线性公式；中心密度比较由同一临界公式得到。
]

#proposition[网络共转平衡与星形同步阈值][
设 $G$ 为有限简单图，节点自然频率为 $omega_i$，耦合权重为 $sigma_(i j)$，网络方程为
$ theta_i'=omega_i-sum_(j in V)sigma_(i j)A_(i j)sin(theta_i-theta_j). $
均匀平移不改变方程；对称耦合时总频率守恒，任一集体频率为 $Omega$ 的共转平衡必有 $Omega=abs(V)^(-1)sum_(i in V)omega_i$。对星形图均匀耦合 $K$，共转平衡存在当且仅当每个叶频与平均频率之差不超过 $K$；取二次度归一化 $sigma_(i j)=s/(d_i d_j)$ 时阈值改为 $s/(abs(V)-1)$。
]

平面 $lambda$–$omega$ 场
$ p'=(lambda(r)p_1-omega(r)p_2,\ quad omega(r)p_1+lambda(r)p_2),quad r=sqrt(p_1^2+p_2^2) $
在极坐标下解耦为 $r'=lambda(r)r$、$theta'=omega(r)$；若 $lambda(r_0)=0$ 且 $r_0>=0$，便得到圆轨道。

#theorem[Stuart–Landau 极限环][
对 $lambda(r)=gamma-r^2$、$omega=1$ 的超临界场，当 $gamma>0$ 时 $r=sqrt(gamma)$ 是唯一正径向平衡，给出圆极限环。自 $r_0>0$ 出发的显式径向解
$ r(t)=sqrt(frac(gamma,1+frac(gamma-r_0^2,r_0^2)exp(-2 gamma t))) $
满足 $r'=(gamma-r^2)r$，并在 $t->+infinity$ 时收敛到 $sqrt(gamma)$，故极限环具有前向吸引性。相位平均还给出各非零谐波的 $sin(k theta)$ 均值为零、$cos^2(k theta)$ 均值为 $1/2$。
]

在带稳定标量块的三维平面系统中，二次图 $z=h(p)$ 的不变性由低阶缺陷喷流控制。令二次图系数为 $(a_0,a_1,a_2)$，其线性化系统的行列式为
$ (lambda+op("tr")A)(lambda^2+2op("tr")A lambda+4op("det")A). $
行列式非零时任意二次强迫有唯一二次不变图；在迹共振 $lambda+op("tr")A=0$ 处出现相容性障碍。对 Liénard 伴随矩阵 $A_k=mat(delim: "[", 0, 1; -1, k)$，该行列式为 $(lambda+k)(lambda^2+2k lambda+4)$，在 $k>=0$ 与 $lambda>0$ 时为正。

#theorem[Lénard 原点二分与 Van der Pol 极限环][
广义 Liénard 方程 $x''+F(x,x')x'+G(x)=0$ 等价于以 $(y,-F(x,y)y-G(x))$ 为右端的平面系统。取 $G=x$ 与阻尼 $F-k$，原点线性化矩阵为 $mat(delim: "[", 0, 1; -1, k)$，其迹为 $k$、行列式为 $1$。$k=0$ 且 $F=0$ 时为保守中心，轨道半径保持；$k<0$ 且 $F(0,0)=0$ 时原点局部渐近稳定，在相同正则性假设下 $k>0$ 时不稳定。Van der Pol 系统 $F(x,y)=mu(x^2-1)$ 满足 Burton–Graef 六条极限环判据当且仅当 $mu>0$；此时原点不稳定并出现极限环，$mu<0$ 时原点渐近稳定，$mu=0$ 退化为中心。
]
