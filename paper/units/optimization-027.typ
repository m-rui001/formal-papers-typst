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
