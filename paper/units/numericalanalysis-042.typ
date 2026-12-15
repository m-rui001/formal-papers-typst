== 模型降阶中的投影、插值与稳定性

设 $H$ 为实 Hilbert 空间，$U_0,dots.h,U_(M-1)$ 为快照，$Phi=(phi.alt_0,dots.h,phi.alt_(d-1))$ 为标准正交族。定义 POD 投影
$ Pi_Phi v=sum_(j=0)^(d-1) chevron.l v,phi.alt_j chevron.r phi.alt_j, $
并记经验协方差与快照相关矩阵为
$ C_U v=frac(1,M)sum_(m=0)^(M-1) chevron.l U_m,v chevron.r U_m, quad R_(i j)=frac(1,M) chevron.l U_i,U_j chevron.r. $
若 $sigma_0>=dots.h>=sigma_(M-1)>=0$，且 $a_0,dots.h,a_(M-1)$ 是 $R$ 的排序标准正交特征向量，则 Sirovich 模态为
$ phi.alt_j=frac(1,sqrt(M sigma_j))sum_(m=0)^(M-1)a_(j m)U_m, $
并在 $sigma_j=0$ 时约定 $phi.alt_j=0$。连续轨迹情形以 Bochner $L^2$ 内积与积分协方差代替离散平均；双指标快照先展平。拟矩阵的 Gram 矩阵 $U^T V=(chevron.l U_i,V_j chevron.r)$ 与快照矩阵的奇异值分解 $X=Y Sigma Z^T$ 给出同一结论的坐标形式。

#theorem[快照 POD 的最优性与能量恒等式][
设 $(sigma,a)$ 是 $R$ 的排序标准正交特征系统，$phi.alt_j$ 为相应 Sirovich 模态。则
$ sum_(m=0)^(M-1) norm(U_m)^2=M sum_(j=0)^(M-1)sigma_j, $
并且任意 $d$ 维标准正交族的 POD 残差都不小于前 $d$ 个 Sirovich 模态的残差。后者的精确值为
$ sum_(m=0)^(M-1)norm(U_m-Pi_Phi U_m)^2=sum_m norm(U_m)^2-M sum_(j=0)^(d-1)sigma_j. $
连续时间情形的右端是总期望能量减去保留的特征值。
]
#proof[
将 $R$ 正交对角化，$M sigma_j$ 即 $C_U$ 的非零特征值，而 $phi.alt_j$ 是对应标准正交特征向量。沿 $(phi.alt_j)$ 展开每个 $U_m$，由 Parseval 等式即得能量恒等式与残差公式；任意 $d$ 维子空间的尾能量不小于最小的 $M-d$ 个特征值之和，故得最优性。
]

在正定矩阵 $Q$ 定义的加权内积 $x^T Q y$ 下，若 $V^T Q V=I$，则 $Q$-正交投影为 $Pi_(V,Q)=V V^T Q$；对双正交对 $W^T V=I$，斜投影 $P_(V,W)=V W^T$ 幂等。取选择矩阵 $E_p$，DEIM 投影为
$ P_(U,E_p)=U(E_p^T U)^(-1)E_p^T, $
而 Gappy POD 使用伪逆投影 $cal(P)_(M,Z)=M(Z^T M)^+Z^T$，在不假设秩的情形下仍幂等。两侧 TEIM 由两个一维投影夹成，其采样指标在矩形网格上等于两个方向确定性一维 DEIM 指标的笛卡尔积。

#theorem[斜投影范数恒等式与采样误差界][
设 $Q$ 正定，$P^2=P$ 为非零非单位的幂等矩阵，则 Szyld 恒等式
$ norm(I-P)_Q=norm(P)_Q $
成立；退化情形仍有 $norm(I-P)_Q<=norm(P)_Q$。若 $U^T Q U=I$ 且 $E_p^T U$ 可逆，则
$ norm(f-P_(U,E_p)f)_Q<=norm(P_(U,E_p))_Q norm((I-Pi_(U,Q))f)_Q. $
欧氏情形进一步有 $norm(P_(U,E_p))_2=norm((E_p^T U)^(-1))_2$。Gappy POD 的伪逆投影满足相应的 Kato–Szyld 谱误差界；两侧 TEIM 的 Frobenius 误差由两个一维投影误差控制。列线性无关时，贪心 DEIM 的指标互异且 $E_p^T U$ 可逆；矩形网格 TEIM 可由 Kronecker–Khatri–Rao 分解显式求逆。
]

对线性系统 $G v=b$，基矩阵 $Q$ 分别给出 Galerkin 系统 $Q^T G Q z=Q^T b$ 与最小残差 Petrov–Galerkin 系统 $(G Q)^T(G Q)z=(G Q)^T b$。后者在 $G Q$ 单射时对称正定且唯一，并使相对残差 $norm(G Q z-b)_2/norm(b)_2$ 最小；其系数矩阵的条件数是 $G Q$ 条件数的平方。对描述系统
$ H(s)=C(s E-A)^(-1)B+D, $
取试验基 $V$、测试基 $W$，令 $hat(E)=W^T E V$、$hat(A)=W^T A V$、$hat(B)=W^T B$、$hat(C)=C V$。有理 Krylov 基的列由 $(s_i E-A)^(-1)B b_i$ 给出，可在 $s=infinity$ 与 $s=0$ 处匹配 Markov 矩。引入馈通差 $Delta D=D_r-D$ 后，约化矩阵可取
$ hat(A)=W^T A V+C_("dir")^T Delta D B_("dir"), quad hat(B)=W^T B-C_("dir")^T Delta D, quad hat(C)=C V-Delta D B_("dir"), $
从而对任意预设约化馈通 $D_r$ 保持切向插值。

#theorem[描述系统的 Petrov–Galerkin 插值][
设 $s E-A$ 与 $s hat(E)-hat(A)$ 可逆。若 $(s E-A)^(-1)B b in op("range")(V)$，则存在 $z$ 使 $(s hat(E)-hat(A))^(-1)hat(B)b=z$，相应的右切向值插值在全阶与约化传递函数之间成立。若同时对偶条件 $(s E^T-A^T)^(-1)C^T c in op("range")(W)$ 成立，则双线性配对 $c^T H(s)b$ 相等，Hermite 型 resolvent 乘积也匹配。采用上述馈通保持矩阵后，这些结论对任意预设 $D_r$ 成立；扩展 Krylov 条件保证 $s=infinity$ 与 $s=0$ 的矩匹配。
]
#proof[
由范围条件写 $(s E-A)^(-1)B b=V z$，左乘 $s E-A$ 得 $B b=(s E-A)V z$，再左乘 $W$ 得 $hat(B)b=(s hat(E)-hat(A))z$，故约化 resolvent 给出同一 $z$。代回输出即得右插值，对偶与 resolvent 乘积同理。
]

端口哈密顿系统具有形式
$ x'=(J-R)nabla H(x)+B u, quad y=B^T nabla H(x), $
其中 $J^T=-J$、$R$ 半正定。沿轨迹有
$ frac(upright(d) H(x(t)), upright(d) t)=y(t)^T u(t)-nabla H(x(t))^T R nabla H(x(t)), $
积分即得 Willems 耗散不等式 $H(x(t_1))-H(x(t_0))<=integral_(t_0)^(t_1)y(t)^T u(t) dif t$。合同降阶取 $hat(J)=W^T J W$、$hat(R)=W^T R W$、$hat(H)(z)=H(V z)$，保持斜对称性、半正定性与耗散结构；当 $V^T Q V=I$ 且 $W=Q V$ 时，还给出指定点处的切向插值。

最后，定义加权对数 Lipschitz 常数
$ M_Q[F]=sup_(u!=v) frac((u-v)^T Q(F(u)-F(v)), norm(u-v)_Q^2). $
它满足 $-L_Q(F)<=M_Q[F]<=L_Q(F)$，并在平移和正数倍下相应变换。对线性映射 $A$，该常数是矩阵对数范数 $mu_Q(A)$；当 $Q=C C^T$ 且 $C$ 可逆时，$mu_Q(A)$ 等于 $frac(1,2)(C^T A C^(-T)+C^(-1)A^T C)$ 的最大特征值。局部版本 $m_Q^Omega[F](y)$ 只需在含锚点 $y$ 的区域 $Omega$ 上控制单向差商，因而适用于仅在局部耗散或仅有单边增长的非线性场。

#theorem[加权对数 Lipschitz 常数与 Gronwall 界][
设 $Q$ 正定。若扰动轨迹满足 $hat(x)'=f(t,hat(x))+d(t)$，而 $x'=f(t,x)$，且对区间内所有 $t$，映射 $x mapsto f(t,x)$ 的加权对数 Lipschitz 常数不超过 $alpha$，则
$ norm(hat(x)(t)-x(t))_Q<=e^(alpha(t-t_0))norm(hat(x)(t_0)-x(t_0))_Q+integral_(t_0)^t e^(alpha(t-s))norm(d(s))_Q dif s. $
局部区域版本以相应局部常数代替 $M_Q$；当系数仅为可积函数时，相应的带符号 $L^1$ Carathéodory 型 Gronwall 界仍成立。
]
#proof[
令 $e=hat(x)-x$，由对数 Lipschitz 不等式得 $e^T Q e'<=alpha norm(e)_Q^2+norm(e)_Q norm(d)_Q$。于是 $r=norm(e)_Q$ 满足 $r'<=alpha r+norm(d)_Q$，乘积分因子并从 $t_0$ 积分即得结论；局部情形沿轨迹分小段应用后拼接。
]
