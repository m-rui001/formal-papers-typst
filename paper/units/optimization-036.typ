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
