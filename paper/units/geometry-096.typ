== 局部 Sobolev 不等式、Hilbert–Stiefel 流形与格平坦环面

先考虑度量测度空间上的局部 Sobolev 理论。在完备无边黎曼流形上，$C^1$ 函数的 Lipschitz 常数与黎曼梯度范数的上界等价；利用距离函数，还可在测地球上构造光滑紧支撑径向截断，使梯度范数达到 $1+epsilon$ 的尖锐控制。另一方面，曲率下界 $"Ric" >= -(n-1) kappa g$ 通过极坐标积分推出定量 Bishop–Gromov 体积加倍与局部 $(1,1)$-Poincaré 不等式。这些结论给出如下抽象定理所需的体积与 Poincaré 条件。

#theorem[抽象局部 Sobolev 不等式][
设在度量测度空间球 $B(o,R)$ 上局部体积加倍常数为 $C_D$，相对体积下衰减维度为 $nu>2$、常数为 $C_r$，且局部 $(1,1)$-Poincaré 不等式常数为 $C_P$。对由非负 $g$ 控制的连续 $u$，截断二进 Hardy–Littlewood 极大函数的 Vitali 覆盖给出弱型 $(1,nu/(nu-1))$ 估计，Hedberg 点态估计与 Maz'ya 水平集截断将其提升为强型估计，并进一步得到
$ norm(u-u_B)_(L^(frac(2nu, nu-2))(B(o,R))) <= C norm(g)_(L^2(B(o,R))), $
其中 $u_B$ 为 $u$ 在球上的平均，$C$ 是仅依赖 $(nu,C_D,C_r,C_P)$ 的显式常数。
]

转向 $K$-标架 Hilbert–Stiefel 流形。设 $E$ 为实内积空间，$K$ 为正整数。对 $Phi,Psi in E^K$，记 $Phi^*Psi=(lr(chevron.l Phi_i, Psi_j chevron.r))_(i j)$ 为交叉 Gram 矩阵，$Phi A$ 为按列右乘。

#definition[Hilbert–Stiefel 流形][
$S_K(E)=lr(\{Phi in E^K | Phi^*Phi=I_K\})$。在 $Phi in S_K(E)$ 处，其切空间与法空间分别为
$ T_Phi S_K(E)=lr(\{eta in E^K | eta^*Phi+Phi^*eta=0\}), $
$ N_Phi S_K(E)=lr(\{Phi M | M in bb(R)^(K times K), M^T=M\}). $
]

正交投影为 $P_Phi(Psi)=Psi-Phi op("sym")(Phi^*Psi)$。事实上，$S_K(E)$ 是 $E^K$ 的光滑嵌入子流形，法空间为切空间的正交补，并有精确勾股恒等式。其测地流、收缩与单射半径可概括如下。

#theorem[Hilbert–Stiefel 流形的几何][
Harms–Mennucci 块生成元
$ B(Phi,Psi)=mat(delim: "(", Phi^*Psi, -Psi^*Psi; I_K, Phi^*Psi) $
的矩阵指数给出从 $Phi$ 出发、初速为 $Psi$ 的光滑测地线；测地线常速，并满足流性质 $gamma_{gamma(t),dot{gamma}(t)}(s)=gamma(t+s)$。指数映射光滑，在原点的一阶导为恒等，法向二阶导为 $-Phi(Psi^*Psi)$。内蕴弧长距离不小于弦长；当 $K>=1$ 且 $E$ 中存在 $K+1$ 个线性无关向量时，单射半径不超过 $pi$，而 $K=1$、$op("dim") E>=2$ 时等于 $pi$；$K=0$ 或 $op("dim") E=K=1$ 时 $pi$ 不是单射半径。Gram–Schmidt $Q$-因子给出光滑收缩，其一阶切向导数恒等并有局部二次误差；在有限维假设下，半径 $pi$ 法球上的切投影误差为三次。截面曲率上界不超过 $1$。
]

接着考虑由可逆矩阵 $B$ 给出的格平坦环面。记 $bb(T)^d=bb(R)^d/bb(Z)^d$，标准投影为 $pi$。

#definition[格平坦环面][
设 $B in "GL"_d(bb(R))$。令 $pi_B(x)=pi(B^(-1)x)$，并在 $bb(T)^d$ 上取平移不变的平坦度量
$ (g_B)_z(v,w) = sum_i (B v)_i (B w)_i = v^T (B^T B) w. $
所得紧致无边黎曼环面记为 $bb(T)_B^d$。
]

覆盖 $pi_B$ 是光滑局部等距。其黎曼体积等于 $abs(op("det") B)$ 倍的 Haar 体积，因而总体积为 $abs(op("det") B)$；散度定理、Green 恒等式及沿覆盖的提升公式均成立。例如记 $u_B(x)=u(pi_B(x))$，则
$ (Delta_(g_B) u)(pi_B(x)) = sum_(i,j) (B^(-1) B^(-T))_(i j) partial_i partial_j u_B(x). $
缩放 $B mapsto c B$ 使梯度与 Laplace–Beltrami 算子均按 $c^(-2)$ 缩放，而 Levi-Civita 联络与散度不变。

#theorem[格平坦环面的谱与 Weyl 律][
设 $B$ 可逆。对 $n in bb(Z)^d$，令 $lambda_n(B)=4pi^2 norm(B^(-T)n)^2$。由 $L^2$ 归一化的实三角模式，$bb(T)_B^d$ 的 Laplace–Beltrami 谱恰为这些频率按递增次序的排列；每个非零特征值成对出现，其重数等于相应频率层中的格点数。谱连续依赖于 $B$，且缩放 $B mapsto c B$ 使每个特征值乘以 $c^(-2)$。计数函数 $N_B(lambda)=op("card")lr(\{n in bb(Z)^d | lambda_n(B)<=lambda\})$ 满足 Weyl 渐近
$ frac(N_B(lambda), lambda^(d/2)) -> frac(omega_d abs(op("det") B), (2pi)^d) quad (lambda -> infinity), $
等价地
$ frac(lambda_k(bb(T)_B^d) abs(op("det") B)^(2/d), k^(2/d)) -> 4pi^2 omega_d^(-2/d) quad (k -> infinity), $
其中 $omega_d$ 为 $d$ 维单位球体积。
]

最后，格平坦环面的等距类型由矩阵的双陪集决定。两个格平坦环面 $bb(T)_A^d$ 与 $bb(T)_B^d$ 黎曼等距，当且仅当它们属于同一正交—整幺模双陪集；等距必保持 $abs(op("det") A)=abs(op("det") B)$，并保持 Laplace–Beltrami 谱与谱隙。作为例子，单位面积六角环面与单位正方形环面不等距。
