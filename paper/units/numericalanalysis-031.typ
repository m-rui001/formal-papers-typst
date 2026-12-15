== 数值线性代数的分裂迭代、预条件与矩阵逼近

本节讨论有限维线性系统 $A x=b$ 的若干核心算法。标量取 $bb R$ 或 $bb C$；凡只涉及代数恒等式的结论，可在交换环上理解。

#definition[仿射定常迭代与 Aitken 加速][设 $P$ 为实方阵，$c,x^0$ 为实向量，定常仿射迭代由 $x^(p+1)=P x^p+c$ 给出。若 $1-P$ 可逆，则由相邻两次迭代定义一步 Aitken 线性加速
$ a_P(x^p,x^(p+1))=(1-P)^(-1)(x^(p+1)-P x^p). $
]

#theorem[Aitken 精确加速][若 $x^*$ 为 $x mapsto P x+c$ 的不动点且 $1-P$ 可逆，则对任意初值和任意 $p>=0$，有 $a_P(x^p,x^(p+1))=x^*$，不要求 $P$ 的谱半径小于 $1$。]
#proof[令 $e_p=x^p-x^*$。由 $x^(p+1)=P x^p+c$ 与 $x^*=P x^*+c$ 得 $e_(p+1)=P e_p$，因而 $x^(p+1)-P x^p=(1-P)x^*$。左乘 $(1-P)^(-1)$ 即得结论；同一计算给出 $p$ 步误差 $P^p e_0$。]

迭代的误差传播是局部化与预条件的共同主线。给定限制矩阵 $R_i$、局部可逆矩阵 $tilde B_i$ 与整体矩阵 $B$，定义加性 Schwarz 预条件矩阵的逆及其算子
$ B_"as"^(-1)=sum_i R_i^T tilde B_i^(-1) R_i, quad P_"as"=B_"as"^(-1) B. $
若取粗空间限制 $R_0$，记 $F=R_0^T(R_0 B R_0^T)^(-1)R_0$、$G=1-B F$，则平衡两级预条件为 $M_2^"bal"=G^T M_1 G+F$；而降维预条件由 $E=Z^* A Z$、$Q=Z E^(-1)Z^*$、$P_"def"=1-A Q$ 给出。当 $E$ 可逆时，$P_"def"$ 幂等，且 $op("range") P_"def"=op("ker") Z^*$、$op("ker") P_"def"=op("range")(A Z)$；适配预条件 $M^(-1)P_"def"+Q$ 可逆当且仅当 $op("ker") Z^* inter op("range")(M Z)=\{0\}$。将此判据用于重叠子域限制与单位分解，得到优化限制加性 Schwarz 预条件的同一非奇异性条件。

#definition[加性 Schwarz 算子][在由 $B$ 定义的二次型空间中，若投影 $P_i$ 满足变分关系 $b_i(P_i u,w)=a(u,R_i w)$，则称 $R_i P_i$ 为 Schwarz 投影，并令
$ P_"as"=sum_i R_i P_i. $
]

#theorem[两级 Schwarz 条件数界][设稳定分解常数为 $C_0>0$，局部稳定性常数为 $omega$，局部子空间按 $n_c$ 种颜色分组且同色子空间关于 $B$ 正交。若粗空间与局部校正组成两级加性预条件，则对称化算子的谱条件数满足
$ kappa_2(B^(1/2) B_"as"^(-1) B^(1/2)) <= C_0^2 omega (n_c+1). $
]
#proof[抽象能量恒等式表明各 Schwarz 投影关于 $B$ 自伴，加性算子的二次型可分解为局部项之和。Lions 引理给出稳定分解下界 $a(u,u)<=C_0^2 a(P_"as" u,u)$；强化 Cauchy–Schwarz 不等式与颜色分组给出上界 $a(P_"as" u,u)<=omega(n_c+1)a(u,u)$。夹逼所得商即为条件数界。]

带状矩阵的逆与解析函数具有离对角指数衰减。若 $|sigma(i)-sigma(j)|>w$ 时 $A_(i j)=0$，称 $A$ 关于阶段映射 $sigma$ 的带宽为 $w$。

#theorem[带状逆的指数衰减][设 $A$ 为实对称正定矩阵，关于 $sigma$ 带宽为 $w$，且谱包含于 $[a,b]$，其中 $0<a<b$。则存在仅依赖 $w,a,b$ 的常数 $C$ 与 $0<rho<1$，使
$ abs((A^(-1))_(i j)) <= C rho^(abs(sigma(i)-sigma(j))). $
对带状 Hermitian 矩阵的解析函数，也有由 Bernstein 椭圆上的 Chebyshev 逼近给出的同类估计。]
#proof[先用仿射变换把谱区间映到 $[-1,1]$，在 Bernstein 椭圆上对函数 $x^(-1)$ 作 Chebyshev 截断；椭圆参数由谱上下界决定，系数按几何级数衰减。再乘回带宽为 $w$ 的矩阵幂并利用其稀疏性，即得离对角估计。]

直接法方面，单位对角下双对角矩阵的逆由降序乘积显式给出；分块下双对角矩阵的行列式为 $op("det") H^m$，其可逆性等价于 $H$ 可逆，逐块前代由 Duhamel 展开描述。对分块 Jacobi、前向 Gauss–Seidel 与对称 Gauss–Seidel 分裂，当所有对角块可逆时，两遍恒等式
$ (1-M_"BGS"^(-1)A)(1-M_"FGS"^(-1)A)=1-M_"SGS"^(-1)A $
成立；周期角点的秩二修正及 Woodbury 公式则把近带状 Sylvester 方程化为若干移位线性方程。

多项式光滑算子将上述迭代统一为残差多项式问题：固定多项式 $p$ 的作用为 $p(M^(-1)A)M^(-1)b$，非定常 Richardson 迭代则由 $x_(t+1)=x_t+omega_t M^(-1)(b-A x_t)$ 给出。记 $T_nu$ 为第一类 Chebyshev 多项式，并令 $mu_t$、$omega_t$ 为区间 $[alpha,beta]$ 上的移位 Chebyshev 根及其倒数。

#theorem[Chebyshev 残差多项式][设 $0<alpha<beta$、$nu>=1$，定义
$ mu_t=frac(alpha+beta,2)-frac(beta-alpha,2) cos(frac((2t+1)pi,2nu)), quad omega_t=mu_t^(-1). $
则中心化残差多项式 $r_nu$（满足 $r_nu(0)=1$、$deg r_nu=nu$）有因式分解
$ r_nu(X)=product_(t=0)^(nu-1)(1-omega_t X), $
且对所有 $mu in [alpha,beta]$，
$ abs(r_nu(mu)) <= T_nu(frac(beta+alpha,beta-alpha))^(-1). $
相应的 $nu$ 步非定常 Richardson 迭代误差恰为 $r_nu(M^(-1)A)$ 作用于初误差。]
#proof[由 Richardson 递推，误差多项式满足 $r_(nu+1)(X)=(1-omega_nu X)r_nu(X)$，故因式分解成立。Chebyshev 多项式在 $[-1,1]$ 上等幅振荡；经仿射变换到 $[alpha,beta]$ 并按 $T_nu((beta+alpha)/(beta-alpha))$ 归一化后，其根正是 $mu_t$，最大绝对值即归一化常数之倒数。]

列置换 QR、Givens 反射、Brand 增量奇异值分解、列采样与随机行块草图，以及块 Krylov 子空间和块 Arnoldi 分解，围绕同一主线给出矩阵分解与低秩逼近的稳定性、秩界和复杂度估计。压缩稀疏行存储、条件数与 Rigal–Gaches 后向误差则把上述代数结论连接到稀疏计算和扰动分析。
