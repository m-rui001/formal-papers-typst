== 热半群、解析扰动与绝热展开的谱理论

设 $E$ 为有限维实内积空间，$P_t$ 为 $L^2(E)$ 上的欧氏热半群。对 $v in L^2(E)$，热核 Rayleigh 差商 $Q_t(v) = t^(-1)(norm(v)^2 - chevron.l v, P_t v chevron.r)$ 非负，$t mapsto Q_t(v)$ 在 $(0, infinity)$ 上连续，并可写成积分核表示。设 $Omega subset E$ 可测，记 $R_Omega$、$E_Omega$ 为限制与零延拓算子。

#definition[截断热步算子][对 $tau in bb(R)$，在 $L^2(Omega)$ 上定义 $F_Omega(tau) = R_Omega compose P_tau compose E_Omega$。]

$F_Omega(tau)$ 自伴、正且为压缩。其 $n$ 次迭代 $F_Omega(tau)^n 1_Omega$ 在 $Omega$ 上几乎处处由迭代截断热核 $k_Omega^((n))$ 表示，且 $chevron.l 1_Omega, F_Omega(tau)^n 1_Omega chevron.r = integral_Omega k_Omega^((n))$。若 $(1-theta) Omega_0 + theta Omega_1 subset Omega_theta$，$theta in (0,1)$，则 $k_Omega^((n))$ 逐点对数凹，因而上式左端关于 $theta$ 对数凹；这是 Prékopa–Leindler 不等式的迭代形式。

#theorem[凸区域零迹定理][若 $Omega subset E$ 为非空有界凸开集，$u in W^(1,2)(E)$ 在 $Omega$ 外几乎处处为零，则 $u$ 在 $Omega$ 上的限制属于 $W_0^(1,2)(Omega)$。]

设 $Omega subset bb(R)^iota$ 为有界开集。记 $R_0 = (-Delta + 1)^(-1)$ 为移位 Dirichlet 预解式，它把 $f in L^2(Omega)$ 送到方程 $(-Delta+1)u=f$ 的弱解 $u in W_0^(1,2)(Omega)$；相应双线性型 $a(u,v) = integral_Omega (chevron.l nabla u, nabla v chevron.r + u v)$ 在 $W_0^(1,2)(Omega)$ 上以 $1$ 为强制常数。对 $tau>0$，截断热预解式 $R_tau = (1 + tau^(-1)(1 - F_Omega(tau)))^(-1)$ 自伴、正且为压缩，并满足 $u + tau^(-1)(u - F_Omega(tau)u) = f$，其中 $u = R_tau f$。

#theorem[强预解式收敛与 Trotter 乘积公式][若 $Omega$ 非空、有界、凸且开，则对每个 $f in L^2(Omega)$，当 $tau -> 0^+$ 时 $R_tau f$ 在 $L^2(Omega)$ 中强收敛于 $R_0 f$；对 $T>0$，$F_Omega(T/n)^n f$ 强收敛于 $psi_T(R_0) f$，其中 $psi_T(r) = op("exp")(-T(r^(-1)-1))$（$r>0$），$psi_T(r)=0$（$r<=0$）。]

#proof[前者由一致能量界 $Q_tau(E_Omega R_tau f) <= norm(f)^2$ 与零迹定理给出；后者依据标量估计 $0 <= op("exp")(-n(1-s)) - s^n <= 2n/(n-1)^2$（$n>=2$，$s in [0,1]$），它给出算子范数比较 $norm(psi_T(R_(T/n)) - F_Omega(T/n)^n) <= 2n/(n-1)^2$，再由正压缩算子连续函数演算的强连续性取极限。]

对有界非空开集 $Omega subset bb(R)^(N)$，本征基展开给出 $chevron.l 1_Omega, psi_T(R_0) 1_Omega chevron.r <= norm(1_Omega)^2 op("exp")(-T lambda_1(Omega))$，而对基态取绝对值可得与 $T$ 无关的常数 $C>0$，使 $C op("exp")(-T lambda_1(Omega))$ 不超过该内积，故 $-T^(-1) op("log") chevron.l 1_Omega, psi_T(R_0) 1_Omega chevron.r -> lambda_1(Omega)$（$T -> infinity$）。

#theorem[Brascamp–Lieb 定理][对凸体 $K, L subset bb(R)^N$ 与 $t in [0,1]$，$lambda_1(t K + (1-t)L)^(-1/2) >= t lambda_1(K)^(-1/2) + (1-t) lambda_1(L)^(-1/2)$。]

#proof[将上述指数衰减速率、Trotter 乘积公式与截断热核的对数凹性结合，先得 $lambda_1(Omega_t) <= t lambda_1(Omega_0) + (1-t) lambda_1(Omega_1)$（其中 $t Omega_0 + (1-t) Omega_1 subset Omega_t$），再由特征值对伸缩的齐次性化为所陈述的凹性。]

等号在正位似体以及一维区间上成立；中点情形与更一般的重参数化 $K mapsto f(lambda_1(K))$（其中 $r mapsto f(r^(-2))$ 凹且单调不减）同样成立。对第二特征值 $lambda_2$，Minkowski 凹性失效，反例为 $bb(R)^2$ 中的矩形 $[0,1] times [0,1/2]$ 与 $[0,1] times [0,3/2]$；指数 $-1/2$ 是尖锐的。

#theorem[Kato 连续根定理][设 $[a,b]$ 为紧区间，$P$ 为其上次数固定为 $n$ 的首一复多项式连续族。则存在 $n$ 个连续函数 $r_1, dots, r_n : [a,b] -> bb(C)$，使 $P(t) = product_(i=1)^n (X - r_i(t))$。特别地，$n$ 阶复矩阵的连续族在 $[a,b]$ 上具有连续的特征值参数化。]

多维参数空间中，判别式轨迹周围的单值化障碍会阻止全局连续选根，故该结论本质上是一维的。典型例子为 $A(t) = mat(delim: "(", 0, t; 1, 0)$：其特征多项式为 $X^2 - t$，两个特征值在 $t=0$ 处相交。

设 $Z$ 为复 Banach 空间。当 $norm(S-T)$ 小于 $T$ 的预解式半径时，$S$ 在同一谱球内可逆，$(mu - S)^(-1)$ 由 Neumann 级数给出，并满足相应的算子范数界与预解式差界；于是谱是上半连续的，且闭圆盘可稳定到开球。对仿射族 $T(z) = A + z B$，Riesz 投影 $Pi_C(T(z))$ 在 $abs(z) < epsilon$ 内可展成幂级数；结合 Kato 的双投影秩不变性可知，秩为 $1$ 的孤立谱点是单极点，相应的简单孤立特征值随参数解析。沿围道 $C$ 定义约化预解式交换子逆 $R = -(2 pi upright(i))^(-1) integral.cont_C (z-G)^(-1) B (z-G)^(-1) dif z$，则 $G R - R G = B Pi_C - Pi_C B$，且 $norm(R) <= ell(C)/(2 pi) M^2 norm(B)$，其中 $M$ 为预解式在 $C$ 上的范数上界，$ell(C)$ 为围道弧长。映射 $T mapsto Pi_C(T)$ 在 $C$ 位于预解集的区域上 $C^infinity$ 光滑，沿固定围道关于参数 $C^m$ 光滑；一致谱隙保证局部围道分离，而在区间端点处 $t mapsto Pi_C(G(t))$ 无穷阶平坦。

设 $Pi_1, dots, Pi_m$ 为 $Z$ 上两两正交、幂等且和为恒等算子的有界算子族，称为投影分划。若 $Pi_j B Pi_j = 0$ 对每个 $j$ 成立，则称 $B$ 关于该分划非对角，此时有普适的双交换子恒等式 $frac(1,2) sum_j [[B, Pi_j], Pi_j] = B$。对 $C^1$ 的投影分划族，Kato 平行移动的生成元为 $K(t) = sum_j Pi_j'(t) Pi_j(t)$，基本交换关系为 $[K(t), Pi_j(t)] = Pi_j'(t)$；其传播子 $W(t,s)$ 满足交织关系 $W(t,s) Pi_j(s) = Pi_j(t) W(t,s)$，在各 $Pi_j(t)$ 自伴时为酉算子。若 $G(t)$ 与每个 $Pi_j(t)$ 交换，则 $c G + K$ 的传播子分解为平行移动与动力学相位之积。

#theorem[绝热分部积分与定量跟踪][设 $G, K$ 在 $[a,b]$ 上连续，$Pi$ 为投影分划且 $K$ 非对角，$C^1$ 路径 $R_j$ 满足 $[G, R_j] = [[K, Pi_j], Pi_j]$。则对 $epsilon != 0$，相应传播子之差满足 $norm(X_epsilon(t,r) - Y_epsilon(t,r)) <= C epsilon$，其中 $C$ 只依赖于 $R_j$、$R_j'$、$K R_j$ 的范数上界与区间长度；若 $R_j(a) = 0$，则界可改进为与 $t-a$ 成正比。]

#proof[对满足 $Z_1' = -Z_1(epsilon^(-1) G_1 + K_1)$、$Z_2' = (epsilon^(-1) G_2 + K_2) Z_2$ 的算子值振荡项作分部积分，以 $R_j$ 消去 $epsilon^(-1)$ 阶的项，余项由单传播子范数自举控制。同样的分部积分给出向量值非平稳相位估计：当相位导数纯虚且有正下界 $Delta$ 时，积分的范数由 $epsilon$ 乘以 $M_0, M_1, Omega_1$ 与 $Delta^(-1), Delta^(-2)$ 的组合控制。]

在 $bb(C)^2$ 上取坐标投影与 $K(v_0, v_1) = (v_1, -v_0)$，$G = -Pi_0 + Pi_1$，则跟踪误差不超过 $4 epsilon$；若改取对角扰动 $K = pi Pi_0$，则 $K$ 不再非对角，跟踪界失效，说明该条件不可省。

在实 Hilbert 空间 $H$ 上，设 $A$ 自伴、$S$ 有界自伴，定义 Birman–Schwinger 算子束 $L_gamma = A - gamma^(-1) S^2$ 与算子 $Q = S A^(-1) S$。由 Kato–Rellich 定理，$L_gamma$ 自伴；$Q$ 自伴，且当 $A$ 非负时二次型非负。当 $S compose A^(-1)$ 紧时，$Q$ 紧，且对 $gamma>0$ 与充分大的位移 $c$，$A$ 与 $L_gamma$ 在 $-c$ 处的预解式之差紧。由此得到 Weyl 型本质谱不变性：$L_gamma$ 与 $A$ 的本质谱相同，本质谱下确界亦不变，并以 $A$ 的谱隙为下界。
