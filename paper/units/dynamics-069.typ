== 双曲马尔可夫编码与熵的热力学形式

#definition[马尔可夫移位与柱集][
设 $A$ 为字母表，$T$ 为其上的容许关系，$M_T$ 为对应 $0$-$1$ 转移矩阵：$(M_T)_(a b)=1$ 当且仅当 $T(a,b)$。双边容许序列空间为
$ Sigma_T = lr(\{ omega in A^bb(Z) | forall k in bb(Z), T(omega_k, omega_(k+1)) \}) , $
其上移位为 $sigma_T(omega)_k=omega_(k+1)$。若 $w=(w_0,dots,w_n)$ 的相邻项容许，则
$ C_T(k_0,w)=lr(\{ omega in Sigma_T | omega_(k_0+j)=w_j, 0<=j<=n \}) . $
类似地定义单边空间 $Sigma_T^+ subset A^bb(N)$、左移 $sigma_T^+$ 及未来投影 $pi_+(omega)_n=omega_n$；周期环指首尾相接的有限容许序列。
]

#theorem[周期计数与符号动力学性质][
设 $A$ 有限，则对任意 $p>0$，
$ abs(op("Fix")(sigma_T^p))=op("tr")(M_T^p) . $
更一般地，$(M_T^n)_(a b)$ 等于从 $a$ 到 $b$ 的长度 $n$ 容许词数。在离散字母表上，$sigma_T$ 具扩张性与阴影性，从而是拓扑 Anosov 移位；若 $T$ 不可约，容许词均可延拓为周期点，周期点稠密且 $sigma_T$ 拓扑传递；若 $T$ 本原，则 $sigma_T$ 拓扑混合。
]

#proof[
关键是把容许词与矩阵幂中的路径对应，故矩阵元给出路径计数；周期点与周期环一一对应，按起点求和即得迹公式。不可约性允许在词的两端接入回到起点的容许路径，本原性使足够长的路径长度均可实现。由此分别得到周期延拓、周期点稠密以及传递与混合。
]

以下使用的熵不变性包括：几乎处处相等的保测变换有相同熵；限制到满测度不变可测子集不改变熵；在内部正则概率空间上，一致有限到一的连续保测因子映射保持 Kolmogorov–Sinai 熵。

#theorem[离散时间压力变分原理][
设 $X$ 为非空紧致 Borel 度量空间，$f:X->X$ 连续且拓扑熵有限，$phi:X->bb(R)$ 连续。记 $cal(M)_f(X)$ 为 $f$-不变 Borel 概率测度之集，$P(f,phi)$ 为拓扑压力。则
$ P(f,phi)=sup_(mu in cal(M)_f(X)) lr( h_mu(f)+integral phi dif mu ) . $
上界来自 Walters 的条件 Shannon 熵估计，下界来自 Misiurewicz 的分离集构造。
]

#proof[
沿迭代加细有限开覆盖，以条件 Shannon 熵控制划分熵的增长，可得任意不变测度的熵与积分之和不超过压力。反向从最大分离集提取经验测度并取弱极限，误差可被任意 $epsilon>0$ 控制。两方向合并即得等式。
]

#definition[精确性与 K-混合][
设 $(X,mu)$ 为有限概率空间，$T$ 保测。对有限可测划分 $P$，记 $sigma(P)$ 为由其块生成的 $sigma$-代数，并令 $cal(F)_m(P)$ 为所有 $T^{-k}sigma(P)$（$k>=m$）生成的 $sigma$-代数。若 $inter.big_m cal(F)_m(P)$ 对每个 $P$ 都模 $mu$ 平凡，则称 $T$ 为 K-混合；若对完整可测 $sigma$-代数取同样的尾交得到平凡 $sigma$-代数，则称 $T$ 精确。
]

#theorem[一致混合刻画与层级][
精确性等价于 Rohlin 一致混合：对任意可测 $A$ 和 $epsilon>0$，存在 $N$，使所有 $n>=N$ 以及所有可测 $B$ 都满足
$ abs(mu(A inter T^{-n} B)-mu(A)mu(B))<epsilon . $
此时 $T$ 必为 K-混合。K-混合等价于任意可测集与有限划分所产生的移后未来 $sigma$-代数的一致渐近独立，且推出强混合、弱混合与遍历性，并在保测因子映射和共轭下保持。若 $T$ 精确且 $mu(A)!=0$，则 $mu(T^n(A))->mu(X)$。
]

#theorem[Ruelle–Perron–Frobenius 与 Gibbs 平衡态][
设 $T$ 为有限字母表上的本原关系，$psi:Sigma_T^+->bb(R)$ 为 $rho$-Hölder 势（$0<rho<1$，即相同 $n$ 前缀两点上的振幅按 $rho^n$ 衰减），记 $a x$ 为在 $x$ 前添字母 $a$。转移算子
$ (L_psi phi)(x)=sum_(a in A, T(a,x_0)) exp(psi(a x)) phi(a x) $
存在唯一（差常数倍）的正 $rho$-Hölder 特征函数 $h$，其特征值 $lambda>0$ 等于 $exp P(sigma_T^+,psi)$。归一化权 $lambda^(-1) h(y)/h(sigma_T^+(y)) exp psi(y)$ 给出唯一的移位不变 Gibbs 平衡态 $nu$；它达到压力并满足定量 Ruelle–Gibbs–Pinsker 不等式，相应的单边、双边压力变分原理成立。非本原关系在零势下可不存在此类平衡态。
]

对单边系统，令 $q_a(x)$ 为原子 $lr(\{x_0=a\})$ 经移位推前相对于 $nu$ 的 Radon–Nikodym 导数。记自由能 $F_nu(f,phi)=h_nu(f)+integral phi dif nu$。Rokhlin 熵公式为
$ h_nu(sigma_T^+)=sum_a integral -q_a log q_a dif nu . $
若 $g$ 为归一化权、$p_a$ 为其分支权，则
$ F_nu(sigma_T^+,log g)=-integral sum_a q_a log(q_a/p_a) dif nu <= 0 , $
等号当且仅当各分支条件概率几乎处处等于 $p_a$。由此得到单步 Pinsker 估计
$ abs(integral phi dif nu - integral L_g phi dif nu) <= B sqrt(2(-F_nu(sigma_T^+,log g))) $
（$abs(phi(x))<=B$）。

当 $T$ 不可约时，选取前驱 $b(a)$ 使 $T(b(a),a)$，Sinai 左延拓截面使双边不变测度由其单边推前唯一确定，并保持 Kolmogorov–Sinai 熵。对双边 $rho$-Hölder 势，截面上的余边界级数将其约化为单边 $sqrt(rho)$-Hölder 势，保持积分与自由能。

对诱导系统，若 $m$ 为有界正可测屋顶，则 Kakutani 摩天楼的 Abramov 公式为
$ h(F)=frac(h_nu(R), integral m dif nu) . $
圆周旋转斜积保持熵，并给出特殊半流的 Abramov 公式。连续时间中自由能取 $h_mu(g_1)+integral phi dif mu$，流压力是其在流不变概率测度上的上确界；局部极大、拓扑传递的一致双曲无平衡点紧不变集称为双曲基本集，非游荡集具此结构且周期点稠密即 Smale 公理 A 流。离散公理 A 微分同胚有同类刻画，紧致一致双曲集具有双边指数分离与扩张性；恒等流则不承载非空一致双曲集或公理 A 基本集。
