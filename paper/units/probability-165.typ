== 关联不等式与吉布斯测度的唯一性

#definition[格上的吉布斯测度][设 $L$ 为有限分配格，$mu : L -> bb(R)$ 非负且 $sum_(x in L) mu(x) > 0$。归一化的有限体积吉布斯测度 $bb(P)_mu$ 由 $bb(P)_mu(lr(\{ x \})) = mu(x) / sum_(y in L) mu(y)$ 确定。若对一切 $x, y in L$ 成立 $mu(x) mu(y) <= mu(x or y) mu(x and y)$，则称 $mu$ 对数超模。]

Ahlswede–Daykin 四函数定理是格上正关联不等式的共同来源。记 $A or B$ 与 $A and B$ 分别为两个子集逐点取上确界、下确界所得的集合。

#theorem[Ahlswede–Daykin 定理与 FKG 不等式][设 $f_1, f_2, f_3, f_4 : L -> bb(R)$ 非负，且对一切 $x, y in L$ 有 $f_1(x) f_2(y) <= f_3(x or y) f_4(x and y)$。则对任意 $A, B subset L$，
$ (sum_(x in A) f_1(x)) (sum_(y in B) f_2(y)) <= (sum_(z in A or B) f_3(z)) (sum_(w in A and B) f_4(w)). $
特别地，若 $mu$ 对数超模而 $f, g$ 单调不减，则 $bb(E)_mu[f] bb(E)_mu[g] <= bb(E)_mu[f g]$；若非负权 $mu, nu$ 满足 $mu(x) nu(y) <= nu(x or y) mu(x and y)$，则对任意上集 $U$ 有 $bb(P)_mu(U) <= bb(P)_nu(U)$。]

#proof[对格作归纳，关键一步是把 $L$ 分成使 $f_1, f_2$ 可比较的两块。FKG 不等式由四函数定理作用于 $mu$ 与单调函数的乘积得到，Holley 判据则由它对指示函数取极限得到。]

取有限顶点集 $V$，自旋构型 $omega : V -> lr(\{ -1, 1 \})$，多自旋观测量 $sigma_A(omega) = product_(i in A) omega_i$。给定耦合矩阵 $J$、外场 $h$ 与逆温度 $beta$，哈密顿量与玻尔兹曼权分别为
$ H(omega) = -(1/2) sum_(i in V) sum_(j in V) J_(i j) omega_i omega_j - sum_(i in V) h_i omega_i, quad w(omega) = exp(-beta H(omega)), $
吉布斯平均由 $chevron.l f chevron.r = (sum_omega w(omega) f(omega)) / (sum_omega w(omega))$ 给出。当 $beta >= 0$ 且 $J$ 铁磁时，$w$ 对数超模，于是单调观测量正关联且随外场单调；零外场时自旋翻转对称性使奇数个自旋的平均为零。对数配分函数是外场的凸函数，其二阶方向导数是自旋协方差矩阵的二次型。

#theorem[铁磁 Ising 模型的关联不等式][设 $beta >= 0$，$J_(i j) >= 0$（$i != j$），$h_i >= 0$。则对任意 $A, B subset V$ 有 $chevron.l sigma_A chevron.r >= 0$、$chevron.l sigma_A sigma_B chevron.r >= chevron.l sigma_A chevron.r chevron.l sigma_B chevron.r$，且三点累积量 $u_3(i, j, k) <= 0$。]

#proof[前两条由 $w$ 的对数超模性经格上的归纳展开得到，多体耦合情形归结为 Walsh–Fourier 特征的正交性。第三条把第二条对两个外场分量求导，磁化率沿非负场射线的单调不增与磁化强度的凹性随即由导数恒等式推出。]

同样的结论适用于以超边为耦合单元的多体模型，并可由随机流表示给出另一种证明：多自旋关联等于源集为 $A$ 的流配分函数与无源流配分函数之比，切换引理把两个流配分函数的乘积改写为按连通分支奇偶性求和。对于取实值的对称自旋，同样的不等式在由有限坐标乘积生成的锥上成立；Wells 不等式断言，对任一非退化的对称紧支单点测度，存在一个尺度使相应的锥不等式成立。

#theorem[Dobrushin 唯一性定理][设单点马尔可夫核族 $pi = (pi_i)_(i in I)$ 只依赖于其余坐标，并在全变差意义下拟局部。若其相互依赖矩阵 $C_(i j) = sup lr(\{ d_("TV")(pi_i(eta), pi_i(zeta)) | eta_k = zeta_k, k != j \})$ 满足 $sup_(i in I) sum_(j in I) C_(i j) <= c < 1$，则至多存在一个与 $pi$ 满足单点 DLR 相容性的概率测度。]

#proof[对有界局部函数作单点条件期望时，Föllmer 振荡算子把单点振幅向量 $b$ 映为 $D_i b$，并使总振幅减少 $(1 - c) b_i$。沿一个无重复的有限扫描累加即得一致的压缩因子，再由压缩映射原理得到相容测度的唯一性。]

这一定理在坐标更新封闭的子集、乘积子集以及有限体积规范诱导的单点核族上都有相应形式；借助逐坐标收缩可去掉子集在核下不变的假设。对局部有限的超图预修正规范，相互依赖矩阵由对数振幅控制：$C_(i j) <= (1/2) sum_(e supset.eq lr(\{ i, j \})) delta(e)$，行和由 $(1/2) sum_(e in E_i) (abs(e) - 1) delta(e)$ 控制。Föllmer 强唯一性进一步推出全局柱 Markov 性。Wu 的 Poincaré 不等式则用同一矩阵的 Perron 根给出随机扫描热浴链的谱隙下界；有限体积测度的弱星聚点给出无限体积吉布斯测度的存在性。

#theorem[Ghirlanda–Guerra 恒等式][设 $mu$ 为重叠阵列 $Q = (Q_(ell ell'))_(ell, ell' in bb(N))$ 上的可交换概率律，其支集落在对称半正定锥内并满足 Ghirlanda–Guerra 恒等式。则对任意有界 Borel 函数 $f : [-1, 1] -> bb(R)$，
$ bb(E)_mu[f(Q_(0 1)) f(Q_(0 2))] = (1/2) bb(E)_mu[f(Q_(0 1))^2] + (1/2) bb(E)_mu[f(Q_(0 1))]^2, $
$ bb(E)_mu[f(Q_(0 1)) f(Q_(2 3))] = (1/3) bb(E)_mu[f(Q_(0 1))^2] + (2/3) bb(E)_mu[f(Q_(0 1))]^2. $]

#proof[把恒等式中的副本指标按可交换性重新编号，再与全体副本的平均比较，即得三副本与四副本公式。]

重叠阵列空间是紧的 Polish 空间，其上的弱星收敛等价于所有有限主子矩阵边际的弱星收敛。可交换性、半正定锥上的全测度支集、超度量支集与精确的 Ghirlanda–Guerra 恒等式在弱星极限下都保持成立，渐近恒等式的极限也满足精确恒等式。超度量性只需对三个副本验证，并等价于弦距离的超度量三角不等式；希尔伯特空间单位球中随机测度经 Gram 映射得到的副本重叠律满足上述全部条件。

#proposition[高斯分部积分与智能路径插值][设 $u, v$ 为独立的中心化高斯随机向量，$Z_r = sqrt(r) u + sqrt(1 - r) v$，$r in (0, 1)$。若 $F$ 二阶连续可微且直到二阶导数具有多项式增长，则
$ frac(d, dif r) bb(E)[F(Z_r)] = bb(E)[(L_(u v) F)(Z_r)], quad (L_(u v) F)(x) = (1/2) sum_(i, j) (bb(E)[u_i u_j] - bb(E)[v_i v_j]) partial_i partial_j F(x). $
若 $F$ 为 $2n$ 阶可微且各阶导数具有多项式增长，则 $n$ 阶导数为 $bb(E)[(L_(u v)^n F)(Z_r)]$。]

#proof[一阶公式由 Stein 分部积分 $bb(E)[Z_i F(Z)] = sum_j bb(E)[Z_i Z_j] bb(E)[partial_j F(Z)]$ 对插值参数求导得到，高阶情形对同一公式逐步迭代。]

在 $H^(2|2)$ 双曲西格玛模型的球坐标表示中，$s$ 方向的积分给出以球坐标精度矩阵为二次型的中心高斯密度；该矩阵在钉扎场逐分量钉扎时正定，其逆保持非负锥。
